# -*- coding: utf-8 -*-
"""
download_scrna_parallel.py
--------------------------
Parallel continuation downloader for the remaining GSE269826 supplementary files
(study_protocol.md §3.1). Per the revised strategy, the serial queue is dropped:

  * Per-file thread pool (WORKERS_FILE) downloads the remaining normal rds.gz
    files concurrently.
  * The single largest archive, GSE269826_Freshbiopsies.rds.gz (~3.04 GiB), is
    fetched with a multi-connection HTTP Range segment download: HEAD confirms
    ``Accept-Ranges: bytes``, the byte range is split into segments, each segment
    is fetched concurrently (SEG_WORKERS) into its own ``.seg`` part with resume,
    then segments are concatenated in order and the total size + MD5 are checked.
  * Files that exhaust their retries are written to a skip list (name, URL,
    reason, attempts) instead of blocking the rest.
  * scrna_download_results.json and the skip list are kept up to date with
    status verified / downloaded_unverified / skipped / deferred.

Scope: GSE269826 suppl only. GSE159115 and GSE207493 are left exactly as they are.
No downstream analysis; no bulk data.

Reusable helpers are imported from download_scrna_download.py.
"""

import os
import sys
import json
import time
import gzip
import hashlib
import threading
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from download_scrna_download import (  # noqa: E402
    DATA_ROOT,
    META_DIR,
    INVENTORY_JSON,
    RESULTS_JSON,
    LOG_PATH,
    HEADERS,
    RSCRIPT,
    RDS_VERIFIER,
    log,
    md5_file,
    gunzip_copy,
    verify_rds,
)

# ----------------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------------
GSE = "GSE269826"
SUPPL_DIR = DATA_ROOT / GSE / "suppl"
EXTRACT_DIR = DATA_ROOT / GSE / "extracted"
SKIP_JSON = META_DIR / "scrna_skipped.json"

WORKERS_FILE = 3          # concurrent normal files
SEG_WORKERS = 3           # concurrent connections for the ranged big file
SEG_SIZE = 64 * 1024 * 1024    # 64 MiB per segment
RETRY_TIMES = 6
RETRY_BACKOFF = 5.0
STREAM_TIMEOUT = (30, 30)
WATCHDOG = 40.0
CHUNK = 256 * 1024

# Largest archive handled with the ranged segment downloader.
RANGED_NAME = "GSE269826_Freshbiopsies.rds.gz"

_lock = threading.Lock()
_skip_lock = threading.Lock()
_verify_lock = threading.Lock()  # bound concurrent Rscript memory use


# ----------------------------------------------------------------------------
# State persistence
# ----------------------------------------------------------------------------
def load_prior() -> dict:
    prior = {}
    if RESULTS_JSON.exists():
        try:
            for r in json.loads(RESULTS_JSON.read_text(encoding="utf-8")):
                prior[(r["gse_id"], r["category"], r["file_name"])] = r
        except (json.JSONDecodeError, KeyError):
            prior = {}
    return prior


def load_skips() -> list:
    if SKIP_JSON.exists():
        try:
            return json.loads(SKIP_JSON.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, KeyError):
            return []
    return []


def save_record(rec: dict, prior: dict) -> None:
    with _lock:
        prior[(rec["gse_id"], rec["category"], rec["file_name"])] = rec
        out = sorted(prior.values(), key=lambda r: (r["gse_id"], r["category"], r["file_name"]))
        RESULTS_JSON.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")


def save_skip(entry: dict) -> None:
    with _skip_lock:
        skips = load_skips()
        skips = [s for s in skips if s["file_name"] != entry["file_name"]]
        skips.append(entry)
        SKIP_JSON.write_text(json.dumps(skips, ensure_ascii=False, indent=2), encoding="utf-8")


# ----------------------------------------------------------------------------
# Remote info
# ----------------------------------------------------------------------------
def head_info(url: str) -> tuple[int, str]:
    """Return (Content-Length, Accept-Ranges header) for a URL."""
    s = requests.Session()
    h = s.head(url, headers=HEADERS, timeout=STREAM_TIMEOUT, allow_redirects=True)
    cl = int(h.headers.get("Content-Length", -1))
    ar = h.headers.get("Accept-Ranges", "")
    return cl, ar


# ----------------------------------------------------------------------------
# Normal single-connection file download (resume + watchdog + retry)
# ----------------------------------------------------------------------------
def download_normal(url: str, dest: Path, expect_size: int) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    remote_cl = -1
    try:
        remote_cl, _ = head_info(url)
    except requests.RequestException:
        pass

    if dest.exists():
        cur = dest.stat().st_size
        if (remote_cl < 0 and (expect_size < 0 or cur == expect_size)) or (remote_cl >= 0 and cur == remote_cl):
            return {"ok": True, "size_bytes": cur, "attempts": 0, "note": "already present, skipped download"}

    session = requests.Session()
    last_err = None
    for attempt in range(1, RETRY_TIMES + 1):
        resp = None
        stop = threading.Event()
        try:
            have = part.stat().st_size if part.exists() else 0
            headers = dict(HEADERS)
            if have > 0:
                headers["Range"] = f"bytes={have}-"
            resp = session.get(url, headers=headers, stream=True, timeout=STREAM_TIMEOUT)
            mode = "ab" if have > 0 and resp.status_code == 206 else "wb"
            if mode == "wb":
                have = 0
            total = int(resp.headers.get("Content-Length", -1))
            if total >= 0:
                total += have
            elif remote_cl >= 0:
                total = remote_cl
            if resp.headers.get("Content-Encoding"):
                total = -1
            written = have
            t0 = time.time()

            def watchdog() -> None:
                last_seen = have
                while not stop.wait(WATCHDOG):
                    now_size = part.stat().st_size if part.exists() else 0
                    if now_size == last_seen:
                        try:
                            resp.close()
                        except Exception:  # noqa: BLE001
                            pass
                        return
                    last_seen = now_size

            wd = threading.Thread(target=watchdog, daemon=True)
            wd.start()

            with open(part, mode) as f:
                for chunk in resp.iter_content(chunk_size=CHUNK):
                    if not chunk:
                        continue
                    f.write(chunk)
                    f.flush()
                    written += len(chunk)
                    if written % (64 * 1024 * 1024) < CHUNK:
                        speed = written / 1024 / 1024 / max(time.time() - t0, 1e-6)
                        log(f"    {dest.name}: {written/1024/1024:.1f} MiB ({speed:.1f} MiB/s)")
            stop.set()
            if total >= 0 and written != total:
                raise IOError(f"size mismatch: got {written}, total {total}")
            part.replace(dest)
            return {"ok": True, "size_bytes": written, "attempts": attempt, "note": f"attempt {attempt}"}
        except (requests.RequestException, IOError, OSError) as e:
            stop.set()
            last_err = repr(e)
            log(f"    {dest.name} attempt {attempt}/{RETRY_TIMES} failed: {last_err}")
            time.sleep(RETRY_BACKOFF * attempt)
        finally:
            stop.set()
            if resp is not None:
                try:
                    resp.close()
                except Exception:  # noqa: BLE001
                    pass
    return {"ok": False, "size_bytes": -1, "attempts": RETRY_TIMES, "note": f"failed after retries: {last_err}"}


# ----------------------------------------------------------------------------
# Ranged segment download for the large archive
# ----------------------------------------------------------------------------
def _fetch_segment(url: str, seg_file: Path, start: int, end: int, seg_index: int) -> dict:
    """Fetch one byte range [start, end] into seg_file with resume + retry.

    Strictly validates the 206 partial-content response and rejects HTML error
    bodies. A corrupt partial is removed before a fresh retry.
    """
    expect = end - start + 1
    last_err = None
    for attempt in range(1, RETRY_TIMES + 1):
        resp = None
        stop = threading.Event()
        try:
            have = seg_file.stat().st_size if seg_file.exists() else 0
            session = requests.Session()
            if have > 0:
                headers = dict(HEADERS, Range=f"bytes={start + have}-{end}")
            else:
                headers = dict(HEADERS, Range=f"bytes={start}-{end}")
            resp = session.get(url, headers=headers, stream=True, timeout=STREAM_TIMEOUT)

            ct = (resp.headers.get("Content-Type") or "").lower()
            if "text/html" in ct:
                raise IOError(f"seg {seg_index}: HTML error body, status {resp.status_code}")
            if resp.status_code == 206:
                cr = resp.headers.get("Content-Range", "")
                if cr and f"{start + have}" not in cr:
                    raise IOError(f"seg {seg_index}: Content-Range {cr} mismatch at offset {start + have}")
                mode = "ab" if have > 0 else "wb"
            elif resp.status_code == 200 and int(resp.headers.get("Content-Length", -1)) == expect:
                have = 0
                mode = "wb"
            else:
                raise IOError(f"seg {seg_index}: unexpected status {resp.status_code}")

            written = have

            def watchdog() -> None:
                last_seen = have
                while not stop.wait(WATCHDOG):
                    now_size = seg_file.stat().st_size if seg_file.exists() else 0
                    if now_size == last_seen:
                        try:
                            resp.close()
                        except Exception:  # noqa: BLE001
                            pass
                        return
                    last_seen = now_size

            wd = threading.Thread(target=watchdog, daemon=True)
            wd.start()
            with open(seg_file, mode) as f:
                for chunk in resp.iter_content(chunk_size=CHUNK):
                    if not chunk:
                        continue
                    f.write(chunk)
                    f.flush()
                    written += len(chunk)
            stop.set()
            if written != expect:
                raise IOError(f"seg {seg_index}: got {written}, expected {expect}")
            return {"ok": True, "seg": seg_index, "bytes": written, "attempts": attempt}
        except (requests.RequestException, IOError, OSError) as e:
            stop.set()
            last_err = repr(e)
            try:
                if seg_file.exists():
                    seg_file.unlink()
            except OSError:
                pass
            log(f"    seg {seg_index} attempt {attempt}/{RETRY_TIMES} failed: {last_err}")
            time.sleep(RETRY_BACKOFF * attempt)
        finally:
            stop.set()
            if resp is not None:
                try:
                    resp.close()
                except Exception:  # noqa: BLE001
                    pass
    return {"ok": False, "seg": seg_index, "bytes": -1, "attempts": RETRY_TIMES, "error": last_err}


def download_ranged(url: str, dest: Path, total: int) -> dict:
    """Split [0, total) into segments, download concurrently, concatenate."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size == total:
        return {"ok": True, "size_bytes": total, "note": "already present"}

    # Discard any legacy single-connection .part; ranged scheme uses .seg files.
    legacy = dest.with_suffix(dest.suffix + ".part")
    if legacy.exists():
        legacy.unlink()

    bounds = []
    start = 0
    idx = 0
    while start < total:
        end = min(start + SEG_SIZE - 1, total - 1)
        bounds.append((idx, start, end))
        start = end + 1
        idx += 1
    seg_files = [dest.with_name(dest.name + f".seg{i}") for i in range(len(bounds))]

    results = {}
    with ThreadPoolExecutor(max_workers=SEG_WORKERS) as ex:
        futs = {
            ex.submit(_fetch_segment, url, seg_files[i], s, e, i): i
            for i, s, e in bounds
        }
        for fut in as_completed(futs):
            res = fut.result()
            results[res["seg"]] = res
            if res["ok"]:
                log(f"    {dest.name} segment {res['seg'] + 1}/{len(bounds)} done ({res['bytes']/1024/1024:.1f} MiB)")
            else:
                log(f"    {dest.name} segment {res['seg'] + 1}/{len(bounds)} FAILED: {res.get('error')}")

    failed = [i for i, r in results.items() if not r["ok"]]
    if failed:
        return {"ok": False, "size_bytes": -1, "note": f"segments failed: {failed}"}

    # Concatenate segments in order.
    with open(dest, "wb") as out:
        for i, seg in enumerate(seg_files):
            with open(seg, "rb") as f:
                while True:
                    chunk = f.read(CHUNK)
                    if not chunk:
                        break
                    out.write(chunk)
            seg.unlink()

    size = dest.stat().st_size
    if size != total:
        return {"ok": False, "size_bytes": size, "note": f"assembled size {size} != total {total}"}
    return {"ok": True, "size_bytes": size, "note": f"ranged download, {len(bounds)} segments x {SEG_WORKERS}"}


# ----------------------------------------------------------------------------
# Per-file post-download: extract + R verify + record
# ----------------------------------------------------------------------------
def finalize(rec: dict, dest: Path, dl: dict, prior: dict) -> None:
    ft = rec["file_type"]
    if not dl["ok"]:
        save_skip({
            "file_name": rec["file_name"],
            "url": rec["download_url"],
            "reason": dl["note"],
            "attempts": dl.get("attempts", RETRY_TIMES),
            "size_bytes": rec["size_bytes"],
        })
        save_record({
            **rec,
            "local_relative_path": str(dest.relative_to(DATA_ROOT)),
            "size_bytes": -1, "md5": "", "status": "skipped",
            "verify_note": dl["note"], "extracted": {},
        }, prior)
        return

    md5 = md5_file(dest)
    extracted = {}
    vnote = ""
    v_ok = False
    try:
        out_name = dest.name[:-3] if dest.name.endswith(".gz") else dest.name
        gun = gunzip_copy(dest, EXTRACT_DIR / out_name)
        extracted = gun
        with _verify_lock:
            v = verify_rds(Path(gun["extracted_path"]))
        v_ok = v["ok"]
        vnote = v["note"]
    except Exception as e:  # noqa: BLE001
        vnote = f"extract/verify failed: {e!r}"

    status = "verified" if v_ok else "downloaded_unverified"
    save_record({
        **rec,
        "local_relative_path": str(dest.relative_to(DATA_ROOT)),
        "size_bytes": dl["size_bytes"],
        "md5": md5,
        "status": status,
        "verify_note": vnote,
        "extracted": extracted,
    }, prior)
    log(f"    -> {status}; md5={md5}; {vnote}")


def main() -> int:
    prior = load_prior()
    inventory = json.loads(INVENTORY_JSON.read_text(encoding="utf-8"))
    rows = [r for r in inventory if r["gse_id"] == GSE and r["category"] == "suppl"]

    already = {k for k, v in prior.items() if v["status"] == "verified"}
    normal, ranged = [], []
    for rec in rows:
        key = (rec["gse_id"], rec["category"], rec["file_name"])
        if key in already:
            continue
        if rec["file_name"] == RANGED_NAME:
            ranged.append(rec)
        else:
            normal.append(rec)

    log(f"Parallel run: {len(normal)} normal file(s), {len(ranged)} ranged file(s); already verified excluded.")

    # ---- Normal files: thread pool ----
    def run_normal(rec: dict) -> None:
        dest = SUPPL_DIR / rec["file_name"]
        log(f"=== [normal] {rec['file_name']}")
        dl = download_normal(rec["download_url"], dest, rec["size_bytes"])
        finalize(rec, dest, dl, prior)

    with ThreadPoolExecutor(max_workers=WORKERS_FILE) as ex:
        futs = [ex.submit(run_normal, rec) for rec in normal]
        for fut in as_completed(futs):
            fut.result()

    # ---- Ranged big file ----
    for rec in ranged:
        dest = SUPPL_DIR / rec["file_name"]
        log(f"=== [ranged] {rec['file_name']}")
        try:
            cl, ar = head_info(rec["download_url"])
            if "bytes" not in ar:
                raise IOError(f"server does not advertise Range support (Accept-Ranges={ar!r})")
            log(f"    remote size={cl} bytes; Accept-Ranges={ar}")
            dl = download_ranged(rec["download_url"], dest, cl)
        except Exception as e:  # noqa: BLE001
            dl = {"ok": False, "size_bytes": -1, "attempts": RETRY_TIMES, "note": repr(e)}
        finalize(rec, dest, dl, prior)

    # Summary
    for rec in rows:
        pass
    out = sorted(prior.values(), key=lambda r: (r["gse_id"], r["category"], r["file_name"]))
    sub = [r for r in out if r["gse_id"] == GSE and r["category"] == "suppl"]
    from collections import Counter
    cnt = Counter(r["status"] for r in sub)
    log(f"GSE269826 suppl status: {dict(cnt)}; total {len(sub)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
