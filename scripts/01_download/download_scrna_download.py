# -*- coding: utf-8 -*-
"""
download_scrna_download.py
--------------------------
Download the supplementary files and series-matrix/SOFT metadata for the three
ccRCC single-cell GEO datasets (study_protocol.md §3.1), keep the original
compressed archives, decompress one copy into a sibling ``extracted`` folder,
and verify readability.

Datasets (GSE numbers fixed, verified against protocol):
  GSE269826  - main discovery cohort (22 Seurat rds.gz + 2 matrix + 1 soft)
  GSE159115  - normal control / independent validation (RAW.tar + anno csv.gz)
  GSE207493  - second validation (scRNA tar.gz + scATAC tar.gz; scATAC deferred)

Scope rules enforced here:
  - Only writes under D:\\KIRC_IJMS\\data\\raw\\scRNA\\ (and logs under scripts).
  - Metadata (series matrix / family soft.gz) downloaded for every dataset.
  - GSE207493 scATAC-seq.tar.gz (~36 GiB) is deferred per protocol; recorded in
    the results with status "deferred" and its listed size, not downloaded.
  - No downstream analysis; no bulk data downloaded.

Stages:
  1. Read metadata/scrna_inventory.json (produced by download_scrna_listing.py).
  2. Download each selected file (.part resume, retries, MD5, size check, log).
  3. Extract a copy into extracted/<...>; record archive member listing.
  4. Verify readability: RDS via R helper, h5/h5ad via h5py, mtx header dims,
     csv via pandas, tar member count, gzip integrity otherwise.
  5. Write metadata/scrna_download_results.json consumed by the manifest script.
"""

import os
import sys
import json
import time
import gzip
import hashlib
import tarfile
import zipfile
import subprocess
import threading
from pathlib import Path

import requests
import pandas as pd
import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent))
from download_scrna_deep_extract import deep_extract  # noqa: E402

# ----------------------------------------------------------------------------
# Fixed configuration
# ----------------------------------------------------------------------------
DATA_ROOT = Path(r"D:\KIRC_IJMS\data\raw\scRNA")
META_DIR = DATA_ROOT / "metadata"
INVENTORY_JSON = META_DIR / "scrna_inventory.json"
RESULTS_JSON = META_DIR / "scrna_download_results.json"
LOG_PATH = Path(r"D:\KIRC_IJMS\scripts\01_download\download_scrna.log")
RSCRIPT = Path(r"D:\R\R-4.4.3\bin\Rscript.exe")
RDS_VERIFIER = Path(r"D:\KIRC_IJMS\scripts\01_download\download_scrna_verify_rds.R")

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series"
HEADERS = {"User-Agent": "KIRC_IJMS_scrna_downloader/1.0 (research; requests)",
           "Accept-Encoding": "identity"}
CHUNK = 256 * 1024
RETRY_TIMES = 6
RETRY_BACKOFF = 5.0
TIMEOUT = 30
STREAM_TIMEOUT = (30, 30)  # (connect, read) seconds
# Independent watchdog: if the on-disk part does not grow for this many seconds,
# the socket is assumed half-open (read timeout can be ignored by urllib3) and the
# response is closed so the next attempt can resume from the part file.
WATCHDOG = 40.0
# Crawl watchdog: a window below this many bytes counts as a degraded connection.
CRAWL_MIN_BYTES = 256 * 1024
CRAWL_WINDOW = 20.0

# Datasets and inclusion policy.
META_CATS = {"matrix", "soft"}
# GSE207493: download only the scRNA archive; scATAC is deferred.
DEFER_KEYWORDS = {"GSE207493": ["scATAC"]}
SCRNA_ONLY_KEYWORDS = {"GSE207493": ["scRNA"]}


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def family_prefix(gse: str) -> str:
    import re
    m = re.match(r"^(GSE)(\d+)$", gse)
    digits = m.group(2)
    family = digits[:-3] if len(digits) > 3 else digits
    return f"GSE{family}nnn"


# ----------------------------------------------------------------------------
# Selection
# ----------------------------------------------------------------------------
def is_deferred(rec: dict) -> bool:
    kws = DEFER_KEYWORDS.get(rec["gse_id"])
    if not kws:
        return False
    return any(k in rec["file_name"] for k in kws)


def selected(rec: dict) -> bool:
    if rec["category"] in META_CATS:
        return True
    kws = SCRNA_ONLY_KEYWORDS.get(rec["gse_id"])
    if kws:
        return any(k in rec["file_name"] for k in kws)
    return True


# ----------------------------------------------------------------------------
# Download
# ----------------------------------------------------------------------------
def remote_size(session: requests.Session, url: str) -> int:
    try:
        h = session.head(url, headers=HEADERS, timeout=TIMEOUT, allow_redirects=True)
        cl = h.headers.get("Content-Length")
        if cl and h.status_code == 200:
            return int(cl)
    except requests.RequestException:
        pass
    return -1


def md5_file(path: Path, buf: int = 1024 * 1024) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(buf)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def download_one(url: str, dest: Path, expect_size: int) -> dict:
    """Download with resume + retry + independent stall watchdog.

    Size is validated against the remote Content-Length (authoritative); the
    rounded listing ``expect_size`` is only a fallback when Content-Length is
    absent.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    remote_cl = remote_size(requests.Session(), url)

    # Already complete?
    if dest.exists():
        cur = dest.stat().st_size
        if (remote_cl < 0 and (expect_size < 0 or cur == expect_size)) or (remote_cl >= 0 and cur == remote_cl):
            return {"ok": True, "size_bytes": cur, "note": "already present, skipped"}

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
            if have > 0 and resp.status_code == 206:
                mode = "ab"
            else:
                mode = "wb"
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
            win_start = t0
            win_bytes = 0

            def watchdog() -> None:
                """Abort the stream if the part stops growing for WATCHDOG seconds."""
                last_seen = have
                while not stop.wait(WATCHDOG):
                    try:
                        now_size = part.stat().st_size if part.exists() else 0
                    except OSError:
                        now_size = last_seen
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
                    win_bytes += len(chunk)
                    now = time.time()
                    if written % (64 * 1024 * 1024) < CHUNK:
                        speed = written / 1024 / 1024 / max(now - t0, 1e-6)
                        log(f"    {dest.name}: {written/1024/1024:.1f} MiB ({speed:.1f} MiB/s)")
                    if now - win_start >= CRAWL_WINDOW:
                        if win_bytes < CRAWL_MIN_BYTES:
                            raise IOError(
                                f"crawl stall: {win_bytes/1024:.0f} KiB in "
                                f"{now - win_start:.0f}s; reconnecting"
                            )
                        win_start = now
                        win_bytes = 0
            stop.set()
            if total >= 0 and written != total:
                raise IOError(f"size mismatch: got {written}, total {total}")
            part.replace(dest)
            return {"ok": True, "size_bytes": written, "note": f"attempt {attempt}"}
        except (requests.RequestException, IOError, OSError) as e:
            stop.set()
            last_err = repr(e)
            log(f"    attempt {attempt}/{RETRY_TIMES} failed: {last_err}")
            time.sleep(RETRY_BACKOFF * attempt)
        finally:
            stop.set()
            if resp is not None:
                try:
                    resp.close()
                except Exception:  # noqa: BLE001
                    pass
    return {"ok": False, "size_bytes": -1, "note": f"failed after retries: {last_err}"}


# ----------------------------------------------------------------------------
# Extraction
# ----------------------------------------------------------------------------
def gunzip_copy(src: Path, dst: Path) -> dict:
    dst.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(src, "rb") as fi, open(dst, "wb") as fo:
        while True:
            chunk = fi.read(CHUNK)
            if not chunk:
                break
            fo.write(chunk)
    return {"extracted_path": str(dst), "members": 1}


def extract_tar(src: Path, dst_dir: Path) -> dict:
    dst_dir.mkdir(parents=True, exist_ok=True)
    members = []
    mode = "r:gz" if src.name.lower().endswith((".tar.gz", ".tgz")) else "r:"
    with tarfile.open(src, mode) as tf:
        members = [m.name for m in tf.getmembers() if m.isfile()]
        tf.extractall(dst_dir, filter="data")
    return {"extracted_path": str(dst_dir), "members": len(members), "member_names": members[:50]}


def extract_zip(src: Path, dst_dir: Path) -> dict:
    dst_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(src) as z:
        members = [n for n in z.namelist() if not n.endswith("/")]
        z.extractall(dst_dir)
    return {"extracted_path": str(dst_dir), "members": len(members), "member_names": members[:50]}


# ----------------------------------------------------------------------------
# Verification
# ----------------------------------------------------------------------------
def verify_h5(path: Path) -> dict:
    out = {"ok": False, "note": ""}
    try:
        with h5py.File(path, "r") as f:
            keys = list(f.keys())
            shape = None
            # Seurat h5 / anndata-style datasets.
            for cand in ("X", "counts", "matrix", "data"):
                if cand in f:
                    obj = f[cand]
                    if isinstance(obj, h5py.Dataset):
                        shape = list(obj.shape)
                    break
            # 10x-style: a child group holding barcodes + sparse matrix.
            if shape is None:
                for g in f.keys():
                    node = f[g]
                    if isinstance(node, h5py.Group) and "barcodes" in node:
                        bar = node["barcodes"].shape[0]
                        genes = None
                        for gfeat in ("genes", "features", "gene_names"):
                            if gfeat in node:
                                genes = node[gfeat].shape[0]
                                break
                        shape = [genes, bar]
                        break
            out["ok"] = True
            out["note"] = f"h5 open ok; top groups={keys}; shape={shape}"
    except Exception as e:  # noqa: BLE001
        out["note"] = f"h5 open failed: {e!r}"
    return out


def verify_h5_dir(dir_path: Path, limit: int = 3) -> dict:
    """Open the first few .h5/.h5ad members of an extracted archive folder."""
    files = sorted([p for p in dir_path.rglob("*") if p.suffix.lower() in (".h5", ".h5ad")])
    if not files:
        return {"ok": False, "note": "no h5/h5ad members found"}
    notes = []
    ok = True
    for p in files[:limit]:
        v = verify_h5(p)
        ok = ok and v["ok"]
        notes.append(f"{p.name}: {v['note']}")
    extra = f"; +{len(files) - len(files[:limit])} more h5" if len(files) > limit else ""
    return {"ok": ok, "note": f"h5 members={len(files)}; " + " | ".join(notes) + extra}


def verify_mtx_dir(dir_path: Path, limit: int = 3) -> dict:
    """Scan extracted archive for matrix.mtx(.gz); verify first few dims."""
    files = sorted(dir_path.rglob("matrix.mtx*"))
    files = [p for p in files if p.name.endswith((".mtx", ".mtx.gz"))]
    if not files:
        return {"ok": False, "note": "no mtx members found"}
    notes, ok = [], True
    for p in files[:limit]:
        v = verify_mtx(p)
        ok = ok and v["ok"]
        notes.append(f"{p.parent.name}: {v['note']}")
    extra = f"; +{len(files) - len(files[:limit])} more mtx" if len(files) > limit else ""
    return {"ok": ok, "note": f"mtx members={len(files)}; " + " | ".join(notes) + extra}


def verify_mtx(path: Path) -> dict:
    opener = gzip.open if path.name.endswith(".gz") else open
    try:
        with opener(path, "rt") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("%"):
                    continue
                parts = line.split()
                if len(parts) >= 3:
                    return {"ok": True, "note": f"mtx dims rows={parts[0]} cols={parts[1]} entries={parts[2]}"}
        return {"ok": False, "note": "mtx header dims not found"}
    except Exception as e:  # noqa: BLE001
        return {"ok": False, "note": f"mtx read failed: {e!r}"}


def verify_csv(path: Path) -> dict:
    try:
        df = pd.read_csv(path, compression="gzip" if path.name.endswith(".gz") else None)
        return {"ok": True, "note": f"csv shape={df.shape}"}
    except Exception as e:  # noqa: BLE001
        return {"ok": False, "note": f"csv read failed: {e!r}"}


def verify_rds(rds_path: Path) -> dict:
    if not RSCRIPT.exists():
        return {"ok": False, "note": "Rscript not found"}
    try:
        p = subprocess.run(
            [str(RSCRIPT), str(RDS_VERIFIER), str(rds_path)],
            capture_output=True, text=True, timeout=600,
        )
        out = p.stdout.strip().splitlines()
        if not out:
            return {"ok": False, "note": f"R no stdout; stderr={p.stderr[-300:]}"}
        info = json.loads(out[-1])
        if info.get("ok"):
            return {"ok": True, "note": f"RDS open ok; class={info['class']} genes={info['nrow']} cells={info['ncol']} meta={info['meta_ncol']}"}
        return {"ok": False, "note": f"RDS R open failed: {info.get('error')}"}
    except Exception as e:  # noqa: BLE001
        return {"ok": False, "note": f"R verify failed: {e!r}"}


def verify_txt(path: Path) -> dict:
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
        return {"ok": True, "note": f"text readable; lines={len(lines)}"}
    except Exception as e:  # noqa: BLE001
        return {"ok": False, "note": f"text read failed: {e!r}"}


def verify_extracted(rec: dict, extracted: dict) -> dict:
    """Dispatch verification on the extracted file(s)."""
    ft = rec["file_type"]
    ep = extracted.get("extracted_path")
    if not ep:
        return {"ok": False, "note": "nothing extracted"}
    ep_path = Path(ep)
    if ft == "rds.gz":
        return verify_rds(ep_path)
    if ft in ("h5ad", "h5"):
        return verify_h5(ep_path)
    if ft in ("mtx", "mtx.gz"):
        return verify_mtx(ep_path)
    if ft in ("csv", "csv.gz"):
        return verify_csv(ep_path)
    if ft == "txt":
        return verify_txt(ep_path)
    if ft in ("tar", "tar.gz", "zip"):
        n = extracted.get("members", 0)
        if ep_path.is_dir():
            h5 = list(ep_path.rglob("*.h5")) + list(ep_path.rglob("*.h5ad"))
            mtx = [p for p in ep_path.rglob("matrix.mtx*") if p.name.endswith((".mtx", ".mtx.gz"))]
            if h5:
                v = verify_h5_dir(ep_path)
            elif mtx:
                v = verify_mtx_dir(ep_path)
            else:
                v = {"ok": n > 0, "note": f"archive members={n}; no h5/mtx to open"}
            v["note"] = f"archive members={n}; {v['note']}"
            return v
        return {"ok": n > 0, "note": f"archive extracted; members={n}; sample={extracted.get('member_names', [])[:5]}"}
    # gz / soft / matrix / txt: gzip integrity already proven during gunzip.
    return {"ok": True, "note": "gzip decompressed; integrity ok (text/metadata)"}


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main() -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--gse", default=None, help="restrict to one GSE id")
    ap.add_argument("--category", default=None, help="restrict to one category (suppl/matrix/soft)")
    args = ap.parse_args()

    META_DIR.mkdir(parents=True, exist_ok=True)
    inventory = json.loads(INVENTORY_JSON.read_text(encoding="utf-8"))
    if args.gse:
        inventory = [r for r in inventory if r["gse_id"] == args.gse]
    if args.category:
        inventory = [r for r in inventory if r["category"] == args.category]

    # Persistent merge: retain prior records so subset re-runs do not wipe
    # results for other datasets/categories.
    prior = {}
    if RESULTS_JSON.exists():
        try:
            for r in json.loads(RESULTS_JSON.read_text(encoding="utf-8")):
                prior[(r["gse_id"], r["category"], r["file_name"])] = r
        except (json.JSONDecodeError, KeyError):
            prior = {}
    results = []
    merged = dict(prior)

    def flush_merged() -> None:
        out = sorted(merged.values(), key=lambda r: (r["gse_id"], r["category"], r["file_name"]))
        RESULTS_JSON.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")

    def record(rec: dict) -> None:
        results.append(rec)
        merged[(rec["gse_id"], rec["category"], rec["file_name"])] = rec
        flush_merged()

    # Order: metadata first, then cohort; within a cohort, smallest files first so
    # lightweight RDS objects verify early and the two large objects finish last.
    order = {"matrix": 0, "soft": 0, "GSE159115": 1, "GSE207493": 2, "GSE269826": 3}

    def rank(r: dict) -> tuple:
        if r["category"] in META_CATS:
            return (0, 0, 0)
        return (1, order.get(r["gse_id"], 9), r["size_bytes"])

    inventory.sort(key=rank)

    for rec in inventory:
        gse = rec["gse_id"]
        fname = rec["file_name"]
        url = rec["download_url"]
        log(f"=== {gse} [{rec['category']}] {fname}")

        # Deferred record.
        if is_deferred(rec):
            record({
                **rec,
                "local_relative_path": "",
                "size_bytes": -1,
                "md5": "",
                "status": "deferred",
                "verify_note": f"Deferred: archive ~{rec['size_bytes']/1024/1024/1024:.1f} GiB scATAC, oversized per protocol; listed only.",
                "extracted": {},
            })
            log(f"    deferred (oversized): {fname}")
            continue

        if not selected(rec):
            continue

        # Local target.
        if rec["category"] in META_CATS:
            local_dir = DATA_ROOT / "metadata"
        else:
            local_dir = DATA_ROOT / gse / "suppl"
        dest = local_dir / fname

        expect = rec["size_bytes"]
        dl = download_one(url, dest, expect)
        if not dl["ok"]:
            record({
                **rec,
                "local_relative_path": str(dest.relative_to(DATA_ROOT)),
                "size_bytes": -1, "md5": "", "status": "failed",
                "verify_note": dl["note"], "extracted": {},
            })
            continue

        md5 = md5_file(dest)

        # Extract a copy.
        ft = rec["file_type"]
        extracted = {}
        try:
            stem = dest.name
            # Archives first (must precede the generic .gz branch).
            if ft in ("tar", "tar.gz"):
                ex_dir = DATA_ROOT / gse / "extracted" / dest.stem.replace(".tar", "")
                extracted = extract_tar(dest, ex_dir)
                deep_extract(Path(extracted["extracted_path"]))
            elif ft == "zip":
                ex_dir = DATA_ROOT / gse / "extracted" / dest.stem
                extracted = extract_zip(dest, ex_dir)
                deep_extract(Path(extracted["extracted_path"]))
            elif ft in ("rds.gz", "csv.gz", "gz", "soft", "series_matrix") or stem.endswith(".gz"):
                # metadata/object gz: strip .gz
                out_name = stem[:-3] if stem.endswith(".gz") else stem
                if rec["category"] in META_CATS:
                    ex_dir = DATA_ROOT / "metadata" / "extracted"
                else:
                    ex_dir = DATA_ROOT / gse / "extracted"
                extracted = gunzip_copy(dest, ex_dir / out_name)
            else:
                extracted = {"extracted_path": str(dest)}
        except Exception as e:  # noqa: BLE001
            extracted = {"extracted_path": "", "members": 0, "error": repr(e)}

        vnote = ""
        v_ok = False
        if extracted.get("extracted_path"):
            v = verify_extracted(rec, extracted)
            v_ok = v["ok"]
            vnote = v["note"]
        else:
            vnote = f"extraction failed: {extracted.get('error', 'unknown')}"

        status = "verified" if v_ok else "downloaded_unverified"
        record({
            **rec,
            "local_relative_path": str(dest.relative_to(DATA_ROOT)),
            "size_bytes": dl["size_bytes"],
            "md5": md5,
            "status": status,
            "verify_note": vnote,
            "extracted": extracted,
        })
        log(f"    -> {status}; md5={md5}; {vnote}")

    flush_merged()
    log(f"Wrote {RESULTS_JSON}")

    # Summary
    out = sorted(merged.values(), key=lambda r: (r["gse_id"], r["category"], r["file_name"]))

    # Summary
    for gse in ["GSE269826", "GSE159115", "GSE207493"]:
        rows = [r for r in out if r["gse_id"] == gse]
        ok = [r for r in rows if r["status"] in ("verified", "downloaded_unverified")]
        tot = sum(r["size_bytes"] for r in ok if r["size_bytes"] > 0)
        log(f"{gse}: {len(rows)} records, {len(ok)} downloaded, ~{tot/1024/1024:.1f} MiB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
