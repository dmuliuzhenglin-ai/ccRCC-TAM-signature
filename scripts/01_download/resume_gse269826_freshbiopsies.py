# -*- coding: utf-8 -*-
"""
resume_gse269826_freshbiopsies.py
Single-connection, rate-limited resume + assembly for the GSE269826 main object.

The earlier parallel chunker wrote 64 MiB segments:
  GSE269826_Freshbiopsies.rds.gz.seg0 ... segN
This script reuses every good segment, downloads only missing/incomplete ones
with HTTP Range (one connection, gentle sleep, optional bandwidth cap), then
concatenates them in order, verifies total length and gzip integrity, and writes
the final GSE269826_Freshbiopsies.rds.gz.

Run this ONLY when no heavy R analysis is active.
"""
import os
import gzip
import time
import math
import requests

URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269826/suppl/"
       "GSE269826_Freshbiopsies.rds.gz")
DEST_DIR = r"D:/KIRC_IJMS/data/raw/scRNA/GSE269826/suppl"
SEG_MB = 64
SEG_BYTES = SEG_MB * 1024 * 1024
SLEEP_BETWEEN = 1.5          # seconds, keep it gentle
RATE_CAP_BPS = 8 * 1024 * 1024   # cap ~8 MB/s per request (0 = no cap)
HEADERS = {"User-Agent": "KIRC_IJMS_resume/1.0 (research; single-connection)"}


def remote_length():
    h = requests.head(URL, headers=HEADERS, timeout=60, allow_redirects=True)
    h.raise_for_status()
    return int(h.headers["Content-Length"])


def download_range(seg_path, start, end):
    """Download bytes [start, end] inclusive with a single connection."""
    headers = dict(HEADERS)
    headers["Range"] = f"bytes={start}-{end}"
    tmp = seg_path + ".tmp"
    t0 = time.time()
    with requests.get(URL, headers=headers, stream=True, timeout=120) as r:
        if r.status_code != 206:
            raise RuntimeError(f"expected 206, got {r.status_code}")
        with open(tmp, "wb") as f:
            written = 0
            for chunk in r.iter_content(1024 * 256):
                if not chunk:
                    continue
                f.write(chunk)
                written += len(chunk)
                if RATE_CAP_BPS:
                    expected = written / RATE_CAP_BPS
                    elapsed = time.time() - t0
                    if elapsed < expected:
                        time.sleep(expected - elapsed)
    os.replace(tmp, seg_path)
    return os.path.getsize(seg_path)


def main():
    total = remote_length()
    n_seg = math.ceil(total / SEG_BYTES)
    print(f"remote total={total} bytes, segments={n_seg}")

    for i in range(n_seg):
        start = i * SEG_BYTES
        end = min(start + SEG_BYTES - 1, total - 1)
        expect = end - start + 1
        seg_path = os.path.join(DEST_DIR, f"GSE269826_Freshbiopsies.rds.gz.seg{i}")
        if os.path.exists(seg_path) and os.path.getsize(seg_path) == expect:
            print(f"seg{i} ok ({expect} bytes), skip")
            continue
        got = download_range(seg_path, start, end)
        print(f"seg{i} downloaded {got} bytes (expected {expect})")
        if got != expect:
            raise RuntimeError(f"seg{i} size mismatch")
        time.sleep(SLEEP_BETWEEN)

    final = os.path.join(DEST_DIR, "GSE269826_Freshbiopsies.rds.gz")
    with open(final, "wb") as out:
        for i in range(n_seg):
            with open(os.path.join(DEST_DIR, f"GSE269826_Freshbiopsies.rds.gz.seg{i}"), "rb") as f:
                while True:
                    b = f.read(1024 * 1024)
                    if not b:
                        break
                    out.write(b)
    if os.path.getsize(final) != total:
        raise RuntimeError("assembled length mismatch")

    # gzip integrity check
    with gzip.open(final, "rb") as f:
        chunk_count = 0
        while f.read(1024 * 1024):
            chunk_count += 1
    print(f"ASSEMBLY OK: {final} size={os.path.getsize(final)} gzip blocks read={chunk_count}")


if __name__ == "__main__":
    main()
