# -*- coding: utf-8 -*-
"""
download_scrna_listing.py
-------------------------
Fetch and parse the GEO FTP directory listings (suppl/ and matrix/) for the three
single-cell ccRCC datasets defined in docs/study_protocol.md section 3.1.

Outputs an inventory JSON (and a readable CSV) describing every supplementary file:
  gse_id, category (suppl/matrix), file_name, size_bytes, file_type, download_url, status

Rules:
  - Only HTTPS access to https://ftp.ncbi.nlm.nih.gov/geo/series/...
  - Family folder = GSE<digits minus last 3>nnn (e.g. GSE159115 -> GSE159nnn).
  - Robust retries with backoff; directory HTML parsed for <a href> + size column.
  - No download of data here; this stage only inventories.

This script is read-only with respect to GEO; local writes go under
D:\\KIRC_IJMS\\data\\raw\\scRNA\\metadata\\.
"""

import os
import re
import sys
import json
import time
import html
from pathlib import Path

import requests

# ----------------------------------------------------------------------------
# Configuration (fixed: GSE numbers verified against study_protocol.md §3.1)
# ----------------------------------------------------------------------------
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series"
DATA_ROOT = Path(r"D:\KIRC_IJMS\data\raw\scRNA")
META_DIR = DATA_ROOT / "metadata"

DATASETS = ["GSE269826", "GSE159115", "GSE207493"]

CATEGORIES = ["suppl", "matrix", "soft"]
HEADERS = {"User-Agent": "KIRC_IJMS_scrna_downloader/1.0 (research; requests)"}
RETRY_TIMES = 5
RETRY_BACKOFF = 4.0
TIMEOUT = 60

# File type classification by suffix.
def classify(name: str) -> str:
    n = name.lower()
    if n.endswith(".h5ad"):
        return "h5ad"
    if n.endswith(".h5"):
        return "h5"
    if n.endswith(".rds.gz"):
        return "rds.gz"
    if n.endswith(".rds"):
        return "rds"
    if n.endswith(".tar.gz") or n.endswith(".tgz"):
        return "tar.gz"
    if n.endswith(".tar"):
        return "tar"
    if n.endswith(".mtx.gz"):
        return "mtx.gz"
    if n.endswith(".mtx"):
        return "mtx"
    if n.endswith(".csv.gz"):
        return "csv.gz"
    if n.endswith(".csv"):
        return "csv"
    if n.endswith(".tsv.gz"):
        return "tsv.gz"
    if n.endswith(".tsv"):
        return "tsv"
    if n.endswith(".gz"):
        return "gz"
    if n.endswith(".xlsx"):
        return "xlsx"
    if n.endswith(".txt"):
        return "txt"
    if n.endswith(".soft"):
        return "soft"
    if n.endswith(".matrix.txt.gz") or ".matrix" in n:
        return "series_matrix"
    return "other"


def family_prefix(gse: str) -> str:
    """GSE159115 -> GSE159nnn  (strip last 3 digits of the numeric suffix)."""
    m = re.match(r"^(GSE)(\d+)$", gse)
    if not m:
        raise ValueError(f"Bad GSE id: {gse}")
    digits = m.group(2)
    family = digits[:-3] if len(digits) > 3 else digits
    return f"GSE{family}nnn"


def fetch(url: str, session: requests.Session) -> str:
    last_err = None
    for attempt in range(1, RETRY_TIMES + 1):
        try:
            r = session.get(url, headers=HEADERS, timeout=TIMEOUT)
            if r.status_code == 200:
                return r.text
            if r.status_code == 404:
                return ""  # signal: directory does not exist
            last_err = f"HTTP {r.status_code}"
        except requests.RequestException as e:
            last_err = repr(e)
        wait = RETRY_BACKOFF * attempt
        print(f"  retry {attempt}/{RETRY_TIMES} for {url} ({last_err}); sleep {wait:.1f}s")
        time.sleep(wait)
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


# Match an Apache index row: <a href="NAME">NAME</a>  YYYY-MM-DD HH:MM  SIZE
# GEO index column order: Name, Last modified, Size (size appears AFTER date).
ROW_RE = re.compile(
    r'<a href="([^"]+)">([^<]+)</a>\s+(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2})?\s*([\d.]+[KMG]?|-)?',
    re.IGNORECASE,
)


def parse_index(text: str) -> list[dict]:
    """Return list of {file_name, size_bytes} from an HTML index page."""
    out = []
    if not text:
        return out
    for m in ROW_RE.finditer(text):
        href, name, _date, size_str = m.groups()
        href = html.unescape(href)
        name = html.unescape(name)
        # Skip parent dir and directories.
        if href in ("../", "/", "?C=N;O=D", "?C=M;O=A") or name in ("../", "/"):
            continue
        if href.endswith("/"):
            continue
        # Only keep actual file links (relative, non-scheme).
        if href.startswith("http") or href.startswith("?"):
            continue
        size_bytes = parse_size(size_str)
        out.append({"file_name": name, "size_bytes": size_bytes})
    return out


def parse_size(s: str | None) -> int:
    if not s or s == "-":
        return -1  # unknown
    s = s.strip()
    mult = 1
    if s[-1].upper() in ("K", "M", "G"):
        mult = {"K": 1024, "M": 1024**2, "G": 1024**3}[s[-1].upper()]
        s = s[:-1]
    try:
        return int(round(float(s) * mult))
    except ValueError:
        return -1


def main() -> int:
    META_DIR.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    inventory = []

    for gse in DATASETS:
        fam = family_prefix(gse)
        print(f"=== {gse} (family {fam}) ===")
        for cat in CATEGORIES:
            url = f"{BASE}/{fam}/{gse}/{cat}/"
            text = fetch(url, session)
            if text == "":
                print(f"  [{cat}] 404 (no directory)")
                continue
            rows = parse_index(text)
            print(f"  [{cat}] {len(rows)} file(s)")
            for row in rows:
                fname = row["file_name"]
                inventory.append(
                    {
                        "gse_id": gse,
                        "category": cat,
                        "file_name": fname,
                        "size_bytes": row["size_bytes"],
                        "file_type": classify(fname),
                        "download_url": f"{url}{fname}",
                        "status": "listed",
                    }
                )
            time.sleep(1.0)

    json_path = META_DIR / "scrna_inventory.json"
    csv_path = META_DIR / "scrna_inventory.csv"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(inventory, f, ensure_ascii=False, indent=2)

    # readable CSV
    import csv as _csv
    with open(csv_path, "w", encoding="utf-8-sig", newline="") as f:
        w = _csv.DictWriter(
            f,
            fieldnames=["gse_id", "category", "file_name", "size_bytes", "file_type", "download_url", "status"],
        )
        w.writeheader()
        for r in inventory:
            w.writerow(r)

    print(f"\nWrote {json_path}")
    print(f"Wrote {csv_path}")
    # Summary
    for gse in DATASETS:
        rows = [r for r in inventory if r["gse_id"] == gse]
        tot = sum(r["size_bytes"] for r in rows if r["size_bytes"] > 0)
        print(f"{gse}: {len(rows)} files, listed size ~{tot/1024/1024:.1f} MiB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
