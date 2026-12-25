# -*- coding: utf-8 -*-
"""
download_scrna_manifest.py
--------------------------
Assemble the final per-file manifest for the three downloaded ccRCC single-cell
datasets from metadata/scrna_download_results.json (produced by
download_scrna_download.py).

Output: D:\\KIRC_IJMS\\data\\raw\\scRNA\\manifest.csv

Columns (per task spec):
  dataset, gse_id, sample_or_file, file_name, local_relative_path, size_bytes,
  md5, file_type, download_url, status, verify_note
"""

import csv
import json
from pathlib import Path

DATA_ROOT = Path(r"D:\KIRC_IJMS\data\raw\scRNA")
META_DIR = DATA_ROOT / "metadata"
RESULTS_JSON = META_DIR / "scrna_download_results.json"
MANIFEST_CSV = DATA_ROOT / "manifest.csv"

DATASET_LABEL = {
    "GSE269826": "ccRCC discovery cohort (GSE269826)",
    "GSE159115": "RCC atlas normal+independent validation (GSE159115)",
    "GSE207493": "second validation scRNA+scATAC (GSE207493)",
}

FIELD = [
    "dataset", "gse_id", "sample_or_file", "file_name", "local_relative_path",
    "size_bytes", "md5", "file_type", "download_url", "status", "verify_note",
]


def main() -> int:
    results = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))

    rows = []
    for r in results:
        gse = r["gse_id"]
        fname = r["file_name"]
        if r["category"] in ("matrix", "soft"):
            sample_or_file = f"metadata_{r['category']}"
        else:
            sample_or_file = Path(fname).stem
        size_bytes = r["size_bytes"] if r["size_bytes"] and r["size_bytes"] > 0 else ""
        rows.append({
            "dataset": DATASET_LABEL.get(gse, gse),
            "gse_id": gse,
            "sample_or_file": sample_or_file,
            "file_name": fname,
            "local_relative_path": r.get("local_relative_path", ""),
            "size_bytes": size_bytes,
            "md5": r.get("md5", ""),
            "file_type": r["file_type"],
            "download_url": r["download_url"],
            "status": r["status"],
            "verify_note": r.get("verify_note", ""),
        })

    # stable sort by gse / file_name
    rows.sort(key=lambda x: (x["gse_id"], x["file_name"]))

    with open(MANIFEST_CSV, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELD)
        w.writeheader()
        w.writerows(rows)

    # Console summary
    for gse in ["GSE269826", "GSE159115", "GSE207493"]:
        sub = [x for x in rows if x["gse_id"] == gse]
        ok = [x for x in sub if x["status"] in ("verified", "downloaded_unverified")]
        tot = sum(int(x["size_bytes"]) for x in ok if x["size_bytes"] != "")
        print(f"{gse}: {len(sub)} records, {len(ok)} downloaded, ~{tot/1024/1024:.1f} MiB")
    print(f"Wrote {MANIFEST_CSV}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
