# -*- coding: utf-8 -*-
"""
Shared helpers for bulk / immunotherapy raw-data download in KIRC_IJMS project.
Only writes under D:\\KIRC_IJMS\\data\\raw\\{bulk,immunotherapy}.
Python 3.14, stdlib + requests + pandas + numpy.
"""
import os
import re
import gzip
import hashlib
import time
import csv
import io
import requests
import pandas as pd

RAW_ROOT = r"D:\KIRC_IJMS\data\raw"
BULK_ROOT = os.path.join(RAW_ROOT, "bulk")
IMMUNO_ROOT = os.path.join(RAW_ROOT, "immunotherapy")

HEADERS = {
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) KIRC_IJMS/1.0 (research downloader)",
    "Accept": "*/*",
}

# TCGA sample-type codes (barcode positions 14-15)
TCGA_SAMPLE_TYPE = {
    "01": "Primary solid tumor",
    "02": "Recurrent solid tumor",
    "03": "Primary blood-derived cancer",
    "05": "Additional metastatic",
    "06": "Metastatic",
    "07": "Additional metastatic",
    "09": "Primary blood-derived cancer",
    "10": "Normal blood",
    "11": "Solid tissue normal",
    "12": "Normal tissue",
    "13": "Additional new primary",
    "14": "Additional new primary",
    "20": "Poorly differentiated tumor",
    "40": "Recurrent blood-derived cancer",
    "50": "Cell line",
    "60": "Cell line xenograft",
    "61": "Cell line xenograft",
    "90": "Frozen tumor",
}


def md5_file(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def download_file(url, dest, retries=3, timeout=60, min_bytes=1):
    """Stream download with retry. Returns (status, size_bytes, md5, note)."""
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) and os.path.getsize(dest) >= min_bytes:
        size = os.path.getsize(dest)
        return "open_existing", size, md5_file(dest), "file already present, reused"
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=timeout) as r:
                if r.status_code != 200:
                    last_err = f"HTTP {r.status_code}"
                    time.sleep(2 * attempt)
                    continue
                tmp = dest + ".part"
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        if chunk:
                            f.write(chunk)
                os.replace(tmp, dest)
            size = os.path.getsize(dest)
            if size < min_bytes:
                last_err = f"too small: {size} bytes"
                continue
            return "downloaded", size, md5_file(dest), f"downloaded attempt {attempt}"
        except Exception as e:  # noqa: BLE001
            last_err = repr(e)
            time.sleep(2 * attempt)
    return "failed", 0, "", f"after {retries} retries: {last_err}"


def open_text(path):
    """Return text stream: transparently handle .gz."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "rt", encoding="utf-8", errors="replace", newline="")


def read_table(path, sep="\t"):
    with open_text(path) as f:
        return pd.read_csv(f, sep=sep, dtype=str, low_memory=False)


def inspect_xena_matrix(path, sep="\t"):
    """
    Inspect a Xena genomic matrix: first column = feature/gene, remaining columns = samples.
    Returns sample_count, gene_count, note (first column name, header sample examples).
    """
    df = read_table(path, sep=sep)
    feature_col = df.columns[0]
    sample_cols = list(df.columns[1:])
    note = f"feature_col='{feature_col}'; examples={sample_cols[:3]}"
    return len(sample_cols), len(df), note, df[feature_col].astype(str).tolist()


def norm_barcode(x):
    """Normalize TCGA barcode to 15-char sample barcode (drop vial/portion suffix)."""
    m = re.match(r'(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2})', str(x))
    return m.group(1) if m else str(x)


def barcode_type_counts(sample_ids):
    """Classify TCGA barcodes by sample-type code. Returns dict code->count, note."""
    counts = {}
    unmatched = []
    for s in sample_ids:
        s = str(s)
        if s.startswith("TCGA-") and len(s) >= 15:
            code = s[13:15]
            counts[code] = counts.get(code, 0) + 1
        else:
            unmatched.append(s)
    parts = [f"{k}({TCGA_SAMPLE_TYPE.get(k, 'other')})={v}" for k, v in sorted(counts.items())]
    note = "; ".join(parts)
    if unmatched:
        note += f"; non-TCGA/unmatched={len(unmatched)} e.g. {unmatched[:3]}"
    tumor = sum(v for k, v in counts.items() if k in ("01", "02", "03", "05", "06", "07", "09", "20", "90"))
    normal = sum(v for k, v in counts.items() if k in ("10", "11", "12"))
    return {"codes": counts, "tumor": tumor, "normal": normal, "note": note}


def write_partial(rows, out_csv):
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    cols = ["dataset", "source", "file_name", "local_relative_path", "size_bytes", "md5",
            "sample_count", "gene_count", "download_url", "access_status", "verify_note"]
    with open(out_csv, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def log(msg, log_path):
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "a", encoding="utf-8") as f:
        f.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}\n")
    print(msg)
