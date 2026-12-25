# -*- coding: utf-8 -*-
"""
Task B: external validation bulk cohorts.
- E-MTAB-1980  : ArrayExpress processed array matrix + IDF/SDRF (101 ccRCC tumors)
- GSE29609     : GEO series matrix (39 ccRCC, GPL1708 Agilent) + GPL1708 platform annotation
- GSE167573    : GEO series matrix metadata + processed normalized count matrix (TFE3-tRCC, caveat recorded)
RAW.tar / per-sample raw array files are NOT downloaded (scope: processed expression + metadata).
Writes partial manifest: data/raw/bulk/partials/external.csv
"""
import os
import re
import io
import gzip
import zipfile
import sys
import requests
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from download_bulk_common import BULK_ROOT, download_file, read_table, write_partial, log

PARTIAL = os.path.join(BULK_ROOT, "partials", "external.csv")
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "download_bulk_external.log")

EBI = "https://ftp.ebi.ac.uk/pub/databases/arrayexpress/data/experiment/MTAB"


def parse_geo_series_matrix(path):
    """Return metadata dict and (header, table_rows) for a GEO series_matrix file."""
    with open(path, "rt", encoding="utf-8", errors="replace", newline="") if not path.endswith(".gz") \
            else gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        lines = f.read().splitlines()
    meta = {}
    table_start = table_end = None
    for i, l in enumerate(lines):
        if l.startswith("!series_matrix_table_begin"):
            table_start = i + 1
        elif l.startswith("!series_matrix_table_end"):
            table_end = i
        elif l.startswith("!Sample_geo_accession"):
            meta["gsm"] = re.findall(r'"([^"]+)"', l)
        elif l.startswith("!Sample_title"):
            meta["title"] = re.findall(r'"([^"]+)"', l)
        elif l.startswith("!Sample_platform_id"):
            meta["platform"] = re.findall(r'"([^"]+)"', l)
        elif l.startswith("!Series_platform_id"):
            meta.setdefault("series_platform", re.findall(r'"([^"]+)"', l))
    header = lines[table_start] if table_start is not None else ""
    n_rows = (table_end - table_start - 1) if table_start is not None and table_end is not None else 0
    cols = [c.strip('"') for c in header.split("\t")]
    meta["table_columns"] = len(cols) - 1
    meta["table_rows"] = n_rows
    meta["first_feature_col"] = cols[0] if cols else ""
    return meta, lines


def main():
    rows = []

    # ---------- E-MTAB-1980 ----------
    d = os.path.join(BULK_ROOT, "E-MTAB-1980")
    base = f"{EBI}/E-MTAB-1980"
    em1980 = [
        ("E-MTAB-1980.idf.txt", f"{base}/E-MTAB-1980.idf.txt", "investigation design file"),
        ("E-MTAB-1980.sdrf.txt", f"{base}/E-MTAB-1980.sdrf.txt", "sample metadata (SDRF)"),
        ("E-MTAB-1980.processed.1.zip", f"{base}/E-MTAB-1980.processed.1.zip", "processed expression zip"),
    ]
    em_meta = {}
    for fname, url, note in em1980:
        dest = os.path.join(d, fname)
        log(f"[E-MTAB-1980] {fname} <- {url}", LOG)
        status, size, md5, vnote = download_file(url, dest)
        sc = gc = ""
        if status in ("downloaded", "open_existing"):
            if fname.endswith(".sdrf.txt"):
                df = read_table(dest)
                sc = len(df)
                em_meta["sdrf_samples"] = sc
                vnote = f"SDRF rows={sc}; columns={len(df.columns)}; header={list(df.columns)[:6]}"
            elif fname.endswith(".idf.txt"):
                vnote = "IDF investigation description; 101 ccRCC samples per Study description."
            else:
                vnote = "zip holds ccRCC_exp_log_quantile_normalized.txt (processed log quantile-normalized Agilent array matrix)"
        rows.append({
            "dataset": "E-MTAB-1980", "source": "EMBL-EBI ArrayExpress",
            "file_name": fname, "local_relative_path": os.path.relpath(dest, BULK_ROOT),
            "size_bytes": size, "md5": md5, "sample_count": sc, "gene_count": gc,
            "download_url": url, "access_status": status, "verify_note": note + " " + vnote,
        })
    # extract processed matrix from zip
    zpath = os.path.join(d, "E-MTAB-1980.processed.1.zip")
    if os.path.exists(zpath):
        zf = zipfile.ZipFile(zpath)
        inner = zf.namelist()[0]
        matrix_path = os.path.join(d, inner)
        with open(matrix_path, "wb") as out:
            out.write(zf.read(inner))
        df = pd.read_csv(matrix_path, sep="\t", dtype=str, low_memory=False)
        sample_cols = [c for c in df.columns if re.match(r"^ccRCC-\d+", c)]
        sc, gc = len(sample_cols), len(df)
        vnote = (f"columns: REF(probe), Feature Numbers, SystematicName(RefSeq), {sc} sample columns; "
                 f"rows={gc}; Agilent A-MEXP-2183 platform; no gene-symbol column (RefSeq in SystematicName)")
        rows.append({
            "dataset": "E-MTAB-1980", "source": "EMBL-EBI ArrayExpress (extracted from processed zip)",
            "file_name": inner, "local_relative_path": os.path.relpath(matrix_path, BULK_ROOT),
            "size_bytes": os.path.getsize(matrix_path), "md5": "",
            "sample_count": sc, "gene_count": gc,
            "download_url": f"{base}/E-MTAB-1980.processed.1.zip",
            "access_status": "extracted", "verify_note": vnote,
        })

    # ---------- GSE29609 ----------
    d = os.path.join(BULK_ROOT, "GSE29609")
    gse29609 = [
        ("GSE29609_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29609/matrix/GSE29609_series_matrix.txt.gz",
         "GEO series matrix: processed Agilent array expression + clinical metadata"),
        ("GPL1708_family.soft.txt",
         "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL1708&targ=self&form=text&view=full",
         "GPL1708 platform annotation (probe -> gene/RefSeq); FTP annot/soft dir 404, retrieved via acc.cgi text endpoint"),
    ]
    for fname, url, note in gse29609:
        dest = os.path.join(d, fname)
        log(f"[GSE29609] {fname} <- {url}", LOG)
        status, size, md5, vnote = download_file(url, dest)
        sc = gc = ""
        if status in ("downloaded", "open_existing") and fname.endswith(".gz"):
            meta, _ = parse_geo_series_matrix(dest)
            sc = len(meta.get("gsm", []))
            gc = meta.get("table_rows", "")
            vnote = (f"GSM samples={sc}; platform={meta.get('platform', meta.get('series_platform'))}; "
                     f"probe rows={gc}; feature col={meta.get('first_feature_col')}; "
                     "clinical metadata (age, TNM, Fuhrman, progression, death, survival time) embedded in series matrix !Sample_characteristics_ch1")
        elif status in ("downloaded", "open_existing"):
            with open(dest, "rt", encoding="utf-8", errors="replace") as f:
                head = f.readline()
            gc = ""
            vnote = f"platform annotation soft text; first line={head[:120]}"
        rows.append({
            "dataset": "GSE29609", "source": "NCBI GEO",
            "file_name": fname, "local_relative_path": os.path.relpath(dest, BULK_ROOT),
            "size_bytes": size, "md5": md5, "sample_count": sc, "gene_count": gc,
            "download_url": url, "access_status": status, "verify_note": note + " " + vnote,
        })
    # RAW.tar documented but not downloaded
    rows.append({
        "dataset": "GSE29609", "source": "NCBI GEO (NOT downloaded)",
        "file_name": "GSE29609_RAW.tar (505.6 MB per-sample raw Agilent files)",
        "local_relative_path": "", "size_bytes": "", "md5": "", "sample_count": "", "gene_count": "",
        "download_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29609/suppl/GSE29609_RAW.tar",
        "access_status": "not_downloaded_raw",
        "verify_note": "Per-sample raw array files; processed expression already in series matrix. Raw tar excluded per scope (no raw reprocessing in this task).",
    })

    # ---------- GSE167573 ----------
    d = os.path.join(BULK_ROOT, "GSE167573")
    gse167573 = [
        ("GSE167573_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167573/matrix/GSE167573_series_matrix.txt.gz",
         "GEO series matrix metadata (table empty; expression in suppl processed matrix)"),
        ("GSE167573_Processed_normalized_count_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167573/suppl/GSE167573_Processed_normalized_count_matrix.txt.gz",
         "Processed normalized count matrix (GeneSymbol rows)"),
    ]
    for fname, url, note in gse167573:
        dest = os.path.join(d, fname)
        log(f"[GSE167573] {fname} <- {url}", LOG)
        status, size, md5, vnote = download_file(url, dest)
        sc = gc = ""
        if status in ("downloaded", "open_existing") and "series_matrix" in fname:
            meta, _ = parse_geo_series_matrix(dest)
            sc = len(meta.get("gsm", []))
            vnote = (f"GSM samples={sc}; platform={meta.get('platform', meta.get('series_platform'))}; "
                     "series matrix expression table empty; clinical (tissue, age, sex, T/N/M stage, OS time/status) in characteristics")
        elif status in ("downloaded", "open_existing"):
            df = read_table(dest)
            sample_cols = list(df.columns[1:])
            sc, gc = len(sample_cols), len(df)
            vnote = f"GeneSymbol rows={gc}; sample columns={sc}; examples={sample_cols[:3]}"
        rows.append({
            "dataset": "GSE167573", "source": "NCBI GEO",
            "file_name": fname, "local_relative_path": os.path.relpath(dest, BULK_ROOT),
            "size_bytes": size, "md5": md5, "sample_count": sc, "gene_count": gc,
            "download_url": url, "access_status": status, "verify_note": note + " " + vnote,
        })
    rows.append({
        "dataset": "GSE167573", "source": "scope caveat",
        "file_name": "subtype_note.txt", "local_relative_path": "", "size_bytes": "", "md5": "",
        "sample_count": "", "gene_count": "", "download_url": "", "access_status": "note",
        "verify_note": "Caveat: GSE167573 = TFE3-translocation RCC (63 tumor + 14 adjacent normal), NOT clear-cell RCC; "
                       "use only as secondary/exploratory cohort, not primary ccRCC external validation.",
    })

    write_partial(rows, PARTIAL)
    log(f"Partial manifest written: {PARTIAL}", LOG)


if __name__ == "__main__":
    main()
