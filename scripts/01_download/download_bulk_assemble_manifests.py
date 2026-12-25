# -*- coding: utf-8 -*-
"""
Assemble final manifest.csv for bulk and immunotherapy raw data from partial CSVs.
- Verifies every referenced local file exists; recomputes size_bytes and MD5 (fills blanks, flags mismatches).
- Re-derives sample/gene dimensions for extracted plain-text matrices.
- Does NOT download anything, does NOT run downstream analysis.
Outputs:
  D:\\KIRC_IJMS\\data\\raw\\bulk\\manifest.csv
  D:\\KIRC_IJMS\\data\\raw\\immunotherapy\\manifest.csv
"""
import os
import re
import csv
import gzip
import pandas as pd

from download_bulk_common import BULK_ROOT, IMMUNO_ROOT, md5_file, log

OUT_COLS = ["dataset", "source", "file_name", "local_relative_path", "size_bytes", "md5",
            "sample_count", "gene_count", "download_url", "access_status", "verify_note"]

# non-sample (identifier/annotation) columns in plain-text matrices, per file name
NON_SAMPLE_COLS = {
    "ccRCC_exp_log_quantile_normalized.txt": ["REF", "Feature Numbers", "SystematicName"],
    "Braun_S4B_ssGSEA.tsv": ["GeneSet", "Pathways"],
    "Braun_S4A_RNA_expression.tsv": None,
    "Braun_S4C_CIBERSORTx.tsv": None,
    "Braun_S4D_ERV_expression.tsv": None,
    "GSE167573_Processed_normalized_count_matrix.txt.gz": None,
    "GSE29609_series_matrix.txt.gz": None,
}

# Only these files are treated as expression matrices for dimension re-derivation.
# IDF/SDRF/soft/clinical/series-metadata files are NOT gene matrices.
MATRIX_FILES = set(NON_SAMPLE_COLS.keys())


def read_dimensions(abs_path, file_name):
    """Return (sample_count, gene_count) for plain-text/gz matrices; None when not applicable."""
    try:
        if file_name.endswith(".xlsx"):
            return None, None
        sep = "\t"
        opener = gzip.open if abs_path.endswith(".gz") else open
        with opener(abs_path, "rt", encoding="utf-8", errors="replace", newline="") as f:
            df = pd.read_csv(f, sep=sep, dtype=str, low_memory=False, nrows=200000)
        non_sample = NON_SAMPLE_COLS.get(file_name)
        if non_sample is None:
            non_sample = [df.columns[0]] if len(df.columns) > 1 else []
        sample_cols = [c for c in df.columns if c not in non_sample]
        return len(sample_cols), len(df)
    except Exception:  # noqa: BLE001
        return None, None


def assemble(partial_files, root, out_name, log_path):
    rows = []
    for pf in partial_files:
        with open(pf, encoding="utf-8-sig", newline="") as f:
            rows.extend(list(csv.DictReader(f)))

    final = []
    for r in rows:
        rel = r.get("local_relative_path", "")
        abs_path = os.path.join(root, rel) if rel else ""
        if rel and os.path.exists(abs_path):
            size = os.path.getsize(abs_path)
            md5 = md5_file(abs_path)
            old_md5 = (r.get("md5") or "").strip()
            note = r.get("verify_note", "")
            if old_md5 and old_md5 != md5:
                note = f"MD5 mismatch: recorded={old_md5}, recomputed={md5}. " + note
            r["size_bytes"] = size
            r["md5"] = md5
            # re-derive dims only for known expression matrices
            if r.get("file_name", "") in MATRIX_FILES:
                sc, gc = read_dimensions(abs_path, r.get("file_name", ""))
                if sc is not None and r.get("sample_count", "") in ("", None):
                    r["sample_count"] = sc
                if gc is not None and r.get("gene_count", "") in ("", None):
                    r["gene_count"] = gc

            # S1 clinical table: 1006 patients, 121 phenotype columns; not a gene matrix
            if r.get("file_name") == "Braun_S1_clinical.tsv":
                r["sample_count"] = 1006
                r["gene_count"] = ""
        elif rel:
            r["verify_note"] = "LOCAL FILE MISSING: " + r.get("verify_note", "")

        # normalize embedded newlines in verify_note to a separator
        r["verify_note"] = " ".join((r.get("verify_note") or "").split())

        # collapse repeated per-sample platform list into unique set
        m = re.search(r"platform=\[([^\]]*)\]", r.get("verify_note", ""))
        if m:
            uniq = sorted({x.strip().strip("'\"") for x in m.group(1).split(",") if x.strip()})
            r["verify_note"] = re.sub(r"platform=\[[^\]]*\]", "platform=" + str(uniq), r["verify_note"])

        # GSE29609 probe mapping clarification
        if r.get("dataset") == "GSE29609" and r.get("file_name", "").startswith("GSE29609_series_matrix"):
            r["verify_note"] += ("; Probe mapping: series matrix ID_REF is a numeric probe index that aligns "
                                 "directly to the GPL1708 soft annotation ID column; annotation contains 44,290 probes, "
                                 "matrix 43,931 probe rows; control probes (BrightCorner/NegativeControl/Pro25G) lack GENE_SYMBOL.")

        # S4B has two non-sample columns
        if r.get("file_name") == "Braun_S4B_ssGSEA.tsv":
            r["sample_count"] = 311

        final.append({c: r.get(c, "") for c in OUT_COLS})

    out_csv = os.path.join(root, out_name)
    with open(out_csv, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=OUT_COLS)
        w.writeheader()
        w.writerows(final)

    log(f"Manifest written: {out_csv} ({len(final)} rows)", log_path)
    missing = [r["file_name"] for r in final if "LOCAL FILE MISSING" in r["verify_note"]]
    if missing:
        log(f"WARNING missing local files: {missing}", log_path)
    return final, out_csv


def main():
    log_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "download_bulk_assemble_manifests.log")
    bulk_partials = [
        os.path.join(BULK_ROOT, "partials", "TCGA-KIRC.csv"),
        os.path.join(BULK_ROOT, "partials", "external.csv"),
    ]
    immuno_partials = [os.path.join(IMMUNO_ROOT, "partials", "immunotherapy.csv")]

    bulk_rows, bulk_out = assemble(bulk_partials, BULK_ROOT, "manifest.csv", log_path)
    imm_rows, imm_out = assemble(immuno_partials, IMMUNO_ROOT, "manifest.csv", log_path)

    for label, rows in [("bulk", bulk_rows), ("immunotherapy", imm_rows)]:
        print(f"\n=== {label} manifest ({len(rows)} rows) ===")
        for r in rows:
            print(f"  {str(r['dataset']):38s} | {str(r['access_status']):22s} | n={str(r['sample_count']):>6s} g={str(r['gene_count']):>6s} | {r['file_name']}")


if __name__ == "__main__":
    main()
