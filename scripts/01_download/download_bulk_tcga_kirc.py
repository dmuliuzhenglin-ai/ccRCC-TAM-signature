# -*- coding: utf-8 -*-
"""
Task A: TCGA-KIRC training cohort from UCSC Xena.
- Counts:        GDC Xena hub, STAR - Counts  (HTSeq counts on gdcV18 hub returned 503; fallback documented)
- Standardized:  GDC Xena hub STAR - FPKM-UQ; legacy tcgaHub HiSeqV2 (log2 normalized FPKM)
- Clinical:      tcgaHub KIRC_clinicalMatrix; gdcHub clinical.tsv (cross-check)
- Survival:      tcgaHub KIRC_survival.txt; gdcHub survival.tsv (cross-check)
Writes partial manifest: data/raw/bulk/partials/TCGA-KIRC.csv
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from download_bulk_common import (
    BULK_ROOT, download_file, read_table, inspect_xena_matrix,
    barcode_type_counts, norm_barcode, write_partial, log,
)

OUT_DIR = os.path.join(BULK_ROOT, "TCGA-KIRC")
PARTIAL = os.path.join(BULK_ROOT, "partials", "TCGA-KIRC.csv")
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "download_bulk_tcga_kirc.log")

FILES = [
    {
        "key": "star_counts",
        "url": "https://gdc.xenahubs.net/download/TCGA-KIRC.star_counts.tsv.gz",
        "file": "TCGA-KIRC.star_counts.tsv.gz",
        "kind": "matrix",
        "note": "GDC Xena hub STAR gene-level raw counts (Ensembl gene IDs).",
    },
    {
        "key": "star_fpkm_uq",
        "url": "https://gdc.xenahubs.net/download/TCGA-KIRC.star_fpkm-uq.tsv.gz",
        "file": "TCGA-KIRC.star_fpkm-uq.tsv.gz",
        "kind": "matrix",
        "note": "GDC Xena hub STAR FPKM-UQ normalized expression matrix.",
    },
    {
        "key": "hiseqv2",
        "url": "https://tcga.xenahubs.net/download/TCGA.KIRC.sampleMap/HiSeqV2.gz",
        "file": "HiSeqV2.gz",
        "kind": "matrix",
        "note": "Legacy tcgaHub IlluminaHiSeq V2 log2(norm FPKM) gene expression, gene symbols.",
    },
    {
        "key": "clinical",
        "url": "https://tcga.xenahubs.net/download/TCGA.KIRC.sampleMap/KIRC_clinicalMatrix",
        "file": "KIRC_clinicalMatrix.tsv",
        "kind": "clinical",
        "note": "tcgaHub clinicalMatrix (sampleID first column; phenotype fields).",
    },
    {
        "key": "survival",
        "url": "https://tcga.xenahubs.net/download/survival/KIRC_survival.txt",
        "file": "KIRC_survival.txt",
        "kind": "survival",
        "note": "Curated survival: sample, _PATIENT, OS, OS.time, DSS, DSS.time, PFI, PFI.time.",
    },
    {
        "key": "gdc_clinical",
        "url": "https://gdc.xenahubs.net/download/TCGA-KIRC.clinical.tsv.gz",
        "file": "TCGA-KIRC.clinical.tsv.gz",
        "kind": "clinical",
        "note": "GDC Xena hub phenotype table (cross-check against tcgaHub clinicalMatrix).",
    },
    {
        "key": "gdc_survival",
        "url": "https://gdc.xenahubs.net/download/TCGA-KIRC.survival.tsv.gz",
        "file": "TCGA-KIRC.survival.tsv.gz",
        "kind": "survival",
        "note": "GDC Xena hub survival table (cross-check).",
    },
]

# Documented unreachable HTSeq datasets (gdcV18 hub, HTTP 503 maintenance/capacity).
FAILED_ATTEMPTS = [
    {
        "url": "https://gdcV18.xenahubs.net/download/TCGA-KIRC.htseq_counts.tsv",
        "file": "TCGA-KIRC.htseq_counts.tsv (NOT downloaded)",
        "note": "gdcV18 hub HTTP 503 Service Unavailable (maintenance/capacity) from this network; "
                "HTSeq counts unavailable. Fallback: gdcHub STAR raw counts (star_counts.tsv.gz).",
    },
    {
        "url": "https://gdcV18.xenahubs.net/download/TCGA-KIRC.htseq_fpkm-uq.tsv",
        "file": "TCGA-KIRC.htseq_fpkm-uq.tsv (NOT downloaded)",
        "note": "gdcV18 hub HTTP 503; fallback: gdcHub STAR FPKM-UQ (star_fpkm-uq.tsv.gz).",
    },
]


def main():
    rows = []
    sample_sets = {}
    for spec in FILES:
        dest = os.path.join(OUT_DIR, spec["file"])
        log(f"[TCGA-KIRC] {spec['file']} <- {spec['url']}", LOG)
        status, size, md5, note = download_file(spec["url"], dest, retries=3)
        sc, gc, vnote = "", "", ""
        if status in ("downloaded", "open_existing"):
            try:
                if spec["kind"] == "matrix":
                    df = read_table(dest)
                    raw_cols = list(df.columns[1:])
                    norm = {norm_barcode(x) for x in raw_cols}
                    gc = len(df)
                    sc = len(raw_cols)
                    bar = barcode_type_counts(norm)
                    vnote = (f"feature_col='{df.columns[0]}'; raw sample cols={len(raw_cols)}; "
                             f"unique normalized barcodes={len(norm)}; {bar['note']}")
                    sample_sets[spec["key"]] = norm
                elif spec["kind"] == "clinical":
                    df = read_table(dest)
                    sc = len(df)
                    gc = len(df.columns)
                    ids = [norm_barcode(x) for x in df.iloc[:, 0].astype(str)]
                    vnote = f"sampleID col='{df.columns[0]}'; phenotype cols={len(df.columns)-1}; unique={len(set(ids))}"
                    sample_sets[spec["key"]] = set(ids)
                else:  # survival
                    df = read_table(dest)
                    sc = len(df)
                    gc = len(df.columns)
                    ids = [norm_barcode(x) for x in df.iloc[:, 0].astype(str)]
                    vnote = f"sample col='{df.columns[0]}'; survival cols={len(df.columns)-1}; unique={len(set(ids))}"
                    sample_sets[spec["key"]] = set(ids)
                log(f"  OK status={status} size={size} samples={sc} features={gc}", LOG)
            except Exception as e:  # noqa: BLE001
                vnote = f"verification error: {repr(e)}"
                log(f"  VERIFY ERROR {repr(e)}", LOG)
        rows.append({
            "dataset": "TCGA-KIRC",
            "source": "UCSC Xena (" + ("gdcHub" if "gdc.xenahubs" in spec["url"] else "tcgaHub") + ")",
            "file_name": spec["file"],
            "local_relative_path": os.path.relpath(dest, BULK_ROOT),
            "size_bytes": size,
            "md5": md5,
            "sample_count": sc,
            "gene_count": gc,
            "download_url": spec["url"],
            "access_status": status,
            "verify_note": spec["note"] + " " + vnote,
        })

    # overlap cross-checks (normalized 15-char barcodes)
    overlap_pairs = [
        ("counts ∩ gdc clinical", "star_counts", "gdc_clinical"),
        ("counts ∩ gdc survival", "star_counts", "gdc_survival"),
        ("counts ∩ tcga clinical", "star_counts", "clinical"),
        ("counts ∩ tcga survival", "star_counts", "survival"),
        ("HiSeqV2 ∩ tcga clinical", "hiseqv2", "clinical"),
        ("HiSeqV2 ∩ tcga survival", "hiseqv2", "survival"),
        ("FPKM-UQ ∩ counts", "star_fpkm_uq", "star_counts"),
    ]
    for label, a, b in overlap_pairs:
        if a in sample_sets and b in sample_sets:
            ov = len(sample_sets[a] & sample_sets[b])
            log(f"  {label} = {ov}", LOG)
            rows.append({
                "dataset": "TCGA-KIRC", "source": "internal cross-check",
                "file_name": f"overlap_{a}_vs_{b}.txt",
                "local_relative_path": "", "size_bytes": "", "md5": "",
                "sample_count": ov, "gene_count": "", "download_url": "",
                "access_status": "internal",
                "verify_note": f"{label}: {a} n={len(sample_sets[a])}, {b} n={len(sample_sets[b])}, overlap={ov} "
                               f"(barcodes normalized to 15-char TCGA sample barcode)",
            })

    for fa in FAILED_ATTEMPTS:
        rows.append({
            "dataset": "TCGA-KIRC", "source": "UCSC Xena gdcV18 hub (unreachable)",
            "file_name": fa["file"], "local_relative_path": "", "size_bytes": "", "md5": "",
            "sample_count": "", "gene_count": "", "download_url": fa["url"],
            "access_status": "unreachable_503", "verify_note": fa["note"],
        })

    write_partial(rows, PARTIAL)
    log(f"Partial manifest written: {PARTIAL}", LOG)


if __name__ == "__main__":
    main()
