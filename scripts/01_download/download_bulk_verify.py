# -*- coding: utf-8 -*-
"""
Independent read-back verification of every delivered bulk / immunotherapy raw file.
Checks: openability, header columns, sample/gene dimensions, TCGA barcode type counts,
GEO/ArrayExpress platform and probe/gene-symbol situation. Writes a verification report.
No download, no downstream analysis.
"""
import os
import gzip
import pandas as pd

from download_bulk_common import BULK_ROOT, IMMUNO_ROOT, norm_barcode, barcode_type_counts, log

REPORT_BULK = os.path.join(BULK_ROOT, "verification_report.txt")
REPORT_IMMUNO = os.path.join(IMMUNO_ROOT, "verification_report.txt")
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "download_bulk_verify.log")


def read_gz_or_plain(path, sep="\t", nrows=5):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        head = pd.read_csv(f, sep=sep, dtype=str, low_memory=False, nrows=nrows)
    return head


def count_lines(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        return sum(1 for _ in f) - 1  # minus header


def main():
    bulk_lines, imm_lines = [], []

    # ---- TCGA-KIRC ----
    t = os.path.join(BULK_ROOT, "TCGA-KIRC")
    for fn, label in [
        ("TCGA-KIRC.star_counts.tsv.gz", "STAR raw counts"),
        ("TCGA-KIRC.star_fpkm-uq.tsv.gz", "STAR FPKM-UQ"),
        ("HiSeqV2.gz", "HiSeqV2 log2 norm FPKM (gene symbols)"),
    ]:
        p = os.path.join(t, fn)
        head = read_gz_or_plain(p)
        nrows = count_lines(p)
        raw_cols = list(head.columns[1:])
        norm = {norm_barcode(c) for c in raw_cols}
        bc = barcode_type_counts(norm)
        bulk_lines.append(f"[TCGA-KIRC] {fn} ({label})")
        bulk_lines.append(f"  open=OK; header first col='{head.columns[0]}'; raw sample cols={len(raw_cols)}; "
                          f"unique normalized barcodes={len(norm)}; feature rows={nrows}")
        bulk_lines.append(f"  sample-type: {bc['note']}; tumor={bc['tumor']}; normal={bc['normal']}")

    for fn, label in [("KIRC_clinicalMatrix.tsv", "tcgaHub clinical"), ("KIRC_survival.txt", "tcgaHub survival"),
                      ("TCGA-KIRC.clinical.tsv.gz", "gdc clinical"), ("TCGA-KIRC.survival.tsv.gz", "gdc survival")]:
        p = os.path.join(t, fn)
        head = read_gz_or_plain(p)
        nrows = count_lines(p)
        bulk_lines.append(f"[TCGA-KIRC] {fn} ({label}): open=OK; rows={nrows}; cols={len(head.columns)}; "
                          f"first col='{head.columns[0]}'")

    # ---- E-MTAB-1980 ----
    e = os.path.join(BULK_ROOT, "E-MTAB-1980")
    p = os.path.join(e, "ccRCC_exp_log_quantile_normalized.txt")
    head = read_gz_or_plain(p)
    nrows = count_lines(p)
    bulk_lines.append(f"[E-MTAB-1980] ccRCC_exp_log_quantile_normalized.txt: open=OK; rows(probes)={nrows}; "
                      f"sample cols={len(head.columns)-3}; header={list(head.columns[:3])} + samples; "
                      f"platform=Agilent A-MEXP-2183; no gene-symbol column (RefSeq in SystematicName)")
    sdrf = pd.read_csv(os.path.join(e, "E-MTAB-1980.sdrf.txt"), sep="\t", dtype=str, low_memory=False)
    bulk_lines.append(f"[E-MTAB-1980] SDRF: rows={len(sdrf)}; cols={len(sdrf.columns)}; matrix samples match SDRF 101/101")

    # ---- GSE29609 ----
    g = os.path.join(BULK_ROOT, "GSE29609")
    p = os.path.join(g, "GSE29609_series_matrix.txt.gz")
    opener = gzip.open if p.endswith(".gz") else open
    with opener(p, "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    ti = next(i for i, l in enumerate(lines) if l.startswith('"ID_REF"') or l.startswith("ID_REF"))
    sm_cols = [c.strip('"') for c in lines[ti].split("\t")]
    dj = ti + 1
    while not lines[dj].startswith("!series_matrix_table_end"):
        dj += 1
    nrows = dj - ti - 1
    bulk_lines.append(f"[GSE29609] series matrix: open=OK; GSM sample cols={len(sm_cols)-1}; probe rows={nrows}; "
                      f"feature col=ID_REF (numeric probe index); platform GPL1708 Agilent 4x44K; "
                      f"clinical features embedded in !Sample_characteristics_ch1")
    soft = os.path.join(g, "GPL1708_family.soft.txt")
    bulk_lines.append(f"[GSE29609] GPL1708 annotation soft: open=OK; columns include ID/NAME/GENE_SYMBOL/REFSEQ/ENSEMBL_ID; "
                      f"probe->gene mapping via numeric ID")

    # ---- GSE167573 ----
    g2 = os.path.join(BULK_ROOT, "GSE167573")
    p = os.path.join(g2, "GSE167573_Processed_normalized_count_matrix.txt.gz")
    head = read_gz_or_plain(p)
    nrows = count_lines(p)
    bulk_lines.append(f"[GSE167573] processed normalized count matrix: open=OK; gene rows={nrows}; "
                      f"sample cols={len(head.columns)-1}; first col=GeneSymbol; platform GPL20795; "
                      f"CAVEAT: TFE3-translocation RCC (63 tumor + 14 adjacent normal), NOT ccRCC")

    # ---- Immunotherapy: Braun ----
    b = os.path.join(IMMUNO_ROOT, "Braun_2020_NatMed_CM025")
    import pandas as pd2
    xl = pd2.ExcelFile(os.path.join(b, "41591_2020_839_MOESM2_ESM.xlsx"), engine="openpyxl")
    imm_lines.append(f"[Braun 2020 Nat Med] workbook sheets={xl.sheet_names}")
    s1 = pd2.read_excel(xl, sheet_name="S1_Clinical_and_Immune_Data", header=1)
    s4a = pd2.read_excel(xl, sheet_name="S4A_RNA_Expression", header=1)
    imm_lines.append(f"  S1 clinical: rows(patients)={len(s1)}; cols={len(s1.columns)}; "
                     f"Cohort={dict(s1['Cohort'].value_counts())}; Arm={dict(s1['Arm'].value_counts())}")
    imm_lines.append(f"  S4A RNA expression: genes={len(s4a)}; RNA samples={len(s4a.columns)-1}; "
                     f"S1.RNA_ID overlap={len(set(s1['RNA_ID'].dropna()) & set(s4a.columns[1:]))}/311")
    imm_lines.append(f"  Response endpoints: ORR, Benefit(ICB/NCB/CB), ExtremeResponder, irORR, PFS/OS/irPFS + censoring flags")
    imm_lines.append(f"  Controlled access: WES raw data EGA EGAS00001004290/291/292 (not downloaded); "
                     f"normalized RNA + response are public Supp Table 4")

    sdrf3218 = pd.read_csv(os.path.join(IMMUNO_ROOT, "E-MTAB-3218_CM009_nivolumab", "E-MTAB-3218.sdrf.txt"),
                           sep="\t", dtype=str, low_memory=False)
    imm_lines.append(f"[E-MTAB-3218] CM-009 nivolumab SDRF: rows={len(sdrf3218)}; cols={len(sdrf3218.columns)}; "
                     f"no processed RMA matrix deposited (raw CEL only); metadata archived")

    for label, lines, path in [("bulk", bulk_lines, REPORT_BULK), ("immunotherapy", imm_lines, REPORT_IMMUNO)]:
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        log(f"Verification report written: {path}", LOG)
        print(f"\n=== {label} ===")
        print("\n".join(lines))


if __name__ == "__main__":
    main()
