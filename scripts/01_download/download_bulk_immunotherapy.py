# -*- coding: utf-8 -*-
"""
Task C: immunotherapy cohorts.
Primary public cohort: Braun et al. 2020 Nat Med (CheckMate 009/010/025, anti-PD-1 ccRCC),
DOI 10.1038/s41591-020-0839-y. Supplementary Table XLSX is open access:
  - S1 clinical/immune phenotype (SUBJID, Cohort, Arm, ORR, Benefit, PFS/OS/irPFS, RNA_ID ...)
  - S4A normalized RNA expression matrix (gene_name x 311 RNA samples)
  - S4B ssGSEA, S4C CIBERSORTx, S4D ERV expression (supporting sheets)
  Exported sheets are written as TSV for downstream convenience; no downstream analysis performed.
WES raw data deposited to EGA (controlled access, EGAS00001004290/291/292) -> recorded restricted, not downloaded.
Other deposits: E-MTAB-3218 (CM-009 nivolumab) metadata only; GSE210042 excluded scRNA; E-MTAB-3267 excluded non-ICB.
Writes partial manifest: data/raw/immunotherapy/partials/immunotherapy.csv
"""
import os
import sys
import hashlib
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from download_bulk_common import IMMUNO_ROOT, download_file, write_partial, log

PARTIAL = os.path.join(IMMUNO_ROOT, "partials", "immunotherapy.csv")
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "download_bulk_immunotherapy.log")

BRAUN_XLSX_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-020-0839-y/"
                  "MediaObjects/41591_2020_839_MOESM2_ESM.xlsx")
BRAUN_DOI = "10.1038/s41591-020-0839-y"

EMTAB3218_BASE = "https://ftp.ebi.ac.uk/pub/databases/arrayexpress/data/experiment/MTAB/E-MTAB-3218"


def md5_file(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def main():
    rows = []

    # ---------- Braun 2020 Supp XLSX ----------
    d = os.path.join(IMMUNO_ROOT, "Braun_2020_NatMed_CM025")
    os.makedirs(d, exist_ok=True)
    xlsx_dest = os.path.join(d, "41591_2020_839_MOESM2_ESM.xlsx")
    log(f"[Braun] {xlsx_dest} <- {BRAUN_XLSX_URL}", LOG)
    status, size, md5, note = download_file(BRAUN_XLSX_URL, xlsx_dest, retries=3)

    sheet_dims = {}
    if status in ("downloaded", "open_existing"):
        try:
            xl = pd.ExcelFile(xlsx_dest, engine="openpyxl")
            # header row is the 2nd row (row 1 = title banner); header=1 in 0-indexed terms
            s1 = pd.read_excel(xl, sheet_name="S1_Clinical_and_Immune_Data", header=1)
            s4a = pd.read_excel(xl, sheet_name="S4A_RNA_Expression", header=1)
            s4b = pd.read_excel(xl, sheet_name="S4B_ssGSEA", header=1)
            s4c = pd.read_excel(xl, sheet_name="S4C_CIBERSORTx", header=1)
            s4d = pd.read_excel(xl, sheet_name="S4D_ERV_Expression", header=1)

            # export TSVs
            exports = [
                ("Braun_S1_clinical.tsv", s1, "S1 clinical/immune phenotype + response"),
                ("Braun_S4A_RNA_expression.tsv", s4a, "normalized RNA expression (gene_name x RNA samples)"),
                ("Braun_S4B_ssGSEA.tsv", s4b, "ssGSEA gene-set scores"),
                ("Braun_S4C_CIBERSORTx.tsv", s4c, "CIBERSORTx immune deconvolution"),
                ("Braun_S4D_ERV_expression.tsv", s4d, "ERV expression"),
            ]
            for fname, df, desc in exports:
                fp = os.path.join(d, fname)
                df.to_csv(fp, sep="\t", index=False, encoding="utf-8-sig")
                sheet_dims[fname] = {"rows": len(df), "cols": len(df.columns), "desc": desc}

            # response / cohort summaries
            cohort = s1["Cohort"].value_counts(dropna=False).to_dict()
            arm = s1["Arm"].value_counts(dropna=False).to_dict()
            benefit = s1["Benefit"].value_counts(dropna=False).to_dict() if "Benefit" in s1.columns else {}
            orr = s1["ORR"].value_counts(dropna=False).to_dict() if "ORR" in s1.columns else {}
            rna_ids = {str(x) for x in s1["RNA_ID"].dropna()}
            s4a_ids = set(s4a.columns[1:])
            overlap = len(rna_ids & s4a_ids)

            log(f"  S1 rows={len(s1)}; S4A genes={len(s4a)} samples={len(s4a.columns)-1}; "
                f"RNA_ID overlap={overlap}", LOG)
            for cname, dist in [("Cohort", cohort), ("Arm", arm), ("Benefit", benefit), ("ORR", orr)]:
                log(f"  {cname}: {dist}", LOG)

            verify = (f"Sheets: S1 clinical ({len(s1)} rows x {len(s1.columns)} cols), "
                      f"S4A RNA expression ({len(s4a)} genes x {len(s4a.columns)-1} samples), "
                      f"S4B ssGSEA ({len(s4b)} rows), S4C CIBERSORTx ({len(s4c)} rows), S4D ERV ({len(s4d)} rows). "
                      f"Cohort={cohort}; Arm={arm}; Benefit(ICB/NCB/CB)={benefit}; ORR={orr}. "
                      f"S1.RNA_ID overlaps S4A columns: {overlap}/{len(rna_ids)}. "
                      "Response endpoints: ORR, Benefit (clinical benefit), ExtremeResponder, irORR, PFS/OS/irPFS with censoring flags.")
        except Exception as e:  # noqa: BLE001
            verify = f"verification error: {repr(e)}"
            log(f"  VERIFY ERROR {repr(e)}", LOG)
    else:
        verify = note

    rows.append({
        "dataset": "Braun_2020_NatMed_CheckMate",
        "source": f"Nature Medicine supplementary data (DOI {BRAUN_DOI}); open access",
        "file_name": "41591_2020_839_MOESM2_ESM.xlsx",
        "local_relative_path": os.path.relpath(xlsx_dest, IMMUNO_ROOT),
        "size_bytes": size, "md5": md5,
        "sample_count": len(s4a_ids) if status in ("downloaded", "open_existing") else "",
        "gene_count": len(s4a) if status in ("downloaded", "open_existing") else "",
        "download_url": BRAUN_XLSX_URL, "access_status": status, "verify_note": verify,
    })
    for fname, info in sheet_dims.items():
        fp = os.path.join(d, fname)
        rows.append({
            "dataset": "Braun_2020_NatMed_CheckMate",
            "source": "extracted from Braun supplementary workbook (open access)",
            "file_name": fname, "local_relative_path": os.path.relpath(fp, IMMUNO_ROOT),
            "size_bytes": os.path.getsize(fp), "md5": md5_file(fp),
            "sample_count": info["cols"] - 1 if "expression" in fname or "ssGSEA" in fname or "CIBERSORTx" in fname or "ERV" in fname else "",
            "gene_count": info["rows"],
            "download_url": BRAUN_XLSX_URL, "access_status": "extracted",
            "verify_note": info["desc"] + f"; rows={info['rows']}, cols={info['cols']}",
        })

    # EGA restricted WES (not downloaded)
    for acc in ["EGAS00001004290", "EGAS00001004291", "EGAS00001004292"]:
        rows.append({
            "dataset": "Braun_2020_NatMed_CheckMate",
            "source": "European Genome-phenome Archive (EGA) - controlled access",
            "file_name": f"{acc} (WES raw data, NOT downloaded)",
            "local_relative_path": "", "size_bytes": "", "md5": "",
            "sample_count": "", "gene_count": "",
            "download_url": f"https://ega-archive.org/studies/{acc}",
            "access_status": "controlled_access_EGA",
            "verify_note": "WES raw sequencing deposited under this EGA study; EGA is a controlled-access archive "
                           "requiring DAC approval / data-use agreement; anonymous bulk download not possible from this network. "
                           "Normalized RNA-seq expression and response used here come from the public Supp Table 4 workbook above.",
        })

    # ---------- E-MTAB-3218 (CheckMate 009 nivolumab) metadata ----------
    d = os.path.join(IMMUNO_ROOT, "E-MTAB-3218_CM009_nivolumab")
    em3218 = [
        ("E-MTAB-3218.idf.txt", f"{EMTAB3218_BASE}/E-MTAB-3218.idf.txt", "IDF"),
        ("E-MTAB-3218.sdrf.txt", f"{EMTAB3218_BASE}/E-MTAB-3218.sdrf.txt", "SDRF sample metadata incl. response/timepoint"),
    ]
    for fname, url, note in em3218:
        dest = os.path.join(d, fname)
        log(f"[E-MTAB-3218] {fname} <- {url}", LOG)
        st, sz, m, vnote = download_file(url, dest)
        sc = ""
        if st in ("downloaded", "open_existing") and fname.endswith(".sdrf.txt"):
            df = pd.read_csv(dest, sep="\t", dtype=str, low_memory=False)
            sc = len(df)
            vnote = f"SDRF rows={sc}; columns={len(df.columns)}; baseline/on-treatment nivolumab biopsies, response annotated in characteristics."
        rows.append({
            "dataset": "E-MTAB-3218_CM009_nivolumab", "source": "EMBL-EBI ArrayExpress",
            "file_name": fname, "local_relative_path": os.path.relpath(dest, IMMUNO_ROOT),
            "size_bytes": sz, "md5": m, "sample_count": sc, "gene_count": "",
            "download_url": url, "access_status": st, "verify_note": note + " " + vnote,
        })
    rows.append({
        "dataset": "E-MTAB-3218_CM009_nivolumab", "source": "scope caveat",
        "file_name": "processed_matrix_note.txt", "local_relative_path": "", "size_bytes": "", "md5": "",
        "sample_count": "", "gene_count": "", "download_url": "", "access_status": "no_processed_matrix",
        "verify_note": "ArrayExpress deposit contains only raw Affymetrix .CEL files (raw.1/2/3.zip) and SDRF/IDF; "
                       "no processed RMA expression matrix was openly deposited. Per-sample raw CEL zips were NOT downloaded "
                       "(scope: processed expression + metadata). Cannot serve as independent open processed bulk cohort without raw reprocessing.",
    })

    # ---------- Other checked ccRCC ICB bulk cohorts: restricted / no public matrix ----------
    rows.append({
        "dataset": "ADAPTeR_nivolumab", "source": "eLife 2021 (PMC8599450), EGA controlled",
        "file_name": "EGAS00001005638 (bulk WES/RNA-seq + TCR-seq, NOT downloaded)",
        "local_relative_path": "", "size_bytes": "", "md5": "", "sample_count": "", "gene_count": "",
        "download_url": "https://ega-archive.org/studies/EGAS00001005638",
        "access_status": "controlled_access_EGA",
        "verify_note": "Neoadjuvant nivolumab ccRCC ADAPTeR trial; raw bulk RNA-seq/WES/TCR deposited to EGA under "
                       "EGAS00001005638 (DAC approval required). Only processed bulk-TCR sequence data and scRNA/VDJ "
                       "matrices are openly deposited (Figshare); no open bulk expression matrix. Not used.",
    })
    rows.append({
        "dataset": "IMmotion150_atezolizumab", "source": "EGA controlled (RCC atezolizumab cohort)",
        "file_name": "EGAS00001002928 / EGAS00001004386 (NOT downloaded)",
        "local_relative_path": "", "size_bytes": "", "md5": "", "sample_count": "52", "gene_count": "",
        "download_url": "https://ega-archive.org/studies/EGAS00001002928",
        "access_status": "controlled_access_EGA",
        "verify_note": "IMmotion150 atezolizumab (+bevacizumab vs sunitinib) RCC baseline bulk RNA-seq; EGA controlled "
                       "access (also bundled with mUC IMvigor210 under EGAS00001004386). No anonymous bulk expression download; not used.",
    })
    rows.append({
        "dataset": "NIVOREN_GETUGAFU26_nivolumab", "source": "EGA controlled",
        "file_name": "EGAD50000001541 (NOT downloaded)",
        "local_relative_path": "", "size_bytes": "", "md5": "", "sample_count": "115", "gene_count": "",
        "download_url": "https://ega-archive.org/datasets/EGAD50000001541",
        "access_status": "controlled_access_EGA",
        "verify_note": "NIVOREN GETUG-AFU-26 trial, 115 advanced ccRCC nivolumab patients; tumor RNA-seq in EGA controlled "
                       "access. Not anonymously downloadable; not used.",
    })
    rows.append({
        "dataset": "ClinCancerRes_2022_CM025_PDL1", "source": "AACR Clin Cancer Res 2022 (PMC9481706), supplementary cross-reference",
        "file_name": "Supp Table S6/S7 normalized RNA-seq (same CheckMate cohort, already covered by Braun workbook)",
        "local_relative_path": "", "size_bytes": "", "md5": "", "sample_count": "", "gene_count": "",
        "download_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC9481706/",
        "access_status": "cross_reference_same_cohort",
        "verify_note": "Normalized RNA-seq for 8 paired samples and the CheckMate 025 cohort are reported in Supp Tables "
                       "S6/S7 (ERV in S8/S9); this is the same CheckMate cohort covered by the Braun 2020 public workbook "
                       "above, not an independent public bulk cohort. No separate download required.",
    })

    # ---------- Excluded datasets ----------
    rows.append({
        "dataset": "GSE210042", "source": "NCBI GEO (excluded: single-cell / spatial only)",
        "file_name": "GSE210042_RAW.tar and per-sample scRNA counts (NOT downloaded)",
        "local_relative_path": "", "size_bytes": "", "md5": "", "sample_count": "11", "gene_count": "",
        "download_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210042/suppl/GSE210042_RAW.tar",
        "access_status": "excluded_scrna",
        "verify_note": "ccRCC mesenchymal-like tumor/CAF scRNA + spatial transcriptomics cohort (9 scRNA samples + 2 spatial); "
                       "series matrices are empty; only per-cell raw counts/h5 in suppl. No bulk expression matrix; excluded per task scope (single-cell data not downloaded).",
    })
    rows.append({
        "dataset": "E-MTAB-3267", "source": "EMBL-EBI ArrayExpress (excluded: non-ICB)",
        "file_name": "E-MTAB-3267 raw zips (NOT downloaded)",
        "local_relative_path": "", "size_bytes": "", "md5": "", "sample_count": "59", "gene_count": "",
        "download_url": "https://ftp.ebi.ac.uk/pub/databases/arrayexpress/data/experiment/MTAB/E-MTAB-3267/",
        "access_status": "excluded_non_icb",
        "verify_note": "59 ccRCC samples, sunitinib-treated (anti-angiogenic TKI), not immune checkpoint blockade; excluded from ICB response validation.",
    })

    write_partial(rows, PARTIAL)
    log(f"Partial manifest written: {PARTIAL}", LOG)


if __name__ == "__main__":
    main()
