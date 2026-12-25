# -*- coding: utf-8 -*-
from pathlib import Path
import re
from docx import Document

SRC = Path(r"D:\KIRC_IJMS\docs\manuscript_M2.md")
DOC = Path(r"D:\KIRC_IJMS\submission_package\1_manuscript\manuscript_M2.docx")

md = SRC.read_text(encoding="utf-8").splitlines()
doc = Document(str(DOC))
doc_paras = [p.text for p in doc.paragraphs]
doc_full = "\n".join(doc_paras)
# include table text in full
for t in doc.tables:
    for row in t.rows:
        for c in row.cells:
            doc_full += "\n" + c.text


def strip_md(s: str) -> str:
    s = re.sub(r"\*\*([^*]+)\*\*", r"\1", s)
    s = re.sub(r"\*([^*]+)\*", r"\1", s)
    return re.sub(r"\s+", " ", s).strip()


# headings expected
expected_headings = [
    "Abstract", "1. Introduction", "2. Results",
    "2.1 Single-cell atlas and microenvironment composition",
    "2.2 Program scoring and suppressive-state subpopulations",
    "2.3 Cell–cell communication and trajectory ordering",
    "2.4 Candidate gene pool", "2.5 Construction of the bulk prognostic signature",
    "2.6 TCGA stratification and multivariable independence",
    "2.7 Nomogram and calibration", "2.8 External validation",
    "2.9 Immune contexture, checkpoint and TIDE-like proxy associations",
    "2.10 Target-expression associations",
    "2.11 ICB cohort analysis (Braun/CheckMate 025)",
    "2.12 Protein-level cross-reference and held-out single-cell projection",
    "2.13 Donor-level pseudobulk check of the suppressive TAM state",
    "2.14 Bootstrap resampling stability and optimism correction",
    "2.15 Multi-cohort OS meta-analysis",
    "3. Discussion", "3.1 Principal findings and positioning",
    "3.2 Interpretation of the 12 genes", "3.3 Relation to existing ccRCC signatures",
    "3.4 What the signature does not show", "3.5 Limitations",
    "3.6 Neurological relevance: brain metastases, seizures, and shared genetic syndromes",
    "3.7 Conclusions",
    "4. Methods", "4.1 Data sources", "4.2 Single-cell QC, integration and annotation",
    "4.3 Program scoring, subclustering, CellChat and pseudotime",
    "4.4 Candidate pool", "4.5 Bulk preprocessing, DEG and WGCNA",
    "4.6 Signature construction", "4.7 Survival stratification and validation",
    "4.8 Immune, checkpoint, proxy and target analyses", "4.9 ICB cohort analysis",
    "4.10 Protein cross-reference and held-out projection",
    "4.11 Statistics and reproducibility",
    "4.12 Donor-level pseudobulk and donor-level comparisons",
    "4.13 Bootstrap resampling stability and optimism correction",
    "4.14 Multi-cohort OS meta-analysis",
    "Declarations", "References",
]
missing_headings = [h for h in expected_headings if h not in doc_full]
print("missing headings:", missing_headings)

# source paragraphs verbatim check
body_missing = []
ref_lines = []
table_lines = []
in_refs = False
for raw in md:
    s = raw.strip()
    if s == "## References":
        in_refs = True
        continue
    if in_refs:
        if re.match(r"^\d+\.\s", s):
            ref_lines.append(s)
        continue
    if not s or s == "---" or s.startswith("#") or s.startswith("|") or s.startswith("- "):
        if s.startswith("|"):
            table_lines.append(s)
        continue
    plain = strip_md(s)
    if plain and plain not in doc_full:
        body_missing.append(plain[:90])

print("body paragraphs not verbatim:", len(body_missing))
for m in body_missing:
    print("  MISS:", m)

ref_missing = []
for r in ref_lines:
    if strip_md(r) not in doc_full:
        ref_missing.append(r[:80])
print("reference lines not verbatim:", len(ref_missing))
for m in ref_missing:
    print("  MISS REF:", m)

# abstract labels
for lab in ["Background:", "Methods:", "Results:", "Conclusions:"]:
    print(f"abstract label {lab}:", lab in doc_full)

# declarations
for d in ["Ethics approval:", "Data availability:", "Conflicts of interest:",
          "Funding:", "Author contributions:", "AI use statement:"]:
    print(f"declaration {d}:", d in doc_full)

# keywords
print("keywords present:", "Keywords:" in doc_full)

# reference numbering order 1..63 (reference-list paragraphs only)
after_refs = False
ref_nums = []
for p in doc_paras:
    if p.strip() == "References":
        after_refs = True
        continue
    if after_refs and re.match(r"^\d+\.\s", p):
        ref_nums.append(int(re.match(r"^(\d+)\.", p).group(1)))
print("ref numbering:", ref_nums == list(range(1, 64)), "count:", len(ref_nums))
