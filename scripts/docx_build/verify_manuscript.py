# -*- coding: utf-8 -*-
from pathlib import Path
import re
from docx import Document
from docx.oxml.ns import qn

DOC = Path(r"D:\KIRC_IJMS\submission_package\1_manuscript\manuscript_M2.docx")
doc = Document(str(DOC))

# paragraphs
paras = [p.text for p in doc.paragraphs]
full = "\n".join(paras)

# tables
print("tables:", len(doc.tables))
for t in doc.tables:
    print("  rows x cols:", len(t.rows), "x", len(t.columns))

# images
blips = doc.element.body.findall(".//" + qn("a:blip"))
print("embedded images:", len(blips))
image_parts = [r.target_ref for r in doc.part.rels.values() if "image" in r.reltype]
print("image rels:", len(image_parts))
for t in sorted(image_parts):
    print("   ", t)

# references
refs = [p for p in paras if re.match(r"^\d+\.\s", p)]
print("reference entries:", len(refs))
pmids = re.findall(r"PMID:\s*(\d+)", full)
print("PMID count:", len(pmids), "unique:", len(set(pmids)))
dois = re.findall(r"doi\.org/(\S+)", full)
print("DOI count:", len(dois))

# captions
caps = [p for p in paras if p.startswith("Figure ")]
print("figure captions:", len(caps))
for c in caps:
    print("  -", c[:70])

# key numbers present
must = [
    "532", "175", "1.31 × 10⁻¹⁴", "0.788", "0.732", "0.761",
    "522", "173", "1.933", "1.577–2.369", "2.24 × 10⁻¹⁰",
    "0.745", "0.00054", "0.826", "0.738", "0.749",
    "0.562", "0.486", "20261224", "77,623", "1,385",
]
missing = [m for m in must if m not in full]
print("missing key strings:", missing)

# forbidden old values
forbidden = ["1.81", "0.783", "0.729", "0.758", "UCell"]
for f in forbidden:
    print(f"forbidden {f!r} present:", f in full)

# placeholders kept
placeholders = ["[Author 1]", "[email]", "[ORCID]", "[Insert grant",
                "[repository and persistent archive DOI", "CRediT"]
for ph in placeholders:
    print(f"placeholder {ph!r} present:", ph in full)

# markdown leftovers
print("leftover '**':", full.count("**"), " leftover '|':", full.count("|"))
print("SuppFig text occurrences:", full.count("SuppFig"))

# table cell text check
t0 = doc.tables[0]
print("table header:", [c.text for c in t0.rows[0].cells])
print("table first data row:", [c.text for c in t0.rows[1].cells])
print("table last data row:", [c.text for c in t0.rows[-1].cells])

# word count rough
words = re.findall(r"\S+", full)
print("rough word count (body paragraphs):", len(words))
