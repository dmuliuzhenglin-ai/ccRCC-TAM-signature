# -*- coding: utf-8 -*-
from pathlib import Path
import re
from docx import Document

SRC = Path(r"D:\KIRC_IJMS\docs\manuscript_M2.md")
DOC = Path(r"D:\KIRC_IJMS\submission_package\1_manuscript\manuscript_M2.docx")

md_rows = []
for raw in SRC.read_text(encoding="utf-8").splitlines():
    s = raw.strip()
    if s.startswith("|"):
        cells = [c.strip() for c in s.strip("|").split("|")]
        if not all(re.fullmatch(r":?-{2,}:?", c or "---") for c in cells):
            md_rows.append(cells)

doc = Document(str(DOC))
t = doc.tables[0]
doc_rows = [[c.text.strip() for c in row.cells] for row in t.rows]

print("source rows:", len(md_rows), "docx rows:", len(doc_rows))
mismatch = 0
for i, (a, b) in enumerate(zip(md_rows, doc_rows)):
    if a != b:
        mismatch += 1
        print("row", i, "mismatch")
        print("  src:", a)
        print("  doc:", b)
print("mismatched rows:", mismatch)

# gene order
genes = [r[0] for r in doc_rows[1:]]
print("genes:", genes)
expected = ["LUCAT1", "MT1G", "XCL1", "AURKB", "HJURP", "TROAP", "TPSB2",
            "DLAT", "DPEP1", "SLC6A3", "ALDOB", "LILRA4"]
print("gene order ok:", genes == expected)
