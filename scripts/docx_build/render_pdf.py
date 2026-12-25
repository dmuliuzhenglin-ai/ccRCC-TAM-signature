# -*- coding: utf-8 -*-
import fitz
from pathlib import Path

pdf = Path(r"D:\KIRC_IJMS\scripts\docx_build\preview\manuscript_M2.pdf")
out = Path(r"D:\KIRC_IJMS\scripts\docx_build\preview")
doc = fitz.open(str(pdf))
print("pages:", doc.page_count)

# locate pages of interest
targets = {"Table 1": None, "Figure 4a": None, "Figure 9": None, "References": None}
for i, page in enumerate(doc):
    text = page.get_text()
    for k in targets:
        if targets[k] is None and k in text:
            targets[k] = i + 1
print("target pages:", targets)

for i in [0, 1]:
    pix = doc[i].get_pixmap(dpi=110)
    pix.save(str(out / f"page_{i+1:02d}.png"))

for label, pno in targets.items():
    if pno:
        pix = doc[pno - 1].get_pixmap(dpi=110)
        pix.save(str(out / f"page_{pno:02d}_{label.replace(' ', '_').replace('1','1')}.png"))
print("done")
