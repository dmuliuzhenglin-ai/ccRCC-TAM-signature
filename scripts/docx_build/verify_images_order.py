# -*- coding: utf-8 -*-
from pathlib import Path
import hashlib
from PIL import Image
from docx import Document
from docx.oxml.ns import qn

DOC = Path(r"D:\KIRC_IJMS\submission_package\1_manuscript\manuscript_M2.docx")
FIGDIR = Path(r"D:\KIRC_IJMS\figures")
doc = Document(str(DOC))

# map rId -> target
rels = {r.rId: r.target_ref for r in doc.part.rels.values()}

# source registry dimensions + hash
source = {}
for p in FIGDIR.glob("*.png"):
    with Image.open(p) as im:
        source[p.name] = (im.size[0], im.size[1])
    source.setdefault(p.name, None)

# walk body in document order, collect blips and their surrounding caption
body = doc.element.body
blips = body.findall(".//" + qn("a:blip"))
print("blip count in document order:", len(blips))

embedded_targets = []
for b in blips:
    rid = b.get(qn("r:embed"))
    embedded_targets.append(rels[rid])

# match each embedded media back to source by size
import io
matched = []
for rid, target in zip([b.get(qn("r:embed")) for b in blips], embedded_targets):
    part = doc.part.related_parts[rid]
    data = part.blob
    with Image.open(io.BytesIO(data)) as im:
        w, h = im.size
    cand = [name for name, (sw, sh) in source.items() if (sw, sh) == (w, h)]
    matched.append((target, w, h, cand))

for m in matched:
    print(m)

# ensure forbidden source files absent
forbidden = {"SuppFig1_marker_dotplot.png", "SuppFig2_subcluster_markers.png", "Fig1_study_workflow.png"}
used_names = {c[0] for _, _, _, c in matched for c in c}
print("forbidden embedded:", used_names & forbidden)
print("expected source files present:", len(matched))
