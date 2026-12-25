# -*- coding: utf-8 -*-
from pathlib import Path
import hashlib
from docx import Document
from docx.oxml.ns import qn

DOC = Path(r"D:\KIRC_IJMS\submission_package\1_manuscript\manuscript_M2.docx")
FIGDIR = Path(r"D:\KIRC_IJMS\figures")
doc = Document(str(DOC))

src_hash = {}
for p in FIGDIR.glob("*.png"):
    src_hash[hashlib.sha256(p.read_bytes()).hexdigest()] = p.name

body = doc.element.body
blips = body.findall(".//" + qn("a:blip"))
order = []
for b in blips:
    rid = b.get(qn("r:embed"))
    part = doc.part.related_parts[rid]
    h = hashlib.sha256(part.blob).hexdigest()
    order.append(src_hash.get(h, "UNKNOWN"))

for i, name in enumerate(order, 1):
    print(i, name)

expected = [
    "Fig1_scRNA_atlas.png", "Fig2_cuproptosis.png", "Fig3_cellchat_pseudotime.png",
    "Fig4a_LASSO_path.png", "Fig4b_LASSO_cv.png", "Fig4c_cox_forest.png",
    "Fig4d_TCGA_KM.png", "Fig4e_TCGA_timeROC.png", "Fig4f_risk_trend.png",
    "Fig8a_hub_tumor_normal.png", "Fig8b_hub_hr.png", "Fig5a_nomogram.png",
    "Fig5b_calibration.png", "Fig5c_DCA.png", "Fig5e_EMTAB_KM.png",
    "Fig5d_GSE29609_KM.png", "Fig5f_GSE167573_KM.png", "Fig6a_immune_assoc.png",
    "Fig6b_checkpoint_risk.png", "Fig6c_tide_proxy.png", "Fig7a_drug_target.png",
    "Fig7b_braun_benefit.png", "Fig7c_braun_orr.png", "Fig7d_braun_survival.png",
    "Fig_HPA_IHC.png", "Fig_independent_projection.png",
    "Fig_compare_model_performance.png",
    "Fig_donor_pseudobulk.png", "Fig_M2_bootstrap_freq.png",
    "Fig_M2_bootstrap_coef.png", "Fig_meta_forest.png", "Fig_meta_funnel.png",
    "Fig_neuro_relations.png",
]
print("order matches expected:", order == expected)
print("unknown:", [n for n in order if n == "UNKNOWN"])
