from pathlib import Path
from PIL import Image
import json

figdir = Path(r"D:\KIRC_IJMS\figures")
names = [
    "Fig1_scRNA_atlas.png", "Fig2_cuproptosis.png", "Fig3_cellchat_pseudotime.png",
    "Fig4a_LASSO_path.png", "Fig4b_LASSO_cv.png", "Fig4c_cox_forest.png",
    "Fig4d_TCGA_KM.png", "Fig4e_TCGA_timeROC.png", "Fig4f_risk_trend.png",
    "Fig5a_nomogram.png", "Fig5b_calibration.png", "Fig5c_DCA.png",
    "Fig5d_GSE29609_KM.png", "Fig5e_EMTAB_KM.png", "Fig5f_GSE167573_KM.png",
    "Fig6a_immune_assoc.png", "Fig6b_checkpoint_risk.png", "Fig6c_tide_proxy.png",
    "Fig7a_drug_target.png", "Fig7b_braun_benefit.png", "Fig7c_braun_orr.png",
    "Fig7d_braun_survival.png", "Fig8a_hub_tumor_normal.png", "Fig8b_hub_hr.png",
    "Fig_HPA_IHC.png", "Fig_independent_projection.png", "Fig_compare_model_performance.png",
]
out = {}
for n in names:
    p = figdir / n
    with Image.open(p) as im:
        w, h = im.size
    out[n] = {"w": w, "h": h, "ratio": round(w / h, 3)}
print(json.dumps(out, indent=1))
