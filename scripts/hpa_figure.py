# -*- coding: utf-8 -*-
"""Multi-panel HPA IHC figure: normal kidney vs renal cancer per gene."""
import json, os, csv
import numpy as np
import matplotlib
matplotlib.use("Cairo")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image

SRC = r"D:\KIRC_IJMS\results\hpa_source"
FIG_DIR = r"D:\KIRC_IJMS\figures"
ev = json.load(open(os.path.join(SRC, "evidence_raw.json"), encoding="utf-8"))

sm = {}
for row in csv.DictReader(open(os.path.join(SRC, "source_map.csv"), encoding="utf-8-sig")):
    sm[(row["gene"], row["antibody"], row["tissue"])] = row["local_file"]

TIER = ["High", "Medium", "Low", "Not detected"]
TIER_RANK = {k: i for i, k in enumerate(TIER)}

def primary_ab(r):
    abls = r.get("antibodies", [])
    if not abls: return None
    rc = r["renal_cancer"]["tally_tumor"]
    def score(ab):
        t = rc.get(ab, {})
        best = min((TIER_RANK[k] for k in TIER if t.get(k, 0) > 0), default=9)
        return (best, -sum(t.values()), 0 if ab.startswith("HPA") else 1)
    return sorted(abls, key=score)[0]

def crop_black(im):
    """Trim near-pure-black border strips (HPA full-size artifact)."""
    a = np.asarray(im.convert("RGB"))
    black = (a.max(axis=2) < 12)
    row_frac = black.mean(axis=1); col_frac = black.mean(axis=0)
    rows = np.where(row_frac < 0.97)[0]; cols = np.where(col_frac < 0.97)[0]
    if len(rows) and len(cols):
        im = im.crop((cols[0], rows[0], cols[-1]+1, rows[-1]+1))
    return im

def short_normal(d):
    if not d: return "NK: not available"
    present = {k: v for k, v in d.items() if v not in ("-", "Not detected")}
    pool = present if present else d
    for tier in TIER:
        for struct, v in pool.items():
            if v == tier:
                return f"NK: {tier} ({struct})"
    return "NK: Not detected"

def rc_label(r, ab):
    rc = r["renal_cancer"]
    if not rc["available"]: return "RC: not available"
    t = rc["tally_tumor"][ab]; n = sum(t.values())
    rep = min(TIER, key=lambda k: TIER_RANK[k] if t.get(k, 0) else 9)
    if n == 0: rep = "Not detected"
    return f"RC: {rep} n={t[rep]}/{n}"

genes = list(ev.keys()); n = len(genes)
fig_w = 7.2
row_h = 1.7
header_h = 0.55; footer_h = 1.0
fig = plt.figure(figsize=(fig_w, header_h + n*row_h + footer_h))
gs = GridSpec(n+2, 3, figure=fig,
              height_ratios=[header_h] + [row_h]*n + [footer_h],
              width_ratios=[1.5, 2.55, 2.55], hspace=0.32, wspace=0.16)

ax_h0 = fig.add_subplot(gs[0, 1]); ax_h0.axis("off")
ax_h0.text(0.5, 0.5, "Normal kidney (IHC)", ha="center", va="center", fontweight="bold", fontsize=11)
ax_h1 = fig.add_subplot(gs[0, 2]); ax_h1.axis("off")
ax_h1.text(0.5, 0.5, "Renal cancer (IHC)", ha="center", va="center", fontweight="bold", fontsize=11)

for i, g in enumerate(genes, start=1):
    r = ev[g]; ab = primary_ab(r)
    ax_l = fig.add_subplot(gs[i, 0]); ax_l.axis("off")
    ax_l.text(0.05, 0.60, g, ha="left", va="center", fontweight="bold", fontsize=12)
    ax_l.text(0.05, 0.28, ab if ab else "no IHC antibody", ha="left", va="center", fontsize=8, style="italic")

    ax_n = fig.add_subplot(gs[i, 1]); ax_n.axis("off")
    nf = sm.get((g, ab, "normal kidney")) if ab else None
    if nf and os.path.exists(nf):
        ax_n.imshow(crop_black(Image.open(nf)))
        ax_n.set_title(short_normal(r.get("normal_kidney", {}).get(ab, {})), fontsize=8, pad=4)
    else:
        ax_n.text(0.5, 0.5, "IHC not available", ha="center", va="center", fontsize=9, color="gray")

    ax_r = fig.add_subplot(gs[i, 2]); ax_r.axis("off")
    rf = sm.get((g, ab, "renal cancer")) if ab else None
    if rf and os.path.exists(rf):
        ax_r.imshow(crop_black(Image.open(rf)))
        ax_r.set_title(rc_label(r, ab), fontsize=8, pad=4)
    else:
        ax_r.text(0.5, 0.5, "IHC not available", ha="center", va="center", fontsize=9, color="gray")

ax_f = fig.add_subplot(gs[n+1, :]); ax_f.axis("off")
credit = ("Source: Human Protein Atlas (HPA), v26.0, https://www.proteinatlas.org\n"
          "IHC micrographs © Human Protein Atlas, licensed under CC BY 3.0 (Creative Commons Attribution 3.0).\n"
          "Staining tiers are HPA original annotations. NK = normal kidney, RC = renal cancer.\n"
          "RC counts are adenocarcinoma tumor panels; adjacent-normal/inflammation sections are in the full-panel tally (CSV).")
ax_f.text(0.01, 0.5, credit, ha="left", va="center", fontsize=7.5, linespacing=1.5)

os.makedirs(FIG_DIR, exist_ok=True)
pdf_path = os.path.join(FIG_DIR, "Fig_HPA_IHC.pdf")
png_path = os.path.join(FIG_DIR, "Fig_HPA_IHC.png")
fig.savefig(pdf_path, format="pdf", backend="cairo")
fig.savefig(png_path, format="png", dpi=300, backend="agg")
print("PDF:", pdf_path, os.path.getsize(pdf_path))
print("PNG:", png_path, os.path.getsize(png_path))
