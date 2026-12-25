# -*- coding: utf-8 -*-
"""
Reproducible graphical abstract for the ccRCC single-cell + bulk M2 manuscript.

Outputs (300 dpi PNG + vector PDF) into the same folder:
  - graphical_abstract.png
  - graphical_abstract.pdf

Style: Arial, Okabe-Ito colour-blind-friendly palette; no large indigo/purple
areas; horizontal workflow. All numbers are taken from the manuscript/results
tables and are not recomputed here.
"""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle

# ----------------------------------------------------------------------------- palette
OI_BLACK      = "#000000"
OI_ORANGE     = "#E69F00"
OI_SKYBLUE    = "#56B4E9"
OI_GREEN      = "#009E73"
OI_YELLOW     = "#F0E442"
OI_BLUE       = "#0072B2"
OI_VERMILLION = "#D55E00"
OI_PURPLE     = "#CC79A7"
GRAY          = "#999999"
LIGHT_GRAY    = "#EDEDED"

plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.size"] = 8

HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------------- canvas
FIG_W, FIG_H = 14.0, 7.4
fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=300)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")

# Title
ax.text(50, 95.5,
        "Single-cell-anchored 12-gene M2 prognostic signature in clear cell renal cell carcinoma",
        ha="center", va="center", fontsize=15, fontweight="bold", color=OI_BLACK)
ax.text(50, 90.2,
        "Prognostic and immune-contexture marker  ·  not a predictive ICB biomarker",
        ha="center", va="center", fontsize=10, color=GRAY)

# ----------------------------------------------------------------------------- panel geometry
PANEL_W, PANEL_H = 17.5, 58
PANEL_Y = 26.0
X0 = 2.0
GAP = 2.6
PANEL_X = [X0 + i * (PANEL_W + GAP) for i in range(5)]
HEADERS = ["1 · Public scRNA atlases",
           "2 · Immune contexture & pool",
           "3 · LASSO Cox panel",
           "4 · Bulk survival validation",
           "5 · ICB response: null"]
HEAD_COLORS = [OI_SKYBLUE, OI_ORANGE, OI_GREEN, OI_BLUE, OI_VERMILLION]


def panel_box(x, title, head_color):
    box = FancyBboxPatch((x, PANEL_Y), PANEL_W, PANEL_H,
                         boxstyle="round,pad=0.6,rounding_size=1.6",
                         linewidth=1.0, edgecolor=GRAY, facecolor="white")
    ax.add_patch(box)
    head_patch = Rectangle((x + 0.6, PANEL_Y + PANEL_H - 7.5), PANEL_W - 1.2, 5.6,
                            facecolor=head_color, edgecolor="none", alpha=0.18)
    ax.add_patch(head_patch)
    ax.text(x + PANEL_W / 2, PANEL_Y + PANEL_H - 4.7, title,
            ha="center", va="center", fontsize=9.2, fontweight="bold",
            color=OI_BLACK)


def arrow(x_from, x_to):
    ar = FancyArrowPatch((x_from, PANEL_Y + PANEL_H / 2),
                         (x_to, PANEL_Y + PANEL_H / 2),
                         arrowstyle="-|>", mutation_scale=16,
                         linewidth=1.6, color=GRAY)
    ax.add_patch(ar)


for i, x in enumerate(PANEL_X):
    panel_box(x, HEADERS[i], HEAD_COLORS[i])
    if i < 4:
        arrow(x + PANEL_W + 0.25, x + PANEL_W + GAP - 0.25)

# ----------------------------------------------------------------------------- Panel 1: scRNA atlases
x = PANEL_X[0]
# two simplified UMAP blobs
b1 = Circle((x + PANEL_W * 0.32, 66.5), 5.2, facecolor=OI_SKYBLUE,
            edgecolor=OI_BLUE, linewidth=0.8, alpha=0.35)
b2 = Circle((x + PANEL_W * 0.68, 66.5), 5.2, facecolor=OI_ORANGE,
            edgecolor=OI_ORANGE, linewidth=0.8, alpha=0.35)
ax.add_patch(b1)
ax.add_patch(b2)
ax.text(x + PANEL_W * 0.32, 66.5, "sc", ha="center", va="center",
        fontsize=8, color=OI_BLACK)
ax.text(x + PANEL_W * 0.68, 66.5, "sc", ha="center", va="center",
        fontsize=8, color=OI_BLACK)
ax.text(x + PANEL_W / 2, 57.0, "GSE207493 · GSE159115",
        ha="center", va="center", fontsize=8.2)
ax.text(x + PANEL_W / 2, 51.5, "32 samples · 77,623 QC cells",
        ha="center", va="center", fontsize=8.2)
ax.text(x + PANEL_W / 2, 43.0,
        "Two public atlases anchor\ncell states and candidate genes",
        ha="center", va="center", fontsize=7.8, color=OI_BLACK)
ax.text(x + PANEL_W / 2, 33.5, "LODO projection reproduced",
        ha="center", va="center", fontsize=7.6, style="italic", color=GRAY)

# ----------------------------------------------------------------------------- Panel 2: contexture & pool
x = PANEL_X[1]
cell_colors = [OI_ORANGE, OI_SKYBLUE, OI_GREEN, GRAY, OI_ORANGE, OI_SKYBLUE]
labels = ["TAM", "exh. T", "B/plasma", "Treg", "TAM", "exh. T"]
for k, (c, lab) in enumerate(zip(cell_colors, labels)):
    cx = x + 3.2 + (k % 2) * 7.5
    cy = 66.0 - (k // 2) * 7.0
    ax.add_patch(Circle((cx, cy), 2.1, facecolor=c, edgecolor=OI_BLACK,
                        linewidth=0.5, alpha=0.8))
    ax.text(cx + 3.4, cy, lab, ha="left", va="center", fontsize=7.2)
ax.text(x + PANEL_W / 2, 46.5, "Suppressive TAM · exhausted-T ·\nTreg immune contexture",
        ha="center", va="center", fontsize=7.8)
pool = FancyBboxPatch((x + 2.0, 33.5), PANEL_W - 4.0, 7.0,
                      boxstyle="round,pad=0.4,rounding_size=1.0",
                      facecolor=LIGHT_GRAY, edgecolor=GRAY, linewidth=0.8)
ax.add_patch(pool)
ax.text(x + PANEL_W / 2, 37.0, "1,385-gene candidate pool",
        ha="center", va="center", fontsize=8.2, fontweight="bold")

# ----------------------------------------------------------------------------- Panel 3: LASSO panel
x = PANEL_X[2]
genes = ["LUCAT1", "MT1G", "XCL1", "AURKB", "HJURP", "TROAP",
         "TPSB2", "DLAT", "DPEP1", "SLC6A3", "ALDOB", "LILRA4"]
chip_w, chip_h = 4.4, 4.2
gx0, gy0 = x + 1.55, 61.5
for k, g in enumerate(genes):
    col = k % 3
    row = k // 3
    cx = gx0 + col * (chip_w + 0.55)
    cy = gy0 - row * (chip_h + 1.3)
    is_dlat = g == "DLAT"
    face = OI_VERMILLION if is_dlat else "#DCE9F2"
    edge = OI_VERMILLION if is_dlat else OI_BLUE
    txt = "white" if is_dlat else OI_BLACK
    chip = FancyBboxPatch((cx, cy), chip_w, chip_h,
                          boxstyle="round,pad=0.2,rounding_size=0.8",
                          facecolor=face, edgecolor=edge, linewidth=1.0)
    ax.add_patch(chip)
    ax.text(cx + chip_w / 2, cy + chip_h / 2, g,
            ha="center", va="center", fontsize=7.4,
            fontweight="bold" if is_dlat else "normal", color=txt)
ax.text(x + PANEL_W / 2, 39.5, "12-gene M2 signature",
        ha="center", va="center", fontsize=8.6, fontweight="bold")
ax.text(x + PANEL_W / 2, 33.5,
        "DLAT: sole retained anchor\nfrom the cuproptosis set",
        ha="center", va="center", fontsize=7.6, color=OI_VERMILLION)

# ----------------------------------------------------------------------------- Panel 4: bulk validation
x = PANEL_X[3]
# mini Kaplan-Meier sketch
kx0, ky0, kw, kh = x + 2.6, 54.5, PANEL_W - 5.2, 11.0
ax.plot([kx0, kx0 + kw], [ky0, ky0], color=OI_BLACK, linewidth=0.8)
ax.plot([kx0, kx0], [ky0, ky0 + kh], color=OI_BLACK, linewidth=0.8)
# low-risk (blue, high survival)
ax.plot([kx0, kx0 + kw * 0.3, kx0 + kw * 0.6, kx0 + kw],
        [ky0 + kh, ky0 + kh * 0.85, ky0 + kh * 0.72, ky0 + kh * 0.6],
        color=OI_BLUE, linewidth=1.6)
# high-risk (vermillion, lower survival)
ax.plot([kx0, kx0 + kw * 0.3, kx0 + kw * 0.6, kx0 + kw],
        [ky0 + kh, ky0 + kh * 0.55, ky0 + kh * 0.32, ky0 + kh * 0.15],
        color=OI_VERMILLION, linewidth=1.6)
ax.text(kx0 + kw - 0.4, ky0 + kh * 0.62, "Low", ha="right", va="center",
       fontsize=7.0, color=OI_BLUE)
ax.text(kx0 + kw - 0.4, ky0 + kh * 0.17, "High", ha="right", va="center",
       fontsize=7.0, color=OI_VERMILLION)
ax.text(x + PANEL_W / 2, 49.0, "TCGA-KIRC · n=532 · 175 events",
        ha="center", va="center", fontsize=8.0)
ax.text(x + PANEL_W / 2, 44.6, "KM p=1.31e-14",
        ha="center", va="center", fontsize=8.0, fontweight="bold")
ax.text(x + PANEL_W / 2, 40.6, "AUC 0.788 / 0.732 / 0.761",
        ha="center", va="center", fontsize=7.8)
ax.text(x + PANEL_W / 2, 36.6, "Multivariable HR 1.933 (522 complete cases)",
        ha="center", va="center", fontsize=7.6)
ax.text(x + PANEL_W / 2, 31.8, "E-MTAB-1980: adverse-outcome\ndirection reproduced",
        ha="center", va="center", fontsize=7.6, style="italic")

# ----------------------------------------------------------------------------- Panel 5: ICB null
x = PANEL_X[4]
ax.text(x + PANEL_W / 2, 66.0, "Braun / CheckMate 025 cohort",
        ha="center", va="center", fontsize=8.0)
# chance line at 0.5
ax.plot([x + 2.5, x + PANEL_W - 2.5], [57.0, 57.0],
        color=GRAY, linewidth=1.0, linestyle="--")
ax.text(x + PANEL_W - 2.5, 58.6, "AUC = 0.5", ha="right", va="bottom",
        fontsize=7.0, color=GRAY)
ax.text(x + PANEL_W / 2, 51.5, "Benefit AUC 0.562",
        ha="center", va="center", fontsize=8.2)
ax.text(x + PANEL_W / 2, 46.5, "ORR AUC 0.486",
        ha="center", va="center", fontsize=8.2)
null_box = FancyBboxPatch((x + 2.0, 33.5), PANEL_W - 4.0, 8.0,
                          boxstyle="round,pad=0.4,rounding_size=1.0",
                          facecolor=LIGHT_GRAY, edgecolor=GRAY, linewidth=0.8)
ax.add_patch(null_box)
ax.text(x + PANEL_W / 2, 37.5,
        "No discrimination of ICB\nresponse or benefit",
        ha="center", va="center", fontsize=7.8, fontweight="bold")

# ----------------------------------------------------------------------------- bottom conclusion band
band = FancyBboxPatch((2.0, 5.0), 96.0, 13.0,
                      boxstyle="round,pad=0.6,rounding_size=1.6",
                      facecolor="#F6F6F6", edgecolor=GRAY, linewidth=1.0)
ax.add_patch(band)
ax.text(50, 13.4,
        "M2 is a prognostic and immune-contexture signature built from single-cell states",
        ha="center", va="center", fontsize=10, fontweight="bold")
ax.text(50, 9.0,
        "Cuproptosis contribution is restricted to the anchor marker DLAT  ·  "
        "the score does not predict checkpoint-blockade response",
        ha="center", va="center", fontsize=8.6, color=OI_BLACK)

# ----------------------------------------------------------------------------- save
png_path = os.path.join(HERE, "graphical_abstract.png")
pdf_path = os.path.join(HERE, "graphical_abstract.pdf")
fig.savefig(png_path, dpi=300, facecolor="white")
fig.savefig(pdf_path, facecolor="white")
plt.close(fig)
print("Saved:", png_path)
print("Saved:", pdf_path)
