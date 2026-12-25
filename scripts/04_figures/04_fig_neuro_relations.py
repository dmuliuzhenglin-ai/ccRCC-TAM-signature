# -*- coding: utf-8 -*-
"""
Fig_neuro_relations: mechanism relation diagram linking sporadic ccRCC,
brain metastasis, seizure, and the VHL / TSC hereditary syndrome paths.

Outputs (conventions: vector PDF + 300 dpi PNG, Arial, Okabe-Ito):
  D:/KIRC_IJMS/figures/Fig_neuro_relations.pdf
  D:/KIRC_IJMS/figures/Fig_neuro_relations.png

Reproducible: SEED fixed; no random process is used in this figure.
"""
import os
import sys
import platform
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

sys.path.append(r"D:/KIRC_IJMS/scripts/common")
from style_python import setup_style, save_fig, SEED, ROOT  # noqa: E402

# Okabe-Ito palette (mirrors scripts/common/theme_ijms.R)
OI_ORANGE = "#E69F00"
OI_SKYBLUE = "#56B4E9"
OI_GREEN = "#009E73"
OI_BLUE = "#0072B2"
OI_VERMILLION = "#D55E00"

setup_style()
os.makedirs(os.path.join(ROOT, "results", "logs"), exist_ok=True)

# ---------------------------------------------------------------------------
# Layout coordinate system: x 0-10, y 0-10 (axis off)
# ---------------------------------------------------------------------------
fig, ax = plt.subplots()
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")

COL1 = (0.20, 2.90)   # primary / syndrome nodes
COL2 = (3.35, 6.85)   # brain / kidney syndrome manifestations
COL3 = (7.25, 9.80)   # annotations


def box(x, y, w, h, text, face, text_color="white", fs=7.2, ec="white",
        lw=0.6):
    patch = FancyBboxPatch((x, y), w, h,
                           boxstyle="round,pad=0.02,rounding_size=0.12",
                           facecolor=face, edgecolor=ec, linewidth=lw,
                           mutation_aspect=1.0)
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, color=text_color, fontweight="bold", linespacing=1.35)


def arrow(p1, p2, color="#333333", lw=0.9, ls="-", ms=1.6,
          conn="arc3,rad=0"):
    a = FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=ms,
                        color=color, linewidth=lw, linestyle=ls,
                        connectionstyle=conn, shrinkA=2, shrinkB=2)
    ax.add_patch(a)


def nohead_arrow(p1, p2, color="#333333", lw=0.8, ls="-", conn="arc3,rad=0"):
    a = FancyArrowPatch(p1, p2, arrowstyle="-", color=color, linewidth=lw,
                        linestyle=ls, connectionstyle=conn, shrinkA=2,
                        shrinkB=2)
    ax.add_patch(a)


# ---- Row A: sporadic ccRCC -> brain metastasis -> seizure -----------------
box(COL1[0], 7.55, COL1[1] - COL1[0], 1.55,
    "Sporadic ccRCC\n(somatic VHL / HIF axis)", OI_VERMILLION)
box(COL2[0], 7.15, COL2[1] - COL2[0], 2.35,
    "Brain metastasis\nHematogenous route:\nrenal vein → lung → brain\n\nEnriched: CDKN2A loss,\nPI3K/AKT/mTOR, OXPHOS,\nc-Met; suppressive niche",
    OI_SKYBLUE)
box(COL3[0], 7.55, COL3[1] - COL3[0], 1.55,
    "Seizure\n(symptom of a\nsupratentorial lesion)", OI_ORANGE)

arrow((COL1[1], 8.32), (COL2[0], 8.32))
arrow((COL2[1], 8.32), (COL3[0], 8.32))

# ---- Row B: VHL syndrome ----------------------------------------------------
box(COL1[0], 4.35, COL1[1] - COL1[0], 1.65,
    "VHL syndrome\ngermline VHL LoF +\nsomatic second hit", OI_GREEN)
box(COL2[0], 5.05, COL2[1] - COL2[0], 0.95,
    "CNS / retinal hemangioblastoma\n(benign, not a metastasis)", OI_GREEN, fs=7.0)
box(COL2[0], 3.85, COL2[1] - COL2[0], 0.95,
    "Clear cell RCC\n~70% by age 60", OI_GREEN, fs=7.0)
arrow((COL1[1], 5.30), (COL2[0], 5.50), color=OI_GREEN)
arrow((COL1[1], 4.80), (COL2[0], 4.30), color=OI_GREEN)

# Shared VHL/HIF biology: dashed link between VHL-associated ccRCC and sporadic ccRCC
nohead_arrow((3.35, 4.30), (1.55, 7.55), color=OI_GREEN,
             ls=(0, (4, 3)), lw=0.7, conn="arc3,rad=-0.15")
ax.text(1.45, 6.55, "shared VHL/HIF axis", ha="center", va="center",
        fontsize=6.6, color=OI_GREEN, style="italic")

# ---- Row C: TSC -------------------------------------------------------------
box(COL1[0], 1.85, COL1[1] - COL1[0], 1.65,
    "TSC\nTSC1 / TSC2 loss →\nmTOR activation", OI_BLUE)
box(COL2[0], 2.55, COL2[1] - COL2[0], 1.05,
    "Cortical tubers / SEGA\nEpilepsy >80%, drug-resistant", OI_BLUE, fs=7.0)
box(COL2[0], 1.35, COL2[1] - COL2[0], 1.05,
    "Renal angiomyolipoma\nRCC rare (<3%), early onset", OI_BLUE, fs=7.0)
arrow((COL1[1], 2.80), (COL2[0], 3.05), color=OI_BLUE)
arrow((COL1[1], 2.30), (COL2[0], 1.85), color=OI_BLUE)

# Cross-organ mTOR inhibitor annotation (col3, TSC row)
ax.text(8.52, 2.35,
        "mTOR inhibitor\n(everolimus / sirolimus)\nused across SEGA,\nepilepsy, AML, LAM",
        ha="center", va="center", fontsize=6.8, color=OI_BLUE, linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F2F6FB",
                  edgecolor=OI_BLUE, linewidth=0.5))
arrow((COL2[1], 3.05), (7.95, 2.55), color=OI_BLUE, ls=(0, (3, 2)), lw=0.7)

# ---- Right-side note: syndrome lesions are not metastases -------------------
ax.text(8.52, 5.85, "Distinct entities", ha="center", va="center",
        fontsize=7.4, fontweight="bold", color="#000000")
ax.text(8.52, 4.70,
        "• Hematogenous RCC metastasis\n"
        "• Syndrome-associated benign\n  CNS lesions\n"
        "• Independent or colliding\n  primary brain tumors",
        ha="center", va="center", fontsize=6.8, color="#000000",
        linespacing=1.45)

# ---- Legend (bottom row) ----------------------------------------------------
legend_y = 0.30
items = [
    (OI_VERMILLION, "sporadic kidney tumor", 0.20),
    (OI_SKYBLUE, "intracranial metastasis", 3.05),
    (OI_GREEN, "VHL path", 5.85),
    (OI_BLUE, "TSC path", 7.45),
]
for face, label, x in items:
    ax.add_patch(FancyBboxPatch((x, legend_y), 0.35, 0.30,
                                boxstyle="round,pad=0.02", facecolor=face,
                                edgecolor="white"))
    ax.text(x + 0.50, legend_y + 0.15, label, fontsize=6.8, va="center")

pdf_path, png_path = save_fig(fig, "Fig_neuro_relations",
                              width_mm=170, height_mm=120)
plt.close(fig)

# ---- Environment log (project conventions) ----------------------------------
log_dir = os.path.join(ROOT, "results", "logs")
pyenv_path = os.path.join(log_dir, "pyenv_04_fig_neuro_relations.txt")
with open(pyenv_path, "w", encoding="utf-8") as fh:
    fh.write(f"python: {sys.version}\n")
    fh.write(f"platform: {platform.platform()}\n")
    fh.write(f"matplotlib: {matplotlib.__version__}\n")
    fh.write(f"SEED: {SEED}\n")

print("PDF:", pdf_path)
print("PNG:", png_path)
print("pyenv log:", pyenv_path)
