"""
style_python.py
Shared IJMS-compliant matplotlib style, palette and figure saver for the
ccRCC single-cell + bulk project.

Usage:
    import sys
    sys.path.append(r"D:/KIRC_IJMS/scripts/common")
    from style_python import setup_style, save_fig, CELL_COLORS, RISK_COLORS, SEED
"""
import os
import matplotlib

SEED = 20261224
ROOT = r"D:/KIRC_IJMS"

OI_PALETTE = [
    "#000000", "#E69F00", "#56B4E9", "#009E73",
    "#F0E442", "#0072B2", "#D55E00", "#CC79A7",
]
RISK_COLORS = {"low": "#0072B2", "high": "#D55E00"}

CELL_COLORS = {
    "Tumor/Epithelial": "#D55E00",
    "T/NK": "#0072B2",
    "CD8 T": "#56B4E9",
    "CD4 T": "#8CC7E8",
    "Treg": "#CC79A7",
    "B/Plasma": "#009E73",
    "Myeloid": "#E69F00",
    "TAM/Macrophage": "#F0A862",
    "Monocyte": "#C9943C",
    "Mast": "#F0E442",
    "Endothelial": "#7F7F7F",
    "Fibroblast/CAF": "#6A3D9A",
    "Normal epithelial": "#999999",
}


def setup_style():
    """Apply IJMS-compliant rcParams (Arial, 8 pt, thin axes)."""
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "axes.linewidth": 0.4,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "xtick.major.width": 0.4,
        "ytick.major.width": 0.4,
        "legend.fontsize": 7,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,   # embed TrueType fonts in vector output
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def save_fig(fig, name, width_mm=85, height_mm=70, out_dir=None):
    """Save figure as vector PDF + 300 dpi PNG. Sizes in millimetres."""
    if out_dir is None:
        out_dir = os.path.join(ROOT, "figures")
    os.makedirs(out_dir, exist_ok=True)
    w_in = width_mm / 25.4
    h_in = height_mm / 25.4
    pdf_path = os.path.join(out_dir, name + ".pdf")
    png_path = os.path.join(out_dir, name + ".png")
    fig.set_size_inches(w_in, h_in)
    fig.savefig(pdf_path, format="pdf", bbox_inches="tight")
    fig.savefig(png_path, format="png", dpi=300, bbox_inches="tight")
    return pdf_path, png_path
