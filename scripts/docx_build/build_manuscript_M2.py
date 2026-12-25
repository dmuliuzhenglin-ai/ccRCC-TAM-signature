# -*- coding: utf-8 -*-
"""Build the editable IJMS manuscript DOCX from the corrected markdown draft.

Content source: D:\\KIRC_IJMS\\docs\\manuscript_M2.md (authoritative; wording and
numbers are not changed). Output: submission_package\\1_manuscript\\manuscript_M2.docx
"""
from __future__ import annotations

import re
from pathlib import Path

from PIL import Image
from docx import Document
from docx.shared import Cm, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

SRC = Path(r"D:\KIRC_IJMS\docs\manuscript_M2.md")
FIGDIR = Path(r"D:\KIRC_IJMS\figures")
OUT = Path(r"D:\KIRC_IJMS\submission_package\1_manuscript\manuscript_M2.docx")

BODY_FONT = "Times New Roman"
BLACK = RGBColor(0, 0, 0)

# ---------------------------------------------------------------------------
# Figure registry: file name -> caption
# ---------------------------------------------------------------------------
FIG = {
    "Fig1": ("Fig1_scRNA_atlas.png",
             "Figure 1. Integrated single-cell atlas of ccRCC and normal-adjacent "
             "kidney tissue: UMAP of 77,623 quality-controlled cells from GSE207493 "
             "and GSE159115, annotated to 12 cell classes."),
    "Fig2": ("Fig2_cuproptosis.png",
             "Figure 2. Reference program scores across annotated cell classes: "
             "cuproptosis total score, copper-transport and lipoylated-TCA subsets, "
             "suppressive TAM-M2, exhausted-CD8, Treg and CAF programs."),
    "Fig3": ("Fig3_cellchat_pseudotime.png",
             "Figure 3. Intercellular communication and pseudotime trajectories. "
             "CellChat inferred interaction networks for ccRCC and normal-adjacent "
             "kidney; pseudotime ordering of suppressive TAM, CD8 and epithelial lineages."),
    "Fig4a": ("Fig4a_LASSO_path.png",
              "Figure 4a. LASSO Cox coefficient path across candidate genes."),
    "Fig4b": ("Fig4b_LASSO_cv.png",
              "Figure 4b. Five-fold cross-validation curve for the LASSO Cox model."),
    "Fig4c": ("Fig4c_cox_forest.png",
              "Figure 4c. Multivariable Cox forest plot for the 12 retained panel genes."),
    "Fig4d": ("Fig4d_TCGA_KM.png",
              "Figure 4d. Kaplan–Meier overall survival curves for TCGA-KIRC high- and "
              "low-risk groups (n = 532)."),
    "Fig4e": ("Fig4e_TCGA_timeROC.png",
              "Figure 4e. Time-dependent ROC curves for 1-, 3- and 5-year overall "
              "survival in TCGA-KIRC."),
    "Fig4f": ("Fig4f_risk_trend.png",
              "Figure 4f. Risk-score distribution, patient survival and panel-gene "
              "expression across TCGA-KIRC tumours."),
    "Fig5a": ("Fig5a_nomogram.png",
              "Figure 5a. Nomogram integrating the signature risk score with age, sex, "
              "stage and grade for 3-year overall survival."),
    "Fig5b": ("Fig5b_calibration.png",
              "Figure 5b. Bootstrap calibration of predicted versus observed 3-year "
              "overall survival probabilities."),
    "Fig5c": ("Fig5c_DCA.png",
              "Figure 5c. Decision-curve analysis across threshold probabilities."),
    "Fig5d": ("Fig5d_GSE29609_KM.png",
              "Figure 5d. Kaplan–Meier survival curves in GSE29609 (event-limited, "
              "non-significant, inverted direction)."),
    "Fig5e": ("Fig5e_EMTAB_KM.png",
              "Figure 5e. Kaplan–Meier overall survival curves in the external "
              "E-MTAB-1980 cohort."),
    "Fig5f": ("Fig5f_GSE167573_KM.png",
              "Figure 5f. Kaplan–Meier survival curves in the exploratory "
              "TFE3-translocation RCC cohort GSE167573."),
    "Fig6a": ("Fig6a_immune_assoc.png",
              "Figure 6a. Correlation of the risk score with bulk immune contexture "
              "and gene-set estimates."),
    "Fig6b": ("Fig6b_checkpoint_risk.png",
              "Figure 6b. Correlation of the risk score with checkpoint-gene expression."),
    "Fig6c": ("Fig6c_tide_proxy.png",
              "Figure 6c. Association of the risk score with TIDE-like dysfunction, "
              "exclusion and composite proxy scores."),
    "Fig7a": ("Fig7a_drug_target.png",
              "Figure 7a. Correlation of the risk score with selected target-transcript "
              "expression."),
    "Fig7b": ("Fig7b_braun_benefit.png",
              "Figure 7b. ROC for discrimination of ICB benefit in the Braun/CheckMate "
              "025 cohort."),
    "Fig7c": ("Fig7c_braun_orr.png",
              "Figure 7c. ROC for discrimination of objective response in the "
              "Braun/CheckMate 025 cohort."),
    "Fig7d": ("Fig7d_braun_survival.png",
              "Figure 7d. Arm-level and pooled PFS and OS Cox associations in the "
              "Braun cohort."),
    "Fig8a": ("Fig8a_hub_tumor_normal.png",
              "Figure 8a. Per-gene tumour-versus-normal expression of the 12 panel genes."),
    "Fig8b": ("Fig8b_hub_hr.png",
              "Figure 8b. Per-gene univariable OS hazard ratios in TCGA-KIRC."),
    "Fig9": ("Fig_HPA_IHC.png",
             "Figure 9. Human Protein Atlas immunohistochemistry evidence for the "
             "protein-coding panel genes; MT1G lacked a validated antibody and LUCAT1 "
             "was excluded as a long non-coding RNA."),
    "Fig10": ("Fig_independent_projection.png",
              "Figure 10. Leave-one-dataset-out projection of the suppressive TAM state "
              "onto the held-out single-cell cohort."),
    "Fig11": ("Fig_compare_model_performance.png",
              "Figure 11. Performance comparison across candidate signatures."),
    "Fig12": ("Fig_neuro_relations.png",
              "Figure 12. Neurological relevance of clear cell renal cell carcinoma "
              "(ccRCC): the main ccRCC-to-brain-metastasis-to-seizure pathway, alongside "
              "the VHL and TSC shared genetic-syndrome pathways linking kidney and the "
              "central nervous system."),
    "Fig13": ("Fig_donor_pseudobulk.png",
              "Figure 13. Donor-level pseudobulk check of the suppressive TAM state: "
              "per-donor suppressive-TAM fraction, within-TAM tam_m2 mean and whole-tissue "
              "marker-program score in GSE159115 ccRCC versus normal donors; GSE207493 "
              "summarized descriptively."),
    "Fig14": ("Fig_M2_bootstrap_freq.png",
              "Figure 14. Panel-universe B = 500 bootstrap selection frequencies of the "
              "12 retained panel genes."),
    "Fig15": ("Fig_M2_bootstrap_coef.png",
              "Figure 15. Bootstrap coefficient distribution and sign consistency of the "
              "12 retained panel genes."),
    "Fig16": ("Fig_meta_forest.png",
              "Figure 16. Random-effects meta-analysis forest plot of high-vs-low overall "
              "survival hazard ratios across the four cohorts."),
    "Fig17": ("Fig_meta_funnel.png",
              "Figure 17. Funnel plot for small-study asymmetry in the four-cohort "
              "meta-analysis."),
}

# trigger substring (raw markdown) -> figure keys in insertion order
PLACEMENT = [
    ("77,623 quality-controlled cells", ["Fig1"]),
    ("Reference programs were scored", ["Fig2"]),
    ("Intercellular communication was inferred", ["Fig3"]),
    ("LASSO coefficient path", ["Fig4a", "Fig4b", "Fig4c"]),
    ("Among the 532 TCGA-KIRC tumours", ["Fig4d", "Fig4e", "Fig4f", "Fig8a", "Fig8b"]),
    ("nomogram integrating", ["Fig5a", "Fig5b", "Fig5c"]),
    ("(101 ccRCC tumours", ["Fig5e"]),
    ("(39 ccRCC tumours", ["Fig5d"]),
    ("TFE3-translocation RCC cohort rather than ccRCC", ["Fig5f"]),
    ("Bulk immune contexture was summarised", ["Fig6a"]),
    ("Among checkpoint genes", ["Fig6b"]),
    ("TIDE-like proxy scores were computed", ["Fig6c"]),
    ("Associations between risk score and selected target", ["Fig7a"]),
    ("public Braun et al. cohort", ["Fig7b", "Fig7c", "Fig7d"]),
    ("Protein-level evidence was cross-referenced", ["Fig9"]),
    ("The suppressive TAM state was projected", ["Fig10"]),
    ("Model comparison across", ["Fig11"]),
    ("pseudobulk marker program ran in the opposite direction", ["Fig13"]),
    ("Selection frequencies were heterogeneous", ["Fig14"]),
    ("sign consistency among non-zero estimates", ["Fig15"]),
    ("high between-cohort heterogeneity", ["Fig16"]),
    ("Egger regression", ["Fig17"]),
    ("nothing in this subsection estimates intracranial risk", ["Fig12"]),
]

# ---------------------------------------------------------------------------
# Markdown parsing
# ---------------------------------------------------------------------------
BOLD_RE = re.compile(r"\*\*([^*]+)\*\*")
ITALIC_RE = re.compile(r"\*([^*]+)\*")


def split_inline(text: str):
    """Return list of (text, bold, italic) tuples."""
    out: list[tuple[str, bool, bool]] = []
    bold_parts = BOLD_RE.split(text)
    for i, part in enumerate(bold_parts):
        if part == "":
            continue
        if i % 2 == 1:  # bold capture group
            out.append((part, True, False))
            continue
        # italic split inside non-bold segment
        italic_parts = ITALIC_RE.split(part)
        for j, seg in enumerate(italic_parts):
            if seg == "":
                continue
            out.append((seg, False, j % 2 == 1))
    return out


def parse_markdown(md: str):
    lines = md.splitlines()
    blocks = []
    i = 0
    in_refs = False
    while i < len(lines):
        raw = lines[i]
        line = raw.rstrip()
        stripped = line.strip()

        if stripped == "" or stripped == "---":
            i += 1
            continue

        if stripped.startswith("## References"):
            in_refs = True
            blocks.append({"type": "h1", "text": "References"})
            i += 1
            continue

        if in_refs:
            if re.match(r"^\d+\.\s", stripped):
                blocks.append({"type": "ref", "text": stripped})
            i += 1
            continue

        if stripped.startswith("# "):
            blocks.append({"type": "title", "text": stripped[2:].strip()})
        elif stripped.startswith("#### "):
            blocks.append({"type": "h3", "text": stripped[5:].strip()})
        elif stripped.startswith("### "):
            blocks.append({"type": "h2", "text": stripped[4:].strip()})
        elif stripped.startswith("## "):
            blocks.append({"type": "h1", "text": stripped[3:].strip()})
        elif stripped.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                row = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                # skip markdown separator row
                if not all(re.fullmatch(r":?-{2,}:?", c or "---") for c in row):
                    rows.append(row)
                i += 1
            blocks.append({"type": "table", "rows": rows})
            continue
        elif stripped.startswith("- "):
            blocks.append({"type": "bullet", "text": stripped[2:].strip()})
        elif stripped.startswith("**Running title:**") or stripped.startswith("**Authors:**") \
                or stripped.startswith("**Affiliations:**") or stripped.startswith("**Corresponding author:**"):
            blocks.append({"type": "meta", "text": stripped})
        elif stripped.startswith("**Table 1."):
            blocks.append({"type": "table_caption", "text": stripped})
        elif stripped.startswith("**Keywords:**"):
            blocks.append({"type": "keywords", "text": stripped})
        else:
            blocks.append({"type": "para", "text": stripped})
        i += 1
    return blocks


# ---------------------------------------------------------------------------
# DOCX rendering helpers
# ---------------------------------------------------------------------------
def set_run_font(run, size_pt: float, bold=False, italic=False):
    run.font.name = BODY_FONT
    run.font.size = Pt(size_pt)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = BLACK
    rpr = run._element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    rfonts.set(qn("w:ascii"), BODY_FONT)
    rfonts.set(qn("w:hAnsi"), BODY_FONT)
    rfonts.set(qn("w:eastAsia"), BODY_FONT)
    rfonts.set(qn("w:cs"), BODY_FONT)


def add_runs(paragraph, text: str, size_pt: float, base_bold=False, base_italic=False):
    for seg, bold, italic in split_inline(text):
        run = paragraph.add_run(seg)
        set_run_font(run, size_pt, bold=bold or base_bold, italic=italic or base_italic)


TBLPR_ORDER = [
    "tblStyle", "tblpPr", "tblOverlap", "bidiVisual", "tblStyleRowBandSize",
    "tblStyleColBandSize", "tblW", "jc", "tblCellSpacing", "tblInd",
    "tblBorders", "shd", "tblLayout", "tblCellMar", "tblLook", "tblCaption",
    "tblDescription", "tblPrChange",
]
TCPR_ORDER = [
    "cnfStyle", "tcW", "gridSpan", "hMerge", "vMerge", "tcBorders", "shd",
    "noWrap", "tcMar", "textDirection", "tcFitText", "vAlign", "hideMark",
    "headers", "cellIns", "cellDel", "cellMerge", "tcPrChange",
]


def reorder_container(pr, order):
    rank = {tag: i for i, tag in enumerate(order)}
    seen = set()
    unique = []
    for ch in list(pr):
        local = ch.tag.rsplit("}", 1)[-1]
        if local in seen:
            pr.remove(ch)
            continue
        seen.add(local)
        unique.append(ch)
    unique.sort(key=lambda ch: rank.get(ch.tag.rsplit("}", 1)[-1], len(order)))
    for ch in unique:
        pr.remove(ch)
    for ch in unique:
        pr.append(ch)


def shade_cell(cell, hex_color: str):
    tcpr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), hex_color)
    tcpr.append(shd)


def set_cell_borders(cell):
    tcpr = cell._tc.get_or_add_tcPr()
    borders = OxmlElement("w:tcBorders")
    for edge in ("top", "left", "bottom", "right"):
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "single")
        el.set(qn("w:sz"), "4")
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), "000000")
        borders.append(el)
    tcpr.append(borders)


def row_cant_split(row):
    trpr = row._tr.get_or_add_trPr()
    el = OxmlElement("w:cantSplit")
    trpr.append(el)


def row_repeat_header(row):
    trpr = row._tr.get_or_add_trPr()
    el = OxmlElement("w:tblHeader")
    trpr.append(el)


def fit_image(path: Path):
    max_w, max_h = Cm(16.0), Cm(11.5)
    with Image.open(path) as im:
        w_px, h_px = im.size
    ratio = w_px / h_px
    # start from max width
    width = max_w
    height = Cm(width.cm / ratio)
    if height > max_h:
        height = max_h
        width = Cm(height.cm * ratio)
    return width, height


def main():
    md = SRC.read_text(encoding="utf-8")
    blocks = parse_markdown(md)

    doc = Document()

    # Page setup: A4, 2.5 cm margins
    section = doc.sections[0]
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(2.5)
    section.bottom_margin = Cm(2.5)
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.5)

    # Normal style
    normal = doc.styles["Normal"]
    normal.font.name = BODY_FONT
    normal.font.size = Pt(12)
    normal.font.color.rgb = BLACK
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
    normal.paragraph_format.space_before = Pt(0)
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

    # Heading styles: black, TNR, no blue
    for hname, size in (("Heading 1", 14), ("Heading 2", 12)):
        st = doc.styles[hname]
        st.font.name = BODY_FONT
        st.font.size = Pt(size)
        st.font.bold = True
        st.font.color.rgb = BLACK
        st.element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
        st.paragraph_format.space_before = Pt(12)
        st.paragraph_format.space_after = Pt(6)
        st.paragraph_format.keep_with_next = True

    def render_figures(keys):
        for key in keys:
            fname, caption = FIG[key]
            fpath = FIGDIR / fname
            if not fpath.exists():
                raise FileNotFoundError(fpath)
            pic_par = doc.add_paragraph()
            pic_par.alignment = WD_ALIGN_PARAGRAPH.CENTER
            pic_par.paragraph_format.space_before = Pt(6)
            pic_par.paragraph_format.space_after = Pt(2)
            width, height = fit_image(fpath)
            run = pic_par.add_run()
            run.add_picture(str(fpath), width=width, height=height)
            cap_par = doc.add_paragraph()
            cap_par.alignment = WD_ALIGN_PARAGRAPH.CENTER
            cap_par.paragraph_format.space_before = Pt(2)
            cap_par.paragraph_format.space_after = Pt(12)
            cap_run = cap_par.add_run(caption)
            set_run_font(cap_run, 10.5)

    rendered_figs: set[str] = set()
    current_h1 = ""

    def figures_for(text: str):
        in_results = current_h1.startswith("2. Results")
        in_discussion = current_h1.startswith("3. Discussion")
        for trigger, keys in PLACEMENT:
            if trigger in text:
                for key in keys:
                    if key in rendered_figs:
                        continue
                    if key == "Fig12":
                        if not in_discussion:
                            continue
                    elif not in_results:
                        continue
                    rendered_figs.add(key)
                    render_figures([key])

    for block in blocks:
        btype = block["type"]

        if btype == "title":
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_after = Pt(12)
            r = p.add_run(block["text"])
            set_run_font(r, 18, bold=True)

        elif btype == "meta":
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_after = Pt(4)
            add_runs(p, block["text"], 11)

        elif btype == "keywords":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(6)
            add_runs(p, block["text"], 12)

        elif btype == "h1":
            current_h1 = block["text"]
            h = doc.add_paragraph(style="Heading 1")
            add_runs(h, block["text"], 14, base_bold=True)

        elif btype == "h2":
            h = doc.add_paragraph(style="Heading 2")
            add_runs(h, block["text"], 12, base_bold=True)

        elif btype == "h3":
            h = doc.add_paragraph()
            h.paragraph_format.space_before = Pt(8)
            h.paragraph_format.space_after = Pt(4)
            h.paragraph_format.keep_with_next = True
            add_runs(h, block["text"], 12, base_bold=True)

        elif btype == "para":
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            add_runs(p, block["text"], 12)
            figures_for(block["text"])

        elif btype == "bullet":
            p = doc.add_paragraph(style="List Bullet")
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            add_runs(p, block["text"], 12)

        elif btype == "table_caption":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(8)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
            add_runs(p, block["text"], 10.5, base_bold=True)

        elif btype == "table":
            rows = block["rows"]
            n_cols = len(rows[0])
            table = doc.add_table(rows=len(rows), cols=n_cols)
            table.alignment = WD_TABLE_ALIGNMENT.CENTER
            table.autofit = False
            table.allow_autofit = False

            # fixed layout, fixed total width
            tblpr = table._tbl.tblPr
            tblw = OxmlElement("w:tblW")
            tblw.set(qn("w:w"), str(int(16.0 * 567)))
            tblw.set(qn("w:type"), "dxa")
            tblpr.append(tblw)
            layout = OxmlElement("w:tblLayout")
            layout.set(qn("w:type"), "fixed")
            tblpr.append(layout)
            # compact cell margins (twips: 1 cm = 567)
            mar = OxmlElement("w:tblCellMar")
            for side, v in (("top", 20), ("left", 60), ("bottom", 20), ("right", 60)):
                el = OxmlElement(f"w:{side}")
                el.set(qn("w:w"), str(v))
                el.set(qn("w:type"), "dxa")
                mar.append(el)
            tblpr.append(mar)
            reorder_container(tblpr, TBLPR_ORDER)

            # column widths (cm), total 16.0
            widths = [1.9, 1.6, 2.1, 1.5, 1.7, 1.7, 3.2, 2.3]
            if n_cols != 8:
                widths = [16.0 / n_cols] * n_cols
            # grid columns
            grid = table._tbl.find(qn("w:tblGrid"))
            if grid is not None:
                for gc, w in zip(grid.findall(qn("w:gridCol")), widths):
                    gc.set(qn("w:w"), str(int(w * 567)))

            for r_idx, row in enumerate(rows):
                row_cant_split(table.rows[r_idx])
                if r_idx == 0:
                    row_repeat_header(table.rows[r_idx])
                for c_idx, cell_text in enumerate(row):
                    cell = table.cell(r_idx, c_idx)
                    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                    set_cell_borders(cell)
                    if r_idx == 0:
                        shade_cell(cell, "D9D9D9")
                    reorder_container(cell._tc.get_or_add_tcPr(), TCPR_ORDER)
                    cp = cell.paragraphs[0]
                    cp.paragraph_format.space_before = Pt(1)
                    cp.paragraph_format.space_after = Pt(1)
                    cp.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
                    # zero first-line / left indent explicitly
                    pf = cp.paragraph_format
                    pf.first_line_indent = Cm(0)
                    pf.left_indent = Cm(0)
                    if r_idx == 0:
                        cp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    else:
                        # gene and numeric cols centered; text cols left
                        if c_idx in (0, 1, 2, 3, 4, 5):
                            cp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                        else:
                            cp.alignment = WD_ALIGN_PARAGRAPH.LEFT
                    # clear default run
                    for old in list(cp.runs):
                        old._element.getparent().remove(old._element)
                    add_runs(cp, cell_text, 10.0, base_bold=(r_idx == 0))
                    # cell width
                    cell.width = Cm(widths[c_idx])

        elif btype == "ref":
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
            pf = p.paragraph_format
            pf.left_indent = Cm(0.75)
            pf.first_line_indent = Cm(-0.75)
            add_runs(p, block["text"], 10.5)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(OUT))
    print(f"saved: {OUT}")


if __name__ == "__main__":
    main()
