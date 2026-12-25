# Graphical Abstract — Design Notes

## Deliverables

- `graphical_abstract.png` — 300 dpi raster, 4200 × 2220 px (14.0 × 7.4 in)
- `graphical_abstract.pdf` — vector PDF (PDF 1.4), fonts embedded as subsets
- `make_graphical_abstract.py` — reproducible matplotlib script that regenerates both files

## Workflow shown (left to right)

1. **Public scRNA atlases** — GSE207493 and GSE159115; 32 samples, 77,623 quality-controlled cells. Single-cell states anchor the downstream gene pool; LODO projection reproduced.
2. **Immune contexture and candidate pool** — suppressive TAM, exhausted-T-cell and Treg contexture; 1,385-gene candidate pool.
3. **LASSO Cox panel** — the 12-gene signature. The chips list the final panel: LUCAT1, MT1G, XCL1, AURKB, HJURP, TROAP, TPSB2, **DLAT**, DPEP1, SLC6A3, ALDOB, LILRA4. DLAT (vermillion chip) is the only retained anchor from the curated cuproptosis set.
4. **Bulk survival validation** — TCGA-KIRC, n=532, 175 events; KM p=1.31e-14; 1-/3-/5-year AUC 0.788 / 0.732 / 0.761; multivariable HR 1.933 in 522 complete cases; adverse-outcome direction reproduced in E-MTAB-1980. The mini Kaplan–Meier sketch shows a low-risk (blue) and high-risk (vermillion) arm; it is a schematic, not the plotted survival curve.
5. **ICB response: null** — Braun / CheckMate 025 cohort; benefit AUC 0.562, ORR AUC 0.486, near the 0.5 chance line. The signature does not discriminate ICB response or benefit.

The bottom band states the restrained conclusion: the 12-gene signature is a prognostic and immune-contexture signature built from single-cell states; the cuproptosis contribution is restricted to the anchor marker DLAT; the score does not predict checkpoint-blockade response.

## Style and reproducibility

- Font: Arial throughout (matches the project `theme_ijms.R`).
- Palette: Okabe-Ito colour-blind-friendly set — sky blue `#56B4E9`, orange `#E69F00`, green `#009E73`, blue `#0072B2`, vermillion `#D55E00`, gray `#999999`. No large indigo or purple areas; the Treg marker is rendered gray rather than purple.
- Layout: horizontal five-panel workflow with gray arrows, white panel backgrounds, rounded rectangles; conclusion band at the bottom.
- Reproduction: run `python make_graphical_abstract.py` from this folder; it rewrites both `graphical_abstract.png` and `graphical_abstract.pdf` with fixed geometry and fixed numbers. No AI-generated artwork, no external image assets, no interactive dependencies.
- The KM p-value is rendered as `1.31e-14` rather than the superscript form `1.31×10⁻¹⁴` because the superscript-minus glyph is not present in the Arial typeface; the value is unchanged.

## Self-check results

- PNG: 4200 × 2220 px at 300 dpi (14.0 × 7.4 in); file size ~457 KB.
- PDF: valid PDF 1.4, single page, Arial subset fonts embedded; file size ~59 KB.
- All displayed numbers cross-checked against `D:\KIRC_IJMS\results\tables` (`bulk_risk_km.csv`, `bulk_risk_timeroc.csv`, `bulk_risk_cox_multivariable.csv`, `bulk_emtab1980_survival_summary.csv`, `bulk_braun_response_auc.csv`, `bulk_signature_M2_coefficients.csv`) and the manuscript.
- No recomputed analysis is performed in this figure script; values are transcribed from existing results.

## Known limitations

- The two atlas blobs and the KM curves are schematic placeholders, not quantitative plots; the figure should not be read as showing cell embeddings or actual survival trajectories.
- Panel 5 has no survival curve; its message is the null ICB AUC values, intentionally shown against the 0.5 chance reference.
