# IJMS Submission Package — ccRCC Single-cell-anchored 12-gene Signature

Working title: *Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma.*

This package is a fully local, pre-submission build. Nothing has been submitted, uploaded, or published. All analyses are retrospective and fully computational, using only public data; no wet-laboratory experiment was performed.

## 1. Folder map

| Folder | Contents |
|---|---|
| `0_plan_and_contingency` | Analysis conventions, topic decision, terminology framework, and the non-MDPI alternative-journals plan |
| `1_manuscript` | Editable Word manuscript (`manuscript_M2.docx`), Markdown source, `highlights.md`, and the graphical abstract (PNG/PDF, notes, reproducible script) |
| `2_figures` | Main figures as vector PDF and 300 dpi PNG; Figures 1–17 (33 embedded panels), including Figure 12 neurological relevance map and Figures 13–17 donor pseudobulk, bootstrap stability/coefficient and meta-analysis forest/funnel |
| `3_tables` | Primary result tables (CSV), including the donor pseudobulk, bootstrap and meta-analysis tables, and the model-comparison note |
| `4_supplementary` | Supplementary Figures 1–2 (PDF and PNG) |
| `5_cover_letter` | Cover letter, response-to-reviewers template, and potential reviewer list |
| `6_declarations` | CRediT, AI use, data availability, ethics, funding and conflict declarations |
| `7_reviews` | Reviewer report, point-by-point response, and `New_Analyses_Notes.md` documenting the donor-pseudobulk, bootstrap and meta-analysis additions |

The manuscript Results contains §2.1–2.15 (the new §2.13 donor-level pseudobulk check, §2.14 bootstrap stability/optimism audit, and §2.15 multi-cohort OS meta-analysis); Methods §4.12–4.14 describe the corresponding procedures; the Discussion contains §3.1–3.5, §3.6 Neurological relevance (brain metastases, seizures, and shared genetic syndromes; Figure 12), and §3.7 Conclusions. The reference list contains 63 numbered entries (46 original + 15 neurological-relevance references, including two GeneReviews Bookshelf chapters without PMID, plus two software references for metafor and survival).

## 2. Final 12-gene signature

A 12-gene fixed-coefficient Cox/LASSO panel: LUCAT1, MT1G, XCL1, AURKB, HJURP, TROAP, TPSB2, DLAT, DPEP1, SLC6A3, ALDOB, LILRA4. Of the 12 curated cuproptosis anchor genes, only DLAT was retained. The panel is organised around the immunosuppressive tumor-associated macrophage (TAM) niche; it is not presented as a copper-death functional module.

Headline statistics (verified against the result tables and figures):

- TCGA-KIRC full OS cohort: n = 532, 175 events; log-rank p = 1.31 × 10⁻¹⁴; time-dependent AUC 0.788 / 0.732 / 0.761.
- Multivariable independence on complete cases: n = 522, 173 events (10 excluded for missing covariates); adjusted HR 1.933 (95% CI 1.577–2.369), p = 2.24 × 10⁻¹⁰.
- Independent E-MTAB-1980: n = 101, 23 events; C-index 0.745; KM p = 0.00054; AUC 0.826 / 0.738 / 0.749.
- GSE29609 (n = 39) is event-limited, non-significant with an inverted direction and is reported at low weight; GSE167573 is non-ccRCC (TFE3) and exploratory (56 tumours with known outcome, 10 events; 55 entered the KM/C-index fit).
- Braun/CheckMate 025: the score does not discriminate ICB benefit (AUC 0.562) or objective response (AUC 0.486); it is not an ICB predictive biomarker.
- The held-out single-cell projection is a descriptive cross-dataset comparison (OR 64.5 and 49.4), not independent validation of the bulk model.
- Donor-level pseudobulk check (GSE159115): suppressive-TAM fraction and within-TAM tam_m2 score remained enriched in ccRCC at the donor level (AUC 1.000; p = 0.00568 and 0.00577), while the whole-tissue pseudobulk marker program ran in the opposite direction; 0 of 4,570 markers reached FDR < 0.05 in the pseudobulk DE comparison.
- Internal B = 500 panel-universe bootstrap: corrected C-index 0.6717 and corrected calibration slope 0.7102; five genes exceeded a 0.70 resampling-frequency cutoff and seven were below it. This is internal single-cohort stability and optimism correction, not external validation.
- Four-cohort random-effects meta-analysis: pooled HR 2.647 (95% CI 0.884–7.925, p = 0.082), I² = 81.5%; the signal is driven mainly by TCGA-KIRC and E-MTAB-1980 and is not presented as a universally validated signal. Three additional public ccRCC records lacked verifiable per-sample OS and were excluded rather than imputed.

## 3. Submission declarations

- **Funding:** This study received no specific funding from public, commercial, or not-for-profit agencies.
- **Ethics:** The analysis used only publicly available, de-identified human data; no prospective recruitment, intervention or sample collection was performed. Institutional review board approval was not required, and informed consent was not sought because the analysis used publicly available, de-identified datasets.
- **AI use:** Doubao (an AI language assistant) was used for language polishing, drafting of descriptive paragraphs, and formatting of response templates; all AI-assisted text was reviewed, revised and verified by the authors. No experimental or clinical data, statistical analyses, model-gene selection, figures or tables were AI-generated, and no references were AI-generated.
- **Acknowledgements:** Not applicable.
- **Code repository:** The analysis scripts, figures, intermediate tables and the fixed 12-gene signature formula are openly available at https://github.com/dmuliuzhenglin-ai/ccRCC-TAM-signature. A persistent archive DOI is not assigned; large derived R objects are available from the corresponding author on reasonable request.

Author names, single affiliation, first-author ORCID 0009-0009-1964-8337, submission contact liuzl02@dmu.edu.cn, and corresponding author Jian Yin's e-mail/phone/ORCID are finalized in the manuscript, cover letter and declarations.

## 4. Journal choice note

The target journal, International Journal of Molecular Sciences (IJMS), is published by MDPI. A non-MDPI contingency with impact factor, quartile, review time, difficulty and acceptance-probability comparisons is provided in `0_plan_and_contingency/alternative_journals_plan.md`. The final MDPI versus non-MDPI decision is reserved for the author.

## 5. Reproducibility

Fixed random seed 20261224; R 4.4.3 and Python 3.14; figures use cairo PDF and 300 dpi PNG with Arial type and Okabe-Ito colors. Program scores are sparse column means of log-normalized expression (Seurat AddModuleScore was not used; UCell was not used). Build and audit scripts, session information and intermediate tables are retained in the project workspace.
