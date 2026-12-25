# Point-by-Point Response to Reviewers

**Manuscript:** Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma
**Journal:** International Journal of Molecular Sciences (IJMS), MDPI
**Round:** Major revision (Revision 1)
**Date:** 2026-12-25
**Authors:** Zhenglin Liu (Z.L.), Kang Yang (K.Y.), Dong Wang (D.W.), Yuru Min (Y.M.), Jian Yin (J.Y.)

> Status legend: **Revised in manuscript** (change made to the manuscript text/table); **Retained with explanation** (claim kept but qualified); **Deferred** (not performed this revision, with paste-ready explanation for the response letter). Locations refer to the revised `manuscript_M2.md` and the rebuilt `manuscript_M2.docx`.

---

## Major comments

### M1. Causal and functional claims remain associative; tighten the functional-validation boundary

**Status:** Revised in manuscript.

- In §3.2, every gene-level paragraph now separates **literature-derived function** ("Literature:") from **what this analysis observed** ("Observed here:"), restricted to single-cell cluster origin, coefficient sign and conditional adjusted association in TCGA-KIRC. The prior mechanistic verbs were removed.
- Abstract Conclusions and §3.4 now state explicitly that no causal role for any panel gene, DLAT or copper biology in TAM polarisation or prognosis was tested; functional validation is future work.
- Results contain no verb implying causation, induction, polarisation or protection attributable to a panel gene.

**Locations:** Abstract Conclusions; §2.9; §3.2 (all 12 genes); §3.4; §3.5 first limitation; §4.3.

### M2. Title/abstract/keywords vs panel composition: one retained anchor, not a copper-death module

**Status:** Retained with explanation (option b in the report), revised in manuscript.

- The title, running title and keyword "cuproptosis marker" are retained, but an explicit early statement was added in the Abstract and §3.1: the panel is **not a cuproptosis module**; 11 of 12 genes trace to suppressive-immune, proliferative or epithelial streams, and retaining DLAT does not imply a copper-death mechanism.
- §2.5, §3.1 and §3.3 no longer describe the model as combining cuproptosis machinery with immune genes; the approved descriptor is "single-cell-anchored immunosuppressive TAM signature retaining the cuproptosis marker DLAT."
- The three null observations from the reviewer are preserved in the text: bulk cuproptosis score negatively correlated with risk (ρ = −0.517), macrophage pseudotime did not co-vary with the cuproptosis program (ρ = 0.052, p = 0.393), and DLAT carries a negative, non-significant conditional association (HR 0.905, p = 0.242).

**Locations:** Title; running title; Abstract Background/Results/Conclusions; §2.5; §2.9; §3.1; §3.3; Keywords.

### M3. LODO projection and cell-level inference: strengthen batch and pseudoreplication qualification

**Status:** Revised in manuscript; donor-level pseudobulk check added (§2.13; see D1).

- §2.12 now states explicitly that: (i) no cross-dataset batch correction was applied in the projection; (ii) cell-level Wilcoxon/Fisher tests treat cells as independent units and may be inflated by pseudoreplication; (iii) the reverse-direction normal comparison references the GSE159115 normal baseline because GSE207493 has no internal normal tissue; and (iv) a donor-level pseudobulk summary was performed in §2.13 (see D1).
- The projection is framed as a **descriptive cross-dataset comparison**, not an independent validation of the bulk risk model; the headings §2.12 and §4.10 were changed from "independent" to "held-out".
- A donor-level pseudobulk aggregation of suppressive-TAM fraction and within-TAM tam_m2 score was added in §2.13; the whole-tissue pseudobulk marker program ran in the opposite direction (see D1).

**Locations:** §2.12; §3.4 fourth point; §3.5 "Projection inference"; §4.10.

### M4. Keep the two TCGA analysis calibers distinct; map every KM/ROC/HR to its cohort

**Status:** Revised in manuscript.

- Abstract Results and §2.6 now separate the two sets explicitly:
  - **Unadjusted OS cohort:** 532 tumours, 175 deaths; KM log-rank p = 1.31 × 10⁻¹⁴; 1-, 3-, 5-year AUC 0.788 / 0.732 / 0.761.
  - **Multivariable complete-case model:** 522 tumours, 173 deaths; adjusted HR 1.933 (95% CI 1.577–2.369), p = 2.24 × 10⁻¹⁰; ten tumours excluded for missing age/sex/stage/grade.
- A closing sentence in §2.6 states that the KM/ROC statistics are not paired with the complete-case Cox model.
- DSS and PFI secondary-endpoint statistics were added to §2.6 and §4.7: DSS 521 tumours / 109 events, p = 2.15 × 10⁻¹⁶; PFI 530 tumours / 160 events, p = 9.19 × 10⁻¹⁴.
- The model-comparison table (`bulk_model_comparison.csv`) reports its TCGA KM p/AUCs on the 522 complete-case subset; this third set is labeled in a companion note so it is not read as a second headline training-cohort performance set. The 532/175 and 522/173 cohorts are never averaged.

**Locations:** Abstract Results; §2.6; §4.7; `3_tables/bulk_model_comparison.csv` and companion note.

### M5. Secondary cohorts: weighting, direction and GSE167573 denominator

**Status:** Revised in manuscript; denominator corrected from the raw risk table.

- **GSE29609:** §2.8 states the inverted direction is not interpreted biologically; likely technical contributors are listed: only 17 events, transfer to a different expression platform, and missing panel genes imputed as z = 0. It remains an event-limited, non-significant secondary dataset, not validation.
- **GSE167573:** denominator reconciled against the raw risk table. After excluding 14 adjacent-normal cores and 7 tumours with missing outcome, 56 tumours had known OS (46 alive, 10 deaths); one censored tumour lacked follow-up time, so the KM/C-index fit used 55 tumours (10 events). Recomputed results (lightweight R, 2 threads): KM p = 0.03996; C-index 0.707; 1-/3-/5-year AUC 0.626 / 0.729 / 0.469. This TFE3-translocation RCC cohort is exploratory only and appears in no ccRCC claim, Abstract or Conclusion.
- The external summary CSV `bulk_external_validation_summary.csv` was updated to n = 56 with the fit-n = 55 note.

**Locations:** §2.8; §3.5 "External cohorts"; §4.1; `3_tables/bulk_external_validation_summary.csv`.

### M6. Panel stability, internal optimism and overfitting risk

**Status:** Revised in manuscript; panel-universe B = 500 bootstrap stability and optimism audit added (§2.14; see D2).

- A 200-resample LASSO run over a **broader comparator gene universe** is reported transparently in §2.5 with the per-gene selection frequencies: DPEP1 0.415, MT1G 0.390, LILRA4 0.305, XCL1 0.230, LUCAT1 0.215, HJURP 0.165, SLC6A3 0.110, TPSB2 0.100, ALDOB 0.095, DLAT 0.030, AURKB 0.010, TROAP 0.005. The text states this run uses a wider universe and is not a direct optimism-corrected stability audit of the panel.
- A panel-universe B = 500 nonparametric bootstrap audit (§2.14) recorded selection frequency and multivariable coefficient for each of the 12 panel genes and estimated Harrell optimism: corrected C-index 0.6717 and corrected calibration slope 0.7102; five genes exceeded a 0.70 resampling-frequency cutoff and seven were below it. This is an internal single-cohort stability and optimism check, not external validation.
- The "reproducible" descriptor was removed from the Conclusions and §3.7; the panel is framed as a **candidate signature** pending larger independent validation.
- Table 1 retains the per-gene conditional CIs as the uncertainty basis; the multivariable cohort (522 complete cases) and the conditional/univariable distinction are stated in the table footnote.
- **Remaining:** lambda.min vs lambda.1se membership sensitivity and bootstrap CIs for the corrected C-index/AUC/HRs are not reported; the panel remains a candidate signature pending larger independent validation.

**Locations:** §2.5; Table 1 footnote; §3.5 "Training-cohort performance"; §3.7; §4.6; §4.7.

---

## Minor comments

### m1. Name the actual program-score estimator and its properties

**Status:** Revised in manuscript.

- §2.2 now states scores are unweighted sparse column means of log-normalized expression (scale factor 10,000) over the members observed in each set; genes absent from the object are dropped, so set size varies between cells/datasets. The Results text confirms no rank-based score, UCell or Seurat AddModuleScore estimator was used, and notes sensitivity to dropout and gene-set composition.
- Methods §4.3 retains the `Matrix::colMeans` description and the note that AddModuleScore was avoided because it stalled on the large v5 object; UCell is confirmed not to have been used.

**Locations:** §2.2; §4.3.

### m2. ICB null interpretation: nominal Cox associations are prognostic/confounded, not predictive

**Status:** Revised in manuscript.

- §2.11 and §3.4 add that arm-level and pooled Cox HRs near unity, with isolated nominal p-values, are most plausibly prognostic or confounded associations in a heterogeneous advanced-RCC cohort and do not constitute predictive evidence; no treatment-by-score interaction was estimable or reported.
- The score-by-treatment interaction was not fitted from the public workbook; checkpoint and exhaustion correlations describe contexture only.

**Locations:** §2.11; §3.4; §4.9.

### m3. Specify reference signatures; keep proxy labeling consistent; no offline deconvolution

**Status:** Revised in manuscript.

- §4.8 lists the reference programs and their sources: the TAM-M2/exhausted-CD8/Treg/CAF marker programs derive from the single-cell states identified in this atlas; the cuproptosis program uses the 12 curated anchor genes; TIDE-like dysfunction/exclusion proxies derive from the reference signatures of Jiang et al., not the official TIDE classifier.
- §4.8 states explicitly that no offline deconvolution method (CIBERSORT-/EPIC-type reference-matrix fit) was computed; all immune estimates are proxy scores rather than deconvolved cell fractions.
- The Results keep the "proxy" wording for TIDE-like scores; no shorthand reads as an official TIDE result.

**Locations:** §2.9; §4.8; §3.5 "Proxy immune estimates".

### m4. References, figure/table numbering, placeholders and terminology

**Status:** Revised; declarations and author details completed; figure-label follow-up pending (see D3).

1. **Placeholders:** Author names, affiliation, corresponding-author email/phone/ORCID, CRediT contributions, funding, AI-tool name, ethics/exemption wording and acknowledgements are completed. The first author's ORCID 0009-0009-1964-8337 and contact email liuzl02@dmu.edu.cn are recorded. No code repository URL or persistent archive DOI was created; analysis scripts, intermediate tables and the fixed 12-gene signature formula are available from the corresponding author on reasonable request.
2. **Figure numbering:** In-text internal file labels (`Fig1_scRNA_atlas`, `Fig4d,f`, `Fig5e`, `Fig_HPA_IHC`, `Fig_independent_projection`, `Fig_compare_model_performance`, `SuppFig1/2`) were removed and replaced with consecutive Figure 1–12 panel references; supplementary figures are labeled "Supplementary Figure S1/S2". Every cited panel maps to an embedded 300-dpi PNG.
3. **Reference verification:** The original 46 references are retained with PMID/DOI, and 15 neurological-relevance references (47–61) have been appended; in-text numbers match the list order. Two appended entries are GeneReviews Bookshelf chapters (NBK1463, NBK1220) without a PMID. The 2025–2026 entries (Refs 16, 31, 33, 36, 37, 40, 41) were carried forward from the prior PubMed eutils check; a fresh DOI/volume/page reconciliation should be run before final acceptance.
4. **Terminology:** ccRCC, TAM, CAF, Treg, ICB, DSS/PFI are used consistently; survival time is in months.
5. **Table 1 note:** states the multivariable model used the 522 complete cases (173 deaths), conditional HRs are adjusted for the other panel genes and for age/sex/stage/grade, and univariable HRs come from single-gene Cox models.

**Pending follow-up:** Figure-internal working labels (e.g., the panel titles "M2 …") are baked into the exported PNGs; the manuscript text has had the internal code removed, but the PNG titles require a production figure relabel. This was deferred because the resampling/figure environment was resource-constrained at revision time (see D3).

### m5. HPA antibody wording: availability vs reliability tier

**Status:** Revised in manuscript.

- Abstract and §2.12 now distinguish antibody availability from reliability tier: ten of eleven protein-coding genes had at least one HPA-annotated antibody; tiers span Supported, Enhanced, Approved and Uncertain, with HJURP and TROAP annotated Uncertain. MT1G lacks a validated antibody; LUCAT1 is a lncRNA excluded from protein assessment.
- The caveat that antibody presence and descriptive staining do not validate the transcriptomic association is retained, together with the CC BY 3.0 attribution to HPA.

**Locations:** Abstract Results; §2.12.

### m6. Missing secondary-endpoint statistics and GSE167573 denominator

**Status:** Revised in manuscript (see M4 and M5).

- DSS 521/109, p = 2.15 × 10⁻¹⁶; PFI 530/160, p = 9.19 × 10⁻¹⁴, added to §2.6.
- GSE167573 reconciled to 56 tumours with known outcome (10 events); exclusions (14 normal cores, 7 missing outcome; one censored tumour lacking follow-up time) listed in §2.8.

**Locations:** §2.6; §2.8; `3_tables/bulk_external_validation_summary.csv`.

### m7. Remove internal model code from manuscript text

**Status:** Revised in manuscript.

- Reader-facing occurrences of the internal label "M2" were replaced with the neutral descriptor "the 12-gene signature" in the Table 1 title, Data availability statement, Conclusions and prose. Internal codes are retained only in archived code, filenames and supplementary tables.

**Locations:** Table 1 title; Declarations → Data availability; §3.7; §2.5.

### m8. Nomogram/bootstrap details and internal validation scope

**Status:** Revised in manuscript.

- §2.7 and §4.7 state that calibration used 1,000 bootstrap resamples; the nomogram and calibration were not externally validated, and the DCA is a training-cohort output. §3.5 repeats that the nomogram has not been externally calibrated.

**Locations:** §2.7; §3.5 "Training-cohort performance"; §4.7.

---

## Deferred analyses and paste-ready response paragraphs

### D1. Donor-level (pseudobulk) projection check — completed

**Result:** Raw counts were summed per sample (donor = sample_id; 22,307 genes × 32 donors over 77,623 cells; §2.13, Figure 13). Within GSE159115, 7 ccRCC donors were compared with 5 normal donors. Suppressive-TAM/TAM fraction (median 0.6556 vs 0.0183, AUC 1.000, p = 0.00568) and within-TAM tam_m2 score (median 1.5436 vs 0.5666, AUC 1.000, p = 0.00577) remained enriched at the donor level, consistent with the cell-level direction. The whole-tissue pseudobulk marker program ran in the opposite direction (AUC 0.0476, p = 0.00822); 0 of 4,570 detected marker genes reached FDR < 0.05 in the pseudobulk DE comparison. Caveats retained in the manuscript: the normal reference contains only 5–6 donors, so AUC 1.000 should not be extrapolated as a strong population effect; pseudobulk DE was not corrected for dataset, and dataset and disease are partly collinear.

**Paste-ready English paragraph:**
> We agree that a patient-level rather than cell-level test is the appropriate level for the projection comparison. In this revision we added a donor-level pseudobulk check (§2.13, Figure 13): the suppressive-TAM fraction and within-TAM tam_m2 score remained enriched in ccRCC at the donor level (AUC 1.000; p = 0.00568 and 0.00577), while the whole-tissue pseudobulk marker program ran in the opposite direction, and 0 of 4,570 detected marker genes reached FDR < 0.05. The normal reference contains only 5–6 donors, so this AUC should not be read as a strong population effect; the projection remains a descriptive cross-dataset comparison and must not be read as independent validation of the bulk risk model.

### D2. Panel-universe bootstrap stability and optimism correction — completed

**Result:** B = 500 nonparametric bootstrap resamples (n = 532, with replacement) on the same 532-tumour/175-event TCGA input, over the 119-gene panel universe (§2.14, Figures 14–15). C-index: original 0.7258, apparent mean 0.7634, test mean 0.7094, optimism 0.0540, corrected 0.6717. Calibration slope: original 1.0000, test mean 0.7102, optimism 0.2898, corrected 0.7102. Selection frequency above 0.70: LUCAT1 0.954, LILRA4 0.826, MT1G 0.796, DLAT 0.720, ALDOB 0.714; below 0.70: XCL1 0.444, AURKB 0.482, TPSB2 0.528, DPEP1 0.566, SLC6A3 0.602, TROAP 0.604, HJURP 0.640. This is an internal single-cohort bootstrap and does not constitute external validation of stability or transportability.

**Paste-ready English paragraph:**
> We acknowledge that a single training-cohort LASSO/Cox fit does not by itself characterize panel stability or optimism. In this revision we ran a panel-universe B = 500 bootstrap audit (§2.14, Figures 14–15): the optimism-corrected C-index was 0.6717 and the corrected calibration slope was 0.7102, and five of twelve panel genes were selected in more than 70% of resamples while seven were retained less frequently. This is an internal single-cohort stability and optimism check, not external validation; the panel remains a candidate signature pending larger independent validation. The lambda.min versus lambda.1se membership sensitivity and bootstrap CIs for the corrected metrics are not reported in this revision.

### D3. Figure-internal working labels and production relabel — deferred

**Reason:** Some exported PNG panel titles still carry the internal working label "M2"; relabeling requires regenerating those figures from the source objects.

**Paste-ready English paragraph:**
> The reader-facing manuscript text no longer contains the internal working code for the model. A small number of exported figure panels retain an internal working label in their embedded title; these will be relabeled to the neutral "12-gene signature" descriptor in the production figure update before final acceptance.

### D4. Wet-laboratory / functional validation — not performed

**Reason:** This is a retrospective, fully computational study; no perturbation, protein assay or prospective experiment was available in scope.

**Paste-ready English paragraph:**
> We agree that functional perturbation is the decisive test of mechanism. This study is a retrospective, fully computational analysis built exclusively on public, de-identified transcriptomic and clinical cohorts; no cell line, organoid, knockdown/overexpression, protein measurement or prospective experiment was performed. All mechanistic and treatment-related inferences are framed as hypotheses requiring future experimental validation, and the study does not claim that any panel gene, DLAT or copper biology drives TAM polarisation, tumour growth or treatment response.

---

## Cohort accounting summary (supporting the above)

| Cohort | n | Events | Statistic | Source |
|---|---|---|---|---|
| TCGA-KIRC OS (unadjusted KM/ROC) | 532 | 175 | KM p = 1.31 × 10⁻¹⁴; AUC 0.788 / 0.732 / 0.761 | `bulk_risk_km.csv`, `bulk_risk_timeroc.csv` |
| TCGA-KIRC multivariable complete cases | 522 | 173 | HR 1.933 (1.577–2.369), p = 2.24 × 10⁻¹⁰ | `bulk_risk_cox_multivariable.csv` |
| TCGA-KIRC DSS | 521 | 109 | KM p = 2.15 × 10⁻¹⁶ | `bulk_risk_km.csv` |
| TCGA-KIRC PFI | 530 | 160 | KM p = 9.19 × 10⁻¹⁴ | `bulk_risk_km.csv` |
| E-MTAB-1980 | 101 | 23 | C-index 0.745; KM p = 0.00054; AUC 0.826 / 0.738 / 0.749 | `bulk_emtab1980_survival_summary.csv` |
| GSE29609 | 39 | 17 | KM p = 0.246; AUC3y 0.351; C-index 0.631; direction inverted | `bulk_external_validation_summary.csv` |
| GSE167573 (TFE3, exploratory) | 56 outcome (55 fit) | 10 | KM p = 0.040; C-index 0.707; AUC 0.626 / 0.729 / 0.469 | recomputed; `bulk_external_validation_summary.csv` |
| Braun/CheckMate 025 | 311 | — | Benefit AUC 0.562 (p = 0.078); ORR AUC 0.486 (p = 0.860) | `bulk_braun_response_auc.csv`, `bulk_braun_risk_cox.csv` |

## Declarations status

- Author contributions: Z.L., K.Y. and D.W. — Methodology, Validation, Investigation, Formal analysis, Data curation, Writing – review & editing (Z.L. also Writing – original draft; D.W. also Resources and Supervision as co-corresponding author); Y.M. — Investigation, Data curation, Writing – review & editing; J.Y. — Conceptualization, Resources, Supervision, Project administration.
- Conflicts of interest: none declared.
- Funding: no specific funding received from public, commercial, or not-for-profit agencies.
- Ethics: public de-identified data only; IRB approval not required; informed consent not sought.
- AI use: Doubao used for language polishing, descriptive drafting and response-template formatting; all AI-assisted text reviewed and verified by the authors.
- Acknowledgements: Not applicable.
- Code repository: https://github.com/dmuliuzhenglin-ai/ccRCC-TAM-signature (scripts, figures, intermediate tables and the fixed 12-gene signature formula); no persistent archive DOI is assigned; large derived R objects are available from the corresponding author on reasonable request.
