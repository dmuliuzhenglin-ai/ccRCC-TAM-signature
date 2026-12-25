# Reviewer Report

## 1. Manuscript information

- **Title:** Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma
- **Journal target:** International Journal of Molecular Sciences (IJMS), MDPI
- **Manuscript file reviewed:** `docs/manuscript_M2.md` (IMRaD structure; 46 references with PMID/DOI)
- **Analyst-reviewed supporting materials:** `docs/terminology_framework.md`, `docs/analysis_conventions.md`, `docs/independent_projection_notes.md`, `docs/hpa_evidence_notes.md`; scripts `scripts/02_scRNA/04_cuproptosis_score.R`, `scripts/02_scRNA/03_annotate.R`; result tables under `results/tables/` (bulk KM/time-dependent ROC, multivariable Cox, external validation summary, Braun response AUC, model comparison, M2 coefficients, independent projection consistency, HPA IHC evidence, TIDE-like proxy).
- **Model under review:** 12-gene fixed-coefficient Cox/LASSO signature (LUCAT1, MT1G, XCL1, AURKB, HJURP, TROAP, TPSB2, DLAT, DPEP1, SLC6A3, ALDOB, LILRA4); one curated cuproptosis anchor (DLAT) retained.

Line numbers below refer to the actual `manuscript_M2.md` file.

---

## 2. Summary

The authors integrate two public ccRCC single-cell atlases (GSE207493, GSE159115; 32 samples, 77,623 QC-passing cells) to define suppressive TAM, exhausted-CD8, Treg and CAF states, infer cell–cell communication and pseudotime trajectories, and assemble a 1,385-gene candidate pool. This pool is then intersected with TCGA-KIRC expression, DEGs, WGCNA modules and a univariable Cox universe, and a 12-gene risk signature is derived by univariable Cox screening, five-fold cross-validated LASSO Cox and a multivariable Cox model. Prognostic performance is reported on TCGA-KIRC, transferred without refitting to E-MTAB-1980, and characterized for immune/checkpoint associations, TIDE-like proxies, target transcripts, HPA immunohistochemistry and an independent leave-one-dataset-out (LODO) single-cell projection.

**Strengths acknowledged by this reviewer:**

- The manuscript is unusually explicit about negative results: the signature does not discriminate ICB benefit or objective response in the Braun/CheckMate 025 cohort (AUC 0.562 and 0.486; §2.11, line 126), and the authors state this is a prognostic/contexture marker rather than a predictive biomarker (Abstract, line 21; §3.4, line 174).
- Panel provenance is documented gene-by-gene (Table 1, lines 75–89), and mixed positive/negative coefficients are correctly framed as conditional adjusted associations rather than marginal gene effects (line 90).
- The two secondary bulk cohorts are weighted honestly: GSE29609 is reported as event-limited, non-significant and direction-inverted; GSE167573 is identified as TFE3-translocation RCC, not ccRCC, and treated as exploratory only (§2.8, lines 108–110).
- Reproducibility measures are in place: fixed seed 20261224, declared package versions (§4.11, line 245), documented QC thresholds, and a fixed formula with TCGA reference standardization (§4.6, line 225).
- The authors disclose the principal computational limitations (retrospective design, proxy immune estimates, cell-level pseudoreplication in the projection, no drug-sensitivity imputation) in §3.5, lines 180–189.

The core analysis is a descriptive, observational transcriptomic prognosis study. Its central claims — risk stratification in TCGA, directional reproduction on one independent microarray platform, and association with a suppressive checkpoint-rich contexture — are broadly supported by the presented tables. The principal weaknesses are insufficient reporting of model stability and internal optimism, a tension between the title/framing and the actual panel composition (one retained anchor out of 12 genes), and a set of cohort-caliber, terminology and submission-completeness issues that need to be resolved before the claims can be evaluated cleanly.

---

## 3. Overall recommendation

**Recommendation: Major revision.**

The study addresses a reasonable question for IJMS, the analysis pipeline is coherent, and the reporting of null findings is a genuine strength. However, the current version is not ready for acceptance for the following reasons:

1. The stability of the 12-gene panel and the internal optimism of the reported C-index/AUC/HR estimates are not adequately assessed or reported; most panel genes do not reach conditional significance in the multivariable model, and no resampling-based selection frequency for the M2 universe is presented (Comment M6).
2. The "cuproptosis" framing sits uneasily with the evidence: only one of 12 panel genes is a curated anchor, the bulk cuproptosis score is negatively correlated with risk, and the macrophage trajectory does not co-vary with the cuproptosis program. The title, abstract and keywords need to be aligned so that a single retained marker is not read as a cuproptosis module (Comment M2).
3. Several statements rest on reference-based proxies and on cell-level tests that treat cells as independent units; the limits of these inferences need to be stated more precisely in Results as well as in Limitations (Comments M3, m3).
4. Cohort accounting and internal consistency of the two TCGA analysis sets (532/175 vs 522/173), secondary cohort sample counts, and submission placeholders require correction (Comments M4, M5, m4, m6, m7).

None of the required corrections requires new wet-laboratory work; the additional analyses requested below are feasible within the public-data, computational scope. If the authors address the Major comments below and the associated reporting gaps, the manuscript could be reconsidered.

---

## 4. Major Comments

### M1. Causal and functional claims remain associative; the functional-validation boundary should be tightened in Results and gene-level interpretation [Category ①: pure-computational, no wet-lab causal efficacy]

- **Location:** Abstract, lines 19–21; §3.2, lines 150–166; §3.5, lines 180–181; Methods §4.11, line 245.
- **Issue:** The study is explicitly retrospective and fully computational, with no perturbation, protein validation or functional assay. Several gene-level paragraphs in §3.2 interpret individual genes through literature-derived mechanisms (e.g., LUCAT1 as an oncogenic regulator, XCL1 as a DC-recruiting chemokine, AURKB/HJURP/TROAP as proliferative components, LILRA4 as a pDC receptor). The Limitations section states this boundary (line 180), but the Results and Discussion prose occasionally drifts toward mechanism.
- **Why it matters:** For a signature whose panel was selected by prognostic association, gene-level mechanistic narrativization can overstate what the data support; reviewers and readers cannot tell which statements are observed in this cohort and which are imported from prior literature.
- **Requested action:**
  - *Clarify/rewrite:* In §3.2, preface each gene-level paragraph so that literature-derived function is explicitly distinguished from what this analysis observed (expression provenance, coefficient sign, conditional association). Ensure no verb in the Results implies causation, induction, polarization or protection attributable to a panel gene.
  - *Clarify:* Restate in the Abstract Conclusions and §3.4 that no causal role for any panel gene, DLAT or copper biology in TAM polarization or prognosis has been tested; functional validation is future work. No new experiment is requested of the authors at this revision stage; this is a framing and disclosure requirement.

### M2. Title/abstract/keywords imply a cuproptosis-associated signature, but only one anchor gene is retained and the data do not support a copper-death axis [Category ②: only DLAT retained; title vs "cuproptosis" naming]

- **Location:** Title, line 1; running title, line 3; Abstract, lines 17, 19, 21, 23; §2.5, line 69; §2.9, line 114; §3.1, lines 142–144; Table 1, line 84; Keywords, line 23.
- **Issue:** The panel contains 12 genes; among the 12 curated cuproptosis anchors (FDX1, LIAS, LIPT1, DLAT, DLD, DLST, PDHA1, PDHB, SLC31A1, ATP7A, ATP7B, ATOX1; §2.4, line 63) only DLAT survives selection. The manuscript's own data indicate the risk axis is not organized around copper death: the bulk ssGSEA cuproptosis score correlates negatively with risk (ρ = −0.517, §2.9, line 114), the macrophage pseudotime does not co-vary with the cuproptosis program (ρ = 0.052, p = 0.393; §2.3, line 59), and the M2 single-cell score is higher in normal-adjacent cells in both LODO directions (`scrna_independent_projection_consistency.csv`). DLAT itself carries a negative adjusted coefficient and a non-significant conditional association (HR 0.905, p = 0.242; Table 1, line 84).
- **Why it matters:** The "cuproptosis marker" element in the title and keywords, however qualified, leads readers to expect a copper-death program represented in the panel. The present evidence supports a single retained lipoylated TCA-cycle marker, not a cuproptosis signature.
- **Requested action:**
  - *Clarify/rewrite:* Either (a) reframe the title and keywords so the headline identity is the single-cell-anchored suppressive TAM/immune signature, with DLAT described as a retained metabolic marker in the subtitle, or (b) if the current title is retained, add an explicit early statement (Abstract and §3.1) that the panel is not a cuproptosis module, that 11 of 12 genes trace to immune/proliferative/epithelial streams, and that the anchor's inclusion does not imply a copper-death mechanism.
  - *Check consistency:* Ensure §2.5 (line 69), §3.1 (line 144) and §3.3 (line 170) do not describe the model as combining cuproptosis machinery with immune genes; the wording should match the approved descriptor "single-cell-anchored immunosuppressive TAM signature retaining the cuproptosis marker DLAT."
  - No re-analysis is requested; this is a nomenclature and evidence-alignment issue.

### M3. Single-cell integration, the LODO projection and cell-level inference carry batch and pseudoreplication limitations that need stronger qualification in Results [Category ③: integration batch effects, cell-level pseudoreplication, LODO limits]

- **Location:** §2.1, lines 45–47; §2.3, line 57; §2.12, line 132; Methods §4.2, line 207; §4.10, line 241; Limitations, line 185.
- **Issue:**
  - The main atlas pools two datasets integrated with Harmony using sample as the batch variable; no sensitivity analysis against unintegrated or alternative integration (CCA/scVI) is reported, and rare-state separation after integration is not quantified.
  - In the LODO projection, reference and target datasets are not jointly integrated; the target is scored on its own log-normalized expression, and no batch correction is applied between reference and target (`independent_projection_notes.md`, §1, §5). The reported enrichment tests are cell-level Wilcoxon/Fisher tests: suppressive-TAM OR 64.5 (p = 3.05 × 10⁻²⁰⁹) and OR 49.4 (p = 6.48 × 10⁻²⁴⁶) (`scrna_independent_projection_consistency.csv`, lines 3, 5). Cells from the same patient are not independent, so these p-values are anti-conservative. The reverse-direction comparison (GSE159115 → GSE207493) uses the reference normal baseline because GSE207493 has no internal normal tissue; this is correctly disclosed on line 132, but it is easy to misread as an internal tumour-vs-normal test.
- **Why it matters:** The projection is offered as orthogonal support for the suppressive-TAM state. If batch composition or patient-level clustering drives the enrichment, the effect size (and its significance) would not transfer to patient-level inference.
- **Requested action:**
  - *Additional analysis (feasible, computational):* Provide a patient-level (pseudobulk) summary for the projection: aggregate suppressive-TAM fraction and signature score per donor, and report between-donor contrasts (e.g., donor-level medians with a patient-level test or a donor-stratified estimate), so the enrichment is not established solely on cells as units.
  - *Clarify/rewrite:* In §2.12, state explicitly that (i) no cross-dataset batch correction was applied in the projection, (ii) cell-level tests may be inflated by pseudoreplication, and (iii) the reverse-direction normal comparison references the GSE159115 normal baseline rather than GSE207493 normal tissue. If a patient-level check cannot be added within the revision, downgrade the projection conclusion to descriptive and remove implication of independent validation.

### M4. Two TCGA analysis calibers must be kept distinct throughout; reported KM/ROC/HR figures must map unambiguously to their cohort [Category ⑤: 532/175 vs 522/173]

- **Location:** Abstract, line 19; §2.6, lines 94–96; Methods §4.7, line 229; Tables/Fig4 panels; `bulk_risk_km.csv`, `bulk_risk_timeroc.csv`, `bulk_risk_cox_multivariable.csv`, `bulk_model_comparison.csv`.
- **Issue:** The manuscript reports unadjusted KM and time-dependent ROC on 532 tumours with 175 deaths, and the multivariable Cox model on 522 complete cases with 173 deaths (ten tumours excluded for missing age/sex/stage/grade). This distinction is stated on line 96, which is appropriate. However, the comparison table (`bulk_model_comparison.csv`, M2 row) additionally reports a complete-case TCGA KM p-value and AUCs, i.e., a third set of training-cohort figures, and it is not obvious from the manuscript which n each Fig4 panel and each Abstract AUC correspond to. Secondary endpoints also use different cohorts: DSS 521 tumours/109 events; PFI 530 tumours/160 events (`bulk_risk_km.csv`), but the Results text reports only that DSS and PFI "were also separated" (line 94) without numbers.
- **Why it matters:** Mixing complete-case and OS-available cohorts in a single figure or summary would overstate internal discrimination; reviewers need to verify each statistic against its own denominator.
- **Requested action:**
  - *Clarify:* Annotate every KM/ROC/Cox result in §2.6 and Fig4 with its exact n and event count; confirm the Abstract AUCs (0.788/0.732/0.761) and log-rank p correspond to the 532/175 OS cohort, and the adjusted HR 1.933 (95% CI 1.577–2.369) to the 522/173 complete-case model.
  - *Additional analysis / reporting:* Add the DSS and PFI log-rank statistics (n/events, p) to §2.6, and reconcile the complete-case KM/ROC figures in the model-comparison table so the supplementary comparison does not present a second training-cohort performance set without labeling it.
  - Do not average the two OS cohorts or pair the 522/173 model with the 532/175 KM statistics.

### M5. Secondary bulk cohorts: weighting, direction and sample accounting must be unambiguous; GSE167573 sample count needs correction [Category ⑥: GSE29609 inverted/non-significant; GSE167573 non-ccRCC]

- **Location:** §2.8, lines 108–110; Methods §4.1, line 201; Limitations, line 184; `bulk_external_validation_summary.csv`, `bulk_external_risk_gse29609.csv`, `bulk_external_risk_gse167573.csv`.
- **Issue:**
  - GSE29609 (39 tumours, 17 events) is non-significant (KM p = 0.246; 3-year AUC 0.351; C-index 0.631) with an inverted Cox HR ≈ 0.15. This is correctly labeled non-validation, but the manuscript should state more explicitly that the inversion could reflect small event count, platform differences, or missing-gene imputation (genes absent in the target cohort are set to z = 0 per the formula notes), rather than biological reversal.
  - GSE167573 is TFE3-translocation RCC and must not support any ccRCC conclusion. The raw risk table contains 56 tumours with non-missing outcome (10 events); the manuscript states "55 samples and 10 events" (line 110). Normal-adjacent cores and samples with missing outcome should be listed as exclusions.
- **Why it matters:** Readers weighing generalizability need to know exactly how many tumours entered each secondary model and why the inverted cohort is not treated as a veto; a one-sample denominator error undermines confidence in the cohort accounting.
- **Requested action:**
  - *Clarify/rewrite:* In §2.8, state that GSE29609's inverted direction is not interpreted biologically, and list the likely technical contributors (17 events, platform transfer, missing-gene z = 0 imputation).
  - *Correct:* Reconcile the GSE167573 denominator (56 tumours with outcome, 10 events, per the raw table) and report exclusions (normal cores, missing OS). Reaffirm that this cohort is exploratory only and appears in no ccRCC claim, Abstract or Conclusions.
  - No additional validation cohort is requested; the authors should not be expected to obtain new public cohorts at this stage.

### M6. Panel stability, internal optimism and overfitting risk are under-assessed; resampling-based stability and optimism reporting are required [Category ⑧: sample size/events, overfitting, LASSO stability, bootstrap]

- **Location:** §2.5, lines 67–71; §2.7, line 100; §3.5, line 183; Table 1, lines 77–88; Methods §4.6, line 225; §4.7, line 229; `bulk_signature_M2_coefficients.csv`, `bulk_M3_selection_frequency.csv`, `18_build_models.R`.
- **Issue:**
  - The M2 panel was built once on the full TCGA sample: univariable Cox screening, a single five-fold CV LASSO fit, then a multivariable Cox on the retained genes. The training cohort has 175 OS events; twelve genes enter the final model. No resampling-based selection frequency for genes in the M2 universe, and no bootstrap optimism correction for the reported C-index, time-dependent AUCs or Cox HR, are reported for M2. A 200-bootstrap LASSO stability run exists in the pipeline, but it was applied to a comparator universe (M3), not the M2 universe; in that run most M2 panel genes appear at low selection frequency (e.g., DLAT 0.030, AURKB 0.010, TROAP 0.005, TPSB2 0.100, SLC6A3 0.110, ALDOB 0.095, HJURP 0.165, LUCAT1 0.215, XCL1 0.230, LILRA4 0.305, MT1G 0.390, DPEP1 0.415). Because the M3 universe differs, these are not a direct stability audit of M2, which is exactly why an M2-universe audit is needed.
  - In the final multivariable model, conditional p-values are non-significant for 10 of 12 genes (only LUCAT1 p = 0.0081 and LILRA4 p = 0.0033 reach p < 0.05; several conditional HR CIs are wide and span 1). The manuscript correctly warns not to read conditional coefficients as marginal effects (line 90), but this also means individual gene contributions are fragile.
  - The nomogram calibration uses bootstrap resampling (B = 1,000 per the pipeline), but the Methods do not state the number of resamples, and no external calibration is reported (disclosed on line 100).
- **Why it matters:** With one training cohort, 175 events and a selected 12-gene panel, internal discrimination can be optimistic; reviewers need evidence that panel membership and performance are not seed- or sample-specific before prognostic claims are generalized.
- **Requested action:**
  - *Additional analysis (feasible, computational):* (i) Run a bootstrap or repeated cross-validation stability audit on the M2 universe: report per-gene selection frequency across resamples, and the optimism-corrected C-index, 1/3/5-year AUC and Cox HR with bootstrap confidence intervals, alongside the apparent training values. (ii) Report LASSO lambda sensitivity (lambda.min vs lambda.1se) and whether panel membership changes materially.
  - *Reporting addition:* State the nomogram calibration bootstrap count and resampling method in §4.7; report the per-gene conditional CIs already in Table 1 as the uncertainty basis for the panel.
  - *Clarify:* If the resampling audit shows low panel stability, the Discussion should temper the "reproducible" descriptor and frame the panel as a candidate signature pending larger independent validation, consistent with the existing Limitations line 183.

---

## 5. Minor Comments

### m1. Program-score description should name the actual estimator and its properties [Category ④: Matrix::colMeans rather than UCell]

- **Location:** §2.2, line 51; Methods §4.3, line 211; `04_cuproptosis_score.R`, lines 54–58.
- **Issue:** Methods correctly describe scores as the sparse column mean of log-normalized expression (`Matrix::colMeans`) and note that Seurat AddModuleScore was avoided. The Results prose (line 51) says only "mean expression across log-normalized gene-set members," without stating that this is a raw mean of log-normalized values (not a rank-based or UCell/AddModuleScore score), and without noting that genes absent from the object are dropped from the set, so set size can vary between cells/datasets.
- **Requested action:** Align the Results wording with Methods; state that scores are unweighted means over observed members of each set, and note the known sensitivity to dropout and gene-set composition (already partially stated on line 211). Confirm in the Methods that UCell was not used and that no rank-based normalization was applied.

### m2. ICB null interpretation: clarify the nominally significant Cox associations are prognostic/confounded, not predictive [Category ⑦: CheckMate 025 does not predict ICB]

- **Location:** §2.11, line 126; §3.4, line 174; Methods §4.9, line 237; `bulk_braun_risk_cox.csv`.
- **Issue:** The AUC nulls (benefit 0.562, p = 0.078; ORR 0.486, p = 0.860) are correctly interpreted as non-discrimination. The arm-level Cox results include a nominally significant everolimus-arm PFS HR 1.094 (p = 0.0084) and pooled OS HR 1.055 (p = 0.015), while nivolumab-arm PFS/OS are non-significant. The manuscript notes no treatment-by-score interaction was tested (line 126), which is appropriate, but these two nominally significant pooled/everolimus associations should be explicitly described as prognostic confounders in a heterogeneous advanced-RCC cohort, not as signals of treatment effect.
- **Requested action:** Add one sentence in §2.11 and §3.4 stating that arm-level/pooled Cox HRs near unity with isolated nominal p-values do not constitute predictive evidence; no treatment-by-score interaction was estimable/reported, and checkpoint correlations describe contexture only. If a score-by-treatment interaction can be fitted from the public workbook, report it as a supplementary check; otherwise state the interaction was not assessed.

### m3. Immune infiltration and TIDE-like proxies: specify the reference signatures and keep proxy labeling consistent [Category ⑨: reference-based inference proxies]

- **Location:** §2.9, lines 114–118; Methods §4.8, line 233; Limitations, line 186; `bulk_immune_risk_assoc.csv`, `bulk_tide_risk_cor.csv`.
- **Issue:** Bulk immune contexture is summarized by "ssGSEA-style" scores and "ESTIMATE-like" estimates, and dysfunction/exclusion scores are explicitly TIDE-like proxies rather than the official TIDE classifier. This labeling is broadly correct, but the Methods do not list the reference gene sets used for each score, and the distinction between the proxy dysfunction/exclusion signatures and the published TIDE signatures is not documented. No deconvolution method was run offline, which should be stated alongside the proxy caveat.
- **Requested action:** In §4.8, list the reference programs and their source for each bulk score; state that no offline deconvolution (e.g., CIBERSORT/EPIC-type) estimate was computed. Keep "proxy" wording in Results and Figures for the TIDE-like scores, and avoid any shorthand that reads as an official TIDE result.

### m4. References, figure/table numbering, placeholders and terminology consistency [Category ⑩: references and presentation norms]

- **Location:** Title block, lines 5–9; Abstract; §2.1–§2.12 figure calls; Declarations, lines 251–261; References, lines 267–312; `figures/` directory.
- **Issue and requested actions:**
  1. **Submission placeholders:** Author names, affiliations, corresponding-author email and ORCID (lines 5–9), funding (line 257), CRediT author contributions (line 259), AI-use statement details (line 261), and the code-repository/Zenodo archive DOI (line 253) are still bracketed placeholders. These must be completed before submission; the data-availability statement should name the archived repository and persistent DOI.
  2. **Figure numbering:** The manuscript cites internal labels such as `Fig1_scRNA_atlas`, `Fig4d,f`, `Fig5e`, `Fig_HPA_IHC`, `Fig_independent_projection`, `Fig_compare_model_performance` (lines 45, 94, 106, 130, 132, 134). The figures directory contains two distinct "Fig1" outputs (atlas and study workflow), and two panels use underscore naming. Standardize to consecutive Figure 1–8 numbering with supplementary figures labeled separately, ensure every cited panel exists, and match panel labels (a)/(b)/(c) to the figure captions.
  3. **Reference verification:** The list contains 46 entries with PMID/DOI. Please verify that all 2025–2026 entries (e.g., Refs 16, 31, 33, 36, 37, 40, 41) resolve to the correct DOI/PMID with correct volume, issue and page metadata, and that in-text citation numbers match the reference list order.
  4. **Terminology:** Check consistent use of "ccRCC", "TAM", "CAF", "Treg", "ICB", "DSS/PFI", and British/American spelling; ensure units and time units (months) are stated in the survival tables and figures. Remove any internal model code from the reader-facing text (see m7).
  5. **Statements in tables:** Table 1 should state the multivariable model cohort (522 complete cases) and that conditional HRs are adjusted for the other 12 panel genes; univariable HRs come from single-gene Cox models (partially stated on line 90).

### m5. HPA antibody wording: distinguish validated-antibody availability from staining reliability tier [Category ②/⑩: protein-level evidence wording]

- **Location:** Abstract, line 19; §2.12, line 130; `hpa_evidence_notes.md`, §3–§4; `HPA_IHC_evidence.csv`.
- **Issue:** The Abstract states ten of eleven protein-coding genes had "validated immunohistochemistry antibodies." Per the HPA notes, 10 of 11 have ≥1 HPA-annotated antibody, but reliability tiers vary (Supported/Enhanced/Approved/Uncertain); HJURP and TROAP are marked Uncertain, and several genes show weak/absent tumour staining. MT1G lacks a validated antibody and LUCAT1 is a lncRNA excluded by design.
- **Requested action:** In §2.12, separate "antibody availability" from "reliability tier," note that several antibodies are Uncertain/Enhanced rather than Supported, and keep the explicit caveat that antibody presence and descriptive staining do not validate the transcriptomic association (already stated on line 130). Retain the CC BY 3.0 attribution in the HPA figure footer if micrographs are reproduced.

### m6. Report missing secondary-endpoint statistics and correct the GSE167573 denominator [Category ⑤/⑥/⑩]

- **Location:** §2.6, line 94; §2.8, line 110; `bulk_risk_km.csv`.
- **Issue:** DSS and PFI results are mentioned without n/events/p (DSS 521/109, p = 2.15 × 10⁻¹⁶; PFI 530/160, p = 9.19 × 10⁻¹⁴ per `bulk_risk_km.csv`). The GSE167573 count is stated as 55 samples but the outcome-available tumour set is 56 (10 events).
- **Requested action:** Add the DSS/PFI numbers to §2.6; reconcile the GSE167573 denominator and list exclusions.

### m7. Remove internal model code from the manuscript text [Category ⑩: terminology]

- **Location:** Table 1 title, line 73; Data availability, line 253; `bulk_signature_M2_formula_notes.txt`.
- **Issue:** The reader-facing manuscript references the internal model label "M2" (Table 1 title, line 73; archive note, line 253). Internal build labels should not appear in the published paper.
- **Requested action:** Replace "M2" with a neutral descriptor (e.g., "the 12-gene signature") in titles, declarations and any figure legend; retain internal codes only in the archived code and supplement.

### m8. Report nomogram/bootstrap details and internal validation scope [Category ⑧/⑩]

- **Location:** §2.7, line 100; Methods §4.7, line 229; pipeline `06_risk_stratification.R` (calibrate, B = 1,000).
- **Issue:** The nomogram, calibration and DCA are described as training-cohort outputs; the Methods do not state the bootstrap resample count for calibration or that no external calibration was performed.
- **Requested action:** State the calibration bootstrap number and method in §4.7, and confirm in §2.7 and §3.5 that the nomogram has not been externally calibrated. This is a reporting clarification; no additional model fit is strictly required beyond the M6 stability audit.

---

## 6. Overall advice to the authors

The study's strongest asset is its disciplined honesty: it reports a null ICB result, separates exploratory cohorts from validation, and documents where the panel's mixed coefficients come from. The revision should consolidate that strength into three lines of work: (1) run and report a resampling-based stability and optimism audit for the 12-gene panel; (2) align the title, abstract and keywords with a panel that retains one cuproptosis marker rather than a copper-death module; and (3) clean up cohort denominators, proxy-score provenance, figure numbering and submission placeholders. With those changes, the manuscript would be a credible descriptive single-cell-anchored prognostic transcriptomic study for ccRCC, with its prognostic and contexture claims kept clearly distinct from any predictive or mechanistic claim.
