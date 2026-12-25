# New Analyses Notes — First-Tier Additions to the M2 Manuscript

Date: 2026-12-25. Scope: three completed, independently verified analyses integrated into `manuscript_M2.md` and rebuilt into `manuscript_M2.docx`. All numbers below are taken from the persisted CSVs and analysis logs; no value was reconstructed from memory. No external action (submission, upload, publication) was performed. The funding, ethics, AI-use and acknowledgement declarations are finalized; no repository URL or archive DOI was created.

## 1. Donor-level pseudobulk check of the suppressive TAM state

- **Manuscript location:** Results §2.13; Methods §4.12; Limitations §3.5 (projection/pseudoreplication bullet); Abstract Methods/Results.
- **Figure:** Figure 13 (`Fig_donor_pseudobulk.pdf/.png`).
- **Tables:** `scrna_donor_pseudobulk_summary.csv`, `scrna_donor_level_consistency.csv`, `scrna_donor_pseudobulk_supp_marker_DE.csv`, `scrna_donor_pseudobulk_DE_FDR05.csv`.
- **Script:** `scripts/02_scRNA/12_donor_pseudobulk.R`.
- **Method:** Raw counts were summed per sample (donor = sample_id; the repeated GSE159115 patient field was not used as the donor key), producing a 22,307-gene × 32-donor pseudobulk matrix across 77,623 cells. Three donor-level indicators were derived: suppressive-TAM fraction among TAMs, mean tam_m2 score within TAMs, and the whole-tissue mean log2(CPM+1) of the suppressive-TAM marker program. Within GSE159115, 7 ccRCC donors were compared with the 5 normal donors available for TAM-level indicators (one normal donor had no TAM and was excluded from the fraction and score) by Wilcoxon rank-sum test. Pseudobulk DE used an edgeR quasi-likelihood design (~group), TMM normalization and `filterByExpr`, with Benjamini–Hochberg FDR [22]. GSE207493 (19 ccRCC, no normal reference) was summarized descriptively only.
- **Key findings:**
  - Suppressive-TAM/TAM fraction: median 0.6556 vs 0.0183, AUC 1.000, p = 0.00568; direction consistent with the cell-level enrichment.
  - Within-TAM tam_m2 mean: median 1.5436 vs 0.5666, AUC 1.000, p = 0.00577; direction consistent with the cell-level result.
  - Whole-tissue pseudobulk marker program: median 3.1314 vs 3.4237, AUC 0.0476, p = 0.00822; direction opposite to the cell-level TAM signal.
  - edgeR QL DE: 45 genes at FDR < 0.05 genome-wide (22,140 tested); 0 of 4,570 detected marker genes reached FDR < 0.05 (most significant marker FDR ≈ 0.050).
- **Caveats stated in the manuscript:** The normal reference contains only 5–6 donors, so the AUC of 1.000 should not be extrapolated as a strong population effect. The whole-tissue pseudobulk program reflects epithelial composition, batch/platform effects and resident-myeloid genes in the broad marker set; the TAM composition/intrinsic score and the whole-tissue expression program are distinct levels and cannot be substituted for one another. Pseudobulk DE was not corrected for dataset, and dataset and disease are partly collinear.

## 2. Bootstrap resampling stability and optimism correction

- **Manuscript location:** Results §2.14; Methods §4.13; Limitations §3.5 (training-cohort performance bullet); Conclusions §3.7.
- **Figures:** Figure 14 (`Fig_M2_bootstrap_freq.pdf/.png`), Figure 15 (`Fig_M2_bootstrap_coef.pdf/.png`).
- **Tables:** `bulk_M2_bootstrap_gene_summary.csv`, `bulk_M2_bootstrap_optimism_summary.csv`; long tables `bulk_M2_bootstrap_gene_coef.csv`, `bulk_M2_bootstrap_optimism.csv`.
- **Scripts:** `scripts/03_bulk/23_M2_bootstrap_stability.R`, `23b_bootstrap_figures.R`.
- **Method:** B = 500 nonparametric bootstrap resamples (n = 532, with replacement) on the same 532-tumour/175-event TCGA input, over the 119-gene panel universe (alpha = 1, lambda.min, five-fold CV, seed 20261224). Each resample repeated the univariable Cox FDR gate, LASSO Cox selection and multivariable Cox fit. For the 12 panel genes the selection indicator and multivariable coefficient were recorded (coefficient = 0 when absent from that resample's model). Harrell optimism was the mean apparent-minus-test difference: apparent metric evaluated the bootstrap model on its own bootstrap sample; test metric evaluated it on the original 532-sample cohort; corrected metric = full-sample metric − optimism. Metrics were the C-index and the Cox calibration slope. The fixed full-sample coefficients were not refit or replaced.
- **Key findings:**
  - C-index: original 0.7258, apparent mean 0.7634, test mean 0.7094, optimism 0.0540, corrected 0.6717.
  - Calibration slope: original 1.0000, apparent mean 1.0000, test mean 0.7102, optimism 0.2898, corrected 0.7102.
  - Selection frequency above 0.70: LUCAT1 0.954, LILRA4 0.826, MT1G 0.796, DLAT 0.720, ALDOB 0.714.
  - Selection frequency below 0.70: XCL1 0.444, AURKB 0.482, TPSB2 0.528, DPEP1 0.566, SLC6A3 0.602, TROAP 0.604, HJURP 0.640.
  - Sign consistency among non-zero estimates ranged 0.82–0.99; lowest for TROAP (0.821) and AURKB (0.867).
- **Caveats stated in the manuscript:** The panel is described as a candidate signature; several members are not stably retained under resampling. Coefficient medians/quantiles mix "not selected" (coefficient 0) with "selected effect"; `prop_nonzero` and `sign_consistency` should be read alongside frequency. This is an internal single-cohort bootstrap and does not constitute external validation of stability or transportability. B = 500 was checkpointed; results are contingent on the fixed seed and frozen input objects. The wording deliberately avoids "reproducible".

## 3. Multi-cohort OS meta-analysis

- **Manuscript location:** Results §2.15; Methods §4.14; Limitations §3.5 (external cohorts and pooled association bullet); Abstract Results.
- **Figures:** Figure 16 (`Fig_meta_forest.pdf/.png`), Figure 17 (`Fig_meta_funnel.pdf/.png`).
- **Tables:** `bulk_meta_cohort_estimates.csv`, `bulk_meta_overall.csv`.
- **Script:** `scripts/03_bulk/24_bulk_meta_analysis.R`.
- **Method:** Per-cohort high-vs-low contrasts were univariable Cox models Surv(OS time, death) ~ high-risk group; group followed the saved cohort split, or the cohort median risk score where no saved group existed. yi was the model coefficient (log HR), vi its squared standard error. Random-effects pooled estimates used the REML estimator in metafor 5.0-1 [62]; heterogeneity was summarized by τ², I² and Cochran's Q. Sensitivity models dropped the non-ccRCC GSE167573 cohort and the direction-inverted GSE29609 cohort. Small-study asymmetry was assessed by Egger regression and Begg rank correlation. All contrasts are unadjusted and were not adjusted for age, sex, stage or other covariates; survival models used the R survival package [63].
- **Per-cohort estimates:**

  | Cohort | ccRCC | n / events | high / low | HR (95% CI) | p |
  |---|---|---|---|---|---|
  | TCGA-KIRC | yes | 532 / 175 | 266 / 266 | 3.453 (2.469–4.828) | 4.42 × 10⁻¹³ |
  | E-MTAB-1980 | yes | 101 / 23 | 51 / 50 | 5.459 (1.856–16.060) | 0.00205 |
  | GSE29609 | yes | 39 / 17 | 20 / 19 | 0.566 (0.214–1.499) | 0.252 (direction inverted) |
  | GSE167573 | no (TFE3) | 55 / 10 | 28 / 27 | 6.628 (0.831–52.847) | 0.0742 |

- **Pooled and sensitivity results:**
  - Overall k = 4: HR 2.647 (95% CI 0.884–7.925), p = 0.0818, τ² = 0.928, I² = 81.5%, Q = 13.67, Q p = 0.00339.
  - ccRCC only (drop GSE167573), k = 3: HR 2.236 (0.610–8.195), p = 0.225, τ² = 1.136, I² = 87.9%, Q p = 0.00141.
  - Drop direction-inverted GSE29609, k = 3: HR 3.646 (2.657–5.004), p = 1.14 × 10⁻¹⁵, τ² = 0, I² = 0.0%, Q p = 0.620.
  - Small-study asymmetry: Egger z = 0.370, p = 0.711; Begg τ = −0.333, p = 0.750.
- **Caveats stated in the manuscript:** The pooled estimate is driven mainly by TCGA-KIRC and E-MTAB-1980. Between-cohort heterogeneity is high and the overall CI crosses 1; the association is not presented as a universally validated prognosis signal. With only k = 4 studies, the asymmetry tests have low power: no strong evidence of small-study asymmetry was detected, but publication bias cannot be ruled out. The contrasts are univariable and unadjusted for clinical covariates.

### New cohorts not included (transparent record)

The following public ccRCC bulk records were checked but excluded because per-sample OS time and death status were not available in the public records and could not be verified under the current network restrictions; no event count was imputed (see `docs/cohort_discovery/candidate_cohorts.md`):

- **GSE73731** (265 ccRCC, GPL570; companion PMID 28779136): GEO supplementary holds only CEL raw files and a file list; no processed matrix or clinical/OS table; series matrix/family soft were unreachable; companion-paper supplement was unreachable.
- **GSE40435** (202 = 101 ccRCC tumour + 101 paired adjacent non-tumor, GPL10558; companion PMID 23526956): no clinical/OS table in the GEO record; tumour/normal split and OS follow-up are not encoded in the record; companion supplement unreachable.
- **GSE254566** (91 ccRCC, GPL16791; companion PMID 38810179): primary endpoint is DFS; OS is secondary; deposited raw counts/logCPM only, with no OS table.

## 4. New software references

- EdgeR [22] and glmnet [24] were already listed and are not duplicated.
- **Reference 62:** Viechtbauer, W. Conducting meta-analyses in R with the metafor package. *J. Stat. Softw.* **2010**, *36*(3), 1–48. https://doi.org/10.18637/jss.v036.i03 (metafor 5.0-1).
- **Reference 63:** Therneau, T. A Package for Survival Analysis in R. R package version 3.8-9; https://CRAN.R-project.org/package=survival (survival 3.8-9).
- Both entries were taken from the R package `citation()` metadata; no PMID was invented.

## 5. Manuscript and package counters after integration

- Embedded figures: 33 (Figures 1–17; Figures 13–17 are the five new panels).
- Reference list: 63 numbered entries (continuous, 1:1 with in-text citations).
- Table: one 13 × 8 table, unchanged.
- Manuscript source: `docs/manuscript_M2.md`; built DOCX: `submission_package/1_manuscript/manuscript_M2.docx`.
- The five new figure PDF/PNG pairs are in `submission_package/2_figures/`; the ten new result CSVs are in `submission_package/3_tables/`.
