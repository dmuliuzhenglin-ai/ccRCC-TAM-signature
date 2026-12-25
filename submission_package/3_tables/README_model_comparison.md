# Note on bulk_model_comparison.csv

The TCGA-KIRC KM p-value and 1-/3-/5-year AUC columns in this comparison table were computed on the **522 complete cases** with available age, sex, stage and grade (173 deaths), matching the multivariable Cox cohort. They are a complete-case internal comparison, not the headline OS analysis.

The headline TCGA-KIRC OS statistics reported in the manuscript (§2.6) use the **532 tumours with available OS (175 deaths)**: KM log-rank p = 1.31 × 10⁻¹⁴; AUC 0.788 / 0.732 / 0.761. The 532/175 OS cohort and the 522/173 complete-case model are reported separately and are never averaged.

The multivariable adjusted HR 1.933 (95% CI 1.577–2.369, p = 2.24 × 10⁻¹⁰) is the complete-case model on 522 tumours.

## Selection-frequency table (`bulk_M3_selection_frequency.csv`)

This 200-resample LASSO selection-frequency table was generated over a **broader comparator universe** than the panel's own candidate universe; it is therefore not a direct stability audit of the 12-gene signature. The per-gene frequencies reported in the manuscript are extracted from this file. A panel-universe bootstrap selection-frequency audit, LASSO lambda.min vs lambda.1se sensitivity, and bootstrap optimism correction for the reported C-index, AUCs and HRs were not performed at revision time (see Point-by-Point Response, deferred item D2).
