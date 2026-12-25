source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
cf <- sig$coef

# ---- Risk formula text -------------------------------------------------------
terms <- sprintf("%+.4f * z_%s", cf$coef, cf$gene)
formula_line <- paste(terms, collapse = " + ")
note <- c(
  "Bulk cuproptosis-associated signature (rebuilt from new scRNA candidate pool)",
  paste("seed:", SEED, "| TCGA modeling cohort:", sig$n_samples, "samples | OS events:", sig$n_events),
  "",
  "Risk score formula (fixed coefficients; TCGA tumor reference scaling):",
  "  z_i = (expr_i - mean_TCGA_i) / sd_TCGA_i",
  paste0("  risk_score = ", formula_line),
  "",
  "Reference scaling means/SDs are stored in bulk_signature.rds$ref_scale;",
  "external cohorts are normalized with these TCGA reference mean/SD (missing genes contribute z=0).",
  "",
  "Coefficient table: results/tables/bulk_signature_coef.csv",
  "",
  "Key limitations (honest reporting):",
  "1. Multivariable Cox retains all LASSO-selected genes; only CCL22 reaches FDR<0.05 in the",
  "   multivariable model; other coefficients are attenuated by inter-gene collinearity.",
  "2. External validation is mixed: E-MTAB-1980 AUC 0.74/0.76/0.74 but log-rank p=0.098 (NS);",
  "   GSE29609 log-rank p=0.002 but AUC<0.5 with HR=0.23 (direction inverted vs TCGA);",
  "   GSE167573 (TFE3-translocation RCC, exploratory only) HR~1, p=0.96, no discrimination.",
  "3. No local GDSC expression/IC50 training matrix and oncoPredict/pRRophetic are not installed",
  "   offline; predicted IC50 was NOT computed. Drug-target columns are expression-proxy associations only.",
  "4. TIDE-like dysfunction/exclusion scores use public marker sets and are NOT the official TIDE web score.",
  "5. Braun CM-025: Benefit AUC=0.530 (p=0.384), ORR AUC=0.420 (p=0.313); PFS Cox HR~1 (NS) in all",
  "   arms. The score does NOT discriminate ICB responders; associations should be framed as immune-state/",
  "   outcome correlation, not response prediction.",
  "6. None of the 12 cuproptosis anchor genes survived LASSO into the final signature; anchors are",
  "   protective in univariate Cox but were zeroed by the LASSO fit. The signature's cuproptosis anchoring",
  "   rests on the pool/evidence intersection, not on retained anchor genes.",
  "7. GSE167573 is TFE3-translocation RCC (non-ccRCC) and is exploratory/secondary only."
)
writeLines(note, file.path(TDIR, "bulk_signature_formula_notes.txt"))
cat("written bulk_signature_formula_notes.txt\n")
