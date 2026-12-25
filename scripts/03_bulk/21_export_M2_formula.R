# =============================================================================
# 21_export_M2_formula.R
# Export selected main model M2: risk formula notes + coefficient table.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")

m2 <- readRDS(file.path(RDIR, "bulk_signature_M2.rds"))
co <- m2$coef
write_csv(co[, c("gene", "coef", "HR", "CI_low", "CI_high", "p_value", "fdr")],
          "bulk_signature_M2_coefficients")

anchors <- intersect(co$gene, CUPROPTOSIS_GENES)
pos <- co[co$coef > 0, ]$gene
neg <- co[co$coef < 0, ]$gene

note <- c(
  "Selected main model: M2 (biology-focused universe, LASSO Cox)",
  paste0("Seed: ", m2$seed, "; training n=", m2$n_samples, ", events=", m2$n_events, "."),
  "",
  "Standardization: z_i = (expr_i - mean_TCGA_i) / sd_TCGA_i, computed on the TCGA",
  "training reference; genes absent in a test cohort are set to z=0.",
  "",
  "Risk score (linear predictor, M2):",
  paste0("  RS = ", paste0(sprintf("%.4f*z_%s", co$coef, co$gene), collapse = " + ")),
  "",
  "Higher RS = higher predicted risk (worse survival).",
  paste0("Positive coefficient genes: ", paste(pos, collapse = ", ")),
  paste0("Negative coefficient genes: ", paste(neg, collapse = ", ")),
  paste0("Cuproptosis anchor retained: ", ifelse(length(anchors), paste(anchors, collapse = ", "), "none")),
  "",
  "Selection rule trace:",
  "1. GSE29609 (n=39) reported only, not a veto; GSE167573 TFE3 non-ccRCC excluded; Braun excluded.",
  "2. E-MTAB-1980 direction check: M1 C-index 0.712, M2 0.745, M3 0.682 all >0.5 (high=worse), all pass.",
  "3. Tiebreak: anchor>=1 > fewer genes > higher bootstrap frequency > better TCGA fit.",
  "   Only M2 retains an anchor (DLAT); it also has the best E-MTAB C-index and the only",
  "   significant E-MTAB KM (p=0.00054). M2 selected.",
  "",
  "Caveats: GSE29609 direction inverted in all models (low-weight cohort); GSE167573 null;",
  "Braun response AUC ~0.5, no model predicts ICB response."
)
writeLines(note, file.path(TDIR, "bulk_signature_M2_formula_notes.txt"))
cat("M2 anchors:", paste(anchors, collapse = ","), "\n")
cat("DONE 21.\n")
