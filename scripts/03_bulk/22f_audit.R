# =============================================================================
# 22f_audit.R  (Stage F, audit-only; does NOT re-run figure archiving)
# Refresh canonical M2 coef/notes, audit RDS/tables/figures, sessionInfo.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
suppressPackageStartupMessages({ library(data.table) })
set.seed(SEED)

m2 <- readRDS(file.path(RDIR, "bulk_signature_M2.rds"))
coef_df <- m2$coef

# ---- Refresh canonical signature coef/notes to M2 ---------------------------
write_csv(coef_df[, c("gene","coef","HR","CI_low","CI_high","p_value","fdr")],
          "bulk_signature_coef")
formula_str <- paste0(sprintf("%+.4f*z_%s", coef_df$coef, coef_df$gene), collapse = " + ")
m2_notes <- c(
  "Bulk cuproptosis-associated signature - selected main model M2 (biology-focused universe)",
  "seed: 20261224 | TCGA modeling cohort: 532 samples | OS events: 175 | 12 genes, anchor: DLAT",
  "",
  "Risk score formula (fixed coefficients; TCGA tumor reference scaling):",
  "  z_i = (expr_i - mean_TCGA_i) / sd_TCGA_i; missing genes in a cohort contribute z=0",
  paste0("  risk_score = ", formula_str),
  "",
  "Reference scaling means/SDs are stored in bulk_signature_M2.rds$ref_scale;",
  "external cohorts are normalized with these TCGA reference mean/SD.",
  "Coefficient table: results/tables/bulk_signature_coef.csv",
  "",
  "Key limitations (honest reporting):",
  "1. Only LUCAT1 and LILRA4 reach multivariable Cox FDR<0.05; the retained anchor DLAT is",
  "   protective in univariate Cox but its multivariable coefficient is NS (FDR~0.41).",
  "2. E-MTAB-1980 (independent ccRCC, n=101, events=23): C-index 0.745, KM p=0.00054, high=worse.",
  "3. GSE29609 (n=39, low weight, not a veto): direction inverted, high risk = better, HR~0.15, KM p=0.246.",
  "4. GSE167573 is TFE3-translocation RCC (non-ccRCC), exploratory/secondary only.",
  "5. No local GDSC expression/IC50 training matrix; predicted IC50 was NOT computed. Drug-target",
  "   columns are expression-proxy associations only.",
  "6. TIDE-like dysfunction/exclusion scores use public marker sets and are NOT the official TIDE web score.",
  "7. Braun CM-025: Benefit AUC=0.562 (p=0.078), ORR AUC=0.486 (p=0.860) -> no responder discrimination.",
  "   Nivolumab-arm PFS/OS HR~1.00/1.05, NS; a weak prognostic trend appears in everolimus/overall arms",
  "   (PFS everolimus HR=1.094 p=0.008; OS overall HR=1.055 p=0.015), not an ICB-response signal. Frame as",
  "   immune-state/outcome correlation, not response prediction.",
  "8. M1 (22 genes) and M3 (5 genes) are retained as sensitivity analysis in bulk_model_comparison.rds/csv."
)
writeLines(m2_notes, file.path(TDIR, "bulk_signature_formula_notes.txt"))
cat("[F] canonical signature coef/notes refreshed to M2\n")

# ---- Audit RDS ---------------------------------------------------------------
rds_files <- list.files(RDIR, pattern = "^bulk_.*\\.rds$", full.names = TRUE)
rds_audit <- do.call(rbind, lapply(rds_files, function(f) {
  o <- tryCatch(readRDS(f), error = function(e) e)
  ok <- !inherits(o, "error")
  data.frame(file = basename(f), open = ok,
    detail = if (ok) paste(names(o), collapse = ",") else conditionMessage(o),
    size_kb = round(file.info(f)$size / 1024, 1), stringsAsFactors = FALSE)
}))
write_csv(rds_audit, "bulk_final_audit_rds")

# ---- Audit tables ------------------------------------------------------------
tab_files <- list.files(TDIR, pattern = "^bulk_.*\\.csv$", full.names = TRUE)
tab_audit <- do.call(rbind, lapply(tab_files, function(f) {
  d <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) e)
  ok <- !inherits(d, "error")
  data.frame(file = basename(f), open = ok, rows = if (ok) nrow(d) else NA,
    cols = if (ok) ncol(d) else NA, size_kb = round(file.info(f)$size / 1024, 1),
    stringsAsFactors = FALSE)
}))
write_csv(tab_audit, "bulk_final_audit_tables")

# ---- Audit root figures ------------------------------------------------------
fig_files <- list.files(FDIR, pattern = ".*\\.(pdf|png)$", full.names = FALSE)
fig_audit <- data.frame(file = fig_files,
  size_kb = round(file.info(file.path(FDIR, fig_files))$size / 1024, 1),
  nonempty = file.info(file.path(FDIR, fig_files))$size > 1000, stringsAsFactors = FALSE)
write_csv(fig_audit, "bulk_final_audit_figures")

cat("[F] RDS:", nrow(rds_audit), " open:", sum(rds_audit$open), "\n")
cat("[F] Tables:", nrow(tab_audit), " open:", sum(tab_audit$open), "\n")
cat("[F] Root figures:", nrow(fig_audit), " nonempty:", sum(fig_audit$nonempty), "\n")

cmp <- read.csv(file.path(TDIR, "bulk_model_comparison.csv"), stringsAsFactors = FALSE)
m2row <- cmp[cmp$model == "M2", ]
cat("[F] M2 comparison check: TCGA KM=", signif(m2row$tcga_km_p, 3),
  " AUC1/3/5=", round(m2row$tcga_AUC1,3), round(m2row$tcga_AUC3,3), round(m2row$tcga_AUC5,3),
  " HR=", round(m2row$tcga_multi_HR,3),
  " EMTAB C=", round(m2row$emtab_cindex,3), " KM=", signif(m2row$emtab_km_p,3),
  " Braun Benefit=", round(m2row$braun_Benefit_AUC,3),
  " ORR=", round(m2row$braun_ORR_AUC,3), "\n")

si <- capture.output(sessionInfo())
mem <- mem_report()
writeLines(c(paste("M2 rebase audit:", format(Sys.time())),
  paste("gc used MB:", mem$gc_used_MB), paste("model: M2 12 genes, anchor DLAT"), "", si),
  file.path(LDIR, "bulk_sessionInfo.txt"))
cat("[F] sessionInfo ->", file.path(LDIR, "bulk_sessionInfo.txt"), "\n")
cat("=== STAGE F DONE ===\n")
