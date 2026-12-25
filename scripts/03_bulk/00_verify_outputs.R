source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
rds <- c("bulk_signature", "bulk_risk_stratification", "bulk_external_validation",
         "bulk_immune_drug_braun", "bulk_hub_validation", "bulk_tcga_preprocess",
         "bulk_tcga_immune", "bulk_wgcna", "bulk_braun", "bulk_external_validation")
for (r in unique(rds)) {
  f <- file.path(RDIR, paste0(r, ".rds"))
  o <- tryCatch(readRDS(f), error = function(e) e)
  if (inherits(o, "error")) { cat(r, "CORRUPT", conditionMessage(o), "\n"); next }
  cat(r, "OK;", paste(names(o), collapse = ","), "\n")
}
rs <- readRDS(file.path(RDIR, "bulk_risk_stratification.rds"))
cat("\nstrat components: score", nrow(rs$score), "km", nrow(rs$km), "roc", nrow(rs$roc),
    "nomogram", !is.null(rs$nomogram), "calibration", !is.null(rs$calibration),
    "dca", !is.null(rs$dca), "\n")
if (!is.null(rs$dca)) { cat("dca dca rows:", nrow(rs$dca$dca), "\n"); print(head(rs$dca$dca, 3)) }
