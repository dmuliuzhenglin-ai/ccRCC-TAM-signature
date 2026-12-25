# =============================================================================
# 07_external_validation.R
# Apply the TCGA-fixed signature formula to external cohorts. Normalization uses
# the TCGA tumor reference mean/sd (ref_scale) so coefficients are applied
# unchanged; genes absent in a cohort contribute z=0 and the match count is
# recorded per cohort.
#   GSE29609   : ccRCC, survival (months) -> KM / timeROC.
#   GSE167573  : TFE3-translocation RCC, EXPLORATORY ONLY (not ccRCC).
#   E-MTAB-1980: survival joined separately in 10_emtab_survival_validation.R;
#                here only the expression-based score distribution is saved.
# Outputs: bulk_external_risk_*.csv, bulk_external_validation_summary.csv,
#          bulk_external_validation.rds.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("07_external_validation")
suppressPackageStartupMessages({ library(survival); library(timeROC); library(data.table) })

sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
coef_df <- sig$coef
sig_genes <- coef_df$gene
ref_scale <- sig$ref_scale

# Fixed formula: risk = sum(coef_i * z_i), z_i = (expr_i - mean_TCGA_i)/sd_TCGA_i.
apply_sig <- function(expr_mat) {
  g <- intersect(sig_genes, rownames(expr_mat))
  if (length(g) < 1) return(list(score = NULL, genes = g, n_total = length(sig_genes)))
  X <- expr_mat[g, , drop = FALSE]
  rs <- ref_scale[g, ]
  z <- sweep(X, 1, rs$mean, "-")
  sd_ok <- ifelse(is.na(rs$sd) | rs$sd == 0, 1, rs$sd)
  z <- sweep(z, 1, sd_ok, "/")
  z[is.na(z)] <- 0
  risk <- as.numeric(t(coef_df$coef[match(g, coef_df$gene)]) %*% z)
  list(score = setNames(risk, colnames(X)), genes = g,
       n_total = length(sig_genes), n_matched = length(g))
}

run_surv <- function(score, time, event, cohort, time_unit = "months", note = "") {
  ok <- !is.na(time) & !is.na(event) & time > 0
  score <- score[ok]; time <- time[ok]; event <- event[ok]
  if (length(score) < 10) {
    cat("  ", cohort, ": too few survival samples (n=", length(score), ")\n")
    return(data.frame(cohort = cohort, n = length(score), events = sum(event),
                      n_high = NA, n_low = NA, logrank_p = NA,
                      AUC_1y = NA, AUC_3y = NA, AUC_5y = NA,
                      time_unit = time_unit, note = note))
  }
  grp <- ifelse(score >= median(score), "high", "low")
  lr <- survdiff(Surv(time, event) ~ grp)
  p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  auc <- tryCatch({
    r <- timeROC(time, event, score, cause = 1,
                 times = c(12, 36, 60), iid = TRUE)
    as.numeric(r$AUC)
  }, error = function(e) rep(NA, 3))
  data.frame(cohort = cohort, n = length(score), events = sum(event),
             n_high = sum(grp == "high"), n_low = sum(grp == "low"),
             logrank_p = p, AUC_1y = auc[1], AUC_3y = auc[2], AUC_5y = auc[3],
             time_unit = time_unit, note = note)
}

# ---- GSE29609 (ccRCC) --------------------------------------------------------
g2 <- readRDS(file.path(RDIR, "bulk_gse29609.rds"))
a2 <- apply_sig(g2$expr)
g2_meta <- g2$meta
g2_score <- data.frame(sample = names(a2$score), risk_score = a2$score,
  os_time = g2_meta[names(a2$score), "os_time"],
  OS = g2_meta[names(a2$score), "death"])
write_csv(g2_score, "bulk_external_risk_gse29609")
cat("[1] GSE29609 signature genes matched:", a2$n_matched, "/", a2$n_total, "\n")
g2_res <- run_surv(a2$score, g2_meta[names(a2$score), "os_time"],
                   g2_meta[names(a2$score), "death"], "GSE29609", "months")

# ---- GSE167573 (exploratory, TFE3-translocation RCC) -------------------------
g3 <- readRDS(file.path(RDIR, "bulk_gse167573.rds"))
a3 <- apply_sig(g3$expr)
g3_meta <- g3$meta
g3_score <- data.frame(sample = names(a3$score), risk_score = a3$score,
  os_time = g3_meta[names(a3$score), "os_time"],
  OS = g3_meta[names(a3$score), "os_status"])
write_csv(g3_score, "bulk_external_risk_gse167573")
cat("[2] GSE167573 (exploratory) matched:", a3$n_matched, "/", a3$n_total, "\n")
g3_res <- run_surv(a3$score, g3_meta[names(a3$score), "os_time"],
  g3_meta[names(a3$score), "os_status"], "GSE167573", "months",
  "TFE3-translocation RCC; exploratory only, NOT ccRCC")

# ---- E-MTAB-1980 (expression-only here; survival via script 10) --------------
em <- readRDS(file.path(RDIR, "bulk_emtab1980.rds"))
ae <- apply_sig(em$expr)
em_score <- data.frame(sample = names(ae$score), risk_score = ae$score)
write_csv(em_score, "bulk_external_risk_emtab1980")
cat("[3] E-MTAB-1980 matched:", ae$n_matched, "/", ae$n_total, " (no survival here)\n")

ext_res <- do.call(rbind, list(g2_res, g3_res))
write_csv(ext_res, "bulk_external_validation_summary")
print(ext_res)

save_rds(list(gse29609 = g2_score, gse167573 = g3_score, emtab1980 = em_score,
              summary = ext_res, seed = SEED), "bulk_external_validation")

cat("\nDONE 07.\n")
end_log(con, "07_external_validation")
