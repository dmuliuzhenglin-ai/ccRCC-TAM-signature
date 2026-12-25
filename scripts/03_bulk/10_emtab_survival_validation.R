# =============================================================================
# 10_emtab_survival_validation.R
# E-MTAB-1980 (Sato et al., Nat Genet 2013; PMID 23797736) is the same 101-case
# ccRCC cohort archived as cBioPortal study ccrcc_utokyo_2013. The ArrayExpress
# MAGE-TAB files carry no survival fields, but patient-level follow-up and vital
# status are available through the cBioPortal clinical API (already downloaded).
# This script joins those clinical fields to the local expression matrix and
# applies the TCGA-fixed signature with per-cohort gene z-scoring.
# =============================================================================
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("10_emtab_survival_validation")
suppressPackageStartupMessages({
  library(survival); library(timeROC); library(jsonlite); library(data.table)
  library(ggplot2)
})

sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
coef_df <- sig$coef
sig_genes <- coef_df$gene

# ---- Parse cBioPortal patient-level clinical data ----------------------------
pat <- fromJSON(file.path(LDIR, "cbp_utokyo_patient.json"))
cat("[1] patient clinical rows:", nrow(pat), "\n")
cat("VITAL_STATUS values:\n"); print(table(pat$value[pat$clinicalAttributeId == "VITAL_STATUS"]))

wide <- dcast(as.data.table(pat), patientId ~ clinicalAttributeId, value.var = "value")
# cBioPortal patientId ccRCC_1 -> E-MTAB sample ccRCC-1
wide[, sample := gsub("_", "-", patientId)]
wide[, os_time := suppressWarnings(as.numeric(FOLLOW_UP_TIME_MONTHS))]
wide[, OS := ifelse(toupper(VITAL_STATUS) == "DECEASED", 1L, 0L)]
wide[, age := suppressWarnings(as.numeric(AGE))]
wide[, male := ifelse(toupper(SEX) == "MALE", 1L, 0L)]
clin <- wide[, .(sample, os_time, OS, age, male, vital = VITAL_STATUS)]

# ---- Load expression and join ------------------------------------------------
em <- readRDS(file.path(RDIR, "bulk_emtab1980.rds"))
expr <- em$expr
matched <- intersect(colnames(expr), clin$sample)
cat("[2] expression samples:", ncol(expr),
    " with clinical/survival:", length(matched), "\n")
clin <- clin[match(matched, sample)]
expr <- expr[, matched, drop = FALSE]

# ---- Apply the fixed signature (TCGA reference mean/sd, same as 07) ----------
ref_scale <- sig$ref_scale
g <- intersect(sig_genes, rownames(expr))
cat("[3] signature genes matched:", length(g), "/", length(sig_genes), "\n")
X <- expr[g, , drop = FALSE]
rs <- ref_scale[g, ]
Xz <- sweep(X, 1, rs$mean, "-")
sd_ok <- ifelse(is.na(rs$sd) | rs$sd == 0, 1, rs$sd)
Xz <- sweep(Xz, 1, sd_ok, "/"); Xz[is.na(Xz)] <- 0
risk <- as.numeric(t(coef_df$coef[match(g, coef_df$gene)]) %*% Xz)
sc <- data.frame(sample = matched, risk_score = risk,
                 os_time = clin$os_time, OS = clin$OS,
                 age = clin$age, male = clin$male)
write_csv(sc, "bulk_emtab1980_risk_survival")

# ---- KM / log-rank ------------------------------------------------------------
ok <- !is.na(sc$os_time) & !is.na(sc$OS) & sc$os_time > 0
sc <- sc[ok, ]
sc$risk_group <- ifelse(sc$risk_score >= median(sc$risk_score), "high", "low")
cat("[4] survival cohort:", nrow(sc), "samples, events:", sum(sc$OS), "\n")
lr <- survdiff(Surv(os_time, OS) ~ risk_group, data = sc)
lr_p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
fit <- survfit(Surv(os_time, OS) ~ risk_group, data = sc)
cindex <- unname(coxph(Surv(os_time, OS) ~ risk_score, data = sc)$concordance["concordance"])

# ---- timeROC 1/3/5 years (months) --------------------------------------------
roc <- timeROC(sc$os_time, sc$OS, sc$risk_score, cause = 1,
               times = c(12, 36, 60), iid = TRUE)
roc_ci <- confint(roc)$CI_AUC / 100
res <- data.frame(
  cohort = "E-MTAB-1980", n = nrow(sc), events = sum(sc$OS),
  n_high = sum(sc$risk_group == "high"), n_low = sum(sc$risk_group == "low"),
  logrank_chisq = unname(lr$chisq), logrank_p = lr_p,
  C_index = cindex,
  AUC_1y = roc$AUC[1], AUC_3y = roc$AUC[2], AUC_5y = roc$AUC[3],
  AUC1y_CI_low = roc_ci[1, 1], AUC1y_CI_high = roc_ci[1, 2],
  AUC3y_CI_low = roc_ci[2, 1], AUC3y_CI_high = roc_ci[2, 2],
  AUC5y_CI_low = roc_ci[3, 1], AUC5y_CI_high = roc_ci[3, 2])
write_csv(res, "bulk_emtab1980_survival_summary")
print(res)

save_rds(list(score = sc, summary = res, seed = SEED),
         "bulk_emtab1980_survival")

# ---- Figure: KM ---------------------------------------------------------------
dir.create(FDIR, showWarnings = FALSE, recursive = TRUE)
p_km <- ggplot(data.frame(time = fit$time, surv = fit$surv,
                          grp = rep(names(fit$strata), fit$strata)),
               aes(time, surv, color = grp)) +
  geom_step(linewidth = 1) + theme_ijms() +
  labs(x = "Time (months)", y = "OS probability",
       title = sprintf("E-MTAB-1980 (n=%d), log-rank p=%.4f", nrow(sc), lr_p))
ggsave(file.path(FDIR, "Fig5_EMTAB1980_KM_OS.png"), p_km,
       width = 5, height = 4, dpi = 300)

cat("\nDONE 10.\n")
end_log(con, "10_emtab_survival_validation")
