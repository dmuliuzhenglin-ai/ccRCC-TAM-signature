# =============================================================================
# Lightweight recompute for GSE167573 (TFE3-translocation RCC, exploratory).
# Reconciles the outcome-available denominator against the raw risk table and
# re-runs KM log-rank, C-index and time-dependent ROC on the survival-available
# subset. Threads = 2; no heavy libraries beyond survival/timeROC.
# =============================================================================
suppressPackageStartupMessages({ library(survival); library(timeROC); library(data.table) })

risk <- fread("D:/KIRC_IJMS/results/tables/bulk_external_risk_gse167573.csv")
meta <- fread("D:/KIRC_IJMS/results/tables/bulk_gse167573_meta.csv")
m <- merge(risk, meta[, .(sample, tissue, os_time_meta = os_time, os_status_meta = os_status)],
           by = "sample", all.x = TRUE)

# Exclude normal cores
m[, is_normal := grepl("normal", tissue, ignore.case = TRUE)]
tum <- m[is_normal == FALSE]

# Outcome available: OS status non-missing
tum[, os_avail := !(is.na(os_status_meta) | os_status_meta == "")]
n_tumor <- nrow(tum)
n_normal <- nrow(m[is_normal == TRUE])
n_os <- tum[os_avail == TRUE, .N]
n_events <- tum[os_avail == TRUE, sum(as.integer(os_status_meta))]
n_alive <- n_os - n_events

# Surv fit: also require follow-up time present and > 0
tum[, time_ok := !(is.na(os_time) | os_time == "") & as.numeric(os_time) > 0]
fit <- tum[os_avail == TRUE & time_ok == TRUE]
n_fit <- nrow(fit)
n_fit_events <- sum(as.integer(fit$os_status_meta))

# Median-split on the survival-available subset (replicate pipeline)
med <- median(fit$risk_score)
fit[, grp := ifelse(risk_score >= med, "high", "low")]

lr <- survdiff(Surv(as.numeric(os_time), as.integer(os_status_meta)) ~ grp, data = fit)
lr_p <- pchisq(lr$chisq, 1, lower.tail = FALSE)

cx <- coxph(Surv(as.numeric(os_time), as.integer(os_status_meta)) ~ risk_score, data = fit)
cindex <- unname(cx$concordance["concordance"])

roc <- tryCatch(
  timeROC(as.numeric(fit$os_time), as.integer(fit$os_status_meta), fit$risk_score,
          cause = 1, times = c(12, 36, 60), iid = TRUE),
  error = function(e) NULL)
auc <- if (!is.null(roc)) as.numeric(roc$AUC) else rep(NA_real_, 3)

cat("==== GSE167573 recompute ====\n")
cat("tumor rows:", n_tumor, "| normal cores excluded:", n_normal, "\n")
cat("outcome available (OS non-missing):", n_os, "| alive:", n_alive, "| events:", n_events, "\n")
cat("Surv fit n:", n_fit, "| events in fit:", n_fit_events, "\n")
cat("median risk split: high =", sum(fit$grp == "high"), "| low =", sum(fit$grp == "low"), "\n")
cat("KM log-rank p:", signif(lr_p, 4), "\n")
cat("C-index:", round(cindex, 3), "\n")
cat("AUC 1/3/5y:", round(auc, 3), "\n")
