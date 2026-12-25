# =============================================================================
# bulk_model_compare.R
# Shared builder + evaluator for M1/M2/M3 robustness comparison. Transparent,
# fixed rules; no model-specific tuning.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
suppressPackageStartupMessages({
  library(survival); library(glmnet); library(timeROC); library(data.table)
})

UNI_FDR <- 0.05

# ---- Build a Cox-LASSO signature from a gene universe -----------------------
build_model <- function(universe, tag, pre, fdr_gate = UNI_FDR) {
  meta <- pre$meta; expr <- pre$log2expr
  tum <- rownames(meta)[meta$type == "tumor"]
  m <- meta[tum, ]; ok <- !is.na(m$OS.time) & !is.na(m$OS) & m$OS.time > 0
  tum <- tum[ok]; m <- m[ok, ]
  cand <- intersect(universe, rownames(expr))
  X <- expr[cand, tum, drop = FALSE]

  # univariate Cox OS
  uni <- lapply(rownames(X), function(g) {
    fit <- tryCatch(coxph(Surv(m$OS.time, m$OS) ~ X[g, ], ties = "efron"),
                    error = function(e) NULL)
    if (is.null(fit)) return(c(HR=NA, p=NA, coef=NA))
    s <- summary(fit)
    c(HR = unname(s$conf.int[1,1]), p = unname(s$coef[1,5]),
      coef = unname(s$coef[1]))
  })
  uni <- as.data.frame(do.call(rbind, uni)); uni$gene <- rownames(X)
  uni$fdr <- p.adjust(uni$p, method = "BH")
  keep <- uni$gene[!is.na(uni$p) & uni$fdr < fdr_gate]
  if (length(keep) < 2) keep <- uni$gene[!is.na(uni$p) & uni$p < COX_P_CUTOFF]

  Xz <- t(scale(t(X[keep, , drop = FALSE]))); Xz[is.na(Xz)] <- 0
  set.seed(SEED)
  cv <- cv.glmnet(t(Xz), Surv(m$OS.time, m$OS), family = "cox",
                  alpha = 1, nfolds = LASSO_FOLDS, seed = SEED, standardize = FALSE)
  lcoef <- as.matrix(coef(cv, s = "lambda.min"))
  lgenes <- rownames(lcoef)[lcoef[, 1] != 0]
  if (length(lgenes) < 1) lgenes <- rownames(lcoef)[as.matrix(coef(cv, s = "lambda.1se"))[,1] != 0]

  mg <- data.frame(t(Xz[lgenes, , drop = FALSE]), check.names = FALSE)
  mf <- as.formula(paste("Surv(OS.time, OS) ~", paste(lgenes, collapse = " + ")))
  multi <- coxph(mf, data = cbind(mg, OS.time = m$OS.time, OS = m$OS), ties = "efron")
  ms <- summary(multi)
  coef_df <- data.frame(gene = rownames(ms$coefficients),
    coef = unname(ms$coefficients[, "coef"]),
    HR = unname(ms$conf.int[, "exp(coef)"]),
    CI_low = unname(ms$conf.int[, "lower .95"]),
    CI_high = unname(ms$conf.int[, "upper .95"]),
    p_value = unname(ms$coefficients[, "Pr(>|z|)"]))
  coef_df$fdr <- p.adjust(coef_df$p_value, method = "BH")
  coef_df <- coef_df[order(coef_df$coef, decreasing = TRUE), ]

  ref_scale <- data.frame(gene = rownames(X),
    mean = rowMeans(expr[rownames(X), tum, drop = FALSE]),
    sd = apply(expr[rownames(X), tum, drop = FALSE], 1, sd),
    row.names = rownames(X))
  list(tag = tag, coef = coef_df, ref_scale = ref_scale, cv = cv,
       lasso_genes = lgenes, candidates = cand, univariate = uni,
       n_samples = nrow(m), n_events = sum(m$OS), seed = SEED)
}

# ---- Score a cohort with fixed coefs + TCGA reference scaling ---------------
score_expr <- function(expr_mat, coef_df, ref_scale) {
  g <- intersect(coef_df$gene, rownames(expr_mat))
  if (length(g) < 1) return(setNames(rep(NA, ncol(expr_mat)), colnames(expr_mat)))
  X <- expr_mat[g, , drop = FALSE]
  rs <- ref_scale[g, ]
  z <- sweep(X, 1, rs$mean, "-")
  sd_ok <- ifelse(is.na(rs$sd) | rs$sd == 0, 1, rs$sd)
  z <- sweep(z, 1, sd_ok, "/"); z[is.na(z)] <- 0
  as.numeric(t(coef_df$coef[match(g, coef_df$gene)]) %*% z)
}

# ---- Survival metrics for one cohort ---------------------------------------
eval_surv <- function(expr_mat, meta, time_col, event_col, coef_df, ref_scale,
                      tag, times = c(12, 36, 60), time_unit = "months") {
  risk <- score_expr(expr_mat, coef_df, ref_scale)
  d <- data.frame(sample = colnames(expr_mat), time = meta[[time_col]],
                  event = meta[[event_col]], risk = risk)
  d <- d[!is.na(d$time) & !is.na(d$event) & d$time > 0 & !is.na(d$risk), ]
  if (nrow(d) < 10) {
    return(data.frame(cohort = tag, n = nrow(d), events = sum(d$event),
      c_index = NA, AUC_1y = NA, AUC_3y = NA, AUC_5y = NA,
      km_p = NA, HR = NA, HR_p = NA, direction = NA, note = "n<10"))
  }
  cph <- coxph(Surv(time, event) ~ risk, data = d)
  cs <- summary(cph)
  HR <- unname(cs$conf.int[1,1]); HR_p <- unname(cs$coef[1,5])
  auc <- tryCatch({
    r <- timeROC(d$time, d$event, d$risk, cause = 1, times = times, iid = TRUE)
    as.numeric(r$AUC)
  }, error = function(e) rep(NA, 3))
  lr <- survdiff(Surv(time, event) ~ I(risk >= median(risk)), data = d)
  km_p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  data.frame(cohort = tag, n = nrow(d), events = sum(d$event),
    c_index = unname(cph$concordance["concordance"]),
    AUC_1y = auc[1], AUC_3y = auc[2], AUC_5y = auc[3],
    km_p = km_p, HR = HR, HR_p = HR_p,
    direction = ifelse(HR > 1, "high=worse", "high=better"), note = "")
}
