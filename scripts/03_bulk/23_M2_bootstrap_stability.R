# =============================================================================
# 23_M2_bootstrap_stability.R
# M2 (12-gene) bootstrap stability + Harrell optimism correction.
# Reuses the EXACT TCGA modeling input / 119-gene universe / alpha=1 / lambda.min
# pipeline from build_model() (bulk_model_compare.R). Serial, threads=2,
# checkpointed every batch, memory guard every 25 resamples.
# Does NOT modify the main manuscript; outputs are standalone analysis tables/figs.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_model_compare.R")
suppressPackageStartupMessages({
  library(survival); library(glmnet); library(data.table)
  library(ggplot2)
})

# ---- hard thread limits (defensive; env vars also set at launch) -----------
try(data.table::setDTthreads(2), silent = TRUE)
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  try(RhpcBLASctl::blas_set_num_threads(2), silent = TRUE)
  try(RhpcBLASctl::omp_set_num_threads(2), silent = TRUE)
}

B_TARGET   <- 500          # extendable to 1000 after SCENIC clears, via checkpoint resume
BATCH      <- 25           # checkpoint + memory guard every 25 resamples
MEM_MIN_GB <- 3.0          # free physical memory floor; back off below this
BACKOFF_S  <- 30
SEED_BOOT  <- SEED         # 20261224; per-rep seed = SEED_BOOT + b

TARGET_GENES <- c("LUCAT1","MT1G","XCL1","AURKB","HJURP","TROAP","TPSB2",
                  "DLAT","DPEP1","SLC6A3","ALDOB","LILRA4")

# ---- paths / checkpoint objects --------------------------------------------
CKPT_RDS <- file.path(RDIR, "bulk_M2_bootstrap_ckpt.rds")
LONG_CSV <- file.path(TDIR, "bulk_M2_bootstrap_gene_coef.csv")
REP_CSV  <- file.path(TDIR, "bulk_M2_bootstrap_optimism.csv")

free_physical_gb <- function() {
  out <- tryCatch(
    system2("powershell", c("-NoProfile", "-Command",
      "[math]::Round((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1MB,3)"),
      stdout = TRUE, stderr = TRUE),
    error = function(e) NA_character_)
  v <- suppressWarnings(as.numeric(trimws(out[1])))
  if (is.na(v)) {
    g <- gc(full = TRUE); v <- NA_real_
  }
  v
}

# ---- load exact M2 modeling input ------------------------------------------
con <- start_log("23_M2_bootstrap_stability")
pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
expr <- pre$log2expr; meta <- pre$meta
tum <- rownames(meta)[meta$type == "tumor"]
mm <- meta[tum, ]; ok <- !is.na(mm$OS.time) & !is.na(mm$OS) & mm$OS.time > 0
tum <- tum[ok]; mm <- mm[ok, ]
n <- nrow(mm)
cat("[setup] TCGA tumor OS-complete n=", n, " events=", sum(mm$OS), "\n")

m2 <- readRDS(file.path(RDIR, "bulk_signature_M2.rds"))
cand <- m2$candidates
stopifnot(all(TARGET_GENES %in% cand))
ref_scale <- m2$ref_scale

X <- expr[cand, tum, drop = FALSE]
# z-score per gene over the full original cohort (mirrors build_model Xz)
Xz <- t(scale(t(X))); Xz[is.na(Xz)] <- 0
Xz <- Xz[cand, , drop = FALSE]
time_o <- mm$OS.time; event_o <- mm$OS

# ---- original full-sample M2 metrics (fixed 12-gene model) -----------------
risk_o <- score_expr(X, m2$coef, ref_scale)
fit_o <- coxph(Surv(time_o, event_o) ~ risk_o)
orig_c <- unname(fit_o$concordance["concordance"])
orig_slope <- unname(summary(fit_o)$coefficients[1, "coef"])
cat("[original] C-index=", round(orig_c, 4), " calibration slope=", round(orig_slope, 4), "\n")

# ---- resume from checkpoint --------------------------------------------------
if (file.exists(CKPT_RDS)) {
  ck <- readRDS(CKPT_RDS)
  gene_long <- ck$gene_long
  rep_metrics <- ck$rep_metrics
  done <- nrow(rep_metrics)
  cat("[resume] checkpoint found, done=", done, "/", B_TARGET, "\n")
} else {
  gene_long <- data.frame(rep = integer(), gene = character(),
                          selected = logical(), coef = numeric(), stringsAsFactors = FALSE)
  rep_metrics <- data.frame(rep = integer(), n = integer(), events = integer(),
    n_lasso = integer(), apparent_c = numeric(), test_c = numeric(),
    apparent_slope = numeric(), test_slope = numeric(), free_gb = numeric(),
    stringsAsFactors = FALSE)
  done <- 0
}

# ---- one bootstrap replicate ------------------------------------------------
run_one <- function(b) {
  set.seed(SEED_BOOT + b)
  idx <- sample(n, n, replace = TRUE)
  Xb <- Xz[, idx, drop = FALSE]
  tb <- time_o[idx]; eb <- event_o[idx]

  # univariate Cox over the 119 candidates on the bootstrap sample (mirror gate)
  uni_p <- apply(Xb, 1, function(x) {
    f <- tryCatch(coxph(Surv(tb, eb) ~ x, ties = "efron"), error = function(e) NULL)
    if (is.null(f)) return(NA_real_)
    unname(summary(f)$coefficients[1, 5])
  })
  fdr <- p.adjust(uni_p, method = "BH")
  keep <- names(which(!is.na(fdr) & fdr < 0.05))
  if (length(keep) < 2) keep <- names(which(!is.na(uni_p) & uni_p < COX_P_CUTOFF))
  if (length(keep) < 1) keep <- cand

  # LASSO Cox, alpha=1, lambda.min, 5-fold
  cv <- tryCatch(
    cv.glmnet(t(Xb[keep, , drop = FALSE]), Surv(tb, eb), family = "cox",
              alpha = 1, nfolds = LASSO_FOLDS, seed = SEED_BOOT, standardize = FALSE),
    error = function(e) NULL)
  lgenes <- character(0)
  if (!is.null(cv)) {
    lc <- as.matrix(coef(cv, s = "lambda.min"))
    lgenes <- rownames(lc)[lc[, 1] != 0]
    if (length(lgenes) < 1) {
      lc1 <- as.matrix(coef(cv, s = "lambda.1se"))
      lgenes <- rownames(lc1)[lc1[, 1] != 0]
    }
  }

  # multivariable Cox on bootstrap
  boot_coef <- setNames(rep(NA_real_, length(lgenes)), lgenes)
  app_c <- NA_real_; test_c <- NA_real_; app_slope <- NA_real_; test_slope <- NA_real_
  if (length(lgenes) >= 1) {
    mb <- data.frame(t(Xb[lgenes, , drop = FALSE]))
    names(mb) <- lgenes
    fit_b <- tryCatch(
      coxph(as.formula(paste("Surv(tb, eb) ~", paste(lgenes, collapse = " + "))),
            data = mb, ties = "efron"),
      error = function(e) NULL)
    if (!is.null(fit_b)) {
      bs <- summary(fit_b)$coefficients
      boot_coef[lgenes] <- unname(bs[, "coef"])
      lp_b <- predict(fit_b, type = "lp")
      # apparent: bootstrap sample
      fa <- tryCatch(coxph(Surv(tb, eb) ~ lp_b), error = function(e) NULL)
      if (!is.null(fa)) {
        app_c <- unname(fa$concordance["concordance"])
        app_slope <- unname(summary(fa)$coefficients[1, "coef"])
      }
      # test: original full sample, scored with bootstrap coefs
      lp_o <- as.numeric(boot_coef[lgenes] %*% Xz[lgenes, , drop = FALSE])
      ft <- tryCatch(coxph(Surv(time_o, event_o) ~ lp_o), error = function(e) NULL)
      if (!is.null(ft)) {
        test_c <- unname(ft$concordance["concordance"])
        test_slope <- unname(summary(ft)$coefficients[1, "coef"])
      }
    }
  }

  rows <- lapply(TARGET_GENES, function(g) {
    data.frame(rep = b, gene = g,
      selected = g %in% lgenes,
      coef = if (g %in% names(boot_coef)) boot_coef[g] else 0,
      stringsAsFactors = FALSE)
  })
  g_rows <- do.call(rbind, rows)
  r_row <- data.frame(rep = b, n = n, events = sum(eb), n_lasso = length(lgenes),
    apparent_c = app_c, test_c = test_c, apparent_slope = app_slope,
    test_slope = test_slope, free_gb = NA_real_,
    stringsAsFactors = FALSE)
  list(g = g_rows, r = r_row)
}

# ---- main loop with checkpoint + guard --------------------------------------
for (b in (done + 1):B_TARGET) {
  res <- tryCatch(run_one(b), error = function(e) {
    cat("[rep", b, "] ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(res)) {
    gene_long <- rbind(gene_long, res$g)
    rep_metrics <- rbind(rep_metrics, res$r)
  } else {
    rep_metrics <- rbind(rep_metrics,
      data.frame(rep = b, n = n, events = sum(event_o), n_lasso = NA,
        apparent_c = NA, test_c = NA, apparent_slope = NA, test_slope = NA,
        free_gb = NA_real_, stringsAsFactors = FALSE))
  }

  if (b %% BATCH == 0 || b == B_TARGET) {
    saveRDS(list(gene_long = gene_long, rep_metrics = rep_metrics), CKPT_RDS)
    write.csv(gene_long, LONG_CSV, row.names = FALSE, fileEncoding = "UTF-8")
    write.csv(rep_metrics, REP_CSV, row.names = FALSE, fileEncoding = "UTF-8")
    gc(full = TRUE)
    fg <- free_physical_gb()
    rep_metrics$free_gb[nrow(rep_metrics)] <- fg
    cat("[batch", b, "/", B_TARGET, "] checkpoint written; free=",
        round(fg, 2), " GB; gc_used_MB=", mem_report()$gc_used_MB, "\n")
    # memory guard: flush already done; back off if free memory below floor
    if (!is.na(fg) && fg < MEM_MIN_GB) {
      cat("[guard] free physical", round(fg, 2), "GB <", MEM_MIN_GB,
          "GB; backing off", BACKOFF_S, "s\n")
      Sys.sleep(BACKOFF_S)
      while (!is.na(free_physical_gb()) && free_physical_gb() < MEM_MIN_GB) {
        gc(full = TRUE); Sys.sleep(BACKOFF_S)
      }
      cat("[guard] recovered, continuing\n")
    }
  }
}

# ---- gene-level summary ------------------------------------------------------
gl <- as.data.table(gene_long)
full_sign <- setNames(sign(m2$coef$coef), m2$coef$gene)
gsum <- gl[, .(
  n_selected = sum(selected, na.rm = TRUE),
  freq = mean(selected, na.rm = TRUE),
  coef_mean = mean(coef, na.rm = TRUE),
  coef_sd = sd(coef, na.rm = TRUE),
  coef_median = median(coef, na.rm = TRUE),
  coef_q25 = quantile(coef, 0.25, na.rm = TRUE),
  coef_q75 = quantile(coef, 0.75, na.rm = TRUE),
  coef_q2.5 = quantile(coef, 0.025, na.rm = TRUE),
  coef_q97.5 = quantile(coef, 0.975, na.rm = TRUE),
  prop_nonzero = mean(abs(coef) > 1e-8, na.rm = TRUE)
), by = gene]
# Wilson 95% CI for selection frequency
wilson <- function(k, n, z = 1.96) {
  p <- k / n; den <- 1 + z^2 / n
  cen <- (p + z^2 / (2 * n)) / den
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(cen - hw, cen + hw)
}
ci <- t(sapply(seq_len(nrow(gsum)), function(i)
  wilson(gsum$n_selected[i], nrow(rep_metrics))))
gsum$freq_CI_low <- pmax(0, ci[, 1]); gsum$freq_CI_high <- pmin(1, ci[, 2])
gsum$full_sign <- full_sign[gsum$gene]
gsum$sign_consistency <- sapply(seq_len(nrow(gsum)), function(i) {
  x <- gl[gene == gsum$gene[i] & abs(coef) > 1e-8, coef]
  if (length(x) < 1) return(NA_real_)
  mean(sign(x) == gsum$full_sign[i])
})
gsum <- gsum[order(-freq)]
write.csv(gsum, file.path(TDIR, "bulk_M2_bootstrap_gene_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# ---- optimism correction summary --------------------------------------------
rmt <- as.data.table(rep_metrics)
opt <- function(metric) {
  app <- rmt[[paste0("apparent_", metric)]]
  tst <- rmt[[paste0("test_", metric)]]
  ok <- !is.na(app) & !is.na(tst)
  optimism <- mean(app[ok] - tst[ok])
  original <- if (metric == "c") orig_c else orig_slope
  data.frame(metric = metric, n_boot = sum(ok),
    apparent_mean = mean(app[ok]), test_mean = mean(tst[ok]),
    optimism = optimism, original = original, corrected = original - optimism,
    stringsAsFactors = FALSE)
}
opt_sum <- rbind(opt("c"), opt("slope"))
write.csv(opt_sum, file.path(TDIR, "bulk_M2_bootstrap_optimism_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("\n[optimism summary]\n"); print(opt_sum)
cat("\n[gene summary]\n"); print(gsum)

saveRDS(list(gene_long = gene_long, rep_metrics = rep_metrics, gene_summary = gsum,
             optimism = opt_sum, original = list(c = orig_c, slope = orig_slope),
             target = TARGET_GENES, B_target = B_TARGET, seed = SEED_BOOT),
        file.path(RDIR, "bulk_M2_bootstrap_stability.rds"))

clean <- c("pre", "expr", "meta", "X", "Xz", "mm", "m2")
rm(list = intersect(clean, ls())); gc(full = TRUE)
cat("\nDONE 23.\n")
end_log(con, "23_M2_bootstrap_stability")
