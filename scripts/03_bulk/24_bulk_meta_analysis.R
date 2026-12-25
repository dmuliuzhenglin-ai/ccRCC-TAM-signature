# =============================================================================
# 24_bulk_meta_analysis.R
# Multi-cohort random-effects meta-analysis of the 12-gene M2 signature OS
# high-vs-low risk group hazard ratios (ccRCC bulk external validation).
# Serial, 2 threads, memory guard. Reuses locked per-cohort risk/survival tables.
# Does NOT modify the main manuscript.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")

suppressPackageStartupMessages({
  library(survival)
  library(metafor)
  library(ggplot2)
  library(scales)
})

script_name <- "24_bulk_meta_analysis"
con <- start_log(script_name)

# ---- memory guard: free physical MB (Windows CIM), NA if unavailable ---------
free_mem_mb <- function() {
  ok <- tryCatch({
    ps <- system2("powershell",
                  c("-NoProfile", "-Command",
                    "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory"),
                  stdout = TRUE, stderr = TRUE)
    round(as.numeric(trimws(ps[1])) / 1024, 1)
  }, error = function(e) NA_real_)
  if (inherits(ok, "try-error")) NA_real_ else ok
}
guard_check <- function(tag) {
  fm <- free_mem_mb()
  mr <- mem_report()
  cat(sprintf("[guard] %s freeMB=%s R_MB=%s gc_MB=%s\n",
              tag, ifelse(is.na(fm), "NA", fm),
              ifelse(is.na(mr$R_MB), "NA", mr$R_MB), mr$gc_used_MB))
  if (!is.na(fm) && fm < 3000) {
    cat("[guard] free memory <3GB; checkpointing and backing off 20s\n")
    gc(full = TRUE)
    Sys.sleep(20)
  }
  invisible(TRUE)
}

# ---- cohort registry (locked per-cohort risk/survival tables) ----------------
read_cohort <- function(file, time_col, event_col, group_col = NA) {
  d <- read.csv(file.path(TDIR, file), stringsAsFactors = FALSE,
                check.names = FALSE)
  d <- d[!is.na(d[[time_col]]) & !is.na(d[[event_col]]), ]
  d$time  <- d[[time_col]]
  d$event <- as.integer(d[[event_col]])
  if (is.na(group_col)) {
    med <- median(d$risk_score)
    d$group <- ifelse(d$risk_score >= med, "high", "low")
  } else {
    d$group <- d[[group_col]]
  }
  d$high <- as.integer(d$group == "high")
  d
}

cohorts <- list(
  list(id = "TCGA-KIRC", file = "bulk_risk_score_tcga.csv",
       time = "OS.time", event = "OS", group = "risk_group",
       platform = "RNA-seq (Illumina HiSeq)", ccRCC = TRUE,
       note = "Discovery cohort, TCGA-KIRC"),
  list(id = "E-MTAB-1980", file = "bulk_emtab1980_risk_survival.csv",
       time = "os_time", event = "OS", group = "risk_group",
       platform = "Agilent microarray", ccRCC = TRUE,
       note = "Independent ccRCC validation cohort"),
  list(id = "GSE29609", file = "bulk_external_risk_gse29609.csv",
       time = "os_time", event = "OS", group = NA,
       platform = "Agilent GPL1708 4x44K", ccRCC = TRUE,
       note = "ccRCC; group direction reversed in this small cohort"),
  list(id = "GSE167573", file = "bulk_external_risk_gse167573.csv",
       time = "os_time", event = "OS", group = NA,
       platform = "RNA-seq HiSeq 4000 (GPL20795)", ccRCC = FALSE,
       note = "TFE3-translocation RCC; exploratory, NOT ccRCC")
)

guard_check("start")

# ---- per-cohort high-vs-low Cox model ---------------------------------------
fit_cohort <- function(ch) {
  d <- read_cohort(ch$file, ch$time, ch$event, ch$group)
  fit <- coxph(Surv(time, event) ~ high, data = d)
  co <- coef(fit); vc <- vcov(fit); se <- sqrt(diag(vc))
  z <- co / se; p <- 2 * pnorm(-abs(z))
  list(
    cohort = ch$id, platform = ch$platform, ccRCC = ch$ccRCC, note = ch$note,
    n = nrow(d), events = sum(d$event),
    n_high = sum(d$high == 1), n_low = sum(d$high == 0),
    logHR = co, se = se, HR = exp(co),
    HR_low = exp(co - 1.96 * se), HR_high = exp(co + 1.96 * se),
    p = p, data = d
  )
}

est_list <- lapply(cohorts, function(ch) {
  r <- fit_cohort(ch)
  cat(sprintf("%-14s n=%3d events=%3d high=%3d low=%3d HR=%.3f (%.3f-%.3f) p=%.4g\n",
              r$cohort, r$n, r$events, r$n_high, r$n_low,
              r$HR, r$HR_low, r$HR_high, r$p))
  guard_check(ch$id)
  save_rds(r, "bulk_meta_cohort_ckpt")
  r
})

est <- data.frame(
  cohort    = sapply(est_list, `[[`, "cohort"),
  platform  = sapply(est_list, `[[`, "platform"),
  ccRCC     = sapply(est_list, `[[`, "ccRCC"),
  n         = sapply(est_list, `[[`, "n"),
  events    = sapply(est_list, `[[`, "events"),
  n_high    = sapply(est_list, `[[`, "n_high"),
  n_low     = sapply(est_list, `[[`, "n_low"),
  logHR     = sapply(est_list, `[[`, "logHR"),
  se        = sapply(est_list, `[[`, "se"),
  HR        = sapply(est_list, `[[`, "HR"),
  HR_low    = sapply(est_list, `[[`, "HR_low"),
  HR_high   = sapply(est_list, `[[`, "HR_high"),
  p_cohort  = sapply(est_list, `[[`, "p"),
  note      = sapply(est_list, `[[`, "note"),
  stringsAsFactors = FALSE
)
write_csv(est, "bulk_meta_cohort_estimates")

# ---- random-effects meta-analysis (REML) -------------------------------------
run_meta <- function(dat, label) {
  res <- rma(yi = logHR, vi = se^2, data = dat, method = "REML",
             control = list(iter.max = 1000))
  b <- as.numeric(res$b); s <- as.numeric(res$se)
  list(
    label = label, k = res$k,
    beta = b, se = s, z = as.numeric(res$zval), p = as.numeric(res$pval),
    HR = exp(b), HR_low = exp(b - 1.96 * s), HR_high = exp(b + 1.96 * s),
    tau2 = as.numeric(res$tau2), I2 = as.numeric(res$I2),
    Q = as.numeric(res$QE), Qp = as.numeric(res$QEp),
    res = res
  )
}

overall <- run_meta(est, "Overall (all 4 cohorts)")
ccrcc   <- run_meta(est[est$ccRCC, ], "ccRCC only (drop GSE167573)")
noflip  <- run_meta(est[est$cohort != "GSE29609", ], "Drop GSE29609 (direction flip)")

summarise_meta <- function(m) {
  data.frame(
    model = m$label, k = m$k,
    pooled_HR = m$HR, HR_low = m$HR_low, HR_high = m$HR_high,
    p = m$p, tau2 = m$tau2, I2_percent = m$I2,
    Q = m$Q, Q_p = m$Qp, stringsAsFactors = FALSE
  )
}
meta_summary <- do.call(rbind, lapply(list(overall, ccrcc, noflip), summarise_meta))

# ---- publication bias: Egger (regression) + Begg (rank test) -----------------
egger <- regtest(overall$res, predictor = "sei", model = "rma")
begg  <- ranktest(overall$res)
meta_summary$egger_z  <- c(egger$zval, NA_real_, NA_real_)
meta_summary$egger_p  <- c(egger$pval, NA_real_, NA_real_)
meta_summary$begg_tau <- c(begg$tau, NA_real_, NA_real_)
meta_summary$begg_p   <- c(begg$pval, NA_real_, NA_real_)
write_csv(meta_summary, "bulk_meta_overall")

cat("\n=== pooled estimates ===\n")
print(meta_summary)
cat(sprintf("\nEgger z=%.3f p=%.4g | Begg tau=%.3f p=%.4g\n",
            egger$zval, egger$pval, begg$tau, begg$pval))

# ---- forest plot (custom ggplot, theme_ijms) ---------------------------------
forest_dat <- est
forest_dat$label <- sprintf("%s (n=%d, events=%d)",
                            forest_dat$cohort, forest_dat$n, forest_dat$events)
pool <- data.frame(
  cohort = "Pooled (REML)", label = sprintf("Pooled HR (k=%d)", overall$k),
  logHR = overall$beta, se = overall$se,
  HR = overall$HR, HR_low = overall$HR_low, HR_high = overall$HR_high,
  ccRCC = NA
)
fp <- rbind(forest_dat[, c("label", "HR", "HR_low", "HR_high")],
            data.frame(label = pool$label, HR = pool$HR,
                       HR_low = pool$HR_low, HR_high = pool$HR_high))
fp$ord <- rev(seq_len(nrow(fp)))
fp$is_pooled <- ifelse(seq_len(nrow(fp)) == nrow(fp), TRUE, FALSE)

p_forest <- ggplot(fp, aes(x = HR, y = ord)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3,
             colour = "grey50") +
  geom_errorbarh(aes(xmin = HR_low, xmax = HR_high), height = 0.15,
                 linewidth = 0.35, colour = OI_BLUE) +
  geom_point(aes(shape = is_pooled), size = 2.4, colour = OI_VERMILLION,
             fill = OI_VERMILLION) +
  geom_point(data = pool, aes(x = HR, y = 1),
             shape = 18, size = 3.4, colour = "black") +
  geom_linerange(data = pool, aes(xmin = HR_low, xmax = HR_high, y = 1),
                 linewidth = 0.5, colour = "black") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4),
                labels = c("0.25", "0.5", "1", "2", "4")) +
  scale_shape_manual(values = c(16, 18), guide = "none") +
  scale_y_continuous(breaks = fp$ord, labels = fp$label, expand = c(0.08, 0.08)) +
  labs(x = "Overall survival hazard ratio (high vs low risk, log scale)", y = "") +
  theme_ijms(base_size = 8) +
  theme(axis.text.y = element_text(hjust = 1))
save_fig(p_forest, "Fig_meta_forest", width_mm = 170, height_mm = 70)

# ---- funnel plot (precision vs logHR) ----------------------------------------
fun_dat <- est
fun_dat$prec <- 1 / fun_dat$se
pool_b <- overall$beta
se_line <- function(level) {
  s <- sqrt(1 / level)
  list(x = pool_b + c(-1, 1) * 1.96 * s, y = c(level, level))
}
seqs <- seq(0.2, 2.0, length.out = 100)
funnel_lines <- do.call(rbind, lapply(seqs, function(s) {
  data.frame(se = s, x_low = pool_b - 1.96 * s, x_high = pool_b + 1.96 * s)
}))
p_funnel <- ggplot(fun_dat, aes(x = logHR, y = prec)) +
  geom_line(data = funnel_lines, aes(x = x_low, y = 1 / se),
            linewidth = 0.25, colour = "grey60") +
  geom_line(data = funnel_lines, aes(x = x_high, y = 1 / se),
            linewidth = 0.25, colour = "grey60") +
  geom_vline(xintercept = pool_b, linetype = "dashed", linewidth = 0.3,
             colour = "grey50") +
  geom_point(size = 2.2, colour = OI_VERMILLION) +
  ggrepel::geom_text_repel(aes(label = cohort), size = 2.6,
                           max.overlaps = 20, seed = SEED) +
  labs(x = "Effect size (log hazard ratio)", y = "Precision (1 / SE)") +
  theme_ijms(base_size = 8)
save_fig(p_funnel, "Fig_meta_funnel", width_mm = 120, height_mm = 90)

# ---- checkpoint RDS ----------------------------------------------------------
save_rds(list(estimates = est, overall = overall, ccrcc = ccrcc,
              noflip = noflip, egger = egger, begg = begg,
              meta_summary = meta_summary),
         "bulk_meta_analysis")

guard_check("end")
end_log(con, script_name)
