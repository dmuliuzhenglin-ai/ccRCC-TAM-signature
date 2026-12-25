# =============================================================================
# 22e_figures.R  (Stage E, standalone; consumes A-D saved objects)
# Render M2 submission figures Fig4-Fig8, PDF cairo + 300 dpi PNG.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(survival); library(rms)
})
set.seed(SEED)

m2 <- readRDS(file.path(RDIR, "bulk_signature_M2.rds"))
strat <- readRDS(file.path(RDIR, "bulk_risk_stratification.rds"))
em_surv <- readRDS(file.path(RDIR, "bulk_emtab1980_survival.rds"))
bd <- readRDS(file.path(RDIR, "bulk_immune_drug_braun.rds"))
hub <- as.data.table(read.csv(file.path(TDIR, "bulk_hub_validation.csv"), stringsAsFactors = FALSE))
clean_strata <- function(x) sub("^[^=]*=", "", x)

base_fig <- function(name, draw, w_in = 7, h_in = 6) {
  cairo_pdf(file.path(FDIR, paste0(name, ".pdf")), width = w_in, height = h_in, family = "Arial")
  draw(); dev.off()
  ragg::agg_png(file.path(FDIR, paste0(name, ".png")),
    width = w_in*300, height = h_in*300, res = 300)
  draw(); dev.off()
}
save_lab <- function(name, p, w = 85, h = 70) {
  cat("  render", name, "\n")
  save_fig(p, name, width_mm = w, height_mm = h)
}

# ---- Fig4a LASSO path --------------------------------------------------------
beta <- m2$cv$glmnet.fit$beta; lam <- m2$cv$glmnet.fit$lambda
bt <- as.data.frame(as.matrix(beta)); colnames(bt) <- paste0("L", seq_along(lam)); bt$gene <- rownames(beta)
path_dt <- melt(as.data.table(bt), id.vars = "gene", variable.name = "l", value.name = "coef")
path_dt[, lambda := rep(lam, each = nrow(bt))]
path_dt[, selected := gene %in% m2$coef$gene]
p_path <- ggplot(path_dt, aes(log(lambda), coef, group = gene, colour = selected)) +
  geom_line(linewidth = 0.3) +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = OI_VERMILLION)) +
  labs(x = "log(lambda)", y = "Coefficient", colour = "Selected", title = "M2 LASSO coefficient path") +
  theme_ijms()
save_lab("Fig4a_LASSO_path", p_path, 85, 70)

# ---- Fig4b CV ----------------------------------------------------------------
cv_dt <- data.table(lambda = m2$cv$lambda, cvm = m2$cv$cvm, cvlo = m2$cv$cvlo, cvup = m2$cv$cvup)
p_cv <- ggplot(cv_dt, aes(log(lambda), cvm)) +
  geom_point(size = 1) + geom_errorbar(aes(ymin = cvlo, ymax = cvup), width = 0.1) +
  geom_vline(xintercept = log(m2$cv$lambda.min), linetype = 2, colour = OI_BLUE) +
  geom_vline(xintercept = log(m2$cv$lambda.1se), linetype = 2, colour = "grey50") +
  labs(x = "log(lambda)", y = "Partial likelihood deviance", title = "M2 LASSO 5-fold CV") +
  theme_ijms()
save_lab("Fig4b_LASSO_cv", p_cv, 85, 70)

# ---- Fig4c Cox forest ----------------------------------------------------------
cf <- as.data.table(m2$coef)
cf[, class := ifelse(coef > 0, "risk-on", "protective")]
cf[, is_anchor := gene %in% CUPROPTOSIS_GENES]
cf[, gene_f := factor(gene, levels = gene[order(coef)])]
p_forest <- ggplot(cf, aes(HR, gene_f, colour = class)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_point(size = 2.5, aes(shape = is_anchor)) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
  scale_colour_manual(values = c("risk-on" = OI_VERMILLION, "protective" = OI_BLUE)) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17), labels = c("FALSE" = "other", "TRUE" = "anchor")) +
  labs(x = "HR (95% CI)", y = NULL, colour = NULL, shape = NULL,
       title = "M2 multivariable Cox (triangle = cuproptosis anchor)") + theme_ijms()
save_lab("Fig4c_cox_forest", p_forest, 100, 90)

# ---- Fig4d TCGA KM -------------------------------------------------------------
sc <- strat$score
fit <- survfit(Surv(OS.time, OS) ~ risk_group, data = sc)
km_dt <- data.table(time = fit$time, surv = fit$surv,
  grp = clean_strata(rep(names(fit$strata), fit$strata)))
p_km <- ggplot(km_dt, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.9) +
  scale_colour_manual(values = c("high" = OI_VERMILLION, "low" = OI_BLUE)) +
  labs(x = "Time (days)", y = "OS probability", colour = NULL,
       title = sprintf("TCGA-KIRC OS, log-rank p=%.2e", strat$km$p_value[1])) + theme_ijms()
save_lab("Fig4d_TCGA_KM", p_km, 85, 70)

# ---- Fig4e timeROC -------------------------------------------------------------
roc_dt <- as.data.table(strat$roc)
p_roc <- ggplot(roc_dt, aes(factor(year), AUC, fill = factor(year))) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = AUC_CI_low, ymax = AUC_CI_high), width = 0.15) +
  scale_fill_brewer(palette = "Blues") + ylim(0, 1) +
  labs(x = "Year", y = "AUC", title = "TCGA M2 time-dependent ROC") + theme_ijms()
save_lab("Fig4e_TCGA_timeROC", p_roc, 85, 70)

# ---- Fig4f risk three-panel trend ----------------------------------------------
ord <- order(sc$risk_score)
rk <- data.table(idx = seq_along(ord), risk = sc$risk_score[ord],
  group = sc$risk_group[ord], OS = sc$OS[ord], sample = sc$sample[ord])
p_risk <- ggplot(rk, aes(idx, risk, colour = group)) + geom_point(size = 0.6) +
  scale_colour_manual(values = c("high" = OI_VERMILLION, "low" = OI_BLUE)) +
  labs(x = "Samples (ordered by risk)", y = "Risk score", title = "M2 risk score", colour = NULL) + theme_ijms()
p_status <- ggplot(rk, aes(idx, y = 1, fill = factor(OS))) + geom_tile() +
  scale_y_continuous(breaks = NULL) +
  scale_fill_manual(values = c("0" = "grey80", "1" = "black"), labels = c("Alive", "Dead")) +
  labs(x = NULL, y = NULL, title = "OS event", fill = NULL) + theme_ijms()
gm <- strat$gene_mat[, rk$sample, drop = FALSE]
gmz <- t(scale(t(gm))); gmz[is.na(gmz)] <- 0
gg <- rownames(gmz); ss <- colnames(gmz)
ht <- data.table(gene = rep(gg, length(ss)), sample = rep(ss, each = length(gg)), z = as.vector(gmz))
ht[, sample := factor(sample, levels = ss)]
ht[, gene := factor(gene, levels = rev(gg))]
p_heat <- ggplot(ht, aes(sample, gene, fill = z)) + geom_tile() +
  scale_fill_gradient2(low = OI_BLUE, mid = "white", high = OI_VERMILLION) +
  labs(x = NULL, y = NULL, title = "12-gene z expression") + theme_ijms() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
p_trend <- patchwork::wrap_plots(p_risk, p_status, p_heat, ncol = 1, heights = c(1.2, 0.3, 1.5))
save_lab("Fig4f_risk_trend", p_trend, 120, 110)

# ---- Fig5a nomogram -------------------------------------------------------------
base_fig("Fig5a_nomogram", function() {
  plot(strat$nomogram, xfrac = 0.3, funlabel = "3-year OS probability")
}, w_in = 8, h_in = 5)
cat("  render Fig5a_nomogram\n")

# ---- Fig5b calibration -----------------------------------------------------------
base_fig("Fig5b_calibration", function() plot(strat$calibration, xlab = "Predicted 3y OS",
  ylab = "Observed 3y OS", subtitles = FALSE), w_in = 6, h_in = 6)
cat("  render Fig5b_calibration\n")

# ---- Fig5c DCA -------------------------------------------------------------------
dca_dt <- as.data.table(strat$dca$dca)
dca_dt[, variable := factor(variable, levels = c("none", "all", "pred_risk_3y"),
  labels = c("Treat none", "Treat all", "Signature"))]
p_dca <- ggplot(dca_dt, aes(threshold, net_benefit, colour = variable)) +
  geom_line(linewidth = 0.9) + ylim(-0.05, 0.25) +
  scale_colour_manual(values = c("Treat none" = "grey70", "Treat all" = "grey50", "Signature" = OI_VERMILLION)) +
  labs(x = "Threshold probability", y = "Net benefit", colour = NULL, title = "3-year decision-curve analysis") +
  theme_ijms()
save_lab("Fig5c_DCA", p_dca, 85, 70)

# ---- External KM ------------------------------------------------------------------
km_ext <- function(risk_file, time_col, event_col, cohort, fname, note = "", exploratory = FALSE) {
  s <- read.csv(file.path(TDIR, risk_file), stringsAsFactors = FALSE)
  ok <- !is.na(s[[time_col]]) & !is.na(s[[event_col]]) & s[[time_col]] > 0
  s <- s[ok, ]
  s$grp <- ifelse(s$risk_score >= median(s$risk_score), "high", "low")
  fit <- survfit(Surv(s[[time_col]], s[[event_col]]) ~ grp, data = s)
  lr <- survdiff(Surv(s[[time_col]], s[[event_col]]) ~ grp, data = s)
  p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  cph <- coxph(Surv(s[[time_col]], s[[event_col]]) ~ risk_score, data = s)
  HR <- unname(summary(cph)$conf.int[1,1])
  d <- data.table(time = fit$time, surv = fit$surv,
    grp = clean_strata(rep(names(fit$strata), fit$strata)))
  ttl <- sprintf("%s (n=%d, events=%d), log-rank p=%.3f, Cox HR=%.2f",
    cohort, nrow(s), sum(s[[event_col]]), p, HR)
  subs <- c()
  if (exploratory) subs <- c(subs, "exploratory, TFE3 non-ccRCC")
  if (nzchar(note)) subs <- c(subs, note)
  p <- ggplot(d, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.9) +
    scale_colour_manual(values = c("high" = OI_VERMILLION, "low" = OI_BLUE)) +
    labs(x = "Time (months)", y = "OS probability", colour = NULL,
         title = ttl, subtitle = paste(subs, collapse = "; ")) + theme_ijms()
  save_lab(fname, p, 95, 70)
}
km_ext("bulk_external_risk_gse29609.csv", "os_time", "OS", "GSE29609", "Fig5d_GSE29609_KM",
  note = "direction inverted: high risk = better")
km_ext("bulk_external_risk_gse167573.csv", "os_time", "OS", "GSE167573", "Fig5f_GSE167573_KM", exploratory = TRUE)

fem <- survfit(Surv(os_time, OS) ~ risk_group, data = em_surv$score)
em_dt <- data.table(time = fem$time, surv = fem$surv,
  grp = clean_strata(rep(names(fem$strata), fem$strata)))
p_em <- ggplot(em_dt, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.9) +
  scale_colour_manual(values = c("high" = OI_VERMILLION, "low" = OI_BLUE)) +
  labs(x = "Time (months)", y = "OS probability", colour = NULL,
       title = sprintf("E-MTAB-1980 (n=%d), log-rank p=%.4f", nrow(em_surv$score), em_surv$summary$logrank_p)) +
  theme_ijms()
save_lab("Fig5e_EMTAB_KM", p_em, 85, 70)

# ---- Fig6 immune ------------------------------------------------------------------
ia <- as.data.table(bd$immune_assoc)
ia[, feature := sub("^ssGSEA_|^ESTIMATE_like_", "", feature)]
ia[, feature := factor(feature, levels = feature[order(rho)])]
p_ia <- ggplot(ia, aes(rho, feature, fill = rho > 0)) + geom_col(width = 0.7) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = "Spearman rho with M2 risk", y = NULL, title = "Immune programs vs risk") + theme_ijms()
save_lab("Fig6a_immune_assoc", p_ia, 120, 90)

ck <- as.data.table(bd$checkpoint_cor)
ck[, gene_f := factor(gene, levels = gene[order(rho)])]
p_ck <- ggplot(ck, aes(gene_f, rho, fill = rho > 0)) + geom_col(width = 0.7) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = NULL, y = "Spearman rho", title = "Checkpoint expression vs risk") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_lab("Fig6b_checkpoint_risk", p_ck, 120, 75)

tc <- as.data.table(bd$tide_cor)
p_tide <- ggplot(tc, aes(proxy, rho, fill = rho > 0)) + geom_col(width = 0.6) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = NULL, y = "Spearman rho", title = "TIDE-like proxy vs risk (non-official)") + theme_ijms()
save_lab("Fig6c_tide_proxy", p_tide, 100, 70)

# ---- Fig7 drug + Braun --------------------------------------------------------------
da <- as.data.table(bd$drug_assoc)
da[, gene_f := factor(gene, levels = gene[order(rho)])]
p_da <- ggplot(da, aes(gene_f, rho, fill = rho > 0)) + geom_col(width = 0.7) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = NULL, y = "Spearman rho", title = "Drug-target expression vs risk (no GDSC IC50 offline)") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_lab("Fig7a_drug_target", p_da, 120, 75)

bm <- bd$braun_meta
dd <- data.frame(Benefit = factor(bm$resp_Benefit, levels = c(0,1), labels = c("No benefit", "Benefit")),
  risk_score = bm$risk_score); dd <- dd[!is.na(dd$Benefit), ]
p_b <- ggplot(dd, aes(Benefit, risk_score, fill = Benefit)) + geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("No benefit" = OI_BLUE, "Benefit" = OI_VERMILLION)) +
  labs(x = NULL, y = "M2 risk score",
       title = sprintf("Braun CM-025 Benefit, AUC=%.3f", bd$braun_response_auc["Benefit"])) + theme_ijms()
save_lab("Fig7b_braun_benefit", p_b, 85, 70)

do <- data.frame(ORR = factor(bm$resp_ORR, levels = c(0,1), labels = c("Non-responder", "Responder")),
  risk_score = bm$risk_score); do <- do[!is.na(do$ORR), ]
p_o <- ggplot(do, aes(ORR, risk_score, fill = ORR)) + geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("Non-responder" = OI_BLUE, "Responder" = OI_VERMILLION)) +
  labs(x = NULL, y = "M2 risk score",
       title = sprintf("Braun CM-025 ORR, AUC=%.3f", bd$braun_response_auc["ORR"])) + theme_ijms()
save_lab("Fig7c_braun_orr", p_o, 85, 70)

br_cox <- read.csv(file.path(TDIR, "bulk_braun_risk_cox.csv"), stringsAsFactors = FALSE)
bc <- as.data.table(br_cox); bc[, lab := paste(endpoint, arm)]
bc[, lab := factor(lab, levels = lab[order(HR)])]
p_brcox <- ggplot(bc, aes(HR, lab, colour = endpoint)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_point(size = 2) + geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
  labs(x = "Cox HR (95% CI)", y = NULL, colour = NULL, title = "Braun M2 risk: PFS / OS by arm") + theme_ijms()
save_lab("Fig7d_braun_survival", p_brcox, 110, 80)

# ---- Fig8 hub -----------------------------------------------------------------------
ex <- melt(hub, id.vars = "gene", measure.vars = c("tcga_mean_tumor", "tcga_mean_normal"),
  variable.name = "group", value.name = "mean_expr")
ex[, group := ifelse(group == "tcga_mean_tumor", "Tumor", "Normal")]
ord8 <- hub$gene[order(hub$tcga_mean_tumor)]
ex[, gene_f := factor(gene, levels = ord8)]
p_ex <- ggplot(ex, aes(gene_f, mean_expr, fill = group)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("Tumor" = OI_VERMILLION, "Normal" = OI_BLUE)) +
  labs(x = NULL, y = "Mean log2 expression", fill = NULL, title = "M2 hub genes: TCGA tumor vs normal") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
save_lab("Fig8a_hub_tumor_normal", p_ex, 170, 80)

hub[, direction := ifelse(HR_OS > 1, "risk-on", "protective")]
hub[, is_anchor := anchor == "cuproptosis anchor"]
hub[, gene_f := factor(gene, levels = gene[order(HR_OS)])]
p_hr <- ggplot(hub, aes(HR_OS, gene_f, colour = direction, shape = is_anchor)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_point(size = 2.5) +
  scale_colour_manual(values = c("risk-on" = OI_VERMILLION, "protective" = OI_BLUE)) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                     labels = c("FALSE" = "other", "TRUE" = "anchor")) +
  labs(x = "Univariate OS HR", y = NULL, colour = NULL, shape = NULL,
       title = "M2 hub genes univariate OS (triangle = DLAT anchor)") + theme_ijms()
save_lab("Fig8b_hub_hr", p_hr, 110, 90)

cat("=== STAGE E DONE ===\n")
