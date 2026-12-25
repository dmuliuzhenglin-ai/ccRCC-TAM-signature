# =============================================================================
# 11_bulk_figures.R
# Bulk signature figures, vector PDF (cairo, embedded Arial) + 300 dpi PNG.
# Fig4: LASSO path, CV, Cox forest, TCGA KM, timeROC.
# Fig5: nomogram, 3y calibration, DCA, external KM (EMTAB1980, GSE29609,
#       GSE167573 exploratory).
# Fig6: immune program association, checkpoint, TIDE-like proxy.
# Fig7: drug-target expression proxy, Braun response/survival.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(survival); library(rms)
})
set.seed(SEED)
dir.create(FDIR, showWarnings = FALSE, recursive = TRUE)

sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
strat <- readRDS(file.path(RDIR, "bulk_risk_stratification.rds"))

# helper: base-R (nomogram/calibration) to PDF + 300dpi PNG
base_fig <- function(name, draw, w_in = 7, h_in = 6) {
  cairo_pdf(file.path(FDIR, paste0(name, ".pdf")), width = w_in, height = h_in,
            family = "Arial")
  draw(); dev.off()
  ragg::agg_png(file.path(FDIR, paste0(name, ".png")),
                width = w_in * 300, height = h_in * 300, res = 300)
  draw(); dev.off()
}
clean_strata <- function(x) sub("^[^=]*=", "", x)

# ---- Fig4a: LASSO coefficient path ------------------------------------------
beta <- sig$cv$glmnet.fit$beta
lam <- sig$cv$glmnet.fit$lambda
bt <- as.data.frame(as.matrix(beta))
colnames(bt) <- paste0("L", seq_along(lam))
bt$gene <- rownames(beta)
path_dt <- melt(as.data.table(bt), id.vars = "gene", variable.name = "l",
                value.name = "coef")
path_dt[, lambda := rep(lam, each = nrow(bt))]
path_dt[, selected := gene %in% sig$coef$gene]
p_path <- ggplot(path_dt, aes(log(lambda), coef, group = gene, colour = selected)) +
  geom_line(linewidth = 0.3) +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = OI_VERMILLION)) +
  labs(x = "log(lambda)", y = "Coefficient", colour = "Selected",
       title = "LASSO coefficient path") + theme_ijms()
save_fig(p_path, "Fig4a_LASSO_path", width_mm = 85, height_mm = 70)

# ---- Fig4b: CV ---------------------------------------------------------------
cv_dt <- data.table(lambda = sig$cv$lambda, cvm = sig$cv$cvm,
                    cvlo = sig$cv$cvlo, cvup = sig$cv$cvup)
p_cv <- ggplot(cv_dt, aes(log(lambda), cvm)) +
  geom_point(size = 1) + geom_errorbar(aes(ymin = cvlo, ymax = cvup), width = 0.1) +
  geom_vline(xintercept = log(sig$cv$lambda.min), linetype = 2, colour = OI_BLUE) +
  geom_vline(xintercept = log(sig$cv$lambda.1se), linetype = 2, colour = "grey50") +
  labs(x = "log(lambda)", y = "Partial likelihood deviance",
       title = "LASSO 5-fold CV") + theme_ijms()
save_fig(p_cv, "Fig4b_LASSO_cv", width_mm = 85, height_mm = 70)

# ---- Fig4c: Cox forest -------------------------------------------------------
cf <- as.data.table(sig$coef)
cf[, class := ifelse(coef > 0, "risk-on", "protective")]
cf[, gene_f := factor(gene, levels = gene[order(coef)])]
p_forest <- ggplot(cf, aes(HR, gene_f, colour = class)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
  scale_colour_manual(values = c("risk-on" = OI_VERMILLION, "protective" = OI_BLUE)) +
  labs(x = "HR (95% CI)", y = NULL, colour = NULL, title = "Multivariable Cox") +
  theme_ijms()
save_fig(p_forest, "Fig4c_cox_forest", width_mm = 95, height_mm = 90)

# ---- Fig4d: TCGA KM OS -------------------------------------------------------
sc <- strat$score
fit <- survfit(Surv(OS.time, OS) ~ risk_group, data = sc)
km_dt <- data.table(time = fit$time, surv = fit$surv,
  grp = clean_strata(rep(names(fit$strata), fit$strata)))
p_km <- ggplot(km_dt, aes(time, surv, colour = grp)) +
  geom_step(linewidth = 0.9) +
  scale_colour_manual(values = c("high" = OI_VERMILLION, "low" = OI_BLUE)) +
  labs(x = "Time (days)", y = "OS probability", colour = NULL,
       title = sprintf("TCGA-KIRC OS, log-rank p=%.2e", strat$km$p_value[1])) +
  theme_ijms()
save_fig(p_km, "Fig4d_TCGA_KM", width_mm = 85, height_mm = 70)

# ---- Fig4e: timeROC bar ------------------------------------------------------
roc_dt <- as.data.table(strat$roc)
p_roc <- ggplot(roc_dt, aes(factor(year), AUC, fill = factor(year))) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = AUC_CI_low, ymax = AUC_CI_high), width = 0.15) +
  scale_fill_brewer(palette = "Blues") + ylim(0, 1) +
  labs(x = "Year", y = "AUC", title = "TCGA time-dependent ROC") + theme_ijms()
save_fig(p_roc, "Fig4e_TCGA_timeROC", width_mm = 85, height_mm = 70)

# ---- Fig5a: nomogram ----------------------------------------------------------
base_fig("Fig5a_nomogram", function() {
  plot(strat$nomogram, xfrac = 0.3, funlabel = "3-year OS probability")
}, w_in = 8, h_in = 5)

# ---- Fig5b: 3-year calibration ----------------------------------------------
base_fig("Fig5b_calibration", function() plot(strat$calibration, xlab = "Predicted 3y OS",
  ylab = "Observed 3y OS", subtitles = FALSE), w_in = 6, h_in = 6)

# ---- Fig5c: DCA --------------------------------------------------------------
dca_dt <- as.data.table(strat$dca$dca)
dca_dt[, variable := factor(variable, levels = c("none", "all", "pred_risk_3y"),
  labels = c("Treat none", "Treat all", "Signature"))]
p_dca <- ggplot(dca_dt, aes(threshold, net_benefit, colour = variable)) +
  geom_line(linewidth = 0.9) + ylim(-0.05, 0.25) +
  scale_colour_manual(values = c("Treat none" = "grey70", "Treat all" = "grey50",
                                 "Signature" = OI_VERMILLION)) +
  labs(x = "Threshold probability", y = "Net benefit", colour = NULL,
       title = "3-year decision-curve analysis") + theme_ijms()
save_fig(p_dca, "Fig5c_DCA", width_mm = 85, height_mm = 70)

# ---- Fig5d-f: external KM ----------------------------------------------------
km_ext <- function(risk_file, surv_time, surv_event, cohort, title, fname, exploratory = FALSE) {
  s <- read.csv(file.path(TDIR, risk_file), stringsAsFactors = FALSE)
  ok <- !is.na(s[[surv_time]]) & !is.na(s[[surv_event]]) & s[[surv_time]] > 0
  s <- s[ok, ]
  s$grp <- ifelse(s$risk_score >= median(s$risk_score), "high", "low")
  fit <- survfit(Surv(s[[surv_time]], s[[surv_event]]) ~ grp, data = s)
  lr <- survdiff(Surv(s[[surv_time]], s[[surv_event]]) ~ grp, data = s)
  p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  d <- data.table(time = fit$time, surv = fit$surv,
    grp = clean_strata(rep(names(fit$strata), fit$strata)))
  ttl <- sprintf("%s (n=%d, events=%d), p=%.3f", cohort, nrow(s), sum(s[[surv_event]]), p)
  if (exploratory) ttl <- paste0(ttl, " [exploratory, non-ccRCC]")
  p <- ggplot(d, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.9) +
    scale_colour_manual(values = c("high" = OI_VERMILLION, "low" = OI_BLUE)) +
    labs(x = "Time (months)", y = "OS probability", colour = NULL, title = ttl) +
    theme_ijms()
  save_fig(p, fname, width_mm = 85, height_mm = 70)
}
em <- readRDS(file.path(RDIR, "bulk_emtab1980_survival.rds"))
km_ext_save <- em$score
write_csv(km_ext_save, "bulk_emtab1980_risk_survival")
km_ext("bulk_external_risk_gse29609.csv", "os_time", "OS", "GSE29609", "",
       "Fig5d_GSE29609_KM")
km_ext("bulk_external_risk_gse167573.csv", "os_time", "OS", "GSE167573", "",
       "Fig5f_GSE167573_KM", exploratory = TRUE)

# EMTAB survival KM from its own RDS
fem <- survfit(Surv(os_time, OS) ~ risk_group, data = em$score)
em_dt <- data.table(time = fem$time, surv = fem$surv,
  grp = clean_strata(rep(names(fem$strata), fem$strata)))
p_em <- ggplot(em_dt, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.9) +
  scale_colour_manual(values = c("high" = OI_VERMILLION, "low" = OI_BLUE)) +
  labs(x = "Time (months)", y = "OS probability", colour = NULL,
       title = sprintf("E-MTAB-1980 (n=%d), log-rank p=%.3f",
                       nrow(em$score), em$summary$logrank_p)) + theme_ijms()
save_fig(p_em, "Fig5e_EMTAB_KM", width_mm = 85, height_mm = 70)

# ---- Fig6a: immune program association ---------------------------------------
ia <- as.data.table(read.csv(file.path(TDIR, "bulk_immune_risk_assoc.csv"),
                             stringsAsFactors = FALSE))
ia[, feature := sub("^ssGSEA_|^ESTIMATE_like_", "", feature)]
ia[, feature := factor(feature, levels = feature[order(rho)])]
p_ia <- ggplot(ia, aes(rho, feature, fill = rho > 0)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = "Spearman rho with risk score", y = NULL, title = "Immune programs vs risk") +
  theme_ijms()
save_fig(p_ia, "Fig6a_immune_assoc", width_mm = 120, height_mm = 90)

# ---- Fig6b: checkpoint --------------------------------------------------------
ck <- as.data.table(read.csv(file.path(TDIR, "bulk_checkpoint_risk_cor.csv"),
                             stringsAsFactors = FALSE))
ck[, gene_f := factor(gene, levels = gene[order(rho)])]
p_ck <- ggplot(ck, aes(gene_f, rho, fill = rho > 0)) + geom_col(width = 0.7) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = NULL, y = "Spearman rho", title = "Checkpoint expression vs risk") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_ck, "Fig6b_checkpoint_risk", width_mm = 120, height_mm = 75)

# ---- Fig6c: TIDE-like proxy ---------------------------------------------------
tc <- as.data.table(read.csv(file.path(TDIR, "bulk_tide_risk_cor.csv"),
                             stringsAsFactors = FALSE))
p_tide <- ggplot(tc, aes(proxy, rho, fill = rho > 0)) + geom_col(width = 0.6) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = NULL, y = "Spearman rho", title = "TIDE-like proxy vs risk (non-official)") +
  theme_ijms()
save_fig(p_tide, "Fig6c_tide_proxy", width_mm = 100, height_mm = 70)

# ---- Fig7a: drug-target expression proxy -------------------------------------
da <- as.data.table(read.csv(file.path(TDIR, "bulk_drug_target_risk_assoc.csv"),
                             stringsAsFactors = FALSE))
da[, gene_f := factor(gene, levels = gene[order(rho)])]
p_da <- ggplot(da, aes(gene_f, rho, fill = rho > 0)) + geom_col(width = 0.7) +
  scale_fill_manual(values = c("FALSE" = OI_BLUE, "TRUE" = OI_VERMILLION)) +
  labs(x = NULL, y = "Spearman rho",
       title = "Drug-target expression vs risk (no GDSC IC50 offline)") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_da, "Fig7a_drug_target", width_mm = 120, height_mm = 75)

# ---- Fig7b: Braun risk by benefit --------------------------------------------
bd <- readRDS(file.path(RDIR, "bulk_immune_drug_braun.rds"))
bm <- bd$braun_meta
dd <- data.frame(
  Benefit = factor(bm$resp_Benefit, levels = c(0, 1),
                   labels = c("No benefit", "Benefit")),
  risk_score = bm$risk_score)
dd <- dd[!is.na(dd$Benefit), ]
p_b <- ggplot(dd, aes(Benefit, risk_score, fill = Benefit)) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("No benefit" = OI_BLUE, "Benefit" = OI_VERMILLION)) +
  labs(x = NULL, y = "Signature risk score",
       title = sprintf("Braun CM-025 Benefit, AUC=%.3f",
                       bd$braun_response_auc["Benefit"])) + theme_ijms()
save_fig(p_b, "Fig7b_braun_benefit", width_mm = 85, height_mm = 70)

cat("\nDONE 11. Figures written to", FDIR, "\n")
