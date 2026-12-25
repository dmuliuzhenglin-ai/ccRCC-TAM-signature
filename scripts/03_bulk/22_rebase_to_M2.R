# =============================================================================
# 22_rebase_to_M2.R
# Re-anchor ALL downstream bulk analyses and submission figures to the selected
# main model M2 (12 genes, anchor DLAT). M1/M3 remain as sensitivity analysis
# (objects + comparison table untouched). Fixed rules, transparent outputs;
# threads=2, staged saveRDS, stop if R heap approaches 3 GB.
#
# Stages:
#   A TCGA M2 risk score + stratification (KM / timeROC / Cox / nomogram / cal / DCA)
#   B External E-MTAB-1980 / GSE29609 / GSE167573 M2 scoring + survival
#   C Immune / checkpoint / TIDE-like proxy / drug-target proxy / Braun
#   D Hub validation for M2 12 genes (DLAT anchor annotated)
#   E Figures Fig4-Fig8 (PDF cairo + 300 dpi PNG)
#   F Archive pre-M2 figures + final audit + sessionInfo
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_model_compare.R")
suppressPackageStartupMessages({
  library(survival); library(timeROC); library(glmnet); library(data.table)
  library(ggplot2); library(rms); library(GSVA); library(jsonlite)
})
set.seed(SEED)

MEM_LIMIT_MB <- 3000
mem_guard <- function(stage) {
  g <- gc(full = TRUE)
  mb <- round(sum(g[, 2]), 1)
  cat(sprintf("[mem] %s  gc_used_MB=%s\n", stage, mb))
  if (!is.na(mb) && mb > MEM_LIMIT_MB) stop("MEMORY_LIMIT: R heap > 3 GB at ", stage)
}

con <- start_log("22_rebase_to_M2")
cat("=== REBASE TO M2 START", format(Sys.time()), "===\n")

# ---- Load M2 fixed model -----------------------------------------------------
m2 <- readRDS(file.path(RDIR, "bulk_signature_M2.rds"))
coef_df  <- m2$coef
ref_scale <- m2$ref_scale
SIG_GENES <- coef_df$gene
cat("[M2] genes:", paste(SIG_GENES, collapse = ", "), "\n")
cat("[M2] anchors:", paste(intersect(SIG_GENES, CUPROPTOSIS_GENES), collapse = ","), "\n")
mem_guard("load M2")

# =============================================================================
# STAGE PRE — Archive pre-M2 figures (snapshot old M1 Fig4-8 + residuals)
# =============================================================================
cat("\n=== STAGE PRE: archive pre-M2 figures ===\n")
arch_dir <- file.path(FDIR, "archive_preM2")
dir.create(arch_dir, showWarnings = FALSE, recursive = TRUE)
keep_patterns <- c("^Fig1_", "^Fig2_", "^Fig3_cellchat", "^Fig_compare", "^SuppFig")
all_fig <- list.files(FDIR, full.names = FALSE, recursive = FALSE)
is_keep <- sapply(all_fig, function(f) any(sapply(keep_patterns, function(p) grepl(p, f))))
arch_guess <- grepl("^Fig3[a-j]_|^Fig4|^Fig5|^Fig6|^Fig7|^Fig8", all_fig) |
              all_fig %in% c("Fig5_EMTAB1980_KM_OS.png")
to_archive <- all_fig[arch_guess & !is_keep]
arch_manifest <- data.frame(file = to_archive, archived = FALSE, stringsAsFactors = FALSE)
for (f in to_archive) {
  ok <- tryCatch({ file.rename(file.path(FDIR, f), file.path(arch_dir, f)); TRUE },
                 error = function(e) FALSE)
  arch_manifest$archived[arch_manifest$file == f] <- ok
}
write_csv(arch_manifest, "bulk_archive_preM2_manifest")
cat("[PRE] archived", sum(arch_manifest$archived), "files to", arch_dir, "\n")
print(arch_manifest)
cat("[PRE] root figures kept:\n"); print(all_fig[is_keep])
mem_guard("stage pre done")

# =============================================================================
# STAGE A — TCGA M2 risk score + stratification
# =============================================================================
cat("\n=== STAGE A: TCGA M2 stratification ===\n")
pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- pre$meta; expr <- pre$log2expr
tum <- rownames(meta)[meta$type == "tumor"]
risk_tcga <- score_expr(expr[, tum, drop = FALSE], coef_df, ref_scale)
score <- data.frame(sample = tum, risk_score = risk_tcga,
  OS.time = meta[tum, "OS.time"], OS = meta[tum, "OS"],
  DSS.time = meta[tum, "DSS.time"], DSS = meta[tum, "DSS"],
  PFI.time = meta[tum, "PFI.time"], PFI = meta[tum, "PFI"])
score <- score[!is.na(score$OS.time) & !is.na(score$OS) & score$OS.time > 0, ]
score$risk_group <- ifelse(score$risk_score >= median(score$risk_score), "high", "low")
cat("[A] TCGA scored:", nrow(score), " events:", sum(score$OS),
    " high:", sum(score$risk_group=="high"), " low:", sum(score$risk_group=="low"), "\n")
write_csv(score, "bulk_risk_score_tcga")

# ---- KM log-rank OS / DSS / PFI ---------------------------------------------
km_one <- function(time, event, group, label) {
  df <- data.frame(time = time, event = event, group = group)
  df <- df[!is.na(df$time) & !is.na(df$event), ]
  fit <- survfit(Surv(time, event) ~ group, data = df)
  lr <- survdiff(Surv(time, event) ~ group, data = df)
  p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  data.frame(endpoint = label, n = nrow(df), events = sum(df$event),
    logrank_chisq = unname(lr$chisq), p_value = p,
    n_high = sum(df$group=="high"), n_low = sum(df$group=="low"))
}
km_tab <- rbind(
  km_one(score$OS.time, score$OS, score$risk_group, "OS"),
  km_one(score$DSS.time, score$DSS, score$risk_group, "DSS"),
  km_one(score$PFI.time, score$PFI, score$risk_group, "PFI"))
km_tab$fdr <- p.adjust(km_tab$p_value, method = "BH")
write_csv(km_tab, "bulk_risk_km")
print(km_tab)

# ---- timeROC 1/3/5y OS ------------------------------------------------------
roc <- timeROC(score$OS.time, score$OS, score$risk_score, cause = 1,
               times = c(365, 3*365, 5*365), iid = TRUE)
roc_ci <- confint(roc)$CI_AUC / 100
roc_tab <- data.frame(year = c(1,3,5), AUC = as.numeric(roc$AUC),
  AUC_CI_low = as.numeric(roc_ci[,1]), AUC_CI_high = as.numeric(roc_ci[,2]))
write_csv(roc_tab, "bulk_risk_timeroc")
print(roc_tab)

# ---- Cox independence --------------------------------------------------------
m <- meta[score$sample, ]
stage_num <- ifelse(grepl("Stage IV", m$pathologic_stage), 4,
  ifelse(grepl("Stage III", m$pathologic_stage), 3,
  ifelse(grepl("Stage II", m$pathologic_stage), 2,
  ifelse(grepl("Stage I$", m$pathologic_stage), 1, NA))))
grade_num <- ifelse(m$neoplasm_histologic_grade == "G4", 4,
  ifelse(m$neoplasm_histologic_grade == "G3", 3,
  ifelse(m$neoplasm_histologic_grade == "G2", 2,
  ifelse(m$neoplasm_histologic_grade == "G1", 1, NA))))
cox_df <- data.frame(risk_score = score$risk_score,
  age = suppressWarnings(as.numeric(m$age_at_initial_pathologic_diagnosis)),
  male = as.integer(m$gender == "MALE"), stage = stage_num, grade = grade_num,
  OS.time = score$OS.time, OS = score$OS)
cox_df <- cox_df[complete.cases(cox_df[, c("risk_score","age","male","stage","grade")]), ]
cat("[A] independence Cox complete cases:", nrow(cox_df), " events:", sum(cox_df$OS), "\n")

uni <- do.call(rbind, lapply(c("risk_score","age","male","stage","grade"), function(v) {
  f <- as.formula(paste("Surv(OS.time, OS) ~", v))
  s <- summary(coxph(f, data = cox_df))
  data.frame(variable = v, HR = unname(s$conf.int[1,1]),
    CI_low = unname(s$conf.int[1,3]), CI_high = unname(s$conf.int[1,4]),
    p_value = unname(s$coef[1,5]))
}))
multi <- summary(coxph(Surv(OS.time, OS) ~ risk_score + age + male + stage + grade,
                       data = cox_df))
multi_df <- data.frame(variable = rownames(multi$coefficients),
  HR = unname(multi$conf.int[, "exp(coef)"]),
  CI_low = unname(multi$conf.int[, "lower .95"]),
  CI_high = unname(multi$conf.int[, "upper .95"]),
  p_value = unname(multi$coefficients[, "Pr(>|z|)"]))
write_csv(uni, "bulk_risk_cox_univariate")
write_csv(multi_df, "bulk_risk_cox_multivariable")
print(multi_df)

# ---- Nomogram / calibration / DCA ------------------------------------------
dd <- datadist(cox_df); options(datadist = "dd")
cph <- cph(Surv(OS.time, OS) ~ risk_score + age + male + stage + grade,
           data = cox_df, x = TRUE, y = TRUE, surv = TRUE, time = 3*365)
surv_fun <- Survival(cph)
nom <- nomogram(cph, fun = list(function(x) surv_fun(3*365, x)),
                funlabel = "3-year OS probability")
cal <- calibrate(cph, cmethod = "KM", method = "boot", u = 3*365, m = 50, B = PERM_N)
lp <- predict(cph, newdata = cox_df, type = "lp")
pred_surv_3y <- as.numeric(surv_fun(3*365, lp = lp))
cox_df$pred_risk_3y <- 1 - pred_surv_3y
dca <- tryCatch({ library(dcurves)
  dca(Surv(OS.time, OS) ~ pred_risk_3y, data = cox_df, time = 3*365)
}, error = function(e) { cat("[DCA] failed:", conditionMessage(e), "\n"); NULL })

gene_mat <- expr[intersect(SIG_GENES, rownames(expr)), score$sample, drop = FALSE]
save_rds(list(score = score, km = km_tab, roc = roc_tab, cox_uni = uni,
  cox_multi = multi_df, nomogram = nom, calibration = cal, dca = dca,
  cox_df = cox_df, gene_mat = gene_mat, model = "M2", seed = SEED),
  "bulk_risk_stratification")
mem_guard("stage A done")
rm(pre, meta, expr, m, cph, nom, cal, dca); gc(full = TRUE)
cat("=== STAGE A DONE ===\n")

# =============================================================================
# STAGE B — External cohorts M2 scoring + survival
# =============================================================================
cat("\n=== STAGE B: external validation ===\n")

run_surv <- function(score, time, event, cohort, time_unit = "months", note = "") {
  ok <- !is.na(time) & !is.na(event) & time > 0
  score <- score[ok]; time <- time[ok]; event <- event[ok]
  if (length(score) < 10)
    return(data.frame(cohort = cohort, n = length(score), events = sum(event),
      n_high = NA, n_low = NA, logrank_p = NA,
      AUC_1y = NA, AUC_3y = NA, AUC_5y = NA, C_index = NA,
      time_unit = time_unit, note = note))
  grp <- ifelse(score >= median(score), "high", "low")
  lr <- survdiff(Surv(time, event) ~ grp)
  p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  cph <- coxph(Surv(time, event) ~ score)
  ci <- unname(cph$concordance["concordance"])
  auc <- tryCatch({ r <- timeROC(time, event, score, cause = 1,
                  times = c(12, 36, 60), iid = TRUE); as.numeric(r$AUC)
  }, error = function(e) rep(NA, 3))
  data.frame(cohort = cohort, n = length(score), events = sum(event),
    n_high = sum(grp=="high"), n_low = sum(grp=="low"), logrank_p = p,
    AUC_1y = auc[1], AUC_3y = auc[2], AUC_5y = auc[3], C_index = ci,
    time_unit = time_unit, note = note)
}

# ---- GSE29609 (ccRCC) --------------------------------------------------------
g2 <- readRDS(file.path(RDIR, "bulk_gse29609.rds"))
a2 <- score_expr(g2$expr, coef_df, ref_scale)
g2_meta <- g2$meta
g2_score <- data.frame(sample = colnames(g2$expr), risk_score = a2,
  os_time = g2_meta[colnames(g2$expr), "os_time"],
  OS = g2_meta[colnames(g2$expr), "death"])
write_csv(g2_score, "bulk_external_risk_gse29609")
g2_res <- run_surv(a2, g2_meta[colnames(g2$expr), "os_time"],
  g2_meta[colnames(g2$expr), "death"], "GSE29609", "months",
  "direction reported; n=39 low weight, not a veto")
cat("[B] GSE29609 n=", g2_res$n, " C-index=", round(g2_res$C_index,3), "\n")

# ---- GSE167573 (TFE3 exploratory) --------------------------------------------
g3 <- readRDS(file.path(RDIR, "bulk_gse167573.rds"))
a3 <- score_expr(g3$expr, coef_df, ref_scale)
g3_meta <- g3$meta
g3_score <- data.frame(sample = colnames(g3$expr), risk_score = a3,
  os_time = g3_meta[colnames(g3$expr), "os_time"],
  OS = g3_meta[colnames(g3$expr), "os_status"])
write_csv(g3_score, "bulk_external_risk_gse167573")
g3_res <- run_surv(a3, g3_meta[colnames(g3$expr), "os_time"],
  g3_meta[colnames(g3$expr), "os_status"], "GSE167573", "months",
  "TFE3-translocation RCC; exploratory only, NOT ccRCC")
cat("[B] GSE167573 exploratory n=", g3_res$n, "\n")

# ---- E-MTAB-1980 expression score -------------------------------------------
em <- readRDS(file.path(RDIR, "bulk_emtab1980.rds"))
ae <- score_expr(em$expr, coef_df, ref_scale)
em_score <- data.frame(sample = colnames(em$expr), risk_score = ae)
write_csv(em_score, "bulk_external_risk_emtab1980")

# ---- E-MTAB-1980 survival join (cBioPortal patient clinical) ----------------
pat <- fromJSON(file.path(LDIR, "cbp_utokyo_patient.json"))
wide <- dcast(as.data.table(pat), patientId ~ clinicalAttributeId, value.var = "value")
wide[, sample := gsub("_", "-", patientId)]
wide[, os_time := suppressWarnings(as.numeric(FOLLOW_UP_TIME_MONTHS))]
wide[, OS := ifelse(toupper(VITAL_STATUS) == "DECEASED", 1L, 0L)]
wide[, age := suppressWarnings(as.numeric(AGE))]
wide[, male := ifelse(toupper(SEX) == "MALE", 1L, 0L)]
clin <- wide[, .(sample, os_time, OS, age, male, vital = VITAL_STATUS)]
matched <- intersect(colnames(em$expr), clin$sample)
clin <- clin[match(matched, sample)]
em_expr <- em$expr[, matched, drop = FALSE]
em_risk <- score_expr(em_expr, coef_df, ref_scale)
sc <- data.frame(sample = matched, risk_score = em_risk,
                 os_time = clin$os_time, OS = clin$OS,
                 age = clin$age, male = clin$male)
ok <- !is.na(sc$os_time) & !is.na(sc$OS) & sc$os_time > 0
sc <- sc[ok, ]
sc$risk_group <- ifelse(sc$risk_score >= median(sc$risk_score), "high", "low")
lr <- survdiff(Surv(os_time, OS) ~ risk_group, data = sc)
lr_p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
fit_em <- survfit(Surv(os_time, OS) ~ risk_group, data = sc)
cindex <- unname(coxph(Surv(os_time, OS) ~ risk_score, data = sc)$concordance["concordance"])
roc_em <- timeROC(sc$os_time, sc$OS, sc$risk_score, cause = 1,
                  times = c(12, 36, 60), iid = TRUE)
roc_em_ci <- confint(roc_em)$CI_AUC / 100
em_summary <- data.frame(cohort = "E-MTAB-1980", n = nrow(sc), events = sum(sc$OS),
  n_high = sum(sc$risk_group=="high"), n_low = sum(sc$risk_group=="low"),
  logrank_chisq = unname(lr$chisq), logrank_p = lr_p, C_index = cindex,
  AUC_1y = roc_em$AUC[1], AUC_3y = roc_em$AUC[2], AUC_5y = roc_em$AUC[3],
  AUC1y_CI_low = roc_em_ci[1,1], AUC1y_CI_high = roc_em_ci[1,2],
  AUC3y_CI_low = roc_em_ci[2,1], AUC3y_CI_high = roc_em_ci[2,2],
  AUC5y_CI_low = roc_em_ci[3,1], AUC5y_CI_high = roc_em_ci[3,2])
write_csv(sc, "bulk_emtab1980_risk_survival")
write_csv(em_summary, "bulk_emtab1980_survival_summary")
save_rds(list(score = sc, summary = em_summary, model = "M2", seed = SEED),
         "bulk_emtab1980_survival")
cat("[B] E-MTAB n=", nrow(sc), " events=", sum(sc$OS),
    " C-index=", round(cindex,3), " KM p=", signif(lr_p,3), "\n")

ext_res <- rbind(g2_res, g3_res)
write_csv(ext_res, "bulk_external_validation_summary")
save_rds(list(gse29609 = g2_score, gse167573 = g3_score, emtab1980 = em_score,
              summary = ext_res, model = "M2", seed = SEED), "bulk_external_validation")
mem_guard("stage B done")
rm(g2, g3, em, g2_score, g3_score, em_score, sc, em_summary); gc(full = TRUE)
cat("=== STAGE B DONE ===\n")

# =============================================================================
# STAGE C — Immune / checkpoint / TIDE-like proxy / drug-target / Braun
# =============================================================================
cat("\n=== STAGE C: immune + Braun ===\n")
pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- pre$meta; expr <- pre$log2expr
immune <- readRDS(file.path(RDIR, "bulk_tcga_immune.rds"))
tum <- rownames(meta)[meta$type == "tumor"]
score <- read.csv(file.path(TDIR, "bulk_risk_score_tcga.csv"), stringsAsFactors = FALSE)
rownames(score) <- score$sample
common <- intersect(tum, rownames(score))
risk <- score[common, "risk_score"]
risk_grp <- ifelse(risk >= median(risk), "high", "low")
cat("[C] TCGA tumor with M2 risk:", length(common), "\n")

# ---- Immune infiltration scores vs risk -------------------------------------
is <- immune$immune_scores[common, ]
score_cols <- setdiff(colnames(is), c("type", "sample"))
imm_assoc <- do.call(rbind, lapply(score_cols, function(v) {
  ct <- suppressWarnings(cor.test(is[[v]], risk, method = "spearman"))
  w <- suppressWarnings(wilcox.test(is[[v]] ~ risk_grp))
  hi <- is[[v]][risk_grp=="high"]; lo <- is[[v]][risk_grp=="low"]
  data.frame(feature = v, rho = unname(ct$estimate), p_value = ct$p.value,
    median_high = median(hi, na.rm = TRUE), median_low = median(lo, na.rm = TRUE),
    wilcox_p = w$p.value, stringsAsFactors = FALSE)
}))
imm_assoc$fdr <- p.adjust(imm_assoc$p_value, method = "BH")
imm_assoc <- imm_assoc[order(imm_assoc$p_value), ]
write_csv(imm_assoc, "bulk_immune_risk_assoc")

# ---- TIDE-like proxy (NOT official TIDE) ------------------------------------
dysfunction_genes <- intersect(unique(c(CD8_EXH, CHECKPOINT_GENES, TREG_GENES)), rownames(expr))
exclusion_genes   <- intersect(unique(c(CAF_GENES, get_set("marker_endothelial"))), rownames(expr))
proxy_sets <- list(TIDE_like_Dysfunction = dysfunction_genes,
                   TIDE_like_Exclusion = exclusion_genes)
par <- ssgseaParam(as.matrix(expr[, tum]), proxy_sets, minSize = 2, maxSize = 500)
proxy <- gsva(par, verbose = FALSE)
tide_df <- data.frame(sample = colnames(proxy),
  TIDE_like_Dysfunction = proxy[1, ], TIDE_like_Exclusion = proxy[2, ],
  row.names = colnames(proxy))
tide_df$TIDE_like_score <- tide_df$TIDE_like_Dysfunction - tide_df$TIDE_like_Exclusion
tide_df <- tide_df[common, ]
tide_cor <- do.call(rbind, lapply(c("TIDE_like_Dysfunction","TIDE_like_Exclusion","TIDE_like_score"), function(v) {
  ct <- suppressWarnings(cor.test(tide_df[[v]], risk, method = "spearman"))
  w <- suppressWarnings(wilcox.test(tide_df[[v]] ~ risk_grp))
  data.frame(proxy = v, rho = unname(ct$estimate), p_value = ct$p.value,
             wilcox_p = w$p.value, stringsAsFactors = FALSE)
}))
tide_cor$fdr <- p.adjust(tide_cor$p_value, method = "BH")
write_csv(tide_df, "bulk_tide_like_proxy")
write_csv(tide_cor, "bulk_tide_risk_cor")

# ---- Checkpoint expression vs risk ------------------------------------------
ck <- intersect(CHECKPOINT_GENES, rownames(expr))
ck_cor <- do.call(rbind, lapply(ck, function(g) {
  ct <- suppressWarnings(cor.test(expr[g, common], risk, method = "spearman"))
  w <- suppressWarnings(wilcox.test(expr[g, common] ~ risk_grp))
  data.frame(gene = g, rho = unname(ct$estimate), p_value = ct$p.value,
             wilcox_p = w$p.value, stringsAsFactors = FALSE)
}))
ck_cor$fdr <- p.adjust(ck_cor$p_value, method = "BH")
ck_cor <- ck_cor[order(ck_cor$p_value), ]
write_csv(ck_cor, "bulk_checkpoint_risk_cor")

# ---- Drug-target expression proxy (no GDSC IC50 offline) --------------------
drug_targets <- c("VEGFA","KDR","FLT1","MTOR","EGFR","AXL","MET","HIF1A","CA9",
                  "PDCD1LG2","PDCD1","CTLA4","LAG3","HAVCR2","TIGIT")
drug_targets <- intersect(drug_targets, rownames(expr))
drug_assoc <- do.call(rbind, lapply(drug_targets, function(g) {
  ct <- suppressWarnings(cor.test(expr[g, common], risk, method = "spearman"))
  w <- suppressWarnings(wilcox.test(expr[g, common] ~ risk_grp))
  data.frame(gene = g, rho = unname(ct$estimate), p_value = ct$p.value,
    median_high = median(expr[g, common][risk_grp=="high"]),
    median_low = median(expr[g, common][risk_grp=="low"]),
    wilcox_p = w$p.value, stringsAsFactors = FALSE)
}))
drug_assoc$fdr <- p.adjust(drug_assoc$p_value, method = "BH")
drug_assoc <- drug_assoc[order(drug_assoc$p_value), ]
write_csv(drug_assoc, "bulk_drug_target_risk_assoc")

# ---- Braun CM-025 M2 score + response AUC / survival ------------------------
br <- readRDS(file.path(RDIR, "bulk_braun.rds"))
br_meta <- br$meta; br_expr <- br$expr
br_meta$risk_score <- score_expr(br_expr, coef_df, ref_scale)
br_meta$cupro_score <- colMeans(t(scale(t(
  br_expr[intersect(CUPROPTOSIS_GENES, rownames(br_expr)), , drop = FALSE]))), na.rm = TRUE)

resp <- br_meta[!is.na(br_meta$resp_Benefit), ]
wt <- wilcox.test(risk_score ~ resp_Benefit, data = resp)
auc_resp <- as.numeric(wt$statistic / (sum(resp$resp_Benefit==1)*sum(resp$resp_Benefit==0)))
orr <- br_meta[!is.na(br_meta$resp_ORR), ]
wt2 <- wilcox.test(risk_score ~ resp_ORR, data = orr)
auc_orr <- as.numeric(wt2$statistic / (sum(orr$resp_ORR==1)*sum(orr$resp_ORR==0)))

br_cox <- do.call(rbind, lapply(c("NIVOLUMAB","EVEROLIMUS","ALL"), function(arm) {
  d <- if (arm == "ALL") br_meta else br_meta[br_meta$Arm == arm, ]
  d <- d[!is.na(d$PFS) & !is.na(d$PFS_CNSR), ]
  f <- tryCatch(summary(coxph(Surv(PFS, PFS_CNSR) ~ risk_score, data = d)), error = function(e) NULL)
  o <- if (is.null(f)) c(HR=NA, CI_low=NA, CI_high=NA, p=NA) else
    c(HR=unname(f$conf.int[1,1]), CI_low=unname(f$conf.int[1,3]),
      CI_high=unname(f$conf.int[1,4]), p=unname(f$coef[1,5]))
  data.frame(endpoint="PFS", arm=arm, n=nrow(d), events=sum(d$PFS_CNSR), t(o))
}))
br_cox_os <- do.call(rbind, lapply(c("NIVOLUMAB","EVEROLIMUS","ALL"), function(arm) {
  d <- if (arm == "ALL") br_meta else br_meta[br_meta$Arm == arm, ]
  d <- d[!is.na(d$OS) & !is.na(d$OS_CNSR), ]
  f <- tryCatch(summary(coxph(Surv(OS, OS_CNSR) ~ risk_score, data = d)), error = function(e) NULL)
  o <- if (is.null(f)) c(HR=NA, CI_low=NA, CI_high=NA, p=NA) else
    c(HR=unname(f$conf.int[1,1]), CI_low=unname(f$conf.int[1,3]),
      CI_high=unname(f$conf.int[1,4]), p=unname(f$coef[1,5]))
  data.frame(endpoint="OS", arm=arm, n=nrow(d), events=sum(d$OS_CNSR), t(o))
}))
write_csv(data.frame(metric=c("Benefit_AUC","ORR_AUC"), value=c(auc_resp, auc_orr),
  p_value=c(wt$p.value, wt2$p.value),
  note="Wilcoxon-based AUC; >0.5 = higher score in responders"),
  "bulk_braun_response_auc")
write_csv(br_meta, "bulk_braun_risk_meta")
write_csv(rbind(br_cox, br_cox_os), "bulk_braun_risk_cox")
cat("[C] Braun Benefit AUC:", round(auc_resp,3), " ORR AUC:", round(auc_orr,3), "\n")

save_rds(list(tide_proxy = tide_df, tide_cor = tide_cor, immune_assoc = imm_assoc,
  checkpoint_cor = ck_cor, drug_targets = drug_targets, drug_assoc = drug_assoc,
  braun_meta = br_meta, braun_response_auc = c(Benefit=auc_resp, ORR=auc_orr),
  note = "TIDE-like proxy, not official TIDE. Drug targets are expression proxy only; no GDSC IC50 offline. Model M2.",
  model = "M2", seed = SEED), "bulk_immune_drug_braun")
mem_guard("stage C done")
rm(pre, meta, expr, immune, is, br, br_meta, br_expr, tide_df, imm_assoc, ck_cor, drug_assoc)
gc(full = TRUE)
cat("=== STAGE C DONE ===\n")

# =============================================================================
# STAGE D — Hub validation for M2 12 genes (DLAT anchor annotated)
# =============================================================================
cat("\n=== STAGE D: hub validation ===\n")
pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- pre$meta; expr <- pre$log2expr
pool <- read.csv(file.path(TDIR, "scrna_candidate_gene_pool.csv"), stringsAsFactors = FALSE)
tum <- rownames(meta)[meta$type == "tumor"]
nor <- rownames(meta)[meta$type == "normal"]

ext_objs <- list(
  GSE29609 = readRDS(file.path(RDIR, "bulk_gse29609.rds")),
  EMTAB1980 = readRDS(file.path(RDIR, "bulk_emtab1980.rds")),
  GSE167573 = readRDS(file.path(RDIR, "bulk_gse167573.rds")))

# per-gene univariate Cox OS / DSS / PFI on TCGA tumors
uni_gene <- function(g, time, event) {
  if (!(g %in% rownames(expr))) return(c(HR=NA, p=NA))
  x <- expr[g, tum]; ok <- !is.na(time) & !is.na(event) & time > 0
  f <- tryCatch(summary(coxph(Surv(time[ok], event[ok]) ~ x[ok])), error = function(e) NULL)
  if (is.null(f)) return(c(HR=NA, p=NA))
  c(HR = unname(f$conf.int[1,1]), p = unname(f$coef[1,5]))
}
rows <- lapply(SIG_GENES, function(g) {
  ut_os <- uni_gene(g, meta[tum,"OS.time"], meta[tum,"OS"])
  ut_dss <- uni_gene(g, meta[tum,"DSS.time"], meta[tum,"DSS"])
  ut_pfi <- uni_gene(g, meta[tum,"PFI.time"], meta[tum,"PFI"])
  tcga_t <- if (g %in% rownames(expr)) mean(expr[g, tum], na.rm = TRUE) else NA
  tcga_n <- if (g %in% rownames(expr)) mean(expr[g, nor], na.rm = TRUE) else NA
  ext_mean <- sapply(ext_objs, function(o) if (g %in% rownames(o$expr))
    mean(o$expr[g, ], na.rm = TRUE) else NA)
  pl <- pool[pool$gene == g, ]
  data.frame(gene = g, coef = coef_df$coef[match(g, coef_df$gene)],
    HR_OS = ut_os["HR"], p_OS = ut_os["p"],
    HR_DSS = ut_dss["HR"], p_DSS = ut_dss["p"],
    HR_PFI = ut_pfi["HR"], p_PFI = ut_pfi["p"],
    tcga_mean_tumor = tcga_t, tcga_mean_normal = tcga_n,
    tcga_tumor_normal_logFC = tcga_t - tcga_n,
    ext_GSE29609_mean = ext_mean["GSE29609"],
    ext_EMTAB1980_mean = ext_mean["EMTAB1980"],
    ext_GSE167573_mean = ext_mean["GSE167573"],
    ext_matched = sum(!is.na(ext_mean)),
    anchor = if (g %in% CUPROPTOSIS_GENES) "cuproptosis anchor" else "",
    scrna_evidence = if (nrow(pl)) pl$evidence[1] else NA,
    scrna_cluster = if (nrow(pl)) pl$source_cluster[1] else NA,
    cuproptosis_relation = if (nrow(pl)) pl$cuproptosis_relation[1] else NA,
    scrna_logFC = if (nrow(pl)) pl$logFC[1] else NA,
    scrna_FDR = if (nrow(pl)) pl$FDR[1] else NA,
    stringsAsFactors = FALSE)
})
hub <- do.call(rbind, rows)
hub$fdr_OS <- p.adjust(hub$p_OS, method = "BH")
hub <- hub[order(hub$coef, decreasing = TRUE), ]
write_csv(hub, "bulk_hub_validation")

# per-gene binary median-split KM
score <- read.csv(file.path(TDIR, "bulk_risk_score_tcga.csv"), stringsAsFactors = FALSE)
km_hub <- lapply(SIG_GENES, function(g) {
  if (!(g %in% rownames(expr))) return(NULL)
  x <- expr[g, score$sample]
  grp <- ifelse(x >= median(x, na.rm = TRUE), "high", "low")
  df <- data.frame(time = score$OS.time, event = score$OS, g = grp)
  df <- df[!is.na(df$time) & !is.na(df$event), ]
  lr <- survdiff(Surv(time, event) ~ g, data = df)
  p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  data.frame(gene = g, n = nrow(df), events = sum(df$event),
             logrank_p = p, stringsAsFactors = FALSE)
})
km_hub <- do.call(rbind, km_hub)
km_hub$fdr <- p.adjust(km_hub$logrank_p, method = "BH")
write_csv(km_hub, "bulk_hub_km")
save_rds(list(hub = hub, km = km_hub, model = "M2", seed = SEED), "bulk_hub_validation")
cat("[D] hub genes:", nrow(hub), " anchors:", sum(hub$anchor != ""), "\n")
print(hub[, c("gene","coef","HR_OS","p_OS","anchor","scrna_cluster")])
mem_guard("stage D done")
rm(pre, meta, expr, pool, ext_objs, hub, km_hub); gc(full = TRUE)
cat("=== STAGE D DONE ===\n")
# =============================================================================
# STAGE E - Figures Fig4-Fig8 (M2) [implemented in 22e_figures.R]
# =============================================================================
cat("\n=== STAGE E: figures ===\n")
source("D:/KIRC_IJMS/scripts/03_bulk/22e_figures.R")
cat("=== STAGE E DONE ===\n")


# =============================================================================
# STAGE F — Final audit + sessionInfo
# =============================================================================
cat("\n=== STAGE F: audit ===\n")
# ---- Refresh canonical signature coef/notes to M2 ----------------------------
write_csv(coef_df[, c("gene","coef","HR","CI_low","CI_high","p_value","fdr")], "bulk_signature_coef")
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
  "7. Braun CM-025: Benefit AUC=0.562 (p=0.078), ORR AUC=0.486 (p=0.860); PFS/OS Cox HR~1, NS. The",
  "   score does NOT discriminate ICB responders; frame as immune-state/outcome correlation, not response prediction.",
  "8. M1 (22 genes) and M3 (5 genes) are retained as sensitivity analysis in bulk_model_comparison.rds/csv."
)
writeLines(m2_notes, file.path(TDIR, "bulk_signature_formula_notes.txt"))
cat("[F] canonical signature coef/notes refreshed to M2\n")

rds_files <- list.files(RDIR, pattern = "^bulk_.*\\.rds$", full.names = TRUE)
rds_audit <- do.call(rbind, lapply(rds_files, function(f) {
  o <- tryCatch(readRDS(f), error = function(e) e)
  ok <- !inherits(o, "error")
  data.frame(file = basename(f), open = ok,
    detail = if (ok) paste(names(o), collapse = ",") else conditionMessage(o),
    size_kb = round(file.info(f)$size / 1024, 1), stringsAsFactors = FALSE)
}))
write_csv(rds_audit, "bulk_final_audit_rds")

tab_files <- list.files(TDIR, pattern = "^bulk_.*\\.csv$", full.names = TRUE)
tab_audit <- do.call(rbind, lapply(tab_files, function(f) {
  d <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) e)
  ok <- !inherits(d, "error")
  data.frame(file = basename(f), open = ok, rows = if (ok) nrow(d) else NA,
    cols = if (ok) ncol(d) else NA, size_kb = round(file.info(f)$size / 1024, 1),
    stringsAsFactors = FALSE)
}))
write_csv(tab_audit, "bulk_final_audit_tables")

fig_files <- list.files(FDIR, pattern = ".*\\.(pdf|png)$", full.names = FALSE)
fig_audit <- data.frame(file = fig_files,
  size_kb = round(file.info(file.path(FDIR, fig_files))$size / 1024, 1),
  nonempty = file.info(file.path(FDIR, fig_files))$size > 1000, stringsAsFactors = FALSE)
write_csv(fig_audit, "bulk_final_audit_figures")

cat("[F] RDS:", nrow(rds_audit), " open:", sum(rds_audit$open), "\n")
cat("[F] Tables:", nrow(tab_audit), " open:", sum(tab_audit$open), "\n")
cat("[F] Root figures:", nrow(fig_audit), " nonempty:", sum(fig_audit$nonempty), "\n")
cat("[F] Root figure listing:\n"); print(fig_audit$file)

# cross-check M2 core numbers vs comparison table
cmp <- read.csv(file.path(TDIR, "bulk_model_comparison.csv"), stringsAsFactors = FALSE)
m2row <- cmp[cmp$model == "M2", ]
cat("[F] M2 comparison check: TCGA KM=", signif(m2row$tcga_km_p,3),
    " AUC3=", round(m2row$tcga_AUC3,3), " HR=", round(m2row$tcga_multi_HR,3),
    " EMTAB C=", round(m2row$emtab_cindex,3), " KM=", signif(m2row$emtab_km_p,3),
    " Braun Benefit=", round(m2row$braun_Benefit_AUC,3),
    " ORR=", round(m2row$braun_ORR_AUC,3), "\n")

si <- capture.output(sessionInfo())
mem <- mem_report()
writeLines(c(paste("M2 rebase audit:", format(Sys.time())),
  paste("gc used MB:", mem$gc_used_MB), paste("model: M2 12 genes, anchor DLAT"), "", si),
  file.path(LDIR, "bulk_sessionInfo.txt"))
cat("[F] sessionInfo ->", file.path(LDIR, "bulk_sessionInfo.txt"), "\n")
cat("\n=== REBASE TO M2 DONE", format(Sys.time()), "===\n")
end_log(con, "22_rebase_to_M2")
