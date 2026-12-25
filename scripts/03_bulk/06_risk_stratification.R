# =============================================================================
# 06_risk_stratification.R
# Stage 7: TCGA risk stratification. Median cutpoint high/low; KM (log-rank)
# OS/DSS/PFI; timeROC 1/3/5y; univariate & multivariable Cox independence;
# nomogram + calibration + decision-curve analysis (DCA).
# Figures are rendered in 11_bulk_figures.R from the saved RDS.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("06_risk_stratification")
suppressPackageStartupMessages({
  library(survival); library(timeROC); library(rms); library(data.table)
})

sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
score <- read.csv(file.path(TDIR, "bulk_risk_score_tcga.csv"), stringsAsFactors = FALSE)
pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- pre$meta[score$sample, ]

score$risk_group <- ifelse(score$risk_score >= median(score$risk_score), "high", "low")
cat("[1] risk groups: high=", sum(score$risk_group=="high"),
    " low=", sum(score$risk_group=="low"), "\n")

# ---- KM log-rank -------------------------------------------------------------
km_one <- function(time, event, group, label) {
  df <- data.frame(time = time, event = event, group = group)
  df <- df[!is.na(df$time) & !is.na(df$event), ]
  fit <- survfit(Surv(time, event) ~ group, data = df)
  lr <- survdiff(Surv(time, event) ~ group, data = df)
  p <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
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

# ---- timeROC 1/3/5 year OS --------------------------------------------------
roc <- timeROC(score$OS.time, score$OS, score$risk_score,
               cause = 1, times = c(365, 3*365, 5*365), iid = TRUE)
roc_ci <- confint(roc)$CI_AUC / 100
roc_tab <- data.frame(
  year = c(1, 3, 5), AUC = as.numeric(roc$AUC),
  AUC_CI_low = as.numeric(roc_ci[, 1]),
  AUC_CI_high = as.numeric(roc_ci[, 2]))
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
cox_df <- data.frame(
  risk_score = score$risk_score,
  age = suppressWarnings(as.numeric(m$age_at_initial_pathologic_diagnosis)),
  male = as.integer(m$gender == "MALE"),
  stage = stage_num, grade = grade_num,
  OS.time = score$OS.time, OS = score$OS)
cox_df <- cox_df[complete.cases(cox_df[, c("risk_score","age","male","stage","grade")]), ]
cat("[2] independence Cox complete cases:", nrow(cox_df),
    " events:", sum(cox_df$OS), "\n")

uni <- lapply(c("risk_score","age","male","stage","grade"), function(v) {
  f <- as.formula(paste("Surv(OS.time, OS) ~", v))
  s <- summary(coxph(f, data = cox_df))
  data.frame(variable = v, HR = unname(s$conf.int[1,1]),
             CI_low = unname(s$conf.int[1,3]), CI_high = unname(s$conf.int[1,4]),
             p_value = unname(s$coef[1,5]))
})
uni <- do.call(rbind, uni)
multi_f <- Surv(OS.time, OS) ~ risk_score + age + male + stage + grade
multi <- summary(coxph(multi_f, data = cox_df))
multi_df <- data.frame(
  variable = rownames(multi$coefficients),
  HR = unname(multi$conf.int[, "exp(coef)"]),
  CI_low = unname(multi$conf.int[, "lower .95"]),
  CI_high = unname(multi$conf.int[, "upper .95"]),
  p_value = unname(multi$coefficients[, "Pr(>|z|)"]))
write_csv(uni, "bulk_risk_cox_univariate")
write_csv(multi_df, "bulk_risk_cox_multivariable")
print(multi_df)

# ---- Nomogram + calibration + DCA --------------------------------------------
dd <- datadist(cox_df); options(datadist = "dd")
cph <- cph(Surv(OS.time, OS) ~ risk_score + age + male + stage + grade,
           data = cox_df, x = TRUE, y = TRUE, surv = TRUE, time = 3*365)
surv_fun <- Survival(cph)
nom <- nomogram(cph, fun = list(function(x) surv_fun(3*365, x)),
                funlabel = "3-year OS probability")
cal <- calibrate(cph, cmethod = "KM", method = "boot", u = 3*365, m = 50, B = PERM_N)

# DCA: net benefit across threshold probabilities (risk-only model vs treat-all/none).
# Convert the Cox linear predictor to a 3-year predicted risk probability, then
# feed dcurves a survival DCA at the 1095-day landmark.
lp <- predict(cph, newdata = cox_df, type = "lp")
pred_surv_3y <- as.numeric(surv_fun(3*365, lp = lp))
cox_df$pred_risk_3y <- 1 - pred_surv_3y
dca <- tryCatch({
  library(dcurves)
  dca(Surv(OS.time, OS) ~ pred_risk_3y, data = cox_df, time = 3*365)
}, error = function(e) { cat("[DCA] failed:", conditionMessage(e), "\n"); NULL })

save_rds(list(score = score, km = km_tab, roc = roc_tab,
              cox_uni = uni, cox_multi = multi_df, nomogram = nom,
              calibration = cal, dca = dca, cox_df = cox_df, seed = SEED),
  "bulk_risk_stratification")

cat("\nDONE 06.\n")
clean(pre); gc(full = TRUE)
end_log(con, "06_risk_stratification")
