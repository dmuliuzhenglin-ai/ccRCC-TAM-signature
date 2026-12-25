# =============================================================================
# 19_model_eval_compare.R
# Same-pipeline evaluation of M1 (reused), M2, M3 on TCGA / E-MTAB-1980 /
# GSE29609 / GSE167573 (exploratory) / Braun. Writes bulk_model_comparison.csv.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_model_compare.R")
con <- start_log("19_model_eval_compare")
suppressPackageStartupMessages({ library(jsonlite); library(timeROC) })

pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
expr <- pre$log2expr; meta <- pre$meta

# ---- TCGA adjusted multivariable Cox setup -----------------------------------
tum <- rownames(meta)[meta$type == "tumor"]
mm <- meta[tum, ]; ok <- !is.na(mm$OS.time) & !is.na(mm$OS) & mm$OS.time > 0
mm <- mm[ok, ]
stage_num <- ifelse(grepl("Stage IV", mm$pathologic_stage), 4,
  ifelse(grepl("Stage III", mm$pathologic_stage), 3,
  ifelse(grepl("Stage II", mm$pathologic_stage), 2,
  ifelse(grepl("Stage I$", mm$pathologic_stage), 1, NA))))
grade_num <- ifelse(mm$neoplasm_histologic_grade == "G4", 4,
  ifelse(mm$neoplasm_histologic_grade == "G3", 3,
  ifelse(mm$neoplasm_histologic_grade == "G2", 2,
  ifelse(mm$neoplasm_histologic_grade == "G1", 1, NA))))
adj <- data.frame(age = suppressWarnings(as.numeric(mm$age_at_initial_pathologic_diagnosis)),
  male = as.integer(mm$gender == "MALE"), stage = stage_num, grade = grade_num)

tcga_eval <- function(coef_df, ref_scale) {
  risk <- score_expr(expr[, rownames(mm)], coef_df, ref_scale)
  df <- data.frame(risk_score = risk, OS.time = mm$OS.time, OS = mm$OS, adj)
  df <- df[complete.cases(df), ]
  lr <- survdiff(Surv(OS.time, OS) ~ I(risk_score >= median(risk_score)), data = df)
  km_p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  roc <- timeROC(df$OS.time, df$OS, df$risk_score, cause = 1,
                 times = c(365, 3*365, 5*365), iid = FALSE)
  mf <- coxph(Surv(OS.time, OS) ~ risk_score + age + male + stage + grade, data = df)
  ms <- summary(mf)
  list(km_p = km_p, AUC1 = roc$AUC[1], AUC3 = roc$AUC[2], AUC5 = roc$AUC[3],
       multi_HR = unname(ms$conf.int[1,1]), multi_p = unname(ms$coef[1,5]),
       n = nrow(df), events = sum(df$OS))
}

# ---- External objects --------------------------------------------------------
g2 <- readRDS(file.path(RDIR, "bulk_gse29609.rds"))
g3 <- readRDS(file.path(RDIR, "bulk_gse167573.rds"))
em_obj <- readRDS(file.path(RDIR, "bulk_emtab1980.rds"))
# EMTAB survival join (same as script 10)
pat <- fromJSON(file.path(LDIR, "cbp_utokyo_patient.json"))
wide <- data.table::dcast(as.data.table(pat), patientId ~ clinicalAttributeId, value.var = "value")
wide[, sample := gsub("_", "-", patientId)]
wide[, os_time := suppressWarnings(as.numeric(FOLLOW_UP_TIME_MONTHS))]
wide[, OS := ifelse(toupper(VITAL_STATUS) == "DECEASED", 1L, 0L)]
em_meta <- as.data.frame(wide[, .(sample, os_time, OS)])
rownames(em_meta) <- em_meta$sample
em_meta <- em_meta[colnames(em_obj$expr), , drop = FALSE]

br <- readRDS(file.path(RDIR, "bulk_braun.rds"))
braun_auc <- function(coef_df, ref_scale, col) {
  risk <- score_expr(br$expr, coef_df, ref_scale)
  d <- data.frame(risk = risk, y = br$meta[[col]])
  d <- d[!is.na(d$y) & !is.na(d$risk), ]
  if (length(unique(d$y)) < 2) return(c(AUC = NA, p = NA))
  wt <- wilcox.test(risk ~ y, data = d)
  auc <- unname(wt$statistic / (sum(d$y == 1) * sum(d$y == 0)))
  c(AUC = auc, p = wt$p.value)
}

models <- list(
  M1 = readRDS(file.path(RDIR, "bulk_signature.rds")),
  M2 = readRDS(file.path(RDIR, "bulk_signature_M2.rds")),
  M3 = readRDS(file.path(RDIR, "bulk_signature_M3.rds")))

rows <- lapply(names(models), function(nm) {
  m <- models[[nm]]; cf <- m$coef; rs <- m$ref_scale
  anchors <- intersect(CUPROPTOSIS_GENES, cf$gene)
  t <- tcga_eval(cf, rs)
  em <- eval_surv(em_obj$expr, em_meta, "os_time", "OS", cf, rs, "EMTAB1980")
  e2 <- eval_surv(g2$expr, g2$meta, "os_time", "death", cf, rs, "GSE29609")
  e3 <- eval_surv(g3$expr, g3$meta, "os_time", "os_status", cf, rs, "GSE167573")
  b_ben <- braun_auc(cf, rs, "resp_Benefit")
  b_orr <- braun_auc(cf, rs, "resp_ORR")
  data.frame(model = nm, n_genes = nrow(cf), n_anchors = length(anchors),
    anchor_list = paste(anchors, collapse = ";"),
    tcga_n = t$n, tcga_events = t$events, tcga_km_p = t$km_p,
    tcga_AUC1 = t$AUC1, tcga_AUC3 = t$AUC3, tcga_AUC5 = t$AUC5,
    tcga_multi_HR = t$multi_HR, tcga_multi_p = t$multi_p,
    emtab_n = em$n, emtab_events = em$events, emtab_cindex = em$c_index,
    emtab_AUC1 = em$AUC_1y, emtab_AUC3 = em$AUC_3y, emtab_AUC5 = em$AUC_5y,
    emtab_km_p = em$km_p,
    gse29609_n = e2$n, gse29609_HR = e2$HR, gse29609_direction = e2$direction,
    gse29609_AUC3 = e2$AUC_3y, gse29609_km_p = e2$km_p,
    gse167573_n = e3$n, gse167573_HR = e3$HR, gse167573_AUC3 = e3$AUC_3y,
    gse167573_note = "TFE3 exploratory, not ccRCC",
    braun_Benefit_AUC = b_ben["AUC"], braun_Benefit_p = b_ben["p"],
    braun_ORR_AUC = b_orr["AUC"], braun_ORR_p = b_orr["p"],
    stringsAsFactors = FALSE)
})
cmp <- do.call(rbind, rows)
write_csv(cmp, "bulk_model_comparison")
print(cmp)

save_rds(list(comparison = cmp, models = lapply(models, function(m)
  list(coef = m$coef, anchors = intersect(CUPROPTOSIS_GENES, m$coef$gene)))),
  "bulk_model_comparison")

clean(pre, g2, g3, em_obj, br); gc(full = TRUE)
cat("\nDONE 19.\n")
end_log(con, "19_model_eval_compare")
