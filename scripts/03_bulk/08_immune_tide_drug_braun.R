# =============================================================================
# 08_immune_tide_drug_braun.R
# Stage 9-10: immune infiltration / checkpoint / TIDE-like proxy associations
# with the risk score; GDSC drug-sensitivity proxy (target expression; no local
# GDSC training data -> predicted IC50 NOT available, limitation recorded);
# Braun CM-025 risk/benefit association.
# NOTE: TIDE web tool unavailable offline; the proxy uses public reference marker
# sets and is explicitly NOT the official TIDE score.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("08_immune_tide_drug_braun")
suppressPackageStartupMessages({
  library(survival); library(timeROC); library(GSVA); library(data.table)
})

pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- pre$meta; expr <- pre$log2expr
immune <- readRDS(file.path(RDIR, "bulk_tcga_immune.rds"))
tum <- rownames(meta)[meta$type == "tumor"]

score <- read.csv(file.path(TDIR, "bulk_risk_score_tcga.csv"), stringsAsFactors = FALSE)
rownames(score) <- score$sample
common <- intersect(tum, rownames(score))
risk <- score[common, "risk_score"]
risk_grp <- ifelse(risk >= median(risk), "high", "low")
cat("[1] TCGA tumor with risk score:", length(common), "\n")

# ---- 1. Immune infiltration scores vs risk -----------------------------------
is <- immune$immune_scores[common, ]
score_cols <- setdiff(colnames(is), c("type", "sample"))
imm_assoc <- do.call(rbind, lapply(score_cols, function(v) {
  ct <- suppressWarnings(cor.test(is[[v]], risk, method = "spearman"))
  w <- suppressWarnings(wilcox.test(is[[v]] ~ risk_grp))
  hi <- is[[v]][risk_grp == "high"]; lo <- is[[v]][risk_grp == "low"]
  data.frame(feature = v, rho = unname(ct$estimate), p_value = ct$p.value,
             median_high = median(hi, na.rm = TRUE),
             median_low = median(lo, na.rm = TRUE),
             wilcox_p = w$p.value, stringsAsFactors = FALSE)
}))
imm_assoc$fdr <- p.adjust(imm_assoc$p_value, method = "BH")
imm_assoc <- imm_assoc[order(imm_assoc$p_value), ]
write_csv(imm_assoc, "bulk_immune_risk_assoc")

# ---- 2. TIDE-like proxy ------------------------------------------------------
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
tide_cor <- do.call(rbind, lapply(c("TIDE_like_Dysfunction", "TIDE_like_Exclusion", "TIDE_like_score"), function(v) {
  ct <- suppressWarnings(cor.test(tide_df[[v]], risk, method = "spearman"))
  w <- suppressWarnings(wilcox.test(tide_df[[v]] ~ risk_grp))
  data.frame(proxy = v, rho = unname(ct$estimate), p_value = ct$p.value,
             wilcox_p = w$p.value, stringsAsFactors = FALSE)
}))
tide_cor$fdr <- p.adjust(tide_cor$p_value, method = "BH")
write_csv(tide_df, "bulk_tide_like_proxy")
write_csv(tide_cor, "bulk_tide_risk_cor")
cat("[2] TIDE-like proxy: dysfunction genes", length(dysfunction_genes),
    " exclusion genes", length(exclusion_genes), "\n")

# ---- 3. Checkpoint expression vs risk ---------------------------------------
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

# ---- 4. Drug-target expression proxy (no GDSC IC50 locally) -----------------
# Limitation recorded: no local GDSC expression/IC50 training matrix and
# oncoPredict/pRRophetic are not installed offline; predicted IC50 cannot be
# computed. Below is target-expression descriptive association only.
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
cat("[4] drug-target proxy saved for", length(drug_targets),
    "targets; GDSC predicted IC50 unavailable offline (recorded limitation).\n")

# ---- 5. Braun CM-025 association --------------------------------------------
br <- readRDS(file.path(RDIR, "bulk_braun.rds"))
br_meta <- br$meta; br_expr <- br$expr
sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
coef_df <- sig$coef
g <- intersect(coef_df$gene, rownames(br_expr))
rs <- sig$ref_scale[g, ]
Xz <- sweep(br_expr[g, , drop = FALSE], 1, rs$mean, "-")
sd_ok <- ifelse(is.na(rs$sd) | rs$sd == 0, 1, rs$sd)
Xz <- sweep(Xz, 1, sd_ok, "/"); Xz[is.na(Xz)] <- 0
br_meta$risk_score <- as.numeric(t(coef_df$coef[match(g, coef_df$gene)]) %*% Xz)
br_meta$cupro_score <- colMeans(t(scale(t(
  br_expr[intersect(CUPROPTOSIS_GENES, rownames(br_expr)), , drop = FALSE]))), na.rm = TRUE)

resp <- br_meta[!is.na(br_meta$resp_Benefit), ]
wt <- wilcox.test(risk_score ~ resp_Benefit, data = resp)
auc_resp <- as.numeric(wt$statistic / (sum(resp$resp_Benefit == 1) * sum(resp$resp_Benefit == 0)))
orr <- br_meta[!is.na(br_meta$resp_ORR), ]
wt2 <- wilcox.test(risk_score ~ resp_ORR, data = orr)
auc_orr <- as.numeric(wt2$statistic / (sum(orr$resp_ORR == 1) * sum(orr$resp_ORR == 0)))

br_cox <- do.call(rbind, lapply(c("NIVOLUMAB","EVEROLIMUS","ALL"), function(arm) {
  d <- if (arm == "ALL") br_meta else br_meta[br_meta$Arm == arm, ]
  d <- d[!is.na(d$PFS) & !is.na(d$PFS_CNSR), ]
  f <- tryCatch(summary(coxph(Surv(PFS, PFS_CNSR) ~ risk_score, data = d)),
                error = function(e) NULL)
  o <- if (is.null(f)) c(HR=NA, CI_low=NA, CI_high=NA, p=NA) else
    c(HR=unname(f$conf.int[1,1]), CI_low=unname(f$conf.int[1,3]),
      CI_high=unname(f$conf.int[1,4]), p=unname(f$coef[1,5]))
  data.frame(endpoint="PFS", arm=arm, n=nrow(d), events=sum(d$PFS_CNSR), t(o))
}))
br_cox_os <- do.call(rbind, lapply(c("NIVOLUMAB","EVEROLIMUS","ALL"), function(arm) {
  d <- if (arm == "ALL") br_meta else br_meta[br_meta$Arm == arm, ]
  d <- d[!is.na(d$OS) & !is.na(d$OS_CNSR), ]
  f <- tryCatch(summary(coxph(Surv(OS, OS_CNSR) ~ risk_score, data = d)),
                error = function(e) NULL)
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
cat("[5] Braun Benefit AUC:", round(auc_resp, 3), " ORR AUC:", round(auc_orr, 3), "\n")

save_rds(list(tide_proxy = tide_df, tide_cor = tide_cor,
              immune_assoc = imm_assoc, checkpoint_cor = ck_cor,
              drug_targets = drug_targets, drug_assoc = drug_assoc,
              braun_meta = br_meta, braun_response_auc = c(Benefit=auc_resp, ORR=auc_orr),
              note = "TIDE-like proxy, not official TIDE. Drug targets are expression proxy only; no GDSC IC50 offline.",
              seed = SEED), "bulk_immune_drug_braun")

cat("\nDONE 08.\n")
clean(pre); gc(full = TRUE)
end_log(con, "08_immune_tide_drug_braun")
