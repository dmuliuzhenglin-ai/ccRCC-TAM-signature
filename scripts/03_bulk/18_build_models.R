# =============================================================================
# 18_build_models.R
# M2: biology-focused universe = (pool ∩ TCGA DEG) ∪ 12 cuproptosis anchors.
# M3: stability selection over the M1 533 universe, 200 bootstrap LASSO fits;
#     retain genes selected in >=60%; full-sample LASSO + multivariable Cox.
# M1 object is reused unchanged. Each model saved independently.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_model_compare.R")
con <- start_log("18_build_models")

pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
expr <- pre$log2expr
meta <- pre$meta
pool <- read.csv(file.path(TDIR, "scrna_candidate_gene_pool.csv"), stringsAsFactors = FALSE)
poolg <- unique(pool$gene)
deg <- read.csv(file.path(TDIR, "bulk_tcga_deg.csv"), stringsAsFactors = FALSE)
deg_sig <- unique(deg$gene[deg$sig_edgeR])
cox_os <- read.csv(file.path(TDIR, "bulk_tcga_univariate_cox_os.csv"), stringsAsFactors = FALSE)
univ <- unique(cox_os$gene[!is.na(cox_os$p_OS)])

# ---- M2 universe: pool ∩ DEG ∪ anchors --------------------------------------
deg_pool <- intersect(poolg, deg_sig)
u2 <- intersect(unique(c(deg_pool, CUPROPTOSIS_GENES)), univ)
cat("[M2] universe:", length(u2), " anchors:",
    paste(intersect(CUPROPTOSIS_GENES, u2), collapse = ","), "\n")
m2 <- build_model(u2, "M2", pre)
save_rds(m2, "bulk_signature_M2")
cat("[M2] genes:", nrow(m2$coef), " anchors retained:",
    intersect(CUPROPTOSIS_GENES, m2$coef$gene), "\n")

# ---- M3 stability selection --------------------------------------------------
m1 <- readRDS(file.path(RDIR, "bulk_signature.rds"))
u3 <- m1$candidates
cat("[M3] universe:", length(u3), "\n")

tum <- rownames(meta)[meta$type == "tumor"]
mm <- meta[tum, ]; ok <- !is.na(mm$OS.time) & !is.na(mm$OS) & mm$OS.time > 0
tum <- tum[ok]; mm <- mm[ok, ]
X <- expr[intersect(u3, rownames(expr)), tum, drop = FALSE]
Xz <- t(scale(t(X))); Xz[is.na(Xz)] <- 0

B <- 200
freq <- data.frame(gene = rownames(Xz), selected = 0, stringsAsFactors = FALSE)
set.seed(SEED)
for (b in seq_len(B)) {
  set.seed(SEED + b)
  idx <- sample(ncol(Xz), ncol(Xz), replace = TRUE)
  cv_b <- cv.glmnet(t(Xz[, idx]), Surv(mm$OS.time, mm$OS)[idx], family = "cox",
                    alpha = 1, nfolds = LASSO_FOLDS, standardize = FALSE)
  cf <- as.matrix(coef(cv_b, s = "lambda.min"))
  sel <- rownames(cf)[cf[, 1] != 0]
  freq$selected[freq$gene %in% sel] <- freq$selected[freq$gene %in% sel] + 1
  if (b %% 50 == 0) cat("  bootstrap", b, "/", B, "\n")
}
freq$freq <- freq$selected / B
freq <- freq[order(-freq$freq), ]
write_csv(freq, "bulk_M3_selection_frequency")
keep3 <- freq$gene[freq$freq >= 0.60]
cat("[M3] genes selected >=60%:", length(keep3), "\n")

# full-sample LASSO + Cox over retained genes
m3 <- build_model(keep3, "M3", pre)
# attach stability frequency
m3$selection_freq <- freq
save_rds(m3, "bulk_signature_M3")
cat("[M3] genes:", nrow(m3$coef), " anchors retained:",
    intersect(CUPROPTOSIS_GENES, m3$coef$gene), "\n")

clean(pre); gc(full = TRUE)
cat("\nDONE 18.\n")
end_log(con, "18_build_models")
