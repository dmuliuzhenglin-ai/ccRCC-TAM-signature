# =============================================================================
# 05_signature_build.R
# Rebuild signature from the NEW scRNA candidate pool (1385 genes).
# Pipeline: pool ∩ (TCGA DEG ∪ WGCNA sig-module genes ∪ cuproptosis anchors)
#           ∩ TCGA Cox universe -> univariate Cox (OS primary; DSS/PFI attached)
#           -> LASSO Cox (cv.glmnet, 5-fold, fixed seed) -> multivariable Cox
#           -> fixed risk-score formula and coefficients.
# GATE: scrna_candidate_gene_pool.csv is READ-ONLY (written by scRNA agent).
# Outputs: bulk_signature_coef.csv, bulk_risk_score_tcga.csv, bulk_signature.rds,
#          bulk_signature_candidates.csv, bulk_signature_univariate_cox.csv,
#          bulk_intersection_counts.csv (refresh).
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("05_signature_build")
suppressPackageStartupMessages({
  library(survival); library(glmnet); library(data.table)
})

# ---- Thresholds (declared, no magic numbers) ---------------------------------
UNI_FDR_CUTOFF <- 0.05     # univariate Cox retention gate (BH, within candidate set)
LASSO_FOLDS    <- LASSO_FOLDS
SCORE_TIME     <- "OS"

# ---- Load bulk objects --------------------------------------------------------
pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- pre$meta; expr <- pre$log2expr
deg <- read.csv(file.path(TDIR, "bulk_tcga_deg.csv"), stringsAsFactors = FALSE)
mods <- read.csv(file.path(TDIR, "bulk_wgcna_modules.csv"), stringsAsFactors = FALSE)
mt <- read.csv(file.path(TDIR, "bulk_wgcna_module_trait.csv"), stringsAsFactors = FALSE)
cox_os_tab <- read.csv(file.path(TDIR, "bulk_tcga_univariate_cox_os.csv"),
                       stringsAsFactors = FALSE)

# ---- Read scRNA pool (read-only) ---------------------------------------------
pool <- fread(file.path(TDIR, "scrna_candidate_gene_pool.csv"), data.table = FALSE)
gcol <- intersect(c("gene", "Gene", "symbol", "Symbol"), colnames(pool))[1]
pool_genes <- unique(trimws(pool[[gcol]]))
cat("[1] scRNA pool genes:", length(pool_genes), "\n")

# ---- Evidence layers ----------------------------------------------------------
deg_sig <- unique(deg$gene[deg$sig_edgeR])
deg_up  <- unique(deg$gene[deg$sig_edgeR & deg$log2FC_edgeR > 0])
deg_dn  <- unique(deg$gene[deg$sig_edgeR & deg$log2FC_edgeR < 0])
sig_mods <- setdiff(sub("^ME", "", unique(mt$module[mt$fdr < 0.1 &
  mt$trait %in% c("OS_event", "DSS_event", "PFI_event", "cuproptosis_score")])), "grey")
wgcna_sig_genes <- unique(mods$gene[mods$module %in% sig_mods])
cox_univ <- unique(cox_os_tab$gene[!is.na(cox_os_tab$p_OS)])

expr_genes <- rownames(expr)
layers <- list(
  pool_all = pool_genes,
  pool_in_TCGA_expr = intersect(pool_genes, expr_genes),
  pool_intersect_DEG_sig = intersect(pool_genes, deg_sig),
  pool_intersect_DEG_up = intersect(pool_genes, deg_up),
  pool_intersect_DEG_down = intersect(pool_genes, deg_dn),
  pool_intersect_WGCNA_sig = intersect(pool_genes, wgcna_sig_genes),
  pool_intersect_cuproptosis = intersect(pool_genes, CUPROPTOSIS_GENES),
  evidence_DEG_WGCNA_cuproptosis = intersect(pool_genes,
    unique(c(deg_sig, wgcna_sig_genes, CUPROPTOSIS_GENES)))
)
evidence <- unique(c(deg_sig, wgcna_sig_genes, CUPROPTOSIS_GENES))
cand <- intersect(pool_genes, evidence)
cand <- intersect(cand, cox_univ)
layers$after_Cox_universe <- cand

ic <- data.frame(step = names(layers), n_genes = sapply(layers, length),
                 stringsAsFactors = FALSE)
ic$basis <- c(
  "scRNA candidate pool (read-only)",
  "pool genes measurable in TCGA log2expr",
  "pool ∩ TCGA tumor-vs-normal DEG (|log2FC|>=0.5, FDR<0.05, edgeR)",
  "pool ∩ DEG up-regulated",
  "pool ∩ DEG down-regulated",
  "pool ∩ WGCNA modules significant (FDR<0.1) for OS/DSS/PFI/cuproptosis",
  "pool ∩ 12 cuproptosis anchor genes",
  "pool ∩ (DEG ∪ WGCNA-sig ∪ cuproptosis anchors)",
  "previous step ∩ TCGA OS Cox universe (non-NA p)")
write_csv(ic, "bulk_intersection_counts")
cat("[2] candidate after evidence + Cox universe:", length(cand), "\n")
write_csv(data.frame(gene = cand,
  source = "pool ∩ (DEG ∪ WGCNA-sig ∪ cuproptosis) ∩ Cox universe"),
  "bulk_signature_candidates")

# ---- TCGA tumor survival cohort -----------------------------------------------
tum <- rownames(meta)[meta$type == "tumor"]
m <- meta[tum, ]
ok <- !is.na(m$OS.time) & !is.na(m$OS) & m$OS.time > 0
tum <- tum[ok]; m <- m[ok, ]
X <- expr[cand, tum, drop = FALSE]
cat("[3] modeling cohort:", nrow(m), "samples;", nrow(X), "genes;",
    "OS events:", sum(m$OS == 1), "\n")

# ---- Univariate Cox (OS primary; DSS/PFI attached) ----------------------------
uni_one <- function(time, event, X) {
  ok <- !is.na(time) & !is.na(event) & time > 0
  time <- time[ok]; event <- event[ok]; X <- X[, ok, drop = FALSE]
  res <- lapply(rownames(X), function(g) {
    fit <- tryCatch(coxph(Surv(time, event) ~ X[g, ], ties = "efron"),
                    error = function(e) NULL)
    if (is.null(fit)) return(c(HR=NA, CI_low=NA, CI_high=NA, p=NA, coef=NA))
    s <- summary(fit)
    c(HR = unname(s$conf.int[1,1]), CI_low = unname(s$conf.int[1,3]),
      CI_high = unname(s$conf.int[1,4]), p = unname(s$coef[1,5]),
      coef = unname(s$coef[1]))
  })
  res <- as.data.frame(do.call(rbind, res)); res$gene <- rownames(X)
  res$fdr <- p.adjust(res$p, method = "BH")
  res[order(res$p), ]
}

cox_os <- uni_one(m$OS.time, m$OS, X)
colnames(cox_os) <- c("HR_OS", "CI_low_OS", "CI_high_OS", "p_OS", "coef_OS", "gene", "fdr_OS")
cox_dss <- uni_one(m$DSS.time, m$DSS, X)
colnames(cox_dss) <- c("HR_DSS", "CI_low_DSS", "CI_high_DSS", "p_DSS", "coef_DSS", "gene", "fdr_DSS")
cox_pfi <- uni_one(m$PFI.time, m$PFI, X)
colnames(cox_pfi) <- c("HR_PFI", "CI_low_PFI", "CI_high_PFI", "p_PFI", "coef_PFI", "gene", "fdr_PFI")

uni <- Reduce(function(a, b) merge(a, b, by = "gene", all.x = TRUE),
              list(cox_os, cox_dss[, c("gene","HR_DSS","p_DSS","fdr_DSS")],
                   cox_pfi[, c("gene","HR_PFI","p_PFI","fdr_PFI")]))
write_csv(uni, "bulk_signature_univariate_cox")

cox_keep <- uni$gene[!is.na(uni$p_OS) & uni$fdr_OS < UNI_FDR_CUTOFF]
cat("[3a] univariate Cox OS FDR<0.05:", length(cox_keep),
    " (raw p<0.05:", sum(uni$p_OS < 0.05, na.rm = TRUE), ")\n")
if (length(cox_keep) < 2) {
  cat("[WARN] fewer than 2 genes at FDR<0.05; relaxing gate to raw p<0.05 and recording.\n")
  cox_keep <- uni$gene[!is.na(uni$p_OS) & uni$p_OS < COX_P_CUTOFF]
}

# ---- LASSO Cox (cv.glmnet, fixed seed) ---------------------------------------
Xz <- t(scale(t(X[cox_keep, , drop = FALSE])))
Xz[is.na(Xz)] <- 0
set.seed(SEED)
cv <- cv.glmnet(t(Xz), Surv(m$OS.time, m$OS), family = "cox",
                alpha = 1, nfolds = LASSO_FOLDS, seed = SEED, standardize = FALSE)
lasso_coef <- as.matrix(coef(cv, s = "lambda.min"))
lasso_genes <- rownames(lasso_coef)[lasso_coef[, 1] != 0]
cat("[3b] LASSO selected (lambda.min):", length(lasso_genes), "\n")
if (length(lasso_genes) < 1) {
  cat("[WARN] LASSO kept no genes at lambda.min; relaxing to lambda.1se.\n")
  lasso_coef <- as.matrix(coef(cv, s = "lambda.1se"))
  lasso_genes <- rownames(lasso_coef)[lasso_coef[, 1] != 0]
}

# ---- Multivariable Cox -> fixed coefficients -----------------------------------
mg <- data.frame(t(Xz[lasso_genes, , drop = FALSE]), check.names = FALSE)
mg$OS.time <- m$OS.time; mg$OS <- m$OS
gene_formula <- paste(lasso_genes, collapse = " + ")
multi <- coxph(as.formula(paste("Surv(OS.time, OS) ~", gene_formula)),
               data = mg, ties = "efron")
ms <- summary(multi)
coef_df <- data.frame(
  gene = rownames(ms$coefficients),
  coef = unname(ms$coefficients[, "coef"]),
  HR = unname(ms$conf.int[, "exp(coef)"]),
  CI_low = unname(ms$conf.int[, "lower .95"]),
  CI_high = unname(ms$conf.int[, "upper .95"]),
  p_value = unname(ms$coefficients[, "Pr(>|z|)"]),
  stringsAsFactors = FALSE)
coef_df$fdr <- p.adjust(coef_df$p_value, method = "BH")
coef_df <- coef_df[order(coef_df$coef, decreasing = TRUE), ]
write_csv(coef_df, "bulk_signature_coef")

# ---- Reference scaling (TCGA tumor mean/sd; applied to external cohorts) ------
ref_scale <- data.frame(gene = rownames(X),
  mean = rowMeans(expr[rownames(X), tum, drop = FALSE]),
  sd = apply(expr[rownames(X), tum, drop = FALSE], 1, sd),
  row.names = rownames(X))

# ---- Risk score on TCGA (gene-wise z within modeling cohort, fixed coefs) ----
risk <- as.numeric(t(coef_df$coef) %*% Xz[coef_df$gene, , drop = FALSE])
score_df <- data.frame(sample = tum, risk_score = risk,
  OS.time = m$OS.time, OS = m$OS,
  DSS.time = m$DSS.time, DSS = m$DSS,
  PFI.time = m$PFI.time, PFI = m$PFI, row.names = tum)
write_csv(score_df, "bulk_risk_score_tcga")

save_rds(list(coef = coef_df, ref_scale = ref_scale, cv = cv,
              candidates = cand, lasso_genes = lasso_genes,
              univariate = uni, layers = lapply(layers, length),
              gate_fdr = UNI_FDR_CUTOFF,
              n_samples = nrow(m), n_events = sum(m$OS == 1), seed = SEED),
  "bulk_signature")

cat("\nDONE 05. signature genes:", paste(coef_df$gene, collapse = ", "), "\n")
cat("Risk formula: risk_score = sum(coef_i * z_i), z_i = (expr_i - mean_TCGA_i)/sd_TCGA_i\n")
clean(pre); gc(full = TRUE)
end_log(con, "05_signature_build")
