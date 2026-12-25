# =============================================================================
# 03_immune_cox_universe.R
# Stage 4-5: immune infiltration baseline (ssGSEA/GSVA cell & functional
# scores; ESTIMATE-like stromal/immune marker scores; checkpoint expression)
# and TCGA univariate Cox candidate universe (OS / DSS / PFI).
# CIBERSORT offline unavailable -> ssGSEA marker substitute (recorded).
# ESTIMATE package unavailable -> reference-marker z-score substitute (recorded).
# Outputs: bulk_tcga_immune_scores.csv, bulk_tcga_checkpoint_expr.csv,
#          bulk_tcga_univariate_cox_*.csv, bulk_tcga_immune.rds
# =============================================================================
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("03_immune_cox_universe")

suppressPackageStartupMessages({ library(GSVA); library(survival); library(data.table) })

p <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- p$meta; expr <- p$log2expr
tum <- rownames(meta)[meta$type == "tumor"]

# ---- 1. Immune / functional marker sets (from reference_genes.csv) ----------
sets <- list(
  T_NK          = get_set("marker_T_NK"),
  CD8_effector = c("CD8A","CD8B","NKG7","GZMB","GZMK","PRF1","GNLY","KLRD1"),
  Treg          = TREG_GENES,
  TAM_M2        = TAM_M2,
  Myeloid       = get_set("marker_myeloid"),
  B_Plasma      = get_set("marker_B_plasma"),
  CAF           = CAF_GENES,
  Endothelial   = get_set("marker_endothelial"),
  Mast          = get_set("marker_mast"),
  Exhaustion    = CD8_EXH,
  Checkpoint    = CHECKPOINT_GENES,
  Cytolytic     = c("GZMB","PRF1","GZMA","NKG7","GNLY","GZMK","PRF1"),
  Cuproptosis   = CUPROPTOSIS_GENES
)
# keep only markers present in expression
sets <- lapply(sets, function(g) intersect(g, rownames(expr)))
cat("[1] marker set sizes:\n"); print(sapply(sets, length))

# ---- 2. ssGSEA / GSVA scores (all samples) -----------------------------------
gset_expr <- as.matrix(expr)
gset_expr <- gset_expr[!duplicated(rownames(gset_expr)), ]
ssgsea_par <- ssgseaParam(gset_expr, sets, minSize = 2, maxSize = 500)
gsva_res <- gsva(ssgsea_par, verbose = FALSE)
immune_scores <- as.data.frame(t(gsva_res))
colnames(immune_scores) <- paste0("ssGSEA_", colnames(immune_scores))

# ---- 3. ESTIMATE-like stromal / immune scores (marker z-score substitute) --
immune_markers <- unique(c(sets$T_NK, sets$CD8_effector, sets$Treg, sets$TAM_M2,
                           sets$Myeloid, sets$B_Plasma, sets$Mast))
stromal_markers <- unique(c(sets$CAF, sets$Endothelial))
z_mat <- t(scale(t(gset_expr)))
immune_scores$ESTIMATE_like_Immune <- colMeans(z_mat[intersect(immune_markers, rownames(z_mat)), , drop=FALSE], na.rm=TRUE)
immune_scores$ESTIMATE_like_Stromal <- colMeans(z_mat[intersect(stromal_markers, rownames(z_mat)), , drop=FALSE], na.rm=TRUE)
immune_scores$ESTIMATE_like_StromalImmune <- immune_scores$ESTIMATE_like_Immune + immune_scores$ESTIMATE_like_Stromal
immune_scores$type <- meta[rownames(immune_scores), "type"]
immune_scores$sample <- rownames(immune_scores)
write_csv(immune_scores, "bulk_tcga_immune_scores")

# ---- 4. Checkpoint raw expression (tumor) -----------------------------------
ck <- intersect(CHECKPOINT_GENES, rownames(expr))
ck_expr <- as.data.frame(t(expr[ck, tum, drop = FALSE]))
ck_expr$sample <- rownames(ck_expr)
write_csv(ck_expr, "bulk_tcga_checkpoint_expr")

# ---- 5. Univariate Cox candidate universe (tumor, expressed genes) ---------
m <- meta[tum, ]
os_ok <- !is.na(m$OS.time) & !is.na(m$OS) & m$OS.time > 0
cat("[5] tumor with OS:", sum(os_ok), " events:", sum(m$OS[os_ok] == 1), "\n")

expr_t <- expr[, tum]
mean_t <- rowMeans(expr_t)
cand_g <- rownames(expr_t)[mean_t > 0.5]
cat("  candidate genes (mean log2expr>0.5):", length(cand_g), "\n")

uni_cox <- function(time, event, genes, X) {
  ok <- !is.na(time) & !is.na(event) & time > 0
  time <- time[ok]; event <- event[ok]; X <- X[, ok, drop = FALSE]
  res <- lapply(genes, function(g) {
    fit <- tryCatch(coxph(Surv(time, event) ~ X[g, ], ties = "efron"),
                    error = function(e) NULL)
    if (is.null(fit)) return(c(HR=NA, CI_low=NA, CI_high=NA, p=NA, coef=NA))
    s <- summary(fit)
    c(HR = unname(s$conf.int[1,1]),
      CI_low = unname(s$conf.int[1,3]),
      CI_high = unname(s$conf.int[1,4]),
      p = unname(s$coef[1,5]),
      coef = unname(s$coef[1]))
  })
  res <- do.call(rbind, res)
  df <- data.frame(gene = genes, res, row.names = NULL)
  df$fdr <- p.adjust(df$p, method = "BH")
  df[order(df$p), ]
}

cox_os <- uni_cox(m$OS.time, m$OS, cand_g, expr_t)
colnames(cox_os) <- c("gene","HR_OS","CI_low_OS","CI_high_OS","p_OS","coef_OS","fdr_OS")
write_csv(cox_os, "bulk_tcga_univariate_cox_os")
cat("  OS univariable Cox: p<0.05:", sum(cox_os$p_OS < COX_P_CUTOFF, na.rm=TRUE),
    " fdr<0.05:", sum(cox_os$fdr_OS < 0.05, na.rm=TRUE), "\n")

cox_dss <- uni_cox(m$DSS.time, m$DSS, cand_g, expr_t)
colnames(cox_dss) <- c("gene","HR_DSS","CI_low_DSS","CI_high_DSS","p_DSS","coef_DSS","fdr_DSS")
write_csv(cox_dss, "bulk_tcga_univariate_cox_dss")

cox_pfi <- uni_cox(m$PFI.time, m$PFI, cand_g, expr_t)
colnames(cox_pfi) <- c("gene","HR_PFI","CI_low_PFI","CI_high_PFI","p_PFI","coef_PFI","fdr_PFI")
write_csv(cox_pfi, "bulk_tcga_univariate_cox_pfi")

save_rds(list(immune_scores = immune_scores, sets = sets,
              cox_os = cox_os, cox_dss = cox_dss, cox_pfi = cox_pfi,
              note = "CIBERSORT offline; ssGSEA substitute. ESTIMATE pkg unavailable; marker-z substitute.",
              seed = SEED), "bulk_tcga_immune")

cat("\nDONE 03.\n")
end_log(con, "03_immune_cox_universe")
