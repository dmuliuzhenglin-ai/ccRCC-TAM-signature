suppressPackageStartupMessages({library(survival); library(data.table)})
g <- readRDS("D:/KIRC_IJMS/results/rds/bulk_gse29609.rds")
pre <- readRDS("D:/KIRC_IJMS/results/rds/bulk_tcga_preprocess.rds")
sig <- readRDS("D:/KIRC_IJMS/results/rds/bulk_signature.rds")
coef_df <- sig$coef
e <- g$expr; mt <- g$meta

# ---- Bootstrap AUC CI in GSE29609 -------------------------------------------
sc <- fread("D:/KIRC_IJMS/results/tables/bulk_external_risk_gse29609.csv")
set.seed(20261224)
B <- 1000; n <- nrow(sc); aucs <- numeric(B)
auc_simple <- function(t, d, s, cut=36) {
  ok <- !is.na(t) & !is.na(d)
  # simple concordance-based proxy via survival::concordance
  survival::concordance(Surv(t[ok], d[ok]) ~ s[ok])$concordance
}
base_c <- auc_simple(sc$os_time, sc$OS, sc$risk_score)
for (b in seq_len(B)) {
  ix <- sample(seq_len(n), n, replace=TRUE)
  if (length(unique(sc$OS[ix])) < 2) { aucs[b] <- NA; next }
  aucs[b] <- tryCatch(auc_simple(sc$os_time[ix], sc$OS[ix], sc$risk_score[ix]),
                      error=function(z) NA)
}
cat("GSE29609 concordance (C-index):", round(base_c,3), "\n")
cat("Bootstrap 95% CI:", round(quantile(aucs, c(.025,.975), na.rm=TRUE),3), "\n\n")

# ---- Per-gene direction: TCGA multivariable coef vs GSE29609 univ Cox --------
dir_tab <- lapply(coef_df$gene, function(gn) {
  tcga_coef <- coef_df$coef[coef_df$gene==gn]
  if (!gn %in% rownames(e))
    return(data.frame(gene=gn, tcga_coef=tcga_coef, g29609_coef=NA, g29609_p=NA,
                      present=FALSE, direction_agree=NA))
  cx <- tryCatch(summary(coxph(Surv(os_time, death) ~ e[gn, rownames(mt)], data=mt)),
                 error=function(z) NULL)
  gc <- if (is.null(cx)) NA else cx$coef[1,1]
  gp <- if (is.null(cx)) NA else cx$coef[1,5]
  data.frame(gene=gn, tcga_coef=tcga_coef, g29609_coef=gc, g29609_p=gp,
             present=TRUE, direction_agree=sign(tcga_coef)==sign(gc))
})
dir_tab <- do.call(rbind, dir_tab)
print(dir_tab, row.names=FALSE)
fwrite(dir_tab, "D:/KIRC_IJMS/results/tables/bulk_diagnostic_gse29609_gene_direction.csv")
cat("\nGenes with concordant direction:", sum(dir_tab$direction_agree, na.rm=TRUE),
    "/", sum(dir_tab$present), "\n")
