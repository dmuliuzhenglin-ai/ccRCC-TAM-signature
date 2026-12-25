# =============================================================================
# 09_hub_validation.R
# Hub gene multi-dimensional validation for the final signature genes:
# TCGA tumor-normal expression, univariate Cox OS/DSS/PFI, external mean
# availability/direction, scRNA localization (read-only pool/annotation),
# immune/risk correlation. scRNA objects are read-only.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("09_hub_validation")
suppressPackageStartupMessages({ library(survival); library(data.table) })

sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
coef_df <- sig$coef
uni <- sig$univariate
pre <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
expr <- pre$log2expr; meta <- pre$meta
pool <- read.csv(file.path(TDIR, "scrna_candidate_gene_pool.csv"), stringsAsFactors = FALSE)

tum <- rownames(meta)[meta$type == "tumor"]
nor <- rownames(meta)[meta$type == "normal"]

# External expression objects
ext_objs <- list(
  GSE29609 = readRDS(file.path(RDIR, "bulk_gse29609.rds")),
  EMTAB1980 = readRDS(file.path(RDIR, "bulk_emtab1980.rds")),
  GSE167573 = readRDS(file.path(RDIR, "bulk_gse167573.rds")))

rows <- lapply(coef_df$gene, function(g) {
  ut <- uni[uni$gene == g, ]
  tcga_t <- if (g %in% rownames(expr)) mean(expr[g, tum], na.rm = TRUE) else NA
  tcga_n <- if (g %in% rownames(expr)) mean(expr[g, nor], na.rm = TRUE) else NA
  ext_mean <- sapply(ext_objs, function(o) if (g %in% rownames(o$expr))
    mean(o$expr[g, ], na.rm = TRUE) else NA)
  pl <- pool[pool$gene == g, ]
  data.frame(gene = g,
    coef = coef_df$coef[match(g, coef_df$gene)],
    HR_OS = if (nrow(ut)) ut$HR_OS else NA,
    p_OS = if (nrow(ut)) ut$p_OS else NA,
    fdr_OS = if (nrow(ut)) ut$fdr_OS else NA,
    HR_DSS = if (nrow(ut)) ut$HR_DSS else NA,
    p_DSS = if (nrow(ut)) ut$p_DSS else NA,
    HR_PFI = if (nrow(ut)) ut$HR_PFI else NA,
    p_PFI = if (nrow(ut)) ut$p_PFI else NA,
    tcga_mean_tumor = tcga_t, tcga_mean_normal = tcga_n,
    tcga_tumor_normal_logFC = tcga_t - tcga_n,
    ext_GSE29609_mean = ext_mean["GSE29609"],
    ext_EMTAB1980_mean = ext_mean["EMTAB1980"],
    ext_GSE167573_mean = ext_mean["GSE167573"],
    ext_matched = sum(!is.na(ext_mean)),
    scrna_evidence = if (nrow(pl)) pl$evidence[1] else NA,
    scrna_cluster = if (nrow(pl)) pl$source_cluster[1] else NA,
    cuproptosis_relation = if (nrow(pl)) pl$cuproptosis_relation[1] else NA,
    scrna_logFC = if (nrow(pl)) pl$logFC[1] else NA,
    scrna_FDR = if (nrow(pl)) pl$FDR[1] else NA,
    stringsAsFactors = FALSE)
})
hub <- do.call(rbind, rows)
hub <- hub[order(hub$coef, decreasing = TRUE), ]
write_csv(hub, "bulk_hub_validation")

# ---- Per-gene TCGA survival KM for hub genes (binary median split) -----------
score <- read.csv(file.path(TDIR, "bulk_risk_score_tcga.csv"), stringsAsFactors = FALSE)
km_hub <- lapply(coef_df$gene, function(g) {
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

cat("[hub] genes:", nrow(hub),
    " external-matched >=2 cohorts:", sum(hub$ext_matched >= 2), "\n")
print(hub[, c("gene","coef","HR_OS","p_OS","fdr_OS","scrna_cluster","cuproptosis_relation")])

save_rds(list(hub = hub, km = km_hub, seed = SEED), "bulk_hub_validation")
cat("\nDONE 09.\n")
clean(pre); gc(full = TRUE)
end_log(con, "09_hub_validation")
