source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
pool <- read.csv(file.path(TDIR, "scrna_candidate_gene_pool.csv"), stringsAsFactors = FALSE)
poolg <- unique(pool$gene)
deg <- read.csv(file.path(TDIR, "bulk_tcga_deg.csv"), stringsAsFactors = FALSE)
cat("DEG cols:", paste(colnames(deg), collapse = ","), "\n")
deg_sig <- deg$gene[deg$sig_edgeR]
mods <- read.csv(file.path(TDIR, "bulk_wgcna_modules.csv"), stringsAsFactors = FALSE)
mt <- read.csv(file.path(TDIR, "bulk_wgcna_module_trait.csv"), stringsAsFactors = FALSE)
sm <- setdiff(sub("^ME", "", unique(mt$module[mt$fdr < 0.1 &
  mt$trait %in% c("OS_event", "DSS_event", "PFI_event", "cuproptosis_score")])), "grey")
wg <- mods$gene[mods$module %in% sm]
ev <- unique(c(deg_sig, wg, CUPROPTOSIS_GENES))
cand <- intersect(poolg, ev)
cox <- read.csv(file.path(TDIR, "bulk_tcga_univariate_cox_os.csv"), stringsAsFactors = FALSE)
cc <- cox[cox$gene %in% cand, ]
cat("candidates:", length(cand), " in cox table:", nrow(cc), "\n")
cat("p<0.05:", sum(cc$p_OS < 0.05, na.rm = TRUE), "\n")
cat("FDR<0.05:", sum(cc$fdr_OS < 0.05, na.rm = TRUE), "\n")
print(head(cc[order(cc$p_OS), c("gene", "HR_OS", "p_OS", "fdr_OS")], 20))
