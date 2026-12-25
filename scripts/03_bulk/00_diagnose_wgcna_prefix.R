# Diagnose impact of the ME-prefix mismatch before changing anything.
TDIR <- "D:/KIRC_IJMS/results/tables"
wgcna_mt <- read.csv(file.path(TDIR, "bulk_wgcna_module_trait.csv"), stringsAsFactors = FALSE)
wgcna <- read.csv(file.path(TDIR, "bulk_wgcna_modules.csv"), stringsAsFactors = FALSE)
cox_os <- read.csv(file.path(TDIR, "bulk_tcga_univariate_cox_os.csv"), stringsAsFactors = FALSE)
pool <- read.csv(file.path(TDIR, "scrna_candidate_gene_pool.csv"), stringsAsFactors = FALSE)
cand_cur <- read.csv(file.path(TDIR, "bulk_signature_candidates.csv"), stringsAsFactors = FALSE)

# corrected significant modules (strip ME prefix, drop grey)
sig_mods <- unique(wgcna_mt$module[wgcna_mt$fdr < 0.1 &
                                   wgcna_mt$trait %in% c("OS_event", "cuproptosis_score")])
sig_mods <- sub("^ME", "", sig_mods)
sig_mods <- setdiff(sig_mods, "grey")
cat("corrected sig modules:", paste(sig_mods, collapse = ", "), "\n")

wgcna_genes <- wgcna$gene[wgcna$module %in% sig_mods]
cat("genes in sig modules:", length(wgcna_genes), "\n")

pool_genes <- unique(pool$gene)
new_from_wgcna <- intersect(intersect(wgcna_genes, pool_genes),
                            cox_os$gene[!is.na(cox_os$p_OS)])
cat("pool & wgcna & cox universe:", length(new_from_wgcna), "\n")

added <- setdiff(new_from_wgcna, cand_cur$gene)
cat("NEW candidates that fixing the bug would add:", length(added), "\n")
if (length(added) > 0) print(added)
