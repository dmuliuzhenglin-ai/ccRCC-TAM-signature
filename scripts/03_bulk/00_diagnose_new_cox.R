TDIR <- "D:/KIRC_IJMS/results/tables"
wgcna_mt <- read.csv(file.path(TDIR, "bulk_wgcna_module_trait.csv"), stringsAsFactors = FALSE)
wgcna <- read.csv(file.path(TDIR, "bulk_wgcna_modules.csv"), stringsAsFactors = FALSE)
cox_os <- read.csv(file.path(TDIR, "bulk_tcga_univariate_cox_os.csv"), stringsAsFactors = FALSE)
pool <- read.csv(file.path(TDIR, "scrna_candidate_gene_pool.csv"), stringsAsFactors = FALSE)
cand_cur <- read.csv(file.path(TDIR, "bulk_signature_candidates.csv"), stringsAsFactors = FALSE)

sig_mods <- setdiff(sub("^ME", "", unique(wgcna_mt$module[wgcna_mt$fdr < 0.1 &
             wgcna_mt$trait %in% c("OS_event", "cuproptosis_score")])), "grey")
wgcna_genes <- wgcna$gene[wgcna$module %in% sig_mods]
added <- setdiff(intersect(intersect(wgcna_genes, unique(pool$gene)),
                          cox_os$gene[!is.na(cox_os$p_OS)]), cand_cur$gene)

ac <- cox_os[cox_os$gene %in% added, c("gene", "p_OS", "HR_OS")]
cat("added genes with genome-wide univariable Cox p<0.05:", sum(ac$p_OS < 0.05), "\n")
cat("added genes with p<0.01:", sum(ac$p_OS < 0.01), "\n")
cat("median p of added genes:", median(ac$p_OS), "\n")
sig_add <- ac[ac$p_OS < 0.05, ]
sig_add <- sig_add[order(sig_add$p_OS), ]
print(sig_add)
