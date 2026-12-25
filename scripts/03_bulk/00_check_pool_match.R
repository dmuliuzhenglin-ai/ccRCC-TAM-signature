source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
p <- read.csv(file.path(TDIR, "scrna_candidate_gene_pool.csv"), stringsAsFactors = FALSE)
sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
h <- sig$coef$gene
cat("pool n:", nrow(p), " unique:", length(unique(p$gene)), "\n")
cat("hub in pool:", sum(h %in% p$gene), "/", length(h), "\n")
cat("hub head:", paste(head(h), collapse = ","), "\n")
cat("pool gene head:", paste(head(p$gene), collapse = ","), "\n")
mm <- p[p$gene %in% h, ]
print(mm[, c("gene","evidence","source_cluster","logFC","FDR","cuproptosis_relation")], row.names = FALSE)
cat("\npool source_cluster values:\n"); print(table(p$source_cluster, useNA = "ifany"))
