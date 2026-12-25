suppressPackageStartupMessages({library(data.table)})
g <- readRDS("D:/KIRC_IJMS/results/rds/bulk_gse29609.rds")
cat("names:", paste(names(g), collapse=", "), "\n")
e <- g$expr
cat("expr dim:", nrow(e), "genes x", ncol(e), "samples\n")
cat("expr range:", range(e, na.rm=TRUE), "\n")
cat("expr quantiles:\n"); print(quantile(e, c(0,.01,.5,.99,1), na.rm=TRUE))
cat("\nmeta cols:", paste(colnames(g$meta), collapse=", "), "\n")
print(head(g$meta))
cat("\nevent table:\n"); print(table(g$meta$death, useNA="ifany"))
cat("os_time summary:\n"); print(summary(g$meta$os_time))
sig <- readRDS("D:/KIRC_IJMS/results/rds/bulk_signature.rds")$coef$gene
cat("\nsignature genes present:", intersect(sig, rownames(e)), "\n")
cat("MISSING:", setdiff(sig, rownames(e)), "\n")
# per-gene variance in this cohort
cat("\nper-gene sd of signature genes in GSE29609:\n")
print(apply(e[intersect(sig,rownames(e)), , drop=FALSE], 1, sd, na.rm=TRUE))
