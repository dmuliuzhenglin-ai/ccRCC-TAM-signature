source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
uni <- read.csv(file.path(TDIR, "bulk_signature_univariate_cox.csv"), stringsAsFactors = FALSE)
anch <- CUPROPTOSIS_GENES
cat("anchors:", paste(anch, collapse = ", "), "\n")
a <- uni[uni$gene %in% anch, ]
print(a[order(a$p_OS), c("gene", "HR_OS", "p_OS", "fdr_OS", "HR_DSS", "p_DSS", "HR_PFI", "p_PFI")])
cat("\nanchors present in candidate universe:", sum(uni$gene %in% anch), "\n")
sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
cat("anchors in LASSO/final:", intersect(anch, sig$coef$gene), "\n")
