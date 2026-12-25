s <- readRDS("D:/KIRC_IJMS/results/rds/bulk_signature.rds")
cat("layers (actual run):\n"); print(s$layers)
cat("\nlasso_genes:", paste(s$lasso_genes, collapse = ", "), "\n")
cat("n_samples:", s$n_samples, " n_events:", s$n_events, "\n")
