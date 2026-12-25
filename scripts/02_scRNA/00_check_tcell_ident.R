suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})
m <- fread("D:/KIRC_IJMS/results/tables/tcell_subcluster_markers.csv")
cat("marker table columns:", paste(colnames(m), collapse = ", "), "\n")
cat("marker cluster values:", paste(unique(m$cluster), collapse = ", "), "\n")
cat("n rows:", nrow(m), "\n")

obj <- readRDS("D:/KIRC_IJMS/results/rds/scored_tcells.rds")
cat("active Idents levels:", paste(levels(Idents(obj)), collapse = ", "), "\n")
cat("active Idents class:", class(Idents(obj)), "\n")
