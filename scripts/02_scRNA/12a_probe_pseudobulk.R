source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
cat("=== packages ===\n")
for (p in c("DESeq2","edgeR","limma","Matrix","data.table","ragg","ggplot2")) {
  cat(p, requireNamespace(p, quietly = TRUE), "\n")
}
cat("\n=== qc object ===\n")
library(Seurat)
library(Matrix)
qc <- readRDS("D:/KIRC_IJMS/results/rds/scrna_qc.rds")
cat("cells:", ncol(qc), "genes:", nrow(qc), "\n")
cat("assays:", paste(Assays(qc), collapse=","), "\n")
cat("layers RNA:", paste(Layers(qc, assay="RNA"), collapse=","), "\n")
md <- qc@meta.data
cat("meta cols:", paste(colnames(md), collapse=", "), "\n")
for (cc in c("sample_id","dataset","disease","patient","cell_type")) {
  cat(cc, cc %in% colnames(md), "\n")
}
cat("table dataset:\n"); print(table(md$dataset, useNA="ifany"))
cat("table disease:\n"); print(table(md$disease, useNA="ifany"))
# raw count layer class
expr <- LayerData(qc, assay="RNA", layer="counts")
cat("counts class:", class(expr), "| nnz:", length(expr@x), "\n")
cat("counts sample values:", expr[1:3,1:3], "\n")
rm(qc); gc()
cat("PROBE_OK\n")
