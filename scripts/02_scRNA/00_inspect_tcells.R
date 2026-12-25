suppressPackageStartupMessages({
  library(Seurat)
})
obj <- readRDS("D:/KIRC_IJMS/results/rds/scored_tcells.rds")
cat("cells:", ncol(obj), "genes:", nrow(obj), "\n")
cat("assays:", paste(names(obj@assays), collapse = ","), "\n")
cat("default assay:", DefaultAssay(obj), "\n")
md <- obj@meta.data
cat("meta cols:\n")
cat(paste(colnames(md), collapse = ", "), "\n")
cat("--- existing cluster columns ---\n")
for (cc in intersect(c("seurat_clusters", "cell_type1", "cell_type2",
                       "family", "condition", "patient"), colnames(md))) {
  cat(cc, "class:", class(md[[cc]]), "\n")
  print(table(as.character(md[[cc]])))
}
cat("--- UCell score columns ---\n")
print(grep("_UCell$", colnames(md), value = TRUE))
cat("reductions:", paste(names(obj@reductions), collapse = ", "), "\n")
