suppressPackageStartupMessages(library(Seurat))
epi <- readRDS("D:/KIRC_IJMS/results/rds/scored_epithelial.rds")
cat("epithelial dim:", paste(dim(epi), collapse = " x "), "\n")
cat("metadata columns:", paste(colnames(epi@meta.data), collapse = ", "), "\n")
for (col in c("cell_type1", "cell_type2", "condition", "family", "seurat_clusters", "sample_type2")) {
  if (col %in% colnames(epi@meta.data)) {
    cat("\ntable", col, ":\n")
    print(table(epi@meta.data[[col]], useNA = "ifany"))
  }
}
