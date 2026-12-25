suppressPackageStartupMessages({
  library(nichenetr)
  library(Seurat)
})
model_dir <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/nichenet_models"

ltm <- readRDS(file.path(model_dir, "ligand_target_matrix.rds"))
cat("ligand_target_matrix class:", class(ltm), "\n")
cat("dim:", paste(dim(ltm), collapse = " x "), "\n")
cat("n ligands (cols):", ncol(ltm), " n targets (rows):", nrow(ltm), "\n")
cat("first ligands:", paste(head(colnames(ltm), 10), collapse = ", "), "\n")

lr <- readRDS(file.path(model_dir, "lr_network_human_21122021.rds"))
cat("\nlr_network class:", class(lr), "\n")
cat("dim:", paste(dim(lr), collapse = " x "), "\n")
cat("columns:", paste(colnames(lr), collapse = ", "), "\n")
cat("n unique ligands:", length(unique(lr$from)), " n unique receptors:", length(unique(lr$to)), "\n")

# Inspect available Seurat objects for sender/receiver design
mye <- readRDS("D:/KIRC_IJMS/results/rds/myeloid_subclustered.rds")
cat("\nmyeloid object dim:", paste(dim(mye), collapse = " x "), "\n")
cat("myeloid metadata columns:", paste(colnames(mye@meta.data), collapse = ", "), "\n")
for (col in c("myeloid_annotation", "condition", "seurat_clusters")) {
  if (col %in% colnames(mye@meta.data)) {
    cat("table", col, ":\n")
    print(table(mye@meta.data[[col]]))
  }
}
