source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("master dim:", dim(obj), "\n")
cat("assay layers:", names(obj[["RNA"]]@layers), "\n")
cells <- colnames(obj)[obj$cell_type == "TAM/Macrophage"][1:500]
lin <- subset(obj, cells = cells)
cat("subset dim:", dim(lin), "\n")
cat("subset assay dim:", dim(lin[["RNA"]]), "\n")
cat("subset layers:", names(lin[["RNA"]]@layers), "\n")
for (ln in names(lin[["RNA"]]@layers)) {
  cat(ln, "dim:", dim(lin[["RNA"]]@layers[[ln]]), "\n")
}
cat("meta nrow:", nrow(lin@meta.data), "\n")
