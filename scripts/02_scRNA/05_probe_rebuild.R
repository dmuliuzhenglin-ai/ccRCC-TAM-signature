source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
suppressPackageStartupMessages(library(Seurat))
ROOT <- "D:/KIRC_IJMS"
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
sub_cells <- colnames(obj)[obj$cell_type == "TAM/Macrophage"]
cat("TAM cells:", length(sub_cells), "\n")
expr <- LayerData(obj, assay = "RNA", layer = "data")[, sub_cells, drop = FALSE]
meta <- obj@meta.data[sub_cells, , drop = FALSE]
a <- CreateAssay5Object(data = expr)
lin <- CreateSeuratObject(a, meta.data = meta, min.cells = 0, min.features = 0)
cat("rebuilt dim:", dim(lin), "\n")
lin <- FindVariableFeatures(lin, nfeatures = 2000, verbose = FALSE)
cat("HVG:", length(VariableFeatures(lin)), "\n")
lin <- ScaleData(lin, features = VariableFeatures(lin), verbose = FALSE)
lin <- RunPCA(lin, npcs = 20, verbose = FALSE)
cat("PCA dim:", dim(lin@reductions$pca@cell.embeddings), "\n")
cat("meta disease:\n"); print(table(lin$disease))
