source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
suppressPackageStartupMessages(library(Seurat))
ROOT <- "D:/KIRC_IJMS"
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
sub_cells <- colnames(obj)[obj$cell_type == "TAM/Macrophage"][1:1000]
expr <- LayerData(obj, assay = "RNA", layer = "data")[, sub_cells, drop = FALSE]
a1 <- CreateAssay5Object(data = expr)
cat("v5 layers(data=):", names(a1@layers), "\n")
a2 <- CreateAssayObject(counts = expr)
cat("v3 layers:", names(a2@layers), "\n")
l1 <- CreateSeuratObject(a1, min.cells = 0, min.features = 0)
l1 <- FindVariableFeatures(l1, nfeatures = 500, verbose = FALSE)
cat("v5 HVG:", length(VariableFeatures(l1)), "\n")
l2 <- CreateSeuratObject(a2, min.cells = 0, min.features = 0)
l2 <- NormalizeData(l2, verbose = FALSE)
l2 <- FindVariableFeatures(l2, nfeatures = 500, verbose = FALSE)
cat("v3 HVG:", length(VariableFeatures(l2)), "\n")
