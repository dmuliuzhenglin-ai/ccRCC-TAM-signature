source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
suppressPackageStartupMessages(library(Seurat))
ROOT <- "D:/KIRC_IJMS"
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
expr <- LayerData(obj, assay = "RNA", layer = "data")
cat("expr dim:", dim(expr), "\n")
obj[["RNA"]] <- CreateAssay5Object(counts = expr, data = expr)
cat("master layers:", names(obj[["RNA"]]@layers), "\n")
sub_cells <- colnames(obj)[obj$cell_type == "TAM/Macrophage"][1:1000]
lin <- subset(obj, cells = sub_cells)
cat("subset dim:", dim(lin), "assay dim:", dim(lin[["RNA"]]), "\n")
cat("subset layers:", names(lin[["RNA"]]@layers), "\n")
lin <- FindVariableFeatures(lin, nfeatures = 500, verbose = FALSE)
cat("HVG:", length(VariableFeatures(lin)), "\n")
