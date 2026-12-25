source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cells <- colnames(obj)[obj$cell_type == "TAM/Macrophage"][1:500]
lin <- subset(obj, cells = cells)
a <- lin[["RNA"]]
cat("Assay5 slot names:", paste(slotNames(a), collapse=", "), "\n")
cat("length cells:", length(a@cells), "head:", head(a@cells,3), "\n")
cat("rownames head:", head(rownames(a),3), "\n")
# test repair
a@cells <- colnames(lin)
lin[["RNA"]] <- a
cat("after repair assay dim:", dim(lin[["RNA"]]), "\n")
lin <- FindVariableFeatures(lin, nfeatures = 2000, verbose = FALSE)
cat("HVG OK:", length(VariableFeatures(lin)), "\n")
cat("args CreateAssay5Object:", paste(names(formals(CreateAssay5Object)), collapse=", "), "\n")
