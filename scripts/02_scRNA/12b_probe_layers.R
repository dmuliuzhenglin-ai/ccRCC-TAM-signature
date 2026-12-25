source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
library(Seurat); library(Matrix); library(data.table)
qc <- readRDS("D:/KIRC_IJMS/results/rds/scrna_qc.rds")
md <- as.data.table(qc@meta.data, keep.rownames = "cell")
cat("cells:", ncol(qc), "| md rows:", nrow(md), "\n")
layers <- Layers(qc, assay="RNA")
cat("n layers:", length(layers), "\n")
# map layers to sample by colnames
map <- rbindlist(lapply(layers, function(ln) {
  m <- LayerData(qc, assay="RNA", layer=ln)
  cc <- colnames(m)
  sm <- md[match(cc, cell), ]
  data.table(layer=ln, n=length(cc),
             sample=paste(unique(sm$sample_id), collapse=";"),
             dataset=paste(unique(sm$dataset), collapse=";"),
             disease=paste(unique(sm$disease), collapse=";"))
}))
print(map)
# count integer check on layer 1
m1 <- LayerData(qc, assay="RNA", layer=layers[1])
cat("layer1 class:", class(m1), "mode:", typeof(m1@x),
    "| all integer:", all(m1@x == floor(m1@x)), "\n")
cat("layer1 sum range sample cells? row1 head:", head(m1[1,]), "\n")
# barcode match with annotation CSV
ann <- fread("D:/KIRC_IJMS/results/tables/scrna_celltype_annotation.csv")
cat("ann rows:", nrow(ann), "| barcode overlap:",
    sum(colnames(qc) %in% ann$cell), "/", ncol(qc), "\n")
rm(qc); gc()
cat("PROBE_OK\n")
