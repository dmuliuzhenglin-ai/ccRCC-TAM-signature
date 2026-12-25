# =============================================================================
# 02b_inspect_integrated.R
# Verify the integrated object: reductions, clusters, disease/sample balance and
# marker-by-cluster expression to plan manual annotation.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({ library(Seurat); library(data.table) })

SCRIPT <- "02b_inspect_integrated"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("Cells:", ncol(obj), "| genes:", nrow(obj), "\n")
cat("Reductions:", paste(names(obj@reductions), collapse = ", "), "\n")
cat("Assays:", paste(names(obj@assays), collapse = ", "), "\n")

md <- as.data.table(obj@meta.data)
cat("\n--- disease ---\n"); print(table(md$disease))
cat("\n--- dataset x disease ---\n"); print(table(md$dataset, md$disease))
cat("\n--- clusters ---\n"); print(table(obj$seurat_clusters))

# marker presence
markers <- c(EPCAM="EPCAM", KRT8="KRT8", CD3D="CD3D", CD8A="CD8A", CD4="CD4",
             NKG7="NKG7", LYZ="LYZ", CD68="CD68", CD163="CD163", MS4A1="MS4A1",
             TPSAB1="TPSAB1", PECAM1="PECAM1", COL1A1="COL1A1", FOXP3="FOXP3")
present <- markers[markers %in% rownames(obj)]
cat("\nMarkers present:", length(present), "/", length(markers),
    "| missing:", paste(setdiff(markers, present), collapse = ","), "\n")

# mean scaled expression per cluster for broad markers (use data layer)
expr <- GetAssayData(obj, assay = "RNA", layer = "data")
cl <- obj$seurat_clusters
mk <- intersect(c("EPCAM","KRT8","CD3D","CD8A","CD4","NKG7","GNLY","LYZ","CD14","CD68",
                  "CD163","MSR1","MS4A1","TPSAB1","PECAM1","COL1A1","DCN","FOXP3","IL7R"),
                rownames(obj))
agg <- sapply(mk, function(g) tapply(expr[g, ], cl, mean))
agg <- round(agg, 2)
cat("\n--- marker mean expression by cluster ---\n")
print(agg)

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
