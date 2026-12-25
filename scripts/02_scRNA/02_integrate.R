# =============================================================================
# 02_integrate.R
# QC object -> normalize -> HVG -> PCA -> harmony batch correction -> UMAP ->
# clustering. Saves scrna_integrated.rds and cluster assignment table.
# Seed 20261224.
# =============================================================================
set.seed(20261224)
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(dplyr)
})

# ---- parameters -------------------------------------------------------------
N_HVG      <- 2000
N_PC       <- 30
UMAP_DIMS  <- 1:20
CLUSTER_RES <- 0.8
BATCH_VAR  <- "sample_id"

log_file <- file.path(ROOT, "results/logs/02_integrate.log")
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

cat("Loading QC object...\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_qc.rds"))
cat("Cells:", ncol(obj), "| genes:", nrow(obj), "\n")

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = N_HVG, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, npcs = N_PC, verbose = FALSE)

cat("Running harmony on", BATCH_VAR, "...\n")
obj <- RunHarmony(obj, group.by.vars = BATCH_VAR, reduction.use = "pca",
                  reduction.save = "harmony", verbose = FALSE)

obj <- RunUMAP(obj, reduction = "harmony", dims = UMAP_DIMS, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = UMAP_DIMS, verbose = FALSE)
obj <- FindClusters(obj, resolution = CLUSTER_RES, verbose = FALSE)

cat("Clusters:", length(levels(obj$seurat_clusters)), "\n")
print(table(obj$seurat_clusters))

# cluster summary table
clust_meta <- obj@meta.data
clust_meta$cell <- rownames(clust_meta)
write.csv(clust_meta, file.path(ROOT, "results/tables/scrna_cluster_meta.csv"), row.names = FALSE)

saveRDS(obj, file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("Saved integrated object. Cells:", ncol(obj), "genes:", nrow(obj), "\n")

capture.output(sessionInfo(), file = file.path(ROOT, "results/logs/sessionInfo_02_integrate.txt"))
