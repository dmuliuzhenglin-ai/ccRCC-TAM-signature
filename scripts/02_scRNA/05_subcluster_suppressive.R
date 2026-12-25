# =============================================================================
# 05_subcluster_suppressive.R
# Re-cluster the immunosuppressive lineages (TAM/Macrophage, CD8 T, CAF) within
# the two-dataset integrated object. Each lineage is processed one at a time:
# reload the master object, subset, re-dimension (HVG -> PCA -> Harmony by
# patient -> neighbors -> clusters), call presto Wilcoxon markers, report
# suppressive subcluster program profile and disease composition.
# Treg has only 193 cells and is not reclustered; its markers are summarized in
# 06. Subcluster PCA/Harmony is lineage-local; residual batch between the two
# public datasets is a documented limitation. Seed 20261224.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(presto)
})

SCRIPT <- "05_subcluster_suppressive"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

NVARIABLES <- 2000
NPCS <- 30
RESOLUTION <- 0.6
MIN_CELLS <- 300
MARKER_LOGFC <- 0.25

LINEAGES <- list(
  TAM = "TAM/Macrophage",
  CD8 = "CD8 T",
  CAF = "Fibroblast/CAF"
)

marker_all <- list()
prop_all <- list()
profile_all <- list()

# The slimmed master kept only the joined v5 "data" layer; its Assay5 cell
# LogMap still maps the original split layers, so subsetting left the assay
# dimension unsliced. Rebuild a clean v5 assay from the unified data matrix
# before any subset. (The counts layer below is a normalized-data copy; raw
# counts remain in scrna_qc.rds; DEG/communication use the data layer.)
repair_master <- function(obj) {
  expr <- LayerData(obj, assay = "RNA", layer = "data")
  obj[["RNA"]] <- CreateAssay5Object(counts = expr, data = expr)
  rm(expr); gc(verbose = FALSE)
  obj
}

cat("Repairing master assay and persisting...\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
obj <- repair_master(obj)
saveRDS(obj, file.path(ROOT, "results/rds/scrna_integrated.rds"), compress = FALSE)
rm(obj); gc(verbose = FALSE)
cat("Repaired master saved.\n")

for (key in names(LINEAGES)) {
  label <- LINEAGES[[key]]
  cat("\n===== ", key, ": ", label, " =====\n", sep = "")
  obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
  obj <- repair_master(obj)
  lin <- subset(obj, cell_type == label)
  rm(obj); gc(verbose = FALSE)
  cat("Subset cells:", ncol(lin), "\n")
  if (ncol(lin) < MIN_CELLS) {
    cat("Too few cells, skip reclustering.\n")
    rm(lin); gc(verbose = FALSE); next
  }

  DefaultAssay(lin) <- "RNA"
  lin <- FindVariableFeatures(lin, nfeatures = NVARIABLES, verbose = FALSE)
  lin <- ScaleData(lin, features = VariableFeatures(lin), verbose = FALSE)
  lin <- RunPCA(lin, npcs = NPCS, verbose = FALSE)
  lin <- harmony::RunHarmony(lin, group.by.vars = "patient",
                             reduction.use = "pca", verbose = FALSE)
  lin <- FindNeighbors(lin, reduction = "harmony", dims = 1:20, verbose = FALSE)
  lin <- FindClusters(lin, resolution = RESOLUTION, verbose = FALSE)
  lin <- RunUMAP(lin, reduction = "harmony", dims = 1:20,
                 verbose = FALSE, seed.use = SEED)
  cat("Subclusters:", length(levels(lin$seurat_clusters)), "\n")

  # ---- Markers (Seurat Wilcoxon; presto layer lookup fails on this v5 object)
  mk <- FindAllMarkers(lin, only.pos = TRUE, min.pct = 0.25,
                       logfc.threshold = MARKER_LOGFC, verbose = FALSE)
  setDT(mk)
  setnames(mk, c("avg_log2FC", "p_val_adj", "pct.1", "pct.2"),
           c("logFC", "padj", "pct_in", "pct_out"), skip_absent = TRUE)
  res <- mk[logFC > MARKER_LOGFC & padj < 0.05 & pct_in >= 0.25]
  res[, `:=`(lineage = key, lineage_label = label)]
  setorder(res, lineage, cluster, -logFC)
  marker_all[[key]] <- res
  cat("Marker genes retained:", nrow(res), "\n")

  # ---- Subcluster program profile ------------------------------------------
  score_cols <- c("score_cupro_total", "score_cupro_transport", "score_cupro_tca",
                  "score_tam_m2", "score_cd8_exhaustion", "score_caf")
  score_cols <- intersect(score_cols, colnames(lin@meta.data))
  prof <- as.data.table(lin@meta.data)[, lapply(.SD, median, na.rm = TRUE),
                                       by = seurat_clusters, .SDcols = score_cols]
  prof[, lineage := key]
  # suppressive call: lineage-relevant program above the cluster median
  sup_prog <- switch(key, TAM = "score_tam_m2", CD8 = "score_cd8_exhaustion",
                     CAF = "score_caf")
  if (sup_prog %in% colnames(prof)) {
    m2 <- median(prof[[sup_prog]], na.rm = TRUE)
    prof[, suppressive := get(sup_prog) >= m2]
  } else prof[, suppressive := NA]
  profile_all[[key]] <- prof

  # ---- Disease composition ---------------------------------------------------
  comp <- as.data.table(lin@meta.data)[, .N, by = .(seurat_clusters, disease)]
  comp[, total := sum(N), by = seurat_clusters]
  comp[, fraction := N / total]
  comp[, lineage := key]
  prop_all[[key]] <- comp

  # ---- Persist subset object ------------------------------------------------
  saveRDS(lin, file.path(ROOT, "results/rds",
                          paste0("scrna_subcluster_", key, ".rds")), compress = FALSE)
  cat("Saved scrna_subcluster_", key, ".rds\n", sep = "")
  rm(lin); gc(verbose = FALSE)
}

marker_dt <- rbindlist(marker_all, use.names = TRUE, fill = TRUE)
fwrite(marker_dt, file.path(ROOT, "results/tables/scrna_suppressive_markers.csv"))
fwrite(rbindlist(profile_all, use.names = TRUE, fill = TRUE),
       file.path(ROOT, "results/tables/scrna_suppressive_profile.csv"))
fwrite(rbindlist(prop_all, use.names = TRUE, fill = TRUE),
       file.path(ROOT, "results/tables/scrna_suppressive_proportion.csv"))

cat("\nMarker table rows:", nrow(marker_dt), "\n")
cat("\nSuppressive profile:\n")
print(rbindlist(profile_all, use.names = TRUE, fill = TRUE))
cat("\nComposition:\n")
print(rbindlist(prop_all, use.names = TRUE, fill = TRUE))

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
