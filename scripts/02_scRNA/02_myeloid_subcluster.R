# =============================================================================
# 02_myeloid_subcluster.R
# Re-cluster the 4,142 macrophages (GSE269826) with patient-level Harmony
# batch correction, characterise each subcluster with the UCell program scores,
# identify the immunosuppressive (high TAM-M2 / high cuproptosis) niche and
# report markers and N-vs-ccRCC composition.
# =============================================================================

source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/02_scRNA/scRNA_utils.R")

SCRIPT <- "02_myeloid_subcluster"
set.seed(SEED)
log_msg(SCRIPT, "START myeloid subclustering")

# ---- Named parameters -------------------------------------------------------
NVARIABLES   <- 2000
NPCS          <- 30
HARMONY_DIMS  <- 1:20
RESOLUTION    <- 0.5
N_UMAP_DIMS   <- 1:20

mac <- readRDS(file.path(RDS_DIR, "scored_macrophages.rds"))
DefaultAssay(mac) <- "RNA"
log_msg(SCRIPT, sprintf("Loaded %d macrophages", ncol(mac)))

# ---- Re-dimension within the macrophage compartment -------------------------
mac <- FindVariableFeatures(mac, nfeatures = NVARIABLES, verbose = FALSE)
mac <- ScaleData(mac, verbose = FALSE)
mac <- RunPCA(mac, npcs = NPCS, verbose = FALSE)
mac <- harmony::RunHarmony(mac, group.by.vars = "patient",
                           reduction.use = "pca", verbose = FALSE)
mac <- FindNeighbors(mac, reduction = "harmony", dims = HARMONY_DIMS,
                     verbose = FALSE)
mac <- FindClusters(mac, resolution = RESOLUTION, verbose = FALSE)
mac <- RunUMAP(mac, reduction = "harmony", dims = N_UMAP_DIMS,
               verbose = FALSE, seed.use = SEED)
log_msg(SCRIPT, sprintf("Found %d subclusters at resolution %.2f",
                       length(levels(mac$seurat_clusters)), RESOLUTION))

# ---- Subcluster program profile ---------------------------------------------
score_cols <- grep("_UCell$", colnames(mac@meta.data), value = TRUE)
profile <- as.data.table(mac@meta.data)[, lapply(.SD, median),
                                        by = seurat_clusters,
                                        .SDcols = score_cols]
setnames(profile, old = score_cols, new = sub("_UCell$", "", score_cols))
fwrite(profile, file.path(TAB_DIR, "myeloid_subcluster_program_profile.csv"))

# ---- Data-driven immunosuppressive annotation -------------------------------
# A cluster is labelled suppressive when its TAM-M2 program exceeds the overall
# median across clusters; cuproptosis level is reported alongside.
m2_med <- median(profile$tam_m2)
cluster_annotation <- profile[, .(seurat_clusters,
                                  tam_m2, cuproptosis,
                                  suppressive = tam_m2 >= m2_med,
                                  annotation = ifelse(tam_m2 >= m2_med,
                                                      "Suppressive TAM",
                                                      "Inflammatory/resident TAM"))]
fwrite(cluster_annotation,
       file.path(TAB_DIR, "myeloid_subcluster_annotation.csv"))
ann_map <- setNames(cluster_annotation$annotation,
                    cluster_annotation$seurat_clusters)
mac$myeloid_annotation <- unname(ann_map[as.character(mac$seurat_clusters)])
log_msg(SCRIPT, paste("Suppressive clusters:",
                      paste(cluster_annotation[suppressive == TRUE, seurat_clusters],
                            collapse = ",")))

# ---- Markers (presto Wilcoxon) ----------------------------------------------
markers <- FindAllMarkers(mac, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25, verbose = FALSE)
fwrite(markers, file.path(TAB_DIR, "myeloid_subcluster_markers.csv"))
log_msg(SCRIPT, sprintf("Saved %d marker genes across clusters", nrow(markers)))

# ---- N vs ccRCC composition per subcluster ----------------------------------
comp <- as.data.table(mac@meta.data)[, .N,
                                     by = .(seurat_clusters, condition)]
comp_total <- comp[, .(total = sum(N)), by = seurat_clusters]
comp <- merge(comp, comp_total, by = "seurat_clusters")
comp[, fraction := N / total]
fwrite(comp, file.path(TAB_DIR, "myeloid_subcluster_condition_composition.csv"))

# ---- Persist the annotated object -------------------------------------------
saveRDS(mac, file.path(RDS_DIR, "myeloid_subclustered.rds"))
log_msg(SCRIPT, "Saved myeloid_subclustered.rds")

save_session(SCRIPT)
log_msg(SCRIPT, "DONE")
