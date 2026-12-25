# =============================================================================
# 03_annotate.R
# Manual marker-based annotation of the integrated ccRCC single-cell object.
# Lineage module scores (AddModuleScore) -> cluster-level majority/max-score
# assignment. Tumor vs normal epithelial separated by nephron marker expression
# and sample origin; infercnv is not installed (documented limitation), so no
# CNV-based malignancy call is made.
# Seed 20261224. Root D:/KIRC_IJMS.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(ggplot2); library(patchwork)
})

SCRIPT <- "03_annotate"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

# ---- Marker sets (supplemented from reference_genes.csv; lineages) ----------
MARKERS <- list(
  epi_tumor  = c("EPCAM","KRT8","KRT18","KRT19","KRT7","CDH1","PAX8","CA9","MUC1"),
  epi_normal = c("SLC12A1","LRP2","CUBN","UMOD"),
  tcell      = c("CD3D","CD3E","CD3G","TRAC"),
  cd8        = c("CD8A","CD8B","GZMK"),
  cd4        = c("CD4","IL7R"),
  treg       = c("FOXP3","IL2RA","IKZF2","TNFRSF18"),
  nk         = c("NKG7","GNLY","KLRD1","KLRF1","NCAM1","PRF1","GZMB"),
  b          = c("CD79A","CD79B","MS4A1","CD19"),
  plasma     = c("MZB1","JCHAIN","IGHG1","IGKC","XBP1"),
  myeloid    = c("LYZ","CD68","ITGAM","AIF1","FCER1G"),
  tam        = c("C1QA","C1QB","C1QC","CD163","MSR1","MRC1","APOE","SPP1","VSIG4","CCL3","LGMN"),
  mono       = c("CD14","FCGR3A","S100A8","S100A9"),
  mast       = c("TPSAB1","TPSB2","CPA3","KIT","MS4A2","HDC","CMA1"),
  endo       = c("PECAM1","VWF","CDH5","KDR","ENG","FLT1","PLVAP"),
  caf        = c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRB","POSTN","FAP","ACTA2")
)

cat("Loading integrated object...\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("Cells:", ncol(obj), "| genes:", nrow(obj), "\n")

# Drop dense scale.data, then join per-sample split layers into unified matrices.
if ("scale.data" %in% names(obj[["RNA"]]@layers)) {
  obj[["RNA"]]@layers$scale.data <- NULL
  cat("Dropped dense scale.data.\n")
}
obj <- JoinLayers(obj)
layers <- names(obj[["RNA"]]@layers)
cat("Joined RNA layers:", paste(layers, collapse = ", "), "\n")
if (!"data" %in% layers) {
  cat("No unified data layer -> NormalizeData\n")
  obj <- NormalizeData(obj, verbose = FALSE)
}

# ---- Fast lineage scores (sparse col-mean of marker set) --------------------
sets_use <- lapply(MARKERS, function(g) intersect(g, rownames(obj)))
sets_use <- sets_use[lengths(sets_use) >= 2]
cat("Scoring", length(sets_use), "lineage sets (fast sparse mean).\n")
expr <- LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")
score_fast <- function(genes) {
  g <- intersect(genes, rownames(expr))
  if (length(g) < 2) return(rep(NA_real_, ncol(expr)))
  Matrix::colMeans(expr[g, , drop = FALSE])
}
for (nm in names(sets_use)) {
  obj@meta.data[[paste0("score_", nm)]] <- score_fast(sets_use[[nm]])
}
rm(expr); gc(verbose = FALSE)

score_cols <- paste0("score_", names(sets_use))
md <- as.data.table(obj@meta.data)
md[, cluster := as.character(seurat_clusters)]

# ---- cluster-level mean scores -----------------------------------------------
cl_score <- md[, lapply(.SD, mean), by = cluster, .SDcols = score_cols]
fwrite(cl_score, file.path(ROOT, "results/tables/scrna_cluster_marker_scores.csv"))
cat("\n--- Cluster mean lineage scores ---\n")
print(cl_score)

# ---- Cluster-level broad lineage assignment ----------------------------------
annot <- copy(cl_score)
annot[, `Tumor/Epithelial` := pmax(score_epi_tumor, score_epi_normal)]
annot[, `T/NK` := pmax(score_tcell, score_cd8, score_cd4, score_treg, score_nk)]
annot[, `B/Plasma` := pmax(score_b, score_plasma)]
annot[, `Myeloid` := pmax(score_myeloid, score_tam, score_mono)]
annot[, `Mast` := score_mast]
annot[, `Endothelial` := score_endo]
annot[, `Fibroblast/CAF` := score_caf]
broad_names <- c("Tumor/Epithelial","T/NK","B/Plasma","Myeloid","Mast","Endothelial","Fibroblast/CAF")
annot[, broad := broad_names[max.col(as.matrix(.SD), ties.method = "first")],
      .SDcols = broad_names]
broad_map <- setNames(annot$broad, annot$cluster)
md[, broad := broad_map[cluster]]

# ---- Cell-level fine subclassification ---------------------------------------
TREG_MIN <- 0.05  # minimum Treg module score to call FOXP3/IL2RA+ Treg
fine <- rep(NA_character_, nrow(md))

epi <- md$broad == "Tumor/Epithelial"
fine[epi] <- ifelse(md$score_epi_normal[epi] >= md$score_epi_tumor[epi],
                    "Normal epithelial", "Tumor/Epithelial")

tnk <- md$broad == "T/NK"
sub_mat <- cbind(CD8_T = md$score_cd8, CD4_T = md$score_cd4, Treg = md$score_treg,
                 NK = md$score_nk, Tcell = md$score_tcell)
k <- colnames(sub_mat)[max.col(sub_mat, ties.method = "first")]
k[!tnk] <- ""
idx_treg <- which(tnk & k == "Treg" & md$score_treg < TREG_MIN)
k[idx_treg] <- "Tcell"
fine[tnk] <- ifelse(k[tnk] == "CD8_T", "CD8 T",
             ifelse(k[tnk] == "CD4_T", "CD4 T",
             ifelse(k[tnk] == "Treg", "Treg", "T/NK")))

mye <- md$broad == "Myeloid"
fine[mye] <- ifelse(md$score_tam[mye] >= md$score_mono[mye], "TAM/Macrophage", "Monocyte")
fine[is.na(fine)] <- md$broad[is.na(fine)]
md[, cell_type := fine]

# cluster majority fine label (for the cluster annotation table)
cl_fine <- md[, .(cell_type = names(which.max(table(cell_type)))), by = cluster]
annot <- merge(annot[, .(cluster, broad)], cl_fine, by = "cluster")
fwrite(annot, file.path(ROOT, "results/tables/scrna_cluster_annotation.csv"))
cat("\n--- Cluster annotation (broad | majority fine) ---\n")
print(annot[order(cluster)])

# ---- Attach cell-level labels (meta.data row order matches colnames(obj)) ----
obj$broad <- md$broad
obj$cell_type <- md$cell_type
obj$cell_type <- factor(obj$cell_type, levels = names(CELL_COLORS))

cell_meta <- as.data.table(obj@meta.data)
cell_meta[, cell := colnames(obj)]
fwrite(cell_meta[, .(cell, sample_id, dataset, disease, patient, nFeature_RNA, nCount_RNA,
                      pct_mt, seurat_clusters, cell_type)],
       file.path(ROOT, "results/tables/scrna_celltype_annotation.csv"))

cat("\n--- Cell-type counts ---\n")
print(table(obj$cell_type))
cat("\n--- Cell-type x disease ---\n")
print(table(obj$cell_type, obj$disease))

# ---- Slim: keep normalized data only; drop counts and dense scale.data -----
for (ln in c("counts", "scale.data")) {
  if (ln %in% names(obj[["RNA"]]@layers)) obj[["RNA"]]@layers[[ln]] <- NULL
}
gc(verbose = FALSE)
cat("Slimmed object layers:", paste(names(obj[["RNA"]]@layers), collapse = ", "), "\n")

cat("Saving annotated object (compress=FALSE)...\n")
t_save <- Sys.time()
saveRDS(obj, file.path(ROOT, "results/rds/scrna_integrated.rds"), compress = FALSE)
cat("Saved in", round(as.numeric(Sys.time() - t_save, units = "secs"), 1),
    "s | Cells:", ncol(obj), "\n")

# ---- Fig1: UMAP celltype / disease + QC --------------------------------------
p1 <- DimPlot(obj, group.by = "cell_type", cols = CELL_COLORS, label = TRUE,
              label.size = 2.2, pt.size = 0.3) +
  theme_ijms() + ggtitle("") + NoLegend()
p2 <- DimPlot(obj, group.by = "disease", cols = c(ccRCC = OI_VERMILLION, normal = OI_BLUE),
              pt.size = 0.3) + theme_ijms() + ggtitle("")

v1 <- VlnPlot(obj, features = "nFeature_RNA", group.by = "dataset", pt.size = 0) +
  theme_ijms() + ggtitle("")
v2 <- VlnPlot(obj, features = "pct_mt", group.by = "dataset", pt.size = 0) +
  theme_ijms() + ggtitle("")
fig1 <- (p1 | p2) / (v1 | v2)
save_fig(fig1, "Fig1_scRNA_atlas", width_mm = 170, height_mm = 150)

# marker dot plot
dot_markers <- c("EPCAM","CD3D","CD8A","CD4","FOXP3","MS4A1","LYZ","CD163","CD14",
                 "TPSAB1","PECAM1","COL1A1","SLC12A1","CA9")
dot_markers <- intersect(dot_markers, rownames(obj))
dp <- DotPlot(obj, features = dot_markers, group.by = "cell_type", cols = c(OI_BLUE, OI_VERMILLION)) +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ggtitle("")
save_fig(dp, "SuppFig1_marker_dotplot", width_mm = 170, height_mm = 110)

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
