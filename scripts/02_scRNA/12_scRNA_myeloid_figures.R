# =============================================================================
# 12_scRNA_myeloid_figures.R
# Publication-grade macrophage figures from the subclustered Seurat object.
# UMAP by cluster / annotation / condition, UCell feature plots (TAM-M2 and
# cuproptosis), and a cluster x program heatmap. Vector PDF + 300 dpi PNG.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(data.table); library(viridis)
})
set.seed(SEED)

o <- readRDS(file.path(ROOT, "results/rds/myeloid_subclustered.rds"))
um <- Embeddings(o, "umap"); md <- o@meta.data
dt <- data.table(UMAP1 = um[, 1], UMAP2 = um[, 2],
                 cluster = factor(md$seurat_clusters),
                 annotation = factor(md$myeloid_annotation),
                 condition = factor(md$condition),
                 tam_m2 = md$tam_m2_UCell,
                 cupro = md$cuproptosis_UCell)

# 11 colour-blind-safe cluster colours (Okabe-Ito extended)
CLUSTER11 <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#882255", "#117733",
               "#999933")

# ---- 1. UMAP by cluster -------------------------------------------------------
p_c <- ggplot(dt, aes(UMAP1, UMAP2, colour = cluster)) +
  geom_point(size = 0.5, stroke = 0) +
  scale_colour_manual(values = CLUSTER11) +
  guides(colour = guide_legend(override.aes = list(size = 1.6), ncol = 2)) +
  labs(x = "UMAP 1", y = "UMAP 2", colour = "Cluster", title = "Macrophage clusters") +
  theme_ijms()
save_fig(p_c, "Fig3a_myeloid_UMAP_cluster", width_mm = 90, height_mm = 75)

# ---- 2. UMAP by annotation ----------------------------------------------------
p_a <- ggplot(dt, aes(UMAP1, UMAP2, colour = annotation)) +
  geom_point(size = 0.5, stroke = 0) +
  scale_colour_manual(values = c("Suppressive TAM" = OI_VERMILLION,
                                 "Inflammatory/resident TAM" = OI_BLUE)) +
  guides(colour = guide_legend(override.aes = list(size = 1.8))) +
  labs(x = "UMAP 1", y = "UMAP 2", colour = NULL, title = "TAM annotation") +
  theme_ijms()
save_fig(p_a, "Fig3b_myeloid_UMAP_annotation", width_mm = 85, height_mm = 70)

# ---- 3. UMAP by condition -----------------------------------------------------
p_n <- ggplot(dt, aes(UMAP1, UMAP2, colour = condition)) +
  geom_point(size = 0.5, stroke = 0) +
  scale_colour_manual(values = c("N" = OI_BLUE, "ccRCC" = OI_VERMILLION)) +
  guides(colour = guide_legend(override.aes = list(size = 1.8))) +
  labs(x = "UMAP 1", y = "UMAP 2", colour = NULL, title = "Normal vs ccRCC") +
  theme_ijms()
save_fig(p_n, "Fig3c_myeloid_UMAP_condition", width_mm = 85, height_mm = 70)

# ---- 4. Feature plot TAM-M2 ---------------------------------------------------
p_fm <- ggplot(dt, aes(UMAP1, UMAP2, colour = tam_m2)) +
  geom_point(size = 0.5, stroke = 0) +
  scale_colour_viridis(option = "magma") +
  labs(x = "UMAP 1", y = "UMAP 2", colour = "TAM-M2", title = "TAM-M2 UCell") +
  theme_ijms()
save_fig(p_fm, "Fig3d_feature_tam_m2", width_mm = 85, height_mm = 70)

# ---- 5. Feature plot cuproptosis ----------------------------------------------
p_fc <- ggplot(dt, aes(UMAP1, UMAP2, colour = cupro)) +
  geom_point(size = 0.5, stroke = 0) +
  scale_colour_viridis(option = "cividis") +
  labs(x = "UMAP 1", y = "UMAP 2", colour = "Cupro", title = "Cuprotosis UCell") +
  theme_ijms()
save_fig(p_fc, "Fig3e_feature_cuproptosis", width_mm = 85, height_mm = 70)

# ---- 6. Cluster x program heatmap --------------------------------------------
prof <- fread(file.path(ROOT, "results/tables/myeloid_subcluster_program_profile.csv"))
# order clusters with suppressive annotation first
ann <- unique(md[, c("seurat_clusters", "myeloid_annotation")])
ann$seurat_clusters <- as.integer(as.character(ann$seurat_clusters))
prof <- merge(prof, ann, by = "seurat_clusters")
setorder(prof, myeloid_annotation, seurat_clusters)
prof[, cluster_lab := factor(paste0("C", seurat_clusters),
                             levels = paste0("C", seurat_clusters))]
pm <- melt(prof, id = c("cluster_lab", "myeloid_annotation"),
           measure = setdiff(colnames(prof),
                 c("seurat_clusters","myeloid_annotation","cluster_lab")),
           variable.name = "program", value.name = "score")
p_h <- ggplot(pm, aes(program, cluster_lab, fill = score)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_viridis(option = "mako") +
  labs(x = NULL, y = NULL, fill = "Score", title = "Program profile") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_h, "Fig3f_program_heatmap", width_mm = 170, height_mm = 80)

cat("\nDONE 12. Macrophage figures written.\n")
