# =============================================================================
# 13_scRNA_trajectory_cellchat_figures.R
# Monocle3 pseudotime visualisation (joined to the macrophage UMAP) and CellChat
# interaction summaries (source-target heatmap, condition comparison).
# Vector PDF + 300 dpi PNG.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(data.table); library(viridis)
})
set.seed(SEED)

# ---- Load macrophage UMAP -----------------------------------------------------
o <- readRDS(file.path(ROOT, "results/rds/myeloid_subclustered.rds"))
um <- as.data.table(Embeddings(o, "umap"), keep.rownames = "cell")
setnames(um, c("cell", "UMAP1", "UMAP2"))

# ---- Pseudotime ---------------------------------------------------------------
pt <- fread(file.path(ROOT, "results/tables/myeloid_pseudotime.csv"))
pt <- pt[reachable == TRUE]
pj <- merge(um, pt, by = "cell")

# 1. pseudotime UMAP
p_pt <- ggplot(pj, aes(UMAP1, UMAP2, colour = pseudotime)) +
  geom_point(size = 0.5, stroke = 0) +
  scale_colour_viridis(option = "plasma") +
  labs(x = "UMAP 1", y = "UMAP 2", colour = "Pseudotime",
       title = "Monocle3 trajectory") +
  theme_ijms()
save_fig(p_pt, "Fig3g_pseudotime_UMAP", width_mm = 85, height_mm = 70)

# 2. pseudotime by annotation (violin + box)
p_v <- ggplot(pj, aes(myeloid_annotation, pseudotime,
                      fill = myeloid_annotation)) +
  geom_violin(linewidth = 0.3, alpha = 0.8) +
  geom_boxplot(width = 0.12, linewidth = 0.3, outlier.size = 0.3) +
  scale_fill_manual(values = c("Suppressive TAM" = OI_VERMILLION,
                               "Inflammatory/resident TAM" = OI_BLUE)) +
  labs(x = NULL, y = "Pseudotime", fill = NULL, title = "Pseudotime by state") +
  theme_ijms() + theme(legend.position = "none",
                      axis.text.x = element_text(angle = 20, hjust = 1))
save_fig(p_v, "Fig3h_pseudotime_violin", width_mm = 85, height_mm = 70)

# ---- CellChat -----------------------------------------------------------------
pw <- fread(file.path(ROOT, "results/tables/cellchat_pathway_interactions.csv"))
agg <- pw[, .(n_interactions = .N, mean_prob = mean(prob, na.rm = TRUE)),
          by = .(source, target, condition)]

# 3. source-target interaction heatmap (ccRCC)
cc <- agg[condition == "ccRCC"]
cc[, source := factor(source)]
cc[, target := factor(target, levels = rev(levels(source)))]
p_h <- ggplot(cc, aes(source, target, fill = n_interactions)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_viridis(option = "inferno") +
  labs(x = "Sender", y = "Receiver", fill = "Interactions",
       title = "CellChat (ccRCC)") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_h, "Fig3i_cellchat_heatmap", width_mm = 120, height_mm = 95)

# 4. interaction count / strength by condition (from network summary)
net <- fread(file.path(ROOT, "results/tables/cellchat_network_summary.csv"))
p_n <- ggplot(net, aes(condition, interaction_count, fill = condition)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = c("N" = OI_BLUE, "ccRCC" = OI_VERMILLION)) +
  labs(x = NULL, y = "Total interactions", fill = NULL,
       title = "CellChat network size") +
  theme_ijms() + theme(legend.position = "none")
save_fig(p_n, "Fig3j_cellchat_network", width_mm = 70, height_mm = 65)

cat("\nDONE 13. Trajectory and CellChat figures written.\n")
