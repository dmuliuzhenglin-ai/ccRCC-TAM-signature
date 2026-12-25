# =============================================================================
# 09_figures.R
# Fig3: CellChat communication (focus SPP1/TGFb/galectin and top pathways,
# ccRCC vs normal) + monocle3 pseudotime for TAM/CD8/Epithelial and program
# correlation. SuppFig2: suppressive subcluster marker dotplot and composition.
# Seed 20261224. Root D:/KIRC_IJMS.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(ggplot2); library(patchwork)
  library(CellChat); library(monocle3)
})

SCRIPT <- "09_figures"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

# ---- Fig3A: CellChat pathway bubble (ccRCC) -----------------------------------
ccRCC <- readRDS(file.path(ROOT, "results/rds/scrna_cellchat_ccRCC.rds"))
ccNorm <- readRDS(file.path(ROOT, "results/rds/scrna_cellchat_normal.rds"))
lr <- fread(file.path(ROOT, "results/tables/scrna_cellchat_lr_interactions.csv"))
focus_pw <- lr[condition == "ccRCC", .(prob = sum(prob)), by = pathway_name]
setorder(focus_pw, -prob)
top_pw <- focus_pw[1:min(12, .N), pathway_name]
cat("Top ccRCC pathways:", paste(top_pw, collapse = ", "), "\n")

p_bubble <- netVisual_bubble(ccRCC, signaling = top_pw,
                             title.name = "ccRCC top pathways",
                             font.size = 9, show.legend = FALSE)

# ---- Fig3B: outgoing/incoming strength by group, ccRCC vs normal -------------
strength <- function(cc, cond) {
  net <- cc@net$weight
  data.table(condition = cond, group = rownames(net),
             outgoing = rowSums(net), incoming = colSums(net))
}
str <- rbindlist(list(strength(ccRCC, "ccRCC"), strength(ccNorm, "normal")))
str <- melt(str, id.vars = c("condition", "group"),
            measure.vars = c("outgoing", "incoming"), variable.name = "direction")
p_str <- ggplot(str, aes(group, value, fill = condition)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  facet_wrap(~direction, scales = "free_y") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c(ccRCC = OI_VERMILLION, normal = OI_BLUE)) +
  ggtitle("Interaction strength by group")

# ---- Fig3C-E: pseudotime UMAP --------------------------------------------------
cds_list <- list()
for (key in c("TAM", "CD8", "Epithelial")) {
  cds <- readRDS(file.path(ROOT, "results/rds", paste0("scrna_cds_", key, ".rds")))
  colData(cds)$pseudotime <- pseudotime(cds)
  cds_list[[key]] <- cds
  p <- plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE,
                  cell_size = 0.4) +
    theme_ijms() + ggtitle(paste0(key, " pseudotime")) +
    scale_color_viridis_c(option = "D")
  assign(paste0("p_pt_", key), p)
  rm(cds); gc(verbose = FALSE)
}

# ---- Fig3F: program-pseudotime correlation bar ---------------------------------
corr <- fread(file.path(ROOT, "results/tables/scrna_pseudotime_program_correlation.csv"))
corr[, program := factor(program, levels = c("cupro_total", "cupro_transport",
  "cupro_tca", "tam_m2", "cd8_exhaustion", "caf"))]
p_corr <- ggplot(corr, aes(program, spearman_rho, fill = lineage)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Program vs pseudotime (Spearman)")

fig3 <- (p_bubble | p_str) / (p_pt_TAM | p_pt_CD8 | p_pt_Epithelial) / p_corr
save_fig(fig3, "Fig3_cellchat_pseudotime", width_mm = 180, height_mm = 200)
rm(ccRCC, ccNorm, cds_list); gc(verbose = FALSE)

# ---- SuppFig2: subcluster marker dotplot + composition ------------------------
sub_objs <- list()
for (key in c("TAM", "CD8", "CAF")) {
  sub_objs[[key]] <- readRDS(file.path(ROOT, "results/rds",
                              paste0("scrna_subcluster_", key, ".rds")))
}
mk <- fread(file.path(ROOT, "results/tables/scrna_suppressive_markers.csv"))
dot_rows <- mk[, head(.SD, 6), by = .(lineage, cluster)]
dot_plots <- list()
for (key in names(sub_objs)) {
  genes <- dot_rows[lineage == key, unique(gene)]
  genes <- intersect(genes, rownames(sub_objs[[key]]))
  if (length(genes) == 0) next
  dp <- DotPlot(sub_objs[[key]], features = genes, group.by = "seurat_clusters") +
    theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    ggtitle(key)
  dot_plots[[key]] <- dp
}
fig_dot <- wrap_plots(dot_plots, ncol = 1)

prop <- fread(file.path(ROOT, "results/tables/scrna_suppressive_proportion.csv"))
prop[, frac := N / total]
p_prop <- ggplot(prop, aes(seurat_clusters, frac, fill = disease)) +
  geom_col(position = "stack", width = 0.8) +
  facet_wrap(~lineage, scales = "free_x") +
  theme_ijms() + ggtitle("Subcluster composition (ccRCC vs normal)") +
  scale_fill_manual(values = c(ccRCC = OI_VERMILLION, normal = OI_BLUE))

supp2 <- fig_dot / p_prop
save_fig(supp2, "SuppFig2_subcluster_markers", width_mm = 170, height_mm = 230)

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
