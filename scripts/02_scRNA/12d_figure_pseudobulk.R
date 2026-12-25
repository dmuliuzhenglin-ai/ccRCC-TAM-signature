source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))
library(data.table); library(ggplot2); library(patchwork)

donor <- fread(file.path(ROOT, "results/tables/scrna_donor_pseudobulk_summary.csv"))
donor[, grp := fifelse(dataset == "GSE159115" & disease == "ccRCC", "159 ccRCC",
                fifelse(dataset == "GSE159115" & disease == "normal", "159 normal",
                        "207 ccRCC"))]
donor[, grp := factor(grp, levels = c("159 ccRCC", "159 normal", "207 ccRCC"))]
pal <- c("159 ccRCC" = OI_VERMILLION, "159 normal" = OI_BLUE,
         "207 ccRCC" = "#999999")
x_theme <- theme(axis.text.x = element_text(angle = 30, hjust = 1))

p1 <- ggplot(donor, aes(grp, frac_supp_tam, fill = grp)) +
  geom_boxplot(outlier.size = 0.3, width = 0.6) +
  geom_jitter(width = 0.12, size = 1.1, color = "black") +
  scale_fill_manual(values = pal) + theme_ijms() +
  theme(legend.position = "none") + x_theme +
  labs(x = NULL, y = "suppressive TAM / TAM fraction", title = "Suppressive TAM fraction")

p2 <- ggplot(donor, aes(grp, mean_tam_m2_tam, fill = grp)) +
  geom_boxplot(outlier.size = 0.3, width = 0.6) +
  geom_jitter(width = 0.12, size = 1.1, color = "black") +
  scale_fill_manual(values = pal) + theme_ijms() +
  theme(legend.position = "none") + x_theme +
  labs(x = NULL, y = "mean tam_m2 score (TAM)", title = "TAM m2 score")

p3 <- ggplot(donor, aes(grp, pb_marker_program, fill = grp)) +
  geom_boxplot(outlier.size = 0.3, width = 0.6) +
  geom_jitter(width = 0.12, size = 1.1, color = "black") +
  scale_fill_manual(values = pal) + theme_ijms() +
  theme(legend.position = "none") + x_theme +
  labs(x = NULL, y = "pseudobulk program (mean log2CPM)", title = "Pseudobulk TAM-marker program")

fig <- (p1 | p2 | p3)
save_fig(fig, "Fig_donor_pseudobulk", width_mm = 170, height_mm = 70)
cat("FIGURE_OK\n")
