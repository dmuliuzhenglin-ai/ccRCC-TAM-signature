# =============================================================================
# 14_hub_figures.R
# Hub (=signature) gene panels:
#   Fig8a: TCGA tumor vs normal mean expression
#   Fig8b: univariate OS HR (risk-on / protective), scRNA niche annotation
# Vector PDF (cairo, Arial) + 300 dpi PNG.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
set.seed(SEED)

hub <- as.data.table(read.csv(file.path(TDIR, "bulk_hub_validation.csv"),
                              stringsAsFactors = FALSE))

# ---- Fig8a: tumor vs normal mean expression -----------------------------------
ex <- melt(hub, id.vars = "gene",
           measure.vars = c("tcga_mean_tumor", "tcga_mean_normal"),
           variable.name = "group", value.name = "mean_expr")
ex[, group := ifelse(group == "tcga_mean_tumor", "Tumor", "Normal")]
ord <- hub$gene[order(hub$tcga_mean_tumor)]
ex[, gene_f := factor(gene, levels = ord)]
p_ex <- ggplot(ex, aes(gene_f, mean_expr, fill = group)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("Tumor" = OI_VERMILLION, "Normal" = OI_BLUE)) +
  labs(x = NULL, y = "Mean log2 expression", fill = NULL,
       title = "Hub genes: TCGA tumor vs normal") + theme_ijms() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
save_fig(p_ex, "Fig8a_hub_tumor_normal", width_mm = 170, height_mm = 80)

# ---- Fig8b: univariate OS HR -------------------------------------------------
hub[, direction := ifelse(HR_OS > 1, "risk-on", "protective")]
hub[, gene_f := factor(gene, levels = gene[order(HR_OS)])]
p_hr <- ggplot(hub, aes(HR_OS, gene_f, colour = direction)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_point(size = 2) +
  scale_colour_manual(values = c("risk-on" = OI_VERMILLION, "protective" = OI_BLUE)) +
  labs(x = "Univariate OS HR", y = NULL, colour = NULL,
       title = "Hub genes univariate OS association") + theme_ijms()
save_fig(p_hr, "Fig8b_hub_hr", width_mm = 110, height_mm = 90)

cat("\nDONE 14. Hub figures written.\n")
