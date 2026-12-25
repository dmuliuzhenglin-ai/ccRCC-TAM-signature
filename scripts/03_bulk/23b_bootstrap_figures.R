# =============================================================================
# 23b_bootstrap_figures.R
# Figures for M2 bootstrap stability: selection frequency + coefficient distribution.
# Reads checkpoint/final RDS/CSV produced by 23_M2_bootstrap_stability.R.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
})

gsum <- read.csv(file.path(TDIR, "bulk_M2_bootstrap_gene_summary.csv"),
                 stringsAsFactors = FALSE)
glong <- read.csv(file.path(TDIR, "bulk_M2_bootstrap_gene_coef.csv"),
                  stringsAsFactors = FALSE)
gsum <- as.data.table(gsum); glong <- as.data.table(glong)
gsum[, gene_f := factor(gene, levels = gene[order(freq)])]
glong[, gene_f := factor(gene, levels = gsum$gene[order(gsum$freq)])]

# ---- Fig: selection frequency with Wilson 95% CI ----------------------------
p_freq <- ggplot(gsum, aes(freq, gene_f, colour = factor(full_sign))) +
  geom_point(size = 2.2) +
  geom_errorbarh(aes(xmin = freq_CI_low, xmax = freq_CI_high), height = 0.2) +
  scale_colour_manual(values = c("-1" = OI_BLUE, "1" = OI_VERMILLION),
                      labels = c("-1" = "protective", "1" = "risk-on"),
                      name = "Full-sample sign") +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "Bootstrap selection frequency", y = NULL,
       title = "M2 12-gene bootstrap selection frequency (B)") +
  theme_ijms()
save_fig(p_freq, "Fig_M2_bootstrap_freq", width_mm = 120, height_mm = 90)

# ---- Fig: bootstrap coefficient distribution (0 = not selected) -------------
p_coef <- ggplot(glong, aes(gene_f, coef, fill = factor(sign(coef)))) +
  geom_boxplot(width = 0.6, outlier.size = 0.4, alpha = 0.85) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  scale_fill_manual(values = c("-1" = OI_BLUE, "0" = "grey80", "1" = OI_VERMILLION),
                    labels = c("-1" = "negative", "0" = "not selected", "1" = "positive"),
                    name = "Coefficient") +
  labs(x = NULL, y = "Bootstrap Cox coefficient",
       title = "M2 bootstrap coefficient distribution (0 = gene absent)") +
  theme_ijms() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_coef, "Fig_M2_bootstrap_coef", width_mm = 140, height_mm = 90)

cat("[23b] figures written\n")
