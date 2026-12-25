# =============================================================================
# 20_model_compare_figure.R
# Model comparison figure: E-MTAB-1980 C-index / AUC with gene count and anchor
# annotation. PDF (cairo, Arial) + 300 dpi PNG.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
set.seed(SEED)

cmp <- as.data.table(read.csv(file.path(TDIR, "bulk_model_comparison.csv"),
                              stringsAsFactors = FALSE))
cmp[, label := paste0(n_genes, " genes", ifelse(n_anchors > 0,
  paste0("; anchor: ", anchor_list), "; no anchor"))]
cmp[, model := factor(model, levels = c("M1", "M2", "M3"))]

# ---- Panel A: E-MTAB C-index -------------------------------------------------
p_a <- ggplot(cmp, aes(model, emtab_cindex, fill = model)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.3f", emtab_cindex)), vjust = -0.6, size = 3.5) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "grey50") +
  scale_fill_manual(values = c(M1 = OI_BLUE, M2 = OI_VERMILLION, M3 = "grey60")) +
  labs(x = NULL, y = "E-MTAB-1980 C-index", title = "Independent ccRCC discrimination",
       fill = NULL) + ylim(0, 0.9) + theme_ijms() +
  theme(legend.position = "none")

# ---- Panel B: E-MTAB AUC 1/3/5y ----------------------------------------------
auc <- melt(cmp, id.vars = c("model", "label"),
            measure.vars = c("emtab_AUC1", "emtab_AUC3", "emtab_AUC5"),
            variable.name = "year", value.name = "AUC")
auc[, year := sub("emtab_AUC", "", year)]
p_b <- ggplot(auc, aes(model, AUC, fill = year)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "grey50") +
  scale_fill_brewer(palette = "Blues") +
  labs(x = NULL, y = "E-MTAB-1980 AUC", title = "E-MTAB-1980 time-dependent AUC",
       fill = "Year") + ylim(0, 1) + theme_ijms()

# ---- Panel C: gene count + anchor annotation table ---------------------------
comp_txt <- cmp[, .(txt = paste0(model, ": ", label)), by = model]
p_c <- ggplot(comp_txt, aes(x = 1, y = 3:1, label = txt)) + geom_text(hjust = 0, size = 3.5) +
  xlim(1, 1.01) + ylim(0.5, 3.5) +
  labs(x = NULL, y = NULL, title = "Model composition") + theme_ijms() +
  theme(axis.text = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())

p <- patchwork::wrap_plots(p_a, p_b, p_c, nrow = 1, widths = c(1, 1.3, 1))
save_fig(p, "Fig_compare_model_performance", width_mm = 240, height_mm = 90)

# ---- Selection record --------------------------------------------------------
sel <- data.frame(
  chosen_model = "M2",
  rule1_gse29609_weight = "lowest weight, reported only, not a veto",
  rule1_gse167573 = "TFE3 non-ccRCC, excluded from selection",
  rule1_braun = "no model reaches threshold, excluded from selection",
  rule2_emtab_direction_correct = "M1 0.712, M2 0.745, M3 0.682 all C-index>0.5 (high=worse), all pass",
  rule3_tiebreak = "anchor>=1 > fewer genes > higher bootstrap frequency > better TCGA fit",
  rule3_detail = "Only M2 retains a cuproptosis anchor (DLAT); M1/M3 retain none. M2 also has best E-MTAB C-index (0.745) and only significant E-MTAB KM (p=0.00054).",
  reasons = "M2 selected: anchor-retaining, 12 genes, best independent ccRCC discrimination on E-MTAB-1980.",
  caveats = "GSE29609 direction inverted in all models (low-weight cohort); GSE167573 null; Braun response AUC ~0.5; no model predicts ICB response.",
  stringsAsFactors = FALSE)
write_csv(sel, "bulk_model_selection")
cat("\nDONE 20.\n")
