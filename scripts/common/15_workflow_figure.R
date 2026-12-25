# =============================================================================
# 15_workflow_figure.R
# Graphical study design / workflow overview (Fig. 1). Three columns:
# data sources -> integrated analysis (scRNA + bulk) -> outputs.
# Vector PDF + 300 dpi PNG.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
suppressPackageStartupMessages({library(ggplot2); library(data.table)})

# Boxes: x, y, width, height, label, fill
boxes <- rbindlist(list(
  # column 1: data
  data.table(x = 1, y = 8.2, w = 1.7, h = 1.25, fill = OI_BLUE,
             label = "scRNA\nGSE269826\nGSE159115\nGSE207493"),
  data.table(x = 1, y = 5.0, w = 1.7, h = 1.25, fill = OI_BLUE,
             label = "Bulk\nTCGA-KIRC\nE-MTAB-1980\nGSE29609"),
  data.table(x = 1, y = 2.0, w = 1.7, h = 0.8, fill = OI_BLUE,
             label = "ICB cohort\nCheckMate 025\n(Braun 2020)"),
  # column 2: scRNA analysis
  data.table(x = 4, y = 8.2, w = 2.0, h = 0.9, fill = OI_GREEN,
             label = "Cell annotation\ncuproptosis program\nscoring (UCell)"),
  data.table(x = 4, y = 6.6, w = 2.0, h = 0.8, fill = OI_GREEN,
             label = "Suppressive TAM\nsubclustering"),
  data.table(x = 4, y = 5.2, w = 2.0, h = 0.8, fill = OI_GREEN,
             label = "CellChat\nmonocle3 trajectory"),
  # column 2: bulk analysis
  data.table(x = 4, y = 3.6, w = 2.0, h = 0.8, fill = OI_ORANGE,
             label = "DEG / WGCNA\nunivariable Cox"),
  data.table(x = 4, y = 2.2, w = 2.0, h = 0.8, fill = OI_ORANGE,
             label = "LASSO + multivariable\nCox signature"),
  # column 3: outputs
  data.table(x = 7, y = 7.4, w = 1.8, h = 0.9, fill = OI_VERMILLION,
             label = "13-gene\ncuproptosis-TAM\nsignature"),
  data.table(x = 7, y = 4.6, w = 1.8, h = 0.9, fill = OI_VERMILLION,
             label = "Prognosis +\nexternal validation\nnomogram"),
  data.table(x = 7, y = 1.9, w = 1.8, h = 0.8, fill = OI_VERMILLION,
             label = "Immune / checkpoint\nICB association")))

# Arrows between boxes (x1,y1 -> x2,y2)
arrows <- rbindlist(list(
  data.table(x1 = 1.85, y1 = 8.2, x2 = 3.0, y2 = 8.2),
  data.table(x1 = 4, y1 = 7.75, x2 = 4, y2 = 7.0),
  data.table(x1 = 4, y1 = 6.2, x2 = 4, y2 = 5.6),
  data.table(x1 = 1.85, y1 = 5.0, x2 = 3.0, y2 = 3.6),
  data.table(x1 = 4, y1 = 3.2, x2 = 4, y2 = 2.6),
  data.table(x1 = 5.0, y1 = 6.0, x2 = 6.1, y2 = 7.2),
  data.table(x1 = 5.0, y1 = 2.2, x2 = 6.1, y2 = 4.4),
  data.table(x1 = 1.85, y1 = 2.0, x2 = 3.0, y2 = 2.2),
  data.table(x1 = 5.0, y1 = 2.2, x2 = 6.1, y2 = 1.9)))

p <- ggplot() +
  geom_rect(data = boxes,
            aes(xmin = x - w/2, xmax = x + w/2,
                ymin = y - h/2, ymax = y + h/2),
            fill = boxes$fill, colour = "white", linewidth = 0.5, alpha = 0.9) +
  geom_text(data = boxes, aes(x, y, label = label),
            size = 2.4, colour = "white", fontface = "bold") +
  geom_segment(data = arrows, aes(x1, y1, xend = x2, yend = y2),
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"),
               colour = "grey30", linewidth = 0.35) +
  annotate("text", x = 1, y = 9.4, label = "Data", fontface = "bold", size = 3) +
  annotate("text", x = 4, y = 9.4, label = "Integrated analysis",
           fontface = "bold", size = 3) +
  annotate("text", x = 7, y = 9.4, label = "Outputs", fontface = "bold", size = 3) +
  xlim(0, 8) + ylim(0.8, 9.8) +
  theme_void(base_family = "Arial") +
  theme(plot.margin = unit(c(2, 2, 2, 2), "mm"))

save_fig(p, "Fig1_study_workflow", width_mm = 170, height_mm = 130)
cat("\nDONE 15. Workflow figure written.\n")
