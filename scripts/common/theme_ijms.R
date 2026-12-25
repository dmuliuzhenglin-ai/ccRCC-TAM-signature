# =============================================================================
# theme_ijms.R
# Shared IJMS-compliant ggplot theme, palette and figure saver for the
# ccRCC single-cell + bulk project. Source this file at the top of every R
# plotting/analysis script:
#   source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
# =============================================================================

SEED <- 20261224
ROOT <- "D:/KIRC_IJMS"

# ---- Okabe-Ito discrete palette (colour-blind friendly) ---------------------
OI_BLACK       <- "#000000"
OI_ORANGE      <- "#E69F00"
OI_SKYBLUE     <- "#56B4E9"
OI_GREEN       <- "#009E73"
OI_YELLOW      <- "#F0E442"
OI_BLUE        <- "#0072B2"   # low risk / down
OI_VERMILLION  <- "#D55E00"   # high risk / up
OI_PURPLE      <- "#CC79A7"

OI_PALETTE <- c(OI_BLACK, OI_ORANGE, OI_SKYBLUE, OI_GREEN, OI_YELLOW,
                OI_BLUE, OI_VERMILLION, OI_PURPLE)

RISK_COLORS <- c(low = OI_BLUE, high = OI_VERMILLION)

# ---- Fixed cell-type colours (same cell type = same colour everywhere) ------
CELL_COLORS <- c(
  "Tumor/Epithelial" = "#D55E00",
  "T/NK"             = "#0072B2",
  "CD8 T"            = "#56B4E9",
  "CD4 T"            = "#8CC7E8",
  "Treg"             = "#CC79A7",
  "B/Plasma"         = "#009E73",
  "Myeloid"          = "#E69F00",
  "TAM/Macrophage"   = "#F0A862",
  "Monocyte"         = "#C9943C",
  "Mast"             = "#F0E442",
  "Endothelial"      = "#7F7F7F",
  "Fibroblast/CAF"   = "#6A3D9A",
  "Normal epithelial"= "#999999"
)

# ---- ggplot theme -----------------------------------------------------------
theme_ijms <- function(base_size = 8) {
  ggplot2::theme_classic(base_size = base_size, base_family = "Arial") +
    ggplot2::theme(
      text               = ggplot2::element_text(family = "Arial", size = base_size),
      axis.text          = ggplot2::element_text(size = base_size, colour = "black"),
      axis.title         = ggplot2::element_text(size = base_size, colour = "black"),
      axis.line          = ggplot2::element_line(linewidth = 0.4, colour = "black"),
      axis.ticks         = ggplot2::element_line(linewidth = 0.4, colour = "black"),
      legend.text        = ggplot2::element_text(size = base_size),
      legend.title       = ggplot2::element_text(size = base_size),
      legend.key.size    = grid::unit(3.2, "mm"),
      plot.title         = ggplot2::element_text(size = base_size + 1, hjust = 0.5),
      strip.background   = ggplot2::element_blank(),
      strip.text         = ggplot2::element_text(size = base_size, face = "bold"),
      panel.border       = ggplot2::element_blank(),
      plot.margin        = grid::unit(c(2, 2, 2, 2), "mm")
    )
}

# ---- Continuous viridis-like helper -----------------------------------------
cont_scale <- function(option = "D", ...) {
  ggplot2::scale_fill_viridis_c(option = option, ...)
}

# ---- Figure saver: vector PDF (cairo, embedded fonts) + 300 dpi PNG ---------
# width_mm/height_mm in millimetres; common widths: 85 (single), 170 (double)
save_fig <- function(plot, name, width_mm = 85, height_mm = 70,
                     out_dir = file.path(ROOT, "figures")) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
  png_path <- file.path(out_dir, paste0(name, ".png"))
  ggplot2::ggsave(pdf_path, plot, width = w_in, height = h_in,
                  device = grDevices::cairo_pdf)
  ggplot2::ggsave(png_path, plot, width = w_in, height = h_in, dpi = 300,
                  device = ragg::agg_png)
  invisible(c(pdf = pdf_path, png = png_path))
}

# ---- Ensure log/output directories exist ------------------------------------
for (d in c(file.path(ROOT, "results/logs"),
            file.path(ROOT, "results/rds"),
            file.path(ROOT, "results/tables"))) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}
