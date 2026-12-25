# =============================================================================
# scRNA_utils.R
# Shared helpers for the 02_scRNA module: program gene-set loading, unified
# cell-type harmonisation, logging and environment setup.
# Source after theme_ijms.R.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(data.table)
  library(dplyr)
})

# ---- Named constants (no magic numbers downstream) -------------------------
ROOT <- "D:/KIRC_IJMS"
SEED <- 20261224
GSE269826_DIR <- file.path(ROOT, "data/raw/scRNA/GSE269826/extracted")
GSE159115_DIR <- file.path(ROOT, "data/raw/scRNA/GSE159115/extracted")
REFERENCE_CSV <- file.path(ROOT, "data/reference/reference_genes.csv")

RDS_DIR <- file.path(ROOT, "results/rds")
TAB_DIR <- file.path(ROOT, "results/tables")
LOG_DIR <- file.path(ROOT, "results/logs")
for (d in c(RDS_DIR, TAB_DIR, LOG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Program gene sets to score (categories present in reference_genes.csv)
PROGRAM_CATEGORIES <- c(
  cuproptosis      = "anchor_cuproptosis",
  disulfidptosis   = "anchor_disulfidptosis",
  tam_m2           = "tam_m2",
  cd8_exhaustion   = "cd8_exhaustion",
  treg             = "treg",
  caf              = "caf",
  senescence_sasp  = "anchor_senescence_sasp",
  lactate_glycolysis = "lactate_glycolysis"
)

# ---- Load program gene sets -------------------------------------------------
load_program_genesets <- function(reference_csv = REFERENCE_CSV) {
  ref <- fread(reference_csv)
  sets <- list()
  for (nm in names(PROGRAM_CATEGORIES)) {
    genes <- unique(ref[category == PROGRAM_CATEGORIES[[nm]], gene])
    sets[[nm]] <- genes
  }
  # Kla machinery (writers/erasers/readers) grouped together
  kla <- ref[grepl("^kla_", category), unique(gene)]
  sets[["kla_machinery"]] <- kla
  sets
}

# ---- Score a Seurat object with UCell (rank-based, robust to set size) ------
# Returns the Seurat object with <program>_UCell metadata columns.
score_programs <- function(obj, gene_sets, suffix = "_UCell") {
  set.seed(SEED)
  avail <- lapply(gene_sets, function(g) intersect(g, rownames(obj)))
  keep <- lengths(avail) >= 2
  if (!all(keep)) {
    message("Programs with <2 observed genes skipped: ",
            paste(names(avail)[!keep], collapse = ", "))
  }
  avail <- avail[keep]
  obj <- AddModuleScore_UCell(obj, features = avail, name = suffix, ncores = 1)
  obj
}

# ---- Long data.table of program scores for statistical comparisons ---------
program_scores_long <- function(obj, group_col, cell_id_col = "cell") {
  score_cols <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
  dt <- as.data.table(obj@meta.data[, c(group_col, score_cols), drop = FALSE])
  dt[, (cell_id_col) := colnames(obj)]
  melt(dt, id.vars = c(group_col, cell_id_col),
       measure.vars = score_cols, variable.name = "program",
       value.name = "score")[, program := sub("_UCell$", "", program)]
}

# ---- Harmonise broad cell families across datasets --------------------------
# Maps the fine cell_type2 labels to the fixed CELL_COLORS families.
# Uses exact matching (not loose regex) so short labels such as "RO" cannot be
# matched inside another word (e.g. the "ro" in "macrophages").
FAMILY_MAP <- c(
  # myeloid
  macrophages = "TAM/Macrophage",
  # lymphocytes
  Tcells = "T/NK", NKcells = "T/NK",
  Bcells = "B/Plasma",
  "mast cells" = "Mast",
  # stromal / vascular
  endothelial = "Endothelial",
  pericytes = "Fibroblast/CAF", VSMC = "Fibroblast/CAF",
  # epithelial / tumor / normal nephron
  ccRCC = "Tumor/Epithelial", pRCC = "Tumor/Epithelial", RO = "Tumor/Epithelial",
  Proliferating = "Tumor/Epithelial", Podocytes = "Tumor/Epithelial",
  Parietal = "Tumor/Epithelial", Proximal = "Tumor/Epithelial",
  Loop_of_Henle = "Tumor/Epithelial", Distal = "Tumor/Epithelial",
  Unclassified = "Tumor/Epithelial", epithelial = "Tumor/Epithelial",
  glomerular = "Tumor/Epithelial",
  unknown = "Other"
)

harmonise_family <- function(cell_type2) {
  x <- as.character(cell_type2)
  out <- FAMILY_MAP[x]
  out[is.na(out)] <- "Other"
  unname(out)
}

# ---- Simple logger ----------------------------------------------------------
log_msg <- function(script, msg) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line <- sprintf("[%s] %s", ts, msg)
  cat(line, "\n")
  write(line, file = file.path(LOG_DIR, paste0(script, ".log")), append = TRUE)
}

# ---- Save sessionInfo at script end -----------------------------------------
save_session <- function(script) {
  writeLines(capture.output(sessionInfo()),
             file.path(LOG_DIR, paste0("sessionInfo_", script, ".txt")))
}
