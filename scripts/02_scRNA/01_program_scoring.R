# =============================================================================
# 01_program_scoring.R
# Load GSE269826 cell-type objects, harmonise broad families and score the
# cuproptosis / disulfidptosis / TAM / exhaustion / Treg / CAF / senescence /
# glycolysis / Kla programs with UCell. Objects are processed one at a time to
# keep memory bounded; scored objects and a combined long table are saved.
# =============================================================================

source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/02_scRNA/scRNA_utils.R")

SCRIPT <- "01_program_scoring"
set.seed(SEED)
log_msg(SCRIPT, "START program scoring")

gene_sets <- load_program_genesets()
log_msg(SCRIPT, sprintf("Loaded %d program gene sets", length(gene_sets)))
for (nm in names(gene_sets)) {
  log_msg(SCRIPT, sprintf("  %s: %d genes", nm, length(gene_sets[[nm]])))
}

# Objects to score (fine cell-type rds). The big epithelial object is included.
object_map <- c(
  macrophages = "GSE269826_Freshbiopsies_macrophages_ccRCC_and_normal_reclustered.rds",
  tcells      = "GSE269826_Freshbiopsies_Tcells_ccRCC_and_normal_reclustered.rds",
  endothelial = "GSE269826_Freshbiopsies_endothelial_ccRCC_and_normal_reclustered.rds",
  pericytes   = "GSE269826_Freshbiopsies_pericytes_ccRCC_and_normal_reclustered.rds",
  epithelial  = "GSE269826_Freshbiopsies_epithelial_reclustered.rds"
)

long_all <- list()

for (obj_name in names(object_map)) {
  fp <- file.path(GSE269826_DIR, object_map[[obj_name]])
  log_msg(SCRIPT, paste("Processing", obj_name, "from", basename(fp)))
  obj <- readRDS(fp)

  # Harmonise broad family and a unified condition label.
  if ("cell_type2" %in% colnames(obj@meta.data)) {
    obj$family <- harmonise_family(obj$cell_type2)
  } else {
    obj$family <- obj_name
  }
  if ("sample_type3" %in% colnames(obj@meta.data)) {
    obj$condition <- obj$sample_type3
  } else if ("sample_type2" %in% colnames(obj@meta.data)) {
    obj$condition <- ifelse(obj$sample_type2 == "N", "N", "ccRCC")
  } else {
    obj$condition <- "unknown"
  }

  before <- ncol(obj)
  obj <- score_programs(obj, gene_sets)
  log_msg(SCRIPT, sprintf("  scored %d cells (%d program columns)",
                         before, sum(grepl("_UCell$", colnames(obj@meta.data)))))

  # Persist the scored object.
  saveRDS(obj, file.path(RDS_DIR, paste0("scored_", obj_name, ".rds")))

  # Collect a long table (cell-level scores + key metadata).
  score_cols <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
  dt <- as.data.table(obj@meta.data[, c("family", "condition", "patient",
                                        "sample", score_cols), drop = FALSE])
  dt[, cell := colnames(obj)]
  dt <- melt(dt, id.vars = c("family", "condition", "patient", "sample", "cell"),
             measure.vars = score_cols, variable.name = "program",
             value.name = "score")
  dt[, program := sub("_UCell$", "", program)]
  dt[, source_object := obj_name]
  long_all[[obj_name]] <- dt
  rm(obj); gc(verbose = FALSE)
}

scores_dt <- rbindlist(long_all, use.names = TRUE, fill = TRUE)
fwrite(scores_dt, file.path(TAB_DIR, "gse269826_program_scores_long.csv"))
log_msg(SCRIPT, sprintf("Saved long score table: %d rows, %d cells",
                       nrow(scores_dt), uniqueN(scores_dt$cell)))

# Per family x condition summary (median scores) for a quick overview.
summ <- scores_dt[, .(median_score = median(score),
                      mean_score = mean(score),
                      n_cells = .N),
                  by = .(family, condition, program)]
fwrite(summ, file.path(TAB_DIR, "gse269826_program_scores_summary.csv"))
log_msg(SCRIPT, "Saved family x condition summary")

save_session(SCRIPT)
log_msg(SCRIPT, "DONE")
