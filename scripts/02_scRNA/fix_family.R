# =============================================================================
# fix_family.R
# Correct the broad-family labels after the RO/macrophages substring bug.
# Recomputes `family` on the already-scored objects (no re-scoring), then
# rebuilds the long table and family x condition summary.
# =============================================================================

source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/02_scRNA/scRNA_utils.R")

SCRIPT <- "fix_family"
log_msg(SCRIPT, "START family repair")

scored_objects <- c(
  macrophages = "scored_macrophages.rds",
  tcells      = "scored_tcells.rds",
  endothelial = "scored_endothelial.rds",
  pericytes   = "scored_pericytes.rds",
  epithelial  = "scored_epithelial.rds"
)

long_all <- list()
for (obj_name in names(scored_objects)) {
  fp <- file.path(RDS_DIR, scored_objects[[obj_name]])
  obj <- readRDS(fp)
  if ("cell_type2" %in% colnames(obj@meta.data)) {
    obj$family <- harmonise_family(obj$cell_type2)
  }
  log_msg(SCRIPT, sprintf("%s: %s", obj_name,
                          paste(names(table(obj$family)), table(obj$family),
                                collapse = " | ")))
  saveRDS(obj, fp)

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
summ <- scores_dt[, .(median_score = median(score),
                      mean_score = mean(score),
                      n_cells = .N),
                  by = .(family, condition, program)]
fwrite(summ, file.path(TAB_DIR, "gse269826_program_scores_summary.csv"))
log_msg(SCRIPT, sprintf("Rebuilt long table %d rows / %d cells",
                       nrow(scores_dt), uniqueN(scores_dt$cell)))
save_session(SCRIPT)
log_msg(SCRIPT, "DONE")
