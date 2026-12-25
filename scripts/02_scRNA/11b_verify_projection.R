source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
library(Seurat)
for (f in c("scrna_projection_GSE159115.rds","scrna_projection_GSE207493.rds")) {
  p <- file.path("D:/KIRC_IJMS/results/rds", f)
  o <- readRDS(p)
  md <- o@meta.data
  cat("\n===", f, "===\n")
  cat("cells:", ncol(o), "| genes:", nrow(o), "\n")
  cat("meta cols:", paste(colnames(md), collapse=", "), "\n")
  for (col in c("score_M2","supp_state","score_tam_m2","disease","dataset","cell_type")) {
    cat(col, ":", col %in% colnames(md), "\n")
  }
  if ("disease" %in% colnames(md)) print(table(md$disease, useNA="ifany"))
  if ("supp_state" %in% colnames(md)) print(table(md$supp_state, useNA="ifany"))
  cat("score_M2 range:", round(min(md$score_M2,na.rm=TRUE),4), round(max(md$score_M2,na.rm=TRUE),4),
      "| NA:", sum(is.na(md$score_M2)), "\n")
  if ("score_tam_m2" %in% colnames(md))
    cat("score_tam_m2 range:", round(min(md$score_tam_m2,na.rm=TRUE),4), round(max(md$score_tam_m2,na.rm=TRUE),4), "\n")
  rm(o); clean()
}
cat("\nVERIFY_OK\n")
