source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("Cells:", ncol(obj), "| genes:", nrow(obj), "\n")
cat("Reductions:", paste(names(obj@reductions), collapse = ","), "\n")
cat("Layers:", paste(names(obj[["RNA"]]@layers), collapse = ","), "\n")
ct <- obj$cell_type
cat("NA cell_type:", sum(is.na(ct)), "\n")
print(table(ct, useNA = "ifany"))
cat("\ncell_type x disease:\n")
print(table(ct, obj$disease, useNA = "ifany"))
score_cols <- grep("^score_", colnames(obj@meta.data), value = TRUE)
cat("\nScore columns:", length(score_cols), "\n")
print(score_cols)
cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs/sessionInfo_03b_verify_annotate.txt"))
