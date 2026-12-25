source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("Cells:", ncol(obj), "\n")
sc <- grep("^score_", colnames(obj@meta.data), value = TRUE)
cat("Score columns:", length(sc), "\n"); print(sc)
cat("Any NA in cupro scores:",
    any(is.na(obj@meta.data[, c("score_cupro_total","score_cupro_transport","score_cupro_tca")])), "\n")
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs/sessionInfo_04b_verify_scores.txt"))
