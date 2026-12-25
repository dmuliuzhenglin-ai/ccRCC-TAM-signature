source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
b <- readRDS(file.path(RDIR, "bulk_immune_drug_braun.rds"))
bm <- b$braun_meta
cat("class:", class(bm), " dim:", dim(bm), "\n")
cn <- colnames(bm)
cat(grep("enefit|ORR|risk|cupro", cn, value = TRUE), sep = "\n")
cat("\nresp_Benefit head:\n"); print(head(bm$resp_Benefit))
