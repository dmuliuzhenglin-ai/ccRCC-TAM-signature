source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
p <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
m <- p$meta
cat("meta cols:\n"); print(colnames(m))
cat("\ntype table:\n"); print(table(m$type, useNA="ifany"))
cat("\nvital_status:\n"); print(table(m$vital_status, useNA="ifany"))
cat("\npathologic_stage:\n"); print(table(m$pathologic_stage, useNA="ifany"))
cat("\ngrade:\n"); print(table(m$neoplasm_histologic_grade, useNA="ifany"))
cat("\ngender:\n"); print(table(m$gender, useNA="ifany"))
cat("\nOS:", sum(!is.na(m$OS)), " events:", sum(m$OS==1, na.rm=TRUE), " OS.time range:",
    range(m$OS.time, na.rm=TRUE), "\n")
cat("\nDSS events:", sum(m$DSS==1,na.rm=TRUE), " PFI events:", sum(m$PFI==1,na.rm=TRUE), "\n")
cat("\nlog2expr dim:", dim(p$log2expr), " counts dim:", dim(p$counts), "\n")
cat("genes in cupro set present:", sum(CUPROPTOSIS_GENES %in% rownames(p$log2expr)), "/", length(CUPROPTOSIS_GENES), "\n")
