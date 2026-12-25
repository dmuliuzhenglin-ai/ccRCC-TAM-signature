source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
o <- readRDS("D:/KIRC_IJMS/results/rds/scrna_integrated.rds")
cat("meta cols:\n"); print(colnames(o@meta.data))
cat("dataset class:", class(o$dataset), "| disease:", class(o$disease), "\n")
md <- o@meta.data
print(table(md$dataset, md$disease, useNA = "ifany"))
m2 <- c("LUCAT1","MT1G","XCL1","AURKB","HJURP","TROAP","TPSB2","DLAT","DPEP1",
        "SLC6A3","ALDOB","LILRA4")
cat("M2 present:", sum(m2 %in% rownames(o)), "/12\n")
cat("missing:", paste(setdiff(m2, rownames(o)), collapse = ","), "\n")
cat("TAM counts:\n"); print(table(md$cell_type, md$dataset))
