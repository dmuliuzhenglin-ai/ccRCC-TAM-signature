source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
library(survival)
p <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
m <- p$meta; expr <- p$log2expr; tum <- rownames(m)[m$type=="tumor"]
X <- expr[, tum]; mm <- m[tum,]
ok <- !is.na(mm$OS.time)&!is.na(mm$OS)&mm$OS.time>0
fit <- coxph(Surv(mm$OS.time[ok], mm$OS[ok]) ~ X["COL7A1", ok])
s <- summary(fit)
print(s$coef)
cat("--- conf.int ---\n"); print(s$conf.int)
cat("colnames conf.int:", colnames(s$conf.int), "\n")
