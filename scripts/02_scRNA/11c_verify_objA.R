source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
library(Seurat)
o <- readRDS("D:/KIRC_IJMS/results/rds/scrna_projection_GSE159115.rds")
md <- o@meta.data
cat("cells:", ncol(o), "| genes:", nrow(o), "\n")
print(table(md$disease, useNA="ifany"))
print(table(md$supp_state, useNA="ifany"))
cat("score_M2 range:", round(min(md$score_M2,na.rm=TRUE),4), round(max(md$score_M2,na.rm=TRUE),4),
    "| NA:", sum(is.na(md$score_M2)), "\n")
tam <- md[md$cell_type=="TAM/Macrophage",]
cat("TAM:", nrow(tam), "| state in TAM:", sum(tam$supp_state),
    "| frac:", round(mean(tam$supp_state),4), "\n")
cat("VERIFY_A_OK\n")
