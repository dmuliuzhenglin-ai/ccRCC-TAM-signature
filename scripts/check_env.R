ip <- rownames(installed.packages())
want <- c("Seurat","SeuratObject","harmony","presto","CellChat","monocle3","slingshot",
          "tradeSeq","WGCNA","glmnet","survival","survminer","timeROC","GSVA","GSEABase",
          "patchwork","ComplexHeatmap","GEOquery","limma","matrixStats","ggplot2","dplyr",
          "data.table","cowplot","clustree","NMF","RColorBrewer","viridis","ggrepel",
          "msigdbr","org.Hs.eg.db","AnnotationDbi","BiocManager","remotes","future",
          "UCell","AUCell","psych","impute","dynamicTreeCut","fastcluster","Hmisc",
          "corrplot","ggpubr","rms","pheatmap","fgsea","clusterProfiler")
for (w in want) {
  cat(sprintf("%-16s %s\n", w, ifelse(w %in% ip, "OK", "MISSING")))
}
cat("---- R version ----\n")
print(R.version.string)
