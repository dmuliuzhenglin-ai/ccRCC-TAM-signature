suppressPackageStartupMessages({library(SCENIC); library(RcisTarget)})
ROOT <- "D:/KIRC_IJMS"
assignInNamespace("getDbAnnotations",
  function(scenicOptions) readRDS(file.path(ROOT,"results/scenic/motif_annot_hgnc.rds")),
  ns="SCENIC")
CIS <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/data/cistarget"
DBS <- c("hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather",
         "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather")
setwd(file.path(ROOT,"results/scenic"))
so <- initializeScenic(org="hgnc", dbDir=CIS, dbs=DBS,
                       datasetTitle="KIRC_myeloid", nCores=1)
for (k in c("aucell_regulons","aucell_rankings","aucell_regulonAUC",
            "aucell_thresholds","aucell_binary_full","aucell_binary_nonDupl",
            "aucell_genesStatsPlot","aucell_thresholdsTxt","tsne_prefix")) {
  cat(k, "->", getIntName(so,k), "\n")
}
