suppressPackageStartupMessages({
  library(SCENIC)
  library(RcisTarget)
})
ROOT <- "D:/KIRC_IJMS"
ANNOT_CACHE <- file.path(ROOT, "results/scenic/motif_annot_hgnc.rds")
getDbAnnotations_local <- function(scenicOptions) readRDS(ANNOT_CACHE)
assignInNamespace("getDbAnnotations", getDbAnnotations_local, ns = "SCENIC")
CIS_DIR <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/data/cistarget"
DBS <- c("hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather",
         "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather")
setwd(file.path(ROOT, "results/scenic"))
so <- initializeScenic(org="hgnc", dbDir=CIS_DIR, dbs=DBS,
                       datasetTitle="KIRC_myeloid", nCores=1)
for (key in c("genie3ll","tfModules_asDF","tfModules_forEnrichment","motifs_AUC",
              "motifEnrichment_full","motifEnrichment_selfMotifs_wGenes",
              "regulonTargetsInfo","regulons","regulon_incidMat",
              "regulonAUC","regulonBin")) {
  cat(key, "->", getIntName(so, key), "\n")
}
cat("\nStatus current:", so@status$current, "\n")
cat("Default tempdir:", so@settings$tmp, "\n")
