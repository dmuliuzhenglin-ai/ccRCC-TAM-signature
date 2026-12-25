suppressPackageStartupMessages({
  library(SCENIC)
  library(RcisTarget)
})

CIS_DIR <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/data/cistarget"
CACHE <- "D:/KIRC_IJMS/results/scenic/motif_annot_hgnc.rds"

getDbAnnotations_local <- function(scenicOptions) {
  if (file.exists(CACHE)) return(readRDS(CACHE))
  an <- importAnnotations(file.path(CIS_DIR, "motifs-v9-nr.hgnc-m0.001-o0.0.tbl"))
  saveRDS(an, CACHE)
  an
}

assignInNamespace("getDbAnnotations", getDbAnnotations_local, ns = "SCENIC")

setwd("D:/KIRC_IJMS/results/scenic")
so <- initializeScenic(
  org = "hgnc",
  dbDir = CIS_DIR,
  dbs = c("hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather",
          "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather"),
  datasetTitle = "KIRC_test",
  nCores = 4
)
cat("initializeScenic SUCCESS\n")
cat("getDbTfs count:", length(SCENIC:::getDbTfs(so)), "\n")
