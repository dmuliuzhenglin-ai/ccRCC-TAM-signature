# Quick raw count / MT distribution exploration (no Seurat object build).
ROOT <- "D:/KIRC_IJMS"
man <- read.csv(file.path(ROOT, "results/tables/scrna_sample_manifest.csv"), stringsAsFactors = FALSE)
man <- man[man$in_main, ]

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

mtx_dir <- file.path(ROOT, "data/raw/scRNA/GSE207493/extracted/GSE207493_scRNA-seq/scRNA-seq__zip")
h5_dir  <- file.path(ROOT, "data/raw/scRNA/GSE159115/extracted/GSE159115_RAW")

res <- list()
for (i in seq_len(nrow(man))) {
  row <- man[i, ]
  if (row$dataset == "GSE207493") {
    d <- file.path(mtx_dir, row$sample_id)
    m <- Read10X(d)
  } else {
    m <- Read10X_h5(file.path(h5_dir, row$file))
  }
  n <- ncol(m)
  mt <- grep("^MT-", rownames(m), value = TRUE)
  pct <- if (length(mt) > 0) 100 * colSums(m[mt, , drop=FALSE]) / colSums(m) else rep(0, n)
  nf <- colSums(m > 0)
  res[[i]] <- data.frame(dataset=row$dataset, sample=row$sample_id, disease=row$disease,
                         cells=n, med_nf=median(nf), med_umi=median(colSums(m)),
                         med_mt=median(pct), p90_mt=quantile(pct,0.9),
                         nf_gt5000=sum(nf>5000), mt_gt25=sum(pct>25), mt_gt35=sum(pct>35))
  rm(m); gc()
  cat(res[[i]]$sample, res[[i]]$cells, "cells\n")
}
out <- do.call(rbind, res)
print(out)
write.csv(out, file.path(ROOT, "results/tables/scrna_raw_count_explore.csv"), row.names = FALSE)
