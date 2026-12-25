suppressPackageStartupMessages({ library(Seurat); library(data.table) })
ROOT <- "D:/KIRC_IJMS"
ext <- file.path(ROOT, "data/raw/scRNA/GSE269826/extracted")
rds_files <- list.files(ext, pattern = "\\.rds$", full.names = TRUE)
cat("GSE269826 rds count:", length(rds_files), "\n\n")
for (f in rds_files) {
  nm <- basename(f)
  if (grepl("Cultured", nm)) next
  obj <- readRDS(f)
  cat("==================== ", nm, " ====================\n")
  cat("cells=", ncol(obj), " genes=", nrow(obj), "\n", sep = "")
  md <- obj@meta.data
  for (cc in intersect(c("cell_type1","cell_type2","sample","patient","sample_type2","sample_type3","tumour","tumour_type"), colnames(md))) {
    cat(sprintf("  %s: %s\n", cc, paste(names(table(md[[cc]])), as.integer(table(md[[cc]])), collapse = " | ", sep = "=")))
  }
  cat("\n")
}
cat("==================== GSE159115 anno levels ====================\n")
a <- fread(file.path(ROOT, "data/raw/scRNA/GSE159115/extracted/GSE159115_ccRCC_anno.csv"))
print(table(a$anno))
print(table(a$label))
print(table(a$sample))
