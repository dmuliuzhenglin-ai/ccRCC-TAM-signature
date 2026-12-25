suppressPackageStartupMessages(library(data.table))
base <- "D:/KIRC_IJMS/data/raw/scRNA/GSE159115/extracted"
for (f in c("GSE159115_ccRCC_anno.csv", "GSE159115_chRCC_anno.csv", "GSE159115_normal_anno.csv")) {
  dt <- fread(file.path(base, f), nrows = 5)
  full <- fread(file.path(base, f), select = 1)
  cat("\n=====", f, " (rows ~", nrow(fread(file.path(base, f), select = 1)), ") =====\n")
  cat("columns:", paste(colnames(dt), collapse = ", "), "\n")
  print(dt)
}
