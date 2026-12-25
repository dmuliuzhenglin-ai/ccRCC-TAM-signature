suppressPackageStartupMessages(library(data.table))
base <- "D:/KIRC_IJMS/data/raw/scRNA/GSE159115/extracted"
cc <- fread(file.path(base, "GSE159115_ccRCC_anno.csv"))
cat("ccRCC total cells:", nrow(cc), "\n")
cat("\nanno distribution:\n"); print(cc[, .N, by = anno][order(-N)])
cat("\nsample distribution:\n"); print(cc[, .N, by = sample][order(-N)])
cat("\npatient distribution:\n"); print(cc[, .N, by = patient][order(-N)])
cat("\nanno x sample (Macro focus):\n")
print(dcast(cc[, .N, by = .(anno, sample)], anno ~ sample, value.var = "N", fill = 0))

# Check barcode format consistency with h5 files
cat("\nfirst barcodes:", paste(head(cc$cell, 3), collapse = " | "), "\n")
# Check whether h5 sample names map
cat("samples in cc table:", paste(sort(unique(cc$sample)), collapse = ", "), "\n")
