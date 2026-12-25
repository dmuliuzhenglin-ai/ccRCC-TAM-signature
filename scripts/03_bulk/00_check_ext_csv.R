source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
for (f in c("bulk_external_risk_gse29609", "bulk_external_risk_gse167573")) {
  d <- read.csv(file.path(TDIR, paste0(f, ".csv")), stringsAsFactors = FALSE)
  cat("\n", f, " dim:", dim(d), "\n")
  cat("cols:", paste(colnames(d), collapse = ","), "\n")
  print(head(d, 3))
  cat("NA os_time:", sum(is.na(d$os_time)), " NA OS:", sum(is.na(d$OS)), "\n")
  cat("os_time range:", range(d$os_time, na.rm = TRUE), "\n")
}
