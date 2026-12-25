suppressPackageStartupMessages(library(data.table))
WD <- "D:/KIRC_IJMS/results/scenic"
tf <- readRDS(file.path(WD, "int/1.6_tfModules_asDF.Rds"))
cat("class:", class(tf), "\n")
cat("dim:", dim(tf), "\n")
cat("names:", names(tf), "\n")
print(head(tf, 5))
cat("\nUnique TF:", length(unique(tf$TF)), "\n")
cat("Unique Target:", length(unique(tf$Target)), "\n")
if ("method" %in% names(tf)) cat("methods:", paste(unique(tf$method), collapse = ","), "\n")
if ("weight" %in% names(tf)) {
  cat("weight range:", range(tf$weight, na.rm = TRUE), "\n")
  cat("weight >= 0.001 count:", sum(tf$weight >= 0.001, na.rm = TRUE), "\n")
}
# How many targets per TF
z <- as.data.table(tf)[, .N, by = TF][order(-N)]
cat("\nTop TFs by module size:\n")
print(head(z, 10))
