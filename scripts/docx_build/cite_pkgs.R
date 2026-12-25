suppressPackageStartupMessages({
  library(metafor)
  library(survival)
})
cat("=== R version ===\n")
cat(R.version.string, "\n")
for (pkg in c("metafor", "survival")) {
  cat("\n=== citation:", pkg, " ===\n")
  print(citation(pkg), style = "text")
  cat("\n--- packageVersion:", as.character(packageVersion(pkg)), " ---\n")
}
