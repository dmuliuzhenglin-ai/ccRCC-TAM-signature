suppressPackageStartupMessages({
  library(SCENIC)
  library(RcisTarget)
})

cat("===== .addSignificantGenes (internal) =====\n")
print(getAnywhere(".addSignificantGenes"))

cat("\n===== createRegulons body lines 140+ =====\n")
fn <- getFromNamespace("runSCENIC_2_createRegulons", "SCENIC")
src <- capture.output(fn)
n <- length(src)
cat("total lines:", n, "\n")
cat(paste(src[140:n], collapse = "\n"), "\n")
