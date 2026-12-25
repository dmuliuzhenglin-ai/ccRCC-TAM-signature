suppressPackageStartupMessages({
  library(SCENIC)
  library(RcisTarget)
})

cat("===== addSignificantGenes, list method =====\n")
print(getMethod("addSignificantGenes", "list")@.Data)

cat("\n===== createRegulons source (tail, after pruning) =====\n")
src <- capture.output(getAnywhere("runSCENIC_2_createRegulons")@objs[[1]])
n <- length(src)
cat("total lines:", n, "\n")
cat(paste(src[150:n], collapse = "\n"), "\n")
