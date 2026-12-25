suppressPackageStartupMessages({
  library(SCENIC)
  library(RcisTarget)
})

cat("===== addSignificantGenes methods =====\n")
showMethods("addSignificantGenes")

cat("\n===== method for data.frame (implementation) =====\n")
m <- tryCatch(getMethod("addSignificantGenes", "data.frame"),
              error = function(e) {cat("no data.frame method:", conditionMessage(e), "\n"); NULL})
if (!is.null(m)) print(m@.Data)

cat("\n===== runSCENIC_2_createRegulons source =====\n")
print(getAnywhere("runSCENIC_2_createRegulons"))
