suppressPackageStartupMessages({
  library(SCENIC)
  library(RcisTarget)
  library(BiocParallel)
})
cat("R arch:", R.version$arch, "\n")
cat("memory.limit:", memory.limit(), "MB\n\n")

cat("===== addSignificantGenes source =====\n")
print(getAnywhere("addSignificantGenes"))

cat("\n===== bplayout / default backend =====\n")
cat("registered:", names(registered()), "\n")
cat("bpparam class:", class(bpparam())[1], "\n")

cat("\n===== MulticoreParam / SnowParam availability =====\n")
cat("MulticoreParam(8) ->", tryCatch(class(MulticoreParam(8))[1],
                                    warning = function(w) conditionMessage(w),
                                    error = function(e) conditionMessage(e)), "\n")
cat("SnowParam(8) ->", tryCatch(class(SnowParam(8))[1],
                                error = function(e) conditionMessage(e)), "\n")
