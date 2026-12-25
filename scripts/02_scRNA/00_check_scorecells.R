suppressPackageStartupMessages(library(SCENIC))
for (fname in c("runSCENIC_3_scoreCells", "runSCENIC_4_aucell_binarize")) {
  fn <- getFromNamespace(fname, "SCENIC")
  src <- deparse(fn, width.cutoff = 500)
  outf <- paste0("D:/KIRC_IJMS/results/logs/", fname, "_dump.R")
  writeLines(src, outf)
  cat("==== ", fname, " (", length(src), "lines) ====\n")
  # show only lines mentioning cores/parallel/register
  hits <- grep("nCores|Multicore|Snow|register|bplapply|mclapply|foreach|doParallel", src)
  cat(paste(src[hits], collapse = "\n"), "\n\n")
}
