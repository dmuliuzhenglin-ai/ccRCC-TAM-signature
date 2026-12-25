# Probe: v5 assay layer structure, classes, timing. No saving.
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))
suppressPackageStartupMessages(library(Seurat))
pm <- function(...) { cat(...); flush.console() }

t0 <- Sys.time()
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
pm("loaded", round(as.numeric(Sys.time()-t0, units="secs"),1), "s |", ncol(obj), "x", nrow(obj), "\n")

a <- obj[["RNA"]]
pm("assay class:", paste(class(a), collapse=","), "\n")
pm("layers slot class:", paste(class(a@layers), collapse=","), "\n")
if (is.list(a@layers)) {
  pm("layer names:", paste(names(a@layers), collapse=","), "\n")
  for (nm in names(a@layers)) {
    m <- a@layers[[nm]]
    pm("  ", nm, " | class:", paste(class(m), collapse=","), " | dim:", paste(dim(m), collapse="x"), "\n")
  }
} else {
  pm("str layers:\n"); str(a@layers, max.level = 2)
}
pm("assays:", paste(names(obj@assays), collapse=","), "\n")
pm("reductions:", paste(names(obj@reductions), collapse=","), "\n")
gc()
pm("done\n")
