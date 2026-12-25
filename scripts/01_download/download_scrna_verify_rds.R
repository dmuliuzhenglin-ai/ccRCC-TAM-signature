# -*- coding: utf-8 -*-
# download_scrna_verify_rds.R
# Verify a Seurat/RDS object can be read and report class, gene/feature count,
# cell count and metadata column count. Invoked by the Python downloader.
#
# Usage: Rscript download_scrna_verify_rds.R <path-to-rds>
# Prints one JSON object to stdout; never stops on R-side errors (returns
# ok=FALSE with the error message).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat('{"ok": false, "error": "no rds path supplied"}\n')
  quit(save = "no", status = 0)
}
path <- args[1]

result <- list(ok = FALSE, class = NA_character_, nrow = NA_integer_,
               ncol = NA_integer_, meta_ncol = NA_integer_, error = NA_character_)

# Attach SeuratObject/Seurat so S4 classes resolve during readRDS.
suppressWarnings(suppressMessages(tryCatch({
  library(SeuratObject)
}, error = function(e) NULL)))
suppressWarnings(suppressMessages(tryCatch({
  library(Seurat)
}, error = function(e) NULL)))

tryCatch({
  obj <- readRDS(path)
  cl <- paste(class(obj), collapse = ";")
  result$class <- cl
  # Seurat / SeuratObject / SingleCellExperiment / SummarizedExperiment
  if (inherits(obj, "Seurat") || inherits(obj, "SeuratObject")) {
    result$nrow <- nrow(obj)
    result$ncol <- ncol(obj)
    result$meta_ncol <- ncol(obj@meta.data)
  } else if (inherits(obj, "SummarizedExperiment")) {
    result$nrow <- nrow(obj)
    result$ncol <- ncol(obj)
    result$meta_ncol <- ncol(SummarizedExperiment::colData(obj))
  } else if (is.list(obj)) {
    result$nrow <- length(obj)
    result$ncol <- NA_integer_
    result$meta_ncol <- NA_integer_
  } else {
    result$nrow <- length(obj)
  }
  result$ok <- TRUE
}, error = function(e) {
  result$error <- conditionMessage(e)
})

# Minimal JSON encoder (base R only; avoids extra dependencies).
j_escape <- function(x) {
  if (is.na(x)) return("null")
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub('"', '\\"', x, fixed = TRUE)
  paste0('"', x, '"')
}
j_num <- function(x) if (is.na(x) || is.null(x)) "null" else as.character(x)

line <- sprintf(
  '{"ok": %s, "class": %s, "nrow": %s, "ncol": %s, "meta_ncol": %s, "error": %s}',
  if (result$ok) "true" else "false",
  j_escape(result$class),
  j_num(result$nrow), j_num(result$ncol), j_num(result$meta_ncol),
  j_escape(result$error)
)
cat(line, "\n")
