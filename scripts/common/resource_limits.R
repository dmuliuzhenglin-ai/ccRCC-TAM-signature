# =============================================================================
# resource_limits.R
# Hard resource guard for the ccRCC project on a 25.8 GB Windows machine.
# Source at the VERY TOP of every R script (before loading heavy libraries).
# The matching environment variables must also be set in the launching
# PowerShell command: OMP_NUM_THREADS=2, OPENBLAS_NUM_THREADS=2, MKL_NUM_THREADS=2
# =============================================================================

SEED <- 20261224
set.seed(SEED)

# Limit data.table threads if present.
if (requireNamespace("data.table", quietly = TRUE)) {
  suppressWarnings(data.table::setDTthreads(2))
}

# Limit BLAS / OpenMP threads if RhpcBLASctl is available; never error out if not.
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  try(RhpcBLASctl::blas_set_num_threads(2), silent = TRUE)
  try(RhpcBLASctl::omp_set_num_threads(2), silent = TRUE)
}

# Muffle multi-threaded libraries where controllable.
invisible(suppressWarnings(try({
  if (requireNamespace("RcppParallel", quietly = TRUE))
    RcppParallel::setThreadOptions(numThreads = 2)
}, silent = TRUE)))

# Convenience: report R memory (Windows) and run GC.
mem_report <- function() {
  out <- list()
  if (.Platform$OS.type == "windows") {
    out$R_MB <- tryCatch(round(memory.size(max = FALSE), 1), error = function(e) NA)
  }
  g <- gc(reset = FALSE, full = TRUE)
  out$gc_used_MB <- round(sum(g[, 2]), 1)
  out
}

clean <- function(...) {
  rm(..., envir = .GlobalEnv)
  invisible(gc(full = TRUE))
}
