# =============================================================================
# bulk_common.R — shared helpers for the ccRCC bulk analysis pipeline (03_bulk)
# Sourced by every numbered bulk script. Do not run standalone.
# Anchor: cuproptosis (see docs/topic_decision.md). Seed 20261224.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")

ROOT   <- "D:/KIRC_IJMS"
RAW    <- file.path(ROOT, "data/raw")
RDIR   <- file.path(ROOT, "results/rds")
TDIR   <- file.path(ROOT, "results/tables")
FDIR   <- file.path(ROOT, "figures")
LDIR   <- file.path(ROOT, "results/logs")
for (d in c(RDIR, TDIR, FDIR, LDIR)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

# ---- Reproducibility --------------------------------------------------------
set.seed(SEED)

# ---- Analysis thresholds (declared up front, no magic numbers) --------------
DEG_LOG2FC   <- 0.5
DEG_FDR      <- 0.05
EXPR_CPM     <- 0.5        # min CPM threshold for low-expression filter
WGCNA_MIN_MODULE  <- 30
WGCNA_MERGE_CUT   <- 0.25
WGCNA_POWER_TRY   <- 1:20
COX_P_CUTOFF <- 0.05       # univariate Cox candidate threshold (before LASSO)
LASSO_FOLDS  <- 5
PERM_N       <- 1000

# ---- Reference gene sets ----------------------------------------------------
ref_genes <- read.csv(file.path(ROOT, "data/reference/reference_genes.csv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
get_set <- function(category) unique(ref_genes$gene[ref_genes$category == category])

CUPROPTOSIS_GENES <- get_set("anchor_cuproptosis")
# Copper homeostasis/transport vs lipoylated-TCA execution (per topic_decision §3)
COPPER_TRANSPORT  <- c("SLC31A1", "ATP7A", "ATP7B", "ATOX1")
LIPOYL_TCA        <- c("FDX1", "LIAS", "LIPT1", "DLAT", "DLD", "DLST", "PDHA1", "PDHB")

TAM_M2      <- get_set("tam_m2")
CD8_EXH     <- get_set("cd8_exhaustion")
TREG_GENES  <- get_set("treg")
CAF_GENES   <- get_set("caf")
CHECKPOINT_GENES <- c("PDCD1","CD274","PDCD1LG2","CTLA4","LAG3","HAVCR2","TIGIT",
                      "BTLA","IDO1","IDO2","TIMD4","VSIR","KLRC1","CD160","LGALS9")

# ---- Barcode normalisation: 15-char TCGA sample barcode ---------------------
norm_barcode <- function(x) {
  x <- trimws(x)
  # keep 15-char sample barcode (e.g. TCGA-CW-5584-01A -> TCGA-CW-5584-01)
  if (grepl("^TCGA", x)) substr(x, 1, 15) else x
}
barcode_type <- function(bc) {
  code <- substr(bc, 14, 15)
  switch(code, "01" = "tumor", "05" = "tumor", "11" = "normal", "unknown")
}

# ---- Logging: mirror console to a per-script log file -----------------------
start_log <- function(script_name) {
  logf <- file.path(LDIR, paste0(script_name, ".log"))
  con <- file(logf, open = "wt")
  sink(con, split = TRUE)
  cat("bulk pipeline run:", format(Sys.time()), "\n")
  cat("seed:", SEED, "\n")
  invisible(con)
}
end_log <- function(con, script_name) {
  cat("\n===== sessionInfo =====\n")
  print(sessionInfo())
  sink(); close(con)
  si <- file.path(LDIR, paste0("sessionInfo_", script_name, ".txt"))
  writeLines(capture.output(sessionInfo()), si)
}

# ---- Save helpers ------------------------------------------------------------
save_rds <- function(obj, name) saveRDS(obj, file.path(RDIR, paste0(name, ".rds")))
write_csv <- function(df, name) write.csv(df, file.path(TDIR, paste0(name, ".csv")),
                                         row.names = FALSE, fileEncoding = "UTF-8")
