# =============================================================================
# 06_scenic.R
# SCENIC single-cell regulatory network on the 4,142 myeloid (macrophage) cells:
#   GENIE3 co-expression modules -> RcisTarget motif enrichment/regulons ->
#   AUCell regulon activity scoring -> per-cluster / per-state comparison.
# Local hg38 mc9nr cisTarget databases are used (no download).
# Outputs:
#   results/rds/scenic_regulons.rds        (regulon gene lists)
#   results/rds/scenic_regulon_auc.rds     (regulon AUC object)
#   results/tables/scenic_regulon_by_cluster.csv
#   results/tables/scenic_regulon_state_specific.csv
#   results/tables/scenic_regulon_sizes.csv
# =============================================================================

script <- "06_scenic"
t0 <- Sys.time()

suppressPackageStartupMessages({
  library(Seurat)
  library(SCENIC)
  library(RcisTarget)
  library(AUCell)
  library(GENIE3)
  library(data.table)
})

set.seed(20261224)

ROOT <- "D:/KIRC_IJMS"
RDS_DIR <- file.path(ROOT, "results/rds")
TAB_DIR <- file.path(ROOT, "results/tables")
LOG_DIR <- file.path(ROOT, "results/logs")
SCENIC_WD <- file.path(ROOT, "results/scenic")
for (d in c(RDS_DIR, TAB_DIR, LOG_DIR, SCENIC_WD)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Local cisTarget databases (verified to load in RcisTarget).
CIS_DIR <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/data/cistarget"
DBS <- c(
  "hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather",
  "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather"
)
ANNOT_CACHE <- file.path(SCENIC_WD, "motif_annot_hgnc.rds")
NCORES <- 8

log_msg <- function(...) {
  ts <- format(Sys.time(), "%H:%M:%S")
  line <- sprintf("[%s] %s", ts, paste(...))
  cat(line, "\n")
  write(line, file = file.path(LOG_DIR, paste0(script, ".log")), append = TRUE)
}

# ---- Patch getDbAnnotations -------------------------------------------------
# The bundled RcisTarget lazy data stores its object as "motifAnnotations",
# while SCENIC's getDbAnnotations() evaluates "motifAnnotations_hgnc". Replace
# the (already exported-in-namespace) function with one that reads the local
# motif .tbl via importAnnotations(), cached as RDS.
getDbAnnotations_local <- function(scenicOptions) {
  if (file.exists(ANNOT_CACHE)) return(readRDS(ANNOT_CACHE))
  an <- importAnnotations(file.path(CIS_DIR,
                                    "motifs-v9-nr.hgnc-m0.001-o0.0.tbl"))
  saveRDS(an, ANNOT_CACHE)
  an
}
assignInNamespace("getDbAnnotations", getDbAnnotations_local, ns = "SCENIC")

# ---- 1. Load myeloid object and build log-normalised expression matrix ------
log_msg("Loading myeloid object ...")
obj <- readRDS(file.path(RDS_DIR, "myeloid_subclustered.rds"))
exprMatrix <- as.matrix(GetAssayData(obj, layer = "data"))
log_msg("Expression matrix:", nrow(exprMatrix), "genes x", ncol(exprMatrix), "cells")

md <- obj@meta.data
cellInfo <- data.frame(
  cluster = as.character(md[["seurat_clusters"]]),
  state = as.character(md[["myeloid_annotation"]]),
  condition = as.character(md[["condition"]]),
  row.names = colnames(obj)
)
print(table(cellInfo$state))

# ---- 2. Initialize SCENIC ----------------------------------------------------
setwd(SCENIC_WD)
scenicOptions <- initializeScenic(
  org = "hgnc", dbDir = CIS_DIR, dbs = DBS,
  datasetTitle = "KIRC_myeloid", nCores = NCORES
)
scenicOptions@inputDatasetInfo$cellInfo <- "int/cellInfo.Rds"
saveRDS(cellInfo, file = file.path(SCENIC_WD, "int", "cellInfo.Rds"))

# ---- 3. Filter genes ---------------------------------------------------------
# Keep reliably-detected genes only. These thresholds still retain several
# thousand genes including all key regulators; lowly detected genes contribute
# little to stable network inference. RcisTarget motif enrichment is independent
# of this filter.
genesKept <- geneFiltering(exprMatrix, scenicOptions,
                           minCountsPerGene = 10 * 0.01 * ncol(exprMatrix),
                           minSamples = ncol(exprMatrix) * 0.03)
log_msg("Genes retained after filtering:", length(genesKept))
exprMatrix_filtered <- exprMatrix[genesKept, , drop = FALSE]

# ---- 4. GENIE3 co-expression network (most expensive step) ------------------
# 300 trees already give stable TF-target link rankings (default is 1000).
genie3ll_path <- getIntName(scenicOptions, "genie3ll")
if (file.exists(genie3ll_path)) {
  # A completed GENIE3 run is already on disk (the merged link list), so do not
  # re-run it (runGenie3 would otherwise stop on resumePreviousRun = TRUE).
  log_msg("GENIE3 link list already exists; skipping GENIE3.")
} else {
  log_msg("Running GENIE3 (nCores =", NCORES, ", nTrees = 300, resume = TRUE) ...")
  # Resume keeps the parts already written and only computes the remaining ones.
  runGenie3(exprMatrix_filtered, scenicOptions, nParts = 10, nTrees = 300,
            resumePreviousRun = TRUE)
  log_msg("GENIE3 finished.")
}

# ---- 5. Co-expression modules -> regulons (motif enrichment) ----------------
scenicOptions <- runSCENIC_1_coexNetwork2modules(scenicOptions)
# coexMethods is left NULL on purpose: in this SCENIC version the module "method"
# column stores the module-selection rule (w0.001, top50, ...), not the coex
# tool name, so filtering on "GENIE3" would wrongly drop every module.
scenicOptions <- runSCENIC_2_createRegulons(scenicOptions)
log_msg("Regulons created.")

# ---- 6. AUCell regulon activity ----------------------------------------------
scenicOptions <- runSCENIC_3_scoreCells(scenicOptions, exprMatrix, skipTsne = TRUE)
scenicOptions <- runSCENIC_4_aucell_binarize(scenicOptions, skipTsne = TRUE)
log_msg("AUCell scoring and binarisation finished.")

# ---- 7. Post-processing ------------------------------------------------------
regulonAUC <- loadInt(scenicOptions, "3.4_regulonAUC")
auc <- getAUC(regulonAUC)                 # regulons x cells
log_msg("Regulon AUC matrix:", nrow(auc), "regulons x", ncol(auc), "cells")

regulons <- loadInt(scenicOptions, "2.6_regulons_asGeneSet")
log_msg("Number of regulons:", length(regulons))

# Persist core objects to standard project directories.
saveRDS(regulons, file = file.path(RDS_DIR, "scenic_regulons.rds"))
saveRDS(regulonAUC, file = file.path(RDS_DIR, "scenic_regulon_auc.rds"))

# Mean regulon activity per cluster.
auc_dt <- as.data.table(t(auc), keep.rownames = "cell")
auc_dt[, cluster := cellInfo[cell, "cluster"]]
auc_dt[, state := cellInfo[cell, "state"]]
regulon_cols <- setdiff(colnames(auc_dt), c("cell", "cluster", "state"))

by_cluster <- auc_dt[, lapply(.SD, mean), by = cluster, .SDcols = regulon_cols]
fwrite(by_cluster, file = file.path(TAB_DIR, "scenic_regulon_by_cluster.csv"))

# State-specific regulons: Suppressive vs Inflammatory mean difference + test.
by_state_long <- melt(auc_dt, id.vars = c("cell", "state"),
                      measure.vars = regulon_cols,
                      variable.name = "regulon", value.name = "AUC")
state_summary <- by_state_long[, {
  x_s <- AUC[state == "Suppressive TAM"]
  x_i <- AUC[state == "Inflammatory/resident TAM"]
  wt <- suppressWarnings(tryCatch(
    wilcox.test(x_s, x_i, exact = FALSE)$p.value, error = function(e) NA_real_))
  .(mean_suppressive = mean(x_s),
    mean_inflammatory = mean(x_i),
    delta = mean(x_s) - mean(x_i),
    p_value = wt)
}, by = regulon]
state_summary[, fdr := p.adjust(p_value, method = "BH")]
setorder(state_summary, fdr, -delta)
fwrite(state_summary, file = file.path(TAB_DIR, "scenic_regulon_state_specific.csv"))

# Regulon size table.
size_dt <- data.table(regulon = names(regulons),
                      n_genes = lengths(regulons),
                      genes = vapply(regulons, function(g)
                        paste(head(g, 20), collapse = ";"), character(1)))
fwrite(size_dt, file = file.path(TAB_DIR, "scenic_regulon_sizes.csv"))

# ---- 8. Logging and session info ---------------------------------------------
writeLines(capture.output(sessionInfo()),
           file.path(LOG_DIR, paste0("sessionInfo_", script, ".txt")))
log_msg("DONE in", round(difftime(Sys.time(), t0, units = "mins"), 2), "minutes")
