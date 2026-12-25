# =============================================================================
# 07_tcell_subcluster.R
# Functional annotation of the 4,889 T/NK cells (10 pre-computed clusters):
#   cluster markers -> canonical marker-based annotation (CD8 effector/exhausted,
#   CD4, Treg, NK, cycling) -> condition composition and program profile.
# Outputs:
#   results/rds/tcell_subclustered.rds
#   results/tables/tcell_subcluster_markers.csv
#   results/tables/tcell_subcluster_annotation.csv
#   results/tables/tcell_subcluster_canonical_expr.csv
#   results/tables/tcell_subcluster_condition_composition.csv
#   results/tables/tcell_subcluster_program_profile.csv
# =============================================================================

script <- "07_tcell_subcluster"
t0 <- Sys.time()

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(dplyr)
})
set.seed(20261224)

ROOT <- "D:/KIRC_IJMS"
RDS_DIR <- file.path(ROOT, "results/rds")
TAB_DIR <- file.path(ROOT, "results/tables")
LOG_DIR <- file.path(ROOT, "results/logs")
for (d in c(RDS_DIR, TAB_DIR, LOG_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

log_msg <- function(...) {
  ts <- format(Sys.time(), "%H:%M:%S")
  line <- sprintf("[%s] %s", ts, paste(...))
  cat(line, "\n")
  write(line, file = file.path(LOG_DIR, paste0(script, ".log")), append = TRUE)
}

# Canonical reference marker sets for T/NK annotation.
CANONICAL <- list(
  CD8_general = c("CD8A", "CD8B"),
  CD4_general = c("CD4"),
  Treg = c("FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2"),
  Exhaustion = c("PDCD1", "LAG3", "HAVCR2", "TOX", "ENTPD1", "CXCL13"),
  Cytotoxic = c("GZMB", "GZMA", "PRF1", "NKG7", "GNLY", "GZMH"),
  Naive_memory = c("CCR7", "IL7R", "LEF1", "TCF7", "SELL"),
  NK = c("KLRD1", "KLRF1", "NCAM1", "FCGR3A", "NCR1", "NCR3"),
  Cycling = c("MKI67", "STMN1", "TOP2A", "TYMS"),
  Gamma_delta = c("TRDC", "TRGC1", "TRGC2"),
  Tfh = c("CXCR5", "ICOS", "BCL6", "CD200")
)

log_msg("Loading T cell object ...")
obj <- readRDS(file.path(RDS_DIR, "scored_tcells.rds"))
clusters <- as.character(obj@meta.data[["seurat_clusters"]])
n_cl <- sort(unique(as.numeric(clusters)))

# ---- 1. Cluster markers ------------------------------------------------------
# Active identity was condition (N/ccRCC); switch to the 10 pre-computed
# clusters so FindAllMarkers reports per-cluster markers.
Idents(obj) <- as.character(obj@meta.data[["seurat_clusters"]])
log_msg("Finding cluster markers ...")
markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25,
                         logfc.threshold = 0.25, test.use = "wilcox")
fwrite(markers, file = file.path(TAB_DIR, "tcell_subcluster_markers.csv"))
log_msg("Markers found:", nrow(markers))

# ---- 2. Mean canonical-marker expression per cluster ------------------------
expr <- GetAssayData(obj, layer = "data")
cl <- clusters
canonical_genes <- unique(unlist(CANONICAL))
canonical_genes <- intersect(canonical_genes, rownames(expr))
mean_canon <- sapply(sort(unique(cl)), function(k) {
  cells <- which(cl == k)
  Matrix::rowMeans(expr[canonical_genes, cells, drop = FALSE])
})
canon_dt <- data.table(marker = canonical_genes,
                       as.data.frame(mean_canon))
setnames(canon_dt, as.character(sort(unique(cl))),
         paste0("cluster_", sort(unique(cl))))
fwrite(canon_dt, file = file.path(TAB_DIR, "tcell_subcluster_canonical_expr.csv"))

# Module-level mean (average of canonical set) per cluster for rule scoring.
set_score <- sapply(CANONICAL, function(gs) {
  gs <- intersect(gs, rownames(expr))
  sapply(sort(unique(cl)), function(k) {
    cells <- which(cl == k)
    mean(Matrix::colMeans(expr[gs, cells, drop = FALSE]))
  })
})
rownames(set_score) <- sort(unique(cl))
print(round(set_score, 2))

# ---- 3. Rule-based annotation ------------------------------------------------
annotate_cluster <- function(k) {
  s <- set_score[as.character(k), ]
  # Priority order reflects biologically distinctive states.
  if (s["Cycling"] > 0.7) return("Cycling T/NK")
  if (s["Treg"] > 0.45 && s["CD4_general"] >= s["CD8_general"]) return("Treg")
  if (s["NK"] > 0.6) return("NK")
  if (s["Gamma_delta"] > 0.5) return("Gamma-delta T")
  if (s["CD8_general"] > s["CD4_general"]) {
    if (s["Exhaustion"] > 0.35) return("CD8 exhausted T")
    if (s["Cytotoxic"] > 0.6) return("CD8 effector T")
    if (s["Naive_memory"] > 0.7) return("CD8 naive/memory T")
    return("CD8 T")
  } else {
    if (s["Tfh"] > 0.4) return("Tfh")
    if (s["Exhaustion"] > 0.35) return("CD4 exhausted T")
    if (s["Naive_memory"] > 0.7) return("CD4 naive/memory T")
    return("CD4 T")
  }
}
annot <- data.table(
  cluster = sort(unique(cl)),
  annotation = vapply(sort(unique(cl)), annotate_cluster, character(1))
)
# Attach UCell state means for traceability.
md <- obj@meta.data
ucell_cols <- intersect(c("cd8_exhaustion_UCell", "treg_UCell",
                          "cuproptosis_UCell", "senescence_sasp_UCell"),
                        colnames(md))
ucell_profile <- as.data.table(md)[, lapply(.SD, mean),
                                   by = seurat_clusters,
                                   .SDcols = ucell_cols]
annot <- merge(annot, ucell_profile, by.x = "cluster",
               by.y = "seurat_clusters", all.x = TRUE)
fwrite(annot, file = file.path(TAB_DIR, "tcell_subcluster_annotation.csv"))
print(annot)

# ---- 4. Condition composition ------------------------------------------------
comp_dt <- as.data.table(table(cluster = cl,
                               condition = as.character(md[["condition"]])))
comp_dt[, fraction := N / sum(N), by = cluster]
fwrite(comp_dt, file = file.path(TAB_DIR,
                                 "tcell_subcluster_condition_composition.csv"))

# ---- 5. Program profile per cluster ------------------------------------------
score_cols <- grep("_UCell$", colnames(md), value = TRUE)
prog <- as.data.table(md)[, c(.SD), by = seurat_clusters,
                          .SDcols = score_cols][,
                          lapply(.SD, mean), by = seurat_clusters,
                          .SDcols = score_cols]
fwrite(prog, file = file.path(TAB_DIR,
                              "tcell_subcluster_program_profile.csv"))

# ---- 6. Store annotated object -----------------------------------------------
label_map <- setNames(annot$annotation, annot$cluster)
obj@meta.data[["tcell_annotation"]] <- unname(label_map[cl])
saveRDS(obj, file = file.path(RDS_DIR, "tcell_subclustered.rds"))

writeLines(capture.output(sessionInfo()),
           file.path(LOG_DIR, paste0("sessionInfo_", script, ".txt")))
log_msg("DONE in", round(difftime(Sys.time(), t0, units = "mins"), 2), "minutes")
