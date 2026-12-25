# =============================================================================
# 05_candidate_pool.R
# Bridge from the scRNA module to the bulk signature pipeline. Builds
# scrna_candidate_gene_pool.csv from the macrophage subclustering results:
#   - top markers of the six suppressive TAM clusters (0,1,3,4,7,9)
#   - a smaller set of inflammatory/resident markers for direction contrast
#   - the curated cuproptosis and TAM-M2 program genes
# This file is the READ-ONLY input expected by 03_bulk/05_signature_build.R.
# =============================================================================

source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/02_scRNA/scRNA_utils.R")

SCRIPT <- "05_candidate_pool"
set.seed(SEED)
log_msg(SCRIPT, "START candidate pool build")

TOP_SUPPRESSIVE <- 30
TOP_INFLAMMATORY <- 10
SUPPRESSIVE_CLUSTERS <- c(0, 1, 3, 4, 7, 9)
INFLAMMATORY_CLUSTERS <- c(2, 5, 6, 8, 10)

markers <- fread(file.path(TAB_DIR, "myeloid_subcluster_markers.csv"))
ref <- fread(REFERENCE_CSV)
cupro_genes <- ref[category == "anchor_cuproptosis", unique(gene)]
tam_genes <- ref[category == "tam_m2", unique(gene)]

# ---- Suppressive TAM markers -------------------------------------------------
sup <- markers[cluster %in% SUPPRESSIVE_CLUSTERS & p_val_adj < 0.05]
setorder(sup, cluster, -avg_log2FC)
sup <- sup[, head(.SD, TOP_SUPPRESSIVE), by = cluster]
pool_sup <- data.table(gene = sup$gene,
                       source = "suppressive_TAM_marker",
                       cluster = sup$cluster,
                       avg_log2FC = sup$avg_log2FC)

# ---- Inflammatory/resident markers (smaller, contrast) ----------------------
inf <- markers[cluster %in% INFLAMMATORY_CLUSTERS & p_val_adj < 0.05]
setorder(inf, cluster, -avg_log2FC)
inf <- inf[, head(.SD, TOP_INFLAMMATORY), by = cluster]
pool_inf <- data.table(gene = inf$gene,
                       source = "inflammatory_resident_marker",
                       cluster = inf$cluster,
                       avg_log2FC = inf$avg_log2FC)

# ---- Curated program genes ---------------------------------------------------
pool_cupro <- data.table(gene = cupro_genes,
                         source = "cuproptosis_program",
                         cluster = NA, avg_log2FC = NA)
pool_tam <- data.table(gene = tam_genes,
                       source = "tam_m2_program",
                       cluster = NA, avg_log2FC = NA)

pool <- rbindlist(list(pool_sup, pool_inf, pool_cupro, pool_tam),
                  use.names = TRUE, fill = TRUE)

# Collapse duplicates: keep one row per gene, concatenate evidence sources.
pool <- pool[, .(source = paste(unique(source), collapse = ";"),
                 clusters = paste(na.omit(unique(cluster)), collapse = ";"),
                 max_abs_log2FC = suppressWarnings(max(abs(avg_log2FC), na.rm = TRUE))),
             by = gene]
pool[!is.finite(max_abs_log2FC), max_abs_log2FC := NA]

# Sanity: drop empty gene strings
pool <- pool[nzchar(trimws(gene))]
setorder(pool, gene)

fwrite(pool, file.path(TAB_DIR, "scrna_candidate_gene_pool.csv"))
log_msg(SCRIPT, sprintf("Saved candidate pool: %d unique genes", nrow(pool)))
log_msg(SCRIPT, paste("source breakdown:",
                      paste(names(table(pool$source)), table(pool$source),
                            collapse = " | ")))
print(table(unlist(strsplit(pool$source, ";"))))

save_session(SCRIPT)
log_msg(SCRIPT, "DONE")
