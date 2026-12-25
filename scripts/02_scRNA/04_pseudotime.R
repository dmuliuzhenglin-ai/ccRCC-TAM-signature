# =============================================================================
# 04_pseudotime.R
# Trajectory of the 4,142 macrophages with monocle3. The Seurat object is
# converted manually to a cell_data_set, patient effects are aligned, a
# principal graph is learned, and cells are ordered from an inflammatory/
# resident root. Pseudotime is then related to the subclusters and the
# cuproptosis / TAM-M2 program scores.
# =============================================================================

source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/02_scRNA/scRNA_utils.R")

SCRIPT <- "04_pseudotime"
set.seed(SEED)
log_msg(SCRIPT, "START pseudotime")

suppressPackageStartupMessages({ library(monocle3) })

NUM_DIM <- 30
mac <- readRDS(file.path(RDS_DIR, "myeloid_subclustered.rds"))
log_msg(SCRIPT, sprintf("Loaded %d macrophages", ncol(mac)))

# ---- Manually build a cell_data_set ------------------------------------------
counts <- GetAssayData(mac, assay = "RNA", layer = "counts")
cell_meta <- mac@meta.data
gene_meta <- data.frame(gene_short_name = rownames(counts),
                        row.names = rownames(counts))
cds <- new_cell_data_set(counts,
                         cell_metadata = cell_meta,
                         gene_metadata = gene_meta)

# ---- Preprocess, align patient batch, reduce, cluster, graph -----------------
cds <- preprocess_cds(cds, num_dim = NUM_DIM, verbose = FALSE)
cds <- align_cds(cds, alignment_group = "patient", verbose = FALSE)
cds <- reduce_dimension(cds, reduction_method = "UMAP",
                        verbose = FALSE)
cds <- cluster_cells(cds, reduction_method = "UMAP", verbose = FALSE)
cds <- learn_graph(cds, use_partition = TRUE, verbose = FALSE)
log_msg(SCRIPT, "Learned principal graph")

# ---- Choose root: principal nodes populated by inflammatory/resident TAM ----
# Resident/inflammatory clusters (2,5,8,10) are treated as the starting state;
# pick the principal node closest to their cells as the root.
closest <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
root_cells <- which(mac$myeloid_annotation == "Inflammatory/resident TAM")
candidate_nodes <- names(sort(table(closest[root_cells]), decreasing = TRUE))
if (length(candidate_nodes) == 0) {
  stop("Could not identify root principal nodes from resident TAM cells.")
}
root_node <- candidate_nodes[1]
root_pr_nodes <- cds@principal_graph[["UMAP"]] %>%
  igraph::V() %>% names() %>%
  .[as.integer(sub("^Y_", "", root_node))]
log_msg(SCRIPT, paste("Root principal node:", root_pr_nodes))

cds <- order_cells(cds, root_pr_nodes = root_pr_nodes)

# ---- Extract pseudotime and merge with Seurat metadata ----------------------
pseudotime <- pseudotime(cds, reduction_method = "UMAP")
pt_df <- data.frame(cell = names(pseudotime),
                    pseudotime = as.numeric(pseudotime),
                    stringsAsFactors = FALSE)
# Infinite pseudotime = unreachable cells; flag rather than drop.
pt_df$reachable <- is.finite(pt_df$pseudotime)
pt_df$pseudotime[!pt_df$reachable] <- NA

meta_dt <- as.data.table(mac@meta.data, keep.rownames = "cell")
keep_meta <- c("cell", "seurat_clusters", "myeloid_annotation", "condition",
               "patient", "sample", "cuproptosis_UCell", "tam_m2_UCell",
               "disulfidptosis_UCell", "lactate_glycolysis_UCell")
pt_dt <- merge(pt_df, meta_dt[, ..keep_meta], by = "cell", all.x = TRUE)
fwrite(pt_dt, file.path(TAB_DIR, "myeloid_pseudotime.csv"))
log_msg(SCRIPT, sprintf("Saved pseudotime: %d reachable / %d cells",
                       sum(pt_dt$reachable), nrow(pt_dt)))

# ---- Pseudotime relationship per annotation (median) -------------------------
pt_summ <- as.data.table(pt_dt)[is.finite(pseudotime),
                                .(median_pseudotime = median(pseudotime),
                                  n_cells = .N),
                                by = .(myeloid_annotation, seurat_clusters)]
fwrite(pt_summ, file.path(TAB_DIR, "myeloid_pseudotime_summary.csv"))
print(pt_summ)

# Spearman correlation of program scores with pseudotime (direction of change).
cor_rows <- list()
for (pg in c("cuproptosis_UCell", "tam_m2_UCell",
             "disulfidptosis_UCell", "lactate_glycolysis_UCell")) {
  v <- mac@meta.data[pt_df$cell, pg]
  ct <- suppressWarnings(cor.test(pt_df$pseudotime, v, method = "spearman",
                                  use = "complete.obs", exact = FALSE))
  cor_rows[[pg]] <- data.frame(program = sub("_UCell$", "", pg),
                               spearman_rho = unname(ct$estimate),
                               p_value = ct$p.value)
}
cor_dt <- do.call(rbind, cor_rows)
fwrite(cor_dt, file.path(TAB_DIR, "myeloid_pseudotime_program_correlation.csv"))
print(cor_dt)

saveRDS(cds, file.path(RDS_DIR, "myeloid_cds.rds"))
save_session(SCRIPT)
log_msg(SCRIPT, "DONE")
