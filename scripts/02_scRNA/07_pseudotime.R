# =============================================================================
# 07_pseudotime.R
# monocle3 trajectories for myeloid (TAM), CD8 T and epithelial compartments.
# Each lineage is processed one at a time: Seurat subset -> cell_data_set,
# preprocess -> align by patient -> UMAP -> cluster -> learn principal graph ->
# order from a resident/normal-like root. Pseudotime is related to subcluster
# labels and cuproptosis / suppressive program scores (Spearman).
# Seed 20261224. Root choice is data-driven from resident/normal-like cells;
# no developmental direction is assumed a priori.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(monocle3); library(Seurat); library(data.table)
})

SCRIPT <- "07_pseudotime"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

NUM_DIM <- 30
PROGRAMS <- c("score_cupro_total", "score_cupro_transport", "score_cupro_tca",
              "score_tam_m2", "score_cd8_exhaustion", "score_caf")

run_trajectory <- function(key, obj, root_cells, cluster_col, program_cols) {
  cat("\n===== Trajectory:", key, "| cells:", ncol(obj), " =====\n")
  expr <- LayerData(obj, assay = "RNA", layer = "counts")
  if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")
  meta <- obj@meta.data
  gene_meta <- data.frame(gene_short_name = rownames(expr), row.names = rownames(expr))
  cds <- new_cell_data_set(expr, cell_metadata = meta, gene_metadata = gene_meta)
  cds <- preprocess_cds(cds, num_dim = NUM_DIM, verbose = FALSE)
  cds <- align_cds(cds, alignment_group = "patient", verbose = FALSE)
  cds <- reduce_dimension(cds, reduction_method = "UMAP", verbose = FALSE)
  cds <- cluster_cells(cds, reduction_method = "UMAP", verbose = FALSE)
  cds <- learn_graph(cds, use_partition = TRUE, verbose = FALSE)

  # Root principal node: closest vertex to root cells
  closest <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  root_idx <- which(colnames(obj) %in% root_cells)
  if (length(root_idx) == 0) root_idx <- seq_len(ncol(obj))
  cand <- names(sort(table(closest[root_idx]), decreasing = TRUE))
  root_node <- cand[1]
  vnames <- names(igraph::V(cds@principal_graph[["UMAP"]]))
  root_pr_nodes <- vnames[as.integer(sub("^Y_", "", root_node))]
  cat("Root node:", root_node, "| root cells:", length(root_idx), "\n")
  cds <- order_cells(cds, root_pr_nodes = root_pr_nodes)

  pt <- pseudotime(cds, reduction_method = "UMAP")
  pt_df <- data.frame(cell = names(pt), lineage = key,
                      pseudotime = as.numeric(pt), stringsAsFactors = FALSE)
  pt_df$reachable <- is.finite(pt_df$pseudotime)
  pt_df$pseudotime[!pt_df$reachable] <- NA
  md <- as.data.table(meta, keep.rownames = "cell")
  keep <- intersect(colnames(md), c("cell", cluster_col, "disease", "patient",
                                    "sample_id", program_cols))
  pt_dt <- as.data.table(merge(pt_df, md[, ..keep], by = "cell", all.x = TRUE))
  fwrite(pt_dt, file.path(ROOT, "results/tables",
          paste0("scrna_pseudotime_", key, ".csv")))
  saveRDS(cds, file.path(ROOT, "results/rds",
          paste0("scrna_cds_", key, ".rds")))

  # Summary per subcluster
  summ <- pt_dt[reachable == TRUE,
                .(n = .N, median_pseudotime = median(pseudotime)),
                by = c(cluster_col, "disease")]
  summ[, lineage := key]

  # Program vs pseudotime Spearman
  cor_rows <- list()
  for (pg in intersect(program_cols, colnames(pt_dt))) {
    v <- pt_dt[reachable == TRUE, get(pg)]
    ct <- suppressWarnings(cor.test(pt_dt[reachable == TRUE]$pseudotime, v,
                                    method = "spearman", use = "complete.obs",
                                    exact = FALSE))
    cor_rows[[pg]] <- data.frame(lineage = key, program = sub("^score_", "", pg),
                                 spearman_rho = unname(ct$estimate),
                                 p_value = ct$p.value)
  }
  list(pt_dt = pt_dt, summ = summ, corr = rbindlist(cor_rows, use.names = TRUE))
}

# ---- 1. Myeloid (TAM) ---------------------------------------------------------
tam <- readRDS(file.path(ROOT, "results/rds/scrna_subcluster_TAM.rds"))
prof <- fread(file.path(ROOT, "results/tables/scrna_suppressive_profile.csv"))
tam_prof <- prof[lineage == "TAM"]
root_cluster <- tam_prof[which.min(score_tam_m2), seurat_clusters]
cat("TAM root cluster (lowest M2):", root_cluster, "\n")
tam_root <- colnames(tam)[tam$seurat_clusters == root_cluster]
res_tam <- run_trajectory("TAM", tam, tam_root, "seurat_clusters", PROGRAMS)
rm(tam); gc(verbose = FALSE)

# ---- 2. CD8 T -----------------------------------------------------------------
cd8 <- readRDS(file.path(ROOT, "results/rds/scrna_subcluster_CD8.rds"))
cd8_prof <- prof[lineage == "CD8"]
root_cluster <- cd8_prof[which.min(score_cd8_exhaustion), seurat_clusters]
cat("CD8 root cluster (lowest exhaustion):", root_cluster, "\n")
cd8_root <- colnames(cd8)[cd8$seurat_clusters == root_cluster]
res_cd8 <- run_trajectory("CD8", cd8, cd8_root, "seurat_clusters", PROGRAMS)
rm(cd8); gc(verbose = FALSE)

# ---- 3. Epithelial (tumor + normal) ------------------------------------------
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
epi <- subset(obj, cell_type %in% c("Tumor/Epithelial", "Normal epithelial"))
rm(obj); gc(verbose = FALSE)
epi_root <- colnames(epi)[epi$cell_type == "Normal epithelial"]
res_epi <- run_trajectory("Epithelial", epi, epi_root, "cell_type", PROGRAMS)
rm(epi); gc(verbose = FALSE)

# ---- Combined summary ---------------------------------------------------------
summ_all <- rbindlist(list(res_tam$summ, res_cd8$summ, res_epi$summ),
                      use.names = TRUE, fill = TRUE)
fwrite(summ_all, file.path(ROOT, "results/tables/scrna_pseudotime_summary.csv"))
corr_all <- rbindlist(list(res_tam$corr, res_cd8$corr, res_epi$corr),
                      use.names = TRUE, fill = TRUE)
fwrite(corr_all, file.path(ROOT, "results/tables/scrna_pseudotime_program_correlation.csv"))

cat("\nPseudotime summary:\n"); print(summ_all)
cat("\nProgram-pseudotime correlations:\n"); print(corr_all)

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
