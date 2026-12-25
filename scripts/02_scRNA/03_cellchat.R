# =============================================================================
# 03_cellchat.R
# Build a merged multi-cell-type object from the scored GSE269826 compartments,
# downsample each family (bounded memory), then infer and compare cell-cell
# communication separately for Normal (N) and ccRCC conditions with CellChat.
# Focus: macrophage outgoing/incoming signalling and tumour-immune crosstalk.
# =============================================================================

source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/02_scRNA/scRNA_utils.R")

SCRIPT <- "03_cellchat"
set.seed(SEED)
log_msg(SCRIPT, "START CellChat")

suppressPackageStartupMessages(library(CellChat))

MAX_CELL_PER_FAMILY <- 1500
scored_objects <- c(
  "scored_macrophages.rds", "scored_tcells.rds", "scored_endothelial.rds",
  "scored_pericytes.rds", "scored_epithelial.rds"
)

# ---- Build a merged Seurat object (expression + family + condition) ---------
expr_list <- list(); meta_list <- list()
for (sf in scored_objects) {
  obj <- readRDS(file.path(RDS_DIR, sf))
  cells <- colnames(obj)
  # stratified downsample within family x condition
  keep <- c()
  md <- obj@meta.data
  for (gr in unique(paste(md$family, md$condition, sep = "||"))) {
    cc <- cells[paste(md$family, md$condition, sep = "||") == gr]
    if (length(cc) > MAX_CELL_PER_FAMILY) {
      cc <- sample(cc, MAX_CELL_PER_FAMILY)
    }
    keep <- c(keep, cc)
  }
  keep <- unique(keep)
  expr_list[[sf]] <- GetAssayData(obj, assay = "RNA", layer = "data")[, keep, drop = FALSE]
  meta_list[[sf]] <- obj@meta.data[keep, c("family", "condition", "patient"), drop = FALSE]
  rm(obj); gc(verbose = FALSE)
}

# Merge by gene union (fill missing with zeros)
all_genes <- unique(unlist(lapply(expr_list, rownames)))
expr_merged <- matrix(0, nrow = length(all_genes),
                      ncol = sum(sapply(expr_list, ncol)),
                      dimnames = list(all_genes, NULL))
col_acc <- c()
for (nm in names(expr_list)) {
  e <- expr_list[[nm]]
  idx <- match(rownames(e), all_genes)
  cnames <- paste0(nm, "|", colnames(e))
  expr_merged[idx, length(col_acc) + seq_len(ncol(e))] <- as.matrix(e)
  col_acc <- c(col_acc, cnames)
}
colnames(expr_merged) <- col_acc
meta_merged <- do.call(rbind, meta_list)
rownames(meta_merged) <- col_acc
log_msg(SCRIPT, sprintf("Merged object: %d genes x %d cells",
                       nrow(expr_merged), ncol(expr_merged)))

# ---- Run CellChat per condition ---------------------------------------------
cellchat_list <- list()
for (cond in c("N", "ccRCC")) {
  use_cells <- rownames(meta_merged)[meta_merged$condition == cond]
  if (length(use_cells) < 50) next
  cellchat <- createCellChat(object = expr_merged[, use_cells, drop = FALSE],
                             meta = meta_merged[use_cells, , drop = FALSE],
                             group.by = "family")
  CellChatDB <- CellChatDB.human
  cellchat@DB <- CellChatDB
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- computeCommunProb(cellchat, population.size = TRUE, seed = SEED)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  cellchat_list[[cond]] <- cellchat
  log_msg(SCRIPT, sprintf("%s: %d interactions, %d pathways",
                         cond, sum(cellchat@net$count),
                         length(cellchat@netP$pathways)))
}

# ---- Comparison N vs ccRCC --------------------------------------------------
if (length(cellchat_list) == 2) {
  cellchat_merged <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))
  saveRDS(cellchat_merged, file.path(RDS_DIR, "cellchat_merged.rds"))

  # Number and strength of interactions per condition
  net_stat <- data.frame(
    condition = names(cellchat_list),
    interaction_count = sapply(cellchat_list, function(x) sum(x@net$count)),
    interaction_strength = sapply(cellchat_list, function(x) sum(x@net$weight))
  )
  fwrite(net_stat, file.path(TAB_DIR, "cellchat_network_summary.csv"))

  # Macrophage-centric pathway-level table (both conditions)
  rows <- list()
  for (cond in names(cellchat_list)) {
    cc <- cellchat_list[[cond]]
    pw <- subsetCommunication(cc, slot.name = "netP")
    pw$condition <- cond
    rows[[cond]] <- pw
  }
  pw_all <- do.call(rbind, rows)
  fwrite(pw_all, file.path(TAB_DIR, "cellchat_pathway_interactions.csv"))
  log_msg(SCRIPT, sprintf("Saved pathway interaction table: %d rows", nrow(pw_all)))
}

save_session(SCRIPT)
log_msg(SCRIPT, "DONE")
