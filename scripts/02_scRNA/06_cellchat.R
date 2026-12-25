# =============================================================================
# 06_cellchat.R
# CellChat cell-cell communication on the two-dataset integrated object.
# Focus groups: Tumor/Epithelial, TAM/Macrophage, Fibroblast/CAF, CD8 T.
# Cells are downsampled per group x disease (<=1000) to bound memory.
# Communication is inferred separately for ccRCC and normal, then merged for
# comparison. Pathways of interest: SPP1, TGF-beta, CSF1/2/3, checkpoint
# (PD-1/PD-L1, CTLA4, LAG3, TIM-3, TIGIT). Expression used is the log-
# normalized data layer; raw counts live in scrna_qc.rds. Seed 20261224.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(CellChat); library(data.table); library(Seurat)
})

SCRIPT <- "06_cellchat"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

MAX_PER_GROUP <- 1000
FOCUS_GROUPS <- c("Tumor/Epithelial", "TAM/Macrophage",
                  "Fibroblast/CAF", "CD8 T")
PATHWAY_FOCUS <- c("SPP1", "TGFb", "CSF1", "CSF2", "CSF3", "PD-L1",
                   "PD-1", "CTLA4", "LAG3", "TIM-3", "TIGIT", "GAL9")

cat("Loading integrated object...\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
obj <- subset(obj, cell_type %in% FOCUS_GROUPS)
cat("Focus cells:", ncol(obj), "\n")

# ---- Stratified downsample per group x disease -------------------------------
md <- as.data.table(obj@meta.data)
md[, cell := colnames(obj)]
keep <- md[, .SD[sample(.N, min(.N, MAX_PER_GROUP))], by = .(cell_type, disease)]
cat("Downsampled cells:", nrow(keep), "\n")
expr <- LayerData(obj, assay = "RNA", layer = "data")[, keep$cell, drop = FALSE]
meta <- as.data.frame(keep[, .(cell_type, disease, patient)],
                      row.names = keep$cell)
colnames(meta)[1] <- "group"
meta$group <- factor(meta$group, levels = FOCUS_GROUPS)
meta$samples <- meta$patient
rm(obj); gc(verbose = FALSE)

cellchat_list <- list()
for (cond in c("ccRCC", "normal")) {
  use <- rownames(meta)[meta$disease == cond]
  if (length(use) < 50) { cat(cond, "too few cells, skip.\n"); next }
  cat("\n=== CellChat", cond, "(", length(use), "cells ) ===\n")
  cc <- createCellChat(object = expr[, use, drop = FALSE],
                       meta = meta[use, , drop = FALSE],
                       group.by = "group")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, population.size = TRUE, seed = SEED)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cellchat_list[[cond]] <- cc
  cat(cond, "interactions:", sum(cc@net$count),
      "| pathways:", length(cc@netP$pathways), "\n")
  saveRDS(cc, file.path(ROOT, "results/rds",
          paste0("scrna_cellchat_", cond, ".rds")))
}

# ---- Network summary ----------------------------------------------------------
net_stat <- data.frame(
  condition = names(cellchat_list),
  interaction_count = sapply(cellchat_list, function(x) sum(x@net$count)),
  interaction_strength = sapply(cellchat_list, function(x) sum(x@net$weight))
)
fwrite(net_stat, file.path(ROOT, "results/tables/scrna_cellchat_network_summary.csv"))

# ---- Pathway-level interaction table -----------------------------------------
rows <- list()
for (cond in names(cellchat_list)) {
  pw <- subsetCommunication(cellchat_list[[cond]], slot.name = "netP")
  pw$condition <- cond
  rows[[cond]] <- pw
}
pw_all <- rbindlist(rows, use.names = TRUE, fill = TRUE)
pw_all[, pathway_focus := pathway_name %in% PATHWAY_FOCUS]
fwrite(pw_all, file.path(ROOT, "results/tables/scrna_cellchat_pathway_interactions.csv"))
cat("\nPathway rows:", nrow(pw_all),
    "| focus pathways:", sum(pw_all$pathway_focus), "\n")
cat("Pathways present:", paste(unique(pw_all$pathway_name), collapse = ", "), "\n")

# ---- Ligand-receptor level table (focus sender/receiver) ---------------------
lr_rows <- list()
for (cond in names(cellchat_list)) {
  lr <- subsetCommunication(cellchat_list[[cond]], slot.name = "net")
  lr$condition <- cond
  lr_rows[[cond]] <- lr
}
lr_all <- rbindlist(lr_rows, use.names = TRUE, fill = TRUE)
fwrite(lr_all, file.path(ROOT, "results/tables/scrna_cellchat_lr_interactions.csv"))
cat("LR rows:", nrow(lr_all), "\n")

# ---- Merge conditions ---------------------------------------------------------
if (length(cellchat_list) == 2) {
  cc_merge <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))
  saveRDS(cc_merge, file.path(ROOT, "results/rds/scrna_cellchat_merged.rds"))
  cat("Saved scrna_cellchat_merged.rds\n")
}

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
