# =============================================================================
# 08_nichenet.R
# NicheNet ligand-activity analysis: which sender (ccRCC malignant epithelial)
# ligands best explain the transcriptional program of receiver (suppressive
# TAM) cells.
#
# Receiver : myeloid_subclustered  (Suppressive vs Inflammatory/resident TAM)
# Sender   : ccRCC malignant epithelial cells (cell_type2 == "ccRCC")
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(nichenetr)
  library(data.table)
  library(dplyr)
})

set.seed(20261224)

ROOT <- "D:/KIRC_IJMS"
TAB <- file.path(ROOT, "results/tables")
RDS <- file.path(ROOT, "results/rds")
LOG <- file.path(ROOT, "results/logs")
MODEL_DIR <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/nichenet_models"

log_msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n")

# Expression cutoffs
RECEIVER_PCT <- 0.10   # gene expressed in >=10% of receiver cells
SENDER_PCT   <- 0.05   # ligand expressed in >=5% of sender cells
TOP_N        <- 30

# Helper: fraction of cells with non-zero expression for a set of genes
pct_expressed <- function(mat, genes) {
  genes <- intersect(genes, rownames(mat))
  sub <- as.matrix(mat[genes, , drop = FALSE])
  rowMeans(sub > 0)
}

# -----------------------------------------------------------------------------
# Step 1. Precompute sender (ccRCC epithelial) ligand expression, then release
# -----------------------------------------------------------------------------
log_msg("Loading NicheNet models ...")
ligand_target_matrix <- readRDS(file.path(MODEL_DIR, "ligand_target_matrix.rds"))
lr_network <- readRDS(file.path(MODEL_DIR, "lr_network_human_21122021.rds"))
all_ligands <- colnames(ligand_target_matrix)

log_msg("Loading epithelial object and subsetting ccRCC malignant cells ...")
epi <- readRDS(file.path(RDS, "scored_epithelial.rds"))
is_ccrcc <- epi@meta.data[["cell_type2"]] == "ccRCC"
sender <- subset(epi, cells = colnames(epi)[which(is_ccrcc)])
rm(epi); gc(verbose = FALSE)
log_msg("Sender ccRCC cells:", ncol(sender))

sender_ligand_pct <- pct_expressed(GetAssayData(sender, layer = "data"), all_ligands)
expressed_ligands <- names(sender_ligand_pct)[sender_ligand_pct >= SENDER_PCT]
log_msg("Sender-expressed ligands (>= ", SENDER_PCT * 100, "%): ", length(expressed_ligands))

sender_ligand_dt <- data.table(ligand = names(sender_ligand_pct),
                               pct_sender = as.numeric(sender_ligand_pct))
rm(sender); gc(verbose = FALSE)

# -----------------------------------------------------------------------------
# Step 2. Receiver (myeloid) expressed genes and DE program
# -----------------------------------------------------------------------------
log_msg("Loading receiver myeloid object ...")
mye <- readRDS(file.path(RDS, "myeloid_subclustered.rds"))
Idents(mye) <- mye@meta.data[["myeloid_annotation"]]
log_msg("Receiver cells:", ncol(mye))

receiver_mat <- GetAssayData(mye, layer = "data")
receiver_gene_pct <- pct_expressed(receiver_mat, rownames(receiver_mat))
expressed_genes_receiver <- names(receiver_gene_pct)[receiver_gene_pct >= RECEIVER_PCT]
log_msg("Receiver-expressed genes (>= ", RECEIVER_PCT * 100, "%): ",
        length(expressed_genes_receiver))

# Receptors expressed in receiver
receptor_genes <- unique(lr_network$to)
expressed_receptors <- intersect(receptor_genes, expressed_genes_receiver)
log_msg("Receiver-expressed receptors:", length(expressed_receptors))

# DE program: Suppressive TAM vs Inflammatory/resident TAM
log_msg("Computing suppressive TAM DE genes ...")
de <- FindMarkers(mye, ident.1 = "Suppressive TAM",
                  ident.2 = "Inflammatory/resident TAM",
                  only.pos = TRUE, min.pct = 0.10, logfc.threshold = 0.25,
                  test.use = "wilcox")
de$gene <- rownames(de)
de_dt <- as.data.table(de)
geneset <- de_dt[p_val_adj < 0.05 & avg_log2FC > 0.25, gene]
# Restrict to measurable targets and expressed background
geneset <- geneset[geneset %in% rownames(ligand_target_matrix)]
geneset <- intersect(geneset, expressed_genes_receiver)
background <- intersect(expressed_genes_receiver, rownames(ligand_target_matrix))
log_msg("Suppressive TAM geneset (measurable):", length(geneset))
log_msg("Background genes:", length(background))

# -----------------------------------------------------------------------------
# Step 3. Candidate ligands: sender-expressed ligands whose receptor is present
# -----------------------------------------------------------------------------
potential_ligands <- lr_network %>%
  filter(from %in% expressed_ligands & to %in% expressed_receptors) %>%
  pull(from) %>% unique()
potential_ligands <- intersect(potential_ligands, colnames(ligand_target_matrix))
log_msg("Candidate ligands (sender ligand + receiver receptor):",
        length(potential_ligands))

# -----------------------------------------------------------------------------
# Step 4. Ligand activity prediction
# -----------------------------------------------------------------------------
log_msg("Predicting ligand activities ...")
ligand_activity <- predict_ligand_activities(
  geneset = geneset,
  background_expressed_genes = background,
  ligand_target_matrix = ligand_target_matrix,
  potential_ligands = potential_ligands
)
ligand_activity <- ligand_activity %>% arrange(-aupr_corrected) %>% as.data.table()
ligand_activity <- merge(ligand_activity, sender_ligand_dt,
                         by.x = "test_ligand", by.y = "ligand", all.x = TRUE)
setorder(ligand_activity, -aupr_corrected)
log_msg("Ligand activities computed:", nrow(ligand_activity))

best_ligands <- ligand_activity %>% top_n(TOP_N, aupr_corrected) %>% pull(test_ligand)
log_msg("Top ", TOP_N, " ligands: ", paste(best_ligands, collapse = ", "))

# -----------------------------------------------------------------------------
# Step 5. Ligand -> target links for top ligands
# -----------------------------------------------------------------------------
active_lt_links <- get_weighted_ligand_target_links(
  ligand = best_ligands,
  geneset = geneset,
  ligand_target_matrix = ligand_target_matrix
) %>% as.data.table()
log_msg("Ligand-target weighted links:", nrow(active_lt_links))

# -----------------------------------------------------------------------------
# Step 6. Ligand -> receptor links (receiver receptors)
# NicheNet's weighted receptor helper requires a separate lr signaling
# weighted network that is not part of the local model set; we therefore build
# the ligand-receptor edge table directly from the curated lr_network and
# attach each ligand's predicted activity.
# -----------------------------------------------------------------------------
ligand_receptor_links <- lr_network %>%
  filter(from %in% best_ligands & to %in% expressed_receptors) %>%
  distinct(from, to) %>%
  as.data.table()
setnames(ligand_receptor_links, c("from", "to"), c("ligand", "receptor"))
ligand_receptor_links <- merge(
  ligand_receptor_links,
  ligand_activity[, .(ligand = test_ligand, aupr_corrected)],
  by = "ligand", all.x = TRUE
)
setorder(ligand_receptor_links, -aupr_corrected, ligand, receptor)
log_msg("Ligand-receptor links:", nrow(ligand_receptor_links))

# -----------------------------------------------------------------------------
# Step 7. Save outputs
# -----------------------------------------------------------------------------
fwrite(ligand_activity, file.path(TAB, "nichenet_ligand_activity.csv"))
fwrite(de_dt, file.path(TAB, "nichenet_receiver_suppressive_de.csv"))
fwrite(active_lt_links, file.path(TAB, "nichenet_ligand_target_links.csv"))
fwrite(ligand_receptor_links, file.path(TAB, "nichenet_ligand_receptor_links.csv"))
fwrite(data.table(gene = geneset), file.path(TAB, "nichenet_receiver_geneset.csv"))
fwrite(sender_ligand_dt, file.path(TAB, "nichenet_sender_ligand_pct.csv"))

log_msg("DONE. Top ligand: ", ligand_activity$test_ligand[1],
       " (AUPR ", round(ligand_activity$aupr_corrected[1], 4), ")")
