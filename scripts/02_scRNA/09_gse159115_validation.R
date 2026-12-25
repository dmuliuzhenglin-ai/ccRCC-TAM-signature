# =============================================================================
# 09_gse159115_validation.R
# Independent single-cell validation in GSE159115 (7 ccRCC patients, 10x).
# Uses the authors' curated cell annotations and the SAME UCell program gene
# sets as the primary GSE269826 analysis, then tests:
#   (1) program activity across cell types (Macro focus),
#   (2) cuproptosis vs immunosuppressive TAM program coupling in macrophages,
#   (3) expression of the 13-gene signature across cell types,
#   (4) reproducibility across patients.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")
source("D:/KIRC_IJMS/scripts/02_scRNA/scRNA_utils.R")

SCRIPT <- "09_gse159115_validation"
set.seed(SEED)
log_msg(SCRIPT, "START independent validation")

RAW_DIR <- file.path(GSE159115_DIR, "GSE159115_RAW")
ANNO_FP <- file.path(GSE159115_DIR, "GSE159115_ccRCC_anno.csv")
SIG_FP  <- file.path(TAB_DIR, "bulk_signature_coef.csv")

# ---- 1. Load the 7 ccRCC h5 samples -----------------------------------------
anno_tbl <- fread(ANNO_FP)
cc_samples <- sort(unique(anno_tbl$sample))
log_msg(SCRIPT, paste("ccRCC samples:", paste(cc_samples, collapse = ", ")))

h5_files <- list.files(RAW_DIR, pattern = "\\.h5$", full.names = TRUE)
objs <- list()
for (s in cc_samples) {
  h5 <- h5_files[grepl(paste0("_", s, "_"), basename(h5_files), fixed = FALSE)]
  if (length(h5) != 1) stop("Could not uniquely map sample ", s, " to h5: ", length(h5))
  counts <- Read10X_h5(h5)
  if (is.list(counts)) counts <- counts[[1]]
  obj <- CreateSeuratObject(counts, project = s, min.cells = 0, min.features = 0)
  obj$sample <- s
  obj$patient <- unique(anno_tbl[sample == s, patient])
  objs[[s]] <- obj
  log_msg(SCRIPT, sprintf("  %s: %d cells, %d genes", s, ncol(obj), nrow(obj)))
}

log_msg(SCRIPT, "Merging samples ...")
merged <- merge(objs[[1]], objs[-1], add.cell.ids = cc_samples)
rm(objs); gc(verbose = FALSE)
log_msg(SCRIPT, paste("Merged object:", ncol(merged), "cells,", nrow(merged), "genes"))

# ---- 2. Attach author annotations -------------------------------------------
# After merge with add.cell.ids, cell names are "<sample>_<barcode>" matching
# the 'cell' column of the annotation table. The h5 files contain additional
# cells that failed the authors' QC and are absent from the annotation table;
# we match by cell name and retain only annotated (QC-passing) cells.
meta <- as.data.table(merged@meta.data, keep.rownames = "cell")
anno_map <- anno_tbl[, .(cell, anno, cluster, doublet, total_UMI, no_genes)]
meta <- merge(meta, anno_map, by = "cell", all.x = TRUE, sort = FALSE)
log_msg(SCRIPT, sprintf("Annotated %d of %d cells; retaining annotated set",
                        sum(!is.na(meta$anno)), nrow(meta)))
# Named vectors guarantee alignment regardless of merge row order.
merged$author_anno <- setNames(meta$anno, meta$cell)[colnames(merged)]
merged$author_cluster <- setNames(meta$cluster, meta$cell)[colnames(merged)]
merged$doublet <- setNames(meta$doublet, meta$cell)[colnames(merged)]
merged <- subset(merged, cells = colnames(merged)[!is.na(merged$author_anno)])
log_msg(SCRIPT, "Author annotation distribution:")
print(table(merged$author_anno))

# ---- 3. Normalise and score the same programs (UCell) -----------------------
log_msg(SCRIPT, "Normalising ...")
merged <- NormalizeData(merged, verbose = FALSE)
# v5 merge keeps per-sample split layers; join so GetAssayData("data") works.
merged <- JoinLayers(merged)
gene_sets <- load_program_genesets()
log_msg(SCRIPT, sprintf("Scoring %d programs with UCell ...", length(gene_sets)))
merged <- score_programs(merged, gene_sets)
score_cols <- grep("_UCell$", colnames(merged@meta.data), value = TRUE)

# ---- 4. Program activity across cell types ----------------------------------
dt <- as.data.table(merged@meta.data)
prog_long <- melt(dt, id.vars = c("author_anno", "patient", "sample"),
                  measure.vars = score_cols, variable.name = "program",
                  value.name = "score")
prog_long[, program := sub("_UCell$", "", program)]

prog_by_anno <- prog_long[, .(median_score = median(score),
                              mean_score = mean(score),
                              n_cells = .N),
                          by = .(author_anno, program)]
fwrite(prog_by_anno, file.path(TAB_DIR, "gse159115_program_by_anno.csv"))

prog_by_patient <- prog_long[, .(median_score = median(score),
                                 n_cells = .N),
                             by = .(patient, author_anno, program)]
fwrite(prog_by_patient, file.path(TAB_DIR, "gse159115_program_by_patient.csv"))

# ---- 5. Cuproptosis vs immunosuppressive TAM coupling in macrophages --------
macro_cells <- which(merged$author_anno %in% c("Macro", "Macro_MKI67"))
macro_dt <- dt[macro_cells]
ct <- cor.test(macro_dt$cuproptosis_UCell, macro_dt$tam_m2_UCell,
               method = "spearman", exact = FALSE)
coupling <- data.table(
  subset = "macrophages", n_cells = length(macro_cells),
  spearman_rho = unname(ct$estimate), p_value = ct$p.value)
# Same coupling across all cells for reference
ct_all <- cor.test(dt$cuproptosis_UCell, dt$tam_m2_UCell,
                   method = "spearman", exact = FALSE)
coupling <- rbind(coupling,
  data.table(subset = "all_cells", n_cells = nrow(dt),
             spearman_rho = unname(ct_all$estimate), p_value = ct_all$p.value))
fwrite(coupling, file.path(TAB_DIR, "gse159115_cupro_tam_coupling.csv"))
log_msg(SCRIPT, sprintf("Macro cuproptosis-TAM coupling: rho=%.4f p=%.3g",
                        coupling$spearman_rho[1], coupling$p_value[1]))

# ---- 6. 13-gene signature expression across cell types ----------------------
sig <- fread(SIG_FP)
sig_genes <- sig$gene
expr <- GetAssayData(merged, layer = "data")
sig_avail <- intersect(sig_genes, rownames(expr))
sig_sub <- as.matrix(expr[sig_avail, , drop = FALSE])
sig_expr_dt <- rbindlist(lapply(unique(merged$author_anno), function(a) {
  idx <- which(merged$author_anno == a)
  data.table(author_anno = a,
             gene = sig_avail,
             mean_expr = rowMeans(sig_sub[, idx, drop = FALSE]),
             pct_expr = rowMeans(sig_sub[, idx, drop = FALSE] > 0),
             n_cells = length(idx))
}))
fwrite(sig_expr_dt, file.path(TAB_DIR, "gse159115_signature_expr_by_anno.csv"))

# Per-patient signature expression in macrophages (reproducibility)
macro_pat_dt <- rbindlist(lapply(unique(macro_dt$patient), function(p) {
  idx <- which(merged$author_anno %in% c("Macro", "Macro_MKI67") &
               merged$patient == p)
  data.table(patient = p, gene = sig_avail,
             mean_expr = rowMeans(sig_sub[, idx, drop = FALSE]),
             pct_expr = rowMeans(sig_sub[, idx, drop = FALSE] > 0),
             n_cells = length(idx))
}))
fwrite(macro_pat_dt, file.path(TAB_DIR, "gse159115_signature_macro_by_patient.csv"))

# ---- 7. Persist object ------------------------------------------------------
saveRDS(merged, file.path(RDS_DIR, "gse159115_validated.rds"))
save_session(SCRIPT)
log_msg(SCRIPT, "DONE")
