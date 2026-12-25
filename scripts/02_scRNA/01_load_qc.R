# =============================================================================
# 01_load_qc.R
# Per-sample load -> QC -> doublet detection (DoubletFinder) -> subsample cap.
# Produces:
#   results/tables/scrna_qc_summary.csv      per-sample QC funnel
#   results/tables/scrna_cell_qc_meta.csv   per-cell QC metadata
#   results/rds/scrna_qc.rds                 merged QC-passing Seurat object (raw counts)
# Seed 20261224. Root D:/KIRC_IJMS.
# =============================================================================
set.seed(20261224)
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(DoubletFinder)
  library(dplyr)
})

# ---- QC thresholds (declared constants, no magic numbers) -------------------
MIN_NFEATURE   <- 200      # min genes per cell
MAX_NFEATURE   <- 5000     # max genes per cell (doublet proxy)
MIN_NCOUNT     <- 500      # min UMIs per cell
MAX_NCOUNT     <- 40000    # max UMIs per cell (doublet proxy)
MAX_PCT_MT     <- 35       # max percent mitochondrial reads (permissive; normal kidney tubule is mitochondria-rich)
MIN_CELLS_GENE <- 3        # keep gene detected in >= N cells
DF_RATE        <- 0.075     # expected doublet fraction
DF_CAP         <- 4000      # cells used for DoubletFinder computation per sample
MAX_CELLS_PER_SAMPLE <- 3000 # final per-sample subsampling cap
DF_PK          <- 0.09
DF_PN          <- 0.25

log_file <- file.path(ROOT, "results/logs/01_load_qc.log")
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

man <- read.csv(file.path(ROOT, "results/tables/scrna_sample_manifest.csv"), stringsAsFactors = FALSE)
man <- man[man$in_main, ]

mtx_dir <- file.path(ROOT, "data/raw/scRNA/GSE207493/extracted/GSE207493_scRNA-seq/scRNA-seq__zip")
h5_dir  <- file.path(ROOT, "data/raw/scRNA/GSE159115/extracted/GSE159115_RAW")
anno_dir <- file.path(ROOT, "data/raw/scRNA/GSE159115/extracted")

# Original GSE159115 annotation (cross-check only)
load_orig_anno <- function() {
  files <- c(ccRCC = "GSE159115_ccRCC_anno.csv", chRCC = "GSE159115_chRCC_anno.csv",
             normal = "GSE159115_normal_anno.csv")
  al <- list()
  for (k in names(files)) {
    p <- file.path(anno_dir, files[k])
    if (file.exists(p)) { d <- read.csv(p, stringsAsFactors = FALSE); d$disease_orig <- k; al[[k]] <- d }
  }
  a <- do.call(rbind, al)
  a
}
orig_anno <- load_orig_anno()
orig_map <- setNames(orig_anno$anno, orig_anno$cell)

# ---- helpers ----------------------------------------------------------------
harmonize_genes <- function(m) {
  rn <- rownames(m)
  if (is.null(rn) || any(duplicated(rn))) {
    # for mtx input, ensure symbols as rownames are handled outside
    if (any(duplicated(rn))) {
      m <- m[!duplicated(rn), ]
    }
  }
  m
}

read_sample <- function(row) {
  if (row$dataset == "GSE207493") {
    d <- file.path(mtx_dir, row$sample_id)
    m <- Read10X(d)
    # Read10X with 2-col features: use symbol rownames; dedupe by sum
    if (any(duplicated(rownames(m)))) {
      m <- aggregate.Matrix(m, group = rownames(m), fun = "sum")
    }
  } else {
    m <- Read10X_h5(file.path(h5_dir, row$file))
    if (any(duplicated(rownames(m)))) {
      m <- aggregate.Matrix(m, group = rownames(m), fun = "sum")
    }
  }
  m
}

aggregate.Matrix <- function(m, group, fun = "sum") {
  sp <- Matrix::sparseMatrix(
    i = as.integer(factor(group)),
    j = seq_len(ncol(m)),
    x = as.numeric(m@x),
    dims = c(length(unique(group)), ncol(m)),
    dimnames = list(sort(unique(group)), colnames(m))
  )
  sp
}

qc_summary <- list()
sc_list <- list()

for (i in seq_len(nrow(man))) {
  row <- man[i, ]
  cat("\n=== ", row$dataset, row$sample_id, " (", row$disease, ") ===\n", sep = "")
  m <- read_sample(row)
  raw_cells <- ncol(m)

  # gene filter: detected in >= MIN_CELLS_GENE
  keep_gene <- Matrix::rowSums(m > 0) >= MIN_CELLS_GENE
  m <- m[keep_gene, , drop = FALSE]

  col_nf <- Matrix::colSums(m > 0)
  col_um <- Matrix::colSums(m)
  mt <- grep("^MT-", rownames(m), value = TRUE)
  col_mt <- if (length(mt) > 0) 100 * Matrix::colSums(m[mt, , drop = FALSE]) / col_um else rep(0, ncol(m))

  pass_nf   <- col_nf >= MIN_NFEATURE & col_nf <= MAX_NFEATURE
  pass_um   <- col_um >= MIN_NCOUNT & col_um <= MAX_NCOUNT
  pass_mt   <- col_mt <= MAX_PCT_MT
  pass_qc   <- pass_nf & pass_um & pass_mt

  cat("raw:", raw_cells, "| nF pass:", sum(pass_nf), "| UMI pass:", sum(pass_um),
      "| MT pass:", sum(pass_mt), "| combined:", sum(pass_qc), "\n")

  m <- m[, pass_qc, drop = FALSE]
  n_after_qc <- ncol(m)

  meta <- data.frame(
    sample_id  = row$sample_id,
    dataset    = row$dataset,
    disease    = row$disease,
    patient    = row$patient,
    nFeature_RNA = col_nf[pass_qc],
    nCount_RNA   = col_um[pass_qc],
    pct_mt       = col_mt[pass_qc],
    stringsAsFactors = FALSE
  )
  rownames(meta) <- colnames(m)

  # original study annotation cross-check (GSE159115)
  if (row$dataset == "GSE159115") {
    full_barcode <- paste0(row$sample_id, "_", rownames(meta))
    meta$orig_anno <- ifelse(full_barcode %in% names(orig_map), orig_map[full_barcode], NA)
  } else {
    meta$orig_anno <- NA_character_
  }

  sobj <- CreateSeuratObject(m, meta.data = meta, min.cells = 0, min.features = 0)

  # ---- DoubletFinder on a representative subset ---------------------------
  n_exp <- round(DF_RATE * ncol(sobj))
  doublet_call <- rep(FALSE, ncol(sobj))
  names(doublet_call) <- colnames(sobj)
  if (ncol(sobj) > 50 && n_exp > 0) {
    df_idx <- seq_len(min(ncol(sobj), DF_CAP))
    sub <- sobj[, df_idx]
    sub <- NormalizeData(sub, verbose = FALSE)
    sub <- FindVariableFeatures(sub, verbose = FALSE)
    sub <- ScaleData(sub, verbose = FALSE)
    sub <- RunPCA(sub, npcs = 15, verbose = FALSE)
    sub <- RunUMAP(sub, dims = 1:15, verbose = FALSE)
    sub <- doubletFinder(sub, PCs = 1:10, pN = DF_PN, pK = DF_PK,
                         nExp = n_exp, reuse.pANN = NULL, sct = FALSE)
    dcol <- grep("^DF.classifications", colnames(sub@meta.data), value = TRUE)
    if (length(dcol) == 1) {
      calls <- sub@meta.data[[dcol]]
      doublet_call[colnames(sub)] <- calls == "Doublet"
    }
    rm(sub); gc()
  }
  sobj$doublet <- doublet_call
  sobj <- sobj[, !sobj$doublet]
  n_after_dbl <- ncol(sobj)

  # ---- final subsample cap -------------------------------------------------
  if (ncol(sobj) > MAX_CELLS_PER_SAMPLE) {
    set.seed(20261224)
    keep <- sample(colnames(sobj), MAX_CELLS_PER_SAMPLE)
    sobj <- sobj[, keep]
  }
  n_final <- ncol(sobj)

  qc_summary[[i]] <- data.frame(
    dataset = row$dataset, sample_id = row$sample_id, disease = row$disease,
    raw_cells = raw_cells,
    after_feature = sum(pass_nf),
    after_umi = sum(pass_um),
    after_mt = sum(pass_mt),
    after_qc = n_after_qc,
    doublets_removed = n_after_qc - n_after_dbl,
    final_cells = n_final,
    med_nfeature = median(sobj$nFeature_RNA),
    med_ncount = median(sobj$nCount_RNA),
    med_pct_mt = median(sobj$pct_mt),
    stringsAsFactors = FALSE
  )
  sc_list[[row$sample_id]] <- sobj
  rm(m, sobj); gc()
  cat("final:", n_final, "cells\n")
}

qc_sum <- do.call(rbind, qc_summary)
write.csv(qc_sum, file.path(ROOT, "results/tables/scrna_qc_summary.csv"), row.names = FALSE)

# merge
cat("\nMerging", length(sc_list), "samples...\n")
merged <- sc_list[[1]]
if (length(sc_list) > 1) {
  merged <- merge(sc_list[[1]], sc_list[-1], merge.data = FALSE)
}
rm(sc_list); gc()

cell_meta <- merged@meta.data
cell_meta$cell <- rownames(cell_meta)
write.csv(cell_meta, file.path(ROOT, "results/tables/scrna_cell_qc_meta.csv"), row.names = FALSE)

saveRDS(merged, file.path(ROOT, "results/rds/scrna_qc.rds"))
cat("\nTotal QC-passing cells:", ncol(merged), "| genes:", nrow(merged), "\n")
print(qc_sum)

capture.output(sessionInfo(), file = file.path(ROOT, "results/logs/sessionInfo_01_load_qc.txt"))
