# =============================================================================
# 01_tcga_preprocess_deg.R
# Stage 1-2: TCGA-KIRC preprocessing (Ensembl->symbol, dedupe, tumor/normal
# split, normalisation) and tumor-vs-normal DEG (edgeR QL primary; DESeq2
# rounded-count cross-check). Anchor: cuproptosis.
# Outputs: rds bulk_tcga_*; tables bulk_tcga_deg_*.csv
# =============================================================================
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("01_tcga_preprocess_deg")

suppressPackageStartupMessages({
  library(edgeR); library(DESeq2); library(org.Hs.eg.db); library(AnnotationDbi)
  library(data.table)
})

clin_dir <- file.path(RAW, "bulk/TCGA-KIRC")

# ---- 1. Read matrices --------------------------------------------------------
cat("[1] Reading STAR counts ...\n")
cnt <- fread(file.path(clin_dir, "TCGA-KIRC.star_counts.tsv.gz"), data.table = FALSE)
ens <- cnt[[1]]; cnt <- as.matrix(cnt[, -1]); rownames(cnt) <- ens
cat("  counts raw:", nrow(cnt), "x", ncol(cnt), "\n")

cat("[1b] Reading FPKM-UQ ...\n")
fpk <- fread(file.path(clin_dir, "TCGA-KIRC.star_fpkm-uq.tsv.gz"), data.table = FALSE)
ens2 <- fpk[[1]]; fpk <- as.matrix(fpk[, -1]); rownames(fpk) <- ens2
cat("  fpkm raw:", nrow(fpk), "x", ncol(fpk), "\n")

cat("[1c] Reading HiSeqV2 log2 FPKM (symbol) ...\n")
hs <- fread(cmd = paste("gzip -dc", shQuote(file.path(clin_dir, "HiSeqV2.gz"))),
            data.table = FALSE)
hs_sym <- hs[[1]]; hs <- as.matrix(hs[, -1]); rownames(hs) <- hs_sym
cat("  HiSeqV2:", nrow(hs), "x", ncol(hs), "\n")

# normalise sample barcodes to 15 chars
colnames(cnt) <- sapply(colnames(cnt), norm_barcode)
colnames(fpk) <- sapply(colnames(fpk), norm_barcode)
colnames(hs)  <- sapply(colnames(hs),  norm_barcode)
# collapse duplicated normalised barcodes (keep first)
dup <- duplicated(colnames(cnt)); if (any(dup)) {
  cat("  duplicated count barcodes:", sum(dup), "; keeping first\n")
  cnt <- cnt[, !dup]; fpk <- fpk[, !duplicated(colnames(fpk))]
}
common_samp <- Reduce(intersect, list(colnames(cnt), colnames(fpk), colnames(hs)))
cnt <- cnt[, common_samp]; fpk <- fpk[, common_samp]; hs <- hs[, common_samp]
cat("  common samples:", length(common_samp), "\n")

# ---- 2. Ensembl -> symbol ----------------------------------------------------
ens_base <- sub("\\.[0-9]+$", "", rownames(cnt))
sym_map <- mapIds(org.Hs.eg.db, keys = ens_base, keytype = "ENSEMBL",
                  column = "SYMBOL", multiVals = "first")
has_sym <- !is.na(sym_map)
cat("  Ensembl mapped to symbol:", sum(has_sym), "/", length(has_sym), "\n")

cnt <- cnt[has_sym, ]; fpk <- fpk[has_sym, ]
sym <- sym_map[has_sym]
# dedupe symbols: retain row with highest mean raw count
mean_expr <- rowMeans(cnt)
ord <- order(sym, -mean_expr)
cnt <- cnt[ord, ]; fpk <- fpk[ord, ]; sym <- sym[ord]
keep <- !duplicated(sym)
cnt <- cnt[keep, ]; fpk <- fpk[keep, ]; sym <- sym[keep]
rownames(cnt) <- sym; rownames(fpk) <- sym
cat("  after symbol dedupe:", nrow(cnt), "genes x", ncol(cnt), "samples\n")

# log2 FPKM-UQ expression (used for WGCNA / infiltration / scoring)
log2expr <- log2(fpk + 1)

# ---- 3. Sample type split ----------------------------------------------------
type <- sapply(colnames(cnt), barcode_type)
cat("  sample types: tumor=", sum(type == "tumor"), " normal=", sum(type == "normal"),
    " unknown=", sum(type == "unknown"), "\n")

# ---- 4. Clinical + survival --------------------------------------------------
clin <- fread(file.path(clin_dir, "KIRC_clinicalMatrix.tsv"), data.table = FALSE)
clin$sample <- sapply(clin$sampleID, norm_barcode)
sv <- fread(file.path(clin_dir, "KIRC_survival.txt"), data.table = FALSE)
sv$sample <- sapply(sv$sample, norm_barcode)

pick <- function(df, cols) {
  cols <- cols[cols %in% colnames(df)]
  if (length(cols) == 0) return(data.frame(row.names = df$sample))
  out <- df[, cols, drop = FALSE]; rownames(out) <- df$sample; out
}
clin_sub <- pick(clin, c("age_at_initial_pathologic_diagnosis", "gender",
                         "pathologic_stage", "neoplasm_histologic_grade",
                         "vital_status", "sample_type"))
sv_sub <- pick(sv, c("OS", "OS.time", "DSS", "DSS.time", "PFI", "PFI.time"))

meta <- data.frame(sample = common_samp, type = type[common_samp],
                   row.names = common_samp, stringsAsFactors = FALSE)
meta <- cbind(meta, clin_sub[common_samp, , drop = FALSE])
meta <- cbind(meta, sv_sub[common_samp, , drop = FALSE])
meta$OS.time <- suppressWarnings(as.numeric(meta$OS.time))
meta$OS <- suppressWarnings(as.numeric(meta$OS))
meta$age_at_initial_pathologic_diagnosis <-
  suppressWarnings(as.numeric(meta$age_at_initial_pathologic_diagnosis))
cat("  meta rows:", nrow(meta), " with OS time:", sum(!is.na(meta$OS.time)), "\n")

# ---- 5. Save preprocessed objects --------------------------------------------
save_rds(list(counts = cnt, fpkm = fpk, log2expr = log2expr,
               hiseq_log2 = hs, meta = meta, seed = SEED),
         "bulk_tcga_preprocess")

# ---- 6. DEG: edgeR quasi-likelihood (tumor vs normal) -----------------------
grp <- factor(type[colnames(cnt)], levels = c("normal", "tumor"))
y <- DGEList(counts = cnt, group = grp)
# low-expression filter: CPM > threshold in at least the smaller group size
min_n <- min(table(grp))
keep_expr <- rowSums(cpm(y) > EXPR_CPM) >= min_n
y <- y[keep_expr, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
cat("[6] edgeR DEG on", nrow(y), "expressed genes; groups:",
    paste(names(table(grp)), table(grp), collapse = " "), "\n")

design <- model.matrix(~grp)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = "grptumor")
tt <- topTags(qlf, n = Inf, sort.by = "PValue")$table
tt$gene <- rownames(tt)
tt <- tt[, c("gene", "logFC", "logCPM", "F", "PValue", "FDR")]
colnames(tt) <- c("gene", "log2FC_edgeR", "logCPM", "F", "P_value", "FDR_edgeR")
tt$sig_edgeR <- with(tt, abs(log2FC_edgeR) >= DEG_LOG2FC & FDR_edgeR < DEG_FDR)
cat("  edgeR DEGs (|log2FC|>=0.5 & FDR<0.05):", sum(tt$sig_edgeR),
    " up:", sum(tt$sig_edgeR & tt$log2FC_edgeR > 0),
    " down:", sum(tt$sig_edgeR & tt$log2FC_edgeR < 0), "\n")
write_csv(tt, "bulk_tcga_deg_edgeR")

# ---- 7. DESeq2 cross-check (round fractional counts to integer) -------------
cat("[7] DESeq2 cross-check ...\n")
dds <- DESeqDataSetFromMatrix(countData = round(cnt[keep_expr, ]),
                              colData = data.frame(group = grp, row.names = colnames(cnt)),
                              design = ~group)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("group", "tumor", "normal"))
res <- as.data.frame(res)
res$gene <- rownames(res)
res <- res[, c("gene", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
colnames(res) <- c("gene", "log2FC_DESeq2", "lfcSE", "stat", "P_value_DESeq2", "FDR_DESeq2")
res$sig_DESeq2 <- with(res, abs(log2FC_DESeq2) >= DEG_LOG2FC & FDR_DESeq2 < DEG_FDR)
cat("  DESeq2 DEGs:", sum(res$sig_DESeq2, na.rm = TRUE), "\n")
write_csv(res, "bulk_tcga_deg_deseq2")

# merged DEG table
deg <- merge(tt, res[, c("gene", "log2FC_DESeq2", "FDR_DESeq2", "sig_DESeq2")],
             by = "gene", all.x = TRUE)
deg <- deg[order(deg$FDR_edgeR), ]
write_csv(deg, "bulk_tcga_deg")

# ---- 8. Cuproptosis anchor gene status in DEG -------------------------------
cup <- deg[deg$gene %in% CUPROPTOSIS_GENES, ]
cat("[8] Cuproptosis anchor genes in DEG table:\n"); print(cup[, c("gene","log2FC_edgeR","FDR_edgeR")])
write_csv(cup, "bulk_tcga_cuproptosis_deg")

cat("\nDONE 01. objects in:", RDIR, "\n")
end_log(con, "01_tcga_preprocess_deg")
