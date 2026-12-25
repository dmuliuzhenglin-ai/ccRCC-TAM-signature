# =============================================================================
# 12_donor_pseudobulk.R
# Donor-level (sample-level) pseudobulk recheck of the suppressive TAM program.
# No joint re-integration; reuses the QC raw-count object and existing cell
# annotation / program scores. Serial, threads=2, memory guard.
#
# Donor = sample_id (patient field collides across samples in GSE159115 and is
# NOT used as the donor key). 32 donors: 26 ccRCC, 6 normal.
#   - GSE159115: 7 ccRCC + 6 normal (clean within-dataset donor comparison).
#   - GSE207493: 19 ccRCC only, no normal; descriptive only, no tumor-normal test.
#
# Outputs: tables + RDS + figure under D:/KIRC_IJMS. Does NOT touch the master
# integrated object or any manuscript draft.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table)
  library(ggplot2); library(patchwork); library(edgeR)
})

SCRIPT <- "12_donor_pseudobulk"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

free_gb <- function() {
  v <- tryCatch(as.numeric(system2("powershell",
    c("-NoProfile","-Command","(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1MB"),
    stdout = TRUE, stderr = TRUE)), error = function(e) NA_real_)
  round(v, 2)
}
guard <- function(step) {
  fg <- free_gb()
  cat(sprintf("[guard] %s | free physical: %s GB | R gc used: %.1f MB\n",
              step, fg, mem_report()$gc_used_MB))
  if (!is.na(fg) && fg < 3) {
    cat("[guard] free memory <3 GB: pausing before further heavy steps.\n")
    stop("MEMORY_GUARD_TRIGGERED")
  }
  invisible(fg)
}

# ---- 1. Per-cell annotation + tam_m2 score ------------------------------------
cat("Loading annotation and tam_m2 scores...\n")
ann <- fread(file.path(ROOT, "results/tables/scrna_celltype_annotation.csv"))
setnames(ann, "cell", "cell")
long <- fread(file.path(ROOT, "results/tables/scrna_program_scores_long.csv"))
tam <- long[program == "tam_m2", .(cell, score_tam_m2 = score)]
ann <- merge(ann, tam, by = "cell", all.x = TRUE)
stopifnot(!any(is.na(ann$score_tam_m2)))
cat("cells:", nrow(ann), "| TAM:", ann[cell_type == "TAM/Macrophage", .N], "\n")

# Main-analysis suppressive TAM threshold (reference: TAM tam_m2 median)
thresh <- median(ann[cell_type == "TAM/Macrophage", score_tam_m2], na.rm = TRUE)
ann[, supp_state := cell_type == "TAM/Macrophage" & score_tam_m2 >= thresh]
cat("suppressive TAM threshold (TAM tam_m2 median):", round(thresh, 4), "\n")

# ---- 2. Donor-level composition / state summary ------------------------------
donor <- ann[, .(
  dataset = dataset[1], disease = disease[1],
  n_cells = .N,
  n_tam = sum(cell_type == "TAM/Macrophage"),
  n_supp = sum(supp_state),
  mean_tam_m2 = mean(score_tam_m2),
  mean_tam_m2_tam = mean(score_tam_m2[cell_type == "TAM/Macrophage"])
), by = sample_id]
donor[, frac_supp_tam := ifelse(n_tam > 0, n_supp / n_tam, NA_real_)]
donor[, frac_supp_all := n_supp / n_cells]
setorder(donor, dataset, disease, sample_id)
cat("\nDonor summary:\n"); print(donor)
cat("\nDonor counts by dataset/disease:\n")
print(donor[, .(n_donors = .N, cells = sum(n_cells)), by = .(dataset, disease)])

# ---- 3. Pseudobulk raw counts (one layer/donor at a time) --------------------
guard("before loading QC raw-count object")
qc <- readRDS(file.path(ROOT, "results/rds/scrna_qc.rds"))
layers <- Layers(qc, assay = "RNA")
qc_md <- as.data.table(qc@meta.data, keep.rownames = "cell")

pb_list <- list(); donor_order <- character()
for (ln in layers) {
  m <- LayerData(qc, assay = "RNA", layer = ln)
  cells <- colnames(m)
  smp <- unique(qc_md[match(cells, cell), sample_id])
  stopifnot(length(smp) == 1)
  pb_list[[smp]] <- Matrix::rowSums(m)
  donor_order <- c(donor_order, smp)
  rm(m); gc(verbose = FALSE)
}
pb <- do.call(cbind, pb_list)
colnames(pb) <- donor_order
pb <- pb[Matrix::rowSums(pb) > 0, , drop = FALSE]
cat("\nPseudobulk matrix:", nrow(pb), "genes x", ncol(pb), "donors\n")
guard("after pseudobulk aggregation")
rm(qc, pb_list); gc(verbose = FALSE)

# align donor meta to pseudobulk columns
donor <- donor[match(colnames(pb), sample_id)]
stopifnot(all(donor$sample_id == colnames(pb)))

# ---- 4. Suppressive TAM marker gene set --------------------------------------
prof <- fread(file.path(ROOT, "results/tables/scrna_suppressive_profile.csv"))
mk <- fread(file.path(ROOT, "results/tables/scrna_suppressive_markers.csv"))
supp_tam_clusters <- prof[lineage == "TAM" & suppressive == TRUE, seurat_clusters]
cat("\nSuppressive TAM clusters:", paste(supp_tam_clusters, collapse = ","), "\n")
mk_supp <- mk[lineage == "TAM" & cluster %in% supp_tam_clusters &
                padj < 0.05 & logFC > 0]
marker_genes <- unique(mk_supp$gene)
marker_genes <- marker_genes[marker_genes %in% rownames(pb)]
cat("Suppressive TAM marker genes present in pseudobulk:", length(marker_genes), "\n")

# donor-level pseudobulk program score: mean log2(CPM+1) over marker genes
lib <- colSums(pb)
cpm <- t(t(pb) / lib * 1e6)
logcpm <- log2(cpm + 1)
donor[, pb_marker_program := colMeans(logcpm[marker_genes, , drop = FALSE])]
# also per-marker CPM mean retained for DE annotation

# ---- 5. Donor-level statistical tests (Wilcoxon, no cell pseudoreplication) --
wilcox_dir <- function(x, g) {
  keep <- !is.na(x)
  x <- x[keep]; g <- g[keep]
  cc <- x[g == "ccRCC"]; no <- x[g == "normal"]
  if (length(cc) < 2 || length(no) < 2)
    return(list(n_cc = length(cc), n_no = length(no),
                median_cc = NA_real_, median_no = NA_real_,
                mean_cc = NA_real_, mean_no = NA_real_,
                delta = NA_real_, AUC = NA_real_, p = NA_real_))
  wt <- suppressWarnings(wilcox.test(cc, no, exact = FALSE))
  list(n_cc = length(cc), n_no = length(no),
       median_cc = median(cc), median_no = median(no),
       mean_cc = mean(cc), mean_no = mean(no),
       delta = median(cc) - median(no),
       AUC = unname(wt$statistic) / (length(cc) * length(no)),
       p = wt$p.value)
}

# clean within-dataset subset: GSE159115 (7 ccRCC vs 6 normal; one normal donor
# has 0 TAM and is excluded from TAM fraction/score comparisons)
sub159 <- donor[dataset == "GSE159115"]
metrics <- c("frac_supp_tam" = "suppressive TAM / TAM fraction",
             "mean_tam_m2_tam" = "mean tam_m2 score in TAM",
             "pb_marker_program" = "pseudobulk suppressive-TAM marker program")
cons <- list()
for (met in names(metrics)) {
  w <- wilcox_dir(sub159[[met]], sub159$disease)
  cons[[length(cons) + 1]] <- data.table(
    comparison = "within_GSE159115_donor",
    metric = met, metric_label = metrics[met],
    n_ccRCC = w$n_cc, n_normal = w$n_no,
    median_ccRCC = w$median_cc, median_normal = w$median_no,
    mean_ccRCC = w$mean_cc, mean_normal = w$mean_no,
    delta = w$delta, AUC = w$AUC, p_value = w$p,
    method = "Wilcoxon rank-sum (donor-level, exact=FALSE)",
    cell_level_direction = "enriched_in_ccRCC",
    consistent = fifelse(!is.na(w$delta) && w$delta > 0, "yes",
                         fifelse(!is.na(w$delta) && w$delta < 0, "no", "NA")))
}
consistency <- rbindlist(cons, use.names = TRUE, fill = TRUE)

# descriptive all-donor medians (GSE207493 ccRCC has no normal comparator)
desc <- donor[, .(dataset = dataset[1], disease = disease[1],
                  n_donors = .N,
                  median_frac_supp_tam = median(frac_supp_tam, na.rm = TRUE),
                  median_mean_tam_m2_tam = median(mean_tam_m2_tam, na.rm = TRUE),
                  median_pb_marker_program = median(pb_marker_program, na.rm = TRUE)),
              by = .(dataset, disease)]
cat("\nAll-donor descriptive medians:\n"); print(desc)

# ---- 6. edgeR QL pseudobulk DE (within GSE159115 donors) ---------------------
de_sub <- donor[dataset == "GSE159115", sample_id]
y <- DGEList(counts = pb[, de_sub, drop = FALSE],
             group = donor[match(de_sub, sample_id), disease])
keep <- filterByExpr(y, group = y$samples$group)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
design <- model.matrix(~ group, data = y$samples)
colnames(design) <- c("intercept", "ccRCC_vs_normal")
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = "ccRCC_vs_normal")
de <- as.data.table(qlf$table, keep.rownames = "gene")
setnames(de, c("logFC", "logCPM", "F", "PValue"), c("logFC", "logCPM", "F", "p_value"))
de[, FDR := p.adjust(p_value, method = "BH")]
de[, in_supp_marker := gene %in% marker_genes]
setorder(de, p_value)
cat("\nedgeR QL DE genes tested:", nrow(de),
    "| FDR<0.05:", de[FDR < 0.05, .N], "\n")
de_markers <- de[in_supp_marker == TRUE]
cat("Suppressive TAM markers tested:", nrow(de_markers),
    "| FDR<0.05:", de_markers[FDR < 0.05, .N], "\n")
print(de_markers[order(p_value)][1:min(15, .N), .(gene, logFC, logCPM, p_value, FDR)])

# ---- 7. Save tables / RDS ----------------------------------------------------
fwrite(donor, file.path(ROOT, "results/tables/scrna_donor_pseudobulk_summary.csv"))
fwrite(consistency, file.path(ROOT, "results/tables/scrna_donor_level_consistency.csv"))
fwrite(de_markers[order(p_value)],
       file.path(ROOT, "results/tables/scrna_donor_pseudobulk_supp_marker_DE.csv"))
fwrite(de[order(p_value)][FDR < 0.05],
       file.path(ROOT, "results/tables/scrna_donor_pseudobulk_DE_FDR05.csv"))
saveRDS(list(counts = pb, donor_meta = donor, marker_genes = marker_genes,
             threshold = thresh, supp_tam_clusters = supp_tam_clusters),
        file.path(ROOT, "results/rds/scrna_donor_pseudobulk.rds"))

# ---- 8. Figure --------------------------------------------------------------
donor[, grp := fifelse(dataset == "GSE159115" & disease == "ccRCC", "159 ccRCC",
                fifelse(dataset == "GSE159115" & disease == "normal", "159 normal",
                        "207 ccRCC"))]
donor[, grp := factor(grp, levels = c("159 ccRCC", "159 normal", "207 ccRCC"))]
pal <- c("159 ccRCC" = OI_VERMILLION, "159 normal" = OI_BLUE,
         "207 ccRCC" = "#999999")
x_theme <- theme(axis.text.x = element_text(angle = 30, hjust = 1))

p1 <- ggplot(donor, aes(grp, frac_supp_tam, fill = grp)) +
  geom_boxplot(outlier.size = 0.3, width = 0.6) +
  geom_jitter(width = 0.12, size = 1.1, color = "black") +
  scale_fill_manual(values = pal) + theme_ijms() +
  theme(legend.position = "none") + x_theme +
  labs(x = NULL, y = "suppressive TAM / TAM fraction", title = "Suppressive TAM fraction")

p2 <- ggplot(donor, aes(grp, mean_tam_m2_tam, fill = grp)) +
  geom_boxplot(outlier.size = 0.3, width = 0.6) +
  geom_jitter(width = 0.12, size = 1.1, color = "black") +
  scale_fill_manual(values = pal) + theme_ijms() +
  theme(legend.position = "none") + x_theme +
  labs(x = NULL, y = "mean tam_m2 score (TAM)", title = "TAM m2 score")

p3 <- ggplot(donor, aes(grp, pb_marker_program, fill = grp)) +
  geom_boxplot(outlier.size = 0.3, width = 0.6) +
  geom_jitter(width = 0.12, size = 1.1, color = "black") +
  scale_fill_manual(values = pal) + theme_ijms() +
  theme(legend.position = "none") + x_theme +
  labs(x = NULL, y = "pseudobulk program (mean log2CPM)", title = "Pseudobulk TAM-marker program")

fig <- (p1 | p2 | p3)
save_fig(fig, "Fig_donor_pseudobulk", width_mm = 170, height_mm = 70)

cat("\nMemory report:\n"); print(mem_report())
cat("free physical at end:", free_gb(), "GB\n")
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
cat("DONE\n")
