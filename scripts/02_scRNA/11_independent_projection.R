# =============================================================================
# 11_independent_projection.R
# Leave-one-dataset-out (LODO) projection of the M2 12-gene signature and the
# reference-defined suppressive TAM state between the two complete scRNA
# datasets. GSE269826 is NOT used as a discovery or validation cohort.
#
# Definition (fixed before running):
#   - M2 signature score = sparse col-mean of log-normalized expression over
#     the 12 M2 genes (fast sparse mean; AddModuleScore hangs in this env).
#   - Suppressive TAM state = cell_type == "TAM/Macrophage" AND score_tam_m2
#     >= reference-dataset TAM median (threshold transferred to target).
#   - Direction A: reference GSE207493 -> target GSE159115.
#   - Direction B: reference GSE159115 -> target GSE207493 (target has no
#     normal sample; only target-ccRCC vs reference-normal baseline comparison
#     is possible; no within-target tumor-normal test is claimed).
# No joint integration is used for scoring/state: thresholds and gene set come
# from the reference; target cells are scored on their own expression.
# Seed 20261224. Root D:/KIRC_IJMS.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(ggplot2); library(patchwork)
})

SCRIPT <- "11_independent_projection"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

M2_GENES <- c("LUCAT1", "MT1G", "XCL1", "AURKB", "HJURP", "TROAP", "TPSB2",
              "DLAT", "DPEP1", "SLC6A3", "ALDOB", "LILRA4")
MIN_TAM <- 50
set.seed(SEED)

# ---- Load master (expression + already-computed lineage/TAM scores) ----------
cat("Loading master object...\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
expr <- LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")
md <- as.data.table(obj@meta.data)
md[, cell := colnames(obj)]
M2_GENES <- intersect(M2_GENES, rownames(expr))
cat("M2 genes used:", length(M2_GENES), "/12:", paste(M2_GENES, collapse = ","), "\n")

score_set <- function(cells, genes) Matrix::colMeans(expr[genes, cells, drop = FALSE])
md[, score_M2 := score_set(cell, M2_GENES)]

# ---- Main-analysis direction (full two-dataset master) ------------------------
tam_md <- md[cell_type == "TAM/Macrophage"]
main_thresh <- median(tam_md$score_tam_m2, na.rm = TRUE)
md[, main_state := cell_type == "TAM/Macrophage" & score_tam_m2 >= main_thresh]

m2_by_dis <- md[, .(median_M2 = median(score_M2), mean_M2 = mean(score_M2),
                    n = .N), by = disease]
state_by_dis <- md[cell_type == "TAM/Macrophage",
                   .(n_tam = .N, n_state = sum(main_state),
                     frac_state = mean(main_state)), by = disease]
cat("\nMain-analysis M2 by disease:\n"); print(m2_by_dis)
cat("Main-analysis suppressive TAM by disease:\n"); print(state_by_dis)

main_m2_delta <- m2_by_dis[disease == "ccRCC", median_M2] -
  m2_by_dis[disease == "normal", median_M2]
main_state_delta <- state_by_dis[disease == "ccRCC", frac_state] -
  state_by_dis[disease == "normal", frac_state]
main_m2_dir <- fifelse(main_m2_delta > 0, "higher_in_ccRCC", "higher_in_normal")
main_state_dir <- fifelse(main_state_delta > 0, "enriched_in_ccRCC", "enriched_in_normal")
cat("Main M2 delta (ccRCC-normal):", main_m2_delta, "| direction:", main_m2_dir, "\n")
cat("Main suppressive-TAM delta:", main_state_delta, "| direction:", main_state_dir, "\n")

# ---- Helper: contrast M2 score and state fraction ---------------------------
auc_wilcox <- function(x, y) {
  wt <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
  n1 <- length(x); n2 <- length(y)
  list(p = wt$p.value, AUC = unname(wt$statistic) / (n1 * n2))
}

contrast_m2 <- function(tgt, ref_normal, tag) {
  cc <- tgt[disease == "ccRCC", score_M2]
  no <- tgt[disease == "normal", score_M2]
  res <- list(direction = tag, metric = "M2_signature_score",
              n_cells_ccRCC = length(cc), n_cells_normal = length(no))
  if (length(no) >= MIN_TAM) {
    au <- auc_wilcox(cc, no)
    res$median_ccRCC <- median(cc); res$median_normal <- median(no)
    res$delta <- median(cc) - median(no)
    res$AUC <- au$AUC; res$p_value <- au$p
    res$comparison <- "target_ccRCC_vs_target_normal"
    res$reproduced <- fifelse(sign(res$delta) == sign(main_m2_delta), "yes", "no")
  } else {
    # target lacks normal: compare target ccRCC against reference normal baseline
    no <- ref_normal$score_M2
    au <- auc_wilcox(cc, no)
    res$median_ccRCC <- median(cc); res$median_normal <- median(no)
    res$delta <- median(cc) - median(no)
    res$AUC <- au$AUC; res$p_value <- au$p
    res$comparison <- "target_ccRCC_vs_reference_normal_baseline"
    res$reproduced <- fifelse(sign(res$delta) == sign(main_m2_delta), "yes", "no")
  }
  as.data.table(res)
}

contrast_state <- function(tgt, ref_normal, tag) {
  t_tam <- tgt[cell_type == "TAM/Macrophage"]
  cc <- t_tam[disease == "ccRCC"]; no <- t_tam[disease == "normal"]
  res <- list(direction = tag, metric = "suppressive_TAM_fraction",
              n_cells_ccRCC = nrow(cc), n_cells_normal = nrow(no))
  state_frac <- function(d) mean(d$supp_state, na.rm = TRUE)
  if (nrow(no) >= MIN_TAM) {
    mat <- matrix(c(sum(cc$supp_state), nrow(cc) - sum(cc$supp_state),
                    sum(no$supp_state), nrow(no) - sum(no$supp_state)),
                  nrow = 2, byrow = TRUE)
    ft <- fisher.test(mat)
    res$frac_ccRCC <- state_frac(cc); res$frac_normal <- state_frac(no)
    res$odds_ratio <- unname(ft$estimate); res$p_value <- ft$p.value
    res$comparison <- "target_ccRCC_vs_target_normal"
    res$reproduced <- fifelse(sign(res$frac_ccRCC - res$frac_normal) ==
                              sign(main_state_delta), "yes", "no")
  } else {
    ref_no_tam <- ref_normal[cell_type == "TAM/Macrophage"]
    ft <- fisher.test(matrix(c(sum(cc$supp_state), nrow(cc) - sum(cc$supp_state),
                               sum(ref_no_tam$supp_state),
                               nrow(ref_no_tam) - sum(ref_no_tam$supp_state)),
                             nrow = 2, byrow = TRUE))
    res$frac_ccRCC <- state_frac(cc)
    res$frac_normal <- mean(ref_no_tam$supp_state, na.rm = TRUE)
    res$odds_ratio <- unname(ft$estimate); res$p_value <- ft$p.value
    res$comparison <- "target_ccRCC_vs_reference_normal_baseline"
    res$reproduced <- fifelse(sign(res$frac_ccRCC - res$frac_normal) ==
                              sign(main_state_delta), "yes", "no")
  }
  as.data.table(res)
}

# ---- Direction A: ref GSE207493 -> target GSE159115 ---------------------------
refA <- md[dataset == "GSE207493"]
tgtA <- md[dataset == "GSE159115"]
threshA <- median(refA[cell_type == "TAM/Macrophage", score_tam_m2], na.rm = TRUE)
tgtA[, supp_state := cell_type == "TAM/Macrophage" & score_tam_m2 >= threshA]
refA[, supp_state := cell_type == "TAM/Macrophage" & score_tam_m2 >= threshA]
refA_normal <- refA[disease == "normal"]
cat("\nDirection A ref=GSE207493 target=GSE159115 | TAM threshold:", threshA, "\n")

resA_m2 <- contrast_m2(tgtA, refA_normal, "A:GSE207493->GSE159115")
resA_state <- contrast_state(tgtA, refA_normal, "A:GSE207493->GSE159115")

# ---- Direction B: ref GSE159115 -> target GSE207493 ---------------------------
refB <- md[dataset == "GSE159115"]
tgtB <- md[dataset == "GSE207493"]
threshB <- median(refB[cell_type == "TAM/Macrophage", score_tam_m2], na.rm = TRUE)
tgtB[, supp_state := cell_type == "TAM/Macrophage" & score_tam_m2 >= threshB]
refB[, supp_state := cell_type == "TAM/Macrophage" & score_tam_m2 >= threshB]
refB_normal <- refB[disease == "normal"]
cat("Direction B ref=GSE159115 target=GSE207493 | TAM threshold:", threshB, "\n")

resB_m2 <- contrast_m2(tgtB, refB_normal, "B:GSE159115->GSE207493")
resB_state <- contrast_state(tgtB, refB_normal, "B:GSE159115->GSE207493")

consistency <- rbindlist(list(resA_m2, resA_state, resB_m2, resB_state),
                          use.names = TRUE, fill = TRUE)
consistency[, `:=`(reference_dataset = c("GSE207493", "GSE207493",
                  "GSE159115", "GSE159115"),
                  target_dataset = c("GSE159115", "GSE159115",
                  "GSE207493", "GSE207493"))]
consistency[, main_direction := fifelse(metric == "M2_signature_score",
                                       main_m2_dir, main_state_dir)]
setcolorder(consistency, c("direction", "reference_dataset", "target_dataset",
  "metric", "comparison", "n_cells_ccRCC", "n_cells_normal", "median_ccRCC",
  "median_normal", "delta", "frac_ccRCC", "frac_normal", "odds_ratio", "AUC",
  "p_value", "main_direction", "reproduced"))
fwrite(consistency, file.path(ROOT, "results/tables/scrna_independent_projection_consistency.csv"))
cat("\nConsistency table:\n"); print(consistency)

# ---- Sample counts -------------------------------------------------------------
sample_counts <- md[, .(n_samples = uniqueN(sample_id)), by = .(dataset, disease)]
cat("\nSample counts:\n"); print(sample_counts)

# ---- Target-only projection objects (own PCA/UMAP, no joint integration) ------
build_target_obj <- function(target_md, tag) {
  cells <- target_md$cell
  sub_expr <- expr[, cells, drop = FALSE]
  meta <- target_md[, .(sample_id, dataset, disease, patient, cell_type,
                        score_M2, supp_state, score_tam_m2)]
  rownames(meta) <- cells
  a <- CreateAssay5Object(counts = sub_expr, data = sub_expr)
  sobj <- CreateSeuratObject(a, meta.data = meta, min.cells = 0, min.features = 0)
  sobj <- FindVariableFeatures(sobj, nfeatures = 2000, verbose = FALSE)
  sobj <- ScaleData(sobj, features = VariableFeatures(sobj), verbose = FALSE)
  sobj <- RunPCA(sobj, npcs = 30, verbose = FALSE)
  sobj <- RunUMAP(sobj, dims = 1:20, verbose = FALSE, seed.use = SEED)
  saveRDS(sobj, file.path(ROOT, "results/rds",
          paste0("scrna_projection_", tag, ".rds")))
  cat("Saved projection object:", tag, "| cells:", ncol(sobj), "\n")
  sobj
}

objA <- build_target_obj(tgtA, "GSE159115")
objB <- build_target_obj(tgtB, "GSE207493")
rm(expr); gc(verbose = FALSE)

# ---- Figure -------------------------------------------------------------------
pA_m2 <- FeaturePlot(objA, "score_M2", pt.size = 0.3, order = TRUE) +
  theme_ijms() + ggtitle("A target GSE159115: M2 signature") +
  scale_color_viridis_c(option = "D")
pA_state <- DimPlot(objA, group.by = "supp_state", pt.size = 0.3,
                    cols = c("FALSE" = "grey85", "TRUE" = OI_VERMILLION)) +
  theme_ijms() + ggtitle("A target GSE159115: suppressive TAM")
pB_m2 <- FeaturePlot(objB, "score_M2", pt.size = 0.3, order = TRUE) +
  theme_ijms() + ggtitle("B target GSE207493: M2 signature") +
  scale_color_viridis_c(option = "D")
pB_state <- DimPlot(objB, group.by = "supp_state", pt.size = 0.3,
                    cols = c("FALSE" = "grey85", "TRUE" = OI_VERMILLION)) +
  theme_ijms() + ggtitle("B target GSE207493: suppressive TAM")

# M2 boxplots
boxA <- ggplot(tgtA, aes(disease, score_M2, fill = disease)) +
  geom_boxplot(outlier.size = 0.2, width = 0.6) + theme_ijms() +
  scale_fill_manual(values = c(ccRCC = OI_VERMILLION, normal = OI_BLUE)) +
  ggtitle("A M2 score: GSE159115")
boxB_df <- rbind(
  data.frame(source = "target_GSE207493", disease = "ccRCC", score_M2 = tgtB$score_M2),
  data.frame(source = "ref_GSE159115_normal", disease = "normal",
             score_M2 = refB_normal$score_M2))
boxB <- ggplot(boxB_df, aes(disease, score_M2, fill = disease)) +
  geom_boxplot(outlier.size = 0.2, width = 0.6) + theme_ijms() +
  scale_fill_manual(values = c(ccRCC = OI_VERMILLION, normal = OI_BLUE)) +
  ggtitle("B M2 score: target ccRCC vs ref normal")

# State fraction bars
state_bar <- rbindlist(list(
  tgtA[, .(direction = "A:GSE207493->GSE159115", frac = mean(supp_state[cell_type == "TAM/Macrophage"])),
       by = disease],
  tgtB[, .(direction = "B:GSE159115->GSE207493", frac = mean(supp_state[cell_type == "TAM/Macrophage"])),
       by = disease]))
p_statebar <- ggplot(state_bar, aes(direction, frac, fill = disease)) +
  geom_col(position = position_dodge(0.8), width = 0.7) + theme_ijms() +
  scale_fill_manual(values = c(ccRCC = OI_VERMILLION, normal = OI_BLUE)) +
  ylab("suppressive TAM fraction") + ggtitle("Suppressive TAM enrichment")

fig <- (pA_m2 | pA_state | boxA) / (pB_m2 | pB_state | boxB) / p_statebar
save_fig(fig, "Fig_independent_projection", width_mm = 170, height_mm = 200)

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
