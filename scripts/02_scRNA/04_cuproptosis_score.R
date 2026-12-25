# =============================================================================
# 04_cuproptosis_score.R
# Cuproptosis program scoring on the two-dataset integrated object.
# Two mechanistically distinct programs are scored separately:
#   - copper transport (SLC31A1, ATP7A, ATP7B, ATOX1)
#   - lipoylated TCA execution (FDX1, LIAS, LIPT1, DLAT, DLD, DLST, PDHA1, PDHB)
# plus the 12-gene anchor total. Suppressive-niche programs (TAM-M2, CD8
# exhaustion, Treg, CAF) are scored for downstream subcluster characterisation.
# Scores use a fast sparse col-mean of the log-normalized data layer (AddModuleScore
# is avoided: it hung on this large v5 object in prior runs). Direction of any
# tumor-vs-normal contrast is reported from the data; no one-way pro-tumor claim.
# Seed 20261224. Root D:/KIRC_IJMS.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(ggplot2); library(patchwork)
})

SCRIPT <- "04_cuproptosis_score"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

# ---- Program gene sets (anchor genes split by mechanism) ---------------------
ref <- fread(file.path(ROOT, "data/reference/reference_genes.csv"), encoding = "UTF-8")
anchor <- ref[category == "anchor_cuproptosis", unique(gene)]

CUPRO_TRANSPORT <- c("SLC31A1", "ATP7A", "ATP7B", "ATOX1")
CUPRO_TCA       <- c("FDX1", "LIAS", "LIPT1", "DLAT", "DLD", "DLST", "PDHA1", "PDHB")
extra_sets <- list(
  tam_m2         = ref[category == "tam_m2", unique(gene)],
  cd8_exhaustion = ref[category == "cd8_exhaustion", unique(gene)],
  treg           = ref[category == "treg", unique(gene)],
  caf            = ref[category == "caf", unique(gene)]
)
PROGRAM_SETS <- list(
  cupro_total    = anchor,
  cupro_transport = CUPRO_TRANSPORT,
  cupro_tca      = CUPRO_TCA
)
PROGRAM_SETS <- c(PROGRAM_SETS, extra_sets)

# ---- Load integrated object --------------------------------------------------
cat("Loading integrated object...\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("Cells:", ncol(obj), "| genes:", nrow(obj), "\n")

expr <- LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")

score_fast <- function(genes) {
  g <- intersect(genes, rownames(expr))
  if (length(g) < 2) return(rep(NA_real_, ncol(expr)))
  Matrix::colMeans(expr[g, , drop = FALSE])
}

obs_report <- list()
for (nm in names(PROGRAM_SETS)) {
  g <- intersect(PROGRAM_SETS[[nm]], rownames(obj))
  missing <- setdiff(PROGRAM_SETS[[nm]], rownames(obj))
  obs_report[[nm]] <- data.table(program = nm, n_observed = length(g),
                                 missing = paste(missing, collapse = ";"))
  obj@meta.data[[paste0("score_", nm)]] <- score_fast(PROGRAM_SETS[[nm]])
}
obs_report <- rbindlist(obs_report)
fwrite(obs_report, file.path(ROOT, "results/tables/scrna_program_gene_coverage.csv"))
cat("\n--- Program gene coverage ---\n"); print(obs_report)

rm(expr); gc(verbose = FALSE)

score_cols <- paste0("score_", names(PROGRAM_SETS))
md <- as.data.table(obj@meta.data)

# ---- Cell-type summary --------------------------------------------------------
ct_long <- melt(md, id.vars = "cell_type", measure.vars = score_cols,
                variable.name = "program", value.name = "score")
ct_long[, program := sub("^score_", "", program)]
celltype_long <- ct_long[, .(n = .N, median = median(score, na.rm = TRUE),
                             mean = mean(score, na.rm = TRUE),
                             q25 = quantile(score, 0.25, na.rm = TRUE),
                             q75 = quantile(score, 0.75, na.rm = TRUE)),
                         by = .(cell_type, program)]
fwrite(celltype_long, file.path(ROOT, "results/tables/scrna_program_scores_by_celltype.csv"))
cat("\n--- Cell-type x program medians ---\n")
print(dcast(celltype_long, cell_type ~ program, value.var = "median"))

# ---- Tumor (ccRCC) vs normal contrast within each cell type -----------------
MIN_N <- 30
wilc <- list()
for (ct in unique(md$cell_type)) {
  sub <- md[cell_type == ct]
  for (sc in score_cols) {
    a <- sub[disease == "ccRCC", get(sc)]
    b <- sub[disease == "normal", get(sc)]
    if (length(a) >= MIN_N && length(b) >= MIN_N) {
      wt <- suppressWarnings(wilcox.test(a, b, exact = FALSE))
      wilc[[length(wilc) + 1]] <- data.table(
        cell_type = ct, program = sub("^score_", "", sc),
        n_ccRCC = length(a), n_normal = length(b),
        median_ccRCC = median(a, na.rm = TRUE), median_normal = median(b, na.rm = TRUE),
        delta = median(a, na.rm = TRUE) - median(b, na.rm = TRUE),
        wilcox_p = wt$p.value)
    }
  }
}
wilc <- rbindlist(wilc)
wilc[, FDR := p.adjust(wilcox_p, method = "BH")]
wilc[, direction := fifelse(delta > 0, "higher in ccRCC",
                     fifelse(delta < 0, "higher in normal", "no difference"))]
fwrite(wilc, file.path(ROOT, "results/tables/scrna_cuproptosis_tumor_vs_normal.csv"))
cat("\n--- ccRCC vs normal cuproptosis contrasts (FDR<0.05) ---\n")
print(wilc[FDR < 0.05][order(program, FDR)])

# ---- Cell-level long table ---------------------------------------------------
long <- md[, c("sample_id", "dataset", "disease", "cell_type", score_cols), with = FALSE]
long[, cell := colnames(obj)]
long <- melt(long, id.vars = c("cell", "sample_id", "dataset", "disease", "cell_type"),
             measure.vars = score_cols, variable.name = "program", value.name = "score")
long[, program := sub("^score_", "", program)]
fwrite(long, file.path(ROOT, "results/tables/scrna_program_scores_long.csv"))
cat("\nLong score table rows:", nrow(long), "\n")

# ---- Persist object with program scores -------------------------------------
cat("Saving scored object...\n")
t_save <- Sys.time()
saveRDS(obj, file.path(ROOT, "results/rds/scrna_integrated.rds"), compress = FALSE)
cat("Saved in", round(as.numeric(Sys.time() - t_save, units = "secs"), 1), "s\n")

# ---- Fig2: cuproptosis scores ------------------------------------------------
score_umap <- function(sc, title) {
  FeaturePlot(obj, features = sc, pt.size = 0.3, order = TRUE) +
    theme_ijms() + ggtitle(title) +
    scale_color_viridis_c(option = "D")
}
p_a <- score_umap("score_cupro_total", "Cuproptosis anchor (12 genes)")
p_b <- score_umap("score_cupro_transport", "Copper transport")
p_c <- score_umap("score_cupro_tca", "Lipoylated TCA execution")

vt <- VlnPlot(obj, features = c("score_cupro_total", "score_cupro_transport",
                                "score_cupro_tca"),
              group.by = "cell_type", pt.size = 0, assay = "RNA") &
  theme_ijms() & theme(axis.text.x = element_text(angle = 45, hjust = 1))

# tumor-vs-normal contrast for the two most abundant lineages
epi <- subset(obj, cell_type %in% c("Tumor/Epithelial", "Normal epithelial"))
tam <- subset(obj, cell_type == "TAM/Macrophage")
box_df <- rbindlist(list(
  as.data.table(epi@meta.data)[, .(lineage = "Epithelial", disease,
    total = score_cupro_total, transport = score_cupro_transport, tca = score_cupro_tca)],
  as.data.table(tam@meta.data)[, .(lineage = "TAM/Macrophage", disease,
    total = score_cupro_total, transport = score_cupro_transport, tca = score_cupro_tca)]
))
box_long <- melt(box_df, id.vars = c("lineage", "disease"),
                 measure.vars = c("total", "transport", "tca"),
                 variable.name = "program", value.name = "score")
p_box <- ggplot(box_long, aes(disease, score, fill = disease)) +
  geom_boxplot(outlier.size = 0.2, width = 0.6) +
  facet_grid(lineage ~ program, scales = "free_y") +
  theme_ijms() + ggtitle("") +
  scale_fill_manual(values = c(ccRCC = OI_VERMILLION, normal = OI_BLUE))

fig2 <- (p_a | p_b | p_c) / vt / p_box
save_fig(fig2, "Fig2_cuproptosis", width_mm = 170, height_mm = 210)

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
