# =============================================================================
# 08_candidate_pool.R
# Assemble the two-dataset scRNA candidate gene pool.
# Sources:
#   1. 12 anchor cuproptosis genes, split by mechanism (copper transport vs
#      lipoylated TCA execution).
#   2. Markers of suppressive subclusters (TAM/CD8/CAF), top 25 per cluster,
#      annotated high-cupro if the source cluster's median cupro_total score
#      is at/above the lineage median.
#   3. Epithelial tumor-vs-normal DEG (FindAllMarkers contrast), FDR<0.05,
#      |logFC|>0.5.
# Output columns: gene, evidence, source_cluster, logFC, FDR,
# cuproptosis_relation. Anchor relations are explicit; other genes are
# labelled by evidence class, not claimed as direct cuproptosis drivers.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"

suppressPackageStartupMessages({
  library(Seurat); library(data.table)
})

SCRIPT <- "08_candidate_pool"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

# ---- Anchor sets --------------------------------------------------------------
ref <- fread(file.path(ROOT, "data/reference/reference_genes.csv"), encoding = "UTF-8")
anchor <- ref[category == "anchor_cuproptosis", unique(gene)]
TRANSPORT <- c("SLC31A1", "ATP7A", "ATP7B", "ATOX1")
TCA <- c("FDX1", "LIAS", "LIPT1", "DLAT", "DLD", "DLST", "PDHA1", "PDHB")
rel_of <- function(g) ifelse(g %in% TRANSPORT, "copper_transport",
                      ifelse(g %in% TCA, "lipoylated_TCA_execution", "anchor"))

# ---- Suppressive markers ------------------------------------------------------
mk <- fread(file.path(ROOT, "results/tables/scrna_suppressive_markers.csv"))
prof <- fread(file.path(ROOT, "results/tables/scrna_suppressive_profile.csv"))
lineage_med <- prof[, .(med = median(score_cupro_total, na.rm = TRUE)), by = lineage]
prof <- merge(prof, lineage_med, by = "lineage")
prof[, high_cupro := score_cupro_total >= med]

mk <- merge(mk, prof[, .(lineage, seurat_clusters, high_cupro)],
             by.x = c("lineage", "cluster"), by.y = c("lineage", "seurat_clusters"),
             all.x = TRUE)
mk[, source_cluster := paste0(lineage, ":", cluster)]
mk[, evidence := paste0("suppressive_", lineage, "_marker")]
mk[, relation := fifelse(gene %in% anchor, rel_of(gene),
                  fifelse(high_cupro, "high_cupro_niche_marker", "niche_marker"))]
mk <- mk[order(lineage, cluster, -logFC)]
mk <- mk[, head(.SD, 25), by = .(lineage, cluster)]

pool_mk <- mk[, .(gene, evidence, source_cluster,
                  logFC = round(logFC, 3), FDR = signif(padj, 3),
                  cuproptosis_relation = relation)]

# ---- Epithelial tumor vs normal DEG ------------------------------------------
cat("Loading master object for epithelial DEG...\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
epi <- subset(obj, cell_type %in% c("Tumor/Epithelial", "Normal epithelial"))
rm(obj); gc(verbose = FALSE)
epi_deg <- FindMarkers(epi, ident.1 = "Tumor/Epithelial",
                       ident.2 = "Normal epithelial",
                       group.by = "cell_type", verbose = FALSE,
                       logfc.threshold = 0.5, min.pct = 0.25)
setDT(epi_deg, keep.rownames = "gene")
epi_deg <- epi_deg[p_val_adj < 0.05]
epi_deg[, relation := fifelse(gene %in% anchor, rel_of(gene), "epithelial_tumor_DEG")]
pool_epi <- epi_deg[, .(gene, evidence = "epithelial_tumor_vs_normal_DEG",
                        source_cluster = "Epithelial:Tumor_vs_Normal",
                        logFC = round(avg_log2FC, 3), FDR = signif(p_val_adj, 3),
                        cuproptosis_relation = relation)]
rm(epi); gc(verbose = FALSE)
cat("Epithelial DEG retained:", nrow(epi_deg), "\n")

# ---- Anchor rows ---------------------------------------------------------------
pool_anchor <- data.table(
  gene = anchor,
  evidence = paste0("anchor_", rel_of(anchor)),
  source_cluster = NA_character_,
  logFC = NA_real_,
  FDR = NA_real_,
  cuproptosis_relation = rel_of(anchor)
)

# ---- Combine and collapse by gene ---------------------------------------------
pool <- rbindlist(list(pool_anchor, pool_mk, pool_epi), use.names = TRUE, fill = TRUE)
rel_rank <- c("copper_transport" = 1, "lipoylated_TCA_execution" = 2,
              "high_cupro_niche_marker" = 3, "epithelial_tumor_DEG" = 4,
              "niche_marker" = 5)
pool[, rel_rank := rel_rank[cuproptosis_relation]]
pool[is.na(rel_rank), rel_rank := 6]
setorder(pool, gene, rel_rank)
# keep strongest-evidence row per gene; concatenate extra sources/evidence
pool[, `:=`(
  source_cluster = paste(unique(na.omit(source_cluster)), collapse = ";"),
  evidence = paste(unique(na.omit(evidence)), collapse = ";"),
  best_logFC = logFC[which.min(rel_rank)],
  best_FDR = FDR[which.min(rel_rank)]
), by = gene]
pool <- pool[!duplicated(gene)]
pool[, `:=`(logFC = best_logFC, FDR = best_FDR, best_logFC = NULL,
            best_FDR = NULL, rel_rank = NULL)]
pool[, rel_rank := fcase(cuproptosis_relation == "copper_transport", 1,
  cuproptosis_relation == "lipoylated_TCA_execution", 2, default = 3)]
setorder(pool, rel_rank, gene)
pool[, rel_rank := NULL]

fwrite(pool, file.path(ROOT, "results/tables/scrna_candidate_gene_pool.csv"))
cat("\nCandidate pool genes:", nrow(pool), "\n")
cat("Relation breakdown:\n"); print(table(pool$cuproptosis_relation))
cat("\nAnchor genes in pool:", sum(pool$gene %in% anchor), "\n")

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
