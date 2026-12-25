# Final integrity check for the two-dataset scRNA deliverables.
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
suppressPackageStartupMessages({ library(Seurat); library(data.table) })

obj <- readRDS(file.path(ROOT, "results/rds/scrna_integrated.rds"))
cat("Master RDS cells:", ncol(obj), "| genes:", nrow(obj), "\n")
cat("Reductions:", paste(names(obj@reductions), collapse = ","), "\n")
ct <- table(obj$cell_type, useNA = "ifany")
cat("NA cell_type:", sum(is.na(obj$cell_type)), "\n")
print(ct)
cat("disease split:\n"); print(table(obj$disease, useNA = "ifany"))

pool <- fread(file.path(ROOT, "results/tables/scrna_candidate_gene_pool.csv"))
need <- c("gene", "evidence", "source_cluster", "logFC", "FDR", "cuproptosis_relation")
cat("Pool columns OK:", identical(colnames(pool), need), "| rows:", nrow(pool), "\n")
anchor <- c("FDX1","LIAS","LIPT1","DLAT","DLD","DLST","PDHA1","PDHB",
            "SLC31A1","ATP7A","ATP7B","ATOX1")
cat("Anchor present:", sum(anchor %in% pool$gene), "/", length(anchor), "\n")
print(pool[cuproptosis_relation %in% c("copper_transport", "lipoylated_TCA_execution"),
           .(gene, cuproptosis_relation)])

for (tb in c("scrna_qc_summary.csv", "scrna_celltype_annotation.csv",
             "scrna_suppressive_markers.csv", "scrna_suppressive_profile.csv",
             "scrna_suppressive_proportion.csv",
             "scrna_cellchat_network_summary.csv",
             "scrna_cellchat_lr_interactions.csv",
             "scrna_pseudotime_summary.csv",
             "scrna_pseudotime_program_correlation.csv",
             "scrna_cuproptosis_tumor_vs_normal.csv",
             "scrna_program_scores_by_celltype.csv")) {
  p <- file.path(ROOT, "results/tables", tb)
  d <- fread(p)
  cat(sprintf("OK %-45s rows=%d cols=%d\n", tb, nrow(d), ncol(d)))
}

figs <- c("Fig1_scRNA_atlas", "Fig2_cuproptosis", "Fig3_cellchat_pseudotime",
          "SuppFig1_marker_dotplot", "SuppFig2_subcluster_markers")
for (f in figs) {
  pdf <- file.path(ROOT, "figures", paste0(f, ".pdf"))
  png <- file.path(ROOT, "figures", paste0(f, ".png"))
  cat(sprintf("FIG %-32s pdf=%s png=%s\n", f, file.exists(pdf), file.exists(png)))
}
cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs/sessionInfo_10_verify_all.txt"))
