# =============================================================================
# 01b_inspect_qc.R
# Inspect the existing QC-passing object: dims, sample/disease distribution,
# marker gene presence, QC medians. Relabels disease from the corrected manifest.
# Seed 20261224.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({ library(Seurat); library(data.table) })

SCRIPT <- "01b_inspect_qc"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

cat("Free before load (MB):", mem_report()$R_MB, "\n")
obj <- readRDS(file.path(ROOT, "results/rds/scrna_qc.rds"))
cat("Cells:", ncol(obj), "| genes:", nrow(obj), "\n")

cat("\n--- old meta disease x sample ---\n")
print(table(obj$sample_id, obj$disease))

man <- fread(file.path(ROOT, "results/tables/scrna_sample_manifest.csv"))
dm <- setNames(man$disease, man$sample_id)
obj$disease_new <- unname(dm[match(obj$sample_id, names(dm))])
cat("\n--- corrected disease (manifest) vs object disease ---\n")
print(table(obj$disease_new, obj$disease, useNA = "ifany"))

# marker presence
markers <- c("EPCAM","KRT8","CD3D","CD8A","CD4","NKG7","LYZ","CD68","CD163","MS4A1",
             "TPSAB1","PECAM1","COL1A1","FOXP3","PDCD1","SLC31A1","FDX1","DLAT","PDHB")
present <- markers[markers %in% rownames(obj)]
cat("\nMarkers present:", length(present), "/", length(markers), "\n")
cat("Missing:", paste(setdiff(markers, present), collapse = ", "), "\n")

# per-sample QC medians
md <- as.data.table(obj@meta.data)
summ <- md[, .(n = .N, med_nFeature = median(nFeature_RNA), med_nCount = median(nCount_RNA),
               med_pct_mt = median(pct_mt)), by = .(dataset, sample_id, disease_new)]
setorder(summ, dataset, sample_id)
print(summ)

cat("\nMemory report:\n"); print(mem_report())
writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
