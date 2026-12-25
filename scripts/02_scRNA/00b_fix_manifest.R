# =============================================================================
# 00b_fix_manifest.R
# Re-derive GSE159115 sample disease labels from the GEO series matrix
# (tissue + tumor subtype), cross-checked against the original study annotation
# CSVs, and rewrite scrna_sample_manifest.csv. chRCC is flagged out of the main
# ccRCC analysis. GSE207493 samples are all ccRCC.
# Seed 20261224. Root D:/KIRC_IJMS.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

suppressPackageStartupMessages({
  library(data.table)
})

SCRIPT <- "00b_fix_manifest"
log_file <- file.path(ROOT, "results/logs", paste0(SCRIPT, ".log"))
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt"); sink(con, split = TRUE); on.exit({ sink(); close(con) })

sm_path <- file.path(ROOT, "data/raw/scRNA/metadata/extracted/GSE159115_series_matrix.txt")
anno_dir <- file.path(ROOT, "data/raw/scRNA/GSE159115/extracted")

# ---- Parse series matrix -----------------------------------------------------
lines <- readLines(sm_path, warn = FALSE)
parse_row <- function(prefix) {
  ln <- lines[grepl(paste0("^", prefix), lines)][1]
  vals <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1]
  gsub('"', "", vals)
}
gsm   <- parse_row("!Sample_geo_accession")
title <- parse_row("!Sample_title")
char_lines <- lines[grepl("^!Sample_characteristics_ch1", lines)]
char_list <- lapply(char_lines, function(ln) {
  vals <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1]
  vals <- gsub('"', "", vals)
  key <- sub(":.*$", "", vals[1])
  val <- sub("^[^:]*:\\s*", "", vals)
  setNames(val, key)
})
# combine by key
keys <- lapply(char_list, names)
char_df <- data.frame(row.names = seq_along(gsm), stringsAsFactors = FALSE)
for (cl in char_list) {
  k <- names(cl)[1]
  char_df[[k]] <- unname(cl)
}
sm <- data.frame(gsm = gsm, sample_id = title, stringsAsFactors = FALSE)
for (nm in colnames(char_df)) sm[[nm]] <- char_df[[nm]]

# ---- Ground truth = original study annotation CSV grouping -------------------
# The GEO series-matrix characteristics block is misaligned in this record: the
# subtype row carries Sex for benign samples, and the Tumor/Benign text disagrees
# with the processed cell-level annotation. The anno CSVs split samples into
# ccRCC / chRCC / normal; the ccRCC-file samples contain a malignant "Tumor"
# epithelial label while the normal-file samples contain only nephron normal
# compartments (PT/PC/CNT/DCT/TAL/AVR...). We therefore treat anno-file
# membership as the authoritative sample-level disease label.
anno_files <- c(ccRCC = "GSE159115_ccRCC_anno.csv", chRCC = "GSE159115_chRCC_anno.csv",
                normal = "GSE159115_normal_anno.csv")
anno_map <- list()
anno_tumor_label <- list()
for (k in names(anno_files)) {
  p <- file.path(anno_dir, anno_files[k])
  if (file.exists(p)) {
    d <- fread(p, select = c("sample", "anno"))
    anno_map[[k]] <- unique(d$sample)
    anno_tumor_label[[k]] <- setNames(grepl("Tumor", d$anno), d$sample)
  }
}
anno_sample_disease <- function(sid) {
  hit <- names(anno_map)[sapply(anno_map, function(v) sid %in% v)]
  if (length(hit) == 0) return(NA_character_)
  paste(hit, collapse = ";")
}
sm$anno_disease <- sapply(sm$sample_id, anno_sample_disease)
# anno grouping -> disease (authoritative)
sm$disease <- ifelse(sm$anno_disease == "ccRCC", "ccRCC",
              ifelse(sm$anno_disease == "chRCC", "chRCC",
              ifelse(sm$anno_disease == "normal", "normal", NA_character_)))

cat("=== GSE159115 ground truth (anno-file grouping; series matrix tissue cross-check) ===\n")
print(sm[, c("gsm", "sample_id", "tissue", "tumor subtype", "disease", "anno_disease")])

# ---- Update manifest ----------------------------------------------------------
man <- fread(file.path(ROOT, "results/tables/scrna_sample_manifest.csv"))
# backup
fwrite(man, file.path(ROOT, "results/tables/scrna_sample_manifest_backup.csv"))

gt <- setNames(sm$disease, sm$sample_id)
gt_gsm <- setNames(sm$gsm, sm$sample_id)
man[dataset == "GSE159115", disease := gt[sample_id]]
man[dataset == "GSE159115", gsm := gt_gsm[sample_id]]
man[dataset == "GSE159115", in_main := disease != "chRCC"]
# GSE207493: all ccRCC, in main
man[dataset == "GSE207493", disease := "ccRCC"]
man[dataset == "GSE207493", in_main := TRUE]

cat("\n=== Updated manifest ===\n")
print(man)

fwrite(man, file.path(ROOT, "results/tables/scrna_sample_manifest.csv"))
cat("\nManifest rewritten. Rows:", nrow(man), "| main:", sum(man$in_main), "\n")

writeLines(capture.output(sessionInfo()),
           file.path(ROOT, "results/logs", paste0("sessionInfo_", SCRIPT, ".txt")))
