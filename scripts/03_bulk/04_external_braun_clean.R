# =============================================================================
# 04_external_braun_clean.R
# Stage 4 prep: clean / annotate external validation cohorts and Braun ICB.
#   E-MTAB-1980 : RefSeq(SystematicName) -> symbol; expression only (no survival
#                 in local SDRF; sex/individual metadata retained).
#   GSE29609    : GPL1708 probe ID -> symbol; embedded clinical parsed from the
#                 series matrix with a ragged per-sample label:value parser.
#   GSE167573   : GeneSymbol matrix; TFE3-translocation RCC -> EXPLORATORY ONLY.
#   Braun CM-025: RNA expression joined to clinical by RNA_ID (311 matched).
# Outputs: bulk_emtab1980.rds, bulk_gse29609.rds, bulk_gse167573.rds,
#          bulk_braun.rds (+ corresponding metadata tables).
# =============================================================================
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("04_external_braun_clean")
suppressPackageStartupMessages({
  library(org.Hs.eg.db); library(AnnotationDbi); library(data.table)
})

dedup_symbol <- function(expr_mat, sym) {
  ok <- !is.na(sym)
  expr_mat <- expr_mat[ok, , drop = FALSE]; sym <- sym[ok]
  m <- rowMeans(expr_mat)
  o <- order(sym, -m)
  expr_mat <- expr_mat[o, , drop=FALSE]; sym <- sym[o]
  keep <- !duplicated(sym)
  expr_mat <- expr_mat[keep, , drop=FALSE]; rownames(expr_mat) <- sym[keep]
  expr_mat
}

# Ragged GEO characteristics parser: each cell holds "label: value"; labels can
# shift between lines for missing entries, so assemble per-sample by cell label.
parse_geo_char <- function(lines, n_samples) {
  cells <- lapply(lines, function(line) {
    gsub('"', "", strsplit(sub("^!Sample_characteristics_ch1\t", "", line), "\t")[[1]])
  })
  meta <- data.frame(row.names = seq_len(n_samples), stringsAsFactors = FALSE)
  for (j in seq_len(n_samples)) {
    for (i in seq_along(cells)) {
      cell <- cells[[i]][j]
      if (is.na(cell) || trimws(cell) == "" || !grepl(":", cell)) next
      lb <- trimws(sub(":.*$", "", cell))
      vv <- trimws(sub("^[^:]*:", "", cell))
      meta[j, lb] <- vv
    }
  }
  meta
}

# -----------------------------------------------------------------------------
# 1. E-MTAB-1980
# -----------------------------------------------------------------------------
cat("[1] E-MTAB-1980 ...\n")
em_dir <- file.path(RAW, "bulk/E-MTAB-1980")
em <- fread(file.path(em_dir, "ccRCC_exp_log_quantile_normalized.txt"), data.table = FALSE)
em_ref <- em$REF; em_sys <- em$SystematicName
em_mat <- as.matrix(em[, -(1:3)]); rownames(em_mat) <- em_ref
em_sym <- mapIds(org.Hs.eg.db, keys = em_sys, keytype = "REFSEQ",
                 column = "SYMBOL", multiVals = "first")
em_mat <- dedup_symbol(em_mat, em_sym)
cat("  expr:", nrow(em_mat), "genes x", ncol(em_mat), "samples\n")

em_sdrf <- fread(file.path(em_dir, "E-MTAB-1980.sdrf.txt"), data.table = FALSE)
sex_col <- grep("sex", colnames(em_sdrf), value = TRUE)[1]
ind_col <- grep("individual", colnames(em_sdrf), value = TRUE)[1]
em_meta <- data.frame(sample = colnames(em_mat), stringsAsFactors = FALSE)
em_meta$sex <- em_sdrf[[sex_col]][match(gsub("ccRCC-", "", em_meta$sample),
                                        gsub("ccRCC-", "", em_sdrf[[ind_col]]))]
em_meta$cohort <- "E-MTAB-1980"; em_meta$note <- "no local survival metadata"
rownames(em_meta) <- em_meta$sample
save_rds(list(expr = em_mat, meta = em_meta, seed = SEED), "bulk_emtab1980")
write_csv(em_meta, "bulk_emtab1980_meta")

# -----------------------------------------------------------------------------
# 2. GSE29609 (GPL1708 Agilent)
# -----------------------------------------------------------------------------
cat("[2] GSE29609 ...\n")
g2_dir <- file.path(RAW, "bulk/GSE29609")
soft <- readLines(file.path(g2_dir, "GPL1708_family.soft.txt"))
tb <- grep("^!platform_table_begin", soft); te <- grep("^!platform_table_end", soft)
soft_tab <- strsplit(soft[(tb+1):(te-1)], "\t")
soft_hdr <- soft_tab[[1]]
getcol <- function(name) match(name, soft_hdr)
id_c <- getcol("ID"); sym_c <- getcol("GENE_SYMBOL")
soft_df <- data.frame(
  id = sapply(soft_tab[-1], function(x) x[id_c]),
  symbol = sapply(soft_tab[-1], function(x) if (length(x)>=sym_c) x[sym_c] else NA),
  stringsAsFactors = FALSE)
soft_df$symbol[soft_df$symbol == ""] <- NA
probe2sym <- setNames(soft_df$symbol, soft_df$id)

ln <- readLines(gzfile(file.path(g2_dir, "GSE29609_series_matrix.txt.gz"), "rt"),
                encoding = "UTF-8")
b <- grep("^!series_matrix_table_begin", ln); e <- grep("^!series_matrix_table_end", ln)
geo <- sub('"', "", grep("^!Sample_geo_accession", ln, value = TRUE))
gsm <- gsub('"', "", strsplit(sub("^!Sample_geo_accession\t", "", geo), "\t")[[1]])

char_lines <- grep("^!Sample_characteristics_ch1", ln, value = TRUE)
g2_meta <- parse_geo_char(char_lines, length(gsm))
rownames(g2_meta) <- gsm; g2_meta$sample <- gsm

g2 <- fread(paste("gzip -dc", shQuote(file.path(g2_dir, "GSE29609_series_matrix.txt.gz"))),
            skip = b, data.table = FALSE)
g2_id <- g2[[1]]; g2_mat <- as.matrix(g2[, -1]); rownames(g2_mat) <- g2_id
colnames(g2_mat) <- gsm
g2_sym <- probe2sym[as.character(g2_id)]
g2_mat <- dedup_symbol(g2_mat, g2_sym)
cat("  expr:", nrow(g2_mat), "genes x", ncol(g2_mat), "samples\n")

num <- function(x) suppressWarnings(as.numeric(x))
death_col <- grep("^death \\(1", colnames(g2_meta), value=TRUE)[1]
dthc_col  <- grep("^death from cancer", colnames(g2_meta), value=TRUE)[1]
prog_col  <- grep("^progression", colnames(g2_meta), value=TRUE)[1]
g2_meta$death <- if (!is.na(death_col)) num(g2_meta[[death_col]]) else NA
g2_meta$death_cancer <- if (!is.na(dthc_col)) num(g2_meta[[dthc_col]]) else NA
g2_meta$os_time <- num(g2_meta[["survival time"]])
g2_meta$progression <- if (!is.na(prog_col)) num(g2_meta[[prog_col]]) else NA
g2_meta$cohort <- "GSE29609"
save_rds(list(expr = g2_mat, meta = g2_meta, probe2sym = soft_df, seed = SEED),
         "bulk_gse29609")
write_csv(g2_meta, "bulk_gse29609_meta")
cat("  death events:", sum(g2_meta$death==1,na.rm=TRUE),
    " with OS time:", sum(!is.na(g2_meta$os_time)), "\n")

# -----------------------------------------------------------------------------
# 3. GSE167573 (EXPLORATORY: TFE3-translocation RCC, NOT ccRCC)
# -----------------------------------------------------------------------------
cat("[3] GSE167573 ...\n")
g3_dir <- file.path(RAW, "bulk/GSE167573")
g3 <- fread(paste("gzip -dc", shQuote(file.path(g3_dir,
          "GSE167573_Processed_normalized_count_matrix.txt.gz"))), data.table = FALSE)
g3_sym <- g3[[1]]; g3_mat <- as.matrix(g3[, -1]); rownames(g3_mat) <- g3_sym
g3_mat <- g3_mat[!duplicated(rownames(g3_mat)), ]
cat("  expr:", nrow(g3_mat), "genes x", ncol(g3_mat), "samples\n")

ln3 <- readLines(gzfile(file.path(g3_dir, "GSE167573_series_matrix.txt.gz"), "rt"),
                 encoding = "UTF-8")
title3 <- gsub('"', "", strsplit(sub("^!Sample_title\t", "",
        grep("^!Sample_title", ln3, value=TRUE)), "\t")[[1]])
geo3 <- gsub('"', "", strsplit(sub("^!Sample_geo_accession\t", "",
        grep("^!Sample_geo_accession", ln3, value=TRUE)), "\t")[[1]])
char3 <- grep("^!Sample_characteristics_ch1", ln3, value=TRUE)
g3_raw <- parse_geo_char(char3, length(title3))
rownames(g3_raw) <- title3

g3_meta <- data.frame(sample = title3, geo = geo3, row.names = title3,
                       stringsAsFactors = FALSE)
find_val <- function(pattern) {
  cc <- grep(pattern, colnames(g3_raw), value = TRUE)[1]
  if (is.na(cc)) return(rep(NA, nrow(g3_raw)))
  g3_raw[[cc]]
}
g3_meta$tissue      <- find_val("^tissue")
g3_meta$age_group   <- find_val("age")
g3_meta$sex        <- ifelse(find_val("genotype") == "1", "male",
                      ifelse(find_val("genotype") == "2", "female", NA))
g3_meta$t_stage    <- find_val("t stage")
g3_meta$n_stage    <- find_val("n stage")
g3_meta$m_stage    <- find_val("m stage")
g3_meta$os_time    <- suppressWarnings(as.numeric(find_val("os time")))
g3_meta$os_status  <- suppressWarnings(as.numeric(find_val("OS status")))
g3_meta$cohort <- "GSE167573"
g3_meta$caveat <- "TFE3-translocation RCC; exploratory/secondary only, NOT ccRCC"
save_rds(list(expr = g3_mat, meta = g3_meta, seed = SEED), "bulk_gse167573")
write_csv(g3_meta, "bulk_gse167573_meta")

# -----------------------------------------------------------------------------
# 4. Braun CM-025 immunotherapy
# -----------------------------------------------------------------------------
cat("[4] Braun CM-025 ...\n")
br_dir <- file.path(RAW, "immunotherapy/Braun_2020_NatMed_CM025")
br_clin <- fread(file.path(br_dir, "Braun_S1_clinical.tsv"), data.table = FALSE,
                 encoding = "UTF-8")
br_rna <- fread(file.path(br_dir, "Braun_S4A_RNA_expression.tsv"), data.table = FALSE)
br_gene <- br_rna[[1]]; br_mat <- as.matrix(br_rna[, -1]); rownames(br_mat) <- br_gene
br_mat <- br_mat[!duplicated(rownames(br_mat)), ]

rid <- br_clin$RNA_ID[!is.na(br_clin$RNA_ID) & br_clin$RNA_ID != ""]
matched <- intersect(rid, colnames(br_mat))
cat("  clinical:", nrow(br_clin), " RNA_ID matched:", length(matched), "\n")
br_mat <- br_mat[, matched, drop = FALSE]
br_meta <- br_clin[match(matched, br_clin$RNA_ID), ]
rownames(br_meta) <- matched
br_meta$resp_ORR <- ifelse(br_meta$ORR %in% c("PR", "CR"), 1,
                    ifelse(br_meta$ORR %in% c("PD", "SD"), 0, NA))
br_meta$resp_Benefit <- ifelse(br_meta$Benefit %in% c("CB", "ICB"), 1,
                        ifelse(br_meta$Benefit == "NCB", 0, NA))
br_meta$PFS <- suppressWarnings(as.numeric(br_meta$PFS))
br_meta$OS  <- suppressWarnings(as.numeric(br_meta$OS))
br_meta$PFS_CNSR <- suppressWarnings(as.numeric(br_meta$PFS_CNSR))
br_meta$OS_CNSR  <- suppressWarnings(as.numeric(br_meta$OS_CNSR))
save_rds(list(expr = br_mat, meta = br_meta, seed = SEED), "bulk_braun")
write_csv(br_meta, "bulk_braun_meta")

cat("\n  Braun arm split:\n"); print(table(br_meta$Arm, useNA="ifany"))
cat("  ORR responders:", sum(br_meta$resp_ORR==1,na.rm=TRUE),
    " non-resp:", sum(br_meta$resp_ORR==0,na.rm=TRUE), "\n")
cat("  Benefit responders:", sum(br_meta$resp_Benefit==1,na.rm=TRUE),
    " non-resp:", sum(br_meta$resp_Benefit==0,na.rm=TRUE), "\n")
cat("\nDONE 04.\n")
end_log(con, "04_external_braun_clean")
