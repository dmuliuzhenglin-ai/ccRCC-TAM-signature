source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
suppressPackageStartupMessages({library(org.Hs.eg.db); library(AnnotationDbi); library(data.table)})

# E-MTAB RefSeq
em <- fread(file.path(RAW,"bulk/E-MTAB-1980/ccRCC_exp_log_quantile_normalized.txt"),
            data.table=FALSE, select=c(1,3))
colnames(em) <- c("REF","RefSeq")
rs <- em$RefSeq
cat("E-MTAB probes:", length(rs), " unique RefSeq:", length(unique(rs)), "\n")
cat("RefSeq prefixes:\n"); print(table(sub("^([A-Z]+)_.*","\\1", rs)))
mp <- mapIds(org.Hs.eg.db, keys=rs, keytype="REFSEQ", column="SYMBOL", multiVals="first")
cat("mapped to symbol:", sum(!is.na(mp)), "/", length(rs), "\n")

# Braun overlap: clinical RNA_ID vs RNA header
br <- fread(file.path(RAW,"immunotherapy/Braun_2020_NatMed_CM025/Braun_S1_clinical.tsv"),
            data.table=FALSE, encoding="UTF-8")
cat("\nBraun clinical rows:", nrow(br), "\n")
rid <- br$RNA_ID[!is.na(br$RNA_ID) & br$RNA_ID!=""]
cat("non-empty RNA_ID:", length(rid), "\n")
# RNA header only
hdr <- names(fread(file.path(RAW,"immunotherapy/Braun_2020_NatMed_CM025/Braun_S4A_RNA_expression.tsv"),
                   nrows=0, data.table=FALSE))
cat("RNA columns:", length(hdr)-1, "\n")
cat("RNA_ID in RNA header:", sum(rid %in% hdr), "\n")
# prefixes of RNA columns
pref <- sub("_.*","", hdr[-1])
cat("RNA col prefixes:\n"); print(head(sort(table(pref),decreasing=TRUE),20))
cat("\nRNA_ID examples:\n"); print(head(rid,10))
