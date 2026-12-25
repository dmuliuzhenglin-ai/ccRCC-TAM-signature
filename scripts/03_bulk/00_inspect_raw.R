# Inspection only: raw headers, dimensions, ID formats. No deliverable writes.
root <- "D:/KIRC_IJMS"
dt <- read.table(file.path(root, "data/raw/bulk/TCGA-KIRC/TCGA-KIRC.star_counts.tsv.gz"),
                 sep="\t", header=TRUE, nrows=5, check.names=FALSE, quote="")
cat("star_counts dim(head):", nrow(dt), ncol(dt), "\n")
cat("col1 head:", head(colnames(dt)[1:4]), "\n")
cat("ensembl examples:", head(dt[[1]]), "\n")
cat("first count row:", as.character(dt[1,2:6]), "\n")

# GSE167573
g3 <- read.table(gzfile(file.path(root,"data/raw/bulk/GSE167573/GSE167573_Processed_normalized_count_matrix.txt.gz")),
                 sep="\t", header=TRUE, nrows=5, check.names=FALSE, quote="")
cat("\nGSE167573 dim(head):", nrow(g3), ncol(g3), "\n")
cat("col1 head:", head(colnames(g3)[1:4]), "\n")
cat("symbol examples:", head(g3[[1]]), "\n")

# GSE29609 series matrix: list comment lines and header
g2f <- gzfile(file.path(root,"data/raw/bulk/GSE29609/GSE29609_series_matrix.txt.gz"), "rt")
ln <- readLines(g2f, n=60); close(g2f)
cat("\nGSE29609 first 60 lines (grep !sample / ID_REF):\n")
for (l in ln) if (grepl("^!Sample_title|^!Sample_geo_accession|^!Sample_characteristics|^!series_matrix_table_begin|ID_REF", l)) cat(substr(l,1,220), "\n")

# GPL1708 soft header columns
soft <- readLines(file.path(root,"data/raw/bulk/GSE29609/GPL1708_family.soft.txt"), n=40)
cat("\nGPL1708 soft head:\n"); cat(soft, sep="\n")
