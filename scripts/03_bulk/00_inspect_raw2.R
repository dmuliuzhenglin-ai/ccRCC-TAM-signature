root <- "D:/KIRC_IJMS"
dt <- read.table(file.path(root, "data/raw/bulk/TCGA-KIRC/TCGA-KIRC.star_counts.tsv.gz"),
                 sep="\t", header=TRUE, check.names=FALSE, quote="")
cat("star_counts full dim:", nrow(dt), ncol(dt), "\n")
v <- as.numeric(as.matrix(dt[,-1]))
cat("NA:", sum(is.na(v)), " min:", min(v,na.rm=TRUE), " max:", max(v,na.rm=TRUE), "\n")
cat("fraction integer-like:", mean(abs(v-round(v))<1e-6, na.rm=TRUE), "\n")
cat("summary col2:\n"); print(summary(as.numeric(dt[[2]])))

# GPL1708: find table start
soft <- readLines(file.path(root,"data/raw/bulk/GSE29609/GPL1708_family.soft.txt"))
cat("\nsoft total lines:", length(soft), "\n")
tab <- grep("^!platform_table_begin", soft); cat("table_begin line:", tab, "\n")
cat(soft[tab+1], "\n")
cat(soft[tab+2], "\n")
end <- grep("^!platform_table_end", soft); cat("table_end:", end, "\n")

# GSE29609 matrix table begin / first data row
g2f <- gzfile(file.path(root,"data/raw/bulk/GSE29609/GSE29609_series_matrix.txt.gz"), "rt")
ln <- readLines(g2f); close(g2f)
b <- grep("^!series_matrix_table_begin", ln); e <- grep("^!series_matrix_table_end", ln)
cat("\nGSE29609 matrix begin:", b, "end:", e, "\n")
cat(ln[b+1], "\n"); cat(ln[b+2], "\n")

# GSE167573 survival matrix header already known; check clinical series matrix
g3f <- gzfile(file.path(root,"data/raw/bulk/GSE167573/GSE167573_series_matrix.txt.gz"), "rt")
ln3 <- readLines(g3f); close(g3f)
cat("\nGSE167573 series lines:\n")
for(l in ln3) if(grepl("^!Sample_geo|^!Sample_title|^!Sample_characteristics", l)) cat(substr(l,1,200),"\n")
