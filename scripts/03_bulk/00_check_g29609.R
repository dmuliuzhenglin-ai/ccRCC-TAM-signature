root <- "D:/KIRC_IJMS"
ln <- readLines(gzfile(file.path(root,"data/raw/bulk/GSE29609/GSE29609_series_matrix.txt.gz"),"rt"))
char <- grep("^!Sample_characteristics_ch1", ln, value=TRUE)
cat("n char lines:", length(char), "\n")
for (i in seq_along(char)) {
  vals <- gsub('"', "", strsplit(sub("^!Sample_characteristics_ch1\t","",char[i]),"\t")[[1]])
  label <- sub(":.*$","",vals[1])
  cat(sprintf("[%02d] n=%d label='%s' v1='%s' v2='%s' v3='%s'\n", i, length(vals), label, vals[1], vals[2], vals[3]))
}
