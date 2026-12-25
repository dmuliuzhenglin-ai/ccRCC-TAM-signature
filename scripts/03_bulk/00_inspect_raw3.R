root <- "D:/KIRC_IJMS"
f1 <- file.path(root,"data/raw/bulk/TCGA-KIRC/TCGA-KIRC.star_fpkm-uq.tsv.gz")
dt <- read.table(f1, sep="\t", header=TRUE, check.names=FALSE, quote="", nrows=2000)
v <- as.numeric(as.matrix(dt[,-1]))
cat("fpkm-uq head2000: dim", nrow(dt), ncol(dt), " min", min(v,na.rm=T), "max", max(v,na.rm=T),
    " frac int", mean(abs(v-round(v))<1e-6,na.rm=T), "\n")

h <- gzfile(file.path(root,"data/raw/bulk/TCGA-KIRC/HiSeqV2.gz"),"rt")
hl <- readLines(h, n=3); close(h)
cat("\nHiSeqV2 header:", substr(hl[1],1,120), "\n")
hd <- read.table(gzfile(file.path(root,"data/raw/bulk/TCGA-KIRC/HiSeqV2.gz")), sep="\t", header=TRUE, nrows=2000, check.names=FALSE, quote="")
hv <- as.numeric(as.matrix(hd[,-1]))
cat("HiSeqV2 head2000: dim", nrow(hd), ncol(hd), " min", min(hv,na.rm=T), "max", max(hv,na.rm=T),"\n")

# full counts column-sums to detect raw-count scale
c <- read.table(file.path(root,"data/raw/bulk/TCGA-KIRC/TCGA-KIRC.star_counts.tsv.gz"),
                sep="\t", header=TRUE, check.names=FALSE, quote="")
cs <- colSums(c[,-1]); cat("\ncounts colSums: min",min(cs),"median",median(cs),"max",max(cs),"\n")
f <- read.table(f1, sep="\t", header=TRUE, check.names=FALSE, quote="")
fs <- colSums(f[,-1]); cat("fpkm-uq colSums: min",min(fs),"median",median(fs),"max",max(fs),"\n")
cat("counts row example non-zero:\n"); print(head(c[c[[1]]=="ENSG00000000003.15",-1]))
