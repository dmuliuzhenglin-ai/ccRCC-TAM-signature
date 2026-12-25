import gzip, csv, os

def shape_gz(path, delim="\t"):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split(delim)
        nrows = 0
        for _ in f:
            nrows += 1
    return nrows, len(header), header[:4]

base = r"D:/KIRC_IJMS/data/raw"
targets = [
    ("TCGA star_counts", base + "/bulk/TCGA-KIRC/TCGA-KIRC.star_counts.tsv.gz"),
    ("TCGA HiSeqV2",     base + "/bulk/TCGA-KIRC/HiSeqV2.gz"),
    ("TCGA star_fpkm-uq",base + "/bulk/TCGA-KIRC/TCGA-KIRC.star_fpkm-uq.tsv.gz"),
    ("E-MTAB-1980",      base + "/bulk/E-MTAB-1980/ccRCC_exp_log_quantile_normalized.txt"),
    ("GSE167573 matrix", base + "/bulk/GSE167573/GSE167573_Processed_normalized_count_matrix.txt.gz"),
    ("Braun S4A expr",   base + "/immunotherapy/Braun_2020_NatMed_CM025/Braun_S4A_RNA_expression.tsv"),
]
for name, p in targets:
    if not os.path.exists(p):
        print(name, "MISSING", p); continue
    nrows, ncols, hdr = shape_gz(p)
    print(f"{name:18s} rows={nrows:6d} cols={ncols:5d} header={hdr} sizeMB={os.path.getsize(p)/1e6:.1f}")
