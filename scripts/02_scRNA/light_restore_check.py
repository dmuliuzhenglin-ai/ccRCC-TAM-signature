import os, gzip, csv, h5py

base = r"D:/KIRC_IJMS"

# 1. GSE159115: open first two 10x h5 (header only)
h5s = sorted(os.listdir(base + "/data/raw/scRNA/GSE159115/extracted/GSE159115_RAW"))
h5s = [f for f in h5s if f.endswith(".h5")]
print("GSE159115 h5 count:", len(h5s))
for f in h5s[:2]:
    with h5py.File(base + "/data/raw/scRNA/GSE159115/extracted/GSE159115_RAW/" + f, "r") as fh:
        keys = list(fh.keys())
    print("  ", f, "top groups:", keys)

# 2. GSE207493: count 10x triplets, read one features header
zdir = base + "/data/raw/scRNA/GSE207493/extracted/GSE207493_scRNA-seq/scRNA-seq__zip"
samples = sorted(os.listdir(zdir))
print("GSE207493 samples:", len(samples), "first:", samples[0])
with gzip.open(zdir + "/" + samples[0] + "/features.tsv.gz", "rt") as fh:
    print("  features head:", fh.readline().strip())

# 3. Reference CSV
with open(base + "/data/reference/reference_genes.csv", newline="", encoding="utf-8-sig") as fh:
    rows = list(csv.DictReader(fh))
print("reference rows:", len(rows), "unique genes:", len(set(r["gene"] for r in rows)))

# 4. Braun S4A header only
with open(base + "/data/raw/immunotherapy/Braun_2020_NatMed_CM025/Braun_S4A_RNA_expression.tsv",
          encoding="utf-8-sig") as fh:
    head = fh.readline().rstrip("\n").split("\t")
print("Braun S4A header cols:", len(head), "first:", head[:3])
print("LIGHT CHECK OK")
