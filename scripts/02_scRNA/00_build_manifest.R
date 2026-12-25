# =============================================================================
# 00_build_manifest.R
# Build the single-cell sample manifest: map GSE159115 h5 files -> SI id ->
# disease type (ccRCC / chRCC / normal) from the original study annotation, and
# list GSE207493 tumor 10x samples. Writes scrna_sample_manifest.csv.
# Seed: 20261224. Root: D:/KIRC_IJMS
# =============================================================================
set.seed(20261224)
ROOT <- "D:/KIRC_IJMS"
source(file.path(ROOT, "scripts/common/theme_ijms.R"))

log_file <- file.path(ROOT, "results/logs/00_build_manifest.log")
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
con <- file(log_file, open = "wt")
sink(con, split = TRUE)
on.exit({ sink(); close(con) })

anno_dir <- file.path(ROOT, "data/raw/scRNA/GSE159115/extracted")
h5_dir   <- file.path(anno_dir, "GSE159115_RAW")

read_anno <- function(f, disease) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  data.frame(
    sample       = unique(d$sample),
    disease      = disease,
    patient      = unique(d$patient)[1],
    orig_anno    = paste(sort(unique(d$anno)), collapse = "|"),
    stringsAsFactors = FALSE
  )
}

ann_cc  <- read_anno(file.path(anno_dir, "GSE159115_ccRCC_anno.csv"),  "ccRCC")
ann_ch  <- read_anno(file.path(anno_dir, "GSE159115_chRCC_anno.csv"),  "chRCC")
ann_no  <- read_anno(file.path(anno_dir, "GSE159115_normal_anno.csv"),  "normal")
ann_map <- rbind(ann_cc, ann_ch, ann_no)
cat("Annotation sample counts by disease:\n")
print(table(ann_map$disease))

h5_files <- list.files(h5_dir, pattern = "\\.h5$", full.names = FALSE)
cat("\nH5 files:", length(h5_files), "\n")

map_h5 <- data.frame(
  gsm_file   = h5_files,
  gsm        = sub("_.*", "", h5_files),
  si         = sub(".*_(SI_[0-9]+)_.*", "\\1", h5_files),
  stringsAsFactors = FALSE
)
map_h5 <- merge(map_h5, ann_map, by.x = "si", by.y = "sample", all.x = TRUE)

# GSE207493 tumor samples
gse207493_dir <- file.path(ROOT, "data/raw/scRNA/GSE207493/extracted/GSE207493_scRNA-seq/scRNA-seq__zip")
rcc_dirs <- list.dirs(gse207493_dir, recursive = FALSE, full.names = FALSE)
rcc_dirs <- rcc_dirs[order(rcc_dirs)]
cat("\nGSE207493 RCC samples:", length(rcc_dirs), "\n")

manifest <- rbind(
  data.frame(
    dataset   = "GSE159115",
    sample_id = map_h5$si,
    gsm       = map_h5$gsm,
    file      = map_h5$gsm_file,
    disease   = map_h5$disease,
    patient   = map_h5$patient,
    in_main   = map_h5$disease %in% c("ccRCC", "normal"),
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset   = "GSE207493",
    sample_id = rcc_dirs,
    gsm       = NA_character_,
    file      = rcc_dirs,
    disease   = "ccRCC",
    patient   = rcc_dirs,
    in_main   = TRUE,
    stringsAsFactors = FALSE
  )
)

write.csv(manifest, file.path(ROOT, "results/tables/scrna_sample_manifest.csv"),
          row.names = FALSE)
cat("\nFinal manifest:\n")
print(manifest)
cat("\nIn-main samples:", sum(manifest$in_main), "\n")

# ---- sessionInfo ----
si <- sessionInfo()
capture.output(si, file = file.path(ROOT, "results/logs/sessionInfo_00_build_manifest.txt"))
