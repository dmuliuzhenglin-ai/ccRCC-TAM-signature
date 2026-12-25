# =============================================================================
# 02_wgcna.R
# Stage 3: WGCNA on TCGA tumor samples. Signed network, blockwiseModules with
# bounded block size (memory-conscious). Module-trait associations with
# survival / stage / grade / cuproptosis score.
# Outputs: bulk_wgcna_modules.csv, bulk_wgcna_module_trait.csv, bulk_wgcna.rds
# =============================================================================
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("02_wgcna")

suppressPackageStartupMessages({ library(WGCNA); library(data.table) })
allowWGCNAThreads(nThreads = 4)

p <- readRDS(file.path(RDIR, "bulk_tcga_preprocess.rds"))
meta <- p$meta
expr <- p$log2expr

# ---- tumor samples -----------------------------------------------------------
tum <- rownames(meta)[meta$type == "tumor"]
cat("[1] tumor samples:", length(tum), "\n")
expr_t <- expr[, tum]

# ---- gene filter: require expression, keep top N by MAD ----------------------
TOP_N <- 6000
mean_expr <- rowMeans(expr_t)
mad_expr <- apply(expr_t, 1, mad)
cand <- rownames(expr_t)[mean_expr > 0.5]
mad_cand <- sort(mad_expr[cand], decreasing = TRUE)
keep_g <- names(mad_cand)[1:min(TOP_N, length(mad_cand))]
datExpr <- t(expr_t[keep_g, ])   # samples x genes
cat("[2] WGCNA genes:", ncol(datExpr), " samples:", nrow(datExpr), "\n")

gsg <- goodSamplesGenes(datExpr, verbose = 0)
cat("  good genes:", sum(gsg$goodGenes), " good samples:", sum(gsg$goodSamples), "\n")
datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

# ---- soft threshold ----------------------------------------------------------
sft <- pickSoftThreshold(datExpr, powerVector = WGCNA_POWER_TRY,
                         networkType = "signed", verbose = 0)
cat("[3] soft threshold fit:\n"); print(sft$fitIndices[, c("Power", "SFT.R.sq", "mean.k.")])
power <- sft$powerEstimate
if (is.na(power)) power <- 8
cat("  chosen power:", power, "\n")

# ---- blockwise modules (bounded block size) ---------------------------------
net <- blockwiseModules(datExpr, power = power,
                        networkType = "signed", TOMType = "signed",
                        minModuleSize = WGCNA_MIN_MODULE,
                        mergeCutHeight = WGCNA_MERGE_CUT,
                        numericLabels = FALSE,
                        maxBlockSize = 8000,
                        corType = "pearson",
                        saveTOMs = FALSE, verbose = 1,
                        randomSeed = SEED, nThreads = 4)

moduleColors <- net$colors
MEs <- net$MEs
cat("[4] modules:\n"); print(table(moduleColors))

# ---- traits ------------------------------------------------------------------
m <- meta[rownames(datExpr), ]
stage_num <- ifelse(grepl("Stage I$", m$pathologic_stage), 1,
             ifelse(grepl("Stage II$", m$pathologic_stage), 2,
             ifelse(grepl("Stage III$", m$pathologic_stage), 3,
             ifelse(grepl("Stage IV$", m$pathologic_stage), 4, NA))))
grade_num <- ifelse(m$neoplasm_histologic_grade == "G1", 1,
             ifelse(m$neoplasm_histologic_grade == "G2", 2,
             ifelse(m$neoplasm_histologic_grade == "G3", 3,
             ifelse(m$neoplasm_histologic_grade == "G4", 4, NA))))
# cuproptosis score: mean z-score of anchor genes (tumor-scaled)
cup_mat <- t(datExpr[, intersect(CUPROPTOSIS_GENES, colnames(datExpr)), drop = FALSE])
cup_z <- t(scale(t(cup_mat)))
cupro_score <- colMeans(cup_z, na.rm = TRUE)

traits <- data.frame(
  OS_time = m$OS.time, OS_event = m$OS,
  DSS_time = m$DSS.time, DSS_event = m$DSS,
  PFI_time = m$PFI.time, PFI_event = m$PFI,
  stage = stage_num, grade = grade_num,
  age = m$age_at_initial_pathologic_diagnosis,
  male = as.integer(m$gender == "MALE"),
  cuproptosis_score = cupro_score,
  row.names = rownames(datExpr))

# ---- module-trait correlations -----------------------------------------------
ME_order <- colnames(MEs)
mod_trait_cor <- cor(MEs, traits, use = "pairwise.complete.obs")
mod_trait_p <- corPvalueStudent(mod_trait_cor, nrow(datExpr))

mt <- data.frame(module = rep(ME_order, ncol(traits)),
                 trait = rep(colnames(traits), each = length(ME_order)),
                 cor = as.vector(mod_trait_cor),
                 p_value = as.vector(mod_trait_p))
mt$fdr <- p.adjust(mt$p_value, method = "BH")
mt <- mt[order(mt$module, mt$p_value), ]
write_csv(mt, "bulk_wgcna_module_trait")

# ---- module gene table -------------------------------------------------------
mod_genes <- data.frame(gene = colnames(datExpr), module = moduleColors,
                        stringsAsFactors = FALSE)
mod_genes <- mod_genes[order(mod_genes$module, mod_genes$gene), ]
write_csv(mod_genes, "bulk_wgcna_modules")

# hub genes per module (kME to own module)
kME <- signedKME(datExpr, MEs, outputColumnName = "kME")
hub <- data.frame(gene = colnames(datExpr), kME, stringsAsFactors = FALSE)
write_csv(hub, "bulk_wgcna_kme")

save_rds(list(net = net, moduleColors = moduleColors, MEs = MEs,
              traits = traits, power = power, datExpr_dim = dim(datExpr),
              module_trait = mt, seed = SEED), "bulk_wgcna")

cat("\nCuproptosis score ~ module eigengene cor (top):\n")
print(head(mod_trait_cor[, "cuproptosis_score"][order(-abs(mod_trait_cor[, "cuproptosis_score"]))]))
cat("\nDONE 02.\n")
end_log(con, "02_wgcna")
