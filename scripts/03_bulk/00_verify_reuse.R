# =============================================================================
# 00_verify_reuse.R
# Reuse audit of prior bulk objects (openability + dimension sanity) and the
# step-by-step intersection counts for the NEW scRNA candidate pool.
# READ-ONLY against scrna pool and scrna objects. Anchor: cuproptosis.
# Outputs: rds audit log, table bulk_reuse_audit.csv, bulk_intersection_counts.csv
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("00_verify_reuse")

suppressPackageStartupMessages(library(data.table))

audit <- data.frame(object = character(), status = character(), detail = character(),
                    stringsAsFactors = FALSE)
add_audit <- function(obj, status, detail)
  audit <<- rbind(audit, data.frame(object = obj, status = status, detail = detail,
                                    stringsAsFactors = FALSE))

dims_str <- function(x) {
  if (is.null(dim(x))) return(paste("length", length(x)))
  paste(dim(x), collapse = "x")
}

# -----------------------------------------------------------------------------
# 1. bulk_tcga_preprocess
# -----------------------------------------------------------------------------
f <- file.path(RDIR, "bulk_tcga_preprocess.rds")
pre <- tryCatch(readRDS(f), error = function(e) e)
if (inherits(pre, "error")) {
  add_audit("bulk_tcga_preprocess", "CORRUPT", conditionMessage(pre))
} else {
  stopifnot(all(c("counts", "fpkm", "log2expr", "meta") %in% names(pre)))
  ty <- table(pre$meta$type)
  n_os <- sum(!is.na(pre$meta$OS.time))
  add_audit("bulk_tcga_preprocess", "OK",
            sprintf("counts %s; fpkm %s; log2expr %s; meta rows %d; tumor %d; normal %d; OS-available %d",
                    dims_str(pre$counts), dims_str(pre$fpkm), dims_str(pre$log2expr),
                    nrow(pre$meta), ty[["tumor"]], ty[["normal"]], n_os))
  # expected design: 534 tumor / 72 normal
  exp_t <- 534; exp_n <- 72
  ok_dim <- ty[["tumor"]] == exp_t && ty[["normal"]] == exp_n
  if (!ok_dim) add_audit("bulk_tcga_preprocess", "DIM-MISMATCH",
                         sprintf("expected tumor %d normal %d", exp_t, exp_n))
}

# -----------------------------------------------------------------------------
# 2. bulk_tcga_immune
# -----------------------------------------------------------------------------
f <- file.path(RDIR, "bulk_tcga_immune.rds")
im <- tryCatch(readRDS(f), error = function(e) e)
if (inherits(im, "error")) {
  add_audit("bulk_tcga_immune", "CORRUPT", conditionMessage(im))
} else {
  add_audit("bulk_tcga_immune", "OK",
            sprintf("immune_scores %s; cox_os rows %d; cox_dss %d; cox_pfi %d; sets %d",
                    dims_str(im$immune_scores), nrow(im$cox_os), nrow(im$cox_dss),
                    nrow(im$cox_pfi), length(im$sets)))
}

# -----------------------------------------------------------------------------
# 3. bulk_wgcna
# -----------------------------------------------------------------------------
f <- file.path(RDIR, "bulk_wgcna.rds")
wg <- tryCatch(readRDS(f), error = function(e) e)
if (inherits(wg, "error")) {
  add_audit("bulk_wgcna", "CORRUPT", conditionMessage(wg))
} else {
  add_audit("bulk_wgcna", "OK",
            sprintf("datExpr dims %s; modules %d; MEs %s; power %s; module_trait rows %d",
                    paste(wg$datExpr_dim, collapse = "x"),
                    length(unique(wg$moduleColors)), dims_str(wg$MEs),
                    wg$power, nrow(wg$module_trait)))
}

# -----------------------------------------------------------------------------
# 4. bulk_external_validation (emtab1980 / gse29609 / gse167573)
# -----------------------------------------------------------------------------
f <- file.path(RDIR, "bulk_external_validation.rds")
ex <- tryCatch(readRDS(f), error = function(e) e)
if (inherits(ex, "error")) {
  add_audit("bulk_external_validation", "CORRUPT", conditionMessage(ex))
} else {
  nm <- paste(names(ex), collapse = ",")
  detail <- sapply(names(ex), function(n) {
    o <- ex[[n]]
    if (is.data.frame(o)) paste0(n, "(", nrow(o), "x", ncol(o), ")")
    else paste0(n, "(", class(o)[1], ")")
  })
  add_audit("bulk_external_validation", "OK", paste(detail, collapse = " | "))
}

# -----------------------------------------------------------------------------
# 5. bulk_braun
# -----------------------------------------------------------------------------
f <- file.path(RDIR, "bulk_braun.rds")
br <- tryCatch(readRDS(f), error = function(e) e)
if (inherits(br, "error")) {
  add_audit("bulk_braun", "CORRUPT", conditionMessage(br))
} else {
  el <- sapply(names(br), function(n) paste0(n, "(", dims_str(br[[n]]), ")"))
  add_audit("bulk_braun", "OK", paste(el, collapse = " | "))
}

# -----------------------------------------------------------------------------
# 6. bulk_immune_drug_braun
# -----------------------------------------------------------------------------
f <- file.path(RDIR, "bulk_immune_drug_braun.rds")
idb <- tryCatch(readRDS(f), error = function(e) e)
if (inherits(idb, "error")) {
  add_audit("bulk_immune_drug_braun", "CORRUPT", conditionMessage(idb))
} else {
  el <- sapply(names(idb), function(n) paste0(n, "(", dims_str(idb[[n]]), ")"))
  add_audit("bulk_immune_drug_braun", "OK", paste(el, collapse = " | "))
}

write_csv(audit, "bulk_reuse_audit")
cat("\n===== REUSE AUDIT =====\n"); print(audit)

# -----------------------------------------------------------------------------
# 7. Candidate pool + evidence-layer intersection counts
# -----------------------------------------------------------------------------
pool <- fread(file.path(TDIR, "scrna_candidate_gene_pool.csv"), data.table = FALSE)
gcol <- intersect(c("gene", "Gene", "symbol"), colnames(pool))[1]
pool_genes <- unique(trimws(pool[[gcol]]))
cat("\n[pool] rows:", nrow(pool), " unique genes:", length(pool_genes), "\n")

# 12 anchor genes all present?
anchor_missing <- setdiff(CUPROPTOSIS_GENES, pool_genes)
cat("[anchor] cuproptosis anchors:", length(CUPROPTOSIS_GENES),
    " in pool:", length(setdiff(CUPROPTOSIS_GENES, pool_genes)) == 0,
    " missing:", paste(anchor_missing, collapse = ","), "\n")

# DEG (tumor vs normal, edgeR significant)
deg <- read.csv(file.path(TDIR, "bulk_tcga_deg.csv"), stringsAsFactors = FALSE)
deg_sig <- unique(deg$gene[deg$sig_edgeR])
deg_up  <- unique(deg$gene[deg$sig_edgeR & deg$log2FC_edgeR > 0])
deg_dn  <- unique(deg$gene[deg$sig_edgeR & deg$log2FC_edgeR < 0])
cat("[DEG] significant:", length(deg_sig), " up:", length(deg_up),
    " down:", length(deg_dn), "\n")

# WGCNA significant modules: FDR<0.1 for any survival trait OR cuproptosis score
mt <- read.csv(file.path(TDIR, "bulk_wgcna_module_trait.csv"), stringsAsFactors = FALSE)
sig_traits <- c("OS_event", "DSS_event", "PFI_event", "cuproptosis_score")
sig_mods <- unique(mt$module[mt$fdr < 0.1 & mt$trait %in% sig_traits])
sig_mods <- setdiff(sub("^ME", "", sig_mods), "grey")
mods <- read.csv(file.path(TDIR, "bulk_wgcna_modules.csv"), stringsAsFactors = FALSE)
wgcna_sig_genes <- unique(mods$gene[mods$module %in% sig_mods])
cat("[WGCNA] sig modules:", paste(sig_mods, collapse = ","),
    " sig module genes:", length(wgcna_sig_genes), "\n")

# Cox universe (OS univariate table)
cox_os <- read.csv(file.path(TDIR, "bulk_tcga_univariate_cox_os.csv"), stringsAsFactors = FALSE)
cox_univ <- unique(cox_os$gene[!is.na(cox_os$p_OS)])

expr_genes <- rownames(pre$log2expr)
in_expr <- function(x) intersect(x, expr_genes)

layers <- list(
  pool_all               = pool_genes,
  pool_in_TCGA_expr      = in_expr(pool_genes),
  pool_intersect_DEG_sig = intersect(pool_genes, deg_sig),
  pool_intersect_DEG_up  = intersect(pool_genes, deg_up),
  pool_intersect_DEG_down= intersect(pool_genes, deg_dn),
  pool_intersect_WGCNA_sig = intersect(pool_genes, wgcna_sig_genes),
  pool_intersect_cuproptosis = intersect(pool_genes, CUPROPTOSIS_GENES),
  evidence_DEG_WGCNA_cuproptosis = intersect(pool_genes,
    unique(c(deg_sig, wgcna_sig_genes, CUPROPTOSIS_GENES)))
)
evidence <- unique(c(deg_sig, wgcna_sig_genes, CUPROPTOSIS_GENES))
cand_evidence <- intersect(pool_genes, evidence)
cand_final <- intersect(cand_evidence, cox_univ)
layers$after_Cox_universe <- cand_final

ic <- data.frame(step = names(layers), n_genes = sapply(layers, length),
                 stringsAsFactors = FALSE)
ic$basis <- c(
  "scRNA candidate pool (read-only)",
  "pool genes measurable in TCGA log2expr",
  "pool ∩ TCGA tumor-vs-normal DEG (|log2FC|>=0.5, FDR<0.05, edgeR)",
  "pool ∩ DEG up-regulated",
  "pool ∩ DEG down-regulated",
  "pool ∩ WGCNA modules significant (FDR<0.1) for OS/DSS/PFI/cuproptosis",
  "pool ∩ 12 cuproptosis anchor genes",
  "pool ∩ (DEG ∪ WGCNA-sig ∪ cuproptosis anchors)",
  "previous step ∩ TCGA OS Cox universe (non-NA p)"
)
write_csv(ic, "bulk_intersection_counts")
cat("\n===== INTERSECTION COUNTS =====\n"); print(ic)

clean(pre, im, wg, ex, br, idb)
gc(full = TRUE)
cat("\nDONE 00. free R MB:", mem_report()$R_MB, "\n")
end_log(con, "00_verify_reuse")
