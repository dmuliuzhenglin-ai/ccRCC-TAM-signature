# =============================================================================
# 10_driver_mutation.R
# TCGA-KIRC driver mutation landscape (cBioPortal REST API, no MAF download)
# and its association with the M2 risk score.
#
# Fetches mutations for canonical ccRCC drivers in small gene batches to keep
# each HTTP response manageable, builds a sample x gene binary matrix, reports
# frequencies, and tests risk-score differences between mutated and WT groups.
# =============================================================================
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
SCRIPT <- "10_driver_mutation"
set.seed(SEED)
suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(data.table)
})
log_msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n")

STUDY <- "kirc_tcga_pan_can_atlas_2018"
MPROF <- paste0(STUDY, "_mutations")
BASE <- "https://www.cbioportal.org/api"
log_msg("START driver mutation analysis")

# Canonical ccRCC drivers (symbol -> Entrez); TCEB1 set explicitly.
drivers <- data.table(
  symbol = c("VHL","PBRM1","SETD2","BAP1","KDM5C","MTOR","TP53","KDM6A",
             "PTEN","ARID1A","TCEB1","PIK3CA","NF2","TSC1","TSC2"),
  entrez = c(7428,55193,29072,8314,8242,2475,7157,7403,5728,8289,
             9720,5290,4771,7248,7249))
stopifnot(!anyDuplicated(drivers$entrez))

# ---- 1. Sample IDs (restricted to mutation-sequenced samples) ---------------
samples <- fromJSON(file.path(LDIR, "cbp_sequenced_ids.json"))
log_msg("sequenced samples:", length(samples))

# ---- 2. Fetch mutations one gene at a time (small responses) ----------------
# The GET mutations endpoint requires both sampleListId and entrezGeneId and
# returns compact per-gene payloads, which transfer reliably (large POST/fetch
# payloads were truncated over this network).
SAMPLE_LIST <- paste0(STUDY, "_sequenced")
fetch_gene <- function(entrez_id, attempt = 1) {
  url <- file.path(BASE, "molecular-profiles", MPROF, "mutations")
  resp <- tryCatch(
    GET(url, query = list(sampleListId = SAMPLE_LIST,
                          entrezGeneId = entrez_id,
                          pageNumber = 0, pageSize = 5000),
        accept_json(), timeout(60)),
    error = function(e) e)
  if (inherits(resp, "error") || http_error(resp)) {
    if (attempt <= 3) {
      Sys.sleep(2 * attempt)
      return(fetch_gene(entrez_id, attempt + 1))
    }
    stop("Mutation fetch failed for gene ", entrez_id)
  }
  fromJSON(content(resp, as = "text", encoding = "UTF-8"), flatten = TRUE)
}

mut_list <- list()
for (i in seq_len(nrow(drivers))) {
  log_msg(sprintf("Fetching %s (%d of %d)", drivers$symbol[i], i, nrow(drivers)))
  mut_list[[i]] <- fetch_gene(drivers$entrez[i])
}
mut <- as.data.table(rbindlist(mut_list, fill = TRUE))
log_msg("mutation records:", nrow(mut))
# Map Entrez back to symbol
mut[, gene := drivers$symbol[match(as.integer(entrezGeneId), drivers$entrez)]]
stopifnot(!any(is.na(mut$gene)))

# ---- 3. Binary sample x gene matrix -----------------------------------------
# A gene is called mutated if any non-silent mutation record is present.
silent_types <- c("Silent", "Intron", "3'UTR", "5'UTR", "IGR", "RNA",
                  "3'Flank", "5'Flank")
coding <- mut[!(mutationType %in% silent_types)]
mm <- matrix(0L, nrow = length(samples), ncol = nrow(drivers),
             dimnames = list(samples, drivers$symbol))
for (g in drivers$symbol) {
  s_mut <- unique(coding[gene == g, sampleId])
  mm[intersect(s_mut, samples), g] <- 1L
}
mut_dt <- as.data.table(mm, keep.rownames = "sample")
fwrite(mut_dt, file.path(TDIR, "driver_mutation_matrix.csv"))

# ---- 4. Mutation frequency ---------------------------------------------------
freq <- data.table(
  gene = drivers$symbol,
  n_mutated = colSums(mm),
  freq = colMeans(mm))
fwrite(freq[order(-n_mutated)], file.path(TDIR, "driver_mutation_frequency.csv"))
log_msg("Top frequencies:")
print(freq[order(-n_mutated)])

# Per-sample driver-event count (proxy for driver burden)
mut_dt$driver_event_count <- rowSums(mm)

# ---- 5. Association with M2 risk score --------------------------------------
risk <- fread(file.path(TDIR, "bulk_risk_score_tcga.csv"))
joined <- merge(mut_dt, risk[, .(sample, risk_score)], by = "sample")
log_msg("samples with both mutation and risk:", nrow(joined))

assoc <- rbindlist(lapply(drivers$symbol, function(g) {
  wt <- joined[get(g) == 0, risk_score]
  mu <- joined[get(g) == 1, risk_score]
  w <- if (length(mu) >= 5) wilcox.test(mu, wt) else list(p.value = NA_real_)
  data.table(gene = g, n_mut = length(mu),
             median_risk_mut = if (length(mu)) median(mu) else NA,
             median_risk_wt = median(wt),
             delta = if (length(mu)) median(mu) - median(wt) else NA,
             wilcox_p = w$p.value)
}))
assoc$fdr <- p.adjust(assoc$wilcox_p, method = "BH")
setorder(assoc, wilcox_p)
fwrite(assoc, file.path(TDIR, "driver_mutation_risk_assoc.csv"))

# Driver-event burden vs risk
ct <- cor.test(joined$driver_event_count, joined$risk_score,
               method = "spearman", exact = FALSE)
burden_cor <- data.table(metric = "driver_event_count",
                         spearman_rho = unname(ct$estimate),
                         p_value = ct$p.value)
fwrite(burden_cor, file.path(TDIR, "driver_burden_risk_cor.csv"))

saveRDS(list(mutation_matrix = mm, frequency = freq, association = assoc,
             burden_cor = burden_cor, study = STUDY, seed = SEED),
        file.path(RDIR, "driver_mutation.rds"))
writeLines(capture.output(sessionInfo()),
           file.path(LDIR, "sessionInfo_10_driver_mutation.txt"))
log_msg("DONE")
