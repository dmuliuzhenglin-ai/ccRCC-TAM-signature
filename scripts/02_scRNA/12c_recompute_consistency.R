source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
ROOT <- "D:/KIRC_IJMS"
library(data.table)

donor <- fread(file.path(ROOT, "results/tables/scrna_donor_pseudobulk_summary.csv"))
sub <- donor[dataset == "GSE159115"]  # 7 ccRCC vs 6 normal, clean within-dataset donor test

wilcox_dir <- function(met) {
  keep <- !is.na(sub[[met]])
  x <- sub[[met]][keep]; g <- sub$disease[keep]
  cc <- x[g == "ccRCC"]; no <- x[g == "normal"]
  wt <- suppressWarnings(wilcox.test(cc, no, exact = FALSE))
  list(n_cc = length(cc), n_no = length(no),
       median_cc = median(cc), median_no = median(no),
       mean_cc = mean(cc), mean_no = mean(no),
       delta = median(cc) - median(no),
       AUC = unname(wt$statistic) / (length(cc) * length(no)),
       p = wt$p.value)
}

metrics <- c("frac_supp_tam" = "suppressive TAM / TAM fraction",
             "mean_tam_m2_tam" = "mean tam_m2 score in TAM",
             "pb_marker_program" = "pseudobulk suppressive-TAM marker program")
rows <- rbindlist(lapply(names(metrics), function(met) {
  w <- wilcox_dir(met)
  data.table(
    comparison = "within_GSE159115_donor",
    metric = met, metric_label = metrics[met],
    n_ccRCC = w$n_cc, n_normal = w$n_no,
    median_ccRCC = w$median_cc, median_normal = w$median_no,
    mean_ccRCC = w$mean_cc, mean_normal = w$mean_no,
    delta = w$delta, AUC = w$AUC, p_value = w$p,
    method = "Wilcoxon rank-sum (donor-level, exact=FALSE)",
    cell_level_direction = "enriched_in_ccRCC",
    consistent = fifelse(w$delta > 0, "yes", fifelse(w$delta < 0, "no", "NA")))
}))
fwrite(rows, file.path(ROOT, "results/tables/scrna_donor_level_consistency.csv"))
print(rows)
cat("RECOMPUTE_OK\n")
