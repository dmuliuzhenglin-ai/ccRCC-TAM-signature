source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
for (m in c("M2", "M3")) {
  o <- readRDS(file.path(RDIR, paste0("bulk_signature_", m, ".rds")))
  cat("\n====", m, "====", nrow(o$coef), "genes\n")
  print(data.frame(gene = o$coef$gene, coef = round(o$coef$coef, 4),
    HR = round(o$coef$HR, 2), p = signif(o$coef$p_value, 3)))
}
fr <- read.csv(file.path(TDIR, "bulk_M3_selection_frequency.csv"), stringsAsFactors = FALSE)
cat("\nM3 top frequency:\n")
print(head(fr[order(-fr$freq), ], 15))
cat("freq>=0.6:", sum(fr$freq >= 0.6), "\n")
