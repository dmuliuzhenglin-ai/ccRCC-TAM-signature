source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
library(survival)
for (nm in c("bulk_external_risk_gse29609", "bulk_external_risk_gse167573")) {
  s <- read.csv(file.path(TDIR, paste0(nm, ".csv")), stringsAsFactors = FALSE)
  s <- s[!is.na(s$os_time) & !is.na(s$OS) & s$os_time > 0, ]
  f <- coxph(Surv(os_time, OS) ~ risk_score, data = s)
  sf <- summary(f)
  cat(nm, " n=", nrow(s), " events=", sum(s$OS),
      " HR=", round(unname(sf$conf.int[1,1]), 3),
      " p=", signif(unname(sf$coef[1,5]), 3), "\n")
  grp <- ifelse(s$risk_score >= median(s$risk_score), "high", "low")
  cat("  high events:", sum(s$OS[grp=="high"]), "/", sum(grp=="high"),
      " low events:", sum(s$OS[grp=="low"]), "/", sum(grp=="low"), "\n")
}
