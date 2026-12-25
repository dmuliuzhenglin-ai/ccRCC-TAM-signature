# =============================================================================
# 15_final_audit.R
# Final bulk deliverable audit: open every bulk RDS/table/figure, record sizes,
# write sessionInfo and free-memory snapshot to results/logs.
# =============================================================================
source("D:/KIRC_IJMS/scripts/common/resource_limits.R")
source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
con <- start_log("15_final_audit")

# ---- RDS ---------------------------------------------------------------------
rds_files <- list.files(RDIR, pattern = "^bulk_.*\\.rds$", full.names = TRUE)
rds_audit <- lapply(rds_files, function(f) {
  o <- tryCatch(readRDS(f), error = function(e) e)
  ok <- !inherits(o, "error")
  data.frame(file = basename(f), open = ok,
             detail = if (ok) paste(names(o), collapse = ",") else conditionMessage(o),
             size_kb = round(file.info(f)$size / 1024, 1), stringsAsFactors = FALSE)
})
rds_audit <- do.call(rbind, rds_audit)
write_csv(rds_audit, "bulk_final_audit_rds")

# ---- Tables ------------------------------------------------------------------
tab_files <- list.files(TDIR, pattern = "^bulk_.*\\.csv$", full.names = TRUE)
tab_audit <- lapply(tab_files, function(f) {
  d <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) e)
  ok <- !inherits(d, "error")
  data.frame(file = basename(f), open = ok, rows = if (ok) nrow(d) else NA,
             cols = if (ok) ncol(d) else NA,
             size_kb = round(file.info(f)$size / 1024, 1), stringsAsFactors = FALSE)
})
tab_audit <- do.call(rbind, tab_audit)
write_csv(tab_audit, "bulk_final_audit_tables")

# ---- Figures -----------------------------------------------------------------
fig_files <- list.files(FDIR, pattern = "^Fig(4|5|6|7|8).*\\.(pdf|png)$", full.names = TRUE)
fig_audit <- data.frame(file = basename(fig_files),
  size_kb = round(file.info(fig_files)$size / 1024, 1),
  nonempty = file.info(fig_files)$size > 1000, stringsAsFactors = FALSE)
write_csv(fig_audit, "bulk_final_audit_figures")

cat("\nRDS:", nrow(rds_audit), " open:", sum(rds_audit$open), "\n")
cat("Tables:", nrow(tab_audit), " open:", sum(tab_audit$open), "\n")
cat("Figures:", nrow(fig_audit), " nonempty:", sum(fig_audit$nonempty), "\n")
print(rds_audit)
print(fig_audit)

# sessionInfo + memory snapshot
si <- capture.output(sessionInfo())
writeLines(c(paste("bulk final audit:", format(Sys.time())),
             paste("free R MB:", mem_report()$R_MB), "", si),
           file.path(LDIR, "bulk_sessionInfo.txt"))
cat("\nDONE 15. sessionInfo ->", file.path(LDIR, "bulk_sessionInfo.txt"), "\n")
end_log(con, "15_final_audit")
