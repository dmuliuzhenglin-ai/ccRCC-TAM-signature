source("D:/KIRC_IJMS/scripts/03_bulk/bulk_common.R")
for (nm in c("bulk_gse29609", "bulk_gse167573", "bulk_emtab1980", "bulk_braun")) {
  o <- readRDS(file.path(RDIR, paste0(nm, ".rds")))
  cat("\n=====", nm, "=====\n")
  cat("names:", paste(names(o), collapse = ", "), "\n")
  if (!is.null(o$expr)) cat("expr dim:", paste(dim(o$expr), collapse = "x"),
                            " rownames head:", paste(head(rownames(o$expr)), collapse = ","), "\n")
  if (!is.null(o$meta)) {
    cat("meta dim:", paste(dim(o$meta), collapse = "x"), "\n")
    cat("meta cols:", paste(colnames(o$meta), collapse = ", "), "\n")
    print(head(o$meta, 3))
  }
}
sig <- readRDS(file.path(RDIR, "bulk_signature.rds"))
cat("\nfinal signature genes:", paste(sig$coef$gene, collapse = ", "), "\n")
for (nm in c("bulk_gse29609", "bulk_gse167573", "bulk_emtab1980", "bulk_braun")) {
  o <- readRDS(file.path(RDIR, paste0(nm, ".rds")))
  g <- intersect(sig$coef$gene, rownames(o$expr))
  cat(nm, "matched:", length(g), "/", nrow(sig$coef), "\n")
}
