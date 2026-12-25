s <- readRDS("D:/KIRC_IJMS/results/rds/bulk_signature.rds")
cat("names:\n"); print(names(s))
for (nm in names(s)) {
  x <- s[[nm]]
  cat("\n----", nm, ":", class(x), "\n")
  if (is.data.frame(x) || is.matrix(x)) {
    cat("dim:", dim(x), "\n"); print(head(x, 3))
  } else if (is.numeric(x)) {
    print(head(x, 5))
  }
}
