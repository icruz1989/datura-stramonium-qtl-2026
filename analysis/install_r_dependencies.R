# Install the minimal dependencies needed by the genome scan.
options(repos = c(CRAN = "https://cloud.r-project.org"))
required <- c("Rcpp", "RcppEigen", "yaml", "jsonlite", "data.table", "RSQLite")
missing <- required[!vapply(required, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) install.packages(missing)
target <- "0.46"
if (!requireNamespace("qtl2", quietly = TRUE) || as.character(packageVersion("qtl2")) != target) {
  current <- available.packages()
  if ("qtl2" %in% rownames(current) && current["qtl2","Version"] == target) {
    install.packages("qtl2")
  } else {
    source <- sprintf("https://cran.r-project.org/src/contrib/Archive/qtl2/qtl2_%s.tar.gz", target)
    install.packages(source, repos = NULL, type = "source")
  }
}
stopifnot(requireNamespace("qtl2", quietly = TRUE), as.character(packageVersion("qtl2")) == target)
cat("R/qtl2", as.character(packageVersion("qtl2")), "is ready.\n")
