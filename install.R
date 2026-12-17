# Install the R packages used by a study from a fresh R session.
args <- commandArgs(trailingOnly = TRUE)
choices <- c("simulation", "cora", "indian-pines", "all")
if (length(args) > 1L || (length(args) && !args[1L] %in% choices))
  stop("Usage: Rscript install.R [simulation|cora|indian-pines|all]")
study <- if (length(args)) args[1L] else "simulation"
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
lib <- .libPaths()[1L]
if (file.access(lib, 2L) != 0L) {
  lib <- path.expand(strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1L]][1L])
  if (is.na(lib) || !nzchar(lib)) stop("Set R_LIBS_USER to a writable R library.")
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  if (file.access(lib, 2L) != 0L) stop("The selected R library must be writable.")
  .libPaths(c(lib, .libPaths()))
}
deps <- c("Matrix", "Rcpp", "RcppArmadillo")
if (study %in% c("cora", "indian-pines", "all")) deps <- c(deps, "clue")
if (study %in% c("indian-pines", "all")) deps <- c(deps, "digest", "R.matlab", "fastcluster")
missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) utils::install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Could not install: ", paste(missing, collapse = ", "))
archives <- file.path(root, "package", "dwLBM_0.1.1.tar.gz")
if (study %in% c("cora", "all"))
  archives <- c(archives, file.path(root, "cora", "packages", "hlbmBern_0.1.0.tar.gz"))
r_bin <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
for (archive in archives) {
  if (!file.exists(archive)) stop("Missing source archive: ", basename(archive))
  status <- system2(r_bin, c("CMD", "INSTALL", "-l", shQuote(lib), shQuote(archive)))
  if (status != 0L) stop("Installation failed for ", basename(archive))
}
