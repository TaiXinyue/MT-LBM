# Run one paper experiment with Rscript run.R <study> <arguments>.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || args[1L] %in% c("-h", "--help", "help")) {
  cat("Usage: Rscript run.R <study> <arguments>\n",
      "Studies: simulation, fixed-e, timing, cora, indian-pines\n",
      "Example: Rscript run.R simulation gaussian size TT --plan\n", sep = "")
} else {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- dirname(normalizePath(script, mustWork = TRUE))
  modules <- list(simulation = c("simulations", "run_simulations"),
                  `fixed-e` = c("package-studies", "run_package_study"),
                  timing = c("package-studies", "run_package_study"),
                  cora = c("cora", "run_cora"),
                  `indian-pines` = c("indian-pines", "run_indian_pines"))
  study <- args[1L]
  entry <- modules[[study]]
  if (is.null(entry)) stop("Unknown study: ", study, ". See Rscript run.R --help.")
  module <- new.env(parent = .GlobalEnv)
  sys.source(file.path(root, entry[1L], "driver.R"), envir = module)
  study_args <- if (study %in% c("fixed-e", "timing")) args else args[-1L]
  invisible(module[[entry[2L]]](study_args, root))
}
