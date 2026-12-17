# Entry for the repository's run.R dispatcher. The root argument names the repository.
cora_environment <- function(project, modules) {
  env <- new.env(parent = .GlobalEnv)
  env$PROJECT_DIR <- project
  for (module in modules) sys.source(file.path(project, module), env)
  env
}

cora_comparison <- function(project, needs_packages = FALSE) {
  modules <- c("weights", "utils", "data", "initializations", "fitting", "report", "workflow")
  env <- cora_environment(project, file.path("R", paste0(modules, ".R")))
  if (needs_packages) {
    for (p in c("Matrix", "clue", "Rcpp", "RcppArmadillo", "dwLBM", "hlbmBern")) {
      if (!requireNamespace(p, quietly = TRUE))
        stop("Missing ", p, ". Run Rscript install.R cora.")
    }
    if (utils::packageVersion("dwLBM") != "0.1.1" || utils::packageVersion("hlbmBern") != "0.1.0")
      stop("Install the bundled dwLBM and hlbmBern packages with Rscript install.R cora.")
  }
  env$CORA_COMPARE_CONFIG <- env$cc_config()
  env
}

cora_select <- function(project) {
  env <- cora_environment(project, "R/weights.R")
  scores <- env$cc_sharp_scores(project)
  out <- file.path(project, "results_Cora_SHARP_sum5x5")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(scores$grid, file.path(out, "SHARP_sum_grid.csv"), row.names = FALSE)
  utils::write.csv(scores$selected, file.path(out, "SHARP_sum_selection.csv"), row.names = FALSE)
  print(scores$selected[, c("family", "method", "kappa_X", "kappa_Z", "SHARP_row", "SHARP_col", "SHARP_sum")],
        row.names = FALSE)
  invisible(scores$selected)
}

run_cora <- function(args, root) {
  project <- normalizePath(file.path(root, "cora"), winslash = "/", mustWork = TRUE)
  action <- if (length(args)) args[[1L]] else "plan"
  tail_args <- args[-1L]
  actions <- c("plan", "prepare", "grid", "select", "fit", "collect", "plot")
  usage <- paste("Rscript run.R cora",
    "{plan [fit|grid] | prepare [--frozen DIR] | grid [bernoulli|poisson|both] |",
    "select | fit [bernoulli|poisson|both] | collect | plot}")
  if (action %in% c("help", "--help", "-h")) { cat(usage, "\n"); return(invisible(NULL)) }
  if (!action %in% actions) stop(usage)
  if (action == "prepare") {
    if (length(tail_args) && (length(tail_args) != 2L || tail_args[1L] != "--frozen")) stop(usage)
    python <- unname(Sys.which(c("python3", "python")))
    python <- python[nzchar(python)]
    if (!length(python)) stop("Python 3 is required for Cora data preparation.")
    argv <- c(file.path(project, "scripts", "prepare_data.py"), tail_args)
    status <- system2(python[[1L]], shQuote(argv))
    if (status != 0L) stop("Cora data preparation failed (exit ", status, ").")
    return(invisible(NULL))
  }
  if (action == "plan") {
    if (length(tail_args) > 1L || (length(tail_args) && !tail_args %in% c("fit", "grid"))) stop(usage)
    if (identical(tail_args, "grid")) {
      env <- cora_environment(project, "sharp/workflow.R")
      cfg <- env$sh_config()
      grid <- expand.grid(family = c("bernoulli", "poisson"), method = cfg$methods, stringsAsFactors = FALSE)
      grid$weight_pairs <- length(cfg$kappa_X_values) * length(cfg$kappa_Z_values)
      grid$masks <- cfg$n_resamples
      grid$starts_per_mask <- cfg$n_starts
      grid$candidate_fits <- grid$weight_pairs * grid$masks * grid$starts_per_mask
      print(grid, row.names = FALSE)
      return(invisible(grid))
    }
    env <- cora_comparison(project)
    cfg <- env$CORA_COMPARE_CONFIG
    tasks <- env$make_tasks(cfg)
    design <- unique(tasks[c("family", "method", "init_group", "K", "L", "kappa_X", "kappa_Z")])
    design$repetitions <- cfg$repetitions
    design$starts <- cfg$n_starts
    print(design, row.names = FALSE)
    cat("Complete candidate fits:", nrow(tasks) * cfg$n_starts, "\n")
    return(invisible(design))
  }
  if (action %in% c("grid", "fit")) {
    if (length(tail_args) > 1L || (length(tail_args) && !tail_args %in% c("bernoulli", "poisson", "both"))) stop(usage)
    families <- if (!length(tail_args) || tail_args == "both") c("bernoulli", "poisson") else tail_args
    if (action == "grid") {
      env <- cora_environment(project, "sharp/workflow.R")
      for (family in families) env$sh_main(family, project)
    } else {
      env <- cora_comparison(project, needs_packages = TRUE)
      for (family in families) env$run_scope(env$CORA_COMPARE_CONFIG, family)
      if (length(families) == 2L) env$collect_results(env$CORA_COMPARE_CONFIG)
    }
    return(invisible(NULL))
  }
  if (length(tail_args)) stop(usage)
  if (action == "collect") {
    env <- cora_comparison(project)
    return(invisible(env$collect_results(env$CORA_COMPARE_CONFIG)))
  }
  cora_select(project)
  if (action == "plot") {
    env <- cora_environment(project, c(file.path("..", "shared", "sharp_heatmaps.R"), "R/heatmaps.R"))
    env$shs_main(project)
  }
  invisible(NULL)
}
