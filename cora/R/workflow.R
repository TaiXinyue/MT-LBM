# Cora comparison: five optimization repetitions, five complete starts per repetition.
# Initializations remain outside the algorithm packages; select by each method's own objective.
CORA_COMPARE_CONFIG <- list(
  data_dir = "prepared", output_dir = "results_Cora_compare5x5", min_df = 1L,
  K = 7L, L = 6L, repetitions = 5L, n_starts = 5L, init_nstart = 1L,
  seed = 20261110L, init_softness = .05,
  skm_max_iter = 200L, skm_tol = 1e-6,
  max_iter = 1000L, min_iter = 10L, patience = 5L, tol = 1e-8,
  hlbm_lambda_row = 3, hlbm_lambda_col = 0, hlbm_damping_old = .7,
  sharp_grid_dir = "results_Cora_SHARP_public",
  selected_weights = NULL,
  resume = TRUE, retry_failed = FALSE, make_plots = TRUE
)

cc_methods <- function(family) {
  switch(family,
    bernoulli = c("LBM-MF", "HLBM-VEM", "DW-MF-VEM", "DW-S-VEM"),
    poisson = c("LBM-MF", "DW-MF-VEM", "DW-S-VEM"),
    stop("Unknown Cora family: ", family))
}

cc_method_table <- function() {
  do.call(rbind, lapply(c("bernoulli", "poisson"), function(family)
    data.frame(family = family, method = cc_methods(family), stringsAsFactors = FALSE)))
}

# Public Cora comparison: multiple complete starts per optimization repetition.
# Dependency weights maximize the sum of the row and column SHARP scores.

cc_config <- function(overrides = list()) {
  cfg <- CORA_COMPARE_CONFIG
  if(!is.list(overrides) || (length(overrides) &&
     (is.null(names(overrides)) || anyDuplicated(names(overrides)))))
    stop("CORA_COMPARE_OVERRIDES must be a named list.")
  bad <- setdiff(names(overrides), names(cfg))
  if(length(bad)) stop("Unknown CORA_COMPARE_OVERRIDES: ", paste(bad, collapse = ", "))
  cfg <- utils::modifyList(cfg, overrides)
  ints <- c("min_df", "K", "L", "repetitions", "n_starts", "init_nstart", "seed",
            "skm_max_iter", "max_iter", "min_iter", "patience")
  for(n in ints) {
    x <- cfg[[n]]
    if(!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 || x != floor(x) || x > .Machine$integer.max)
      stop("Invalid ", n)
    cfg[[n]] <- as.integer(x)
  }
  if(cfg$K != 7L || cfg$L != 6L || cfg$min_df != 1L) stop("This experiment fixes Cora min_df=1, K=7 and L=6.")
  if(cfg$init_nstart != 1L) stop("Each full candidate uses exactly one internal spherical k-means initialization.")
  if(cfg$min_iter < 2L || cfg$min_iter > cfg$max_iter) stop("Require 2 <= min_iter <= max_iter.")
  for(n in c("tol", "skm_tol"))
    if(!is.numeric(cfg[[n]]) || length(cfg[[n]]) != 1L || !is.finite(cfg[[n]]) || cfg[[n]] <= 0) stop("Invalid ", n)
  for(n in c("init_softness", "hlbm_damping_old"))
    if(!is.numeric(cfg[[n]]) || length(cfg[[n]]) != 1L || !is.finite(cfg[[n]]) || cfg[[n]] < 0 || cfg[[n]] >= 1)
      stop("Invalid ", n)
  if(cfg$init_softness != .05) stop("This comparison preserves the original 5% uniform softening.")
  for(n in c("hlbm_lambda_row", "hlbm_lambda_col"))
    if(!is.numeric(cfg[[n]]) || length(cfg[[n]]) != 1L || !is.finite(cfg[[n]]) || cfg[[n]] < 0) stop("Invalid ", n)
  if(cfg$hlbm_lambda_col != 0) stop("The original Cora comparison has no column constraint matrix.")
  for(n in c("resume", "retry_failed", "make_plots"))
    if(!is.logical(cfg[[n]]) || length(cfg[[n]]) != 1L || is.na(cfg[[n]])) stop("Invalid ", n)
  for(n in c("data_dir", "output_dir"))
    if(!is.character(cfg[[n]]) || length(cfg[[n]]) != 1L || is.na(cfg[[n]]) || !nzchar(cfg[[n]])) stop("Invalid ", n)
  if (is.null(cfg$selected_weights)) {
    selected <- cc_sharp_scores(PROJECT_DIR, cfg$sharp_grid_dir)$selected
    cfg$selected_weights <- selected[, c("family", "method", "kappa_X", "kappa_Z"), drop = FALSE]
  }
  w <- cfg$selected_weights
  wanted <- expand.grid(family = c("bernoulli", "poisson"), method = c("DW-MF-VEM", "DW-S-VEM"))
  key <- function(x) paste(x$family, x$method, sep = "|")
  if(!is.data.frame(w) || !all(c("family", "method", "kappa_X", "kappa_Z") %in% names(w)) ||
     nrow(w) != 4L || anyDuplicated(key(w)) || !setequal(key(w), key(wanted)) ||
     !is.numeric(w$kappa_X) || !is.numeric(w$kappa_Z) || any(!is.finite(c(w$kappa_X, w$kappa_Z))) ||
     any(c(w$kappa_X, w$kappa_Z) <= 0)) stop("selected_weights must provide one valid pair per DW method and family.")
  cfg
}

make_tasks <- function(cfg, scope = "all") {
  if(!scope %in% c("all", "bernoulli", "poisson")) stop("Unknown scope: ", scope)
  out <- list()
  for(rep in seq_len(cfg$repetitions)) for(family in c("bernoulli", "poisson")) {
    if(scope != "all" && family != scope) next
    for(method in cc_methods(family)) {
      w <- cfg$selected_weights[cfg$selected_weights$family == family & cfg$selected_weights$method == method, , drop = FALSE]
      out[[length(out) + 1L]] <- data.frame(dataset = "Cora", min_df = 1L,
        method = method, family = family,
        model_variant = "plain", init_group = "Graph-SKM-SKM", K = 7L, L = 6L,
        kappa_X = if(nrow(w)) w$kappa_X else NA_real_, kappa_Z = if(nrow(w)) w$kappa_Z else NA_real_,
        lambda_row = if(method == "HLBM-VEM") cfg$hlbm_lambda_row else NA_real_,
        lambda_col = if(method == "HLBM-VEM") cfg$hlbm_lambda_col else NA_real_,
        repetition = rep, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

cc_task_key <- function(x) paste(x$family, x$method, x$repetition, sep = "|")

cc_spec <- function(cfg, d) {
  settings <- cfg
  settings[c("data_dir", "output_dir", "resume", "retry_failed", "make_plots")] <- NULL
  files <- c(file.path(PROJECT_DIR, "driver.R"),
             sort(list.files(file.path(PROJECT_DIR, "R"), pattern = "[.]R$", full.names = TRUE)))
  versions <- vapply(c("dwLBM", "hlbmBern", "Matrix", "Rcpp", "RcppArmadillo", "clue"),
    function(p) as.character(utils::packageVersion(p)), "")
  hashes <- setNames(unname(tools::md5sum(files)), substring(files, nchar(PROJECT_DIR) + 2L))
  if(anyNA(hashes)) stop("Cannot fingerprint experiment code.")
  list(schema = "cora-fixed-weights-multistart-v2", data = d$signature, settings = settings,
       source_md5 = hashes, packages = versions, R_version = as.character(getRversion()),
       rng_kind = RNGkind(), decoding = "marginal_argmax", require_full_occupancy = FALSE)
}

cc_start_key <- function(x) paste(cc_task_key(x), x$start, sep = "|")

# Only the method's own final objective is used. Ties retain the first start.
cc_pick_start <- function(rows) {
  ok <- which(!is.na(rows$success) & rows$success & is.finite(rows$selection_value))
  if(!length(ok)) return(NA_integer_)
  ok[which.max(rows$selection_value[ok])]
}

cc_fit_start <- function(task, start, d, cfg, out, manifest_id) {
  file <- file.path("starts", sprintf("r%03d_%s_s%02d.rds", task$repetition, task$method, start))
  path <- file.path(out, file)
  spec <- list(manifest = manifest_id, task = task, start = as.integer(start))
  old <- if(cfg$resume) read_checkpoint(path) else NULL
  if(!is.null(old) && !identical(old$spec, spec)) stop("Fit checkpoint mismatch: ", path)
  if(!is.null(old) && (!cfg$retry_failed || isTRUE(old$row$success))) return(old$row)
  if(!is.null(old)) {
    previous <- file.path(out, "previous_attempts", basename(file))
    dir.create(dirname(previous), recursive = TRUE, showWarnings = FALSE)
    if(file.exists(previous)) previous <- tempfile(paste0(basename(file), "."), dirname(previous))
    if(!file.copy(path, previous, overwrite = FALSE)) stop("Cannot preserve failed attempt: ", path)
  }
  message(task$family, " ", task$method, " repetition ", task$repetition, "/", cfg$repetitions,
          "; complete start ", start, "/", cfg$n_starts)
  seed <- seed_key(cfg$seed, task$dataset, task$method, task$repetition, start, "native-fit")
  ini <- NULL; init_access <- 0; init_cost <- 0; fit_sec <- NA_real_
  cap <- capture_task({
    tick <- elapsed()
    tryCatch(ini <- initial_pair(d, task, start, cfg, out, manifest_id),
             finally = {init_access <- elapsed() - tick})
    init_cost <- ini$initialization_sec
    tick <- elapsed()
    tryCatch(fit <- fit_candidate(d, task, ini, cfg, seed), finally = {fit_sec <- elapsed() - tick})
    compact_fit(fit)
  })
  fit <- cap$value
  if(is.null(ini)) init_cost <- init_access
  if(!is.finite(fit_sec)) fit_sec <- max(0, cap$seconds - init_access)
  metrics <- c("ARI_row", "NMI_arithmetic", "ACC", "AA", "macro_F1", "used_K", "used_L",
               "row_tree_agreement", "col_tree_agreement")
  # Labels enter evaluation only after fitting, never the selection rule.
  ev <- if(is.null(fit)) NULL else evaluate_candidate(fit, d)
  ie <- if(is.null(ini)) NULL else evaluate_candidate(list(row_labels = ini$z, col_labels = ini$w), d)
  row <- cbind(task, data.frame(start = as.integer(start), selected_start = NA_integer_,
    n_starts_requested = 1L, n_starts_success = as.integer(!is.null(fit)), all_starts_complete = !is.null(fit),
    success = !is.null(fit), converged = if(is.null(fit) || !length(fit$converged)) NA else as.logical(fit$converged),
    iterations = if(is.null(fit) || !length(fit$iterations)) NA_integer_ else fit$iterations,
    selection_value = if(is.null(fit)) NA_real_ else fit$selection_value,
    criterion_name = if(is.null(fit)) NA_character_ else fit$criterion_name,
    initial_id = if(is.null(ini)) NA_character_ else ini$id,
    actual_init_group = if(is.null(ini)) NA_character_ else ini$actual_init_group,
    row_seed = if(is.null(ini)) NA_integer_ else ini$row_seed,
    col_seed = if(is.null(ini)) NA_integer_ else ini$col_seed, native_fit_seed = seed,
    initial_objective = if(is.null(ini)) NA_real_ else ini$objective,
    initialization_sec = init_cost, initialization_access_sec = init_access,
    fit_sec = fit_sec, fit_all_starts_sec = fit_sec, total_sec = init_cost + fit_sec,
    actual_task_sec = cap$seconds,
    objective_decreases = if(is.null(fit$objective_decreases)) NA_integer_ else fit$objective_decreases,
    error = cap$error, warnings = paste(Filter(nzchar, c(cap$warnings, ini$warnings)), collapse = " | "),
    fit_path = file,
    timing_note = "initialization_construction_cost_plus_one_full_fit_cache_access_reported_separately",
    stringsAsFactors = FALSE))
  for(n in metrics) {
    row[[n]] <- if(is.null(ev)) NA_real_ else unname(ev[[n]])
    row[[paste0("initial_", n)]] <- if(is.null(ie)) NA_real_ else unname(ie[[n]])
  }
  # Finite nonconverged fits and fitted empty hard groups remain candidates.
  atomic_rds(list(spec = spec, row = row, fit = fit), path)
  row
}

cc_task <- function(task, d, cfg, out, manifest_id) {
  records <- lapply(seq_len(cfg$n_starts), function(start)
    cc_fit_start(task, start, d, cfg, out, manifest_id))
  starts <- bind_rows(records)
  best <- cc_pick_start(starts)
  chosen <- if(is.na(best)) 1L else best
  row <- starts[chosen, , drop = FALSE]
  single <- row
  row$success <- !is.na(best)
  row$selected_start <- if(is.na(best)) NA_integer_ else starts$start[best]
  row$start <- row$selected_start
  row$n_starts_requested <- cfg$n_starts
  row$n_starts_success <- sum(starts$success & is.finite(starts$selection_value), na.rm = TRUE)
  row$n_starts_converged <- sum(starts$success & starts$converged, na.rm = TRUE)
  row$n_starts_nonconverged <- sum(starts$success & !is.na(starts$converged) & !starts$converged)
  row$n_starts_convergence_unknown <- sum(starts$success & is.na(starts$converged))
  row$all_starts_complete <- row$n_starts_success == cfg$n_starts
  row$selection_status <- if(is.na(best)) "all_starts_failed" else if(row$all_starts_complete)
    "selected_by_objective" else "selected_with_failed_starts"
  row$selected_initialization_sec <- if(is.na(best)) NA_real_ else single$initialization_sec
  row$selected_fit_sec <- if(is.na(best)) NA_real_ else single$fit_sec
  row$selected_total_sec <- if(is.na(best)) NA_real_ else single$total_sec
  row$selected_start_path <- if(is.na(best)) NA_character_ else single$fit_path
  for(n in c("initialization_sec", "initialization_access_sec", "fit_sec", "total_sec", "actual_task_sec"))
    row[[n]] <- if(all(is.finite(starts[[n]]))) sum(starts[[n]]) else NA_real_
  row$fit_all_starts_sec <- row$fit_sec
  row$timing_note <- "all_full_starts_and_initialization_costs_included_selected_start_times_separate"
  nonempty <- function(x) unique(x[!is.na(x) & nzchar(x)])
  errors <- nonempty(ifelse(!is.na(starts$error) & nzchar(starts$error),
                           paste0("start ", starts$start, ": ", starts$error), ""))
  row$start_errors <- paste(errors, collapse = " | ")
  row$warnings <- paste(nonempty(starts$warnings), collapse = " | ")
  if(is.na(best)) row$error <- row$start_errors
  starts$selected_start <- row$selected_start
  starts$is_selected <- !is.na(best) & starts$start == row$selected_start
  file <- file.path("fits", sprintf("r%03d_%s.rds", task$repetition, task$method))
  row$fit_path <- file
  fit <- if(is.na(best)) NULL else read_checkpoint(file.path(out, single$fit_path))$fit
  spec <- list(manifest = manifest_id, task = task, n_starts = cfg$n_starts,
               selection = "maximum_finite_method_objective_first_tie")
  atomic_rds(list(spec = spec, row = row, fit = fit, starts = starts), file.path(out, file))
  list(row = row, starts = starts)
}

cc_initialization_audit <- function(all, out) {
  x <- all[!is.na(all$initial_id), , drop = FALSE]
  groups <- paste(x$repetition, x$start, sep = "|")
  audit <- bind_rows(lapply(split(x, groups), function(q) data.frame(
    repetition = q$repetition[1L], start = q$start[1L], records = nrow(q),
    distinct_initial_ids = length(unique(q$initial_id)),
    same_initial_probabilities = length(unique(q$initial_id)) == 1L,
    methods_families = paste(paste(q$family, q$method, sep = ":"), collapse = ";"))))
  write_csv(audit, file.path(out, "initialization_sharing_audit.csv"))
  if(nrow(audit) && any(!audit$same_initial_probabilities))
    stop("Initializations differ across methods/families for the same repetition/start.")
  invisible(audit)
}

run_scope <- function(cfg = CORA_COMPARE_CONFIG, scope = "bernoulli") {
  if(!scope %in% c("bernoulli", "poisson")) stop("Choose bernoulli or poisson.")
  cfg <- cc_config(cfg)
  old_kind <- RNGkind(); had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if(had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit({do.call(RNGkind, as.list(old_kind)); if(had_seed) assign(".Random.seed", old_seed, .GlobalEnv)
    else if(exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)}, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  base <- resolve_path(cfg$output_dir); out <- file.path(base, scope)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(out, "RUNNING_LOCK")
  if(!dir.create(lock, showWarnings = FALSE)) stop("Output locked: ", out,
    ". Remove RUNNING_LOCK only after its R session has stopped.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(paste("PID", Sys.getpid()), file.path(lock, "owner.txt"))
  prep <- elapsed(); d <- load_dataset("Cora", 1L, cfg, verify = TRUE); prep <- elapsed() - prep
  if(!identical(dim(d$Y), c(2708L, 1432L))) stop("This comparison requires original Cora min_df=1 dimensions.")
  common <- cc_spec(cfg, d); spec <- list(common = common, scope = scope)
  id <- object_id(spec); mp <- file.path(out, "experiment_manifest.rds"); old <- read_checkpoint(mp)
  if(!is.null(old) && !identical(old$spec, spec))
    stop("Data/code/settings/package versions changed. Use a new output_dir; old fits are not mixed.")
  atomic_rds(list(id = id, spec = spec), mp); atomic_rds(cfg, file.path(out, "config.rds"))
  tasks <- make_tasks(cfg, scope); write_csv(tasks, file.path(out, "tasks.csv"))
  write_csv(data.frame(dataset = "Cora", rows = nrow(d$Y), columns = ncol(d$Y),
    nonzero = length(d$Y@x), zero_fraction = 1 - length(d$Y@x) / prod(dim(d$Y)),
    frozen_input_load_verify_sec = prep), file.path(out, "data_summary.csv"))
  write_csv(data.frame(file = names(common$source_md5), md5 = unname(common$source_md5)), file.path(out, "code_checksums.csv"))
  write_csv(cfg$selected_weights, file.path(out, "fixed_weights.csv"))
  writeLines(c(R.version.string, paste(names(common$packages), common$packages)), file.path(out, "sessionInfo.txt"))
  # Package/native warm-up is outside all recorded candidate times.
  y <- matrix(c(0,1,1,0,1,0,0,1,1,0,1,1,0,1,0,1), 4L)
  ini <- list(tau = matrix(.5, 4L, 2L), eta = matrix(.5, 4L, 2L))
  invisible(dwLBM::fit_dw_lbm(y, 2L, 2L, init = ini, method = "LBM-MF", family = scope,
                            control = list(max_iter = 2L, early_stop = FALSE)))
  if(scope == "bernoulli") invisible(hlbmBern::fit_hlbm_bernoulli(y, 2L, 2L, ini,
                              control = list(max_iter = 2L, early_stop = FALSE)))
  message("Cora ", scope, ": ", nrow(tasks), " repetition tasks; ", cfg$n_starts,
          " full starts per task (", nrow(tasks) * cfg$n_starts, " total). Output: ", out)
  records <- start_records <- vector("list", nrow(tasks))
  for(i in seq_len(nrow(tasks))) {
    result <- cc_task(tasks[i, , drop = FALSE], d, cfg, out, id)
    records[[i]] <- result$row; start_records[[i]] <- result$starts
    write_csv(bind_rows(records), file.path(out, "comparison_all.csv"))
    write_csv(bind_rows(start_records), file.path(out, "all_starts.csv"))
  }
  all <- bind_rows(records); all_starts <- bind_rows(start_records)
  cc_initialization_audit(all_starts, out)
  report_cfg <- cfg; report_cfg$report_scope <- scope
  make_report(all, report_cfg, out)
  if(any(!all_starts$success)) warning("Some starts failed; see all_starts.csv. No hidden replacement starts were added.")
  message("Completed Cora ", scope, ": ", basename(out))
  invisible(all)
}

collect_results <- function(cfg = CORA_COMPARE_CONFIG) {
  cfg <- cc_config(cfg)
  base <- resolve_path(cfg$output_dir)
  all <- start_records <- statuses <- list(); common <- NULL
  for(scope in c("bernoulli", "poisson")) {
    out <- file.path(base, scope)
    if(dir.exists(file.path(out, "RUNNING_LOCK"))) stop("Finish the active ", scope, " run before collecting.")
    path <- file.path(out, "comparison_all.csv")
    if(!file.exists(path)) {
      statuses[[scope]] <- data.frame(scope = scope, status = "not_run", records = 0L, full_starts = 0L)
      next
    }
    mp <- read_checkpoint(file.path(out, "experiment_manifest.rds"))
    saved <- read_checkpoint(file.path(out, "config.rds"))
    if(is.null(mp) || is.null(saved)) stop("Missing manifest/config for ", scope)
    if(is.null(common)) common <- mp$spec$common else if(!identical(common, mp$spec$common))
      stop("Different experiments cannot be combined: ", scope)
    if(!identical(common$schema, "cora-fixed-weights-multistart-v2")) stop("Collector requires multistart experiment records.")
    scientific <- cfg
    scientific[c("data_dir", "output_dir", "resume", "retry_failed", "make_plots")] <- NULL
    if(!identical(scientific, common$settings)) stop("Collector settings differ from saved fits; use the same CORA_COMPARE_OVERRIDES.")
    selected <- read.csv(path, stringsAsFactors = FALSE)
    sp <- file.path(out, "all_starts.csv")
    if(!file.exists(sp)) stop("Missing complete-start records: ", sp)
    starts <- read.csv(sp, stringsAsFactors = FALSE)
    wanted <- make_tasks(cfg, scope)
    if(anyDuplicated(cc_task_key(selected)) || any(!cc_task_key(selected) %in% cc_task_key(wanted)) ||
       any(selected$family != scope)) stop("Duplicate or unexpected selected records: ", path)
    if(anyDuplicated(cc_start_key(starts)) || any(!cc_task_key(starts) %in% cc_task_key(selected)) ||
       any(starts$family != scope) || anyNA(starts$start) ||
       any(!starts$start %in% seq_len(cfg$n_starts))) stop("Duplicate or unexpected start records: ", sp)
    for(i in seq_len(nrow(selected))) {
      q <- starts[cc_task_key(starts) == cc_task_key(selected[i, , drop = FALSE]), , drop = FALSE]
      q <- q[order(q$start), , drop = FALSE]
      if(nrow(q) != cfg$n_starts || !identical(as.integer(q$start), seq_len(cfg$n_starts)))
        stop("Incomplete start records for ", cc_task_key(selected[i, , drop = FALSE]))
      best <- cc_pick_start(q); expected <- if(is.na(best)) NA_integer_ else q$start[best]
      if(!identical(as.integer(selected$selected_start[i]), as.integer(expected)))
        stop("Saved selection does not match the method objective for ", cc_task_key(selected[i, , drop = FALSE]))
      if(selected$n_starts_success[i] != sum(q$success & is.finite(q$selection_value), na.rm = TRUE))
        stop("Saved start counts do not match all_starts.csv.")
    }
    selected$fit_path <- file.path(scope, selected$fit_path)
    hit <- !is.na(selected$selected_start_path)
    selected$selected_start_path[hit] <- file.path(scope, selected$selected_start_path[hit])
    starts$fit_path <- file.path(scope, starts$fit_path)
    all[[scope]] <- selected; start_records[[scope]] <- starts
    statuses[[scope]] <- data.frame(scope = scope,
      status = if(nrow(selected) == nrow(wanted)) "complete_records" else "partial_records",
      records = nrow(selected), full_starts = nrow(starts))
  }
  if(!length(all)) stop("No saved comparison results. Run the two experiment scopes first.")
  all <- bind_rows(all); starts <- bind_rows(start_records)
  write_csv(all, file.path(base, "comparison_all.csv"))
  write_csv(starts, file.path(base, "all_starts.csv"))
  write_csv(bind_rows(statuses), file.path(base, "collection_status.csv"))
  cc_initialization_audit(starts, base)
  report_cfg <- cfg; report_cfg$report_scope <- "all"
  make_report(all, report_cfg, base)
  message("Combined Cora comparison: ", normalizePath(base, winslash = "/"))
  invisible(all)
}
