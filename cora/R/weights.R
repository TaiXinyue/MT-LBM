cc_select_sharp <- function(x) {
  required <- c("dataset", "family", "method", "init_group", "K", "L", "kappa_X", "kappa_Z",
    "SHARP_row", "SHARP_col", "perturbations_present", "perturbations_requested",
    "n_starts_success", "n_starts_requested", "n_selected_converged", "all_starts_complete")
  if (!all(required %in% names(x))) stop("Missing SHARP input columns: ", paste(setdiff(required, names(x)), collapse = ", "))
  if (anyNA(x[, c("dataset", "family", "method", "init_group", "K", "L", "kappa_X", "kappa_Z")]) ||
      any(x$dataset != "Cora" | x$K != 7 | x$L != 6 | x$init_group != "Graph-SKM-SKM") ||
      any(!x$family %in% c("bernoulli", "poisson")) ||
      any(!x$method %in% c("DW-MF-VEM", "DW-S-VEM"))) stop("SHARP input must describe Cora K=7, L=6, G-SKM--SKM and the two DW methods.")
  grid <- expand.grid(kappa_X = c(1,3,5,7,9), kappa_Z = c(1,3,5,7,9))
  grid_key <- function(d) paste(d$kappa_X, d$kappa_Z, sep = "|")
  groups <- expand.grid(method = c("DW-MF-VEM", "DW-S-VEM"), family = c("bernoulli", "poisson"), stringsAsFactors = FALSE)
  x$all_starts_complete <- as.logical(x$all_starts_complete)
  for (nm in c("SHARP_row", "SHARP_col", "perturbations_present", "perturbations_requested",
               "n_starts_success", "n_starts_requested", "n_selected_converged"))
    if (!is.numeric(x[[nm]])) stop("SHARP input column must be numeric: ", nm)
  counts <- c("perturbations_present", "perturbations_requested", "n_starts_success", "n_starts_requested", "n_selected_converged")
  if (anyNA(x[, counts]) || any(!is.finite(as.matrix(x[, counts]))) ||
      any(as.matrix(x[, counts]) < 0) || any(as.matrix(x[, counts]) != floor(as.matrix(x[, counts]))) ||
      any(x$perturbations_requested != 30 | x$n_starts_requested != 150) ||
      any(x$perturbations_present > 30 | x$n_selected_converged > 30 | x$n_starts_success > 150))
    stop("The supplied SHARP scores must come from 30 masks and 150 requested complete starts per configuration.")
  x$SHARP_sum <- x$SHARP_row + x$SHARP_col
  x$eligible_sum <- x$perturbations_present == 30 & x$n_starts_success == 150 &
    x$n_selected_converged == 30 & x$all_starts_complete %in% TRUE &
    is.finite(x$SHARP_row) & is.finite(x$SHARP_col) & is.finite(x$SHARP_sum)
  x$rank_sum <- NA_integer_; x$selected_sum <- FALSE
  selected <- list()
  for (i in seq_len(nrow(groups))) {
    ix <- which(x$family == groups$family[i] & x$method == groups$method[i])
    if (length(ix) != 25L || anyDuplicated(grid_key(x[ix, ])) || !setequal(grid_key(x[ix, ]), grid_key(grid)))
      stop("Each method/family requires all 25 distinct weight pairs.")
    ok <- ix[x$eligible_sum[ix]]
    if (!length(ok)) stop("No eligible additive-score candidate for ", groups$family[i], " ", groups$method[i])
    ord <- ok[order(-x$SHARP_sum[ok], x$kappa_X[ok], x$kappa_Z[ok])]
    x$rank_sum[ord] <- seq_along(ord); x$selected_sum[ord[1L]] <- TRUE
    s <- x[ord[1L], , drop = FALSE]
    s$n_eligible <- length(ok); s$selection_rule <- "maximum_eligible_raw_row_plus_column_SHARP"
    s$require_full_occupancy <- FALSE
    selected[[i]] <- s
  }
  selected <- do.call(rbind, selected); rownames(selected) <- NULL
  list(grid = x, selected = selected)
}


# A fresh grid is complete only after both methods have written their 25
# candidates for each family. Otherwise use the archived inputs for this paper.
cc_sharp_scores <- function(root, grid_dir = "results_Cora_SHARP_public") {
  if (!is.character(grid_dir) || length(grid_dir) != 1L || is.na(grid_dir) || !nzchar(grid_dir))
    stop("Specify a SHARP grid directory.")
  if (!grepl("^(/|[A-Za-z]:|\\\\)", grid_dir)) grid_dir <- file.path(root, grid_dir)
  families <- file.path(grid_dir, c("bernoulli", "poisson"))
  if (any(dir.exists(file.path(families, "RUNNING_LOCK"))))
    stop("Wait for both SHARP grid runs to finish.")
  if (any(dir.exists(families))) {
    paths <- as.vector(outer(families, c("MF", "S"), file.path))
    paths <- file.path(paths, "sharp_grid_summary.csv")
    if (!all(file.exists(paths)))
      stop("Incomplete computed grid. Finish both SHARP family runs before selection.")
  } else {
    paths <- file.path(root, "supplement", "cora_sharp_sum_scores.csv")
  }
  scores <- do.call(rbind, lapply(paths, utils::read.csv, stringsAsFactors = FALSE))
  cc_select_sharp(scores)
}
