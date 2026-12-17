# GSC initialization for the Indian Pines Gaussian experiment.
#
# The HSI source used base::svd(Y, nu=K, nv=L), then independently normalized
# the rows of U and V, and ran Lloyd k-means once per axis. In particular, signed
# standardized values were not shifted, made absolute, or degree-normalized.
# This module preserves that definition; masked entries are replaced ONLY in
# the initialization representations. No matrix here is an emission data matrix.

ip_init_option <- function(cfg, name, default) {
  if (is.null(cfg[[name]])) default else cfg[[name]]
}

ip_init_integer <- function(x, name, lower = 1L, upper = .Machine$integer.max) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
      x != floor(x) || x < lower || x > upper) stop(name, " is invalid.")
  as.integer(x)
}

ip_init_unit_rows <- function(X, floor = 1e-12) {
  X / pmax(sqrt(rowSums(X * X)), floor)
}

# Build once per mask and reuse across methods, weights and starts.
ip_init_features <- function(Y, observed, cfg = list()) {
  begun <- proc.time()[["elapsed"]]
  if (!is.matrix(Y) || !is.numeric(Y) || any(dim(Y) < 1L))
    stop("Y must be a nonempty numeric matrix.")
  if (!is.matrix(observed) || !identical(dim(observed), dim(Y)) ||
      anyNA(observed) || !all(observed %in% c(FALSE, TRUE)))
    stop("observed must be a binary matrix with Y's dimensions.")
  observed <- matrix(as.logical(observed), nrow(Y), ncol(Y))
  if (!any(observed) || any(!is.finite(Y[observed])))
    stop("At least one finite observation is required; observed values must be finite.")
  group <- ip_init_option(cfg, "init_groups", "GSC-GSC")
  if (!identical(group, "GSC-GSC")) stop("Indian Pines requires GSC-GSC initialization.")
  K <- ip_init_integer(ip_init_option(cfg, "K", 16L), "K", upper = nrow(Y))
  L <- ip_init_integer(ip_init_option(cfg, "L", 6L), "L", upper = ncol(Y))
  nstart <- ip_init_integer(ip_init_option(cfg, "init_nstart", 1L), "init_nstart")
  if (nstart != 1L) stop("Exactly one internal initializer run is required.")
  controls <- list(
    km_max_iter = ip_init_integer(ip_init_option(cfg, "km_max_iter", 200L), "km_max_iter"),
    internal_nstart = 1L, km_algorithm = "Lloyd")

  # Clear excluded values before computing ANY statistic. In particular, this
  # tolerates NA/Inf hidden entries and never uses Y * observed (NA * 0 is NA).
  X <- Y
  X[!observed] <- 0
  counts <- colSums(observed)
  sums <- colSums(X)
  fill <- sums / pmax(counts, 1)
  empty_columns <- which(counts == 0L)
  if (length(empty_columns)) fill[empty_columns] <- sum(sums) / sum(counts)
  for (j in seq_len(ncol(X))) X[!observed[, j], j] <- fill[j]

  if (max(K, L) > min(dim(X))) stop("GSC dimensions exceed the rectangular SVD rank bound.")
  spectral <- base::svd(X, nu = K, nv = L)
  representations <- list("GSC-GSC" = list(
    row = ip_init_unit_rows(spectral$u), col = ip_init_unit_rows(spectral$v)))
  ans <- list(representations = representations, K = K, L = L,
    n = nrow(Y), p = ncol(Y), controls = controls,
    metadata = list(input_rows = nrow(Y), input_cols = ncol(Y),
      observed_count = sum(observed), missing_count = sum(!observed),
      observed_column_counts = counts, imputation_values = fill,
      empty_observed_columns = empty_columns,
      empty_column_fallback = "global mean of observed values only",
      imputation_scope = "initialization only; never Gaussian emissions",
      init_groups = group,
      GSC_definition = "base::svd(completed signed Y, nu=K, nv=L); row-normalize U and V by pmax(L2 norm,1e-12)",
      GSC_input_transform = "none: signed standardized values; no positivity shift, absolute value, degree normalization or pixel graph",
      GSC_singular_values = spectral$d,
      preprocessing_sec = unname(proc.time()[["elapsed"]] - begun)))
  class(ans) <- "ip_init_features"
  ans
}

ip_init_with_seed <- function(seed, expression) {
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (existed) old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kinds <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(kinds))
    if (existed) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  force(expression)
}

# Injective per-axis transforms of every permitted parent seed. The half-range
# offset guarantees different row/column seeds for a pair; the outer workflow
# assigns and records distinct parent seeds across its five complete starts.
ip_init_axis_seeds <- function(seed) {
  seed <- ip_init_integer(seed, "seed", lower = 0L, upper = 2147483646)
  c(row = as.integer((as.double(seed) + 104729) %% 2147483647),
    col = as.integer((as.double(seed) + 1073846552) %% 2147483647))
}

ip_initial_memberships <- function(labels, groups, softness = .05) {
  groups <- ip_init_integer(groups, "groups")
  if (length(softness) != 1L || !is.finite(softness) || softness != .05)
    stop("This experiment requires initialization softness = 0.05.")
  if (!length(labels) || anyNA(labels) || any(labels != floor(labels)) ||
      any(labels < 1L | labels > groups)) stop("Invalid initial labels.")
  Q <- matrix(softness / groups, length(labels), groups)
  Q[cbind(seq_along(labels), labels)] <- 1 - softness + softness / groups
  Q
}

ip_init_kmeans <- function(X, G, max_iter) {
  if (G == 1L) {
    center <- colMeans(X)
    return(list(labels = rep.int(1L, nrow(X)), objective = -sum(sweep(X, 2L, center)^2),
      iterations = 0L, converged = TRUE, empty_repairs = 0L, algorithm = "Lloyd"))
  }
  # Exactly the HSI native single-start Lloyd procedure. Errors remain failed
  # candidates; there is no retry, fallback algorithm, or hidden new seed.
  fit <- stats::kmeans(X, centers = G, nstart = 1L, iter.max = max_iter, algorithm = "Lloyd")
  if (length(fit$cluster) != nrow(X) || anyNA(fit$cluster) ||
      !is.finite(fit$tot.withinss) || any(tabulate(fit$cluster, G) == 0L))
    stop("Lloyd k-means returned invalid or empty initial classes.")
  list(labels = as.integer(fit$cluster), objective = -unname(fit$tot.withinss),
    iterations = as.integer(fit$iter), converged = fit$iter <= max_iter,
    empty_repairs = 0L, algorithm = "Lloyd")
}

# Cache this result once per (mask, group, outer start), sharing its exact tau
# and eta across both DW methods and all kappa pairs. For compact checkpoints,
# cache the labels and metadata and reconstruct via ip_initial_memberships().
ip_make_initial <- function(features, init_group, K, L, seed, softness = .05) {
  begun <- proc.time()[["elapsed"]]
  if (!inherits(features, "ip_init_features")) stop("Use ip_init_features() first.")
  if (!identical(init_group, "GSC-GSC") || is.null(features$representations[[init_group]]))
    stop("Requested initialization was not prepared.")
  K <- ip_init_integer(K, "K", upper = features$n)
  L <- ip_init_integer(L, "L", upper = features$p)
  if (K != features$K || L != features$L) stop("K/L differ from the prepared feature dimensions.")
  axis_seeds <- ip_init_axis_seeds(seed)
  representation <- features$representations[[init_group]]
  warnings <- character()
  run_axis <- function(X, G, axis_seed) {
    start <- proc.time()[["elapsed"]]
    ans <- withCallingHandlers(
      ip_init_with_seed(axis_seed, ip_init_kmeans(X, G, features$controls$km_max_iter)),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    ans$elapsed_sec <- unname(proc.time()[["elapsed"]] - start)
    ans
  }
  row <- run_axis(representation$row, K, axis_seeds[["row"]])
  col <- run_axis(representation$col, L, axis_seeds[["col"]])
  list(tau = ip_initial_memberships(row$labels, K, softness),
    eta = ip_initial_memberships(col$labels, L, softness),
    row_labels = row$labels, col_labels = col$labels,
    seed = as.integer(seed), row_seed = axis_seeds[["row"]], col_seed = axis_seeds[["col"]],
    init_group = init_group, objective = row$objective + col$objective,
    initialization_sec = unname(proc.time()[["elapsed"]] - begun),
    metadata = list(internal_nstart = 1L, init_softness = softness,
      row_seed = axis_seeds[["row"]], col_seed = axis_seeds[["col"]],
      row = row[setdiff(names(row), "labels")], col = col[setdiff(names(col), "labels")],
      warnings = unique(warnings), feature_metadata = features$metadata,
      criterion_name = "negative_spectral_KM_SSE"))
}
