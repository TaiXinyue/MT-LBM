# Observed-entry fitting for the Cora and Indian Pines SHARP studies.
# Each study loads these functions in its own environment.
.masked_native <- new.env(parent = baseenv())

masked_require <- function() {
  for (pkg in c("dwLBM", "Rcpp", "RcppArmadillo", "Matrix")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Required package is missing: ", pkg)
  }
  if (utils::packageVersion("dwLBM") != "0.1.1")
    stop("Install the supplied dwLBM 0.1.1 package before fitting.")
  invisible(TRUE)
}

masked_compile <- function(cpp_file, cache_dir) {
  masked_require()
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(cache_dir)) stop("Cannot create compilation cache: ", cache_dir)
  Rcpp::sourceCpp(normalizePath(cpp_file, mustWork = TRUE), env = .masked_native,
                  cacheDir = normalizePath(cache_dir, mustWork = TRUE))
  invisible(TRUE)
}

masked_holdout <- function(Y, mask = NULL, holdout = NULL) {
  if (!is.null(mask)) {
    if (!is.null(holdout)) stop("Supply mask or holdout, not both.")
    if (inherits(mask, "Matrix")) mask <- as.matrix(mask)
    if (!is.matrix(mask) || !identical(dim(mask), dim(Y)) ||
        (!is.numeric(mask) && !is.logical(mask)) || anyNA(mask) || any(!mask %in% c(0, 1)))
      stop("mask must be a binary observed-entry matrix matching Y.")
    holdout <- which(mask == 0, arr.ind = TRUE)
  }
  if (is.null(holdout)) return(matrix(integer(), 0L, 2L))
  holdout <- as.matrix(holdout)
  if (!is.numeric(holdout) || ncol(holdout) != 2L || any(!is.finite(holdout)) ||
      any(holdout != floor(holdout)) || any(holdout[, 1] < 1 | holdout[, 1] > nrow(Y)) ||
      any(holdout[, 2] < 1 | holdout[, 2] > ncol(Y)))
    stop("holdout must contain valid one-based row/column index pairs.")
  storage.mode(holdout) <- "integer"
  key <- (as.double(holdout[, 2]) - 1) * nrow(Y) + holdout[, 1]
  if (anyDuplicated(key)) stop("Duplicate holdout indices.")
  if (any(tabulate(holdout[, 1], nrow(Y)) >= ncol(Y)) ||
      any(tabulate(holdout[, 2], ncol(Y)) >= nrow(Y)))
    stop("Every row and column must retain at least one observed entry.")
  holdout
}

masked_fit <- function(Y, K, L, init, method, row_tree, col_tree, family, control,
                       model, holdout = NULL, mask = NULL, compact = FALSE) {
  if (!exists("sh_cpp_fit_masked", .masked_native, inherits = FALSE))
    stop("Compile shared/masked_engine.cpp before masked fitting.")
  integer1 <- getFromNamespace(".integer1", "dwLBM")
  K <- integer1(K, "K")
  L <- integer1(L, "L")
  sparse <- inherits(Y, "sparseMatrix")
  if (sparse) {
    Y <- methods::as(methods::as(methods::as(Y, "generalMatrix"), "dMatrix"), "CsparseMatrix")
  } else {
    if (inherits(Y, "Matrix")) Y <- as.matrix(Y)
    if (!is.matrix(Y) || (!is.numeric(Y) && !is.logical(Y))) stop("Y must be a numeric matrix.")
    storage.mode(Y) <- "double"
  }
  if (nrow(Y) < K || ncol(Y) < L) stop("K/L exceed the data dimensions.")
  holdout <- masked_holdout(Y, mask, holdout)
  if (method == "LBM-MF") {
    row_tree <- NULL
    col_tree <- NULL
  }
  tree <- getFromNamespace(".tree", "dwLBM")
  rt <- tree(row_tree, nrow(Y))
  ct <- tree(col_tree, ncol(Y))
  if (!is.list(init) || is.null(init$tau) || is.null(init$eta)) stop("init must contain tau and eta.")
  validate_q <- function(x, size, name) {
    x <- as.matrix(x)
    if (!is.numeric(x) || !identical(dim(x), size) || any(!is.finite(x) | x < 0) ||
        max(abs(rowSums(x) - 1)) > 1e-10) stop("Invalid initial ", name, ".")
    storage.mode(x) <- "double"
    x
  }
  tau <- validate_q(init$tau, c(nrow(Y), K), "tau")
  eta <- validate_q(init$eta, c(ncol(Y), L), "eta")
  begin <- proc.time()[["elapsed"]]
  ans <- .masked_native$sh_cpp_fit_masked(Y, sparse, K, L, method, rt, ct, tau, eta,
                                         family, 1, control, holdout, compact)
  ans$elapsed_sec <- unname(proc.time()[["elapsed"]] - begin)
  ans$trace <- as.data.frame(ans$trace_matrix)
  ans$trace_matrix <- NULL
  names(ans$trace) <- c("iteration", "elbo_before", "elbo_after_M", "elbo_after_row", "elbo",
                        "delta_M", "delta_row", "delta_col", "relative_change", "sigma", "stable_count")
  ans$trace$iteration <- as.integer(ans$trace$iteration)
  ans$trace$stable_count <- as.integer(ans$trace$stable_count)
  dimnames(ans$terminal_components) <- list(c("before", "after"),
    c("emission", "row_prior", "col_prior", "row_entropy", "col_entropy"))
  for (name in c("pi", "omega", "logpi", "logomega"))
    if (!is.null(ans$theta[[name]])) ans$theta[[name]] <- as.numeric(ans$theta[[name]])
  ans$method <- method
  ans$K <- K
  ans$L <- L
  ans$family <- family
  ans$variant <- if (method == "DW-S-VEM") "S" else "MF"
  ans$model <- model
  ans$sigma_mode <- control$sigma_mode
  ans$prob_floor <- control$prob_floor
  ans$kappa_X <- control$kappa_X
  ans$kappa_Z <- control$kappa_Z
  ans$control <- control
  ans$criterion_name <- "observed_entry_variational_criterion"
  class(ans) <- c("dw_lbm_fit", "list")
  ans
}
