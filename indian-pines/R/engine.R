# Gaussian sigma=1 adapter for unchanged dwLBM 0.1.1 and its observed-entry extension.
# Initial memberships and fixed rooted trees are supplied by the caller.
# This file does not construct graphs, change initialization, or tune an estimator.

engine_default_control <- function() list(max_iter=1000L,min_iter=10L,patience=5L,
  tol=1e-8,numerical_tol=1e-10,prob_floor=0,early_stop=TRUE,
  kappa_X=1,kappa_Z=1,progress_every=0L,sigma_mode="fixed")

engine_require <- masked_require

engine_compile <- function(root, cache_dir = file.path(tempdir(), "dwLBM-indian-pines-rcpp")) {
  masked_compile(file.path(dirname(root), "shared", "masked_engine.cpp"), cache_dir)
}

.engine_control <- function(control,K,L,kappa_X=NULL,kappa_Z=NULL) {
  if(!is.list(control)) stop("control must be a named list.")
  ctl <- utils::modifyList(engine_default_control(),control)
  if(!is.null(kappa_X)) ctl$kappa_X <- kappa_X
  if(!is.null(kappa_Z)) ctl$kappa_Z <- kappa_Z
  ctl <- getFromNamespace(".control","dwLBM")(ctl,K,L)
  if(ctl$sigma_mode!="fixed") stop("Indian Pines protocol fixes sigma=1.")
  ctl
}

.engine_validate_memberships <- function(ans) {
  for(nm in c("tau","eta")) {
    q <- ans[[nm]]
    if(!is.matrix(q)||any(!is.finite(q))||any(q<0)||max(abs(rowSums(q)-1))>1e-8)
      stop("Invalid fitted ",nm," probabilities.")
  }
  if(!is.finite(ans$elbo)||any(!is.finite(ans$theta$mu))||ans$sigma!=1)
    stop("Invalid fitted Gaussian parameters or objective.")
  invisible(TRUE)
}

engine_compact <- function(ans) {
  if(!is.null(ans$tau)) .engine_validate_memberships(ans)
  for(nm in c("tau","eta","logtau","logeta","row_logcounts","col_logcounts")) ans[[nm]] <- NULL
  ans$compact <- TRUE
  ans
}

# Direct extension entry point, including mask=all-ones for reference parity tests.
fit_dw_lbm_masked <- function(Y,K,L,init,method=c("DW-MF-VEM","DW-S-VEM"),
    row_tree,col_tree,family="gaussian",sigma=1,mask=NULL,holdout=NULL,
    control=list(),compact=FALSE) {
  engine_require()
  method <- match.arg(method)
  if (!identical(family, "gaussian") || !is.numeric(sigma) || length(sigma) != 1L ||
      is.na(sigma) || sigma != 1) stop("This protocol requires Gaussian emissions with sigma=1.")
  if (!is.logical(compact) || length(compact) != 1L || is.na(compact))
    stop("compact must be TRUE or FALSE.")
  if (is.null(row_tree) || is.null(col_tree)) stop("Fixed row tree and column chain are required.")
  ctl <- .engine_control(control, K, L)
  ans <- masked_fit(Y, K, L, init, method, row_tree, col_tree, family, ctl, "TC",
                    holdout = holdout, mask = mask, compact = compact)
  ans$numerics_version <- "dwLBM-0.1.1-logdomain-gaussian-observed-entry-v1"
  ans$backend <- "compiled_masked_dwLBM_extension"
  ans$compact <- compact
  if(!compact) .engine_validate_memberships(ans)
  ans
}

# Public adapter: full fits execute the bundled unchanged dwLBM 0.1.1 package.
# Masked fits change only the emission sufficient statistics, scores and constants.
engine_fit <- function(Y,K,L,init,method,row_tree,col_tree,kappa_X=1,kappa_Z=1,
    mask=NULL,control=list(),compact=FALSE) {
  engine_require()
  method <- match.arg(method,c("DW-MF-VEM","DW-S-VEM"))
  if(!is.logical(compact)||length(compact)!=1L||is.na(compact)) stop("compact must be TRUE or FALSE.")
  ctl <- .engine_control(control,K,L,kappa_X,kappa_Z)
  holdout <- masked_holdout(Y,mask)
  if(nrow(holdout)) return(fit_dw_lbm_masked(Y,K,L,init,method,row_tree,col_tree,
    holdout=holdout,control=ctl,compact=compact))
  if(is.null(row_tree)||is.null(col_tree)) stop("Fixed row tree and column chain are required.")
  ans <- dwLBM::fit_dw_lbm(Y,K,L,init,method,row_tree,col_tree,family="gaussian",sigma=1,control=ctl)
  .engine_validate_memberships(ans)
  ans$model <- "TC"; ans$n_observed <- length(Y); ans$n_heldout <- 0L
  ans$backend <- "bundled_dwLBM_0.1.1"; ans$compact <- FALSE
  if(compact) ans <- engine_compact(ans)
  ans
}
