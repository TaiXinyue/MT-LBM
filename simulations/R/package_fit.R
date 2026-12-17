# Map simulation controls and the supplied label starts to dwLBM 0.1.1.
fit_vem <- local({
  package_defaults <- NULL
  function(Y, M, N, model = "TT", variant = "MF", row_tree = NULL,
           col_tree = NULL, init, family = "gaussian", sigma = 1, control = list()) {
    if (is.null(package_defaults)) {
      check_dependencies()
      package_defaults <<- dwLBM::default_fit_control()
    }
    if (!(model %in% c("LBM", "TT")) || !(variant %in% c("MF", "S")) ||
        (model == "LBM" && variant != "MF"))
      stop("Invalid simulation model or variational family.")
    if (model == "TT" && (is.null(row_tree) || is.null(col_tree)))
      stop("The tree simulation fit requires both rooted trees.")
    if (anyNA(Y))
      stop("dwLBM 0.1.1 requires complete observations for full VEM fits.")

    # Seeds, number of starts, KM parameters are used by
    # the caller. Only optimizer controls belong in the package call.
    settings <- utils::modifyList(default_fit_control(), control)
    ctl <- settings[intersect(names(settings), names(package_defaults))]
    ctl$sigma_mode <- "fixed"
    ctl$prob_floor <- 0

    # The simulation clips Gaussian means, whereas dwLBM accepts only
    # unbounded Gaussian means. With all observations inside the bounds,
    # every nonempty block's weighted mean is inside them at every iteration.
    if (family == "gaussian") {
      limits <- ctl$mean_bounds$gaussian
      if (min(Y) < limits[1L] || max(Y) > limits[2L])
        stop("The data exceed the simulation's Gaussian mean bounds. ",
             "dwLBM 0.1.1 cannot enforce those bounds during fitting.")
    }
    ctl$mean_bounds$gaussian <- package_defaults$mean_bounds$gaussian

    # All published starts have positive mass in every class. For a wholly
    # empty initial class the legacy fit uses the midpoint of the mean bounds
    # and dwLBM uses the overall mean in the Gaussian and Bernoulli families.
    if (family != "poisson" &&
        (any(colSums(init$tau) == 0) || any(colSums(init$eta) == 0)) &&
        mean(Y) != mean(settings$mean_bounds[[family]]))
      stop("The initial empty class has a different block-mean fallback in dwLBM.")

    fit <- dwLBM::fit_vem(Y = Y, M = M, N = N, model = model, variant = variant,
                          row_tree = row_tree, col_tree = col_tree, init = init,
                          family = family, sigma = sigma, control = ctl)
    # The original evaluators use marginal modes (z/w) and the input tree
    # objects, including their topology metadata. dwLBM also returns z_map/w_map.
    tree_fit <- model == "TT"
    fit$tree <- if (tree_fit) row_tree else NULL
    fit$col_tree <- if (tree_fit) col_tree else NULL
    fit$policy <- if (tree_fit) "fixed_uniform" else "iid_mixing"
    if (tree_fit) {
      theta <- fit$theta
      fit$stationary_residual <- max(abs(theta$pi %*% theta$A - theta$pi),
                                     abs(theta$omega %*% theta$C - theta$omega))
    } else {
      fit$theta$A <- NULL
      fit$theta$C <- NULL
      fit$kappa_X <- NA_real_
      fit$kappa_Z <- NA_real_
      fit$stationary_residual <- NA_real_
    }
    # The legacy trace compares completed iterations; it has no predecessor
    # for row one. Preserve the package's initialization diagnostic separately.
    fit$initial_criterion <- fit$trace$elbo_before[1L]
    fit$trace$elbo_before[1L] <- NA_real_
    fit$trace$elbo_after_E <- fit$trace$elbo
    fit
  }
})
