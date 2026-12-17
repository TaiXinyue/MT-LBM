# Exact fixed-parameter Gaussian posterior reference for the E-only experiment.
# Adapted from the previously validated exact enumerator; new names avoid collisions.
# This file contains no variational fitting and makes no package modifications.
# Column configurations are enumerated; row labels are summed out by exact
# log-domain tree dynamic programming. Roots are uniform unless explicitly set.

.fg_exact_lse_rows <- function(x) {
  x <- as.matrix(x)
  a <- x[, 1L]
  if (ncol(x) > 1L) for (j in 2L:ncol(x)) a <- pmax(a, x[, j])
  ans <- rep(-Inf, nrow(x))
  ok <- is.finite(a)
  if (any(ok)) ans[ok] <- a[ok] +
    log(rowSums(exp(sweep(x[ok, , drop = FALSE], 1L, a[ok], "-"))))
  ans
}

.fg_exact_lse <- function(x) {
  a <- max(x)
  if (a == -Inf) return(-Inf)
  a + log(sum(exp(x - a)))
}

.fg_exact_tree <- function(tree, size, name) {
  if (is.list(tree) && !is.data.frame(tree)) {
    edges <- tree$edges
    root <- tree$root
  } else {
    edges <- tree
    root <- NULL
  }
  edges <- as.matrix(edges)
  if (!is.numeric(edges) || !identical(dim(edges), c(size - 1L, 2L)) ||
      anyNA(edges) || any(!is.finite(edges)) ||
      any(edges != floor(edges) | edges < 1L | edges > size))
    stop(name, " must contain size-1 directed parent-child edges.")
  storage.mode(edges) <- "integer"
  if (anyDuplicated(edges[, 2L]) || any(edges[, 1L] == edges[, 2L]))
    stop(name, " has a repeated child or a self edge.")
  inferred <- setdiff(seq_len(size), edges[, 2L])
  if (length(inferred) != 1L) stop(name, " does not have one root.")
  if (is.null(root)) root <- inferred
  if (!is.numeric(root) || length(root) != 1L || is.na(root) ||
      root != inferred) stop(name, " has an inconsistent root.")
  root <- as.integer(root)
  children <- split(edges[, 2L], factor(edges[, 1L], levels = seq_len(size)))
  parent <- integer(size)
  parent[edges[, 2L]] <- edges[, 1L]
  edge_index <- integer(size)
  edge_index[edges[, 2L]] <- seq_len(nrow(edges))
  order <- integer(size)
  order[1L] <- root
  seen <- logical(size)
  seen[root] <- TRUE
  front <- 1L
  rear <- 1L
  while (front <= rear) {
    v <- order[front]
    front <- front + 1L
    kids <- children[[v]]
    if (length(kids)) {
      if (any(seen[kids]) || rear + length(kids) > size)
        stop(name, " contains a cycle.")
      order[rear + seq_along(kids)] <- kids
      rear <- rear + length(kids)
      seen[kids] <- TRUE
    }
  }
  if (rear != size) stop(name, " is disconnected.")
  list(edges = edges, root = root, parent = parent, children = children,
       order = order, edge_index = edge_index)
}

.fg_exact_inputs <- function(Y, mu, A, B, row_tree, col_tree, sigma,
                                  row_root_prob, col_root_prob,
                                  logA = NULL, logB = NULL) {
  if (!is.matrix(Y) || !is.numeric(Y) || !length(Y) ||
      anyNA(Y) || any(!is.finite(Y))) stop("Y must be a finite numeric matrix.")
  if (!is.matrix(mu) || !is.numeric(mu) || !length(mu) ||
      anyNA(mu) || any(!is.finite(mu))) stop("mu must be a finite numeric matrix.")
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0)
    stop("sigma must be positive and finite.")
  K <- nrow(mu)
  L <- ncol(mu)
  transition <- function(p, k, name) {
    p <- as.matrix(p)
    if (!is.numeric(p) || !identical(dim(p), c(k, k)) || anyNA(p) ||
        any(!is.finite(p) | p < 0) || max(abs(rowSums(p) - 1)) > 1e-10)
      stop(name, " must be a row-stochastic matrix of the required size.")
    p
  }
  root_prob <- function(p, k, name) {
    if (is.null(p)) p <- rep(1 / k, k)
    if (!is.numeric(p) || length(p) != k || anyNA(p) ||
        any(!is.finite(p) | p < 0) || abs(sum(p) - 1) > 1e-10)
      stop(name, " must be a probability vector of the required length.")
    as.numeric(p)
  }
  log_transition <- function(lp, p, k, name) {
    if (is.null(lp)) return(log(p))
    lp <- as.matrix(lp)
    if (!is.numeric(lp) || !identical(dim(lp), c(k, k)) || anyNA(lp) ||
        any(lp == Inf))
      stop(name, " must contain finite log probabilities or -Inf.")
    normalizers <- .fg_exact_lse_rows(lp)
    if (any(!is.finite(normalizers)) || max(abs(normalizers)) > 1e-8)
      stop(name, " rows must be normalized log probabilities.")
    # Probability-scale consistency allows finite log probabilities to have
    # underflowed to zero in p. The supplied log values remain authoritative.
    if (max(abs(exp(lp) - p)) > 1e-10)
      stop(name, " is inconsistent with its supplied probability matrix.")
    lp
  }
  pa <- transition(A, K, "A")
  pb <- transition(B, L, "B")
  list(Y = Y, mu = mu, A = pa, B = pb,
       logA = log_transition(logA, pa, K, "logA"),
       logB = log_transition(logB, pb, L, "logB"),
       m = nrow(Y), n = ncol(Y), K = K, L = L, sigma = sigma,
       rt = .fg_exact_tree(row_tree, nrow(Y), "row_tree"),
       ct = .fg_exact_tree(col_tree, ncol(Y), "col_tree"),
       pi = root_prob(row_root_prob, K, "row_root_prob"),
       omega = root_prob(col_root_prob, L, "col_root_prob"))
}

.fg_exact_states <- function(size, groups, max_configurations) {
  if (!is.numeric(max_configurations) || length(max_configurations) != 1L ||
      !is.finite(max_configurations) || max_configurations < 1)
    stop("max_configurations must be a positive finite number.")
  if (size * log(groups) > log(max_configurations) + 1e-12)
    stop("Exact enumeration exceeds max_configurations.")
  out <- as.matrix(do.call(expand.grid, c(rep(list(seq_len(groups)), size),
    list(KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))))
  storage.mode(out) <- "integer"
  out
}

.fg_exact_logprior <- function(states, transition, root_prob, tree,
                                   log_transition = NULL) {
  ans <- log(root_prob[states[, tree$root]])
  lt <- if (is.null(log_transition)) log(transition) else log_transition
  if (nrow(tree$edges)) for (e in seq_len(nrow(tree$edges))) {
    edge <- tree$edges[e, ]
    ans <- ans + lt[cbind(states[, edge[1L]], states[, edge[2L]])]
  }
  ans
}

# Optional marginals are integrated over every column configuration, not obtained
# from a variational approximation. All Gaussian and root-prior constants are
# included in loglik. No labels are used; supplied model parameters are neither
# estimated nor altered by this function.
# When supplied, logA/logB are authoritative log-domain transition matrices;
# they preserve states whose probability-scale transition values underflowed.
fg_exact_gaussian <- function(Y, mu, A, B, row_tree, col_tree, sigma = 1,
                                  row_root_prob = NULL, col_root_prob = NULL,
                                  return_marginals = FALSE,
                                  max_configurations = 1000000L,
                                  logA = NULL, logB = NULL) {
  begin <- proc.time()[["elapsed"]]
  used_log_transitions <- c(row = !is.null(logA), column = !is.null(logB))
  d <- .fg_exact_inputs(Y, mu, A, B, row_tree, col_tree, sigma,
                           row_root_prob, col_root_prob, logA, logB)
  if (!is.logical(return_marginals) || length(return_marginals) != 1L ||
      is.na(return_marginals)) stop("return_marginals must be TRUE or FALSE.")
  states <- .fg_exact_states(d$n, d$L, max_configurations)
  Q <- nrow(states)
  logA <- d$logA
  logpz <- .fg_exact_logprior(states, d$B, d$omega, d$ct, d$logB)

  # Center both data and block means by one common constant to reduce
  # cancellation in the expanded Gaussian squared-error calculation.
  origin <- mean(d$mu)
  yy <- (d$Y - origin) / d$sigma
  mm <- (d$mu - origin) / d$sigma
  constant <- -d$n * (log(d$sigma) + 0.5 * log(2 * pi)) -
    0.5 * rowSums(yy * yy)
  up <- lapply(seq_len(d$m), function(i) matrix(0, Q, d$K))
  for (k in seq_len(d$K)) {
    means <- matrix(mm[k, states], nrow = Q, ncol = d$n)
    value <- yy %*% t(means)
    value <- sweep(value, 2L, 0.5 * rowSums(means * means), "-")
    value <- sweep(value, 1L, constant, "+")
    if (any(!is.finite(value))) stop("Nonfinite Gaussian node scores.")
    for (i in seq_len(d$m)) up[[i]][, k] <- value[i, ]
  }
  # Each matrix is indexed by column configuration, then row label.
  for (v in rev(d$rt$order)) {
    if (v == d$rt$root) next
    msg <- matrix(0, Q, d$K)
    for (a in seq_len(d$K))
      msg[, a] <- .fg_exact_lse_rows(sweep(up[[v]], 2L, logA[a, ], "+"))
    parent <- d$rt$parent[v]
    up[[parent]] <- up[[parent]] + msg
  }
  root_scores <- sweep(up[[d$rt$root]], 2L, log(d$pi), "+")
  logpy_z <- .fg_exact_lse_rows(root_scores)
  logweights <- logpz + logpy_z
  ll <- .fg_exact_lse(logweights)
  if (!is.finite(ll)) stop("The exact evidence is nonfinite.")
  ans <- list(loglik = ll, exact_loglik = ll, n_configurations = Q,
              row_root_prob = d$pi, col_root_prob = d$omega,
              log_transition_inputs = used_log_transitions,
              method = "column_enumeration_row_tree_log_sum_product")
  if (return_marginals) {
    weight <- exp(logweights - ll)
    cond_marg <- vector("list", d$m)
    cond_marg[[d$rt$root]] <- exp(sweep(root_scores, 1L, logpy_z, "-"))
    row_marg <- matrix(0, d$m, d$K)
    row_marg[d$rt$root, ] <- colSums(cond_marg[[d$rt$root]] * weight)
    row_pairs <- vector("list", d$m - 1L)
    for (v in d$rt$order[-1L]) {
      parent <- d$rt$parent[v]
      qv <- matrix(0, Q, d$K)
      pair <- matrix(0, d$K, d$K)
      for (a in seq_len(d$K)) {
        sc <- sweep(up[[v]], 2L, logA[a, ], "+")
        cond <- exp(sweep(sc, 1L, .fg_exact_lse_rows(sc), "-"))
        joint <- cond * cond_marg[[parent]][, a]
        qv <- qv + joint
        pair[a, ] <- colSums(joint * weight)
      }
      cond_marg[[v]] <- qv
      row_marg[v, ] <- colSums(qv * weight)
      row_pairs[[d$rt$edge_index[v]]] <- pair
    }
    col_marg <- matrix(0, d$n, d$L)
    for (j in seq_len(d$n)) for (b in seq_len(d$L))
      col_marg[j, b] <- sum(weight[states[, j] == b])
    col_pairs <- lapply(seq_len(nrow(d$ct$edges)), function(e) {
      edge <- d$ct$edges[e, ]
      out <- matrix(0, d$L, d$L)
      for (a in seq_len(d$L)) for (b in seq_len(d$L))
        out[a, b] <- sum(weight[states[, edge[1L]] == a & states[, edge[2L]] == b])
      out
    })
    ans$row_marginals <- row_marg
    ans$col_marginals <- col_marg
    ans$row_edge_marginals <- row_pairs
    ans$col_edge_marginals <- col_pairs
    ans$row_edges <- d$rt$edges
    ans$col_edges <- d$ct$edges
  }
  ans$elapsed_sec <- unname(proc.time()[["elapsed"]] - begin)
  ans
}

# Independent, deliberately simple tiny-case reference. This directly evaluates
# dnorm for each full (x,z) assignment and does not reuse the tree DP or its
# expanded Gaussian scores. The cap prevents accidental production-size calls.
fg_exact_full_enumeration <- function(Y, mu, A, B, row_tree, col_tree,
                                         sigma = 1, row_root_prob = NULL,
                                         col_root_prob = NULL,
                                         max_joint_configurations = 1000000L,
                                         logA = NULL, logB = NULL) {
  d <- .fg_exact_inputs(Y, mu, A, B, row_tree, col_tree, sigma,
                           row_root_prob, col_root_prob, logA, logB)
  if (!is.numeric(max_joint_configurations) || length(max_joint_configurations) != 1L ||
      !is.finite(max_joint_configurations) || max_joint_configurations < 1 ||
      d$m * log(d$K) + d$n * log(d$L) > log(max_joint_configurations) + 1e-12)
    stop("Full enumeration exceeds max_joint_configurations.")
  xs <- .fg_exact_states(d$m, d$K, max_joint_configurations)
  zs <- .fg_exact_states(d$n, d$L, max_joint_configurations)
  nx <- nrow(xs)
  nz <- nrow(zs)
  lp <- matrix(-Inf, nx, nz)
  for (a in seq_len(nx)) for (b in seq_len(nz)) {
    x <- xs[a, ]
    z <- zs[b, ]
    val <- log(d$pi[x[d$rt$root]]) + log(d$omega[z[d$ct$root]])
    if (nrow(d$rt$edges)) for (e in seq_len(nrow(d$rt$edges))) {
      edge <- d$rt$edges[e, ]
      val <- val + d$logA[x[edge[1L]], x[edge[2L]]]
    }
    if (nrow(d$ct$edges)) for (e in seq_len(nrow(d$ct$edges))) {
      edge <- d$ct$edges[e, ]
      val <- val + d$logB[z[edge[1L]], z[edge[2L]]]
    }
    lp[a, b] <- val + sum(stats::dnorm(d$Y, d$mu[x, z, drop = FALSE],
                                      d$sigma, log = TRUE))
  }
  ll <- .fg_exact_lse(as.numeric(lp))
  pxz <- exp(lp - ll)
  px <- rowSums(pxz)
  pz <- colSums(pxz)
  rm <- matrix(0, d$m, d$K)
  cm <- matrix(0, d$n, d$L)
  for (i in seq_len(d$m)) for (k in seq_len(d$K)) rm[i, k] <- sum(px[xs[, i] == k])
  for (j in seq_len(d$n)) for (l in seq_len(d$L)) cm[j, l] <- sum(pz[zs[, j] == l])
  pairs <- function(states, prob, edges, groups) lapply(seq_len(nrow(edges)), function(e) {
    out <- matrix(0, groups, groups)
    for (a in seq_len(groups)) for (b in seq_len(groups))
      out[a, b] <- sum(prob[states[, edges[e, 1L]] == a & states[, edges[e, 2L]] == b])
    out
  })
  list(loglik = ll, exact_loglik = ll, n_joint_configurations = nx * nz,
       row_marginals = rm, col_marginals = cm,
       row_edge_marginals = pairs(xs, px, d$rt$edges, d$K),
       col_edge_marginals = pairs(zs, pz, d$ct$edges, d$L))
}


# Public data-list interfaces. Trees are read only; edge list order is preserved.
fg_exact <- function(data, max_configurations = 1000000L) {
  required <- c("Y", "mu", "A", "B", "row_tree", "col_tree", "sigma",
                "root_row", "root_col")
  if (!is.list(data) || length(setdiff(required, names(data))))
    stop("Exact-reference data are missing required model fields.")
  out <- fg_exact_gaussian(
    Y=data$Y, mu=data$mu, A=data$A, B=data$B,
    row_tree=data$row_tree, col_tree=data$col_tree, sigma=data$sigma,
    row_root_prob=data$root_row, col_root_prob=data$root_col,
    return_marginals=TRUE, max_configurations=max_configurations)
  fg_exact_validate(out)
  out
}

fg_exact_bruteforce <- function(data, max_joint_configurations = 1000000L) {
  out <- fg_exact_full_enumeration(
    Y=data$Y, mu=data$mu, A=data$A, B=data$B,
    row_tree=data$row_tree, col_tree=data$col_tree, sigma=data$sigma,
    row_root_prob=data$root_row, col_root_prob=data$root_col,
    max_joint_configurations=max_joint_configurations)
  out$row_edges <- as.matrix(data$row_tree$edges)
  out$col_edges <- as.matrix(data$col_tree$edges)
  fg_exact_validate(out)
  out
}

fg_exact_validate <- function(exact, tolerance=1e-8) {
  if (!is.finite(exact$loglik)) stop("Exact log evidence is not finite.")
  for (axis in c("row", "col")) {
    q <- exact[[paste0(axis, "_marginals")]]
    edges <- exact[[paste0(axis, "_edges")]]
    pairs <- exact[[paste0(axis, "_edge_marginals")]]
    if (!is.matrix(q) || any(!is.finite(q)) || any(q < -tolerance) ||
        max(abs(rowSums(q)-1)) > tolerance)
      stop("Invalid exact ", axis, " node posterior probabilities.")
    if (length(pairs) != nrow(edges))
      stop("Incorrect number of exact ", axis, " edge posteriors.")
    for (e in seq_len(nrow(edges))) {
      xi <- pairs[[e]]
      if (!is.matrix(xi) || any(!is.finite(xi)) || any(xi < -tolerance) ||
          abs(sum(xi)-1) > tolerance ||
          max(abs(rowSums(xi)-q[edges[e,1L],])) > tolerance ||
          max(abs(colSums(xi)-q[edges[e,2L],])) > tolerance)
        stop("Exact ", axis, " edge posterior is inconsistent with its nodes.")
    }
  }
  invisible(TRUE)
}


# Tiny exact-reference and production-size checks

# Checks for the large fixed-parameter experiment. No production outputs are read
# or changed. Exact enumeration is confined to a tiny 3 x 2 validation problem.
lk_checks <- function(root, out) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  fg_load_engine(root)
  count<-0L
  check<-function(ok,message){
    count<<-count+1L
    if(!isTRUE(ok))stop('LARGE FIXED-KL CHECK FAILED: ',message)
  }
  check_fit<-function(f,d,before) {
    check(identical(before,fg_hash(d)),'input data and true parameters unchanged')
    check(isTRUE(f$fixed_parameters)&&identical(as.integer(f$m_steps),0L),
          'fixed parameters and zero M steps')
    check(is.finite(f$elbo)&&all(is.finite(f$tau))&&all(is.finite(f$eta)),
          'finite objective and probabilities')
    check(max(abs(rowSums(f$tau)-1))<1e-10&&max(abs(rowSums(f$eta)-1))<1e-10,
          'normalized node probabilities')
    check(isTRUE(f$converged),'check inference converges within the configured budget')
    tt<-f$trace
    threshold<-1e-10*(1+pmax(abs(tt$elbo_before),abs(tt$elbo_after_row),abs(tt$elbo)))
    check(all(tt$delta_row>=-threshold)&&all(tt$delta_col>=-threshold),
          'coordinate objective monotonicity')
    check(abs(sum(f$components)-f$elbo)<1e-10*(1+abs(f$elbo)),
          'objective equals the sum of its components')
  }

  # Load the exact calculator into a local namespace only. Large production
  # workflows do not load it and never enumerate the large label space.
  cfg<-lk_defaults(100L)
  tiny<-list(Y=matrix(c(-.7,.2,.8,1.1,-.4,.5),3,2),
    mu=matrix(c(-1,.3,.5,1.2),2),A=matrix(c(.8,.3,.2,.7),2),
    B=matrix(c(.7,.1,.3,.9),2),sigma=1,row_tree=fg_tree_format(make_tree(3L)),col_tree=fg_tree_format(make_tree(2L)),
    root_row=c(.7,.3),root_col=c(.4,.6))
  initial<-list(tau=matrix(c(.8,.4,.2,.2,.6,.8),3,2),
                eta=matrix(c(.6,.2,.4,.8),2,2))
  ex<-fg_exact(tiny);brute<-fg_exact_bruteforce(tiny)
  check(abs(ex$loglik-brute$loglik)<1e-10,'tiny tree recursion versus full enumeration')
  states_X<-as.matrix(expand.grid(1:2,1:2,1:2))
  states_Z<-as.matrix(expand.grid(1:2,1:2))
  factor_probability<-function(f,tree,states,axis) {
    q<-if(axis=='row')f$tau else f$eta
    edges<-f[[paste0(axis,'_edges')]]
    value<-q[tree$root,states[tree$root]]
    for(e in seq_len(nrow(tree$edges))) {
      u<-tree$edges[e,1L];v<-tree$edges[e,2L]
      if(q[u,states[u]]==0)return(0)
      value<-value*edges[[e]][states[u],states[v]]/q[u,states[u]]
    }
    value
  }
  fits<-list();direct_kl<-numeric()
  for(method in c('DW-MF-VEM','DW-S-VEM')) {
    before<-fg_hash(tiny)
    f<-fg_fit_fixed(tiny,initial,method,cfg);check_fit(f,tiny,before)
    probs<-kls<-numeric()
    for(i in seq_len(nrow(states_X)))for(j in seq_len(nrow(states_Z))) {
      x<-states_X[i,];z<-states_Z[j,]
      q<-factor_probability(f,tiny$row_tree,x,'row')*
         factor_probability(f,tiny$col_tree,z,'col')
      lp<-log(tiny$root_row[x[1L]])+log(tiny$root_col[z[1L]])+
        sum(log(tiny$A[cbind(x[tiny$row_tree$edges[,1L]],x[tiny$row_tree$edges[,2L]])]))+
        sum(log(tiny$B[cbind(z[tiny$col_tree$edges[,1L]],z[tiny$col_tree$edges[,2L]])]))+
        sum(dnorm(tiny$Y,tiny$mu[x,z,drop=FALSE],tiny$sigma,log=TRUE))
      probs<-c(probs,q)
      if(q>0)kls<-c(kls,q*(log(q)-lp+ex$loglik))
    }
    check(abs(sum(probs)-1)<1e-10,'tiny full variational distribution normalization')
    check(abs(sum(kls)-(ex$loglik-f$elbo))<1e-10,'direct tiny KL equals exact gap')
    fits[[method]]<-f;direct_kl[method]<-sum(kls)
  }
  delta<-fits[['DW-S-VEM']]$elbo-fits[['DW-MF-VEM']]$elbo
  check(abs((direct_kl['DW-MF-VEM']-direct_kl['DW-S-VEM'])-delta)<1e-10,
        'direct KL difference equals S minus MF ELBO')
  check(abs(fits[['DW-S-VEM']]$initial_elbo-fits[['DW-MF-VEM']]$initial_elbo)<1e-10,
        'shared initial q has the same objective')
  mf<-fits[['DW-MF-VEM']]
  warm<-fg_fit_fixed(tiny,list(tau=mf$tau,eta=mf$eta),'DW-S-VEM',cfg)
  check(abs(warm$initial_elbo-mf$elbo)<1e-10,'warm S embeds the MF distribution')
  check(warm$elbo>=mf$elbo-1e-10,'warm S preserves or improves the common objective')

  # Actual requested matrix sizes: one shared initialization per condition.
  # The independent-prior condition is a negative control, not a requirement
  # that S must win a dependent-prior optimization run.
  rows<-list()
  for(m in c(100L,200L,400L))for(control in c(FALSE,TRUE)) {
    cfg<-lk_defaults(m)
    p<-if(control)1/3 else .6;r<-if(control).2 else .5
    ip<-if(control)1L else 2L;ir<-if(control)1L else 2L
    d<-fg_generate(cfg,p,r,fg_seed(cfg,ip,ir,1L))
    raw<-fg_initial(d$Y,cfg,fg_seed(cfg,ip,ir,1L,1L))
    initial<-fg_align_initial(d,raw)
    check(identical(dim(d$Y),c(m,m)),'requested balanced production dimensions')
    check(length(initial$alignment$candidate_elbos)==36L,'36 initial label permutations')
    check(initial$alignment$initial_elbo>=fg_initial_elbo(d,raw)-1e-8,
          'shared alignment does not reduce the initial objective')
    result<-list();before<-fg_hash(d)
    for(method in c('DW-MF-VEM','DW-S-VEM')) {
      cat(sprintf('CHECK: %d x %d; p=%g, r=%g; %s E-only\n',m,m,p,r,method))
      a<-fg_capture(fg_fit_fixed(d,initial,method,cfg))
      if(!isTRUE(a$success))stop('Check inference failed: ',a$error)
      f<-a$value;check_fit(f,d,before)
      metrics<-fg_metrics(d$x,d$z,f)
      selected<-c('ARI_row','ARI_col','CARI','ARI_row_marginal','ARI_col_marginal','CARI_marginal')
      check(all(is.finite(unlist(metrics[selected]))),'finite production clustering measures')
      result[[method]]<-f
      rows[[length(rows)+1L]]<-data.frame(m=m,n=m,p=p,r=r,method=method,
        negative_control=control,elbo=f$elbo,iterations=f$iterations,converged=f$converged,
        m_steps=f$m_steps,initial_elbo=f$initial_elbo,elapsed_sec=a$elapsed_sec,
        ARI_row=metrics[['ARI_row']],ARI_col=metrics[['ARI_col']],CARI=metrics[['CARI']],
        stringsAsFactors=FALSE)
    }
    a<-result[['DW-MF-VEM']];b<-result[['DW-S-VEM']]
    check(abs(a$initial_elbo-b$initial_elbo)<1e-9*(1+abs(a$initial_elbo)),
          'production methods share exactly the same initial objective')
    if(control) {
      check(abs(a$elbo-b$elbo)<1e-8*(1+max(abs(a$elbo),abs(b$elbo))),
            'independent-prior production ELBO equality')
      check(max(abs(a$tau-b$tau))<1e-7,'independent-prior production row marginal equality')
      check(max(abs(a$eta-b$eta))<1e-7,'independent-prior production column marginal equality')
    }
  }
  utils::write.csv(do.call(rbind,rows),file.path(out,'check_fits.csv'),row.names=FALSE)
  writeLines(c(paste(count,'checks passed.'),
    'Exact enumeration was performed only on the tiny 3 x 2 validation problem.',
    'The 100 x 100, 200 x 200 and 400 x 400 smoke checks use no exact evidence.',
    'These checks do not run the full 100-repetition experiment.',
    'No production simulation outputs were changed.',paste('Date:',Sys.time())),
    file.path(out,'CHECKS_PASSED.txt'))
  cat(count,'large fixed-parameter, KL-identity and shared-initialization checks passed.\n')
  invisible(count)
}
