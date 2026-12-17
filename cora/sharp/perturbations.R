# Generate entry masks and initialize each masked fit from its observed entries.
sh_init_prepare <- function(Y, observed, adjacency) {
  tick <- unname(proc.time()[["elapsed"]])
  if(length(dim(Y)) != 2L || any(dim(Y) < 2L)) stop("Y must be a matrix with at least two rows and columns.")
  if(!identical(dim(Y), dim(observed))) stop("Y and observed must have identical dimensions.")
  observed <- as.matrix(observed)
  if(anyNA(observed) || !all(observed %in% c(FALSE, TRUE)))
    stop("observed must contain only FALSE/TRUE or 0/1.")
  observed <- observed != 0
  if(any(rowSums(observed) == 0L) || any(colSums(observed) == 0L))
    stop("Initialization requires at least one observed entry in every row and column.")

  X <- as.matrix(Y)
  storage.mode(X) <- "double"
  # Mask first: held-out values (including NA/NaN/Inf) must not affect a feature.
  X[!observed] <- 0
  if(any(!is.finite(X[observed])) || any(!X[observed] %in% c(0, 1)))
    stop("Observed Cora entries must be finite and binary.")
  n_observed <- colSums(observed)
  n_positive <- colSums(X)
  row_positive <- rowSums(X)
  fill_probability <- (n_positive + 0.5) / (n_observed + 1)
  if(any(!observed)) {
    missing <- which(!observed, arr.ind=TRUE)
    X[missing] <- fill_probability[missing[, 2L]]
  }
  # The original all-observed feature is exactly Y; no smoothing is applied to
  # observed entries. The positive pseudo-count is a fixed init-only rule for
  # words with no observed positive, not a prior on emission block parameters.
  X <- Matrix::Matrix(X, sparse=TRUE)
  A <- Matrix::Matrix(1 * adjacency, sparse=TRUE)
  if(!identical(dim(A), c(nrow(X), nrow(X)))) stop("Citation adjacency dimensions do not match Y.")
  if(any(!is.finite(A@x)) || any(A@x < 0)) stop("Citation adjacency must be finite and nonnegative.")
  degree <- as.numeric(Matrix::rowSums(A))
  inverse_degree <- numeric(length(degree))
  inverse_degree[degree > 0] <- 1 / degree[degree > 0]
  P <- Matrix::Diagonal(x=inverse_degree) %*% A
  H <- X + P %*% X
  list(
    row_features=H,
    col_features=Matrix::t(X),
    training_fill=X,
    preparation_sec=unname(proc.time()[["elapsed"]]) - tick,
    metadata=list(
      schema="cora-sharp-training-only-gskm-skm-v1",
      initialization="Graph-SKM-SKM",
      graph_smoothing="H = X_fill + diag(1/degree) A X_fill; isolated H=X_fill",
      imputation="Missing entries only: (observed column positives + 0.5)/(observed column count + 1)",
      internal_nstart=1L,
      rows=nrow(X), columns=ncol(X), observed_entries=sum(observed),
      missing_entries=sum(!observed),
      training_column_counts=n_observed,
      training_column_positives=n_positive,
      initialization_fill_probability=fill_probability,
      columns_without_observed_positive=which(n_positive == 0),
      rows_without_observed_positive=which(row_positive == 0)
    )
  )
}

sh_init_pair <- function(prepared, K, L, row_seed, col_seed, cfg=list()) {
  if(!is.list(prepared) || is.null(prepared$row_features) || is.null(prepared$col_features))
    stop("prepared must be returned by sh_init_prepare().")
  value <- function(name, default) if(is.null(cfg[[name]])) default else cfg[[name]]
  softness <- value("init_softness", 0.05)
  max_iter <- value("skm_max_iter", 200L)
  tol <- value("skm_tol", 1e-6)
  if(length(softness) != 1L || !is.finite(softness) || softness < 0 || softness >= 1)
    stop("init_softness must be in [0,1).")
  if(!is.null(cfg$init_nstart) && !identical(as.integer(cfg$init_nstart), 1L))
    stop("Each complete candidate must use exactly one internal SKM start.")
  for(seed in list(row_seed, col_seed)) if(length(seed) != 1L || !is.finite(seed) ||
      seed < 1 || seed > .Machine$integer.max || seed != floor(seed)) stop("Invalid initialization seed.")
  if(length(K) != 1L || length(L) != 1L || any(!is.finite(c(K,L))) ||
      any(c(K,L) != floor(c(K,L))) || K < 1 || L < 1 ||
      K > nrow(prepared$row_features) || L > nrow(prepared$col_features))
    stop("Invalid K or L for initialization.")
  if(length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1 || max_iter != floor(max_iter) ||
      length(tol) != 1L || !is.finite(tol) || tol < 0) stop("Invalid SKM stopping controls.")

  row <- capture_task(with_seed(as.integer(row_seed),
    spherical_kmeans(prepared$row_features, as.integer(K), nstart=1L,
                     max_iter=as.integer(max_iter), tol=tol)))
  col <- capture_task(with_seed(as.integer(col_seed),
    spherical_kmeans(prepared$col_features, as.integer(L), nstart=1L,
                     max_iter=as.integer(max_iter), tol=tol)))
  if(is.null(row$value) || is.null(col$value))
    stop("Initialization failed: ", row$error, "; ", col$error)
  z <- row$value$z
  w <- col$value$z
  if(length(unique(z)) != K || length(unique(w)) != L) stop("Initial partition has empty classes.")
  tau <- (1-softness) * one_hot(z, K) + softness / K
  eta <- (1-softness) * one_hot(w, L) + softness / L
  list(tau=tau, eta=eta, z=z, w=w, id=object_id(list(tau,eta)),
       row_seed=as.integer(row_seed), col_seed=as.integer(col_seed),
       initialization_sec=row$seconds + col$seconds,
       preparation_sec=prepared$preparation_sec,
       objective=row$value$objective + col$value$objective,
       row_objective=row$value$objective, col_objective=col$value$objective,
       warnings=paste(Filter(nzchar, c(row$warnings, col$warnings)), collapse=" | "),
       row_details=row$value, col_details=col$value)
}

# Generate common fixed-tree masks.
sh_integer <- function(x, name, minimum=1L, maximum=.Machine$integer.max) {
  if(length(x)!=1L || is.na(x) || !is.finite(x) || x!=floor(x) ||
     x<minimum || x>maximum) stop(name, " must be one integer in [",minimum,", ",maximum,"].")
  as.integer(x)
}

sh_with_seed <- function(seed, fun) {
  seed <- sh_integer(seed, "seed")
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if(had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
      rm(".Random.seed",envir=.GlobalEnv)
  },add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(seed)
  fun()
}

sh_mask_diagnostics <- function(observed,index=NA_integer_,seed=NA_integer_,attempts=NA_integer_) {
  if(!is.matrix(observed) || !is.logical(observed) || anyNA(observed))
    stop("observed must be a logical matrix with TRUE for training entries.")
  tr <- rowSums(observed); tc <- colSums(observed)
  vr <- ncol(observed)-tr; vc <- nrow(observed)-tc
  data.frame(perturbation=as.integer(index),mask_seed=as.integer(seed),attempts=as.integer(attempts),
    training_entries=sum(tr),masked_entries=sum(vr),
    min_training_per_row=min(tr),max_training_per_row=max(tr),
    min_training_per_column=min(tc),max_training_per_column=max(tc),
    min_masked_per_row=min(vr),max_masked_per_row=max(vr),
    min_masked_per_column=min(vc),max_masked_per_column=max(vc),
    no_all_missing_row=all(tr>0),no_all_missing_column=all(tc>0),
    every_row_perturbed=all(vr>0),every_column_perturbed=all(vc>0),
    stringsAsFactors=FALSE)
}

sh_make_masks <- function(m,n,B=30L,missing_fraction=0.2,seed=20261110L,max_attempts=100L) {
  m<-sh_integer(m,"m",2L);n<-sh_integer(n,"n",2L)
  B<-sh_integer(B,"B",2L);seed<-sh_integer(seed,"seed")
  max_attempts<-sh_integer(max_attempts,"max_attempts")
  if(length(missing_fraction)!=1L || !is.finite(missing_fraction) ||
     missing_fraction<=0 || missing_fraction>=1)
    stop("missing_fraction must lie strictly between zero and one.")
  low <- floor(n*missing_fraction)
  total_missing <- round(as.double(m)*n*missing_fraction)
  extra <- as.integer(total_missing-as.double(m)*low)
  high <- low+as.integer(extra>0L)
  if(low<1L || high>=n || extra<0L || extra>=m)
    stop("Row-balanced masking must leave both observed and held-out entries in every row.")
  # Each perturbation has its own independent reproducible stream. No Y values
  # are accepted by this interface, so mask acceptance cannot depend on Y or truth.
  seeds <- sh_with_seed(seed,function() sample.int(.Machine$integer.max,B,replace=FALSE))
  masks <- vector("list",B); diagnostics <- vector("list",B)
  for(b in seq_len(B)) {
    ans <- sh_with_seed(seeds[b],function() {
      for(attempt in seq_len(max_attempts)) {
        missing_per_row <- rep.int(as.integer(low),m)
        if(extra>0L) {
          extra_rows <- sample.int(m,extra,replace=FALSE)
          missing_per_row[extra_rows] <- missing_per_row[extra_rows]+1L
        }
        observed <- matrix(TRUE,m,n)
        for(i in seq_len(m))
          observed[i,sample.int(n,missing_per_row[i],replace=FALSE)] <- FALSE
        dg <- sh_mask_diagnostics(observed,b,seeds[b],attempt)
        if(dg$no_all_missing_row && dg$no_all_missing_column &&
           dg$every_row_perturbed && dg$every_column_perturbed)
          return(list(mask=observed,diagnostics=dg))
      }
      stop("Unable to generate a legal mask for perturbation ",b,
           " within ",max_attempts," attempts.")
    })
    masks[[b]] <- ans$mask;diagnostics[[b]] <- ans$diagnostics
  }
  list(schema="cora-sharp30-row-balanced-masks-v1",masks=masks,
    diagnostics=do.call(rbind,diagnostics),mask_seeds=as.integer(seeds),
    settings=list(m=m,n=n,B=B,missing_fraction=missing_fraction,seed=seed,
      max_attempts=max_attempts,missing_per_row_low=as.integer(low),
      rows_with_extra_missing=extra,total_missing=total_missing,
      RNGkind=c("Mersenne-Twister","Inversion","Rejection")))
}

sh_pack_masks <- function(x) {
  dims <- dim(x$masks[[1]])
  packed <- lapply(x$masks,function(O) {
    bits <- as.raw(as.vector(O)); pad <- (-length(bits)) %% 8L
    packBits(c(bits,rep(as.raw(0),pad)),type="raw")
  })
  list(dim=dims,packed=packed,diagnostics=x$diagnostics,mask_seeds=x$mask_seeds,settings=x$settings)
}

sh_unpack_mask <- function(x,b) {
  if(b<1L||b>length(x$packed)) stop("Invalid perturbation index.")
  matrix(as.logical(rawToBits(x$packed[[b]])[seq_len(prod(x$dim))]),x$dim[1],x$dim[2])
}

sh_get_masks <- function(d,cfg,out) {
  generation <- list(m=nrow(d$Y),n=ncol(d$Y),B=cfg$n_resamples,
    missing_fraction=cfg$missing_fraction,seed=seed_key(cfg$seed,"Cora","SHARP30-entry-mask-v1"))
  path <- file.path(out,"masks.rds")
  old <- read_checkpoint(path)
  if(!is.null(old)) {
    if(!identical(old$generation,generation)) stop("Saved masks use different settings; choose a new output_dir.")
    x <- old
  } else {
    if(cfg$mode=="collect") stop("No saved masks in ",out)
    message("Generating ",cfg$n_resamples," shared entry masks (approximately 20% missing).")
    raw_masks <- do.call(sh_make_masks,generation)
    x <- sh_pack_masks(raw_masks);rm(raw_masks);gc(FALSE)
    x$generation <- generation
  }
  actual <- object_id(list(x$dim,x$packed))
  if(!is.null(x$id)&&!identical(x$id,actual)) stop("Mask content checksum mismatch.")
  x$id <- actual
  # Additional diagnostics inspect Y only AFTER mask generation; no Y-dependent rejection.
  if(!"training_rows_without_positive" %in% names(x$diagnostics)) {
    for(b in seq_len(cfg$n_resamples)) {
      O <- sh_unpack_mask(x,b);pos <- as.matrix(d$Y);pos[!O] <- 0
      x$diagnostics$training_rows_without_positive[b] <- sum(rowSums(pos)==0)
      x$diagnostics$training_columns_without_positive[b] <- sum(colSums(pos)==0)
      vals <- as.numeric(d$Y[which(!O,arr.ind=TRUE)])
      x$diagnostics$masked_ones[b] <- sum(vals==1)
      x$diagnostics$masked_zeros[b] <- sum(vals==0)
    }
  }
  x
}

sh_get_initials <- function(d,O,index,phase,cfg,out,manifest_id) {
  folder <- file.path(out,"initials",sprintf("%s_%02d",phase,index))
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  S <- cfg$n_starts
  ans <- vector("list",S); prepared <- NULL
  spec <- list(manifest=manifest_id,phase=phase,index=index)
  for(s in seq_len(S)) {
    path <- file.path(folder,paste0("s",s,".rds"))
    old <- if(cfg$resume)read_checkpoint(path)else NULL
    if(!is.null(old)&&!identical(old$spec,spec)) stop("Initial cache mismatch.")
    if(!is.null(old)&&(!cfg$retry_failed||!is.null(old$cap$value))) {ans[[s]]<-old$cap;next}
    if(is.null(prepared)) {
      prepared <- sh_init_prepare(d$Y,O,d$A)
      atomic_rds(c(prepared$metadata,list(preparation_sec=prepared$preparation_sec)),
                 file.path(folder,"training_feature_metadata.rds"))
    }
    space <- "SHARP30-entry-stability-v1"
    rs <- seed_key(cfg$seed,"Cora",1L,"row","Graph-SKM",7L,index,s,space)
    cs <- seed_key(cfg$seed,"Cora",1L,"col","SKM",6L,index,s,space)
    cap <- capture_task(sh_init_pair(prepared,7L,6L,rs,cs,cfg))
    atomic_rds(list(spec=spec,cap=cap),path);ans[[s]]<-cap
  }
  ans
}
