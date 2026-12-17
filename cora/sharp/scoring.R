# SHARP stability scoring for DW-MF-VEM and DW-S-VEM.
# All complete sets of valid partitions are scored. Eligibility uses computational
# completeness and convergence, never exact occupied group counts. Undefined
# mathematical scores remain unavailable with an explicit reason.
# The z score follows Bodinier et al. (2023), Bioinformatics 39(11), btad635,
# https://doi.org/10.1093/bioinformatics/btad635 . Entry masking and DW fitting
# are this experiment's adaptation; auxiliary consensus clusters are not the
# final fitted DW partition. Optional sharp::ConsensusScore verifies the formula.

sh_adjusted_rand <- function(x,y) {
  if(length(x)!=length(y) || length(x)<2L || anyNA(x) || anyNA(y))
    stop("ARI requires two complete label vectors of equal length >=2.")
  tab <- table(x,y);choose_two <- function(z) z*(z-1)/2
  n_pairs <- choose_two(length(x))
  together <- sum(choose_two(tab))
  a <- sum(choose_two(rowSums(tab)));b <- sum(choose_two(colSums(tab)))
  expected <- a*b/n_pairs
  denominator <- (a+b)/2-expected
  if(abs(denominator)<=.Machine$double.eps*max(1,n_pairs)) {
    # Identical constant or singleton partitions have ARI one by convention.
    return(if(together==a && together==b) 1 else 0)
  }
  (together-expected)/denominator
}

sh_score_components <- function(prop,H,theta) {
  # Only unique off-diagonal pairs should be supplied. This validation rejects
  # undefined scores instead of turning a degenerate partition into +Inf.
  if(!length(prop) || !is.numeric(prop) || any(!is.finite(prop)) ||
     any(prop<0 | prop>1)) stop("prop must contain finite proportions in [0,1].")
  if(length(H)==1L) H <- rep(H,length(prop))
  if(length(H)!=length(prop) || any(!is.finite(H)) || any(H<=0) || any(H!=floor(H)))
    stop("H must contain positive integer co-sampling counts for every pair.")
  if(length(theta)!=length(prop) || anyNA(theta) || !all(theta%in%c(0,1)))
    stop("theta must give the binary consensus co-membership of every pair.")
  theta <- as.logical(theta)
  Nw <- sum(H[theta]);Nb <- sum(H[!theta])
  if(Nw<=0 || Nb<=0) stop("Undefined SHARP score: both within- and between-group pairs are required.")
  Xw <- sum(H[theta]*prop[theta]);Xb <- sum(H[!theta]*prop[!theta])
  pw <- Xw/Nw;pb <- Xb/Nb;p0 <- (Xw+Xb)/(Nw+Nb)
  variance <- p0*(1-p0)*(1/Nw+1/Nb)
  if(!is.finite(variance) || variance<=0)
    stop("Undefined SHARP score: pooled co-membership variance is zero or nonfinite.")
  score <- (pw-pb)/sqrt(variance)
  if(!is.finite(score)) stop("Nonfinite SHARP score.")
  list(score=score,p_within=pw,p_between=pb,p0=p0,Nw=Nw,Nb=Nb,
       Xw=Xw,Xb=Xb,denominator=sqrt(variance),
       within_pairs=sum(theta),between_pairs=sum(!theta))
}


sh_consensus <- function(labels,groups,linkage="average",verify_sharp=TRUE,return_matrix=TRUE) {
  if(!is.matrix(labels) || !is.numeric(labels) || any(!is.finite(labels)) ||
     any(labels<=0) || any(labels!=floor(labels)))
    stop("labels must be a complete positive-integer matrix: nodes by perturbations.")
  N <- nrow(labels); B <- ncol(labels)
  if(N<3L || B<2L) stop("Consensus scoring requires at least 3 nodes and 2 perturbations.")
  groups <- sh_integer(groups,"groups",2L,N-1L)
  if(!identical(linkage,"average"))
    stop("This prespecified experiment uses average linkage only.")
  if(length(verify_sharp)!=1L || is.na(verify_sharp) || !is.logical(verify_sharp) ||
     length(return_matrix)!=1L || is.na(return_matrix) || !is.logical(return_matrix))
    stop("verify_sharp and return_matrix must each be one logical value.")
  used_groups <- vapply(seq_len(B),function(b)length(unique(labels[,b])),integer(1))
  # Both scoring and selection permit fewer occupied hard groups. Occupancy is diagnostic only.
  if(any(labels>groups)) stop("Labels exceed the prescribed group range.")
  size_table <- t(vapply(seq_len(B),function(b) {
    size <- tabulate(as.integer(labels[,b]),nbins=groups)
    p <- size[size>0L]/N
    c(min_group_size=min(size),max_group_size=max(size),
      min_group_fraction=min(size)/N,max_group_fraction=max(size)/N,
      group_entropy=-sum(p*log(p)))
  },numeric(5)))
  counts <- matrix(0L,N,N)
  for(b in seq_len(B)) {
    groups_b <- split(seq_len(N),labels[,b])
    for(nodes in groups_b)
      counts[nodes,nodes] <- counts[nodes,nodes,drop=FALSE]+1L
  }
  Gamma <- counts/B
  rm(counts)
  diag(Gamma) <- 1
  distance <- 1-Gamma;diag(distance)<-0
  hc <- stats::hclust(stats::as.dist(distance),method=linkage)
  consensus_labels <- as.integer(stats::cutree(hc,k=groups))
  rm(distance)
  upper <- upper.tri(Gamma,diag=FALSE)
  prop <- Gamma[upper]
  theta <- outer(consensus_labels,consensus_labels,"==")[upper]
  pieces <- sh_score_components(prop,as.numeric(B),theta)
  sharp_installed <- requireNamespace("sharp",quietly=TRUE)
  sharp_version <- if(sharp_installed)as.character(utils::packageVersion("sharp"))else NA_character_
  sharp_value <- NA_real_;sharp_verified <- FALSE
  if(verify_sharp && sharp_installed) {
    # The package's argument K means pairwise co-sampling counts, NOT groups.
    sharp_value <- as.numeric(sharp::ConsensusScore(prop=prop,
      K=rep.int(as.numeric(B),length(prop)),theta=as.integer(theta)))
    if(length(sharp_value)!=1L || !is.finite(sharp_value) ||
       abs(sharp_value-pieces$score)>1e-10*max(1,abs(pieces$score)))
      stop("Installed sharp::ConsensusScore disagrees with the documented z-statistic formula.")
    sharp_verified <- TRUE
  }
  pair_grid <- utils::combn(seq_len(B),2L)
  pair_ARI <- vapply(seq_len(ncol(pair_grid)),function(k)
    sh_adjusted_rand(labels[,pair_grid[1L,k]],labels[,pair_grid[2L,k]]),numeric(1))
  # Final model output remains the DW partition; consensus labels are auxiliary.
  c(pieces,list(n_nodes=N,n_resamples=B,groups=groups,linkage=linkage,
    consensus_labels=consensus_labels,
    consensus_matrix=if(return_matrix)Gamma else NULL,
    mean_pairwise_ARI=mean(pair_ARI),SD_pairwise_ARI=stats::sd(pair_ARI),
    min_pairwise_ARI=min(pair_ARI),max_pairwise_ARI=max(pair_ARI),
    n_pairwise_comparisons=length(pair_ARI),
    pairwise_ARI=data.frame(perturbation1=pair_grid[1L,],perturbation2=pair_grid[2L,],ARI=pair_ARI),
    partition_diagnostics=data.frame(perturbation=seq_len(B),used_groups=used_groups,size_table),
    minimum_group_size=min(size_table[,"min_group_size"]),
    maximum_group_fraction=max(size_table[,"max_group_fraction"]),
    sharp_installed=sharp_installed,sharp_version=sharp_version,
    sharp_verified=sharp_verified,sharp_package_score=sharp_value,
    score_engine="documented_SHARP_ConsensusScore_z_statistic",
    scope="fixed-full-data-tree entry-perturbation stability; not a p-value"))
}

sh_valid_partition <- function(x, n, groups) {
  is.numeric(x) && length(x)==n && all(is.finite(x)) &&
    all(x==floor(x)) && all(x>=1 & x<=groups)
}

sh_task_result <- function(a) {
  row<-a$row;starts<-a$starts
  if(!is.data.frame(row)||nrow(row)!=1L||!is.data.frame(starts))stop("Invalid fitted task record.")
  row$phase<-"perturbation";starts$phase<-"perturbation"
  z<-w<-NULL
  row$used_K<-row$used_L<-row$min_row_group_size<-row$min_col_group_size<-NA_integer_
  row$max_row_group_fraction<-row$max_col_group_fraction<-NA_real_
  if(!is.null(a$fit)) {
    z<-a$fit$row_labels;w<-a$fit$col_labels
    if(is.null(z))z<-max.col(a$fit$tau,ties.method="first")
    if(is.null(w))w<-max.col(a$fit$eta,ties.method="first")
    if(!sh_valid_partition(z,2708L,7L)||!sh_valid_partition(w,1432L,6L))stop("Invalid retained labels.")
    rz<-tabulate(as.integer(z),nbins=7L);cw<-tabulate(as.integer(w),nbins=6L)
    row$used_K<-sum(rz>0L);row$used_L<-sum(cw>0L)
    row$min_row_group_size<-min(rz);row$min_col_group_size<-min(cw)
    row$max_row_group_fraction<-max(rz)/length(z)
    row$max_col_group_fraction<-max(cw)/length(w)
  }
  row$full_resolution<-isTRUE(row$used_K==7L)&&isTRUE(row$used_L==6L)
  row$require_full_occupancy<-FALSE
  row$eligible<-!is.null(a$fit)&&isTRUE(row$all_starts_complete)&&
    isTRUE(row$selected_converged)&&isTRUE(is.finite(row$training_objective))
  list(row=row,starts=starts,z=z,w=w)
}

sh_grid_summary <- function(records,grid,cfg,out,manifest_id,calculate=TRUE) {
  stopifnot(cfg$method %in% c("DW-MF-VEM","DW-S-VEM"),
            cfg$family %in% c("bernoulli","poisson"))
  safe_extreme <- function(x,fun) {
    x <- x[is.finite(x)]
    if(length(x))fun(x)else NA_real_
  }
  reports <- vector("list",nrow(grid))
  for(g in seq_len(nrow(grid))) {
    items <- Filter(function(a) {
      isTRUE(a$row$kappa_X==grid$kx[g]) && isTRUE(a$row$kappa_Z==grid$kz[g]) &&
        identical(as.character(a$row$method),cfg$method) &&
        identical(as.character(a$row$family),cfg$family)
    },records)
    r <- bind_rows(lapply(items,`[[`,"row"))
    present <- nrow(r)
    complete <- present==cfg$n_resamples && !anyDuplicated(r$index) &&
      setequal(r$index,seq_len(cfg$n_resamples))
    truth <- function(x)length(x)==present && present>0 && all(x %in% TRUE)
    starts_ok <- complete && truth(r$all_starts_complete) &&
      all(r$n_starts_success==cfg$n_starts) && all(r$n_starts_requested==cfg$n_starts)
    converged_ok <- complete && truth(r$selected_converged)
    # Validate computational outputs independently of the number of occupied
    # hard classes. Model K/L specify the available latent states, not a forced
    # lower bound on state occupancy in any perturbation.
    task_eligible <- complete && length(r$training_objective)==present &&
      all(is.finite(r$training_objective)) &&
      length(r$used_K)==present && length(r$used_L)==present &&
      all(is.finite(r$used_K) & r$used_K==floor(r$used_K) & r$used_K>=1 & r$used_K<=7) &&
      all(is.finite(r$used_L) & r$used_L==floor(r$used_L) & r$used_L>=1 & r$used_L<=6) &&
      all(vapply(items,function(a)
        sh_valid_partition(a$z,2708L,7L) && sh_valid_partition(a$w,1432L,6L),FALSE))
    protocol_ok <- isTRUE(starts_ok) && isTRUE(converged_ok) && isTRUE(task_eligible)
    q <- data.frame(dataset="Cora",family=cfg$family,method=cfg$method,
      init_group="Graph-SKM-SKM",K=7L,L=6L,grid_id=g,
      kappa_X=grid$kx[g],kappa_Z=grid$kz[g],
      perturbations_present=present,perturbations_requested=cfg$n_resamples,
      n_starts_success=if(present)sum(r$n_starts_success,na.rm=TRUE)else 0L,
      n_starts_requested=cfg$n_resamples*cfg$n_starts,
      n_failed_starts=if(present)sum(pmax(0,r$n_starts_requested-r$n_starts_success),na.rm=TRUE)else 0L,
      n_missing_perturbations=max(0L,cfg$n_resamples-length(unique(r$index))),
      n_selected_converged=if(present)sum(r$selected_converged %in% TRUE)else 0L,
      n_full_resolution=if(present)sum(r$full_resolution %in% TRUE)else 0L,
      n_perturbations_empty_rows=if(present)sum(r$used_K<7L,na.rm=TRUE)else 0L,
      n_perturbations_empty_cols=if(present)sum(r$used_L<6L,na.rm=TRUE)else 0L,
      all_starts_complete=isTRUE(starts_ok),protocol_eligible_before_scores=protocol_ok,
      require_full_occupancy=FALSE,eligibility_policy="no_occupancy_requirement_v1",
      eligible=FALSE,SHARP_row=NA_real_,SHARP_col=NA_real_,
      SHARP_row_eligible=NA_real_,SHARP_col_eligible=NA_real_,
      mean_pairwise_ARI_row=NA_real_,mean_pairwise_ARI_col=NA_real_,
      min_row_group_size=safe_extreme(r$min_row_group_size,min),
      min_col_group_size=safe_extreme(r$min_col_group_size,min),
      max_row_group_fraction=safe_extreme(r$max_row_group_fraction,max),
      max_col_group_fraction=safe_extreme(r$max_col_group_fraction,max),
      feature_preparation_sec=if(present)sum(r$feature_preparation_sec,na.rm=TRUE)else 0,
      initialization_sec=if(present)sum(r$initialization_sec,na.rm=TRUE)else 0,
      fit_all_starts_sec=if(present)sum(r$fit_all_starts_sec,na.rm=TRUE)else 0,
      row_score_status="not_computed",col_score_status="not_computed",
      row_score_error="",col_score_error="",score_error="",exclusion_reason="",
      status="not_computed",stringsAsFactors=FALSE)
    reasons <- character()
    if(!complete)reasons<-c(reasons,"incomplete_or_duplicate_perturbations")
    if(present && any(r$n_starts_requested!=cfg$n_starts))
      reasons<-c(reasons,"restart_budget_mismatch")
    if(q$n_failed_starts>0L)reasons<-c(reasons,paste0("failed_starts=",q$n_failed_starts))
    if(present && !truth(r$all_starts_complete) && q$n_failed_starts==0L)
      reasons<-c(reasons,"start_completion_flag_failed")
    nc <- if(present)sum(!r$selected_converged %in% TRUE)else 0L
    if(nc>0L)reasons<-c(reasons,paste0("retained_not_converged=",nc))
    # Empty hard classes remain in the diagnostic columns, not exclusions.
    if(present && (anyNA(r$used_K)||anyNA(r$used_L)))
      reasons<-c(reasons,"missing_retained_group_counts")
    if(complete && !protocol_ok && !length(reasons))reasons<-"retained_task_not_eligible"

    if(!complete) {
      q$row_score_status<-q$col_score_status<-"incomplete_perturbations"
      q$row_score_error<-q$col_score_error<-"All requested perturbations are required; no subset score is computed."
      q$status<-"incomplete"
    } else if(!calculate) {
      q$row_score_status<-q$col_score_status<-"awaiting_scores"
      q$status<-"awaiting_scores"
    } else {
      items <- items[order(vapply(items,function(a)as.integer(a$row$index),0L))]
      Z <- lapply(items,`[[`,"z"); W <- lapply(items,`[[`,"w")
      score_spec <- list(manifest=manifest_id,method=cfg$method,family=cfg$family,
        grid_id=g,labels=object_id(list(Z,W)),engine="cora-sharp-public-all-partitions-v1")
      sp <- file.path(out,"consensus",sprintf("g%02d.rds",g))
      old <- if(cfg$resume)read_checkpoint(sp)else NULL
      if(!is.null(old) && identical(old$spec,score_spec)) a <- old else {
        a <- list(spec=score_spec,row=NULL,col=NULL,
                  row_partitions=NULL,col_partitions=NULL,row_error="",col_error="")
        for(axis in c("row","col")) {
          parts <- if(axis=="row")Z else W
          N <- if(axis=="row")2708L else 1432L
          groups <- if(axis=="row")7L else 6L
          valid <- vapply(parts,sh_valid_partition,FALSE,n=N,groups=groups)
          if(!all(valid)) {
            a[[paste0(axis,"_error")]]<-paste0("Missing or invalid retained ",axis,
              " partitions at perturbations: ",paste(which(!valid),collapse=","),
              ". All requested partitions are required.")
          } else {
            mat <- do.call(cbind,parts)
            a[[paste0(axis,"_partitions")]]<-mat
            cap <- capture_task(sh_consensus(mat,groups,linkage=cfg$consensus_linkage))
            a[[axis]]<-cap$value
            a[[paste0(axis,"_error")]]<-cap$error
          }
        }
        atomic_rds(a,sp)
      }
      for(axis in c("row","col")) {
        value <- a[[axis]]
        q[[paste0(axis,"_score_error")]]<-a[[paste0(axis,"_error")]]
        if(!is.null(value) && is.finite(value$score)) {
          q[[paste0("SHARP_",axis)]]<-value$score
          q[[paste0("mean_pairwise_ARI_",axis)]]<-value$mean_pairwise_ARI
          q[[paste0(axis,"_score_status")]]<-"computed_all_perturbations"
        } else q[[paste0(axis,"_score_status")]]<-"unavailable"
      }
      finite <- is.finite(c(q$SHARP_row,q$SHARP_col))
      q$eligible<-protocol_ok && all(finite)
      if(q$eligible) {
        q$SHARP_row_eligible<-q$SHARP_row;q$SHARP_col_eligible<-q$SHARP_col
        q$status<-"eligible"
      } else {
        q$status<-if(all(finite))"diagnostic_only" else if(any(finite))"partial_diagnostic" else "scores_unavailable"
        if(!finite[1])reasons<-c(reasons,"row_score_unavailable")
        if(!finite[2])reasons<-c(reasons,"column_score_unavailable")
      }
    }
    q$score_error<-paste(Filter(nzchar,c(q$row_score_error,q$col_score_error)),collapse=" | ")
    q$exclusion_reason<-paste(unique(reasons),collapse="; ")
    reports[[g]]<-q
  }
  bind_rows(reports)
}
