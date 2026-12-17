# Exact all-node SHARP consensus scoring for complete hard partitions.
# Consensus: average linkage on d_ij = 1 - sum_b I(z_ib=z_jb)/B, cut at K.
# Statistic: Bodinier et al. (2023), Bioinformatics 39(11), btad635.
# https://doi.org/10.1093/bioinformatics/btad635
# The sufficient-statistic calculation is algebraically identical to the
# original Cora sh_score_components; no pair/node/resample subsampling occurs.

.ip_sharp_native <- new.env(parent=baseenv())

ip_load_scoring <- function(package_root, cache_dir=NULL, rebuild=FALSE) {
  if(!requireNamespace("Rcpp", quietly=TRUE)) stop("Rcpp is required for exact packed scoring.")
  source <- file.path(package_root,"src","sharp_counts.cpp")
  if(!file.exists(source)) stop("Missing scoring source: ",source)
  if(is.null(cache_dir)) cache_dir <- file.path(tempdir(),"ip_sharp_scoring_cache")
  dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
  Rcpp::sourceCpp(source,env=.ip_sharp_native,cacheDir=cache_dir,
    rebuild=rebuild,showOutput=FALSE,verbose=FALSE)
  invisible(source)
}

ip_sharp_integer <- function(x,name,minimum=1L,maximum=.Machine$integer.max) {
  if(length(x)!=1L || !is.numeric(x) || !is.finite(x) || x!=floor(x) ||
     x<minimum || x>maximum) stop(name," must be one integer in [",minimum,", ",maximum,"].")
  as.integer(x)
}

ip_sharp_validate <- function(labels,groups) {
  if(!is.matrix(labels) || !is.numeric(labels) || any(!is.finite(labels)) ||
     any(labels!=floor(labels)) || any(labels<1))
    stop("labels must be a complete positive-integer matrix: nodes by perturbations.")
  if(nrow(labels)<3L || ncol(labels)<2L)
    stop("Consensus scoring requires at least 3 nodes and 2 perturbations.")
  groups <- ip_sharp_integer(groups,"groups",2L,nrow(labels)-1L)
  if(any(labels>groups)) stop("Labels exceed the prescribed group range.")
  storage.mode(labels) <- "integer"
  list(labels=labels,groups=groups)
}

ip_sharp_memory_estimate <- function(n_nodes,n_resamples=30L) {
  n_nodes <- ip_sharp_integer(n_nodes,"n_nodes",3L,65536L)
  n_resamples <- ip_sharp_integer(n_resamples,"n_resamples",2L)
  pairs <- as.double(n_nodes)*(n_nodes-1)/2
  # Both stats::hclust and fastcluster::hclust make a working distance copy.
  # This is a lower bound for distance storage, not an RSS or RAM guarantee.
  data.frame(n_nodes=n_nodes,n_resamples=n_resamples,n_pairs=pairs,
    condensed_distance_bytes=8*pairs,
    peak_distance_bytes_lower_bound=16*pairs,
    labels_bytes=4*as.double(n_nodes)*n_resamples,
    condensed_distance_GiB=8*pairs/1024^3,
    peak_distance_GiB_lower_bound=16*pairs/1024^3,
    recommended_free_RAM_GiB=if(n_nodes>=20000L)8 else NA_real_)
}

ip_sharp_distance <- function(labels,groups) {
  checked <- ip_sharp_validate(labels,groups)
  labels <- checked$labels; groups <- checked$groups
  if(exists("ip_sharp_distance_cpp",envir=.ip_sharp_native,inherits=FALSE))
    return(.ip_sharp_native$ip_sharp_distance_cpp(labels,groups))
  if(nrow(labels)>1000L)
    stop("Call ip_load_scoring(package_root, cache_dir) before scoring more than 1000 nodes.")
  # Small portable fallback, also used as an independent implementation in tests.
  n <- nrow(labels); B <- ncol(labels)
  distance <- numeric(as.double(n)*(n-1)/2)
  offset <- 0L
  for(i in seq_len(n-1L)) {
    js <- seq.int(i+1L,n); counts <- integer(length(js))
    for(b in seq_len(B)) counts <- counts + (labels[js,b]==labels[i,b])
    distance[offset+seq_along(js)] <- 1-counts/B
    offset <- offset+length(js)
  }
  structure(distance,Size=n,Diag=FALSE,Upper=FALSE,
    method="one_minus_all_perturbation_co_membership",class="dist")
}

ip_sharp_average_hclust <- function(distance,backend=c("stats","fastcluster")) {
  backend <- match.arg(backend)
  if(backend=="fastcluster") {
    if(!requireNamespace("fastcluster",quietly=TRUE))
      stop("The requested fastcluster backend is unavailable; install fastcluster. No backend substitution is made.")
    fastcluster::hclust(distance,method="average")
  } else stats::hclust(distance,method="average")
}

ip_sharp_adjusted_rand <- function(x,y) {
  if(length(x)!=length(y) || length(x)<2L || anyNA(x) || anyNA(y))
    stop("ARI requires complete label vectors of equal length >=2.")
  choose_two <- function(z) z*(z-1)/2
  tab <- table(x,y); pairs <- choose_two(length(x))
  together <- sum(choose_two(tab))
  a <- sum(choose_two(rowSums(tab))); b <- sum(choose_two(colSums(tab)))
  expected <- a*b/pairs; denominator <- (a+b)/2-expected
  if(abs(denominator)<=.Machine$double.eps*max(1,pairs))
    return(if(together==a && together==b)1 else 0)
  (together-expected)/denominator
}

ip_sharp_components <- function(labels,consensus_labels,groups=max(labels)) {
  checked <- ip_sharp_validate(labels,groups)
  labels <- checked$labels; groups <- checked$groups
  n <- nrow(labels); B <- ncol(labels)
  if(!is.numeric(consensus_labels) || length(consensus_labels)!=n ||
     any(!is.finite(consensus_labels)) || any(consensus_labels!=floor(consensus_labels)) ||
     any(consensus_labels<1L)) stop("Invalid complete consensus labels.")
  consensus_labels <- match(consensus_labels,unique(consensus_labels))
  n_consensus <- max(consensus_labels)
  choose_two <- function(x) as.double(x)*(x-1)/2
  within_pairs <- sum(choose_two(tabulate(consensus_labels,nbins=n_consensus)))
  between_pairs <- choose_two(n)-within_pairs
  Xw <- 0; Xtotal <- 0
  for(b in seq_len(B)) {
    # A co-clustered pair lies within the consensus iff both nodes fall in
    # the same cell of this consensus-by-perturbation contingency table.
    joint <- (consensus_labels-1L)*groups+labels[,b]
    Xw <- Xw+sum(choose_two(tabulate(joint,nbins=n_consensus*groups)))
    Xtotal <- Xtotal+sum(choose_two(tabulate(labels[,b],nbins=groups)))
  }
  Xb <- Xtotal-Xw; Nw <- B*within_pairs; Nb <- B*between_pairs
  pw <- if(Nw>0)Xw/Nw else NA_real_
  pb <- if(Nb>0)Xb/Nb else NA_real_
  p0 <- Xtotal/(Nw+Nb)
  variance <- if(Nw>0 && Nb>0)p0*(1-p0)*(1/Nw+1/Nb) else NA_real_
  error <- if(Nw<=0 || Nb<=0)
    "Undefined SHARP score: both within- and between-group pairs are required." else
    if(!is.finite(variance) || variance<=0)
      "Undefined SHARP score: pooled co-membership variance is zero or nonfinite." else ""
  score <- if(nzchar(error))NA_real_ else (pw-pb)/sqrt(variance)
  if(!nzchar(error) && !is.finite(score)) {
    error <- "Nonfinite SHARP score."; score <- NA_real_
  }
  list(score=score,p_within=pw,p_between=pb,p0=p0,Nw=Nw,Nb=Nb,
    Xw=Xw,Xb=Xb,denominator=sqrt(variance),within_pairs=within_pairs,
    between_pairs=between_pairs,
    score_status=if(nzchar(error))"mathematically_undefined" else "computed_all_supplied_perturbations",
    score_error=error)
}

ip_sharp_consensus <- function(labels,groups,linkage="average",verify_sharp=TRUE,
                               return_matrix=FALSE,backend=c("stats","fastcluster")) {
  tick <- unname(proc.time()[["elapsed"]])
  backend <- match.arg(backend)
  checked <- ip_sharp_validate(labels,groups)
  labels <- checked$labels; groups <- checked$groups
  n <- nrow(labels); B <- ncol(labels)
  if(!identical(linkage,"average")) stop("This experiment uses average linkage only.")
  for(flag in list(verify_sharp,return_matrix))
    if(length(flag)!=1L || !is.logical(flag) || is.na(flag)) stop("Flags must be one logical value.")
  if(return_matrix && n>5000L)
    stop("Dense consensus export is disabled above 5000 nodes; use the complete labels and exact pair counts.")
  memory <- ip_sharp_memory_estimate(n,B)
  distance <- ip_sharp_distance(labels,groups)
  count_sec <- unname(proc.time()[["elapsed"]])-tick
  hc_tick <- unname(proc.time()[["elapsed"]])
  hc <- ip_sharp_average_hclust(distance,backend)
  consensus_labels <- as.integer(stats::cutree(hc,k=groups))
  linkage_sec <- unname(proc.time()[["elapsed"]])-hc_tick
  # Recover integer counts before dividing, avoiding cancellation roundoff in
  # 1-(1-count/B) when a small dense matrix is requested for verification.
  Gamma <- if(return_matrix)round((1-as.matrix(distance))*B)/B else NULL
  rm(distance)
  # Explicit collection releases the quadratic object before the next axis.
  invisible(gc(FALSE))
  pieces <- ip_sharp_components(labels,consensus_labels,groups)
  used_groups <- vapply(seq_len(B),function(b)length(unique(labels[,b])),integer(1))
  size_table <- t(vapply(seq_len(B),function(b) {
    size <- tabulate(labels[,b],nbins=groups); p <- size[size>0]/n
    c(min_group_size=min(size),max_group_size=max(size),
      min_group_fraction=min(size)/n,max_group_fraction=max(size)/n,
      group_entropy=-sum(p*log(p)))
  },numeric(5)))
  pairs <- utils::combn(seq_len(B),2L)
  ARIs <- vapply(seq_len(ncol(pairs)),function(j)
    ip_sharp_adjusted_rand(labels[,pairs[1L,j]],labels[,pairs[2L,j]]),numeric(1))
  sharp_installed <- requireNamespace("sharp",quietly=TRUE)
  sharp_value <- NA_real_; sharp_verified <- FALSE
  if(verify_sharp && sharp_installed && is.finite(pieces$score)) {
    # The score uses only four sums. Aggregating all within pairs into one
    # observation and all between pairs into another preserves those sums.
    # K means co-sampling counts here, NOT the number of model groups.
    sharp_value <- as.numeric(sharp::ConsensusScore(
      prop=c(pieces$p_within,pieces$p_between),K=c(pieces$Nw,pieces$Nb),theta=c(1L,0L)))
    if(length(sharp_value)!=1L || !is.finite(sharp_value) ||
       abs(sharp_value-pieces$score)>1e-10*max(1,abs(pieces$score)))
      stop("Installed sharp::ConsensusScore disagrees with the exact sufficient-statistic z score.")
    sharp_verified <- TRUE
  }
  c(pieces,list(n_nodes=n,n_resamples=B,groups=groups,linkage=linkage,
    consensus_labels=consensus_labels,consensus_matrix=Gamma,
    mean_pairwise_ARI=mean(ARIs),SD_pairwise_ARI=stats::sd(ARIs),
    min_pairwise_ARI=min(ARIs),max_pairwise_ARI=max(ARIs),
    n_pairwise_comparisons=length(ARIs),
    pairwise_ARI=data.frame(perturbation1=pairs[1L,],perturbation2=pairs[2L,],ARI=ARIs),
    partition_diagnostics=data.frame(perturbation=seq_len(B),used_groups=used_groups,size_table),
    minimum_group_size=min(size_table[,"min_group_size"]),
    maximum_group_fraction=max(size_table[,"max_group_fraction"]),
    require_full_occupancy=FALSE,all_node_pairs=TRUE,pair_subsampling=FALSE,
    n_pairs=memory$n_pairs,co_sampling_count_per_pair=B,
    condensed_distance_bytes=memory$condensed_distance_bytes,
    peak_distance_bytes_lower_bound=memory$peak_distance_bytes_lower_bound,
    linkage_engine=paste0(backend,"::hclust"),
    linkage_engine_version=if(backend=="fastcluster")as.character(utils::packageVersion("fastcluster"))else as.character(getRversion()),
    tie_policy=if(backend=="fastcluster")
      "fastcluster deterministic nearest-neighbour-chain tie resolution; may differ from stats::hclust on tied distances" else
      "stats::hclust original Cora average-linkage tie resolution",
    distance_engine=if(exists("ip_sharp_distance_cpp",envir=.ip_sharp_native,inherits=FALSE))"Rcpp_exact_condensed_counts"else "R_exact_condensed_counts",
    count_sec=count_sec,linkage_sec=linkage_sec,
    score_elapsed_sec=unname(proc.time()[["elapsed"]])-tick,
    sharp_installed=sharp_installed,
    sharp_version=if(sharp_installed)as.character(utils::packageVersion("sharp"))else NA_character_,
    sharp_verified=sharp_verified,sharp_package_score=sharp_value,
    sharp_verification_mode="two-bin exact sufficient statistics when sharp is installed",
    score_engine="documented_SHARP_ConsensusScore_z_statistic_exact_contingency_sums",
    scope="fixed-full-data-tree entry-perturbation stability; not a p-value"))
}
