# Fixed-design Indian Pines entry-perturbation experiment.
ip_defaults <- function() list(
  K=16L, L=6L, sigma=1, family="gaussian", data_dir="prepared",
  output_dir="results_IndianPines_SHARP_L6",
  methods=c("DW-MF-VEM","DW-S-VEM"),
  init_groups="GSC-GSC",
  kappa_X_values=c(1,3,5,7,9), kappa_Z_values=c(1,3,5,7,9),
  n_masks=30L, missing_fraction=.20, n_starts=5L,
  final_repetitions=5L, final_n_starts=5L,
  seed=20261110L, init_nstart=1L, init_softness=.05,
  km_max_iter=200L,
  max_iter=1000L, min_iter=10L, patience=5L, tol=1e-8,
  consensus_backend="fastcluster", consensus_linkage="average",
  resume=TRUE, retry_failed=FALSE,
  make_plots=TRUE)

ip_config <- function(overrides=list()) {
  cfg <- ip_defaults()
  if(!is.list(overrides) || (length(overrides) &&
     (is.null(names(overrides)) || anyDuplicated(names(overrides))))) stop("Configuration options must be a named list.")
  bad <- setdiff(names(overrides),names(cfg))
  if(length(bad)) stop("Unknown configuration options: ",paste(bad,collapse=", "))
  cfg <- utils::modifyList(cfg,overrides)
  for(n in c("K","L","n_masks","n_starts","final_repetitions","final_n_starts","seed",
             "init_nstart","km_max_iter","max_iter","min_iter","patience")) {
    x<-cfg[[n]]
    if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x<1||x!=floor(x)||x>.Machine$integer.max) stop("Invalid ",n)
    cfg[[n]]<-as.integer(x)
  }
  if(cfg$K!=16L||cfg$L!=6L||cfg$sigma!=1||cfg$family!="gaussian")
    stop("This public experiment fixes K=16, L=6 and Gaussian sigma=1.")
  if(cfg$n_masks<2L||cfg$init_nstart!=1L||cfg$min_iter<2L||cfg$min_iter>cfg$max_iter)
    stop("Require at least two masks, init_nstart=1 and 2<=min_iter<=max_iter.")
  for(n in c("missing_fraction","init_softness","tol"))
    if(!is.numeric(cfg[[n]])||length(cfg[[n]])!=1L||!is.finite(cfg[[n]])||cfg[[n]]<=0)stop("Invalid ",n)
  if(cfg$missing_fraction>=1||cfg$init_softness!=.05)stop("Require missing_fraction<1 and init_softness=0.05.")
  for(n in c("kappa_X_values","kappa_Z_values")) {
    x<-cfg[[n]]
    if(!is.numeric(x)||!length(x)||any(!is.finite(x)|x<=0)||anyDuplicated(x))stop("Invalid ",n)
    cfg[[n]]<-sort(x)
  }
  for(n in c("resume","retry_failed","make_plots"))
    if(!is.logical(cfg[[n]])||length(cfg[[n]])!=1L||is.na(cfg[[n]]))stop("Invalid ",n)
  if(!length(cfg$methods)||anyDuplicated(cfg$methods)||any(!cfg$methods%in%c("DW-MF-VEM","DW-S-VEM")))stop("Invalid methods.")
  if(!identical(cfg$init_groups, "GSC-GSC")) stop("The Indian Pines analysis uses GSC-GSC initialization.")
  if(!cfg$consensus_backend%in%c("stats","fastcluster")||cfg$consensus_linkage!="average")stop("Invalid consensus settings.")
  cfg
}

ip_grid <- function(cfg) {
  g<-expand.grid(kappa_X=cfg$kappa_X_values,kappa_Z=cfg$kappa_Z_values)
  g<-g[order(g$kappa_X,g$kappa_Z),,drop=FALSE];rownames(g)<-NULL
  g$grid_id<-seq_len(nrow(g));g
}
ip_method_code <- function(x) switch(x,"DW-MF-VEM"="MF","DW-S-VEM"="S",stop("Unknown method"))
ip_init_code <- function(x) {
  if (!identical(x, "GSC-GSC")) stop("Expected GSC-GSC initialization.")
  "GSC"
}

ip_paper_weights <- function(cfg, methods=cfg$methods) {
  weights <- data.frame(method=c("DW-MF-VEM", "DW-S-VEM"),
                        kappa_X=c(1,5), kappa_Z=c(5,1))
  weights <- weights[match(methods, weights$method), , drop=FALSE]
  grid <- ip_grid(cfg)
  weights$grid_id <- grid$grid_id[match(paste(weights$kappa_X,weights$kappa_Z),
                                       paste(grid$kappa_X,grid$kappa_Z))]
  if (anyNA(weights)) stop("The requested paper weight is missing from the configured grid.")
  data.frame(dataset="IndianPines", family="gaussian", init_group="GSC-GSC",
             K=cfg$K, L=cfg$L, weights, weight_source="published_SHARP_pair",
             row.names=NULL)
}

ip_plan <- function(cfg, action=c("fit","grid")) {
  action <- match.arg(action)
  if (action=="fit") {
    p <- ip_paper_weights(cfg)
    p$repetitions <- cfg$final_repetitions
    p$starts_per_repetition <- cfg$final_n_starts
    p$total_starts <- p$repetitions * p$starts_per_repetition
  } else {
    p <- data.frame(method=cfg$methods, init_group="GSC-GSC", K=cfg$K, L=cfg$L)
    p$weight_pairs <- nrow(ip_grid(cfg))
    p$masks <- cfg$n_masks
    p$missing_fraction <- cfg$missing_fraction
    p$starts_per_mask <- cfg$n_starts
    p$total_starts <- p$weight_pairs * p$masks * p$starts_per_mask
  }
  p
}
