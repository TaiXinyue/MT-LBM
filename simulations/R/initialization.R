# Matched initialization banks are shared by model and restart index.
method_registry <- function() data.frame(
  method=c('LBM-MF_KM','LBM-MF_Random','TT-MF_KM','TT-MF_Random',
           'TT-SVEM_KM','TT-SVEM_Random'),
  model=c(rep('LBM',2),rep('TT',4)),
  variant=c(rep('MF',4),rep('S',2)),
  init=rep(c('KM','Random'),3),
  policy=c(rep('iid_mixing',2),rep('fixed_uniform',4)),
  stringsAsFactors=FALSE)

paper_km_methods <- function() {
  methods <- method_registry()
  methods$method[methods$init == "KM"]
}

check_dependencies <- function(strict=TRUE,methods=method_registry()$method) {
  available <- requireNamespace('dwLBM', quietly=TRUE)
  if(strict && (!available || as.character(utils::packageVersion('dwLBM')) != '0.1.1'))
    stop('Install dwLBM with Rscript install.R from the repository root.')
  data.frame(package='dwLBM', available=available,
    version=if(available) as.character(utils::packageVersion('dwLBM')) else NA_character_)
}

impute_training <- function(Y) {
  observed<-!is.na(Y)
  if(!any(observed)) stop('Cannot impute a completely missing matrix.')
  overall<-mean(Y[observed]); rm<-rowMeans(Y,na.rm=TRUE); cm<-colMeans(Y,na.rm=TRUE)
  rm[!is.finite(rm)]<-overall; cm[!is.finite(cm)]<-overall
  fill<-(outer(rm,rep(1,ncol(Y)))+outer(rep(1,nrow(Y)),cm))/2
  Y[!observed]<-fill[!observed]; Y
}
safe_kmeans <- function(X,K,nstart=10L,iter.max=100L) {
  if(K==1) return(rep(1L,nrow(X)))
  if(nrow(unique(X))<K) stop('Fewer distinct observed/imputed vectors than requested clusters.')
  as.integer(stats::kmeans(X,centers=K,nstart=nstart,iter.max=iter.max)$cluster)
}
initial_memberships <- function(Y, M, N, kind, softness, km_nstart, km_max_iter) {
  if (kind == 'KM') {
    X <- impute_training(Y)
    z <- safe_kmeans(X, M, km_nstart, km_max_iter)
    w <- safe_kmeans(t(X), N, km_nstart, km_max_iter)
    return(list(tau = (1-softness)*one_hot(z, M) + softness/M,
                eta = (1-softness)*one_hot(w, N) + softness/N))
  }
  if (kind == 'Random') {
    return(list(tau = normalize_rows(matrix(runif(nrow(Y)*M, 1, 2), nrow(Y), M)),
                eta = normalize_rows(matrix(runif(ncol(Y)*N, 1, 2), ncol(Y), N))))
  }
  stop('Unknown initialization.')
}

make_initial <- function(Y, M, N, kind='KM', seed, control=list()) {
  ctl <- modifyList(default_fit_control(), control)
  started <- elapsed()
  result <- with_seed(seed, initial_memberships(Y, M, N, kind, ctl$init_softness,
                                                ctl$km_nstart, ctl$km_max_iter))
  result$initialization_sec <- elapsed() - started
  result$seed <- seed
  result
}
