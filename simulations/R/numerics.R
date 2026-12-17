# Base-R numerical primitives; no packages are installed or loaded on source.
`%||%` <- function(x,y) if (is.null(x)) y else x
elapsed <- function() unname(proc.time()[['elapsed']])
normalize_rows <- function(x) x/rowSums(x)
sticky_transition <- function(K,p) {
  if(K==1) return(matrix(1,1,1))
  P <- matrix((1-p)/(K-1),K,K); diag(P) <- p; P
}
with_seed <- function(seed,expr) {
  had <- exists('.Random.seed',.GlobalEnv,inherits=FALSE)
  if(had) old <- get('.Random.seed',.GlobalEnv)
  kind <- RNGkind()
  on.exit({do.call(RNGkind,as.list(kind)); if(had) assign('.Random.seed',old,.GlobalEnv)
           else if(exists('.Random.seed',.GlobalEnv,inherits=FALSE)) rm('.Random.seed',envir=.GlobalEnv)},add=TRUE)
  RNGkind('Mersenne-Twister','Inversion','Rejection'); set.seed(seed)
  force(expr)
}
# Stable key, independent of method order, execution order and interrupted runs.
seed_key <- function(base,...) {
  s <- paste(...,collapse='|'); h <- as.double(base %% 2147483646)
  for(b in as.integer(charToRaw(enc2utf8(s)))) h <- (h*131+b) %% 2147483646
  as.integer(h+1)
}
object_id <- function(x) {
  f <- tempfile(); on.exit(unlink(f)); saveRDS(x,f,version=2,compress=FALSE)
  unname(tools::md5sum(f))
}
atomic_rds <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- paste0(path,'.tmp-',Sys.getpid())
  on.exit(unlink(tmp), add=TRUE)
  saveRDS(x,tmp,version=2)
  if(!file.rename(tmp,path)) {
    if(.Platform$OS.type!='windows' || !file.exists(path) || !file.copy(tmp,path,overwrite=TRUE))
      stop('Cannot save output: ',path)
  }
  invisible(path)
}
one_hot <- function(z,K) { out <- matrix(0,length(z),K); out[cbind(seq_along(z),z)] <- 1; out }
validate_dimensions <- function(m,n,M,N) {
  if(any(!is.finite(c(m,n,M,N))) || any(c(m,n,M,N)!=floor(c(m,n,M,N))) || any(c(m,n,M,N)<1) || m<M || n<N || M>8 || N>8) stop('Require m>=M, n>=N and 1<=M,N<=8.')
}
