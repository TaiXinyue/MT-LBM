# Published square-matrix fixed-parameter design.
lk_defaults <- function(m) list(
  m=as.integer(m), n=as.integer(m), K=3L, L=3L,
  p_values=c(1/3, .6, .85), r_values=c(.2, .5, 1),
  mu_base=matrix(c(.80,.30,.15,.45,.75,.35,.20,.50,.70),3L,byrow=TRUE),
  sigma=1, kappa_X=1, kappa_Z=1,
  replications=100L, n_starts=3L, seed=20261013L,
  km_nstart=1L, km_max_iter=100L, init_softness=.05,
  max_iter=1000L, min_iter=10L, patience=5L, tol=1e-8,
  numerical_tol=1e-10, resume=TRUE, retry_failed=FALSE,
  warm_start_diagnostic=TRUE,
  output_dir='results_dw_large_fixed_kl',
  report_every=25L)

lk_validate <- function(cfg) {
  for(nm in c('m','n','K','L','replications','n_starts','seed','km_nstart','km_max_iter',
              'max_iter','min_iter','patience','report_every')) {
    x<-cfg[[nm]]
    if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x<1||x!=floor(x)||x>.Machine$integer.max)
      stop('Invalid positive integer: ',nm)
  }
  if(!cfg$m%in%c(100L,200L,400L)||cfg$n!=cfg$m||cfg$K!=3L||cfg$L!=3L)
    stop('This experiment uses m=n in {100,200,400} and K=L=3.')
  if(cfg$n_starts>9L||cfg$replications>999L||length(cfg$p_values)>9L||length(cfg$r_values)>9L)
    stop('The inherited keyed seed rule requires <=9 starts, <=999 repetitions and <=9 values on each grid.')
  if(cfg$max_iter<cfg$min_iter||cfg$min_iter<2L)stop('Invalid stopping settings.')
  if(!is.matrix(cfg$mu_base)||!identical(dim(cfg$mu_base),c(3L,3L))||any(!is.finite(cfg$mu_base)))stop('Invalid mu_base.')
  for(nm in c('sigma','kappa_X','kappa_Z'))
    if(!is.numeric(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]])||cfg[[nm]]!=1)
      stop('This protocol fixes ',nm,'=1.')
  for(nm in c('tol','numerical_tol','init_softness'))
    if(!is.numeric(cfg[[nm]])||length(cfg[[nm]])!=1L||!is.finite(cfg[[nm]])||cfg[[nm]]<=0)stop('Invalid ',nm)
  if(cfg$init_softness>=1)stop('init_softness must lie in (0,1).')
  for(nm in c('p_values','r_values')){
    x<-cfg[[nm]]
    if(!is.numeric(x)||!length(x)||any(!is.finite(x))||anyDuplicated(x))stop('Invalid grid: ',nm)
  }
  if(any(cfg$p_values<=0|cfg$p_values>=1)||any(cfg$r_values<0))stop('Invalid p/r values.')
  for(nm in c('resume','retry_failed','warm_start_diagnostic'))
    if(!is.logical(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]]))stop('Invalid ',nm)
  invisible(cfg)
}
lk_settings <- function(root,m,overrides=list()) {
  cfg<-lk_defaults(m)
  if(!is.list(overrides)||(length(overrides)&&
      (is.null(names(overrides))||any(!nzchar(names(overrides)))||anyDuplicated(names(overrides)))))
    stop('Study options must be a named list without duplicate names.')
  bad<-setdiff(names(overrides),names(cfg));if(length(bad))stop('Unknown override: ',paste(bad,collapse=', '))
  cfg<-utils::modifyList(cfg,overrides);lk_validate(cfg)
  if(cfg$m!=m)stop('Requested size conflicts with the study settings.')
  list(cfg=cfg,out=file.path(fg_path(root,cfg$output_dir),sprintf('m%d_n%d',m,m)))
}
lk_check_fit <- function(f,d,cfg) {
  same<-function(x,y)isTRUE(all.equal(x,y,tolerance=0,check.attributes=FALSE))
  if(!isTRUE(f$fixed_parameters)||is.null(f$m_steps)||f$m_steps!=0L)stop('Nonzero M steps or unverified fixed parameters.')
  if(!is.finite(f$elbo)||any(!is.finite(f$tau))||any(!is.finite(f$eta)))stop('Nonfinite inference result.')
  if(max(abs(rowSums(f$tau)-1))>1e-8||max(abs(rowSums(f$eta)-1))>1e-8)stop('Invalid posterior normalization.')
  if(!same(f$theta$mu,d$mu)||!same(f$theta$A,d$A)||!same(f$theta$C,d$B)||
     !same(f$theta$sigma,d$sigma)||!same(f$theta$pi,d$root_row)||!same(f$theta$omega,d$root_col))
    stop('A fixed true parameter changed.')
  invisible(f)
}
lk_best <- function(st,method) {
  a<-st$fits[[method]]
  ok<-which(vapply(a,function(x)!is.null(x)&&isTRUE(x$success)&&is.finite(x$value$elbo),TRUE))
  if(!length(ok))return(NA_integer_)
  ok[which.max(vapply(a[ok],function(x)x$value$elbo,0.0))]
}


# Data and shared initialization

# Separate keyed streams for observations and for each shared initialization.
fg_seed <- function(cfg, ip, ir, repetition, start=0L)
  as.integer((as.double(cfg$seed)+cfg$m*1000000+ip*100000+
                ir*10000+repetition*10+start) %% 2147483646+1)

# Adapt the shared TT data to the notation used in the fixed-parameter study.
# Its original generator drew uniform root states without passing sampling weights.
fg_tree_format <- function(tree) {
  structure(tree[c("m","root","order","parent","children","edges")], class="dw_tree")
}
fg_generate <- function(cfg,p,r,seed) {
  scenario <- list(family="gaussian", dgp="TT", m=cfg$m, n=cfg$n, M=cfg$K, N=cfg$L,
                   B=cfg$mu_base, pS=p, pT=p, r=r, sigma=cfg$sigma)
  d <- generate_complete_data(scenario, seed, uniform_root_draw=TRUE)
  truth <- d$truth
  list(Y=d$Y_complete, x=d$z, z=d$w, mu=truth$mu, A=truth$A, B=truth$C,
       sigma=truth$sigma, row_tree=fg_tree_format(d$true_tree),
       col_tree=fg_tree_format(d$true_col_tree), seed=seed, p=p, r=r,
       root_row=truth$pi, root_col=truth$omega)
}
fg_initial <- function(Y,cfg,seed) with_seed(seed,{
  a<-stats::kmeans(Y,centers=cfg$K,nstart=cfg$km_nstart,iter.max=cfg$km_max_iter)
  b<-stats::kmeans(t(Y),centers=cfg$L,nstart=cfg$km_nstart,iter.max=cfg$km_max_iter)
  list(tau=(1-cfg$init_softness)*diag(cfg$K)[a$cluster,,drop=FALSE]+cfg$init_softness/cfg$K,
       eta=(1-cfg$init_softness)*diag(cfg$L)[b$cluster,,drop=FALSE]+cfg$init_softness/cfg$L,
       seed=seed,km_row_ifault=a$ifault,km_col_ifault=b$ifault)
})
fg_permutations <- function(x) {
  if(length(x)==1L)return(matrix(x,1L,1L))
  do.call(rbind,lapply(seq_along(x),function(i)cbind(x[i],fg_permutations(x[-i]))))
}
fg_align_initial <- function(data,initial) {
  rp<-fg_permutations(seq_len(ncol(initial$tau)))
  cp<-fg_permutations(seq_len(ncol(initial$eta)))
  best<- -Inf;chosen<-initial;selection<-integer(2)
  scores<-numeric(nrow(rp)*nrow(cp));at<-0L
  for(i in seq_len(nrow(rp)))for(j in seq_len(nrow(cp))) {
    at<-at+1L
    a<-list(tau=initial$tau[,rp[i,],drop=FALSE],eta=initial$eta[,cp[j,],drop=FALSE])
    val<-fg_initial_elbo(data,a);scores[at]<-val
    if(is.finite(val)&&val>best){best<-val;chosen$tau<-a$tau;chosen$eta<-a$eta;selection<-c(i,j)}
  }
  if(!is.finite(best))stop('No finite shared KM permutation.')
  chosen$alignment<-list(row_permutation=rp[selection[1],],col_permutation=cp[selection[2],],
    initial_elbo=best,candidate_elbos=scores,rule='maximum initial ELBO at theta0; no true labels')
  chosen
}
fg_capture <- function(expr) {
  start<-proc.time()[['elapsed']];warnings<-character()
  value<-tryCatch(withCallingHandlers(force(expr),warning=function(w){
    warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  ok<- !inherits(value,'error')
  list(success=ok,value=if(ok)value else NULL,error=if(ok)'' else conditionMessage(value),
    warnings=paste(unique(warnings),collapse=' | '),elapsed_sec=unname(proc.time()[['elapsed']]-start))
}
fg_hash <- function(x) {
  path<-tempfile();on.exit(unlink(path),add=TRUE)
  saveRDS(x,path,version=2,compress=FALSE);unname(tools::md5sum(path))
}
fg_save <- function(value,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile('write_',dirname(path));on.exit(unlink(tmp),add=TRUE)
  saveRDS(value,tmp,version=2,compress=TRUE)
  # Existing checkpoint remains available as .bak until replacement is committed.
  bak<-paste0(path,'.bak')
  if(file.exists(bak)&&file.exists(path))unlink(bak)
  moved<-FALSE
  if(file.exists(path)){
    if(!file.rename(path,bak))stop('Cannot protect previous checkpoint: ',path)
    moved<-TRUE
  }
  if(!file.rename(tmp,path)){
    if(moved)file.rename(bak,path)
    stop('Cannot commit checkpoint: ',path)
  }
  if(file.exists(bak))unlink(bak)
  invisible(path)
}
fg_read <- function(path) {
  if(!file.exists(path)&&file.exists(paste0(path,'.bak'))) {
    if(!file.rename(paste0(path,'.bak'),path))stop('Cannot recover checkpoint: ',path)
  }
  readRDS(path)
}
fg_exists <- function(path)file.exists(path)||file.exists(paste0(path,'.bak'))
fg_path <- function(root,path) {
  if(length(path)!=1L||!is.character(path)||is.na(path)||!nzchar(path))stop('Invalid directory.')
  if(grepl('^(/|[A-Za-z]:[/\\\\])',path))path else file.path(root,path)
}


# Fixed-parameter E-step interface

.fg_engine <- new.env(parent=emptyenv())

fg_load_engine <- function(root, cache_dir=NULL) {
  if(!requireNamespace('Rcpp',quietly=TRUE)||!requireNamespace('RcppArmadillo',quietly=TRUE))
    stop('Rcpp and RcppArmadillo are required. Install them before running the fixed-parameter study.')
  file <- file.path(root,'src','fixed_e.cpp')
  if(!file.exists(file))stop('Missing fixed-parameter C++ module: ',file)
  file <- normalizePath(file,winslash='/',mustWork=TRUE)
  hash <- unname(tools::md5sum(file))
  if(exists('hash',envir=.fg_engine,inherits=FALSE)&&identical(.fg_engine$hash,hash))
    return(invisible(.fg_engine$backend))
  if(is.null(cache_dir))cache_dir <- file.path(tempdir(),'dw_fixed_gap_sourceCpp')
  dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(cache_dir))stop('Cannot create C++ compilation cache: ',cache_dir)
  exports <- new.env(parent=globalenv())
  Rcpp::sourceCpp(file,env=exports,cacheDir=cache_dir,rebuild=FALSE,
                 showOutput=FALSE,verbose=FALSE)
  if(!all(vapply(c('fg_cpp_fit_fixed','fg_cpp_initial_elbo'),exists,TRUE,
                 envir=exports,inherits=FALSE)))stop('Compilation did not expose the fixed-parameter functions.')
  .fg_engine$exports <- exports
  .fg_engine$hash <- hash
  .fg_engine$backend <- list(interface='external-fixed-true-theta-E-only',
    implementation='dwLBM log-domain E kernels; no M-step code',source_md5=hash,
    Rcpp=as.character(utils::packageVersion('Rcpp')),
    RcppArmadillo=as.character(utils::packageVersion('RcppArmadillo')))
  invisible(.fg_engine$backend)
}

.fg_tree_check <- function(tree,n,name) {
  if(!is.list(tree)||is.null(tree$edges)||is.null(tree$root))stop('Invalid ',name)
  edges <- as.matrix(tree$edges)
  if(!is.numeric(edges)||!identical(dim(edges),c(n-1L,2L))||anyNA(edges)||
     any(!is.finite(edges)|edges!=floor(edges)|edges<1|edges>n)||
     anyDuplicated(edges[,2L])||any(edges[,1L]==edges[,2L]))stop('Invalid edges in ',name)
  storage.mode(edges) <- 'integer'
  roots <- setdiff(seq_len(n),edges[,2L]);root <- as.integer(tree$root)
  if(length(roots)!=1L||length(root)!=1L||is.na(root)||root!=roots)stop('Invalid root in ',name)
  parent <- integer(n);parent[edges[,2L]] <- edges[,1L]
  children <- lapply(seq_len(n),function(i)sort(edges[edges[,1L]==i,2L]))
  order <- root;seen <- rep(FALSE,n);seen[root] <- TRUE;h <- 1L
  while(h<=length(order)) {
    kids <- children[[order[h]]]
    if(length(kids)) {
      if(any(seen[kids]))stop('Cyclic ',name)
      seen[kids] <- TRUE;order <- c(order,kids)
    }
    h <- h+1L
  }
  if(length(order)!=n)stop('Disconnected ',name)
  canonical <- cbind(parent=parent[order[-1L]],child=order[-1L])
  if(!identical(unname(edges),unname(canonical)))
    stop(name,' edges must use breadth-first parent-before-child order; use dwLBM::make_tree().')
  list(m=n,root=root,order=as.integer(order),parent=parent,children=children,edges=canonical)
}

.fg_data_check <- function(data) {
  required <- c('Y','mu','A','B','sigma','row_tree','col_tree','root_row','root_col')
  if(!is.list(data)||!all(required%in%names(data)))stop('Missing fixed-parameter data fields.')
  for(nm in c('Y','mu','A','B')) {
    a <- as.matrix(data[[nm]])
    if(!is.numeric(a)||!length(a)||anyNA(a)||any(!is.finite(a)))stop('Invalid ',nm)
    storage.mode(a) <- 'double';data[[nm]] <- a
  }
  K <- nrow(data$mu);L <- ncol(data$mu)
  if(!identical(dim(data$A),c(K,K))||!identical(dim(data$B),c(L,L)))stop('Transition dimensions do not match mu.')
  for(nm in c('A','B'))if(any(data[[nm]]<=0)||max(abs(rowSums(data[[nm]])-1))>1e-10)
    stop('This fixed-parameter diagnostic requires positive normalized ',nm)
  for(nm in c('root_row','root_col')) {
    a <- as.numeric(data[[nm]]);expected <- if(nm=='root_row')K else L
    if(length(a)!=expected||anyNA(a)||any(!is.finite(a)|a<=0)||abs(sum(a)-1)>1e-10)
      stop('Invalid ',nm)
    data[[nm]] <- a
  }
  if(!is.numeric(data$sigma)||length(data$sigma)!=1L||!is.finite(data$sigma)||data$sigma<=0)
    stop('Invalid fixed sigma.')
  data$row_tree <- .fg_tree_check(data$row_tree,nrow(data$Y),'row_tree')
  data$col_tree <- .fg_tree_check(data$col_tree,ncol(data$Y),'col_tree')
  data
}

.fg_initial_check <- function(initial,data) {
  if(!is.list(initial)||is.null(initial$tau)||is.null(initial$eta))stop('Initial distribution requires tau and eta.')
  expected <- list(tau=c(nrow(data$Y),nrow(data$mu)),eta=c(ncol(data$Y),ncol(data$mu)))
  for(nm in names(expected)) {
    a <- as.matrix(initial[[nm]])
    if(!is.numeric(a)||!identical(dim(a),expected[[nm]])||anyNA(a)||
       any(!is.finite(a)|a<0)||max(abs(rowSums(a)-1))>1e-10)stop('Invalid initial ',nm)
    storage.mode(a) <- 'double';initial[[nm]] <- a
  }
  initial
}

.fg_control <- function(cfg) {
  defaults <- list(max_iter=1000L,min_iter=10L,patience=5L,tol=1e-8,
                   numerical_tol=1e-10,progress_every=0L)
  for(nm in intersect(names(defaults),names(cfg)))defaults[[nm]] <- cfg[[nm]]
  for(nm in c('max_iter','min_iter','patience','progress_every')) {
    x <- defaults[[nm]];lower <- if(nm=='progress_every')0L else if(nm=='min_iter')2L else 1L
    if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x!=floor(x)||x<lower)stop('Invalid ',nm)
    defaults[[nm]] <- as.integer(x)
  }
  if(defaults$max_iter<defaults$min_iter)stop('max_iter is smaller than min_iter.')
  for(nm in c('tol','numerical_tol'))if(!is.numeric(defaults[[nm]])||length(defaults[[nm]])!=1L||
    !is.finite(defaults[[nm]])||defaults[[nm]]<=0)stop('Invalid ',nm)
  for(nm in intersect(c('kappa_X','kappa_Z'),names(cfg)))
    if(length(cfg[[nm]])!=1L||is.na(cfg[[nm]])||cfg[[nm]]!=1)stop('This gap diagnostic fixes both kappas at 1.')
  defaults
}

.fg_args <- function(data,initial) list(Y=data$Y,mu=data$mu,A=data$A,B=data$B,
  pi=data$root_row,omega=data$root_col,tau=initial$tau,eta=initial$eta,
  row_tree=data$row_tree,col_tree=data$col_tree,sigma=data$sigma)

fg_initial_elbo <- function(data,initial) {
  if(!exists('exports',envir=.fg_engine,inherits=FALSE))stop('Call fg_load_engine() first.')
  data <- .fg_data_check(data);initial <- .fg_initial_check(initial,data)
  do.call(.fg_engine$exports$fg_cpp_initial_elbo,.fg_args(data,initial))
}

fg_fit_fixed <- function(data,initial,method,cfg) {
  if(!exists('exports',envir=.fg_engine,inherits=FALSE))stop('Call fg_load_engine() first.')
  if(!is.character(method)||length(method)!=1L||!method%in%c('DW-MF-VEM','DW-S-VEM'))stop('Invalid method.')
  data <- .fg_data_check(data);initial <- .fg_initial_check(initial,data)
  ctl <- .fg_control(cfg);begin <- proc.time()[['elapsed']]
  f <- do.call(.fg_engine$exports$fg_cpp_fit_fixed,
               c(.fg_args(data,initial),list(method=method,control=ctl)))
  f$elapsed_sec <- unname(proc.time()[['elapsed']]-begin)
  f$trace <- as.data.frame(f$trace_matrix);f$trace_matrix <- NULL
  names(f$trace) <- c('iteration','elbo_before','elbo_after_row','elbo','delta_row','delta_col','relative_change','stable_count')
  f$trace$iteration <- as.integer(f$trace$iteration);f$trace$stable_count <- as.integer(f$trace$stable_count)
  names(f$components) <- names(f$initial_components) <-
    c('emission','row_prior','col_prior','row_entropy','col_entropy')
  f$components <- as.numeric(f$components) |> stats::setNames(names(f$components))
  f$initial_components <- as.numeric(f$initial_components) |> stats::setNames(names(f$initial_components))
  for(nm in c('pi','omega','logpi','logomega'))f$theta[[nm]] <- as.numeric(f$theta[[nm]])
  same <- function(x,y)isTRUE(all.equal(x,y,tolerance=0,check.attributes=FALSE))
  if(!same(f$theta$mu,data$mu)||!same(f$theta$A,data$A)||!same(f$theta$C,data$B)||
     !same(f$theta$sigma,data$sigma)||!same(f$theta$pi,data$root_row)||!same(f$theta$omega,data$root_col)||
     !isTRUE(f$fixed_parameters)||f$m_steps!=0L)stop('The fixed-parameter invariant failed.')
  f$method <- method;f$K <- nrow(data$mu);f$L <- ncol(data$mu)
  f$family <- 'gaussian';f$variant <- if(method=='DW-S-VEM')'S' else 'MF'
  f$control <- ctl;f$kappa_X <- f$kappa_Z <- 1
  f$criterion_name <- 'ELBO_at_common_true_parameters'
  f$backend <- .fg_engine$backend
  f
}


# Clustering metrics

# Fixed-true-parameter variational inference diagnostics. No fitting occurs here.
# All primary MF/S records must be evaluated at one common theta0 for each data set.

fg_check_labels <- function(a,b) {
  if(length(a)!=length(b)||!length(a)||anyNA(a)||anyNA(b))
    stop('Partitions must have the same positive length and no missing labels.')
  invisible(TRUE)
}
fg_metrics <- function(x,z,fit) {
  if(is.null(fit$z_map)||is.null(fit$w_map))stop('Joint MAP labels are required.')
  xh <- as.vector(fit$z_map);zh <- as.vector(fit$w_map)
  xm <- if(is.null(fit$row_labels))max.col(fit$tau,ties.method='first') else as.vector(fit$row_labels)
  zm <- if(is.null(fit$col_labels))max.col(fit$eta,ties.method='first') else as.vector(fit$col_labels)
  fg_check_labels(x, xh)
  fg_check_labels(z, zh)
  fg_check_labels(x, xm)
  fg_check_labels(z, zm)
  ans <- c(ARI_row=adjusted_rand(x,xh),ARI_col=adjusted_rand(z,zh),CARI=coclustering_ari(x,z,xh,zh),
    ARI_row_marginal=adjusted_rand(x,xm),ARI_col_marginal=adjusted_rand(z,zm),
    CARI_marginal=coclustering_ari(x,z,xm,zm),used_K=length(unique(xh)),used_L=length(unique(zh)),
    used_K_marginal=length(unique(xm)),used_L_marginal=length(unique(zm)))
  ans
}


# Study workflow

# No exact likelihood/posterior enumeration occurs anywhere in this workflow.
lk_empty_record <- function(st,method,cfg) data.frame(
  m=cfg$m,n=cfg$n,p=st$p,r=st$r,rep=st$repetition,method=method,
  n_repetitions_requested=cfg$replications,success=FALSE,converged=FALSE,elbo=NA_real_,
  ARI_row=NA_real_,ARI_col=NA_real_,CARI=NA_real_,ARI_row_marginal=NA_real_,
  ARI_col_marginal=NA_real_,CARI_marginal=NA_real_,used_K=NA_integer_,used_L=NA_integer_,
  used_K_marginal=NA_integer_,used_L_marginal=NA_integer_,iterations=NA_integer_,
  fit_sec=NA_real_,init_sec_total=NA_real_,alignment_sec_total=NA_real_,
  all_starts_sec=NA_real_,total_fitting_sec=NA_real_,selected_start=NA_integer_,
  n_starts_success=0L,n_starts_requested=if(method=='DW-S-from-MF')1L else cfg$n_starts,
  true_used_K=length(unique(st$data$x)),true_used_L=length(unique(st$data$z)),
  fixed_parameters=TRUE,m_steps=0L,diagnostic=method=='DW-S-from-MF',
  common_target_hash=st$common_target_hash,dataset_seed=st$data$seed,
  error='',stringsAsFactors=FALSE)
lk_record <- function(st,method,cfg) {
  rec<-lk_empty_record(st,method,cfg)
  total<-function(xs,field='elapsed_sec')sum(vapply(xs,function(x)if(is.null(x)||is.null(x[[field]]))0 else x[[field]],0.0))
  if(method=='DW-S-from-MF') {
    a<-st$diagnostic;best<-if(!is.null(a)&&isTRUE(a$success))1L else NA_integer_
    rec$n_starts_success<-as.integer(!is.na(best));rec$all_starts_sec<-if(is.null(a))0 else a$elapsed_sec
    rec$init_sec_total<-rec$alignment_sec_total<-0
  } else {
    xs<-st$fits[[method]];best<-lk_best(st,method)
    rec$n_starts_success<-sum(vapply(xs,function(x)!is.null(x)&&isTRUE(x$success),TRUE))
    a<-if(is.na(best))NULL else xs[[best]]
    rec$init_sec_total<-total(st$initials,'raw_elapsed_sec')
    rec$alignment_sec_total<-total(st$initials,'alignment_elapsed_sec')
    rec$all_starts_sec<-total(xs)
  }
  rec$total_fitting_sec<-rec$init_sec_total+rec$alignment_sec_total+rec$all_starts_sec
  if(is.na(best)) {
    rec$error<-if(method=='DW-S-from-MF'&&!is.null(a))a$error else 'No successful finite start'
    return(rec)
  }
  f<-a$value;rec$success<-TRUE;rec$converged<-isTRUE(f$converged)
  rec$elbo<-f$elbo;rec$iterations<-f$iterations;rec$fit_sec<-a$elapsed_sec;rec$selected_start<-best
  # Exact-posterior error measures are deliberately not part of the large-sample schema.
  metrics<-fg_metrics(st$data$x,st$data$z,f)
  for(nm in intersect(names(metrics),names(rec)))rec[[nm]]<-metrics[[nm]]
  rec
}
lk_start_records <- function(st,cfg) {
  rows<-list()
  for(method in names(st$fits))for(s in seq_len(cfg$n_starts)) {
    a<-st$fits[[method]][[s]];ini<-st$initials[[s]];if(is.null(a))next
    ok<-isTRUE(a$success);f<-a$value
    rows[[length(rows)+1L]]<-data.frame(m=cfg$m,n=cfg$n,p=st$p,r=st$r,rep=st$repetition,
      method=method,start=s,seed=fg_seed(cfg,st$ip,st$ir,st$repetition,s),
      success=ok,converged=if(ok)isTRUE(f$converged)else FALSE,
      elbo=if(ok)f$elbo else NA_real_,iterations=if(ok)f$iterations else NA_integer_,fit_sec=a$elapsed_sec,
      initial_elbo=if(isTRUE(ini$success))ini$value$alignment$initial_elbo else NA_real_,
      init_sec=if(is.null(ini$raw_elapsed_sec))0 else ini$raw_elapsed_sec,
      alignment_sec=if(is.null(ini$alignment_elapsed_sec))0 else ini$alignment_elapsed_sec,
      common_target_hash=st$common_target_hash,fixed_parameters=TRUE,m_steps=0L,
      error=a$error,warnings=a$warnings,init_warnings=ini$warnings,stringsAsFactors=FALSE)
  }
  if(length(rows))do.call(rbind,rows)else NULL
}
lk_summary_cache <- function(st,cfg,path,record_hash) {
  methods<-names(st$fits)
  if(!all(vapply(st$fits,function(xs)all(vapply(xs,Negate(is.null),TRUE)),TRUE)))return(invisible(NULL))
  records<-lapply(methods,function(method)lk_record(st,method,cfg))
  if(cfg$warm_start_diagnostic&&!is.null(st$diagnostic))records[[length(records)+1L]]<-lk_record(st,'DW-S-from-MF',cfg)
  info<-file.info(path)
  fg_save(list(protocol=st$signature,record_hash=record_hash,checkpoint_size=unname(info$size),
    checkpoint_mtime=as.numeric(info$mtime),records=do.call(rbind,records),starts=lk_start_records(st,cfg)),
    sub('[.]rds$','.summary.rds',path))
}
lk_record_hash <- function()fg_hash(list(body(lk_record),body(lk_empty_record),body(lk_start_records),
  body(fg_metrics),body(adjusted_rand),body(coclustering_ari),body(choose2)))
lk_collect_one <- function(out,cfg=NULL) {
  manifest<-fg_read(file.path(out,'manifest.rds'))
  if(is.null(cfg))cfg<-manifest$settings
  paths<-list.files(file.path(out,'checkpoints'),pattern='^rep[0-9]+[.]rds$',recursive=TRUE,full.names=TRUE)
  backups<-list.files(file.path(out,'checkpoints'),pattern='^rep[0-9]+[.]rds[.]bak$',recursive=TRUE,full.names=TRUE)
  for(b in backups)if(!file.exists(sub('[.]bak$','',b)))fg_read(sub('[.]bak$','',b))
  paths<-sort(unique(c(paths,sub('[.]bak$','',backups))))
  if(!length(paths))return(NULL)
  record_hash<-lk_record_hash();records<-starts<-list()
  for(path in paths) {
    sidecar<-sub('[.]rds$','.summary.rds',path);info<-file.info(path)
    cached<-if(fg_exists(sidecar))fg_read(sidecar)else NULL
    valid<-!is.null(cached)&&identical(cached$protocol,manifest$signature)&&identical(cached$record_hash,record_hash)&&
      identical(cached$checkpoint_size,unname(info$size))&&identical(cached$checkpoint_mtime,as.numeric(info$mtime))
    if(!valid){
      st<-fg_read(path)
      if(!identical(st$signature,manifest$signature))stop('Checkpoint does not match its experiment manifest: ',path)
      if(!all(vapply(st$fits,function(xs)all(vapply(xs,Negate(is.null),TRUE)),TRUE)))next
      lk_summary_cache(st,cfg,path,record_hash);cached<-fg_read(sidecar)
    }
    records[[length(records)+1L]]<-cached$records
    if(!is.null(cached$starts))starts[[length(starts)+1L]]<-cached$starts
  }
  if(!length(records))return(NULL)
  records<-do.call(rbind,records);starts<-if(length(starts))do.call(rbind,starts)else NULL
  lk_report(records,starts,file.path(out,'reports'),cfg)
  list(records=records,starts=starts,cfg=cfg)
}
lk_run <- function(root,m,overrides=list()) {
  set<-lk_settings(root,m,overrides);cfg<-set$cfg;out<-set$out
  dir.create(out,recursive=TRUE,showWarnings=FALSE);lock<-file.path(out,'.running')
  if(!dir.create(lock,showWarnings=FALSE))stop('This size already has a running lock: ',lock,
    '\nIf an earlier session terminated, confirm it has stopped before removing this lock directory.')
  writeLines(c(paste('pid',Sys.getpid()),as.character(Sys.time())),file.path(lock,'owner.txt'))
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  backend <- fg_load_engine(root)
  semantic<-cfg[setdiff(names(cfg),c('resume','retry_failed','output_dir','report_every'))]
  sources <- c(file.path(root, c('R/fixed_e.R','src/fixed_e.cpp')),
                       file.path(dirname(root), 'simulations','R',c('data_generation.R','topology.R','numerics.R')))
  signature<-fg_hash(list(protocol='large-fixed-true-theta-E-only-v1',settings=semantic,backend=backend,code=unname(tools::md5sum(sources))))
  manifest<-file.path(out,'manifest.rds')
  if(fg_exists(manifest)){
    old<-fg_read(manifest)
    if(!identical(old$signature,signature))stop('Inference settings/source changed. Choose a new output_dir; incompatible results are not reused.')
    if(!cfg$resume)stop('Output exists. Use resume=TRUE or a new output_dir.')
  } else fg_save(list(signature=signature,settings=study_settings(cfg),session=study_runtime_info(),
      protocol='Common TRUE theta; E-only; no M steps; no exact evidence enumeration',
      engine=backend, full_vem_called=FALSE,absolute_gap_available=FALSE),manifest)
  capture.output(dput(study_settings(cfg)),file=file.path(out,'settings.txt'))
  capture.output(study_runtime_info(),file=file.path(out,'sessionInfo.txt'))
  methods<-c('DW-MF-VEM','DW-S-VEM');N<-length(cfg$p_values)*length(cfg$r_values)*cfg$replications
  cat(sprintf('Large common-parameter inference: %dx%d, K=L=3; %d data sets; %d primary starts.\n',m,m,N,2L*N*cfg$n_starts))
  cat('Delta_KL = ELBO_S - ELBO_MF; positive favors S. Absolute gaps are not calculated.\n')
  if(cfg$warm_start_diagnostic)cat(N,'extra S-from-MF diagnostics, reported separately.\n')
  record_hash<-lk_record_hash()
  for(ip in seq_along(cfg$p_values))for(ir in seq_along(cfg$r_values))for(rep in seq_len(cfg$replications)) {
    p<-cfg$p_values[ip];r<-cfg$r_values[ir]
    path<-file.path(out,'checkpoints',sprintf('p%02d_r%02d',ip,ir),sprintf('rep%03d.rds',rep))
    dirty<-FALSE
    if(fg_exists(path)){
      st<-fg_read(path);if(!identical(st$signature,signature))stop('Incompatible checkpoint: ',path)
    } else {
      d<-fg_generate(cfg,p,r,fg_seed(cfg,ip,ir,rep))
      target<-fg_hash(d[c('Y','mu','A','B','sigma','root_row','root_col','row_tree','col_tree')])
      st<-list(signature=signature,common_target_hash=target,ip=ip,ir=ir,p=p,r=r,repetition=rep,data=d,
        initials=vector('list',cfg$n_starts),fits=setNames(lapply(methods,function(x)vector('list',cfg$n_starts)),methods),diagnostic=NULL)
      fg_save(st,path);dirty<-TRUE
    }
    for(s in seq_len(cfg$n_starts)) {
      ini<-st$initials[[s]]
      if(is.null(ini)||(cfg$retry_failed&&!isTRUE(ini$success))){
        seed<-fg_seed(cfg,ip,ir,rep,s);raw<-fg_capture(fg_initial(st$data$Y,cfg,seed))
        if(isTRUE(raw$success)){
          ini<-fg_capture(fg_align_initial(st$data,raw$value))
          ini$raw_elapsed_sec<-raw$elapsed_sec;ini$alignment_elapsed_sec<-ini$elapsed_sec
          ww<-c(raw$warnings,ini$warnings);ini$warnings<-paste(ww[nzchar(ww)],collapse=' | ')
          ini$elapsed_sec<-ini$raw_elapsed_sec+ini$alignment_elapsed_sec
        } else {ini<-raw;ini$raw_elapsed_sec<-raw$elapsed_sec;ini$alignment_elapsed_sec<-0}
        ini$seed<-seed;st$initials[[s]]<-ini;fg_save(st,path);dirty<-TRUE
      }
      for(method in methods){
        a<-st$fits[[method]][[s]]
        if(!is.null(a)&&(!cfg$retry_failed||isTRUE(a$success)))next
        cat(sprintf('m=n=%d p=%.6g r=%.2g rep=%03d start=%d %s E-only\n',m,p,r,rep,s,method))
        if(!isTRUE(ini$success))a<-list(success=FALSE,value=NULL,error=paste('Initialization failed:',ini$error),warnings='',elapsed_sec=0)
        else a<-fg_capture({f<-fg_fit_fixed(st$data,ini$value,method,cfg);lk_check_fit(f,st$data,cfg);f})
        st$fits[[method]][[s]]<-a;fg_save(st,path);dirty<-TRUE
      }
    }
    if(cfg$warm_start_diagnostic){
      best<-lk_best(st,'DW-MF-VEM')
      warm_sig<-if(is.na(best))'no-successful-MF'else fg_hash(st$fits[['DW-MF-VEM']][[best]]$value[c('tau','eta','elbo')])
      if(is.null(st$diagnostic)||!identical(st$diagnostic$source_signature,warm_sig)||
         (cfg$retry_failed&&!isTRUE(st$diagnostic$success))){
        if(is.na(best))a<-list(success=FALSE,value=NULL,error='No successful MF fit for diagnostic',warnings='',elapsed_sec=0)
        else {
          mf<-st$fits[['DW-MF-VEM']][[best]]$value
          a<-fg_capture({
            f<-fg_fit_fixed(st$data,list(tau=mf$tau,eta=mf$eta),'DW-S-VEM',cfg);lk_check_fit(f,st$data,cfg)
            if(f$elbo<mf$elbo-cfg$numerical_tol*(1+abs(mf$elbo)))stop('S-from-MF decreased the common ELBO.')
            f$source_MF_elbo<-mf$elbo;f$source_MF_start<-best;f
          })
        }
        a$source_signature<-warm_sig;st$diagnostic<-a;fg_save(st,path);dirty<-TRUE
      }
    }
    sidecar<-sub('[.]rds$','.summary.rds',path)
    if(dirty||!fg_exists(sidecar))lk_summary_cache(st,cfg,path,record_hash)
    if(rep%%cfg$report_every==0L||rep==cfg$replications)lk_collect_one(out,cfg)
  }
  ans<-lk_collect_one(out,cfg)
  cat('Reports saved: ',file.path(basename(out),'reports'),'\n',sep='')
  invisible(ans)
}
lk_collect_all <- function(root,output_dir='results_dw_large_fixed_kl') {
  base<-fg_path(root,output_dir);answers<-list()
  for(m in c(100L,200L,400L)){
    out<-file.path(base,sprintf('m%d_n%d',m,m))
    if(dir.exists(file.path(out,'.running'))){
      warning('Skipping a size with an active running lock: ',out,
        '. Collect it after the runner stops.');next
    }
    if(fg_exists(file.path(out,'manifest.rds'))){a<-lk_collect_one(out);if(!is.null(a))answers[[as.character(m)]]<-a}
  }
  if(!length(answers))stop('No completed data-set records found under ',base)
  rec<-do.call(rbind,lapply(answers,`[[`,'records'));ss<-lapply(answers,`[[`,'starts');ss<-ss[!vapply(ss,is.null,TRUE)]
  lk_report(rec,if(length(ss))do.call(rbind,ss)else NULL,file.path(base,'combined'),answers[[1]]$cfg)
  cat('Combined reports: ',file.path(basename(base),'combined'),'\n',sep='')
  invisible(rec)
}
