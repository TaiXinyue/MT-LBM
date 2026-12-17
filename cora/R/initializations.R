# Reused from the previous phase-1 experiment (GPL-3).
unit_rows <- function(X) {
  if(!inherits(X,'Matrix'))X<-Matrix::Matrix(X,sparse=TRUE)
  norms<-sqrt(Matrix::rowSums(X^2))
  if(any(!is.finite(norms)|norms<=0))stop('Spherical k-means requires nonzero finite vectors')
  Matrix::Diagonal(x=1/norms)%*%X
}

# Spherical Lloyd: normalized centroids and cosine assignments; one internal start.
# Empty clusters are repaired deterministically using poorly represented points.
spherical_kmeans <- function(X,K,nstart=1L,max_iter=200L,tol=1e-6) {
  X<-unit_rows(X);n<-nrow(X)
  if(K<1||K>n||nstart<1)stop('Invalid spherical k-means dimensions')
  one_run<-function() {
    chosen<-integer(K);chosen[1]<-sample.int(n,1)
    nearest<-pmax(0,1-as.numeric(X%*%Matrix::t(X[chosen[1],,drop=FALSE])))
    if(K>1L)for(k in 2:K) {
      nearest[chosen[seq_len(k-1L)]]<-0
      if(sum(nearest)<=1e-14)stop('Too few distinct spherical directions')
      chosen[k]<-sample.int(n,1,prob=nearest)
      nearest<-pmin(nearest,pmax(0,1-as.numeric(X%*%Matrix::t(X[chosen[k],,drop=FALSE]))))
    }
    centers<-as.matrix(X[chosen,,drop=FALSE]);previous<-NULL;old_obj<--Inf
    trace<-numeric();converged<-FALSE;repairs<-0L
    for(it in seq_len(max_iter)) {
      scores<-as.matrix(X%*%Matrix::t(centers));z<-max.col(scores,ties.method='first');size<-tabulate(z,K)
      for(k in which(size==0)) {
        candidates<-which(size[z]>1L)
        if(!length(candidates))stop('Cannot repair empty spherical cluster')
        fit<-scores[cbind(candidates,z[candidates])];i<-candidates[which.min(fit)]
        size[z[i]]<-size[z[i]]-1L;z[i]<-k;size[k]<-1L;repairs<-repairs+1L
      }
      Q<-Matrix::sparseMatrix(i=seq_len(n),j=z,x=1,dims=c(n,K))
      S<-as.matrix(Matrix::crossprod(Q,X));norms<-sqrt(rowSums(S^2))
      if(any(norms<=0))stop('Zero spherical centroid')
      centers<-S/norms;obj<-sum(norms);trace[it]<-obj
      if((!is.null(previous)&&identical(z,previous))||
         (is.finite(old_obj)&&abs(obj-old_obj)/(1+abs(old_obj))<tol)) {converged<-TRUE;break}
      previous<-z;old_obj<-obj
    }
    list(z=z,objective=obj,iterations=it,converged=converged,empty_repairs=repairs,trace=trace)
  }
  best<-NULL;records<-list()
  for(s in seq_len(nstart)) {
    a<-capture_task(one_run())
    records[[s]]<-data.frame(internal_start=s,success=!is.null(a$value),
      objective=if(is.null(a$value))NA_real_ else a$value$objective,
      iterations=if(is.null(a$value))NA_integer_ else a$value$iterations,
      converged=if(is.null(a$value))NA else a$value$converged,error=a$error)
    if(!is.null(a$value)&&(is.null(best)||a$value$objective>best$objective))best<-a$value
  }
  if(is.null(best))stop('All spherical k-means internal restarts failed')
  best$internal_starts<-bind_rows(records);best
}

# Original initializer procedures and seed namespace, with one internal start.
group_axes <- function(group) {
  if (!group %in% c("Graph-SKM-SKM", "G-SKM--SKM"))
    stop("Unsupported Cora initialization group: ", group)
  c("Graph-SKM", "SKM")
}

initial_axis <- function(d,axis,kind,G,rep,start,cfg,out,code_id) {
  if(length(start)!=1L||is.na(start)||start<1L||start>cfg$n_starts||start!=floor(start))
    stop('Start index must be an integer between 1 and n_starts.')
  if(length(cfg$init_nstart)!=1L||is.na(cfg$init_nstart)||cfg$init_nstart!=1L)
    stop('This comparison requires init_nstart=1.')
  seed<-seed_key(cfg$seed,d$name,d$min_df,axis,kind,G,rep,start,'hlbm-comparison-v1')
  spec<-list(data=d$signature,axis=axis,kind=kind,G=G,seed=seed,nstart=cfg$init_nstart,
    skm_max_iter=cfg$skm_max_iter,skm_tol=cfg$skm_tol,code=code_id)
  id<-object_id(spec);path<-file.path(out,'init',paste0(substr(id,1,16),'.rds'))
  old<-if(isTRUE(cfg$resume))read_checkpoint(path)else NULL
  if(!is.null(old)) {
    if(!identical(old$spec,spec))stop('Initial-value cache mismatch.')
    # A cached failure is a recorded outcome, never an implicit restart.
    return(old)
  }
  cap<-capture_task(with_seed(seed,{
    X<-if(axis=='row')d$Y else Matrix::t(d$Y)
    if(kind=='Graph-SKM'){stopifnot(axis=='row');X<-d$H}
    a<-spherical_kmeans(X,G,cfg$init_nstart,cfg$skm_max_iter,cfg$skm_tol)
    if(length(unique(a$z))!=G)stop('Initial partition has empty classes.')
    a
  }))
  ans<-c(list(spec=spec,id=id,seed=seed),cap);atomic_rds(ans,path);ans
}

initial_pair <- function(d,task,start=1L,cfg,out,code_id) {
  group<-as.character(task$init_group)
  if(identical(group,'G-SKM--SKM'))group<-'Graph-SKM-SKM'
  axes<-group_axes(group)
  r<-initial_axis(d,'row',axes[1],task$K,task$repetition,start,cfg,out,code_id)
  c<-initial_axis(d,'col',axes[2],task$L,task$repetition,start,cfg,out,code_id)
  if(is.null(r$value)||is.null(c$value))stop('Initialization failed: ',r$error,'; ',c$error)
  z<-r$value$z;w<-c$value$z;e<-cfg$init_softness
  if(length(e)!=1L||is.na(e)||e!=.05)stop('This comparison requires init_softness=0.05.')
  # Uniform deterministic softening only; no additional random perturbation.
  q<-(1-e)*one_hot(z,task$K)+e/task$K;p<-(1-e)*one_hot(w,task$L)+e/task$L
  list(tau=q,eta=p,z=z,w=w,id=object_id(list(q,p)),row_seed=r$seed,col_seed=c$seed,
    actual_init_group=group,
    row_converged=if(is.null(r$value$converged))NA else r$value$converged,
    col_converged=if(is.null(c$value$converged))NA else c$value$converged,
    row_iterations=if(is.null(r$value$iterations))NA_integer_ else r$value$iterations,
    col_iterations=if(is.null(c$value$iterations))NA_integer_ else c$value$iterations,
    initialization_sec=r$seconds+c$seconds,
    warnings=paste(Filter(nzchar,c(r$warnings,c$warnings)),collapse=' | '),
    objective=r$value$objective+c$value$objective)
}
