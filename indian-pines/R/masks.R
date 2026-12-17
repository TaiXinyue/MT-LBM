ip_generate_mask <- function(n,p,fraction,seed) {
  h<-as.integer(round(p*fraction))
  if(h<1L||h>=p)stop("Each row must retain observed and hidden entries.")
  ip_init_with_seed(seed,{
    # Each row has exactly h hidden positions; redraw the whole position-only
    # mask if any column has no observed or no hidden entries.
    for(attempt in seq_len(1000L)) {
      chosen<-t(vapply(seq_len(n),function(i)sample.int(p,h,replace=FALSE),integer(h)))
      hold<-as.integer(rep(seq_len(n),each=h)+(as.vector(t(chosen))-1L)*n)
      held_col<-tabulate((hold-1L)%/%n+1L,nbins=p)
      if(all(held_col>0L & held_col<n))return(list(holdout=sort(hold),seed=seed,
        n=n,p=p,hidden_per_row=h,attempt=attempt,held_col=held_col))
    }
    stop("Could not construct a valid mask.")
  })
}
ip_observed <- function(mask) {o<-matrix(TRUE,mask$n,mask$p);o[mask$holdout]<-FALSE;o}
ip_get_masks <- function(d,cfg,base,manifest) {
  folder<-file.path(base,"shared","masks");dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  lock<-ip_lock(file.path(folder,"LOCK"),wait=TRUE);on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  rows<-vector("list",cfg$n_masks)
  for(b in seq_len(cfg$n_masks)) {
    path<-file.path(folder,sprintf("b%02d.rds",b));a<-ip_read_checkpoint(path)
    spec<-list(manifest=manifest$id,index=b,seed=ip_seed(cfg,"mask",b))
    if(!is.null(a)&&!identical(a$spec,spec))stop("Mask cache mismatch: ",path)
    if(is.null(a)) {a<-list(spec=spec,mask=ip_generate_mask(nrow(d$Y),ncol(d$Y),cfg$missing_fraction,spec$seed));ip_atomic_rds(a,path)}
    mask<-a$mask
    rows[[b]]<-data.frame(mask=b,seed=mask$seed,hidden=length(mask$holdout),
      total=mask$n*mask$p,hidden_fraction=length(mask$holdout)/(mask$n*mask$p),
      min_observed_per_row=mask$p-mask$hidden_per_row,min_observed_per_col=min(mask$n-mask$held_col),
      min_hidden_per_row=mask$hidden_per_row,min_hidden_per_col=min(mask$held_col),
      sha256=ip_hash(mask$holdout),redraw_attempts=mask$attempt)
  }
  ip_csv(ip_bind(rows),file.path(base,"shared","mask_diagnostics.csv"))
  folder
}

ip_get_initials <- function(d,observed,phase,index,init_group,cfg,base,manifest) {
  code<-ip_init_code(init_group);ns<-if(phase=="final")cfg$final_n_starts else cfg$n_starts
  folder<-file.path(base,"shared","initials",code,if(phase=="final")sprintf("f%02d",index)else sprintf("b%02d",index))
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  lock<-ip_lock(file.path(folder,"LOCK"),wait=TRUE,timeout=1800);on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  records<-vector("list",ns);features<-NULL
  for(s in seq_len(ns)) {
    spec<-list(manifest=manifest$id,phase=phase,index=index,init_group=init_group,start=s,
      # The published protocol assigned seed group 2 to GSC-GSC.
      seed=ip_seed(cfg,phase,index,s,group=2L))
    path<-file.path(folder,sprintf("s%d.rds",s));a<-if(cfg$resume)ip_read_checkpoint(path)else NULL
    if(!is.null(a)&&!identical(a$spec,spec))stop("Initialization cache mismatch: ",path)
    if(is.null(a)||(cfg$retry_failed&&!isTRUE(a$success))) {
      if(is.null(features)) {
        conf<-cfg;conf$init_groups<-init_group
        features<-ip_init_features(d$Y,observed,conf)
        ip_atomic_rds(features$metadata,file.path(folder,"feature_metadata.rds"))
      }
      cap<-ip_capture(ip_make_initial(features,init_group,cfg$K,cfg$L,spec$seed,cfg$init_softness))
      v<-cap$value
      if(!is.null(v)){v$tau<-NULL;v$eta<-NULL}
      a<-list(spec=spec,success=!is.null(v),value=v,error=cap$error,warnings=cap$warnings,
        seconds=cap$seconds,preprocessing_sec=features$metadata$preprocessing_sec)
      ip_atomic_rds(a,path)
    }
    records[[s]]<-a
  }
  records
}
