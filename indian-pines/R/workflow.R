# GSC-GSC full-data fits and the two method-specific SHARP grids.
ip_control <- function(cfg) cfg[c("max_iter","min_iter","patience","tol")]
ip_labels <- function(fit,axis) {
  names<-if(axis=="row")c("row_labels","z")else c("col_labels","w")
  for(n in names)if(!is.null(fit[[n]]))return(as.integer(fit[[n]]))
  q<-fit[[if(axis=="row")"tau" else "eta"]]
  if(is.null(q))return(NULL)
  max.col(q,ties.method="first")
}
ip_objective <- function(fit) {
  if(is.null(fit))return(NA_real_)
  if(!is.null(fit$selection_value))as.numeric(fit$selection_value)else as.numeric(fit$elbo)
}
ip_valid_labels <- function(z,n,G) is.numeric(z)&&length(z)==n&&all(is.finite(z))&&all(z==floor(z))&&all(z>=1&z<=G)

ip_fit_task <- function(d,observed,initials,method,init_group,g,phase,index,cfg,out,manifest) {
  folder<-file.path(out,if(phase=="final")"full"else "fits",sprintf("g%02d",g$grid_id),
                    sprintf(if(phase=="final")"r%02d"else "b%02d",index))
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  spec<-list(manifest=manifest$id,method=method,init_group=init_group,grid=as.list(g),phase=phase,index=index)
  rows<-vector("list",length(initials));best<-NULL;best_start<-NA_integer_
  for(s in seq_along(initials)) {
    path<-file.path(folder,sprintf("s%d.rds",s));a<-if(cfg$resume)ip_read_checkpoint(path)else NULL
    if(!is.null(a)&&!identical(a$spec,spec))stop("Fit checkpoint mismatch: ",path)
    if(is.null(a)||(cfg$retry_failed&&!isTRUE(a$row$success))) {
      ini<-initials[[s]]
      message("IndianPines Gaussian ",method," ",init_group," ",phase," ",index,
        " kappa_X=",g$kappa_X," kappa_Z=",g$kappa_Z," start ",s,"/",length(initials))
      cap<-ip_capture({
        if(!isTRUE(ini$success))stop("Initialization failed: ",ini$error)
        v<-ini$value
        init<-list(tau=ip_initial_memberships(v$row_labels,cfg$K,cfg$init_softness),
                   eta=ip_initial_memberships(v$col_labels,cfg$L,cfg$init_softness))
        fit<-engine_fit(d$Y,cfg$K,cfg$L,init,method,d$row_tree,d$col_tree,
          g$kappa_X,g$kappa_Z,mask=if(phase=="final")NULL else observed,
          control=ip_control(cfg),compact=phase!="final")
        fit$row_labels<-ip_labels(fit,"row");fit$col_labels<-ip_labels(fit,"col");fit$init_group<-init_group
        if(length(ip_objective(fit))!=1L||!is.finite(ip_objective(fit))||
           !ip_valid_labels(fit$row_labels,nrow(d$Y),cfg$K)||!ip_valid_labels(fit$col_labels,ncol(d$Y),cfg$L))
          stop("Nonfinite objective or invalid fitted labels.")
        fit
      })
      f<-cap$value
      row<-data.frame(dataset="IndianPines",family="gaussian",method=method,init_group=init_group,
        K=cfg$K,L=cfg$L,grid_id=g$grid_id,kappa_X=g$kappa_X,kappa_Z=g$kappa_Z,
        phase=phase,index=index,start=s,success=!is.null(f),
        converged=if(is.null(f))NA else isTRUE(f$converged),
        iterations=if(is.null(f))NA_integer_ else f$iterations,
        objective=ip_objective(f),initial_seed=ini$spec$seed,
        row_seed=if(is.null(ini$value))NA_integer_ else ini$value$row_seed,
        col_seed=if(is.null(ini$value))NA_integer_ else ini$value$col_seed,
        initialization_sec=ini$seconds,fit_sec=cap$seconds,error=cap$error,
        warnings=paste(unique(c(ini$warnings,unlist(ini$value$metadata$warnings),cap$warnings)),collapse=" | "),
        stringsAsFactors=FALSE)
      a<-list(spec=spec,row=row,fit=f)
      # Perturbation candidates are compact; each final candidate is saved in
      # full so an interruption before selected.rds cannot lose memberships.
      disk<-a;if(phase!="final"&&!is.null(disk$fit))disk$fit<-engine_compact(disk$fit)
      ip_atomic_rds(disk,path)
    }
    rows[[s]]<-a$row
    if(isTRUE(a$row$success)&&(is.null(best)||ip_objective(a$fit)>ip_objective(best))) {
      best<-a$fit;best_start<-s
    }
  }
  starts<-ip_bind(rows);starts$selected<-!is.na(best_start)&starts$start==best_start
  ip_csv(starts,file.path(folder,"starts.csv"))
  old_selected<-ip_read_checkpoint(file.path(folder,"selected.rds"))
  if(phase=="final"&&!is.null(best)&&is.null(best$tau)&&!is.null(old_selected)&&
     identical(old_selected$spec,spec)&&identical(old_selected$row$selected_start,best_start)&&
     identical(ip_objective(old_selected$fit),ip_objective(best))) best<-old_selected$fit
  z<-ip_labels(best,"row");w<-ip_labels(best,"col")
  row<-data.frame(dataset="IndianPines",family="gaussian",method=method,init_group=init_group,K=cfg$K,L=cfg$L,
    grid_id=g$grid_id,kappa_X=g$kappa_X,kappa_Z=g$kappa_Z,phase=phase,index=index,
    success=!is.null(best),selected_start=best_start,n_starts_requested=length(initials),
    n_starts_success=sum(starts$success),all_starts_complete=all(starts$success),
    selected_converged=!is.null(best)&&isTRUE(best$converged),
    iterations=if(is.null(best))NA_integer_ else best$iterations,objective=ip_objective(best),
    used_K=if(is.null(z))NA_integer_ else length(unique(z)),used_L=if(is.null(w))NA_integer_ else length(unique(w)),
    min_row_group_size=if(is.null(z))NA_integer_ else min(tabulate(z,cfg$K)),
    min_col_group_size=if(is.null(w))NA_integer_ else min(tabulate(w,cfg$L)),
    max_row_group_fraction=if(is.null(z))NA_real_ else max(tabulate(z,cfg$K))/length(z),
    max_col_group_fraction=if(is.null(w))NA_real_ else max(tabulate(w,cfg$L))/length(w),
    initialization_sec=sum(starts$initialization_sec),fit_all_starts_sec=sum(starts$fit_sec),
    feature_preparation_sec=max(vapply(initials,function(x)x$preprocessing_sec,0.)),
    fit_path=file.path(if(phase=="final")"full"else "fits",sprintf("g%02d",g$grid_id),
      sprintf(if(phase=="final")"r%02d"else "b%02d",index),"selected.rds"))
  row$total_sec<-row$feature_preparation_sec+row$initialization_sec+row$fit_all_starts_sec
  row$timing_note<-"shared_feature_and_initialization_cost_attributed_once_per_configuration; fit time includes every start"
  row$require_full_occupancy<-FALSE
  result<-list(spec=spec,row=row,starts=starts,fit=best,z=z,w=w)
  ip_atomic_rds(result,file.path(folder,"selected.rds"))
  result
}

ip_collect_tasks <- function(out,cfg,grid,manifest=NULL,method=NULL,init_group=NULL,report_dir=out) {
  records<-list();starts<-list()
  for(g in seq_len(nrow(grid)))for(b in seq_len(cfg$n_masks)) {
    p<-file.path(out,"fits",sprintf("g%02d",grid$grid_id[g]),sprintf("b%02d",b),"selected.rds")
    a<-ip_read_checkpoint(p)
    if(!is.null(a)){
      if(!identical(a$spec$grid,as.list(grid[g,,drop=FALSE]))||a$spec$index!=b||a$spec$phase!="perturbation"||
         (!is.null(manifest)&&!identical(a$spec$manifest,manifest$id))||
         (!is.null(method)&&!identical(a$spec$method,method))||
         (!is.null(init_group)&&!identical(a$spec$init_group,init_group)))stop("Saved task does not match current experiment: ",p)
      records[[length(records)+1L]]<-a;starts[[length(starts)+1L]]<-a$starts
    }
  }
  ip_csv(ip_bind(lapply(records,`[[`,"row")),file.path(report_dir,"perturbation_results.csv"))
  ip_csv(ip_bind(starts),file.path(report_dir,"perturbation_all_starts.csv"))
  records
}

ip_score_grid <- function(records,method,init_group,d,cfg,out,manifest,root,grid=ip_grid(cfg),cell_only=FALSE) {
  rows<-vector("list",nrow(grid))
  for(gg in seq_len(nrow(grid))) {
    g<-grid[gg,];items<-Filter(function(a)isTRUE(a$row$grid_id==g$grid_id),records)
    items<-items[order(vapply(items,function(a)a$row$index,0L))]
    r<-ip_bind(lapply(items,`[[`,"row"));valid<-Filter(function(a)
      isTRUE(a$row$success)&&ip_valid_labels(a$z,nrow(d$Y),cfg$K)&&ip_valid_labels(a$w,ncol(d$Y),cfg$L),items)
    complete<-nrow(r)==cfg$n_masks&&!anyDuplicated(r$index)&&setequal(r$index,seq_len(cfg$n_masks))
    starts_ok<-complete&&all(r$all_starts_complete)&&all(r$n_starts_success==cfg$n_starts)
    conv_ok<-complete&&all(r$selected_converged)
    q<-data.frame(dataset="IndianPines",family="gaussian",method=method,init_group=init_group,K=cfg$K,L=cfg$L,
      grid_id=g$grid_id,kappa_X=g$kappa_X,kappa_Z=g$kappa_Z,n_masks_requested=cfg$n_masks,
      n_masks_present=nrow(r),n_masks_scored=length(valid),n_starts_requested=cfg$n_masks*cfg$n_starts,
      n_starts_success=if(nrow(r))sum(r$n_starts_success)else 0L,
      n_selected_converged=if(nrow(r))sum(r$selected_converged)else 0L,
      n_masks_empty_row_groups=if(nrow(r))sum(r$used_K<cfg$K,na.rm=TRUE)else 0L,
      n_masks_empty_column_groups=if(nrow(r))sum(r$used_L<cfg$L,na.rm=TRUE)else 0L,
      require_full_occupancy=FALSE,SHARP_row=NA_real_,SHARP_col=NA_real_,SHARP_sum=NA_real_,
      row_score_status="not_computed",col_score_status="not_computed",row_score_error="",col_score_error="",
      mean_pairwise_ARI_row=NA_real_,mean_pairwise_ARI_col=NA_real_,
      consensus_backend=cfg$consensus_backend,consensus_linkage=cfg$consensus_linkage,
      eligible=FALSE,selected=FALSE,rank_eligible=NA_integer_,exclusion_reason="",stringsAsFactors=FALSE)
    spath<-file.path(out,"scores",sprintf("g%02d.rds",g$grid_id))
    spec<-list(manifest=manifest$id,method=method,init_group=init_group,grid=as.list(g),
      partitions=ip_hash(lapply(valid,function(a)list(index=a$row$index,z=a$z,w=a$w))),
      consensus_backend=cfg$consensus_backend,linkage=cfg$consensus_linkage,
      linkage_version=as.character(utils::packageVersion(if(cfg$consensus_backend=="fastcluster")"fastcluster"else "stats")),
      score_source_hash=ip_hash(vapply(c("R/scoring.R","src/sharp_counts.cpp"),function(p)digest::digest(file=file.path(root,p),algo="sha256"),"")))
    scores<-ip_read_checkpoint(spath)
    if(!is.null(scores)&&!identical(scores$spec,spec))scores<-NULL
    if(!is.null(scores)&&cfg$retry_failed&&(is.null(scores$row$value)||is.null(scores$col$value)))scores<-NULL
    if(length(valid)>=2L&&is.null(scores)) {
      message("SHARP all-pair scoring: ",method," ",init_group," (",g$kappa_X,",",g$kappa_Z,
        ") from ",length(valid)," partitions; all ",nrow(d$Y)," pixels.")
      Z<-do.call(cbind,lapply(valid,`[[`,"z"));W<-do.call(cbind,lapply(valid,`[[`,"w"))
      # Sequential axes/configurations: no dense N-by-N consensus matrix is saved.
      rr<-ip_capture(ip_sharp_consensus(Z,cfg$K,backend=cfg$consensus_backend,return_matrix=FALSE))
      gc(verbose=FALSE)
      cc<-ip_capture(ip_sharp_consensus(W,cfg$L,backend=cfg$consensus_backend,return_matrix=FALSE))
      scores<-list(spec=spec,row=rr,col=cc);ip_atomic_rds(scores,spath)
      rm(Z,W);gc(verbose=FALSE)
    }
    if(!is.null(scores))for(axis in c("row","col")) {
      cap<-scores[[axis]];v<-cap$value
      q[[paste0("SHARP_",axis)]]<-if(is.null(v))NA_real_ else v$score
      q[[paste0(axis,"_score_status")]]<-if(is.null(v))"error" else if(is.finite(v$score))"finite"else "undefined"
      q[[paste0(axis,"_score_error")]]<-if(is.null(v))cap$error else if(is.null(v$score_error))""else v$score_error
      q[[paste0("mean_pairwise_ARI_",axis)]]<-if(is.null(v))NA_real_ else v$mean_pairwise_ARI
      q[[paste0(axis,"_score_sec")]]<-cap$seconds
      q[[paste0(axis,"_linkage_version")]]<-if(is.null(v))NA_character_ else v$linkage_engine_version
    }
    if(all(is.finite(c(q$SHARP_row,q$SHARP_col))))q$SHARP_sum<-q$SHARP_row+q$SHARP_col
    reasons<-character()
    if(!complete||length(valid)!=cfg$n_masks)reasons<-c(reasons,"incomplete_valid_perturbations")
    if(!starts_ok)reasons<-c(reasons,"not_all_starts_successful")
    if(!conv_ok)reasons<-c(reasons,"retained_fit_not_converged")
    if(!is.finite(q$SHARP_row))reasons<-c(reasons,"row_score_not_finite")
    if(!is.finite(q$SHARP_col))reasons<-c(reasons,"column_score_not_finite")
    q$exclusion_reason<-paste(reasons,collapse="; ");q$eligible<-!length(reasons)
    rows[[gg]]<-q
    if (cell_only) {
      ip_csv(q, file.path(out,"cells",sprintf("g%02d",g$grid_id),"SHARP_cell.csv"))
      return(invisible(q))
    }
  }
  tab<-ip_bind(rows);eligible<-which(tab$eligible)
  if(length(eligible)) {
    idx<-eligible[order(-tab$SHARP_sum[eligible],tab$kappa_X[eligible],tab$kappa_Z[eligible])]
    tab$rank_eligible[idx]<-seq_along(idx);tab$selected[idx[1L]]<-TRUE
    selected<-tab[idx[1L],,drop=FALSE];selected$selection_status<-"selected"
  } else {
    selected<-data.frame(dataset="IndianPines",family="gaussian",method=method,init_group=init_group,K=cfg$K,L=cfg$L,
      grid_id=NA_integer_,kappa_X=NA_real_,kappa_Z=NA_real_,SHARP_row=NA_real_,SHARP_col=NA_real_,SHARP_sum=NA_real_,selection_status="no_eligible_candidate")
  }
  selected$selection_rule<-"maximum_eligible_raw_row_plus_column_SHARP; exact tie: smaller kappa_X then kappa_Z"
  ip_csv(tab,file.path(out,"SHARP_all_configurations.csv"));ip_csv(selected,file.path(out,"selected_kappa.csv"))
  if(cfg$make_plots)ip_plot_scores(tab,file.path(out,"figures"))
  list(grid=tab,selection=selected)
}

ip_final_refit <- function(selection,method,init_group,d,cfg,out,base,manifest) {
  grid<-ip_grid(cfg);g<-grid[grid$grid_id==selection$grid_id,,drop=FALSE]
  if(nrow(g)!=1L||!isTRUE(g$kappa_X==selection$kappa_X)||!isTRUE(g$kappa_Z==selection$kappa_Z)||
     selection$method!=method||selection$init_group!=init_group||selection$K!=cfg$K||selection$L!=cfg$L)
    stop("Saved selection does not match this method/initialization/grid.")
  rows<-starts<-list();best<-NULL
  observed<-matrix(TRUE,nrow(d$Y),ncol(d$Y))
  for(rep in seq_len(cfg$final_repetitions)) {
    initials<-ip_get_initials(d,observed,"final",rep,init_group,cfg,base,manifest)
    a<-ip_fit_task(d,observed,initials,method,init_group,g,"final",rep,cfg,out,manifest)
    row<-a$row
    metrics<-setNames(rep(NA_real_,6),c("ACC","NMI_arithmetic","ARI_row","AA","macro_F1","n_evaluated"))
    if(!is.null(a$fit)) {
      metrics<-ip_external_metrics(a$z,d$truth,cfg$K)
      if(is.null(best)||ip_objective(a$fit)>ip_objective(best$fit))best<-a
      folder<-dirname(file.path(out,row$fit_path))
      ip_csv(data.frame(node=seq_along(a$z),reference_label=d$truth,row_group=a$z),file.path(folder,"row_labels.csv"))
      ip_csv(data.frame(retained_band=seq_along(a$w),column_group=a$w),file.path(folder,"column_labels.csv"))
    }
    for(n in names(metrics))row[[n]]<-metrics[[n]]
    row$row_tree_agreement<-if(is.null(a$z))NA_real_ else mean(a$z[d$row_tree$edges[,1]]==a$z[d$row_tree$edges[,2]])
    row$col_chain_agreement<-if(is.null(a$w))NA_real_ else mean(a$w[-length(a$w)]==a$w[-1L])
    rows[[rep]]<-row;starts[[rep]]<-a$starts
  }
  reps<-ip_bind(rows);ss<-ip_bind(starts)
  summ<-data.frame(dataset="IndianPines",family="gaussian",method=method,init_group=init_group,K=cfg$K,L=cfg$L,
    kappa_X=g$kappa_X,kappa_Z=g$kappa_Z,weight_source=selection$weight_source,
    n_repetitions_success=sum(reps$success),n_repetitions_requested=cfg$final_repetitions,
    n_starts_success=sum(ss$success),n_starts_requested=cfg$final_repetitions*cfg$final_n_starts,
    n_selected_converged=sum(reps$selected_converged),
    complete_protocol=all(reps$success)&all(reps$all_starts_complete)&all(reps$selected_converged),
    plotted_repetition=if(is.null(best))NA_integer_ else best$row$index)
  for(n in c("ACC","NMI_arithmetic","ARI_row","AA","macro_F1","used_K","used_L",
    "row_tree_agreement","col_chain_agreement","feature_preparation_sec","initialization_sec","fit_all_starts_sec","total_sec")) {
    summ[[paste0(n,"_mean")]]<-ip_mean(reps[[n]]);summ[[paste0(n,"_SD")]]<-ip_sd(reps[[n]])
  }
  ip_csv(reps,file.path(out,"final_repetitions.csv"));ip_csv(ss,file.path(out,"final_all_starts.csv"))
  ip_csv(summ,file.path(out,"final_mean_SD.csv"))
  ip_csv(data.frame(status=if(summ$complete_protocol)"complete"else "inspect_final_failures_or_nonconvergence"),file.path(out,"final_status.csv"))
  if(cfg$make_plots&&!is.null(best))ip_plot_final(best$fit,d,file.path(out,"figures","final_best_objective"))
  invisible(summ)
}

ip_collect <- function(base) {
  grids <- selected <- finals <- list()
  cfg <- ip_config()
  for (method in cfg$methods) {
    out <- file.path(base,ip_method_code(method),"GSC")
    if (dir.exists(file.path(out,"RUNNING_LOCK"))) stop("A run is still active: ",out)
    read <- function(name) {
      path <- file.path(out,name)
      if (file.exists(path)) utils::read.csv(path,stringsAsFactors=FALSE)
    }
    grid <- read("SHARP_all_configurations.csv")
    selection <- read("selected_kappa.csv")
    fit <- read("final_mean_SD.csv")
    if (!is.null(grid)) grids[[method]] <- grid
    if (!is.null(selection)) selected[[method]] <- selection
    if (!is.null(fit)) {
      paper <- ip_paper_weights(cfg,method)
      if (nrow(fit)!=1L || !identical(fit$weight_source,paper$weight_source) ||
          !isTRUE(fit$method==method && fit$init_group=="GSC-GSC" &&
                  fit$kappa_X==paper$kappa_X && fit$kappa_Z==paper$kappa_Z))
        stop("Full-data fit does not match the paper protocol: ",out)
      finals[[method]] <- fit
    }
  }
  results <- list(SHARP_all_configurations=grids, selected_kappa_all=selected, final_mean_SD_all=finals)
  for (name in names(results)) {
    if (length(results[[name]])) ip_csv(ip_bind(results[[name]]),file.path(base,paste0(name,".csv")))
  }
  invisible(results)
}

ip_main <- function(root,overrides=list(),action=c("fit","grid"),pair=NULL) {
  action <- match.arg(action)
  cfg <- ip_config(overrides)
  base <- ip_resolve(cfg$output_dir,root)
  grid <- ip_grid(cfg)
  if (!is.null(pair)) {
    if (action!="grid" || length(cfg$methods)!=1L || length(pair)!=2L ||
        !all(is.finite(pair))) stop("A grid cell requires one DW method and two weights.")
    grid <- grid[grid$kappa_X==pair[1L] & grid$kappa_Z==pair[2L],,drop=FALSE]
    if (nrow(grid)!=1L) stop("Both weights must belong to the configured SHARP grid.")
  }
  packages <- c("digest","dwLBM","Rcpp","RcppArmadillo","Matrix")
  if (action=="fit") packages <- c(packages,"clue")
  if (action=="grid" && cfg$consensus_backend=="fastcluster") packages <- c(packages,"fastcluster")
  ip_require_packages(packages)
  d<-ip_read_prepared(root,cfg$data_dir)
  if(nrow(d$Y)<cfg$K||ncol(d$Y)<cfg$L)stop("Insufficient data dimensions.")
  manifest<-ip_fit_manifest(root,cfg,d)
  dir.create(base,recursive=TRUE,showWarnings=FALSE)
  mpath<-file.path(base,"shared","manifest.rds")
  ml<-ip_lock(file.path(base,"shared","MANIFEST_LOCK"),wait=TRUE)
  tryCatch({old<-ip_read_checkpoint(mpath)
    if(!is.null(old)&&!identical(old,manifest))stop("Experiment settings/data/algorithm changed. Choose a NEW output_dir.")
    if(is.null(old))ip_atomic_rds(manifest,mpath)
  },finally=unlink(ml,recursive=TRUE))
  if (action=="grid") {
    masks <- ip_get_masks(d,cfg,base,manifest)
    cache <- file.path(tempdir(),"indian-pines-rcpp")
    engine_compile(root,file.path(cache,"engine"))
    ip_load_scoring(root,file.path(cache,"scoring"))
  }
  for (method in cfg$methods) {
    init_group <- "GSC-GSC"
    out <- file.path(base,ip_method_code(method),"GSC")
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    lock <- ip_lock(file.path(out,"RUNNING_LOCK"))
    tryCatch({
      ip_atomic_rds(cfg,file.path(out,"config.rds"))
      ip_write_versions(file.path(out,"sessionInfo.txt"))
      if (action=="fit") {
        paper <- ip_paper_weights(cfg,method)
        ip_csv(paper,file.path(out,"paper_weights.csv"))
        ip_final_refit(paper,method,init_group,d,cfg,out,base,manifest)
      } else {
        for (b in seq_len(cfg$n_masks)) {
          mask <- readRDS(file.path(masks,sprintf("b%02d.rds",b)))$mask
          observed <- ip_observed(mask)
          initials <- ip_get_initials(d,observed,"perturbation",b,init_group,cfg,base,manifest)
          for (gg in seq_len(nrow(grid)))
            ip_fit_task(d,observed,initials,method,init_group,grid[gg,],"perturbation",b,cfg,out,manifest)
          gc(verbose=FALSE)
        }
        report_dir <- if (is.null(pair)) out else file.path(out,"cells",sprintf("g%02d",grid$grid_id))
        records <- ip_collect_tasks(out,cfg,grid,manifest,method,init_group,report_dir)
        scoring_lock <- ip_lock(file.path(base,"shared","SCORING_LOCK"),wait=TRUE,timeout=86400)
        tryCatch(ip_score_grid(records,method,init_group,d,cfg,out,manifest,root,grid,!is.null(pair)),
                 finally=unlink(scoring_lock,recursive=TRUE))
      }
      message("Completed ",action,": ",method," / ",init_group)
    },finally=unlink(lock,recursive=TRUE))
  }
  invisible(base)
}
