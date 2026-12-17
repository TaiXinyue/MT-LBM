project_signature <- function() {
  files <- c('core.R',file.path('R',list.files(file.path(project_root(),'R'))))
  c(setNames(unname(tools::md5sum(file.path(project_root(),files))),files),
    dwLBM=as.character(utils::packageVersion('dwLBM')))
}
load_or_generate_data <- function(s,replication,control) {
  s<-normalize_scenario(s); spec<-data_spec(s); id<-object_id(spec)
  dataseed<-seed_key(control$seed,'data',id,replication)
  relative_file <- file.path('data',paste0('seed_',control$seed),paste0(id,'_rep',sprintf('%03d',replication),'.rds'))
  path <- file.path(control$output_dir,relative_file)
  if(file.exists(path)) {
    base<-readRDS(path)
    if(!identical(data_spec(base$truth),spec) || base$seed!=dataseed) stop('Data cache mismatch: ',path)
  } else {base<-generate_complete_data(s,dataseed);atomic_rds(base,path)}
  dataset<-prepare_dataset(base,s,seed_key(control$seed,'mask',id,replication),
                          seed_key(control$seed,'fit_tree',id,replication))
  dataset$dataset_id<-id;dataset$complete_data_file<-relative_file;dataset$replication<-replication
  dataset
}
capture_attempt <- function(expr) {
  notes<-character();start<-elapsed()
  ans<-tryCatch(withCallingHandlers(force(expr),warning=function(w){notes<<-c(notes,conditionMessage(w));
    invokeRestart('muffleWarning')}),error=function(e)e)
  list(result=ans,elapsed=elapsed()-start,warnings=unique(notes))
}
fit_restarts <- function(d,spec,bank,control) {
  attempts<-vector('list',control$n_starts);fits<-vector('list',control$n_starts)
  init_times<-numeric(control$n_starts)
  for(j in seq_len(control$n_starts)) {
    initial<-bank[[spec$init]][[j]];init_times[j]<-initial$elapsed
    if(inherits(initial$result,'error')) {
      attempts[[j]]<-list(start=j,status='initialization_failed',error=conditionMessage(initial$result),
                         fit_sec=0,init_sec=initial$elapsed,elbo=NA_real_,warnings=initial$warnings)
      next
    }
    a<-capture_attempt(fit_vem(d$Y,d$scenario$M,d$scenario$N,model=spec$model,variant=spec$variant,
      row_tree=d$fit_tree,col_tree=d$fit_col_tree,init=initial$result,family=d$scenario$family,
      sigma=d$scenario$sigma,control=control))
    ok<-!inherits(a$result,'error')
    attempts[[j]]<-list(start=j,status=if(ok)'ok' else 'failed',
      error=if(ok)'' else conditionMessage(a$result),fit_sec=a$elapsed,init_sec=initial$elapsed,
      elbo=if(ok)a$result$elbo else NA_real_,warnings=unique(c(initial$warnings,a$warnings)),seed=initial$result$seed)
    if(ok) fits[[j]]<-a$result
  }
  scores<-vapply(attempts,function(x)x$elbo,0.0);good<-is.finite(scores)
  if(!any(good)) return(list(fit=NULL,attempts=attempts,fits=fits,
    error=paste(unique(vapply(attempts,function(x)x$error,'')),collapse=' | ')))
  best<-which.max(replace(scores,!good,-Inf)); fit<-fits[[best]]
  fit$best_start<-best;fit$n_starts<-control$n_starts;fit$n_successful_starts<-sum(good)
  fit$elapsed_algorithm<-attempts[[best]]$fit_sec;fit$elapsed_preprocessing<-0
  fit$elapsed_fit_all_starts<-sum(vapply(attempts,function(x)x$fit_sec,0.0))
  fit$elapsed_initialization<-sum(init_times)
  fit$elapsed_total<-fit$elapsed_fit_all_starts+fit$elapsed_initialization
  list(fit=fit,attempts=attempts,fits=if(control$save_all_starts)fits else NULL,error='')
}
run_replication <- function(d,methods=method_registry()$method,fit_control=default_fit_control(),seed=20261013L) {
  registry<-method_registry();registry<-registry[match(methods,registry$method),,drop=FALSE]
  if(anyNA(registry$method) || anyDuplicated(methods)) stop('Unknown or duplicate method.')
  initial_kinds<-unique(registry$init);bank<-list()
  # Identical initial q across LBM-MF, TT-MF and TT-SVEM for matched start indices.
  for(kind in initial_kinds) {
    bank[[kind]]<-lapply(seq_len(fit_control$n_starts),function(j) {
      si<-seed_key(seed,'initial',d$dataset_id,d$replication,d$scenario$missing,kind,j)
      capture_attempt(make_initial(d$Y,d$scenario$M,d$scenario$N,kind,si,fit_control))
    })
  }
  rows<-list();long<-list();fits<-list();start_rows<-list()
  for(i in seq_len(nrow(registry))) {
    spec<-as.list(registry[i,,drop=FALSE]); method<-spec$method; status<-'ok';error<-'';warnings<-character()
    ans<-fit_restarts(d,spec,bank,fit_control);fit<-ans$fit;fits[[method]]<-ans
    if(is.null(fit)){status<-'failed';error<-ans$error}
    warnings<-unique(unlist(lapply(ans$attempts,function(x)x$warnings)))
    if(!is.null(fit) && fit$n_successful_starts<fit$n_starts) warnings<-c(warnings,'Some restarts failed; inspect restart_metrics.csv.')
    for(a in ans$attempts) start_rows[[length(start_rows)+1L]]<-data.frame(method=method,start=a$start,
      status=a$status,error=a$error,fit_sec=a$fit_sec,init_sec=a$init_sec,elbo=a$elbo,
      warnings=paste(a$warnings,collapse=' | '),stringsAsFactors=FALSE)
    if(is.null(fit)) {
      metric<-list(values=setNames(rep(NA_real_,length(metric_names())),metric_names()),
                   reasons=setNames(rep(paste(status,error,sep=': '),length(metric_names())),metric_names()))
    } else {
      e<-tryCatch(evaluate_fit(fit,d),error=function(e)e)
      if(inherits(e,'error')) stop('Metric computation failed for ',method,': ',conditionMessage(e))
      metric<-e
    }
    meta<-data.frame(method=method,model=spec$model,initialization=spec$init,initial_policy=spec$policy,
      status=status,error=error,warnings=paste(warnings,collapse=' | '),
      kappa_X=if(spec$model=='TT')fit_control$kappa_X else NA_real_,
      kappa_Z=if(spec$model=='TT')fit_control$kappa_Z else NA_real_,
      terminal_m_delta=if(is.null(fit$terminal_m_delta))NA_real_ else fit$terminal_m_delta,
      reconstruction='soft_variational_fitted_means',
      stringsAsFactors=FALSE)
    rows[[i]]<-cbind(meta,as.data.frame(as.list(metric$values)))
    long[[i]]<-data.frame(method=method,metric=names(metric$values),value=unname(metric$values),
                          reason=unname(metric$reasons),stringsAsFactors=FALSE)
  }
  list(metrics=do.call(rbind,rows),metrics_long=do.call(rbind,long),
       restarts=if(length(start_rows))do.call(rbind,start_rows) else NULL,fits=fits,
       initial_bank=bank,actual_initialization_wall=sum(vapply(bank,function(x)
         sum(vapply(x,function(z)z$elapsed,0.0)),0.0)))
}
print_all_metrics <- function(raw) {
  old_width<-getOption('width');on.exit(options(width=old_width),add=TRUE)
  options(width=max(old_width,180L))
  info<-intersect(c('method','status','error','warnings'),names(raw))
  print(raw[,info,drop=FALSE],row.names=FALSE)
  mat<-as.data.frame(t(as.matrix(raw[,metric_names(),drop=FALSE])))
  names(mat)<-raw$method
  tab<-data.frame(metric=rownames(mat),mat,check.names=FALSE);rownames(tab)<-NULL
  for(first in seq.int(1,ncol(mat),by=3L)) {
    columns<-first:min(ncol(mat),first+2L)
    print(tab[,c(1,columns+1L),drop=FALSE],row.names=FALSE,digits=6,max=10000L)
  }
  invisible(tab)
}
write_csv <- function(x,path) {
  if(!is.null(x)) utils::write.csv(x,path,row.names=FALSE,na='NA',fileEncoding='UTF-8')
}
run_experiment <- function(name,scenarios,control=default_run_control(),generate_only=FALSE,plan=NULL) {
  control<-modifyList(default_run_control(),control);validate_control(control)
  output<-file.path(control$output_dir,name);dir.create(output,recursive=TRUE,showWarnings=FALSE)
  dependencies<-if(generate_only)NULL else check_dependencies(control$fit$strict_dependencies,control$methods)
  scenarios<-lapply(scenarios,normalize_scenario)
  if(is.null(names(scenarios))) names(scenarios)<-vapply(scenarios,scenario_label,'')
  if(anyDuplicated(names(scenarios)))stop('Scenario names must be unique.')
  manifest<-list(experiment=name,scenarios=scenarios,methods=control$methods,fit=control$fit,
                 seed=control$seed,signature=project_signature(),R_version=R.version.string,
                 dependencies=check_dependencies(FALSE,control$methods),
                 design=if(!is.null(plan))plan$design else NULL)
  manifest_file<-file.path(output,if(generate_only)'data_manifest.rds' else 'manifest.rds')
  if(file.exists(manifest_file) && !identical(readRDS(manifest_file),manifest))
    stop('Existing manifest differs in code/configuration. Use a new output directory: ',output)
  if(!file.exists(manifest_file)) atomic_rds(manifest,manifest_file)
  writeLines(c(R.version.string,paste('dwLBM',as.character(utils::packageVersion('dwLBM')))),file.path(output,'versions.txt'))
  write_csv(dependencies,file.path(output,'dependencies.csv'))
  scenario_table<-do.call(rbind,lapply(names(scenarios),function(key){s<-scenarios[[key]];
    data.frame(scenario=key,dgp=s$dgp,family=s$family,m=s$m,n=s$n,M=s$M,N=s$N,
      r=s$r,pS=s$pS,pT=s$pT,row_topology=s$row_topology,col_topology=s$col_topology,
      missing=s$missing,delta_row=s$delta_row,delta_col=s$delta_col)}))
  write_csv(scenario_table,file.path(output,'scenarios.csv'))
  if(!is.null(plan)) write_csv(plan$design,file.path(output,'design.csv'))
  external <- !is.null(plan) && plan$study=='estimated-trees'
  quality_rows <- list()
  raw <- NULL
  summaries <- list(summary=data.frame(), mean_se=data.frame())
  all_rows<-list();all_long<-list();idx<-0L
  for(key in names(scenarios)) for(replication in seq_len(control$replications)) {
    s<-scenarios[[key]];folder<-file.path(output,key,paste0('rep_',sprintf('%03d',replication)))
    dir.create(folder,recursive=TRUE,showWarnings=FALSE);file<-file.path(folder,'result.rds')
    if(external) {
      case <- plan$design[plan$design$scenario==key,,drop=FALSE]
      d <- external_tree_dataset(s,case,replication,control,output)
      quality_rows[[length(quality_rows)+1L]] <- d$tree_quality
    } else d<-load_or_generate_data(s,replication,control)
    atomic_rds(list(scenario=s,fit_tree=d$fit_tree,fit_col_tree=d$fit_col_tree,observed=d$observed,
      delta_actual=d$delta_actual,delta_col_actual=d$delta_col_actual,mask_seed=d$mask_seed,tree_seed=d$tree_seed,
      complete_data_file=d$complete_data_file,dataset_id=d$dataset_id),file.path(folder,'dataset_design.rds'))
    cat(sprintf('\n[%s] %s; replication %d/%d\n',name,key,replication,control$replications))
    if(generate_only) next
    cached<-control$resume && file.exists(file)
    result<-if(cached)readRDS(file) else NULL
    if(cached && !identical(result$manifest,manifest))
      stop('Cached replication has a different manifest. Use a new output directory: ',folder)
    if(cached && control$retry_failed && any(result$metrics$status!='ok')) cached<-FALSE
    if(!cached) {
      result<-run_replication(d,control$methods,control$fit,control$seed)
      metadata<-data.frame(experiment=name,scenario=key,replication=replication,dataset_id=d$dataset_id,
        data_seed=d$seed,mask_seed=d$mask_seed %||% NA_integer_,tree_seed=d$tree_seed %||% NA_integer_,dgp=s$dgp,family=s$family,
        m=s$m,n=s$n,M=s$M,N=s$N,r=s$r,pS=s$pS,pT=s$pT,
        row_topology=s$row_topology,col_topology=s$col_topology,missing=s$missing,
        delta_row=s$delta_row,delta_col=s$delta_col,delta_actual=d$delta_actual,
        delta_col_actual=d$delta_col_actual,stringsAsFactors=FALSE)
      metadata$root_row_label <- d$z[d$true_tree$root]
      metadata$root_col_label <- d$w[d$true_col_tree$root]
      if(external) {
        metadata <- cbind(metadata,case[c('truth_type','fit_source','coord_noise_sd')])
        result$metrics$tree_estimation_sec <- ifelse(result$metrics$model=='TT',
          d$tree_quality$row_tree_sec+d$tree_quality$col_tree_sec,0)
        result$metrics$elapsed_fit_plus_tree <- result$metrics$elapsed_algorithm+result$metrics$tree_estimation_sec
      }
      result$metrics<-cbind(metadata[rep(1,nrow(result$metrics)),,drop=FALSE],result$metrics)
      result$metrics_long<-cbind(metadata[rep(1,nrow(result$metrics_long)),,drop=FALSE],result$metrics_long)
      result$manifest<-manifest;atomic_rds(result,file)
    } else cat('Resumed completed replication.\n')
    write_csv(result$metrics,file.path(folder,'all_metrics.csv'))
    write_csv(result$metrics_long,file.path(folder,'all_metrics_long.csv'))
    write_csv(result$restarts,file.path(folder,'restart_metrics.csv'))
    logs<-capture.output(print_all_metrics(result$metrics));writeLines(logs,file.path(folder,'all_metrics.txt'))
    if(control$print_all_metrics) cat(paste(logs,collapse='\n'),'\n')
    idx<-idx+1L;all_rows[[idx]]<-result$metrics;all_long[[idx]]<-result$metrics_long
    # Checkpoint combined outputs after every completed replication.
    raw<-do.call(rbind,all_rows);write_csv(raw,file.path(output,'all_metrics.csv'))
    write_csv(do.call(rbind,all_long),file.path(output,'all_metrics_long.csv'))
    completed_scenario<-replication==control$replications
    summaries <- write_summary_outputs(raw,output,digits=control$summary_digits,finish=completed_scenario,
      print_summary=completed_scenario && control$print_summary,scenario=key)
  }
  if(generate_only)return(invisible(list(output=output,manifest=manifest)))
  make_experiment_plots(raw, output, summaries$summary)
  if(external) write_external_tree_results(raw,do.call(rbind,quality_rows),output)
  invisible(list(metrics=raw, summary=summaries$summary,
                 mean_se=summaries$mean_se, output=output))
}
