# Panel (a). Select the best of 30 starts within each initialization strategy.
size_defaults <- function() {
  list(profile="nstart30", package="dwLBM", output_dir="results_size_nstart30",
    dgp='TT',family='gaussian',n_values=c(50L,100L,200L,400L,600L,800L,1000L),
    replications=100L,seed=20261013L,r=.5,pS=.6,pT=.6,sigma=1,kappa_X=1,kappa_Z=1,
    max_iter=500L,min_iter=10L,patience=5L,tol=1e-8,numerical_tol=1e-10,
    init_softness=.05,km_max_iter=100L,
    resume=TRUE,retry_failed=FALSE,warmup=TRUE,export_plots=TRUE,dpi=300L)
}

size_budget <- function(ctl) {
  list(vem_starts=30L, vem_km_nstart=1L)
}
size_registry <- function() {
  algorithm <- rep(c("LBM-MF", "DW-MF-VEM", "DW-S-VEM"), each=2L)
  init <- rep(c("KM","Random"), 3L)
  data.frame(method=paste(algorithm, init, sep="_"), algorithm=algorithm, init=init,
             model=rep(c("LBM","TT","TT"), each=2L), stringsAsFactors=FALSE)
}
size_validate <- function(ctl) {
  if(!identical(ctl$package, 'dwLBM')) stop('This release uses dwLBM.')
  if(!ctl$dgp%in%c('LBM','CC','TC','TT')||!ctl$family%in%c('gaussian','bernoulli','poisson'))stop('Invalid DGP/family.')
  for(n in c('replications','seed','max_iter','min_iter','patience','km_max_iter','dpi')) {
    x<-ctl[[n]];if(length(x)!=1||!is.numeric(x)||!is.finite(x)||x!=floor(x)||x<1)stop('Invalid ',n)
  }
  if(ctl$min_iter<2||ctl$max_iter<ctl$min_iter)stop('Require max_iter >= min_iter >= 2.')
  if(!is.numeric(ctl$n_values)||!length(ctl$n_values)||any(!is.finite(ctl$n_values))||
    any(ctl$n_values!=floor(ctl$n_values)|ctl$n_values<3)||any(diff(ctl$n_values)<=0))stop('Invalid n_values.')
  for(n in c('tol','numerical_tol','kappa_X','kappa_Z'))
    if(length(ctl[[n]])!=1||!is.numeric(ctl[[n]])||!is.finite(ctl[[n]])||ctl[[n]]<=0)stop('Invalid ',n)
  if(ctl$sigma!=1||ctl$init_softness<=0||ctl$init_softness>=1)stop('Invalid sigma/init_softness.')
  if(!is.character(ctl$output_dir)||length(ctl$output_dir)!=1||!nzchar(ctl$output_dir))stop('Invalid output_dir.')
  for(n in c('resume','retry_failed','warmup','export_plots'))
    if(!is.logical(ctl[[n]])||length(ctl[[n]])!=1||is.na(ctl[[n]]))stop('Invalid ',n)
  invisible(ctl)
}

# All RNG streams and init formulas match the original sample-size experiment.
# Original timing boundaries are retained; cpp_clock only improves resolution.
size_capture <- function(expr) {
  t<-cpp_clock();notes<-character()
  value<-tryCatch(withCallingHandlers(force(expr),warning=function(w){
    notes<<-c(notes,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  list(result=if(inherits(value,'error'))NULL else value,
    status=if(inherits(value,'error'))'failed'else'ok',
    error=if(inherits(value,'error'))conditionMessage(value)else'',
    warnings=paste(unique(notes),collapse=' | '),elapsed=cpp_clock()-t)
}
size_initial <- function(Y,K,L,kind,seed,ctl) {
  budget <- size_budget(ctl)
  a <- size_capture(with_seed(seed, initial_memberships(Y, K, L, kind, ctl$init_softness,
                                                        budget$vem_km_nstart, ctl$km_max_iter)))
  a$seed<-seed
  a$signature<-if(a$status=='ok')object_id(a$result)else NA_character_
  a
}
size_fit_vem <- function(d,spec,initial,ctl,package_fit) {
  if(initial$status!='ok')return(list(result=NULL,status='failed',error=initial$error,
    warnings=initial$warnings,elapsed=0,init_sec=initial$elapsed,
    initial_seed=initial$seed,initial_signature=initial$signature))
  a<-size_capture(package_fit(Y=d$Y,K=d$scenario$M,L=d$scenario$N,
    init=initial$result,method=spec$algorithm,row_tree=d$fit_tree,col_tree=d$fit_col_tree,
    family=d$scenario$family,sigma=ctl$sigma,
    control=list(max_iter=ctl$max_iter,min_iter=ctl$min_iter,patience=ctl$patience,
      tol=ctl$tol,numerical_tol=ctl$numerical_tol,early_stop=TRUE,
      kappa_X=ctl$kappa_X,kappa_Z=ctl$kappa_Z,sigma_mode='fixed')))
  # Adapting metadata, serialization, evaluation and selection are outside fit time.
  if(a$status=='ok') {
    f<-a$result
    if(!is.finite(f$elbo)){a$status<-'failed';a$error<-'Nonfinite final variational criterion.';a$result<-NULL}
    else {
      f$tree<-if(spec$model=='LBM')NULL else d$fit_tree
      f$col_tree<-if(spec$model=='LBM')NULL else d$fit_col_tree
      f$stationary_residual<-if(spec$model=='LBM')NA_real_ else max(
        abs(as.numeric(f$theta$pi%*%f$theta$A)-f$theta$pi),
        abs(as.numeric(f$theta$omega%*%f$theta$C)-f$theta$omega))
      f$selection_value<-f$elbo;f$criterion_name<-'variational_criterion';a$result<-f
    }
  }
  a$init_sec<-initial$elapsed;a$initial_seed<-initial$seed;a$initial_signature<-initial$signature
  a$warnings<-paste(Filter(nzchar,c(initial$warnings,a$warnings)),collapse=' | ');a
}

size_choose_vem <- function(attempts) {
  scores<-vapply(attempts,function(a)if(a$status=='ok')a$result$elbo else NA_real_,0.0)
  good<-is.finite(scores)
  if(!any(good))return(list(fit=NULL,best=NA_integer_,n_success=0L))
  best<-which.max(replace(scores,!good,-Inf));f<-attempts[[best]]$result
  f$best_start<-best;f$n_starts<-length(attempts);f$n_successful_starts<-sum(good)
  f$elapsed_algorithm<-attempts[[best]]$elapsed;f$elapsed_preprocessing<-0
  f$elapsed_fit_all_starts<-sum(vapply(attempts,function(a)a$elapsed,0.0))
  f$elapsed_initialization<-sum(vapply(attempts,function(a)a$init_sec,0.0))
  f$elapsed_total<-f$elapsed_fit_all_starts+f$elapsed_initialization
  f$elapsed_selected_initialization<-attempts[[best]]$init_sec
  f$elapsed_selected_with_initialization<-f$elapsed_algorithm+f$elapsed_selected_initialization
  list(fit=f,best=best,n_success=sum(good))
}


size_start_row <- function(a,spec,j,d,replication) {
  f<-a$result
  data.frame(n=d$scenario$n,replication=replication,method=spec$method,
    initialization=spec$init,start=j,status=a$status,error=a$error,warnings=a$warnings,
    initial_seed=a$initial_seed,initial_signature=a$initial_signature,
    objective=if(a$status=='ok'&&!is.null(f$elbo))f$elbo else NA_real_,
    iterations=if(a$status=='ok')f$iterations %||% NA_integer_ else NA_integer_,
    converged=if(a$status=='ok')f$converged %||% NA else NA,
    initialization_sec=a$init_sec,fit_sec=a$elapsed,stringsAsFactors=FALSE,row.names=NULL)
}
size_result_row <- function(fit,attempts,spec,d,replication,ctl,best) {
  budget <- size_budget(ctl)
  ok <- !is.null(fit)
  ev<-if(ok)evaluate_fit(fit,d)else NULL
  values<-if(ok)ev$values else setNames(rep(NA_real_,length(metric_names())),metric_names())
  spent_fit<-sum(vapply(attempts,function(a)a$elapsed,0.0))
  spent_init <- sum(vapply(attempts, function(a) a$init_sec, 0.0))
  values['elapsed_fit_all_starts'] <- spent_fit
  values['elapsed_initialization'] <- spent_init
  values['elapsed_preprocessing'] <- 0
  values['elapsed_total'] <- spent_fit + spent_init
  data.frame(profile=ctl$profile,dgp=d$scenario$dgp,family=d$scenario$family,
    m=d$scenario$m,n=d$scenario$n,K=d$scenario$M,L=d$scenario$N,
    kappa_X=ctl$kappa_X,kappa_Z=ctl$kappa_Z,replication=replication,method=spec$method,
    model=spec$model,initialization=spec$init,selection_rule='max_final_variational_criterion',
    status=if(ok)'ok'else'failed',data_seed=d$seed,selected_start=best,
    outer_calls_requested=length(attempts),outer_calls_success=sum(vapply(attempts,function(a)a$status=='ok',FALSE)),
    initial_km_nstart=if(spec$init=='KM')budget$vem_km_nstart else NA_integer_,
    error=paste(unique(Filter(nzchar,vapply(attempts,function(a)a$error,''))),collapse=' | '),
    warnings=paste(unique(Filter(nzchar,vapply(attempts,function(a)a$warnings,''))),collapse=' | '),
    as.list(values),elapsed_selected_initialization=if(ok)fit$elapsed_selected_initialization else NA_real_,
    elapsed_selected_preprocessing=if(ok)0 else NA_real_,
    elapsed_selected_with_initialization=if(ok)fit$elapsed_selected_with_initialization else NA_real_,
    stringsAsFactors=FALSE,row.names=NULL)
}
size_report <- function(raw,starts,output,ctl) {
  write.csv(raw,file.path(output,'all_metrics.csv'),row.names=FALSE,na='NA')
  write.csv(starts,file.path(output,'all_starts.csv'),row.names=FALSE,na='NA')
  metrics<-c('ARI_row','ARI_col','CARI','RMSE_pi','RMSE_omega','RMSE_A','RMSE_C','RMSE_mu','RMSE_F',
    'RMSE_Y_observed','elapsed_algorithm','elapsed_initialization','elapsed_fit_all_starts',
    'elapsed_total','elapsed_selected_preprocessing','elapsed_selected_initialization','elapsed_selected_with_initialization','iterations','converged')
  avg<-function(x)if(length(x))mean(x)else NA_real_
  main<-long<-list()
  for(n in unique(raw$n))for(method in unique(raw$method)) {
    d<-raw[raw$n==n&raw$method==method,,drop=FALSE];ok<-d$status=='ok'
    if(!nrow(d))next
    w<-as.list(d[1,c('profile','dgp','family','m','n','K','L','kappa_X','kappa_Z','method','selection_rule','initial_km_nstart')])
    w$n_repetitions_requested<-nrow(d);w$n_repetitions_success<-sum(ok)
    w$n_outer_calls_requested<-sum(d$outer_calls_requested);w$n_outer_calls_success<-sum(d$outer_calls_success)
    w$n_selected_converged<-sum(d$converged[ok]==1,na.rm=TRUE)
    w$n_selected_convergence_unavailable<-sum(is.na(d$converged[ok]))
    w$all_outer_calls_complete<-all(d$outer_calls_success==d$outer_calls_requested)
    for(metric in metrics) {
      x<-d[[metric]][ok&is.finite(d[[metric]])];num<-length(x)
      mu<-avg(x);sd<-if(num>1)stats::sd(x)else NA_real_;se<-if(num>1)sd/sqrt(num)else NA_real_
      w[[paste0(metric,'_mean')]]<-mu;w[[paste0(metric,'_SD')]]<-sd;w[[paste0(metric,'_SE')]]<-se
      long[[length(long)+1L]]<-data.frame(profile=ctl$profile,dgp=d$dgp[1],family=d$family[1],
        m=n,n=n,method=method,metric=metric,n_metric=num,mean=mu,sd=sd,se=se,
        MC_RMSE=if(startsWith(metric,'RMSE_')&&num)sqrt(mean(x^2))else NA_real_,
        mean_se=if(num)sprintf('%.6f (%s)',mu,if(is.finite(se))sprintf('%.6f',se)else'NA')else'NA')
    }
    w$mean_spent_total_all_repetitions<-mean(d$elapsed_total)
    main[[length(main)+1L]]<-as.data.frame(w,stringsAsFactors=FALSE)
  }
  main<-do.call(rbind,main);long<-do.call(rbind,long)
  write.csv(main,file.path(output,'main_results.csv'),row.names=FALSE,na='NA')
  write.csv(long,file.path(output,'summary_mean_se.csv'),row.names=FALSE,na='NA')
  wide<-reshape(long[,c('profile','dgp','family','m','n','metric','method','mean_se')],
    idvar=c('profile','dgp','family','m','n','metric'),timevar='method',direction='wide')
  names(wide)<-sub('^mean_se\\.','',names(wide))
  write.csv(wide,file.path(output,'summary_mean_se_wide.csv'),row.names=FALSE,na='NA')
  write.csv(main[,c('n','method','n_repetitions_success',grep('elapsed_|spent_total',names(main),value=TRUE))],
    file.path(output,'time_components.csv'),row.names=FALSE,na='NA')
  # All three methods should receive the same starting vectors in each restart.
  group_id <- interaction(starts$n, starts$replication, starts$initialization, starts$start,
                          drop=TRUE)
  matched <- all(vapply(split(starts, group_id), function(x) {
    length(unique(x$method)) == 3L && length(unique(x$initial_seed)) == 1L &&
      length(unique(x$initial_signature[!is.na(x$initial_signature)])) <= 1L
  }, logical(1)))
  if (!matched) stop('Mismatched variational initial values.')
  err <- max(abs(raw$elapsed_total - raw$elapsed_initialization - raw$elapsed_fit_all_starts))
  if (err > 1e-7) stop('Timing identity failed.')
  writeLines(c('Selection uses the largest finite final variational criterion. Ties retain the first start.',
    paste('Matched initial values at each restart:', matched),
    paste('Maximum total-time identity error:', format(err, digits=17)),
    'elapsed_algorithm is the selected fit time. elapsed_total sums all fit and initialization times.',
    'Summary metrics use one selected fit per successful repetition. Counts and failures appear in all_starts.csv.',
    'The all-repetition spent-time mean includes unsuccessful fitting attempts.'), file.path(output, 'validation.txt'))
  if(ctl$export_plots)size_plots(long,output,ctl)
  invisible(main)
}
size_plots <- function(tab,output,ctl) {
  dest<-file.path(output,'figures');dir.create(dest,showWarnings=FALSE)
  methods<-size_registry()$method
  colors <- rep(c('#009E73', '#E69F00', '#CC3311'), each=2L)
  ltys <- rep(c(1,2), 3L)
  for(metric in c('CARI','ARI_row','ARI_col','RMSE_mu','RMSE_F','RMSE_pi','RMSE_omega','RMSE_A','RMSE_C','elapsed_algorithm','elapsed_total')) {
    d<-tab[tab$metric==metric,,drop=FALSE];if(!any(is.finite(d$mean)))next
    draw<-function() {
      layout(matrix(1:2,2,1),heights=c(4,1));par(mar=c(4.2,4.5,1,1),family='serif')
      yr<-range(c(d$mean,d$mean-d$se,d$mean+d$se),finite=TRUE)
      if(diff(yr)==0)yr<-yr+c(-.01,.01)
      xr<-range(d$n);if(diff(xr)==0)xr<-xr+c(-1,1)
      plot(NA,xlim=xr,ylim=yr,xlab=expression(m==n),ylab=metric)
      for(j in seq_along(methods)) {
        a<-d[d$method==methods[j],];a<-a[order(a$n),]
        lines(a$n,a$mean,type='b',lty=ltys[j],col=colors[j],pch=if(j%%2)1 else 16,lwd=1.5)
        good<-is.finite(a$mean)&is.finite(a$se)
        segments(a$n[good],a$mean[good]-a$se[good],a$n[good],a$mean[good]+a$se[good],col=colors[j])
      }
      par(mar=c(0,0,0,0));plot.new();legend('center',legend=methods,lty=ltys,col=colors,ncol=3,bty='n',cex=.75)
    }
    for(ext in c('pdf','png')) {
      if(ext=='pdf')pdf(file.path(dest,paste0(metric,'.pdf')),9,6,useDingbats=FALSE)
      else png(file.path(dest,paste0(metric,'.png')),width=9,height=6,units='in',res=ctl$dpi)
      tryCatch(draw(),finally=dev.off())
    }
  }
}


size_save <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(dirname(path)))stop('Cannot create directory: ',dirname(path))
  tmp<-tempfile('.s_',tmpdir=dirname(path));bak<-paste0(path,'.bak')
  on.exit(if(file.exists(tmp))unlink(tmp),add=TRUE)
  saveRDS(x,tmp,version=2)
  if(file.exists(path)) {
    if(file.exists(bak))unlink(bak)
    if(!file.rename(path,bak))stop('Cannot back up checkpoint: ',path)
  }
  if(!file.rename(tmp,path)) {
    if(file.exists(bak))file.rename(bak,path)
    stop('Cannot save checkpoint: ',path)
  }
  if(file.exists(bak))unlink(bak)
  invisible(path)
}
size_read <- function(path) {
  backup <- paste0(path, '.bak')
  if (!file.exists(path) && file.exists(backup) && !file.rename(backup, path))
    stop('Cannot restore checkpoint backup: ', path)
  if(file.exists(path))readRDS(path)else NULL
}
size_cached <- function(path,manifest_id,ctl,make) {
  old<-if(ctl$resume)size_read(path)else NULL
  if(!is.null(old)&&!identical(old$manifest_id,manifest_id))stop('Incompatible checkpoint: ',path)
  if(is.null(old)||(ctl$retry_failed&&old$value$status!='ok')) {
    old<-list(manifest_id=manifest_id,value=make());size_save(old,path)
  }
  old$value
}
size_warmup <- function(ctl,package_fit) {
  s<-normalize_scenario(list(dgp=ctl$dgp,family=ctl$family,m=20L,n=20L,pS=ctl$pS,pT=ctl$pT,r=ctl$r))
  base<-generate_complete_data(s,seed_key(ctl$seed,'size_warmup_data'))
  d<-prepare_dataset(base,s,123L,456L);reg<-size_registry()
  initial<-size_initial(d$Y,s$M,s$N,'KM',seed_key(ctl$seed,'size_warmup_initial'),ctl)
  small<-ctl;small$max_iter<-max(10L,ctl$min_iter)
  for(i in seq_len(nrow(reg))) {
    spec<-as.list(reg[i,])
    a <- size_fit_vem(d, spec, initial, small, package_fit)
    if(a$status!='ok')warning('Warm-up failed for ',spec$method,': ',a$error,call.=FALSE)
  }
}
run_size_profiles <- function(project,ctl) {
  size_validate(ctl);budget<-size_budget(ctl);reg<-size_registry()
  fmt<-function(x)format(x,trim=TRUE,scientific=FALSE,decimal.mark='.')
  kdir<-if(ctl$kappa_X==ctl$kappa_Z)paste0('kappa_',fmt(ctl$kappa_X))else
    paste0('kappa_X',fmt(ctl$kappa_X),'_Z',fmt(ctl$kappa_Z))
  absolute<-function(x)grepl('^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)',x)
  root<-file.path(if(absolute(ctl$output_dir))ctl$output_dir else file.path(project,ctl$output_dir),kdir,ctl$dgp,ctl$family)
  output<-file.path(root,'results');data_root<-file.path(root,'data')
  for(p in c(output,data_root))dir.create(p,recursive=TRUE,showWarnings=FALSE)
  if(.Platform$OS.type=='windows'&&nchar(file.path(output,'n1000','rep_100','DW-MF-VEM_Random.s30.rds'))>240L)
    stop('Output path too long. Choose a shorter --output directory.')
  hashes<-setNames(unname(tools::md5sum(.size_source_files)),names(.size_source_files))
  frozen<-ctl;frozen[c('output_dir','resume','retry_failed','export_plots','dpi','warmup')]<-NULL
  manifest<-list(control=frozen,budget=budget,source_hashes=hashes,
    R=R.version.string,platform=R.version$platform,BLAS=basename(unname(extSoftVersion()['BLAS'])),
    versions=c(VEM=as.character(utils::packageVersion(ctl$package))),
    methods=reg$method, rng='Mersenne-Twister/Inversion/Rejection',
    selection='maximum finite final variational criterion')
  previous<-size_read(file.path(output,'manifest.rds'))
  if(!is.null(previous)&&!identical(previous,manifest))stop('Saved run has different settings/code/runtime. Use another output_dir or remove old results before rerunning.')
  size_save(manifest,file.path(output,'manifest.rds'));manifest_id<-object_id(manifest)
  writeLines(capture.output(str(manifest,max.level=4)),file.path(output,'settings.txt'))
  writeLines(capture.output(study_runtime_info()),file.path(output,'sessionInfo.txt'))
  write.csv(data.frame(file=names(hashes),md5=unname(hashes)),file.path(output,'source_hashes.csv'),row.names=FALSE)
  package_fit<-dwLBM::fit_dw_lbm
  cat('\nProfile:',ctl$profile,'; package:',ctl$package,'\nOutput:',basename(output),
    '\nVEM starts:',budget$vem_starts,'; KM per VEM start:',budget$vem_km_nstart,
    '\nSelection: maximum final variational criterion.\n')
  if(ctl$warmup)size_warmup(ctl,package_fit)
  scenarios<-override_scenarios(main_size_scenarios(ctl$n_values,ctl$dgp,ctl$family,ctl$pS,ctl$pT),
    list(r=ctl$r,sigma=ctl$sigma,row_topology='balanced',col_topology='balanced'))
  rows<-allstarts<-indices<-list()
  for(s in scenarios)for(replication in seq_len(ctl$replications)) {
    s<-normalize_scenario(s);id<-object_id(data_spec(s));ds<-seed_key(ctl$seed,'data',id,replication)
    datafile<-file.path(data_root,paste0('n',s$n),sprintf('rep_%03d.rds',replication))
    base<-size_read(datafile)
    if(is.null(base)){base<-generate_complete_data(s,ds);size_save(base,datafile)}
    if(base$seed!=ds||!identical(data_spec(base$truth),data_spec(s)))stop('Data-cache mismatch: ',datafile)
    d<-prepare_dataset(base,s,seed_key(ctl$seed,'mask',id,replication),seed_key(ctl$seed,'fit_tree',id,replication))
    d$dataset_id<-id;d$replication<-replication
    folder<-file.path(output,paste0('n',s$n),sprintf('rep_%03d',replication))
    cat(sprintf('[%s %s n=%d] repetition %d/%d\n',ctl$dgp,ctl$family,s$n,replication,ctl$replications))
    bank<-list()
    for(kind in c('KM','Random'))bank[[kind]]<-lapply(seq_len(budget$vem_starts),function(j) {
      seed<-seed_key(ctl$seed,'initial',id,replication,s$missing,kind,j)
      size_cached(file.path(folder,sprintf('init_%s.s%02d.rds',kind,j)),manifest_id,ctl,
        function()size_initial(d$Y,s$M,s$N,kind,seed,ctl))
    })
    for(i in seq_len(nrow(reg))) {
      spec<-as.list(reg[i,]);path<-file.path(folder,paste0(spec$method,'.rds'))
      attempts<-lapply(seq_len(budget$vem_starts),function(j) {
        size_cached(file.path(folder,sprintf('%s.s%02d.rds',spec$method,j)),manifest_id,ctl,
          function()size_fit_vem(d,spec,bank[[spec$init]][[j]],ctl,package_fit))
      })
      selected<-size_choose_vem(attempts);fit<-selected$fit;best<-selected$best
      starttab<-do.call(rbind,lapply(seq_along(attempts),function(j)size_start_row(attempts[[j]],spec,j,d,replication)))
      if(!is.null(fit)&&!identical(best,which.max(replace(starttab$objective,!is.finite(starttab$objective),-Inf))))
        stop('Selection audit failed.')
      starttab$selected <- if(is.na(best)) FALSE else starttab$start==best
      row<-size_result_row(fit,attempts,spec,d,replication,ctl,best)
      size_save(list(manifest_id=manifest_id,fit=fit,row=row,starts=starttab,data_file=file.path("data",paste0("n",s$n),basename(datafile))),path)
      rows[[length(rows)+1L]]<-row;allstarts[[length(allstarts)+1L]]<-starttab
      cat(sprintf('  %-20s %s; best=%s; algorithm=%.4fs; total=%.4fs\n',
        spec$method,row$status,best,row$elapsed_algorithm,row$elapsed_total))
    }
    write.csv(do.call(rbind,rows),file.path(output,'all_metrics.csv'),row.names=FALSE,na='NA')
    write.csv(do.call(rbind,allstarts),file.path(output,'all_starts.csv'),row.names=FALSE,na='NA')
    indices[[length(indices)+1L]]<-data.frame(n=s$n,replication=replication,data_seed=ds,file=file.path(paste0('n',s$n),basename(datafile)),matrix_field='Y_complete')
  }
  raw<-do.call(rbind,rows);starts<-do.call(rbind,allstarts)
  main<-size_report(raw,starts,output,ctl)
  write.csv(do.call(rbind,indices),file.path(data_root,'data_index.csv'),row.names=FALSE)
  cat('\nSaved comparison:',file.path(basename(output),'main_results.csv'),'\n')
  if(any(raw$status!='ok')||any(raw$outer_calls_success<raw$outer_calls_requested))
    warning('Some fits failed; counts, errors and spent time are retained. See all_starts.csv.',call.=FALSE)
  invisible(list(output_dir=output,data_dir=data_root,main=main,raw=raw))
}

# The public simulation module owns the observation generator, seeds and metrics.
timing_source_paths <- function(root) {
  sim <- file.path(dirname(root), "simulations")
  paths <- c(file.path(sim, "core.R"), sort(list.files(file.path(sim, "R"),
             pattern="[.]R$", full.names=TRUE)))
  c(setNames(paths, paste0("simulations/", substring(paths, nchar(sim)+2L))),
    entry=file.path(root, "driver.R"), timing=file.path(root, "R", "timing.R"))
}

# Both timing protocols use the same steady clock; compiling it is outside the timed interval.
timing_clock <- function() {
  timer <- new.env(parent=globalenv())
  Rcpp::cppFunction(
    code='double cpp_clock() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }',
    includes='#include <chrono>', plugins='cpp11', env=timer,
    cacheDir=file.path(tempdir(), 'study_clock'), showOutput=FALSE, verbose=FALSE)
  timer$cpp_clock
}

run_selected <- function(root, overrides) {
  e <- environment(run_selected)
  e$.size_source_files <- timing_source_paths(root)
  ctl <- utils::modifyList(size_defaults(), overrides)
  size_validate(ctl)
  if (utils::packageVersion("dwLBM") != "0.1.1")
    stop("Install the bundled dwLBM 0.1.1 for the timing studies.")
  e$cpp_clock <- timing_clock()
  run_size_profiles(root, ctl)
}


# Panel (b). One common KM start, 50 outer iterations and a terminal M-step.

fixed50_defaults <- function() list(
    output_dir="results_fixed50", package="dwLBM",
    n_values=c(50L,100L,200L,400L,600L,800L,1000L),
    replications=100L, seed=20261013L,
    km_nstart=1L, km_max_iter=100L, init_softness=0.05,
    resume=TRUE, retry_failed=FALSE, warmup=TRUE,
    export_plots=TRUE, save_full_fits=FALSE
  )
run_fixed50 <- function(root, overrides) {
  cfg <- utils::modifyList(fixed50_defaults(), overrides)
  integer1 <- function(x,lower=1L) is.numeric(x)&&length(x)==1L&&is.finite(x)&&
    x>=lower&&x<=.Machine$integer.max&&x==floor(x)
  for(n in c("replications","seed","km_nstart","km_max_iter")) {
    if(!integer1(cfg[[n]]))stop("Invalid ",n)
    cfg[[n]] <- as.integer(cfg[[n]])
  }
  if(!is.numeric(cfg$n_values)||!length(cfg$n_values)||any(!is.finite(cfg$n_values))||
     any(cfg$n_values<3|cfg$n_values!=floor(cfg$n_values)|cfg$n_values>.Machine$integer.max)||
     any(diff(cfg$n_values)<=0))stop("n_values must be increasing integer sizes >= 3.")
  cfg$n_values <- as.integer(cfg$n_values)
  for(n in c("resume","retry_failed","warmup","export_plots","save_full_fits"))
    if(!is.logical(cfg[[n]])||length(cfg[[n]])!=1L||is.na(cfg[[n]]))stop("Invalid ",n)
  if(!is.numeric(cfg$init_softness)||length(cfg$init_softness)!=1L||
     !is.finite(cfg$init_softness)||cfg$init_softness<=0||cfg$init_softness>=1)
    stop("init_softness must be in (0,1).")
  for(n in c("output_dir","package"))
    if(!is.character(cfg[[n]])||length(cfg[[n]])!=1L||is.na(cfg[[n]])||!nzchar(cfg[[n]]))
      stop("Invalid ",n)
  if(!identical(cfg$package,"dwLBM"))stop("This release uses dwLBM.")

  # Set thread environment before loading the VEM package. When installed,
  # RhpcBLASctl also applies the limit to an already initialized BLAS runtime.
  thread_vars <- c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS")
  old_threads <- Sys.getenv(thread_vars,unset=NA_character_)
  do.call(Sys.setenv,as.list(setNames(rep("1",length(thread_vars)),thread_vars)))
  on.exit({
    Sys.unsetenv(names(old_threads)[is.na(old_threads)])
    if(any(!is.na(old_threads)))do.call(Sys.setenv,as.list(old_threads[!is.na(old_threads)]))
  },add=TRUE)
  thread_note <- "Thread environment requested at 1; active BLAS limit not queried. Start a fresh R session."
  if(requireNamespace("RhpcBLASctl",quietly=TRUE)) {
    old_blas <- RhpcBLASctl::blas_get_num_procs()
    old_omp <- RhpcBLASctl::omp_get_max_threads()
    RhpcBLASctl::blas_set_num_threads(1L);RhpcBLASctl::omp_set_num_threads(1L)
    on.exit({RhpcBLASctl::blas_set_num_threads(old_blas)
             RhpcBLASctl::omp_set_num_threads(old_omp)},add=TRUE)
    thread_note <- paste("RhpcBLASctl applied; reported BLAS threads:",
      RhpcBLASctl::blas_get_num_procs(),"OMP:",RhpcBLASctl::omp_get_max_threads())
  }
  for(p in c(cfg$package,"Rcpp"))
    if(!requireNamespace(p,quietly=TRUE))stop("Install the previously supplied package/dependency: ",p)
  if(utils::packageVersion(cfg$package)!="0.1.1")stop("Use ",cfg$package," 0.1.1 for the timing studies.")
  package_fit <- dwLBM::fit_dw_lbm
  methods <- c("LBM-MF","DW-MF-VEM","DW-S-VEM")
  fit_control <- list(max_iter=50L,min_iter=10L,patience=5L,tol=1e-8,
    numerical_tol=1e-10,early_stop=FALSE,kappa_X=1,kappa_Z=1,
    sigma_mode="fixed",progress_every=0L)

  # Load the shared Gaussian data-generation, topology and evaluation helpers.
  core <- parent.env(environment(run_fixed50))
  source_paths <- timing_source_paths(root)
  needed <- c("normalize_scenario","data_spec","main_size_scenarios","override_scenarios",
    "generate_complete_data","prepare_dataset","seed_key","object_id","with_seed",
    "one_hot","evaluate_fit")
  if(any(!vapply(needed,exists,FALSE,envir=core,mode="function",inherits=FALSE)))
    stop("The original generation/evaluation interfaces are incomplete.")

  output <- cfg$output_dir
  if(!grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\)",output))output <- file.path(root,output)
  output <- file.path(output,paste0("TT_gaussian_k1_",cfg$package))
  if(.Platform$OS.type=="windows"&&nchar(file.path(output,"checkpoints","n2000_rep100.rds.bak"))>240)
    stop('Output path too long. Choose a shorter --output directory.')
  for(p in c(output,file.path(output,"checkpoints"))) {
    dir.create(p,recursive=TRUE,showWarnings=FALSE)
    if(!dir.exists(p))stop("Cannot create output directory: ",p)
  }
  lock <- file.path(output,"running.lock")
  if(!dir.create(lock,showWarnings=FALSE))stop("Output directory is locked: ",lock,
    ". If a previous R process crashed, confirm it has stopped and delete this lock directory.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  writeLines(paste(Sys.getpid(),Sys.time()),file.path(lock,"owner.txt"))

  clock <- timing_clock()
  capture <- function(expr) {
    notes <- character();begin <- clock()
    value <- tryCatch(withCallingHandlers(force(expr),warning=function(w) {
      notes <<- c(notes,conditionMessage(w));invokeRestart("muffleWarning")
    }),error=function(e)e)
    seconds <- clock()-begin
    failed <- inherits(value,"error")
    list(value=if(failed)NULL else value,seconds=seconds,
      error=if(failed)conditionMessage(value)else"",warnings=paste(unique(notes),collapse=" | "))
  }
  make_initial <- function(Y,seed) capture(core$with_seed(seed,{
    # Same external two-way KM formula as the previous 30-start size script.
    # All observations are present, so no imputation is needed.
    z <- stats::kmeans(Y,centers=3L,nstart=cfg$km_nstart,iter.max=cfg$km_max_iter)$cluster
    w <- stats::kmeans(t(Y),centers=3L,nstart=cfg$km_nstart,iter.max=cfg$km_max_iter)$cluster
    list(tau=(1-cfg$init_softness)*core$one_hot(z,3L)+cfg$init_softness/3,
         eta=(1-cfg$init_softness)*core$one_hot(w,3L)+cfg$init_softness/3)
  }))
  check_fit <- function(f,method) {
    if(!identical(as.integer(f$iterations),50L)||!is.data.frame(f$trace)||
       !identical(as.integer(f$trace$iteration),seq_len(50L)))stop("Fit did not execute exactly 50 outer iterations.")
    if(!is.finite(f$elbo)||!is.finite(f$terminal_m_delta)||
       any(!is.finite(f$tau))||any(!is.finite(f$eta)))stop("Nonfinite fitted result.")
    if(!identical(f$control$early_stop,FALSE)||f$sigma!=1)stop("Wrong stopping/sigma settings.")
    if(method!="LBM-MF"&&max(abs(c(f$theta$pi,f$theta$omega)-1/3))>1e-12)
      stop("DW root priors are not fixed uniform.")
    invisible(TRUE)
  }
  fit_one <- function(d,initial,method) {
    invisible(gc())  # Explicit collection before, not inside, the timed package call.
    a <- capture(package_fit(Y=d$Y,K=3L,L=3L,init=initial,method=method,
      row_tree=d$fit_tree,col_tree=d$fit_col_tree,family="gaussian",sigma=1,control=fit_control))
    if(!nzchar(a$error)) {
      problem <- tryCatch({check_fit(a$value,method);""},error=conditionMessage)
      if(nzchar(problem))a$error <- problem
    }
    a
  }
  source_hashes <- tools::md5sum(source_paths);names(source_hashes) <- names(source_paths)
  pkg_root <- find.package(cfg$package)
  pkg_files <- c(file.path(pkg_root,"DESCRIPTION"),
    list.files(file.path(pkg_root,"libs"),recursive=TRUE,full.names=TRUE),
    list.files(file.path(pkg_root,"R"),pattern="\\.(rdb|rdx)$",full.names=TRUE))
  package_hashes <- setNames(unname(tools::md5sum(pkg_files)),substring(pkg_files,nchar(pkg_root)+2L))
  # Same scenario construction and data/first-KM-start seeds as the 30-start run.
  scenarios <- core$override_scenarios(core$main_size_scenarios(cfg$n_values,"TT","gaussian",.6,.6),
    list(r=.5,sigma=1,row_topology="balanced",col_topology="balanced"))
  scenarios <- lapply(scenarios,core$normalize_scenario)
  if(any(vapply(scenarios,function(s)s$M!=3L||s$N!=3L||s$missing!=0||
    s$delta_row!=0||s$delta_col!=0||max(abs(c(s$pi,s$omega)-1/3))>1e-12,FALSE)))
    stop("Expected K=L=3, complete data, correct trees and uniform roots.")
  frozen <- cfg;frozen[c("project_dir","output_dir","resume","retry_failed","export_plots",
    "save_full_fits","n_values","replications")] <- NULL
  manifest <- list(version="fixed50_vem_only_v1",configuration=frozen,fit_control=fit_control,
    source_hashes=source_hashes,package_hashes=package_hashes,
    package_version=as.character(utils::packageVersion(cfg$package)),
    dependencies=vapply(c("Rcpp","RcppArmadillo","Matrix"),function(p)as.character(utils::packageVersion(p)),""),
    R=R.version.string,platform=R.version$platform,
    BLAS=basename(unname(extSoftVersion()["BLAS"])),thread_note=thread_note,
    timing="one complete public package call: 50 M/E iterations plus terminal M; external KM excluded")
  previous <- size_read(file.path(output,"manifest.rds"))
  if(!is.null(previous)&&!identical(previous,manifest))stop(
    "Existing results have different code/settings/runtime. Choose another output_dir.")
  size_save(manifest,file.path(output,"manifest.rds"))
  manifest_id <- core$object_id(manifest)
  writeLines(capture.output(str(list(config=study_settings(cfg),manifest=manifest,scenarios=scenarios),max.level=4)),
    file.path(output,"settings.txt"))
  writeLines(capture.output(study_runtime_info()),file.path(output,"sessionInfo.txt"))
  writeLines(c(
    "Only LBM-MF, DW-MF-VEM and DW-S-VEM; one shared external KM start per dataset.",
    "TT Gaussian balanced binary trees; K=L=3; sigma=1; r=0.5; pS=pT=0.6; kappa_X=kappa_Z=1.",
    "Gaussian B is read from the existing data generator and recorded in settings.txt.",
    "Exactly 50 M-then-row/column-E outer iterations, then the original terminal M-step; early_stop=FALSE.",
    "elapsed_algorithm: wall time of the public package call, including its input checks, factor setup, terminal M and returned diagnostics.",
    "Data/tree generation, external KM, warm-up, compilation, explicit pre-call GC, metric evaluation and file I/O are excluded.",
    "elapsed_per_iteration = elapsed_algorithm/50 is an amortized cost, not an isolated single-iteration measurement.",
    "elapsed_with_initialization = elapsed_algorithm + the common external KM time (charged fully to each method).",
    "Method order is shuffled reproducibly for each dataset; methods are timed serially.",
    "Means use successful finite observations. MC SE = stats::sd(x)/sqrt(length(x)); at 100 successes the denominator is sqrt(100).",
    "paired_time_summary.csv restricts timing comparisons to datasets on which all three methods succeeded.",
    "With early stopping disabled, the package's converged=FALSE is expected and is not a failure.",
    "tolerance_met_at_50 records the convergence diagnostic only; it never shortens the run.",
    "Checkpoints retain errors/warnings and time spent on failures. No failed fit is counted as a successful zero-time fit.",
    "Resume skips completed datasets; retry_failed=TRUE reruns all three methods of an affected dataset together.",
    thread_note),file.path(output,"timing_definitions.txt"))

  cat("\nFixed-50 runtime: TT Gaussian | K=L=3 | r=0.5 | pS=pT=0.6 | kappa_X=kappa_Z=1\n",
    "m=n: ",paste(cfg$n_values,collapse=", "),"\nReplications: ",cfg$replications,
    "; VEM starts: 1 shared KM start; fixed iterations: 50; early_stop: FALSE\n",
    "Methods: ",paste(methods,collapse=", "),"\nOutput: ",basename(output),"\n",sep="")
  if(cfg$warmup) {
    s <- core$normalize_scenario(list(dgp="TT",family="gaussian",m=20L,n=20L,r=.5,pS=.6,pT=.6))
    b <- core$generate_complete_data(s,core$seed_key(cfg$seed,"fixed50_warmup_data"))
    d <- core$prepare_dataset(b,s,123L,456L)
    ini <- make_initial(d$Y,core$seed_key(cfg$seed,"fixed50_warmup_init"))
    if(nzchar(ini$error))stop("Warm-up initialization failed: ",ini$error)
    for(method in methods) {
      a <- fit_one(d,ini$value,method)
      if(nzchar(a$error))stop("Warm-up failed for ",method,": ",a$error)
    }
    cat("Warm-up completed (excluded from measurements).\n")
  }
  metric_keys <- c("ARI_row","ARI_col","CARI","RMSE_pi","RMSE_omega","RMSE_A","RMSE_C",
    "RMSE_mu","RMSE_F","RMSE_Y_observed")
  report_keys <- c("elapsed_algorithm","elapsed_per_iteration","elapsed_initialization",
    "elapsed_with_initialization",metric_keys,"iterations","tolerance_met_at_50")
  summarize <- function(raw) {
    write.csv(raw,file.path(output,"all_metrics.csv"),row.names=FALSE,na="NA")
    long <- counts <- paired <- list()
    complete <- vapply(split(raw,paste(raw$n,raw$replication,sep="/")),
      function(d)nrow(d)==3L&&all(d$status=="ok"),FALSE)
    raw$paired_ok <- unname(complete[paste(raw$n,raw$replication,sep="/")])
    for(n in sort(unique(raw$n)))for(method in methods) {
      d <- raw[raw$n==n&raw$method==method,,drop=FALSE];ok <- d$status=="ok"
      counts[[length(counts)+1L]] <- data.frame(n=n,method=method,requested=cfg$replications,
        processed=nrow(d),successful=sum(ok),failed=sum(!ok),paired_success=sum(d$paired_ok),
        metric_failed=sum(nzchar(d$metric_error)),
        spent_fit_mean_all=mean(d$fit_seconds_spent,na.rm=TRUE))
      for(key in report_keys) {
        x <- d[[key]][ok&is.finite(d[[key]])];b <- length(x)
        mu <- if(b)mean(x)else NA_real_;sd <- if(b>1)stats::sd(x)else NA_real_
        se <- if(b>1)sd/sqrt(b)else NA_real_
        long[[length(long)+1L]] <- data.frame(m=n,n=n,method=method,metric=key,n_metric=b,
          mean=mu,SD=sd,SE=se,mean_se=if(b)sprintf("%.6f (%s)",mu,
            if(is.finite(se))sprintf("%.6f",se)else"NA")else"NA")
      }
      for(key in c("elapsed_algorithm","elapsed_per_iteration","elapsed_with_initialization")) {
        x <- d[[key]][d$paired_ok&is.finite(d[[key]])];b <- length(x)
        paired[[length(paired)+1L]] <- data.frame(n=n,method=method,metric=key,n_paired=b,
          mean=if(b)mean(x)else NA_real_,SE=if(b>1)stats::sd(x)/sqrt(b)else NA_real_)
      }
    }
    long <- do.call(rbind,long)
    write.csv(long,file.path(output,"summary_mean_se.csv"),row.names=FALSE,na="NA")
    wide <- reshape(long[,c("m","n","metric","method","mean_se")],
      idvar=c("m","n","metric"),timevar="method",direction="wide")
    names(wide) <- sub("^mean_se\\.","",names(wide))
    write.csv(wide,file.path(output,"summary_mean_se_wide.csv"),row.names=FALSE,na="NA")
    write.csv(do.call(rbind,counts),file.path(output,"success_counts.csv"),row.names=FALSE,na="NA")
    write.csv(do.call(rbind,paired),file.path(output,"paired_time_summary.csv"),row.names=FALSE,na="NA")
    long
  }
  rows <- list()
  for(s in scenarios)for(replication in seq_len(cfg$replications)) {
    id <- core$object_id(core$data_spec(s))
    ds <- core$seed_key(cfg$seed,"data",id,replication)
    iseed <- core$seed_key(cfg$seed,"initial",id,replication,s$missing,"KM",1L)
    path <- file.path(output,"checkpoints",sprintf("n%d_rep%03d.rds",s$n,replication))
    old <- if(cfg$resume)size_read(path)else NULL
    if(!is.null(old)&&(!identical(old$manifest_id,manifest_id)||!identical(old$dataset_id,id)))
      stop("Incompatible checkpoint: ",path)
    if(!is.null(old)&&!(cfg$retry_failed&&any(old$rows$status!="ok"))) {
      rows[[length(rows)+1L]] <- old$rows
      cat(sprintf("[n=%d rep=%d/%d] resumed\n",s$n,replication,cfg$replications))
      next
    }
    b <- core$generate_complete_data(s,ds)
    d <- core$prepare_dataset(b,s,core$seed_key(cfg$seed,"mask",id,replication),
      core$seed_key(cfg$seed,"fit_tree",id,replication))
    if(any(!is.finite(d$Y)))stop("This experiment requires complete finite data.")
    initial <- make_initial(d$Y,iseed)
    init_id <- if(!nzchar(initial$error))core$object_id(initial$value)else NA_character_
    order <- core$with_seed(core$seed_key(cfg$seed,"fixed50_order",id,replication),sample(methods))
    answers <- saved <- list()
    cat(sprintf("[n=%d rep=%d/%d]\n",s$n,replication,cfg$replications))
    for(method in order) {
      a <- if(nzchar(initial$error))list(value=NULL,seconds=NA_real_,
        error=paste("Initialization:",initial$error),warnings="")else fit_one(d,initial$value,method)
      if(!nzchar(initial$error)&&!identical(init_id,core$object_id(initial$value)))
        stop("The common initial values were unexpectedly modified.")
      ok <- !nzchar(a$error);f <- a$value
      values <- setNames(rep(NA_real_,length(metric_keys)),metric_keys);metric_error <- ""
      if(ok) {
        f$tree <- if(method=="LBM-MF")NULL else d$fit_tree
        f$col_tree <- if(method=="LBM-MF")NULL else d$fit_col_tree
        f$stationary_residual <- if(method=="LBM-MF")NA_real_ else max(
          abs(as.numeric(f$theta$pi%*%f$theta$A)-f$theta$pi),
          abs(as.numeric(f$theta$omega%*%f$theta$C)-f$theta$omega))
        evaluation <- tryCatch(core$evaluate_fit(f,d),error=function(e)e)
        if(inherits(evaluation,"error"))metric_error <- conditionMessage(evaluation)
        else values <- evaluation$values[metric_keys]
      }
      ans <- data.frame(m=s$m,n=s$n,replication=replication,method=method,initialization="KM",
        n_starts=1L,run_order=match(method,order),data_seed=ds,init_seed=iseed,
        init_signature=init_id,status=if(ok)"ok"else"failed",error=a$error,
        warnings=paste(Filter(nzchar,c(initial$warnings,a$warnings)),collapse=" | "),
        metric_error=metric_error,iterations=if(ok)f$iterations else NA_integer_,
        early_stop=FALSE,package_converged=if(ok)f$converged else NA,
        tolerance_met_at_50=if(ok)as.numeric(tail(f$trace$stable_count,1)>=fit_control$patience)else NA_real_,
        elapsed_algorithm=if(ok)a$seconds else NA_real_,
        elapsed_per_iteration=if(ok)a$seconds/50 else NA_real_,
        elapsed_initialization=if(!nzchar(initial$error))initial$seconds else NA_real_,
        elapsed_with_initialization=if(ok)a$seconds+initial$seconds else NA_real_,
        fit_seconds_spent=a$seconds,initialization_seconds_spent=initial$seconds,
        final_elbo=if(ok)f$elbo else NA_real_,terminal_m_delta=if(ok)f$terminal_m_delta else NA_real_,
        as.list(values),stringsAsFactors=FALSE)
      answers[[method]] <- ans
      saved[[method]] <- if(!ok)list(error=a$error)else if(cfg$save_full_fits)f else
        f[c("method","iterations","trace","terminal_m_delta","terminal_components","theta","z","w")]
      cat(sprintf("  %-12s %-6s fit=%s s; iterations=%s\n",method,ans$status,
        if(ok)sprintf("%.6f",a$seconds)else"NA",if(ok)f$iterations else"NA"))
      if(!ok)cat("    ",a$error,"\n",sep="")
    }
    rr <- do.call(rbind,answers[methods]);rownames(rr) <- NULL
    size_save(list(manifest_id=manifest_id,dataset_id=id,data_seed=ds,init_seed=iseed,
      init_signature=init_id,scenario=s,rows=rr,results=saved),path)
    rows[[length(rows)+1L]] <- rr
    summary <- summarize(do.call(rbind,rows))
  }
  raw <- do.call(rbind,rows);rownames(raw) <- NULL
  summary <- summarize(raw)
  if(!identical(unname(tools::md5sum(source_paths)),unname(source_hashes)))
    stop("Source files changed while the experiment was running.")
  if(cfg$export_plots) {
    colors <- c("#0072B2","#D55E00","#009E73")
    for(metric in c("elapsed_algorithm","elapsed_per_iteration","elapsed_with_initialization","CARI")) {
      dd <- summary[summary$metric==metric,,drop=FALSE]
      if(!any(is.finite(dd$mean)))next
      draw <- function() {
        pdf(file.path(output,paste0(metric,".pdf")),width=6.5,height=4.5,useDingbats=FALSE)
        on.exit(dev.off(),add=TRUE)
        par(mar=c(4.3,4.6,1,1),family="serif")
        ylab <- switch(metric,elapsed_algorithm="50-iteration fitting time (s)",
          elapsed_per_iteration="Amortized time per iteration (s)",
          elapsed_with_initialization="Fitting + KM initialization time (s)",CARI="CARI")
        se <- ifelse(is.finite(dd$SE),dd$SE,0)
        yr <- range(c(dd$mean-se,dd$mean+se),finite=TRUE)
        if(diff(yr)==0)yr <- yr+c(-.01,.01)
        xr <- range(dd$n);if(diff(xr)==0)xr <- xr+c(-1,1)
        plot(NA,xlim=xr,ylim=yr,xlab=expression(m==n),ylab=ylab)
        for(j in seq_along(methods)) {
          x <- dd[dd$method==methods[j],];x <- x[order(x$n),]
          lines(x$n,x$mean,type="b",lty=j,pch=c(16,17,15)[j],col=colors[j],lwd=1.5)
          good <- is.finite(x$mean)&is.finite(x$SE)&x$SE>0
          segments(x$n[good],x$mean[good]-x$SE[good],x$n[good],x$mean[good]+x$SE[good],col=colors[j])
        }
        legend("topleft",legend=methods,col=colors,lty=1:3,pch=c(16,17,15),bty="n",cex=.85)
      }
      draw()
    }
  }
  cat("\nFinished. Summary: ",file.path(basename(output),"summary_mean_se_wide.csv"),"\n",sep="")
  if(any(raw$status!="ok")||any(nzchar(raw$metric_error)))warning(
    "Some fits or evaluations failed. Inspect all_metrics.csv and success_counts.csv.",call.=FALSE)
  invisible(list(output_dir=output,raw=raw,summary=summary))
}

# Replot the retained methods from summary files, without running any fits.
timing_plot <- function(out) {
  read_panel <- function(path,key) {
    if (!file.exists(path)) stop("Missing timing summary: ", path)
    d <- utils::read.csv(path,check.names=FALSE)
    d <- d[d$metric==key & is.finite(d$mean) & d$mean>0,,drop=FALSE]
    if (!nrow(d)) stop("No positive timing values for ",key)
    d
  }
  a <- read_panel(file.path(out,"timing-selected","kappa_1","TT","gaussian","results",
                            "summary_mean_se.csv"),"elapsed_selected_with_initialization")
  b <- read_panel(file.path(out,"timing-fixed50","TT_gaussian_k1_dwLBM","summary_mean_se.csv"),
                  "elapsed_algorithm")
  figures <- file.path(out,"figures","timing")
  dir.create(figures,recursive=TRUE,showWarnings=FALSE)
  draw <- function(d,file,styles,panel) {
    grDevices::pdf(file,width=7,height=4.7,useDingbats=FALSE)
    on.exit(grDevices::dev.off())
    panel_a <- panel=="selected"
    x <- if (panel_a) d$n else as.double(d$m)*d$n
    xlabel <- if(panel_a)expression(m==n) else expression(m*n)
    ylabel <- if(panel_a)"Mean selected-start time (seconds)" else "Mean fitting time (seconds)"
    graphics::plot(x,d$mean,type="n",log=if(panel_a)"y" else "xy",xlab=xlabel,ylab=ylabel)
    for(i in seq_len(nrow(styles))) {
      idx <- which(d$method==styles$method[i])
      idx <- idx[order(x[idx])]
      graphics::lines(x[idx],d$mean[idx],type="b",pch=styles$pch[i],lty=styles$lty[i],col=styles$col[i])
    }
    graphics::legend("topleft",legend=styles$method,pch=styles$pch,lty=styles$lty,col=styles$col,
                     bty="n",cex=.8)
  }
  methods <- c("LBM-MF","DW-MF-VEM","DW-S-VEM")
  colors <- c("#009E73","#D55E00","#0072B2")
  a_styles <- data.frame(method=size_registry()$method,col=rep(colors,each=2L),
                         lty=rep(1:2,3L),pch=rep(c(16L,1L),3L))
  b_styles <- data.frame(method=methods,col=colors,lty=1L,pch=c(16L,17L,15L))
  draw(a,file.path(figures,"timing-selected.pdf"),a_styles,"selected")
  draw(b,file.path(figures,"timing-fixed50.pdf"),b_styles,"fixed50")
  invisible(figures)
}
