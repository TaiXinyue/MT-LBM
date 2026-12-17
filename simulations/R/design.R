# Estimation and simulation controls.
default_fit_control <- function() list(
  kappa_X=1, kappa_Z=1,             # Manual fixed multipliers; TT methods only.
  n_starts=3L, max_iter=500L, min_iter=10L, patience=5L,
  tol=1e-8, numerical_tol=1e-10, early_stop=TRUE,
  init_softness=.05, km_nstart=10L, km_max_iter=100L,
  mean_bounds=list(gaussian=c(-20,20),bernoulli=c(1e-10,1-1e-10),poisson=c(1e-10,1e4)),
  strict_dependencies=TRUE, save_all_starts=TRUE)
default_run_control <- function() list(
  replications=100L, seed=20261013L,
  output_dir=file.path(dirname(project_root()),'results','simulations'), resume=TRUE, retry_failed=FALSE,
  print_all_metrics=FALSE, print_summary=FALSE, summary_digits=6L,
  methods=paper_km_methods(), fit=default_fit_control())

validate_mean_bounds <- function(family, bounds) {
  limits<-bounds[[family]]
  if(length(limits)!=2||any(!is.finite(limits))||limits[1]>=limits[2])stop('Invalid mean bounds.')
  if(family=='bernoulli'&&(limits[1]<=0||limits[2]>=1))stop('Bernoulli bounds must be inside (0,1).')
  if(family=='poisson'&&limits[1]<=0)stop('Poisson lower bound must be positive.')
  invisible(limits)
}

validate_control <- function(ctl) {
  f<-ctl$fit
  ints<-c(ctl$replications,f$n_starts,f$max_iter,f$min_iter,f$patience)
  if(any(!is.finite(ints)) || any(ints<1) || any(ints!=floor(ints))) stop('Invalid replication/iteration counts.')
  if(length(ctl$summary_digits)!=1L || !is.finite(ctl$summary_digits) ||
     ctl$summary_digits<0 || ctl$summary_digits>15 || ctl$summary_digits!=floor(ctl$summary_digits))
    stop('summary_digits must be an integer from 0 to 15.')
  if(length(ctl$seed)!=1L || !is.finite(ctl$seed) || ctl$seed!=floor(ctl$seed) ||
     ctl$seed<0 || ctl$seed>.Machine$integer.max)stop('Invalid seed.')
  if(f$tol<=0 || f$numerical_tol<=0 || f$init_softness<=0 || f$init_softness>=1)stop('Invalid tolerances.')
  if(any(!is.finite(c(f$kappa_X,f$kappa_Z)))||any(c(f$kappa_X,f$kappa_Z)<=0))stop('Kappa values must be finite and positive.')
  for(family in c('gaussian','bernoulli','poisson'))validate_mean_bounds(family,f$mean_bounds)
  if(any(!ctl$methods%in%method_registry()$method) || anyDuplicated(ctl$methods)) stop('Unknown/duplicate methods.')
  invisible(ctl)
}

# Scenario definitions used by simulations and timing studies.
scenario_label <- function(s) {
  s<-normalize_scenario(s)
  paste(s$dgp,s$family,paste0('m',s$m),paste0('n',s$n),paste0('K',s$M,'x',s$N),
    paste0('r',s$r),paste0('p',signif(s$pS,5),'-',signif(s$pT,5)),
    s$row_topology,s$col_topology,paste0('miss',s$missing),
    paste0('err',s$delta_row,'-',s$delta_col),sep='_')
}
name_scenarios <- function(x){names(x)<-vapply(x,scenario_label,'');x}
override_scenarios <- function(scenarios,parameters=list(),keep_names=FALSE) {
  out<-lapply(scenarios,function(s)modifyList(s,parameters))
  if(keep_names)out else name_scenarios(out)
}
main_size_scenarios <- function(n_values=c(100L,200L,400L,600L,800L,1000L),
 dgp_types=c('LBM','TT'),families='gaussian',pS=.6,pT=.6) {
  out<-list()
  for(dgp in dgp_types)for(family in families)for(n in n_values)
    out[[length(out)+1L]]<-list(dgp=dgp,family=family,m=n,n=n,pS=pS,pT=pT)
  name_scenarios(out)
}

# Return one row per published setting. Names are keys in the output tables.
simulation_plan <- function(family, study, dgp='TT') {
  if (!family %in% c('gaussian','bernoulli','poisson')) stop('Unknown emission family.')
  tree_studies <- c('tree-error','topology','estimated-trees','aspect','roots')
  if (!study %in% c('size','signal','dependence',tree_studies)) stop('Unknown simulation study.')
  if (study %in% tree_studies && family != 'gaussian') stop('This tree study uses Gaussian data.')
  allowed <- switch(study, size=c('LBM','TT'), signal=c('LBM','TT'),
    aspect=c('LBM','CC','TC','TT'), roots=c('CC','TC','TT'), 'TT')
  if (!dgp %in% allowed) stop('Generating mechanisms for this study: ',paste(allowed,collapse=', '))

  base <- list(dgp=dgp,family=family,m=400L,n=400L,r=.5,pS=.6,pT=.6)
  cases <- list()
  extra <- NULL
  if (study %in% c('size','signal','dependence')) {
    values <- switch(study, size=c(100L,200L,400L,600L,800L,1000L),
      signal=if(family=='gaussian') c(.4,.5,.6,.7,.8) else c(.3,.4,.5,.6,.7,.8),
      dependence=c(1/5,1/4,1/3,1/2,2/3,4/5))
    cases <- lapply(values,function(value) {
      s <- base
      if(study=='size') s$m <- s$n <- as.integer(value)
      if(study=='signal') s$r <- value
      if(study=='dependence') s$pS <- s$pT <- value
      s
    })
    names(cases) <- paste0(switch(study,size='n',signal='r',dependence='p'),sprintf('%02d',seq_along(values)))
  } else if (study=='aspect') {
    rows <- c(100L,200L,400L,800L,1600L)
    cases <- lapply(seq_along(rows), function(i) modifyList(base,list(m=rows[i],n=rev(rows)[i])))
    names(cases) <- sprintf('s%02d',seq_along(cases))
  } else if (study=='roots') {
    roots <- list(U=rep(1/3,3),N1=c(.5,.3,.2),N2=c(.6,.3,.1),N3=c(.8,.1,.1))
    cases <- lapply(roots,function(p) modifyList(base,list(pi=p,omega=p)))
  } else if (study=='topology') {
    types <- c(C='path',B='balanced',M='mst')
    for (row in names(types)) for (col in names(types)) {
      key <- paste0(row,col)
      # Historical CC and BC runs used these DGP names in the data seed.
      mechanism <- switch(key,CC='CC',BC='TC','TT')
      cases[[key]] <- modifyList(base,list(dgp=mechanism,
        row_topology=unname(types[row]),col_topology=unname(types[col])))
    }
  } else if (study=='tree-error') {
    cases <- list(d0=base)
    for (axis in c('row','column','both')) for (i in 1:3) {
      delta <- c(.10,.25,.50)[i]
      key <- paste0(switch(axis,row='R',column='C',both='B'),sprintf('%02d',i))
      cases[[key]] <- modifyList(base,list(delta_row=if(axis!='column')delta else 0,
                                         delta_col=if(axis!='row')delta else 0))
    }
  } else if (study=='estimated-trees') {
    noise <- c(0,.01,.03,.05)
    extra <- do.call(rbind,lapply(c('B','M'),function(truth) {
      data.frame(scenario=c(paste0(truth,'_O'),paste0(truth,sprintf('_s%02d',seq_along(noise)-1L))),
        truth_type=truth,fit_source=c('oracle',rep('observed_distance_MST',length(noise))),
        coord_noise_sd=c(NA_real_,noise),noise_index=c(NA_integer_,seq_along(noise)-1L))
    }))
    cases <- setNames(lapply(extra$truth_type,function(tt) {
      topology <- if(tt=='B') 'balanced' else 'mst'
      modifyList(base,list(row_topology=topology,col_topology=topology))
    }),extra$scenario)
  }

  cases <- lapply(cases,normalize_scenario)
  design <- do.call(rbind,lapply(names(cases),function(key) {
    s <- cases[[key]]
    data.frame(scenario=key,dgp=s$dgp,family=s$family,m=s$m,n=s$n,K=s$M,L=s$N,r=s$r,
      pS=s$pS,pT=s$pT,row_topology=s$row_topology,col_topology=s$col_topology,
      delta_row=s$delta_row,delta_col=s$delta_col,
      pi=paste(s$pi,collapse=','),omega=paste(s$omega,collapse=','))
  }))
  if(!is.null(extra)) design <- cbind(design,extra[setdiff(names(extra),'scenario')])
  control <- default_run_control()
  if(study %in% c('aspect','roots')) control$fit$n_starts <- 1L
  list(family=family,study=study,dgp=dgp,name=paste(family,study,dgp,sep='_'),
       scenarios=cases,design=design,control=control)
}
