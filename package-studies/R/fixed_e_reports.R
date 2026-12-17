# Large-matrix fixed-true-parameter inference reports. No fitting or evidence
# calculation occurs here. Absolute KL/gap values are deliberately not reported.

lk_split <- function(d,keys) {
  if(!nrow(d))return(list())
  split(seq_len(nrow(d)),do.call(interaction,c(lapply(d[keys],as.character),
    list(drop=TRUE,lex.order=TRUE))),drop=TRUE)
}
lk_stat <- function(x,prefix) {
  x<-x[is.finite(x)]
  stats::setNames(list(if(length(x))mean(x)else NA_real_,
    if(length(x)>1L)stats::sd(x)else NA_real_,length(x)),paste0(prefix,c('_mean','_SD','_n')))
}
lk_requested <- function(d,cfg=NULL) {
  fields<-intersect(c('n_repetitions_requested','n_repetitions_requested_MF',
    'n_repetitions_requested_S','n_repetitions_requested_SfromMF'),names(d))
  v<-unique(unlist(d[fields],use.names=FALSE));v<-v[is.finite(v)]
  if(length(v)>1L)stop('Inconsistent repetition budgets within one report setting.')
  if(length(v))return(v[1L])
  if(!is.null(cfg)&&!is.null(cfg$replications))cfg$replications else nrow(d)
}
lk_finite <- function(d) d$success%in%TRUE & is.finite(d$elbo)

lk_method_summary <- function(records,cfg=NULL) {
  keys<-c('m','n','p','r','method')
  metrics<-intersect(c('elbo','ARI_row','ARI_col','CARI',
    'ARI_row_marginal','ARI_col_marginal','CARI_marginal','used_K','used_L',
    'used_K_marginal','used_L_marginal','iterations','fit_sec','init_sec_total',
    'alignment_sec_total','all_starts_sec','total_fitting_sec','selected_start',
    'true_used_K','true_used_L'),names(records))
  rows<-lapply(lk_split(records,keys),function(ii){
    d<-records[ii,,drop=FALSE];ok<-lk_finite(d);scheduled<-lk_requested(d,cfg)
    a<-c(as.list(d[1,keys,drop=FALSE]),list(n_requested=scheduled,n_records=nrow(d),
      n_pending=max(0,scheduled-nrow(d)),n_success=sum(d$success%in%TRUE),
      n_finite=sum(ok),n_converged=sum(ok & d$converged%in%TRUE),
      n_nonconverged=sum(ok & d$converged%in%FALSE),
      n_starts_success=sum(d$n_starts_success,na.rm=TRUE),
      n_starts_requested=sum(d$n_starts_requested,na.rm=TRUE)))
    for(metric in metrics)a<-c(a,lk_stat(d[[metric]][ok],metric))
    as.data.frame(a,stringsAsFactors=FALSE,check.names=FALSE)
  })
  if(!length(rows))return(records[FALSE,keys,drop=FALSE])
  a<-do.call(rbind,rows);rownames(a)<-NULL
  a[do.call(order,unname(as.list(a[keys]))),,drop=FALSE]
}

lk_verify_pair_target <- function(ans,left='_MF',right='_S',eligible) {
  a<-ans[[paste0('common_target_hash',left)]]
  b<-ans[[paste0('common_target_hash',right)]]
  if(is.null(a)||is.null(b))stop('Common-target hashes are required for paired inference.')
  ok<-!is.na(a)&!is.na(b)&nzchar(a)&nzchar(b)&a==b
  if(any(eligible & !ok))stop('Paired fits do not share the same verified data/true-parameter target.')
  eligible & ok
}

lk_pairs <- function(records) {
  keys<-c('m','n','p','r','rep')
  mf<-records[records$method=='DW-MF-VEM',,drop=FALSE]
  ss<-records[records$method=='DW-S-VEM',,drop=FALSE]
  ans<-merge(mf,ss,by=keys,suffixes=c('_MF','_S'),all=TRUE,sort=TRUE)
  ans$complete_pair<-ans$success_MF%in%TRUE & ans$success_S%in%TRUE &
    is.finite(ans$elbo_MF)&is.finite(ans$elbo_S)
  ans$common_target_verified<-lk_verify_pair_target(ans,eligible=ans$complete_pair)
  ans$both_converged<-ans$complete_pair & ans$converged_MF%in%TRUE & ans$converged_S%in%TRUE
  # A prespecified objective-scale comparison tolerance, not a derived roundoff
  # bound, statistical test, or estimated value of the unavailable log evidence.
  ans$tie_tolerance<-1e-8*(1+pmax(abs(ans$elbo_MF),abs(ans$elbo_S)))
  ans$delta_KL<-ans$elbo_S-ans$elbo_MF
  ans$delta_KL[!ans$complete_pair]<-NA_real_
  ans$delta_ELBO<-ans$delta_KL
  ans$delta_KL_per_label<-ans$delta_KL/(ans$m+ans$n)
  ans$delta_KL_per_cell<-ans$delta_KL/(ans$m*ans$n)
  ans$S_wins<-ans$complete_pair & ans$delta_KL>ans$tie_tolerance
  ans$MF_wins<-ans$complete_pair & ans$delta_KL< -ans$tie_tolerance
  ans$tie<-ans$complete_pair & abs(ans$delta_KL)<=ans$tie_tolerance
  for(metric in intersect(c('ARI_row','ARI_col','CARI','ARI_row_marginal',
    'ARI_col_marginal','CARI_marginal','used_K','used_L'),names(records))) {
    nm<-paste0('delta_',metric,'_S_minus_MF')
    ans[[nm]]<-ans[[paste0(metric,'_S')]]-ans[[paste0(metric,'_MF')]]
    ans[[nm]][!ans$complete_pair]<-NA_real_
  }
  ans
}

lk_ci_stats <- function(x,prefix) {
  x<-x[is.finite(x)];nn<-length(x)
  avg<-if(nn)mean(x)else NA_real_;sd<-if(nn>1L)stats::sd(x)else NA_real_
  half<-if(nn>1L)stats::qt(.975,nn-1L)*sd/sqrt(nn)else NA_real_
  vals<-list(mean=avg,SD=sd,n=nn,median=if(nn)stats::median(x)else NA_real_,
    CI95_lower=avg-half,CI95_upper=avg+half)
  names(vals)<-paste0(prefix,'_',names(vals));vals
}
lk_pair_summary <- function(pairs,cfg=NULL) {
  keys<-c('m','n','p','r')
  rows<-lapply(lk_split(pairs,keys),function(ii){
    d<-pairs[ii,,drop=FALSE]
    a<-c(as.list(d[1,keys,drop=FALSE]),list(n_requested_pairs=lk_requested(d,cfg),
      n_recorded_pairs=nrow(d),n_complete_pairs=sum(d$complete_pair),
      n_both_converged=sum(d$both_converged)))
    for(subset in c('all_finite','both_converged')) {
      keep<-if(subset=='all_finite')d$complete_pair else d$both_converged
      x<-d$delta_KL[keep];tt<-d$tie_tolerance[keep];nn<-length(x)
      a<-c(a,stats::setNames(list(nn),paste0(subset,'_n')))
      for(metric in c('delta_KL','delta_KL_per_label','delta_KL_per_cell'))
        a<-c(a,lk_ci_stats(d[[metric]][keep],paste0(subset,'_',metric)))
      vals<-list(S_wins=sum(x>tt),MF_wins=sum(x< -tt),ties=sum(abs(x)<=tt),
        S_win_fraction=if(nn)mean(x>tt)else NA_real_,
        exact_sign_positive=sum(x>0),exact_sign_negative=sum(x<0),exact_sign_zero=sum(x==0))
      names(vals)<-paste0(subset,'_',names(vals));a<-c(a,vals)
    }
    for(nm in names(d)[grepl('^delta_.*_S_minus_MF$',names(d))])
      a<-c(a,lk_stat(d[[nm]][d$complete_pair],nm))
    as.data.frame(a,stringsAsFactors=FALSE,check.names=FALSE)
  })
  if(!length(rows))return(pairs[FALSE,keys,drop=FALSE])
  ans<-do.call(rbind,rows);rownames(ans)<-NULL;ans
}

lk_diagnostic_pairs <- function(primary,diagnostic) {
  keys<-c('m','n','p','r','rep')
  ans<-merge(primary[primary$method=='DW-MF-VEM',,drop=FALSE],diagnostic,
    by=keys,suffixes=c('_MF','_SfromMF'),all=TRUE,sort=TRUE)
  ans$complete_pair<-ans$success_MF%in%TRUE & ans$success_SfromMF%in%TRUE &
    is.finite(ans$elbo_MF)&is.finite(ans$elbo_SfromMF)
  ans$common_target_verified<-lk_verify_pair_target(ans,right='_SfromMF',eligible=ans$complete_pair)
  ans$elbo_gain<-ans$elbo_SfromMF-ans$elbo_MF
  ans$elbo_gain[!ans$complete_pair]<-NA_real_
  ans$KL_reduction_from_MF<-ans$elbo_gain
  ans$KL_reduction_per_label<-ans$elbo_gain/(ans$m+ans$n)
  ans$monotonicity_tolerance<-1e-8*(1+abs(ans$elbo_MF))
  ans$monotone<-rep(NA,nrow(ans))
  ans$monotone[ans$complete_pair]<-ans$elbo_gain[ans$complete_pair]>= -ans$monotonicity_tolerance[ans$complete_pair]
  ans
}

lk_start_pairs <- function(starts,records) {
  keys<-c('m','n','p','r','rep','start')
  if(is.null(starts)||!nrow(starts))return(NULL)
  need<-c(keys,'method','seed','success','converged','elbo')
  if(length(setdiff(need,names(starts))))return(NULL)
  if(anyNA(starts[c(keys,'method')])||anyDuplicated(starts[c(keys,'method')]))
    stop('Invalid or duplicate complete-start report keys.')
  # Fill common target metadata from retained-record headers if the individual
  # start records do not carry it. No inference is done here.
  if(!'common_target_hash'%in%names(starts)) {
    kk<-c('m','n','p','r','rep','method')
    headers<-records[,c(kk,'common_target_hash'),drop=FALSE]
    starts<-merge(starts,headers,by=kk,all.x=TRUE,sort=TRUE)
  }
  a<-starts[starts$method=='DW-MF-VEM',,drop=FALSE]
  b<-starts[starts$method=='DW-S-VEM',,drop=FALSE]
  ans<-merge(a,b,by=keys,suffixes=c('_MF','_S'),all=TRUE,sort=TRUE)
  ans$complete_pair<-ans$success_MF%in%TRUE & ans$success_S%in%TRUE &
    is.finite(ans$elbo_MF)&is.finite(ans$elbo_S)
  # A partial collection may contain starts before any method has a retained
  # record. Defer such pairs instead of assuming that their target is verified.
  target_known<-!is.na(ans$common_target_hash_MF)&!is.na(ans$common_target_hash_S)
  ans$complete_pair<-ans$complete_pair & target_known
  ans$common_target_verified<-lk_verify_pair_target(ans,eligible=ans$complete_pair)
  same_seed<-!is.na(ans$seed_MF)&!is.na(ans$seed_S)&ans$seed_MF==ans$seed_S
  if(any(ans$complete_pair & !same_seed))stop('Paired starts do not share their initialization seed.')
  ans$shared_initial_seed_verified<-ans$complete_pair & same_seed
  ans$both_converged<-ans$complete_pair & ans$converged_MF%in%TRUE & ans$converged_S%in%TRUE
  ans$delta_KL<-ans$elbo_S-ans$elbo_MF;ans$delta_KL[!ans$complete_pair]<-NA_real_
  ans$delta_KL_per_label<-ans$delta_KL/(ans$m+ans$n)
  ans$tie_tolerance<-1e-8*(1+pmax(abs(ans$elbo_MF),abs(ans$elbo_S)))
  ans$statistical_unit<-'start within data repetition; not an independent data replicate'
  ans
}

lk_plot_errorbars <- function(x,lower,upper,col,cap_fraction=.012) {
  ok<-is.finite(x)&is.finite(lower)&is.finite(upper)
  if(!any(ok))return(invisible(NULL))
  x<-x[ok];lower<-lower[ok];upper<-upper[ok]
  # Base arrows() warns for intervals shorter than its device-angle tolerance.
  # Segments preserve tiny intervals and their caps without changing the data.
  cap<-diff(graphics::par('usr')[1:2])*cap_fraction
  graphics::segments(x,lower,x,upper,col=col)
  graphics::segments(x-cap,lower,x+cap,lower,col=col)
  graphics::segments(x-cap,upper,x+cap,upper,col=col)
  invisible(NULL)
}

lk_plot_methods <- function(summary,path,metric) {
  sizes<-unique(summary[c('m','n')]);sizes<-sizes[order(sizes$m,sizes$n),,drop=FALSE]
  pv<-sort(unique(summary$p));nr<-max(1L,nrow(sizes));nc<-max(1L,length(pv))
  grDevices::pdf(path,width=3.7*nc,height=3.4*nr,useDingbats=FALSE)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::par(mfrow=c(nr,nc),mar=c(4.1,4.3,2.3,.7),oma=c(1.6,0,0,0))
  if(!nrow(summary)){graphics::plot.new();graphics::text(.5,.5,'No retained results');return(invisible(path))}
  cols<-c('DW-MF-VEM'='#2166AC','DW-S-VEM'='#D6604D')
  yl<-switch(metric,ARI_row='Row ARI (joint MAP)',ARI_col='Column ARI (joint MAP)',
    CARI='CARI (joint MAP)',total_fitting_sec='All-start total fitting time (s)',metric)
  for(si in seq_len(nrow(sizes)))for(p in pv) {
    d<-summary[summary$m==sizes$m[si]&summary$n==sizes$n[si]&summary$p==p,,drop=FALSE]
    means<-d[[paste0(metric,'_mean')]];ss<-d[[paste0(metric,'_SD')]];ss[!is.finite(ss)]<-0
    good<-is.finite(means);title<-sprintf('%d x %d; p=%g',sizes$m[si],sizes$n[si],p)
    if(!any(good)){graphics::plot.new();graphics::title(title);graphics::text(.5,.5,'No finite results');next}
    xr<-range(d$r);if(diff(xr)==0)xr<-xr+c(-.03,.03)
    yr<-range(c(means[good]-ss[good],means[good]+ss[good],0));if(diff(yr)==0)yr<-yr+c(-.01,.01)
    graphics::plot(xr,yr,type='n',xlab='Signal r',ylab=yl,main=title)
    graphics::abline(h=0,col='grey85',lty=3)
    for(j in seq_along(cols)) {
      a<-d[d$method==names(cols)[j],,drop=FALSE];a<-a[order(a$r),,drop=FALSE]
      y<-a[[paste0(metric,'_mean')]];sd<-a[[paste0(metric,'_SD')]];ok<-is.finite(y)
      graphics::lines(a$r[ok],y[ok],type='b',col=cols[j],pch=15+j,lty=j)
      er<-ok&is.finite(sd)&sd>0
      if(any(er))lk_plot_errorbars(a$r[er],y[er]-sd[er],y[er]+sd[er],col=cols[j])
    }
    graphics::legend('topright',names(cols),col=cols,pch=c(16,17),lty=1:2,bty='n',cex=.7)
  }
  graphics::mtext('Fixed true parameters; mean +/- sample SD; finite nonconverged fits retained.',side=1,outer=TRUE,cex=.7)
  invisible(path)
}

lk_plot_delta <- function(summary,path,metric='delta_KL') {
  sizes<-unique(summary[c('m','n')]);sizes<-sizes[order(sizes$m,sizes$n),,drop=FALSE]
  pv<-sort(unique(summary$p));nr<-max(1L,nrow(sizes));nc<-max(1L,length(pv))
  grDevices::pdf(path,width=3.7*nc,height=3.4*nr,useDingbats=FALSE)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::par(mfrow=c(nr,nc),mar=c(4.1,4.3,2.3,.7),oma=c(1.6,0,0,0))
  if(!nrow(summary)){graphics::plot.new();graphics::text(.5,.5,'No paired results');return(invisible(path))}
  prefix<-paste0('all_finite_',metric)
  yl<-switch(metric,delta_KL='KL(MF) - KL(S)',delta_KL_per_label='[KL(MF) - KL(S)] / (m+n)',
    delta_KL_per_cell='[KL(MF) - KL(S)] / (m*n)',metric)
  for(si in seq_len(nrow(sizes)))for(p in pv) {
    d<-summary[summary$m==sizes$m[si]&summary$n==sizes$n[si]&summary$p==p,,drop=FALSE];d<-d[order(d$r),,drop=FALSE]
    y<-d[[paste0(prefix,'_mean')]];lo<-d[[paste0(prefix,'_CI95_lower')]];hi<-d[[paste0(prefix,'_CI95_upper')]]
    ok<-is.finite(y);title<-sprintf('%d x %d; p=%g',sizes$m[si],sizes$n[si],p)
    if(!any(ok)){graphics::plot.new();graphics::title(title);graphics::text(.5,.5,'No finite pairs');next}
    xr<-range(d$r);if(diff(xr)==0)xr<-xr+c(-.03,.03)
    yr<-range(c(0,y[ok],lo[is.finite(lo)],hi[is.finite(hi)]));if(diff(yr)==0)yr<-yr+c(-.01,.01)
    graphics::plot(xr,yr,type='n',xlab='Signal r',ylab=yl,main=title)
    graphics::abline(h=0,col='grey60',lty=2)
    graphics::lines(d$r[ok],y[ok],type='b',pch=16,col='#5B3A91')
    er<-ok&is.finite(lo)&is.finite(hi)&hi>lo
    if(any(er))lk_plot_errorbars(d$r[er],lo[er],hi[er],col='#5B3A91')
  }
  graphics::mtext('Paired mean differences with pointwise 95% t intervals; positive values favor S.',side=1,outer=TRUE,cex=.7)
  invisible(path)
}

lk_report <- function(records,starts=NULL,outdir,cfg=NULL) {
  required<-c('m','n','p','r','rep','method','success','converged','elbo',
    'n_starts_success','n_starts_requested','fixed_parameters','m_steps','common_target_hash')
  missing<-setdiff(required,names(records));if(length(missing))stop('Missing report fields: ',paste(missing,collapse=', '))
  forbidden<-intersect(c('loglik','gap','relative_gap','gap_per_cell','row_marginal_mae',
    'col_marginal_mae','row_edge_TV','col_edge_TV'),names(records))
  if(length(forbidden))stop('Large-sample reports must omit unavailable exact-reference fields: ',paste(forbidden,collapse=', '))
  keys<-c('m','n','p','r','rep','method')
  if(anyNA(records[keys])||anyDuplicated(records[keys]))stop('Invalid or duplicate retained-result keys.')
  if(any(!records$method%in%c('DW-MF-VEM','DW-S-VEM','DW-S-from-MF')))stop('Unknown large-sample method name.')
  ok<-lk_finite(records)
  if(any(ok & (!(records$fixed_parameters%in%TRUE)|is.na(records$m_steps)|records$m_steps!=0L)))
    stop('A successful record does not certify fixed true parameters and zero M steps.')
  if(any(ok & (is.na(records$common_target_hash)|!nzchar(records$common_target_hash))))
    stop('A successful record is missing its common-target hash.')
  if(!dir.exists(outdir)&&!dir.create(outdir,recursive=TRUE))stop('Cannot create report directory: ',outdir)
  write<-function(x,name)utils::write.csv(x,file.path(outdir,name),row.names=FALSE,na='NA')
  write(records,'comparison_records.csv');if(!is.null(starts))write(starts,'starts.csv')
  primary<-records[records$method%in%c('DW-MF-VEM','DW-S-VEM'),,drop=FALSE]
  diagnostic<-records[records$method=='DW-S-from-MF',,drop=FALSE]
  summary<-lk_method_summary(primary,cfg);pairs<-lk_pairs(primary);ps<-lk_pair_summary(pairs,cfg)
  diag_summary<-lk_method_summary(diagnostic,cfg)
  write(summary,'method_summary.csv');write(pairs,'paired_results.csv');write(ps,'paired_summary.csv')
  write(diagnostic,'diagnostic_records.csv');write(diag_summary,'diagnostic_method_summary.csv')
  if(nrow(diagnostic))write(lk_diagnostic_pairs(primary,diagnostic),'diagnostic_MF_to_S_pairs.csv')
  sp<-lk_start_pairs(starts,primary);if(!is.null(sp))write(sp,'paired_starts.csv')
  if(nrow(summary))for(metric in c('ARI_row','ARI_col','CARI','total_fitting_sec'))
    if(paste0(metric,'_mean')%in%names(summary))lk_plot_methods(summary,file.path(outdir,paste0(metric,'_by_signal.pdf')),metric)
  if(nrow(ps)) {
    lk_plot_delta(ps,file.path(outdir,'paired_KL_difference_by_signal.pdf'),'delta_KL')
    lk_plot_delta(ps,file.path(outdir,'paired_KL_difference_per_label_by_signal.pdf'),'delta_KL_per_label')
  }
  writeLines(c(
    'Large-matrix fixed-true-parameter E-only inference: report definitions',
    '',
    'Both methods optimize q at the SAME generating theta0 and data Y; no M step is performed.',
    'Common-target hashes identify the observed data and fixed model/trees for each data repetition.',
    'Each primary method retains the largest final ELBO over the same shared KM starts.',
    'The primary method_summary and paired reports exclude DW-S-from-MF.',
    'DW-S-from-MF is an additional, separately reported refinement of the retained MF distribution.',
    'Its computational budget is not equivalent to an independently initialized primary method.',
    '',
    'delta_KL = KL(q_MF || posterior_theta0) - KL(q_S || posterior_theta0)',
    '         = ELBO_S(theta0) - ELBO_MF(theta0). Positive values favor S.',
    'The common exact log evidence cancels algebraically; it is not evaluated or estimated.',
    'The ELBO difference gives the KL difference up to numerical arithmetic, not the two individual KL values.',
    'Absolute gap, absolute KL, relative gap, gap-reduction percentage, and exact-posterior marginal errors are unavailable.',
    'delta_KL_per_label = delta_KL/(m+n); delta_KL_per_cell = delta_KL/(m*n).',
    'These are descriptive size-normalized differences, not relative KL errors or estimated absolute gaps.',
    'No difference is clipped at zero or replaced by its absolute value.',
    '',
    'Win/tie counts use configured numerical comparison tolerance 1e-8*(1+max(abs(ELBO_MF),abs(ELBO_S))).',
    'This is not a derived machine-precision error bound, stopping-error certificate, or significance cutoff.',
    'The exact_sign_* fields count raw signed differences without a tolerance; tiny signs are only diagnostic.',
    'Pointwise 95% t intervals summarize paired DATA repetitions; no adjustment across grid settings is made.',
    'The all_finite analysis retains finite nonconverged fits; both_converged is reported separately.',
    'Paired_starts is an initialization diagnostic only. Starts within a data repetition are not independent data replicates.',
    '',
    'ARI_row, ARI_col and CARI use joint MAP decodings of the variational factors.',
    'The _marginal suffix denotes nodewise marginal-MAP decoding.',
    'CARI is computed from the Cartesian row-column partitions of matrix cells.',
    'Empty classes are retained; occupancy fields are diagnostic.',
    'A tighter bound or smaller KL does not guarantee better hard-clustering agreement.',
    '',
    'Every mean/SD has its own finite-value count. SD denotes sample standard deviation, not standard error.',
    'n_requested is the per-setting repetition budget; n_records and n_pending show collection completeness.',
    'total_fitting_sec = init_sec_total + alignment_sec_total + all_starts_sec.',
    'Initialization includes all KM starts and their permutation alignment; no exact-reference computation is charged.',
    'Compilation, disk persistence and reporting are not included in inference timing.',
    'No posterior-enumeration or evidence-estimation step is used in this large-sample experiment.'
  ),file.path(outdir,'REPORT_NOTES.txt'),useBytes=TRUE)
  invisible(list(method_summary=summary,paired_results=pairs,paired_summary=ps,
    diagnostic_summary=diag_summary,paired_starts=sp))
}


# Published KL panels

# Plot-only supplement. Base R; no model fitting, package installation or RNG use.

fp_path <- function(root, path) {
  path <- path.expand(path)
  if (grepl('^([A-Za-z]:[/\\\\]|/|\\\\\\\\)', path)) path else file.path(root, path)
}
fp_read <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                  fileEncoding = 'UTF-8-BOM')
}
fp_required <- function(d, cols, source) {
  miss <- setdiff(cols, names(d))
  if (length(miss)) stop('Missing columns in ', source, ': ', paste(miss, collapse = ', '))
}
fp_find_file <- function(dir, stem) {
  exact <- file.path(dir, paste0(stem, '.csv'))
  if (file.exists(exact)) return(exact)
  if (!dir.exists(dir)) return(character())
  # Also accept browser-download suffixes, e.g. method_summary(3).csv.
  found <- list.files(dir, pattern = paste0('^', stem, '([[:space:]]*\\([0-9]+\\))?\\.csv$'),
                      full.names = TRUE)
  if (length(found) > 1L) stop('Ambiguous CSV files in ', dir,
    '. Set DW_FIXED_PLOT_OVERRIDES$input_files explicitly.')
  found
}
fp_sources <- function(root, opt, stem = 'paired_summary', files = opt$input_files,
                       combined_first = FALSE) {
  if (!is.null(files)) {
    if (!is.character(files) || !length(files) || anyNA(files)) stop('Invalid explicit input files.')
    paths <- vapply(files, function(path) fp_path(root, path), '')
  } else {
    base <- fp_path(root, opt$input_dir)
    dirs <- c(base, file.path(base, 'combined'))
    if (combined_first) dirs <- rev(dirs)
    for (dir in dirs) {
      path <- fp_find_file(dir, stem)
      if (length(path)) return(normalizePath(path, winslash = '/', mustWork = TRUE))
    }
    dirs <- file.path(base, c('m100_n100', 'm200_n200', 'm400_n400'), 'reports')
    by_size <- lapply(dirs, fp_find_file, stem = stem)
    if (any(lengths(by_size) != 1L)) stop('Cannot find ', stem, ' summaries under ', base)
    paths <- unlist(by_size, use.names = FALSE)
  }
  if (any(!file.exists(paths))) stop('Missing input: ', paste(paths[!file.exists(paths)], collapse = ', '))
  normalizePath(paths, winslash = '/', mustWork = TRUE)
}
fp_read_sources <- function(paths) {
  a <- lapply(paths, fp_read)
  if (any(vapply(a, nrow, 0L) == 0L)) stop('An input summary is empty.')
  # Different report versions can have extra columns; retain the shared columns.
  common <- Reduce(intersect, lapply(a, names))
  out <- do.call(rbind, lapply(a, function(x) x[, common, drop = FALSE]))
  rownames(out) <- NULL
  out
}
fp_check_adjacent_records <- function(paths) {
  audits <- list()
  for (dir in unique(dirname(paths))) {
    stem <- 'paired_results'
    path <- fp_find_file(dir, stem)
    if (!length(path)) {
      audits[[length(audits) + 1L]] <- paste('No adjacent', stem, 'CSV: provenance must be the common-true-parameter E-only experiment.')
      next
    }
    d <- fp_read(path)
    fp_required(d, c('fixed_parameters_MF', 'fixed_parameters_S', 'm_steps_MF',
                     'm_steps_S', 'common_target_verified'), path)
    for (v in c('fixed_parameters_MF', 'fixed_parameters_S', 'common_target_verified'))
      if (anyNA(d[[v]]) || !all(d[[v]])) stop('Unverified common target in ', path)
    for (v in c('m_steps_MF', 'm_steps_S'))
      if (anyNA(d[[v]]) || any(d[[v]] != 0)) stop('Nonzero M steps in ', path)
    audits[[length(audits) + 1L]] <- paste('Verified fixed-parameter provenance:', basename(path))
  }
  unlist(audits)
}
fp_grid_check <- function(d) {
  if (anyNA(d[c('m', 'n', 'p', 'r')])) stop('Missing grid identifiers.')
  d <- d[abs(d$p - .6) < 1e-8 | abs(d$p - .85) < 1e-8, , drop = FALSE]
  d$p <- ifelse(abs(d$p - .6) < 1e-8, .6, .85)
  expected <- expand.grid(m = c(100L, 200L, 400L), p = c(.6, .85), r = c(.2, .5, 1))
  expected$n <- expected$m
  keys <- c('m', 'n', 'p', 'r')
  key <- function(x) do.call(paste, c(x[keys], sep = '|'))
  if (anyDuplicated(key(d))) stop('Duplicate plot settings; do not mix combined and size-specific summaries.')
  missing <- setdiff(key(expected), key(d))
  if (length(missing)) stop('Missing required plotted settings: ', paste(missing, collapse = '; '))
  if (length(setdiff(key(d), key(expected)))) stop('Unexpected sizes/signals in the dependent-prior summaries.')
  d <- d[match(key(expected), key(d)), , drop = FALSE]
  rownames(d) <- NULL
  d
}
fp_ci <- function(mean, sd, n) {
  if (any(!is.finite(mean)) || any(!is.finite(sd)) || any(sd < 0) ||
      any(!is.finite(n)) || any(n < 2) || any(n != floor(n)))
    stop('A 95% mean confidence interval requires finite means/SDs and at least two data repetitions.')
  half <- stats::qt(.975, n - 1) * sd / sqrt(n)
  data.frame(mean = mean, SD = sd, n_rep = n, lower = mean - half, upper = mean + half)
}
fp_large_data <- function(raw, opt) {
  fp_required(raw, c('m', 'n', 'p', 'r', 'all_finite_delta_KL_mean',
                    'all_finite_delta_KL_SD', 'all_finite_delta_KL_n'), 'large paired summary')
  d <- fp_grid_check(raw)
  fp_paired_intervals(d, opt)
}
fp_paired_intervals <- function(d, opt) {
  # Difference of paired ELBOs, not subtraction of independent marginal CIs.
  z <- fp_ci(d$all_finite_delta_KL_mean / (d$m + d$n),
             d$all_finite_delta_KL_SD / (d$m + d$n), d$all_finite_delta_KL_n)
  saved <- c('all_finite_delta_KL_per_label_mean', 'all_finite_delta_KL_per_label_SD',
             'all_finite_delta_KL_per_label_CI95_lower', 'all_finite_delta_KL_per_label_CI95_upper')
  if (all(saved %in% names(d))) {
    a <- as.matrix(d[saved]); b <- as.matrix(z[c('mean', 'SD', 'lower', 'upper')])
    if (any(!is.finite(a)) || max(abs(a - b)) > 1e-8 * (1 + max(abs(b))))
      stop('Stored per-label means/CIs do not match the paired mean/SD/count.')
  }
  fp_complete(d, z$n_rep, opt, paired = TRUE)
  cbind(d[c('m', 'n', 'p', 'r')], z)
}
fp_complete <- function(d, n, opt, paired) {
  issues <- character()
  if (any(n != opt$expected_repetitions)) issues <- c(issues, 'metric counts differ from expected_repetitions')
  eq <- if (paired) c('n_requested_pairs', 'n_complete_pairs', 'n_both_converged') else
    c('n_requested', 'n_success', 'n_converged')
  for (v in intersect(eq, names(d)))
    if (anyNA(d[[v]]) || any(d[[v]] != n)) issues <- c(issues, paste(v, 'does not equal the metric count'))
  for (v in intersect(c('n_evidence_failed', 'n_bound_violations'), names(d)))
    if (anyNA(d[[v]]) || any(d[[v]] != 0)) issues <- c(issues, paste(v, 'is nonzero'))
  if (length(issues)) {
    msg <- paste('Incomplete or inconsistent summaries:', paste(issues, collapse = '; '))
    if (!opt$allow_incomplete) stop(msg, '. Inspect the reports before setting allow_incomplete=TRUE.')
    warning(msg, call. = FALSE)
  }
}
fp_ylim <- function(d) {
  a <- range(c(0, d$lower, d$upper))
  span <- diff(a)
  if (span == 0) return(c(-.01, .01))
  c(if (a[1] < 0) a[1] - .04 * span else 0, a[2] + .07 * span)
}
# The two main-text large-sample panels share one device size and renderer.
fp_large_size <- function() c(width = 5.6, height = 4.0)
fp_large_pair_ylim <- function(raw) {
  chosen <- raw$m %in% c(100L, 200L, 400L) & raw$n == raw$m &
    ((abs(raw$p - .6) < 1e-8 & raw$r %in% c(.2, .5, 1)) |
     (abs(raw$r - .5) < 1e-8 & vapply(raw$p, function(p)
       any(abs(p - c(1/3, .6, .85)) < 1e-8), FALSE)))
  a <- raw[chosen, , drop = FALSE]
  fp_ylim(fp_ci(a$all_finite_delta_KL_mean / (a$m + a$n),
                a$all_finite_delta_KL_SD / (a$m + a$n), a$all_finite_delta_KL_n))
}
fp_large_panel <- function(d, xvar = 'r', ylim = fp_ylim(d), label = '') {
  stopifnot(xvar %in% c('r', 'p'))
  graphics::par(mar = c(3.9, 5.2, .8, .8), mgp = c(2.35, .65, 0),
                family = 'sans', cex = 1, cex.axis = .95, cex.lab = 1,
                font = 1, font.axis = 1, font.lab = 1,
                tcl = -.25, las = 1, xaxs = 'i', yaxs = 'i',
                lwd = 1, col = 'black', col.axis = 'black', col.lab = 'black')
  at <- if (xvar == 'r') c(.2, .5, 1) else c(1/3, .6, .85)
  labs <- if (xvar == 'r') c('0.2', '0.5', '1') else c('1/3', '0.6', '0.85')
  xl <- range(at) + c(-.06, .06) * diff(range(at))
  xlabel <- if (xvar == 'r') expression('Signal strength ' * r) else
    expression('Dependence parameter ' * p)
  graphics::plot(NA, xlim = xl, ylim = ylim, xlab = '', ylab = '', axes = FALSE)
  graphics::mtext(xlabel, side = 1, line = 2.45, cex = 1, font = 1, las = 0)
  graphics::mtext(expression(Delta[KL]/(m+n)), side = 2, line = 3.35,
                  cex = 1, font = 1, las = 0)
  ticks <- pretty(ylim, n = 4)
  ticks <- ticks[ticks >= ylim[1] & ticks <= ylim[2]]
  graphics::abline(h = ticks, col = '#E5E7EB', lwd = .65)
  graphics::abline(h = 0, col = '#606060', lty = 2, lwd = 1)
  graphics::axis(1, at = at, labels = labs, lwd = 1, lwd.ticks = 1)
  graphics::axis(2, at = ticks, labels = format(ticks, trim = TRUE, scientific = FALSE),
                 lwd = 1, lwd.ticks = 1)
  cols <- c('#0072B2', '#D55E00', '#009E73')
  cap <- .014 * diff(xl)
  for (i in 1:3) {
    a <- d[d$m == c(100L, 200L, 400L)[i], , drop = FALSE]
    a <- a[order(a[[xvar]]), , drop = FALSE]
    x <- a[[xvar]]
    graphics::segments(x, a$lower, x, a$upper, col = cols[i], lwd = 1)
    graphics::segments(x-cap, a$lower, x+cap, a$lower, col = cols[i], lwd = 1)
    graphics::segments(x-cap, a$upper, x+cap, a$upper, col = cols[i], lwd = 1)
    graphics::lines(x, a$mean, col = cols[i], lty = i, lwd = 1.7)
    graphics::points(x, a$mean, col = cols[i], pch = c(16, 17, 15)[i], cex = .95)
  }
  graphics::box(bty = 'o', col = '#555555', lwd = 1)
  graphics::legend(if (xvar == 'r') 'topright' else 'topleft',
    legend = c('100 x 100', '200 x 200', '400 x 400'), inset = .03,
    col = cols, lty = 1:3, pch = c(16, 17, 15), lwd = 1.7,
    cex = .90, text.font = 1, bty = 'o', bg = 'white',
    box.col = '#555555', box.lwd = .8, x.intersp = .9,
    y.intersp = 1.05, seg.len = 2.2, ncol = 1)
  if (nzchar(label)) graphics::mtext(label, side = 3, line = .1, adj = 0, cex = .9)
}
fp_draw <- function(d, one = NULL, pair_ylim = NULL) {
  yl <- fp_ylim(d) # Common scale across every main and individual panel of this experiment.
  if (!is.null(one)) {
    graphics::layout(matrix(1))
    a <- d[abs(d$p - one$p) < 1e-8, , drop = FALSE]
    yl <- if (abs(one$p - .6) < 1e-8 && !is.null(pair_ylim)) pair_ylim else fp_ylim(a)
    fp_large_panel(a, 'r', yl)
  } else {
    graphics::layout(matrix(1:2, nrow = 1))
    for (i in 1:2) {
      p <- c(.6, .85)[i]
      fp_large_panel(d[abs(d$p - p) < 1e-8, , drop = FALSE], 'r', yl,
                     sprintf('(%s) p = %.2g', letters[i], p))
    }
  }
  return(invisible(NULL))
}
fp_export <- function(stem, draw, width, height, opt) {
  for (fmt in opt$formats) {
    file <- paste0(stem, '.', fmt)
    tryCatch({
      if (fmt == 'pdf') grDevices::pdf(file, width = width, height = height,
          pointsize = 11, family = 'sans', useDingbats = FALSE, onefile = TRUE)
      else if (isTRUE(capabilities('cairo'))) grDevices::png(file, width = width, height = height,
          units = 'in', res = opt$dpi, pointsize = 11, type = 'cairo', bg = 'white')
      else grDevices::png(file, width = width, height = height, units = 'in', res = opt$dpi,
          pointsize = 11, bg = 'white')
    }, error = function(e) stop('Cannot open output: ', file, '\n', conditionMessage(e),
      '\nUse a shorter output_dir if the Windows path is too long.'))
    tryCatch(draw(), finally = grDevices::dev.off())
    if (!file.exists(file) || file.info(file)$size == 0) stop('Empty plot: ', file)
  }
}
fp_plot_options <- function(specific, overrides) {
  defaults <- c(list(input_dir = 'results_dw_large_fixed_kl', formats = c('pdf','png'),
                     dpi = 600L, expected_repetitions = 100L, allow_incomplete = FALSE), specific)
  if (!is.list(overrides) || (length(overrides) && (is.null(names(overrides)) ||
      any(!nzchar(names(overrides))) || anyDuplicated(names(overrides))))) stop('Overrides must be a named list.')
  unknown <- setdiff(names(overrides), names(defaults))
  if (length(unknown)) stop('Unknown plotting options: ', paste(unknown, collapse = ', '))
  opt <- utils::modifyList(defaults, overrides)
  for (v in c('input_dir', 'output_dir'))
    if (!is.character(opt[[v]]) || length(opt[[v]]) != 1L || is.na(opt[[v]]) || !nzchar(opt[[v]]))
      stop('Invalid ', v)
  if (!is.character(opt$formats) || !length(opt$formats) || any(!opt$formats %in% c('pdf','png')))
    stop('formats must contain pdf and/or png.')
  opt$formats <- unique(opt$formats)
  for (v in c('dpi', 'expected_repetitions'))
    if (!is.numeric(opt[[v]]) || length(opt[[v]]) != 1L || !is.finite(opt[[v]]) ||
        opt[[v]] < 2 || opt[[v]] != floor(opt[[v]])) stop('Invalid ', v)
  for (v in intersect(c('allow_incomplete','export_panels'), names(opt)))
    if (!is.logical(opt[[v]]) || length(opt[[v]]) != 1L || is.na(opt[[v]])) stop('Invalid ', v)
  opt
}
fp_run <- function(root, overrides = list()) {
  opt <- fp_plot_options(list(output_dir = 'figures_fixed_parameter/large',
                              input_files = NULL, export_panels = TRUE), overrides)
  paths <- fp_sources(root, opt)
  raw <- fp_read_sources(paths)
  audit <- fp_check_adjacent_records(paths)
  d <- fp_large_data(raw, opt)
  pair_ylim <- fp_large_pair_ylim(raw)
  out <- fp_path(root, opt$output_dir)
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop('Cannot create output_dir: ', out)
  utils::write.csv(d, file.path(out, 'plot_data.csv'), row.names = FALSE, na = '')
  utils::write.csv(data.frame(file = basename(paths), md5 = unname(tools::md5sum(paths))),
                   file.path(out, 'input_files.csv'), row.names = FALSE)
  fp_export(file.path(out, 'large_KL_difference_1x2'), function() fp_draw(d),
            width=7.8, height=3.5, opt=opt)
  if (opt$export_panels) for (p in c(.6, .85)) {
    nm <- sprintf('large_KL_p%03d', round(p * 100))
    size <- fp_large_size()
    fp_export(file.path(out, nm), function() fp_draw(d, list(p = p), pair_ylim),
              size['width'], size['height'], opt)
  }
  notes <- c('The p = 0.6 curve and r = 0.5 curve use a shared y-range.',
    'Intervals use the sample standard deviation and the number of independent data repetitions.',
    'The ordinate is the mean paired ELBO difference per latent label. Positive values favor structured inference.',
    'Lines only connect the three tested r values; no smoothing or interpolation-based fitting is used.',
    'S-from-MF diagnostic records are excluded.',
    paste('Data repetition counts:', paste(sort(unique(d$n_rep)), collapse = ', ')),
    paste('PNG resolution:', opt$dpi, 'dpi; PDF output is vector.'), audit)
  writeLines(notes, file.path(out, 'PLOT_NOTES.txt'), useBytes = TRUE)
  cat('Read-only plot export completed: ', basename(out), '\n', sep = '')
  invisible(list(data = d, input_files = paths, output_dir = out))
}


# Paired KL across persistence values

# Supplement to the existing base-R plotting module. Fixed r=0.5; no inference.
fpp_data <- function(raw, opt) {
  fp_required(raw, c('m', 'n', 'p', 'r', 'all_finite_delta_KL_mean',
                    'all_finite_delta_KL_SD', 'all_finite_delta_KL_n'), 'large paired summary')
  if (anyNA(raw[c('m', 'n', 'p', 'r')])) stop('Missing grid identifiers.')
  ps <- c(1/3, .6, .85)
  sel <- abs(raw$r - .5) < 1e-8 & raw$m %in% c(100L, 200L, 400L) & raw$n == raw$m
  d <- raw[sel, , drop = FALSE]
  idx <- vapply(d$p, function(x) {
    i <- which.min(abs(ps - x)); if (abs(ps[i] - x) < 1e-8) i else NA_integer_
  }, 0L)
  d <- d[!is.na(idx), , drop = FALSE]
  d$p <- ps[idx[!is.na(idx)]]
  d$r <- .5
  expected <- expand.grid(m = c(100L, 200L, 400L), p = ps)
  key <- function(x) paste(x$m, sprintf('%.10f', x$p), sep = '|')
  if (anyDuplicated(key(d))) stop('Duplicate settings; do not combine a combined table with its source size tables.')
  missing <- setdiff(key(expected), key(d))
  if (length(missing)) stop('Missing fixed-r settings: ', paste(missing, collapse = '; '))
  d <- d[match(key(expected), key(d)), , drop = FALSE]
  out <- fp_paired_intervals(d, opt)
  rownames(out) <- NULL
  out
}
fpp_draw <- function(d, ylim = fp_ylim(d)) {
  graphics::layout(matrix(1))
  fp_large_panel(d, 'p', ylim)
}
fpp_run <- function(root, overrides = list()) {
  opt <- fp_plot_options(list(output_dir = 'figures_fixed_parameter/large_by_p_r050',
                              input_files = NULL), overrides)
  paths <- fp_sources(root, opt)
  audit <- fp_check_adjacent_records(paths)
  raw <- fp_read_sources(paths)
  d <- fpp_data(raw, opt)
  pair_ylim <- fp_large_pair_ylim(raw)
  out <- fp_path(root, opt$output_dir)
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop('Cannot create output_dir: ',out)
  size <- fp_large_size()
  fp_export(file.path(out,'large_KL_by_p_r050'), function()fpp_draw(d, pair_ylim),
            size['width'], size['height'], opt)
  utils::write.csv(d, file.path(out,'plot_data.csv'), row.names = FALSE)
  utils::write.csv(data.frame(file=basename(paths),md5=unname(tools::md5sum(paths))),
                   file.path(out,'input_files.csv'), row.names = FALSE)
  writeLines(c('Fixed r=0.5; p=1/3,0.6,0.85; m=n=100,200,400.',
    'Mean paired Delta_KL/(m+n); Delta_KL=ELBO_S-ELBO_MF=KL_MF-KL_S.',
    'Error bars: pointwise paired-mean 95% t intervals across independent data repetitions.',
    'Positive values favor S. No absolute gap or relative gap is calculated.',
    'Small roundoff differences at p=1/3 and negative CI limits are retained.',
    'Lines only join observed p levels; they do not establish monotonicity between or beyond them.',
    '5.6 x 4.0 inches; same fonts, geometry and y-range as the p=0.6 r-curve.',
    'Four-sided frame; in-panel bordered legend; no title; no model fitting or inference.',audit),
    file.path(out,'PLOT_NOTES.txt'),useBytes=TRUE)
  cat('Fixed-r plot saved: ',basename(out),'\n',sep='')
  invisible(d)
}


# Marginal-mode CARI panels

# Fixed-parameter large-sample CARI plots. No fitting, decoding or RNG use.
# Both methods use existing nodewise marginal-argmax metrics, never joint MAP.
fpc_grid <- function() {
  a <- expand.grid(m = c(100L,200L,400L), p = .6, r = c(.2,.5,1))
  b <- expand.grid(m = c(100L,200L,400L), p = c(1/3,.6,.85), r = .5)
  d <- unique(rbind(a, b)); d$n <- d$m
  d[c('m','n','p','r')]
}
fpc_key <- function(d, with_method = FALSE) paste(d$m, d$n,
  sprintf('%.8f', d$p), sprintf('%.8f', d$r),
  if (with_method) d$method else '', sep = '|')
fpc_subset <- function(raw, methods = FALSE) {
  fp_required(raw, c('m','n','p','r', if (methods) 'method'), 'summary')
  expected <- fpc_grid()
  if (methods) expected <- do.call(rbind, lapply(c('DW-MF-VEM','DW-S-VEM'),
    function(met) transform(expected, method = met)))
  keys <- fpc_key(expected, methods)
  a <- raw[fpc_key(raw, methods) %in% keys, , drop = FALSE]
  ka <- fpc_key(a, methods)
  if (anyDuplicated(ka)) stop('Duplicate plotted settings; do not mix combined and size-specific summaries.')
  missing <- setdiff(keys, ka)
  if (length(missing)) stop('Missing large-sample plotted settings: ', paste(missing, collapse = '; '))
  a <- a[match(keys, ka), , drop = FALSE]
  a$p <- expected$p; a$r <- expected$r
  rownames(a) <- NULL
  a
}
fpc_data <- function(raw, paired, opt) {
  fp_required(raw, c('CARI_marginal_mean','CARI_marginal_SD','CARI_marginal_n'),
    'method summary: marginal-decoding fields are mandatory; no fallback to CARI_mean')
  d <- fpc_subset(raw, TRUE)
  ci <- fp_ci(d$CARI_marginal_mean, d$CARI_marginal_SD, d$CARI_marginal_n)
  fp_complete(d, ci$n_rep, opt, paired=FALSE)
  for (v in intersect(c('n_starts_requested','n_starts_success'), names(d))) {
    if (anyNA(d[[v]]) || any(d[[v]] != 3 * ci$n_rep))
      stop(v, ' must equal three starts per retained data repetition.')
  }
  if (any(ci$mean < -1-1e-8 | ci$mean > 1+1e-8)) stop('CARI mean outside [-1,1].')
  fp_required(paired, c('delta_CARI_marginal_S_minus_MF_mean',
    'delta_CARI_marginal_S_minus_MF_SD','delta_CARI_marginal_S_minus_MF_n'), 'paired summary')
  a <- fpc_subset(paired)
  dc <- fp_ci(a$delta_CARI_marginal_S_minus_MF_mean,
              a$delta_CARI_marginal_S_minus_MF_SD, a$delta_CARI_marginal_S_minus_MF_n)
  fp_complete(a, dc$n_rep, opt, paired=TRUE)
  mf <- d[d$method == 'DW-MF-VEM', , drop = FALSE]
  st <- d[d$method == 'DW-S-VEM', , drop = FALSE]
  mf <- mf[match(fpc_key(a), fpc_key(mf)), , drop = FALSE]
  st <- st[match(fpc_key(a), fpc_key(st)), , drop = FALSE]
  if (max(abs(st$CARI_marginal_mean - mf$CARI_marginal_mean - dc$mean)) > 1e-9)
    stop('Paired CARI differences disagree with the method means. Do not mix experiments/decoders.')
  if (any(mf$CARI_marginal_n != dc$n_rep | st$CARI_marginal_n != dc$n_rep))
    stop('Paired and method CARI counts differ.')
  if (all(c('elbo_mean') %in% names(d)) && 'all_finite_delta_KL_mean' %in% names(a)) {
    err <- st$elbo_mean-mf$elbo_mean-a$all_finite_delta_KL_mean
    if (any(!is.finite(err)) || max(abs(err)) > 1e-6)
      stop('Paired KL and method ELBO means disagree; check experimental provenance.')
  }
  dif <- cbind(a[c('m','n','p','r')], dc)
  names(dif)[names(dif)=='mean'] <- 'delta_CARI_S_minus_MF'
  dif$interval_relation_to_zero <- ifelse(dif$lower > 0, 'above_zero',
    ifelse(dif$upper < 0, 'below_zero', ifelse(dif$lower==0 & dif$upper==0,
      'identical_observed_pairs', 'includes_zero')))
  dif$MF_CARI_mean <- mf$CARI_marginal_mean
  dif$S_CARI_mean <- st$CARI_marginal_mean
  list(method = cbind(d[c('m','n','p','r','method')], ci), paired = dif)
}
fpc_draw <- function(d, xvar, ylim) {
  graphics::layout(matrix(1))
  graphics::par(mar=c(3.9,5.2,.8,.8), mgp=c(2.35,.65,0), family='sans',
    cex=1, cex.axis=.95, cex.lab=1, font=1, font.axis=1, font.lab=1,
    tcl=-.25, las=1, xaxs='i', yaxs='i', lwd=1,
    col='black', col.axis='black', col.lab='black')
  at <- if (xvar=='r') c(.2,.5,1) else c(1/3,.6,.85)
  labs <- if (xvar=='r') c('0.2','0.5','1') else c('1/3','0.6','0.85')
  xl <- range(at)+c(-.06,.06)*diff(range(at))
  xlab <- if(xvar=='r') expression('Signal strength ' * r) else expression('Dependence parameter ' * p)
  graphics::plot(NA, xlim=xl, ylim=ylim, xlab='', ylab='', axes=FALSE)
  graphics::mtext(xlab, side=1, line=2.45, cex=1, font=1, las=0)
  graphics::mtext('CARI', side=2, line=3.35, cex=1, font=1, las=0)
  ticks <- pretty(ylim, n=5); ticks <- ticks[ticks>=ylim[1] & ticks<=ylim[2]]
  graphics::abline(h=ticks, col='#E5E7EB', lwd=.65)
  graphics::axis(1, at=at, labels=labs, lwd=1, lwd.ticks=1)
  graphics::axis(2, at=ticks, labels=format(ticks, trim=TRUE, scientific=FALSE), lwd=1, lwd.ticks=1)
  cols <- c('#0072B2','#D55E00','#009E73'); cap <- .010*diff(xl)
  for (i in 1:3) for (method in c('DW-S-VEM','DW-MF-VEM')) {
    a <- d[d$m==c(100L,200L,400L)[i] & d$method==method, , drop=FALSE]
    a <- a[order(a[[xvar]]), , drop=FALSE]; x <- a[[xvar]]
    is_s <- method=='DW-S-VEM'
    pch <- if(is_s) c(16,17,15)[i] else c(1,2,0)[i]
    # No jitter: both methods are displayed at the actual same x coordinates.
    graphics::segments(x,a$lower,x,a$upper,col=cols[i],lwd=.8)
    graphics::segments(x-cap,a$lower,x+cap,a$lower,col=cols[i],lwd=.8)
    graphics::segments(x-cap,a$upper,x+cap,a$upper,col=cols[i],lwd=.8)
    graphics::lines(x,a$mean,col=cols[i],lty=if(is_s)1 else 2,lwd=1.7)
    graphics::points(x,a$mean,col=cols[i],pch=pch,cex=if(is_s).78 else 1.0)
  }
  graphics::box(bty='o',col='#555555',lwd=1)
  legend_labels <- c(paste0(c('100x100','200x200','400x400'),': MF'),
                     paste0(c('100x100','200x200','400x400'),': S'))
  graphics::legend('topleft', inset=c(.03,.015),
    legend=legend_labels,
    col=rep(cols,2),lty=c(rep(2,3),rep(1,3)),pch=c(1,2,0,16,17,15),lwd=1.7,
    cex=.83,text.font=1,bty='o',bg='white',box.col='#555555',box.lwd=.8,
    x.intersp=.8,y.intersp=1.05,seg.len=2.0,ncol=2,
    text.width=max(graphics::strwidth(legend_labels,cex=.83))*1.12)
}
fpc_run <- function(root, overrides=list()) {
  opt <- fp_plot_options(list(output_dir = 'figures_fixed_parameter/large_cari',
                              method_input_files = NULL, paired_input_files = NULL), overrides)
  files <- fp_sources(root,opt,'method_summary',opt$method_input_files,combined_first=TRUE)
  pairs <- fp_sources(root,opt,'paired_summary',opt$paired_input_files,combined_first=TRUE)
  audit <- fp_check_adjacent_records(pairs)
  ans <- fpc_data(fp_read_sources(files),fp_read_sources(pairs),opt)
  d <- ans$method
  out <- fp_path(root,opt$output_dir)
  if(!dir.exists(out)&&!dir.create(out,recursive=TRUE))stop('Cannot create output directory: ',out)
  ylim <- c(min(-.02,d$lower-.02),max(1.04,d$upper+.02))
  for(x in c('r','p')) {
    sub <- if(x=='r')d[abs(d$p-.6)<1e-8, ,drop=FALSE] else d[abs(d$r-.5)<1e-8, ,drop=FALSE]
    stem <- if(x=='r')'large_CARI_marginal_by_r_p060' else 'large_CARI_marginal_by_p_r050'
    fp_export(file.path(out,stem),function()fpc_draw(sub,x,ylim),5.6,4.0,opt)
  }
  utils::write.csv(d,file.path(out,'CARI_marginal_plot_data.csv'),row.names=FALSE)
  utils::write.csv(ans$paired,file.path(out,'CARI_marginal_paired_differences.csv'),row.names=FALSE)
  allfiles <- unique(c(files,pairs))
  utils::write.csv(data.frame(file=basename(allfiles),md5=unname(tools::md5sum(allfiles))),
    file.path(out,'input_files.csv'),row.names=FALSE)
  writeLines(c('Both methods use nodewise marginal-argmax decoding: CARI_marginal fields only.',
    'Do not substitute CARI_mean: the primary S metric uses joint MAP decoding.',
    '100 independent data repetitions; best ELBO of 3 starts per method and repetition.',
    'Curves and error bars: method means and pointwise 95% t intervals, not SD bars.',
    'Colours encode size; dashed/hollow=MF; solid/filled=S. No x jitter or smoothing.',
    'Pairwise differences use the saved SD of within-data-repetition differences.',
    'Overlap of individual-method error bars does not establish significance or equivalence.',
    'Paired intervals are pointwise and unadjusted for multiple comparisons.',
    'A narrow interval around a small nonzero effect differs from a substantial practical gain.',
    'No simulation, fitting, selection, parameter updates or decoding was performed.',audit),
    file.path(out,'PLOT_NOTES.txt'),useBytes=TRUE)
  cat('Marginal-CARI plots and paired diagnostics saved: ',basename(out),'\n',sep='')
  invisible(ans)
}
