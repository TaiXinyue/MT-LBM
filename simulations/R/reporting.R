# Main summary: arithmetic mean of per-replication metrics and its Monte Carlo SE.
# SE = sample SD / sqrt(number of finite, successful repetitions).
summarize_metrics <- function(raw) {
  if(is.null(raw) || !nrow(raw)) return(data.frame())
  raw <- raw[raw$method %in% method_registry()$method,,drop=FALSE]
  if(!nrow(raw)) return(data.frame())
  groups<-split(seq_len(nrow(raw)),interaction(raw$experiment,raw$scenario,raw$method,drop=TRUE,lex.order=TRUE))
  out<-list();i<-0L
  for(indices in groups) {
    d<-raw[indices,,drop=FALSE]
    for(metric in metric_names()) {
      x<-d[[metric]];valid<-is.finite(x) & !is.na(d$status) & d$status=='ok';x<-x[valid];k<-length(x)
      i<-i+1L;out[[i]]<-data.frame(experiment=d$experiment[1],scenario=d$scenario[1],
        dgp=d$dgp[1],family=d$family[1],m=d$m[1],n=d$n[1],method=d$method[1],metric=metric,
        attempted=nrow(d),successful=sum(d$status=='ok',na.rm=TRUE),n_metric=k,n_unavailable=nrow(d)-k,
        mean=if(k)mean(x) else NA_real_,sd=if(k>1)stats::sd(x) else NA_real_,
        se=if(k>1)stats::sd(x)/sqrt(k) else NA_real_,
        MC_RMSE=if(startsWith(metric,'RMSE_') && k)sqrt(mean(x^2)) else NA_real_,stringsAsFactors=FALSE)
    }
  }
  do.call(rbind,out)
}
format_mean_se <- function(mu,se,digits=6L) {
  fmt<-function(x) ifelse(is.finite(x),formatC(x,format='f',digits=digits),'NA')
  paste0(fmt(mu),' (',fmt(se),')')
}
mean_se_table <- function(summary,digits=6L) {
  if(!nrow(summary))return(summary)
  out<-summary[,c('experiment','scenario','dgp','family','m','n','method','metric',
                  'attempted','successful','n_metric','n_unavailable','mean','se'),drop=FALSE]
  out$mean_se<-format_mean_se(out$mean,out$se,digits)
  out
}
mean_se_wide <- function(tab) {
  if(!nrow(tab))return(tab)
  id<-c('experiment','scenario','dgp','family','m','n','metric')
  out<-reshape(tab[,c(id,'method','mean_se'),drop=FALSE],idvar=id,timevar='method',direction='wide')
  names(out)<-sub('^mean_se\\.','',names(out));rownames(out)<-NULL;out
}
print_mean_se <- function(tab) {
  if(!nrow(tab))return(invisible(tab))
  old_width<-getOption('width');on.exit(options(width=old_width),add=TRUE);options(width=max(old_width,180L))
  groups<-split(seq_len(nrow(tab)),interaction(tab$experiment,tab$scenario,drop=TRUE,lex.order=TRUE))
  for(indices in groups) {
    d<-tab[indices,,drop=FALSE];methods<-unique(d$method)
    cat('\n[Mean (SE)] ',d$experiment[1],' / ',d$scenario[1],'\n',sep='')
    cat('SE is across repetitions. Valid counts are reported in summary_mean_se.csv; NA means unavailable.\n')
    for(first in seq.int(1,length(methods),by=3L)) {
      block<-methods[first:min(length(methods),first+2L)]
      out<-data.frame(metric=metric_names(),check.names=FALSE)
      for(method in block) {
        selected<-d[d$method==method,,drop=FALSE]
        out[[method]]<-selected$mean_se[match(out$metric,selected$metric)]
      }
      print(out,row.names=FALSE,right=TRUE,max=100000L)
    }
  }
  invisible(tab)
}
write_summary_outputs <- function(raw,output,digits=6L,finish=FALSE,print_summary=FALSE,scenario=NULL) {
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  summary<-summarize_metrics(raw);tab<-mean_se_table(summary,digits)
  utils::write.csv(summary,file.path(output,'summary_long.csv'),row.names=FALSE,na='NA',fileEncoding='UTF-8')
  utils::write.csv(tab,file.path(output,'summary_mean_se.csv'),row.names=FALSE,na='NA',fileEncoding='UTF-8')
  if(finish) {
    utils::write.csv(mean_se_wide(tab),file.path(output,'summary_mean_se_wide.csv'),
                     row.names=FALSE,na='NA',fileEncoding='UTF-8')
    writeLines(capture.output(print_mean_se(tab)),file.path(output,'summary_mean_se.txt'),useBytes=TRUE)
  }
  if(print_summary) print_mean_se(if(is.null(scenario))tab else tab[tab$scenario%in%scenario,,drop=FALSE])
  invisible(list(summary=summary,mean_se=tab))
}
# Re-export existing simulation results without refitting or touching cached fit files.
refresh_summary_outputs <- function(result_dir,recursive=FALSE,digits=6L,print_summary=TRUE) {
  direct<-file.path(result_dir,'all_metrics.csv')
  files<-if(file.exists(direct))direct else if(recursive)
    list.files(result_dir,pattern='^all_metrics\\.csv$',recursive=TRUE,full.names=TRUE) else character()
  # Only experiment-level CSV files, never one-replication copies.
  files<-files[!grepl('(^|[/\\\\])rep_[0-9]+[/\\\\]',files)]
  if(!length(files))stop('No experiment-level all_metrics.csv found in: ',result_dir)
  result<-list()
  for(file in files) {
    raw<-utils::read.csv(file,stringsAsFactors=FALSE,check.names=FALSE)
    required<-c('experiment','scenario','replication','method','status','dgp','family','m','n',metric_names())
    missing<-setdiff(required,names(raw));if(length(missing))stop('Missing columns: ',paste(missing,collapse=', '))
    raw <- raw[raw$method %in% method_registry()$method,,drop=FALSE]
    if(!nrow(raw)) stop('No variational method records in: ', file)
    if(anyDuplicated(raw[,c('experiment','scenario','replication','method')]))stop('Duplicate repetition/method records in: ',file)
    result[[dirname(file)]]<-write_summary_outputs(raw,dirname(file),digits,finish=TRUE,print_summary=print_summary)
    cat('Saved mean (SE) summaries: ',basename(dirname(file)),'\n',sep='')
  }
  invisible(result)
}
make_experiment_plots <- function(raw,output,summary=summarize_metrics(raw)) {
  if(is.null(raw) || !nrow(raw)) return(invisible(NULL))
  raw <- raw[raw$method %in% method_registry()$method,,drop=FALSE]
  if(!nrow(raw)) return(invisible(NULL))
  methods<-unique(raw$method);colors<-grDevices::hcl.colors(length(methods),'Dark 3')
  keys<-c('CARI','ARI_row','ARI_col','RMSE_F','RMSE_mu','RMSE_A','RMSE_C',
          'spatial_F1','temporal_F1','elapsed_algorithm','RMSE_Y_heldout','heldout_logscore')
  grDevices::pdf(file.path(output,'comparison_plots.pdf'),width=13,height=8,onefile=TRUE)
  on.exit(grDevices::dev.off(),add=TRUE)
  for(dgp in unique(raw$dgp)) for(family in unique(raw$family[raw$dgp==dgp])) for(metric in keys) {
    tab<-summary[summary$dgp==dgp & summary$family==family & summary$metric==metric & summary$method %in% methods,,drop=FALSE]
    scenarios<-unique(raw$scenario[raw$dgp==dgp & raw$family==family]);mat<-matrix(NA_real_,length(scenarios),length(methods));semat<-mat
    for(i in seq_len(nrow(tab))) {
      a<-match(tab$scenario[i],scenarios);b<-match(tab$method[i],methods)
      mat[a,b]<-tab$mean[i];semat[a,b]<-tab$se[i]
    }
    if(!any(is.finite(mat)))next
    par(mar=c(6,4,4,1),xpd=FALSE)
    ylim<-range(c(mat,mat-semat,mat+semat),finite=TRUE)
    if(diff(ylim)==0)ylim<-ylim+c(-1,1)*max(.01,abs(ylim[1])*.05)
    plot(seq_along(scenarios),rep(NA_real_,length(scenarios)),ylim=ylim,xaxt='n',
         xlab='Scenario index (see scenarios.csv); error bars = +/- 1 SE',ylab=metric,
         main=paste(dgp,family,metric),type='n')
    axis(1,seq_along(scenarios),seq_along(scenarios));grid()
    for(j in seq_along(methods)) {
      lines(seq_along(scenarios),mat[,j],type='b',col=colors[j],pch=(j-1)%%6+1,lty=(j-1)%/%6+1)
      ok<-is.finite(mat[,j]) & is.finite(semat[,j]) & semat[,j]>0
      if(any(ok)) {
        x<-which(ok);lo<-mat[ok,j]-semat[ok,j];hi<-mat[ok,j]+semat[ok,j]
        segments(x,lo,x,hi,col=colors[j])
        segments(x-.035,lo,x+.035,lo,col=colors[j])
        segments(x-.035,hi,x+.035,hi,col=colors[j])
      }
    }
    legend('topright',legend=methods,col=colors,pch=(seq_along(methods)-1)%%6+1,
           lty=(seq_along(methods)-1)%/%6+1,cex=.65,bg='white',ncol=2)
  }
  invisible(summary)
}
