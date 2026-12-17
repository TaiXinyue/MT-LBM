choose2 <- function(x) x*(x-1)/2
adjusted_rand <- function(a,b) {
  if(length(a)!=length(b)) stop('Partition lengths differ.')
  tab<-table(a,b); total<-choose2(length(a))
  if(total==0) return(1)
  joint<-sum(choose2(tab)); left<-sum(choose2(rowSums(tab))); right<-sum(choose2(colSums(tab)))
  expected<-left*right/total; den<-(left+right)/2-expected
  if(abs(den)<1e-12) return(if(joint==left && joint==right)1 else 0)
  (joint-expected)/den
}
coclustering_ari <- function(z,w,zhat,what) {
  R<-table(z,zhat); C<-table(w,what); cells<-as.double(sum(R))*sum(C)
  total<-choose2(cells); if(total==0) return(1)
  joint<-(sum(R^2)*sum(C^2)-cells)/2
  left<-(sum(rowSums(R)^2)*sum(rowSums(C)^2)-cells)/2
  right<-(sum(colSums(R)^2)*sum(colSums(C)^2)-cells)/2
  expected<-left*right/total; den<-(left+right)/2-expected
  if(abs(den)<1e-12) return(if(joint==left && joint==right)1 else 0)
  (joint-expected)/den
}
.permutation_cache <- new.env(parent=emptyenv())
all_permutations <- function(K) {
  key<-as.character(K)
  if(exists(key,.permutation_cache,inherits=FALSE)) return(get(key,.permutation_cache))
  rec<-function(v) {
    if(length(v)==1) return(matrix(v,1,1))
    do.call(rbind,lapply(seq_along(v),function(i)cbind(v[i],rec(v[-i]))))
  }
  ans<-rec(seq_len(K));assign(key,ans,.permutation_cache);ans
}
label_alignment <- function(truth,estimated,K) {
  counts<-table(factor(truth,levels=seq_len(K)),factor(estimated,levels=seq_len(K)))
  perms<-all_permutations(K)
  scores<-apply(perms,1,function(p)sum(counts[cbind(seq_len(K),p)]))
  as.integer(perms[which.max(scores),]) # truth state k -> fitted state p[k]
}
binary_boundary <- function(truth,prediction) {
  if(!length(truth)) return(c(precision=NA_real_,recall=NA_real_,F1=NA_real_,n_true=0,n_pred=0))
  tp<-sum(truth & prediction); nt<-sum(truth); np<-sum(prediction)
  precision<-if(np>0)tp/np else if(nt==0)1 else 0
  recall<-if(nt>0)tp/nt else if(np==0)1 else 0
  f1<-if(nt+np>0)2*tp/(nt+np) else 1
  c(precision=precision,recall=recall,F1=f1,n_true=nt,n_pred=np)
}
heldout_logscore <- function(Y,idx,tau,eta,mu,family,sigma,chunk_size=10000L) {
  if(!nrow(idx)) return(NA_real_)
  acc<-0
  for(start in seq.int(1,nrow(idx),by=chunk_size)) {
    ii<-start:min(nrow(idx),start+chunk_size-1L); rows<-idx[ii,1]; cols<-idx[ii,2]
    y<-Y[cbind(rows,cols)]; lp<-rep(-Inf,length(ii))
    for(k in seq_len(ncol(tau))) for(l in seq_len(ncol(eta))) {
      density<-switch(family,gaussian=dnorm(y,mu[k,l],sigma,log=TRUE),
                      bernoulli=dbinom(y,1,mu[k,l],log=TRUE),poisson=dpois(y,mu[k,l],log=TRUE))
      term<-log(tau[rows,k])+log(eta[cols,l])+density
      top<-pmax(lp,term); finite<-is.finite(top)
      lp[finite]<-top[finite]+log(exp(lp[finite]-top[finite])+exp(term[finite]-top[finite]))
    }
    acc<-acc+sum(lp)
  }
  acc/nrow(idx)
}
metric_names <- function() c('ARI_row','ARI_col','CARI','RMSE_pi','RMSE_omega','RMSE_A','RMSE_C','RMSE_mu',
 'RMSE_F','RMSE_Y_observed','RMSE_Y_heldout','RMSE_F_heldout','heldout_logscore',
 'spatial_precision','spatial_recall','spatial_F1','spatial_n_true','spatial_n_pred',
 'temporal_precision','temporal_recall','temporal_F1','temporal_n_true','temporal_n_pred',
 'elapsed_algorithm','elapsed_preprocessing','elapsed_initialization','elapsed_fit_all_starts','elapsed_total',
 'iterations','converged','final_elbo','elbo_per_observation','n_elbo_decreases','n_postprocess_decreases',
 'min_elbo_step','min_postprocess_delta','stationary_residual','best_start','n_starts','n_successful_starts',
 'n_row_states_true','n_col_states_true','n_row_states_fit','n_col_states_fit','observed_fraction',
 'A_target_comparable','C_target_comparable')
evaluate_fit <- function(fit,d) {
  v<-setNames(rep(NA_real_,length(metric_names())),metric_names()); reasons<-setNames(rep('',length(v)),names(v))
  unavailable<-function(keys,why) {reasons[keys]<<-why}
  s<-d$truth; M<-s$M;N<-s$N
  v['ARI_row']<-adjusted_rand(d$z,fit$z);v['ARI_col']<-adjusted_rand(d$w,fit$w)
  v['CARI']<-coclustering_ari(d$z,d$w,fit$z,fit$w)
  p<-label_alignment(d$z,fit$z,M); q<-label_alignment(d$w,fit$w,N)
  rmse<-function(a,b)sqrt(mean((a-b)^2))
  v['RMSE_mu']<-rmse(fit$theta$mu[p,q,drop=FALSE],s$mu)
  v['RMSE_pi']<-rmse(fit$theta$pi[p],s$pi)
  v['RMSE_omega']<-rmse(fit$theta$omega[q],s$omega)
  if(fit$model=='LBM' && s$dgp!='LBM') {
    if(max(abs(s$pi%*%s$A-s$pi))>1e-8) {
      v['RMSE_pi']<-NA_real_
      unavailable('RMSE_pi','Nonstationary Markov root law differs from the LBM population mixing estimand.')
    }
    if(max(abs(s$omega%*%s$C-s$omega))>1e-8) {
      v['RMSE_omega']<-NA_real_
      unavailable('RMSE_omega','Nonstationary initial time law differs from the LBM population mixing estimand.')
    }
  }
  Aok<-fit$model!='LBM' && s$dgp!='LBM' && s$m>1 && same_tree(fit$tree,d$true_tree)
  Cok<-fit$model!='LBM' && s$dgp!='LBM' && s$n>1 && same_tree(fit$col_tree,d$true_col_tree)
  v['A_target_comparable']<-as.numeric(Aok);v['C_target_comparable']<-as.numeric(Cok)
  if(Aok) v['RMSE_A']<-rmse(fit$theta$A[p,p,drop=FALSE],s$A)
  else unavailable('RMSE_A','No matching generating and fitted spatial transition parameter/edge set.')
  if(Cok) v['RMSE_C']<-rmse(fit$theta$C[q,q,drop=FALSE],s$C)
  else unavailable('RMSE_C','No matching generating and fitted column transition parameter/edge set.')
  v['final_elbo']<-fit$elbo;v['elbo_per_observation']<-fit$elbo/sum(d$observed)
  v['converged']<-as.numeric(fit$converged);v['stationary_residual']<-fit$stationary_residual
  tr<-fit$trace;step<-tr$elbo-tr$elbo_before;step<-step[is.finite(step)]
  v['n_elbo_decreases']<-sum((tr$elbo-tr$elbo_before)< -1e-10*(1+abs(tr$elbo_before)),na.rm=TRUE)
  v['min_elbo_step']<-if(length(step))min(step)else NA_real_
  unavailable(c('n_postprocess_decreases','min_postprocess_delta'),
    'Current algorithm has fixed uniform roots and no stationary postprocessing.')
  if(fit$model=='LBM') unavailable('stationary_residual','LBM has no transition matrix.')
  Fhat<-fit$tau%*%fit$theta$mu%*%t(fit$eta)
  v['RMSE_F']<-rmse(Fhat,d$F);v['RMSE_Y_observed']<-rmse(Fhat[d$observed],d$Y[d$observed])
  if(any(!d$observed)) {
    v['RMSE_Y_heldout']<-rmse(Fhat[!d$observed],d$Y_complete[!d$observed])
    v['RMSE_F_heldout']<-rmse(Fhat[!d$observed],d$F[!d$observed])
    v['heldout_logscore']<-heldout_logscore(d$Y_complete,which(!d$observed,arr.ind=TRUE),
                                         fit$tau,fit$eta,fit$theta$mu,s$family,s$sigma)
  } else unavailable(c('RMSE_Y_heldout','RMSE_F_heldout','heldout_logscore'),'No held-out entries in this scenario.')
  e<-d$true_tree$edges
  sb<-binary_boundary(d$z[e[,1]]!=d$z[e[,2]],fit$z[e[,1]]!=fit$z[e[,2]])
  ce<-d$true_col_tree$edges
  tb<-binary_boundary(d$w[ce[,1]]!=d$w[ce[,2]],fit$w[ce[,1]]!=fit$w[ce[,2]])
  v[paste0('spatial_',names(sb))]<-sb;v[paste0('temporal_',names(tb))]<-tb
  if(!nrow(e)) unavailable(c('spatial_precision','spatial_recall','spatial_F1'),'No spatial edges.')
  if(s$n<2) unavailable(c('temporal_precision','temporal_recall','temporal_F1'),'No temporal edges.')
  for(k in intersect(names(v),c('elapsed_algorithm','elapsed_preprocessing','elapsed_initialization',
    'elapsed_fit_all_starts','elapsed_total','iterations','best_start','n_starts','n_successful_starts')))
    if(!is.null(fit[[k]])) v[k]<-fit[[k]]
  v[c('n_row_states_true','n_col_states_true','n_row_states_fit','n_col_states_fit','observed_fraction')]<-
    c(length(unique(d$z)),length(unique(d$w)),length(unique(fit$z)),length(unique(fit$w)),mean(d$observed))
  reasons[is.na(v)&!nzchar(reasons)]<-'Not supplied by this method.'
  list(values=v,reasons=reasons,row_alignment=p,col_alignment=q)
}
