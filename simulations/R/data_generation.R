# Data generation is independent of fitting. mu = r*B for all three families.
family_parameters <- function(family='gaussian') switch(family,
  gaussian=list(family=family,M=3L,N=3L,B=matrix(c(.80,.30,.15,.45,.75,.35,.20,.50,.70),3,byrow=TRUE)),
  bernoulli=list(family=family,M=2L,N=3L,B=matrix(c(.15,.05,.08,.03,.10,.075),2,byrow=TRUE)),
  poisson=list(family=family,M=3L,N=4L,B=matrix(c(.15,.10,.05,.08,.06,.16,.03,.10,.04,.08,.20,.13),3,byrow=TRUE)),
  stop('Unknown family.'))
normalize_scenario <- function(s) {
  family<-s$family %||% 'gaussian'
  s<-modifyList(modifyList(list(dgp='TT',m=400L,n=400L,r=.5,pS=.8,pT=.8,
    row_topology='balanced',col_topology='balanced',missing=0,
    delta_row=0,delta_col=0,sigma=1),family_parameters(family)),s)
  if(!s$dgp%in%c('LBM','TT','CC','TC'))stop('DGP must be LBM, TT, CC or TC.')
  # CC and TC are named topology special cases of the same Markov-tree DGP.
  # Preserve the selected DGP name in cache keys, outputs and summaries.
  if(s$dgp=='CC')s$row_topology<-'path'
  if(s$dgp%in%c('CC','TC'))s$col_topology<-'path'
  # Explicit supplied trees must agree with a mode's chain axes.
  if(s$dgp=='CC' && !is.null(s$row_tree) && !same_tree(s$row_tree,path_tree(s$m)))
    stop('CC requires the row chain 1 -> 2 -> ... -> m; use TT for arbitrary custom trees.')
  if(s$dgp%in%c('CC','TC') && !is.null(s$col_tree) && !same_tree(s$col_tree,path_tree(s$n)))
    stop('CC/TC requires the column chain 1 -> 2 -> ... -> n; use TT for arbitrary custom trees.')
  validate_dimensions(s$m,s$n,s$M,s$N)
  if(!identical(dim(s$B),as.integer(c(s$M,s$N)))||any(!is.finite(s$B)))stop('B must be M by N and finite.')
  if(length(s$r)!=1||!is.finite(s$r)||s$r<0)stop('Invalid r.')
  s$mu<-s$r*s$B
  if(family=='bernoulli'&&any(s$mu<=0|s$mu>=1))stop('Bernoulli probabilities must be in (0,1).')
  if(family=='poisson'&&any(s$mu<=0))stop('Poisson rates must be positive.')
  if(s$sigma!=1)stop('This experiment fixes Gaussian standard deviation at 1.')
  if(s$missing<0||s$missing>=1||any(c(s$delta_row,s$delta_col)<0|c(s$delta_row,s$delta_col)>1))stop('Invalid missingness/tree error.')
  if(any(c(s$pS,s$pT)<0|c(s$pS,s$pT)>1))stop('pS/pT must be in [0,1].')
  s$A<-s$A %||% sticky_transition(s$M,s$pS)
  s$C<-s$C %||% sticky_transition(s$N,s$pT)
  # Current manuscript: fixed uniform roots; supplied pi/omega change only DGP truth.
  s$pi<-s$pi %||% rep(1/s$M,s$M);s$omega<-s$omega %||% rep(1/s$N,s$N)
  for(pair in list(list(s$A,s$M),list(s$C,s$N))) {
    P<-pair[[1]];K<-pair[[2]]
    if(!identical(dim(P),as.integer(c(K,K)))||any(!is.finite(P))||any(P<0)||max(abs(rowSums(P)-1))>1e-8)stop('Invalid true transition matrix.')
  }
  for(pair in list(list(s$pi,s$M),list(s$omega,s$N)))
    if(length(pair[[1]])!=pair[[2]]||any(!is.finite(pair[[1]]))||any(pair[[1]]<0)||abs(sum(pair[[1]])-1)>1e-8)stop('Invalid true mixing/root distribution.')
  s
}
data_spec <- function(s) {
  s<-normalize_scenario(s)
  keys<-c('dgp','family','m','n','M','N','mu','sigma','pi','omega',
          'row_topology','col_topology','row_tree','col_tree')
  if(s$dgp!='LBM')keys<-c(keys,'A','C')
  s[intersect(keys,names(s))] # Input-tree errors and missingness do not alter full data.
}
sample_tree_labels <- function(tree,P,pi,uniform_root_draw=FALSE) {
  z<-integer(tree$m)
  # The fixed-parameter posterior study used the unweighted sampling primitive.
  if(uniform_root_draw) {
    if(any(abs(pi-1/length(pi))>1e-12)) stop('The unweighted root draw requires a uniform root law.')
    z[tree$root]<-sample.int(length(pi),1L)
  } else z[tree$root]<-sample.int(length(pi),1,prob=pi)
  for(v in tree$order[-1L])z[v]<-sample.int(nrow(P),1,prob=P[z[tree$parent[v]],])
  z
}
generate_complete_data <- function(s,seed,uniform_root_draw=FALSE) with_seed(seed,{
  s<-normalize_scenario(s)
  rt<-s$row_tree %||% make_tree(s$m,s$row_topology)
  ct<-s$col_tree %||% make_tree(s$n,s$col_topology)
  if(rt$m!=s$m||ct$m!=s$n)stop('Supplied tree sizes do not match data.')
  if(s$dgp=='LBM') {
    z<-sample.int(s$M,s$m,replace=TRUE,prob=s$pi)
    w<-sample.int(s$N,s$n,replace=TRUE,prob=s$omega)
  } else {
    z<-sample_tree_labels(rt,s$A,s$pi,uniform_root_draw);w<-sample_tree_labels(ct,s$C,s$omega,uniform_root_draw)
  }
  F<-s$mu[z,w,drop=FALSE]
  Y<-switch(s$family,
    gaussian=matrix(rnorm(s$m*s$n,as.vector(F),1),s$m,s$n),
    bernoulli=matrix(rbinom(s$m*s$n,1,as.vector(F)),s$m,s$n),
    poisson=matrix(rpois(s$m*s$n,as.vector(F)),s$m,s$n))
  list(Y_complete=Y,F=F,z=z,w=w,true_tree=rt,true_col_tree=ct,truth=s,seed=seed,
       observed_row_states=sort(unique(z)),observed_col_states=sort(unique(w)))
})
prepare_dataset <- function(base,s,mask_seed,tree_seed) {
  s<-normalize_scenario(s);d<-base
  u<-with_seed(mask_seed,matrix(runif(s$m*s$n),s$m,s$n))
  d$observed<-u>=s$missing;d$Y<-base$Y_complete;d$Y[!d$observed]<-NA_real_
  row<-with_seed(seed_key(tree_seed,'row',s$delta_row),perturb_tree(base$true_tree,s$delta_row))
  col<-with_seed(seed_key(tree_seed,'col',s$delta_col),perturb_tree(base$true_col_tree,s$delta_col))
  d$fit_tree<-row$tree;d$fit_col_tree<-col$tree
  d$delta_actual<-row$delta_actual;d$delta_col_actual<-col$delta_actual
  d$scenario<-s;d$mask_seed<-mask_seed;d$tree_seed<-tree_seed;d
}
