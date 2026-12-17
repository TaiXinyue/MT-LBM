# Exactly one complete fit per task. Initializations are shared across families.
fit_candidate <- function(d,task,ini,cfg,seed) {
  method<-as.character(task$method);family<-as.character(task$family)
  if(method%in%c('LBM-MF','DW-MF-VEM','DW-S-VEM')) {
    if(!family%in%c('bernoulli','poisson'))stop('Unsupported VEM family.')
    ctl<-list(max_iter=cfg$max_iter,min_iter=cfg$min_iter,patience=cfg$patience,tol=cfg$tol,
      early_stop=TRUE,kappa_X=if(method=='LBM-MF')1 else task$kappa_X,
      kappa_Z=if(method=='LBM-MF')1 else task$kappa_Z)
    f<-dwLBM::fit_dw_lbm(d$Y,task$K,task$L,init=ini,method=method,
      row_tree=d$row_tree,col_tree=d$col_tree,family=family,control=ctl)
  } else if(method=='HLBM-VEM' && family=='bernoulli') {
    ctl<-list(max_iter=cfg$max_iter,min_iter=cfg$min_iter,patience=cfg$patience,tol=cfg$tol,
      damping_old=cfg$hlbm_damping_old)
    f<-hlbmBern::fit_hlbm_bernoulli(d$Y,task$K,task$L,init=ini,
      row_constraints=d$A,col_constraints=NULL,lambda_row=task$lambda_row,
      lambda_col=task$lambda_col,control=ctl)
  } else stop("Unsupported Cora method and family: ", method, ", ", family)
  if(is.null(f$row_labels))f$row_labels<-max.col(f$tau,ties.method='first')
  if(is.null(f$col_labels))f$col_labels<-max.col(f$eta,ties.method='first')
  if(length(f$selection_value)!=1L||!is.finite(f$selection_value))
    stop('Nonfinite final fitting objective.')
  if(length(f$row_labels)!=nrow(d$Y)||length(f$col_labels)!=ncol(d$Y))
    stop('Fitted label dimensions differ.')
  # Finite nonconverged fits and reduced hard occupancy are retained as observed.
  f$method<-method;f$family<-family;f$model_variant<-task$model_variant
  f
}

compact_fit <- function(f) {
  keep<-c('method','family','model_variant','row_labels','col_labels','tau','eta','theta',
    'selection_value','initial_objective','criterion_name','iterations','converged',
    'row_converged','col_converged','row_iterations','col_iterations','trace',
    'objective_decreases','control','kappa_X','kappa_Z','lambda_row','lambda_col')
  f[intersect(keep,names(f))]
}

evaluate_candidate <- function(f,d) {
  z<-f$row_labels;w<-f$col_labels
  c(external_metrics(z,d$rows$reference_label),used_K=length(unique(z)),used_L=length(unique(w)),
    row_tree_agreement=mean(z[d$row_edges$parent]==z[d$row_edges$child]),
    col_tree_agreement=mean(w[d$col_edges$parent]==w[d$col_edges$child]))
}
