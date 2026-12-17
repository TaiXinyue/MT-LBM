# The Cora protocol uses Bernoulli or Poisson emissions with fixed scale.

fit_dw_lbm_masked <- function(Y, K, L, init,
    method = c("DW-MF-VEM", "DW-S-VEM", "LBM-MF"), row_tree = NULL, col_tree = NULL,
    family = c("bernoulli", "poisson"), holdout = NULL, control = list()) {
  method <- match.arg(method)
  family <- match.arg(family)
  ctl <- getFromNamespace(".control", "dwLBM")(control, K, L)
  if (ctl$sigma_mode != "fixed") stop("sigma_mode must be fixed for Bernoulli/Poisson.")
  model <- if (method == "LBM-MF") "LBM" else "TT"
  ans <- masked_fit(Y, K, L, init, method, row_tree, col_tree, family, ctl, model, holdout)
  ans$numerics_version <- "dwLBM-0.1.1-logdomain-observed-entry-extension-v1"
  ans
}

sh_control <- function(cfg,kx,kz) list(max_iter=cfg$max_iter,min_iter=cfg$min_iter,
  patience=cfg$patience,tol=cfg$tol,early_stop=TRUE,kappa_X=kx,kappa_Z=kz)

# Method-aware SHARP complete-start fitting for entry perturbations.
# Dependencies are loaded by sharp/workflow.R; no initialization is
# moved into dwLBM. These routines never use labels or SHARP to choose a start.
# Each fit is retained by the largest finite training objective, then tested
# against the success/convergence requirements; group occupancy is diagnostic.

sh_fit_starts <- function(d,holdout,initials,task,cfg,out,manifest_id) {
  method <- cfg$method
  if(length(method)!=1L || !method %in% c("DW-MF-VEM","DW-S-VEM"))
    stop("cfg$method must be DW-MF-VEM or DW-S-VEM.")
  if(!is.null(task$method) && !identical(task$method,method)) stop("Task/method mismatch.")
  task$method <- method
  folder <- file.path(out,"perturbation_fits",task$id)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  records <- list(); best <- NULL; best_s <- NA_integer_
  spec <- list(schema="cora-sharp-public-fit-v1",manifest=manifest_id,method=method,task=task)
  for(s in seq_along(initials)) {
    path <- file.path(folder,paste0("s",s,".rds"))
    old <- if(cfg$resume)read_checkpoint(path)else NULL
    if(!is.null(old) && !identical(old$spec,spec)) stop("Fit cache mismatch.")
    if(!is.null(old) && (!cfg$retry_failed || isTRUE(old$row$success))) result <- old else {
      message("Cora ",task$family," ",method," ",task$phase," ",task$index,
              " kappa_X=",task$kx," kappa_Z=",task$kz," start ",s,"/",length(initials))
      ini <- initials[[s]]$value
      cap <- capture_task({
        if(is.null(ini)) stop("Initialization failed: ",initials[[s]]$error)
        f <- fit_dw_lbm_masked(d$Y,7L,6L,init=ini,method=method,
          row_tree=d$row_tree,col_tree=d$col_tree,family=task$family,
          holdout=holdout,control=sh_control(cfg,task$kx,task$kz))
        if(length(f$selection_value)!=1L || !is.finite(f$selection_value) || any(!is.finite(c(f$tau,f$eta)))) stop("Nonfinite fitted result.")
        f
      })
      f <- cap$value
      row <- data.frame(family=task$family,method=method,phase=task$phase,index=task$index,
        kappa_X=task$kx,kappa_Z=task$kz,start=s,success=!is.null(f),
        converged=if(is.null(f))NA else isTRUE(f$converged),
        iterations=if(is.null(f))NA_integer_ else f$iterations,
        training_objective=if(is.null(f))NA_real_ else f$selection_value,
        initial_id=if(is.null(ini))NA_character_ else ini$id,
        row_seed=if(is.null(ini))NA_integer_ else ini$row_seed,
        col_seed=if(is.null(ini))NA_integer_ else ini$col_seed,
        initialization_sec=if(is.null(ini))initials[[s]]$seconds else ini$initialization_sec,
        fit_sec=cap$seconds,error=cap$error,
        warnings=paste(Filter(nzchar,c(cap$warnings,ini$warnings)),collapse=" | "),stringsAsFactors=FALSE)
      result <- list(spec=spec,row=row,fit=f)
      atomic_rds(result,path)
    }
    records[[s]] <- result$row
    if(isTRUE(result$row$success) && (is.null(best) || result$fit$selection_value>best$selection_value)) {
      best <- result$fit; best_s <- s
    }
  }
  starts <- bind_rows(records); starts$selected <- starts$start==best_s
  write_csv(starts,file.path(folder,"starts.csv"))
  row <- data.frame(dataset="Cora",family=task$family,method=method,init_group="Graph-SKM-SKM",
    K=7L,L=6L,min_df=1L,phase=task$phase,index=task$index,kappa_X=task$kx,kappa_Z=task$kz,
    selected_start=best_s,n_starts_requested=length(initials),n_starts_success=sum(starts$success),
    all_starts_complete=all(starts$success),n_starts_converged=sum(starts$converged %in% TRUE),
    selected_converged=if(is.null(best))FALSE else isTRUE(best$converged),
    iterations=if(is.null(best))NA_integer_ else best$iterations,
    training_objective=if(is.null(best))NA_real_ else best$selection_value,
    initialization_sec=sum(starts$initialization_sec),fit_all_starts_sec=sum(starts$fit_sec),
    fit_path=file.path("perturbation_fits",task$id,"selected.rds"))
  row$feature_preparation_sec <- max(c(0,vapply(initials,function(x)
    if(is.null(x$value$preparation_sec))0 else x$value$preparation_sec,0.)))
  row$total_sec <- row$feature_preparation_sec+row$initialization_sec+row$fit_all_starts_sec
  row$timing_note <- "shared_feature_and_initialization_cost_attributed_once_per_candidate_not_actual_walltime"
  row$eligible <- !is.null(best) && (!cfg$require_all_starts || row$all_starts_complete) &&
    (!cfg$require_selected_converged || row$selected_converged)
  atomic_rds(list(spec=spec,summary=row,fit=best),file.path(folder,"selected.rds"))
  list(row=row,starts=starts,fit=best)
}
