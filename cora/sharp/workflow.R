sh_kernel <- function(root) file.path(dirname(root), "shared", "masked_engine.cpp")

# Publication workflow: fixed-tree entry-perturbation SHARP calibration.
# All configuration scores are retained; hard-class occupancy is diagnostic only.
# Numerical fitting lives in fitting.R / masked_engine.cpp and the dwLBM package.

sh_load_support <- function(root) {
  shared <- file.path(dirname(root), "shared", "masked_engine.R")
  paths <- c(file.path(root, "R", c("utils.R", "data.R", "initializations.R")),
             shared, file.path(root, "sharp", c("perturbations.R", "scoring.R", "fitting.R")))
  for (file in paths) sys.source(file, envir = environment(sh_main))
  masked_require()
  c(paths, file.path(root, "sharp", "workflow.R"), sh_kernel(root))
}

sh_defaults <- function() list(
  methods=c("DW-MF-VEM","DW-S-VEM"), data_dir="prepared", output_dir="results_Cora_SHARP_public", mode="run",
  kappa_X_values=c(1,3,5,7,9), kappa_Z_values=c(1,3,5,7,9),
  n_resamples=30L, missing_fraction=.2, n_starts=5L,
  seed=20261110L,
  init_nstart=1L, init_softness=.05, skm_max_iter=200L, skm_tol=1e-6,
  max_iter=1000L, min_iter=10L, patience=5L, tol=1e-8,
  require_all_starts=TRUE, require_selected_converged=TRUE,
  consensus_linkage="average", resume=TRUE, retry_failed=FALSE
)

sh_config <- function(overrides=list()) {
  cfg <- sh_defaults()
  if(!is.list(overrides) || (length(overrides) &&
      (is.null(names(overrides)) || anyDuplicated(names(overrides)))))
    stop("CORA_SHARP_GRID_OVERRIDES must be a named list.")
  bad <- setdiff(names(overrides),names(cfg))
  if(length(bad)) stop("Unknown CORA_SHARP_GRID_OVERRIDES field: ",paste(bad,collapse=", "))
  cfg <- utils::modifyList(cfg,overrides)
  for(n in c("n_resamples","n_starts","seed",
             "init_nstart","skm_max_iter","max_iter","min_iter","patience")) {
    x <- cfg[[n]]
    if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x<1||x!=floor(x)||x>.Machine$integer.max)
      stop("Invalid ",n)
    cfg[[n]] <- as.integer(x)
  }
  if(cfg$n_resamples<2L || cfg$init_nstart!=1L) stop("Require n_resamples>=2 and init_nstart=1.")
  if(cfg$min_iter<2L||cfg$min_iter>cfg$max_iter) stop("Require 2 <= min_iter <= max_iter.")
  for(n in c("tol","skm_tol","init_softness","missing_fraction"))
    if(!is.numeric(cfg[[n]])||length(cfg[[n]])!=1L||!is.finite(cfg[[n]])||cfg[[n]]<=0) stop("Invalid ",n)
  if(cfg$init_softness>=1||cfg$missing_fraction>=1) stop("Softness and missing_fraction must be below one.")
  for(n in c("kappa_X_values","kappa_Z_values")) {
    x <- cfg[[n]]
    if(!is.numeric(x)||!length(x)||any(!is.finite(x)|x<=0)||anyDuplicated(x)) stop("Invalid ",n)
    cfg[[n]] <- sort(x)
  }
  for(n in c("require_all_starts","require_selected_converged","resume","retry_failed"))
    if(!is.logical(cfg[[n]])||length(cfg[[n]])!=1L||is.na(cfg[[n]])) stop("Invalid ",n)
  if(!cfg$require_all_starts||!cfg$require_selected_converged)
    stop("This protocol requires all starts successful and all retained fits converged.")
  if(!identical(cfg$consensus_linkage,"average")) stop("The prespecified consensus linkage is average.")
  if(!cfg$mode %in% c("run","plan","collect")) stop("mode must be run, plan or collect.")
  if(!is.character(cfg$data_dir)||length(cfg$data_dir)!=1L||!nzchar(cfg$data_dir)||
     !is.character(cfg$output_dir)||length(cfg$output_dir)!=1L||!nzchar(cfg$output_dir)) stop("Invalid directory.")
  if(!is.character(cfg$methods)||!length(cfg$methods)||anyNA(cfg$methods)||
     anyDuplicated(cfg$methods)||any(!cfg$methods%in%c("DW-MF-VEM","DW-S-VEM")))
    stop("methods must contain DW-MF-VEM and/or DW-S-VEM.")
  cfg
}


sh_method_code <- function(method) switch(method,"DW-MF-VEM"="MF","DW-S-VEM"="S",
                                         stop("Unknown method."))
sh_grid <- function(cfg) {
  g<-expand.grid(kx=cfg$kappa_X_values,kz=cfg$kappa_Z_values)
  g<-g[order(g$kx,g$kz),,drop=FALSE];rownames(g)<-NULL;g
}
sh_plan <- function(family,cfg,d) {
  data.frame(dataset="Cora",family=family,method=cfg$methods,init_group="Graph-SKM-SKM",
    K=7L,L=6L,n_rows=nrow(d$Y),n_columns=ncol(d$Y),
    kappa_pairs=nrow(sh_grid(cfg)),perturbations=cfg$n_resamples,
    missing_fraction=cfg$missing_fraction,complete_starts=cfg$n_starts,max_iter=cfg$max_iter,
    perturbation_complete_fits=nrow(sh_grid(cfg))*cfg$n_resamples*cfg$n_starts)
}

sh_write_records <- function(records,out) {
  if(!length(records))return(invisible(NULL))
  write_csv(bind_rows(lapply(records,`[[`,"row")),file.path(out,"perturbation_results.csv"))
  write_csv(bind_rows(lapply(records,`[[`,"starts")),file.path(out,"perturbation_all_starts.csv"))
}

sh_main <- function(family,project_dir,overrides=list()) {
  if(!family%in%c("bernoulli","poisson"))stop("Unsupported family.")
  root<-normalizePath(project_dir,winslash="/",mustWork=TRUE)
  old_kind<-RNGkind();had_seed<-exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if(had_seed)old_seed<-get(".Random.seed",.GlobalEnv)
  on.exit({do.call(RNGkind,as.list(old_kind));if(had_seed)assign(".Random.seed",old_seed,.GlobalEnv)
    else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  cfg<-sh_config(overrides);src<-sh_load_support(root)
  cfg$family<-family
  d<-sh_load_data(root,cfg);grid<-sh_grid(cfg)
  plan<-sh_plan(family,cfg,d);print(plan,row.names=FALSE)
  if(cfg$mode=="plan")return(invisible(plan))
  base<-resolve_path(cfg$output_dir,root);out<-file.path(base,family)
  if(cfg$mode=="collect"&&!dir.exists(out))stop("No saved new-method outputs in ",out)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  lock<-file.path(out,"RUNNING_LOCK")
  if(!dir.create(lock,showWarnings=FALSE))stop("Output locked: ",out,". Remove RUNNING_LOCK only after its R session has stopped.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  writeLines(paste("PID",Sys.getpid()),file.path(lock,"owner.txt"))
  masks<-sh_get_masks(d,cfg,out)
  kept<-cfg
  kept[c("data_dir","output_dir","mode","resume","retry_failed",
         "methods","family")]<-NULL
  common<-list(schema="cora-fixed-tree-SHARP-public-v1",family=family,data=d$signature,
    config=kept,rng_kind=RNGkind(),mask=masks$id,
    source_md5=setNames(unname(tools::md5sum(src)),basename(src)),
    packages=vapply(c("Matrix","dwLBM","Rcpp","RcppArmadillo"),function(p)as.character(utils::packageVersion(p)),""))
  shared_id<-object_id(common)
  mp<-file.path(out,"experiment_manifest.rds");old<-read_checkpoint(mp)
  if(!is.null(old)&&!identical(old$spec,common))stop("New results have different data/code/settings; choose another output_dir.")
  if(cfg$mode=="collect"&&is.null(old))stop("No saved experiment manifest.")
  atomic_rds(list(id=shared_id,spec=common),mp);atomic_rds(cfg,file.path(out,"config.rds"))
  if(!file.exists(file.path(out,"masks.rds")))atomic_rds(masks,file.path(out,"masks.rds"))
  write_csv(plan,file.path(out,"plan.csv"));write_csv(masks$diagnostics,file.path(out,"mask_diagnostics.csv"))
  write_csv(d$checks,file.path(out,"input_checksums.csv"))
  writeLines(c(R.version.string, paste(names(common$packages), common$packages)), file.path(out,"sessionInfo.txt"))
  writeLines(c("SHARP stability selection separately for DW-MF-VEM and DW-S-VEM; not prediction CV.",
    "K=7, L=6, min_df=1; original fixed full-data trees, roots and orientations.",
    "G-SKM--SKM; identical mask/initialization seeds across weights, methods and families.",
    "Five complete starts per mask/pair; largest training objective retained BEFORE eligibility checks.",
    "All valid complete sets of retained partitions are scored, including excluded candidates.",
    "Eligibility: all requested perturbations present; all starts succeed; retained fits converge; both scores finite.",
    "Occupied hard group counts are diagnostics only; exact used_K=7 and used_L=6 are NOT required.",
    "Select the maximum eligible sum of row and column scores; ties use smaller kappa_X, then kappa_Z.",
    "No emission rescaling. Fixed full-data trees mean stability is conditional on those trees.",
    paste("max_iter=",cfg$max_iter,"; min_iter=",cfg$min_iter,"; patience=",cfg$patience,"; tol=",cfg$tol,sep=""),
    paste("Mask fingerprint:",masks$id),paste("Shared manifest:",shared_id)),file.path(out,"PROTOCOL.txt"))
  contexts<-setNames(vector("list",length(cfg$methods)),cfg$methods)
  records<-setNames(vector("list",length(cfg$methods)),cfg$methods)
  for(method in cfg$methods) {
    p<-file.path(out,sh_method_code(method));dir.create(p,recursive=TRUE,showWarnings=FALSE)
    spec<-c(common,list(method=method));id<-object_id(spec)
    old<-read_checkpoint(file.path(p,"experiment_manifest.rds"))
    if(!is.null(old)&&!identical(old$spec,spec))stop("Method manifest mismatch: ",p)
    atomic_rds(list(id=id,spec=spec),file.path(p,"experiment_manifest.rds"))
    mc<-cfg;mc$method<-method;atomic_rds(mc,file.path(p,"config.rds"))
    contexts[[method]]<-list(out=p,id=id,cfg=mc)
    records[[method]]<-list()
  }
  if(cfg$mode=="run")masked_compile(sh_kernel(root), file.path(tempdir(), "dwLBM-cora-rcpp"))
  for(b in seq_len(cfg$n_resamples)) {
    O<-sh_unpack_mask(masks,b);idx<-which(!O,arr.ind=TRUE);storage.mode(idx)<-"integer"
    ini<-NULL
    for(method in cfg$methods) {
      ctx<-contexts[[method]]
      for(g in seq_len(nrow(grid))) {
        task<-list(phase="perturbation",index=b,kx=grid$kx[g],kz=grid$kz[g],family=family,
                   method=method,id=sprintf("b%02dg%02d",b,g))
        rp<-file.path(ctx$out,"perturbation_fits",task$id,"stability.rds")
        a<-if(cfg$resume||cfg$mode=="collect")read_checkpoint(rp)else NULL
        if(!is.null(a)&&!identical(a$manifest_id,ctx$id))stop("Saved stability record manifest mismatch: ",rp)
        if(cfg$mode=="collect"&&is.null(a))next
        if(cfg$mode=="run") {
          if(!is.null(a)&&cfg$retry_failed&&!isTRUE(a$row$all_starts_complete))a<-NULL
          if(is.null(a)) {
            if(is.null(ini))ini<-sh_get_initials(d,O,b,"perturbation",cfg,out,shared_id)
            fitted<-sh_fit_starts(d,idx,ini,task,ctx$cfg,ctx$out,ctx$id)
            a<-sh_task_result(fitted);a$manifest_id<-ctx$id
            a$row$result_source<-"new_fit";rm(fitted)
          }
          atomic_rds(a,rp)
        }
        records[[method]][[length(records[[method]])+1L]]<-a
      }
      sh_write_records(records[[method]],ctx$out)
      progress<-sh_grid_summary(records[[method]],grid,ctx$cfg,ctx$out,ctx$id,calculate=FALSE)
      write_csv(progress,file.path(ctx$out,"progress.csv"))
    }
    message("Completed perturbation ",b,"/",cfg$n_resamples," for ",paste(cfg$methods,collapse=", "))
    rm(O,idx,ini);gc(FALSE)
  }
  results<-list()
  for(method in cfg$methods) {
    ctx<-contexts[[method]]
    summary<-sh_grid_summary(records[[method]],grid,ctx$cfg,ctx$out,ctx$id,calculate=TRUE)
    write_csv(summary, file.path(ctx$out, "sharp_grid_summary.csv"))
    results[[method]] <- summary
  }
  message("Saved ", family, " SHARP grid in ", basename(out))
  invisible(results)
}
