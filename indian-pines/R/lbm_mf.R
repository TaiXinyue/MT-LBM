# Independent LBM fits with the same full-data initializations used for DW-VEM.
ip_lbm_defaults <- function() list(
  sharp_dir="results_IndianPines_SHARP_L6", output_dir="results_IP_L6_LBM_MF",
  resume=TRUE,retry_failed=FALSE)

ip_lbm_options <- function(overrides=list()) {
  x<-ip_lbm_defaults()
  if(!is.list(overrides)||length(setdiff(names(overrides),names(x)))||
     (length(overrides)&&(is.null(names(overrides))||anyDuplicated(names(overrides)))))
    stop("Unknown or unnamed LBM option.")
  x<-utils::modifyList(x,overrides)
  for(n in c("sharp_dir","output_dir"))
    if(!is.character(x[[n]])||length(x[[n]])!=1L||is.na(x[[n]])||!nzchar(x[[n]]))stop("Invalid ",n)
  for(n in c("resume","retry_failed"))if(!is.logical(x[[n]])||length(x[[n]])!=1L||is.na(x[[n]]))stop("Invalid ",n)
  x
}

ip_lbm_context <- function(root,opt) {
  ip_require_packages(c("digest","dwLBM","Rcpp","RcppArmadillo","Matrix","clue"))
  engine_require()
  base<-ip_resolve(opt$sharp_dir,root)
  saved<-ip_read_checkpoint(file.path(base,"shared","manifest.rds"))
  # A standalone LBM fit uses the same default final-start bank as a DW fit.
  cfg <- ip_config(if (is.null(saved)) list() else saved$spec$settings)
  cfg$output_dir <- opt$sharp_dir
  if(cfg$final_repetitions!=5L||cfg$final_n_starts!=5L)
    stop("This comparison requires five repetitions of five starts.")
  d<-ip_read_prepared(root,cfg$data_dir)
  manifest<-ip_fit_manifest(root,cfg,d)
  if(!is.null(saved) && !identical(saved,manifest)) stop("SHARP configuration, sources or data differ from the saved fit.")
  out<-ip_resolve(opt$output_dir,root)
  norm<-function(x)gsub("\\\\","/",normalizePath(x,winslash="/",mustWork=FALSE))
  a<-norm(out);b<-norm(base)
  if(.Platform$OS.type=="windows"){a<-tolower(a);b<-tolower(b)}
  if(identical(a,b)||startsWith(a,paste0(b,"/"))||startsWith(b,paste0(a,"/")))
    stop("Use a disjoint baseline output_dir, outside the SHARP output and its parent directories.")
  list(root=root,opt=opt,cfg=cfg,d=d,base=base,out=out,sharp_manifest=manifest)
}

ip_lbm_configuration <- function() {
  data.frame(method="LBM-MF", init_group="GSC-GSC", code="LBM_GSC", stringsAsFactors=FALSE)
}

ip_lbm_plan <- function(cfg) {
  plan <- ip_lbm_configuration()
  plan$K <- cfg$K
  plan$L <- cfg$L
  plan$repetitions <- cfg$final_repetitions
  plan$starts_per_repetition <- cfg$final_n_starts
  plan$total_starts <- plan$repetitions * plan$starts_per_repetition
  plan
}

ip_lbm_manifest <- function(ctx) {
  root<-ctx$root
  files<-c("R/lbm_mf.R","R/reporting.R")
  hashes<-vapply(file.path(root,files),function(f)digest::digest(file=f,algo="sha256"),"");names(hashes)<-files
  packages<-c("dwLBM","clue","digest")
  versions<-vapply(packages,function(p)if(requireNamespace(p,quietly=TRUE))as.character(utils::packageVersion(p))else NA_character_,"")
  spec<-list(schema="IndianPines-L6-LBM-MF-1",sharp_manifest=ctx$sharp_manifest$id,
    source_hashes=hashes,versions=versions,
    note="Five by five full-data fits using the shared GSC-GSC starts.")
  list(id=ip_hash(spec),spec=spec)
}

ip_lbm_initials <- function(ctx,group,rep) {
  # The original cache API checks the spec and locks each shared initialization folder.
  # Existing final initializations are reused, never overwritten or retried here.
  ip_get_initials(ctx$d,matrix(TRUE,nrow(ctx$d$Y),ncol(ctx$d$Y)),"final",rep,group,
    ctx$cfg,ctx$base,ctx$sharp_manifest)
}

ip_lbm_fit_one <- function(ctx,group,initial) {
  cfg<-ctx$cfg;d<-ctx$d
  if(!isTRUE(initial$success))stop("Shared initialization failed: ",initial$error)
  v<-initial$value
  init<-list(tau=ip_initial_memberships(v$row_labels,cfg$K,cfg$init_softness),
    eta=ip_initial_memberships(v$col_labels,cfg$L,cfg$init_softness))
  ctl<-.engine_control(ip_control(cfg),cfg$K,cfg$L,1,1)
  # LBM-MF ignores trees by model definition; it uses independent class proportions.
  fit<-dwLBM::fit_dw_lbm(d$Y,cfg$K,cfg$L,init=init,method="LBM-MF",
    row_tree=NULL,col_tree=NULL,family="gaussian",sigma=1,control=ctl)
  .engine_validate_memberships(fit)
  fit$row_labels<-max.col(fit$tau,ties.method="first")
  fit$col_labels<-max.col(fit$eta,ties.method="first")
  fit$objective<-ip_objective(fit);fit$criterion_name<-"variational_criterion"
  fit$internal_nstart<-1L;fit$init_group<-group
  fit
}

ip_lbm_start <- function(ctx,conf,rep,s,initial,manifest) {
  method<-conf$method;group<-conf$init_group
  seed<-initial$spec$seed
  ih<-ip_hash(list(initial$spec,initial$success,initial$value$row_labels,
                   initial$value$col_labels,initial$value$objective))
  spec<-list(manifest=manifest$id,method=method,init_group=group,repetition=rep,start=s,seed=seed,initial_hash=ih)
  path<-file.path(ctx$out,"fits",conf$code,sprintf("r%02d",rep),paste0("s",s,".rds"))
  old<-if(ctx$opt$resume)ip_read_checkpoint(path)else NULL
  if(!is.null(old)&&!identical(old$spec,spec))stop("Baseline checkpoint mismatch: ",path)
  if(!is.null(old)&&!(ctx$opt$retry_failed&&!isTRUE(old$row$success)))return(old)
  message("IndianPines baseline ",method," ",group," rep ",rep,"/",ctx$cfg$final_repetitions,
    " start ",s,"/",ctx$cfg$final_n_starts)
  cap<-ip_capture({
    fit<-ip_lbm_fit_one(ctx,group,initial)
    if(length(fit$objective)!=1L||!is.finite(fit$objective)||
       !ip_valid_labels(fit$row_labels,nrow(ctx$d$Y),ctx$cfg$K)||
       !ip_valid_labels(fit$col_labels,ncol(ctx$d$Y),ctx$cfg$L))stop("Invalid final labels or nonfinite criterion.")
    fit
  })
  fit<-cap$value
  warnings<-unique(c(cap$warnings,initial$warnings,initial$value$metadata$warnings))
  row<-data.frame(dataset="IndianPines",family="gaussian",method=method,init_group=group,
    K=ctx$cfg$K,L=ctx$cfg$L,kappa_X=NA_real_,kappa_Z=NA_real_,repetition=rep,start=s,
    seed=seed,initial_seed=initial$spec$seed,
    row_seed=if(is.null(initial$value))NA_integer_ else initial$value$row_seed,
    col_seed=if(is.null(initial$value))NA_integer_ else initial$value$col_seed,
    initial_hash=ih,success=!is.null(fit),
    converged=if(is.null(fit))NA else fit$converged,
    iterations=if(is.null(fit))NA_integer_ else fit$iterations,
    objective=if(is.null(fit))NA_real_ else fit$objective,
    criterion_name=if(is.null(fit))NA_character_ else fit$criterion_name,
    feature_preparation_sec=initial$preprocessing_sec,initialization_sec=initial$seconds,fit_sec=cap$seconds,
    original_execution_sec=cap$seconds,
    timing_note="shared_initialization_charged_separately",
    error=cap$error,warnings=paste(warnings,collapse=" | "),stringsAsFactors=FALSE)
  ans<-list(spec=spec,row=row,fit=fit)
  ip_atomic_rds(ans,path);ans
}

ip_lbm_choose <- function(candidates) {
  eligible<-vapply(candidates,function(a)!is.null(a)&&isTRUE(a$row$success)&&
    length(a$row$objective)==1L&&is.finite(a$row$objective),logical(1))
  if(!any(eligible))return(NA_integer_)
  ids<-which(eligible);ids[which.max(vapply(candidates[ids],function(a)a$row$objective,0.))]
}

ip_lbm_repetition <- function(ctx,conf,rep,candidates,save=TRUE) {
  ss<-ip_bind(lapply(candidates,function(a)if(!is.null(a))a$row else NULL))
  selected<-ip_lbm_choose(candidates);best<-if(is.na(selected))NULL else candidates[[selected]]
  if(nrow(ss))ss$selected<-!is.na(selected)&ss$start==selected
  row<-data.frame(dataset="IndianPines",family="gaussian",method=conf$method,init_group=conf$init_group,
    K=ctx$cfg$K,L=ctx$cfg$L,kappa_X=NA_real_,kappa_Z=NA_real_,repetition=rep,
    success=!is.null(best),selected_start=selected,n_starts_requested=ctx$cfg$final_n_starts,
    n_starts_success=if(nrow(ss))sum(ss$success)else 0L,
    all_starts_complete=nrow(ss)==ctx$cfg$final_n_starts&&all(ss$success),
    selected_converged=if(is.null(best))NA else best$row$converged,
    iterations=if(is.null(best))NA_integer_ else best$row$iterations,
    objective=if(is.null(best))NA_real_ else best$row$objective,
    feature_preparation_sec=if(nrow(ss))max(ss$feature_preparation_sec)else NA_real_,
    initialization_sec=if(nrow(ss))sum(ss$initialization_sec)else NA_real_,
    fit_all_starts_sec=if(nrow(ss))sum(ss$fit_sec)else NA_real_,
    original_execution_sec=if(nrow(ss))sum(ss$original_execution_sec)else NA_real_,stringsAsFactors=FALSE)
  row$total_sec<-row$feature_preparation_sec+row$initialization_sec+row$fit_all_starts_sec
  metrics<-setNames(rep(NA_real_,6),c("ACC","NMI_arithmetic","ARI_row","AA","macro_F1","n_evaluated"))
  row$used_K<-row$used_L<-row$row_tree_agreement<-row$col_chain_agreement<-NA_real_
  if(!is.null(best)) {
    z<-best$fit$row_labels;w<-best$fit$col_labels
    metrics<-ip_external_metrics(z,ctx$d$truth,ctx$cfg$K)
    row$used_K<-length(unique(z));row$used_L<-length(unique(w))
    edges<-ctx$d$row_tree$edges
    row$row_tree_agreement<-mean(z[edges[,1]]==z[edges[,2]])
    row$col_chain_agreement<-mean(w[-length(w)]==w[-1L])
  }
  for(n in names(metrics))row[[n]]<-metrics[[n]]
  if(save) {
    folder<-file.path(ctx$out,"fits",conf$code,sprintf("r%02d",rep))
    ip_csv(ss,file.path(folder,"starts.csv"))
    ip_atomic_rds(list(spec=if(is.null(best))NULL else best$spec,row=row,fit=if(is.null(best))NULL else best$fit),file.path(folder,"selected.rds"))
    if(!is.null(best)) {
      ip_csv(data.frame(node=seq_along(z),reference_label=ctx$d$truth,row_group=z),file.path(folder,"rows.csv"))
      ip_csv(data.frame(band=seq_along(w),column_group=w),file.path(folder,"bands.csv"))
    }
  }
  list(row=row,starts=ss)
}

ip_lbm_summarize <- function(reps,starts,cfg,method,group,kx=NA_real_,kz=NA_real_) {
  ok<-if(nrow(reps))reps$success else logical()
  conv<-if(nrow(reps))reps$selected_converged else logical()
  nconv<-if(!length(conv)||all(is.na(conv)))NA_integer_ else sum(conv%in%TRUE)
  complete<-nrow(reps)==cfg$final_repetitions&&all(ok)&&all(reps$all_starts_complete)
  converged<-complete&&all(is.na(conv)|conv)
  ans<-data.frame(dataset="IndianPines",family="gaussian",method=method,init_group=group,
    K=cfg$K,L=cfg$L,kappa_X=kx,kappa_Z=kz,n_repetitions_success=sum(ok),
    n_repetitions_requested=cfg$final_repetitions,n_starts_success=if(nrow(starts))sum(starts$success)else 0L,
    n_starts_requested=cfg$final_repetitions*cfg$final_n_starts,n_selected_converged=nconv,
    all_starts_complete=complete,complete_protocol=converged,
    convergence_applicable=any(!is.na(conv)),stringsAsFactors=FALSE)
  for(n in c("ACC","NMI_arithmetic","ARI_row","AA","macro_F1","used_K","used_L",
      "row_tree_agreement","col_chain_agreement","iterations","feature_preparation_sec","initialization_sec","fit_all_starts_sec","total_sec")) {
    values<-if(n%in%names(reps))reps[[n]][ok]else numeric()
    ans[[paste0(n,"_mean")]]<-ip_mean(values);ans[[paste0(n,"_SD")]]<-ip_sd(values)
  }
  ans$status<-if(!complete)"incomplete"else if(!converged)"complete_with_nonconvergence"else
    if(!ans$convergence_applicable)"complete_convergence_not_applicable"else "complete_converged"
  ans
}

ip_lbm_dw_results <- function(ctx) {
  result<-status<-list()
  group <- "GSC-GSC"
  for(method in c("DW-MF-VEM","DW-S-VEM")) {
    folder<-file.path(ctx$base,ip_method_code(method),ip_init_code(group))
    files<-file.path(folder,c("paper_weights.csv","final_repetitions.csv","final_all_starts.csv"))
    state<-"not_yet_available"
    if(all(file.exists(files))) {
      state<-tryCatch({
        selection<-read.csv(files[1],stringsAsFactors=FALSE)
        r<-read.csv(files[2],stringsAsFactors=FALSE);s<-read.csv(files[3],stringsAsFactors=FALSE)
        expected <- ip_paper_weights(ctx$cfg,method)
        columns <- c("dataset","family","method","init_group","K","L","grid_id",
                     "kappa_X","kappa_Z","weight_source")
        if (nrow(selection)!=1L || !all(columns %in% names(selection)) ||
            !all(vapply(columns,function(n) isTRUE(selection[[n]]==expected[[n]]),logical(1))))
          stop("fixed weights differ from the published configuration")
        if(!nrow(r)||any(r$method!=method|r$init_group!=group|r$K!=ctx$cfg$K|r$L!=ctx$cfg$L|
          r$kappa_X!=selection$kappa_X|r$kappa_Z!=selection$kappa_Z))stop("final records do not match selected weights")
        if(anyDuplicated(r$index)||any(!r$index%in%seq_len(ctx$cfg$final_repetitions)))stop("invalid repetition identifiers")
        required<-c("method","init_group","K","L","kappa_X","kappa_Z","index","start","success")
        if(length(setdiff(required,names(s))))stop("missing start fields")
        if(nrow(s)) {
          if(anyNA(s[,required,drop=FALSE])||any(s$method!=method|s$init_group!=group|s$K!=ctx$cfg$K|s$L!=ctx$cfg$L|
            s$kappa_X!=selection$kappa_X|s$kappa_Z!=selection$kappa_Z))stop("start records do not match selection")
          if(any(!s$index%in%seq_len(ctx$cfg$final_repetitions))||any(!s$start%in%seq_len(ctx$cfg$final_n_starts))||
             anyDuplicated(paste(s$index,s$start)))stop("invalid or duplicate starts")
        }
        for(i in seq_len(nrow(r))) {
          z<-s[s$index==r$index[i],,drop=FALSE]
          if(r$n_starts_success[i]!=sum(z$success)||
             !identical(as.logical(r$all_starts_complete[i]),nrow(z)==ctx$cfg$final_n_starts&&all(z$success)))
            stop("start counts disagree with retained-fit report")
        }
        # Inspect saved selections to establish provenance; never relabel an old DW run.
        for(i in which(r$success)) {
          f<-ip_read_checkpoint(file.path(folder,r$fit_path[i]))
          if(is.null(f)||!identical(f$spec$manifest,ctx$sharp_manifest$id)||
             f$spec$method!=method||f$spec$init_group!=group||
             f$spec$grid$kappa_X!=selection$kappa_X||f$spec$grid$kappa_Z!=selection$kappa_Z)
            stop("saved selected fit fingerprint mismatch")
        }
        r$repetition<-r$index
        a<-ip_lbm_summarize(r,s,ctx$cfg,method,group,selection$kappa_X,selection$kappa_Z)
        a$weight_source <- selection$weight_source
        a$source <- "DW_full_data_fit"
        result[[length(result)+1L]]<-a
        "included_full_data_fit"
      },error=function(e)paste0("excluded: ",conditionMessage(e)))
    }
    status[[length(status)+1L]]<-data.frame(method=method,init_group=group,status=state)
  }
  list(summary=ip_bind(result),status=ip_bind(status))
}

ip_lbm_tex <- function(df,path) {
  fmt<-function(m,s)if(!is.finite(m))"--"else sprintf("%.4f (%.4f)",m,s)
  lines<-c("% Requires \\usepackage{booktabs,graphicx}","\\begin{table}[htbp]\\centering\\scriptsize",
    "\\resizebox{\\textwidth}{!}{%","\\begin{tabular}{llrrrrrr}","\\toprule",
    "Method & Initialization & $\\kappa_X$ & $\\kappa_Z$ & ACC & NMI & ARI & AA \\\\","\\midrule")
  for(i in seq_len(nrow(df))) {
    a<-df[i,];values<-vapply(c("ACC","NMI_arithmetic","ARI_row","AA"),function(n)fmt(a[[paste0(n,"_mean")]],a[[paste0(n,"_SD")]]),"")
    k<-vapply(c("kappa_X","kappa_Z"),function(n)if(is.finite(a[[n]]))as.character(a[[n]])else "--","")
    lines<-c(lines,paste0(paste(c(a$method,a$init_group,k,values),collapse=" & ")," \\\\"))
  }
  lines<-c(lines,"\\bottomrule","\\end{tabular}}",
    "\\caption{Indian Pines at $K=16,L=6$: mean (sample SD) over five optimization repetitions, each retaining the best of five complete starts by the method-specific objective. DW fits use the SHARP-selected weights reported in the paper.}",
    "\\par\\smallskip\\begin{minipage}{\\textwidth}\\scriptsize",
    "All external metrics evaluate the 10,249 annotated pixels. Every fit uses all 21,025 pixels and 200 globally standardized bands. LBM-MF and DW fits use Gaussian emissions with fixed $\\sigma=1$. Finite nonconverged fits and empty groups remain in the means; completion and convergence are reported in the CSV files. Missing DW rows indicate unfinished or incompatible results, not zero accuracy.",
    "\\end{minipage}","\\end{table}")
  writeLines(lines,path,useBytes=TRUE)
}

ip_lbm_collect <- function(ctx,manifest) {
  conf <- ip_lbm_configuration()
  repetitions <- all_starts <- list()
  for(rep in seq_len(ctx$cfg$final_repetitions)) {
    candidates<-lapply(seq_len(ctx$cfg$final_n_starts),function(s) {
      path<-file.path(ctx$out,"fits",conf$code,sprintf("r%02d",rep),paste0("s",s,".rds"))
      a<-ip_read_checkpoint(path)
      if(!is.null(a)&&(!identical(a$spec$manifest,manifest$id)||a$spec$method!=conf$method||
         a$spec$init_group!=conf$init_group||a$spec$repetition!=rep||a$spec$start!=s))stop("Incompatible baseline record: ",path)
      a
    })
    if(all(vapply(candidates,is.null,logical(1))))next
    x<-ip_lbm_repetition(ctx,conf,rep,candidates,save=FALSE)
    repetitions[[rep]]<-x$row
    all_starts[[rep]]<-x$starts
  }
  r<-ip_bind(repetitions);s<-ip_bind(all_starts)
  b<-NULL
  if (nrow(s)) {
    b <- ip_lbm_summarize(r,s,ctx$cfg,conf$method,conf$init_group)
    b$source <- "LBM_MF_full_data"
  }
  dw<-ip_lbm_dw_results(ctx);combined<-ip_bind(list(b,dw$summary))
  dir.create(ctx$out,recursive=TRUE,showWarnings=FALSE)
  ip_csv(dw$status,file.path(ctx$out,"DW_collection_status.csv"))
  if (!nrow(combined)) {
    stop("No compatible full-data fit to collect. See DW_collection_status.csv.",call.=FALSE)
  }
  if (nrow(s)) {
    ip_csv(b,file.path(ctx$out,"lbm_mf_mean_SD.csv"))
    ip_csv(r,file.path(ctx$out,"lbm_mf_repetitions.csv"))
    ip_csv(s,file.path(ctx$out,"lbm_mf_all_starts.csv"))
    ip_csv(s[!s$success|nzchar(s$warnings),,drop=FALSE],file.path(ctx$out,"failures_warnings.csv"))
  }
  ip_csv(combined,file.path(ctx$out,"comparison_mean_SD.csv"))
  ip_csv(combined,file.path(ctx$out,"comparison_GSC.csv"))
  ip_lbm_tex(combined,file.path(ctx$out,"comparison_GSC.tex"))

  print(combined[,c("method","init_group","kappa_X","kappa_Z","n_repetitions_success","n_starts_success",
    "n_selected_converged","ACC_mean","NMI_arithmetic_mean","ARI_row_mean","AA_mean","status")],row.names=FALSE)
  message("LBM-MF and DW-VEM reports: ",basename(ctx$out))
  invisible(combined)
}

ip_lbm_main <- function(root,overrides=list(),collect_only=FALSE) {
  opt<-ip_lbm_options(overrides);ctx<-ip_lbm_context(root,opt)
  manifest<-ip_lbm_manifest(ctx);dir.create(ctx$out,recursive=TRUE,showWarnings=FALSE)
  lock<-ip_lock(file.path(ctx$out,"RUNNING_LOCK"));on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  previous<-ip_read_checkpoint(file.path(ctx$out,"manifest.rds"))
  if(!is.null(previous)&&!identical(previous,manifest))stop("Baseline sources/settings changed. Use a new baseline output_dir; SHARP results remain untouched.")
  if(!collect_only) {
    if(is.null(previous))ip_atomic_rds(manifest,file.path(ctx$out,"manifest.rds"))
    ip_atomic_rds(list(fit_config=ctx$cfg,lbm_options=opt),file.path(ctx$out,"config.rds"))
    ip_write_versions(file.path(ctx$out,"sessionInfo.txt"))
    plan<-ip_lbm_plan(ctx$cfg)
    ip_csv(plan,file.path(ctx$out,"plan.csv"));print(plan,row.names=FALSE)
    began<-proc.time()[["elapsed"]]
    for(i in seq_len(nrow(plan)))for(rep in seq_len(ctx$cfg$final_repetitions)) {
      conf<-plan[i,]
      initials<-ip_lbm_initials(ctx,conf$init_group,rep)
      candidates<-lapply(seq_len(ctx$cfg$final_n_starts),function(s)ip_lbm_start(ctx,conf,rep,s,initials[[s]],manifest))
      ip_lbm_repetition(ctx,conf,rep,candidates,save=TRUE)
      rm(candidates,initials);gc(verbose=FALSE)
    }
    ip_csv(data.frame(started=as.character(Sys.time()- (proc.time()[["elapsed"]]-began)),
      finished=as.character(Sys.time()),wall_sec=proc.time()[["elapsed"]]-began),file.path(ctx$out,"last_run_wallclock.csv"))
  }
  ip_lbm_collect(ctx,manifest)
}
