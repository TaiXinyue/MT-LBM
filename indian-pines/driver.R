run_indian_pines <- function(args, root) {
  study <- file.path(root, "indian-pines")
  usage <- paste("Rscript run.R indian-pines",
    "{plan [fit|grid] | prepare | fit [DW-MF-VEM|DW-S-VEM|LBM-MF] |",
    "grid [DW-MF-VEM|DW-S-VEM [KAPPA_X KAPPA_Z]] | collect | plot}")
  if (!length(args) || args[1L] %in% c("help","--help","-h")) {
    cat(usage,"\n")
    return(invisible(NULL))
  }
  action <- args[1L]
  extra <- args[-1L]
  tree_methods <- c("DW-MF-VEM","DW-S-VEM")
  methods <- if (action=="grid") tree_methods else c(tree_methods,"LBM-MF")
  pair <- NULL
  if (action=="plan") {
    if (length(extra)>1L || (length(extra) && !extra %in% c("fit","grid"))) stop(usage,call.=FALSE)
  } else if (action %in% c("grid","fit")) {
    if (length(extra)) {
      methods <- toupper(extra[1L])
      if (!methods %in% tree_methods && !(action=="fit" && methods=="LBM-MF")) stop(usage,call.=FALSE)
      if (length(extra)>1L) {
        if (action!="grid" || length(extra)!=3L) stop(usage,call.=FALSE)
        pair <- suppressWarnings(as.numeric(extra[2:3]))
        if (!all(pair %in% c(1,3,5,7,9))) stop("SHARP weights must be 1, 3, 5, 7, or 9.",call.=FALSE)
      }
    }
  } else if (!action %in% c("prepare","collect","plot") || length(extra)) stop(usage,call.=FALSE)

  code <- new.env(parent=environment(run_indian_pines))
  modules <- switch(action, prepare="data", plot="heatmaps", plan=c("config","lbm_mf"),
    c("config","utils","data","initialization","engine","masks","scoring","reporting","workflow","lbm_mf"))
  if ("engine" %in% modules) sys.source(file.path(root,"shared","masked_engine.R"),envir=code)
  if ("heatmaps" %in% modules) sys.source(file.path(root,"shared","sharp_heatmaps.R"),envir=code)
  for (name in modules) sys.source(file.path(study,"R",paste0(name,".R")),envir=code)
  switch(action,
    plan={
      scope <- if (length(extra)) extra else "fit"
      cfg <- code$ip_config()
      print(code$ip_plan(cfg,scope),row.names=FALSE)
      if (scope=="fit") print(code$ip_lbm_plan(cfg),row.names=FALSE)
    },
    prepare=code$ip_prepare_data(study,fetch=TRUE),
    grid=code$ip_main(study,list(methods=methods),"grid",pair),
    fit={
      dw <- intersect(methods,tree_methods)
      if (length(dw)) code$ip_main(study,list(methods=dw),"fit")
      if ("LBM-MF" %in% methods) code$ip_lbm_main(study)
    },
    collect={
      base <- file.path(study,code$ip_defaults()$output_dir)
      report <- file.path(study,code$ip_lbm_defaults()$output_dir)
      has_lbm <- file.exists(file.path(report,"manifest.rds"))
      if (!dir.exists(base) && !has_lbm) stop("No Indian Pines results to collect.",call.=FALSE)
      results <- if (dir.exists(base)) code$ip_collect(base)
      if (length(results$final_mean_SD_all) || has_lbm) code$ip_lbm_main(study,collect_only=TRUE)
    },
    plot=code$shs_main(study))
  invisible(NULL)
}
