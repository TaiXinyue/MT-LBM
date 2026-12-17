# Called by the repository's run.R. Paths used to load code are checkout-relative.
study_runtime_info <- function() {
  list(R=R.version.string, platform=R.version$platform,
       packages=vapply(intersect(c("dwLBM","Rcpp","RcppArmadillo","Matrix"), loadedNamespaces()),
                        function(p) as.character(utils::packageVersion(p)), ""))
}

study_settings <- function(settings) {
  if (!is.null(settings$output_dir)) settings$output_dir <- basename(settings$output_dir)
  settings
}

run_package_study <- function(args, root) {
  commands <- list(timing=c("selected","fixed50","plot"),
                   `fixed-e`=c("100","200","400","all","collect","plot","check"))
  usage <- "Use timing selected|fixed50|plot, or fixed-e 100|200|400|all|collect|plot|check."
  positional <- args[!startsWith(args, "--")]
  if (length(positional)!=2L || !positional[1L] %in% names(commands) ||
      !positional[2L] %in% commands[[positional[1L]]]) stop(usage, call.=FALSE)
  study <- positional[1L]
  action <- positional[2L]
  flags <- args[startsWith(args, "--")]
  options <- sub("=.*", "", flags)
  if (anyDuplicated(options) || any(!options %in% c("--output","--plan","--replications","--size")) ||
      any(!grepl("^(--plan|--(output|replications|size)=.+)$",flags))) stop("Invalid study options.")
  value <- function(key, default=NULL) {
    found <- flags[options == key]
    if (length(found)) substring(found, nchar(key)+2L) else default
  }
  integer_arg <- function(key, minimum) {
    x <- value(key)
    if (is.null(x)) return(NULL)
    if (!grepl("^[0-9]+$",x) || is.na(suppressWarnings(as.integer(x))) || as.integer(x)<minimum)
      stop("Invalid value for ", key)
    as.integer(x)
  }
  if ("--size" %in% options && !(study=="timing" && action!="plot"))
    stop("--size applies to timing selected or timing fixed50.")
  if ("--replications" %in% options && action %in% c("plot","collect","check"))
    stop("--replications applies to fitting commands.")
  reps <- integer_arg("--replications",1L)
  size <- integer_arg("--size",3L)
  base <- normalizePath(file.path(root,"package-studies"),winslash="/",mustWork=TRUE)
  out <- path.expand(value("--output",file.path(root,"results","package-studies")))
  if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)",out)) out <- file.path(getwd(),out)
  inputs <- file.path(out, "fixed-e")

  # Helpers inherit the same data generator used by the main simulation studies.
  core <- new.env(parent=environment(run_package_study))
  source(file.path(root,"simulations","core.R"), local=core)
  e <- new.env(parent=core)
  modules <- if (study=="timing") "timing.R" else c("fixed_e.R","fixed_e_reports.R")
  for (file in modules) sys.source(file.path(base,"R",file), envir=e)

  if ("--plan" %in% options) {
    if (study=="fixed-e") {
      sizes <- if (action %in% c("100","200","400")) as.integer(action) else c(100L,200L,400L)
      rows <- lapply(sizes, function(m) {
        cfg <- e$lk_defaults(m)
        data.frame(m=m,n=m,p=paste(signif(cfg$p_values,6),collapse=","),
          r=paste(cfg$r_values,collapse=","),replications=if(is.null(reps))cfg$replications else reps,
          starts=cfg$n_starts,max_iter=cfg$max_iter,min_iter=cfg$min_iter,
          patience=cfg$patience,tol=cfg$tol,seed=cfg$seed,M_steps=0L)
      })
      print(do.call(rbind,rows),row.names=FALSE)
    } else {
      protocols <- if (action=="plot") c("selected","fixed50") else action
      for (p in protocols) {
        cfg <- if (p=="selected") e$size_defaults() else e$fixed50_defaults()
        cat(p, "  m=n:", paste(if(is.null(size))cfg$n_values else size,collapse=","),
          "  replications:", if(is.null(reps))cfg$replications else reps, "  seed:", cfg$seed, "\n")
        cat(if (p=="selected") "30 starts per strategy (KM or Random), maximum 500 iterations, early stopping.\n"
            else "One shared KM start, 50 outer iterations followed by one terminal M-step.\n")
      }
    }
    return(invisible(NULL))
  }
  if (study=="timing") {
    if (action=="plot") return(e$timing_plot(out))
    settings <- list(output_dir=file.path(out, if(action=="selected")"timing-selected" else "timing-fixed50"))
    if (!is.null(reps)) settings$replications <- reps
    if (!is.null(size)) settings$n_values <- size
    if(action=="selected") return(e$run_selected(base,settings))
    return(e$run_fixed50(base,settings))
  }
  if (action=="collect") return(e$lk_collect_all(base,inputs))
  if (action=="plot") {
    report <- file.path(out,"figures","fixed-e")
    e$fp_run(base,list(input_dir=inputs,output_dir=file.path(report,"kl-r")))
    e$fpp_run(base,list(input_dir=inputs,output_dir=file.path(report,"kl-p")))
    return(e$fpc_run(base,list(input_dir=inputs,output_dir=file.path(report,"cari"))))
  }
  if (action=="check") {
    sys.source(file.path(base,"R","fixed_e_checks.R"),envir=e)
    return(e$lk_checks(base,file.path(out,"fixed-e-check")))
  }
  sizes <- if (action=="all") c(100L,200L,400L) else as.integer(action)
  settings <- list(output_dir=inputs)
  if (!is.null(reps)) settings$replications <- reps
  for (m in sizes) e$lk_run(base,m,settings)
  invisible(NULL)
}
