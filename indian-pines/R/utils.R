ip_resolve <- function(path,root) if(grepl("^(/|[A-Za-z]:[/\\\\])",path))path else file.path(root,path)
ip_bind <- function(xs) {
  xs<-Filter(function(x)is.data.frame(x)&&nrow(x)>0L,xs)
  if(!length(xs))return(data.frame())
  ns<-unique(unlist(lapply(xs,names)))
  do.call(rbind,lapply(xs,function(x){for(n in setdiff(ns,names(x)))x[[n]]<-NA;x[,ns,drop=FALSE]}))
}
ip_hash <- function(x) digest::digest(x,algo="sha256",serialize=TRUE)
ip_atomic_rds <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(path,".tmp-",Sys.getpid());on.exit(unlink(tmp),add=TRUE)
  saveRDS(x,tmp,compress="gzip",version=2)
  if(file.exists(path)&&!file.remove(path))stop("Cannot replace ",path)
  if(!file.rename(tmp,path))stop("Cannot commit ",path)
  invisible(path)
}
ip_csv <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(path,".tmp-",Sys.getpid());on.exit(unlink(tmp),add=TRUE)
  utils::write.csv(x,tmp,row.names=FALSE,na="NA")
  if(file.exists(path)&&!file.remove(path))stop("Cannot replace ",path)
  if(!file.rename(tmp,path))stop("Cannot commit ",path)
}
ip_read_checkpoint <- function(path) {
  if(!file.exists(path))return(NULL)
  tryCatch(readRDS(path),error=function(e)stop("Unreadable checkpoint: ",path,"; ",conditionMessage(e)))
}
ip_lock <- function(path,wait=FALSE,timeout=600) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);begun<-proc.time()[["elapsed"]]
  repeat {
    if(dir.create(path,showWarnings=FALSE))break
    if(!wait||proc.time()[["elapsed"]]-begun>timeout)
      stop("Output/cache is locked: ",path,". Remove this directory only after its owning R session has stopped.")
    Sys.sleep(.25)
  }
  writeLines(c(paste("pid",Sys.getpid()),as.character(Sys.time())),file.path(path,"owner.txt"))
  invisible(path)
}
ip_capture <- function(expression) {
  warnings<-character();error<-"";begun<-proc.time()[["elapsed"]]
  value<-tryCatch(withCallingHandlers(force(expression),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
                 error=function(e){error<<-conditionMessage(e);NULL})
  list(value=value,error=error,warnings=unique(warnings),seconds=unname(proc.time()[["elapsed"]]-begun))
}
ip_seed <- function(cfg,phase,index,start=0L,group=0L) {
  # Distinct parent seeds; independent of method, weights and execution order.
  base<-if(phase=="mask")100000 else if(phase=="perturbation")200000 else 1000000
  as.integer((as.double(cfg$seed)+base+as.double(index)*1000+as.double(group)*100+start)%%2147483646+1)
}
ip_mean <- function(x)if(any(is.finite(x)))mean(x[is.finite(x)])else NA_real_
ip_sd <- function(x)if(sum(is.finite(x))>1L)stats::sd(x[is.finite(x)])else NA_real_

ip_fit_manifest <- function(root,cfg,d) {
  fields<-c("K","L","sigma","family","kappa_X_values","kappa_Z_values","n_masks","missing_fraction","n_starts","final_repetitions","final_n_starts",
    "seed","init_nstart","init_softness","km_max_iter","max_iter","min_iter","patience","tol")
  sources<-c("R/engine.R","../shared/masked_engine.R","../shared/masked_engine.cpp","R/initialization.R","R/config.R","R/masks.R","R/utils.R","R/workflow.R")
  absent<-sources[!file.exists(file.path(root,sources))]
  if(length(absent))stop("Missing algorithm sources: ",paste(absent,collapse=", "))
  h<-vapply(file.path(root,sources),function(p)digest::digest(file=p,algo="sha256"),"")
  names(h)<-sources
  spec<-list(schema="IndianPines-SHARP-Gaussian-1",settings=cfg[fields],
    data=ip_hash(list(Y=d$Y,row_tree=d$row_tree,col_tree=d$col_tree)),
    evaluation_metadata=ip_hash(list(truth=d$truth,coords=d$coords)),source_hashes=h,
    dwLBM_version=as.character(utils::packageVersion("dwLBM")),R_major_minor=paste(R.version$major,strsplit(R.version$minor,".",fixed=TRUE)[[1]][1],sep="."))
  list(id=ip_hash(spec),spec=spec)
}

ip_require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing))
    stop("Run Rscript install.R indian-pines. Missing packages: ", paste(missing, collapse=", "))
}

ip_write_versions <- function(path) {
  packages <- c("dwLBM","Rcpp","RcppArmadillo","Matrix","digest","R.matlab",
                "clue","fastcluster")
  versions <- vapply(packages, function(pkg) {
    if (requireNamespace(pkg,quietly=TRUE)) as.character(utils::packageVersion(pkg))
    else NA_character_
  }, character(1L))
  writeLines(c(R.version.string, paste(packages, versions)),path)
}
