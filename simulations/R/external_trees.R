# Geometry, true trees and observed-distance MSTs are separate from fitting.
mst_validate_distance <- function(D) {
  if (!is.matrix(D) || !is.numeric(D) || nrow(D) != ncol(D) || nrow(D) < 1L ||
      any(!is.finite(D)) || any(D < 0) || max(abs(D-t(D))) > 1e-10 ||
      max(abs(diag(D))) > 1e-10) stop("Invalid symmetric distance matrix.")
  invisible(D)
}

mst_from_distance <- function(D, root = 1L) {
  mst_validate_distance(D)
  n <- nrow(D)
  if (n == 1L) return(root_tree(matrix(integer(),0,2),1L,root))
  root_tree(prim_edges(n, function(v) D[v,]), n, root)
}

balanced_from_distance <- function(D, root = 1L) {
  mst_validate_distance(D)
  n <- nrow(D); edges <- matrix(integer(),0L,2L)
  # All vertices are observed entities. No dendrogram/internal vertices added.
  build <- function(vertices, forced_root = NULL) {
    vertices <- sort(vertices)
    r <- if (!is.null(forced_root)) forced_root else
      vertices[which.min(rowSums(D[vertices,vertices,drop=FALSE]))]
    other <- setdiff(vertices,r)
    if (!length(other)) return(r)
    if (length(other) == 1L) {
      edges <<- rbind(edges,c(r,other)); return(r)
    }
    dd <- D[other,other,drop=FALSE]
    dd[!upper.tri(dd)] <- -Inf
    pair <- arrayInd(which.max(dd),dim(dd))
    a <- other[pair[1]]; b <- other[pair[2]]
    other <- other[order(D[other,a]-D[other,b],other)]
    split <- floor(length(other)/2)
    left <- build(other[seq_len(split)])
    right <- build(other[seq.int(split+1L,length(other))])
    edges <<- rbind(edges,c(r,left),c(r,right))
    r
  }
  build(seq_len(n),root)
  root_tree(edges,n,root)
}

mst_geometry <- function(settings, replication, data_dir) {
  path <- file.path(data_dir,sprintf("rep_%03d",replication),"geometry.rds")
  if (file.exists(path)) return(readRDS(path))
  p <- settings$parameters; seed <- settings$control$seed
  make_axis <- function(n,axis) {
    coords_seed <- seed_key(seed,"mst_supp_v1",axis,"coords",n,replication)
    error_seed <- seed_key(seed,"mst_supp_v1",axis,"coordinate_error",n,replication)
    U <- with_seed(coords_seed,matrix(runif(2*n),n,2L))
    E <- with_seed(error_seed,matrix(rnorm(2*n),n,2L))
    D0 <- as.matrix(stats::dist(U))
    list(coords = U, noise = E, coords_seed = coords_seed, error_seed = error_seed,
         balanced = balanced_from_distance(D0,1L), mst = mst_from_distance(D0,1L))
  }
  g <- list(row = make_axis(p$m,"row"), column = make_axis(p$n,"column"))
  # These geometry objects belong to simulation truth/observed side-data,
  # never to the fitting algorithm's likelihood or variational initialization.
  atomic_rds(g,path)
  g
}

mst_observed_coordinates <- function(geometry, noise_sd) {
  list(row = geometry$row$coords + noise_sd * geometry$row$noise,
       column = geometry$column$coords + noise_sd * geometry$column$noise)
}

estimate_mst_from_coordinates <- function(row_coords, col_coords) {
  # Estimator API receives observed coordinates ONLY: no true tree, D0,
  # labels, noiseless coordinates or Y is available inside this function.
  start <- elapsed()
  row <- mst_from_distance(as.matrix(stats::dist(row_coords)),1L)
  row_sec <- elapsed()-start
  start <- elapsed()
  column <- mst_from_distance(as.matrix(stats::dist(col_coords)),1L)
  col_sec <- elapsed()-start
  list(row = row, column = column, row_sec = row_sec, col_sec = col_sec)
}

mst_estimated_trees <- function(geometry, noise_sd, noise_index, replication, data_dir) {
  path <- file.path(data_dir,sprintf("rep_%03d",replication),sprintf("estimated_s%02d.rds",noise_index))
  if (file.exists(path)) return(readRDS(path))
  observed <- mst_observed_coordinates(geometry,noise_sd)
  fit <- estimate_mst_from_coordinates(observed$row,observed$column)
  fit$noise_sd <- noise_sd
  atomic_rds(fit,path)
  fit
}

mst_complete_data <- function(settings, truth_type, replication, geometry, data_dir) {
  path <- file.path(data_dir,sprintf("rep_%03d",replication),paste0(truth_type,"_data.rds"))
  if (file.exists(path)) return(readRDS(path))
  type <- switch(truth_type,B = "balanced",M = "mst",stop("Unknown truth type."))
  s <- settings$parameters
  s$row_topology <- s$col_topology <- type
  s$row_tree <- geometry$row[[type]]; s$col_tree <- geometry$column[[type]]
  s <- normalize_scenario(s)
  id <- object_id(data_spec(s))
  data_seed <- seed_key(settings$control$seed,"mst_supp_v1","data",id,replication)
  d <- generate_complete_data(s,data_seed)
  d$dataset_id <- id; d$replication <- replication; d$complete_data_file <- file.path("external_data",sprintf("rep_%03d",replication),basename(path))
  atomic_rds(d,path)
  d
}

mst_tree_quality <- function(truth, fitted) {
  n <- nrow(truth$edges)
  undirected <- if(n) sum(edge_keys(fitted$edges) %in% edge_keys(truth$edges))/n else 1
  directed <- if(n) sum(edge_keys(fitted$edges,TRUE) %in% edge_keys(truth$edges,TRUE))/n else 1
  c(edge_overlap = undirected, edge_error = 1-undirected,
    directed_overlap = directed, exact_tree = as.numeric(same_tree(truth,fitted)))
}

mst_fitting_dataset <- function(base, fitted, case, replication, kappa) {
  d <- base
  d$Y <- base$Y_complete
  d$observed <- matrix(TRUE,nrow(d$Y),ncol(d$Y))
  d$fit_tree <- fitted$row; d$fit_col_tree <- fitted$column
  d$scenario <- base$truth
  a <- mst_tree_quality(d$true_tree,fitted$row)
  b <- mst_tree_quality(d$true_col_tree,fitted$column)
  d$delta_actual <- unname(a['edge_error'])
  d$delta_col_actual <- unname(b['edge_error'])
  names(a) <- paste0("row_",names(a)); names(b) <- paste0("col_",names(b))
  d$tree_quality <- cbind(data.frame(scenario=case$scenario,truth_type=case$truth_type,fit_source=case$fit_source,
    coord_noise_sd=case$coord_noise_sd,replication=replication,kappa_X=kappa,kappa_Z=kappa,
    row_tree_sec=fitted$row_sec,col_tree_sec=fitted$col_sec),as.data.frame(as.list(c(a,b))))
  d
}


mst_numeric_summary <- function(raw,metrics,by=c("scenario","method")) {
  group <- do.call(paste,c(raw[by],sep="\r"))
  rows <- list()
  for(ix in split(seq_len(nrow(raw)),group)) {
    d <- raw[ix,,drop=FALSE]
    meta <- d[1,intersect(c("scenario","truth_type","fit_source","coord_noise_sd","method"),names(d)),drop=FALSE]
    for(metric in metrics) {
      valid <- is.finite(d[[metric]])
      if("status" %in% names(d))valid <- valid & !is.na(d$status) & d$status=="ok"
      v <- d[[metric]][valid]; n <- length(v)
      rows[[length(rows)+1L]] <- cbind(meta,data.frame(metric=metric,attempted=nrow(d),n_metric=n,
        mean=if(n)mean(v) else NA_real_,sd=if(n>1)sd(v) else NA_real_,
        se=if(n>1)sd(v)/sqrt(n) else NA_real_))
    }
  }
  do.call(rbind,rows)
}

mst_paired_comparisons <- function(raw) {
  metrics <- c("ARI_row","ARI_col","CARI")
  keys <- c("truth_type","replication","method")
  oracle <- raw[raw$fit_source=="oracle",c(keys,"status",metrics),drop=FALSE]
  names(oracle)[!names(oracle)%in%keys] <- paste0(names(oracle)[!names(oracle)%in%keys],"_oracle")
  est <- raw[raw$fit_source!="oracle",,drop=FALSE]
  pairs <- merge(est,oracle,by=keys,all.x=TRUE,sort=FALSE)
  if(nrow(pairs)!=nrow(est))stop("Oracle pairing is not one-to-one.")
  pairs$both_successful <- !is.na(pairs$status) & pairs$status=="ok" &
    !is.na(pairs$status_oracle) & pairs$status_oracle=="ok"
  for(metric in metrics) {
    val <- pairs[[metric]]-pairs[[paste0(metric,"_oracle")]]
    val[!pairs$both_successful] <- NA_real_
    pairs[[paste0("change_",metric)]] <- val
  }
  tab <- mst_numeric_summary(pairs,paste0("change_",metrics))
  list(raw=pairs,summary=tab)
}

external_tree_dataset <- function(s,case,replication,control,output) {
  data_dir <- file.path(output,'external_data')
  settings <- list(parameters=s,control=control)
  geometry <- mst_geometry(settings,replication,data_dir)
  base <- mst_complete_data(settings,case$truth_type,replication,geometry,data_dir)
  fitted <- if(case$fit_source=='oracle') {
    list(row=base$true_tree,column=base$true_col_tree,row_sec=0,col_sec=0)
  } else {
    mst_estimated_trees(geometry,case$coord_noise_sd,case$noise_index,replication,data_dir)
  }
  mst_fitting_dataset(base,fitted,case,replication,control$fit$kappa_X)
}

write_external_tree_results <- function(raw,quality,output) {
  write_csv(quality,file.path(output,'tree_quality.csv'))
  metrics <- c('row_edge_overlap','col_edge_overlap','row_edge_error','col_edge_error',
    'row_directed_overlap','col_directed_overlap','row_exact_tree','col_exact_tree')
  write_csv(mst_numeric_summary(quality,metrics,by='scenario'),file.path(output,'tree_quality_summary.csv'))
  pairs <- mst_paired_comparisons(raw)
  write_csv(pairs$raw,file.path(output,'paired_changes.csv'))
  write_csv(pairs$summary,file.path(output,'paired_changes_summary.csv'))
}
