# Indian Pines data preparation, fixed spatial MST, and retained-band chain.
# Matrix rows use lexicographic (image_row,image_col) order, both 1-based.
# The reference labels never select pixels or construct the spatial tree.

ip_class_names <- function() c("Alfalfa", "Corn-notill", "Corn-mintill", "Corn",
  "Grass-pasture", "Grass-trees", "Grass-pasture-mowed", "Hay-windrowed", "Oats",
  "Soybean-notill", "Soybean-mintill", "Soybean-clean", "Wheat", "Woods",
  "Buildings-Grass-Trees-Drives", "Stone-Steel-Towers")

ip_prepared_path <- function(project_dir, output_dir="prepared") {
  base <- if (grepl("^(/|[A-Za-z]:[/\\\\])", output_dir)) output_dir else file.path(project_dir, output_dir)
  file.path(base, "IndianPines")
}

ip_write_csv <- function(x, path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(con)); utils::write.csv(x, con, row.names=FALSE, na="NA")
}

ip_tree_from_parent <- function(parent, order=NULL, depth=NULL, degree=NULL) {
  parent <- as.integer(parent); m <- length(parent); root <- which(parent == 0L)
  if (length(root) != 1L || anyNA(parent) || any(parent < 0L | parent > m) ||
      any(parent == seq_len(m))) stop("Invalid rooted tree parent vector")
  children <- unname(split(which(parent > 0L), factor(parent[parent > 0L], levels=seq_len(m))))
  if (is.null(order)) {
    order <- integer(m); order[1L] <- root; tail <- 1L
    seen <- logical(m); seen[root] <- TRUE
    for (head in seq_len(m)) {
      if (head > tail) stop("Disconnected parent vector")
      v <- children[[order[head]]]
      if (length(v)) {
        if (any(seen[v])) stop("Cyclic parent vector")
        seen[v] <- TRUE; order[tail + seq_along(v)] <- v; tail <- tail + length(v)
      }
    }
  }
  order <- as.integer(order)
  if (length(order) != m || !identical(sort(order), seq_len(m)) || order[1L] != root)
    stop("Invalid tree traversal")
  position <- integer(m); position[order] <- seq_len(m); nonroot <- which(parent > 0L)
  if (any(position[parent[nonroot]] >= position[nonroot])) stop("Traversal is not parent-first")
  if (is.null(depth)) {
    depth <- integer(m)
    for (v in order[-1L]) depth[v] <- depth[parent[v]] + 1L
  }
  if (is.null(degree)) degree <- lengths(children) + as.integer(parent > 0L)
  list(m=m, root=as.integer(root), parent=parent, order=order,
       edges=cbind(parent=parent[nonroot], child=nonroot), children=children,
       depth=as.integer(depth), degree=as.integer(degree))
}

ip_priority_permutation <- function(n, seed=20261105L) {
  # Platform-independent Park-Miller / reverse Fisher-Yates permutation.
  state <- as.double(seed) %% 2147483647
  if (state == 0) state <- 1
  p <- seq_len(n)
  if (n > 1L) for (j in seq.int(n, 2L)) {
    state <- (48271 * state) %% 2147483647
    k <- as.integer(state %% j) + 1L
    old <- p[j]; p[j] <- p[k]; p[k] <- old
  }
  p
}

ip_spatial_mst <- function(height=145L, width=145L, seed=20261105L) {
  H <- as.integer(height); W <- as.integer(width); m <- H * W
  if (H < 1L || W < 1L) stop("Invalid scene dimensions")
  coords <- cbind(image_row=rep(seq_len(H), each=W), image_col=rep(seq_len(W), times=H))
  ids <- matrix(seq_len(m), H, W, byrow=TRUE)
  e <- matrix(integer(), 0L, 2L)
  if (W > 1L) e <- rbind(e, cbind(as.vector(ids[,-W,drop=FALSE]), as.vector(ids[,-1L,drop=FALSE])))
  if (H > 1L) e <- rbind(e, cbind(as.vector(ids[-H,,drop=FALSE]), as.vector(ids[-1L,,drop=FALSE])))
  e <- cbind(pmin(e[,1L], e[,2L]), pmax(e[,1L], e[,2L]))
  e <- e[order(e[,1L], e[,2L]),,drop=FALSE]
  distance <- sqrt(rowSums((coords[e[,1L],,drop=FALSE] - coords[e[,2L],,drop=FALSE])^2))
  priority <- ip_priority_permutation(nrow(e), seed)
  uf <- seq_len(m); rank <- integer(m)
  find_root <- function(x) { while (uf[x] != x) { uf[x] <<- uf[uf[x]]; x <- uf[x] }; x }
  unite <- function(a,b) {
    a <- find_root(a); b <- find_root(b); if (a == b) return(FALSE)
    if (rank[a] < rank[b]) { old <- a; a <- b; b <- old }
    uf[b] <<- a; if (rank[a] == rank[b]) rank[a] <<- rank[a] + 1L
    TRUE
  }
  chosen <- integer(max(0L,m-1L)); count <- 0L
  if (nrow(e)) for (ii in order(distance, priority, e[,1L], e[,2L])) {
    if (unite(e[ii,1L], e[ii,2L])) { count <- count+1L; chosen[count] <- ii }
    if (count == m-1L) break
  }
  if (count != m-1L) stop("Spatial grid did not produce a spanning tree")
  ee <- e[chosen,,drop=FALSE]
  adjacent <- split(c(ee[,2L],ee[,1L]), factor(c(ee[,1L],ee[,2L]), levels=seq_len(m)))
  adjacent <- lapply(adjacent, sort)
  order <- integer(m); order[1L] <- 1L; parent <- integer(m); depth <- integer(m)
  seen <- logical(m); seen[1L] <- TRUE; tail <- 1L
  for (head in seq_len(m)) {
    a <- order[head]; v <- adjacent[[a]]; v <- v[!seen[v]]
    if (length(v)) {
      seen[v] <- TRUE; parent[v] <- a; depth[v] <- depth[a]+1L
      order[tail+seq_along(v)] <- v; tail <- tail+length(v)
    }
  }
  if (!all(seen)) stop("Tree traversal is incomplete")
  list(coords=coords, edges=e, distance=distance, priority=priority,
       chosen=chosen, parent=parent, order=order, depth=depth, degree=lengths(adjacent))
}

ip_validate_data <- function(d) {
  stopifnot(identical(dim(d$Y),c(21025L,200L)), all(is.finite(d$Y)),
    identical(as.integer(d$K),16L), identical(as.integer(d$L),6L), d$meta$sigma == 1,
    length(d$truth) == 21025L, all(d$truth %in% 0:16),
    sum(d$truth > 0L) == 10249L, sum(d$truth == 0L) == 10776L,
    identical(sort(unique(d$truth[d$truth > 0L])),1:16),
    identical(unname(d$coords[,1L]),rep(1:145,each=145)),
    identical(unname(d$coords[,2L]),rep(1:145,times=145)),
    abs(mean(d$Y)) < 1e-10, abs(stats::sd(as.vector(d$Y))-1) < 1e-10)
  rt <- ip_tree_from_parent(d$row_parent, d$row_tree$order)
  ct <- ip_tree_from_parent(d$col_parent, d$col_tree$order)
  stopifnot(rt$root == 1L, ct$root == 1L, nrow(rt$edges) == 21024L,
    identical(d$col_parent,c(0L,1:199)), identical(ct$order,1:200),
    identical(as.integer(d$pixels$node),1:21025),
    identical(as.integer(d$pixels$reference_label),d$truth),
    identical(as.integer(d$pixels$matlab_linear_index),d$coords[,1L]+(d$coords[,2L]-1L)*145L),
    identical(as.integer(d$bands$retained_band),1:200),
    identical(as.integer(d$bands$parent),d$col_parent),
    identical(d$row_tree$parent,d$row_parent), identical(d$col_tree$parent,d$col_parent))
  e <- rt$edges
  stopifnot(all(rowSums(abs(d$coords[e[,1L],]-d$coords[e[,2L],])) == 1L),
    !anyDuplicated(data.frame(u=pmin(e[,1L],e[,2L]),v=pmax(e[,1L],e[,2L]))))
  invisible(TRUE)
}

ip_read_prepared <- function(project_dir, output_dir="prepared") {
  path <- file.path(ip_prepared_path(project_dir,output_dir),"data.rds")
  if (!file.exists(path)) stop("Missing prepared data: ",path,". Run Rscript run.R indian-pines prepare.")
  d <- readRDS(path); ip_validate_data(d); d
}

ip_save_prepared <- function(d, out, candidates) {
  ip_validate_data(d); dir.create(out,recursive=TRUE,showWarnings=FALSE)
  saveRDS(d,file.path(out,"data.rds"),compress="gzip",version=2L)
  ip_write_csv(d$pixels,file.path(out,"pixels.csv.gz"))
  ip_write_csv(d$bands,file.path(out,"bands.csv"))
  ip_write_csv(data.frame(node=1:21025,parent=d$row_parent,depth=d$row_tree$depth,
    degree=d$row_tree$degree),file.path(out,"row_tree.csv.gz"))
  ip_write_csv(data.frame(position=1:21025,node=d$row_tree$order),file.path(out,"row_traversal.csv.gz"))
  ip_write_csv(data.frame(parent=1:199,child=2:200),file.path(out,"column_chain.csv"))
  ip_write_csv(candidates,file.path(out,"spatial_candidates.csv.gz"))
  ip_write_csv(data.frame(reference_label=0:16,class_name=c("Unannotated",d$class_names),
    pixels=as.integer(table(factor(d$truth,levels=0:16)))),file.path(out,"class_counts.csv"))
  scalar_meta <- d$meta[vapply(d$meta,function(x)length(x)==1L,logical(1))]
  values <- vapply(scalar_meta,function(x) if(is.numeric(x)) format(x,digits=17,scientific=FALSE,trim=TRUE) else as.character(x),character(1))
  ip_write_csv(data.frame(key=names(scalar_meta),value=values),file.path(out,"metadata.csv"))
  if (!requireNamespace("digest",quietly=TRUE)) stop("Install digest to write checksums")
  files <- setdiff(list.files(out,full.names=TRUE),file.path(out,"checksums.csv"))
  ip_write_csv(data.frame(file=basename(files),sha256=vapply(files,function(f)
    digest::digest(file=f,algo="sha256"),character(1))),file.path(out,"checksums.csv"))
  invisible(d)
}

ip_raw_inputs <- function(raw_dir, fetch) {
  records <- read.csv(file.path(raw_dir, "provenance.csv"), stringsAsFactors = FALSE)
  files <- c("Indian_pines_corrected.mat", "Indian_pines_gt.mat")
  if (!setequal(records$file, files) || anyDuplicated(records$file))
    stop("The Indian Pines provenance table must list each MAT file once.")
  records <- records[match(files, records$file), , drop = FALSE]
  for (i in seq_len(nrow(records))) {
    destination <- file.path(raw_dir, records$file[i])
    checksum <- records$sha256[i]
    if (file.exists(destination)) {
      if (digest::digest(file = destination, algo = "sha256") != checksum) {
        stop("Existing input differs from the recorded Indian Pines file: ", destination)
      }
      next
    }
    if (!fetch) stop("Missing raw Indian Pines file: ", destination)
    staged <- tempfile(tmpdir = raw_dir)
    sources <- c(records$official_url[i], records$verified_mirror_snapshot[i])
    for (url in sources) {
      outcome <- tryCatch(
        download.file(url, staged, mode = "wb", quiet = TRUE),
        error = function(e) 1L
      )
      if (isTRUE(outcome == 0L) && file.exists(staged) &&
          digest::digest(file = staged, algo = "sha256") == checksum) break
      unlink(staged)
    }
    if (!file.exists(staged)) {
      stop("Download failed for ", records$file[i],
           ". Place the file listed in data/raw/provenance.csv in data/raw/ and retry.")
    }
    if (!file.rename(staged, destination)) {
      unlink(staged)
      stop("Could not save ", destination)
    }
  }
  records
}

ip_prepare_data <- function(project_dir, output_dir="prepared", force=FALSE, fetch=FALSE) {
  out <- ip_prepared_path(project_dir,output_dir)
  cached <- file.exists(file.path(out,"data.rds")) && !force
  if (cached && !fetch) return(invisible(ip_read_prepared(project_dir,output_dir)))
  if (!requireNamespace("digest",quietly=TRUE) || !requireNamespace("R.matlab",quietly=TRUE))
    stop("Run Rscript install.R indian-pines to install digest and R.matlab.")
  rawdir <- file.path(project_dir,"data","raw")
  inputs <- ip_raw_inputs(rawdir, fetch)
  if (cached) return(invisible(ip_read_prepared(project_dir,output_dir)))
  files <- inputs$file
  expected <- inputs$sha256
  cube <- R.matlab::readMat(file.path(rawdir,files[1L]),fixNames=FALSE)[["indian_pines_corrected"]]
  gt <- R.matlab::readMat(file.path(rawdir,files[2L]),fixNames=FALSE)[["indian_pines_gt"]]
  stopifnot(identical(dim(cube),c(145L,145L,200L)),identical(dim(gt),c(145L,145L)),all(is.finite(cube)))
  raw <- matrix(as.double(aperm(cube,c(2L,1L,3L))),nrow=21025L,ncol=200L)
  center <- mean(raw); scale <- stats::sd(as.vector(raw))
  stopifnot(is.finite(scale),scale>0)
  tr <- ip_spatial_mst(); coords <- tr$coords; truth <- as.integer(t(gt))
  px <- data.frame(node=1:21025,image_row=coords[,1L],image_col=coords[,2L],
    matlab_linear_index=coords[,1L]+(coords[,2L]-1L)*145L,reference_label=truth)
  bd <- data.frame(retained_band=1:200,original_band_index=setdiff(1:220,c(104:108,150:163,220L)),
    wavelength_nm=NA_real_,parent=c(0L,1:199))
  ee <- tr$edges[tr$chosen,,drop=FALSE]
  meta <- list(format_version=1L,dataset="IndianPines",m=21025L,n=200L,height=145L,width=145L,
    K=16L,L=6L,center=center,scale=scale,sigma=1,tree_seed=20261105L,root=1L,
    labeled_pixels=sum(truth>0L),unlabeled_pixels=sum(truth==0L),excluded_nonfinite_pixels=0L,
    excluded_padded_pixels=0L,all_zero_spectra=sum(rowSums(raw!=0)==0L),individual_zero_entries=sum(raw==0),
    raw_min=min(raw),raw_max=max(raw),validity_rule="all 21025 original pixels; labels do not select pixels",
    row_order="lexicographic (image_row,image_col), both 1-based",root_parent=0L,
    tree_priority_algorithm="Park-Miller 48271 modulo 2147483647; reverse Fisher-Yates; priority vector saved",
    tree_edges=21024L,tree_candidates=nrow(tr$edges),
    tree_horizontal_edges=sum(coords[ee[,1L],1L]==coords[ee[,2L],1L]),
    tree_vertical_edges=sum(coords[ee[,1L],2L]==coords[ee[,2L],2L]),tree_bridge_edges=0L,
    tree_max_depth=max(tr$depth),original_band_index_provenance="standard corrected convention: 1:220 excluding 104:108,150:163,220; not encoded in MAT",
    raw_cube=files[1L],raw_cube_sha256=expected[1L],raw_truth=files[2L],raw_truth_sha256=expected[2L])
  d <- list(dataset="IndianPines",Y=(raw-center)/scale,truth=truth,coords=coords,K=16L,L=6L,
    row_parent=tr$parent,col_parent=bd$parent,
    row_tree=ip_tree_from_parent(tr$parent,tr$order,tr$depth,tr$degree),
    col_tree=ip_tree_from_parent(bd$parent),pixels=px,bands=bd,meta=meta,
    class_names=ip_class_names(),dims=c(145L,145L,200L))
  selected <- integer(nrow(tr$edges)); selected[tr$chosen] <- 1L
  candidates <- data.frame(edge_id=seq_len(nrow(tr$edges)),u=tr$edges[,1L],v=tr$edges[,2L],
    distance=tr$distance,priority=tr$priority,bridge=0L,selected=selected)
  ip_save_prepared(d,out,candidates)
}
