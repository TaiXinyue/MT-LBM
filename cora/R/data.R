read_mtx <- function(path) {con<-gzfile(path,'rb');on.exit(close(con));as(Matrix::readMM(con),'CsparseMatrix')}
root_tree <- function(edges,m,root) {
  edges<-as.matrix(edges);storage.mode(edges)<-'integer'
  if(nrow(edges)!=m-1L||ncol(edges)!=2L||any(edges<1|edges>m))stop('Invalid tree size')
  if(anyDuplicated(edges[,2])||root%in%edges[,2])stop('Invalid rooted tree')
  children<-lapply(split(edges[,2],factor(edges[,1],levels=seq_len(m))),sort)
  parent<-integer(m);parent[edges[,2]]<-edges[,1]
  order<-integer(m);order[1]<-root;head<-1L;tail<-1L
  while(head<=tail){v<-order[head];head<-head+1L;k<-children[[v]]
    if(length(k)){order[tail+seq_along(k)]<-k;tail<-tail+length(k)}}
  if(tail!=m||anyDuplicated(order))stop('Disconnected or cyclic tree')
  child<-order[-1L]
  list(m=m,root=as.integer(root),order=order,parent=parent,children=children,edges=cbind(parent[child],child))
}

read_cora_graph_data <- function(path) {
  Y <- read_mtx(file.path(path, "Y.mtx.gz"))
  adjacency <- read_mtx(file.path(path, "adjacency.mtx.gz"))
  rows <- read.csv(file.path(path, "rows.csv"))
  cols <- read.csv(file.path(path, "columns.csv"))
  if (nrow(rows) != nrow(Y) || nrow(cols) != ncol(Y) ||
      !identical(dim(adjacency), c(nrow(Y), nrow(Y))))
    stop("Cora graph and document-term matrix dimensions differ.")
  edges_x <- read.csv(file.path(path, "row_tree.csv"))
  edges_z <- read.csv(file.path(path, "col_tree.csv"))
  metadata <- read.csv(file.path(path, "metadata.csv"), stringsAsFactors = FALSE)
  meta <- as.list(setNames(metadata$value, metadata$key))
  list(Y = Y, A = adjacency, rows = rows, cols = cols,
       row_tree = root_tree(edges_x[, 1:2], nrow(Y), as.integer(meta$row_root)),
       col_tree = root_tree(edges_z[, 1:2], ncol(Y), as.integer(meta$col_root)),
       row_edges = edges_x, col_edges = edges_z, path = path, meta = meta)
}

load_dataset <- function(name, min_df, cfg, verify = TRUE) {
  path <- file.path(resolve_path(cfg$data_dir), name, paste0("df_", min_df))
  checks <- read.csv(file.path(path, "checksums.csv"), stringsAsFactors = FALSE)
  if (verify) {
    actual <- unname(tools::md5sum(file.path(path, checks$file)))
    if (anyNA(actual) || !identical(actual, checks$md5)) stop("Checksum mismatch: ", path)
  }
  data <- read_cora_graph_data(path)
  data$H <- read_mtx(file.path(path, "graph_smooth_features.mtx.gz"))
  if (data$meta$family != "bernoulli" || any(!data$Y@x %in% c(0, 1)))
    stop("Cora requires binary observations.")
  if (!identical(dim(data$Y), dim(data$H)) ||
      any(Matrix::rowSums(data$Y) == 0) || any(Matrix::colSums(data$Y) == 0))
    stop("Invalid Cora initialization features.")
  c(data, list(name = name, min_df = min_df, family = "bernoulli", scale = 1,
               signature = object_id(checks)))
}

# The masked study derives its input features independently from observed entries.
sh_load_data <- function(root, cfg) {
  path <- file.path(resolve_path(cfg$data_dir, root), "Cora", "df_1")
  files <- c("Y.mtx.gz", "adjacency.mtx.gz", "row_tree.csv", "col_tree.csv",
             "metadata.csv", "rows.csv", "columns.csv")
  checks <- read.csv(file.path(path, "checksums.csv"), stringsAsFactors = FALSE)
  expected <- checks$md5[match(files, checks$file)]
  actual <- unname(tools::md5sum(file.path(path, files)))
  if (anyNA(expected) || anyNA(actual) || !identical(tolower(expected), tolower(actual)))
    stop("Cora input checksum mismatch.")
  data <- read_cora_graph_data(path)
  if (!identical(dim(data$Y), c(2708L, 1432L)) || any(!data$Y@x %in% c(0, 1)))
    stop("Cora SHARP requires the original binary 2708 x 1432 matrix.")
  c(data, list(checks = data.frame(file = files, md5 = actual),
               signature = object_id(list(files, actual))))
}
