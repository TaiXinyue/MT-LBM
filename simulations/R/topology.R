# A rooted directed tree with edges parent -> child. Original row indices are retained.
root_tree <- function(edges,m,root=1L,coords=NULL) {
  edges <- matrix(as.integer(edges),ncol=2)
  if(nrow(edges)!=m-1L || root<1 || root>m || any(edges<1 | edges>m)) stop('Invalid tree dimensions.')
  adj <- vector('list',m)
  if(nrow(edges)) for(k in seq_len(nrow(edges))) {
    a<-edges[k,1]; b<-edges[k,2]; if(a==b) stop('Self edge.')
    adj[[a]]<-c(adj[[a]],b); adj[[b]]<-c(adj[[b]],a)
  }
  parent<-integer(m); seen<-rep(FALSE,m); seen[root]<-TRUE
  order<-integer(m); order[1]<-root; head<-1L; tail<-1L
  while(head<=tail) {
    v<-order[head]; head<-head+1L
    for(u in sort(adj[[v]])) if(!seen[u]) {
      parent[u]<-v; seen[u]<-TRUE; tail<-tail+1L; order[tail]<-u
    }
  }
  if(!all(seen)) stop('Tree is not connected.')
  children<-lapply(seq_len(m),function(i) which(parent==i))
  # Iterative deterministic DFS avoids recursion limits for long paths.
  stack<-root; dfs<-integer(m); at<-0L
  while(length(stack)) {v<-stack[length(stack)]; stack<-stack[-length(stack)]
    at<-at+1L; dfs[at]<-v; stack<-c(stack,rev(children[[v]]))}
  child<-order[-1L]
  list(m=m,root=as.integer(root),parent=parent,children=children,order=order,dfs=dfs,
       edges=cbind(parent=parent[child],child=child),coords=coords)
}
path_tree <- function(m,order=seq_len(m)) {
  if(!identical(sort(as.integer(order)),seq_len(m))) stop('Invalid path order.')
  e<-if(m>1) cbind(head(order,-1),tail(order,-1)) else matrix(integer(),0,2)
  root_tree(e,m,order[1])
}
# Prim's algorithm uses ascending vertex indices to break ties. The caller
# supplies one row of distances at a time and chooses the root separately.
prim_edges <- function(n, distances_from) {
  used <- rep(FALSE, n)
  cost <- rep(Inf, n)
  parent <- integer(n)
  cost[1L] <- 0
  for (step in seq_len(n)) {
    v <- which.min(replace(cost, used, Inf))
    used[v] <- TRUE
    distances <- distances_from(v)
    improve <- !used & distances < cost
    cost[improve] <- distances[improve]
    parent[improve] <- v
  }
  children <- seq_len(n)[-1L]
  unname(cbind(parent[children], children))
}
make_tree <- function(m,type='balanced',coords=NULL) {
  if(type=='path') return(path_tree(m))
  if(type=='balanced') return(root_tree(if(m>1)cbind((2:m)%/%2,2:m) else matrix(integer(),0,2),m,1L))
  if(type!='mst') stop('Unknown topology: ',type)
  if(is.null(coords)) coords<-matrix(runif(2*m),m,2)
  if(m==1) return(root_tree(matrix(integer(),0,2),1,1,coords))
  e <- prim_edges(m, function(v) rowSums(sweep(coords, 2, coords[v,], '-')^2))
  degree <- tabulate(as.vector(e), nbins=m)
  root_tree(e,m,which.max(degree),coords)
}
edge_keys <- function(e,directed=FALSE) {
  if(!nrow(e)) return(character())
  if(directed) paste(e[,1],e[,2],sep=':') else paste(pmin(e[,1],e[,2]),pmax(e[,1],e[,2]),sep=':')
}
same_tree <- function(a,b) identical(a$root,b$root) && identical(sort(edge_keys(a$edges,TRUE)),sort(edge_keys(b$edges,TRUE)))
perturb_tree <- function(tree,delta) {
  if(delta<0 || delta>1) stop('delta must be in [0,1].')
  m<-tree$m; e<-tree$edges; k<-as.integer(round(delta*nrow(e)))
  if(k==0) return(list(tree=tree,delta_actual=0))
  keep<-e[-sample.int(nrow(e),k),,drop=FALSE]
  component<-seq_len(m)
  union_edge<-function(a,b) {old<-component[b]; component[component==old]<<-component[a]}
  if(nrow(keep)) for(i in seq_len(nrow(keep))) union_edge(keep[i,1],keep[i,2])
  forbidden<-edge_keys(e)
  # Randomized list of nontrue edges connecting the current forest.
  candidate<-which(outer(seq_len(m),seq_len(m),'<'),arr.ind=TRUE)
  candidate<-candidate[!edge_keys(candidate)%in%forbidden,,drop=FALSE]
  if(nrow(candidate)) candidate<-candidate[sample.int(nrow(candidate)),,drop=FALSE]
  for(i in seq_len(nrow(candidate))) {
    a<-candidate[i,1]; b<-candidate[i,2]
    if(component[a]!=component[b]) {keep<-rbind(keep,c(a,b));union_edge(a,b)}
    if(nrow(keep)==m-1L) break
  }
  if(nrow(keep)!=m-1L) stop('Requested exact edge corruption is infeasible for this tree.')
  list(tree=root_tree(keep,m,tree$root,tree$coords),delta_actual=1-sum(edge_keys(keep)%in%forbidden)/(m-1))
}
