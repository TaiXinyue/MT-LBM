elapsed <- function()unname(proc.time()[['elapsed']])
one_hot <- function(z,K){a<-matrix(0,length(z),K);a[cbind(seq_along(z),z)]<-1;a}
xlogx <- function(x){z<-numeric(length(x));k<-x>0;z[k]<-x[k]*log(x[k]);dim(z)<-dim(x);z}
with_seed <- function(seed,expr) {
  had<-exists('.Random.seed',.GlobalEnv,inherits=FALSE)
  if(had)old<-get('.Random.seed',.GlobalEnv)
  on.exit(if(had)assign('.Random.seed',old,.GlobalEnv)else if(exists('.Random.seed',.GlobalEnv,inherits=FALSE))rm('.Random.seed',envir=.GlobalEnv))
  set.seed(seed);force(expr)
}
seed_key <- function(base,...) {
  h<-as.double(base%%2147483646)
  for(b in as.integer(charToRaw(paste(...,collapse='|'))))h<-(h*131+b)%%2147483646
  as.integer(h+1)
}
object_id <- function(x){p<-tempfile();on.exit(unlink(p));saveRDS(x,p,version=2,compress=FALSE);unname(tools::md5sum(p))}
atomic_rds <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile('.write_',dirname(path));bak<-paste0(path,'.bak')
  on.exit(unlink(tmp));saveRDS(x,tmp,version=2)
  if(file.exists(path)) {
    if(file.exists(bak))unlink(bak)
    if(!file.rename(path,bak))stop('Cannot back up ',path)
  }
  if(!file.rename(tmp,path)){if(file.exists(bak))file.rename(bak,path);stop('Cannot save ',path)}
  if(file.exists(bak))unlink(bak)
}
read_checkpoint <- function(path) {
  if(!file.exists(path)&&file.exists(paste0(path,'.bak')))file.rename(paste0(path,'.bak'),path)
  if(file.exists(path))readRDS(path)else NULL
}
capture_task <- function(expr) {
  warnings<-character();tick<-elapsed()
  ans<-tryCatch(withCallingHandlers(force(expr),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
  list(value=if(inherits(ans,'error'))NULL else ans,error=if(inherits(ans,'error'))conditionMessage(ans)else '',
    warnings=paste(unique(warnings),collapse=' | '),seconds=elapsed()-tick)
}
bind_rows <- function(xs) {
  xs<-Filter(function(x)!is.null(x)&&nrow(x)>0,xs);if(!length(xs))return(data.frame())
  keys<-unique(unlist(lapply(xs,names)))
  do.call(rbind,lapply(xs,function(x){for(k in setdiff(keys,names(x)))x[[k]]<-NA;x[,keys,drop=FALSE]}))
}
write_csv <- function(x,path){dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);write.csv(x,path,row.names=FALSE,na='NA')}
resolve_path <- function(path,base=PROJECT_DIR)if(grepl('^(/|[A-Za-z]:[/\\\\])',path))path else file.path(base,path)

# Reused phase-1 row-label evaluation (GPL-3).
ari <- function(a,b) {
  tab<-table(a,b);n<-sum(tab);c2<-function(x)x*(x-1)/2
  if(n<2)return(NA_real_)
  s<-sum(c2(tab));r<-sum(c2(rowSums(tab)));c<-sum(c2(colSums(tab)));e<-r*c/c2(n);den<-(r+c)/2-e
  if(abs(den)<1e-14)return(if(identical(outer(a,a,'=='),outer(b,b,'==')))1 else 0)
  (s-e)/den
}
nmi <- function(a,b) {
  tab<-table(a,b);p<-tab/sum(tab);pr<-rowSums(p);pc<-colSums(p);ok<-p>0
  I<-sum(p[ok]*log(p[ok]/outer(pr,pc)[ok]));h<--sum(xlogx(pr))-sum(xlogx(pc))
  if(h<1e-14)return(1);2*I/h
}
match_labels <- function(z,ref) {
  zz<-sort(unique(z));rr<-sort(unique(ref));tab<-table(factor(z,zz),factor(ref,rr));n<-max(dim(tab))
  A<-matrix(0,n,n);A[seq_along(zz),seq_along(rr)]<-tab
  perm<-as.integer(clue::solve_LSAP(A,maximum=TRUE))[seq_along(zz)]
  # Extra unmatched predicted classes receive unique codes beyond all reference codes.
  values<-c(rr,seq.int(max(rr)+1,length.out=n-length(rr)))
  mapping<-values[perm];list(labels=mapping[match(z,zz)],mapping=data.frame(predicted=zz,aligned=mapping),matched=sum(A[cbind(seq_along(zz),perm)]))
}
external_metrics <- function(z,truth) {
  a<-match_labels(z,truth);lev<-sort(unique(truth));p<-a$labels
  recall<-vapply(lev,function(k)mean(p[truth==k]==k),0.)
  f1<-vapply(lev,function(k){tp<-sum(p==k&truth==k);den<-sum(p==k)+sum(truth==k);if(den==0)0 else 2*tp/den},0.)
  c(ARI_row=ari(z,truth),NMI_arithmetic=nmi(z,truth),ACC=a$matched/length(z),AA=mean(recall),macro_F1=mean(f1))
}
