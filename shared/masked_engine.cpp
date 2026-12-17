// Derived from dwLBM 0.1.1 src/engine.cpp; original License: GPL (>= 2).
// Observed-entry extension used by the Cora and Indian Pines SHARP analyses.
// The study adapters supply the held-out indices, initial memberships and trees.
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#define DW_LOGDOMAIN 1
// Masked likelihood extension of dwLBM 0.1.1 stable core.
// Tree priors, update schedule, stopping and terminal M-step are unchanged.
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp14)]]
using arma::mat; using arma::vec; using arma::rowvec;
using Rcpp::List; using Rcpp::Named;
namespace {
const double NI = -std::numeric_limits<double>::infinity();
const bool stable = DW_LOGDOMAIN != 0;
double lse(const vec& x) {
  double a=NI;
  for(double v:x) {if(std::isnan(v)||v==INFINITY)Rcpp::stop("Invalid log weights");a=std::max(a,v);}
  if(a==NI)return NI;
  double s=0;for(double v:x)s+=std::exp(v-a);
  return a+std::log(s);
}
vec lnorm(const vec& x,bool empty=false) {
  double z=lse(x);if(z==NI){if(empty)return x;Rcpp::stop("No supported state in log normalization");}
  return x-z;
}
vec softmax(const vec& x) {
  double a=x.max();if(!std::isfinite(a))Rcpp::stop("No finite supported state");
  vec y=arma::exp(x-a);return y/arma::accu(y);
}
double ladd(double a,double b){if(a==NI)return b;if(b==NI)return a;return std::max(a,b)+std::log1p(std::exp(-std::abs(a-b)));}
vec logcols(const mat& x){vec r(x.n_cols);for(arma::uword k=0;k<x.n_cols;k++)r[k]=lse(x.col(k));return r;}
double wlog(const vec& w,const vec& lp){
  double s=0;for(arma::uword i=0;i<w.n_elem;i++){
    if(!std::isfinite(w[i])||w[i]<0)Rcpp::stop("Invalid expected weights");
    if(w[i]>0){if(std::isnan(lp[i])||lp[i]==INFINITY)Rcpp::stop("Invalid log probabilities");s+=w[i]*lp[i];}
  }return s;
}
double elog(const vec& lw,const vec& lp){
  double s=0;for(arma::uword i=0;i<lw.n_elem;i++){
    if(std::isnan(lw[i])||lw[i]==INFINITY)Rcpp::stop("Invalid log expected weights");
    if(lw[i]!=NI){
      if(std::isnan(lp[i])||lp[i]==INFINITY)Rcpp::stop("Invalid log probabilities");
      if(lp[i]==NI)return NI;
      if(lp[i]!=0)s+=std::copysign(std::exp(lw[i]+std::log(std::abs(lp[i]))),lp[i]);
    }
  }return s;
}
double support_log(const vec& w,const vec& lp,const vec& lw){
  bool under=false;for(arma::uword i=0;i<w.n_elem;i++){
    if(std::isfinite(lw[i])&&lp[i]==NI)return NI;
    if(w[i]==0&&std::isfinite(lw[i])&&std::isfinite(lp[i])&&lp[i]!=0)under=true;
  }return under?elog(lw,lp):wlog(w,lp);
}
double entropy(const mat& q){double s=0;for(double v:q)if(v>0)s-=v*std::log(v);return s;}
vec count_mle(vec x,const vec& old,double floor){
  int K=x.n_elem;if(!x.is_finite()||arma::any(x<0)||floor<0||floor*K>=1)Rcpp::stop("Invalid counts/lower bound");
  if(!arma::any(x>0))return old/arma::accu(old);
  x/=x.max();vec p(K);p.fill(floor);std::vector<bool> free(K,true);
  while(true){double den=0;int fixed=0;for(int k=0;k<K;k++)if(free[k])den+=x[k];else fixed++;
    if(den<=0)Rcpp::stop("Empty active set in constrained MLE");
    for(int k=0;k<K;k++)if(free[k])p[k]=(1-fixed*floor)*x[k]/den;
    bool any=false;for(int k=0;k<K;k++)if(free[k]&&p[k]<floor){free[k]=false;p[k]=floor;any=true;}
    if(!any)break;
  }return p/arma::accu(p);
}
vec log_count_mle(const vec& lc,const vec& old,double floor){
  int K=lc.n_elem;for(double v:lc)if(std::isnan(v)||v==INFINITY)Rcpp::stop("Invalid log counts");
  if(floor<0||floor*K>=1)Rcpp::stop("Invalid probability lower bound");
  if(lc.max()==NI)return lnorm(old);
  if(floor==0)return lnorm(lc);
  vec lp(K);lp.fill(std::log(floor));std::vector<bool> free(K,true);
  while(true){std::vector<arma::uword> idx;int fixed=0;for(int k=0;k<K;k++)if(free[k])idx.push_back(k);else fixed++;
    arma::uvec ix(idx);vec vals=std::log1p(-fixed*floor)+lnorm(lc.elem(ix));lp.elem(ix)=vals;
    bool any=false;for(int k=0;k<K;k++)if(free[k]&&lp[k]<std::log(floor)){free[k]=false;lp[k]=std::log(floor);any=true;}
    if(!any)break;
  }return lnorm(lp);
}
struct Tree {
  bool active=false;int n=0,root=0;std::vector<int> order,parent;
  std::vector<std::vector<int>> children;arma::uvec from,to;
  Tree(SEXP x,int size):n(size){
    if(Rf_isNull(x))return;active=true;List t(x);root=Rcpp::as<int>(t["root"])-1;
    Rcpp::IntegerVector o=t["order"],p=t["parent"];Rcpp::IntegerMatrix e=t["edges"];
    if(root<0||root>=n||o.size()!=n||p.size()!=n||e.ncol()!=2||e.nrow()!=n-1)Rcpp::stop("Invalid tree representation");
    children.resize(n);order.resize(n);parent.resize(n);from.set_size(n-1);to.set_size(n-1);
    for(int i=0;i<n;i++){order[i]=o[i]-1;parent[i]=p[i]-1;}
    for(int i=0;i<n-1;i++){from[i]=e(i,0)-1;to[i]=e(i,1)-1;children[from[i]].push_back(to[i]);}
  }
};
struct Factor {
  mat q,lq,counts,lc,s,W;double H=0;
};
Factor product(const mat& q,const Tree& t,const mat& lq){
  Factor f;f.q=q;f.lq=lq;f.H=stable?-elog(arma::vectorise(lq),arma::vectorise(lq)):entropy(q);
  if(t.active){
    f.counts=q.rows(t.from).t()*q.rows(t.to);f.lc=arma::log(f.counts);
    if(stable)for(arma::uword a=0;a<q.n_cols;a++)for(arma::uword b=0;b<q.n_cols;b++)if(f.counts(a,b)<1e-250){
      vec terms(t.from.n_elem);for(arma::uword e=0;e<t.from.n_elem;e++)terms[e]=lq(t.from[e],a)+lq(t.to[e],b);
      f.lc(a,b)=lse(terms);
    }
  }return f;
}
Factor mf_sweep(Factor f,const mat& scores,const Tree& t,const mat& lp,double kappa,const vec& mix){
  int K=f.q.n_cols;
  if(!t.active){
    for(int i=0;i<t.n;i++){vec a=scores.row(i).t()+mix;
      if(stable){f.lq.row(i)=lnorm(a).t();f.q.row(i)=arma::exp(f.lq.row(i));}
      else{f.q.row(i)=softmax(a).t();f.lq.row(i)=arma::log(f.q.row(i));}
    }
  }else{
    mat W=kappa*lp;
    for(int i:t.order){
      if((i&255)==0)Rcpp::checkUserInterrupt();vec a=scores.row(i).t();
      if(i!=t.root){int p=t.parent[i];for(int k=0;k<K;k++)a[k]+=stable?support_log(f.q.row(p).t(),W.col(k),f.lq.row(p).t()):wlog(f.q.row(p).t(),W.col(k));}
      const auto& kids=t.children[i];
      if(!kids.empty()){
        vec z(K,arma::fill::zeros);for(int v:kids)z+=f.q.row(v).t();vec lz=arma::log(z);
        if(stable&&(arma::any(z==0)||arma::any(arma::vectorise(W)==NI))){
          for(int k=0;k<K;k++){vec v(kids.size());for(size_t j=0;j<kids.size();j++)v[j]=f.lq(kids[j],k);lz[k]=lse(v);}
        }
        for(int k=0;k<K;k++)a[k]+=stable?support_log(z,W.row(k).t(),lz):wlog(z,W.row(k).t());
      }
      if(stable){f.lq.row(i)=lnorm(a).t();f.q.row(i)=arma::exp(f.lq.row(i));}
      else{f.q.row(i)=softmax(a).t();f.lq.row(i)=arma::log(f.q.row(i));}
    }
  }return product(f.q,t,f.lq);
}
Factor structured(const mat& scores,const mat& lp,const Tree& t,double kappa){
  int n=t.n,K=scores.n_cols;
  for(double v:scores)if(std::isnan(v)||v==INFINITY||(!stable&&!std::isfinite(v)))Rcpp::stop("Invalid tree inputs");
  for(int k=0;k<K;k++)if(std::abs(lse(lp.row(k).t()))>1e-8)Rcpp::stop("Transition rows must sum to one");
  Factor f;f.s=scores;f.W=kappa*lp;
  for(int i=0;i<n;i++){double a=scores.row(i).max();if(!std::isfinite(a))Rcpp::stop("Tree factor has no supported configuration");f.s.row(i)-=a;}
  mat b(n,K,arma::fill::zeros),msg(n,K,arma::fill::zeros);
  for(auto it=t.order.rbegin();it!=t.order.rend();++it){
    int v=*it;if((v&255)==0)Rcpp::checkUserInterrupt();rowvec bv=f.s.row(v);for(int c:t.children[v])bv+=msg.row(c);
    double z=bv.max();if(!std::isfinite(z))Rcpp::stop("Tree factor has no supported configuration");b.row(v)=bv-z;
    if(v!=t.root){vec a(K);for(int k=0;k<K;k++)a[k]=lse((f.W.row(k)+b.row(v)).t());
      z=a.max();if(!std::isfinite(z))Rcpp::stop("Tree message has no supported state");msg.row(v)=(a-z).t();}
  }
  f.q.zeros(n,K);f.lq.set_size(n,K);f.lq.fill(NI);f.counts.zeros(K,K);f.lc.set_size(K,K);f.lc.fill(NI);
  if(stable){f.lq.row(t.root)=lnorm(b.row(t.root).t()).t();f.q.row(t.root)=arma::exp(f.lq.row(t.root));f.H=-elog(f.lq.row(t.root).t(),f.lq.row(t.root).t());}
  else{f.q.row(t.root)=softmax(b.row(t.root).t()).t();f.lq.row(t.root)=arma::log(f.q.row(t.root));f.H=entropy(f.q.row(t.root));}
  for(arma::uword e=0;e<t.from.n_elem;e++){
    int u=t.from[e],v=t.to[e];mat pair(K,K),lcond(K,K);
    if(stable){
      for(int k=0;k<K;k++){lcond.row(k)=lnorm((f.W.row(k)+b.row(v)).t(),true).t();
        if(lcond.row(k).max()==NI&&std::isfinite(f.lq(u,k)))Rcpp::stop("Positive parent mass has no supported child state");}
      mat lpair=lcond;lpair.each_col()+=f.lq.row(u).t();f.lq.row(v)=logcols(lpair).t();f.q.row(v)=arma::exp(f.lq.row(v));
      for(arma::uword j=0;j<f.lc.n_elem;j++)f.lc[j]=ladd(f.lc[j],lpair[j]);
      f.H-=elog(arma::vectorise(lpair),arma::vectorise(lcond));
    }else{
      mat cond(K,K);for(int k=0;k<K;k++)cond.row(k)=softmax((f.W.row(k)+b.row(v)).t()).t();
      pair=cond;pair.each_col()%=f.q.row(u).t();f.q.row(v)=arma::sum(pair,0);f.lq.row(v)=arma::log(f.q.row(v));f.counts+=pair;
      f.H-=wlog(arma::vectorise(pair),arma::vectorise(arma::log(cond)));
    }
  }
  if(stable)f.counts=arma::exp(f.lc);else f.lc=arma::log(f.counts);
  return f;
}
Rcpp::IntegerVector marginal(const mat& q){Rcpp::IntegerVector z(q.n_rows);for(arma::uword i=0;i<q.n_rows;i++)z[i]=q.row(i).index_max()+1;return z;}
Rcpp::IntegerVector tree_map(const Factor& f,const Tree& t){
  mat b=f.s;arma::Mat<int> back(t.n,f.q.n_cols,arma::fill::zeros);int K=f.q.n_cols;
  for(auto it=t.order.rbegin();it!=t.order.rend();++it){int v=*it;b.row(v)-=b.row(v).max();
    if(v!=t.root)for(int k=0;k<K;k++){rowvec a=f.W.row(k)+b.row(v);int j=a.index_max();back(v,k)=j;b(t.parent[v],k)+=a[j];}
  }
  Rcpp::IntegerVector z(t.n);z[t.root]=b.row(t.root).index_max()+1;
  for(size_t i=1;i<t.order.size();i++){int v=t.order[i];z[v]=back(v,z[t.parent[v]]-1)+1;}return z;
}
struct Data {
  bool sparse,masked;mat dense;arma::sp_mat sp,missing;int m,n;
  double total,sumsq,nobs,constant=0;std::string family;
  Data(SEXP y,bool sparse_,std::string family_,const Rcpp::IntegerMatrix& holdout)
      :sparse(sparse_),masked(holdout.nrow()>0),family(family_){
    // Rcpp's sparse conversion owns its storage; dense is copied before editing.
    if(sparse){sp=Rcpp::as<arma::sp_mat>(y);m=sp.n_rows;n=sp.n_cols;}
    else{dense=Rcpp::as<mat>(y);m=dense.n_rows;n=dense.n_cols;}
    if (family != "gaussian" && family != "bernoulli" && family != "poisson")
      Rcpp::stop("Unsupported observed-entry emission family");
    if(holdout.ncol()!=2)Rcpp::stop("holdout must have two columns");
    if(masked){
      arma::umat loc(2,holdout.nrow());arma::vec val(holdout.nrow(),arma::fill::ones);
      arma::uvec nr(m,arma::fill::zeros),nc(n,arma::fill::zeros);
      for(int h=0;h<holdout.nrow();h++){
        int i=holdout(h,0)-1,j=holdout(h,1)-1;
        if(i<0||i>=m||j<0||j>=n)Rcpp::stop("Invalid holdout indices");
        loc(0,h)=i;loc(1,h)=j;nr[i]++;nc[j]++;
      }
      missing=arma::sp_mat(loc,val,m,n,true,true);
      if(missing.n_nonzero!=arma::uword(holdout.nrow()))Rcpp::stop("Duplicate holdout indices");
      if(arma::any(nr>=arma::uword(n))||arma::any(nc>=arma::uword(m)))
        Rcpp::stop("Every row and column must retain at least one observed entry");
      if(sparse){
        // Rebuild from retained nonzeros. Assigning zero through a sparse iterator
        // can invalidate it and skip a later held-out entry (including held-out NA).
        arma::umat kept_loc(2,sp.n_nonzero);arma::vec kept_value(sp.n_nonzero);
        arma::uword used=0;
        for(auto it=sp.begin();it!=sp.end();++it)if(missing(it.row(),it.col())==0){
          kept_loc(0,used)=it.row();kept_loc(1,used)=it.col();kept_value[used]=*it;++used;
        }
        if(used==0)sp=arma::sp_mat(m,n);
        else sp=arma::sp_mat(kept_loc.head_cols(used),kept_value.head(used),m,n,true,true);
      }else for(int h=0;h<holdout.nrow();h++)dense(loc(0,h),loc(1,h))=0;
    }
    auto validate=[&](double value){
      if(!std::isfinite(value))Rcpp::stop("Observed entries must be finite; NA is allowed only at held-out indices");
      if(family=="bernoulli"&&value!=0&&value!=1)Rcpp::stop("Observed Bernoulli entries must be zero or one");
      if(family=="poisson"&&(value<0||value!=std::floor(value)))Rcpp::stop("Observed Poisson entries must be nonnegative integer counts");
    };
    if(sparse){
      for(auto it=sp.begin();it!=sp.end();++it)validate(*it);
      total=arma::accu(sp);sumsq=arma::accu(arma::square(sp));
    }else{
      for(double value:dense)validate(value);
      total=arma::accu(dense);sumsq=arma::accu(arma::square(dense));
    }
    nobs=double(m)*n-holdout.nrow();
    if(nobs<=0)Rcpp::stop("No observed entries");
    // Held-out observations contribute neither likelihood nor factorial constants.
    if(family=="poisson"){
      if(sparse){for(auto it=sp.begin();it!=sp.end();++it)constant-=std::lgamma(*it+1);}
      else for(double value:dense)constant-=std::lgamma(value+1);
    }
  }
  mat right(const mat& q)const{if(sparse)return mat(sp*q);return dense*q;}
  mat left(const mat& q)const{if(sparse)return mat(sp.t()*q);return dense.t()*q;}
  mat observed_right(const mat& q)const{
    mat a(m,q.n_cols);a.each_row()=arma::sum(q,0);
    if(masked)a-=missing*q;
    return arma::clamp(a,0,std::numeric_limits<double>::infinity());
  }
  mat observed_left(const mat& q)const{
    mat a(n,q.n_cols);a.each_row()=arma::sum(q,0);
    if(masked)a-=missing.t()*q;
    return arma::clamp(a,0,std::numeric_limits<double>::infinity());
  }
};
struct Stats{mat U,D;};
Stats stats(const Data& d,const mat& tau,const mat& eta){
  mat D=d.masked?mat(tau.t()*d.observed_right(eta)):mat(arma::sum(tau,0).t()*arma::sum(eta,0));
  return Stats{tau.t()*d.right(eta),D};
}
struct Theta{mat mu,A,C,lA,lC;vec pi,omega,lpi,lomega;double sigma;};
struct Control{
  int max_iter,min_iter,patience,progress;bool early,estimate;double tol,ntol,floor,kx,kz,sl,su,bl,bu,pl,pu;
  Control(const List& x){
    max_iter=Rcpp::as<int>(x["max_iter"]);min_iter=Rcpp::as<int>(x["min_iter"]);patience=Rcpp::as<int>(x["patience"]);progress=Rcpp::as<int>(x["progress_every"]);
    early=Rcpp::as<bool>(x["early_stop"]);estimate=Rcpp::as<std::string>(x["sigma_mode"])=="estimated";
    tol=Rcpp::as<double>(x["tol"]);ntol=Rcpp::as<double>(x["numerical_tol"]);floor=Rcpp::as<double>(x["prob_floor"]);
    kx=Rcpp::as<double>(x["kappa_X"]);kz=Rcpp::as<double>(x["kappa_Z"]);sl=Rcpp::as<double>(x["sigma_lower"]);su=Rcpp::as<double>(x["sigma_upper"]);
    List bounds=x["mean_bounds"];Rcpp::NumericVector b=bounds["bernoulli"],p=bounds["poisson"];
    bl=b[0];bu=b[1];pl=p[0];pu=p[1];
  }
};
double sse(const Data& d,const Stats& st,const mat& mu){
  double a=d.sumsq-2*arma::accu(st.U%mu)+arma::accu(st.D%arma::square(mu));
  if(!std::isfinite(a)||a< -1e-9*(1+d.sumsq))Rcpp::stop("Invalid expected residual SSE");return std::max(0.0,a);
}
mat log1minus(const mat& x){mat out=x;out.transform([](double v){return std::log1p(-v);});return out;}
double emission(const Data& d,const Stats& st,const Theta& t){
  if(d.family=="bernoulli")return arma::accu(st.U%arma::log(t.mu)+(st.D-st.U)%log1minus(t.mu));
  if(d.family=="poisson")return arma::accu(st.U%arma::log(t.mu)-st.D%t.mu)+d.constant;
  return -d.nobs*(std::log(t.sigma)+.5*std::log(2*arma::datum::pi))-sse(d,st,t.mu)/(2*t.sigma*t.sigma);
}
double prior(const Factor& f,const Tree& tree,const mat& lp,const vec& mix,double kappa){
  if(!tree.active)return stable?elog(logcols(f.lq),mix):wlog(arma::sum(f.q,0).t(),mix);
  double v=stable?elog(arma::vectorise(f.lc),arma::vectorise(lp)):wlog(arma::vectorise(f.counts),arma::vectorise(lp));
  return kappa*(-std::log(double(f.q.n_cols))+v);
}
vec parts(const Data& d,const Factor& r,const Factor& c,const Stats& st,const Theta& t,const Tree& rt,const Tree& ct,const Control& ctl){
  return vec({emission(d,st,t),prior(r,rt,t.lA,t.lpi,ctl.kx),prior(c,ct,t.lC,t.lomega,ctl.kz),r.H,c.H});
}
void update_axis(const Factor& f,const Tree& tree,mat& P,mat& lp,vec& mix,vec& lmix,double floor){
  if(!tree.active){
    if(stable){lmix=log_count_mle(logcols(f.lq),lmix,floor);mix=arma::exp(lmix);}
    else{mix=count_mle(arma::sum(f.q,0).t(),mix,floor);lmix=arma::log(mix);}
  }else for(arma::uword k=0;k<P.n_rows;k++){
    if(stable){lp.row(k)=log_count_mle(f.lc.row(k).t(),lp.row(k).t(),floor).t();P.row(k)=arma::exp(lp.row(k));}
    else{P.row(k)=count_mle(f.counts.row(k).t(),P.row(k).t(),floor).t();lp.row(k)=arma::log(P.row(k));}
  }
}
void mstep(const Data& d,const Factor& r,const Factor& c,const Stats& st,Theta& t,const Tree& rt,const Tree& ct,const Control& ctl){
  for(arma::uword j=0;j<t.mu.n_elem;j++)if(st.D[j]>0)t.mu[j]=st.U[j]/st.D[j];
  if(d.family=="bernoulli")t.mu=arma::clamp(t.mu,ctl.bl,ctl.bu);
  if(d.family=="poisson")t.mu=arma::clamp(t.mu,ctl.pl,ctl.pu);
  update_axis(r,rt,t.A,t.lA,t.pi,t.lpi,ctl.floor);update_axis(c,ct,t.C,t.lC,t.omega,t.lomega,ctl.floor);
  if(d.family=="gaussian"&&ctl.estimate)t.sigma=std::min(ctl.su,std::max(ctl.sl,std::sqrt(sse(d,st,t.mu)/d.nobs)));
}
struct Scores{mat value,U,N;};
Scores scores(const Data& d,const mat& q,const Theta& t,bool row){
  mat b0,b1;if(d.family=="bernoulli"){b0=log1minus(t.mu);b1=arma::log(t.mu)-b0;}
  else if(d.family=="poisson"){b0=-t.mu;b1=arma::log(t.mu);}
  else{b0=-.5*arma::square(t.mu)/(t.sigma*t.sigma);b1=t.mu/(t.sigma*t.sigma);}
  mat U=row?d.right(q):d.left(q);mat a,N;
  if(d.masked){
    N=row?d.observed_right(q):d.observed_left(q);
    if(row)a=U*b1.t()+N*b0.t();else a=U*b1+N*b0;
  }else{
    // Keep original operation order exactly for all-observed equivalence.
    if(row){a=U*b1.t();a.each_row()+=(b0*arma::sum(q,0).t()).t();}
    else{a=U*b1;a.each_row()+=arma::sum(q,0)*b0;}
  }
  return Scores{a,U,N};
}
double check(double before,double after,const std::string& phase,const Control& ctl){
  if(!std::isfinite(before)||!std::isfinite(after))Rcpp::stop(phase+": nonfinite objective");
  double delta=after-before,allow=ctl.ntol*(1+std::max(std::abs(before),std::abs(after)));
  if(delta< -allow)Rcpp::stop(phase+": objective decreased by "+std::to_string(delta)+" (allowed rounding "+std::to_string(allow)+")");return delta;
}
List theta_list(const Theta& t){
  List ans=List::create(Named("mu")=t.mu,Named("sigma")=t.sigma,Named("pi")=t.pi,Named("omega")=t.omega,Named("A")=t.A,Named("C")=t.C);
  if(stable){ans["logA"]=t.lA;ans["logC"]=t.lC;ans["logpi"]=t.lpi;ans["logomega"]=t.lomega;}return ans;
}
}

// [[Rcpp::export]]
List sh_cpp_fit_masked(SEXP Y,bool sparse,int K,int L,std::string method,SEXP row_tree,SEXP col_tree,
             const arma::mat& tau,const arma::mat& eta,std::string family,double sigma,const List& control,
             const Rcpp::IntegerMatrix& holdout,bool compact=false){
  const bool gaussian = family == "gaussian";
  if (gaussian && sigma != 1) Rcpp::stop("The Gaussian protocol requires sigma=1");
  Data d(Y,sparse,family,holdout);Tree rt(row_tree,d.m),ct(col_tree,d.n);Control ctl(control);
  bool structured_method=method=="DW-S-VEM";
  Factor r=product(tau,rt,arma::log(tau)),c=product(eta,ct,arma::log(eta));Stats st=stats(d,tau,eta);
  Theta t;t.mu.set_size(K,L);t.mu.fill(d.total/d.nobs);t.sigma=sigma;
  // For degenerate observed Bernoulli folds, start inside the same fitted bounds.
  // Leave the fully observed reference path untouched.
  if(d.masked&&family=="bernoulli")t.mu=arma::clamp(t.mu,ctl.bl,ctl.bu);
  // Empty-block fallback in the original discrete engine was the bounds midpoint.
  if(family=="poisson")t.mu.fill(ctl.pl+(ctl.pu-ctl.pl)/2);
  t.pi=vec(K,arma::fill::ones)/K;t.omega=vec(L,arma::fill::ones)/L;t.A=mat(K,K,arma::fill::ones)/K;t.C=mat(L,L,arma::fill::ones)/L;
  t.lpi=arma::log(t.pi);t.lomega=arma::log(t.omega);t.lA=arma::log(t.A);t.lC=arma::log(t.C);
  double old=arma::accu(parts(d,r,c,st,t,rt,ct,ctl));bool converged=false;int iter=0,stable_count=0;std::vector<rowvec> records;
  std::string phase="initialize";
  try {
    for(iter=1;iter<=ctl.max_iter;iter++){
      Rcpp::checkUserInterrupt();phase="M";double before=old;mstep(d,r,c,st,t,rt,ct,ctl);
      double mv=arma::accu(parts(d,r,c,st,t,rt,ct,ctl));double dm=check(before,mv,phase,ctl);
      phase="row E";Scores rs=scores(d,c.q,t,true);
      r=structured_method&&rt.active?structured(rs.value,t.lA,rt,ctl.kx):mf_sweep(r,rs.value,rt,t.lA,ctl.kx,t.lpi);
      Stats rst{r.q.t()*rs.U,d.masked?mat(r.q.t()*rs.N):mat(arma::sum(r.q,0).t()*arma::sum(c.q,0))};
      double rv=arma::accu(parts(d,r,c,rst,t,rt,ct,ctl));double dr=check(mv,rv,phase,ctl);
      phase="column E";Scores cs=scores(d,r.q,t,false);
      c=structured_method&&ct.active?structured(cs.value,t.lC,ct,ctl.kz):mf_sweep(c,cs.value,ct,t.lC,ctl.kz,t.lomega);
      st=Stats{cs.U.t()*c.q,d.masked?mat(cs.N.t()*c.q):mat(arma::sum(r.q,0).t()*arma::sum(c.q,0))};
      double val=arma::accu(parts(d,r,c,st,t,rt,ct,ctl));double dc=check(rv,val,phase,ctl);
      double rel=iter>=2?std::abs(val-old)/(1+std::abs(old)):NA_REAL;
      // Count consecutive eligible iterations; an interruption resets the streak.
      if(iter>=ctl.min_iter&&std::isfinite(rel)&&rel<ctl.tol)++stable_count;
      else stable_count=0;
      records.push_back(rowvec({double(iter),before,mv,rv,val,dm,dr,dc,rel,t.sigma,double(stable_count)}));old=val;
      if(ctl.progress>0&&iter%ctl.progress==0)Rcpp::Rcout<<"  iter "<<iter<<": criterion="<<val<<", relative_change="<<rel<<"\n";
      if(ctl.early&&stable_count>=ctl.patience){converged=true;break;}
    }
    iter=std::min(iter,ctl.max_iter);phase="terminal M";vec pre=parts(d,r,c,st,t,rt,ct,ctl);
    mstep(d,r,c,st,t,rt,ct,ctl);vec post=parts(d,r,c,st,t,rt,ct,ctl);double final=arma::accu(post),delta=check(old,final,phase,ctl);
    // Validate memberships before compact results omit them.
    if(gaussian && (!r.q.is_finite()||!c.q.is_finite()||arma::any(arma::vectorise(r.q)<0)||arma::any(arma::vectorise(c.q)<0)||
       arma::max(arma::abs(arma::sum(r.q,1)-1))>1e-8||arma::max(arma::abs(arma::sum(c.q,1)-1))>1e-8))
      Rcpp::stop("Invalid final membership probabilities");
    Rcpp::IntegerVector z=marginal(r.q),w=marginal(c.q),zm=structured_method&&rt.active?tree_map(r,rt):z,wm=structured_method&&ct.active?tree_map(c,ct):w;
    mat trace(records.size(),11);for(size_t i=0;i<records.size();i++)trace.row(i)=records[i];
    mat terminal(2,5);terminal.row(0)=pre.t();terminal.row(1)=post.t();
    List ans=List::create(Named("z")=z,Named("w")=w,Named("z_map")=zm,Named("w_map")=wm,
      Named("row_labels")=z,Named("col_labels")=w,Named("theta")=theta_list(t),Named("trace_matrix")=trace,
      Named("elbo")=final,Named("selection_value")=final,Named("terminal_m_delta")=delta,Named("terminal_components")=terminal,
      Named("iterations")=iter,Named("converged")=converged,Named("sigma")=t.sigma,Named("row_factor_entropy")=r.H,Named("col_factor_entropy")=c.H);
    ans["stable_count"]=stable_count;
    ans["n_observed"]=d.nobs;ans["n_heldout"]=holdout.nrow();
    ans["mean_row_entropy"]=entropy(r.q)/d.m;ans["mean_col_entropy"]=entropy(c.q)/d.n;
    ans["expected_residual_sd"]=family=="gaussian"?std::sqrt(sse(d,st,t.mu)/d.nobs):NA_REAL;
    if (!compact) {
      if (gaussian) {
        ans["tau"] = r.q;
        ans["eta"] = c.q;
      } else {
        // Preserve the original discrete fits' field order.
        ans.push_front(Rcpp::wrap(c.q), "eta");
        ans.push_front(Rcpp::wrap(r.q), "tau");
      }
    }
    if(stable&&!compact){ans["logtau"]=r.lq;ans["logeta"]=c.lq;ans["row_logcounts"]=rt.active?Rcpp::wrap(r.lc):R_NilValue;ans["col_logcounts"]=ct.active?Rcpp::wrap(c.lc):R_NilValue;}
    return ans;
  }catch(const std::exception& e){Rcpp::stop(std::string(e.what())+" [iteration "+std::to_string(iter)+", phase "+phase+"]");}
  return List();
}
