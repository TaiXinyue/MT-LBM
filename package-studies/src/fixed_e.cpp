// Fixed-parameter Gaussian inference diagnostic, based on the user's dwLBM
// log-domain E-step kernels. No M-step implementation is included or called.
// This is an external sourceCpp module, not a replacement/upgrade of dwLBM.
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#define DW_LOGDOMAIN 1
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
  mat q,lq,counts,lc,s,W;double H=0;vec change;std::vector<mat> xi;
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
Factor structured(const mat& scores,const mat& lp,const Tree& t,double kappa,bool keep=false){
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
  f.change.set_size(n-1);if(keep)f.xi.reserve(n-1);
  for(arma::uword e=0;e<t.from.n_elem;e++){
    int u=t.from[e],v=t.to[e];mat pair(K,K),lcond(K,K);
    if(stable){
      for(int k=0;k<K;k++){lcond.row(k)=lnorm((f.W.row(k)+b.row(v)).t(),true).t();
        if(lcond.row(k).max()==NI&&std::isfinite(f.lq(u,k)))Rcpp::stop("Positive parent mass has no supported child state");}
      mat lpair=lcond;lpair.each_col()+=f.lq.row(u).t();f.lq.row(v)=logcols(lpair).t();f.q.row(v)=arma::exp(f.lq.row(v));pair=arma::exp(lpair);
      for(arma::uword j=0;j<f.lc.n_elem;j++)f.lc[j]=ladd(f.lc[j],lpair[j]);
      f.H-=elog(arma::vectorise(lpair),arma::vectorise(lcond));
    }else{
      mat cond(K,K);for(int k=0;k<K;k++)cond.row(k)=softmax((f.W.row(k)+b.row(v)).t()).t();
      pair=cond;pair.each_col()%=f.q.row(u).t();f.q.row(v)=arma::sum(pair,0);f.lq.row(v)=arma::log(f.q.row(v));f.counts+=pair;
      f.H-=wlog(arma::vectorise(pair),arma::vectorise(arma::log(cond)));
    }
    f.change[e]=1-arma::trace(pair);if(keep)f.xi.push_back(pair);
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
  bool sparse;mat dense;arma::sp_mat sp;int m,n;double total,sumsq,nobs,constant=0;std::string family;
  Data(SEXP y,bool sparse_,std::string family_):sparse(sparse_),family(family_){
    if(sparse){sp=Rcpp::as<arma::sp_mat>(y);m=sp.n_rows;n=sp.n_cols;total=arma::accu(sp);sumsq=arma::accu(arma::square(sp));}
    else{dense=Rcpp::as<mat>(y);m=dense.n_rows;n=dense.n_cols;total=arma::accu(dense);sumsq=arma::accu(arma::square(dense));}
    nobs=double(m)*n;
    // The count factorial is constant in the labels, but belongs in the objective.
    if(family=="poisson"){
      if(sparse){for(auto it=sp.begin();it!=sp.end();++it)constant-=std::lgamma(*it+1);}
      else for(double value:dense)constant-=std::lgamma(value+1);
    }
  }
  mat right(const mat& q)const{if(sparse)return mat(sp*q);return dense*q;}
  mat left(const mat& q)const{if(sparse)return mat(sp.t()*q);return dense.t()*q;}
};
struct Stats{mat U,D;};
Stats stats(const Data& d,const mat& tau,const mat& eta){return Stats{tau.t()*d.right(eta),arma::sum(tau,0).t()*arma::sum(eta,0)};}
struct Theta{mat mu,A,C,lA,lC;vec pi,omega,lpi,lomega;double sigma;};
struct Control {
  int max_iter,min_iter,patience,progress; bool early; double tol,ntol,kx=1,kz=1;
  Control(const List& x) {
    max_iter=Rcpp::as<int>(x["max_iter"]); min_iter=Rcpp::as<int>(x["min_iter"]);
    patience=Rcpp::as<int>(x["patience"]); progress=Rcpp::as<int>(x["progress_every"]);
    tol=Rcpp::as<double>(x["tol"]); ntol=Rcpp::as<double>(x["numerical_tol"]);
    early=true;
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
  return kappa*(support_log(f.q.row(tree.root).t(),mix,f.lq.row(tree.root).t())+v);
}
vec parts(const Data& d,const Factor& r,const Factor& c,const Stats& st,const Theta& t,const Tree& rt,const Tree& ct,const Control& ctl){
  return vec({emission(d,st,t),prior(r,rt,t.lA,t.lpi,ctl.kx),prior(c,ct,t.lC,t.lomega,ctl.kz),r.H,c.H});
}
struct Scores{mat value,U;};
Scores scores(const Data& d,const mat& q,const Theta& t,bool row){
  mat b0,b1;if(d.family=="bernoulli"){b0=log1minus(t.mu);b1=arma::log(t.mu)-b0;}
  else if(d.family=="poisson"){b0=-t.mu;b1=arma::log(t.mu);}
  else{b0=-.5*arma::square(t.mu)/(t.sigma*t.sigma);b1=t.mu/(t.sigma*t.sigma);}
  mat U=row?d.right(q):d.left(q);mat a;
  if(row){a=U*b1.t();a.each_row()+=(b0*arma::sum(q,0).t()).t();}
  else{a=U*b1;a.each_row()+=arma::sum(q,0)*b0;}
  return Scores{a,U};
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

namespace {
Theta fixed_theta(const mat& mu, const mat& A, const mat& B,
                  const vec& pi, const vec& omega, double sigma) {
  const arma::uword K=mu.n_rows,L=mu.n_cols;
  if(!K||!L||!mu.is_finite()||A.n_rows!=K||A.n_cols!=K||B.n_rows!=L||B.n_cols!=L||
     !A.is_finite()||!B.is_finite()||arma::any(arma::vectorise(A)<=0)||
     arma::any(arma::vectorise(B)<=0)||!pi.is_finite()||!omega.is_finite()||
     pi.n_elem!=K||omega.n_elem!=L||arma::any(pi<=0)||arma::any(omega<=0)||
     !std::isfinite(sigma)||sigma<=0)
    Rcpp::stop("Invalid fixed model parameters; this diagnostic requires positive priors.");
  if(arma::max(arma::abs(arma::sum(A,1)-1))>1e-10||
     arma::max(arma::abs(arma::sum(B,1)-1))>1e-10||
     std::abs(arma::accu(pi)-1)>1e-10||std::abs(arma::accu(omega)-1)>1e-10)
    Rcpp::stop("Fixed priors must be normalized.");
  Theta t;t.mu=mu;t.A=A;t.C=B;t.sigma=sigma;t.pi=pi;t.omega=omega;
  t.lA=arma::log(A);t.lC=arma::log(B);t.lpi=arma::log(pi);t.lomega=arma::log(omega);
  return t;
}
void validate_q(const mat& tau,const mat& eta,const Data& d,const Theta& t) {
  if(tau.n_rows!=static_cast<arma::uword>(d.m)||tau.n_cols!=t.mu.n_rows||
     eta.n_rows!=static_cast<arma::uword>(d.n)||eta.n_cols!=t.mu.n_cols||
     !tau.is_finite()||!eta.is_finite()||arma::any(arma::vectorise(tau)<0)||
     arma::any(arma::vectorise(eta)<0)||arma::max(arma::abs(arma::sum(tau,1)-1))>1e-10||
     arma::max(arma::abs(arma::sum(eta,1)-1))>1e-10)
    Rcpp::stop("Invalid initial membership matrices.");
}
List factor_edges(const Factor& f,const Tree& tree,bool is_structured) {
  List out(tree.from.n_elem);
  if(is_structured) {
    if(f.xi.size()!=tree.from.n_elem)Rcpp::stop("Missing structured edge probabilities.");
    for(arma::uword e=0;e<tree.from.n_elem;e++)out[e]=f.xi[e];
  } else for(arma::uword e=0;e<tree.from.n_elem;e++)
    out[e]=f.q.row(tree.from[e]).t()*f.q.row(tree.to[e]);
  return out;
}
List control_default() {
  return List::create(Named("max_iter")=1000,Named("min_iter")=10,
    Named("patience")=5,Named("progress_every")=0,Named("tol")=1e-8,
    Named("numerical_tol")=1e-10);
}
}

// [[Rcpp::export]]
double fg_cpp_initial_elbo(const arma::mat& Y,const arma::mat& mu,
  const arma::mat& A,const arma::mat& B,const arma::vec& pi,const arma::vec& omega,
  const arma::mat& tau,const arma::mat& eta,SEXP row_tree,SEXP col_tree,double sigma) {
  Data d(Rcpp::wrap(Y),false,"gaussian");Tree rt(row_tree,d.m),ct(col_tree,d.n);
  const Theta t=fixed_theta(mu,A,B,pi,omega,sigma);validate_q(tau,eta,d,t);
  const Factor r=product(tau,rt,arma::log(tau)),c=product(eta,ct,arma::log(eta));
  const Control ctl(control_default());
  return arma::accu(parts(d,r,c,stats(d,tau,eta),t,rt,ct,ctl));
}

// [[Rcpp::export]]
List fg_cpp_fit_fixed(const arma::mat& Y,const arma::mat& mu,
  const arma::mat& A,const arma::mat& B,const arma::vec& pi,const arma::vec& omega,
  const arma::mat& tau,const arma::mat& eta,SEXP row_tree,SEXP col_tree,
  std::string method,double sigma,const Rcpp::List& control) {
  Data d(Rcpp::wrap(Y),false,"gaussian");Tree rt(row_tree,d.m),ct(col_tree,d.n);
  Control ctl(control);const Theta t=fixed_theta(mu,A,B,pi,omega,sigma);
  validate_q(tau,eta,d,t);
  if(!rt.active||!ct.active)Rcpp::stop("Both trees are required.");
  const bool sm=method=="DW-S-VEM";
  if(!sm&&method!="DW-MF-VEM")Rcpp::stop("Unknown inference method.");
  Factor r=product(tau,rt,arma::log(tau)),c=product(eta,ct,arma::log(eta));
  Stats st=stats(d,tau,eta);
  vec initial_parts=parts(d,r,c,st,t,rt,ct,ctl);
  double old=arma::accu(initial_parts),initial_elbo=old;
  if(!std::isfinite(old))Rcpp::stop("Nonfinite initial ELBO.");
  bool converged=false;int iter=0,stable_count=0;
  std::string phase="initialization";std::vector<rowvec> records;
  try {
    for(iter=1;iter<=ctl.max_iter;iter++) {
      Rcpp::checkUserInterrupt();const double before=old;
      phase="row E (fixed theta)";
      Scores rs=scores(d,c.q,t,true);
      rs.value.row(rt.root)+=t.lpi.t();
      r=sm?structured(rs.value,t.lA,rt,1.0,true):mf_sweep(r,rs.value,rt,t.lA,1.0,t.lpi);
      Stats rst{r.q.t()*rs.U,arma::sum(r.q,0).t()*arma::sum(c.q,0)};
      const double rv=arma::accu(parts(d,r,c,rst,t,rt,ct,ctl));
      const double dr=check(before,rv,phase,ctl);
      phase="column E (fixed theta)";
      Scores cs=scores(d,r.q,t,false);
      cs.value.row(ct.root)+=t.lomega.t();
      c=sm?structured(cs.value,t.lC,ct,1.0,true):mf_sweep(c,cs.value,ct,t.lC,1.0,t.lomega);
      st=Stats{cs.U.t()*c.q,arma::sum(r.q,0).t()*arma::sum(c.q,0)};
      const double val=arma::accu(parts(d,r,c,st,t,rt,ct,ctl));
      const double dc=check(rv,val,phase,ctl);
      const double rel=iter>=2?std::abs(val-old)/(1+std::abs(old)):NA_REAL;
      if(iter>=ctl.min_iter&&std::isfinite(rel)&&rel<ctl.tol)++stable_count;else stable_count=0;
      records.push_back(rowvec({double(iter),before,rv,val,dr,dc,rel,double(stable_count)}));
      old=val;
      if(ctl.progress>0&&iter%ctl.progress==0)
        Rcpp::Rcout<<method<<" fixed-theta iter "<<iter<<" ELBO="<<val<<"\n";
      if(stable_count>=ctl.patience){converged=true;break;}
    }
    iter=std::min(iter,ctl.max_iter);
    phase="finalization (no terminal M-step)";
    const vec final_parts=parts(d,r,c,st,t,rt,ct,ctl);
    const double final_elbo=arma::accu(final_parts);check(old,final_elbo,phase,ctl);
    mat trace(records.size(),8);for(size_t i=0;i<records.size();i++)trace.row(i)=records[i];
    const Rcpp::IntegerVector z=marginal(r.q),w=marginal(c.q);
    List ans=List::create(Named("tau")=r.q,Named("eta")=c.q,
      Named("z_map")=sm?tree_map(r,rt):z,Named("w_map")=sm?tree_map(c,ct):w,
      Named("row_labels")=z,Named("col_labels")=w,
      Named("theta")=theta_list(t),Named("trace_matrix")=trace,
      Named("elbo")=final_elbo,Named("initial_elbo")=initial_elbo,
      Named("components")=final_parts,Named("initial_components")=initial_parts,
      Named("iterations")=iter,Named("converged")=converged,
      Named("row_edges")=factor_edges(r,rt,sm),Named("col_edges")=factor_edges(c,ct,sm),
      Named("row_factor_entropy")=r.H,Named("col_factor_entropy")=c.H,
      Named("logtau")=r.lq,Named("logeta")=c.lq);
    ans["row_counts"]=r.counts;ans["col_counts"]=c.counts;
    ans["row_logcounts"]=r.lc;ans["col_logcounts"]=c.lc;
    ans["stable_count"]=stable_count;ans["selection_value"]=final_elbo;
    ans["fixed_parameters"]=true;ans["inference_only"]=true;
    ans["parameter_updates"]=0;ans["m_steps"]=0;
    ans["terminal_m_delta"]=0.0;
    return ans;
  } catch(const std::exception& e) {
    Rcpp::stop(std::string(e.what())+" [iteration "+std::to_string(iter)+", phase "+phase+"]");
  }
  return List();
}
