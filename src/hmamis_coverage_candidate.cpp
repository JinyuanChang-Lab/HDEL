#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include "parallel_fenv.h"
#include "multiplier-solve.h"
#include "hmamis-profile-block.h"
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11, openmp)]]
namespace {
using arma::mat; using arma::vec; using arma::uword;
const double inf = std::numeric_limits<double>::infinity();

double soft(double x, double penalty) {
  return std::copysign(std::max(std::abs(x)-penalty, 0.0), x);
}

double value(const vec& z, const vec& beta, double pen, double floor) {
  if (!z.is_finite() || z.min() < floor) return -inf;
  double s = -pen * arma::accu(arma::abs(beta));
  for(double a : z) s += std::log(a);
  return s;
}

vec sparse_predict(const mat& V, const vec& b) {
  vec result(V.n_rows, arma::fill::zeros);
  for (uword j=0; j<b.n_elem; ++j)
    if (b[j] != 0.0) result += V.col(j) * b[j];
  return result;
}

double feasible_step(const vec& term, const vec& direction, double floor) {
  double t = 1.0;
  for (uword i=0; i<term.n_elem; ++i)
    if (direction[i] < 0.0) t = std::min(t, 0.99*(term[i]-floor)/(-direction[i]));
  return std::max(0.0,t);
}

vec initialize(const mat& V,const vec& d,const vec& score,const vec& h,double pen) {
  vec b(V.n_cols, arma::fill::zeros), direction(V.n_cols);
  std::vector<uword> order;
  for (uword j=0;j<V.n_cols;++j) {
    direction[j] = soft(score[j],pen)/h[j];
    if (direction[j] != 0.0) order.push_back(j);
  }
  std::sort(order.begin(),order.end(),[&](uword j,uword k){
    const double a=std::abs(direction[j]), b_=std::abs(direction[k]);
    return a == b_ ? j < k : a > b_;
  });
  vec trial(V.n_cols, arma::fill::zeros), z(V.n_rows, arma::fill::zeros);
  double best=0.0, cost=0.0;
  uword added=0;
  for(uword limit : {uword(8),uword(32),uword(128),V.n_cols}) {
    uword end=std::min<uword>(limit,order.size());
    if (end==added) continue;
    for (;added<end;++added) {
      const uword j=order[added];
      trial[j]=direction[j];
      z += (d % V.col(j))*direction[j];
      cost += pen*std::abs(direction[j]);
    }
    double lo=0.0, hi=std::min(32.0,(1.0-1.01/V.n_rows)/std::max(-z.min(),1e-15));
    for (int i=0;i<20;++i) {
      const double m=(hi+lo)*0.5;
      if (arma::accu(z/(1.0+m*z))>cost) lo=m;
      else hi=m;
    }
    const double obj=value(1.0+lo*z,lo*trial,pen,1.0/V.n_rows);
    if(obj>best){best=obj;b=lo*trial;}
  }
  return b;
}

double gap_hint(const vec& terms,const vec& b,const vec& g,double pen,double floor) {
  const double obj=value(terms,b,pen,floor);
  if(!std::isfinite(obj)) return inf;
  const vec u=1.0/terms;
  const double s=std::min(terms.n_elem/arma::accu(u),
    pen*(1-1e-10)/std::max(arma::abs(g).max(),1e-300));
  double upper=0;
  for (double zi : u) {
    const double w=zi*s;
    upper += w-1-std::log(w);
  }
  return upper-std::max(0.0,obj);
}

void polish(const mat& V,const vec& d,double pen,double aim,vec& b,
            int& newton_steps,double& best_gap,int outer_limit,int inner_limit,
            uword working_limit,uword add_limit) {
  const double floor = 1.0 / V.n_rows;
  vec best=b;
  best_gap=inf;
  for(int outer=0;outer<=outer_limit;++outer) {
    vec terms=1.0+d%sparse_predict(V,b);
    if (!terms.is_finite() || terms.min()<floor) break;
    vec g=V.t()*(d/terms);
    const double gap=gap_hint(terms,b,g,pen,floor);
    if (std::isfinite(gap) && gap<best_gap) {best_gap=gap;best=b;}
    if (gap>=0 && gap<=aim) break;
    if(outer==outer_limit) break;
    std::vector<uword> active, violated;
    for (uword j=0;j<b.n_elem;++j) {
      if(b[j]!=0) active.push_back(j);
      else if(std::abs(g[j])>pen+1e-10) violated.push_back(j);
    }
    const uword cap=std::min<uword>(working_limit,std::min(V.n_cols,V.n_rows));
    std::sort(violated.begin(),violated.end(),[&](uword j,uword k){
      const double a=std::abs(g[j]), b_=std::abs(g[k]); return a==b_?j<k:a>b_;
    });
    const uword add=std::min<uword>(std::min<uword>(add_limit,violated.size()),cap);
    if(active.size()>cap-add) {
      // Cap this Newton system, not the next full-gradient check.
      std::sort(active.begin(),active.end(),[&](uword j,uword k){
        const double a=std::abs(b[j]), b_=std::abs(b[k]); return a==b_?j<k:a>b_;
      });
      active.resize(cap-add);
    }
    active.insert(active.end(),violated.begin(),violated.begin()+add);
    if(active.empty()) break;
    std::sort(active.begin(),active.end());
    arma::uvec index(active.size());
    for(uword j=0;j<index.n_elem;++j) index[j]=active[j];
    vec x=b.elem(index), signs=arma::sign(x);
    for(uword j=0;j<x.n_elem;++j) if(x[j]==0) signs[j]=std::copysign(1.0,g[index[j]]);
    mat A=V.cols(index);
    A.each_col()%=d;
    const vec direction=A*x;
    if((1.0+direction).min()<floor)
      x*=feasible_step(vec(V.n_rows,arma::fill::ones),direction,floor);
    for(int inner=0;inner<inner_limit && x.n_elem;++inner) {
      terms=1.0+A*x;
      if(!terms.is_finite() || terms.min()<floor) break;
      vec inverse=1.0/terms;
      vec gradient=A.t()*inverse-pen*signs;
      if(arma::abs(gradient).max()<1e-9) break;
      mat J=A;
      J.each_col()%=inverse;
      mat Hessian=J.t()*J;
      Hessian.diag()+=1e-12*std::max(1.0,Hessian.diag().max());
      vec delta;
      if(!arma::solve(delta,Hessian,gradient,arma::solve_opts::likely_sympd+
                      arma::solve_opts::no_approx) || !delta.is_finite()) break;
      ++newton_steps;
      arma::uvec keep=arma::find((x != 0.0) || ((signs % delta)>0.0));
      if(keep.n_elem!=x.n_elem) {
        index=index.elem(keep); A=A.cols(keep);
        x=x.elem(keep); signs=signs.elem(keep);
        continue;
      }
      double step=feasible_step(terms,A*delta,floor);
      for(uword j=0;j<x.n_elem;++j) {
        if(x[j]!=0 && delta[j]*signs[j]<0)
          step=std::min(step,-x[j]/delta[j]);
      }
      const double origin=value(terms,x,pen,floor);
      vec trial;
      bool moved=false;
      for(int bt=0;bt<32 && step>1e-12;++bt,step*=0.5) {
        trial=x+step*delta;
        for(uword j=0;j<x.n_elem;++j)
          if(trial[j]*signs[j]<1e-14 && (x[j]==0 || delta[j]*signs[j]<0)) trial[j]=0;
        if(value(1.0+A*trial,trial,pen,floor)>=origin-1e-12) {moved=true;break;}
      }
      if(!moved) break;
      x=trial;
      keep=arma::find(x!=0.0);
      if(keep.n_elem!=x.n_elem) {
        index=index.elem(keep); A=A.cols(keep); x=x.elem(keep); signs=signs.elem(keep);
      }
    }
    b.zeros();
    if(index.n_elem) b.elem(index)=x;
  }
  b=best;
}
} // namespace

arma::vec hdel_multiplier::working_set_candidate(
    const arma::mat& G, double nu, double gap_hint) {
  const vec ones(G.n_rows, arma::fill::ones);
  const vec score = G.t() * ones;
  const double penalty = G.n_rows * nu;
  if (!std::isfinite(penalty) || !score.is_finite() ||
      arma::abs(score).max() <= penalty) {
    return vec(G.n_cols, arma::fill::zeros);
  }
  const vec curvature = arma::clamp(arma::sum(arma::square(G), 0).t(), 1e-10, inf);
  vec candidate = initialize(G, ones, score, curvature, penalty);
  int steps = 0;
  double hint;
  const double aim = std::min(2e-6, 0.1 * gap_hint);
  polish(G, ones, penalty, aim, candidate, steps, hint, 14, 10, 256, 12);
  if (!std::isfinite(hint) || hint > 0.95 * gap_hint) {
    polish(G, ones, penalty, aim, candidate, steps, hint, 30, 25, 400, 16);
  }
  return candidate;
}

namespace {
struct Candidates {
  arma::mat lambda;
  arma::vec gaps;
  std::vector<int> steps, rescue;
  arma::uvec outside;
  int used;
};

Candidates coverage_candidates(const arma::mat& U,const arma::mat& V,const arma::vec& y,
    const arma::mat& X,double nu,bool logistic,double gap_tolerance,int workers) {
  mat D=U*X;
  if(logistic) D.transform([](double v){
    return v>=0 ? 1/(1+std::exp(-v)) : std::exp(v)/(1+std::exp(v));
  });
  D.each_col([&](vec& v){v=y-v;});
  if(!D.is_finite()) throw std::runtime_error("Nonfinite HMAMIS candidate residual");
  const double pen=static_cast<double>(U.n_rows)*nu, floor=1.0/U.n_rows;
  const double aim=std::min(2e-6,0.1*gap_tolerance);
  if(!std::isfinite(pen)) throw std::runtime_error("Nonfinite HMAMIS candidate penalty");
  const mat scores=V.t()*D;
  const mat curvature=arma::clamp((V%V).t()*(D%D),1e-10,inf);
  mat B(V.n_cols,X.n_cols,arma::fill::zeros), terms(U.n_rows,X.n_cols,arma::fill::ones);
  vec obj(X.n_cols,arma::fill::zeros), gaps(X.n_cols,arma::fill::zeros);
  arma::uvec outside(X.n_cols,arma::fill::zeros);
  std::vector<int> steps(X.n_cols,0), rescue_used(X.n_cols,0);
  for(uword j=0;j<X.n_cols;++j) {
    outside[j]=arma::abs(scores.col(j)).max()>pen;
    if(!outside[j]) continue;
    B.col(j)=initialize(V,D.col(j),scores.col(j),curvature.col(j),pen);
    terms.col(j)=1+D.col(j)%sparse_predict(V,B.col(j));
    obj[j]=value(terms.col(j),B.col(j),pen,floor);
  }
  for(int k=0;k<12 && arma::any(outside!=0);++k) {
    const mat gradients=V.t()*(D/terms);
    for(uword j=0;j<X.n_cols;++j) {
      if(!outside[j]) continue;
      vec b=B.col(j), proposal(b.n_elem);
      for(uword l=0;l<b.n_elem;++l) {
        const double h=curvature(l,j);
        proposal[l]=soft(b[l]+gradients(l,j)/h,pen/h);
      }
      const vec change=proposal-b, d=D.col(j)%sparse_predict(V,change);
      double step=feasible_step(terms.col(j),d,floor);
      for(int bt=0;bt<13 && step>0;++bt,step*=0.5) {
        const vec trial=(step==1.0) ? proposal : vec(b+step*change);
        const vec z=terms.col(j)+step*d;
        const double f=value(z,trial,pen,floor);
        if(f>=obj[j]) { B.col(j)=trial; terms.col(j)=z; obj[j]=f; break; }
      }
    }
  }
  int used=1;
  auto job=[&](int j){
    if(!outside[j]) return;
    vec candidate=B.col(j);
    polish(V,D.col(j),pen,aim,candidate,steps[j],gaps[j],14,10,256,12);
    if(!std::isfinite(gaps[j]) || gaps[j]>0.95*gap_tolerance) {
      rescue_used[j]=1;
      polish(V,D.col(j),pen,aim,candidate,steps[j],gaps[j],30,25,400,16);
    }
    B.col(j)=candidate;
  };
  const int jobs=static_cast<int>(X.n_cols);
#ifdef _OPENMP
  HDELWorkerFloatingEnvironment fp;
  if(workers>1 && jobs>1 && !omp_in_parallel() && fp.capture()) {
    bool failed=false;
    const int team=std::min(std::min(workers,jobs),std::min(omp_get_num_procs(),omp_get_thread_limit()));
    const mat original=B;
#pragma omp parallel num_threads(team) reduction(||:failed)
    {
      HDELWorkerFloatingEnvironment saved;
      const bool captured=saved.capture();
      const bool ready=captured&&fp.install();
      if(!ready) failed=true;
#pragma omp single
      used=omp_get_num_threads();
#pragma omp for schedule(static)
      for(int j=0;j<jobs;++j) if(ready) job(j);
      if(captured)saved.install();
    }
    if(failed) {
      used=1; B=original; std::fill(steps.begin(),steps.end(),0);
      std::fill(rescue_used.begin(),rescue_used.end(),0); gaps.zeros();
      for(int j=0;j<jobs;++j) job(j);
    }
  } else
#endif
  {
    for(int j=0;j<jobs;++j) job(j);
  }
  return {std::move(B),std::move(gaps),std::move(steps),std::move(rescue_used),
          std::move(outside),used};
}
} // namespace

arma::vec hdel_hmamis::moment_candidate(const arma::mat& G,double nu,double tolerance) {
  const arma::mat U(G.n_rows,1,arma::fill::zeros), X(1,1,arma::fill::zeros);
  const arma::vec one(G.n_rows,arma::fill::ones);
  const Candidates x=coverage_candidates(U,G,one,X,nu,false,tolerance,1);
  return x.lambda.col(0);
}

bool hdel_hmamis::candidate_worker_reductions_safe() {
  // Require the same Armadillo reduction inside and outside OpenMP.
  using Abs=decltype(arma::abs(std::declval<const arma::vec&>()));
  using Ratio=decltype(std::declval<const arma::vec&>()/
                       (1.0+2.0*std::declval<const arma::vec&>()));
  return !arma::Proxy<typename std::remove_cv<Abs>::type>::use_mp &&
         !arma::Proxy<typename std::remove_cv<Ratio>::type>::use_mp;
}

// Candidate generation only. Never use the gap hints as certification.
// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_coverage_candidates_cpp(const arma::mat& U,const arma::mat& V,const arma::vec& y,
                                       const arma::mat& X,double nu,bool logistic,
                                       double gap_tolerance,int workers=1) {
  if(!U.n_cols || U.n_rows<2 || !V.n_cols || !X.n_cols || U.n_cols!=X.n_rows ||
      U.n_rows!=V.n_rows || U.n_rows!=y.n_elem || !U.is_finite() || !V.is_finite() ||
      !y.is_finite() || !X.is_finite() || !std::isfinite(nu) || nu<=0 ||
      !std::isfinite(gap_tolerance) || gap_tolerance<=0 || workers<1 || workers>4)
    Rcpp::stop("Invalid HMAMIS candidate inputs");
  const Candidates out=coverage_candidates(U,V,y,X,nu,logistic,gap_tolerance,workers);
  return Rcpp::List::create(Rcpp::Named("lambda")=out.lambda,Rcpp::Named("gap_hint")=out.gaps,
    Rcpp::Named("newton_steps")=out.steps,Rcpp::Named("extended_polish")=out.rescue,
    Rcpp::Named("nonzero_screen")=out.outside,Rcpp::Named("workers")=out.used);
}
