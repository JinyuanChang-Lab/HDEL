#include "pcg_solver.h"

void print_pcg_state(const PCGState& state, const std::string& prefix = "") {
  using namespace Rcpp;

  Rcout << "======== PCG State ========\n";
  if (!prefix.empty()) Rcout << prefix << "\n";

  Rcout << "iters   : " << state.iters << "\n";
  Rcout << "flag    : " << state.flag  << "\n";

  Rcout << "‣ norm(x): " << arma::norm(state.x, 2) << "\n";
  Rcout << "‣ norm(r): " << arma::norm(state.r, 2) << "\n";
  Rcout << "‣ norm(z): " << arma::norm(state.z, 2) << "\n";
  Rcout << "‣ norm(p): " << arma::norm(state.p, 2) << "\n";
  Rcout << "‣ norm(q): " << arma::norm(state.q, 2) << "\n";

  int k = std::min<std::size_t>(5, state.x.n_elem);
  Rcout << "‣ x.head(" << k << "): " << state.x.head(k).t();
  Rcout << "‣ r.head(" << k << "): " << state.r.head(k).t();
  Rcout << "‣ z.head(" << k << "): " << state.z.head(k).t();
  Rcout << "‣ p.head(" << k << "): " << state.p.head(k).t();
  Rcout << "‣ q.head(" << k << "): " << state.q.head(k).t();
  Rcout << "===========================\n";
}

void pcg_solve(const arma::vec&   b,
               const std::function<arma::vec(const arma::vec&)>& Hv,
               const std::function<arma::vec(const arma::vec&)>& M,
               const double& tol,
               const SolverOpts& opt,
               PCGState& ws)
{
  const std::size_t n = b.n_elem;
  const std::size_t maxit = opt.pcg_max, maxstagsteps = 3,
        maxmsteps = std::min(std::min(floor(n/50),5.0),double(n-maxit));
  std::size_t stag = 0, moresteps = 0, kmin = 0;
  double rho = 1.0, rho_old, normr, normr_act, normrmin, alpha, beta, pq;
  const double n2b  = arma::norm(b,2);

  ws.flag = 1;
  ws.iters = 0;
  arma::vec xmin = ws.x;

  if(n2b == 0){
    ws.iters = 0;
    ws.flag = 0;
    return;
  }
  const double tolb = tol * n2b;
  ws.r = b - Hv(ws.x);
  normr = arma::norm(ws.r, 2);
  normr_act = normr;
  if(normr <= tolb){
    ws.iters = 0;
    ws.flag = 0;
    return;
  }

  normrmin = normr;
  for(std::size_t k = 1; k <= maxit; ++k){
    ws.z = M(ws.r);
    if(!ws.z.is_finite()){
      ws.flag=2;
      ws.iters = k;
      break;
    }
    rho_old = rho;
    rho = arma::dot(ws.r, ws.z);
    if((rho == 0) || std::isinf(rho))
    {
      ws.flag = 4;
      ws.iters = k;
      break;
    }
    if(k == 1) ws.p = ws.z;
    else{
      beta = rho / rho_old;
      if((beta == 0) || std::isinf(beta)){ ws.flag = 4; ws.iters = k; break;}
      ws.p = ws.z + beta * ws.p;
    }
    ws.q = Hv(ws.p);
    pq = arma::dot(ws.p, ws.q);
    if (pq <= 0 || !std::isfinite(pq)) {ws.flag = 4; ws.iters =k; break;}
    else alpha = rho / pq;
    if (!std::isfinite(alpha)){ws.flag = 4; ws.iters =k; break;}
    if((arma::norm(ws.p, 2)*std::abs(alpha)) < 2e-16*arma::norm(ws.x,2)) stag++;
    else stag = 0;

    ws.x += alpha * ws.p;
    ws.r -= alpha * ws.q;
    normr = arma::norm(ws.r, 2);
    normr_act = normr;

    if(normr<=tolb || stag >=maxstagsteps || moresteps){
      ws.r = b - Hv(ws.x);
      normr_act = arma::norm(ws.r, 2);
      if(normr_act <= tolb){ws.flag = 0; ws.iters = k; break;}
      if(stag >= maxstagsteps || moresteps) stag=0;
      if(++moresteps >= maxmsteps){ws.flag = 3; ws.iters = k; break;}
      }
    if (normr_act < normrmin){ normrmin = normr_act; xmin = ws.x; kmin = k;}
    if(stag >= maxstagsteps){ws.flag=3; ws.iters = k; break;}
    ws.iters = k;
    }
  if(ws.flag == 0) {
  return;}
  else{
    arma::vec r_comp = b - Hv(xmin);
    if(arma::norm(r_comp, 2) <= normr_act){
      ws.x = xmin;
      ws.iters = kmin;
    }
  }
}
