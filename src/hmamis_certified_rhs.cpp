#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cfenv>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include "parallel_fenv.h"
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::plugins(cpp11, openmp)]]
namespace {
using Real = long double;
const Real inf = std::numeric_limits<Real>::infinity();
struct I { Real lo, hi; };
constexpr double direct_ratio_box=16;
Real dn(Real x) { volatile Real y=x; return std::nextafter(y,-inf); }
Real up(Real x) { volatile Real y=x; return std::nextafter(y,inf); }
I p(Real x) { return {x,x}; }
I out(Real a,Real b) { return {dn(a),up(b)}; }
I operator+(I a,I b) { return out(a.lo+b.lo,a.hi+b.hi); }
I operator-(I a,I b) { return out(a.lo-b.hi,a.hi-b.lo); }
I operator-(I a) { return {-a.hi,-a.lo}; }
I operator*(I a,I b) {
  const Real q[]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
  return out(*std::min_element(q,q+4),*std::max_element(q,q+4));
}
I operator/(I a,I b) {
  if(!(b.lo>0)) throw std::runtime_error("RHS enclosure encountered a nonpositive denominator");
  return a*out(1/b.hi,1/b.lo);
}
I sq(I a) {
  const Real big=std::max(std::abs(a.lo),std::abs(a.hi));
  const Real small=a.lo*a.hi<=0 ? 0 : std::min(std::abs(a.lo),std::abs(a.hi));
  return {small==0 ? 0 : dn(small*small),up(big*big)};
}
I constants(Real x) {return out(x,x);}
I pi() {return constants(3.1415926535897932384626433832795028841971693993751L);}
I root(I a) {
  if(!(a.lo>=0) || !std::isfinite(a.hi)) throw std::runtime_error("Invalid RHS square-root enclosure");
  Real lo=std::sqrt(a.lo), hi=std::sqrt(a.hi);
  if(lo>0) while(up(lo*lo)>a.lo) lo=dn(lo);
  if(hi>0) while(dn(hi*hi)<a.hi) hi=up(hi);
  return {lo,hi};
}

I exp_point(Real x) {
  // e > 2 gives this simple outward tail bound.
  if(x<=-256) return {0,std::ldexp(1.0L,-256)};
  if(!std::isfinite(x) || x>8000) throw std::runtime_error("RHS exponent outside the supported certified range");
  if(x==0) return p(1);
  int k=0;
  Real s=x;
  while(std::abs(s)>0.125L) {s*=0.5L;++k;}
  static const std::array<I,19> inv=[] {
    std::array<I,19> v{};
    for(int j=1;j<=18;++j) v[j]=out(1/static_cast<Real>(j),1/static_cast<Real>(j));
    return v;
  }();
  I series=p(1);
  for(int j=18;j>0;--j) series=p(1)+p(s)*series*inv[j];
  // Taylor tail < 2*(1/8)^19/19! < 1e-33.
  series=series+I{-1e-33L,1e-33L};
  while(k-->0) series=sq(series);
  return series;
}
I expo(I x) {
  auto lo=exp_point(x.lo),hi=exp_point(x.hi);
  return {lo.lo,hi.hi};
}
I log_point(Real x) {
  if(!(x>0) || !std::isfinite(x)) throw std::runtime_error("RHS log received a nonpositive lower bound");
  if(x==1) return p(0);
  int exponent=0;
  Real m=std::frexp(x,&exponent);
  if(m<0.75L){m*=2;--exponent;}
  I ratio=(p(m)-p(1))/(p(m)+p(1)), square=sq(ratio), poly=p(0);
  static const std::array<I,32> inv=[] {
    std::array<I,32> v{};
    for(int j=0;j<32;++j) v[j]=p(1)/p(2*j+1);
    return v;
  }();
  for(int k=31;k>=0;--k) poly=inv[k]+square*poly;
  // The remaining atanh series is < 1e-44 at |ratio| <= 1/5.
  return p(2)*ratio*poly+I{-1e-44L,1e-44L}+
    p(exponent)*constants(0.693147180559945309417232121458176568075500134360L);
}
I logarithm(I x) {return {log_point(x.lo).lo,log_point(x.hi).hi};}

bool valid(I x);

// Sum positive terms represented by their log enclosures.
template<class It> I log_sum(It begin,It end) {
  if(begin==end) throw std::runtime_error("Empty log sum");
  Real shift=-inf;
  for(auto it=begin;it!=end;++it) {
    if(!valid(*it)) throw std::runtime_error("Nonfinite log term");
    shift=std::max(shift,it->hi);
  }
  I total=p(0);
  for(auto it=begin;it!=end;++it) total=total+expo(*it-p(shift));
  return p(shift)+logarithm(total);
}

I log_add(I a,I b) {
  const I terms[]={a,b};
  return log_sum(std::begin(terms),std::end(terms));
}

I legendre(int order,I x) {
  if(order==0) return p(1);
  if(x.lo>0.55L) {
    // Use the binomial expansion near x=1 to avoid interval inflation.
    std::array<std::uint64_t,17> a{};
    a[0]=1;
    for(unsigned k=0;k<static_cast<unsigned>(order);++k)
      a[k+1]=a[k]*(order-k)*(order+k+1)/((k+1)*(k+1));
    const I u=(x-p(1))/p(2);
    I y=p(a[order]);
    for(int k=order-1;k>=0;--k) y=p(a[k])+u*y;
    return y;
  }
  I a=p(1), b=x;
  for(int n=2;n<=order;++n) {
    I next=(p(2*n-1)*x*b-p(n-1)*a)/p(n);
    a=b;b=next;
  }
  return b;
}
int sign(I x) {return x.lo>0 ? 1 : x.hi<0 ? -1 : 0;}

struct Gauss16 {
  std::array<I,8> roots, weights;
  Gauss16() {
    const Real guess[]={0.095012509837637440185319335424958L,
      0.281603550779258913230460501460496L,0.458016777657227386342419442983577L,
      0.617876244402643748446671764048791L,0.755404408355003033895101194847442L,
      0.865631202387831743880467897712393L,0.944575023073232576077988415534608L,
      0.989400934991649932596154173450333L};
    for(unsigned j=0;j<8;++j){
      Real radius=8*std::numeric_limits<Real>::epsilon();
      I r; bool ok=false;
      for(int i=0;i<16;++i,radius*=2) {
        r=out(guess[j]-radius,guess[j]+radius);
        int a=sign(legendre(16,p(r.lo))),b=sign(legendre(16,p(r.hi)));
        if(a*b==-1){ok=true;break;}
      }
      // Bracket all eight positive roots and use symmetry for the rest.
      if(!ok || !(r.lo>0) || !(r.hi<1) || (j && !(roots[j-1].hi<r.lo)))
        Rcpp::stop("Could not certify Gauss-Legendre roots");
      roots[j]=r;
      // Bound P_15 from its midpoint and the bracket's derivative enclosure.
      const Real middle=r.lo+(r.hi-r.lo)/2;
      const I derivative=p(15)*(legendre(14,r)-r*legendre(15,r))/(p(1)-sq(r));
      const I p15=legendre(15,p(middle))+derivative*(r-p(middle));
      weights[j]=p(2)*(p(1)-sq(r))/(p(256)*sq(p15));
    }
  }
  template<class F,class M>
  I integrate(int left,int right,const F& f,const M& bound) const {
    const I h=p(0.125L);
    I total=p(0);
    for(int q=left*4;q<right*4;++q) {
      const Real mid=(2*q+1)/8.0L;
      const Real envelope=bound(mid);
      // On the disk |z-mid| <= 1/2 the Taylor remainder from
      // degree 32 onward is bounded by M*(1/4)^32/(1-1/4).
      // The integral and the positive Gauss rule have weights 2h each.
      const Real err=up(std::ldexp(envelope,-64));
      I sum=p(0);
      for(unsigned j=0;j<8;++j){
        const I off=h*roots[j];
        sum=sum+weights[j]*(f(p(mid)-off)+f(p(mid)+off));
      }
      total=total+h*sum+I{-err,err};
    }
    return total;
  }
};

I mills(I z) {
  // I_j = int t^j exp(-zt - t^2/2) dt. Integration by parts yields
  // I_0=1/(z+r_1), r_j=j/(z+r_{j+1}), 0<=r_{j+1}<=(j+1)/z.
  I r={0,(p(97)/z).hi};
  for(int j=96;j>=1;--j) r=p(j)/(z+r);
  return p(1)/(z+r);
}

struct DensityNode {
  I scale, decay, inverse_denominator;
};

struct DensityPanel {
  std::array<DensityNode,16> nodes;
  I envelope_scale, envelope_decay, inverse_envelope_denominator;
};

struct DensityLattice {
  int left, right;
  std::vector<DensityPanel> panels;
};

struct Rhs {
  I tau,slab,B,a,k,q,sqrt2pi,constant,normal;
  Gauss16 quad;
  Rhs(double tau_,double slab_,double B_):
    tau(p(tau_)),slab(p(slab_)),B(p(B_)),a(sq(tau/slab)),k(B/slab),q(tau/B),
    sqrt2pi(root(p(2)*pi())),constant(p(2)/(pi()*sqrt2pi*tau)) {
    if(k.lo<1 || q.hi>1.001L) Rcpp::stop("Certified RHS density requires B/slab >= 1 and tau/B <= 1");
    normal=normalization();
  }
  I normalization() const {
    const auto e=[&](I v) {
      const I s=sq(k)+sq(v);
      return expo(-s/p(2))*mills(root(s))/(sqrt2pi*(p(1)+sq(q*v)));
    };
    const auto m=[&](Real mid){
      // Phi(-z)=exp(-z^2/2)*I_0(z)/sqrt(2pi).
      // On the disk Re(z^2)>=k^2+max(mid-1/2,0)^2-1/4>0,
      // Re(z)>=sqrt(Re(z^2)), and |I_0(z)|<=1/Re(z).
      const I s=sq(k)+sq(p(std::max(mid-0.5L,0.0L)))-p(0.25L);
      return (expo(-s/p(2))/(sqrt2pi*root(s)*(p(1)-sq(q)*p(0.25L)))).hi;
    };
    const I factor=p(4)*tau/(pi()*B);
    const I tail=factor*expo(-(sq(k)+p(144))/p(2))/(sqrt2pi*p(144));
    return p(1)-(factor*quad.integrate(0,12,e,m)+I{0,tail.hi});
  }
  std::pair<int,int> cutoffs(double x) const {
    // Tail bounds use the exact integer cutoffs, not their approximate logs.
    const Real location=std::log(static_cast<Real>(x))-std::log(tau.lo);
    const int L=static_cast<int>(std::floor(location-4));
    const int T=static_cast<int>(std::ceil(
      std::max({0.0L,std::log(slab.lo)-std::log(tau.lo),location})+40));
    return {L,T};
  }
  DensityNode density_node(I t) const {
    const I u=expo(p(2)*t);
    const I denominator=p(1)+u;
    return {root(p(1)+a*u),expo(-p(2)*t),out(1/denominator.hi,1/denominator.lo)};
  }
  DensityLattice density_lattice(int L,int T) const {
    DensityLattice lattice{L,T,std::vector<DensityPanel>(4*(T-L))};
    const I h=p(0.125L);
    for(int q=4*L;q<4*T;++q) {
      if((q-4*L)%16==0) Rcpp::checkUserInterrupt();
      const Real mid=(2*q+1)/8.0L;
      auto& panel=lattice.panels[q-4*L];
      const I high=expo(p(2*mid+1)), low=expo(p(2*mid-1));
      const I denominator=p(1)+p(0.5L)*low;
      panel.envelope_scale=root(p(1)+a*high);
      panel.envelope_decay=expo(p(-2*mid-1));
      panel.inverse_envelope_denominator=out(1/denominator.hi,1/denominator.lo);
      for(unsigned j=0;j<8;++j) {
        const I off=h*quad.roots[j];
        panel.nodes[2*j]=density_node(p(mid)-off);
        panel.nodes[2*j+1]=density_node(p(mid)+off);
      }
    }
    return lattice;
  }
  I density(double x,const DensityLattice* lattice=nullptr,bool* reused=nullptr) const {
    const I d=p(x)/slab, sx=p(x)/tau, b=sq(sx)/p(2);
    const auto cuts=cutoffs(x);
    const int L=cuts.first,T=cuts.second;
    const auto e=[&](I t){
      const I u=expo(p(2)*t);
      // Evaluate exp(-2t) directly when exp(2t) may enclose zero.
      return root(p(1)+a*u)*expo(-b*expo(-p(2)*t))/(p(1)+u);
    };
    const auto m=[&](Real mid){
      // cos(2 Im z)>=1/2 for |Im z|<=1/2, bounding real
      // parts of both exponentials and keeping the square root analytic.
      const I high=expo(p(2*mid+1)), low=expo(p(2*mid-1));
      return (root(p(1)+a*high)*expo(-p(0.5L)*b*expo(p(-2*mid-1)))/
              (p(1)+p(0.5L)*low)).hi;
    };
    const I scale=tau/slab, inner=b*expo(p(-2*L));
    const I left=(p(1)+scale*expo(p(L)))*expo(-inner)/(p(2)*inner);
    const I right=p(0.5L)*expo(p(-2*T))+scale*expo(p(-T));
    const bool cached=lattice && L>=lattice->left && T<=lattice->right;
    if(reused) *reused=cached;
    I middle;
    if(cached) {
      const I h=p(0.125L), envelope_b=-p(0.5L)*b;
      middle=p(0);
      for(int q=4*L;q<4*T;++q) {
        const auto& panel=lattice->panels[q-4*lattice->left];
        const Real envelope=(panel.envelope_scale*expo(envelope_b*panel.envelope_decay)*
                             panel.inverse_envelope_denominator).hi;
        const Real err=up(std::ldexp(envelope,-64));
        I sum=p(0);
        const auto term=[&](const DensityNode& node) {
          return node.scale*expo(-b*node.decay)*node.inverse_denominator;
        };
        for(unsigned j=0;j<8;++j)
          sum=sum+quad.weights[j]*(term(panel.nodes[2*j])+term(panel.nodes[2*j+1]));
        middle=middle+h*sum+I{-err,err};
      }
    } else middle=quad.integrate(L,T,e,m);
    const I integral=middle+I{0,(left+right).hi};
    return logarithm(constant)-sq(d)/p(2)+logarithm(integral)-logarithm(normal);
  }
};

double lower64(Real v) {
  double d=static_cast<double>(v);
  return static_cast<Real>(d)>v ? std::nextafter(d,-std::numeric_limits<double>::infinity()) : d;
}
double upper64(Real v) {
  double d=static_cast<double>(v);
  return static_cast<Real>(d)<v ? std::nextafter(d,std::numeric_limits<double>::infinity()) : d;
}
} // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_rhs_enclosure_trial(Rcpp::NumericVector x,double tau,
                                     double slab=1,double bound=4,double tol=1e-12) {
#ifdef __FAST_MATH__
  Rcpp::stop("RHS enclosures cannot be used with fast-math");
#endif
  if(std::numeric_limits<Real>::radix!=2 || std::numeric_limits<Real>::digits<64 ||
     std::fegetround()!=FE_TONEAREST)
    Rcpp::stop("Certified RHS density requires round-to-nearest and at least 64 binary mantissa bits");
  volatile Real one=1, ulp=std::ldexp(1.0L,1-std::numeric_limits<Real>::digits);
  volatile Real precision_probe=one+ulp;
  if(precision_probe-one!=ulp)
    Rcpp::stop("The active floating-point environment does not preserve the wide mantissa");
  if(!std::isfinite(tau) || tau<1e-12 || !std::isfinite(slab) || slab<=0 ||
     !std::isfinite(bound) || bound<=0 || !std::isfinite(tol) || tol<=0)
    Rcpp::stop("Invalid RHS enclosure inputs");
  const Rhs prior(tau,slab,bound);
  const I normlog=logarithm(prior.normal);
  const double nl=lower64(prior.normal.lo),nh=upper64(prior.normal.hi);
  if(!(nl>0) || !(normlog.hi-normlog.lo<=tol/16))
    Rcpp::stop("RHS normalizer error exceeds budget");
  Rcpp::NumericVector lower(x.size()),upper(x.size());
  Rcpp::CharacterVector status(x.size());
  for(R_xlen_t j=0;j<x.size();++j) {
    if(j%8==0) Rcpp::checkUserInterrupt();
    const double v=std::abs(x[j]);
    if(!std::isfinite(v)) Rcpp::stop("Nonfinite RHS point");
    if(v>bound) {lower[j]=upper[j]=-std::numeric_limits<double>::infinity();status[j]="outside_box";continue;}
    if(v==0) {lower[j]=upper[j]=0;status[j]="zero_representative";continue;}
    const I b=prior.density(v);
    lower[j]=lower64(b.lo);upper[j]=upper64(b.hi);
    if(!std::isfinite(lower[j]) || !std::isfinite(upper[j]) || lower[j]>upper[j] ||
      static_cast<Real>(upper[j])-lower[j]>tol/4)
      Rcpp::stop("RHS point log-density error at index %d (x=%.17g, width=%.17g, limit=%.17g)",
        static_cast<int>(j+1),v,static_cast<double>(upper[j]-lower[j]),tol/4);
    status[j]="enclosed";
  }
  return Rcpp::List::create(Rcpp::Named("lower")=lower,Rcpp::Named("upper")=upper,
    Rcpp::Named("status")=status,Rcpp::Named("normalizer")=Rcpp::NumericVector::create(nl,nh));
}

namespace {
constexpr unsigned terms = 16;
using Polynomial = std::array<I,terms>;

Real magnitude(I x) { return std::max(std::abs(x.lo),std::abs(x.hi)); }

bool valid(I x) { return std::isfinite(x.lo) && std::isfinite(x.hi) && x.lo<=x.hi; }

I rhs_rate(const Rhs& prior,I t) {
  return p(0.5L)/sq(prior.slab) + expo(-p(2)*t)/(p(2)*sq(prior.tau));
}

I positive_power(I x,unsigned k) {
  I result=p(1);
  while(k){if(k&1) result=result*x; k>>=1; if(k) x=sq(x);}
  return result;
}

I rhs_tail(const Rhs& prior,I s,int L,int T) {
  const I scale=prior.tau/prior.slab;
  const I cut=s*expo(p(-2*L))/(p(2)*sq(prior.tau));
  const I left=(p(1)+scale*expo(p(L)))*expo(-cut)/(p(2)*cut);
  const I right=p(0.5L)*expo(p(-2*T))+scale*expo(p(-T));
  return expo(-s/(p(2)*sq(prior.slab)))*(left+right);
}

struct Cell {
  Real left=0,right=0,middle=0,half=0,rem=0;
  Polynomial coef{};
  std::array<double,terms> quick_lo{},quick_hi{};
  double quick_rem=0;
  unsigned visitors=0;
  bool attempted=false, ready=false, closed_remainder=false;
};

I rhs_analytic_upper(const Rhs& prior,I s) {
  // Set q=exp(-t) and b=s/(2*tau^2). Using sqrt(1+z^2)<=1+z
  // leaves 1/2*integral exp(-b*u)/(1+u) du (u=q^2), and
  // tau/slab*integral exp(-b*q^2)/(1+q^2) dq.
  const I b=s/(p(2)*sq(prior.tau));
  // For the first integral split at 1/b, or drop the divisor.
  const I log_cap=logarithm(p(1)+p(1)/b)+expo(p(-1));
  const I term1=p(.5L)*I{0,std::min(log_cap.hi,(p(1)/b).hi)};
  // For the second drop the Gaussian or the divisor.
  const I gauss=root(pi())/(p(2)*root(b));
  const I term2=prior.tau/prior.slab*I{0,std::min((pi()/p(2)).hi,gauss.hi)};
  return prior.constant/prior.normal*expo(-s/(p(2)*sq(prior.slab)))*(term1+term2);
}

bool build_cell(Cell& cell,const Rhs& prior,bool closed,double tol) {
  // F(s)=density(sqrt(s)) is an integral of A(t)*exp(-s*v(t)),
  // where A(t)>=0 and v(t)=1/(2*sigma(t)^2)>0. Compute the
  // positive Taylor magnitudes together at the same certified nodes.
  const I m=p(cell.middle), h=p(cell.half);
  const Real cut_location=std::log(cell.middle/2)/2-std::log(prior.tau.lo);
  const int L=static_cast<int>(std::floor(cut_location-4));
  const int T=static_cast<int>(std::ceil(
    std::max({0.0L,std::log(prior.slab.lo)-std::log(prior.tau.lo),cut_location})+40));
  const I pref=prior.constant/prior.normal;
  const I tail=rhs_tail(prior,m/p(2),L,T);

  auto kernel=[&](I t,Polynomial& dest) {
    I u=expo(p(2)*t), rate=rhs_rate(prior,t);
    I current=root(p(1)+prior.a*u)*expo(-m*rate)/(p(1)+u);
    const I factor=h*rate;
    dest[0]=current;
    for(unsigned j=1;j<terms;++j) {
      current=current*factor/p(j);
      dest[j]=current;
    }
  };
  Polynomial total{};
  for(int q=L*4;q<T*4;++q) {
    const Real t=(2*q+1)/8.0L;
    // On the radius-1/2 complex disk the integrand is analytic.
    // Bound the real part of v below, and |v| above, separately.
    const I upper_e=expo(p(2*t+1)),lower_e=expo(p(2*t-1));
    const I base_rate=p(0.5L)/sq(prior.slab);
    const I min_rate=base_rate+expo(p(-2*t-1))/(p(4)*sq(prior.tau));
    const I max_rate=rhs_rate(prior,p(t-0.5L));
    I env=root(p(1)+prior.a*upper_e)*expo(-m*min_rate)/(p(1)+p(0.5L)*lower_e);
    Polynomial panel{};
    for(unsigned j=0;j<8;++j){
      const I off=p(0.125L)*prior.quad.roots[j];
      Polynomial a{},b{};
      kernel(p(t)-off,a);kernel(p(t)+off,b);
      for(unsigned k=0;k<terms;++k)
        panel[k]=panel[k]+prior.quad.weights[j]*(a[k]+b[k]);
    }
    for(unsigned k=0;k<terms;++k){
      if(k) env=env*h*max_rate/p(k);
      const Real err=up(std::ldexp(env.hi,-64));
      total[k]=total[k]+p(0.125L)*panel[k]+I{-err,err};
    }
  }
  for(unsigned k=0;k<terms;++k) {
    // e^(-m*v)*(h*v)^k/k! <= (2h/m)^k e^(-m*v/2)
    // bounds both omitted tails without an inaccurate comparison rule.
    const I tail_k=positive_power(p(2)*h/m,k)*tail;
    I v=pref*(total[k]+I{0,tail_k.hi});
    if(!valid(v) || v.hi<=0) return false;
    v.lo=std::max(0.0L,v.lo);
    cell.coef[k]=v;
  }
  // For |s-m|<=h the exponential Taylor remainder is bounded
  // by (h/rho)^16 F(m-h-rho), with rho=left/2. All coefficients
  // are for the *normalized*, unchanged bounded density.
  const I rho=p(cell.left/2);
  const I factor=positive_power(h/rho,terms);
  if(closed) {
    const I err=factor*rhs_analytic_upper(prior,rho);
    // For |u|<=1 the constant minus the sum of all other upper
    // coefficient bounds is a valid conservative lower bound.
    I lower=cell.coef[0];
    for(unsigned j=1;j<terms;++j)lower=lower-p(cell.coef[j].hi);
    if(valid(err)&&lower.lo>0&&err.hi<(p(tol)/p(32)*p(lower.lo)).lo){
      cell.rem=err.hi;
      cell.closed_remainder=true;
      return true;
    }
  }
  // Evaluate F(left/2) conservatively via a rounded selector x
  // whose squared value is <= left/2; F is nonincreasing in s.
  const double x=lower64(root(rho).lo);
  if(!(x>0)) return false;
  const I reference=expo(prior.density(x));
  const I err=factor*reference;
  if(!valid(err)||err.lo<0) return false;
  cell.rem=err.hi;
  return true;
}

I evaluate_cell(const Cell& cell,I x2) {
  I u=(x2-p(cell.middle))/p(cell.half);
  // The caller has already certified membership in the exact cell.
  u.lo=std::max(-1.0L,u.lo);u.hi=std::min(1.0L,u.hi);
  I value=cell.coef.back();
  for(int j=terms-2;j>=0;--j) value=cell.coef[j]-u*value;
  const I f=value+I{-cell.rem,cell.rem};
  if(!valid(f) || f.lo<=0) return {inf,-inf};
  return logarithm(f);
}

struct Cache {
  static constexpr int first_exponent=-72;
  static int upper_exponent(double bound) {
    if (bound <= 4) return 3;
    int exponent = 0;
    const double mantissa = std::frexp(bound, &exponent);
    return std::min(1023, 2 * exponent - (mantissa == 0.5 ? 3 : 1));
  }
  Rhs prior;
  double box,tol;
  int last_exponent;
  unsigned activation,capacity;
  int build_workers,peak_build_workers=1;
  bool fast_queries,analytic_remainder;
  std::map<int,Cell> cells;
  // Index stable map entries by their fixed dyadic keys.
  std::vector<Cell*> cell_index;
  unsigned direct_capacity;
  int direct_workers,peak_direct_workers=1;
  std::unordered_map<uint64_t,std::array<double,2>> direct_points;
  std::unordered_map<uint64_t,std::array<double,2>> prefetched;
  std::unordered_map<uint64_t,I> log_tail_points;
  uint64_t memo_hits=0,direct_integrations=0,prefetched_integrations=0,prefetch_hits=0;
  std::unique_ptr<const DensityLattice> density_nodes;
  bool density_nodes_attempted=false;
  uint64_t density_node_reuses=0;
  double density_node_setup_seconds=0;
  Cache(double tau,double slab,double bound,double tolerance,unsigned count,unsigned max_cells,
        int workers,bool fast,bool closed,unsigned memo_size,int direct_threads):
    prior(tau,slab,bound),box(bound),tol(tolerance),last_exponent(upper_exponent(bound)),
    activation(count),capacity(max_cells),
    build_workers(workers),fast_queries(fast),analytic_remainder(closed),
    cell_index(8 * (last_exponent - first_exponent + 1), nullptr),
    direct_capacity(memo_size),direct_workers(direct_threads) {}

  void prepare_density_nodes() {
    if(density_nodes_attempted) return;
    density_nodes_attempted=true;
    const int left=-32,right=prior.cutoffs(box).second;
    if(right<=left || right-left>144) return;
    const auto start=std::chrono::steady_clock::now();
    try { density_nodes.reset(new DensityLattice(prior.density_lattice(left,right))); }
    catch(const std::runtime_error&) { /* Excluded points retain direct quadrature. */ }
    density_node_setup_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  }

  Cell* select(double x,I x2,bool create=true) {
    const double approx=x*x;
    if(!std::isfinite(approx)||approx<=0) return nullptr;
    int exponent=0;
    const double part=std::frexp(approx,&exponent);
    --exponent;
    const int index=std::min(7,static_cast<int>((part*2-1)*8));
    if(exponent<first_exponent || exponent>last_exponent || index<0) return nullptr;
    const int key=exponent*8+index;
    Cell*& entry=cell_index[(exponent-first_exponent)*8+index];
    const Real left=entry ? entry->left : std::ldexp(1+index/8.0L,exponent);
    const Real right=entry ? entry->right : std::ldexp(1+(index+1)/8.0L,exponent);
    // In particular, rounded classification is not enough at a boundary.
    if(x2.lo<left || x2.hi>right) return nullptr;
    if(!entry) {
      if(!create||cells.size()>=capacity) return nullptr;
      Cell c;
      c.left=left;c.right=right;c.middle=(left+right)/2;c.half=(right-left)/2;
      entry=&cells.emplace(key,c).first->second;
    }
    return entry;
  }
};

bool rhs_rounding_ok() {
  if(std::numeric_limits<Real>::radix!=2 || std::numeric_limits<Real>::digits<64 ||
     std::fegetround()!=FE_TONEAREST) return false;
  volatile Real one=1,ulp=std::ldexp(1.0L,1-std::numeric_limits<Real>::digits);
  volatile Real probe=one+ulp;
  return probe-one==ulp;
}

void cache_environment() {
#ifdef __FAST_MATH__
  Rcpp::stop("RHS enclosures cannot be used with fast-math");
#endif
  if(!rhs_rounding_ok()) Rcpp::stop("RHS cache requires round-to-nearest extended binary precision");
}

bool output(I f,double tol,double& lo,double& hi) {
  if(!valid(f))return false;
  lo=lower64(f.lo);hi=upper64(f.hi);
  return std::isfinite(lo)&&std::isfinite(hi)&&lo<=hi&&
    up(static_cast<Real>(hi)-lo)<=tol;
}

Cache& get_cache(SEXP handle) {
  cache_environment();
  if(TYPEOF(handle)!=EXTPTRSXP || !Rf_inherits(handle,"hdel_rhs_cache_trial") ||
     R_ExternalPtrTag(handle)!=Rf_install("hdel_rhs_cache_trial_state"))
    Rcpp::stop("Not an RHS cache handle");
  Rcpp::XPtr<Cache> c(handle);
  if(c.get()==nullptr)Rcpp::stop("RHS cache has expired");
  return *c;
}

void prepare_cell(Cell& cell,const Cache& cache) {
  cell.attempted=true;
  try {
    cell.ready=build_cell(cell,cache.prior,cache.analytic_remainder,cache.tol);
    if(cell.ready&&cache.fast_queries){
      for(unsigned j=0;j<terms;++j){
        cell.quick_lo[j]=lower64(cell.coef[j].lo);
        cell.quick_hi[j]=upper64(cell.coef[j].hi);
      }
      cell.quick_rem=upper64(cell.rem);
    }
  } catch(const std::runtime_error&) {cell.ready=false;}
}

struct RhsResult {
  Real lo,hi;
  const char* route;
  bool inverse=false;
  RhsResult(Real l,Real h,const char* r,bool iv=false):lo(l),hi(h),route(r),inverse(iv) {}
};

bool fast_cached(const Cell& cell,I x2,double budget,bool inverse,double& lo,double& hi);

uint64_t exact_key(double x) {
  uint64_t key=0;
  std::memcpy(&key,&x,sizeof(key));
  return key;
}

bool cached_density(const Cache& c,const Cell& cell,I x2,double fraction,
                    bool need_inverse,double& lo,double& hi,bool& inverse) {
  if(!cell.ready) return false;
  const double budget=c.tol/4*fraction;
  if(c.fast_queries&&fast_cached(cell,x2,budget,need_inverse,lo,hi)) {
    inverse=need_inverse;
    return true;
  }
  inverse=false;
  try { return output(evaluate_cell(cell,x2),budget,lo,hi); }
  catch(const std::runtime_error&) { return false; }
}

RhsResult lookup(Cache& c,double v,double fraction,unsigned& built,unsigned& rejected,
                 bool need_inverse=false) {
  if(!std::isfinite(v))Rcpp::stop("Nonfinite RHS point");
  if(v==0)return {0,0,"zero_representative"};
  if(v>c.box) return {-std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity(),"outside_box"};
  double lo=0,hi=0;
  const I x2=sq(p(v));
  Cell* cell=c.select(v,x2);
  const char* path=cell ? "direct_cold" : "direct_uncovered";
  if(cell && !cell->attempted && ++cell->visitors>=c.activation){
    prepare_cell(*cell,c);
    if(cell->ready)++built;
  }
  bool inverse=false;
  if(cell&&cached_density(c,*cell,x2,fraction,need_inverse,lo,hi,inverse))
    return {lo,hi,"cache",inverse};
  if(cell&&cell->attempted){path="direct_uncertified_cache";++rejected;}
  // Reuse direct tol/4 bounds only for identical binary64 |theta|.
  // Cell visitation and interpolation decisions are unchanged.
  uint64_t key=0;
  if(c.direct_capacity) {
    key=exact_key(v);
    const auto previous=c.direct_points.find(key);
    if(previous!=c.direct_points.end()) {
      ++c.memo_hits;
      return {previous->second[0],previous->second[1],path};
    }
    const auto prepared=c.prefetched.find(key);
    if(prepared!=c.prefetched.end()) {
      ++c.prefetch_hits;
      if(c.direct_points.size()<c.direct_capacity)
        c.direct_points.emplace(key,prepared->second);
      return {prepared->second[0],prepared->second[1],path};
    }
  }
  ++c.direct_integrations;
  if(c.direct_integrations>=16) c.prepare_density_nodes();
  bool reused=false;
  if(!output(c.prior.density(v,c.density_nodes.get(),&reused),c.tol/4,lo,hi))
    Rcpp::stop("Direct RHS fallback error exceeds the same point budget");
  c.density_node_reuses+=reused;
  if(c.direct_points.size()<c.direct_capacity)
    c.direct_points.emplace(key,std::array<double,2>{{lo,hi}});
  return {lo,hi,path};
}

bool rhs_log_tail(const Cache& c,double x) {
  return c.box>direct_ratio_box && x>direct_ratio_box*c.prior.slab.lo;
}

RhsResult lookup_log(Cache& c,double x,unsigned& built,unsigned& rejected) {
  if(!rhs_log_tail(c,x)) return lookup(c,x,1,built,rejected,false);
  if(!std::isfinite(x)||x>=c.box) Rcpp::stop("RHS tail point outside the open box");
  const auto key=exact_key(x);
  const auto previous=c.log_tail_points.find(key);
  if(previous!=c.log_tail_points.end()){
    ++c.memo_hits;
    return {previous->second.lo,previous->second.hi,"direct_log_tail"};
  }
  ++c.direct_integrations;
  if(c.direct_integrations>=16) c.prepare_density_nodes();
  bool reused=false;
  // Do not round a large negative log density to binary64 before using it.
  const I value=c.prior.density(x,c.density_nodes.get(),&reused);
  if(!valid(value)||up(value.hi-value.lo)>c.tol/4)
    Rcpp::stop("Direct RHS log tail exceeds the same point budget");
  c.density_node_reuses+=reused;
  if(c.log_tail_points.size()<c.direct_capacity)
    c.log_tail_points.emplace(key,value);
  return {value.lo,value.hi,"direct_log_tail"};
}
} // namespace

// [[Rcpp::export(rng = false)]]
bool hmamis_rhs_native_available() {
#ifdef __FAST_MATH__
  return false;
#else
  return rhs_rounding_ok() && std::numeric_limits<double>::is_iec559 &&
    std::numeric_limits<double>::digits == 53 && sizeof(double) == sizeof(uint64_t);
#endif
}

// Every cache handle is tied to one immutable prior and error budget.
// [[Rcpp::export(rng = false)]]
SEXP hmamis_rhs_cache_trial(double tau,double slab=1,double bound=4,
                             double tol=1e-12,int activation=16,int capacity=640,
                             int build_workers=1,bool fast_queries=false,bool analytic_remainder=false,
                             int direct_capacity=0,int direct_workers=1) {
  cache_environment();
  if(!std::isfinite(tau)||tau<1e-12||!std::isfinite(slab)||slab<=0||
     !std::isfinite(bound)||bound<=0||!std::isfinite(tol)||tol<=0||
     activation<1||capacity<0||build_workers<1||
     direct_capacity<0||direct_capacity>65536||direct_workers<1||
     (direct_workers>1&&!direct_capacity))
    Rcpp::stop("Invalid RHS cache inputs");
  if((fast_queries||direct_capacity)&&(!std::numeric_limits<double>::is_iec559 ||
      std::numeric_limits<double>::digits!=53 || sizeof(double)!=sizeof(uint64_t)))
    Rcpp::stop("Fast RHS cache needs IEEE binary64");
  Rcpp::XPtr<Cache> ptr(new Cache(tau,slab,bound,tol,activation,capacity,build_workers,
                            fast_queries,analytic_remainder,static_cast<unsigned>(direct_capacity),
                            direct_workers),true,
                       Rf_install("hdel_rhs_cache_trial_state"));
  const I normlog=logarithm(ptr->prior.normal);
  if(up(normlog.hi-normlog.lo)>tol/16) Rcpp::stop("RHS normalizer error exceeds budget");
  ptr.attr("class")="hdel_rhs_cache_trial";
  return ptr;
}

// The test hook can tighten, never relax, the point budget.
// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_rhs_query_trial(SEXP handle,Rcpp::NumericVector x,
                                 double cache_budget_fraction=1) {
  Cache& c=get_cache(handle);
  if(!std::isfinite(cache_budget_fraction)||cache_budget_fraction<=0||
     cache_budget_fraction>1) Rcpp::stop("Invalid cached budget multiplier");
  Rcpp::NumericVector lower(x.size()),upper(x.size());
  Rcpp::CharacterVector route(x.size());
  unsigned built=0,rejected=0;
  for(R_xlen_t j=0;j<x.size();++j) {
    if(j%16==0)Rcpp::checkUserInterrupt();
    const auto result=lookup(c,std::abs(x[j]),cache_budget_fraction,built,rejected);
    lower[j]=result.lo;upper[j]=result.hi;route[j]=result.route;
  }
  return Rcpp::List::create(Rcpp::Named("lower")=lower,Rcpp::Named("upper")=upper,
    Rcpp::Named("route")=route,Rcpp::Named("cells_built")=built,
    Rcpp::Named("cache_rejections")=rejected,Rcpp::Named("total_cells")=c.cells.size(),
    Rcpp::Named("exact_reuses")=static_cast<double>(c.memo_hits),
    Rcpp::Named("direct_integrations")=static_cast<double>(c.direct_integrations),
    Rcpp::Named("exact_entries")=c.direct_points.size(),
    Rcpp::Named("prefetched_integrations")=static_cast<double>(c.prefetched_integrations),
    Rcpp::Named("prefetch_reuses")=static_cast<double>(c.prefetch_hits),
    Rcpp::Named("density_node_reuses")=static_cast<double>(c.density_node_reuses),
    Rcpp::Named("density_node_setup_seconds")=c.density_node_setup_seconds,
    Rcpp::Named("peak_direct_workers")=c.peak_direct_workers);
}

namespace {
using Enclosures=std::vector<I>;
double center(I a){return static_cast<double>(a.lo+(a.hi-a.lo)/2);}
Real abs_low(I a){return a.lo>0 ? a.lo : a.hi<0 ? -a.hi : 0;}

struct WeightSet { Enclosures ordinary, log; };

WeightSet normalized(const Enclosures& raw) {
  double shift=-std::numeric_limits<double>::infinity();
  for(I v:raw) {
    if(!valid(v)) Rcpp::stop("Weight input has nonfinite bounds");
    shift=std::max(shift,center(v));
  }
  const I s=p(shift);
  WeightSet ans;
  ans.ordinary.reserve(raw.size());ans.log.reserve(raw.size());
  I total=p(0);
  for(I v:raw) {
    const I w=expo(v-s);
    ans.ordinary.push_back(w);total=total+w;
  }
  if(!(total.lo>0)) Rcpp::stop("Weight total is not positively certified");
  const I log_total=logarithm(total);
  for(unsigned j=0;j<raw.size();++j) {
    I &w=ans.ordinary[j];
    w=w/total;w.lo=std::max(0.0L,w.lo);w.hi=std::min(1.0L,w.hi);
    ans.log.push_back((raw[j]-s)-log_total);
  }
  return ans;
}

I weighted_row(const Rcpp::NumericMatrix& X,int j,const Enclosures& weights) {
  const int n=X.ncol();
  const double initial=X(j,0);
  bool constant=true;
  for(int i=1;i<n;++i) if(X(j,i)!=initial){constant=false;break;}
  if(constant) return p(initial);
  I total=p(0);
  for(int i=0;i<n;++i) total=total+p(X(j,i))*weights[i];
  return total;
}

Enclosures raw_log_weights(Rcpp::NumericVector k,Rcpp::NumericVector mid,
                           Rcpp::NumericVector radius,int n,double tol) {
  if(n<1 || k.size()!=n || mid.size()!=n || radius.size()!=n ||
    !std::isfinite(tol) || tol<=0)
    Rcpp::stop("Invalid weight fixture shape or tolerance");
  Enclosures raw;
  raw.reserve(n);
  for(int i=0;i<n;++i){
    if(!std::isfinite(k[i]) || k[i]>0 || !std::isfinite(mid[i]) ||
       !std::isfinite(radius[i]) || radius[i]<0 || radius[i]>tol)
      Rcpp::stop("Invalid certified kernel or balance input");
    raw.push_back(p(k[i])-(p(mid[i])+I{-radius[i],radius[i]}));
  }
  return raw;
}

// Validate the same endpoints for every return mode.
Rcpp::RObject checked_payload(const Enclosures& x,double tol,const char* field,
                             bool details,bool keep=true) {
  Rcpp::NumericVector estimate(details||keep?x.size():0);
  Rcpp::NumericVector lower(details?x.size():0),upper(details?x.size():0);
  for(unsigned i=0;i<x.size();++i) {
    if(!valid(x[i])) Rcpp::stop("%s interval is not finite",field);
    const double lo=lower64(x[i].lo), hi=upper64(x[i].hi), m=center(x[i]);
    const Real penalty=up(std::max(static_cast<Real>(m)-lo,static_cast<Real>(hi)-m));
    if(!std::isfinite(m) || penalty>tol) Rcpp::stop("%s exceeds certified budget at index %d",
        field,static_cast<int>(i+1));
    if(details){lower[i]=lo;upper[i]=hi;}
    if(details||keep)estimate[i]=m;
  }
  if(!details)return Rcpp::RObject(keep?static_cast<SEXP>(estimate):R_NilValue);
  Rcpp::List enclosure=Rcpp::List::create(Rcpp::Named("value")=estimate,
    Rcpp::Named("lower")=lower,Rcpp::Named("upper")=upper);
  return Rcpp::RObject(static_cast<SEXP>(enclosure));
}

Rcpp::List checked_output(const Enclosures& x,double tol,const char* field) {
  return Rcpp::List(static_cast<SEXP>(checked_payload(x,tol,field,true)));
}

double wall() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

unsigned closed_remainders(const Cache& cache){
  return std::count_if(cache.cells.begin(),cache.cells.end(),[](const std::pair<const int,Cell>& item){
    return item.second.ready&&item.second.closed_remainder;
  });
}

int prepare_hot_cells(Cache& cache,const Rcpp::NumericMatrix& X,
                       const std::vector<int>& support,unsigned& built) {
  std::map<Real,std::pair<Cell*,unsigned>> occupancy;
  for(int i=0;i<X.ncol();++i) {
    if(i%128==0)Rcpp::checkUserInterrupt();
    for(int j:support) {
      const double v=std::abs(X(j,i));
      if(v==0 || v>cache.box || !std::isfinite(v) || rhs_log_tail(cache,v)) continue;
      Cell* cell=cache.select(v,sq(p(v)));
      if(!cell || cell->attempted) continue;
      auto& seen=occupancy[cell->left];
      seen.first=cell; ++seen.second;
    }
  }
  std::vector<Cell*> jobs;
  for(const auto& row:occupancy)
    if(row.second.second>=cache.activation) jobs.push_back(row.second.first);
  const int n=static_cast<int>(jobs.size());
#ifdef _OPENMP
  HDELWorkerFloatingEnvironment caller;
  const int want=std::min(n,std::min(cache.build_workers,
    std::min(omp_get_num_procs(),omp_get_thread_limit())));
  if(want>1&&n>=4&&!omp_in_parallel()&&caller.capture()){
    // Waves bound interrupt latency; the caller selects and inserts entries.
    const int wave=want+std::min(want,n-want);
    int actual=1;
    for(int start=0;start<n;){
      Rcpp::checkUserInterrupt();
      const int width=std::min(n-start,wave),team=std::min(width,want);
      int matching_count=0;
      std::vector<unsigned char> done(width,0);
#pragma omp parallel num_threads(team) reduction(+:matching_count)
      {
        HDELWorkerFloatingEnvironment before;
        const bool saved=before.capture();
        const bool match=saved&&caller.install()&&rhs_rounding_ok();
        bool did_work=false;
#pragma omp for schedule(dynamic,1)
        for(int j=0;j<width;++j){
          if(match){
            prepare_cell(*jobs[start+j],cache);
            done[j]=1;
            did_work=true;
          }
        }
        if(did_work)++matching_count;
        if(saved)before.install();
      }
      actual=std::max(actual,matching_count);
      for(int j=0;j<width;++j){
        Cell& cell=*jobs[start+j];
        if(!done[j])prepare_cell(cell,cache);
        if(cell.ready)++built;
      }
      start+=width;
    }
    cache.peak_build_workers=std::max(cache.peak_build_workers,actual);
    return actual;
  }
#endif
  for(int j=0;j<n;++j){
    Rcpp::checkUserInterrupt();
    prepare_cell(*jobs[j],cache);
    if(jobs[j]->ready)++built;
  }
  return 1;
}

// Prefetched bounds enter the persistent memo only on a direct lookup.
struct DirectPrefetchScope {
  Cache& cache;
  explicit DirectPrefetchScope(Cache& c):cache(c) { cache.prefetched.clear(); }
  ~DirectPrefetchScope() { cache.prefetched.clear(); }
};

// Predict cold-cell visits in lookup order without mutating live state.
// Defer visits that can build cells to the serial path.
int prefetch_direct(Cache& c,const Rcpp::NumericMatrix& X,const std::vector<int>& coordinates,
                     bool need_inverse) {
#ifdef _OPENMP
  if(c.direct_workers<2 || coordinates.empty() || omp_in_parallel()) return 1;
  HDELWorkerFloatingEnvironment caller;
  if(!caller.capture()) return 1;
  const int want=std::min(c.direct_workers,std::min(omp_get_num_procs(),omp_get_thread_limit()));
  if(want<2) return 1;
  std::vector<std::pair<uint64_t,double>> jobs;
  std::unordered_set<uint64_t> seen;
  std::unordered_map<const Cell*,unsigned> predicted_visits;
  const std::size_t cap=std::min(c.direct_capacity,32768U);
  for(int i=0;i<X.ncol()&&jobs.size()<cap;++i){
    if(i%128==0) Rcpp::checkUserInterrupt();
    for(int j:coordinates){
      const double v=std::abs(X(j,i));
      if(v==0 || v>c.box || !std::isfinite(v) || rhs_log_tail(c,v)) continue;
      const I x2=sq(p(v));
      const Cell* cell=c.select(v,x2,false);
      if(cell && !cell->attempted && cell->visitors+ ++predicted_visits[cell]>=c.activation) continue;
      double lo=0,hi=0;
      bool inverse=false;
      if(cell && cached_density(c,*cell,x2,1,need_inverse,lo,hi,inverse)) continue;
      const uint64_t key=exact_key(v);
      if(!c.direct_points.count(key) && seen.insert(key).second) jobs.emplace_back(key,v);
      if(jobs.size()>=cap) break;
    }
  }
  const int supported=std::min(want,static_cast<int>(jobs.size()/2));
  if(supported<2) return 1;
  if(jobs.size()>=16) c.prepare_density_nodes();

  // Workers write disjoint slots; failed prefetches retry in serial.
  int actual=1;
  for(std::size_t b=0;b<jobs.size();b+=256){
    Rcpp::checkUserInterrupt();
    const int n=static_cast<int>(std::min(std::size_t(256),jobs.size()-b));
    const int team=std::min(n,supported);
    const int chunk=std::min(4,std::max(1,n/team/2));
    std::vector<std::array<double,2>> ends(n);
    std::vector<unsigned char> ok(n,0),done(n,0),reuse(n,0);
    int used=0;
#pragma omp parallel num_threads(team) reduction(+:used)
    {
      HDELWorkerFloatingEnvironment saved;
      const bool has_saved=saved.capture();
      const bool ready=has_saved && caller.install() && rhs_rounding_ok();
      bool did_work=false;
#pragma omp for schedule(dynamic,chunk)
      for(int k=0;k<n;++k) if(ready){
        did_work=true;
        done[k]=1;
        try {
          bool prepared=false;
          ok[k]=output(c.prior.density(jobs[b+k].second,c.density_nodes.get(),&prepared),
                       c.tol/4,ends[k][0],ends[k][1]);
          reuse[k]=prepared;
        } catch(...) { ok[k]=0; }
      }
      if(did_work) ++used;
      if(has_saved) saved.install();
    }
    actual=std::max(actual,used);
    for(int k=0;k<n;++k){
      c.prefetched_integrations+=done[k];
      c.density_node_reuses+=reuse[k];
      if(ok[k]) c.prefetched.emplace(jobs[b+k].first,ends[k]);
    }
  }
  c.peak_direct_workers=std::max(c.peak_direct_workers,actual);
  return actual;
#else
  (void)c; (void)X; (void)coordinates; (void)need_inverse;
  return 1;
#endif
}

bool identical_rows(const Rcpp::NumericMatrix& a,int j,int k) {
  for(int i=0;i<a.ncol();++i) {
    const double x=a(j,i),y=a(k,i);
    if(std::memcmp(&x,&y,sizeof(x))!=0)return false;
  }
  return true;
}
} // namespace

// Test hook for prewarming mixture coordinates.
// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_rhs_prepare_trial(SEXP handle,Rcpp::NumericVector x) {
  Cache& cache=get_cache(handle);
  if(x.size()>INT_MAX)Rcpp::stop("RHS benchmark input is too large");
  const Rcpp::NumericMatrix draws(1,static_cast<int>(x.size()),x.begin());
  unsigned built=0;
  const double t=wall();
  prepare_hot_cells(cache,draws,std::vector<int>{0},built);
  return Rcpp::List::create(Rcpp::Named("cells_built")=built,
    Rcpp::Named("closed_remainders")=closed_remainders(cache),
    Rcpp::Named("peak_build_workers")=cache.peak_build_workers,
    Rcpp::Named("seconds")=wall()-t);
}

// The balance intervals must already enclose the proposal likelihood.
// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_reweight_trial(SEXP handle,Rcpp::NumericMatrix draws,
    Rcpp::NumericVector kernel,Rcpp::NumericVector balance_mid,Rcpp::NumericVector balance_radius,
    double threshold,double weight_tolerance=6.25e-6,bool batch_cache=true,bool details=true) {
  Cache& cache=get_cache(handle);
  const double start=wall();
  if(draws.nrow()<1||!std::isfinite(threshold)||threshold<0)
    Rcpp::stop("Invalid support threshold or draw dimension");
  for(double x:draws) if(!std::isfinite(x) || std::abs(x)>=cache.box)
    Rcpp::stop("Draw outside the open RHS parameter domain");
  const Enclosures raw=raw_log_weights(kernel,balance_mid,balance_radius,draws.ncol(),weight_tolerance);
  const WeightSet pre=normalized(raw);
  Enclosures mean;
  std::vector<int> support;
  for(int j=0;j<draws.nrow();++j) {
    if(j%64==0) Rcpp::checkUserInterrupt();
    const I m=weighted_row(draws,j,pre.ordinary);
    mean.push_back(m);
    if(abs_low(m)>threshold) support.push_back(j);
    else if(magnitude(m)>threshold) Rcpp::stop("Support threshold is uncertified at coordinate %d",j+1);
  }
  auto weight=checked_payload(pre.ordinary,weight_tolerance,"Ordinary weight",details,false);
  auto lw=checked_payload(pre.log,weight_tolerance,"Ordinary log weight",details);
  auto coef=checked_payload(mean,weight_tolerance,"Ordinary estimate",details);
  const double ordinary_seconds=wall()-start;
  unsigned built=0,rejected=0,hits=0,cold=0,outside=0,zero=0;
  const double prepare=wall();
  const int build_workers=batch_cache&&!support.empty() ?
    prepare_hot_cells(cache,draws,support,built) : 1;
  const double prepare_seconds=wall()-prepare;
  const double rhs_start=wall();
  DirectPrefetchScope prefetch(cache);
  const int direct_workers=batch_cache ? prefetch_direct(cache,draws,support,false) : 1;
  Enclosures eq4_raw, selected_log_density;
  eq4_raw.reserve(raw.size());selected_log_density.reserve(raw.size());
  for(int i=0;i<draws.ncol();++i) {
    if(i%8==0)Rcpp::checkUserInterrupt();
    I penalty=p(0);
    for(int j:support){
      const auto z=lookup_log(cache,std::abs(draws(j,i)),built,rejected);
      penalty=penalty+I{z.lo,z.hi};
      if(details){
        if(!std::strcmp(z.route,"cache"))++hits;
        else if(!std::strcmp(z.route,"direct_cold"))++cold;
        else if(!std::strcmp(z.route,"direct_uncovered"))++outside;
        else if(!std::strcmp(z.route,"zero_representative"))++zero;
      }
    }
    selected_log_density.push_back(penalty);
    eq4_raw.push_back(support.empty()?raw[i]:raw[i]-penalty);
  }
  const double rhs_seconds=wall()-rhs_start;
  const WeightSet reweighted=support.empty()?pre:normalized(eq4_raw);
  Enclosures sparse(draws.nrow(),p(0));
  Rcpp::IntegerVector selected(support.size());
  for(unsigned i=0;i<support.size();++i) {
    sparse[support[i]]=weighted_row(draws,support[i],reweighted.ordinary);
    selected[i]=support[i]+1;
  }
  auto w4=checked_payload(reweighted.ordinary,weight_tolerance,"Eq.(4) weight",details,false);
  auto lw4=checked_payload(reweighted.log,weight_tolerance,"Eq.(4) log weight",details);
  auto coef4=checked_payload(sparse,weight_tolerance,"Eq.(4) estimate",details);
  auto rhs=checked_payload(selected_log_density,weight_tolerance,"Selected log prior",details,false);
  if(!details)return Rcpp::List::create(
    Rcpp::Named("logweights")=lw,Rcpp::Named("ordinary")=coef,
    Rcpp::Named("eq4_logweights")=lw4,Rcpp::Named("eq4")=coef4,
    Rcpp::Named("support")=selected,Rcpp::Named("support_certified")=true,
    Rcpp::Named("build_workers")=build_workers,Rcpp::Named("direct_workers")=direct_workers,
    Rcpp::Named("total_seconds")=wall()-start);
  auto counters=Rcpp::List::create(Rcpp::Named("hits")=hits,Rcpp::Named("direct_cold")=cold,
    Rcpp::Named("direct_uncovered")=outside,Rcpp::Named("direct_uncertified_cache")=rejected,
    Rcpp::Named("zero_representatives")=zero,Rcpp::Named("cells_built")=built);
  return Rcpp::List::create(Rcpp::Named("weights")=weight,Rcpp::Named("logweights")=lw,
    Rcpp::Named("ordinary")=coef,Rcpp::Named("eq4_weights")=w4,Rcpp::Named("eq4_logweights")=lw4,
    Rcpp::Named("eq4")=coef4,Rcpp::Named("support")=selected,Rcpp::Named("selected_log_prior")=rhs,
    Rcpp::Named("counters")=counters,Rcpp::Named("support_certified")=true,
    Rcpp::Named("ordinary_seconds")=ordinary_seconds,Rcpp::Named("cache_prepare_seconds")=prepare_seconds,
    Rcpp::Named("rhs_seconds")=rhs_seconds,Rcpp::Named("total_seconds")=wall()-start);
}

// Always certify activity ordering near its threshold.
// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_learning_weights_trial(Rcpp::NumericMatrix draws,Rcpp::NumericMatrix activity,
    Rcpp::NumericVector kernel,Rcpp::NumericVector balance_mid,Rcpp::NumericVector balance_radius,
    std::string scheme="soft",int size=0,double weight_tolerance=6.25e-6,bool details=true) {
  cache_environment();
  const int p_=draws.nrow(), n=draws.ncol();
  if(p_<1 || n<1 || activity.nrow()!=p_ || activity.ncol()!=n ||
     (scheme!="soft"&&scheme!="hard") || size<0 || size>p_) Rcpp::stop("Invalid learning inputs");
  for(double x:activity) if(!std::isfinite(x)||x<0||x>1)Rcpp::stop("Invalid activity value");
  for(double x:draws) if(!std::isfinite(x))Rcpp::stop("Invalid draw");
  const auto pre=normalized(raw_log_weights(kernel,balance_mid,balance_radius,n,weight_tolerance));
  Enclosures mean,score;
  for(int j=0;j<p_;++j) {
    mean.push_back(weighted_row(draws,j,pre.ordinary));
    score.push_back(weighted_row(activity,j,pre.ordinary));
  }
  std::vector<int> active;
  if(scheme=="soft") {
    for(int j=0;j<p_;++j) {
      if(score[j].lo>0.5L) active.push_back(j+1);
      else if(score[j].hi>0.5L) Rcpp::stop("Soft activity boundary is uncertified");
    }
  } else {
    std::vector<int> order(p_);
    for(int j=0;j<p_;++j)order[j]=j;
    std::sort(order.begin(),order.end(),[&](int a,int b){
      const double x=center(score[a]),y=center(score[b]);
      return x==y ? a<b : x>y;
    });
    for(int j=0;j<size;++j) {
      const int a=order[j];
      for(int k=size;k<p_;++k) {
        const int b=order[k];
        if(identical_rows(activity,a,b)) {
          if(a>b) Rcpp::stop("Canonical hard activity tie order differs");
        } else if(!(score[a].lo>score[b].hi)) Rcpp::stop("Hard activity boundary is uncertified");
      }
      active.push_back(a+1);
    }
    std::sort(active.begin(),active.end());
  }
  auto weights=checked_payload(pre.ordinary,weight_tolerance,"Learning weight",details);
  auto logweights=checked_payload(pre.log,weight_tolerance,"Learning log weight",details,false);
  auto ordinary=checked_payload(mean,weight_tolerance,"Learning estimate",details);
  auto activity_score=checked_payload(score,weight_tolerance,"Learning activity",details);
  if(!details)return Rcpp::List::create(Rcpp::Named("weights")=weights,
    Rcpp::Named("ordinary")=ordinary,Rcpp::Named("activity")=activity_score);
  return Rcpp::List::create(Rcpp::Named("weights")=weights,
    Rcpp::Named("logweights")=logweights,Rcpp::Named("ordinary")=ordinary,
    Rcpp::Named("activity")=activity_score,
    Rcpp::Named("active")=active);
}

#include "proposal_enclosure.h"

namespace {
bool fast_cached(const Cell& cell,I x2,double budget,bool inverse,double& lo,double& hi) {
  // After wide-precision cell checks, use the same remainder in binary64 Horner evaluation.
  D u=(narrow(x2)-d(static_cast<double>(cell.middle)))*
    d(static_cast<double>(1/cell.half)); // exact inverse of a dyadic half-width
  u.lo=std::max(-1.0,u.lo); u.hi=std::min(1.0,u.hi);
  if(u.hi<u.lo)return false;
  D f={cell.quick_lo.back(),cell.quick_hi.back()};
  for(int j=terms-2;j>=0;--j)f=D{cell.quick_lo[j],cell.quick_hi[j]}-u*f;
  f=f+D{-cell.quick_rem,cell.quick_rem};
  if(!(f.lo>0)||!std::isfinite(f.hi)||f.lo>f.hi)return false;
  if(inverse){
    // Bound log width by (upper-lower)/lower; halve the budget for endpoint rounding.
    if(step(step(f.hi-f.lo,true)/f.lo,true)>budget/2)return false;
    const D z=dinv(f);
    lo=z.lo;hi=z.hi;
    return lo>0&&std::isfinite(hi);
  }
  return output(widen(dlog(f)),budget,lo,hi);
}

bool within_density_budget(I x,double tolerance) {
  if (!valid(x)) return false;
  const double lo=lower64(x.lo), hi=upper64(x.hi), mid=center(x);
  return std::isfinite(mid) &&
    up(std::max(static_cast<Real>(mid)-lo,static_cast<Real>(hi)-mid))<=tolerance;
}

bool parent9_role_budget(I q,double tolerance) {
  if (!valid(q) || q.lo<=0) return false;
  if (tolerance>=2e-11 && up(up(q.hi-q.lo)/q.lo)<=tolerance) return true;
  return within_density_budget(logarithm(q),tolerance);
}

struct CoveragePass {
  I parent, dictionary, proposal;
  CoveragePath why;
  bool fast;
};
} // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_balance_trial(SEXP handle,Rcpp::List descriptors,
    Rcpp::NumericMatrix draws,Rcpp::IntegerVector counts,double tolerance,
    bool prepare_cache=true,bool trace_ratios=false,bool parent9=false) {
  Cache& cache=get_cache(handle);
  if(!std::numeric_limits<double>::is_iec559 ||
     std::numeric_limits<double>::digits!=53 || sizeof(double)!=sizeof(uint64_t))
    Rcpp::stop("Native mixture needs IEEE binary64");
  if(descriptors.size()<1||descriptors.size()!=counts.size()||draws.ncol()<1||
     draws.nrow()<1||!std::isfinite(tolerance)||tolerance<=0)
    Rcpp::stop("Invalid native mixture input");
  const double began=wall();
  std::vector<bool> used(draws.nrow(),false);
  std::vector<std::unique_ptr<Proposal>> proposals;
  int max_dim=0;
  unsigned soft_descriptors=0, parent9_descriptors=0;
  I total=p(0);
  for(R_xlen_t i=0;i<descriptors.size();++i){
    if(counts[i]==NA_INTEGER||counts[i]<1)Rcpp::stop("Invalid proposal batch count");
    total=total+p(counts[i]);
    auto proposal=read_proposal(Rcpp::List(descriptors[i]),draws.nrow(),cache.box,
                                used,false,parent9);
    if(proposal->soft_coverage) ++soft_descriptors;
    if(proposal->parent9) ++parent9_descriptors;
    proposals.push_back(std::move(proposal));
  }
  // Counts can also describe the original mixture for an indexed replay
  // subset. The complete caller checks sum(counts) equals the fit budget.
  const I log_total=logarithm(total);
  std::vector<int> coordinates;
  for(int i=0;i<draws.nrow();++i)if(used[i])coordinates.push_back(i);
  for(double x:draws)if(!std::isfinite(x)||std::abs(x)>=cache.box)
    Rcpp::stop("Native proposal draw outside finite open prior box");
  max_dim=static_cast<int>(coordinates.size());
  const double compiled=wall();
  const bool log_scale=cache.box>direct_ratio_box;
  unsigned built=0,rejected=0,hits=0,direct=0,fast_inverse=0;
  const int build_workers=prepare_cache ? prepare_hot_cells(cache,draws,coordinates,built) : 1;
  const double prepared=wall();
  DirectPrefetchScope prefetch(cache);
  const double prefetch_start=wall();
  const int direct_workers=prepare_cache ? prefetch_direct(cache,draws,coordinates,!log_scale) : 1;
  const double prefetch_seconds=wall()-prefetch_start;
  Enclosures log_mixture;
  std::vector<DrawCoordinate> work(draws.nrow());
  std::vector<D> white(max_dim);
  Rcpp::NumericMatrix role_lo(trace_ratios?descriptors.size():0,trace_ratios?draws.ncol():0);
  Rcpp::NumericMatrix role_hi=Rcpp::clone(role_lo);
  Rcpp::NumericMatrix coverage_lo(trace_ratios?descriptors.size():0,trace_ratios?draws.ncol():0);
  Rcpp::NumericMatrix coverage_hi=Rcpp::clone(coverage_lo);
  std::vector<CoveragePass> roles(proposals.size());
  Enclosures mixture_logs(log_scale?proposals.size():0), log_counts;
  if(log_scale) for(int count:counts) log_counts.push_back(logarithm(p(count)));
  const auto proposal_value=[&](const Proposal& proposal) {
    return log_scale ? proposal.log_ratio(work,white) : proposal.ratio(work,white);
  };
  const auto combine=[&](const Proposal& proposal,const CoveragePass& role) {
    return log_scale ? log_add(role.parent,proposal.log_weights[1]+role.dictionary) :
      role.parent+proposal.weights[1]*role.dictionary;
  };
  std::array<uint64_t,7> fallback{};
  uint64_t parent9_used=0;
  double coordinate_seconds=0,mixture_seconds=0;
  const D B=d(cache.box), box2=dsq(B);
  const I log_B2=log_scale?p(2)*logarithm(p(cache.box)):p(0);
  for(int i=0;i<draws.ncol();++i){
    if(i%16==0)Rcpp::checkUserInterrupt();
    const double t=wall();
    for(int j:coordinates){
      const double x=draws(j,i);
      const auto lp=log_scale ? lookup_log(cache,std::abs(x),built,rejected) :
        lookup(cache,std::abs(x),1,built,rejected,true);
      if(std::strcmp(lp.route,"cache")==0)++hits;
      else if(x!=0)++direct;
      const D bx=B+d(x), cx=B-d(x);
      work[j].latent=x==0?d(0):B*d(.5)*(dlog(bx)-dlog(cx));
      if(log_scale) {
        work[j].log_inverse_base=I{-lp.hi,-lp.lo}+log_B2-widen(dlog(bx))-widen(dlog(cx));
        continue;
      }
      const D log_inverse{-static_cast<double>(lp.hi),-static_cast<double>(lp.lo)};
      const D inverse=lp.inverse ? D{static_cast<double>(lp.lo),static_cast<double>(lp.hi)} :
        (log_inverse.lo >= -100 && log_inverse.hi <= 100 ? dexp(log_inverse) :
          narrow(expo(widen(log_inverse))));
      if(lp.inverse)++fast_inverse;
      work[j].inverse_base=inverse*box2/(bx*cx);
    }
    const double t1=wall();
    I mix=p(0);
    if(!log_scale && !trace_ratios && !(parent9 && soft_descriptors)) {
      for(size_t j=0;j<proposals.size();++j) {
        const I q=proposals[j]->ratio(work,white);
        certified_point_log(q,tolerance,"Native proposal log ratio");
        mix=mix+p(counts[j])*q;
      }
      log_mixture.push_back(logarithm(mix)-log_total);
      coordinate_seconds+=t1-t;mixture_seconds+=wall()-t1;
      continue;
    }
    bool used_fast=false;
    for(size_t j=0;j<proposals.size();++j){
      const auto& proposal=*proposals[j];
      auto& role=roles[j];
      role.fast=false;
      role.why=CoveragePath::none;
      if(proposal.soft_coverage && (parent9 || trace_ratios)) {
        // Fill the shared coordinate cache with the main proposal first.
        const I main=proposal_value(*proposal.children[0]);
        role.parent=log_scale ? proposal.log_weights[0]+main : proposal.weights[0]*main;
        if(parent9) {
          role.why=proposal.parent9 ? (log_scale ?
            proposal.parent9->log_ratio(work,role.dictionary) :
            proposal.parent9->ratio(work,role.dictionary)) : proposal.setup;
          if(role.why==CoveragePath::none) {
            role.proposal=combine(proposal,role);
            const bool ok=log_scale ? within_density_budget(role.proposal,tolerance) :
              parent9_role_budget(role.proposal,tolerance);
            if(ok) role.fast=true;
            else role.why=CoveragePath::budget;
          }
        }
        if(!role.fast) {
          role.dictionary=proposal_value(*proposal.children[1]);
          role.proposal=combine(proposal,role);
        }
      } else role.proposal=proposal_value(proposal);
      used_fast=used_fast || role.fast;
      if(log_scale) mixture_logs[j]=log_counts[j]+role.proposal;
      else mix=mix+p(counts[j])*role.proposal;
    }
    I balance=(log_scale ? log_sum(mixture_logs.begin(),mixture_logs.end()) :
      logarithm(mix))-log_total;
    if(used_fast && !within_density_budget(balance,tolerance)) {
      mix=p(0);
      for(size_t j=0;j<proposals.size();++j) {
        auto& role=roles[j];
        if(role.fast) {
          const auto& proposal=*proposals[j];
          role.dictionary=proposal_value(*proposal.children[1]);
          role.proposal=combine(proposal,role);
          role.fast=false;
          role.why=CoveragePath::mixture;
        }
        if(log_scale) mixture_logs[j]=log_counts[j]+role.proposal;
        else mix=mix+p(counts[j])*role.proposal;
      }
      balance=(log_scale ? log_sum(mixture_logs.begin(),mixture_logs.end()) : logarithm(mix))-log_total;
    }
    for(size_t j=0;j<proposals.size();++j) {
      const auto& role=roles[j];
      auto l=log_scale ? role.proposal : (role.fast && !trace_ratios ? I{inf,-inf} :
        certified_point_log(role.proposal,tolerance,"Native proposal log ratio"));
      if(log_scale && !within_density_budget(l,tolerance))
        Rcpp::stop("Native proposal log ratio exceeds certified budget");
      if(role.fast) ++parent9_used;
      else if(role.why!=CoveragePath::none) ++fallback[static_cast<unsigned>(role.why)];
      if(trace_ratios){
        if(!valid(l))l=logarithm(role.proposal);
        role_lo(j,i)=lower64(l.lo);role_hi(j,i)=upper64(l.hi);
        coverage_lo(j,i)=coverage_hi(j,i)=NA_REAL;
        if(proposals[j]->soft_coverage) {
          const I c=log_scale ? role.dictionary : logarithm(role.dictionary);
          coverage_lo(j,i)=lower64(c.lo);coverage_hi(j,i)=upper64(c.hi);
        }
      }
    }
    log_mixture.push_back(balance);
    coordinate_seconds+=t1-t;mixture_seconds+=wall()-t1;
  }
  Rcpp::List result=Rcpp::List::create(Rcpp::Named("balance")=checked_output(log_mixture,tolerance,"Native balance"),
    Rcpp::Named("role_lower")=role_lo,Rcpp::Named("role_upper")=role_hi,
    Rcpp::Named("required_coordinates")=max_dim,Rcpp::Named("hits")=hits,
    Rcpp::Named("direct")=direct,Rcpp::Named("cells_built")=built,
    Rcpp::Named("rejected")=rejected,Rcpp::Named("compile_seconds")=compiled-began,
    Rcpp::Named("fast_inverse_queries")=fast_inverse,
    Rcpp::Named("peak_build_workers")=cache.peak_build_workers,
    Rcpp::Named("closed_remainders")=closed_remainders(cache),
    Rcpp::Named("prepare_seconds")=prepared-compiled,
    Rcpp::Named("coordinate_seconds")=coordinate_seconds,
    Rcpp::Named("mixture_seconds")=mixture_seconds,
    Rcpp::Named("elapsed_seconds")=wall()-began);
  result["build_workers"]=build_workers;
  result["log_scale"]=log_scale;
  result["direct_workers"]=direct_workers;
  result["prefetch_seconds"]=prefetch_seconds;
  if(trace_ratios) {
    result["coverage_lower"]=coverage_lo;
    result["coverage_upper"]=coverage_hi;
  }
  if(soft_descriptors) {
    const char* const names[]={"metadata","geometry","coordinates","distance","role_budget","mixture_budget"};
    Rcpp::NumericVector reasons(6);
    Rcpp::CharacterVector labels(6);
    for(int i=0;i<6;++i) {reasons[i]=static_cast<double>(fallback[i+1]);labels[i]=names[i];}
    reasons.attr("names")=labels;
    result["coverage"]=Rcpp::List::create(
      Rcpp::Named("requested")=parent9 ? "parent9" : "legacy6",
      Rcpp::Named("soft_descriptors")=soft_descriptors,
      Rcpp::Named("parent9_descriptors")=parent9_descriptors,
      Rcpp::Named("parent9_points")=static_cast<double>(parent9_used),
      Rcpp::Named("legacy6_points")=static_cast<double>(soft_descriptors)*draws.ncol()-
        static_cast<double>(parent9_used),
      Rcpp::Named("fallback")=reasons);
  }
  return result;
}
