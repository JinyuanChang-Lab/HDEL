// Private native backend: prior-relative Student mixtures. Included after RHS
// integration and interval primitives. No RNG, R callbacks or external tables.
namespace {
struct D { double lo,hi; };

// Only called after checking IEEE binary64 and round-to-nearest. Zero steps
// to the least subnormal; infinities/NaN are rejected before certification.
inline double step(double x,bool above) {
  if(!std::isfinite(x))return x;
  uint64_t bits=0;
  if(x==0)bits=(above?UINT64_C(1):UINT64_C(0x8000000000000001));
  else {
    std::memcpy(&bits,&x,sizeof bits);
    if((x>0)==above)++bits;else --bits;
  }
  std::memcpy(&x,&bits,sizeof x);
  return x;
}
inline D d(double x){return {x,x};}
inline D dout(double a,double b){return {step(a,false),step(b,true)};}
inline D operator+(D a,D b){return dout(a.lo+b.lo,a.hi+b.hi);}
inline D operator-(D a,D b){return dout(a.lo-b.hi,a.hi-b.lo);}
inline D operator-(D a){return {-a.hi,-a.lo};}
inline D operator*(D a,D b) {
  if(a.lo>=0 && b.lo>=0)return dout(a.lo*b.lo,a.hi*b.hi);
  const double z[]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
  return dout(*std::min_element(z,z+4),*std::max_element(z,z+4));
}
inline D dinv(D b) {
  if(!(b.lo>0) || !std::isfinite(b.hi))Rcpp::stop("Native density denominator not certified");
  return dout(1/b.hi,1/b.lo);
}
inline D operator/(D a,D b){return a*dinv(b);}
inline D dsq(D a){
  const double top=std::max(std::abs(a.lo),std::abs(a.hi));
  const double low=(a.lo<=0&&a.hi>=0)?0:std::min(std::abs(a.lo),std::abs(a.hi));
  return {low==0?0:step(low*low,false),step(top*top,true)};
}
inline D narrow(I a){return {lower64(a.lo),upper64(a.hi)};}
inline I widen(D a){return {a.lo,a.hi};}
const D dln2=dout(0.6931471805599453094,0.6931471805599453094);

D dlogpoint(double x) {
  if(!(x>0) || !std::isfinite(x))Rcpp::stop("Native density log argument not certified");
  if(x==1)return d(0);
  int k=0;double m=std::frexp(x,&k);
  if(m<.75){m*=2;--k;}
  const D y=(d(m)-d(1))/(d(m)+d(1)), a=dsq(y);
  D s=d(0);
  static const std::array<D,11> inv=[] {
    std::array<D,11> v{};
    for(int j=0;j<=10;++j) v[j]=dinv(d(2*j+1));
    return v;
  }();
  for(int j=10;j>=0;--j)s=inv[j]+a*s;
  // 2*0.2^23/(23*(1-0.2^2)) < 2e-17.
  return d(2)*y*s+D{-2e-17,2e-17}+d(k)*dln2;
}
D dlog(D x){return {dlogpoint(x.lo).lo,dlogpoint(x.hi).hi};}
D dexppoint(double x) {
  if(!std::isfinite(x)||x < -100 || x > 100)
    Rcpp::stop("Native density inverse-prior exponent outside range");
  const int k=static_cast<int>(std::round(x/.6931471805599453094));
  const D y=d(x)-d(k)*dln2;
  if(y.lo<-.5||y.hi>.5)Rcpp::stop("Native density exponential reduction failed");
  static const std::array<D,16> inv=[] {
    std::array<D,16> v{};
    for(int j=1;j<=15;++j) v[j]=dinv(d(j));
    return v;
  }();
  D s=d(1);
  for(int j=15;j>0;--j)s=d(1)+y*s*inv[j];
  // exp(1/2)*0.5^16/16! < 2e-18. End scaling is normal and exact.
  s=s+D{-2e-18,2e-18};
  return {std::ldexp(s.lo,k),std::ldexp(s.hi,k)};
}
D dexp(D x){return {dexppoint(x.lo).lo,dexppoint(x.hi).hi};}
D dpower(D a,unsigned k) {
  D v=d(1);
  for(;k;k>>=1){if(k&1)v=v*a;if(k>1)a=dsq(a);}
  return v;
}

// Stored categorical weights are exact binary64 inputs. Correlated-scale
// normalizers use the half-integer Gamma recurrence, not lgamma as an oracle.
I student_norm(unsigned dim) {
  if(!dim)return p(1);
  I answer=p(1);
  if(dim%2==0){for(unsigned k=0;k<dim/2;++k)answer=answer*p(3.5L+k);}
  else {
    answer=p(16)/(p(5)*root(pi()));
    for(unsigned k=0;k<dim/2;++k)answer=answer*p(4+k);
  }
  const I base=root(p(7)*pi());
  for(unsigned k=0;k<dim;++k)answer=answer/base;
  return answer;
}

struct DrawCoordinate { D latent,inverse_base; I log_inverse_base; };
struct JointPart {
  std::vector<int> active;
  std::vector<double> location,upper;
  std::vector<D> inverse_diag;
  I normal{},log_normal{};
  D distance(const std::vector<DrawCoordinate>& coords,std::vector<D>& white) const {
    const unsigned n=active.size();
    D distance=d(0);
    for(unsigned j=0;j<n;++j) {
      const auto& coord=coords[active[j]];
      D res=coord.latent-d(location[j]);
      for(unsigned k=0;k<j;++k)res=res-d(upper[j*n+k])*white[k];
      white[j]=res*inverse_diag[j];
      distance=distance+dsq(white[j]);
    }
    return distance;
  }
  I ratio(const std::vector<DrawCoordinate>& coords,std::vector<D>& white) const {
    const unsigned n=active.size();
    if(!n)return p(1);
    I prior_inverse=p(1);
    for(int j:active) prior_inverse=prior_inverse*widen(coords[j].inverse_base);
    const D inv=dinv(d(1)+distance(coords,white)*dinv(d(7)));
    D power=dpower(inv,(7+n)/2);
    if((7+n)%2)power=power*narrow(root(widen(inv)));
    return normal*prior_inverse*widen(power);
  }
  I log_ratio(const std::vector<DrawCoordinate>& coords,std::vector<D>& white) const {
    if(active.empty())return p(0);
    I value=log_normal;
    for(int j:active) value=value+coords[j].log_inverse_base;
    const D base=d(1)+distance(coords,white)*dinv(d(7));
    return value-p((7+active.size())*.5L)*widen(dlog(base));
  }
};

std::vector<double> numbers(SEXP field) {
  std::vector<double> v;
  if(TYPEOF(field)==VECSXP) {
    const Rcpp::List x(field);
    for(R_xlen_t i=0;i<x.size();++i)v.push_back(Rcpp::as<double>(x[i]));
  } else if(!Rf_isNull(field)) {
    const Rcpp::NumericVector x(field);
    v.assign(x.begin(),x.end());
  }
  for(double a:v)if(!std::isfinite(a))Rcpp::stop("Nonfinite native proposal descriptor");
  return v;
}
int integer_field(const Rcpp::List& x,const char* name,int minimum) {
  const double v=Rcpp::as<double>(x[name]);
  if(!std::isfinite(v)||v<minimum||v>INT_MAX||std::floor(v)!=v)
    Rcpp::stop("Invalid integer in native proposal descriptor");
  return static_cast<int>(v);
}
std::vector<int> indices(SEXP field,int dim) {
  auto values=numbers(field);
  std::vector<int> result;
  for(double a:values){
    if(a<1||a>dim||std::floor(a)!=a||(!result.empty()&&a-1<=result.back()))
      Rcpp::stop("Unordered or invalid native proposal coordinates");
    result.push_back(static_cast<int>(a)-1);
  }
  return result;
}
JointPart read_joint(const Rcpp::List& a,int p_,bool log_scale) {
  JointPart j;
  j.active=indices(a["active"],p_);
  const unsigned n=j.active.size();
  if(static_cast<unsigned>(integer_field(a,"dimension",0))!=n||integer_field(a,"df",1)!=7)
    Rcpp::stop("Wrong joint Student dimension or degrees of freedom");
  j.location=numbers(a["location"]);j.upper=numbers(a["upper_chol"]);
  if(j.location.size()!=n||j.upper.size()!=static_cast<size_t>(n)*n)
    Rcpp::stop("Wrong joint Student shape");
  j.normal=student_norm(n);
  for(unsigned i=0;i<n;++i) {
    if(!(j.upper[i*(n+1)]>0))Rcpp::stop("Nonpositive Student Cholesky diagonal");
    for(unsigned t=i+1;t<n;++t)if(j.upper[i*n+t]!=0)
      Rcpp::stop("Nontriangular joint Student Cholesky factor");
    j.normal=j.normal/p(j.upper[i*(n+1)]);
    j.inverse_diag.push_back(dinv(d(j.upper[i*(n+1)])));
  }
  if(log_scale) j.log_normal=logarithm(j.normal);
  return j;
}
struct Factor {int j;D prior,student,location,inverse_scale; I log_prior,log_student;};
struct ProposalPart {
  JointPart joint;
  std::vector<Factor> background;
  I ratio(const std::vector<DrawCoordinate>& coords,std::vector<D>& white) const {
    I product=p(1); D group=d(1);
    unsigned i=0;
    for(const auto& factor:background) {
      const auto& q=coords[factor.j];
      const D z=(q.latent-factor.location)*factor.inverse_scale;
      const D u=dinv(d(1)+dsq(z)*dinv(d(7)));
      const D value=factor.prior+factor.student*q.inverse_base*dsq(dsq(u));
      if (group.hi > 1 && value.hi > std::numeric_limits<double>::max() / group.hi) {
        product=product*widen(group); group=d(1);
      }
      group=group*value;
      // Use the wide exponent for the product across dimensions.
      if(++i%16==0){product=product*widen(group);group=d(1);}
    }
    return joint.ratio(coords,white)*product*widen(group);
  }
  I log_ratio(const std::vector<DrawCoordinate>& coords,std::vector<D>& white) const {
    I value=joint.log_ratio(coords,white);
    for(const auto& f:background) {
      const auto& q=coords[f.j];
      const D z=(q.latent-f.location)*f.inverse_scale;
      const I student=f.log_student+q.log_inverse_base-p(4)*widen(dlog(d(1)+dsq(z)*dinv(d(7))));
      value=value+log_add(f.log_prior,student);
    }
    return value;
  }
};

#include "parent9_coverage.h"

struct Proposal {
  std::vector<I> weights,log_weights;
  std::vector<ProposalPart> parts;
  std::vector<std::unique_ptr<Proposal>> children;
  std::vector<int> used;
  bool soft_coverage = false;
  CoveragePath setup = CoveragePath::none;
  std::unique_ptr<Parent9Coverage> parent9;
  I ratio(const std::vector<DrawCoordinate>& coords,std::vector<D>& white) const {
    if(!children.empty())return weights[0]*children[0]->ratio(coords,white)+
      weights[1]*children[1]->ratio(coords,white);
    I value=weights[0];
    for(size_t j=0;j<parts.size();++j)value=value+weights[j+1]*parts[j].ratio(coords,white);
    return value;
  }
  I log_ratio(const std::vector<DrawCoordinate>& coords,std::vector<D>& white) const {
    if(!children.empty()) {
      const I main=log_weights[0]+children[0]->log_ratio(coords,white);
      return log_add(main,log_weights[1]+children[1]->log_ratio(coords,white));
    }
    // The only dictionary with many terms is bounded in size (84).
    std::array<I,85> terms;
    terms[0]=log_weights[0];
    for(size_t j=0;j<parts.size();++j)
      terms[j+1]=log_weights[j+1]+parts[j].log_ratio(coords,white);
    return log_sum(terms.begin(),terms.begin()+parts.size()+1);
  }
};
const std::string hard_schema="STRICT_PRIOR_MATCHED_ACTIVE_T_V1";
const std::string soft_schema="SOFT_CONTINUOUS_JOINT";
const std::string mixed_schema="JOINT_COVERAGE_ALPHA_MIX_V1";

std::unique_ptr<Proposal> read_proposal(const Rcpp::List& q,int dim,double box,
    std::vector<bool>& used,bool child=false,bool parent9=false) {
  const std::string schema=Rcpp::as<std::string>(q["schema"]);
  auto obj=std::unique_ptr<Proposal>(new Proposal);
  std::vector<bool> here(dim,false);
  if(integer_field(q,"p",1)!=dim||Rcpp::as<double>(q["B"])!=box||!std::isfinite(box)||box<=0)
    Rcpp::stop("Native proposal and RHS prior dimensions or finite box differ");
  bool mixed=schema==mixed_schema, soft=schema==soft_schema;
  const bool log_scale=box>direct_ratio_box;
  if((child&&mixed)||(!mixed&&!soft&&schema!=hard_schema))
    Rcpp::stop("Unsupported native HMAMIS proposal schema");
  const auto raw=numbers(q[mixed?"outer_weights":"category_weights"]);
  I total=p(0);
  for(double x:raw){if(!(x>0))Rcpp::stop("Nonpositive native proposal category");total=total+p(x);}
  for(double x:raw){
    obj->weights.push_back(p(x)/total);
    if(log_scale)obj->log_weights.push_back(logarithm(obj->weights.back()));
  }
  if(mixed) {
    const Rcpp::List parent=q["parent_proposal"],dict=q["dictionary_proposal"];
    const std::string mode=Rcpp::as<std::string>(q["mode"]);
    const std::string par_schema=Rcpp::as<std::string>(parent["schema"]);
    const Rcpp::List comp=dict["components"],meta=q["dictionary_metadata"];
    const auto complete=indices(meta["complete9"],dim);
    const double alpha=Rcpp::as<double>(q["coverage_alpha"]);
    if(raw.size()!=2||(alpha!=.2&&alpha!=.5)||raw[0]!=1-alpha||raw[1]!=alpha||
       (mode!="soft"&&mode!="hard")||par_schema!=(mode=="soft"?soft_schema:hard_schema)||
       Rcpp::as<std::string>(q["parent_schema"])!=par_schema||
       Rcpp::as<std::string>(dict["schema"])!=hard_schema||comp.size()!=84||complete.size()!=9)
      Rcpp::stop("Invalid native coverage proposal");
    std::set<std::vector<int>> sets;
    for(R_xlen_t i=0;i<comp.size();++i) {
      const Rcpp::List c=comp[i];
      const auto a=indices(c["active"],dim);
      if(a.size()!=6||!std::includes(complete.begin(),complete.end(),a.begin(),a.end())||
          !sets.insert(a).second)
        Rcpp::stop("Missing or duplicate native coverage subset");
    }
    obj->children.push_back(read_proposal(parent,dim,box,here,true));
    obj->children.push_back(read_proposal(dict,dim,box,here,true));
    obj->soft_coverage = mode == "soft";
    if (parent9 && obj->soft_coverage) {
      const auto& dictionary = *obj->children[1];
      try {
        obj->parent9 = prepare_parent9(meta,complete,dictionary.parts,
                                       dictionary.weights,obj->setup,log_scale);
      } catch (const Rcpp::exception&) {
        obj->setup = CoveragePath::metadata;
      } catch (const std::runtime_error&) {
        obj->setup = CoveragePath::geometry;
      }
    }
  } else {
    const Rcpp::List parts=q["components"];
    if(raw.size()!=static_cast<size_t>(parts.size()+1)||raw.empty()||
       (log_scale&&parts.size()>84)||obj->weights[0].lo<.04L||
       (soft&&parts.size()!=5))
      Rcpp::stop("Invalid native category count or defensive prior floor");
    for(R_xlen_t i=0;i<parts.size();++i){
      const Rcpp::List a=parts[i];
      ProposalPart part;
      part.joint=read_joint(a,dim,log_scale);
      for(int j:part.joint.active)here[j]=true;
      if(soft){
        const int sizes[]={12,12,6,9,12};
        const auto activity=numbers(a["coordinate_a"]);
        const auto mu=numbers(a["background_location_latent"]);
        const auto scale=numbers(a["background_upper"]);
        if(static_cast<int>(activity.size())!=dim||mu.size()!=activity.size()||
           scale.size()!=activity.size()||
           static_cast<int>(part.joint.active.size())!=std::min(sizes[i],dim))
          Rcpp::stop("Invalid continuous soft native background");
        const D t0=narrow(student_norm(1));
        for(int j=0;j<dim;++j)if(!std::binary_search(part.joint.active.begin(),part.joint.active.end(),j)){
          if(activity[j]<.001||activity[j]>.95||!(scale[j]>0))
            Rcpp::stop("Invalid continuous soft native factor");
          here[j]=true;
          const D inv=dinv(d(scale[j]));
          const D w=d(1)-d(activity[j]),student=d(activity[j])*t0*inv;
          part.background.push_back({j,w,student,d(mu[j]),inv,
            log_scale?widen(dlog(w)):p(0),log_scale?widen(dlog(student)):p(0)});
        }
      }
      obj->parts.push_back(std::move(part));
    }
  }
  for(int j=0;j<dim;++j)if(here[j]) {used[j]=true;obj->used.push_back(j);}
  return obj;
}

I certified_point_log(I v,double tolerance,const char* message) {
  if(!valid(v)||v.lo<=0)Rcpp::stop("%s: nonpositive or nonfinite",message);
  // Monotonicity and log(1+t)<=t certify this radius cheaply in the
  // ordinary case. Bound midpoint conversion by a conservative 1e-11
  // (valid on the entire finite wide exponent range), below the interval width budget.
  if(up(up(v.hi-v.lo)/v.lo)>tolerance || tolerance<2e-11) {
    const I l=logarithm(v);
    checked_output(Enclosures(1,l),tolerance,message);
    return l;
  }
  return {inf,-inf};
}
} // namespace
