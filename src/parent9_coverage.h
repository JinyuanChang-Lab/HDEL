// Included after the native interval and six-dimensional proposal primitives.
// All matrix entries are enclosures of the exact stored binary64 inputs.
enum class CoveragePath { none, metadata, geometry, coordinates, distance, budget, mixture };

inline bool finite_bounds(D a) {
  return std::isfinite(a.lo) && a.lo <= a.hi && std::isfinite(a.hi);
}

inline bool positive(D a) {
  return a.lo > 0 && finite_bounds(a);
}

inline bool bounded(D a,double limit) {
  return finite_bounds(a) && a.lo >= -limit && a.hi <= limit;
}

// Round outward and verify using binary64 arithmetic. Return an invalid
// enclosure instead of iterating at an uncertifiable exponent.
inline D coverage_root(D a) {
  double lo=std::sqrt(a.lo), hi=std::sqrt(a.hi);
  unsigned n=0;
  while (step(lo*lo,true)>a.lo && n++<4) lo=step(lo,false);
  n=0;
  while (step(hi*hi,false)<a.hi && n++<4) hi=step(hi,true);
  if (step(lo*lo,true)>a.lo || step(hi*hi,false)<a.hi) return {1,0};
  return {lo,hi};
}

template <size_t N> using SquareI = std::array<std::array<I,N>,N>;

template <size_t N>
SquareI<N> precision_from_upper(const SquareI<N>& upper) {
  SquareI<N> inverse{}, precision{};
  for (size_t j = 0; j < N; ++j) {
    for (size_t i = j+1; i-- > 0;) {
      I v = p(i == j ? 1 : 0);
      for (size_t k = i+1; k <= j; ++k) v = v-upper[i][k]*inverse[k][j];
      inverse[i][j] = v/upper[i][i];
    }
  }
  for (size_t i = 0; i < N; ++i) for (size_t j = i; j < N; ++j) {
    I v = p(0);
    for (size_t k = j; k < N; ++k)
      v = v+(i == j ? sq(inverse[i][k]) : inverse[i][k]*inverse[j][k]);
    precision[i][j] = precision[j][i] = v;
  }
  return precision;
}

SquareI<3> invert_complement(const SquareI<9>& precision,
                             const std::array<unsigned,3>& omitted) {
  SquareI<3> upper{};
  for (unsigned i = 0; i < 3; ++i) for (unsigned j = i; j < 3; ++j) {
    I v = precision[omitted[i]][omitted[j]];
    for (unsigned k = 0; k < i; ++k)
      v = v-(i == j ? sq(upper[k][i]) : upper[k][i]*upper[k][j]);
    if (i == j && (!valid(v) || v.lo <= 0))
      throw std::runtime_error("Uncertified parent9 complement pivot");
    upper[i][j] = i == j ? root(v) : v/upper[i][i];
  }
  return precision_from_upper(upper);
}

inline Real abs_bound(I a) {
  return std::max(std::abs(a.lo),std::abs(a.hi));
}

struct Parent9Term {
  std::array<unsigned,3> omitted;
  std::array<D,3> diagonal, cross;
  D distance_scale, weighted_normal;
  I log_weighted_normal;
};

struct Parent9Coverage {
  std::array<int,9> columns;
  std::array<D,9> location;
  std::array<std::array<D,9>,9> precision;
  std::array<Parent9Term,84> terms;
  D defense;
  I log_defense;

  CoveragePath bases(const std::vector<DrawCoordinate>& coords,std::array<D,84>& bases) const {
    std::array<D,9> centered, score;
    for (unsigned i = 0; i < 9; ++i) {
      centered[i] = coords[columns[i]].latent-location[i];
      if (!bounded(centered[i],1e40)) return CoveragePath::coordinates;
    }
    D full = d(0);
    for (unsigned i = 0; i < 9; ++i) {
      D u = d(0);
      for (unsigned j = 0; j < 9; ++j) u = u+precision[i][j]*centered[j];
      if (!finite_bounds(u)) return CoveragePath::distance;
      score[i] = u;
      full = full+centered[i]*u;
    }
    std::array<D,9> squared;
    for (unsigned i = 0; i < 9; ++i) squared[i] = dsq(score[i]);
    static const D seventh = dinv(d(7));
    for (unsigned k=0;k<terms.size();++k) {
      const auto& term=terms[k];
      const auto a = term.omitted[0], b = term.omitted[1], c = term.omitted[2];
      const D removed = term.diagonal[0]*squared[a]+term.diagonal[1]*squared[b]+
        term.diagonal[2]*squared[c]+term.cross[0]*score[a]*score[b]+
        term.cross[1]*score[a]*score[c]+term.cross[2]*score[b]*score[c];
      const D marginal = full-removed;
      if (!(marginal.lo >= 0 && marginal.lo <= marginal.hi &&
            std::isfinite(marginal.hi))) return CoveragePath::distance;
      const D base = d(1)+(marginal*term.distance_scale)*seventh;
      if (!positive(base)) return CoveragePath::distance;
      bases[k]=base;
    }
    return CoveragePath::none;
  }

  CoveragePath ratio(const std::vector<DrawCoordinate>& coords, I& result) const {
    std::array<D,9> inverse;
    D product=d(1);
    for(unsigned i=0;i<9;++i){
      const auto q=coords[columns[i]].inverse_base;
      if(!positive(q)||q.hi>1e20||q.lo<1e-20) return CoveragePath::coordinates;
      inverse[i]=dinv(q);
      product=product*q;
    }
    if(!positive(product)) return CoveragePath::coordinates;
    std::array<D,84> base;
    const auto why=bases(coords,base);
    if(why!=CoveragePath::none)return why;
    D sum=d(0);
    for(unsigned k=0;k<terms.size();++k){
      const auto& term=terms[k];
      const auto a=term.omitted[0],b=term.omitted[1],c=term.omitted[2];
      const D inv = dinv(base[k]);
      const D half = coverage_root(inv);
      if (!positive(half)) return CoveragePath::distance;
      const D power = dpower(inv,6)*half;
      sum = sum+term.weighted_normal*inverse[a]*inverse[b]*inverse[c]*power;
    }
    const D covered = defense+product*sum;
    if (!positive(covered)) return CoveragePath::coordinates;
    result = widen(covered);
    return CoveragePath::none;
  }

  CoveragePath log_ratio(const std::vector<DrawCoordinate>& coords,I& result) const {
    std::array<D,84> base;
    const auto why=bases(coords,base);
    if(why!=CoveragePath::none)return why;
    std::array<I,85> values;
    values[0]=log_defense;
    for(unsigned k=0;k<terms.size();++k){
      const auto& term=terms[k];
      I value=term.log_weighted_normal;
      for(unsigned j=0;j<9;++j)
        if(j!=term.omitted[0]&&j!=term.omitted[1]&&j!=term.omitted[2])
          value=value+coords[columns[j]].log_inverse_base;
      values[k+1]=value-p(6.5L)*widen(dlog(base[k]));
    }
    result=log_sum(values.begin(),values.end());
    return CoveragePath::none;
  }
};

std::unique_ptr<Parent9Coverage> prepare_parent9(const Rcpp::List& metadata,
    const std::vector<int>& complete, const std::vector<ProposalPart>& parts,
    const std::vector<I>& weights, CoveragePath& why,bool log_scale) {
  why = CoveragePath::metadata;
  if (!metadata.containsElementNamed("source_U9") ||
      !metadata.containsElementNamed("source_location9")) return nullptr;
  const auto flat = numbers(metadata["source_U9"]);
  const auto mean = numbers(metadata["source_location9"]);
  if (flat.size() != 81 || mean.size() != 9) return nullptr;
  SquareI<9> upper{}, covariance{};
  auto plan = std::unique_ptr<Parent9Coverage>(new Parent9Coverage);
  plan->defense = narrow(weights.front());
  if(log_scale) plan->log_defense=logarithm(weights.front());
  for (unsigned i = 0; i < 9; ++i) {
    plan->columns[i] = complete[i];
    plan->location[i] = d(mean[i]);
    for (unsigned j = 0; j < 9; ++j) {
      const double value = flat[i+9*j]; // R supplies columns in order.
      if ((i > j && value != 0) || (i == j && !(value > 0))) return nullptr;
      upper[i][j] = p(value);
    }
  }
  for (unsigned i = 0; i < 9; ++i) for (unsigned j = i; j < 9; ++j) {
    I v = p(0);
    for (unsigned k = 0; k <= i; ++k)
      v = v+(i == j ? sq(upper[k][i]) : upper[k][i]*upper[k][j]);
    covariance[i][j] = covariance[j][i] = v;
  }
  why = CoveragePath::geometry;
  const auto precision = precision_from_upper(upper);
  Real p_norm = 0;
  for (unsigned i = 0; i < 9; ++i) {
    Real row = 0;
    for (unsigned j = 0; j < 9; ++j) {
      if (!valid(precision[i][j])) return nullptr;
      row = up(row+abs_bound(precision[i][j]));
      plan->precision[i][j] = narrow(precision[i][j]);
      // Guard binary64 range; use direct evaluation outside it.
      if (!bounded(plan->precision[i][j],1e40)) return nullptr;
    }
    p_norm = std::max(p_norm,row);
  }
  for (unsigned k = 0; k < parts.size(); ++k) {
    const auto& joint = parts[k].joint;
    auto& term = plan->terms[k];
    std::array<unsigned,6> active;
    unsigned s = 0, t = 0;
    for (unsigned j = 0; j < 9; ++j) {
      if (s < 6 && joint.active[s] == complete[j]) {
        if (joint.location[s] != mean[j]) { why = CoveragePath::metadata; return nullptr; }
        active[s++] = j;
      } else term.omitted[t++] = j;
    }
    Real e_norm = 0;
    for (unsigned i = 0; i < 6; ++i) {
      Real row = 0;
      for (unsigned j = 0; j < 6; ++j) {
        I v = p(0);
        for (unsigned h = 0; h <= std::min(i,j); ++h)
          v = v+p(joint.upper[6*i+h])*p(joint.upper[6*j+h]);
        const I error = v-covariance[active[i]][active[j]];
        if (!valid(error)) return nullptr;
        row = up(row+abs_bound(error));
      }
      e_norm = std::max(e_norm,row);
    }
    // ||P||_inf ||A-M||_inf bounds the relative perturbation of the
    // stored six-dimensional scale A. Keep its normalizer; widen only the distance.
    const Real eps = up(p_norm*e_norm);
    if (!std::isfinite(eps) || eps >= 1) return nullptr;
    term.distance_scale = narrow(I{(p(1)/(p(1)+p(eps))).lo,
                                   (p(1)/(p(1)-p(eps))).hi});
    if (!positive(term.distance_scale) || term.distance_scale.hi > 1e40) return nullptr;
    term.weighted_normal = narrow(weights[k+1]*joint.normal);
    if (!positive(term.weighted_normal) || term.weighted_normal.hi > 1e20) return nullptr;
    if(log_scale) term.log_weighted_normal=logarithm(weights[k+1]*joint.normal);
    const auto reduced = invert_complement(precision,term.omitted);
    for (unsigned j = 0; j < 3; ++j) {
      term.diagonal[j] = narrow(reduced[j][j]);
      if (!positive(term.diagonal[j]) || term.diagonal[j].hi > 1e40) return nullptr;
    }
    term.cross = {{narrow(p(2)*reduced[0][1]),narrow(p(2)*reduced[0][2]),
                   narrow(p(2)*reduced[1][2])}};
    for (D cross : term.cross) if (!bounded(cross,1e40)) return nullptr;
  }
  why = CoveragePath::none;
  return plan;
}
