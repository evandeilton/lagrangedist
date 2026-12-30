// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <lagrangedist.h>
#include <algorithm>
#include <array>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace lagrangedist;

// Threads of a parallel region: at least one, at most the processors and the thread limit reported by OpenMP
static inline int team_size(int n_threads) {
  #ifdef _OPENMP
  return std::max(1, std::min({n_threads, omp_get_num_procs(), omp_get_thread_limit()}));
  #else
  (void) n_threads;
  return 1;
  #endif
}

// Helper to draw a master 64-bit seed from R's RNG (always called on master thread!)
static inline uint64_t draw_master_seed() {
  double u1 = R::runif(0.0, 1.0);
  double u2 = R::runif(0.0, 1.0);
  uint64_t s1 = static_cast<uint64_t>(u1 * 4294967296.0);
  uint64_t s2 = static_cast<uint64_t>(u2 * 4294967296.0);
  return (s1 << 32) ^ s2 ^ 0x9e3779b97f4a7c15ULL;
}

// Warning whose jump, when a handler catches it, first runs the destructors that release the vectors of the call
static inline void warn(const std::string& message) {
  Rcpp::unwindProtect([&message]() -> SEXP {
    Rf_warning("%s", message.c_str());
    return R_NilValue;
  });
}

// NA vector with a warning, as base R samplers return for a zero-length parameter
static inline IntegerVector na_draws(int n_draws) {
  warn("NAs produced");
  return IntegerVector(n_draws, NA_INTEGER);
}

// Warning of base R densities, naming the first non-integer value
static inline void warn_nonint(const NumericVector& x, bool found) {
  if (!found) return;
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (detail::is_nonint(x[i])) {
      warn(tfm::format("non-integer x = %f", x[i]));
      return;
    }
  }
}

// =============================================================================
// QPD-II / QBD-II Vectorized C++ Exports
// =============================================================================

// [[Rcpp::export]]
NumericVector dqpd2_cpp(const NumericVector& x,
                        const IntegerVector& size,
                        const NumericVector& prob,
                        const NumericVector& s,
                        const NumericVector& r,
                        bool log_p = false,
                        int n_threads = 1) {
  const R_xlen_t m = x.size();
  NumericVector out(m);
  if (m == 0) return out;

  const double* px = x.begin();
  const int* psz = size.begin();
  const double* pp = prob.begin();
  const double* ps = s.begin();
  const double* pr = r.begin();
  double* pout = out.begin();

  int non_int_flag = 0;
  int nan_domain_flag = 0;
  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(team_size(n_threads)) reduction(|:non_int_flag,nan_domain_flag,nan_flag) if(n_threads > 1 && m > 512)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    const double xi = px[i];
    const int ni = psz[i];
    const double pi = pp[i];
    const double si = ps[i];
    const double ri = pr[i];

    if (ISNAN(xi) || ni == NA_INTEGER || ISNAN(pi) || ISNAN(si) || ISNAN(ri)) {
      pout[i] = NA_REAL;
      continue;
    }
    const qpd2::LawKind kind = qpd2::law_kind(ni, pi, si, ri);
    if (kind == qpd2::LawKind::invalid) {
      pout[i] = R_NaN;
      nan_domain_flag = 1;
      continue;
    }
    if (detail::is_nonint(xi)) {
      non_int_flag = 1;
      pout[i] = log_p ? R_NegInf : 0.0;
      continue;
    }
    const double rx = std::nearbyint(xi);
    if (xi < 0.0 || rx > static_cast<double>(ni)) {
      pout[i] = log_p ? R_NegInf : 0.0;
      continue;
    }
    double lp;
    if (kind == qpd2::LawKind::regular) {
      lp = qpd2::qpd2_logpmf_scalar(static_cast<int>(rx), ni, pi, si, ri, false);
    } else {
      lp = (rx == (kind == qpd2::LawKind::at_zero ? 0.0 : static_cast<double>(ni))) ? 0.0 : R_NegInf;
    }
    if (std::isnan(lp)) nan_flag = 1;
    pout[i] = log_p ? lp : std::exp(lp);
  }

  scope.finish();
  warn_nonint(x, non_int_flag);
  if (nan_domain_flag) warn("NaNs produced (QPD-II/QBD-II parameters invalid or beyond the range of double precision)");
  if (nan_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
NumericVector pqpd2_cpp(const NumericVector& q,
                        const IntegerVector& size,
                        const NumericVector& prob,
                        const NumericVector& s,
                        const NumericVector& r,
                        bool lower_tail = true,
                        bool log_p = false,
                        int n_threads = 1) {
  const R_xlen_t m = q.size();
  NumericVector out(m);
  if (m == 0) return out;

  const double* pq = q.begin();
  const int* psz = size.begin();
  const double* pp = prob.begin();
  const double* ps = s.begin();
  const double* pr = r.begin();
  double* pout = out.begin();

  int nan_domain_flag = 0;
  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:nan_domain_flag,nan_flag) if(n_threads > 1 && m > 256)
  #endif
  {
  qpd2::LawCache cache;
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    if (ISNAN(pq[i]) || psz[i] == NA_INTEGER || ISNAN(pp[i]) || ISNAN(ps[i]) || ISNAN(pr[i])) {
      pout[i] = NA_REAL;
      continue;
    }
    const qpd2::Law& law = cache.get(psz[i], pp[i], ps[i], pr[i]);
    pout[i] = law.cdf(pq[i], lower_tail, log_p);
    if (law.kind == qpd2::LawKind::invalid) nan_domain_flag = 1;
    else if (std::isnan(pout[i])) nan_flag = 1;
  }
  }

  scope.finish();
  if (nan_domain_flag) warn("NaNs produced (QPD-II/QBD-II parameters invalid or beyond the range of double precision)");
  if (nan_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
NumericVector qqpd2_cpp(const NumericVector& p,
                        const IntegerVector& size,
                        const NumericVector& prob,
                        const NumericVector& s,
                        const NumericVector& r,
                        bool lower_tail = true,
                        bool log_p = false,
                        int n_threads = 1) {
  const R_xlen_t m = p.size();
  NumericVector out(m);
  if (m == 0) return out;

  const double* p_in = p.begin();
  const int* psz = size.begin();
  const double* pp = prob.begin();
  const double* ps = s.begin();
  const double* pr = r.begin();
  double* pout = out.begin();

  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:nan_flag) if(n_threads > 1 && m > 256)
  #endif
  {
  qpd2::LawCache cache;
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    if (ISNAN(p_in[i]) || psz[i] == NA_INTEGER || ISNAN(pp[i]) || ISNAN(ps[i]) || ISNAN(pr[i])) {
      pout[i] = NA_REAL;
      continue;
    }
    const double val = cache.get(psz[i], pp[i], ps[i], pr[i]).quantile(p_in[i], lower_tail, log_p);
    if (std::isnan(val)) nan_flag = 1;
    pout[i] = val;
  }
  }

  scope.finish();
  if (nan_flag) warn("NaNs produced");
  return out;
}

// method_code: 0 = auto, 1 = inversion, 2 = alias
// [[Rcpp::export]]
IntegerVector rqpd2_cpp(int n_draws,
                        const IntegerVector& size,
                        const NumericVector& prob,
                        const NumericVector& s,
                        const NumericVector& r,
                        int method_code = 0,
                        int n_threads = 1) {
  IntegerVector out(n_draws);
  if (n_draws == 0) return out;
  if (size.size() == 0 || prob.size() == 0 || s.size() == 0 || r.size() == 0) return na_draws(n_draws);

  const R_xlen_t ns = size.size(), np = prob.size(), n_s = s.size(), nr = r.size();
  const bool is_scalar = (ns == 1 && np == 1 && n_s == 1 && nr == 1);

  // A table for the largest int size cannot be indexed, so that size is left to inversion
  const bool fits = size[0] != std::numeric_limits<int>::max();
  if (method_code == 2 || (method_code == 0 && is_scalar && n_draws >= 100 && fits)) {
    // One alias table per distinct parameter set, built for the draws that use it
    std::map<std::array<double, 4>, std::vector<int>> sets;
    if (is_scalar) {
      std::vector<int>& all = sets[{double(size[0]), prob[0], s[0], r[0]}];
      all.resize(n_draws);
      std::iota(all.begin(), all.end(), 0);
    }
    int na_flag = 0;
    for (int i = 0; i < n_draws && !is_scalar; ++i) {
      const int ni = size[i % ns];
      const double pi = prob[i % np], si = s[i % n_s], ri = r[i % nr];
      // NaN breaks the ordering of the keys
      if (ni == NA_INTEGER || ISNAN(pi) || ISNAN(si) || ISNAN(ri)) {
        out[i] = NA_INTEGER;
        na_flag = 1;
      } else {
        sets[{double(ni), pi, si, ri}].push_back(i);
      }
    }
    NumericVector u1 = Rcpp::runif(n_draws);
    NumericVector u2 = Rcpp::runif(n_draws);
    const double* pu1 = u1.begin();
    const double* pu2 = u2.begin();
    int* pout = out.begin();
    const detail::InterruptScope scope;
    for (const auto& set : sets) {
      const int ni = (is_scalar && size[0] == NA_INTEGER) ? -1 : static_cast<int>(set.first[0]);
      const double pi = set.first[1], si = set.first[2], ri = set.first[3];
      const std::vector<int>& idx = set.second;
      const int m = static_cast<int>(idx.size());
      const qpd2::LawKind kind = qpd2::law_kind(ni, pi, si, ri);
      if (kind != qpd2::LawKind::regular) {
        const int v = (kind == qpd2::LawKind::at_zero) ? 0 : (kind == qpd2::LawKind::at_n) ? ni : NA_INTEGER;
        for (int i : idx) pout[i] = v;
        if (kind == qpd2::LawKind::invalid) na_flag = 1;
        continue;
      }
      qpd2::AliasTable tbl;
      if (!tbl.build(ni, pi, si, ri)) {
        for (int i : idx) pout[i] = NA_INTEGER;
        na_flag = 1;
        continue;
      }
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(team_size(n_threads)) if(n_threads > 1 && m > 2048)
      #endif
      for (int k = 0; k < m; ++k) pout[idx[k]] = tbl.draw(pu1[idx[k]], pu2[idx[k]]);
    }
    scope.finish();
    if (na_flag) warn("NAs produced");
    return out;
  }

  // General vectorized inversion (uniform numbers are drawn on the main thread)
  NumericVector u = Rcpp::runif(n_draws);
  const double* pu = u.begin();
  const int* psz = size.begin();
  const double* pp = prob.begin();
  const double* ps = s.begin();
  const double* pr = r.begin();
  int* pout = out.begin();
  int na_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(team_size(n_threads)) reduction(|:na_flag) if(n_threads > 1 && n_draws > 512)
  #endif
  for (int i = 0; i < n_draws; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    const int ni = psz[i % ns];
    const double pi = pp[i % np];
    const double si = ps[i % n_s];
    const double ri = pr[i % nr];
    const qpd2::LawKind kind = (ni == NA_INTEGER || ISNAN(pi) || ISNAN(si) || ISNAN(ri))
      ? qpd2::LawKind::invalid : qpd2::law_kind(ni, pi, si, ri);
    if (kind == qpd2::LawKind::invalid) {
      pout[i] = NA_INTEGER;
      na_flag = 1;
    } else if (kind == qpd2::LawKind::regular) {
      const int v = qpd2::qpd2_rng_inversion_u(pu[i], ni, pi, si, ri);
      pout[i] = (v < 0) ? NA_INTEGER : v;
      if (v < 0) na_flag = 1;
    } else {
      pout[i] = (kind == qpd2::LawKind::at_zero) ? 0 : ni;
    }
  }

  scope.finish();
  if (na_flag) warn("NAs produced");
  return out;
}

// =============================================================================
// LKD & ZILKD Vectorized C++ Exports
// =============================================================================

// TRUE if any of the first m recycled elements has parameters for which the untruncated mass function
// is not a probability distribution. Elements with a missing a or pi are missing results and do not count.
// [[Rcpp::export(rng = false)]]
bool lkd_outside_domain_cpp(double m, const NumericVector& a, const NumericVector& mu, const NumericVector& phi,
                            const NumericVector& beta, const NumericVector& pi) {
  const R_xlen_t len = static_cast<R_xlen_t>(m);
  const R_xlen_t na = a.size(), nm = mu.size(), nf = phi.size(), nb = beta.size(), np = pi.size();
  const auto outside = [&](R_xlen_t i) {
    const double mui = mu[i % nm], phii = phi[i % nf], betai = beta[i % nb];
    // Missing, invalid and point-mass cases have their own results
    if (!lkd::valid_params(mui, phii, betai) || lkd::is_point_mass(mui, phii)) return false;
    return !lkd::Law(mui, phii, betai, false).proper;
  };
  // Scalar parameters are checked once
  const bool scalar = nm == 1 && nf == 1 && nb == 1;
  if (scalar && !outside(0)) return false;
  for (R_xlen_t i = 0; i < len; ++i) {
    if ((na > 0 && ISNAN(a[i % na])) || (np > 0 && ISNAN(pi[i % np]))) continue;
    if (scalar || outside(i)) return true;
  }
  return false;
}

// TRUE where phi < phi_min(beta), for vectors of equal length; NA for missing and invalid values
// [[Rcpp::export(rng = false)]]
LogicalVector lkd_is_truncated_cpp(const NumericVector& phi, const NumericVector& beta) {
  const R_xlen_t m = phi.size();
  LogicalVector out(m);
  bool invalid = false;
  for (R_xlen_t i = 0; i < m; ++i) {
    if (ISNAN(phi[i]) || ISNAN(beta[i])) {
      out[i] = NA_LOGICAL;
    } else if (!lkd::valid_params(1.0, phi[i], beta[i])) {
      out[i] = NA_LOGICAL;
      invalid = true;
    } else {
      out[i] = lkd::is_truncated_orth(phi[i], beta[i]);
    }
  }
  if (invalid) warn("NAs produced (invalid LKD parameters)");
  return out;
}

// Last count with positive probability, for vectors of equal length
// [[Rcpp::export(rng = false)]]
NumericVector lkd_support_end_cpp(const NumericVector& mu, const NumericVector& phi, const NumericVector& beta) {
  const R_xlen_t m = mu.size();
  NumericVector out(m);
  bool nan_flag = false;
  for (R_xlen_t i = 0; i < m; ++i) {
    if (ISNAN(mu[i]) || ISNAN(phi[i]) || ISNAN(beta[i])) {
      out[i] = NA_REAL;
      continue;
    }
    bool exact = lkd::valid_params(mu[i], phi[i], beta[i]);
    detail::DD end{R_NaN, 0.0};
    if (exact) end = lkd::Kernel(mu[i], phi[i], beta[i]).support_end(exact);
    // Without the exact test only a lower bound is known. The end is rounded up, as in the quantiles.
    out[i] = !exact ? R_NaN : (end.l > 0.0) ? std::nextafter(end.h, R_PosInf) : end.h;
    if (!exact) nan_flag = true;
  }
  if (nan_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
NumericVector dlkd_cpp(const NumericVector& x,
                       const NumericVector& mu,
                       const NumericVector& phi,
                       const NumericVector& beta,
                       bool log_p = false,
                       bool truncate = false,
                       int t_cap = -1,
                       int n_threads = 1) {
  const R_xlen_t m = x.size();
  NumericVector out(m);
  if (m == 0) return out;

  const double* px = x.begin();
  const double* pmu = mu.begin();
  const double* pphi = phi.begin();
  const double* pbeta = beta.begin();
  double* pout = out.begin();

  int non_int_flag = 0;
  int nan_domain_flag = 0;
  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:non_int_flag,nan_domain_flag,nan_flag) if(n_threads > 1 && m > 512)
  #endif
  {
  lkd::LawCache cache(truncate, t_cap);
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    const double xi = px[i];
    const double mui = pmu[i];
    const double phii = pphi[i];
    const double betai = pbeta[i];

    if (ISNAN(xi) || ISNAN(mui) || ISNAN(phii) || ISNAN(betai)) {
      pout[i] = NA_REAL;
      continue;
    }
    if (!lkd::valid_params(mui, phii, betai)) {
      pout[i] = R_NaN;
      nan_domain_flag = 1;
      continue;
    }
    if (detail::is_nonint(xi)) {
      non_int_flag = 1;
      pout[i] = log_p ? R_NegInf : 0.0;
      continue;
    }
    if (xi < 0.0) {
      pout[i] = log_p ? R_NegInf : 0.0;
      continue;
    }
    const double rx = std::nearbyint(xi);
    const double lp = cache.logpmf(rx, mui, phii, betai);
    if (std::isnan(lp)) nan_flag = 1;
    pout[i] = log_p ? lp : std::exp(lp);
  }
  }

  scope.finish();
  warn_nonint(x, non_int_flag);
  if (nan_domain_flag) warn("NaNs produced (invalid LKD parameters)");
  if (nan_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
NumericVector plkd_cpp(const NumericVector& q,
                       const NumericVector& mu,
                       const NumericVector& phi,
                       const NumericVector& beta,
                       bool lower_tail = true,
                       bool log_p = false,
                       bool truncate = false,
                       int t_cap = -1,
                       int n_threads = 1) {
  const R_xlen_t m = q.size();
  NumericVector out(m);
  if (m == 0) return out;

  const double* pq = q.begin();
  const double* pmu = mu.begin();
  const double* pphi = phi.begin();
  const double* pbeta = beta.begin();
  double* pout = out.begin();
  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:nan_flag) if(n_threads > 1 && m > 256)
  #endif
  {
  lkd::LawCache cache(truncate, t_cap);
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    if (ISNAN(pq[i]) || ISNAN(pmu[i]) || ISNAN(pphi[i]) || ISNAN(pbeta[i])) {
      pout[i] = NA_REAL;
      continue;
    }
    const double val = lkd::valid_params(pmu[i], pphi[i], pbeta[i])
      ? lkd::law_cdf(cache.get(pmu[i], pphi[i], pbeta[i]), pq[i], lower_tail, log_p) : R_NaN;
    if (std::isnan(val)) nan_flag = 1;
    pout[i] = val;
  }
  }

  scope.finish();
  if (nan_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
NumericVector qlkd_cpp(const NumericVector& p,
                       const NumericVector& mu,
                       const NumericVector& phi,
                       const NumericVector& beta,
                       bool lower_tail = true,
                       bool log_p = false,
                       bool truncate = false,
                       int t_cap = -1,
                       int n_threads = 1) {
  const R_xlen_t m = p.size();
  NumericVector out(m);
  if (m == 0) return out;

  const double* pin = p.begin();
  const double* pmu = mu.begin();
  const double* pphi = phi.begin();
  const double* pbeta = beta.begin();
  double* pout = out.begin();
  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:nan_flag) if(n_threads > 1 && m > 256)
  #endif
  {
  lkd::LawCache cache(truncate, t_cap);
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    if (ISNAN(pin[i]) || ISNAN(pmu[i]) || ISNAN(pphi[i]) || ISNAN(pbeta[i])) {
      pout[i] = NA_REAL;
      continue;
    }
    const double val = lkd::valid_params(pmu[i], pphi[i], pbeta[i]) && lkd::valid_prob(pin[i], log_p)
      ? lkd::law_quantile(cache.get(pmu[i], pphi[i], pbeta[i]), pin[i], lower_tail, log_p, truncate) : R_NaN;
    if (std::isnan(val)) nan_flag = 1;
    pout[i] = val;
  }
  }

  scope.finish();
  if (nan_flag) warn("NaNs produced");
  return out;
}

// method_code: 0 = auto, 1 = inversion, 2 = branching
// [[Rcpp::export]]
IntegerVector rlkd_cpp(int n_draws,
                       const NumericVector& mu,
                       const NumericVector& phi,
                       const NumericVector& beta,
                       int method_code = 0,
                       bool truncate = false,
                       int t_cap = -1,
                       int n_threads = 1) {
  IntegerVector out(n_draws);
  if (n_draws == 0) return out;
  if (mu.size() == 0 || phi.size() == 0 || beta.size() == 0) return na_draws(n_draws);

  // Draw deterministic master seed from R RNG prior to OpenMP region (100% set.seed() reproducible!)
  const uint64_t master_seed = draw_master_seed();
  const double* pmu = mu.begin();
  const double* pphi = phi.begin();
  const double* pbeta = beta.begin();
  const R_xlen_t nmu = mu.size(), nphi = phi.size(), nbeta = beta.size();
  int* pout = out.begin();
  int na_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(team_size(n_threads)) reduction(|:na_flag) if(n_threads > 1 && n_draws > 512)
  #endif
  for (int i = 0; i < n_draws; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    const double mui = pmu[i % nmu];
    const double phii = pphi[i % nphi];
    const double betai = pbeta[i % nbeta];
    if (ISNAN(mui) || ISNAN(phii) || ISNAN(betai) || !lkd::valid_params(mui, phii, betai)) {
      pout[i] = NA_INTEGER;
      na_flag = 1;
      continue;
    }
    // Per-index deterministic SplitMix64 -> mt19937_64 guarantees identical output for n.threads = 1 vs k!
    uint64_t seed_i = master_seed + static_cast<uint64_t>(i) * 0x9e3779b97f4a7c15ULL;
    std::mt19937_64 rng(detail::splitmix64(seed_i));

    if (lkd::is_point_mass(mui, phii)) {
      pout[i] = 0;
    } else if (method_code == 2 && lkd::branching_applies(phii, betai, truncate, t_cap)) {
      pout[i] = lkd::rlkd_branching(mui, phii, betai, rng);
    } else if (method_code != 0) { // inversion, also where the branching process has another law
      pout[i] = lkd::rlkd_inversion(mui, phii, betai, truncate, t_cap, rng);
    } else {
      pout[i] = lkd::rlkd_auto(mui, phii, betai, truncate, t_cap, rng);
    }
    if (pout[i] == NA_INTEGER) na_flag = 1;
  }

  scope.finish();
  if (na_flag) warn("NAs produced");
  return out;
}

// =============================================================================
// ZILKD Vectorized C++ Exports
// =============================================================================

// [[Rcpp::export]]
NumericVector dzilkd_cpp(const NumericVector& x,
                         const NumericVector& mu,
                         const NumericVector& phi,
                         const NumericVector& beta,
                         const NumericVector& pi,
                         bool log_p = false,
                         bool truncate = false,
                         int t_cap = -1,
                         int n_threads = 1) {
  const R_xlen_t m = x.size();
  NumericVector out(m);
  if (m == 0) return out;

  const double* px = x.begin();
  const double* pmu = mu.begin();
  const double* pphi = phi.begin();
  const double* pbeta = beta.begin();
  const double* ppi = pi.begin();
  double* pout = out.begin();
  int non_int_flag = 0, nan_flag = 0, range_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:non_int_flag,nan_flag,range_flag) if(n_threads > 1 && m > 512)
  #endif
  {
  lkd::LawCache cache(truncate, t_cap);
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    const double xi = px[i];
    if (ISNAN(xi) || ISNAN(pmu[i]) || ISNAN(pphi[i]) || ISNAN(pbeta[i]) || ISNAN(ppi[i])) {
      pout[i] = NA_REAL;
      continue;
    }
    if (!lkd::valid_params(pmu[i], pphi[i], pbeta[i]) || ppi[i] < 0.0 || ppi[i] > 1.0) {
      pout[i] = R_NaN;
      nan_flag = 1;
      continue;
    }
    if (detail::is_nonint(xi)) {
      non_int_flag = 1;
      pout[i] = log_p ? R_NegInf : 0.0;
      continue;
    }
    if (xi < 0.0) {
      pout[i] = log_p ? R_NegInf : 0.0;
      continue;
    }
    const double rx = std::nearbyint(xi);
    const double lp = lkd::zi_logpmf(cache.get(pmu[i], pphi[i], pbeta[i]), rx, ppi[i]);
    if (std::isnan(lp)) range_flag = 1;
    pout[i] = log_p ? lp : std::exp(lp);
  }
  }
  scope.finish();
  warn_nonint(x, non_int_flag);
  if (nan_flag) warn("NaNs produced (invalid ZILKD parameters)");
  if (range_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
NumericVector pzilkd_cpp(const NumericVector& q,
                         const NumericVector& mu,
                         const NumericVector& phi,
                         const NumericVector& beta,
                         const NumericVector& pi,
                         bool lower_tail = true,
                         bool log_p = false,
                         bool truncate = false,
                         int t_cap = -1,
                         int n_threads = 1) {
  const R_xlen_t m = q.size();
  NumericVector out(m);
  if (m == 0) return out;
  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:nan_flag) if(n_threads > 1 && m > 256)
  #endif
  {
  lkd::LawCache cache(truncate, t_cap);
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    if (ISNAN(q[i]) || ISNAN(mu[i]) || ISNAN(phi[i]) || ISNAN(beta[i]) || ISNAN(pi[i])) {
      out[i] = NA_REAL;
      continue;
    }
    const double val = lkd::valid_params(mu[i], phi[i], beta[i]) && lkd::valid_weight(pi[i])
      ? lkd::zi_cdf(cache.get(mu[i], phi[i], beta[i]), q[i], pi[i], lower_tail, log_p) : R_NaN;
    if (std::isnan(val)) nan_flag = 1;
    out[i] = val;
  }
  }
  scope.finish();
  if (nan_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
NumericVector qzilkd_cpp(const NumericVector& p,
                         const NumericVector& mu,
                         const NumericVector& phi,
                         const NumericVector& beta,
                         const NumericVector& pi,
                         bool lower_tail = true,
                         bool log_p = false,
                         bool truncate = false,
                         int t_cap = -1,
                         int n_threads = 1) {
  const R_xlen_t m = p.size();
  NumericVector out(m);
  if (m == 0) return out;
  int nan_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel num_threads(team_size(n_threads)) reduction(|:nan_flag) if(n_threads > 1 && m > 256)
  #endif
  {
  lkd::LawCache cache(truncate, t_cap);
  #ifdef _OPENMP
  #pragma omp for schedule(static)
  #endif
  for (R_xlen_t i = 0; i < m; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    if (ISNAN(p[i]) || ISNAN(mu[i]) || ISNAN(phi[i]) || ISNAN(beta[i]) || ISNAN(pi[i])) {
      out[i] = NA_REAL;
      continue;
    }
    const double val = lkd::valid_params(mu[i], phi[i], beta[i]) && lkd::valid_weight(pi[i]) && lkd::valid_prob(p[i], log_p)
      ? lkd::zi_quantile(cache.get(mu[i], phi[i], beta[i]), p[i], pi[i], lower_tail, log_p, truncate) : R_NaN;
    if (std::isnan(val)) nan_flag = 1;
    out[i] = val;
  }
  }
  scope.finish();
  if (nan_flag) warn("NaNs produced");
  return out;
}

// [[Rcpp::export]]
IntegerVector rzilkd_cpp(int n_draws,
                         const NumericVector& mu,
                         const NumericVector& phi,
                         const NumericVector& beta,
                         const NumericVector& pi,
                         bool truncate = false,
                         int t_cap = -1,
                         int n_threads = 1) {
  IntegerVector out(n_draws);
  if (n_draws == 0) return out;
  if (mu.size() == 0 || phi.size() == 0 || beta.size() == 0 || pi.size() == 0) return na_draws(n_draws);

  const uint64_t master_seed = draw_master_seed();
  const double* pmu = mu.begin();
  const double* pphi = phi.begin();
  const double* pbeta = beta.begin();
  const double* ppi = pi.begin();
  const R_xlen_t nmu = mu.size(), nphi = phi.size(), nbeta = beta.size(), npi = pi.size();
  int* pout = out.begin();
  int na_flag = 0;

  const detail::InterruptScope scope;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(team_size(n_threads)) reduction(|:na_flag) if(n_threads > 1 && n_draws > 512)
  #endif
  for (int i = 0; i < n_draws; ++i) {
    if (detail::interrupted(8)) continue; // finish() raises the interrupt after the loop
    const double mui = pmu[i % nmu];
    const double phii = pphi[i % nphi];
    const double betai = pbeta[i % nbeta];
    const double pii = ppi[i % npi];
    if (ISNAN(mui) || ISNAN(phii) || ISNAN(betai) || ISNAN(pii) ||
        !lkd::valid_params(mui, phii, betai) || pii < 0.0 || pii > 1.0) {
      pout[i] = NA_INTEGER;
      na_flag = 1;
      continue;
    }
    uint64_t seed_i = master_seed + static_cast<uint64_t>(i) * 0x9e3779b97f4a7c15ULL;
    std::mt19937_64 rng(detail::splitmix64(seed_i));
    if (detail::draw_uniform_rng(rng) < pii) {
      pout[i] = 0;
    } else {
      pout[i] = lkd::rlkd_auto(mui, phii, betai, truncate, t_cap, rng);
    }
    if (pout[i] == NA_INTEGER) na_flag = 1;
  }

  scope.finish();
  if (na_flag) warn("NAs produced");
  return out;
}

// =============================================================================
// Internal Verification Exports (for testthat derivative & Fisher checks)
// =============================================================================

// [[Rcpp::export]]
List qpd2_deriv_test_cpp(int y, int n, double p, double s, double r) {
  qpd2::QPD2Deriv d = qpd2::qpd2_deriv_scalar(y, n, p, s, r, 2, true);
  arma::mat33 F = qpd2::qpd2_canonical_fisher_scalar(n, p, s, r);
  return List::create(
    _["valid"] = d.valid, _["ll"] = d.ll,
    _["grad"] = NumericVector::create(d.dp, d.ds, d.dr),
    _["hess"] = NumericMatrix(3, 3, NumericVector::create(
      d.dpp, d.dps, d.dpr,
      d.dps, d.dss, d.dsr,
      d.dpr, d.dsr, d.drr
    ).begin()),
    _["fisher"] = F
  );
}

// [[Rcpp::export]]
List lkd_deriv_test_cpp(int y, double mu, double phi, double beta, bool truncate = false, int t_cap = -1) {
  if (truncate) {
    const detail::InterruptScope interrupts;
    lkd::TruncEval tv = lkd::eval_trunc_orth(y, mu, phi, beta, 2, t_cap);
    interrupts.finish();
    return List::create(
      _["valid"] = tv.valid, _["ll"] = tv.ll_trunc, _["t.used"] = tv.t_used,
      _["log.Kt"] = tv.log_Kt, _["mu.t"] = tv.mu_t, _["var.t"] = tv.var_t,
      _["grad"] = NumericVector::create(tv.g_mu, tv.g_phi, tv.g_beta),
      _["hess"] = NumericMatrix(3, 3, NumericVector::create(
        tv.h_mumu, tv.h_muphi, tv.h_mubeta,
        tv.h_muphi, tv.h_phiphi, tv.h_phibeta,
        tv.h_mubeta, tv.h_phibeta, tv.h_betabeta
      ).begin())
    );
  }
  lkd::ObsDerivs d = lkd::derivs_orth(y, mu, phi, beta, 2);
  return List::create(
    _["valid"] = d.valid, _["ll"] = d.ll,
    _["grad"] = NumericVector::create(d.g_mu, d.g_phi, d.g_beta),
    _["hess"] = NumericMatrix(3, 3, NumericVector::create(
      d.h_mumu, d.h_muphi, d.h_mubeta,
      d.h_muphi, d.h_phiphi, d.h_phibeta,
      d.h_mubeta, d.h_phibeta, d.h_betabeta
    ).begin())
  );
}

// Draws of one variate of random.hpp: 0 = uniform, 1 = normal, 2 = gamma(a), 3 = Poisson(a),
// 4 = negative binomial(size = a, prob = 1 - q)
// [[Rcpp::export]]
NumericVector random_variate_test_cpp(int n, int kind, double a = 0.0, double q = 0.5) {
  std::mt19937_64 rng(draw_master_seed());
  NumericVector out(n);
  for (double& z : out) {
    z = (kind == 0) ? detail::draw_uniform_rng(rng) : (kind == 1) ? detail::draw_normal_rng(rng)
      : (kind == 2) ? detail::draw_gamma_rng(a, rng)
      : static_cast<double>(kind == 3 ? detail::draw_poisson_rng(a, rng) : detail::draw_nbinom_rng(a, q, 1.0 - q, rng));
  }
  return out;
}

// Functions of random.hpp at x: 0 = log, 1 = exp, 2 = log(1 + x) - x + x^2/2 - x^3/3, 3 = Poisson(lam) probability
// [[Rcpp::export]]
NumericVector random_math_test_cpp(int kind, const NumericVector& x, double lam = 10.0) {
  NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    out[i] = (kind == 0) ? detail::log_arith(x[i]) : (kind == 1) ? detail::exp_arith(x[i])
      : (kind == 2) ? detail::log1p_remainder(x[i]) : detail::poisson_pmf_arith(x[i], lam);
  }
  return out;
}

// Number of threads used when n_threads are requested
// [[Rcpp::export(rng = false)]]
int team_size_test_cpp(int n_threads) {
  return team_size(n_threads);
}

// Constants of the Poisson rejection sampler at the mean lam
// [[Rcpp::export]]
NumericVector poisson_hat_test_cpp(double lam) {
  const detail::PoissonHat h(lam);
  const double center = h.center, s_accept = h.s_accept, s_reject = h.s_reject;
  return NumericVector::create(_["a"] = h.a, _["b"] = h.b, _["hat"] = h.hat, _["squeeze"] = h.squeeze,
                               _["center"] = center, _["s.accept"] = s_accept, _["s.reject"] = s_reject);
}

// Alias table of a QPD-II law: probability of keeping each count, and the count (from 0) taken otherwise
// [[Rcpp::export]]
List alias_table_test_cpp(int n, double p, double s, double r) {
  qpd2::AliasTable t;
  if (!t.build(n, p, s, r)) return List();
  return List::create(_["prob"] = t.prob, _["alias"] = t.alias);
}

// Derivatives at a count held by a double or at a real y >= 10
// [[Rcpp::export]]
List lkd_real_deriv_test_cpp(double y, double mu, double phi, double beta) {
  const lkd::ObsDerivs d = lkd::derivs_orth_real(y, lkd::Kernel(mu, phi, beta, y), 2);
  return List::create(
    _["valid"] = d.valid, _["ll"] = d.ll,
    _["grad"] = NumericVector::create(d.g_mu, d.g_phi, d.g_beta),
    _["hess"] = NumericVector::create(d.h_mumu, d.h_muphi, d.h_mubeta, d.h_phiphi, d.h_phibeta, d.h_betabeta)
  );
}

// Rate derivative J'(y), support end, normalizer, moments, number of terms and truncation bound
// [[Rcpp::export]]
List lkd_law_test_cpp(double y, double mu, double phi, double beta, int t_cap = -1) {
  const lkd::Law law(mu, phi, beta, true, t_cap);
  double jp = NA_REAL, mean, var;
  law.moments(mean, var);
  if (!law.k.degenerate && y >= 1.0) jp = law.k.rate_d1(law.k.point(y));
  return List::create(_["J.prime"] = jp, _["support.end"] = law.xm, _["log.Z"] = law.log_z,
                      _["mean"] = mean, _["var"] = var, _["terms"] = law.terms, _["err"] = law.err);
}
