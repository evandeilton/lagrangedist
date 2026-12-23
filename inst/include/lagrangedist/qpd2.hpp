#ifndef LAGRANGEDIST_QPD2_HPP
#define LAGRANGEDIST_QPD2_HPP

#include <cmath>
#include <limits>
#include <vector>
#include <algorithm>
#include <RcppArmadillo.h>
#include "math_utils.hpp"

namespace lagrangedist {
namespace qpd2 {

using detail::LinearProdEval;
using detail::eval_linear_prod;
using detail::log_choose;
using detail::log1m_exp;
using detail::LogSum;
using detail::CompensatedSum;

struct QPD2Deriv {
  bool valid;
  double ll;
  double dp, ds, dr;
  double dpp, dps, dpr, dss, dsr, drr;
};

// Theorem 2 exact polytope check D(p, n) for strict full-support positivity on {0, ..., n}
inline bool check_qpd2_full_domain(int n, double p, double s, double r) noexcept {
  if (n < 1 || !std::isfinite(p) || !std::isfinite(s) || !std::isfinite(r)) return false;
  if (p <= 0.0 || p >= 1.0) return false;
  if (n == 1) return true;

  const double q = 1.0 - p;
  const double dn = static_cast<double>(n);
  const double nm1 = static_cast<double>(n - 1);
  const double m_pq = std::min(p, q);

  // Denominator endpoints: j = 1 and j = n - 1
  if (1.0 + dn * s + r <= 0.0) return false;
  if (1.0 + dn * s + nm1 * r <= 0.0) return false;

  // Non-negative quadrant (s >= 0, r >= 0) is always strictly admissible
  if (s >= 0.0 && r >= 0.0) return true;

  // Numerator extreme vertices at y = 0 / y = n (k = n, j = 1 and j = n - 1)
  if (m_pq + dn * s + r <= 0.0) return false;
  if (m_pq + dn * s + nm1 * r <= 0.0) return false;

  // Numerator extreme vertex at k = 2 (j = 1): min(p, q) + 2*s + r > 0
  if (m_pq + 2.0 * s + r <= 0.0) return false;

  // For n >= 3 and r < 0, also guard k = n - 1 (j = n - 2) if s < 0 or mixed
  if (n >= 3 && r < 0.0) {
    if (m_pq + static_cast<double>(n - 1) * s + static_cast<double>(n - 2) * r <= 0.0) return false;
  }
  return true;
}

// Parameter classes: regular law, point mass at 0 or n (the limits prob = 0 and prob = 1, and
// size = 0), or outside the parameter space
enum class LawKind { invalid, regular, at_zero, at_n };

inline LawKind law_kind(int n, double p, double s, double r) noexcept {
  const double dn = static_cast<double>(n);
  if (n < 0 || !(p >= 0.0 && p <= 1.0) || !std::isfinite(s) || !std::isfinite(r) ||
      !std::isfinite(dn * s) || !std::isfinite(dn * r) || !std::isfinite(dn * s + dn * r)) {
    return LawKind::invalid;
  }
  if (n == 0) return LawKind::at_zero;
  if (p > 0.0 && p < 1.0) return check_qpd2_full_domain(n, p, s, r) ? LawKind::regular : LawKind::invalid;
  // The conditions of the parameter space with min(p, q) = 0
  if (n >= 2 && !(s >= 0.0 && r >= 0.0)) {
    const double nm1 = dn - 1.0;
    if (dn * s + r <= 0.0 || dn * s + nm1 * r <= 0.0 || 2.0 * s + r <= 0.0) return LawKind::invalid;
  }
  return (p == 0.0) ? LawKind::at_zero : LawKind::at_n;
}

// Scalar log-PMF (boundary indicators I(y >= 1), I(y <= n - 1) enforced)
inline double qpd2_logpmf_scalar(int y, int n, double p, double s, double r,
                                 bool check_full_support = false) noexcept {
  if (n < 1 || p <= 0.0 || p >= 1.0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (check_full_support && !check_qpd2_full_domain(n, p, s, r)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (y < 0 || y > n) {
    return -std::numeric_limits<double>::infinity();
  }
  const double q = 1.0 - p;
  const double dn = static_cast<double>(n);
  const double dy = static_cast<double>(y);
  const int nmy = n - y;
  const double dnmy = static_cast<double>(nmy);

  double lp = log_choose(n, y);
  if (y >= 1) lp += std::log(p);
  if (y <= n - 1) lp += std::log(q);

  if (y >= 2) {
    LinearProdEval e1 = eval_linear_prod(p + dy * s, r, y, 0);
    if (!e1.valid) return -std::numeric_limits<double>::infinity();
    lp += e1.s0;
  }
  if (nmy >= 2) {
    LinearProdEval e2 = eval_linear_prod(q + dnmy * s, r, nmy, 0);
    if (!e2.valid) return -std::numeric_limits<double>::infinity();
    lp += e2.s0;
  }
  if (n >= 2) {
    LinearProdEval e3 = eval_linear_prod(1.0 + dn * s, r, n, 0);
    if (!e3.valid) return -std::numeric_limits<double>::infinity();
    lp -= e3.s0;
  }
  return lp;
}

// Scalar log-PMF + exact canonical 1st & 2nd derivatives (Theorem 5(a))
inline QPD2Deriv qpd2_deriv_scalar(int y, int n, double p, double s, double r,
                                   int order, bool check_full_support = true) noexcept {
  QPD2Deriv out{};
  out.valid = false;
  out.ll = -std::numeric_limits<double>::infinity();

  if (n < 1 || y < 0 || y > n || p <= 0.0 || p >= 1.0) return out;
  if (check_full_support && !check_qpd2_full_domain(n, p, s, r)) return out;

  const double q = 1.0 - p;
  const double dn = static_cast<double>(n);
  const double dy = static_cast<double>(y);
  const int nmy = n - y;
  const double dnmy = static_cast<double>(nmy);

  double ll = log_choose(n, y);
  double dp = 0.0, ds = 0.0, dr = 0.0;
  double dpp = 0.0, dps = 0.0, dpr = 0.0, dss = 0.0, dsr = 0.0, drr = 0.0;

  if (y >= 1) {
    ll += std::log(p);
    if (order >= 1) dp += 1.0 / p;
    if (order >= 2) dpp -= 1.0 / (p * p);
  }
  if (y <= n - 1) {
    ll += std::log(q);
    if (order >= 1) dp -= 1.0 / q;
    if (order >= 2) dpp -= 1.0 / (q * q);
  }

  if (y >= 2) {
    LinearProdEval e1 = eval_linear_prod(p + dy * s, r, y, order);
    if (!e1.valid) return out;
    ll += e1.s0;
    if (order >= 1) {
      dp += e1.s10;
      ds += dy * e1.s10;
      dr += e1.s11;
      if (order >= 2) {
        dpp -= e1.s20;
        dps -= dy * e1.s20;
        dpr -= e1.s21;
        dss -= dy * dy * e1.s20;
        dsr -= dy * e1.s21;
        drr -= e1.s22;
      }
    }
  }

  if (nmy >= 2) {
    LinearProdEval e2 = eval_linear_prod(q + dnmy * s, r, nmy, order);
    if (!e2.valid) return out;
    ll += e2.s0;
    if (order >= 1) {
      dp -= e2.s10;
      ds += dnmy * e2.s10;
      dr += e2.s11;
      if (order >= 2) {
        dpp -= e2.s20;
        dps += dnmy * e2.s20;
        dpr += e2.s21;
        dss -= dnmy * dnmy * e2.s20;
        dsr -= dnmy * e2.s21;
        drr -= e2.s22;
      }
    }
  }

  if (n >= 2) {
    LinearProdEval e3 = eval_linear_prod(1.0 + dn * s, r, n, order);
    if (!e3.valid) return out;
    ll -= e3.s0;
    if (order >= 1) {
      ds -= dn * e3.s10;
      dr -= e3.s11;
      if (order >= 2) {
        dss += dn * dn * e3.s20;
        dsr += dn * e3.s21;
        drr += e3.s22;
      }
    }
  }

  out.valid = true;
  out.ll = ll;
  out.dp = dp; out.ds = ds; out.dr = dr;
  out.dpp = dpp; out.dps = dps; out.dpr = dpr;
  out.dss = dss; out.dsr = dsr; out.drr = drr;
  return out;
}

// Exact O(n) canonical 3x3 Fisher information matrix I_can (Theorem 5(b))
inline arma::mat33 qpd2_canonical_fisher_scalar(int n, double p, double s, double r) noexcept {
  arma::mat33 I(arma::fill::zeros);
  if (!check_qpd2_full_domain(n, p, s, r)) {
    I.fill(std::numeric_limits<double>::quiet_NaN());
    return I;
  }
  for (int y = 0; y <= n; ++y) {
    QPD2Deriv d = qpd2_deriv_scalar(y, n, p, s, r, 1, false);
    if (!d.valid) continue;
    const double py = std::exp(d.ll);
    I(0, 0) += py * d.dp * d.dp;
    I(0, 1) += py * d.dp * d.ds;
    I(0, 2) += py * d.dp * d.dr;
    I(1, 1) += py * d.ds * d.ds;
    I(1, 2) += py * d.ds * d.dr;
    I(2, 2) += py * d.dr * d.dr;
  }
  I(1, 0) = I(0, 1);
  I(2, 0) = I(0, 2);
  I(2, 1) = I(1, 2);
  return I;
}

// log sum_{k=from}^{to} P(Y = k)
inline double qpd2_log_sum(int from, int to, int n, double p, double s, double r) noexcept {
  LogSum acc;
  for (int k = from; k <= to; ++k) acc.add(qpd2_logpmf_scalar(k, n, p, s, r, false));
  return std::min(acc.value(), 0.0);
}

// CDF or upper tail, each by direct summation of its own probabilities
inline double qpd2_cdf_scalar(double q_real, int n, double p, double s, double r,
                              bool lower_tail, bool log_p) noexcept {
  const LawKind kind = law_kind(n, p, s, r);
  if (kind == LawKind::invalid || std::isnan(q_real)) return std::numeric_limits<double>::quiet_NaN();
  const double qf = detail::floor_quantile(q_real);
  const bool below = q_real < 0.0 || (kind == LawKind::at_n && qf < static_cast<double>(n));
  const bool above = !below && (kind != LawKind::regular || qf >= static_cast<double>(n));
  if (below || above) {
    const bool one = (above == lower_tail);
    return log_p ? (one ? 0.0 : -std::numeric_limits<double>::infinity()) : (one ? 1.0 : 0.0);
  }
  const int qi = static_cast<int>(qf);
  double log_val = lower_tail ? qpd2_log_sum(0, qi, n, p, s, r) : qpd2_log_sum(qi + 1, n, n, p, s, r);
  if (!log_p) return std::exp(log_val);
  // log(P) for P near 1 is accurate only through the opposite tail
  if (log_val > -0.01) {
    log_val = log1m_exp(lower_tail ? qpd2_log_sum(qi + 1, n, n, p, s, r) : qpd2_log_sum(0, qi, n, p, s, r));
  }
  return log_val;
}

// Candidate for the quantile by one pass over the mass function; see qpd2_quantile_scalar
inline double qpd2_quantile_search(double prob_in, int n, double p, double s, double r,
                                   bool lower_tail, bool log_p) noexcept {
  const LawKind kind = law_kind(n, p, s, r);
  if (kind == LawKind::invalid || std::isnan(prob_in) ||
      (log_p ? prob_in > 0.0 : (prob_in < 0.0 || prob_in > 1.0))) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (kind == LawKind::at_zero) return 0.0;
  if (kind == LawKind::at_n) return static_cast<double>(n);
  if (log_p) {
    if (prob_in == -std::numeric_limits<double>::infinity()) return lower_tail ? 0.0 : static_cast<double>(n);
    if (prob_in == 0.0) return lower_tail ? static_cast<double>(n) : 0.0;
  } else {
    if (prob_in == 0.0) return lower_tail ? 0.0 : static_cast<double>(n);
    if (prob_in == 1.0) return lower_tail ? static_cast<double>(n) : 0.0;
  }

  // IEEE 754 round-trip guard: 64 * DBL_EPSILON in log-space
  const double eps_guard = 64.0 * std::numeric_limits<double>::epsilon();

  // log(P) for P near 1 is resolved by its complement, as in qpd2_cdf_scalar
  double log_in = log_p ? prob_in : std::log(prob_in);
  if (log_p && log_in > -0.01) {
    log_in = log1m_exp(log_in);
    lower_tail = !lower_tail;
  }

  if (lower_tail) {
    const double target_log = log_in + std::log1p(-eps_guard);
    LogSum cdf;
    for (int k = 0; k <= n; ++k) {
      cdf.add(qpd2_logpmf_scalar(k, n, p, s, r, false));
      if (cdf.value() >= target_log) return static_cast<double>(k);
    }
    return static_cast<double>(n);
  } else {
    // Upper tail: want smallest x such that S(x) = P(X > x) <= target_s
    // Walk downward from n summing P(X = k) in log-space:
    // S(n) = 0, S(k - 1) = S(k) + P(X = k).
    const double target_log_s = log_in - std::log1p(-eps_guard);
    LogSum tail;
    for (int k = n; k >= 1; --k) {
      tail.add(qpd2_logpmf_scalar(k, n, p, s, r, false));
      if (tail.value() > target_log_s) return static_cast<double>(k);
    }
    return 0.0;
  }
}

// Quantile inf{x in 0..n : F(x) >= p}, with F as computed by qpd2_cdf_scalar on the same scale
inline double qpd2_quantile_scalar(double prob_in, int n, double p, double s, double r,
                                   bool lower_tail, bool log_p) noexcept {
  const double x = qpd2_quantile_search(prob_in, n, p, s, r, lower_tail, log_p);
  if (std::isnan(x) || law_kind(n, p, s, r) != LawKind::regular) return x;
  return detail::refine_quantile(x, prob_in, lower_tail, log_p, static_cast<double>(n), false,
    [&](double v) { return qpd2_cdf_scalar(v, n, p, s, r, lower_tail, log_p); });
}

// Ch. 16 Sequential inversion RNG (takes uniform u in [0, 1))
inline int qpd2_rng_inversion_u(double u, int n, double p, double s, double r) noexcept {
  CompensatedSum cdf;
  for (int k = 0; k < n; ++k) {
    cdf.add(std::exp(qpd2_logpmf_scalar(k, n, p, s, r, false)));
    if (u <= cdf.value()) return k;
  }
  return n;
}

// Ch. 16 Walker's Alias Table (O(n) setup, O(1) draw) for scalar parameter batches
struct AliasTable {
  int K;
  std::vector<double> prob;
  std::vector<int> alias;

  bool build(int n, double p, double s, double r) {
    if (!check_qpd2_full_domain(n, p, s, r)) return false;
    K = n + 1;
    prob.assign(K, 0.0);
    alias.assign(K, 0);
    std::vector<double> scaled(K, 0.0);
    std::vector<int> small_idx, large_idx;
    small_idx.reserve(K);
    large_idx.reserve(K);

    CompensatedSum sum_p;
    for (int k = 0; k < K; ++k) {
      scaled[k] = std::exp(qpd2_logpmf_scalar(k, n, p, s, r, false));
      sum_p.add(scaled[k]);
    }
    const double factor = static_cast<double>(K) / sum_p.value();
    for (int k = 0; k < K; ++k) {
      scaled[k] *= factor;
      if (scaled[k] < 1.0) small_idx.push_back(k);
      else large_idx.push_back(k);
    }
    while (!small_idx.empty() && !large_idx.empty()) {
      int l = small_idx.back(); small_idx.pop_back();
      int g = large_idx.back(); large_idx.pop_back();
      prob[l] = scaled[l];
      alias[l] = g;
      scaled[g] = (scaled[g] + scaled[l]) - 1.0;
      if (scaled[g] < 1.0) small_idx.push_back(g);
      else large_idx.push_back(g);
    }
    while (!large_idx.empty()) { prob[large_idx.back()] = 1.0; large_idx.pop_back(); }
    while (!small_idx.empty()) { prob[small_idx.back()] = 1.0; small_idx.pop_back(); }
    return true;
  }

  inline int draw(double u1, double u2) const noexcept {
    int i = static_cast<int>(u1 * static_cast<double>(K));
    if (i >= K) i = K - 1;
    return (u2 < prob[i]) ? i : alias[i];
  }
};

} // namespace qpd2
} // namespace lagrangedist

#endif // LAGRANGEDIST_QPD2_HPP
