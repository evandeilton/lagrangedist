#ifndef LAGRANGEDIST_LKD_HPP
#define LAGRANGEDIST_LKD_HPP

#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <algorithm>
#include <RcppArmadillo.h>
#include "math_utils.hpp"

namespace lagrangedist {
namespace lkd {

using detail::LinearProdEval;
using detail::eval_linear_prod;
using detail::log_sum_exp2;
using detail::log1m_exp;
using detail::LogSum;
using detail::CompensatedSum;
using detail::draw_poisson_rng;
using detail::draw_nbinom_rng;

// Smooth psi(beta) = log(1 - beta) / beta, C^inf at beta = 0
inline double psi(double beta) noexcept {
  if (std::abs(beta) < 1e-4) {
    // -sum_{k=0}^6 beta^k / (k+1) via Horner's method
    return -1.0 + beta * (-0.5 + beta * (-1.0 / 3.0 + beta * (-0.25
           + beta * (-0.2 + beta * (-1.0 / 6.0 + beta * (-1.0 / 7.0))))));
  }
  return std::log1p(-beta) / beta;
}

// Smooth psi'(beta)
inline double dpsi(double beta) noexcept {
  if (std::abs(beta) < 1e-3) {
    // -sum_{k=0}^8 (k+1)/(k+2) * beta^k via Horner's method
    return -0.5 + beta * (-2.0 / 3.0 + beta * (-0.75 + beta * (-0.8
           + beta * (-5.0 / 6.0 + beta * (-6.0 / 7.0 + beta * (-7.0 / 8.0
           + beta * (-8.0 / 9.0 + beta * (-0.9))))))));
  }
  return -(beta + (1.0 - beta) * std::log1p(-beta)) / (beta * beta * (1.0 - beta));
}

// Smooth psi''(beta) — 12-term Horner Taylor for |beta| < 1e-2 (eliminates beta^3 cancellation)
inline double d2psi(double beta) noexcept {
  if (std::abs(beta) < 1e-2) {
    // -sum_{k=0}^{11} (k+1)(k+2)/(k+3) * beta^k
    double acc = -12.0 * 13.0 / 14.0;
    for (int k = 10; k >= 0; --k) {
      const double dk = static_cast<double>(k);
      acc = acc * beta - ((dk + 1.0) * (dk + 2.0) / (dk + 3.0));
    }
    return acc;
  }
  const double omb = 1.0 - beta;
  const double b2 = beta * beta;
  const double num = beta * (2.0 - 3.0 * beta) + 2.0 * omb * omb * std::log1p(-beta);
  return num / (b2 * beta * omb * omb);
}

// Exact involution symmetry: P(Y=y | mu, phi, beta) == P(Y=y | mu, phi, -beta/(1-beta))
inline double fold_beta_nonneg(double beta) noexcept {
  return (beta < 0.0) ? (-beta / (1.0 - beta)) : beta;
}

// Minimum non-truncated dispersion phi_min(beta) = max(1 - beta, 1 / (1 - beta))
inline double phi_min_full(double beta) noexcept {
  const double omb = 1.0 - beta;
  return std::max(omb, 1.0 / omb);
}

// Parameter space of the distribution functions. mu = 0 and phi = Inf are the limits a = 0, where the
// law is a point mass at 0; beta = 1 and beta = -Inf (its mirror image) have no finite psi(beta).
inline bool valid_params(double mu, double phi, double beta) noexcept {
  return mu >= 0.0 && std::isfinite(mu) && phi > 0.0 && beta < 1.0 && std::isfinite(beta);
}
inline bool is_point_mass(double mu, double phi) noexcept { return mu == 0.0 || std::isinf(phi); }

// Largest count used internally; one below INT_MAX so that k + 1 never overflows
constexpr int kMaxCount = std::numeric_limits<int>::max() - 1;

// Work bound on one summation (roughly 10 s); a sum that needs more terms is reported as NaN
constexpr int kMaxTerms = 200000000;

// Log-scale margin of a negligible remainder: e^-39 = 1.2e-17 is below eps / 2, so adding the
// remainder would not change a double-precision sum
constexpr double kLogNegl = 39.0;

// Log of a probability that underflows to 0 in double precision
constexpr double kLogZero = -745.0;

// Range-checked conversion of a non-negative double to int. The value kMaxCount means "kMaxCount or
// more": a sum that reaches it before its tail is negligible is reported as NaN.
inline int to_count(double v) noexcept {
  return (v < static_cast<double>(kMaxCount)) ? static_cast<int>(v) : kMaxCount;
}

// Maximal finite valid support x_max when d(b, beta) = -(b + min(beta, 0)) > 0; returns -1 if non-truncated
inline int xmax_support(double a, double b, double beta) noexcept {
  const double d = -(b + std::min(beta, 0.0));
  // On the boundary d is exactly 0, but rounding in b leaves a residue of order eps * (1 - beta + |beta|);
  // a residue of that size is the non-truncated case, not a finite support of ~1e16 points.
  // The residue is at most eps / 2 when phi is one rounding away from phi_min; 16 also covers phi
  // obtained through a link function (exp, plogis).
  const double tol = 16.0 * std::numeric_limits<double>::epsilon() * (1.0 - beta + std::abs(beta));
  if (d <= tol) return -1;
  const double ratio = (a + std::abs(beta)) / d;
  if (!std::isfinite(ratio) || ratio <= 1.0) return 1;
  // Exact ceiling - 1 (smallest integer strictly below ratio), guarding integer exactness
  const double c = std::ceil(ratio - 1e-12);
  int xm = to_count(c - 1.0);
  if (xm < 1) xm = 1;
  // Guard exact positivity at xm
  while (xm > 1) {
    const double t_lo = a + b * xm + beta;
    const double t_hi = a + (b + beta) * xm - beta;
    if (t_lo > 0.0 && t_hi > 0.0) break;
    --xm;
  }
  return xm;
}

// Map (a, b, beta) with beta < 0 to the beta >= 0 parameters of the same PMF
inline void fold_shape(double& a, double& b, double& beta) noexcept {
  if (beta >= 0.0) return;
  const double omb = 1.0 - beta;
  a /= omb;
  b = (b + beta) / omb;
  beta = -beta / omb;
}

// TRUE when sum_{k > x} (k + 1)^m p(k) < exp(log_ref - kLogNegl).
// The tail is bounded by a geometric series: rho >= p(k+1)/p(k) for all k >= x (needs x >= 2).
// The default m = 4 covers the largest moment in use, the square of a score term of order k^2;
// m = 0 is enough for a probability.
inline bool tail_negligible(int x, double lp, double lp_prev, double log_ref,
                            double a, double b, double beta, int m = 4) noexcept {
  if (x < 2 || lp - log_ref > -kLogNegl) return false;
  if (lp == -std::numeric_limits<double>::infinity()) return lp_prev == lp; // no mass left to add
  fold_shape(a, b, beta);
  const double dx = static_cast<double>(x);
  double rho;
  if (b >= 0.0) {
    // p(k+1)/p(k) <= (b + beta + (a - beta)^+ / (k+1)) * exp(b psi(beta)) * (1 + beta/b)^(b/beta)
    double lg = 0.0;
    const double r = beta / b;
    if (b > 0.0 && std::isfinite(r)) lg = b * psi(beta) + (r > 0.0 ? std::log1p(r) / r : 1.0);
    rho = (b + beta + std::max(0.0, a - beta) / (dx + 1.0)) * std::exp(lg);
  } else {
    // Log-concave while a + b*k >= beta (ratio decreasing); past that point the second bound holds
    rho = std::max(std::exp(lp - lp_prev),
                   beta * std::max(1.0, 3.0 / ((1.0 - beta) * (dx + 2.0))));
  }
  const double g = (dx + 2.0) / (dx + 1.0);
  for (int i = 0; i < m; ++i) rho *= g;
  if (!(rho < 1.0)) return false;
  return lp + m * std::log1p(dx) + std::log(rho) - std::log1p(-rho) - log_ref < -kLogNegl;
}

struct ObsDerivs {
  bool valid;
  double ll;
  double g_mu, g_phi, g_beta;
  double h_mumu, h_muphi, h_mubeta, h_phiphi, h_phibeta, h_betabeta;
};

struct TruncEval {
  bool valid;
  int t_used;
  double log_Kt, mu_t, var_t;
  double ll_trunc;
  double g_mu, g_phi, g_beta;
  double h_mumu, h_muphi, h_mubeta, h_phiphi, h_phibeta, h_betabeta;
};

// log(a) for a = mu * w, on the log scale when the product is subnormal or zero
inline double log_a(double a, double mu, double w) noexcept {
  return (a >= std::numeric_limits<double>::min()) ? std::log(a) : std::log(mu) + std::log(w);
}

// Scalar log-PMF in (mu, b, beta)
inline double logpmf_mubbeta(int y, double mu, double b, double beta) noexcept {
  if (mu <= 0.0 || beta >= 1.0 || !std::isfinite(mu) || !std::isfinite(b) || !std::isfinite(beta)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double one_m = 1.0 - b - beta;
  if (one_m <= 0.0) return std::numeric_limits<double>::quiet_NaN();
  if (y < 0) return -std::numeric_limits<double>::infinity();

  const double a = mu * one_m;
  const double dy = static_cast<double>(y);
  const double psib = psi(beta);

  double lp = (a + b * dy) * psib - std::lgamma(dy + 1.0);
  if (y >= 1) lp += log_a(a, mu, one_m);
  if (y >= 2) {
    LinearProdEval ev = eval_linear_prod(a + b * dy, beta, y, 0);
    if (!ev.valid) return -std::numeric_limits<double>::infinity();
    lp += ev.s0;
  }
  return lp;
}

// First count with non-negligible mass in a sum over 0..last: for large mu the terms far below the
// mode are skipped, so the cost grows with the standard deviation instead of mu. The skipped mass is
// negligible relative to min(p(m), exp(log_ref)), m = min(mu, last). Returns 0 unless the PMF is
// log-concave on [1, m], where p(k-1)/p(k) is largest at the right end of the skipped range.
// Below mu = 1000 the full sum takes microseconds and there is nothing to gain.
inline int first_count(int last, double mu, double b, double beta,
                       double log_ref = std::numeric_limits<double>::infinity()) noexcept {
  if (mu < 1000.0 || last < 1000) return 0;
  const int m = std::min(to_count(mu), last);
  const double dm = static_cast<double>(m);
  const double sd = std::sqrt(mu * (1.0 - beta)) / (1.0 - b - beta);
  double a = mu * (1.0 - b - beta), fb = b, ft = beta;
  fold_shape(a, fb, ft);
  if (fb < 0.0) {
    if (a + fb * dm < ft) return 0;
  } else {
    // (log p)'' < 0 at x when h(x) > 0, from 1/v <= trigamma(v) <= 1/(v - 1/2);
    // h is concave in x, so its sign at the two ends covers the interval
    const double bt = fb + ft;
    const double c1 = (a + ft - fb) * (a + ft - fb);
    const auto h = [&](double x) {
      return c1 * (a + bt * x - 0.5 * ft) - 2.5 * bt * bt * (a + fb * x + ft) * (x + 1.0);
    };
    if (!(h(1.0) > 0.0 && h(dm) > 0.0)) return 0;
  }
  const double lm = logpmf_mubbeta(m, mu, b, beta);
  const double cut = std::min(lm, log_ref) - kLogNegl - 4.0 * std::log1p(dm);
  if (!(logpmf_mubbeta(0, mu, b, beta) < cut)) return 0;
  // A Gaussian left tail reaches e^-39 at sqrt(2 * 39) = 8.8 sd: start at 8 sd and double as needed.
  // When m is far below the mode the log-slope at m gives a shorter distance.
  const double slope = lm - logpmf_mubbeta(m - 1, mu, b, beta);
  const double reach = (slope > 0.0) ? std::min(8.0 * sd, (lm - cut) / slope) : 8.0 * sd;
  for (double d = std::ceil(std::max(1.0, reach)); d < dm - 2.0; d *= 2.0) {
    const int s = m - static_cast<int>(d);
    const double lp = logpmf_mubbeta(s - 1, mu, b, beta);
    const double lr = lp - logpmf_mubbeta(s, mu, b, beta);
    if (lr < 0.0 && lp - std::log(-std::expm1(lr)) < cut) return s;
  }
  return 0;
}

// log sum_{k=from}^{to} p(k), stopping once the remaining tail is negligible (weight (k + 1)^m, see
// tail_negligible). If the support ends before `to`, `to` is lowered to the last valid point.
// NaN when kMaxCount or kMaxTerms is reached with a non-negligible remainder, or when p(0) is not
// finite on the log scale (mu * w overflows).
inline double log_pmf_sum(int from, int& to, double mu, double b, double beta, int m = 4) noexcept {
  const double a = mu * (1.0 - b - beta);
  const int last = std::min(to, kMaxCount);
  LogSum acc;
  double lp_prev = -std::numeric_limits<double>::infinity();
  from = std::max(from, first_count(last, mu, b, beta));
  for (int k = from; k <= last; ++k) {
    const double lp = logpmf_mubbeta(k, mu, b, beta);
    if (std::isnan(lp) || (k == 0 && !std::isfinite(lp))) return std::numeric_limits<double>::quiet_NaN();
    if (!std::isfinite(lp)) { to = k - 1; break; }
    acc.add(lp);
    // The sum is at least its largest term, so the full test is needed only below that margin
    if (k > from && lp - acc.top <= -kLogNegl &&
        tail_negligible(k, lp, lp_prev, acc.value(), a, b, beta, m)) break;
    if (k == kMaxCount || k - from >= kMaxTerms) return std::numeric_limits<double>::quiet_NaN();
    lp_prev = lp;
  }
  return acc.value();
}

// Probability of the counts above kMaxCount: 0 when it underflows or lies beyond a finite support,
// NaN when it cannot be represented by int counts
inline double prob_beyond_range(double mu, double phi, double beta, bool truncate, int t_cap) noexcept {
  const double w = std::sqrt((1.0 - beta) / phi);
  double a = mu * w;
  double b = 1.0 - beta - w;
  const int xm = xmax_support(a, b, beta);
  if ((xm >= 0 && xm < kMaxCount) || (truncate && t_cap > 0)) return 0.0;
  fold_shape(a, b, beta);
  const double lp = logpmf_mubbeta(kMaxCount, mu, b, beta);
  const double lp_prev = logpmf_mubbeta(kMaxCount - 1, mu, b, beta);
  return tail_negligible(kMaxCount, lp, lp_prev, kLogZero + kLogNegl, a, b, beta)
    ? 0.0 : std::numeric_limits<double>::quiet_NaN();
}

// Scalar log-PMF in orthogonal (mu, phi, beta)
inline double logpmf_orth(int y, double mu, double phi, double beta) noexcept {
  if (mu <= 0.0 || phi <= 0.0 || beta >= 1.0 ||
      !std::isfinite(mu) || !std::isfinite(phi) || !std::isfinite(beta)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double w = std::sqrt((1.0 - beta) / phi);
  const double b = 1.0 - beta - w;
  return logpmf_mubbeta(y, mu, b, beta);
}

// Observation-level log-PMF + exact 1st & 2nd derivatives in orthogonal (mu, phi, beta) (Theorem 6)
inline ObsDerivs derivs_orth(int y, double mu, double phi, double beta, int order) noexcept {
  ObsDerivs out{};
  out.valid = false;
  out.ll = -std::numeric_limits<double>::infinity();

  if (y < 0 || mu <= 0.0 || phi <= 0.0 || beta >= 1.0) return out;

  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const double dy = static_cast<double>(y);
  const double A = a + b * dy;
  const double psib = psi(beta);
  const double ind1 = (y >= 1) ? 1.0 : 0.0;

  double ll = A * psib - std::lgamma(dy + 1.0);
  if (y >= 1) ll += log_a(a, mu, w);

  LinearProdEval ev{true, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (y >= 2) {
    ev = eval_linear_prod(A, beta, y, order);
    if (!ev.valid) return out;
    ll += ev.s0;
  }

  out.valid = true;
  out.ll = ll;
  if (order <= 0) return out;

  // Partial derivatives of (a, b, A) wrt (mu, phi, beta):
  //   a = mu * w,  b = (1 - beta) - w,  A = (mu - y)*w + (1 - beta)*y
  //   dw/dphi  = -w / (2*phi)
  //   dw/dbeta = -w / (2*(1 - beta))
  const double dw_dphi = -w / (2.0 * phi);
  const double dw_dbeta = -w / (2.0 * omb);
  const double mmy = mu - dy;

  const double dA_dmu = w;
  const double dA_dphi = mmy * dw_dphi;
  const double dA_dbeta = mmy * dw_dbeta - dy;

  const double dpsib = dpsi(beta);
  const double C1 = psib + ev.s10;

  // 1st derivatives wrt (mu, phi, beta)
  out.g_mu = ind1 / mu + dA_dmu * C1;
  out.g_phi = ind1 * (dw_dphi / w) + dA_dphi * C1; // dw_dphi / w = -1/(2*phi)
  out.g_beta = ind1 * (dw_dbeta / w) + dA_dbeta * C1 + A * dpsib + ev.s11;

  if (order <= 1) return out;

  // 2nd derivatives of w and A:
  //   d2w/dphi2     =  3*w / (4*phi^2)
  //   d2w/dphi dbeta =  w / (4*phi*(1-beta))
  //   d2w/dbeta2    = -w / (4*(1-beta)^2)
  const double d2w_dphi2 = 3.0 * w / (4.0 * phi * phi);
  const double d2w_dphibeta = w / (4.0 * phi * omb);
  const double d2w_dbeta2 = -w / (4.0 * omb * omb);

  const double d2psib = d2psi(beta);

  // For l_i = ind1 * (log(mu) + log(w)) + A * psi(beta) + sum log(A + beta*j) - lgamma(y+1):
  // Note: d(log w)/dphi = -1/(2*phi), d2(log w)/dphi2 = 1/(2*phi^2)
  //       d(log w)/dbeta = -1/(2*(1-beta)), d2(log w)/dbeta2 = -1/(2*(1-beta)^2)
  //       d2(log w)/(dphi dbeta) = 0!
  out.h_mumu = -ind1 / (mu * mu) - dA_dmu * dA_dmu * ev.s20;

  out.h_muphi = dw_dphi * C1 - dA_dmu * dA_dphi * ev.s20;

  out.h_mubeta = dw_dbeta * C1 + dA_dmu * dpsib - dA_dmu * (dA_dbeta * ev.s20 + ev.s21);

  out.h_phiphi = ind1 / (2.0 * phi * phi) + (mmy * d2w_dphi2) * C1 - dA_dphi * dA_dphi * ev.s20;

  out.h_phibeta = (mmy * d2w_dphibeta) * C1 + dA_dphi * dpsib
                - dA_dphi * (dA_dbeta * ev.s20 + ev.s21);

  out.h_betabeta = -ind1 / (2.0 * omb * omb) + (mmy * d2w_dbeta2) * C1
                 + 2.0 * dA_dbeta * dpsib + A * d2psib
                 - (dA_dbeta * dA_dbeta * ev.s20 + 2.0 * dA_dbeta * ev.s21 + ev.s22);

  return out;
}

// Truncated Normalized LKD (Theorem 4): exact normalizer K_t, exact moments, exact score & Hessian
inline TruncEval eval_trunc_orth(int y, double mu, double phi, double beta,
                                 int order, int t_cap = -1) noexcept {
  TruncEval out{};
  out.valid = false;
  out.ll_trunc = -std::numeric_limits<double>::infinity();

  if (y < 0 || mu <= 0.0 || phi <= 0.0 || beta >= 1.0) return out;
  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;

  int xm = xmax_support(a, b, beta);
  int t_used = xm;
  if (xm < 0) {
    // Non-truncated domain; if user forced t_cap > 0, use t_cap; else return non-truncated evaluation
    if (t_cap > 0) {
      t_used = t_cap;
    } else {
      ObsDerivs d = derivs_orth(y, mu, phi, beta, order);
      if (!d.valid) return out;
      out.valid = true;
      out.t_used = -1;
      out.log_Kt = 0.0;
      out.mu_t = mu;
      out.var_t = phi * mu;
      out.ll_trunc = d.ll;
      out.g_mu = d.g_mu; out.g_phi = d.g_phi; out.g_beta = d.g_beta;
      out.h_mumu = d.h_mumu; out.h_muphi = d.h_muphi; out.h_mubeta = d.h_mubeta;
      out.h_phiphi = d.h_phiphi; out.h_phibeta = d.h_phibeta; out.h_betabeta = d.h_betabeta;
      return out;
    }
  } else if (t_cap > 0 && t_cap < xm) {
    t_used = t_cap;
  }

  if (y > t_used) return out;

  const ObsDerivs dy = derivs_orth(y, mu, phi, beta, order);
  if (!dy.valid) return out;

  // One pass over the support in O(1) memory: with q = p(x) / sum_{k<=x} p(k), means follow
  // E += q * (v - E) and covariances C = (1 - q) * (C + q * dv_i * dv_j), free of cancellation
  double log_Kt = -std::numeric_limits<double>::infinity();
  double mu_t = 0.0, var_t = 0.0;
  double eg[3] = {0.0, 0.0, 0.0};
  double eH[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; // (mumu, muphi, mubeta, phiphi, phibeta, betabeta)
  double cg[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double ll_prev = log_Kt;

  t_used = std::min(t_used, kMaxCount);
  const int x0 = first_count(t_used, mu, b, beta);
  for (int x = x0; x <= t_used; ++x) {
    const ObsDerivs d = derivs_orth(x, mu, phi, beta, order);
    if (!d.valid) {
      if (x == x0) return out;
      t_used = x - 1;
      break;
    }
    log_Kt = log_sum_exp2(log_Kt, d.ll);
    const double q = std::exp(d.ll - log_Kt);
    const double dm = static_cast<double>(x) - mu_t;
    mu_t += q * dm;
    var_t = (1.0 - q) * (var_t + q * dm * dm);
    if (order >= 1) {
      const double d0 = d.g_mu - eg[0];
      const double d1 = d.g_phi - eg[1];
      const double d2 = d.g_beta - eg[2];
      eg[0] += q * d0;
      eg[1] += q * d1;
      eg[2] += q * d2;
      if (order >= 2) {
        eH[0] += q * (d.h_mumu - eH[0]);
        eH[1] += q * (d.h_muphi - eH[1]);
        eH[2] += q * (d.h_mubeta - eH[2]);
        eH[3] += q * (d.h_phiphi - eH[3]);
        eH[4] += q * (d.h_phibeta - eH[4]);
        eH[5] += q * (d.h_betabeta - eH[5]);

        cg[0] = (1.0 - q) * (cg[0] + q * d0 * d0);
        cg[1] = (1.0 - q) * (cg[1] + q * d0 * d1);
        cg[2] = (1.0 - q) * (cg[2] + q * d0 * d2);
        cg[3] = (1.0 - q) * (cg[3] + q * d1 * d1);
        cg[4] = (1.0 - q) * (cg[4] + q * d1 * d2);
        cg[5] = (1.0 - q) * (cg[5] + q * d2 * d2);
      }
    }
    if (tail_negligible(x, d.ll, ll_prev, log_Kt, a, b, beta)) break;
    if (x == kMaxCount || x - x0 >= kMaxTerms) {
      out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
      return out;
    }
    ll_prev = d.ll;
  }
  if (y > t_used || !std::isfinite(log_Kt)) return out;

  out.valid = true;
  out.t_used = t_used;
  out.log_Kt = log_Kt;
  out.mu_t = mu_t;
  out.var_t = var_t;
  out.ll_trunc = dy.ll - log_Kt;

  if (order >= 1) {
    out.g_mu = dy.g_mu - eg[0];
    out.g_phi = dy.g_phi - eg[1];
    out.g_beta = dy.g_beta - eg[2];
    if (order >= 2) {
      // Theorem 4(c): H_trunc = H_y - E_trunc[H_X] - Cov_trunc(g_X)
      out.h_mumu     = dy.h_mumu     - eH[0] - cg[0];
      out.h_muphi    = dy.h_muphi    - eH[1] - cg[1];
      out.h_mubeta   = dy.h_mubeta   - eH[2] - cg[2];
      out.h_phiphi   = dy.h_phiphi   - eH[3] - cg[3];
      out.h_phibeta  = dy.h_phibeta  - eH[4] - cg[4];
      out.h_betabeta = dy.h_betabeta - eH[5] - cg[5];
    }
  }
  return out;
}

// Bound on the number of terms of a direct upper sum: kLogNegl over the asymptotic decay rate
inline double upper_sum_length(double a, double b, double beta) noexcept {
  fold_shape(a, b, beta);
  const double r = beta / b;
  double lg = 0.0;
  if (b > 0.0 && std::isfinite(r)) lg = b * psi(beta) + (r > 0.0 ? std::log1p(r) / r : 1.0);
  const double rate = -(std::log(b + beta) + lg);
  return (rate > 0.0) ? kLogNegl / rate : std::numeric_limits<double>::infinity();
}

// CDF or upper tail of the LKD (non-truncated and truncated). The requested tail is summed directly
// where it is small; log(P) for P near 1 is obtained from the opposite tail.
inline double lkd_cdf_scalar(double q_real, double mu, double phi, double beta,
                             bool lower_tail, bool log_p,
                             bool truncate = false, int t_cap = -1) noexcept {
  const double neg_inf = -std::numeric_limits<double>::infinity();
  if (!valid_params(mu, phi, beta) || std::isnan(q_real)) return std::numeric_limits<double>::quiet_NaN();
  const double p_one = log_p ? 0.0 : 1.0;
  const double p_zero = log_p ? neg_inf : 0.0;
  if (q_real < 0.0) return lower_tail ? p_zero : p_one;
  if (!std::isfinite(q_real) || is_point_mass(mu, phi)) return lower_tail ? p_one : p_zero;

  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const int xm = xmax_support(a, b, beta);
  const int qi = to_count(detail::floor_quantile(q_real));

  if (!lower_tail && qi >= kMaxCount) {
    const double tail = prob_beyond_range(mu, phi, beta, truncate, t_cap);
    return log_p ? std::log(tail) : tail;
  }

  // Truncated finite-support case: the two partial sums add up to the normalizing constant
  if (truncate && (xm >= 0 || t_cap > 0)) {
    int t_lim = (xm >= 0) ? xm : t_cap;
    if (t_cap > 0 && t_cap < t_lim) t_lim = t_cap;
    if (qi >= t_lim && t_lim < kMaxCount) return lower_tail ? p_one : p_zero;
    int to_lo = qi, to_up = t_lim;
    const double lo = log_pmf_sum(0, to_lo, mu, b, beta);
    const double up = log_pmf_sum(qi + 1, to_up, mu, b, beta, 0);
    if (std::isnan(lo) || std::isnan(up)) return std::numeric_limits<double>::quiet_NaN();
    const double num = lower_tail ? lo : up;
    const double other = lower_tail ? up : lo;
    const double log_Kt = log_sum_exp2(lo, up);
    const double log_val = (num <= other) ? num - log_Kt : log1m_exp(std::min(0.0, other - log_Kt));
    return log_p ? log_val : std::exp(log_val);
  }

  // Non-truncated case, upper tail beyond the mean
  const bool beyond_mean = static_cast<double>(qi) >= mu;
  const bool long_tail = xm < 0 && !(upper_sum_length(a, b, beta) < 1e5);
  if (!lower_tail && beyond_mean && !long_tail) {
    int to = (xm >= 0) ? xm : kMaxCount;
    const double log_tail = std::min(log_pmf_sum(qi + 1, to, mu, b, beta, 0), 0.0);
    return log_p ? log_tail : std::exp(log_tail);
  }

  // p(0) is kept apart: it is near 1 when a heavy tail makes the upper sum long, and then
  // {1 - p(0)} - sum_{k=1}^{q} p(k) gives P(Y > q) without cancellation
  int lim = (xm >= 0) ? std::min(qi, xm) : qi;
  const double lp0 = logpmf_mubbeta(0, mu, b, beta);
  const double ls1 = (lim >= 1) ? log_pmf_sum(1, lim, mu, b, beta) : neg_inf;
  if (!std::isfinite(lp0) || std::isnan(ls1)) return std::numeric_limits<double>::quiet_NaN();
  const double log_cdf = std::min(log_sum_exp2(lp0, ls1), 0.0);
  if (lower_tail && !log_p) return std::exp(log_cdf);
  // F(q) well below 1, or a mass function that does not add up to 1
  if (log_cdf < -0.1 || xm >= 0) {
    if (lower_tail) return log_cdf;
    return log_p ? log1m_exp(log_cdf) : -std::expm1(log_cdf);
  }

  const double s0 = -std::expm1(lp0);
  double tail = std::max(0.0, s0 - std::exp(ls1));
  // Where the subtraction cancels the upper tail is summed directly; a sum of more than about 1e5
  // terms is made only for an upper tail beyond the mean
  if (tail < 0.01 * s0 && (!long_tail || (!lower_tail && beyond_mean))) {
    int to = kMaxCount;
    tail = std::exp(log_pmf_sum(qi + 1, to, mu, b, beta, 0));
  }
  if (lower_tail) return std::log1p(-tail);
  return log_p ? std::log(tail) : tail;
}

// Candidate for the quantile by one search over the mass function; see lkd_quantile_scalar
inline double lkd_quantile_search(double prob_in, double mu, double phi, double beta,
                                  bool lower_tail, bool log_p, bool truncate, int t_cap) noexcept {
  if (!valid_params(mu, phi, beta) || std::isnan(prob_in) ||
      (log_p ? prob_in > 0.0 : (prob_in < 0.0 || prob_in > 1.0))) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (is_point_mass(mu, phi)) return 0.0;
  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const int xm = xmax_support(a, b, beta);

  const bool is_trunc = truncate && (xm >= 0 || t_cap > 0);
  int t_lim = is_trunc ? ((xm >= 0) ? xm : t_cap) : kMaxCount;
  if (is_trunc && t_cap > 0 && t_cap < t_lim) t_lim = t_cap;
  const double nan_v = std::numeric_limits<double>::quiet_NaN();
  const double upper_bound = is_trunc ? (t_lim < kMaxCount ? static_cast<double>(t_lim) : nan_v) : std::numeric_limits<double>::infinity();

  if (log_p) {
    if (prob_in == -std::numeric_limits<double>::infinity()) return lower_tail ? 0.0 : upper_bound;
    if (prob_in == 0.0) return lower_tail ? upper_bound : 0.0;
  } else {
    if (prob_in == 0.0) return lower_tail ? 0.0 : upper_bound;
    if (prob_in == 1.0) return lower_tail ? upper_bound : 0.0;
  }

  const double eps_guard = 64.0 * std::numeric_limits<double>::epsilon();

  double log_Kt = 0.0;
  if (is_trunc) {
    log_Kt = log_pmf_sum(0, t_lim, mu, b, beta);
  }

  if (std::isnan(log_Kt)) return nan_v;

  // Smallest k with log F(k) >= target; -1 when the accumulated mass stalls just below the target
  // through rounding, NaN when the search leaves the int range or the work bound
  const auto search_lower = [&](double target) -> double {
    const int from = first_count(std::min(t_lim, kMaxCount), mu, b, beta, target + log_Kt);
    LogSum cdf;
    double lp_prev = -std::numeric_limits<double>::infinity();
    for (int k = from; k <= t_lim; ++k) {
      const double lp = logpmf_mubbeta(k, mu, b, beta) - log_Kt;
      if (!std::isfinite(lp)) return (k > 0) ? static_cast<double>(k - 1) : nan_v;
      cdf.add(lp);
      const double log_cdf = cdf.value();
      if (log_cdf >= target) return static_cast<double>(k);
      if (tail_negligible(k, lp, lp_prev, log_cdf, a, b, beta)) return -1.0;
      if (k == kMaxCount || k - from >= kMaxTerms) return nan_v;
      lp_prev = lp;
    }
    return static_cast<double>(t_lim);
  };

  double target_log_s;
  // A log probability near 0 is resolved only by its complement
  if (log_p && !lower_tail && prob_in > -1e-3) {
    const double x = search_lower(log1m_exp(prob_in) + std::log1p(-eps_guard));
    return (x != -1.0) ? x : nan_v;
  }
  if (lower_tail) {
    const double target_log = (log_p ? prob_in : std::log(prob_in)) + std::log1p(-eps_guard);
    // The search through F needs p(k) well above the rounding of F (about 1e-13); in a tail of n terms
    // p(k) is of the order of {1 - F(k)} / n
    const bool deep = log_p &&
      prob_in > -1e-10 * std::min(1e5, std::max(1.0, upper_sum_length(a, b, beta)));
    target_log_s = deep ? log1m_exp(prob_in) - std::log1p(-eps_guard) : log1m_exp(target_log);
    // For large mu the rounding error of F grows with |log p(k)|: above F = 1 - e^-1 the search uses
    // the upper tail, which is accurate relative to 1 - F
    if (!deep && (mu < 1000.0 || target_log_s > -1.0)) {
      const double x = search_lower(target_log);
      if (x != -1.0) return x;
    }
  } else {
    // Upper tail: want smallest x with P(X > x) <= p_s
    target_log_s = (log_p ? prob_in : std::log(prob_in)) - std::log1p(-eps_guard);
    if (target_log_s > -1.0) {
      // Moderate upper tail: target F(x) >= 1 - exp(target_log_s) safely via lower accumulation
      const double x = search_lower(std::log(std::max(0.0, -std::expm1(target_log_s))));
      if (x != -1.0) return x;
    }
  }

  // Extreme upper tail: bracket by doubling x from ceil(mu), then binary search using the tail-safe CDF
  int lo = 0;
  int hi = (mu < static_cast<double>(t_lim)) ? std::max(1, static_cast<int>(std::ceil(mu))) : t_lim;
  while (hi < t_lim) {
    const double ls = lkd_cdf_scalar(static_cast<double>(hi), mu, phi, beta, false, true, truncate, t_cap);
    if (std::isnan(ls)) return nan_v;
    if (ls <= target_log_s) break;
    lo = hi;
    hi = (hi > t_lim / 2) ? t_lim : hi * 2;
  }
  while (lo < hi) {
    const int mid = lo + (hi - lo) / 2;
    const double ls = lkd_cdf_scalar(static_cast<double>(mid), mu, phi, beta, false, true, truncate, t_cap);
    if (std::isnan(ls)) return nan_v;
    if (ls <= target_log_s) hi = mid;
    else lo = mid + 1;
  }
  return (lo < kMaxCount) ? static_cast<double>(lo) : nan_v;
}

// Last count at which the distribution function can change
inline double last_count(double mu, double phi, double beta, bool truncate, int t_cap) noexcept {
  const double w = std::sqrt((1.0 - beta) / phi);
  const int xm = xmax_support(mu * w, 1.0 - beta - w, beta);
  int last = (xm >= 0) ? std::min(xm, kMaxCount - 1) : kMaxCount - 1;
  if (truncate && t_cap > 0) last = std::min(last, t_cap);
  return static_cast<double>(last);
}

// TRUE where the search through the upper tail resolves the quantile better than F on the natural
// scale: for large mu the rounding error of F near 1 exceeds p(k). `upper` is 1 - p of the LKD.
inline bool search_is_sharper(double upper, double mu, bool lower_tail, bool log_p) noexcept {
  return lower_tail && !log_p && mu >= 1000.0 && upper < 0.01;
}

// Quantile inf{x >= 0 : F(x) >= p}, with F as computed by lkd_cdf_scalar on the same scale
inline double lkd_quantile_scalar(double prob_in, double mu, double phi, double beta,
                                  bool lower_tail, bool log_p,
                                  bool truncate = false, int t_cap = -1) noexcept {
  const double x = lkd_quantile_search(prob_in, mu, phi, beta, lower_tail, log_p, truncate, t_cap);
  if (!std::isfinite(x) || is_point_mass(mu, phi)) return x;
  return detail::refine_quantile(x, prob_in, lower_tail, log_p, last_count(mu, phi, beta, truncate, t_cap),
    search_is_sharper(1.0 - prob_in, mu, lower_tail, log_p),
    [&](double v) { return lkd_cdf_scalar(v, mu, phi, beta, lower_tail, log_p, truncate, t_cap); });
}

// Returned by the samplers when a draw exceeds the int range or the work bound (NA_INTEGER in R)
constexpr int kNoDraw = std::numeric_limits<int>::min();

// Ch. 16 Thread-safe Galton-Watson Branching RNG (covers ALL non-truncated LKD via involution!)
template <typename URNG>
inline int rlkd_branching(double mu, double phi, double beta, URNG& rng) {
  const double tb = fold_beta_nonneg(beta); // tb in [0, 1)
  const double omb = 1.0 - tb;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b_tilde = std::max(0.0, omb - w);

  // Totals are accumulated in 64 bits; every generation adds at least 1, so the loops are bounded
  std::int64_t y, total;
  if (tb == 0.0) {
    // GPD exact branching (Consul & Famoye, 2006, Sec. 16.4, p. 326)
    y = draw_poisson_rng(a, rng);
    total = y;
    while (y > 0 && b_tilde > 0.0 && total <= kMaxCount) {
      y = draw_poisson_rng(b_tilde * static_cast<double>(y), rng);
      total += y;
    }
  } else {
    // Exact NB branching via PGF (12.3)-(12.4)
    y = draw_nbinom_rng(a / tb, omb, rng);
    total = y;
    const double ratio = b_tilde / tb;
    while (y > 0 && ratio > 0.0 && total <= kMaxCount) {
      y = draw_nbinom_rng(ratio * static_cast<double>(y), omb, rng);
      total += y;
    }
  }
  return (y < 0 || total > kMaxCount) ? kNoDraw : static_cast<int>(total);
}

// TRUE when the total progeny of the branching process has the requested law: the non-truncated domain
// without a truncation point
inline bool branching_applies(double phi, double beta, bool truncate, int t_cap) noexcept {
  return phi >= phi_min_full(fold_beta_nonneg(beta)) - 1e-12 && !(truncate && t_cap > 0);
}

// Ch. 16 Thread-safe Inversion RNG (works for both non-truncated and truncated normalized LKD)
template <typename URNG>
inline int rlkd_inversion(double mu, double phi, double beta,
                          bool truncate, int t_cap, URNG& rng) {
  std::uniform_real_distribution<double> unif(0.0, 1.0);
  const double u = unif(rng);
  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const int xm = xmax_support(a, b, beta);

  const bool is_trunc = truncate && (xm >= 0 || t_cap > 0);
  int t_lim = is_trunc ? ((xm >= 0) ? xm : t_cap) : kMaxCount;
  if (is_trunc && t_cap > 0 && t_cap < t_lim) t_lim = t_cap;

  double log_Kt = 0.0;
  if (is_trunc) {
    log_Kt = log_pmf_sum(0, t_lim, mu, b, beta);
  }
  if (std::isnan(log_Kt)) return kNoDraw;

  CompensatedSum cdf;
  double lp_prev = -std::numeric_limits<double>::infinity();
  const int from = first_count(std::min(t_lim, kMaxCount), mu, b, beta);
  for (int k = from; k <= t_lim; ++k) {
    const double lp = logpmf_mubbeta(k, mu, b, beta) - log_Kt;
    if (!std::isfinite(lp)) return (k > 0) ? k - 1 : kNoDraw;
    cdf.add(std::exp(lp));
    if (u <= cdf.value() || tail_negligible(k, lp, lp_prev, 0.0, a, b, beta)) return k;
    if (k == kMaxCount || k - from >= kMaxTerms) return kNoDraw;
    lp_prev = lp;
  }
  return t_lim;
}

template <typename URNG>
inline int rlkd_auto(double mu, double phi, double beta,
                     bool truncate, int t_cap, URNG& rng) {
  if (is_point_mass(mu, phi)) return 0;
  const double tb = fold_beta_nonneg(beta);
  if (branching_applies(phi, beta, truncate, t_cap) && (mu > 25.0 || tb > 0.6)) {
    return rlkd_branching(mu, phi, tb, rng);
  }
  return rlkd_inversion(mu, phi, beta, truncate, t_cap, rng);
}

// log{pi + (1 - pi) exp(lf)}, accurate also when the value is near 0
inline double log_mix_zero(double pi, double lf) noexcept {
  if (pi == 0.0) return lf;
  if (pi == 1.0) return 0.0;
  const double v = log_sum_exp2(std::log(pi), std::log1p(-pi) + lf);
  return (v > -0.5) ? std::log1p((1.0 - pi) * std::expm1(lf)) : v;
}

// ZILKD scalar helpers
inline double zilkd_logpmf_scalar(int y, double mu, double phi, double beta, double pi,
                                  bool truncate = false, int t_cap = -1) noexcept {
  if (!(pi >= 0.0 && pi <= 1.0) || !valid_params(mu, phi, beta)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (y < 0) return -std::numeric_limits<double>::infinity();
  if (is_point_mass(mu, phi)) return (y == 0) ? 0.0 : -std::numeric_limits<double>::infinity();
  double lp_base = truncate ? eval_trunc_orth(y, mu, phi, beta, 0, t_cap).ll_trunc
                            : logpmf_orth(y, mu, phi, beta);
  if (y == 0) {
    if (pi == 0.0) return lp_base;
    if (pi == 1.0) return 0.0;
    return log_mix_zero(pi, lp_base);
  } else {
    if (pi == 1.0) return -std::numeric_limits<double>::infinity();
    return std::log1p(-pi) + lp_base;
  }
}

inline double zilkd_cdf_scalar(double q_real, double mu, double phi, double beta, double pi,
                               bool lower_tail, bool log_p,
                               bool truncate = false, int t_cap = -1) noexcept {
  if (!(pi >= 0.0 && pi <= 1.0) || !valid_params(mu, phi, beta) || std::isnan(q_real)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (q_real < 0.0) {
    if (lower_tail) return log_p ? -std::numeric_limits<double>::infinity() : 0.0;
    return log_p ? 0.0 : 1.0;
  }
  if (lower_tail && !log_p) {
    return std::min(1.0, pi + (1.0 - pi) * lkd_cdf_scalar(q_real, mu, phi, beta, true, false, truncate, t_cap));
  }
  if (lower_tail) {
    const double lf = lkd_cdf_scalar(q_real, mu, phi, beta, true, true, truncate, t_cap);
    return std::min(log_mix_zero(pi, lf), 0.0);
  } else {
    if (pi == 1.0) return log_p ? -std::numeric_limits<double>::infinity() : 0.0;
    const double ls = lkd_cdf_scalar(q_real, mu, phi, beta, false, true, truncate, t_cap);
    double log_val = std::log1p(-pi) + ls;
    if (log_val > 0.0) log_val = 0.0;
    return log_p ? log_val : std::exp(log_val);
  }
}

// Candidate for the quantile through the probability rescaled to the LKD component, 0 < pi < 1
inline double zilkd_quantile_search(double prob_in, double mu, double phi, double beta, double pi,
                                    bool lower_tail, bool log_p, bool truncate, int t_cap) noexcept {
  // A log probability near 0 is resolved only by its complement
  const bool deep = log_p && prob_in > (lower_tail ? -1e-8 : -1e-3) && prob_in < 0.0;
  if (lower_tail != deep) {
    const double p_lin = !log_p ? prob_in : (lower_tail ? std::exp(prob_in) : -std::expm1(prob_in));
    if (p_lin <= pi) return 0.0;
    const double p_adj = (p_lin - pi) / (1.0 - pi);
    // p_adj can round to 1 for p < 1, and then only the complement locates the quantile
    if (p_adj < 1.0 || detail::is_end_prob(prob_in, log_p)) {
      return lkd_quantile_search(std::min(1.0, p_adj), mu, phi, beta, true, false, truncate, t_cap);
    }
  }
  const double log_s = lower_tail ? (log_p ? log1m_exp(prob_in) : std::log1p(-prob_in))
                                  : (log_p ? prob_in : std::log(prob_in));
  const double log_adj = log_s - std::log1p(-pi);
  if (log_adj >= 0.0) return 0.0;
  return lkd_quantile_search(log_adj, mu, phi, beta, false, true, truncate, t_cap);
}

// Quantile inf{x >= 0 : F(x) >= p}, with F as computed by zilkd_cdf_scalar on the same scale
inline double zilkd_quantile_scalar(double prob_in, double mu, double phi, double beta, double pi,
                                    bool lower_tail, bool log_p,
                                    bool truncate = false, int t_cap = -1) noexcept {
  if (!(pi >= 0.0 && pi <= 1.0) || !valid_params(mu, phi, beta) || std::isnan(prob_in) ||
      (log_p ? prob_in > 0.0 : (prob_in < 0.0 || prob_in > 1.0))) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (pi == 1.0 || is_point_mass(mu, phi)) return 0.0;
  if (pi == 0.0) return lkd_quantile_scalar(prob_in, mu, phi, beta, lower_tail, log_p, truncate, t_cap);
  const double x = zilkd_quantile_search(prob_in, mu, phi, beta, pi, lower_tail, log_p, truncate, t_cap);
  return detail::refine_quantile(x, prob_in, lower_tail, log_p, last_count(mu, phi, beta, truncate, t_cap),
    search_is_sharper((1.0 - prob_in) / (1.0 - pi), mu, lower_tail, log_p),
    [&](double v) { return zilkd_cdf_scalar(v, mu, phi, beta, pi, lower_tail, log_p, truncate, t_cap); });
}

} // namespace lkd
} // namespace lagrangedist

#endif // LAGRANGEDIST_LKD_HPP
