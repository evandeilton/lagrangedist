#ifndef LAGRANGEDIST_LKD_HPP
#define LAGRANGEDIST_LKD_HPP

#include <cmath>
#include <limits>
#include <vector>
#include <random>
#include <algorithm>
#include <RcppArmadillo.h>
#include "math_utils.hpp"

namespace lagrangedist {
namespace lkd {

using detail::LinearProdEval;
using detail::eval_linear_prod;
using detail::log_sum_exp2;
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

// Maximal finite valid support x_max when d(b, beta) = -(b + min(beta, 0)) > 0; returns -1 if non-truncated
inline int xmax_support(double a, double b, double beta) noexcept {
  const double d = -(b + std::min(beta, 0.0));
  if (d <= 0.0) return -1;
  const double ratio = (a + std::abs(beta)) / d;
  if (!std::isfinite(ratio) || ratio <= 1.0) return 1;
  // Exact ceiling - 1 (smallest integer strictly below ratio), guarding integer exactness
  const double c = std::ceil(ratio - 1e-12);
  int xm = static_cast<int>(c) - 1;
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
  if (y >= 1) lp += std::log(a);
  if (y >= 2) {
    LinearProdEval ev = eval_linear_prod(a + b * dy, beta, y, 0);
    if (!ev.valid) return -std::numeric_limits<double>::infinity();
    lp += ev.s0;
  }
  return lp;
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
  if (y >= 1) ll += std::log(a);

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

  // Evaluate all x = 0..t_used in log-space for exact K_t, mu_t, var_t, E[g], E[H], Cov(g)
  std::vector<ObsDerivs> all_d(static_cast<size_t>(t_used + 1));
  double log_Kt = -std::numeric_limits<double>::infinity();
  for (int x = 0; x <= t_used; ++x) {
    all_d[x] = derivs_orth(x, mu, phi, beta, order);
    if (!all_d[x].valid) {
      if (x == 0) return out;
      t_used = x - 1;
      break;
    }
    log_Kt = log_sum_exp2(log_Kt, all_d[x].ll);
  }
  if (y > t_used || !std::isfinite(log_Kt)) return out;

  double mu_t = 0.0, ex2 = 0.0;
  double eg[3] = {0.0, 0.0, 0.0};
  double eH[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; // (mumu, muphi, mubeta, phiphi, phibeta, betabeta)
  double egg[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

  for (int x = 0; x <= t_used; ++x) {
    const double px = std::exp(all_d[x].ll - log_Kt);
    const double dx = static_cast<double>(x);
    mu_t += px * dx;
    ex2 += px * dx * dx;
    if (order >= 1) {
      const double g0 = all_d[x].g_mu;
      const double g1 = all_d[x].g_phi;
      const double g2 = all_d[x].g_beta;
      eg[0] += px * g0;
      eg[1] += px * g1;
      eg[2] += px * g2;
      if (order >= 2) {
        eH[0] += px * all_d[x].h_mumu;
        eH[1] += px * all_d[x].h_muphi;
        eH[2] += px * all_d[x].h_mubeta;
        eH[3] += px * all_d[x].h_phiphi;
        eH[4] += px * all_d[x].h_phibeta;
        eH[5] += px * all_d[x].h_betabeta;

        egg[0] += px * g0 * g0;
        egg[1] += px * g0 * g1;
        egg[2] += px * g0 * g2;
        egg[3] += px * g1 * g1;
        egg[4] += px * g1 * g2;
        egg[5] += px * g2 * g2;
      }
    }
  }

  out.valid = true;
  out.t_used = t_used;
  out.log_Kt = log_Kt;
  out.mu_t = mu_t;
  out.var_t = std::max(0.0, ex2 - mu_t * mu_t);
  out.ll_trunc = all_d[y].ll - log_Kt;

  if (order >= 1) {
    out.g_mu = all_d[y].g_mu - eg[0];
    out.g_phi = all_d[y].g_phi - eg[1];
    out.g_beta = all_d[y].g_beta - eg[2];
    if (order >= 2) {
      // Theorem 4(c): H_trunc = H_y - E_trunc[H_X] - Cov_trunc(g_X)
      out.h_mumu     = all_d[y].h_mumu     - eH[0] - (egg[0] - eg[0] * eg[0]);
      out.h_muphi    = all_d[y].h_muphi    - eH[1] - (egg[1] - eg[0] * eg[1]);
      out.h_mubeta   = all_d[y].h_mubeta   - eH[2] - (egg[2] - eg[0] * eg[2]);
      out.h_phiphi   = all_d[y].h_phiphi   - eH[3] - (egg[3] - eg[1] * eg[1]);
      out.h_phibeta  = all_d[y].h_phibeta  - eH[4] - (egg[4] - eg[1] * eg[2]);
      out.h_betabeta = all_d[y].h_betabeta - eH[5] - (egg[5] - eg[2] * eg[2]);
    }
  }
  return out;
}

// Tail-safe CDF for LKD (both non-truncated and truncated)
inline double lkd_cdf_scalar(double q_real, double mu, double phi, double beta,
                             bool lower_tail, bool log_p,
                             bool truncate = false, int t_cap = -1,
                             int max_iter = 200000) noexcept {
  if (mu <= 0.0 || phi <= 0.0 || beta >= 1.0 || std::isnan(q_real)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (q_real < 0.0) {
    if (lower_tail) return log_p ? -std::numeric_limits<double>::infinity() : 0.0;
    return log_p ? 0.0 : 1.0;
  }
  if (!std::isfinite(q_real)) {
    if (lower_tail) return log_p ? 0.0 : 1.0;
    return log_p ? -std::numeric_limits<double>::infinity() : 0.0;
  }

  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const int xm = xmax_support(a, b, beta);
  const int qi = static_cast<int>(std::floor(q_real));

  // Truncated finite-support case
  if (truncate && (xm >= 0 || t_cap > 0)) {
    int t_lim = (xm >= 0) ? xm : t_cap;
    if (t_cap > 0 && t_cap < t_lim) t_lim = t_cap;
    if (qi >= t_lim) {
      if (lower_tail) return log_p ? 0.0 : 1.0;
      return log_p ? -std::numeric_limits<double>::infinity() : 0.0;
    }
    double log_Kt = -std::numeric_limits<double>::infinity();
    double log_num = -std::numeric_limits<double>::infinity();
    for (int k = 0; k <= t_lim; ++k) {
      const double lp = logpmf_mubbeta(k, mu, b, beta);
      if (!std::isfinite(lp)) break;
      log_Kt = log_sum_exp2(log_Kt, lp);
      if (lower_tail && k <= qi) log_num = log_sum_exp2(log_num, lp);
      if (!lower_tail && k > qi) log_num = log_sum_exp2(log_num, lp);
    }
    double log_val = std::min(0.0, log_num - log_Kt);
    return log_p ? log_val : std::exp(log_val);
  }

  // Non-truncated case: direct upper-tail log-sum-exp when !lower_tail and q > mu
  if (!lower_tail && static_cast<double>(qi) >= mu) {
    double log_tail = -std::numeric_limits<double>::infinity();
    int lim = (xm >= 0) ? xm : max_iter;
    for (int k = qi + 1; k <= lim; ++k) {
      const double lp = logpmf_mubbeta(k, mu, b, beta);
      if (!std::isfinite(lp)) break;
      log_tail = log_sum_exp2(log_tail, lp);
      if (k > qi + 5 && (lp - log_tail) < -37.0) break; // < 1e-16 relative contribution
    }
    if (log_tail > 0.0) log_tail = 0.0;
    return log_p ? log_tail : std::exp(log_tail);
  }

  // Lower-tail log-sum-exp
  double log_cdf = -std::numeric_limits<double>::infinity();
  int lim = (xm >= 0) ? std::min(qi, xm) : qi;
  for (int k = 0; k <= lim; ++k) {
    const double lp = logpmf_mubbeta(k, mu, b, beta);
    if (!std::isfinite(lp)) break;
    log_cdf = log_sum_exp2(log_cdf, lp);
  }
  if (log_cdf > 0.0) log_cdf = 0.0;
  if (lower_tail) {
    return log_p ? log_cdf : std::exp(log_cdf);
  } else {
    // Here q < mu so F(q) is away from 1; safe complement in log space via log1p(-exp(log_cdf))
    double val = std::max(0.0, -std::expm1(log_cdf));
    return log_p ? std::log(val) : val;
  }
}

// Tail-safe exact discrete quantile inf{x >= 0 : F(x) >= p} with IEEE 754 guard
inline double lkd_quantile_scalar(double prob_in, double mu, double phi, double beta,
                                  bool lower_tail, bool log_p,
                                  bool truncate = false, int t_cap = -1,
                                  int max_x = 200000) noexcept {
  if (mu <= 0.0 || phi <= 0.0 || beta >= 1.0 || std::isnan(prob_in)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const int xm = xmax_support(a, b, beta);

  const bool is_trunc = truncate && (xm >= 0 || t_cap > 0);
  int t_lim = is_trunc ? ((xm >= 0) ? xm : t_cap) : max_x;
  if (is_trunc && t_cap > 0 && t_cap < t_lim) t_lim = t_cap;
  const double upper_bound = is_trunc ? static_cast<double>(t_lim) : std::numeric_limits<double>::infinity();

  if (log_p) {
    if (prob_in > 0.0) return std::numeric_limits<double>::quiet_NaN();
    if (prob_in == -std::numeric_limits<double>::infinity()) return lower_tail ? 0.0 : upper_bound;
    if (prob_in == 0.0) return lower_tail ? upper_bound : 0.0;
  } else {
    if (prob_in < 0.0 || prob_in > 1.0) return std::numeric_limits<double>::quiet_NaN();
    if (prob_in == 0.0) return lower_tail ? 0.0 : upper_bound;
    if (prob_in == 1.0) return lower_tail ? upper_bound : 0.0;
  }

  const double eps_guard = 64.0 * std::numeric_limits<double>::epsilon();

  double log_Kt = 0.0;
  if (is_trunc) {
    log_Kt = -std::numeric_limits<double>::infinity();
    for (int k = 0; k <= t_lim; ++k) {
      const double lp = logpmf_mubbeta(k, mu, b, beta);
      if (!std::isfinite(lp)) { t_lim = k - 1; break; }
      log_Kt = log_sum_exp2(log_Kt, lp);
    }
  }

  // Convert target into lower-tail log probability when safe, or upper-tail survival search
  if (lower_tail) {
    const double target_log = (log_p ? prob_in : std::log(prob_in)) + std::log1p(-eps_guard);
    double log_cdf = -std::numeric_limits<double>::infinity();
    for (int k = 0; k <= t_lim; ++k) {
      const double lp = logpmf_mubbeta(k, mu, b, beta) - log_Kt;
      if (!std::isfinite(lp)) return static_cast<double>(std::max(0, k - 1));
      log_cdf = log_sum_exp2(log_cdf, lp);
      if (log_cdf >= target_log) return static_cast<double>(k);
    }
    return static_cast<double>(t_lim);
  } else {
    // Upper tail: want smallest x with P(X > x) <= p_s
    const double target_log_s = (log_p ? prob_in : std::log(prob_in)) - std::log1p(-eps_guard);
    if (target_log_s > -1.0) {
      // Moderate upper tail: target F(x) >= 1 - exp(target_log_s) safely via lower accumulation
      const double target_cdf = -std::expm1(target_log_s);
      const double target_log_f = std::log(std::max(0.0, target_cdf));
      double log_cdf = -std::numeric_limits<double>::infinity();
      for (int k = 0; k <= t_lim; ++k) {
        const double lp = logpmf_mubbeta(k, mu, b, beta) - log_Kt;
        if (!std::isfinite(lp)) return static_cast<double>(std::max(0, k - 1));
        log_cdf = log_sum_exp2(log_cdf, lp);
        if (log_cdf >= target_log_f) return static_cast<double>(k);
      }
      return static_cast<double>(t_lim);
    } else {
      // Extreme upper tail (p_s < e^-1): bracket by doubling x from ceil(mu), then binary search using tail-safe CDF!
      int lo = 0;
      int hi = std::max(1, static_cast<int>(std::ceil(mu)));
      while (hi < t_lim) {
        const double ls = lkd_cdf_scalar(static_cast<double>(hi), mu, phi, beta, false, true, truncate, t_cap);
        if (ls <= target_log_s) break;
        lo = hi;
        hi = std::min(t_lim, hi * 2);
      }
      while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        const double ls = lkd_cdf_scalar(static_cast<double>(mid), mu, phi, beta, false, true, truncate, t_cap);
        if (ls <= target_log_s) hi = mid;
        else lo = mid + 1;
      }
      return static_cast<double>(lo);
    }
  }
}

// Ch. 16 Thread-safe Galton-Watson Branching RNG (covers ALL non-truncated LKD via involution!)
template <typename URNG>
inline int rlkd_branching(double mu, double phi, double beta, URNG& rng) {
  const double tb = fold_beta_nonneg(beta); // tb in [0, 1)
  const double omb = 1.0 - tb;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b_tilde = std::max(0.0, omb - w);

  if (tb == 0.0) {
    // GPD exact branching (Consul & Famoye, 2006, Sec. 16.4, p. 326)
    std::poisson_distribution<int> p0(a);
    int y = p0(rng);
    int total = y;
    while (y > 0 && b_tilde > 0.0) {
      std::poisson_distribution<int> pz(b_tilde * static_cast<double>(y));
      y = pz(rng);
      total += y;
    }
    return total;
  } else {
    // Exact NB branching via PGF (12.3)-(12.4)
    int y = draw_nbinom_rng(a / tb, omb, rng);
    int total = y;
    const double ratio = b_tilde / tb;
    while (y > 0 && ratio > 0.0) {
      y = draw_nbinom_rng(ratio * static_cast<double>(y), omb, rng);
      total += y;
    }
    return total;
  }
}

// Ch. 16 Thread-safe Inversion RNG (works for both non-truncated and truncated normalized LKD)
template <typename URNG>
inline int rlkd_inversion(double mu, double phi, double beta,
                          bool truncate, int t_cap, URNG& rng,
                          int max_x = 200000) {
  std::uniform_real_distribution<double> unif(0.0, 1.0);
  const double u = unif(rng);
  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const int xm = xmax_support(a, b, beta);

  const bool is_trunc = truncate && (xm >= 0 || t_cap > 0);
  int t_lim = is_trunc ? ((xm >= 0) ? xm : t_cap) : max_x;
  if (is_trunc && t_cap > 0 && t_cap < t_lim) t_lim = t_cap;

  double log_Kt = 0.0;
  if (is_trunc) {
    log_Kt = -std::numeric_limits<double>::infinity();
    for (int k = 0; k <= t_lim; ++k) {
      const double lp = logpmf_mubbeta(k, mu, b, beta);
      if (!std::isfinite(lp)) { t_lim = k - 1; break; }
      log_Kt = log_sum_exp2(log_Kt, lp);
    }
  }

  double cdf = 0.0;
  for (int k = 0; k <= t_lim; ++k) {
    const double lp = logpmf_mubbeta(k, mu, b, beta) - log_Kt;
    if (!std::isfinite(lp)) return std::max(0, k - 1);
    cdf += std::exp(lp);
    if (u <= cdf) return k;
  }
  return t_lim;
}

template <typename URNG>
inline int rlkd_auto(double mu, double phi, double beta,
                     bool truncate, int t_cap, URNG& rng) {
  const double tb = fold_beta_nonneg(beta);
  const bool non_trunc_ok = (phi >= phi_min_full(tb) - 1e-12) && !(truncate && t_cap > 0);
  if (non_trunc_ok && (mu > 25.0 || tb > 0.6)) {
    return rlkd_branching(mu, phi, tb, rng);
  }
  return rlkd_inversion(mu, phi, beta, truncate, t_cap, rng);
}

// ZILKD scalar helpers
inline double zilkd_logpmf_scalar(int y, double mu, double phi, double beta, double pi,
                                  bool truncate = false, int t_cap = -1) noexcept {
  if (pi < 0.0 || pi > 1.0 || mu <= 0.0 || phi <= 0.0 || beta >= 1.0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (y < 0) return -std::numeric_limits<double>::infinity();
  double lp_base = truncate ? eval_trunc_orth(y, mu, phi, beta, 0, t_cap).ll_trunc
                            : logpmf_orth(y, mu, phi, beta);
  if (y == 0) {
    if (pi == 0.0) return lp_base;
    if (pi == 1.0) return 0.0;
    return log_sum_exp2(std::log(pi), std::log1p(-pi) + lp_base);
  } else {
    if (pi == 1.0) return -std::numeric_limits<double>::infinity();
    return std::log1p(-pi) + lp_base;
  }
}

inline double zilkd_cdf_scalar(double q_real, double mu, double phi, double beta, double pi,
                               bool lower_tail, bool log_p,
                               bool truncate = false, int t_cap = -1) noexcept {
  if (pi < 0.0 || pi > 1.0 || mu <= 0.0 || phi <= 0.0 || beta >= 1.0 || std::isnan(q_real)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (q_real < 0.0) {
    if (lower_tail) return log_p ? -std::numeric_limits<double>::infinity() : 0.0;
    return log_p ? 0.0 : 1.0;
  }
  if (lower_tail) {
    const double lf = lkd_cdf_scalar(q_real, mu, phi, beta, true, true, truncate, t_cap);
    double log_val = (pi == 0.0) ? lf : (pi == 1.0 ? 0.0 : log_sum_exp2(std::log(pi), std::log1p(-pi) + lf));
    if (log_val > 0.0) log_val = 0.0;
    return log_p ? log_val : std::exp(log_val);
  } else {
    if (pi == 1.0) return log_p ? -std::numeric_limits<double>::infinity() : 0.0;
    const double ls = lkd_cdf_scalar(q_real, mu, phi, beta, false, true, truncate, t_cap);
    double log_val = std::log1p(-pi) + ls;
    if (log_val > 0.0) log_val = 0.0;
    return log_p ? log_val : std::exp(log_val);
  }
}

inline double zilkd_quantile_scalar(double prob_in, double mu, double phi, double beta, double pi,
                                    bool lower_tail, bool log_p,
                                    bool truncate = false, int t_cap = -1) noexcept {
  if (pi < 0.0 || pi > 1.0 || mu <= 0.0 || phi <= 0.0 || beta >= 1.0 || std::isnan(prob_in)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double p_lin = log_p ? std::exp(prob_in) : prob_in;
  if (p_lin < 0.0 || p_lin > 1.0) return std::numeric_limits<double>::quiet_NaN();
  if (pi == 1.0) return 0.0;

  if (lower_tail) {
    if (p_lin <= pi) return 0.0;
    const double p_adj = (p_lin - pi) / (1.0 - pi);
    return lkd_quantile_scalar(p_adj, mu, phi, beta, true, false, truncate, t_cap);
  } else {
    const double log_s = log_p ? prob_in : std::log(prob_in);
    const double log_adj = log_s - std::log1p(-pi);
    if (log_adj >= 0.0) return 0.0;
    return lkd_quantile_scalar(log_adj, mu, phi, beta, false, true, truncate, t_cap);
  }
}

} // namespace lkd
} // namespace lagrangedist

#endif // LAGRANGEDIST_LKD_HPP
