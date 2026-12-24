#ifndef LAGRANGEDIST_LKD_HPP
#define LAGRANGEDIST_LKD_HPP

#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <algorithm>
#include <RcppArmadillo.h>
#include "math_utils.hpp"
#include "lkd_kernel.hpp"

namespace lagrangedist {
namespace lkd {

using detail::LinearProdEval;
using detail::eval_linear_prod;
using detail::log_sum_exp2;
using detail::log1m_exp;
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

// Log-scale margin of a negligible remainder: e^-39 = 1.2e-17 is below eps / 2, so adding the
// remainder would not change a double-precision sum
constexpr double kLogNegl = 39.0;

// Work bound on one sum of score terms (tens of seconds), which can be interrupted
constexpr int kMaxTerms = 200000000;

// Range-checked conversion of a non-negative double to int; kMaxCount means "kMaxCount or more"
inline int to_count(double v) noexcept {
  return (v < static_cast<double>(kMaxCount)) ? static_cast<int>(v) : kMaxCount;
}

// Support end x_max from (a, b, beta) when d = -(b + min(beta, 0)) > 0; returns -1 if non-truncated. The
// rounding of b and the ceiling leave the last point undecided when (a + |beta|)/d is within rounding of
// an integer: use xmax_support_orth, which decides from (mu, phi, beta) exactly.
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

// TRUE when phi < phi_min(beta), decided by the exact sign of phi (1 - beta) - 1 for beta >= 0 and of
// phi - (1 - beta) for beta < 0
inline bool is_truncated_orth(double phi, double beta) noexcept { return Kernel(1.0, phi, beta).b < 0.0; }

// Last count with positive probability, by the exact sign of the smallest factor; -1 for
// phi >= phi_min(beta), and kMaxCount when it exceeds the int range
inline int xmax_support_orth(double mu, double phi, double beta) noexcept {
  const double xm = Kernel(mu, phi, beta).support_end();
  return (xm == kInf) ? -1 : to_count(xm);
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

inline bool logpmf_args_valid(double mu, double phi, double beta) noexcept {
  return mu > 0.0 && phi > 0.0 && beta < 1.0 && std::isfinite(mu) && std::isfinite(phi) && std::isfinite(beta);
}

// Scalar log-PMF of the product formula in orthogonal (mu, phi, beta); see Kernel::logpmf
inline double logpmf_orth(int y, double mu, double phi, double beta) noexcept {
  if (!logpmf_args_valid(mu, phi, beta)) return std::numeric_limits<double>::quiet_NaN();
  if (y < 0) return -std::numeric_limits<double>::infinity();
  return Kernel(mu, phi, beta, static_cast<double>(y)).logpmf(static_cast<double>(y));
}

// Scalar log-PMF in (mu, b, beta), phi = (1 - beta) / (1 - b - beta)^2
inline double logpmf_mubbeta(int y, double mu, double b, double beta) noexcept {
  const double w = (1.0 - beta) - b;
  if (!(w > 0.0)) return std::numeric_limits<double>::quiet_NaN();
  return logpmf_orth(y, mu, (1.0 - beta) / (w * w), beta);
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

// Observation-level log-PMF + exact 1st & 2nd derivatives in orthogonal (mu, phi, beta) (Theorem 6), with
// the kernel of these parameters
inline ObsDerivs derivs_orth(int y, const Kernel& kernel, int order) noexcept {
  const double mu = kernel.mu, phi = kernel.phi, beta = kernel.bi;
  ObsDerivs out{};
  out.valid = false;
  out.ll = -std::numeric_limits<double>::infinity();

  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const double dy = static_cast<double>(y);
  const double A = a + b * dy;
  const double psib = psi(beta);
  const double ind1 = (y >= 1) ? 1.0 : 0.0;

  out.ll = kernel.logpmf(dy);
  if (out.ll == -std::numeric_limits<double>::infinity() && y >= 2) return out;
  if (order <= 0) {
    out.valid = true;
    return out;
  }

  LinearProdEval ev{true, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (y >= 2) {
    ev = eval_linear_prod(A, beta, y, order);
    if (!ev.valid) return out;
  }
  out.valid = true;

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

inline ObsDerivs derivs_orth(int y, double mu, double phi, double beta, int order) noexcept {
  if (y < 0 || mu <= 0.0 || phi <= 0.0 || beta >= 1.0) {
    ObsDerivs out{};
    out.valid = false;
    out.ll = -std::numeric_limits<double>::infinity();
    return out;
  }
  return derivs_orth(y, Kernel(mu, phi, beta, static_cast<double>(y)), order);
}

// Truncated and normalized LKD. The log-probability, normalizer, mean and variance come from Law; the
// score and Hessian subtract the moments of the score over the support:
// score = U(y) - E[U], Hessian = H(y) - E[H] - Cov(U). t_used is -1 without truncation and kMaxCount
// when the support ends beyond the int range.
inline TruncEval eval_trunc_orth(int y, double mu, double phi, double beta,
                                 int order, int t_cap = -1) noexcept {
  TruncEval out{};
  out.valid = false;
  out.ll_trunc = -std::numeric_limits<double>::infinity();

  if (y < 0 || !logpmf_args_valid(mu, phi, beta)) return out;
  // The pass over the support also gives the normalizer and the moments. Without derivatives a long
  // support is summed in blocks instead.
  Law law(mu, phi, beta, true, t_cap, false);
  const bool blocks = order <= 0 && law.xm < kInf && law.xm >= 4096.0;
  if (blocks) law = Law(mu, phi, beta, true, t_cap);
  // The pass ends without a value if the counts above kMaxCount are not negligible
  if (!blocks && law.xm > kMaxCount && law.xm < kInf) {
    const Law full(mu, phi, beta, true, t_cap);
    if (!(full.log_upper(kMaxCount) <= -kLogNegl)) law.log_z = std::numeric_limits<double>::quiet_NaN();
  }
  if (std::isnan(law.log_z)) {
    out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
    return out;
  }
  const double dy = static_cast<double>(y);
  if (dy > law.xm) return out;

  const ObsDerivs d_y = (order >= 1) ? derivs_orth(y, law.k, order) : ObsDerivs{};
  if (order >= 1 && !d_y.valid) return out;
  const double ll_y = (order >= 1) ? d_y.ll : law.k.logpmf(dy);
  out.t_used = (law.xm < kInf) ? to_count(law.xm) : -1;
  if (blocks || law.xm == kInf) {
    out.valid = true;
    out.log_Kt = law.log_z;
    law.moments(out.mu_t, out.var_t);
    out.ll_trunc = law.normalized(dy, ll_y);
    out.g_mu = d_y.g_mu; out.g_phi = d_y.g_phi; out.g_beta = d_y.g_beta;
    out.h_mumu = d_y.h_mumu; out.h_muphi = d_y.h_muphi; out.h_mubeta = d_y.h_mubeta;
    out.h_phiphi = d_y.h_phiphi; out.h_phibeta = d_y.h_phibeta; out.h_betabeta = d_y.h_betabeta;
    return out;
  }

  // One pass over the support in O(1) memory: with q = p(x) / sum_{k<=x} p(k), means follow
  // E += q * (v - E) and covariances C = (1 - q) * (C + q * dv_i * dv_j), free of cancellation. The sum
  // is exp(lp_max) (1 + rest), so that the log-probability of the largest term is -log(1 + rest).
  const double w = std::sqrt((1.0 - beta) / phi), a = mu * w, b = 1.0 - beta - w;
  double lp_max = -std::numeric_limits<double>::infinity(), rest = 0.0;
  int x_max = -1;
  double eg[3] = {0.0, 0.0, 0.0};
  double eH[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; // (mumu, muphi, mubeta, phiphi, phibeta, betabeta)
  double cg[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double ll_prev = lp_max, mean = 0.0, var = 0.0;

  const int x0 = first_count(out.t_used, mu, b, beta);
  for (int x = x0; x <= out.t_used; ++x) {
    const ObsDerivs d = derivs_orth(x, law.k, order);
    if (!d.valid) {
      if (x == x0) return out;
      break;
    }
    double q; // relative to the largest term, then to the sum
    if (d.ll > lp_max) {
      rest = (x_max < 0) ? 0.0 : (1.0 + rest) * std::exp(lp_max - d.ll);
      lp_max = d.ll;
      x_max = x;
      q = 1.0;
    } else {
      q = std::exp(d.ll - lp_max);
      rest += q;
    }
    q /= 1.0 + rest;
    const double dx = static_cast<double>(x) - mean;
    mean += q * dx;
    var = (1.0 - q) * (var + q * dx * dx);
    if (order <= 0) {
      if (tail_negligible(x, d.ll, ll_prev, lp_max, a, b, beta)) break;
      ll_prev = d.ll;
      continue;
    }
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
    if (tail_negligible(x, d.ll, ll_prev, lp_max, a, b, beta)) break;
    // A score term needs up to x - 1 factors
    const unsigned work = 1u + detail::linear_prod_steps(a + b * x, beta, x);
    if (x == kMaxCount || x - x0 >= kMaxTerms || detail::interrupted(work)) {
      out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
      return out;
    }
    ll_prev = d.ll;
  }

  law.log_z = lp_max + std::log1p(rest);
  if (rest < 1.0) {
    law.top = static_cast<double>(x_max);
    law.lp_top = -std::log1p(rest);
  }
  out.valid = true;
  out.log_Kt = law.log_z;
  out.mu_t = mean;
  out.var_t = var;
  out.ll_trunc = law.normalized(dy, ll_y);
  out.g_mu = d_y.g_mu - eg[0];
  out.g_phi = d_y.g_phi - eg[1];
  out.g_beta = d_y.g_beta - eg[2];
  if (order >= 2) {
    out.h_mumu     = d_y.h_mumu     - eH[0] - cg[0];
    out.h_muphi    = d_y.h_muphi    - eH[1] - cg[1];
    out.h_mubeta   = d_y.h_mubeta   - eH[2] - cg[2];
    out.h_phiphi   = d_y.h_phiphi   - eH[3] - cg[3];
    out.h_phibeta  = d_y.h_phibeta  - eH[4] - cg[4];
    out.h_betabeta = d_y.h_betabeta - eH[5] - cg[5];
  }
  return out;
}

// Law of one parameter set, kept while the parameters repeat: the normalizer is then computed once.
// The comparison is exact, because the probabilities can change by orders of magnitude within
// rounding of a support change.
class LawCache {
public:
  LawCache(bool truncate, int t_cap) noexcept : truncate_(truncate), t_cap_(t_cap) {}
  const Law& get(double mu, double phi, double beta) {
    if (mu == mu_ && phi == phi_ && beta == beta_) {
      if (!remembered_) law_.remember();
      remembered_ = true;
    } else {
      law_ = Law(mu, phi, beta, truncate_, t_cap_);
      mu_ = mu; phi_ = phi; beta_ = beta;
      remembered_ = false;
    }
    return law_;
  }
  // log P(y) without the law when it needs no normalizer
  double logpmf(double y, double mu, double phi, double beta) {
    if (truncate_) return get(mu, phi, beta).logpmf(y);
    return Kernel(mu, phi, beta, y).logpmf(y);
  }
private:
  bool truncate_, remembered_ = false;
  int t_cap_;
  double mu_ = kNaN, phi_ = kNaN, beta_ = kNaN;
  Law law_;
};

// P(Y <= q) or P(Y > q) for real q
inline double law_cdf(const Law& law, double q_real, bool lower_tail, bool log_p) noexcept {
  if (q_real < 0.0 || q_real == kInf) {
    const bool one = (q_real < 0.0) != lower_tail;
    return log_p ? (one ? 0.0 : -kInf) : (one ? 1.0 : 0.0);
  }
  return law.cdf(detail::floor_quantile(q_real), lower_tail, log_p);
}

inline double lkd_cdf_scalar(double q_real, double mu, double phi, double beta,
                             bool lower_tail, bool log_p,
                             bool truncate = false, int t_cap = -1) noexcept {
  if (!valid_params(mu, phi, beta) || std::isnan(q_real)) return kNaN;
  return law_cdf(Law(mu, phi, beta, truncate, t_cap), q_real, lower_tail, log_p);
}

inline bool valid_prob(double p, bool log_p) noexcept {
  return log_p ? p <= 0.0 : (p >= 0.0 && p <= 1.0);
}

// Quantile at an end of the support for a probability of exactly 0 or 1
inline double end_quantile(const Law& law, double p, bool lower_tail, bool log_p, bool truncate) noexcept {
  const bool zero = log_p ? p == -kInf : p == 0.0;
  if (law.k.degenerate || zero == lower_tail) return 0.0;
  return truncate ? law.end_up() : kInf;
}

// Quantile of a distribution function cdf(v) = P(Y <= v) or P(Y > v) built on the law, for 0 < P < 1.
// `ls` is the logarithm of the probability of the law itself, and `ls_lower` its tail; they only guide
// the start. For phi and phi mu up to 1e12 the relative change of either tail between counts is far
// above rounding, the computed cdf is monotone, and the answer does not depend on the start. Beyond,
// the search starts at the mean for every p.
template <typename Cdf>
inline double law_quantile(const Law& law, double p, bool lower_tail, bool log_p,
                           double ls, bool ls_lower, const Cdf& cdf) {
  const double mu = law.k.mu, phi = law.k.phi, sd = std::sqrt(phi) * std::sqrt(mu); // the product can overflow
  double start = std::min(std::floor(mu), law.xm), step = std::ceil(sd) + 1.0;
  if (law.proper && phi <= 1e12 && phi * mu <= 1e12 && ls < 0.0) {
    // Cornish-Fisher start from the first three moments, then corrections on the normal scale
    const double zp = detail::normal_quantile_start(ls, ls_lower);
    const double skew = (3.0 * std::sqrt(phi) - std::sqrt(4.0 + law.k.be * law.k.be / law.k.om)) / std::sqrt(mu);
    double x = mu + sd * (zp + skew * (zp * zp - 1.0) / 6.0);
    for (int i = 0; i < 3; ++i) {
      const double v = std::min(std::max(0.0, std::ceil(x - 0.5)), law.xm);
      if (!(v < 0x1p53)) break; // v and v + 1 are distinct up to 2^53
      start = v;
      const double lv = law.cdf(v, ls_lower, true);
      if (!(lv < 0.0) || lv == -kInf) break;
      x = v + sd * (zp - detail::normal_quantile_start(lv, ls_lower));
      if (std::fabs(x - v) < 2.0) break;
    }
    step = 1.0;
  }
  return detail::quantile_by_bisection(p, lower_tail, log_p, start, step, law.end_up(), cdf);
}

// Quantile min{x >= 0 : F(x) >= p} over the integers held by a double, with F as computed by lkd_cdf_scalar on the same scale
inline double law_quantile(const Law& law, double p, bool lower_tail, bool log_p, bool truncate) {
  if (std::isnan(law.log_z)) return kNaN;
  if (law.k.degenerate || detail::is_end_prob(p, log_p)) return end_quantile(law, p, lower_tail, log_p, truncate);
  return law_quantile(law, p, lower_tail, log_p, log_p ? p : std::log(p), lower_tail,
    [&](double v) { return law.cdf(v, lower_tail, log_p); });
}

inline double lkd_quantile_scalar(double prob_in, double mu, double phi, double beta,
                                  bool lower_tail, bool log_p,
                                  bool truncate = false, int t_cap = -1) {
  if (!valid_params(mu, phi, beta) || !valid_prob(prob_in, log_p)) return kNaN;
  return law_quantile(Law(mu, phi, beta, truncate, t_cap), prob_in, lower_tail, log_p, truncate);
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
    while (y > 0 && b_tilde > 0.0 && total <= kMaxCount && !detail::interrupted(1)) {
      y = draw_poisson_rng(b_tilde * static_cast<double>(y), rng);
      total += y;
    }
  } else {
    // Exact NB branching via PGF (12.3)-(12.4)
    y = draw_nbinom_rng(a / tb, omb, rng);
    total = y;
    const double ratio = b_tilde / tb;
    while (y > 0 && ratio > 0.0 && total <= kMaxCount && !detail::interrupted(1)) {
      y = draw_nbinom_rng(ratio * static_cast<double>(y), omb, rng);
      total += y;
    }
  }
  return (y < 0 || total > kMaxCount) ? kNoDraw : static_cast<int>(total);
}

// TRUE when the total progeny of the branching process has the requested law: the non-truncated domain
// without a truncation point
// The slack of 1e-12 covers phi computed as phi_min in other parameters. The process then has phi
// larger by at most 1e-12 relative to phi_min >= 1, far below what any number of int draws can resolve.
inline bool branching_applies(double phi, double beta, bool truncate, int t_cap) noexcept {
  return phi >= phi_min_full(fold_beta_nonneg(beta)) - 1e-12 && !(truncate && t_cap > 0);
}

// Counts added one by one by the inversion sampler. A search on the distribution function costs ten to
// twenty sums of up to a few hundred terms; both ways return the same count.
constexpr int kSequentialDraw = 4096;

// Ch. 16 Thread-safe Inversion RNG (works for both non-truncated and truncated normalized LKD)
template <typename URNG>
inline int rlkd_inversion(double mu, double phi, double beta,
                          bool truncate, int t_cap, URNG& rng) {
  std::uniform_real_distribution<double> unif(0.0, 1.0);
  const double u = unif(rng);
  const Law law(mu, phi, beta, truncate, t_cap);
  if (std::isnan(law.log_z)) return kNoDraw;
  const double w = std::sqrt((1.0 - beta) / phi), a = mu * w, b = 1.0 - beta - w;
  const int t_lim = (truncate && law.xm < kInf) ? to_count(law.xm) : kMaxCount;

  CompensatedSum cdf;
  double lp_prev = -std::numeric_limits<double>::infinity();
  const int from = first_count(std::min(t_lim, kMaxCount), mu, b, beta);
  for (int k = from; k <= t_lim && k - from < kSequentialDraw; ++k) {
    const double lp = law.k.logpmf(static_cast<double>(k)) - law.log_z;
    if (!std::isfinite(lp)) return (k > 0) ? k - 1 : kNoDraw;
    cdf.add(std::exp(lp));
    if (u <= cdf.value() || tail_negligible(k, lp, lp_prev, 0.0, a, b, beta)) return k;
    lp_prev = lp;
  }
  if (t_lim < from + kSequentialDraw) return t_lim;
  // Beyond, a search on the distribution function gives the same count with a bounded number of terms
  const double v = law_quantile(law, u, true, false, truncate);
  return (v < static_cast<double>(kMaxCount)) ? static_cast<int>(v) : kNoDraw;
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

// Zero-inflated law: weight pi at 0 and 1 - pi on the LKD
inline double zi_logpmf(const Law& law, double y, double pi) noexcept {
  const double lp = law.logpmf(y);
  if (y == 0.0) return log_mix_zero(pi, lp);
  return (pi == 1.0) ? -kInf : std::log1p(-pi) + lp;
}

inline double zi_cdf(const Law& law, double q_real, double pi, bool lower_tail, bool log_p) noexcept {
  if (q_real < 0.0) return law_cdf(law, q_real, lower_tail, log_p);
  if (lower_tail) {
    const double f = law_cdf(law, q_real, true, log_p);
    return log_p ? std::min(log_mix_zero(pi, f), 0.0) : std::min(1.0, pi + (1.0 - pi) * f);
  }
  if (pi == 1.0) return log_p ? -kInf : 0.0;
  const double lu = std::min(std::log1p(-pi) + law_cdf(law, q_real, false, true), 0.0);
  return log_p ? lu : std::exp(lu);
}

inline double zi_quantile_search(const Law& law, double p, double pi, bool lower_tail, bool log_p, bool truncate) {
  if (std::isnan(law.log_z)) return kNaN;
  if (pi == 1.0 || law.k.degenerate) return 0.0;
  if (pi == 0.0 || detail::is_end_prob(p, log_p)) return law_quantile(law, p, lower_tail, log_p, truncate);
  // Upper tail of the law at the quantile: (1 - p) / (1 - pi)
  const double lu = (lower_tail ? (log_p ? log1m_exp(p) : std::log1p(-p)) : (log_p ? p : std::log(p))) - std::log1p(-pi);
  if (lu >= 0.0) return law_quantile(law, p, lower_tail, log_p, kNaN, false,
    [&](double v) { return zi_cdf(law, v, pi, lower_tail, log_p); });
  return law_quantile(law, p, lower_tail, log_p, lu, false,
    [&](double v) { return zi_cdf(law, v, pi, lower_tail, log_p); });
}

// The point mass alone decides the quantile when it covers the probability, also where the law cannot be summed
inline double zi_quantile(const Law& law, double p, double pi, bool lower_tail, bool log_p, bool truncate) {
  const double v = zi_quantile_search(law, p, pi, lower_tail, log_p, truncate);
  if (!std::isnan(v)) return v;
  const double pl = log_p ? std::exp(p) : p;
  return (lower_tail ? pl <= pi : pl >= 1.0 - pi) ? 0.0 : v;
}

inline bool valid_weight(double pi) noexcept { return pi >= 0.0 && pi <= 1.0; }

inline double zilkd_logpmf_scalar(int y, double mu, double phi, double beta, double pi,
                                  bool truncate = false, int t_cap = -1) noexcept {
  if (!valid_weight(pi) || !valid_params(mu, phi, beta)) return kNaN;
  if (y < 0) return -kInf;
  return zi_logpmf(Law(mu, phi, beta, truncate, t_cap), static_cast<double>(y), pi);
}

inline double zilkd_cdf_scalar(double q_real, double mu, double phi, double beta, double pi,
                               bool lower_tail, bool log_p,
                               bool truncate = false, int t_cap = -1) noexcept {
  if (!valid_weight(pi) || !valid_params(mu, phi, beta) || std::isnan(q_real)) return kNaN;
  return zi_cdf(Law(mu, phi, beta, truncate, t_cap), q_real, pi, lower_tail, log_p);
}

inline double zilkd_quantile_scalar(double prob_in, double mu, double phi, double beta, double pi,
                                    bool lower_tail, bool log_p,
                                    bool truncate = false, int t_cap = -1) {
  if (!valid_weight(pi) || !valid_params(mu, phi, beta) || !valid_prob(prob_in, log_p)) return kNaN;
  return zi_quantile(Law(mu, phi, beta, truncate, t_cap), prob_in, pi, lower_tail, log_p, truncate);
}

} // namespace lkd
} // namespace lagrangedist

#endif // LAGRANGEDIST_LKD_HPP
