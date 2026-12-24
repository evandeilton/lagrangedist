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

// Support end x_max from (a, b, beta) when d = -(b + min(beta, 0)) > 0, -1 if non-truncated, at most kMaxCount.
// Rounding can move it by one count next to a tie. Where (a + |beta|)/d is not finite: 1, a lower bound.
inline int xmax_support(double a, double b, double beta) noexcept {
  const double d = -(b + std::min(beta, 0.0));
  // On the boundary the rounding of b leaves a residue of at most eps / 2 relative to 1 - beta + |beta|;
  // 16 eps also covers phi obtained through a link function (exp, plogis).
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

// Last count with positive probability, by the exact sign of the smallest factor; -1 for phi >= phi_min(beta)
// and kMaxCount from that value on. Where the end cannot be formed: min(kMaxCount, a lower bound of it).
inline int xmax_support_orth(double mu, double phi, double beta) noexcept {
  const Kernel k(mu, phi, beta);
  const double xm = k.support_end();
  return (xm == kInf && !(k.b < 0.0)) ? -1 : to_count(xm);
}

// Map (a, b, beta) with beta < 0 to the beta >= 0 parameters of the same PMF
inline void fold_shape(double& a, double& b, double& beta) noexcept {
  if (beta >= 0.0) return;
  const double omb = 1.0 - beta;
  a /= omb;
  b = (b + beta) / omb;
  beta = -beta / omb;
}

// TRUE when sum_{k > x} (k + 1)^m p(k) < exp(log_ref - kLogNegl), by a geometric bound of p(k+1)/p(k), k >= x >= 2.
// m = 4 covers the square of a score term of order k^2; m = 0 is enough for a probability.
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

// First count of a sum over 0..last: for mu >= 1000 a left part negligible against min(p(m), exp(log_ref)),
// m = min(mu, last), is skipped to save time. 0 unless the PMF is log-concave on [1, m], as the bound needs.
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

// Smallest factor f of the last count, which vanishes at a support change, with its gradient and its Hessian
// (mumu, muphi, mubeta, phiphi, phibeta, betabeta)
struct VanishingFactor {
  double f, g[3], h[6];
};

// Derivatives of f = r w + const with df/dbeta given, r = mu - y
inline VanishingFactor linear_factor(double f, double r, double w, double f_beta, double phi, double omb) noexcept {
  return {f, {w, -r * w / (2.0 * phi), f_beta},
          {0.0, -w / (2.0 * phi), -w / (2.0 * omb), r * (3.0 * w / (4.0 * phi * phi)),
           r * (w / (4.0 * phi * omb)), -r * (w / (4.0 * omb * omb))}};
}

// TRUE when centered_sums uses the closed form for E + h i, i = 0, ..., n. It loses about (E / (h n))^3 roundings, so
// the ratio is limited to 1, or to 10 for long sums, where pairs are slow; this only affects cost and digits.
inline bool centered_closed(double E, double h, int n) noexcept {
  return h == 0.0 || (n >= 32 && E < h * (n + 1.0) * (n < 1000 ? 1.0 : 10.0));
}

// Sums over f_j = A + beta j, j = 1, ..., y - 1, of (j - y/2)^s / f_j^r, stored as s_rs, for b < 0 and y >= 2.
// E > 0 is the smallest f_j, the others are E + |beta| i, i = 1, ..., y - 2; `without_E` leaves its term out.
inline LinearProdEval centered_sums(double E, double beta, int y, int order, bool without_E) noexcept {
  const double h = std::abs(beta), sg = (beta < 0.0) ? -1.0 : 1.0, m = 0.5 * (static_cast<double>(y) - 2.0);
  LinearProdEval s{true, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  const double i1 = without_E ? 0.0 : 1.0 / E;
  const int n = y - 2;
  if (h == 0.0) {
    const double v = 1.0 / E, k = without_E ? 2.0 * m : 2.0 * m + 1.0;
    s.s10 = k * v;
    s.s20 = s.s10 * v;
    s.s22 = m * (2.0 * m + 1.0) * (m + 1.0) / 3.0 * v * v;
    if (without_E) { s.s11 = m * v; s.s21 = s.s11 * v; s.s22 -= m * m * v * v; }
    return s;
  }
  if (centered_closed(E, h, n)) {
    const LinearProdEval t = eval_linear_prod(E, h, n + 1, order);
    s.valid = t.valid;
    s.s10 = i1 + t.s10;
    s.s11 = sg * ((t.s11 - m * t.s10) - m * i1);
    s.s20 = i1 * i1 + t.s20;
    s.s21 = sg * ((t.s21 - m * t.s20) - m * i1 * i1);
    s.s22 = m * (m * t.s20 - 2.0 * t.s21) + t.s22 + m * i1 * (m * i1);
    return s;
  }
  // The factors i and n - i have opposite weights -d and d, d = n/2 - i, so each pair is a difference with
  // a known sign: the sums vanish with beta although their terms are of order 1/E
  for (int i = 0; 2 * i <= n; ++i) {
    const double d = m - i, v1 = (i == 0) ? i1 : 1.0 / (E + h * i), v2 = 1.0 / (E + h * (n - i));
    if (2 * i == n) {
      s.s10 += v1;
      s.s20 += v1 * v1;
    } else if (i == 0 && without_E) {
      s.s10 += v2; s.s11 += d * v2;
      s.s20 += v2 * v2; s.s21 += d * v2 * v2; s.s22 += d * v2 * (d * v2);
    } else {
      const double u = 2.0 * d * v1 * (d * h * v2);
      s.s10 += v1 + v2; s.s11 -= u;
      s.s20 += v1 * v1 + v2 * v2; s.s21 -= u * (v1 + v2); s.s22 += d * v1 * (d * v1) + d * v2 * (d * v2);
    }
    if ((i & 0xFFFFF) == 0xFFFFF && detail::interrupted(65536u)) { s.valid = false; return s; }
  }
  s.s11 *= sg;
  s.s21 *= sg;
  return s;
}

// Log-PMF and derivatives in (mu, phi, beta) (Theorem 6). log(a) is left out for y >= 1 if log_a = FALSE, and
// log(E), E the smallest factor, if `last` is given (b < 0, y >= 2), which receives E and its derivatives.
inline ObsDerivs derivs_orth(int y, const Kernel& kernel, int order, bool log_a = true,
                             VanishingFactor* last = nullptr) noexcept {
  const double mu = kernel.mu, phi = kernel.phi, beta = kernel.bi;
  ObsDerivs out{};
  out.valid = false;
  out.ll = -std::numeric_limits<double>::infinity();

  const double omb = 1.0 - beta;
  const double w = std::sqrt(omb / phi);
  const double a = mu * w;
  const double b = omb - w;
  const double dy = static_cast<double>(y);
  double A = a + b * dy;
  const double psib = psi(beta);
  const double ind1 = (y >= 1 && log_a) ? 1.0 : 0.0;

  out.ll = kernel.logpmf(dy);
  if (std::isnan(out.ll)) return out;
  if (out.ll == -std::numeric_limits<double>::infinity() && y >= 2) return out;
  if (order <= 0) {
    out.valid = true;
    return out;
  }

  // Partial derivatives in (mu, phi, beta) of w = sqrt((1 - beta) / phi) and A = (mu - y) w + (1 - beta) y,
  // from dw/dphi = -w / (2 phi) and dw/dbeta = -w / {2 (1 - beta)}
  const double dw_dphi = -w / (2.0 * phi);
  const double dw_dbeta = -w / (2.0 * omb);
  const double mmy = mu - dy;
  const double dA_dmu = w;
  const double dA_dphi = mmy * dw_dphi;
  double dA_dbeta = mmy * dw_dbeta - dy;
  const double d2A_dphi2 = mmy * (3.0 * w / (4.0 * phi * phi));
  const double d2A_dphibeta = mmy * (w / (4.0 * phi * omb));
  const double d2A_dbeta2 = mmy * (-w / (4.0 * omb * omb));

  // Sums over the factors f_j = A + beta j: s10 of 1/f, s20 of 1/f^2, g1 of f'/f, g3 of f'^2/f^2 and
  // g2 of f'/f^2 + 1/{2 (1 - beta) f}, f' = df/dbeta
  double s10 = 0.0, s20 = 0.0, g1 = 0.0, g2 = 0.0, g3 = 0.0;
  if (y >= 2 && kernel.b < 0.0) {
    // The kernel holds A + beta for beta >= 0 and {A + (y - 1) beta} / (1 - beta) for beta < 0, with full
    // relative accuracy and the sign of the support test
    const double j0 = (beta < 0.0) ? dy - 1.0 : 1.0, E = kernel.K * kernel.near(DD{dy, 0.0}, 1);
    if (!(E > 0.0)) return out;
    A = E - j0 * beta;
    // f' = (j - y/2) - q, q = A / {2 (1 - beta)}, from A = (1 - beta) y - (y - mu) w
    const double q = A / (2.0 * omb);
    dA_dbeta = -0.5 * dy - q;
    const LinearProdEval ev = centered_sums(E, beta, y, order, last != nullptr);
    if (!ev.valid) return out;
    s10 = ev.s10;
    s20 = ev.s20;
    g1 = ev.s11 - q * ev.s10;
    g2 = ((2.0 - beta) * ev.s21 + 0.5 * beta * dy * ev.s20) / (2.0 * omb);
    g3 = ev.s22 - 2.0 * q * ev.s21 + q * q * ev.s20;
    if (last) *last = linear_factor(E, mmy, w, (j0 - 0.5 * dy) - q, phi, omb);
  } else if (y >= 2) {
    const LinearProdEval ev = eval_linear_prod(A, beta, y, order);
    if (!ev.valid) return out;
    s10 = ev.s10;
    s20 = ev.s20;
    g1 = dA_dbeta * ev.s10 + ev.s11;
    g2 = (dA_dbeta * ev.s20 + ev.s21) + ev.s10 / (2.0 * omb);
    g3 = dA_dbeta * dA_dbeta * ev.s20 + 2.0 * dA_dbeta * ev.s21 + ev.s22;
  }
  out.valid = true;

  const double dpsib = dpsi(beta);
  const double C1 = psib + s10;

  // 1st derivatives wrt (mu, phi, beta)
  out.g_mu = ind1 / mu + dA_dmu * C1;
  out.g_phi = ind1 * (dw_dphi / w) + dA_dphi * C1; // dw_dphi / w = -1/(2*phi)
  out.g_beta = ind1 * (dw_dbeta / w) + dA_dbeta * psib + A * dpsib + g1;

  if (order <= 1) return out;

  const double d2psib = d2psi(beta);

  // Hessian of ind1 log(a) + A psi(beta) + sum log(f_j); that of log(a) is diagonal. Since d2A/(dx dbeta) =
  // -(dA/dx) / {2 (1 - beta)} for x = mu, phi, g2 holds both terms of the sums.
  out.h_mumu = -(ind1 / mu) / mu - dA_dmu * dA_dmu * s20; // mu * mu can underflow
  out.h_muphi = dw_dphi * C1 - dA_dmu * dA_dphi * s20;
  out.h_mubeta = dw_dbeta * psib + dA_dmu * dpsib - dA_dmu * g2;
  out.h_phiphi = ind1 / (2.0 * phi * phi) + d2A_dphi2 * C1 - dA_dphi * dA_dphi * s20;
  out.h_phibeta = d2A_dphibeta * psib + dA_dphi * dpsib - dA_dphi * g2;
  out.h_betabeta = -ind1 / (2.0 * omb * omb) + d2A_dbeta2 * C1 + 2.0 * dA_dbeta * dpsib + A * d2psib - g3;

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

// Over a set of counts: mean score u = E[U], d = E[U - U(y)] and c = E[H - H(y)] + Cov(U), y the observed
// count, whose own term is then exactly zero
struct ScoreMoments {
  double u[3], d[3], c[6];
};

// Contribution of a factor f common to a set of probability p = kappa f, in a union with a set of
// probability Q = 1 - p: g = p f'/f to u, d to d, and c to c
struct FactorTerms {
  double g[3], d[3], c[6];
};

// Terms of the smallest factor E of a last count that is not observed, bounded as E -> 0
inline FactorTerms last_factor_terms(const VanishingFactor& E, double kappa) noexcept {
  FactorTerms t{};
  for (int i = 0, k = 0; i < 3; ++i) {
    t.g[i] = t.d[i] = kappa * E.g[i];
    for (int j = i; j < 3; ++j, ++k) t.c[k] = kappa * E.h[k] - (kappa * E.g[i]) * (kappa * E.g[j]);
  }
  return t;
}

// Terms of a = mu w, common to the counts y >= 1; pm = p / mu, q1 = Q / mu, q2 = Q / mu^2, `observed` if y >= 1.
// The Hessian of log(a) is diagonal, so that only p Q l l', l its gradient, is left off the diagonal.
inline FactorTerms first_factor_terms(double phi, double omb, double pm, double q1, double q2, double p, double Q,
                                      bool observed) noexcept {
  const double lp = -0.5 / phi, lb = -0.5 / omb, s = observed ? -Q : p;
  return {{pm, p * lp, p * lb}, {observed ? -q1 : pm, s * lp, s * lb},
          {observed ? (1.0 + p) * q2 : -pm * pm, p * q1 * lp, p * q1 * lb,
           (2.0 * s + p * Q) * lp * lp, p * Q * lp * lb, (p * Q - 2.0 * s) * lb * lb}};
}

// Moments over the union of `s` and a disjoint set of probability p = 1 - Q with moments `t` computed
// without its common factor, whose terms are `f`; the parts that grow without bound cancel in `f`
inline void join_factor(ScoreMoments& s, const ScoreMoments& t, const FactorTerms& f, double p, double Q) noexcept {
  double r[3];
  for (int i = 0; i < 3; ++i) r[i] = t.u[i] - s.u[i];
  for (int i = 0, k = 0; i < 3; ++i) {
    for (int j = i; j < 3; ++j, ++k) {
      s.c[k] = Q * s.c[k] + f.c[k] + (Q * f.g[i]) * r[j] + r[i] * (Q * f.g[j]) + p * (t.c[k] + Q * r[i] * r[j]);
    }
  }
  for (int i = 0; i < 3; ++i) {
    s.u[i] = Q * s.u[i] + p * t.u[i] + f.g[i];
    s.d[i] = Q * s.d[i] + p * t.d[i] + f.d[i];
  }
}

// Moments of one count with derivatives d, relative to those of the observed count
inline ScoreMoments single_count(const ObsDerivs& d, const ObsDerivs& y) noexcept {
  return {{d.g_mu, d.g_phi, d.g_beta}, {d.g_mu - y.g_mu, d.g_phi - y.g_phi, d.g_beta - y.g_beta},
          {d.h_mumu - y.h_mumu, d.h_muphi - y.h_muphi, d.h_mubeta - y.h_mubeta,
           d.h_phiphi - y.h_phiphi, d.h_phibeta - y.h_phibeta, d.h_betabeta - y.h_betabeta}};
}

// Truncated and normalized LKD: score U(y) - E[U] and Hessian H(y) - E[H] - Cov(U) on the support of the value, which
// leaves out a tied count. t_used is -1 without truncation and kMaxCount for an end beyond the int range.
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

  // For a sum over the support log(a) is left out of the derivatives at y, as for the other counts
  const bool pass = !blocks && law.xm < kInf;
  const ObsDerivs d_y = (order >= 1) ? derivs_orth(y, law.k, order, !pass) : ObsDerivs{};
  if (order >= 1 && !d_y.valid) { // y is in the support: a value out of the range of doubles
    out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
    return out;
  }
  const double ll_y = (order >= 1) ? d_y.ll : law.k.logpmf(dy);
  out.t_used = (law.xm < kInf) ? to_count(law.xm) : -1;
  if (!pass) {
    out.valid = true;
    out.log_Kt = law.log_z;
    law.moments(out.mu_t, out.var_t);
    out.ll_trunc = law.normalized(dy, ll_y);
    out.g_mu = d_y.g_mu; out.g_phi = d_y.g_phi; out.g_beta = d_y.g_beta;
    out.h_mumu = d_y.h_mumu; out.h_muphi = d_y.h_muphi; out.h_mubeta = d_y.h_mubeta;
    out.h_phiphi = d_y.h_phiphi; out.h_phibeta = d_y.h_phibeta; out.h_betabeta = d_y.h_betabeta;
    return out;
  }

  // One pass in O(1) memory with running means and covariances, free of cancellation. The sum is exp(lp_max) (1 + rest),
  // so that the log-probability of the largest term is -log(1 + rest).
  const double w = std::sqrt((1.0 - beta) / phi), a = mu * w, b = 1.0 - beta - w;
  double lp_max = -std::numeric_limits<double>::infinity(), rest = 0.0;
  int x_max = -1;
  // Moments of the score over the counts 1, 2, ... with log(a) left out, and their mass relative to exp(lp1)
  ScoreMoments s1{};
  double lp1 = lp_max, m1 = 0.0;
  ScoreMoments s0{}; // count 0
  double ll_prev = lp_max, mean = 0.0, var = 0.0;

  const int x0 = first_count(out.t_used, mu, b, beta);
  for (int x = x0; x <= out.t_used; ++x) {
    // The last count has the vanishing factor E, left out here and joined below unless it is the observed one
    const bool split = order >= 1 && x != y && x >= 2 && law.k.b < 0.0 && static_cast<double>(x) == law.xm;
    VanishingFactor E{};
    const ObsDerivs d = (order >= 1 && x == y) ? d_y : derivs_orth(x, law.k, order, false, split ? &E : nullptr);
    // Every count of the support has positive probability, so only the loss of the range of doubles or an
    // interrupt ends the pass
    if (!d.valid) {
      out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
      return out;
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
    const ScoreMoments sx = single_count(d, d_y);
    if (x == 0) {
      s0 = sx;
    } else {
      if (d.ll > lp1) {
        m1 *= std::exp(lp1 - d.ll);
        lp1 = d.ll;
      }
      const double r = std::exp(d.ll - lp1);
      if (split) {
        // exp(log P - log E) stays in range where P underflows
        const double total = m1 + r;
        const double p = r / total, Q = m1 / total, kappa = std::exp(d.ll - std::log(E.f) - lp1) / total;
        join_factor(s1, sx, last_factor_terms(E, kappa), p, Q);
        m1 = total;
      } else {
        // c = Q (c + p dv dv') + p H with Q = 1 - p formed without a difference
        const double Q = m1 / (m1 + r), p = r / (m1 + r);
        m1 += r;
        double dv[3];
        for (int i = 0; i < 3; ++i) dv[i] = sx.u[i] - s1.u[i];
        for (int i = 0, k = 0; i < 3; ++i) {
          for (int j = i; j < 3; ++j, ++k) s1.c[k] = Q * (s1.c[k] + p * dv[i] * dv[j]) + p * sx.c[k];
          s1.u[i] += p * dv[i];
          s1.d[i] = Q * s1.d[i] + p * sx.d[i];
        }
      }
    }
    // Score terms are of order 1/a for x >= 1 and 1/E, E the smallest factor of the count, so P(x) is
    // compared with E times the largest term of the counts x >= 1, which contains a
    if (x >= 2 && d.ll - lp1 <= -kLogNegl) {
      const double lE = (law.k.b < 0.0) ? std::log(law.k.K * law.k.near(DD{static_cast<double>(x), 0.0}, 1)) : 0.0;
      if (tail_negligible(x, d.ll, ll_prev, lp1 + std::min(lE, 0.0), a, b, beta)) break;
    }
    // A score term needs up to x - 1 factors, or half as many pairs
    unsigned work = 1u;
    if (!(law.k.b < 0.0)) {
      work += detail::linear_prod_steps(a + b * x, beta, x);
    } else if (!centered_closed(a + b * x + beta * ((beta < 0.0) ? x - 1.0 : 1.0), std::abs(beta), x - 2)) {
      work += static_cast<unsigned>(x) / 2u;
    }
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
  if (order <= 0) return out;
  // Counts y >= 1 have the common factor a, which vanishes with mu; P(0) is absent when x0 > 0
  const double z = 1.0 + rest, lq = (x0 == 0) ? law.k.lp0 - lp_max : -kInf, Q = std::exp(lq) / z;
  const double la = law.k.la + std::log(law.k.K), lmu = std::log(mu); // log(a); the kernel holds a / K
  const double p = std::exp(lp1 - lp_max) * m1 / z, pm = w * std::exp(lp1 - la - lp_max) * m1 / z;
  // Q / mu^2 can be in range where Q underflows
  const double q1 = std::exp(lq - lmu) / z, q2 = std::exp(lq - 2.0 * lmu) / z;
  join_factor(s0, s1, first_factor_terms(phi, 1.0 - beta, pm, q1, q2, p, Q, y >= 1), p, Q);
  out.g_mu = -s0.d[0]; out.g_phi = -s0.d[1]; out.g_beta = -s0.d[2];
  if (order >= 2) {
    out.h_mumu = -s0.c[0]; out.h_muphi = -s0.c[1]; out.h_mubeta = -s0.c[2];
    out.h_phiphi = -s0.c[3]; out.h_phibeta = -s0.c[4]; out.h_betabeta = -s0.c[5];
  }
  // P(y) is unchanged by beta -> -beta / (1 - beta), whose derivative at 0 is -1, so odd derivatives in beta vanish
  if (beta == 0.0) out.g_beta = out.h_mubeta = out.h_phibeta = 0.0;
  return out;
}

// Law of one parameter set, kept while the parameters repeat, so that its normalizer is computed once. They are
// compared exactly: probabilities can change by orders of magnitude within rounding of a support change.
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

// Quantile at an end of the support for a probability of exactly 0 or 1; NaN if the last count is not known
inline double end_quantile(const Law& law, double p, bool lower_tail, bool log_p, bool truncate) noexcept {
  const bool zero = log_p ? p == -kInf : p == 0.0;
  if (law.k.degenerate || zero == lower_tail) return 0.0;
  return !truncate ? kInf : law.closed ? law.end_up() : kNaN;
}

// Quantile of cdf(v) = P(Y <= v) or P(Y > v) for 0 < P < 1. `ls`, `ls_lower` (log-probability and tail) only guide the
// start; for phi or phi mu above 1e12 rounding could make the answer depend on it, so it is the mean for every p.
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
  const double y = detail::quantile_by_bisection(p, lower_tail, log_p, start, step, law.end_up(), cdf);
  // With only a lower bound of the last count the search cannot go beyond it
  return (!law.closed && y >= law.end_up()) ? kNaN : y;
}

// Quantile min{x >= 0 : F(x) >= p} over the integers held by a double, with F as computed by lkd_cdf_scalar on the same scale
inline double law_quantile(const Law& law, double p, bool lower_tail, bool log_p, bool truncate) {
  // The end of a truncated support is known also where the law cannot be summed
  const bool at_end = truncate && detail::is_end_prob(p, log_p) && (log_p ? p == -kInf : p == 0.0) != lower_tail;
  if (std::isnan(law.log_z) && !at_end) return kNaN;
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

// TRUE when the total progeny of the branching process has the requested law: non-truncated, without t_cap. The slack
// 1e-12 covers phi computed as phi_min in other parameters, a change that no number of int draws can resolve.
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
    if (std::isnan(lp)) return kNoDraw;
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
    if (pi == 1.0) return log_p ? 0.0 : 1.0;
    const double f = law_cdf(law, q_real, true, log_p);
    return log_p ? std::min(log_mix_zero(pi, f), 0.0) : std::min(pi + (1.0 - pi) * f, 1.0);
  }
  if (pi == 1.0) return log_p ? -kInf : 0.0;
  const double lu = std::min(std::log1p(-pi) + law_cdf(law, q_real, false, true), 0.0);
  return log_p ? lu : std::exp(lu);
}

inline double zi_quantile_search(const Law& law, double p, double pi, bool lower_tail, bool log_p, bool truncate) {
  if (pi == 1.0 || law.k.degenerate) return 0.0;
  if (pi == 0.0 || detail::is_end_prob(p, log_p)) return law_quantile(law, p, lower_tail, log_p, truncate);
  if (std::isnan(law.log_z)) return kNaN;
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
