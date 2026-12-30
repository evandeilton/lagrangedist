#ifndef LAGRANGEDIST_LKD_HPP
#define LAGRANGEDIST_LKD_HPP

#include <cmath>
#include <cstdint>
#include <limits>
#include <algorithm>
#include <RcppArmadillo.h>
#include "math_utils.hpp"
#include "random.hpp"
#include "lkd_kernel.hpp"

namespace lagrangedist {
namespace lkd {

using detail::log_sum_exp2;
using detail::log1m_exp;
using detail::CompensatedSum;
using detail::draw_poisson_rng;
using detail::draw_nbinom_rng;
using detail::rounded_product;

// Smooth psi(beta) = log(1 - beta) / beta, C^inf at beta = 0
inline double psi(double beta) noexcept {
  if (std::abs(beta) < 1e-4) {
    // -sum_{k=0}^6 beta^k / (k+1) via Horner's method
    return -1.0 + beta * (-0.5 + beta * (-1.0 / 3.0 + beta * (-0.25
           + beta * (-0.2 + beta * (-1.0 / 6.0 + beta * (-1.0 / 7.0))))));
  }
  return std::log1p(-beta) / beta;
}

// {atanh(v) / v - 1} / v^2 for |v| <= 1/4; below v^2 = 1e-17 the next term, 3 v^2 / 5 of the value, is under rounding
inline double atanh_ratio(double v) noexcept {
  const double v2 = v * v;
  return (v2 < 1e-17) ? 1.0 / 3.0 : detail::atanh_series(v) / v2;
}

// S = atanh(V) / V - 1 at V = beta v, with S / beta and S / beta^2, which stay finite as beta -> 0
struct AtanhTerm { double s0, s1, s2; };

// `ox` = (1 - V) / (1 + V). The closed form loses at most 1 / S = 46 roundings for |V| >= 1/4.
inline AtanhTerm atanh_term(double beta, double v, double ox) noexcept {
  const double V = beta * v;
  if (std::abs(V) < 0.25) {
    const double r = atanh_ratio(V), s1 = v * V * r;
    return {beta * s1, s1, v * v * r};
  }
  const double s = -std::log(ox) / (2.0 * V) - 1.0;
  return {s, s / beta, s / beta / beta};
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

// Score terms added one by one before the rest of a support is added in blocks: about 0.015 s, the time that the blocks
// of a very long support need as well
constexpr int kSingleTerms = 65536;

// Limit of the blocks tried in one evaluation, about half a second
constexpr int kMaxBlocks = 131072;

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
inline bool tail_negligible(double x, double lp, double lp_prev, double log_ref,
                            double a, double b, double beta, int m = 4) noexcept {
  if (x < 2 || lp - log_ref > -kLogNegl) return false;
  if (lp == -std::numeric_limits<double>::infinity()) return lp_prev == lp; // no mass left to add
  fold_shape(a, b, beta);
  const double dx = x;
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

// Factor f of the last count, which vanishes at a support change, with its gradient and its Hessian
// (mumu, muphi, mubeta, phiphi, phibeta, betabeta)
struct VanishingFactor {
  double f, g[3], h[6];
};

// Derivatives of f = r w + const with df/dbeta given, r = mu - y
inline VanishingFactor linear_factor(double f, double r, double w, double f_beta, double phi, double omb) noexcept {
  const double wp = 0.5 * w / phi;
  return {f, {w, -r * wp, f_beta},
          {0.0, -wp, -w / (2.0 * omb), r * (1.5 * wp / phi), r * (0.5 * wp / omb), -r * (w / (4.0 * omb * omb))}};
}

// c = (A + beta y / 2) / sqrt(1 - beta) = (2 - beta) y / {2 sqrt(1 - beta)} - (y - mu) / sqrt(phi). It is unchanged by
// beta -> -beta / (1 - beta), so that its first derivative in beta has a factor beta.
inline VanishingFactor center_factor(double c, double y, double mu, double phi, double beta, double omb) noexcept {
  const double rp = 1.0 / std::sqrt(phi), ro = 0.25 * y / std::sqrt(omb), hr = 0.5 * (y - mu);
  return {c, {rp, hr * rp / phi, beta * ro / omb},
          {0.0, -0.5 * rp / phi, 0.0, -1.5 * hr * rp / phi / phi, 0.0, 0.5 * (2.0 + beta) * ro / omb / omb}};
}

// f_1 f_2 / (1 - beta) = c^2 - beta^2 / {4 (1 - beta)}, the product of the two factors of y = 3, of value f
inline VanishingFactor pair_factor(double f, const VanishingFactor& c, double beta, double omb) noexcept {
  VanishingFactor v{f, {}, {}};
  for (int i = 0, k = 0; i < 3; ++i) {
    v.g[i] = 2.0 * c.f * c.g[i];
    for (int j = i; j < 3; ++j, ++k) v.h[k] = 2.0 * (c.g[i] * c.g[j] + c.f * c.h[k]);
  }
  v.g[2] -= 0.25 * beta * (2.0 - beta) / omb / omb;
  v.h[5] -= 0.5 / omb / omb / omb;
  return v;
}

// Polynomial sum c_k s^k with its divided difference between s and t
struct PolyDiff { double value, diff; };
template <int n>
inline PolyDiff poly_diff(const double (&c)[n], double s, double t) noexcept {
  double v = c[n - 1], d = 0.0;
  for (int k = n - 2; k >= 0; --k) {
    d = d * t + v;
    v = v * s + c[k];
  }
  return {v, d};
}

// Differences between z = A / beta and N = z + y of the derivatives of s, the remainder of Stirling's formula:
// d1 = N^2 {s'(N) - s'(z)} / beta and d2 = N^3 {s''(z) - s''(N)} / beta, both positive and finite at beta = 0.
// With u = M / A, r1 and r2 are what remains of d1 and d2 without h (u + 1) / 12 and h (u^2 + u + 1) / 6.
struct StirlingDiff { double d1, d2, r1, r2, h; };
inline StirlingDiff stirling_diff(double A, double M, double y, double beta) noexcept {
  // s'(x) = -1 / (12 x^2) - sum c1_k x^(-2k-4) and s''(x) = 1 / (6 x^3) + sum c2_k x^(-2k-5), from B_2k / (2k) and
  // B_2k; from x = 10 on the terms left out are below rounding
  static const double c1[11] = {-1.0 / 120, 1.0 / 252, -1.0 / 240, 1.0 / 132, -691.0 / 32760, 1.0 / 12,
    -3617.0 / 8160, 43867.0 / 14364, -174611.0 / 6600, 77683.0 / 276, -236364091.0 / 65520};
  static const double c2[11] = {-1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66, -691.0 / 2730, 7.0 / 6,
    -3617.0 / 510, 43867.0 / 798, -174611.0 / 330, 854513.0 / 138, -236364091.0 / 2730};
  StirlingDiff out{0.0, 0.0, 0.0, 0.0, 0.0};
  const bool shift = A < 10.0 * beta;
  if (shift) {
    // s'(x + 1) - s'(x) = 2 o [1 / {4 x (x + 1)} - S(o)], o = 1 / (2 x + 1), S(o) = atanh(o) / o - 1, and
    // s''(x) - s''(x + 1) = 1 / {2 x^2 (x + 1)^2}
    const double z = A / beta, N = M / beta;
    int n = 0;
    for (; z + n < 10.0 && n < y; ++n) {
      const double x = z + n, o = 1.0 / (2.0 * x + 1.0), p = x * (x + 1.0);
      out.d1 += 2.0 * o * (0.25 / p - ((o < 0.25) ? detail::atanh_series(o) : std::atanh(o) / o - 1.0));
      out.d2 += 0.5 / (p * p);
    }
    out.d1 *= N * (N / beta);
    out.d2 *= N * N * (N / beta);
    A += beta * n;
    y -= n;
  }
  if (y > 0.0) {
    const double tz = (beta / A) * (beta / A), tn = (beta / M) * (beta / M), u = M / A, h = y / A;
    const double u1 = u + 1.0, u2 = u * u + u + 1.0;
    if (beta > 0.0) { // else r1 = r2 = 0
      const PolyDiff p = poly_diff(c1, tz, tn), q = poly_diff(c2, tz, tn);
      out.r1 = h * u1 * ((tz + tn) * p.value + tn * tn * p.diff);
      out.r2 = h * (u2 * (tz * q.value) + tn * u1 * (q.value + tn * q.diff));
    }
    out.d1 += h * u1 * (1.0 / 12.0) + out.r1;
    out.d2 += h * u2 * (1.0 / 6.0) + out.r2;
    out.h = h;
  }
  if (shift) { // the leading parts are not those of A and M
    out.r1 = out.d1;
    out.r2 = out.d2;
    out.h = 0.0;
  }
  return out;
}

template <typename T>
inline bool finite_derivs(const T& d, int order) noexcept {
  if (!(std::isfinite(d.g_mu) && std::isfinite(d.g_phi) && std::isfinite(d.g_beta))) return false;
  return order <= 1 || (std::isfinite(d.h_mumu) && std::isfinite(d.h_muphi) && std::isfinite(d.h_mubeta)
    && std::isfinite(d.h_phiphi) && std::isfinite(d.h_phibeta) && std::isfinite(d.h_betabeta));
}

// Log-PMF and derivatives in (mu, phi, beta), invalid if a derivative is out of the range of doubles. For y >= 1 the
// derivatives leave out log(mu / sqrt(phi)) if `full` = FALSE, and those in mu, (mu, phi) and (mu, beta) then leave out
// a psi(beta) for every y: it is common to all counts and hides their differences where w is large.
// For the last count y >= 2 of a finite support `last` can receive the factor of P(y) that vanishes at the support end,
// whose logarithm is then left out: all of f_1, ..., f_{y-1} for y <= 3, the smallest one for y >= 4 and A < beta, and
// none (f = 0) for y >= 4 and A >= beta.
// The odd derivatives in beta have an explicit factor beta, except for A < beta, where P(y) without the factor is
// itself O(beta^(y - 2)), y >= 4.
// `y` is a count of any size or a real number from 10 on, where log P is continued through the gamma function as in
// Kernel::logpmf; other values are invalid, because the recurrence of stirling_diff takes unit steps.
inline ObsDerivs derivs_orth_real(double y, const Kernel& kernel, int order, bool full = true,
                                  VanishingFactor* last = nullptr) noexcept {
  const double mu = kernel.mu, phi = kernel.phi;
  ObsDerivs out{};
  out.valid = false;
  out.ll = -std::numeric_limits<double>::infinity();
  if (y < 0.0 || (y < 10.0 && y != std::floor(y))) return out;

  const double ind1 = (y >= 1.0 && full) ? 1.0 : 0.0;
  Kernel::Point pt{0.0, 0.0, 0.0, 0.0};
  out.ll = kernel.logpmf(y, &pt);
  if (std::isnan(out.ll)) return out;
  if (order <= 0) {
    out.valid = y <= 1 || out.ll != -std::numeric_limits<double>::infinity();
    return out;
  }
  // The kernel of a point mass does not hold beta, on which the derivatives at y >= 1 depend
  if (y >= (kernel.degenerate ? 1 : 2) && out.ll == -std::numeric_limits<double>::infinity()) return out;

  const double be = kernel.be, om = kernel.om, w = kernel.w, rw = (y - mu) * w, tb = 2.0 - be;
  const bool fold = kernel.bi < 0.0; // the stored beta is then -beta / (1 - beta), with derivative -om^2
  // C1 = d log P / dA, S2 / den^2 = sum of 1 / f_j^2, D = om dC1/dbeta - C1 / 2, g = om d log P / dbeta,
  // h = om^2 d^2 log P / dbeta^2, or h - 2 g if `fold`
  double C1, S2 = 0.0, den = 1.0, D, g, h;
  // Without a psi(beta): S = sum of 1 / f_j = dC1, P = S + rw sum of 1 / f_j^2 = sum of (om y + be j) / f_j^2 and
  // R = om dS/dbeta - S / 2 = -sum of {(1 - be / 2) j - om y / 2} / f_j^2, as S = Sc / sc, P = Pc / sc^2 and R = Rc / sc^2
  double Sc = 0.0, Pc = 0.0, Rc = 0.0, sc = 1.0;
  double E = 1.0;
  if (y >= 2) {
    // A + beta with full relative accuracy and the sign of the support test
    E = (kernel.b < 0.0 && (y <= 3 || pt.A < be)) ? kernel.near(DD{y, 0.0}, 1) : pt.A + be;
    if (!(E > 0.0)) return out;
  }
  const bool split = last && y >= 2 && (y <= 3 || pt.A < be);
  // Pc and Rc from Sc and S2 where A is not large against the other parts of the factors, T = be sum of j / f_j^2
  const auto sums_from_s = [&]() noexcept {
    const double T = (Sc - pt.A / den * S2) * den, U = om * y * S2;
    Pc = U + T;
    Rc = 0.5 * U - 0.5 * tb * T / be;
    sc = den;
  };
  // Next to the end of the range of doubles the factor beta of the odd derivatives is scaled, up to the last product
  const double up = (be < 0x1p-800 && E > 0x1p-600) ? 0x1p200 : 1.0, bs = be * up;
  if (y <= 2 || (y == 3 && split)) {
    // log P = log(a) + A psi(beta) + sum of log f_j + const, A = (1 - beta) y - w (y - mu)
    const AtanhTerm t = atanh_term(be, 1.0 / tb, om);
    const double q0 = 0.25 - om * t.s2;
    C1 = -2.0 * (1.0 + t.s0) / tb; // psi(beta)
    D = (up == 1.0) ? t.s1 : bs * t.s2;
    g = -rw * D - y * (2.0 * bs * q0 / tb);
    h = -rw * (0.5 / tb - t.s2 * (om * (2.0 / tb + 1.0) - 0.5 * be)) + y * (4.0 * om * q0 / tb - 0.5);
    if (y == 2 && !split) {
      // dE/dbeta = -A / {2 (1 - beta)}, so that 1 / {2 (1 - beta)} + (dE/dbeta) / E = beta / {2 (1 - beta) E}
      const double A1 = 1.0 - be / E, us = bs / E;
      C1 += 1.0 / E;
      S2 = 1.0;
      den = E;
      D -= 0.5 * us / E;
      g += 0.5 * us;
      h += 0.25 * (2.0 - A1 * A1 + rw / E);
      Sc = 1.0;
      Pc = tb;
      Rc = -0.5 * bs;
      sc = E;
    }
    if (fold) h -= 2.0 * (g / up);
  } else if (pt.A >= be) {
    // Stirling form: q = A / M, e1 = w (y - mu) / M, x = beta e1 / (1 - beta), 1 - x = q / (1 - beta)
    const double M = pt.M, A = pt.A, q = A / M, Y = y / M, e1 = rw / M, e = e1 / om, x = be * e;
    const double ox = q / om, vb = e / (2.0 - x), v = 1.0 - 0.5 * x, k1 = om * v + 0.5 * be;
    const double iN = be / M, xs = bs * e, iNs = bs / M;
    const AtanhTerm t = atanh_term(be, vb, ox);
    const StirlingDiff s = stirling_diff(A, M, y, be);
    const double s1 = (up == 1.0) ? t.s1 : bs * t.s2, Yq = Y / q;
    C1 = 2.0 * vb * (1.0 + t.s0) + iN * iN * s.d1 - 0.5 * (1.0 / M + 1.0 / A);
    S2 = y / q - 0.5 * (1.0 + 1.0 / (q * q)) + iN * be * s.d2;
    den = M;
    D = vb * (0.5 * xs * Y / ox - tb * s1) - 0.25 * iNs * (Yq * (e1 + Y * q) / q)
      - iNs / M * ((om + 0.5 * be) * s.d1 - om * v * s.d2);
    const double ga = 0.25 * bs * e1 * Yq - rw * s1;
    g = ga - iNs * (om * v * s.d1);
    h = 0.25 * Yq * e1 * ((k1 - 0.5 * om * x) + be * Y * v / ox)
      - rw * (0.25 * e1 * e / ox - 2.0 * om * t.s2 + 0.5 * vb * (0.5 * x / ox - t.s0));
    if (fold) {
      // Joined with those of g, the terms in d1 and d2 have leading parts that cancel in closed form
      h -= 2.0 * (ga / up);
      h += om / M * (v * (2.0 * s.r1 - om * v * s.r2) + 0.25 * be * x * s.d1
        - s.h * v / 6.0 * (0.5 * (1.0 / q + 1.0) * x / ox + om * v));
    } else {
      h += om / M * ((om * (v * v + v) + 0.5 * x * k1) * s.d1 - om * v * v * s.d2);
    }
    if (!full) {
      const double m = A + 0.5 * be * y, V = 0.5 * be * y / m;
      if (V <= 0.5) {
        // Around the central factor m, with A = m (1 - V) and M = m (1 + V): T0 = m^2 sum of 1 / f_j^2 and
        // T1 = m^2 / be sum of (j - y / 2) / f_j^2, finite at be = 0
        const double rM = 1.0 / (1.0 + V), rA = 1.0 / (1.0 - V), rr = rM * rA;
        const double at = (V <= 0.25) ? atanh_ratio(V) : (std::atanh(V) / V - 1.0) / (V * V);
        const double T0 = S2 * rM * rM;
        const double T1 = 0.25 * y * (y / m) * (2.0 * rr * rr - y * (rr - at)) + rM * rM * (s.d1 - rM * s.d2);
        Sc = y * (1.0 + V * V * at) - 0.5 * (rM + rA) + be * rM * (iN * s.d1);
        Pc = 0.5 * tb * y * T0 + be * be * T1;
        Rc = -bs * (0.5 * tb * T1 + 0.25 * y * T0);
        sc = m;
      } else {
        Sc = -std::log(q) / iN - 0.5 * (1.0 + 1.0 / q) + be * (iN * s.d1);
        sums_from_s();
      }
    }
  } else {
    // A < beta: Gamma(A / beta + 2) is kept, so that the pole enters only through beta / E
    const double z = pt.A / be, N = y + z, x = rw / (om * N), v = 1.0 - 0.5 * x, k1 = om * v + 0.5 * be;
    const double iE = split ? 0.0 : be / E, m = y - (split ? 2.0 : 1.0), T = om * (N / be) * v;
    const double lom = fold ? -std::log1p(-kernel.bi) : std::log1p(-kernel.bi);
    Sc = iE + (detail::digamma_cpp(N) - detail::digamma_cpp(z + 2.0));
    const double s1 = Sc + lom;
    const double s2 = iE * iE + (detail::trigamma_cpp(z + 2.0) - detail::trigamma_cpp(N));
    C1 = s1 / be;
    S2 = s2;
    den = be;
    if (!full) sums_from_s();
    D = (T * s2 - (s1 * (om + 0.5 * be) / be + 1.0)) / be;
    g = om * m / be - T * s1 - (z + 0.5);
    h = om * (N / be) * ((om * (v * v + v) + 0.5 * x * k1) * C1) - T * T * s2 + 2.0 * T
      - (om / be) * (om / be) * m - (z + 0.5);
    if (fold) h -= 2.0 * g;
  }

  // dA/dphi = w (y - mu) / (2 phi)
  const double Ap = 0.5 * rw, ws = w / den, As = Ap / den;
  out.g_mu = full ? ind1 / mu + w * C1 : w / sc * Sc;
  out.g_phi = (Ap * C1 - 0.5 * ind1) / phi;
  out.g_beta = (fold ? -om * g : g / om) / up;
  if (split) {
    const double omb = kernel.c.h;
    if (y <= 3) {
      *last = center_factor((E + (0.5 * y - 1.0) * be) / std::sqrt(om), y, mu, phi, kernel.bi, omb);
      if (y == 3) *last = pair_factor(E / om * (E + be), *last, kernel.bi, omb);
    } else {
      // Smallest factor in the parameters as supplied, f_1 or f_{y - 1}: f' = (j - y/2) - A / {2 (1 - beta)}
      const double j0 = fold ? y - 1.0 : 1.0, F = kernel.K * E;
      *last = linear_factor(F, mu - y, kernel.W.h, (j0 - 0.5 * y) - (F - j0 * kernel.bi) / (2.0 * omb), phi, omb);
      if (fold) out.g_beta += om;
    }
    if (!(last->f > 0.0)) return out;
  }
  if (order >= 2) {
    out.h_mumu = -(ind1 / mu) / mu - ws * S2 * ws; // mu * mu and 1 / den^2 can underflow
    out.h_muphi = full ? -0.5 * w / phi * (C1 + rw / den * (S2 / den)) : -0.5 * (w / sc) / phi * (Pc / sc);
    const double wD = full ? w * D : w / sc * (Rc / sc);
    out.h_mubeta = (fold ? -om * wD : wD / om) / up;
    out.h_phiphi = (0.5 * ind1 - 1.5 * Ap * C1 - As * S2 * As) / phi / phi;
    double apD = Ap * D;
    apD = (std::fabs(apD) < 1e-290) ? Ap / phi * D : apD / phi; // Ap * D can underflow where phi is small
    out.h_phibeta = (fold ? -om * apD : apD / om) / up;
    out.h_betabeta = fold ? om * om * h : h / om / om;
    if (split && fold && y > 3) out.h_betabeta += om * om;
  }
  out.valid = finite_derivs(out, order);
  return out;
}

inline ObsDerivs derivs_orth(int y, const Kernel& kernel, int order, bool full = true,
                             VanishingFactor* last = nullptr) noexcept {
  return derivs_orth_real(static_cast<double>(y), kernel, order, full, last);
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

// Terms of the vanishing factor E of a last count that is not observed, bounded as E -> 0
inline FactorTerms last_factor_terms(const VanishingFactor& E, double kappa) noexcept {
  FactorTerms t{};
  for (int i = 0, k = 0; i < 3; ++i) {
    t.g[i] = t.d[i] = kappa * E.g[i];
    for (int j = i; j < 3; ++j, ++k) t.c[k] = kappa * E.h[k] - (kappa * E.g[i]) * (kappa * E.g[j]);
  }
  return t;
}

// Terms of mu / sqrt(phi), common to the counts y >= 1; pm = p / mu, q1 = Q / mu, q2 = Q / mu^2, `observed` if y >= 1.
// The Hessian of its logarithm is diagonal, so that only p Q l l', l the gradient, is left off the diagonal.
inline FactorTerms first_factor_terms(double phi, double pm, double q1, double q2, double p, double Q,
                                      bool observed) noexcept {
  const double lp = -0.5 / phi, s = observed ? -Q : p;
  // Finite, since Q g enters the join and Q can be 0
  const double g0 = std::min(pm, std::numeric_limits<double>::max());
  return {{g0, p * lp, 0.0}, {observed ? -q1 : pm, s * lp, 0.0},
          {observed ? (1.0 + p) * q2 : -pm * pm, p * q1 * lp, 0.0, (2.0 * s + p * Q) * lp * lp, 0.0, 0.0}};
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

// Sums over blocks of counts, all relative to exp(ref): mass, moments of the score relative to those of y, mean and
// variance of the counts, and the sums of the absolute values of the terms
struct ScoreTotals {
  struct Sizes { double u[3], h[6], x2; };
  double mass = 0.0, ref = -kInf, mean = 0.0, var = 0.0;
  ScoreMoments s{};
  Sizes size{};
};

// Sums of P and of its score terms over the counts from x on of a long support, in blocks of 2^m counts with the
// 16-point rule. With U and H the score and Hessian of a count without its common terms, the terms are P, P k^2, P dU
// and P (dU dU' + dH), dU = U - U(y) and dH = H - H(y). A block is accepted, and the rest of the support left out, only
// where a bound on the error of every sum is below 1e-20 times the sum of the absolute values of its terms.
//
// Error of a block: on the ellipse with foci at its ends and sum of semi-axes 30 half-lengths, which is inside the one
// that LawSum::error_bound_log uses for a block 8 times as long with the same center, a summand F has
// |error| <= 4 2^m 30^-31 / 29 sup |F|. |P| is bounded there by LawSum, and the score terms by bounds().
class ScoreSum : public ScoreTotals {
public:
  static constexpr double kLogBlock = -46.051701859880914; // log(1e-20)

  ScoreSum(const Kernel& kernel, const ObsDerivs& y, int order, double last) noexcept
    : k_(kernel), sum_(kernel, 0.0, 0), y_(y), order_(order), last_(last) {}

  // Adds blocks from the count x on and returns the next count, or -1 when the rest is negligible. The other sums at x
  // are mass0 exp(ref0), with mean difference d0 of the score. Stops before a count that needs to be added singly, at
  // an interrupt and at the work limit.
  double run(double x, double ref0, double mass0, const double (&d0)[3]) noexcept {
    for (int i = 0; i < 3; ++i) shift_[i] = std::max(shift_[i], std::fabs(d0[i]));
    const double lmass0 = ref0 + std::log(mass0);
    while (x < last_ && k_.be > 0.0) { // no bounds at be = 0
      int m = std::min(std::ilogb(x / 16.0), std::ilogb(last_ - x)); // the last count is added apart
      if (m_ > 0) m = std::min(m, m_ + 1);
      for (;; --m) {
        if (m < 5 || exhausted() || detail::interrupted(16u)) return x;
        ++tried_;
        if (block(x, m, lmass0)) break;
      }
      m_ = m;
      x += std::ldexp(1.0, m);
      if (rest_negligible(x - 1.0, lmass0)) return -1.0;
    }
    return x;
  }

  bool exhausted() const noexcept { return tried_ >= kMaxBlocks; }

private:
  const Kernel& k_;
  LawSum sum_;
  const ObsDerivs& y_;
  int order_, m_ = 0, tried_ = 0;
  double last_, shift_[3] = {0.0, 0.0, 0.0};

  // Bounds of |U|, |H| and |x|^2 for complex x with xl <= Re x <= xr and |Im x| <= eta; infinite where there is none.
  // With z = A / be and N = z + x, S = sum of 1 / f_j continues to sum_{k >= 0} (x - 1) / {(z + 1 + k) (N + k)} / be,
  // and |z + 1 + k| >= Re(z + 1) + k, so |S(x)| <= q S(Re x), q = |x - 1| / (Re x - 1), for Re(z + 1) > 0. The same
  // holds for T = sum of 1 / f_j^2. Both increase with the number of factors and decrease with A. The other terms are
  // bounded by the triangle inequality.
  Sizes bounds(double xl, double xr, double eta) const noexcept {
    Sizes B;
    B.x2 = kInf;
    std::fill(B.u, B.u + 3, kInf);
    std::fill(B.h, B.h + 6, kInf);
    const double be = k_.be, om = k_.om, w = k_.w, phi = k_.phi;
    const double Al = k_.point(xl).A, Ar = k_.point(xr).A, E = (k_.b < 0.0) ? k_.near(DD{xr, 0.0}, 1) : Al + be;
    if (!(xl > 2.0 && be > 0.0 && E > 0.0)) return B;
    const double z = E / be - 1.0, q = std::hypot(1.0, eta / (xl - 1.0));
    const double S = q * (1.0 / E + (detail::digamma_cpp(z + xr) - detail::digamma_cpp(z + 2.0)) / be);
    const double T = q * (1.0 / E / E + (detail::trigamma_cpp(z + 2.0) - detail::trigamma_cpp(z + xr)) / be / be);
    const double X = xr + eta;
    B.x2 = X * X;
    const double r = std::max(std::fabs(xl - k_.mu), std::fabs(xr - k_.mu)) + eta;
    const double A = std::max(std::fabs(Al), std::fabs(Ar)) + std::fabs(k_.b) * eta;
    // psi(be), its derivatives and C >= |psi + S|
    const double p0 = std::fabs(k_.psif), p1 = (1.0 / om + p0) / be, p2 = (1.0 / om / om + 2.0 * p1) / be, C = p0 + S;
    const double a1[3] = {w, 0.5 * w * r / phi, X + 0.5 * w * r / om}; // dA
    const double a2[6] = {0.0, 0.5 * w / phi, 0.5 * w / om, 0.75 * w * r / phi / phi, 0.25 * w * r / phi / om,
                          0.25 * w * r / om / om};
    // Sums of j / f_j, j / f_j^2 and j^2 / f_j^2
    const double G = (X + A * S) / be, G1 = (S + A * T) / be, G2 = (X + 2.0 * A * S + A * A * T) / be / be;
    for (int i = 0, k = 0; i < 3; ++i) {
      B.u[i] = a1[i] * C + ((i == 2) ? A * p1 + G + 0.5 / om : 0.0);
      for (int j = i; j < 3; ++j, ++k) {
        B.h[k] = a2[k] * C + a1[i] * a1[j] * T + ((j == 2) ? a1[i] * (p1 + G1) : 0.0)
          + ((i == 2) ? a1[j] * (p1 + G1) + A * p2 + G2 + 0.5 / om / om : 0.0);
      }
    }
    if (k_.bi < 0.0) { // d be / d beta = -om^2 and d^2 be / d beta^2 = -2 om^3
      const double o2 = om * om;
      B.h[5] = o2 * (o2 * B.h[5] + 2.0 * om * B.u[2]);
      B.h[2] *= o2; B.h[4] *= o2; B.u[2] *= o2;
    }
    return B;
  }

  // TRUE if exp(le) times the bounds B, both for the summands with P left out, is negligible in every sum. `lm` is the
  // logarithm of a mass that the sums contain.
  bool negligible(double le, const Sizes& B, double lm) const noexcept {
    const double lref = std::max(ref + std::log(mass), lm);
    if (!(le <= kLogBlock + lref && le + std::log(B.x2) <= kLogBlock + ref + std::log(size.x2))) return false;
    const double g[3] = {y_.g_mu, y_.g_phi, y_.g_beta};
    const double h[6] = {y_.h_mumu, y_.h_muphi, y_.h_mubeta, y_.h_phiphi, y_.h_phibeta, y_.h_betabeta};
    double u[3];
    for (int i = 0; i < 3; ++i) {
      u[i] = B.u[i] + std::fabs(g[i]) + std::max(shift_[i], std::fabs(s.d[i]));
      if (!(le + std::log(u[i]) <= kLogBlock + ref + std::log(size.u[i]))) return false;
    }
    for (int i = 0, k = 0; order_ >= 2 && i < 3; ++i) {
      for (int j = i; j < 3; ++j, ++k) {
        const double H = u[i] * u[j] + B.h[k] + std::fabs(h[k]);
        if (!(le + std::log(H) <= kLogBlock + ref + std::log(size.h[k]))) return false;
      }
    }
    return true;
  }

  // Adds the block {x, ..., x + 2^m - 1}; FALSE, with the sums unchanged, if its error is not negligible
  bool block(double x, int m, double lmass0) noexcept {
    const double len = std::ldexp(1.0, m), H8 = 4.0 * len - 0.5; // half-length of the longer block
    const DD l8 = detail::dd_shift(DD{x, 0.0}, -3.5 * len);
    const double sup = sum_.error_bound_log(l8, m + 3) - std::log(4.0 / 3.0) - (m - 59) * kLn2;
    if (!(sup < kInf)) return false;
    const double xl = x - 3.5 * len - 1.125 * H8, xr = x - 3.5 * len + 3.125 * H8;
    if (!(xr < last_)) return false;
    const Sizes B = bounds(xl, xr, 1.875 * H8);
    const double le = std::log(4.0 / 29.0) + m * kLn2 - 31.0 * std::log(30.0) + sup;
    if (!(B.h[5] < kInf && B.h[0] < kInf)) return false;

    const ScoreTotals old = *this;
    const BlockRule& rule = block_rule(m);
    double lp[16], at[16], top = -kInf;
    ObsDerivs d[16];
    for (int i = 0; i < 16; ++i) {
      at[i] = x + (0.5 * (len - 1.0) + rule.x[i] * len);
      d[i] = derivs_orth_real(at[i], k_, order_, false);
      if (!d[i].valid) return false;
      lp[i] = d[i].ll;
      top = std::max(top, lp[i]);
    }
    // Moments of the block, then of the union, by the updates for disjoint sets
    double mb = 0.0, eb = 0.0, vb = 0.0;
    ScoreMoments sb{};
    Sizes ab{};
    for (int i = 0; i < 16; ++i) {
      const double p = rule.w[i] * len * std::exp(lp[i] - top);
      const ScoreMoments si = single_count(d[i], y_);
      for (int j = 0, k = 0; j < 3; ++j) {
        ab.u[j] += p * std::fabs(si.d[j]);
        for (int n = j; n < 3; ++n, ++k) ab.h[k] += p * (std::fabs(si.d[j] * si.d[n]) + std::fabs(si.c[k]));
      }
      ab.x2 += p * at[i] * at[i];
      merge(sb, mb, eb, vb, si, p, at[i], 0.0);
    }
    if (top > ref) rescale(top);
    const double f = std::exp(top - ref);
    for (int j = 0; j < 3; ++j) size.u[j] += f * ab.u[j];
    for (int k = 0; k < 6; ++k) size.h[k] += f * ab.h[k];
    size.x2 += f * ab.x2;
    merge(s, mass, mean, var, sb, f * mb, eb, vb);
    if (negligible(le, B, lmass0)) return true;
    static_cast<ScoreTotals&>(*this) = old;
    return false;
  }

  // TRUE if the counts after x are negligible, from P(k) <= P(x) e^{(k - x) lr}, summed over (x, 2 x], (2 x, 4 x], ...
  // with the bounds of the score terms on each, down to powers below e^-1600. These are smaller than the inverse fourth
  // power of any double, and the score terms grow at most as x^4 and as the inverse square of the smallest factor.
  bool rest_negligible(double x, double lmass0) const noexcept {
    if (!(x > k_.mu)) return false;
    const double lp = k_.logpmf(x);
    if (lp > kLogBlock + std::max(ref + std::log(mass), lmass0)) return false;
    const double lr = (k_.b >= 0.0) ? -k_.rate_d1(k_.point(x)) : sum_.log_majorant(DD{x, 0.0}, lp);
    if (!(lr < 0.0)) return false;
    const double lq = lp - std::log(-std::expm1(lr));
    double n = 0.0;
    for (double lo = x; (lo - x) * lr > -1600.0; lo *= 2.0) n += 1.0;
    for (double lo = x; (lo - x) * lr > -1600.0; lo *= 2.0) {
      if (!(2.0 * lo < last_)) return false;
      if (!negligible(lq + (lo - x) * lr + std::log(n), bounds(lo, 2.0 * lo, 0.0), lmass0)) return false;
    }
    return true;
  }

public:
  // Union of (s, m, e, v) with a disjoint set (t, p, et, vt)
  static void merge(ScoreMoments& s, double& m, double& e, double& v,
                    const ScoreMoments& t, double p, double et, double vt) noexcept {
    if (!(p > 0.0)) return;
    const double total = m + p, Q = m / total, P = p / total, de = et - e;
    v = Q * (v + P * de * de) + P * vt;
    e += P * de;
    double r[3];
    for (int i = 0; i < 3; ++i) r[i] = t.u[i] - s.u[i];
    for (int i = 0, k = 0; i < 3; ++i) {
      for (int j = i; j < 3; ++j, ++k) s.c[k] = Q * (s.c[k] + P * r[i] * r[j]) + P * t.c[k];
      s.u[i] += P * r[i];
      s.d[i] = Q * s.d[i] + P * t.d[i];
    }
    m = total;
  }

private:
  void rescale(double top) noexcept {
    const double f = std::exp(ref - top);
    mass *= f;
    for (double& a : size.u) a *= f;
    for (double& a : size.h) a *= f;
    size.x2 *= f;
    ref = top;
  }
};

// Truncated and normalized LKD: score U(y) - E[U] and Hessian H(y) - E[H] - Cov(U) on the support of the value, which
// leaves out a tied count. `valid` refers to the derivatives asked for; ll_trunc is the value whenever it is in range.
// t_used is -1 without truncation and kMaxCount for an end beyond the int range.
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
  // Counts above kMaxCount that are not negligible can only be added in blocks
  bool far = false;
  if (!blocks && law.xm > kMaxCount && law.xm < kInf) {
    const Law full(mu, phi, beta, true, t_cap);
    if (std::isnan(full.log_z)) law.log_z = full.log_z;
    far = !(full.log_upper(kMaxCount) <= -kLogNegl);
    if (far && order <= 0) law.log_z = std::numeric_limits<double>::quiet_NaN();
  }
  if (std::isnan(law.log_z)) {
    out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
    return out;
  }
  const double dy = static_cast<double>(y);
  if (dy > law.xm) return out;

  // For a sum over the support the terms common to the counts are left out of the derivatives at y as well
  const bool pass = !blocks && law.xm < kInf;
  const ObsDerivs d_y = (order >= 1) ? derivs_orth(y, law.k, order, !pass) : ObsDerivs{};
  // Derivatives out of the range of doubles: the value alone is returned, with valid = FALSE
  const auto value_only = [&]() noexcept {
    TruncEval v = eval_trunc_orth(y, mu, phi, beta, 0, t_cap);
    v.valid = false;
    return v;
  };
  if (order >= 1 && !d_y.valid) return value_only();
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
  double x_max = -1.0;
  // Moments of the score over the counts 1, 2, ... without log(mu / sqrt(phi)), and their mass relative to exp(lp1)
  ScoreMoments s1{};
  double lp1 = lp_max, m1 = 0.0;
  ScoreMoments s0{}; // count 0
  double ll_prev = lp_max, mean = 0.0, var = 0.0;

  const double x0 = first_count(out.t_used, mu, b, beta), last = std::min(law.xm, 0x1p53 - 1.0);
  ScoreSum tail(law.k, d_y, order, last); // the counts added in blocks
  bool closed = false;                    // TRUE once the counts left out are known to be negligible
  int singles = 0, wait = 0, back = 32; // single terms between attempts, doubled at each refusal
  double x = x0;
  for (; x <= last; x += 1.0) {
    // The vanishing factor E of the last count is left out here and joined below unless it is the observed one
    // Up to x = 3 it can be large against 1, and then its terms would cancel in the join
    const bool end = order >= 1 && x != y && x >= 2 && law.k.b < 0.0 && x == law.xm
      && (x > 3 || law.k.near(DD{x, 0.0}, 1) <= 1.0);
    VanishingFactor E{};
    const ObsDerivs d = (order >= 1 && x == y) ? d_y : derivs_orth_real(x, law.k, order, false, end ? &E : nullptr);
    const bool split = E.f > 0.0;
    // Every count of the support has positive probability, so only the loss of the range of doubles or an
    // interrupt ends the pass
    if (!d.valid) {
      if (order >= 1) return value_only();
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
    const double dx = x - mean;
    mean += q * dx;
    var = (1.0 - q) * (var + q * dx * dx);
    if (order <= 0) {
      if (tail_negligible(x, d.ll, ll_prev, lp_max, a, b, beta)) { closed = true; break; }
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
      const double lE = (law.k.b < 0.0) ? std::log(law.k.K * law.k.near(DD{x, 0.0}, 1)) : 0.0;
      // Above kMaxCount the ratio of two terms can be close to 1, and the rounding error of its logarithm is added
      const double err = (x > kMaxCount)
        ? 1e-14 * (1.0 + std::fabs(d.ll) + std::fabs(ll_prev) + std::log1p(x)) : 0.0;
      if (tail_negligible(x, d.ll, ll_prev - err, lp1 + std::min(lE, 0.0), a, b, beta)) { closed = true; break; }
    }
    if (++singles > kMaxTerms || detail::interrupted(1u)) {
      out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
      return out;
    }
    ll_prev = d.ll;
    if (singles > kSingleTerms && --wait < 0) {
      const double next = tail.run(x + 1.0, lp1, m1, s1.d);
      if (next < 0.0) { closed = true; break; }
      if (next > x + 1.0) {
        x = next - 1.0;
        ll_prev = law.k.logpmf(x);
        back = 32;
      } else if (far && (!(tail.mass > 0.0) || tail.exhausted() || singles > 2 * kSingleTerms)) {
        break; // the counts above kMaxCount are out of reach of single terms
      }
      wait = back;
      back = std::min(2 * back, 4096);
    }
  }
  if (x > law.xm) closed = true; // no count is left
  if (!closed) {
    out.ll_trunc = std::numeric_limits<double>::quiet_NaN();
    return out;
  }
  if (tail.mass > 0.0) {
    // Union with the blocks; no count in them has half of the mass
    if (tail.ref > lp_max) {
      rest = (1.0 + rest) * std::exp(lp_max - tail.ref) - 1.0;
      lp_max = tail.ref;
      x_max = -1.0;
    }
    if (tail.ref > lp1) {
      m1 *= std::exp(lp1 - tail.ref);
      lp1 = tail.ref;
    }
    ScoreMoments none{};
    double m = 1.0 + rest;
    ScoreSum::merge(none, m, mean, var, none, tail.mass * std::exp(tail.ref - lp_max), tail.mean, tail.var);
    rest += tail.mass * std::exp(tail.ref - lp_max);
    double e = 0.0, v = 0.0;
    ScoreSum::merge(s1, m1, e, v, tail.s, tail.mass * std::exp(tail.ref - lp1), 0.0, 0.0);
  }

  law.log_z = lp_max + std::log1p(rest);
  if (x_max >= 0.0 && rest < 1.0) {
    law.top = x_max;
    law.lp_top = -std::log1p(rest);
  }
  out.valid = true;
  out.log_Kt = law.log_z;
  out.mu_t = mean;
  out.var_t = var;
  out.ll_trunc = law.normalized(dy, ll_y);
  if (order <= 0) return out;
  // Counts y >= 1 have the common factor mu / sqrt(phi), which vanishes with mu; P(0) is absent when x0 > 0
  const double z = 1.0 + rest, lq = (x0 == 0) ? law.k.lp0 - lp_max : -kInf, Q = std::exp(lq) / z;
  const double la = law.k.la + std::log(law.k.K), lmu = std::log(mu); // log(a); the kernel holds a / K
  const double p = std::exp(lp1 - lp_max) * m1 / z;
  // p / mu; where P(0) is the largest term mu can be so small that p underflows
  const double pm = (lp1 == lp_max) ? p / mu : w * std::exp(lp1 - la - lp_max) * m1 / z;
  // Q / mu^2 can be in range where Q underflows
  const double q1 = std::exp(lq - lmu) / z, q2 = std::exp(lq - 2.0 * lmu) / z;
  join_factor(s0, s1, first_factor_terms(phi, pm, q1, q2, p, Q, y >= 1), p, Q);
  out.g_mu = -s0.d[0]; out.g_phi = -s0.d[1]; out.g_beta = -s0.d[2];
  if (order >= 2) {
    out.h_mumu = -s0.c[0]; out.h_muphi = -s0.c[1]; out.h_mubeta = -s0.c[2];
    out.h_phiphi = -s0.c[3]; out.h_phibeta = -s0.c[4]; out.h_betabeta = -s0.c[5];
  }
  // P(y) is unchanged by beta -> -beta / (1 - beta), whose derivative at 0 is -1, so odd derivatives in beta vanish
  if (beta == 0.0) out.g_beta = out.h_mubeta = out.h_phibeta = 0.0;
  out.valid = finite_derivs(out, order);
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

// Galton-Watson branching sampler (book, Ch. 16) for every non-truncated LKD; beta < 0 uses the equivalent beta
template <typename URNG>
inline int rlkd_branching(double mu, double phi, double beta, URNG& rng) {
  const double tb = fold_beta_nonneg(beta); // tb in [0, 1)
  // 1 - tb, without the rounding of tb next to 1 for beta << 0
  const double omb = (beta < 0.0) ? 1.0 / (1.0 - beta) : 1.0 - beta;
  const double q = omb / phi; // can be subnormal or zero for beta << 0
  const double w = (q > 1e-290) ? std::sqrt(q) : std::sqrt(omb) / std::sqrt(phi);
  const double a = rounded_product(mu, w);
  const double b_tilde = std::max(0.0, omb - w);

  // Totals are accumulated in 64 bits; every generation adds at least 1, so the loops are bounded
  std::int64_t y, total;
  if (omb == 1.0) {
    // For tb <= 2^-53 a negative binomial is within 2^-52 of the Poisson law of the same mean in total variation.
    // GPD exact branching (Consul & Famoye, 2006, Sec. 16.4, p. 326)
    y = draw_poisson_rng(a, rng);
    total = y;
    while (y > 0 && b_tilde > 0.0 && total <= kMaxCount && !detail::interrupted(1)) {
      y = draw_poisson_rng(rounded_product(b_tilde, static_cast<double>(y)), rng);
      total += y;
    }
  } else {
    // Exact NB branching via PGF (12.3)-(12.4)
    y = draw_nbinom_rng(a / tb, tb, omb, rng);
    total = y;
    const double ratio = b_tilde / tb;
    while (y > 0 && ratio > 0.0 && total <= kMaxCount && !detail::interrupted(1)) {
      y = draw_nbinom_rng(rounded_product(ratio, static_cast<double>(y)), tb, omb, rng);
      total += y;
    }
  }
  return (y < 0 || total > kMaxCount) ? kNoDraw : static_cast<int>(total);
}

// TRUE when the total progeny of the branching process has the requested law: non-truncated, without t_cap. The slack
// 1e-12 covers phi computed as phi_min in other parameters, a change that no number of int draws can resolve.
inline bool branching_applies(double phi, double beta, bool truncate, int t_cap) noexcept {
  return phi >= phi_min_full(beta) - 1e-12 && !(truncate && t_cap > 0);
}

// Counts added one by one by the inversion sampler. A search on the distribution function costs ten to
// twenty sums of up to a few hundred terms; both ways return the same count.
constexpr int kSequentialDraw = 4096;

// Ch. 16 Thread-safe Inversion RNG (works for both non-truncated and truncated normalized LKD)
template <typename URNG>
inline int rlkd_inversion(double mu, double phi, double beta,
                          bool truncate, int t_cap, URNG& rng) {
  const double u = detail::draw_uniform_rng(rng);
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
  // All counts of a support that ends at t_lim were added, and u is above their sum by rounding only
  if (t_lim - from < kSequentialDraw && law.xm <= t_lim) return t_lim;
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
    return rlkd_branching(mu, phi, beta, rng);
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
