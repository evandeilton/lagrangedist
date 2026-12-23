#ifndef LAGRANGEDIST_MATH_UTILS_HPP
#define LAGRANGEDIST_MATH_UTILS_HPP

#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <algorithm>

namespace lagrangedist {
namespace detail {

// Thread-safe pure C++17 digamma(x) for x > 0 (exact to ~1e-15, zero Rmath calls)
inline double digamma_cpp(double x) noexcept {
  double result = 0.0;
  while (x < 10.0) {
    result -= 1.0 / x;
    x += 1.0;
  }
  const double inv_x = 1.0 / x;
  const double inv_x2 = inv_x * inv_x;
  // Asymptotic expansion: log(x) - 1/(2x) - sum B_{2k}/(2k x^{2k})
  result += std::log(x) - 0.5 * inv_x
    - inv_x2 * (1.0 / 12.0
    - inv_x2 * (1.0 / 120.0
    - inv_x2 * (1.0 / 252.0
    - inv_x2 * (1.0 / 240.0
    - inv_x2 * (5.0 / 660.0
    - inv_x2 * (691.0 / 32760.0
    - inv_x2 * (1.0 / 12.0)))))));
  return result;
}

// Thread-safe pure C++17 trigamma(x) for x > 0 (exact to ~1e-15, zero Rmath calls)
inline double trigamma_cpp(double x) noexcept {
  double result = 0.0;
  while (x < 10.0) {
    result += 1.0 / (x * x);
    x += 1.0;
  }
  const double inv_x = 1.0 / x;
  const double inv_x2 = inv_x * inv_x;
  // Asymptotic expansion: 1/x + 1/(2x^2) + sum B_{2k}/x^{2k+1}
  result += inv_x + 0.5 * inv_x2
    + inv_x * inv_x2 * (1.0 / 6.0
    - inv_x2 * (1.0 / 30.0
    - inv_x2 * (1.0 / 42.0
    - inv_x2 * (1.0 / 30.0
    - inv_x2 * (5.0 / 66.0
    - inv_x2 * (691.0 / 2730.0
    - inv_x2 * (7.0 / 6.0)))))));
  return result;
}

// Stable log(exp(a) + exp(b))
inline double log_sum_exp2(double a, double b) noexcept {
  if (a == -std::numeric_limits<double>::infinity()) return b;
  if (b == -std::numeric_limits<double>::infinity()) return a;
  if (a >= b) {
    return a + std::log1p(std::exp(b - a));
  }
  return b + std::log1p(std::exp(a - b));
}

// Stable log(1 - exp(x)) for x <= 0
inline double log1m_exp(double x) noexcept {
  return (x > -0.6931471805599453) ? std::log(-std::expm1(x)) : std::log1p(-std::exp(x));
}

// Compensated (Neumaier) sum of non-negative terms
struct CompensatedSum {
  double sum = 0.0, comp = 0.0;
  void add(double t) noexcept {
    const double s = sum + t;
    comp += (sum >= t) ? (sum - s) + t : (t - s) + sum;
    sum = s;
  }
  double value() const noexcept { return sum + comp; }
};

// log(sum of exp(lp)): the terms are scaled by the largest one, so that nothing underflows or
// overflows, and added with compensation
struct LogSum {
  double top = -std::numeric_limits<double>::infinity(); // largest log term
  CompensatedSum scaled;
  void add(double lp) noexcept {
    if (lp == -std::numeric_limits<double>::infinity()) return;
    if (lp <= top) {
      scaled.add(std::exp(lp - top));
      return;
    }
    const double f = std::exp(top - lp); // 0 for the first term; NaN is propagated
    scaled.sum *= f;
    scaled.comp *= f;
    scaled.add(1.0);
    top = lp;
  }
  double value() const noexcept {
    return (scaled.sum == 0.0) ? top : top + std::log(scaled.value());
  }
};

// Largest integer <= q, with the tolerance 1e-7 of the distribution functions of base R
inline double floor_quantile(double q) noexcept { return std::floor(q + 1e-7); }

// TRUE for a probability of exactly 0 or 1, whose quantile is an end of the support
inline bool is_end_prob(double p, bool log_p) noexcept {
  return log_p ? (p == 0.0 || std::isinf(p)) : (p == 0.0 || p == 1.0);
}

// Smallest integer v in [0, v_max] with cdf(v) at or past `target` (>= in the lower tail, <= in the
// upper one) for a monotone cdf, searched outward from x; its cdf value is stored in f_at. NaN if
// there is none or cdf is NaN.
template <typename Cdf>
inline double smallest_reaching(double x, double target, bool lower_tail, double v_max,
                                const Cdf& cdf, double& f_at) {
  const double nan_v = std::numeric_limits<double>::quiet_NaN();
  const auto reached = [&](double f) { return lower_tail ? f >= target : f <= target; };
  double lo = -1.0, hi = x; // cdf misses the target at lo and reaches it at hi
  double f = cdf(x);
  if (std::isnan(f)) return nan_v;
  if (reached(f)) {
    f_at = f;
    for (double step = 1.0; hi > 0.0; step *= 2.0) {
      const double v = std::max(0.0, hi - step);
      f = cdf(v);
      if (std::isnan(f)) return nan_v;
      if (!reached(f)) { lo = v; break; }
      hi = v;
      f_at = f;
    }
  } else {
    lo = x;
    for (double step = 1.0; ; step *= 2.0) {
      if (lo >= v_max) return nan_v;
      hi = std::min(v_max, lo + step);
      f = cdf(hi);
      if (std::isnan(f)) return nan_v;
      if (reached(f)) { f_at = f; break; }
      lo = hi;
    }
  }
  while (hi - lo > 1.0) {
    const double mid = std::floor(lo + 0.5 * (hi - lo));
    f = cdf(mid);
    if (std::isnan(f)) return nan_v;
    if (reached(f)) { hi = mid; f_at = f; }
    else lo = mid;
  }
  return hi;
}

// Quantile defined by the distribution function itself, on the requested scale, from a nearby
// candidate x: the smallest v whose cdf(v) reaches p within a relative tolerance of 64 epsilons.
// When a later v attains p exactly it is preferred, so that the quantile inverts cdf wherever cdf
// changes. A correct candidate costs two evaluations of cdf. With keep = true (x is known better than
// the rounding of cdf allows) x is replaced only by a v that attains p exactly.
template <typename Cdf>
inline double refine_quantile(double x, double p, bool lower_tail, bool log_p, double v_max,
                              bool keep, const Cdf& cdf) {
  if (!std::isfinite(x) || is_end_prob(p, log_p)) return x;
  double f = 0.0;
  if (keep) {
    const double v = smallest_reaching(x, p, lower_tail, v_max, cdf, f);
    return (!std::isnan(v) && f == p) ? v : x;
  }
  const double e = 64.0 * std::numeric_limits<double>::epsilon();
  // An upper-tail probability within rounding of 1 has no room for the tolerance
  double target = p;
  if (lower_tail) target = log_p ? p * (1.0 + e) : p * (1.0 - e);
  else if (log_p) target = p * (1.0 - e);
  else if (1.0 - p > 32.0 * e) target = p * (1.0 + e);
  const double v = smallest_reaching(x, target, lower_tail, v_max, cdf, f);
  if (std::isnan(v)) return x;
  if (v >= v_max || (lower_tail ? f >= p : f <= p)) return v;
  const double exact = smallest_reaching(v + 1.0, p, lower_tail, v_max, cdf, f);
  return (!std::isnan(exact) && f == p) ? exact : v;
}

// Non-integer test with the tolerance of the density functions of base R
inline bool is_nonint(double x) noexcept {
  return std::abs(x - std::nearbyint(x)) > 1e-9 * std::max(1.0, std::abs(x));
}

// Stable log(choose(n, k)) via std::lgamma
inline double log_choose(int n, int k) noexcept {
  if (k < 0 || k > n) return -std::numeric_limits<double>::infinity();
  if (k == 0 || k == n) return 0.0;
  return std::lgamma(static_cast<double>(n) + 1.0)
       - std::lgamma(static_cast<double>(k) + 1.0)
       - std::lgamma(static_cast<double>(n - k) + 1.0);
}

// Shared 3-branch anti-overflow rising-linear product evaluator:
//   s0  = sum_{j=1}^{k-1} log(A + j * step)
//   s10 = sum_{j=1}^{k-1} 1 / (A + j * step)
//   s11 = sum_{j=1}^{k-1} j / (A + j * step)
//   s20 = sum_{j=1}^{k-1} 1 / (A + j * step)^2
//   s21 = sum_{j=1}^{k-1} j / (A + j * step)^2
//   s22 = sum_{j=1}^{k-1} j^2 / (A + j * step)^2
struct LinearProdEval {
  bool valid;
  double s0;
  double s10, s11;
  double s20, s21, s22;
};

inline LinearProdEval eval_linear_prod(double A, double step, int k, int order) noexcept {
  LinearProdEval out{true, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (k <= 1) return out;

  const double dk = static_cast<double>(k);
  const double km1 = dk - 1.0;

  // Branch 1: Exact O(1) closed form when step == 0 (QBD-II / GPD)
  if (step == 0.0) {
    if (A <= 0.0) {
      out.valid = false;
      return out;
    }
    out.s0 = km1 * std::log(A);
    if (order >= 1) {
      const double inv_A = 1.0 / A;
      out.s10 = km1 * inv_A;
      out.s11 = 0.5 * dk * km1 * inv_A;
      if (order >= 2) {
        const double inv_A2 = inv_A * inv_A;
        out.s20 = km1 * inv_A2;
        out.s21 = 0.5 * dk * km1 * inv_A2;
        out.s22 = (km1 * dk * (2.0 * dk - 1.0) / 6.0) * inv_A2;
      }
    }
    return out;
  }

  // Branch 2: Exact O(1) via lgamma / digamma / trigamma for step > 0, large k, well-conditioned z
  if (step > 0.0 && k > 32) {
    const double z = A / step;
    if (z > -0.999999 && z < 10.0 * dk) {
      const double inv_step = 1.0 / step;
      out.s0 = km1 * std::log(step) + std::lgamma(z + dk) - std::lgamma(z + 1.0);
      if (order >= 1) {
        out.s10 = (digamma_cpp(z + dk) - digamma_cpp(z + 1.0)) * inv_step;
        out.s11 = km1 * inv_step - z * out.s10;
        if (order >= 2) {
          const double inv_step2 = inv_step * inv_step;
          out.s20 = (trigamma_cpp(z + 1.0) - trigamma_cpp(z + dk)) * inv_step2;
          out.s21 = out.s10 * inv_step - z * out.s20;
          out.s22 = km1 * inv_step2 - 2.0 * z * out.s10 * inv_step + z * z * out.s20;
        }
      }
      return out;
    }
  }

  // Log-product in O(1) via Euler-Maclaurin. With every term >= 100 * |step| the truncation error is
  // below 1e-13, so the error is the rounding of s0 (about 1 ulp, e.g. 3.5e-9 for k = 1e6), whereas the
  // loop accumulates one rounding per factor. Up to k = 10000 the loop is cheap and as accurate.
  if (order == 0 && k > 10000) {
    const double u1 = A + step;
    const double un = A + km1 * step;
    if (std::min(u1, un) >= 100.0 * std::abs(step)) {
      const double len = km1 - 1.0;
      const double delta = step * len / u1;
      const double r1 = step / u1;
      const double rn = step / un;
      // log(un / u1) / delta: the direct log avoids the loss in 1 + delta when un << u1;
      // the limit at delta = 0 is 1 (delta underflows for a subnormal step)
      const double lr = (std::abs(delta) > 0.5) ? std::log(un / u1) : std::log1p(delta);
      const double slope = (delta == 0.0) ? 1.0 : lr / delta;
      out.s0 = len * (std::log(un) - 1.0 + slope)
        + 0.5 * (std::log(u1) + std::log(un))
        + (rn - r1) / 12.0 - (rn * rn * rn - r1 * r1 * r1) / 360.0;
      return out;
    }
  }

  // Branch 3: Direct native C++ loop (exact for negative step and near step == 0)
  double s0 = 0.0, s10 = 0.0, s11 = 0.0, s20 = 0.0, s21 = 0.0, s22 = 0.0;
  for (int j = 1; j < k; ++j) {
    const double dj = static_cast<double>(j);
    const double term = A + dj * step;
    if (term <= 0.0) {
      out.valid = false;
      return out;
    }
    s0 += std::log(term);
    if (order >= 1) {
      const double inv_t = 1.0 / term;
      s10 += inv_t;
      s11 += dj * inv_t;
      if (order >= 2) {
        const double inv_t2 = inv_t * inv_t;
        s20 += inv_t2;
        s21 += dj * inv_t2;
        s22 += dj * dj * inv_t2;
      }
    }
  }
  out.s0 = s0;
  out.s10 = s10;
  out.s11 = s11;
  out.s20 = s20;
  out.s21 = s21;
  out.s22 = s22;
  return out;
}

// SplitMix64 seed mixer for deterministic per-thread std::mt19937_64 seeding
inline uint64_t splitmix64(uint64_t& x) noexcept {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Thread-safe Poisson(lam) draw; -1 when the draw is certain to exceed the int range
// (lam > 4e9 is more than 4e4 standard deviations above INT_MAX) or lam is NaN
template <typename URNG>
inline std::int64_t draw_poisson_rng(double lam, URNG& rng) {
  if (!(lam <= 4e9)) return -1;
  std::poisson_distribution<std::int64_t> pois(lam);
  return pois(rng);
}

// Thread-safe Negative Binomial(size = r_nb > 0, prob = p_nb in (0, 1)) via Gamma-Poisson mixture;
// -1 when the draw exceeds the int range
template <typename URNG>
inline std::int64_t draw_nbinom_rng(double r_nb, double p_nb, URNG& rng) {
  if (r_nb <= 0.0) return 0;
  if (!std::isfinite(r_nb)) return -1;
  std::gamma_distribution<double> gam(r_nb, (1.0 - p_nb) / p_nb);
  const double lam = gam(rng);
  if (lam <= 0.0) return 0;
  return draw_poisson_rng(lam, rng);
}

} // namespace detail
} // namespace lagrangedist

#endif // LAGRANGEDIST_MATH_UTILS_HPP
