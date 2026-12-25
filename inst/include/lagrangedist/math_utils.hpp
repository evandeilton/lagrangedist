#ifndef LAGRANGEDIST_MATH_UTILS_HPP
#define LAGRANGEDIST_MATH_UTILS_HPP

#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <algorithm>
#include <utility>
#include <vector>
#include "interrupt.hpp"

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

// Quantile inf{y in 0, 1, ..., v_max : F(y) >= p} for a distribution function evaluated by cdf(y) on the
// requested scale (upper tail: P(Y > y) <= p). The search visits points that depend on p only through
// earlier comparisons with it, so the result is non-decreasing in p even where F is flat or uneven in
// its last digits. Let y be the exact answer. If p is not attained at y and the largest value of F
// below p agrees with p within a relative 64 u, u = 2^-53, the difference is attributed to rounding and
// the first y with that value is returned; hence the quantile inverts cdf wherever cdf changes.
// `start` and `step` set the first bracket.
template <typename Cdf>
inline double quantile_by_bisection(double p, bool lower_tail, bool log_p, double start, double step,
                                    double v_max, const Cdf& cdf) {
  const double inf = std::numeric_limits<double>::infinity();
  const double nan_v = std::numeric_limits<double>::quiet_NaN();
  // Values of cdf already computed; the two searches visit almost the same points
  std::vector<std::pair<double, double>> seen;
  seen.reserve(64);
  const auto value = [&](double v) {
    for (const auto& s : seen) if (s.first == v) return s.second;
    const double f = cdf(v);
    seen.emplace_back(v, f);
    return f;
  };
  // Smallest visited y that reaches target; near = closest value on the other side of target
  const auto search = [&](double target, double& near, double& at) -> double {
    near = lower_tail ? -inf : inf;
    at = nan_v;
    bool bad = false;
    const auto reached = [&](double v) {
      if (v >= v_max) { at = nan_v; return true; }
      const double f = value(v);
      if (std::isnan(f)) { bad = true; return true; }
      if (lower_tail ? f >= target : f <= target) { at = f; return true; }
      near = lower_tail ? std::max(near, f) : std::min(near, f);
      return false;
    };
    double lo = -1.0, hi = start, d = step;
    if (reached(hi)) {
      while (hi > 0.0 && !bad) {
        const double v = std::max(0.0, hi - d), at_hi = at;
        if (!reached(v)) { lo = v; at = at_hi; break; }
        hi = v;
        d *= 2.0;
      }
    } else {
      lo = hi;
      for (;;) {
        hi = std::min(v_max, lo + d);
        if (reached(hi)) break;
        lo = hi;
        d *= 2.0;
      }
    }
    while (hi - lo > 1.0 && !bad) {
      // Geometric steps while the ends differ by orders of magnitude: a few dozen instead of up to 1000
      const double mid = std::floor((hi > 1024.0 * (lo + 2.0)) ? std::sqrt(lo + 2.0) * std::sqrt(hi)
                                                               : lo + 0.5 * (hi - lo)), at_hi = at;
      if (mid <= lo || mid >= hi) break; // consecutive counts are not representable
      if (reached(mid)) { hi = mid; }
      else { lo = mid; at = at_hi; }
    }
    return (bad || hi == inf) ? nan_v : hi;
  };
  double near, at, near2, at2;
  const double y = search(p, near, at);
  if (std::isnan(y) || at == p || near == (log_p ? 0.0 : 1.0)) return y;
  const double e = 32.0 * std::numeric_limits<double>::epsilon() * std::fabs(p);
  return (lower_tail ? near >= p - e : near <= p + e) ? search(near, near2, at2) : y;
}

// Standard normal quantile of the probability exp(lp) < 1 of the lower or upper tail, by the rational
// approximation 26.2.23 of Abramowitz and Stegun (absolute error below 4.5e-4). It only supplies starting
// points of integer searches; it is thread-safe, unlike the R API.
inline double normal_quantile_start(double lp, bool lower_tail) noexcept {
  const bool small = lp < -0.6931471805599453;
  const double t = std::sqrt(-2.0 * (small ? lp : log1m_exp(lp)));
  const double z = t - (2.515517 + t * (0.802853 + t * 0.010328))
    / (1.0 + t * (1.432788 + t * (0.189269 + t * 0.001308)));
  return (small == lower_tail) ? -z : z;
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
// -1 when the draw exceeds the int range. q_nb = 1 - p_nb is supplied, since the difference loses digits near p_nb = 1
template <typename URNG>
inline std::int64_t draw_nbinom_rng(double r_nb, double q_nb, double p_nb, URNG& rng) {
  if (r_nb <= 0.0) return 0;
  if (!std::isfinite(r_nb)) return -1;
  std::gamma_distribution<double> gam(r_nb, q_nb / p_nb);
  const double lam = gam(rng);
  if (lam <= 0.0) return 0;
  return draw_poisson_rng(lam, rng);
}

} // namespace detail
} // namespace lagrangedist

#endif // LAGRANGEDIST_MATH_UTILS_HPP
