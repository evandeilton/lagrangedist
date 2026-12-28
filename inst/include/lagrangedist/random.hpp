#ifndef LAGRANGEDIST_RANDOM_HPP
#define LAGRANGEDIST_RANDOM_HPP

#include <cmath>
#include <cstdint>
#include <limits>

namespace lagrangedist {
namespace detail {

// Random variates computed from the 64-bit outputs of the engine with +, -, *, / and sqrt only. IEEE 754 fixes the
// result of each of these operations, so that every draw is a function of the engine outputs and the arguments.

// a * b rounded to double. Where the processor has a fused multiply-add, the store keeps the compiler from
// joining the product to a later sum; SSE2 arithmetic has no such instruction.
inline double rounded_product(double a, double b) noexcept {
#if defined(__x86_64__) && defined(__SSE2_MATH__) && !defined(__FMA__) && !defined(__FMA4__)
  return a * b;
#else
  volatile double p = a * b;
  return p;
#endif
}

// Sum of c[i] x^i, i = 0, ..., N - 1, by Horner's rule
template <int N>
inline double horner(double x, const double (&c)[N]) noexcept {
  double s = c[N - 1];
  for (int i = N - 2; i >= 0; --i) s = c[i] + rounded_product(x, s);
  return s;
}

constexpr double kLn2Hi = 0x1.62e42feep-1; // 21 trailing zeros, so that a product with an exponent is exact
constexpr double kLn2Lo = 0x1.a39ef35793c76p-33;

// log(x) for finite x > 0: x = 2^e m with m in [1/sqrt(2), sqrt(2)), log(m) = 2 atanh((m - 1)/(m + 1))
inline double log_arith(double x) noexcept {
  static constexpr double c[] = {1.0 / 3, 1.0 / 5, 1.0 / 7, 1.0 / 9, 1.0 / 11, 1.0 / 13, 1.0 / 15, 1.0 / 17, 1.0 / 19, 1.0 / 21};
  int e;
  double m = std::frexp(x, &e);
  if (m < 0x1.6a09e667f3bcdp-1) { m *= 2.0; --e; }
  const double s = (m - 1.0) / (m + 1.0), z = rounded_product(s, s), de = static_cast<double>(e);
  const double tail = rounded_product(rounded_product(2.0 * s, z), horner(z, c));
  return rounded_product(de, kLn2Hi) + (2.0 * s + (tail + rounded_product(de, kLn2Lo)));
}

// exp(x) for x <= 0: x = k log(2) + r with |r| <= log(2)/2, and the Taylor series of exp(r)
inline double exp_arith(double x) noexcept {
  static constexpr double c[] = {1.0, 1.0, 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720, 1.0 / 5040, 1.0 / 40320,
    1.0 / 362880, 1.0 / 3628800, 1.0 / 39916800, 1.0 / 479001600, 1.0 / 6227020800.0};
  if (!(x > -746.0)) return 0.0;
  const double k = std::floor(rounded_product(x, 0x1.71547652b82fep+0) + 0.5);
  const double r = (x - rounded_product(k, kLn2Hi)) - rounded_product(k, kLn2Lo);
  return std::ldexp(horner(r, c), static_cast<int>(k));
}

// Uniform on the 2^53 - 1 points j 2^-53, 0 < j < 2^53: never 0 or 1. `URNG` returns 64 random bits.
template <typename URNG>
inline double draw_uniform_rng(URNG& rng) {
  static_assert(URNG::min() == 0 && URNG::max() == std::numeric_limits<std::uint64_t>::max(), "64-bit engine required");
  std::uint64_t j;
  do { j = static_cast<std::uint64_t>(rng()) >> 11; } while (j == 0);
  return static_cast<double>(j) * 0x1p-53;
}

// Standard normal by the polar method (Marsaglia and Bray, 1964)
template <typename URNG>
inline double draw_normal_rng(URNG& rng) {
  double x, s;
  do {
    x = 2.0 * draw_uniform_rng(rng) - 1.0;
    const double y = 2.0 * draw_uniform_rng(rng) - 1.0;
    s = rounded_product(x, x) + rounded_product(y, y);
  } while (s >= 1.0 || s == 0.0);
  return x * std::sqrt(-2.0 * log_arith(s) / s);
}

// log(1 + t) - t + t^2/2 - t^3/3 for t > -1, which is O(t^4); by its series for small t
inline double log1p_remainder(double t) noexcept {
  static constexpr double c[] = {-1.0 / 4, 1.0 / 5, -1.0 / 6, 1.0 / 7, -1.0 / 8, 1.0 / 9, -1.0 / 10, 1.0 / 11,
    -1.0 / 12, 1.0 / 13, -1.0 / 14, 1.0 / 15, -1.0 / 16, 1.0 / 17};
  if (std::fabs(t) < 0.0625) {
    const double t2 = rounded_product(t, t);
    return rounded_product(rounded_product(t2, t2), horner(t, c));
  }
  return log_arith(1.0 + t) - rounded_product(t, 1.0 - rounded_product(t, 0.5 - t / 3.0));
}

// Gamma(shape, 1), shape > 0 (Marsaglia and Tsang, 2000). With t = x/(3 sqrt(d)) the acceptance probability
// is exp{3 d (log(1 + t) - t + t^2/2 - t^3/3)}, free of the cancellation of the original form at large d.
template <typename URNG>
inline double draw_gamma_rng(double shape, URNG& rng) {
  const bool boost = shape < 1.0; // G(shape) = G(shape + 1) U^(1/shape)
  const double d = (boost ? shape + 1.0 : shape) - 1.0 / 3.0;
  const double root = 3.0 * std::sqrt(d);
  double v;
  for (;;) {
    const double x = draw_normal_rng(rng), t = x / root;
    if (t <= -1.0) continue;
    const double w = 1.0 + t, u = draw_uniform_rng(rng);
    v = rounded_product(rounded_product(w, w), w);
    const double x2 = rounded_product(x, x);
    if (u < 1.0 - rounded_product(0.0331, rounded_product(x2, x2))) break;
    if (u < exp_arith(rounded_product(3.0, rounded_product(d, log1p_remainder(t))))) break;
  }
  const double g = rounded_product(d, v);
  return boost ? rounded_product(g, exp_arith(log_arith(draw_uniform_rng(rng)) / shape)) : g;
}

// Poisson probability of k >= 0 at a mean lam >= 10, by the saddle-point form of Loader (2000):
// exp{-delta(k) - D(k, lam)} / sqrt(2 pi k), D = k log(k/lam) + lam - k
inline double poisson_pmf_arith(double k, double lam) noexcept {
  // delta(k) = log(k!) - log{sqrt(2 pi k) (k/e)^k}, k = 1, ..., 15
  static constexpr double small[] = {0x1.4c071bcda0a5bp-4, 0x1.52a9b923ea649p-5, 0x1.c579a268d80b3p-6, 0x1.54a2662fd78a9p-6,
    0x1.10b4e513fcbedp-6, 0x1.c6b167bebdf36p-7, 0x1.85d4d612e4a86p-7, 0x1.552805e7b3076p-7, 0x1.2f4871b12ab64p-7,
    0x1.10f9d4c0743a7p-7, 0x1.f0593088014f8p-8, 0x1.c7018733aa9c6p-8, 0x1.a40514700f36cp-8, 0x1.86076c002d4a7p-8,
    0x1.6c08f6f194a10p-8};
  static constexpr double c[] = {1.0 / 12, -1.0 / 360, 1.0 / 1260, -1.0 / 1680, 1.0 / 1188};
  static constexpr double a[] = {1.0 / 3, 1.0 / 5, 1.0 / 7, 1.0 / 9, 1.0 / 11, 1.0 / 13, 1.0 / 15, 1.0 / 17};
  if (k == 0.0) return exp_arith(-lam);
  const double delta = (k < 16.0) ? small[static_cast<int>(k) - 1] : horner(1.0 / k / k, c) / k;
  const double diff = k - lam, x = diff / (k + lam), x2 = rounded_product(x, x);
  // log(k/lam) = 2 atanh(x)
  const double dev = (std::fabs(x) < 0.1)
    ? rounded_product(diff, x) + 2.0 * rounded_product(rounded_product(k, x), rounded_product(x2, horner(x2, a)))
    : rounded_product(k, log_arith(k / lam)) - diff;
  return exp_arith(-delta - dev) / std::sqrt(rounded_product(0x1.921fb54442d18p+2, k));
}

// Transformed rejection for the Poisson law, lam >= 10, with the hat of Hoermann (1993) and centering 0.43. The hat is
// scaled by 1.01 and the squeeze lowered by 0.02: for every lam >= 10 the hat dominates the Poisson probabilities, the
// squeeze lies inside the acceptance region, and v > s implies rejection where s < 0.013.
struct PoissonHat {
  static constexpr double center = 0.43, s_accept = 0.07, s_reject = 0.013;
  double b, a, hat, squeeze;
  explicit PoissonHat(double lam) noexcept
    : b(0.931 + rounded_product(2.53, std::sqrt(lam))), a(-0.059 + rounded_product(0.02483, b)),
      hat(rounded_product(1.01, 1.1239 + 1.1328 / (b - 3.4))), squeeze(0.9077 - 3.6224 / (b - 2.0)) {}
};

// Poisson(lam) draw; -1 when the draw is certain to exceed the int range
// (lam > 4e9 is more than 4e4 standard deviations above INT_MAX) or lam is NaN
template <typename URNG>
inline std::int64_t draw_poisson_rng(double lam, URNG& rng) {
  if (!(lam <= 4e9)) return -1;
  if (lam <= 0.0) return 0;
  if (lam < 10.0) {
    // Sequential inversion; the terms left when the second condition stops it are below 2^-70
    double u = draw_uniform_rng(rng), p = exp_arith(-lam);
    std::int64_t k = 0;
    while (u > p && (p > 0x1p-75 || static_cast<double>(k) < lam)) {
      u -= p;
      ++k;
      p = rounded_product(p, lam) / static_cast<double>(k);
    }
    return k;
  }
  const PoissonHat h(lam);
  for (;;) {
    const double u = draw_uniform_rng(rng) - 0.5, v = draw_uniform_rng(rng);
    const double s = 0.5 - std::fabs(u);
    const double k = std::floor(rounded_product(2.0 * h.a / s + h.b, u) + lam + PoissonHat::center);
    if (s >= PoissonHat::s_accept && v <= h.squeeze) return static_cast<std::int64_t>(k);
    if (k < 0.0 || (s < PoissonHat::s_reject && v > s)) continue;
    const double slope = h.a / rounded_product(s, s) + h.b; // derivative of the transformation
    if (rounded_product(v, h.hat) <= rounded_product(slope, poisson_pmf_arith(k, lam))) return static_cast<std::int64_t>(k);
  }
}

// Negative Binomial(size = r_nb > 0, prob = p_nb in (0, 1)) as a gamma mixture of Poisson laws; -1 when the draw
// exceeds the int range. q_nb = 1 - p_nb is supplied, since the difference loses digits near p_nb = 1
template <typename URNG>
inline std::int64_t draw_nbinom_rng(double r_nb, double q_nb, double p_nb, URNG& rng) {
  if (r_nb <= 0.0) return 0;
  if (!std::isfinite(r_nb)) return -1;
  return draw_poisson_rng(rounded_product(draw_gamma_rng(r_nb, rng), q_nb / p_nb), rng);
}

} // namespace detail
} // namespace lagrangedist

#endif // LAGRANGEDIST_RANDOM_HPP
