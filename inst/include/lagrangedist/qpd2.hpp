#ifndef LAGRANGEDIST_QPD2_HPP
#define LAGRANGEDIST_QPD2_HPP

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
#include <algorithm>
#include <RcppArmadillo.h>
#include "exact_math.hpp"
#include "interrupt.hpp"
#include "lkd_kernel.hpp"
#include "math_utils.hpp"

namespace lagrangedist {
namespace qpd2 {

using detail::log1m_exp;
using detail::LogSum;
using detail::CompensatedSum;

struct QPD2Deriv {
  bool valid;
  double ll;
  double dp, ds, dr;
  double dpp, dps, dpr, dss, dsr, drr;
};

// Sign of x0 + x1 + k s + j r > 0 without rounding error for integers k and j. The rounded sum has an
// error of at most 4 units of 2^-53 of the sum of the absolute terms and decides alone beyond that.
inline bool positive_factor(double x0, double x1, double k, double s, double j, double r) noexcept {
  const double ks = k * s, jr = j * r, v = ((x0 + x1) + ks) + jr;
  if (std::fabs(v) > 0x1p-50 * ((x0 + x1) + std::fabs(ks) + std::fabs(jr))) return v > 0.0;
  detail::Expansion e;
  e.add(detail::two_prod(k, s));
  e.add(detail::two_prod(j, r));
  e.add(x1);
  e.add(x0);
  return e.value() > 0.0;
}

// All factors m + k s + (k - 1) r and m + n s + j r with m = x0 + x1 = min(p, q) are positive. They are
// linear in the indices, so the extreme indices decide.
inline bool positive_numerators(double x0, double x1, int n, double s, double r) noexcept {
  const double dn = static_cast<double>(n);
  return positive_factor(x0, x1, dn, s, 1.0, r) && positive_factor(x0, x1, dn, s, dn - 1.0, r)
    && positive_factor(x0, x1, 2.0, s, 1.0, r);
}

// Parameter space of the law with full support {0, ..., n}
inline bool check_qpd2_full_domain(int n, double p, double s, double r) noexcept {
  if (n < 1 || !std::isfinite(p) || !std::isfinite(s) || !std::isfinite(r)) return false;
  if (p <= 0.0 || p >= 1.0) return false;
  // Non-negative s and r are always admissible
  if (n == 1 || (s >= 0.0 && r >= 0.0)) return true;
  // min(p, q) < 1, so the denominators 1 + n s + j r are larger than the numerators at k = n
  return (p <= 0.5) ? positive_numerators(p, 0.0, n, s, r) : positive_numerators(1.0, -p, n, s, r);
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
  if (n >= 2 && !(s >= 0.0 && r >= 0.0) && !positive_numerators(0.0, 0.0, n, s, r)) return LawKind::invalid;
  return (p == 0.0) ? LawKind::at_zero : LawKind::at_n;
}

using detail::DD;

// x + k v
inline DD linear_factor(DD x, double k, DD v) noexcept { return detail::dd_add(x, detail::dd_mul(v, DD{k, 0.0})); }

// x + k s + j r with full relative accuracy for integers k and j. The double-double sum has an error of about
// 2^-103 of the sum T of the absolute terms, below 2^-60 of a value above 2^-40 T; smaller values are summed exactly.
inline double exact_factor(DD x, double k, double s, double j, double r) noexcept {
  const DD ks = detail::two_prod(k, s), jr = detail::two_prod(j, r);
  const double v = detail::dd_add(detail::dd_add(ks, jr), x).h;
  if (!(std::fabs(v) <= 0x1p-40 * (std::fabs(x.h) + std::fabs(ks.h) + std::fabs(jr.h)))) return v;
  detail::Expansion e;
  e.add(ks);
  e.add(jr);
  e.add(x);
  return e.value();
}

// x m / M for m <= M; the quotient comes first where the product overflows
inline double share(double x, double m, double M) noexcept {
  const double v = x * m;
  return (v < detail::kInf) ? v / M : x * (m / M);
}

// (1/r) D(A1, m) for m = A M1 / M and A1 - m = -r e, D(x, m) = x log(x/m) + m - x, without a division by r
// near A1 = m
inline double deviance_step(double A1, double A, double M1, double M, double e, double r) noexcept {
  const double m = share(A, M1, M), d = A1 + m, g = 2.0 * (e / d);
  double v = r * (e / d);
  if (std::fabs(g) < detail::kInf && std::fabs(v) < 0.25) return e * v - A1 * g * detail::atanh_series(v);
  if (!(std::fabs(g) < detail::kInf)) {
    // e / d overflows for a tiny d, while r / d is at most of order M and A1 / d <= 1
    v = (r / d) * e;
    if (std::fabs(v) < 0.25) return e * v - 2.0 * ((A1 / d) * e) * detail::atanh_series(v);
  }
  // m can underflow at y = 0 for a small p and a large M; its logarithm is then added by factors
  const double q = A1 / m;
  const double lq = (q < detail::kInf) ? std::log(q) : std::log(A1 / A) + std::log(M) - std::log(M1);
  // A subnormal product has lost digits; A1 / r is at most 4 |e| here
  const double w = A1 * lq;
  return ((std::fabs(w) < std::numeric_limits<double>::min()) ? A1 / r * lq : w / r) + e;
}

// D(x, m) for a count x and x - m = e, also where x / m overflows
inline double deviance_count(double x, double m, double e) noexcept {
  const double v = detail::deviance(x, m, e);
  return (v < detail::kInf) ? v : x * (std::log(x) - std::log(m)) - e;
}

// log(1 + v) / 2 for 1 + v = (X1 / c1)(X2 / c2) / X, where X1 / X and X2 have ordinary logarithms
inline double half_log(double v, double X1, double c1, double X2, double c2, double X) noexcept {
  // Below v = -1/2 the condition number |v / {(1 + v) log(1 + v)}| exceeds 1.44 and grows without bound;
  // the factors are then used directly
  if (v < -0.5) return 0.5 * std::log((X1 / c1) * (X2 / c2) / X);
  if (v < detail::kInf) return 0.5 * std::log1p(v);
  // An overflow of v means that 1 + v is far above 1
  return 0.5 * (std::log(X1 / X) + std::log(X2) - std::log(c1) - std::log(c2));
}

// a / (p q X), without the digits that a subnormal product loses
inline double over(double a, double p, double q, double X) noexcept {
  const double d = p * q * X;
  return (d >= std::numeric_limits<double>::min()) ? a / d : a / X / q / p;
}

// S(x / r) for r > 0. Below the smallest normal number x / r loses digits, and S is -log(2 pi x / r) / 2 up
// to 1e-304.
inline double stirling_ratio(double x, double r) noexcept {
  const double v = x / r;
  if (v >= std::numeric_limits<double>::min()) return detail::stirling_rem(v);
  return 0.5 * (std::log(r) - std::log(x)) - detail::kLogSqrt2Pi;
}

// S(z) + log(z) / 2 for 0 < z < 1, bounded, with S(z) = S(z + 1) + (z + 1/2) log(1 + 1/z) - 1
inline double stirling_bounded(double z) noexcept {
  return (z + 0.5) * std::log1p(z) - ((z > 0.0) ? z * std::log(z) : 0.0) - 1.0 + detail::stirling_rem(1.0 + z);
}

// log{prod_{j=0}^{N-1} (B2 + j r) / (B + j r)} for B - B2 = p1 and M2 = B2 + N r, M = B + N r:
// {log(B2/B) - log(M2/M)}/2 - E + {S(M2) - S(M)} - {S(B2) - S(B)}, E the deviances of the counts 0 and N
inline double log_end_product(double N, double p1, double B2, double B, double M2, double M, double r) noexcept {
  const double e = N * (p1 / M);
  const double E = e + deviance_count(N, share(N, M2, M), e)
    + deviance_step(p1, B, p1, M, -e, r) + deviance_step(B2, B, M2, M, e, r);
  const double hB = half_log(-(p1 / B), B2, 1.0, 1.0, 1.0, B);
  const double h = hB - half_log(-(p1 / M), M2, 1.0, 1.0, 1.0, M) - E;
  if (r == 0.0) return h;
  const double SM = stirling_ratio(M2, r) - stirling_ratio(M, r);
  // For B < r the logarithms log(B/r) in S(B2) and S(B) are taken out: their difference is 2 hB
  if (B < r) return h + hB + SM - (stirling_bounded(B2 / r) - stirling_bounded(B / r));
  return h + SM - (stirling_ratio(B2, r) - stirling_ratio(B, r));
}

// -sum_{i=0}^{N-1} log{1 - p1/(B + i r)}, B2 = B - p1 > 0, r > 0, with compensation: the terms can be nearly
// equal, and then the roundings of a plain sum have one sign. Long stretches use the 16-point rule on blocks of
// 2^e terms with the pole i = -B2/r at least 3 half-lengths from the center: as an integral of 1/(B + i r - u)
// over 0 < u < p1, the relative truncation error is at most 1.9e-24.
inline double end_sum(double p1, double B2, double B, double r, int N) noexcept {
  CompensatedSum sum;
  const double z = B2 / r, dN = static_cast<double>(N);
  for (int i = 0; i < N;) {
    const double len = std::min(dN - i, i + z - 0.5);
    if (len < 32.0) {
      sum.add(-std::log1p(-p1 / std::fma(static_cast<double>(i), r, B)));
      ++i;
      continue;
    }
    const int e = std::ilogb(len);
    const lkd::BlockRule& rule = lkd::block_rule(e);
    const double L = std::ldexp(1.0, e), mid = i + 0.5 * (L - 1.0);
    for (int k = 0; k < 16; ++k) sum.add(-rule.w[k] * L * std::log1p(-p1 / std::fma(mid + rule.x[k] * L, r, B)));
    i += 1 << e;
  }
  return sum.value();
}

// Log-PMF of the QPD-II for the equivalent parameters with r >= 0, (s, r) -> (s + r, -r) for r < 0.
// With A1 = p + y s, A2 = q + (n - y) s, A = 1 + n s, and M1, M2, M the same at t = s + r,
//   log P(y) = log{p q sqrt(n M A / (2 pi y (n - y) M1 M2 A1 A2))} - E(y)
//              + S(n) - S(y) - S(n - y) - G(s) + G(t),
// E a sum of deviance terms that vanishes at y = n p, S the remainder of Stirling's formula and
// G(x) = S((p + y x)/r) + S((q + (n - y) x)/r) - S((1 + n x)/r). Every term of -log P is nonnegative
// for s >= 0. The form is used for r = 0 and for A, A1, A2 >= r: below r the remainders contain logarithms
// that cancel. Elsewhere the products start at j = 1 with the factors B1 = A1 + r, B2 = A2 + r and B = A + r,
// which are positive in the parameter space:
//   log P(y) = log{p q sqrt(n B1 B2 M^5 / (2 pi y (n - y) (M1 M2 B)^3))} - E'(y)
//              + S(n) - S(y) - S(n - y) - S(B1/r) - S(B2/r) + S(B/r) + G(t),
// E' the same deviances with B1, B2, B in place of A1, A2, A. For B < r, with b = B/r, b1 = B1/r, b2 = B2/r,
//   log P(y) = log{p q b1 b2 / B} + log Gamma(1 + b) - log Gamma(1 + b1) - log Gamma(1 + b2)
//              + log{n r M / (y (n - y) M1 M2)}/2 - D(y, n M1/M) - D(n - y, n M2/M)
//              - (1 - b1) log(M1/M) - (1 - b2) log(M2/M) + S(n) - S(y) - S(n - y) + G(t),
// where the arguments b1 + b2 = 1 + b are below 2. At y = 0 and y = n the products always start at j = 1.
inline double qpd2_logpmf_scalar(int y, int n, double p, double s, double r,
                                 bool check_full_support = false) noexcept {
  if (n < 1 || !(p > 0.0 && p < 1.0)) return std::numeric_limits<double>::quiet_NaN();
  if (check_full_support && !check_qpd2_full_domain(n, p, s, r)) return std::numeric_limits<double>::quiet_NaN();
  if (y < 0 || y > n) return -std::numeric_limits<double>::infinity();
  if (n == 1) return (y == 0) ? std::log1p(-p) : std::log(p);
  // Sums are kept unevaluated, so that factors near the boundary of the parameter space keep their digits
  const double r0 = r;
  DD sd{s, 0.0}, td = detail::two_sum(s, r);
  if (r < 0.0) { std::swap(sd, td); r = -r; }
  const DD pd{p, 0.0}, qd = detail::two_sum(1.0, -p), one{1.0, 0.0};
  const double q = qd.h, s1 = sd.h, t1 = td.h;
  const double dn = static_cast<double>(n), dy = static_cast<double>(y), z = dn - dy;
  const DD Ad = linear_factor(one, dn, sd), A1d = linear_factor(pd, dy, sd), A2d = linear_factor(qd, z, sd);
  const double A = Ad.h, A1 = A1d.h, A2 = A2d.h, M = linear_factor(one, dn, td).h;
  const double M1 = linear_factor(pd, dy, td).h, M2 = linear_factor(qd, z, td).h;
  const bool ends = y == 0 || y == n;
  const bool shift = !(A > 0.0 && A1 > 0.0 && A2 > 0.0) || (r > 0.0 && (A < r || A1 < r || A2 < r));
  double B = A, B1 = A1, B2 = A2;
  if (shift || ends) {
    // In the parameters as supplied, r is added once for r >= 0 and k - 1 times for r < 0, k = n, y, n - y
    const bool up = r0 >= 0.0;
    B = exact_factor(one, dn, s, up ? 1.0 : dn - 1.0, r0);
    B1 = exact_factor(pd, dy, s, up ? 1.0 : dy - 1.0, r0);
    B2 = exact_factor(qd, z, s, up ? 1.0 : z - 1.0, r0);
    // Only outside the parameter space is a factor of the product not positive
    if (!(B > 0.0 && B1 > 0.0 && B2 > 0.0)) return std::isnan(B + B1 + B2) ? detail::kNaN : -detail::kInf;
  }

  if (ends) {
    // log P(0) = log(1 - p) + sum_{j=1}^{n-1} log{1 - p/(1 + n s + j r)}, whose terms have one sign; P(n) is
    // P(0) for 1 - p
    const double p1 = (y == 0) ? p : q, lc = (y == 0) ? std::log1p(-p) : std::log(p);
    const double v = lc + log_end_product(dn - 1.0, p1, (y == 0) ? B2 : B1, B, (y == 0) ? M2 : M1, M, r);
    // The closed form has an error of a few units of eps (1 + |log P|), at most 11 eps relative for
    // |log P| >= 0.1; the sum of the terms is used only for P > 0.9, where that would grow without bound.
    if (!(v > -0.1)) return v;
    if (r == 0.0) return lc + (dn - 1.0) * std::log1p(-p1 / A);
    return lc - end_sum(p1, (y == 0) ? B2 : B1, B, r, n - 1);
  }

  // (y - n p) / M with the product n p exact
  const DD g = detail::two_prod(dn, p);
  const double del = ((dy - g.h) - g.l) / M;
  const auto S = [r](double x) { return (r > 0.0) ? stirling_ratio(x, r) : 0.0; };
  const double E = deviance_count(dy, share(dn, M1, M), del) + deviance_count(z, share(dn, M2, M), -del);
  if (shift && B < r) {
    const double b = B / r, b1 = B1 / r, b2 = B2 / r;
    return std::log(p) + std::log(q) - std::log(B) + std::log(b1) + std::log(b2)
      + std::lgamma(1.0 + b) - std::lgamma(1.0 + b1) - std::lgamma(1.0 + b2)
      - 0.5 * (std::log(dy * (z / dn)) + std::log(M1 / M) + std::log(M2 / r)) - E
      - (1.0 - b1) * std::log(M1 / M) - (1.0 - b2) * std::log(M2 / M)
      - (detail::stirling_rem(dy) + detail::stirling_rem(z) - detail::stirling_rem(dn)) + (S(M1) + S(M2) - S(M));
  }
  if (shift) {
    // B1 - B M1/M = -r (del - M2/M), and the same with 1 and 2 exchanged for -del
    const double Eb = E + deviance_step(B1, B, M1, M, del - M2 / M, r) + deviance_step(B2, B, M2, M, -del - M1 / M, r);
    return std::log(p) + std::log(q) + 0.5 * (std::log(B1 / B) + std::log(B2 / B) - std::log(B) - std::log(M))
      - 1.5 * (std::log(M1 / M) + std::log(M2 / M)) - 0.5 * std::log(dy * (z / dn)) - detail::kLogSqrt2Pi - Eb
      - (detail::stirling_rem(dy) + detail::stirling_rem(z) - detail::stirling_rem(dn))
      - (S(B1) + S(B2) - S(B)) + (S(M1) + S(M2) - S(M));
  }
  const double Ea = E + deviance_step(A1, A, M1, M, del, r) + deviance_step(A2, A, M2, M, -del, r);
  const auto half = [&](double x, double X1, double X2, double X) {
    return half_log(over(x * (p * p * z + q * q * dy + dy * z * x), p, q, X), X1, p, X2, q, X);
  };
  return -(half(t1, M1, M2, M) + half(s1, A1, A2, A) + 0.5 * std::log(dy * (z / dn)) + detail::kLogSqrt2Pi + Ea
           + (detail::stirling_rem(dy) + detail::stirling_rem(z) - detail::stirling_rem(dn))
           + (S(A1) + S(A2) - S(A)) - (S(M1) + S(M2) - S(M)));
}

// Sums over j = 1, ..., m - 1 of 1/f, j/f, 1/f^2, j/f^2 and j^2/f^2 for the factors f = c + k s + j r > 0
struct FactorSums {
  double s10 = 0.0, s11 = 0.0, s20 = 0.0, s21 = 0.0, s22 = 0.0;
  // Adds weight times the terms of the factor f with index j
  void add(double f, double j, double weight, int order) noexcept {
    const double v = 1.0 / f, w = j * v;
    s10 += weight * v;
    s11 += weight * w;
    if (order < 2) return;
    s20 += weight * v * v;
    s21 += weight * v * w;
    s22 += weight * w * w;
  }
};

// The sums from the smallest factor B = f(1) for r >= 0 or B = f(m - 1) for r < 0, so that every factor
// B + i |r|, i = 0, ..., N - 1, N = m - 1, is a sum of positive terms with two roundings
inline FactorSums factor_sums(double B, double r, int m, int order) noexcept {
  FactorSums s;
  const int N = m - 1;
  if (N < 1) return s;
  const double h = std::fabs(r), dN = static_cast<double>(N);
  const bool up = r >= 0.0;
  const auto index = [up, dN](double i) { return up ? i + 1.0 : dN - i; };
  // Both O(1) forms cost about as much as 32 factors
  if (N > 32 && h > 0.0 && B <= h * dN) {
    // Sums over i >= 1 of 1/(z + i), i/(z + i) and their squares, z = B/h, through digamma and trigamma. For z <= N
    // the subtraction from N - 1 loses a factor of at most 8.9, the digamma difference about 35 log N roundoffs (first order).
    const double z = B / h;
    const double u0 = detail::digamma_cpp(z + dN) - detail::digamma_cpp(z + 1.0), u1 = (dN - 1.0) - z * u0;
    s.add(B, index(0.0), 1.0, order);
    s.s10 += u0 / h;
    s.s11 += (up ? u1 + u0 : dN * u0 - u1) / h;
    if (order < 2) return s;
    const double v0 = detail::trigamma_cpp(z + 1.0) - detail::trigamma_cpp(z + dN), v1 = u0 - z * v0;
    const double v2 = u1 - z * v1;
    // Divided by h twice, since h^2 can leave the range
    s.s20 += v0 / h / h;
    s.s21 += (up ? v1 + v0 : dN * v0 - v1) / h / h;
    s.s22 += (up ? v2 + 2.0 * v1 + v0 : dN * (dN * v0 - v1) - (dN * v1 - v2)) / h / h;
    return s;
  }
  int i = 0;
  // Blocks of 2^e factors by the 16-point rule. The pole of the terms is at least 3 half-lengths from the center
  // of a block: the relative truncation error is at most 1.9e-24 for the sum of 1/f and 2.2e-19 for all five sums.
  for (int e = 30; e >= 5 && N > 32; --e) {
    if (N - i < (1 << e)) continue;
    const lkd::BlockRule& rule = lkd::block_rule(e);
    const double len = std::ldexp(1.0, e), mid = i + 0.5 * (len - 1.0);
    for (int k = 0; k < 16; ++k) {
      const double x = mid + rule.x[k] * len;
      s.add(std::fma(x, h, B), index(x), rule.w[k] * len, order);
    }
    i += 1 << e;
  }
  for (; i < N; ++i) s.add(std::fma(static_cast<double>(i), h, B), index(i), 1.0, order);
  return s;
}

// The sums for the factors f - p1 minus those for f, divided by 2 p1 > 0, with f = B + i |r|, B2 = B - p1 > 0 and the
// indices of factor_sums: 1/(f - p1) - 1/f = p1 / {f (f - p1)}, so that every sum has terms of one sign. The blocks
// are those of end_sum: the terms are integrals over 0 < u < p1 with the pole i = -(B - u)/|r| of order at most 3.
// Terms above the largest double need p1 near 1/2 or more; the factor 2 keeps them finite if the derivative is.
inline FactorSums paired_sums(double B2, double B, double r, int m, int order) noexcept {
  FactorSums s;
  const double h = std::fabs(r), dN = static_cast<double>(m - 1), z = B2 / h; // z = Inf for r = 0
  const auto add = [&](double i, double weight) {
    const double j = (r >= 0.0) ? i + 1.0 : dN - i;
    const double u = 1.0 / std::fma(i, h, B2), v = 1.0 / std::fma(i, h, B), w = 0.5 * v;
    s.s10 += weight * (u * w);
    s.s11 += weight * (j * u * w);
    if (order < 2) return;
    s.s20 += weight * (u * w) * (u + v);
    s.s21 += weight * (j * u * w) * (u + v);
    s.s22 += weight * (j * u * w) * (j * u + j * v);
  };
  for (int i = 0; i < m - 1;) {
    const double len = std::min(dN - i, i + z - 0.5);
    if (len < 32.0) {
      add(static_cast<double>(i), 1.0);
      ++i;
      continue;
    }
    const int e = std::ilogb(len);
    const lkd::BlockRule& rule = lkd::block_rule(e);
    const double L = std::ldexp(1.0, e), mid = i + 0.5 * (L - 1.0);
    for (int k = 0; k < 16; ++k) add(mid + rule.x[k] * L, rule.w[k] * L);
    i += 1 << e;
  }
  return s;
}

// Log-PMF with its gradient and Hessian in (p, s, r). log P is the sum of log p (y >= 1), log(1 - p) (y < n), and
// the logarithms of the factors p + y s + j r (j < y) and 1 - p + (n - y) s + j r (j < n - y) minus those of
// 1 + n s + j r (j < n). Each sum of reciprocals has terms of one sign; only the three sums are subtracted. At y = 0
// and y = n the two that are left are nearly equal for P near 1, and their terms are subtracted in pairs.
// Requires n >= 1. `valid` means that the value and the derivatives were computed: a derivative above the largest
// double is Inf with its sign, never NaN, because in the parameter space the factors 1 + n s + j r exceed 1/2 and
// at most one of the other two sums can overflow.
inline QPD2Deriv qpd2_deriv_scalar(int y, int n, double p, double s, double r,
                                   int order, bool check_full_support = true) noexcept {
  QPD2Deriv out{};
  out.valid = false;
  out.ll = -std::numeric_limits<double>::infinity();

  if (n < 1 || y < 0 || y > n || !(p > 0.0 && p < 1.0)) return out;
  // Factors up to n s + n r are formed: beyond the range of doubles the sums cannot be trusted
  const double ns = static_cast<double>(n) * s, nr = static_cast<double>(n) * r;
  if (!std::isfinite(ns) || !std::isfinite(nr) || !std::isfinite(ns + nr)) return out;
  if (check_full_support && !check_qpd2_full_domain(n, p, s, r)) return out;

  const DD pd{p, 0.0}, qd = detail::two_sum(1.0, -p), one{1.0, 0.0};
  const double q = qd.h, dn = static_cast<double>(n), dy = static_cast<double>(y), z = dn - dy;

  const double ll = qpd2_logpmf_scalar(y, n, p, s, r, false);
  if (std::isnan(ll)) return out; // no derivative is reported without the value
  double dp = 0.0, ds = 0.0, dr = 0.0;
  double dpp = 0.0, dps = 0.0, dpr = 0.0, dss = 0.0, dsr = 0.0, drr = 0.0;

  if (order >= 1) {
    if (y >= 1) { dp += 1.0 / p; dpp -= 1.0 / p / p; }
    if (y < n) { dp -= 1.0 / q; dpp -= 1.0 / q / q; }
    const bool ends = y == 0 || y == n; // the derivatives in s and r alone are then added in pairs below
    // Adds sign times the derivatives of sum_j log(c + k s + j r), dc = dc/dp
    const auto add = [&](DD c, int m, double k, double dc, double sign) {
      if (m < 2) return true;
      const double B = exact_factor(c, k, s, (r >= 0.0) ? 1.0 : k - 1.0, r);
      if (!(B > 0.0)) return false;
      if (ends && dc == 0.0) return true;
      const FactorSums f = factor_sums(B, r, m, order);
      if (!ends) {
        ds += sign * k * f.s10;
        dr += sign * f.s11;
        if (order >= 2) {
          dss -= sign * k * k * f.s20;
          dsr -= sign * k * f.s21;
          drr -= sign * f.s22;
        }
        if (dc == 0.0) return true;
      }
      dp += dc * f.s10;
      if (order >= 2) {
        dpp -= f.s20;
        dps -= dc * k * f.s20;
        dpr -= dc * f.s21;
      }
      return true;
    };
    if (!add(pd, y, dy, 1.0, 1.0) || !add(qd, n - y, z, -1.0, 1.0) || !add(one, n, dn, 0.0, -1.0)) return out;
    if (ends && n >= 2) {
      const double j = (r >= 0.0) ? 1.0 : dn - 1.0, p2 = 2.0 * ((y == 0) ? p : q);
      const FactorSums f = paired_sums(exact_factor((y == 0) ? qd : pd, dn, s, j, r), exact_factor(one, dn, s, j, r),
                                       r, n, order);
      ds = p2 * dn * f.s10;
      dr = p2 * f.s11;
      if (order >= 2) {
        dss = -p2 * dn * dn * f.s20;
        dsr = -p2 * dn * f.s21;
        drr = -p2 * f.s22;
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

// Exact O(n) canonical 3x3 Fisher information matrix I_can (Theorem 5(b)). All entries are NaN if the gradient at
// some count is above the largest double, as for p < 5.6e-309.
inline arma::mat33 qpd2_canonical_fisher_scalar(int n, double p, double s, double r) noexcept {
  arma::mat33 I(arma::fill::zeros);
  // Outside the space, or with n s + n r beyond the range of doubles, no count has a derivative
  if (law_kind(n, p, s, r) != LawKind::regular) {
    I.fill(std::numeric_limits<double>::quiet_NaN());
    return I;
  }
  // 64 bits, since y ends at n + 1
  for (std::int64_t y = 0; y <= n; ++y) {
    QPD2Deriv d = qpd2_deriv_scalar(static_cast<int>(y), n, p, s, r, 1, false);
    if (!d.valid) continue;
    if (!std::isfinite(d.dp) || !std::isfinite(d.ds) || !std::isfinite(d.dr)) {
      I.fill(std::numeric_limits<double>::quiet_NaN());
      return I;
    }
    double py = std::exp(d.ll);
    if (py < 1e-290) {
      // A probability that underflows can have products of order 1: its square root multiplies each factor
      const double h = std::exp(0.5 * d.ll);
      d.dp *= h; d.ds *= h; d.dr *= h;
      py = 1.0;
    }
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

// Upper bounds of sums of probabilities from an end of the support. In the notation of qpd2_logpmf_scalar, with
// r >= 0, S decreasing and M1/r, M2/r > 1, its first form gives, for 0 < y < n and A, A1, A2 > 0,
//   P(y) <= e^(1/6) pi^(-1/2) p q (1/A1 + 1/A2) exp{-E(y)} < p q (1/A1 + 1/A2) exp{-E(y)}.
// D(x, m) is convex in (x, m) and its arguments are linear in y, so E is convex, with minimum E(n p) = 0.
// From an end towards n p, E does not increase, and A1 and A2 are at least their smaller value at the two counts.
class TailBound {
public:
  TailBound(int n, double p, double s, double r) noexcept
    : n_(static_cast<double>(n)), p_(p), r_(std::fabs(r)), pd_{p, 0.0}, qd_(detail::two_sum(1.0, -p)),
      sd_{s, 0.0}, td_(detail::two_sum(s, r)) {
    if (r < 0.0) std::swap(sd_, td_);
  }

  // E(y), NaN where the first form does not apply
  double deviance(double y) const noexcept {
    const DD one{1.0, 0.0};
    const double z = n_ - y, A = linear_factor(one, n_, sd_).h, M = linear_factor(one, n_, td_).h;
    const double A1 = factor1(y), A2 = factor2(y);
    const double M1 = linear_factor(pd_, y, td_).h, M2 = linear_factor(qd_, z, td_).h;
    if (!(A > 0.0 && A1 > 0.0 && A2 > 0.0 && M1 > 0.0 && M2 > 0.0)) return detail::kNaN;
    const DD g = detail::two_prod(n_, p_);
    const double del = ((y - g.h) - g.l) / M;
    return deviance_count(y, share(n_, M1, M), del) + deviance_count(z, share(n_, M2, M), -del)
      + deviance_step(A1, A, M1, M, del, r_) + deviance_step(A2, A, M2, M, -del, r_);
  }

  // Logarithm of a bound of the sum over the counts from `end` = 1 or n - 1 to y, on the same side of n p;
  // Inf or NaN without a bound
  double log_sum(double end, double y) const noexcept {
    const double a1 = std::min(factor1(end), factor1(y)), a2 = std::min(factor2(end), factor2(y));
    if (!(a1 > 0.0 && a2 > 0.0)) return detail::kInf;
    return std::log(std::fabs(y - end) + 1.0) + std::log(p_ * qd_.h / a1 + p_ * qd_.h / a2) - deviance(y);
  }

private:
  double n_, p_, r_;
  DD pd_, qd_, sd_, td_;
  double factor1(double y) const noexcept { return linear_factor(pd_, y, sd_).h; }
  double factor2(double y) const noexcept { return linear_factor(qd_, n_ - y, sd_).h; }
};

// Distribution function of one parameter set. The side with probability at most 1/2 is summed from its
// far end, relative to its largest term, and the other side is its complement.
class Law {
public:
  LawKind kind = LawKind::invalid;

  Law() = default;
  Law(int n, double p, double s, double r) noexcept : kind(law_kind(n, p, s, r)), n_(n), p_(p), s_(s), r_(r) {}

  double cdf(double q_real, bool lower_tail, bool log_p) const {
    if (kind == LawKind::invalid || std::isnan(q_real)) return std::numeric_limits<double>::quiet_NaN();
    const double qf = detail::floor_quantile(q_real), dn = static_cast<double>(n_);
    const bool below = q_real < 0.0 || (kind == LawKind::at_n && qf < dn);
    const bool above = !below && (kind != LawKind::regular || qf >= dn);
    if (below || above) {
      const bool one = (above == lower_tail);
      return log_p ? (one ? 0.0 : -std::numeric_limits<double>::infinity()) : (one ? 1.0 : 0.0);
    }
    const int qi = static_cast<int>(qf);
    // The side away from the mean is tried first
    if (qf < dn * p_) {
      const double lo = lower_sum(qi);
      return combine(lo, (lo > -detail::kLn2) ? upper_sum(qi) : 0.0, lower_tail, log_p);
    }
    const double up = upper_sum(qi);
    return combine((up > -detail::kLn2) ? lower_sum(qi) : 0.0, up, lower_tail, log_p);
  }

  // Quantile inf{x in 0..n : F(x) >= p}, with F as computed by cdf on the same scale
  double quantile(double prob, bool lower_tail, bool log_p) {
    if (kind == LawKind::invalid || std::isnan(prob) || (log_p ? prob > 0.0 : (prob < 0.0 || prob > 1.0))) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double dn = static_cast<double>(n_);
    if (kind == LawKind::at_zero) return 0.0;
    if (kind == LawKind::at_n) return dn;
    if (detail::is_end_prob(prob, log_p)) {
      const bool zero = log_p ? prob < 0.0 : prob == 0.0;
      return (zero == lower_tail) ? 0.0 : dn;
    }
    keep_sums();
    // A comparison with prob is decided by the side with fewer counts unless the two are within 1e-10, far above
    // the rounding error of either side; cdf decides there, so that the result is the same as with cdf alone
    const double target = log_p ? std::exp(prob) : prob;
    const auto value = [&](double v) {
      const int q = static_cast<int>(v);
      const bool below = q < n_ / 2;
      const double ls = below ? lower_sum(q) : upper_sum(q);
      const bool direct = below == lower_tail;
      const double f = direct ? std::exp(ls) : -std::expm1(ls);
      if (!(std::fabs(f - target) > 1e-10)) return cdf(v, lower_tail, log_p);
      return !log_p ? f : direct ? ls : log1m_exp(ls);
    };
    return detail::quantile_by_bisection(prob, lower_tail, log_p, std::floor(dn * p_), std::ceil(std::sqrt(dn)),
      dn, value);
  }

  // From now on the partial sums are stored as far as they have been asked for; cdf is unchanged
  void keep_sums() noexcept { keep_ = true; }

private:
  static constexpr int kMaxTable = 1000000; // sums stored per run and side, about; results do not depend on it
  static constexpr int kPlain = 1024; // terms from the end that are always added

  // Sums over the counts from one end of the support, i = 0, 1, ... being the distance from it. A run starts at
  // `from` and gives the sums for i >= `first`. Run 0 has all terms. In the others the terms i = 1, ..., from - 1
  // are left out: they are below e^-75 of the sum by TailBound, less than the rounding error of the sum.
  struct Run {
    int from = 0, first = 0, stride = 1;
    LogSum start;                    // the term of the end itself if from > 0
    std::vector<double> terms, sums; // for stride 1: logarithms of the terms i = from, from + 1, ... and of the sums
    std::vector<LogSum> saved;       // state after each `stride` terms, or after the last one for stride 1
  };
  struct Side { std::vector<Run> runs; bool complete = false; };

  int n_ = 0;
  double p_ = 0.0, s_ = 0.0, r_ = 0.0;
  bool keep_ = false;
  mutable Side lower_, upper_; // storage only: the value of a sum does not depend on it

  double lower_sum(int q) const { return sum(lower_, true, q); }          // log P(Y <= q)
  double upper_sum(int q) const { return sum(upper_, false, n_ - 1 - q); } // log P(Y > q)
  int count(bool lower, int i) const noexcept { return lower ? i : n_ - i; }
  double term(bool lower, int i) const noexcept { return qpd2_logpmf_scalar(count(lower, i), n_, p_, s_, r_, false); }
  int mean_distance(bool lower) const noexcept { return static_cast<int>(static_cast<double>(n_) * (lower ? p_ : 1.0 - p_)); }

  // The same term, taken from a run of either side that has it
  double stored_term(bool lower, int i) const noexcept {
    for (const bool same : {false, true}) {
      const int j = same ? i : n_ - i;
      for (const Run& run : ((same == lower) ? lower_ : upper_).runs) {
        if (j >= run.from && j - run.from < static_cast<int>(run.sums.size())) return run.terms[j - run.from];
      }
    }
    return term(lower, i);
  }

  void add_run(Side& side, bool lower, int from, int first) const {
    Run run;
    run.from = from;
    run.first = first;
    // cdf sums up to about the mean and quantile up to n / 2, which can be far beyond the mean
    run.stride = std::max(0, std::max(mean_distance(lower), n_ / 2) - from) / kMaxTable + 1;
    if (from > 0) run.start.add(term(lower, 0));
    side.runs.push_back(std::move(run));
  }

  // The next run ends its use at E = 750, 3000, 12000, ...: the first one gives every probability above 1e-308
  void next_run(Side& side, bool lower) const {
    const TailBound bound(n_, p_, s_, r_);
    const auto y = [&](int i) { return static_cast<double>(count(lower, i)); };
    // Largest i in 1..hi for which a condition that holds towards the end is true, 0 if there is none
    const auto last = [](int hi, const auto& holds) {
      if (hi < 1 || !holds(1)) return 0;
      int lo = 1;
      for (++hi; hi - lo > 1;) {
        const int mid = lo + (hi - lo) / 2;
        (holds(mid) ? lo : hi) = mid;
      }
      return lo;
    };
    const double level = std::ldexp(750.0, 2 * (static_cast<int>(side.runs.size()) - 1));
    const int first = last(std::min(mean_distance(lower), n_ - 1), [&](int i) { return bound.deviance(y(i)) >= level; });
    const double limit = (first > kPlain) ? term(lower, first) - 75.0 : -detail::kInf;
    const int from = last(first - 1, [&](int i) { return bound.log_sum(y(1), y(i)) <= limit; });
    if (from > 0) add_run(side, lower, from + 1, first);
    else side.complete = true;
  }

  // Run that gives the sum up to the distance i; the choice depends only on the law and on i
  Run& run_for(Side& side, bool lower, int i) const {
    if (side.runs.empty()) add_run(side, lower, 0, 0);
    for (std::size_t k = 1; i >= kPlain; ++k) {
      if (k == side.runs.size() && !side.complete) next_run(side, lower);
      if (k == side.runs.size()) break;
      if (i >= side.runs[k].first) return side.runs[k];
    }
    return side.runs[0];
  }

  // Logarithm of the sum over the counts at distances 0, ..., i from an end, in this order; NaN if interrupted
  double sum(Side& side, bool lower, int i) const {
    LogSum acc;
    if (!keep_ && i < kPlain) {
      for (int j = 0; j <= i; ++j) acc.add(term(lower, j));
      return std::min(acc.value(), 0.0);
    }
    Run& run = run_for(side, lower, i);
    const int m = i - run.from + 1; // terms after the start
    const auto stop = [](int j) { return (j & 1023) == 1023 && detail::interrupted(1024); };
    acc = run.start;
    if (keep_ && run.stride == 1) {
      const int have = static_cast<int>(run.sums.size());
      if (m <= have) return run.sums[m - 1];
      if (have > 0) acc = run.saved[0];
      run.terms.resize(m);
      for (int j = have; j < m; ++j) {
        run.terms[j] = stored_term(lower, run.from + j);
        if (stop(j)) return detail::kNaN;
      }
      run.sums.resize(m);
      for (int j = have; j < m; ++j) {
        acc.add(run.terms[j]);
        run.sums[j] = std::min(acc.value(), 0.0);
      }
      run.saved.assign(1, acc);
      return run.sums[m - 1];
    }
    int j = 0;
    if (keep_) {
      j = std::min(m / run.stride, static_cast<int>(run.saved.size())) * run.stride;
      if (j > 0) acc = run.saved[j / run.stride - 1];
    }
    for (; j < m; ++j) {
      acc.add(term(lower, run.from + j));
      if (keep_ && (j + 1) % run.stride == 0) run.saved.push_back(acc);
      if (stop(j)) return detail::kNaN;
    }
    return std::min(acc.value(), 0.0);
  }
  static double combine(double lo, double up, bool lower_tail, bool log_p) noexcept {
    if (std::isnan(lo) || std::isnan(up)) return std::numeric_limits<double>::quiet_NaN();
    const bool use_lower = lo <= up;
    const double ls = use_lower ? lo : up;
    if (use_lower == lower_tail) return log_p ? ls : std::exp(ls);
    return log_p ? log1m_exp(ls) : -std::expm1(ls);
  }
};

// Law of one parameter set, kept while the parameters repeat; its partial sums are stored from the
// second use on
class LawCache {
public:
  Law& get(int n, double p, double s, double r) {
    if (used_ && n == n_ && p == p_ && s == s_ && r == r_) {
      law_.keep_sums();
    } else {
      law_ = Law(n, p, s, r);
      n_ = n; p_ = p; s_ = s; r_ = r;
      used_ = true;
    }
    return law_;
  }
private:
  bool used_ = false;
  int n_ = 0;
  double p_ = 0.0, s_ = 0.0, r_ = 0.0;
  Law law_;
};

inline double qpd2_cdf_scalar(double q_real, int n, double p, double s, double r,
                              bool lower_tail, bool log_p) {
  return Law(n, p, s, r).cdf(q_real, lower_tail, log_p);
}

inline double qpd2_quantile_scalar(double prob_in, int n, double p, double s, double r,
                                   bool lower_tail, bool log_p) {
  return Law(n, p, s, r).quantile(prob_in, lower_tail, log_p);
}

// Ch. 16 Sequential inversion RNG (takes uniform u in [0, 1)); -1 if a probability is NaN
inline int qpd2_rng_inversion_u(double u, int n, double p, double s, double r) noexcept {
  CompensatedSum cdf;
  for (int k = 0; k < n; ++k) {
    cdf.add(std::exp(qpd2_logpmf_scalar(k, n, p, s, r, false)));
    if ((k & 1023) == 1023 && detail::interrupted(1024)) return n;
    if (std::isnan(cdf.value())) return -1;
    if (u <= cdf.value()) return k;
  }
  return n;
}

// Ch. 16 Walker's Alias Table (O(n) setup, O(1) draw) for scalar parameter batches
struct AliasTable {
  int K;
  std::vector<double> prob;
  std::vector<int> alias;

  // FALSE if the table cannot be built: invalid parameters, n + 1 above the int range, a NaN probability or an interrupt
  bool build(int n, double p, double s, double r) {
    // The n + 1 entries are indexed by int
    if (n == std::numeric_limits<int>::max() || !check_qpd2_full_domain(n, p, s, r)) return false;
    K = n + 1;
    prob.assign(K, 0.0);
    alias.assign(K, 0);

    CompensatedSum sum_p;
    for (int k = 0; k < K; ++k) {
      if ((k & 1023) == 1023 && detail::interrupted(1024)) return false;
      prob[k] = std::exp(qpd2_logpmf_scalar(k, n, p, s, r, false));
      sum_p.add(prob[k]);
    }
    if (std::isnan(sum_p.value())) return false;
    const double factor = static_cast<double>(K) / sum_p.value();
    // An entry equal to 1 up to rounding is set to 1, since the pairing below depends on the side it falls on.
    // Each such step moves a probability by at most 2^-46, and the moves add up along the table.
    const double tie = std::min(static_cast<double>(K) * 0x1p-46, 0x1p-30);
    const auto snap = [tie](double v) { return (std::fabs(v - 1.0) <= tie) ? 1.0 : v; };
    // Two stacks in one array, as an index is in one of them at most: entries below 1 are idx[0], ..., idx[ns - 1],
    // the others idx[K - 1], ..., idx[nl], each with its top at the inner end
    std::vector<int> idx(K);
    int ns = 0, nl = K;
    const auto push = [&](int k) { (prob[k] < 1.0) ? idx[ns++] = k : idx[--nl] = k; };
    for (int k = 0; k < K; ++k) {
      prob[k] = snap(prob[k] * factor);
      push(k);
    }
    while (ns > 0 && nl < K) {
      const int l = idx[--ns], g = idx[nl++];
      alias[l] = g; // prob[l] keeps its value
      prob[g] = snap((prob[g] + prob[l]) - 1.0);
      push(g);
    }
    while (nl < K) prob[idx[nl++]] = 1.0;
    while (ns > 0) prob[idx[--ns]] = 1.0;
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
