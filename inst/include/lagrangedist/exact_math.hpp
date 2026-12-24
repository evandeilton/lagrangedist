#ifndef LAGRANGEDIST_EXACT_MATH_HPP
#define LAGRANGEDIST_EXACT_MATH_HPP

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>

// The error-free transformations below rely on IEEE double arithmetic with rounding to nearest, no
// extended precision, a correctly rounded std::fma and no value-changing optimization.
#if defined(__FAST_MATH__)
#error "lagrangedist needs IEEE arithmetic: compile without -ffast-math"
#endif
// With extended intermediates (x87, FLT_EVAL_METHOD 2) or an indeterminate method, two_sum is not
// error-free: signs of the support test and the last digits of near-cancelling sums would be wrong.
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD != 0 && FLT_EVAL_METHOD != 1
#error "lagrangedist needs double evaluation: compile with SSE2 arithmetic (-msse2 -mfpmath=sse)"
#endif

namespace lagrangedist {
namespace detail {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kLogSqrt2Pi = 0.91893853320467274178; // log(2 pi) / 2
constexpr double kLn2 = 0.69314718055994530942;

// Unevaluated sum h + l with |l| <= ulp(h) / 2
struct DD { double h, l; };

// a + b = h + l exactly
inline DD two_sum(double a, double b) noexcept {
  const double s = a + b, t = s - a;
  return {s, (a - (s - t)) + (b - t)};
}
inline DD quick_two_sum(double a, double b) noexcept {
  const double s = a + b;
  return {s, b - (s - a)};
}
// a * b = h + l exactly. The volatile product cannot be contracted into a later addition, which would
// break the two_sum that receives it.
inline DD two_prod(double a, double b) noexcept {
  volatile double v = a * b;
  const double p = v;
  return {p, std::fma(a, b, -p)};
}
inline DD dd_add(DD a, DD b) noexcept {
  DD s = two_sum(a.h, b.h);
  const DD t = two_sum(a.l, b.l);
  s = quick_two_sum(s.h, s.l + t.h);
  return quick_two_sum(s.h, s.l + t.l);
}
inline DD dd_mul(DD a, DD b) noexcept {
  const DD p = two_prod(a.h, b.h);
  return quick_two_sum(p.h, p.l + (a.h * b.l + a.l * b.h));
}
inline DD dd_neg(DD a) noexcept { return {-a.h, -a.l}; }
// v + x, and the double nearest to v - x
inline DD dd_shift(DD v, double x) noexcept { return dd_add(v, DD{x, 0.0}); }
inline double dd_minus(DD v, double x) noexcept { const DD d = two_sum(v.h, -x); return d.h + (d.l + v.l); }
inline bool dd_less(DD a, DD b) noexcept { return a.h < b.h || (a.h == b.h && a.l < b.l); }

// Exact sum of doubles, stored as non-overlapping components of increasing magnitude. 512 components
// hold every product formed in this package (at most 396).
struct Expansion {
  int n = 0;
  double c[512];

  void add(double b) noexcept {
    int m = 0;
    for (int i = 0; i < n; ++i) {
      const DD s = two_sum(b, c[i]);
      b = s.h;
      if (s.l != 0.0) c[m++] = s.l;
    }
    if (b != 0.0 || m == 0) c[m++] = b;
    n = m;
  }
  void add(DD v) noexcept { add(v.l); add(v.h); }
  // Adds s * x * y, s = +1 or -1
  void add_product(const Expansion& x, const Expansion& y, double s = 1.0) noexcept {
    for (int i = 0; i < x.n; ++i) {
      for (int j = 0; j < y.n; ++j) add(two_prod(s * x.c[i], y.c[j]));
    }
  }
  // Sum rounded once; the largest component dominates, so the sign is exact
  double value() const noexcept {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += c[i];
    return s;
  }
};

// Remainder of Stirling's formula, log Gamma(x + 1) - (x + 1/2) log(x) + x - log(2 pi) / 2, x > 0.
// The asymptotic series has an error below 3e-17 for x >= 10.
inline double stirling_rem(double x) noexcept {
  // Polynomials in (x - c) / h on 13 intervals [c - h, c + h) of [1, 10), from the Chebyshev series of s;
  // the omitted terms are below 1e-16 relative
  static const double q[13][13] = {
    {0.072423885384048016, -0.0077289068134741942, 0.00081392834143813903, -8.492275382741684e-5,
     8.8080842030755681e-6, -9.1057156337490555e-7, 9.4016903363946782e-8, -9.7097189468484202e-9,
     1.0040780920747606e-9, -1.0398515622437968e-10, 1.0799205046079089e-11, -1.1661470228212445e-12,
     1.2212687927721261e-13},
    {0.059659181325530695, -0.0052687187450804833, 0.00046039831609620299, -3.9906827217493644e-5,
     3.4388668199921618e-6, -2.9516781395426101e-7, 2.5275178784645337e-8, -2.1619195666798063e-9,
     1.8489611764982208e-10, -1.5818923794036208e-11, 1.3551650020812572e-12, -1.1914115714354961e-13,
     1.0259515894110669e-14},
    {0.050691040284118477, -0.00381553408324496, 0.00028476129085748114, -2.1106150996161014e-5,
     1.5559684655259498e-6, -1.1424923294677368e-7, 8.3654132932151212e-9, -6.1142660190595378e-10,
     4.4646482929093788e-11, -3.2587914991680779e-12, 2.3794318315292681e-13, -1.7693483024401203e-14,
     1.2957658253968776e-15},
    {0.044051874690374519, -0.0028877401807824995, 0.00018799182335758395, -1.2166778969416454e-5,
     7.8366142325138568e-7, -5.0284082028442178e-8, 3.217181582714969e-9, -2.0540542622701512e-10,
     1.3096037518662227e-11, -8.3422581430150396e-13, 5.3125843343850168e-14, -3.4287351832353483e-15,
     2.1867175030588045e-16},
    {0.036805303309148516, -0.0040403818425929554, 0.00044122743637188899, -4.7962443075082328e-5,
     5.1929837011709311e-6, -5.6038105630533448e-7, 6.0306180112968885e-8, -6.4758380830958419e-9,
     6.9422933785533671e-10, -7.4291398361699081e-11, 7.9471260703764543e-12, -8.826763428931722e-13,
     9.4638108977446497e-14},
    {0.030174082433684557, -0.0027204262212163766, 0.00024434973541338312, -2.1872606288919674e-5,
     1.9518879560707461e-6, -1.7371251946783979e-7, 1.5423564977913664e-8, -1.3666814390660694e-9,
     1.2089860801222865e-10, -1.0677542269734427e-11, 9.4219202240677053e-13, -8.5228567355620339e-14,
     7.5247209400179909e-15},
    {0.025562157964525794, -0.0019544828568283085, 0.00014902201596135328, -1.1332703763466521e-5,
     8.5974530931137154e-7, -6.5080840883668153e-8, 4.9167707077983796e-9, -3.7080618895108024e-10,
     2.792213884546262e-11, -2.0995179591572764e-12, 1.5770679226158771e-13, -1.2056010719671121e-14,
     9.0534163086881534e-16},
    {0.02217056544620611, -0.0014712795092974713, 9.7425952125964157e-5, -6.4381886505872956e-6,
     4.2463614080386483e-7, -2.7957193033192494e-8, 1.83761962820399e-9, -1.2060542894687203e-10,
     7.9048043296484289e-12, -5.174389747228927e-13, 3.3837002194159623e-14, -2.2417515354027857e-15,
     1.4649834161857293e-16},
    {0.018488450532673185, -0.0020476796528170095, 0.00022644034901209075, -2.5003507746045773e-5,
     2.7569708579477821e-6, -3.0358434256516634e-7, 3.3386951596911083e-8, -3.6674334431388817e-9,
     4.0241088396547011e-10, -4.4083287221857609e-11, 4.8271680147135199e-12, -5.4959807123103958e-13,
     6.0269810410513965e-14},
    {0.015134973221917379, -0.0013729263737915996, 0.00012440994395139084, -1.1262039050452877e-5,
     1.0184668638227314e-6, -9.2015361524216189e-8, 8.3056659095721517e-9, -7.4904553706121092e-10,
     6.7496311463280015e-11, -6.0756359271998026e-12, 5.4661249040916546e-13, -5.04722856263077e-14,
     4.5441047001436969e-15},
    {0.012810465242920227, -0.00098388478929078069, 7.5507797147146532e-5, -5.7904701772180082e-6,
     4.4372893293361163e-7, -3.397911118140987e-8, 2.6001956435772564e-9, -1.9884295763499243e-10,
     1.5196205251573585e-11, -1.1604635181540513e-12, 8.8577223545326419e-14, -6.8876760860650165e-15,
     5.2592556899756072e-16},
    {0.011104559758206917, -0.0007394348147556509, 4.9209309310197189e-5, -3.273008093677901e-6,
     2.1757231169226937e-7, -1.4455125185327181e-8, 9.5985871809920502e-10, -6.3703921698306453e-11,
     4.225760104085923e-12, -2.8015338981773412e-13, 1.8565614499108338e-14, -1.2475770997462039e-15,
     8.2693241413035203e-17},
    {0.009255462182712733, -0.0010275438250538191, 0.00011403203837373242, -1.264967849019745e-5,
     1.4026854230680831e-6, -1.5547899975701753e-7, 1.7227277460113719e-8, -1.9080955967374758e-9,
     2.1126239042880136e-10, -2.3367463378696782e-11, 2.5850755491568381e-12, -2.9777802119799294e-13,
     3.3024261708018642e-14}};
  static const double at_int[10] = {0.0, 0.08106146679532726, 0.0413406959554093, 0.02767792568499834,
    0.020790672103765093, 0.016644691189821193, 0.013876128823070748, 0.01189670994589177,
    0.010411265261972096, 0.009255462182712733};
  if (x == kInf) return 0.0;
  if (x < 10.0) {
    const int i = static_cast<int>(x);
    if (i >= 1 && static_cast<double>(i) == x) return at_int[i];
  }
  double acc = 0.0;
  if (x < 1.0) {
    // s(x) = s(x + 1) + (x + 1/2) log(1 + 1/x) - 1, written so that 1/x cannot overflow
    acc = (x + 0.5) * ((x > 1e-300) ? std::log((1.0 + x) / x) : -std::log(x)) - 1.0;
    x += 1.0;
  }
  if (x < 10.0) {
    const int e = (x < 2.0) ? 0 : (x < 4.0) ? 1 : (x < 8.0) ? 2 : 3;
    const int i = (e == 3) ? 12 : 4 * e + static_cast<int>((std::ldexp(x, -e) - 1.0) * 4.0);
    const double lo = (e == 3) ? 8.0 : std::ldexp(1.0 + 0.25 * (i - 4 * e), e);
    const double h = (e == 3) ? 1.0 : std::ldexp(0.125, e), v = (x - lo) / h - 1.0, v2 = v * v;
    const double* c = q[i];
    const double even = c[0] + v2 * (c[2] + v2 * (c[4] + v2 * (c[6] + v2 * (c[8] + v2 * (c[10] + v2 * c[12])))));
    const double odd = c[1] + v2 * (c[3] + v2 * (c[5] + v2 * (c[7] + v2 * (c[9] + v2 * c[11]))));
    return acc + (even + v * odd);
  }
  const double r = 1.0 / x, r2 = r * r;
  return r * (1.0 / 12.0 - r2 * (1.0 / 360.0 - r2 * (1.0 / 1260.0 - r2 * (1.0 / 1680.0
    - r2 * (1.0 / 1188.0 - r2 * (691.0 / 360360.0 - r2 / 156.0))))));
}

// atanh(v) / v - 1 = sum_{k >= 1} v^(2k) / (2k + 1) for |v| <= 1/4. With K terms the omitted part is below
// 3 v^(2K) / {(2K + 3)(1 - v^2)} of the value: at most 3e-19 for the last group and 2e-17 for the others.
// Even and odd powers are summed separately, which halves the dependency chain.
inline double atanh_series(double v) noexcept {
  const double x = v * v, y = x * x;
  if (x < 4e-4) return x * (1.0 / 3 + y * (1.0 / 7 + y / 11) + x * (1.0 / 5 + y / 9));
  if (x < 1e-2) {
    return x * (1.0 / 3 + y * (1.0 / 7 + y * (1.0 / 11 + y * (1.0 / 15 + y / 19)))
      + x * (1.0 / 5 + y * (1.0 / 9 + y * (1.0 / 13 + y / 17))));
  }
  double e = 1.0 / 31, o = 1.0 / 33;
  static const double inv[7][2] = {{1.0 / 3, 1.0 / 5}, {1.0 / 7, 1.0 / 9}, {1.0 / 11, 1.0 / 13},
    {1.0 / 15, 1.0 / 17}, {1.0 / 19, 1.0 / 21}, {1.0 / 23, 1.0 / 25}, {1.0 / 27, 1.0 / 29}};
  for (int k = 6; k >= 0; --k) {
    e = e * y + inv[k][0];
    o = o * y + inv[k][1];
  }
  return x * (e + x * o);
}

// Deviance term x log(x / m) - e, where e = x - m is supplied without cancellation
inline double deviance(double x, double m, double e) noexcept {
  if (x == 0.0) return m;
  const double v = e / (x + m);
  return (std::fabs(v) < 0.25) ? e * v + 2.0 * x * v * atanh_series(v) : x * std::log(x / m) - e;
}

} // namespace detail
} // namespace lagrangedist

#endif // LAGRANGEDIST_EXACT_MATH_HPP
