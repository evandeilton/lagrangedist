#ifndef LAGRANGEDIST_LKD_KERNEL_HPP
#define LAGRANGEDIST_LKD_KERNEL_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <unordered_map>
#include <RcppArmadillo.h>
#include "exact_math.hpp"
#include "interrupt.hpp"
#include "math_utils.hpp"

namespace lagrangedist {
namespace lkd {

using detail::DD;
using detail::Expansion;
using detail::kInf;
using detail::kNaN;
using detail::kLogSqrt2Pi;
using detail::kLn2;

// Gaussian rule with 16 points for the counting measure on {0, ..., 2^m - 1}, exact for polynomials of
// degree 31. Nodes are stored as (x - (2^m - 1)/2) / 2^m and weights divided by 2^m.
struct BlockRule { double x[16], w[16]; };

inline BlockRule make_block_rule(int m) {
  // Eigen-decomposition of the centered Jacobi matrix of the discrete Chebyshev polynomials
  const double inv_n2 = std::ldexp(1.0, -2 * m);
  arma::mat J(16, 16, arma::fill::zeros), Q;
  arma::vec ev;
  for (int k = 1; k < 16; ++k) {
    const double k2 = static_cast<double>(k * k);
    J(k, k - 1) = J(k - 1, k) = std::sqrt(k2 * (1.0 - k2 * inv_n2) / (4.0 * (4.0 * k2 - 1.0)));
  }
  arma::eig_sym(ev, Q, J);
  BlockRule r;
  for (int i = 0; i < 16; ++i) {
    r.x[i] = ev[i];
    r.w[i] = Q(0, i) * Q(0, i);
  }
  return r;
}

struct BlockRules {
  BlockRule rule[31];
  BlockRules() { for (int m = 5; m <= 30; ++m) rule[m] = make_block_rule(m); }
};

// Rule for blocks of 2^m points, m >= 5; beyond m = 30 the scaled rule no longer changes in double
// precision (k^2 / 4^m < 2.1e-16)
inline const BlockRule& block_rule(int m) {
  static const BlockRules rules;
  return rules.rule[std::min(m, 30)];
}

// Mass function of the LKD for one (mu, phi, beta), stored in the equivalent parameters with
// 0 <= beta < 1: for beta < 0, (a, b, beta) is replaced by (a, b + beta, -beta) / (1 - beta), which
// leaves mu, phi and every probability unchanged. Notation: om = 1 - beta, w = sqrt(om / phi),
// a = mu w, b = om - w, A(y) = a + b y, M(y) = A(y) + beta y.
struct Kernel {
  double mu, phi, bi;     // parameters as supplied
  double abi;             // |bi|
  DD c, W, C;             // c = 1 - bi, W = sqrt(c / phi), C = K om
  double K;               // 1 - bi for bi < 0, else 1
  double be, om, w, a, b, th, la;
  double lbe;             // log(be), exact also where be rounds to 1
  double lp0, psif;       // log P(0) and psi(beta) in the stored parameters
  bool degenerate;        // point mass at 0

  // Values shared by the log-PMF and its derivatives at one point y >= 1
  struct Point { double y, A, M, d; };

  Kernel() = default;
  // With y >= 2 only the quantities that logpmf(y) needs are computed
  Kernel(double mu_, double phi_, double beta_, double y = 0.0) noexcept { make(mu_, phi_, beta_, y); }

  void make(double mu_, double phi_, double beta_, double y = 0.0) noexcept {
    mu = mu_; phi = phi_; bi = beta_;
    abi = std::fabs(bi);
    degenerate = (mu == 0.0 || phi == kInf);
    c = detail::two_sum(1.0, -bi);
    if (degenerate) {
      W = {0.0, 0.0}; C = {1.0, 0.0};
      K = om = 1.0;
      be = w = a = b = th = lp0 = 0.0;
      la = lbe = -kInf;
      psif = -1.0;
      return;
    }
    const double q = c.h / phi;
    // Outside, c / phi can be subnormal, zero or infinite
    W = {(q > 1e-290 && q < 1e290) ? std::sqrt(q) : std::sqrt(c.h) / std::sqrt(phi), 0.0};
    // N = phi c - 1 or phi - c has the sign of b
    if (bi >= 0.0) {
      K = 1.0; C = c; be = bi; om = c.h; w = W.h;
      const double N = excess(detail::two_prod(phi, c.h), phi * c.l, 1.0);
      b = (q < 1e290) ? c.h / (c.h + W.h) * (N / phi) : N * c.h / ((c.h + W.h) * phi);
    } else {
      K = c.h; C = {1.0, 0.0}; be = -bi / c.h; om = 1.0 / c.h; w = W.h / c.h;
      const double N = excess(DD{phi, 0.0}, -c.l, c.h);
      b = (q < 1e290) ? (N / phi) / (1.0 + W.h) / c.h : N / c.h / (phi * (1.0 + W.h));
    }
    if (b < 0.0 && q > 1e-290 && q < 1e290) {
      // One Newton step in double-double: W = sqrt(c / phi)
      const double wh = W.h;
      const DD r = detail::dd_add(c, detail::dd_neg(detail::dd_mul(detail::two_prod(wh, wh), DD{phi, 0.0})));
      W = detail::quick_two_sum(wh, (r.h + r.l) / (2.0 * phi * wh));
    }
    th = b + be;
    a = mu * w;
    if (y >= 2.0 && b >= 0.0 && a >= 1e-290) {
      la = lbe = psif = lp0 = kNaN; // not used by logpmf(y)
      return;
    }
    la = (a < 1e-290 || a == kInf) ? std::log(mu) + std::log(w) : std::log(a);
    lbe = (bi == 0.0) ? -kInf : (bi > 0.0) ? std::log(bi) : -std::log1p(1.0 / abi);
    const double ps = (bi == 0.0) ? -1.0 : std::log1p(-bi) / bi;
    lp0 = (mu * W.h < kInf) ? mu * W.h * ps : mu * (W.h * ps);
    psif = ps * K;
  }

  // (p.h + p.l + s) - t for |s| <= ulp(p.h). The difference p.h - t is exact when p.h is within a factor
  // 2 of t, so two roundings remain unless the leading parts cancel to the size of s; then the sum is exact.
  static double excess(DD p, double s, double t) noexcept {
    const double d = p.h - t;
    if (std::fabs(d) > 0x1p-40 * t) return d + (p.l + s);
    Expansion N;
    N.add(p.l); N.add(s); N.add(p.h); N.add(-t);
    return N.value();
  }

  // G = phi X^2 - c (y - mu)^2 with X = C y + sh |bi|, which has the sign of A(y) + sh beta for y > mu.
  // Returns G 2^e with an exact sign, or NaN if the scaling that keeps the products in range loses bits.
  // A tie at beta = 0 is resolved by the first-order term in |beta|, which would underflow: A(y) < 0,
  // A(y) + beta > 0 for y = 2 and < 0 for y >= 3.
  double g_sign(double y, int sh, int& e, bool& tie) const noexcept {
    const DD t = detail::two_sum(y, -mu);
    tie = false;
    e = 0;
    if (phi == 1.0 && abi > 0.0 && abi < 0x1p-300 && mu < 0x1p-300) return g_sign_small(y, sh, e);
    const bool tiny = abi > 0.0 && abi < 0x1p-800;
    // G is homogeneous of degree 2 in (y, mu, sh |bi|) and of degree 1 in (phi, c)
    const int top = std::ilogb(std::max(std::max(std::max(y, mu), 1.0), sh ? abi : 0.0));
    int sc = (top > 200) ? 199 - top : 0;
    // At most 2^400, and no square above 2^1002
    if (!tiny && abi > 0.0 && abi < 0x1p-100) sc = std::min(400, 500 - top);
    const int g = (c.h > 0x1p200) ? std::ilogb(c.h) - 199 : 0;
    const double f = std::ldexp(1.0, sc), yf = y * f, tl = t.l * f, bf = sh ? abi * f : 0.0;
    const double fg = std::ldexp(1.0, -g), ph = phi * fg;
    if (sc < 0 && (tl / f != t.l || (!tiny && sh && bf / f != abi))) return kNaN;
    if (g > 0 && (ph / fg != phi || c.l * fg / fg != c.l)) return kNaN;
    e = 2 * sc - g;
    Expansion X, T, X2, F, T2, Ce, G;
    T.add(tl);
    T.add(t.h * f);
    F.add(ph);
    if (tiny) {
      X2.add(detail::two_prod(yf, yf));
      G.add_product(X2, F);
      G.add_product(T, T, -1.0);
      const double g0 = G.value();
      if (g0 != 0.0) return g0;
      tie = true;
      return (sh == 1 && y == 2.0) ? 1.0 : -1.0;
    }
    X.add(detail::two_prod(C.l, yf));
    X.add(detail::two_prod(C.h, yf));
    if (sh) X.add(bf);
    X2.add_product(X, X);
    T2.add_product(T, T);
    Ce.add(DD{c.h * fg, c.l * fg});
    G.add_product(X2, F);
    G.add_product(T2, Ce, -1.0);
    return G.value();
  }

  // The same at phi = 1 for mu and t = |bi| below 2^-300, where the terms of order 0 cancel and those
  // of orders 1, 2 and 3 in (mu, t) decide in turn: a nonzero term is above 2^-159 relative to the
  // largest product of its order for y <= 2^53, and the next order is below 2^-190 of it. For larger y a
  // zero of order 1 needs t y near 2 mu, where a nonzero term is at least min(2^-106 t y, 2 t) y and
  // the next order is about 3 mu^2.
  double g_sign_small(double y, int sh, int& sc) const noexcept {
    int e = -std::ilogb(std::max(mu, abi));
    e += e % 2;
    const double u = std::ldexp(mu, e), t = std::ldexp(abi, e), s = (bi > 0.0) ? 1.0 : -1.0;
    Expansion Y, U, V, P, YV, D, G;
    Y.add(y); U.add(u); V.add(t); // first order: y {2 u - t (y - 2 sh)}
    const DD y2 = detail::two_sum(y, -2.0 * sh), y1 = detail::two_sum(y, -1.0 * sh);
    D.add(detail::two_prod(t, -y2.l));
    D.add(detail::two_prod(t, -y2.h));
    D.add(2.0 * u);
    G.add_product(Y, D);
    double g = G.value();
    sc = e;
    if (g != 0.0) return g;
    Expansion G2; // second order: t^2 (y - sh)^2 - 2 t y u - u^2, or sh t^2 + 2 t y u - u^2 for bi < 0
    if (bi > 0.0) P.add(detail::two_prod(t, y1.l));
    P.add(detail::two_prod(t, (bi > 0.0) ? y1.h : static_cast<double>(sh)));
    YV.add_product(Y, V);
    G2.add_product(P, P);
    G2.add_product(YV, U, -2.0 * s);
    G2.add_product(U, U, -1.0);
    g = G2.value();
    sc = 2 * e;
    if (g != 0.0) return g;
    sc = 3 * e; // third order: bi u^2
    return s * t * u * u;
  }

  // Exponent of max(y, mu), raised where W is so large that W (y - mu) would overflow after scaling
  int excess_exponent(double y) const noexcept {
    return std::ilogb(std::max(y, mu)) + ((W.h > 0x1p700) ? std::ilogb(W.h) - 700 : 0);
  }

  // A(y) (sh = 0) or A(y) + beta (sh = 1) with full relative accuracy and exact sign. The difference
  // X - W (y - mu) is formed in double-double (error below 2^-98 X); where it cancels below 2^-30 X it
  // is replaced by G / {phi (X + W (y - mu))}, whose numerator is exact. `lg` receives its logarithm.
  // Above 1e60, y, mu and |bi| are multiplied by a power of 2 to keep the products in range.
  double near(double y, int sh, double* lg = nullptr) const noexcept {
    const int sf = (y <= 1e60 && mu <= 1e60) ? 0 : 199 - excess_exponent(y);
    const double f = (sf == 0) ? 1.0 : std::ldexp(1.0, sf);
    DD X = detail::dd_mul(C, DD{y * f, 0.0});
    if (sh) X = detail::dd_add(X, DD{abi * f, 0.0});
    const DD t = detail::two_sum(y * f, -mu * f);
    const DD v = detail::dd_add(X, detail::dd_neg(detail::dd_mul(W, t)));
    double val;
    if (y > mu && std::fabs(v.h) < 0x1p-30 * X.h) {
      int e;
      bool tie;
      const double G = g_sign(y, sh, e, tie), D = X.h + W.h * t.h;
      double lval;
      if (tie && sh == 0) {
        val = -abi * y / (2.0 * K);
        lval = kNaN;
      } else if (tie && y > 2.0) {
        val = -abi * (y - 2.0) / (2.0 * K);
        lval = kNaN;
      } else if (tie) {
        val = bi * bi / (D * K);
        lval = 2.0 * std::log(abi) - std::log(D) - std::log(K);
      } else {
        const double den = phi * D * K, h = (den < kInf) ? G / den : G / D / phi / K;
        val = std::ldexp(h, sf - e);
        lval = (h > 0.0) ? std::log(h) + (sf - e) * kLn2 : kNaN;
      }
      // An underflow must not lose the sign
      if (val == 0.0 && G != 0.0) val = std::copysign(std::numeric_limits<double>::denorm_min(), G);
      if (lg) *lg = lval;
      return val;
    }
    val = v.h / K;
    if (lg) *lg = std::log(val) - sf * kLn2;
    return (sf == 0) ? val : std::ldexp(val, -sf);
  }

  Point point(double y) const noexcept {
    // For b >= 0 both terms are nonnegative and b has full relative accuracy
    const double A = (b >= 0.0) ? a + b * y : near(y, 0);
    return {y, A, A + be * y, w * detail::two_sum(y, -mu).h};
  }

  // Rate function J(y) = D(y, M) + D(A, M om) / beta, D(x, m) = x log(x/m) + m - x: convex, J(mu) = 0.
  // Both differences are multiples of d = w (y - mu), and the second term needs no division by beta.
  double rate(const Point& p) const noexcept {
    const double Mo = p.M * om, q = p.d / (p.A + Mo), v = be * q;
    const double d2 = (std::fabs(v) < 0.25) ? p.d * v - 2.0 * p.A * q * detail::atanh_series(v)
                                            : p.A * std::log(p.A / Mo) / be + p.d;
    return detail::deviance(p.y, p.M, p.d) + d2;
  }

  // J'(y) = log(y/M) + (b/beta) log{A / (M om)} without the cancellation of its linear parts
  double rate_d1(const Point& p) const noexcept {
    const double x = p.d / p.M, e = p.d / (p.M * om), t = be * e;
    if (std::fabs(x) < 0.25 && std::fabs(t) < 0.25) {
      const double v = x / (2.0 + x), v2 = -t / (2.0 - t);
      return x * (w / om) + (2.0 * v * detail::atanh_series(v) - x * v)
        - b * e / (2.0 - t) * (2.0 * detail::atanh_series(v2) + t);
    }
    const double l1 = (std::fabs(x) < 0.25) ? std::log1p(x) : std::log(p.y / p.M);
    const double l2 = (be == 0.0) ? -e : (std::fabs(t) < 0.25) ? std::log1p(-t) / be
                                                               : std::log(p.A / (p.M * om)) / be;
    return l1 + b * l2;
  }

  // J''(y) = a^2 / (y M A)
  double rate_d2(const Point& p) const noexcept { return (a / p.y) * (a / p.M) / p.A; }

  // log J''(y); the product form is used while it is a normal number
  double log_rate_d2(const Point& p) const noexcept {
    const double v = rate_d2(p);
    return (v > 1e-290 && v < 1e290) ? std::log(v) : 2.0 * la - std::log(p.y) - std::log(p.M) - std::log(p.A);
  }

  // log{(1 + th y/a)(1 + b y/a) y} / 2, three factors not below 1. Past 1e16 a leading 1 is below
  // rounding, and separate logarithms avoid the overflow of y/a.
  double log_factor(double y) const noexcept {
    const double q1 = th * y / a, q2 = b * y / a;
    const double la = (q1 < 1e16 && q2 < 1e16) ? 0.0 : (a < 1e-290) ? this->la : std::log(a);
    if (q1 < 1e16 && q2 < 1e16 && y < 1e100) return 0.5 * std::log((1.0 + q1) * (1.0 + q2) * y);
    const auto lg = [&](double x, double q) {
      return (x == 0.0) ? 0.0 : (q < 1e16) ? std::log1p(q) : std::log(x) + std::log(y) - la;
    };
    return 0.5 * (lg(th, q1) + lg(b, q2) + std::log(y));
  }

  // log P(y) for y = 0 or real y >= 1, -Inf where a factor of the product is not positive.
  // log P(y) = log{a / sqrt(2 pi y M A)} - J(y) - s(y) - s(A/beta) + s(M/beta), s = stirling_rem.
  // `pt` receives the point when y >= 1.
  double logpmf(double y, Point* pt = nullptr) const noexcept {
    if (degenerate) return (y == 0.0) ? 0.0 : -kInf;
    if (y == 0.0) return lp0;
    if (y == kInf) return -kInf;
    const Point p = point(y);
    if (pt) *pt = p;
    if (y == 1.0) return la + p.A * psif;
    if (b >= 0.0 || be == 0.0 || p.A >= be) {
      // A + beta >= A, so every factor is positive if A is
      if (b < 0.0 && !(p.A > 0.0)) return std::isnan(p.A) ? kNaN : -kInf;
      if (b < 0.0 && !(p.M < 1e300)) return logpmf_large(y);
      const double br = (be == 0.0) ? 0.0 : detail::stirling_rem(p.A / be) - detail::stirling_rem(p.M / be);
      const double tail = detail::stirling_rem(y) + br + rate(p) + kLogSqrt2Pi;
      // For b >= 0 every term of -log P is nonnegative
      if (b >= 0.0) return -(log_factor(y) + tail);
      return 0.5 * log_rate_d2(p) - tail;
    }
    double lE;
    const double E = near(y, 1, &lE);
    if (!(E > 0.0)) return std::isnan(E) ? kNaN : -kInf;
    // Near the support end, |A| < beta: Gamma(A/beta + 1) is kept, so that the only vanishing
    // quantity, A + beta, enters once as a logarithm
    const double z = p.A / be, N = p.M / be;
    const double lNo = (N < kInf) ? std::log(N * om) : std::log(p.M) - lbe + std::log(om);
    return la - std::log(p.M) - y * std::log1p(p.d / p.M) + z * (lNo - 1.0)
      - std::lgamma(z + 2.0) + (lE - lbe) + detail::stirling_rem(N) - detail::stirling_rem(y)
      + 0.5 * ((N < kInf) ? std::log(N / y) : std::log(p.M / y) - lbe);
  }

  // logpmf(y) for b < 0 and A >= beta where A or M can overflow: J is homogeneous of degree 1 in (y, mu),
  // so A, M and J are formed at (y, mu) 2^-k
  double logpmf_large(double y) const noexcept {
    const int k = excess_exponent(y) - 99;
    Kernel s = *this;
    s.mu = std::ldexp(mu, -k);
    Point p = s.point(std::ldexp(y, -k));
    if (!(p.A > 0.0 && p.M < kInf)) return kNaN;
    const double lj = 2.0 * la - std::log(y) - std::log(p.M) - std::log(p.A) - 2.0 * k * kLn2;
    const double br = (be == 0.0) ? 0.0 : detail::stirling_rem(std::ldexp(p.A / be, k))
      - detail::stirling_rem(std::ldexp(p.M / be, k));
    // Below 1e-200 M the term y log(y/M) is negligible against M, and y/M could underflow
    p.y = std::max(p.y, 1e-200 * p.M);
    return 0.5 * lj - (detail::stirling_rem(y) + br + std::ldexp(s.rate(p), k) + kLogSqrt2Pi);
  }

  // Integer m belongs to the support iff m <= max(mu, 1) or phi (C m + |beta|)^2 > c (m - mu)^2. The
  // sign is exact; at a tie the factor is zero and m is outside.
  bool in_support(double m) const noexcept {
    if (m <= 1.0 || m <= mu) return true;
    int e;
    bool tie;
    return g_sign(m, 1, e, tie) > 0.0;
  }

  // Largest count with positive probability: Inf for phi >= phi_min (b >= 0). Exact below 2^53; above, the
  // rounded solution of A(m) + beta = 0, and at least floor(mu), which is always in the support.
  double support_end() const noexcept {
    if (degenerate) return 0.0;
    if (b >= 0.0) return kInf;
    const double lam = (a + be) / (-b);
    // The relative error of lam is a few units of 2^-53, so an end below 2^53 has lam <= 2^54
    if (!(lam <= 0x1p54) || mu >= 0x1p53 || in_support(0x1p53)) {
      return std::max(std::max(std::floor(lam), std::floor(mu)), 0x1p53);
    }
    // The threshold of m increases with m, so membership is monotone for m > mu: bracket from the
    // rounded solution of A(m) + beta = 0 and bisect on the exact sign
    const double low = std::max(1.0, std::floor(mu));
    double lo = std::min(std::max(low, std::ceil(lam) - 1.0), 0x1p53 - 1.0), hi, d = 1.0;
    if (in_support(lo)) {
      while (in_support(hi = std::min(lo + d, 0x1p53))) {
        lo = hi;
        d *= 2.0;
      }
    } else {
      do {
        hi = lo;
        lo = std::max(low, hi - d);
        d *= 2.0;
      } while (!in_support(lo));
    }
    while (hi - lo > 1.0) {
      const double mid = std::floor(lo + 0.5 * (hi - lo));
      (in_support(mid) ? lo : hi) = mid;
    }
    return lo;
  }
};

// Relative error allowed to each block and to an omitted tail: below 2^-53, so that sums are limited
// by rounding
constexpr double kLogTrunc = -39.143946580898777; // log(1e-17)

// Terms allowed in one sum; reaching the limit means that no bound on the remainder is available. It
// cannot be reached for phi >= phi_min, phi <= 1e4 and phi mu <= 1e10, or for x_max < 5e6.
#ifndef LAGRANGEDIST_MAX_TERMS
#define LAGRANGEDIST_MAX_TERMS 5000000
#endif

// Sum of (k - k0)^j P(k), j = 0..jmax, relative to exp(lref), the largest term so far. Long ranges are
// added in blocks of 2^m counts with the 16-point rule.
class LawSum {
public:
  LawSum(const Kernel& kernel, double center, int jmax_) noexcept : k_(kernel), k0(center), jmax(jmax_) {}

  double log_value() const noexcept { return (s_[0] > 0.0) ? lref + std::log(moment(0)) : -kInf; }
  double moment(int j) const noexcept { return s_[j] + comp_[j]; }
  bool capped() const noexcept { return capped_; }
  double terms() const noexcept { return terms_; }
  double error_bound() const noexcept { return err_; } // relative to exp(lref)
  double log_ref() const noexcept { return lref; }
  // The largest term k and the sum of the others divided by it, when the largest was added singly;
  // negative otherwise
  double top() const noexcept { return top_; }
  double rest() const noexcept { return (top_ < 0.0) ? -1.0 : rest_; }
  // FALSE when counts that doubles do not resolve contribute more than the truncation error
  bool resolved() const noexcept { return coarse_ <= 1e-17 * s_[0]; }
  // Truncates relative to the sum without its largest term, so that rest() keeps its relative accuracy
  void resolve_rest() noexcept { relative_to_rest_ = true; }

  // Adds the counts above q, up to last
  void up_above(double q, double last) noexcept {
    if (q < 0x1p53) up(q + 1.0, last);
    else up(q, last, 1.0);
  }

  // Adds the counts below q, down to low
  void down_below(double q, double low) noexcept {
    if (q <= 0x1p53) down(q - 1.0, low);
    else down(q, low, 0.0);
  }

  // Adds the counts l + shift, l + shift + 1, ..., last; shift = 1 where l + 1 is not a double
  void up(double l, double last, double shift = 0.0) noexcept {
    int wait = 0, back = kRetry;
    while (l <= last && !capped_) {
      const bool sparse = l >= 0x1p53; // consecutive counts are not representable
      if (l >= 64.0 && wait == 0) {
        const int m = block_up(l, last);
        if (m >= 5) {
          add_block(l, m, shift);
          l += std::ldexp(1.0, m);
          if (stop_up(l - 1.0, last, kNaN)) return;
          back = kRetry;
          continue;
        }
        wait = back;
        back = std::min(2 * back, kMaxRetry);
      }
      if (wait > 0) --wait;
      Kernel::Point p{};
      const double lp = k_.logpmf(l, &p);
      // Membership is monotone, so the remaining counts have probability zero as well
      if (lp == -kInf && l > k_.mu) return;
      if (sparse) { add_geometric(l, lp, last, true); return; }
      add(l, lp, 1.0);
      // The remaining sum is negligible only if its first term is
      if (last_p_ <= 1e-17 * s_[0] && stop_up(l, last, lp)) return;
      l += 1.0;
    }
  }

  // Adds the counts e, e - 1, ..., low; with shift = 0 it starts at e - 1, which is not a double
  void down(double e, double low, double shift = 1.0) noexcept {
    int wait = 0, back = kRetry;
    while (e >= low && !capped_) {
      if (shift == 0.0 && e <= 0x1p53) {
        shift = 1.0;
        e -= 1.0;
      }
      const bool sparse = e >= 0x1p53;
      if (e >= 64.0 && wait == 0) {
        const int m = block_down(e, low);
        if (m >= 5) {
          const double len = std::ldexp(1.0, m);
          if (e < 0x1p53) add_block(e - len + 1.0, m);
          else add_block(e - len, m, shift);
          e -= len;
          if (stop_down(e + 1.0, kNaN)) return;
          back = kRetry;
          continue;
        }
        wait = back;
        back = std::min(2 * back, kMaxRetry);
      }
      if (wait > 0) --wait;
      Kernel::Point p{};
      const double lp = k_.logpmf(e, &p);
      if (sparse) { add_geometric(e, lp, low, false); return; }
      add(e, lp, 1.0);
      if (last_p_ <= 1e-17 * s_[0] && stop_down(e, lp)) return;
      e -= 1.0;
    }
  }

private:
  const Kernel& k_;
  double k0;
  int jmax;
  double lref = -kInf, s_[3] = {0.0, 0.0, 0.0}, comp_[3] = {0.0, 0.0, 0.0}, err_ = 0.0, terms_ = 0.0;
  bool capped_ = false, relative_to_rest_ = false;
  unsigned count_ = 0;
  double top_ = -1.0, rest_ = 0.0, last_p_ = 0.0, coarse_ = 0.0;
  // Single terms added before a block is tried again after a refusal, doubled at each further refusal.
  // Any values are valid: a block replaces single terms and changes the sum by less than its error bound.
  static constexpr int kRetry = 8, kMaxRetry = 256;

  // Truncation errors are kept below 1e-17 of this value
  double scale() const noexcept {
    // 1e-290 keeps the truncation error, 1e-307, a normal number when the other terms underflow
    return (relative_to_rest_ && top_ >= 0.0) ? std::min(s_[0], std::max(rest_, 1e-290)) : s_[0];
  }

  void acc(int j, double t) noexcept {
    const double s = s_[j] + t;
    comp_[j] += (std::fabs(s_[j]) >= std::fabs(t)) ? (s_[j] - s) + t : (t - s) + s_[j];
    s_[j] = s;
  }

  // `dk` is the part of the position lost in rounding k
  void add(double k, double lp, double weight, double dk = 0.0) noexcept {
    terms_ += 1.0;
    if ((++count_ & 1023u) == 0 && (detail::interrupted(1024) || terms_ > LAGRANGEDIST_MAX_TERMS)) capped_ = true;
    if (lp == -kInf) return;
    if (s_[0] == 0.0) {
      lref = lp;
      last_p_ = weight;
      if (weight == 1.0) top_ = k;
      else rest_ = weight;
    } else if (lp > lref) {
      const double f = std::exp(lref - lp);
      for (int j = 0; j <= jmax; ++j) { s_[j] *= f; comp_[j] *= f; }
      err_ *= f;
      coarse_ *= f;
      lref = lp;
      rest_ = (rest_ + ((top_ < 0.0) ? 0.0 : 1.0)) * f + ((weight == 1.0) ? 0.0 : weight);
      top_ = (weight == 1.0) ? k : -1.0;
    }
    const double dl = lp - lref;
    double p = weight;
    // Weights reach 2^900, so their product with a subnormal exponential is formed in logarithms
    if (dl != 0.0) p = (dl > -700.0) ? weight * std::exp(dl) : std::exp(dl + std::log(weight));
    last_p_ = p;
    if (lp < lref || k != top_) rest_ += (lp == lref && top_ < 0.0) ? 0.0 : p;
    acc(0, p);
    for (int j = 1; j <= jmax; ++j) { p *= (k - k0) + dk; acc(j, p); }
  }

  // Beyond 2^53 a range that is too steep for blocks is a geometric series to first order: the sum
  // lies between P(k) and P(k) / (1 - e^lr), which differ by O(1) in a logarithm of order k. Past the
  // zero of A, where J is not defined, P is multiplied by the number of counts left, an upper bound
  // while P decreases; these counts are then not resolved by the spacing of doubles.
  void add_geometric(double k, double lp, double end, bool upward) noexcept {
    const Kernel::Point p = k_.point(k);
    const double n = std::fabs(end - k) + 1.0;
    const double lr = (p.A > 0.0) ? (upward ? -1.0 : 1.0) * k_.rate_d1(p) : -1.0 / n;
    if (lr < 0.0) add(k, lp, std::min(n, -1.0 / std::expm1(lr)));
    else if (n < 0x1p53) add(k, lp, n);
    else capped_ = true;
    coarse_ += last_p_;
  }

  void add_block(double l, int m, double shift = 0.0) noexcept {
    const double eb = error_bound_log(l, m);
    const BlockRule& r = block_rule(m);
    const double len = std::ldexp(1.0, m), mid = 0.5 * (len - 1.0);
    for (int i = 0; i < 16; ++i) {
      const DD x = detail::two_sum(l, (mid + shift) + r.x[i] * len);
      Kernel::Point p{};
      double lp = k_.logpmf(x.h, &p);
      // Taylor correction of the rounding of the node. Above 2^53 the rounding x.l can be a sizable part
      // of the standard deviation s: the second term is (x.l/s)^2 / 2, the third is smaller by s/mu.
      const bool wide = x.h >= 0x1p53;
      if (p.A > 0.0) lp -= x.l * (k_.rate_d1(p) + (wide ? 0.5 * x.l * k_.rate_d2(p) : 0.0));
      add(x.h, lp, r.w[i] * len, wide ? x.l : 0.0);
    }
    err_ += std::exp(eb - lref);
  }

  // Logarithm of a bound on the error of the 16-point rule on {l, ..., l + 2^m - 1}. A Gaussian rule
  // of degree 31 has error at most (4/3) 2^m 4^-31 S, S the maximum of |P| on the ellipse with foci at
  // the ends of the block and semi-axes (17/8) H, (15/8) H. S is bounded (I) through
  // P = sqrt{J''/(2 pi)} exp(-J - s(y) - s(A/beta) + s(M/beta)) when A > 0, and (II) through
  // 1/Gamma(A/beta + 2), which is entire, when A/beta >= -1.3.
  double error_bound_log(double l, int m) const noexcept {
    const double H = 0.5 * (std::ldexp(1.0, m) - 1.0), eta = 1.875 * H;
    const double xl = l - 1.125 * H, xr = l + 3.125 * H;
    if (!(xl >= 1.0)) return kInf;
    const double be = k_.be, b = k_.b, a = k_.a;
    const Kernel::Point pl = k_.point(xl), pr = k_.point(xr);
    const double Am = std::min(pl.A, pr.A), Mm = std::min(pl.M, pr.M);
    if (!(Mm > 0.0)) return kInf;
    const double s_xl = detail::stirling_rem(xl);
    double sup = kInf;
    if (Am > 0.0) {
      const double jmin = (xl <= k_.mu && k_.mu <= xr) ? 0.0 : std::min(k_.rate(pl), k_.rate(pr));
      const double ej = (eta / xl) * (a / Mm * eta) * (a / Am); // eta^2 max J'', ordered against overflow
      const double v = 0.5 * k_.log_rate_d2({xl, Am, Mm, 0.0}) - kLogSqrt2Pi - jmin + 0.5 * ej + s_xl
        + (be == 0.0 ? 0.0 : detail::stirling_rem(Am / be) + detail::stirling_rem(Mm / be));
      if (v < sup) sup = v;
    }
    if (be > 0.0 && Am >= -1.3 * be) {
      const double cs = b / be, cc = std::fabs(cs);
      if (cc * eta <= 0.5) {
        const double z0 = a / be, z1 = std::max(std::fabs(pl.A + be), std::fabs(pr.A + be)) / be, nl = Mm / be;
        const auto V = [&](const Kernel::Point& p) {
          // y log(M/y) + (A/beta) {log(M om / beta) - 1}
          const double z = p.A / be, r = p.d / p.y;
          return p.y * ((std::fabs(r) < 0.5) ? std::log1p(-r) : std::log(p.M / p.y)) + z * (std::log((p.M / be) * k_.om) - 1.0);
        };
        const double s2 = (z0 + cc * (1.0 + std::max(cs, 0.0)) * (xr + eta)) * (H / xl) * (H / nl);
        const double v = k_.la - k_.lbe - 0.5 * (std::log(xl) + std::log(nl)) + std::max(V(pl), V(pr))
          + 4.02 * s2 + s_xl + detail::stirling_rem(nl)
          + std::log(z1 + cc * eta) + 0.51;
        if (v < sup) sup = v;
      }
    }
    if (sup == kInf) return kInf;
    return std::log(4.0 / 3.0) + (m - 62) * kLn2 + sup;
  }

  // TRUE when the error bound of the block is below 1e-17 of every sum. All terms are nonnegative, so the
  // sums are at least the partial sums, or, before there are any, the sums over the block itself.
  bool small_error(double l, int m) const noexcept {
    double v0 = lref + std::log(scale()), v2 = lref + std::log(s_[2]);
    const double e = error_bound_log(l, m) - kLogTrunc;
    if (!(s_[0] > 0.0) || (jmax == 2 && !(s_[2] > 0.0))) {
      if (e == kInf) return false;
      block_sums(l, m, v0, v2);
    }
    if (!(e <= v0)) return false;
    if (jmax == 0) return true;
    const double H = 0.5 * (std::ldexp(1.0, m) - 1.0);
    const double D = std::max(std::fabs(l - 1.125 * H - k0), std::fabs(l + 3.125 * H - k0)) + 1.875 * H;
    return e + 2.0 * std::log(D) <= v2;
  }

  // Logarithms of the block sums of P(k) and (k - k0)^2 P(k) by the 16-point rule
  void block_sums(double l, int m, double& v0, double& v2) const noexcept {
    const BlockRule& r = block_rule(m);
    const double len = std::ldexp(1.0, m), mid = 0.5 * (len - 1.0);
    double x[16], lp[16], top = -kInf, t0 = 0.0, t2 = 0.0;
    for (int i = 0; i < 16; ++i) {
      x[i] = l + (mid + r.x[i] * len);
      lp[i] = k_.logpmf(x[i]);
      top = std::max(top, lp[i]);
    }
    for (int i = 0; i < 16; ++i) {
      const double p = r.w[i] * std::exp(lp[i] - top), u = (x[i] - k0) / len;
      t0 += p;
      t2 += p * u * u;
    }
    v0 = top + std::log(t0) + m * kLn2;
    v2 = top + std::log(t2) + 3.0 * m * kLn2;
  }

  // Block exponent for a block with at most `size` counts that starts from the scale of the PMF at x;
  // 0 when single terms are to be used
  int first_exponent(double x, double size) const noexcept {
    const Kernel::Point p = k_.point(x);
    if (k_.b < 0.0 && p.A < 2.0 * k_.be) {
      size = std::min(size, 0.5 * k_.be / (-k_.b));
    } else if (p.A > 0.0) {
      size = std::min(size, 2.0 / std::sqrt(k_.rate_d2(p)));
      if (size >= 32.0) size = std::min(size, 4.0 / std::fabs(k_.rate_d1(p)));
    }
    return (size >= 32.0) ? std::ilogb(size) : 0;
  }
  // Smallest exponent: 32 counts, and at least the spacing of doubles at x, so that sums advance
  static int min_exponent(double x) noexcept { return std::max(5, std::ilogb(x) - 52); }
  int block_up(double l, double last) const noexcept {
    int m = first_exponent(l, std::min(0.5 * l, last - l + 1.0));
    const int low = min_exponent(l);
    while (m >= low && !small_error(l, m)) --m;
    return (m >= low) ? m : 0;
  }
  int block_down(double e, double low_end) const noexcept {
    int m = first_exponent(e, std::min(0.25 * e, e - low_end + 1.0));
    const int low = min_exponent(e);
    while (m >= low && !small_error(e - std::ldexp(1.0, m) + 1.0, m)) --m;
    return (m >= low) ? m : 0;
  }

  // Logarithm of a bound on P(k+1)/P(k) for all k >= y in the support when b < 0. While A >= beta the PMF
  // is log-concave and the ratio at y is a bound: it is the difference of two log-probabilities, raised by
  // its largest rounding error, or, since J is convex and s(y) - s(y+1) <= log(1 + 1/y) / 2,
  //   -J'(y) - log(1 + b/A) / 2, plus -log(1 + th/M) / 2 + s(M/beta + th/beta) - s(M/beta) for th < 0,
  // which has no cancellation. Once A < beta it is beta max{1, 2/((1 - beta)(y - 1))}^(|b|/beta).
  double log_majorant(double y, double lp) const noexcept {
    const double be = k_.be, b = k_.b, cc = (be == 0.0) ? kInf : -b / be;
    const Kernel::Point p = k_.point(y);
    double lr = -kInf;
    if (cc >= 0.5 || p.A >= be) {
      const double lp1 = k_.logpmf(y + 1.0);
      if (lp1 > -kInf) {
        lr = lp1 - lp + 1e-14 * (1.0 + std::max(std::fabs(lp), std::fabs(lp1)) + std::log1p(y));
        if (p.A + b > 0.0 && p.M + k_.th > 0.0) {
          const double d1 = k_.rate_d1(p), l1 = -0.5 * std::log1p(b / p.A);
          double l2 = 0.0;
          if (k_.th < 0.0) {
            l2 = -0.5 * std::log1p(k_.th / p.M);
            if (be > 0.0) l2 += detail::stirling_rem((p.M + k_.th) / be) - detail::stirling_rem(p.M / be);
          }
          lr = std::min(lr, -d1 + l1 + l2 + 1e-14 * (d1 + l1 + l2));
        }
      }
    }
    if (cc >= 0.5) return lr;
    return std::max(lr, k_.lbe + cc * std::max(0.0, kLn2 - std::log(k_.om) - std::log(y - 1.0)));
  }

  // Upper sums stop when the counts after y add less than 1e-17 of the sum. For b >= 0 the ratio
  // P(k+1)/P(k) is at most exp(-J'(y)), so they add at most P(y) / (exp(J'(y)) - 1).
  bool stop_up(double y, double last, double lp) const noexcept {
    if (!(s_[0] > 0.0 && y > std::max(std::max(k_.mu, k0), 1.0) && y < last)) return false;
    const double eps0 = 1e-17 * scale();
    double p = last_p_;
    if (std::isnan(lp)) {
      lp = k_.logpmf(y);
      p = std::exp(lp - lref);
    }
    // The bounds are evaluated only once P(y) itself is negligible; stopping later is always valid
    if (p > eps0) return false;
    // Logarithms, since P(y) can underflow while the number of counts left is of order 1/P(y)
    const double le0 = std::log(eps0) + lref;
    if (jmax == 0 && k_.b >= 0.0) return lp - std::log(std::expm1(k_.rate_d1(k_.point(y)))) <= le0;
    double lr = (k_.b >= 0.0) ? -k_.rate_d1(k_.point(y)) : log_majorant(y, lp);
    lr += jmax * std::log1p(1.0 / (y - k0));
    // sum_{i=1}^{n} e^{i lr}, n = last - y, is at most 1/(e^{-lr} - 1) and at most n max(1, e^{n lr})
    const double n = last - y;
    double T = (n < kInf) ? std::log(n) + std::max(0.0, n * lr) : kInf;
    if (lr < 0.0) T = std::min(T, -std::log(std::expm1(-lr)));
    T += lp;
    return T <= le0 && (jmax < 2 || 2.0 * std::log(y - k0) + T <= std::log(1e-17 * s_[2]) + lref);
  }

  // Lower sums stop when P(0) + sum_{k=1}^{y} P(k) <= P(0) + kq e^{-J(y)} / {1 - e^{J'(y)}} is
  // negligible, y < mu; kq bounds the factor of e^{-J}
  bool stop_down(double y, double lp) const noexcept {
    if (!(s_[0] > 0.0 && y >= 2.0 && y < k_.mu)) return false;
    // The bound is at least P(y)
    if ((std::isnan(lp) ? std::exp(k_.logpmf(y) - lref) : last_p_) > 1e-17 * scale()) return false;
    const Kernel::Point p = k_.point(y);
    const double kq = (k_.b >= 0.0) ? 0.4 : 0.44 * k_.a / std::sqrt(std::min(k_.a, k_.mu) * k_.om * k_.mu);
    const double B = std::exp(std::log(kq) - k_.rate(p) - lref - std::log(-std::expm1(k_.rate_d1(p))))
      + std::exp(k_.lp0 - lref);
    return B <= 1e-17 * scale() && (jmax < 2 || k0 * k0 * B <= 1e-17 * s_[2]);
  }
};

// Probability law with a finite or infinite support 0..xm: the untruncated LKD for phi >= phi_min, or
// the mass function restricted to its support (and to t_cap, if positive) and normalized
struct Law {
  Kernel k;
  double xm = kInf;                  // last count
  bool proper = true;                // FALSE: unnormalized product formula with phi < phi_min
  double log_z = 0.0, terms = 0.0, err = 0.0;
  double top = -1.0, lp_top = 0.0;   // count with probability above 1/2, if any, and log P(top)
  double zero_from = kInf;           // without a normalizer: P(y) = 0 for y >= zero_from

  Law() = default;
  // With normalize_now = FALSE the caller sets log_z, top and lp_top for a finite support
  Law(double mu, double phi, double beta, bool truncate, int t_cap = -1, bool normalize_now = true) noexcept {
    k.make(mu, phi, beta);
    if (k.degenerate) { xm = 0.0; return; }
    if (!(std::isfinite(k.lp0) && k.a < kInf && mu * k.W.h < kInf)) { // a = mu w or mu W overflows
      log_z = kNaN;
      proper = truncate || !(k.b < 0.0);
      // For w > 4, mu >= 1 and y >= mu (1 + 4/w), A(y) + beta = -w (y - mu) + om y + beta < 0, since
      // 4 mu > 2 mu + 1 at the smallest such y and w > om; 2^-50 covers the rounding of the product
      if (k.b < 0.0 && k.w > 4.0) zero_from = std::max(2.0, std::max(k.mu, 1.0) * (1.0 + 4.0 / k.w + 0x1p-50));
      return;
    }
    xm = k.support_end();
    if (!truncate) {
      // Within 16 units in the last place of phi_min, the rounding of phi obtained from other
      // parameters, the product formula sums to 1 to double precision and is a law
      proper = !(k.b < 0.0) || -k.b * k.K <= 16.0 * std::numeric_limits<double>::epsilon() * (k.c.h + k.abi);
      return;
    }
    if (t_cap > 0) xm = std::min(xm, static_cast<double>(t_cap));
    if (xm < kInf && normalize_now) normalize();
  }

  // log P(y) for a count y
  double logpmf(double y) const noexcept {
    if (std::isnan(log_z)) return (y >= zero_from) ? -kInf : kNaN;
    // An end above 2^53 is rounded; the mass function itself decides there
    if (y > xm && !(xm >= 0x1p53)) return -kInf;
    return (y == top) ? lp_top : normalized(y, k.logpmf(y));
  }

  // The same for y <= xm when lp = k.logpmf(y) is known
  double normalized(double y, double lp) const noexcept {
    if (y == top) return lp_top;
    return (xm < kInf && proper) ? std::min(0.0, lp - log_z) : lp;
  }

  // log P(Y > q) and log P(Y <= q) by direct summation, for an integer q >= 0. A side that contains
  // the mode is summed outward from c0 = min(floor(mu), xm).
  double log_upper(double q) const noexcept {
    if (q >= xm) return -kInf;
    const double c0 = std::min(std::floor(k.mu), xm);
    LawSum s(k, 0.0, 0);
    if (q + 1.0 < c0) {
      s.up(c0, xm);
      s.down_below(c0, q + 1.0);
    } else {
      s.up_above(q, xm);
    }
    return finish(s);
  }
  double log_lower(double q) const noexcept {
    if (q >= xm && proper) return 0.0;
    q = std::min(q, xm);
    const double c0 = std::min(std::floor(k.mu), xm);
    LawSum s(k, 0.0, 0);
    s.down(std::min(q, c0), 0.0);
    if (q > c0) s.up_above(c0, q);
    return finish(s);
  }

  // Keeps the values of cdf by count, for repeated use of one law
  void remember() { if (!memo_) memo_ = std::make_shared<std::unordered_map<double, Side>>(); }

  // P(Y <= q) or P(Y > q) for an integer q >= 0. A side with probability at most 3/4 is summed and
  // the other one is its complement, so both keep their relative accuracy, also on the log scale.
  double cdf(double q, bool lower_tail, bool log_p) const {
    if (std::isnan(log_z)) {
      if (q < zero_from || (lower_tail && !proper)) return kNaN;
      return log_p ? (lower_tail ? 0.0 : -kInf) : (lower_tail ? 1.0 : 0.0);
    }
    double ls;
    bool is_lower;
    if (k.degenerate || (proper && q >= xm)) {
      ls = -kInf;
      is_lower = false;
    } else if (!proper) {
      // Sums of the product formula; the upper one is the complement below the mean
      is_lower = lower_tail || q < k.mu;
      ls = is_lower ? log_lower(q) : log_upper(q);
      if (is_lower == lower_tail) return log_p ? ls : std::exp(ls);
    } else {
      const Side s = small_side(q);
      ls = s.ls;
      is_lower = s.is_lower;
    }
    if (is_lower == lower_tail) return log_p ? ls : std::exp(ls);
    return log_p ? detail::log1m_exp(ls) : -std::expm1(ls);
  }

  // Mean and variance. Deviations are taken from a count c near the mean, and the terms k != c are held
  // relative to the largest of them, so that a variance far below 1 keeps its relative accuracy.
  void moments(double& mean, double& var) const noexcept {
    mean = k.degenerate ? 0.0 : k.mu;
    var = k.degenerate ? 0.0 : k.phi * k.mu;
    if (std::isnan(log_z)) { mean = var = kNaN; return; }
    if (k.degenerate || xm == kInf || !proper) return;
    double c = (top >= 0.0) ? top : std::min(std::floor(k.mu), xm);
    for (int pass = 0; pass < 2; ++pass) {
      LawSum s(k, c, 2);
      s.up_above(c, xm);
      s.down_below(c, 0.0);
      if (s.capped()) { mean = var = kNaN; return; }
      const double f = std::exp(s.log_ref() - log_z), e1 = f * s.moment(1);
      mean = c + e1;
      var = std::max(f * s.moment(2) - e1 * e1, 0.0);
      const double r = std::min(std::round(mean), xm);
      // The variance would be a small difference: center the sums at the mean
      if (!(e1 * e1 > 8.0 * var && r != c)) break;
      c = r;
    }
  }

private:
  struct Side { double ls; bool is_lower; };
  static constexpr std::size_t kMaxMemo = 65536; // memory limit; results do not depend on it
  std::shared_ptr<std::unordered_map<double, Side>> memo_; // shared only by copies within one thread

  Side small_side(double q) const {
    if (memo_) {
      const auto it = memo_->find(q);
      if (it != memo_->end()) return it->second;
    }
    Side s;
    s.is_lower = q < std::min(std::floor(k.mu), xm);
    s.ls = s.is_lower ? log_lower(q) : log_upper(q);
    // The complement of s <= 3/4 has at most 3 times the relative error of s
    if (s.ls > -0.2876820724517809) {
      s.is_lower = !s.is_lower;
      s.ls = s.is_lower ? log_lower(q) : log_upper(q);
    }
    if (memo_ && memo_->size() < kMaxMemo) memo_->emplace(q, s);
    return s;
  }

  double finish(const LawSum& s) const noexcept {
    return s.capped() ? kNaN : std::min(0.0, s.log_value() - log_z);
  }

  // Sum over 0..xm. Terms are held relative to the largest one, since the log-probability at floor(mu)
  // can be thousands of units below the maximum.
  void normalize() noexcept {
    const double k0 = std::min(std::floor(k.mu), xm);
    LawSum s(k, k0, 0);
    s.resolve_rest();
    s.up(k0, xm);
    s.down_below(k0, 0.0);
    terms = s.terms();
    if (s.capped() || !s.resolved()) { log_z = kNaN; return; }
    log_z = s.log_value();
    err = s.error_bound() / s.moment(0);
    // A probability p above 1/2 has log p = -log(1 + r), r the sum of the other terms divided by the
    // largest; log P - log Z would leave an absolute error of the size of |log P|
    if (s.rest() >= 0.0 && s.rest() < 1.0) {
      top = s.top();
      lp_top = -std::log1p(s.rest());
    }
  }
};

} // namespace lkd
} // namespace lagrangedist

#endif // LAGRANGEDIST_LKD_KERNEL_HPP
