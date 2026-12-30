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

// Rule for blocks of 2^m points, m >= 5; beyond m = 30 the scaled rule is constant in double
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
    double N;
    if (bi >= 0.0) {
      K = 1.0; C = c; be = bi; om = c.h; w = W.h;
      N = excess(detail::two_prod(phi, c.h), phi * c.l, 1.0);
      // An N within 2 units of the rounding error of phi c.l, 2^-53 of it, can have the wrong sign
      if (std::fabs(N) <= 0x1p-52 * std::fabs(phi * c.l)) N = excess_exact();
      b = (q < 1e290) ? c.h / (c.h + W.h) * (N / phi) : N * c.h / ((c.h + W.h) * phi);
    } else {
      K = c.h; C = {1.0, 0.0}; be = -bi / c.h; om = 1.0 / c.h; w = W.h / c.h;
      N = excess(DD{phi, 0.0}, -c.l, c.h);
      b = (q < 1e290) ? (N / phi) / (1.0 + W.h) / c.h : N / c.h / (phi * (1.0 + W.h));
    }
    // An underflow must not lose the sign, which decides between the infinite and the finite support
    if (N < 0.0 && b == 0.0) b = -std::numeric_limits<double>::denorm_min();
    if (b < 0.0 && q > 1e-290 && q < 1e290) {
      // One Newton step in double-double: W = sqrt(c / phi)
      const double wh = W.h;
      const DD r = detail::dd_add(c, detail::dd_neg(detail::dd_mul(detail::two_prod(wh, wh), DD{phi, 0.0})));
      W = detail::quick_two_sum(wh, (r.h + r.l) / (2.0 * phi * wh));
    }
    th = b + be;
    a = mu * w;
    if (y >= 2.0 && b >= 0.0 && a >= 1e-290 && a >= 0x1p-1000 * y) {
      la = lbe = psif = lp0 = kNaN; // not used by logpmf(y)
      return;
    }
    la = (a < 1e-290 || a == kInf) ? std::log(mu) + std::log(w) : std::log(a);
    // Up to 2^-1024 the reciprocal overflows, and be is |bi| to rounding
    lbe = (bi == 0.0) ? -kInf : (bi > 0.0 || abi <= 0x1p-1024) ? std::log(abi) : -std::log1p(1.0 / abi);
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

  // phi c - 1 for bi >= 0, with an exact sign
  double excess_exact() const noexcept {
    Expansion N;
    N.add(detail::two_prod(phi, c.l)); N.add(detail::two_prod(phi, c.h)); N.add(-1.0);
    return N.value();
  }

  // G 2^e, G = phi X^2 - c (y - mu)^2, X = C y + sh |bi|, with the sign of A(y) + sh beta for y > mu; NaN if
  // the scaling loses bits. The sign is exact for counts up to 2^105 and in g_sign_unit.
  double g_sign(DD y2, int sh, int& e, bool& tie) const noexcept {
    const double y = y2.h, yl = y2.l;
    const DD t = detail::two_sum(y, -mu);
    tie = false;
    e = 0;
    // The exponents below are those of finite numbers
    if (!(y < kInf && mu < kInf)) return kNaN;
    if (phi == 1.0 && abi > 0.0 && abi < 0x1p-300 && mu < 0x1p-300) return g_sign_small(y2, sh, e);
    // For |bi| < 2^-100 the factor 1 - |bi| is below rounding; smaller counts are expanded in full
    const bool unit = phi == 1.0 && abi > 0.0 && abi < 0x1p-100 && mu >= 0x1p-300 && y > 0x1p105 && y < kInf;
    // Below this y the terms in beta, about |bi| y^2, are under 2^-60 of the value at beta = 0, 2 y mu - mu^2
    if (unit && 0x1p60 * abi * y >= mu) return g_sign_unit(y2, sh, e);
    const bool tiny = unit || (abi > 0.0 && abi < 0x1p-800);
    // G is homogeneous of degree 2 in (y, mu, sh |bi|) and of degree 1 in (phi, c)
    const int top = std::ilogb(std::max(std::max(std::max(y, mu), 1.0), sh ? abi : 0.0));
    int sc = (top > 200) ? 199 - top : 0;
    // At most 2^400, and no square above 2^1002
    if (!tiny && abi > 0.0 && abi < 0x1p-100) sc = std::min(400, 500 - top);
    const int g = (c.h > 0x1p200) ? std::ilogb(c.h) - 199 : 0;
    const double f = std::ldexp(1.0, sc), yf = y * f, tl = t.l * f, bf = sh ? abi * f : 0.0;
    const double fg = std::ldexp(1.0, -g), ph = phi * fg;
    if (sc < 0 && (tl / f != t.l || yl * f / f != yl || (!tiny && sh && bf / f != abi))) return kNaN;
    if (g > 0 && (ph / fg != phi || c.l * fg / fg != c.l)) return kNaN;
    e = 2 * sc - g;
    Expansion X, T, X2, F, T2, Ce, G;
    T.add(tl);
    if (yl != 0.0) T.add(yl * f);
    T.add(t.h * f);
    F.add(ph);
    if (tiny) {
      X.add(yl * f);
      X.add(yf);
      X2.add_product(X, X);
      G.add_product(X2, F);
      G.add_product(T, T, -1.0);
      const double g0 = G.value();
      if (g0 != 0.0) return g0;
      // First-order term in |bi|: A(y) < 0, and A(y) + beta > 0 only for y = 2
      tie = true;
      return (sh == 1 && y == 2.0) ? 1.0 : -1.0;
    }
    if (yl != 0.0) {
      X.add(detail::two_prod(C.l, yl * f));
      X.add(detail::two_prod(C.h, yl * f));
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

  // The same at phi = 1 for mu, t = |bi| < 2^-300, exact for y <= 2^105: the terms of order 0 cancel, and
  // the first nonzero one of orders 1, 2 and 3 in (mu, t) decides, except for A(2) + beta.
  double g_sign_small(DD y, int sh, int& sc) const noexcept {
    int e = -std::ilogb(std::max(mu, abi));
    e += e % 2 - 2; // u, t < 1, so that t y is finite
    const double u = std::ldexp(mu, e), t = std::ldexp(abi, e), s = (bi > 0.0) ? 1.0 : -1.0;
    sc = e;
    // G = 4 mu + t^2 to a relative 2^-297: the orders do not cancel, and t^2 is the larger one for mu < t^2 / 4
    if (sh == 1 && y.h == 2.0 && y.l == 0.0) return 4.0 * u + t * abi;
    Expansion Y, U, V, P, YV, D;
    Y.add(y); U.add(u); V.add(t); // first order: y {2 u - t (y - 2 sh)}
    const DD y2 = detail::dd_shift(y, -2.0 * sh), y1 = detail::dd_shift(y, -1.0 * sh);
    D.add(detail::two_prod(t, -y2.l));
    D.add(detail::two_prod(t, -y2.h));
    D.add(2.0 * u);
    double g = D.value();
    // The product can overflow only for y far beyond the support
    if (g != 0.0) return std::max(y.h * g, -std::numeric_limits<double>::max());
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

  // The same at phi = 1 for t = |bi| < 2^-100, mu >= 2^-300 and an integer y > 2^105 with 2^60 t y >= mu, by
  // expansion around the zero of D = 2 mu + 2 sh t - t y; a factor 1 - t is left out for bi > 0.
  double g_sign_unit(DD y, int sh, int& e) const noexcept {
    const double t = abi, k = (bi > 0.0) ? -1.0 : 3.0;
    Expansion Y, D, G;
    // Exact without scaling: every part is a multiple of 2^-1074
    D.add(detail::two_prod(t, -y.l));
    D.add(detail::two_prod(t, -y.h));
    D.add(2.0 * mu);
    D.add(2.0 * sh * t);
    const double d = D.value();
    const int em = std::ilogb(mu), ey = std::ilogb(y.h);
    if (d != 0.0 && ey + std::ilogb(d) > 2 * em + 6) {
      // |y D| > 32 mu^2 decides: the other terms are below 4 mu^2 + 2^-38 |y D|
      e = -ey - std::ilogb(d);
      const double yd = (bi > 0.0) ? y.h : y.h - 2.0 * mu;
      return std::ldexp(yd, -ey) * std::ldexp(d, ey + e) + k * std::ldexp(mu, -em) * std::ldexp(mu, em + e);
    }
    // Here t y is near 2 mu. With mu^2 scaled to about 2^1000 no product leaves the range of double
    e = 1000 - 2 * em;
    const double u = std::ldexp(mu, 500 - em), v = std::ldexp(t, 500 - em);
    for (int i = 0; i < D.n; ++i) D.c[i] = std::ldexp(D.c[i], e);
    const DD u2 = detail::two_prod(u, u);
    Y.add(y);
    if (bi < 0.0) {
      Y.add(-2.0 * mu);
      G.add(detail::two_prod(-t, u2.l));
      G.add(detail::two_prod(-t, u2.h));
      if (sh) G.add(detail::two_prod(4.0 * v, u));
    }
    G.add_product(Y, D);
    G.add(detail::two_prod(k, u2.l));
    G.add(detail::two_prod(k, u2.h));
    // Above 2^700 any other nonzero sum is a multiple of a number above t^2, which then decides only at 0
    if (sh && y.h < 0x1p700) G.add(detail::two_prod(v, v));
    const double g = G.value();
    if (g != 0.0 || sh == 0) return g;
    e = -2 * std::ilogb(t);
    return std::ldexp(t, e / 2) * std::ldexp(t, e / 2);
  }

  // Exponent of max(y, mu), raised where W is so large that W (y - mu) would overflow after scaling
  int excess_exponent(double y) const noexcept {
    // Above the exponents of all doubles: 2^-4096 is 0, and its product with an infinite operand is NaN
    if (!(y < kInf && mu < kInf && W.h < kInf)) return 4096;
    return std::ilogb(std::max(y, mu)) + ((W.h > 0x1p700) ? std::ilogb(W.h) - 700 : 0);
  }

  // A(y) (sh = 0) or A(y) + beta (sh = 1) with full relative accuracy and the sign of g_sign. The difference
  // X - W (y - mu) is formed in double-double (error below 2^-98 X); where it cancels below 2^-30 X it
  // is replaced by G / {phi (X + W (y - mu))}, whose numerator is that of g_sign. `lg` receives its logarithm.
  // Above 1e60, y, mu and |bi| are multiplied by a power of 2 to keep the products in range.
  // y is an unevaluated sum of two doubles, so that the nodes of a block and counts above 2^53 are exact.
  double near(DD y2, int sh, double* lg = nullptr) const noexcept {
    const double y = y2.h;
    const int sf = (y <= 1e60 && mu <= 1e60) ? 0 : 199 - excess_exponent(y);
    const double f = (sf == 0) ? 1.0 : std::ldexp(1.0, sf);
    DD X = detail::dd_mul(C, DD{y * f, y2.l * f});
    if (sh) X = detail::dd_add(X, DD{abi * f, 0.0});
    DD t = detail::two_sum(y * f, -mu * f);
    if (y2.l != 0.0) t = detail::dd_add(t, DD{y2.l * f, 0.0});
    const DD v = detail::dd_add(X, detail::dd_neg(detail::dd_mul(W, t)));
    double val;
    if (t.h > 0.0 && std::fabs(v.h) < 0x1p-30 * X.h) {
      int e;
      bool tie;
      const double G = g_sign(y2, sh, e, tie), D = X.h + W.h * t.h;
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
        const double den = phi * D * K;
        double h = G / den;
        int eh = sf - e;
        if (!std::isnan(G) && !(den < 1e290 && std::fabs(h) > 1e-290)) {
          // The quotient is formed from the significands, with the exponents apart; frexp leaves the exponent of NaN unspecified
          const double v[3] = {phi, D, K};
          h = G;
          for (const double x : v) {
            int ex, eg;
            const double mx = std::frexp(x, &ex);
            h = std::frexp(h / mx, &eg);
            eh += eg - ex;
          }
        }
        val = std::ldexp(h, eh);
        lval = (h > 0.0) ? std::log(h) + eh * kLn2 : kNaN;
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

  // Only y - mu and, for b < 0, A(y) are differences; the other uses of y have relative condition 1
  Point point(DD y) const noexcept {
    // For b >= 0 both terms are nonnegative and b has full relative accuracy
    const double A = (b >= 0.0) ? a + b * y.h : near(y, 0);
    return {y.h, A, A + be * y.h, w * detail::dd_minus(y, mu)};
  }
  Point point(double y) const noexcept { return point(DD{y, 0.0}); }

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
    if (unit_limit(p)) { // b / beta = -1/2
      const UnitPoint q = unit_point(DD{p.y, 0.0});
      return std::log(p.y) - std::log(q.M) + q.k * kLn2 - 0.5 * std::log(q.A / q.M);
    }
    const double x = p.d / p.M, e = p.d / (p.M * om), t = be * e;
    if (std::fabs(x) < 0.25 && std::fabs(t) < 0.25) {
      const double v = x / (2.0 + x), v2 = -t / (2.0 - t);
      return x * (w / om) + (2.0 * v * detail::atanh_series(v) - x * v)
        - b * e / (2.0 - t) * (2.0 * detail::atanh_series(v2) + t);
    }
    const double l1 = (std::fabs(x) < 0.25) ? std::log1p(x) : std::log(p.y / p.M);
    if (b == 0.0) return l1; // the logarithm in l2 can be infinite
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
  double logpmf(double y, Point* pt = nullptr) const noexcept { return logpmf(DD{y, 0.0}, pt); }
  double logpmf(DD y2, Point* pt = nullptr) const noexcept {
    const double y = y2.h;
    if (degenerate) return (y == 0.0) ? 0.0 : -kInf;
    if (y == 0.0) return lp0;
    if (y == kInf) return -kInf;
    const Point p = point(y2);
    if (pt) *pt = p;
    if (y == 1.0 && y2.l == 0.0) return la + p.A * psif;
    if (unit_limit(p)) return logpmf_unit(y2);
    if (b >= 0.0 || be == 0.0 || p.A >= be) {
      // A + beta >= A, so every factor is positive if A is
      if (b < 0.0 && !(p.A > 0.0)) return std::isnan(p.A) ? kNaN : -kInf;
      if (b < 0.0 && !(p.M < 1e300)) return logpmf_large(y);
      // A or a quotient used below leaves the range of normal doubles
      if (b >= 0.0 && p.A < 0x1p-1000 * y && (p.A < std::numeric_limits<double>::min()
          || p.A / (p.M * om) == 0.0 || y / p.M == kInf)) return logpmf_small(y, p.A);
      const double br = (be == 0.0) ? 0.0 : detail::stirling_rem(p.A / be) - detail::stirling_rem(p.M / be);
      const double tail = detail::stirling_rem(y) + br + rate(p) + kLogSqrt2Pi;
      // For b >= 0 every term of -log P is nonnegative
      if (b >= 0.0) return -(log_factor(y) + tail);
      return 0.5 * log_rate_d2(p) - tail;
    }
    double lE;
    const double E = near(y2, 1, &lE);
    if (!(E > 0.0)) return (std::isnan(E) && !(abi < 0x1p-100 && beyond_end(y))) ? kNaN : -kInf;
    // Near the support end, |A| < beta: Gamma(A/beta + 1) is kept, so that the only vanishing
    // quantity, A + beta, enters once as a logarithm
    const double z = p.A / be, N = p.M / be;
    const double lNo = (N < kInf) ? std::log(N * om) : std::log(p.M) - lbe + std::log(om);
    return la - std::log(p.M) - y * std::log1p(p.d / p.M) + z * (lNo - 1.0)
      - std::lgamma(z + 2.0) + (lE - lbe) + detail::stirling_rem(N) - detail::stirling_rem(y)
      + 0.5 * ((N < kInf) ? std::log(N / y) : std::log(p.M / y) - lbe);
  }

  // TRUE if a count far below y is known to be outside the support, so that y is outside too: A decreases for
  // b < 0. Used where the sign of A(y) + beta cannot be formed.
  bool beyond_end(double y) const noexcept {
    for (double m = std::floor(y * 0x1p-16); m >= 2.0; m = std::floor(m * 0x1p-16)) {
      const double E = near(DD{m, 0.0}, 1);
      if (!std::isnan(E)) return E <= 0.0;
    }
    return false;
  }

  // logpmf(y) for b >= 0, y >= 2 and A negligible against beta or against y (1 - beta): the factors A + beta j
  // are beta j to rounding, so that P(y) = a beta^(y-1) / y; for beta = 0, P(y) = a^y e^-a / y!
  double logpmf_small(double y, double A) const noexcept {
    return (be == 0.0) ? y * la - std::lgamma(y + 1.0) - A : la + (y - 1.0) * lbe - std::log(y);
  }

  // Points with y >= 2 at phi = 1 and tiny beta where A and M can be subnormal or y/M can overflow
  bool unit_limit(const Point& p) const noexcept {
    return phi == 1.0 && b < 0.0 && abi < 0x1p-300 && p.y >= 2.0 && (mu < 0x1p-300 || p.y / p.M == kInf);
  }
  // t = |bi|, A = mu - t y/2 and M = mu + t y/2, their values at phi = 1 to first order, multiplied by 2^k
  struct UnitPoint { int k; double t, A, M; };
  UnitPoint unit_point(DD y) const noexcept {
    const int k = -std::ilogb(std::max(mu, abi));
    const double u = std::ldexp(mu, k), t = std::ldexp(abi, k);
    const DD h = detail::two_prod(0.5 * t, y.h);
    return {k, t, detail::dd_add(detail::two_sum(u, -h.h), DD{-h.l - 0.5 * t * y.l, 0.0}).h, u + h.h};
  }

  // logpmf(y) where unit_limit() holds, with t = |bi| and z = mu/t - y/2:
  //   P(y) = (mu/y!) prod_{j=1}^{y-1} (mu + t (j - y/2)) = mu t^(y-1) Gamma(z + y) / {y! Gamma(z + 1)}
  // to a relative 2^-240 of log P(y); only the factor j = 1 can vanish at this order, and it is that of near().
  // The terms of order y log(y/M) have one sign.
  double logpmf_unit(DD y2) const noexcept {
    const double y = y2.h;
    double lE;
    const double E = near(y2, 1, &lE);
    if (!(E > 0.0)) return std::isnan(E) ? kNaN : -kInf;
    const UnitPoint q = unit_point(y2);
    const double lm = std::log(mu), ly = std::log(y), lM = std::log(q.M) - q.k * kLn2;
    // Rounding must not move z below its limit
    const double z = std::max(q.A / q.t, -1.0), N = q.M / q.t, sy = detail::stirling_rem(y);
    if (z >= 1.0) {
      // v = y/z is formed without z, which can overflow
      const double lA = std::log(q.A) - q.k * kLn2, v = y * q.t / q.A;
      return lm - 0.5 * (ly + lM + lA) - kLogSqrt2Pi - y * (ly - lM) + y * (std::log1p(v) / v)
        - sy - detail::stirling_rem(z) + detail::stirling_rem(N);
    }
    return lm - lM - y * (ly - lM) + z * (std::log(N) - 1.0) - std::lgamma(z + 2.0) + (lE - std::log(abi))
      + detail::stirling_rem(N) - sy + 0.5 * std::log(N / y);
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
  // sign is that of g_sign, exact for m <= 2^105; at a tie the factor is zero and m is outside.
  // `known` is cleared where the sign cannot be formed.
  bool in_support(double m, bool& known) const noexcept { return in_support(DD{m, 0.0}, known); }
  bool in_support(DD m, bool& known) const noexcept {
    if (m.h <= 1.0 || detail::dd_minus(m, mu) <= 0.0) return true;
    int e;
    bool tie;
    double g = g_sign(m, 1, e, tie);
    // Away from a cancellation the double-double value has the right sign
    if (std::isnan(g)) g = near(m, 1);
    if (std::isnan(g)) known = false;
    return g > 0.0;
  }

  // Largest count with positive probability, Inf for b >= 0: exact up to 2^105, within 2^-103 relative above.
  // `exact` is FALSE if a sign cannot be formed; the value is then a rounded lower bound.
  DD support_end(bool& exact) const noexcept {
    exact = true;
    if (degenerate) return {0.0, 0.0};
    if (b >= 0.0) return {kInf, 0.0};
    const double lam = (a + be) / (-b), low = std::max(1.0, std::floor(mu));
    if (lam <= 0x1p54 && mu < 0x1p53 && !in_support(0x1p53, exact)) {
      const double end = exact ? support_end_small(lam, low, exact) : 0.0;
      if (exact) return {end, 0.0};
    } else if (exact && lam < kInf) {
      // Bracket by steps from the spacing of doubles at lam, then bisect
      const DD base{low, 0.0};
      DD lo{std::max(low, std::floor(lam)), 0.0}, hi = lo;
      double d = std::ldexp(1.0, std::max(0, std::ilogb(lam) - 52));
      if (in_support(lo, exact)) {
        while (in_support(hi = detail::dd_shift(lo, d), exact)) { lo = hi; d *= 2.0; }
      } else {
        do {
          hi = lo;
          lo = detail::dd_shift(hi, -d);
          if (detail::dd_less(lo, base)) lo = base;
          d *= 2.0;
        } while (!in_support(lo, exact));
      }
      const double unit = std::ldexp(1.0, std::max(0, std::ilogb(lam) - 104));
      for (double n; (n = detail::dd_minus(DD{hi.h, 0.0}, lo.h) + (hi.l - lo.l)) > unit && exact; ) {
        const DD mid = detail::dd_shift(lo, unit * std::floor(0.5 * n / unit));
        (in_support(mid, exact) ? lo : hi) = mid;
      }
      if (exact) return lo;
    }
    exact = false;
    return {std::max(low, std::floor(lam * (1.0 - 0x1p-48))), 0.0};
  }
  double support_end() const noexcept { bool exact; return support_end(exact).h; }

  // The same for an end below 2^53; the relative error of lam is a few units of 2^-53
  double support_end_small(double lam, double low, bool& exact) const noexcept {
    // The threshold of m increases with m, so membership is monotone for m > mu: bracket from the
    // rounded solution of A(m) + beta = 0 and bisect on the exact sign
    double lo = std::min(std::max(low, std::ceil(lam) - 1.0), 0x1p53 - 1.0), hi, d = 1.0;
    if (in_support(lo, exact)) {
      while (in_support(hi = std::min(lo + d, 0x1p53), exact)) {
        lo = hi;
        d *= 2.0;
      }
    } else {
      do {
        hi = lo;
        lo = std::max(low, hi - d);
        d *= 2.0;
      } while (!in_support(lo, exact));
    }
    while (hi - lo > 1.0) {
      const double mid = std::floor(lo + 0.5 * (hi - lo));
      (in_support(mid, exact) ? lo : hi) = mid;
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
  double top() const noexcept { return (has_top_ && top_.l == 0.0) ? top_.h : -1.0; }
  double rest() const noexcept { return has_top_ ? rest_ : -1.0; }
  // Truncates relative to the sum without its largest term, so that rest() keeps its relative accuracy
  void resolve_rest() noexcept { relative_to_rest_ = true; }

  // Counts are sums of two doubles, so that they are exact below kMaxExact. Each range is covered by
  // blocks whose error bound is small and otherwise by single terms; where neither is possible the sum
  // is not resolved and is reported as capped.
  static constexpr double kMaxExact = 0x1p105;
  // Below it log P(k + 1) - log P(k) loses digits, since log P is rounded to a multiple of 2^-12 or more.
  // Reached only if y or a is above 2^29: -log P grows by at most 768 per count and 711 per unit of a.
  static constexpr double kUnresolved = -0x1p40;

  // l + step for an integer step; below 2^52 the sum of doubles is exact
  static DD shift(DD l, double step) noexcept {
    return (l.h < 0x1p52 && std::fabs(step) < 0x1p52) ? DD{l.h + step, 0.0} : detail::dd_shift(l, step);
  }

  // Adds the counts l, l + 1, ..., last. With closed = FALSE counts above last can have probability too.
  void up(DD l, DD last, bool closed = true) noexcept {
    int wait = 0, back = kRetry;
    if (std::max(l.h, k_.a) >= 0x1p29 && !detail::dd_less(last, l) && k_.logpmf(l) <= kUnresolved
        && first_is_sum_up(l)) return;
    while (!detail::dd_less(last, l) && !capped_) {
      if (l.h >= 64.0 && wait == 0) {
        const int m = block_up(l, last);
        if (m >= 5) {
          add_block(l, m);
          l = shift(l, std::ldexp(1.0, m));
          if (stop_up(shift(l, -1.0), last, kNaN)) return;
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
      if (lp == -kInf && l.h > k_.mu) return;
      if (l.h >= kMaxExact) {
        capped_ = !first_is_sum_up(l);
        return;
      }
      add(l, lp, 1.0);
      // The remaining sum is negligible only if its first term is
      if (last_p_ <= 1e-17 * s_[0] && stop_up(l, last, lp)) return;
      l = shift(l, 1.0);
    }
    if (!closed) capped_ = true;
  }

  // Adds the counts e, e - 1, ..., low
  void down(DD e, DD low) noexcept {
    int wait = 0, back = kRetry;
    if (std::max(e.h, k_.a) >= 0x1p29 && !detail::dd_less(e, low) && k_.logpmf(e) <= kUnresolved
        && first_is_sum_down(e)) return;
    while (!detail::dd_less(e, low) && !capped_) {
      if (e.h >= 64.0 && wait == 0) {
        const int m = block_down(e, low);
        if (m >= 5) {
          const double len = std::ldexp(1.0, m);
          add_block(shift(e, 1.0 - len), m);
          e = shift(e, -len);
          if (stop_down(shift(e, 1.0), kNaN)) return;
          back = kRetry;
          continue;
        }
        wait = back;
        back = std::min(2 * back, kMaxRetry);
      }
      if (wait > 0) --wait;
      Kernel::Point p{};
      const double lp = k_.logpmf(e, &p);
      if (e.h >= kMaxExact) {
        capped_ = !first_is_sum_down(e);
        return;
      }
      add(e, lp, 1.0);
      if (last_p_ <= 1e-17 * s_[0] && stop_down(e, lp)) return;
      e = shift(e, -1.0);
    }
  }

private:
  friend class ScoreSum; // uses the bounds for P
  const Kernel& k_;
  double k0;
  int jmax;
  double lref = -kInf, s_[3] = {0.0, 0.0, 0.0}, comp_[3] = {0.0, 0.0, 0.0}, err_ = 0.0, terms_ = 0.0;
  bool capped_ = false, relative_to_rest_ = false, has_top_ = false;
  unsigned count_ = 0;
  DD top_{-1.0, 0.0};
  double rest_ = 0.0, last_p_ = 0.0;
  // Single terms added before a block is tried again after a refusal, doubled at each further refusal.
  // Any values are valid: a block replaces single terms and changes the sum by less than its error bound.
  static constexpr int kRetry = 8, kMaxRetry = 256;

  // Truncation errors are kept below 1e-17 of this value
  double scale() const noexcept {
    // 1e-290 keeps the truncation error, 1e-307, a normal number when the other terms underflow
    return (relative_to_rest_ && has_top_) ? std::min(s_[0], std::max(rest_, 1e-290)) : s_[0];
  }

  void acc(int j, double t) noexcept {
    const double s = s_[j] + t;
    comp_[j] += (std::fabs(s_[j]) >= std::fabs(t)) ? (s_[j] - s) + t : (t - s) + s_[j];
    s_[j] = s;
  }

  void add(DD k, double lp, double weight) noexcept {
    terms_ += 1.0;
    if ((++count_ & 1023u) == 0 && (detail::interrupted(1024) || terms_ > LAGRANGEDIST_MAX_TERMS)) capped_ = true;
    if (std::isnan(lp)) capped_ = true; // the sum is not known
    if (std::isnan(lp) || lp == -kInf) return;
    bool largest = false;
    if (s_[0] == 0.0 || lp > lref) {
      largest = true;
      const double f = (s_[0] == 0.0) ? 0.0 : std::exp(lref - lp);
      for (int j = 0; j <= jmax; ++j) { s_[j] *= f; comp_[j] *= f; }
      err_ *= f;
      lref = lp;
      rest_ = (rest_ + (has_top_ ? 1.0 : 0.0)) * f + ((weight == 1.0) ? 0.0 : weight);
      has_top_ = weight == 1.0;
      top_ = k;
    }
    const double dl = lp - lref;
    double p = weight;
    // Weights reach 2^900, so their product with a subnormal exponential is formed in logarithms
    if (dl != 0.0) p = (dl > -700.0) ? weight * std::exp(dl) : std::exp(dl + std::log(weight));
    last_p_ = p;
    if (!largest) rest_ += p;
    acc(0, p);
    for (int j = 1; j <= jmax; ++j) { p *= detail::dd_minus(k, k0); acc(j, p); }
  }

  void add_block(DD l, int m) noexcept {
    const double eb = error_bound_log(l, m);
    const BlockRule& r = block_rule(m);
    const double len = std::ldexp(1.0, m), mid = 0.5 * (len - 1.0);
    for (int i = 0; i < 16; ++i) {
      const DD x = detail::dd_shift(l, mid + r.x[i] * len);
      add(x, k_.logpmf(x), r.w[i] * len);
    }
    err_ += std::exp(eb - lref);
  }

  // log P is evaluated at the nodes x = x.h + x.l themselves, without rounding them to doubles: x.l enters
  // through y - mu and, for b < 0, through A(y) and A(y) + beta.

  // Logarithm of a bound on the error of the 16-point rule on {l, ..., l + 2^m - 1}. A Gaussian rule
  // of degree 31 has error at most (4/3) 2^m 4^-31 S, S the maximum of |P| on the ellipse with foci at
  // the ends of the block and semi-axes (17/8) H, (15/8) H. S is bounded (I) through
  // P = sqrt{J''/(2 pi)} exp(-J - s(y) - s(A/beta) + s(M/beta)) when A > 0, and (II) through
  // 1/Gamma(A/beta + 2), which is entire, when A/beta >= -1.3.
  double error_bound_log(DD l, int m) const noexcept {
    const double H = 0.5 * (std::ldexp(1.0, m) - 1.0), eta = 1.875 * H;
    const DD dl = detail::dd_shift(l, -1.125 * H), dr = detail::dd_shift(l, 3.125 * H);
    const double xl = dl.h, xr = dr.h;
    if (!(xl >= 1.0)) return kInf;
    const double be = k_.be, b = k_.b, a = k_.a;
    const Kernel::Point pl = k_.point(dl), pr = k_.point(dr);
    // No bound without both ends: std::min and std::max can drop a NaN. A NaN of A is also one of M.
    if (std::isnan(pl.M) || std::isnan(pr.M)) return kInf;
    const double Am = std::min(pl.A, pr.A), Mm = std::min(pl.M, pr.M);
    if (!(Mm > 0.0)) return kInf;
    const double s_xl = detail::stirling_rem(xl);
    double sup = kInf;
    if (Am > 0.0) {
      const bool straddle = pl.d <= 0.0 && pr.d >= 0.0;
      const double rl = straddle ? 0.0 : k_.rate(pl), rr = straddle ? 0.0 : k_.rate(pr);
      if (std::isnan(rl) || std::isnan(rr)) return kInf; // no bound without both end rates
      const double jmin = std::min(rl, rr);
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
        const double vl = V(pl), vr = V(pr);
        const double v = k_.la - k_.lbe - 0.5 * (std::log(xl) + std::log(nl)) + (std::isnan(vr) ? kNaN : std::max(vl, vr))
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
  bool small_error(DD l, int m) const noexcept {
    double v0 = lref + std::log(scale()), v2 = lref + std::log(s_[2]);
    const double e = error_bound_log(l, m) - kLogTrunc;
    if (!(s_[0] > 0.0) || (jmax == 2 && !(s_[2] > 0.0))) {
      if (e == kInf) return false;
      block_sums(l, m, v0, v2);
    }
    if (!(e <= v0)) return false;
    if (jmax == 0) return true;
    const double H = 0.5 * (std::ldexp(1.0, m) - 1.0);
    const double D = std::max(std::fabs(detail::dd_minus(l, k0) - 1.125 * H), std::fabs(detail::dd_minus(l, k0) + 3.125 * H)) + 1.875 * H;
    return e + 2.0 * std::log(D) <= v2;
  }

  // Logarithms of the block sums of P(k) and (k - k0)^2 P(k) by the 16-point rule
  void block_sums(DD l, int m, double& v0, double& v2) const noexcept {
    const BlockRule& r = block_rule(m);
    const double len = std::ldexp(1.0, m), mid = 0.5 * (len - 1.0);
    double lp[16], u[16], top = -kInf, t0 = 0.0, t2 = 0.0;
    for (int i = 0; i < 16; ++i) {
      const DD x = detail::dd_shift(l, mid + r.x[i] * len);
      u[i] = detail::dd_minus(x, k0) / len;
      lp[i] = k_.logpmf(x);
      top = std::max(top, lp[i]);
    }
    for (int i = 0; i < 16; ++i) {
      const double p = r.w[i] * std::exp(lp[i] - top);
      t0 += p;
      t2 += p * u[i] * u[i];
    }
    v0 = top + std::log(t0) + m * kLn2;
    v2 = top + std::log(t2) + 3.0 * m * kLn2;
  }

  // Block exponent for a block with at most `size` counts that starts from the scale of the PMF at x;
  // 0 when single terms are to be used
  int first_exponent(DD x, double size) const noexcept {
    const Kernel::Point p = k_.point(x);
    if (k_.b < 0.0 && p.A < 2.0 * k_.be) {
      size = std::min(size, 0.5 * k_.be / (-k_.b));
    } else if (p.A > 0.0) {
      size = std::min(size, 2.0 * std::exp(-0.5 * k_.log_rate_d2(p)));
      if (size >= 32.0) size = std::min(size, 4.0 / std::fabs(k_.rate_d1(p)));
    }
    return (size >= 32.0) ? std::ilogb(size) : 0;
  }
  // Smallest exponent: 32 counts. Above kMaxExact the ends of a block at x are rounded by up to 2^-105 x
  // counts: that is below 2^-53 of its length from the exponent ilogb(x) - 52 on, and negligible for every
  // length once 2^-105 x P(x) is below 1e-17 of the sum.
  int min_exponent(DD x) const noexcept {
    if (x.h < kMaxExact) return 5;
    const bool negligible = s_[0] > 0.0
      && k_.logpmf(x) + std::log(x.h) - 105.0 * kLn2 <= kLogTrunc + std::log(scale()) + lref;
    return std::ilogb(x.h) - (negligible ? 100 : 52);
  }
  int block_up(DD l, DD last) const noexcept {
    int m = first_exponent(l, std::min(0.5 * l.h, count(l, last)));
    const int low = min_exponent(l);
    while (m >= low && !small_error(l, m)) --m;
    return (m >= low) ? m : 0;
  }
  int block_down(DD e, DD low_end) const noexcept {
    int m = first_exponent(e, std::min(0.25 * e.h, count(low_end, e)));
    const int low = min_exponent(e);
    while (m >= low && !small_error(detail::dd_shift(e, 1.0 - std::ldexp(1.0, m)), m)) --m;
    return (m >= low) ? m : 0;
  }
  // Number of counts in {x, ..., y}
  static double count(DD x, DD y) noexcept { return (y.h == kInf) ? kInf : (y.h - x.h) + (y.l - x.l) + 1.0; }

  // Logarithm of a bound on P(k+1)/P(k) for all k >= y in the support when b < 0. While A >= beta the PMF
  // is log-concave and the ratio at y is a bound: it is the difference of two log-probabilities, raised by
  // its largest rounding error, or, since J is convex and s(y) - s(y+1) <= log(1 + 1/y) / 2,
  //   -J'(y) - log(1 + b/A) / 2, plus -log(1 + th/M) / 2 + s(M/beta + th/beta) - s(M/beta) for th < 0,
  // which has no cancellation. Once A < beta it is beta max{1, 2/((1 - beta)(y - 1))}^(|b|/beta).
  // P(l) <= sum_{k >= l} P(k) <= P(l) / (1 - e^lr): the first term is added as the whole sum if the
  // logarithms of both bounds agree within 2^-51 of their size, the rounding error of log P(l)
  bool first_is_sum_up(DD l) noexcept {
    Kernel::Point p{};
    const double lp = k_.logpmf(l, &p);
    if (!(s_[0] == 0.0 && p.d > 0.0 && lp > -kInf)) return false;
    const double lr = (k_.b >= 0.0) ? -k_.rate_d1(p) : log_majorant(l, lp);
    if (!(lr < 0.0 && -std::log(-std::expm1(lr)) <= -0x1p-51 * lp)) return false;
    add(l, lp, 1.0);
    return true;
  }
  // The same for sum_{k <= e} P(k), with the bound of stop_down
  bool first_is_sum_down(DD e) noexcept {
    Kernel::Point p{};
    const double lp = k_.logpmf(e, &p);
    if (!(s_[0] == 0.0 && p.d < 0.0 && lp > -kInf)) return false;
    if (!(std::max(log_lower_bound(p), k_.lp0) + kLn2 - lp <= -0x1p-51 * lp)) return false;
    add(e, lp, 1.0);
    return true;
  }
  double log_majorant(DD y2, double lp) const noexcept {
    const double y = y2.h;
    const double be = k_.be, b = k_.b, cc = (be == 0.0) ? kInf : -b / be;
    const Kernel::Point p = k_.point(y2);
    double lr = -kInf;
    if (cc >= 0.5 || p.A >= be) {
      const double lp1 = k_.logpmf(detail::dd_shift(y2, 1.0));
      if (std::isnan(lp1)) return kNaN;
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
  bool stop_up(DD y, DD last, double lp) const noexcept {
    const double yk = detail::dd_minus(y, k0);
    if (!(s_[0] > 0.0 && detail::dd_minus(y, k_.mu) > 0.0 && yk > 0.0 && y.h > 1.0 && detail::dd_less(y, last))) return false;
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
    lr += jmax * std::log1p(1.0 / yk);
    // sum_{i=1}^{n} e^{i lr}, n = last - y, is at most 1/(e^{-lr} - 1) and at most n max(1, e^{n lr})
    const double n = count(y, last) - 1.0;
    double T = (n < kInf) ? std::log(n) + std::max(n * lr, 0.0) : kInf;
    if (lr < 0.0) T = std::min(T, -std::log(std::expm1(-lr)));
    T += lp;
    return T <= le0 && (jmax < 2 || 2.0 * std::log(yk) + T <= std::log(1e-17 * s_[2]) + lref);
  }

  // Logarithm of the bound kq e^{-J(y)} / {1 - e^{J'(y)}} on sum_{k=1}^{y} P(k), y < mu
  double log_lower_bound(const Kernel::Point& p) const noexcept {
    const double kq = (k_.b >= 0.0) ? 0.4 : 0.44 * k_.a / std::sqrt(std::min(k_.a, k_.mu) * k_.om * k_.mu);
    return std::log(kq) - k_.rate(p) - std::log(-std::expm1(k_.rate_d1(p)));
  }

  // Lower sums stop when P(0) + sum_{k=1}^{y} P(k) <= P(0) + kq e^{-J(y)} / {1 - e^{J'(y)}} is
  // negligible, y < mu; kq bounds the factor of e^{-J}
  bool stop_down(DD y, double lp) const noexcept {
    if (!(s_[0] > 0.0 && y.h >= 2.0 && detail::dd_minus(y, k_.mu) < 0.0)) return false;
    // The bound is at least P(y)
    if ((std::isnan(lp) ? std::exp(k_.logpmf(y) - lref) : last_p_) > 1e-17 * scale()) return false;
    const Kernel::Point p = k_.point(y);
    const double B = std::exp(log_lower_bound(p) - lref) + std::exp(k_.lp0 - lref);
    return B <= 1e-17 * scale() && (jmax < 2 || k0 * k0 * B <= 1e-17 * s_[2]);
  }
};

// Probability law with a finite or infinite support 0..xm: the untruncated LKD for phi >= phi_min, or
// the mass function restricted to its support (and to t_cap, if positive) and normalized
struct Law {
  Kernel k;
  double xm = kInf;                  // last count, rounded above 2^53
  DD last{kInf, 0.0};                // last count
  bool closed = true;                // FALSE: only a lower bound of the last count is known
  bool proper = true;                // FALSE: unnormalized product formula with phi < phi_min
  double log_z = 0.0, terms = 0.0, err = 0.0;
  double top = -1.0, lp_top = 0.0;   // count with probability above 1/2, if any, and log P(top)
  double zero_from = kInf;           // without a normalizer: P(y) = 0 for y >= zero_from

  Law() = default;
  // With normalize_now = FALSE the caller sets log_z, top and lp_top for a finite support
  Law(double mu, double phi, double beta, bool truncate, int t_cap = -1, bool normalize_now = true) noexcept {
    k.make(mu, phi, beta);
    if (k.degenerate) { last = {0.0, 0.0}; xm = 0.0; return; }
    last = k.support_end(closed);
    if (truncate && t_cap > 0 && last.h > t_cap) {
      last = {static_cast<double>(t_cap), 0.0};
      closed = true;
    }
    xm = last.h;
    if (!(std::isfinite(k.lp0) && k.a < kInf && mu * k.W.h < kInf)) { // a = mu w or mu W overflows
      log_z = kNaN;
      proper = truncate || !(k.b < 0.0);
      // For w > 4, mu >= 1 and y >= mu (1 + 4/w), A(y) + beta = -w (y - mu) + om y + beta < 0, since
      // 4 mu > 2 mu + 1 at the smallest such y and w > om; 2^-50 covers the rounding of the product
      if (k.b < 0.0 && k.w > 4.0) zero_from = std::max(2.0, std::max(k.mu, 1.0) * (1.0 + 4.0 / k.w + 0x1p-50));
      return;
    }
    if (!truncate) {
      // Within 16 units in the last place of phi_min, the rounding of phi obtained from other
      // parameters, the product formula sums to 1 to double precision and is a law
      proper = !(k.b < 0.0) || -k.b * k.K <= 16.0 * std::numeric_limits<double>::epsilon() * (k.c.h + k.abi);
      return;
    }
    if (xm < kInf && normalize_now) normalize();
  }

  // Smallest double not below the last count, where F reaches 1 on the grid of doubles
  double end_up() const noexcept { return (last.l > 0.0) ? std::nextafter(xm, kInf) : xm; }

  // log P(y) for a count y
  double logpmf(double y) const noexcept {
    if (std::isnan(log_z)) return (y >= zero_from) ? -kInf : kNaN;
    if (!before_end(y)) return -kInf;
    return (y == top) ? lp_top : normalized(y, k.logpmf(y));
  }

  // The same for y <= xm when lp = k.logpmf(y) is known
  double normalized(double y, double lp) const noexcept {
    if (y == top) return lp_top;
    return (xm < kInf && proper) ? std::min(lp - log_z, 0.0) : lp; // in this order NaN is kept
  }

  // y <= last count; where that is not known exactly the mass function decides
  bool before_end(double y) const noexcept { return !closed || !detail::dd_less(last, DD{y, 0.0}); }

  // log P(Y > q) and log P(Y <= q) by direct summation, for an integer q >= 0. A side that contains
  // the mode is summed outward from c0 = min(floor(mu), xm).
  double log_upper(double q) const noexcept {
    if (closed && !detail::dd_less(DD{q, 0.0}, last)) return -kInf;
    const double c0 = std::min(std::floor(k.mu), xm);
    LawSum s(k, 0.0, 0);
    if (c0 - q > 1.0) {
      s.up({c0, 0.0}, last, closed);
      s.down(detail::two_sum(c0, -1.0), detail::two_sum(q, 1.0));
    } else {
      s.up(detail::two_sum(q, 1.0), last, closed);
    }
    return finish(s);
  }
  double log_lower(double q) const noexcept {
    if (closed && !detail::dd_less(DD{q, 0.0}, last)) {
      if (proper) return 0.0;
      q = xm;
    }
    const double c0 = std::min(std::floor(k.mu), xm);
    LawSum s(k, 0.0, 0);
    s.down({std::min(q, c0), 0.0}, {0.0, 0.0});
    if (q > c0) s.up(detail::two_sum(c0, 1.0), {q, 0.0});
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
    if (k.degenerate || (proper && closed && !detail::dd_less(DD{q, 0.0}, last))) {
      ls = -kInf;
      is_lower = false;
    } else if (!proper) {
      // Each tail of the product formula is the sum of its own terms, at most 1: both are monotone in q, but
      // they need not add to 1
      is_lower = lower_tail;
      ls = lower_tail ? log_lower(q) : log_upper(q);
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
      s.up(detail::two_sum(c, 1.0), last, closed);
      s.down(detail::two_sum(c, -1.0), {0.0, 0.0});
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
    return s.capped() ? kNaN : std::min(s.log_value() - log_z, 0.0);
  }

  // Sum over 0..xm. Terms are held relative to the largest one, since the log-probability at floor(mu)
  // can be thousands of units below the maximum.
  void normalize() noexcept {
    const double k0 = std::min(std::floor(k.mu), xm);
    LawSum s(k, k0, 0);
    s.resolve_rest();
    s.up({k0, 0.0}, last, closed);
    s.down(detail::two_sum(k0, -1.0), {0.0, 0.0});
    terms = s.terms();
    if (s.capped()) { log_z = kNaN; return; }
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
