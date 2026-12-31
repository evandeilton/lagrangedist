# Changelog

## lagrangedist (development version)

- The package has a website,
  <https://evandeilton.github.io/lagrangedist/>.

- The vignettes analyze real data.
  [`vignette("lagrangedist")`](https://evandeilton.github.io/lagrangedist/articles/lagrangedist.md)
  chooses a distribution for a set of counts and derives the
  distributions, the new
  [`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md)
  fits regressions to overdispersed counts, underdispersed counts and
  numbers of successes, and the new
  [`vignette("cpp-interface")`](https://evandeilton.github.io/lagrangedist/articles/cpp-interface.md)
  fits a regression with the C++ headers.

## lagrangedist 0.1.3

- In the C++ interface, the derivatives of `qpd2_deriv_scalar()` in `s`
  and `r` at 0 and `size` keep their relative accuracy when that count
  has a probability near 1.

## lagrangedist 0.1.2

- A call whose warning is caught with
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html), or turned into
  an error by `options(warn = 2)`, releases its memory. After such a
  warning in a sampler, `.Random.seed` includes the numbers already
  used.
- `n.threads` must be a single integer: `NA`, fractions and vectors are
  an error, and values below 1 mean one thread. At most as many threads
  are used as there are processors available, so that a very large value
  does not end the session.
- [`dqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
  keeps its relative accuracy at 0 and `size` for large sizes when that
  probability is near 1, and is much faster there.
- [`pqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
  and
  [`qqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
  compute only the terms they need, so that end probabilities, short
  tails and narrow distributions are fast for large sizes.
  [`pqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
  gives identical values for repeated and for single parameters, and the
  alias method of
  [`rqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
  uses less memory.
- In the C++ interface, `qpd2_canonical_fisher_scalar()` is accurate for
  very small `p` and `NaN` when a gradient is infinite. Infinite
  derivatives of `qpd2_deriv_scalar()` are documented.
- In the C++ interface, the derivatives of `eval_trunc_orth()` keep
  their accuracy when `phi` is far below its minimum. The argument
  `log_a` of `derivs_orth()` and `derivs_orth_real()` is now called
  `full`; with `false` the derivatives in `mu` also leave out
  `a psi(beta)`.
- With `truncate = FALSE` and `phi` below its minimum, each tail of
  [`plkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
  and
  [`pzilkd()`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)
  is the sum of the probabilities on its side, at most 1, so that the
  upper tail is monotone in `q`. Upper quantiles of
  [`qlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
  and
  [`qzilkd()`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)
  follow it.
- In the C++ interface, `eval_trunc_orth()` adds long supports in blocks
  with an error bound: with `phi` next to its minimum, an evaluation at
  `beta = -1e6` takes about 0.02 seconds instead of half a minute, and
  the result is valid down to `beta` near -1e13.

## lagrangedist 0.1.1

First release.

- Density, distribution, quantile and random generation functions for
  the Lagrangian Katz
  ([`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)),
  zero-inflated Lagrangian Katz
  ([`dzilkd()`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)),
  quasi-binomial type II
  ([`dqbd2()`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md))
  and quasi-Polya type II
  ([`dqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md))
  distributions.
- Truncated and normalized Lagrangian Katz form, which covers
  underdispersion (`truncate = TRUE`).
  [`lkd_is_truncated()`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md)
  and
  [`lkd_support_end()`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md)
  give the regime and the last count.
- Mass functions, both tails and quantiles keep their relative accuracy
  for large means, large dispersion and long supports. A value that
  cannot be computed is `NaN` with a warning.
- Random streams depend only on the seed and the arguments, not on the
  platform or the number of threads, up to ties with a rounded
  probability described in the help pages.
- Header-only C++ interface with the derivatives of the log mass
  functions, for use through `LinkingTo`; see
  [`?lagrangedist`](https://evandeilton.github.io/lagrangedist/reference/lagrangedist-package.md).
