# lagrangedist (development version)

* A call whose warning is caught with `tryCatch()`, or turned into an error by
  `options(warn = 2)`, releases its memory. After such a warning in a sampler,
  `.Random.seed` includes the numbers already used.

# lagrangedist 0.1.1

First release.

* Density, distribution, quantile and random generation functions for the
  Lagrangian Katz (`dlkd()`), zero-inflated Lagrangian Katz (`dzilkd()`),
  quasi-binomial type II (`dqbd2()`) and quasi-Polya type II (`dqpd2()`)
  distributions.
* Truncated and normalized Lagrangian Katz form, which covers underdispersion
  (`truncate = TRUE`). `lkd_is_truncated()` and `lkd_support_end()` give the regime
  and the last count.
* Mass functions, both tails and quantiles keep their relative accuracy for large
  means, large dispersion and long supports. A value that cannot be computed is `NaN`
  with a warning.
* Random streams depend only on the seed and the arguments, not on the platform or the
  number of threads, up to ties with a rounded probability described in the help pages.
* Header-only C++ interface with the derivatives of the log mass functions, for use
  through `LinkingTo`; see `?lagrangedist`.
