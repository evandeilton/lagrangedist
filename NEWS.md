# lagrangedist 0.1.0

* Density, distribution, quantile and random generation functions for the
  Lagrangian Katz (`dlkd()`), zero-inflated Lagrangian Katz (`dzilkd()`),
  quasi-binomial type II (`dqbd2()`) and quasi-Polya type II (`dqpd2()`)
  distributions.
* Truncated and normalized Lagrangian Katz form (`truncate = TRUE`).
* `lkd_is_truncated()` and `lkd_support_end()` give the regime and the last count.
* Mass functions, tail probabilities and quantiles keep their relative accuracy
  for large means, large dispersion and long supports; counts may exceed
  `.Machine$integer.max`.
* Long computations can be interrupted by the user.
* Header-only C++ interface with derivatives of the log mass functions.
  `lkd::xmax_support_orth(mu, phi, beta)` gives the end of the support without a
  tolerance, or `lkd::kMaxCount` when it is at or above that value.
* Derivatives of the truncated form stay accurate next to a change of the support.
* Derivatives of the LKD log mass function in `beta` keep their relative accuracy at
  large means and as `beta` approaches 0, at a cost that does not grow with the count.
  A result with a derivative outside the range of doubles is reported as not valid.
* `lkd::derivs_orth_real()` gives the same derivatives for counts above the `int`
  range and for real counts from 10 on, for use in quadrature rules.
* `dqbd2()` and `dqpd2()` keep their relative accuracy for every `prob`, and
  while `size * s`, `size * r` and their sum are below the largest double.
* `dqbd2()`, `dqpd2()` and the QPD-II derivatives of the C++ interface keep their
  accuracy next to the boundary of the parameter space and where `size * s + r` is
  close to 0.
* `lkd_is_truncated()` compares `phi` with its minimum exactly for every `beta`.
* `dlkd()`, `plkd()` and `qlkd()` keep their relative accuracy at `phi = 1` for every
  nonzero `beta` next to 0, down to the smallest double, also with means below 1e-90.
* The streams of `rlkd()`, `rzilkd()`, `rqbd2()` and `rqpd2()` depend only on the seed and
  the arguments, not on the platform or its C++ library, up to ties with a rounded
  probability, which are described in the help pages.
