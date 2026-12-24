# lagrangedist 0.1.0

* Density, distribution, quantile and random generation functions for the
  Lagrangian Katz (`dlkd()`), zero-inflated Lagrangian Katz (`dzilkd()`),
  quasi-binomial type II (`dqbd2()`) and quasi-Polya type II (`dqpd2()`)
  distributions.
* Truncated and normalized Lagrangian Katz form (`truncate = TRUE`).
* Mass functions, tail probabilities and quantiles keep their relative accuracy
  for large means, large dispersion and long supports; counts may exceed
  `.Machine$integer.max`.
* Long computations can be interrupted by the user.
* Header-only C++ interface with derivatives of the log mass functions.
  `lkd::xmax_support_orth(mu, phi, beta)` gives the end of the support without a
  tolerance, or `lkd::kMaxCount` when it is at or above that value.
