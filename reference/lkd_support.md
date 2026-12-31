# Truncated Regime and Support of the Lagrangian Katz Distribution

`lkd_is_truncated` tells whether a dispersion index is below the minimum
of the distribution on all non-negative integers, and `lkd_support_end`
gives the largest count with positive probability.

## Usage

``` r
lkd_is_truncated(phi, beta = 0)

lkd_support_end(mu, phi = 1, beta = 0)
```

## Arguments

- phi:

  Numeric vector of positive dispersion indices; `Inf` is allowed.

- beta:

  Numeric vector of shape parameters, `beta < 1`.

- mu:

  Numeric vector of non-negative mean parameters.

## Value

`lkd_is_truncated` returns a logical vector and `lkd_support_end` a
numeric vector. The length is that of the longest argument, to which the
others are recycled, or zero if any argument has length zero. The
support end is `Inf` when the distribution is not truncated and 0 for
the point mass at zero (`mu = 0` or `phi = Inf`). It does not depend on
a truncation point `t.cap`. Above \\2^{53}\\ it is rounded up to a
double.

An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu < 0`,
`mu = Inf`, `phi <= 0`, `beta >= 1` or `beta = -Inf`) give a warning and
`NA` in `lkd_is_truncated` or `NaN` in `lkd_support_end`, which also
returns `NaN` with a warning when the exact test leaves the range of
double precision.

## Details

The mass function of
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
is positive for every count when \$\$\phi \ge \phi\_{\min}(\beta) =
\max\\1 - \beta,\\ 1/(1 - \beta)\\.\$\$ For \\\phi \<
\phi\_{\min}(\beta)\\, the truncated regime, its factors are all
positive only for \\y = 0, \ldots, x\_{\max}\\. `lkd_is_truncated`
returns `TRUE` in this case and `lkd_support_end` returns \\x\_{\max}\\;
see the sections *Truncated form* and *Numerical evaluation* of
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md).

The regime, and whether a count up to \\2^{105}\\ is in the support, are
decided by the exact sign of the corresponding quantity, on the supplied
values and without a tolerance; a support end above \\2^{105}\\ has a
relative error of at most \\2^{-103}\\ before it is rounded to a double.
The two functions are the tests used by `dlkd`, `plkd`, `qlkd` and
`rlkd` with `truncate = TRUE`. Hence a value of `phi` computed as
`1 / (1 - beta)` can be in the truncated regime because of its rounding,
with a very distant support end. At equality, as for the binomial
distribution, the first count with a zero factor is outside the support.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

## See also

[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
for the distribution.

Other discrete distribution families:
[`lkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
[`qbd2`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md),
[`qpd2`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md),
[`zilkd`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)

## Examples

``` r
# phi_min(0) = 1 and phi_min(0.5) = phi_min(-1) = 2
lkd_is_truncated(phi = c(0.8, 1, 1.5, 2), beta = c(0, 0, 0.5, -1))
#> [1]  TRUE FALSE  TRUE FALSE

# The support end increases with mu and with phi
lkd_support_end(mu = c(1, 3, 10), phi = 0.6)
#> [1]  4 13 44
lkd_support_end(mu = 3, phi = c(0.3, 0.6, 0.9, 1))
#> [1]   6  13  58 Inf

# It is the last count with positive probability
m <- lkd_support_end(mu = 3, phi = 0.6)
dlkd(m + 0:1, mu = 3, phi = 0.6, truncate = TRUE)
#> [1] 1.617254e-22 0.000000e+00

# Binomial distribution with size 10
lkd_support_end(mu = 3, phi = 0.7, beta = 0.3)
#> [1] 10
```
