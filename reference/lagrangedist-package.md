# lagrangedist: Lagrangian and Quasi-Probability Discrete Distributions

Density, distribution, quantile and random generation functions for
count and bounded count distributions described by Consul and Famoye
(2006).

## Details

### Distribution families

|  |  |  |
|----|----|----|
| **Functions** | **Distribution** | **Support** |
| [`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md) | Lagrangian Katz, also truncated and normalized | counts, or finite |
| [`dzilkd()`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md) | Zero-inflated Lagrangian Katz | counts, or finite |
| [`dqbd2()`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md) | Quasi-binomial of type II | 0 to `size` |
| [`dqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md) | Quasi-Polya of type II | 0 to `size` |

Each family has the usual four functions, with prefixes `d`, `p`, `q`
and `r`.

### C++ header interface

The computations are implemented in headers installed with the package,
which other packages can use through
`LinkingTo: Rcpp, RcppArmadillo, lagrangedist` in `DESCRIPTION` and
`#include <lagrangedist.h>` in the C++ sources. The package also needs
`Imports: Rcpp` with `importFrom(Rcpp, sourceCpp)` in `NAMESPACE`,
`SystemRequirements: C++17`, and the libraries used by the headers, with
the line `PKG_LIBS = $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)` in
`src/Makevars` and `src/Makevars.win`. The interface consists of scalar
functions in two namespaces:

|               |                                |                            |
|---------------|--------------------------------|----------------------------|
| **Namespace** | **Name**                       | **Content**                |
| `lkd`         | `logpmf_orth`                  | log mass                   |
| `lkd`         | `logpmf_mubbeta`               | log mass                   |
| `lkd`         | `derivs_orth`                  | derivatives                |
| `lkd`         | `derivs_orth_real`             | derivatives, real counts   |
| `lkd`         | `eval_trunc_orth`              | truncated form             |
| `lkd`         | `xmax_support_orth`            | last count                 |
| `lkd`         | `xmax_support`                 | last count, rounded        |
| `lkd`         | `lkd_cdf_scalar`               | distribution               |
| `lkd`         | `lkd_quantile_scalar`          | quantile                   |
| `lkd`         | `rlkd_inversion`               | sampling                   |
| `lkd`         | `rlkd_branching`               | sampling                   |
| `lkd`         | `rlkd_auto`                    | sampling                   |
| `lkd`         | `zilkd_logpmf_scalar`          | zero-inflated log mass     |
| `lkd`         | `zilkd_cdf_scalar`             | zero-inflated distribution |
| `lkd`         | `zilkd_quantile_scalar`        | zero-inflated quantile     |
| `qpd2`        | `check_qpd2_full_domain`       | parameter check            |
| `qpd2`        | `qpd2_logpmf_scalar`           | log mass                   |
| `qpd2`        | `qpd2_deriv_scalar`            | derivatives                |
| `qpd2`        | `qpd2_canonical_fisher_scalar` | information                |
| `qpd2`        | `qpd2_cdf_scalar`              | distribution               |
| `qpd2`        | `qpd2_quantile_scalar`         | quantile                   |
| `qpd2`        | `qpd2_rng_inversion_u`         | sampling                   |
| `qpd2`        | `AliasTable`                   | sampling                   |

Both namespaces are inside `lagrangedist`. Derivatives from the
functions `derivs_orth`, `derivs_orth_real` and `eval_trunc_orth` are
taken with respect to \\(\mu, \phi, \beta)\\; those of
`qpd2_deriv_scalar` and the expected information matrix are with respect
to \\(p, s, r)\\. `eval_trunc_orth` also gives the normalizing constant
and the moments, and the sampling functions of `lkd` take a
user-supplied generator. `xmax_support_orth` and `xmax_support` take
\\(\mu, \phi, \beta)\\ and \\(a, b, \beta)\\ and return an `int`: -1 for
a law that is not truncated, and at most `lkd::kMaxCount`, which stands
for every larger count. An end that cannot be formed in double precision
is replaced by an integer lower bound of it, for which
[`lkd_support_end()`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md)
gives `NaN`; `xmax_support` then returns 1. The argument `order` of the
derivative functions selects the value only (0), the gradient (1) or the
gradient and Hessian (2). `derivs_orth_real` takes the count as a
`double`: any non-negative integer, or a real number of at least 10,
where the log mass is continued through the gamma function, as needed by
quadrature rules over long supports.

The derivatives of `eval_trunc_orth` are sums over the support. For
4,427 parameter sets with \\\phi/\phi\_{\min}\\ from 1e-20 to 1 and
supports of up to 1,100 counts, the largest error of a derivative was
4e-12 times the larger of one and its absolute value. After 65,536
counts the rest of a support is added in blocks with an error bound.
With \\\beta\\ between -1e9 and -1e4 or \\1 - \beta\\ between 1e-9 and
1e-4, the largest error measured was 2e-13 and an evaluation took at
most 0.05 seconds. The result is not valid when the counts that
contribute to the sums exceed about 9e15, as for \\\phi\\ next to
\\\phi\_{\min}\\ at \\\beta\\ near -1e14. It is also not valid when
counts above `.Machine$integer.max` contribute and cannot be added in
blocks, as at \\\beta = 0\\ or where more than 131,072 blocks or single
counts would be needed. `qpd2_deriv_scalar` requires at least one trial.
A derivative above the largest double, such as a second derivative for
\\p\\ near 1e-160, is infinite with its sign, and `valid` is still
`true`: the value and the other derivatives can be used, so a caller
that needs finite derivatives has to check them.
`qpd2_canonical_fisher_scalar` returns a matrix of `NaN` if the gradient
at some count is infinite, as for \\p\\ near 1e-310.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

## See also

Useful links:

- <https://evandeilton.github.io/lagrangedist/>

- <https://github.com/evandeilton/lagrangedist>

- Report bugs at <https://github.com/evandeilton/lagrangedist/issues>

## Author

**Maintainer**: José Evandeilton Lopes <evandeilton@gmail.com>
([ORCID](https://orcid.org/0009-0007-5887-4084)) \[copyright holder\]

Authors:

- José Evandeilton Lopes <evandeilton@gmail.com>
  ([ORCID](https://orcid.org/0009-0007-5887-4084)) \[copyright holder\]
