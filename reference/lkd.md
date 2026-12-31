# The Lagrangian Katz Distribution

Density, distribution function, quantile function and random generation
for the Lagrangian Katz distribution (LKD) of Consul and Famoye (2006,
Chapter 12), parameterized by its mean `mu`, its dispersion index `phi`
and a shape parameter `beta`. A truncated and normalized form on a
finite support is available for dispersion values outside the domain of
the distribution on all non-negative integers.

## Usage

``` r
dlkd(
  x,
  mu,
  phi = 1,
  beta = 0,
  b = NULL,
  log = FALSE,
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)

plkd(
  q,
  mu,
  phi = 1,
  beta = 0,
  b = NULL,
  lower.tail = TRUE,
  log.p = FALSE,
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)

qlkd(
  p,
  mu,
  phi = 1,
  beta = 0,
  b = NULL,
  lower.tail = TRUE,
  log.p = FALSE,
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)

rlkd(
  n,
  mu,
  phi = 1,
  beta = 0,
  b = NULL,
  method = c("auto", "inversion", "branching"),
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)
```

## Arguments

- x, q:

  Numeric vector of quantiles. `dlkd` and `dzilkd` give probability
  zero, with a warning, to non-integer `x`; `plkd` and `pzilkd` round
  `q` down, as `floor(q + 1e-7)`.

- mu:

  Numeric vector of non-negative mean parameters.

- phi:

  Numeric vector of positive dispersion indices, \\\mathrm{Var}(Y)/\mu\\
  on the non-truncated domain; `Inf` is allowed. Ignored if `b` is
  given.

- beta:

  Numeric vector of shape parameters, `beta < 1`.

- b:

  Optional numeric vector of Lagrangian parameters with `b + beta < 1`,
  used instead of `phi`. It is convenient when the model is stated in
  the Lagrangian parameters; for example, `b = 0` with `0 < beta < 1`
  gives the NB1 distribution. It is recycled like the other parameters.

- log, log.p:

  Logical; if `TRUE`, probabilities are given as logarithms.

- truncate:

  Logical; if `TRUE`, the truncated and normalized distribution is used.

- t.cap:

  Upper truncation point, a single integer from 1 to
  `.Machine$integer.max`, or `NULL` for none; other values are an error.
  It has an effect only when the argument `truncate` is `TRUE`.

- n.threads:

  Single integer, the number of OpenMP threads; values below 1 mean one
  thread, and `NA` or a fraction is an error. At most as many threads
  are used as there are processors available, or as `OMP_THREAD_LIMIT`
  allows if that is less. Threads are used only for long inputs and when
  OpenMP is available.

- lower.tail:

  Logical; if `TRUE` (default), probabilities are \\P(Y \le q)\\,
  otherwise \\P(Y \> q)\\.

- p:

  Numeric vector of probabilities.

- n:

  Number of observations. If `length(n) > 1`, the length is taken to be
  the number required.

- method:

  Sampling algorithm: `"auto"` (default), `"inversion"` or
  `"branching"`.

## Value

`dlkd`, `plkd` and `qlkd` return a numeric vector whose length is the
largest of the lengths of the first argument and of the parameters
(`mu`, `beta`, and `phi` or `b`), which are recycled to it; it has
length zero if any of them has length zero. `dlkd` gives the (log) mass,
`plkd` the (log) cumulative or upper tail probability, and `qlkd` the
quantile, which for probability one with `lower.tail = TRUE` (zero with
`lower.tail = FALSE`) is `Inf`, the truncation point when the
distribution is truncated, or 0 for a point mass at zero. `rlkd` returns
an integer vector of length `n`, with the parameters recycled to length
`n`; a parameter of length zero gives `NA` with a warning, and a
negative or missing `n` is an error.

An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu < 0`,
`mu = Inf`, `phi <= 0`, `beta >= 1`, `beta = -Inf`, or `b + beta >= 1`
if `b` is given) and probabilities outside \\\[0, 1\]\\ give `NaN` with
a warning (`NA` for `rlkd`).

## Details

### Probability mass function

In the original parameters \\(a, b, \beta)\\ the probability mass
function (Consul and Famoye, 2006, p. 241, Eq. 12.1) can be written as
\$\$P(Y = y) = \frac{a^{I(y \ge 1)}}{y!} \prod\_{j=1}^{y-1} (a + b y +
\beta j) \exp\\(a + b y)\\\psi(\beta)\\, \quad y = 0, 1, 2, \ldots,\$\$
where empty products equal 1, \\\psi(\beta) = \log(1 - \beta)/\beta\\
and \\\psi(0) = -1\\. The functions use \$\$w = \sqrt{(1 - \beta)/\phi},
\quad a = \mu w, \quad b = 1 - \beta - w,\$\$ with \\\mu \ge 0\\, \\\phi
\> 0\\ and \\\beta \< 1\\.

### Domain on all non-negative integers

The mass function is positive for every \\y \ge 0\\ and sums to one (\\b
\ge 0\\ and \\b + \beta \ge 0\\) when \$\$\phi \ge \phi\_{\min}(\beta) =
\max\\1 - \beta,\\ 1/(1 - \beta)\\.\$\$ On this domain \$\$E(Y) = \mu,
\qquad \mathrm{Var}(Y) = \phi\mu\$\$ (Consul and Famoye, 2006, p. 243,
Eq. 12.12). Since \\\phi\_{\min}(\beta) \ge 1\\, this domain covers
equidispersion and overdispersion only.

### Special cases

- \\\beta = 0\\, \\\phi = 1\\: Poisson with mean \\\mu\\.

- \\\beta = 0\\: generalized Poisson (Consul and Famoye, 2006, p. 165,
  Eq. 9.1) with \\\theta = \mu/\sqrt{\phi}\\ and \\\lambda = 1 -
  1/\sqrt{\phi}\\.

- \\0 \< \beta \< 1\\, \\\phi = 1/(1 - \beta)\\ (that is, \\b = 0\\):
  negative binomial of type 1 (NB1),
  `dnbinom(y, size = mu * (1 - beta) / beta, prob = 1 - beta)`.

- \\0 \< \beta \< 1\\ and \\\phi \ge 1/(1 - \beta)\\: the generalized
  negative binomial distribution of Jain and Consul (1971), with
  \\\theta = \beta\\, \\m = a/\beta\\ and second parameter \\1 +
  b/\beta\\ (Consul and Famoye, 2006, p. 241).

- \\\mu = n\theta\\, \\\phi = 1 - \theta\\, \\\beta = \theta\\ with
  integer \\n\\: the binomial \\(n, \theta)\\ distribution, whose
  support is finite.

- \\\mu = 0\\ or \\\phi = \infty\\: a point mass at zero. In both cases
  \\a = \mu w \to 0\\, so that \\P(0) = \exp\\a \psi(\beta)\\ \to 1\\.
  For \\\phi \to \infty\\ with \\\mu\\ fixed, \\P(Y \> 0)\\ decreases as
  \\\phi^{-1/2}\\, and the mean of the limit is 0, not \\\mu\\.

### Two representations of the shape parameter

At fixed \\(\mu, \phi)\\ the mass function is unchanged when \\\beta\\
is replaced by \\-\beta/(1 - \beta)\\. This corresponds to the two
representations of the negative binomial and of the generalized negative
binomial distribution given by Consul and Famoye (2006, p. 241). The
value of \\\beta\\ is therefore identified from data only up to this
map, and it can be restricted to \\0 \le \beta \< 1\\ without loss of
generality.

The argument `b` replaces `phi` through \\\phi = (1 - \beta)/(1 - b -
\beta)^2\\, defined for \\b + \beta \< 1\\; `mu` remains the mean
parameter, so that \\a = \mu (1 - b - \beta)\\.

## Truncated form

If \\\phi \< \phi\_{\min}(\beta)\\, which includes all underdispersed
cases \\\phi \< 1\\, the factors \\a + b y + \beta j\\ become
non-positive for large \\y\\. They are all positive for \\y = 0, \ldots,
x\_{\max}\\, where \$\$x\_{\max} = \max\\1,\\ \lceil (a + \|\beta\|)/d
\rceil - 1\\, \qquad d = -\\b + \min(\beta, 0)\\ \> 0.\$\$ With
`truncate = TRUE` the mass function is restricted to \\0, \ldots, t\\
and divided by its sum over that set, where \\t = x\_{\max}\\, or
`t.cap` if `t.cap` is smaller. The construction follows the truncated
generalized negative binomial distribution (Consul and Famoye, 2006,
Section 10.10, pp. 217-218). The mean and variance of the truncated
distribution are in general **not** `mu` and `phi * mu`; the difference
is negligible when \\x\_{\max}\\ is far in the upper tail and can be
large for small `mu` or `phi` (see the examples).

With `truncate = TRUE` and \\\phi \ge \phi\_{\min}(\beta)\\, the support
is unchanged if `t.cap` is `NULL`, and is truncated at `t.cap`
otherwise.

With `truncate = FALSE` (the default) and \\\phi \<
\phi\_{\min}(\beta)\\, `dlkd` returns the product formula where all its
factors are positive and 0 elsewhere. These values are in general
**not** a normalized probability mass function, and the results of
`plkd`, `qlkd` and `rlkd` do not then describe a probability
distribution. For finite \\q \ge 0\\, each tail given by `plkd` is then
the sum of the values of `dlkd` on that side of `q`, or 1 if the sum is
larger. Both tails are monotone in `q`, but in general they do not add
to one, and `qlkd` can give different quantiles for `lower.tail = TRUE`
with probability `p` and `lower.tail = FALSE` with `1 - p`. Each
function gives one warning per call in this case. Use `truncate = TRUE`
in this region.

## Numerical evaluation

*Mass function.* With \\w = \sqrt{(1 - \beta)/\phi}\\, \\a = \mu w\\,
\\b = 1 - \beta - w\\, \\A = a + b y\\ and \\M = A + \beta y\\, the
logarithm of the mass function is evaluated for \\y \ge 1\\ as \$\$\log
P(y) = \log\frac{a}{\sqrt{2 \pi y M A}} - J(y) - s(y) - s(A/\beta) +
s(M/\beta),\$\$ \$\$J(y) = D(y, M) + D\\A, (1 - \beta) M\\/\beta, \qquad
D(x, m) = x \log(x/m) + m - x \ge 0,\$\$ where \\s\\ is the remainder of
Stirling's formula for \\\log\Gamma(x + 1)\\. For \\\beta \< 0\\ the
equivalent parameter \\-\beta/(1 - \beta)\\, in \\(0, 1)\\, is used with
the same \\\mu\\ and \\\phi\\. For \\\phi \ge \phi\_{\min}(\beta)\\ all
terms of \\-\log P(y)\\ are nonnegative, so that none cancel, and for
smaller \\\phi\\ \\A\\ is computed in extended precision. The cost does
not depend on \\y\\. For 40,000 parameter sets with means from 1e-12 to
1e10, counts up to 4e15 and \\\phi/\phi\_{\min}\\ from 1e-4 to 1e16, the
error of \\\log P(y)\\ was below 3e-15 times \\1 + \|\log P(y)\| +
\log(1 + y)\\. Above 1e60, \\y\\, \\\mu\\ and \\\beta\\ are scaled by a
power of 2, which multiplies \\A\\, \\M\\ and \\J\\ by the same factor,
and \\\log a = \log\mu + \log w\\ is used where \\a\\ overflows; the
same accuracy was measured on 5,631 parameter sets with means from 1e150
to 1e308. A value below the range of double precision is `-Inf`.

*Support.* For \\\phi \< \phi\_{\min}(\beta)\\ the support is \\0,
\ldots, x\_{\max}\\. With \\\beta \ge 0\\, after the change of parameter
above, a count \\m \> \max(\mu, 1)\\ belongs to it if and only if
\$\$\phi \> (1 - \beta) \left\\\frac{m - \mu}{\beta + (1 - \beta)
m}\right\\^2.\$\$ The comparison is made in exact arithmetic on the
supplied values, without a tolerance; at equality the mass at \\m\\ is
zero, and \\m\\ is outside the support. The right side increases with
\\m\\, so \\x\_{\max}\\ is found by bisection. It is exact up to
\\2^{105}\\, and above that within a relative error of \\2^{-103}\\
before it is rounded to a double. With `truncate = TRUE` the
probabilities are divided by their sum. They are continuous in the
parameters, but change quickly where a count enters the support if
\\\phi\\ is small.

*Tail sums.* `plkd` adds the probabilities of one side, from the mode
outward when that side contains it, relative to the largest one. A side
with probability at most 3/4 is summed and the other is its complement.
For \\y \> \mu\\, \$\$\frac{P(y + 1)}{P(y)} \le e^{-J'(y)} \< 1, \qquad
\sum\_{k \> y} P(k) \le \frac{P(y)}{e^{J'(y)} - 1},\$\$ and the sum
stops when this bound, or its analogue for \\\phi \<
\phi\_{\min}(\beta)\\ or for the lower side, is below 1e-17 of the sum.
Long ranges are divided into blocks of \\2^m\\ counts, each added with a
16-point Gaussian rule for equally spaced points whose error bound is
also kept below 1e-17 of the sum. The number of evaluations therefore
grows slowly with the length of the range: it was about 1,200 for a
support of 1.9e10 counts. In 6,012 comparisons with sums in
high-precision arithmetic, with means up to 3e6 and
\\\phi/\phi\_{\min}\\ from 1e-4 to 1e16, the largest error of a
log-probability was 1.9e-15 times one plus its absolute value. When one
count of a truncated law has probability above 1/2, its logarithm is
\\-\log(1 + r)\\, with \\r\\ the sum of the other probabilities relative
to it, and is accurate also when it is close to 0.

*Quantiles.* `qlkd` returns the smallest integer \\y\\ with \\F(y) \ge
p\\, up to a relative tolerance of 64 unit roundoffs (32 machine
epsilons), where \\F\\ is evaluated by `plkd` with the same `lower.tail`
and `log.p`. Above \\2^{53}\\, where not every integer is a double, it
is the smallest integer representable as a double with that property. It
is monotone in `p` and inverts `plkd` at every `q` where the computed
probability differs from that at `q - 1` and is not 0 or 1. As in base
R, `plkd` uses `floor(q + 1e-7)`, so that a value just below an integer,
such as `2.9999999999`, is treated as that integer.

*Limits.* A sum is returned only when every term is evaluated at an
exact count, or at an exact node of a block over which the summand
varies slowly; otherwise the result is `NaN` with a warning. Counts
inside the sums are pairs of doubles, exact up to \\2^{105}\\ (about
4e31), also where consecutive integers are not doubles. For 20,000 laws
with means from \\2^{40}\\ to \\2^{70}\\, \\\beta\\ from -1e18 to 0.99
and standard deviations from 0.1 to 1e9 times the spacing of doubles at
the mean, none was `NaN` and the largest error of \\\log P(y)\\ and of
both log tails was 3.3e-15 times one plus the absolute value. For \\1 -
\beta\\ about 3e-12 the error reaches about 1.2e-14 on the same scale.
When the mean, the count or the end of the support is above \\2^{105}\\,
the result can be `NaN` with a warning, also if the standard deviation
is many spacings of doubles; the values returned there had errors up to
8.1e-15 for 2,500 laws with means from \\2^{90}\\ to \\2^{200}\\ and
\\\beta\\ from -3e8 to 0.99. A count `x` or `q` above \\2^{53}\\ is the
double supplied, so an integer that is not a double is rounded before
the call.

The result is `NaN` with a warning when the parameters are invalid, when
\\\mu \sqrt{(1 - \beta)/\phi}\\ overflows (\\\mu\\ above 1e154 with a
small \\\phi\\, for example), the law is truncated or a distribution
function is requested, and the count is not outside the support, or when
5e6 evaluations do not bring the bound of a sum below its limit. Long
computations can be interrupted. `rlkd` returns integers, and `NA` with
a warning for a draw of `.Machine$integer.max` or more.

For \\\|\beta\|\\ above 1e100 with a finite support, `qlkd` and `rlkd`
can take about a second per value.

## Random generation

`rlkd` draws one 64-bit seed from the R random number generator and
gives each observation its own C++ `std::mt19937_64` stream. Results are
reproducible with
[`base::set.seed()`](https://rdrr.io/r/base/Random.html) and do not
depend on `n.threads`. With branching the stream depends only on the
seed and the arguments, not on the platform or its C++ library: Poisson,
negative binomial and gamma variates (Hörmann, 1993; Marsaglia and
Tsang, 2000) are computed from the output of the engine by operations
whose rounding is fixed by the IEEE 754 standard. This requires double
arithmetic rounded to nearest, without extended-precision evaluation and
without compiler options that change values, such as `-ffast-math`. With
inversion the same holds unless a uniform number falls within rounding
error of a cumulative probability; the probability of this event is of
the order of 1e-15 times one plus the standard deviation of the counts,
per draw. The methods are

- `"inversion"`: sequential search of the cumulative probabilities
  (Consul and Famoye, 2006, pp. 317-318).

- `"branching"`: total progeny of a Galton-Watson branching process with
  Poisson (\\\beta = 0\\, or \\1 - \beta\\ rounded to 1) or negative
  binomial generations (Consul and Famoye, 2006, Chapter 16). The total
  progeny has the requested distribution only for \\\phi \ge
  \phi\_{\min}(\beta)\\ without a truncation point `t.cap`; observations
  with other parameters are drawn by inversion.

- `"auto"`: branching when \\\phi \ge \phi\_{\min}(\beta)\\, no `t.cap`
  truncation is requested, and either `mu > 25` or the non-negative
  representation of `beta` exceeds 0.6; inversion otherwise.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Consul, P. C. and Famoye, F. (1996). Lagrangean Katz family of
distributions. *Communications in Statistics - Theory and Methods*,
25(2), 415-434.
[doi:10.1080/03610929608831704](https://doi.org/10.1080/03610929608831704)

Hörmann, W. (1993). The transformed rejection method for generating
Poisson random variables. *Insurance: Mathematics and Economics*, 12(1),
39-45.
[doi:10.1016/0167-6687(93)90997-4](https://doi.org/10.1016/0167-6687%2893%2990997-4)

Jain, G. C. and Consul, P. C. (1971). A generalized negative binomial
distribution. *SIAM Journal on Applied Mathematics*, 21(4), 501-513.
[doi:10.1137/0121056](https://doi.org/10.1137/0121056)

Marsaglia, G. and Tsang, W. W. (2000). A simple method for generating
gamma variables. *ACM Transactions on Mathematical Software*, 26(3),
363-372.
[doi:10.1145/358407.358414](https://doi.org/10.1145/358407.358414)

## See also

[`dzilkd()`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)
for the zero-inflated form;
[`lkd_is_truncated()`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md)
and
[`lkd_support_end()`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md)
for the truncated regime;
[`dpois()`](https://rdrr.io/r/stats/Poisson.html) and
[`dnbinom()`](https://rdrr.io/r/stats/NegBinomial.html) for special
cases.

Other discrete distribution families:
[`lkd_support`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md),
[`qbd2`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md),
[`qpd2`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md),
[`zilkd`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)

## Examples

``` r
# The mass function sums to one; mean mu and variance phi * mu
y <- 0:500
f <- dlkd(y, mu = 3, phi = 2, beta = 0.3)
m <- sum(y * f)
c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#>    total     mean variance 
#>        1        3        6 

# Poisson and NB1 special cases
all.equal(dlkd(0:10, mu = 3), dpois(0:10, 3))
#> [1] TRUE
all.equal(dlkd(0:10, mu = 3, phi = 1 / 0.6, beta = 0.4),
          dnbinom(0:10, size = 3 * 0.6 / 0.4, prob = 0.6))
#> [1] TRUE

# beta and -beta / (1 - beta) give the same distribution
all.equal(dlkd(0:10, mu = 3, phi = 2, beta = 0.3),
          dlkd(0:10, mu = 3, phi = 2, beta = -0.3 / 0.7))
#> [1] TRUE

# Binomial special case, on a finite support
all.equal(dlkd(0:10, mu = 3, phi = 0.7, beta = 0.3, truncate = TRUE),
          dbinom(0:10, size = 10, prob = 0.3))
#> [1] TRUE

# Distribution and quantile functions
plkd(0:4, mu = 3, phi = 2, beta = 0.3)
#> [1] 0.1212237 0.3103604 0.5008710 0.6587285 0.7759621
qlkd(c(0.25, 0.5, 0.75), mu = 3, phi = 2, beta = 0.3)
#> [1] 1 2 4
plkd(30, mu = 3, phi = 2, beta = 0.3, lower.tail = FALSE, log.p = TRUE)
#> [1] -15.48318

# Underdispersion with a truncated support: the mean and the variance
# ratio differ from mu and phi when mu is small
moments <- function(mu, phi) {
  y <- 0:100
  f <- dlkd(y, mu, phi, truncate = TRUE)
  m <- sum(y * f)
  c(mu = mu, phi = phi, max = max(y[f > 0]), mean = m,
    ratio = sum((y - m)^2 * f) / m)
}
rbind(moments(3, 0.6), moments(0.3, 0.4))
#>       mu phi max      mean     ratio
#> [1,] 3.0 0.6  13 3.0000000 0.6000000
#> [2,] 0.3 0.4   1 0.4589207 0.5410793

# Without truncation the values need not sum to one, and a warning is given
sum(dlkd(0:100, mu = 0.3, phi = 0.4))
#> Warning: 'phi' is below its minimum for the untruncated distribution, so the results do not describe a probability distribution; use 'truncate = TRUE' for the proper distribution
#> [1] 1.150099

# Random generation
set.seed(1)
r <- rlkd(1000, mu = 3, phi = 2, beta = 0.3)
c(mean = mean(r), variance = var(r))
#>     mean variance 
#>  2.92900  5.46142 

plot(0:12, dlkd(0:12, mu = 3, phi = 2, beta = 0.3), type = "h",
     xlab = "y", ylab = "probability")
points(0:12, dpois(0:12, 3), pch = 16)


# Maximum likelihood fit to yearly numbers of discoveries, with
# 0 <= beta < 1 and phi above phi_min(beta). The estimate of beta is at
# its boundary 0, the generalized Poisson case
y <- as.integer(datasets::discoveries)
par_lkd <- function(th) {
  beta <- th[3]
  c(mu = exp(th[1]), phi = (1 + exp(th[2])) / (1 - beta), beta = beta)
}
nll <- function(th) {
  p <- par_lkd(th)
  -sum(dlkd(y, p[["mu"]], p[["phi"]], p[["beta"]], log = TRUE))
}
fit <- optim(c(log(mean(y)), 0, 0.2), nll, method = "L-BFGS-B",
             lower = c(-Inf, -Inf, 0), upper = c(Inf, Inf, 0.95))
par_lkd(fit$par)
#>       mu      phi     beta 
#> 3.099950 1.580695 0.000000 
c(lkd = -fit$value, poisson = sum(dpois(y, mean(y), log = TRUE)))
#>       lkd   poisson 
#> -210.7118 -216.8457 
```
