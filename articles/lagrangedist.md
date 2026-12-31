# Lagrangian and quasi-probability distributions with lagrangedist

The package provides the density, distribution, quantile and random
generation functions of four families of discrete distributions
described by Consul and Famoye (2006). This vignette shows how their
parameters act on counts without an upper bound, on underdispersed
counts, on counts with extra zeros and on numbers of successes. The
formulas are in the help pages
[`?dlkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
[`?dzilkd`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md),
[`?dqbd2`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md)
and
[`?dqpd2`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md).

``` r

library(lagrangedist)
```

## Counts

The Lagrangian Katz distribution (LKD) is parameterized by its mean
`mu`, its dispersion index `phi` and a shape `beta < 1`. The variance is
`phi * mu` when `phi` is at least `max(1 - beta, 1 / (1 - beta))`. The
Poisson distribution has `phi = 1` and `beta = 0`, the generalized
Poisson has `beta = 0`, and the negative binomial of type 1 has
`beta > 0` and `phi = 1 / (1 - beta)`. The mean and the variance below
agree with `mu = 3` and `phi * mu = 6`.

``` r

y <- 0:500
f <- dlkd(y, mu = 3, phi = 2, beta = 0.3)
m <- sum(y * f)
c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#>    total     mean variance 
#>        1        3        6
```

At a fixed mean and variance, `beta` changes the shape. The difference
is small in the center and grows in the upper tail, which can be
computed directly, also as a logarithm.

``` r

beta <- c(0, 0.3, 0.5)
rbind(beta,
      zero = dlkd(0, mu = 3, phi = 2, beta = beta),
      above.20 = plkd(20, mu = 3, phi = 2, beta = beta, lower.tail = FALSE),
      log.above.200 = plkd(200, mu = 3, phi = 2, beta = beta, lower.tail = FALSE, log.p = TRUE))
#>                        [,1]          [,2]          [,3]
#> beta           0.000000e+00  3.000000e-01  5.000000e-01
#> zero           1.198733e-01  1.212237e-01  1.250000e-01
#> above.20       5.715332e-05  5.039333e-05  3.302097e-05
#> log.above.200 -1.057329e+02 -1.099397e+02 -1.307707e+02
```

The values `beta` and `-beta / (1 - beta)` give the same distribution,
so an analysis can use `0 <= beta < 1` only.

## Underdispersion

For `phi` below the minimum, which includes every `phi < 1`, the support
is finite and the argument `truncate = TRUE` gives the normalized
distribution on it.
[`lkd_is_truncated()`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md)
identifies this case and
[`lkd_support_end()`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md)
gives the last count.

``` r

lkd_is_truncated(phi = c(0.6, 1, 2), beta = 0.3)
#> [1]  TRUE  TRUE FALSE
lkd_support_end(mu = 3, phi = 0.6)
#> [1] 13

f <- dlkd(0:20, mu = 3, phi = 0.6, truncate = TRUE)
m <- sum(0:20 * f)
c(total = sum(f), mean = m, ratio = sum((0:20 - m)^2 * f) / m)
#> total  mean ratio 
#>   1.0   3.0   0.6
```

The mean and the dispersion index of the truncated distribution are
close to `mu` and `phi` here, but they differ when `mu` or `phi` is
small. Without `truncate = TRUE` the functions return the values of the
formula, which need not add to one, and give a warning.

``` r

k <- 0:12
p <- cbind(dlkd(k, 3, 0.6, truncate = TRUE), dpois(k, 3), dlkd(k, 3, 2))
matplot(k, p, type = "b", pch = 15:17, lty = 1:3, col = c("#0072B2", "black", "#D55E00"),
        xlab = "y", ylab = "probability")
legend("topright", c("phi = 0.6", "Poisson", "phi = 2"), pch = 15:17, lty = 1:3,
       col = c("#0072B2", "black", "#D55E00"), bty = "n")
```

![Mass functions of an underdispersed LKD, the Poisson and an
overdispersed LKD with mean parameter
3](lagrangedist_files/figure-html/unnamed-chunk-5-1.png)

## Extra zeros

The zero-inflated form mixes a point mass at zero, with probability
`pi`, and the LKD.

``` r

dzilkd(0:4, mu = 3, phi = 2, beta = 0.3, pi = 0.2)
#> [1] 0.29697898 0.15130936 0.15240843 0.12628603 0.09378688
set.seed(1)
x <- rzilkd(1000, mu = 3, phi = 2, beta = 0.3, pi = 0.2)
c(zeros = mean(x == 0), expected = dzilkd(0, mu = 3, phi = 2, beta = 0.3, pi = 0.2))
#>    zeros expected 
#> 0.294000 0.296979
```

## Numbers of successes

The quasi-Polya distribution of type II describes a number of successes
out of `size`, with mean `size * prob` for all admissible values of its
dispersion parameters `s` and `r`. The binomial has both equal to 0, the
quasi-binomial of type II has only `r` equal to 0, and the beta-binomial
has `s = 0` and a positive `r`. With `r` equal to 0, negative values of
`s` give underdispersion.

``` r

moments <- function(f, y = seq_along(f) - 1) {
  m <- sum(y * f)
  c(mean = m, variance = sum((y - m)^2 * f))
}
rbind(binomial = moments(dqpd2(0:10, 10, 0.3)),
      underdispersed = moments(dqbd2(0:10, 10, 0.3, s = -0.02)),
      quasi.binomial = moments(dqbd2(0:10, 10, 0.3, s = 0.05)),
      beta.binomial = moments(dqpd2(0:10, 10, 0.3, r = 0.05)),
      quasi.polya = moments(dqpd2(0:10, 10, 0.3, s = 0.05, r = 0.02)))
#>                mean variance
#> binomial          3 2.100000
#> underdispersed    3 1.383092
#> quasi.binomial    3 4.069210
#> beta.binomial     3 3.000000
#> quasi.polya       3 4.449528
```

Parameters outside the admissible space, which the help page gives in
full, return `NaN` with a warning.

## Fitting by maximum likelihood

The densities can be passed to an optimizer. The example fits the LKD to
the yearly numbers of important discoveries, with `phi` above its
minimum. The estimate of `beta` is at the lower limit 0, the generalized
Poisson distribution.

``` r

y <- as.integer(datasets::discoveries)
par_lkd <- function(th) {
  c(mu = exp(th[1]), phi = (1 + exp(th[2])) / (1 - th[3]), beta = th[3])
}
nll <- function(th) {
  p <- par_lkd(th)
  -sum(dlkd(y, p[["mu"]], p[["phi"]], p[["beta"]], log = TRUE))
}
fit <- optim(c(log(mean(y)), 0, 0.2), nll, method = "L-BFGS-B",
             lower = c(-Inf, -Inf, 0), upper = c(Inf, Inf, 0.95))
round(par_lkd(fit$par), 3)
#>    mu   phi  beta 
#> 3.100 1.581 0.000
c(lkd = -fit$value, poisson = sum(dpois(y, mean(y), log = TRUE)))
#>       lkd   poisson 
#> -210.7118 -216.8457
```

Packages with a likelihood of their own can call the C++ headers, which
also give the derivatives of the log mass functions; see
[`?lagrangedist`](https://evandeilton.github.io/lagrangedist/reference/lagrangedist-package.md).

## Reference

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)
