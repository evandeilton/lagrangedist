#' The Quasi-Polya Distribution of Type II
#'
#' Density, distribution function, quantile function and random generation for
#' the quasi-Polya distribution of type II (QPD-II) on
#' \eqn{\{0, 1, \ldots, n\}}{0, 1, ..., n}, with `size` \eqn{= n}{= n}, mean
#' proportion `prob` and dispersion parameters `s` and `r`.
#'
#' @details
#' ## Probability mass function
#' With \eqn{n}{n} = `size`, \eqn{p}{p} = `prob`, \eqn{q = 1 - p}{q = 1 - p}
#' and \eqn{y = 0, 1, \ldots, n}{y = 0, 1, ..., n},
#' \deqn{P(Y = y) = {n \choose y} p^{I(y \ge 1)} q^{I(y \le n - 1)}
#'   \frac{\prod_{j=1}^{y-1} (p + y s + j r)
#'         \prod_{j=1}^{n-y-1} \{q + (n - y) s + j r\}}
#'        {\prod_{j=1}^{n-1} (1 + n s + j r)},}{P(Y = y) = choose(n, y) p^I(y >= 1) q^I(y <= n-1) *
#'   prod_{j=1}^{y-1} (p + y s + j r) *
#'   prod_{j=1}^{n-y-1} (q + (n - y) s + j r) /
#'   prod_{j=1}^{n-1} (1 + n s + j r),}
#' where empty products equal 1. This is the form (4.91) of Consul and Famoye
#' (2006, p. 87), which derives from the urn model of Consul and Mittal (1975),
#' with the factors common to numerator and denominator canceled. In terms of
#' the parameters \eqn{(a, b, \theta, c)}{(a, b, theta, c)} of their Eq. 4.88,
#' \eqn{p = a/(a + b)}{p = a/(a + b)}, \eqn{s = \theta/(a + b)}{s = theta/(a + b)}
#' and \eqn{r = c/(a + b)}{r = c/(a + b)}.
#'
#' ## Parameter space
#' The parameters satisfy \eqn{n \ge 1}{n >= 1} and \eqn{0 < p < 1}{0 < p < 1},
#' apart from the limits given below.
#' For \eqn{n = 1}{n = 1} the distribution is Bernoulli for any
#' \eqn{(s, r)}{(s, r)}. For \eqn{n \ge 2}{n >= 2}, a sufficient condition for
#' all factors above to be positive, and hence for a probability mass function,
#' is, with \eqn{m = \min(p, q)}{m = min(p, q)},
#' \deqn{1 + n s + r > 0, \quad 1 + n s + (n - 1) r > 0,}{1 + n s + r > 0,  1 + n s + (n - 1) r > 0,}
#' and, unless \eqn{s \ge 0}{s >= 0} and \eqn{r \ge 0}{r >= 0},
#' \deqn{m + n s + r > 0, \quad m + n s + (n - 1) r > 0, \quad
#'   m + 2 s + r > 0.}{m + n s + r > 0,  m + n s + (n - 1) r > 0,  m + 2 s + r > 0.}
#' The functions accept the parameters that satisfy these conditions and return
#' `NaN` for all others. The limits \eqn{p = 0}{p = 0} and \eqn{p = 1}{p = 1},
#' under the same conditions with \eqn{m = 0}{m = 0}, are point masses at 0 and
#' at \eqn{n}{n}, and \eqn{n = 0}{n = 0} is a point mass at 0, as for the
#' binomial distribution. The conditions on \eqn{(s, r)}{(s, r)} are strict:
#' their boundary and infinite values are not accepted.
#'
#' ## Moments
#' The mean is \eqn{E(Y) = n p}{E(Y) = n p} for all admissible
#' \eqn{(s, r)}{(s, r)} (Consul and Famoye, 2006, p. 88, Eq. 4.95), and the
#' variance is
#' \deqn{\mathrm{Var}(Y) = n p q \left\{ n - (n - 1) \sum_{k=0}^{n-2}
#'   \frac{(n - 2)_{(k)} (s + r)^k}
#'        {\prod_{l=1}^{k+1} \{1 + n s + (n - l) r\}} \right\}}{Var(Y) = n p q (n - (n - 1) sum_{k=0}^{n-2}
#'   (n-2)_(k) (s + r)^k / prod_{l=1}^{k+1} (1 + n s + (n - l) r))}
#' for \eqn{n \ge 2}{n >= 2}, where
#' \eqn{(n - 2)_{(k)} = (n - 2)(n - 3) \cdots (n - k - 1)}{(n-2)_(k) = (n-2)(n-3)...(n-k-1)}
#' (Consul and Famoye, 2006, p. 88, Eq. 4.96, with
#' \eqn{(n - 2)_{(k)}}{(n-2)_(k)} in place of the printed
#' \eqn{(n - 1)_{(k)}}{(n-1)_(k)}; the printed upper limit \eqn{n - 1}{n - 1}
#' of the sum then only adds a zero term).
#'
#' ## Special cases and symmetry
#' \itemize{
#'   \item \eqn{s = r = 0}{s = r = 0}: binomial \eqn{(n, p)}{(n, p)}.
#'   \item \eqn{r = 0}{r = 0}: quasi-binomial distribution of type II, see
#'     [dqbd2()].
#'   \item \eqn{s = 0}{s = 0}, \eqn{r > 0}{r > 0}: beta-binomial with shape
#'     parameters \eqn{p/r}{p/r} and \eqn{q/r}{q/r}. Admissible negative values
#'     of \eqn{r}{r} give the extended beta-binomial of Prentice (1986).
#' }
#' The mass function satisfies exactly
#' \deqn{P(y \mid p, s, r) = P(y \mid p, s + r, -r),}{P(y | p, s, r) = P(y | p, s + r, -r),}
#' so that \eqn{(s, r)}{(s, r)} and \eqn{(s + r, -r)}{(s + r, -r)} describe the
#' same distribution. In estimation, one representation can be selected by
#' restricting the sign of \eqn{r}{r}.
#'
#' @section Numerical evaluation:
#' *Mass function.* With \eqn{n}{n} = `size`, \eqn{p}{p} = `prob`,
#' \eqn{q = 1 - p}{q = 1 - p} and \eqn{t = s + r}{t = s + r}, let
#' \eqn{A_1 = p + y s}{A1 = p + y s}, \eqn{A_2 = q + (n - y) s}{A2 = q + (n - y) s},
#' \eqn{A = 1 + n s}{A = 1 + n s}, and let \eqn{M_1, M_2, M}{M1, M2, M} be the same
#' expressions with \eqn{t}{t} in the place of \eqn{s}{s}. For
#' \eqn{r \ge 0}{r >= 0} and \eqn{0 < y < n}{0 < y < n} the logarithm of the mass
#' function is evaluated as
#' \deqn{\log P(y) = \log\left\{p q \sqrt{\frac{n M A}{2 \pi y (n - y) M_1 M_2
#' A_1 A_2}}\right\} - E(y) + R(y),}{log P(y) = log(p q sqrt(n M A / (2 pi y (n - y) M1 M2 A1 A2))) - E(y) + R(y),}
#' \deqn{E(y) = D(y, n M_1/M) + D(n - y, n M_2/M) + \{D(A_1, A M_1/M) + D(A_2, A
#' M_2/M)\}/r,}{E(y) = D(y, n M1/M) + D(n - y, n M2/M) + (D(A1, A M1/M) + D(A2, A M2/M))/r,}
#' where \eqn{D(x, m) = x \log(x/m) + m - x \ge 0}{D(x, m) = x log(x/m) + m - x >= 0},
#' \eqn{E}{E} is zero at \eqn{y = n p}{y = n p}, and \eqn{R}{R} collects remainders of
#' Stirling's formula. The form is continuous at \eqn{r = 0}{r = 0}, and
#' \eqn{r < 0}{r < 0} is replaced by the equivalent parameters
#' \eqn{(s + r, -r)}{(s + r, -r)}. The terms \eqn{A, A_1, \ldots, M_2}{A, A1, ..., M2}
#' are computed in extended precision, so that they keep their accuracy next to the
#' boundary of the parameter space. At \eqn{y = 0}{y = 0} and \eqn{y = n}{y = n}, and
#' if \eqn{A}{A}, \eqn{A_1}{A1} or \eqn{A_2}{A2} is below \eqn{r}{r}, the same expansion
#' is applied to the products from their first factors, with \eqn{A + r}{A + r},
#' \eqn{A_1 + r}{A1 + r} and \eqn{A_2 + r}{A2 + r} in place of the three, because the
#' remainders contain logarithms that cancel for small factors. The error of
#' \eqn{\log P(y)}{log P(y)} divided by \eqn{\max(1, |\log P(y)|)}{max(1, |log P(y)|)}
#' was measured on about 440,000 points with `size` up to 10,000, `prob` down to the
#' smallest positive double and `s` and `r` over the whole range of double precision,
#' and the maximum was 2.7e-15. The points include factors within a few rounding units
#' of the boundary of the parameter space, \eqn{A}{A}, \eqn{A_1}{A1} or \eqn{A_2}{A2}
#' close to 0 or small relative to \eqn{r}{r}, and `size * s` and `r` of opposite signs
#' that cancel. On 12,500 points with `size` between 1e4 and 2.1e9 the maximum was 3.4e-15.
#' For \eqn{P(y) > 0.9}{P(y) > 0.9} at \eqn{y = 0}{y = 0} or \eqn{y = n}{y = n} and
#' \eqn{r \ne 0}{r != 0}, the logarithms of the factors are added, long stretches of them by
#' a quadrature rule. There the largest relative error of \eqn{\log P(y)}{log P(y)}, measured
#' on about 10,000 points with `size` up to 2.1e9 and \eqn{|\log P(y)|}{|log P(y)|} above
#' 1e-290, was 1.4e-15. Membership of
#' the parameter space is decided by the exact sign of each factor.
#'
#' *Tail sums and quantiles.* `pqpd2` adds the probabilities of the side whose
#' total is at most 1/2, relative to the largest one and with compensated
#' summation; the other side is its complement, so that a small upper tail is not
#' obtained as `1 - F(q)`. `qqpd2` returns the smallest integer \eqn{y}{y} with
#' \eqn{F(y) \ge p}{F(y) >= p}, up to a relative tolerance of 64 unit roundoffs
#' (32 machine epsilons), where \eqn{F}{F} is evaluated by `pqpd2` with the same
#' `lower.tail` and `log.p`; it is monotone in `p`. As in base R, `pqpd2` uses
#' `floor(q + 1e-7)`, so that a value just below an integer, such as
#' `2.9999999999`, is treated as that integer.
#'
#' A sum starts at an end of the support. Terms at that end are left out only if
#' an upper bound of their total is below \eqn{e^{-75}}{e^-75} of the sum. The cost of a
#' value is therefore proportional to its distance from the end or, for a large
#' `size`, to a few dozen standard deviations if that is less. Partial sums are
#' stored by `qqpd2`, and by `pqpd2` when consecutive elements have the same
#' parameters, so that further values need few new terms; the values do not depend
#' on this. The quantiles of probabilities 0 and 1 need no sum. For a standard
#' deviation comparable to `size`, one value can still take from 5 to 20 seconds at
#' `size = 1e8`.
#'
#' @section Random generation:
#' `rqpd2` uses uniform numbers from the R random number generator, so results
#' are reproducible with [base::set.seed()] and do not depend on `n.threads`. The
#' stream depends only on the seed and the arguments, not on the platform or its C++
#' library, unless a uniform number falls within rounding error of a computed
#' probability. The numbers of the default generator of R are multiples of
#' \eqn{2^{-32}}{2^-32}, so this event has probability at most `size` /
#' \eqn{2^{32}}{2^32} per draw by inversion and at most \eqn{2^{-32}}{2^-32} per draw
#' by the alias method.
#' `method = "inversion"` searches the cumulative probabilities (Consul and
#' Famoye, 2006, pp. 317-318) with one uniform number per draw.
#' `method = "alias"` builds one table of Walker (1977) for each distinct set of
#' `size`, `prob`, `s` and `r` and uses two uniform numbers per draw; it is
#' efficient when each set is used for many draws. A table has `size + 1` entries,
#' so its memory is proportional to `size`, 16 bytes per entry while it is built;
#' for `size = .Machine$integer.max` it cannot be indexed, and the draws of a law
#' that is not a point mass are `NA`, with a warning. `method = "auto"` selects
#' the alias method for scalar parameters, `n >= 100` and a smaller `size`, and
#' inversion otherwise, so the two cases give different random streams.
#'
#' @param x,q Numeric vector of quantiles. The density gives probability zero,
#'   with a warning, to non-integer `x`; the distribution function rounds `q`
#'   down, as `floor(q + 1e-7)`.
#' @param p Numeric vector of probabilities.
#' @param n Number of observations. If `length(n) > 1`, the length is taken to
#'   be the number required.
#' @param size Vector of non-negative integers, the numbers of trials. A
#'   non-integer value gives `NaN` with a warning, as in [stats::dbinom()].
#' @param prob Numeric vector of mean proportions in \eqn{[0, 1]}{[0, 1]}.
#' @param s Numeric vector of dispersion parameters associated with the
#'   quasi-binomial (Abel) component; 0 removes it.
#' @param r Numeric vector of dispersion parameters associated with the urn
#'   (Polya) component; 0 gives the QBD-II.
#' @param log,log.p Logical; if `TRUE`, probabilities are given as logarithms.
#' @param lower.tail Logical; if `TRUE` (default), probabilities are
#'   \eqn{P(Y \le q)}{P(Y <= q)}, otherwise \eqn{P(Y > q)}{P(Y > q)}.
#' @param method Sampling algorithm: `"auto"` (default), `"inversion"` or
#'   `"alias"`.
#' @param n.threads Single integer, the number of OpenMP threads; values below 1
#'   mean one thread, and `NA` or a fraction is an error. At most as many threads
#'   are used as there are processors available, or as `OMP_THREAD_LIMIT` allows if
#'   that is less. Threads are used only for long inputs and when OpenMP is
#'   available.
#'
#' @return
#' `dqpd2`, `pqpd2` and `qqpd2` return a numeric vector whose length is the
#' largest of the lengths of the first argument, `size`, `prob`, `s` and `r`,
#' which are recycled to it; it has length zero if any of them has length zero.
#' `dqpd2` gives the (log) mass, `pqpd2` the (log) cumulative or upper tail
#' probability, and `qqpd2` the quantile, between 0 and `size`. `rqpd2` returns
#' an integer vector of length `n`, with the parameters recycled to length `n`;
#' a parameter of length zero gives `NA` with a warning, and a negative or
#' missing `n` is an error.
#'
#' An `NA` or `NaN` argument gives `NA`. Parameters outside the space described
#' in Details, including a non-integer `size`, and probabilities outside
#' \eqn{[0, 1]}{[0, 1]}, give `NaN` with a warning (`NA` for `rqpd2`). So do
#' parameters for which `size * s`, `size * r` or `size * s + size * r` is above
#' the largest double in absolute value.
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' \enc{Birkhäuser}{Birkhauser}, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' Consul, P. C. and Mittal, S. P. (1975). A new urn model with predetermined
#' strategy. *Biometrische Zeitschrift*, 17(2), 67-75.
#' \doi{10.1002/bimj.19750170202}
#'
#' Prentice, R. L. (1986). Binary regression using an extended beta-binomial
#' distribution, with discussion of correlation induced by covariate
#' measurement errors. *Journal of the American Statistical Association*,
#' 81(394), 321-327. \doi{10.1080/01621459.1986.10478275}
#'
#' Walker, A. J. (1977). An efficient method for generating discrete random
#' variables with general distributions. *ACM Transactions on Mathematical
#' Software*, 3(3), 253-256. \doi{10.1145/355744.355749}
#'
#' @seealso [dqbd2()] for the case \code{r = 0}; [dbinom()].
#' @family discrete distribution families
#'
#' @examples
#' y <- 0:10
#' f <- dqpd2(y, size = 10, prob = 0.3, s = 0.05, r = 0.02)
#' m <- sum(y * f)
#' c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#'
#' # Variance formula
#' n <- 10; p <- 0.3; s <- 0.05; r <- 0.02
#' k <- 0:(n - 2)
#' term <- sapply(k, function(k) {
#'   l <- seq_len(k + 1)
#'   prod(n - 2 - seq_len(k) + 1) * (s + r)^k / prod(1 + n * s + (n - l) * r)
#' })
#' n * p * (1 - p) * (n - (n - 1) * sum(term))
#'
#' # Binomial and beta-binomial special cases
#' all.equal(dqpd2(y, 10, 0.3), dbinom(y, 10, 0.3))
#' bb <- choose(10, y) * beta(y + 0.3 / 0.2, 10 - y + 0.7 / 0.2) /
#'   beta(0.3 / 0.2, 0.7 / 0.2)
#' all.equal(dqpd2(y, 10, 0.3, r = 0.2), bb)
#'
#' # (s, r) and (s + r, -r) give the same distribution
#' all.equal(dqpd2(y, 10, 0.3, s = 0.05, r = 0.02),
#'           dqpd2(y, 10, 0.3, s = 0.07, r = -0.02))
#'
#' pqpd2(3, 10, 0.3, s = 0.05, r = 0.02)
#' qqpd2(c(0.1, 0.5, 0.9), 10, 0.3, s = 0.05, r = 0.02)
#'
#' set.seed(1)
#' x <- rqpd2(1000, 10, 0.3, s = 0.05, r = 0.02)
#' c(mean = mean(x), variance = var(x))
#'
#' plot(y, f, type = "h", xlab = "y", ylab = "probability")
#' points(y, dbinom(y, 10, 0.3), pch = 16)
#'
#' # Common prob, s >= 0 and r >= 0 fitted to snail deaths out of 20,
#' # ignoring the covariates
#' if (requireNamespace("MASS", quietly = TRUE)) {
#'   y <- MASS::snails$Deaths
#'   size <- MASS::snails$N
#'   par_qp <- function(th) {
#'     c(prob = plogis(th[1]), s = exp(th[2]), r = exp(th[3]))
#'   }
#'   nll <- function(th) {
#'     p <- par_qp(th)
#'     -sum(dqpd2(y, size, p[["prob"]], p[["s"]], p[["r"]], log = TRUE))
#'   }
#'   fit <- optim(c(-2, -4, -4), nll, control = list(maxit = 2000))
#'   # s is estimated at its boundary 0 (beta-binomial)
#'   print(par_qp(fit$par))
#'   print(c(qpd2 = -fit$value,
#'           binomial = sum(dbinom(y, size, mean(y / size), log = TRUE))))
#' }
#'
#' @name qpd2
NULL

#' The Quasi-Binomial Distribution of Type II
#'
#' Density, distribution function, quantile function and random generation for
#' the quasi-binomial distribution of type II (QBD-II) on
#' \eqn{\{0, 1, \ldots, n\}}{0, 1, ..., n}, with `size` \eqn{= n}{= n}, mean
#' proportion `prob` and dispersion parameter `s`. These functions call those
#' of [dqpd2()] with \code{r = 0}.
#'
#' @details
#' With \eqn{n}{n} = `size`, \eqn{p}{p} = `prob`, \eqn{q = 1 - p}{q = 1 - p}
#' and \eqn{y = 0, 1, \ldots, n}{y = 0, 1, ..., n},
#' \deqn{P(Y = y) = {n \choose y} p^{I(y \ge 1)} q^{I(y \le n - 1)}
#'   \frac{(p + y s)^{(y - 1)_+} \{q + (n - y) s\}^{(n - y - 1)_+}}
#'        {(1 + n s)^{n - 1}},}{P(Y = y) = choose(n, y) p^I(y >= 1) q^I(y <= n-1) *
#'   (p + y s)^max(y-1, 0) * (q + (n - y) s)^max(n-y-1, 0) / (1 + n s)^(n-1),}
#' where \eqn{(k)_+ = \max(k, 0)}{(k)_+ = max(k, 0)}. It is the distribution of
#' Consul and Famoye (2006, p. 82, Eq. 4.72) with
#' \eqn{p = a/(a + b)}{p = a/(a + b)} and
#' \eqn{s = \theta/(a + b)}{s = theta/(a + b)}.
#'
#' ## Parameter space
#' For \eqn{n \ge 2}{n >= 2} the functions require
#' \eqn{s > -\min(p, q)/n}{s > -min(p, q)/n}, which is sufficient for a
#' probability mass function, and return `NaN` otherwise. For
#' \eqn{n = 1}{n = 1} any finite `s` gives the Bernoulli distribution. The
#' limits \eqn{p = 0}{p = 0} and \eqn{p = 1}{p = 1}, with
#' \eqn{s \ge 0}{s >= 0} for \eqn{n \ge 2}{n >= 2}, are point masses at 0 and at
#' \eqn{n}{n}, and \eqn{n = 0}{n = 0} is a point mass at 0.
#'
#' ## Moments
#' The mean is \eqn{E(Y) = n p}{E(Y) = n p} for all admissible \eqn{s}{s}
#' (Consul and Famoye, 2006, p. 83, Eq. 4.78) and, for
#' \eqn{n \ge 2}{n >= 2},
#' \deqn{\mathrm{Var}(Y) = n p q \left\{ n - (n - 1) \sum_{k=0}^{n-2}
#'   \frac{(n - 2)_{(k)} s^k}{(1 + n s)^{k+1}} \right\}}{Var(Y) = n p q (n - (n - 1) sum_{k=0}^{n-2} (n-2)_(k) s^k / (1 + n s)^(k+1))}
#' (p. 84, Eq. 4.81), with
#' \eqn{(n - 2)_{(k)}}{(n-2)_(k)} the falling factorial. The variance is larger
#' than the binomial variance for \eqn{s > 0}{s > 0} and smaller for
#' admissible \eqn{s < 0}{s < 0}.
#'
#' ## Limits
#' \eqn{s = 0}{s = 0} gives the binomial distribution. If
#' \eqn{n \to \infty}{n -> Inf} with \eqn{n p = \theta}{n p = theta} and
#' \eqn{n s = \lambda \ge 0}{n s = lambda >= 0} fixed, the QBD-II tends to the
#' generalized Poisson distribution (Consul and Famoye, 2006, p. 85), which is
#' `dlkd(y, mu = theta, phi = (1 + lambda)^2)`.
#'
#' Numerical evaluation and random generation are as described in [dqpd2()].
#'
#' @inheritParams qpd2
#' @param s Numeric vector of dispersion parameters; positive values give
#'   overdispersion, negative values underdispersion and 0 the binomial.
#'
#' @return
#' `dqbd2`, `pqbd2` and `qqbd2` return a numeric vector whose length is the
#' largest of the lengths of the first argument, `size`, `prob` and `s`, which
#' are recycled to it; it has length zero if any of them has length zero.
#' `dqbd2` gives the (log) mass, `pqbd2` the (log) cumulative or upper tail
#' probability, and `qqbd2` the quantile, between 0 and `size`. `rqbd2` returns
#' an integer vector of length `n`, with the parameters recycled to length `n`;
#' a parameter of length zero gives `NA` with a warning, and a negative or
#' missing `n` is an error.
#'
#' An `NA` or `NaN` argument gives `NA`. Parameters outside the space described
#' in Details, including a non-integer `size`, a product `size * s` above the
#' largest double, and probabilities outside \eqn{[0, 1]}{[0, 1]}, give `NaN`
#' with a warning (`NA` for `rqbd2`).
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' \enc{Birkhäuser}{Birkhauser}, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' @seealso [dqpd2()] for the two-parameter dispersion family; [dbinom()].
#' @family discrete distribution families
#'
#' @examples
#' y <- 0:10
#' f <- dqbd2(y, size = 10, prob = 0.3, s = 0.05)
#' m <- sum(y * f)
#' c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#'
#' # s = 0 is the binomial; s < 0 reduces the variance
#' all.equal(dqbd2(y, 10, 0.3), dbinom(y, 10, 0.3))
#' f <- dqbd2(y, 10, 0.3, s = -0.02)
#' sum((y - 3)^2 * f) < 10 * 0.3 * 0.7
#'
#' # Generalized Poisson limit
#' round(cbind(qbd2 = dqbd2(0:5, 1e6, 2e-6, 0.5e-6),
#'             gp = dlkd(0:5, mu = 2, phi = 1.5^2)), 4)
#'
#' pqbd2(3, 10, 0.3, s = 0.05)
#' qqbd2(c(0.1, 0.5, 0.9), 10, 0.3, s = 0.05)
#'
#' set.seed(1)
#' x <- rqbd2(1000, 10, 0.3, s = 0.05)
#' c(mean = mean(x), variance = var(x))
#'
#' plot(y, dqbd2(y, 10, 0.3, s = 0.05), type = "h",
#'      xlab = "y", ylab = "probability")
#'
#' # Common prob and s fitted to the number of cancer cases among the
#' # subjects of each group, ignoring the covariates
#' size <- with(datasets::esoph, ncases + ncontrols)
#' cases <- datasets::esoph$ncases
#' par_qb <- function(th) {
#'   prob <- plogis(th[1])
#'   c(prob = prob, s = exp(th[2]) - min(prob, 1 - prob) / max(size))
#' }
#' nll <- function(th) {
#'   p <- par_qb(th)
#'   -sum(dqbd2(cases, size, p[["prob"]], p[["s"]], log = TRUE))
#' }
#' fit <- optim(c(-1, -4), nll, method = "BFGS")
#' par_qb(fit$par)
#' c(qbd2 = -fit$value,
#'   binomial = sum(dbinom(cases, size, sum(cases) / sum(size), log = TRUE)))
#'
#' @name qbd2
NULL

# Number of trials as an integer. Non-integer (tolerance of stats::dbinom), negative and too large
# values map to -1, for which the compiled code returns NaN with a warning; NA is kept.
.int_size <- function(size) {
  if (is.integer(size)) return(size)
  size <- as.double(size)
  n <- round(size)
  if (isTRUE(all(size == n & n >= 0 & n <= .Machine$integer.max))) return(as.integer(n))
  bad <- abs(size - n) > 1e-9 * pmax(1, abs(size)) | n < 0 | n > .Machine$integer.max
  n[is.infinite(size) | (!is.na(bad) & bad)] <- -1
  as.integer(n)
}

# All arguments at their common length m (0 if any has length 0)
.recycle_qpd2 <- function(a, size, prob, s, r) {
  lens <- c(length(a), length(size), length(prob), length(s), length(r))
  if (min(lens) == 0L) return(list(m = 0L))
  m <- max(lens)
  if (m == 1L) {
    return(list(m = 1L, a = as.double(a), size = .int_size(size), prob = as.double(prob),
                s = as.double(s), r = as.double(r)))
  }
  list(
    m = m,
    a = rep_len(as.double(a), m),
    size = rep_len(.int_size(size), m),
    prob = rep_len(as.double(prob), m),
    s = rep_len(as.double(s), m),
    r = rep_len(as.double(r), m)
  )
}

#' @rdname qpd2
#' @export
dqpd2 <- function(x, size, prob, s = 0, r = 0, log = FALSE, n.threads = 1L) {
  rc <- .recycle_qpd2(x, size, prob, s, r)
  if (rc$m == 0L) return(numeric(0))
  dqpd2_cpp(rc$a, rc$size, rc$prob, rc$s, rc$r,
            log_p = .as_flag(log, "log"), n_threads = .as_threads(n.threads))
}

#' @rdname qpd2
#' @export
pqpd2 <- function(q, size, prob, s = 0, r = 0, lower.tail = TRUE, log.p = FALSE,
                  n.threads = 1L) {
  rc <- .recycle_qpd2(q, size, prob, s, r)
  if (rc$m == 0L) return(numeric(0))
  pqpd2_cpp(rc$a, rc$size, rc$prob, rc$s, rc$r,
            lower_tail = .as_flag(lower.tail, "lower.tail"), log_p = .as_flag(log.p, "log.p"),
            n_threads = .as_threads(n.threads))
}

#' @rdname qpd2
#' @export
qqpd2 <- function(p, size, prob, s = 0, r = 0, lower.tail = TRUE, log.p = FALSE,
                  n.threads = 1L) {
  rc <- .recycle_qpd2(p, size, prob, s, r)
  if (rc$m == 0L) return(numeric(0))
  qqpd2_cpp(rc$a, rc$size, rc$prob, rc$s, rc$r,
            lower_tail = .as_flag(lower.tail, "lower.tail"), log_p = .as_flag(log.p, "log.p"),
            n_threads = .as_threads(n.threads))
}

#' @rdname qpd2
#' @export
rqpd2 <- function(n, size, prob, s = 0, r = 0,
                  method = c("auto", "inversion", "alias"), n.threads = 1L) {
  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n)
  if (is.na(n) || n < 0L) stop("invalid arguments: 'n' must be a non-negative integer")
  if (n == 0L) return(integer(0))
  method <- match.arg(method)
  mcode <- switch(method, auto = 0L, inversion = 1L, alias = 2L)
  rqpd2_cpp(n, .int_size(size), as.double(prob), as.double(s), as.double(r),
            method_code = mcode, n_threads = .as_threads(n.threads))
}

#' @rdname qbd2
#' @export
dqbd2 <- function(x, size, prob, s = 0, log = FALSE, n.threads = 1L) {
  dqpd2(x, size = size, prob = prob, s = s, r = 0, log = log, n.threads = n.threads)
}

#' @rdname qbd2
#' @export
pqbd2 <- function(q, size, prob, s = 0, lower.tail = TRUE, log.p = FALSE, n.threads = 1L) {
  pqpd2(q, size = size, prob = prob, s = s, r = 0,
        lower.tail = lower.tail, log.p = log.p, n.threads = n.threads)
}

#' @rdname qbd2
#' @export
qqbd2 <- function(p, size, prob, s = 0, lower.tail = TRUE, log.p = FALSE, n.threads = 1L) {
  qqpd2(p, size = size, prob = prob, s = s, r = 0,
        lower.tail = lower.tail, log.p = log.p, n.threads = n.threads)
}

#' @rdname qbd2
#' @export
rqbd2 <- function(n, size, prob, s = 0,
                  method = c("auto", "inversion", "alias"), n.threads = 1L) {
  rqpd2(n, size = size, prob = prob, s = s, r = 0, method = method, n.threads = n.threads)
}
