#' The Lagrangian Katz Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the Lagrangian Katz distribution (LKD) of Consul and Famoye (2006,
#' Chapter 12), parameterized by its mean `mu`, its dispersion index `phi` and
#' a shape parameter `beta`. A truncated and normalized form on a finite
#' support is available for dispersion values outside the domain of the
#' distribution on all non-negative integers.
#'
#' @details
#' ## Probability mass function
#' In the original parameters \eqn{(a, b, \beta)} the probability mass function
#' (Consul and Famoye, 2006, p. 241, Eq. 12.1) can be written as
#' \deqn{P(Y = y) = \frac{a^{I(y \ge 1)}}{y!}
#'   \prod_{j=1}^{y-1} (a + b y + \beta j)
#'   \exp\{(a + b y)\,\psi(\beta)\}, \quad y = 0, 1, 2, \ldots,}{P(Y = y) = a^I(y >= 1) / y! * prod_{j=1}^{y-1} (a + b y + beta j) *
#'   exp((a + b y) psi(beta)), y = 0, 1, 2, ...,}
#' where empty products equal 1, \eqn{\psi(\beta) = \log(1 - \beta)/\beta}{psi(beta) = log(1 - beta)/beta}
#' and \eqn{\psi(0) = -1}{psi(0) = -1}. The functions use
#' \deqn{w = \sqrt{(1 - \beta)/\phi}, \quad a = \mu w, \quad
#'   b = 1 - \beta - w,}{w = sqrt((1 - beta)/phi), a = mu w, b = 1 - beta - w,}
#' with \eqn{\mu \ge 0}{mu >= 0}, \eqn{\phi > 0}{phi > 0} and
#' \eqn{\beta < 1}{beta < 1}.
#'
#' ## Domain on all non-negative integers
#' The mass function is positive for every \eqn{y \ge 0}{y >= 0} and sums to
#' one (\eqn{b \ge 0}{b >= 0} and \eqn{b + \beta \ge 0}{b + beta >= 0}) when
#' \deqn{\phi \ge \phi_{\min}(\beta) =
#'   \max\{1 - \beta,\; 1/(1 - \beta)\}.}{phi >= phi_min(beta) = max(1 - beta, 1/(1 - beta)).}
#' On this domain
#' \deqn{E(Y) = \mu, \qquad \mathrm{Var}(Y) = \phi\mu}{E(Y) = mu, Var(Y) = phi mu}
#' (Consul and Famoye, 2006, p. 243, Eq. 12.12). Since
#' \eqn{\phi_{\min}(\beta) \ge 1}{phi_min(beta) >= 1}, this domain covers
#' equidispersion and overdispersion only.
#'
#' ## Special cases
#' \itemize{
#'   \item \eqn{\beta = 0}{beta = 0}, \eqn{\phi = 1}{phi = 1}: Poisson with
#'     mean \eqn{\mu}{mu}.
#'   \item \eqn{\beta = 0}{beta = 0}: generalized Poisson (Consul and Famoye,
#'     2006, p. 165, Eq. 9.1) with \eqn{\theta = \mu/\sqrt{\phi}}{theta = mu/sqrt(phi)}
#'     and \eqn{\lambda = 1 - 1/\sqrt{\phi}}{lambda = 1 - 1/sqrt(phi)}.
#'   \item \eqn{0 < \beta < 1}{0 < beta < 1}, \eqn{\phi = 1/(1 - \beta)}{phi = 1/(1 - beta)}
#'     (that is, \eqn{b = 0}{b = 0}): negative binomial of type 1 (NB1),
#'     `dnbinom(y, size = mu * (1 - beta) / beta, prob = 1 - beta)`.
#'   \item \eqn{0 < \beta < 1}{0 < beta < 1} and
#'     \eqn{\phi \ge 1/(1 - \beta)}{phi >= 1/(1 - beta)}: the generalized
#'     negative binomial distribution of Jain and Consul (1971), with
#'     \eqn{\theta = \beta}{theta = beta}, \eqn{m = a/\beta}{m = a/beta} and
#'     second parameter \eqn{1 + b/\beta}{1 + b/beta} (Consul and Famoye,
#'     2006, p. 241).
#'   \item \eqn{\mu = n\theta}{mu = n theta}, \eqn{\phi = 1 - \theta}{phi = 1 - theta},
#'     \eqn{\beta = \theta}{beta = theta} with integer \eqn{n}{n}: the binomial
#'     \eqn{(n, \theta)}{(n, theta)} distribution, whose support is finite.
#'   \item \eqn{\mu = 0}{mu = 0} or \eqn{\phi = \infty}{phi = Inf}: a point mass at
#'     zero. In both cases \eqn{a = \mu w \to 0}{a = mu w -> 0}, so that
#'     \eqn{P(0) = \exp\{a \psi(\beta)\} \to 1}{P(0) = exp(a psi(beta)) -> 1}. For
#'     \eqn{\phi \to \infty}{phi -> Inf} with \eqn{\mu}{mu} fixed,
#'     \eqn{P(Y > 0)}{P(Y > 0)} decreases as \eqn{\phi^{-1/2}}{phi^(-1/2)}, and the
#'     mean of the limit is 0, not \eqn{\mu}{mu}.
#' }
#'
#' ## Two representations of the shape parameter
#' At fixed \eqn{(\mu, \phi)}{(mu, phi)} the mass function is unchanged when
#' \eqn{\beta}{beta} is replaced by \eqn{-\beta/(1 - \beta)}{-beta/(1 - beta)}.
#' This corresponds to the two representations of the negative binomial and of
#' the generalized negative binomial distribution given by Consul and Famoye
#' (2006, p. 241). The value of \eqn{\beta}{beta} is therefore identified from
#' data only up to this map, and it can be restricted to
#' \eqn{0 \le \beta < 1}{0 <= beta < 1} without loss of generality.
#'
#' The argument `b` replaces `phi` through
#' \eqn{\phi = (1 - \beta)/(1 - b - \beta)^2}{phi = (1 - beta)/(1 - b - beta)^2},
#' defined for \eqn{b + \beta < 1}{b + beta < 1}; `mu` remains the mean
#' parameter, so that \eqn{a = \mu (1 - b - \beta)}{a = mu (1 - b - beta)}.
#'
#' @section Truncated form:
#' If \eqn{\phi < \phi_{\min}(\beta)}{phi < phi_min(beta)}, which includes all
#' underdispersed cases \eqn{\phi < 1}{phi < 1}, the factors
#' \eqn{a + b y + \beta j}{a + b y + beta j} become non-positive for large
#' \eqn{y}{y}. They are all positive for \eqn{y = 0, \ldots, x_{\max}}{y = 0, ..., xmax},
#' where
#' \deqn{x_{\max} = \max\{1,\; \lceil (a + |\beta|)/d \rceil - 1\}, \qquad
#'   d = -\{b + \min(\beta, 0)\} > 0.}{xmax = max(1, ceiling((a + |beta|)/d) - 1),   d = -(b + min(beta, 0)) > 0.}
#' With `truncate = TRUE` the mass function is restricted to
#' \eqn{0, \ldots, t}{0, ..., t} and divided by its sum over that set, where
#' \eqn{t = x_{\max}}{t = xmax}, or `t.cap` if `t.cap` is smaller. The
#' construction follows the truncated generalized negative binomial
#' distribution (Consul and Famoye, 2006, Section 10.10, pp. 217-218). The
#' mean and variance of the truncated distribution are in general **not**
#' `mu` and `phi * mu`; the difference is negligible when
#' \eqn{x_{\max}}{xmax} is far in the upper tail and can be large for small
#' `mu` or `phi` (see the examples).
#'
#' With `truncate = TRUE` and \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)},
#' the support is unchanged if `t.cap` is `NULL`, and is truncated at `t.cap`
#' otherwise.
#'
#' With `truncate = FALSE` (the default) and
#' \eqn{\phi < \phi_{\min}(\beta)}{phi < phi_min(beta)}, `dlkd` returns the
#' product formula where all its factors are positive and 0 elsewhere. These
#' values are in general **not** a normalized probability mass function, and
#' the results of `plkd`, `qlkd` and `rlkd` do not then describe a probability
#' distribution. For finite \eqn{q \ge 0}{q >= 0}, each tail given by `plkd` is then
#' the sum of the values of `dlkd` on that side of `q`, or 1 if the sum is larger. Both
#' tails are monotone in `q`, but in general they do not add to one, and `qlkd` can give
#' different quantiles for `lower.tail = TRUE` with probability `p` and
#' `lower.tail = FALSE` with `1 - p`. Each function gives one warning per call in this
#' case. Use `truncate = TRUE` in this region.
#'
#' @section Numerical evaluation:
#' *Mass function.* With \eqn{w = \sqrt{(1 - \beta)/\phi}}{w = sqrt((1 - beta)/phi)},
#' \eqn{a = \mu w}{a = mu w}, \eqn{b = 1 - \beta - w}{b = 1 - beta - w},
#' \eqn{A = a + b y}{A = a + b y} and \eqn{M = A + \beta y}{M = A + beta y}, the
#' logarithm of the mass function is evaluated for \eqn{y \ge 1}{y >= 1} as
#' \deqn{\log P(y) = \log\frac{a}{\sqrt{2 \pi y M A}} - J(y) - s(y) -
#' s(A/\beta) + s(M/\beta),}{log P(y) = log(a / sqrt(2 pi y M A)) - J(y) - s(y) - s(A/beta) + s(M/beta),}
#' \deqn{J(y) = D(y, M) + D\{A, (1 - \beta) M\}/\beta, \qquad D(x, m) = x
#' \log(x/m) + m - x \ge 0,}{J(y) = D(y, M) + D(A, (1 - beta) M)/beta, D(x, m) = x log(x/m) + m - x >= 0,}
#' where \eqn{s}{s} is the remainder of Stirling's formula for
#' \eqn{\log\Gamma(x + 1)}{log Gamma(x + 1)}. For \eqn{\beta < 0}{beta < 0} the
#' equivalent parameter \eqn{-\beta/(1 - \beta)}{-beta/(1 - beta)}, in
#' \eqn{(0, 1)}{(0, 1)}, is used with the same \eqn{\mu}{mu} and
#' \eqn{\phi}{phi}. For \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)}
#' all terms of \eqn{-\log P(y)}{-log P(y)} are nonnegative, so that none
#' cancel, and for smaller \eqn{\phi}{phi} \eqn{A}{A} is computed in extended
#' precision. The cost does not depend on \eqn{y}{y}. For 40,000 parameter sets
#' with means from 1e-12 to 1e10, counts up to 4e15 and
#' \eqn{\phi/\phi_{\min}}{phi/phi_min} from 1e-4 to 1e16, the error of
#' \eqn{\log P(y)}{log P(y)} was below 3e-15 times
#' \eqn{1 + |\log P(y)| + \log(1 + y)}{1 + |log P(y)| + log(1 + y)}. Above 1e60,
#' \eqn{y}{y}, \eqn{\mu}{mu} and \eqn{\beta}{beta} are scaled by a power of 2, which
#' multiplies \eqn{A}{A}, \eqn{M}{M} and \eqn{J}{J} by the same factor, and
#' \eqn{\log a = \log\mu + \log w}{log a = log mu + log w} is used where
#' \eqn{a}{a} overflows; the same accuracy was measured on 5,631 parameter sets
#' with means from 1e150 to 1e308. A value below the range of double precision is
#' `-Inf`.
#'
#' *Support.* For \eqn{\phi < \phi_{\min}(\beta)}{phi < phi_min(beta)} the support
#' is \eqn{0, \ldots, x_{\max}}{0, ..., x_max}. With \eqn{\beta \ge 0}{beta >= 0},
#' after the change of parameter above, a count
#' \eqn{m > \max(\mu, 1)}{m > max(mu, 1)} belongs to it if and only if
#' \deqn{\phi > (1 - \beta) \left\{\frac{m - \mu}{\beta + (1 - \beta) m}\right\}^2.}{phi > (1 - beta) ((m - mu) / (beta + (1 - beta) m))^2.}
#' The comparison is made in exact arithmetic on the supplied values, without a
#' tolerance; at equality the mass at \eqn{m}{m} is zero, and \eqn{m}{m} is
#' outside the support. The right side increases with \eqn{m}{m}, so
#' \eqn{x_{\max}}{x_max} is found by bisection. It is exact up to
#' \eqn{2^{105}}{2^105}, and above that within a relative error of
#' \eqn{2^{-103}}{2^-103} before it is rounded to a double. With `truncate = TRUE` the probabilities are divided by
#' their sum. They are continuous in the parameters, but change quickly where a
#' count enters the support if \eqn{\phi}{phi} is small.
#'
#' *Tail sums.* `plkd` adds the probabilities of one side, from the mode outward
#' when that side contains it, relative to the largest one. A side with
#' probability at most 3/4 is summed and the other is its complement. For
#' \eqn{y > \mu}{y > mu},
#' \deqn{\frac{P(y + 1)}{P(y)} \le e^{-J'(y)} < 1, \qquad \sum_{k > y} P(k) \le
#' \frac{P(y)}{e^{J'(y)} - 1},}{P(y + 1)/P(y) <= exp(-J'(y)) < 1, sum_{k > y} P(k) <= P(y) / (exp(J'(y)) - 1),}
#' and the sum stops when this bound, or its analogue for
#' \eqn{\phi < \phi_{\min}(\beta)}{phi < phi_min(beta)} or for the lower side, is
#' below 1e-17 of the sum. Long ranges are divided into blocks of
#' \eqn{2^m}{2^m} counts, each added with a 16-point Gaussian rule for equally
#' spaced points whose error bound is also kept below 1e-17 of the sum. The
#' number of evaluations therefore grows slowly with the length of the range: it
#' was about 1,200 for a support of 1.9e10 counts. In 6,012 comparisons with
#' sums in high-precision arithmetic, with means up to 3e6 and
#' \eqn{\phi/\phi_{\min}}{phi/phi_min} from 1e-4 to 1e16, the largest error of a
#' log-probability was 1.9e-15 times one plus its absolute value. When one count
#' of a truncated law has probability above 1/2, its logarithm is
#' \eqn{-\log(1 + r)}{-log(1 + r)}, with \eqn{r}{r} the sum of the other
#' probabilities relative to it, and is accurate also when it is close to 0.
#'
#' *Quantiles.* `qlkd` returns the smallest integer \eqn{y}{y} with
#' \eqn{F(y) \ge p}{F(y) >= p}, up to a relative tolerance of 64 unit roundoffs
#' (32 machine epsilons), where \eqn{F}{F} is evaluated by `plkd` with the same
#' `lower.tail` and `log.p`. Above \eqn{2^{53}}{2^53}, where not every integer is a
#' double, it is the smallest integer representable as a double with that
#' property. It is monotone in `p` and inverts `plkd` at every
#' `q` where the computed probability differs from that at `q - 1` and is not
#' 0 or 1. As in base R, `plkd` uses `floor(q + 1e-7)`, so that a value just below an
#' integer, such as `2.9999999999`, is treated as that integer.
#'
#' *Limits.* A sum is returned only when every term is evaluated at an exact count,
#' or at an exact node of a block over which the summand varies slowly; otherwise the
#' result is `NaN` with a warning. Counts inside the sums are pairs of doubles, exact up
#' to \eqn{2^{105}}{2^105} (about 4e31), also where consecutive integers are not doubles.
#' For 20,000 laws with means from \eqn{2^{40}}{2^40} to \eqn{2^{70}}{2^70},
#' \eqn{\beta}{beta} from -1e18 to 0.99 and standard deviations from 0.1 to 1e9 times
#' the spacing of doubles at the mean, none was `NaN` and the largest error of
#' \eqn{\log P(y)}{log P(y)} and of both log tails was 3.3e-15 times one plus the
#' absolute value. For \eqn{1 - \beta}{1 - beta} about 3e-12 the error reaches about 1.2e-14 on
#' the same scale. When the mean, the count or the end of the support is above
#' \eqn{2^{105}}{2^105}, the result can be `NaN` with a warning, also if the standard deviation
#' is many spacings of doubles; the values returned there had errors up to 8.1e-15 for
#' 2,500 laws with means from \eqn{2^{90}}{2^90} to \eqn{2^{200}}{2^200} and
#' \eqn{\beta}{beta} from -3e8 to 0.99. A count `x` or `q` above
#' \eqn{2^{53}}{2^53} is the double supplied, so an integer that is not a double is
#' rounded before the call.
#'
#' The result is `NaN` with a warning when the parameters are invalid, when
#' \eqn{\mu \sqrt{(1 - \beta)/\phi}}{mu sqrt((1 - beta)/phi)} overflows
#' (\eqn{\mu}{mu} above 1e154 with a small \eqn{\phi}{phi}, for example), the law
#' is truncated or a distribution function is requested, and the count is not outside
#' the support, or when 5e6 evaluations do not bring the bound of a sum below its
#' limit. Long computations can be interrupted. `rlkd` returns integers, and `NA`
#' with a warning for a draw of `.Machine$integer.max` or more.
#'
#' For \eqn{|\beta|}{|beta|} above 1e100 with a finite support, `qlkd` and `rlkd`
#' can take about a second per value.
#'
#' @section Random generation:
#' `rlkd` draws one 64-bit seed from the R random number generator and gives
#' each observation its own C++ `std::mt19937_64` stream. Results are
#' reproducible with [base::set.seed()] and do not depend on `n.threads`. With
#' branching the stream depends only on the seed and the arguments, not on the
#' platform or its C++ library: Poisson, negative binomial and gamma variates
#' (\enc{Hörmann}{Hoermann}, 1993; Marsaglia and Tsang, 2000) are computed from the output
#' of the engine by operations whose rounding is fixed by the IEEE 754 standard. This requires
#' double arithmetic rounded to nearest, without extended-precision evaluation and
#' without compiler options that change values, such as `-ffast-math`. With inversion
#' the same holds unless a uniform number falls within rounding error of a cumulative
#' probability; the probability of this event is of the order of 1e-15 times one plus the
#' standard deviation of the counts, per draw. The methods are
#' \itemize{
#'   \item `"inversion"`: sequential search of the cumulative probabilities
#'     (Consul and Famoye, 2006, pp. 317-318).
#'   \item `"branching"`: total progeny of a Galton-Watson branching process
#'     with Poisson (\eqn{\beta = 0}{beta = 0}, or \eqn{1 - \beta}{1 - beta}
#'     rounded to 1) or negative binomial
#'     generations (Consul and Famoye, 2006, Chapter 16). The total progeny has
#'     the requested distribution only for
#'     \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)} without a
#'     truncation point `t.cap`; observations with other parameters are drawn by
#'     inversion.
#'   \item `"auto"`: branching when
#'     \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)}, no `t.cap`
#'     truncation is requested, and either `mu > 25` or the non-negative
#'     representation of `beta` exceeds 0.6; inversion otherwise.
#' }
#'
#' @param x,q Numeric vector of quantiles. `dlkd` and `dzilkd` give probability
#'   zero, with a warning, to non-integer `x`; `plkd` and `pzilkd` round `q`
#'   down, as `floor(q + 1e-7)`.
#' @param p Numeric vector of probabilities.
#' @param n Number of observations. If `length(n) > 1`, the length is taken to
#'   be the number required.
#' @param mu Numeric vector of non-negative mean parameters.
#' @param phi Numeric vector of positive dispersion indices,
#'   \eqn{\mathrm{Var}(Y)/\mu}{Var(Y)/mu} on the non-truncated domain; `Inf` is
#'   allowed. Ignored if `b` is given.
#' @param beta Numeric vector of shape parameters, `beta < 1`.
#' @param b Optional numeric vector of Lagrangian parameters with
#'   `b + beta < 1`, used instead of `phi`. It is convenient when the model is
#'   stated in the Lagrangian parameters; for example, `b = 0` with
#'   `0 < beta < 1` gives the NB1 distribution. It is recycled
#'   like the other parameters.
#' @param log,log.p Logical; if `TRUE`, probabilities are given as logarithms.
#' @param lower.tail Logical; if `TRUE` (default), probabilities are
#'   \eqn{P(Y \le q)}{P(Y <= q)}, otherwise \eqn{P(Y > q)}{P(Y > q)}.
#' @param truncate Logical; if `TRUE`, the truncated and normalized
#'   distribution is used.
#' @param t.cap Upper truncation point, a single integer from 1 to
#'   `.Machine$integer.max`, or `NULL` for none; other values are an error. It
#'   has an effect only when the argument `truncate` is `TRUE`.
#' @param method Sampling algorithm: `"auto"` (default), `"inversion"` or
#'   `"branching"`.
#' @param n.threads Single integer, the number of OpenMP threads; values below 1
#'   mean one thread, and `NA` or a fraction is an error. At most as many threads
#'   are used as there are processors available, or as `OMP_THREAD_LIMIT` allows if
#'   that is less. Threads are used only for long inputs and when OpenMP is
#'   available.
#'
#' @return
#' `dlkd`, `plkd` and `qlkd` return a numeric vector whose length is the
#' largest of the lengths of the first argument and of the parameters (`mu`,
#' `beta`, and `phi` or `b`), which are recycled to it; it has length zero if
#' any of them has length zero. `dlkd` gives the (log) mass, `plkd` the (log)
#' cumulative or upper tail probability, and `qlkd` the quantile, which for
#' probability one with `lower.tail = TRUE` (zero with `lower.tail = FALSE`)
#' is `Inf`, the truncation point when the distribution is truncated, or 0 for
#' a point mass at zero. `rlkd` returns an integer vector of length `n`, with
#' the parameters recycled to length `n`; a parameter of length zero gives `NA`
#' with a warning, and a negative or missing `n` is an error.
#'
#' An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu < 0`,
#' `mu = Inf`, `phi <= 0`, `beta >= 1`, `beta = -Inf`, or `b + beta >= 1` if `b`
#' is given) and probabilities outside \eqn{[0, 1]}{[0, 1]} give `NaN` with a
#' warning (`NA` for `rlkd`).
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' \enc{Birkhäuser}{Birkhauser}, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' Consul, P. C. and Famoye, F. (1996). Lagrangean Katz family of
#' distributions. *Communications in Statistics - Theory and Methods*, 25(2),
#' 415-434. \doi{10.1080/03610929608831704}
#'
#' \enc{Hörmann}{Hoermann}, W. (1993). The transformed rejection method for generating Poisson
#' random variables. *Insurance: Mathematics and Economics*, 12(1), 39-45.
#' \doi{10.1016/0167-6687(93)90997-4}
#'
#' Jain, G. C. and Consul, P. C. (1971). A generalized negative binomial
#' distribution. *SIAM Journal on Applied Mathematics*, 21(4), 501-513.
#' \doi{10.1137/0121056}
#'
#' Marsaglia, G. and Tsang, W. W. (2000). A simple method for generating gamma
#' variables. *ACM Transactions on Mathematical Software*, 26(3), 363-372.
#' \doi{10.1145/358407.358414}
#'
#' @seealso [dzilkd()] for the zero-inflated form; [lkd_is_truncated()] and
#'   [lkd_support_end()] for the truncated regime; [dpois()] and [dnbinom()] for
#'   special cases.
#' @family discrete distribution families
#'
#' @examples
#' # The mass function sums to one; mean mu and variance phi * mu
#' y <- 0:500
#' f <- dlkd(y, mu = 3, phi = 2, beta = 0.3)
#' m <- sum(y * f)
#' c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#'
#' # Poisson and NB1 special cases
#' all.equal(dlkd(0:10, mu = 3), dpois(0:10, 3))
#' all.equal(dlkd(0:10, mu = 3, phi = 1 / 0.6, beta = 0.4),
#'           dnbinom(0:10, size = 3 * 0.6 / 0.4, prob = 0.6))
#'
#' # beta and -beta / (1 - beta) give the same distribution
#' all.equal(dlkd(0:10, mu = 3, phi = 2, beta = 0.3),
#'           dlkd(0:10, mu = 3, phi = 2, beta = -0.3 / 0.7))
#'
#' # Binomial special case, on a finite support
#' all.equal(dlkd(0:10, mu = 3, phi = 0.7, beta = 0.3, truncate = TRUE),
#'           dbinom(0:10, size = 10, prob = 0.3))
#'
#' # Distribution and quantile functions
#' plkd(0:4, mu = 3, phi = 2, beta = 0.3)
#' qlkd(c(0.25, 0.5, 0.75), mu = 3, phi = 2, beta = 0.3)
#' plkd(30, mu = 3, phi = 2, beta = 0.3, lower.tail = FALSE, log.p = TRUE)
#'
#' # Underdispersion with a truncated support: the mean and the variance
#' # ratio differ from mu and phi when mu is small
#' moments <- function(mu, phi) {
#'   y <- 0:100
#'   f <- dlkd(y, mu, phi, truncate = TRUE)
#'   m <- sum(y * f)
#'   c(mu = mu, phi = phi, max = max(y[f > 0]), mean = m,
#'     ratio = sum((y - m)^2 * f) / m)
#' }
#' rbind(moments(3, 0.6), moments(0.3, 0.4))
#'
#' # Without truncation the values need not sum to one, and a warning is given
#' sum(dlkd(0:100, mu = 0.3, phi = 0.4))
#'
#' # Random generation
#' set.seed(1)
#' r <- rlkd(1000, mu = 3, phi = 2, beta = 0.3)
#' c(mean = mean(r), variance = var(r))
#'
#' plot(0:12, dlkd(0:12, mu = 3, phi = 2, beta = 0.3), type = "h",
#'      xlab = "y", ylab = "probability")
#' points(0:12, dpois(0:12, 3), pch = 16)
#'
#' # Maximum likelihood fit to yearly numbers of discoveries, with
#' # 0 <= beta < 1 and phi above phi_min(beta). The estimate of beta is at
#' # its boundary 0, the generalized Poisson case
#' y <- as.integer(datasets::discoveries)
#' par_lkd <- function(th) {
#'   beta <- th[3]
#'   c(mu = exp(th[1]), phi = (1 + exp(th[2])) / (1 - beta), beta = beta)
#' }
#' nll <- function(th) {
#'   p <- par_lkd(th)
#'   -sum(dlkd(y, p[["mu"]], p[["phi"]], p[["beta"]], log = TRUE))
#' }
#' fit <- optim(c(log(mean(y)), 0, 0.2), nll, method = "L-BFGS-B",
#'              lower = c(-Inf, -Inf, 0), upper = c(Inf, Inf, 0.95))
#' par_lkd(fit$par)
#' c(lkd = -fit$value, poisson = sum(dpois(y, mean(y), log = TRUE)))
#'
#' @name lkd
NULL

#' The Zero-Inflated Lagrangian Katz Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the zero-inflated Lagrangian Katz distribution, a mixture of a point mass at
#' zero with weight `pi` and the distribution of [dlkd()] with weight
#' `1 - pi`.
#'
#' @details
#' With \eqn{P_{LKD}}{P_LKD} the mass function described in [dlkd()],
#' \deqn{P(Y = y) = \pi\, I(y = 0) + (1 - \pi)\, P_{LKD}(y), \quad
#'   0 \le \pi \le 1.}{P(Y = y) = pi I(y = 0) + (1 - pi) P_LKD(y),  0 <= pi <= 1.}
#' The construction is that of zero-inflated count models (Lambert, 1992); see
#' Famoye and Singh (2006) for the zero-inflated generalized Poisson case,
#' \eqn{\beta = 0}{beta = 0}. On the non-truncated domain
#' \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)},
#' \deqn{E(Y) = (1 - \pi)\mu, \qquad
#'   \mathrm{Var}(Y) = (1 - \pi)\mu(\phi + \pi\mu).}{E(Y) = (1 - pi) mu,   Var(Y) = (1 - pi) mu (phi + pi mu).}
#' The value `pi = 0` gives the LKD and `pi = 1` a point mass at zero, as do
#' `mu = 0` and `phi = Inf`. With
#' `truncate = TRUE` the LKD component is truncated and normalized before
#' mixing, and the moments above do not hold in general.
#'
#' The distribution and quantile functions are obtained from those of the LKD:
#' \eqn{F(q) = \pi + (1 - \pi) F_{LKD}(q)}{F(q) = pi + (1 - pi) F_LKD(q)} for
#' \eqn{q \ge 0}{q >= 0}. `rzilkd` returns a structural zero with probability
#' `pi` and otherwise draws from the LKD as `rlkd` does with
#' `method = "auto"`. As described there, its stream depends only on the seed and the
#' arguments, not on the platform or its C++ library, except for draws by inversion whose
#' uniform number falls within rounding error of a cumulative probability.
#'
#' @inheritParams lkd
#' @param pi Numeric vector of zero-inflation probabilities in
#'   \eqn{[0, 1]}{[0, 1]}.
#'
#' @return
#' `dzilkd`, `pzilkd` and `qzilkd` return a numeric vector whose length is the
#' largest of the lengths of the first argument and of the parameters (`mu`,
#' `beta`, `pi`, and `phi` or `b`), which are recycled to it; it has length
#' zero if any of them has length zero. `dzilkd` gives the (log) mass, `pzilkd`
#' the (log) cumulative or upper tail probability, and `qzilkd` the quantile.
#' `rzilkd` returns an integer vector of length `n`, with the parameters
#' recycled to length `n`; a parameter of length zero gives `NA` with a
#' warning, and a negative or missing `n` is an error.
#'
#' An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu < 0`,
#' `mu = Inf`, `phi <= 0`, `beta >= 1`, `beta = -Inf`, `pi` outside
#' \eqn{[0, 1]}{[0, 1]}, or `b + beta >= 1` if `b` is given) and probabilities
#' outside \eqn{[0, 1]}{[0, 1]} give `NaN` with a warning (`NA` for `rzilkd`).
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' \enc{Birkhäuser}{Birkhauser}, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to
#' defects in manufacturing. *Technometrics*, 34(1), 1-14.
#' \doi{10.2307/1269547}
#'
#' Famoye, F. and Singh, K. P. (2006). Zero-inflated generalized Poisson
#' regression model with an application to domestic violence data. *Journal of
#' Data Science*, 4(1), 117-130. \doi{10.6339/JDS.2006.04(1).257}
#'
#' @seealso [dlkd()] for the distribution without zero inflation.
#' @family discrete distribution families
#'
#' @examples
#' y <- 0:500
#' f <- dzilkd(y, mu = 3, phi = 2, beta = 0.3, pi = 0.2)
#' m <- sum(y * f)
#' c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#' c(mean = 0.8 * 3, variance = 0.8 * 3 * (2 + 0.2 * 3))
#'
#' # pi = 0 gives the LKD
#' all.equal(dzilkd(0:10, mu = 3, phi = 2, beta = 0.3),
#'           dlkd(0:10, mu = 3, phi = 2, beta = 0.3))
#'
#' pzilkd(0:3, mu = 3, phi = 2, pi = 0.2)
#' qzilkd(c(0.1, 0.5, 0.9), mu = 3, phi = 2, pi = 0.2)
#'
#' # Truncated, underdispersed LKD component
#' sum(dzilkd(0:100, mu = 3, phi = 0.6, pi = 0.2, truncate = TRUE))
#'
#' set.seed(1)
#' r <- rzilkd(1000, mu = 3, phi = 2, pi = 0.2)
#' plot(table(r), ylab = "frequency")
#'
#' # Zero-inflated generalized Poisson fit (beta = 0, phi > 1) to the number
#' # of physician visits during the first trimester of pregnancy
#' if (requireNamespace("MASS", quietly = TRUE)) {
#'   y <- MASS::birthwt$ftv
#'   par_zi <- function(th) {
#'     c(mu = exp(th[1]), phi = 1 + exp(th[2]), pi = plogis(th[3]))
#'   }
#'   nll <- function(th) {
#'     p <- par_zi(th)
#'     -sum(dzilkd(y, p[["mu"]], p[["phi"]], pi = p[["pi"]], log = TRUE))
#'   }
#'   fit <- optim(c(0, -1, -2), nll, method = "BFGS")
#'   print(par_zi(fit$par))
#' }
#'
#' @name zilkd
NULL

#' Truncated Regime and Support of the Lagrangian Katz Distribution
#'
#' `lkd_is_truncated` tells whether a dispersion index is below the minimum of
#' the distribution on all non-negative integers, and `lkd_support_end` gives
#' the largest count with positive probability.
#'
#' @details
#' The mass function of [dlkd()] is positive for every count when
#' \deqn{\phi \ge \phi_{\min}(\beta) =
#'   \max\{1 - \beta,\; 1/(1 - \beta)\}.}{phi >= phi_min(beta) = max(1 - beta, 1/(1 - beta)).}
#' For \eqn{\phi < \phi_{\min}(\beta)}{phi < phi_min(beta)}, the truncated regime,
#' its factors are all positive only for \eqn{y = 0, \ldots, x_{\max}}{y = 0, ..., xmax}.
#' `lkd_is_truncated` returns `TRUE` in this case and `lkd_support_end` returns
#' \eqn{x_{\max}}{xmax}; see the sections *Truncated form* and *Numerical
#' evaluation* of [dlkd()].
#'
#' The regime, and whether a count up to \eqn{2^{105}}{2^105} is in the support, are
#' decided by the exact sign of the corresponding quantity, on the supplied values
#' and without a tolerance; a support end above \eqn{2^{105}}{2^105} has a relative error
#' of at most \eqn{2^{-103}}{2^-103} before it is rounded to a double. The two functions are the
#' tests used by `dlkd`, `plkd`, `qlkd` and `rlkd` with `truncate = TRUE`.
#' Hence a value of `phi` computed as `1 / (1 - beta)` can be in the truncated
#' regime because of its rounding, with a very distant support end. At equality,
#' as for the binomial distribution, the first count with a zero factor is
#' outside the support.
#'
#' @param phi Numeric vector of positive dispersion indices; `Inf` is allowed.
#' @param beta Numeric vector of shape parameters, `beta < 1`.
#' @param mu Numeric vector of non-negative mean parameters.
#'
#' @return
#' `lkd_is_truncated` returns a logical vector and `lkd_support_end` a numeric
#' vector. The length is that of the longest argument, to which the others are
#' recycled, or zero if any argument has length zero. The support end is `Inf`
#' when the distribution is not truncated and 0 for the point mass at zero
#' (`mu = 0` or `phi = Inf`). It does not depend on a truncation point `t.cap`.
#' Above \eqn{2^{53}}{2^53} it is rounded up to a double.
#'
#' An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu < 0`,
#' `mu = Inf`, `phi <= 0`, `beta >= 1` or `beta = -Inf`) give a warning and `NA`
#' in `lkd_is_truncated` or `NaN` in `lkd_support_end`, which also returns `NaN`
#' with a warning when the exact test leaves the range of double precision.
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' \enc{Birkhäuser}{Birkhauser}, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' @seealso [dlkd()] for the distribution.
#' @family discrete distribution families
#'
#' @examples
#' # phi_min(0) = 1 and phi_min(0.5) = phi_min(-1) = 2
#' lkd_is_truncated(phi = c(0.8, 1, 1.5, 2), beta = c(0, 0, 0.5, -1))
#'
#' # The support end increases with mu and with phi
#' lkd_support_end(mu = c(1, 3, 10), phi = 0.6)
#' lkd_support_end(mu = 3, phi = c(0.3, 0.6, 0.9, 1))
#'
#' # It is the last count with positive probability
#' m <- lkd_support_end(mu = 3, phi = 0.6)
#' dlkd(m + 0:1, mu = 3, phi = 0.6, truncate = TRUE)
#'
#' # Binomial distribution with size 10
#' lkd_support_end(mu = 3, phi = 0.7, beta = 0.3)
#'
#' @name lkd_support
NULL

# phi from b, elementwise; pairs outside b + beta < 1, beta < 1 map to -1, an invalid dispersion
# for which the compiled code returns NaN with a warning
.phi_from_b <- function(b, beta) {
  denom <- 1 - b - beta
  phi <- (1 - beta) / denom^2
  ok <- b + beta < 1 & denom > 0 & beta < 1 & is.finite(denom)
  phi[!is.na(b) & !is.na(beta) & !(ok %in% TRUE)] <- -1
  phi
}

# Common length m of all arguments (0 if any has length 0), or `n` for random generation.
# Recycling precedes the conversion of b, so that b and beta are paired by position.
.recycle_lkd <- function(a, mu, phi, beta, b = NULL, pi = NULL, truncate = FALSE, n = NULL) {
  # Equal lengths, all inside the untruncated domain: nothing to recycle, convert or check
  k <- length(mu)
  if (is.null(b) && k > 0L && length(phi) == k && length(beta) == k &&
      (is.null(pi) || length(pi) == k) &&
      (if (is.null(n)) length(a) == k else k == 1L || k == n) &&
      is.double(phi) && is.double(beta) &&
      isTRUE(all((phi > 1.001 / (1 - beta) & phi > 1.001 * (1 - beta)) | (phi == 1 & beta == 0)))) {
    return(list(m = if (is.null(n)) k else n, a = as.double(a), mu = as.double(mu),
                phi = as.double(phi), beta = as.double(beta), pi = as.double(pi)))
  }
  mu <- as.double(mu)
  beta <- as.double(beta)
  phi <- as.double(if (is.null(b)) phi else b)
  a <- as.double(a)
  zi <- !is.null(pi)
  pi <- as.double(pi)
  lens <- c(length(mu), length(phi), length(beta))
  scalar <- all(lens == 1L)
  if (is.null(n)) lens <- c(lens, length(a))
  if (zi) lens <- c(lens, length(pi))
  if (min(lens) == 0L) return(list(m = 0L))
  m <- if (is.null(n)) max(lens) else n
  if (!is.null(b)) {
    if (!scalar) {
      phi <- rep_len(phi, m)
      beta <- rep_len(beta, m)
    }
    phi <- .phi_from_b(phi, beta)
  }
  if (!truncate) .check_lkd_domain(m, a, mu, phi, beta, pi)
  if (min(lens) < m) {
    if (is.null(n)) a <- rep_len(a, m)
    mu <- rep_len(mu, m)
    phi <- rep_len(phi, m)
    beta <- rep_len(beta, m)
    if (zi) pi <- rep_len(pi, m)
  }
  list(m = m, a = a, mu = mu, phi = phi, beta = beta, pi = pi)
}

# Logical flag with the coercion of base R distribution functions; NA and other lengths are errors
.as_flag <- function(x, name) {
  if (is.logical(x) && length(x) == 1L && !is.na(x)) return(x)
  x <- suppressWarnings(as.logical(x))
  if (length(x) != 1L || is.na(x)) stop("'", name, "' must be TRUE or FALSE", call. = FALSE)
  x
}

# Truncation point for the compiled code, where -1 means none; other values than a positive integer are errors
.as_cap <- function(x) {
  if (is.null(x)) return(-1L)
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 || x > .Machine$integer.max || x != floor(x)) {
    stop("'t.cap' must be NULL or a single integer from 1 to .Machine$integer.max", call. = FALSE)
  }
  as.integer(x)
}

# Number of threads for the compiled code, which limits it to the processors available. Whole values below 1
# mean one thread, as detectCores() - 1 on one core; numbers given as text and logical flags are accepted.
.as_threads <- function(x) {
  x <- suppressWarnings(as.double(x))
  if (length(x) != 1L || is.na(x) || x != floor(x)) {
    stop("'n.threads' must be a single integer", call. = FALSE)
  }
  as.integer(max(1, min(x, .Machine$integer.max)))
}

# Result of the samplers for a zero-length parameter, as in base R
.na_draws <- function(n) {
  warning("NAs produced", call. = FALSE)
  rep(NA_integer_, n)
}

# Policy for the untruncated form with phi < phi_min(beta): keep the values and warn once per call
.check_lkd_domain <- function(m, a, mu, phi, beta, pi) {
  if (lkd_outside_domain_cpp(m, a, mu, phi, beta, pi)) {
    warning("'phi' is below its minimum for the untruncated distribution, so the results do not ",
            "describe a probability distribution; use 'truncate = TRUE' for the proper distribution",
            call. = FALSE)
  }
}

#' @rdname lkd
#' @export
dlkd <- function(x, mu, phi = 1, beta = 0, b = NULL, log = FALSE,
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  rc <- .recycle_lkd(x, mu, phi, beta, b, truncate = truncate)
  if (rc$m == 0L) return(numeric(0))
  dlkd_cpp(rc$a, rc$mu, rc$phi, rc$beta,
           log_p = .as_flag(log, "log"), truncate = truncate,
           t_cap = tc, n_threads = .as_threads(n.threads))
}

#' @rdname lkd
#' @export
plkd <- function(q, mu, phi = 1, beta = 0, b = NULL,
                 lower.tail = TRUE, log.p = FALSE,
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  rc <- .recycle_lkd(q, mu, phi, beta, b, truncate = truncate)
  if (rc$m == 0L) return(numeric(0))
  plkd_cpp(rc$a, rc$mu, rc$phi, rc$beta,
           lower_tail = .as_flag(lower.tail, "lower.tail"), log_p = .as_flag(log.p, "log.p"),
           truncate = truncate, t_cap = tc,
           n_threads = .as_threads(n.threads))
}

#' @rdname lkd
#' @export
qlkd <- function(p, mu, phi = 1, beta = 0, b = NULL,
                 lower.tail = TRUE, log.p = FALSE,
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  rc <- .recycle_lkd(p, mu, phi, beta, b, truncate = truncate)
  if (rc$m == 0L) return(numeric(0))
  qlkd_cpp(rc$a, rc$mu, rc$phi, rc$beta,
           lower_tail = .as_flag(lower.tail, "lower.tail"), log_p = .as_flag(log.p, "log.p"),
           truncate = truncate, t_cap = tc,
           n_threads = .as_threads(n.threads))
}

#' @rdname lkd
#' @export
rlkd <- function(n, mu, phi = 1, beta = 0, b = NULL,
                 method = c("auto", "inversion", "branching"),
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n)
  if (is.na(n) || n < 0L) stop("invalid arguments: 'n' must be a non-negative integer")
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  if (n == 0L) return(integer(0))
  method <- match.arg(method)
  mcode <- switch(method, auto = 0L, inversion = 1L, branching = 2L)
  rc <- .recycle_lkd(NULL, mu, phi, beta, b, truncate = truncate, n = n)
  if (rc$m == 0L) return(.na_draws(n))
  rlkd_cpp(n, rc$mu, rc$phi, rc$beta,
           method_code = mcode, truncate = truncate,
           t_cap = tc, n_threads = .as_threads(n.threads))
}

#' @rdname lkd_support
#' @export
lkd_is_truncated <- function(phi, beta = 0) {
  phi <- as.double(phi)
  beta <- as.double(beta)
  if (min(length(phi), length(beta)) == 0L) return(logical(0))
  m <- max(length(phi), length(beta))
  lkd_is_truncated_cpp(rep_len(phi, m), rep_len(beta, m))
}

#' @rdname lkd_support
#' @export
lkd_support_end <- function(mu, phi = 1, beta = 0) {
  mu <- as.double(mu)
  phi <- as.double(phi)
  beta <- as.double(beta)
  lens <- c(length(mu), length(phi), length(beta))
  if (min(lens) == 0L) return(numeric(0))
  m <- max(lens)
  lkd_support_end_cpp(rep_len(mu, m), rep_len(phi, m), rep_len(beta, m))
}

#' @rdname zilkd
#' @export
dzilkd <- function(x, mu, phi = 1, beta = 0, pi = 0, b = NULL, log = FALSE,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  rc <- .recycle_lkd(x, mu, phi, beta, b, pi, truncate)
  if (rc$m == 0L) return(numeric(0))
  dzilkd_cpp(rc$a, rc$mu, rc$phi, rc$beta, rc$pi,
             log_p = .as_flag(log, "log"), truncate = truncate,
             t_cap = tc, n_threads = .as_threads(n.threads))
}

#' @rdname zilkd
#' @export
pzilkd <- function(q, mu, phi = 1, beta = 0, pi = 0, b = NULL,
                   lower.tail = TRUE, log.p = FALSE,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  rc <- .recycle_lkd(q, mu, phi, beta, b, pi, truncate)
  if (rc$m == 0L) return(numeric(0))
  pzilkd_cpp(rc$a, rc$mu, rc$phi, rc$beta, rc$pi,
             lower_tail = .as_flag(lower.tail, "lower.tail"), log_p = .as_flag(log.p, "log.p"),
             truncate = truncate, t_cap = tc,
             n_threads = .as_threads(n.threads))
}

#' @rdname zilkd
#' @export
qzilkd <- function(p, mu, phi = 1, beta = 0, pi = 0, b = NULL,
                   lower.tail = TRUE, log.p = FALSE,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  rc <- .recycle_lkd(p, mu, phi, beta, b, pi, truncate)
  if (rc$m == 0L) return(numeric(0))
  qzilkd_cpp(rc$a, rc$mu, rc$phi, rc$beta, rc$pi,
             lower_tail = .as_flag(lower.tail, "lower.tail"), log_p = .as_flag(log.p, "log.p"),
             truncate = truncate, t_cap = tc,
             n_threads = .as_threads(n.threads))
}

#' @rdname zilkd
#' @export
rzilkd <- function(n, mu, phi = 1, beta = 0, pi = 0, b = NULL,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n)
  if (is.na(n) || n < 0L) stop("invalid arguments: 'n' must be a non-negative integer")
  truncate <- .as_flag(truncate, "truncate")
  tc <- .as_cap(t.cap)
  if (n == 0L) return(integer(0))
  rc <- .recycle_lkd(NULL, mu, phi, beta, b, pi, truncate, n)
  if (rc$m == 0L) return(.na_draws(n))
  rzilkd_cpp(n, rc$mu, rc$phi, rc$beta, rc$pi,
             truncate = truncate, t_cap = tc,
             n_threads = .as_threads(n.threads))
}
