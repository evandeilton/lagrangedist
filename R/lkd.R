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
#' with \eqn{\mu > 0}{mu > 0}, \eqn{\phi > 0}{phi > 0} and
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
#' distribution. Use `truncate = TRUE` in this region.
#'
#' @section Numerical evaluation:
#' Probabilities are computed on the log scale. The product in the mass
#' function is evaluated through log-gamma functions, an Euler-Maclaurin
#' expansion or direct summation, depending on its length and sign pattern, and
#' \eqn{\psi(\beta)}{psi(beta)} through its Taylor series near
#' \eqn{\beta = 0}{beta = 0}. `plkd` adds probabilities with the
#' log-sum-exp operation and stops when a bound on the remaining tail is
#' negligible; for `lower.tail = FALSE` and `floor(q) >= mu` the upper tail is summed
#' directly, without forming `1 - F(q)`. `qlkd` returns the smallest integer
#' \eqn{y}{y} with \eqn{F(y) \ge p}{F(y) >= p}, up to a relative tolerance of
#' 64 machine epsilons. `plkd` rounds `q` down without tolerance, so that a
#' value just below an integer, such as `2.9999999999`, is treated as the
#' integer below. Counts are handled as integers: when a result depends
#' on counts above `.Machine$integer.max`, or needs a sum too long to
#' evaluate, it is `NaN` (`NA` for `rlkd`) with a warning.
#'
#' @section Random generation:
#' `rlkd` draws one 64-bit seed from the R random number generator and gives
#' each observation its own C++ `std::mt19937_64` stream. Results are
#' reproducible with [base::set.seed()] and do not depend on `n.threads`; because the
#' C++ standard does not fix the algorithms of its distribution classes, they
#' may differ between compilers and platforms. The methods are
#' \itemize{
#'   \item `"inversion"`: sequential search of the cumulative probabilities
#'     (Consul and Famoye, 2006, pp. 317-318).
#'   \item `"branching"`: total progeny of a Galton-Watson branching process
#'     with Poisson (\eqn{\beta = 0}{beta = 0}) or negative binomial
#'     generations (Consul and Famoye, 2006, Chapter 16). It applies only to
#'     \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)} without
#'     truncation: it ignores `truncate` and `t.cap`, and for smaller
#'     \eqn{\phi}{phi} it samples from a different distribution,
#'     without a warning.
#'   \item `"auto"`: branching when
#'     \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)}, no `t.cap`
#'     truncation is requested, and either `mu > 25` or the non-negative
#'     representation of `beta` exceeds 0.6; inversion otherwise.
#' }
#'
#' @param x,q Numeric vector of quantiles. `dlkd` and `dzilkd` give probability
#'   zero, with a warning, to non-integer `x`; `plkd` and `pzilkd` round `q`
#'   down.
#' @param p Numeric vector of probabilities.
#' @param n Number of observations. If `length(n) > 1`, the length is taken to
#'   be the number required.
#' @param mu Numeric vector of positive mean parameters.
#' @param phi Numeric vector of positive dispersion indices,
#'   \eqn{\mathrm{Var}(Y)/\mu}{Var(Y)/mu} on the non-truncated domain.
#'   Ignored if `b` is given.
#' @param beta Numeric vector of shape parameters, `beta < 1`.
#' @param b Optional numeric vector of Lagrangian parameters with
#'   `b + beta < 1`, used instead of `phi`. It is convenient when the model is
#'   stated in the Lagrangian parameters; for example, `b = 0` with
#'   `0 < beta < 1` gives the NB1 distribution. If `b` is given, the lengths of
#'   `b` and `beta` must be equal or one a multiple of the other.
#' @param log,log.p Logical; if `TRUE`, probabilities are given as logarithms.
#' @param lower.tail Logical; if `TRUE` (default), probabilities are
#'   \eqn{P(Y \le q)}{P(Y <= q)}, otherwise \eqn{P(Y > q)}{P(Y > q)}.
#' @param truncate Logical; if `TRUE`, the truncated and normalized
#'   distribution is used.
#' @param t.cap Upper truncation point, a single positive integer or `NULL`;
#'   it has an effect only when the argument `truncate` is `TRUE`.
#' @param method Sampling algorithm: `"auto"` (default), `"inversion"` or
#'   `"branching"`.
#' @param n.threads Single integer, the number of OpenMP threads. Threads are
#'   used only for long inputs and when OpenMP is available.
#'
#' @return
#' `dlkd`, `plkd` and `qlkd` return a numeric vector whose length is the
#' largest of the lengths of the first argument and of the parameters (`mu`,
#' `beta`, and `phi` or `b`), which are recycled to it; it has length zero if
#' any of them has length zero. `dlkd` gives the (log) mass, `plkd` the (log)
#' cumulative or upper tail probability, and `qlkd` the quantile, which for
#' probability one with `lower.tail = TRUE` (zero with `lower.tail = FALSE`)
#' is `Inf`, or the truncation point when the distribution is truncated. `rlkd` returns an integer vector of length `n`, with the
#' parameters recycled to length `n`; a parameter of length zero gives `NA`
#' with a warning, and a negative or missing `n` is an error.
#'
#' An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu <= 0`,
#' `phi <= 0`, `beta >= 1`) and probabilities outside \eqn{[0, 1]}{[0, 1]} give
#' `NaN` with a warning (`NA` for `rlkd`). Infinite `mu` or `phi` and
#' `beta = -Inf` are not valid values but are not always rejected: the result
#' is `NaN`, `NA` or a degenerate value. If `b` is given, `beta >= 1` or
#' `b + beta >= 1` gives `NA`.
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' Birkhauser, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' Consul, P. C. and Famoye, F. (1996). Lagrangean Katz family of
#' distributions. *Communications in Statistics - Theory and Methods*, 25(2),
#' 415-434. \doi{10.1080/03610929608831704}
#'
#' Jain, G. C. and Consul, P. C. (1971). A generalized negative binomial
#' distribution. *SIAM Journal on Applied Mathematics*, 21(4), 501-513.
#' \doi{10.1137/0121056}
#'
#' @seealso [dzilkd()] for the zero-inflated form; [dpois()] and [dnbinom()]
#'   for special cases.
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
#' # Without truncation the values need not sum to one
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
#' The value `pi = 0` gives the LKD and `pi = 1` a point mass at zero. With
#' `truncate = TRUE` the LKD component is truncated and normalized before
#' mixing, and the moments above do not hold in general.
#'
#' The distribution and quantile functions are obtained from those of the LKD:
#' \eqn{F(q) = \pi + (1 - \pi) F_{LKD}(q)}{F(q) = pi + (1 - pi) F_LKD(q)} for
#' \eqn{q \ge 0}{q >= 0}. `rzilkd` returns a structural zero with probability
#' `pi` and otherwise draws from the LKD as `rlkd` does with
#' `method = "auto"`.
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
#' An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu <= 0`,
#' `phi <= 0`, `beta >= 1`, `pi` outside \eqn{[0, 1]}{[0, 1]}) and
#' probabilities outside \eqn{[0, 1]}{[0, 1]} give `NaN` with a warning (`NA`
#' for `rzilkd`). Infinite `mu` or `phi` and `beta = -Inf` are not valid
#' values but are not always rejected: the result is `NaN`, `NA` or a
#' degenerate value. If `b` is given, `beta >= 1` or `b + beta >= 1` gives
#' `NA`.
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' Birkhauser, Boston. \doi{10.1007/0-8176-4477-6}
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

.resolve_phi_lkd <- function(phi, beta, b) {
  if (!is.null(b)) {
    denom <- 1 - b - beta
    phi_out <- ifelse(denom > 0 & beta < 1, (1 - beta) / (denom^2), NaN)
    return(phi_out)
  }
  phi
}

.recycle_lkd <- function(a, mu, phi, beta, b = NULL) {
  phi_eff <- .resolve_phi_lkd(phi, beta, b)
  lens <- c(length(a), length(mu), length(phi_eff), length(beta))
  if (any(lens == 0L)) {
    return(list(m = 0L, a = numeric(0), mu = numeric(0),
                phi = numeric(0), beta = numeric(0)))
  }
  m <- max(lens)
  list(
    m = m,
    a = rep_len(as.double(a), m),
    mu = rep_len(as.double(mu), m),
    phi = rep_len(as.double(phi_eff), m),
    beta = rep_len(as.double(beta), m)
  )
}

.recycle_zilkd <- function(a, mu, phi, beta, pi, b = NULL) {
  phi_eff <- .resolve_phi_lkd(phi, beta, b)
  lens <- c(length(a), length(mu), length(phi_eff), length(beta), length(pi))
  if (any(lens == 0L)) {
    return(list(m = 0L, a = numeric(0), mu = numeric(0),
                phi = numeric(0), beta = numeric(0), pi = numeric(0)))
  }
  m <- max(lens)
  list(
    m = m,
    a = rep_len(as.double(a), m),
    mu = rep_len(as.double(mu), m),
    phi = rep_len(as.double(phi_eff), m),
    beta = rep_len(as.double(beta), m),
    pi = rep_len(as.double(pi), m)
  )
}

#' @rdname lkd
#' @export
dlkd <- function(x, mu, phi = 1, beta = 0, b = NULL, log = FALSE,
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  rc <- .recycle_lkd(x, mu, phi, beta, b)
  if (rc$m == 0L) return(numeric(0))
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  dlkd_cpp(rc$a, rc$mu, rc$phi, rc$beta,
           log_p = isTRUE(log), truncate = isTRUE(truncate),
           t_cap = tc, n_threads = as.integer(n.threads))
}

#' @rdname lkd
#' @export
plkd <- function(q, mu, phi = 1, beta = 0, b = NULL,
                 lower.tail = TRUE, log.p = FALSE,
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  rc <- .recycle_lkd(q, mu, phi, beta, b)
  if (rc$m == 0L) return(numeric(0))
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  plkd_cpp(rc$a, rc$mu, rc$phi, rc$beta,
           lower_tail = isTRUE(lower.tail), log_p = isTRUE(log.p),
           truncate = isTRUE(truncate), t_cap = tc,
           n_threads = as.integer(n.threads))
}

#' @rdname lkd
#' @export
qlkd <- function(p, mu, phi = 1, beta = 0, b = NULL,
                 lower.tail = TRUE, log.p = FALSE,
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  rc <- .recycle_lkd(p, mu, phi, beta, b)
  if (rc$m == 0L) return(numeric(0))
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  qlkd_cpp(rc$a, rc$mu, rc$phi, rc$beta,
           lower_tail = isTRUE(lower.tail), log_p = isTRUE(log.p),
           truncate = isTRUE(truncate), t_cap = tc,
           n_threads = as.integer(n.threads))
}

#' @rdname lkd
#' @export
rlkd <- function(n, mu, phi = 1, beta = 0, b = NULL,
                 method = c("auto", "inversion", "branching"),
                 truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n)
  if (is.na(n) || n < 0L) stop("invalid arguments: 'n' must be a non-negative integer")
  if (n == 0L) return(integer(0))
  method <- match.arg(method)
  mcode <- switch(method, auto = 0L, inversion = 1L, branching = 2L)
  phi_eff <- .resolve_phi_lkd(phi, beta, b)
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  rlkd_cpp(n, as.double(mu), as.double(phi_eff), as.double(beta),
           method_code = mcode, truncate = isTRUE(truncate),
           t_cap = tc, n_threads = as.integer(n.threads))
}

#' @rdname zilkd
#' @export
dzilkd <- function(x, mu, phi = 1, beta = 0, pi = 0, b = NULL, log = FALSE,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  rc <- .recycle_zilkd(x, mu, phi, beta, pi, b)
  if (rc$m == 0L) return(numeric(0))
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  dzilkd_cpp(rc$a, rc$mu, rc$phi, rc$beta, rc$pi,
             log_p = isTRUE(log), truncate = isTRUE(truncate),
             t_cap = tc, n_threads = as.integer(n.threads))
}

#' @rdname zilkd
#' @export
pzilkd <- function(q, mu, phi = 1, beta = 0, pi = 0, b = NULL,
                   lower.tail = TRUE, log.p = FALSE,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  rc <- .recycle_zilkd(q, mu, phi, beta, pi, b)
  if (rc$m == 0L) return(numeric(0))
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  pzilkd_cpp(rc$a, rc$mu, rc$phi, rc$beta, rc$pi,
             lower_tail = isTRUE(lower.tail), log_p = isTRUE(log.p),
             truncate = isTRUE(truncate), t_cap = tc,
             n_threads = as.integer(n.threads))
}

#' @rdname zilkd
#' @export
qzilkd <- function(p, mu, phi = 1, beta = 0, pi = 0, b = NULL,
                   lower.tail = TRUE, log.p = FALSE,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  rc <- .recycle_zilkd(p, mu, phi, beta, pi, b)
  if (rc$m == 0L) return(numeric(0))
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  qzilkd_cpp(rc$a, rc$mu, rc$phi, rc$beta, rc$pi,
             lower_tail = isTRUE(lower.tail), log_p = isTRUE(log.p),
             truncate = isTRUE(truncate), t_cap = tc,
             n_threads = as.integer(n.threads))
}

#' @rdname zilkd
#' @export
rzilkd <- function(n, mu, phi = 1, beta = 0, pi = 0, b = NULL,
                   truncate = FALSE, t.cap = NULL, n.threads = 1L) {
  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n)
  if (is.na(n) || n < 0L) stop("invalid arguments: 'n' must be a non-negative integer")
  if (n == 0L) return(integer(0))
  phi_eff <- .resolve_phi_lkd(phi, beta, b)
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)
  rzilkd_cpp(n, as.double(mu), as.double(phi_eff), as.double(beta), as.double(pi),
             truncate = isTRUE(truncate), t_cap = tc,
             n_threads = as.integer(n.threads))
}
