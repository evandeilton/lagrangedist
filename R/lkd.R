#' Orthogonally Parameterized Lagrangian Katz (LKD) and Zero-Inflated LKD Distributions
#'
#' Density, distribution function, quantile function, and random generation for
#' the Lagrangian Katz Distribution (`lkd`), its truncated normalized variant
#' for underdispersion, and the Zero-Inflated LKD (`zilkd`), in the orthogonal
#' variance-shape parameterization \eqn{(\mu, \phi, \beta)} with
#' \eqn{E[Y] = \mu} and \eqn{\mathrm{Var}(Y) = \phi \mu} (Consul and Famoye,
#' 2006, Chapter 12).
#'
#' @param x,q Vector of quantiles.
#' @param p Vector of probabilities.
#' @param n Number of observations to generate. If `length(n) > 1`, the length
#'   is taken to be the number required.
#' @param mu Vector of positive mean parameters.
#' @param phi Vector of positive dispersion indices (\eqn{\phi = \mathrm{Var}(Y)/\mu}).
#'   Ignored if `b` is explicitly provided.
#' @param beta Vector of shape parameters (\eqn{\beta < 1}; \eqn{\beta = 0} gives
#'   the Generalized Poisson distribution; canonical branch is \eqn{\beta \in [0, 1)}).
#' @param pi Vector of structural zero-inflation probabilities in `[0, 1]`
#'   (for `zilkd`).
#' @param b Optional vector of original Lagrangian dispersion parameters
#'   (\eqn{b + \beta < 1}); when non-`NULL`, `phi` is computed from `(b, beta)`.
#' @param log,log.p Logical; if `TRUE`, probabilities are given on the log scale.
#' @param lower.tail Logical; if `TRUE` (default), probabilities are
#'   \eqn{P[X \le x]}, otherwise \eqn{P[X > x]}.
#' @param method Random generation algorithm: `"auto"` (default), `"inversion"`,
#'   or `"branching"` (Galton-Watson branching process from Chapter 16).
#' @param truncate Logical; if `TRUE`, evaluates the truncated normalized LKD
#'   on its maximal valid finite support (or `t.cap`).
#' @param t.cap Optional positive integer truncation cap (used when `truncate = TRUE`).
#' @param n.threads Number of OpenMP threads (default `1L`).
#'
#' @return A numeric vector (`d*`, `p*`, `q*`) or integer vector (`r*`).
#'   Counts are handled as integers: when a result depends on counts above
#'   `.Machine$integer.max`, or needs a sum too long to evaluate, it is `NaN`
#'   (`NA` for `r*`) with a warning.
#'
#' @references
#' Consul, P. C., & Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' Birkhauser Boston. ISBN 978-0-8176-4365-2.
#'
#' @name lkd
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

#' @rdname lkd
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

#' @rdname lkd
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

#' @rdname lkd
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

#' @rdname lkd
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
