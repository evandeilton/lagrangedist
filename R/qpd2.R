#' Quasi-Polya II (QPD-II) and Quasi-Binomial II (QBD-II) Distributions
#'
#' Density, distribution function, quantile function, and random generation for
#' the Quasi-Polya II (`qpd2`) and Quasi-Binomial II (`qbd2`) discrete
#' distributions on \eqn{\{0, 1, \dots, n\}}, parameterized with exact
#' orthogonal mean \eqn{E[Y] = n p} independent of dispersion parameters
#' \eqn{(s, r)} (Consul and Famoye, 2006, Chapter 4).
#'
#' @param x,q Vector of quantiles.
#' @param p Vector of probabilities.
#' @param n Number of observations to generate. If `length(n) > 1`, the length
#'   is taken to be the number required.
#' @param size Vector of trial counts (positive integers).
#' @param prob Vector of mean success probabilities in `(0, 1)`.
#' @param s Vector of Lagrangian/Abel dispersion parameters (`s > 0` for
#'   overdispersion, `s < 0` for underdispersion, `s = 0` for Binomial/Beta-Binomial).
#' @param r Vector of Polya/urn dispersion parameters (r = 0 gives QBD-II;
#'   s = 0, r > 0 gives Beta-Binomial).
#' @param log,log.p Logical; if `TRUE`, probabilities `p` are given as `log(p)`.
#' @param lower.tail Logical; if `TRUE` (default), probabilities are
#'   \eqn{P[X \le x]}, otherwise \eqn{P[X > x]}.
#' @param method Random generation algorithm: `"auto"` (default), `"inversion"`,
#'   or `"alias"` (Walker's alias table for scalar parameters).
#' @param n.threads Number of OpenMP threads (default `1L`).
#'
#' @return A numeric vector (`d*`, `p*`, `q*`) or integer vector (`r*`).
#'
#' @references
#' Consul, P. C., & Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' Birkhauser Boston. ISBN 978-0-8176-4365-2.
#'
#' @name qpd2
NULL

.recycle_qpd2 <- function(a, size, prob, s, r) {
  lens <- c(length(a), length(size), length(prob), length(s), length(r))
  if (any(lens == 0L)) {
    return(list(m = 0L, a = numeric(0), size = integer(0),
                prob = numeric(0), s = numeric(0), r = numeric(0)))
  }
  m <- max(lens)
  list(
    m = m,
    a = rep_len(as.double(a), m),
    size = rep_len(as.integer(size), m),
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
            log_p = isTRUE(log), n_threads = as.integer(n.threads))
}

#' @rdname qpd2
#' @export
pqpd2 <- function(q, size, prob, s = 0, r = 0, lower.tail = TRUE, log.p = FALSE,
                  n.threads = 1L) {
  rc <- .recycle_qpd2(q, size, prob, s, r)
  if (rc$m == 0L) return(numeric(0))
  pqpd2_cpp(rc$a, rc$size, rc$prob, rc$s, rc$r,
            lower_tail = isTRUE(lower.tail), log_p = isTRUE(log.p),
            n_threads = as.integer(n.threads))
}

#' @rdname qpd2
#' @export
qqpd2 <- function(p, size, prob, s = 0, r = 0, lower.tail = TRUE, log.p = FALSE,
                  n.threads = 1L) {
  rc <- .recycle_qpd2(p, size, prob, s, r)
  if (rc$m == 0L) return(numeric(0))
  qqpd2_cpp(rc$a, rc$size, rc$prob, rc$s, rc$r,
            lower_tail = isTRUE(lower.tail), log_p = isTRUE(log.p),
            n_threads = as.integer(n.threads))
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
  rqpd2_cpp(n, as.integer(size), as.double(prob), as.double(s), as.double(r),
            method_code = mcode, n_threads = as.integer(n.threads))
}

#' @rdname qpd2
#' @export
dqbd2 <- function(x, size, prob, s = 0, log = FALSE, n.threads = 1L) {
  dqpd2(x, size = size, prob = prob, s = s, r = 0, log = log, n.threads = n.threads)
}

#' @rdname qpd2
#' @export
pqbd2 <- function(q, size, prob, s = 0, lower.tail = TRUE, log.p = FALSE, n.threads = 1L) {
  pqpd2(q, size = size, prob = prob, s = s, r = 0,
        lower.tail = lower.tail, log.p = log.p, n.threads = n.threads)
}

#' @rdname qpd2
#' @export
qqbd2 <- function(p, size, prob, s = 0, lower.tail = TRUE, log.p = FALSE, n.threads = 1L) {
  qqpd2(p, size = size, prob = prob, s = s, r = 0,
        lower.tail = lower.tail, log.p = log.p, n.threads = n.threads)
}

#' @rdname qpd2
#' @export
rqbd2 <- function(n, size, prob, s = 0,
                  method = c("auto", "inversion", "alias"), n.threads = 1L) {
  rqpd2(n, size = size, prob = prob, s = s, r = 0, method = method, n.threads = n.threads)
}
