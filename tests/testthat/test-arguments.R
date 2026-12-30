# Chi-square goodness-of-fit p-value; cells with expected count below 5 are pooled
gof_p <- function(x, prob) {
  e <- prob * length(x)
  o <- tabulate(x + 1, length(prob))
  keep <- e >= 5
  o <- c(o[keep], sum(o[!keep]))
  e <- c(e[keep], sum(e[!keep]))
  o <- o[e > 1e-8]
  e <- e[e > 1e-8]
  pchisq(sum((o - e)^2 / e), length(e) - 1, lower.tail = FALSE)
}

outside <- "untruncated distribution"

test_that("b and beta are recycled by position before the conversion to phi", {
  b <- c(0.1, 0.2, 0.3)
  beta <- c(0, 0.3)
  x <- 0:5
  each <- function(f, ...) mapply(function(x, b, beta) f(x, b = b, beta = beta, ...), x, b, beta)
  expect_silent(d <- dlkd(x, 3, b = b, beta = beta))
  # Mass function at y = 3, b = 0.1, beta = 0.3, a = 3 * (1 - b - beta)
  A <- 1.8 + 0.1 * 3
  expect_equal(d[4], 1.8 / 6 * (A + 0.3) * (A + 0.6) * 0.7^(A / 0.3), tolerance = 1e-13)
  expect_equal(d, each(dlkd, mu = 3), tolerance = 1e-14)
  expect_equal(plkd(x, 3, b = b, beta = beta), each(plkd, mu = 3), tolerance = 1e-14)
  expect_equal(dzilkd(x, 3, b = b, beta = beta, pi = 0.1), each(dzilkd, mu = 3, pi = 0.1), tolerance = 1e-14)
  expect_equal(pzilkd(x, 3, b = b, beta = beta, pi = 0.1), each(pzilkd, mu = 3, pi = 0.1), tolerance = 1e-14)
  p <- rep(0.7, 6)
  one <- mapply(function(b, beta) qlkd(0.7, 30, b = b, beta = beta), rep(b, 2), rep(beta, 3))
  expect_identical(qlkd(p, 30, b = b, beta = beta), one)
  one <- mapply(function(b, beta) qzilkd(0.7, 30, b = b, beta = beta, pi = 0.1), rep(b, 2), rep(beta, 3))
  expect_identical(qzilkd(p, 30, b = b, beta = beta, pi = 0.1), one)

  beta6 <- rep(beta, 3)
  phi6 <- (1 - beta6) / (1 - rep(b, 2) - beta6)^2
  for (r in list(rlkd, rzilkd)) {
    set.seed(3)
    z <- r(600, 30, b = b, beta = beta)
    set.seed(3)
    expect_identical(z, r(600, 30, phi6, beta6))
  }
  expect_identical(dlkd(1, 3, b = numeric(0)), numeric(0))
  expect_identical(plkd(numeric(0), 3, b = 0.1), numeric(0))
})

test_that("Invalid parameters give NaN with a warning and missing ones NA silently", {
  for (f in list(dlkd, plkd, qlkd, dzilkd, pzilkd, qzilkd)) {
    for (bb in list(c(0.8, 0.3), c(0.7, 0.3), c(0.1, 1.2), c(-1, 1), c(-Inf, 0.3))) {
      expect_warning(v <- f(0, 3, b = bb[1], beta = bb[2]), "NaNs produced")
      expect_true(is.nan(v))
    }
    expect_silent(v <- f(c(0, NA, 0, 0), 3, b = c(NA, 0.1, 0.1, 0.1), beta = c(0.3, 0.3, NA, 0.3)))
    expect_identical(is.na(v), c(TRUE, TRUE, TRUE, FALSE))
    expect_false(any(is.nan(v)))
  }
  expect_warning(z <- rlkd(2, 3, b = 0.8, beta = 0.3), "NAs produced")
  expect_identical(z, rep(NA_integer_, 2))
})

test_that("Non-integer and out-of-range sizes give NaN with a warning, as in dbinom", {
  for (f in list(dqpd2, pqpd2, qqpd2, dqbd2, pqbd2, qqbd2)) {
    for (size in c(2.7, 3 + 1e-8, -1, Inf, 1e10)) {
      expect_warning(v <- f(1, size, 0.5), "NaNs produced")
      expect_true(is.nan(v))
    }
    expect_silent(v <- f(1, NA, 0.5))
    expect_true(is.na(v) && !is.nan(v))
  }
  expect_equal(dqpd2(1, 3 + 1e-10, 0.5), dbinom(1, 3, 0.5))
  for (method in c("auto", "inversion", "alias")) {
    expect_warning(z <- rqpd2(3, 2.7, 0.5, method = method), "NAs produced")
    expect_identical(z, rep(NA_integer_, 3))
  }
})

test_that("Quantiles are floored with the tolerance of base R", {
  for (q in c(3 - 1e-9, 3 - 5e-8, 3 - 1e-6, -1e-10, 3 + 1e-9)) {
    expect_equal(plkd(q, 2), ppois(q, 2), tolerance = 1e-14)
    expect_equal(pzilkd(q, 2), ppois(q, 2), tolerance = 1e-14)
    expect_equal(pqpd2(q, 9, 0.3), pbinom(q, 9, 0.3), tolerance = 1e-13)
    expect_equal(pqbd2(q, 3, 0.3, lower.tail = FALSE), pbinom(q, 3, 0.3, lower.tail = FALSE), tolerance = 1e-13)
  }
})

test_that("Non-integer x has probability zero with the base R warning", {
  for (x in c(1.5, -1.5, 9.5, 3 + 1e-6)) {
    msg <- sprintf("non-integer x = %f", x)
    expect_warning(expect_identical(dlkd(x, 2), 0), msg, fixed = TRUE)
    expect_warning(expect_identical(dzilkd(x, 2, log = TRUE), -Inf), msg, fixed = TRUE)
    expect_warning(expect_identical(dqpd2(x, 3, 0.2, log = TRUE), -Inf), msg, fixed = TRUE)
  }
  expect_silent(expect_equal(dlkd(3 + 5e-10, 2), dpois(3, 2)))
  expect_silent(expect_identical(dlkd(c(-1, Inf), 2), c(0, 0)))
})

test_that("Dispersion below the untruncated domain gives one warning per call", {
  n_warn <- function(expr) {
    n <- 0
    withCallingHandlers(expr, warning = function(w) {
      if (grepl(outside, conditionMessage(w))) n <<- n + 1
      invokeRestart("muffleWarning")
    })
    n
  }
  expect_equal(n_warn(d <- dlkd(0:2, c(0.3, 3, 3), c(0.4, 2, 0.5))), 1)
  # Values of the product formula: P(0) = exp(-a), P(1) = a exp(-a - b)
  a <- 0.3 / sqrt(0.4)
  expect_equal(d[1], exp(-a), tolerance = 1e-14)
  expect_equal(n_warn(d <- dlkd(1, 0.3, 0.4)), 1)
  expect_equal(d, a * exp(-a - 1 + 1 / sqrt(0.4)), tolerance = 1e-14)
  expect_equal(n_warn(plkd(1, 0.3, 0.4)), 1)
  expect_equal(n_warn(qlkd(0.5, 0.3, 0.4)), 1)
  expect_equal(n_warn(rlkd(5, 0.3, 0.4)), 1)
  expect_equal(n_warn(dzilkd(1, 0.3, 0.4)), 1)
  expect_equal(n_warn(pzilkd(1, 0.3, 0.4)), 1)
  expect_equal(n_warn(qzilkd(0.5, 0.3, 0.4)), 1)
  expect_equal(n_warn(rzilkd(5, 0.3, 0.4)), 1)
  expect_silent(dlkd(1, 0.3, 0.4, truncate = TRUE))
  expect_silent(dlkd(1, c(3, NA, 3), c(2, 0.4, NA), 0.3))
  # On the boundary itself the distribution is not truncated
  expect_silent(plkd(1, 3, c(1 / 0.7, 1.7), c(0.3, -0.7)))
  # Parameters that no draw uses are not checked
  expect_silent(rlkd(1, 3, c(2, 0.4)))
})

test_that("The branching method samples the truncated distribution where the process does not apply", {
  set.seed(1)
  z <- rlkd(20000, 3, 0.6, method = "branching", truncate = TRUE)
  p <- dlkd(0:20, 3, 0.6, truncate = TRUE)
  expect_equal(max(which(p > 0)) - 1, 13)
  expect_lte(max(z), 13)
  expect_gt(gof_p(z, p), 1e-3)

  z <- rlkd(20000, 3, 2, 0.3, method = "branching", truncate = TRUE, t.cap = 4)
  expect_lte(max(z), 4)
  expect_gt(gof_p(z, dlkd(0:4, 3, 2, 0.3, truncate = TRUE, t.cap = 4)), 1e-3)

  # Both regimes in one call
  z <- rlkd(40000, 3, c(0.6, 2), method = "branching", truncate = TRUE)
  odd <- seq(1, 40000, 2)
  expect_gt(gof_p(z[odd], p), 1e-3)
  expect_gt(gof_p(z[-odd], dlkd(0:200, 3, 2)), 1e-3)
})

test_that("The alias method handles vector parameters", {
  set.seed(5)
  z <- rqpd2(60000, c(6, 10), c(0.3, 0.5, 0.2), s = 0.05, r = 0.02, method = "alias")
  set.seed(5)
  expect_identical(z, rqpd2(60000, c(6, 10), c(0.3, 0.5, 0.2), s = 0.05, r = 0.02, method = "alias", n.threads = 2L))
  size <- rep(c(6, 10), 3)
  prob <- rep(c(0.3, 0.5, 0.2), 2)
  for (j in 1:6) {
    zj <- z[seq(j, 60000, 6)]
    expect_gt(gof_p(zj, dqpd2(0:size[j], size[j], prob[j], 0.05, 0.02)), 1e-3)
  }
  # Two uniform numbers per draw, against one for the inversion method
  set.seed(5)
  invisible(runif(120000))
  u <- runif(1)
  set.seed(5)
  invisible(rqpd2(60000, c(6, 10), 0.3, method = "alias"))
  expect_identical(runif(1), u)

  expect_warning(z <- rqpd2(4, c(5, NA), c(0.5, 0.5, 2, 0), method = "alias"), "NAs produced")
  expect_identical(is.na(z), c(FALSE, TRUE, TRUE, TRUE))
})

test_that("Degenerate limits are point masses in all four functions", {
  point_mass <- function(fd, fp, fq, fr, at, ...) {
    expect_silent({
      expect_identical(fd(0:6, ...), as.double(0:6 == at))
      expect_identical(fd(0:6, ..., log = TRUE), ifelse(0:6 == at, 0, -Inf))
      expect_identical(fp(-1:6, ...), as.double(-1:6 >= at))
      expect_identical(fp(-1:6, ..., lower.tail = FALSE), as.double(-1:6 < at))
      expect_identical(fp(-1:6, ..., log.p = TRUE), ifelse(-1:6 >= at, 0, -Inf))
      expect_identical(fq(c(0.2, 0.5, 1), ...), rep(as.double(at), 3))
      expect_identical(fr(5, ...), rep(as.integer(at), 5))
    })
  }
  for (truncate in c(FALSE, TRUE)) {
    for (beta in c(-0.5, 0, 0.3)) {
      for (mu_phi in list(c(3, Inf), c(0, 2), c(0, 0.5), c(0, Inf))) {
        point_mass(dlkd, plkd, qlkd, rlkd, 0, mu = mu_phi[1], phi = mu_phi[2], beta = beta, truncate = truncate)
        point_mass(dzilkd, pzilkd, qzilkd, rzilkd, 0, mu = mu_phi[1], phi = mu_phi[2], beta = beta,
                   pi = 0.2, truncate = truncate)
      }
    }
  }
  for (sr in list(c(0, 0), c(0.1, 0.1), c(0.07, -0.02))) {
    point_mass(dqpd2, pqpd2, qqpd2, rqpd2, 0, size = 5, prob = 0, s = sr[1], r = sr[2])
    point_mass(dqpd2, pqpd2, qqpd2, rqpd2, 5, size = 5, prob = 1, s = sr[1], r = sr[2])
  }
  point_mass(dqpd2, pqpd2, qqpd2, rqpd2, 0, size = 0, prob = 0.3)

  # P(Y > 0) = -expm1(a psi(beta)) vanishes at rate phi^(-1/2)
  phi <- c(1e4, 1e8, 1e12)
  ref <- -expm1(3 * sqrt(0.7 / phi) * log(0.7) / 0.3)
  expect_equal(plkd(0, 3, phi, 0.3, lower.tail = FALSE) / ref, rep(1, 3), tolerance = 1e-10)

  nan_all <- function(fd, fp, fq, fr, ...) {
    expect_warning(v <- fd(0:1, ...), "NaNs produced")
    expect_warning(v <- c(v, fp(0:1, ...)), "NaNs produced")
    expect_warning(v <- c(v, fq(c(0.5, 1), ...)), "NaNs produced")
    expect_true(all(is.nan(v)))
    expect_warning(z <- fr(2, ...), "NAs produced")
    expect_identical(z, rep(NA_integer_, 2))
  }
  for (truncate in c(FALSE, TRUE)) {
    for (v in list(c(Inf, 2, 0.3), c(Inf, Inf, 0.3), c(3, 2, 1), c(3, 2, -Inf), c(3, 0, 0.3), c(-1, 2, 0.3))) {
      nan_all(dlkd, plkd, qlkd, rlkd, mu = v[1], phi = v[2], beta = v[3], truncate = truncate)
      nan_all(dzilkd, pzilkd, qzilkd, rzilkd, mu = v[1], phi = v[2], beta = v[3], pi = 0.2, truncate = truncate)
    }
  }
  for (v in list(c(0.3, -0.06, 0), c(0.3, Inf, 0), c(0.3, 0, Inf), c(0.3, 1e308, 0), c(0.3, 0, 1e308), c(0, -0.01, 0))) {
    nan_all(dqpd2, pqpd2, qqpd2, rqpd2, size = 5, prob = v[1], s = v[2], r = v[3])
  }
})

test_that("Logical flags are coerced as in base R and must be a single TRUE or FALSE", {
  expect_identical(plkd(1, 3, lower.tail = 1), plkd(1, 3, lower.tail = TRUE))
  expect_equal(plkd(1, 3, lower.tail = 1), ppois(1, 3), tolerance = 1e-13)
  expect_identical(plkd(1, 3, log.p = 1), plkd(1, 3, log.p = TRUE))
  expect_identical(qlkd(-0.5, 3, log.p = 1), qlkd(-0.5, 3, log.p = TRUE))
  expect_identical(dlkd(1, 3, log = 1), dlkd(1, 3, log = TRUE))
  expect_identical(dzilkd(1, 3, pi = 0.2, log = 1), dzilkd(1, 3, pi = 0.2, log = TRUE))
  expect_identical(pzilkd(1, 3, pi = 0.2, lower.tail = 0), pzilkd(1, 3, pi = 0.2, lower.tail = FALSE))
  expect_identical(qzilkd(-0.5, 3, pi = 0.2, log.p = 1), qzilkd(-0.5, 3, pi = 0.2, log.p = TRUE))
  expect_identical(dqpd2(1, 5, 0.3, log = 1), dqpd2(1, 5, 0.3, log = TRUE))
  expect_identical(pqbd2(1, 5, 0.3, lower.tail = 1), pqbd2(1, 5, 0.3))
  expect_identical(qqpd2(-0.5, 5, 0.3, log.p = 1), qqpd2(-0.5, 5, 0.3, log.p = TRUE))
  expect_error(plkd(1, 3, lower.tail = NA), "'lower.tail' must be TRUE or FALSE")
  expect_error(qlkd(0.5, 3, log.p = c(TRUE, FALSE)), "'log.p' must be TRUE or FALSE")
  expect_error(dqpd2(1, 5, 0.3, log = "a"), "'log' must be TRUE or FALSE")
  expect_error(dzilkd(1, 3, log = NULL), "'log' must be TRUE or FALSE")
})

test_that("Elements with a missing argument give no domain warning", {
  expect_silent(expect_identical(dlkd(NA, 3, 0.5), NA_real_))
  expect_silent(expect_identical(plkd(c(NA, 1), 3, c(0.5, 2))[1], NA_real_))
  expect_silent(expect_identical(qlkd(NA, 3, 0.5), NA_real_))
  expect_silent(expect_identical(dzilkd(1, 3, 0.5, pi = NA), NA_real_))
  expect_warning(dlkd(c(NA, 1), 3, 0.5), "untruncated distribution")
  expect_warning(plkd(c(1, NA), 3, c(0.5, 2)), "untruncated distribution")
})

# Calls of the eight functions with a truncation argument, as functions of truncate and t.cap
trunc_calls <- list(
  dlkd = function(...) dlkd(0:5, 3, 2, ...),
  plkd = function(...) plkd(0:5, 3, 2, ...),
  qlkd = function(...) qlkd(c(0.5, 0.999), 3, 2, ...),
  rlkd = function(...) { set.seed(1); rlkd(50, 3, 2, ...) },
  dzilkd = function(...) dzilkd(0:5, 3, 2, pi = 0.2, ...),
  pzilkd = function(...) pzilkd(0:5, 3, 2, pi = 0.2, ...),
  qzilkd = function(...) qzilkd(c(0.5, 0.999), 3, 2, pi = 0.2, ...),
  rzilkd = function(...) { set.seed(1); rzilkd(50, 3, 2, pi = 0.2, ...) }
)

test_that("truncate is coerced as the other flags, and NA or a longer vector is an error", {
  for (f in names(trunc_calls)) {
    g <- trunc_calls[[f]]
    yes <- g(truncate = TRUE, t.cap = 4)
    no <- g(truncate = FALSE, t.cap = 4)
    expect_false(identical(yes, no), info = f)
    for (v in list(1, 1L, "TRUE")) expect_identical(g(truncate = v, t.cap = 4), yes, info = f)
    expect_identical(g(truncate = 0, t.cap = 4), no, info = f)
    for (v in list(NA, c(TRUE, TRUE), "a", NULL, logical(0))) {
      expect_error(g(truncate = v), "'truncate' must be TRUE or FALSE", info = f)
    }
  }
  # The flag also decides the warning for phi below its minimum
  expect_silent(dlkd(1, 0.3, 0.4, truncate = 1))
})

test_that("t.cap is NULL or a single positive integer", {
  for (f in names(trunc_calls)) {
    g <- trunc_calls[[f]]
    expect_identical(g(truncate = TRUE, t.cap = 4), g(truncate = TRUE, t.cap = 4L), info = f)
    expect_silent(g(truncate = TRUE, t.cap = .Machine$integer.max))
    expect_silent(g(truncate = TRUE, t.cap = 1))
    for (v in list(0, -5, NA, NA_real_, NaN, Inf, 2.7, 1e10, c(2, 3), numeric(0), "4", TRUE)) {
      expect_error(g(truncate = TRUE, t.cap = v), "'t.cap' must be NULL or a single integer", info = f)
    }
  }
})

test_that("truncate and t.cap are checked also when the result has length zero", {
  fs <- list(dlkd, plkd, qlkd, dzilkd, pzilkd, qzilkd)
  for (f in c(fs, rlkd, rzilkd)) {
    a <- if (identical(f, rlkd) || identical(f, rzilkd)) 0 else numeric(0)
    expect_length(f(a, 3, 2, truncate = TRUE, t.cap = 4), 0L)
    expect_error(f(a, 3, 2, truncate = NA), "'truncate' must be TRUE or FALSE")
    expect_error(f(a, 3, 2, t.cap = -5), "'t.cap' must be NULL or a single integer")
  }
  for (f in list(rlkd, rzilkd)) expect_error(f(3, numeric(0), 2, t.cap = -5), "'t.cap' must be NULL")
})

# Calls of all functions with threads, as functions of n.threads
thread_calls <- list(
  dlkd = function(...) dlkd(rep(0:9, 60), 3, 2, ...),
  plkd = function(...) plkd(rep(0:9, 60), 3, 2, ...),
  qlkd = function(...) qlkd(rep(1:9 / 10, 60), 3, 2, ...),
  rlkd = function(...) { set.seed(1); rlkd(600, 3, 2, ...) },
  dzilkd = function(...) dzilkd(rep(0:9, 60), 3, 2, pi = 0.2, ...),
  pzilkd = function(...) pzilkd(rep(0:9, 60), 3, 2, pi = 0.2, ...),
  qzilkd = function(...) qzilkd(rep(1:9 / 10, 60), 3, 2, pi = 0.2, ...),
  rzilkd = function(...) { set.seed(1); rzilkd(600, 3, 2, pi = 0.2, ...) },
  dqpd2 = function(...) dqpd2(rep(0:9, 60), 9, 0.3, 0.01, 0.02, ...),
  pqpd2 = function(...) pqpd2(rep(0:9, 60), 9, 0.3, 0.01, 0.02, ...),
  qqpd2 = function(...) qqpd2(rep(1:9 / 10, 60), 9, 0.3, 0.01, 0.02, ...),
  rqpd2 = function(...) { set.seed(1); rqpd2(600, 9, 0.3, 0.01, 0.02, method = "inversion", ...) },
  rqpd2_alias = function(...) { set.seed(1); rqpd2(3000, 9, 0.3, 0.01, 0.02, method = "alias", ...) },
  dqbd2 = function(...) dqbd2(rep(0:9, 60), 9, 0.3, 0.01, ...),
  pqbd2 = function(...) pqbd2(rep(0:9, 60), 9, 0.3, 0.01, ...),
  qqbd2 = function(...) qqbd2(rep(1:9 / 10, 60), 9, 0.3, 0.01, ...),
  rqbd2 = function(...) { set.seed(1); rqbd2(600, 9, 0.3, 0.01, method = "inversion", ...) }
)

test_that("n.threads is a single integer, and values below 1 mean one thread", {
  for (f in names(thread_calls)) {
    g <- thread_calls[[f]]
    ref <- g()
    for (v in list(1, 2L, 2, "2", TRUE, 0, -5L, -Inf, FALSE)) {
      expect_silent(z <- g(n.threads = v))
      expect_identical(z, ref, info = f)
    }
    for (v in list(NA, NA_integer_, NaN, 0.5, -0.5, 2.7, c(1, 2), integer(0), NULL, "a")) {
      expect_error(g(n.threads = v), "'n.threads' must be a single integer", info = f)
    }
  }
})

test_that("Whole values below 1 are passed on as one thread", {
  for (v in list(0, -1L, -1e10, -Inf, FALSE)) expect_identical(.as_threads(v), 1L)
})

test_that("The number of threads is limited to the processors available", {
  most <- team_size_test_cpp(.Machine$integer.max)
  expect_gte(most, 1L)
  for (n in c(1L, 2L, 3L, 1000L, 100000L)) expect_identical(team_size_test_cpp(n), min(n, most))
})

test_that("Results with more threads than processors are those of one thread", {
  skip_on_cran() # uses every processor
  for (f in names(thread_calls)) {
    g <- thread_calls[[f]]
    ref <- g()
    for (n in c(100000, .Machine$integer.max, 1e10, Inf)) expect_identical(g(n.threads = n), ref, info = f)
  }
})
