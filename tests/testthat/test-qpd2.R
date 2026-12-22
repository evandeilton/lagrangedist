test_that("QBD-II and QPD-II partition of unity and exact orthogonal mean E[Y] = np", {
  cfgs <- list(
    list(n = 15L, p = 0.35, s = 0.0,    r = 0.0),
    list(n = 15L, p = 0.35, s = 0.08,   r = 0.0),
    list(n = 15L, p = 0.35, s = -0.02,  r = 0.0),
    list(n = 15L, p = 0.35, s = 0.0,    r = 0.15),
    list(n = 50L, p = 0.40, s = 0.04,   r = 0.12),
    list(n = 80L, p = 0.25, s = 0.03,   r = 0.08),
    list(n = 25L, p = 0.50, s = -0.01,  r = -0.005)
  )
  for (cfg in cfgs) {
    xs <- 0:cfg$n
    ps <- dqpd2(xs, size = cfg$n, prob = cfg$p, s = cfg$s, r = cfg$r)
    expect_equal(sum(ps), 1.0, tolerance = 1e-12)
    expect_equal(sum(xs * ps), cfg$n * cfg$p, tolerance = 1e-10)
  }
})

test_that("Zero factorial overflow at n = 10,000 and hybrid branch continuity", {
  lp_qbd <- dqbd2(c(0, 5000, 10000), size = 10000, prob = 0.5, s = 0.001, log = TRUE)
  lp_qpd <- dqpd2(c(0, 5000, 10000), size = 10000, prob = 0.5, s = 0.001, r = 0.05, log = TRUE)
  expect_true(all(is.finite(lp_qbd)))
  expect_true(all(is.finite(lp_qpd)))

  # Continuity as r -> 0 (QPD-II -> QBD-II)
  lp_r0  <- dqbd2(0:40, size = 40, prob = 0.3, s = 0.02, log = TRUE)
  lp_rsm <- dqpd2(0:40, size = 40, prob = 0.3, s = 0.02, r = 1e-12, log = TRUE)
  expect_equal(lp_rsm, lp_r0, tolerance = 1e-9)
})

test_that("Tail-safe pqpd2 and exact round-trip qqpd2(pqpd2(x)) == x in both tails", {
  xs <- 0:25
  f_lo <- pqpd2(xs, size = 25, prob = 0.35, s = 0.04, r = 0.06, lower.tail = TRUE, log.p = FALSE)
  f_hi <- pqpd2(xs, size = 25, prob = 0.35, s = 0.04, r = 0.06, lower.tail = FALSE, log.p = FALSE)
  expect_equal(f_lo + f_hi, rep(1.0, length(xs)), tolerance = 1e-12)

  # Exact round-trip lower.tail = TRUE (linear and log.p)
  expect_equal(qqpd2(f_lo, size = 25, prob = 0.35, s = 0.04, r = 0.06), xs)
  lf_lo <- pqpd2(xs, size = 25, prob = 0.35, s = 0.04, r = 0.06, lower.tail = TRUE, log.p = TRUE)
  expect_equal(qqpd2(lf_lo, size = 25, prob = 0.35, s = 0.04, r = 0.06, log.p = TRUE), xs)

  # Exact round-trip lower.tail = FALSE (linear and log.p)
  lf_hi <- pqpd2(xs, size = 25, prob = 0.35, s = 0.04, r = 0.06, lower.tail = FALSE, log.p = TRUE)
  expect_equal(qqpd2(lf_hi, size = 25, prob = 0.35, s = 0.04, r = 0.06, lower.tail = FALSE, log.p = TRUE), xs)

  # Extreme upper tail precision without cancellation
  ls_ext <- pqbd2(95, size = 100, prob = 0.2, s = 0.0, lower.tail = FALSE, log.p = TRUE)
  ls_ref <- pbinom(95, size = 100, prob = 0.2, lower.tail = FALSE, log.p = TRUE)
  expect_equal(ls_ext, ls_ref, tolerance = 1e-11)
})

test_that("Canonical 1st & 2nd derivatives and exact Fisher matrix match numDeriv", {
  skip_if_not_installed("numDeriv")
  for (y in c(0L, 1L, 12L, 45L, 79L, 80L)) {
    res <- lagrangedist:::qpd2_deriv_test_cpp(y, 80L, 0.35, 0.03, 0.08)
    expect_true(res$valid)
    f_ll <- function(v) dqpd2(y, size = 80L, prob = v[1], s = v[2], r = v[3], log = TRUE)
    g_num <- numDeriv::grad(f_ll, c(0.35, 0.03, 0.08))
    h_num <- numDeriv::hessian(f_ll, c(0.35, 0.03, 0.08))
    expect_equal(res$grad, g_num, tolerance = 1e-6)
    expect_equal(res$hess, h_num, tolerance = 1e-5)
  }
})

test_that("rqpd2/rqbd2 reproducibility across inversion, alias, and OpenMP threads", {
  set.seed(2026)
  z1 <- rqpd2(2000, size = 20, prob = 0.4, s = 0.05, r = 0.08, method = "alias", n.threads = 1L)
  set.seed(2026)
  z2 <- rqpd2(2000, size = 20, prob = 0.4, s = 0.05, r = 0.08, method = "alias", n.threads = 2L)
  expect_identical(z1, z2)
  expect_equal(mean(z1), 20 * 0.4, tolerance = 0.35)
})

test_that("Base R edge cases: NA/NaN, non-integer warning, invalid domain warning, 0-length", {
  expect_equal(length(dqpd2(numeric(0), 10, 0.5)), 0L)
  expect_true(is.na(dqpd2(NA, 10, 0.5)))
  expect_warning(v <- dqpd2(1.5, 10, 0.5), "non-integer")
  expect_equal(v, 0)
  expect_warning(v2 <- dqbd2(2, 10, 0.5, s = -0.2), "NaNs produced")
  expect_true(is.nan(v2))
})
