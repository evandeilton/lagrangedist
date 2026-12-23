# Points q whose computed probability differs from that at q - 1 and is not an end value must be
# recovered by the quantile function, for each combination of lower.tail and log.p.
expect_round_trip <- function(pfun, qfun, q, ...) {
  for (lower in c(TRUE, FALSE)) {
    for (logp in c(TRUE, FALSE)) {
      p <- pfun(q, ..., lower.tail = lower, log.p = logp)
      before <- pfun(q - 1, ..., lower.tail = lower, log.p = logp)
      ok <- is.finite(p) & p != before & p != (if (logp) 0 else 1) & p != (if (logp) -Inf else 0)
      expect_gt(sum(ok), 0)
      back <- qfun(p[ok], ..., lower.tail = lower, log.p = logp)
      expect_identical(back, as.double(q[ok]), label = paste("lower.tail", lower, "log.p", logp))
    }
  }
}

test_that("qlkd inverts plkd in moderate and deep tails", {
  expect_identical(
    qlkd(plkd(50, 29.3, 2.13, 0.24, log.p = TRUE), 29.3, 2.13, 0.24, log.p = TRUE), 50)
  expect_round_trip(plkd, qlkd, 0:90, mu = 29.3, phi = 2.13, beta = 0.24)
  expect_round_trip(plkd, qlkd, 20:240, mu = 100, phi = 2, beta = 0.3)
  expect_round_trip(plkd, qlkd, 100:340, mu = 200)
  expect_round_trip(plkd, qlkd, seq(4700, 5400, by = 20), mu = 5000)
  expect_round_trip(plkd, qlkd, seq(600, 1360, by = 8), mu = 900, phi = 3, beta = 0.1)
})

test_that("qzilkd inverts pzilkd, also where the probability is close to pi", {
  expect_identical(qzilkd(pzilkd(0, 30, 2, 0, 0.6), 30, 2, 0, 0.6), 0)
  expect_round_trip(pzilkd, qzilkd, 0:180, mu = 60, phi = 3, beta = 0.2, pi = 0.1)
  expect_round_trip(pzilkd, qzilkd, 0:260, mu = 120, phi = 2, beta = 0.3, pi = 0.3)
  expect_round_trip(pzilkd, qzilkd, 0:100, mu = 30, phi = 2, beta = 0, pi = 0.6)
  expect_round_trip(pzilkd, qzilkd, 0:70, mu = 40, phi = 0.5, beta = 0, pi = 0.2, truncate = TRUE)
})

test_that("qlkd inverts plkd for the truncated distribution", {
  expect_round_trip(plkd, qlkd, 40:190, mu = 100, phi = 0.8, beta = 0.1, truncate = TRUE)
  expect_round_trip(plkd, qlkd, 230:400, mu = 300, phi = 0.3, beta = 0.05, truncate = TRUE)
})

test_that("qqpd2 and qqbd2 invert their distribution functions", {
  expect_round_trip(pqpd2, qqpd2, 0:300, size = 300, prob = 0.5)
  expect_round_trip(pqpd2, qqpd2, seq(0, 400, by = 2), size = 400, prob = 0.3, s = 5e-4, r = 2e-4)
  expect_round_trip(pqbd2, qqbd2, 0:100, size = 100, prob = 0.2, s = 0.01)
})

test_that("Quantiles of probabilities computed elsewhere are within one unit of base R", {
  q <- 0:250
  p <- ppois(q, 150, log.p = TRUE)
  ok <- p < 0
  expect_true(all(abs(qlkd(p[ok], 150, log.p = TRUE) - qpois(p[ok], 150, log.p = TRUE)) <= 1))
  # Probabilities between two values of the distribution function have an unambiguous quantile
  mid <- log(ppois(q[100:200], 150) - 0.5 * dpois(q[100:200], 150))
  expect_identical(qlkd(mid, 150, log.p = TRUE), qpois(mid, 150, log.p = TRUE))
})
