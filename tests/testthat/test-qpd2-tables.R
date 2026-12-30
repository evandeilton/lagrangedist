# Value of expr, or "stopped" once it takes more than `seconds`
within_time <- function(expr, seconds = 3) {
  on.exit(setTimeLimit())
  tryCatch({
    setTimeLimit(elapsed = seconds, transient = TRUE)
    expr
  }, interrupt = function(e) "stopped", error = function(e) "stopped")
}

test_that("end probabilities and short tails do not depend on size", {
  skip_on_cran()
  n <- 1e8
  expect_identical(within_time(qqpd2(c(0, 1, 0, 1), n, 0.3, 0.01, 0.02)), c(0, n, 0, n))
  expect_identical(within_time(qqpd2(c(-Inf, 0), n, 0.3, 0.01, 0.02, log.p = TRUE)), c(0, n))
  expect_identical(within_time(qqpd2(c(0, 1), n, 0.3, lower.tail = FALSE)), c(n, 0))
  expect_identical(within_time(pqpd2(c(-1, n, -1, n), n, 0.3, 0.01, 0.02)), c(0, 1, 0, 1))
  p <- within_time(pqpd2(c(0, 5, n - 2, 5, 0), n, 0.3, 0.01, 0.02, log.p = TRUE))
  expect_identical(p[1:2], p[5:4])
  expect_lt(abs(p[1] / dqpd2(0, n, 0.3, 0.01, 0.02, log = TRUE) - 1), 1e-14)
  # The median 0 of a law with mean 10 is found from the lower side
  expect_identical(within_time(qqpd2(0.5, n, 1e-7, 0.5, 0.1)), 0)
})

test_that("quantiles and tails of narrow laws of large size need few terms", {
  skip_on_cran()
  n <- 1e8
  p <- c(1e-300, 1e-9, 0.3, 0.5, 1 - 1e-9)
  expect_identical(within_time(qqpd2(p, n, 0.3)), qbinom(p, n, 0.3))
  q <- 3e7 + 4582 * c(-30, -3, 0, 2, 30)
  for (lower in c(TRUE, FALSE)) {
    expect_equal(within_time(pqpd2(q, n, 0.3, lower.tail = lower, log.p = TRUE)),
                 pbinom(q, n, 0.3, lower.tail = lower, log.p = TRUE), tolerance = 1e-10)
  }
})

test_that("the counts left out of a sum do not change it", {
  # Reference: all terms, scaled by the largest one
  log_sum <- function(l) max(l) + log(sum(exp(sort(l - max(l)))))
  for (g in list(c(0.3, 0, 0), c(0.02, 1e-5, 0), c(0.9, 0, 2e-5), c(0.5, 1e-5, -5e-6), c(0.4, -1e-5, 0), c(5e-4, 0, 1e-6))) {
    n <- 20000
    l <- dqpd2(0:n, n, g[1], g[2], g[3], log = TRUE)
    m <- n * g[1]
    sd <- sqrt(sum((0:n - m)^2 * exp(l)))
    lo <- unique(pmax(0, floor(m - sd * c(150, 80, 45, 40, 38, 30, 10, 1))))
    up <- unique(pmin(n - 1, ceiling(m + sd * c(1, 10, 30, 38, 40, 45, 80, 150))))
    expect_equal(pqpd2(lo, n, g[1], g[2], g[3], log.p = TRUE), vapply(lo, function(q) log_sum(l[1:(q + 1)]), 0),
                 tolerance = 1e-13)
    expect_equal(pqpd2(up, n, g[1], g[2], g[3], lower.tail = FALSE, log.p = TRUE),
                 vapply(up, function(q) log_sum(l[(q + 2):(n + 1)]), 0), tolerance = 1e-13)
  }
})

test_that("pqpd2 gives identical values for repeated and for single parameters", {
  one <- function(q, ...) vapply(q, function(x) pqpd2(x, ...), 0)
  for (n in c(1:9, 25, 77, 161, 5001)) {
    # Both sides are next to 1/2 at the central counts
    q <- unique(pmax(0, c((n - 1) / 2 + -1:1, 0, n - 1)))
    for (lower in c(TRUE, FALSE)) for (lg in c(TRUE, FALSE)) for (sr in list(c(0, 0), c(0.01, 0.02), c(0, 0.7))) {
      expect_identical(pqpd2(c(q, rev(q)), n, 0.5, sr[1], sr[2], lower.tail = lower, log.p = lg),
                       one(c(q, rev(q)), n, 0.5, sr[1], sr[2], lower.tail = lower, log.p = lg))
    }
  }
  # Any order of the counts, with and without terms left out
  for (g in list(c(0.3, 0, 0), c(0.3, 1e-5, 2e-5), c(0.2, 0.01, 0.02))) {
    q <- c(25000, 15000, 100, 14900, 49000, 15100, 13000, 12000, 1100, 16000, 15000)
    expect_identical(pqpd2(q, 50000, g[1], g[2], g[3], log.p = TRUE), one(q, 50000, g[1], g[2], g[3], log.p = TRUE))
  }
})

test_that("qqpd2 inverts pqpd2 at its exact values for a wide and a narrow law", {
  for (g in list(c(0.3, 0.01, 0.02), c(0.3, 0, 0), c(1e-3, 0.5, 0.1))) {
    q <- unique(c(floor(30000 * g[1]) + seq(-400, 400, by = 25), 20000))
    q <- q[q >= 0]
    for (lower in c(TRUE, FALSE)) for (lg in c(TRUE, FALSE)) {
      v <- pqpd2(q, 30000, g[1], g[2], g[3], lower.tail = lower, log.p = lg)
      # Values below 1 in the last digits do not determine a count
      i <- if (lg) v < -1e-9 else v < 1 - 1e-9 & v > 1e-300
      expect_identical(qqpd2(v[i], 30000, g[1], g[2], g[3], lower.tail = lower, log.p = lg), q[i])
    }
  }
})

test_that("the memory of qqpd2 does not grow with size far from the mean", {
  skip_on_cran()
  # Linux only: the largest memory of the process, in MB, counted again from here on
  reset <- tryCatch({ cat("5\n", file = "/proc/self/clear_refs"); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
  skip_if_not(reset)
  peak <- function() as.numeric(gsub("[^0-9]", "", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024
  before <- peak()
  # The mean is 1.8e5 and the quantile is at the other end
  qqpd2(0.995, 2e7, 0.009, 0.5, 0.5)
  expect_lt(peak() - before, 60)
})
