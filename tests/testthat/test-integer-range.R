# Counts and sizes next to .Machine$integer.max, and operands that are not finite
im <- .Machine$integer.max

test_that("rlkd returns the counts below .Machine$integer.max and NA from there on", {
  # A law concentrated on its mean
  for (o in c(4, 3, 2, 1)) {
    expect_identical(rlkd(3, im - o, 1e-18, 0, truncate = TRUE), rep(as.integer(im - o), 3))
  }
  # The counts next to the end of the int range carry a negligible part of the law
  set.seed(1) # at least one of three draws is beyond the range
  for (mu in c(im + 1, 1e12)) {
    expect_warning(z <- rlkd(3, mu, 0.5, 0, truncate = TRUE, method = "inversion"), "NAs produced")
    expect_true(all(is.na(z) | z > im - 2e6))
  }
  expect_warning(z <- rlkd(3, 1e12, 0.5, 0, truncate = TRUE), "NAs produced")
  expect_identical(z, rep(NA_integer_, 3))
  # A truncation point at the end of the int range is accepted
  set.seed(1)
  expect_silent(z <- rlkd(50, im - 1000, 2, 0, truncate = TRUE, t.cap = im))
  expect_true(all(z < im & z > im - 1e6))
  # The largest int count itself is not returned
  expect_warning(z <- rlkd(5, 1e12, 0.5, 0, truncate = TRUE, t.cap = im), "NAs produced")
  expect_identical(z, rep(NA_integer_, 5))
})

test_that("The kernel gives NaN for a count, a mean or a scale that is not finite", {
  for (v in list(c(NaN, 3), c(2, NaN), c(2, Inf), c(NaN, 1e70))) {
    for (beta in c(0, 1e-40, 0.3)) {
      d <- lkd_real_deriv_test_cpp(v[1], v[2], 0.5, beta)
      expect_false(d$valid)
      expect_true(is.nan(d$ll))
    }
  }
  # sqrt((1 - beta) / phi) is above the largest double
  expect_warning(p <- dlkd(c(1, 1e70), c(1, 1e70), 5e-324, -1.7e308, truncate = TRUE), "NaNs produced")
  expect_true(all(is.nan(p)))
})

test_that("QBD-II and QPD-II functions accept the largest integer size", {
  expect_equal(pqpd2(1, im, 1e-9), pbinom(1, im, 1e-9), tolerance = 1e-12)
  expect_equal(pqbd2(0, im, 1e-9, lower.tail = FALSE), pbinom(0, im, 1e-9, lower.tail = FALSE), tolerance = 1e-12)
  expect_warning(z <- rqpd2(5, im, 1e-9, method = "alias"), "NAs produced")
  expect_identical(z, rep(NA_integer_, 5))
  set.seed(1)
  for (method in c("inversion", "auto")) {
    z <- rqpd2(200, im, 1e-9, method = method)
    expect_false(anyNA(z))
    expect_lt(abs(mean(z) - 1e-9 * im), 5 * sqrt(1e-9 * im / 200))
  }
})
