# References: the sums over the factors of the mass function in rational arithmetic
f <- lagrangedist:::qpd2_deriv_test_cpp
lower <- c(1, 4, 7, 5, 8, 9) # entries (pp, ps, pr, ss, sr, rr) of a symmetric matrix

test_that("the QPD-II information keeps the counts whose probability underflows", {
  # Columns: size, prob, s, r and the entries of the information matrix
  x <- matrix(c(
    5, 0x1p-700, 0, 0, 0x1.4p+702, 0, 0, 40, 20, 10,
    8, 0x1p-1000, 0, 0x1p-1000, 0x1p+1003, -28, -14, 56, 28, 14,
    6, 0x1p-600, 0x1p-590, 0, 0x1.8p+602, -0x1.dfc4077f101ep+4, -0x1.dfc4077f101ep+3,
    0x1.dfc4077f101ep-6, 0x1.dfc4077f101ep-7, 0x1.dfc4077f101ep-8
  ), ncol = 10, byrow = TRUE)
  for (i in seq_len(nrow(x))) {
    I <- f(0L, x[i, 1], x[i, 2], x[i, 3], x[i, 4])$fisher
    expect_identical(I[lower], I[c(1, 2, 3, 5, 6, 9)])
    ref <- x[i, 5:10]
    expect_lt(max(abs(I[lower] - ref) / ifelse(ref == 0, 1, abs(ref))), 1e-11)
  }
})

test_that("QPD-II derivatives above the largest double are infinite with their sign and the others are kept", {
  # The gradient is finite and only the second derivative in prob overflows
  d <- f(1L, 5L, 0x1p-700, 0, 0)
  expect_true(d$valid)
  expect_equal(d$ll, log(5) - 700 * log(2), tolerance = 1e-14)
  expect_equal(d$grad, c(0x1p+700, -8, -4), tolerance = 1e-14)
  expect_equal(d$hess[lower], c(-Inf, 12, 6, 52, 26, 16), tolerance = 1e-14)
  # All derivatives overflow
  d <- f(3L, 5L, 1e-310, 0, 0)
  expect_true(d$valid)
  expect_true(is.finite(d$ll))
  expect_identical(c(d$grad, d$hess), rep(c(Inf, -Inf), c(3, 9)))
  # Without a finite gradient there is no information matrix
  expect_true(all(is.nan(d$fisher)))
  expect_true(all(is.nan(f(0L, 1L, 1e-310, 0, 0)$fisher)))
  # Factors next to 0 on one side of the support never meet an infinite term of the other sign
  for (p in c(5e-324, 1e-310, 1e-170, 0.5, 1 - 2^-53)) for (s in c(0, 5e-324, 1e-200, 3)) for (r in c(0, 5e-324, 1e-200, 3)) {
    for (y in 0:4) expect_false(anyNA(unlist(f(y, 4L, p, s, r)[c("ll", "grad", "hess")])))
  }
})

test_that("the QPD-II gradient matches the numerical one at the ends of a long support", {
  skip_if_not_installed("numDeriv")
  for (y in c(0L, 3000L)) {
    # P(y) is above 0.9
    v <- c(if (y == 0L) 1e-5 else 1 - 1e-5, 0.01, 0.02)
    h <- c(1e-6, 1e-3, 1e-3)
    g <- function(u) dqpd2(y, 3000, v[1] + h[1] * u[1], v[2] + h[2] * u[2], v[3] + h[3] * u[3], log = TRUE)
    d <- f(y, 3000L, v[1], v[2], v[3])
    expect_gt(d$ll, -0.1)
    expect_equal(d$grad * h, numDeriv::grad(g, c(0, 0, 0)), tolerance = 1e-6)
  }
})

test_that("the QPD-II derivatives in s and r keep their accuracy where P(0) or P(size) is next to 1", {
  # Columns: y, size, prob, s, r and the derivatives s, r, ss, sr, rr from polygamma functions in 160 digits
  x <- matrix(c(
    0, 3000, 0x1p-20, 0x1.47ae147ae147bp-7, 0x1.47ae147ae147bp-6, 0.0030409015708705678, 0.00099530019376482258, -0.39444639766679267, -0.10029285476065892, -0.047712045213864485,
    3000, 3000, 0x1.ffffep-1, 0x1.47ae147ae147bp-7, 0x1.47ae147ae147bp-6, 0.0030409015708705678, 0.00099530019376482258, -0.39444639766679267, -0.10029285476065892, -0.047712045213864485,
    0, 100000, 0x1p-40, 0x1p-1, 0x1p-2, 2.4252120894754197e-12, 1.04961505075253e-12, -8.0838934410441549e-12, -3.2335864779774064e-12, -1.9296181066063086e-12,
    0, 40, 0x1p-30, 0x1p-7, -0x1p-7, 1.1059145348968196e-6, 6.0044698992644402e-7, -7.7868178786350579e-5, -4.3932229853053987e-5, -3.0800935896192951e-5,
    100000, 100000, 0x1.fffffff8p-1, 0x1p-10, 3, 3.0982993731792293e-7, 7.2648041795671149e-10, -0.0003094035870213399, -1.04804632772182e-7, -4.4985483846486841e-10
  ), ncol = 10, byrow = TRUE)
  for (i in seq_len(nrow(x))) {
    d <- f(x[i, 1], x[i, 2], x[i, 3], x[i, 4], x[i, 5])
    expect_true(d$valid)
    ref <- x[i, 6:10]
    expect_lt(max(abs(c(d$grad[2:3], d$hess[c(5, 8, 9)]) - ref) / abs(ref)), 1e-13)
  }
})

test_that("the QPD-II derivatives at 0 and size are finite up to the largest double", {
  # With size = 2, prob = 1/2 and s = -1/4 the derivatives are 1/r in r and -1/r^2 twice in r
  for (y in c(0L, 2L)) {
    expect_equal(f(y, 2L, 0.5, -0.25, 8e-309)$grad[3] / 1.25e308, 1, tolerance = 1e-14)
    expect_equal(f(y, 2L, 0.5, -0.25, 8e-155)$hess[9] / -1.5625e308, 1, tolerance = 1e-14)
  }
})
