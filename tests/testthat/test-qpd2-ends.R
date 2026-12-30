# References: log-probabilities through log-gamma functions with at least 60 digits, unchanged with 120.
# Columns: x, size, prob, s, r, log P(x).
test_that("the ends of the QPD-II keep their relative accuracy for large sizes and probabilities near 1", {
  x <- matrix(c(
    0, 1000000, 0x1.47ae147ae147bp-7, 0x1.b409e882fdabcp-2, 0x1.54aa203fd2d24p-271, -0x1.12b6c1fce0276p-5,
    0, 10000, 0x1p-10, 0x1p-2, 0x1p-70, -0x1.3fe7435ab129ap-8,
    100000, 100000, 0x1.ff8p-1, 0x1p-1, 0x1p-60, -0x1.800e0b86aa824p-9,
    0, 1000000, 0x1p-13, 0x1p-9, -0x1p-34, -0x1.005e68775aed5p-4,
    1000000, 1000000, 0x1.ffp-1, 0x1p+0, -0x1p-40, -0x1.001ff9e9cedc4p-8,
    0, 1000000, 0x1p-8, 0, 0x1p+0, -0x1.ccab96224efa3p-5,
    0, 40, 0x1p-12, 0x1p-6, -0x1p-10, -0x1.94b8a4ad42a4ap-8,
    300, 300, 0x1.fff8p-1, -0x1p-24, 0x1p-16, -0x1.2b55084c1aa97p-6,
    0, 1000000000, 0x1p-34, 0x1p-20, 0x1p-50, -0x1.ff76d46f03457p-15,
    0, 2147483647, 0x1p-35, 0, 0x1p-31, -0x1.62e42feeb39efp-5
  ), ncol = 6, byrow = TRUE)
  v <- dqpd2(x[, 1], x[, 2], x[, 3], x[, 4], x[, 5], log = TRUE)
  expect_lt(max(abs(v / x[, 6] - 1)), 1e-14)
  # The equivalent parameters and the reflected count give the same values
  expect_lt(max(abs(dqpd2(x[, 1], x[, 2], x[, 3], x[, 4] + x[, 5], -x[, 5], log = TRUE)[2:6] / x[2:6, 6] - 1)), 1e-14)
  expect_lt(max(abs(dqpd2(x[, 2] - x[, 1], x[, 2], 1 - x[, 3], x[, 4], x[, 5], log = TRUE)[2:6] / x[2:6, 6] - 1)), 1e-14)
})

test_that("the ends of the QPD-II are continuous where the sum of logarithms starts to use blocks", {
  # r = 0 has a closed form; r = 1e-300 gives the same terms through the sum
  for (n in c(2:4, 30:36, 62:70, 1000)) {
    expect_equal(dqpd2(0, n, 1e-3 / n, 0.01, 1e-300, log = TRUE), dqpd2(0, n, 1e-3 / n, 0.01, log = TRUE), tolerance = 1e-14)
  }
})
