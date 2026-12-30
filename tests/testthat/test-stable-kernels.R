# Doubles with 15 or more digits are written in hexadecimal, which R reads exactly on every platform.
# Reference values with 50 digits or more (mpmath)
law <- function(mu, phi, beta) lagrangedist:::lkd_law_test_cpp(0, mu, phi, beta)

test_that("The log-PMF is accurate for extreme dispersion", {
  expect_equal(dlkd(0, 5, 1e16, 0.3, log = TRUE), -0x1.ab3a7fbd342f8p-25, tolerance = 1e-14)
  expect_equal(dlkd(0, 5, 1e25, 0.999999999, log = TRUE), -0x1.2aa75af86615dp-50, tolerance = 1e-14)
  expect_equal(dlkd(1e6, 1e-8, 1 / (1 - 1e-14), 1e-14, log = TRUE), -0x1.d6bc86298bd71p+24, tolerance = 1e-14)
})

test_that("A support tie leaves the point outside the support", {
  mu <- 0x1.ef9ee035589e7p+0
  expect_equal(dlkd(0:2, mu, 0.001023424, 0, log = TRUE, truncate = TRUE),
               c(-0x1.3da9b16ba1078p+5, -0x1.5627035881d79p+2, -0x1.3920be4d16a25p-8), tolerance = 1e-13)
  # Exact tie at m = 3: phi = {(3 - 1.5) / 3}^2
  expect_identical(law(1.5, 0.25, 0)$support.end, 2)
  expect_identical(law(1.5, 0.25 * (1 + 2^-52), 0)$support.end, 3)
  # A tiny negative beta enters the comparison only through its sign
  expect_identical(law(1.5, 0.25, -1e-300)$support.end, 2)
})

test_that("Normalizer, mean and variance do not depend on the length of the support", {
  expect_equal(law(0.3, 1e-8, 0)$log.Z, 0x1.b5f01a14e0ed0p+12, tolerance = 1e-13)
  # Finite supports that end beyond 2^31, where the normalizer is 1 to 10 digits and the mean is not mu
  l <- law(5, 0x1.1ba81104f6c80p+29, 1 - 2^-31)
  expect_gt(l$support.end, 2^31)
  expect_equal(l$mean, 0x1.4b9d682670addp+2, tolerance = 1e-13)
  expect_equal(law(5, 0x1.d0662af4f8741p+31, 1 - 2^-34)$mean, 0x1.51bbcb134b0efp+2, tolerance = 1e-13)
})

test_that("Tails far from the requested side and tails of a very heavy law are fast", {
  expect_equal(plkd(1e5, 5, 1e8, 0.9, lower.tail = FALSE), 1.2123987640e-06, tolerance = 1e-9)
  t1 <- system.time(p <- plkd(10, 1e8, 2, 0.3, lower.tail = FALSE))[["elapsed"]]
  t2 <- system.time(q <- plkd(1e8 + 1e6, 1e8, 2, 0.3))[["elapsed"]]
  expect_identical(c(p, q), c(1, 1))
  skip_on_cran()
  expect_lt(max(t1, t2), 0.1)
})

test_that("Quantiles are monotone in p and invert the distribution function", {
  v <- plkd(5166, 5000)
  expect_identical(qlkd(c(v - 2^-53, v, v + 2^-53), 5000), c(5166, 5166, 5166))
  for (mu in c(0.5, 30, 5000)) for (lower in c(TRUE, FALSE)) for (log in c(TRUE, FALSE)) {
    q <- unique(floor(mu + (-5:9) * sqrt(2 * mu)))
    q <- q[q >= 0]
    p <- plkd(q, mu, 2, 0.3, lower.tail = lower, log.p = log)
    # A probability that rounds to 0 or 1 has the end of the support as its quantile
    inside <- is.finite(p) & p != (if (log) 0 else 1) & (log | p > 0)
    q <- q[inside]
    p <- p[inside]
    expect_identical(qlkd(p, mu, 2, 0.3, lower.tail = lower, log.p = log), q)
    near <- sort(c(outer(p, 1 + (-40:40) * 2^-53)))
    x <- qlkd(pmin(near, if (log) 0 else 1), mu, 2, 0.3, lower.tail = lower, log.p = log)
    expect_false(is.unsorted(if (lower) x else rev(x)))
  }
})

test_that("Lower and upper tails are complementary and match the mass function", {
  g <- expand.grid(mu = c(0.2, 7, 60), beta = c(-2, 0, 0.6), f = c(0.4, 1.2, 50))
  phi <- g$f * pmax(1 - g$beta, 1 / (1 - g$beta))
  for (i in seq_len(nrow(g))) {
    q <- 0:80
    a <- list(mu = g$mu[i], phi = phi[i], beta = g$beta[i], truncate = TRUE)
    lo <- do.call(plkd, c(list(q), a))
    expect_equal(lo, cumsum(do.call(dlkd, c(list(q), a))), tolerance = 1e-13)
    expect_equal(lo + do.call(plkd, c(list(q, lower.tail = FALSE), a)), rep(1, 81), tolerance = 1e-14)
  }
})

test_that("The QPD-II log-PMF is accurate for long products and for a probability near 1", {
  expect_equal(dqpd2(0:12, 12, 0.3, 0, 0, log = TRUE), dbinom(0:12, 12, 0.3, log = TRUE), tolerance = 1e-13)
  # r < 0 has the equivalent parameters (s + r, -r)
  expect_equal(dqpd2(0:20, 20, 0.4, 0.05, -0.02, log = TRUE), dqpd2(0:20, 20, 0.4, 0.03, 0.02, log = TRUE),
               tolerance = 1e-13)
  expect_equal(dqpd2(0, 1000, 1e-12, 0, 0, log = TRUE), 1000 * log1p(-1e-12), tolerance = 1e-14)
})

# Exact values below were computed with 60 or more digits of precision or in rational arithmetic
rel_error <- function(x, y) max(abs(x / y - 1))
seconds <- function(expr) system.time(expr)[["elapsed"]]

test_that("the support end is found in few steps when mu and beta are subnormal", {
  t <- seconds({
    a <- dlkd(0, 2^-1019, 1, -5 * 2^-1066, log = TRUE, truncate = TRUE)
    b <- dlkd(0, 0x1.0b2969022dc13p-1016, 1, 0x0.000000000023bp-1022, log = TRUE, truncate = TRUE)
  })
  expect_lt(rel_error(a, -2^-1019), 1e-10)
  expect_lt(rel_error(b, -0x1.0b2969022dc13p-1016), 1e-10)
  skip_on_cran() # wall time depends on the machine
  expect_lt(t, 1)
})

test_that("calls with extreme parameters return quickly", {
  skip_on_cran() # wall time depends on the machine
  t <- seconds(suppressWarnings({
    qzilkd(0.7, 2.15e187, 1.6e265, 0, 0.3)
    qlkd(0.38, 0x1.37e219ee1ba26p+500, 0x1.ed397be78c96fp+988, 0x1.0650e47837931p-191, lower.tail = FALSE)
    qlkd(6.8e-58, 0x1.9578d0ec5aa30p+10, 0x1.63208b844f57dp+39, 1 - 7 * 2^-53, lower.tail = FALSE, truncate = TRUE)
    plkd(1e47, 0x1.884f3e65f068ep+156, 0x1.2c61591e82878p+46, 0)
    rlkd(5, 0x1.36d7fdcdaadf0p+613, 0x1.bf58e7ec99be5p+909, -0x1.b6d0b39f30ecfp+319)
    rlkd(5, 0.5, 1e12, 0)
  }))
  # The limit only has to exclude a search that does not end, also on a loaded machine
  expect_lt(t, 20)
})

test_that("truncated laws with beta far below -2^53 are normalized", {
  expect_lt(rel_error(dlkd(0, 5, 1e16, -1e16, log = TRUE, truncate = TRUE), -0x1.4bd665558f7f1p-46), 1e-13)
  expect_lt(rel_error(dlkd(c(0, 3), 5, 2, -1e50, log = TRUE, truncate = TRUE),
                      c(-0x1.b623d9a5b3b57p-11, -0x1.cb35ae19cdf6fp+5)), 1e-13)
  expect_lt(rel_error(plkd(3, 5, 0.9 * (1 + 1e16), -1e16, lower.tail = FALSE, truncate = TRUE),
                      0x1.4c6187f5b09e0p-46), 1e-13)
  set.seed(1)
  expect_identical(rlkd(3, 5, 0.9 * (1 + 1e16), -1e16, truncate = TRUE), c(0L, 0L, 0L))
  # The mean of the truncated law stays positive and d, p agree at 0
  for (b in -10^c(20, 100, 300)) {
    up <- plkd(0, 5, 0.5 * (1 - b), b, lower.tail = FALSE, truncate = TRUE)
    expect_gt(up, 0)
    expect_lt(rel_error(-dlkd(0, 5, 0.5 * (1 - b), b, log = TRUE, truncate = TRUE), -log1p(-up)), 1e-12)
  }
})

test_that("QBD-II and QPD-II keep their digits at the boundary of the parameter space", {
  expect_lt(rel_error(dqbd2(32, 32, 0x1.34058e09c4396p-8, -0x1.34058e09c434fp-13, log = TRUE), -0x1.2294c9d85e4e9p+10), 2e-15)
  expect_lt(rel_error(dqbd2(4, 4, 0.4, -0.09999999, log = TRUE), -0x1.93e552355f331p+5), 2e-15)
  expect_lt(rel_error(dqpd2(40, 40, 0x1.ffe118a410540p-5, 0x1.f553bb4d3918dp+0, -0x1.014bbf5813d70p+1, log = TRUE),
                      -0x1.031e097d68d3dp+5), 2e-15)
})

test_that("QPD-II with a nonpositive first term p + y s or 1 + n s is accurate", {
  # y, size, prob, s, r and the exact log-probability; p + y s <= 0 or 1 + size s <= 0 with r >= 0
  x <- matrix(c(
    0, 40, 0x1.f6e20e595aaf5p-1, -0x1.d2dad25c9d8cdp-12, 0x1.5e7bc8e01bfd4p-19, -0x1.94e6de46c2dffp+8,
    0, 55, 0x1.18a2e8ad90f73p-1, -0x1.eccd7877f9756p-5, 0x1.6da94db605654p+1, -0x1.54469e7fe4909p+4,
    37, 37, 0x1.bef182cdb8400p-2, -0x1.bfb4233fe1643p-5, 0x1.95ebe80e6fc8dp+0, -0x1.d276c6231ddb4p+4,
    0, 60, 0x1.a243858143425p-1, -0x1.91f499d79637ep-9, 0x1.e3663f2bb0ccep-11, -0x1.eb8734d914f9ep+7,
    7, 40, 0x1.8ea95cfb91ca4p-1, -0x1.383f0659f3732p-6, 0x1.14f824f37b35ep-1, -0x1.93c2a99ebbfa5p+2,
    28, 36, 0x1.72f7c72f0d7bbp-2, -0x1.3de838dbe50a7p-3, 0x1.58be326cad4d0p+2, -0x1.06033da21d4e9p+2,
    15, 15, 0x1.a6085ec5c02eep-2, -0x1.c29a0fbb0a967p-6, 0x1.a0400855501fbp-12, -0x1.78cafeb5af97fp+6,
    54, 54, 0x1.058170df9a2dfp-4, -0x1.218ab799260e0p-9, 0x1.c63152789393bp-5, -0x1.c66d8d95c9d01p+5,
    21, 21, 0x1.4510c22839211p-7, -0x1.ba8ba9063eebdp-10, 0x1.a24eecc41626ap-6, -0x1.23a8946cfec61p+6,
    15, 23, 0x1.32bcaa82c3a84p-9, -0x1.4bec55d29bd2bp-11, 0x1.907490be0f626p-7, -0x1.10296abf649fdp+5
  ), ncol = 6, byrow = TRUE)
  v <- dqpd2(x[, 1], x[, 2], x[, 3], x[, 4], x[, 5], log = TRUE)
  expect_lt(max(abs(v - x[, 6]) / (1 + abs(x[, 6]))), 2e-15)
  # The error does not grow with size
  v <- dqpd2(3000, 3000, 0x1.10c13fd940c76p-1, -0x1.7fe171acf212bp-5, 0x1.632b72c87c6f4p+8, log = TRUE)
  expect_lt(abs(v + 0x1.48d90f3616d03p-1), 2e-15)
  expect_true(all(x[, 3] + x[, 1] * x[, 4] <= 0 | 1 - x[, 3] + (x[, 2] - x[, 1]) * x[, 4] <= 0 |
                    1 + x[, 2] * x[, 4] <= 0))
})

test_that("log-probabilities near 0 of truncated laws keep their relative accuracy", {
  expect_lt(rel_error(dlkd(0, 1e-10, 0.9, 0, log = TRUE, truncate = TRUE), -0x1.e95ccae9442b8p-34), 1e-14)
  for (mu in 10^-c(5, 10, 20, 100, 300)) for (phi in c(0.9, 0.3, 1e-3)) {
    d <- dlkd(0, mu, phi, 0, log = TRUE, truncate = TRUE)
    expect_lt(rel_error(d, plkd(0, mu, phi, 0, log.p = TRUE, truncate = TRUE)), 1e-14)
    up <- plkd(0, mu, phi, 0, lower.tail = FALSE, truncate = TRUE)
    if (up < 0.5) expect_lt(rel_error(d, log1p(-up)), 1e-14)
  }
  # phi -> 0: the law concentrates at the count nearest the mean
  for (phi in 10^-(4:8)) {
    p <- dlkd(0:12, 5.3, phi, 0.2, truncate = TRUE)
    expect_lt(max(abs(diff(c(0, plkd(0:12, 5.3, phi, 0.2, truncate = TRUE))) - p)), 1e-14)
    expect_equal(sum(p), 1, tolerance = 1e-14)
  }
})

test_that("the truncated variance keeps its relative accuracy when it is tiny", {
  # P(Y = 1) = q and P(Y = 0) = 1 - q to first order as mu -> 0
  for (mu in 10^-c(20, 40, 200)) {
    m <- lagrangedist:::lkd_law_test_cpp(0, mu, 0.4, 0)
    q <- plkd(0, mu, 0.4, 0, lower.tail = FALSE, truncate = TRUE)
    expect_lt(rel_error(m$var, m$mean), 1e-12)
    expect_gt(m$var, 0)
    expect_gte(m$mean, q * (1 - 1e-14))
  }
})

test_that("quantiles of sizes above the table limit agree with the distribution function", {
  skip_on_cran()
  n <- 1000001
  p <- c(0.1, 0.5, 0.9)
  q <- qqpd2(p, n, 0.3, 1e-7, 1e-7)
  expect_true(all(pqpd2(q, n, 0.3, 1e-7, 1e-7) >= p & pqpd2(q - 1, n, 0.3, 1e-7, 1e-7) < p))
})

test_that("the mass function is accurate where mu w or mu W overflows and above 1e60", {
  # phi < phi_min without truncation is announced by a warning
  d <- function(...) suppressWarnings(dlkd(..., log = TRUE))
  expect_lt(rel_error(d(1, 0x1.1753adbb2ed7bp+511, 0x1.f9b6ffca64a87p-417, -0x1.3f1e32c8844c5p+700),
                      -0x1.dd54d30a6fc47p+377), 1e-14)
  expect_identical(exp(d(1, 0x1.1753adbb2ed7bp+511, 0x1.f9b6ffca64a87p-417, -0x1.3f1e32c8844c5p+700)), 0)
  m <- 0x1.abe54b58bec78p+591
  expect_lt(rel_error(d(m, m, 0x1.21384df88f9dep-408, -0x1.b806199157888p-1), -0x1.02a39887a55d3p+6), 1e-13)
  expect_lt(rel_error(d(1e70, 1e70, 1e-30, 0), -0x1.77c3df1c43d56p+5), 1e-14)
  expect_lt(rel_error(d(2, 1e200, 1e-80, -3), -0x1.1bdb0f1f2935ap+797), 1e-14)
  # A(3) = 3 - w (3 - mu) is above the double range, and log P(3) below it
  expect_identical(d(3, 0x1.23805a58ce068p+1016, 0x1.90cbaec122f7ap-896, -0x1.c99fb349133a0p-2), -Inf)
  # mu w = 1e60: the value does not jump where the scaled products start
  mu <- 1e60 * (1 + (-3:3) * 2^-52)
  expect_lt(diff(range(d(mu, mu, 1e-20, 0))), 1e-12)
})

test_that("a truncated law whose standard deviation is below the spacing of doubles gives NaN", {
  m <- 0x1.11b0ec57e649ap+166
  phi <- 0x1.c06a5ec5433c6p+48
  beta <- -0x1.bae6b67a75622p+157
  expect_lt(rel_error(suppressWarnings(dlkd(m, m, phi, beta, log = TRUE)), -0x1.2d99396451937p+6), 1e-14)
  expect_warning(v <- dlkd(m, m, phi, beta, log = TRUE, truncate = TRUE), "NaN")
  expect_true(is.nan(v))
  expect_gte(lagrangedist:::lkd_law_test_cpp(m, m, phi, beta)$support.end, m)
})

test_that("the support end is exact up to 2^53", {
  end <- function(mu, phi, beta) lagrangedist:::lkd_law_test_cpp(1, mu, phi, beta)$support.end
  expect_identical(end(2^-516, 1, 2^-567), 2^52 + 1)
  # beta = 0, phi = (1 - e)^2: m belongs to the support iff m < mu / e
  e <- 2^-20
  mu <- 2^32 + 2^-20 * c(1, 3, 1001)
  expect_identical(vapply(mu, end, 0, phi = (1 - e)^2, beta = 0), mu * 2^20 - 1)
})

test_that("sums over counts above and just below 2^53 are accurate", {
  # mu, phi, beta, count, log P, log F, log(1 - F): sums of all probabilities with 100 digits or more
  x <- matrix(c(
    0x1.dbf521bd5a3bep+68, 0x1.0f026496871d4p-40, -0x1.50c5576137a64p+78, 0x1.dbf521bd5a3bdp+68,
    -0x1.0e3e36436aa03p+4, -0x1.59e3f201c90e6p+2, -0x1.2752acc32d6dep-8,
    0x1.3a13dfbddb117p+59, 0x1.25f08c8be450cp-34, -0x1.0b140e6fc225cp+59, 0x1.3a13dfbddb01cp+59,
    -0x1.ff675d2c2e966p+3, -0x1.f4da108cc3824p+2, -0x1.a2c663a2f32bap-12,
    0x1.c538f66cbfd61p+56, 0x1.308e34a2e16cdp-44, 0, 0x1.c538f66cbfd53p+56,
    -0x1.0b77a35ad85b1p+3, -0x1.348df315d9ec3p+2, -0x1.09182c528e554p-7,
    0x1.ffffffffffe70p+52, 0x1.20000000000e1p-44, 0, 0x1.fffffffffffc4p+52,
    -0x1.a1c6e2c45913ep+6, -0x1.8a42d6e63a031p-151, -0x1.a0eefd5b0cc5ap+6,
    0x1.ffffffffff254p+52, 0x1.5f90000000963p-37, -0x1.ff973cafa8000p+51, 0x1.ffffffffff1f0p+52,
    -0x1.b46f41f826cb8p+2, -0x1.19bbbbbca1902p+0, -0x1.9e3872356d7d8p-2,
    0x1.ffffffffffed4p+52, 0x1.20000000000a9p-44, -0x1.8000000000000p+0, 0x1.000000000000ap+53,
    -0x1.73f18d3ad3157p+6, -0x1.3434b0e9f6028p-134, -0x1.72c8d6c786ba2p+6,
    0x1.fffffffffd120p+52, 0x1.e848000002cb4p-34, 0x1.999999999999ap-2, 0x1.0000000000001p+53,
    -0x1.3f671e69a7c92p+6, -0x1.1e61c2f9c91a2p-109, -0x1.2dc379b486461p+6,
    0x1.fffffffffd120p+52, 0x1.e848000002cb4p-34, -0x1.2309ce5400000p+43, 0x1.ffffffffffffep+52,
    -0x1.6ec172b5ab1afp+6, -0x1.a8d197596e976p-127, -0x1.5e17c38947095p+6,
    0x1.ffffffffff704p+52, 0x1.388000000057cp-38, -0x1.2309ce5400000p+43, 0x1.000000000000ap+53,
    -0x1.507f2f4bc5c0fp+6, -0x1.4496012e75bfcp-118, -0x1.46374a4c643c0p+6
  ), ncol = 7, byrow = TRUE)
  for (i in seq_len(nrow(x))) {
    f <- function(fun, ...) fun(x[i, 4], x[i, 1], x[i, 2], x[i, 3], truncate = TRUE, ...)
    v <- c(f(dlkd, log = TRUE), f(plkd, log.p = TRUE), f(plkd, lower.tail = FALSE, log.p = TRUE))
    expect_lt(max(abs(v - x[i, 5:7]) / (1 + abs(x[i, 5:7]))), 1e-14)
  }
  # Mean and variance at 1.2e23 with a standard deviation of 33 counts
  m <- lagrangedist:::lkd_law_test_cpp(1, 0x1.9e4592ad18bfep+76, 0x1.4ba6202005b4fp-67, -0x1.79e08d42e65b3p+31)
  expect_lt(rel_error(c(m$mean, m$var), c(0x1.9e4592ad18bfep+76, 0x1.0c5864dfb7c12p+10)), 1e-14)
})

test_that("both tails keep their digits when the mean is 9e220", {
  f <- function(...) plkd(0x1.f409eb8f5c167p+733, 0x1.f409eb8f5c15dp+733, 0x1.b923edec3e276p+633, -0x1.96a522a1aa920p+633, log.p = TRUE, ...)
  # The same sums with 700 digits; the standard deviation is 7.3 spacings of doubles
  expect_lt(rel_error(c(f(), f(lower.tail = FALSE)), c(-0x1.728b79812c95bp-4, -0x1.394dafb3df190p+1)), 1e-13)
})

test_that("quantiles reach p when the end of the support is between two doubles", {
  # The last count is 3386 above the mean, and consecutive doubles are 16384 apart
  m <- 0x1.eec473330505dp+66
  up <- 0x1.eec473330505ep+66
  f <- function(fun, ...) fun(..., m, 0x1.2d51b4348ff02p-46, -0x1.2791e834bedf9p+68, truncate = TRUE)
  expect_identical(f(qlkd, c(0.3, 1 - 1e-6, 1)), c(m, up, up))
  expect_identical(f(qlkd, c(0.7, 1e-6, 0), lower.tail = FALSE), c(m, up, up))
  expect_identical(f(plkd, up), 1)
  expect_equal(f(plkd, m), 0.35281, tolerance = 1e-4)
})

test_that("a law above 2^105 whose sum is not resolved gives NaN with a warning", {
  m <- 0x1.11b0ec57e649ap+166
  phi <- 0x1.c06a5ec5433c6p+48
  beta <- -0x1.bae6b67a75622p+157
  f <- function(fun, q, ...) fun(q, m, phi, beta, truncate = TRUE, ...)
  expect_warning(p <- f(plkd, m), "NaN")
  expect_warning(q <- f(qlkd, 0.5), "NaN")
  expect_warning(r <- f(rlkd, 1), "NA")
  expect_true(is.nan(p) && is.nan(q) && is.na(r))
  expect_true(is.nan(lagrangedist:::lkd_deriv_test_cpp(5L, m, phi, beta, truncate = TRUE)$ll))
})

test_that("a support that ends above 2^53 does not matter when the mass is below it", {
  # Two counts, their log-probabilities and log upper tails, mean and variance
  check <- function(mu, phi, beta, y, lp, up, m, v) {
    law <- lagrangedist:::lkd_law_test_cpp(1, mu, phi, beta)
    expect_gt(law$support.end, 2^53)
    expect_lt(rel_error(dlkd(y, mu, phi, beta, log = TRUE, truncate = TRUE), lp), 1e-14)
    expect_lt(rel_error(plkd(y, mu, phi, beta, lower.tail = FALSE, log.p = TRUE, truncate = TRUE), up), 1e-14)
    expect_lt(rel_error(c(law$mean, law$var), c(m, v)), 1e-14)
  }
  check(5, 1 - 2^-52, 0, c(3, 40), c(-0x1.f6a4612617868p+0, -0x1.978b842f766c8p+5),
        c(-0x1.3b4f640a49782p-2, -0x1.a75e0dd4c19f3p+5), 5, 5)
  check(20, 2 * (1 - 2^-52), 0.5, c(7, 300), c(-0x1.545f510b6ab6ep+2, -0x1.304f65f70491dp+7),
        c(-0x1.3b62cdf215e95p-7, -0x1.300eea8aebf21p+7), 20, 40)
})

test_that("the score of a long truncated support can be interrupted", {
  skip_on_cran()
  # At beta = 0 about 1e6 counts are added one by one, which takes some tenths of a second
  r <- tryCatch({
    setTimeLimit(elapsed = 0.01, transient = TRUE)
    lagrangedist:::lkd_deriv_test_cpp(1000000000L, 2e9, 1 - 1e-6, 0, truncate = TRUE)
    "completed"
  }, interrupt = function(e) "stopped", error = function(e) "stopped")
  setTimeLimit()
  expect_identical(r, "stopped")
})

test_that("the score of a truncated law is accurate where 8e6 counts have some mass", {
  skip_on_cran()
  s <- lagrangedist:::lkd_deriv_test_cpp(5L, 1e3, 1e5 * (1 - 1e-6), 1 - 1e-5, truncate = TRUE)
  expect_true(s$valid)
  expect_lt(rel_error(s$ll, -6.3090153019815), 1e-12)
})

test_that("the QPD-II parameter space is decided without rounding error", {
  # Columns size, prob, s, r and membership, from rational arithmetic
  x <- matrix(c(
    20, 0x1.bc378678e4870p-5, -0x1.c22b6f91806bbp-7, 0x1.c3a869d7a764ep-3, 1,
    144, 0x1.647d2c7bbb0cbp-21, -0x1.37235f8c5da87p-10, 0x1.5e07725e9e3e9p-3, 1,
    3, 0x1.ecea23c52718bp-1, 0x1.543b87c0c8ec7p-3, -0x1.1242820b6f98ap-2, 1,
    4, 0x1.d7a407fae5311p-2, -0x1.592815796eb9ep-4, -0x1.514a86ae913ddp-5, 1,
    136, 0x1.d2c7e262a14cdp-8, 0x1.b8a307028dc41p-3, -0x1.bc024435e9fe7p-3, 1,
    3, 0x1.fffffe8bfe4c7p-1, -0x1.8d8bbfd494f8ep-27, -0x1.27638ec241156p-28, 0,
    125, 0x1.8cca3a59c9227p-10, 0x1.00dc50acf5ec8p-3, -0x1.02f50201e094cp-3, 0,
    3, 0x1.921eaf40b87a1p-3, -0x1.3d5b10b2d1e17p-4, 0x1.27a7a72e09605p-5, 0,
    3, 0x1.78c48db2ce4b5p-1, -0x1.0ed90fafba5ffp-4, -0x1.0d50635a5e85bp-5, 0
  ), ncol = 5, byrow = TRUE)
  d <- suppressWarnings(dqpd2(0, x[, 1], x[, 2], x[, 3], x[, 4], log = TRUE))
  expect_identical(is.finite(d), x[, 5] == 1)
})

test_that("QPD-II laws with size * s above the largest double give NaN or NA with a warning", {
  f <- function(fun, x, ...) fun(x, 5, 0.25, 0x1.ade5b7c1b4f2dp+1021, 2^259, ...)
  expect_warning(d <- f(dqpd2, 0), "NaNs produced")
  expect_warning(p <- f(pqpd2, 0), "NaNs produced")
  expect_warning(u <- f(pqpd2, 0, lower.tail = FALSE), "NaNs produced")
  expect_warning(r <- f(rqpd2, 3), "NAs produced")
  expect_warning(a <- f(rqpd2, 3, method = "alias"), "NAs produced")
  expect_identical(c(d, p, u), rep(NaN, 3))
  expect_identical(c(r, a), rep(NA_integer_, 6))
})

test_that("QPD-II log-probabilities are accurate for s and r up to the end of the double range", {
  # References: product of the exact factors with 320 bits
  y <- c(48, 5, 3, 3, 3, 8)
  size <- c(58, 10, 8, 8, 8, 8)
  prob <- c(0x1.e058bc0cp-1, 0.3, 0.25, 0.25, 0.25, 1e-120)
  s <- c(1e200, 1e155, 1e300, 0, 1e200, 0)
  r <- c(0, 0, 1e299, 1e200, -1e199, 1e200)
  ref <- c(-0x1.d3763ef233b88p+8, -0x1.68c7987e457f6p+8, -0x1.5b325569d2e68p+9, -0x1.ced1d18c2bf9cp+8,
           -0x1.d008d2168fad6p+8, -0x1.144f69ff9ffc4p+8)
  expect_equal(dqpd2(y, size, prob, s, r, log = TRUE), ref, tolerance = 1e-14)
  expect_equal(dqbd2(48, 58, 0x1.e058bc0cp-1, 1e200), exp(ref[1]), tolerance = 1e-12)
  # size * s is 1.05 * 2^1023
  s <- 0x1.ade5b7c1b4f2dp+1020
  expect_equal(dqpd2(0:5, 5, 0.25, s, 2^259, log = TRUE), tolerance = 1e-14,
               c(-0x1.269621134db93p-2, -0x1.62ef9a6d51bc3p+9, -0x1.63393ff5968fap+9, -0x1.63393ff5968fap+9,
                 -0x1.62ef9a6d51bc3p+9, -0x1.62e42fefa39efp+0))
  expect_equal(pqpd2(0:5, 5, 0.25, s, 2^259), c(rep(0.75, 5), 1), tolerance = 1e-14)
})

test_that("QPD-II tails and quantiles are accurate for a tiny prob and a large r", {
  # The law is close to prob at size and 1 - prob at 0
  p <- 0x1.71151132523dbp-801
  r <- 0x1.80cbf40ec8b42p+304
  expect_equal(pqpd2(0:1, 2, p, 0, r, lower.tail = FALSE, log.p = TRUE), rep(-0x1.156c2a947522cp+9, 2), tolerance = 1e-14)
  p <- 0x1.1191358ca673cp-412
  r <- 0x1.00d0df4a86979p+662
  expect_equal(pqpd2(0:8, 9, p, 0, r), rep(1, 9))
  expect_equal(qqpd2(0.5, 9, p, 0, r), 0)
})

test_that("QPD-II log-probabilities are accurate for a prob down to the smallest double", {
  expect_equal(dqpd2(5, 10, c(2^-1022, 1e-310), 0, 0, log = TRUE), c(-0x1.ba0e7c3851b34p+11, -0x1.bd6f4764ca976p+11), tolerance = 1e-15)
  expect_equal(dqpd2(500, 1000, 1e-306, 0, 0, log = TRUE), -0x1.575d83536b633p+18, tolerance = 1e-15)
  expect_equal(pqpd2(499, 1000, 1e-306, 0, 0), 1)
  # References: product of the exact factors with 320 bits
  u <- 2^-1074
  v <- dqpd2(c(2, 3, 144), c(4, 6, 144), c(u, 1e-310, 13939 * u), c(0, 1e-5, -523 * u), c(2^-1070, 0, 793103 * u), log = TRUE)
  expect_equal(v, c(-0x1.731054b8de9fcp+10, -0x1.6dd137b7fb45cp+9, -0x1.98e5b4371d3b0p+16), tolerance = 1e-15)
})

test_that("the warning of the QPD-II functions names invalid and too large parameters", {
  for (f in list(dqpd2, pqpd2)) {
    expect_warning(f(1, 2, 0.3, 8e307, 8e307), "beyond the range of double precision")
    expect_warning(v <- f(5, 10, 0.3, 1e308, 0), "invalid or beyond the range of double precision")
    expect_true(is.nan(v))
  }
})

test_that("the regime is decided by phi < phi_min(beta) where b underflows", {
  tiny <- 2^-1074
  phi <- c(1, 1, 1 + 2^-52, 1 - 2^-53, 2^540, 2^1000 * (1 - 2^-40), 2^1022 * (1 - 2^-53), 2^540)
  beta <- c(tiny, -tiny, tiny, tiny, -2^540, -2^1000, -2^1022, -2^540 * (1 - 2^-53))
  expect_identical(lkd_is_truncated(phi, beta), c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE))
  # Zero of the last factor at 2 mu / |beta| to first order
  expect_equal(lkd_support_end(2^-100, 1, c(tiny, -tiny)) / 2^975, c(1, 1), tolerance = 1e-15)
  expect_equal(qlkd(1, 2^-100, 1, tiny, truncate = TRUE) / 2^975, 1, tolerance = 1e-15)
  # The end is above the largest double
  expect_warning(v <- lkd_support_end(1, phi[5:7], beta[5:7]), "NaNs produced")
  expect_true(all(is.nan(v)))
  expect_equal(dlkd(0:5, 3, 1, tiny, truncate = TRUE), dpois(0:5, 3), tolerance = 1e-14)
})

test_that("QPD-II log-probabilities are accurate where the first factors or size * s + r are close to 0", {
  # References: product of the exact factors with 320 bits
  prob <- c(0x1.53ff94408f69cp-2, 0x1.f7ebc814bce82p-2, 0x1.7e27d282f8146p-1, 0x1.6791b5659ac31p-1)
  s <- c(-0x1.53ff94408f699p-2, 0x1.aee1p+952, -0x1.20a95fbbae06ap+868, -0x1.fc6ac8d37c5d4p+956)
  r <- c(0x1.03fdaf83f4205p+0, -0x1.aee1p+953, 0x1.b0fe0f998509fp+869, 0x1.7d50169e9d45fp+958)
  ref <- c(-0x1.1e335030bba7cp+0, -0x1.6304d385b00eap-1, -0x1.aa1ba5a23a9fcp+0, -0x1.90a5ec3f28d73p+0)
  expect_lt(max(abs(dqpd2(1, c(3, 2, 3, 3), prob, s, r, log = TRUE) - ref)), 3e-15)
})

test_that("QPD-II is a law with mean size * prob where 1 + size * s is 0", {
  # Reference: product of the exact factors; the sum and the mean are exact identities
  expect_equal(dqpd2(6, 12, 0.5, -1 / 12, 0.6, log = TRUE), -0x1.f95d5fc66b2d1p+0, tolerance = 1e-14)
  p <- dqpd2(0:12, 12, 0.5, -1 / 12, 0.6)
  expect_equal(sum(p), 1, tolerance = 1e-14)
  expect_equal(sum(0:12 * p), 6, tolerance = 1e-14)
})

test_that("QPD-II derivatives are accurate next to the boundary of the parameter space", {
  # References: exact factors, sums of reciprocals with 240 bits
  f <- lagrangedist:::qpd2_deriv_test_cpp
  d <- f(2L, 2L, 0x1.5c504b1d9f6cap-32, -0x1.09cdd191a92c2p+4, 0x1.09cdd191c43f8p+5)
  ref <- c(0x1.e434c97107684p+31, 0x1.af9b5137a8ec8p+30, 0x1.af9b5137a8ec8p+29)
  expect_lt(max(abs(d$grad / ref - 1)), 1e-14)
  h <- c(-0x1.2b4feeb5d1e9ap+63, -0x1.6bd62ce7ebd62p+60, -0x1.6bd62ce7ebd62p+59,
         -0x1.6bd62ce7ebd62p+61, -0x1.6bd62ce7ebd62p+60, -0x1.6bd62ce7ebd62p+59)
  expect_lt(max(abs(d$hess[c(1, 4, 7, 5, 8, 9)] / h - 1)), 1e-14)
  # The only denominator is 1 + size * s + r = 1, with terms of order 1e287
  d <- f(1L, 2L, 0x1.f7ebc814bce82p-2, 0x1.aee1p+952, -0x1.aee1p+953)
  expect_true(d$valid)
  expect_equal(d$grad, c(0x1.029778f8742afp-4, -2, -1), tolerance = 1e-13)
})

test_that("QPD-II derivatives are not valid where size * s + size * r exceeds the largest double", {
  f <- lagrangedist:::qpd2_deriv_test_cpp
  # size * r and the sum overflow with size * s finite; the log-probability is NaN there
  expect_false(f(1L, 10L, 0.3, 1.6e307, 1.6e307)$valid)
  expect_false(f(1L, 10L, 0.3, 0, 1e308)$valid)
  expect_true(all(is.nan(f(1L, 10L, 0.3, 1.6e307, 1.6e307)$fisher)))
  # the rounded size * s + size * r equals the largest double: the log-probability is NaN
  expect_false(f(0L, 3L, 0x1.8e0c8b9c60a2fp-390, 0x1.1e5fd17aaaaaap+1022, 0x1.b7ac1ed555555p+1019)$valid)
  expect_true(f(1L, 10L, 0.3, 1e306, 1e306)$valid)
})

test_that("QPD-II derivatives are finite for prob and r below the square root of the smallest double", {
  d <- lagrangedist:::qpd2_deriv_test_cpp(34L, 40L, 300 * 2^-513, 0, 2^-513)
  ref <- c(-0x1.64ee8165b8202p+1014, -0x1.6edc61e262bb5p+1019, -0x1.62828270c59bcp+1018, -0x1.e618513a62106p+1022)
  expect_lt(max(abs(d$hess[c(1, 4, 7, 9)] / ref - 1)), 1e-13)
  # The derivative in s twice is above the largest double
  expect_identical(d$hess[2, 2], -Inf)
})
