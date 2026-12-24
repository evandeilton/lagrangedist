# Reference values with 50 digits or more (mpmath)
law <- function(mu, phi, beta) lagrangedist:::lkd_law_test_cpp(0, mu, phi, beta)

test_that("The log-PMF is accurate for extreme dispersion", {
  expect_equal(dlkd(0, 5, 1e16, 0.3, log = TRUE), -4.9735944676636623e-08, tolerance = 1e-14)
  expect_equal(dlkd(0, 5, 1e25, 0.999999999, log = TRUE), -1.036163279645230628e-15, tolerance = 1e-14)
  expect_equal(dlkd(1e6, 1e-8, 1 / (1 - 1e-14), 1e-14, log = TRUE), -30850182.16229003902, tolerance = 1e-14)
})

test_that("A support tie leaves the point outside the support", {
  mu <- 1.9360180025329272
  expect_equal(dlkd(0:2, mu, 0.001023424, 0, log = TRUE, truncate = TRUE),
               c(-39.707857933856697494, -5.3461311687782364701, -0.0047779526331291109225), tolerance = 1e-13)
  # Exact tie at m = 3: phi = {(3 - 1.5) / 3}^2
  expect_identical(law(1.5, 0.25, 0)$support.end, 2)
  expect_identical(law(1.5, 0.25 * (1 + 2^-52), 0)$support.end, 3)
  # A tiny negative beta enters the comparison only through its sign
  expect_identical(law(1.5, 0.25, -1e-300)$support.end, 2)
})

test_that("Normalizer, mean and variance do not depend on the length of the support", {
  expect_equal(law(0.3, 1e-8, 0)$log.Z, 7007.0063675676502845, tolerance = 1e-13)
  # Finite supports that end beyond 2^31, where the normalizer is 1 to 10 digits and the mean is not mu
  l <- law(5, 594870816.6204987, 1 - 2^-31)
  expect_gt(l$support.end, 2^31)
  expect_equal(l$mean, 5.18148235086365776566, tolerance = 1e-13)
  expect_equal(law(5, 3895661946.4852605, 1 - 2^-34)$mean, 5.27708699115849740452, tolerance = 1e-13)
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
    b <- dlkd(0, 1.4861366123711413e-306, 1, 2.8211148377535204e-321, log = TRUE, truncate = TRUE)
  })
  expect_lt(rel_error(a, -2^-1019), 1e-10)
  expect_lt(rel_error(b, -1.4861366123711413e-306), 1e-10)
  expect_lt(t, 1)
})

test_that("calls with extreme parameters return quickly", {
  skip_on_cran() # wall time depends on the machine
  t <- seconds(suppressWarnings({
    qzilkd(0.7, 2.15e187, 1.6e265, 0, 0.3)
    qlkd(0.38, 3.9879514232743148e150, 5.0401148534784681e297, 3.2647927791188144e-58, lower.tail = FALSE)
    qlkd(6.8e-58, 1621.8877516636967, 762629702183.67151, 1 - 7 * 2^-53, lower.tail = FALSE, truncate = TRUE)
    plkd(1e47, 1.3998072354271469e47, 82567898833057.875, 0)
    rlkd(5, 4.1275226913037426e184, 7.5625960395242158e273, -1.8306712217547996e96)
    rlkd(5, 0.5, 1e12, 0)
  }))
  # The limit only has to exclude a search that does not end, also on a loaded machine
  expect_lt(t, 20)
})

test_that("truncated laws with beta far below -2^53 are normalized", {
  expect_lt(rel_error(dlkd(0, 5, 1e16, -1e16, log = TRUE, truncate = TRUE), -1.8420680743952448e-14), 1e-13)
  expect_lt(rel_error(dlkd(c(0, 3), 5, 2, -1e50, log = TRUE, truncate = TRUE),
                      c(-8.3568580586211140e-04, -57.401210977170986)), 1e-13)
  expect_lt(rel_error(plkd(3, 5, 0.9 * (1 + 1e16), -1e16, lower.tail = FALSE, truncate = TRUE),
                      1.84508508932914214e-14), 1e-13)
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
  expect_lt(rel_error(dqbd2(32, 32, 0.004700038125307856, -0.00014687619141586858, log = TRUE), -1162.32481965264955), 2e-15)
  expect_lt(rel_error(dqbd2(4, 4, 0.4, -0.09999999, log = TRUE), -50.4869732064893321), 2e-15)
  expect_lt(rel_error(dqpd2(40, 40, 0.06248526394530041, 1.9583088935406494, -2.010124128347961, log = TRUE),
                      -32.3896665380111519), 2e-15)
})

test_that("QPD-II with a nonpositive first term p + y s or 1 + n s is accurate", {
  # y, size, prob, s, r and the exact log-probability; p + y s <= 0 or 1 + size s <= 0 with r >= 0
  x <- matrix(c(
    0, 40, 0.98219342079877825, -0.00044522740589715283, 2.611305816961599e-06, -404.901829168869809,
    0, 55, 0.54811789625862983, -0.060156569757778541, 2.8567292345785891, -21.2672410007299153,
    37, 37, 0.43646816616643491, -0.054651326033348123, 1.5856308970685717, -29.1539975520842771,
    0, 60, 0.8169213981906337, -0.0030666768832756089, 0.00092201118737769163, -245.764075073061514,
    7, 40, 0.77863588877598433, -0.019057995035658588, 0.54095569107230879, -6.30875626088519435,
    28, 36, 0.36227332329451273, -0.15522808476510372, 5.3866087018297577, -4.09394779998294987,
    15, 15, 0.4121413047978838, -0.027502551423972756, 0.00039696705546890505, -94.1982372654365358,
    54, 54, 0.063844147598171017, -0.0022090291136685897, 0.055443440509963492, -56.8034927084172563,
    21, 21, 0.0099202106507130534, -0.0016881772913270165, 0.02553151246715616, -72.9146286993505051,
    15, 23, 0.00234021741324081, -0.00063309323225083558, 0.012220926928530561, -34.0202231361945252
  ), ncol = 6, byrow = TRUE)
  v <- dqpd2(x[, 1], x[, 2], x[, 3], x[, 4], x[, 5], log = TRUE)
  expect_lt(max(abs(v - x[, 6]) / (1 + abs(x[, 6]))), 2e-15)
  # The error does not grow with size
  v <- dqpd2(3000, 3000, 0x1.10c13fd940c76p-1, -0x1.7fe171acf212bp-5, 0x1.632b72c87c6f4p+8, log = TRUE)
  expect_lt(abs(v + 0.6422810319449187), 2e-15)
  expect_true(all(x[, 3] + x[, 1] * x[, 4] <= 0 | 1 - x[, 3] + (x[, 2] - x[, 1]) * x[, 4] <= 0 |
                    1 + x[, 2] * x[, 4] <= 0))
})

test_that("log-probabilities near 0 of truncated laws keep their relative accuracy", {
  expect_lt(rel_error(dlkd(0, 1e-10, 0.9, 0, log = TRUE, truncate = TRUE), -1.11268143695984893e-10), 1e-14)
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
  expect_lt(rel_error(d(1, 7.314767613882413e153, 5.836567886924071e-126, -6.55704629219858e210),
                      -5.73968891062936043e113), 1e-14)
  expect_identical(exp(d(1, 7.314767613882413e153, 5.836567886924071e-126, -6.55704629219858e210)), 0)
  m <- 1.3546446151382535e178
  expect_lt(rel_error(d(m, m, 1.7090313724649806e-123, -0.8594215383452743), -64.6597615427665852), 1e-13)
  expect_lt(rel_error(d(1e70, 1e70, 1e-30, 0), -46.9706403930855865), 1e-14)
  expect_lt(rel_error(d(2, 1e200, 1e-80, -3), -9.24196240746593736e239), 1e-14)
  # A(3) = 3 - w (3 - mu) is above the double range, and log P(3) below it
  expect_identical(d(3, 7.996063645686422e305, 2.9635134533579895e-270, -0.44689827092661893), -Inf)
  # mu w = 1e60: the value does not jump where the scaled products start
  mu <- 1e60 * (1 + (-3:3) * 2^-52)
  expect_lt(diff(range(d(mu, mu, 1e-20, 0))), 1e-12)
})

test_that("a truncated law whose standard deviation is below the spacing of doubles gives NaN", {
  m <- 0x1.11b0ec57e649ap+166
  phi <- 0x1.c06a5ec5433c6p+48
  beta <- -0x1.bae6b67a75622p+157
  expect_lt(rel_error(suppressWarnings(dlkd(m, m, phi, beta, log = TRUE)), -75.3996329951086092), 1e-14)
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
    -16.8901884683091446, -5.40453767942765317, -0.00450627057869265428,
    0x1.3a13dfbddb117p+59, 0x1.25f08c8be450cp-34, -0x1.0b140e6fc225cp+59, 0x1.3a13dfbddb01cp+59,
    -15.9813676703385674, -7.8258096098561829, -0.0003993749216391441,
    0x1.c538f66cbfd61p+56, 0x1.308e34a2e16cdp-44, 0, 0x1.c538f66cbfd53p+56,
    -8.35835426085654554, -4.82116391309654357, -0.00809003986533932823,
    0x1.ffffffffffe70p+52, 0x1.20000000000e1p-44, 0, 0x1.fffffffffffc4p+52,
    -104.444224422394626, -5.39528771686444322e-46, -104.233388350157298,
    0x1.ffffffffff254p+52, 0x1.5f90000000963p-37, -0x1.ff973cafa8000p+51, 0x1.ffffffffff1f0p+52,
    -6.81929063066052521, -1.10052083354236219, -0.404512199889152324,
    0x1.ffffffffffed4p+52, 0x1.20000000000a9p-44, -0x1.8000000000000p+0, 0x1.000000000000ap+53,
    -92.9858903113684931, -5.52817086152517021e-41, -92.6961318183880678,
    0x1.fffffffffd120p+52, 0x1.e848000002cb4p-34, 0x1.999999999999ap-2, 0x1.0000000000001p+53,
    -79.850701952806304, -1.72359825252911524e-33, -75.4408939558939124,
    0x1.fffffffffd120p+52, 0x1.e848000002cb4p-34, -0x1.2309ce5400000p+43, 0x1.ffffffffffffep+52,
    -91.6889141450580922, -9.75335938240661684e-39, -87.5232068490607418,
    0x1.ffffffffff704p+52, 0x1.388000000057cp-38, -0x1.2309ce5400000p+43, 0x1.000000000000ap+53,
    -84.124203857369352, -3.81548957079439758e-36, -81.5539943634203155
  ), ncol = 7, byrow = TRUE)
  for (i in seq_len(nrow(x))) {
    f <- function(fun, ...) fun(x[i, 4], x[i, 1], x[i, 2], x[i, 3], truncate = TRUE, ...)
    v <- c(f(dlkd, log = TRUE), f(plkd, log.p = TRUE), f(plkd, lower.tail = FALSE, log.p = TRUE))
    expect_lt(max(abs(v - x[i, 5:7]) / (1 + abs(x[i, 5:7]))), 1e-14)
  }
  # Mean and variance at 1.2e23 with a standard deviation of 33 counts
  m <- lagrangedist:::lkd_law_test_cpp(1, 0x1.9e4592ad18bfep+76, 0x1.4ba6202005b4fp-67, -0x1.79e08d42e65b3p+31)
  expect_lt(rel_error(c(m$mean, m$var), c(122271444898764497616896, 1073.38115685410279)), 1e-14)
})

test_that("both tails keep their digits when the mean is 9e220", {
  f <- function(...) plkd(0x1.f409eb8f5c167p+733, 0x1.f409eb8f5c15dp+733, 0x1.b923edec3e276p+633, -0x1.96a522a1aa920p+633, log.p = TRUE, ...)
  # The same sums with 700 digits; the standard deviation is 7.3 spacings of doubles
  expect_lt(rel_error(c(f(), f(lower.tail = FALSE)), c(-0.0904650446198379948, -2.44768329890047909)), 1e-13)
})

test_that("quantiles reach p when the end of the support is between two doubles", {
  # The last count is 3386 above the mean, and consecutive doubles are 16384 apart
  m <- 142606988852545929216
  up <- 142606988852545945600
  f <- function(fun, ...) fun(..., m, 1.6726573235647299e-14, -3.4076895081680083e+20, truncate = TRUE)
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
  check(5, 1 - 2^-52, 0, c(3, 40), c(-1.9634457319257539, -50.9431232173934068),
        c(-0.30792003929888535, -52.9209248181904515), 5, 5)
  check(20, 2 * (1 - 2^-52), 0.5, c(7, 300), c(-5.3183176623814302, -152.155074805553249),
        c(-0.00962481552066600069, -152.029133168508485), 20, 40)
})

test_that("the score of a long truncated support can be interrupted", {
  skip_on_cran()
  # The support has 1.8e8 counts: without interrupts this takes minutes
  t <- seconds(r <- tryCatch({
    setTimeLimit(elapsed = 0.5, transient = TRUE)
    lagrangedist:::lkd_deriv_test_cpp(0L, 1e-3, 9e6, -1e7, truncate = TRUE)
    "completed"
  }, interrupt = function(e) "stopped", error = function(e) "stopped"))
  setTimeLimit()
  expect_identical(r, "stopped")
  expect_lt(t, 3)
})

test_that("the score of a truncated law is summed over 8e6 counts", {
  skip_on_cran()
  s <- lagrangedist:::lkd_deriv_test_cpp(5L, 1e3, 1e5 * (1 - 1e-6), 1 - 1e-5, truncate = TRUE)
  expect_true(s$valid)
  expect_lt(rel_error(s$ll, -6.3090153019815), 1e-12)
})

test_that("the QPD-II parameter space is decided without rounding error", {
  # Columns size, prob, s, r and membership, from rational arithmetic
  x <- matrix(c(
    20, 0.05422569526776122, -0.013738088108769522, 0.22053606690762922, 1,
    144, 6.6401243212007159e-07, -0.001186897951894446, 0.1709126410603681, 1,
    3, 0.96272384435319347, 0.16612917000849434, -0.26783183283614476, 1,
    4, 0.46058666676371823, -0.084266742595828309, -0.041173232126801663, 1,
    136, 0.0071225097368643022, 0.21515470005553719, -0.21680119790585126, 1,
    3, 0.99999995669272657, -1.1570108351576518e-08, -4.2984741896580293e-09, 0,
    125, 0.0015136335482078907, 0.12542021777948364, -0.126443877870836, 0,
    3, 0.19634758869420657, -0.077479424694608987, 0.036090685389620382, 0,
    3, 0.73587458427132069, -0.066124974513193976, -0.032875246094548692, 0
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
  ref <- c(-467.46189798128808, -360.77967061230393, -694.39323160932417, -462.81960369180318,
           -464.03445569045776, -276.31021115928548)
  expect_equal(dqpd2(y, size, prob, s, r, log = TRUE), ref, tolerance = 1e-14)
  expect_equal(dqbd2(48, 58, 0x1.e058bc0cp-1, 1e200), exp(ref[1]), tolerance = 1e-12)
  # size * s is 1.05 * 2^1023
  s <- 0x1.ade5b7c1b4f2dp+1020
  expect_equal(dqpd2(0:5, 5, 0.25, s, 2^259, log = TRUE), tolerance = 1e-14,
               c(-0.28768207245178093, -709.87190023890465, -710.44726438380821, -710.44726438380821,
                 -709.87190023890465, -1.3862943611198906))
  expect_equal(pqpd2(0:5, 5, 0.25, s, 2^259), c(rep(0.75, 5), 1), tolerance = 1e-14)
})

test_that("QPD-II tails and quantiles are accurate for a tiny prob and a large r", {
  # The law is close to prob at size and 1 - prob at 0
  p <- 0x1.71151132523dbp-801
  r <- 0x1.80cbf40ec8b42p+304
  expect_equal(pqpd2(0:1, 2, p, 0, r, lower.tail = FALSE, log.p = TRUE), rep(-554.84504943580164, 2), tolerance = 1e-14)
  p <- 0x1.1191358ca673cp-412
  r <- 0x1.00d0df4a86979p+662
  expect_equal(pqpd2(0:8, 9, p, 0, r), rep(1, 9))
  expect_equal(qqpd2(0.5, 9, p, 0, r), 0)
})

test_that("QPD-II log-probabilities are accurate for a prob down to the smallest double", {
  expect_equal(dqpd2(5, 10, c(2^-1022, 1e-310), 0, 0, log = TRUE), c(-3536.4526635738093, -3563.4774650532590), tolerance = 1e-15)
  expect_equal(dqpd2(500, 1000, 1e-306, 0, 0, log = TRUE), -351606.05196652111, tolerance = 1e-15)
  expect_equal(pqpd2(499, 1000, 1e-306, 0, 0), 1)
  # References: product of the exact factors with 320 bits
  u <- 2^-1074
  v <- dqpd2(c(2, 3, 144), c(4, 6, 144), c(u, 1e-310, 13939 * u), c(0, 1e-5, -523 * u), c(2^-1070, 0, 793103 * u), log = TRUE)
  expect_equal(v, c(-1484.2551710294783, -731.63451289910475, -104677.70396597567), tolerance = 1e-15)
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
  ref <- c(-1.1179704779603118, -0.69339619643144809, -1.6644843598429580, -1.5650317815969544)
  expect_lt(max(abs(dqpd2(1, c(3, 2, 3, 3), prob, s, r, log = TRUE) - ref)), 3e-15)
})

test_that("QPD-II is a law with mean size * prob where 1 + size * s is 0", {
  # Reference: product of the exact factors; the sum and the mean are exact identities
  expect_equal(dqpd2(6, 12, 0.5, -1 / 12, 0.6, log = TRUE), -1.97408102602200966, tolerance = 1e-14)
  p <- dqpd2(0:12, 12, 0.5, -1 / 12, 0.6)
  expect_equal(sum(p), 1, tolerance = 1e-14)
  expect_equal(sum(0:12 * p), 6, tolerance = 1e-14)
})

test_that("QPD-II derivatives are accurate next to the boundary of the parameter space", {
  # References: exact factors, sums of reciprocals with 240 bits
  f <- lagrangedist:::qpd2_deriv_test_cpp
  d <- f(2L, 2L, 0x1.5c504b1d9f6cap-32, -0x1.09cdd191a92c2p+4, 0x1.09cdd191c43f8p+5)
  ref <- c(4061815992.5144671, 1810289741.9149646, 905144870.95748232)
  expect_lt(max(abs(d$grad / ref - 1)), 1e-14)
  h <- c(-10783859802589417050, -1638574478461854135.4, -819287239230927067.68,
         -3277148956923708266.7, -1638574478461854133.4, -819287239230927066.68)
  expect_lt(max(abs(d$hess[c(1, 4, 7, 5, 8, 9)] / h - 1)), 1e-14)
  # The only denominator is 1 + size * s + r = 1, with terms of order 1e287
  d <- f(1L, 2L, 0x1.f7ebc814bce82p-2, 0x1.aee1p+952, -0x1.aee1p+953)
  expect_true(d$valid)
  expect_equal(d$grad, c(0.063132736722091500, -2, -1), tolerance = 1e-13)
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
  ref <- c(-2.4477142269005977e305, -8.0505769644161712e306, -3.8897695242343675e306, -8.5336877481496305e307)
  expect_lt(max(abs(d$hess[c(1, 4, 7, 9)] / ref - 1)), 1e-13)
  # The derivative in s twice is above the largest double
  expect_identical(d$hess[2, 2], -Inf)
})
