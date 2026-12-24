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
  expect_lt(t, 2)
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

test_that("QPD-II with a nonpositive first term p + y s or 1 + n s is evaluated from its factors", {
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
  expect_lt(max(abs(v - x[, 6]) / (1 + abs(x[, 6]))), 1e-13)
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

test_that("tails and moments of truncated laws above 2^53 are accurate", {
  # Direct sums over all counts within 11 standard deviations; sd = 60, 40, 40 spacings of doubles
  x <- list(
    list(0x1.3b2c47bff831ep+55, 0x1.6d8379df15736p-38, 0, 0x1.3b2c47bff826ap+55, -6.60430856985328207, 230400),
    list(0x1.125fbee250669p+53, 0x1.7536940da7da0p-41, 0x1.999999999999ap-2, 0x1.125fbee2505f1p+53,
         -6.58728879186406115, 6400),
    list(0x1.3b2c47bff831ep+55, 0x1.44e6a53813113p-39, -1.5, 0x1.3b2c47bff82a6p+55, -6.60260147230951493, 102400)
  )
  for (v in x) {
    expect_lt(rel_error(plkd(v[[4]], v[[1]], v[[2]], v[[3]], log.p = TRUE, truncate = TRUE), v[[5]]), 1e-9)
    expect_lt(rel_error(lagrangedist:::lkd_law_test_cpp(1, v[[1]], v[[2]], v[[3]])$var, v[[6]]), 1e-9)
  }
})

test_that("the score of a truncated law with too many counts stops with NaN", {
  t <- seconds(a <- lagrangedist:::lkd_deriv_test_cpp(0L, 50, 1e6 * (1 - 1e-9), 1 - 1e-6, truncate = TRUE))
  expect_false(a$valid)
  expect_true(is.nan(a$ll))
  expect_lt(t, 10)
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
