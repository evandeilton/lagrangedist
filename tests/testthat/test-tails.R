# Doubles with 15 or more digits are written in hexadecimal, which R reads exactly on every platform.
# Reference values by direct summation of the mass functions with 60-digit arithmetic (mpmath)

expect_rel <- function(value, ref, tolerance) {
  expect_lt(max(abs(value / ref - 1)), tolerance)
}

check_tails <- function(p, q, log_f, log_s, tolerance = 5e-11) {
  expect_rel(p(q, log.p = TRUE), log_f, tolerance)
  expect_rel(p(q, lower.tail = FALSE, log.p = TRUE), log_s, tolerance)
  expect_rel(p(q), exp(log_f), tolerance)
  expect_rel(p(q, lower.tail = FALSE), exp(log_s), tolerance)
}

test_that("Both tails of the LKD keep relative accuracy down to 1e-294", {
  check_tails(function(...) plkd(..., mu = 3, phi = 2, beta = 0.3),
              c(0, 6, 72, 290, 763, 1235),
              c(-0x1.0e1853e97de67p+1, -0x1.7da36c5844059p-4, -0x1.a60c203920906p-57,
                -0x1.e08d57f33de74p-231, -0x1.f434b113c6defp-605, -0x1.ae8ae305d6309p-977),
              c(-0x1.08a7163238e02p-3, -0x1.35b2c184498d1p+1, -0x1.38135a182f9e8p+5,
                -0x1.3ef97794afdbdp+7, -0x1.a2af27dd00b1cp+8, -0x1.5257abae00334p+9))
  check_tails(function(...) plkd(..., mu = 20, phi = 3, beta = 0.5),
              c(0, 6, 130, 521, 2215),
              c(-0x1.6a35a01546b33p+3, -0x1.0dfceba2ace1bp+2, -0x1.4a2cc4a4f433cp-42,
                -0x1.a2a9aee6f6131p-216, -0x1.a6d5cc08d109dp-975),
              c(-0x1.975622274f6acp-17, -0x1.e5ec677f49225p-7, -0x1.cdb94a001ef30p+4,
                -0x1.2a74afa50d248p+7, -0x1.51a8897f938fcp+9))
})

test_that("Both tails of the truncated LKD keep relative accuracy", {
  check_tails(function(...) plkd(..., mu = 40, phi = 0.5, truncate = TRUE),
              c(0, 7, 17, 41, 65, 89, 133),
              c(-0x1.c48c6001f0ac0p+5, -0x1.115ad63c21654p+5, -0x1.0447bf47d3bcap+4,
                -0x1.d533f8e4bf90ep-2, -0x1.6f42911621e37p-28, -0x1.0c873707a2792p-101,
                -0x1.b845f9e5332f7p-743),
              c(-0x1.4f312c7b08645p-82, -0x1.a10a4857abf05p-50, -0x1.71e2ae29c6833p-24,
                -0x1.0034db19c0797p+0, -0x1.30c1728d9a58cp+4, -0x1.17d720feea3f6p+6,
                -0x1.013baa5f22babp+9))
})

test_that("Both tails of the QPD-II and QBD-II keep relative accuracy", {
  check_tails(function(...) pqpd2(..., size = 60, prob = 0.4, s = 0.03, r = -0.01),
              c(0, 6, 21, 41, 50, 59),
              c(-0x1.5b5f3064f543bp+3, -0x1.234ad8fcadba8p+2, -0x1.c63e834982d8fp-1,
                -0x1.d3a32a264fa75p-6, -0x1.c2446e4bd0494p-11, -0x1.207420d560998p-25),
              c(-0x1.43d0a0ee18c4ap-16, -0x1.5b9a9b27d179fp-7, -0x1.0fb85f00584d9p-1,
                -0x1.c90992718f037p+1, -0x1.c3dd5676bfbcap+2, -0x1.135962b3655ccp+4))
  check_tails(function(...) pqbd2(..., size = 150, prob = 0.5, s = -0.002),
              c(0, 7, 18, 45, 71, 98, 120, 147),
              c(-0x1.76b5ac35df3abp+7, -0x1.222e73f961254p+7, -0x1.86c40d1f2b9dcp+6,
                -0x1.b0869a9c79e27p+4, -0x1.9348f4a914c86p+0, -0x1.274c1b02a7bc1p-26,
                -0x1.da2911da6c6c6p-91, -0x1.fb045e048c0dap-251),
              c(-0x1.a10fc3d8a1e3ap-271, -0x1.99ac071ec9e8dp-210, -0x1.0b0f60758a9cep-141,
                -0x1.ffeffa32e2b0ap-40, -0x1.dad6c374fc899p-3, -0x1.1e1078e5741aap+4,
                -0x1.f3ae21aafa971p+5, -0x1.5a97d8b17dd83p+7))
})

test_that("Log probabilities near zero match the opposite tail of base R", {
  q <- c(12, 25, 40, 60, 90)
  expect_rel(plkd(q, 5, log.p = TRUE), log1p(-ppois(q, 5, lower.tail = FALSE)), 1e-11)
  expect_rel(pzilkd(q, 5, pi = 0.25, log.p = TRUE), log1p(-0.75 * ppois(q, 5, lower.tail = FALSE)), 1e-11)
  expect_rel(plkd(c(3, 20), 100, lower.tail = FALSE, log.p = TRUE), -ppois(c(3, 20), 100), 1e-11)
  expect_rel(dzilkd(0, 1e-12, pi = 0.25, log = TRUE), -0.75e-12, 1e-11)
  # Heavy tail: P(Y = 0) near 1 and q below the mean
  for (phi in c(1e4, 1e8)) {
    lp <- 3 * sqrt(0.7 / phi) * log(0.7) / 0.3
    expect_rel(plkd(0, 3, phi, 0.3, log.p = TRUE), lp, 1e-11)
    expect_rel(plkd(0, 3, phi, 0.3, lower.tail = FALSE), -expm1(lp), 1e-11)
  }
  # q beyond the mean, where the direct sum would need about 1e10 terms (reference from mpmath)
  expect_rel(plkd(5, 3, 1e8, 0.3, lower.tail = FALSE), 0x1.a926c0e6e11e9p-14, 1e-11)
})

test_that("Quantiles invert log probabilities in both deep tails", {
  x <- c(0, 2, 8, 15, 40, 90)
  for (lower in c(TRUE, FALSE)) {
    lp <- plkd(x, 3, 2, 0.3, lower.tail = lower, log.p = TRUE)
    expect_identical(qlkd(lp, 3, 2, 0.3, lower.tail = lower, log.p = TRUE), x)
    lp <- pzilkd(x, 3, 2, 0.3, 0.2, lower.tail = lower, log.p = TRUE)
    expect_identical(qzilkd(lp, 3, 2, 0.3, 0.2, lower.tail = lower, log.p = TRUE), x)
    lp <- pqpd2(x, 100, 0.2, 0.001, 0.002, lower.tail = lower, log.p = TRUE)
    expect_identical(qqpd2(lp, 100, 0.2, 0.001, 0.002, lower.tail = lower, log.p = TRUE), x)
  }
  # Log probabilities below the range of exp()
  lp <- ppois(500, 2000, log.p = TRUE)
  expect_lt(lp, -745)
  expect_identical(qzilkd(lp, 2000, pi = 0, log.p = TRUE), qpois(lp, 2000, log.p = TRUE))
})
