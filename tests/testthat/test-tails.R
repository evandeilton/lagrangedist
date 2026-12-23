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
              c(-2.110117424974123564923, -0.09317343065436158650312, -1.143961679632672791927e-17,
                -5.439657261148018568130e-70, -1.471503856311103064119e-182, -1.316649947259571939522e-294),
              c(-0.1292249425961103375153, -2.4195176979002115436077, -39.009449185326788355296,
                -159.4872404541655860804491, -418.6842020155616213124131, -676.6849267483690035941061))
  check_tails(function(...) plkd(..., mu = 20, phi = 3, beta = 0.5),
              c(0, 6, 130, 521, 2215),
              c(-11.31904606013777028094, -4.21856203924428536548, -2.932541991948374121610e-13,
                -1.552906725723529532788e-65, -5.172319447289797309032e-294),
              c(-1.213957246070802177172e-5, -0.01482920697760287942926, -28.85773658797478326384,
                -149.2279025629561696548, -675.3166961164966428655))
})

test_that("Both tails of the truncated LKD keep relative accuracy", {
  check_tails(function(...) plkd(..., mu = 40, phi = 0.5, truncate = TRUE),
              c(0, 7, 17, 41, 65, 89, 133),
              c(-56.56854249492380195207, -34.16935393311419662249, -16.26751640374622014954,
                -0.4582060708634266788950, -5.344336770119938865567e-9, -4.137331755168305145256e-31,
                -3.717026428020982986211e-224),
              c(-2.707660099301244543238e-25, -1.446898734014549784919e-15, -8.612067206280937273183e-8,
                -1.000806516444276406535, -19.04722838700904141338, -69.96008680634244429910,
                -514.4661368293357747706))
})

test_that("Both tails of the QPD-II and QBD-II keep relative accuracy", {
  check_tails(function(...) pqpd2(..., size = 60, prob = 0.4, s = 0.03, r = -0.01),
              c(0, 6, 21, 41, 50, 59),
              c(-10.85536975592014173035, -4.551443335300895013793, -0.8871956851229912832209,
                -0.0285423194520668273120763, -8.588167342865765682573e-4, -3.358042170288165679516e-8),
              c(-1.930087540137304279255e-5, -0.01060803008989435823474, -0.5307035148545324307231,
                -3.570604615639264573409, -7.060384384122651021008, -17.20932264400998557763))
  check_tails(function(...) pqbd2(..., size = 150, prob = 0.5, s = -0.002),
              c(0, 7, 18, 45, 71, 98, 120, 147),
              c(-187.3548294863697799902, -145.0907285624585905579, -97.69145630553925241090,
                -27.03286229251366725941, -1.57533196571310573853, -1.718856435883602542364e-8,
                -7.480932499587858621190e-28, -5.473355983737221575902e-76),
              c(-4.293697024698150050664e-82, -9.725170185641971641827e-64, -3.742308598074380124822e-43,
                -1.818767044455705118945e-12, -0.2318549413753927870440838, -17.87902154569898158339,
                -62.46002515389671645977, -173.2965751138800289174))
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
  expect_rel(plkd(5, 3, 1e8, 0.3, lower.tail = FALSE), 0.000101363988148923631, 1e-11)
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
