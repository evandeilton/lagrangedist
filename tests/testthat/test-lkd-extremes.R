# Doubles with 15 or more digits are written in hexadecimal, which R reads exactly on every platform.
# Draws for beta next to 0 and far below 0, and mass functions with factors below the range of normal doubles

test_that("rlkd has the requested law for every small beta", {
  mu <- 100
  phi <- 2
  n <- 20000
  y <- 0:1000
  for (beta in c(5e-324, 1e-300, 1e-40, 1e-17, 1e-16, 2e-16, 1e-15, -1e-300, -1e-17, -1e-16, -2e-16)) {
    set.seed(42)
    z <- rlkd(n, mu, phi, beta, method = "branching")
    e <- n * dlkd(y, mu, phi, beta)
    cell <- pmin(floor(cumsum(e) / 200), 98)
    ex <- rowsum(e, cell)[, 1]
    x2 <- sum((rowsum(tabulate(z + 1, length(y)), cell)[, 1] - ex)^2 / ex)
    # A correct sampler fails with probability 8e-11 (normal) and 1e-8 (chi-square) per beta, 1.2e-7 in all
    expect_lt(abs(mean(z) - mu) / sqrt(phi * mu / n), 6.5)
    expect_lt(x2, qchisq(1e-8, length(ex) - 1, lower.tail = FALSE))
  }
})

test_that("rlkd is unbiased at large means for small beta", {
  # One standard error is 1e-6 of the mean; 6.5 of them are exceeded with probability 8e-11 per beta
  n <- 20000
  for (beta in c(1e-15, 1e-14, 1e-12, 1e-10, -1e-12)) {
    set.seed(7)
    expect_lt(abs(mean(rlkd(n, 1e8, 2, beta)) / 1e8 - 1), 6.5e-6)
  }
})

test_that("rlkd has the requested probability of 0 for beta far below 0", {
  n <- 20000
  for (beta in c(-1e10, -6e15, -1e17)) {
    phi <- 2 * (1 - beta)
    mu <- -beta / 10
    p0 <- dlkd(0, mu, phi, beta)
    set.seed(3)
    # Draws above the int range are NA; exceeded with probability 8e-11 per beta
    z <- suppressWarnings(rlkd(n, mu, phi, beta, method = "branching"))
    expect_lt(abs(mean(!is.na(z) & z == 0) - p0) / sqrt(p0 * (1 - p0) / n), 6.5)
  }
})

test_that("dlkd is correct where A(y), or its ratio to y, is below the normal doubles", {
  # References from the product formula in multiple precision
  x <- c(1e39, 1e40, 1e41, 1e50, 3, 17, 1e20, 1e300, 5, 1e10)
  mu <- c(rep(1e-300, 4), 2^-1074, 2^-1050, 2^-1000, 2^-60, 2^-1074, 2^-1000)
  phi <- c(rep(2^53, 4), 2, 2^22, 4, 2, 1, 1)
  beta <- c(rep(1 - 2^-53, 4), 0.5, 1 - 2^22, -3, 0.5, 0, 0)
  ref <- c(-0x1.78287f49c4a1dp+76, -0x1.d6329f1c35ca5p+79, -0x1.25dfa371a19e7p+83,
           -0x1.11b0ec57e649ap+113, -0x1.75cf1ebea03f0p+9, -0x1.74f1890afef2ap+9, -0x1.8f3d3411a9a8cp+64,
           -0x1.08f73b99f1cd7p+996, -0x1.d1df9c7a6f071p+11, -0x1.a0491613a7d28p+42)
  for (truncate in c(FALSE, TRUE)) {
    expect_silent(lp <- dlkd(x, mu, phi, beta, log = TRUE, truncate = truncate))
    expect_lt(max(abs(lp / ref - 1)), 1e-15)
    expect_identical(dlkd(x, mu, phi, beta, truncate = truncate), exp(lp))
  }
})

test_that("Probabilities stay in [0, 1] at extreme parameters", {
  g <- expand.grid(x = c(0, 1, 2, 1e5, 1e20, 1e300), mu = c(1e-320, 1e-300, 1, 1e100, 1e300),
                   beta = c(-1e300, -1e17, -1, 0, 1e-300, 0.5, 1 - 2^-53), m = c(1, 1.5, 1e10))
  g$phi <- g$m * pmax(1 - g$beta, 1 / (1 - g$beta))
  lp <- suppressWarnings(dlkd(g$x, g$mu, g$phi, g$beta, log = TRUE))
  expect_true(all(lp <= 0, na.rm = TRUE))
  g <- g[g$mu <= 1, ] # sums at larger means can reach the limit on the number of terms
  p <- suppressWarnings(plkd(g$x, g$mu, g$phi, g$beta))
  expect_true(all(p >= 0 & p <= 1, na.rm = TRUE))
})

test_that("plkd is correct for the Poisson and NB1 laws at tiny means", {
  # References by summation of the product formula in multiple precision
  lu <- c(plkd(c(0, 2, 1e5), 1e-320, 1, 0, lower.tail = FALSE, log.p = TRUE),
          plkd(c(0, 1e5), 1e-320, 2, -1, lower.tail = FALSE, log.p = TRUE),
          plkd(1e10, 1e-300, 2, 0.5, lower.tail = FALSE, log.p = TRUE))
  ref <- c(-0x1.7069e3078e52dp+9, -0x1.1488c05d9f126p+11, -0x1.1d172ce9acd0fp+26,
           -0x1.7098ccecc60dap+9, -0x1.11af0ee8f87cdp+16, -0x1.9d25e087669cfp+32)
  expect_lt(max(abs(lu / ref - 1)), 1e-15)
})

# Laws with phi = 1 and |beta| < 2^-300, whose mass is that of the product mu prod_j (mu + |beta| (j - y / 2)) / y!
tiny_beta <- data.frame(
  y = c(2, 2, 2, 2, 2, 4, 3, 3, 3, 4, 5, 17, 2^915, 2^1009, 2^990, 2^60),
  mu = c(2^-697, 2^-697, 1.5 * 2^-990, 2^-1074, 2^-600, 1.125 * 2^-1042, 3 * 2^-1074, 3 * 2^-1074,
         2^-500, 2^-500, 1.5 * 2^-400, 1.5 * 2^-1040, 1.25 * 2^-145, 1.5 * 2^-20, 2^-10, 2^-900),
  beta = c(2^-332, -2^-332, 1.5 * 2^-331, -1.25 * 2^-440, 2^-301, 1.5 * 2^-1043, 2^-1074, -2^-1074,
           2^-499, 2^-500, -2^-400, -2^-1042, 1.0625 * 2^-1060, -1.5 * 2^-1050, 2^-1074, 2^-970),
  # From the product formula in multiple precision
  ref = c(-0x1.d8b9f3da33f2cp+9, -0x1.d8b9f3da33f2cp+9, -0x1.1e7c4cd1011a5p+10, -0x1.5302bc56961f3p+10,
          -0x1.a0345eac9fa2dp+9, -0x1.698aa107900b7p+11, -0x1.16fb0494d2040p+11, -0x1.16fb0494d2040p+11,
          -0x1.5b0582ffee71cp+10, -0x1.0480303ff4941p+11, -0x1.a074cd9100817p+10, -Inf,
          -0x1.6ec5bab53eff1p+924, -0x1.63ebe6e3b5ac5p+1018, -0x1.5a12d6d005c94p+999, -0x1.4c35ecf0feba6p+69))

test_that("dlkd is correct at phi = 1 for beta next to 0 and tiny means", {
  expect_reference <- function(lp, ref) {
    expect_identical(is.finite(lp), is.finite(ref))
    k <- is.finite(ref)
    expect_lt(max(abs(lp[k] / ref[k] - 1)), 2e-15)
    expect_identical(lp[!k], ref[!k])
  }
  for (truncate in c(FALSE, TRUE)) {
    with(tiny_beta, {
      # Without truncation the call warns that phi is below its minimum
      lp <- suppressWarnings(dlkd(y, mu, 1, beta, log = TRUE, truncate = truncate))
      expect_reference(lp, ref)
      expect_identical(suppressWarnings(dlkd(y, mu, 1, beta, truncate = truncate)), exp(lp))
    })
  }
  expect_silent(with(tiny_beta, dlkd(y, mu, 1, beta, log = TRUE, truncate = TRUE)))
})

test_that("dlkd is 0 far beyond the end of the support for beta next to 0", {
  x <- c(2^664, 2^1023, 2^900)
  mu <- c(2^-664, 2^-664, 2^-691)
  beta <- c(2^-332, 2^-332, -2^-166)
  for (truncate in c(FALSE, TRUE)) {
    expect_identical(suppressWarnings(dlkd(x, mu, 1, beta, log = TRUE, truncate = truncate)), rep(-Inf, 3))
  }
})

test_that("plkd and qlkd agree with dlkd at phi = 1 for beta next to 0 and tiny means", {
  # P(Y > y - 1) = P(y) to rounding
  d <- tiny_beta[tiny_beta$y < 100, ]
  for (truncate in c(FALSE, TRUE)) {
    lu <- suppressWarnings(plkd(d$y - 1, d$mu, 1, d$beta, lower.tail = FALSE, log.p = TRUE, truncate = truncate))
    k <- is.finite(d$ref)
    expect_identical(is.finite(lu), k)
    expect_lt(max(abs(lu[k] / d$ref[k] - 1)), 2e-15)
    q <- suppressWarnings(qlkd(lu[k], d$mu[k], 1, d$beta[k], lower.tail = FALSE, log.p = TRUE, truncate = truncate))
    expect_identical(q, d$y[k] - 1)
  }
})
