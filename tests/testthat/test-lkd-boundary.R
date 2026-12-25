# Doubles with 15 or more digits are written in hexadecimal, which R reads exactly on every platform.
# phi solving x_max(mu, phi, beta) = N for 0 <= beta < 1, just below phi_min = 1 / (1 - beta)
phi_for_support <- function(N, mu, beta) {
  omb <- 1 - beta
  # a + beta = d * (N + 0.5) with a = mu * w and d = w - omb
  w <- (omb * (N + 0.5) + beta) / (N + 0.5 - mu)
  omb / w^2
}

# Vectorized R reference: truncated normalized PMF on 0..N for 0 <= beta < 1
ref_trunc_pmf <- function(N, mu, phi, beta) {
  omb <- 1 - beta
  w <- sqrt(omb / phi)
  a <- mu * w
  x <- as.double(seq_len(N))
  A <- a + (omb - w) * x
  if (beta == 0) {
    lp <- c(-a, log(a) + (x - 1) * log(A) - A - lgamma(x + 1))
  } else {
    lp <- c(a * log1p(-beta) / beta,
            A * log1p(-beta) / beta + log(a) + (x - 1) * log(beta) +
              lgamma(A / beta + x) - lgamma(A / beta + 1) - lgamma(x + 1))
  }
  p <- exp(lp - max(lp))
  p / sum(p)
}

test_that("plkd equals pnbinom and cumsum(dlkd) on the NB1 boundary phi = 1 / (1 - beta)", {
  g <- expand.grid(mu = exp(seq(log(0.05), log(60), length.out = 10)),
                   phi = seq(1.03, 8, length.out = 100))
  for (q in c(0, 1, 4, 25)) {
    p_nb <- pnbinom(q, size = g$mu / (g$phi - 1), mu = g$mu)
    expect_lt(max(abs(plkd(q, g$mu, g$phi, 1 - 1 / g$phi) - p_nb)), 1e-10)
    expect_lt(max(abs(plkd(q, g$mu, g$phi, 1 - 1 / g$phi, truncate = TRUE) - p_nb)), 1e-10)
  }
  s_nb <- pnbinom(25, size = g$mu / (g$phi - 1), mu = g$mu, lower.tail = FALSE, log.p = TRUE)
  s_lkd <- plkd(25, g$mu, g$phi, 1 - 1 / g$phi, lower.tail = FALSE, log.p = TRUE)
  expect_equal(s_lkd, s_nb, tolerance = 1e-10)

  err <- vapply(seq(1.05, 6, by = 0.01), function(phi) {
    max(abs(plkd(0:40, 3, phi, 1 - 1 / phi) - cumsum(dlkd(0:40, 3, phi, 1 - 1 / phi))))
  }, numeric(1))
  expect_lt(max(err), 1e-12)
})

test_that("Mirror boundary phi = 1 - beta (beta < 0) and the Poisson point are non-truncated", {
  g <- expand.grid(mu = c(0.3, 3, 20), beta = -seq(0.01, 5, length.out = 150))
  phi <- 1 - g$beta
  for (q in c(0, 4, 25)) {
    p_nb <- pnbinom(q, size = g$mu / (phi - 1), mu = g$mu)
    expect_lt(max(abs(plkd(q, g$mu, phi, g$beta) - p_nb)), 1e-10)
    expect_lt(max(abs(plkd(q, g$mu, phi, g$beta, truncate = TRUE) - p_nb)), 1e-10)
  }

  # phi within a few ulps of the boundary is the boundary
  eps <- .Machine$double.eps
  for (k in c(-4, -1, 0, 1, 4)) {
    expect_lt(max(abs(plkd(0:30, 5, 1 + k * eps, 0) - ppois(0:30, 5))), 1e-12)
    expect_lt(max(abs(plkd(0:30, 3, 1.7 * (1 + k * eps), -0.7) -
                        pnbinom(0:30, size = 3 / 0.7, mu = 3))), 1e-12)
  }
  # One ulp below the boundary the support is finite and ends beyond the int range
  expect_identical(lagrangedist:::lkd_deriv_test_cpp(3L, 5, 1, 0, truncate = TRUE)$t.used, -1L)
  expect_gt(lagrangedist:::lkd_deriv_test_cpp(3L, 5, 1 - eps, 0, truncate = TRUE)$t.used, 2^31 - 3)
})

test_that("Huge finite supports are evaluated in bounded memory", {
  # Supports of about 1e9 points and beyond the int range; the limit is Poisson(5)
  for (delta in c(1e-8, 1e-10, 1e-13)) {
    expect_equal(dlkd(3, 5, 1 - delta, 0, truncate = TRUE), dpois(3, 5), tolerance = 10 * delta + 1e-13)
    expect_equal(plkd(3, 5, 1 - delta, 0, truncate = TRUE), ppois(3, 5), tolerance = 10 * delta + 1e-13)
    expect_equal(qlkd(0.9, 5, 1 - delta, 0, truncate = TRUE), qpois(0.9, 5))
    expect_equal(qlkd(1e-20, 5, 1 - delta, 0, truncate = TRUE, lower.tail = FALSE),
                 qpois(1e-20, 5, lower.tail = FALSE))
    expect_true(all(is.finite(rlkd(10, 5, 1 - delta, 0, truncate = TRUE))))
  }
  # Truncation point driven by rounding only
  expect_equal(dlkd(3, 3, 2.12, 1 - 1 / 2.12, truncate = TRUE),
               dnbinom(3, size = 3 / 1.12, mu = 3), tolerance = 1e-12)
  # Arguments beyond the int range
  expect_equal(plkd(1e300, 3, 2.12, 1 - 1 / 2.12), 1, tolerance = 1e-14)
  expect_identical(dlkd(1e300, 5), 0)
})

test_that("Truncated PMF, CDF and moments match a direct R reference for supports of 10 to 1e7", {
  mu <- 5
  for (N in c(10, 1e3, 1e5, 1e7)) {
    if (N > 1e5) skip_on_cran() # the R reference needs several vectors of length N
    for (beta in c(0, 0.4)) {
      phi <- phi_for_support(N, mu, beta)
      res <- lagrangedist:::lkd_deriv_test_cpp(3L, mu, phi, beta, truncate = TRUE)
      expect_equal(res$t.used, N)
      p_ref <- ref_trunc_pmf(N, mu, phi, beta)
      x <- as.double(0:N)
      m_ref <- sum(p_ref * x)
      expect_equal(res$mu.t, m_ref, tolerance = 1e-12)
      expect_equal(res$var.t, sum(p_ref * (x - m_ref)^2), tolerance = 1e-12)

      # The mass beyond 1000 is below 1e-100 here
      top <- min(N, 1000)
      p <- dlkd(0:top, mu, phi, beta, truncate = TRUE)
      expect_equal(sum(p), 1, tolerance = 1e-13)
      expect_lt(max(abs(p - p_ref[0:top + 1])), 1e-14)
      cdf <- plkd(0:top, mu, phi, beta, truncate = TRUE)
      expect_lt(max(abs(cdf - cumsum(p_ref)[0:top + 1])), 1e-13)
    }
  }
})

test_that("Large means are summed around the mode and match full summation", {
  for (beta in c(0, 0.3, 0.8)) {
    for (delta in c(0.5, 1e-2, 1e-6)) {
      mu <- 1e5
      phi <- (1 - delta) / (1 - beta)
      res <- lagrangedist:::lkd_deriv_test_cpp(as.integer(mu), mu, phi, beta, truncate = TRUE)
      # The mass beyond 2 * mu is negligible for these parameters
      N <- min(res$t.used, 2 * mu)
      p_ref <- ref_trunc_pmf(N, mu, phi, beta)
      x <- as.double(0:N)
      m_ref <- sum(p_ref * x)
      expect_equal(res$mu.t, m_ref, tolerance = 1e-11)
      expect_equal(res$var.t, sum(p_ref * (x - m_ref)^2), tolerance = 1e-8)
      q <- mu + c(-3, 0, 3) * sqrt(phi * mu)
      expect_equal(plkd(q, mu, phi, beta, truncate = TRUE), cumsum(p_ref)[floor(q) + 1], tolerance = 1e-8)
      # Same law on the beta < 0 branch
      if (beta == 0.3) {
        expect_equal(plkd(1e3, 1e3, phi, -beta / (1 - beta), truncate = TRUE),
                     plkd(1e3, 1e3, phi, beta, truncate = TRUE), tolerance = 1e-9)
      }
    }
  }
  for (beta in c(-0.5, 0, 0.04)) {
    expect_equal(plkd(2e8, 2e8, 0.006, beta, truncate = TRUE), 0.5, tolerance = 1e-3)
  }

  # O(1) log-product against direct summation of the factors
  for (y in c(10001, 40000)) {
    for (beta in c(-0.5, -1e-6, 1e-6, 0.03)) {
      w <- sqrt((1 - beta) / 0.9)
      A <- y * w + (1 - beta - w) * y
      psi <- log1p(-beta) / beta
      lp <- A * psi - lgamma(y + 1) + log(y * w) + sum(log(A + beta * seq_len(y - 1)))
      # phi = 0.9 is outside the untruncated domain; the values are those of the product formula
      expect_warning(d <- dlkd(y, y, 0.9, beta, log = TRUE), "untruncated distribution")
      expect_equal(d, lp, tolerance = 1e-9)
    }
  }
})

test_that("qlkd inverts plkd and rlkd has the right moments on the boundary", {
  xs <- 0:20
  for (phi in c(1.29, 2.12, 3.7)) {
    for (beta in c(1 - 1 / phi, 1 - phi)) {
      expect_equal(qlkd(plkd(xs, 3, phi, beta), 3, phi, beta), xs)
      lu <- plkd(xs, 3, phi, beta, lower.tail = FALSE, log.p = TRUE)
      expect_equal(qlkd(lu, 3, phi, beta, lower.tail = FALSE, log.p = TRUE), xs)

      n <- 20000
      for (method in c("inversion", "branching")) {
        set.seed(2024)
        z <- rlkd(n, 3, phi, beta, method = method)
        k4 <- mean((z - mean(z))^4)
        expect_lt(abs(mean(z) - 3), 4.5 * sqrt(3 * phi / n))
        expect_lt(abs(var(z) - 3 * phi), 4.5 * sqrt((k4 - var(z)^2) / n))
      }
    }
  }
})

test_that("Truncated score and Hessian match numDeriv near phi = phi_min", {
  skip_if_not_installed("numDeriv")
  for (beta in c(-0.6, 0, 0.3)) {
    phi_min <- max(1 - beta, 1 / (1 - beta))
    for (delta in c(-1e-3, -1e-6, 0, 1e-6, 1e-3)) {
      for (y in c(0L, 4L, 12L)) {
        v0 <- c(5, phi_min * (1 + delta), beta)
        res <- lagrangedist:::lkd_deriv_test_cpp(y, v0[1], v0[2], v0[3], truncate = TRUE)
        f_ll <- function(v) dlkd(y, v[1], v[2], v[3], log = TRUE, truncate = TRUE)
        f_gr <- function(v) lagrangedist:::lkd_deriv_test_cpp(y, v[1], v[2], v[3], truncate = TRUE)$grad
        expect_true(res$valid)
        expect_equal(res$grad, numDeriv::grad(f_ll, v0), tolerance = 1e-6)
        expect_equal(res$hess, numDeriv::jacobian(f_gr, v0), tolerance = 1e-6)
      }
    }
  }
})

test_that("Log-product is exact for a subnormal step and for a last factor far below the first", {
  ref <- dlkd(10500, 1e5, 40, 0, log = TRUE)
  expect_equal(dlkd(10500, 1e5, 40, 5e-324, log = TRUE), ref, tolerance = 1e-14)
  expect_equal(dlkd(10500, 1e5, 40, 1e-300, log = TRUE), ref, tolerance = 1e-14)
  # Reference values with 60-digit arithmetic (mpmath)
  expect_warning(d <- dlkd(c(7400000, 7460000), 1e6, 1.125, -0.5, log = TRUE), "untruncated distribution")
  expect_equal(d, c(-0x1.e84f5a645970fp+22, -0x1.f38132954a5f4p+22), tolerance = 1e-14)
})

test_that("Counts beyond the int range are evaluated", {
  # Reference values with 50-digit arithmetic (mpmath); the truncated ones are below 1e-300
  expect_identical(plkd(9e14, 1e15, 0.5, 0, truncate = TRUE), 0)
  expect_identical(dlkd(10, 1e15, 0.5, 0, truncate = TRUE), 0)
  expect_equal(plkd(3e9, 1e9, 1e9, 0, lower.tail = FALSE), 0x1.7f7c517e6f48ap-5, tolerance = 1e-13)
  expect_equal(dlkd(3e9, 3e9, 1, 0), 0x1.e8cc42c14521fp-18, tolerance = 1e-13)
  expect_equal(dzilkd(3e9, 3e9, 1, 0, 0.2), 0.8 * 0x1.e8cc42c14521fp-18, tolerance = 1e-13)
  expect_identical(qlkd(c(0.5, 1e-12), 1e10, 1, 0, lower.tail = FALSE), c(1e10, 10000703456))
  # The spacing of doubles exceeds the standard deviation of the count
  expect_warning(p <- plkd(1e300, 1e300, 1, 0), "NaNs produced")
  expect_true(is.nan(p))
  # Mass above the range underflows to 0, or the support ends before q
  expect_identical(plkd(1e300, c(3, 3, 5), c(1.7, 2.12, 0.5), c(-0.7, 1 - 1 / 2.12, 0),
                        lower.tail = FALSE, truncate = TRUE), c(0, 0, 0))
  expect_identical(plkd(1e300, 5, 0.5, 0, truncate = TRUE), 1)
  expect_identical(dzilkd(1e300, 3, 2, 0.2, 0.1), 0)
})

test_that("Truncated sums stop for subnormal parameters", {
  expect_equal(dlkd(1, 1, 1.01, 5e-324, truncate = TRUE, t.cap = .Machine$integer.max),
               dlkd(1, 1, 1.01, 0), tolerance = 1e-14)
  # mu * w underflows: log p(k) = log(mu) + log(q(k)) with log(q(k)) free of mu
  lp <- dlkd(7, c(5e-324, 1e-300), 99.99999, 0.99, truncate = TRUE, log = TRUE)
  expect_equal(diff(lp), log(1e-300) - log(5e-324), tolerance = 1e-12)
})

test_that("Quantiles and tails match base R for means above 200000", {
  p <- c(1e-300, 1e-12, 0.01, 0.5, 0.7, 1 - 1e-10)
  for (mu in c(1500, 2.1e5, 3e5, 1e6, 1e8)) {
    q <- mu + c(-6, -2, 0, 2, 6) * sqrt(mu)
    expect_equal(plkd(q, mu, lower.tail = FALSE), ppois(q, mu, lower.tail = FALSE), tolerance = 1e-6)
    expect_equal(plkd(q, mu), ppois(q, mu), tolerance = 1e-6)
    expect_equal(qlkd(p, mu), qpois(p, mu))
    expect_equal(qlkd(p, mu, lower.tail = FALSE), qpois(p, mu, lower.tail = FALSE))
    size <- mu / 2.3
    expect_equal(qlkd(p, mu, 3.3, 1 - 1 / 3.3), qnbinom(p, size = size, mu = mu))
    expect_equal(plkd(q, mu, 3.3, 1 - 1 / 3.3, lower.tail = FALSE),
                 pnbinom(q, size = size, mu = mu, lower.tail = FALSE), tolerance = 1e-5)
  }
  # Truncated law: the quantile inverts the CDF at a mean of 3e8
  x <- qlkd(c(0.01, 0.5, 0.99), 3e8, 0.5, 0, truncate = TRUE)
  expect_true(all(plkd(x, 3e8, 0.5, 0, truncate = TRUE) >= c(0.01, 0.5, 0.99) - 1e-6))
  expect_true(all(plkd(x - 2, 3e8, 0.5, 0, truncate = TRUE) < c(0.01, 0.5, 0.99) + 1e-6))
  expect_lt(abs(x[2] - 3e8), 2)

  set.seed(31)
  z <- rlkd(2000, 3e5, 1, 0, method = "inversion")
  expect_lt(abs(mean(z) - 3e5), 4.5 * sqrt(3e5 / 2000))
  expect_lt(abs(var(z) / 3e5 - 1), 4.5 * sqrt(2 / 2000))
})

test_that("Samplers return NA with a warning for zero-length parameters and unrepresentable draws", {
  na3 <- rep(NA_integer_, 3)
  expect_warning(z <- rlkd(3, 5, numeric(0), 0), "NAs produced")
  expect_identical(z, na3)
  expect_warning(z <- rlkd(3, numeric(0), 2, 0), "NAs produced")
  expect_identical(z, na3)
  expect_warning(z <- rzilkd(3, 5, 1, 0, numeric(0)), "NAs produced")
  expect_identical(z, na3)
  expect_warning(z <- rqpd2(3, integer(0), 0.5), "NAs produced")
  expect_identical(z, na3)
  expect_warning(z <- rqbd2(3, 10, numeric(0)), "NAs produced")
  expect_identical(z, na3)
  # Densities, CDFs and quantiles return a zero-length result, as in base R
  expect_identical(dlkd(3, numeric(0)), numeric(0))
  expect_identical(plkd(3, 5, numeric(0)), numeric(0))
  expect_identical(qzilkd(0.5, 5, 1, 0, numeric(0)), numeric(0))
  expect_identical(pqpd2(3, integer(0), 0.5), numeric(0))

  for (beta in c(0, 0.3)) {
    set.seed(1)
    expect_warning(z <- rlkd(40, 2.14748e9, 2, beta), "NAs produced")
    expect_true(anyNA(z) && all(z > 2.1e9, na.rm = TRUE))
    expect_warning(z <- rlkd(1, 1e12, 2, beta), "NAs produced")
    expect_identical(z, NA_integer_)
  }
  for (mu_phi in list(c(1e12, 0.5), c(1e300, 1e-300))) {
    expect_warning(z <- rlkd(1, mu_phi[1], mu_phi[2], 0, truncate = TRUE), "NAs produced")
    expect_identical(z, NA_integer_)
  }
})
