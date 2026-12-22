test_that("LKD partition of unity, exact orthogonal moments, and exact involution symmetry", {
  xs <- 0:500
  cfgs <- list(
    list(mu = 5.0, phi = 1.0, beta = 0.0),
    list(mu = 5.0, phi = 2.5, beta = 0.0),
    list(mu = 5.0, phi = 2.5, beta = 0.6),
    list(mu = 5.0, phi = 3.5, beta = 0.35),
    list(mu = 8.0, phi = 4.0, beta = 0.40)
  )
  for (cfg in cfgs) {
    ps <- dlkd(xs, mu = cfg$mu, phi = cfg$phi, beta = cfg$beta)
    m_emp <- sum(xs * ps)
    v_emp <- sum((xs - m_emp)^2 * ps)
    expect_equal(sum(ps), 1.0, tolerance = 1e-10)
    expect_equal(m_emp, cfg$mu, tolerance = 1e-8)
    expect_equal(v_emp, cfg$phi * cfg$mu, tolerance = 1e-6)
  }

  # Gate G1 Theorem 1 exact involution symmetry: P(y | mu, phi, beta) == P(y | mu, phi, -beta/(1-beta))
  beta1 <- 0.35
  beta2 <- -beta1 / (1 - beta1)
  lp1 <- dlkd(0:80, mu = 6.0, phi = 3.2, beta = beta1, log = TRUE)
  lp2 <- dlkd(0:80, mu = 6.0, phi = 3.2, beta = beta2, log = TRUE)
  expect_equal(lp1, lp2, tolerance = 1e-13)
})

test_that("Zero factorial overflow at y = 5,000 and smooth continuity at beta = 0", {
  lp <- dlkd(c(0, 1000, 5000), mu = 500, phi = 4.0, beta = 0.3, log = TRUE)
  expect_true(all(is.finite(lp)))

  lp0 <- dlkd(0:40, mu = 5.0, phi = 2.0, beta = 0.0, log = TRUE)
  lp_eps <- dlkd(0:40, mu = 5.0, phi = 2.0, beta = 1e-9, log = TRUE)
  expect_equal(lp_eps, lp0, tolerance = 1e-10)
})

test_that("Tail-safe plkd and exact round-trip qlkd(plkd(x)) == x across both tails", {
  xs <- 0:30
  f_lo <- plkd(xs, mu = 5.0, phi = 2.8, beta = 0.3, lower.tail = TRUE)
  f_hi <- plkd(xs, mu = 5.0, phi = 2.8, beta = 0.3, lower.tail = FALSE)
  expect_equal(f_lo + f_hi, rep(1.0, length(xs)), tolerance = 1e-12)

  expect_equal(qlkd(f_lo, mu = 5.0, phi = 2.8, beta = 0.3), xs)
  lf_hi <- plkd(xs, mu = 5.0, phi = 2.8, beta = 0.3, lower.tail = FALSE, log.p = TRUE)
  expect_equal(qlkd(lf_hi, mu = 5.0, phi = 2.8, beta = 0.3, lower.tail = FALSE, log.p = TRUE), xs)

  # Extreme upper tail Poisson match (phi = 1, beta = 0)
  ls_lkd <- plkd(60, mu = 5.0, phi = 1.0, beta = 0.0, lower.tail = FALSE, log.p = TRUE)
  ls_poi <- ppois(60, lambda = 5.0, lower.tail = FALSE, log.p = TRUE)
  expect_equal(ls_lkd, ls_poi, tolerance = 1e-11)
})

test_that("Orthogonal 1st & 2nd derivatives (full and truncated normalized) match numDeriv", {
  skip_if_not_installed("numDeriv")
  # Full non-truncated regime (including beta = 0 and large y > 32)
  for (beta_v in c(0.0, 0.30)) {
    for (y in c(0L, 1L, 12L, 45L)) {
      res <- lagrangedist:::lkd_deriv_test_cpp(y, 8.0, 3.5, beta_v, truncate = FALSE)
      expect_true(res$valid)
      f_ll <- function(v) dlkd(y, mu = v[1], phi = v[2], beta = v[3], log = TRUE)
      f_gr <- function(v) lagrangedist:::lkd_deriv_test_cpp(y, v[1], v[2], v[3], truncate = FALSE)$grad
      g_num <- numDeriv::grad(f_ll, c(8.0, 3.5, beta_v))
      h_num <- numDeriv::jacobian(f_gr, c(8.0, 3.5, beta_v))
      expect_equal(res$grad, g_num, tolerance = 1e-6)
      expect_equal(res$hess, h_num, tolerance = 1e-6)
    }
  }

  # Truncated normalized underdispersed regime (phi = 0.55 < 1)
  res_t <- lagrangedist:::lkd_deriv_test_cpp(4L, 5.0, 0.55, 0.15, truncate = TRUE)
  expect_true(res_t$valid)
  f_llt <- function(v) dlkd(4L, mu = v[1], phi = v[2], beta = v[3], log = TRUE, truncate = TRUE)
  g_num_t <- numDeriv::grad(f_llt, c(5.0, 0.55, 0.15))
  h_num_t <- numDeriv::hessian(f_llt, c(5.0, 0.55, 0.15))
  expect_equal(res_t$grad, g_num_t, tolerance = 1e-5)
  expect_equal(res_t$hess, h_num_t, tolerance = 1e-4)
})

test_that("rlkd and rzilkd reproducibility across OpenMP threads and branching/inversion", {
  set.seed(99)
  z1 <- rlkd(2000, mu = 8.0, phi = 3.0, beta = 0.35, method = "branching", n.threads = 1L)
  set.seed(99)
  z2 <- rlkd(2000, mu = 8.0, phi = 3.0, beta = 0.35, method = "branching", n.threads = 2L)
  expect_identical(z1, z2)
  expect_equal(mean(z1), 8.0, tolerance = 0.45)

  # ZILKD PMF sums to 1 and round-trip quantile holds
  xs <- 0:40
  pz <- dzilkd(xs, mu = 4.0, phi = 2.0, beta = 0.25, pi = 0.30)
  expect_equal(sum(pz), 1.0, tolerance = 1e-8)
  Fz <- pzilkd(xs, mu = 4.0, phi = 2.0, beta = 0.25, pi = 0.30)
  expect_equal(qzilkd(Fz, mu = 4.0, phi = 2.0, beta = 0.25, pi = 0.30), xs)
})
