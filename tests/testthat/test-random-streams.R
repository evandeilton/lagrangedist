# Streams of the generators, laws of the variates behind them, and their limits

variate <- function(...) lagrangedist:::random_variate_test_cpp(...)
special <- function(...) lagrangedist:::random_math_test_cpp(...)

# Chi-square statistic of the counts z against the distribution function cdf, as an upper tail probability
fit_p <- function(z, cdf) {
  br <- unique(quantile(z, 1:40 / 41, type = 1, names = FALSE))
  p <- diff(c(0, cdf(br), 1))
  o <- tabulate(findInterval(z, br, left.open = TRUE) + 1L, length(p))
  keep <- length(z) * p > 5
  o <- c(o[keep], sum(o[!keep]))
  e <- length(z) * c(p[keep], sum(p[!keep]))
  if (e[length(e)] < 5) {
    j <- length(e) - 1
    o <- c(o[seq_len(j - 1)], o[j] + o[j + 1])
    e <- c(e[seq_len(j - 1)], e[j] + e[j + 1])
  }
  pchisq(sum((o - e)^2 / e), length(e) - 1, lower.tail = FALSE)
}

test_that("Poisson, negative binomial, gamma, normal and uniform variates have the requested laws", {
  # A correct sampler fails with probability 1e-8 per law
  n <- 1e5
  set.seed(8)
  for (lam in c(0.05, 1, 9.99, 10, 14.048, 28.446, 200, 1e6, 3e9)) {
    expect_gt(fit_p(variate(n, 3L, lam), function(q) ppois(q, lam)), 1e-8)
  }
  for (size in c(0.05, 1, 40, 1e5)) for (q in c(0.1, 0.5, 0.99)) {
    expect_gt(fit_p(variate(n, 4L, size, q), function(x) pnbinom(x, size, 1 - q)), 1e-8)
  }
  for (shape in c(0.1, 0.999, 1, 7, 1e4, 1e12)) {
    expect_gt(fit_p(variate(n, 2L, shape), function(x) pgamma(x, shape)), 1e-8)
  }
  expect_gt(fit_p(variate(n, 1L), pnorm), 1e-8)
  u <- variate(n, 0L)
  expect_true(all(u > 0 & u < 1))
  # Multiples of 2^-53, with a fair last bit
  expect_identical(u * 2^53, floor(u * 2^53))
  expect_lt(abs(mean((u * 2^53) %% 2) - 0.5), 6 * 0.5 / sqrt(n))
  expect_gt(fit_p(u, identity), 1e-8)
})

# Error of x in units of the last place of ref
ulp_error <- function(x, ref) abs(x - ref) / 2^(pmax(floor(log2(abs(ref))), -1022) - 52)

test_that("log and exp are within 2 units in the last place of correctly rounded values", {
  # References rounded from 60 digits; doubles are written in hexadecimal
  x_log <- c(2^-1074, 0x1.56e1fc2f8f359p-997, 0x1.70ef54646d497p-57, 0x1.a9fbe76c8b439p-7,
    0x1.3333333333333p-2, 0x1p-1, 0x1.3333333333333p-1, 0x1.6a0902de00d1bp-1, 0x1.6a161e4f765fep-1,
    0x1.b333333333333p-1, 0x1.fae147ae147aep-1, 0x1.fffffffffffffp-1, 0x1.0000000000001p+0,
    0x1.4cccccccccccdp+0, 0x1.68f5c28f5c28fp+0, 0x1.4p+3, 0x1.81cd6c8b43958p+13, 0x1.7e43c8800759cp+996)
  log_ref <- c(-0x1.74385446d71c3p+9, -0x1.5963447f87fb5p+9, -0x1.3926cd770aa67p+5, -0x1.15f0883f73978p+2,
    -0x1.34378fcbda721p+0, -0x1.62e42fefa39efp-1, -0x1.058aefa811452p-1, -0x1.62e6b3842a25ep-2,
    -0x1.62c1a17840101p-2, -0x1.4cd6b97964179p-3, -0x1.495453e6fd4bcp-7, -0x1p-53, 0x1.fffffffffffffp-53,
    0x1.0ca937be1b9dcp-2, 0x1.5fd5fabe64084p-2, 0x1.26bb1bbb55516p+1, 0x1.2d79559791e31p+3,
    0x1.5963447f87fb5p+9)
  x_exp <- c(-0x1.748p+9, -0x1.5e26666666666p+9, -0x1.ed9999999999ap+6, -0x1.2cp+5, -0x1.4p+3,
    -0x1.a666666666666p+1, -0x1p+0, -0x1.ccccccccccccdp-1, -0x1.6666666666666p-1, -0x1.6666666666666p-2,
    -0x1.5c28f5c28f5c3p-2, -0x1.999999999999ap-4, -0x1.0624dd2f1a9fcp-10, -0x1.b7cdfd9d7bdbbp-34)
  exp_ref <- c(2^-1074, 0x1.9a5615b10648ap-1011, 0x1.f5f60f30f97e2p-179, 0x1.dd5c566301ec8p-55,
    0x1.7cd79b5647c9bp-15, 0x1.2e259bb85be85p-5, 0x1.78b56362cef38p-2, 0x1.a053cc0086e1ep-2,
    0x1.fc80db9dd5542p-2, 0x1.68cce09671f71p-1, 0x1.6c6d28e50ebb5p-1, 0x1.cf46d99d52b3ap-1,
    0x1.ff7cfe56f1a9ep-1, 0x1.ffffffff2419p-1)
  expect_lt(max(ulp_error(special(0L, x_log), log_ref)), 2)
  expect_lt(max(ulp_error(special(1L, x_exp), exp_ref)), 2)
  # Arguments whose rounded result depends on the last term of the series
  x_log_last <- c(0x1.6850798dae8a9p+0, 0x1.6d6d551c93dfap-1, 0x1.650d02f31f6b1p+0, 0x1.6cdb8872951acp-1,
    0x1.69a81dacdecfcp+0, 0x1.6ce91450f24a9p-1, 0x1.67608b3e3dd21p+0, 0x1.6f9dc19633b45p-1,
    0x1.6ecc68005ada9p-1, 0x1.6dd0458fcf159p-1)
  log_last_ref <- c(0x1.5e00aa5cf732dp-2, -0x1.595a20c284c3ap-2, 0x1.54af7ddede2f3p-2,
    -0x1.5af3018bf0ccdp-2, 0x1.61cf774df4f32p-2, -0x1.5accfd6b76807p-2, 0x1.5b55e704be854p-2,
    -0x1.533c64b9eea27p-2, -0x1.558430acf9db9p-2, -0x1.584506ddcdc6ep-2)
  x_exp_last <- c(-0x1.78e4c4d0a6fdap+2, -0x1.0c7f2874f8a6dp+0, -0x1.7a0e1129c700ap+2,
    -0x1.4dc3e44dd76aep+2, -0x1.07679067fbc8cp+0, -0x1.e737e0b965d54p+1, -0x1.78b4b80b664f7p+2,
    -0x1.59485f57e0d8cp-2, -0x1.1fde5d5cffd68p+2)
  exp_last_ref <- c(0x1.6b0caaa05f02ap-9, 0x1.66c2d33b53727p-2, 0x1.6485683a24f1dp-9, 0x1.641f40d32dce7p-8,
    0x1.6df7fc4d3f654p-2, 0x1.6c2fe66376858p-6, 0x1.6c1da2fd357b2p-9, 0x1.6d73ab41376a2p-1,
    0x1.6cc48659df5a6p-7)
  expect_identical(special(0L, x_log_last), log_last_ref)
  expect_identical(special(1L, x_exp_last), exp_last_ref)
})

test_that("The gamma acceptance exponent and the Poisson probability agree with exact values", {
  x_rem <- c(-0x1.ccccccccccccdp-1, -0x1p-1, -0x1.999999999999ap-4, -0x1.0068db8bac711p-4,
    -0x1.ff2e48e8a71dep-5, -0x1.47ae147ae147bp-5, -0x1.47ae147ae147bp-7, -0x1.a36e2eb1c432dp-14,
    0x1.5798ee2308c3ap-27, 0x1.0624dd2f1a9fcp-10, 0x1.47ae147ae147bp-6, 0x1.999999999999ap-5,
    0x1.ff2e48e8a71dep-5, 0x1.0068db8bac711p-4, 0x1.999999999999ap-3, 0x1p+0, 0x1.4p+2)
  rem_ref <- c(-0x1.8258fa30eac68p-1, -0x1.b1db5349c933cp-6, -0x1.c80b31d99981ap-16, -0x1.0f41a1558c685p-18,
    -0x1.0bc2d7c90cce1p-18, -0x1.62f8d6ad3f569p-21, -0x1.5a5e884d879bep-29, -0x1.cd349b8b23769p-56,
    -0x1.9f623d22c9f92p-109, -0x1.193ffef73b45fp-42, -0x1.52309dcbf6427p-25, -0x1.9352d2e227fc8p-20,
    -0x1.e496bc18dd03dp-19, -0x1.eac1c549d2bebp-19, -0x1.69dfb9de83d33p-12, -0x1.1f19eaec1c2eep-3,
    -0x1.02ffcf5840455p+5)
  z <- special(2L, x_rem)
  small <- abs(x_rem) < 0.0625
  expect_lt(max(ulp_error(z[small], rem_ref[small])), 8)
  expect_lt(max(abs(z - rem_ref) / pmax(1, abs(rem_ref))), 2e-15)
  pmf_ref <- c(0x1.f42ed3f68e69p-19, 0x1.86c495989f421p-15, 0x1.314994df3c6b9p-12, 0x1.3e01fb1334457p-10,
    0x1.f0e3184e01ac7p-9, 0x1.368def30c10bdp-7, 0x1.437e83d2c916fp-6, 0x1.20d587fc338b5p-5,
    0x1.c34da47a1089bp-5, 0x1.3967b23852988p-4, 0x1.87c19ec6673ebp-4, 0x1.bd2d7a3e8c98ap-4,
    0x1.cfba0a0127c9bp-4, 0x1.bde41d4fe155ap-4, 0x1.8e1df5999b7a3p-4, 0x1.4bc3a20001907p-4,
    0x1.0330d6900138ep-4, 0x1.7d29b400f2bd1p-5, 0x1.4d6be45d89e91p-11, 0x1.614cfe02066dep-72)
  expect_lt(max(abs(special(3L, c(0:17, 25, 60), 12.5) / pmf_ref - 1)), 5e-14)
  expect_lt(abs(special(3L, 16, 16) / 0x1.96651f581cb16p-4 - 1), 5e-15)
  expect_lt(abs(special(3L, 1000, 1010) / 0x1.89537bb8a9a39p-7 - 1), 5e-15)
  expect_lt(abs(special(3L, 1e9, 1e9 + 5e4) / 0x1.e524a839fda16p-19 - 1), 5e-15)
})

test_that("The hat dominates the Poisson probabilities and the squeeze is inside the acceptance region", {
  worst <- sapply(c(seq(10, 60, by = 0.05), 10^seq(1.8, 9.6, by = 0.1)), function(lam) {
    h <- as.list(lagrangedist:::poisson_hat_test_cpp(lam))
    k <- unique(floor(lam + sqrt(lam) * seq(-9, 14, length.out = 700)))
    k <- k[k >= 0]
    # s = 1/2 - |u| at the ends of the interval of u that gives k, from b s^2 + (|t| + 2 a - b / 2) s - a = 0
    s_at <- function(t) {
      m <- abs(t) + 2 * h$a - h$b / 2
      root <- sqrt(m^2 + 4 * h$a * h$b)
      ifelse(m > 0, 2 * h$a / (m + root), (root - m) / (2 * h$b))
    }
    lo <- k - lam - h$center
    s1 <- s_at(lo)
    s2 <- s_at(lo + 1)
    s_min <- pmin(s1, s2)
    s_max <- ifelse(lo < 0 & lo + 1 > 0, 0.5, pmax(s1, s2))
    ratio <- function(s) exp(dpois(k, lam, log = TRUE)) * (h$a / s^2 + h$b) / h$hat
    quick <- s_min < h$s.reject
    # Each entry is non-positive for a valid sampler
    c(hat = max(ratio(s_min)) - 1, squeeze = max((h$squeeze - ratio(s_max))[s_max >= h$s.accept]),
      reject = if (any(quick)) max((ratio(s_min) / s_min)[quick]) - 1 else -1)
  })
  expect_lt(max(worst["hat", ]), 0)
  expect_lt(max(worst["squeeze", ]), 0)
  expect_lt(max(worst["reject", ]), 0)
})

test_that("Entries of the alias table equal to 1 up to rounding are taken as 1", {
  # Binomial laws with prob 1/2: 2^size times the scaled probabilities are integers, so the pairing is exact
  for (size in 1:31) {
    v <- choose(size, 0:size) * (size + 1)
    one <- 2^size
    alias <- numeric(size + 1)
    small <- which(v < one)
    large <- which(v >= one)
    while (length(small) && length(large)) {
      l <- small[length(small)]
      g <- large[length(large)]
      small <- small[-length(small)]
      large <- large[-length(large)]
      alias[l] <- g - 1
      v[g] <- v[g] + v[l] - one
      if (v[g] < one) small <- c(small, g) else large <- c(large, g)
    }
    v[c(small, large)] <- one
    tab <- lagrangedist:::alias_table_test_cpp(size, 0.5, 0, 0)
    expect_identical(tab$prob == 1, v == one)
    expect_equal(tab$alias[v < one], alias[v < one])
    expect_lt(max(abs(tab$prob - v / one)), 1e-13)
  }
})

test_that("Variates at the limits of their parameters", {
  set.seed(1)
  for (a in c(0, 5e-324, 1e-300)) {
    expect_identical(variate(100, 3L, a), numeric(100))
    expect_identical(variate(100, 4L, a, 0.5), numeric(100))
  }
  expect_identical(variate(100, 2L, 1e-300), numeric(100))
  # A mean above 4e9 cannot give an int
  for (a in c(4.1e9, 1e15, Inf, NaN)) expect_identical(variate(5, 3L, a), rep(-1, 5))
  for (a in c(1e15, Inf)) expect_identical(variate(5, 4L, a, 0.5), rep(-1, 5))
  # Shape 1e15: one standard deviation is 3.2e-8 of the mean
  expect_lt(max(abs(variate(1000, 2L, 1e15) / 1e15 - 1)), 7 * 1e15^-0.5)
})

test_that("Generators at the limits of their parameters", {
  set.seed(1)
  for (beta in c(0, 0.3, 0.7)) {
    expect_identical(rlkd(0, 3, 4, beta), integer(0))
    expect_identical(rzilkd(0, 3, 4, beta, 0.2), integer(0))
    expect_identical(rlkd(50, 0, 4, beta), integer(50))
    expect_identical(rlkd(50, 1e-300, 4, beta, method = "branching"), integer(50))
    expect_warning(z <- rlkd(3, 1e15, 4, beta), "NAs produced")
    expect_identical(z, rep(NA_integer_, 3))
    for (v in c(NaN, Inf)) {
      expect_warning(z <- rlkd(2, c(v, 0), 4, beta), "NAs produced")
      expect_identical(z, c(NA, 0L))
    }
    expect_identical(rzilkd(50, 30, 4, beta, 1), integer(50))
  }
  expect_identical(rqpd2(0, 10, 0.3), integer(0))
  expect_identical(rqbd2(0, 10, 0.3), integer(0))
  expect_true(all(rlkd(2000, 30, 4, 0.3, truncate = TRUE, t.cap = 12) <= 12))
})

test_that("The stream does not depend on the number of threads", {
  draw <- function(f, ...) {
    set.seed(5)
    f(3000, ...)
  }
  for (th in list(c(3, 4, 0.7), c(40, 3, 0), c(500, 2, 0.3), c(3, 2, 0.3), c(8, 0.6, 0))) {
    for (k in c(2L, 5L)) {
      expect_identical(draw(rlkd, th[1], th[2], th[3], truncate = TRUE, n.threads = 1L),
                       draw(rlkd, th[1], th[2], th[3], truncate = TRUE, n.threads = k))
      expect_identical(draw(rzilkd, th[1], th[2], th[3], 0.3, truncate = TRUE, t.cap = 9L, n.threads = 1L),
                       draw(rzilkd, th[1], th[2], th[3], 0.3, truncate = TRUE, t.cap = 9L, n.threads = k))
    }
  }
  for (m in c("alias", "inversion")) {
    expect_identical(draw(rqpd2, 20, 0.4, 0.05, 0.08, method = m, n.threads = 1L),
                     draw(rqpd2, 20, 0.4, 0.05, 0.08, method = m, n.threads = 4L))
  }
})

test_that("The streams are the same on every platform", {
  first <- function(f, ...) {
    set.seed(4)
    z <- f(1000, ...)
    c(z[1:8], sum(z))
  }
  expect_identical(first(rlkd, 3, 4, 0.7),
                   c(0L, 0L, 3L, 2L, 0L, 7L, 1L, 7L, 2932L))
  expect_identical(first(rlkd, 0.5, 2, 0, method = "branching"),
                   c(0L, 0L, 6L, 1L, 0L, 1L, 0L, 0L, 501L))
  expect_identical(first(rlkd, 40, 3, 0),
                   c(25L, 37L, 48L, 54L, 33L, 48L, 41L, 35L, 39919L))
  expect_identical(first(rlkd, 500, 2, 0.3),
                   c(438L, 468L, 518L, 489L, 464L, 534L, 497L, 534L, 500274L))
  expect_identical(first(rlkd, 30, 40, -5),
                   c(2L, 2L, 16L, 20L, 76L, 68L, 26L, 46L, 31526L))
  expect_identical(first(rlkd, 3, 2, 0.3),
                   c(1L, 1L, 10L, 6L, 1L, 4L, 4L, 3L, 2974L))
  expect_identical(first(rlkd, 8, 0.6, 0, truncate = TRUE),
                   c(6L, 7L, 13L, 10L, 6L, 10L, 9L, 9L, 8011L))
  expect_identical(first(rzilkd, 40, 3, 0.4, 0.3),
                   c(0L, 0L, 43L, 44L, 0L, 38L, 42L, 36L, 28876L))
  expect_identical(first(rzilkd, 2, 0.6, 0, 0.3, truncate = TRUE),
                   c(0L, 0L, 2L, 1L, 0L, 2L, 1L, 2L, 1418L))
  expect_identical(first(rqpd2, 20, 0.4, 0.05, 0.08),
                   c(12L, 0L, 6L, 5L, 17L, 4L, 15L, 8L, 7651L))
  expect_identical(first(rqpd2, 3, 0.5, method = "alias"),
                   c(2L, 2L, 1L, 1L, 3L, 1L, 1L, 2L, 1487L))
  expect_identical(first(rqpd2, 20, 0.4, 0.05, 0.08, method = "inversion"),
                   c(9L, 0L, 5L, 4L, 13L, 4L, 11L, 15L, 7750L))
  expect_identical(first(rqbd2, 10, 0.3, 0.05),
                   c(6L, 0L, 3L, 3L, 8L, 1L, 2L, 3L, 2951L))
})

test_that("The variates of each sampler are the same on every platform", {
  draw <- function(...) {
    set.seed(6)
    variate(...)
  }
  expect_identical(draw(6, 0L), c(0x1.e16bf1c61b024p-1, 0x1.f890b6ec24109p-1, 0x1.68a35510175c8p-3,
    0x1.f50958e450297p-1, 0x1.979a9342173dap-2, 0x1.555bf8af44938p-1))
  expect_identical(draw(6, 1L), c(-0x1.02e60778962aep+0, 0x1.ff11efdbb0024p-2, -0x1.7fb8aa2b2ce67p+0,
    0x1.6cd98bdea9e85p-1, 0x1.b1b02b278ce3ep-4, -0x1.2aa77af4e5bf8p-3))
  expect_identical(draw(6, 2L, 0.3), c(0x1.0fa7ce8e3b848p-3, 0x1.4ebec026f3a62p-5, 0x1.08e1d86c5d3ddp-2,
    0x1.4d337876540b1p-3, 0x1.675d2d0515463p-7, 0x1.207fbbe44913bp+1))
  expect_identical(draw(6, 2L, 4.5), c(0x1.3655088bffff1p+1, 0x1.e859e0e471934p+2, 0x1.73035ce0fc22bp+2,
    0x1.5e6a7878ef3e3p+2, 0x1.f9962ebb977f2p+1, 0x1.6fe0409b09204p+3))
  expect_identical(draw(6, 2L, 1e9), c(0x1.dcd26899771a3p+29, 0x1.dcdb98407d6e9p+29, 0x1.dcd910311da73p+29,
    0x1.dcd890c8f4f7ep+29, 0x1.dcd5e52be890cp+29, 0x1.dcdfd42610f57p+29))
  z <- draw(20000, 3L, 3)
  expect_identical(z[1:8], c(6, 7, 1, 7, 2, 4, 3, 4))
  expect_identical(sum(z), 60031)
  z <- draw(20000, 3L, 9.9)
  expect_identical(z[1:8], c(15, 17, 7, 17, 9, 11, 11, 13))
  expect_identical(sum(z), 197969)
  z <- draw(20000, 3L, 10.5)
  expect_identical(z[1:8], c(9, 10, 12, 10, 10, 12, 10, 9))
  expect_identical(sum(z), 209965)
  z <- draw(20000, 3L, 50)
  expect_identical(z[1:8], c(48, 53, 49, 52, 50, 50, 52, 50))
  expect_identical(sum(z), 1000418)
  z <- draw(20000, 3L, 1e5)
  expect_identical(z[1:8], c(99908, 100116, 99953, 100103, 100089, 99991, 99985, 100108))
  expect_identical(sum(z), 2000008553)
  z <- draw(20000, 4L, 0.3, 0.9)
  expect_identical(z[1:8], c(1, 1, 3, 1, 20, 4, 8, 0))
  expect_identical(sum(z), 55581)
  z <- draw(20000, 4L, 40, 0.5)
  expect_identical(z[1:8], c(39, 32, 41, 32, 47, 52, 43, 40))
  expect_identical(sum(z), 799241)
})
