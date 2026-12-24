# Reference values: central differences of the exact log-probability on its support, in arithmetic with at
# least 100 digits. Columns y, mu, phi, beta (and t_cap), the score in (mu, phi, beta) and the Hessian
# entries (mumu, muphi, mubeta, phiphi, phibeta, betabeta).
deriv <- function(y, mu, phi, beta, t_cap = -1L) {
  lagrangedist:::lkd_deriv_test_cpp(as.integer(y), mu, phi, beta, TRUE, as.integer(t_cap))
}

expect_derivatives <- function(x, cap = FALSE, tolerance = 1e-11) {
  for (i in seq_len(nrow(x))) {
    r <- x[i, ]
    d <- deriv(r[1], r[2], r[3], r[4], if (cap) r[5] else -1L)
    ref <- r[-seq_len(if (cap) 5L else 4L)]
    got <- c(d$grad, d$hess[c(1, 2, 3, 5, 6, 9)])
    expect_true(d$valid)
    expect_identical(d$hess, t(d$hess))
    expect_lt(max(abs(got - ref) / pmax(1, abs(ref))), tolerance)
  }
}

test_that("the derivatives use the support of the value when the last factor is below rounding", {
  x <- matrix(c(
    3, 1.2304646480521952, 0.9285088764685662, 0.5, 1.451966566705602, 0.07024440563577573, 0.3586729184425556,
      -2.126360536910798, -1.7373201759973, -0.6529710942069727,
      -1.718103686948991, -0.6340725765595848, 1.618187433686155,
    0, 1.8080128944156524, 0.09420101407374958, 0.99, -1.869384076493628, 11.02227746683755, 17.85944490956991,
      0.9738050873464655, 28.91148859190949, 200.0528357469059,
      253.273119887948, 3121.764897610926, 26975.84502479086,
    2, 0.24797738374156558, 0.37586733647523063, -5.0, 4426618338586138.0, 1.031685210462326e+16, -461639014449240.7,
      -1.959494991550708e+31, -4.566876672280631e+31, 2.04349972716784e+30,
      -1.064374373486695e+32, 4.762661437796859e+30, -2.131105796616665e+29
  ), ncol = 13, byrow = TRUE)
  expect_derivatives(x)
  for (i in seq_len(nrow(x))) {
    d <- deriv(x[i, 1], x[i, 2], x[i, 3], x[i, 4])
    expect_equal(d$ll, dlkd(x[i, 1], x[i, 2], x[i, 3], x[i, 4], log = TRUE, truncate = TRUE), tolerance = 1e-14)
  }
})

test_that("the Hessian keeps its digits when the last probability is close to zero", {
  expect_derivatives(matrix(c(
    1, 0.9534541922442384, 0.23099886249231089, 0.99, -0.1106014516604589, -2.07291945199103, -62.47355398970618,
      -0.8863761863530292, 3.821164837654516, 50.00020837836756,
      30.85769754026881, 450.2816402662725, 1745.149530650891,
    0, 0.8059293851261767, 0.6017432328815999, 0.5, -1.2827344694061, 0.8035992310190431, 0.09420126524041523,
      0.0245369807560915, 1.183571630526799, 0.06754712661760004,
      -1.574851144022672, -0.218132201049287, 0.31445710734301
  ), ncol = 13, byrow = TRUE))
})

test_that("derivatives in beta are accurate at beta = 0 next to a support change", {
  expect_derivatives(matrix(c(
    8, 3.75, 0.2822265625002823, 0.0, 3293561674391.348, 24798582018918.04, 0,
      -1.549649786147169e+24, -1.166795133098461e+25, 0,
      -8.78528100215312e+25, 0, -1.749409328890953e+24,
    7, 3.75, 0.2822265625002823, 0.0, 11.18428243847441, 61.08967564423831, 0,
      -27.37746980068351, -176.5649717999964, 0,
      -1233.072933341675, 0, -12.25432313292494,
    2, 3.75, 0.2822265625002823, 0.0, -1.260162005919316, 2.961806273072016, 0,
      -0.1972228873198884, 3.099806702480559, 0,
      -20.07234629489306, 0, 0.03554614800583322,
    6, 3.75, 0.2154, 0.0, 7.464572425531872, 35.27438087932852, 0,
      -17.56320061306113, -108.0969150026009, 0,
      -728.5703291388877, 0, -2.427797742790659
  ), ncol = 13, byrow = TRUE))
})

test_that("derivatives are accurate for means close to zero", {
  expect_derivatives(matrix(c(
    0, 1e-30, 1.6, 0.5, -0.7749706921716246, 0, 0,
      0.000125679541101658, 0.2423573776620102, 0.08832084094451955,
      0, 0, 0,
    1, 1e-30, 1.6, 0.5, 9.999999999999999e+29, -0.554675658460056, -0.3162296214769667,
      -9.999999999999998e+59, 0.2423573776620102, 0.08832084094451955,
      0.4223521798063025, 0.02775573241148374, -1.510043621164312,
    2, 1e-30, 1.6, 0.5, 9.999999999999999e+29, 0.1178521153064011, 0.6765577514210138,
      -9.999999999999998e+59, -1.553686128734388, -1.827458899211638,
      -1.044824977026714, -1.141850872774631, 1.811472237983691,
    0, 1e-30, 0.8, -3.0, -1.10526946652875, 0, 0,
      0.2421875794487666, 0.8670915516000772, -0.01948417527156415,
      0, 0, 0,
    0, 1e-09, 0.25, 0.0, -5.436563627361866, 3.26193817641712e-8, 0,
      29.55622407435401, 32.61938158683385, 0,
      -3.696863255965829e-7, 0, 1.812187875787289e-9
  ), ncol = 13, byrow = TRUE))
})

test_that("derivatives with a truncation point are those of the law restricted to it", {
  expect_derivatives(matrix(c(
    0, 1e-08, 3.0, 0.6, 2, -0.4561458886810298, 1.086562665317443e-9, 1.465740545692295e-9,
      0.08819942918507471, 0.1086562663473021, 0.1465740544717013,
      -6.456692598442391e-10, -2.721421309671239e-10, 7.526674658289888e-9,
    2, 1e-08, 3.0, 0.6, 2, 100000000.0890932, -0.1707992424426696, 0.1670915904810103,
      -1.0e+16, -0.08131211714235682, -0.4640386067450595,
      0.02459010752860451, -0.1685411985903265, -0.004644529289538562,
    3, 3.4, 1.2, 0.0, 3, 0.2778211905987877, -0.4265798756223467, 0,
      -0.1433641349996369, 0.01665831226635376, 0,
      0.2972845712751423, 0, -0.04262021129913039,
    1, 3.4, 0.7, 0.0, 2, -0.1941492674573515, 0.6739627770871515, 0,
      0.02749813223434876, 0.2279372277843912, 0,
      -1.999767608183912, 0, 0.06890115177327832
  ), ncol = 14, byrow = TRUE), cap = TRUE)
})

test_that("derivatives are accurate when one count has nearly all the mass", {
  # The scaled error is absolute where the reference is below 1; entries below 1e-25 are set to 0
  expect_derivatives(matrix(c(
    1, 1e-09, 1e-06, 0.0, 0, 0, 0,
      0, 0, 0,
      0, 0, 0,
    1, 1e-06, 0.0001, 0.0, 0, 0, 0,
      0, 0, 0,
      0, 0, 0,
    1, 1e-30, 0.001, 0.0, 9.999999999999993e+29, -16311.38830084189, 0,
      -9.999999999999998e+59, 1.027528378403204e+19, 0,
      24217082.45126266, 0, -2.801898050140314,
    1, 4.439517111123706e-268, 3.8573093338838075e-07, 0.658626714865677, 0, 0, 0,
      -8.281507648736082e+132, 0, 0,
      0, 0, 0,
    10, 10.444296429064321, 0.007720155262675119, 0.8998205192084424, -13.16727408320538, -476.3924529111401, -0.008425863588390731,
      11.22030353531111, 4740.799701508196, -137.3712049374014,
      356549.7772452227, -4969.726967966037, -182.2634655144336,
    11, 10.444296429064321, 0.007720155262675119, 0.8998205192084424, 385408096356.911, 13871007001921.92, -958415132.3501745,
      -1.485394007428658e+23, -5.345998403485434e+24, 3.693809557108786e+20,
      -1.924048352643896e+26, 1.32941831569487e+22, -9.185542603571598e+17
  ), ncol = 13, byrow = TRUE), tolerance = 1e-10)
  # P(1) = 1 to double precision, so the derivatives of log P(1) are zero
  d <- deriv(1, 1e-9, 1e-6, 0)
  expect_lt(max(abs(c(d$grad, d$hess))), 1e-100)
})

test_that("the score has mean zero on every support", {
  # Supports that end at 1, at a tie (binomial) and next to a support change, on both sides of beta = 0
  p <- list(c(0.25, 0.25, 0), c(5, 0.5, 0.5), c(5, 0.5, -1), c(1.2304646480521952, 0.9285088764685662, 0.5),
            c(0.9534541922442384, 0.23099886249231089, 0.99), c(3.75, 0.2822265625002823, 0))
  for (v in p) {
    end <- deriv(0, v[1], v[2], v[3])$t.used
    y <- 0:end
    f <- dlkd(y, v[1], v[2], v[3], truncate = TRUE)
    d <- lapply(y, function(k) deriv(k, v[1], v[2], v[3]))
    expect_true(all(vapply(d, `[[`, logical(1), "valid")))
    U <- vapply(d, `[[`, numeric(3), "grad")
    size <- sum(abs(U) %*% f)
    expect_lt(max(abs(U %*% f)), 1e-12 * max(1, size))
  }
  expect_derivatives(matrix(c(
    10, 5.0, 0.5, 0.5, 4.471806795634921, 20.35918729658309, -4.35888065976612,
      -6.197550104765485, -35.05845824578957, 13.97733546059544,
      -216.0046452898764, 69.88500007485312, -45.18621821156902,
    1, 0.25, 0.25, 0.0, 1.695532460936684, -2.543298691405025, 0,
      -10.68942936140346, 5.860949276485092, 0,
      4.772835772765831, 0, -0.1412943717447236
  ), ncol = 13, byrow = TRUE))
  # Outside the support the probability is zero
  d <- deriv(2, 0.25, 0.25, 0)
  expect_false(d$valid)
  expect_identical(d$ll, -Inf)
})

test_that("lkd_is_truncated decides the regime on the supplied values", {
  eps <- .Machine$double.eps
  expect_identical(lkd_is_truncated(c(1, 1 - eps / 2, 1 + eps)), c(FALSE, TRUE, FALSE))
  expect_identical(lkd_is_truncated(c(2, 2 * (1 - eps / 2)), rep(c(0.5, -1), each = 2)), c(FALSE, TRUE, FALSE, TRUE))
  # The rounded minimum is on either side of the exact one
  beta <- c(0.1, 0.3, 0.45, 0.7, -0.3, -2.2)
  phi <- pmax(1 - beta, 1 / (1 - beta))
  expect_identical(lkd_is_truncated(phi, beta), is.finite(qlkd(1, 3, phi, beta, truncate = TRUE)))
  expect_identical(lkd_is_truncated(c(NA, NaN, Inf, 1), c(0, 0, 0, NA)), c(NA, NA, FALSE, NA))
  expect_identical(lkd_is_truncated(numeric(0)), logical(0))
  expect_warning(z <- lkd_is_truncated(c(-1, 0, 2, 2), c(0, 0, 1, -Inf)), "NAs produced")
  expect_identical(z, rep(NA, 4))
})

test_that("lkd_support_end gives the last count with positive probability", {
  expect_identical(lkd_support_end(5, 0.5, c(0.5, -1)), c(10, 10))
  expect_identical(lkd_support_end(c(3, 0, 3, 3), c(1, 0.5, Inf, 0.25)), c(Inf, 0, 0, 5))
  mu <- c(0.05, 0.7, 3.2, 12)
  g <- expand.grid(mu = mu, r = c(0.1, 0.5, 0.95), beta = c(-4, -0.3, 0, 0.6))
  phi <- g$r * pmax(1 - g$beta, 1 / (1 - g$beta))
  end <- lkd_support_end(g$mu, phi, g$beta)
  expect_true(all(dlkd(end, g$mu, phi, g$beta, truncate = TRUE, log = TRUE) > -Inf))
  expect_identical(dlkd(end + 1, g$mu, phi, g$beta, truncate = TRUE), numeric(nrow(g)))
  expect_identical(end, qlkd(1, g$mu, phi, g$beta, truncate = TRUE))
  # Beyond the integers held by a double the end is a double
  expect_gt(lkd_support_end(5, 1 - 2^-53), 2^53)
  expect_identical(lkd_support_end(c(NA, 1, 1), c(1, NaN, 1), c(0, 0, NA)), rep(NA_real_, 3))
  expect_identical(lkd_support_end(numeric(0)), numeric(0))
  expect_warning(z <- lkd_support_end(c(-1, Inf, 1, 1), c(0.5, 0.5, 0, 1), c(0, 0, 0, 1)), "NaNs produced")
  expect_identical(z, rep(NaN, 4))
})

test_that("the support at phi = 1 ends near 2 mu / |beta| for beta below 2^-800", {
  # Ends in rational arithmetic, rounded up to a double
  g <- data.frame(mu = rep(c(1, 0.7, 3e20), each = 2), beta = c(3 * 2^-900, -1e-280))
  end <- c(0x1.5555555555556p+899, 0x1.1a0fc668aac71p+931, 0x1.ddddddddddddep+898, 0x1.8ae2e29288b03p+930,
           0x1.5af1d78b58c40p+967, 0x1.1eb2d66005835p+999)
  expect_identical(lkd_support_end(g$mu, 1, g$beta), end)
  expect_identical(qlkd(1, g$mu, 1, g$beta, truncate = TRUE), end)
  # At m = 2 mu / |beta| the end is m - 511, m + 1537 and, where the sign rests on beta^2, m
  mu <- c(1024, 1024, 4)
  beta <- c(1, -1, 1) * 2^-900
  lp <- dlkd(2 * mu * 2^900, mu, 1, beta, truncate = TRUE, log = TRUE)
  expect_identical(is.finite(lp), c(FALSE, TRUE, TRUE))
})

test_that("a log-probability that cannot be formed gives NaN with a warning, not a bound", {
  # The first count is inside the support, but its smallest factor is below the smallest subnormal number
  x <- c(0x1.ccbcc676d1008p+834, 0x1.596cf2b917025p+949)
  mu <- c(0x1.1ff5fc0a42a05p-236, 0x1.596cf2b917025p-122)
  beta <- c(-20, -16) * 2^-1074
  expect_warning(d <- dlkd(x, mu, 1, beta, truncate = TRUE), "NaNs produced")
  expect_warning(z <- dzilkd(x, mu, 1, beta, pi = 0.5, truncate = TRUE), "NaNs produced")
  expect_identical(c(d, z), rep(NaN, 4))
  # The normalizer is not resolved
  m <- 2^110
  expect_warning(p <- pzilkd(m, m, 1e-31, 0, pi = 0.5, truncate = TRUE), "NaNs produced")
  expect_identical(p, NaN)
  expect_identical(pzilkd(m, m, 1e-31, 0, pi = 1, truncate = TRUE), 1)
})

test_that("the quantile at p = 1 is the support end, also where that is NaN", {
  mu <- c(4, 2^110, 5)
  phi <- c(1, 1e-31, 0.5)
  beta <- c(2^-1023, 0, 0)
  expect_warning(end <- lkd_support_end(mu, phi, beta), "NaNs produced")
  expect_warning(q <- qlkd(1, mu, phi, beta, truncate = TRUE), "NaNs produced")
  expect_warning(u <- qlkd(0, mu, phi, beta, lower.tail = FALSE, truncate = TRUE), "NaNs produced")
  # The first end is above the largest double, the third is the last m with (m - 5)^2 < m^2 / 2
  expect_identical(end[c(1, 3)], c(NaN, 17))
  expect_identical(q, end)
  expect_identical(u, end)
})

test_that("the support end at phi = 1 is found where beta^2 leaves the range of products", {
  k <- c(518, 700, 790)
  # At m = 2 mu / beta with mu = 4 only beta^2 decides that m is inside
  expect_true(all(is.finite(dlkd(2^(k + 3), 4, 1, 2^-k, truncate = TRUE, log = TRUE))))
  # Ends in rational arithmetic, rounded up to a double
  expect_identical(lkd_support_end(0x1.3534322c39bc1p-39, 1, 0x1.34775dd133937p-781), 0x1.009cb64337630p+743)
})
