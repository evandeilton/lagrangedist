# Doubles with 15 or more digits, and powers of ten that an exact comparison depends on, are written in
# hexadecimal, which R reads exactly on every platform.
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
    3, 0x1.3affbb2e44b13p+0, 0x1.db6583f4f4d61p-1, 0.5, 0x1.73b414b6e2ce8p+0, 0x1.1fb8990eebfd9p-4, 0x1.6f47f41aafc57p-2,
      -0x1.102c9502c4b87p+1, -1.7373201759973, -0x1.4e523a2db45e7p-1,
      -0x1.b7d5a4aa953b7p+0, -0x1.44a529273a4d9p-1, 0x1.9e41881a7aeebp+0,
    0, 0x1.ced9eedc42f38p+0, 0x1.81d8ec2b260d7p-4, 0.99, -0x1.de8ff470340b2p+0, 0x1.60b67f3bf0290p+3, 0x1.1dc0494e35102p+4,
      0x1.f2969495a9b97p-1, 0x1.ce95750fceda8p+4, 0x1.901b0d497a0a9p+7,
      0x1.fa8bd65eb53f7p+7, 0x1.86387a0a8df6ep+11, 0x1.a57f614e2dc43p+14,
    2, 0x1.fbdb910a8a94ap-3, 0x1.80e35df72ed76p-2, -5.0, 0x1.f73f8cb415c34p+51, 0x1.2538fa872ba4ep+53, -0x1.a3dbb5788058bp+48,
      -0x1.eea565591dbe2p+103, -0x1.2035df3756020p+105, 0x1.9cae75b277205p+100,
      -0x1.4fdb7a27fa373p+106, 0x1.e0e7e9a4dcea9p+101, -0x1.584c784c38793p+97
  ), ncol = 13, byrow = TRUE)
  expect_derivatives(x)
  for (i in seq_len(nrow(x))) {
    d <- deriv(x[i, 1], x[i, 2], x[i, 3], x[i, 4])
    expect_equal(d$ll, dlkd(x[i, 1], x[i, 2], x[i, 3], x[i, 4], log = TRUE, truncate = TRUE), tolerance = 1e-14)
  }
})

test_that("the Hessian keeps its digits when the last probability is close to zero", {
  expect_derivatives(matrix(c(
    1, 0x1.e82b25dbd8a0bp-1, 0x1.d915ee7e8a99ep-3, 0.99, -0x1.c506071c5946ap-4, -0x1.09556cb2c5988p+1, -0x1.f3c9d6ac956d5p+5,
      -0x1.c5d31978adcdfp-1, 0x1.e91beded2cf74p+1, 0x1.90006d401230ep+5,
      0x1.edb9210e5506ep+4, 0x1.c248199394e09p+8, 0x1.b44991e901d4ep+10,
    0, 0x1.9ca2c6c0012fdp-1, 0x1.3417b063a1ae6p-1, 0.5, -1.2827344694061, 0x1.9b715bc0a2947p-1, 0x1.81d92f9730c35p-4,
      0x1.92038e78f5aadp-6, 0x1.2efe8ce59603ep+0, 0x1.14ac4bbc2e8b4p-4,
      -0x1.932971cfa5439p+0, -0x1.bebc186db0818p-3, 0.31445710734301
  ), ncol = 13, byrow = TRUE))
})

test_that("derivatives in beta are accurate at beta = 0 next to a support change", {
  expect_derivatives(matrix(c(
    8, 3.75, 0x1.21000000013ddp-2, 0.0, 0x1.7f6bc96d4bac9p+41, 0x1.68ddeac13660ap+44, 0,
      -0x1.4826aee89866dp+80, -0x1.34d91d17255c7p+83, 0,
      -0x1.22ae397f3238fp+86, 0, -0x1.7273ab749274bp+80,
    7, 3.75, 0x1.21000000013ddp-2, 0.0, 0x1.65e5a448cf30fp+3, 0x1.e8b7a7dd3a02ap+5, 0,
      -0x1.b60a1dc6129cfp+4, -0x1.612143fbd84b3p+7, 0,
      -0x1.3444aaf09b521p+10, 0, -0x1.88236a4450ec9p+3,
    2, 3.75, 0x1.21000000013ddp-2, 0.0, -0x1.4299fa2b15d10p+0, 0x1.7b1c77cbf74a4p+1, 0,
      -0x1.93e997d87e2f6p-3, 0x1.8cc6774d89ad6p+1, 0,
      -0x1.41285496a8d6ep+4, 0, 0x1.2331ace5e1ee0p-5,
    6, 3.75, 0.2154, 0.0, 0x1.ddbb8dfb92193p+2, 0x1.1a31ee9a3ae8ep+5, 0,
      -0x1.1902dea562f49p+4, -0x1.b0633dafbaa68p+6, 0,
      -0x1.6c49008b93bd4p+9, 0, -0x1.36c213914b540p+1
  ), ncol = 13, byrow = TRUE))
})

test_that("derivatives are accurate for means close to zero", {
  expect_derivatives(matrix(c(
    0, 1e-30, 1.6, 0.5, -0x1.8cc8f56478a20p-1, 0, 0,
      0x1.0791b09a130b3p-13, 0x1.f0591098056fep-3, 0x1.69c31d3697431p-4,
      0, 0, 0,
    1, 1e-30, 1.6, 0.5, 0x1.93e5939a08ce9p+99, -0x1.1bfe72a9f2481p-1, -0x1.43d1b2a914831p-2,
      -0x1.3e9e4e4c2f343p+199, 0x1.f0591098056fep-3, 0x1.69c31d3697431p-4,
      0x1.b07d16fea6473p-2, 0x1.c6bffabef7658p-6, -0x1.829238006f236p+0,
    2, 1e-30, 1.6, 0.5, 0x1.93e5939a08ce9p+99, 0x1.e2b8e650162ccp-4, 0x1.5a65c7106ac75p-1,
      -0x1.3e9e4e4c2f343p+199, -0x1.8dbe5fc729bd2p+0, -0x1.d3d458aee5ecep+0,
      -0x1.0b79a6525faa0p+0, -0x1.245056bb79e18p+0, 0x1.cfbca503c07b5p+0,
    0, 1e-30, 0.8, -3.0, -0x1.1af2f09402231p+0, 0, 0,
      0x1.f0000aa9d6bddp-3, 0x1.bbf36c81853cap-1, -0x1.3f3a8de52d76fp-6,
      0, 0, 0,
    0, 1e-09, 0.25, 0.0, -0x1.5bf0a891891c3p+2, 0x1.1832c771dc96dp-25, 0,
      0x1.d8e64b370992dp+4, 0x1.04f47e5559916p+5, 0,
      -0x1.8cf29a78cd8e7p-22, 0, 0x1.f221629188289p-30
  ), ncol = 13, byrow = TRUE))
})

test_that("derivatives in mu keep their digits when phi is far below its minimum", {
  # Ratios phi / phi_min from 1e-7 to 1e-20
  expect_derivatives(matrix(c(
    0, 0x1.e000000000000p+2, 0x1.0873d88ccc7e6p-66, 0x1.3333333333333p-2,
      -0x1.844444396cb0fp+3, 0x1.a870c0b7da12bp+100, 0x1.293f75f40959cp+31,
      0x1.8048d14433445p+4, 0x1.4fdb9217795b6p+39, 0x1.5ddcc9ecf07a8p-29,
      -0x1.3427defd75b31p+167, -0x1.1fbf457367277p+96, 0x1.8f6453246a766p+33,
    3, 0x1.e000000000000p+2, 0x1.b7cdfd9d7bdbbp-34, 0x0.0p+0,
      -0x1.71b95fef9e358p+3, 0x1.c6c07c596e1d8p+50, 0,
      0x1.7e4ff15e2b9b9p+4, 0x1.ffa5c7819432ap+22, 0,
      -0x1.8d0ca198153fap+84, 0, 0x1.046bffe4eaa34p+15,
    1, 0x1.2000000000000p+1, 0x1.19799812dea11p-40, 0x1.3333333333333p-1,
      -0x1.fffed6e6267abp+1, 0x1.aced242c4bd61p+58, 0x1.632b61ae26d71p+17,
      0x1.fffdadccf95bep+3, 0x1.0e35994d15698p+24, 0x1.3e51d4ea27b1cp-16,
      -0x1.24945ead47385p+99, -0x1.43062a3723b0bp+56, 0x1.b8ea81caccd4cp+19,
    2, 0x1.e000000000000p+1, 0x1.6849b86a12b9bp-47, -0x1.8000000000000p+1,
      -0x1.0c30b88c2f691p+1, 0x1.90ce67da747bep+68, -0x1.f95b1c7b9f22cp+17,
      0x1.9d50936d99c05p+1, 0x1.dd7c42ec5a64fp+25, -0x1.933356b45bf24p-24,
      -0x1.ab2f59b08cc6bp+115, 0x1.6713af1cc1784p+63, -0x1.b6e47c0e586adp+14,
    20, 0x1.4c00000000000p+5, 0x1.0c6f7a0b5ed8dp-20, 0x1.ccccccccccccdp-1,
      -0x1.1575fd5c5efd0p+6, 0x1.fad2644025b9cp+32, 0x1.d628a96a3b6e2p+14,
      0x1.eef3cd8d7671dp+6, 0x1.fe0b50f65719bp+21, 0x1.09e9f956cbd23p+5,
      -0x1.6a6c0317bcd63p+53, -0x1.bfe4917c251b4p+33, 0x1.5e2e75bc2633cp+18,
    0, 0x1.8000000000000p-2, 0x1.2725dd1d243acp-60, 0x1.0000000000000p-1,
      -0x1.5555555555555p+1, 0x1.956cde3ee880ap+88, 0x1.ac922a78c25c0p+26,
      0x1.c71c71c71c71cp+2, 0, 0,
      -0x1.07bcdea963ae2p+149, -0x1.73b9de92e2db5p+85, 0x1.fa46ab9ebccf5p+28
  ), ncol = 13, byrow = TRUE), tolerance = 1e-12)
  d <- deriv(0, 3.5, 1e-24, 0.3)
  expect_true(d$valid)
  expect_lt(abs(d$grad[1] / -0x1.124924924270dp+2 - 1), 1e-13)
  expect_lt(abs(d$hess[1, 2] / 0x1.62d08011d2b58p+43 - 1), 1e-12)
  # All the mass is at 1, for a mean whose reciprocal overflows
  d <- deriv(1, 1e-310, 1e-10, 0)
  expect_true(d$valid)
  expect_identical(c(d$grad, d$hess), numeric(12))
})

test_that("derivatives with a truncation point are those of the law restricted to it", {
  expect_derivatives(matrix(c(
    0, 1e-08, 3.0, 0.6, 2, -0x1.d317e8685c096p-2, 0x1.2aac0cdbca267p-30, 0x1.92e6524d3616ep-30,
      0x1.6943cdfe0320fp-4, 0x1.bd0e5a67795b2p-4, 0x1.2c2f04932f446p-3,
      -0x1.62f5deb44dd7ep-31, -0x1.2b3933319fde0p-32, 0x1.029d5497dc641p-27,
    2, 1e-08, 3.0, 0.6, 2, 0x1.7d784005b3b3fp+26, -0x1.5dcbfe43c860fp-3, 0x1.56341da46ba6cp-3,
      -1.0e+16, -0x1.4d0def3e51b05p-4, -0x1.db2cefc034ab8p-2,
      0x1.92e262e8fd9edp-6, -0x1.592c20bfcaf1ap-3, -0x1.3062456764d39p-8,
    3, 3.4, 1.2, 0.0, 3, 0x1.1c7d287f07c1fp-2, -0x1.b4d15adbb80a5p-2, 0,
      -0x1.259c1879f1312p-3, 0x1.10ee0698feb0ap-6, 0,
      0x1.306b5ddcedb02p-2, 0, -0x1.5d250fb5b53eep-5,
    1, 3.4, 0.7, 0.0, 2, -0x1.8d9e21922c678p-3, 0x1.5911a62c9f0e0p-1, 0,
      0x1.c28786a97276dp-6, 0x1.d2d0c0d6ffb81p-3, 0,
      -0x1.fff0c51cc002ep+0, 0, 0x1.1a3818185e0e4p-4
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
    1, 1e-30, 0.001, 0.0, 0x1.93e5939a08ce5p+99, -0x1.fdbb1b3d78c77p+13, 0,
      -0x1.3e9e4e4c2f343p+199, 0x1.1d324852531f7p+63, 0,
      0x1.7185fa7385f32p+24, 0, -0x1.66a498660a16bp+1,
    1, 0x1.d51313e2016b4p-889, 0x1.9e2ce95f7e244p-22, 0x1.513785513d70ap-1, 0, 0, 0,
      -0x1.755aba92f2e83p+441, 0, 0,
      0, 0, 0,
    10, 0x1.4e37ad2511f27p+3, 0x1.f9f2b65f8c20ap-8, 0x1.ccb5466c8a3d7p-1, -0x1.a55a4f2d9abc5p+3, -0x1.dc6477cb42911p+8, -0x1.14194446beb90p-7,
      0x1.670cb9ffeb574p+3, 0x1.284ccb93cf044p+12, -0x1.12be0e92d4816p+7,
      0x1.5c3171be62bf2p+18, -0x1.369ba1a92975ep+12, -0x1.6c86e4f3b03b7p+7,
    11, 0x1.4e37ad2511f27p+3, 0x1.f9f2b65f8c20ap-8, 0x1.ccb5466c8a3d7p-1, 0x1.66f0736193a4ep+38, 0x1.93b30e3da83d7p+43, -0x1.c90208e2cd285p+29,
      -0x1.f745648dc2986p+76, -0x1.1b03c9ddba224p+82, 0x1.40630c627a537p+68,
      -0x1.3e4e9e09fe4edp+87, 0x1.6856ed2cd2663p+73, -0x1.97eb877570537p+59
  ), ncol = 13, byrow = TRUE), tolerance = 1e-10)
  # P(1) = 1 to double precision, so the derivatives of log P(1) are zero
  d <- deriv(1, 1e-9, 1e-6, 0)
  expect_lt(max(abs(c(d$grad, d$hess))), 1e-100)
})

test_that("the score has mean zero on every support", {
  # Supports that end at 1, at a tie (binomial) and next to a support change, on both sides of beta = 0
  p <- list(c(0.25, 0.25, 0), c(5, 0.5, 0.5), c(5, 0.5, -1), c(0x1.3affbb2e44b13p+0, 0x1.db6583f4f4d61p-1, 0.5),
            c(0x1.e82b25dbd8a0bp-1, 0x1.d915ee7e8a99ep-3, 0.99), c(3.75, 0x1.21000000013ddp-2, 0))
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
    10, 5.0, 0.5, 0.5, 0x1.1e32152152152p+2, 0x1.45bf3b2dbf689p+4, -0x1.16f7e69637316p+2,
      -0x1.8ca4a931d2812p+2, -0x1.1877b8f4eec83p+5, 0x1.bf4655040f4ffp+3,
      -0x1.b00260de10330p+7, 0x1.178a3d75a9ce9p+6, -0x1.697d5ff944de5p+5,
    1, 0.25, 0.25, 0.0, 0x1.b20e6a55078a6p+0, -0x1.458acfbfc5a7ap+1, 0,
      -0x1.560fce2a04293p+3, 0x1.7719cafe812c6p+2, 0,
      0x1.3176242c4d520p+2, 0, -0x1.215ef18e0506cp-3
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
  # Ends in rational arithmetic, rounded up to a double; the second beta is the double nearest to 1e-280
  g <- data.frame(mu = rep(c(1, 0.7, 3e20), each = 2), beta = c(3 * 2^-900, -0x1.d0b15a491eb84p-931))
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

test_that("dlkd is correct where A(y) is below the smallest subnormal number", {
  # Each count is the last double of its support. References from the product formula in multiple precision
  x <- c(0x1.ccbcc676d1008p+834, 0x1.596cf2b917025p+949)
  mu <- c(0x1.1ff5fc0a42a05p-236, 0x1.596cf2b917025p-122)
  beta <- c(-20, -16) * 2^-1074
  expect_silent(lp <- dlkd(x, mu, 1, beta, truncate = TRUE, log = TRUE))
  expect_lt(max(abs(lp / c(-0x1.4d9ac8f1c8abbp+844, -0x1.f45f75b409236p+958) - 1)), 2e-15)
  expect_silent(d <- c(dlkd(x, mu, 1, beta, truncate = TRUE), dzilkd(x, mu, 1, beta, pi = 0.5, truncate = TRUE)))
  expect_identical(d, rep(0, 4))
})

test_that("a probability that cannot be formed gives NaN with a warning, not a bound", {
  # The normalizer is not resolved
  m <- 2^110
  expect_warning(d <- dlkd(m, m, 1e-31, 0, truncate = TRUE), "NaNs produced")
  expect_warning(z <- dzilkd(m, m, 1e-31, 0, pi = 0.5, truncate = TRUE), "NaNs produced")
  expect_identical(c(d, z), rep(NaN, 2))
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
  # Ends in rational arithmetic, rounded up to a double; the second beta is the double nearest to 1e-280
  expect_identical(lkd_support_end(0x1.3534322c39bc1p-39, 1, 0x1.34775dd133937p-781), 0x1.009cb64337630p+743)
})

test_that("derivatives are accurate over supports of millions of counts", {
  # Log-probability, score and Hessian in 60-digit arithmetic: end terms, and Euler-Maclaurin sums between them
  x <- matrix(c(
    3, 0x1.4p+2, 0x1.86a0e795fp+16, -0x1.86ap+16,
      -0x1.60158b8949f72p+3, 0x1.99651a600e907p-3, -0x1.4f795de6c13c6p-18,
      0x1.4f4ad4f548439p-18, -0x1.47ae148c0eef5p-5,
      0x1.133bc803c6502p-31, -0x1.b888128aacd0bp-32, 0x1.b7aa2221e7150p-35,
      0x1.20b4421b506bdp-48, 0x1.b736e6354b7c1p-35,
    1, 0x1.8p-1, 0x1.312d01fb3b4cp+23, -0x1.312dp+23,
      -0x1.067e12276fd90p+4, 0x1.55553a4aa9f68p+0, -0x1.ad7f3239816a1p-25,
      0x1.ad7edbaf08f6bp-25, -0x1.c71c71c71c71cp+0,
      0x1.6af27ca2f163dp-44, -0x1.3de94a9d11485p-44, 0x1.6849c201f3d25p-48,
      -0x1.0aaeec8735fafp-70, 0x1.68493589d8438p-48,
    40, 0x1.9p+3, 0x1.ep+26, -0x1.ffffffcp+26,
      -0x1.3d88a14fff704p+4, 0x1.47adf69bccf94p-4, -0x1.111147d4b64b8p-28,
      0x1.ffff37c0de123p-29, -0x1.a36e2eb1c439bp-8,
      0x1.fdce2691d5da0p-52, -0x1.9bd7f423e43d2p-52, 0x1.2345bf291a864p-55,
      -0x1.7985f520e6890p-75, 0x1.fffe502a50cd1p-56,
    2, 0x1.2cp+8, 0x1p+18, 0x1.ffffep-1,
      -0x1.0554086d927bep+3, 0x1.b1afba739ba7dp-9, -0x1.fc398848cb769p-20,
      -0x1.fcd602cceace6p+18, -0x1.74d3bef1da079p-17,
      0x1.9f212d2bc5acep-35, 0x1.594bbd067f8f4p+3, 0x1.fa7f0d7292271p-38,
      -0x1.8a6a318962663p-8, -0x1.fe2aa6b471a7ap+38,
    2, 0x1.4p+1, 0x1.ff8p+23, 0x1.fffffep-1,
      -0x1.0697273c38397p+4, 0x1.99995b06fd837p-2, -0x1.0040082fb86b5p-25,
      -0x1.ffff794605e52p+22, -0x1.47ae147ae14fbp-3,
      0x1.f512254ae19d4p-46, 0x1.b48ce36a70990p+2, 0x1.0080244ea7cabp-49,
      -0x1.b4fa21f2ed545p-24, -0x1.fffff02dad92fp+46
  ), ncol = 14, byrow = TRUE)
  for (i in seq_len(nrow(x))) {
    d <- deriv(x[i, 1], x[i, 2], x[i, 3], x[i, 4])
    expect_true(d$valid)
    expect_lt(max(abs(c(d$ll, d$grad, d$hess[c(1, 2, 3, 5, 6, 9)]) / x[i, -(1:4)] - 1)), 2e-12)
  }
  # The counts with some mass exceed the range in which doubles hold every count
  d <- deriv(3, 5, 1e15, -1e15)
  expect_false(d$valid)
  expect_identical(d$ll, NaN)
})

test_that("derivatives are not valid when counts above the int range matter and cannot be added in blocks", {
  # No blocks at beta = 0, blocks refused next to it, and more than the largest number of blocks
  x <- rbind(c(2147463000, 2147463000, 0.9, 0), c(2147432586, 2147470356, 0.32, -0.001), c(0, 3e9, 3.6, -3))
  for (i in seq_len(nrow(x))) {
    d <- deriv(x[i, 1], x[i, 2], x[i, 3], x[i, 4])
    expect_false(d$valid)
    expect_identical(d$ll, NaN)
  }
})
