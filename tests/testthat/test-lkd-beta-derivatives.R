# Doubles with 15 or more digits are written in hexadecimal, which R reads exactly on every platform.
deriv <- function(y, mu, phi, beta, truncate = FALSE) {
  d <- lagrangedist:::lkd_deriv_test_cpp(y, mu, phi, beta, truncate)
  h <- d$hess
  c(d$grad, h[1, 1], h[1, 2], h[1, 3], h[2, 2], h[2, 3], h[3, 3])
}

# Relative error; an exact 0 must be returned as 0
expect_reference <- function(v, truncate = FALSE, tolerance) {
  got <- deriv(as.integer(v[1]), v[2], v[3], v[4], truncate)
  ref <- v[5:13]
  err <- ifelse(ref == 0, abs(got), abs(got / ref - 1))
  expect_lt(max(err), tolerance, label = paste("error at", paste(v[1:4], collapse = ", ")))
}

test_that("derivatives of the LKD log-PMF agree with multiprecision values", {
  # y, mu, phi, beta; g_mu, g_phi, g_beta, h_mumu, h_muphi, h_mubeta, h_phiphi, h_phibeta, h_betabeta (17 digits)
  ref <- list(
    c(101000L, 1e5, 3, 0.0005,
      0x1.b3a000ea95273p-9, 0x1.8ad8c3c0ce5eap-2, -0x1.3a9834b3ce80bp-24, -0x1.c0146d462f399p-19,
      -0x1.22a059c369e7cp-10, 0x1.c998c74580322p-30, -0x1.40d351062867cp-2, 0x1.29ea21bbea20ap-22,
      -0x1.3373a796aa0b9p-13),
    c(101000L, 1e5, 3, 0.005,
      0x1.b3a0014593eacp-9, 0x1.8ad8c4374a17fp-2, -0x1.8be9f99c67a1ep-21, -0x1.c0146e5390420p-19,
      -0x1.22a05a396f145p-10, 0x1.1ff0bd0749a48p-26, -0x1.40d3517a7d03ep-2, 0x1.76ec20cc27e38p-19,
      -0x1.37a3a8db937adp-13),
    c(101000L, 1e5, 3, 0.05,
      0x1.b3a026827f0b4p-9, 0x1.8ad8f4b3f194fp-2, -0x1.093c8adef89d7p-17, -0x1.c014dc90875b3p-19,
      -0x1.22a08a8595e41p-10, 0x1.81cd17941a2f0p-23, -0x1.40d381159e1cdp-2, 0x1.f658615e2cc28p-16,
      -0x1.65b9b247122f8p-13),
    c(101000L, 1e5, 3, -0.0005,
      0x1.b3a000ea94eb4p-9, 0x1.8ad8c3c0ce10ap-2, 0x1.3a1f7dfac49ddp-24, -0x1.c0146d462e882p-19,
      -0x1.22a059c3699a0p-10, -0x1.c8e93164c6decp-30, -0x1.40d35106281b2p-2, -0x1.2977d17d9c23bp-22,
      -0x1.3287e2af9be8cp-13),
    c(100948L, 1e5, 1, -1e-06,
      0x1.36a400fba882cp-7, 0x1.fe9057d1782dep+1, 0x1.439910d97f564p-28, -0x1.52b9abf5cc274p-17,
      -0x1.37f29b619c881p-7, -0x1.60835a259d856p-36, -0x1.1009e2e10d007p+3, -0x1.46599a74d2d48p-27,
      -0x1.349b473f545e6p-8),
    c(100000L, 1e5, 1.01, 0.011,
      0x1.a8feb741cbbdep-25, -0x1.faee41e6a7498p-2, -0x1.403d0bdc09f0bp-26, -0x1.4c38dda507726p-17,
      0x1.4a9411fad8fe3p-18, -0x1.ddf5c83daac0dp-26, 0x1.f5e95d2133924p-2, 0, -0x1.ce7cbba50cf03p-20),
    c(10L, 10, 3, 1e-12,
      0x1.5a3c12a4c7b06p-5, -0x1.5555555555555p-3, -0x1.2c3d6f031189ep-46, -0.04, 0x1.3b4f6b099d01ep-7,
      -0x1.c2b1853c0366ep-47, 0x1.c71c71c71c71dp-5, 0, -0x1.111111111495dp-6),
    c(1000L, 1000, 3, 1e-300,
      0x1.bb2e2c5809d78p-12, -0x1.5555555555555p-3, -0x1.d42635806c25ap-1010, -0.000334, 0x1.9398daed95c50p-14,
      -0x1.94e3799cf5b1cp-1010, 0x1.c71c71c71c71dp-5, 0, -0x1.5d867c3ece2a5p-13),
    c(1000L, 1000, 3, 0,
      0x1.bb2e2c5809d78p-12, -0x1.5555555555555p-3, 0, -0.000334, 0x1.9398daed95c50p-14, 0, 0x1.c71c71c71c71dp-5, 0,
      -0x1.5d867c3ece2a5p-13),
    c(0L, 1e5, 3, 1e-06,
      -0x1.279a745903244p-1, 0x1.2cb4093036f22p+13, 0x1.3b4f8a08aa14bp-8, 0, 0x1.8a2345cc04305p-4, 0x1.9d48b6e3ca09ep-25,
      -0x1.2cb4093036f22p+12, -0x1.a46a0d60e2c64p-11, 0x1.2cb4444f21f24p+12),
    c(1L, 10, 2, 1e-07,
      -0x1.36d6b334c0897p-1, 0x1.574b2334f2343p+0, 0x1.3862718fe8785p-25, -0.01, 0x1.6a09e667f3bcap-3,
      0x1.94eef74868c22p-28, -0x1.11785a67b5a73p+0, -0x1.c78cd63175da6p-27, 0x1.74643643919d2p-2),
    c(2L, 0.16, 0.85, -0.0008,
      0x1.04fb92bdb523ap+8, 0x1.131f598e155fdp+8, -0x1.805241f49e94ep-4, -0x1.ff932b200f253p+15, -0x1.1545bfa6ea3c7p+16,
      0x1.81ae1a2ea1b87p+4, -0x1.2d5efa573e488p+16, 0x1.a171255fa600ep+4, 0x1.d48b50a1fbb94p+6),
    c(3L, 1000000000, 4000000, 1 - 2^-30,
      -0x1.51aa39e8fb715p-22, 0x1.49c03c7cdf3afp-15, 0x1.1bf518bc5978bp+37, -0x1.88e7f7357ced6p-59,
      0x1.6510a377de9dbp-45, 0x1.33c176897da28p+7, -0x1.040efb54fbab0p-36, -0x1.2c8aedb3243a2p+14,
      0x1.37d003401ca52p+66),
    c(520L, 500, 2, 0.6,
      0x1.4c13b40c929aap-6, -0x1.44ee90bfd273dp-3, 0x1.cc4ceba181110p-7, -0x1.0c48d39eb0729p-10,
      -0x1.3cad4aca3ecfap-7, -0x1.2b7265d8626b4p-11, 0x1.fc090805acc83p-6, -0x1.764eff4e7b061p-9,
      0x1.378c9c3058e1dp-4),
    c(40L, 3, 9, 0.9,
      0x1.15b06928e2069p-1, 0x1.7f179d5c38ebbp-2, -0x1.d2c492a07e3bap+1, -0x1.0a8c13820e953p-3, -0x1.9fba926afb48ap-5,
      0x1.4623e1100d5b1p+0, -0x1.2ac51ffd3f8f0p-3, 0x1.4f3319179bf2fp+1, -0x1.7bb58ec64de82p+6),
    c(400L, 4000, 50, -20,
      -0x1.bc3abebd58ff2p-5, 0x1.f3808d5db8586p+0, -0x1.3c8c66cf6288bp+0, -0x1.828786c618ac2p-18, 0x1.89263a64a1f55p-11,
      -0x1.38dd0c488ea2fp-11, -0x1.0e69f7e6740fbp-4, 0x1.5ff8add1a0775p-6, -0x1.c54ed77714d98p-5),
    c(90L, 50, 5.5, -4.25,
      0x1.ed8eec206f367p-4, 0x1.19202f18d4cfcp-2, 0x1.f38dc88c5fea8p-9, -0x1.0d6d6d30a7b22p-8, -0x1.72ca1785a9fddp-6,
      -0x1.d3d9719d4b97cp-10, -0x1.0ec4a77454d63p-3, -0x1.a95150035bfe5p-8, -0x1.19bfdb74365dcp-15),
    c(47L, 25, 0.5, -0.1,
      0x1.5dde3bcd5b329p+1, 0x1.d20754c9b98e7p+5, 0x1.7ddf51210f416p-1, -0x1.7b87dd178610cp-2, -0x1.59fced1eeddffp+3,
      -0x1.fa03c591063cep-3, -0x1.625fb837b1edap+8, -0x1.5be297d3b449ep+2, -0x1.a4a90bb27cbd8p+2),
    c(6L, 0.001, 20, 0.3,
      0x1.f401fad781a93p+9, -0x1.7397dbe157b97p-6, 0x1.33063cbe7a485p-6, -0x1.e848005dcd9aap+19, -0x1.13c631e8b26cep-9,
      -0x1.e4dddb5fbc48ep-8, 0x1.ad1cb793a91a9p-11, -0x1.22df1a00a014ep-10, 0x1.96e77fafc7469p-4),
    c(2147483640L, 2147480000, 3, 0.01,
      0x1.2f7075743bf50p-21, -0x1.54a1b59fc3b12p-3, 0x1.5503c29174a0cp-29, -0x1.55558138737fcp-33,
      -0x1.94594bd271b9dp-23, -0x1.7f54c6bb98d92p-41, 0x1.c53d63edc3e97p-5, -0x1.c6351e24f31bfp-32,
      0x1.0e7450980b124p-22)
  )
  for (v in ref) expect_reference(v, tolerance = 1e-12)
})

test_that("derivatives of the truncated LKD in beta keep their relative accuracy for small beta", {
  ref <- list(
    c(12L, 10, 0.6, 1e-06,
      0x1.4475873851ef3p-2, -0x1.e33c1ea2221c1p-2, 0x1.a18b8a004d79dp-25, -0x1.bbc8dbbc9e7fdp-3, -0x1.0ce6cb5d86506p-1,
      -0x1.192bf20f7e0a0p-25, -0x1.6bc9cb50c61f1p-4, -0x1.d49e936f27661p-25, 0x1.8e33de4cc95d2p-5),
    c(33L, 30, 0.7, -0.0001,
      0x1.1b71d8b8cafc6p-3, -0x1.f4e1733a01f1ap-2, -0x1.39ef67c057c89p-19, -0x1.b9f07425244d7p-5,
      -0x1.81935a3daeccbp-3, 0x1.db79435acb868p-21, 0x1.2e6d563559c70p-2, 0x1.fd6fa3982334bp-20, 0x1.7f2a074cbd737p-6),
    c(5L, 8, 0.5, 0.001,
      -0x1.5ab6a750efe96p-1, 0x1.6811faf967de1p+0, 0x1.65b363ec52ad5p-19, -0x1.bf94e31a95974p-4, 0x1.15473e3d74011p+0,
      0x1.bd2b17c8c0a8fp-15, -0x1.83fe6c2acaefdp+2, -0x1.4de051d6907ebp-13, 0x1.5dd74d2602a47p-9)
  )
  for (v in ref) expect_reference(v, TRUE, tolerance = 1e-9)
})

test_that("odd derivatives in beta of the truncated LKD are proportional to beta at every count", {
  # Counts below and at the last one, last counts 2, 3 and 4, one next to a support change
  ref <- list(
    c(1L, 0x1.3333333333333p-2, 0x1.8p-1, 0x1.2725dd1d243acp-60,
      0x1.15403e8b3626fp+1, -0x1.3af7cdff3e3a6p+0, -0x1.3c4e663ea169fp-62, -0x1.61181208715eap+3, 0x1.00224de67fa8cp+0,
      0x1.ab647ce6aef93p-64, 0x1.442a50b71c198p+1, 0x1.0d0bb9f021e8fp-62, -0.26792181316461),
    c(1L, 0x1.3333333333333p-2, 0x1.8p-1, 0x1.4484bfeebc2a0p-100,
      0x1.15403e8b3626fp+1, -0x1.3af7cdff3e3a6p+0, -0x1.5bc84b2ef012fp-102, -0x1.61181208715eap+3, 0x1.00224de67fa8cp+0,
      0x1.d5ec4d7b6a001p-104, 0x1.442a50b71c198p+1, 0x1.27d1a97642ebdp-102, -0.26792181316461),
    c(0L, 0x1.3333333333333p-2, 0x1.8p-1, -0x1.2725dd1d243acp-60,
      -0x1.2ad4d83ee9078p+0, 0x1.a623fc8b748c0p-3, 0x1.7c1050da49e91p-68, 0x1.3b136d8e6d245p-4, 0x1.00224de67fa8cp+0,
      -0x1.ab647ce6aef93p-64, 0x1.aa322bea5b7b8p-4, -0x1.829f238ec3adap-63, -0x1.49a71a0262856p-8),
    c(2L, 0x1p+0, 0x1p-1, -0x1p-60,
      0x1.008aaf9bbc3e5p+1, 0x1.91242094bc76cp-8, -0x1.ae35befe5242bp-62, -0x1.bc3946eba7183p+2, -0x1.c7e9c4af45bc1p+2,
      0x1.11b809e22f7c2p-59, -0x1.e289b721bc27ap+2, 0x1.3f8567b2d5b31p-59, 0x1.ae35befe5242bp-2),
    c(1L, 0x1.2c39dcd957227p-1, 0x1.4b68f640330e6p-1, 0x1.ea74cea8dcbdcp-52,
      0x1.dea37906780b2p-2, -0x1.28298c02f4ae2p+0, -0x1.7c178768ef3e1p-54, -0x1.7b30328a5041ap+1, 0x1.99b4cf0ba6284p-1,
      0x1.47707da396954p-61, 0x1.a8f327a7106bep+0, -0x1.1606915f2e740p-53, -0x1.8cc9abf36e68bp-3),
    c(0L, 0x1p-1, 0x1.4p-1, -0x1p-40,
      -0x1.4c20062ad6205p+0, 0x1.c658121c858eep-2, 0x1.f2f401a41a1abp-48, 0x1.e5811df9ef51dp-3, 0x1.9f325f00fa6d2p+0,
      -0x1.87eee6a29bf55p-43, 0x1.a981e409c091ep-3, -0x1.55005d03dc144p-42, -0x1.f2f401a4172e4p-8),
    c(2L, 0x1p+1, 0x1.0a3d70a3d70a4p-2, 0x1p-50,
      -0x1.e47934ebfd1a7p-2, -0x1.d68eeec06f32fp+0, -0x1.a6b65e0d41e7dp-54, -0x1.cdbb3686c5679p-1, 0x1.69fc8aa9307ebp+1,
      0x1.74532268111dbp-52, 0x1.2351135672f63p+3, 0x1.c676a9a66e972p-50, -0x1.a6b65e0d41e87p-4)
  )
  for (v in ref) expect_reference(v, TRUE, tolerance = 1e-11)
  # h_betabeta at 0 is the slope of g_beta
  for (phi in c(.3, .5, .7, .9)) for (y in 0:2) {
    d0 <- deriv(y, .4, phi, 0, TRUE)
    for (b in c(1e-250, -1e-30, 1e-13)) expect_equal(deriv(y, .4, phi, b, TRUE)[3] / b, d0[9], tolerance = 1e-11)
  }
})

test_that("derivatives are accurate or flagged at extreme parameters", {
  # Large a, subnormal beta, phi near the largest double, small mu and phi, large mu with large -beta, and a far tail with large phi
  ref <- list(
    c(2L, 0x1.0cb70d24b7379p+465, 0x1.16c262777579cp-133, -0x1.8p+1,
      -0x1.40a51d9be34d9p+66, 0x1.35176b9b9d3dap+663, -0x1.2d877d763912ap+526, -0x1.d0b15a491eb83p-930,
      0x1.267745f2ef4acp+198, -0x1.1f42f27d6744fp+61, -0x1.a9c896aebdd09p+796, 0x1.14e9301af77c7p+658,
      -0x1.05df6c7f97535p+523),
    c(7L, 0x1.0cb70d24b7379p+465, 0x1.16c262777579cp-133, -0x1.8p+1,
      -0x1.40a51d9be34d9p+66, 0x1.35176b9b9d3dap+663, -0x1.2d877d763912ap+526, -0x1.969b2efffae13p-928,
      0x1.267745f2ef4acp+198, -0x1.1f42f27d6744fp+61, -0x1.a9c896aebdd09p+796, 0x1.14e9301af77c7p+658,
      -0x1.05df6c7f97535p+523),
    c(0L, 0x1.3e9e4e4c2f344p+199, 0x1.e848p+19, 2^-1074,
      -0.001, 5e+50, 0x1.b305323db116ep-889, 0, 0x1.12e0be826d695p-31, 0, -0x1.0d0c9f4328577p+149,
      -0x1.c826df3d2a7aap-910, 0x1.b305323db116ep+185),
    c(0L, 0x1.4e718d7d7625ap+664, 0x1.1ccf385ebc8a0p+1023, -2^-1074,
      -0x1.573d68f903ea2p-512, 0x1.930e868e89591p-872, -0x1.2af1948382284p-925, 0, 0, 0, 0, 0,
      0x1.2af1948382284p+149),
    c(5L, 0x1.3e9e4e4c2f344p+199, 0x1.e848p+19, 2^-1074,
      -0.001, 5e+50, 0x1.b305323db116ep-889, -0x1.9d28f47b4d526p-397, 0x1.12e0be826d695p-31, 0,
      -0x1.0d0c9f4328577p+149, -0x1.c826df3d2a7aap-910, 0x1.b305323db116ep+185),
    c(0L, 0x1.55de08cbcc537p-889, 0x1.766571277b2e1p-497, 0x1.73cabe9ee2e23p-606,
      -0x1.2b5ee1d432974p+248, 0x1.115c3630f7a9ep-145, 0, 0, 0x1.99665b41139aep+743, 0x1.21da6609f57edp-361,
      -0x1.185f4b21e2ef5p+352, -0x1.08ab6b3a8ca39p-754, 0x1.0a86064085182p-644),
    c(0L, 0x1.7e43c8800759cp+996, 0x1.fffffffffffffp-1, -0x1.e848p+19,
      -0x1.c4b4f7fe67c82p-7, 0x1.51fef3fd27d62p+989, -0x1.2f1baa779bd67p+969, 0, 0x1.c4b4f7fe67c82p-8,
      -0x1.95fa87a428c25p-28, -0x1.fafe6dfbbbc14p+989, 0x1.2f1baa779bd67p+968, -0x1.c1d94e3738922p+949),
    c(1L, 0x1.7e43c8800759cp+996, 0x1.fffffffffffffp-1, -0x1.e848p+19,
      -0x1.c4b4f7fe67c82p-7, 0x1.51fef3fd27d62p+989, -0x1.2f1baa779bd67p+969, 0, 0x1.c4b4f7fe67c82p-8,
      -0x1.95fa87a428c25p-28, -0x1.fafe6dfbbbc14p+989, 0x1.2f1baa779bd67p+968, -0x1.c1d94e3738922p+949),
    c(7L, 0x1.7e43c8800759cp+996, 0x1.fffffffffffffp-1, -0x1.e848p+19,
      -0x1.c4b4f7fe67c82p-7, 0x1.51fef3fd27d62p+989, -0x1.2f1baa779bd67p+969, 0, 0x1.c4b4f7fe67c82p-8,
      -0x1.95fa87a428c25p-28, -0x1.fafe6dfbbbc14p+989, 0x1.2f1baa779bd67p+968, -0x1.c1d94e3738922p+949),
    c(2147483646L, 0x1.839000c91d401p-158, 0x1.bbcd5041414c4p+323, -0x1.ff99d42768ae9p+17,
      0x1.52321d9dde66cp+157, -0x1.2756c2b545b61p-325, 0x1.55555552102bdp-35, -0x1.bec86004745f6p+314,
      0x1.3d178ff7bb116p-510, 4.1788962970284e-62, 0x1.54b912252c8bcp-649, 0x1.3d52a7a667d94p-498,
      0x1.0e2e511853791p-81)
  )
  for (v in ref) {
    expect_true(lagrangedist:::lkd_deriv_test_cpp(as.integer(v[1]), v[2], v[3], v[4])$valid)
    expect_reference(v, tolerance = 1e-12)
  }
  valid <- function(...) lagrangedist:::lkd_deriv_test_cpp(...)$valid
  # phi = Inf is a point mass at 0
  for (b in c(.1, -2)) {
    expect_false(valid(1L, 3, Inf, b))
    expect_true(valid(0L, 3, Inf, b))
    expect_identical(deriv(0L, 3, Inf, b), rep(0, 9))
  }
  # The second derivative in phi, of order 1 / phi^2, is above the largest double
  expect_false(valid(2L, 1e100, 1e-160, -3))
  expect_false(valid(1L, 1, 1e-160, .2))
})

test_that("derivatives follow the map beta -> -beta / (1 - beta) of the LKD", {
  # With b' = -b / (1 - b): d/db = -(1 - b')^2 d/db', and mu, phi unchanged
  for (y in c(0L, 1L, 2L, 3L, 12L, 40L, 1050L)) for (b in c(-1e-10, -1e-3, -.3, -4, -200)) {
    phi <- 1.5 * (1 - b)
    k <- 1 / (1 - b)
    d <- deriv(y, 30, phi, b)
    e <- deriv(y, 30, phi, -b * k)
    f <- c(e[1:2], -k^2 * e[3], e[4:5], -k^2 * e[6], e[7], -k^2 * e[8], k^4 * e[9] - 2 * k^3 * e[3])
    expect_equal(d, f, tolerance = 1e-11)
  }
})

test_that("derivatives in beta are finite and proportional to beta as beta -> 0", {
  for (y in c(0L, 1L, 2L, 3L, 30L, 300L)) for (phi in c(.9, 1, 4)) {
    d0 <- deriv(y, 40, phi, 0)
    expect_true(all(is.finite(d0)))
    expect_identical(d0[c(3, 6, 8)], c(0, 0, 0))
    for (b in c(1e-300, -1e-100, 1e-17)) {
      d <- deriv(y, 40, phi, b)
      expect_equal(d[3] / b, d0[9], tolerance = 1e-13)
      expect_equal(d[9], d0[9], tolerance = 1e-13)
    }
  }
})

test_that("derivatives agree with numerical differentiation", {
  skip_if_not_installed("numDeriv")
  pts <- list(c(4, 5, 3, .3), c(12, 9, 2, -.4), c(2, 3, 1.5, .1), c(1, 3, 1.5, .1), c(0, 3, 1.5, .1), c(60, 45, 6, .7),
              c(5, 6, .6, .1), c(8, 6, .6, -.2))
  for (v in pts) {
    f <- function(p) lagrangedist:::lkd_deriv_test_cpp(as.integer(v[1]), p[1], p[2], p[3])$ll
    d <- deriv(as.integer(v[1]), v[2], v[3], v[4])
    h <- numDeriv::hessian(f, v[2:4])
    expect_equal(d[1:3], numDeriv::grad(f, v[2:4]), tolerance = 1e-7)
    expect_equal(d[4:9], h[c(1, 4, 7, 5, 8, 9)], tolerance = 1e-5)
  }
})

test_that("the truncated log-probability is returned where its derivatives leave the range of doubles", {
  # Reference values of the normalized log-probability to 12 digits
  pts <- list(c(2, 1, 0.25, 1e-90, -415.713605904), c(2, 1, 0.25, 1e-200, -922.282326363),
              c(0, 1, 1e-160, 0.2, -9.97928298959e79))
  for (v in pts) {
    d <- lagrangedist:::lkd_deriv_test_cpp(as.integer(v[1]), v[2], v[3], v[4], truncate = TRUE)
    expect_equal(d$ll, v[5], tolerance = 1e-11)
    if (!d$valid) expect_false(is.nan(d$ll))
  }
})

real_deriv <- function(y, mu, phi, beta) {
  d <- lagrangedist:::lkd_real_deriv_test_cpp(y, mu, phi, beta)
  c(d$ll, d$grad, d$hess)
}

test_that("derivatives at real counts agree with those of the log-PMF continued through the gamma function", {
  # y, mu, phi, beta; log P, g_mu, g_phi, g_beta, h_mumu, h_muphi, h_mubeta, h_phiphi, h_phibeta, h_betabeta (17 digits)
  ref <- list(
    c(10.5, 10, 3, 0.25, -0x1.56af281bfd27dp+1, 0x1.e53540dd40ab4p-5, -0x1.5c4a9fb71fb83p-3, -0x1.ea7b13fa14acfp-9,
      -0x1.49d0b805b13a8p-5, 0x1.180f212df2c4fp-8, -0x1.4f5d6b56baac9p-8, 0x1.d34e52a1fa27ap-5,
      -0x1.bf2739c8f8e61p-12, -0x1.7ad1621a63786p-6),
    c(300.25, 280, 2, 0.0078125, -0x1.1f78db979b49bp+2, 0x1.2b1508fbb8715p-5, -0x1.5501622ce3c21p-4,
      0x1.3c5f3425c661ep-14, -0x1.e319dc8617cfap-10, -0x1.1eb5f2cbea75fp-6, -0x1.0c83a8a72fd39p-19,
      -0x1.80bb2c6745b87p-5, -0x1.53d6a1739887dp-17, 0x1.401bd61ca76f6p-7),
    c(300.25, 280, 2, -0.0078125, -0x1.1f78db9c7e0a9p+2, 0x1.2b15090c4ea67p-5, -0x1.55016202e78bbp-4,
      -0x1.350b01a593e36p-14, -0x1.e319dc2f44fffp-10, -0x1.1eb5f2b8bcdccp-6, 0x1.064b459b5a4e8p-19,
      -0x1.80bb2c60b6831p-5, 0x1.4bf744189e4b6p-17, 0x1.31731b2cc1680p-7),
    c(1000.5, 1100, 0.625, 0.125, -0x1.6f0b9a60597f5p+3, -0x1.21d70f8baa3acp-3, 0x1.513448e12891cp+3,
      0x1.092008466c0d9p-6, -0x1.4a81702f7444ap-10, 0x1.b6c28d90a033fp-3, 0x1.14f23d7181e7ap-11, -0x1.0f4f01f83ba41p+5,
      -0x1.5873af9ec65e8p-5, 0x1.41ab71715e045p-3),
    c(100000.75, 100000, 3, 2^-20, -0x1.ce61bfa3d92b5p+2, 0x1.c36885a78855cp-18, -0x1.55558c40e0329p-3,
      -0x1.399b312492ccap-41, -0x1.bf66e28026541p-19, 0x1.14da01fc6dfa5p-23, -0x1.8373a0e2d84e2p-40,
      0x1.c71cc3a7fafdfp-5, -0x1.8373a0e2d84e2p-43, -0x1.399b4e8b221e3p-21),
    c(2500000000.5, 2500000000, 1.5, 0.0009765625, -0x1.7e205a6ee103ep+3, 0x1.c69d44b2128b2p-33,
      -0x1.55555555e2ff9p-2, -0x1.c74803d20fcddp-46, -0x1.2533fe6a98860p-32, 0x1.5f71eb0355f10p-36,
      -0x1.67a02b4b6b36bp-44, 0x1.c71c71c7f69e4p-3, -0x1.df8039b9e448fp-47, -0x1.c7f2fbedf283ep-36),
    c(41.5, 30, 45 / 512, 0.125, -0x1.4a172998a8211p+6, 0x1.851534265150ap+6, 0x1.8d3cbd15580d7p+12, -0x1.4379c0ae7956bp+8,
      -0x1.83dc7a94a6994p+9, -0x1.90cd2d9ec6d6fp+15, 0x1.0c87343bb0eb8p+12, -0x1.a28921c4e9a8dp+21, 0x1.127ed4aecb9b6p+18,
      -0x1.93333cbb138a3p+14),
    c(41.5, 30, 359 / 4096, 0.125, -0x1.50c9de40e4ecfp+6, 0x1.c81463d01521bp+6, 0x1.d3052a5e2a4b2p+12, -0x1.a1bb21adbde33p+8,
      -0x1.61efb8d5c1226p+10, -0x1.6d596a484de38p+16, 0x1.005111d54da0fp+13, -0x1.7bb646e978f57p+22, 0x1.06be10daa6927p+19,
      -0x1.853033d9ce393p+15),
    c(45.25, 40, 2, 0, -0x1.afa89bace9d30p+1, 0x1.2385a15d9c898p-4, -0x1.83e3814dc478fp-3, 0, -0x1.b8ac38bcbefecp-7,
      -0x1.d0df9c5c093cep-6, 0, 0x1.d6b443ff22e20p-5, 0, 0x1.1eaf70530ce1cp-6)
  )
  for (v in ref) {
    got <- real_deriv(v[1], v[2], v[3], v[4])
    err <- ifelse(v[5:14] == 0, abs(got), abs(got / v[5:14] - 1))
    expect_lt(max(err), 1e-12, label = paste("error at", paste(v[1:4], collapse = ", ")))
  }
})

test_that("integer counts have the same derivatives as doubles and as integers", {
  for (y in c(0:12, 40, 1050, .Machine$integer.max)) for (b in c(-3, -.2, 0, 1e-6, .3)) for (phi in c(.6, 1, 4)) {
    mu <- max(y, 1) * 1.01
    d <- lagrangedist:::lkd_deriv_test_cpp(as.integer(y), mu, phi, b)
    r <- lagrangedist:::lkd_real_deriv_test_cpp(y, mu, phi, b)
    expect_identical(c(d$ll, d$valid, d$grad, d$hess[c(1, 4, 7, 5, 8, 9)]), c(r$ll, r$valid, r$grad, r$hess))
  }
})

test_that("counts without a derivative are not valid", {
  for (y in c(-1, -.5, .5, 2.5, 9.999, NaN, Inf)) {
    expect_false(lagrangedist:::lkd_real_deriv_test_cpp(y, 8, 2, .3)$valid)
  }
})
