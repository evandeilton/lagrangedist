# With truncate = FALSE and phi below its minimum the product formula does not sum to one
laws <- data.frame(mu = c(0.0086, 73.113801005320596, 0.3, 3, 40, 2.5), phi = c(2.94e-4, 0.0010698933878543855, 0.1, 0.5, 0.02, 3),
                   beta = c(0.99994, 0, 0, 0, -2, 0.8))

test_that("each tail of the unnormalized formula is the sum of its terms, at most 1", {
  for (i in seq_len(nrow(laws))) {
    v <- laws[i, ]
    q <- 0:(min(lkd_support_end(v$mu, v$phi, v$beta), 300) + 1)
    d <- suppressWarnings(dlkd(q, v$mu, v$phi, v$beta))
    above <- rev(cumsum(rev(d))) - d
    expect_warning(lower <- plkd(q, v$mu, v$phi, v$beta))
    expect_warning(upper <- plkd(q, v$mu, v$phi, v$beta, lower.tail = FALSE))
    expect_warning(log_upper <- plkd(q, v$mu, v$phi, v$beta, lower.tail = FALSE, log.p = TRUE))
    expect_equal(lower, pmin(cumsum(d), 1), tolerance = 1e-13)
    expect_equal(upper, pmin(above, 1), tolerance = 1e-13)
    expect_equal(exp(log_upper), upper, tolerance = 1e-13)
    expect_false(is.unsorted(lower))
    expect_false(is.unsorted(rev(upper)))
    expect_false(is.unsorted(rev(log_upper)))
  }
})

test_that("upper quantiles of the unnormalized formula invert its upper tail", {
  p <- c(1e-6, 0.003, 0.04, 0.3, 0.7, 0.999)
  for (i in seq_len(nrow(laws))) {
    v <- laws[i, ]
    S <- function(q) suppressWarnings(plkd(q, v$mu, v$phi, v$beta, lower.tail = FALSE))
    expect_warning(y <- qlkd(p, v$mu, v$phi, v$beta, lower.tail = FALSE))
    expect_true(all(S(y) <= p))
    expect_true(all(S(y - 1) > p))
    expect_false(is.unsorted(rev(y)))
  }
})

test_that("the zero-inflated upper tail is monotone for the unnormalized formula", {
  for (i in seq_len(nrow(laws))) {
    v <- laws[i, ]
    expect_warning(u <- pzilkd(-1:100, v$mu, v$phi, v$beta, pi = 0.4, lower.tail = FALSE))
    expect_false(is.unsorted(rev(u)))
  }
})
