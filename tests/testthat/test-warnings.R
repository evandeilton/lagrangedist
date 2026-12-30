# Calls that warn, with n elements where memory matters
warn_calls <- list(
  dqpd2 = function(n) dqpd2(rep(0.5, n), 5, 0.3),
  pqpd2 = function(n) pqpd2(rep(1, n), 5, 2),
  qqpd2 = function(n) qqpd2(rep(2, n), 5, 0.3),
  rqpd2_inversion = function(n) rqpd2(n, 5, 2, method = "inversion"),
  rqpd2_alias = function(n) rqpd2(n, 5, 2, method = "alias"),
  rqpd2_empty = function(n) rqpd2(n, 5, numeric(0)),
  dlkd = function(n) dlkd(rep(0.5, n), 3),
  plkd = function(n) plkd(rep(1, n), -1),
  qlkd = function(n) qlkd(rep(2, n), 3),
  rlkd = function(n) rlkd(n, -1),
  dzilkd = function(n) dzilkd(rep(0.5, n), 3, pi = 0.2),
  pzilkd = function(n) pzilkd(rep(1, n), 3, pi = 2),
  qzilkd = function(n) qzilkd(rep(2, n), 3, pi = 0.2),
  rzilkd = function(n) rzilkd(n, 3, pi = 2),
  lkd_is_truncated = function(n) lkd_is_truncated(rep(-1, n)),
  lkd_support_end = function(n) lkd_support_end(rep(-1, n))
)

# Growth of the vector memory in use, in 8-byte cells, over ten calls of f
cells_kept <- function(f) {
  f()
  before <- gc()[2, 1]
  for (i in 1:10) f()
  gc()[2, 1] - before
}

test_that("A call whose warning is caught releases its memory", {
  n <- 2e4
  for (f in names(warn_calls)) {
    g <- function() tryCatch({ warn_calls[[f]](n); FALSE }, warning = function(w) TRUE)
    expect_true(g(), info = f)
    # Ten kept results take at least 1e5 cells, as integers
    expect_lt(cells_kept(g), 2e4, label = f)
  }
})

test_that("A call whose warning is turned into an error releases its memory", {
  old <- options(warn = 2)
  on.exit(options(old))
  for (f in names(warn_calls)) {
    g <- function() tryCatch({ warn_calls[[f]](2e4); FALSE }, error = function(e) TRUE)
    expect_true(g(), info = f)
    expect_lt(cells_kept(g), 2e4, label = f)
  }
})

test_that("Results and all warnings of a call are kept when the warnings are muffled", {
  msg <- character(0)
  v <- withCallingHandlers(dqpd2(c(1, 0.5, 1), 5, c(0.3, 0.3, 2)), warning = function(w) {
    msg <<- c(msg, conditionMessage(w))
    dlkd(1, 3) # a call of the package inside a handler
    invokeRestart("muffleWarning")
  })
  expect_identical(v, c(dqpd2(1, 5, 0.3), 0, NaN))
  expect_length(msg, 2L)
  expect_identical(msg[1], "non-integer x = 0.500000")
  expect_match(msg[2], "^NaNs produced \\(QPD-II")
})

test_that("Calls after a caught warning give the usual values and draws", {
  draws <- function() {
    set.seed(5)
    list(rlkd(20, 3, 2), runif(1), rqpd2(200, 9, 0.3, 0.01), rnorm(1), dlkd(0:5, 3, 2))
  }
  ref <- draws()
  for (f in warn_calls) tryCatch(f(3), warning = function(w) NULL)
  expect_identical(draws(), ref)
})
