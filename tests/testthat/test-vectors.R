# Reference values with 30 digits from 100-digit evaluations of the mass functions. The arguments and the
# nearest double of each reference value are read from their hexadecimal form, which is exact on every
# platform; decimal text can be read one unit in the last place off where long double is double.
vectors <- read.csv(test_path("test-vectors.csv"), stringsAsFactors = FALSE, na.strings = "",
                    colClasses = "character")
vec_arg <- function(v, name) as.numeric(v[[paste0(name, "_hex")]])

# Value of the package for one row, through the function that evaluates its routine
vec_value <- function(v) {
  x <- vec_arg(v, "x")
  p <- vapply(paste0("par", 1:4), function(k) vec_arg(v, k), numeric(1))
  law <- function(y = 0) lagrangedist:::lkd_law_test_cpp(y, p[1], p[2], p[3])
  tail <- function(lower) plkd(x, p[1], p[2], p[3], lower.tail = lower, log.p = TRUE, truncate = TRUE)
  switch(v$routine,
    logpmf_kernel = suppressWarnings(dlkd(x, p[1], p[2], p[3], log = TRUE)),
    logpmf_truncated = dlkd(x, p[1], p[2], p[3], log = TRUE, truncate = TRUE),
    J_prime = law(x)$J.prime,
    support_end = law()$support.end,
    log_normalizer = law()$log.Z,
    mean_truncated = law()$mean,
    var_truncated = law()$var,
    log_cdf_lower = , log_cdf_lower_truncated = tail(TRUE),
    log_cdf_upper = , log_cdf_upper_truncated = tail(FALSE),
    quantile_lower = qlkd(x, p[1], p[2], p[3], truncate = TRUE),
    quantile_upper = qlkd(x, p[1], p[2], p[3], lower.tail = FALSE, truncate = TRUE),
    qpd2_logpmf = dqpd2(x, p[1], p[2], p[3], p[4], log = TRUE),
    stop("unknown routine ", v$routine))
}

# Error in the measure of the row: exact, relative, absolute, or relative to 1 + |value|; for a truncated
# log-probability relative to 1 + |log P| + |log Z|, P the unnormalized value and Z the normalizer
vec_error <- function(value, v) {
  ref <- as.numeric(v$expected_hex)
  if (is.na(value)) return(Inf)
  if (is.infinite(ref) || is.infinite(value) || v$tolerance == "exact") return(if (value == ref) 0 else Inf)
  err <- abs(value - ref)
  if (startsWith(v$tolerance, "abs ")) {
    log_z <- lagrangedist:::lkd_law_test_cpp(0, vec_arg(v, "par1"), vec_arg(v, "par2"), vec_arg(v, "par3"))$log.Z
    return(err / (1 + abs(ref + log_z) + abs(log_z)))
  }
  switch(sub(" .*", "", v$tolerance), scaled = err / (1 + abs(ref)), relative = err / abs(ref), absolute = err,
         stop("unknown tolerance ", v$tolerance))
}

test_that("The package reproduces the reference vectors of every routine and branch", {
  expect_equal(nrow(vectors), 208)
  for (i in seq_len(nrow(vectors))) {
    v <- vectors[i, ]
    err <- vec_error(vec_value(v), v)
    tol <- if (v$tolerance == "exact") 0 else as.numeric(sub("^[a-z]+ ([^ ]+).*", "\\1", v$tolerance))
    expect_true(err <= tol, label = sprintf("vector %s, %s (%s), error %.2g, branch: %s",
                                            v$id, v$routine, v$case, err, v$branch))
  }
})
