test_that("na_bridge rejects NA_real_, NaN, and Inf/-Inf under raise policy", {
  expect_error(
    statoxide:::rs_na_validate_real(c(1.0, NA_real_, 3.0), "raise"),
    "NA_real_"
  )
  expect_error(
    statoxide:::rs_na_validate_real(c(1.0, NaN, 3.0), "raise"),
    "NaN"
  )
  expect_error(
    statoxide:::rs_na_validate_real(c(1.0, Inf, 3.0), "raise"),
    "Inf"
  )
  expect_error(
    statoxide:::rs_na_validate_real(c(-Inf, 2.0), "raise"),
    "Inf"
  )
})

test_that("na_bridge handles omit and propagate on real vectors and always rejects Inf", {
  x <- c(1.0, NA_real_, 2.5, NaN, 4.0)
  expect_equal(statoxide:::rs_na_validate_real(x, "omit"), c(1.0, 2.5, 4.0))

  prop <- statoxide:::rs_na_validate_real(x, "propagate")
  expect_length(prop, 5L)
  expect_true(is.nan(prop[2L]) && is.nan(prop[4L]))
  expect_equal(prop[c(1L, 3L, 5L)], c(1.0, 2.5, 4.0))

  # +/-Inf is non-finite numeric, NOT missing: rejected under ALL policies.
  expect_error(statoxide:::rs_na_validate_real(c(1.0, Inf), "omit"), "Inf")
  expect_error(statoxide:::rs_na_validate_real(c(1.0, -Inf), "propagate"), "Inf")
})

test_that("na_bridge catches NA_integer_ (i32::MIN) and NA_logical_ with zero silent corruption", {
  xi <- c(10L, NA_integer_, -5L, 42L)
  expect_error(statoxide:::rs_na_validate_integer(xi, "raise"), "NA_integer_")
  expect_error(statoxide:::rs_na_validate_integer(xi, "propagate"), "NA_integer_")
  omitted_i <- statoxide:::rs_na_validate_integer(xi, "omit")
  expect_equal(omitted_i, c(10, -5, 42))
  expect_false(any(omitted_i < -1e8))

  xl <- c(TRUE, FALSE, NA, TRUE)
  expect_error(statoxide:::rs_na_validate_logical(xl, "raise"), "NA_logical_")
  expect_error(statoxide:::rs_na_validate_logical(xl, "propagate"), "NA_logical_")
  expect_equal(statoxide:::rs_na_validate_logical(xl, "omit"), c(TRUE, FALSE, TRUE))
})

test_that("so_ingest_table_summary detects NA_real_, NaN, NA_integer_, NA_logical_, and factors", {
  df <- data.frame(
    y = c(1.0, NA_real_, 3.0, NaN, 5.0),
    k = c(1L, 2L, NA_integer_, 4L, 5L),
    flag = c(TRUE, FALSE, TRUE, NA, FALSE),
    grp = factor(c("b", "a", "b", "c", NA), levels = c("a", "b", "c")),
    stringsAsFactors = FALSE
  )

  expect_error(so_ingest_table_summary(df, missing = "raise"), "NA_real_")

  s <- so_ingest_table_summary(df, missing = "omit")
  expect_equal(s$nrows, 5L)
  expect_equal(s$ncols, 4L)
  expect_equal(s$columns, c("y", "k", "flag", "grp"))
  expect_equal(unname(s$na_counts["y"]), 1L)
  expect_equal(unname(s$nan_counts["y"]), 1L)
  expect_equal(unname(s$na_counts["k"]), 1L)
  expect_equal(unname(s$na_counts["flag"]), 1L)
  expect_equal(unname(s$na_counts["grp"]), 1L)
  expect_equal(s$categories$grp, c("a", "b", "c"))

  # Inf in any column is rejected even under missing = "omit"
  df_inf <- data.frame(y = c(1.0, Inf, 3.0), x = c(1.0, 2.0, 3.0))
  expect_error(so_ingest_table_summary(df_inf, missing = "omit"), "Inf")
})

test_that("NA_integer_ and NA_logical_ rows in regression data.frames are omitted cleanly, never corrupted", {
  set.seed(101)
  n <- 40L
  df <- data.frame(
    x_int = seq_len(n),
    flag = rep(c(TRUE, FALSE), length.out = n),
    grp = factor(rep(c("ctrl", "trt"), each = n / 2L)),
    stringsAsFactors = FALSE
  )
  df$y <- 2.0 + 0.5 * df$x_int + 1.5 * as.numeric(df$flag) + rnorm(n, sd = 0.2)

  # Inject NA_integer_, NA_logical_, and factor NA
  df_na <- df
  df_na$x_int[3L] <- NA_integer_
  df_na$flag[7L] <- NA
  df_na$grp[11L] <- NA

  expect_error(so_ols(y ~ x_int + flag + grp, data = df_na, missing = "raise"))

  fit_so <- so_ols(y ~ x_int + flag + grp, data = df_na, missing = "omit")
  fit_lm <- stats::lm(y ~ x_int + as.numeric(flag) + grp, data = df_na)

  expect_equal(nobs(fit_so), n - 3L)
  expect_equal(unname(coef(fit_so)), unname(coef(fit_lm)), tolerance = 1e-11)
})

test_that("zero-copy column-major matrix bridge and ExternalPtr GC stress work cleanly", {
  A <- matrix(c(4.0, 1.0, 1.0, 3.0), nrow = 2L, ncol = 2L)
  b <- c(1.0, 2.0)
  sol <- so$linalg$cholesky_solve(A, b)
  expect_equal(sol, solve(A, b), tolerance = 1e-13)

  X <- matrix(c(1, 1, 1, 1, 1, 2, 3, 4), nrow = 4L, ncol = 2L)
  y <- c(2.0, 4.0, 6.0, 8.0)
  qr_res <- so$linalg$col_piv_qr_ls(X, y)
  expect_equal(qr_res$rank, 2L)
  expect_equal(qr_res$coefficients, c(0.0, 2.0), tolerance = 1e-13)

  svd_res <- so$linalg$svd(X)
  expect_equal(svd_res$d, svd(X)$d, tolerance = 1e-12)

  # GC finalizer stress test on ExternalPtr handles
  df <- data.frame(y = y, x = c(1, 2, 3, 4))
  for (i in seq_len(25L)) {
    f <- so_ols(y ~ x, data = df)
    expect_equal(unname(coef(f)[2L]), 2.0, tolerance = 1e-12)
  }
  gc()
  expect_true(TRUE)
})

test_that("as_so_table accepts data.frame, named list, and tibble (if installed)", {
  df <- data.frame(a = 1:3, b = c(1.5, 2.5, 3.5))
  expect_identical(as_so_table(df), df)

  lst <- list(a = 1:3, b = c(1.5, 2.5, 3.5))
  expect_identical(as_so_table(lst), lst)

  if (requireNamespace("tibble", quietly = TRUE)) {
    tb <- tibble::tibble(a = 1:3, b = c(1.5, 2.5, 3.5))
    expect_identical(as_so_table(tb), tb)
    s <- so_ingest_table_summary(tb)
    expect_equal(s$nrows, 3L)
  }

  expect_error(as_so_table(1:5), "must be a data.frame")
})
