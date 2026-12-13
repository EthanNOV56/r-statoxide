test_that("dual-layer `so` namespace is locked and active across all 14/14 StatOxide domains", {
  expect_true(is.environment(so))
  expect_true(environmentIsLocked(so))
  expect_error(so$injected <- 123)

  expect_equal(so$version(), "0.4.0")
  expect_equal(so_version(), "0.4.0")

  info <- so$info()
  expect_equal(info$version, "0.4.0")
  expect_equal(info$wave, "Waves 1-5")
  expect_equal(info$binding, "savvy")
  expect_true(all(c(
    "so-core", "so-special", "so-dist", "so-linalg", "so-autodiff", "so-optim",
    "so-formula", "so-stats", "so-reg", "so-panel", "so-tsa", "so-learners",
    "so-causal", "so-survival", "so-multivar", "so-bayes"
  ) %in% info$crates))

  # ALL 14/14 domains must be active, locked environments with zero planned stubs
  all_14_mods <- c(
    "special", "dist", "linalg", "formula", "optim",
    "stats", "reg", "panel", "tsa",
    "learners", "causal", "survival", "multivar", "bayes"
  )
  for (m in all_14_mods) {
    expect_true(exists(m, envir = so, inherits = FALSE), info = m)
    expect_true(is.environment(so[[m]]), info = m)
    expect_true(environmentIsLocked(so[[m]]), info = m)
    expect_false(exists("status", envir = so[[m]], inherits = FALSE), info = m)
    expect_false(exists("available", envir = so[[m]], inherits = FALSE), info = m)
    expect_gt(length(ls(so[[m]])), 0L)
  }

  # Layer 1 and Layer 2 parity checks
  f1 <- so_ols(mpg ~ wt + hp, data = mtcars)
  f2 <- so$reg$ols(mpg ~ wt + hp, data = mtcars)
  expect_equal(coef(f1), coef(f2), tolerance = 1e-14)

  p1 <- so_pca(as.matrix(iris[, 1:4]), n_components = 2L)
  p2 <- so$multivar$pca(as.matrix(iris[, 1:4]), n_components = 2L)
  expect_equal(p1$sdev, p2$sdev, tolerance = 1e-14)

  km1 <- so_kaplan_meier(c(1, 2, 3, 4), c(1, 0, 1, 1))
  km2 <- so$survival$kaplan_meier(c(1, 2, 3, 4), c(1, 0, 1, 1))
  expect_equal(km1$surv, km2$surv, tolerance = 1e-14)
})

test_that("as_so_table S3 generic handles data.frame, tibble, matrix, list, and nanoarrow S3 hooks", {
  df <- data.frame(a = 1:4, b = c(1.5, 2.5, 3.5, 4.5))
  expect_identical(as_so_table(df), df)

  mat <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 3L, ncol = 2L, dimnames = list(NULL, c("x1", "x2")))
  mat_tbl <- as_so_table(mat)
  expect_true(is.data.frame(mat_tbl))
  expect_equal(names(mat_tbl), c("x1", "x2"))
  expect_equal(so_ingest_table_summary(mat)$nrows, 3L)

  mat_unnamed <- matrix(1:6, nrow = 3L, ncol = 2L)
  expect_equal(names(as_so_table(mat_unnamed)), c("V1", "V2"))

  if (requireNamespace("tibble", quietly = TRUE)) {
    tb <- tibble::tibble(a = 1:3, b = c(2, 4, 6))
    expect_identical(as_so_table(tb), tb)
  }

  # Verify nanoarrow S3 methods exist and behave cleanly
  expect_true(is.function(utils::getS3method("as_so_table", "nanoarrow_array")))
  expect_true(is.function(utils::getS3method("as_so_table", "nanoarrow_array_stream")))

  fake_arr <- structure(new.env(parent = emptyenv()), class = "nanoarrow_array")
  fake_stream <- structure(new.env(parent = emptyenv()), class = "nanoarrow_array_stream")
  if (!requireNamespace("nanoarrow", quietly = TRUE)) {
    expect_error(as_so_table(fake_arr), "nanoarrow")
    expect_error(as_so_table(fake_stream), "nanoarrow")
  }
})
