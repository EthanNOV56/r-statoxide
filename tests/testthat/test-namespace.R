test_that("dual-layer `so` namespace is locked and active across all 18/18 StatOxide domains", {
  expect_true(is.environment(so))
  expect_true(environmentIsLocked(so))
  expect_true(all(vapply(ls(so, all.names = TRUE), bindingIsLocked, logical(1L), env = so)))
  expect_error(so$injected <- 123)
  expect_error(so$infer <- new.env(parent = emptyenv()))

  expect_equal(so$version(), "0.8.1")
  expect_equal(so_version(), "0.8.1")

  info <- so$info()
  expect_equal(info$version, "0.8.1")
  expect_equal(info$wave, "Waves 1-5")
  expect_equal(info$binding, "savvy")
  expect_true(all(c(
    "so-core", "so-special", "so-dist", "so-linalg", "so-autodiff", "so-optim",
    "so-formula", "so-infer", "so-stats", "so-reg", "so-panel", "so-tsa", "so-learners",
    "so-causal", "so-survival", "so-multivar", "so-bayes", "so-survey", "so-spatial"
  ) %in% info$crates))

  # ALL 18/18 domains must be active, locked environments with zero planned stubs
  all_18_mods <- c(
    "special", "dist", "linalg", "formula", "optim", "infer", "post",
    "stats", "reg", "panel", "tsa",
    "learners", "causal", "survival", "multivar", "bayes",
    "survey", "spatial"
  )
  for (m in all_18_mods) {
    expect_true(exists(m, envir = so, inherits = FALSE), info = m)
    expect_true(is.environment(so[[m]]), info = m)
    expect_true(environmentIsLocked(so[[m]]), info = m)
    expect_true(bindingIsLocked(m, so), info = m)
    mod_names <- ls(so[[m]], all.names = TRUE)
    expect_gt(length(mod_names), 0L)
    expect_true(
      all(vapply(mod_names, bindingIsLocked, logical(1L), env = so[[m]])),
      info = m
    )
    expect_false(exists("status", envir = so[[m]], inherits = FALSE), info = m)
    expect_false(exists("available", envir = so[[m]], inherits = FALSE), info = m)
  }

  # Both adding and replacing bindings inside module environments must fail.
  expect_error(so$infer$injected <- 123)
  expect_error(so$infer$mean <- function(...) -1)

  # Exact locked domain binding counts for v0.9.0 Tier-A + Flagship parity.
  expect_identical(length(ls(so$special, all.names = TRUE)), 86L)
  expect_identical(length(ls(so$dist, all.names = TRUE)), 27L)
  expect_identical(length(ls(so$linalg, all.names = TRUE)), 44L)
  expect_true(exists("sparse_spd_trace_ainv_b", envir = so$linalg, inherits = FALSE))
  expect_identical(length(ls(so$formula, all.names = TRUE)), 13L)
  expect_true(exists("parse_multi", envir = so$formula, inherits = FALSE))
  expect_identical(length(ls(so$optim, all.names = TRUE)), 26L)
  expect_identical(length(ls(so$infer, all.names = TRUE)), 80L)
  expect_true(exists("weighted_mean_estimate", envir = so$infer, inherits = FALSE))
  expect_true(all(c("estimate_vec", "compare", "pool_rubin") %in% ls(so$infer, all.names = TRUE)))
  expect_identical(length(ls(so$post, all.names = TRUE)), 8L)
  expect_identical(length(ls(so$stats, all.names = TRUE)), 221L)
  expect_true(exists("weighted_stats", envir = so$stats, inherits = FALSE))
  expect_true(exists("etable", envir = so, inherits = FALSE))
  expect_true(bindingIsLocked("etable", so))
  expect_identical(length(ls(so$reg, all.names = TRUE)), 88L)
  expect_identical(length(ls(so$panel, all.names = TRUE)), 46L)
  expect_true(exists("iv", envir = so$panel, inherits = FALSE))
  expect_true(all(c(
    "feglm", "feglm_fit", "fepois", "fepois_fit", "fenegbin", "fenegbin_fit",
    "feols_multi", "feglm_multi", "fepois_multi", "fenegbin_multi",
    "ritest_feols", "ritest_ols", "nonlinear_gmm", "el_estimating_eq"
  ) %in% ls(so$panel, all.names = TRUE)))
  expect_identical(length(ls(so$tsa, all.names = TRUE)), 98L)
  expect_identical(length(ls(so$learners, all.names = TRUE)), 24L)
  expect_identical(length(ls(so$causal, all.names = TRUE)), 73L)
  expect_identical(length(ls(so$survival, all.names = TRUE)), 34L)
  expect_identical(length(ls(so$multivar, all.names = TRUE)), 69L)
  expect_identical(length(ls(so$bayes, all.names = TRUE)), 82L)
  expect_identical(length(ls(so$survey, all.names = TRUE)), 24L)
  expect_identical(length(ls(so$spatial, all.names = TRUE)), 58L)
  expect_true(all(c("design", "glm", "coxph", "fay_herriot") %in% ls(so$survey, all.names = TRUE)))
  expect_true(all(c("weights_grid", "sar", "sem", "fem_spde", "csr_envelope") %in% ls(so$spatial, all.names = TRUE)))
  expect_true(exists("posterior_estimate", envir = so$bayes, inherits = FALSE))
  expect_true(exists("sample_walnuts", envir = so$bayes, inherits = FALSE))
  expect_true(exists("sample_mclmc", envir = so$bayes, inherits = FALSE))
  expect_true(all(c(
    "eval_marginal_laplace", "fit_marginal_laplace",
    "formula", "fit_formula",
    "eval_pointwise_log_lik", "sample_posterior_predictive",
    "sbc_from_ranks", "sbc_from_draws", "sbc_check",
    "loo_pit", "loo_pit_continuous", "loo_pit_discrete", "loo_pit_discrete_cdf",
    "ess_adjusted_bh_test", "idata_to_arrow"
  ) %in% ls(so$bayes, all.names = TRUE)))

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

  ap1 <- so_avg_predictions(f1, newdata = mtcars)
  ap2 <- so$post$avg_predictions(f1, newdata = mtcars)
  expect_equal(ap1$estimates, ap2$estimates, tolerance = 1e-14)
  expect_equal(ap1$std_errors, ap2$std_errors, tolerance = 1e-14)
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
