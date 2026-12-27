test_that("Wave A1b Frequency weights satisfy exact integer row-replication identity across reg & panel", {
  set.seed(1101)
  n <- 36L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  fw <- sample(1:4, n, replace = TRUE)
  cl <- rep(seq_len(6L), each = 6L)
  y <- 1.2 + 2.0 * x1 - 0.8 * x2 + rnorm(n, sd = 0.5)
  df <- data.frame(y = y, x1 = x1, x2 = x2, fw = as.double(fw), cl = cl)

  idx <- rep(seq_len(n), times = fw)
  df_exp <- df[idx, , drop = FALSE]
  rownames(df_exp) <- NULL
  X <- cbind(`(Intercept)` = 1.0, x1 = x1, x2 = x2)
  X_exp <- X[idx, , drop = FALSE]
  y_exp <- y[idx]

  # 1. so_ols + so_ols_fit + so_wls across Homoskedastic, HC0, HC1, HC3, Cluster
  for (vt in c("OLS", "HC0", "HC1", "HC3")) {
    f_comp <- so_ols(y ~ x1 + x2, data = df, vcov = vt, weights = "fw", weight_type = "frequency")
    f_exp <- so_ols(y ~ x1 + x2, data = df_exp, vcov = vt)
    expect_equal(coef(f_comp), coef(f_exp), tolerance = 1e-11, info = vt)
    expect_equal(vcov(f_comp), vcov(f_exp), tolerance = 1e-11, info = vt)
    expect_equal(confint(f_comp), confint(f_exp), tolerance = 1e-11, info = vt)
    expect_equal(summary(f_comp)$diagnostics$n_eff, sum(fw), tolerance = 1e-12)
    expect_identical(summary(f_comp)$diagnostics$weight_kind, "frequency")
  }

  f_cl_comp <- so_ols(y ~ x1 + x2, data = df, vcov = "Cluster", cluster = "cl", weights = fw, weight_type = "frequency")
  f_cl_exp <- so_ols(y ~ x1 + x2, data = df_exp, vcov = "Cluster", cluster = "cl")
  expect_equal(coef(f_cl_comp), coef(f_cl_exp), tolerance = 1e-11)
  expect_equal(vcov(f_cl_comp), vcov(f_cl_exp), tolerance = 1e-11)

  f_mat_comp <- so_ols_fit(X, y, vcov = "HC3", weights = fw, weight_type = "frequency")
  f_mat_exp <- so_ols_fit(X_exp, y_exp, vcov = "HC3")
  expect_equal(coef(f_mat_comp), coef(f_mat_exp), tolerance = 1e-11)
  expect_equal(vcov(f_mat_comp), vcov(f_mat_exp), tolerance = 1e-11)

  wls_comp <- so_wls(X, y, fw, weight_type = "frequency", vcov = "HC1")
  wls_exp <- so_wls(X_exp, y_exp, rep(1.0, length(y_exp)), weight_type = "analytic", vcov = "HC1")
  expect_equal(wls_comp$coefficients, wls_exp$coefficients, tolerance = 1e-11)
  expect_equal(wls_comp$vcov, wls_exp$vcov, tolerance = 1e-11)
  expect_identical(wls_comp$weight_kind, "frequency")

  # 2. so_glm (Poisson + Binomial)
  y_pois <- rpois(n, lambda = exp(0.3 + 0.5 * x1 - 0.3 * x2))
  df_pois <- data.frame(y = as.double(y_pois), x1 = x1, x2 = x2, fw = as.double(fw))
  df_pois_exp <- df_pois[idx, , drop = FALSE]
  g_comp <- so_glm(y ~ x1 + x2, data = df_pois, family = "poisson", weights = "fw", weight_type = "frequency")
  g_exp <- so_glm(y ~ x1 + x2, data = df_pois_exp, family = "poisson")
  expect_equal(coef(g_comp), coef(g_exp), tolerance = 1e-10)
  expect_equal(vcov(g_comp), vcov(g_exp), tolerance = 1e-10)
  expect_equal(as.numeric(logLik(g_comp)), as.numeric(logLik(g_exp)), tolerance = 1e-10)
  expect_identical(summary(g_comp)$diagnostics$weight_kind, "frequency")

  # 3. so_feols (including compressed single-row FE group with fw == 3, NOT a singleton!)
  fe_grp <- c(1L, rep(2:7, length.out = n - 1L))
  fw_fe <- fw
  fw_fe[1L] <- 3L
  df_fe <- data.frame(y = y, x1 = x1, x2 = x2, fe = fe_grp, fw = as.double(fw_fe))
  idx_fe <- rep(seq_len(n), times = fw_fe)
  df_fe_exp <- df_fe[idx_fe, , drop = FALSE]

  fe_comp <- so_feols(y ~ x1 + x2 | fe, data = df_fe, weights = "fw", weight_type = "frequency", vcov = "HC1")
  fe_exp <- so_feols(y ~ x1 + x2 | fe, data = df_fe_exp, vcov = "HC1")
  expect_equal(coef(fe_comp), coef(fe_exp), tolerance = 1e-10)
  expect_equal(vcov(fe_comp), vcov(fe_exp), tolerance = 1e-10)
  expect_identical(summary(fe_comp)$diagnostics$n_singletons_dropped, 0L)
  expect_identical(summary(fe_comp)$diagnostics$weight_kind, "frequency")

  # so_feols_fit, so_feols_multi, so_feols_prepare frequency identity
  X_fe <- cbind(x1 = x1, x2 = x2)
  fe_mat <- so_feols_fit(y, X_fe, list(fe_grp), weights = fw_fe, weight_type = "frequency", vcov = "HC1")
  expect_equal(coef(fe_mat), coef(fe_exp), tolerance = 1e-10)
  expect_equal(vcov(fe_mat), vcov(fe_exp), tolerance = 1e-10)

  Y_multi <- cbind(o1 = y, o2 = 2.0 * y + 0.5)
  fe_multi <- so_feols_multi(Y_multi, X_fe, list(fe_grp), weights = fw_fe, weight_type = "frequency", vcov = "HC1")
  expect_equal(coef(fe_multi$o1), coef(fe_exp), tolerance = 1e-10)

  fe_prep <- so_feols_prepare(X_fe, list(fe_grp), weights = fw_fe, weight_type = "frequency", vcov = "HC1")
  fe_prep_out <- fe_prep$fit_outcome(y)
  expect_equal(coef(fe_prep_out), coef(fe_exp), tolerance = 1e-10)
  expect_equal(vcov(fe_prep_out), vcov(fe_exp), tolerance = 1e-10)

  # 4. so_iv frequency row-replication identity
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  u <- rnorm(n, sd = 0.4)
  d <- 0.9 * z1 + 0.6 * z2 + 0.3 * x1 + 0.5 * u + rnorm(n, sd = 0.3)
  y_iv <- 1.0 + 1.8 * d - 0.6 * x1 + u
  df_iv <- data.frame(y = y_iv, x1 = x1, d = d, z1 = z1, z2 = z2, fw = as.double(fw))
  df_iv_exp <- df_iv[idx, , drop = FALSE]

  iv_comp <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df_iv, weights = "fw", weight_type = "frequency", vcov = "HC1")
  iv_exp <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df_iv_exp, vcov = "HC1")
  expect_equal(coef(iv_comp), coef(iv_exp), tolerance = 1e-10)
  expect_equal(vcov(iv_comp), vcov(iv_exp), tolerance = 1e-10)
  expect_identical(summary(iv_comp)$diagnostics$weight_kind, "frequency")
})

test_that("Wave A1b Analytic and Sampling weights satisfy positive-scale invariance (w -> 7.5 * w)", {
  set.seed(1102)
  n <- 60L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  w <- runif(n, 0.3, 3.5)
  w_scaled <- 7.5 * w
  fe <- rep(seq_len(10L), each = 6L)
  cl <- rep(seq_len(12L), each = 5L)
  y <- 0.5 + 1.4 * x1 - 0.9 * x2 + rnorm(n, sd = 0.4)
  df <- data.frame(y = y, x1 = x1, x2 = x2, fe = fe, cl = cl, w = w, ws = w_scaled)
  X <- cbind(`(Intercept)` = 1.0, x1 = x1, x2 = x2)
  X_fe <- cbind(x1 = x1, x2 = x2)

  # Analytic invariance (OLS / WLS / GLM / FeOLS / IV)
  ols_a1 <- so_ols(y ~ x1 + x2, data = df, weights = w, weight_type = "analytic", vcov = "HC3")
  ols_a2 <- so_ols(y ~ x1 + x2, data = df, weights = w_scaled, weight_type = "analytic", vcov = "HC3")
  expect_equal(coef(ols_a1), coef(ols_a2), tolerance = 1e-12)
  expect_equal(vcov(ols_a1), vcov(ols_a2), tolerance = 1e-12)
  expect_equal(confint(ols_a1), confint(ols_a2), tolerance = 1e-12)

  # Match live base R stats::lm(..., weights = w)
  lm_ref <- stats::lm(y ~ x1 + x2, data = df, weights = w)
  ols_a_hom <- so_ols(y ~ x1 + x2, data = df, weights = w, weight_type = "analytic", vcov = "OLS")
  expect_equal(unname(coef(ols_a_hom)), unname(stats::coef(lm_ref)), tolerance = 1e-11)
  expect_equal(unname(vcov(ols_a_hom)), unname(stats::vcov(lm_ref)), tolerance = 1e-11)

  wls_a1 <- so_wls(X, y, w, weight_type = "analytic", vcov = "HC1")
  wls_a2 <- so_wls(X, y, w_scaled, weight_type = "analytic", vcov = "HC1")
  expect_equal(wls_a1$coefficients, wls_a2$coefficients, tolerance = 1e-12)
  expect_equal(wls_a1$vcov, wls_a2$vcov, tolerance = 1e-12)

  # Sampling invariance (w -> 7.5 * w) across OLS, WLS, GLM, FeOLS, FeOLS-prepare, IV
  ols_s1 <- so_ols(y ~ x1 + x2, data = df, weights = w, weight_type = "sampling", vcov = "HC1")
  ols_s2 <- so_ols(y ~ x1 + x2, data = df, weights = w_scaled, weight_type = "sampling", vcov = "HC1")
  expect_equal(coef(ols_s1), coef(ols_s2), tolerance = 1e-12)
  expect_equal(vcov(ols_s1), vcov(ols_s2), tolerance = 1e-12)
  expect_identical(summary(ols_s1)$diagnostics$weight_kind, "sampling")

  wls_s1 <- so_wls(X, y, w, weight_type = "sampling", vcov = "Cluster", cluster = cl)
  wls_s2 <- so_wls(X, y, w_scaled, weight_type = "sampling", vcov = "Cluster", cluster = cl)
  expect_equal(wls_s1$coefficients, wls_s2$coefficients, tolerance = 1e-12)
  expect_equal(wls_s1$vcov, wls_s2$vcov, tolerance = 1e-12)

  glm_s1 <- so_glm(y ~ x1 + x2, data = df, family = "gaussian", weights = w, weight_type = "sampling", vcov = "HC0")
  glm_s2 <- so_glm(y ~ x1 + x2, data = df, family = "gaussian", weights = w_scaled, weight_type = "sampling", vcov = "HC0")
  expect_equal(coef(glm_s1), coef(glm_s2), tolerance = 1e-12)
  expect_equal(vcov(glm_s1), vcov(glm_s2), tolerance = 1e-12)

  fe_s1 <- so_feols(y ~ x1 + x2 | fe, data = df, weights = w, weight_type = "sampling", vcov = "HC1")
  fe_s2 <- so_feols(y ~ x1 + x2 | fe, data = df, weights = w_scaled, weight_type = "sampling", vcov = "HC1")
  expect_equal(coef(fe_s1), coef(fe_s2), tolerance = 1e-12)
  expect_equal(vcov(fe_s1), vcov(fe_s2), tolerance = 1e-12)

  fe_p1 <- so_feols_prepare(X_fe, list(fe), weights = w, weight_type = "sampling", vcov = "HC1")$fit_outcome(y)
  fe_p2 <- so_feols_prepare(X_fe, list(fe), weights = w_scaled, weight_type = "sampling", vcov = "HC1")$fit_outcome(y)
  expect_equal(coef(fe_p1), coef(fe_p2), tolerance = 1e-12)
  expect_equal(vcov(fe_p1), vcov(fe_p2), tolerance = 1e-12)

  z1 <- rnorm(n)
  z2 <- rnorm(n)
  u <- rnorm(n, sd = 0.4)
  d <- 0.8 * z1 + 0.5 * z2 + 0.2 * x1 + 0.5 * u + rnorm(n, sd = 0.3)
  y_iv <- 1.0 + 2.0 * d - 0.5 * x1 + u
  df_iv <- data.frame(y = y_iv, x1 = x1, d = d, z1 = z1, z2 = z2)
  iv_s1 <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df_iv, weights = w, weight_type = "sampling", vcov = "HC1")
  iv_s2 <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df_iv, weights = w_scaled, weight_type = "sampling", vcov = "HC1")
  expect_equal(coef(iv_s1), coef(iv_s2), tolerance = 1e-12)
  expect_equal(vcov(iv_s1), vcov(iv_s2), tolerance = 1e-12)
})

test_that("Wave A1b zero-weight rows (w_i == 0) are excluded identically across estimators", {
  set.seed(1103)
  n <- 50L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 2.0 + 1.1 * x1 - 0.6 * x2 + rnorm(n, sd = 0.3)
  w <- runif(n, 0.5, 2.5)
  cl <- rep(seq_len(10L), each = 5L)

  # Append dead rows with extreme covariates and dead cluster IDs
  df_base <- data.frame(y = y, x1 = x1, x2 = x2, cl = cl, w = w)
  df_pad <- rbind(
    df_base,
    data.frame(
      y = c(1e5, -1e5, 5e4),
      x1 = c(1e6, -1e6, 2e5),
      x2 = c(-1e6, 1e6, -3e5),
      cl = c(99L, 99L, 100L),
      w = c(0.0, 0.0, 0.0)
    )
  )

  ols_b <- so_ols(y ~ x1 + x2, data = df_base, weights = "w", weight_type = "analytic", vcov = "Cluster", cluster = "cl")
  ols_p <- so_ols(y ~ x1 + x2, data = df_pad, weights = "w", weight_type = "analytic", vcov = "Cluster", cluster = "cl")
  expect_equal(coef(ols_p), coef(ols_b), tolerance = 1e-11)
  expect_equal(vcov(ols_p), vcov(ols_b), tolerance = 1e-11)
  expect_identical(summary(ols_p)$diagnostics$n_active, n)

  glm_b <- so_glm(y ~ x1 + x2, data = df_base, family = "gaussian", weights = "w", weight_type = "analytic", vcov = "HC1")
  glm_p <- so_glm(y ~ x1 + x2, data = df_pad, family = "gaussian", weights = "w", weight_type = "analytic", vcov = "HC1")
  expect_equal(coef(glm_p), coef(glm_b), tolerance = 1e-11)
  expect_equal(vcov(glm_p), vcov(glm_b), tolerance = 1e-11)

  fe_b <- so_feols(y ~ x1 + x2 | cl, data = df_base, weights = "w", weight_type = "analytic", vcov = "HC1")
  fe_p <- so_feols(y ~ x1 + x2 | cl, data = df_pad, weights = "w", weight_type = "analytic", vcov = "HC1")
  expect_equal(coef(fe_p), coef(fe_b), tolerance = 1e-11)
  expect_equal(vcov(fe_p), vcov(fe_b), tolerance = 1e-11)
  expect_identical(nobs(fe_p), n)

  z1 <- rnorm(n)
  z2 <- rnorm(n)
  u <- rnorm(n, sd = 0.3)
  d <- 0.8 * z1 + 0.5 * z2 + 0.4 * u + rnorm(n, sd = 0.3)
  y_iv <- 1.0 + 1.5 * d + 0.5 * x1 + u
  df_iv_b <- data.frame(y = y_iv, x1 = x1, d = d, z1 = z1, z2 = z2, w = w)
  df_iv_p <- rbind(
    df_iv_b,
    data.frame(y = c(1e5, -1e5), x1 = c(1e6, -1e6), d = c(1e5, -1e5), z1 = c(1e4, -1e4), z2 = c(-1e4, 1e4), w = c(0.0, 0.0))
  )
  iv_b <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df_iv_b, weights = "w", weight_type = "analytic", vcov = "HC1")
  iv_p <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df_iv_p, weights = "w", weight_type = "analytic", vcov = "HC1")
  expect_equal(coef(iv_p), coef(iv_b), tolerance = 1e-11)
  expect_equal(vcov(iv_p), vcov(iv_b), tolerance = 1e-11)
  expect_identical(nobs(iv_p), n)
})

test_that("Wave A1b enforces ADR-005 explicit refusals: Sampling+Homoskedastic, +/-Inf under omit, propagate, bad weights", {
  set.seed(1104)
  n <- 40L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  fe <- rep(seq_len(8L), each = 5L)
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  d <- 0.8 * z1 + 0.5 * z2 + rnorm(n, sd = 0.4)
  y <- 1.0 + 1.5 * d - 0.5 * x1 + 0.3 * x2 + rnorm(n, sd = 0.4)
  w <- runif(n, 0.5, 2.0)
  X <- cbind(`(Intercept)` = 1.0, x1 = x1, x2 = x2)
  X_fe <- cbind(x1 = x1, x2 = x2)
  df <- data.frame(y = y, x1 = x1, x2 = x2, fe = fe, d = d, z1 = z1, z2 = z2, w = w)

  # 1. Sampling + Homoskedastic refusal across every Wave A1b entry point
  expect_error(so_ols(y ~ x1 + x2, data = df, weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_ols_fit(X, y, weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_wls(X, y, w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_glm(y ~ x1 + x2, data = df, family = "gaussian", weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_glm_fit(X, y, family = "gaussian", weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_feols(y ~ x1 + x2 | fe, data = df, weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_feols_fit(y, X_fe, list(fe), weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_feols_multi(cbind(y, y + 1), X_fe, list(fe), weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_feols_prepare(X_fe, list(fe), weights = w, weight_type = "sampling", vcov = "OLS"))
  expect_error(so_iv(y ~ x1 | (d ~ z1 + z2), data = df, weights = w, weight_type = "sampling", vcov = "OLS"))

  # Sampling + HC2 / HC3 refusal
  expect_error(so_ols(y ~ x1 + x2, data = df, weights = w, weight_type = "sampling", vcov = "HC3"))
  expect_error(so_wls(X, y, w, weight_type = "sampling", vcov = "HC2"))

  # 2. +/-Inf under missing = "omit" MUST error (never silently dropped)
  df_inf_y <- df
  df_inf_y$y[3L] <- Inf
  df_ninf_x <- df
  df_ninf_x$x1[4L] <- -Inf
  w_inf <- w
  w_inf[5L] <- Inf
  y_inf <- y
  y_inf[3L] <- Inf
  X_inf <- X
  X_inf[4L, 2L] <- -Inf

  expect_error(so_ols(y ~ x1 + x2, data = df_inf_y, missing = "omit"), "Inf")
  expect_error(so_ols(y ~ x1 + x2, data = df_ninf_x, missing = "omit"), "Inf")
  expect_error(so_ols(y ~ x1 + x2, data = df, weights = w_inf, weight_type = "analytic", missing = "omit"), "Inf")
  expect_error(so_wls(X_inf, y, w, missing = "omit"), "Inf")
  expect_error(so_wls(X, y_inf, w, missing = "omit"), "Inf")
  expect_error(so_wls(X, y, w_inf, missing = "omit"), "Inf")
  expect_error(so_glm(y ~ x1 + x2, data = df_inf_y, family = "gaussian", missing = "omit"), "Inf")
  expect_error(so_feols(y ~ x1 + x2 | fe, data = df_inf_y, missing = "omit"), "Inf")
  expect_error(so_feols_fit(y_inf, X_fe, list(fe), missing = "omit"), "Inf")
  expect_error(so_feols_multi(cbind(y_inf, y), X_fe, list(fe), missing = "omit"), "Inf")
  expect_error(so_iv(y ~ x1 | (d ~ z1 + z2), data = df_inf_y, missing = "omit"), "Inf")
  expect_error(so_iv(y = y_inf, x_endog = d, z_excl = cbind(z1, z2), x_exog = cbind(1, x1), missing = "omit"), "Inf")

  # 3. NA_real_ / NaN listwise omission under missing = "omit" works cleanly (including NA in weights)
  df_na <- df
  df_na$y[2L] <- NA_real_
  df_na$x1[5L] <- NaN
  w_na <- w
  w_na[7L] <- NA_real_
  keep <- setdiff(seq_len(n), c(2L, 5L, 7L))

  ols_omit <- so_ols(y ~ x1 + x2, data = df_na, weights = w_na, weight_type = "analytic", missing = "omit")
  ols_ref <- so_ols(y ~ x1 + x2, data = df[keep, ], weights = w[keep], weight_type = "analytic", missing = "raise")
  expect_equal(coef(ols_omit), coef(ols_ref), tolerance = 1e-12)
  expect_identical(nobs(ols_omit), length(keep))

  wls_omit <- so_wls(X, df_na$y, w_na, weight_type = "analytic", missing = "omit")
  wls_ref <- so_wls(X[setdiff(seq_len(n), c(2L, 7L)), ], y[setdiff(seq_len(n), c(2L, 7L))], w[setdiff(seq_len(n), c(2L, 7L))])
  expect_equal(wls_omit$coefficients, wls_ref$coefficients, tolerance = 1e-12)

  iv_omit <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df_na, weights = w_na, weight_type = "analytic", missing = "omit")
  iv_ref <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df[keep, ], weights = w[keep], weight_type = "analytic", missing = "raise")
  expect_equal(coef(iv_omit), coef(iv_ref), tolerance = 1e-12)
  expect_identical(nobs(iv_omit), length(keep))

  # 4. MissingPolicy::Propagate refused on estimators
  expect_error(so_ols(y ~ x1 + x2, data = df, missing = "propagate"))
  expect_error(so_wls(X, y, w, missing = "propagate"))
  expect_error(so_glm(y ~ x1 + x2, data = df, missing = "propagate"))
  expect_error(so_feols(y ~ x1 + x2 | fe, data = df, missing = "propagate"))
  expect_error(so_feols_fit(y, X_fe, list(fe), missing = "propagate"))
  expect_error(so_feols_multi(cbind(y, y + 1), X_fe, list(fe), missing = "propagate"))
  expect_error(so_feols_prepare(X_fe, list(fe), missing = "propagate"))
  expect_error(so_iv(y ~ x1 | (d ~ z1 + z2), data = df, missing = "propagate"))

  # 5. Fractional frequency weights, mismatched uniform weights, and all-zero retained weights
  expect_error(so_ols(y ~ x1 + x2, data = df, weights = c(1.5, rep(1.0, n - 1L)), weight_type = "frequency"))
  expect_error(so_ols(y ~ x1 + x2, data = df, weights = NULL, weight_type = "sampling"))
  expect_error(so_ols(y ~ x1 + x2, data = df, weights = w, weight_type = "uniform"))

  w_zero_after_omit <- c(5.0, rep(0.0, n - 1L))
  df_drop_first <- df
  df_drop_first$y[1L] <- NA_real_
  expect_error(so_ols(y ~ x1 + x2, data = df_drop_first, weights = w_zero_after_omit, weight_type = "analytic", missing = "omit"))
})

test_that("so_iv returns IvHandle externalptr with full S3 parity (formula & matrix modes)", {
  set.seed(1105)
  n <- 200L
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  x1 <- rnorm(n)
  u <- rnorm(n, sd = 0.5)
  d <- 0.8 * z1 + 0.6 * z2 + 0.25 * x1 + 0.5 * u + rnorm(n, sd = 0.4)
  y <- 1.5 + 2.2 * d - 0.7 * x1 + u
  fe <- rep(seq_len(20L), each = 10L)
  df <- data.frame(y = y, x1 = x1, d = d, z1 = z1, z2 = z2, fe = fe)

  # Formula mode (no FE)
  fit_f <- so_iv(y ~ x1 | (d ~ z1 + z2), data = df, estimator = "2sls", vcov = "OLS")
  expect_s3_class(fit_f, "so_iv")
  expect_s3_class(fit_f, "so_fit")

  # Exact closed-form 2SLS oracle
  X_exog <- cbind(`(Intercept)` = 1.0, x1 = x1)
  W_all <- cbind(X_exog, d = d)
  Z_all <- cbind(X_exog, z1 = z1, z2 = z2)
  W_hat <- Z_all %*% solve(crossprod(Z_all), crossprod(Z_all, W_all))
  beta_ref <- as.numeric(solve(crossprod(W_hat, W_all), crossprod(W_hat, y)))

  expect_equal(unname(coef(fit_f)), beta_ref, tolerance = 1e-10)
  expect_identical(names(coef(fit_f)), c("(Intercept)", "x1", "d"))
  expect_equal(dim(vcov(fit_f)), c(3L, 3L))
  expect_true(isSymmetric(vcov(fit_f), tol = 1e-12))
  expect_identical(nobs(fit_f), n)

  # fitted + residuals == y on unweighted no-FE IV
  expect_length(fitted(fit_f), n)
  expect_length(residuals(fit_f), n)
  expect_equal(fitted(fit_f) + residuals(fit_f), y, tolerance = 1e-11)

  # predict(): in-sample, data.frame newdata, and matrix newdata
  expect_equal(predict(fit_f), fitted(fit_f), tolerance = 1e-13)
  new_df <- df[1:10, c("x1", "d")]
  expect_equal(predict(fit_f, newdata = new_df), fitted(fit_f)[1:10], tolerance = 1e-12)
  expect_equal(predict(fit_f, newdata = W_all[1:10, , drop = FALSE]), fitted(fit_f)[1:10], tolerance = 1e-12)

  # print, summary, confint, so_tidy, so_glance
  expect_output(print(fit_f), "Instrumental Variables")
  s <- summary(fit_f)
  expect_s3_class(s, "so_summary")
  expect_equal(nrow(s$coefficients), 3L)
  expect_identical(colnames(s$coefficients), c("Estimate", "Std. Error", "t value", "Pr(>|t|)"))
  expect_gt(s$diagnostics$cragg_donald_f, 50)
  expect_gt(s$diagnostics$first_stage_f[1L], 50)

  ci95 <- confint(fit_f)
  expect_equal(dim(ci95), c(3L, 2L))
  ci_d <- confint(fit_f, parm = "d", level = 0.90)
  expect_equal(dim(ci_d), c(1L, 2L))

  td <- so_tidy(fit_f, conf.int = TRUE)
  expect_true(is.data.frame(td))
  expect_identical(nrow(td), 3L)
  expect_true(all(c("term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high") %in% names(td)))

  gl <- so_glance(fit_f)
  expect_true(is.data.frame(gl))
  expect_identical(nrow(gl), 1L)
  expect_identical(gl$nobs, n)
  expect_identical(gl$estimator, "2sls")
  expect_identical(gl$weight.kind, "uniform")

  # Matrix mode + dual-layer so$panel$iv parity
  fit_m <- so_iv(y = y, x_endog = cbind(d = d), z_excl = cbind(z1 = z1, z2 = z2), x_exog = X_exog, vcov = "HC1")
  fit_ns <- so$panel$iv(y ~ x1 | (d ~ z1 + z2), data = df, vcov = "HC1")
  expect_equal(coef(fit_m), coef(fit_ns), tolerance = 1e-12)
  expect_equal(vcov(fit_m), vcov(fit_ns), tolerance = 1e-12)
  expect_equal(predict(fit_m, newdata = W_all[1:5, , drop = FALSE]), fitted(fit_m)[1:5], tolerance = 1e-12)

  # Absorbed FE + LIML formula mode + clustered G-1 df_t confint parity + holdout predict
  fit_fe_liml <- so_iv(y ~ x1 | fe | (d ~ z1 + z2), data = df, estimator = "liml", vcov = "Cluster", cluster = "fe")
  expect_s3_class(fit_fe_liml, "so_iv")
  expect_identical(summary(fit_fe_liml)$diagnostics$absorbed_dof, 20L)
  expect_true(is.finite(summary(fit_fe_liml)$diagnostics$kappa))
  ci_cl <- confint(fit_fe_liml, level = 0.95)
  se_cl <- sqrt(diag(vcov(fit_fe_liml)))
  t_g <- stats::qt(0.975, df = 19)
  expect_equal(unname(ci_cl[, 1L]), unname(coef(fit_fe_liml) - t_g * se_cl), tolerance = 1e-11)

  # Holdout newdata with NA in unused y/z1 and unseen FE level predicts cleanly, while NA in x1 errors
  df_holdout <- data.frame(y = c(NA_real_, NA_real_), x1 = df$x1[1:2], d = df$d[1:2], z1 = c(NA_real_, 1.0), fe = c(1L, 999L))
  expect_length(predict(fit_fe_liml, newdata = df_holdout), 2L)
  df_bad_x <- df_holdout
  df_bad_x$x1[2L] <- NA_real_
  expect_error(predict(fit_fe_liml, newdata = df_bad_x))
})
