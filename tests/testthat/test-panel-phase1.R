test_that("PanelVcovSpec MultiWayCluster and DriscollKraay work in so_feols and so_feols_fit", {
  set.seed(701)
  n_firms <- 16L
  n_years <- 10L
  panel <- expand.grid(firm = seq_len(n_firms), year = seq_len(n_years))
  n <- nrow(panel)
  firm_fe <- rnorm(n_firms, sd = 1.5)
  year_fe <- rnorm(n_years, sd = 0.8)
  panel$x1 <- rnorm(n)
  panel$x2 <- rnorm(n)
  # Common year shock + firm-specific AR(1) error for non-trivial clustering & DK covariance
  year_shock <- rnorm(n_years, sd = 0.5)[panel$year]
  firm_shock <- rnorm(n_firms, sd = 0.5)[panel$firm]
  panel$y <- 2.1 * panel$x1 - 1.3 * panel$x2 +
    firm_fe[panel$firm] + year_fe[panel$year] + year_shock + firm_shock + rnorm(n, sd = 0.3)

  fit_ols <- so_feols(y ~ x1 + x2 | firm + year, data = panel, vcov = "OLS")
  fit_mw <- so_feols(
    y ~ x1 + x2 | firm + year,
    data = panel,
    vcov = "MultiWayCluster",
    cluster = c("firm", "year")
  )
  fit_mw_auto <- so_feols(
    y ~ x1 + x2 | firm + year,
    data = panel,
    vcov = "Cluster",
    cluster = c("firm", "year")
  )
  fit_dk <- so_feols(
    y ~ x1 + x2 | firm + year,
    data = panel,
    vcov = "DriscollKraay",
    time_ids = "year",
    lags = 2L
  )

  # Point estimates are identical across all covariance specifications
  expect_equal(unname(coef(fit_mw)), unname(coef(fit_ols)), tolerance = 1e-12)
  expect_equal(unname(coef(fit_mw_auto)), unname(coef(fit_ols)), tolerance = 1e-12)
  expect_equal(unname(coef(fit_dk)), unname(coef(fit_ols)), tolerance = 1e-12)

  # MultiWayCluster via explicit name matches Cluster with 2-element column vector
  expect_equal(vcov(fit_mw), vcov(fit_mw_auto), tolerance = 1e-13)
  expect_true(all(is.finite(vcov(fit_mw))))
  expect_true(all(diag(vcov(fit_mw)) > 0))
  expect_true(isSymmetric(vcov(fit_mw), tol = 1e-12))

  # DriscollKraay matches matrix escape hatch
  fit_dk_mat <- so_feols_fit(
    panel$y,
    cbind(x1 = panel$x1, x2 = panel$x2),
    list(panel$firm, panel$year),
    vcov = "DriscollKraay",
    time_ids = panel$year,
    lags = 2L
  )
  expect_equal(vcov(fit_dk), vcov(fit_dk_mat), tolerance = 1e-12)
  expect_true(all(diag(vcov(fit_dk)) > 0))

  # MultiWayCluster via matrix escape hatch with list of cluster vectors
  fit_mw_mat <- so_feols_fit(
    panel$y,
    cbind(x1 = panel$x1, x2 = panel$x2),
    list(panel$firm, panel$year),
    vcov = "MultiWayCluster",
    cluster = list(panel$firm, panel$year)
  )
  expect_equal(vcov(fit_mw), vcov(fit_mw_mat), tolerance = 1e-12)
})

test_that("so_feols_prepare and so_feols_multi match so_feols_fit to machine precision", {
  set.seed(702)
  n_u <- 15L
  n_t <- 8L
  unit <- rep(seq_len(n_u), each = n_t)
  time <- rep(seq_len(n_t), times = n_u)
  n <- n_u * n_t
  X <- cbind(x1 = rnorm(n), x2 = rnorm(n))
  fe_u <- rnorm(n_u)[unit]
  fe_t <- rnorm(n_t)[time]
  y1 <- 1.5 * X[, 1L] - 0.8 * X[, 2L] + fe_u + fe_t + rnorm(n, sd = 0.25)
  y2 <- -0.7 * X[, 1L] + 2.4 * X[, 2L] + 0.5 * fe_u - fe_t + rnorm(n, sd = 0.3)
  Y <- cbind(out1 = y1, out2 = y2)

  fit1_ref <- so_feols_fit(y1, X, list(unit, time), vcov = "HC1")
  fit2_ref <- so_feols_fit(y2, X, list(unit, time), vcov = "HC1")

  # PreparedFeOls
  prep <- so_feols_prepare(X, list(unit, time), vcov = "HC1")
  expect_s3_class(prep, "so_prepared_feols")
  expect_equal(prep$n_obs_input, n)
  expect_equal(prep$n_features, 2L)
  expect_output(print(prep), "PreparedFeOls")

  p1 <- prep$fit_outcome(y1)
  expect_s3_class(p1, "so_feols")
  expect_equal(coef(p1), coef(fit1_ref), tolerance = 1e-11)
  expect_equal(vcov(p1), vcov(fit1_ref), tolerance = 1e-11)

  # Override vcov on PreparedFeOls::fit_outcome
  p1_dk <- prep$fit_outcome(y1, vcov = "DriscollKraay", time_ids = time, lags = 1L)
  ref_dk <- so_feols_fit(y1, X, list(unit, time), vcov = "DriscollKraay", time_ids = time, lags = 1L)
  expect_equal(vcov(p1_dk), vcov(ref_dk), tolerance = 1e-11)

  # PreparedFeOls::fit_outcomes
  p_batch <- prep$fit_outcomes(Y)
  expect_equal(names(p_batch), c("out1", "out2"))
  expect_equal(coef(p_batch$out1), coef(fit1_ref), tolerance = 1e-11)
  expect_equal(coef(p_batch$out2), coef(fit2_ref), tolerance = 1e-11)

  # FeOlsModel::fit_multi
  m_batch <- so_feols_multi(Y, X, list(unit, time), vcov = "HC1")
  expect_equal(names(m_batch), c("out1", "out2"))
  expect_equal(coef(m_batch$out1), coef(fit1_ref), tolerance = 1e-11)
  expect_equal(vcov(m_batch$out2), vcov(fit2_ref), tolerance = 1e-11)

  # MissingPolicy::Omit on joint missing rows in so_feols_multi
  Y_na <- Y
  Y_na[5L, 1L] <- NA_real_
  Y_na[12L, 2L] <- NA_real_
  expect_error(so_feols_multi(Y_na, X, list(unit, time), missing = "raise"))
  m_omit <- so_feols_multi(Y_na, X, list(unit, time), missing = "omit")
  keep <- setdiff(seq_len(n), c(5L, 12L))
  ref1_omit <- so_feols_fit(y1[keep], X[keep, , drop = FALSE], list(unit[keep], time[keep]))
  expect_equal(coef(m_omit$out1), coef(ref1_omit), tolerance = 1e-11)
})

test_that("so_pooled_ols, so_between, and so_first_difference match exact base R stats::lm oracles", {
  set.seed(703)
  n_u <- 25L
  n_t <- 6L
  entity <- rep(seq_len(n_u), each = n_t)
  time <- rep(seq_len(n_t), times = n_u)
  n <- n_u * n_t
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  alpha_i <- rnorm(n_u, sd = 1.2)[entity]
  y <- 1.0 + 2.0 * x1 - 0.75 * x2 + alpha_i + rnorm(n, sd = 0.4)

  X_int <- cbind("(Intercept)" = 1.0, x1 = x1, x2 = x2)
  X_noint <- cbind(x1 = x1, x2 = x2)

  # 1. Pooled OLS vs stats::lm
  fit_pool <- so_pooled_ols(y, X_int, vcov = "OLS")
  ref_pool <- stats::lm(y ~ x1 + x2)
  expect_s3_class(fit_pool, "so_pooled_ols")
  expect_s3_class(fit_pool, "so_panel_fit")
  expect_equal(unname(coef(fit_pool)), unname(coef(ref_pool)), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_pool)), unname(vcov(ref_pool)), tolerance = 1e-10)
  expect_equal(residuals(fit_pool), unname(residuals(ref_pool)), tolerance = 1e-11)
  expect_equal(nobs(fit_pool), n)
  expect_equal(nrow(confint(fit_pool)), 3L)
  expect_s3_class(summary(fit_pool), "so_summary")
  expect_output(print(fit_pool), "Pooled OLS")

  # Pooled OLS with DriscollKraay and MultiWayCluster
  fit_pool_dk <- so_pooled_ols(y, X_int, vcov = "DriscollKraay", time_ids = time, lags = 1L)
  fit_pool_mw <- so_pooled_ols(y, X_int, vcov = "MultiWayCluster", cluster = list(entity, time))
  expect_true(all(diag(vcov(fit_pool_dk)) > 0))
  expect_true(all(diag(vcov(fit_pool_mw)) > 0))

  # 2. Between OLS vs stats::lm on entity means
  fit_btw <- so_between(y, X_int, entity)
  df_ent <- stats::aggregate(cbind(y, x1, x2) ~ entity, FUN = mean)
  ref_btw <- stats::lm(y ~ x1 + x2, data = df_ent)
  expect_s3_class(fit_btw, "so_between")
  expect_equal(unname(coef(fit_btw)), unname(coef(ref_btw)), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_btw)), unname(vcov(ref_btw)), tolerance = 1e-10)
  expect_equal(nobs(fit_btw), n_u)

  # 3. First Difference vs stats::lm on manual within-entity differences
  fit_fd <- so_first_difference(y, X_noint, entity, time)
  dy <- numeric(0)
  dx1 <- numeric(0)
  dx2 <- numeric(0)
  for (u in seq_len(n_u)) {
    idx <- which(entity == u)
    dy <- c(dy, diff(y[idx]))
    dx1 <- c(dx1, diff(x1[idx]))
    dx2 <- c(dx2, diff(x2[idx]))
  }
  ref_fd <- stats::lm(dy ~ dx1 + dx2 - 1)
  expect_s3_class(fit_fd, "so_first_difference")
  expect_equal(unname(coef(fit_fd)), unname(coef(ref_fd)), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_fd)), unname(vcov(ref_fd)), tolerance = 1e-10)
  expect_equal(nobs(fit_fd), n_u * (n_t - 1L))

  # First Difference with DriscollKraay SE
  fit_fd_dk <- so_first_difference(y, X_noint, entity, time, vcov = "DriscollKraay", lags = 1L)
  expect_true(all(diag(vcov(fit_fd_dk)) > 0))

  # NA input rejected cleanly
  y_bad <- y
  y_bad[3L] <- NA_real_
  expect_error(so_pooled_ols(y_bad, X_int))
})

test_that("so_random_effects, so_hausman_test, and so_pesaran_cd_test match econometric theory", {
  set.seed(704)
  n_u <- 40L
  n_t <- 8L
  entity <- rep(seq_len(n_u), each = n_t)
  time <- rep(seq_len(n_t), times = n_u)
  n <- n_u * n_t

  # Exogenous random-effects DGP with between + within regressor variation
  # (so RE is strictly more efficient than FE and V_FE - V_RE is positive definite)
  alpha_i <- rnorm(n_u, sd = 0.8)[entity]
  x1 <- rnorm(n_u, sd = 1.0)[entity] + rnorm(n, sd = 0.7)
  x2 <- rnorm(n_u, sd = 1.0)[entity] + rnorm(n, sd = 0.7)
  y_exog <- 1.0 + 2.0 * x1 - 1.2 * x2 + alpha_i + rnorm(n, sd = 0.5)

  X_int <- cbind("(Intercept)" = 1.0, x1 = x1, x2 = x2)
  X_slopes <- cbind(x1 = x1, x2 = x2)

  re_sa <- so_random_effects(y_exog, X_int, entity, method = "swamy_arora")
  re_wh <- so_random_effects(y_exog, X_int, entity, method = "wallace_hussain")
  re_nl <- so_random_effects(y_exog, X_int, entity, method = "nerlove")

  expect_s3_class(re_sa, "so_random_effects")
  expect_equal(unname(coef(re_sa)[c("x1", "x2")]), c(2.0, -1.2), tolerance = 0.15)
  expect_equal(unname(coef(re_wh)[c("x1", "x2")]), c(2.0, -1.2), tolerance = 0.15)
  expect_equal(unname(coef(re_nl)[c("x1", "x2")]), c(2.0, -1.2), tolerance = 0.15)
  expect_gt(re_sa$sigma_alpha2, 0.2)
  expect_gt(re_sa$sigma_u2, 0.05)
  expect_true(re_sa$rho > 0 && re_sa$rho < 1)

  # Hausman test on exogenous RE DGP (model-object interface + raw interface)
  fe_exog <- so_feols_fit(y_exog, X_slopes, list(entity))
  h_exog <- so_hausman_test(fe_exog, re_sa)
  h_exog_raw <- so_hausman_test(
    coef(fe_exog),
    vcov(fe_exog),
    coef(re_sa)[c("x1", "x2")],
    vcov(re_sa)[c("x1", "x2"), c("x1", "x2")]
  )
  expect_s3_class(h_exog, "so_hausman_test")
  expect_s3_class(h_exog, "so_htest")
  expect_equal(h_exog$statistic, h_exog_raw$statistic, tolerance = 1e-12)
  expect_equal(h_exog$p.value, h_exog_raw$p.value, tolerance = 1e-12)
  expect_gt(h_exog$p.value, 0.05)

  # Correlated entity-effect DGP (Hausman MUST strongly reject RE)
  x1_corr <- 0.7 * alpha_i + rnorm(n_u, sd = 0.9)[entity] + rnorm(n, sd = 0.5)
  y_corr <- 1.0 + 2.0 * x1_corr - 1.2 * x2 + 1.5 * alpha_i + rnorm(n, sd = 0.4)
  X_corr_int <- cbind("(Intercept)" = 1.0, x1 = x1_corr, x2 = x2)
  X_corr_sl <- cbind(x1 = x1_corr, x2 = x2)
  fe_corr <- so_feols_fit(y_corr, X_corr_sl, list(entity))
  re_corr <- so_random_effects(y_corr, X_corr_int, entity, method = "swamy_arora")
  h_corr <- so_hausman_test(fe_corr, re_corr)
  expect_lt(h_corr$p.value, 1e-3)

  # Pesaran CD test: independent residuals vs common-factor residuals
  resid_indep <- rnorm(n)
  cd_indep <- so_pesaran_cd_test(resid_indep, entity, time)
  expect_s3_class(cd_indep, "so_pesaran_cd_test")
  expect_s3_class(cd_indep, "so_htest")
  expect_gt(cd_indep$p.value, 0.01)

  common_f <- rnorm(n_t, sd = 2.0)[time]
  resid_dep <- common_f + rnorm(n, sd = 0.3)
  cd_dep <- so_pesaran_cd_test(resid_dep, entity, time)
  expect_lt(cd_dep$p.value, 1e-6)
  expect_gt(cd_dep$statistic, 5.0)
})

test_that("so_dynamic_panel_gmm recovers AR(1) persistence under Difference and System GMM", {
  set.seed(705)
  n_u <- 80L
  n_t <- 7L
  rho_true <- 0.6
  beta_true <- 1.5

  entity <- integer(n_u * n_t)
  time <- integer(n_u * n_t)
  y <- numeric(n_u * n_t)
  x <- numeric(n_u * n_t)

  idx <- 1L
  for (u in seq_len(n_u)) {
    alpha_u <- rnorm(1L, sd = 1.0)
    x_u <- rnorm(n_t)
    y_prev <- alpha_u / (1.0 - rho_true) + rnorm(1L, sd = 0.5)
    for (t in seq_len(n_t)) {
      y_curr <- rho_true * y_prev + beta_true * x_u[t] + alpha_u + rnorm(1L, sd = 0.4)
      entity[idx] <- u
      time[idx] <- t
      y[idx] <- y_curr
      x[idx] <- x_u[t]
      y_prev <- y_curr
      idx <- idx + 1L
    }
  }
  X_exog <- matrix(x, ncol = 1L, dimnames = list(NULL, "x1"))

  ab <- so_dynamic_panel_gmm(
    y, entity, time,
    x_exog = X_exog,
    method = "difference",
    two_step = TRUE,
    windmeijer = TRUE
  )
  bb <- so_dynamic_panel_gmm(
    y, entity, time,
    x_exog = X_exog,
    method = "system",
    two_step = TRUE,
    windmeijer = TRUE,
    collapse = TRUE
  )

  expect_s3_class(ab, "so_dynamic_panel_gmm")
  expect_equal(unname(coef(ab)["L1.y"]), rho_true, tolerance = 0.2)
  expect_equal(unname(coef(ab)["x1"]), beta_true, tolerance = 0.2)
  expect_true(ab$windmeijer_applied)
  expect_s3_class(ab$hansen_j, "so_htest")
  expect_s3_class(ab$ar1_test, "so_htest")
  expect_s3_class(ab$ar2_test, "so_htest")
  expect_gt(ab$ar2_test$p.value, 0.05)

  expect_s3_class(bb, "so_dynamic_panel_gmm")
  expect_equal(unname(coef(bb)["L1.y"]), rho_true, tolerance = 0.15)
  expect_equal(unname(coef(bb)["x1"]), beta_true, tolerance = 0.15)
})

test_that("so_sur, so_three_sls, and so_fama_macbeth satisfy exact theoretical & R lm parity", {
  # 1. SUR: identical regressors across equations == OLS exactly (Zellner theorem)
  set.seed(706)
  n <- 120L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  e_shared <- rnorm(n, sd = 0.8)
  e1 <- e_shared + rnorm(n, sd = 0.4)
  e2 <- 0.9 * e_shared + rnorm(n, sd = 0.4)
  y1 <- 1.0 + 2.0 * x1 - 0.5 * x2 + e1
  y2 <- -0.5 + 1.2 * x1 + 1.8 * x3 + e2

  X_same <- cbind("(Intercept)" = 1.0, x1 = x1, x2 = x2)
  sur_same <- so_sur(list(
    eq1 = list(y = y1, x = X_same),
    eq2 = list(y = y2, x = X_same)
  ))
  ols1 <- stats::lm(y1 ~ x1 + x2)
  ols2 <- stats::lm(y2 ~ x1 + x2)
  expect_s3_class(sur_same, "so_sur")
  expect_equal(unname(sur_same$equations$eq1$coefficients), unname(coef(ols1)), tolerance = 1e-10)
  expect_equal(unname(sur_same$equations$eq2$coefficients), unname(coef(ols2)), tolerance = 1e-10)
  expect_lt(sur_same$breusch_pagan_lm$p.value, 0.05)

  # SUR with distinct regressors & iterated FGLS (correctly specified -> strong cross-eq correlation)
  X1 <- cbind("(Intercept)" = 1.0, x1 = x1, x2 = x2)
  X2 <- cbind("(Intercept)" = 1.0, x1 = x1, x3 = x3)
  sur_diff <- so_sur(list(eq1 = list(y = y1, x = X1), eq2 = list(y = y2, x = X2)), iterated = TRUE)
  expect_true(sur_diff$converged)
  expect_lt(sur_diff$breusch_pagan_lm$p.value, 1e-4)
  expect_equal(unname(sur_diff$equations$eq1$coefficients), c(1.0, 2.0, -0.5), tolerance = 0.25)
  expect_equal(unname(sur_diff$equations$eq2$coefficients), c(-0.5, 1.2, 1.8), tolerance = 0.25)

  # 2. 3SLS simultaneous system
  set.seed(707)
  n3 <- 300L
  z1 <- rnorm(n3)
  z2 <- rnorm(n3)
  z3 <- rnorm(n3)
  u_c <- rnorm(n3, sd = 0.5)
  u1 <- u_c + rnorm(n3, sd = 0.4)
  u2 <- 0.7 * u_c + rnorm(n3, sd = 0.4)
  endog1 <- 0.9 * z1 + 0.5 * z2 + 0.6 * u1 + rnorm(n3, sd = 0.3)
  endog2 <- 0.8 * z2 - 0.6 * z3 + 0.5 * u2 + rnorm(n3, sd = 0.3)
  y_s1 <- 1.0 + 2.0 * endog1 - 0.5 * z1 + u1
  y_s2 <- -0.5 + 1.5 * endog2 + 0.8 * z3 + u2

  Z_sys <- cbind("(Intercept)" = 1.0, z1 = z1, z2 = z2, z3 = z3)
  fit_3sls <- so_three_sls(
    equations = list(
      eq1 = list(y = y_s1, x = cbind("(Intercept)" = 1.0, endog1 = endog1, z1 = z1)),
      eq2 = list(y = y_s2, x = cbind("(Intercept)" = 1.0, endog2 = endog2, z3 = z3))
    ),
    instruments = Z_sys
  )
  expect_s3_class(fit_3sls, "so_three_sls")
  expect_equal(unname(fit_3sls$equations$eq1$coefficients), c(1.0, 2.0, -0.5), tolerance = 0.2)
  expect_equal(unname(fit_3sls$equations$eq2$coefficients), c(-0.5, 1.5, 0.8), tolerance = 0.2)
  expect_equal(fit_3sls$n_instruments, 4L)

  # 3. Fama-MacBeth two-pass asset pricing + Shanken + GRS
  set.seed(708)
  T_len <- 120L
  N_assets <- 15L
  K_fac <- 2L
  F_mat <- cbind(
    mkt = rnorm(T_len, mean = 0.008, sd = 0.04),
    hml = rnorm(T_len, mean = 0.004, sd = 0.03)
  )
  B_true <- cbind(
    runif(N_assets, 0.5, 1.5),
    runif(N_assets, -0.8, 0.8)
  )
  R_mat <- F_mat %*% t(B_true) + matrix(rnorm(T_len * N_assets, sd = 0.015), nrow = T_len)

  fm_cl <- so_fama_macbeth(R_mat, F_mat, se_method = "fama_macbeth")
  fm_nw <- so_fama_macbeth(R_mat, F_mat, se_method = "newey_west", hac_lags = 3L)
  fm_sh <- so_fama_macbeth(R_mat, F_mat, se_method = "shanken")

  expect_s3_class(fm_cl, "so_fama_macbeth")
  # Pass-1 betas match exact asset-by-asset stats::lm
  lm_asset1 <- stats::lm(R_mat[, 1L] ~ F_mat)
  expect_equal(unname(fm_cl$betas[1L, ]), unname(coef(lm_asset1)[-1L]), tolerance = 1e-11)
  expect_equal(fm_cl$alphas[1L], unname(coef(lm_asset1)[1L]), tolerance = 1e-11)
  # Risk premia are identical across SE methods; Shanken inflates FM covariance
  expect_equal(coef(fm_cl), coef(fm_nw), tolerance = 1e-12)
  expect_equal(coef(fm_cl), coef(fm_sh), tolerance = 1e-12)
  expect_gt(fm_sh$shanken_factor, 0)
  expect_true(all(diag(vcov(fm_sh)) >= diag(vcov(fm_cl)) - 1e-12))
  # GRS test under zero true alphas does not strongly reject
  expect_s3_class(fm_cl$grs_test, "so_htest")
  expect_gt(fm_cl$grs_test$p.value, 0.01)
})

test_that("so_event_study, so_sun_abraham, so_borusyak_imputation, and so_honest_did work end-to-end", {
  set.seed(709)
  n_u <- 60L
  n_t <- 8L
  unit <- rep(seq_len(n_u), each = n_t)
  time <- rep(seq_len(n_t), times = n_u)
  # 20 never-treated (0), 20 treated at t=5 (tau=2.0), 20 treated at t=7 (tau=4.0)
  cohort <- rep(c(rep(0L, 20L), rep(5L, 20L), rep(7L, 20L)), each = n_t)
  alpha_u <- rep(rnorm(n_u, sd = 0.8), each = n_t)
  gamma_t <- rep(0.3 * seq_len(n_t), times = n_u)
  tau_it <- ifelse(cohort == 5L & time >= 5L, 2.0, ifelse(cohort == 7L & time >= 7L, 4.0, 0.0))
  y <- alpha_u + gamma_t + tau_it + rnorm(n_u * n_t, sd = 0.2)

  # 1. Canonical TWFE Event Study (homogeneous staggered effect -> uncontaminated pre-trends)
  tau_homog <- ifelse(cohort > 0L & time >= cohort, 2.5, 0.0)
  y_homog <- alpha_u + gamma_t + tau_homog + rnorm(n_u * n_t, sd = 0.2)
  es <- so_event_study(y_homog, unit, time, cohort, ref_period = -1L, min_event = -3L, max_event = 2L)
  expect_s3_class(es, "so_event_study")
  expect_true(is.data.frame(es$estimates))
  expect_s3_class(es$pretrend_test, "so_htest")
  expect_gt(es$pretrend_test$p.value, 0.05)
  expect_true(es$estimates$estimate[es$estimates$event_time == 0L] > 2.0)

  # 2. Sun & Abraham (2021)
  sa <- so_sun_abraham(y, unit, time, cohort, ref_period = -1L)
  expect_s3_class(sa, "so_sun_abraham")
  expect_true(is.data.frame(sa$estimates))
  # Post event times: e=0 (both cohorts: avg 3.0), e=1 (both: 3.0), e=2 (cohort 5: 2.0), e=3 (cohort 5: 2.0)
  expect_gt(sa$overall_att, 2.0)
  expect_lt(sa$overall_att, 3.5)
  expect_gt(sa$pretrend_test$p.value, 0.05)

  # 3. Borusyak, Jaravel & Spiess (2024) Imputation DiD
  bjs <- so_borusyak_imputation(y, unit, time, cohort)
  expect_s3_class(bjs, "so_borusyak_imputation")
  expect_true(is.data.frame(bjs$dynamic_estimates))
  # Exact treated cell average: 20*4 cells with tau=2 + 20*2 cells with tau=4 => (160 + 160) / 120 = 2.667
  expect_equal(bjs$overall_att, 8.0 / 3.0, tolerance = 0.2)
  expect_gt(bjs$overall_se, 0)
  expect_equal(bjs$n_treated_unidentified, 0L)

  # 4. Rambachan & Roth (2023) HonestDiD sensitivity on EventStudy output
  n_post <- nrow(es$estimates) - es$n_pre
  l_vec <- rep(1.0 / n_post, n_post)
  hd_rm <- so_honest_did(
    coef(es),
    vcov(es),
    n_pre = es$n_pre,
    l_vec = l_vec,
    method = "relative_magnitudes",
    m_bar = 0.5
  )
  hd_sd <- so_honest_did(
    coef(es),
    vcov(es),
    n_pre = es$n_pre,
    l_vec = l_vec,
    method = "smoothness",
    m = 0.1
  )
  expect_s3_class(hd_rm, "so_honest_did")
  expect_output(print(hd_rm), "HonestDiD")
  expect_lte(hd_rm$identified_set_lower, hd_rm$point_estimate + 1e-10)
  expect_gte(hd_rm$identified_set_upper, hd_rm$point_estimate - 1e-10)
  expect_lte(hd_rm$robust_ci[1L], hd_rm$identified_set_lower + 1e-10)
  expect_gte(hd_rm$robust_ci[2L], hd_rm$identified_set_upper - 1e-10)
  expect_true(!is.null(hd_rm$breakdown_m) && hd_rm$breakdown_m > 0)

  expect_s3_class(hd_sd, "so_honest_did")
  expect_lte(hd_sd$robust_ci[1L], hd_sd$identified_set_lower + 1e-10)
  expect_gte(hd_sd$robust_ci[2L], hd_sd$identified_set_upper - 1e-10)
})

test_that("so_synthetic_did and so_augmented_synth recover true treatment effects", {
  set.seed(710)
  n_u <- 18L
  n_t <- 12L
  treat_time <- 9L # 1-based: 8 pre-periods, 4 post-periods
  treated_units <- c(1L, 2L, 3L)

  # Low-rank factor panel with true ATT = 3.5
  u_fe <- rnorm(n_u, sd = 1.0)
  t_fe <- seq_len(n_t) * 0.4
  loadings <- rnorm(n_u, sd = 0.6)
  factors <- sin(seq_len(n_t) / 2.0)
  Y <- outer(u_fe, rep(1.0, n_t)) + outer(rep(1.0, n_u), t_fe) +
    outer(loadings, factors) + matrix(rnorm(n_u * n_t, sd = 0.15), nrow = n_u)
  Y[treated_units, treat_time:n_t] <- Y[treated_units, treat_time:n_t] + 3.5

  # Synthetic DiD with all 3 SE methods
  sdid_pl <- so_synthetic_did(Y, treated_units, treat_time, se_method = "placebo", n_reps = 50L, seed = 42L)
  sdid_jk <- so_synthetic_did(Y, treated_units, treat_time, se_method = "jackknife")
  sdid_bt <- so_synthetic_did(Y, treated_units, treat_time, se_method = "bootstrap", n_reps = 50L, seed = 42L)

  expect_s3_class(sdid_pl, "so_synthetic_did")
  expect_equal(sdid_pl$att, 3.5, tolerance = 0.35)
  expect_equal(sdid_jk$att, sdid_pl$att, tolerance = 1e-12)
  expect_equal(sdid_bt$att, sdid_pl$att, tolerance = 1e-12)
  expect_gt(sdid_pl$std_error, 0)
  expect_gt(sdid_jk$std_error, 0)
  expect_gt(sdid_bt$std_error, 0)
  expect_equal(sum(sdid_pl$unit_weights), 1.0, tolerance = 1e-6)
  expect_equal(sum(sdid_pl$time_weights), 1.0, tolerance = 1e-6)
  expect_equal(sdid_pl$treated_units, treated_units)
  expect_equal(sdid_pl$treat_time, treat_time)

  # Ridge-Augmented Synthetic Control (single treated unit with level offset so Ridge bias-corrects)
  Y_ascm <- Y
  Y_ascm[1L, ] <- 0.5 * Y[4L, ] + 0.5 * Y[5L, ] + 0.3 +
    c(rep(0.0, treat_time - 1L), rep(3.5, n_t - treat_time + 1L))
  ascm <- so_augmented_synth(Y_ascm, treated_unit = 1L, treat_time = treat_time)
  expect_s3_class(ascm, "so_augmented_synth")
  expect_equal(ascm$att, 3.5, tolerance = 0.3)
  expect_equal(sum(ascm$scm_weights), 1.0, tolerance = 1e-6)
  expect_equal(sum(ascm$ascm_weights), 1.0, tolerance = 1e-5)
  expect_lte(ascm$pre_rmspe_ascm, ascm$pre_rmspe_scm + 1e-6)
})

test_that("so_rdd_density_test, so_iv_c_statistic, and so_iv_endogeneity_c_statistic detect violations", {
  # 1. CJM (2020) RDD density test: smooth vs manipulated running variable
  set.seed(711)
  r_smooth <- runif(2000L, min = -1.0, max = 1.0)
  d_smooth <- so_rdd_density_test(r_smooth, cutoff = 0.0)
  expect_s3_class(d_smooth, "so_rdd_density_test")
  expect_s3_class(d_smooth, "so_htest")
  expect_gt(d_smooth$p.value, 0.05)
  expect_lt(abs(d_smooth$density_left - 0.5), 0.15)
  expect_lt(abs(d_smooth$density_right - 0.5), 0.15)

  # Manipulated running variable: twice as many units right above 0
  r_manip <- c(runif(200L, -1.0, 0.0), runif(500L, 0.0, 1.0))
  d_manip <- so_rdd_density_test(r_manip, cutoff = 0.0)
  expect_lt(d_manip$p.value, 0.01)
  expect_gt(d_manip$diff, 0.1)

  # 2. IV C-statistic (instrument exogeneity) & Endogeneity C-statistic
  set.seed(712)
  n <- 400L
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  u <- rnorm(n, sd = 0.5)
  z3_bad <- rnorm(n) + 0.8 * u # invalid instrument correlated with error
  x_ctrl <- rnorm(n)

  # Endogenous regressor correlated with u
  d_endog <- 0.8 * z1 + 0.6 * z2 + 0.3 * z3_bad + 0.7 * u + rnorm(n, sd = 0.3)
  y <- 1.0 + 2.0 * d_endog - 0.5 * x_ctrl + u

  X_exog <- cbind("(Intercept)" = 1.0, x_ctrl = x_ctrl)
  X_endog <- cbind(d = d_endog)
  Z_all <- cbind(z1 = z1, z2 = z2, z3_bad = z3_bad)

  # Valid instrument z2 (column 2) vs invalid instrument z3_bad (column 3)
  c_valid <- so_iv_c_statistic(y, X_endog, cbind(z1 = z1, z2 = z2), suspect_indices = 2L, x_exog = X_exog, vcov = "HC1")
  c_bad <- so_iv_c_statistic(y, X_endog, Z_all, suspect_indices = 3L, x_exog = X_exog, vcov = "HC1")
  expect_s3_class(c_valid, "so_iv_c_statistic")
  expect_s3_class(c_valid, "so_htest")
  expect_gt(c_valid$p.value, 0.05)
  expect_lt(c_bad$p.value, 1e-4)

  # Endogeneity C-statistic: truly endogenous vs truly exogenous regressor
  e_endog <- so_iv_endogeneity_c_statistic(
    y, X_endog, cbind(z1 = z1, z2 = z2),
    x_exog = X_exog, tested_endog_indices = 1L, vcov = "HC1"
  )
  expect_s3_class(e_endog, "so_iv_endogeneity_c_statistic")
  expect_s3_class(e_endog, "so_htest")
  expect_lt(e_endog$p.value, 1e-4)

  d_exog <- 0.8 * z1 + 0.6 * z2 + rnorm(n, sd = 0.4)
  y_exog <- 1.0 + 2.0 * d_exog - 0.5 * x_ctrl + u
  e_exog <- so_iv_endogeneity_c_statistic(
    y_exog, cbind(d = d_exog), cbind(z1 = z1, z2 = z2),
    x_exog = X_exog, vcov = "HC1"
  )
  expect_gt(e_exog$p.value, 0.05)
})
