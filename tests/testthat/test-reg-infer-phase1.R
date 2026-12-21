test_that("Phase 1 shared enums: Driscoll-Kraay, MultiWay Cluster, Bootstrap vcov & NegBin/Tweedie/Power GLM", {
  set.seed(101)
  n_firms <- 12L
  n_years <- 10L
  panel <- expand.grid(firm = seq_len(n_firms), year = seq_len(n_years))
  n <- nrow(panel)
  panel$x1 <- rnorm(n)
  panel$x2 <- rnorm(n)
  panel$y <- 1.0 + 1.5 * panel$x1 - 0.8 * panel$x2 + rnorm(n, sd = 0.6)

  # Multi-way cluster vcov via formula & matrix
  fit_mw <- so_ols(y ~ x1 + x2, data = panel, vcov = "Cluster", cluster = c("firm", "year"))
  v_mw <- vcov(fit_mw)
  expect_equal(dim(v_mw), c(3L, 3L))
  expect_equal(v_mw, t(v_mw), tolerance = 1e-13)
  expect_true(all(eigen(v_mw, symmetric = TRUE, only.values = TRUE)$values >= -1e-11))

  # Driscoll-Kraay vcov
  fit_dk <- so_ols(y ~ x1 + x2, data = panel, vcov = "DriscollKraay", cluster = "year", lags = 2L)
  v_dk <- vcov(fit_dk)
  expect_equal(dim(v_dk), c(3L, 3L))
  expect_equal(v_dk, t(v_dk), tolerance = 1e-13)
  expect_true(all(diag(v_dk) > 0))

  # Bootstrap vcov
  fit_boot <- so_ols(y ~ x1 + x2, data = panel, vcov = "Bootstrap")
  v_boot <- vcov(fit_boot)
  expect_equal(dim(v_boot), c(3L, 3L))
  expect_equal(v_boot, t(v_boot), tolerance = 1e-13)
  expect_true(all(diag(v_boot) > 0))

  # GLM NegativeBinomial, Tweedie, and Power link
  df_cnt <- data.frame(
    x = rnorm(120L),
    y_cnt = stats::rnbinom(120L, size = 2.0, mu = 5.0),
    y_pos = stats::rgamma(120L, shape = 4.0, rate = 2.0)
  )
  g_nb <- so_glm(y_cnt ~ x, data = df_cnt, family = "negbin", nb_alpha = 0.5)
  expect_true(all(is.finite(coef(g_nb))))

  g_tw <- so_glm(y_pos ~ x, data = df_cnt, family = "tweedie", tweedie_power = 1.5)
  expect_true(all(is.finite(coef(g_tw))))

  g_pw1 <- so_glm(y_pos ~ x, data = df_cnt, family = "gaussian", link = "power", link_power = 0.5)
  g_pw2 <- so_glm(y_pos ~ x, data = df_cnt, family = "gaussian", link = "power(0.5)")
  expect_equal(unname(coef(g_pw1)), unname(coef(g_pw2)), tolerance = 1e-12)
})

test_that("Phase 1 so-infer: PreparedFeOls, BootstrapJointEstimate, ess_basic_matrix, and hac_mean_test", {
  set.seed(202)
  n_firms <- 14L
  n_years <- 8L
  panel <- expand.grid(firm = seq_len(n_firms), year = seq_len(n_years))
  n <- nrow(panel)
  panel$id <- seq_len(n)
  panel$x1 <- rnorm(n)
  panel$x2 <- rnorm(n)
  fe_f <- rnorm(n_firms)[panel$firm]
  fe_t <- rnorm(n_years)[panel$year]
  panel$y1 <- 2.0 * panel$x1 - 1.0 * panel$x2 + fe_f + fe_t + rnorm(n, sd = 0.3)
  panel$y2 <- 0.5 * panel$x1 + 1.5 * panel$x2 - fe_f + fe_t + rnorm(n, sd = 0.3)

  s <- so_infer_sample(panel, unit = "id", cluster = "firm", time = "year")
  X <- cbind(panel$x1, panel$x2)
  fe_list <- list(panel$firm, panel$year)

  # 1. PreparedFeOls matches direct fe_ols_xy and composes across outcomes
  prep <- so_infer_prepare_fe_ols(s, X, fe_groups = fe_list)
  expect_s3_class(prep, "so_infer_prepared_fe_ols")
  expect_output(print(prep), "so_infer_prepared_fe_ols")
  expect_identical(prep$.handle$n_obs_input(), n)
  expect_identical(prep$.handle$n_features(), 2L)

  e_direct <- so_infer_fe_ols_xy(s, panel$y1, X, fe_list, target_col = 1L)
  e_prep1 <- so_infer_prepared_fe_ols_estimate(prep, panel$y1, target_col = 1L)
  expect_equal(e_prep1$.handle$value(), e_direct$.handle$value(), tolerance = 1e-12)

  inf_direct <- so_infer_infer(e_direct, vcov = "cr0")
  inf_prep <- so_infer_infer(e_prep1, vcov = "cr0")
  expect_equal(inf_prep$std_error, inf_direct$std_error, tolerance = 1e-12)

  all_y1 <- so_infer_prepared_fe_ols_estimate_all(prep, panel$y1)
  expect_length(all_y1, 2L)
  expect_equal(all_y1[[1L]]$.handle$value(), e_prep1$.handle$value(), tolerance = 1e-13)

  e_prep2 <- so_infer_prepared_fe_ols_estimate(prep, panel$y2, target_col = 1L)
  sur_diff <- so_infer_infer(e_prep1 - e_prep2, vcov = "cr0")
  expect_identical(sur_diff$status, "ok")
  expect_true(is.finite(sur_diff$std_error) && sur_diff$std_error > 0)

  # 2. BootstrapJointEstimate (ols_joint_xy & from_replicates)
  s_ols <- so_infer_sample_from_ids(seq_len(60L))
  plan <- so_infer_resampling_plan(s_ols, scheme = "iid", n_replicates = 120L, seed = 17)
  X_b <- cbind(1.0, rnorm(60L), rnorm(60L))
  y_b <- 1.0 + 2.0 * X_b[, 2L] - 1.0 * X_b[, 3L] + rnorm(60L, sd = 0.5)

  joint <- so_infer_bootstrap_ols_joint_xy(plan, X_b, y_b)
  expect_s3_class(joint, "so_infer_bootstrap_joint")
  expect_output(print(joint), "so_infer_bootstrap_joint")
  expect_identical(joint$.handle$n_params(), 3L)
  expect_identical(joint$.handle$n_replicates(), 120L)

  v_j <- so_infer_bootstrap_joint_vcov(joint)
  se_j <- so_infer_bootstrap_joint_std_errors(joint)
  expect_equal(dim(v_j), c(3L, 3L))
  expect_equal(sqrt(diag(v_j)), unname(se_j), tolerance = 1e-12)

  c2 <- so_infer_bootstrap_joint_component(joint, 2L)
  c3 <- so_infer_bootstrap_joint_component(joint, 3L)
  ctr <- so_infer_bootstrap_joint_contrast(joint, c(0.0, 1.0, -1.0), label = "b2_minus_b3")
  expect_equal(ctr$.handle$estimate(), (c2 - c3)$.handle$estimate(), tolerance = 1e-13)
  expect_equal(
    so_infer_bootstrap_replicates(ctr),
    so_infer_bootstrap_replicates(c2 - c3),
    tolerance = 1e-13
  )

  # Round-trip from_replicates constructor
  joint2 <- so_infer_bootstrap_joint_from_replicates(
    plan,
    joint$.handle$estimates(),
    joint$.handle$replicates(),
    jackknife_loo = joint$.handle$jackknife_loo(),
    col_names = c("(Intercept)", "x1", "x2")
  )
  expect_equal(unname(so_infer_bootstrap_joint_vcov(joint2)), unname(v_j), tolerance = 1e-13)
  expect_identical(names(so_infer_bootstrap_joint_std_errors(joint2)), c("(Intercept)", "x1", "x2"))

  # 3. ess_basic_matrix
  draws_2d <- matrix(rnorm(4L * 200L), nrow = 4L, ncol = 200L)
  ess2 <- so_infer_ess_basic_matrix(draws_2d)
  expect_true(is.finite(ess2) && ess2 > 100)
  ess1 <- so_infer_ess_basic_matrix(draws_2d[1L, ])
  expect_true(is.finite(ess1) && ess1 > 20)

  # 4. hac_mean_test exact IID & sandwich::NeweyWest parity
  ts_x <- rnorm(100L, mean = 0.5, sd = 1.2)
  res0 <- so_infer_hac_mean_test(ts_x, lags = 0L, small_sample_adjust = TRUE)
  expect_equal(res0$mean, mean(ts_x), tolerance = 1e-13)
  expect_equal(res0$se, stats::sd(ts_x) / sqrt(length(ts_x)), tolerance = 1e-12)
  expect_equal(res0$t_stat, mean(ts_x) / (stats::sd(ts_x) / sqrt(length(ts_x))), tolerance = 1e-12)
  expect_identical(res0$n, 100L)

  res_nw <- so_infer_hac_mean_test(ts_x, kernel = "bartlett", lags = 3L, small_sample_adjust = TRUE)
  if (requireNamespace("sandwich", quietly = TRUE)) {
    fit_m <- stats::lm(ts_x ~ 1)
    nw_se <- sqrt(as.numeric(sandwich::NeweyWest(fit_m, lag = 3L, prewhite = FALSE, adjust = TRUE)))
    expect_equal(res_nw$se, nw_se, tolerance = 1e-10)
  }
})

test_that("Phase 1 so-reg linear extensions, covariance, and diagnostics match R oracles", {
  set.seed(303)
  n <- 90L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  X <- cbind(`(Intercept)` = 1.0, x1 = x1, x2 = x2)
  y <- 2.0 + 1.5 * x1 - 0.7 * x2 + rnorm(n, sd = 0.5)
  w <- runif(n, 0.5, 2.5)

  # WLS vs stats::lm(weights = w)
  fit_wls <- so_wls(X, y, w)
  ref_wls <- stats::lm(y ~ x1 + x2, weights = w)
  expect_equal(unname(fit_wls$coefficients), unname(stats::coef(ref_wls)), tolerance = 1e-11)
  expect_equal(unname(fit_wls$vcov), unname(stats::vcov(ref_wls)), tolerance = 1e-11)

  # GLS with diagonal Sigma == WLS with 1 / diag(Sigma)
  fit_gls <- so_gls(X, y, diag(1.0 / w))
  expect_equal(unname(fit_gls$coefficients), unname(fit_wls$coefficients), tolerance = 1e-10)

  # GLSAR with AR(1) errors
  u <- as.numeric(stats::arima.sim(list(ar = 0.6), n = n, sd = 0.4))
  y_ar <- 1.0 + 2.0 * x1 - 0.5 * x2 + u
  fit_glsar <- so_glsar(X, y_ar, rho_order = 1L)
  expect_true(fit_glsar$converged)
  expect_length(fit_glsar$rho, 1L)
  expect_true(is.finite(fit_glsar$rho[1L]))

  # Restricted LS satisfies R %*% b == q
  R <- matrix(c(0.0, 1.0, 1.0), nrow = 1L)
  q <- 1.0
  fit_rls <- so_restricted_ls(X, y, R, q)
  expect_equal(as.numeric(R %*% fit_rls$coefficients), q, tolerance = 1e-11)
  expect_s3_class(fit_rls$restriction_test, "so_htest")

  # Rolling OLS matches stats::lm on each window + supports missing = "omit"
  rol <- so_rolling_ols(X, y, window = 30L)
  expect_equal(nrow(rol$params), n - 30L + 1L)
  ref_win1 <- stats::lm(y[1:30] ~ x1[1:30] + x2[1:30])
  expect_equal(as.numeric(rol$params[1L, ]), unname(stats::coef(ref_win1)), tolerance = 1e-11)

  y_na <- y
  y_na[10L] <- NA_real_
  rol_na <- so_rolling_ols(X, y_na, window = 30L, missing = "omit")
  expect_identical(rol_na$n_obs[1L], 29L)

  # Recursive LS
  rec <- so_recursive_ls(X, y)
  expect_true(length(rec$cusum) > 0L)
  expect_true(is.logical(rec$cusum_rejects_5pct))

  # Sandwich vcov (linear & from scores), CR2, and Wild Cluster Bootstrap
  fit_lm <- stats::lm(y ~ x1 + x2)
  e <- unname(stats::residuals(fit_lm))
  v_hc3 <- so_compute_sandwich_vcov(X, e, vcov = "HC3")
  bread <- solve(crossprod(X))
  scores <- X * e
  h <- diag(X %*% bread %*% t(X))
  v_hc3_scores <- so_compute_sandwich_vcov_from_scores(
    bread,
    scores,
    vcov = "HC3",
    df_resid = n - 3,
    hat_diag = h
  )
  expect_equal(unname(v_hc3), unname(v_hc3_scores), tolerance = 1e-11)
  if (requireNamespace("sandwich", quietly = TRUE)) {
    expect_equal(unname(v_hc3), unname(sandwich::vcovHC(fit_lm, type = "HC3")), tolerance = 1e-10)
  }

  cl <- rep(seq_len(15L), each = 6L)
  cr2 <- so_compute_cr2_vcov(X, e, cl)
  expect_identical(cr2$n_clusters, 15L)
  expect_true(all(cr2$satterthwaite_df > 0))

  wcb <- so_wild_cluster_bootstrap(X, y, cl, coef_idx = 2L, null_val = 0.0, n_boot = 199L, seed = 7L)
  expect_identical(wcb$n_boot, 199L)
  expect_true(wcb$p_value >= 0 && wcb$p_value <= 1)

  # Diagnostics parity against base R
  dw <- so_durbin_watson(e)
  expect_equal(dw, sum(diff(e)^2) / sum(e^2), tolerance = 1e-12)
  expect_s3_class(so_breusch_pagan_test(X, e)$lm, "so_htest")
  expect_s3_class(so_white_test(X, e)$lm, "so_htest")
  expect_s3_class(so_breusch_godfrey_test(X, e, nlags = 2L)$lm, "so_htest")
  expect_s3_class(so_ramsey_reset_test(X, y, max_power = 3L), "so_htest")
  expect_s3_class(so_chow_test(X, y, split_idx = 45L), "so_htest")
  expect_s3_class(so_goldfeld_quandt_test(X, y, split_frac = 0.5), "so_htest")

  lr <- so_likelihood_ratio_test(-100.0, -105.0, 2.0)
  expect_equal(lr$statistic, 10.0, tolerance = 1e-12)
  expect_equal(lr$p.value, stats::pchisq(10.0, df = 2.0, lower.tail = FALSE), tolerance = 1e-12)

  # Delta method (functional & matrix forms)
  b_hat <- unname(stats::coef(fit_lm))
  V_hat <- unname(stats::vcov(fit_lm))
  dm <- so_delta_method(
    b_hat,
    V_hat,
    g = function(b) b[2L] / b[3L],
    grad = function(b) c(0.0, 1.0 / b[3L], -b[2L] / (b[3L]^2))
  )
  J_ref <- matrix(c(0.0, 1.0 / b_hat[3L], -b_hat[2L] / (b_hat[3L]^2)), nrow = 1L)
  expect_equal(dm$estimates, b_hat[2L] / b_hat[3L], tolerance = 1e-12)
  expect_equal(dm$std_errors, sqrt(as.numeric(J_ref %*% V_hat %*% t(J_ref))), tolerance = 1e-12)

  # Influence diagnostics vs stats::dfbetas / covratio / rstandard
  infl <- so_ols_influence(X, y)
  expect_equal(unname(infl$dfbetas), unname(stats::dfbetas(fit_lm)), tolerance = 1e-10)
  expect_equal(infl$covratio, unname(stats::covratio(fit_lm)), tolerance = 1e-10)
  expect_equal(
    infl$internally_studentized_residuals,
    unname(stats::rstandard(fit_lm)),
    tolerance = 1e-10
  )

  # Nested ANOVA vs stats::anova
  an <- so_anova_lm_nested(list(X[, 1:2, drop = FALSE], X), y)
  an_r <- stats::anova(stats::lm(y ~ x1), fit_lm)
  expect_equal(an$rows[[2L]]$f_statistic, an_r$F[2L], tolerance = 1e-10)
  expect_equal(an$rows[[2L]]$p_value, an_r$`Pr(>F)`[2L], tolerance = 1e-10)
})

test_that("Phase 1 so-reg GEE, Beta, Discrete Choice, Count & Selection models work and match oracles", {
  set.seed(404)
  n <- 150L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  X <- cbind(`(Intercept)` = 1.0, x1 = x1, x2 = x2)

  # Binary Logit & Probit vs stats::glm
  p_bin <- stats::plogis(-0.3 + 1.1 * x1 - 0.8 * x2)
  y_bin <- stats::rbinom(n, 1L, p_bin)
  fit_log <- so_logit(X, y_bin)
  ref_log <- stats::glm(y_bin ~ x1 + x2, family = stats::binomial(link = "logit"))
  expect_equal(unname(fit_log$coefficients), unname(stats::coef(ref_log)), tolerance = 1e-7)

  fit_prob <- so_probit(X, y_bin)
  ref_prob <- stats::glm(
    y_bin ~ x1 + x2,
    family = stats::binomial(link = "probit"),
    control = stats::glm.control(epsilon = 1e-12, maxit = 100L)
  )
  expect_equal(unname(fit_prob$coefficients), unname(stats::coef(ref_prob)), tolerance = 1e-8)

  # GEE
  grp <- rep(seq_len(30L), each = 5L)
  y_g <- 1.0 + 1.2 * x1 - 0.6 * x2 + rnorm(30L)[grp] * 0.4 + rnorm(n, sd = 0.5)
  fit_gee <- so_gee(X, y_g, grp, family = "gaussian", corr_kind = "exchangeable")
  expect_true(fit_gee$converged)
  expect_identical(fit_gee$n_clusters, 30L)

  # Beta regression
  mu_b <- stats::plogis(0.2 + 0.8 * x1 - 0.5 * x2)
  phi_true <- 15.0
  y_beta <- stats::rbeta(n, shape1 = mu_b * phi_true, shape2 = (1.0 - mu_b) * phi_true)
  y_beta <- pmin(pmax(y_beta, 1e-4), 1.0 - 1e-4)
  fit_beta <- so_beta_reg(X, y_beta, link = "logit")
  expect_true(fit_beta$converged)
  expect_true(fit_beta$phi > 0)

  # Multinomial Logit (3 classes: 0, 1, 2)
  e1 <- exp(0.5 * x1 - 0.4 * x2)
  e2 <- exp(-0.6 * x1 + 0.7 * x2)
  probs <- cbind(1.0, e1, e2) / (1.0 + e1 + e2)
  y_mn <- apply(probs, 1L, function(pr) sample(0:2, size = 1L, prob = pr))
  fit_mn <- so_mnlogit(X, y_mn, n_classes = 3L, x_new = X[1:5, ])
  expect_equal(dim(fit_mn$coefficients), c(2L, 3L))
  expect_equal(dim(fit_mn$predicted_proba), c(5L, 3L))
  expect_equal(rowSums(fit_mn$predicted_proba), rep(1.0, 5L), tolerance = 1e-12)

  # Ordered Logit (no intercept column in X)
  y_lat <- 1.0 * x1 - 0.8 * x2 + stats::rlogis(n)
  y_ord <- as.integer(cut(y_lat, breaks = c(-Inf, -0.5, 0.8, Inf))) - 1L
  fit_ord <- so_ordered(cbind(x1, x2), y_ord, link = "logit")
  expect_identical(fit_ord$n_levels, 3L)
  expect_length(fit_ord$cutpoints, 2L)
  expect_true(fit_ord$cutpoints[1L] < fit_ord$cutpoints[2L])

  # NegBin, ZIP, ZINB, Hurdle
  mu_c <- exp(0.6 + 0.5 * x1 - 0.3 * x2)
  y_nb <- stats::rnbinom(n, size = 2.0, mu = mu_c)
  fit_nb <- so_negbin(X, y_nb)
  expect_true(is.finite(fit_nb$alpha) && fit_nb$alpha > 0)

  z_zero <- stats::rbinom(n, 1L, 0.25)
  y_zi <- ifelse(z_zero == 1L, 0L, stats::rpois(n, lambda = mu_c))
  y_zinb <- ifelse(z_zero == 1L, 0L, stats::rnbinom(n, size = 2.0, mu = mu_c))
  fit_zip <- so_zip(X, y_zi)
  expect_true(is.finite(fit_zip$log_likelihood))
  fit_zinb <- so_zinb(X, y_zinb)
  expect_true(is.finite(fit_zinb$log_likelihood))
  fit_hurd <- so_hurdle(X, y_zi, kind = "poisson")
  expect_true(is.finite(fit_hurd$log_likelihood))

  # Tobit (left-censored at 0)
  y_star <- 0.5 + 1.4 * x1 - 0.9 * x2 + rnorm(n, sd = 0.8)
  y_tob <- pmax(0.0, y_star)
  fit_tob <- so_tobit(X, y_tob, lower_bound = 0.0)
  expect_true(fit_tob$n_left_censored > 0L)
  expect_true(fit_tob$sigma > 0)

  # Heckman two-step
  z_excl <- rnorm(n)
  Z_sel <- cbind(1.0, x1, z_excl)
  eps1 <- rnorm(n)
  eps2 <- 0.6 * eps1 + sqrt(1.0 - 0.36) * rnorm(n)
  sel <- (0.3 + 0.8 * x1 + 1.0 * z_excl + eps1) > 0
  y_out <- ifelse(sel, 1.5 + 1.0 * x1 - 0.5 * x2 + eps2, 0.0)
  fit_heck <- so_heckman(X, Z_sel, y_out, sel)
  expect_identical(fit_heck$n_total, n)
  expect_identical(fit_heck$n_selected, sum(sel))
  expect_true(all(is.finite(fit_heck$beta)))
})

test_that("Phase 1 so-reg Robust, Quantile, Mixed, Penalized & Nonparametric/GAM models work and match oracles", {
  set.seed(505)
  n <- 100L
  x <- seq(-2.0, 2.0, length.out = n)
  X <- cbind(`(Intercept)` = 1.0, x = x)
  y <- 1.0 + 2.0 * x + rnorm(n, sd = 0.3)
  y_out <- y
  y_out[c(5L, 50L, 95L)] <- c(25.0, -20.0, 30.0)

  # RLM (optional MASS::rlm oracle) & MM & Theil-Sen
  fit_rlm <- so_rlm(X, y_out, norm = "huber")
  expect_true(abs(fit_rlm$coefficients["x"] - 2.0) < 0.25)
  if (requireNamespace("MASS", quietly = TRUE)) {
    ref_rlm <- MASS::rlm(y_out ~ x, psi = MASS::psi.huber)
    expect_equal(unname(fit_rlm$coefficients), unname(stats::coef(ref_rlm)), tolerance = 1e-3)
  }

  fit_mm <- so_mm(X, y_out, seed = 42L)
  expect_true(abs(fit_mm$coefficients["x"] - 2.0) < 0.25)

  ts1 <- so_theil_sen_1d(x, y_out)
  expect_true(abs(ts1$slope - 2.0) < 0.25)

  # Quantile Regression (single & multi)
  qr50 <- so_quantreg(X, y, tau = 0.5)
  expect_true(qr50$converged)
  expect_true(abs(qr50$coefficients["x"] - 2.0) < 0.25)
  qr_m <- so_quantreg_multi(X, y, taus = c(0.25, 0.5, 0.75))
  expect_length(qr_m, 3L)
  expect_true(qr_m[[1L]]$coefficients[1L] < qr_m[[3L]]$coefficients[1L])

  # LMM (optional nlme::lme oracle) & GLMM
  n_grp <- 15L
  per_g <- 8L
  n_m <- n_grp * per_g
  grp <- rep(seq_len(n_grp), each = per_g)
  xm <- rnorm(n_m)
  Xm <- cbind(`(Intercept)` = 1.0, x = xm)
  u_g <- rnorm(n_grp, sd = 1.0)
  ym <- 2.0 + 1.5 * xm + u_g[grp] + rnorm(n_m, sd = 0.5)
  fit_lmm <- so_lmm(Xm, ym, rep(1.0, n_m), grp, reml = TRUE)
  expect_true(fit_lmm$converged)
  expect_true(fit_lmm$icc > 0.3)
  if (requireNamespace("nlme", quietly = TRUE)) {
    df_m <- data.frame(y = ym, x = xm, grp = factor(grp))
    ref_lme <- nlme::lme(y ~ x, random = ~ 1 | grp, data = df_m, method = "REML")
    expect_equal(unname(fit_lmm$beta), unname(nlme::fixef(ref_lme)), tolerance = 1e-4)
  }

  y_glmm <- stats::rbinom(n_m, 1L, stats::plogis(-0.2 + 1.0 * xm + 0.6 * u_g[grp]))
  fit_glmm <- so_glmm(Xm, y_glmm, grp, family = "binomial", n_agq = 5L)
  expect_identical(fit_glmm$n_agq, 5L)
  expect_true(all(is.finite(fit_glmm$beta)))

  # Penalized: Ridge CV, Ridge Gram & Path, ElasticNet CV, Penalized Logit, Debiased Lasso
  Xp <- matrix(rnorm(80L * 6L), nrow = 80L, ncol = 6L)
  yp <- 1.0 + 2.0 * Xp[, 1L] - 1.5 * Xp[, 2L] + rnorm(80L, sd = 0.4)
  rcv <- so_ridge_cv(Xp, yp, criterion = "gcv")
  expect_true(rcv$best_lambda > 0)

  x_mean <- colMeans(Xp)
  y_mean <- mean(yp)
  Xc <- scale(Xp, center = TRUE, scale = FALSE)
  yc <- yp - y_mean
  gram_fit <- so_solve_ridge_gram(crossprod(Xc), as.numeric(crossprod(Xc, yc)), 80L, 2.0, x_mean, y_mean)
  direct_ridge <- so_ridge(Xp, yp, lambda = 2.0, fit_intercept = TRUE)
  expect_equal(
    c(gram_fit$intercept, gram_fit$coefficients),
    unname(coef(direct_ridge)),
    tolerance = 1e-10
  )

  gram_path <- so_solve_ridge_gram_path(
    crossprod(Xc),
    as.numeric(crossprod(Xc, yc)),
    80L,
    c(0.5, 2.0, 10.0),
    x_mean,
    y_mean
  )
  expect_equal(dim(gram_path$coefficients), c(3L, 6L))

  ecv <- so_elastic_net_cv(Xp, yp, alpha = 1.0, n_folds = 5L, seed = 42L)
  expect_true(ecv$lambda_1se >= ecv$lambda_min)

  y_plog <- as.double(stats::rbinom(80L, 1L, stats::plogis(1.2 * Xp[, 1L] - 1.0 * Xp[, 2L])))
  plog <- so_penalized_logit(Xp, y_plog, lambda = 0.05, alpha = 1.0)
  expect_true(plog$converged)

  dl <- so_debiased_lasso(Xp, yp, n_folds = 5L, seed = 42L)
  expect_length(dl$coefficients, 6L)
  expect_true(all(dl$std_errors > 0))

  # Nonparametric & GAM (LOWESS, KernelReg, SmoothingSpline, GAM + optional mgcv::gam)
  x_s <- seq(0.0, 2.0 * pi, length.out = 80L)
  y_s <- sin(x_s) + rnorm(80L, sd = 0.15)
  lw <- so_lowess(x_s, y_s, frac = 0.35)
  expect_true(mean((lw$fitted - sin(x_s))^2) < 0.05)

  kr <- so_kernel_reg(x_s, y_s, kind = "local_linear", kernel = "gaussian")
  expect_true(mean((kr$fitted - sin(x_s))^2) < 0.05)

  sp <- so_smoothing_spline(x_s, y_s)
  expect_true(mean((sp$fitted - sin(x_s))^2) < 0.05)

  gm <- so_gam(x_s, y_s, family = "gaussian", n_basis = 10L)
  expect_true(gm$converged)
  expect_true(mean((gm$fitted - sin(x_s))^2) < 0.05)
  if (requireNamespace("mgcv", quietly = TRUE)) {
    ref_gam <- mgcv::gam(y_s ~ s(x_s, k = 10L, bs = "ps"))
    expect_true(stats::cor(gm$fitted, stats::fitted(ref_gam)) > 0.98)
  }
})
