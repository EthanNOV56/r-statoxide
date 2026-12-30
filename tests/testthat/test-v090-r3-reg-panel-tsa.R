# StatOxide 0.9.0 Batch R-3 Parity & Flagship Tests
# Covers new 0.9.0 bindings across `panel`, `learners`, `reg`, and `tsa`.

# ==============================================================================
# 1. Panel: Nonlinear GMM & Owen (2001) Empirical Likelihood
# ==============================================================================

test_that("so_nonlinear_gmm fits one_step, two_step, iterated, cue + C-test", {
  set.seed(2026)
  n <- 160L
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  z3 <- rnorm(n)
  x <- 0.7 * z1 + 0.5 * z2 + rnorm(n, sd = 0.5)
  eps <- rnorm(n, sd = 0.4)
  y <- 1.5 + 2.0 * x + eps
  dat <- cbind(y = y, x = x, z1 = z1, z2 = z2, z3 = z3)

  moments_fn <- function(d, th) {
    resid <- d[, 1L] - th[1L] - th[2L] * d[, 2L]
    cbind(resid, resid * d[, 3L], resid * d[, 4L], resid * d[, 5L])
  }
  jac_fn <- function(d, th) {
    n_obs <- nrow(d)
    j1 <- cbind(rep(-1.0, n_obs), -d[, 3L], -d[, 4L], -d[, 5L])
    j2 <- cbind(-d[, 2L], -d[, 2L] * d[, 3L], -d[, 2L] * d[, 4L], -d[, 2L] * d[, 5L])
    list(j1, j2)
  }

  for (wt in c("one_step", "two_step", "iterated", "cue")) {
    fit <- so_nonlinear_gmm(
      dat,
      moments_fn,
      theta_init = c(0.0, 0.0),
      weighting = wt,
      param_names = c("alpha", "beta")
    )
    expect_s3_class(fit, c("so_nonlinear_gmm", "so_panel_fit"))
    expect_true(isTRUE(fit$converged))
    expect_identical(nobs(fit), n)
    expect_equal(unname(coef(fit)), c(1.5, 2.0), tolerance = 0.25)
    expect_equal(dim(vcov(fit)), c(2L, 2L))
    expect_equal(nrow(confint(fit)), 2L)
    expect_true(!is.null(fit$j_test))
    expect_gte(fit$j_test$statistic, 0.0)
  }

  # Analytical Jacobian + Newey-West + Cluster moment covariances + C-test
  fit_jac <- so_nonlinear_gmm(
    dat,
    moments_fn,
    theta_init = c(0.0, 0.0),
    weighting = "two_step",
    jac_fn = jac_fn,
    param_names = c("alpha", "beta")
  )
  expect_true(isTRUE(fit_jac$converged))
  expect_equal(unname(coef(fit_jac)), c(1.5, 2.0), tolerance = 0.25)

  ct <- so_nonlinear_gmm_c_test(fit_jac, dat, suspect_moment_indices = 4L)
  expect_s3_class(ct, "so_htest")
  expect_gte(ct$statistic, 0.0)
  expect_true(ct$p.value >= 0.0 && ct$p.value <= 1.0)

  fit_nw <- so_nonlinear_gmm(
    dat,
    moments_fn,
    theta_init = c(0.0, 0.0),
    moment_cov = "newey_west",
    newey_west_lags = 2L
  )
  expect_true(isTRUE(fit_nw$converged))

  clusters <- rep(seq_len(20L), each = 8L)
  fit_cl <- so_nonlinear_gmm(
    dat,
    moments_fn,
    theta_init = c(0.0, 0.0),
    moment_cov = "cluster",
    clusters = clusters
  )
  expect_true(isTRUE(fit_cl$converged))
})

test_that("Owen (2001) Empirical Likelihood functions & profile CI work accurately", {
  set.seed(101)
  x <- rnorm(80L, mean = 2.0, sd = 1.0)
  x_bar <- mean(x)

  el_in <- so_el_mean_1d(x, mu0 = x_bar, bartlett = TRUE)
  expect_s3_class(el_in, "so_el")
  expect_true(isTRUE(el_in$in_convex_hull))
  expect_true(isTRUE(el_in$converged))
  expect_lt(el_in$neg_two_log_r, 1e-8)
  expect_equal(sum(el_in$weights), 1.0, tolerance = 1e-10)
  expect_true(!is.null(el_in$bartlett_factor))
  expect_true(!is.null(el_in$neg_two_log_r_bartlett))

  el_out <- so_el_mean_1d(x, mu0 = max(x) + 10.0)
  expect_false(isTRUE(el_out$in_convex_hull))
  expect_true(is.infinite(el_out$neg_two_log_r))

  ci <- so_el_mean_ci(x, level = 0.95, bartlett = FALSE)
  expect_s3_class(ci, "so_el_ci")
  expect_lt(ci$lower, x_bar)
  expect_gt(ci$upper, x_bar)
  expect_equal(ci$level, 0.95, tolerance = 1e-12)

  ci_b <- so_el_mean_ci(x, level = 0.95, bartlett = TRUE)
  expect_true(isTRUE(ci_b$bartlett))
  expect_lt(ci_b$lower, x_bar)
  expect_gt(ci_b$upper, x_bar)

  # Multivariate mean & estimating equations agreement
  X <- cbind(x, rnorm(80L, mean = -1.0, sd = 0.5))
  mu0 <- c(2.0, -1.0)
  el_mv <- so_el_mean(X, mu0 = mu0)
  el_ee <- so_el_estimating_eq(sweep(X, 2L, mu0, "-"))
  expect_true(isTRUE(el_mv$in_convex_hull))
  expect_equal(el_mv$neg_two_log_r, el_ee$neg_two_log_r, tolerance = 1e-10)
  expect_equal(el_mv$weights, el_ee$weights, tolerance = 1e-10)
})

# ==============================================================================
# 2. Learners: All 8 GbdtLoss Variants, Survival GBDT, Isotonic & TreeSHAP
# ==============================================================================

test_that("so_hist_gbdt_reg supports all 8 new GbdtLoss variants & multiclass clf", {
  set.seed(42)
  n <- 120L
  X <- matrix(rnorm(n * 4L), nrow = n, ncol = 4L)
  eta <- 0.5 + 0.6 * X[, 1L] - 0.4 * X[, 2L]

  # Poisson
  y_pois <- rpois(n, lambda = exp(eta))
  m_pois <- so_hist_gbdt_reg(X, y_pois, n_estimators = 25L, loss = "poisson", seed = 7L)
  p_pois <- predict(m_pois, X)
  expect_length(p_pois, n)
  expect_true(all(is.finite(p_pois) & p_pois > 0))

  # Tweedie
  y_tw <- rgamma(n, shape = 2.0, rate = 2.0 / exp(eta)) * rbinom(n, 1L, 0.8)
  m_tw <- so_hist_gbdt_reg(
    X, y_tw, n_estimators = 25L, loss = "tweedie", tweedie_variance_power = 1.5, seed = 7L
  )
  p_tw <- predict(m_tw, X)
  expect_length(p_tw, n)
  expect_true(all(is.finite(p_tw) & p_tw > 0))

  # Gamma
  y_gam <- rgamma(n, shape = 4.0, rate = 4.0 / exp(eta))
  m_gam <- so_hist_gbdt_reg(X, y_gam, n_estimators = 25L, loss = "gamma", seed = 7L)
  p_gam <- predict(m_gam, X)
  expect_length(p_gam, n)
  expect_true(all(is.finite(p_gam) & p_gam > 0))

  # L1 & MAPE
  y_pos <- 5.0 + 2.0 * X[, 1L] + rnorm(n, sd = 0.5)
  m_l1 <- so_hist_gbdt_reg(X, y_pos, n_estimators = 25L, loss = "l1", seed = 7L)
  m_mape <- so_hist_gbdt_reg(X, abs(y_pos) + 1.0, n_estimators = 25L, loss = "mape", seed = 7L)
  expect_length(predict(m_l1, X), n)
  expect_length(predict(m_mape, X), n)

  # MultiQuantile
  m_mq <- so_hist_gbdt_reg(
    X, y_pos, n_estimators = 25L, loss = "multi_quantile", quantiles = c(0.1, 0.5, 0.9), seed = 7L
  )
  p_mq <- predict(m_mq, X)
  expect_true(is.matrix(p_mq))
  expect_equal(dim(p_mq), c(n, 3L))
  expect_true(mean(p_mq[, 1L] <= p_mq[, 3L]) > 0.9)

  # NormalNll: columns are [mu, log_sigma]
  m_nll <- so_hist_gbdt_reg(X, y_pos, n_estimators = 25L, loss = "normal_nll", seed = 7L)
  p_nll <- predict(m_nll, X)
  expect_true(is.matrix(p_nll))
  expect_equal(dim(p_nll), c(n, 2L))
  expect_true(all(is.finite(p_nll)))
  expect_true(all(exp(p_nll[, 2L]) > 0))

  # MulticlassSoftmax
  y_mc <- as.integer(ifelse(X[, 1L] < -0.5, 0L, ifelse(X[, 1L] < 0.5, 1L, 2L)))
  m_mc <- so_hist_gbdt_clf(
    X, y_mc, n_estimators = 30L, loss = "multiclass", n_classes = 3L, seed = 7L
  )
  probs_mc <- predict(m_mc, X, type = "prob")
  cls_mc <- predict(m_mc, X, type = "class")
  raw_mc <- predict(m_mc, X, type = "raw")
  expect_equal(dim(probs_mc), c(n, 3L))
  expect_equal(dim(raw_mc), c(n, 3L))
  expect_equal(rowSums(probs_mc), rep(1.0, n), tolerance = 1e-6)
  expect_true(all(cls_mc %in% 0:2))
  expect_gt(mean(cls_mc == y_mc), 0.75)
})

test_that("so_hist_gbdt_survival_cox, so_hist_gbdt_survival_aft, isotonic, and TreeSHAP work", {
  set.seed(123)
  n <- 120L
  X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)
  lin <- 0.8 * X[, 1L] - 0.5 * X[, 2L]
  t_event <- rexp(n, rate = exp(lin))
  t_cens <- rexp(n, rate = 0.3)
  times <- pmin(t_event, t_cens) + 1e-3
  events <- t_event <= t_cens

  cox_fit <- so_hist_gbdt_survival_cox(X, times, events, tie_method = "efron", n_estimators = 30L, seed = 1L)
  expect_s3_class(cox_fit, c("so_hist_gbdt_survival", "so_learner"))
  risk <- predict(cox_fit, X, type = "risk")
  expect_length(risk, n)
  cidx <- so_hist_gbdt_survival_c_index(cox_fit, X, times, events)
  expect_gt(cidx, 0.6)

  lower <- times
  upper <- ifelse(events, times, Inf)
  aft_fit <- so_hist_gbdt_survival_aft(X, lower, upper, dist = "normal", scale = 1.0, n_estimators = 30L, seed = 1L)
  expect_s3_class(aft_fit, c("so_hist_gbdt_survival", "so_learner"))
  pred_t <- predict(aft_fit, X, type = "response")
  expect_true(all(is.finite(pred_t) & pred_t > 0))

  # Isotonic Regression & Calibrator
  xs <- seq(-2, 2, length.out = 60L)
  ys <- plogis(2.0 * xs) + rnorm(60L, sd = 0.05)
  iso <- so_isotonic(xs, ys, direction = "increasing")
  expect_s3_class(iso, c("so_isotonic", "so_learner"))
  iso_pred <- predict(iso, xs)
  expect_true(all(diff(iso_pred) >= -1e-12))

  y_bin <- as.integer(runif(60L) < plogis(2.0 * xs))
  cal <- so_isotonic_calibrator(xs, y_bin)
  expect_s3_class(cal, c("so_isotonic_calibrator", "so_learner"))
  cal_p <- predict(cal, xs, type = "prob")
  expect_true(all(cal_p >= 0 & cal_p <= 1))
  expect_true(all(diff(cal_p) >= -1e-12))

  # Exact TreeSHAP & Interventional TreeSHAP efficiency
  y_reg <- 1.0 + 2.0 * X[, 1L] - 1.5 * X[, 2L] + rnorm(n, sd = 0.2)
  gbdt <- so_hist_gbdt_reg(X, y_reg, n_estimators = 25L, max_depth = 3L, seed = 9L)
  exp_ts <- so_tree_shap_explainer(gbdt, algorithm = "auto")
  expect_s3_class(exp_ts, c("so_tree_shap_explainer", "so_explainer"))
  sv <- so_shap_values(exp_ts, X[1:10, , drop = FALSE])
  expect_equal(dim(sv$shap_values), c(10L, 3L))
  raw_pred <- predict(gbdt, X[1:10, , drop = FALSE], type = "raw")
  expect_equal(rowSums(sv$shap_values) + sv$expected_value, raw_pred, tolerance = 1e-8)

  inter <- so_shap_interaction_values(exp_ts, X[1:5, , drop = FALSE])
  expect_equal(dim(inter$interactions), c(5L, 3L, 3L))
  expect_equal(inter$interactions[1L, , ], t(inter$interactions[1L, , ]), tolerance = 1e-10)

  exp_int <- so_interventional_tree_shap_explainer(gbdt, background = X[1:20, , drop = FALSE])
  expect_s3_class(exp_int, c("so_interventional_tree_shap_explainer", "so_explainer"))
  sv_int <- so_shap_values(exp_int, X[1:10, , drop = FALSE])
  expect_equal(rowSums(sv_int$shap_values) + sv_int$expected_value, raw_pred, tolerance = 1e-8)
})

# ==============================================================================
# 3. TSA: Changepoints, Reconciliation, ARDL/MIDAS, Risk Backtests, HMM,
#         Hawkes, Intermittent/Complex Seasonal, DFM-MQ & ForecastRunner
# ==============================================================================

test_that("Changepoint detection (PELT, BinSeg, Kernel CPD, BOCPD) detects mean shifts", {
  set.seed(77)
  y <- c(rnorm(40L, mean = 0.0, sd = 0.5), rnorm(40L, mean = 5.0, sd = 0.5))

  cp_pelt <- so_pelt_detect(y, cost = "l2", penalty = "bic", min_size = 5L)
  expect_s3_class(cp_pelt, "so_changepoint")
  expect_true(length(cp_pelt$changepoints) >= 1L)
  expect_true(any(abs(cp_pelt$changepoints - 40L) <= 3L))

  cp_bs <- so_binseg_detect(y, cost = "l2", penalty = "bic", min_size = 5L, max_bkps = 3L)
  expect_s3_class(cp_bs, "so_changepoint")
  expect_true(any(abs(cp_bs$changepoints - 40L) <= 3L))

  cp_k <- so_kernel_cpd_detect(y, penalty = "bic", min_size = 5L)
  expect_s3_class(cp_k, "so_changepoint")
  expect_true(length(cp_k$changepoints) >= 1L)

  cp_bo <- so_bocpd_detect(y, model = "normal", hazard = 0.02)
  expect_s3_class(cp_bo, "so_bocpd")
  expect_length(cp_bo$map_run_lengths, length(y))
})

test_that("Hierarchical forecast reconciliation (MinT / BottomUp / PermBU) preserves coherence", {
  # 1 total = 2 bottom series; base_fc is (n_all x h) = (3 x 2)
  S <- matrix(c(1, 1, 0, 1, 0, 1), nrow = 3L, ncol = 2L)
  base_fc <- matrix(c(12.0, 5.0, 6.0, 14.0, 6.0, 7.0), nrow = 3L, ncol = 2L)
  set.seed(99)
  resids <- matrix(rnorm(60L, sd = 0.4), nrow = 20L, ncol = 3L)

  rec_bu <- so_reconcile_forecasts(S, base_fc, method = "bottom_up")
  expect_s3_class(rec_bu, "so_reconcile")
  expect_equal(rec_bu$reconciled[1L, ], rec_bu$reconciled[2L, ] + rec_bu$reconciled[3L, ], tolerance = 1e-10)

  rec_mint <- so_reconcile_forecasts(S, base_fc, method = "mint_shrink", residuals = resids)
  expect_s3_class(rec_mint, "so_reconcile")
  expect_equal(rec_mint$reconciled[1L, ], rec_mint$reconciled[2L, ] + rec_mint$reconciled[3L, ], tolerance = 1e-10)

  # PermBU probabilistic reconciliation: H = 2, n_all = 3, M = 10
  marg <- array(rnorm(2L * 3L * 10L, mean = 5.0), dim = c(2L, 3L, 10L))
  pb <- so_reconcile_permbu(S, marg, residuals = resids, seed = 42L)
  expect_s3_class(pb, "so_permbu")
  expect_equal(dim(pb$samples), c(2L, 3L, 10L))
})

test_that("Macro-fin (ARDL, MIDAS, Politis-White, DM, CW, VaR/ES backtests, DFM-MQ) work", {
  set.seed(314)
  n <- 100L
  x <- cumsum(rnorm(n, sd = 0.5))
  y <- numeric(n)
  y[1L] <- 1.0
  for (t in 2:n) {
    y[t] <- 0.5 + 0.6 * y[t - 1L] + 0.4 * x[t] + rnorm(1L, sd = 0.3)
  }

  ardl_fit <- so_ardl(y, matrix(x, ncol = 1L), max_p = 2L, max_q = 2L, case = "case_iii")
  expect_s3_class(ardl_fit, "so_ardl")
  expect_true(is.finite(ardl_fit$bounds_test$f_stat))

  # MIDAS: n = 60 low-freq obs, 4 high-freq lags per obs
  X_hf <- matrix(rnorm(60L * 4L), nrow = 60L, ncol = 4L)
  y_lf <- 1.0 + 1.5 * (0.5 * X_hf[, 1L] + 0.3 * X_hf[, 2L] + 0.15 * X_hf[, 3L] + 0.05 * X_hf[, 4L]) + rnorm(60L, sd = 0.2)
  midas_fit <- so_midas(y_lf, X_hf, weight = "exp_almon", degree = 2L)
  expect_s3_class(midas_fit, "so_midas")
  expect_length(predict(midas_fit, X_hf[1:5, , drop = FALSE]), 5L)

  # Politis-White, Diebold-Mariano, Clark-West
  pw <- so_politis_white_block_length(y)
  expect_s3_class(pw, "so_politis_white")
  expect_gt(pw$stationary_block_length, 0.0)

  e1 <- rnorm(80L, sd = 1.0)
  e2 <- rnorm(80L, sd = 1.5)
  dm <- so_diebold_mariano_test(e1, e2, horizon = 1L, loss = "squared")
  expect_s3_class(dm, "so_htest")
  expect_true(is.finite(dm$statistic))

  cw <- so_clark_west_test(y_lf, y_lf - e1[1:60], y_lf - e2[1:60], horizon = 1L)
  expect_s3_class(cw, "so_htest")

  # VaR & ES backtests
  losses <- rnorm(200L, mean = 0.0, sd = 1.0)
  var_fc <- rep(qnorm(0.95), 200L)
  es_fc <- rep(dnorm(qnorm(0.95)) / 0.05, 200L)
  expect_s3_class(so_var_kupiec_test(losses, var_fc, alpha_tail = 0.05), "so_htest")
  expect_s3_class(so_var_christoffersen_test(losses, var_fc, alpha_tail = 0.05), "so_htest")
  expect_s3_class(so_es_mcneil_frey_test(losses, var_fc, es_fc), "so_htest")
  es_as <- so_es_acerbi_szekely_test(losses, var_fc, es_fc, alpha_tail = 0.05)
  expect_s3_class(es_as, "so_es_acerbi_szekely_test")

  # Mixed-frequency DFM-MQ (2 monthly + 1 quarterly with ragged-edge NAs)
  T_len <- 48L
  Y_mq <- matrix(rnorm(T_len * 3L), nrow = T_len, ncol = 3L)
  Y_mq[seq_len(T_len) %% 3L != 0L, 3L] <- NA_real_
  dfm_mq <- so_dfm_mq(Y_mq, n_factors = 1L, factor_order = 1L, n_monthly = 2L, n_quarterly = 1L, max_iter = 30L)
  expect_s3_class(dfm_mq, "so_dfm_mq")
  fc_mq <- so_forecast(dfm_mq, h = 3L)
  expect_equal(dim(fc_mq$mean), c(3L, 3L))
})

test_that("HMM, Hawkes process, intermittent/TBATS/AutoCES, and ForecastRunner work", {
  set.seed(55)
  # 2-state Gaussian HMM
  x_hmm <- matrix(c(rnorm(50L, -2.0, 0.4), rnorm(50L, 2.0, 0.4)), ncol = 1L)
  hmm_fit <- so_hmm(x_hmm, n_states = 2L, emission = "gaussian_diag", n_init = 3L, seed = 11L)
  expect_s3_class(hmm_fit, "so_hmm")
  states <- so_hmm_viterbi(hmm_fit, x_hmm)
  expect_length(states, 100L)
  expect_true(all(states %in% c(1L, 2L)))
  post <- so_hmm_posterior(hmm_fit, x_hmm)
  expect_equal(dim(post), c(100L, 2L))
  expect_true(is.finite(so_hmm_score(hmm_fit, x_hmm)))
  sim_hmm <- so_hmm_sample(hmm_fit, n_steps = 20L, seed = 11L)
  expect_equal(length(sim_hmm$states), 20L)

  # Hawkes process: simulate + fit + intensity + GoF
  sim_hk <- so_hawkes_simulate(baseline = 0.8, alpha = matrix(0.4, 1L, 1L), beta = matrix(1.2, 1L, 1L), t_end = 40.0, seed = 21L)
  expect_true(length(sim_hk$times) > 5L)
  hk_fit <- so_hawkes(sim_hk$times, t_end = 40.0, seed = 21L)
  expect_s3_class(hk_fit, "so_hawkes")
  inten <- so_hawkes_intensity(hk_fit, query_times = c(5.0, 15.0, 30.0), history_times = sim_hk$times)
  expect_equal(nrow(inten), 3L)
  gof <- so_hawkes_gof(hk_fit, sim_hk$times)
  expect_true(is.finite(gof$pooled$statistic))

  # Intermittent demand models + seasonal naive + AutoCES + TBATS + ForecastRunner
  y_int <- c(0, 0, 3, 0, 0, 0, 5, 0, 2, 0, 0, 4, 0, 0, 0, 6, 0, 1, 0, 3)
  expect_equal(length(so_forecast(so_croston_classic(y_int), h = 4L)$mean), 4L)
  expect_equal(length(so_forecast(so_croston_sba(y_int), h = 4L)$mean), 4L)
  expect_equal(length(so_forecast(so_tsb(y_int), h = 4L)$mean), 4L)
  expect_equal(length(so_forecast(so_adida(y_int), h = 4L)$mean), 4L)
  expect_equal(length(so_forecast(so_imapa(y_int), h = 4L)$mean), 4L)

  y_seas <- 10.0 + 2.0 * sin(2 * pi * seq_len(48L) / 12) + rnorm(48L, sd = 0.2)
  sn <- so_seasonal_naive_forecast(y_seas, period = 12L, h = 6L)
  expect_length(sn$mean, 6L)

  ces <- so_auto_ces(y_seas, period = 12L, max_iter = 60L)
  expect_s3_class(ces, "so_auto_ces")
  expect_length(so_forecast(ces, h = 4L)$mean, 4L)

  tb <- so_tbats(y_seas, seasonal_periods = 12.0, use_arma_errors = FALSE, max_iter = 40L)
  expect_s3_class(tb, "so_tbats")
  expect_length(so_forecast(tb, h = 4L)$mean, 4L)

  panel_df <- data.frame(
    unique_id = rep(c("s1", "s2"), each = 24L),
    y = c(y_seas[1:24], y_seas[25:48])
  )
  fr <- so_forecast_runner(panel_df, models = c("seasonal_naive", "theta"), h = 3L)
  expect_s3_class(fr, "so_forecast_panel")
  expect_true(length(fr$series) == 2L)
})

# ==============================================================================
# 4. Regression: NLS/NLME, GAMLSS, Nested/Mixed Logit, BAM, HighDim & FDA
# ==============================================================================

test_that("so_nls, so_nls_profile_ci, and so_nlme fit nonlinear & mixed-effects models", {
  set.seed(17)
  x <- seq(0.1, 3.0, length.out = 50L)
  y <- 2.5 * exp(-0.6 * x) + rnorm(50L, sd = 0.05)
  fn_nls <- function(xm, th) th[1L] * exp(-th[2L] * xm[, 1L])
  jac_nls <- function(xm, th) {
    e <- exp(-th[2L] * xm[, 1L])
    cbind(e, -th[1L] * xm[, 1L] * e)
  }

  nls_fit <- so_nls(
    matrix(x, ncol = 1L), y, fn_nls,
    start = c(1.5, 0.3), jac = jac_nls, param_names = c("a", "b")
  )
  expect_s3_class(nls_fit, "so_nls")
  expect_equal(unname(coef(nls_fit)), c(2.5, 0.6), tolerance = 0.15)
  expect_length(predict(nls_fit, matrix(x[1:5], ncol = 1L)), 5L)

  pci <- so_nls_profile_ci(nls_fit, level = 0.95)
  expect_true(is.data.frame(pci) || is.list(pci))

  # NLME: 6 groups, 8 obs/group, random intercept on asymptote
  n_g <- 6L
  m_g <- 8L
  grp <- rep(seq_len(n_g), each = m_g)
  xg <- rep(seq(0.2, 2.5, length.out = m_g), times = n_g)
  b_true <- rnorm(n_g, sd = 0.3)
  yg <- (2.0 + b_true[grp]) * exp(-0.5 * xg) + rnorm(n_g * m_g, sd = 0.05)
  fn_nlme <- function(xm, beta, b) (beta[1L] + b[1L]) * exp(-beta[2L] * xm[, 1L])

  nlme_fit <- so_nlme(
    matrix(xg, ncol = 1L), yg, groups = grp, fn = fn_nlme,
    beta_init = c(1.5, 0.3), q_random = 1L, method = "lindstrom_bates"
  )
  expect_s3_class(nlme_fit, "so_nlme")
  expect_equal(unname(coef(nlme_fit)), c(2.0, 0.5), tolerance = 0.4)
})

test_that("so_gamlss, so_nested_logit, so_mixed_logit, and so_bam work", {
  set.seed(88)
  n <- 120L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  X <- cbind(x1 = x1, x2 = x2)
  y_norm <- 1.0 + 1.5 * x1 + rnorm(n, sd = exp(0.2 + 0.3 * x2))

  gm <- so_gamlss(y_norm, x_mu = X, x_sigma = matrix(x2, ncol = 1L), family = "normal", algorithm = "rs")
  expect_s3_class(gm, "so_gamlss")
  expect_true(is.finite(so_gamlss_gaic(gm, k = 2.0)))
  rq <- so_gamlss_rq_residuals(gm, y_norm, seed = 1L)
  expect_length(rq, n)

  # Nested Logit: N = 60 choosers, J = 3 alternatives, 2 nests
  N_ch <- 60L
  J <- 3L
  X_nl <- matrix(rnorm(N_ch * J * 2L), nrow = N_ch * J, ncol = 2L)
  u_nl <- as.numeric(X_nl %*% c(-1.0, 0.8)) + rnorm(N_ch * J, sd = 0.5)
  u_mat <- matrix(u_nl, nrow = N_ch, ncol = J, byrow = TRUE)
  choices <- max.col(u_mat)
  nl_fit <- so_nested_logit(X_nl, choices = choices, nests = list(c(1L, 2L), 3L))
  expect_s3_class(nl_fit, "so_nested_logit")
  probs_nl <- predict(nl_fit, X_nl)
  expect_equal(dim(probs_nl), c(N_ch, J))
  expect_equal(rowSums(probs_nl), rep(1.0, N_ch), tolerance = 1e-6)

  # Mixed Logit + WTP
  ml_fit <- so_mixed_logit(
    x_rand = X_nl[, 2L, drop = FALSE],
    choices = choices,
    n_alts = J,
    x_fixed = X_nl[, 1L, drop = FALSE],
    n_draws = 30L,
    max_iter = 60L
  )
  expect_s3_class(ml_fit, "so_mixed_logit")
  wtp <- so_mixed_logit_wtp(ml_fit, price_index = 1L, price_type = "fixed")
  expect_true(is.list(wtp))

  # BAM (Big Additive Model)
  xs_bam <- seq(0, 1, length.out = n)
  y_bam <- sin(2 * pi * xs_bam) + 0.5 * x1 + rnorm(n, sd = 0.2)
  bam_fit <- so_bam(
    y_bam,
    x_smooth = matrix(xs_bam, ncol = 1L),
    x_param = matrix(x1, ncol = 1L),
    family = "gaussian",
    method = "reml"
  )
  expect_s3_class(bam_fit, "so_bam")
  expect_length(predict(bam_fit, x_smooth_new = matrix(xs_bam[1:10], ncol = 1L), x_param_new = matrix(x1[1:10], ncol = 1L)), 10L)
})

test_that("High-dimensional regression (FLSA, Group/SparseGroup/Fused/SCAD/MCP, Knockoffs, SI) work", {
  set.seed(2025)
  # 1D FLSA
  y_sig <- c(rep(0.0, 20L), rep(3.0, 20L)) + rnorm(40L, sd = 0.2)
  f1d <- so_flsa_1d(y_sig, lambda_1 = 0.05, lambda_2 = 1.0)
  expect_length(f1d, 40L)

  n <- 80L
  p <- 9L
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  beta <- c(2.0, -1.5, 1.0, rep(0.0, 6L))
  y <- as.numeric(X %*% beta) + rnorm(n, sd = 0.5)
  groups <- list(1:3, 4:6, 7:9)

  gl <- so_group_lasso(X, y, groups = groups, lambda = 0.1)
  expect_s3_class(gl, "so_group_lasso")
  expect_length(predict(gl, X), n)

  sgl <- so_sparse_group_lasso(X, y, groups = groups, lambda = 0.1, alpha = 0.5)
  expect_s3_class(sgl, "so_sparse_group_lasso")
  expect_length(predict(sgl, X), n)

  fl <- so_fused_lasso(X, y, lambda_1 = 0.05, lambda_2 = 0.05)
  expect_s3_class(fl, "so_fused_lasso")
  expect_length(predict(fl, X), n)

  scad <- so_scad(X, y, lambda = 0.15)
  expect_s3_class(scad, "so_nonconvex")
  expect_length(predict(scad, X), n)

  mcp <- so_mcp(X, y, lambda = 0.15)
  expect_s3_class(mcp, "so_nonconvex")
  expect_length(predict(mcp, X), n)

  # Knockoffs + threshold + S solver
  sig_mat <- crossprod(X) / n + diag(0.1, p)
  s_vec <- so_solve_knockoff_s(sig_mat, method = "equi")
  expect_length(s_vec, p)
  expect_true(all(s_vec >= 0.0))

  thr <- so_knockoff_threshold(c(3.5, 2.8, -0.2, 0.1, 1.9, -0.1), fdr = 0.2)
  expect_true(is.numeric(thr) && length(thr) == 1L)

  fxk <- so_fixed_x_knockoffs(X, y, method = "equi", fdr = 0.2, seed = 42L)
  expect_s3_class(fxk, "so_knockoffs")

  mxk <- so_model_x_knockoffs(X, y, method = "equi", fdr = 0.2, seed = 42L)
  expect_s3_class(mxk, "so_knockoffs")

  # Selective Inference (Lasso & Polyhedral)
  si <- so_selective_inference_lasso(X, y, lambda = 0.2, sigma = 0.5)
  expect_s3_class(si, "so_selective_inference")

  # Polyhedral test: y_1 > 0 => -y_1 <= 0
  A_poly <- matrix(c(-1.0, 0.0, 0.0), nrow = 1L)
  b_poly <- 0.0
  sip <- so_selective_inference_polyhedral(c(2.5, 0.3, -0.4), A_poly, b_poly, eta = c(1.0, 0.0, 0.0), sigma = 1.0)
  expect_true(is.finite(sip$p_value) && sip$p_value >= 0.0 && sip$p_value <= 1.0)
})

test_that("Functional Data Analysis (quadrature, depth, registration, FPCA, PACE, SoFR, FoSR) work", {
  set.seed(303)
  grid <- seq(0.0, 1.0, length.out = 31L)
  qw <- so_quadrature_weights(grid, rule = "trapezoidal")
  expect_equal(sum(qw), 1.0, tolerance = 1e-12)

  n_c <- 30L
  scores <- rnorm(n_c)
  curves <- outer(scores, sin(2 * pi * grid)) + matrix(rnorm(n_c * length(grid), sd = 0.05), nrow = n_c)

  mbd <- so_modified_band_depth(curves, grid)
  fmd <- so_fraiman_muniz_depth(curves, grid)
  expect_length(mbd, n_c)
  expect_length(fmd, n_c)

  # Registration (landmark + SRVF)
  lms <- matrix(runif(n_c, 0.4, 0.6), ncol = 1L)
  reg_lm <- so_register_landmark(curves, grid, lms)
  expect_equal(dim(reg_lm$registered), dim(curves))

  reg_sr <- so_register_srvf(curves[1:8, , drop = FALSE], grid, max_karcher_iter = 2L)
  expect_equal(dim(reg_sr$registered), c(8L, length(grid)))

  # Dense FPCA & Sparse PACE
  fp <- so_fpca(curves, grid, n_components = 2L)
  expect_s3_class(fp, "so_fpca")
  expect_equal(dim(predict(fp, curves[1:5, , drop = FALSE])), c(5L, 2L))

  subjects <- lapply(seq_len(20L), function(i) {
    idx <- sort(sample(seq_along(grid), 8L))
    list(times = grid[idx], values = curves[i, idx])
  })
  pace <- so_fpca_pace(subjects, grid = grid, n_components = 2L)
  expect_s3_class(pace, "so_fpca_pace")

  # Scalar-on-Function & Function-on-Scalar Regression
  y_sofr <- 1.0 + 2.0 * scores + rnorm(n_c, sd = 0.2)
  sofr <- so_sofr(y_sofr, curves, grid = grid, n_basis = 8L, n_sim_draws = 100L, seed = 7L)
  expect_s3_class(sofr, "so_sofr")
  expect_length(predict(sofr, curves[1:5, , drop = FALSE]), 5L)

  X_fosr <- cbind(1.0, scores)
  fosr <- so_fosr(curves, X_fosr, grid = grid, n_basis = 8L, n_sim_draws = 100L, seed = 7L)
  expect_s3_class(fosr, "so_fosr")
  expect_equal(dim(predict(fosr, X_fosr[1:5, , drop = FALSE])), c(5L, length(grid)))
})
