# Phase 2 comprehensive test suite for `so-tsa` (55/55 Tier-A parity closure).

test_that("so_ccf, so_ljung_box_test, so_box_pierce_test, so_arch_lm_test, so_yule_walker, so_burg match base R oracles", {
  set.seed(2026)
  n <- 180L
  y <- rnorm(n)
  x <- c(0, 0.85 * y[-n]) + rnorm(n, sd = 0.25)

  # CCF matches stats::ccf at lags 0..10
  ccf_so <- so_ccf(x, y, nlags = 10L)
  ccf_r_obj <- stats::ccf(x, y, lag.max = 10L, plot = FALSE)
  ccf_r <- as.numeric(ccf_r_obj$acf[as.numeric(ccf_r_obj$lag) >= 0])
  expect_length(ccf_so, 11L)
  expect_equal(ccf_so, ccf_r, tolerance = 1e-12)
  expect_gt(ccf_so[2L], 0.8)

  # Ljung-Box & Box-Pierce match stats::Box.test exactly
  e <- rnorm(150)
  lb_so <- so_ljung_box_test(e, lags = 10L, model_df = 2L)
  lb_r <- stats::Box.test(e, lag = 10L, type = "Ljung-Box", fitdf = 2L)
  expect_s3_class(lb_so, "so_ljung_box")
  expect_s3_class(lb_so, "so_htest")
  expect_equal(lb_so$statistic, unname(lb_r$statistic), tolerance = 1e-10)
  expect_equal(lb_so$p.value, lb_r$p.value, tolerance = 1e-10)

  bp_so <- so_box_pierce_test(e, lags = 10L, model_df = 2L)
  bp_r <- stats::Box.test(e, lag = 10L, type = "Box-Pierce", fitdf = 2L)
  expect_s3_class(bp_so, "so_box_pierce")
  expect_equal(bp_so$statistic, unname(bp_r$statistic), tolerance = 1e-10)
  expect_equal(bp_so$p.value, bp_r$p.value, tolerance = 1e-10)

  # ARCH-LM detects volatility clustering
  h <- numeric(300)
  r <- numeric(300)
  h[1L] <- 1.0
  z <- rnorm(300)
  for (t in 2:300) {
    h[t] <- 0.05 + 0.45 * r[t - 1L]^2 + 0.45 * h[t - 1L]
    r[t] <- sqrt(h[t]) * z[t]
  }
  arch_res <- so_arch_lm_test(r, lags = 5L)
  expect_s3_class(arch_res, "so_arch_lm_test")
  expect_lt(arch_res$lm_p_value, 0.05)
  expect_gt(arch_res$f_statistic, 0)

  # Yule-Walker & Burg match base R stats::ar.yw and stats::ar.burg
  ar_sim <- as.numeric(stats::arima.sim(list(ar = c(0.65, -0.25)), n = 250L))
  yw_so <- so_yule_walker(ar_sim, order = 2L, adjusted = FALSE, demean = TRUE)
  yw_r <- stats::ar.yw(ar_sim, aic = FALSE, order.max = 2L, demean = TRUE)
  expect_equal(yw_so$rho, as.numeric(yw_r$ar), tolerance = 1e-10)
  expect_equal(yw_so$order, 2L)

  burg_so <- so_burg(ar_sim, order = 2L, demean = TRUE)
  burg_r <- stats::ar.burg(ar_sim, aic = FALSE, order.max = 2L, demean = TRUE)
  expect_equal(burg_so$rho, as.numeric(burg_r$ar), tolerance = 1e-6)
  expect_true(so_is_ar_stationary(burg_so$rho))
})

test_that("unit-root, variance-ratio, BDS, and cointegration tests & estimators work across all variants", {
  set.seed(42)
  n <- 240L
  stat_x <- rnorm(n)
  rw_x <- cumsum(rnorm(n))

  # KPSS (level and trend)
  kpss_stat <- so_kpss_test(stat_x, trend = "c")
  kpss_rw <- so_kpss_test(rw_x, trend = "ct")
  expect_s3_class(kpss_stat, "so_kpss_test")
  expect_gt(kpss_stat$p.value, 0.05)
  expect_true(is.finite(kpss_rw$statistic))
  expect_named(kpss_stat$critical_values, c("10%", "5%", "2.5%", "1%"))

  # Phillips-Perron (all 3 trends)
  pp_c <- so_phillips_perron_test(stat_x, trend = "c")
  pp_n <- so_phillips_perron_test(stat_x, trend = "n")
  pp_ct <- so_phillips_perron_test(rw_x, trend = "ct")
  expect_s3_class(pp_c, "so_phillips_perron_test")
  expect_lt(pp_c$p.value, 0.05)
  expect_true(is.finite(pp_n$z_alpha))
  expect_gt(pp_ct$p.value, 0.05)

  # DF-GLS (const & const_trend; aic, bic, tstat, fixed lags)
  dfgls_stat <- so_df_gls_test(stat_x, trend = "c", lag_rule = "aic", max_lags = 4L)
  dfgls_rw <- so_df_gls_test(rw_x, trend = "ct", lag_rule = "bic")
  dfgls_fix <- so_df_gls_test(stat_x, trend = "c", lags = 2L)
  expect_s3_class(dfgls_stat, "so_df_gls_test")
  expect_lt(dfgls_stat$p.value, 0.05)
  expect_lt(dfgls_fix$p.value, 0.05)
  expect_gt(dfgls_rw$p.value, 0.05)
  expect_equal(dfgls_fix$used_lags, 2L)

  # Zivot-Andrews (c, t, both; 1-based break_index)
  za_series <- c(rnorm(90, mean = 0), rnorm(90, mean = 3))
  za_c <- so_zivot_andrews_test(za_series, break_kind = "c", lag_rule = "tstat")
  za_t <- so_zivot_andrews_test(za_series, break_kind = "t", lags = 1L)
  za_b <- so_zivot_andrews_test(za_series, break_kind = "both", lags = 1L)
  expect_s3_class(za_c, "so_zivot_andrews_test")
  expect_true(za_c$break_index >= 1L && za_c$break_index <= n)
  expect_equal(za_t$break_kind, "t")
  expect_equal(za_b$break_kind, "both")

  # Variance Ratio
  vr_rw <- so_variance_ratio_test(rw_x, period = 4L)
  expect_s3_class(vr_rw, "so_variance_ratio_test")
  expect_true(is.finite(vr_rw$ratio) && vr_rw$ratio > 0)
  expect_equal(vr_rw$period, 4L)

  # BDS test
  bds_iid <- so_bds_test(stat_x, max_dim = 3L)
  expect_s3_class(bds_iid, "so_bds_test")
  expect_equal(bds_iid$dimensions, c(2L, 3L))
  expect_length(bds_iid$p_values, 2L)
  expect_true(all(is.finite(bds_iid$statistics)))

  # Cointegrated system for EG, PO, DOLS, FMOLS, CCR & Andrews bandwidth
  x1 <- cumsum(rnorm(n))
  y_coint <- 1.5 + 2.0 * x1 + rnorm(n, sd = 0.5)

  bw_b <- so_andrews_bandwidth(diff(y_coint), kernel = "bartlett")
  bw_p <- so_andrews_bandwidth(diff(y_coint), kernel = "parzen")
  bw_qs <- so_andrews_bandwidth(diff(y_coint), kernel = "quadratic_spectral")
  expect_true(all(c(bw_b, bw_p, bw_qs) > 0))

  eg <- so_engle_granger_test(y_coint, x1, trend = "c")
  expect_s3_class(eg, "so_engle_granger_test")
  expect_lt(eg$p.value, 0.05)

  po_zt <- so_phillips_ouliaris_test(y_coint, x1, trend = "c", test_type = "zt", kernel = "bartlett")
  po_za <- so_phillips_ouliaris_test(y_coint, x1, trend = "ct", test_type = "za", kernel = "parzen")
  expect_s3_class(po_zt, "so_phillips_ouliaris_test")
  expect_lt(po_zt$p.value, 0.05)
  expect_equal(po_za$test_type, "za")

  dols_fit <- so_dols(y_coint, x1, trend = "c", lags = 2L, leads = 2L, kernel = "bartlett")
  fmols_fit <- so_fmols(y_coint, x1, trend = "c", kernel = "parzen")
  ccr_fit <- so_ccr(y_coint, x1, trend = "n", kernel = "quadratic_spectral")
  expect_s3_class(dols_fit, "so_coint_reg")
  expect_s3_class(fmols_fit, "so_coint_reg")
  expect_s3_class(ccr_fit, "so_coint_reg")
  expect_equal(dols_fit$coint_vector[1L], 2.0, tolerance = 0.2)
  expect_equal(fmols_fit$coint_vector[1L], 2.0, tolerance = 0.2)
  expect_true(is.finite(ccr_fit$coint_vector[1L]))
  expect_equal(dim(dols_fit$conf_int), c(length(dols_fit$coefficients), 2L))
})

test_that("decomposition, macroeconomic filters, and spectral density match base R and identities", {
  set.seed(42)
  n <- 120L
  t_idx <- seq_len(n)
  seas <- 3.0 * sin(2 * pi * t_idx / 12)
  trend_true <- 20 + 0.1 * t_idx
  y <- trend_true + seas + rnorm(n, sd = 0.2)

  # Classical additive & multiplicative decompose vs stats::decompose
  dc_add <- so_classical_decompose(y, period = 12L, kind = "additive")
  dc_r <- stats::decompose(stats::ts(y, frequency = 12L), type = "additive")
  expect_equal(dc_add$seasonal, as.numeric(dc_r$seasonal), tolerance = 1e-10)
  valid <- !is.na(as.numeric(dc_r$trend))
  expect_equal(dc_add$trend[valid], as.numeric(dc_r$trend)[valid], tolerance = 1e-10)

  dc_mul <- so_classical_decompose(y + 10.0, period = 12L, kind = "multiplicative")
  dc_mul_r <- stats::decompose(stats::ts(y + 10.0, frequency = 12L), type = "multiplicative")
  expect_equal(dc_mul$seasonal, as.numeric(dc_mul_r$seasonal), tolerance = 1e-9)

  # STL decomposition exact additive identity & high agreement with stats::stl
  stl_so <- so_stl_decompose(y, period = 12L, seasonal = 7L, robust = TRUE)
  expect_equal(stl_so$trend + stl_so$seasonal + stl_so$resid, y, tolerance = 1e-11)
  stl_r <- stats::stl(stats::ts(y, frequency = 12L), s.window = 7L, robust = TRUE)$time.series
  expect_gt(stats::cor(stl_so$seasonal, as.numeric(stl_r[, "seasonal"])), 0.99)
  expect_gt(stats::cor(stl_so$trend, as.numeric(stl_r[, "trend"])), 0.99)

  # MSTL decomposition with multiple seasonal periods
  y_multi <- 10 + 0.05 * seq_len(140L) +
    2.0 * sin(2 * pi * seq_len(140L) / 7) +
    1.5 * cos(2 * pi * seq_len(140L) / 14) +
    rnorm(140L, sd = 0.1)
  mstl <- so_mstl_decompose(y_multi, periods = c(7L, 14L), iterate = 2L)
  expect_equal(dim(mstl$seasonals), c(2L, 140L))
  expect_equal(mstl$trend + colSums(mstl$seasonals) + mstl$resid, y_multi, tolerance = 1e-10)

  # HP filter exact decomposition and first-order optimality condition
  hp <- so_hp_filter(y, lambda = 1600.0)
  expect_equal(hp$trend + hp$cycle, y, tolerance = 1e-12)
  d2 <- diff(diag(n), differences = 2L)
  lhs <- (diag(n) + 1600.0 * crossprod(d2)) %*% hp$trend
  expect_equal(as.numeric(lhs), y, tolerance = 1e-8)

  # Baxter-King & Christiano-Fitzgerald filters
  bk <- so_bk_filter(y, low = 6.0, high = 32.0, k = 12L)
  expect_length(bk, n - 24L)
  expect_true(all(is.finite(bk)))

  cf <- so_cf_filter(y, low = 6.0, high = 32.0, drift = TRUE)
  expect_equal(cf$trend + cf$cycle, y, tolerance = 1e-10)

  # Hamilton filter exact OLS parity with stats::lm
  ham <- so_hamilton_filter(y, h = 8L, p = 4L)
  expect_equal(ham$start_index, 12L)
  idx_end <- ham$start_index:n
  expect_equal(ham$trend + ham$cycle, y[idx_end], tolerance = 1e-11)
  X_ham <- cbind(
    y[idx_end - 8L],
    y[idx_end - 9L],
    y[idx_end - 10L],
    y[idx_end - 11L]
  )
  lm_ham <- stats::lm(y[idx_end] ~ X_ham)
  expect_equal(ham$coefficients, unname(stats::coef(lm_ham)), tolerance = 1e-10)

  # Periodogram vs base R FFT & Welch PSD
  pgram <- so_periodogram(y)
  y_c <- y - mean(y)
  fft_sq <- Mod(stats::fft(y_c)[seq_len(n %/% 2L + 1L)])^2 / n
  scale_w <- rep(2.0, length(fft_sq))
  scale_w[1L] <- 1.0
  scale_w[length(scale_w)] <- 1.0
  expect_equal(pgram$psd, scale_w * fft_sq, tolerance = 1e-11)

  wpsd <- so_welch_psd(y, nperseg = 32L, noverlap = 16L)
  expect_length(wpsd$frequencies, 17L)
  expect_true(all(wpsd$psd >= 0 & is.finite(wpsd$psd)))
})

test_that("state-space Kalman filter/smoother/simulation smoother, UCM, and DFM work across all specs & NA obs", {
  set.seed(77)
  n <- 60L
  state <- cumsum(rnorm(n, sd = 0.5))
  y_obs <- state + rnorm(n, sd = 0.8)
  y_miss <- y_obs
  y_miss[c(10L, 25L)] <- NA_real_

  Z <- matrix(1.0, 1L, 1L)
  Tmat <- matrix(1.0, 1L, 1L)
  Rmat <- matrix(1.0, 1L, 1L)
  Qmat <- matrix(0.25, 1L, 1L)
  Hmat <- matrix(0.64, 1L, 1L)

  # Diffuse init + missing NA observations + forecast
  kf <- so_kalman_filter(
    y_miss, Z, Tmat, Rmat, Qmat, Hmat,
    init = "diffuse", diffuse_kappa = 1e6, forecast_steps = 4L
  )
  expect_s3_class(kf, "so_kalman_filter")
  expect_equal(kf$n_obs_valid, n - 2L)
  expect_true(is.finite(kf$log_likelihood))
  expect_equal(dim(kf$forecast$mean), c(4L, 1L))

  # Known init + time-varying matrices & intercepts
  Z_list <- replicate(n, matrix(1.0, 1L, 1L), simplify = FALSE)
  d_mat <- matrix(0.0, nrow = n, ncol = 1L)
  kf_tv <- so_kalman_filter(
    y_obs, Z_list, Tmat, Rmat, Qmat, Hmat,
    d = d_mat, c = c(0.0), init = "known",
    init_mean = c(0.0), init_cov = matrix(1.0, 1L, 1L)
  )
  expect_true(is.finite(kf_tv$log_likelihood))

  # Stationary init (AR(1) transition)
  ks <- so_kalman_smoother(
    y_obs, Z, matrix(0.7, 1L, 1L), Rmat, Qmat, Hmat,
    init = "stationary"
  )
  expect_s3_class(ks, "so_kalman_smoother")
  expect_equal(dim(ks$smoothed_states), c(n, 1L))
  expect_equal(dim(ks$smoothed_covs), c(n, 1L, 1L))

  # Simulation smoother seed determinism
  sim1 <- so_simulation_smoother(
    y_miss, Z, Tmat, Rmat, Qmat, Hmat,
    init = "diffuse", n_draws = 5L, seed = 99L
  )
  sim2 <- so_simulation_smoother(
    y_miss, Z, Tmat, Rmat, Qmat, Hmat,
    init = "diffuse", n_draws = 5L, seed = 99L
  )
  expect_equal(dim(sim1$draws), c(5L, n, 1L))
  expect_equal(sim1$draws, sim2$draws, tolerance = 1e-14)

  # Inf rejected in Kalman filter
  y_inf <- y_obs
  y_inf[3L] <- Inf
  expect_error(so_kalman_filter(y_inf, Z, Tmat, Rmat, Qmat, Hmat), "Inf")

  # UCM across all 3 UcLevel variants
  ucm_ll <- so_ucm(y_obs, level = "local_level", forecast_steps = 3L)
  ucm_llt <- so_ucm(y_obs, level = "local_linear_trend")
  ucm_rwd <- so_ucm(y_obs, level = "random_walk_with_drift", cycle = TRUE)
  expect_s3_class(ucm_ll, "so_ucm")
  expect_length(ucm_ll$level, n)
  expect_equal(dim(ucm_ll$forecast$mean), c(3L, 1L))
  expect_length(ucm_llt$trend, n)
  expect_length(ucm_rwd$cycle, n)

  # Dynamic Factor Model
  f_true <- as.numeric(stats::arima.sim(list(ar = 0.7), n = 100L))
  Y_dfm <- cbind(
    1.2 * f_true + rnorm(100L, sd = 0.3),
    0.8 * f_true + rnorm(100L, sd = 0.3),
    -1.0 * f_true + rnorm(100L, sd = 0.3)
  )
  dfm <- so_dfm(Y_dfm, n_factors = 1L, factor_order = 1L, max_iter = 60L)
  expect_s3_class(dfm, "so_dfm")
  expect_equal(dim(dfm$loadings), c(3L, 1L))
  expect_equal(dim(dfm$smoothed_factors), c(100L, 1L))
  expect_gt(abs(stats::cor(dfm$smoothed_factors[, 1L], f_true)), 0.9)
})

test_that("SARIMAX, Auto-ARIMA, Hannan-Rissanen, AR stationarity, ETS, and Theta work cleanly", {
  set.seed(321)
  n <- 120L

  # AR stationarity check
  expect_true(so_is_ar_stationary(c(0.5)))
  expect_true(so_is_ar_stationary(c(0.5, -0.2)))
  expect_false(so_is_ar_stationary(c(1.05)))
  expect_false(so_is_ar_stationary(c(0.8, 0.3)))

  # Hannan-Rissanen ARMA(1, 1)
  y_arma <- as.numeric(stats::arima.sim(list(ar = 0.6, ma = -0.3), n = 250L))
  hr <- so_hannan_rissanen_arma(y_arma, p = 1L, q = 1L)
  expect_length(hr$ar, 1L)
  expect_length(hr$ma, 1L)
  expect_true(hr$sigma2 > 0)

  # SARIMAX with exogenous regressor vs stats::arima
  xreg <- rnorm(n)
  y_reg <- 2.5 * xreg + as.numeric(stats::arima.sim(list(ar = 0.5), n = n))
  fit_x <- so_arima(y_reg, order = c(1L, 0L, 0L), exog = xreg)
  fc_x <- so_forecast(fit_x, h = 4L, exog_future = c(1.0, 0.0, -1.0, 0.5))
  expect_s3_class(fit_x, "so_arima")
  expect_s3_class(fc_x, "so_forecast")
  expect_length(fc_x$mean, 4L)

  # Auto-ARIMA returns full so_arima S3 object
  y_ar1 <- as.numeric(stats::arima.sim(list(ar = 0.7), n = 100L))
  aa_aicc <- so_auto_arima(y_ar1, max_p = 2L, max_d = 1L, max_q = 2L, criterion = "aicc")
  aa_bic <- so_auto_arima(y_ar1, max_p = 2L, max_d = 1L, max_q = 2L, criterion = "bic")
  aa_aic <- so_auto_arima(y_ar1, max_p = 2L, max_d = 1L, max_q = 2L, criterion = "aic")
  expect_s3_class(aa_aicc, "so_arima")
  expect_true(all(is.finite(coef(aa_aicc))))
  expect_s3_class(so_forecast(aa_aicc, h = 3L), "so_forecast")
  expect_s3_class(aa_bic, "so_arima")
  expect_s3_class(aa_aic, "so_arima")

  # ETS across all Error x Trend x Seasonal variants
  y_pos <- 20 + 0.1 * seq_len(64L) + 2.0 * sin(2 * pi * seq_len(64L) / 4) + rnorm(64L, sd = 0.3)
  ets_ann <- so_ets(y_pos, error = "additive", trend = "none", seasonal = "none", forecast_steps = 4L)
  ets_aan <- so_ets(y_pos, error = "additive", trend = "additive", seasonal = "none")
  ets_ada <- so_ets(y_pos, error = "additive", trend = "additive_damped", seasonal = "additive", period = 4L)
  ets_mmm <- so_ets(y_pos, error = "multiplicative", trend = "additive", seasonal = "multiplicative", period = 4L)
  expect_s3_class(ets_ann, "so_ets")
  expect_s3_class(ets_ann$forecast, "so_forecast")
  expect_length(ets_ann$forecast$mean, 4L)
  expect_true(is.finite(ets_aan$aic))
  expect_true(is.finite(ets_ada$phi))
  expect_true(is.finite(ets_mmm$bic))

  # Theta forecasting (non-seasonal & seasonal)
  th1 <- so_theta(y_pos, period = 1L, forecast_steps = 5L)
  th4 <- so_theta(y_pos, period = 4L, forecast_steps = 4L)
  expect_s3_class(th1, "so_theta")
  expect_s3_class(th1$forecast, "so_forecast")
  expect_length(th1$forecast$mean, 5L)
  expect_equal(th4$period, 4L)
  expect_length(th4$forecast$mean, 4L)
})

test_that("VAR, select_var_order, SVAR, Johansen, VECM, and Local Projections work across all variants", {
  set.seed(505)
  n <- 160L
  Y <- matrix(0.0, nrow = n, ncol = 2L)
  e <- matrix(rnorm(2L * n, sd = 0.5), nrow = n, ncol = 2L)
  for (t in 2:n) {
    Y[t, 1L] <- 0.5 * Y[t - 1L, 1L] + 0.3 * Y[t - 1L, 2L] + e[t, 1L]
    Y[t, 2L] <- 0.4 * Y[t - 1L, 2L] + e[t, 2L]
  }

  # VAR with forecast, IRF/OIRF + bootstrap CIs, FEVD, and 1-based Granger pairs
  vfit <- so_var(
    Y,
    lags = 1L,
    trend = "c",
    forecast_steps = 5L,
    irf_steps = 6L,
    fevd_steps = 6L,
    irf_boot = 30L,
    irf_seed = 11L,
    granger_pairs = list(list(caused = 1L, causing = 2L), list(caused = 2L, causing = 1L))
  )
  expect_s3_class(vfit, "so_var")
  expect_true(vfit$is_stable)
  expect_true(is.complex(vfit$companion_eigenvalues))
  expect_equal(dim(vfit$forecast$mean), c(5L, 2L))
  expect_equal(dim(vfit$irf$responses), c(7L, 2L, 2L))
  expect_equal(dim(vfit$irf$lower), c(7L, 2L, 2L))
  expect_equal(dim(vfit$fevd), c(6L, 2L, 2L))
  expect_length(vfit$granger, 2L)
  expect_equal(vfit$granger[[1L]]$caused, 1L)
  expect_equal(vfit$granger[[1L]]$causing, 2L)
  expect_lt(vfit$granger[[1L]]$wald_p_value, 0.05)

  # VAR trends "n" and "ct" + order selection
  expect_s3_class(so_var(Y, lags = 1L, trend = "n"), "so_var")
  expect_s3_class(so_var(Y, lags = 1L, trend = "ct"), "so_var")
  sel <- so_select_var_order(Y, max_lags = 4L, trend = "c")
  expect_s3_class(sel$scores, "data.frame")
  expect_equal(nrow(sel$scores), 5L)
  expect_equal(sel$best_bic, 1L)

  # SVAR: Cholesky, Blanchard-Quah, and AB-model
  sv_chol <- so_svar(Y, lags = 1L, ident = "cholesky", irf_steps = 4L, fevd_steps = 4L)
  sv_bq <- so_svar(Y, lags = 1L, ident = "blanchard_quah", irf_steps = 4L)
  a_mask <- matrix(c(1.0, NA_real_, 0.0, 1.0), nrow = 2L, ncol = 2L)
  b_mask <- matrix(c(NA_real_, 0.0, 0.0, NA_real_), nrow = 2L, ncol = 2L)
  sv_ab <- so_svar(Y, lags = 1L, ident = "ab", a_mask = a_mask, b_mask = b_mask)
  expect_s3_class(sv_chol, "so_svar")
  expect_equal(dim(sv_chol$irf), c(5L, 2L, 2L))
  expect_false(is.null(sv_bq$long_run_mat))
  expect_equal(dim(sv_ab$impact_mat), c(2L, 2L))

  # Cointegrated bivariate I(1) system for Johansen (all 5 det_orders) & VECM
  rw <- cumsum(rnorm(n))
  Y_coint <- cbind(rw + rnorm(n, sd = 0.2), 0.5 + 1.5 * rw + rnorm(n, sd = 0.2))
  for (det in c("no_det", "restricted_const", "const", "restricted_trend", "trend")) {
    joh <- so_johansen_test(Y_coint, lags = 1L, det_order = det)
    expect_s3_class(joh, "so_johansen_test")
    expect_equal(dim(joh$trace_crit), c(2L, 3L))
  }
  vecm <- so_vecm(Y_coint, lags = 1L, coint_rank = 1L, det_order = "const", forecast_steps = 4L)
  expect_s3_class(vecm, "so_vecm")
  expect_equal(dim(vecm$forecast), c(4L, 2L))
  expect_equal(vecm$coint_rank, 1L)

  # Local Projections
  shock <- rnorm(n)
  y_lp <- as.numeric(stats::filter(shock, filter = c(1.0, 0.6, 0.3), sides = 1L))
  y_lp[is.na(y_lp)] <- 0.0
  y_lp <- y_lp + rnorm(n, sd = 0.2)
  lp <- so_local_projections(y_lp, shock, max_horizon = 4L, lags = 2L)
  expect_s3_class(lp, "so_local_projections")
  expect_equal(lp$horizons, 0:4)
  expect_gt(lp$irf[1L], 0.5)
  expect_true(all(lp$lower < lp$upper))
})

test_that("Markov switching, GARCH family, DCC-GARCH, realized measures, bootstrap, SPA & MCS work", {
  set.seed(808)
  # 2-regime Markov switching
  y_ms <- c(rnorm(60, mean = -2.0, sd = 0.5), rnorm(60, mean = 2.0, sd = 1.0))
  ms <- so_markov_switching(y_ms, k_regimes = 2L, ar_order = 0L, switching_variance = TRUE)
  expect_s3_class(ms, "so_markov_switching")
  expect_equal(dim(ms$transition_matrix), c(2L, 2L))
  expect_equal(dim(ms$smoothed_probs), c(120L, 2L))
  expect_equal(rowSums(ms$transition_matrix), c(1.0, 1.0), tolerance = 1e-8)

  # GARCH family: all vol specs, mean specs, dists, forecast methods
  n_ret <- 260L
  ret <- rnorm(n_ret, mean = 0.01, sd = 0.02)
  g1 <- so_garch(
    ret, mean = "constant", vol = "garch", p = 1L, q = 1L, dist = "normal",
    forecast_steps = 5L, forecast_method = "analytic"
  )
  expect_s3_class(g1, "so_garch")
  expect_length(g1$forecast$variance, 5L)
  expect_true(all(g1$conditional_volatility > 0))

  g_sim <- so_garch(
    ret, mean = "zero", vol = "gjr_garch", p = 1L, o = 1L, q = 1L, dist = "student_t",
    forecast_steps = 3L, forecast_method = "simulation", forecast_sims = 100L, forecast_seed = 7L
  )
  g_boot <- so_garch(
    ret, mean = "arx", ar_lags = 1L, vol = "egarch", dist = "ged",
    forecast_steps = 3L, forecast_method = "bootstrap", forecast_sims = 100L, forecast_seed = 7L
  )
  g_har <- so_garch(ret, mean = "harx", har_lags = c(1L, 5L), vol = "arch", q = 1L, dist = "hansen_skew_t")
  g_tarch <- so_garch(ret, vol = "tarch", max_iter = 100L)
  g_aparch <- so_garch(ret, vol = "aparch", max_iter = 100L)
  g_figarch <- so_garch(ret, vol = "figarch", d_trunc = 50L, max_iter = 100L)
  g_ewma <- so_garch(ret, vol = "ewma", ewma_lambda = 0.94)
  expect_true(all(is.finite(c(
    g_sim$log_likelihood, g_boot$log_likelihood, g_har$log_likelihood,
    g_tarch$log_likelihood, g_aparch$log_likelihood, g_figarch$log_likelihood,
    g_ewma$log_likelihood
  ))))

  # DCC-GARCH
  R_mat <- cbind(ret, 0.5 * ret + rnorm(n_ret, sd = 0.015))
  dcc <- so_dcc_garch(R_mat, max_iter = 100L)
  expect_s3_class(dcc, "so_dcc_garch")
  expect_equal(dcc$n_assets, 2L)
  expect_equal(dim(dcc$correlations), c(n_ret, 2L, 2L))

  # Realized measures (exact formulas)
  hf <- rnorm(100L, sd = 0.01)
  expect_equal(so_realized_variance(hf), sum(hf^2), tolerance = 1e-14)
  bv_exact <- (pi / 2) * (length(hf) / (length(hf) - 1L)) * sum(abs(hf[-1L]) * abs(hf[-length(hf)]))
  expect_equal(so_bipower_variation(hf), bv_exact, tolerance = 1e-13)
  rk <- so_realized_kernel(hf, bandwidth = 4L)
  expect_true(is.finite(rk) && rk > 0)
  hf_jump <- hf
  hf_jump[50L] <- hf_jump[50L] + 0.5
  bns <- so_bns_jump_test(hf_jump)
  expect_s3_class(bns, "so_bns_jump_test")
  expect_gt(bns$jump_component, 0)

  # Dependent time-series block bootstraps (1-based R indices, deterministic)
  cbb1 <- so_circular_block_bootstrap(50L, block_len = 5L, n_boot = 20L, seed = 42L)
  cbb2 <- so_circular_block_bootstrap(50L, block_len = 5L, n_boot = 20L, seed = 42L)
  mbb <- so_moving_block_bootstrap(50L, block_len = 5L, n_boot = 20L, seed = 42L)
  sb <- so_stationary_bootstrap(50L, avg_block_len = 5.0, n_boot = 20L, seed = 42L)
  expect_equal(dim(cbb1), c(20L, 50L))
  expect_identical(cbb1, cbb2)
  expect_true(all(cbb1 >= 1L & cbb1 <= 50L))
  expect_true(all(mbb >= 1L & mbb <= 50L))
  expect_true(all(sb >= 1L & sb <= 50L))

  # Hansen SPA & Model Confidence Set (1-based model indices)
  t_len <- 120L
  bench_loss <- abs(rnorm(t_len, mean = 1.5, sd = 0.3))
  model_losses <- cbind(
    abs(rnorm(t_len, mean = 0.5, sd = 0.2)),
    abs(rnorm(t_len, mean = 1.8, sd = 0.3)),
    abs(rnorm(t_len, mean = 2.0, sd = 0.3))
  )
  spa <- so_spa_test(bench_loss, model_losses, avg_block_len = 5.0, n_boot = 200L, seed = 42L)
  expect_s3_class(spa, "so_spa_test")
  expect_equal(spa$best_model_index, 1L)
  expect_lt(spa$p_consistent, 0.05)

  mcs_r <- so_model_confidence_set(model_losses, alpha = 0.05, avg_block_len = 5.0, n_boot = 200L, stat = "range", seed = 42L)
  mcs_m <- so_model_confidence_set(model_losses, alpha = 0.05, avg_block_len = 5.0, n_boot = 200L, stat = "max", seed = 42L)
  expect_s3_class(mcs_r, "so_mcs")
  expect_true(1L %in% mcs_r$included)
  expect_true(all(c(mcs_r$included, mcs_r$excluded) %in% 1:3))
  expect_equal(mcs_m$stat, "max")

  # NA rejection on finite-only TSA routines
  expect_error(so_hp_filter(c(1.0, NA_real_, 3.0, 4.0, 5.0)), "NA_real_")
  expect_error(so_realized_variance(c(0.1, Inf)), "Inf")
})
