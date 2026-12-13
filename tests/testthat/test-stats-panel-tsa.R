test_that("so$special and so$dist match base R special and distribution functions", {
  x_pos <- c(0.25, 0.5, 1.0, 2.5, 5.0, 10.0)
  expect_equal(so$special$gamma(x_pos), gamma(x_pos), tolerance = 1e-12)
  expect_equal(so$special$lgamma(x_pos), lgamma(x_pos), tolerance = 1e-12)
  expect_equal(so$special$digamma(x_pos), digamma(x_pos), tolerance = 1e-12)
  expect_equal(so$special$trigamma(x_pos), trigamma(x_pos), tolerance = 1e-12)
  expect_equal(so$special$beta(c(0.5, 2.0, 3.5), c(0.5, 3.0, 4.5)), beta(c(0.5, 2.0, 3.5), c(0.5, 3.0, 4.5)), tolerance = 1e-12)
  expect_equal(so$special$betainc(2.0, 3.0, c(0.1, 0.5, 0.9)), stats::pbeta(c(0.1, 0.5, 0.9), 2.0, 3.0), tolerance = 1e-12)

  z <- c(-3.0, -1.96, 0.0, 1.96, 3.0)
  expect_equal(so$special$ndtr(z), stats::pnorm(z), tolerance = 1e-13)
  expect_equal(so$special$ndtri(c(0.01, 0.025, 0.5, 0.975, 0.99)), stats::qnorm(c(0.01, 0.025, 0.5, 0.975, 0.99)), tolerance = 1e-12)
  expect_equal(so$special$erf(z), 2 * stats::pnorm(z * sqrt(2)) - 1, tolerance = 1e-13)
  expect_equal(so$special$erfc(z), 2 * stats::pnorm(-z * sqrt(2)), tolerance = 1e-13)

  # NA propagation in special & dist
  out_na <- so$special$lgamma(c(1.0, NA_real_, 3.0))
  expect_true(is.na(out_na[2L]))
  expect_equal(out_na[c(1L, 3L)], lgamma(c(1.0, 3.0)), tolerance = 1e-13)

  # Distributions vs base R d/p/q
  p <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  expect_equal(so$dist$norm_pdf(z, mean = 1.5, sd = 2.0), stats::dnorm(z, 1.5, 2.0), tolerance = 1e-13)
  expect_equal(so$dist$norm_cdf(z, mean = 1.5, sd = 2.0), stats::pnorm(z, 1.5, 2.0), tolerance = 1e-13)
  expect_equal(so$dist$norm_ppf(p, mean = 1.5, sd = 2.0), stats::qnorm(p, 1.5, 2.0), tolerance = 1e-12)

  expect_equal(so$dist$t_pdf(z, df = 10), stats::dt(z, df = 10), tolerance = 1e-12)
  expect_equal(so$dist$t_cdf(z, df = 10), stats::pt(z, df = 10), tolerance = 1e-12)
  expect_equal(so$dist$t_ppf(p, df = 10), stats::qt(p, df = 10), tolerance = 1e-11)

  expect_equal(so$dist$chisq_cdf(x_pos, df = 4), stats::pchisq(x_pos, df = 4), tolerance = 1e-12)
  expect_equal(so$dist$chisq_ppf(p, df = 4), stats::qchisq(p, df = 4), tolerance = 1e-11)

  expect_equal(so$dist$f_cdf(x_pos, df1 = 3, df2 = 12), stats::pf(x_pos, df1 = 3, df2 = 12), tolerance = 1e-12)
  expect_equal(so$dist$f_ppf(p, df1 = 3, df2 = 12), stats::qf(p, df1 = 3, df2 = 12), tolerance = 1e-11)
})

test_that("so_stats hypothesis tests match base R stats::t.test, ks.test, cor.test, shapiro.test", {
  set.seed(2026)
  x <- rnorm(35, mean = 1.2, sd = 0.9)
  y <- rnorm(40, mean = 0.5, sd = 1.3)

  # 1-sample t-test
  t1_so <- so_t_test(x, mu = 0.8)
  t1_r <- stats::t.test(x, mu = 0.8)
  expect_s3_class(t1_so, "so_htest")
  expect_equal(t1_so$statistic, unname(t1_r$statistic), tolerance = 1e-12)
  expect_equal(t1_so$p.value, t1_r$p.value, tolerance = 1e-12)
  expect_equal(t1_so$parameter, unname(t1_r$parameter), tolerance = 1e-12)
  expect_equal(as.numeric(t1_so$conf.int), as.numeric(t1_r$conf.int), tolerance = 1e-11)

  # 2-sample Welch t-test
  tw_so <- so_t_test(x, y, var.equal = FALSE)
  tw_r <- stats::t.test(x, y, var.equal = FALSE)
  expect_equal(tw_so$statistic, unname(tw_r$statistic), tolerance = 1e-12)
  expect_equal(tw_so$p.value, tw_r$p.value, tolerance = 1e-12)
  expect_equal(tw_so$parameter, unname(tw_r$parameter), tolerance = 1e-12)
  expect_equal(as.numeric(tw_so$conf.int), as.numeric(tw_r$conf.int), tolerance = 1e-11)

  # 2-sample Student t-test
  ts_so <- so_t_test(x, y, var.equal = TRUE)
  ts_r <- stats::t.test(x, y, var.equal = TRUE)
  expect_equal(ts_so$statistic, unname(ts_r$statistic), tolerance = 1e-12)
  expect_equal(ts_so$p.value, ts_r$p.value, tolerance = 1e-12)

  # Two-sample KS test
  ks_so <- so_ks_test(x, y)
  ks_r <- stats::ks.test(x, y, exact = TRUE)
  expect_equal(ks_so$statistic, unname(ks_r$statistic), tolerance = 1e-12)
  expect_equal(ks_so$p.value, ks_r$p.value, tolerance = 1e-10)

  # Pearson & Spearman correlation
  x2 <- rnorm(30)
  y2 <- 0.7 * x2 + rnorm(30, sd = 0.5)
  p_so <- so_pearson_corr(x2, y2)
  p_r <- stats::cor.test(x2, y2, method = "pearson")
  expect_equal(p_so$estimate, unname(p_r$estimate), tolerance = 1e-12)
  expect_equal(p_so$p.value, p_r$p.value, tolerance = 1e-12)

  sp_so <- so_spearman_corr(x2, y2)
  sp_r <- stats::cor.test(x2, y2, method = "spearman", exact = FALSE)
  expect_equal(sp_so$estimate, unname(sp_r$estimate), tolerance = 1e-12)

  # Shapiro-Wilk normality test
  sw_so <- so_shapiro_test(x)
  sw_r <- stats::shapiro.test(x)
  expect_equal(sw_so$statistic, unname(sw_r$statistic), tolerance = 1e-7)
  expect_equal(sw_so$p.value, sw_r$p.value, tolerance = 1e-6)
})

test_that("so_feols matches base R LSDV stats::lm(... + factor(fe1) + factor(fe2))", {
  set.seed(99)
  n_firms <- 15L
  n_years <- 8L
  panel <- expand.grid(firm = seq_len(n_firms), year = seq_len(n_years))
  n <- nrow(panel)
  firm_fe <- rnorm(n_firms, sd = 2.0)
  year_fe <- rnorm(n_years, sd = 1.0)
  panel$x1 <- rnorm(n)
  panel$x2 <- rnorm(n)
  panel$y <- 1.8 * panel$x1 - 0.9 * panel$x2 +
    firm_fe[panel$firm] + year_fe[panel$year] + rnorm(n, sd = 0.4)

  fit_fe <- so_feols(y ~ x1 + x2 | firm + year, data = panel)
  fit_lsdv <- stats::lm(y ~ x1 + x2 + factor(firm) + factor(year), data = panel)

  expect_s3_class(fit_fe, "so_feols")
  expect_equal(
    unname(coef(fit_fe)[c("x1", "x2")]),
    unname(coef(fit_lsdv)[c("x1", "x2")]),
    tolerance = 1e-9
  )
  expect_equal(
    unname(vcov(fit_fe)[c("x1", "x2"), c("x1", "x2")]),
    unname(vcov(fit_lsdv)[c("x1", "x2"), c("x1", "x2")]),
    tolerance = 1e-8
  )
  expect_equal(residuals(fit_fe), unname(residuals(fit_lsdv)), tolerance = 1e-9)
  expect_equal(nobs(fit_fe), n)

  # Clustered SE and matrix escape hatch
  fit_cl <- so_feols(y ~ x1 + x2 | firm + year, data = panel, vcov = "Cluster", cluster = "firm")
  expect_true(all(diag(vcov(fit_cl)) > 0))
  fit_mat <- so_feols_fit(
    panel$y,
    cbind(x1 = panel$x1, x2 = panel$x2),
    list(panel$firm, panel$year)
  )
  expect_equal(unname(coef(fit_mat)), unname(coef(fit_fe)), tolerance = 1e-11)
})

test_that("so_arima, so_forecast, so_adf_test, so_acf, so_pacf match base R time series oracles", {
  y <- as.numeric(datasets::lh)
  fit_so <- so_arima(y, order = c(1L, 0L, 0L))
  fit_r <- stats::arima(y, order = c(1L, 0L, 0L), method = "ML")

  expect_s3_class(fit_so, "so_arima")
  expect_equal(unname(coef(fit_so)["ar.L1"]), unname(coef(fit_r)["ar1"]), tolerance = 1e-3)
  expect_equal(as.numeric(logLik(fit_so)), as.numeric(logLik(fit_r)), tolerance = 1e-2)
  expect_equal(nobs(fit_so), length(y))

  # Multi-step forecast matches stats::predict.Arima closely
  fc <- so_forecast(fit_so, h = 5L, level = 0.95)
  fc_r <- stats::predict(fit_r, n.ahead = 5L)
  expect_s3_class(fc, "so_forecast")
  expect_equal(fc$mean, as.numeric(fc_r$pred), tolerance = 2e-2)
  expect_true(all(fc$lower < fc$mean & fc$mean < fc$upper))
  expect_equal(predict(fit_so, n.ahead = 5L)$mean, fc$mean, tolerance = 1e-12)

  # ACF parity with stats::acf
  acf_so <- so_acf(y, nlags = 10L)
  acf_r <- as.numeric(stats::acf(y, lag.max = 10L, plot = FALSE)$acf)
  expect_equal(acf_so$values, acf_r, tolerance = 1e-12)

  # PACF sanity & lag-1 equality with ACF lag-1
  pacf_so <- so_pacf(y, nlags = 10L)
  expect_length(pacf_so, 11L)
  expect_equal(pacf_so[1L], 1.0, tolerance = 1e-14)
  expect_equal(pacf_so[2L], acf_so$values[2L], tolerance = 1e-12)

  # ADF test distinguishes stationary white noise from random walk
  set.seed(55)
  stat_series <- rnorm(200)
  rw_series <- cumsum(rnorm(200))
  adf_stat <- so_adf_test(stat_series)
  adf_rw <- so_adf_test(rw_series)
  expect_s3_class(adf_stat, "so_adf_test")
  expect_lt(adf_stat$p.value, 0.05)
  expect_gt(adf_rw$p.value, 0.05)
})
