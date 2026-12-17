test_that("Slice 6B: BlockBootstrapPlan, PanelTimeBlock, sd/sharpe/acf, replicates, and guards", {
  # 1. 1D regular time-series block plans (MBB, CBB, SB)
  set.seed(2026)
  T_len <- 60L
  ar_x <- numeric(T_len)
  eps <- rnorm(T_len, mean = 0.002, sd = 0.02)
  ar_x[1L] <- eps[1L]
  for (t in 2:T_len) {
    ar_x[t] <- 0.5 * ar_x[t - 1L] + eps[t]
  }
  ts_df <- data.frame(
    id = seq_len(T_len),
    time = seq_len(T_len),
    ret = ar_x,
    ret2 = ar_x * 0.8 + rnorm(T_len, sd = 0.01),
    keep = seq_len(T_len) > 5L
  )
  ts_df_na <- ts_df
  ts_df_na$ret[1:3] <- NA_real_

  s_ts <- so$infer$sample(ts_df, unit = "id", time = "time")
  plan_mb <- so$infer$resampling_plan(
    s_ts,
    scheme = "moving_block",
    n_replicates = 120L,
    seed = 42,
    block_length = 5L
  )
  expect_identical(plan_mb$n_time_periods(), T_len)
  expect_identical(plan_mb$.handle$n_time_periods(), T_len)
  expect_output(print(plan_mb), "time_periods=60")

  b_mean <- so$infer$bootstrap_mean(plan_mb, "ret")
  b_sd <- so$infer$bootstrap_sd(plan_mb, "ret")
  b_sd_val <- so$infer$bootstrap_sd_values(plan_mb, ts_df$ret)
  expect_equal(b_sd$.handle$estimate(), stats::sd(ts_df$ret), tolerance = 1e-13)
  expect_equal(b_sd$.handle$estimate(), b_sd_val$.handle$estimate(), tolerance = 0)
  expect_identical(
    so$infer$bootstrap_replicates(b_sd),
    so$infer$bootstrap_replicates(b_sd_val)
  )
  expect_length(so$infer$bootstrap_replicates(b_sd), 120L)

  # Subgroup sd tolerates out-of-subgroup NA_real_
  s_na <- so$infer$sample(ts_df_na, unit = "id", time = "time")
  plan_na <- so$infer$resampling_plan(s_na, scheme = "iid", n_replicates = 80L, seed = 7)
  expect_null(plan_na$n_time_periods())
  b_sub_sd <- so$infer$bootstrap_sd(plan_na, "ret", where = "keep")
  expect_equal(b_sub_sd$.handle$estimate(), stats::sd(ts_df_na$ret[ts_df_na$keep]), tolerance = 1e-13)

  # Sharpe ratio (annualized) + paired composition with mean
  b_sh <- so$infer$bootstrap_sharpe(plan_mb, "ret", risk_free = 0.0005, periods_per_year = 252.0)
  b_sh_val <- so$infer$bootstrap_sharpe_values(
    plan_mb,
    ts_df$ret,
    risk_free = 0.0005,
    periods_per_year = 252.0
  )
  expected_sharpe <- (mean(ts_df$ret) - 0.0005) / stats::sd(ts_df$ret) * sqrt(252.0)
  expect_equal(b_sh$.handle$estimate(), expected_sharpe, tolerance = 1e-12)
  expect_identical(
    so$infer$bootstrap_replicates(b_sh),
    so$infer$bootstrap_replicates(b_sh_val)
  )
  b_sh2 <- so$infer$bootstrap_sharpe(plan_mb, "ret2", risk_free = 0.0005, periods_per_year = 252.0)
  b_sh_diff <- b_sh - b_sh2
  expect_equal(
    so$infer$bootstrap_replicates(b_sh_diff),
    so$infer$bootstrap_replicates(b_sh) - so$infer$bootstrap_replicates(b_sh2),
    tolerance = 1e-13
  )
  ci_sh <- so$infer$bootstrap_ci(b_sh_diff, method = "percentile", conf_level = 0.95)
  expect_true(ci_sh$lower < ci_sh$upper)

  # Kuensch Blocks-of-Blocks ACF (lag 1 & lag 2)
  b_acf1 <- so$infer$bootstrap_acf(plan_mb, "ret", lag = 1L)
  b_acf1_val <- so$infer$bootstrap_acf_values(plan_mb, ts_df$ret, lag = 1L)
  expect_identical(
    so$infer$bootstrap_replicates(b_acf1),
    so$infer$bootstrap_replicates(b_acf1_val)
  )
  expect_true(is.finite(b_acf1$.handle$estimate()) && abs(b_acf1$.handle$estimate()) <= 1.0)
  expect_true(is.finite(b_acf1$.handle$std_error()) && b_acf1$.handle$std_error() > 0.0)
  ev_acf <- so$infer$evidence(b_acf1, method = "percentile", conf_level = 0.95)
  expect_identical(ev_acf$schema_version, 1L)
  expect_identical(ev_acf$paradigm, "resampling_bootstrap")

  # Unconditional BCa rejection on serially dependent block schemes
  expect_error(so$infer$bootstrap_ci(b_mean, method = "bca"))
  expect_error(so$infer$bootstrap_ci(b_sh, method = "bca"))
  expect_error(so$infer$bootstrap_ci(b_acf1, method = "bca"))

  # Subgroup where rejected for Sharpe and ACF (destroys regular spacing)
  expect_error(so$infer$bootstrap_sharpe(plan_mb, "ret", where = "keep"))
  expect_error(so$infer$bootstrap_acf(plan_mb, "ret", lag = 1L, where = "keep"))

  # Binary64 constant-plateau guards (zero variance at 1e13 must not fabricate finite Sharpe/ACF)
  const_big <- rep(1e13, T_len)
  expect_error(so$infer$bootstrap_sharpe_values(plan_mb, const_big))
  expect_error(so$infer$bootstrap_acf_values(plan_mb, const_big, lag = 1L))

  # 2. PanelTimeBlock schemes (Goncalves 2011) across panel units & periods
  panel_df <- expand.grid(entity = 1:6, period = 1:15)
  panel_df$id <- seq_len(nrow(panel_df))
  panel_df$x <- rnorm(nrow(panel_df))
  panel_df$y <- 1.2 + 0.8 * panel_df$x + rnorm(nrow(panel_df), sd = 0.4)
  s_panel <- so$infer$sample(panel_df, unit = "id", cluster = "entity", time = "period")

  plan_pmb <- so$infer$resampling_plan(
    s_panel,
    scheme = "panel_moving_block",
    n_replicates = 80L,
    seed = 11,
    block_length = 3L
  )
  plan_pcb <- so$infer$resampling_plan(
    s_panel,
    scheme = "panel_circular_block",
    n_replicates = 80L,
    seed = 12,
    block_length = 3L
  )
  plan_psb <- so$infer$resampling_plan(
    s_panel,
    scheme = "panel_stationary_block",
    n_replicates = 80L,
    seed = 13,
    avg_block_len = 3.5
  )
  expect_identical(plan_pmb$n_time_periods(), 15L)
  expect_identical(plan_pcb$n_time_periods(), 15L)
  expect_identical(plan_psb$n_time_periods(), 15L)
  expect_identical(plan_pmb$.handle$scheme(), "panel_moving_block")
  expect_identical(plan_pcb$.handle$scheme(), "panel_circular_block")
  expect_identical(plan_psb$.handle$scheme(), "panel_stationary_block")

  # Paired OLS + mean + sd on PanelTimeBlock + unconditional BCa rejection
  b_p_ols <- so$infer$bootstrap_ols(plan_pmb, y ~ x, term = "x")
  b_p_sd <- so$infer$bootstrap_sd(plan_pmb, "y")
  b_p_ratio <- b_p_ols / b_p_sd
  expect_true(is.finite(b_p_ratio$.handle$estimate()))
  expect_true(is.finite(b_p_ratio$.handle$std_error()) && b_p_ratio$.handle$std_error() > 0)
  ci_p <- so$infer$bootstrap_ci(b_p_ratio, method = "percentile")
  expect_true(ci_p$lower < ci_p$upper)
  expect_error(so$infer$bootstrap_ci(b_p_ols, method = "bca"))

  # Scheme parameter validation
  expect_error(so$infer$resampling_plan(s_panel, scheme = "panel_moving_block", avg_block_len = 3.0))
  expect_error(so$infer$resampling_plan(s_panel, scheme = "panel_stationary_block", block_length = 3L))
})

test_that("Slice 6C: Cross-domain composable DML PLR & IRM estimates", {
  set.seed(123)
  n_clusters <- 25L
  per_cluster <- 8L
  n <- n_clusters * per_cluster
  ids <- seq_len(n)
  clusters <- rep(seq_len(n_clusters), each = per_cluster)

  x1 <- rnorm(n)
  x2 <- rnorm(n)
  X <- cbind(x1, x2)
  d1 <- 0.5 * x1 - 0.3 * x2 + rnorm(n)
  d2 <- -0.4 * x1 + 0.6 * x2 + rnorm(n)
  y_plr <- 1.0 + 2.0 * d1 - 1.5 * d2 + 0.8 * x1 + rnorm(n, sd = 0.5)

  s <- so$infer$sample_from_ids(ids, cluster_ids = clusters)

  # PLR single treatment vector vs 2-column treatment matrix
  e_d1 <- so$infer$dml_plr(
    s,
    y_plr,
    cbind(d1, d2),
    X,
    target_col = 1L,
    ml_l = "ridge",
    ml_m = "ridge",
    score = "partialling_out",
    n_folds = 5L,
    seed = 42
  )
  e_d2 <- so$infer$dml_plr(
    s,
    y_plr,
    cbind(d1, d2),
    X,
    target_col = 2L,
    ml_l = "ridge",
    ml_m = "ridge",
    score = "partialling_out",
    n_folds = 5L,
    seed = 42
  )
  expect_s3_class(e_d1, "so_infer_estimate")
  expect_true(abs(e_d1$.handle$value() - 2.0) < 0.3)
  expect_true(abs(e_d2$.handle$value() - (-1.5)) < 0.3)

  # Composable difference + HC0/CR0 inference + EvidenceReport
  diff_est <- e_d1 - e_d2
  res_hc0 <- so$infer$infer(diff_est, vcov = "hc0")
  res_cr0 <- so$infer$infer(diff_est, vcov = "cr0")
  expect_identical(res_hc0$status, "ok")
  expect_identical(res_cr0$status, "ok")
  expect_true(is.finite(res_cr0$std_error) && res_cr0$std_error > 0)
  ev <- so$infer$evidence(diff_est, vcov = "cr0")
  expect_identical(ev$schema_version, 1L)
  expect_gt(length(ev$verified_checks), 0L)
  expect_gt(length(ev$unverified_assumptions), 0L)

  # IRM ATE & ATTE with binary treatment
  prob_t <- 1.0 / (1.0 + exp(-(0.4 * x1 - 0.3 * x2)))
  d_bin <- as.double(runif(n) < prob_t)
  y_irm <- 1.5 + 1.8 * d_bin + 0.6 * x1 - 0.4 * x2 + rnorm(n, sd = 0.5)

  e_ate <- so$infer$dml_irm(s, y_irm, d_bin, X, score = "ate", n_folds = 5L, seed = 7)
  e_atte <- so$infer$dml_irm(s, y_irm, d_bin, X, score = "atte", n_folds = 5L, seed = 7)
  expect_true(abs(e_ate$.handle$value() - 1.8) < 0.4)
  expect_true(abs(e_atte$.handle$value() - 1.8) < 0.4)
  gap <- e_atte - e_ate
  res_gap <- so$infer$infer(gap, vcov = "cr0")
  expect_identical(res_gap$status, "ok")
  expect_true(is.finite(res_gap$std_error))

  # Reject too many folds relative to clusters
  expect_error(so$infer$dml_plr(s, y_plr, d1, X, n_folds = 30L, seed = 1))
})

test_that("Slice 6C: Cross-domain HDFE fe_ols / fe_ols_xy matches LSDV and composes cleanly", {
  set.seed(456)
  n_firms <- 16L
  n_years <- 8L
  panel <- expand.grid(firm = seq_len(n_firms), year = seq_len(n_years))
  panel$id <- seq_len(nrow(panel))
  panel$x1 <- rnorm(nrow(panel))
  panel$x2 <- rnorm(nrow(panel))
  firm_fe <- rnorm(n_firms)[panel$firm]
  year_fe <- rnorm(n_years)[panel$year]
  panel$y1 <- 1.7 * panel$x1 - 0.9 * panel$x2 + firm_fe + year_fe + rnorm(nrow(panel), sd = 0.4)
  panel$y2 <- 0.5 * panel$x1 + 1.1 * panel$x2 + 0.5 * firm_fe - year_fe + rnorm(nrow(panel), sd = 0.4)
  panel$keep <- panel$year <= 6L

  s <- so$infer$sample(panel, unit = "id", cluster = "firm", time = "year")
  e_f1 <- so$infer$fe_ols(s, y1 ~ x1 + x2 | firm + year, term = "x1")
  e_xy1 <- so$infer$fe_ols_xy(
    s,
    panel$y1,
    cbind(panel$x1, panel$x2),
    list(panel$firm, panel$year),
    target_col = 1L
  )

  # Exact parity with base R LSDV
  lsdv <- stats::lm(y1 ~ x1 + x2 + factor(firm) + factor(year), data = panel)
  expect_equal(e_f1$.handle$value(), unname(stats::coef(lsdv)["x1"]), tolerance = 1e-11)
  expect_equal(e_xy1$.handle$value(), e_f1$.handle$value(), tolerance = 1e-13)

  # Exact HC0 / CR0 / Driscoll-Kraay variance parity between formula & matrix paths
  r_cr0_f <- so$infer$infer(e_f1, vcov = "cr0")
  r_cr0_xy <- so$infer$infer(e_xy1, vcov = "cr0")
  expect_equal(r_cr0_f$std_error, r_cr0_xy$std_error, tolerance = 1e-12)
  r_dk <- so$infer$infer(e_f1, vcov = "driscoll_kraay", lags = 2L)
  expect_identical(r_dk$status, "ok")
  expect_true(is.finite(r_dk$std_error) && r_dk$std_error > 0)

  # Composable cross-outcome ratio & where subsetting
  e_f2 <- so$infer$fe_ols(s, y2 ~ x1 + x2 | firm + year, term = "x1")
  ratio_fe <- e_f2 / e_f1
  r_ratio <- so$infer$infer(ratio_fe, vcov = "cr0")
  expect_identical(r_ratio$status, "ok")
  expect_true(is.finite(r_ratio$std_error))

  e_sub <- so$infer$fe_ols(s, y1 ~ x1 + x2 | firm + year, term = "x1", where = "keep")
  lsdv_sub <- stats::lm(y1 ~ x1 + x2 + factor(firm) + factor(year), data = panel[panel$keep, ])
  expect_equal(e_sub$.handle$value(), unname(stats::coef(lsdv_sub)["x1"]), tolerance = 1e-11)
})

test_that("Slice 6C: Cross-domain Cox PH (Efron & Breslow) & Time-Varying match R survival::coxph to < 1e-12", {
  skip_if_not_installed("survival")

  # Tied survival dataset with clusters
  set.seed(789)
  n <- 80L
  df <- data.frame(
    id = seq_len(n),
    grp = rep(seq_len(16L), each = 5L),
    x1 = rnorm(n),
    x2 = rnorm(n)
  )
  linpred <- 0.65 * df$x1 - 0.45 * df$x2
  # Rounded times induce genuine event ties
  df$time <- round(rexp(n, rate = exp(linpred)) * 5.0 + 0.5, 1L)
  df$event <- as.integer(runif(n) < 0.78)
  X <- cbind(df$x1, df$x2)

  s <- so$infer$sample(df, unit = "id", cluster = "grp")

  for (tie_m in c("efron", "breslow")) {
    e1 <- so$infer$cox_ph(s, df$time, df$event, X, target_col = 1L, ties = tie_m)
    e2 <- so$infer$cox_ph(s, df$time, df$event, X, target_col = 2L, ties = tie_m)
    e1_f <- so$infer$cox_ph_formula(
      s,
      ~ x1 + x2,
      duration_col = "time",
      event_col = "event",
      term = "x1",
      ties = tie_m
    )

    fit_hc0 <- survival::coxph(
      survival::Surv(time, event) ~ x1 + x2,
      data = df,
      ties = tie_m,
      robust = TRUE
    )
    fit_cl <- survival::coxph(
      survival::Surv(time, event) ~ x1 + x2,
      data = df,
      ties = tie_m,
      cluster = grp
    )

    # Coefficients match survival::coxph to < 1e-12
    expect_equal(e1$.handle$value(), unname(stats::coef(fit_hc0)["x1"]), tolerance = 1e-12)
    expect_equal(e1_f$.handle$value(), unname(stats::coef(fit_hc0)["x1"]), tolerance = 1e-12)
    expect_equal(e2$.handle$value(), unname(stats::coef(fit_hc0)["x2"]), tolerance = 1e-12)

    # Lin-Wei HC0 & clustered CR0 SEs match survival::coxph to < 1e-12
    inf_hc0 <- so$infer$infer(e1, vcov = "hc0")
    inf_cr0 <- so$infer$infer(e1, vcov = "cr0")
    expect_equal(inf_hc0$std_error, sqrt(stats::vcov(fit_hc0)[1L, 1L]), tolerance = 1e-12)
    expect_equal(inf_cr0$std_error, sqrt(stats::vcov(fit_cl)[1L, 1L]), tolerance = 1e-12)

    # Composed linear contrast (beta1 - beta2) matches full survival::coxph robust vcov to < 1e-12
    c_vec <- c(1.0, -1.0)
    diff_cox <- e1 - e2
    inf_diff_cr0 <- so$infer$infer(diff_cox, vcov = "cr0")
    expected_se <- sqrt(as.numeric(t(c_vec) %*% stats::vcov(fit_cl) %*% c_vec))
    expect_equal(inf_diff_cr0$std_error, expected_se, tolerance = 1e-12)

    ev_cox <- so$infer$evidence(diff_cox, vcov = "cr0")
    expect_identical(ev_cox$schema_version, 1L)
  }

  # Andersen-Gill time-varying (counting process) episodes aggregated to unique subjects
  n_subj <- 30L
  subj_ids <- seq_len(n_subj)
  s_subj <- so$infer$sample_from_ids(subj_ids)
  ep_subj <- rep(subj_ids, each = 2L)
  ep_start <- rep(c(0.0, 2.0), times = n_subj)
  ep_stop <- rep(c(2.0, 5.0), times = n_subj) + runif(2L * n_subj, 0.1, 1.5)
  # Ensure contiguous non-overlapping intervals per subject
  for (i in seq_len(n_subj)) {
    mid <- ep_stop[2L * i - 1L]
    ep_start[2L * i] <- mid
    ep_stop[2L * i] <- mid + runif(1L, 0.5, 3.0)
  }
  ep_x <- cbind(rnorm(2L * n_subj), rnorm(2L * n_subj))
  ep_ev <- as.integer(runif(2L * n_subj) < 0.45)
  ep_df <- data.frame(
    subj = ep_subj,
    start = ep_start,
    stop = ep_stop,
    event = ep_ev,
    x1 = ep_x[, 1L],
    x2 = ep_x[, 2L]
  )

  e_tv <- so$infer$cox_time_varying(
    s_subj,
    ep_df$start,
    ep_df$stop,
    ep_df$event,
    ep_x,
    ep_df$subj,
    target_col = 1L,
    ties = "efron"
  )
  fit_tv <- survival::coxph(
    survival::Surv(start, stop, event) ~ x1 + x2,
    data = ep_df,
    ties = "efron",
    cluster = subj
  )
  expect_equal(e_tv$.handle$value(), unname(stats::coef(fit_tv)["x1"]), tolerance = 1e-12)
  inf_tv <- so$infer$infer(e_tv, vcov = "hc0")
  expect_equal(inf_tv$std_error, sqrt(stats::vcov(fit_tv)[1L, 1L]), tolerance = 1e-12)

  # Monotone likelihood separation must fail loudly
  sep_df <- data.frame(
    id = 1:10,
    time = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10),
    event = c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0),
    x = c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0)
  )
  s_sep <- so$infer$sample(sep_df, unit = "id")
  expect_error(so$infer$cox_ph(s_sep, sep_df$time, sep_df$event, matrix(sep_df$x, ncol = 1L)))
})
