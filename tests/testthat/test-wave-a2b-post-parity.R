# Wave A2b R Parity Tests: `so-infer::post` (`so$post` / `so_predictions`,
# `so_avg_predictions`, `so_comparisons`, `so_avg_comparisons`, `so_slopes`,
# `so_avg_slopes`, `so_hypotheses`, `so_datagrid`).

make_a2b_fixture <- function(n = 120L, seed = 202604L) {
  set.seed(seed)
  fe <- rep(seq_len(15L), length.out = n)
  grp <- factor(rep(c("ctrl", "trt_a", "trt_b"), length.out = n), levels = c("ctrl", "trt_a", "trt_b"))
  flag <- rep(c(FALSE, TRUE), length.out = n)
  x1 <- rnorm(n, mean = 2.0, sd = 0.8)
  x2 <- rnorm(n, mean = 0.5, sd = 1.0)
  xpos <- exp(rnorm(n, mean = 0.4, sd = 0.35))
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  u <- rnorm(n, sd = 0.45)
  d <- 0.8 * z1 + 0.6 * z2 + 0.3 * x1 + 0.35 * u + rnorm(n, sd = 0.25)

  trt_eff <- ifelse(grp == "trt_a", 0.7, ifelse(grp == "trt_b", -0.5, 0.0))
  y <- 1.2 + 1.8 * x1 - 0.6 * x2 + 0.4 * x1 * x2 + 0.5 * log(xpos) + trt_eff + 0.25 * (fe %% 5L) + u
  y_iv <- 0.9 + 1.5 * d + 0.7 * x1 + u
  eta_bin <- -0.3 + 0.9 * x1 - 0.5 * x2 + 0.6 * (grp == "trt_a") - 0.4 * (grp == "trt_b")
  y_bin <- as.double(rbinom(n, 1L, plogis(eta_bin)))
  y_cnt <- as.double(rpois(n, lambda = exp(0.3 + 0.4 * x1 - 0.2 * x2)))
  time_s <- rexp(n, rate = exp(-0.5 + 0.45 * x1 - 0.25 * x2)) + 0.05
  event_s <- as.integer(runif(n) < 0.8)
  w_ana <- runif(n, 0.5, 2.5)
  w_freq <- as.double(sample(1:4, n, replace = TRUE))
  w_samp <- runif(n, 0.8, 3.0)

  data.frame(
    y = y,
    y_iv = y_iv,
    y_bin = y_bin,
    y_cnt = y_cnt,
    x1 = x1,
    x2 = x2,
    xpos = xpos,
    d = d,
    z1 = z1,
    z2 = z2,
    fe = fe,
    grp = grp,
    flag = flag,
    time = time_s,
    event = event_s,
    w_ana = w_ana,
    w_freq = w_freq,
    w_samp = w_samp,
    stringsAsFactors = FALSE
  )
}

test_that("Wave A2b predictions/comparisons/slopes work across all 6 model handles with exact S3 API", {
  df <- make_a2b_fixture(120L)
  nd <- df[1:12, ]

  m_ols <- so_ols(y ~ x1 + x2 + grp, data = df, vcov = "HC1")
  m_glm <- so_glm(y_bin ~ x1 + x2 + grp, data = df, family = "binomial")
  m_pois <- so_glm(y_cnt ~ x1 + x2, data = df, family = "poisson")
  m_fe <- so_feols(y ~ x1 + x2 | fe, data = df, vcov = "HC1")
  m_iv <- so_iv(y_iv ~ x1 | (d ~ z1 + z2), data = df, vcov = "HC1")
  m_cox <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, robust = TRUE)
  m_aft <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull")

  # 1. OLS predictions + S3 methods + Layer-2 parity
  p_ols <- so_predictions(m_ols, nd, compute_vcov = TRUE)
  expect_s3_class(p_ols, "so_post_result")
  expect_identical(nrow(as.data.frame(p_ols)), 12L)
  expect_equal(unname(p_ols$estimates), unname(predict(m_ols, nd)), tolerance = 1e-12)
  expect_equal(dim(vcov(p_ols)), c(12L, 12L))
  expect_equal(dim(confint(p_ols)), c(12L, 2L))
  expect_equal(unname(coef(p_ols)), unname(p_ols$estimates), tolerance = 1e-15)
  expect_true(is.data.frame(so_tidy(p_ols)))
  expect_s3_class(summary(p_ols), "so_summary")
  expect_output(print(p_ols), "PostResult")
  expect_equal(so$post$predictions(m_ols, nd)$estimates, p_ols$estimates, tolerance = 1e-14)

  # compute_vcov = FALSE suppresses covariance matrix cleanly
  p_novcov <- so_predictions(m_ols, nd, compute_vcov = FALSE)
  expect_null(vcov(p_novcov))

  # vcov override on OLS changes SEs while preserving point estimates
  p_hc3 <- so_predictions(m_ols, nd, vcov = "HC3")
  expect_equal(p_hc3$estimates, p_ols$estimates, tolerance = 1e-14)
  expect_false(isTRUE(all.equal(p_hc3$std_errors, p_ols$std_errors)))
  expect_true(grepl("HC3", p_hc3$vcov_kind, fixed = TRUE))

  # 2. GLM (binomial + poisson) response vs link scale
  p_glm_resp <- so_predictions(m_glm, nd, scale = "response")
  p_glm_link <- so_predictions(m_glm, nd, scale = "link")
  expect_equal(unname(p_glm_resp$estimates), plogis(unname(p_glm_link$estimates)), tolerance = 1e-12)
  expect_equal(p_glm_resp$scale, "response")
  expect_equal(p_glm_link$scale, "link")

  ap_pois <- so_avg_predictions(m_pois, df, scale = "response")
  expect_identical(nrow(as.data.frame(ap_pois)), 1L)
  expect_equal(unname(ap_pois$estimates), mean(fitted(m_pois)), tolerance = 1e-10)

  # 3. FeOls works on link scale (and supports HC0/HC1 vcov override), refuses response scale & HC3
  p_fe <- so_avg_predictions(m_fe, nd, scale = "link")
  expect_s3_class(p_fe, "so_post_result")
  expect_equal(p_fe$scale, "link")
  p_fe_hc0 <- so_avg_predictions(m_fe, nd, scale = "link", vcov = "HC0")
  expect_equal(p_fe_hc0$estimates, p_fe$estimates, tolerance = 1e-14)
  expect_false(isTRUE(all.equal(p_fe_hc0$std_errors, p_fe$std_errors)))
  expect_error(so_avg_predictions(m_fe, nd, scale = "link", vcov = "HC3"))
  expect_error(so_predictions(m_fe, nd, scale = "response"))

  # 4. IV predictions & slopes
  sl_iv <- so_avg_slopes(m_iv, df, "d")
  expect_equal(unname(sl_iv$estimates), unname(coef(m_iv)["d"]), tolerance = 1e-12)
  expect_equal(unname(sl_iv$std_errors), sqrt(vcov(m_iv)["d", "d"]), tolerance = 1e-12)

  # 5. Cox PH predictions, comparisons, slopes (response = relative risk, link = linear predictor)
  p_cox_resp <- so_predictions(m_cox, nd, scale = "response")
  p_cox_link <- so_predictions(m_cox, nd, scale = "link")
  expect_equal(unname(p_cox_resp$estimates), exp(unname(p_cox_link$estimates)), tolerance = 1e-12)
  sl_cox_link <- so_avg_slopes(m_cox, nd, "x1", scale = "link")
  expect_equal(unname(sl_cox_link$estimates), unname(coef(m_cox)["x1"]), tolerance = 1e-12)

  # 6. AFT predictions, comparisons, slopes (response vs link)
  p_aft_resp <- so_predictions(m_aft, nd, scale = "response")
  p_aft_link <- so_predictions(m_aft, nd, scale = "link")
  expect_true(all(p_aft_resp$estimates > 0))
  expect_true(all(is.finite(p_aft_resp$std_errors)))
  expect_true(all(is.finite(p_aft_link$std_errors)))
  cmp_aft <- so_avg_comparisons(m_aft, nd, "x1", contrast = "ratio_avg")
  expect_true(is.finite(cmp_aft$estimates) && cmp_aft$estimates > 0)
})

test_that("Wave A2b interactions, splines, log, ratios/odds-ratios/elasticities, and custom contrasts match calculus", {
  df <- make_a2b_fixture(120L)

  # Interaction + log(xpos) full-rank formula
  m_nl <- so_ols(y ~ x1 * x2 + log(xpos), data = df, vcov = "HC1")
  nd <- df[1:15, ]

  # Exact AD slope of log(xpos) = beta_log / xpos
  sl_log <- so_slopes(m_nl, nd, "xpos", kind = "dydx")
  b_log <- unname(coef(m_nl)["log(xpos)"])
  expect_equal(unname(sl_log$estimates), b_log / nd$xpos, tolerance = 1e-11)

  # Interaction slope dy/dx1 = beta_x1 + beta_{x1:x2} * x2
  sl_x1 <- so_slopes(m_nl, nd, "x1", kind = "dydx")
  b_x1 <- unname(coef(m_nl)["x1"])
  b_int <- unname(coef(m_nl)["x1:x2"])
  expect_equal(unname(sl_x1$estimates), b_x1 + b_int * nd$x2, tolerance = 1e-11)

  # All 4 slope / elasticity kinds
  for (k in c("dydx", "eyex", "eydx", "dyex")) {
    sk <- so_avg_slopes(m_nl, nd, "xpos", kind = k)
    expect_identical(nrow(as.data.frame(sk)), 1L, info = k)
    expect_true(is.finite(sk$estimates) && sk$std_errors > 0, info = k)
  }

  # Full-rank natural spline formula: exact AD slope matches central finite difference
  m_sp <- so_ols(y ~ x1 + ns(x2, df = 3), data = df, vcov = "HC1")
  sl_sp <- so_avg_slopes(m_sp, nd, "x2", kind = "dydx")
  eps <- 1e-6
  nd_p <- nd
  nd_p$x2 <- nd$x2 + eps
  nd_m <- nd
  nd_m$x2 <- nd$x2 - eps
  fd_sp <- mean((predict(m_sp, nd_p) - predict(m_sp, nd_m)) / (2 * eps))
  expect_equal(unname(sl_sp$estimates), fd_sp, tolerance = 1e-6)

  # GLM logit: all contrast kinds + categorical shifts + custom Dual expression
  m_logit <- so_glm(y_bin ~ x1 + x2 + grp, data = df, family = "binomial")
  for (ct in c(
    "difference", "ratio", "ratio_avg", "ln_ratio", "ln_ratio_avg",
    "lift", "lift_avg", "odds_ratio", "odds_ratio_avg",
    "ln_odds_ratio", "ln_odds_ratio_avg"
  )) {
    res <- so_avg_comparisons(m_logit, df, "x1", shift = 0.5, contrast = ct)
    expect_true(is.finite(res$estimates) && is.finite(res$std_errors) && res$std_errors > 0, info = ct)
  }

  # Categorical shifts: reference (default), pairwise, sequential, explicit pair
  c_ref <- so_avg_comparisons(m_logit, df, "grp")
  expect_identical(nrow(as.data.frame(c_ref)), 2L)
  c_pw <- so_avg_comparisons(m_logit, df, "grp", shift = "pairwise")
  expect_identical(nrow(as.data.frame(c_pw)), 3L)
  c_seq <- so_avg_comparisons(m_logit, df, "grp", shift = "sequential")
  expect_identical(nrow(as.data.frame(c_seq)), 2L)
  c_lvl <- so_avg_comparisons(m_logit, df, "grp", shift = c("trt_a", "trt_b"))
  expect_identical(nrow(as.data.frame(c_lvl)), 1L)

  # Numeric shifts: sd, iqr, minmax, explicit numeric pair
  for (sh in list("unit", "sd", "iqr", "minmax", 0.25, c(1.0, 3.0), list(1.0, 3.0))) {
    res <- so_avg_comparisons(m_logit, df, "x1", shift = sh)
    expect_identical(nrow(as.data.frame(res)), 1L)
    expect_true(is.finite(res$estimates))
  }

  # Custom Dual expression contrast matches built-in lift = (p1 - p0) / p0
  c_lift <- so_comparisons(m_logit, nd, "x1", shift = 0.5, contrast = "lift")
  c_custom <- so_comparisons(m_logit, nd, "x1", shift = 0.5, contrast = "custom: (p1 - p0) / p0")
  expect_equal(unname(c_custom$estimates), unname(c_lift$estimates), tolerance = 1e-12)
  expect_equal(unname(c_custom$std_errors), unname(c_lift$std_errors), tolerance = 1e-12)

  # Custom Dual expression with scientific notation + logical shift pair on boolean predictor
  c_sci <- so_avg_comparisons(m_logit, nd, "x1", shift = 0.5, contrast = "(p1 + 1e-4) / (p0 + 1e-4)")
  expect_true(is.finite(c_sci$estimates) && c_sci$std_errors > 0)
  m_bool <- so_ols(y ~ x1 + flag, data = df, vcov = "HC1")
  c_bool <- so_avg_comparisons(m_bool, df, "flag", shift = c(FALSE, TRUE))
  expect_equal(unname(c_bool$estimates), unname(coef(m_bool)["flag"]), tolerance = 1e-12)
})

test_that("Wave A2b so_hypotheses (linear, nonlinear, joint Wald, TOST, chained PostResult)", {
  df <- make_a2b_fixture(120L)
  m_ols <- so_ols(y ~ x1 + x2 + grp, data = df, vcov = "HC1")

  # Linear + nonlinear full-rank constraints with Student-t / F joint Wald test and TOST
  h <- so_hypotheses(
    m_ols,
    c("x1 = 1.8", "exp(x2) = 0.5", "b4 - b5 = 0"),
    dist = "student_t",
    equivalence = c(-0.5, 0.5)
  )
  expect_s3_class(h, "so_hypothesis_result")
  expect_identical(nrow(as.data.frame(h)), 3L)
  expect_true(h$joint$is_f_test)
  expect_true(is.finite(h$joint$statistic) && h$joint$statistic >= 0)
  expect_equal(dim(vcov(h)), c(3L, 3L))
  expect_equal(dim(confint(h)), c(3L, 2L))
  expect_equal(nrow(h$jacobian), 3L)
  expect_true(all(c("tost_low", "tost_high", "tost_p_equiv") %in% names(as.data.frame(h))))
  expect_true(is.data.frame(so_tidy(h)))
  expect_s3_class(summary(h), "so_summary")
  expect_output(print(h), "HypothesisResult")
  expect_equal(so$post$hypotheses(m_ols, "x1 = 1.8")$estimates, so_hypotheses(m_ols, "x1 = 1.8")$estimates, tolerance = 1e-14)

  # Chained hypothesis test on grouped so_avg_predictions PostResult
  ap_by <- so_avg_predictions(m_ols, df, by = "grp")
  expect_identical(nrow(as.data.frame(ap_by)), 3L)
  h_chain <- so_hypotheses(ap_by, c("b2 - b1 = 0", "b3 - b1 = 0"))
  expect_s3_class(h_chain, "so_hypothesis_result")
  expect_identical(nrow(as.data.frame(h_chain)), 2L)
  expect_equal(
    unname(h_chain$estimates[1L]),
    unname(ap_by$estimates[2L] - ap_by$estimates[1L]),
    tolerance = 1e-12
  )
  V_ap <- vcov(ap_by)
  se_diff_expected <- sqrt(V_ap[2L, 2L] + V_ap[1L, 1L] - 2 * V_ap[2L, 1L])
  expect_equal(unname(h_chain$std_errors[1L]), se_diff_expected, tolerance = 1e-12)
})

test_that("Wave A2b so_datagrid (mean_or_mode, balanced, counterfactual) + ADR-005 weights & missingness", {
  df <- make_a2b_fixture(90L)
  m_ols <- so_ols(y ~ x1 + x2 + grp, data = df, vcov = "HC1")

  # mean_or_mode
  g_mm <- so_datagrid(df, overrides = list(x1 = c(1.0, 2.0, 3.0)), model = m_ols, mode = "mean_or_mode")
  expect_true(is.data.frame(g_mm))
  expect_identical(nrow(g_mm), 3L)
  expect_equal(g_mm$x1, c(1.0, 2.0, 3.0))
  expect_equal(g_mm$x2, rep(mean(df$x2), 3L), tolerance = 1e-12)
  expect_true(is.factor(g_mm$grp))
  p_grid <- so_predictions(m_ols, g_mm)
  expect_identical(nrow(as.data.frame(p_grid)), 3L)

  # balanced
  g_bal <- so_datagrid(df, overrides = list(x1 = c(1.0, 2.0)), model = m_ols, mode = "balanced")
  expect_identical(nrow(g_bal), 6L) # 2 x1 values * 3 grp levels

  # counterfactual with return_weights = TRUE
  g_cf <- so_datagrid(
    df[1:10, ],
    overrides = list(grp = c("ctrl", "trt_a")),
    model = m_ols,
    mode = "counterfactual",
    weights = df$w_samp[1:10],
    weight_type = "sampling",
    return_weights = TRUE
  )
  expect_true(is.list(g_cf))
  expect_true(is.data.frame(g_cf$data))
  expect_identical(nrow(g_cf$data), 20L)
  expect_identical(length(g_cf$weights), 20L)
  expect_identical(g_cf$weight_kind, "sampling")
  expect_identical(g_cf$mode, "counterfactual")

  # Standalone datagrid without model + categorical_columns
  df_int <- data.frame(a = c(1.0, 2.0, 3.0, 4.0), k = c(1L, 1L, 1L, 2L), b = c(TRUE, TRUE, FALSE, TRUE))
  g_no_model <- so$post$datagrid(df_int, overrides = list(a = c(0.0, 5.0)), categorical_columns = "k")
  expect_identical(nrow(g_no_model), 2L)
  expect_identical(g_no_model$k, c(1L, 1L))
  expect_identical(g_no_model$b, c(TRUE, TRUE))

  # ADR-005 weights in avg_predictions (analytic, frequency, sampling)
  ap_unif <- so_avg_predictions(m_ols, df)
  ap_ana <- so_avg_predictions(m_ols, df, weights = df$w_ana, weight_type = "analytic")
  ap_freq <- so_avg_predictions(m_ols, df, weights = df$w_freq, weight_type = "frequency")
  ap_samp <- so_avg_predictions(m_ols, df, weights = df$w_samp, weight_type = "sampling")
  expect_identical(ap_unif$weight_kind, "uniform")
  expect_identical(ap_ana$weight_kind, "analytic")
  expect_identical(ap_freq$weight_kind, "frequency")
  expect_identical(ap_samp$weight_kind, "sampling")
  expect_equal(unname(ap_ana$estimates), weighted.mean(fitted(m_ols), df$w_ana), tolerance = 1e-11)
  expect_equal(unname(ap_freq$estimates), weighted.mean(fitted(m_ols), df$w_freq), tolerance = 1e-11)

  # Missingness: raise vs omit vs propagate refusal
  df_na <- df[1:20, ]
  df_na$x1[3L] <- NA_real_
  expect_error(so_avg_predictions(m_ols, df_na, missing = "raise"))
  ap_omit <- so_avg_predictions(m_ols, df_na, missing = "omit")
  expect_identical(ap_omit$n_obs, 19L)
  expect_error(so_avg_predictions(m_ols, df_na, missing = "propagate"))

  # NA only in unused response column still works under default missing = "raise"
  df_na_y <- df[1:20, ]
  df_na_y$y[1L] <- NA_real_
  ap_ok <- so_avg_predictions(m_ols, df_na_y, missing = "raise")
  expect_identical(ap_ok$n_obs, 20L)
})

test_that("Wave A2b negative/refusal cases and strict R FFI hygiene guards", {
  df <- make_a2b_fixture(80L)
  nd <- df[1:10, ]
  m_ols <- so_ols(y ~ x1 + x2 + grp, data = df, vcov = "HC1")
  m_fe <- so_feols(y ~ x1 + x2 | fe, data = df, vcov = "HC1")
  m_glm <- so_glm(y_bin ~ x1 + x2, data = df, family = "binomial")

  # Domain/statistical refusals
  expect_error(so_predictions(m_fe, nd, scale = "response"))
  expect_error(so_slopes(m_ols, nd, "grp"))
  expect_error(so_avg_slopes(m_ols, nd, "grp"))
  expect_error(so_hypotheses(m_ols, "x1 - x1 = 0"))
  expect_error(so_hypotheses(m_ols, c("x1 = 0", "2 * x1 = 0")))
  expect_error(so_hypotheses(m_ols, "sign(x1) = 0"))
  expect_error(so_hypotheses(m_ols, "nonexistent = 0"))
  expect_error(so_hypotheses(m_ols, "b0 = 0"))
  expect_error(so_predictions(m_glm, nd, vcov = "HC1"))
  expect_error(so_predictions(so_avg_predictions(m_ols, nd), nd))

  # Strict R FFI Hygiene: NA_logical_, logical-as-numeric, fractional ints, +/-Inf, ragged lists
  expect_error(so_predictions(m_ols, nd, compute_vcov = NA))
  expect_error(so_datagrid(nd, return_weights = NA))
  expect_error(so_predictions(m_ols, nd, vcov = "HAC", lags = 1.5))
  expect_error(so_predictions(m_ols, nd, vcov = "HC1", small_sample_correction = NA))
  expect_error(so_predictions(m_ols, nd, conf_level = NA_real_))
  expect_error(so_predictions(m_ols, nd, conf_level = Inf))
  expect_error(so_predictions(m_ols, nd, conf_level = TRUE))
  expect_error(so_predictions(m_ols, nd, null_value = NaN))
  expect_error(so_predictions(m_ols, nd, dist = "student_t", df = Inf))
  expect_error(so_predictions(m_ols, nd, dist = "normal", df = 10))
  expect_error(so_predictions(m_ols, nd, equivalence = c(-Inf, 1.0)))
  expect_error(so_predictions(m_ols, nd, equivalence = c(1.0, 1.0)))
  expect_error(so_predictions(m_ols, nd, equivalence = c(0.0)))
  expect_error(so_comparisons(m_ols, nd, "x1", shift = TRUE))
  expect_error(so_comparisons(m_ols, nd, "x1", shift = Inf))
  expect_error(so_comparisons(m_ols, nd, "x1", shift = NA_real_))
  expect_error(so_comparisons(m_ols, nd, "x1", contrast = "not_a_contrast"))
  expect_error(so_avg_predictions(m_ols, nd, by = c("grp", NA_character_)))
  expect_error(so_hypotheses(m_ols, c("x1 = 0", NA_character_)))
  expect_error(so_hypotheses(m_ols, character(0)))

  # Inf in data, weights, or offset must ALWAYS error even under missing = "omit"
  df_inf <- nd
  df_inf$x1[2L] <- Inf
  expect_error(so_avg_predictions(m_ols, df_inf, missing = "omit"))
  w_inf <- rep(1.0, nrow(nd))
  w_inf[1L] <- -Inf
  expect_error(so_avg_predictions(m_ols, nd, weights = w_inf, missing = "omit"))

  # Ragged list must error cleanly
  ragged <- list(x1 = c(1.0, 2.0, 3.0), x2 = c(1.0, 2.0), grp = c("ctrl", "trt_a"))
  expect_error(so_predictions(m_ols, ragged))
  expect_error(so_datagrid(ragged))

  # confint() accepts matching level and errors cleanly on mismatched level
  p <- so_avg_predictions(m_ols, nd, conf_level = 0.95)
  expect_equal(dim(confint(p, level = 0.95)), c(1L, 2L))
  expect_error(confint(p, level = 0.90))
  h <- so_hypotheses(m_ols, "x1 = 0", conf_level = 0.95)
  expect_equal(dim(confint(h, level = 0.95)), c(1L, 2L))
  expect_error(confint(h, level = 0.90))
})

test_that("Wave A2b Phase C regressions S1-S4 + M1 (Bool/I64 NA hygiene, strict dots/VCOV, broom tidy, list shifts)", {
  df <- make_a2b_fixture(100L)
  df$k_int <- as.integer(rep(c(1L, 2L, 3L), length.out = nrow(df)))

  # S1(1a-1b): Logical & integer columns with NA under missing = "omit" keep Bool / I64 types
  m_bin <- so_glm(y_bin ~ flag + x1, data = df, family = "binomial")
  nd_lgl <- data.frame(flag = c(FALSE, TRUE, NA, FALSE), x1 = c(0.5, 0.5, 0.5, 1.0))
  nd_clean <- nd_lgl[c(1L, 2L, 4L), ]
  cmp_omit <- so_comparisons(m_bin, nd_lgl, variable = "flag", missing = "omit")
  cmp_clean <- so_comparisons(m_bin, nd_clean, variable = "flag")
  expect_equal(unname(cmp_omit$estimates), unname(cmp_clean$estimates), tolerance = 1e-13)
  expect_equal(unname(cmp_omit$std_errors), unname(cmp_clean$std_errors), tolerance = 1e-13)
  expect_identical(as.data.frame(cmp_omit)$row_id, c(1L, 2L, 4L))
  expect_true(all(grepl("\\[(0|1|3)\\]$", cmp_omit$row_names)))

  cmp_explicit <- so_comparisons(m_bin, nd_lgl, variable = "flag", shift = c(FALSE, TRUE), missing = "omit")
  expect_equal(unname(cmp_explicit$estimates), unname(cmp_clean$estimates), tolerance = 1e-13)

  ap_by_lgl <- so_avg_predictions(m_bin, nd_lgl, by = "flag", missing = "omit")
  expect_identical(sort(as.data.frame(ap_by_lgl)$flag), c("false", "true"))

  # S1(1b): Integer categorical C(k_int) with NA_integer_ under missing = "omit"
  m_cat_int <- so_ols(y ~ C(k_int) + x1, data = df, vcov = "HC1")
  nd_k <- data.frame(k_int = c(1L, 2L, NA_integer_, 3L), x1 = c(1.0, 1.5, 2.0, 2.5))
  cmp_k <- so_avg_comparisons(m_cat_int, nd_k, variable = "k_int", missing = "omit")
  expect_identical(nrow(as.data.frame(cmp_k)), 2L)
  expect_true(all(is.finite(cmp_k$estimates)))

  # S1(1c): so_datagrid preserves Bool & integer categorical_columns modes + kept_rows under omit
  dg_df <- data.frame(
    x = c(1.0, 2.0, 3.0, 4.0),
    b = c(TRUE, TRUE, NA, FALSE),
    k = c(1L, 1L, NA_integer_, 2L)
  )
  dg_mm <- so_datagrid(
    dg_df,
    overrides = list(x = c(0.0, 5.0)),
    categorical_columns = "k",
    missing = "omit",
    return_weights = TRUE
  )
  expect_true(is.logical(dg_mm$data$b))
  expect_identical(dg_mm$data$b, c(TRUE, TRUE))
  expect_identical(dg_mm$data$k, c(1L, 1L))
  expect_identical(dg_mm$kept_rows, c(1L, 2L, 4L))
  dg_ov <- so_datagrid(
    dg_df,
    overrides = list(b = c(FALSE, TRUE), k = c(1L, 2L)),
    categorical_columns = "k",
    missing = "omit"
  )
  expect_identical(nrow(dg_ov), 4L)
  expect_true(is.logical(dg_ov$b))

  # S2: Strict `...` validation + full OLS VCOV forwarding (hac_kernel, clip_psd, time_ids)
  m_ols <- so_ols(y ~ x1 + x2 + grp, data = df, vcov = "HC1")
  nd <- df[1:10, ]
  expect_error(so_predictions(m_ols, nd, type = "link"))
  expect_error(so_predictions(m_ols, nd, conf.level = 0.99))
  expect_error(so_predictions(m_ols, nd, by = "grp"))
  expect_error(so_predictions(m_ols, nd, cluster = df$fe))
  expect_error(so_predictions(m_ols, nd, "unnamed_extra"))

  p_bart <- so_avg_predictions(m_ols, nd, vcov = "HAC", hac_kernel = "bartlett", lags = 2L)
  p_parz <- so_avg_predictions(m_ols, nd, vcov = "HAC", hac_kernel = "parzen", lags = 2L)
  expect_equal(p_parz$estimates, p_bart$estimates, tolerance = 1e-14)
  expect_false(isTRUE(all.equal(p_parz$std_errors, p_bart$std_errors)))
  p_dk <- so_avg_predictions(m_ols, nd, vcov = "DriscollKraay", time_ids = df$fe, lags = 1L)
  expect_true(is.finite(p_dk$std_errors) && p_dk$std_errors > 0)

  # S3: Broom-standard so_tidy() column names, conf.int, conf.level validation
  p95 <- so_avg_predictions(m_ols, nd, conf_level = 0.95)
  tp_ci <- so_tidy(p95, conf.int = TRUE, conf.level = 0.95)
  expect_true(all(c("estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high") %in% names(tp_ci)))
  tp_noci <- so_tidy(p95, conf.int = FALSE)
  expect_false("conf.low" %in% names(tp_noci))
  expect_false("conf.high" %in% names(tp_noci))
  expect_error(so_tidy(p95, conf.int = TRUE, conf.level = 0.99))
  expect_error(so_tidy(p95, conf.int = NA))

  h95 <- so_hypotheses(m_ols, "x1 = 0", conf_level = 0.95)
  th_ci <- so_tidy(h95, conf.int = TRUE, conf.level = 0.95)
  expect_true(all(c("term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high") %in% names(th_ci)))
  th_noci <- so_tidy(h95, conf.int = FALSE)
  expect_false("conf.low" %in% names(th_noci))
  expect_error(so_tidy(h95, conf.int = TRUE, conf.level = 0.99))

  # S4: 2-element list shifts with logicals & factors
  c_lgl_list <- so_comparisons(m_bin, nd_clean, variable = "flag", shift = list(FALSE, TRUE))
  expect_equal(unname(c_lgl_list$estimates), unname(cmp_clean$estimates), tolerance = 1e-13)
  lv <- levels(df$grp)
  c_fac_list <- so_avg_comparisons(
    m_ols,
    df,
    variable = "grp",
    shift = list(factor("ctrl", levels = lv), factor("trt_a", levels = lv))
  )
  c_chr_pair <- so_avg_comparisons(m_ols, df, variable = "grp", shift = c("ctrl", "trt_a"))
  expect_equal(unname(c_fac_list$estimates), unname(c_chr_pair$estimates), tolerance = 1e-13)

  # M1: Mixed-case "Custom:" prefix
  c_mixed <- so_comparisons(m_bin, nd_clean, variable = "x1", shift = 0.5, contrast = "Custom: (p1 - p0) / p0")
  c_lift <- so_comparisons(m_bin, nd_clean, variable = "x1", shift = 0.5, contrast = "lift")
  expect_equal(unname(c_mixed$estimates), unname(c_lift$estimates), tolerance = 1e-12)
})
