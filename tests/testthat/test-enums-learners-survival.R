test_that("IV Fuller/JIVE/UJIVE and PanelVcovSpec MultiWayCluster/DriscollKraay work cleanly", {
  set.seed(701)
  n_u <- 30L
  n_t <- 8L
  n <- n_u * n_t
  unit <- rep(seq_len(n_u), each = n_t)
  time <- rep(seq_len(n_t), times = n_u)

  z1 <- rnorm(n)
  z2 <- rnorm(n)
  z3 <- rnorm(n)
  x_ctrl <- rnorm(n)
  u <- rnorm(n, sd = 0.4)
  d <- 0.7 * z1 + 0.5 * z2 + 0.4 * z3 + 0.3 * x_ctrl + 0.5 * u + rnorm(n, sd = 0.4)
  y <- 1.0 + 2.5 * d - 0.6 * x_ctrl + u

  X_exog <- cbind("(Intercept)" = 1, x_ctrl = x_ctrl)
  X_endog <- cbind(d = d)
  Z_excl <- cbind(z1 = z1, z2 = z2, z3 = z3)

  # All new IvEstimator modes: fuller, jive, ujive
  fit_2sls <- so_iv_2sls(y, X_endog, Z_excl, x_exog = X_exog, estimator = "2sls", vcov = "OLS")
  fit_fuller1 <- so_iv_2sls(
    y, X_endog, Z_excl,
    x_exog = X_exog,
    estimator = "fuller",
    fuller_alpha = 1.0,
    vcov = "OLS"
  )
  fit_fuller4 <- so_iv_2sls(
    y, X_endog, Z_excl,
    x_exog = X_exog,
    estimator = "fuller",
    fuller_alpha = 4.0,
    vcov = "OLS"
  )
  fit_jive <- so_iv_2sls(y, X_endog, Z_excl, x_exog = X_exog, estimator = "jive", vcov = "OLS")
  fit_ujive <- so_iv_2sls(y, X_endog, Z_excl, x_exog = X_exog, estimator = "ujive", vcov = "OLS")

  expect_equal(unname(coef(fit_fuller1)["d"]), 2.5, tolerance = 0.25)
  expect_equal(unname(coef(fit_fuller4)["d"]), 2.5, tolerance = 0.25)
  expect_equal(unname(coef(fit_jive)["d"]), 2.5, tolerance = 0.25)
  expect_equal(unname(coef(fit_ujive)["d"]), 2.5, tolerance = 0.25)
  expect_true(is.finite(fit_fuller1$kappa))
  expect_false(isTRUE(all.equal(coef(fit_fuller1)["d"], coef(fit_fuller4)["d"], tolerance = 1e-12)))

  # MultiWayCluster & DriscollKraay covariance in so_iv_2sls
  fit_mw <- so_iv_2sls(
    y, X_endog, Z_excl,
    x_exog = X_exog,
    estimator = "2sls",
    vcov = "MultiWayCluster",
    cluster = list(unit, time)
  )
  expect_equal(unname(coef(fit_mw)), unname(coef(fit_2sls)), tolerance = 1e-12)
  expect_true(all(diag(vcov(fit_mw)) > 0))

  fit_dk <- so_iv_2sls(
    y, X_endog, Z_excl,
    x_exog = X_exog,
    estimator = "2sls",
    vcov = "DriscollKraay",
    time_ids = time,
    lags = 2L
  )
  expect_equal(unname(coef(fit_dk)), unname(coef(fit_2sls)), tolerance = 1e-12)
  expect_true(all(diag(vcov(fit_dk)) > 0))

  # Row-permutation invariance of Driscoll-Kraay time ordering
  perm <- sample.int(n)
  fit_dk_perm <- so_iv_2sls(
    y[perm],
    X_endog[perm, , drop = FALSE],
    Z_excl[perm, , drop = FALSE],
    x_exog = X_exog[perm, , drop = FALSE],
    estimator = "2sls",
    vcov = "DriscollKraay",
    time_ids = time[perm],
    lags = 2L
  )
  expect_equal(unname(vcov(fit_dk_perm)), unname(vcov(fit_dk)), tolerance = 1e-10)

  # MultiWayCluster & DriscollKraay covariance in so_did_twfe
  treat <- as.numeric(unit <= 15L & time >= 5L)
  y_did <- rep(rnorm(n_u), each = n_t) + 0.3 * time + 1.8 * treat + rnorm(n, sd = 0.25)
  did_mw <- so_did_twfe(y_did, treat, unit, time, vcov = "MultiWayCluster")
  did_dk <- so_did_twfe(y_did, treat, unit, time, vcov = "DriscollKraay", lags = 2L)
  expect_equal(unname(coef(did_mw)["treat"]), unname(coef(did_dk)["treat"]), tolerance = 1e-12)
  expect_gt(vcov(did_mw)["treat", "treat"], 0)
  expect_gt(vcov(did_dk)["treat", "treat"], 0)
})

test_that("SEM estimators (ML/GLS/ULS/DWLS) and SE strategies (expected/observed/robust) work", {
  set.seed(702)
  n <- 250L
  f_lat <- rnorm(n)
  X_sem <- cbind(
    x1 = 0.90 * f_lat + rnorm(n, sd = 0.4),
    x2 = 0.85 * f_lat + rnorm(n, sd = 0.4),
    x3 = 0.80 * f_lat + rnorm(n, sd = 0.4),
    x4 = 0.75 * f_lat + rnorm(n, sd = 0.4)
  )
  syntax <- "F =~ x1 + x2 + x3 + x4"

  for (est in c("ml", "gls", "uls", "dwls")) {
    fit <- so_sem(syntax, X_sem, estimator = est, se = "expected")
    expect_s3_class(fit, "so_sem")
    expect_equal(fit$estimator, est)
    expect_true(fit$converged)
    expect_gt(fit$cfi, 0.95)
    expect_true("std.all" %in% names(fit$params))
  }

  sem_exp <- so_sem(syntax, X_sem, estimator = "ml", se = "expected")
  sem_obs <- so_sem(syntax, X_sem, estimator = "ml", se = "observed")
  sem_rob <- so_sem(syntax, X_sem, estimator = "ml", se = "robust")

  expect_equal(sem_exp$params$estimate, sem_obs$params$estimate, tolerance = 1e-8)
  expect_equal(sem_exp$params$estimate, sem_rob$params$estimate, tolerance = 1e-8)
  expect_true(all(is.finite(sem_obs$params$std.error)))
  expect_true(all(is.finite(sem_rob$params$std.error)))
  expect_true(is.numeric(sem_rob$sb_chi2) && is.finite(sem_rob$sb_chi2))
  expect_true(is.numeric(sem_rob$sb_scaling_factor) && sem_rob$sb_scaling_factor > 0)
})

test_that("Survival enum modes & all 6 Tier-A survival additions match CRAN survival oracles", {
  skip_if_not_installed("survival")

  aml <- survival::aml
  ov <- survival::ovarian

  # 1. Kaplan-Meier life_table()
  km <- so_kaplan_meier(aml$time, aml$status)
  lt <- so_km_life_table(km)
  expect_true(is.data.frame(lt))
  expect_equal(lt$time, km$time, tolerance = 1e-12)
  expect_equal(lt$surv, km$surv, tolerance = 1e-12)
  expect_equal(lt$n.risk, km$n.risk, tolerance = 1e-12)

  # 2. Fleming-Harrington tie-adjusted cumulative hazard & survival vs survival::survfit(stype=2, ctype=2)
  fh_so <- so_fleming_harrington(aml$time, aml$status, level = 0.95)
  fh_ref <- survival::survfit(survival::Surv(time, status) ~ 1, data = aml, stype = 2, ctype = 2)
  expect_s3_class(fh_so, "so_fh")
  expect_s3_class(fh_so, "so_survival")
  expect_output(print(fh_so), "Fleming-Harrington")
  expect_equal(fh_so$time, fh_ref$time, tolerance = 1e-12)
  expect_equal(fh_so$cumhaz, fh_ref$cumhaz, tolerance = 1e-11)
  expect_equal(fh_so$surv, fh_ref$surv, tolerance = 1e-11)
  expect_equal(
    predict(fh_so, c(0, 9, 25), type = "survival"),
    c(1.0, fh_ref$surv[fh_ref$time == 9], fh_ref$surv[fh_ref$time == 23]),
    tolerance = 1e-11
  )
  expect_true(is.data.frame(summary(fh_so)))

  # 3. LogRankWeight::FlemingHarrington parity vs survival::survdiff(rho = 1)
  lr_fh0 <- so_logrank_test(aml$time, aml$status, aml$x, weight = "fleming_harrington", rho = 0.0, gamma = 0.0)
  lr_std <- so_logrank_test(aml$time, aml$status, aml$x, weight = "logrank")
  expect_equal(lr_fh0$statistic, lr_std$statistic, tolerance = 1e-12)

  lr_fh1 <- so_logrank_test(aml$time, aml$status, aml$x, weight = "fleming_harrington", rho = 1.0, gamma = 0.0)
  lr_ref1 <- survival::survdiff(survival::Surv(time, status) ~ x, data = aml, rho = 1)
  expect_equal(lr_fh1$statistic, unname(lr_ref1$chisq), tolerance = 1e-9)

  # 4. Tarone logrank_trend_test across 3 ordered groups
  set.seed(703)
  t_tr <- c(rexp(40, rate = 0.2), rexp(40, rate = 0.5), rexp(40, rate = 1.2))
  e_tr <- rep(1L, 120L)
  g_tr <- rep(c(1L, 2L, 3L), each = 40L)
  tr_res <- so_logrank_trend_test(t_tr, e_tr, g_tr)
  expect_s3_class(tr_res, "so_logrank_trend")
  expect_s3_class(tr_res, "so_htest")
  expect_equal(tr_res$parameter, 1.0)
  expect_lt(tr_res$p.value, 1e-4)

  # Reversing scores preserves chi2 statistic and flips trend z-score sign
  tr_rev <- so_logrank_trend_test(t_tr, e_tr, g_tr, scores = c(3, 2, 1))
  expect_equal(tr_rev$statistic, tr_res$statistic, tolerance = 1e-11)
  expect_equal(tr_rev$estimate, -tr_res$estimate, tolerance = 1e-11)

  # Fleming-Harrington weighted trend test
  tr_fh <- so_logrank_trend_test(
    t_tr, e_tr, g_tr,
    weight = "fleming_harrington",
    rho = 0.5,
    gamma = 0.5
  )
  expect_true(is.finite(tr_fh$statistic) && tr_fh$p.value < 0.01)

  # 5. AftFamily::PiecewiseExponential (matrix & formula mode)
  X_ov <- as.matrix(ov[, c("age", "rx")])
  pwe <- so_aft(
    X_ov, ov$futime, ov$fustat,
    family = "piecewise_exponential",
    knots = c(300, 600)
  )
  expect_s3_class(pwe, "so_aft")
  expect_s3_class(pwe, "so_fit")
  expect_equal(length(coef(pwe)), 5L) # 3 interval log-hazards + 2 slopes
  pwe_surv <- predict(pwe, newdata = X_ov[1:4, , drop = FALSE], type = "survival", times = c(100, 400, 800))
  expect_equal(dim(pwe_surv), c(4L, 3L))
  expect_true(all(pwe_surv >= 0 & pwe_surv <= 1))
  expect_true(all(pwe_surv[, 1L] >= pwe_surv[, 2L] & pwe_surv[, 2L] >= pwe_surv[, 3L]))

  pwe_form <- so_aft(
    Surv(futime, fustat) ~ age + rx,
    ov,
    family = "piecewise_exponential",
    knots = c(300, 600)
  )
  expect_equal(unname(coef(pwe_form)), unname(coef(pwe)), tolerance = 1e-6)

  # 6. Royston-Parmar flexible parametric spline models (hazard / odds / normal)
  for (sc in c("hazard", "odds", "normal")) {
    rp <- so_royston_parmar(X_ov, ov$futime, ov$fustat, df = 2L, scale = sc)
    expect_s3_class(rp, "so_royston_parmar")
    expect_output(print(rp), "Royston-Parmar")
    expect_equal(nobs(rp), nrow(ov))
    expect_equal(length(coef(rp)), 1L + 2L + 2L)
    expect_equal(dim(vcov(rp)), c(5L, 5L))
    expect_equal(dim(confint(rp)), c(5L, 2L))
    expect_true(is.finite(as.numeric(logLik(rp))))
    expect_s3_class(summary(rp), "so_summary")

    t_grid <- c(100, 300, 600)
    s_mat <- predict(rp, newdata = X_ov[1:4, , drop = FALSE], times = t_grid, type = "survival")
    h_mat <- predict(rp, newdata = X_ov[1:4, , drop = FALSE], times = t_grid, type = "hazard")
    expect_equal(dim(s_mat), c(4L, 3L))
    expect_equal(dim(h_mat), c(4L, 3L))
    expect_true(all(s_mat >= 0 & s_mat <= 1))
    expect_true(all(s_mat[, 1L] >= s_mat[, 2L] & s_mat[, 2L] >= s_mat[, 3L]))
    expect_true(all(h_mat >= 0))
  }

  # df = 1 on hazard scale nests Weibull PH -> identical log-likelihood to Weibull survreg
  rp1 <- so_royston_parmar(X_ov, ov$futime, ov$fustat, df = 1L, scale = "hazard")
  weib_ref <- survival::survreg(survival::Surv(futime, fustat) ~ age + rx, data = ov, dist = "weibull")
  expect_equal(as.numeric(logLik(rp1)), as.numeric(logLik(weib_ref)), tolerance = 1e-4)

  # Covariate-free Royston-Parmar baseline curve (x = NULL)
  rp0 <- so_royston_parmar(NULL, ov$futime, ov$fustat, df = 2L, scale = "hazard")
  s0 <- predict(rp0, times = c(100, 400, 700), type = "survival")
  expect_equal(dim(s0), c(1L, 3L))
  expect_true(all(s0 >= 0 & s0 <= 1))

  # 7. IPCW Brier Score, Integrated Brier Score, and Time-Dependent AUC
  cox_so <- so_cox_ph_fit(X_ov, ov$futime, ov$fustat)
  eval_times <- c(200, 400, 600)
  surv_mat <- predict(cox_so, newdata = X_ov, type = "survival", times = eval_times)
  lp_risk <- predict(cox_so, newdata = X_ov, type = "lp")

  bs_vals <- vapply(
    seq_along(eval_times),
    function(k) {
      so_ipcw_brier_score(ov$futime, ov$fustat, ov$futime, ov$fustat, surv_mat[, k], eval_times[k])
    },
    numeric(1L)
  )
  expect_true(all(bs_vals >= 0 & bs_vals <= 1))

  ibs <- so_integrated_brier_score(ov$futime, ov$fustat, ov$futime, ov$fustat, surv_mat, eval_times)
  # Exact trapezoidal identity vs per-horizon IPCW Brier scores
  trap_ref <- (0.5 * (eval_times[2L] - eval_times[1L]) * (bs_vals[1L] + bs_vals[2L]) +
    0.5 * (eval_times[3L] - eval_times[2L]) * (bs_vals[2L] + bs_vals[3L])) /
    (eval_times[3L] - eval_times[1L])
  expect_equal(ibs, trap_ref, tolerance = 1e-12)

  # Exact uncensored IPCW Brier parity: mean((I(T > t) - S_hat)^2)
  t_unc <- c(1, 2, 3, 4, 5, 6)
  e_unc <- rep(1L, 6L)
  s_unc <- c(0.2, 0.4, 0.5, 0.7, 0.8, 0.9)
  bs_unc <- so_ipcw_brier_score(t_unc, e_unc, t_unc, e_unc, s_unc, time = 3.5)
  expect_equal(bs_unc, mean((as.numeric(t_unc > 3.5) - s_unc)^2), tolerance = 1e-12)

  auc_t <- so_time_dependent_auc(ov$futime, ov$fustat, ov$futime, ov$fustat, lp_risk, time = 450)
  expect_true(is.finite(auc_t) && auc_t > 0.6 && auc_t <= 1.0)

  # Exact uncensored AUC = 1.0 when risk scores perfectly separate early events from survivors
  auc_perf <- so_time_dependent_auc(t_unc, e_unc, t_unc, e_unc, risk_scores = c(6, 5, 4, 3, 2, 1), time = 3.5)
  expect_equal(auc_perf, 1.0, tolerance = 1e-12)
})

test_that("Learners enum modes (Entropy, Huber/Quantile) & all 7 Tier-A learners work accurately", {
  set.seed(704)
  n <- 240L
  X <- matrix(rnorm(n * 4L), nrow = n, ncol = 4L)
  y_lin <- 1.5 + 2.0 * X[, 1L] - 1.2 * X[, 2L] + 0.4 * X[, 3L] + rnorm(n, sd = 0.25)
  y_nonlin <- sin(1.5 * X[, 1L]) + 0.6 * X[, 2L]^2 - 0.8 * X[, 3L] + rnorm(n, sd = 0.2)
  y_bin <- as.integer(1.4 * X[, 1L] - 1.1 * X[, 2L] + 0.5 * X[, 3L] + rnorm(n, sd = 0.4) > 0)

  X_test <- matrix(rnorm(60L * 4L), nrow = 60L, ncol = 4L)
  y_lin_test <- 1.5 + 2.0 * X_test[, 1L] - 1.2 * X_test[, 2L] + 0.4 * X_test[, 3L]
  y_nonlin_test <- sin(1.5 * X_test[, 1L]) + 0.6 * X_test[, 2L]^2 - 0.8 * X_test[, 3L]

  # 1. TreeCriterion::Entropy in DecisionTreeClassifier & RandomForestClassifier
  dt_ent <- so_decision_tree_clf(X, y_bin, max_depth = 5L, seed = 7L, criterion = "entropy")
  rf_ent <- so_random_forest_clf(X, y_bin, n_trees = 40L, seed = 7L, criterion = "entropy")
  expect_gt(mean(predict(dt_ent, X, type = "class") == y_bin), 0.80)
  expect_gt(mean(predict(rf_ent, X, type = "class") == y_bin), 0.85)

  # 2. GbdtLoss::Huber & GbdtLoss::Quantile in HistGbdtRegressor
  y_out <- y_lin
  y_out[1:3] <- y_out[1:3] + 40.0
  gb_hub <- so_hist_gbdt_reg(
    X, y_out,
    n_estimators = 60L, learning_rate = 0.1, seed = 11L,
    loss = "huber", huber_delta = 1.0
  )
  expect_gt(cor(predict(gb_hub, X_test), y_lin_test), 0.85)

  gb_q25 <- so_hist_gbdt_reg(
    X, y_lin,
    n_estimators = 50L, learning_rate = 0.1, seed = 11L,
    loss = "quantile", quantile_tau = 0.25
  )
  gb_q75 <- so_hist_gbdt_reg(
    X, y_lin,
    n_estimators = 50L, learning_rate = 0.1, seed = 11L,
    loss = "quantile", quantile_tau = 0.75
  )
  expect_gt(mean(predict(gb_q75, X_test) - predict(gb_q25, X_test)), 0.1)

  # 3. GrfRegressionForest
  grf_reg1 <- so_grf_regression_forest(X, y_nonlin, n_trees = 100L, seed = 42L)
  grf_reg2 <- so_grf_regression_forest(X, y_nonlin, n_trees = 100L, seed = 42L)
  expect_s3_class(grf_reg1, "so_grf_regression_forest")
  expect_output(print(grf_reg1), "grf_regression_forest")
  expect_identical(predict(grf_reg1, X_test), predict(grf_reg2, X_test))
  expect_gt(cor(predict(grf_reg1, X_test), y_nonlin_test), 0.75)
  grf_se <- predict(grf_reg1, X_test[1:10, , drop = FALSE], se.fit = TRUE, level = 0.95)
  expect_true(is.data.frame(grf_se))
  expect_true(all(grf_se$std_error >= 0 & grf_se$conf_low <= grf_se$conf_high))
  expect_s3_class(summary(grf_reg1), "so_summary")

  # 4. GrfQuantileForest
  grf_q <- so_grf_quantile_forest(X, y_lin, split_quantiles = c(0.1, 0.5, 0.9), n_trees = 60L, seed = 42L)
  expect_s3_class(grf_q, "so_grf_quantile_forest")
  expect_output(print(grf_q), "grf_quantile_forest")
  q_mat <- predict(grf_q, X_test[1:15, , drop = FALSE], quantiles = c(0.1, 0.5, 0.9))
  expect_equal(dim(q_mat), c(15L, 3L))
  expect_true(all(q_mat[, 1L] <= q_mat[, 2L] + 1e-12 & q_mat[, 2L] <= q_mat[, 3L] + 1e-12))

  # 5. GrfIvForest (endogenous DGP with heterogeneous LATE: tau(x) = 1.0 + 2.0 * (x1 > 0))
  set.seed(705)
  n_iv <- 320L
  X_iv <- matrix(rnorm(n_iv * 3L), nrow = n_iv, ncol = 3L)
  Z_iv <- rbinom(n_iv, 1L, 0.5)
  U_iv <- rnorm(n_iv, sd = 0.5)
  W_iv <- 0.85 * Z_iv + 0.5 * U_iv + rnorm(n_iv, sd = 0.25)
  tau_iv <- 1.0 + 2.0 * as.numeric(X_iv[, 1L] > 0)
  Y_iv <- 0.5 * X_iv[, 2L] + tau_iv * W_iv + U_iv + rnorm(n_iv, sd = 0.2)

  grf_iv <- so_grf_iv_forest(X_iv, Y_iv, W_iv, Z_iv, n_trees = 60L, seed = 42L)
  expect_s3_class(grf_iv, "so_grf_iv_forest")
  expect_output(print(grf_iv), "grf_iv_forest")
  iv_pred <- predict(grf_iv, X_iv)
  expect_gt(mean(iv_pred[X_iv[, 1L] > 0]), mean(iv_pred[X_iv[, 1L] <= 0]) + 0.6)
  iv_se <- predict(grf_iv, X_iv[1:10, , drop = FALSE], se.fit = TRUE)
  expect_true(is.data.frame(iv_se) && all(iv_se$std_error >= 0))

  # 6. RidgeLearner (fixed lambda exact closed-form parity + GCV & LOOCV)
  lam_fix <- 2.5
  ridge_fix <- so_ridge_learner(X, y_lin, lambda = lam_fix, fit_intercept = TRUE)
  expect_s3_class(ridge_fix, "so_ridge_learner")
  expect_output(print(ridge_fix), "ridge_learner")
  Xc <- scale(X, center = TRUE, scale = FALSE)
  yc <- y_lin - mean(y_lin)
  beta_ref <- as.numeric(solve(crossprod(Xc) + diag(lam_fix, ncol(X)), crossprod(Xc, yc)))
  b0_ref <- mean(y_lin) - sum(colMeans(X) * beta_ref)
  rc <- coef(ridge_fix)
  expect_equal(rc$coefficients, beta_ref, tolerance = 1e-10)
  expect_equal(rc$intercept, b0_ref, tolerance = 1e-10)
  expect_equal(predict(ridge_fix, X_test), as.numeric(b0_ref + X_test %*% beta_ref), tolerance = 1e-10)

  ridge_gcv <- so_ridge_learner(X, y_lin, criterion = "gcv")
  ridge_loo <- so_ridge_learner(X, y_lin, criterion = "loocv")
  expect_gt(cor(predict(ridge_gcv, X_test), y_lin_test), 0.98)
  expect_gt(cor(predict(ridge_loo, X_test), y_lin_test), 0.98)
  expect_s3_class(summary(ridge_gcv), "so_summary")

  # 7. ElasticNetLearner (CV + 1se + fixed lambda + seed determinism)
  en1 <- so_elastic_net_learner(X, y_lin, alpha = 0.5, n_folds = 5L, seed = 42L)
  en2 <- so_elastic_net_learner(X, y_lin, alpha = 0.5, n_folds = 5L, seed = 42L)
  en_1se <- so_elastic_net_learner(X, y_lin, alpha = 1.0, n_folds = 5L, use_1se = TRUE, seed = 42L)
  expect_s3_class(en1, "so_elastic_net_learner")
  expect_output(print(en1), "elastic_net_learner")
  expect_identical(predict(en1, X_test), predict(en2, X_test))
  expect_gt(cor(predict(en1, X_test), y_lin_test), 0.98)
  expect_true(coef(en_1se)$converged)

  # 8. PenalizedLogitLearner (L2 & L1, CV & fixed lambda)
  pl_l2 <- so_penalized_logit_learner(X, y_bin, alpha = 0.0, n_folds = 5L, seed = 42L)
  pl_l1 <- so_penalized_logit_learner(X, y_bin, alpha = 1.0, lambda = 0.02, seed = 42L)
  expect_s3_class(pl_l2, "so_penalized_logit_learner")
  expect_output(print(pl_l2), "penalized_logit_learner")
  p_pl <- predict(pl_l2, X_test, type = "prob")
  expect_true(all(p_pl > 0 & p_pl < 1))
  expect_gt(mean(predict(pl_l2, X, type = "class") == y_bin), 0.85)
  expect_true(coef(pl_l1)$converged)

  # 9. SplineGamLearner (BSpline & NaturalSpline for both regression & classification)
  gam_bs <- so_spline_gam_reg(X[, 1:3], y_nonlin, basis_kind = "bspline", n_basis = 6L)
  gam_ns <- so_spline_gam_reg(X[, 1:3], y_nonlin, basis_kind = "natural", n_basis = 6L)
  expect_s3_class(gam_bs, "so_spline_gam_reg")
  expect_output(print(gam_bs), "spline_gam_reg")
  expect_gt(cor(predict(gam_bs, X_test[, 1:3]), y_nonlin_test), 0.90)
  expect_gt(cor(predict(gam_ns, X_test[, 1:3]), y_nonlin_test), 0.90)

  gam_c_bs <- so_spline_gam_clf(X[, 1:3], y_bin, basis_kind = "bspline", n_basis = 6L, seed = 42L)
  gam_c_ns <- so_spline_gam_clf(X[, 1:3], y_bin, basis_kind = "natural", n_basis = 6L, seed = 42L)
  expect_s3_class(gam_c_bs, "so_spline_gam_clf")
  expect_output(print(gam_c_bs), "spline_gam_clf")
  p_gbs <- predict(gam_c_bs, X_test[, 1:3], type = "prob")
  p_gns <- predict(gam_c_ns, X_test[, 1:3], type = "prob")
  expect_true(all(p_gbs > 0 & p_gbs < 1))
  expect_true(all(p_gns > 0 & p_gns < 1))
  expect_gt(mean(predict(gam_c_bs, X[, 1:3], type = "class") == y_bin), 0.85)
})
