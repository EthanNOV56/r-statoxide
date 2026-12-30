test_that("v0.9.0 Track 2 conformal prediction expansion works end-to-end", {
  set.seed(901)
  n_cal <- 40L
  n_test <- 12L
  cal_pred <- rnorm(n_cal, mean = 2.0, sd = 1.0)
  cal_y <- cal_pred + rnorm(n_cal, sd = 0.4)
  test_pred <- rnorm(n_test, mean = 2.0, sd = 1.0)
  test_y <- test_pred + rnorm(n_test, sd = 0.4)

  # CV+
  oof_resid <- abs(cal_y - cal_pred)
  fold_ids <- rep(0L:3L, each = 10L)
  fold_test_preds <- matrix(rep(test_pred, 4L), nrow = n_test, ncol = 4L) +
    matrix(rnorm(n_test * 4L, sd = 0.05), nrow = n_test, ncol = 4L)
  cvp <- so_cv_plus_intervals(oof_resid, fold_ids, fold_test_preds, alpha = 0.1)
  expect_length(cvp$lower, n_test)
  expect_length(cvp$upper, n_test)
  expect_true(all(cvp$lower <= cvp$upper))
  expect_gt(cvp$mean_width, 0)

  # Jackknife+-after-Bootstrap & EnbPI (rows = B bootstrap models, cols = observations)
  n_tr <- 24L
  B <- 15L
  y_tr <- rnorm(n_tr, mean = 1.0, sd = 1.0)
  in_bag <- matrix(0, nrow = B, ncol = n_tr)
  for (b in seq_len(B)) {
    idx <- sample.int(n_tr, n_tr, replace = TRUE)
    tab <- tabulate(idx, nbins = n_tr)
    in_bag[b, ] <- as.double(tab)
  }
  boot_tr <- matrix(rep(y_tr, each = B), nrow = B, ncol = n_tr) +
    matrix(rnorm(B * n_tr, sd = 0.25), nrow = B, ncol = n_tr)
  boot_te <- matrix(rep(test_pred, each = B), nrow = B, ncol = n_test) +
    matrix(rnorm(B * n_test, sd = 0.25), nrow = B, ncol = n_test)

  jab_mean <- so_jackknife_plus_after_bootstrap(y_tr, in_bag, boot_tr, boot_te, alpha = 0.1, aggregation = "mean")
  jab_med <- so_jackknife_plus_after_bootstrap(y_tr, in_bag, boot_tr, boot_te, alpha = 0.1, aggregation = "median")
  expect_true(all(jab_mean$lower <= jab_mean$upper))
  expect_true(all(jab_med$lower <= jab_med$upper))

  enbpi_static <- so_enbpi_intervals(y_tr, in_bag, boot_tr, boot_te, alpha = 0.1, aggregation = "mean", symmetric = TRUE)
  enbpi_online <- so_enbpi_intervals(
    y_tr, in_bag, boot_tr, boot_te,
    y_test = test_y, alpha = 0.1, aggregation = "median",
    symmetric = FALSE, window_size = 12L, stride = 2L
  )
  expect_length(enbpi_static$lower, n_test)
  expect_true(all(enbpi_online$lower <= enbpi_online$upper))

  # Mondrian conformal regression & weighted conformal regression
  cal_groups <- rep(0L:1L, each = n_cal / 2L)
  test_groups <- rep(0L:1L, each = n_test / 2L)
  mreg <- so_mondrian_conformal_regression(cal_y, cal_pred, cal_groups, test_pred, test_groups, alpha = 0.1)
  expect_length(mreg$lower, n_test)
  expect_true(all(mreg$lower <= mreg$upper))
  expect_equal(length(mreg$group_quantiles), 2L)

  wreg <- so_weighted_conformal_regression(
    cal_y, cal_pred, rep(1.0, n_cal), test_pred, rep(1.0, n_test), alpha = 0.1
  )
  expect_length(wreg$lower, n_test)
  expect_true(all(wreg$lower <= wreg$upper))

  # RAPS & Mondrian APS
  cal_probs <- matrix(c(
    0.85, 0.10, 0.05,
    0.10, 0.80, 0.10,
    0.05, 0.15, 0.80,
    0.70, 0.20, 0.10,
    0.15, 0.75, 0.10,
    0.10, 0.10, 0.80
  ), nrow = 6L, byrow = TRUE)
  cal_probs <- rbind(cal_probs, cal_probs, cal_probs, cal_probs)
  cal_labels <- rep(c(0L, 1L, 2L, 0L, 1L, 2L), 4L)
  test_probs <- matrix(c(
    0.80, 0.15, 0.05,
    0.20, 0.65, 0.15,
    0.10, 0.20, 0.70,
    0.35, 0.35, 0.30
  ), nrow = 4L, byrow = TRUE)

  raps <- so_raps_prediction_sets(
    cal_probs, cal_labels, test_probs,
    alpha = 0.15, lambda_reg = 0.02, k_reg = 1L,
    randomized = TRUE, disallow_zero_sets = TRUE, seed = 11L
  )
  expect_length(raps$sets, 4L)
  expect_true(all(vapply(raps$sets, length, integer(1L)) >= 1L))

  maps <- so_mondrian_aps(
    cal_probs, cal_labels, rep(0L:1L, each = 12L),
    test_probs, c(0L, 0L, 1L, 1L),
    alpha = 0.15, randomized = FALSE, allow_unseen_groups = TRUE
  )
  expect_length(maps$sets, 4L)
  expect_equal(length(maps$group_quantiles), 2L)

  # ACI & AgACI
  cal_scores <- abs(cal_y - cal_pred)
  aci <- so_aci_conformal(cal_scores, test_pred, test_y, alpha = 0.1, method = "aci", gamma = 0.02, window_size = 20L)
  expect_length(aci$lower, n_test)
  expect_length(aci$alpha_trajectory, n_test)
  expect_true(aci$empirical_miscoverage >= 0 && aci$empirical_miscoverage <= 1)

  ag <- so_ag_aci_conformal(cal_scores, test_pred, test_y, alpha = 0.1, gammas = c(0.005, 0.02, 0.05))
  expect_length(ag$lower, n_test)
  expect_length(ag$errors, n_test)

  # Conformal Predictive System (CPS)
  cps <- so_conformal_predictive_system(cal_y, cal_pred, test_pred)
  expect_s3_class(cps, "so_cps")
  expect_equal(cps$len, n_test)
  cb <- cps$cdf_bounds(1L, test_pred[1L])
  expect_true(cb$lower >= 0 && cb$lower <= cb$upper && cb$upper <= 1)
  expect_true(cps$cdf(1L, test_pred[1L], tau = 0.5) >= cb$lower - 1e-12)
  expect_true(cps$cdf_randomized(1L, test_pred[1L], seed = 7L) >= 0)
  q50 <- cps$quantile(1L, 0.5)
  expect_true(is.finite(q50))
  iv <- cps$interval(1L, alpha = 0.1)
  expect_lte(iv$lower, iv$upper)
  expect_output(print(cps), "Conformal Predictive System")

  # RCPS threshold
  n_rcps <- 80L
  lambdas <- seq(0.1, 1.0, by = 0.1)
  losses <- sapply(lambdas, function(lam) pmax(0, 1.0 - lam) * runif(n_rcps, 0.0, 0.3))
  rcps_hb <- so_rcps_threshold(losses, lambdas, alpha = 0.15, delta = 0.1, bound = "hoeffding_bentkus")
  rcps_wsr <- so_rcps_threshold(losses, lambdas, alpha = 0.15, delta = 0.1, bound = "waudby_smith_ramdas")
  expect_equal(rcps_hb$bound, "hoeffding_bentkus")
  expect_equal(rcps_wsr$bound, "waudby_smith_ramdas")
  expect_length(rcps_hb$empirical_risks, length(lambdas))
  expect_true(is.null(rcps_hb$lambda_hat) || is.numeric(rcps_hb$lambda_hat))
})

test_that("v0.9.0 Track 3 QMC generators, discrepancy, integration, and Sobol sensitivity work", {
  sob <- so_sobol_sequence(3L, scramble = "owen", seed = 42L)
  expect_s3_class(sob, "so_sobol_sequence")
  expect_equal(sob$dim(), 3L)
  expect_equal(sob$index(), 0L)
  pts <- sob$generate_pow2(5L)
  expect_equal(dim(pts), c(32L, 3L))
  expect_true(all(pts >= 0 & pts <= 1))
  expect_equal(sob$index(), 32L)
  sob$reset()
  expect_equal(sob$index(), 0L)
  sob$fast_forward(4L)
  expect_equal(sob$index(), 4L)
  expect_length(sob$next_point(), 3L)
  expect_output(print(sob), "SobolSequence")

  hal <- so_halton_sequence(2L, scramble = "faure", seed = 10L)
  expect_s3_class(hal, "so_halton_sequence")
  hpts <- hal$generate(16L)
  expect_equal(dim(hpts), c(16L, 2L))
  expect_true(all(hpts >= 0 & hpts <= 1))
  expect_output(print(hal), "HaltonSequence")

  lhs <- so_latin_hypercube(3L, mode = "maximin", iterations = 25L, seed = 7L)
  expect_s3_class(lhs, "so_latin_hypercube")
  lpts <- lhs$generate(20L)
  expect_equal(dim(lpts), c(20L, 3L))
  expect_output(print(lhs), "LatinHypercube")

  scaled <- so_qmc_scale(pts, c(-1, 0, 10), c(1, 2, 20))
  expect_equal(dim(scaled), c(32L, 3L))
  expect_true(all(scaled[, 1L] >= -1 & scaled[, 1L] <= 1))
  expect_true(all(scaled[, 3L] >= 10 & scaled[, 3L] <= 20))

  cd <- so_centered_discrepancy(pts)
  expect_true(is.finite(cd) && cd >= 0)

  # Integrate f(x, y) = x^2 + y over [0, 1] x [0, 2] -> exact = 2*(1/3) + 1*(2) = 8/3
  qint <- so_qmc_integrate(
    function(x) x[1L]^2 + x[2L],
    lower = c(0, 0),
    upper = c(1, 2),
    n_points_pow2 = 7L,
    n_replicates = 6L,
    alpha = 0.05,
    seed = 123L
  )
  expect_equal(qint$estimate, 8 / 3, tolerance = 5e-3)
  expect_equal(qint$n_points, 128L)
  expect_equal(qint$n_replicates, 6L)

  # Sobol sensitivity on additive model y = 3*x1 + 1*x2 (Var = 9/12 + 1/12 = 10/12 => S1 = 0.9, S2 = 0.1)
  si <- so_sobol_sensitivity_indices(
    function(x) 3 * x[1L] + x[2L],
    lower = c(0, 0),
    upper = c(1, 1),
    n_base_pow2 = 6L,
    n_boot = 40L,
    alpha = 0.05,
    seed = 99L
  )
  expect_length(si$first_order, 2L)
  expect_length(si$total_order, 2L)
  expect_equal(si$first_order[1L], 0.9, tolerance = 0.08)
  expect_equal(si$first_order[2L], 0.1, tolerance = 0.08)
  expect_equal(dim(si$first_order_ci), c(2L, 2L))
})

test_that("v0.9.0 Track 3 MICE imputation and streaming online statistics work", {
  set.seed(902)
  n <- 60L
  x1 <- rnorm(n)
  x2 <- 2.0 * x1 + rnorm(n, sd = 0.5)
  x3 <- as.double(x1 + rnorm(n, sd = 0.5) > 0)
  mat <- cbind(x1, x2, x3)
  mat[c(3L, 10L, 25L), 2L] <- NA_real_
  mat[c(5L, 15L), 3L] <- NA_real_

  fit_mice <- so_mice_impute(
    mat,
    m = 3L,
    max_iter = 5L,
    seed = 42L,
    method = "pmm",
    pmm_donors = 5L,
    pmm_match_type = "type1",
    column_methods = c("3" = "bayesian_logit"),
    visit_sequence = "monotone"
  )
  expect_s3_class(fit_mice, "so_mice")
  expect_equal(fit_mice$m, 3L)
  expect_equal(fit_mice$missing_counts, c(0L, 3L, 2L))
  expect_length(fit_mice$imputed_datasets, 3L)
  expect_false(anyNA(fit_mice$imputed_datasets[[1L]]))
  expect_true(all(fit_mice$imputed_datasets[[1L]][, 3L] %in% c(0, 1)))
  expect_output(print(fit_mice), "MICE Imputation")

  new_mat <- mat[1L:6L, , drop = FALSE]
  new_mat[1L, 2L] <- NA_real_
  pred_new <- predict(fit_mice, new_mat, seed = 7L)
  expect_length(pred_new, 3L)
  expect_false(anyNA(pred_new[[1L]]))

  # Streaming OnlineMeanVar (split + merge exact equivalence)
  x <- rnorm(100, mean = 3.5, sd = 1.8)
  omv1 <- so_online_mean_var()
  omv2 <- so_online_mean_var()
  omv1$fit_slice(x[1L:60L])
  for (v in x[61L:100L]) omv2$fit_one(v)
  omv1$merge(omv2)
  expect_equal(omv1$n_obs(), 100L)
  expect_equal(omv1$mean(), mean(x), tolerance = 1e-12)
  expect_equal(omv1$variance(1L), stats::var(x), tolerance = 1e-12)
  expect_equal(omv1$std_dev(1L), stats::sd(x), tolerance = 1e-12)
  expect_equal(omv1$min(), min(x), tolerance = 1e-12)
  expect_equal(omv1$max(), max(x), tolerance = 1e-12)
  expect_true(is.finite(omv1$skewness()))
  expect_true(is.finite(omv1$excess_kurtosis()))
  expect_output(print(omv1), "OnlineMeanVar")

  # Streaming OnlineCov
  X <- matrix(rnorm(120 * 3), nrow = 120L, ncol = 3L)
  oc1 <- so_online_cov(3L)
  oc2 <- so_online_cov(3L)
  oc1$fit_slice(X[1L:70L, ])
  oc2$fit_slice(X[71L:120L, ])
  oc1$merge(oc2)
  expect_equal(oc1$mean(), colMeans(X), tolerance = 1e-12)
  expect_equal(oc1$cov(1L), stats::cov(X), tolerance = 1e-11)
  expect_equal(oc1$corr(), stats::cor(X), tolerance = 1e-11)
  expect_output(print(oc1), "OnlineCov")

  # Streaming P2Quantile
  p2 <- so_p2_quantile(0.5)
  p2$fit_slice(rnorm(500, mean = 10, sd = 2))
  expect_equal(p2$target_q(), 0.5)
  expect_equal(p2$n_obs(), 500L)
  expect_equal(p2$quantile(), 10.0, tolerance = 0.5)
  expect_output(print(p2), "P2Quantile")

  # Streaming OnlineQr & OnlineOls matching stats::lm
  y <- 2.0 + 1.5 * X[, 1L] - 0.8 * X[, 2L] + 0.4 * X[, 3L] + rnorm(120, sd = 0.5)
  oqr <- so_online_qr(3L)
  oqr$fit_slice(X[1L:60L, ])
  oqr$fit_slice(X[61L:120L, ])
  oqr$flush()
  expect_equal(dim(oqr$r_matrix()), c(3L, 3L))
  expect_output(print(oqr), "OnlineQr")

  ools1 <- so_online_ols(3L, fit_intercept = TRUE)
  ools2 <- so_online_ols(3L, fit_intercept = TRUE)
  ools1$fit_slice(X[1L:60L, ], y[1L:60L])
  ools2$fit_slice(X[61L:120L, ], y[61L:120L])
  ools1$merge(ools2)
  sol <- ools1$solve(alpha = 0.05, names = c("(Intercept)", "x1", "x2", "x3"))
  lm_ref <- stats::lm(y ~ X)
  expect_equal(sol$coefficients, unname(stats::coef(lm_ref)), tolerance = 1e-10)
  expect_equal(sol$r_squared, summary(lm_ref)$r.squared, tolerance = 1e-10)
  expect_output(print(ools1), "OnlineOls")
})

test_that("v0.9.0 Track 3 applied statistics (exact 2x2, TOST, power, reliability, RM-ANOVA, Oaxaca, circular) work", {
  tab <- matrix(c(8, 2, 1, 9), nrow = 2L, byrow = TRUE)
  bar <- so_barnard_exact_2x2(tab, alternative = "two.sided", statistic = "score")
  expect_lt(bar$p_value, 0.05)
  expect_equal(bar$statistic_kind, "score")
  bos <- so_boschloo_exact_2x2(tab, alternative = "two.sided")
  expect_lt(bos$p_value, 0.05)
  expect_lte(bos$p_value, bos$fisher_p_value + 1e-6)

  # Ordered nonparametric tests
  jt <- so_jonckheere_terpstra_test(list(c(1, 2, 3), c(4, 5, 6), c(7, 8, 9)), alternative = "greater")
  expect_s3_class(jt, "so_htest")
  expect_lt(jt$p.value, 0.01)

  page_mat <- matrix(c(1, 2, 3, 4, 1.5, 2.5, 3.2, 4.1, 0.8, 2.1, 3.5, 4.4, 1.1, 2.0, 3.0, 4.2), nrow = 4L, byrow = TRUE)
  pg <- so_page_trend_test(page_mat)
  expect_s3_class(pg, "so_htest")
  expect_lt(pg$p.value, 0.01)

  # TOST suite
  set.seed(903)
  x <- rnorm(40, mean = 0.02, sd = 0.5)
  y <- x + rnorm(40, mean = 0.0, sd = 0.2)
  t1 <- so_tost_1samp(x, -0.5, 0.5)
  expect_lt(t1$p_value, 0.05)
  tp <- so_tost_paired(x, y, -0.5, 0.5)
  expect_lt(tp$p_value, 0.05)
  tprop <- so_tost_two_proportions(50, 100, 51, 100, -0.2, 0.2)
  expect_true(tprop$p_value >= 0 && tprop$p_value <= 1)
  tcor <- so_tost_correlation(0.05, 80L, -0.35, 0.35)
  expect_lt(tcor$p_value, 0.05)

  # Power & sample size roundtrips
  n_1s <- so_sample_size_one_sample_mean(0.5, alpha = 0.05, power = 0.8)
  expect_gte(so_power_one_sample_mean(n_1s, 0.5, alpha = 0.05), 0.8)

  n_pr <- so_sample_size_paired_mean(0.5, alpha = 0.05, power = 0.8)
  expect_gte(so_power_paired_mean(n_pr, 0.5, alpha = 0.05), 0.8)

  n_an <- so_sample_size_anova_oneway(3L, 0.25, alpha = 0.05, power = 0.8)
  expect_gte(so_power_anova_oneway(3L, n_an, 0.25, alpha = 0.05), 0.8)

  n_chi <- so_sample_size_chi2_gof(3L, 0.3, alpha = 0.05, power = 0.8)
  expect_gte(so_power_chi2_gof(n_chi, 3L, 0.3, alpha = 0.05), 0.8)

  n_cor <- so_sample_size_correlation(0.3, alpha = 0.05, power = 0.8)
  expect_gte(so_power_correlation(n_cor, 0.3, alpha = 0.05), 0.8)

  # Reliability: ICC, Cronbach's alpha, Krippendorff's alpha
  subj <- rnorm(20, sd = 2.0)
  ratings <- cbind(subj + rnorm(20, sd = 0.3), subj + rnorm(20, sd = 0.3), subj + rnorm(20, sd = 0.3))
  for (it in c("icc11", "icc1k", "icc21", "icc2k", "icc31", "icc3k")) {
    ic <- so_icc(ratings, icc_type = it, alpha = 0.05)
    expect_equal(ic$icc_type, it)
    expect_gt(ic$icc, 0.8)
  }

  ca <- so_cronbach_alpha(ratings, alpha = 0.05)
  expect_gt(ca$alpha, 0.9)

  krip_mat <- matrix(c(
    1, 2, 3, 3, 2, 1, 4, 1, 2, NA, NA, NA,
    1, 2, 3, 3, 2, 2, 4, 1, 2, 5, NA, 3,
    NA, 3, 3, 3, 2, 3, 4, 2, 2, 5, 1, NA,
    1, 2, 3, 3, 2, 4, 4, 1, 2, 5, 1, NA
  ), nrow = 4L, byrow = TRUE)
  ka <- so_krippendorff_alpha(krip_mat, scale = "nominal")
  expect_gt(ka$alpha, 0.5)
  expect_equal(ka$scale, "nominal")
  expect_true(is.finite(so_krippendorff_alpha(krip_mat, scale = "interval")$alpha))

  # Repeated-measures ANOVA
  rm_mat <- cbind(subj, subj + 1.2 + rnorm(20, sd = 0.4), subj + 2.5 + rnorm(20, sd = 0.4))
  rm_res <- so_rm_anova(rm_mat)
  expect_lt(rm_res$p_value, 1e-4)
  expect_true(rm_res$epsilon_gg > 0 && rm_res$epsilon_gg <= 1.0)

  # Oaxaca-Blinder decomposition
  xa <- matrix(rnorm(80 * 2, mean = 1.0), nrow = 80L, ncol = 2L)
  xb <- matrix(rnorm(80 * 2, mean = 0.0), nrow = 80L, ncol = 2L)
  ya <- 2.0 + 1.5 * xa[, 1L] + 0.5 * xa[, 2L] + rnorm(80, sd = 0.5)
  yb <- 1.0 + 1.2 * xb[, 1L] + 0.5 * xb[, 2L] + rnorm(80, sd = 0.5)
  ob2 <- so_oaxaca_blinder(xa, ya, xb, yb, fold = "two_fold", reference = "neumark_pooled", vcov = "hc1")
  expect_equal(ob2$explained$estimate + ob2$unexplained$estimate, ob2$total_gap, tolerance = 1e-10)
  ob3 <- so_oaxaca_blinder(xa, ya, xb, yb, fold = "three_fold", vcov = "homoskedastic")
  expect_equal(
    ob3$explained$estimate + ob3$unexplained$estimate + ob3$interaction$estimate,
    ob3$total_gap,
    tolerance = 1e-10
  )

  # Circular statistics
  ang <- c(0.1, 0.15, -0.05, 0.08, -0.1, 0.02, 0.12, -0.02)
  expect_equal(so_circular_mean(ang), 0.04, tolerance = 0.05)
  expect_gt(so_circular_resultant_length(ang), 0.95)
  expect_lt(so_rayleigh_test(ang)$p.value, 0.01)
  ww <- so_watson_williams_test(list(ang, ang + 1.2))
  expect_s3_class(ww, "so_htest")
  expect_lt(ww$p.value, 0.01)
})

test_that("v0.9.0 Track 4 ROC, DeLong, PRC, optimal cutoff, and NRI/IDI work", {
  set.seed(904)
  labels <- c(rep(0L, 40L), rep(1L, 40L))
  scores_1 <- c(rnorm(40, 0.0, 1.0), rnorm(40, 1.8, 1.0))
  scores_2 <- c(rnorm(40, 0.0, 1.0), rnorm(40, 0.8, 1.0))

  rc <- so_roc_curve(labels, scores_1)
  expect_gt(rc$auc, 0.8)
  expect_equal(rc$n_pos, 40L)
  expect_equal(rc$n_neg, 40L)

  ci_d <- so_delong_roc_ci(labels, scores_1, method = "delong")
  ci_l <- so_delong_roc_ci(labels, scores_1, method = "logit")
  expect_equal(ci_d$auc, rc$auc, tolerance = 1e-12)
  expect_gt(ci_d$std_error, 0)
  expect_equal(ci_l$method, "logit")

  covm <- so_delong_covariance_matrix(labels, cbind(scores_1, scores_2))
  expect_equal(dim(covm$covariance), c(2L, 2L))
  expect_equal(covm$covariance[1L, 1L], ci_d$variance, tolerance = 1e-12)

  tp <- so_delong_test_paired(labels, scores_1, scores_2)
  expect_true(tp$paired)
  expect_gt(tp$diff, 0)
  tu <- so_delong_test_unpaired(labels, scores_1, labels, scores_2)
  expect_false(tu$paired)
  tu2 <- so_delong_roc_test(labels, scores_1, scores_2, labels_2 = labels, paired = FALSE)
  expect_equal(tu2$p_value, tu$p_value, tolerance = 1e-12)

  pauc <- so_partial_auc(labels, scores_1, range = c(0.8, 1.0), focus = "specificity", mcclish_correct = TRUE)
  expect_gt(pauc$partial_auc, 0)
  expect_true(pauc$corrected_partial_auc >= 0.5 && pauc$corrected_partial_auc <= 1.0)

  prc <- so_prc_curve(labels, scores_1)
  expect_gt(prc$auc_davis_goadrich, 0.7)
  expect_equal(so_prc_auc(labels, scores_1, method = "davis_goadrich"), prc$auc_davis_goadrich, tolerance = 1e-12)
  expect_equal(so_prc_auc(labels, scores_1, method = "average_precision"), prc$auc_ap, tolerance = 1e-12)

  cut_y <- so_optimal_roc_cutoff(labels, scores_1, criterion = "youden")
  cut_c <- so_optimal_roc_cutoff(labels, scores_1, criterion = "cost_weighted", fp_cost = 1.0, fn_cost = 2.0)
  expect_true(is.finite(cut_y$threshold))
  expect_equal(cut_c$criterion, "cost_weighted")

  p_old <- stats::plogis(scores_2)
  p_new <- stats::plogis(scores_1)
  ni <- so_nri_idi(labels, p_old, p_new, cutoffs = c(0.3, 0.7))
  expect_gt(ni$idi, 0)
  expect_true(is.finite(ni$nri))
})

test_that("v0.9.0 Track 4 meta-analysis extensions, MetaRegression, and NMA work", {
  effects <- c(0.25, 0.40, 0.15, 0.55, 0.30, 0.60, 0.20, 0.45)
  variances <- c(0.04, 0.06, 0.03, 0.08, 0.05, 0.09, 0.035, 0.07)
  mod <- c(1, 2, 1, 3, 2, 3, 1, 2)

  hksj <- so_meta_analysis_hksj(effects, variances, method = "reml", alpha = 0.05)
  expect_gt(hksj$std_error, 0)
  expect_equal(hksj$df, length(effects) - 1)

  mreg <- so_meta_regression(effects, variances, mod, method = "reml", fit_intercept = TRUE, knha = TRUE)
  expect_s3_class(mreg, "so_meta_regression")
  expect_equal(mreg$n_studies, 8L)
  expect_length(mreg$coefficients, 2L)
  preds <- predict(mreg, c(1.5, 2.5))
  expect_length(preds, 2L)
  expect_output(print(mreg), "MetaRegression")

  egg <- so_egger_test(effects, variances, model = "mixed_rma", method = "reml")
  expect_true(is.finite(egg$p_value))
  egg_lm <- so_egger_test(effects, variances, model = "classical_lm")
  expect_equal(egg_lm$model, "classical_lm")

  begg <- so_begg_mazumdar_test(effects, variances)
  expect_s3_class(begg, "so_htest")

  tf <- so_trim_and_fill(effects, variances, method = "reml", estimator = "l0", side = "auto")
  expect_true(tf$converged)
  expect_equal(length(tf$filled_effects), tf$k0)
  expect_equal(length(tf$filled_variances), tf$k0)

  # Network Meta-Analysis (3 treatments A=0, B=1, C=2 in closed triangle)
  nma <- so_nma(
    study_id = c("S1", "S2", "S3", "S4", "S5"),
    treat_1 = c(0L, 0L, 1L, 0L, 1L),
    treat_2 = c(1L, 1L, 2L, 2L, 2L),
    effect = c(0.5, 0.6, 0.4, 0.95, 0.35),
    std_error = c(0.15, 0.18, 0.16, 0.20, 0.17),
    random_effects = TRUE,
    small_values = "undesirable"
  )
  expect_s3_class(nma, "so_nma")
  expect_equal(nma$n_treatments, 3L)
  expect_equal(dim(nma$league_effects), c(3L, 3L))
  expect_equal(length(nma$p_scores), 3L)
  expect_s3_class(nma$net_split, "data.frame")
  expect_output(print(nma), "Network Meta-Analysis")
})

test_that("v0.9.0 Track 4 Design of Experiments (DoE) works", {
  ff <- so_full_factorial(c(2L, 3L))
  expect_equal(dim(ff), c(6L, 2L))

  ff2 <- so_full_factorial_2level(3L)
  expect_equal(dim(ff2), c(8L, 3L))
  expect_true(all(ff2 %in% c(-1, 1)))

  frac <- so_fractional_factorial(4L, 1L)
  expect_equal(dim(frac$design), c(8L, 4L))
  expect_equal(frac$resolution, 4L)

  pb <- so_plackett_burman(7L)
  expect_equal(dim(pb), c(8L, 7L))

  ccd <- so_central_composite(3L, kind = "circumscribed", alpha = "rotatable", n_center = 4L)
  expect_equal(ncol(ccd$design), 3L)
  expect_equal(ccd$n_center, 4L)
  expect_equal(ccd$n_factorial + ccd$n_axial + ccd$n_center, nrow(ccd$design))

  bbd <- so_box_behnken(3L, n_center = 3L)
  expect_equal(dim(bbd), c(15L, 3L))

  X_quad <- so_expand_design_model(ccd$design, model = "quadratic")
  expect_equal(ncol(X_quad), 10L) # 1 + 3 + 3 + 3

  opt <- so_optimal_design(X_quad, n_runs = 12L, criterion = "d", n_starts = 5L, seed = 42L)
  expect_equal(nrow(opt$design), 12L)
  expect_length(opt$selected_indices, 12L)
  expect_true(all(opt$selected_indices >= 1L & opt$selected_indices <= nrow(X_quad)))
  expect_gt(opt$d_eff, 0)
})

test_that("v0.9.0 Track 4 Statistical Process Control (SPC) works", {
  set.seed(905)
  sc <- so_spc_constants(5L)
  expect_equal(sc$n, 5L)
  expect_equal(sc$d2, 2.326, tolerance = 1e-3)

  subgroups <- matrix(rnorm(20 * 5, mean = 10, sd = 1), nrow = 20L, ncol = 5L)
  xbr <- so_xbar_r_chart(subgroups)
  expect_length(xbr$primary$values, 20L)
  expect_length(xbr$dispersion$values, 20L)

  xbs <- so_xbar_s_chart(subgroups)
  expect_length(xbs$primary$values, 20L)

  vals <- c(rnorm(25, mean = 10, sd = 1), 15.0)
  imr <- so_i_mr_chart(vals)
  expect_length(imr$primary$values, 26L)
  expect_true(26L %in% imr$primary$out_of_control)

  rules <- so_evaluate_spc_rules(vals, center = 10.0, sigma = 1.0, preset = "nelson")
  expect_s3_class(rules, "data.frame")
  expect_true(26L %in% rules$index)

  pc <- so_p_chart(c(2L, 3L, 1L, 4L, 2L), c(100L, 100L, 100L, 100L, 100L))
  expect_length(pc$values, 5L)
  npc <- so_np_chart(c(2L, 3L, 1L, 4L, 2L), 100L)
  expect_length(npc$values, 5L)
  cc <- so_c_chart(c(5L, 7L, 4L, 6L, 8L))
  expect_length(cc$values, 5L)
  uc <- so_u_chart(c(5L, 7L, 4L, 6L, 8L), c(1.0, 1.5, 1.0, 1.2, 1.0))
  expect_length(uc$values, 5L)

  ew <- so_ewma_chart(vals, lambda = 0.2, l_factor = 3.0)
  expect_length(ew$ewma, 26L)
  cu <- so_cusum_chart(vals, k_slack = 0.5, h_limit = 5.0)
  expect_length(cu$c_plus, 26L)

  mv <- matrix(rnorm(30 * 2), nrow = 30L, ncol = 2L)
  t2 <- so_hotelling_t2_chart(mv, subgroup_size = 1L, phase = "phase1", alpha = 0.0027)
  expect_length(t2$t2, 30L)
  expect_gt(t2$ucl, 0)

  mew <- so_mewma_chart(mv, r = 0.2, mu_0 = c(0, 0), sigma_0 = diag(2), alpha = 0.0027)
  expect_length(mew$t2, 30L)

  cap <- so_process_capability(rnorm(50, mean = 10, sd = 0.5), lsl = 8.0, usl = 12.0, target = 10.0)
  expect_gt(cap$cp, 0.8)
  expect_true(is.finite(cap$cpm))

  # Gage R&R: 5 parts x 2 operators x 3 replicates = 30
  parts <- rep(seq(-2, 2, length.out = 5L), each = 6L)
  meas <- parts + rnorm(30, sd = 0.1)
  grr <- so_gage_rr_anova(meas, n_parts = 5L, n_operators = 2L, n_replicates = 3L)
  expect_equal(grr$n_parts, 5L)
  expect_lt(grr$pct_grr, 30.0)
})

test_that("v0.9.0 Track 4 Optimal Transport & Kernel Distances work", {
  set.seed(906)
  u <- rnorm(40, mean = 0, sd = 1)
  v <- rnorm(40, mean = 1.5, sd = 1)

  ed1 <- so_energy_distance_1d(u, v)
  expect_gt(ed1, 0.5)
  expect_equal(so_energy_distance_1d(u, u), 0.0, tolerance = 1e-12)

  X <- matrix(rnorm(30 * 2, mean = 0), nrow = 30L, ncol = 2L)
  Y <- matrix(rnorm(30 * 2, mean = 1.2), nrow = 30L, ncol = 2L)
  edt <- so_energy_distance_test(X, Y, n_permutations = 199L, seed = 42L)
  expect_lt(edt$p_value, 0.05)

  m2 <- so_mmd_u2(X, Y, kernel = "rbf")
  expect_gt(m2, 0.05)
  mt_perm <- so_mmd_test(X, Y, kernel = "rbf", method = "permutation", n_permutations = 199L, seed = 42L)
  expect_lt(mt_perm$p_value, 0.05)
  mt_gam <- so_mmd_test(X, Y, kernel = "laplacian", method = "gamma_approx")
  expect_lt(mt_gam$p_value, 0.05)

  w1 <- so_wasserstein_1d(c(0, 1, 2), c(1, 2, 3), p = 1.0)
  expect_equal(w1, 1.0, tolerance = 1e-12)
  w2 <- so_wasserstein_1d(c(0, 1, 2), c(1, 2, 3), p = 2.0)
  expect_equal(w2, 1.0, tolerance = 1e-12)

  a <- c(0.5, 0.5)
  b <- c(0.5, 0.5)
  pts_a <- c(0, 1)
  pts_b <- c(1, 2)
  cab <- outer(pts_a, pts_b, function(x, y) (x - y)^2)
  caa <- outer(pts_a, pts_a, function(x, y) (x - y)^2)
  cbb <- outer(pts_b, pts_b, function(x, y) (x - y)^2)

  sk <- so_sinkhorn_ot(a, b, cab, reg = 0.5, max_iter = 2000L, tol = 1e-9)
  expect_true(sk$converged)
  expect_equal(rowSums(sk$plan), a, tolerance = 1e-6)
  expect_equal(colSums(sk$plan), b, tolerance = 1e-6)

  sdiv <- so_sinkhorn_divergence(a, b, cab, caa, cbb, reg = 0.5, max_iter = 2000L, tol = 1e-9)
  expect_true(sdiv$converged)
  expect_gt(sdiv$divergence, 0)
  sdiv_zero <- so_sinkhorn_divergence(a, a, caa, caa, caa, reg = 0.5, max_iter = 2000L, tol = 1e-9)
  expect_equal(sdiv_zero$divergence, 0.0, tolerance = 1e-7)
})
