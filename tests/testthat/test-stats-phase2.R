test_that("Phase-2 descriptive statistics match base R and invariants", {
  set.seed(101)
  x <- rnorm(40, mean = 5.0, sd = 2.0)
  w <- runif(40, min = 0.5, max = 3.0)

  expect_equal(so_mean(x), mean(x), tolerance = 1e-12)
  expect_equal(so_weighted_mean(x, w), stats::weighted.mean(x, w), tolerance = 1e-12)
  expect_equal(so_variance(x, ddof = 1L), stats::var(x), tolerance = 1e-12)
  expect_equal(so_variance(x, ddof = 0L), stats::var(x) * 39 / 40, tolerance = 1e-12)
  expect_equal(so_std_dev(x, ddof = 1L), stats::sd(x), tolerance = 1e-12)

  w_mu <- stats::weighted.mean(x, w)
  w_var_pop <- sum(w * (x - w_mu)^2) / sum(w)
  w_var_rel <- sum(w * (x - w_mu)^2) / (sum(w) - sum(w^2) / sum(w))
  expect_equal(so_weighted_variance(x, w, FALSE), w_var_pop, tolerance = 1e-12)
  expect_equal(so_weighted_variance(x, w, TRUE), w_var_rel, tolerance = 1e-12)

  expect_true(is.finite(so_skewness(x, bias = FALSE)))
  expect_true(is.finite(so_skewness(x, bias = TRUE)))
  expect_equal(
    so_kurtosis(x, fisher = FALSE, bias = TRUE) - so_kurtosis(x, fisher = TRUE, bias = TRUE),
    3.0,
    tolerance = 1e-12
  )

  # All 9 Hyndman-Fan quantile rules match stats::quantile(..., type = 1..9)
  probs <- c(0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0)
  xs <- sort(x)
  for (tp in 1L:9L) {
    m <- paste0("r", tp)
    r_q <- unname(stats::quantile(x, probs = probs, type = tp))
    expect_equal(so_quantiles(x, probs, method = m), r_q, tolerance = 1e-12)
    expect_equal(so_quantile(x, 0.25, method = m), r_q[3L], tolerance = 1e-12)
    expect_equal(so_quantile_sorted(xs, 0.75, method = m), r_q[5L], tolerance = 1e-12)
  }

  expect_equal(so_median(x), stats::median(x), tolerance = 1e-12)
  expect_equal(so_iqr(x, method = "r7"), stats::IQR(x, type = 7L), tolerance = 1e-12)
  expect_equal(
    so_mad(x, scale_to_normal = TRUE),
    stats::mad(x, constant = 1 / stats::qnorm(0.75)),
    tolerance = 1e-12
  )
  expect_equal(so_mad(x, scale_to_normal = FALSE), stats::mad(x, constant = 1), tolerance = 1e-12)
  expect_equal(so_mean_abs_dev(x), mean(abs(x - mean(x))), tolerance = 1e-12)
  expect_equal(so_trimmed_mean(x, trim = 0.1), mean(x, trim = 0.1), tolerance = 1e-12)

  win <- so_winsorize(x, lower_prop = 0.1, upper_prop = 0.1)
  expect_length(win, length(x))
  expect_gte(min(win), min(x))
  expect_lte(max(win), max(x))

  wb <- so_winsorize_bounds(x, lower_q = 0.05, upper_q = 0.95, method = "r7")
  expect_equal(wb$lower, unname(stats::quantile(x, 0.05)), tolerance = 1e-12)
  expect_equal(wb$upper, unname(stats::quantile(x, 0.95)), tolerance = 1e-12)

  expect_equal(so_zscore(x, ddof = 1L), as.numeric(scale(x)), tolerance = 1e-12)
  wz <- so_weighted_zscore(x, w, reliability_weights = FALSE)
  expect_equal(wz, (x - w_mu) / sqrt(w_var_pop), tolerance = 1e-11)

  expect_true(is.finite(so_huber_location(x, c = 1.5)))
  expect_gt(so_sn_scale(x), 0)
  expect_gt(so_qn_scale(x), 0)

  ties <- c(3, 1, 2, 2, 5, 1)
  expect_equal(so_rank_data(ties, "average"), rank(ties, ties.method = "average"))
  expect_equal(so_rank_data(ties, "min"), rank(ties, ties.method = "min"))
  expect_equal(so_rank_data(ties, "max"), rank(ties, ties.method = "max"))
  expect_equal(so_rank_data(ties, "ordinal"), rank(ties, ties.method = "first"))
  expect_equal(so_rank_data(ties, "dense"), c(3, 1, 2, 2, 4, 1))

  rg <- so_rank_gauss(x, method = "average")
  expect_length(rg, length(x))
  expect_equal(so_rank_gauss(-x, method = "average"), -rg, tolerance = 1e-13)

  ec <- so_ecdf(ties)
  expect_equal(ec$values, sort(unique(ties)))
  expect_equal(ec$cdf, stats::ecdf(ties)(ec$values), tolerance = 1e-14)
})

test_that("Phase-2 correlation, covariance, and 1D OLS/WLS match base R", {
  set.seed(202)
  n <- 35L
  x <- rnorm(n)
  z <- matrix(rnorm(n * 2L), nrow = n, ncol = 2L)
  y <- 1.5 + 2.2 * x + 0.8 * z[, 1L] - 0.5 * z[, 2L] + rnorm(n, sd = 0.6)
  w <- runif(n, 0.5, 2.5)
  mat <- cbind(x = x, y = y, z1 = z[, 1L])

  expect_equal(so_covariance(x, y, ddof = 1L), stats::cov(x, y), tolerance = 1e-12)
  expect_equal(so_cov_matrix(mat, ddof = 1L), stats::cov(mat), tolerance = 1e-12)
  expect_equal(so_corr_matrix(mat), stats::cor(mat), tolerance = 1e-12)

  kt_b <- so_kendall_tau(x, y, variant = "tau_b")
  kt_r <- stats::cor.test(x, y, method = "kendall", exact = FALSE)
  expect_s3_class(kt_b, "so_htest")
  expect_equal(kt_b$estimate, unname(kt_r$estimate), tolerance = 1e-12)
  expect_s3_class(so_kendall_tau(x, y, variant = "tau_a"), "so_htest")
  expect_s3_class(so_kendall_tau(x, y, variant = "tau_c"), "so_htest")

  dcor <- so_distance_correlation(x, y)
  expect_gt(dcor, 0.5)
  expect_lte(dcor, 1.0)
  expect_gt(so_distance_correlation_u(x, y), 0.2)
  expect_gt(so_hsic(x, y), 0.0)
  expect_gt(so_hsic(x, y, sigma_x = 1.0, sigma_y = 1.0), 0.0)

  pc <- so_partial_correlation(x, y, z)
  rx <- stats::residuals(stats::lm(x ~ z))
  ry <- stats::residuals(stats::lm(y ~ z))
  expect_s3_class(pc, "so_htest")
  expect_equal(pc$estimate, stats::cor(rx, ry), tolerance = 1e-12)

  fit_ols <- so_ols_1d(x, y)
  lm_fit <- summary(stats::lm(y ~ x))
  expect_equal(fit_ols$intercept, unname(stats::coef(lm_fit)[1L, 1L]), tolerance = 1e-11)
  expect_equal(fit_ols$slope, unname(stats::coef(lm_fit)[2L, 1L]), tolerance = 1e-11)
  expect_equal(fit_ols$r_squared, lm_fit$r.squared, tolerance = 1e-11)
  expect_equal(fit_ols$residual_se, lm_fit$sigma, tolerance = 1e-11)
  expect_equal(fit_ols$n_obs, n)

  fit_wls <- so_wls_1d(x, y, w)
  wlm_fit <- summary(stats::lm(y ~ x, weights = w))
  expect_equal(fit_wls$intercept, unname(stats::coef(wlm_fit)[1L, 1L]), tolerance = 1e-11)
  expect_equal(fit_wls$slope, unname(stats::coef(wlm_fit)[2L, 1L]), tolerance = 1e-11)
  expect_equal(fit_wls$residual_se, wlm_fit$sigma, tolerance = 1e-11)
})

test_that("Phase-2 parametric, variance, normality, GOF, ANOVA & post-hoc match base R", {
  set.seed(303)
  g1 <- rnorm(25, mean = 0.0, sd = 1.0)
  g2 <- rnorm(28, mean = 1.2, sd = 1.4)
  g3 <- rnorm(22, mean = 2.1, sd = 0.8)
  grps <- list(g1, g2, g3)
  df_aov <- data.frame(
    val = c(g1, g2, g3),
    grp = factor(rep(c("A", "B", "C"), times = c(length(g1), length(g2), length(g3))))
  )

  z1 <- so_z_test_1samp(g1, mu = 0.0, sigma = 1.0)
  expect_s3_class(z1, "so_htest")
  expect_equal(z1$statistic, mean(g1) / (1.0 / sqrt(length(g1))), tolerance = 1e-12)

  z2 <- so_z_test_2samp(g1, g2, sigma_x = 1.0, sigma_y = 1.4)
  expect_s3_class(z2, "so_htest")
  expect_lt(z2$p.value, 0.01)

  fv_so <- so_f_test_var(g1, g2)
  fv_r <- stats::var.test(g1, g2)
  expect_equal(fv_so$statistic, unname(fv_r$statistic), tolerance = 1e-12)
  expect_equal(fv_so$p.value, fv_r$p.value, tolerance = 1e-11)
  expect_equal(as.numeric(fv_so$conf.int), as.numeric(fv_r$conf.int), tolerance = 1e-11)

  expect_s3_class(so_levene_test(grps, center = "median"), "so_htest")
  expect_s3_class(so_levene_test(grps, center = "mean"), "so_htest")
  expect_s3_class(so_levene_test(grps, center = "trimmed", trim_prop = 0.1), "so_htest")

  bt_so <- so_bartlett_test(grps)
  bt_r <- stats::bartlett.test(grps)
  expect_equal(bt_so$statistic, unname(bt_r$statistic), tolerance = 1e-11)
  expect_equal(bt_so$p.value, bt_r$p.value, tolerance = 1e-11)

  fk_so <- so_fligner_killeen_test(grps)
  fk_r <- stats::fligner.test(grps)
  expect_equal(fk_so$statistic, unname(fk_r$statistic), tolerance = 1e-10)
  expect_equal(fk_so$p.value, fk_r$p.value, tolerance = 1e-10)

  expect_s3_class(so_jarque_bera(g1), "so_htest")
  expect_s3_class(so_dagostino_pearson(g1), "so_htest")
  expect_s3_class(so_anderson_darling_normal(g1), "so_htest")

  ks1_so <- so_ks_1samp(g1, cdf = "pnorm", mean = 0, sd = 1)
  ks1_r <- stats::ks.test(g1, "pnorm", mean = 0, sd = 1)
  expect_equal(ks1_so$statistic, unname(ks1_r$statistic), tolerance = 1e-12)
  expect_equal(ks1_so$p.value, ks1_r$p.value, tolerance = 1e-5)

  cvm1 <- so_cramer_von_mises_1samp(g1, cdf = stats::pnorm)
  expect_s3_class(cvm1, "so_htest")
  expect_gt(cvm1$p.value, 0.05)

  cvm2 <- so_cramer_von_mises_2samp(g1, g3)
  expect_s3_class(cvm2, "so_htest")
  expect_lt(cvm2$p.value, 0.01)

  aov_so <- so_anova_oneway(grps)
  aov_r <- stats::oneway.test(val ~ grp, data = df_aov, var.equal = TRUE)
  expect_equal(aov_so$statistic, unname(aov_r$statistic), tolerance = 1e-11)
  expect_equal(aov_so$p.value, aov_r$p.value, tolerance = 1e-11)

  waov_so <- so_welch_anova(grps)
  waov_r <- stats::oneway.test(val ~ grp, data = df_aov, var.equal = FALSE)
  expect_equal(waov_so$statistic, unname(waov_r$statistic), tolerance = 1e-11)
  expect_equal(waov_so$p.value, waov_r$p.value, tolerance = 1e-11)

  expect_equal(
    so_studentized_range_sf(3.5, k = 4L, df = 20),
    stats::ptukey(3.5, nmeans = 4, df = 20, lower.tail = FALSE),
    tolerance = 1e-6
  )

  tk <- so_tukey_hsd(grps, alpha = 0.05)
  tk_r <- stats::TukeyHSD(stats::aov(val ~ grp, data = df_aov))$grp
  expect_s3_class(tk, "data.frame")
  expect_equal(nrow(tk), 3L)
  expect_equal(abs(tk$mean_diff), abs(unname(tk_r[, "diff"])), tolerance = 1e-10)
  expect_equal(tk$p_value, unname(tk_r[, "p adj"]), tolerance = 1e-5)

  gh <- so_games_howell(grps, alpha = 0.05)
  expect_s3_class(gh, "data.frame")
  expect_equal(nrow(gh), 3L)
  expect_true(all(gh$p_value >= 0 & gh$p_value <= 1))
})

test_that("Phase-2 nonparametric & contingency tests match base R", {
  set.seed(404)
  x <- rnorm(15, mean = 0.0)
  y <- rnorm(16, mean = 1.5)
  xp <- rnorm(14, mean = 0.2)
  yp <- xp + rnorm(14, mean = 0.9, sd = 0.5)

  mw_so <- so_mann_whitney_u(x, y)
  mw_r <- stats::wilcox.test(x, y, exact = TRUE)
  expect_equal(mw_so$p.value, mw_r$p.value, tolerance = 1e-10)

  wsr_so <- so_wilcoxon_signed_rank(xp, yp, zero_method = "wilcox")
  wsr_r <- stats::wilcox.test(xp, yp, paired = TRUE, exact = TRUE)
  expect_equal(wsr_so$p.value, wsr_r$p.value, tolerance = 1e-10)
  expect_s3_class(so_wilcoxon_signed_rank(c(0, xp - yp), zero_method = "pratt"), "so_htest")

  grps <- list(x, y, rnorm(14, mean = 2.5))
  kw_so <- so_kruskal_wallis(grps)
  kw_r <- stats::kruskal.test(grps)
  expect_equal(kw_so$statistic, unname(kw_r$statistic), tolerance = 1e-11)
  expect_equal(kw_so$p.value, kw_r$p.value, tolerance = 1e-11)

  blocks <- matrix(c(
    1.2, 2.3, 3.1,
    1.5, 2.0, 2.9,
    0.9, 1.8, 3.4,
    1.1, 2.2, 3.0,
    1.4, 2.5, 3.2
  ), nrow = 5L, ncol = 3L, byrow = TRUE)
  fr_so <- so_friedman_test(blocks)
  fr_r <- stats::friedman.test(blocks)
  expect_equal(fr_so$statistic, unname(fr_r$statistic), tolerance = 1e-11)
  expect_equal(fr_so$p.value, fr_r$p.value, tolerance = 1e-11)

  expect_s3_class(so_brunner_munzel(x, y), "so_htest")
  expect_s3_class(so_mood_median_test(grps), "so_htest")
  expect_s3_class(so_sign_test(yp - xp, median0 = 0), "so_htest")
  expect_s3_class(so_runs_test(c(x, y)), "so_htest")

  obs <- c(22, 18, 30, 30)
  exp_c <- c(25, 25, 25, 25)
  gof_so <- so_chi2_gof(obs, expected = exp_c)
  gof_r <- stats::chisq.test(obs, p = exp_c / sum(exp_c))
  expect_equal(gof_so$statistic, unname(gof_r$statistic), tolerance = 1e-11)
  expect_equal(gof_so$p.value, gof_r$p.value, tolerance = 1e-11)

  tab2 <- matrix(c(12, 5, 3, 18), nrow = 2L, byrow = TRUE)
  ct_so <- so_chi2_contingency(tab2, correction = TRUE)
  ct_r <- stats::chisq.test(tab2, correct = TRUE)
  expect_s3_class(ct_so$pearson, "so_htest")
  expect_s3_class(ct_so$g_test, "so_htest")
  expect_equal(ct_so$pearson$statistic, unname(ct_r$statistic), tolerance = 1e-11)
  expect_equal(ct_so$pearson$p.value, ct_r$p.value, tolerance = 1e-11)
  expect_equal(ct_so$expected, unname(ct_r$expected), tolerance = 1e-12)
  expect_true(ct_so$cramers_v >= 0 && ct_so$cramers_v <= 1)

  fe_so <- so_fisher_exact_2x2(tab2)
  fe_r <- stats::fisher.test(tab2)
  expect_equal(fe_so$p.value, fe_r$p.value, tolerance = 1e-10)

  mc_so <- so_mcnemar_test(tab2, exact = FALSE, continuity = TRUE)
  mc_r <- stats::mcnemar.test(tab2, correct = TRUE)
  expect_equal(mc_so$statistic, unname(mc_r$statistic), tolerance = 1e-11)
  expect_equal(mc_so$p.value, mc_r$p.value, tolerance = 1e-11)
  expect_s3_class(so_mcnemar_test(tab2, exact = TRUE), "so_htest")

  bin_mat <- matrix(c(
    1, 0, 1,
    1, 1, 0,
    0, 0, 1,
    1, 0, 1,
    1, 0, 0,
    1, 1, 1
  ), nrow = 6L, ncol = 3L, byrow = TRUE)
  expect_s3_class(so_cochran_q(bin_mat), "so_htest")

  bn_so <- so_binomial_test(14, 20, p0 = 0.5)
  bn_r <- stats::binom.test(14, 20, p = 0.5)
  expect_equal(bn_so$p.value, bn_r$p.value, tolerance = 1e-10)
  expect_equal(as.numeric(bn_so$conf.int), as.numeric(bn_r$conf.int), tolerance = 1e-10)
})

test_that("Phase-2 extended tests, agreement, meta-analysis, multiple testing, entropy & transforms work", {
  set.seed(505)
  x <- rnorm(25, mean = 0, sd = 1)
  y <- rnorm(25, mean = 0, sd = 2.2)

  ab_so <- so_ansari_bradley_test(x, y)
  ab_r <- stats::ansari.test(x, y, exact = FALSE)
  expect_equal(ab_so$statistic, unname(ab_r$statistic), tolerance = 1e-11)

  ms_so <- so_mood_scale_test(x, y)
  ms_r <- stats::mood.test(x, y)
  expect_equal(ms_so$p.value, ms_r$p.value, tolerance = 1e-4)

  expect_s3_class(so_epps_singleton_2samp(x, y), "so_htest")
  expect_s3_class(so_bws_test(x, y, n_resamples = 200L, seed = 7L), "so_htest")

  aks <- so_anderson_ksamp(list(x, y, rnorm(20, 1.5, 1.0)), midrank = TRUE)
  expect_length(aks$critical_values, 7L)
  expect_true(is.finite(aks$statistic) && aks$p_value >= 0.001 && aks$p_value <= 0.25)

  x_pos <- rexp(30, rate = 1.5)
  for (d in c("normal", "logistic", "gumbel_right", "gumbel_left")) {
    expect_s3_class(so_anderson_darling_test(x, dist = d), "so_htest")
  }
  expect_s3_class(so_anderson_darling_test(x_pos, dist = "exponential"), "so_htest")
  expect_s3_class(so_lilliefors_test(x, dist = "normal"), "so_htest")
  expect_s3_class(so_lilliefors_test(x_pos, dist = "exponential"), "so_htest")

  dn <- so_dunnett_test(list(x + 0.5, x + 2.0), control = x)
  expect_length(dn$p_values, 2L)
  expect_lt(dn$p_values[2L], 0.05)

  expect_s3_class(so_somers_d(x, x + rnorm(25, sd = 0.5)), "so_htest")
  expect_s3_class(so_chatterjee_xi(x, x^2), "so_htest")

  tab <- matrix(c(20, 10, 8, 22), nrow = 2L, byrow = TRUE)
  or_res <- so_odds_ratio_2x2(tab, alpha = 0.05)
  expect_equal(or_res$odds_ratio, (20 * 22) / (10 * 8), tolerance = 1e-12)

  rr_res <- so_relative_risk_2x2(20, 30, 8, 30, alpha = 0.05)
  expect_equal(rr_res$relative_risk, (20 / 30) / (8 / 30), tolerance = 1e-12)

  for (pm in c("normal", "wilson", "agresti_coull", "beta", "jeffreys")) {
    ci <- so_proportion_confint(15, 40, alpha = 0.05, method = pm)
    expect_lt(ci$lower, 15 / 40)
    expect_gt(ci$upper, 15 / 40)
  }

  pz1 <- so_proportions_ztest(30, 50, value = 0.5)
  pz2 <- so_proportions_ztest(c(30, 18), c(50, 50))
  expect_s3_class(pz1, "so_htest")
  expect_s3_class(pz2, "so_htest")

  tost <- so_tost_ind(rnorm(30, 0.0, 0.5), rnorm(30, 0.05, 0.5), low = -0.5, high = 0.5)
  expect_s3_class(tost$lower_test, "so_htest")
  expect_s3_class(tost$upper_test, "so_htest")
  expect_lt(tost$p_value, 0.05)

  # Agreement & Meta-analysis
  conf_mat <- matrix(c(20, 5, 0, 3, 15, 2, 0, 4, 18), nrow = 3L, byrow = TRUE)
  for (kw in c("unweighted", "linear", "quadratic")) {
    ck <- so_cohens_kappa(conf_mat, weights = kw)
    expect_gt(ck$kappa, 0.6)
  }
  ratings <- matrix(c(
    0, 0, 0, 0, 14,
    0, 2, 6, 4, 2,
    0, 0, 3, 5, 6,
    0, 3, 9, 2, 0,
    2, 2, 8, 1, 1
  ), nrow = 5L, ncol = 5L, byrow = TRUE)
  fk <- so_fleiss_kappa(ratings)
  expect_true(is.finite(fk$kappa) && fk$kappa > 0)

  eff <- c(0.3, 0.5, 0.2, 0.7, 0.4)
  vars <- c(0.04, 0.06, 0.03, 0.08, 0.05)
  for (mm in c("fixed", "dl", "pm", "reml")) {
    ma <- so_meta_analysis(eff, vars, method = mm)
    expect_equal(sum(ma$weights), 1.0, tolerance = 1e-12)
    expect_true(is.finite(ma$effect) && ma$tau2 >= 0)
  }

  # Multiple testing parity vs stats::p.adjust
  pvals <- c(0.001, 0.01, 0.03, 0.045, 0.2, 0.6)
  r_map <- c(
    bonferroni = "bonferroni",
    holm = "holm",
    hochberg = "hochberg",
    hommel = "hommel",
    bh = "BH",
    by = "BY"
  )
  for (nm in names(r_map)) {
    adj <- so_adjust_pvalues(pvals, method = nm, alpha = 0.05)
    expect_equal(adj$adjusted_pvalues, stats::p.adjust(pvals, method = r_map[[nm]]), tolerance = 1e-12)
  }
  expect_length(so_adjust_pvalues(pvals, method = "sidak")$adjusted_pvalues, length(pvals))
  expect_length(so_adjust_pvalues(pvals, method = "holm_sidak")$adjusted_pvalues, length(pvals))
  st_q <- so_adjust_pvalues(pvals, method = "storey", lambda = 0.5)
  expect_true(is.finite(st_q$pi0_hat))

  t_obs <- c(3.2, 1.8, 0.4)
  t_boot <- matrix(abs(rnorm(300L)), nrow = 100L, ncol = 3L)
  rw_p <- so_romano_wolf_stepdown(t_obs, t_boot)
  expect_length(rw_p, 3L)
  expect_true(all(rw_p >= 0 & rw_p <= 1))

  # Entropy & Power transforms
  expect_equal(so_shannon_entropy(c(0.5, 0.5), base = 2), 1.0, tolerance = 1e-12)
  expect_equal(so_shannon_entropy(c(0.5, 0.5), qk = c(0.5, 0.5)), 0.0, tolerance = 1e-12)
  for (em in c("vasicek", "van_es", "ebrahimi", "correa")) {
    expect_true(is.finite(so_differential_entropy(x, method = em)))
  }

  expect_true(is.finite(so_boxcox_llf(x_pos, 0.5)))
  bc <- so_boxcox_transform(x_pos, alpha = 0.05)
  expect_length(bc$transformed, length(x_pos))
  expect_true(is.finite(bc$lambda) && !is.null(bc$conf_int))

  expect_true(is.finite(so_yeojohnson_llf(x, 1.0)))
  yj <- so_yeojohnson_transform(x)
  expect_length(yj$transformed, length(x))
  expect_true(is.finite(yj$lambda))
})

test_that("Phase-2 resampling, experiments, power, conformal & KDE work", {
  set.seed(606)
  x <- rnorm(30, mean = 2.0, sd = 1.0)
  y <- rnorm(30, mean = 3.2, sd = 1.0)

  for (bm in c("percentile", "basic", "bca", "studentized")) {
    b <- so_bootstrap_ci(x, statistic = "mean", n_boot = 200L, method = bm, seed = 42L)
    expect_equal(b$estimate, mean(x), tolerance = 1e-12)
    expect_lt(b$conf_int[1L], b$estimate)
    expect_gt(b$conf_int[2L], b$estimate)
  }

  jk <- so_jackknife(x, statistic = "mean")
  expect_equal(jk$estimate, mean(x), tolerance = 1e-12)
  expect_equal(jk$bias, 0.0, tolerance = 1e-12)
  expect_equal(jk$std_error, stats::sd(x) / sqrt(length(x)), tolerance = 1e-11)

  for (pk in c("two_sample", "paired", "correlation")) {
    expect_s3_class(so_permutation_test(x, y, kind = pk, n_perm = 200L, seed = 11L), "so_htest")
  }

  # Power & sample size parity with base R power.t.test / power.prop.test
  expect_gt(so_statistical_power(0.5, 0.2, alpha = 0.05), 0.7)
  expect_equal(
    so_power_two_sample_mean(30L, delta = 0.5, sigma = 1.0, alpha = 0.05),
    stats::power.t.test(n = 30, delta = 0.5, sd = 1.0, sig.level = 0.05, strict = TRUE)$power,
    tolerance = 1e-6
  )
  n_req <- so_sample_size_two_sample_mean(delta = 0.5, sigma = 1.0, alpha = 0.05, power = 0.8)
  r_n_req <- ceiling(stats::power.t.test(delta = 0.5, sd = 1.0, sig.level = 0.05, power = 0.8, strict = TRUE)$n)
  expect_equal(n_req, as.integer(r_n_req))

  expect_equal(
    so_power_two_proportions(100L, p1 = 0.2, p2 = 0.35, alpha = 0.05),
    stats::power.prop.test(n = 100, p1 = 0.2, p2 = 0.35, sig.level = 0.05, strict = TRUE)$power,
    tolerance = 1e-5
  )
  n_prop <- so_sample_size_two_proportions(p1 = 0.2, p2 = 0.35, alpha = 0.05, power = 0.8)
  r_n_prop <- ceiling(stats::power.prop.test(p1 = 0.2, p2 = 0.35, sig.level = 0.05, power = 0.8, strict = TRUE)$n)
  expect_true(abs(n_prop - r_n_prop) <= 1L)

  lr <- so_sample_size_log_rank(hazard_ratio = 0.7, alpha = 0.05, power = 0.8, event_prob = 0.6)
  expect_gt(lr$required_events, 0L)
  expect_equal(lr$n_treatment + lr$n_control, lr$total_sample_size)

  # CUPED, CUPAC, Ratio metric, mSPRT, Group Sequential
  xc <- rnorm(50)
  xt <- rnorm(50)
  yc <- 2.0 * xc + rnorm(50, sd = 0.5)
  yt <- 0.8 + 2.0 * xt + rnorm(50, sd = 0.5)
  cup <- so_cuped_ab_test(yc, xc, yt, xt)
  expect_s3_class(cup$test, "so_htest")
  expect_gt(cup$variance_reduction_pct, 50)

  cov_all <- cbind(c(xc, xt), rnorm(100))
  lin <- so_cupac_lin_ab_test(c(yc, yt), c(rep(FALSE, 50L), rep(TRUE, 50L)), cov_all)
  expect_s3_class(lin$test, "so_htest")
  expect_gt(lin$variance_reduction_pct, 50)

  rm_res <- so_ratio_metric_ab_test(
    rpois(40, 5), rpois(40, 20) + 1,
    rpois(40, 7), rpois(40, 20) + 1
  )
  expect_s3_class(rm_res$test, "so_htest")
  expect_gt(rm_res$ratio_trt, rm_res$ratio_ctrl)

  ms <- so_msprt_normal(0.4, 1.0, 100L, tau_sq = 0.25, alpha = 0.05)
  expect_true(ms$rejected && ms$always_valid_p < 0.05)
  ms_df <- so_msprt_stream(rnorm(40, mean = 0.5, sd = 1.0), sigma_sq = 1.0, tau_sq = 0.25)
  expect_s3_class(ms_df, "data.frame")
  expect_equal(nrow(ms_df), 40L)

  gs_of <- so_group_sequential_bounds(c(0.5, 1.0), alpha = 0.05, spending = "obrien_fleming")
  gs_pk <- so_group_sequential_bounds(c(0.5, 1.0), alpha = 0.05, spending = "pocock")
  expect_s3_class(gs_of, "data.frame")
  expect_equal(nrow(gs_of), 2L)
  expect_gt(gs_of$z_bound[1L], gs_pk$z_bound[1L])

  # Conformal prediction
  sc <- so_split_conformal_regression(c(1.0, 2.0, 3.0, 4.0, 5.0), c(1.1, 1.8, 3.2, 3.9, 5.1), c(2.5, 4.5), alpha = 0.2)
  expect_length(sc$lower, 2L)
  expect_true(all(sc$lower < sc$upper))

  cqr <- so_cqr_intervals(
    c(1.0, 2.0, 3.0, 4.0, 5.0),
    c(0.8, 1.7, 2.8, 3.6, 4.7),
    c(1.3, 2.3, 3.3, 4.4, 5.3),
    c(2.1, 3.8),
    c(2.9, 4.6),
    alpha = 0.2
  )
  expect_length(cqr$lower, 2L)
  expect_true(all(cqr$lower < cqr$upper))

  jp <- so_jackknife_plus_intervals(
    c(0.2, 0.3, 0.1, 0.4, 0.25),
    matrix(c(2.0, 2.1, 1.9, 2.05, 2.0, 4.0, 4.1, 3.9, 4.05, 4.0), nrow = 2L, byrow = TRUE),
    alpha = 0.2
  )
  expect_length(jp$lower, 2L)
  expect_true(all(jp$lower < jp$upper))

  cal_p <- matrix(c(
    0.8, 0.15, 0.05,
    0.1, 0.7, 0.2,
    0.05, 0.15, 0.8,
    0.6, 0.3, 0.1,
    0.2, 0.6, 0.2
  ), nrow = 5L, ncol = 3L, byrow = TRUE)
  test_p <- matrix(c(0.75, 0.2, 0.05, 0.3, 0.4, 0.3), nrow = 2L, ncol = 3L, byrow = TRUE)
  aps <- so_adaptive_prediction_sets(cal_p, c(0L, 1L, 2L, 0L, 1L), test_p, alpha = 0.2, randomized = FALSE)
  expect_length(aps$sets, 2L)
  aps_r <- so_adaptive_prediction_sets(cal_p, c(0L, 1L, 2L, 0L, 1L), test_p, alpha = 0.2, randomized = TRUE, seed = 9L)
  expect_true(aps_r$randomized)

  # KDE 1D (all 6 kernels + 4 bandwidth rules + exact & FFT) and KDE ND
  for (kk in c("gaussian", "epanechnikov", "triangular", "biweight", "cosine", "uniform")) {
    k1 <- so_kde1d(x, kernel = kk, bw = "silverman", method = "exact", n_grid = 64L)
    expect_s3_class(k1, "so_kde1d")
    expect_equal(k1$kernel, kk)
    expect_gt(k1$bandwidth, 0)
  }
  k_sj <- so_kde1d(x, kernel = "gaussian", bw = "sheather_jones", method = "fft", n_grid = 128L)
  dx <- diff(k_sj$grid[1L:2L])
  area <- sum(k_sj$density) * dx
  expect_equal(area, 1.0, tolerance = 0.05)
  k_fix <- so_kde1d(x, bw = 0.5, method = "exact", grid = c(1.0, 2.0, 3.0))
  expect_equal(k_fix$bandwidth, 0.5, tolerance = 1e-12)
  expect_length(k_fix$density, 3L)

  x2d <- cbind(rnorm(40), rnorm(40))
  q2d <- matrix(c(0, 0, 1, -1), nrow = 2L, byrow = TRUE)
  kn <- so_kdend(x2d, eval_points = q2d, bw = "scott")
  kn_log <- so_kdend(x2d, eval_points = q2d, bw = "scott", log = TRUE)
  expect_s3_class(kn, "so_kdend")
  expect_equal(kn$dim, 2L)
  expect_equal(log(kn$density), kn_log$density, tolerance = 1e-12)
  kn_pt <- so_kdend(x2d, eval_points = c(0, 0), bw = "silverman")
  expect_gt(kn_pt$density, 0)
})
