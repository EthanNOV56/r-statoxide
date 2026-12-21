test_that("Phase 2 causal classical diagnostics and TMLE work cleanly", {
  set.seed(601)
  n <- 300L
  X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L, dimnames = list(NULL, c("x1", "x2", "x3")))
  ps <- plogis(0.7 * X[, 1L] - 0.5 * X[, 2L])
  D <- rbinom(n, 1L, ps)
  Y <- 1.0 + 1.2 * X[, 1L] - 0.8 * X[, 2L] + 2.0 * D + rnorm(n, sd = 0.4)

  bal <- so_covariate_balance_smd(X, D)
  expect_equal(length(bal$smd), 3L)
  expect_equal(bal$max_abs_smd, max(abs(bal$smd)), tolerance = 1e-12)
  expect_gt(abs(bal$smd["x1"]), 0.2)

  w <- ifelse(D == 1L, 1 / ps, 1 / (1 - ps))
  bal_w <- so_covariate_balance_smd(X, D, weights = w)
  expect_lt(bal_w$max_abs_smd, bal$max_abs_smd)

  ov_opt <- so_crump_overlap_mask(ps)
  expect_equal(length(ov_opt$mask), n)
  expect_equal(ov_opt$n_kept + ov_opt$n_trimmed, n)
  expect_true(ov_opt$threshold >= 0 && ov_opt$threshold < 0.5)

  ov_fix <- so_crump_overlap_mask(ps, trim_tol = 0.1)
  expect_equal(ov_fix$threshold, 0.1, tolerance = 1e-12)
  expect_equal(ov_fix$mask, ps >= 0.1 & ps <= 0.9)

  tmle <- so_tmle(Y, D, X, estimand = "ate", n_folds = 5L, seed = 42L)
  expect_s3_class(tmle, "so_causal")
  expect_s3_class(tmle, "so_fit")
  expect_equal(unname(coef(tmle)["ATE"]), 2.0, tolerance = 0.25)
  expect_true(is.finite(tmle$epsilon))
})

test_that("Phase 2 DoubleML PLIV, IIVM, DiD, DiD-CS, SSM, APO, sensitivity bounds, and multiplier bootstrap work", {
  set.seed(602)
  n <- 300L
  X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)

  # 1. DML-PLIV (continuous IV)
  Z <- 0.5 * X[, 1L] + rnorm(n)
  U <- rnorm(n, sd = 0.5)
  D_iv <- 0.9 * Z + 0.4 * X[, 1L] + 0.6 * U + rnorm(n, sd = 0.4)
  Y_iv <- 1.0 + 1.5 * X[, 1L] + 2.5 * D_iv + U
  pliv <- so_dml_pliv(Y_iv, D_iv, Z, X, n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(pliv)), 2.5, tolerance = 0.3)

  # 2. DML-IIVM (binary IV, LATE = 2.0)
  Z_bin <- rbinom(n, 1L, plogis(0.3 * X[, 1L]))
  D_bin <- ifelse(Z_bin == 1L, rbinom(n, 1L, 0.8), rbinom(n, 1L, 0.2))
  Y_late <- 0.5 + 1.0 * X[, 1L] + 2.0 * D_bin + rnorm(n, sd = 0.4)
  iivm <- so_dml_iivm(Y_late, D_bin, Z_bin, X, n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(iivm)["LATE"]), 2.0, tolerance = 0.5)

  # 3. DML-DiD (panel) & sensitivity bounds
  D_did <- rbinom(n, 1L, plogis(0.4 * X[, 1L]))
  y0 <- 1.0 + 0.8 * X[, 1L] + rnorm(n, sd = 0.3)
  y1 <- y0 + 0.5 + 0.4 * X[, 2L] + 3.0 * D_did + rnorm(n, sd = 0.3)
  dd <- so_dml_did(y0, y1, D_did, X, n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(dd)["ATT"]), 3.0, tolerance = 0.25)

  sens_dd <- so_dml_sensitivity_bounds(dd, cf_y = 0.03, cf_d = 0.03, rho = 1.0)
  expect_lt(sens_dd$theta_lower, sens_dd$theta)
  expect_gt(sens_dd$theta_upper, sens_dd$theta)
  expect_gt(sens_dd$rv, 0)

  # 4. DML-DiD-CS (repeated cross-section)
  n_cs <- 400L
  X_cs <- matrix(rnorm(n_cs * 2L), nrow = n_cs, ncol = 2L)
  D_cs <- rbinom(n_cs, 1L, plogis(0.3 * X_cs[, 1L]))
  T_post <- rbinom(n_cs, 1L, 0.5)
  Y_cs <- 1.0 + 0.7 * X_cs[, 1L] + 0.5 * T_post + 2.5 * D_cs * T_post + rnorm(n_cs, sd = 0.4)
  dd_cs <- so_dml_did_cs(Y_cs, D_cs, T_post, X_cs, n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(dd_cs)["ATT"]), 2.5, tolerance = 0.5)

  # 5. DML-SSM (MAR sample selection)
  D_ssm <- rbinom(n, 1L, plogis(0.4 * X[, 1L]))
  S_sel <- rbinom(n, 1L, plogis(1.2 + 0.4 * X[, 2L]))
  Y_ssm <- 1.0 + 0.8 * X[, 1L] + 2.0 * D_ssm + rnorm(n, sd = 0.4)
  Y_ssm[S_sel == 0L] <- NA_real_
  ssm <- so_dml_ssm(Y_ssm, D_ssm, S_sel, X, n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(ssm)["ATE"]), 2.0, tolerance = 0.4)

  # 6. DML-APO (multi-arm) + contrast + simultaneous multiplier bootstrap
  n_apo <- 360L
  X_apo <- matrix(rnorm(n_apo * 2L), nrow = n_apo, ncol = 2L)
  D_apo <- sample(0:2, n_apo, replace = TRUE)
  Y_apo <- 1.0 + 0.6 * X_apo[, 1L] + ifelse(D_apo == 1L, 2.0, ifelse(D_apo == 2L, 4.0, 0.0)) +
    rnorm(n_apo, sd = 0.3)

  apo_all <- so_dml_apo(Y_apo, D_apo, X_apo, treatment_levels = c(0L, 1L, 2L), n_folds = 5L, seed = 42L)
  expect_equal(length(coef(apo_all)), 3L)
  expect_equal(unname(coef(apo_all)), c(1.0, 3.0, 5.0), tolerance = 0.35)

  apo_c <- so_dml_apo_contrast(Y_apo, D_apo, X_apo, level_1 = 2L, level_0 = 0L, n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(apo_c)), 4.0, tolerance = 0.35)

  for (m in c("normal", "rademacher", "wild")) {
    mb <- so_multiplier_bootstrap(apo_all, n_boot = 200L, method = m, level = 0.95, seed = 42L)
    expect_equal(nrow(mb$joint_conf_int), 3L)
    expect_equal(length(mb$romano_wolf_p_values), 3L)
    expect_gt(mb$critical_value, 1.5)
  }
})

test_that("Phase 2 EconML CATE learners, BLP, GATES, Uplift/Qini/AUTOC, and PolicyTree work", {
  set.seed(603)
  n <- 300L
  X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L, dimnames = list(NULL, c("x1", "x2", "x3")))
  X_het <- X[, 1:2, drop = FALSE]
  W <- X[, 3L, drop = FALSE]
  D_cont <- 0.5 * X[, 1L] + rnorm(n, sd = 0.8)
  D_bin <- rbinom(n, 1L, plogis(0.4 * X[, 1L]))
  tau_true <- 1.0 + 2.0 * X[, 1L]
  Y_cont <- 0.6 * X[, 3L] + tau_true * D_cont + rnorm(n, sd = 0.3)
  Y_bin <- 0.6 * X[, 3L] + tau_true * D_bin + rnorm(n, sd = 0.3)

  X_test <- matrix(c(-1, 0, 1, 0, 0, 0), nrow = 3L, ncol = 2L)

  sldml <- so_sparse_linear_dml(Y_cont, D_cont, X_het, w_controls = W, n_folds = 3L, debiased_folds = 3L, seed = 42L)
  expect_s3_class(sldml, "so_sparse_linear_dml")
  expect_equal(unname(coef(sldml)["x1"]), 2.0, tolerance = 0.4)
  sl_pred <- predict(sldml, X_test, se.fit = TRUE)
  expect_true(is.data.frame(sl_pred))
  expect_equal(nrow(sl_pred), 3L)

  npdml <- so_nonparam_dml(Y_cont, D_cont, X_het, w_controls = W, n_folds = 3L, seed = 42L)
  expect_s3_class(npdml, "so_cate")
  expect_equal(length(predict(npdml, X_test)), 3L)

  cfdml <- so_causal_forest_dml(Y_cont, D_cont, X_het, w_controls = W, n_folds = 3L, n_trees = 40L, num_groups = 10L, seed = 42L)
  cf_ci <- predict(cfdml, X_test, se.fit = TRUE)
  expect_true(is.data.frame(cf_ci))
  expect_equal(nrow(cf_ci), 3L)
  expect_true(all(cf_ci$conf_high >= cf_ci$conf_low))

  dr_lin <- so_dr_learner(Y_bin, D_bin, X_het, w_controls = W, final_model = "linear", n_folds = 3L, seed = 42L)
  dr_for <- so_dr_learner(Y_bin, D_bin, X_het, w_controls = W, final_model = "forest", n_folds = 3L, n_trees = 40L, seed = 42L)
  dr_np <- so_dr_learner(Y_bin, D_bin, X_het, w_controls = W, final_model = "ridge", n_folds = 3L, seed = 42L)
  expect_equal(nrow(predict(dr_lin, X_test, se.fit = TRUE)), 3L)
  expect_equal(length(predict(dr_for, X_test)), 3L)
  expect_equal(length(predict(dr_np, X_test)), 3L)

  sl <- so_s_learner(Y_bin, D_bin, X, model_overall = "rf", seed = 42L)
  tl <- so_t_learner(Y_bin, D_bin, X, model_0 = "ridge", model_1 = "ridge", seed = 42L)
  xl <- so_x_learner(Y_bin, D_bin, X, seed = 42L)
  rl <- so_r_learner(Y_cont, D_cont, X, n_folds = 3L, seed = 42L)
  expect_equal(length(predict(sl, X[1:5, ])), 5L)
  expect_equal(length(predict(tl, X[1:5, ])), 5L)
  expect_equal(length(predict(xl, X[1:5, ])), 5L)
  expect_equal(length(predict(rl, X[1:5, ])), 5L)

  # Heterogeneity tests + PolicyTree
  cate_hat <- predict(dr_lin, X_het)
  blp <- so_blp_test(rl$y_tilde, rl$t_tilde, predict(rl, X))
  expect_gt(blp$het_coef, 0.2)
  expect_lt(blp$het_p_value, 0.05)

  gates <- so_gates_test(dr_lin$dr_scores, cate_hat, n_groups = 4L)
  expect_equal(length(gates$group_ates), 4L)
  expect_gt(gates$top_minus_bottom, 0)

  up <- so_uplift_qini_autoc(dr_lin$dr_scores, cate_hat)
  expect_gt(up$autoc, 0)
  expect_equal(length(up$fractions), n)

  pt <- so_policy_tree(X_het, dr_lin$dr_scores, max_depth = 2L, min_leaf_size = 10L)
  expect_s3_class(pt, "so_policy_tree")
  acts <- predict(pt, X_het)
  expect_true(all(acts %in% c(0L, 1L)))
  ev <- so_evaluate_policy(pt, X_het, dr_lin$dr_scores)
  expect_true(is.finite(ev$policy_value))
  expect_gte(ev$policy_value, ev$always_treat_value - 1e-8)
})

test_that("Phase 2 refuters, E-values, and Cinelli-Hazlett sensitivity work", {
  set.seed(604)
  n <- 200L
  X <- matrix(rnorm(n * 2L), nrow = n, ncol = 2L)
  D <- 0.5 * X[, 1L] + rnorm(n)
  Y <- 1.0 + 1.5 * X[, 1L] + 2.5 * D + rnorm(n, sd = 0.4)

  r_pl <- so_placebo_treatment_refuter(Y, D, X, estimator = "ols", n_sims = 20L, seed = 42L)
  expect_equal(r_pl$original_estimate, 2.5, tolerance = 0.2)
  expect_lt(abs(r_pl$refuted_estimate), 0.5)

  r_cc <- so_random_common_cause_refuter(Y, D, X, estimator = "ols", n_sims = 20L, seed = 42L)
  expect_equal(r_cc$refuted_estimate, r_cc$original_estimate, tolerance = 0.05)

  r_sub <- so_data_subset_refuter(Y, D, X, estimator = "ols", subset_fraction = 0.8, n_sims = 20L, seed = 42L)
  expect_true(r_sub$passed)

  r_bs <- so_bootstrap_refuter(Y, D, X, estimator = "ols", n_sims = 20L, seed = 42L)
  expect_true(r_bs$passed)

  r_dum <- so_dummy_outcome_refuter(Y, D, X, estimator = "ols", n_sims = 20L, seed = 42L)
  expect_lt(abs(r_dum$refuted_estimate), 0.5)

  # All 6 E-value scales
  for (sc in c("risk_ratio", "odds_ratio", "odds_ratio_rare", "hazard_ratio", "hazard_ratio_rare", "smd")) {
    est <- if (sc == "smd") 0.5 else 2.5
    ci <- if (sc == "smd") 0.2 else 1.5
    ev <- so_e_value(est, ci_bound = ci, scale = sc)
    expect_gt(ev$e_value_point, 1.0)
    expect_gt(ev$e_value_ci, 1.0)
    expect_equal(ev$scale, sc)
  }

  # Cinelli & Hazlett (2020) sensitivity + covariate benchmarking
  ch <- so_cinelli_hazlett_sensitivity(estimate = 0.5, se = 0.1, df = 100, r2_dz = 0.05, r2_yz_dx = 0.05)
  expect_gt(ch$rv_q, 0.2)
  expect_lt(ch$adjusted_estimate, ch$estimate)

  bm <- so_benchmark_confounder(
    estimate = 0.5, se = 0.1, df = 100,
    r2_dxj = 0.04, r2_yxj_d = 0.06, k_d = 1.0, k_y = 1.0
  )
  expect_gt(bm$r2_dz, 0)
  expect_gt(bm$r2_yz_dx, 0)
  expect_true(is.finite(bm$sensitivity$adjusted_estimate))
})

test_that("Phase 2 multivar PCA variants, GMM score_samples, PLS transform_y work", {
  set.seed(605)
  X <- as.matrix(iris[, 1:4])

  rpca <- so_randomized_pca(X, n_components = 2L, n_oversamples = 4L, n_power_iter = 4L, seed = 42L)
  pca <- so_pca(X, n_components = 2L, standardize = FALSE)
  expect_s3_class(rpca, "so_randomized_pca")
  expect_equal(rpca$singular_values, pca$singular_values, tolerance = 1e-6)
  expect_equal(dim(predict(rpca, X[1:5, ])), c(5L, 2L))
  expect_equal(dim(rpca$inverse_transform(rpca$scores[1:5, ])), c(5L, 4L))

  ppca <- so_probabilistic_pca(X, n_components = 2L)
  expect_s3_class(ppca, "so_probabilistic_pca")
  expect_gt(ppca$noise_variance, 0)
  expect_equal(dim(ppca$covariance()), c(4L, 4L))
  expect_equal(dim(predict(ppca, X[1:5, ])), c(5L, 2L))

  spca <- so_sparse_pca(X, n_components = 2L, alpha = 0.5, max_iter = 200L)
  expect_s3_class(spca, "so_sparse_pca")
  expect_equal(dim(predict(spca, X[1:5, ])), c(5L, 2L))

  gmm <- so_gmm(X, n_components = 2L, seed = 42L)
  ll_vec <- so_gmm_score_samples(gmm, X)
  expect_equal(sum(ll_vec), gmm$log_likelihood, tolerance = 1e-8)
  expect_equal(predict(gmm, X, type = "loglik"), ll_vec, tolerance = 1e-12)

  pls <- so_pls(X[, 1:3], X[, 4L, drop = FALSE], n_components = 2L)
  expect_equal(dim(so_pls_transform(pls, X[1:5, 1:3])), c(5L, 2L))
  expect_equal(dim(so_pls_transform_y(pls, X[1:5, 4L, drop = FALSE])), c(5L, 2L))
})

test_that("Phase 2 multivar copulas (bivariate with h_func/h_inv, Gaussian, Student-t, Vine) work", {
  set.seed(606)
  X <- as.matrix(iris[, 1:3])
  U <- so_pseudo_observations(X)
  expect_equal(dim(U), dim(X))
  expect_true(all(U > 0 & U < 1))

  # BivariateCopula: construct, fit (mle & itau), h_func / h_inv roundtrip
  bc <- so_bivariate_copula("clayton", theta = 2.0)
  expect_s3_class(bc, "so_bivariate_copula")
  u_t <- c(0.2, 0.5, 0.8)
  v_t <- c(0.3, 0.6, 0.7)
  h_vals <- bc$h_func(u_t, v_t)
  u_rec <- bc$h_inv(h_vals, v_t)
  expect_equal(u_rec, u_t, tolerance = 1e-7)
  expect_true(all(bc$pdf(u_t, v_t) > 0))
  expect_equal(dim(bc$sample(20L, seed = 42L)), c(20L, 2L))

  bc_fit <- so_fit_bivariate_copula(U[, 1L], U[, 2L], family = "gumbel", method = "mle")
  expect_equal(bc_fit$family, "gumbel")
  bc_itau <- so_fit_bivariate_copula(U[, 1L], U[, 2L], family = "frank", method = "itau")
  expect_equal(bc_itau$family, "frank")

  # GaussianCopula & StudentTCopula
  gc <- so_gaussian_copula(u = U)
  expect_equal(gc$dim, 3L)
  expect_equal(length(gc$log_pdf(U[1:5, ])), 5L)
  expect_equal(sum(gc$log_pdf(U)), gc$total_log_likelihood(U), tolerance = 1e-8)
  expect_equal(dim(gc$sample(15L, seed = 42L)), c(15L, 3L))

  tc <- so_student_t_copula(u = U)
  expect_equal(tc$dim, 3L)
  expect_gt(tc$df, 0)
  expect_equal(dim(tc$sample(15L, seed = 42L)), c(15L, 3L))

  # VineCopula (R-Vine, C-Vine, D-Vine)
  for (st in c("rvine", "cvine", "dvine")) {
    vc <- so_vine_copula(U, structure = st, criterion = "aic", families = c("gaussian", "clayton", "gumbel"))
    expect_equal(vc$structure, st)
    expect_equal(vc$dim, 3L)
    expect_equal(dim(vc$sample(10L, seed = 42L)), c(10L, 3L))
  }
})

test_that("Phase 2 multivar EVT, Henze-Zirkler, and high-dimensional covariance estimators work", {
  set.seed(607)
  # GEV on block maxima
  blocks <- replicate(80L, max(rnorm(50L)))
  gev_mle <- so_gev_fit(blocks, method = "mle")
  gev_pwm <- so_gev_fit(blocks, method = "pwm")
  expect_s3_class(gev_mle, "so_gev")
  expect_gt(gev_mle$scale, 0)
  expect_gt(gev_pwm$scale, 0)
  rl <- gev_mle$return_level(20, level = 0.95)
  expect_true(rl$ci_lower < rl$level && rl$level < rl$ci_upper)
  rl_prof <- gev_mle$profile_return_level_ci(blocks, 20, level = 0.95)
  expect_true(rl_prof$ci_lower < rl_prof$level && rl_prof$level < rl_prof$ci_upper)

  # GPD + MRL + Hill + Pickands on heavy-tailed Pareto draws
  u_unif <- runif(400L)
  pareto_x <- (1 - u_unif)^(-1 / 2.5)
  gpd_mle <- so_gpd_fit(pareto_x, threshold = 1.5, method = "mle")
  gpd_mom <- so_gpd_fit(pareto_x, threshold = 1.5, method = "mom")
  expect_gt(gpd_mle$scale, 0)
  expect_gt(gpd_mom$scale, 0)
  rl_gpd <- gpd_mle$return_level(100)
  expect_gt(rl_gpd$level, 1.5)

  mrl <- so_mean_residual_life(pareto_x, thresholds = c(1.2, 1.5, 2.0))
  expect_true(is.data.frame(mrl))
  expect_equal(nrow(mrl), 3L)

  hill <- so_hill_estimator(pareto_x, k = 60L)
  expect_gt(hill$gamma, 0)
  expect_gt(hill$tail_alpha, 0)

  pick <- so_pickands_estimator(pareto_x, k = 40L)
  expect_true(is.finite(pick$gamma))

  # Henze-Zirkler, EWMA, OAS, Ledoit-Wolf (ddof, low-rank, pairwise-NaN), sample_cov_low_rank
  X_norm <- matrix(rnorm(120L * 4L), nrow = 120L, ncol = 4L)
  hz <- so_henze_zirkler_test(X_norm)
  expect_true(hz$p_value >= 0 && hz$p_value <= 1)

  ew <- so_ewma_cov(X_norm, half_life = 20, diag_shrinkage = 0.1)
  expect_equal(dim(ew), c(4L, 4L))

  oas <- so_oas_cov(X_norm)
  expect_true(oas$shrinkage >= 0 && oas$shrinkage <= 1)

  lw1 <- so_ledoit_wolf(X_norm, ddof = 1L)
  lr_lw <- so_ledoit_wolf_low_rank(X_norm, ddof = 1L)
  cov_recon <- crossprod(lr_lw$factor) + diag(lr_lw$diag_shift, 4L)
  expect_equal(unname(cov_recon), unname(lw1$covariance), tolerance = 1e-10)

  B_samp <- so_sample_cov_low_rank(X_norm, ddof = 1L)
  expect_equal(unname(crossprod(B_samp)), unname(stats::cov(X_norm)), tolerance = 1e-10)

  X_na <- X_norm
  X_na[1L, 1L] <- NA_real_
  X_na[2L, 3L] <- NA_real_
  lw_na <- so_ledoit_wolf_pairwise_nan(X_na, min_periods = 10L, ddof = 1L, low_overlap = "zero_off_diag")
  expect_equal(dim(lw_na$covariance), c(4L, 4L))
  expect_true(all(is.finite(lw_na$covariance)))
})
