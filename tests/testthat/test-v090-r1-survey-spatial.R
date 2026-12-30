# Comprehensive tests for Batch R-1 (v0.9.0):
# - so-dist (Truncated, Censored, Mixture distributions)
# - so-infer (TwoWayCluster + psd_policy, compare_inference, EstimateVec, RubinPool)
# - so-survey (complex survey designs, linearization, replicates, calibration,
#              descriptive estimators, survey GLM/KM/CoxPH, Fay-Herriot SAE, AutoInfer interop)
# - so-spatial (weights, log-det, ESDA, LM diagnostics, SLX/SAR/SDM/SEM/SARAR/GM,
#               LeSage-Pace impacts, GWR/MGWR, variograms, Ordinary/Universal Kriging,
#               2D triangular mesh + FEM SPDE Matern, Track 4 Ripley K/L, PCF g, CSR envelopes)

# ==============================================================================
# 1. so-dist: Truncated, Censored, Mixture
# ==============================================================================

test_that("so-dist Truncated, Censored, and Mixture distributions work end-to-end", {
  # Truncated normal in standard region
  tr <- so_eval_truncated("normal", list(mean = 0, sd = 1), lo = 0, hi = 2, x = c(-0.5, 0.5, 1.5, 2.5))
  expect_equal(tr$pdf[1], 0)
  expect_equal(tr$pdf[4], 0)
  expect_true(all(tr$pdf[2:3] > 0))
  expect_equal(tr$cdf[1], 0)
  expect_equal(tr$cdf[4], 1)
  expect_true(tr$mean > 0 && tr$mean < 2)
  expect_true(tr$variance > 0)

  # Far-tail truncated normal [40, 45] (numerical stability under tail overflow)
  tr_tail <- so_eval_truncated("normal", list(mean = 0, sd = 1), lo = 40, hi = 45, x = c(40.1, 41.0))
  expect_true(all(is.finite(tr_tail$pdf)))
  expect_true(all(tr_tail$pdf > 0))
  samp_tr <- so_sample_truncated("normal", list(mean = 0, sd = 1), lo = 40, hi = 45, n = 200L, seed = 101L)
  expect_length(samp_tr, 200L)
  expect_true(all(samp_tr >= 40 & samp_tr <= 45))

  # Censored normal with boundary probability atoms
  cen <- so_eval_censored(
    "normal",
    list(mean = 0, sd = 1),
    x = c(-1, 0, 1),
    lo = -1,
    hi = 1,
    probs = c(0.05, 0.5, 0.95)
  )
  expect_true(cen$cdf[1] > 0.1 && cen$cdf[1] < 0.2)
  expect_equal(cen$cdf[3], 1, tolerance = 1e-12)
  expect_equal(cen$ppf[1], -1)
  expect_equal(cen$ppf[3], 1)
  samp_cen <- so_sample_censored("normal", list(mean = 0, sd = 1), n = 200L, lo = -1, hi = 1, seed = 102L)
  expect_length(samp_cen, 200L)
  expect_true(all(samp_cen >= -1 & samp_cen <= 1))

  # Gaussian mixture: exact first two moments
  comps <- list(
    list(name = "normal", params = list(mean = -2, sd = 1)),
    list(name = "normal", params = list(mean = 4, sd = 2))
  )
  mix <- so_eval_mixture(comps, weights = c(0.25, 0.75), x = c(-2, 1, 4), probs = c(0.1, 0.5, 0.9))
  expected_mean <- 0.25 * (-2) + 0.75 * 4
  expected_var <- 0.25 * (1 + (-2 - expected_mean)^2) + 0.75 * (4 + (4 - expected_mean)^2)
  expect_equal(mix$mean, expected_mean, tolerance = 1e-10)
  expect_equal(mix$variance, expected_var, tolerance = 1e-10)
  expect_true(all(diff(mix$cdf) > 0))
  samp_mix <- so_sample_mixture(comps, weights = c(0.25, 0.75), n = 300L, seed = 103L)
  expect_length(samp_mix, 300L)
  expect_true(all(is.finite(samp_mix)))

  # Generic so_eval_continuous dispatch also works for truncated/censored/mixture
  tr_gen <- so_eval_continuous(
    "truncated",
    list(base_name = "normal", base_params = list(mean = 0, sd = 1), lo = 0, hi = 2),
    x = c(0.5, 1.5)
  )
  expect_equal(tr_gen$pdf, tr$pdf[2:3], tolerance = 1e-12)
})

# ==============================================================================
# 2. so-infer: TwoWayCluster, compare_inference, EstimateVec, RubinPool
# ==============================================================================

test_that("so-infer TwoWayCluster, compare_inference, EstimateVec, and RubinPool work", {
  set.seed(2025)
  n <- 120L
  firm <- rep(1:15, each = 8L)
  year <- rep(1:8, times = 15L)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1.5 + 2.0 * x1 - 0.8 * x2 + rnorm(n, sd = 0.7)
  df <- data.frame(id = seq_len(n), y = y, x1 = x1, x2 = x2, firm = firm, year = year)

  samp <- so_infer_sample(df, unit = "id", cluster = "firm", second_cluster = "year")
  expect_s3_class(samp, "so_infer_sample")

  ols <- so_infer_fit_ols(samp, "y ~ x1 + x2")
  est_x1 <- so_infer_stage_term(ols, "x1")
  est_x2 <- so_infer_stage_term(ols, "x2")

  # Two-way cluster inference (Cameron-Gelbach-Miller)
  tw_clip <- so_infer_infer(est_x1, vcov = "two_way_cluster", psd_policy = "clip_zero")
  expect_true(is.finite(tw_clip$std_error) && tw_clip$std_error > 0)

  # compare_inference across multiple VCOVs
  cmp <- so_infer_compare(
    est_x1,
    vcovs = list(
      list(vcov = "hc0"),
      list(vcov = "cr0"),
      list(vcov = "two_way_cluster", psd_policy = "clip_zero")
    ),
    format = "list"
  )
  expect_s3_class(cmp, "so_infer_comparison")
  expect_equal(cmp$schema_version, 2L)
  expect_true(length(cmp$entries) >= 3L)

  cmp_json <- so_infer_compare(
    est_x1,
    vcovs = list(list(vcov = "hc0"), list(vcov = "two_way_cluster")),
    format = "json"
  )
  expect_true(is.character(cmp_json) && nzchar(cmp_json))

  # EstimateVec: vcov, confint, joint Wald, simultaneous CI, linear contrast, summary
  ev <- so_infer_estimate_vec(list(est_x1, est_x2), names = c("x1", "x2"))
  expect_s3_class(ev, "so_infer_estimate_vec")
  expect_equal(length(coef(ev)), 2L)
  expect_equal(names(coef(ev)), c("x1", "x2"))

  V <- vcov(ev, vcov = "two_way_cluster", psd_policy = "clip_zero")
  expect_true(is.matrix(V) && all(dim(V) == c(2L, 2L)))

  w_test <- so_infer_wald_test(ev, vcov = "hc0")
  expect_true(is.finite(w_test$statistic) && w_test$statistic > 50)
  expect_true(isTRUE(w_test$p_value_underflow) || (!is.null(w_test$p_value) && w_test$p_value < 1e-4))
  expect_true(is.finite(w_test$log_p_value) && w_test$log_p_value < log(1e-4))

  sim_ci <- so_infer_simultaneous_ci(ev, vcov = "hc0", n_draws = 400L, seed = 42L)
  expect_true(is.matrix(sim_ci$conf_int) && nrow(sim_ci$conf_int) == 2L)

  lin <- so_infer_linear_contrast(ev, weights = c(1, -1), label = "x1_minus_x2")
  expect_s3_class(lin, "so_infer_estimate")

  ci_mat <- confint(ev, vcov = "hc0", simultaneous = FALSE)
  expect_true(is.matrix(ci_mat) && all(dim(ci_mat) == c(2L, 2L)))
  s_ev <- summary(ev)
  expect_s3_class(s_ev, "summary.so_infer_estimate_vec")

  # RubinPool: scalar, estimates, multivar, estimate_vecs, D1, D2
  q_vals <- c(1.0, 1.2, 0.9, 1.1, 1.05)
  u_vals <- c(0.04, 0.05, 0.04, 0.045, 0.042)
  r_sc <- so_pool_rubin(q = q_vals, u = u_vals, df_com = 117)
  expect_s3_class(r_sc, "so_rubin_scalar")
  expect_equal(r_sc$pooled_estimate, mean(q_vals), tolerance = 1e-12)
  expect_true(r_sc$total_var > r_sc$within_var)

  # Multivariate Rubin pooling + Li-Raghunathan-Rubin D1 + Meng-Rubin D2
  imp_est <- list(c(1.0, -0.5), c(1.1, -0.4), c(0.95, -0.55), c(1.05, -0.48))
  imp_v <- list(
    matrix(c(0.04, 0.005, 0.005, 0.03), 2, 2),
    matrix(c(0.045, 0.004, 0.004, 0.032), 2, 2),
    matrix(c(0.038, 0.006, 0.006, 0.029), 2, 2),
    matrix(c(0.042, 0.005, 0.005, 0.031), 2, 2)
  )
  r_mv <- so_pool_rubin_multivar(imp_est, imp_v, names = c("b1", "b2"), df_com = 100)
  expect_s3_class(r_mv, "so_rubin_multivar")
  expect_length(r_mv$pooled_estimate, 2L)

  d1 <- so_pool_rubin_d1(r_mv, null = c(0, 0))
  expect_true(is.finite(d1$statistic) && d1$p_value < 0.01)

  d1_c <- so_pool_rubin_d1_contrast(r_mv, contrast_mat = matrix(c(1, -1), nrow = 1L), c0 = 0)
  expect_true(is.finite(d1_c$statistic))

  d2 <- so_pool_rubin_d2(c(12.5, 14.1, 11.8, 13.2), k = 2L)
  expect_true(is.finite(d2$statistic) && d2$p_value < 0.05)

  # Pool directly from AutoInfer Estimate / EstimateVec objects
  est_list <- lapply(1:3, function(m) {
    df_m <- df
    df_m$y <- df_m$y + rnorm(n, sd = 0.05)
    s_m <- so_infer_sample(df_m, unit = "id")
    fit_m <- so_infer_fit_ols(s_m, "y ~ x1 + x2")
    so_infer_stage_term(fit_m, "x1")
  })
  r_est <- so_pool_rubin_estimates(est_list, vcov = "hc0")
  expect_s3_class(r_est, "so_rubin_scalar")
  expect_true(abs(r_est$pooled_estimate - 2.0) < 0.4)

  ev_list <- lapply(1:3, function(m) {
    df_m <- df
    df_m$y <- df_m$y + rnorm(n, sd = 0.05)
    s_m <- so_infer_sample(df_m, unit = "id")
    fit_m <- so_infer_fit_ols(s_m, "y ~ x1 + x2")
    so_infer_estimate_vec(list(
      x1 = so_infer_stage_term(fit_m, "x1"),
      x2 = so_infer_stage_term(fit_m, "x2")
    ))
  })
  r_ev <- so_pool_rubin_estimate_vecs(ev_list, vcov = "hc0")
  expect_s3_class(r_ev, "so_rubin_multivar")
  d2_ev <- so_pool_rubin_d2_estimate_vecs(ev_list, vcov = "hc0")
  expect_true(is.finite(d2_ev$statistic) && d2_ev$p_value < 0.01)
})

# ==============================================================================
# 3. so-survey: Complex Survey Designs, Replicates, Calibration, GLM, Survival, SAE
# ==============================================================================

test_that("so-survey designs, descriptive estimators, linearization, and replicates work", {
  set.seed(303)
  n <- 80L
  strata <- rep(1:4, each = 20L)
  psu <- rep(1:16, each = 5L)
  weights <- rep(c(10, 12, 15, 20), each = 20L)
  fpc_n <- rep(c(200, 240, 300, 400), each = 20L)
  x <- rnorm(n, mean = 5, sd = 1.5)
  y <- 10 + 1.5 * x + rnorm(n, sd = 1.2)
  denom <- abs(x) + 2

  des <- so_survey_design(
    n_obs = n,
    ids = psu,
    strata = strata,
    weights = weights,
    fpc = fpc_n,
    lonely_psu = "adjust"
  )
  expect_s3_class(des, "so_survey_design")
  expect_equal(des$n_obs, n)

  des_srs <- so_survey_srs(n_obs = n)
  expect_s3_class(des_srs, "so_survey_design")

  # Descriptive estimators
  m_res <- so_svy_mean(des, y)
  expect_s3_class(m_res, "so_survey_estimate")
  expect_true(is.finite(coef(m_res)) && m_res$std_errors > 0)

  t_res <- so_svy_total(des, y)
  expect_equal(unname(coef(t_res)), sum(weights * y), tolerance = 1e-8)

  r_res <- so_svy_ratio(des, y, denom)
  expect_equal(unname(coef(r_res)), sum(weights * y) / sum(weights * denom), tolerance = 1e-8)

  q_res <- so_svy_quantile(des, y, probs = c(0.25, 0.5, 0.75))
  expect_s3_class(q_res, "so_survey_quantile")
  expect_true(all(diff(q_res$quantiles) >= 0))

  # Domain subsetting (preserving full-sample variance structure)
  sub_des <- so_svy_subset(des, x > 4.5)
  m_sub <- so_svy_mean(sub_des, y)
  expect_true(is.finite(coef(m_sub)) && m_sub$std_errors > 0)

  # Taylor linearization + contrast + AutoInfer interop
  scores <- cbind(mean_y = (y - coef(m_res)) / sum(weights), mean_x = (x - mean(x)) / sum(weights))
  tv <- so_svy_taylor_vcov(des, scores)
  expect_true(is.matrix(tv) && all(dim(tv) == c(2L, 2L)))

  lin <- so_svy_infer_linearized(des, estimates = c(coef(m_res), mean(x)), scores = scores, names = c("y", "x"))
  expect_s3_class(lin, "so_survey_linearized")
  con <- so_svy_linear_contrast(lin, des, contrast = c(1, -1), label = "diff")
  expect_s3_class(con, "so_survey_linearized")
  expect_true(is.finite(coef(con)) && con$std_errors > 0)

  samp <- so_infer_sample(data.frame(id = seq_len(n), y = y, x = x), unit = "id")
  ev_svy <- so_svy_to_infer(m_res, samp)
  expect_s3_class(ev_svy, "so_infer_estimate_vec")

  # Replicate designs (JKn + Rao-Wu bootstrap)
  rep_jkn <- so_replicate_design(des, method = "jkn")
  expect_s3_class(rep_jkn, "so_replicate_design")
  rm_jkn <- so_svy_mean(rep_jkn, y)
  expect_s3_class(rm_jkn, "so_replicate_estimate")
  expect_equal(unname(coef(rm_jkn)), unname(coef(m_res)), tolerance = 1e-10)

  rep_boot <- so_replicate_design(des, method = "rao_wu_bootstrap", n_replicates = 40L, seed = 7L)
  expect_equal(rep_boot$n_replicates, 40L)
})

test_that("so-survey calibration (post-stratification, raking, GREG), GLM, KM, CoxPH, and Fay-Herriot work", {
  set.seed(404)
  n <- 80L
  strata <- rep(1:4, each = 20L)
  psu <- rep(1:16, each = 5L)
  weights <- rep(10, n)
  des <- so_survey_design(n_obs = n, ids = psu, strata = strata, weights = weights)
  rep_des <- so_replicate_design(des, method = "jkn")

  # Post-stratification (exact margin totals)
  post_grp <- rep(1:2, times = n / 2L)
  pop_tot <- c(500, 700)
  des_ps <- so_svy_post_stratify(des, post_grp, pop_tot)
  expect_equal(
    as.numeric(tapply(des_ps$weights, post_grp, sum)),
    pop_tot,
    tolerance = 1e-8
  )

  rep_ps <- so_svy_post_stratify_replicates(rep_des, post_grp, pop_tot)
  expect_s3_class(rep_ps, "so_replicate_design")

  # Raking
  g1 <- rep(1:2, each = n / 2L)
  g2 <- rep(1:2, times = n / 2L)
  margins <- list(
    list(strata = g1, pop_totals = c(600, 600)),
    list(strata = g2, pop_totals = c(550, 650))
  )
  des_rk <- so_svy_rake(des, margins)
  expect_equal(sum(des_rk$weights), 1200, tolerance = 1e-6)
  rep_rk <- so_svy_rake_replicates(rep_des, margins)
  expect_s3_class(rep_rk, "so_replicate_design")

  # GREG calibration
  x_aux <- cbind(1, rnorm(n))
  aux_tot <- c(1200, 50)
  des_gr <- so_svy_calibrate_greg(des, x_aux, aux_tot, cal_fun = "raking")
  expect_equal(as.numeric(crossprod(des_gr$weights, x_aux)), aux_tot, tolerance = 1e-6)
  rep_gr <- so_svy_calibrate_greg_replicates(rep_des, x_aux, aux_tot, cal_fun = "linear")
  expect_s3_class(rep_gr, "so_replicate_design")

  # Survey GLM (matrix & formula) + Rao-Scott test + predict
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y_lin <- 1.0 + 2.0 * x1 - 0.5 * x2 + rnorm(n, sd = 0.8)
  X <- cbind(Intercept = 1, x1 = x1, x2 = x2)
  glm_fit <- so_svy_glm(des, X, y_lin, family = "gaussian")
  expect_s3_class(glm_fit, "so_survey_glm")
  expect_equal(length(coef(glm_fit)), 3L)
  expect_length(predict(glm_fit, X, type = "response"), n)

  rs_test <- so_svy_rao_scott_test(glm_fit, des, X, y_lin, c(2L, 3L))
  expect_true(is.finite(rs_test$statistic) && rs_test$p_value < 0.01)

  df_glm <- data.frame(y = y_lin, x1 = x1, x2 = x2)
  glm_f <- so_svy_glm_formula(des, y ~ x1 + x2, df_glm, family = "gaussian")
  expect_equal(unname(coef(glm_f)), unname(coef(glm_fit)), tolerance = 1e-8)

  # Survey KM + CoxPH
  time <- rexp(n, rate = exp(0.3 * x1))
  event <- rbinom(n, 1, 0.75) == 1
  km_fit <- so_svy_km(des, time, event)
  expect_s3_class(km_fit, "so_survey_km")
  expect_true(all(km_fit$survival >= 0 & km_fit$survival <= 1))

  cox_fit <- so_svy_coxph(des, cbind(x1 = x1, x2 = x2), time, event)
  expect_s3_class(cox_fit, "so_survey_coxph")
  expect_length(predict(cox_fit, cbind(x1 = x1, x2 = x2), type = "risk"), n)

  # Fay-Herriot Small Area Estimation
  m_areas <- 20L
  X_area <- cbind(Intercept = 1, cov = seq(-1, 1, length.out = m_areas))
  D_var <- rep(0.5, m_areas)
  y_direct <- as.numeric(X_area %*% c(10, 2)) + rnorm(m_areas, sd = sqrt(1.0 + D_var))
  fh <- so_sae_fay_herriot(y_direct, X_area, D_var, method = "reml")
  expect_s3_class(fh, "so_fay_herriot")
  expect_length(fh$eblup, m_areas)
  expect_true(all(fh$mse > 0))
})

# ==============================================================================
# 4. so-spatial: Weights, Log-Det, ESDA, Econometrics, GWR/MGWR, Kriging, SPDE, Point Process
# ==============================================================================

test_that("so-spatial weights, log_det, and all 7 ESDA functions work", {
  w_grid <- so_spatial_weights_grid(5L, 5L, contiguity = "queen", style = "row")
  expect_s3_class(w_grid, "so_spatial_weights")
  expect_equal(w_grid$n, 25L)
  expect_true(w_grid$is_symmetric_similar)

  W_dense <- as.matrix(w_grid)
  expect_equal(dim(W_dense), c(25L, 25L))

  w_bin <- so_spatial_weights_standardize(w_grid, style = "binary")
  expect_equal(w_bin$style, "binary")
  w_self <- so_spatial_weights_self(w_bin, self_weight = 1.0)
  expect_false(w_self$has_zero_diag)

  # Polygon contiguity (2x2 unit squares)
  mk_sq <- function(x0, y0) {
    matrix(c(x0, x0 + 1, x0 + 1, x0, x0, y0, y0, y0 + 1, y0 + 1, y0), ncol = 2L)
  }
  rings <- list(mk_sq(0, 0), mk_sq(1, 0), mk_sq(0, 1), mk_sq(1, 1))
  w_poly <- so_spatial_weights_polygons(rings, contiguity = "rook", style = "binary")
  expect_equal(w_poly$n, 4L)
  expect_equal(w_poly$nnz, 8L)

  # KNN, Distance band, IDW, CSR
  coords <- as.matrix(expand.grid(x = 1:5, y = 1:5))
  w_knn <- so_spatial_weights_knn(coords, k = 4L, symmetry = "union", style = "row")
  expect_equal(w_knn$n, 25L)
  w_db <- so_spatial_weights_distance_band(coords, d_min = 0, d_max = 1.5, style = "row")
  expect_equal(w_db$n, 25L)
  w_idw <- so_spatial_weights_idw(coords, alpha = 1.5, cutoff = 2.0, style = "row")
  expect_equal(w_idw$n, 25L)
  w_csr <- so_spatial_weights_csr(4L, c(0L, 1L, 2L, 3L, 4L), c(1L, 0L, 3L, 2L), c(1, 1, 1, 1), style = "row")
  expect_equal(w_csr$n, 4L)

  # Spatial lag & transpose
  v <- seq_len(25L) * 1.0
  expect_equal(so_spatial_lag(w_grid, v), as.numeric(W_dense %*% v), tolerance = 1e-12)
  expect_equal(so_spatial_lag_transpose(w_grid, v), as.numeric(crossprod(W_dense, v)), tolerance = 1e-12)

  # spatial_log_det (exact sparse vs dense eigenvalues)
  ld_auto <- so_spatial_log_det(w_grid, rho = 0.5, method = "auto")
  ld_eig <- so_spatial_log_det(w_grid, rho = 0.5, method = "exact_dense_eig")
  expect_equal(ld_auto$log_det, ld_eig$log_det, tolerance = 1e-8)
  expect_equal(ld_auto$derivative, ld_eig$derivative, tolerance = 1e-8)

  # ESDA on smooth spatial gradient
  z <- coords[, 1] + coords[, 2]
  mi <- so_moran_i(z, w_grid, permutations = 49L, seed = 42L)
  expect_s3_class(mi, "so_moran")
  expect_true(mi$statistic > 0.4 && mi$p_value < 0.01)

  lisa <- so_local_moran_lisa(z, w_grid, permutations = 49L, seed = 42L)
  expect_s3_class(lisa, "so_lisa")
  expect_length(lisa$local_i, 25L)

  bv <- so_bivariate_moran(z, z + 0.1 * coords[, 1], w_grid, permutations = 49L, seed = 42L)
  expect_true(bv$statistic > 0.4)

  gc <- so_geary_c(z, w_grid, permutations = 49L, seed = 42L)
  expect_s3_class(gc, "so_geary")
  expect_true(gc$statistic < 0.6)

  gg <- so_getis_ord_g(z + 5, w_bin, permutations = 49L, seed = 42L)
  expect_s3_class(gg, "so_getis_ord_g")
  expect_true(is.finite(gg$z_score))

  gi <- so_getis_ord_gi_star(z + 5, w_bin, star = TRUE, permutations = 49L, seed = 42L)
  expect_s3_class(gi, "so_getis_ord_local")
  expect_length(gi$z_scores, 25L)

  jc <- so_join_counts(z > median(z), w_bin, sampling = "non_free", permutations = 49L, seed = 42L)
  expect_s3_class(jc, "so_join_counts")
  expect_true(jc$bb$observed > jc$bb$expected)
})

test_that("so-spatial econometrics (LM, SLX, SAR, SDM, SEM, SARAR, GM, impacts, AutoInfer) work", {
  set.seed(505)
  w <- so_spatial_weights_grid(6L, 6L, contiguity = "rook", style = "row")
  n <- w$n
  W <- as.matrix(w)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  X <- cbind(Intercept = 1, x1 = x1, x2 = x2)
  eps <- rnorm(n, sd = 0.5)
  # SAR DGP: y = (I - 0.5 W)^{-1} (1 + 2 x1 - x2 + eps)
  y <- as.numeric(solve(diag(n) - 0.5 * W, 1 + 2 * x1 - x2 + eps))
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  lm_diag <- so_spatial_lm_tests(y, X, w)
  expect_s3_class(lm_diag, "so_spatial_lm_tests")
  expect_true(lm_diag$lm_lag$p_value < 0.05)

  slx <- so_slx(y, X, w)
  expect_s3_class(slx, "so_slx")
  expect_length(predict(slx, X, w), n)
  slx_f <- so_slx_formula(y ~ x1 + x2, df, w)
  expect_equal(unname(coef(slx_f)), unname(coef(slx)), tolerance = 1e-8)

  sar <- so_sar(y, X, w)
  expect_s3_class(sar, "so_sar")
  expect_true(abs(sar$rho - 0.5) < 0.25)
  expect_length(predict(sar, X, w), n)
  imp_sar <- so_spatial_impacts(sar, w, n_sim = 100L, seed = 42L)
  expect_s3_class(imp_sar, "so_spatial_impacts")
  expect_equal(imp_sar$direct + imp_sar$indirect, imp_sar$total, tolerance = 1e-10)

  sdm <- so_sdm(y ~ x1 + x2, data = df, weights = w)
  expect_s3_class(sdm, "so_sdm")
  imp_sdm <- so_spatial_impacts(sdm, w, n_sim = 100L, seed = 42L)
  expect_s3_class(imp_sdm, "so_spatial_impacts")

  sem <- so_spatial_sem(y, X, w)
  expect_s3_class(sem, "so_spatial_sem")
  expect_length(predict(sem, X), n)

  sarar <- so_sarar(y, X, w_lag = w)
  expect_s3_class(sarar, "so_sarar")
  expect_length(predict(sarar, X, w), n)

  gm <- so_spatial_gm(y, X, w, method = "combo_gstsls")
  expect_s3_class(gm, "so_spatial_gm")
  expect_length(predict(gm, X, w), n)

  # AutoInfer 2.0 integration
  samp <- so_infer_sample(cbind(id = seq_len(n), df), unit = "id")
  ev_sar <- so_spatial_to_infer(sar, samp)
  expect_s3_class(ev_sar, "so_infer_estimate_vec")
  expect_true(is.matrix(vcov(ev_sar, vcov = "hc0")))
})

test_that("so-spatial GWR, MGWR, Geostatistics (Variogram + Kriging), FEM SPDE, and Point Processes work", {
  set.seed(606)
  coords <- as.matrix(expand.grid(u = seq(0, 1, length.out = 7L), v = seq(0, 1, length.out = 7L)))
  n <- nrow(coords)
  x1 <- rnorm(n)
  beta1 <- 1 + 2 * coords[, 1]
  y <- 0.5 + beta1 * x1 + rnorm(n, sd = 0.25)
  X <- cbind(Intercept = 1, x1 = x1)

  # GWR & MGWR
  gwr <- so_gwr(y, X, coords, kernel = "bisquare", adaptive = TRUE)
  expect_s3_class(gwr, "so_gwr")
  expect_equal(dim(gwr$params), c(n, 2L))
  expect_length(predict(gwr, X[1:5, , drop = FALSE], coords[1:5, , drop = FALSE]), 5L)

  mgwr <- so_mgwr(y, X, coords, kernel = "bisquare", adaptive = TRUE, max_iter = 40L)
  expect_s3_class(mgwr, "so_mgwr")
  expect_length(mgwr$bandwidths, 2L)

  # Geostatistics: empirical variogram, parametric fit, Ordinary & Universal Kriging + Dubrule LOO-CV
  z_field <- sin(pi * coords[, 1]) + 0.5 * coords[, 2] + rnorm(n, sd = 0.1)
  emp_vgm <- so_empirical_variogram(coords, z_field, n_bins = 10L, estimator = "matheron")
  expect_s3_class(emp_vgm, "so_empirical_variogram")

  fit_vgm <- so_fit_variogram(emp_vgm, model = "exponential")
  expect_s3_class(fit_vgm, "so_variogram_fit")
  v_known <- so_variogram("matern", nugget = 0.05, partial_sill = 1.0, range = 0.4, nu = 1.5)
  expect_equal(so_variogram_eval(v_known, 0, "correlation"), 1, tolerance = 1e-12)

  ok <- so_ordinary_kriging(coords, z_field, v_known)
  expect_s3_class(ok, "so_ordinary_kriging")
  q_pts <- matrix(c(0.25, 0.75, 0.3, 0.8), ncol = 2L)
  ok_pred <- predict(ok, q_pts)
  expect_length(ok_pred$mean, 2L)
  expect_true(all(ok_pred$variance >= 0))
  ok_cv <- so_kriging_loo_cv(ok)
  expect_s3_class(ok_cv, "so_kriging_loo_cv")
  expect_true(is.finite(ok_cv$rmse) && ok_cv$rmse > 0)

  uk <- so_universal_kriging(coords, z_field, v_known, degree = 1L)
  expect_s3_class(uk, "so_universal_kriging")
  uk_pred <- predict(uk, q_pts)
  expect_length(uk_pred$mean, 2L)
  uk_cv <- so_kriging_loo_cv(uk)
  expect_true(is.finite(uk_cv$rmse))

  # 2D Triangular Mesh & FEM SPDE Matern (nu = 1)
  mesh <- so_triangular_mesh_grid(6L, 6L, x_bounds = c(0, 1), y_bounds = c(0, 1))
  expect_s3_class(mesh, "so_triangular_mesh")
  expect_equal(mesh$n_vertices, 36L)
  loc <- so_mesh_locate(mesh, c(0.5, 0.5))
  expect_true(is.list(loc) && abs(sum(loc$weights) - 1) < 1e-10)
  A <- so_mesh_observation_matrix(mesh, q_pts)
  expect_equal(A$nrows, 2L)
  expect_equal(A$ncols, 36L)

  spde <- so_fem_spde(mesh, range = 0.35, marginal_std = 1.0)
  expect_s3_class(spde, "so_fem_spde")
  expect_true(is.finite(so_fem_spde_log_det(spde)))
  pv <- so_fem_spde_prior_variances(spde)
  expect_length(pv, 36L)
  expect_true(all(pv > 0))
  Q <- so_fem_spde_precision(spde)
  expect_equal(Q$nrows, 36L)

  spde2 <- so_fem_spde_update(spde, kappa = spde$kappa * 1.1, tau = spde$tau)
  expect_s3_class(spde2, "so_fem_spde")

  post <- so_fem_spde_posterior(spde, coords, z_field, noise_var = 0.05)
  expect_s3_class(post, "so_spde_posterior")
  expect_true(is.finite(post$marginal_log_likelihood))
  post_pred <- predict(post, q_pts)
  expect_length(post_pred$mean, 2L)
  expect_true(all(post_pred$variance > 0))

  # Track 4: 2D Spatial Point Processes (Ripley K/L, PCF g, CSR Envelopes)
  pts <- matrix(runif(80L), ncol = 2L)
  radii <- seq(0.05, 0.25, length.out = 6L)
  win <- c(0, 1, 0, 1)

  rk <- so_ripley_k(pts, radii, window = win, correction = "isotropic")
  expect_s3_class(rk, "so_ripley_k")
  expect_equal(rk$n_points, 40L)
  expect_equal(rk$k_theo, pi * radii^2, tolerance = 1e-12)

  rl <- so_ripley_l(pts, radii, window = win, correction = "translation")
  expect_s3_class(rl, "so_ripley_l")
  expect_equal(rl$l_centered, rl$l_hat - radii, tolerance = 1e-12)

  pcf <- so_pair_correlation_g(pts, radii, window = win, correction = "isotropic")
  expect_s3_class(pcf, "so_pair_correlation")
  expect_equal(pcf$g_theo, rep(1, length(radii)), tolerance = 1e-12)

  env <- so_csr_envelope(
    pts,
    radii,
    window = win,
    n_sim = 19L,
    rank = 1L,
    summary = "centered_l",
    correction = "isotropic",
    seed = 42L
  )
  expect_s3_class(env, "so_csr_envelope")
  expect_true(is.finite(env$mad_test$p_value) && env$mad_test$p_value > 0 && env$mad_test$p_value <= 1)
  expect_true(is.finite(env$dclf_test$p_value) && env$dclf_test$p_value > 0 && env$dclf_test$p_value <= 1)
})
