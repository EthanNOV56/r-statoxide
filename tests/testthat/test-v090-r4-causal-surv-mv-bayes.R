# Track 5D Batch R-4 tests: 0.9.0 Causal, Survival, Multivar, Bayes & Autodiff parity

# ==============================================================================
# 1. Causal: Discovery, Graph Metrics, SCM/GCM Attribution, and DoubleML+
# ==============================================================================

test_that("causal discovery algorithms, CI tests, and DAG metrics work end-to-end", {
  set.seed(401)
  n <- 300L
  x1 <- rnorm(n)
  x2 <- 0.85 * x1 + rnorm(n, sd = 0.4)
  x3 <- 0.85 * x2 + rnorm(n, sd = 0.4)
  X <- cbind(X1 = x1, X2 = x2, X3 = x3)

  ci_uncond <- so_ci_test(X, a = 1L, b = 3L, test = "fisher_z")
  expect_true(is.finite(ci_uncond$statistic))
  expect_lt(ci_uncond$p_value, 1e-4)

  ci_cond <- so_ci_test(X, a = 1L, b = 3L, cond = 2L, test = "fisher_z")
  expect_gt(ci_cond$p_value, 0.05)

  pc <- so_discover_pc(X, alpha = 0.05)
  expect_s3_class(pc, "so_discovery")
  expect_output(print(pc), "Discovery")

  fci <- so_discover_fci(X, alpha = 0.05)
  expect_s3_class(fci, "so_discovery")

  ges <- so_discover_ges(X, score = "bic")
  expect_s3_class(ges, "so_discovery")

  # Non-Gaussian linear SEM for DirectLiNGAM & DAGMA
  set.seed(402)
  e1 <- runif(n, -1, 1)
  e2 <- runif(n, -1, 1)
  e3 <- runif(n, -1, 1)
  z1 <- e1
  z2 <- 0.9 * z1 + 0.4 * e2
  z3 <- 0.9 * z2 + 0.4 * e3
  Z <- cbind(Z1 = z1, Z2 = z2, Z3 = z3)

  lingam <- so_discover_direct_lingam(Z)
  expect_s3_class(lingam, "so_discovery")

  dagma <- so_discover_dagma(Z, lambda1 = 0.02, w_threshold = 0.25)
  expect_s3_class(dagma, "so_discovery")

  truth_adj <- matrix(
    c(0, 1, 0,
      0, 0, 1,
      0, 0, 0),
    nrow = 3L,
    byrow = TRUE
  )
  vs <- so_varsortability(Z, truth_adj)
  expect_true(is.finite(vs) && vs >= 0 && vs <= 1)

  expect_equal(so_structural_hamming_distance(truth_adj, truth_adj), 0L)
  expect_equal(so_skeleton_f1(truth_adj, truth_adj), 1.0, tolerance = 1e-12)
  expect_equal(so_orientation_f1(truth_adj, truth_adj), 1.0, tolerance = 1e-12)
})

test_that("StructuralCausalModel fit, sample, intervene, counterfactual, and GCM attributions work", {
  set.seed(403)
  n <- 250L
  a <- rnorm(n)
  b <- 1.5 * a + rnorm(n, sd = 0.3)
  c_var <- -0.8 * b + rnorm(n, sd = 0.3)
  df <- cbind(A = a, B = b, C = c_var)

  g <- so_causal_graph(directed = list(c("A", "B"), c("B", "C")))
  scm <- so_scm(g)
  scm$set_mechanism("A", "empirical_root")
  scm$set_mechanism("B", "linear_additive")
  scm$set_mechanism("C", "linear_additive")
  scm$fit(df)
  expect_s3_class(scm, "so_scm")
  expect_output(print(scm), "StructuralCausalModel")

  draws <- scm$sample(n_samples = 100L, seed = 42L)
  expect_equal(dim(draws), c(100L, 3L))

  iv_draws <- scm$intervene(c(A = 2.0), n_samples = 200L, seed = 42L)
  expect_equal(dim(iv_draws), c(200L, 3L))
  expect_gt(mean(iv_draws[, 2L]), 2.0)

  cf <- scm$counterfactual(c(A = 0.0, B = 0.0, C = 0.0), c(A = 2.0))
  expect_equal(length(cf), 3L)

  anom <- so_attribute_anomalies(
    scm,
    target = "C",
    anomalous_row = c(A = 4.0, B = 6.0, C = -4.8),
    scorer = "z_score",
    n_background = 400L,
    n_permutations = 40L,
    seed = 42L
  )
  expect_s3_class(anom, "so_gcm_attribution")

  # Distribution change attribution
  a2 <- rnorm(n, mean = 2.0)
  b2 <- 1.5 * a2 + rnorm(n, sd = 0.3)
  c2 <- -0.8 * b2 + rnorm(n, sd = 0.3)
  df2 <- cbind(A = a2, B = b2, C = c2)
  scm2 <- so_scm(g)
  scm2$set_mechanism("A", "empirical_root")
  scm2$set_mechanism("B", "linear_additive")
  scm2$set_mechanism("C", "linear_additive")
  scm2$fit(df2)

  dca <- so_distribution_change_attribution(
    scm, scm2, target = "C", metric = "mean_diff",
    n_samples = 300L, n_permutations = 40L, seed = 42L
  )
  expect_s3_class(dca, "so_gcm_attribution")

  ici <- so_intrinsic_causal_influence(
    scm, target = "C", metric = "variance",
    n_base = 100L, n_rand = 50L, n_permutations = 40L, seed = 42L
  )
  expect_s3_class(ici, "so_gcm_attribution")
})

test_that("DoubleML+ flagship estimators and PropensityProcessor execute cleanly", {
  set.seed(404)
  n <- 160L
  X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)
  p <- plogis(0.4 * X[, 1L])
  d <- rbinom(n, 1L, p)
  y <- 1.5 * d + 0.6 * X[, 1L] - 0.3 * X[, 2L] + rnorm(n, sd = 0.5)

  pp <- so_process_propensity(p, d, calibration = "isotonic", clip = 0.05)
  expect_s3_class(pp, "so_propensity")
  expect_true(all(pp$propensity >= 0.05 & pp$propensity <= 0.95))

  # LPLR (binary outcome)
  y_bin <- rbinom(n, 1L, plogis(0.8 * d + 0.4 * X[, 1L]))
  lplr <- so_dml_lplr(y_bin, d, X, n_folds = 3L, seed = 42L)
  expect_true(is.finite(lplr$estimate))

  # PQ, CVaR, QTE
  pq <- so_dml_pq(y, d, X, quantile = 0.5, treatment_level = 1L, n_folds = 3L, seed = 42L)
  expect_true(is.finite(pq$estimate))

  cvar <- so_dml_cvar(y, d, X, quantile = 0.5, treatment_level = 1L, n_folds = 3L, seed = 42L)
  expect_true(is.finite(cvar$estimate))

  qte <- so_dml_qte(y, d, X, quantiles = c(0.25, 0.5, 0.75), n_folds = 3L, seed = 42L)
  expect_equal(length(coef(qte)), 3L)

  # APOS + contrast
  apos <- so_dml_apos(y, d, X, levels = c(0L, 1L), n_folds = 3L, seed = 42L)
  expect_equal(length(coef(apos)), 2L)
  contrast <- so_dml_apos_contrast(apos, ref_level = 0L)
  expect_true(is.list(contrast))

  # Panel PLPR
  n_units <- 40L
  n_t <- 4L
  uid <- rep(seq_len(n_units), each = n_t)
  tid <- rep(seq_len(n_t), times = n_units)
  Xp <- matrix(rnorm(n_units * n_t * 2L), nrow = n_units * n_t, ncol = 2L)
  dp <- 0.4 * Xp[, 1L] + rnorm(n_units * n_t)
  yp <- 2.0 * dp + 0.5 * Xp[, 1L] + rnorm(n_units * n_t, sd = 0.5)
  plpr <- so_dml_plpr(yp, dp, Xp, unit_ids = uid, time_ids = tid, transform = "within", n_folds = 3L, seed = 42L)
  expect_true(is.finite(plpr$estimate))
  expect_equal(plpr$estimate, 2.0, tolerance = 0.4)

  # OrthoIV & RScorer
  z_iv <- rnorm(n)
  t_cont <- 0.8 * z_iv + 0.3 * X[, 1L] + rnorm(n, sd = 0.5)
  y_iv <- (1.0 + 0.5 * X[, 1L]) * t_cont + X[, 2L] + rnorm(n, sd = 0.5)
  oiv <- so_ortho_iv(y_iv, t_cont, z_iv, x_het = X[, 1L, drop = FALSE], w_ctrl = X[, 2L:3L], n_folds = 3L, seed = 42L)
  oiv_pred <- predict(oiv, X[1:5, 1L, drop = FALSE])
  expect_equal(length(oiv_pred), 5L)

  cand <- list(rep(1.5, n), rep(0.0, n))
  rs <- so_r_scorer(y, d, X, candidate_cates = cand, names = c("good", "zero"), n_folds = 3L, seed = 42L)
  expect_s3_class(rs, "so_r_scorer")
  expect_true(rs$scores[1L] > rs$scores[2L])
})

# ==============================================================================
# 2. Survival: Aalen, Coxnet, Cure, Frailty, Turnbull, RSF, MultiState, Recurrent
# ==============================================================================

test_that("survival 0.9.0 models fit and predict cleanly", {
  set.seed(501)
  n <- 120L
  X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)
  colnames(X) <- c("x1", "x2", "x3")
  rate <- exp(0.6 * X[, 1L] - 0.4 * X[, 2L])
  t_true <- rexp(n, rate = rate)
  c_time <- rexp(n, rate = 0.25)
  time <- pmin(t_true, c_time)
  event <- as.integer(t_true <= c_time)

  # Aalen additive
  aalen <- so_aalen_additive(X, time, event)
  expect_s3_class(aalen, "so_aalen_additive")
  expect_equal(nobs(aalen), n)
  ap <- predict(aalen, times = c(0.5, 1.0))
  expect_true(is.matrix(ap) && nrow(ap) == 2L)

  # Coxnet + CV-Coxnet
  cnet <- so_coxnet(X, time, event, l1_ratio = 0.5, n_lambdas = 15L)
  expect_s3_class(cnet, "so_coxnet")
  expect_equal(nobs(cnet), n)
  expect_true(is.numeric(coef(cnet)))

  cv_cnet <- so_cv_coxnet(X, time, event, n_folds = 3L, n_lambdas = 10L, seed = 42L)
  expect_s3_class(cv_cnet, "so_cv_coxnet")
  expect_true(is.finite(cv_cnet$lambda_min))

  # Mixture cure
  mc <- so_mixture_cure(X[, 1L:2L], time, event, latency = "weibull")
  expect_s3_class(mc, "so_mixture_cure")
  expect_true(is.finite(as.numeric(logLik(mc))))
  mp <- predict(mc, X[1:5, 1L:2L, drop = FALSE], times = c(0.5, 1.0))
  expect_equal(dim(mp), c(5L, 2L))

  # Shared frailty Cox
  clusters <- rep(seq_len(20L), each = 6L)
  sf <- so_shared_frailty_cox(X[, 1L:2L], time, event, clusters = clusters, dist = "gamma")
  expect_s3_class(sf, "so_shared_frailty_cox")
  expect_equal(length(coef(sf)), 2L)

  # Random Survival Forest + VIMP
  rsf <- so_rsf(X, time, event, n_trees = 25L, min_node_size = 10L, seed = 42L)
  expect_s3_class(rsf, "so_rsf")
  rsf_p <- predict(rsf, X[1:5, , drop = FALSE])
  expect_true(is.numeric(rsf_p) && length(rsf_p) == 5L)
  vimp <- so_rsf_vimp(rsf, X, time, event)
  expect_equal(length(vimp), 3L)

  # Turnbull NPMLE (interval censored)
  left <- pmax(0, time - 0.1)
  right <- ifelse(event == 1L, time + 0.1, Inf)
  tb <- so_turnbull(left, right)
  expect_s3_class(tb, "so_turnbull")
  expect_equal(nobs(tb), n)

  # Survival calibration
  pred_surv <- exp(-0.5 * rate)
  cal <- so_survival_calibration(time, event, predicted_survival = pred_surv, horizon = 0.5)
  expect_s3_class(cal, "so_survival_calibration")
  expect_true(is.finite(cal$ici))
})

test_that("multi-state models, recurrent events, and MCF estimators work", {
  # Illness-death multi-state: 0 = healthy, 1 = ill, 2 = dead
  subj <- c(1L, 1L, 2L, 3L, 4L, 4L, 5L, 6L, 7L, 8L)
  start <- c(0.0, 1.0, 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0, 0.0)
  stop <- c(1.0, 3.0, 2.5, 4.0, 1.5, 2.8, 3.2, 2.0, 5.0, 1.8)
  from_s <- c(0L, 1L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 0L)
  to_s <- c(1L, 2L, 2L, NA_integer_, 1L, 2L, NA_integer_, 2L, NA_integer_, 1L)

  ms_aj <- so_multistate_aj(
    subject_id = subj,
    start = start,
    stop = stop,
    from_state = from_s,
    to_state = to_s,
    n_states = 3L,
    transitions = "illness_death"
  )
  expect_s3_class(ms_aj, "so_multistate_aj")
  occ <- so_multistate_state_occupation(ms_aj, initial_probs = c(1, 0, 0), time = 2.0)
  expect_equal(sum(occ$probs), 1.0, tolerance = 1e-6)
  rmst <- so_multistate_rmst(ms_aj, tau = 3.0)
  expect_true(is.list(rmst))

  X_ms <- cbind(age = seq_along(subj) / 10.0)
  ms_cox <- so_multistate_cox(
    subject_id = subj,
    start = start,
    stop = stop,
    from_state = from_s,
    to_state = to_s,
    x = X_ms,
    n_states = 3L,
    transitions = "illness_death",
    mode = "shared"
  )
  expect_s3_class(ms_cox, "so_multistate_cox")

  # Recurrent events + Nelson-Aalen & Ghosh-Lin MCF
  r_subj <- c(1L, 1L, 1L, 2L, 2L, 3L, 4L, 4L, 5L, 6L)
  r_start <- c(0, 1, 2.5, 0, 1.5, 0, 0, 2, 0, 0)
  r_stop <- c(1, 2.5, 4, 1.5, 3.5, 5, 2, 4.5, 3, 2.5)
  r_ev <- c(1L, 1L, 0L, 1L, 0L, 0L, 1L, 0L, 1L, 0L)
  X_rec <- cbind(trt = c(0, 0, 0, 1, 1, 1, 0, 0, 1, 0))

  rec <- so_recurrent_events(r_subj, r_start, r_stop, r_ev, X_rec, method = "andersen_gill")
  expect_s3_class(rec, "so_recurrent_events")
  expect_true(is.finite(coef(rec)[1L]))

  mcf_na <- so_mcf_nelson_aalen(r_subj, r_start, r_stop, r_ev)
  expect_s3_class(mcf_na, "so_mcf")

  mcf_gl <- so_mcf_ghosh_lin(
    followup = c(4.0, 3.5, 5.0, 4.5, 3.0, 2.5),
    terminal_event = c(1L, 0L, 0L, 1L, 0L, 1L),
    recurrent_times = list(c(1.0, 2.5), c(1.5), numeric(0), c(2.0), c(1.2), numeric(0))
  )
  expect_s3_class(mcf_gl, "so_mcf")
})

# ==============================================================================
# 3. Multivar: Polychoric, SEM WLSMV/FIML, MIRT/DIF, LCA/LPA, CoDA, CA/MCA/MDS
# ==============================================================================

test_that("polychoric/tetrachoric/polyserial correlations and SEM WLSMV/FIML work", {
  # Bivariate normal CDF at (0, 0, rho = 0) = 0.25
  expect_equal(so_bivariate_normal_cdf(0.0, 0.0, 0.0), 0.25, tolerance = 1e-8)

  set.seed(601)
  n <- 300L
  z1 <- rnorm(n)
  z2 <- 0.7 * z1 + sqrt(1 - 0.7^2) * rnorm(n)
  o1 <- as.integer(cut(z1, breaks = c(-Inf, -0.5, 0.5, Inf))) - 1L
  o2 <- as.integer(cut(z2, breaks = c(-Inf, -0.5, 0.5, Inf))) - 1L
  b1 <- as.integer(z1 > 0)
  b2 <- as.integer(z2 > 0)

  pc <- so_polychoric_corr(o1, o2)
  expect_equal(pc$rho, 0.7, tolerance = 0.12)

  tc <- so_tetrachoric_corr(b1, b2)
  expect_equal(tc$rho, 0.7, tolerance = 0.15)

  ps <- so_polyserial_corr(z1, o2)
  expect_equal(ps$rho, 0.7, tolerance = 0.12)

  pm <- so_polychoric_matrix(cbind(o1, o2))
  expect_equal(dim(pm$corr), c(2L, 2L))
  expect_equal(pm$corr[1L, 2L], pc$rho, tolerance = 1e-4)

  # SEM FIML (with missing data) & WLSMV (ordinal indicators)
  f <- rnorm(n)
  dat_cont <- data.frame(
    x1 = 0.8 * f + rnorm(n, sd = 0.6),
    x2 = 0.7 * f + rnorm(n, sd = 0.6),
    x3 = 0.9 * f + rnorm(n, sd = 0.6)
  )
  dat_cont$x2[1:15] <- NA_real_
  fiml <- so_sem_fiml("F =~ x1 + x2 + x3", dat_cont, std_lv = TRUE)
  expect_true(isTRUE(fiml$converged))

  dat_ord <- data.frame(
    x1 = as.numeric(cut(0.8 * f + rnorm(n, sd = 0.6), c(-Inf, -0.5, 0.5, Inf))) - 1,
    x2 = as.numeric(cut(0.7 * f + rnorm(n, sd = 0.6), c(-Inf, -0.5, 0.5, Inf))) - 1,
    x3 = as.numeric(cut(0.9 * f + rnorm(n, sd = 0.6), c(-Inf, -0.5, 0.5, Inf))) - 1
  )
  wlsmv <- so_sem_wlsmv("F =~ x1 + x2 + x3", dat_ord, std_lv = TRUE)
  expect_true(isTRUE(wlsmv$converged))
  wlsmv2 <- so_sem("F =~ x1 + x2 + x3", dat_ord, std_lv = TRUE, estimator = "wlsmv")
  expect_true(isTRUE(wlsmv2$converged))
})

test_that("MIRT, DIF, LCA, LPA, CoDA, CA/MCA, and MDS work cleanly", {
  set.seed(602)
  n <- 200L
  theta <- rnorm(n)
  a <- c(1.2, 1.0, 1.4, 0.9, 1.1)
  d_int <- c(-0.5, 0.0, 0.4, -0.2, 0.3)
  resp <- sapply(seq_along(a), function(j) rbinom(n, 1L, plogis(a[j] * theta + d_int[j])))

  mirt_fit <- so_mirt(resp, n_factors = 1L, algorithm = "em", max_iter = 60L)
  expect_s3_class(mirt_fit, "so_mirt")

  focal <- rep(c(FALSE, TRUE), each = n / 2L)
  mh <- so_mantel_haenszel_dif(resp, focal_mask = focal)
  expect_s3_class(mh, "so_dif")
  lr <- so_lr_dif(resp, focal_mask = focal)
  expect_s3_class(lr, "so_dif")

  # LCA & LPA
  lca_fit <- so_lca(resp, n_classes = 2L, n_init = 3L, max_iter = 100L, seed = 42L)
  expect_s3_class(lca_fit, "so_lca")

  x_lpa <- rbind(matrix(rnorm(120, mean = -2), ncol = 2L), matrix(rnorm(120, mean = 2), ncol = 2L))
  lpa_fit <- so_lpa(x_lpa, n_profiles = 2L, n_init = 3L, max_iter = 100L, seed = 42L)
  expect_s3_class(lpa_fit, "so_lpa")

  # Compositional Data Analysis (all 14 functions)
  comp_raw <- matrix(c(2, 3, 5, 1, 4, 5, 3, 3, 4, 4, 2, 4, 2, 5, 3, 5, 1, 4), nrow = 6L, byrow = TRUE)
  closed <- so_coda_closure(comp_raw, kappa = 1.0)
  expect_equal(rowSums(closed), rep(1.0, 6L), tolerance = 1e-12)

  comp_zero <- closed
  comp_zero[1L, 1L] <- 0.0
  replaced <- so_coda_replace_zeros(comp_zero, detection_limits = c(0.01, 0.01, 0.01))
  expect_true(all(replaced > 0))

  clr_m <- so_coda_clr(closed)
  expect_equal(so_coda_inv_clr(clr_m), closed, tolerance = 1e-10)

  alr_m <- so_coda_alr(closed)
  expect_equal(so_coda_inv_alr(alr_m), closed, tolerance = 1e-10)

  basis_m <- so_coda_ilr_basis_matrix(3L)
  expect_equal(dim(basis_m), c(2L, 3L))
  ilr_m <- so_coda_ilr(closed)
  expect_equal(so_coda_inv_ilr(ilr_m), closed, tolerance = 1e-10)

  dist_a <- so_coda_aitchison_distance(closed[1L, ], closed[2L, ])
  expect_true(is.finite(dist_a) && dist_a > 0)
  ctr <- so_coda_aitchison_center(closed)
  expect_equal(sum(ctr), 1.0, tolerance = 1e-12)
  vmat <- so_coda_variation_matrix(closed)
  expect_equal(dim(vmat), c(3L, 3L))

  X_reg <- cbind(x1 = seq_len(6L) / 6.0)
  creg <- so_compositional_regression(closed, X_reg)
  expect_s3_class(creg, "so_compositional_regression")

  y_reg <- 1.0 + 2.0 * ilr_m[, 1L] - 0.5 * ilr_m[, 2L] + c(0.05, -0.04, 0.02, -0.01, 0.03, -0.05)
  cpreg <- so_compositional_predictor_regression(y_reg, closed)
  expect_s3_class(cpreg, "so_compositional_predictor_regression")

  # Correspondence Analysis (CA, MCA) & MDS
  ctab <- matrix(c(20, 10, 5, 8, 25, 12, 4, 15, 30), nrow = 3L, byrow = TRUE)
  ca_fit <- so_ca(ctab, n_components = 2L)
  expect_s3_class(ca_fit, "so_ca")

  cats <- matrix(sample(0L:2L, 60L, replace = TRUE), nrow = 20L, ncol = 3L)
  mca_fit <- so_mca(cats, n_components = 2L)
  expect_s3_class(mca_fit, "so_mca")

  D <- as.matrix(dist(matrix(rnorm(24L), nrow = 8L, ncol = 3L)))
  mds_fit <- so_mds(D, n_components = 2L, method = "classical")
  expect_s3_class(mds_fit, "so_mds")
})

# ==============================================================================
# 4. Bayes & Autodiff: GP Engine, HSGP DSL, BART, SMC-ABC, Compound, GK15, ODE
# ==============================================================================

test_that("Composable GP engine (GpKernel, ExactGp, HSGP + DSL, Markov 1D, SparseGp) works", {
  # Composable kernel algebra
  k_rbf <- so_gp_kernel_rbf(1.2)
  k_m52 <- so_gp_kernel_matern52(0.8)
  k_comp <- 2.0 * k_rbf + k_m52
  expect_s3_class(k_comp, "so_gp_kernel")
  expect_equal(k_comp$n_params(), 3L)
  K <- k_comp$gram(matrix(c(0.0, 0.5, 1.0), ncol = 1L))
  expect_equal(dim(K), c(3L, 3L))
  expect_equal(K, t(K), tolerance = 1e-12)

  # Smooth 1D regression data
  set.seed(701)
  t_train <- seq(-2.0, 2.0, length.out = 25L)
  y_train <- sin(1.5 * t_train) + rnorm(length(t_train), sd = 0.08)
  t_test <- c(-1.5, 0.0, 1.5)

  # Exact GP + LML & grad
  egp <- so_exact_gp(t_train, y_train, kernel = k_rbf$scale(1.0), max_iter = 60L)
  expect_s3_class(egp, "so_exact_gp")
  ep <- predict(egp, t_test)
  expect_equal(length(ep$mean), 3L)
  expect_lt(max(abs(ep$mean - sin(1.5 * t_test))), 0.25)
  ep_cov <- predict(egp, t_test, cov = TRUE)
  expect_equal(dim(ep_cov$cov), c(3L, 3L))

  egp_lg <- so_exact_gp_lml_and_grad(t_train, y_train, egp$kernel, noise_variance = egp$noise_variance)
  expect_true(is.finite(egp_lg$log_marginal_likelihood))

  # Standalone HSGP + spectral densities
  hsgp <- so_hsgp(t_train, y_train, kernel = "matern52", n_basis = 16L, max_iter = 60L)
  expect_s3_class(hsgp, "so_hsgp")
  hp <- predict(hsgp, t_test)
  expect_lt(max(abs(hp$mean - sin(1.5 * t_test))), 0.3)

  sd_rbf <- so_hsgp_spectral_density("rbf", omega = 0.5, variance = 1.0, length_scales = 1.0)
  expect_true(is.finite(sd_rbf) && sd_rbf > 0)
  sd_rq <- so_hsgp_rq_spectral_density_quad(omega = 0.5, variance = 1.0, length_scales = 1.0, alpha = 2.0)
  expect_true(is.finite(sd_rq) && sd_rq > 0)

  # ModelBuilder HSGP DSL (`add_hsgp` + `observe_hsgp_normal`)
  m_hsgp <- so_bayes_model()
  m_hsgp$half_normal("sigma", 1.0)
  h_meta <- m_hsgp$add_hsgp("f", x = t_train, kernel = "matern52", n_basis = 10L, variance = 1.0, length_scales = 1.0)
  expect_equal(h_meta$n_basis_total, 10L)
  phi_star <- m_hsgp$hsgp_design_matrix("f", t_test)
  expect_equal(dim(phi_star), c(3L, 10L))
  m_hsgp$observe_hsgp_normal("y_obs", hsgp = "f", sigma = "sigma", y = y_train)
  lap_hsgp <- so_fit_laplace(m_hsgp, n_draws = 100L, seed = 42L)
  expect_s3_class(lap_hsgp, "so_bayes_idata")

  # Exact O(N) 1D Markov GP (`QuasiseparableGp1d`)
  mk <- so_markov_kernel_matern52(1.0, 1.0)
  expect_s3_class(mk, "so_markov_kernel_1d")
  qgp <- so_quasiseparable_gp1d(t_train, y_train, kernel = mk, max_iter = 60L)
  expect_s3_class(qgp, "so_quasiseparable_gp1d")
  qp <- predict(qgp, t_test)
  expect_lt(max(abs(qp$mean - sin(1.5 * t_test))), 0.25)
  qgp_lg <- so_quasiseparable_gp1d_lml_and_grad(t_train, y_train, qgp$kernel, noise_variance = qgp$noise_variance)
  expect_true(is.finite(qgp_lg$log_marginal_likelihood))

  # Sparse GP (VFE)
  sgp <- so_sparse_gp(t_train, y_train, method = "vfe", n_inducing = 10L, max_iter = 60L, seed = 42L)
  expect_s3_class(sgp, "so_sparse_gp")
  sp <- predict(sgp, t_test)
  expect_lt(max(abs(sp$mean - sin(1.5 * t_test))), 0.3)
  sgp_og <- so_sparse_gp_objective_and_grad(
    t_train, sgp$inducing_points, y_train, sgp$kernel,
    noise_variance = sgp$noise_variance, method = "vfe"
  )
  expect_true(is.finite(sgp_og$objective))
})

test_that("BART, SMC-ABC, Discrete Gibbs, and Compound NUTS+Gibbs execute cleanly", {
  # BART regression + probit
  set.seed(702)
  X <- matrix(rnorm(120L), nrow = 60L, ncol = 2L)
  y <- 2.0 * X[, 1L] - X[, 2L]^2 + rnorm(60L, sd = 0.25)
  bart_fit <- so_bart(
    X, y, kind = "regression",
    n_trees = 20L, n_chains = 2L, n_warmup = 40L, n_draws = 40L, seed = 42L
  )
  expect_s3_class(bart_fit, "so_bart")
  expect_s3_class(bart_fit$idata, "so_bayes_idata")
  bp <- predict(bart_fit, X[1:5, , drop = FALSE])
  expect_equal(length(bp$mean), 5L)
  expect_equal(length(predict(bart_fit, X[1:5, , drop = FALSE], type = "mean")), 5L)

  # Discrete Gibbs (2-node Ising / Bernoulli)
  dg <- so_sample_discrete_gibbs(
    domains = list("binary", "binary"),
    logp_conditional = function(coord, cand, state) {
      other <- state[3L - coord]
      if (cand == other) 0.5 else -0.5
    },
    param_names = c("z1", "z2"),
    n_chains = 2L, n_warmup = 40L, n_draws = 80L, seed = 42L
  )
  expect_s3_class(dg, "so_discrete_gibbs")
  expect_equal(dim(dg$draws), c(2L, 80L, 2L))

  # Compound NUTS + Discrete Gibbs: x | z ~ N(z, 1), P(z = 1) = P(z = 0) = 0.5
  cmp <- so_sample_compound_nuts_gibbs(
    continuous_dim = 1L,
    discrete_domains = list("binary"),
    logp_and_grad_continuous = function(x, z) {
      mu <- as.double(z[1L])
      list(logp = -0.5 * (x[1L] - mu)^2, grad = -(x[1L] - mu))
    },
    logp_discrete_conditional = function(coord, val, x, z) {
      -0.5 * (x[1L] - as.double(val))^2
    },
    continuous_param_names = "x",
    discrete_param_names = "z",
    n_chains = 2L, n_warmup = 60L, n_draws = 80L, seed = 42L
  )
  expect_s3_class(cmp, "so_compound_idata")
  expect_s3_class(cmp$continuous, "so_bayes_idata")
  expect_equal(dim(cmp$discrete_draws), c(2L, 80L, 1L))

  # SMC-ABC: infer Normal mean from observed sample mean
  abc <- so_sample_smc_abc(
    dim = 1L,
    observed_summary = c(1.5),
    sample_prior = function(seed) {
      set.seed(seed)
      rnorm(1L, 0.0, 2.0)
    },
    log_prior = function(z) dnorm(z[1L], 0.0, 2.0, log = TRUE),
    simulate = function(z, seed) {
      set.seed(seed)
      c(z[1L] + rnorm(1L, 0.0, 0.25))
    },
    param_names = "mu",
    n_chains = 2L, n_particles = 60L, eps_target = 0.2, max_stages = 8L, seed = 42L
  )
  expect_s3_class(abc, "so_smc_abc")
  expect_s3_class(abc$idata, "so_bayes_idata")
})

test_that("so-autodiff GK15 quadrature and DOPRI5 ODE RK45 primal/forward-sens/adjoint match exact solutions", {
  # Single-panel GK15: integral_0^pi sin(x) dx = 2
  q1 <- so_quad_gk15(sin, 0.0, pi)
  expect_equal(q1$value, 2.0, tolerance = 1e-12)
  expect_true(q1$converged)

  # Adaptive GK15 over (-Inf, +Inf): integral exp(-x^2) dx = sqrt(pi)
  q_inf <- so_quad_gk15_adaptive(function(x) exp(-x * x), a = -Inf, b = Inf)
  expect_equal(q_inf$value, sqrt(pi), tolerance = 1e-8)
  expect_true(q_inf$converged)

  # ODE: dy/dt = -theta * y, y(0) = y0 => y(t) = y0 * exp(-theta * t)
  rhs <- function(t, y, theta) -theta[1L] * y
  y0 <- c(2.0)
  theta <- c(0.5)
  t_obs <- c(0.5, 1.0, 2.0)

  sol <- so_ode_rk45(rhs, t0 = 0.0, y0 = y0, theta = theta, t_obs = t_obs)
  expect_s3_class(sol, "so_ode_solution")
  expect_equal(as.numeric(sol$y_obs[, 1L]), y0 * exp(-theta * t_obs), tolerance = 1e-6)
  expect_equal(sol$eval(1.25)[1L], y0 * exp(-theta * 1.25), tolerance = 1e-6)

  # Forward sensitivities: dy/dy0 = exp(-theta*t), dy/dtheta = -t * y0 * exp(-theta*t)
  fs <- so_ode_rk45_forward_sens(rhs, t0 = 0.0, y0 = y0, theta = theta, t_obs = t_obs)
  expect_equal(as.numeric(fs$dy_dy0[, 1L, 1L]), exp(-theta * t_obs), tolerance = 1e-5)
  expect_equal(as.numeric(fs$dy_dtheta[, 1L, 1L]), -t_obs * y0 * exp(-theta * t_obs), tolerance = 1e-5)

  # Reverse continuous adjoint: L = y(2.0) => adj_y_obs = [0, 0, 1]^T
  adj <- so_ode_rk45_adjoint(
    rhs, t0 = 0.0, y0 = y0, theta = theta, t_obs = t_obs,
    adj_y_obs = matrix(c(0.0, 0.0, 1.0), ncol = 1L)
  )
  expect_equal(adj$grad_y0[1L], exp(-theta * 2.0), tolerance = 1e-5)
  expect_equal(adj$grad_theta[1L], -2.0 * y0 * exp(-theta * 2.0), tolerance = 1e-5)
})
