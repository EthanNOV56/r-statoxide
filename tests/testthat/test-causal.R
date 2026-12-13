test_that("so_iv_2sls matches exact closed-form 2SLS and computes IV diagnostics", {
  set.seed(301)
  n <- 300L
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  x_ctrl <- rnorm(n)
  u <- rnorm(n, sd = 0.5)
  d <- 0.8 * z1 + 0.5 * z2 + 0.3 * x_ctrl + 0.6 * u + rnorm(n, sd = 0.4)
  y <- 1.5 + 2.5 * d - 0.7 * x_ctrl + u

  X_exog <- cbind("(Intercept)" = 1, x_ctrl = x_ctrl)
  X_endog <- cbind(d = d)
  Z_excl <- cbind(z1 = z1, z2 = z2)

  fit <- so_iv_2sls(y, X_endog, Z_excl, x_exog = X_exog, estimator = "2sls", vcov = "OLS")
  expect_s3_class(fit, "so_causal")
  expect_s3_class(fit, "so_fit")

  # Exact closed-form 2SLS reference
  W_all <- cbind(X_exog, X_endog)
  Z_all <- cbind(X_exog, Z_excl)
  W_hat <- Z_all %*% solve(crossprod(Z_all), crossprod(Z_all, W_all))
  beta_ref <- as.numeric(solve(crossprod(W_hat, W_all), crossprod(W_hat, y)))

  expect_equal(unname(coef(fit)), beta_ref, tolerance = 1e-10)
  expect_equal(dim(vcov(fit)), c(3L, 3L))
  expect_equal(nrow(confint(fit)), 3L)
  expect_gt(fit$first_stage_f[1L], 50)
  expect_gt(fit$cragg_donald_f, 50)
  expect_true(is.data.frame(so_tidy(fit, conf.int = TRUE)))
  expect_output(print(fit), "d")
})

test_that("so_did_twfe matches stats::lm two-way fixed effects to machine precision", {
  set.seed(302)
  n_u <- 25L
  n_t <- 6L
  unit <- rep(seq_len(n_u), each = n_t)
  time <- rep(seq_len(n_t), times = n_u)
  treat <- as.numeric(unit <= 12L & time >= 4L)
  alpha_i <- rep(rnorm(n_u), each = n_t)
  gamma_t <- rep(seq_len(n_t) * 0.4, times = n_u)
  y <- alpha_i + gamma_t + 2.25 * treat + rnorm(n_u * n_t, sd = 0.2)

  fit_so <- so_did_twfe(y, treat, unit, time, vcov = "OLS")
  fit_lm <- stats::lm(y ~ treat + factor(unit) + factor(time))

  expect_equal(unname(coef(fit_so)["treat"]), unname(coef(fit_lm)["treat"]), tolerance = 1e-11)
  expect_equal(
    sqrt(vcov(fit_so)["treat", "treat"]),
    summary(fit_lm)$coefficients["treat", "Std. Error"],
    tolerance = 1e-10
  )

  fit_cl <- so_did_twfe(y, treat, unit, time, vcov = "Cluster")
  expect_true(is.finite(vcov(fit_cl)["treat", "treat"]))
  expect_gt(vcov(fit_cl)["treat", "treat"], 0)
})

test_that("DoubleML PLR/IRM, IPW, AIPW, PSM, LinearDML, CS-DiD, Sharp RDD, and SynthControl recover true effects", {
  # 1. Clean confounded DGP with true ATE = 2.0
  set.seed(303)
  n <- 300L
  X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)
  p_score <- plogis(0.6 * X[, 1L] - 0.5 * X[, 2L])
  D_bin <- rbinom(n, 1L, p_score)
  D_cont <- 0.7 * X[, 1L] - 0.4 * X[, 2L] + rnorm(n, sd = 0.8)
  Y_bin <- 1.0 + 1.5 * X[, 1L] - 0.8 * X[, 2L] + 2.0 * D_bin + rnorm(n, sd = 0.4)
  Y_cont <- 1.0 + 1.5 * X[, 1L] - 0.8 * X[, 2L] + 2.0 * D_cont + rnorm(n, sd = 0.4)

  plr <- so_dml_plr(Y_cont, D_cont, X, ml_l = "ridge", ml_m = "ridge", n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(plr)), 2.0, tolerance = 0.15)
  expect_equal(nrow(so_tidy(plr, conf.int = TRUE)), 1L)

  irm <- so_dml_irm(Y_bin, D_bin, X, ml_g = "ridge", ml_m = "logit", score = "ate", n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(irm)), 2.0, tolerance = 0.25)

  ipw <- so_ipw(Y_bin, D_bin, X, estimand = "ate", n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(ipw)), 2.0, tolerance = 0.35)

  aipw <- so_aipw(Y_bin, D_bin, X, estimand = "ate", n_folds = 5L, seed = 42L)
  expect_equal(unname(coef(aipw)), 2.0, tolerance = 0.25)

  psm <- so_psm(Y_bin, D_bin, X, estimand = "ate", metric = "mahalanobis", n_neighbors = 4L)
  expect_equal(unname(coef(psm)), 2.0, tolerance = 0.35)

  # 2. LinearDML heterogeneous CATE: tau(x) = 1.5 + 2.0 * x1
  X_het <- matrix(X[, 1L], ncol = 1L, dimnames = list(NULL, "x1"))
  W_ctrl <- X[, 2:3, drop = FALSE]
  Y_het <- 0.8 * X[, 2L] + (1.5 + 2.0 * X[, 1L]) * D_cont + rnorm(n, sd = 0.3)
  ldml <- so_linear_dml(Y_het, D_cont, X_het, w_controls = W_ctrl, seed = 42L)
  expect_s3_class(ldml, "so_linear_dml")
  expect_equal(unname(coef(ldml)), c(1.5, 2.0), tolerance = 0.25)
  eff_pred <- predict(ldml, matrix(c(-1, 0, 1), ncol = 1L), se.fit = TRUE)
  expect_true(is.data.frame(eff_pred))
  expect_equal(eff_pred$estimate, c(-0.5, 1.5, 3.5), tolerance = 0.35)

  # 3. Callaway-Sant'Anna Staggered DiD (true post ATT = 3.0)
  set.seed(304)
  n_units <- 60L
  n_periods <- 5L
  u_vec <- rep(seq_len(n_units), each = n_periods)
  t_vec <- rep(seq_len(n_periods), times = n_units)
  cohort <- rep(c(rep(0L, 20L), rep(3L, 20L), rep(4L, 20L)), each = n_periods)
  treated_post <- as.numeric(cohort > 0L & t_vec >= cohort)
  y_cs <- rep(rnorm(n_units, sd = 0.5), each = n_periods) +
    0.5 * t_vec + 3.0 * treated_post + rnorm(n_units * n_periods, sd = 0.2)

  cs <- so_did_cs(y_cs, u_vec, t_vec, cohort, aggregation = "simple", n_boot = 100L, seed = 42L)
  expect_equal(unname(coef(cs)["ATT"]), 3.0, tolerance = 0.25)
  expect_true(cs$overall_se > 0)

  # 4. Sharp RDD (true jump = 2.0 at cutoff = 0.0)
  set.seed(305)
  n_rdd <- 300L
  r_var <- seq(-1.0, 1.0, length.out = n_rdd)
  y_rdd <- 1.0 + 0.8 * r_var + ifelse(r_var >= 0, 2.0, 0.0) + rnorm(n_rdd, sd = 0.15)
  rdd <- so_rd_sharp(y_rdd, r_var, cutoff = 0.0)
  expect_equal(unname(coef(rdd)["LATE"]), 2.0, tolerance = 0.25)
  expect_gt(rdd$bandwidth, 0)

  # 5. Synthetic Control (unit 1 = 0.6 * unit 2 + 0.4 * unit 3, treatment +5.0 from t = 7)
  set.seed(306)
  n_t <- 10L
  donor2 <- cumsum(rnorm(n_t, mean = 0.5, sd = 0.4)) + 10
  donor3 <- cumsum(rnorm(n_t, mean = -0.2, sd = 0.4)) + 15
  donor4 <- cumsum(rnorm(n_t, mean = 0.1, sd = 0.5)) + 12
  donor5 <- cumsum(rnorm(n_t, mean = 0.3, sd = 0.3)) + 8
  treated_y <- 0.6 * donor2 + 0.4 * donor3 + c(rep(0, 6L), rep(5.0, 4L))
  Y_panel <- rbind(treated_y, donor2, donor3, donor4, donor5)

  sc <- so_synth_control(Y_panel, treated_unit = 1L, treat_time = 7L)
  expect_equal(unname(coef(sc)["ATT"]), 5.0, tolerance = 1e-3)
  expect_equal(sum(sc$weights), 1.0, tolerance = 1e-6)
  expect_lt(sc$pre_rmspe, 1e-3)
})

test_that("so_causal_graph performs exact d-separation, backdoor, frontdoor, and Shpitser-Pearl ID", {
  # Backdoor graph: Z -> X, Z -> Y, X -> Y
  g_bd <- so_causal_graph(directed = list(c("Z", "X"), c("Z", "Y"), c("X", "Y")))
  expect_s3_class(g_bd, "so_causal_graph")
  expect_output(print(g_bd), "CausalGraph")
  expect_setequal(g_bd$nodes(), c("Z", "X", "Y"))
  id_bd <- g_bd$identify("X", "Y")
  expect_true(id_bd$identifiable)
  expect_equal(id_bd$method, "backdoor")
  expect_true(any(vapply(id_bd$backdoor_sets, function(s) identical(s, "Z"), logical(1L))))

  # Frontdoor graph: X -> M -> Y with latent confounder X <-> Y
  g_fd <- so_causal_graph(
    directed = list(c("X", "M"), c("M", "Y")),
    bidirected = list(c("X", "Y"))
  )
  id_fd <- g_fd$identify("X", "Y")
  expect_true(id_fd$identifiable)
  expect_equal(id_fd$method, "frontdoor")
  expect_true(any(vapply(id_fd$frontdoor_sets, function(s) identical(s, "M"), logical(1L))))

  # Non-identifiable Bow graph: X -> Y, X <-> Y (with IV Z -> X)
  g_bow <- so_causal_graph(
    directed = list(c("Z", "X"), c("X", "Y")),
    bidirected = list(c("X", "Y"))
  )
  id_bow <- g_bow$identify("X", "Y")
  expect_false(id_bow$identifiable)
  expect_true("Z" %in% id_bow$iv_candidates)
  expect_true(g_bow$is_d_separated("Z", "Y", character(0)) == FALSE)
})
