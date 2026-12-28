# Comprehensive Wave A4b + A4c R Parity Tests (ADR-008 Sparse Marginal Laplace,
# BayesFormulaModel, Calibration Suite, Sparse Trace, Arrow/DataFrame Export & R FFI Hygiene)

build_fixture_f2_model <- function(perm = c(1L, 2L, 3L, 4L)) {
  x_obs <- c(1.0, 0.5, 1.5, 0.8)
  y_obs <- c(3.0, 1.0, 5.0, 2.0)
  half_ln_2pi <- 0.5 * log(2.0 * pi)

  mb <- so_bayes_model()
  mb$normal("beta0", 0.0, 1.0)
  mb$normal("log_tau", 0.0, 1.0)
  mb$normal("atanh_rho", 0.0, 1.0)
  mb$normal_vec("u", 4L, 0.0, 1.0)

  # Cancel unit Normal priors identically so joint_graph matches ADR-008 Fixture F2 verbatim.
  all_vars <- c("beta0", "log_tau", "atanh_rho", "u[0]", "u[1]", "u[2]", "u[3]")
  cancel_names <- character(length(all_vars))
  for (k in seq_along(all_vars)) {
    sq_nm <- paste0("c_sq_", k)
    half_nm <- paste0("c_half_", k)
    term_nm <- paste0("c_term_", k)
    mb$square(sq_nm, all_vars[k])
    mb$deterministic(half_nm, "mul", 0.5, sq_nm)
    mb$deterministic(term_nm, "add", half_nm, half_ln_2pi)
    cancel_names[k] <- term_nm
  }
  mb$sum("cancel_sum", cancel_names)
  mb$add_potential("cancel_std_normal", "cancel_sum")

  raw_u <- c("u[0]", "u[1]", "u[2]", "u[3]")
  u <- raw_u[perm]

  mb$deterministic("tau", "exp", "log_tau")
  mb$square("tau_sq", "tau")
  mb$tanh("rho", "atanh_rho")
  mb$square("rho_sq", "rho")
  mb$deterministic("omr2", "sub", 1.0, "rho_sq")
  mb$deterministic("ln_omr2", "ln", "omr2")

  mb$square("u0_sq", u[1L])
  mb$deterministic("q0", "mul", "omr2", "u0_sq")
  q_names <- c("q0")
  for (t in 2L:4L) {
    ru_nm <- paste0("ru_", t)
    diff_nm <- paste0("diff_", t)
    q_nm <- paste0("q_", t)
    mb$deterministic(ru_nm, "mul", "rho", u[t - 1L])
    mb$deterministic(diff_nm, "sub", u[t], ru_nm)
    mb$square(q_nm, diff_nm)
    q_names <- c(q_names, q_nm)
  }
  mb$sum("q_sum", q_names)
  mb$deterministic("tau_q", "mul", "tau_sq", "q_sum")
  mb$deterministic("eight_lt", "mul", 8.0, "log_tau")
  mb$deterministic("p1", "add", "eight_lt", "ln_omr2")
  mb$deterministic("p2", "sub", "p1", "tau_q")
  mb$deterministic("prior", "mul", 0.5, "p2")

  lik_names <- character(4L)
  for (i in 1L:4L) {
    xu_nm <- paste0("xu_", i)
    eta_nm <- paste0("eta_", i)
    yeta_nm <- paste0("yeta_", i)
    eeta_nm <- paste0("eeta_", i)
    l_nm <- paste0("lik_", i)
    mb$deterministic(xu_nm, "mul", x_obs[i], u[i])
    mb$deterministic(eta_nm, "add", "beta0", xu_nm)
    mb$deterministic(yeta_nm, "mul", y_obs[i], eta_nm)
    mb$deterministic(eeta_nm, "exp", eta_nm)
    mb$deterministic(l_nm, "sub", yeta_nm, eeta_nm)
    lik_names[i] <- l_nm
  }
  mb$sum("lik_sum", lik_names)
  mb$deterministic("f2_pot", "add", "prior", "lik_sum")
  mb$add_potential("f2_target", "f2_pot")
  mb$compile()
}

test_that("Wave A4b Sparse Marginal Laplace matches 15-digit ADR-008 Fixture F2 and I4 permutation invariance", {
  theta <- c(0.4, 0.25, 0.5)
  expected_u_hat <- c(
    0.48227699711619034,
    0.27764175563254082,
    0.71538374887606881,
    0.3461849655201764
  )
  expected_log_det <- 5.7273697865386049
  expected_tilde_ell <- 2.6984119388121760
  expected_grad <- c(0.29442704215860865, 1.4370440910766746, -0.39137531730035436)

  cm_id <- build_fixture_f2_model(c(1L, 2L, 3L, 4L))
  ev1 <- so_eval_marginal_laplace(cm_id, theta, c(1L, 2L, 3L), c(4L, 5L, 6L, 7L))
  ev2 <- so$bayes$eval_marginal_laplace(cm_id, theta, c(1L, 2L, 3L), c(4L, 5L, 6L, 7L))
  ev3 <- cm_id$eval_marginal_laplace(theta, c(1L, 2L, 3L), c(4L, 5L, 6L, 7L))
  expect_identical(ev1, ev2)
  expect_identical(ev1, ev3)

  expect_identical(ev1$n_colors, 3L)
  expect_equal(ev1$u_hat, expected_u_hat, tolerance = 1e-11)
  expect_equal(ev1$log_det_h_uu, expected_log_det, tolerance = 1e-11)
  expect_equal(ev1$marginal_logp, expected_tilde_ell, tolerance = 1e-11)
  expect_equal(ev1$grad_theta, expected_grad, tolerance = 1e-11)

  # Latent permutation invariance I4
  cm_perm <- build_fixture_f2_model(c(3L, 1L, 4L, 2L))
  ev_p <- cm_perm$eval_marginal_laplace(theta, c(1L, 2L, 3L), c(4L, 5L, 6L, 7L))
  expect_equal(ev_p$log_det_h_uu, ev1$log_det_h_uu, tolerance = 1e-13)
  expect_equal(ev_p$marginal_logp, ev1$marginal_logp, tolerance = 1e-13)
  expect_equal(ev_p$grad_theta, ev1$grad_theta, tolerance = 1e-13)

  # fit_marginal_laplace on regularized AR(1) Poisson-Log model (d_u = 25, N(0,1) prior on theta)
  set.seed(2026L)
  d_u <- 25L
  u_true <- numeric(d_u)
  rho_t <- 0.55
  tau_t <- 0.5
  innov <- tau_t * sqrt(1.0 - rho_t^2)
  u_true[1L] <- tau_t * rnorm(1L)
  for (i in 2L:d_u) {
    u_true[i] <- rho_t * u_true[i - 1L] + innov * rnorm(1L)
  }
  y_ar <- as.numeric(rpois(d_u, exp(0.35 + u_true)))

  mb_ar <- so_bayes_model()
  mb_ar$normal("beta0", 0.0, 1.0)
  mb_ar$normal("log_tau", 0.0, 1.0)
  mb_ar$normal("atanh_rho", 0.0, 1.0)
  mb_ar$normal_vec("u", d_u, 0.0, 1.0)

  half_ln_2pi <- 0.5 * log(2.0 * pi)
  cancel_u <- character(d_u)
  for (i in seq_len(d_u)) {
    ui <- sprintf("u[%d]", i - 1L)
    sq_nm <- paste0("cu_sq_", i)
    h_nm <- paste0("cu_h_", i)
    t_nm <- paste0("cu_t_", i)
    mb_ar$square(sq_nm, ui)
    mb_ar$deterministic(h_nm, "mul", 0.5, sq_nm)
    mb_ar$deterministic(t_nm, "add", h_nm, half_ln_2pi)
    cancel_u[i] <- t_nm
  }
  mb_ar$sum("cancel_u_sum", cancel_u)
  mb_ar$add_potential("cancel_u", "cancel_u_sum")

  mb_ar$deterministic("tau", "exp", "log_tau")
  mb_ar$square("tau_sq", "tau")
  mb_ar$tanh("rho", "atanh_rho")
  mb_ar$square("rho_sq", "rho")
  mb_ar$deterministic("omr2", "sub", 1.0, "rho_sq")
  mb_ar$deterministic("ln_omr2", "ln", "omr2")
  mb_ar$deterministic("inv_tau2", "div", 1.0, "tau_sq")
  mb_ar$deterministic("inv_innov", "div", "inv_tau2", "omr2")

  mb_ar$deterministic("t_ld1", "mul", -as.double(d_u), "log_tau")
  mb_ar$deterministic("t_ld2", "mul", -0.5 * as.double(d_u - 1L), "ln_omr2")
  mb_ar$square("u0_sq", "u[0]")
  mb_ar$deterministic("u0_sc", "mul", "u0_sq", "inv_tau2")
  mb_ar$deterministic("t_u0", "mul", -0.5, "u0_sc")
  ar_terms <- c("t_ld1", "t_ld2", "t_u0")
  for (i in 2L:d_u) {
    u_curr <- sprintf("u[%d]", i - 1L)
    u_prev <- sprintf("u[%d]", i - 2L)
    ru_nm <- paste0("ru_", i)
    d_nm <- paste0("d_", i)
    sq_nm <- paste0("dsq_", i)
    sc_nm <- paste0("dsc_", i)
    q_nm <- paste0("tq_", i)
    mb_ar$deterministic(ru_nm, "mul", "rho", u_prev)
    mb_ar$deterministic(d_nm, "sub", u_curr, ru_nm)
    mb_ar$square(sq_nm, d_nm)
    mb_ar$deterministic(sc_nm, "mul", sq_nm, "inv_innov")
    mb_ar$deterministic(q_nm, "mul", -0.5, sc_nm)
    ar_terms <- c(ar_terms, q_nm)
  }
  for (i in seq_len(d_u)) {
    u_curr <- sprintf("u[%d]", i - 1L)
    eta_nm <- paste0("eta_", i)
    ye_nm <- paste0("ye_", i)
    ee_nm <- paste0("ee_", i)
    l_nm <- paste0("ll_", i)
    mb_ar$deterministic(eta_nm, "add", "beta0", u_curr)
    mb_ar$deterministic(ye_nm, "mul", y_ar[i], eta_nm)
    mb_ar$deterministic(ee_nm, "exp", eta_nm)
    mb_ar$deterministic(l_nm, "sub", ye_nm, ee_nm)
    ar_terms <- c(ar_terms, l_nm)
  }
  mb_ar$sum("ar_pot", ar_terms)
  mb_ar$add_potential("ar1_poisson", "ar_pot")
  cm_ar <- mb_ar$compile()

  theta_init <- c(0.2, -0.5, 0.45)
  fit_ar <- so_fit_marginal_laplace(
    cm_ar,
    c(1L, 2L, 3L),
    seq.int(4L, 3L + d_u),
    init_theta = theta_init,
    outer_grad_tol = 1e-6
  )
  expect_true(fit_ar$outer_converged)
  expect_lte(fit_ar$n_colors, 4L)
  expect_lt(max(abs(fit_ar$grad_theta)), 1e-6)
  expect_equal(dim(fit_ar$outer_hessian), c(3L, 3L))
  expect_equal(dim(fit_ar$theta_cov), c(3L, 3L))
  expect_true(all(fit_ar$theta_se > 0))
  expect_true(all(fit_ar$u_marginal_var >= fit_ar$u_conditional_var - 1e-12))

  # Required indices on CompiledModel
  expect_error(so_eval_marginal_laplace(cm_id, theta), "theta_indices")
  expect_error(so_fit_marginal_laplace(cm_id), "theta_indices")
  # 0-based index rejected cleanly (R uses 1-based indices)
  expect_error(so_eval_marginal_laplace(cm_id, theta, c(0L, 1L, 2L), c(3L, 4L, 5L, 6L)), "1-based")
})

test_that("Wave A4b ADR-008 N3 indefinite Hessian refusal triggers clean error", {
  mb <- so_bayes_model()
  mb$normal("theta", 0.0, 1.0)
  mb$normal_vec("u", 2L, 0.0, 1.0)
  mb$deterministic("tu", "mul", "theta", "u[0]")
  mb$square("u0_sq", "u[0]")
  mb$square("u1_sq", "u[1]")
  mb$deterministic("s0", "mul", 2.0, "u0_sq")
  mb$deterministic("s1", "mul", 2.0, "u1_sq")
  mb$sum("indef_pot", c("tu", "s0", "s1"))
  mb$add_potential("indef", "indef_pot")
  cm <- mb$compile()

  expect_error(so_fit_marginal_laplace(cm, 1L, c(2L, 3L)))
})

test_that("Wave A4b so_sparse_spd_trace_ainv_b matches exact Matrix dense inverse trace", {
  skip_if_not_installed("Matrix")
  n <- 30L
  rho <- 0.55
  inv_omr2 <- 1.0 / (1.0 - rho^2)
  diag_a <- rep((1.0 + rho^2) * inv_omr2 + 0.5, n)
  diag_a[1L] <- inv_omr2 + 0.5
  diag_a[n] <- inv_omr2 + 0.5
  off_a <- rep(-rho * inv_omr2, n - 1L)

  a_sp <- Matrix::bandSparse(n, k = c(-1L, 0L, 1L), diagonals = list(off_a, diag_a, off_a), repr = "C")
  diag_b <- seq(1.0, 2.0, length.out = n)
  off_b <- rep(0.25, n - 1L)
  b_sp <- Matrix::bandSparse(n, k = c(-1L, 0L, 1L), diagonals = list(off_b, diag_b, off_b), repr = "C")

  tr1 <- so_sparse_spd_trace_ainv_b(n, a_sp@p, a_sp@i, a_sp@x, b_sp@p, b_sp@i, b_sp@x)
  tr2 <- so$linalg$sparse_spd_trace_ainv_b(n, a_sp@p, a_sp@i, a_sp@x, b_sp@p, b_sp@i, b_sp@x)
  expect_identical(tr1, tr2)

  tr_exact <- sum(diag(solve(as.matrix(a_sp), as.matrix(b_sp))))
  expect_equal(tr1, tr_exact, tolerance = 1e-11)

  # Strict FFI hygiene on sparse trace
  expect_error(so_sparse_spd_trace_ainv_b(TRUE, c(0L, 1L), 0L, 1.0, c(0L, 1L), 0L, 1.0))
  expect_error(so_sparse_spd_trace_ainv_b(1.5, c(0L, 1L), 0L, 1.0, c(0L, 1L), 0L, 1.0))
  expect_error(so_sparse_spd_trace_ainv_b(1L, c(FALSE, TRUE), 0L, 1.0, c(0L, 1L), 0L, 1.0))
  expect_error(so_sparse_spd_trace_ainv_b(1L, c(0L, 1L), 0.5, 1.0, c(0L, 1L), 0L, 1.0))
  expect_error(so_sparse_spd_trace_ainv_b(1L, c(0L, 1L), 0L, TRUE, c(0L, 1L), 0L, 1.0))
  expect_error(so_sparse_spd_trace_ainv_b(1L, c(0L, 1L), 0L, -2.0, c(0L, 1L), 0L, 1.0))
})

test_that("Wave A4c so_bayes_formula & so_fit_bayes_formula cover all 6 families, NCP==CP I2, all 7 methods & PPC", {
  set.seed(77L)
  n_groups <- 6L
  per_group <- 10L
  n <- n_groups * per_group
  x <- rnorm(n)
  g <- factor(rep(paste0("g", seq_len(n_groups)), each = per_group))
  g_eff <- rep(rnorm(n_groups, 0, 0.6), each = per_group)

  # 1. Gaussian + (1 | g): NCP == CP marginal Laplace identity I2 + tiny-tau nonsingularity
  y_g <- 1.2 + 1.8 * x + g_eff + rnorm(n, 0, 0.5)
  df_g <- data.frame(y = y_g, x = x, g = g, off = rep(0.1, n))

  fm_ncp <- so_bayes_formula(y ~ x + (1 | g), data = df_g, family = "gaussian", random_effects_param = "non_centered")
  fm_cp <- so$bayes$formula(y ~ x + (1 | g), data = df_g, family = "gaussian", random_effects_param = "centered")
  expect_s3_class(fm_ncp, "so_bayes_formula_model")
  expect_identical(fm_ncp$family(), "gaussian")
  expect_identical(fm_ncp$random_effects_param(), "non_centered")
  expect_identical(fm_ncp$n_obs(), n)
  expect_identical(fm_ncp$kept_rows(), seq_len(n))
  expect_true(fm_ncp$has_intercept())
  expect_true(fm_ncp$centered_predictors())
  expect_length(fm_ncp$u_indices(), n_groups)
  expect_identical(length(fm_ncp$random_effect_blocks()), 1L)
  expect_true(all(fm_ncp$theta_indices() >= 1L))
  expect_true(all(fm_ncp$u_indices() >= 1L))

  theta_probe <- rep(0.0, length(fm_ncp$theta_indices()))
  ev_ncp <- so_eval_marginal_laplace(fm_ncp, theta_probe)
  ev_cp <- fm_cp$eval_marginal_laplace(theta_probe)
  expect_equal(ev_ncp$marginal_logp, ev_cp$marginal_logp, tolerance = 1e-9)

  # Tiny tau (log_tau = -34.5 -> tau ~ 1e-15): NCP stays finite & nonsingular
  theta_tiny <- theta_probe
  theta_tiny[length(theta_tiny)] <- -34.5
  ev_tiny <- fm_ncp$eval_marginal_laplace(theta_tiny)
  expect_true(is.finite(ev_tiny$marginal_logp))
  expect_true(is.finite(ev_tiny$log_det_h_uu))

  # Fit via marginal_laplace on hierarchical formula model
  fit_ml <- so_fit_bayes_formula(y ~ x + (1 | g), data = df_g, family = "gaussian", method = "marginal_laplace")
  expect_true(fit_ml$outer_converged)
  expect_s3_class(fit_ml$model, "so_bayes_formula_model")

  # Gaussian fixed-effects NUTS vs stats::lm + eval_pointwise_log_lik + sample_posterior_predictive
  fit_nuts <- so_fit_bayes_formula(
    y ~ x,
    data = df_g,
    family = "gaussian",
    method = "nuts",
    n_draws = 200L,
    n_warmup = 200L,
    n_chains = 2L,
    seed = 42L
  )
  lm_ref <- stats::lm(y ~ x, data = df_g)
  s_nuts <- fit_nuts$summary
  expect_equal(s_nuts$mean[s_nuts$param == "x"], unname(coef(lm_ref)["x"]), tolerance = 0.25)
  expect_equal(s_nuts$mean[s_nuts$param == "(Intercept)"], unname(coef(lm_ref)["(Intercept)"]), tolerance = 0.25)
  expect_false(is.null(fit_nuts$psis_loo))
  expect_false(is.null(fit_nuts$waic))

  ll_eval <- so_eval_pointwise_log_lik(fit_nuts$model, fit_nuts$idata)
  y_rep <- so_sample_posterior_predictive(fit_nuts$model, fit_nuts$idata, seed = 42L)
  expect_identical(dim(ll_eval), c(2L, 200L, n))
  expect_identical(dim(y_rep), c(2L, 200L, n))

  # Other methods on Gaussian formula: walnuts, mclmc, laplace, advi, pathfinder
  fit_w <- so_fit_bayes_formula(y ~ x, data = df_g, method = "walnuts", n_draws = 80L, n_warmup = 80L, n_chains = 2L, seed = 11L)
  expect_identical(fit_w$idata$method, "walnuts")
  fit_mc <- so_fit_bayes_formula(y ~ x, data = df_g, method = "mclmc", n_draws = 150L, n_warmup = 250L, n_chains = 2L, seed = 11L)
  expect_identical(fit_mc$idata$method, "mclmc")
  expect_false(is.null(fit_mc$idata$mclmc_diagnostics))
  fit_adv <- so_fit_bayes_formula(y ~ x, data = df_g, method = "advi", n_draws = 100L, seed = 11L)
  expect_identical(fit_adv$idata$method, "advi")
  fit_pf <- so_fit_bayes_formula(y ~ x, data = df_g, method = "pathfinder", n_draws = 100L, seed = 11L)
  expect_identical(fit_pf$idata$method, "pathfinder")

  # offset_col vs inline offset(...) equivalence
  fm_off1 <- so_bayes_formula(y ~ x + offset(off), data = df_g, family = "gaussian")
  fm_off2 <- so_bayes_formula(y ~ x, data = df_g, family = "gaussian", offset_col = "off")
  z0 <- rep(0.1, fm_off1$unconstrained_dim())
  expect_equal(fm_off1$compiled()$eval_logp(z0), fm_off2$compiled()$eval_logp(z0), tolerance = 1e-14)
  expect_error(so_bayes_formula(y ~ x + offset(off), data = df_g, offset_col = "off"), "offset")

  # scale_prior variants (exponential, half_normal, half_cauchy) & correlated/uncorrelated RE slopes
  fm_hn <- so_bayes_formula(y ~ x + (1 + x | g), data = df_g, scale_prior = "half_normal")
  fm_hc <- so_bayes_formula(y ~ x + (1 + x || g), data = df_g, scale_prior = "half_cauchy")
  expect_true(fm_hn$random_effect_blocks()[[1L]]$correlated)
  expect_false(fm_hc$random_effect_blocks()[[1L]]$correlated)

  # 2. Student-t family
  y_t <- 0.5 + 1.1 * x + rt(n, df = 5) * 0.6
  fit_t <- so_fit_bayes_formula(y ~ x, data = data.frame(y = y_t, x = x), family = "student_t", method = "laplace", n_draws = 100L, seed = 7L)
  expect_true(fit_t$converged)
  expect_identical(fit_t$model$family(), "student_t")

  # 3. Bernoulli family vs stats::glm(binomial)
  prob_b <- 1.0 / (1.0 + exp(-(0.3 + 1.4 * x)))
  y_bern <- as.numeric(runif(n) < prob_b)
  df_b <- data.frame(y = y_bern, x = x)
  fit_b <- so_fit_bayes_formula(y ~ x, data = df_b, family = "bernoulli", method = "laplace", n_draws = 100L, seed = 7L)
  glm_b <- stats::glm(y ~ x, data = df_b, family = stats::binomial())
  expect_true(fit_b$converged)
  expect_equal(fit_b$mode_constrained[2L], unname(coef(glm_b)["x"]), tolerance = 0.4)

  # 4. Binomial family (binomial_trials_col AND external binomial_trials)
  trials <- rep(10L, n)
  y_bin <- as.numeric(rbinom(n, trials, prob_b))
  fm_bin1 <- so_bayes_formula(y ~ x, data = data.frame(y = y_bin, x = x, n_trials = trials), family = "binomial", binomial_trials_col = "n_trials")
  fm_bin2 <- so_bayes_formula(y ~ x, data = data.frame(y = y_bin, x = x), family = "binomial", binomial_trials = trials)
  expect_identical(fm_bin1$family(), "binomial")
  expect_identical(fm_bin1$binomial_trials(), trials)
  expect_identical(fm_bin2$binomial_trials(), trials)
  id_bin <- fm_bin1$sample_nuts(n_chains = 2L, n_warmup = 80L, n_draws = 80L, seed = 11L)
  expect_identical(dim(id_bin$.handle$log_likelihood()), c(2L, 80L, n))
  expect_identical(dim(fm_bin1$sample_posterior_predictive(id_bin, seed = 11L)), c(2L, 80L, n))

  # 5. Poisson family vs stats::glm(poisson)
  y_pois <- as.numeric(rpois(n, exp(0.6 + 0.5 * x)))
  df_p <- data.frame(y = y_pois, x = x)
  fit_p <- so_fit_bayes_formula(y ~ x, data = df_p, family = "poisson", method = "laplace", n_draws = 100L, seed = 7L)
  glm_p <- stats::glm(y ~ x, data = df_p, family = stats::poisson())
  expect_true(fit_p$converged)
  expect_equal(fit_p$mode_constrained[2L], unname(coef(glm_p)["x"]), tolerance = 0.25)

  # 6. NegativeBinomial family
  mu_nb <- exp(0.8 + 0.4 * x)
  y_nb <- as.numeric(rnbinom(n, size = 3.0, mu = mu_nb))
  fm_nb <- so_bayes_formula(y ~ x, data = data.frame(y = y_nb, x = x), family = "negative_binomial")
  id_nb <- fm_nb$fit_laplace(n_draws = 80L, seed = 13L)
  expect_identical(id_nb$converged, 1.0)
  expect_identical(dim(fm_nb$sample_posterior_predictive(id_nb, seed = 13L)), c(1L, 80L, n))
})

test_that("Wave A4c Calibration Suite (SBC, LOO-PIT, ESS-BH) matches R stats oracles and catches N4/N7", {
  set.seed(2026L)

  # 1. so_sbc_from_ranks: calibrated uniform PASS + exact stats::ks.test match
  n_sims <- 120L
  max_rank <- 31L
  cal_ranks <- matrix(sample.int(max_rank + 1L, n_sims * 2L, replace = TRUE) - 1L, nrow = n_sims, ncol = 2L)
  sbc_cal <- so_sbc_from_ranks(cal_ranks, max_rank, param_names = c("a", "b"), alpha = 0.05)
  expect_identical(sbc_cal$n_sims, n_sims)
  expect_identical(sbc_cal$max_rank, max_rank)
  expect_identical(names(sbc_cal$params), c("a", "b"))
  expect_true(sbc_cal$passed)

  u_mid <- (cal_ranks[, 1L] + 0.5) / (max_rank + 1.0)
  ks_ref <- suppressWarnings(stats::ks.test(u_mid, "punif"))
  expect_equal(sbc_cal$params$a$ks_stat, unname(ks_ref$statistic), tolerance = 1e-12)

  # 1D vector shorthand
  sbc_1d <- so_sbc_from_ranks(cal_ranks[, 1L], max_rank, param_names = "a")
  expect_equal(sbc_1d$params$a$ks_stat, sbc_cal$params$a$ks_stat, tolerance = 1e-14)

  # 2. so_sbc_from_draws & so_sbc_check: calibrated Normal-Normal PASS vs underdispersed N7 FAIL
  prior_draws <- matrix(rnorm(n_sims), nrow = n_sims, ncol = 1L)
  post_good <- array(0.0, dim = c(n_sims, max_rank, 1L))
  post_bad <- array(0.0, dim = c(n_sims, max_rank, 1L))
  for (s in seq_len(n_sims)) {
    y_sim <- prior_draws[s, 1L] + rnorm(1L)
    post_good[s, , 1L] <- rnorm(max_rank, mean = 0.5 * y_sim, sd = sqrt(0.5))
    post_bad[s, , 1L] <- rnorm(max_rank, mean = 0.5 * y_sim, sd = sqrt(0.5) / 3.5)
  }
  sbc_g <- so_sbc_from_draws(prior_draws, post_good, param_names = "mu", seed = 42L)
  sbc_b <- so$bayes$sbc_from_draws(prior_draws, post_bad, param_names = "mu", seed = 42L)
  expect_true(sbc_g$passed)
  expect_false(sbc_b$passed)
  expect_lt(sbc_b$min_p_value, 0.001)

  # so_sbc_check with variable draw counts per simulation
  sbc_cb_ok <- so_sbc_check(
    function(s) {
      extra <- if (s %% 2L == 0L) 3L else 0L
      list(
        theta = prior_draws[s, 1L],
        posterior_draws = c(post_good[s, , 1L], rnorm(extra, mean = 0.5 * prior_draws[s, 1L], sd = sqrt(0.5)))
      )
    },
    n_sims = n_sims,
    param_names = "mu",
    n_post_draws = max_rank,
    seed = 42L
  )
  expect_true(sbc_cb_ok$passed)

  # 3. so_loo_pit, so_loo_pit_continuous, so_loo_pit_discrete, so_loo_pit_discrete_cdf + N7
  n_chains <- 2L
  n_draws <- 120L
  n_obs <- 60L
  y <- rnorm(n_obs)
  mu_draws <- array(rnorm(n_chains * n_draws, 0, 0.05), dim = c(n_chains, n_draws, 1L))
  y_rep <- array(0.0, dim = c(n_chains, n_draws, n_obs))
  log_lik <- array(0.0, dim = c(n_chains, n_draws, n_obs))
  for (c_i in seq_len(n_chains)) {
    for (d_i in seq_len(n_draws)) {
      mu_cd <- mu_draws[c_i, d_i, 1L]
      y_rep[c_i, d_i, ] <- rnorm(n_obs, mean = mu_cd, sd = 1.0)
      log_lik[c_i, d_i, ] <- stats::dnorm(y, mean = mu_cd, sd = 1.0, log = TRUE)
    }
  }
  lp_dir <- so_loo_pit(y, y_rep, log_lik, discrete = FALSE, alpha = 0.05)
  lp_cont <- so_loo_pit_continuous(y, y_rep, log_lik, alpha = 0.05)
  expect_identical(lp_dir$u_values, lp_cont$u_values)
  expect_true(lp_cont$pass_simultaneous_envelope)

  # Misspecified overdispersed model -> LOO-PIT N7 failure
  y_over <- rnorm(n_obs, 0, 3.5)
  ll_over <- array(0.0, dim = c(n_chains, n_draws, n_obs))
  for (c_i in seq_len(n_chains)) {
    for (d_i in seq_len(n_draws)) {
      ll_over[c_i, d_i, ] <- stats::dnorm(y_over, mean = mu_draws[c_i, d_i, 1L], sd = 1.0, log = TRUE)
    }
  }
  lp_bad <- so_loo_pit_continuous(y_over, y_rep, ll_over, alpha = 0.05)
  expect_lt(lp_bad$ecdf_p_value, 0.001)

  # Discrete & analytical CDF LOO-PIT
  lam <- 4.0
  y_cnt <- as.numeric(rpois(n_obs, lam))
  lam_draws <- matrix(exp(log(lam) + rnorm(n_chains * n_draws, 0, 0.02)), nrow = n_chains, ncol = n_draws)
  y_rep_cnt <- array(0.0, dim = c(n_chains, n_draws, n_obs))
  ll_cnt <- array(0.0, dim = c(n_chains, n_draws, n_obs))
  cdf_lo <- array(0.0, dim = c(n_chains, n_draws, n_obs))
  cdf_hi <- array(0.0, dim = c(n_chains, n_draws, n_obs))
  for (c_i in seq_len(n_chains)) {
    for (d_i in seq_len(n_draws)) {
      l_cd <- lam_draws[c_i, d_i]
      y_rep_cnt[c_i, d_i, ] <- rpois(n_obs, l_cd)
      ll_cnt[c_i, d_i, ] <- stats::dpois(y_cnt, l_cd, log = TRUE)
      cdf_lo[c_i, d_i, ] <- ifelse(y_cnt > 0, stats::ppois(y_cnt - 1.0, l_cd), 0.0)
      cdf_hi[c_i, d_i, ] <- stats::ppois(y_cnt, l_cd)
    }
  }
  lp_disc <- so_loo_pit_discrete(y_cnt, y_rep_cnt, ll_cnt, seed = 99L, alpha = 0.05)
  expect_true(all(lp_disc$u_values >= 0.0 & lp_disc$u_values <= 1.0))
  lp_cdf <- so_loo_pit_discrete_cdf(cdf_lo, cdf_hi, ll_cnt, seed = 99L, alpha = 0.05)
  expect_true(lp_cdf$pass_simultaneous_envelope)

  # 4. so_ess_adjusted_bh_test (list, data.frame, reference idata + N4 biased failure)
  mb <- so_bayes_model()
  mb$normal("a", 0.0, 1.0)
  mb$normal("b", 2.0, 0.5)
  cm <- mb$compile()
  id_cand <- so_sample_nuts(cm, n_chains = 4L, n_warmup = 200L, n_draws = 300L, seed = 42L)
  id_ref <- so_sample_nuts(cm, n_chains = 4L, n_warmup = 200L, n_draws = 500L, seed = 99L)

  bh_list <- so_ess_adjusted_bh_test(id_cand, list(a = c(0.0, 1.0), b = c(2.0, 0.5)), q = 0.001, max_r_hat = 1.05, min_ess = 100.0)
  expect_true(bh_list$passed)
  expect_identical(bh_list$bh_rejected, 0L)
  expect_true(is.data.frame(bh_list$params))
  expect_equal(bh_list$p_values, 2.0 * stats::pnorm(-abs(bh_list$z_scores)), tolerance = 1e-11)

  bh_df <- so_ess_adjusted_bh_test(
    id_cand,
    data.frame(name = c("a", "b"), mean = c(0.0, 2.0), sd = c(1.0, 0.5), stringsAsFactors = FALSE)
  )
  expect_equal(bh_df$z_scores, bh_list$z_scores, tolerance = 1e-14)

  bh_draws <- so$bayes$ess_adjusted_bh_test(id_cand, id_ref, q = 0.001, max_r_hat = 1.05, min_ess = 100.0)
  expect_true(bh_draws$passed)

  # ADR-008 N4: biased reference MUST fail BH calibration
  bh_biased <- so_ess_adjusted_bh_test(id_cand, list(a = c(1.5, 1.0), b = c(2.0, 0.5)))
  expect_false(bh_biased$passed)
  expect_gte(bh_biased$bh_rejected, 1L)
  expect_true(any(vapply(bh_biased$failures, function(f) identical(f$kind, "bh_rejected"), logical(1L))))
})

test_that("Wave A4c draws table & Arrow export reject reserved chain/draw collisions cleanly", {
  mb <- so_bayes_model()
  mb$normal("alpha", 0.0, 1.0)
  mb$normal("beta", 1.0, 0.5)
  idata <- so_sample_nuts(mb, n_chains = 2L, n_warmup = 50L, n_draws = 40L, seed = 7L)

  df <- as.data.frame(idata)
  expect_true(is.data.frame(df))
  expect_identical(nrow(df), 80L)
  expect_identical(names(df), c("chain", "draw", "alpha", "beta"))
  expect_identical(df$chain, rep(1L:2L, each = 40L))
  expect_identical(df$draw, rep(seq_len(40L), times = 2L))
  mat <- so_bayes_draws(idata)
  expect_equal(df$alpha, unname(mat[, "alpha"]), tolerance = 1e-15)
  expect_equal(df$beta, unname(mat[, "beta"]), tolerance = 1e-15)

  if (requireNamespace("nanoarrow", quietly = TRUE)) {
    stream <- so_idata_to_arrow(idata)
    expect_s3_class(stream, "nanoarrow_array_stream")
  } else {
    expect_error(so_idata_to_arrow(idata), "nanoarrow")
  }

  # Reserved parameter name collision ("chain" / "draw") rejected unconditionally
  for (reserved in c("chain", "draw")) {
    mb_r <- so_bayes_model()
    mb_r$normal(reserved, 0.0, 1.0)
    id_r <- so_sample_nuts(mb_r, n_chains = 2L, n_warmup = 20L, n_draws = 20L, seed = 5L)
    expect_error(as.data.frame(id_r), reserved)
    expect_error(so_idata_to_arrow(id_r), reserved)
    expect_true(reserved %in% colnames(so_bayes_draws(id_r)))
  }

  # Strict unused ... rejection
  expect_error(as.data.frame(idata, unknown_arg = 1L), "unused")
  expect_error(summary(idata, unknown_arg = 1L), "unused")
})

test_that("Wave A4bc strict R FFI hygiene & ADR-008 N6 data hygiene (Bool/I64 missing='omit', Inf, NA_logical_, fractional ints)", {
  df_ok <- data.frame(y = c(1.0, 2.0, 3.0, 4.0, 5.0, 6.0), x = c(0.0, 1.0, 2.0, 3.0, 4.0, 5.0))

  # 1. N6: missing = "propagate" refused; unconditional ±Inf rejected even under missing = "omit"
  expect_error(so_bayes_formula(y ~ x, df_ok, missing = "propagate"), "propagate")
  df_inf <- df_ok
  df_inf$y[2L] <- Inf
  expect_error(so_bayes_formula(y ~ x, df_inf, missing = "omit"), "Inf")
  df_ninf <- df_ok
  df_ninf$x[3L] <- -Inf
  expect_error(so_bayes_formula(y ~ x, df_ninf, missing = "omit"), "Inf")

  # 2. N6: lossless i64 <= 2^53 & family domain checks + unsupported S3 class rejection
  expect_error(
    so_bayes_formula(y ~ x, data.frame(y = c(1, 2, 2^53 + 2, 4, 5), x = 1:5), family = "poisson")
  )
  expect_error(
    so_bayes_formula(y ~ x, data.frame(y = c(-1, 1, 2, 3, 4), x = 1:5), family = "poisson")
  )
  expect_error(
    so_bayes_formula(y ~ x, data.frame(y = c(0, 1, 2, 0, 1), x = 1:5), family = "bernoulli")
  )
  df_date <- data.frame(y = 1:5, x = as.Date("2020-01-01") + 0:4)
  expect_error(so_bayes_formula(y ~ x, df_date), "S3 class")

  # 3. Preserve Bool / I64 under missing = "omit" (NEVER silently widen to F64!)
  df_bool_na <- data.frame(
    y = c(1.2, 2.1, 3.5, 4.0, 5.2, 6.1, 7.3),
    flag = c(FALSE, TRUE, NA, TRUE, FALSE, TRUE, FALSE),
    k = c(1L, 2L, 3L, NA_integer_, 5L, 6L, 7L),
    g = c(10L, 10L, 20L, 20L, 20L, 10L, 10L)
  )
  fm_bool <- so_bayes_formula(y ~ flag + k + (1 | g), data = df_bool_na, missing = "omit")
  expect_identical(fm_bool$kept_rows(), c(1L, 2L, 5L, 6L, 7L))
  # Because `flag` stayed OwnedColumn::Bool (not widened to F64), so-formula names the dummy `flagTRUE` (or `flag`)
  # AND `(1 | flag)` works cleanly as a 2-level boolean grouping factor!
  fm_bool_re <- so_bayes_formula(y ~ k + (1 | flag), data = df_bool_na, missing = "omit")
  expect_identical(fm_bool_re$kept_rows(), c(1L, 2L, 5L, 6L, 7L))
  expect_identical(fm_bool_re$random_effect_blocks()[[1L]]$group_levels, c("false", "true"))

  # 4. Ragged list & NA_character_ rejections
  expect_error(so_bayes_formula(y ~ x, list(y = c(1, 2, 3), x = c(1, 2))), "length")
  expect_error(so_bayes_formula(NA_character_, df_ok))
  expect_error(so_bayes_formula(y ~ x, df_ok, family = NA_character_))
  expect_error(so_bayes_formula(y ~ x, df_ok, offset_col = NA_character_))
  expect_error(so_bayes_formula(y ~ x, df_ok, binomial_trials_col = NA_character_))
  expect_error(so_sbc_from_ranks(matrix(c(0L, 1L, 2L, 3L), ncol = 1L), 5L, param_names = NA_character_))

  # 5. NA_logical_ rejected (zero isTRUE silent coercion!) & fractional ints rejected
  expect_error(so_bayes_formula(y ~ x, df_ok, center_predictors = NA))
  expect_error(so_bayes_formula(y ~ x, df_ok, center_predictors = 1L))
  expect_error(so_fit_bayes_formula(y ~ x, df_ok, method = "laplace", mass_matrix = "bogus"))
  expect_error(so_fit_bayes_formula(y ~ x, df_ok, method = "laplace", mass_matrix = "low_rank", max_rank = 0L))
  expect_error(so_fit_bayes_formula(y ~ x, df_ok, method = "laplace", max_rank = 2.5))
  expect_error(so_fit_bayes_formula(y ~ x, df_ok, method = "laplace", hdi_prob = 1.5))
  expect_error(so_fit_bayes_formula(y ~ x, df_ok, method = "laplace", n_draws = 10.5))
  expect_error(so_fit_bayes_formula(y ~ x, df_ok, method = "laplace", seed = NA_integer_))
  expect_error(so_loo_pit(c(0.1, 0.2), array(1.0, c(2L, 4L, 2L)), array(0.0, c(2L, 4L, 2L)), discrete = NA))
  expect_error(so_loo_pit(c(0.1, 0.2), array(1.0, c(2L, 4L, 2L)), array(0.0, c(2L, 4L, 2L)), discrete = 1L))
  expect_error(so_sbc_from_ranks(matrix(c(0L, 1L), ncol = 1L), max_rank = 5.5))
  expect_error(so_sbc_from_ranks(matrix(c(0L, 1L), ncol = 1L), max_rank = TRUE))
  expect_error(so_sbc_from_ranks(matrix(c(0.5, 1.0), ncol = 1L), max_rank = 5L))

  cm_f2 <- build_fixture_f2_model()
  expect_error(so_fit_marginal_laplace(cm_f2, c(1L, 2L, 3L), c(4L, 5L, 6L, 7L), compute_outer_hessian = NA))
  expect_error(so_fit_marginal_laplace(cm_f2, c(1L, 2L, 3L), c(4L, 5L, 6L, 7L), inner_max_iter = 5.5))

  # 6. Unknown kwargs rejected cleanly
  expect_error(so_bayes_formula(y ~ x, df_ok, nonexistent_kwarg = 1L))
  expect_error(so_fit_bayes_formula(y ~ x, df_ok, nonexistent_kwarg = 1L))
})

test_that("Phase C Round 1 regressions S1-S4 (dot subtraction, non-binomial trials, VI n_draws<4, sampler bounds, BH param_names/dups, S3 class rejection)", {
  # S1.1: Wildcard `.` subtraction / cancellation / interaction under missing = "omit"
  df_dot <- data.frame(
    y = c(1.0, 2.0, 3.0, 4.0, 5.0),
    x = c(0.1, 0.2, 0.3, 0.4, 0.5),
    x.1 = c(1.0, 1.5, 2.0, 2.5, 3.0),
    unused_int = c(1L, NA_integer_, 3L, 4L, 5L),
    unused_lgl = c(TRUE, NA, FALSE, TRUE, FALSE),
    unused_dbl = c(1.0, NA_real_, 3.0, 4.0, 5.0)
  )
  fm_dot_sub <- so_bayes_formula(
    y ~ . - unused_int - unused_lgl - unused_dbl,
    data = df_dot,
    missing = "omit"
  )
  expect_identical(fm_dot_sub$n_obs(), 5L)
  expect_identical(fm_dot_sub$kept_rows(), 1L:5L)
  expect_true(all(c("x", "x.1") %in% fm_dot_sub$fixed_effect_names()))

  fm_dot_cancel <- so_bayes_formula(y ~ (. + x) - ., data = df_dot, missing = "omit")
  expect_identical(fm_dot_cancel$n_obs(), 5L)
  expect_identical(fm_dot_cancel$kept_rows(), 1L:5L)

  fm_dot_interact <- so_bayes_formula(
    y ~ x : (. - unused_int - unused_lgl - unused_dbl),
    data = df_dot,
    missing = "omit"
  )
  expect_identical(fm_dot_interact$n_obs(), 5L)
  expect_identical(fm_dot_interact$kept_rows(), 1L:5L)

  # S1.2: Non-Binomial family rejects binomial_trials_col and binomial_trials cleanly
  df1 <- data.frame(y = 1:6 + 0.0, x = (1:6) / 10, z_int = c(1L, 2L, 3L, NA_integer_, 5L, 6L))
  expect_error(
    so_bayes_formula(y ~ x, data = df1, family = "gaussian", binomial_trials_col = "z_int", missing = "omit"),
    "binomial"
  )
  expect_error(
    so_bayes_formula(y ~ x, data = df1[, 1:2], family = "gaussian", binomial_trials = c(10, NA, 10, 10, 10, 10), missing = "omit"),
    "binomial"
  )
  expect_error(
    so_bayes_formula(y ~ x, data = df1[, 1:2], family = "poisson", binomial_trials = rep(10, 6)),
    "binomial"
  )

  # S2.1: VI/Laplace with 1 <= n_draws < 4 succeeds with summary = NULL (and summary populated when >= 4)
  df_s <- data.frame(
    y = c(1.1, 2.0, 2.9, 4.1, 5.0, 5.9),
    x = as.double(1:6),
    g = factor(c("a", "a", "b", "b", "c", "c"))
  )
  for (vi_meth in c("laplace", "advi", "pathfinder")) {
    fit_small <- so_fit_bayes_formula(y ~ x, data = df_s, method = vi_meth, n_draws = 2L, seed = 7L)
    expect_null(fit_small$summary)
    expect_identical(fit_small$idata$n_draws, 2L)
  }

  # S2.2: Upfront sampler domain validation across ALL methods (including marginal_laplace)
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", n_draws = -5L), "n_draws")
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", n_chains = 0L), "n_chains")
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", n_warmup = -1L), "n_warmup")
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", max_treedepth = 0L), "max_treedepth")
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", max_treedepth = 15L), "max_treedepth")
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", target_accept = 99), "target_accept")
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", target_accept = 0.01), "target_accept")
  expect_error(so_fit_bayes_formula(y ~ x + (1 | g), data = df_s, method = "marginal_laplace", seed = -1L), "seed")

  # S2.3: Non-NULL max_rank rejected when mass_matrix != low_rank; Python-parity aliases accepted
  fm_s <- so_bayes_formula(y ~ x, data = df_s)
  expect_error(so_fit_bayes_formula(y ~ x, data = df_s, method = "laplace", mass_matrix = "fisher_diag", max_rank = 4L), "max_rank")
  expect_error(fm_s$sample_nuts(n_chains = 2L, n_warmup = 20L, n_draws = 20L, mass_matrix = "diag", max_rank = 4L), "max_rank")
  expect_error(fm_s$sample_walnuts(n_chains = 2L, n_warmup = 20L, n_draws = 20L, mass_matrix = "dense", max_rank = 4L), "max_rank")
  fit_alias_fd <- so_fit_bayes_formula(y ~ x, data = df_s, method = "laplace", mass_matrix = "fisher", n_draws = 10L)
  expect_true(fit_alias_fd$converged)
  fit_alias_lr <- so_fit_bayes_formula(y ~ x, data = df_s, method = "laplace", mass_matrix = "fisher_low_rank", max_rank = 3L, n_draws = 10L)
  expect_true(fit_alias_lr$converged)

  # S3: BH test unknown/misspelled param_names, order parity, duplicates, and partial-named lists
  mb_bh <- so_bayes_model()
  mb_bh$normal("a", 0.0, 1.0)
  mb_bh$normal("b", 2.0, 0.5)
  cm_bh <- mb_bh$compile()
  id_bh <- so_sample_nuts(cm_bh, n_chains = 2L, n_warmup = 100L, n_draws = 200L, seed = 42L)
  id_bh_ref <- so_sample_nuts(cm_bh, n_chains = 2L, n_warmup = 100L, n_draws = 250L, seed = 99L)
  ref_df <- data.frame(name = c("a", "b"), mean = c(0.0, 2.0), sd = c(1.0, 0.5), stringsAsFactors = FALSE)
  ref_bad <- data.frame(name = c("a", "b"), mean = c(0.0, 100.0), sd = c(1.0, 0.5), stringsAsFactors = FALSE)

  # Unknown/misspelled param_names rejected identically across data.frame, list, and idata references
  expect_error(so_ess_adjusted_bh_test(id_bh, ref_bad, param_names = c("a", "TYPO_b")), "TYPO_b")
  expect_error(so_ess_adjusted_bh_test(id_bh, list(a = c(0, 1), b = c(100, 0.5)), param_names = c("a", "TYPO_b")), "TYPO_b")
  expect_error(so_ess_adjusted_bh_test(id_bh, id_bh_ref, param_names = c("a", "TYPO_b")))

  # Order preservation matches so_bayes_idata reference identically
  bh_ord_df <- so_ess_adjusted_bh_test(id_bh, ref_df, param_names = c("b", "a"))
  bh_ord_list <- so_ess_adjusted_bh_test(id_bh, list(a = c(0, 1), b = c(2, 0.5)), param_names = c("b", "a"))
  bh_ord_id <- so_ess_adjusted_bh_test(id_bh, id_bh_ref, param_names = c("b", "a"))
  expect_identical(bh_ord_df$params$name, c("b", "a"))
  expect_identical(bh_ord_list$params$name, c("b", "a"))
  expect_identical(bh_ord_id$params$name, c("b", "a"))

  # Duplicate names in reference or param_names rejected cleanly
  expect_error(so_ess_adjusted_bh_test(id_bh, rbind(ref_df, ref_df)), "duplicate")
  expect_error(so_ess_adjusted_bh_test(id_bh, list(a = c(0, 1), a = c(0, 1))), "duplicate")
  expect_error(
    so_ess_adjusted_bh_test(id_bh, list(list(name = "a", mean = 0, sd = 1), list(name = "a", mean = 0, sd = 1))),
    "duplicate"
  )
  expect_error(so_ess_adjusted_bh_test(id_bh, ref_df, param_names = c("a", "a")), "duplicate")
  expect_error(so_ess_adjusted_bh_test(id_bh, id_bh_ref, param_names = c("a", "a")), "duplicate")
  # Partially-named / NA-named list rejected with clear error
  expect_error(
    so_ess_adjusted_bh_test(id_bh, stats::setNames(list(c(0, 1), c(2, 0.5)), c("a", NA_character_))),
    "missing \\(NA\\) or empty element names"
  )

  # S4.1: Reject S3 classed objects (bit64::integer64, Date, POSIXct, ts)
  i64_s3 <- structure(c(1, 2, 3, 4), class = "integer64")
  date_s3 <- as.Date("2025-01-01") + 0:3
  ts_s3 <- stats::ts(0:3)
  expect_error(so_loo_pit(i64_s3, array(0.0, c(2L, 5L, 4L)), array(-1.0, c(2L, 5L, 4L))), "S3 class")
  expect_error(so_loo_pit(date_s3, array(0.0, c(2L, 5L, 4L)), array(-1.0, c(2L, 5L, 4L))), "S3 class")
  expect_error(so_sbc_from_ranks(ts_s3, max_rank = 3L), "S3 class")
  expect_error(so_sbc_from_ranks(i64_s3, max_rank = 3L), "S3 class")
  expect_error(so_sbc_from_draws(i64_s3, matrix(0.0, nrow = 4L, ncol = 3L)), "S3 class")
  expect_error(so_sparse_spd_trace_ainv_b(structure(1L, class = "integer64"), c(0L, 1L), 0L, 1.0, c(0L, 1L), 0L, 1.0))

  # S4.2: Direct call to as.data.frame.so_bayes_idata rejects non-so_bayes_idata cleanly
  expect_error(as.data.frame.so_bayes_idata(list(a = 1)), "so_bayes_idata")

  # R2-S1: Subtracted i(g, x_int) & sunab(cohort_int, period_int) match factor/so-formula dot exclusion
  df_i_lgl <- data.frame(
    y = c(1.0, 2.0, 3.0, 4.0, 5.0),
    z = c(0.1, 0.2, 0.3, 0.4, 0.5),
    g = c(TRUE, NA, FALSE, TRUE, FALSE),
    x_int = c(10L, 20L, NA_integer_, 40L, 50L)
  )
  df_i_fac <- transform(df_i_lgl, g = factor(c("true", NA, "false", "true", "false")))
  fm_i_lgl <- so_bayes_formula(y ~ . - i(g, x_int), data = df_i_lgl, missing = "omit")
  fm_i_fac <- so_bayes_formula(y ~ . - i(g, x_int), data = df_i_fac, missing = "omit")
  expect_identical(fm_i_lgl$n_obs(), 4L)
  expect_identical(fm_i_lgl$kept_rows(), c(1L, 2L, 4L, 5L))
  expect_identical(fm_i_lgl$kept_rows(), fm_i_fac$kept_rows())
  expect_identical(fm_i_lgl$fixed_effect_names(), fm_i_fac$fixed_effect_names())

  df_sun <- data.frame(
    y = c(1.0, 2.0, 3.0, 4.0, 5.0),
    z = c(0.1, 0.2, 0.3, 0.4, 0.5),
    cohort_int = c(2L, NA_integer_, 2L, 0L, 0L),
    period_int = c(1L, 2L, 3L, NA_integer_, 1L)
  )
  fm_sun <- so_bayes_formula(y ~ . - sunab(cohort_int, period_int), data = df_sun, missing = "omit")
  expect_identical(fm_sun$n_obs(), 5L)
  expect_identical(fm_sun$kept_rows(), 1L:5L)

  # R2 minor guard: S3 list objects (e.g., lm or custom S3 list) rejected in so_ess_adjusted_bh_test
  lm_obj <- stats::lm(y ~ x, data = df_s)
  expect_error(so_ess_adjusted_bh_test(id_bh, lm_obj), "S3 class")
  expect_error(
    so_ess_adjusted_bh_test(id_bh, structure(list(a = c(0, 1)), class = "custom_s3")),
    "S3 class"
  )
})
