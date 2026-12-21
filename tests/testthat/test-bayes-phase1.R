test_that("ModelBuilder algebra & vector reduction ops match exact closed-form identities", {
  m <- so_bayes_model()
  m$normal_vec("x", 3L, 0.0, 1.0)
  m$half_normal("pos", 1.0)
  m$ln_1p("d_ln1p", "pos")
  m$square("d_sq", "x[0]")
  m$tanh("d_tanh", "x[0]")
  m$softplus("d_sp", "x[0]")
  m$lgamma("d_lg", "pos")
  m$dot("d_dot", "x", "x")
  m$linear_combination("d_lc", c(1.5, -2.0, 0.5), "x")
  m$sum("d_sum", "x")
  m$logsumexp("d_lse", "x")

  cm <- m$compile()
  expect_s3_class(cm, "so_bayes_compiled_model")
  expect_identical(cm$unconstrained_dim(), 4L)
  expect_output(print(cm), "Compiled Bayesian Model")

  z <- c(0.8, -1.2, 0.4, log(2.5))
  c_vals <- cm$constrain_draw(z)
  x_v <- z[1:3]
  pos_v <- exp(z[4L])

  expect_equal(unname(c_vals["d_ln1p"]), log1p(pos_v), tolerance = 1e-12)
  expect_equal(unname(c_vals["d_sq"]), x_v[1L]^2, tolerance = 1e-12)
  expect_equal(unname(c_vals["d_tanh"]), tanh(x_v[1L]), tolerance = 1e-12)
  expect_equal(unname(c_vals["d_sp"]), log1p(exp(x_v[1L])), tolerance = 1e-12)
  expect_equal(unname(c_vals["d_lg"]), lgamma(pos_v), tolerance = 1e-12)
  expect_equal(unname(c_vals["d_dot"]), sum(x_v^2), tolerance = 1e-12)
  expect_equal(unname(c_vals["d_lc"]), sum(c(1.5, -2.0, 0.5) * x_v), tolerance = 1e-12)
  expect_equal(unname(c_vals["d_sum"]), sum(x_v), tolerance = 1e-12)
  lse_ref <- max(x_v) + log(sum(exp(x_v - max(x_v))))
  expect_equal(unname(c_vals["d_lse"]), lse_ref, tolerance = 1e-12)

  lg <- cm$eval_logp_and_grad(z)
  expect_true(is.finite(lg$logp))
  expect_length(lg$grad, 4L)
  expect_true(all(is.finite(lg$grad)))
  expect_equal(cm$eval_logp(z), lg$logp, tolerance = 1e-12)
})

test_that("ModelBuilder new scalar, vector, and structured priors + likelihoods + potentials match exact targets", {
  # 1. Conjugate Inverse-Gamma variance model:
  #    sigma2 ~ InvGamma(alpha0 = 3, beta0 = 2), y_i ~ Normal(0, sqrt(sigma2))
  #    Exact posterior: InvGamma(alpha0 + n/2, beta0 + 0.5 * sum(y^2))
  y_var <- c(-1.1, 0.9, 1.4, -0.8, 1.2, -1.3, 0.7, 1.0)
  n_var <- length(y_var)
  alpha_post <- 3.0 + n_var / 2.0
  beta_post <- 2.0 + 0.5 * sum(y_var^2)
  exact_mean_s2 <- beta_post / (alpha_post - 1.0)

  m_ig <- so_bayes_model()
  m_ig$inverse_gamma("sigma2", shape = 3.0, scale = 2.0)
  m_ig$deterministic("sigma", "sqrt", "sigma2")
  m_ig$observe_normal("y", mu = 0.0, sigma = "sigma", y = y_var)
  id_ig <- so_sample_nuts(m_ig, n_chains = 2L, n_warmup = 300L, n_draws = 400L, seed = 11L)
  sum_ig <- summary(id_ig)
  expect_equal(sum_ig$mean[sum_ig$param == "sigma2"], exact_mean_s2, tolerance = 0.15)
  expect_true(all(so_bayes_draws(id_ig, "sigma2") > 0))

  # 2. Laplace prior + custom log-potential (add_potential):
  #    mu ~ Normal(0, 10) + potential -0.5 * (mu - 3)^2 / 0.25 => exact Gaussian mode
  m_pot <- so_bayes_model()
  m_pot$normal("mu", 0.0, 10.0)
  m_pot$deterministic("diff", "sub", "mu", 3.0)
  m_pot$square("sq", "diff")
  m_pot$deterministic("pot", "mul", -2.0, "sq")
  m_pot$add_potential("quad_pot", "pot")
  lap_pot <- so_fit_laplace(m_pot, n_draws = 400L, seed = 13L)
  exact_mu_pot <- (3.0 / 0.25) / (1.0 / 100.0 + 1.0 / 0.25)
  expect_equal(lap_pot$mode_constrained[1L], exact_mu_pot, tolerance = 1e-5)

  m_lap <- so_bayes_model()
  m_lap$laplace("theta", loc = 0.0, scale = 1.0)
  m_lap$observe_normal("y", mu = "theta", sigma = 0.5, y = c(1.8, 2.1, 1.9, 2.2))
  id_lap <- so_sample_nuts(m_lap, n_chains = 2L, n_warmup = 250L, n_draws = 300L, seed = 14L)
  expect_gt(summary(id_lap)$mean[1L], 1.5)
  expect_lt(summary(id_lap)$mean[1L], 2.2)

  # 3. Ordered Normal + observe_normal_vec: strictly increasing draws
  m_ord <- so_bayes_model()
  m_ord$ordered_normal("c", dim = 3L, mu = 0.0, sigma = 3.0)
  m_ord$observe_normal_vec("y", mu = "c", sigma = 0.5, y = c(-2.0, 0.2, 2.5))
  id_ord <- so_sample_nuts(m_ord, n_chains = 2L, n_warmup = 250L, n_draws = 300L, seed = 15L)
  d_ord <- so_bayes_draws(id_ord)
  expect_true(all(d_ord[, "c[0]"] < d_ord[, "c[1]"]))
  expect_true(all(d_ord[, "c[1]"] < d_ord[, "c[2]"]))

  # 4. observe_normal_known_sd exact conjugate mode
  y_k <- c(4.0, -2.0, 1.5)
  s_k <- c(1.0, 2.0, 0.5)
  m_ksd <- so_bayes_model()
  m_ksd$normal_vec("theta", dim = 3L, mu = 0.0, sigma = 2.0)
  m_ksd$observe_normal_known_sd("y", mu = "theta", sigma = s_k, y = y_k)
  lap_ksd <- so_fit_laplace(m_ksd, n_draws = 300L, seed = 16L)
  exact_theta <- (y_k / s_k^2) / (1.0 / 4.0 + 1.0 / s_k^2)
  expect_equal(lap_ksd$mode_constrained, exact_theta, tolerance = 1e-5)

  # 5. exponential_vec + observe_normal_vec_sd
  m_vsd <- so_bayes_model()
  m_vsd$normal_vec("mu", dim = 2L, mu = 0.0, sigma = 3.0)
  m_vsd$exponential_vec("sd", dim = 2L, rate = 1.0)
  m_vsd$observe_normal_vec_sd("y", mu = "mu", sigma = "sd", y = c(1.2, -0.8))
  id_vsd <- so_sample_nuts(m_vsd, n_chains = 2L, n_warmup = 200L, n_draws = 250L, seed = 17L)
  expect_true(all(so_bayes_draws(id_vsd, "sd[0]") > 0))
  expect_true(all(so_bayes_draws(id_vsd, "sd[1]") > 0))

  # 6. student_t_vec + observe_student_t
  m_st <- so_bayes_model()
  m_st$student_t_vec("loc", dim = 2L, df = 5.0, loc = 0.0, scale = 3.0)
  m_st$observe_student_t("y", df = 4.0, loc = "loc", scale = 1.0, y = c(2.0, -2.0))
  id_st <- so_sample_nuts(m_st, n_chains = 2L, n_warmup = 200L, n_draws = 250L, seed = 18L)
  s_st <- summary(id_st)
  expect_gt(s_st$mean[s_st$param == "loc[0]"], 0.8)
  expect_lt(s_st$mean[s_st$param == "loc[1]"], -0.8)

  # 7. gamma_vec + observe_exponential (conjugate: Gamma(2 + 1, 1 + y)) & observe_gamma
  m_ge <- so_bayes_model()
  m_ge$gamma_vec("rate", dim = 2L, shape = 2.0, rate = 1.0)
  m_ge$observe_exponential("y", rate = "rate", y = c(0.5, 2.0))
  id_ge <- so_sample_nuts(m_ge, n_chains = 2L, n_warmup = 300L, n_draws = 400L, seed = 19L)
  s_ge <- summary(id_ge)
  expect_equal(s_ge$mean[s_ge$param == "rate[0]"], 3.0 / 1.5, tolerance = 0.25)
  expect_equal(s_ge$mean[s_ge$param == "rate[1]"], 3.0 / 3.0, tolerance = 0.20)

  m_gam <- so_bayes_model()
  m_gam$gamma("rate", shape = 2.0, rate = 1.0)
  m_gam$observe_gamma("y", shape = 3.0, rate = "rate", y = c(1.5, 2.0, 1.8, 2.2))
  id_gam <- so_sample_nuts(m_gam, n_chains = 2L, n_warmup = 250L, n_draws = 300L, seed = 20L)
  # Exact conjugate: Gamma(2 + 4*3, 1 + sum(y)) => mean = 14 / 8.5
  expect_equal(summary(id_gam)$mean[1L], 14.0 / 8.5, tolerance = 0.15)

  # 8. beta_vec + observe_beta + observe_bernoulli_logit
  m_beta <- so_bayes_model()
  m_beta$beta_vec("a", dim = 2L, alpha = 2.0, beta = 2.0)
  m_beta$observe_beta("y", alpha = "a", beta = c(2.0, 2.0), y = c(0.35, 0.45))
  id_beta <- so_sample_nuts(m_beta, n_chains = 2L, n_warmup = 200L, n_draws = 250L, seed = 21L)
  d_beta <- so_bayes_draws(id_beta)
  expect_true(all(d_beta > 0 & d_beta < 1))

  m_blog <- so_bayes_model()
  m_blog$normal("eta", 0.0, 2.0)
  m_blog$observe_bernoulli_logit("y", logit_p = "eta", y = c(1, 1, 1, 1, 0, 1, 1, 1))
  id_blog <- so_sample_nuts(m_blog, n_chains = 2L, n_warmup = 250L, n_draws = 300L, seed = 22L)
  expect_gt(summary(id_blog)$mean[1L], 0.5)

  # 9. dirichlet + dirichlet_vars + observe_multinomial
  m_dm <- so_bayes_model()
  m_dm$dirichlet("p", c(2.0, 2.0, 2.0))
  m_dm$observe_multinomial("k", probs = "p", counts = c(20L, 50L, 30L))
  id_dm <- so_sample_nuts(m_dm, n_chains = 2L, n_warmup = 300L, n_draws = 400L, seed = 23L)
  d_dm <- so_bayes_draws(id_dm)
  expect_equal(rowSums(d_dm), rep(1.0, nrow(d_dm)), tolerance = 1e-12)
  # Exact conjugate posterior means: (2 + k) / 106
  s_dm <- summary(id_dm)
  expect_equal(s_dm$mean, c(22, 52, 32) / 106, tolerance = 0.03)

  m_dv <- so_bayes_model()
  m_dv$gamma_vec("alpha", dim = 3L, shape = 3.0, rate = 1.0)
  m_dv$dirichlet_vars("w", "alpha")
  m_dv$observe_multinomial("k", probs = "w", counts = c(15L, 35L, 50L))
  id_dv <- so_sample_nuts(m_dv, n_chains = 2L, n_warmup = 250L, n_draws = 300L, seed = 24L)
  d_dv <- so_bayes_draws(id_dv)
  w_cols <- d_dv[, c("w[0]", "w[1]", "w[2]")]
  expect_equal(rowSums(w_cols), rep(1.0, nrow(w_cols)), tolerance = 1e-12)
  expect_true(all(w_cols > 0))

  # 10. lkj_cholesky: unit-norm rows of lower-triangular Cholesky factor
  m_lkj <- so_bayes_model()
  m_lkj$lkj_cholesky("L", dim = 3L, eta = 2.0)
  id_lkj <- so_sample_nuts(m_lkj, n_chains = 2L, n_warmup = 200L, n_draws = 250L, seed = 25L)
  d_lkj <- so_bayes_draws(id_lkj)
  expect_identical(
    colnames(d_lkj),
    c("L[0,0]", "L[1,0]", "L[1,1]", "L[2,0]", "L[2,1]", "L[2,2]")
  )
  expect_equal(d_lkj[, "L[0,0]"], rep(1.0, nrow(d_lkj)), tolerance = 1e-12)
  expect_equal(
    d_lkj[, "L[1,0]"]^2 + d_lkj[, "L[1,1]"]^2,
    rep(1.0, nrow(d_lkj)),
    tolerance = 1e-12
  )
  expect_equal(
    d_lkj[, "L[2,0]"]^2 + d_lkj[, "L[2,1]"]^2 + d_lkj[, "L[2,2]"]^2,
    rep(1.0, nrow(d_lkj)),
    tolerance = 1e-12
  )
})

test_that("so_sample_metropolis and so_sample_slice match exact conjugate Normal-Normal posterior", {
  y_obs <- c(2.8, 3.1, 2.9, 3.3, 2.7, 3.0, 3.2, 2.9, 3.1, 3.0)
  n <- length(y_obs)
  sigma0 <- 2.0
  sigma <- 1.0
  prec_post <- 1 / sigma0^2 + n / sigma^2
  sd_post <- sqrt(1 / prec_post)
  mu_post <- (sum(y_obs) / sigma^2) / prec_post

  m <- so_bayes_model()
  m$normal("mu", 0.0, sigma0)
  m$observe_normal("y", mu = "mu", sigma = sigma, y = y_obs)

  # Adaptive Random-Walk Metropolis-Hastings + deterministic seed reproducibility
  mh1 <- so_sample_metropolis(
    m,
    n_chains = 2L,
    n_warmup = 600L,
    n_draws = 800L,
    compute_log_lik = TRUE,
    seed = 77L
  )
  mh2 <- so_sample_metropolis(
    m,
    n_chains = 2L,
    n_warmup = 600L,
    n_draws = 800L,
    compute_log_lik = TRUE,
    seed = 77L
  )
  expect_s3_class(mh1, "so_bayes_idata")
  expect_identical(mh1$method, "metropolis")
  expect_identical(so_bayes_draws(mh1), so_bayes_draws(mh2))
  s_mh <- summary(mh1)
  expect_equal(s_mh$mean[1L], mu_post, tolerance = 0.08)
  expect_equal(s_mh$sd[1L], sd_post, tolerance = 0.08)
  expect_lt(s_mh$r_hat[1L], 1.05)
  expect_true(is.finite(so_psis_loo(mh1)$elpd_loo))

  # Neal (2003) Coordinate-Wise Slice Sampler + compiled model compatibility
  cm <- m$compile()
  sl1 <- so_sample_slice(
    cm,
    n_chains = 2L,
    n_warmup = 250L,
    n_draws = 500L,
    compute_log_lik = TRUE,
    seed = 88L
  )
  sl2 <- so_sample_slice(
    cm,
    n_chains = 2L,
    n_warmup = 250L,
    n_draws = 500L,
    compute_log_lik = TRUE,
    seed = 88L
  )
  expect_s3_class(sl1, "so_bayes_idata")
  expect_identical(sl1$method, "slice")
  expect_identical(so_bayes_draws(sl1), so_bayes_draws(sl2))
  s_sl <- summary(sl1)
  expect_equal(s_sl$mean[1L], mu_post, tolerance = 0.08)
  expect_equal(s_sl$sd[1L], sd_post, tolerance = 0.08)
  expect_lt(s_sl$r_hat[1L], 1.05)
  expect_true(is.finite(so_waic(sl1)$elpd_waic))
})

test_that("so_hierarchical_normal_model and so_fit_hierarchical_normal fit Eight Schools cleanly", {
  y_8 <- c(28, 8, -3, 7, -1, 1, 18, 12)
  sigma_8 <- c(15, 10, 16, 11, 9, 11, 10, 18)

  # 1. Compiled non-centered model builder + predictive simulation
  cm_nc <- so_hierarchical_normal_model(y_8, sigma_8, centered = FALSE)
  expect_s3_class(cm_nc, "so_bayes_compiled_model")
  expect_identical(cm_nc$unconstrained_dim(), 10L)
  expect_identical(cm_nc$n_obs(), 8L)
  expect_true(all(c("mu", "tau", "theta[0]", "theta[7]") %in% cm_nc$param_names()))

  pp_prior <- cm_nc$sample_prior_predictive(n_draws = 25L, seed = 42L)
  expect_equal(nrow(pp_prior$obs_draws), 25L)
  expect_equal(ncol(pp_prior$obs_draws), 8L)

  # 2. Custom-configured centered model builder
  cm_c <- so_hierarchical_normal_model(
    y_8,
    sigma_8,
    centered = TRUE,
    mu_prior_loc = 5.0,
    mu_prior_scale = 10.0,
    tau_prior_scale = 5.0
  )
  expect_s3_class(cm_c, "so_bayes_compiled_model")
  expect_identical(cm_c$unconstrained_dim(), 10L)

  # 3. Full NUTS fit preset
  fit_8 <- so_fit_hierarchical_normal(
    y_8,
    sigma_8,
    centered = FALSE,
    n_chains = 2L,
    n_warmup = 350L,
    n_draws = 350L,
    seed = 42L
  )
  expect_s3_class(fit_8, "so_bayes_idata")
  expect_identical(fit_8$method, "hierarchical_normal")
  s8 <- summary(fit_8)
  mu_est <- s8$mean[s8$param == "mu"]
  tau_est <- s8$mean[s8$param == "tau"]
  theta0_est <- s8$mean[s8$param == "theta[0]"]
  # Hierarchical shrinkage: school A (y = 28) is shrunk strongly toward mu (~4-10)
  expect_gt(mu_est, 0.0)
  expect_lt(mu_est, 12.0)
  expect_gt(tau_est, 0.5)
  expect_lt(theta0_est, 20.0)
  expect_true(all(s8$r_hat < 1.15))
  expect_true(is.finite(so_psis_loo(fit_8)$elpd_loo))
  expect_true(all(so_bfmi_per_chain(fit_8) > 0.3))

  pp_post <- cm_nc$sample_posterior_predictive(fit_8, seed = 42L)
  expect_equal(nrow(pp_post$obs_draws), 700L)
  expect_equal(ncol(pp_post$obs_draws), 8L)
})

test_that("so_compare_models, so_bayes_factor, and so_savage_dickey_bf match analytical references", {
  y_obs <- c(2.8, 3.1, 2.9, 3.3, 2.7, 3.0, 3.2, 2.9, 3.1, 3.0)

  # Model 1 (well-centered prior) vs Model 0 (strongly misspecified tight prior near 0)
  m1 <- so_bayes_model()
  m1$normal("mu", 3.0, 2.0)
  m1$observe_normal("y", mu = "mu", sigma = 1.0, y = y_obs)

  m0 <- so_bayes_model()
  m0$normal("mu", 0.0, 0.1)
  m0$observe_normal("y", mu = "mu", sigma = 1.0, y = y_obs)

  id1 <- so_sample_nuts(m1, n_chains = 2L, n_warmup = 300L, n_draws = 400L, compute_log_lik = TRUE, seed = 31L)
  id0 <- so_sample_nuts(m0, n_chains = 2L, n_warmup = 300L, n_draws = 400L, compute_log_lik = TRUE, seed = 32L)

  # Model comparison across ALL 3 WeightMethod variants
  for (meth in c("stacking", "pseudo_bma", "pseudo_bma_bb")) {
    cmp <- so_compare_models(list(good = id1, bad = id0), method = meth, n_boot = 300L, seed = 42L)
    expect_true(is.data.frame(cmp))
    expect_identical(attr(cmp, "method"), meth)
    expect_identical(cmp$name[1L], "good")
    expect_identical(cmp$rank, c(0L, 1L))
    expect_equal(cmp$elpd_diff[1L], 0.0, tolerance = 1e-12)
    expect_gt(cmp$elpd_diff[2L], 10.0)
    expect_equal(sum(cmp$weight), 1.0, tolerance = 1e-6)
    expect_gt(cmp$weight[1L], 0.9)
  }

  # Also verify passing precomputed so_psis_loo() lists and 3D arrays directly
  loo1 <- so_psis_loo(id1)
  loo0 <- so_psis_loo(id0)
  cmp_loo <- so_compare_models(list(good = loo1, bad = loo0), method = "pseudo_bma")
  cmp_arr <- so_compare_models(
    list(good = id1$.handle$log_likelihood(), bad = id0$.handle$log_likelihood()),
    method = "pseudo_bma"
  )
  expect_equal(cmp_loo$elpd_loo, cmp_arr$elpd_loo, tolerance = 1e-12)
  expect_equal(cmp_loo$weight, cmp_arr$weight, tolerance = 1e-12)

  # Bayes factor: exact scalar identity + direct Laplace idata comparison
  bf_exact <- so_bayes_factor(-10.0, -15.0)
  expect_equal(bf_exact$log_bf_10, 5.0, tolerance = 1e-12)
  expect_equal(bf_exact$bf_10, exp(5.0), tolerance = 1e-10)
  expect_equal(bf_exact$bf_01, exp(-5.0), tolerance = 1e-12)
  expect_true(grepl("very strong", bf_exact$evidence, fixed = TRUE))

  lap1 <- so_fit_laplace(m1, n_draws = 300L, seed = 42L)
  lap0 <- so_fit_laplace(m0, n_draws = 300L, seed = 42L)
  bf_lap <- so_bayes_factor(lap1, lap0)
  expect_equal(
    bf_lap$log_bf_10,
    lap1$log_marginal_likelihood - lap0$log_marginal_likelihood,
    tolerance = 1e-12
  )
  expect_gt(bf_lap$log_bf_10, 10.0)

  # Savage-Dickey density ratio against analytical Normal-Normal BF_01 = sqrt(26)
  set.seed(1234)
  post_draws <- rnorm(4000L, mean = 0.0, sd = 1.0 / sqrt(26.0))
  prior_at_0 <- dnorm(0.0, mean = 0.0, sd = 1.0)
  sd_bf <- so_savage_dickey_bf(post_draws, prior_density_at_null = prior_at_0, null_value = 0.0)
  expect_equal(sd_bf$bf_01, sqrt(26.0), tolerance = 0.4)
  expect_equal(sd_bf$bf_10 * sd_bf$bf_01, 1.0, tolerance = 1e-12)
  expect_equal(log(sd_bf$bf_10), sd_bf$log_bf_10, tolerance = 1e-12)
})

test_that("standalone diagnostics (bfmi_per_chain, mcse_mean, mcse_sd, hdi, eti, psis_smooth_log_weights) match exact references", {
  # 1. Exact analytical E-BFMI formula on 2 chains
  e1 <- c(1.0, 2.5, 1.5, 3.0, 2.0, 1.2, 2.8, 1.9)
  e2 <- c(5.0, 5.1, 5.2, 5.3, 5.4, 5.5, 5.6, 5.7)
  bfmi_ref <- function(e) sum(diff(e)^2) / sum((e - mean(e))^2)
  bfmi_vals <- so_bfmi_per_chain(rbind(e1, e2))
  expect_equal(bfmi_vals, c(bfmi_ref(e1), bfmi_ref(e2)), tolerance = 1e-12)
  expect_lt(bfmi_vals[2L], 0.3)

  # 2. MCSE mean/sd & HDI/ETI parity with summary(idata)
  m <- so_bayes_model()
  m$normal("mu", 0.0, 2.0)
  m$observe_normal("y", mu = "mu", sigma = 1.0, y = c(1.0, 1.2, 0.9, 1.1, 1.3))
  id <- so_sample_nuts(m, n_chains = 2L, n_warmup = 300L, n_draws = 400L, seed = 55L)
  ch <- so_bayes_draws(id, "mu")
  s <- summary(id, hdi_prob = 0.90)

  expect_equal(so_mcse_mean(ch), s$mcse_mean[1L], tolerance = 1e-12)
  expect_equal(so_mcse_sd(ch), s$mcse_sd[1L], tolerance = 1e-12)

  hdi_v <- so_hdi(ch, prob = 0.90)
  eti_v <- so_eti(ch, prob = 0.90)
  expect_identical(names(hdi_v), c("lower", "upper"))
  expect_identical(names(eti_v), c("lower", "upper"))
  expect_equal(attr(hdi_v, "prob"), 0.90)
  expect_equal(attr(eti_v, "prob"), 0.90)
  expect_equal(as.numeric(hdi_v), c(s$hdi_low[1L], s$hdi_high[1L]), tolerance = 1e-12)
  expect_equal(as.numeric(eti_v), c(s$eti_low[1L], s$eti_high[1L]), tolerance = 1e-12)

  # 3. Skewed distribution: HDI must be strictly narrower than ETI
  set.seed(909)
  exp_draws <- rexp(5000L, rate = 1.0)
  hdi_exp <- so_hdi(exp_draws, prob = 0.90)
  eti_exp <- so_eti(exp_draws, prob = 0.90)
  expect_lt(diff(unname(hdi_exp)), diff(unname(eti_exp)))
  expect_lt(unname(hdi_exp["lower"]), 0.05)

  # 4. PSIS tail smoothing: exact normalization & Pareto-k separation
  set.seed(404)
  lw_good <- rnorm(400L, mean = -10.0, sd = 0.3)
  ps_good <- so_psis_smooth_log_weights(lw_good, r_eff = 1.0)
  expect_length(ps_good$smoothed_log_weights, 400L)
  expect_equal(sum(exp(ps_good$smoothed_log_weights)), 1.0, tolerance = 1e-12)
  expect_lt(ps_good$pareto_k, 0.5)

  # Exact Pareto(k = 1.5) importance weights: W = U^{-1.5} => log W = -1.5 * log(U)
  set.seed(405)
  lw_bad <- -1.5 * log(runif(400L))
  ps_bad <- so_psis_smooth_log_weights(lw_bad, r_eff = 1.0)
  expect_equal(sum(exp(ps_bad$smoothed_log_weights)), 1.0, tolerance = 1e-12)
  expect_gt(ps_bad$pareto_k, 0.7)

  # 5. Strict NA/invalid-input rejection (zero silent corruption)
  expect_error(so_hdi(c(1.0, NA_real_, 2.0), prob = 0.90), "NA_real_")
  expect_error(so_eti(c(1.0, 2.0, 3.0), prob = 1.2))
  expect_error(so_bayes_factor(Inf, -1.0))
  expect_error(so_psis_smooth_log_weights(c(-1, -2, -3)))
})
