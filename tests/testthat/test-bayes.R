test_that("Normal-Normal conjugate posterior matches exact closed form across NUTS, HMC, ADVI, Laplace, Pathfinder, and SMC", {
  # Model: mu ~ Normal(0, sigma0 = 2.0), y_i ~ Normal(mu, sigma = 1.0)
  y_obs <- c(2.8, 3.1, 2.9, 3.3, 2.7, 3.0, 3.2, 2.9, 3.1, 3.0)
  n <- length(y_obs)
  sigma0 <- 2.0
  sigma <- 1.0
  prec_post <- 1 / sigma0^2 + n / sigma^2
  sd_post <- sqrt(1 / prec_post)
  mu_post <- (sum(y_obs) / sigma^2) / prec_post

  # Analytical log marginal likelihood ln p(y)
  # y ~ MVN(0, sigma^2 I + sigma0^2 1 1^T)
  cov_y <- diag(sigma^2, n) + matrix(sigma0^2, n, n)
  log_z_exact <- -0.5 * (n * log(2 * pi) + as.numeric(determinant(cov_y, logarithm = TRUE)$modulus) +
    as.numeric(t(y_obs) %*% solve(cov_y, y_obs)))

  m <- so_bayes_model()
  m$normal("mu", 0.0, sigma0)
  m$observe_normal("y", mu = "mu", sigma = sigma, y = y_obs)
  expect_s3_class(m, "so_bayes_model")
  expect_output(print(m), "mu")

  # 1. Exact Hessian Laplace approximation (exact for Gaussian posterior!)
  lap <- so_fit_laplace(m, n_draws = 1000L, compute_log_lik = TRUE, seed = 42L)
  expect_s3_class(lap, "so_bayes_idata")
  expect_equal(lap$mode_constrained[1L], mu_post, tolerance = 1e-6)
  expect_equal(lap$log_marginal_likelihood, log_z_exact, tolerance = 1e-6)

  # 2. NUTS with pointwise log_likelihood + deterministic seed reproducibility
  nuts1 <- so_sample_nuts(m, n_chains = 2L, n_warmup = 400L, n_draws = 500L, compute_log_lik = TRUE, seed = 99L)
  nuts2 <- so_sample_nuts(m, n_chains = 2L, n_warmup = 400L, n_draws = 500L, compute_log_lik = TRUE, seed = 99L)
  expect_identical(so_bayes_draws(nuts1), so_bayes_draws(nuts2))

  sum_nuts <- summary(nuts1)
  expect_equal(sum_nuts$mean[1L], mu_post, tolerance = 0.06)
  expect_equal(sum_nuts$sd[1L], sd_post, tolerance = 0.06)
  expect_lt(sum_nuts$r_hat[1L], 1.05)
  expect_gt(sum_nuts$ess_bulk[1L], 100)
  expect_output(print(nuts1), "NUTS")
  expect_true(is.data.frame(so_tidy(nuts1)))

  # 3. HMC
  hmc <- so_sample_hmc(m, n_chains = 2L, n_warmup = 300L, n_draws = 400L, n_leapfrog = 8L, seed = 42L)
  expect_equal(summary(hmc)$mean[1L], mu_post, tolerance = 0.08)

  # 4. ADVI
  advi <- so_fit_advi(m, mode = "meanfield", max_iter = 2000L, n_draws = 1000L, seed = 42L)
  expect_equal(summary(advi)$mean[1L], mu_post, tolerance = 0.10)
  expect_equal(summary(advi)$sd[1L], sd_post, tolerance = 0.10)

  # 5. Pathfinder
  pf <- so_fit_pathfinder(m, n_paths = 4L, n_draws = 800L, seed = 42L)
  expect_equal(summary(pf)$mean[1L], mu_post, tolerance = 0.10)

  # 6. SMC + log marginal likelihood
  smc <- so_sample_smc(m, n_chains = 2L, n_particles = 250L, seed = 42L)
  expect_equal(summary(smc)$mean[1L], mu_post, tolerance = 0.10)
  expect_equal(smc$log_marginal_likelihood, log_z_exact, tolerance = 0.35)

  # 7. ArviZ-grade diagnostics: R-hat, ESS bulk/tail, PSIS-LOO, WAIC
  ch <- so_bayes_draws(nuts1, param = "mu")
  expect_equal(dim(ch), c(2L, 500L))
  expect_lt(so_rhat(ch), 1.05)
  expect_gt(so_ess_bulk(ch), 100)
  expect_gt(so_ess_tail(ch), 100)

  # Non-overlapping chains must produce large split rank-normalized R-hat (> 1.5)
  bad_chains <- rbind(rnorm(200, mean = -5, sd = 0.1), rnorm(200, mean = 5, sd = 0.1))
  expect_gt(so_rhat(bad_chains), 1.5)

  loo <- so_psis_loo(nuts1)
  waic_res <- so_waic(nuts1)
  expect_true(is.finite(loo$elpd_loo) && loo$looic > 0)
  expect_true(is.finite(waic_res$elpd_waic) && waic_res$waic > 0)
  expect_equal(loo$elpd_loo, waic_res$elpd_waic, tolerance = 0.5)

  # Also test 3D array direct PSIS-LOO / WAIC path
  ll_arr <- nuts1$.handle$log_likelihood()
  expect_equal(dim(ll_arr), c(2L, 500L, n))
  expect_equal(so_psis_loo(ll_arr)$elpd_loo, loo$elpd_loo, tolerance = 1e-12)
  expect_equal(so_waic(ll_arr)$elpd_waic, waic_res$elpd_waic, tolerance = 1e-12)
})

test_that("PPL Bernoulli/Binomial/Poisson models and Bayesian regression presets recover true parameters", {
  # Beta-Binomial conjugate: p ~ Beta(2, 2), k = 15 out of n = 20 => E[p | k] = 17 / 24
  m_bb <- so_bayes_model()
  m_bb$beta("p", 2.0, 2.0)
  m_bb$observe_binomial("obs", n_trials = 20L, p = "p", k = 15L)
  id_bb <- so_sample_nuts(m_bb, n_chains = 2L, n_warmup = 300L, n_draws = 400L, seed = 7L)
  expect_equal(summary(id_bb)$mean[1L], 17 / 24, tolerance = 0.04)

  # Gamma-Poisson conjugate: rate ~ Gamma(2, 1), y = c(4, 6, 5, 5) => E[rate | y] = (2 + 20) / (1 + 4) = 4.4
  m_gp <- so_bayes_model()
  m_gp$gamma("rate", 2.0, 1.0)
  m_gp$observe_poisson("counts", rate = "rate", y = c(4, 6, 5, 5))
  id_gp <- so_sample_nuts(m_gp, n_chains = 2L, n_warmup = 300L, n_draws = 400L, seed = 7L)
  expect_equal(summary(id_gp)$mean[1L], 4.4, tolerance = 0.15)

  # Bayesian Linear Regression preset
  set.seed(601)
  X <- matrix(rnorm(80), nrow = 40L, ncol = 2L)
  y <- 1.0 + 2.5 * X[, 1L] - 1.5 * X[, 2L] + rnorm(40L, sd = 0.3)
  blm <- so_bayes_lm(X, y, n_chains = 2L, n_warmup = 300L, n_draws = 300L, seed = 42L)
  s_blm <- summary(blm)
  expect_equal(s_blm$mean[s_blm$param == "intercept"], 1.0, tolerance = 0.2)
  expect_equal(s_blm$mean[s_blm$param == "beta[0]"], 2.5, tolerance = 0.2)
  expect_equal(s_blm$mean[s_blm$param == "beta[1]"], -1.5, tolerance = 0.2)
})
