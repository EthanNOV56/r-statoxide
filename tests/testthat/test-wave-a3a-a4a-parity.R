test_that("Wave A4a mass_matrix fisher_diag and low_rank work across NUTS, HMC, and hierarchical normal", {
  # 4-D correlated linear regression posterior with disparate predictor scales
  set.seed(4041)
  n <- 60L
  x1 <- rnorm(n, sd = 0.2)
  x2 <- 0.7 * (x1 / 0.2) + rnorm(n, sd = 0.5)
  x3 <- rnorm(n, sd = 5.0)
  X <- cbind(x1, x2, x3)
  y <- 1.2 + 2.0 * x1 - 0.8 * x2 + 0.15 * x3 + rnorm(n, sd = 0.4)

  m <- so_bayes_model()
  m$normal("alpha", 0.0, 5.0)
  m$normal_vec("beta", dim = 3L, mu = 0.0, sigma = 5.0)
  m$half_normal("sigma", 2.0)
  m$observe_linear_normal("y", x = X, beta = "beta", sigma = "sigma", y = y, intercept = "alpha")
  cm <- m$compile()

  # Default mass_matrix is fisher_diag; verify deterministic seed reproducibility
  nuts_fd1 <- so_sample_nuts(
    cm,
    n_chains = 2L,
    n_warmup = 250L,
    n_draws = 300L,
    mass_matrix = "fisher_diag",
    seed = 101L
  )
  nuts_fd2 <- so_sample_nuts(
    cm,
    n_chains = 2L,
    n_warmup = 250L,
    n_draws = 300L,
    seed = 101L
  )
  expect_identical(so_bayes_draws(nuts_fd1), so_bayes_draws(nuts_fd2))
  expect_null(nuts_fd1$mclmc_diagnostics)
  expect_null(nuts_fd1$.handle$mclmc_diagnostics())

  s_fd <- summary(nuts_fd1)
  expect_true(all(s_fd$r_hat < 1.05))
  expect_equal(s_fd$mean[s_fd$param == "alpha"], 1.2, tolerance = 0.25)
  expect_equal(s_fd$mean[s_fd$param == "beta[1]"], -0.8, tolerance = 0.25)

  # Low-rank Fisher metric with explicit max_rank
  nuts_lr <- so_sample_nuts(
    m,
    n_chains = 2L,
    n_warmup = 250L,
    n_draws = 300L,
    mass_matrix = "low_rank",
    max_rank = 4L,
    seed = 102L
  )
  s_lr <- summary(nuts_lr)
  expect_true(all(s_lr$r_hat < 1.05))
  expect_equal(s_lr$mean[s_lr$param == "alpha"], s_fd$mean[s_fd$param == "alpha"], tolerance = 0.15)
  expect_equal(s_lr$mean[s_lr$param == "beta[1]"], s_fd$mean[s_fd$param == "beta[1]"], tolerance = 0.15)

  # Both "diag" and "diagonal" aliases accepted on NUTS and HMC
  nuts_diag <- so_sample_nuts(cm, n_chains = 2L, n_warmup = 150L, n_draws = 150L, mass_matrix = "diag", seed = 103L)
  nuts_diagonal <- so_sample_nuts(cm, n_chains = 2L, n_warmup = 150L, n_draws = 150L, mass_matrix = "diagonal", seed = 103L)
  expect_identical(so_bayes_draws(nuts_diag), so_bayes_draws(nuts_diagonal))

  # HMC with fisher_diag and low_rank
  hmc_fd <- so_sample_hmc(
    cm,
    n_chains = 2L,
    n_warmup = 200L,
    n_draws = 200L,
    n_leapfrog = 8L,
    mass_matrix = "fisher_diag",
    seed = 104L
  )
  hmc_lr <- so_sample_hmc(
    cm,
    n_chains = 2L,
    n_warmup = 200L,
    n_draws = 200L,
    n_leapfrog = 8L,
    mass_matrix = "low_rank",
    max_rank = 3L,
    seed = 105L
  )
  expect_equal(summary(hmc_fd)$mean[1L], 1.2, tolerance = 0.30)
  expect_equal(summary(hmc_lr)$mean[1L], 1.2, tolerance = 0.30)
  expect_null(hmc_fd$mclmc_diagnostics)

  # Hierarchical normal preset with fisher_diag and low_rank
  y8 <- c(28, 8, -3, 7, -1, 1, 18, 12)
  s8 <- c(15, 10, 16, 11, 9, 11, 10, 18)
  h_lr <- so_fit_hierarchical_normal(
    y8,
    s8,
    centered = FALSE,
    n_chains = 2L,
    n_warmup = 200L,
    n_draws = 250L,
    mass_matrix = "low_rank",
    max_rank = 4L,
    seed = 106L
  )
  expect_s3_class(h_lr, "so_bayes_idata")
  expect_true(all(is.finite(summary(h_lr)$mean)))

  # Invalid max_rank rejected cleanly
  expect_error(so_sample_nuts(cm, n_chains = 1L, n_warmup = 20L, n_draws = 20L, mass_matrix = "low_rank", max_rank = 0L))
  expect_error(so_sample_nuts(cm, n_chains = 1L, n_warmup = 20L, n_draws = 20L, mass_matrix = "low_rank", max_rank = -2L))
})

test_that("Wave A4a so_sample_walnuts and so$bayes$sample_walnuts recover posteriors and Neal's funnel", {
  # 1. Conjugate Normal-Normal + pointwise log-likelihood + deterministic reproducibility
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
  cm <- m$compile()

  w1 <- so_sample_walnuts(
    m,
    n_chains = 2L,
    n_warmup = 250L,
    n_draws = 350L,
    mass_matrix = "fisher_diag",
    compute_log_lik = TRUE,
    seed = 201L
  )
  w2 <- so$bayes$sample_walnuts(
    cm,
    n_chains = 2L,
    n_warmup = 250L,
    n_draws = 350L,
    mass_matrix = "fisher_diag",
    compute_log_lik = TRUE,
    seed = 201L
  )
  expect_s3_class(w1, "so_bayes_idata")
  expect_identical(w1$method, "walnuts")
  expect_identical(so_bayes_draws(w1), so_bayes_draws(w2))
  expect_null(w1$mclmc_diagnostics)
  expect_equal(summary(w1)$mean[1L], mu_post, tolerance = 0.08)
  expect_equal(summary(w1)$sd[1L], sd_post, tolerance = 0.08)
  expect_lt(summary(w1)$r_hat[1L], 1.05)

  loo_w <- so_psis_loo(w1)
  expect_true(is.finite(loo_w$elpd_loo))

  # 2. Centered Neal's Funnel (v ~ Normal(0, 3), x_1..x_4 ~ Normal(0, exp(v / 2)))
  m_funnel <- so_bayes_model()
  m_funnel$normal("v", 0.0, 3.0)
  m_funnel$deterministic("half_v", "mul", 0.5, "v")
  m_funnel$deterministic("sd_x", "exp", "half_v")
  m_funnel$normal_vec("x", dim = 4L, mu = 0.0, sigma = "sd_x")

  w_funnel <- so_sample_walnuts(
    m_funnel,
    n_chains = 4L,
    n_warmup = 300L,
    n_draws = 350L,
    target_accept = 0.85,
    max_treedepth = 8L,
    max_halving_level = 8L,
    mass_matrix = "fisher_diag",
    seed = 202L
  )
  expect_identical(w_funnel$method, "walnuts")
  expect_identical(w_funnel$n_divergences, 0L)
  s_fun <- summary(w_funnel)
  expect_lt(abs(s_fun$mean[s_fun$param == "v"]), 0.75)
  expect_true(all(is.finite(s_fun$mean)))

  # 3. WALNUTS with low_rank mass matrix on multi-parameter model
  w_lr <- so_sample_walnuts(
    m_funnel,
    n_chains = 2L,
    n_warmup = 200L,
    n_draws = 200L,
    target_accept = 0.85,
    max_halving_level = 8L,
    mass_matrix = "low_rank",
    max_rank = 4L,
    seed = 203L
  )
  expect_identical(w_lr$method, "walnuts")
  expect_true(all(is.finite(summary(w_lr)$mean)))
})

test_that("Wave A4a so_sample_mclmc and so$bayes$sample_mclmc expose mclmc_diagnostics and enforce dim >= 2", {
  # 1. 4-D anisotropic Gaussian target: exact means and SDs
  target_mu <- c(-2.0, 0.5, 3.0, -1.0)
  target_sd <- c(0.5, 1.0, 2.0, 0.25)

  m4 <- so_bayes_model()
  m4$normal("z0", target_mu[1L], target_sd[1L])
  m4$normal("z1", target_mu[2L], target_sd[2L])
  m4$normal("z2", target_mu[3L], target_sd[3L])
  m4$normal("z3", target_mu[4L], target_sd[4L])
  cm4 <- m4$compile()

  mc1 <- so_sample_mclmc(
    m4,
    n_chains = 2L,
    n_warmup = 600L,
    n_draws = 800L,
    target_eevpd = 5e-4,
    max_eevpd = 0.05,
    seed = 301L
  )
  mc2 <- so$bayes$sample_mclmc(
    cm4,
    n_chains = 2L,
    n_warmup = 600L,
    n_draws = 800L,
    target_eevpd = 5e-4,
    max_eevpd = 0.05,
    seed = 301L
  )

  expect_s3_class(mc1, "so_bayes_idata")
  expect_identical(mc1$method, "mclmc")
  expect_identical(so_bayes_draws(mc1), so_bayes_draws(mc2))

  # mclmc_diagnostics exposed on both list and underlying handle
  diag_list <- mc1$mclmc_diagnostics
  diag_handle <- mc1$.handle$mclmc_diagnostics()
  expect_false(is.null(diag_list))
  expect_identical(diag_list, diag_handle)
  expect_identical(diag_list$unadjusted, TRUE)
  expect_length(diag_list$eevpd, 2L)
  expect_length(diag_list$l_adapted, 2L)
  expect_length(diag_list$step_size, 2L)
  expect_true(all(is.finite(diag_list$eevpd) & diag_list$eevpd >= 0 & diag_list$eevpd <= 0.05))
  expect_true(all(is.finite(diag_list$l_adapted) & diag_list$l_adapted > 0))
  expect_true(all(is.finite(diag_list$step_size) & diag_list$step_size > 0))

  s_mc <- summary(mc1)
  expect_equal(s_mc$mean, target_mu, tolerance = 0.25)
  expect_equal(s_mc$sd, target_sd, tolerance = 0.25)

  # 2. Mandatory dim < 2 refusal
  m1 <- so_bayes_model()
  m1$normal("mu", 0.0, 1.0)
  expect_error(
    so_sample_mclmc(m1, n_chains = 2L, n_warmup = 100L, n_draws = 100L, seed = 302L),
    "dim >= 2"
  )

  # 3. Mandatory max_eevpd refusal when discretization error exceeds cap
  expect_error(
    so_sample_mclmc(
      cm4,
      n_chains = 1L,
      n_warmup = 10L,
      n_draws = 100L,
      target_eevpd = 5e-4,
      max_eevpd = 1e-12,
      init_step_size = 2.0,
      adapt_mass_matrix = FALSE,
      seed = 303L
    )
  )
})

test_that("Wave A3a absorbed-FE HC2/HC3/HC4 refusal and unabsorbed parity across so_feols and so_iv", {
  set.seed(4042)
  n_firms <- 12L
  n_years <- 8L
  panel <- expand.grid(firm = seq_len(n_firms), year = seq_len(n_years))
  n <- nrow(panel)
  panel$x1 <- rnorm(n)
  panel$x2 <- rnorm(n)
  panel$z1 <- 0.8 * panel$x1 + rnorm(n, sd = 0.5)
  firm_fe <- rnorm(n_firms)[panel$firm]
  year_fe <- rnorm(n_years)[panel$year]
  panel$y <- 1.5 * panel$x1 - 0.9 * panel$x2 + firm_fe + year_fe + rnorm(n, sd = 0.4)

  X <- cbind(x1 = panel$x1, x2 = panel$x2)

  # 1. Absorbed FE refuses HC2, HC3, HC4 on formula, matrix, vcov recompute, and PreparedFeOls
  for (vt in c("HC2", "HC3", "HC4")) {
    expect_error(so_feols(y ~ x1 + x2 | firm + year, data = panel, vcov = vt))
    expect_error(so_feols_fit(panel$y, X, list(panel$firm, panel$year), vcov = vt))
    expect_error(so_feols_prepare(X, list(panel$firm, panel$year), vcov = vt))
  }

  fit_fe <- so_feols(y ~ x1 + x2 | firm + year, data = panel, vcov = "OLS")
  for (vt in c("HC2", "HC3", "HC4")) {
    expect_error(vcov(fit_fe, type = vt))
  }
  fit_fe_hc1 <- so_feols(y ~ x1 + x2 | firm + year, data = panel, vcov = "HC1")
  expect_equal(vcov(fit_fe, type = "HC1"), vcov(fit_fe_hc1), tolerance = 1e-12)
  prep_fe <- so_feols_prepare(X, list(panel$firm, panel$year), vcov = "HC1")
  for (vt in c("HC2", "HC3", "HC4")) {
    expect_error(prep_fe$fit_outcome(panel$y, vcov = vt))
  }

  # Absorbed FE still allows OLS, HC0, HC1, Cluster, MultiWayCluster
  for (vt in c("OLS", "HC0", "HC1")) {
    f_ok <- so_feols(y ~ x1 + x2 | firm + year, data = panel, vcov = vt)
    expect_true(all(is.finite(vcov(f_ok))))
  }
  f_cl <- so_feols(y ~ x1 + x2 | firm + year, data = panel, vcov = "Cluster", cluster = "firm")
  expect_true(all(is.finite(vcov(f_cl))))

  # 2. Unabsorbed fe_groups = NULL allows HC2, HC3, HC4 and matches so_ols_fit
  X_int <- cbind("(Intercept)" = 1.0, x1 = panel$x1, x2 = panel$x2)
  for (vt in c("HC2", "HC3", "HC4")) {
    fe_unabs <- so_feols_fit(panel$y, X_int, fe_groups = NULL, vcov = vt)
    ols_ref <- so_ols_fit(X_int, panel$y, vcov = vt)
    expect_equal(unname(coef(fe_unabs)), unname(coef(ols_ref)), tolerance = 1e-11)
    expect_equal(unname(vcov(fe_unabs)), unname(vcov(ols_ref)), tolerance = 1e-11)
  }

  # 3. IV with absorbed FE refuses HC2-HC4, allows HC0/HC1/Cluster; unabsorbed IV allows HC2-HC4
  for (vt in c("HC2", "HC3", "HC4")) {
    expect_error(
      so_iv(y ~ x2 | firm + year | x1 ~ z1, data = panel, vcov = vt)
    )
  }
  iv_fe_hc1 <- so_iv(y ~ x2 | firm + year | x1 ~ z1, data = panel, vcov = "HC1")
  expect_true(all(is.finite(vcov(iv_fe_hc1))))
  iv_unabs_hc3 <- so_iv(y ~ x2 | x1 ~ z1, data = panel, vcov = "HC3")
  expect_true(all(is.finite(vcov(iv_unabs_hc3))))
})

test_that("Wave A3a so_hdfe_demean supports HdfeSlopeSpec varying slopes and exact cross-FE DoF", {
  # Unbalanced panel with 4 firms x 4 years, continuous trend z
  set.seed(4043)
  firm <- rep(1:4, each = 4L)
  year <- rep(1:4, times = 4L)
  z <- as.double(year)
  y <- 2.0 * firm + 0.5 * firm * z - 1.3 * year + rnorm(length(firm), sd = 0.5)

  # 1. Varying slope with intercept: firm[z] -> 4 intercepts + 4 slopes = 8 DoF
  res_vs <- so_hdfe_demean(
    y,
    fe_groups = list(firm),
    slopes = list(list(dim = 1L, include_intercept = TRUE, slopes = z))
  )
  expect_identical(res_vs$absorbed_dof, 8L)
  r_vs <- res_vs$demeaned[, 1L]
  for (f in 1:4) {
    idx <- which(firm == f)
    expect_equal(sum(r_vs[idx]), 0.0, tolerance = 1e-10)
    expect_equal(sum(r_vs[idx] * z[idx]), 0.0, tolerance = 1e-10)
  }

  # 2. Slope-only: firm[[z]] -> 4 slopes, no firm intercept removal
  res_so <- so_hdfe_demean(
    y,
    fe_groups = list(firm),
    slopes = list(list(dim = 1L, include_intercept = FALSE, slopes = z))
  )
  expect_identical(res_so$absorbed_dof, 4L)
  r_so <- res_so$demeaned[, 1L]
  for (f in 1:4) {
    idx <- which(firm == f)
    expect_equal(sum(r_so[idx] * z[idx]), 0.0, tolerance = 1e-10)
  }

  # 3. Cross-FE collinearity: firm[year_num] + year -> 4 + 4 + 4 - 2 = 10 DoF
  res_cross <- so_hdfe_demean(
    y,
    fe_groups = list(firm, year),
    slopes = list(list(dim = 1L, include_intercept = TRUE, slopes = z))
  )
  expect_identical(res_cross$absorbed_dof, 10L)
  r_cr <- res_cross$demeaned[, 1L]
  for (f in 1:4) {
    idx <- which(firm == f)
    expect_equal(sum(r_cr[idx]), 0.0, tolerance = 1e-9)
    expect_equal(sum(r_cr[idx] * z[idx]), 0.0, tolerance = 1e-9)
  }
  for (t in 1:4) {
    idx <- which(year == t)
    expect_equal(sum(r_cr[idx]), 0.0, tolerance = 1e-9)
  }
})

test_that("Phase C Round 2 FFI regression guards reject NA_logical_, fractional ints, empty slopes, and string cluster", {
  # S1: so_hdfe_demean strict validation on include_intercept, drop_singletons, dim, and empty slopes
  firm <- rep(1:3, each = 4L)
  z <- as.double(rep(1:4, times = 3L))
  y <- 1.5 * firm + 0.4 * firm * z + seq_along(firm) * 0.1

  expect_error(
    so_hdfe_demean(y, list(firm), slopes = list(list(dim = 1L, include_intercept = NA, slopes = z))),
    "include_intercept"
  )
  expect_error(
    so_hdfe_demean(y, list(firm), slopes = list(list(dim = 1L, include_intercept = "yes", slopes = z))),
    "include_intercept"
  )
  expect_error(
    so_hdfe_demean(y, list(firm), slopes = list(list(dim = 1L, include_intercept = c(TRUE, FALSE), slopes = z))),
    "include_intercept"
  )
  expect_error(
    so_hdfe_demean(y, list(firm), drop_singletons = NA),
    "drop_singletons"
  )
  expect_error(
    so_hdfe_demean(y, list(firm), slopes = list(list(dim = 1.5, slopes = z))),
    "dim"
  )
  expect_error(
    so_hdfe_demean(y, list(firm), slopes = list(list(dim = c(1L, 2L), slopes = z))),
    "dim"
  )
  expect_error(
    so_hdfe_demean(y, list(firm), slopes = list(list(dim = NA_integer_, slopes = z))),
    "dim"
  )
  expect_error(
    so_hdfe_demean(y, list(firm), slopes = list(list(dim = 1L, slopes = list()))),
    "empty"
  )

  # S2: strict NA_logical_ rejection on bayes flags + fractional as_opt_int rejection on max_rank
  m2 <- so_bayes_model()
  m2$normal("a", 0.0, 1.0)
  m2$normal("b", 0.0, 1.0)
  cm2 <- m2$compile()

  expect_error(
    so_sample_nuts(cm2, n_chains = 1L, n_warmup = 20L, n_draws = 20L, compute_log_lik = NA),
    "compute_log_lik"
  )
  expect_error(
    so_sample_hmc(cm2, n_chains = 1L, n_warmup = 20L, n_draws = 20L, compute_log_lik = NA),
    "compute_log_lik"
  )
  expect_error(
    so_sample_walnuts(cm2, n_chains = 1L, n_warmup = 20L, n_draws = 20L, compute_log_lik = NA),
    "compute_log_lik"
  )
  expect_error(
    so_sample_mclmc(cm2, n_chains = 1L, n_warmup = 20L, n_draws = 20L, adapt_mass_matrix = NA),
    "adapt_mass_matrix"
  )
  expect_error(
    so_sample_mclmc(cm2, n_chains = 1L, n_warmup = 20L, n_draws = 20L, compute_log_lik = NA),
    "compute_log_lik"
  )
  expect_error(
    so_sample_nuts(cm2, n_chains = 1L, n_warmup = 20L, n_draws = 20L, mass_matrix = "low_rank", max_rank = 2.7),
    "max_rank"
  )

  # S2 + M1: vcov.so_fit on so_feols rejects NA logicals and gives clear error for column-name cluster string
  set.seed(4044)
  panel <- expand.grid(firm = 1:6, year = 1:5)
  panel$x1 <- rnorm(nrow(panel))
  panel$y <- 1.5 * panel$x1 + panel$firm - 0.5 * panel$year + rnorm(nrow(panel), sd = 0.2)
  fit_fe <- so_feols(y ~ x1 | firm + year, data = panel, vcov = "OLS")

  expect_error(
    vcov(fit_fe, type = "HC1", small_sample_correction = NA),
    "small_sample_correction"
  )
  expect_error(
    vcov(fit_fe, type = "HC1", clip_psd = NA),
    "clip_psd"
  )
  expect_error(
    vcov(fit_fe, type = "Cluster", cluster = "firm"),
    "cluster = data\\$firm"
  )
  fit_cl_ref <- so_feols(y ~ x1 | firm + year, data = panel, vcov = "Cluster", cluster = "firm")
  expect_equal(vcov(fit_fe, type = "Cluster", cluster = panel$firm), vcov(fit_cl_ref), tolerance = 1e-12)
})
