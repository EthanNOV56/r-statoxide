# Layer 1 API: Probabilistic Programming & Bayesian Inference (`so-bayes`)

wrap_bayes_idata <- function(handle, call) {
  diag <- handle$diagnostics()
  structure(
    c(
      list(
        .handle = handle,
        call = call,
        method = diag$method,
        n_chains = diag$n_chains,
        n_draws = diag$n_draws,
        n_warmup = diag$n_warmup,
        n_divergences = diag$n_divergences,
        param_names = handle$param_names()
      ),
      diag$extras
    ),
    class = "so_bayes_idata"
  )
}

#' Create a Native Rust Bayesian Probabilistic Model (`so-bayes`)
#'
#' Constructs a mutable `ModelBuilder` backed by StatOxide's compiled
#' reverse-mode AD engine (`so-autodiff`) and unconstrained bijectors
#' (`so-bayes`). Supports priors (`$normal()`, `$half_normal()`, `$student_t()`,
#' `$cauchy()`, `$half_cauchy()`, `$exponential()`, `$gamma()`, `$beta()`,
#' `$log_normal()`, `$uniform()`, `$normal_vec()`, `$half_normal_vec()`,
#' `$dirichlet()`), deterministic transforms (`$deterministic()`), and
#' likelihoods (`$observe_normal()`, `$observe_linear_normal()`,
#' `$observe_bernoulli()`, `$observe_binomial()`,
#' `$observe_linear_bernoulli_logit()`, `$observe_poisson()`,
#' `$observe_linear_poisson_log()`).
#'
#' @returns An S3 object of class `"so_bayes_model"`.
#' @export
so_bayes_model <- function() {
  handle <- BayesModelHandle$new()
  self <- structure(
    list(
      .handle = handle,
      param_names = function() handle$param_names(),
      normal = function(name, mu = 0, sigma = 1) {
        handle$normal(as.character(name)[1L], mu, sigma)
        invisible(self)
      },
      half_normal = function(name, sigma = 1) {
        handle$half_normal(as.character(name)[1L], sigma)
        invisible(self)
      },
      student_t = function(name, df = 3, loc = 0, scale = 1) {
        handle$student_t(as.character(name)[1L], df, loc, scale)
        invisible(self)
      },
      cauchy = function(name, loc = 0, scale = 1) {
        handle$cauchy(as.character(name)[1L], loc, scale)
        invisible(self)
      },
      half_cauchy = function(name, scale = 1) {
        handle$half_cauchy(as.character(name)[1L], scale)
        invisible(self)
      },
      exponential = function(name, rate = 1) {
        handle$exponential(as.character(name)[1L], rate)
        invisible(self)
      },
      gamma = function(name, shape = 1, rate = 1) {
        handle$gamma(as.character(name)[1L], shape, rate)
        invisible(self)
      },
      beta = function(name, alpha = 1, beta = 1) {
        handle$beta(as.character(name)[1L], alpha, beta)
        invisible(self)
      },
      log_normal = function(name, mu = 0, sigma = 1) {
        handle$log_normal(as.character(name)[1L], mu, sigma)
        invisible(self)
      },
      uniform = function(name, low = 0, high = 1) {
        handle$uniform(as.character(name)[1L], as.double(low)[1L], as.double(high)[1L])
        invisible(self)
      },
      normal_vec = function(name, dim, mu = 0, sigma = 1) {
        handle$normal_vec(as.character(name)[1L], as.integer(dim)[1L], mu, sigma)
        invisible(self)
      },
      half_normal_vec = function(name, dim, sigma = 1) {
        handle$half_normal_vec(as.character(name)[1L], as.integer(dim)[1L], sigma)
        invisible(self)
      },
      dirichlet = function(name, alpha) {
        handle$dirichlet(as.character(name)[1L], ensure_real_vec(alpha, "alpha"))
        invisible(self)
      },
      deterministic = function(name, op, a, b = NULL) {
        handle$deterministic(as.character(name)[1L], as.character(op)[1L], a, b)
        invisible(self)
      },
      observe_normal = function(name, mu, sigma, y) {
        handle$observe_normal(as.character(name)[1L], mu, sigma, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_linear_normal = function(name, x, beta, sigma, y, intercept = NULL) {
        handle$observe_linear_normal(
          as.character(name)[1L],
          ensure_real_matrix(x, "x"),
          as.character(beta),
          sigma,
          ensure_real_vec(y, "y"),
          if (is.null(intercept)) NULL else as.character(intercept)[1L]
        )
        invisible(self)
      },
      observe_bernoulli = function(name, p, y) {
        handle$observe_bernoulli(as.character(name)[1L], as.character(p)[1L], y)
        invisible(self)
      },
      observe_binomial = function(name, n_trials, p, k) {
        handle$observe_binomial(
          as.character(name)[1L],
          as.integer(n_trials)[1L],
          as.character(p)[1L],
          as.integer(k)[1L]
        )
        invisible(self)
      },
      observe_linear_bernoulli_logit = function(name, x, beta, y, intercept = NULL) {
        handle$observe_linear_bernoulli_logit(
          as.character(name)[1L],
          ensure_real_matrix(x, "x"),
          as.character(beta),
          y,
          if (is.null(intercept)) NULL else as.character(intercept)[1L]
        )
        invisible(self)
      },
      observe_poisson = function(name, rate, y) {
        handle$observe_poisson(as.character(name)[1L], rate, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_linear_poisson_log = function(name, x, beta, y, intercept = NULL) {
        handle$observe_linear_poisson_log(
          as.character(name)[1L],
          ensure_real_matrix(x, "x"),
          as.character(beta),
          ensure_real_vec(y, "y"),
          if (is.null(intercept)) NULL else as.character(intercept)[1L]
        )
        invisible(self)
      }
    ),
    class = "so_bayes_model"
  )
  self
}

#' @export
print.so_bayes_model <- function(x, ...) {
  pnames <- x$param_names()
  cat(sprintf(
    "StatOxide Bayesian Model (%d variables: %s)\n",
    length(pnames),
    paste(pnames, collapse = ", ")
  ))
  invisible(x)
}

#' Sample a Bayesian Model with Dynamic Multinomial NUTS
#'
#' Runs StatOxide's zero-allocation Stan-style dynamic NUTS sampler with
#' windowed mass-matrix adaptation (`so-bayes`).
#'
#' @param model A `so_bayes_model` built with [so_bayes_model()].
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup adaptation iterations per chain (default `500L`).
#' @param n_draws Post-warmup draws per chain (default `500L`).
#' @param target_accept Target Metropolis acceptance rate (default `0.8`).
#' @param max_treedepth Maximum NUTS binary tree depth (default `10L`).
#' @param mass_matrix Adaptation metric: `"diagonal"` (default), `"dense"`, or
#'   `"unit"`.
#' @param compute_log_lik Logical; compute pointwise log-likelihoods for
#'   PSIS-LOO and WAIC? Default `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_sample_nuts <- function(
  model,
  n_chains = 4L,
  n_warmup = 500L,
  n_draws = 500L,
  target_accept = 0.8,
  max_treedepth = 10L,
  mass_matrix = c("diagonal", "dense", "unit"),
  compute_log_lik = FALSE,
  seed = 42L
) {
  if (!inherits(model, "so_bayes_model")) {
    stop("`model` must be created with `so_bayes_model()`.", call. = FALSE)
  }
  mass_matrix <- match.arg(mass_matrix)
  h <- model$.handle$sample_nuts(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.double(target_accept)[1L],
    as.integer(max_treedepth)[1L],
    mass_matrix,
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Sample a Bayesian Model with Static Hamiltonian Monte Carlo (HMC)
#'
#' @param model A `so_bayes_model`.
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup iterations per chain (default `500L`).
#' @param n_draws Post-warmup draws per chain (default `500L`).
#' @param n_leapfrog Leapfrog steps per HMC transition (default `10L`).
#' @param target_accept Target acceptance rate (default `0.65`).
#' @param mass_matrix `"diagonal"` (default), `"dense"`, or `"unit"`.
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_sample_hmc <- function(
  model,
  n_chains = 4L,
  n_warmup = 500L,
  n_draws = 500L,
  n_leapfrog = 10L,
  target_accept = 0.65,
  mass_matrix = c("diagonal", "dense", "unit"),
  compute_log_lik = FALSE,
  seed = 42L
) {
  if (!inherits(model, "so_bayes_model")) {
    stop("`model` must be created with `so_bayes_model()`.", call. = FALSE)
  }
  mass_matrix <- match.arg(mass_matrix)
  h <- model$.handle$sample_hmc(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.integer(n_leapfrog)[1L],
    as.double(target_accept)[1L],
    mass_matrix,
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Fit Automatic Differentiation Variational Inference (ADVI)
#'
#' @param model A `so_bayes_model`.
#' @param mode `"meanfield"` (default) or `"fullrank"`.
#' @param max_iter Maximum Adam iterations (default `3000L`).
#' @param learning_rate Adam learning rate (default `0.05`).
#' @param mc_samples Monte Carlo draws per ELBO gradient step (default `8L`).
#' @param n_draws Posterior draws sampled from fitted variational Gaussian
#'   (default `1000L`).
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_fit_advi <- function(
  model,
  mode = c("meanfield", "fullrank"),
  max_iter = 3000L,
  learning_rate = 0.05,
  mc_samples = 8L,
  n_draws = 1000L,
  compute_log_lik = FALSE,
  seed = 42L
) {
  if (!inherits(model, "so_bayes_model")) {
    stop("`model` must be created with `so_bayes_model()`.", call. = FALSE)
  }
  mode <- match.arg(mode)
  h <- model$.handle$fit_advi(
    mode,
    as.integer(max_iter)[1L],
    as.double(learning_rate)[1L],
    as.integer(mc_samples)[1L],
    as.integer(n_draws)[1L],
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Fit Exact-Hessian Laplace Posterior Approximation
#'
#' @param model A `so_bayes_model`.
#' @param max_iter Maximum L-BFGS MAP iterations (default `500L`).
#' @param n_draws Draws sampled from Laplace Gaussian approximation (default
#'   `1000L`).
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_fit_laplace <- function(
  model,
  max_iter = 500L,
  n_draws = 1000L,
  compute_log_lik = FALSE,
  seed = 42L
) {
  if (!inherits(model, "so_bayes_model")) {
    stop("`model` must be created with `so_bayes_model()`.", call. = FALSE)
  }
  h <- model$.handle$fit_laplace(
    as.integer(max_iter)[1L],
    as.integer(n_draws)[1L],
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Fit Multi-Path Pathfinder Variational Inference
#'
#' @param model A `so_bayes_model`.
#' @param n_paths Number of parallel L-BFGS paths (default `4L`).
#' @param max_iter Maximum L-BFGS iterations per path (default `200L`).
#' @param n_draws Final PSIS-resampled posterior draws (default `1000L`).
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_fit_pathfinder <- function(
  model,
  n_paths = 4L,
  max_iter = 200L,
  n_draws = 1000L,
  compute_log_lik = FALSE,
  seed = 42L
) {
  if (!inherits(model, "so_bayes_model")) {
    stop("`model` must be created with `so_bayes_model()`.", call. = FALSE)
  }
  h <- model$.handle$fit_pathfinder(
    as.integer(n_paths)[1L],
    as.integer(max_iter)[1L],
    as.integer(n_draws)[1L],
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Adaptive-Tempering Sequential Monte Carlo (SMC)
#'
#' Runs StatOxide's adaptive-tempering SMC sampler returning posterior draws
#' and log marginal likelihood `log_marginal_likelihood` (`so-bayes`).
#'
#' @param model A `so_bayes_model`.
#' @param n_chains Number of parallel SMC chains (default `2L`).
#' @param n_particles Particles per chain (default `200L`).
#' @param ess_threshold Target retained ESS fraction per tempering step
#'   (default `0.5`).
#' @param n_rejuvenation_steps MCMC rejuvenation steps per stage (default `6L`).
#' @param kernel Rejuvenation transition kernel: `"mh"` (default) or `"hmc"`.
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_sample_smc <- function(
  model,
  n_chains = 2L,
  n_particles = 200L,
  ess_threshold = 0.5,
  n_rejuvenation_steps = 6L,
  kernel = c("mh", "hmc"),
  compute_log_lik = FALSE,
  seed = 42L
) {
  if (!inherits(model, "so_bayes_model")) {
    stop("`model` must be created with `so_bayes_model()`.", call. = FALSE)
  }
  kernel <- match.arg(kernel)
  h <- model$.handle$sample_smc(
    as.integer(n_chains)[1L],
    as.integer(n_particles)[1L],
    as.double(ess_threshold)[1L],
    as.integer(n_rejuvenation_steps)[1L],
    kernel,
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Vehtari et al. (2021) Split Rank-Normalized R-hat
#'
#' @param chains Numeric matrix (`n_chains x n_draws`) or list of equal-length
#'   numeric chain vectors.
#' @returns Scalar numeric R-hat diagnostic.
#' @export
so_rhat <- function(chains) {
  mat <- if (is.list(chains)) do.call(rbind, chains) else ensure_real_matrix(chains, "chains")
  rs_bayes_rhat(mat)
}

#' Vehtari et al. (2021) Bulk Effective Sample Size (ESS)
#'
#' @param chains Numeric matrix (`n_chains x n_draws`) or list of chain vectors.
#' @returns Scalar numeric bulk ESS.
#' @export
so_ess_bulk <- function(chains) {
  mat <- if (is.list(chains)) do.call(rbind, chains) else ensure_real_matrix(chains, "chains")
  rs_bayes_ess_bulk(mat)
}

#' Vehtari et al. (2021) Tail Effective Sample Size (ESS)
#'
#' @param chains Numeric matrix (`n_chains x n_draws`) or list of chain vectors.
#' @returns Scalar numeric tail ESS.
#' @export
so_ess_tail <- function(chains) {
  mat <- if (is.list(chains)) do.call(rbind, chains) else ensure_real_matrix(chains, "chains")
  rs_bayes_ess_tail(mat)
}

#' Pareto-Smoothed Importance Sampling Leave-One-Out CV (PSIS-LOO)
#'
#' Accepts either a `so_bayes_idata` object sampled with
#' `compute_log_lik = TRUE` OR a 3D numeric array `[n_chains, n_draws, n_obs]`.
#'
#' @param x A `so_bayes_idata` object or 3D numeric pointwise log-likelihood
#'   array.
#' @returns A named list with `elpd_loo`, `looic`, `p_loo`, `se`, `elpd_i`,
#'   `pareto_k`, `n_good`, `n_ok`, `n_bad`, and `n_very_bad`.
#' @export
so_psis_loo <- function(x) {
  if (inherits(x, "so_bayes_idata")) {
    return(x$.handle$psis_loo())
  }
  if (!is.array(x) || length(dim(x)) != 3L) {
    stop("`x` must be a `so_bayes_idata` or a 3D numeric array [chains, draws, obs].", call. = FALSE)
  }
  storage.mode(x) <- "double"
  rs_bayes_psis_loo(x)
}

#' Widely Applicable Information Criterion (WAIC)
#'
#' Accepts either a `so_bayes_idata` object sampled with
#' `compute_log_lik = TRUE` OR a 3D numeric array `[n_chains, n_draws, n_obs]`.
#'
#' @param x A `so_bayes_idata` object or 3D numeric pointwise log-likelihood
#'   array.
#' @returns A named list with `elpd_waic`, `waic`, `p_waic`, `se`, `elpd_i`,
#'   and `p_waic_i`.
#' @export
so_waic <- function(x) {
  if (inherits(x, "so_bayes_idata")) {
    return(x$.handle$waic())
  }
  if (!is.array(x) || length(dim(x)) != 3L) {
    stop("`x` must be a `so_bayes_idata` or a 3D numeric array [chains, draws, obs].", call. = FALSE)
  }
  storage.mode(x) <- "double"
  rs_bayes_waic(x)
}

#' ArviZ-Style Posterior Summary Table for `so_bayes_idata`
#'
#' @param idata A `so_bayes_idata` object.
#' @param hdi_prob Highest Density Interval mass in `(0, 1)` (default `0.94`).
#' @returns A `data.frame` with posterior mean, SD, HDI, ETI, MCSE, bulk/tail
#'   ESS, and split rank-normalized R-hat per parameter.
#' @export
so_bayes_summary <- function(idata, hdi_prob = 0.94) {
  if (!inherits(idata, "so_bayes_idata")) {
    stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  raw <- idata$.handle$summary(as.double(hdi_prob)[1L])
  data.frame(
    param = raw$param,
    mean = raw$mean,
    sd = raw$sd,
    hdi_low = raw$hdi_low,
    hdi_high = raw$hdi_high,
    eti_low = raw$eti_low,
    eti_high = raw$eti_high,
    mcse_mean = raw$mcse_mean,
    mcse_sd = raw$mcse_sd,
    ess_bulk = raw$ess_bulk,
    ess_tail = raw$ess_tail,
    r_hat = raw$r_hat,
    stringsAsFactors = FALSE
  )
}

#' Bayesian Linear Regression Preset via NUTS (`so-bayes`)
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param fit_intercept Logical; include intercept? Default `TRUE`.
#' @param beta_prior_sd Prior SD on regression coefficients (default `5.0`).
#' @param n_chains Number of NUTS chains (default `4L`).
#' @param n_warmup Warmup iterations per chain (default `400L`).
#' @param n_draws Post-warmup draws per chain (default `400L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_bayes_lm <- function(
  x,
  y,
  fit_intercept = TRUE,
  beta_prior_sd = 5.0,
  n_chains = 4L,
  n_warmup = 400L,
  n_draws = 400L,
  seed = 42L
) {
  h <- rs_bayes_lm(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    isTRUE(fit_intercept),
    as.double(beta_prior_sd)[1L],
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Bayesian Logistic Regression Preset via NUTS (`so-bayes`)
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary outcome vector (`0`/`1` or `FALSE`/`TRUE`).
#' @param fit_intercept Logical; include intercept? Default `TRUE`.
#' @param beta_prior_sd Prior SD on coefficients (default `2.5`).
#' @param n_chains Number of NUTS chains (default `4L`).
#' @param n_warmup Warmup iterations per chain (default `400L`).
#' @param n_draws Post-warmup draws per chain (default `400L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_bayes_logit <- function(
  x,
  y,
  fit_intercept = TRUE,
  beta_prior_sd = 2.5,
  n_chains = 4L,
  n_warmup = 400L,
  n_draws = 400L,
  seed = 42L
) {
  h <- rs_bayes_logit(
    ensure_real_matrix(x, "x"),
    y,
    isTRUE(fit_intercept),
    as.double(beta_prior_sd)[1L],
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Extract Posterior Draws Matrix from `so_bayes_idata`
#'
#' @param idata A `so_bayes_idata` object.
#' @param param Optional parameter name; if supplied returns an
#'   `n_chains x n_draws` matrix for that parameter, otherwise returns the
#'   stacked `(n_chains * n_draws) x n_params` named matrix.
#' @returns Numeric matrix of posterior draws.
#' @export
so_bayes_draws <- function(idata, param = NULL) {
  if (!inherits(idata, "so_bayes_idata")) {
    stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  idata$.handle$draws_matrix(if (is.null(param)) NULL else as.character(param)[1L])
}

#' @export
print.so_bayes_idata <- function(x, ...) {
  cat(sprintf(
    "StatOxide Bayesian InferenceData (%s: %d chains x %d draws, %d divergences)\n",
    toupper(x$method),
    x$n_chains,
    x$n_draws,
    x$n_divergences
  ))
  print(so_bayes_summary(x), digits = 4, row.names = FALSE)
  invisible(x)
}

#' @export
summary.so_bayes_idata <- function(object, hdi_prob = 0.94, ...) {
  so_bayes_summary(object, hdi_prob = hdi_prob)
}
