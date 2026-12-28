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
        param_names = handle$param_names(),
        mclmc_diagnostics = handle$mclmc_diagnostics()
      ),
      diag$extras
    ),
    class = "so_bayes_idata"
  )
}

bayes_opt_dbl <- function(v, nm) {
  if (is.null(v)) {
    return(NULL)
  }
  if (!is.numeric(v) || length(v) != 1L) {
    stop(sprintf("`%s` must be a scalar numeric or NULL.", nm), call. = FALSE)
  }
  as.double(v)[1L]
}

wrap_bayes_compiled_model <- function(handle) {
  structure(
    list(
      .handle = handle,
      param_names = function() handle$param_names(),
      unconstrained_names = function() handle$unconstrained_names(),
      obs_names = function() handle$obs_names(),
      unconstrained_dim = function() handle$unconstrained_dim(),
      n_obs = function() handle$n_obs(),
      eval_logp = function(z) handle$eval_logp(ensure_real_vec(z, "z")),
      eval_logp_and_grad = function(z) handle$eval_logp_and_grad(ensure_real_vec(z, "z")),
      constrain_draw = function(z) handle$constrain_draw(ensure_real_vec(z, "z")),
      eval_pointwise_log_lik = function(idata) {
        if (!inherits(idata, "so_bayes_idata")) {
          stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
        }
        handle$eval_pointwise_log_lik(idata$.handle)
      },
      eval_marginal_laplace = function(
        theta,
        theta_indices,
        latent_indices,
        u_init = NULL,
        inner_max_iter = 50L,
        inner_grad_tol = 1e-10,
        max_lm_damping = 1e12
      ) {
        handle$eval_marginal_laplace(
          ensure_real_vec(theta, "theta"),
          ensure_int_vec(theta_indices, "theta_indices"),
          ensure_int_vec(latent_indices, "latent_indices"),
          ensure_scalar_int(inner_max_iter, "inner_max_iter"),
          ensure_scalar_real(inner_grad_tol, "inner_grad_tol"),
          ensure_scalar_real(max_lm_damping, "max_lm_damping"),
          if (is.null(u_init)) NULL else ensure_real_vec(u_init, "u_init")
        )
      },
      fit_marginal_laplace = function(
        theta_indices,
        latent_indices,
        init_theta = NULL,
        init_u = NULL,
        inner_max_iter = 50L,
        inner_grad_tol = 1e-10,
        outer_max_iter = 200L,
        outer_grad_tol = 1e-6,
        compute_outer_hessian = TRUE,
        fd_step = 1e-5,
        max_lm_damping = 1e12
      ) {
        handle$fit_marginal_laplace(
          ensure_int_vec(theta_indices, "theta_indices"),
          ensure_int_vec(latent_indices, "latent_indices"),
          ensure_scalar_int(inner_max_iter, "inner_max_iter"),
          ensure_scalar_real(inner_grad_tol, "inner_grad_tol"),
          ensure_scalar_int(outer_max_iter, "outer_max_iter"),
          ensure_scalar_real(outer_grad_tol, "outer_grad_tol"),
          ensure_scalar_bool(compute_outer_hessian, "compute_outer_hessian"),
          ensure_scalar_real(fd_step, "fd_step"),
          ensure_scalar_real(max_lm_damping, "max_lm_damping"),
          if (is.null(init_theta)) NULL else ensure_real_vec(init_theta, "init_theta"),
          if (is.null(init_u)) NULL else ensure_real_vec(init_u, "init_u")
        )
      },
      sample_prior_predictive = function(n_draws = 500L, seed = 42L) {
        handle$sample_prior_predictive(
          ensure_scalar_int(n_draws, "n_draws"),
          ensure_scalar_int(seed, "seed")
        )
      },
      sample_posterior_predictive = function(idata, seed = 42L) {
        if (!inherits(idata, "so_bayes_idata")) {
          stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
        }
        handle$sample_posterior_predictive(idata$.handle, ensure_scalar_int(seed, "seed"))
      }
    ),
    class = "so_bayes_compiled_model"
  )
}

check_bayes_model <- function(model) {
  if (!inherits(model, c("so_bayes_model", "so_bayes_compiled_model", "so_bayes_formula_model"))) {
    stop(
      "`model` must be created with `so_bayes_model()`, `$compile()`, `so_bayes_formula()`, or `so_hierarchical_normal_model()`.",
      call. = FALSE
    )
  }
  model
}

coerce_chains_matrix <- function(chains, name = "chains") {
  if (is.list(chains)) {
    return(do.call(rbind, lapply(chains, ensure_real_vec, name = name)))
  }
  if (is.matrix(chains)) {
    return(ensure_real_matrix(chains, name))
  }
  if (is.numeric(chains)) {
    v <- ensure_real_vec(chains, name)
    return(matrix(v, nrow = 1L))
  }
  ensure_real_matrix(chains, name)
}

coerce_flat_draws <- function(x, name = "samples") {
  raw <- if (is.matrix(x) || is.array(x)) as.vector(x) else x
  ensure_real_vec(raw, name)
}

extract_log_z_scalar <- function(x, name) {
  if (inherits(x, "so_bayes_idata")) {
    if (is.null(x$log_marginal_likelihood)) {
      stop(
        sprintf(
          "`%s` has no `log_marginal_likelihood` (requires SMC or Laplace output).",
          name
        ),
        call. = FALSE
      )
    }
    return(as.double(x$log_marginal_likelihood)[1L])
  }
  if (!is.numeric(x) || length(x) != 1L) {
    stop(
      sprintf(
        "`%s` must be a scalar numeric log marginal likelihood or `so_bayes_idata` with `log_marginal_likelihood`.",
        name
      ),
      call. = FALSE
    )
  }
  as.double(x)[1L]
}

#' Create a Native Rust Bayesian Probabilistic Model (`so-bayes`)
#'
#' Constructs a mutable `ModelBuilder` backed by StatOxide's compiled
#' reverse-mode AD engine (`so-autodiff`) and unconstrained bijectors
#' (`so-bayes`), covering the full 63/63 `ModelBuilder` DSL:
#'
#' - **Scalar priors:** `$normal()`, `$half_normal()`, `$student_t()`,
#'   `$cauchy()`, `$half_cauchy()`, `$exponential()`, `$gamma()`,
#'   `$inverse_gamma()`, `$beta()`, `$log_normal()`, `$uniform()`, `$laplace()`
#' - **Vector & structured priors:** `$normal_vec()`, `$ordered_normal()`,
#'   `$half_normal_vec()`, `$student_t_vec()`, `$exponential_vec()`,
#'   `$gamma_vec()`, `$beta_vec()`, `$dirichlet()`, `$dirichlet_vars()`,
#'   `$lkj_cholesky()`
#' - **Deterministics & algebra:** `$deterministic()` (`add`, `sub`, `mul`,
#'   `div`, `neg`, `abs`, `exp`, `ln`, `ln_1p`, `sqrt`, `square`, `tanh`,
#'   `expit`, `softplus`, `logit`, `lgamma`), `$neg()`, `$abs()`, `$ln_1p()`,
#'   `$square()`, `$tanh()`, `$softplus()`, `$lgamma()`, `$dot()`,
#'   `$linear_combination()`, `$sum()`, `$logsumexp()`
#' - **Observed likelihoods & potentials:** `$observe_normal()`,
#'   `$observe_normal_vec()`, `$observe_normal_known_sd()`,
#'   `$observe_normal_vec_sd()`, `$observe_linear_normal()`,
#'   `$observe_bernoulli()`, `$observe_binomial()`, `$observe_bernoulli_logit()`,
#'   `$observe_linear_bernoulli_logit()`, `$observe_poisson()`,
#'   `$observe_poisson_log()`, `$observe_linear_poisson_log()`,
#'   `$observe_student_t()`, `$observe_exponential()`, `$observe_gamma()`,
#'   `$observe_beta()`, `$observe_multinomial()`, `$add_potential()`
#' - **Compilation:** `$compile()` returns a `"so_bayes_compiled_model"`
#'
#' @returns An S3 object of class `"so_bayes_model"`.
#' @export
so_bayes_model <- function() {
  handle <- BayesModelHandle$new()
  self <- structure(
    list(
      .handle = handle,
      param_names = function() handle$param_names(),
      compile = function() wrap_bayes_compiled_model(handle$compile()),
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
      inverse_gamma = function(name, shape = 1, scale = 1) {
        handle$inverse_gamma(as.character(name)[1L], shape, scale)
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
      laplace = function(name, loc = 0, scale = 1) {
        handle$laplace(as.character(name)[1L], loc, scale)
        invisible(self)
      },
      normal_vec = function(name, dim, mu = 0, sigma = 1) {
        handle$normal_vec(as.character(name)[1L], as.integer(dim)[1L], mu, sigma)
        invisible(self)
      },
      ordered_normal = function(name, dim, mu = 0, sigma = 1) {
        handle$ordered_normal(as.character(name)[1L], as.integer(dim)[1L], mu, sigma)
        invisible(self)
      },
      half_normal_vec = function(name, dim, sigma = 1) {
        handle$half_normal_vec(as.character(name)[1L], as.integer(dim)[1L], sigma)
        invisible(self)
      },
      student_t_vec = function(name, dim, df = 3, loc = 0, scale = 1) {
        handle$student_t_vec(as.character(name)[1L], as.integer(dim)[1L], df, loc, scale)
        invisible(self)
      },
      exponential_vec = function(name, dim, rate = 1) {
        handle$exponential_vec(as.character(name)[1L], as.integer(dim)[1L], rate)
        invisible(self)
      },
      gamma_vec = function(name, dim, shape = 1, rate = 1) {
        handle$gamma_vec(as.character(name)[1L], as.integer(dim)[1L], shape, rate)
        invisible(self)
      },
      beta_vec = function(name, dim, alpha = 1, beta = 1) {
        handle$beta_vec(as.character(name)[1L], as.integer(dim)[1L], alpha, beta)
        invisible(self)
      },
      dirichlet = function(name, alpha) {
        if (is.character(alpha) || is.list(alpha)) {
          handle$dirichlet_vars(as.character(name)[1L], alpha)
        } else {
          handle$dirichlet(as.character(name)[1L], ensure_real_vec(alpha, "alpha"))
        }
        invisible(self)
      },
      dirichlet_vars = function(name, alpha) {
        handle$dirichlet_vars(as.character(name)[1L], alpha)
        invisible(self)
      },
      lkj_cholesky = function(name, dim, eta = 1) {
        handle$lkj_cholesky(as.character(name)[1L], as.integer(dim)[1L], eta)
        invisible(self)
      },
      deterministic = function(name, op, a, b = NULL) {
        handle$deterministic(as.character(name)[1L], as.character(op)[1L], a, b)
        invisible(self)
      },
      neg = function(name, a) {
        handle$deterministic(as.character(name)[1L], "neg", a, NULL)
        invisible(self)
      },
      abs = function(name, a) {
        handle$deterministic(as.character(name)[1L], "abs", a, NULL)
        invisible(self)
      },
      ln_1p = function(name, a) {
        handle$deterministic(as.character(name)[1L], "ln_1p", a, NULL)
        invisible(self)
      },
      square = function(name, a) {
        handle$deterministic(as.character(name)[1L], "square", a, NULL)
        invisible(self)
      },
      tanh = function(name, a) {
        handle$deterministic(as.character(name)[1L], "tanh", a, NULL)
        invisible(self)
      },
      softplus = function(name, a) {
        handle$deterministic(as.character(name)[1L], "softplus", a, NULL)
        invisible(self)
      },
      lgamma = function(name, a) {
        handle$deterministic(as.character(name)[1L], "lgamma", a, NULL)
        invisible(self)
      },
      dot = function(name, lhs, rhs) {
        handle$dot(as.character(name)[1L], lhs, rhs)
        invisible(self)
      },
      linear_combination = function(name, weights, vars) {
        handle$linear_combination(
          as.character(name)[1L],
          ensure_real_vec(weights, "weights"),
          vars
        )
        invisible(self)
      },
      sum = function(name, vars) {
        handle$sum(as.character(name)[1L], vars)
        invisible(self)
      },
      logsumexp = function(name, vars) {
        handle$logsumexp(as.character(name)[1L], vars)
        invisible(self)
      },
      observe_normal = function(name, mu, sigma, y) {
        handle$observe_normal(as.character(name)[1L], mu, sigma, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_normal_vec = function(name, mu, sigma, y) {
        handle$observe_normal_vec(as.character(name)[1L], mu, sigma, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_normal_known_sd = function(name, mu, sigma, y) {
        handle$observe_normal_known_sd(
          as.character(name)[1L],
          mu,
          ensure_real_vec(sigma, "sigma"),
          ensure_real_vec(y, "y")
        )
        invisible(self)
      },
      observe_normal_vec_sd = function(name, mu, sigma, y) {
        handle$observe_normal_vec_sd(as.character(name)[1L], mu, sigma, ensure_real_vec(y, "y"))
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
      observe_bernoulli_logit = function(name, logit_p, y) {
        handle$observe_bernoulli_logit(as.character(name)[1L], logit_p, y)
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
      observe_poisson_log = function(name, log_rate, y) {
        handle$observe_poisson_log(as.character(name)[1L], log_rate, ensure_real_vec(y, "y"))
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
      },
      observe_student_t = function(name, df, loc, scale, y) {
        handle$observe_student_t(as.character(name)[1L], df, loc, scale, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_exponential = function(name, rate, y) {
        handle$observe_exponential(as.character(name)[1L], rate, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_gamma = function(name, shape, rate, y) {
        handle$observe_gamma(as.character(name)[1L], shape, rate, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_beta = function(name, alpha, beta, y) {
        handle$observe_beta(as.character(name)[1L], alpha, beta, ensure_real_vec(y, "y"))
        invisible(self)
      },
      observe_multinomial = function(name, probs, counts) {
        handle$observe_multinomial(as.character(name)[1L], probs, counts)
        invisible(self)
      },
      add_potential = function(name, logp_var) {
        handle$add_potential(as.character(name)[1L], logp_var)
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

#' @export
print.so_bayes_compiled_model <- function(x, ...) {
  pnames <- x$param_names()
  cat(sprintf(
    "StatOxide Compiled Bayesian Model (unconstrained_dim = %d, n_obs = %d, outputs: %s)\n",
    x$unconstrained_dim(),
    x$n_obs(),
    paste(pnames, collapse = ", ")
  ))
  invisible(x)
}

#' Sample a Bayesian Model with Dynamic Multinomial NUTS
#'
#' Runs StatOxide's zero-allocation Stan-style dynamic NUTS sampler with
#' windowed mass-matrix adaptation (`so-bayes`).
#'
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup adaptation iterations per chain (default `500L`).
#' @param n_draws Post-warmup draws per chain (default `500L`).
#' @param target_accept Target Metropolis acceptance rate (default `0.8`).
#' @param max_treedepth Maximum NUTS binary tree depth (default `10L`).
#' @param mass_matrix Adaptation metric: `"fisher_diag"` (default), `"low_rank"`,
#'   `"diag"` / `"diagonal"`, `"dense"`, or `"unit"`.
#' @param max_rank Maximum low-rank eigen-directions retained when
#'   `mass_matrix = "low_rank"` (default `20L`).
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
  mass_matrix = c("fisher_diag", "low_rank", "diag", "diagonal", "dense", "unit"),
  max_rank = 20L,
  compute_log_lik = FALSE,
  seed = 42L
) {
  check_bayes_model(model)
  mass_matrix <- match.arg(mass_matrix)
  h <- model$.handle$sample_nuts(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.double(target_accept)[1L],
    as.integer(max_treedepth)[1L],
    mass_matrix,
    ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
    as.integer(seed)[1L],
    as_opt_int(max_rank, "max_rank")
  )
  wrap_bayes_idata(h, match.call())
}

#' Sample a Bayesian Model with Static Hamiltonian Monte Carlo (HMC)
#'
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup iterations per chain (default `500L`).
#' @param n_draws Post-warmup draws per chain (default `500L`).
#' @param n_leapfrog Leapfrog steps per HMC transition (default `10L`).
#' @param target_accept Target acceptance rate (default `0.65`).
#' @param mass_matrix Adaptation metric: `"fisher_diag"` (default), `"low_rank"`,
#'   `"diag"` / `"diagonal"`, `"dense"`, or `"unit"`.
#' @param max_rank Maximum low-rank eigen-directions retained when
#'   `mass_matrix = "low_rank"` (default `20L`).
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
  mass_matrix = c("fisher_diag", "low_rank", "diag", "diagonal", "dense", "unit"),
  max_rank = 20L,
  compute_log_lik = FALSE,
  seed = 42L
) {
  check_bayes_model(model)
  mass_matrix <- match.arg(mass_matrix)
  h <- model$.handle$sample_hmc(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.integer(n_leapfrog)[1L],
    as.double(target_accept)[1L],
    mass_matrix,
    ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
    as.integer(seed)[1L],
    as_opt_int(max_rank, "max_rank")
  )
  wrap_bayes_idata(h, match.call())
}

#' Sample a Bayesian Model with Within-Orbit Adaptive Leapfrog NUTS (WALNUTS)
#'
#' Runs StatOxide's WALNUTS sampler (Bou-Rabee, Carpenter, Kleppe & Liu 2024)
#' with smooth randomized dyadic micro-step halving and telescoping multinomial
#' trajectory weighting (`so-bayes`).
#'
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup adaptation iterations per chain (default `500L`).
#' @param n_draws Post-warmup draws per chain (default `500L`).
#' @param target_accept Target macro-step acceptance rate in `[0.05, 0.999]`
#'   (default `0.8`).
#' @param max_treedepth Maximum binary tree depth in `1..14` (default `10L`).
#' @param max_delta_h Maximum Hamiltonian energy error before flagging a
#'   divergence (default `1000.0`).
#' @param max_halving_level Maximum dyadic micro-step halving level in `0..12`
#'   (default `8L`).
#' @param micro_energy_tol Smooth stopping energy tolerance `> 0` (default
#'   `0.25`).
#' @param max_stop_prob Maximum smooth stopping probability in `(0, 1)`
#'   (default `0.85`).
#' @param mass_matrix Adaptation metric: `"fisher_diag"` (default), `"low_rank"`,
#'   `"diag"` / `"diagonal"`, `"dense"`, or `"unit"`.
#' @param max_rank Maximum low-rank eigen-directions retained when
#'   `mass_matrix = "low_rank"` (default `20L`).
#' @param init_step_size Optional fixed positive initial macro step size.
#' @param init Optional numeric unconstrained starting vector shared across
#'   chains.
#' @param init_radius Half-width of random initialization box (default `1.0`).
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_sample_walnuts <- function(
  model,
  n_chains = 4L,
  n_warmup = 500L,
  n_draws = 500L,
  target_accept = 0.8,
  max_treedepth = 10L,
  max_delta_h = 1000.0,
  max_halving_level = 8L,
  micro_energy_tol = 0.25,
  max_stop_prob = 0.85,
  mass_matrix = c("fisher_diag", "low_rank", "diag", "diagonal", "dense", "unit"),
  max_rank = 20L,
  init_step_size = NULL,
  init = NULL,
  init_radius = 1.0,
  compute_log_lik = FALSE,
  seed = 42L
) {
  check_bayes_model(model)
  mass_matrix <- match.arg(mass_matrix)
  h <- model$.handle$sample_walnuts(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.double(target_accept)[1L],
    as.integer(max_treedepth)[1L],
    as.double(max_delta_h)[1L],
    as.integer(max_halving_level)[1L],
    as.double(micro_energy_tol)[1L],
    as.double(max_stop_prob)[1L],
    mass_matrix,
    as.double(init_radius)[1L],
    ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
    as.integer(seed)[1L],
    as_opt_int(max_rank, "max_rank"),
    bayes_opt_dbl(init_step_size, "init_step_size"),
    if (is.null(init)) NULL else ensure_real_vec(init, "init")
  )
  wrap_bayes_idata(h, match.call())
}

#' Sample a Bayesian Model with Unadjusted Microcanonical Langevin Monte Carlo (MCLMC)
#'
#' Runs StatOxide's unadjusted isokinetic MCLMC sampler (Robnik et al. 2023)
#' with exact `c = d - 1` Sundman measure, warmup tuning of `(D, eps, L)`, and
#' explicit post-warmup `mclmc_diagnostics` (`unadjusted`, `eevpd`,
#' `l_adapted`, `step_size`). Requires target unconstrained dimension `dim >= 2`.
#'
#' @param model A `so_bayes_model` or `so_bayes_compiled_model` with
#'   `unconstrained_dim >= 2`.
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup adaptation steps per chain (default `1000L`).
#' @param n_draws Post-warmup draws per chain (default `1000L`).
#' @param target_eevpd Target energy error variance per dimension (default
#'   `5e-4`).
#' @param max_eevpd Maximum allowable post-warmup `eevpd` before refusing draws
#'   (default `0.05`).
#' @param init_step_size Optional fixed positive initial step size.
#' @param init_l Optional fixed positive momentum decoherence length `L`.
#' @param adapt_mass_matrix Logical; adapt diagonal Fisher preconditioner during
#'   warmup? Default `TRUE`.
#' @param init Optional numeric unconstrained starting vector shared across
#'   chains.
#' @param init_radius Half-width of random initialization box (default `1.0`).
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"` with populated
#'   `mclmc_diagnostics` list (`unadjusted`, `eevpd`, `l_adapted`, `step_size`).
#' @export
so_sample_mclmc <- function(
  model,
  n_chains = 4L,
  n_warmup = 1000L,
  n_draws = 1000L,
  target_eevpd = 5e-4,
  max_eevpd = 0.05,
  init_step_size = NULL,
  init_l = NULL,
  adapt_mass_matrix = TRUE,
  init = NULL,
  init_radius = 1.0,
  compute_log_lik = FALSE,
  seed = 42L
) {
  check_bayes_model(model)
  h <- model$.handle$sample_mclmc(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.double(target_eevpd)[1L],
    as.double(max_eevpd)[1L],
    ensure_scalar_bool(adapt_mass_matrix, "adapt_mass_matrix"),
    as.double(init_radius)[1L],
    ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
    as.integer(seed)[1L],
    bayes_opt_dbl(init_step_size, "init_step_size"),
    bayes_opt_dbl(init_l, "init_l"),
    if (is.null(init)) NULL else ensure_real_vec(init, "init")
  )
  wrap_bayes_idata(h, match.call())
}

#' Sample a Bayesian Model with Neal (2003) Coordinate-Wise Slice Sampling
#'
#' Runs StatOxide's gradient-free univariate coordinate-wise slice sampler with
#' stepping-out and shrinkage (`so-bayes`).
#'
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup sweeps per chain (default `250L`).
#' @param n_draws Post-warmup sweeps per chain (default `500L`).
#' @param initial_width Initial slice bracket width per coordinate (default `1.0`).
#' @param max_stepping_out Maximum stepping-out expansions per coordinate
#'   (default `25L`).
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_sample_slice <- function(
  model,
  n_chains = 4L,
  n_warmup = 250L,
  n_draws = 500L,
  initial_width = 1.0,
  max_stepping_out = 25L,
  compute_log_lik = FALSE,
  seed = 42L
) {
  check_bayes_model(model)
  h <- model$.handle$sample_slice(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.double(initial_width)[1L],
    as.integer(max_stepping_out)[1L],
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Sample a Bayesian Model with Adaptive Random-Walk Metropolis-Hastings
#'
#' Runs StatOxide's Haario-Saksman-Tamminen (2001) adaptive Random-Walk
#' Metropolis-Hastings sampler with warmup covariance & scale tuning frozen
#' before sampling (`so-bayes`).
#'
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
#' @param n_chains Number of parallel chains (default `4L`).
#' @param n_warmup Warmup adaptation iterations per chain (default `1000L`).
#' @param n_draws Post-warmup draws per chain (default `1000L`).
#' @param initial_scale Initial isotropic proposal standard deviation
#'   (default `0.5`).
#' @param target_accept Target acceptance rate during warmup (default `0.234`).
#' @param compute_log_lik Logical; compute pointwise log-likelihoods? Default
#'   `FALSE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_sample_metropolis <- function(
  model,
  n_chains = 4L,
  n_warmup = 1000L,
  n_draws = 1000L,
  initial_scale = 0.5,
  target_accept = 0.234,
  compute_log_lik = FALSE,
  seed = 42L
) {
  check_bayes_model(model)
  h <- model$.handle$sample_metropolis(
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.double(initial_scale)[1L],
    as.double(target_accept)[1L],
    isTRUE(compute_log_lik),
    as.integer(seed)[1L]
  )
  wrap_bayes_idata(h, match.call())
}

#' Fit Automatic Differentiation Variational Inference (ADVI)
#'
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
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
  check_bayes_model(model)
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
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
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
  check_bayes_model(model)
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
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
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
  check_bayes_model(model)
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
#' @param model A `so_bayes_model` or `so_bayes_compiled_model`.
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
  check_bayes_model(model)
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

#' Monte Carlo Standard Error of the Posterior Mean (`so-bayes`)
#'
#' @param chains Numeric matrix (`n_chains x n_draws`), numeric vector
#'   (single chain), or list of equal-length chain vectors.
#' @returns Scalar numeric MCSE of the posterior mean.
#' @export
so_mcse_mean <- function(chains) {
  mat <- coerce_chains_matrix(chains, "chains")
  rs_bayes_mcse_mean(mat)
}

#' Monte Carlo Standard Error of the Posterior Standard Deviation (`so-bayes`)
#'
#' @param chains Numeric matrix (`n_chains x n_draws`), numeric vector
#'   (single chain), or list of equal-length chain vectors.
#' @returns Scalar numeric MCSE of the posterior standard deviation.
#' @export
so_mcse_sd <- function(chains) {
  mat <- coerce_chains_matrix(chains, "chains")
  rs_bayes_mcse_sd(mat)
}

#' Exact Shortest Contiguous Highest Density Interval (HDI)
#'
#' @param samples Numeric vector (or matrix/array flattened) of posterior draws.
#' @param prob Central probability mass in `(0, 1)` (default `0.94`).
#' @returns Named length-2 numeric vector `c(lower = ..., upper = ...)` with
#'   attribute `"prob"`.
#' @export
so_hdi <- function(samples, prob = 0.94) {
  rs_bayes_hdi(coerce_flat_draws(samples, "samples"), as.double(prob)[1L])
}

#' Equal-Tailed Credible Interval (ETI)
#'
#' @param samples Numeric vector (or matrix/array flattened) of posterior draws.
#' @param prob Central probability mass in `(0, 1)` (default `0.94`).
#' @returns Named length-2 numeric vector `c(lower = ..., upper = ...)` with
#'   attribute `"prob"`.
#' @export
so_eti <- function(samples, prob = 0.94) {
  rs_bayes_eti(coerce_flat_draws(samples, "samples"), as.double(prob)[1L])
}

#' Betancourt (2016) Energy Bayesian Fraction of Missing Information (E-BFMI)
#'
#' Computes per-chain E-BFMI from either a `so_bayes_idata` object or a numeric
#' matrix (`n_chains x n_draws`) / list of Hamiltonian energy vectors. Values
#' below `0.3` indicate poor momentum-energy exploration.
#'
#' @param x A `so_bayes_idata` object, numeric matrix (`n_chains x n_draws`),
#'   numeric vector (single chain), or list of energy vectors.
#' @returns Numeric vector of E-BFMI values (one per chain).
#' @export
so_bfmi_per_chain <- function(x) {
  if (inherits(x, "so_bayes_idata")) {
    return(x$.handle$bfmi())
  }
  mat <- coerce_chains_matrix(x, "x")
  rs_bayes_bfmi_per_chain(mat)
}

#' Pareto-Smoothed Importance Sampling Leave-One-Out CV (PSIS-LOO)
#'
#' Accepts either a `so_bayes_idata` object sampled with
#' `compute_log_lik = TRUE` OR a 3D numeric array `[n_chains, n_draws, n_obs]`.
#'
#' @param x A `so_bayes_idata` object or 3D numeric pointwise log-likelihood
#'   array.
#' @returns A named list with `elpd_loo`, `looic`, `p_loo`, `se`, `elpd_i`,
#'   `p_loo_i`, `pareto_k`, `n_good`, `n_ok`, `n_bad`, and `n_very_bad`.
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

#' Pareto-Smoothed Importance Sampling (PSIS) Tail Smoothing for Log Weights
#'
#' Applies Zhang & Stephens (2009) GPD tail smoothing with Vehtari et al.
#' (2017/2024) prior shrinkage to raw log importance weights.
#'
#' @param log_weights Numeric vector of raw log importance weights (length >= 5).
#' @param r_eff Relative effective sample size ratio (default `1.0`).
#' @returns Named list with `smoothed_log_weights` (normalized log weights) and
#'   scalar `pareto_k`.
#' @export
so_psis_smooth_log_weights <- function(log_weights, r_eff = 1.0) {
  rs_bayes_psis_smooth_log_weights(
    ensure_real_vec(log_weights, "log_weights"),
    as.double(r_eff)[1L]
  )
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

#' Bayesian Model Comparison via PSIS-LOO Stacking or Pseudo-BMA / Pseudo-BMA+
#'
#' Ranks candidate models by `elpd_loo` and computes optimal predictive model
#' weights via Bayesian Stacking (Yao et al. 2018), Akaike-style Pseudo-BMA, or
#' Bayesian-Bootstrap-regularized Pseudo-BMA+ (`"pseudo_bma_bb"`).
#'
#' @param models Named list of candidate models, where each element is a
#'   `so_bayes_idata` (sampled with `compute_log_lik = TRUE`), a 3D numeric
#'   pointwise log-likelihood array `[n_chains, n_draws, n_obs]`, or a list
#'   returned by [so_psis_loo()].
#' @param method Weighting method: `"stacking"` (default), `"pseudo_bma"`, or
#'   `"pseudo_bma_bb"`.
#' @param n_boot Number of Dirichlet Bayesian bootstrap replicates when
#'   `method = "pseudo_bma_bb"` (default `1000L`).
#' @param seed Deterministic RNG seed for `"pseudo_bma_bb"` (default `42L`).
#' @returns A `data.frame` ranked by descending `elpd_loo` (`rank = 0` is best)
#'   with columns `name`, `rank`, `elpd_loo`, `p_loo`, `elpd_diff`, `se`, `dse`,
#'   and `weight`, plus attribute `"method"`.
#' @export
so_compare_models <- function(
  models,
  method = c("stacking", "pseudo_bma", "pseudo_bma_bb"),
  n_boot = 1000L,
  seed = 42L
) {
  if (!is.list(models) || length(models) < 1L) {
    stop("`models` must be a non-empty list of models.", call. = FALSE)
  }
  method <- match.arg(method)
  mnames <- names(models)
  if (is.null(mnames)) {
    mnames <- paste0("model_", seq_along(models))
  } else {
    missing_nm <- is.na(mnames) | !nzchar(mnames)
    mnames[missing_nm] <- paste0("model_", which(missing_nm))
  }
  prepared <- vector("list", length(models))
  names(prepared) <- mnames
  for (i in seq_along(models)) {
    elem <- models[[i]]
    nm <- mnames[i]
    if (inherits(elem, "so_bayes_idata")) {
      ll <- elem$.handle$log_likelihood()
      if (is.null(ll)) {
        stop(
          sprintf(
            "Model `%s` has no pointwise log_likelihood (re-run with `compute_log_lik = TRUE`).",
            nm
          ),
          call. = FALSE
        )
      }
      prepared[[i]] <- ll
    } else if (is.array(elem) && length(dim(elem)) == 3L) {
      storage.mode(elem) <- "double"
      prepared[[i]] <- elem
    } else if (is.list(elem) && all(c("elpd_loo", "p_loo", "se", "elpd_i") %in% names(elem))) {
      prepared[[i]] <- list(
        elpd_loo = as.double(elem$elpd_loo)[1L],
        p_loo = as.double(elem$p_loo)[1L],
        se = as.double(elem$se)[1L],
        elpd_i = ensure_real_vec(elem$elpd_i, "elpd_i")
      )
    } else {
      stop(
        sprintf(
          "Model `%s` must be a `so_bayes_idata`, a 3D numeric log_likelihood array, or a `so_psis_loo()` result.",
          nm
        ),
        call. = FALSE
      )
    }
  }
  raw <- rs_bayes_compare_models(
    prepared,
    method,
    as.integer(n_boot)[1L],
    as.integer(seed)[1L]
  )
  df <- data.frame(
    name = raw$name,
    rank = raw$rank,
    elpd_loo = raw$elpd_loo,
    p_loo = raw$p_loo,
    elpd_diff = raw$elpd_diff,
    se = raw$se,
    dse = raw$dse,
    weight = raw$weight,
    stringsAsFactors = FALSE
  )
  attr(df, "method") <- raw$method
  df
}

#' Bayes Factor from Log Marginal Likelihoods (Kass & Raftery 1995)
#'
#' Computes `BF_10 = Z_1 / Z_0` and Kass & Raftery (1995) qualitative
#' evidence strength from two log marginal likelihoods (scalars or
#' `so_bayes_idata` outputs from [so_sample_smc()] / [so_fit_laplace()]).
#'
#' @param log_z_1 Log marginal likelihood `log(Z_1)` (scalar numeric or
#'   `so_bayes_idata` with `log_marginal_likelihood`).
#' @param log_z_0 Log marginal likelihood `log(Z_0)` (scalar numeric or
#'   `so_bayes_idata` with `log_marginal_likelihood`).
#' @returns Named list with `log_bf_10`, `bf_10`, `bf_01`, and `evidence`.
#' @export
so_bayes_factor <- function(log_z_1, log_z_0) {
  lz1 <- extract_log_z_scalar(log_z_1, "log_z_1")
  lz0 <- extract_log_z_scalar(log_z_0, "log_z_0")
  rs_bayes_factor(lz1, lz0)
}

#' Savage-Dickey Density Ratio Bayes Factor for Point-Null Hypotheses
#'
#' Tests `H0: theta = theta_0` against the nested alternative using Silverman
#' Gaussian KDE for the posterior density `p_hat(theta_0 | y)`.
#'
#' @param posterior_draws Numeric vector (or matrix/array flattened) of posterior
#'   draws for `theta`.
#' @param prior_density_at_null Analytical prior density `p(theta_0) > 0`.
#' @param null_value Point-null value `theta_0` (default `0.0`).
#' @returns Named list with `null_value`, `prior_density`, `posterior_density`,
#'   `bandwidth`, `bf_10`, `bf_01`, and `log_bf_10`.
#' @export
so_savage_dickey_bf <- function(posterior_draws, prior_density_at_null, null_value = 0.0) {
  rs_bayes_savage_dickey_bf(
    coerce_flat_draws(posterior_draws, "posterior_draws"),
    as.double(prior_density_at_null)[1L],
    as.double(null_value)[1L]
  )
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

#' Build a Compiled Hierarchical Normal-Normal Shrinkage Model (Eight Schools)
#'
#' Constructs a compiled `so_bayes_compiled_model` for the canonical
#' hierarchical Normal-Normal model (`mu ~ Normal(mu_0, s_mu^2)`,
#' `tau ~ HalfCauchy(s_tau)`, `y_j ~ Normal(theta_j, sigma_j^2)`) in either
#' non-centered (`centered = FALSE`, default, avoiding Neal's Funnel) or
#' centered (`centered = TRUE`) parameterization.
#'
#' @param y Numeric vector of group-level observed effects.
#' @param sigma Numeric vector of known positive group standard errors.
#' @param centered Logical; use centered (`TRUE`) or non-centered (`FALSE`,
#'   default) parameterization?
#' @param mu_prior_loc Optional hyperprior mean for `mu` (default `0.0`).
#' @param mu_prior_scale Optional hyperprior SD for `mu` (default `5.0`).
#' @param tau_prior_scale Optional Half-Cauchy scale for `tau` (default `5.0`).
#' @returns An S3 object of class `"so_bayes_compiled_model"` compatible with
#'   all `so_sample_*()` and `so_fit_*()` inference functions.
#' @export
so_hierarchical_normal_model <- function(
  y,
  sigma,
  centered = FALSE,
  mu_prior_loc = NULL,
  mu_prior_scale = NULL,
  tau_prior_scale = NULL
) {
  opt_dbl <- function(v, nm) {
    if (is.null(v)) {
      return(NULL)
    }
    if (!is.numeric(v) || length(v) != 1L) {
      stop(sprintf("`%s` must be a scalar numeric or NULL.", nm), call. = FALSE)
    }
    as.double(v)[1L]
  }
  h <- rs_bayes_hierarchical_normal_model(
    ensure_real_vec(y, "y"),
    ensure_real_vec(sigma, "sigma"),
    isTRUE(centered),
    opt_dbl(mu_prior_loc, "mu_prior_loc"),
    opt_dbl(mu_prior_scale, "mu_prior_scale"),
    opt_dbl(tau_prior_scale, "tau_prior_scale")
  )
  wrap_bayes_compiled_model(h)
}

#' Fit a Hierarchical Normal-Normal Shrinkage Model (Eight Schools) via NUTS
#'
#' Builds and fits the hierarchical Normal-Normal model with dynamic multinomial
#' NUTS, populating pointwise log-likelihoods for PSIS-LOO and WAIC (`so-bayes`).
#'
#' @param y Numeric vector of group-level observed effects.
#' @param sigma Numeric vector of known positive group standard errors.
#' @param centered Logical; use centered (`TRUE`) or non-centered (`FALSE`,
#'   default) parameterization?
#' @param mu_prior_loc Hyperprior location for `mu` (default `0.0`).
#' @param mu_prior_scale Hyperprior scale for `mu` (default `5.0`).
#' @param tau_prior_scale Half-Cauchy prior scale for `tau` (default `5.0`).
#' @param n_chains Number of NUTS chains (default `4L`).
#' @param n_warmup Warmup iterations per chain (default `500L`).
#' @param n_draws Post-warmup draws per chain (default `500L`).
#' @param target_accept Target Metropolis acceptance rate (default `0.90`).
#' @param max_treedepth Maximum NUTS tree depth (default `10L`).
#' @param mass_matrix Adaptation metric: `"fisher_diag"` (default), `"low_rank"`,
#'   `"diag"` / `"diagonal"`, `"dense"`, or `"unit"`.
#' @param max_rank Maximum low-rank eigen-directions retained when
#'   `mass_matrix = "low_rank"` (default `20L`).
#' @param hdi_prob Credible interval mass for summary diagnostics (default
#'   `0.94`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_bayes_idata"`.
#' @export
so_fit_hierarchical_normal <- function(
  y,
  sigma,
  centered = FALSE,
  mu_prior_loc = 0.0,
  mu_prior_scale = 5.0,
  tau_prior_scale = 5.0,
  n_chains = 4L,
  n_warmup = 500L,
  n_draws = 500L,
  target_accept = 0.90,
  max_treedepth = 10L,
  mass_matrix = c("fisher_diag", "low_rank", "diag", "diagonal", "dense", "unit"),
  max_rank = 20L,
  hdi_prob = 0.94,
  seed = 42L
) {
  mass_matrix <- match.arg(mass_matrix)
  h <- rs_bayes_fit_hierarchical_normal(
    ensure_real_vec(y, "y"),
    ensure_real_vec(sigma, "sigma"),
    ensure_scalar_bool(centered, "centered"),
    as.double(mu_prior_loc)[1L],
    as.double(mu_prior_scale)[1L],
    as.double(tau_prior_scale)[1L],
    as.integer(n_chains)[1L],
    as.integer(n_warmup)[1L],
    as.integer(n_draws)[1L],
    as.double(target_accept)[1L],
    as.integer(max_treedepth)[1L],
    mass_matrix,
    as.double(hdi_prob)[1L],
    as.integer(seed)[1L],
    as_opt_int(max_rank, "max_rank")
  )
  wrap_bayes_idata(h, match.call())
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
  if (...length() > 0L) {
    stop("unused arguments passed to `summary.so_bayes_idata()`.", call. = FALSE)
  }
  so_bayes_summary(object, hdi_prob = ensure_scalar_real(hdi_prob, "hdi_prob"))
}

#' Convert `so_bayes_idata` Posterior Draws to a Tidy `data.frame`
#'
#' Materializes posterior draws as a `data.frame` with columns `chain` (1-based),
#' `draw` (1-based), and one numeric column per constrained parameter. Rejects
#' reserved `"chain"` / `"draw"` parameter name collisions cleanly.
#'
#' @param x A `so_bayes_idata` object.
#' @param row.names Optional character vector of row names (default `NULL`).
#' @param optional Passed to [base::as.data.frame()] (default `FALSE`).
#' @param ... Must be empty (unknown arguments raise an error).
#' @returns A `data.frame` with `n_chains * n_draws` rows.
#' @export
as.data.frame.so_bayes_idata <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (!inherits(x, "so_bayes_idata")) {
    stop("`x` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  if (...length() > 0L) {
    stop("unused arguments passed to `as.data.frame.so_bayes_idata()`.", call. = FALSE)
  }
  ensure_scalar_bool(optional, "optional")
  raw <- x$.handle$draws_table()
  df <- as.data.frame(raw, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(row.names)) {
    rownames(df) <- row.names
  }
  df
}

#' Export `so_bayes_idata` Posterior Draws as an Arrow Stream (`{nanoarrow}`)
#'
#' Exports posterior draws with columns `chain`, `draw`, and one float64 column
#' per constrained parameter as a `{nanoarrow}` `nanoarrow_array_stream`.
#' Rejects reserved `"chain"` / `"draw"` parameter name collisions unconditionally.
#'
#' @param idata A `so_bayes_idata` object.
#' @returns A `nanoarrow_array_stream` object (requires `{nanoarrow}`).
#' @export
so_idata_to_arrow <- function(idata) {
  if (!inherits(idata, "so_bayes_idata")) {
    stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  # Validate parameter names (including reserved "chain"/"draw" collisions) in Rust first.
  raw <- idata$.handle$draws_table()
  if (!requireNamespace("nanoarrow", quietly = TRUE)) {
    stop(
      "The `{nanoarrow}` package is required for `so_idata_to_arrow()`; use `as.data.frame(idata)` directly.",
      call. = FALSE
    )
  }
  df <- as.data.frame(raw, stringsAsFactors = FALSE, check.names = FALSE)
  nanoarrow::as_nanoarrow_array_stream(df)
}

# =============================================================================
# Wave A4b + A4c: Sparse Marginal Laplace, BayesFormulaModel & Calibration Suite
# =============================================================================

bayes_validate_table <- function(data, name = "data") {
  tbl <- as_so_table(data)
  if (!is.list(tbl) || length(tbl) == 0L) {
    stop(sprintf("`%s` must be a non-empty data.frame or named list of columns.", name), call. = FALSE)
  }
  nms <- names(tbl)
  if (is.null(nms) || anyNA(nms) || any(!nzchar(nms))) {
    stop(sprintf("`%s` must have non-empty, non-missing column names.", name), call. = FALSE)
  }
  lens <- lengths(tbl)
  if (length(unique(lens)) != 1L) {
    stop(
      sprintf("`%s` has mismatched column lengths (%s).", name, paste(lens, collapse = ", ")),
      call. = FALSE
    )
  }
  tbl
}

bayes_validate_mass_matrix_and_rank <- function(mass_matrix, max_rank) {
  mm <- tolower(ensure_scalar_chr(mass_matrix, "mass_matrix"))
  low_rank_aliases <- c("low_rank", "low-rank", "lowrank", "fisher_low_rank", "fisher-low-rank", "fisherlowrank")
  valid_mm <- c(
    "fisher_diag", "fisher-diag", "fisherdiag", "fisher", "fisher_diagonal",
    low_rank_aliases,
    "diag", "diagonal", "dense", "full", "unit", "identity"
  )
  if (!(mm %in% valid_mm)) {
    stop(
      sprintf(
        "invalid `mass_matrix` `%s` (expected 'fisher_diag', 'low_rank', 'diag'/'diagonal', 'dense', or 'unit').",
        mass_matrix
      ),
      call. = FALSE
    )
  }
  mr <- as_opt_int(max_rank, "max_rank")
  if (!is.null(mr)) {
    if (mr < 1L) {
      stop(sprintf("`max_rank` must be >= 1, got %d.", mr), call. = FALSE)
    }
    if (!(mm %in% low_rank_aliases)) {
      stop(
        sprintf(
          "`max_rank` is only valid when `mass_matrix = 'low_rank'`, got `mass_matrix = '%s'`.",
          mass_matrix
        ),
        call. = FALSE
      )
    }
  }
  list(mass_matrix = mm, max_rank = mr)
}

wrap_bayes_formula_model <- function(handle) {
  structure(
    list(
      .handle = handle,
      family = function() handle$family(),
      random_effects_param = function() handle$random_effects_param(),
      n_obs = function() handle$n_obs(),
      kept_rows = function() handle$kept_rows(),
      response = function() handle$response(),
      binomial_trials = function() handle$binomial_trials(),
      has_intercept = function() handle$has_intercept(),
      centered_predictors = function() handle$centered_predictors(),
      fixed_effect_names = function() handle$fixed_effect_names(),
      predictor_means = function() handle$predictor_means(),
      predictor_sds = function() handle$predictor_sds(),
      param_names = function() handle$param_names(),
      unconstrained_names = function() handle$unconstrained_names(),
      unconstrained_dim = function() handle$unconstrained_dim(),
      theta_indices = function() handle$theta_indices(),
      u_indices = function() handle$u_indices(),
      random_effect_blocks = function() handle$random_effect_blocks(),
      compiled = function() wrap_bayes_compiled_model(handle$compiled()),
      sample_nuts = function(
        n_chains = 4L,
        n_warmup = 500L,
        n_draws = 500L,
        target_accept = 0.8,
        max_treedepth = 10L,
        mass_matrix = "fisher_diag",
        max_rank = NULL,
        compute_log_lik = TRUE,
        seed = 42L
      ) {
        mm_cfg <- bayes_validate_mass_matrix_and_rank(mass_matrix, max_rank)
        h <- handle$sample_nuts(
          ensure_scalar_int(n_chains, "n_chains"),
          ensure_scalar_int(n_warmup, "n_warmup"),
          ensure_scalar_int(n_draws, "n_draws"),
          ensure_scalar_real(target_accept, "target_accept"),
          ensure_scalar_int(max_treedepth, "max_treedepth"),
          mm_cfg$mass_matrix,
          ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
          ensure_scalar_int(seed, "seed"),
          mm_cfg$max_rank
        )
        wrap_bayes_idata(h, match.call())
      },
      sample_walnuts = function(
        n_chains = 4L,
        n_warmup = 500L,
        n_draws = 500L,
        target_accept = 0.8,
        max_treedepth = 10L,
        max_delta_h = 1000.0,
        max_halving_level = 8L,
        micro_energy_tol = 0.25,
        max_stop_prob = 0.85,
        mass_matrix = "fisher_diag",
        max_rank = NULL,
        init_step_size = NULL,
        init = NULL,
        init_radius = 1.0,
        compute_log_lik = TRUE,
        seed = 42L
      ) {
        mm_cfg <- bayes_validate_mass_matrix_and_rank(mass_matrix, max_rank)
        h <- handle$sample_walnuts(
          ensure_scalar_int(n_chains, "n_chains"),
          ensure_scalar_int(n_warmup, "n_warmup"),
          ensure_scalar_int(n_draws, "n_draws"),
          ensure_scalar_real(target_accept, "target_accept"),
          ensure_scalar_int(max_treedepth, "max_treedepth"),
          ensure_scalar_real(max_delta_h, "max_delta_h"),
          ensure_scalar_int(max_halving_level, "max_halving_level"),
          ensure_scalar_real(micro_energy_tol, "micro_energy_tol"),
          ensure_scalar_real(max_stop_prob, "max_stop_prob"),
          mm_cfg$mass_matrix,
          ensure_scalar_real(init_radius, "init_radius"),
          ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
          ensure_scalar_int(seed, "seed"),
          mm_cfg$max_rank,
          as_opt_real(init_step_size, "init_step_size"),
          if (is.null(init)) NULL else ensure_real_vec(init, "init")
        )
        wrap_bayes_idata(h, match.call())
      },
      sample_mclmc = function(
        n_chains = 4L,
        n_warmup = 1000L,
        n_draws = 1000L,
        target_eevpd = 5e-4,
        max_eevpd = 0.05,
        init_step_size = NULL,
        init_l = NULL,
        adapt_mass_matrix = TRUE,
        init = NULL,
        init_radius = 1.0,
        compute_log_lik = TRUE,
        seed = 42L
      ) {
        h <- handle$sample_mclmc(
          ensure_scalar_int(n_chains, "n_chains"),
          ensure_scalar_int(n_warmup, "n_warmup"),
          ensure_scalar_int(n_draws, "n_draws"),
          ensure_scalar_real(target_eevpd, "target_eevpd"),
          ensure_scalar_real(max_eevpd, "max_eevpd"),
          ensure_scalar_bool(adapt_mass_matrix, "adapt_mass_matrix"),
          ensure_scalar_real(init_radius, "init_radius"),
          ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
          ensure_scalar_int(seed, "seed"),
          as_opt_real(init_step_size, "init_step_size"),
          as_opt_real(init_l, "init_l"),
          if (is.null(init)) NULL else ensure_real_vec(init, "init")
        )
        wrap_bayes_idata(h, match.call())
      },
      fit_laplace = function(
        max_iter = 500L,
        n_draws = 1000L,
        compute_log_lik = FALSE,
        seed = 42L
      ) {
        h <- handle$fit_laplace(
          ensure_scalar_int(max_iter, "max_iter"),
          ensure_scalar_int(n_draws, "n_draws"),
          ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
          ensure_scalar_int(seed, "seed")
        )
        wrap_bayes_idata(h, match.call())
      },
      fit_advi = function(
        mode = "meanfield",
        max_iter = 3000L,
        learning_rate = 0.05,
        mc_samples = 8L,
        n_draws = 1000L,
        compute_log_lik = FALSE,
        seed = 42L
      ) {
        h <- handle$fit_advi(
          ensure_scalar_chr(mode, "mode"),
          ensure_scalar_int(max_iter, "max_iter"),
          ensure_scalar_real(learning_rate, "learning_rate"),
          ensure_scalar_int(mc_samples, "mc_samples"),
          ensure_scalar_int(n_draws, "n_draws"),
          ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
          ensure_scalar_int(seed, "seed")
        )
        wrap_bayes_idata(h, match.call())
      },
      fit_pathfinder = function(
        n_paths = 4L,
        max_iter = 200L,
        n_draws = 1000L,
        compute_log_lik = FALSE,
        seed = 42L
      ) {
        h <- handle$fit_pathfinder(
          ensure_scalar_int(n_paths, "n_paths"),
          ensure_scalar_int(max_iter, "max_iter"),
          ensure_scalar_int(n_draws, "n_draws"),
          ensure_scalar_bool(compute_log_lik, "compute_log_lik"),
          ensure_scalar_int(seed, "seed")
        )
        wrap_bayes_idata(h, match.call())
      },
      eval_marginal_laplace = function(
        theta,
        theta_indices = NULL,
        latent_indices = NULL,
        u_init = NULL,
        inner_max_iter = 50L,
        inner_grad_tol = 1e-10,
        max_lm_damping = 1e12
      ) {
        handle$eval_marginal_laplace(
          ensure_real_vec(theta, "theta"),
          ensure_scalar_int(inner_max_iter, "inner_max_iter"),
          ensure_scalar_real(inner_grad_tol, "inner_grad_tol"),
          ensure_scalar_real(max_lm_damping, "max_lm_damping"),
          if (is.null(theta_indices)) NULL else ensure_int_vec(theta_indices, "theta_indices"),
          if (is.null(latent_indices)) NULL else ensure_int_vec(latent_indices, "latent_indices"),
          if (is.null(u_init)) NULL else ensure_real_vec(u_init, "u_init")
        )
      },
      fit_marginal_laplace = function(
        theta_indices = NULL,
        latent_indices = NULL,
        init_theta = NULL,
        init_u = NULL,
        inner_max_iter = 50L,
        inner_grad_tol = 1e-10,
        outer_max_iter = 200L,
        outer_grad_tol = 1e-6,
        compute_outer_hessian = TRUE,
        fd_step = 1e-5,
        max_lm_damping = 1e12
      ) {
        handle$fit_marginal_laplace(
          ensure_scalar_int(inner_max_iter, "inner_max_iter"),
          ensure_scalar_real(inner_grad_tol, "inner_grad_tol"),
          ensure_scalar_int(outer_max_iter, "outer_max_iter"),
          ensure_scalar_real(outer_grad_tol, "outer_grad_tol"),
          ensure_scalar_bool(compute_outer_hessian, "compute_outer_hessian"),
          ensure_scalar_real(fd_step, "fd_step"),
          ensure_scalar_real(max_lm_damping, "max_lm_damping"),
          if (is.null(theta_indices)) NULL else ensure_int_vec(theta_indices, "theta_indices"),
          if (is.null(latent_indices)) NULL else ensure_int_vec(latent_indices, "latent_indices"),
          if (is.null(init_theta)) NULL else ensure_real_vec(init_theta, "init_theta"),
          if (is.null(init_u)) NULL else ensure_real_vec(init_u, "init_u")
        )
      },
      eval_pointwise_log_lik = function(idata) {
        if (!inherits(idata, "so_bayes_idata")) {
          stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
        }
        handle$eval_pointwise_log_lik(idata$.handle)
      },
      sample_posterior_predictive = function(idata, seed = 42L) {
        if (!inherits(idata, "so_bayes_idata")) {
          stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
        }
        handle$sample_posterior_predictive(idata$.handle, ensure_scalar_int(seed, "seed"))
      }
    ),
    class = "so_bayes_formula_model"
  )
}

#' @export
print.so_bayes_formula_model <- function(x, ...) {
  if (...length() > 0L) {
    stop("unused arguments passed to `print.so_bayes_formula_model()`.", call. = FALSE)
  }
  cat(sprintf(
    "StatOxide Bayesian Formula Model (family = %s, re_param = %s, n_obs = %d, dim = %d, d_theta = %d, d_u = %d)\n",
    x$family(),
    x$random_effects_param(),
    x$n_obs(),
    x$unconstrained_dim(),
    length(x$theta_indices()),
    length(x$u_indices())
  ))
  invisible(x)
}

#' Build a Compiled `brms`/`Bambi`-Style Bayesian Formula Model (`so-bayes`)
#'
#' Lowers a Wilkinson-Rogers formula with optional `lme4`-style mixed effects
#' (`(1 | g)`, `(1 + x | g)`, `(1 + x || g)`) and `offset(...)` into a compiled
#' `so_bayes_formula_model` with internally centered predictors, auto-scaled
#' weakly informative priors, and exact unconstrained `(theta_indices, u_indices)`
#' partitioning.
#'
#' @param formula An R formula or character formula string.
#' @param data A `data.frame`, `tibble`, `data.table`, `matrix`, named `list`,
#'   or `{nanoarrow}` array/stream.
#' @param family Likelihood family: `"gaussian"` (default), `"student_t"`,
#'   `"bernoulli"`, `"binomial"`, `"poisson"`, or `"negative_binomial"`.
#' @param missing Missing-value policy: `"raise"` (default) or `"omit"`.
#'   `"propagate"` is refused per ADR-008 `N6`.
#' @param random_effects_param Random-effects parameterization:
#'   `"non_centered"` (default) or `"centered"`.
#' @param center_predictors Logical; internally mean-center non-intercept
#'   fixed-effect predictors? Default `TRUE`.
#' @param scale_prior Weakly informative scale prior family for residual/group
#'   SDs: `"exponential"` (default), `"half_normal"`, or `"half_cauchy"`.
#' @param prior_scale_multiplier Positive multiplier for auto-scaled slope and
#'   intercept priors (default `2.5`).
#' @param lkj_eta Positive LKJ Cholesky shape parameter for correlated random
#'   effects (default `2.0`).
#' @param binomial_trials_col Optional column name in `data` supplying Binomial
#'   trial counts (for `family = "binomial"`).
#' @param binomial_trials Optional numeric/integer vector of Binomial trial
#'   counts aligned to raw `data` rows (for `family = "binomial"`).
#' @param offset_col Optional column name in `data` supplying a linear predictor
#'   offset (alternative to inline `offset(col)` in `formula`).
#' @returns An S3 object of class `"so_bayes_formula_model"`.
#' @export
so_bayes_formula <- function(
  formula,
  data,
  family = "gaussian",
  missing = "raise",
  random_effects_param = "non_centered",
  center_predictors = TRUE,
  scale_prior = "exponential",
  prior_scale_multiplier = 2.5,
  lkj_eta = 2.0,
  binomial_trials_col = NULL,
  binomial_trials = NULL,
  offset_col = NULL
) {
  f_str <- canonicalize_formula(formula)
  tbl <- bayes_validate_table(data, "data")
  fam <- ensure_scalar_chr(family, "family")
  miss <- ensure_scalar_chr(missing, "missing")
  re_param <- ensure_scalar_chr(random_effects_param, "random_effects_param")
  cp <- ensure_scalar_bool(center_predictors, "center_predictors")
  sp <- ensure_scalar_chr(scale_prior, "scale_prior")
  psm <- ensure_scalar_real(prior_scale_multiplier, "prior_scale_multiplier")
  eta <- ensure_scalar_real(lkj_eta, "lkj_eta")
  bt_col <- as_opt_chr(binomial_trials_col, "binomial_trials_col")
  bt_vec <- if (is.null(binomial_trials)) NULL else ensure_real_vec(binomial_trials, "binomial_trials")
  off_col <- as_opt_chr(offset_col, "offset_col")

  h <- BayesFormulaModelHandle$new(
    f_str,
    tbl,
    fam,
    miss,
    re_param,
    cp,
    sp,
    psm,
    eta,
    bt_col,
    bt_vec,
    off_col
  )
  wrap_bayes_formula_model(h)
}

#' Build and Fit a Bayesian Formula Model in One Call (`so-bayes`)
#'
#' Constructs a [so_bayes_formula()] model and fits it with `"nuts"`,
#' `"walnuts"`, `"mclmc"`, `"laplace"`, `"marginal_laplace"`, `"advi"`, or
#' `"pathfinder"`. Validates `mass_matrix`, `max_rank`, and `hdi_prob` upfront
#' regardless of `method`.
#'
#' @inheritParams so_bayes_formula
#' @param method Inference engine: `"nuts"` (default), `"walnuts"`, `"mclmc"`,
#'   `"laplace"`, `"marginal_laplace"` (alias `"sparse_laplace"`), `"advi"`, or
#'   `"pathfinder"`.
#' @param n_draws Post-warmup draws per chain (or approximation draws; default `500L`).
#' @param n_warmup Warmup iterations per chain for MCMC methods (default `500L`).
#' @param n_chains Number of parallel MCMC chains (default `4L`).
#' @param target_accept Target acceptance rate for NUTS/WALNUTS (default `0.8`).
#' @param max_treedepth Maximum tree depth for NUTS/WALNUTS (default `10L`).
#' @param mass_matrix Mass matrix adaptation metric: `"fisher_diag"` (default),
#'   `"low_rank"`, `"diag"` / `"diagonal"`, `"dense"`, or `"unit"`.
#' @param hdi_prob Credible interval mass strictly in `(0, 1)` (default `0.94`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param max_rank Optional positive integer rank cap for `mass_matrix = "low_rank"`.
#' @returns A named list containing `model` (`so_bayes_formula_model`) and
#'   method-specific outputs (`idata`, `summary`, `psis_loo`, `waic`,
#'   `n_divergences`, `bfmi` for MCMC; `idata` + diagnostics for VI/Laplace; or
#'   Sparse Marginal Laplace outputs for `"marginal_laplace"`).
#' @export
so_fit_bayes_formula <- function(
  formula,
  data,
  family = "gaussian",
  method = "nuts",
  missing = "raise",
  random_effects_param = "non_centered",
  center_predictors = TRUE,
  scale_prior = "exponential",
  prior_scale_multiplier = 2.5,
  lkj_eta = 2.0,
  binomial_trials_col = NULL,
  binomial_trials = NULL,
  offset_col = NULL,
  n_draws = 500L,
  n_warmup = 500L,
  n_chains = 4L,
  target_accept = 0.8,
  max_treedepth = 10L,
  mass_matrix = "fisher_diag",
  hdi_prob = 0.94,
  seed = 42L,
  max_rank = NULL
) {
  # Upfront validation across ALL methods (mass_matrix, max_rank, hdi_prob, and sampler bounds).
  meth <- tolower(ensure_scalar_chr(method, "method"))
  valid_methods <- c("nuts", "walnuts", "mclmc", "laplace", "marginal_laplace", "sparse_laplace", "advi", "pathfinder")
  if (!(meth %in% valid_methods)) {
    stop(
      sprintf(
        "invalid `method` `%s` (expected 'nuts', 'walnuts', 'mclmc', 'laplace', 'marginal_laplace', 'advi', or 'pathfinder').",
        method
      ),
      call. = FALSE
    )
  }
  mm_cfg <- bayes_validate_mass_matrix_and_rank(mass_matrix, max_rank)
  mm <- mm_cfg$mass_matrix
  mr <- mm_cfg$max_rank
  hp <- ensure_scalar_real(hdi_prob, "hdi_prob")
  if (hp <= 0.0 || hp >= 1.0) {
    stop(sprintf("`hdi_prob` must lie strictly in (0, 1), got %g.", hp), call. = FALSE)
  }
  nd <- ensure_scalar_int(n_draws, "n_draws")
  if (nd < 1L) {
    stop(sprintf("`n_draws` must be >= 1, got %d.", nd), call. = FALSE)
  }
  nw <- ensure_scalar_int(n_warmup, "n_warmup")
  if (nw < 0L) {
    stop(sprintf("`n_warmup` must be >= 0, got %d.", nw), call. = FALSE)
  }
  nc <- ensure_scalar_int(n_chains, "n_chains")
  if (nc < 1L) {
    stop(sprintf("`n_chains` must be >= 1, got %d.", nc), call. = FALSE)
  }
  ta <- ensure_scalar_real(target_accept, "target_accept")
  if (ta < 0.05 || ta > 0.999) {
    stop(sprintf("`target_accept` must lie in [0.05, 0.999], got %g.", ta), call. = FALSE)
  }
  mt <- ensure_scalar_int(max_treedepth, "max_treedepth")
  if (mt < 1L || mt > 14L) {
    stop(sprintf("`max_treedepth` must lie in 1..14, got %d.", mt), call. = FALSE)
  }
  sd_i <- ensure_scalar_int(seed, "seed")
  if (sd_i < 0L) {
    stop(sprintf("`seed` must be >= 0, got %d.", sd_i), call. = FALSE)
  }

  fm <- so_bayes_formula(
    formula = formula,
    data = data,
    family = family,
    missing = missing,
    random_effects_param = random_effects_param,
    center_predictors = center_predictors,
    scale_prior = scale_prior,
    prior_scale_multiplier = prior_scale_multiplier,
    lkj_eta = lkj_eta,
    binomial_trials_col = binomial_trials_col,
    binomial_trials = binomial_trials,
    offset_col = offset_col
  )

  if (meth %in% c("nuts", "walnuts", "mclmc")) {
    idata <- if (meth == "nuts") {
      fm$sample_nuts(
        n_chains = nc,
        n_warmup = nw,
        n_draws = nd,
        target_accept = ta,
        max_treedepth = mt,
        mass_matrix = mm,
        max_rank = mr,
        compute_log_lik = TRUE,
        seed = sd_i
      )
    } else if (meth == "walnuts") {
      fm$sample_walnuts(
        n_chains = nc,
        n_warmup = nw,
        n_draws = nd,
        target_accept = ta,
        max_treedepth = mt,
        mass_matrix = mm,
        max_rank = mr,
        compute_log_lik = TRUE,
        seed = sd_i
      )
    } else {
      fm$sample_mclmc(
        n_chains = nc,
        n_warmup = nw,
        n_draws = nd,
        compute_log_lik = TRUE,
        seed = sd_i
      )
    }
    summ <- so_bayes_summary(idata, hdi_prob = hp)
    has_ll <- !is.null(idata$.handle$log_likelihood())
    loo_res <- if (has_ll) so_psis_loo(idata) else NULL
    waic_res <- if (has_ll) so_waic(idata) else NULL
    bfmi_vals <- tryCatch(so_bfmi_per_chain(idata), error = function(e) numeric(0L))
    return(list(
      model = fm,
      idata = idata,
      summary = summ,
      psis_loo = loo_res,
      waic = waic_res,
      n_divergences = idata$n_divergences,
      bfmi = bfmi_vals
    ))
  }

  if (meth == "laplace") {
    idata <- fm$fit_laplace(n_draws = nd, compute_log_lik = FALSE, seed = sd_i)
    return(list(
      model = fm,
      idata = idata,
      summary = if (nd >= 4L) so_bayes_summary(idata, hdi_prob = hp) else NULL,
      mode_constrained = idata$mode_constrained,
      logp_at_mode = idata$logp_at_mode,
      log_marginal_likelihood = idata$log_marginal_likelihood,
      converged = isTRUE(identical(idata$converged, 1.0)),
      iterations = as.integer(idata$iterations)[1L]
    ))
  }

  if (meth %in% c("marginal_laplace", "sparse_laplace")) {
    res <- fm$fit_marginal_laplace()
    res$model <- fm
    return(res)
  }

  if (meth == "advi") {
    idata <- fm$fit_advi(n_draws = nd, compute_log_lik = FALSE, seed = sd_i)
    return(list(
      model = fm,
      idata = idata,
      summary = if (nd >= 4L) so_bayes_summary(idata, hdi_prob = hp) else NULL,
      final_elbo = idata$final_elbo,
      converged = isTRUE(identical(idata$converged, 1.0)),
      iterations = as.integer(idata$iterations)[1L]
    ))
  }

  # meth == "pathfinder"
  idata <- fm$fit_pathfinder(n_draws = nd, compute_log_lik = FALSE, seed = sd_i)
  list(
    model = fm,
    idata = idata,
    summary = if (nd >= 4L) so_bayes_summary(idata, hdi_prob = hp) else NULL,
    best_elbo = idata$best_elbo,
    pareto_k = idata$pareto_k
  )
}

#' Evaluate TMB-Grade Sparse Marginal Laplace Log-Likelihood & Implicit Gradient
#'
#' Evaluates the Laplace marginal log-likelihood and exact implicit outer
#' gradient at fixed `theta` over the 1-based unconstrained parameter partition
#' `(theta_indices, latent_indices)` via Powell-Toint star coloring, sparse
#' Cholesky, and Takahashi selected inversion (`so-bayes::eval_marginal_laplace`).
#'
#' @param model A `so_bayes_formula_model`, `so_bayes_compiled_model`, or
#'   `so_bayes_model`.
#' @param theta Numeric vector of outer parameter values.
#' @param theta_indices Optional 1-based integer vector of outer parameter
#'   indices (defaults to `model$theta_indices()` on `so_bayes_formula_model`;
#'   required on `so_bayes_compiled_model` / `so_bayes_model`).
#' @param latent_indices Optional 1-based integer vector of latent parameter
#'   indices (defaults to `model$u_indices()` on `so_bayes_formula_model`;
#'   required on `so_bayes_compiled_model` / `so_bayes_model`).
#' @param u_init Optional numeric initial latent vector for inner Sparse-Newton.
#' @param inner_max_iter Positive integer inner Sparse-Newton budget (default `50L`).
#' @param inner_grad_tol Positive inner gradient infinity-norm tolerance (default `1e-10`).
#' @param max_lm_damping Positive maximum Levenberg-Marquardt damping before
#'   refusing an indefinite inner Hessian (default `1e12`).
#' @returns Named list with `theta`, `u_hat`, `joint_logp`, `log_det_h_uu`,
#'   `marginal_logp`, `grad_theta`, `inner_grad_inf_norm`, `inner_iterations`,
#'   `n_colors`, and `nnz_h_uu_lower`.
#' @export
so_eval_marginal_laplace <- function(
  model,
  theta,
  theta_indices = NULL,
  latent_indices = NULL,
  u_init = NULL,
  inner_max_iter = 50L,
  inner_grad_tol = 1e-10,
  max_lm_damping = 1e12
) {
  check_bayes_model(model)
  th <- ensure_real_vec(theta, "theta")
  u0 <- if (is.null(u_init)) NULL else ensure_real_vec(u_init, "u_init")
  imi <- ensure_scalar_int(inner_max_iter, "inner_max_iter")
  igt <- ensure_scalar_real(inner_grad_tol, "inner_grad_tol")
  mld <- ensure_scalar_real(max_lm_damping, "max_lm_damping")

  if (inherits(model, "so_bayes_formula_model")) {
    return(model$.handle$eval_marginal_laplace(
      th,
      imi,
      igt,
      mld,
      if (is.null(theta_indices)) NULL else ensure_int_vec(theta_indices, "theta_indices"),
      if (is.null(latent_indices)) NULL else ensure_int_vec(latent_indices, "latent_indices"),
      u0
    ))
  }
  if (is.null(theta_indices) || is.null(latent_indices)) {
    stop(
      "`theta_indices` and `latent_indices` are required when calling `so_eval_marginal_laplace()` on a `so_bayes_compiled_model` or `so_bayes_model`.",
      call. = FALSE
    )
  }
  model$.handle$eval_marginal_laplace(
    th,
    ensure_int_vec(theta_indices, "theta_indices"),
    ensure_int_vec(latent_indices, "latent_indices"),
    imi,
    igt,
    mld,
    u0
  )
}

#' Maximize TMB-Grade Sparse Marginal Laplace Log-Likelihood (`so-bayes`)
#'
#' Maximizes the Laplace marginal log-likelihood over `theta_indices` while
#' integrating out `latent_indices` via outer L-BFGS with exact implicit
#' gradients and optional outer Hessian / marginal latent variances
#' (`so-bayes::fit_marginal_laplace`).
#'
#' @inheritParams so_eval_marginal_laplace
#' @param init_theta Optional numeric initial outer parameter vector.
#' @param init_u Optional numeric initial latent parameter vector.
#' @param outer_max_iter Positive integer outer L-BFGS budget (default `200L`).
#' @param outer_grad_tol Positive outer gradient tolerance (default `1e-6`).
#' @param compute_outer_hessian Logical; compute outer Hessian, `theta_cov`,
#'   `theta_se`, and `u_marginal_var`? Default `TRUE`.
#' @param fd_step Positive central finite-difference step for outer Hessian
#'   (default `1e-5`).
#' @returns Named list with `theta_hat`, `u_hat`, `joint_logp`, `log_det_h_uu`,
#'   `marginal_logp`, `grad_theta`, `outer_hessian`, `theta_cov`, `theta_se`,
#'   `u_conditional_var`, `u_marginal_var`, `outer_iterations`,
#'   `outer_converged`, `n_colors`, `nnz_h_uu_lower`, and `nnz_chol_l`.
#' @export
so_fit_marginal_laplace <- function(
  model,
  theta_indices = NULL,
  latent_indices = NULL,
  init_theta = NULL,
  init_u = NULL,
  inner_max_iter = 50L,
  inner_grad_tol = 1e-10,
  outer_max_iter = 200L,
  outer_grad_tol = 1e-6,
  compute_outer_hessian = TRUE,
  fd_step = 1e-5,
  max_lm_damping = 1e12
) {
  check_bayes_model(model)
  it <- if (is.null(init_theta)) NULL else ensure_real_vec(init_theta, "init_theta")
  iu <- if (is.null(init_u)) NULL else ensure_real_vec(init_u, "init_u")
  imi <- ensure_scalar_int(inner_max_iter, "inner_max_iter")
  igt <- ensure_scalar_real(inner_grad_tol, "inner_grad_tol")
  omi <- ensure_scalar_int(outer_max_iter, "outer_max_iter")
  ogt <- ensure_scalar_real(outer_grad_tol, "outer_grad_tol")
  coh <- ensure_scalar_bool(compute_outer_hessian, "compute_outer_hessian")
  fds <- ensure_scalar_real(fd_step, "fd_step")
  mld <- ensure_scalar_real(max_lm_damping, "max_lm_damping")

  if (inherits(model, "so_bayes_formula_model")) {
    return(model$.handle$fit_marginal_laplace(
      imi,
      igt,
      omi,
      ogt,
      coh,
      fds,
      mld,
      if (is.null(theta_indices)) NULL else ensure_int_vec(theta_indices, "theta_indices"),
      if (is.null(latent_indices)) NULL else ensure_int_vec(latent_indices, "latent_indices"),
      it,
      iu
    ))
  }
  if (is.null(theta_indices) || is.null(latent_indices)) {
    stop(
      "`theta_indices` and `latent_indices` are required when calling `so_fit_marginal_laplace()` on a `so_bayes_compiled_model` or `so_bayes_model`.",
      call. = FALSE
    )
  }
  model$.handle$fit_marginal_laplace(
    ensure_int_vec(theta_indices, "theta_indices"),
    ensure_int_vec(latent_indices, "latent_indices"),
    imi,
    igt,
    omi,
    ogt,
    coh,
    fds,
    mld,
    it,
    iu
  )
}

#' Evaluate Exact Pointwise Log-Likelihoods for a Compiled or Formula Model
#'
#' @param model A `so_bayes_formula_model` or `so_bayes_compiled_model`.
#' @param idata A `so_bayes_idata` object sampled from `model`.
#' @returns A 3D numeric array `[n_chains, n_draws, n_obs]`.
#' @export
so_eval_pointwise_log_lik <- function(model, idata) {
  if (!inherits(model, c("so_bayes_formula_model", "so_bayes_compiled_model"))) {
    stop(
      "`model` must be a `so_bayes_formula_model` or `so_bayes_compiled_model`.",
      call. = FALSE
    )
  }
  if (!inherits(idata, "so_bayes_idata")) {
    stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  model$.handle$eval_pointwise_log_lik(idata$.handle)
}

#' Sample Posterior Predictive Observations for a Compiled or Formula Model
#'
#' @param model A `so_bayes_formula_model` or `so_bayes_compiled_model`.
#' @param idata A `so_bayes_idata` object sampled from `model`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns For `so_bayes_formula_model`, a 3D numeric array
#'   `[n_chains, n_draws, n_obs]` directly compatible with [so_loo_pit()]. For
#'   `so_bayes_compiled_model`, a named list (`param_names`, `param_draws`,
#'   `obs_names`, `obs_draws`).
#' @export
so_sample_posterior_predictive <- function(model, idata, seed = 42L) {
  if (!inherits(model, c("so_bayes_formula_model", "so_bayes_compiled_model"))) {
    stop(
      "`model` must be a `so_bayes_formula_model` or `so_bayes_compiled_model`.",
      call. = FALSE
    )
  }
  if (!inherits(idata, "so_bayes_idata")) {
    stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  model$.handle$sample_posterior_predictive(idata$.handle, ensure_scalar_int(seed, "seed"))
}

#' Simulation-Based Calibration (SBC) from Precomputed Ranks (`so-bayes`)
#'
#' Evaluates Talts et al. (2018) rank uniformity diagnostics and Sailynoja,
#' Burkner & Vehtari (2022) exact simultaneous Binomial ECDF-difference
#' envelopes from a matrix `[n_sims, n_params]` (or length-`n_sims` vector) of
#' integer rank statistics in `0..max_rank`.
#'
#' @param ranks Integer (or exact integer-valued numeric) matrix
#'   `[n_sims, n_params]` or vector of length `n_sims`.
#' @param max_rank Positive integer maximum rank `L` (number of posterior draws
#'   per simulation).
#' @param param_names Optional character vector of parameter names.
#' @param alpha Simultaneous envelope significance level in `(0, 1)` (default `0.05`).
#' @param max_eval_bins Positive integer cap on interior ECDF evaluation grid
#'   points (default `64L`).
#' @returns Named list with `n_sims`, `max_rank`, `alpha`, `params` (named list
#'   of per-parameter diagnostics), `min_p_value`,
#'   `pass_simultaneous_envelope`, and `passed`.
#' @export
so_sbc_from_ranks <- function(
  ranks,
  max_rank,
  param_names = NULL,
  alpha = 0.05,
  max_eval_bins = 64L
) {
  if (is.object(ranks)) {
    stop(sprintf("`ranks` must be an unclassed integer/numeric matrix or vector (got S3 class %s).", paste(class(ranks), collapse = "/")), call. = FALSE)
  }
  ranks_mat <- if (is.matrix(ranks)) {
    if (is.logical(ranks) || !is.numeric(ranks)) {
      stop("`ranks` must be an integer or numeric matrix.", call. = FALSE)
    }
    ranks
  } else if (is.numeric(ranks) && !is.logical(ranks) && is.null(dim(ranks))) {
    matrix(ranks, ncol = 1L)
  } else {
    stop("`ranks` must be a 2D integer/numeric matrix or 1D vector.", call. = FALSE)
  }
  rs_bayes_sbc_from_ranks(
    ranks_mat,
    ensure_scalar_int(max_rank, "max_rank"),
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_int(max_eval_bins, "max_eval_bins"),
    as_opt_chr_vec(param_names, "param_names")
  )
}

#' Simulation-Based Calibration (SBC) from Prior and Posterior Draws (`so-bayes`)
#'
#' Computes deterministic tie-broken SBC ranks and exact simultaneous Binomial
#' ECDF-difference uniformity tests from `prior_draws` (`[n_sims, n_params]` or
#' length-`n_sims` vector) and `posterior_draws` (`[n_sims, n_post_draws, n_params]`
#' or `[n_sims, n_post_draws]` matrix for 1 parameter).
#'
#' @param prior_draws Numeric matrix `[n_sims, n_params]` or vector of length `n_sims`.
#' @param posterior_draws 3D numeric array `[n_sims, n_post_draws, n_params]`
#'   or 2D numeric matrix `[n_sims, n_post_draws]` for a single parameter.
#' @param param_names Optional character vector of parameter names.
#' @param n_post_draws Optional positive integer target draw count `L` to thin to.
#' @param alpha Simultaneous envelope significance level in `(0, 1)` (default `0.05`).
#' @param max_eval_bins Positive integer cap on interior ECDF grid points (default `64L`).
#' @param seed Deterministic RNG seed for discrete tie-breaking (default `42L`).
#' @returns Named list with `n_sims`, `max_rank`, `alpha`, `params`,
#'   `min_p_value`, `pass_simultaneous_envelope`, and `passed`.
#' @export
so_sbc_from_draws <- function(
  prior_draws,
  posterior_draws,
  param_names = NULL,
  n_post_draws = NULL,
  alpha = 0.05,
  max_eval_bins = 64L,
  seed = 42L
) {
  prior_mat <- if (is.matrix(prior_draws)) {
    ensure_real_matrix(prior_draws, "prior_draws")
  } else if (is.numeric(prior_draws) && !is.logical(prior_draws) && is.null(dim(prior_draws))) {
    matrix(ensure_real_vec(prior_draws, "prior_draws"), ncol = 1L)
  } else {
    stop("`prior_draws` must be a 2D numeric matrix or 1D numeric vector.", call. = FALSE)
  }
  post_arr <- if (is.array(posterior_draws) && length(dim(posterior_draws)) == 3L) {
    ensure_real_array3(posterior_draws, "posterior_draws")
  } else if (is.matrix(posterior_draws)) {
    m <- ensure_real_matrix(posterior_draws, "posterior_draws")
    array(m, dim = c(nrow(m), ncol(m), 1L))
  } else {
    stop("`posterior_draws` must be a 3D numeric array or 2D numeric matrix.", call. = FALSE)
  }
  rs_bayes_sbc_from_draws(
    prior_mat,
    post_arr,
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_int(max_eval_bins, "max_eval_bins"),
    ensure_scalar_int(seed, "seed"),
    as_opt_chr_vec(param_names, "param_names"),
    as_opt_int(n_post_draws, "n_post_draws")
  )
}

#' Run Simulation-Based Calibration via a Generator/Sampler Callback (`so-bayes`)
#'
#' Invokes `simulate_fn(sim_idx)` for `sim_idx = 1..n_sims`, collecting prior
#' truth `theta` and posterior draws `posterior_draws` (allowing variable draw
#' counts across replicates), and delegates rank computation and simultaneous
#' ECDF uniformity testing to `so-bayes::sbc_check`.
#'
#' @param simulate_fn Function accepting 1-based `sim_idx` and returning a named
#'   list `list(theta = <numeric vector length P>, posterior_draws = <numeric matrix L x P or vector length L>)`.
#' @param n_sims Positive integer number of SBC simulation replicates.
#' @param param_names Optional character vector of parameter names.
#' @param n_post_draws Optional positive integer target draw count `L` to thin to.
#' @param alpha Simultaneous envelope significance level in `(0, 1)` (default `0.05`).
#' @param max_eval_bins Positive integer cap on interior ECDF grid points (default `64L`).
#' @param seed Deterministic RNG seed for tie-breaking (default `42L`).
#' @returns Named list with `n_sims`, `max_rank`, `alpha`, `params`,
#'   `min_p_value`, `pass_simultaneous_envelope`, and `passed`.
#' @export
so_sbc_check <- function(
  simulate_fn,
  n_sims,
  param_names = NULL,
  n_post_draws = NULL,
  alpha = 0.05,
  max_eval_bins = 64L,
  seed = 42L
) {
  if (!is.function(simulate_fn)) {
    stop("`simulate_fn` must be a function returning `list(theta = ..., posterior_draws = ...)`.", call. = FALSE)
  }
  ns <- ensure_scalar_int(n_sims, "n_sims")
  if (ns < 1L) {
    stop("`n_sims` must be >= 1.", call. = FALSE)
  }
  prior_list <- vector("list", ns)
  post_list <- vector("list", ns)
  for (s in seq_len(ns)) {
    res <- simulate_fn(s)
    if (!is.list(res) || is.null(res$theta) || is.null(res$posterior_draws)) {
      stop(
        sprintf("`simulate_fn(%d)` must return a list with `theta` and `posterior_draws`.", s),
        call. = FALSE
      )
    }
    prior_list[[s]] <- ensure_real_vec(res$theta, sprintf("sim[%d]$theta", s))
    pd <- res$posterior_draws
    post_list[[s]] <- if (is.matrix(pd)) {
      ensure_real_matrix(pd, sprintf("sim[%d]$posterior_draws", s))
    } else if (is.numeric(pd) && !is.logical(pd) && is.null(dim(pd))) {
      matrix(ensure_real_vec(pd, sprintf("sim[%d]$posterior_draws", s)), ncol = 1L)
    } else {
      stop(
        sprintf("`sim[%d]$posterior_draws` must be a numeric matrix or vector.", s),
        call. = FALSE
      )
    }
  }
  rs_bayes_sbc_check(
    prior_list,
    post_list,
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_int(max_eval_bins, "max_eval_bins"),
    ensure_scalar_int(seed, "seed"),
    as_opt_chr_vec(param_names, "param_names"),
    as_opt_int(n_post_draws, "n_post_draws")
  )
}

#' PSIS-LOO Probability Integral Transform Diagnostics (`so-bayes`)
#'
#' Computes Gabry et al. (2019) PSIS-LOO importance-weighted PIT values (with
#' optional Czado-Gneiting-Held 2009 randomized discrete tie-breaking) and
#' exact simultaneous Binomial ECDF-difference uniformity diagnostics.
#'
#' @param y Numeric vector of observed outcomes (length `n_obs`).
#' @param y_rep 3D numeric array `[n_chains, n_draws, n_obs]` of posterior
#'   predictive draws.
#' @param log_lik 3D numeric array `[n_chains, n_draws, n_obs]` of pointwise
#'   log-likelihoods.
#' @param discrete Logical; use randomized discrete PIT? Default `FALSE`.
#' @param alpha Simultaneous envelope significance level in `(0, 1)` (default `0.05`).
#' @param max_eval_bins Positive integer cap on interior ECDF grid points (default `64L`).
#' @param seed Deterministic RNG seed for discrete randomization (default `42L`).
#' @returns Named list with `u_values`, `pareto_k`, `n_high_pareto_k`, `grid`,
#'   `ecdf_diff`, `envelope_lower`, `envelope_upper`, `gamma`, `gamma_obs`,
#'   `ecdf_p_value`, `pass_simultaneous_envelope`, `ks_stat`, and `ks_p_value`.
#' @export
so_loo_pit <- function(
  y,
  y_rep,
  log_lik,
  discrete = FALSE,
  alpha = 0.05,
  max_eval_bins = 64L,
  seed = 42L
) {
  rs_bayes_loo_pit(
    ensure_real_vec(y, "y"),
    ensure_real_array3(y_rep, "y_rep"),
    ensure_real_array3(log_lik, "log_lik"),
    ensure_scalar_bool(discrete, "discrete"),
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_int(max_eval_bins, "max_eval_bins"),
    ensure_scalar_int(seed, "seed")
  )
}

#' Continuous-Outcome PSIS-LOO PIT Diagnostics (`so-bayes`)
#'
#' @inheritParams so_loo_pit
#' @returns Named list of LOO-PIT values and simultaneous ECDF uniformity diagnostics.
#' @export
so_loo_pit_continuous <- function(y, y_rep, log_lik, alpha = 0.05) {
  rs_bayes_loo_pit_continuous(
    ensure_real_vec(y, "y"),
    ensure_real_array3(y_rep, "y_rep"),
    ensure_real_array3(log_lik, "log_lik"),
    ensure_scalar_real(alpha, "alpha")
  )
}

#' Randomized Discrete-Outcome PSIS-LOO PIT Diagnostics (`so-bayes`)
#'
#' @inheritParams so_loo_pit
#' @returns Named list of randomized discrete LOO-PIT values and uniformity diagnostics.
#' @export
so_loo_pit_discrete <- function(y, y_rep, log_lik, seed = 42L, alpha = 0.05) {
  rs_bayes_loo_pit_discrete(
    ensure_real_vec(y, "y"),
    ensure_real_array3(y_rep, "y_rep"),
    ensure_real_array3(log_lik, "log_lik"),
    ensure_scalar_int(seed, "seed"),
    ensure_scalar_real(alpha, "alpha")
  )
}

#' Exact Analytical-CDF Randomized Discrete PSIS-LOO PIT Diagnostics (`so-bayes`)
#'
#' @param cdf_lower 3D numeric array `[n_chains, n_draws, n_obs]` of `F(y_i - 1 | theta)`.
#' @param cdf_upper 3D numeric array `[n_chains, n_draws, n_obs]` of `F(y_i | theta)`.
#' @param log_lik 3D numeric array `[n_chains, n_draws, n_obs]` of pointwise log-likelihoods.
#' @param seed Deterministic RNG seed for randomization (default `42L`).
#' @param alpha Simultaneous envelope significance level in `(0, 1)` (default `0.05`).
#' @returns Named list of randomized discrete LOO-PIT values and uniformity diagnostics.
#' @export
so_loo_pit_discrete_cdf <- function(cdf_lower, cdf_upper, log_lik, seed = 42L, alpha = 0.05) {
  rs_bayes_loo_pit_discrete_cdf(
    ensure_real_array3(cdf_lower, "cdf_lower"),
    ensure_real_array3(cdf_upper, "cdf_upper"),
    ensure_real_array3(log_lik, "log_lik"),
    ensure_scalar_int(seed, "seed"),
    ensure_scalar_real(alpha, "alpha")
  )
}

bayes_parse_bh_reference_moments <- function(reference, param_names = NULL) {
  filter_names <- as_opt_chr_vec(param_names, "param_names")

  if (is.data.frame(reference)) {
    req <- c("name", "mean", "sd")
    if (!all(req %in% names(reference))) {
      stop("`reference` data.frame must contain columns `name`, `mean`, and `sd`.", call. = FALSE)
    }
    if (nrow(reference) < 1L) {
      stop("`reference` data.frame must have at least one row.", call. = FALSE)
    }
    if (!is.character(reference$name) || anyNA(reference$name) || any(!nzchar(reference$name))) {
      stop("`reference$name` must be a character vector without NA or empty strings.", call. = FALSE)
    }
    if (anyDuplicated(reference$name) > 0L) {
      stop("`reference` contains duplicate parameter names.", call. = FALSE)
    }
    out_names <- reference$name
    out_means <- ensure_real_vec(reference$mean, "reference$mean")
    out_sds <- ensure_real_vec(reference$sd, "reference$sd")
    n <- length(out_names)
    out_m_mcse <- if ("mean_mcse" %in% names(reference)) {
      ensure_real_vec(reference$mean_mcse, "reference$mean_mcse")
    } else {
      numeric(n)
    }
    out_m2_mcse <- if ("second_moment_mcse" %in% names(reference)) {
      ensure_real_vec(reference$second_moment_mcse, "reference$second_moment_mcse")
    } else {
      numeric(n)
    }
  } else {
    if (is.object(reference)) {
      stop(
        sprintf(
          "`reference` must be a `so_bayes_idata`, a `data.frame`, or a plain unclassed list of reference moments (got S3 class %s).",
          paste(class(reference), collapse = "/")
        ),
        call. = FALSE
      )
    }
    if (!is.list(reference) || length(reference) == 0L) {
      stop(
        "`reference` must be a `so_bayes_idata`, a `data.frame(name, mean, sd, ...)`, or a non-empty list of reference moments.",
        call. = FALSE
      )
    }

    rnames <- names(reference)
    is_named_map <- !is.null(rnames)
    if (is_named_map) {
      if (anyNA(rnames) || any(!nzchar(rnames))) {
        stop(
          "`reference` list has missing (NA) or empty element names; pass either a fully-named list or an unnamed list of record lists.",
          call. = FALSE
        )
      }
      if (anyDuplicated(rnames) > 0L) {
        stop("`reference` contains duplicate parameter names.", call. = FALSE)
      }
    }

    out_names <- character(length(reference))
    out_means <- numeric(length(reference))
    out_sds <- numeric(length(reference))
    out_m_mcse <- numeric(length(reference))
    out_m2_mcse <- numeric(length(reference))

    for (i in seq_along(reference)) {
      elem <- reference[[i]]
      if (is_named_map) {
        nm <- rnames[i]
        if (is.list(elem)) {
          allowed <- c("mean", "sd", "mean_mcse", "second_moment_mcse")
          enms <- names(elem)
          if (is.null(enms) || !all(c("mean", "sd") %in% enms) || any(!(enms %in% allowed))) {
            stop(
              sprintf("reference entry `%s` must contain `mean`, `sd`, and optional `mean_mcse`/`second_moment_mcse`.", nm),
              call. = FALSE
            )
          }
          m <- ensure_scalar_real(elem$mean, sprintf("reference$%s$mean", nm))
          s <- ensure_scalar_real(elem$sd, sprintf("reference$%s$sd", nm))
          mm <- if (is.null(elem$mean_mcse)) 0.0 else ensure_scalar_real(elem$mean_mcse, sprintf("reference$%s$mean_mcse", nm))
          m2 <- if (is.null(elem$second_moment_mcse)) 0.0 else ensure_scalar_real(elem$second_moment_mcse, sprintf("reference$%s$second_moment_mcse", nm))
        } else {
          v <- ensure_real_vec(elem, sprintf("reference$%s", nm))
          if (length(v) != 2L) {
            stop(sprintf("reference entry `%s` must be length-2 numeric `c(mean, sd)` or a named list.", nm), call. = FALSE)
          }
          m <- ensure_scalar_real(v[1L], sprintf("reference$%s[1]", nm))
          s <- ensure_scalar_real(v[2L], sprintf("reference$%s[2]", nm))
          mm <- 0.0
          m2 <- 0.0
        }
      } else {
        if (!is.list(elem)) {
          stop(sprintf("reference[[%d]] must be a list with `name`, `mean`, and `sd`.", i), call. = FALSE)
        }
        allowed <- c("name", "mean", "sd", "mean_mcse", "second_moment_mcse")
        enms <- names(elem)
        if (is.null(enms) || !all(c("name", "mean", "sd") %in% enms) || any(!(enms %in% allowed))) {
          stop(
            sprintf("reference[[%d]] must contain `name`, `mean`, `sd`, and optional `mean_mcse`/`second_moment_mcse`.", i),
            call. = FALSE
          )
        }
        nm <- ensure_scalar_chr(elem$name, sprintf("reference[[%d]]$name", i))
        if (!nzchar(nm)) {
          stop(sprintf("reference[[%d]]$name must not be empty.", i), call. = FALSE)
        }
        m <- ensure_scalar_real(elem$mean, sprintf("reference[[%d]]$mean", i))
        s <- ensure_scalar_real(elem$sd, sprintf("reference[[%d]]$sd", i))
        mm <- if (is.null(elem$mean_mcse)) 0.0 else ensure_scalar_real(elem$mean_mcse, sprintf("reference[[%d]]$mean_mcse", i))
        m2 <- if (is.null(elem$second_moment_mcse)) 0.0 else ensure_scalar_real(elem$second_moment_mcse, sprintf("reference[[%d]]$second_moment_mcse", i))
      }
      out_names[i] <- nm
      out_means[i] <- m
      out_sds[i] <- s
      out_m_mcse[i] <- mm
      out_m2_mcse[i] <- m2
    }
    if (anyDuplicated(out_names) > 0L) {
      stop("`reference` contains duplicate parameter names.", call. = FALSE)
    }
  }

  if (!is.null(filter_names)) {
    idx <- match(filter_names, out_names)
    if (anyNA(idx)) {
      missing_nms <- filter_names[is.na(idx)]
      stop(
        sprintf(
          "`param_names` contains parameter(s) not found in `reference`: %s.",
          paste(missing_nms, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    out_names <- out_names[idx]
    out_means <- out_means[idx]
    out_sds <- out_sds[idx]
    out_m_mcse <- out_m_mcse[idx]
    out_m2_mcse <- out_m2_mcse[idx]
  }

  list(
    names = out_names,
    means = out_means,
    sds = out_sds,
    mean_mcse = out_m_mcse,
    second_moment_mcse = out_m2_mcse
  )
}

#' ESS-Adjusted Benjamini-Hochberg Bayesian Calibration Test (`so-bayes`)
#'
#' Runs the `posteriordb`-style ESS-adjusted Benjamini-Hochberg calibration test
#' comparing candidate `idata` against either analytical reference moments
#' (a `data.frame(name, mean, sd, ...)` or named list `list(a = c(mean, sd), ...)`)
#' or a reference `so_bayes_idata` handle, enforcing mandatory anti-inflation
#' `max_r_hat` and `min_ess` floors (`so-bayes::ess_adjusted_bh_test` /
#' `ess_adjusted_bh_test_from_draws`).
#'
#' @param idata Candidate `so_bayes_idata` object.
#' @param reference Either a reference `so_bayes_idata` object, a `data.frame`
#'   with columns `name`, `mean`, `sd` (and optional `mean_mcse`,
#'   `second_moment_mcse`), a named list mapping parameter names to `c(mean, sd)`
#'   or `list(mean = ..., sd = ...)`, or a list of `list(name = ..., mean = ..., sd = ...)`.
#' @param q Benjamini-Hochberg false discovery rate threshold in `(0, 1)` (default `0.001`).
#' @param max_r_hat Maximum acceptable split rank-normalized R-hat (default `1.05`).
#' @param min_ess Minimum acceptable bulk ESS per parameter (default `100.0`).
#' @param param_names Optional character vector restricting the tested parameters.
#' @returns Named list with `q`, `params` (`data.frame`), `z_scores`,
#'   `p_values`, `bh_adjusted_p_values`, `bh_rejected`, `max_r_hat`,
#'   `min_ess_bulk`, `r_hat_passed`, `ess_passed`, `bh_passed`, `passed`, and
#'   `failures`.
#' @export
so_ess_adjusted_bh_test <- function(
  idata,
  reference,
  q = 0.001,
  max_r_hat = 1.05,
  min_ess = 100.0,
  param_names = NULL
) {
  if (!inherits(idata, "so_bayes_idata")) {
    stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  qv <- ensure_scalar_real(q, "q")
  mr <- ensure_scalar_real(max_r_hat, "max_r_hat")
  me <- ensure_scalar_real(min_ess, "min_ess")
  pnames <- as_opt_chr_vec(param_names, "param_names")
  if (!is.null(pnames)) {
    if (length(pnames) == 0L || any(!nzchar(pnames))) {
      stop("`param_names` must be a non-empty character vector without empty strings.", call. = FALSE)
    }
    if (anyDuplicated(pnames) > 0L) {
      stop("`param_names` must not contain duplicate parameter names.", call. = FALSE)
    }
  }

  raw <- if (inherits(reference, "so_bayes_idata")) {
    rs_bayes_ess_adjusted_bh_test_draws(
      idata$.handle,
      reference$.handle,
      qv,
      mr,
      me,
      pnames
    )
  } else {
    parsed <- bayes_parse_bh_reference_moments(reference, pnames)
    rs_bayes_ess_adjusted_bh_test_moments(
      idata$.handle,
      parsed$names,
      parsed$means,
      parsed$sds,
      parsed$mean_mcse,
      parsed$second_moment_mcse,
      qv,
      mr,
      me
    )
  }
  raw$params <- as.data.frame(raw$params, stringsAsFactors = FALSE)
  raw
}
