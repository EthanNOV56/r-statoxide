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
      sample_prior_predictive = function(n_draws = 500L, seed = 42L) {
        handle$sample_prior_predictive(as.integer(n_draws)[1L], as.integer(seed)[1L])
      },
      sample_posterior_predictive = function(idata, seed = 42L) {
        if (!inherits(idata, "so_bayes_idata")) {
          stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
        }
        handle$sample_posterior_predictive(idata$.handle, as.integer(seed)[1L])
      }
    ),
    class = "so_bayes_compiled_model"
  )
}

check_bayes_model <- function(model) {
  if (!inherits(model, c("so_bayes_model", "so_bayes_compiled_model"))) {
    stop(
      "`model` must be created with `so_bayes_model()`, `$compile()`, or `so_hierarchical_normal_model()`.",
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
  so_bayes_summary(object, hdi_prob = hdi_prob)
}
