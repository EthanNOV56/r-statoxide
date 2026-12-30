# Layer 1 API: Continuous, Discrete, Multivariate Distributions & Bijectors (`so-dist`)

#' Evaluate Any Continuous Probability Distribution via StatOxide
#'
#' Evaluates density, log-density, CDF, survival, log-CDF, log-survival,
#' quantiles (`ppf`), inverse survival (`isf`), analytical moments, entropy, and
#' support across all 33 continuous distribution families in `so-dist`.
#'
#' Supported names include `"normal"`, `"lognormal"`, `"half_normal"`,
#' `"truncated_normal"`, `"student_t"`, `"noncentral_t"`, `"cauchy"`,
#' `"laplace"`, `"logistic"`, `"uniform"`, `"exponential"`, `"gamma"`,
#' `"invgamma"`, `"chi2"`, `"noncentral_chi2"`, `"f"`, `"noncentral_f"`,
#' `"beta"`, `"beta_prime"`, `"skewnorm"`, `"hansen_skew_t"`, `"ged"`,
#' `"weibull"`, `"loglogistic"`, `"invgauss"`, `"gompertz"`,
#' `"generalized_gamma"`, `"rayleigh"`, `"gumbel"`, `"gev"`, `"gpd"`,
#' `"pareto"`, and `"vonmises"`.
#'
#' @param name Character distribution family name.
#' @param params Named list of distribution parameters.
#' @param x Numeric vector of evaluation points (default `numeric(0)`).
#' @param probs Optional numeric vector of probabilities in `[0, 1]` for `ppf`
#'   and `isf`.
#' @returns A named list with `pdf`, `log_pdf`, `cdf`, `sf`, `log_cdf`,
#'   `log_sf`, `ppf`, `isf`, `mean`, `variance`, `skewness`, `excess_kurtosis`,
#'   `entropy`, and `support`.
#' @export
so_eval_continuous <- function(name, params = list(), x = numeric(0), probs = NULL) {
  if (!is.list(params)) {
    stop("`params` must be a named list.", call. = FALSE)
  }
  rs_dist_eval_continuous(
    as.character(name)[1L],
    params,
    ensure_real_vec(x, "x"),
    if (is.null(probs)) NULL else ensure_real_vec(probs, "probs")
  )
}

#' Draw Deterministic Samples from Any Continuous Distribution via StatOxide
#'
#' Draws `n` independent variates using StatOxide's deterministic ChaCha8 RNG
#' (`SoRng`) for any continuous distribution supported by [so_eval_continuous()].
#'
#' @param name Character distribution family name.
#' @param params Named list of distribution parameters.
#' @param n Non-negative integer number of draws (default `1L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns Numeric vector of length `n`.
#' @export
so_sample_continuous <- function(name, params = list(), n = 1L, seed = 42L) {
  if (!is.list(params)) {
    stop("`params` must be a named list.", call. = FALSE)
  }
  rs_dist_sample_continuous(
    as.character(name)[1L],
    params,
    as.integer(n)[1L],
    as.integer(seed)[1L]
  )
}

#' Evaluate Any Discrete Probability Distribution via StatOxide
#'
#' Evaluates PMF, log-PMF, CDF, survival, quantiles (`ppf`), inverse survival
#' (`isf`), analytical moments, entropy, and support across all 14 discrete
#' distribution families in `so-dist`.
#'
#' Supported names include `"bernoulli"`, `"binomial"`, `"betabinom"`,
#' `"poisson"`, `"negbin"`, `"zip"`, `"zinb"`, `"geometric"`, `"hypergeom"`,
#' `"discrete_uniform"`, `"categorical"`, `"skellam"`, `"zipf"`, and `"cmp"`.
#'
#' @param name Character distribution family name.
#' @param params Named list of distribution parameters.
#' @param k Numeric or integer vector of integer evaluation points.
#' @param probs Optional numeric vector of probabilities in `[0, 1]` for `ppf`
#'   and `isf`.
#' @returns A named list with `pmf`, `log_pmf`, `cdf`, `sf`, `ppf`, `isf`,
#'   `mean`, `variance`, `entropy`, and `support`.
#' @export
so_eval_discrete <- function(name, params = list(), k = numeric(0), probs = NULL) {
  if (!is.list(params)) {
    stop("`params` must be a named list.", call. = FALSE)
  }
  rs_dist_eval_discrete(
    as.character(name)[1L],
    params,
    ensure_real_vec(k, "k"),
    if (is.null(probs)) NULL else ensure_real_vec(probs, "probs")
  )
}

#' Draw Deterministic Samples from Any Discrete Distribution via StatOxide
#'
#' Draws `n` independent integer variates (returned as numeric) using
#' StatOxide's deterministic RNG for any discrete distribution supported by
#' [so_eval_discrete()].
#'
#' @param name Character distribution family name.
#' @param params Named list of distribution parameters.
#' @param n Non-negative integer number of draws (default `1L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns Numeric vector of length `n` containing integer variates.
#' @export
so_sample_discrete <- function(name, params = list(), n = 1L, seed = 42L) {
  if (!is.list(params)) {
    stop("`params` must be a named list.", call. = FALSE)
  }
  rs_dist_sample_discrete(
    as.character(name)[1L],
    params,
    as.integer(n)[1L],
    as.integer(seed)[1L]
  )
}

#' Evaluate Multivariate and Matrix-Variate Distributions via StatOxide
#'
#' Evaluates log-density, density, mean, covariance, and entropy for
#' `"mvn"`, `"mvt"`, `"dirichlet"`, `"multinomial"`, `"wishart"`,
#' `"invwishart"`, `"lkj_corr"`, `"lkj_cholesky"`, and `"matrix_normal"`.
#'
#' @param name Character distribution family name.
#' @param params Named list of distribution parameters.
#' @param x Numeric vector or matrix of evaluation point(s).
#' @returns A named list with `log_pdf`, `pdf`, `mean`, `cov`, and `entropy`.
#' @export
so_eval_multivariate <- function(name, params = list(), x) {
  if (!is.list(params)) {
    stop("`params` must be a named list.", call. = FALSE)
  }
  x_in <- if (is.matrix(x)) ensure_real_matrix(x, "x") else ensure_real_vec(x, "x")
  rs_dist_eval_multivariate(as.character(name)[1L], params, x_in)
}

#' Draw Deterministic Samples from Multivariate or Matrix-Variate Distributions
#'
#' Draws `n` realizations using StatOxide's deterministic RNG for `"mvn"`,
#' `"mvt"`, `"dirichlet"`, `"multinomial"`, `"wishart"`, `"invwishart"`,
#' `"lkj_corr"`, `"lkj_cholesky"`, or `"matrix_normal"`.
#'
#' @param name Character distribution family name.
#' @param params Named list of distribution parameters.
#' @param n Non-negative integer number of draws (default `1L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An `n x d` numeric matrix for vector distributions or a
#'   `nrows x ncols x n` numeric 3D array for matrix-variate distributions.
#' @export
so_sample_multivariate <- function(name, params = list(), n = 1L, seed = 42L) {
  if (!is.list(params)) {
    stop("`params` must be a named list.", call. = FALSE)
  }
  rs_dist_sample_multivariate(
    as.character(name)[1L],
    params,
    as.integer(n)[1L],
    as.integer(seed)[1L]
  )
}

#' Forward Parameter Bijector Transform with Exact Log-Determinant Jacobian
#'
#' Maps unconstrained Euclidean parameters `z` to a constrained parameter
#' manifold via `so-dist::Bijector` (`"identity"`, `"exp"`, `"lower_bound"`,
#' `"upper_bound"`, `"interval"`, `"simplex"`, `"ordered"`, `"cholesky_corr"`,
#' or `"lower_cholesky_pos_diag"`).
#'
#' @param kind Character bijector name.
#' @param z Numeric vector of unconstrained coordinates.
#' @param low Optional finite lower bound (for `"lower_bound"` or `"interval"`).
#' @param high Optional finite upper bound (for `"upper_bound"` or `"interval"`).
#' @param dim Optional positive integer matrix dimension (for `"cholesky_corr"`
#'   or `"lower_cholesky_pos_diag"`).
#' @returns A named list with `constrained` (numeric vector) and
#'   `log_det_jacobian` (numeric scalar).
#' @export
so_bijector_forward <- function(kind, z, low = NULL, high = NULL, dim = NULL) {
  rs_dist_bijector_forward(
    as.character(kind)[1L],
    ensure_real_vec(z, "z"),
    if (is.null(low)) NULL else as.double(low)[1L],
    if (is.null(high)) NULL else as.double(high)[1L],
    as_opt_int(dim, "dim")
  )
}

#' Inverse Parameter Bijector Transform to Unconstrained Space
#'
#' Maps constrained parameters `x` back to unconstrained Euclidean space via
#' `so-dist::Bijector`.
#'
#' @param kind Character bijector name (see [so_bijector_forward()]).
#' @param x Numeric vector of constrained coordinates.
#' @param low Optional finite lower bound.
#' @param high Optional finite upper bound.
#' @param dim Optional positive integer matrix dimension.
#' @returns Numeric vector of unconstrained coordinates.
#' @export
so_bijector_inverse <- function(kind, x, low = NULL, high = NULL, dim = NULL) {
  rs_dist_bijector_inverse(
    as.character(kind)[1L],
    ensure_real_vec(x, "x"),
    if (is.null(low)) NULL else as.double(low)[1L],
    if (is.null(high)) NULL else as.double(high)[1L],
    as_opt_int(dim, "dim")
  )
}

#' Exact Log Normalizing Constant of the LKJ Correlation Prior
#'
#' Computes the exact log normalizing constant of the `dim`-dimensional
#' LKJ(`eta`) correlation matrix distribution.
#'
#' @param dim Integer matrix dimension (`dim >= 2L`).
#' @param eta Positive concentration parameter (`eta > 0`).
#' @returns Numeric scalar log normalizing constant.
#' @export
so_lkj_log_normalizer <- function(dim, eta) {
  rs_dist_lkj_log_normalizer(as.integer(dim)[1L], as.double(eta)[1L])
}

#' Evaluate a Tail-Accurate Truncated Continuous Distribution (`so-dist`)
#'
#' Evaluates density, log-density, CDF, survival, log-CDF, log-survival,
#' quantiles (`ppf`), inverse survival (`isf`), moments, entropy, support, and
#' `log_normalizer` for any continuous distribution restricted to `[lo, hi]`.
#'
#' @param base_name Character base continuous distribution family name.
#' @param base_params Named list of parameters for the base distribution.
#' @param lo Lower truncation bound (finite or `-Inf`, default `-Inf`).
#' @param hi Upper truncation bound (finite or `Inf`, default `Inf`).
#' @param x Numeric vector of evaluation points (default `numeric(0)`).
#' @param probs Optional numeric vector of probabilities in `[0, 1]`.
#' @returns A named list with continuous evaluation fields plus `log_normalizer`.
#' @export
so_eval_truncated <- function(
  base_name,
  base_params = list(),
  lo = -Inf,
  hi = Inf,
  x = numeric(0),
  probs = NULL
) {
  if (!is.list(base_params)) {
    stop("`base_params` must be a named list.", call. = FALSE)
  }
  rs_dist_eval_truncated(
    ensure_scalar_chr(base_name, "base_name"),
    base_params,
    as.double(lo)[1L],
    as.double(hi)[1L],
    ensure_real_vec(x, "x"),
    if (is.null(probs)) NULL else ensure_real_vec(probs, "probs")
  )
}

#' Draw Deterministic Samples from a Truncated Continuous Distribution (`so-dist`)
#'
#' @param base_name Character base continuous distribution family name.
#' @param base_params Named list of parameters for the base distribution.
#' @param lo Lower truncation bound (finite or `-Inf`, default `-Inf`).
#' @param hi Upper truncation bound (finite or `Inf`, default `Inf`).
#' @param n Non-negative integer number of draws (default `1L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns Numeric vector of length `n`.
#' @export
so_sample_truncated <- function(
  base_name,
  base_params = list(),
  lo = -Inf,
  hi = Inf,
  n = 1L,
  seed = 42L
) {
  if (!is.list(base_params)) {
    stop("`base_params` must be a named list.", call. = FALSE)
  }
  rs_dist_sample_truncated(
    ensure_scalar_chr(base_name, "base_name"),
    base_params,
    as.double(lo)[1L],
    as.double(hi)[1L],
    ensure_scalar_int(n, "n"),
    ensure_scalar_int(seed, "seed")
  )
}

#' Evaluate a Tobit / Interval-Censored Continuous Distribution (`so-dist`)
#'
#' Evaluates the mixed Radon-Nikodym density (with boundary atoms at active
#' finite censoring thresholds `lo`/`hi`), CDF, survival, quantiles, moments,
#' entropy, and support via `so_dist::Censored`.
#'
#' @param base_name Character base continuous distribution family name.
#' @param base_params Named list of parameters for the base distribution.
#' @param x Numeric vector of evaluation points (default `numeric(0)`).
#' @param lo Optional finite left censoring threshold (`NULL` = uncensored below).
#' @param hi Optional finite right censoring threshold (`NULL` = uncensored above).
#' @param probs Optional numeric vector of probabilities in `[0, 1]`.
#' @returns A named list with continuous evaluation fields.
#' @export
so_eval_censored <- function(
  base_name,
  base_params = list(),
  x = numeric(0),
  lo = NULL,
  hi = NULL,
  probs = NULL
) {
  if (!is.list(base_params)) {
    stop("`base_params` must be a named list.", call. = FALSE)
  }
  rs_dist_eval_censored(
    ensure_scalar_chr(base_name, "base_name"),
    base_params,
    ensure_real_vec(x, "x"),
    as_opt_real(lo, "lo"),
    as_opt_real(hi, "hi"),
    if (is.null(probs)) NULL else ensure_real_vec(probs, "probs")
  )
}

#' Draw Deterministic Samples from a Censored Continuous Distribution (`so-dist`)
#'
#' @param base_name Character base continuous distribution family name.
#' @param base_params Named list of parameters for the base distribution.
#' @param n Non-negative integer number of draws (default `1L`).
#' @param lo Optional finite left censoring threshold.
#' @param hi Optional finite right censoring threshold.
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns Numeric vector of length `n`.
#' @export
so_sample_censored <- function(
  base_name,
  base_params = list(),
  n = 1L,
  lo = NULL,
  hi = NULL,
  seed = 42L
) {
  if (!is.list(base_params)) {
    stop("`base_params` must be a named list.", call. = FALSE)
  }
  rs_dist_sample_censored(
    ensure_scalar_chr(base_name, "base_name"),
    base_params,
    ensure_scalar_int(n, "n"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real(lo, "lo"),
    as_opt_real(hi, "hi")
  )
}

#' Evaluate a Finite Convex Mixture of Continuous Distributions (`so-dist`)
#'
#' Evaluates density, log-density, CDF, survival, quantiles, exact analytical
#' mixture moments, entropy, and support via `so_dist::Mixture`.
#'
#' @param components Non-empty list of component specifications, each either
#'   `list(name = "<family>", params = list(...))` or `list("<family>", list(...))`.
#' @param weights Strictly positive numeric mixture weights summing to `1`.
#' @param x Numeric vector of evaluation points (default `numeric(0)`).
#' @param probs Optional numeric vector of probabilities in `[0, 1]`.
#' @returns A named list with continuous evaluation fields.
#' @export
so_eval_mixture <- function(components, weights, x = numeric(0), probs = NULL) {
  if (!is.list(components) || length(components) == 0L) {
    stop("`components` must be a non-empty list of distribution specs.", call. = FALSE)
  }
  rs_dist_eval_mixture(
    components,
    ensure_real_vec(weights, "weights"),
    ensure_real_vec(x, "x"),
    if (is.null(probs)) NULL else ensure_real_vec(probs, "probs")
  )
}

#' Draw Deterministic Ancestral Samples from a Finite Mixture (`so-dist`)
#'
#' @param components Non-empty list of component specifications (see [so_eval_mixture()]).
#' @param weights Strictly positive numeric mixture weights summing to `1`.
#' @param n Non-negative integer number of draws (default `1L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns Numeric vector of length `n`.
#' @export
so_sample_mixture <- function(components, weights, n = 1L, seed = 42L) {
  if (!is.list(components) || length(components) == 0L) {
    stop("`components` must be a non-empty list of distribution specs.", call. = FALSE)
  }
  rs_dist_sample_mixture(
    components,
    ensure_real_vec(weights, "weights"),
    ensure_scalar_int(n, "n"),
    ensure_scalar_int(seed, "seed")
  )
}
