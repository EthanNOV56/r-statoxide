# Internal helpers for `R/reg.R`

as_opt_real <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite numeric scalar or NULL.", name), call. = FALSE)
  }
  as.double(x)
}

as_opt_real_vec <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  ensure_real_vec(x, name)
}

as_opt_real_matrix <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  ensure_real_matrix(x, name)
}

ensure_design_mat_or_vec <- function(x, name = "x") {
  if (is.matrix(x)) {
    return(ensure_real_matrix(x, name))
  }
  matrix(ensure_real_vec(x, name), ncol = 1L)
}

ensure_smooth_matrix <- function(x, name = "x_smooths") {
  if (is.list(x) && !is.data.frame(x)) {
    if (length(x) == 0L) {
      stop(sprintf("`%s` list must not be empty.", name), call. = FALSE)
    }
    cols <- lapply(x, ensure_real_vec, name = name)
    return(do.call(cbind, cols))
  }
  ensure_design_mat_or_vec(x, name)
}

#' Ordinary Least Squares Regression via StatOxide
#'
#' Fits an OLS linear model by compiling `formula` directly in Rust via
#' `so-formula` and solving via rank-revealing column-pivoted QR / equilibrated
#' Cholesky in `so-reg`. Supports classical, HC0-HC4, HAC (Newey-West / Parzen /
#' Quadratic Spectral), one-way and multi-way cluster-robust, Driscoll-Kraay,
#' and bootstrap covariance estimators.
#'
#' @param formula An R `formula` or formula character string.
#' @param data A `data.frame`, `tibble`, `data.table`, named `list`, or
#'   `{nanoarrow}` array/stream.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`, `"HC1"`,
#'   `"HC2"`, `"HC3"`, `"HC4"`, `"HAC"`, `"Cluster"`, `"DriscollKraay"`, or
#'   `"Bootstrap"`.
#' @param cluster Optional cluster grouping vector (or list of vectors for
#'   multi-way clustering, or time-period vector for `"DriscollKraay"`). May be
#'   a vector/list of length `nrow(data)` or character column name(s) in `data`.
#' @param lags Optional integer lag truncation for `vcov = "HAC"` or
#'   `"DriscollKraay"`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @param small_sample_correction Optional logical finite-sample degrees-of-freedom
#'   correction (`NULL` defaults to `FALSE` for `"HAC"` and `TRUE` for `"Cluster"`).
#' @param weights Optional non-negative observation weight vector (or column name
#'   in `data`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default, inverse-variance precision weights), `"frequency"`
#'   (exact integer replication counts), `"sampling"` (survey inverse-probability
#'   weights; requires a sandwich covariance estimator), or `"uniform"`.
#' @returns An S3 object of class `c("so_ols", "so_fit")`.
#' @export
so_ols <- function(
  formula,
  data,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  missing = c("omit", "raise", "propagate"),
  small_sample_correction = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling")
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  f_str <- canonicalize_formula(formula)
  tbl <- as_so_table(data)
  if (is.character(cluster) && length(cluster) >= 1L && all(cluster %in% names(tbl))) {
    if (length(cluster) == 1L) {
      cluster <- tbl[[cluster]]
    } else {
      cluster <- lapply(cluster, function(nm) tbl[[nm]])
    }
  }
  if (is.character(weights) && length(weights) == 1L && weights %in% names(tbl)) {
    weights <- tbl[[weights]]
  }
  handle <- OlsHandle$fit_formula(
    f_str,
    tbl,
    as.character(vcov)[1L],
    missing,
    as_opt_int(lags, "lags"),
    cluster,
    as_opt_bool(small_sample_correction, "small_sample_correction"),
    as_opt_real_vec(weights, "weights"),
    wt
  )
  structure(
    list(
      .handle = handle,
      call = match.call(),
      formula = f_str
    ),
    class = c("so_ols", "so_fit")
  )
}

#' Matrix-Interface Ordinary Least Squares via StatOxide
#'
#' Zero-copy matrix escape hatch borrowing a column-major R numeric `matrix`
#' directly into `so_linalg::MatRef` without formula compilation or copying.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`, `"HC1"`,
#'   `"HC2"`, `"HC3"`, `"HC4"`, `"HAC"`, `"Cluster"`, `"DriscollKraay"`, or
#'   `"Bootstrap"`.
#' @param cluster Optional cluster grouping vector (or list of vectors for
#'   multi-way clustering, or time-period vector for `"DriscollKraay"`) of
#'   length `n`.
#' @param lags Optional integer lag truncation for `vcov = "HAC"` or
#'   `"DriscollKraay"`.
#' @param col_names Optional character vector of predictor names (defaults to
#'   `colnames(x)` if present).
#' @param small_sample_correction Optional logical finite-sample degrees-of-freedom
#'   correction (`NULL` defaults to `FALSE` for `"HAC"` and `TRUE` for `"Cluster"`).
#' @param weights Optional non-negative observation weight vector of length `n`.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `c("so_ols", "so_fit")`.
#' @export
so_ols_fit <- function(
  x,
  y,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  col_names = NULL,
  small_sample_correction = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate")
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  x_mat <- ensure_real_matrix(x, "x")
  y_vec <- ensure_real_vec(y, "y")
  handle <- OlsHandle$fit_matrix(
    x_mat,
    y_vec,
    as.character(vcov)[1L],
    missing,
    col_names,
    as_opt_int(lags, "lags"),
    cluster,
    as_opt_bool(small_sample_correction, "small_sample_correction"),
    as_opt_real_vec(weights, "weights"),
    wt
  )
  structure(
    list(
      .handle = handle,
      .x_mat = x_mat,
      call = match.call(),
      formula = NULL
    ),
    class = c("so_ols", "so_fit")
  )
}

#' Generalized Linear Models via StatOxide
#'
#' Fits a Generalized Linear Model using QR step-halving IRLS in `so-reg` with
#' formula compilation in `so-formula`.
#'
#' @param formula An R `formula` or formula character string.
#' @param data A `data.frame`, `tibble`, `data.table`, named `list`, or
#'   `{nanoarrow}` array/stream.
#' @param family GLM family name (character or base R `family` object):
#'   `"gaussian"`, `"binomial"`, `"poisson"`, `"gamma"`, `"inverse.gaussian"`,
#'   `"negbin"` (`"negative_binomial"`), `"tweedie"`, `"quasipoisson"`, or
#'   `"quasibinomial"`.
#' @param link Optional link function override (`"identity"`, `"log"`, `"logit"`,
#'   `"probit"`, `"cloglog"`, `"inverse"`, `"1/mu^2"`, `"sqrt"`, `"power"`, or
#'   `"power(p)"`). Defaults to the canonical link for `family`.
#' @param vcov Covariance estimator: `"OLS"` (default classical/MLE), `"HC0"`,
#'   `"HC1"`, `"HC2"`, `"HC3"`, `"HC4"`, `"HAC"`, `"Cluster"`, `"DriscollKraay"`,
#'   or `"Bootstrap"`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @param nb_alpha Overdispersion parameter `alpha > 0` for `family = "negbin"`
#'   (default `1.0`).
#' @param tweedie_power Variance power exponent for `family = "tweedie"`
#'   (default `1.5`).
#' @param link_power Optional numeric exponent when `link = "power"` or
#'   `link = NULL` (default `NULL`).
#' @param scale_method Dispersion scale method: `"auto"` (default), `"pearson"`,
#'   `"deviance"`, or a fixed positive numeric string.
#' @param small_sample_correction Optional logical finite-sample degrees-of-freedom
#'   correction for HAC/cluster vcov (`NULL` defaults to `FALSE` for `"HAC"` and
#'   `TRUE` for `"Cluster"`).
#' @param weights Optional non-negative observation weight vector (or column name
#'   in `data`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param cluster Optional cluster grouping vector, list of vectors, or column
#'   name(s) in `data` for `vcov = "Cluster"`.
#' @param time_ids Optional time-period vector (or column name in `data`) for
#'   `vcov = "DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation for `"HAC"` or
#'   `"DriscollKraay"`.
#' @returns An S3 object of class `c("so_glm", "so_fit")`.
#' @export
so_glm <- function(
  formula,
  data,
  family = "gaussian",
  link = NULL,
  vcov = "OLS",
  missing = c("omit", "raise", "propagate"),
  nb_alpha = 1.0,
  tweedie_power = 1.5,
  link_power = NULL,
  scale_method = "auto",
  small_sample_correction = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  cluster = NULL,
  time_ids = NULL,
  lags = NULL
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  fam_spec <- resolve_glm_family_link(family, link)
  f_str <- canonicalize_formula(formula)
  tbl <- as_so_table(data)
  n_rows <- if (length(tbl) > 0L) length(tbl[[1L]]) else 0L
  if (
    is.character(cluster) &&
      length(cluster) >= 1L &&
      (length(cluster) == 1L || length(cluster) != n_rows) &&
      all(cluster %in% names(tbl))
  ) {
    cluster <- if (length(cluster) == 1L) {
      tbl[[cluster]]
    } else {
      lapply(cluster, function(nm) tbl[[nm]])
    }
  }
  if (is.character(time_ids) && length(time_ids) == 1L && time_ids %in% names(tbl)) {
    time_ids <- tbl[[time_ids]]
  }
  if (is.character(weights) && length(weights) == 1L && weights %in% names(tbl)) {
    weights <- tbl[[weights]]
  }
  handle <- GlmHandle$fit_formula(
    f_str,
    tbl,
    fam_spec$family,
    as.character(vcov)[1L],
    missing,
    as.double(nb_alpha)[1L],
    as.double(tweedie_power)[1L],
    as.character(scale_method)[1L],
    fam_spec$link,
    as_opt_real(link_power, "link_power"),
    as_opt_bool(small_sample_correction, "small_sample_correction"),
    as_opt_real_vec(weights, "weights"),
    wt,
    cluster,
    time_ids,
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      .handle = handle,
      call = match.call(),
      formula = f_str,
      family = fam_spec$family,
      link = fam_spec$link
    ),
    class = c("so_glm", "so_fit")
  )
}

#' Matrix-Interface Generalized Linear Model via StatOxide
#'
#' Fits a GLM directly on a column-major numeric design matrix `x` and response
#' vector `y` via `so-reg`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param family GLM family name or base R `family` object.
#' @param link Optional link function override.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param col_names Optional character vector of predictor names.
#' @param nb_alpha Overdispersion parameter `alpha > 0` for `family = "negbin"`
#'   (default `1.0`).
#' @param tweedie_power Variance power exponent for `family = "tweedie"`
#'   (default `1.5`).
#' @param link_power Optional numeric exponent for power link (default `NULL`).
#' @param scale_method Dispersion scale method: `"auto"` (default), `"pearson"`,
#'   `"deviance"`, or a fixed numeric string.
#' @param small_sample_correction Optional logical finite-sample degrees-of-freedom
#'   correction for HAC/cluster vcov (`NULL` defaults to `FALSE` for `"HAC"` and
#'   `TRUE` for `"Cluster"`).
#' @param weights Optional non-negative observation weight vector of length `n`.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"`.
#' @param cluster Optional cluster grouping vector or list of vectors for
#'   `vcov = "Cluster"`.
#' @param time_ids Optional time-period vector for `vcov = "DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation for `"HAC"` or
#'   `"DriscollKraay"`.
#' @returns An S3 object of class `c("so_glm", "so_fit")`.
#' @export
so_glm_fit <- function(
  x,
  y,
  family = "gaussian",
  link = NULL,
  vcov = "OLS",
  col_names = NULL,
  nb_alpha = 1.0,
  tweedie_power = 1.5,
  link_power = NULL,
  scale_method = "auto",
  small_sample_correction = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate"),
  cluster = NULL,
  time_ids = NULL,
  lags = NULL
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  fam_spec <- resolve_glm_family_link(family, link)
  handle <- GlmHandle$fit_matrix(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    fam_spec$family,
    as.character(vcov)[1L],
    missing,
    as.double(nb_alpha)[1L],
    as.double(tweedie_power)[1L],
    as.character(scale_method)[1L],
    col_names,
    fam_spec$link,
    as_opt_real(link_power, "link_power"),
    as_opt_bool(small_sample_correction, "small_sample_correction"),
    as_opt_real_vec(weights, "weights"),
    wt,
    cluster,
    time_ids,
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      .handle = handle,
      call = match.call(),
      formula = NULL,
      family = fam_spec$family,
      link = fam_spec$link
    ),
    class = c("so_glm", "so_fit")
  )
}

resolve_glm_family_link <- function(family, link) {
  if (is.function(family)) {
    family <- family()
  }
  if (inherits(family, "family")) {
    fam_name <- family$family
    link_name <- if (is.null(link)) family$link else as.character(link)[1L]
    return(list(family = fam_name, link = link_name))
  }
  if (!is.character(family) || length(family) != 1L) {
    stop("`family` must be a family name string or an R `family` object.", call. = FALSE)
  }
  list(
    family = family,
    link = if (is.null(link)) NULL else as.character(link)[1L]
  )
}

#' SVD Closed-Form Ridge Regression via StatOxide
#'
#' Fits an L2-penalized Ridge regression minimizing
#' `||y - b0 - X b||_2^2 + lambda ||b||_2^2` via thin SVD in `so-reg`, or
#' active-set non-negative Ridge when `non_negative = TRUE`.
#'
#' @param x Numeric predictor matrix (`n x p`), without an intercept column when
#'   `fit_intercept = TRUE`.
#' @param y Numeric response vector of length `n`.
#' @param lambda Non-negative L2 penalty strength (default `1.0`).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param col_names Optional character vector of predictor names.
#' @param non_negative Logical; constrain slope coefficients `beta >= 0`?
#'   Default `FALSE`.
#' @returns An S3 object of class `c("so_penalized", "so_fit")`.
#' @export
so_ridge <- function(
  x,
  y,
  lambda = 1.0,
  fit_intercept = TRUE,
  col_names = NULL,
  non_negative = FALSE
) {
  handle <- PenalizedHandle$fit_ridge(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(lambda)[1L],
    isTRUE(fit_intercept),
    isTRUE(non_negative),
    col_names
  )
  structure(
    list(.handle = handle, call = match.call()),
    class = c("so_penalized", "so_fit")
  )
}

#' Coordinate-Descent Lasso / ElasticNet Regression via StatOxide
#'
#' Fits an L1/L2-penalized Lasso (`alpha = 1.0`) or ElasticNet
#' (`0 <= alpha <= 1`) model via coordinate descent in `so-reg` / `so-optim`.
#'
#' @param x Numeric predictor matrix (`n x p`), without an intercept column when
#'   `fit_intercept = TRUE`.
#' @param y Numeric response vector of length `n`.
#' @param lambda Non-negative penalty strength (default `0.1`).
#' @param alpha L1/L2 mixing parameter in `[0, 1]` (`1.0` = Lasso, `0.0` = Ridge;
#'   default `1.0`).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param col_names Optional character vector of predictor names.
#' @param non_negative Logical; constrain slope coefficients `beta >= 0`?
#'   Default `FALSE`.
#' @returns An S3 object of class `c("so_penalized", "so_fit")`.
#' @export
so_lasso <- function(
  x,
  y,
  lambda = 0.1,
  alpha = 1.0,
  fit_intercept = TRUE,
  col_names = NULL,
  non_negative = FALSE
) {
  handle <- PenalizedHandle$fit_lasso(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(lambda)[1L],
    as.double(alpha)[1L],
    isTRUE(fit_intercept),
    isTRUE(non_negative),
    col_names
  )
  structure(
    list(.handle = handle, call = match.call()),
    class = c("so_penalized", "so_fit")
  )
}

# ============================================================================
# 1. Extended Linear Models & Unified Covariance / Wild Cluster Bootstrap
# ============================================================================

#' Weighted Least Squares (WLS) Regression via StatOxide
#'
#' Fits precision-weighted least squares via `so_reg::WlsModel` with optional
#' robust, HAC, one-way/multi-way cluster, Driscoll-Kraay, or bootstrap
#' covariance estimation and out-of-sample prediction intervals.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param weights Positive numeric precision weights vector of length `n`.
#' @param col_names Optional character vector of predictor names.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period grouping vector for `"DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation for HAC/Driscoll-Kraay.
#' @param hac_kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @param small_sample_correction Optional logical finite-sample correction
#'   (`NULL` defaults to `FALSE` for `"HAC"` and `TRUE` for `"Cluster"`).
#' @param clip_psd Logical; project multi-way cluster vcov to PSD cone? Default `TRUE`.
#' @param n_boot Positive integer bootstrap replications for `vcov = "Bootstrap"`
#'   (default `500L`).
#' @param seed Non-negative integer seed for `vcov = "Bootstrap"` (default `42L`).
#' @param x_new Optional numeric prediction design matrix.
#' @param pred_alpha Significance level for prediction intervals (default `0.05`).
#' @param weight_type Observation weight semantics: `"analytic"` (default),
#'   `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"`.
#' @returns A named `list` containing coefficients, standard errors, t/p values,
#'   confidence intervals, covariance matrix, diagnostics, and optional predictions.
#' @export
so_wls <- function(
  x,
  y,
  weights,
  col_names = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = NULL,
  clip_psd = TRUE,
  n_boot = 500L,
  seed = 42L,
  x_new = NULL,
  pred_alpha = 0.05,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate")
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  rs_reg_fit_wls(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_real_vec(weights, "weights"),
    wt,
    missing,
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(clip_psd),
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    as.double(pred_alpha)[1L],
    col_names,
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    as_opt_real_matrix(x_new, "x_new"),
    as_opt_bool(small_sample_correction, "small_sample_correction")
  )
}

#' Generalized Least Squares (GLS) Regression via StatOxide
#'
#' Fits GLS with known symmetric positive-definite error covariance matrix
#' `sigma` via `so_reg::GlsModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param sigma Symmetric positive-definite `n x n` error covariance matrix.
#' @param col_names Optional character vector of predictor names.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period grouping vector for `"DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation for HAC/Driscoll-Kraay.
#' @param hac_kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @param small_sample_correction Optional logical finite-sample correction
#'   (`NULL` defaults to `FALSE` for `"HAC"` and `TRUE` for `"Cluster"`).
#' @param clip_psd Logical; project multi-way cluster vcov to PSD cone?
#' @param n_boot Positive integer bootstrap replications for `vcov = "Bootstrap"`.
#' @param seed Non-negative integer seed for `vcov = "Bootstrap"`.
#' @param x_new Optional numeric prediction design matrix.
#' @param pred_alpha Significance level for prediction intervals (default `0.05`).
#' @returns A named `list` with full linear-model inference and diagnostics.
#' @export
so_gls <- function(
  x,
  y,
  sigma,
  col_names = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = NULL,
  clip_psd = TRUE,
  n_boot = 500L,
  seed = 42L,
  x_new = NULL,
  pred_alpha = 0.05
) {
  rs_reg_fit_gls(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_real_matrix(sigma, "sigma"),
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(clip_psd),
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    as.double(pred_alpha)[1L],
    col_names,
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    as_opt_real_matrix(x_new, "x_new"),
    as_opt_bool(small_sample_correction, "small_sample_correction")
  )
}

#' Feasible GLS with AR(p) Errors (GLSAR) via StatOxide
#'
#' Fits iterative feasible GLS for linear regression with AR(`rho_order`)
#' serially correlated disturbances via `so_reg::GlsarModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param rho_order Positive integer autoregressive error order (default `1L`).
#' @param max_iter Positive integer maximum iterations (default `50L`).
#' @param tol Positive numeric convergence tolerance (default `1e-8`).
#' @returns A named `list(fit, rho, iterations, converged)`.
#' @export
so_glsar <- function(x, y, rho_order = 1L, max_iter = 50L, tol = 1e-8) {
  rs_reg_fit_glsar(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(rho_order)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L]
  )
}

#' Equality-Constrained Restricted Least Squares via StatOxide
#'
#' Solves `min ||y - X b||_2^2` subject to `R b = q` with Lagrange multipliers
#' and an exact linear restriction F-test via `so_reg::RestrictedLsModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param r_mat Numeric constraint matrix (`m x p`) or length-`p` vector for a
#'   single linear restriction.
#' @param q_vec Numeric right-hand-side vector of length `m` (or scalar).
#' @returns A named `list` containing constrained coefficients, Lagrange
#'   multipliers, covariance, SEs, and `restriction_test`.
#' @export
so_restricted_ls <- function(x, y, r_mat, q_vec) {
  rm_mat <- if (is.matrix(r_mat)) {
    ensure_real_matrix(r_mat, "r_mat")
  } else {
    matrix(ensure_real_vec(r_mat, "r_mat"), nrow = 1L)
  }
  raw <- rs_reg_fit_restricted_ls(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    rm_mat,
    ensure_real_vec(q_vec, "q_vec")
  )
  raw$restriction_test <- new_so_htest(raw$restriction_test)
  raw
}

#' Sliding-Window Rolling OLS / WLS via StatOxide
#'
#' Computes rolling-window linear regressions of width `window` via
#' `so_reg::RollingOls::fit_with_config`, supporting observation weights,
#' `missing = "omit"` row skipping, and `min_n_obs` thresholds.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param window Positive integer rolling window length.
#' @param weights Optional non-negative numeric observation weights vector.
#' @param missing Missing-value policy: `"raise"` (default) or `"omit"`.
#' @param min_n_obs Optional positive integer minimum active observations per window.
#' @returns A named `list(params, std_errors, r_squared, sigma, rank, n_obs, window)`.
#' @export
so_rolling_ols <- function(
  x,
  y,
  window,
  weights = NULL,
  missing = c("raise", "omit"),
  min_n_obs = NULL
) {
  missing <- match.arg(missing)
  rs_reg_fit_rolling_ols(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(window)[1L],
    missing,
    as_opt_real_vec(weights, "weights"),
    as_opt_int(min_n_obs, "min_n_obs")
  )
}

#' Expanding-Window Recursive Least Squares (RLS) via StatOxide
#'
#' Computes recursive OLS estimates, standardized recursive residuals, and
#' Brown-Durbin-Evans CUSUM / CUSUM-SQ stability diagnostics via
#' `so_reg::RecursiveLs`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @returns A named `list(start_index, params, recursive_residuals, cusum,
#'   cusum_upper_5pct, cusum_lower_5pct, cusum_squares, cusum_rejects_5pct)`.
#' @export
so_recursive_ls <- function(x, y) {
  rs_reg_fit_recursive_ls(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y")
  )
}

#' Unified Linear Sandwich / HC / HAC / Cluster / Driscoll-Kraay Covariance via StatOxide
#'
#' Computes a `p x p` linear-model covariance matrix from design matrix `x` and
#' residual vector `resid` via `so_reg::compute_linear_sandwich_vcov`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param resid Numeric residual vector of length `n`.
#' @param vcov Covariance estimator: `"HC3"` (default), `"OLS"`, `"HC0"`, `"HC1"`,
#'   `"HC2"`, `"HC4"`, `"HAC"`, `"Cluster"`, `"DriscollKraay"`, or `"Bootstrap"`.
#' @param cluster Optional cluster grouping vector (one-way) or `list` of
#'   grouping vectors (multi-way).
#' @param time_ids Optional time-period grouping vector for `"DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation for HAC/Driscoll-Kraay.
#' @param hac_kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @param small_sample_correction Optional logical finite-sample correction
#'   (`NULL` defaults to `FALSE` for `"HAC"` and `TRUE` for `"Cluster"`).
#' @param clip_psd Logical; project multi-way cluster covariance onto PSD cone?
#' @param weights Optional numeric observation weights vector.
#' @param n_boot Positive integer bootstrap replications for `vcov = "Bootstrap"`.
#' @param seed Non-negative integer seed for `vcov = "Bootstrap"`.
#' @returns A `p x p` numeric covariance matrix.
#' @export
so_compute_sandwich_vcov <- function(
  x,
  resid,
  vcov = "HC3",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = NULL,
  clip_psd = TRUE,
  weights = NULL,
  n_boot = 500L,
  seed = 42L
) {
  rs_reg_compute_sandwich_vcov(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(resid, "resid"),
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(clip_psd),
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    as_opt_real_vec(weights, "weights"),
    as_opt_bool(small_sample_correction, "small_sample_correction")
  )
}

#' Generalized Sandwich Covariance from Bread and Score Matrices via StatOxide
#'
#' Computes `V = B M B'` directly from an inverse-information bread matrix
#' `bread` (`p x p`) and observation-level score matrix `scores` (`n x p`) via
#' `so_reg::compute_sandwich_vcov`.
#'
#' @param bread Numeric inverse-information matrix (`p x p`).
#' @param scores Numeric observation score matrix (`n x p`).
#' @param vcov Covariance estimator: `"HC0"` (default), `"OLS"`, `"HC1"`-`"HC4"`,
#'   `"HAC"`, `"Cluster"`, `"DriscollKraay"`, or `"Bootstrap"`.
#' @param df_resid Optional numeric residual degrees of freedom (defaults to `n - p`).
#' @param hat_diag Optional length-`n` leverage diagonal vector (required for HC2-HC4).
#' @param sigma2 Optional dispersion scale for `"OLS"`.
#' @param cluster Optional one-way vector or multi-way list of cluster IDs.
#' @param time_ids Optional time-period vector for `"DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation.
#' @param hac_kernel HAC kernel (`"bartlett"`, `"parzen"`, `"quadratic_spectral"`).
#' @param small_sample_correction Optional logical finite-sample correction
#'   (`NULL` defaults to `FALSE` for `"HAC"` and `TRUE` for `"Cluster"`).
#' @param clip_psd Logical; project multi-way cluster covariance onto PSD cone?
#' @param weights Optional numeric observation weights vector.
#' @param n_boot Positive integer bootstrap replications.
#' @param seed Non-negative integer RNG seed.
#' @returns A `p x p` numeric covariance matrix.
#' @export
so_compute_sandwich_vcov_from_scores <- function(
  bread,
  scores,
  vcov = "HC0",
  df_resid = NULL,
  hat_diag = NULL,
  sigma2 = NULL,
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = NULL,
  clip_psd = TRUE,
  weights = NULL,
  n_boot = 500L,
  seed = 42L
) {
  rs_reg_compute_sandwich_vcov_from_scores(
    ensure_real_matrix(bread, "bread"),
    ensure_real_matrix(scores, "scores"),
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(clip_psd),
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    as_opt_real(df_resid, "df_resid"),
    as_opt_real_vec(hat_diag, "hat_diag"),
    as_opt_real(sigma2, "sigma2"),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    as_opt_real_vec(weights, "weights"),
    as_opt_bool(small_sample_correction, "small_sample_correction")
  )
}

#' Bell-McCaffrey CR2 Cluster-Robust Covariance with Satterthwaite df via StatOxide
#'
#' Computes bias-reduced linearization (`CR2`) cluster-robust covariance and
#' exact Bell-McCaffrey Satterthwaite degrees of freedom via
#' `so_reg::compute_cr2_vcov`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param resid Numeric residual vector of length `n`.
#' @param cluster Cluster grouping vector of length `n`.
#' @param weights Optional numeric observation weights vector.
#' @returns A named `list(vcov, std_errors, satterthwaite_df, n_clusters)`.
#' @export
so_compute_cr2_vcov <- function(x, resid, cluster, weights = NULL) {
  rs_reg_compute_cr2_vcov(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(resid, "resid"),
    cluster,
    as_opt_real_vec(weights, "weights")
  )
}

#' Wild Cluster Bootstrap Inference via StatOxide
#'
#' Performs fast Cameron-Gelbach-Miller restricted wild cluster bootstrap
#' inference for 1-based coefficient index `coef_idx` via
#' `so_reg::wild_cluster_bootstrap`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param cluster Cluster grouping vector of length `n`.
#' @param coef_idx Positive 1-based integer coefficient index (`1..p`).
#' @param null_val Hypothesized null value (default `0.0`).
#' @param n_boot Positive integer bootstrap replications (default `999L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @param weight Wild bootstrap weight distribution: `"rademacher"` (default)
#'   or `"webb6"`.
#' @param small_sample_correction Logical; apply finite-sample cluster scaling?
#'   Default `TRUE`.
#' @returns A named `list(estimate, null_value, t_observed, p_value,
#'   boot_t_stats, n_boot, n_clusters)`.
#' @export
so_wild_cluster_bootstrap <- function(
  x,
  y,
  cluster,
  coef_idx,
  null_val = 0.0,
  n_boot = 999L,
  seed = 42L,
  weight = c("rademacher", "webb6"),
  small_sample_correction = TRUE
) {
  weight <- match.arg(weight)
  rs_reg_wild_cluster_bootstrap(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    cluster,
    as.integer(coef_idx)[1L],
    as.double(null_val)[1L],
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    weight,
    isTRUE(small_sample_correction)
  )
}

# ============================================================================
# 2. Regression Diagnostics
# ============================================================================

#' Breusch-Pagan / Koenker Heteroskedasticity Test via StatOxide
#'
#' @param x Numeric design matrix (`n x p`).
#' @param resid Numeric residual vector of length `n`.
#' @returns A named `list(lm, f_test)` where each element is an `"so_htest"`.
#' @export
so_breusch_pagan_test <- function(x, resid) {
  raw <- rs_reg_breusch_pagan_test(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(resid, "resid")
  )
  list(lm = new_so_htest(raw$lm), f_test = new_so_htest(raw$f_test))
}

#' White's General Heteroskedasticity Test via StatOxide
#'
#' @param x Numeric design matrix (`n x p`).
#' @param resid Numeric residual vector of length `n`.
#' @returns A named `list(lm, f_test)` where each element is an `"so_htest"`.
#' @export
so_white_test <- function(x, resid) {
  raw <- rs_reg_white_test(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(resid, "resid")
  )
  list(lm = new_so_htest(raw$lm), f_test = new_so_htest(raw$f_test))
}

#' Durbin-Watson First-Order Autocorrelation Statistic via StatOxide
#'
#' @param resid Numeric residual vector.
#' @returns Scalar Durbin-Watson statistic in `[0, 4]`.
#' @export
so_durbin_watson <- function(resid) {
  rs_reg_durbin_watson(ensure_real_vec(resid, "resid"))
}

#' Breusch-Godfrey Serial Correlation LM / F Test via StatOxide
#'
#' @param x Numeric design matrix (`n x p`).
#' @param resid Numeric residual vector of length `n`.
#' @param nlags Positive integer autocorrelation order (default `1L`).
#' @returns A named `list(lm, f_test)` where each element is an `"so_htest"`.
#' @export
so_breusch_godfrey_test <- function(x, resid, nlags = 1L) {
  raw <- rs_reg_breusch_godfrey_test(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(resid, "resid"),
    as.integer(nlags)[1L]
  )
  list(lm = new_so_htest(raw$lm), f_test = new_so_htest(raw$f_test))
}

#' Ramsey RESET Functional-Form Specification Test via StatOxide
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param max_power Maximum fitted-value power (`>= 2`, default `3L`).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_ramsey_reset_test <- function(x, y, max_power = 3L) {
  raw <- rs_reg_ramsey_reset_test(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(max_power)[1L]
  )
  new_so_htest(raw)
}

#' Chow Structural Break F-Test via StatOxide
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param split_idx Positive integer count of observations in the first regime
#'   (`1 <= split_idx < n`).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_chow_test <- function(x, y, split_idx) {
  raw <- rs_reg_chow_test(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(split_idx)[1L]
  )
  new_so_htest(raw)
}

#' Goldfeld-Quandt Two-Regime Variance-Ratio F-Test via StatOxide
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param split_frac Fraction in `(0, 1)` splitting ordered observations
#'   (default `0.5`).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_goldfeld_quandt_test <- function(x, y, split_frac = 0.5) {
  raw <- rs_reg_goldfeld_quandt_test(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(split_frac)[1L]
  )
  new_so_htest(raw)
}

#' Likelihood Ratio Chi-Squared Test via StatOxide
#'
#' @param ll_full Maximized log-likelihood of the unrestricted (full) model.
#' @param ll_restricted Maximized log-likelihood of the nested restricted model.
#' @param df_diff Positive difference in degrees of freedom.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_likelihood_ratio_test <- function(ll_full, ll_restricted, df_diff) {
  raw <- rs_reg_likelihood_ratio_test(
    as.double(ll_full)[1L],
    as.double(ll_restricted)[1L],
    as.double(df_diff)[1L]
  )
  new_so_htest(raw)
}

#' Multivariate Delta-Method Nonlinear Parameter Inference via StatOxide
#'
#' Computes asymptotic standard errors, z-statistics, p-values, and confidence
#' intervals for smooth transformations `g(theta)` with Jacobian `J(theta)` via
#' `so_reg::delta_method`.
#'
#' @param params Numeric parameter vector of length `p` (or pre-evaluated
#'   `g(theta)` when `grad = NULL`).
#' @param vcov Numeric `p x p` parameter covariance matrix.
#' @param g Function `function(theta)` returning numeric vector `g(theta)`, OR
#'   pre-evaluated numeric vector `g_vals`, OR Jacobian matrix/vector when
#'   `grad = NULL`.
#' @param grad Optional function `function(theta)` returning the `(m x p)`
#'   Jacobian matrix (or length-`p` gradient), OR pre-evaluated numeric Jacobian.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns A named `list(estimates, vcov, std_errors, z_values, p_values, conf_int)`.
#' @export
so_delta_method <- function(params, vcov, g, grad = NULL, alpha = 0.05) {
  v_mat <- ensure_real_matrix(vcov, "vcov")
  to_jac_mat <- function(obj) {
    if (is.matrix(obj)) {
      return(ensure_real_matrix(obj, "grad"))
    }
    matrix(ensure_real_vec(obj, "grad"), nrow = 1L)
  }
  if (is.null(grad)) {
    if (is.function(g)) {
      stop("`so_delta_method` requires `grad` when `g` is a function.", call. = FALSE)
    }
    p_vec <- rep(0.0, nrow(v_mat))
    g_vals <- ensure_real_vec(params, "params")
    jac_mat <- to_jac_mat(g)
  } else {
    p_vec <- ensure_real_vec(params, "params")
    g_vals <- ensure_real_vec(if (is.function(g)) g(p_vec) else g, "g")
    jac_mat <- to_jac_mat(if (is.function(grad)) grad(p_vec) else grad)
  }
  rs_reg_delta_method(p_vec, v_mat, g_vals, jac_mat, as.double(alpha)[1L])
}

#' Belsley-Kuh-Welsch OLS / WLS Influence Diagnostics via StatOxide
#'
#' Computes `dfbetas`, `covratio`, `internally_studentized_residuals`,
#' externally `studentized_residuals`, `cooks_distance`, `dffits`, and
#' `hat_diag` via `so_reg::dfbetas`, `so_reg::covratio`, and
#' `so_reg::internally_studentized_residuals`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param weights Optional positive numeric observation weights vector (WLS).
#' @returns A named `list(dfbetas, covratio, internally_studentized_residuals,
#'   studentized_residuals, cooks_distance, dffits, hat_diag)`.
#' @export
so_ols_influence <- function(x, y, weights = NULL) {
  rs_reg_ols_influence_diagnostics(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as_opt_real_vec(weights, "weights")
  )
}

#' Sequential Nested Linear-Model ANOVA F-Test Table via StatOxide
#'
#' Compares an ordered list of nested design matrices `list(X1, X2, ...)` fit to
#' response `y` via `so_reg::anova_lm_nested`.
#'
#' @param x_models Non-empty `list` of at least 2 nested numeric design matrices
#'   ordered from most restricted to full model.
#' @param y Numeric response vector of length `n`.
#' @returns A named `list(rows, scale, scale_df)` where `rows` is a list of
#'   per-model ANOVA statistics.
#' @export
so_anova_lm_nested <- function(x_models, y) {
  if (!is.list(x_models) || length(x_models) < 2L) {
    stop("`x_models` must be a list of at least 2 nested design matrices.", call. = FALSE)
  }
  mats <- lapply(x_models, ensure_design_mat_or_vec, name = "x_models")
  rs_reg_anova_lm_nested(mats, ensure_real_vec(y, "y"))
}

# ============================================================================
# 3. GEE & Beta Regression
# ============================================================================

#' Generalized Estimating Equations (GEE) via StatOxide
#'
#' Fits marginal GEE models with Liang-Zeger cluster-robust standard errors and
#' QIC/QICu model selection criteria via `so_reg::GeeModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param groups Cluster/subject grouping vector of length `n`.
#' @param family GLM family name (default `"gaussian"`).
#' @param link Optional link function override.
#' @param corr_kind Working correlation structure: `"exchangeable"` (default),
#'   `"independence"`, `"ar1"`, or `"unstructured"`.
#' @param max_iter Positive integer maximum iterations (default `100L`).
#' @param tol Positive numeric convergence tolerance (default `1e-8`).
#' @param col_names Optional character vector of predictor names.
#' @param x_new Optional numeric prediction design matrix.
#' @param link_power Optional numeric exponent when `link = "power"`.
#' @returns A named `list` with robust & naive SEs, working correlation, QIC,
#'   and optional out-of-sample mean predictions.
#' @export
so_gee <- function(
  x,
  y,
  groups,
  family = "gaussian",
  link = NULL,
  corr_kind = c("exchangeable", "independence", "ar1", "unstructured"),
  max_iter = 100L,
  tol = 1e-8,
  col_names = NULL,
  x_new = NULL,
  link_power = NULL
) {
  corr_kind <- match.arg(corr_kind)
  fam_spec <- resolve_glm_family_link(family, link)
  rs_reg_fit_gee(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    groups,
    fam_spec$family,
    corr_kind,
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    fam_spec$link,
    col_names,
    as_opt_real_matrix(x_new, "x_new"),
    as_opt_real(link_power, "link_power")
  )
}

#' Ferrari-Cribari-Neto Beta Regression via StatOxide
#'
#' Fits Beta MLE for continuous responses strictly inside `(0, 1)` via
#' `so_reg::BetaRegModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector strictly in `(0, 1)`.
#' @param link Mean link function: `"logit"` (default), `"probit"`, or `"cloglog"`.
#' @param max_iter Positive integer maximum iterations (default `300L`).
#' @param tol Positive numeric convergence tolerance (default `1e-8`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param col_names Optional character vector of predictor names.
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` containing coefficients, precision `phi`, SEs,
#'   covariance, log-likelihood, pseudo-R2, and optional predictions.
#' @export
so_beta_reg <- function(
  x,
  y,
  link = c("logit", "probit", "cloglog"),
  max_iter = 300L,
  tol = 1e-8,
  alpha = 0.05,
  col_names = NULL,
  x_new = NULL
) {
  link <- match.arg(link)
  rs_reg_fit_beta_reg(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    link,
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.double(alpha)[1L],
    col_names,
    as_opt_real_matrix(x_new, "x_new")
  )
}

# ============================================================================
# 4. Discrete Choice, Count & Selection Models
# ============================================================================

#' Binary Logit MLE via StatOxide
#'
#' Fits binary logistic regression with McFadden pseudo-R2, likelihood ratio
#' test, average marginal effects (AME), marginal effects at means (MEM), and
#' predicted probabilities via `so_reg::LogitModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Binary numeric response vector (`0`/`1`).
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param col_names Optional character vector of predictor names.
#' @param compute_ame Logical; compute average marginal effects? Default `TRUE`.
#' @param compute_mem Logical; compute marginal effects at means? Default `FALSE`.
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` with MLE inference, LLR test, marginal effects, and
#'   optional predicted probabilities.
#' @export
so_logit <- function(
  x,
  y,
  ridge = 0.0,
  col_names = NULL,
  compute_ame = TRUE,
  compute_mem = FALSE,
  x_new = NULL
) {
  raw <- rs_reg_fit_logit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(ridge)[1L],
    isTRUE(compute_ame),
    isTRUE(compute_mem),
    col_names,
    as_opt_real_matrix(x_new, "x_new")
  )
  raw$llr_test <- new_so_htest(raw$llr_test)
  raw
}

#' Binary Probit MLE via StatOxide
#'
#' Fits binary probit regression with McFadden pseudo-R2, likelihood ratio test,
#' AME/MEM marginal effects, and predicted probabilities via `so_reg::ProbitModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Binary numeric response vector (`0`/`1`).
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param col_names Optional character vector of predictor names.
#' @param compute_ame Logical; compute average marginal effects? Default `TRUE`.
#' @param compute_mem Logical; compute marginal effects at means? Default `FALSE`.
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` with MLE inference, LLR test, marginal effects, and
#'   optional predicted probabilities.
#' @export
so_probit <- function(
  x,
  y,
  ridge = 0.0,
  col_names = NULL,
  compute_ame = TRUE,
  compute_mem = FALSE,
  x_new = NULL
) {
  raw <- rs_reg_fit_probit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(ridge)[1L],
    isTRUE(compute_ame),
    isTRUE(compute_mem),
    col_names,
    as_opt_real_matrix(x_new, "x_new")
  )
  raw$llr_test <- new_so_htest(raw$llr_test)
  raw
}

#' Multinomial Logit MLE via StatOxide
#'
#' Fits multinomial logistic regression (`y_classes` coded `0..(K-1)` with class
#' `0` as reference baseline) via `so_reg::MultinomialLogit`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y_classes Non-negative integer class labels in `0..(K-1)`.
#' @param n_classes Optional positive integer class count `K` (inferred when `NULL`).
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` with `(p x (K-1))` coefficient/SE/z/p matrices,
#'   covariance, log-likelihood, McFadden R2, and optional predicted probability
#'   matrix.
#' @export
so_mnlogit <- function(x, y_classes, n_classes = NULL, ridge = 0.0, x_new = NULL) {
  rs_reg_fit_mnlogit(
    ensure_real_matrix(x, "x"),
    y_classes,
    as.double(ridge)[1L],
    as_opt_int(n_classes, "n_classes"),
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' Cumulative Ordered Logit / Probit MLE via StatOxide
#'
#' Fits cumulative ordinal regression (`y_levels` coded `0..(K-1)`, no intercept
#' column in `x`) via `so_reg::OrderedModel`.
#'
#' @param x Numeric predictor matrix (`n x p`, excluding intercept).
#' @param y_levels Non-negative integer ordinal levels in `0..(K-1)`.
#' @param link Cumulative link: `"logit"` (default) or `"probit"`.
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param x_new Optional numeric prediction matrix.
#' @returns A named `list` containing slope coefficients, cutpoints, SEs,
#'   covariance, log-likelihood, and optional predicted class probabilities.
#' @export
so_ordered <- function(x, y_levels, link = c("logit", "probit"), ridge = 0.0, x_new = NULL) {
  link <- match.arg(link)
  rs_reg_fit_ordered(
    ensure_real_matrix(x, "x"),
    y_levels,
    link,
    as.double(ridge)[1L],
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' Negative Binomial (NB2) Count Regression MLE via StatOxide
#'
#' Jointly estimates log-link regression coefficients and NB2 overdispersion
#' `alpha` via `so_reg::NegBinModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Non-negative count response vector.
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` with coefficients, `alpha`, SEs, covariance,
#'   log-likelihood, AIC/BIC, and optional predicted means.
#' @export
so_negbin <- function(x, y, ridge = 0.0, x_new = NULL) {
  rs_reg_fit_negbin(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(ridge)[1L],
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' Zero-Inflated Poisson (ZIP) Count Regression via StatOxide
#'
#' Fits Zero-Inflated Poisson MLE with Vuong test via `so_reg::ZeroInflatedModel`.
#'
#' @param x_count Numeric count-stage design matrix (`n x p`).
#' @param y Non-negative count response vector of length `n`.
#' @param x_inflate Optional zero-inflation design matrix (defaults to `x_count`).
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param x_new Optional prediction matrix for the count stage.
#' @param x_inflate_new Optional prediction matrix for the zero-inflation stage.
#' @returns A named `list` with count & inflation coefficients, SEs, Vuong test,
#'   and optional predicted means.
#' @export
so_zip <- function(
  x_count,
  y,
  x_inflate = NULL,
  ridge = 0.0,
  x_new = NULL,
  x_inflate_new = NULL
) {
  rs_reg_fit_zero_inflated(
    ensure_real_matrix(x_count, "x_count"),
    ensure_real_vec(y, "y"),
    "zip",
    as.double(ridge)[1L],
    as_opt_real_matrix(x_inflate, "x_inflate"),
    as_opt_real_matrix(x_new, "x_new"),
    as_opt_real_matrix(x_inflate_new, "x_inflate_new")
  )
}

#' Zero-Inflated Negative Binomial (ZINB) Count Regression via StatOxide
#'
#' Fits Zero-Inflated NB2 MLE with Vuong test via `so_reg::ZeroInflatedModel`.
#'
#' @param x_count Numeric count-stage design matrix (`n x p`).
#' @param y Non-negative count response vector of length `n`.
#' @param x_inflate Optional zero-inflation design matrix (defaults to `x_count`).
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param x_new Optional prediction matrix for the count stage.
#' @param x_inflate_new Optional prediction matrix for the zero-inflation stage.
#' @returns A named `list` with count & inflation coefficients, NB2 `alpha`, SEs,
#'   Vuong test, and optional predicted means.
#' @export
so_zinb <- function(
  x_count,
  y,
  x_inflate = NULL,
  ridge = 0.0,
  x_new = NULL,
  x_inflate_new = NULL
) {
  rs_reg_fit_zero_inflated(
    ensure_real_matrix(x_count, "x_count"),
    ensure_real_vec(y, "y"),
    "zinb",
    as.double(ridge)[1L],
    as_opt_real_matrix(x_inflate, "x_inflate"),
    as_opt_real_matrix(x_new, "x_new"),
    as_opt_real_matrix(x_inflate_new, "x_inflate_new")
  )
}

#' Two-Part Hurdle Count Regression via StatOxide
#'
#' Fits a binary hurdle logit stage plus zero-truncated Poisson or NB2 positive
#' count model via `so_reg::HurdleModel`.
#'
#' @param x_count Numeric count-stage design matrix (`n x p`).
#' @param y Non-negative count response vector of length `n`.
#' @param x_zero Optional binary hurdle design matrix (defaults to `x_count`).
#' @param kind Positive count family: `"poisson"` (default) or `"negbin"`.
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param x_new Optional prediction matrix for the count stage.
#' @param x_zero_new Optional prediction matrix for the hurdle stage.
#' @returns A named `list` containing `zero_stage`, `count_coefs`,
#'   `count_std_errors`, `alpha`, combined log-likelihood, AIC/BIC, and optional
#'   predicted means.
#' @export
so_hurdle <- function(
  x_count,
  y,
  x_zero = NULL,
  kind = c("poisson", "negbin"),
  ridge = 0.0,
  x_new = NULL,
  x_zero_new = NULL
) {
  kind <- match.arg(kind)
  rs_reg_fit_hurdle(
    ensure_real_matrix(x_count, "x_count"),
    ensure_real_vec(y, "y"),
    kind,
    as.double(ridge)[1L],
    as_opt_real_matrix(x_zero, "x_zero"),
    as_opt_real_matrix(x_new, "x_new"),
    as_opt_real_matrix(x_zero_new, "x_zero_new")
  )
}

#' Tobit Censored Regression MLE via StatOxide
#'
#' Fits left-, right-, or two-sided censored Tobit regression using Olsen's
#' globally concave reparameterization via `so_reg::TobitModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric censored response vector of length `n`.
#' @param lower_bound Optional lower censoring threshold (e.g. `0.0`).
#' @param upper_bound Optional upper censoring threshold.
#' @param ridge Optional non-negative L2 stabilization ridge (default `0.0`).
#' @param x_new Optional prediction matrix for latent expectations `X beta`.
#' @returns A named `list` with coefficients, `sigma`, SEs, censoring counts,
#'   log-likelihood, AIC/BIC, and optional latent predictions.
#' @export
so_tobit <- function(
  x,
  y,
  lower_bound = NULL,
  upper_bound = NULL,
  ridge = 0.0,
  x_new = NULL
) {
  rs_reg_fit_tobit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(ridge)[1L],
    as_opt_real(lower_bound, "lower_bound"),
    as_opt_real(upper_bound, "upper_bound"),
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' Heckman Two-Step Sample-Selection Model via StatOxide
#'
#' Estimates the Heckman (1979) two-step selection model with Greene (1981)
#' heteroskedasticity- and first-stage-corrected standard errors via
#' `so_reg::HeckmanTwoStep`.
#'
#' @param x_outcome Numeric outcome-equation design matrix (`n x p`).
#' @param z_select Numeric selection-equation design matrix (`n x q`).
#' @param y_outcome Numeric outcome vector of length `n` (finite values on
#'   selected rows; arbitrary finite placeholders on unselected rows).
#' @param selected Binary (`logical` or `0`/`1`) selection indicator of length `n`.
#' @param col_names Optional character vector of outcome predictor names.
#' @returns A named `list` with `beta`, `lambda_coef`, `sigma`, `rho`, `gamma`,
#'   corrected `vcov`/`std_errors`, `inverse_mills_ratio`, and summary.
#' @export
so_heckman <- function(x_outcome, z_select, y_outcome, selected, col_names = NULL) {
  rs_reg_fit_heckman(
    ensure_real_matrix(x_outcome, "x_outcome"),
    ensure_real_matrix(z_select, "z_select"),
    ensure_real_vec(y_outcome, "y_outcome"),
    selected,
    col_names
  )
}

# ============================================================================
# 5. Robust & Quantile Regression
# ============================================================================

#' Robust Linear Model (RLM) M-Estimator via StatOxide
#'
#' Fits Huber, Tukey biweight, Andrews wave, Hampel, or Ramsay M-estimation with
#' H1/H2/H3 asymptotic covariance via `so_reg::RlmModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param norm Robust loss norm: `"huber"` (default), `"tukey"`, `"andrews"`,
#'   `"hampel"`, or `"ramsay"`.
#' @param cov_type Asymptotic covariance estimator: `"h1"` (default), `"h2"`, or
#'   `"h3"`.
#' @param scale_estimator Robust scale estimator: `"mad"` (default) or
#'   `"huber_proposal2"`.
#' @param update_scale Logical; re-estimate scale at each IRLS step? Default `TRUE`.
#' @param tuning Optional numeric tuning constant overriding the norm's default.
#' @param max_iter Positive integer maximum IRLS iterations (default `100L`).
#' @param tol Positive numeric convergence tolerance (default `1e-8`).
#' @param col_names Optional character vector of predictor names.
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` with robust coefficients, SEs, scale, IRLS weights,
#'   fitted values, residuals, and optional predictions.
#' @export
so_rlm <- function(
  x,
  y,
  norm = "huber",
  cov_type = c("h1", "h2", "h3"),
  scale_estimator = c("mad", "huber_proposal2"),
  update_scale = TRUE,
  tuning = NULL,
  max_iter = 100L,
  tol = 1e-8,
  col_names = NULL,
  x_new = NULL
) {
  cov_type <- match.arg(cov_type)
  scale_estimator <- match.arg(scale_estimator)
  rs_reg_fit_rlm(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.character(norm)[1L],
    cov_type,
    scale_estimator,
    isTRUE(update_scale),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as_opt_real(tuning, "tuning"),
    col_names,
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' High-Breakdown Yohai MM-Estimator via StatOxide
#'
#' Fits an MM-estimator (S-estimation initialization + Tukey biweight
#' redescending M-refinement) via `so_reg::MmEstimator`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @param col_names Optional character vector of predictor names.
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` matching [so_rlm()].
#' @export
so_mm <- function(x, y, seed = 42L, col_names = NULL, x_new = NULL) {
  rs_reg_fit_mm(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(seed)[1L],
    col_names,
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' 1D Theil-Sen Median-Slope Estimator via StatOxide
#'
#' Computes the Theil-Sen nonparametric median slope, intercept, and Sen (1968)
#' confidence interval via `so_reg::theil_sen_1d`.
#'
#' @param x Numeric predictor vector.
#' @param y Numeric response vector of the same length.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns A named `list(slope, intercept, slope_conf_int, n_pairs)`.
#' @export
so_theil_sen_1d <- function(x, y, alpha = 0.05) {
  rs_reg_theil_sen_1d(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(alpha)[1L]
  )
}

#' Linear Quantile Regression via StatOxide
#'
#' Fits conditional quantile regression at level `tau in (0, 1)` using the
#' Portnoy-Koenker interior-point LP solver with Powell kernel or bootstrap SEs
#' via `so_reg::QuantRegModel`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param tau Quantile level strictly in `(0, 1)` (default `0.5`).
#' @param se_method Standard error estimator: `"powell"` (default) or `"bootstrap"`.
#' @param n_boot Positive integer bootstrap replications when
#'   `se_method = "bootstrap"` (default `200L`).
#' @param seed Non-negative integer seed for bootstrap SEs (default `42L`).
#' @param tol Positive numeric IPM convergence tolerance (default `1e-10`).
#' @param max_iter Positive integer maximum IPM iterations (default `200L`).
#' @param col_names Optional character vector of predictor names.
#' @param x_new Optional numeric prediction design matrix.
#' @returns A named `list` with quantile coefficients, SEs, check loss,
#'   pseudo-R2, fitted values, residuals, and optional predictions.
#' @export
so_quantreg <- function(
  x,
  y,
  tau = 0.5,
  se_method = c("powell", "bootstrap"),
  n_boot = 200L,
  seed = 42L,
  tol = 1e-10,
  max_iter = 200L,
  col_names = NULL,
  x_new = NULL
) {
  se_method <- match.arg(se_method)
  rs_reg_fit_quantreg(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(tau)[1L],
    se_method,
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    as.double(tol)[1L],
    as.integer(max_iter)[1L],
    col_names,
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' Multi-Quantile Linear Regression via StatOxide
#'
#' Fits quantile regression simultaneously across multiple quantile levels `taus`
#' via `so_reg::QuantRegModel::fit_multi`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param taus Numeric vector of quantile levels in `(0, 1)`.
#' @param se_method Standard error estimator: `"powell"` (default) or `"bootstrap"`.
#' @param n_boot Positive integer bootstrap replications (default `200L`).
#' @param seed Non-negative integer seed (default `42L`).
#' @param tol Positive numeric IPM tolerance (default `1e-10`).
#' @param max_iter Positive integer maximum IPM iterations (default `200L`).
#' @param col_names Optional character vector of predictor names.
#' @param x_new Optional numeric prediction design matrix.
#' @returns A `list` of quantile regression fit lists matching `taus`.
#' @export
so_quantreg_multi <- function(
  x,
  y,
  taus,
  se_method = c("powell", "bootstrap"),
  n_boot = 200L,
  seed = 42L,
  tol = 1e-10,
  max_iter = 200L,
  col_names = NULL,
  x_new = NULL
) {
  se_method <- match.arg(se_method)
  rs_reg_fit_quantreg_multi(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_real_vec(taus, "taus"),
    se_method,
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    as.double(tol)[1L],
    as.integer(max_iter)[1L],
    col_names,
    as_opt_real_matrix(x_new, "x_new")
  )
}

# ============================================================================
# 6. Mixed-Effects Models (LMM & GLMM)
# ============================================================================

#' Linear Mixed-Effects Model (LMM) via StatOxide
#'
#' Fits linear mixed-effects models by profiled REML or ML via
#' `so_reg::LmmModel`, returning fixed effects, random-effect covariance,
#' BLUPs, ICC, and Nakagawa marginal/conditional R2.
#'
#' @param x Numeric fixed-effects design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param z Numeric random-effects design matrix (`n x q`) or length-`n` vector
#'   (e.g. `rep(1, n)` for random intercepts).
#' @param groups Grouping vector of length `n`.
#' @param reml Logical; use REML (`TRUE`, default) or ML (`FALSE`)?
#' @param col_names Optional character vector of fixed-effect names.
#' @returns A named `list` containing `beta`, `vcov_beta`, `random_cov`,
#'   `sigma2`, `blups`, `icc`, `r2_marginal`, `r2_conditional`, and diagnostics.
#' @export
so_lmm <- function(x, y, z, groups, reml = TRUE, col_names = NULL) {
  rs_reg_fit_lmm(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_design_mat_or_vec(z, "z"),
    groups,
    isTRUE(reml),
    col_names
  )
}

#' Random-Intercept Generalized Linear Mixed Model (GLMM) via StatOxide
#'
#' Fits Binomial or Poisson random-intercept GLMMs via Laplace (`n_agq = 1`) or
#' adaptive Gauss-Hermite quadrature (`n_agq > 1`) in `so_reg::GlmmModel`.
#'
#' @param x Numeric fixed-effects design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param groups Grouping vector of length `n`.
#' @param family GLMM response family: `"binomial"` (default) or `"poisson"`.
#' @param n_agq Positive integer number of adaptive Gauss-Hermite quadrature
#'   nodes (`1L` = Laplace approximation, default `1L`).
#' @param col_names Optional character vector of fixed-effect names.
#' @returns A named `list` containing `beta`, `tau`, `tau2`, `blups`, `vcov`,
#'   `std_errors`, log-likelihood, AIC/BIC, and summary.
#' @export
so_glmm <- function(
  x,
  y,
  groups,
  family = c("binomial", "poisson"),
  n_agq = 1L,
  col_names = NULL
) {
  family <- match.arg(family)
  rs_reg_fit_glmm(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    groups,
    family,
    as.integer(n_agq)[1L],
    col_names
  )
}

# ============================================================================
# 7. Penalized & Debiased High-Dimensional Inference
# ============================================================================

#' Cross-Validated Ridge Regression (GCV / LOOCV) via StatOxide
#'
#' Selects optimal Ridge penalty `lambda` via exact SVD-cached GCV or LOOCV
#' (with optional non-negativity constraint) via `so_reg::RidgeModel::fit_cv_with_options`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param lambdas Optional candidate numeric penalty grid.
#' @param criterion Selection criterion: `"gcv"` (default) or `"loocv"`.
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param non_negative Logical; constrain slope coefficients `beta >= 0`?
#'   Default `FALSE`.
#' @returns A named `list` containing `best_lambda`, `intercept`, `coefficients`,
#'   `gcv`, `loocv`, `lambdas`, `scores`, and `effective_dfs`.
#' @export
so_ridge_cv <- function(
  x,
  y,
  lambdas = NULL,
  criterion = c("gcv", "loocv"),
  fit_intercept = TRUE,
  non_negative = FALSE
) {
  criterion <- match.arg(criterion)
  rs_reg_fit_ridge_cv(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    criterion,
    isTRUE(fit_intercept),
    isTRUE(non_negative),
    as_opt_real_vec(lambdas, "lambdas")
  )
}

#' Gram-Matrix Ridge Regression Solver via StatOxide
#'
#' Solves Ridge (or non-negative Ridge) directly from `p x p` sufficient
#' statistics `(xtx, xty, n)` via `so_reg::solve_ridge_gram`.
#'
#' @param xtx Numeric `p x p` Gram matrix `X'X`.
#' @param xty Numeric length-`p` cross-product vector `X'y`.
#' @param n Positive integer sample size.
#' @param lambda Non-negative L2 penalty scalar.
#' @param x_mean Optional length-`p` predictor means for intercept centering.
#' @param y_mean Optional scalar response mean for intercept centering.
#' @param non_negative Logical; constrain coefficients `beta >= 0`? Default `FALSE`.
#' @returns A named `list(intercept, coefficients, lambda, effective_df,
#'   converged, iterations)`.
#' @export
so_solve_ridge_gram <- function(
  xtx,
  xty,
  n,
  lambda,
  x_mean = NULL,
  y_mean = NULL,
  non_negative = FALSE
) {
  rs_reg_solve_ridge_gram(
    ensure_real_matrix(xtx, "xtx"),
    ensure_real_vec(xty, "xty"),
    as.integer(n)[1L],
    as.double(lambda)[1L],
    isTRUE(non_negative),
    as_opt_real_vec(x_mean, "x_mean"),
    as_opt_real(y_mean, "y_mean")
  )
}

#' Gram-Matrix Ridge Regularization Path Solver via StatOxide
#'
#' Solves a Ridge regularization path across `lambdas` directly from `p x p`
#' sufficient statistics `(xtx, xty, n)` via `so_reg::solve_ridge_gram_path`.
#'
#' @param xtx Numeric `p x p` Gram matrix `X'X`.
#' @param xty Numeric length-`p` cross-product vector `X'y`.
#' @param n Positive integer sample size.
#' @param lambdas Numeric vector of non-negative penalty values.
#' @param x_mean Optional length-`p` predictor means for intercept centering.
#' @param y_mean Optional scalar response mean for intercept centering.
#' @param non_negative Logical; constrain coefficients `beta >= 0`? Default `FALSE`.
#' @returns A named `list(lambdas, intercepts, coefficients, effective_dfs,
#'   converged, iterations)`.
#' @export
so_solve_ridge_gram_path <- function(
  xtx,
  xty,
  n,
  lambdas,
  x_mean = NULL,
  y_mean = NULL,
  non_negative = FALSE
) {
  rs_reg_solve_ridge_gram_path(
    ensure_real_matrix(xtx, "xtx"),
    ensure_real_vec(xty, "xty"),
    as.integer(n)[1L],
    ensure_real_vec(lambdas, "lambdas"),
    isTRUE(non_negative),
    as_opt_real_vec(x_mean, "x_mean"),
    as_opt_real(y_mean, "y_mean")
  )
}

#' K-Fold Cross-Validated ElasticNet / Lasso via StatOxide
#'
#' Runs warm-started K-fold CV returning `lambda_min`, `lambda_1se`, and
#' corresponding fits via `so_reg::ElasticNetModel::fit_cv`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param lambdas Optional descending candidate penalty grid.
#' @param alpha L1/L2 mixing parameter in `[0, 1]` (default `1.0`).
#' @param n_folds Positive integer number of CV folds (default `5L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param non_negative Logical; constrain coefficients `beta >= 0`? Default `FALSE`.
#' @param tol Positive numeric coordinate-descent tolerance (default `1e-10`).
#' @param max_iter Positive integer maximum CD iterations (default `10000L`).
#' @returns A named `list(lambda_min, lambda_1se, lambdas, cv_mse, cv_se,
#'   intercept_min, coef_min, intercept_1se, coef_1se)`.
#' @export
so_elastic_net_cv <- function(
  x,
  y,
  lambdas = NULL,
  alpha = 1.0,
  n_folds = 5L,
  seed = 42L,
  fit_intercept = TRUE,
  non_negative = FALSE,
  tol = 1e-10,
  max_iter = 10000L
) {
  rs_reg_fit_elastic_net_cv(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(alpha)[1L],
    as.integer(n_folds)[1L],
    as.integer(seed)[1L],
    isTRUE(fit_intercept),
    isTRUE(non_negative),
    as.double(tol)[1L],
    as.integer(max_iter)[1L],
    as_opt_real_vec(lambdas, "lambdas")
  )
}

#' ElasticNet-Penalized Logistic Regression via StatOxide
#'
#' Fits L1/L2-penalized binary logistic regression via proximal Newton-IRLS in
#' `so_reg::PenalizedLogitModel`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary numeric response vector (`0`/`1`).
#' @param lambda Non-negative penalty strength.
#' @param alpha L1/L2 mixing parameter in `[0, 1]` (default `1.0`).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param max_iter Positive integer maximum iterations (default `100L`).
#' @param tol Positive numeric convergence tolerance (default `1e-8`).
#' @param x_new Optional numeric prediction matrix.
#' @returns A named `list(intercept, coefficients, lambda, alpha, objective,
#'   log_likelihood, iterations, converged, predicted_proba)`.
#' @export
so_penalized_logit <- function(
  x,
  y,
  lambda,
  alpha = 1.0,
  fit_intercept = TRUE,
  max_iter = 100L,
  tol = 1e-8,
  x_new = NULL
) {
  rs_reg_fit_penalized_logit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(lambda)[1L],
    as.double(alpha)[1L],
    isTRUE(fit_intercept),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as_opt_real_matrix(x_new, "x_new")
  )
}

#' Debiased (Desparsified) Lasso Inference via StatOxide
#'
#' Computes Javanmard-Montanari / van de Geer debiased Lasso point estimates,
#' precision matrix, valid post-selection standard errors, and confidence
#' intervals via `so_reg::DebiasedLasso`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param fit_intercept Logical; center predictors and response? Default `TRUE`.
#' @param lambda_init Optional positive initial Lasso penalty.
#' @param lambda_nodewise Optional positive nodewise Lasso penalty.
#' @param n_folds Positive integer CV folds for automatic tuning (default `5L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param col_names Optional character vector of predictor names.
#' @returns A named `list` containing debiased coefficients, initial Lasso
#'   coefficients, precision matrix, covariance, SEs, p-values, CIs, and summary.
#' @export
so_debiased_lasso <- function(
  x,
  y,
  fit_intercept = TRUE,
  lambda_init = NULL,
  lambda_nodewise = NULL,
  n_folds = 5L,
  seed = 42L,
  alpha = 0.05,
  col_names = NULL
) {
  rs_reg_fit_debiased_lasso(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    isTRUE(fit_intercept),
    as.integer(n_folds)[1L],
    as.integer(seed)[1L],
    as.double(alpha)[1L],
    as_opt_real(lambda_init, "lambda_init"),
    as_opt_real(lambda_nodewise, "lambda_nodewise"),
    col_names
  )
}

# ============================================================================
# 8. Nonparametric & GAM Smoothers
# ============================================================================

#' Cleveland (1979) LOWESS Scatterplot Smoother via StatOxide
#'
#' Computes locally weighted polynomial scatterplot smoothing with tricube
#' kernel and biweight robustness iterations via `so_reg::lowess`.
#'
#' @param x Numeric predictor vector.
#' @param y Numeric response vector of the same length.
#' @param frac Smoothing span fraction in `(0, 1]` (default `2/3`).
#' @param iters Non-negative integer robustness iterations (default `3L`).
#' @param degree Local polynomial degree (`1L` or `2L`, default `1L`).
#' @returns A named `list(fitted, robustness_weights, frac, iters, degree)`.
#' @export
so_lowess <- function(x, y, frac = 2 / 3, iters = 3L, degree = 1L) {
  rs_reg_lowess(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(frac)[1L],
    as.integer(iters)[1L],
    as.integer(degree)[1L]
  )
}

#' 1D Nadaraya-Watson / Local Linear Kernel Regression via StatOxide
#'
#' Fits nonparametric kernel regression with automatic LOO-CV bandwidth
#' selection via `so_reg::KernelReg`.
#'
#' @param x Numeric predictor vector.
#' @param y Numeric response vector of the same length.
#' @param x_eval Optional numeric evaluation grid.
#' @param kind Estimator kind: `"local_linear"` (default) or `"nadaraya_watson"`.
#' @param kernel Smoothing kernel: `"gaussian"` (default), `"epanechnikov"`, or
#'   `"tricube"`.
#' @param bandwidth Optional positive bandwidth (selected via LOO-CV when `NULL`).
#' @returns A named `list(kind, kernel, bandwidth, loocv_mse, fitted, predicted)`.
#' @export
so_kernel_reg <- function(
  x,
  y,
  x_eval = NULL,
  kind = c("local_linear", "nadaraya_watson"),
  kernel = c("gaussian", "epanechnikov", "tricube"),
  bandwidth = NULL
) {
  kind <- match.arg(kind)
  kernel <- match.arg(kernel)
  rs_reg_fit_kernel_reg(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    kind,
    kernel,
    as_opt_real_vec(x_eval, "x_eval"),
    as_opt_real(bandwidth, "bandwidth")
  )
}

#' Reinsch Cubic Smoothing Spline via StatOxide
#'
#' Fits an `O(n)` cubic smoothing spline with exact Takahashi GCV effective
#' degrees-of-freedom trace via `so_reg::SmoothingSpline`.
#'
#' @param x Numeric predictor vector.
#' @param y Numeric response vector of the same length.
#' @param lambda Optional positive roughness penalty (selected via GCV when `NULL`).
#' @param x_new Optional numeric prediction grid.
#' @returns A named `list(knots, knot_values, second_derivs, lambda,
#'   effective_df, gcv, fitted, predicted)`.
#' @export
so_smoothing_spline <- function(x, y, lambda = NULL, x_new = NULL) {
  rs_reg_fit_smoothing_spline(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    as_opt_real(lambda, "lambda"),
    as_opt_real_vec(x_new, "x_new")
  )
}

#' P-Spline Generalized Additive Model (GAM) via StatOxide
#'
#' Fits an Eilers-Marx P-spline GAM via PIRLS with GCV smoothing parameter
#' selection in `so_reg::GamModel`.
#'
#' @param x_smooths Numeric matrix (`n x S`) of smooth covariates, a single
#'   length-`n` numeric vector, or a `list` of length-`n` numeric vectors.
#' @param y Numeric response vector of length `n`.
#' @param family GLM family name (default `"gaussian"`).
#' @param link Optional link function override.
#' @param n_basis Positive integer number of B-spline basis functions per smooth
#'   (default `10L`).
#' @param degree Non-negative integer B-spline degree (default `3L`).
#' @param lambdas Optional numeric vector of fixed smoothing penalties of length `S`.
#' @param max_iter Positive integer maximum PIRLS iterations (default `100L`).
#' @param tol Positive numeric convergence tolerance (default `1e-8`).
#' @param x_new Optional new smooth covariate matrix/vector/list for prediction.
#' @param link_power Optional numeric exponent when `link = "power"`.
#' @returns A named `list(intercept, smooth_coefs, lambdas, edf_total,
#'   edf_per_smooth, fitted, eta, deviance, gcv, converged, iterations, predicted)`.
#' @export
so_gam <- function(
  x_smooths,
  y,
  family = "gaussian",
  link = NULL,
  n_basis = 10L,
  degree = 3L,
  lambdas = NULL,
  max_iter = 100L,
  tol = 1e-8,
  x_new = NULL,
  link_power = NULL
) {
  fam_spec <- resolve_glm_family_link(family, link)
  x_mat <- ensure_smooth_matrix(x_smooths, "x_smooths")
  xn_mat <- if (is.null(x_new)) NULL else ensure_smooth_matrix(x_new, "x_new")
  rs_reg_fit_gam(
    x_mat,
    ensure_real_vec(y, "y"),
    fam_spec$family,
    as.integer(n_basis)[1L],
    as.integer(degree)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    fam_spec$link,
    as_opt_real_vec(lambdas, "lambdas"),
    xn_mat,
    as_opt_real(link_power, "link_power")
  )
}
