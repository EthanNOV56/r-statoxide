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

# ============================================================================
# 9. Nonlinear Least Squares (NlsModel) & Nonlinear Mixed-Effects (NlmeModel)
# ============================================================================

#' Nonlinear Least Squares (NLS) Regression via StatOxide
#'
#' Fits nonlinear least squares `y_i = fn(x, theta)_i + e_i` using fused
#' Levenberg-Marquardt globalization and Bates-Watts QR Gauss-Newton polish in
#' `so_reg::NlsModel`, with optional analytical Jacobian `jac`, observation
#' weights, box constraints, HC0-HC4 sandwich VCOVs, Delta-method prediction
#' intervals, and exact Bates-Watts profile-t confidence intervals.
#'
#' @param x Numeric predictor matrix (`n x d`) or vector of length `n`.
#' @param y Numeric response vector of length `n`.
#' @param fn R function `function(x, theta)` returning a length-`n` numeric vector.
#' @param start Numeric vector of initial parameter values of length `p`.
#' @param jac Optional analytical Jacobian `function(x, theta)` returning an
#'   `n x p` numeric matrix. When `NULL`, scale-adaptive central finite
#'   differences are used.
#' @param weights Optional strictly positive observation weights vector.
#' @param vcov Covariance estimator: `"OLS"` (default) or `"HC0"`-`"HC4"`.
#' @param lower Optional numeric lower box bounds (length `1` or `p`; `-Inf` for
#'   unbounded).
#' @param upper Optional numeric upper box bounds (length `1` or `p`; `+Inf` for
#'   unbounded).
#' @param max_iter Positive integer maximum Stage-1 optimizer iterations (default `300L`).
#' @param conv_tol Positive Bates-Watts relative-offset tolerance (default `1e-8`).
#' @param max_gn_iter Non-negative integer maximum Stage-2 Gauss-Newton polish
#'   iterations (default `50L`).
#' @param alpha Significance level in `(0, 1)` for confidence intervals (default `0.05`).
#' @param param_names Optional character vector of parameter names.
#' @returns An S3 object of class `c("so_nls", "list")` supporting `print()`,
#'   `summary()`, `coef()`, `predict()`, and [so_nls_profile_ci()].
#' @export
so_nls <- function(
  x,
  y,
  fn,
  start,
  jac = NULL,
  weights = NULL,
  vcov = "OLS",
  lower = NULL,
  upper = NULL,
  max_iter = 300L,
  conv_tol = 1e-8,
  max_gn_iter = 50L,
  alpha = 0.05,
  param_names = NULL
) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function(x, theta).", call. = FALSE)
  }
  if (!is.null(jac) && !is.function(jac)) {
    stop("`jac` must be an R function(x, theta) or NULL.", call. = FALSE)
  }
  x_mat <- ensure_design_mat_or_vec(x, "x")
  y_vec <- ensure_real_vec(y, "y")
  th0 <- ensure_real_vec(start, "start")
  handle <- NlsHandle$fit(
    x_mat,
    y_vec,
    fn,
    th0,
    ensure_scalar_chr(vcov, "vcov"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(conv_tol, "conv_tol"),
    ensure_scalar_int(max_gn_iter, "max_gn_iter"),
    ensure_scalar_real(alpha, "alpha"),
    jac,
    as_opt_real_vec(weights, "weights"),
    as_opt_real_vec(lower, "lower"),
    as_opt_real_vec(upper, "upper"),
    as_opt_chr_vec(param_names, "param_names")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$.fn <- fn
  out$.jac <- jac
  out$.x <- x_mat
  out$.y <- y_vec
  out$call <- match.call()
  class(out) <- c("so_nls", "list")
  out
}

#' Bates-Watts Profile-t Confidence Intervals for StatOxide NLS Fits
#'
#' Computes exact Bates & Watts (1988) profile-t confidence intervals for every
#' parameter in an [so_nls()] model via `so_reg::NlsFit::profile_confint`.
#'
#' @param object An `"so_nls"` object returned by [so_nls()].
#' @param level Nominal coverage probability in `(0, 1)` (default `0.95`).
#' @returns A `data.frame` with columns `param_name`, `lower`, `upper`, `level`,
#'   `unbounded_lower`, and `unbounded_upper`.
#' @export
so_nls_profile_ci <- function(object, level = 0.95) {
  if (!inherits(object, "so_nls")) {
    stop("`object` must be an 'so_nls' fit returned by `so_nls()`.", call. = FALSE)
  }
  alpha <- 1.0 - ensure_scalar_real(level, "level")
  raw <- object$.handle$profile_confint(
    object$.x,
    object$.y,
    object$.fn,
    alpha,
    object$.jac
  )
  as.data.frame(raw, stringsAsFactors = FALSE)
}

#' @export
print.so_nls <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_nls <- function(object, ...) {
  cat(object$summary, "\n", sep = "")
  invisible(object)
}

#' @export
coef.so_nls <- function(object, ...) {
  object$params
}

#' @export
predict.so_nls <- function(
  object,
  newdata,
  se_fit = FALSE,
  weights_new = NULL,
  level = 0.95,
  ...
) {
  x_new <- ensure_design_mat_or_vec(newdata, "newdata")
  alpha <- 1.0 - ensure_scalar_real(level, "level")
  object$.handle$predict(
    x_new,
    object$.fn,
    ensure_scalar_bool(se_fit, "se_fit"),
    alpha,
    object$.jac,
    as_opt_real_vec(weights_new, "weights_new")
  )
}

#' Nonlinear Mixed-Effects Model (NLME) via StatOxide
#'
#' Fits nonlinear mixed-effects models `y_{gj} = fn(x_g, beta, b_g)_j + e_{gj}`
#' by Lindstrom-Bates alternating PNLS + linearized LME (`method = "lindstrom_bates"`)
#' or direct profiled Gauss-Newton Laplace marginal likelihood (`method = "laplace"`)
#' via `so_reg::NlmeModel`.
#'
#' @param x Numeric predictor matrix (`n x d`) or vector of length `n`.
#' @param y Numeric response vector of length `n`.
#' @param groups Grouping vector of length `n`.
#' @param fn R function `function(x, beta, b)` returning a length-`nrow(x)` numeric vector.
#' @param beta_init Numeric vector of initial fixed-effect values of length `p`.
#' @param q_random Positive integer number of random effects per group.
#' @param jac Optional analytical Jacobian `function(x, beta, b)` returning
#'   `list(x_jac = matrix(ng, p), z_jac = matrix(ng, q))`.
#' @param method Estimation method: `"lindstrom_bates"` (default) or `"laplace"`.
#' @param reml Logical; use REML (`TRUE`, default) or ML (`FALSE`) during the
#'   linearized LME step (ignored for `"laplace"`).
#' @param cov_structure Random-effects covariance structure: `"unstructured"`
#'   (default), `"diagonal"`, `"compound_symmetry"`, `"compound_symmetry_het"`,
#'   `"ar1"`, `"ornstein_uhlenbeck"`, `"toeplitz"`, or `"reduced_rank"`.
#' @param cov_rank Optional positive integer rank when `cov_structure = "reduced_rank"`.
#' @param time_coords Optional strictly increasing numeric vector of length `q_random`
#'   for `cov_structure = "ornstein_uhlenbeck"`.
#' @param max_iter Positive integer maximum outer iterations (default `50L`).
#' @param pnls_max_iter Positive integer maximum inner PNLS iterations (default `50L`).
#' @param tol Positive relative convergence tolerance (default `1e-6`).
#' @param alpha Significance level in `(0, 1)` for confidence intervals (default `0.05`).
#' @param param_names Optional character vector of fixed-effect names.
#' @returns An S3 object of class `c("so_nlme", "list")` supporting `print()`,
#'   `summary()`, `coef()`, and `predict()`.
#' @export
so_nlme <- function(
  x,
  y,
  groups,
  fn,
  beta_init,
  q_random,
  jac = NULL,
  method = c("lindstrom_bates", "laplace"),
  reml = TRUE,
  cov_structure = "unstructured",
  cov_rank = NULL,
  time_coords = NULL,
  max_iter = 50L,
  pnls_max_iter = 50L,
  tol = 1e-6,
  alpha = 0.05,
  param_names = NULL
) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function(x, beta, b).", call. = FALSE)
  }
  if (!is.null(jac) && !is.function(jac)) {
    stop("`jac` must be an R function(x, beta, b) or NULL.", call. = FALSE)
  }
  method <- match.arg(method)
  x_mat <- ensure_design_mat_or_vec(x, "x")
  handle <- NlmeHandle$fit(
    x_mat,
    ensure_real_vec(y, "y"),
    groups,
    fn,
    ensure_real_vec(beta_init, "beta_init"),
    ensure_scalar_int(q_random, "q_random"),
    method,
    ensure_scalar_bool(reml, "reml"),
    ensure_scalar_chr(cov_structure, "cov_structure"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_int(pnls_max_iter, "pnls_max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(alpha, "alpha"),
    jac,
    as_opt_int(cov_rank, "cov_rank"),
    as_opt_real_vec(time_coords, "time_coords"),
    as_opt_chr_vec(param_names, "param_names")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$.fn <- fn
  out$.jac <- jac
  out$call <- match.call()
  class(out) <- c("so_nlme", "list")
  out
}

#' @export
print.so_nlme <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_nlme <- function(object, ...) {
  cat(object$summary, "\n", sep = "")
  invisible(object)
}

#' @export
coef.so_nlme <- function(object, ...) {
  object$beta
}

#' @export
predict.so_nlme <- function(object, newdata, groups = NULL, ...) {
  x_new <- ensure_design_mat_or_vec(newdata, "newdata")
  if (is.null(groups)) {
    return(object$.handle$predict_fixed(x_new, object$.fn))
  }
  object$.handle$predict_conditional(x_new, groups, object$.fn)
}

# ============================================================================
# 10. GAMLSS Distributional Regression (GamlssModel)
# ============================================================================

normalize_gamlss_param_spec <- function(
  x_param = NULL,
  x_smooth = NULL,
  smooths = NULL,
  link = NULL,
  link_power = NULL,
  include_intercept = TRUE,
  smoothing_method = "reml",
  fixed_lambdas = NULL,
  param_names = NULL
) {
  list(
    x_param = if (is.null(x_param)) NULL else ensure_design_mat_or_vec(x_param, "x_param"),
    x_smooth = if (is.null(x_smooth)) NULL else ensure_smooth_matrix(x_smooth, "x_smooth"),
    smooths = smooths,
    link = as_opt_chr(link, "link"),
    link_power = as_opt_real(link_power, "link_power"),
    include_intercept = ensure_scalar_bool(include_intercept, "include_intercept"),
    smoothing_method = ensure_scalar_chr(smoothing_method, "smoothing_method"),
    fixed_lambdas = as_opt_real_vec(fixed_lambdas, "fixed_lambdas"),
    param_names = as_opt_chr_vec(param_names, "param_names")
  )
}

#' Generalized Additive Models for Location, Scale, and Shape (GAMLSS) via StatOxide
#'
#' Simultaneously models all distributional parameters (`mu`, `sigma`, and `nu`
#' for `student_t`) with parametric designs and penalized additive smooths via
#' Rigby-Stasinopoulos (`"rs"`) or Cole-Green (`"cg"`) backfitting in
#' `so_reg::GamlssModel`.
#'
#' @param y Numeric response vector of length `n`.
#' @param x_mu Optional parametric covariate matrix/vector for `mu`.
#' @param x_sigma Optional parametric covariate matrix/vector for `sigma`.
#' @param x_nu Optional parametric covariate matrix/vector for `nu` (`student_t` only).
#' @param family Distributional family: `"normal"` (default), `"log_normal"`,
#'   `"gamma"`, `"beta"`, `"negbin2"`, or `"student_t"`.
#' @param algorithm Outer backfitting algorithm: `"rs"` (default) or `"cg"`.
#' @param links Optional character vector of link overrides aligned with
#'   distributional parameters (`c(mu, sigma)` or `c(mu, sigma, nu)`).
#' @param x_smooth_mu Optional smooth covariate matrix/vector/list for `mu`.
#' @param x_smooth_sigma Optional smooth covariate matrix/vector/list for `sigma`.
#' @param x_smooth_nu Optional smooth covariate matrix/vector/list for `nu`.
#' @param mu_smooths Optional list of smooth term specs for `mu`.
#' @param sigma_smooths Optional list of smooth term specs for `sigma`.
#' @param nu_smooths Optional list of smooth term specs for `nu`.
#' @param smoothing_method Smoothing parameter selection criterion: `"reml"`
#'   (default), `"ml"`, `"gcv"`, `"ubre"`, or `"fixed"`.
#' @param include_intercept Logical; include intercept in each submodel? Default `TRUE`.
#' @param weights Optional strictly positive prior weights vector.
#' @param max_outer_iter Positive integer maximum outer backfitting cycles (default `100L`).
#' @param max_inner_iter Positive integer maximum inner RS cycles (default `25L`).
#' @param tol Positive relative global-deviance tolerance (default `1e-6`).
#' @param alpha Significance level in `(0, 1)` for confidence intervals (default `0.05`).
#' @param param_specs Optional full list of per-parameter spec lists overriding
#'   the convenience arguments above.
#' @returns An S3 object of class `c("so_gamlss", "list")` supporting `print()`,
#'   `summary()`, `coef()`, `predict()`, [so_gamlss_rq_residuals()], and
#'   [so_gamlss_gaic()].
#' @export
so_gamlss <- function(
  y,
  x_mu = NULL,
  x_sigma = NULL,
  x_nu = NULL,
  family = c("normal", "log_normal", "gamma", "beta", "negbin2", "student_t"),
  algorithm = c("rs", "cg"),
  links = NULL,
  x_smooth_mu = NULL,
  x_smooth_sigma = NULL,
  x_smooth_nu = NULL,
  mu_smooths = NULL,
  sigma_smooths = NULL,
  nu_smooths = NULL,
  smoothing_method = c("reml", "ml", "gcv", "ubre", "fixed"),
  include_intercept = TRUE,
  weights = NULL,
  max_outer_iter = 100L,
  max_inner_iter = 25L,
  tol = 1e-6,
  alpha = 0.05,
  param_specs = NULL
) {
  family <- match.arg(family)
  algorithm <- match.arg(algorithm)
  smoothing_method <- match.arg(smoothing_method)
  k_fam <- if (family == "student_t") 3L else 2L

  if (is.null(param_specs)) {
    link_vec <- if (is.null(links)) rep(NA_character_, k_fam) else as.character(links)
    if (length(link_vec) != k_fam) {
      stop(sprintf("`links` must have length %d for family '%s'.", k_fam, family), call. = FALSE)
    }
    get_lk <- function(i) if (is.na(link_vec[i]) || !nzchar(link_vec[i])) NULL else link_vec[i]
    param_specs <- list(
      normalize_gamlss_param_spec(
        x_param = x_mu,
        x_smooth = x_smooth_mu,
        smooths = mu_smooths,
        link = get_lk(1L),
        include_intercept = include_intercept,
        smoothing_method = smoothing_method
      ),
      normalize_gamlss_param_spec(
        x_param = x_sigma,
        x_smooth = x_smooth_sigma,
        smooths = sigma_smooths,
        link = get_lk(2L),
        include_intercept = include_intercept,
        smoothing_method = smoothing_method
      )
    )
    if (k_fam == 3L) {
      param_specs[[3L]] <- normalize_gamlss_param_spec(
        x_param = x_nu,
        x_smooth = x_smooth_nu,
        smooths = nu_smooths,
        link = get_lk(3L),
        include_intercept = include_intercept,
        smoothing_method = smoothing_method
      )
    }
  } else {
    param_specs <- lapply(param_specs, function(sp) {
      if (!is.null(sp$x_param)) {
        sp$x_param <- ensure_design_mat_or_vec(sp$x_param, "x_param")
      }
      if (!is.null(sp$x_smooth)) {
        sp$x_smooth <- ensure_smooth_matrix(sp$x_smooth, "x_smooth")
      }
      sp
    })
  }

  handle <- GamlssHandle$fit(
    ensure_real_vec(y, "y"),
    param_specs,
    family,
    algorithm,
    ensure_scalar_int(max_outer_iter, "max_outer_iter"),
    ensure_scalar_int(max_inner_iter, "max_inner_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(alpha, "alpha"),
    as_opt_real_vec(weights, "weights")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_gamlss", "list")
  out
}

#' Dunn-Smyth Randomized Quantile Residuals for GAMLSS Fits
#'
#' Computes normalized randomized quantile residuals via
#' `so_reg::GamlssFit::rq_residuals`.
#'
#' @param object An `"so_gamlss"` fit returned by [so_gamlss()].
#' @param y Numeric response vector of length `object$n_obs`.
#' @param seed Optional non-negative integer seed for discrete families
#'   (`NULL` uses deterministic interval midpoints).
#' @returns Numeric vector of quantile residuals.
#' @export
so_gamlss_rq_residuals <- function(object, y, seed = NULL) {
  if (!inherits(object, "so_gamlss")) {
    stop("`object` must be an 'so_gamlss' fit.", call. = FALSE)
  }
  object$.handle$rq_residuals(
    ensure_real_vec(y, "y"),
    as_opt_int(seed, "seed")
  )
}

#' Generalized Akaike Information Criterion (GAIC) for GAMLSS Fits
#'
#' Evaluates `GD + k * edf_total` via `so_reg::GamlssFit::gaic`.
#'
#' @param object An `"so_gamlss"` fit returned by [so_gamlss()].
#' @param k Numeric penalty per effective degree of freedom (default `2.0`).
#' @returns Numeric scalar GAIC value.
#' @export
so_gamlss_gaic <- function(object, k = 2.0) {
  if (!inherits(object, "so_gamlss")) {
    stop("`object` must be an 'so_gamlss' fit.", call. = FALSE)
  }
  object$.handle$gaic(ensure_scalar_real(k, "k"))
}

#' @export
print.so_gamlss <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_gamlss <- function(object, ...) {
  cat(object$summary, "\n", sep = "")
  invisible(object)
}

#' @export
coef.so_gamlss <- function(object, ...) {
  lapply(object$params, function(p) p$coefficients)
}

#' @export
predict.so_gamlss <- function(
  object,
  x_mu = NULL,
  x_sigma = NULL,
  x_nu = NULL,
  x_smooth_mu = NULL,
  x_smooth_sigma = NULL,
  x_smooth_nu = NULL,
  designs = NULL,
  ...
) {
  k_fam <- length(object$params)
  if (is.null(designs)) {
    designs <- list(
      list(
        x_param = if (is.null(x_mu)) NULL else ensure_design_mat_or_vec(x_mu, "x_mu"),
        x_smooth = if (is.null(x_smooth_mu)) NULL else ensure_smooth_matrix(x_smooth_mu, "x_smooth_mu")
      ),
      list(
        x_param = if (is.null(x_sigma)) NULL else ensure_design_mat_or_vec(x_sigma, "x_sigma"),
        x_smooth = if (is.null(x_smooth_sigma)) NULL else ensure_smooth_matrix(x_smooth_sigma, "x_smooth_sigma")
      )
    )
    if (k_fam == 3L) {
      designs[[3L]] <- list(
        x_param = if (is.null(x_nu)) NULL else ensure_design_mat_or_vec(x_nu, "x_nu"),
        x_smooth = if (is.null(x_smooth_nu)) NULL else ensure_smooth_matrix(x_smooth_nu, "x_smooth_nu")
      )
    }
  } else {
    designs <- lapply(designs, function(d) {
      if (!is.null(d$x_param)) {
        d$x_param <- ensure_design_mat_or_vec(d$x_param, "x_param")
      }
      if (!is.null(d$x_smooth)) {
        d$x_smooth <- ensure_smooth_matrix(d$x_smooth, "x_smooth")
      }
      d
    })
  }
  object$.handle$predict_params(designs)
}

# ============================================================================
# 11. Extended Discrete Choice (NestedLogitModel & MixedLogitModel)
# ============================================================================

#' Nested Logit Discrete-Choice Model via StatOxide
#'
#' Fits McFadden's Nested Logit MLE with exact inclusive-value gradients,
#' singleton-nest identifiability guards, Hessian & Huber-White sandwich VCOVs,
#' RUM consistency checks, per-nest Wald IIA diagnostics, and LR test against
#' conditional MNL via `so_reg::NestedLogitModel`.
#'
#' @param x Stacked numeric design matrix of shape `(N * J) x p`.
#' @param choices Length-`N` integer vector of 1-based chosen alternative
#'   indices in `1..J`.
#' @param nests List of integer vectors partitioning `1..J` into disjoint nests.
#' @param single_lambda Logical; constrain all non-singleton nests to share one
#'   common inclusive-value parameter? Default `FALSE`.
#' @param max_iter Positive integer maximum L-BFGS-B iterations (default `400L`).
#' @param grad_tol Positive gradient convergence tolerance (default `1e-9`).
#' @param alpha Significance level in `(0, 1)` for confidence intervals (default `0.05`).
#' @param col_names Optional character vector of utility predictor names.
#' @returns An S3 object of class `c("so_nested_logit", "list")` supporting
#'   `print()`, `summary()`, `coef()`, and `predict()`.
#' @export
so_nested_logit <- function(
  x,
  choices,
  nests,
  single_lambda = FALSE,
  max_iter = 400L,
  grad_tol = 1e-9,
  alpha = 0.05,
  col_names = NULL
) {
  if (!is.list(nests) || length(nests) == 0L) {
    stop("`nests` must be a non-empty list of 1-based integer index vectors.", call. = FALSE)
  }
  nests_int <- lapply(nests, ensure_int_vec, name = "nests")
  handle <- NestedLogitHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_int_vec(choices, "choices"),
    nests_int,
    ensure_scalar_bool(single_lambda, "single_lambda"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(grad_tol, "grad_tol"),
    ensure_scalar_real(alpha, "alpha"),
    as_opt_chr_vec(col_names, "col_names")
  )
  out <- handle$to_list()
  if (!is.null(out$iia_lr_test)) {
    out$iia_lr_test <- new_so_htest(out$iia_lr_test)
  }
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_nested_logit", "list")
  out
}

#' @export
print.so_nested_logit <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_nested_logit <- function(object, ...) {
  cat(object$summary, "\n", sep = "")
  invisible(object)
}

#' @export
coef.so_nested_logit <- function(object, ...) {
  object$params
}

#' @export
predict.so_nested_logit <- function(object, newdata, ...) {
  object$.handle$predict_proba(ensure_real_matrix(newdata, "newdata"))
}

#' Mixed / Random-Parameters Logit Model via StatOxide
#'
#' Fits panel or cross-sectional Mixed Logit via Halton QMC Simulated Maximum
#' Likelihood (`Normal`, `LogNormal`, `Triangular` random tastes, independent or
#' correlated Cholesky covariance), computing individual posterior conditional
#' taste means/SDs, simulated choice probabilities, and Willingness-To-Pay via
#' `so_reg::MixedLogitModel`.
#'
#' @param x_rand Stacked numeric design matrix `(M * J) x p_r` for random taste
#'   coefficients (or vector for `p_r = 1`).
#' @param choices Length-`M` integer vector of 1-based chosen alternative
#'   indices in `1..J`.
#' @param n_alts Positive integer number of alternatives `J >= 2`.
#' @param x_fixed Optional stacked numeric design matrix `(M * J) x p_f` for
#'   fixed (non-random) taste coefficients.
#' @param individual_ids Optional length-`M` panel individual grouping vector.
#' @param random_dists Optional character vector of length `p_r` specifying
#'   mixing distributions (`"normal"`, `"log_normal"`, or `"triangular"`).
#' @param correlated Logical; estimate full correlated Cholesky factor? Default `FALSE`.
#' @param n_draws Positive integer Halton QMC draws per individual (default `200L`).
#' @param drop_init Non-negative integer Halton burn-in draws to drop (default `10L`).
#' @param scramble_seed Optional non-negative integer Cranley-Patterson
#'   scrambling seed (`NULL` for deterministic Halton draws).
#' @param max_iter Positive integer maximum L-BFGS-B iterations (default `400L`).
#' @param grad_tol Positive gradient convergence tolerance (default `1e-7`).
#' @param alpha Significance level in `(0, 1)` for confidence intervals (default `0.05`).
#' @param fixed_names Optional character vector of fixed predictor names.
#' @param rand_names Optional character vector of random predictor names.
#' @returns An S3 object of class `c("so_mixed_logit", "list")` supporting
#'   `print()`, `summary()`, `coef()`, `predict()`, and [so_mixed_logit_wtp()].
#' @export
so_mixed_logit <- function(
  x_rand,
  choices,
  n_alts,
  x_fixed = NULL,
  individual_ids = NULL,
  random_dists = NULL,
  correlated = FALSE,
  n_draws = 200L,
  drop_init = 10L,
  scramble_seed = NULL,
  max_iter = 400L,
  grad_tol = 1e-7,
  alpha = 0.05,
  fixed_names = NULL,
  rand_names = NULL
) {
  handle <- MixedLogitHandle$fit(
    ensure_design_mat_or_vec(x_rand, "x_rand"),
    ensure_int_vec(choices, "choices"),
    ensure_scalar_int(n_alts, "n_alts"),
    ensure_scalar_bool(correlated, "correlated"),
    ensure_scalar_int(n_draws, "n_draws"),
    ensure_scalar_int(drop_init, "drop_init"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(grad_tol, "grad_tol"),
    ensure_scalar_real(alpha, "alpha"),
    if (is.null(x_fixed)) NULL else ensure_design_mat_or_vec(x_fixed, "x_fixed"),
    individual_ids,
    as_opt_chr_vec(random_dists, "random_dists"),
    as_opt_int(scramble_seed, "scramble_seed"),
    as_opt_chr_vec(fixed_names, "fixed_names"),
    as_opt_chr_vec(rand_names, "rand_names")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_mixed_logit", "list")
  out
}

#' Willingness-To-Pay (WTP) Report for Mixed Logit Fits
#'
#' Computes population and individual posterior Willingness-To-Pay ratios relative
#' to a fixed (Delta-method SE) or random (simulated distribution) price
#' coefficient via `so_reg::MixedLogitFit::wtp`.
#'
#' @param object An `"so_mixed_logit"` object returned by [so_mixed_logit()].
#' @param price_index Positive 1-based integer index of the price coefficient
#'   within `fixed_coefs` (when `price_type = "fixed"`) or `random_means` (when
#'   `price_type = "random"`).
#' @param price_type Either `"fixed"` (default) or `"random"`.
#' @returns A named `list(entries = data.frame, individual_wtp = matrix)`.
#' @export
so_mixed_logit_wtp <- function(object, price_index, price_type = c("fixed", "random")) {
  if (!inherits(object, "so_mixed_logit")) {
    stop("`object` must be an 'so_mixed_logit' fit.", call. = FALSE)
  }
  price_type <- match.arg(price_type)
  raw <- object$.handle$wtp(price_type, ensure_scalar_int(price_index, "price_index"))
  raw$entries <- as.data.frame(raw$entries, stringsAsFactors = FALSE)
  raw
}

#' @export
print.so_mixed_logit <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_mixed_logit <- function(object, ...) {
  cat(object$summary, "\n", sep = "")
  invisible(object)
}

#' @export
coef.so_mixed_logit <- function(object, ...) {
  object$params
}

#' @export
predict.so_mixed_logit <- function(object, x_rand_new, x_fixed_new = NULL, ...) {
  object$.handle$predict_proba(
    ensure_design_mat_or_vec(x_rand_new, "x_rand_new"),
    if (is.null(x_fixed_new)) NULL else ensure_design_mat_or_vec(x_fixed_new, "x_fixed_new")
  )
}

# ============================================================================
# 12. Big Additive Models (BamModel)
# ============================================================================

#' Big Additive Model (BAM) via StatOxide
#'
#' Fits `mgcv::bam`-grade Generalized Additive Models using either out-of-core
#' streaming chunked triangular QR (`discrete = FALSE`) or Wood et al. (2017)
#' covariate discretization (`discrete = TRUE`), supporting P-spline (`ps`),
#' thin-plate (`tp`), cyclic cubic (`cc`), tensor product (`te`), tensor
#' interaction (`ti`), and adaptive (`ad`) smooths via `so_reg::BamModel`.
#'
#' @param y Numeric response vector of length `n`.
#' @param x_smooth Optional smooth covariate matrix (`n x d`), vector, or list
#'   of equal-length vectors.
#' @param x_param Optional parametric covariate matrix (`n x p_0`) or vector.
#' @param smooth_terms Optional list of smooth term specs (each a list with
#'   `basis = "ps"|"tp"|"cc"|"te"|"ti"|"ad"`, 1-based `cols`, optional `label`,
#'   `n_basis`/`k`, `degree`, `pen_order`, `m`, `max_knots`, `penalty_basis_k`,
#'   `marginals`, `scale_penalty`). Defaults to a cubic P-spline per column of
#'   `x_smooth`.
#' @param family GLM family name or base R `family` object (default `"gaussian"`).
#' @param link Optional link function override.
#' @param link_power Optional numeric exponent when `link = "power"`.
#' @param method Smoothing parameter selection criterion: `"reml"` (default),
#'   `"ml"`, `"gcv"`, `"ubre"`, or `"fixed"`.
#' @param lambdas Optional numeric vector of fixed or warm-start smoothing penalties.
#' @param include_intercept Logical; prepend a global intercept? Default `TRUE`.
#' @param discrete Logical; use Wood et al. (2017) covariate binning? Default `FALSE`.
#' @param chunk_size Positive integer row chunk size for streaming QR (default `10000L`).
#' @param n_discrete_bins Positive integer max bins for 1D smooths when
#'   `discrete = TRUE` (default `1000L`).
#' @param tensor_marginal_bins Positive integer max marginal bins for tensor
#'   smooths when `discrete = TRUE` (default `100L`).
#' @param weights Optional strictly positive observation weights vector.
#' @param offset Optional numeric linear-predictor offset vector.
#' @param max_iter Positive integer maximum PIRLS/fREML iterations (default `100L`).
#' @param tol Positive convergence tolerance (default `1e-9`).
#' @param alpha Significance level in `(0, 1)` for confidence intervals (default `0.05`).
#' @param param_names Optional character vector of external parametric column names.
#' @returns An S3 object of class `c("so_bam", "list")` supporting `print()`,
#'   `summary()`, `coef()`, `predict()`, and [so_bam_predict_terms()].
#' @export
so_bam <- function(
  y,
  x_smooth = NULL,
  x_param = NULL,
  smooth_terms = NULL,
  family = "gaussian",
  link = NULL,
  link_power = NULL,
  method = c("reml", "ml", "gcv", "ubre", "fixed"),
  lambdas = NULL,
  include_intercept = TRUE,
  discrete = FALSE,
  chunk_size = 10000L,
  n_discrete_bins = 1000L,
  tensor_marginal_bins = 100L,
  weights = NULL,
  offset = NULL,
  max_iter = 100L,
  tol = 1e-9,
  alpha = 0.05,
  param_names = NULL
) {
  method <- match.arg(method)
  fam_spec <- resolve_glm_family_link(family, link)
  xp_mat <- if (is.null(x_param)) NULL else ensure_design_mat_or_vec(x_param, "x_param")
  xs_mat <- if (is.null(x_smooth)) NULL else ensure_smooth_matrix(x_smooth, "x_smooth")
  handle <- BamHandle$fit(
    ensure_real_vec(y, "y"),
    fam_spec$family,
    method,
    ensure_scalar_bool(include_intercept, "include_intercept"),
    ensure_scalar_bool(discrete, "discrete"),
    ensure_scalar_int(chunk_size, "chunk_size"),
    ensure_scalar_int(n_discrete_bins, "n_discrete_bins"),
    ensure_scalar_int(tensor_marginal_bins, "tensor_marginal_bins"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(alpha, "alpha"),
    xp_mat,
    xs_mat,
    smooth_terms,
    fam_spec$link,
    as_opt_real(link_power, "link_power"),
    as_opt_real_vec(lambdas, "lambdas"),
    as_opt_real_vec(weights, "weights"),
    as_opt_real_vec(offset, "offset"),
    as_opt_chr_vec(param_names, "param_names")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_bam", "list")
  out
}

#' Per-Smooth Term Predictions and Bayesian Standard Errors for BAM Fits
#'
#' Evaluates each additive smooth term `f_s(x_smooth_new)` and its pointwise
#' Bayesian standard error via `so_reg::BamFit::predict_terms`.
#'
#' @param object An `"so_bam"` fit returned by [so_bam()].
#' @param x_smooth_new Smooth covariate matrix/vector/list for evaluation.
#' @returns A named `list` of per-smooth `list(term_label, fit, std_errors)`.
#' @export
so_bam_predict_terms <- function(object, x_smooth_new) {
  if (!inherits(object, "so_bam")) {
    stop("`object` must be an 'so_bam' fit.", call. = FALSE)
  }
  object$.handle$predict_terms(ensure_smooth_matrix(x_smooth_new, "x_smooth_new"))
}

#' @export
print.so_bam <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_bam <- function(object, ...) {
  cat(object$summary, "\n", sep = "")
  invisible(object)
}

#' @export
coef.so_bam <- function(object, ...) {
  object$coefficients
}

#' @export
predict.so_bam <- function(
  object,
  x_smooth_new = NULL,
  x_param_new = NULL,
  offset_new = NULL,
  type = c("response", "link"),
  ...
) {
  type <- match.arg(type)
  xp <- if (is.null(x_param_new)) NULL else ensure_design_mat_or_vec(x_param_new, "x_param_new")
  xs <- if (is.null(x_smooth_new)) NULL else ensure_smooth_matrix(x_smooth_new, "x_smooth_new")
  object$.handle$predict(
    identical(type, "response"),
    xp,
    xs,
    as_opt_real_vec(offset_new, "offset_new")
  )
}

# ============================================================================
# 13. High-Dimensional Structured, Nonconvex, Knockoffs & Selective Inference
# ============================================================================

normalize_feature_groups <- function(groups, p, name = "groups") {
  if (is.list(groups)) {
    if (length(groups) == 0L) {
      stop(sprintf("`%s` list must not be empty.", name), call. = FALSE)
    }
    return(lapply(groups, ensure_int_vec, name = name))
  }
  if (length(groups) == p) {
    return(unname(split(seq_len(p), groups)))
  }
  stop(
    sprintf(
      "`%s` must be a list of 1-based feature index vectors or a length-%d group-membership vector.",
      name,
      p
    ),
    call. = FALSE
  )
}

#' Exact O(n) 1D Fused Lasso Signal Approximator (FLSA) via StatOxide
#'
#' Solves `argmin_b 0.5 * ||y - b||_2^2 + lambda_1 ||b||_1 + lambda_2 sum |b_{k+1} - b_k|`
#' using Condat's exact taut-string DP algorithm followed by soft-thresholding
#' via `so_reg::flsa_1d`.
#'
#' @param y Numeric signal vector.
#' @param lambda_1 Non-negative L1 sparsity penalty (default `0.0`).
#' @param lambda_2 Non-negative 1D total-variation fusion penalty (default `0.1`).
#' @returns Numeric vector of denoised signal estimates.
#' @export
so_flsa_1d <- function(y, lambda_1 = 0.0, lambda_2 = 0.1) {
  rs_reg_flsa_1d(
    ensure_real_vec(y, "y"),
    ensure_scalar_real(lambda_1, "lambda_1"),
    ensure_scalar_real(lambda_2, "lambda_2")
  )
}

#' Group Lasso Regression (Single Fit, Path, or K-Fold CV) via StatOxide
#'
#' Fits Yuan-Lin / Yang-Zou Group Lasso with squared or logistic loss via
#' `so_reg::GroupLasso`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param groups Either a `list` of 1-based feature index vectors partitioning
#'   `1..p`, or a length-`p` group-membership vector.
#' @param lambda Optional non-negative scalar penalty (fits single model when
#'   supplied and `cv = FALSE`).
#' @param loss Loss function: `"squared"` (default) or `"logistic"`.
#' @param group_weights Optional non-negative per-group penalty weights.
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param orthonormalize Logical; orthonormalize group blocks via thin SVD?
#'   Default `FALSE`.
#' @param max_iter Positive integer maximum iterations (default `10000L`).
#' @param tol Positive KKT tolerance (default `1e-8`).
#' @param lambdas Optional candidate penalty grid for path or CV modes.
#' @param n_lambdas Positive integer grid length when `lambdas = NULL` in path
#'   mode (default `40L`).
#' @param cv Logical; run K-fold cross-validation? Default `FALSE`.
#' @param n_folds Positive integer CV folds when `cv = TRUE` (default `5L`).
#' @param seed Non-negative integer RNG seed for CV splits (default `42L`).
#' @returns An S3 object of class `c("so_group_lasso", "list")` supporting
#'   `print()`, `summary()`, `coef()`, and `predict()`.
#' @export
so_group_lasso <- function(
  x,
  y,
  groups,
  lambda = NULL,
  loss = c("squared", "logistic"),
  group_weights = NULL,
  fit_intercept = TRUE,
  orthonormalize = FALSE,
  max_iter = 10000L,
  tol = 1e-8,
  lambdas = NULL,
  n_lambdas = 40L,
  cv = FALSE,
  n_folds = 5L,
  seed = 42L
) {
  loss <- match.arg(loss)
  x_mat <- ensure_real_matrix(x, "x")
  y_vec <- ensure_real_vec(y, "y")
  grps <- normalize_feature_groups(groups, ncol(x_mat), "groups")
  gw <- as_opt_real_vec(group_weights, "group_weights")
  mode <- if (isTRUE(cv)) {
    "cv"
  } else if (!is.null(lambda) && is.null(lambdas)) {
    "fit"
  } else {
    "path"
  }
  handle <- if (mode == "fit") {
    GroupLassoHandle$fit(
      x_mat,
      y_vec,
      grps,
      ensure_scalar_real(lambda, "lambda"),
      loss,
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_bool(orthonormalize, "orthonormalize"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_real(tol, "tol"),
      gw
    )
  } else if (mode == "cv") {
    GroupLassoHandle$fit_cv(
      x_mat,
      y_vec,
      grps,
      ensure_scalar_int(n_folds, "n_folds"),
      ensure_scalar_int(seed, "seed"),
      loss,
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_bool(orthonormalize, "orthonormalize"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_real(tol, "tol"),
      as_opt_real_vec(lambdas, "lambdas"),
      gw
    )
  } else {
    GroupLassoHandle$fit_path(
      x_mat,
      y_vec,
      grps,
      ensure_scalar_int(n_lambdas, "n_lambdas"),
      loss,
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_bool(orthonormalize, "orthonormalize"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_real(tol, "tol"),
      as_opt_real_vec(lambdas, "lambdas"),
      gw
    )
  }
  out <- handle$to_list()
  out$mode <- mode
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_group_lasso", "list")
  out
}

#' @export
print.so_group_lasso <- function(x, ...) {
  if (identical(x$mode, "cv")) {
    cat(sprintf(
      "StatOxide Group Lasso CV (lambda_min = %g, lambda_1se = %g, active groups = %d)\n",
      x$lambda_min,
      x$lambda_1se,
      length(x$best_fit$active_groups)
    ))
  } else if (identical(x$mode, "path")) {
    cat(sprintf("StatOxide Group Lasso Path (%d lambdas)\n", length(x$lambdas)))
  } else {
    cat(sprintf(
      "StatOxide Group Lasso (%s, lambda = %g, active groups = %d, converged = %s)\n",
      x$loss,
      x$lambda,
      length(x$active_groups),
      x$converged
    ))
  }
  invisible(x)
}

#' @export
summary.so_group_lasso <- function(object, ...) {
  print.so_group_lasso(object, ...)
}

#' @export
coef.so_group_lasso <- function(object, s = c("lambda_min", "lambda_1se"), ...) {
  if (identical(object$mode, "cv")) {
    s <- match.arg(s)
    fit <- if (s == "lambda_min") object$best_fit else object$fit_1se
    return(c("(Intercept)" = fit$intercept, fit$coefficients))
  }
  if (identical(object$mode, "path")) {
    return(object$coefficients)
  }
  c("(Intercept)" = object$intercept, object$coefficients)
}

#' @export
predict.so_group_lasso <- function(
  object,
  newdata,
  type = c("response", "link"),
  s = c("lambda_min", "lambda_1se"),
  path_index = NULL,
  ...
) {
  type <- match.arg(type)
  s <- match.arg(s)
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    identical(type, "link"),
    s,
    as_opt_int(path_index, "path_index")
  )
}

#' Sparse Group Lasso Regression (Single Fit, Path, or K-Fold CV) via StatOxide
#'
#' Fits Simon-Friedman-Hastie-Tibshirani Sparse Group Lasso (`alpha` L1 +
#' `1 - alpha` group L2) via proximal FISTA with adaptive restart in
#' `so_reg::SparseGroupLasso`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param groups Either a `list` of 1-based feature index vectors partitioning
#'   `1..p`, or a length-`p` group-membership vector.
#' @param lambda Optional non-negative scalar penalty.
#' @param alpha Mixing parameter in `[0, 1]` balancing L1 and group-L2 penalties
#'   (default `0.5`).
#' @param loss Loss function: `"squared"` (default) or `"logistic"`.
#' @param group_weights Optional non-negative per-group penalty weights.
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param max_iter Positive integer maximum outer sweeps (default `5000L`).
#' @param tol Positive KKT tolerance (default `1e-8`).
#' @param lambdas Optional candidate penalty grid for path or CV modes.
#' @param n_lambdas Positive integer path length when `lambdas = NULL` (default `30L`).
#' @param cv Logical; run K-fold cross-validation? Default `FALSE`.
#' @param n_folds Positive integer CV folds when `cv = TRUE` (default `5L`).
#' @param seed Non-negative integer RNG seed for CV splits (default `42L`).
#' @returns An S3 object of class `c("so_sparse_group_lasso", "list")`
#'   supporting `print()`, `summary()`, `coef()`, and `predict()`.
#' @export
so_sparse_group_lasso <- function(
  x,
  y,
  groups,
  lambda = NULL,
  alpha = 0.5,
  loss = c("squared", "logistic"),
  group_weights = NULL,
  fit_intercept = TRUE,
  max_iter = 5000L,
  tol = 1e-8,
  lambdas = NULL,
  n_lambdas = 30L,
  cv = FALSE,
  n_folds = 5L,
  seed = 42L
) {
  loss <- match.arg(loss)
  x_mat <- ensure_real_matrix(x, "x")
  y_vec <- ensure_real_vec(y, "y")
  grps <- normalize_feature_groups(groups, ncol(x_mat), "groups")
  gw <- as_opt_real_vec(group_weights, "group_weights")
  mode <- if (isTRUE(cv)) {
    "cv"
  } else if (!is.null(lambda) && is.null(lambdas)) {
    "fit"
  } else {
    "path"
  }
  handle <- if (mode == "fit") {
    SparseGroupLassoHandle$fit(
      x_mat,
      y_vec,
      grps,
      ensure_scalar_real(lambda, "lambda"),
      ensure_scalar_real(alpha, "alpha"),
      loss,
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_real(tol, "tol"),
      gw
    )
  } else if (mode == "cv") {
    SparseGroupLassoHandle$fit_cv(
      x_mat,
      y_vec,
      grps,
      ensure_scalar_int(n_folds, "n_folds"),
      ensure_scalar_int(seed, "seed"),
      ensure_scalar_real(alpha, "alpha"),
      loss,
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_real(tol, "tol"),
      as_opt_real_vec(lambdas, "lambdas"),
      gw
    )
  } else {
    SparseGroupLassoHandle$fit_path(
      x_mat,
      y_vec,
      grps,
      ensure_scalar_int(n_lambdas, "n_lambdas"),
      ensure_scalar_real(alpha, "alpha"),
      loss,
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_real(tol, "tol"),
      as_opt_real_vec(lambdas, "lambdas"),
      gw
    )
  }
  out <- handle$to_list()
  out$mode <- mode
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_sparse_group_lasso", "list")
  out
}

#' @export
print.so_sparse_group_lasso <- function(x, ...) {
  if (identical(x$mode, "cv")) {
    cat(sprintf(
      "StatOxide Sparse Group Lasso CV (lambda_min = %g, lambda_1se = %g, active groups = %d)\n",
      x$lambda_min,
      x$lambda_1se,
      length(x$best_fit$active_groups)
    ))
  } else if (identical(x$mode, "path")) {
    cat(sprintf("StatOxide Sparse Group Lasso Path (%d lambdas)\n", length(x$lambdas)))
  } else {
    cat(sprintf(
      "StatOxide Sparse Group Lasso (%s, lambda = %g, alpha = %g, active groups = %d, converged = %s)\n",
      x$loss,
      x$lambda,
      x$alpha,
      length(x$active_groups),
      x$converged
    ))
  }
  invisible(x)
}

#' @export
summary.so_sparse_group_lasso <- function(object, ...) {
  print.so_sparse_group_lasso(object, ...)
}

#' @export
coef.so_sparse_group_lasso <- function(object, s = c("lambda_min", "lambda_1se"), ...) {
  if (identical(object$mode, "cv")) {
    s <- match.arg(s)
    fit <- if (s == "lambda_min") object$best_fit else object$fit_1se
    return(c("(Intercept)" = fit$intercept, fit$coefficients))
  }
  if (identical(object$mode, "path")) {
    return(object$coefficients)
  }
  c("(Intercept)" = object$intercept, object$coefficients)
}

#' @export
predict.so_sparse_group_lasso <- function(
  object,
  newdata,
  type = c("response", "link"),
  s = c("lambda_min", "lambda_1se"),
  path_index = NULL,
  ...
) {
  type <- match.arg(type)
  s <- match.arg(s)
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    identical(type, "link"),
    s,
    as_opt_int(path_index, "path_index")
  )
}

#' Regression Fused Lasso (1D Chain or General Graph) via StatOxide
#'
#' Fits 1D-chain or general-graph Fused Lasso minimizing
#' `0.5/n ||y - b0 - X b||_2^2 + lambda_1 ||b||_1 + lambda_2 ||D b||_1`
#' via `so_reg::FusedLasso`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param lambda_1 Non-negative L1 sparsity penalty (default `0.0`).
#' @param lambda_2 Non-negative fusion penalty (default `0.1`).
#' @param penalty_matrix Optional `m x p` graph incidence/penalty matrix `D`
#'   (`NULL` uses the 1D adjacent-difference chain).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param solver Backend for 1D-chain regression: `"admm"` (default) or `"fista"`.
#' @param rho Optional positive ADMM penalty parameter.
#' @param max_iter Positive integer maximum iterations (default `5000L`).
#' @param tol Positive convergence tolerance (default `1e-8`).
#' @returns An S3 object of class `c("so_fused_lasso", "list")` supporting
#'   `print()`, `summary()`, `coef()`, and `predict()`.
#' @export
so_fused_lasso <- function(
  x,
  y,
  lambda_1 = 0.0,
  lambda_2 = 0.1,
  penalty_matrix = NULL,
  fit_intercept = TRUE,
  solver = c("admm", "fista"),
  rho = NULL,
  max_iter = 5000L,
  tol = 1e-8
) {
  solver <- match.arg(solver)
  handle <- FusedLassoHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_scalar_real(lambda_1, "lambda_1"),
    ensure_scalar_real(lambda_2, "lambda_2"),
    ensure_scalar_bool(fit_intercept, "fit_intercept"),
    solver,
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    as_opt_real(rho, "rho"),
    as_opt_real_matrix(penalty_matrix, "penalty_matrix")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_fused_lasso", "list")
  out
}

#' @export
print.so_fused_lasso <- function(x, ...) {
  cat(sprintf(
    "StatOxide Fused Lasso (lambda_1 = %g, lambda_2 = %g, converged = %s, iters = %d)\n",
    x$lambda_1,
    x$lambda_2,
    x$converged,
    x$iterations
  ))
  invisible(x)
}

#' @export
summary.so_fused_lasso <- function(object, ...) {
  print.so_fused_lasso(object, ...)
}

#' @export
coef.so_fused_lasso <- function(object, ...) {
  c("(Intercept)" = object$intercept, object$coefficients)
}

#' @export
predict.so_fused_lasso <- function(object, newdata, ...) {
  object$.handle$predict(ensure_real_matrix(newdata, "newdata"))
}

fit_nonconvex_impl <- function(
  penalty,
  subclass,
  x,
  y,
  lambda,
  gamma,
  alpha,
  loss,
  method,
  fit_intercept,
  max_iter,
  lla_steps,
  tol,
  lambdas,
  n_lambdas,
  cv,
  n_folds,
  seed,
  call
) {
  x_mat <- ensure_real_matrix(x, "x")
  y_vec <- ensure_real_vec(y, "y")
  mode <- if (isTRUE(cv)) {
    "cv"
  } else if (!is.null(lambda) && is.null(lambdas)) {
    "fit"
  } else {
    "path"
  }
  handle <- if (mode == "fit") {
    NonconvexHandle$fit(
      x_mat,
      y_vec,
      penalty,
      ensure_scalar_real(lambda, "lambda"),
      loss,
      method,
      ensure_scalar_real(alpha, "alpha"),
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_int(lla_steps, "lla_steps"),
      ensure_scalar_real(tol, "tol"),
      as_opt_real(gamma, "gamma")
    )
  } else if (mode == "cv") {
    NonconvexHandle$fit_cv(
      x_mat,
      y_vec,
      penalty,
      ensure_scalar_int(n_folds, "n_folds"),
      ensure_scalar_int(seed, "seed"),
      loss,
      method,
      ensure_scalar_real(alpha, "alpha"),
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_int(lla_steps, "lla_steps"),
      ensure_scalar_real(tol, "tol"),
      as_opt_real(gamma, "gamma"),
      as_opt_real_vec(lambdas, "lambdas")
    )
  } else {
    NonconvexHandle$fit_path(
      x_mat,
      y_vec,
      penalty,
      ensure_scalar_int(n_lambdas, "n_lambdas"),
      loss,
      method,
      ensure_scalar_real(alpha, "alpha"),
      ensure_scalar_bool(fit_intercept, "fit_intercept"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_int(lla_steps, "lla_steps"),
      ensure_scalar_real(tol, "tol"),
      as_opt_real(gamma, "gamma"),
      as_opt_real_vec(lambdas, "lambdas")
    )
  }
  out <- handle$to_list()
  out$penalty_name <- penalty
  out$mode <- mode
  out$.handle <- handle
  out$call <- call
  class(out) <- c(subclass, "so_nonconvex", "list")
  out
}

#' SCAD Nonconvex Penalized Regression via StatOxide
#'
#' Fits Fan-Li Smoothly Clipped Absolute Deviation (SCAD) penalized regression
#' (single fit, warm-started path with HBIC & convexity diagnostics, or K-fold
#' CV) via Breheny-Huang coordinate descent or Zou-Li LLA in
#' `so_reg::ScadRegression`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param lambda Optional non-negative scalar penalty.
#' @param gamma Optional SCAD concavity parameter `gamma > 2` (default `3.7`).
#' @param alpha Elastic-net mixing parameter in `(0, 1]` (default `1.0`).
#' @param loss Loss function: `"squared"` (default) or `"logistic"`.
#' @param method Algorithm: `"coordinate_descent"` (default) or `"lla"`.
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param max_iter Positive integer maximum CD passes (default `10000L`).
#' @param lla_steps Positive integer LLA outer iterations (default `3L`).
#' @param tol Positive convergence tolerance (default `1e-8`).
#' @param lambdas Optional candidate penalty grid for path or CV modes.
#' @param n_lambdas Positive integer path length when `lambdas = NULL` (default `40L`).
#' @param cv Logical; run K-fold cross-validation? Default `FALSE`.
#' @param n_folds Positive integer CV folds when `cv = TRUE` (default `5L`).
#' @param seed Non-negative integer RNG seed for CV splits (default `42L`).
#' @returns An S3 object of class `c("so_scad", "so_nonconvex", "list")`.
#' @export
so_scad <- function(
  x,
  y,
  lambda = NULL,
  gamma = NULL,
  alpha = 1.0,
  loss = c("squared", "logistic"),
  method = c("coordinate_descent", "lla"),
  fit_intercept = TRUE,
  max_iter = 10000L,
  lla_steps = 3L,
  tol = 1e-8,
  lambdas = NULL,
  n_lambdas = 40L,
  cv = FALSE,
  n_folds = 5L,
  seed = 42L
) {
  fit_nonconvex_impl(
    penalty = "scad",
    subclass = "so_scad",
    x = x,
    y = y,
    lambda = lambda,
    gamma = gamma,
    alpha = alpha,
    loss = match.arg(loss),
    method = match.arg(method),
    fit_intercept = fit_intercept,
    max_iter = max_iter,
    lla_steps = lla_steps,
    tol = tol,
    lambdas = lambdas,
    n_lambdas = n_lambdas,
    cv = cv,
    n_folds = n_folds,
    seed = seed,
    call = match.call()
  )
}

#' MCP Nonconvex Penalized Regression via StatOxide
#'
#' Fits Zhang's Minimax Concave Penalty (MCP) regression (single fit,
#' warm-started path with HBIC & convexity diagnostics, or K-fold CV) via
#' Breheny-Huang coordinate descent or Zou-Li LLA in `so_reg::McpRegression`.
#'
#' @inheritParams so_scad
#' @param gamma Optional MCP concavity parameter `gamma > 1` (default `3.0`).
#' @returns An S3 object of class `c("so_mcp", "so_nonconvex", "list")`.
#' @export
so_mcp <- function(
  x,
  y,
  lambda = NULL,
  gamma = NULL,
  alpha = 1.0,
  loss = c("squared", "logistic"),
  method = c("coordinate_descent", "lla"),
  fit_intercept = TRUE,
  max_iter = 10000L,
  lla_steps = 3L,
  tol = 1e-8,
  lambdas = NULL,
  n_lambdas = 40L,
  cv = FALSE,
  n_folds = 5L,
  seed = 42L
) {
  fit_nonconvex_impl(
    penalty = "mcp",
    subclass = "so_mcp",
    x = x,
    y = y,
    lambda = lambda,
    gamma = gamma,
    alpha = alpha,
    loss = match.arg(loss),
    method = match.arg(method),
    fit_intercept = fit_intercept,
    max_iter = max_iter,
    lla_steps = lla_steps,
    tol = tol,
    lambdas = lambdas,
    n_lambdas = n_lambdas,
    cv = cv,
    n_folds = n_folds,
    seed = seed,
    call = match.call()
  )
}

#' @export
print.so_nonconvex <- function(x, ...) {
  lbl <- toupper(x$penalty_name)
  if (identical(x$mode, "cv")) {
    cat(sprintf(
      "StatOxide %s CV (lambda_min = %g, lambda_1se = %g)\n",
      lbl,
      x$lambda_min,
      x$lambda_1se
    ))
  } else if (identical(x$mode, "path")) {
    cat(sprintf(
      "StatOxide %s Path (%d lambdas, hbic_best_idx = %d)\n",
      lbl,
      length(x$lambdas),
      x$hbic_best_idx
    ))
  } else {
    cat(sprintf(
      "StatOxide %s (%s, lambda = %g, gamma = %g, hbic = %.4f, converged = %s)\n",
      lbl,
      x$loss,
      x$lambda,
      x$gamma,
      x$hbic,
      x$converged
    ))
  }
  invisible(x)
}

#' @export
summary.so_nonconvex <- function(object, ...) {
  print.so_nonconvex(object, ...)
}

#' @export
coef.so_nonconvex <- function(object, s = c("lambda_min", "lambda_1se"), ...) {
  if (identical(object$mode, "cv")) {
    s <- match.arg(s)
    fit <- if (s == "lambda_min") object$best_fit else object$fit_1se
    return(c("(Intercept)" = fit$intercept, fit$coefficients))
  }
  if (identical(object$mode, "path")) {
    return(object$coefficients)
  }
  c("(Intercept)" = object$intercept, object$coefficients)
}

#' @export
predict.so_nonconvex <- function(
  object,
  newdata,
  type = c("response", "link"),
  s = c("lambda_min", "lambda_1se"),
  path_index = NULL,
  ...
) {
  type <- match.arg(type)
  s <- match.arg(s)
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    identical(type, "link"),
    s,
    as_opt_int(path_index, "path_index")
  )
}

#' Knockoff / Knockoff+ FDR Threshold via StatOxide
#'
#' Computes the exact data-dependent knockoff threshold `T` for target FDR `fdr`
#' via `so_reg::knockoff_threshold` (`Inf` when no feature can be selected).
#'
#' @param w_stats Numeric vector of antisymmetric feature-importance statistics.
#' @param fdr Target false discovery rate in `(0, 1)` (default `0.1`).
#' @param mode Threshold mode: `"knockoff_plus"` (default) or `"knockoff"`.
#' @returns Numeric scalar threshold `T`.
#' @export
so_knockoff_threshold <- function(
  w_stats,
  fdr = 0.1,
  mode = c("knockoff_plus", "knockoff")
) {
  mode <- match.arg(mode)
  rs_reg_knockoff_threshold(
    ensure_real_vec(w_stats, "w_stats"),
    ensure_scalar_real(fdr, "fdr"),
    mode
  )
}

#' Solve Knockoff Discrepancy Vector `s` via StatOxide
#'
#' Solves for `s >= 0` satisfying `2 * sigma - diag(s) >= 0` using `"sdp"`
#' (exact log-det barrier Newton), `"equi"`, or `"asdp"` via
#' `so_reg::solve_knockoff_s`.
#'
#' @param sigma Symmetric positive-definite covariance or correlation matrix (`p x p`).
#' @param method Algorithm: `"sdp"` (default), `"equi"`, or `"asdp"`.
#' @param asdp_max_block Positive integer max block size for `"asdp"` (default `100L`).
#' @returns Numeric vector `s` of length `p`.
#' @export
so_solve_knockoff_s <- function(
  sigma,
  method = c("sdp", "equi", "asdp"),
  asdp_max_block = 100L
) {
  method <- match.arg(method)
  rs_reg_solve_knockoff_s(
    ensure_real_matrix(sigma, "sigma"),
    method,
    ensure_scalar_int(asdp_max_block, "asdp_max_block")
  )
}

#' Fixed-X Knockoffs Construction & Feature Selection via StatOxide
#'
#' Constructs Fixed-X knockoffs (when `y = NULL`) or runs end-to-end Barber-Candes
#' Fixed-X Knockoff variable selection with finite-sample FDR control (when `y`
#' is supplied) via `so_reg::FixedXKnockoffs`.
#'
#' @param x Numeric design matrix (`n x p`, requiring `n >= 2*p + 1` with intercept).
#' @param y Optional numeric response vector of length `n`. When `NULL`, returns
#'   `list(x_tilde, s_vec)` only.
#' @param method Discrepancy solver: `"sdp"` (default), `"equi"`, or `"asdp"`.
#' @param stat Antisymmetric statistic: `"lasso_coef_diff"` (default) or
#'   `"lasso_signed_max"`.
#' @param fdr_mode FDR filter mode: `"knockoff_plus"` (default) or `"knockoff"`.
#' @param fdr Target false discovery rate in `(0, 1)` (default `0.1`).
#' @param fit_intercept Logical; center columns / fit intercept? Default `TRUE`.
#' @param asdp_max_block Positive integer max block size for `"asdp"` (default `100L`).
#' @param n_folds Positive integer CV folds for `"lasso_coef_diff"` (default `5L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_knockoffs", "list")` containing
#'   `selected` (1-based indices), `w_stats`, `threshold`, `s_vec`, `x_tilde`,
#'   `fdr`, and `fdr_mode` (or `x_tilde` and `s_vec` when `y = NULL`).
#' @export
so_fixed_x_knockoffs <- function(
  x,
  y = NULL,
  method = c("sdp", "equi", "asdp"),
  stat = c("lasso_coef_diff", "lasso_signed_max"),
  fdr_mode = c("knockoff_plus", "knockoff"),
  fdr = 0.1,
  fit_intercept = TRUE,
  asdp_max_block = 100L,
  n_folds = 5L,
  seed = 42L
) {
  method <- match.arg(method)
  stat <- match.arg(stat)
  fdr_mode <- match.arg(fdr_mode)
  out <- rs_reg_fixed_x_knockoffs(
    ensure_real_matrix(x, "x"),
    method,
    stat,
    fdr_mode,
    ensure_scalar_real(fdr, "fdr"),
    ensure_scalar_bool(fit_intercept, "fit_intercept"),
    ensure_scalar_int(asdp_max_block, "asdp_max_block"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real_vec(y, "y")
  )
  out$kind <- "fixed_x"
  class(out) <- c("so_knockoffs", "list")
  out
}

#' Model-X Gaussian Knockoffs Construction & Feature Selection via StatOxide
#'
#' Samples Model-X Gaussian knockoffs (using supplied `mu`/`sigma` or analytical
#' Ledoit-Wolf shrinkage covariance when `NULL`) and optionally runs Candes et al.
#' (2018) FDR-controlled variable selection via `so_reg::ModelXKnockoffs`.
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Optional numeric response vector of length `n`. When `NULL`, returns
#'   `list(x_tilde, s_vec)` only.
#' @param mu Optional length-`p` known covariate mean vector.
#' @param sigma Optional `p x p` known covariate covariance matrix.
#' @inheritParams so_fixed_x_knockoffs
#' @returns An S3 object of class `c("so_knockoffs", "list")`.
#' @export
so_model_x_knockoffs <- function(
  x,
  y = NULL,
  mu = NULL,
  sigma = NULL,
  method = c("sdp", "equi", "asdp"),
  stat = c("lasso_coef_diff", "lasso_signed_max"),
  fdr_mode = c("knockoff_plus", "knockoff"),
  fdr = 0.1,
  fit_intercept = TRUE,
  asdp_max_block = 100L,
  n_folds = 5L,
  seed = 42L
) {
  method <- match.arg(method)
  stat <- match.arg(stat)
  fdr_mode <- match.arg(fdr_mode)
  out <- rs_reg_model_x_knockoffs(
    ensure_real_matrix(x, "x"),
    method,
    stat,
    fdr_mode,
    ensure_scalar_real(fdr, "fdr"),
    ensure_scalar_bool(fit_intercept, "fit_intercept"),
    ensure_scalar_int(asdp_max_block, "asdp_max_block"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real_vec(y, "y"),
    as_opt_real_vec(mu, "mu"),
    as_opt_real_matrix(sigma, "sigma")
  )
  out$kind <- "model_x"
  class(out) <- c("so_knockoffs", "list")
  out
}

#' @export
print.so_knockoffs <- function(x, ...) {
  if (!is.null(x$selected)) {
    cat(sprintf(
      "StatOxide %s Knockoffs (%s, fdr = %g, threshold = %g, selected = %d)\n",
      x$kind,
      x$fdr_mode,
      x$fdr,
      x$threshold,
      length(x$selected)
    ))
  } else {
    cat(sprintf(
      "StatOxide %s Knockoffs construction (%d x %d)\n",
      x$kind,
      nrow(x$x_tilde),
      ncol(x$x_tilde)
    ))
  }
  invisible(x)
}

#' Exact Polyhedral Selective Inference for the Lasso via StatOxide
#'
#' Computes exact Lee-Sun-Sun-Taylor (2016) post-selection truncated-Normal
#' p-values and inverted confidence intervals for active Lasso features via
#' `so_reg::selective_inference_lasso`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param lambda Positive Lasso regularization penalty.
#' @param sigma Known positive noise standard deviation.
#' @param beta_hat Optional length-`p` fitted Lasso coefficient vector (`NULL`
#'   solves the Lasso internally to `1e-12` KKT accuracy).
#' @param lambda_scale Scaling convention: `"normalized_over_n"` (default,
#'   `1/(2n) ||y - Xb||^2 + lambda ||b||_1`) or `"unnormalized_sum_sq"`
#'   (`1/2 ||y - Xb||^2 + lambda ||b||_1`).
#' @param fit_intercept Logical; project out an unpenalized intercept? Default `TRUE`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param active_tol Non-negative active-set threshold (default `1e-8`).
#' @param kkt_tol Positive KKT verification tolerance (default `1e-4`).
#' @returns An S3 object of class `c("so_selective_inference", "list")` with
#'   1-based `active_set`, `signs`, `lambda_raw`, `sigma`, `rows` (`data.frame`),
#'   and `conf_int`.
#' @export
so_selective_inference_lasso <- function(
  x,
  y,
  lambda,
  sigma,
  beta_hat = NULL,
  lambda_scale = c("normalized_over_n", "unnormalized_sum_sq"),
  fit_intercept = TRUE,
  alpha = 0.05,
  active_tol = 1e-8,
  kkt_tol = 1e-4
) {
  lambda_scale <- match.arg(lambda_scale)
  out <- rs_reg_selective_inference_lasso(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_scalar_real(lambda, "lambda"),
    ensure_scalar_real(sigma, "sigma"),
    lambda_scale,
    ensure_scalar_bool(fit_intercept, "fit_intercept"),
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_real(active_tol, "active_tol"),
    ensure_scalar_real(kkt_tol, "kkt_tol"),
    as_opt_real_vec(beta_hat, "beta_hat")
  )
  out$rows <- as.data.frame(out$rows, stringsAsFactors = FALSE)
  class(out) <- c("so_selective_inference", "list")
  out
}

#' @export
print.so_selective_inference <- function(x, ...) {
  cat(sprintf(
    "StatOxide Selective Inference for Lasso (%d active features, sigma = %g)\n",
    length(x$active_set),
    x$sigma
  ))
  print(x$rows, ...)
  invisible(x)
}

#' General Polyhedral Selective Inference via StatOxide
#'
#' Performs exact truncated-Normal selective inference for a linear contrast
#' `t(eta) %*% E[y]` conditioned on the polyhedral event `A y <= b` via
#' `so_reg::selective_inference_polyhedral`.
#'
#' @param y Numeric observation vector of length `n`.
#' @param a_mat Numeric polyhedral constraint matrix (`m x n`).
#' @param b_vec Numeric right-hand-side vector of length `m`.
#' @param eta Non-zero numeric contrast vector of length `n`.
#' @param sigma Known positive noise standard deviation.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns A named `list(estimate, std_error, v_minus, v_plus, p_value, conf_int)`.
#' @export
so_selective_inference_polyhedral <- function(y, a_mat, b_vec, eta, sigma, alpha = 0.05) {
  rs_reg_selective_inference_polyhedral(
    ensure_real_vec(y, "y"),
    ensure_real_matrix(a_mat, "a_mat"),
    ensure_real_vec(b_vec, "b_vec"),
    ensure_real_vec(eta, "eta"),
    ensure_scalar_real(sigma, "sigma"),
    ensure_scalar_real(alpha, "alpha")
  )
}

# ============================================================================
# 14. Functional Data Analysis (FDA): Quadrature, Depth, Registration, FPCA,
#     PACE, Scalar-on-Function (SoFR), and Function-on-Scalar (FoSR)
# ============================================================================

#' Quadrature Weights for Functional Inner Products via StatOxide
#'
#' Computes strictly positive composite trapezoidal or Simpson's 1/3 quadrature
#' weights on a strictly increasing grid via `so_reg::quadrature_weights`.
#'
#' @param grid Strictly increasing numeric grid vector.
#' @param rule Quadrature rule: `"trapezoidal"` (default) or `"simpson"`.
#' @returns Numeric vector of quadrature weights of length `length(grid)`.
#' @export
so_quadrature_weights <- function(grid, rule = c("trapezoidal", "simpson")) {
  rule <- match.arg(rule)
  rs_reg_quadrature_weights(ensure_real_vec(grid, "grid"), rule)
}

#' Modified Band Depth (MBD) for Functional Curves via StatOxide
#'
#' Computes exact tie-handling `O(M n log n)` Modified Band Depth via
#' `so_reg::modified_band_depth`.
#'
#' @param curves Numeric curve matrix (`n x M`), one curve per row.
#' @param grid Optional strictly increasing length-`M` domain grid for
#'   trapezoidal weighting (`NULL` uses uniform `1/M` weights).
#' @returns Numeric vector of length `n` with depths in `[0, 1]`.
#' @export
so_modified_band_depth <- function(curves, grid = NULL) {
  rs_reg_modified_band_depth(
    ensure_real_matrix(curves, "curves"),
    as_opt_real_vec(grid, "grid")
  )
}

#' Fraiman-Muniz Integrated Functional Depth via StatOxide
#'
#' Computes `O(M n log n)` Fraiman-Muniz integrated depth via
#' `so_reg::fraiman_muniz_depth`.
#'
#' @param curves Numeric curve matrix (`n x M`), one curve per row.
#' @param grid Optional strictly increasing length-`M` domain grid.
#' @returns Numeric vector of length `n`.
#' @export
so_fraiman_muniz_depth <- function(curves, grid = NULL) {
  rs_reg_fraiman_muniz_depth(
    ensure_real_matrix(curves, "curves"),
    as_opt_real_vec(grid, "grid")
  )
}

#' Monotone Landmark Curve Registration via StatOxide
#'
#' Aligns curves to mean target landmarks using Fritsch-Carlson monotone PCHIP
#' warps via `so_reg::register_landmark`.
#'
#' @param curves Numeric curve matrix (`n x M`).
#' @param grid Strictly increasing numeric evaluation grid of length `M`.
#' @param landmarks Numeric matrix (`n x Q`) or length-`n` vector of strictly
#'   increasing interior landmark locations inside `(grid[1], grid[M])`.
#' @returns A named `list(registered, warps, grid, template)`.
#' @export
so_register_landmark <- function(curves, grid, landmarks) {
  rs_reg_register_landmark(
    ensure_real_matrix(curves, "curves"),
    ensure_real_vec(grid, "grid"),
    ensure_design_mat_or_vec(landmarks, "landmarks")
  )
}

#' Elastic SRVF Continuous Curve Registration via StatOxide
#'
#' Aligns curves in Square-Root Velocity Function (SRVF) space via Karcher-mean
#' dynamic programming and PCHIP resampling (`so_reg::register_srvf`).
#'
#' @param curves Numeric curve matrix (`n x M`, `n >= 2`, `M >= 3`).
#' @param grid Strictly increasing numeric evaluation grid of length `M`.
#' @param lambda_warp Non-negative warping elasticity penalty (default `0.0`).
#' @param max_karcher_iter Positive integer Karcher mean iterations (default `4L`).
#' @param dp_nbhd Positive integer DP neighborhood radius (default `5L`).
#' @param tol Positive Karcher mean convergence tolerance (default `1e-4`).
#' @returns A named `list(registered, warps, grid, template)`.
#' @export
so_register_srvf <- function(
  curves,
  grid,
  lambda_warp = 0.0,
  max_karcher_iter = 4L,
  dp_nbhd = 5L,
  tol = 1e-4
) {
  rs_reg_register_srvf(
    ensure_real_matrix(curves, "curves"),
    ensure_real_vec(grid, "grid"),
    ensure_scalar_real(lambda_warp, "lambda_warp"),
    ensure_scalar_int(max_karcher_iter, "max_karcher_iter"),
    ensure_scalar_int(dp_nbhd, "dp_nbhd"),
    ensure_scalar_real(tol, "tol")
  )
}

#' Dense & Roughness-Penalized Functional PCA (FPCA) via StatOxide
#'
#' Fits Ramsay-Silverman dense or Silverman (1996) roughness-penalized FPCA on
#' regular curves via `so_reg::Fpca::fit`, supporting `project` and `reconstruct`
#' via `predict()`.
#'
#' @param curves Numeric curve matrix (`n x M`).
#' @param grid Strictly increasing numeric evaluation grid of length `M`.
#' @param n_components Optional positive integer fixed number of components
#'   (`NULL` selects by `variance_explained`).
#' @param variance_explained Target cumulative variance ratio in `(0, 1]`
#'   (default `0.95`).
#' @param smoothing_lambda Non-negative Silverman roughness penalty (default `0.0`).
#' @param quadrature Quadrature rule: `"trapezoidal"` (default) or `"simpson"`.
#' @returns An S3 object of class `c("so_fpca", "list")` supporting `print()`,
#'   `summary()`, and `predict(object, newdata, type = c("scores", "reconstruct"))`.
#' @export
so_fpca <- function(
  curves,
  grid,
  n_components = NULL,
  variance_explained = 0.95,
  smoothing_lambda = 0.0,
  quadrature = c("trapezoidal", "simpson")
) {
  quadrature <- match.arg(quadrature)
  handle <- FpcaHandle$fit(
    ensure_real_matrix(curves, "curves"),
    ensure_real_vec(grid, "grid"),
    ensure_scalar_real(variance_explained, "variance_explained"),
    ensure_scalar_real(smoothing_lambda, "smoothing_lambda"),
    quadrature,
    as_opt_int(n_components, "n_components")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_fpca", "list")
  out
}

#' @export
print.so_fpca <- function(x, ...) {
  cv <- x$cumulative_variance_ratio
  cumvar <- if (length(cv) > 0L) cv[length(cv)] else NA_real_
  cat(sprintf(
    "StatOxide FPCA (%d components, M = %d, cumvar = %.4f)\n",
    length(x$eigenvalues),
    length(x$grid),
    cumvar
  ))
  invisible(x)
}

#' @export
summary.so_fpca <- function(object, ...) {
  print.so_fpca(object, ...)
}

#' @export
predict.so_fpca <- function(object, newdata, type = c("scores", "reconstruct"), ...) {
  type <- match.arg(type)
  mat <- ensure_real_matrix(newdata, "newdata")
  if (type == "scores") {
    return(object$.handle$project(mat))
  }
  object$.handle$reconstruct(mat)
}

#' Sparse Irregular Functional PCA via PACE (Yao-Muller-Wang) via StatOxide
#'
#' Fits sparse irregular FPCA via Principal Analysis by Conditional Expectation
#' (`so_reg::Fpca::fit_sparse`), returning BLUP scores, posterior covariances,
#' noise variance, and reconstructed trajectories.
#'
#' @param subjects List of per-subject `list(times = numeric, values = numeric)`.
#' @param grid Optional strictly increasing evaluation grid (`NULL` generates a
#'   uniform grid of length `grid_size`).
#' @param grid_size Positive integer grid size when `grid = NULL` (default `51L`).
#' @param n_components Optional positive integer fixed number of components.
#' @param variance_explained Target cumulative variance ratio in `(0, 1]`
#'   (default `0.95`).
#' @param mean_n_basis Cubic B-spline basis dimension for 1D mean smoother (default `10L`).
#' @param cov_n_basis Marginal cubic B-spline basis dimension for 2D covariance
#'   smoother (default `8L`).
#' @returns An S3 object of class `c("so_fpca_pace", "list")` supporting
#'   `print()`, `summary()`, and `predict(object, times, values)`.
#' @export
so_fpca_pace <- function(
  subjects,
  grid = NULL,
  grid_size = 51L,
  n_components = NULL,
  variance_explained = 0.95,
  mean_n_basis = 10L,
  cov_n_basis = 8L
) {
  if (!is.list(subjects) || length(subjects) < 2L) {
    stop("`subjects` must be a list of at least 2 list(times = ..., values = ...) entries.", call. = FALSE)
  }
  handle <- PaceHandle$fit(
    subjects,
    ensure_scalar_int(grid_size, "grid_size"),
    ensure_scalar_real(variance_explained, "variance_explained"),
    ensure_scalar_int(mean_n_basis, "mean_n_basis"),
    ensure_scalar_int(cov_n_basis, "cov_n_basis"),
    as_opt_real_vec(grid, "grid"),
    as_opt_int(n_components, "n_components")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_fpca_pace", "list")
  out
}

#' @export
print.so_fpca_pace <- function(x, ...) {
  cat(sprintf(
    "StatOxide Sparse FPCA (PACE: %d components, noise_var = %.6g)\n",
    length(x$eigenvalues),
    x$noise_variance
  ))
  invisible(x)
}

#' @export
summary.so_fpca_pace <- function(object, ...) {
  print.so_fpca_pace(object, ...)
}

#' @export
predict.so_fpca_pace <- function(object, times, values, ...) {
  object$.handle$predict_subject(
    ensure_real_vec(times, "times"),
    ensure_real_vec(values, "values")
  )
}

#' Scalar-on-Function Regression (SoFR) via StatOxide
#'
#' Fits functional linear / generalized functional linear regression
#' `g(E[y_i]) = b0 + Z_i gamma + sum_l integral X_i^(l)(t) beta_l(t) dt` with
#' Wood (2011) outer REML/ML/GCV smoothness selection and pointwise/simultaneous
#' confidence bands via `so_reg::ScalarOnFunctionReg`.
#'
#' @param y Numeric scalar response vector of length `n`.
#' @param functional_x Either a single numeric curve matrix (`n x M`, paired
#'   with `grid`), or a `list` of predictor spec lists
#'   `list(curves = matrix, grid = numeric, n_basis = 15L, degree = 3L, pen_order = 2L)`.
#' @param grid Optional strictly increasing numeric grid when `functional_x` is
#'   a single matrix.
#' @param scalar_x Optional numeric matrix (`n x p_s`) or vector of scalar covariates.
#' @param n_basis Positive integer B-spline basis dimension for single-matrix
#'   shorthand (default `15L`).
#' @param degree Positive integer B-spline degree (default `3L`).
#' @param pen_order Positive integer difference penalty order (default `2L`).
#' @param family GLM family name or base R `family` object (default `"gaussian"`).
#' @param link Optional link function override.
#' @param link_power Optional numeric exponent when `link = "power"`.
#' @param method Smoothing criterion: `"reml"` (default), `"ml"`, `"gcv"`,
#'   `"ubre"`, or `"fixed"`.
#' @param alpha Significance level in `(0, 1)` for confidence bands (default `0.05`).
#' @param n_sim_draws Integer posterior draws for simultaneous sup-norm bands
#'   (default `2000L`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @param max_iter Positive integer maximum PIRLS iterations (default `100L`).
#' @returns An S3 object of class `c("so_sofr", "list")` supporting `print()`,
#'   `summary()`, `coef()`, and `predict()`.
#' @export
so_sofr <- function(
  y,
  functional_x,
  grid = NULL,
  scalar_x = NULL,
  n_basis = 15L,
  degree = 3L,
  pen_order = 2L,
  family = "gaussian",
  link = NULL,
  link_power = NULL,
  method = c("reml", "ml", "gcv", "ubre", "fixed"),
  alpha = 0.05,
  n_sim_draws = 2000L,
  seed = 42L,
  max_iter = 100L
) {
  method <- match.arg(method)
  fam_spec <- resolve_glm_family_link(family, link)
  if (is.matrix(functional_x)) {
    if (is.null(grid)) {
      stop("`grid` is required when `functional_x` is passed as a matrix.", call. = FALSE)
    }
    func_list <- list(list(
      curves = ensure_real_matrix(functional_x, "functional_x"),
      grid = ensure_real_vec(grid, "grid"),
      n_basis = ensure_scalar_int(n_basis, "n_basis"),
      degree = ensure_scalar_int(degree, "degree"),
      pen_order = ensure_scalar_int(pen_order, "pen_order")
    ))
  } else if (is.list(functional_x) && length(functional_x) > 0L) {
    func_list <- lapply(functional_x, function(fp) {
      fp$curves <- ensure_real_matrix(fp$curves, "functional_x$curves")
      fp$grid <- ensure_real_vec(fp$grid, "functional_x$grid")
      fp
    })
  } else {
    stop("`functional_x` must be a numeric matrix or non-empty list of predictor specs.", call. = FALSE)
  }
  sx <- if (is.null(scalar_x)) NULL else ensure_design_mat_or_vec(scalar_x, "scalar_x")
  handle <- SofrHandle$fit(
    ensure_real_vec(y, "y"),
    func_list,
    fam_spec$family,
    method,
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_int(n_sim_draws, "n_sim_draws"),
    ensure_scalar_int(seed, "seed"),
    ensure_scalar_int(max_iter, "max_iter"),
    sx,
    fam_spec$link,
    as_opt_real(link_power, "link_power")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_sofr", "list")
  out
}

#' @export
print.so_sofr <- function(x, ...) {
  cat(sprintf(
    "StatOxide Scalar-on-Function Regression (%s, %d functional predictor(s), edf = %.2f, converged = %s)\n",
    x$family,
    length(x$functional_effects),
    x$edf_total,
    x$converged
  ))
  invisible(x)
}

#' @export
summary.so_sofr <- function(object, ...) {
  print.so_sofr(object, ...)
}

#' @export
coef.so_sofr <- function(object, ...) {
  list(
    intercept = object$intercept,
    scalar_coefs = object$scalar_coefs,
    functional_beta = lapply(object$functional_effects, function(e) e$beta)
  )
}

#' @export
predict.so_sofr <- function(
  object,
  functional_x,
  scalar_x = NULL,
  type = c("response", "link"),
  ...
) {
  type <- match.arg(type)
  mats <- if (is.matrix(functional_x)) {
    list(ensure_real_matrix(functional_x, "functional_x"))
  } else if (is.list(functional_x)) {
    lapply(functional_x, ensure_real_matrix, name = "functional_x")
  } else {
    stop("`functional_x` must be a numeric matrix or list of numeric matrices.", call. = FALSE)
  }
  sx <- if (is.null(scalar_x)) NULL else ensure_design_mat_or_vec(scalar_x, "scalar_x")
  object$.handle$predict(mats, identical(type, "response"), sx)
}

#' Function-on-Scalar Regression (FoSR) via StatOxide
#'
#' Fits three-stage penalized GLS Function-on-Scalar Regression
#' `Y_i(t) = sum_j X_{ij} beta_j(t) + E_i(t)` with FPCA residual covariance
#' whitening and pointwise/simultaneous confidence bands via
#' `so_reg::FunctionOnScalarReg`.
#'
#' @param y_curves Numeric functional response matrix (`n x M`).
#' @param x Numeric scalar design matrix (`n x p`) or vector of length `n`.
#' @param grid Strictly increasing numeric evaluation grid of length `M`.
#' @param n_basis Positive integer B-spline basis dimension (default `15L`).
#' @param degree Positive integer B-spline degree (default `3L`).
#' @param pen_order Positive integer difference penalty order (default `2L`).
#' @param fpca_variance_explained Cumulative variance ratio in `(0, 1]` for
#'   Stage-2 residual FPCA whitening (default `0.99`).
#' @param alpha Significance level in `(0, 1)` for confidence bands (default `0.05`).
#' @param n_sim_draws Integer posterior draws for simultaneous sup-norm bands
#'   (default `2000L`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_fosr", "list")` supporting `print()`,
#'   `summary()`, `coef()`, and `predict()`.
#' @export
so_fosr <- function(
  y_curves,
  x,
  grid,
  n_basis = 15L,
  degree = 3L,
  pen_order = 2L,
  fpca_variance_explained = 0.99,
  alpha = 0.05,
  n_sim_draws = 2000L,
  seed = 42L
) {
  handle <- FosrHandle$fit(
    ensure_real_matrix(y_curves, "y_curves"),
    ensure_design_mat_or_vec(x, "x"),
    ensure_real_vec(grid, "grid"),
    ensure_scalar_int(n_basis, "n_basis"),
    ensure_scalar_int(degree, "degree"),
    ensure_scalar_int(pen_order, "pen_order"),
    ensure_scalar_real(fpca_variance_explained, "fpca_variance_explained"),
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_int(n_sim_draws, "n_sim_draws"),
    ensure_scalar_int(seed, "seed")
  )
  out <- handle$to_list()
  out$.handle <- handle
  out$call <- match.call()
  class(out) <- c("so_fosr", "list")
  out
}

#' @export
print.so_fosr <- function(x, ...) {
  cat(sprintf(
    "StatOxide Function-on-Scalar Regression (%d predictors, M = %d, edf = %.2f, dispersion = %.4g)\n",
    nrow(x$beta_matrix),
    ncol(x$beta_matrix),
    x$edf_total,
    x$dispersion
  ))
  invisible(x)
}

#' @export
summary.so_fosr <- function(object, ...) {
  print.so_fosr(object, ...)
}

#' @export
coef.so_fosr <- function(object, ...) {
  object$beta_matrix
}

#' @export
predict.so_fosr <- function(object, newdata, ...) {
  object$.handle$predict(ensure_design_mat_or_vec(newdata, "newdata"))
}
