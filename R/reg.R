#' Ordinary Least Squares Regression via StatOxide
#'
#' Fits an OLS linear model by compiling `formula` directly in Rust via
#' `so-formula` and solving via rank-revealing column-pivoted QR / equilibrated
#' Cholesky in `so-reg`. Supports classical, HC0-HC4, HAC (Newey-West), and
#' one-way cluster-robust covariance estimators.
#'
#' @param formula An R `formula` or formula character string.
#' @param data A `data.frame`, `tibble`, `data.table`, named `list`, or
#'   `{nanoarrow}` array/stream.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`, `"HC1"`,
#'   `"HC2"`, `"HC3"`, `"HC4"`, `"HAC"`, or `"Cluster"`.
#' @param cluster Optional cluster grouping vector (required when
#'   `vcov = "Cluster"`). May be either a vector of length `nrow(data)` or the
#'   name of a column in `data`.
#' @param lags Optional integer lag truncation for `vcov = "HAC"`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `c("so_ols", "so_fit")`.
#' @export
so_ols <- function(
  formula,
  data,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  missing = c("omit", "raise", "propagate")
) {
  missing <- match.arg(missing)
  f_str <- canonicalize_formula(formula)
  tbl <- as_so_table(data)
  if (is.character(cluster) && length(cluster) == 1L && cluster %in% names(tbl)) {
    cluster <- tbl[[cluster]]
  }
  handle <- OlsHandle$fit_formula(
    f_str,
    tbl,
    as.character(vcov)[1L],
    missing,
    as_opt_int(lags, "lags"),
    cluster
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
#'   `"HC2"`, `"HC3"`, `"HC4"`, `"HAC"`, or `"Cluster"`.
#' @param cluster Optional cluster grouping vector of length `n`.
#' @param lags Optional integer lag truncation for `vcov = "HAC"`.
#' @param col_names Optional character vector of predictor names (defaults to
#'   `colnames(x)` if present).
#' @returns An S3 object of class `c("so_ols", "so_fit")`.
#' @export
so_ols_fit <- function(
  x,
  y,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  col_names = NULL
) {
  x_mat <- ensure_real_matrix(x, "x")
  y_vec <- ensure_real_vec(y, "y")
  handle <- OlsHandle$fit_matrix(
    x_mat,
    y_vec,
    as.character(vcov)[1L],
    col_names,
    as_opt_int(lags, "lags"),
    cluster
  )
  structure(
    list(
      .handle = handle,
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
#'   `"quasipoisson"`, or `"quasibinomial"`.
#' @param link Optional link function override (`"identity"`, `"log"`, `"logit"`,
#'   `"probit"`, `"cloglog"`, `"inverse"`, `"1/mu^2"`, `"sqrt"`). Defaults to
#'   the canonical link for `family`.
#' @param vcov Covariance estimator: `"OLS"` (default classical/MLE), `"HC0"`,
#'   `"HC1"`, `"HC2"`, `"HC3"`, `"HC4"`, or `"HAC"`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `c("so_glm", "so_fit")`.
#' @export
so_glm <- function(
  formula,
  data,
  family = "gaussian",
  link = NULL,
  vcov = "OLS",
  missing = c("omit", "raise", "propagate")
) {
  missing <- match.arg(missing)
  fam_spec <- resolve_glm_family_link(family, link)
  f_str <- canonicalize_formula(formula)
  tbl <- as_so_table(data)
  handle <- GlmHandle$fit_formula(
    f_str,
    tbl,
    fam_spec$family,
    as.character(vcov)[1L],
    missing,
    fam_spec$link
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
#' @returns An S3 object of class `c("so_glm", "so_fit")`.
#' @export
so_glm_fit <- function(
  x,
  y,
  family = "gaussian",
  link = NULL,
  vcov = "OLS",
  col_names = NULL
) {
  fam_spec <- resolve_glm_family_link(family, link)
  handle <- GlmHandle$fit_matrix(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    fam_spec$family,
    as.character(vcov)[1L],
    col_names,
    fam_spec$link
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
#' `||y - b0 - X b||_2^2 + lambda ||b||_2^2` via thin SVD in `so-reg`.
#'
#' @param x Numeric predictor matrix (`n x p`), without an intercept column when
#'   `fit_intercept = TRUE`.
#' @param y Numeric response vector of length `n`.
#' @param lambda Non-negative L2 penalty strength (default `1.0`).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param col_names Optional character vector of predictor names.
#' @returns An S3 object of class `c("so_penalized", "so_fit")`.
#' @export
so_ridge <- function(x, y, lambda = 1.0, fit_intercept = TRUE, col_names = NULL) {
  handle <- PenalizedHandle$fit_ridge(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(lambda)[1L],
    isTRUE(fit_intercept),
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
#' @returns An S3 object of class `c("so_penalized", "so_fit")`.
#' @export
so_lasso <- function(
  x,
  y,
  lambda = 0.1,
  alpha = 1.0,
  fit_intercept = TRUE,
  col_names = NULL
) {
  handle <- PenalizedHandle$fit_lasso(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(lambda)[1L],
    as.double(alpha)[1L],
    isTRUE(fit_intercept),
    col_names
  )
  structure(
    list(.handle = handle, call = match.call()),
    class = c("so_penalized", "so_fit")
  )
}
