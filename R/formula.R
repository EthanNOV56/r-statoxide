# Layer 1 API: Spline Bases, Orthogonal Polynomials & Contrasts (`so-formula`)

#' Evaluate a B-Spline Regression Basis via StatOxide
#'
#' Fits and evaluates a B-spline regression basis matching R `splines::bs`
#' directly in Rust via `so-formula`.
#'
#' @param x Numeric vector of finite observations.
#' @param df Positive integer degrees of freedom (number of basis columns).
#' @param degree Non-negative integer spline degree (default `3L` for cubic).
#' @param include_intercept Logical; include the intercept basis column?
#'   Default `FALSE`.
#' @returns Numeric matrix of dimension `length(x) x df`.
#' @export
so_bspline_basis <- function(x, df, degree = 3L, include_intercept = FALSE) {
  rs_formula_bspline_basis(
    ensure_real_vec(x, "x"),
    as.integer(df)[1L],
    as.integer(degree)[1L],
    isTRUE(include_intercept)
  )
}

#' Fit a Stateful B-Spline Basis for Out-of-Sample Evaluation
#'
#' Fits knot placement on `x` using `so-formula::BSplineBasis` and returns a
#' stateful basis object that can be evaluated on new points via
#' [so_eval_bspline_basis()].
#'
#' @param x Numeric vector of finite training values.
#' @param df Positive integer degrees of freedom.
#' @param degree Non-negative integer spline degree (default `3L`).
#' @param include_intercept Logical; include intercept column? Default `FALSE`.
#' @returns A list of class `"so_bspline_basis"` containing the native `handle`,
#'   `df`, `degree`, `include_intercept`, `boundary_knots`, `interior_knots`,
#'   and full `knots`.
#' @export
so_fit_bspline_basis <- function(x, df, degree = 3L, include_intercept = FALSE) {
  handle <- BSplineBasisHandle$fit(
    ensure_real_vec(x, "x"),
    as.integer(df)[1L],
    as.integer(degree)[1L],
    isTRUE(include_intercept)
  )
  info <- handle$details()
  info$handle <- handle
  class(info) <- "so_bspline_basis"
  info
}

#' Evaluate a Fitted B-Spline Basis on New Data
#'
#' @param basis A `"so_bspline_basis"` object returned by
#'   [so_fit_bspline_basis()].
#' @param x_new Numeric vector of finite evaluation points.
#' @returns Numeric design matrix of dimension `length(x_new) x basis$df`.
#' @export
so_eval_bspline_basis <- function(basis, x_new) {
  if (!inherits(basis, "so_bspline_basis") || is.null(basis$handle)) {
    stop("`basis` must be an object returned by `so_fit_bspline_basis()`.", call. = FALSE)
  }
  basis$handle$eval(ensure_real_vec(x_new, "x_new"))
}

#' Evaluate a Natural Cubic Spline Basis via StatOxide
#'
#' Fits and evaluates a natural cubic spline basis matching R `splines::ns`
#' directly in Rust via `so-formula`.
#'
#' @param x Numeric vector of finite observations.
#' @param df Positive integer degrees of freedom.
#' @param include_intercept Logical; include intercept column? Default `FALSE`.
#' @returns Numeric matrix of dimension `length(x) x df`.
#' @export
so_natural_spline_basis <- function(x, df, include_intercept = FALSE) {
  rs_formula_natural_spline_basis(
    ensure_real_vec(x, "x"),
    as.integer(df)[1L],
    isTRUE(include_intercept)
  )
}

#' Fit a Stateful Natural Cubic Spline Basis for Out-of-Sample Evaluation
#'
#' Fits knot placement and boundary constraints on `x` using
#' `so-formula::NaturalSplineBasis`.
#'
#' @param x Numeric vector of finite training values.
#' @param df Positive integer degrees of freedom.
#' @param include_intercept Logical; include intercept column? Default `FALSE`.
#' @returns A list of class `"so_natural_spline_basis"` containing `handle`,
#'   `df`, `include_intercept`, `boundary_knots`, and `interior_knots`.
#' @export
so_fit_natural_spline_basis <- function(x, df, include_intercept = FALSE) {
  handle <- NaturalSplineBasisHandle$fit(
    ensure_real_vec(x, "x"),
    as.integer(df)[1L],
    isTRUE(include_intercept)
  )
  info <- handle$details()
  info$handle <- handle
  class(info) <- "so_natural_spline_basis"
  info
}

#' Evaluate a Fitted Natural Cubic Spline Basis on New Data
#'
#' @param basis A `"so_natural_spline_basis"` object returned by
#'   [so_fit_natural_spline_basis()].
#' @param x_new Numeric vector of finite evaluation points.
#' @returns Numeric design matrix of dimension `length(x_new) x basis$df`.
#' @export
so_eval_natural_spline_basis <- function(basis, x_new) {
  if (!inherits(basis, "so_natural_spline_basis") || is.null(basis$handle)) {
    stop("`basis` must be an object returned by `so_fit_natural_spline_basis()`.", call. = FALSE)
  }
  basis$handle$eval(ensure_real_vec(x_new, "x_new"))
}

#' Evaluate Exact Second Derivatives of a Fitted Natural Cubic Spline Basis
#'
#' @param basis A `"so_natural_spline_basis"` object returned by
#'   [so_fit_natural_spline_basis()].
#' @param x_new Numeric vector of finite evaluation points.
#' @returns Numeric matrix of analytic second derivatives of dimension
#'   `length(x_new) x basis$df`.
#' @export
so_eval_natural_spline_second_deriv <- function(basis, x_new) {
  if (!inherits(basis, "so_natural_spline_basis") || is.null(basis$handle)) {
    stop("`basis` must be an object returned by `so_fit_natural_spline_basis()`.", call. = FALSE)
  }
  basis$handle$eval_second_deriv(ensure_real_vec(x_new, "x_new"))
}

#' Evaluate an Orthogonal or Raw Polynomial Basis via StatOxide
#'
#' Computes orthonormal Lanczos/Forsythe or raw polynomial basis matrices
#' matching R `stats::poly` directly in Rust via `so-formula`.
#'
#' @param x Numeric vector of finite observations.
#' @param degree Positive integer polynomial degree (default `1L`).
#' @param raw Logical; evaluate raw monomials instead of orthogonal polynomials?
#'   Default `FALSE`.
#' @returns Numeric matrix of dimension `length(x) x degree`.
#' @export
so_poly_basis <- function(x, degree = 1L, raw = FALSE) {
  rs_formula_poly_basis(
    ensure_real_vec(x, "x"),
    as.integer(degree)[1L],
    isTRUE(raw)
  )
}

#' Fit a Stateful Polynomial Basis for Out-of-Sample Evaluation
#'
#' Fits recurrence parameters on `x` via `so-formula::PolyState` matching R
#' `stats::poly` / `predict.poly`.
#'
#' @param x Numeric vector of finite training values.
#' @param degree Positive integer polynomial degree (default `1L`).
#' @param raw Logical; use raw monomials? Default `FALSE`.
#' @returns A list of class `"so_poly_basis"` containing `handle`, `degree`,
#'   `raw`, `mean`, `alpha`, and `norm2`.
#' @export
so_fit_poly_basis <- function(x, degree = 1L, raw = FALSE) {
  handle <- PolyStateHandle$fit(
    ensure_real_vec(x, "x"),
    as.integer(degree)[1L],
    isTRUE(raw)
  )
  info <- handle$details()
  info$handle <- handle
  class(info) <- "so_poly_basis"
  info
}

#' Evaluate a Fitted Polynomial Basis on New Data
#'
#' @param basis A `"so_poly_basis"` object returned by [so_fit_poly_basis()].
#' @param x_new Numeric vector of finite evaluation points.
#' @returns Numeric design matrix of dimension `length(x_new) x basis$degree`.
#' @export
so_eval_poly_basis <- function(basis, x_new) {
  if (!inherits(basis, "so_poly_basis") || is.null(basis$handle)) {
    stop("`basis` must be an object returned by `so_fit_poly_basis()`.", call. = FALSE)
  }
  basis$handle$eval(ensure_real_vec(x_new, "x_new"))
}

#' Generate a Categorical Contrast Matrix via StatOxide
#'
#' Builds contrast coding matrices matching R `stats::contr.treatment`,
#' `stats::contr.sum`, `stats::contr.helmert`, and `stats::contr.poly` via
#' `so-formula::contrast_matrix`.
#'
#' @param kind Contrast coding scheme: `"treatment"`, `"sum"`, `"helmert"`, or
#'   `"poly"`.
#' @param n_levels Positive integer number of factor levels.
#' @param ref_level 1-based reference level index for `"treatment"` contrasts
#'   (default `1L`).
#' @param full_rank Logical; return full-rank indicator matrix? Default `FALSE`.
#' @param levels Optional character vector of length `n_levels` naming levels.
#' @returns A named list with `matrix` and `names`.
#' @export
so_contrast_matrix <- function(
  kind = c("treatment", "sum", "helmert", "poly"),
  n_levels,
  ref_level = 1L,
  full_rank = FALSE,
  levels = NULL
) {
  kind <- match.arg(kind)
  lvls <- if (is.null(levels)) NULL else as.character(levels)
  rs_formula_contrast_matrix(
    kind,
    as.integer(n_levels)[1L],
    as.integer(ref_level)[1L],
    isTRUE(full_rank),
    lvls
  )
}

#' Parse and Expand a `fixest`-Style Multi-Estimation Formula
#'
#' Expands multi-outcome LHS (`y1 + y2`, `c(y1, y2)`, `sw(y1, y2)`) and stepwise
#' RHS / fixed-effects macros (`sw(...)`, `sw0(...)`, `csw(...)`, `csw0(...)`)
#' directly in Rust via `so-formula::Formula::parse_multi` in canonical
#' `(fe_branch) x (lhs) x (rhs_branch)` Cartesian order.
#'
#' @param formula An R `formula` or character string containing a multi-estimation
#'   formula (e.g., `"y1 + y2 ~ x1 + sw0(x2, x3) | csw0(f1, f2)"`).
#' @returns A named list with `raw`, `lhs_labels`, `rhs_step_labels`,
#'   `fe_step_labels`, `formulas`, and `specs` (each element containing
#'   `formula`, `lhs_label`, `rhs_step_label`, `fe_step_label`, and 1-based
#'   indices `lhs_idx`, `rhs_branch_idx`, `fe_branch_idx`).
#' @export
so_parse_multi <- function(formula) {
  f_str <- canonicalize_formula(formula)
  rs_formula_parse_multi(f_str)
}
