# Layer 1 API: Numerical Optimization (`so-optim`)

#' One-Dimensional Root Finding via Brent-Dekker Algorithm
#'
#' Finds a root `x` in `[lower, upper]` satisfying `f(x) = 0` using StatOxide's
#' Brent-Dekker solver (`so-optim`) with inverse quadratic interpolation,
#' secant steps, and guaranteed bisection fallback.
#'
#' @param f An R function taking a numeric scalar and returning a numeric scalar.
#' @param lower Numeric lower bracket endpoint (`lower < upper`).
#' @param upper Numeric upper bracket endpoint (`f(lower)` and `f(upper)` must
#'   have opposite signs unless an endpoint is an exact root).
#' @param tol Positive convergence tolerance (default `1e-12`).
#' @param max_iter Maximum number of iterations (default `200L`).
#' @returns A named list with `root` and `f_root`.
#' @export
so_brent_root <- function(f, lower, upper, tol = 1e-12, max_iter = 200L) {
  if (!is.function(f)) {
    stop("`f` must be an R function.", call. = FALSE)
  }
  rs_optim_brent_root(
    f,
    as.double(lower)[1L],
    as.double(upper)[1L],
    as.double(tol)[1L],
    as.integer(max_iter)[1L]
  )
}

#' One-Dimensional Unimodal Minimization via Brent's Method
#'
#' Minimizes a scalar function `f` on `[lower, upper]` using StatOxide's Brent
#' parabolic/golden-section minimizer (`so-optim`).
#'
#' @param f An R function taking a numeric scalar and returning a numeric scalar.
#' @param lower Numeric lower bracket endpoint.
#' @param upper Numeric upper bracket endpoint.
#' @param tol Positive convergence tolerance (default `1e-12`).
#' @param max_iter Maximum number of iterations (default `500L`).
#' @returns A named list with `minimum` and `objective`.
#' @export
so_brent_min <- function(f, lower, upper, tol = 1e-12, max_iter = 500L) {
  if (!is.function(f)) {
    stop("`f` must be an R function.", call. = FALSE)
  }
  rs_optim_brent_min(
    f,
    as.double(lower)[1L],
    as.double(upper)[1L],
    as.double(tol)[1L],
    as.integer(max_iter)[1L]
  )
}

#' Box-Constrained L-BFGS-B Optimization via StatOxide
#'
#' Minimizes a smooth objective `fn(x)` subject to optional box constraints
#' `lower <= x <= upper` using StatOxide's Byrd-Lu-Nocedal-Zhu L-BFGS-B solver
#' (`so-optim`). When `gr` is `NULL`, central finite differences are computed
#' automatically in Rust.
#'
#' @param par Numeric vector of initial parameter values.
#' @param fn Objective function taking a numeric vector and returning a numeric
#'   scalar.
#' @param gr Optional gradient function taking a numeric vector and returning a
#'   numeric vector of the same length as `par`.
#' @param lower Optional numeric scalar or vector of lower bounds (`-Inf` for
#'   unbounded coordinates).
#' @param upper Optional numeric scalar or vector of upper bounds (`Inf` for
#'   unbounded coordinates).
#' @param max_iter Maximum iterations (default `500L`).
#' @param grad_tol Projected gradient infinity-norm tolerance (default `1e-8`).
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, and `status`.
#' @export
so_lbfgs_b <- function(
  par,
  fn,
  gr = NULL,
  lower = NULL,
  upper = NULL,
  max_iter = 500L,
  grad_tol = 1e-8
) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function.", call. = FALSE)
  }
  if (!is.null(gr) && !is.function(gr)) {
    stop("`gr` must be an R function or NULL.", call. = FALSE)
  }
  rs_optim_lbfgs_b(
    ensure_real_vec(par, "par"),
    fn,
    as.integer(max_iter)[1L],
    as.double(grad_tol)[1L],
    gr,
    if (is.null(lower)) NULL else ensure_real_vec(lower, "lower"),
    if (is.null(upper)) NULL else ensure_real_vec(upper, "upper")
  )
}

#' Derivative-Free Nelder-Mead Simplex Minimization via StatOxide
#'
#' Minimizes a scalar function `fn(x)` without derivatives using StatOxide's
#' Gao-Han (2012) adaptive Nelder-Mead simplex solver (`so-optim`).
#'
#' @param par Numeric vector of initial parameter values.
#' @param fn Objective function taking a numeric vector and returning a numeric
#'   scalar.
#' @param max_iter Optional integer maximum iteration budget.
#' @param f_tol Function-value simplex spread tolerance (default `1e-12`).
#' @param x_tol Parameter simplex diameter tolerance (default `1e-12`).
#' @param adaptive Logical; use Gao-Han (2012) dimension-adaptive simplex
#'   parameters? Default `TRUE`.
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, and `status`.
#' @export
so_nelder_mead <- function(
  par,
  fn,
  max_iter = NULL,
  f_tol = 1e-12,
  x_tol = 1e-12,
  adaptive = TRUE
) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function.", call. = FALSE)
  }
  rs_optim_nelder_mead(
    ensure_real_vec(par, "par"),
    fn,
    as.double(f_tol)[1L],
    as.double(x_tol)[1L],
    isTRUE(adaptive),
    as_opt_int(max_iter, "max_iter")
  )
}

#' Convex Quadratic Programming via Mehrotra Predictor-Corrector IPM
#'
#' Solves `min 0.5 * x' H x + c' x` subject to optional linear equalities
#' `A x = b` and linear inequalities `G x <= h` via StatOxide's primal-dual
#' interior-point solver (`so-optim`).
#'
#' @param H Symmetric positive (semi-)definite Hessian matrix (`n x n`).
#' @param c Linear objective vector of length `n`.
#' @param A Optional equality constraint matrix (`p x n`).
#' @param b Optional equality right-hand-side vector of length `p`.
#' @param G Optional inequality constraint matrix (`m x n`).
#' @param h Optional inequality right-hand-side vector of length `m`.
#' @param max_iter Maximum IPM iterations (default `200L`).
#' @param tol Relative KKT optimality tolerance (default `1e-10`).
#' @returns A named list with primal solution `x`, dual multipliers `y`/`z`,
#'   slacks `s`, `objective`, KKT residuals, `iterations`, `converged`, and
#'   `status`.
#' @export
so_solve_qp <- function(
  H,
  c,
  A = NULL,
  b = NULL,
  G = NULL,
  h = NULL,
  max_iter = 200L,
  tol = 1e-10
) {
  rs_optim_solve_qp(
    ensure_real_matrix(H, "H"),
    ensure_real_vec(c, "c"),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    if (is.null(A)) NULL else ensure_real_matrix(A, "A"),
    if (is.null(b)) NULL else ensure_real_vec(b, "b"),
    if (is.null(G)) NULL else ensure_real_matrix(G, "G"),
    if (is.null(h)) NULL else ensure_real_vec(h, "h")
  )
}

#' Standard-Form Linear Programming via Mehrotra Predictor-Corrector IPM
#'
#' Solves `min c' x` subject to `A x = b, x >= 0` via StatOxide's primal-dual
#' interior-point solver (`so-optim`).
#'
#' @param c Linear objective vector of length `n`.
#' @param A Equality constraint matrix (`m x n`).
#' @param b Right-hand-side vector of length `m`.
#' @param max_iter Maximum IPM iterations (default `200L`).
#' @param tol Relative KKT optimality tolerance (default `1e-10`).
#' @returns A named list with primal solution `x`, dual variables `y`/`s`,
#'   `objective`, KKT residuals, `iterations`, `converged`, and `status`.
#' @export
so_solve_lp <- function(c, A, b, max_iter = 200L, tol = 1e-10) {
  rs_optim_solve_lp(
    ensure_real_vec(c, "c"),
    ensure_real_matrix(A, "A"),
    ensure_real_vec(b, "b"),
    as.integer(max_iter)[1L],
    as.double(tol)[1L]
  )
}

#' Non-Negative Least Squares (NNLS) via StatOxide
#'
#' Minimizes `||y - X b||_2^2` subject to `b >= 0` using StatOxide's exact
#' KKT-verified coordinate descent solver (`so-optim`).
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param max_iter Maximum coordinate-descent sweeps (default `10000L`).
#' @param tol KKT optimality tolerance (default `1e-10`).
#' @returns A named list with `coef`, `residual_norm`, `max_kkt_violation`,
#'   `iterations`, and `converged`.
#' @export
so_nnls <- function(x, y, max_iter = 10000L, tol = 1e-10) {
  rs_optim_nnls(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(max_iter)[1L],
    as.double(tol)[1L]
  )
}

#' Weighted ElasticNet Coordinate Descent via StatOxide
#'
#' Minimizes weighted ElasticNet least squares using StatOxide's active-set
#' coordinate descent solver (`so-optim`) with exact KKT verification.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param lambda Non-negative penalty strength (default `0.1`).
#' @param alpha L1/L2 mixing parameter in `[0, 1]` (default `1.0`).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param non_negative Logical; constrain coefficients `>= 0`? Default `FALSE`.
#' @param weights Optional non-negative observation weights of length `n`.
#' @param max_iter Maximum coordinate-descent sweeps (default `10000L`).
#' @param tol Exact subgradient KKT tolerance (default `1e-10`).
#' @returns A named list with `intercept`, `coef`, `lambda`, `objective`,
#'   `max_kkt_violation`, `iterations`, and `converged`.
#' @export
so_elastic_net_cd <- function(
  x,
  y,
  lambda = 0.1,
  alpha = 1.0,
  fit_intercept = TRUE,
  non_negative = FALSE,
  weights = NULL,
  max_iter = 10000L,
  tol = 1e-10
) {
  rs_optim_elastic_net_cd(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(lambda)[1L],
    as.double(alpha)[1L],
    isTRUE(fit_intercept),
    isTRUE(non_negative),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
}

#' Euclidean Projection onto the Probability Simplex
#'
#' Projects `v` onto `{x >= 0 : sum(x) = radius}` using Duchi's exact
#' `O(p log p)` algorithm in `so-optim`.
#'
#' @param v Numeric vector.
#' @param radius Positive simplex radius (default `1.0`).
#' @returns Projected numeric vector summing to `radius`.
#' @export
so_project_simplex <- function(v, radius = 1.0) {
  rs_optim_project_simplex(ensure_real_vec(v, "v"), as.double(radius)[1L])
}

#' Quantile Regression via Portnoy-Koenker Interior-Point LP
#'
#' Solves check-loss quantile regression at quantile `tau` via StatOxide's
#' bounded-dual Mehrotra IPM LP solver (`so-optim`).
#'
#' @param x Numeric design matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param tau Quantile level strictly in `(0, 1)` (default `0.5`).
#' @param max_iter Maximum IPM iterations (default `200L`).
#' @param tol Relative KKT optimality tolerance (default `1e-10`).
#' @returns A named list with `coef`, `check_loss`, `iterations`, and
#'   `converged`.
#' @export
so_solve_quantile_lp <- function(x, y, tau = 0.5, max_iter = 200L, tol = 1e-10) {
  rs_optim_solve_quantile_lp(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(tau)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L]
  )
}
