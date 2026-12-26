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

#' One-Dimensional Unimodal Minimization via Golden-Section Search
#'
#' Minimizes a scalar function `f` on `[lower, upper]` using StatOxide's
#' golden-section search (`so-optim::golden_section_min`).
#'
#' @param f An R function taking a numeric scalar and returning a numeric scalar.
#' @param lower Numeric lower bracket endpoint.
#' @param upper Numeric upper bracket endpoint.
#' @param tol Positive convergence tolerance (default `1e-12`).
#' @param max_iter Maximum number of iterations (default `500L`).
#' @returns A named list with `minimum` and `objective`.
#' @export
so_golden_section_min <- function(f, lower, upper, tol = 1e-12, max_iter = 500L) {
  if (!is.function(f)) {
    stop("`f` must be an R function.", call. = FALSE)
  }
  rs_optim_golden_section_min(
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
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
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

#' Dense BFGS Quasi-Newton Optimization via StatOxide
#'
#' Minimizes a smooth unconstrained objective `fn(x)` with Strong Wolfe line
#' search via `so-optim::minimize_bfgs`. Returns the final inverse Hessian
#' approximation in `inv_hessian`.
#'
#' @param par Numeric vector of initial parameter values.
#' @param fn Objective function taking a numeric vector and returning a scalar.
#' @param gr Optional gradient function (uses central finite differences when
#'   `NULL`).
#' @param max_iter Maximum iterations (default `500L`).
#' @param grad_tol Gradient infinity-norm tolerance (default `1e-8`).
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
#' @export
so_bfgs <- function(par, fn, gr = NULL, max_iter = 500L, grad_tol = 1e-8) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function.", call. = FALSE)
  }
  if (!is.null(gr) && !is.function(gr)) {
    stop("`gr` must be an R function or NULL.", call. = FALSE)
  }
  rs_optim_bfgs(
    ensure_real_vec(par, "par"),
    fn,
    as.integer(max_iter)[1L],
    as.double(grad_tol)[1L],
    gr
  )
}

#' Limited-Memory L-BFGS Optimization via StatOxide
#'
#' Minimizes a smooth unconstrained objective `fn(x)` using cyclic L-BFGS with
#' Strong Wolfe line search (`so-optim::minimize_lbfgs`).
#'
#' @param par Numeric vector of initial parameter values.
#' @param fn Objective function taking a numeric vector and returning a scalar.
#' @param gr Optional gradient function (uses central finite differences when
#'   `NULL`).
#' @param memory Positive integer history size `m` (default `10L`).
#' @param max_iter Maximum iterations (default `500L`).
#' @param grad_tol Gradient infinity-norm tolerance (default `1e-8`).
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
#' @export
so_lbfgs <- function(par, fn, gr = NULL, memory = 10L, max_iter = 500L, grad_tol = 1e-8) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function.", call. = FALSE)
  }
  if (!is.null(gr) && !is.function(gr)) {
    stop("`gr` must be an R function or NULL.", call. = FALSE)
  }
  rs_optim_lbfgs(
    ensure_real_vec(par, "par"),
    fn,
    as.integer(memory)[1L],
    as.integer(max_iter)[1L],
    as.double(grad_tol)[1L],
    gr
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
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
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

#' Derivative-Free Powell Direction-Set Minimization via StatOxide
#'
#' Minimizes a scalar function `fn(x)` without derivatives using Powell's
#' conjugate direction-set method (`so-optim::powell`).
#'
#' @param par Numeric vector of initial parameter values.
#' @param fn Objective function taking a numeric vector and returning a scalar.
#' @param max_iter Maximum outer direction-set cycles (default `500L`).
#' @param f_tol Relative objective tolerance (default `1e-12`).
#' @param x_tol Infinity-norm step tolerance (default `1e-12`).
#' @param line_tol 1D Brent line-minimization tolerance (default `1e-12`).
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
#' @export
so_powell <- function(
  par,
  fn,
  max_iter = 500L,
  f_tol = 1e-12,
  x_tol = 1e-12,
  line_tol = 1e-12
) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function.", call. = FALSE)
  }
  rs_optim_powell(
    ensure_real_vec(par, "par"),
    fn,
    as.integer(max_iter)[1L],
    as.double(f_tol)[1L],
    as.double(x_tol)[1L],
    as.double(line_tol)[1L]
  )
}

#' Trust-Region Newton-CG Minimization via StatOxide
#'
#' Minimizes a twice-differentiable objective `fn(x)` using Steihaug-Toint
#' truncated conjugate gradients (`so-optim::minimize_trust_region_ncg`). Provide
#' both `gr(x)` and Hessian-vector product `hvp(x, v)` for exact second-order
#' steps, or leave both `NULL` for automatic finite-difference derivatives.
#'
#' @param par Numeric vector of initial parameter values.
#' @param fn Objective function taking a numeric vector and returning a scalar.
#' @param gr Optional gradient function `gr(x)`.
#' @param hvp Optional Hessian-vector product function `hvp(x, v)`.
#' @param max_iter Maximum outer iterations (default `500L`).
#' @param grad_tol Gradient infinity-norm tolerance (default `1e-8`).
#' @param initial_radius Initial trust-region radius (default `1.0`).
#' @param max_radius Maximum trust-region radius (default `100.0`).
#' @param eta Step acceptance threshold in `(0, 0.25)` (default `0.15`).
#' @param cg_max_iter Optional integer maximum inner CG iterations.
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
#' @export
so_trust_region_ncg <- function(
  par,
  fn,
  gr = NULL,
  hvp = NULL,
  max_iter = 500L,
  grad_tol = 1e-8,
  initial_radius = 1.0,
  max_radius = 100.0,
  eta = 0.15,
  cg_max_iter = NULL
) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function.", call. = FALSE)
  }
  if (!is.null(gr) && !is.function(gr)) {
    stop("`gr` must be an R function or NULL.", call. = FALSE)
  }
  if (!is.null(hvp) && !is.function(hvp)) {
    stop("`hvp` must be an R function or NULL.", call. = FALSE)
  }
  rs_optim_trust_region_ncg(
    ensure_real_vec(par, "par"),
    fn,
    as.integer(max_iter)[1L],
    as.double(grad_tol)[1L],
    as.double(initial_radius)[1L],
    as.double(max_radius)[1L],
    as.double(eta)[1L],
    gr,
    hvp,
    as_opt_int(cg_max_iter, "cg_max_iter")
  )
}

#' Nonlinear Least Squares via Levenberg-Marquardt
#'
#' Minimizes `0.5 * sum(residuals(par)^2)` using StatOxide's Nielsen-damped
#' QR-augmented Levenberg-Marquardt solver (`so-optim::minimize_levenberg_marquardt`).
#'
#' @param par Numeric vector of initial parameter values.
#' @param residuals Function taking `par` and returning a numeric residual vector.
#' @param jacobian Optional function taking `par` and returning the `m x p`
#'   Jacobian matrix (uses central finite differences when `NULL`).
#' @param max_iter Maximum iterations (default `500L`).
#' @param grad_tol Optimality tolerance (default `1e-10`).
#' @param initial_damping Positive initial damping multiplier (default `1e-3`).
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
#' @export
so_levenberg_marquardt <- function(
  par,
  residuals,
  jacobian = NULL,
  max_iter = 500L,
  grad_tol = 1e-10,
  initial_damping = 1e-3
) {
  if (!is.function(residuals)) {
    stop("`residuals` must be an R function.", call. = FALSE)
  }
  if (!is.null(jacobian) && !is.function(jacobian)) {
    stop("`jacobian` must be an R function or NULL.", call. = FALSE)
  }
  rs_optim_levenberg_marquardt(
    ensure_real_vec(par, "par"),
    residuals,
    as.integer(max_iter)[1L],
    as.double(grad_tol)[1L],
    as.double(initial_damping)[1L],
    jacobian
  )
}

#' Composite Convex Minimization via Accelerated FISTA
#'
#' Minimizes `fn(x) + g(x)` via Beck-Teboulle FISTA with Lipschitz backtracking
#' and O'Donoghue-Candes adaptive gradient restart (`so-optim::minimize_fista`).
#'
#' @param par Numeric vector of initial parameter values.
#' @param fn Smooth objective function `fn(x)`.
#' @param prox Proximal operator `prox(v, step)` returning a numeric vector of
#'   length `length(par)`.
#' @param gr Optional gradient function `gr(x)` (uses central finite differences
#'   when `NULL`).
#' @param step_size Positive initial step size `1 / L0` (default `1.0`).
#' @param max_iter Maximum iterations (default `1000L`).
#' @param grad_tol Proximal gradient mapping tolerance (default `1e-8`).
#' @param adaptive_restart Logical; enable adaptive gradient restart? Default `TRUE`.
#' @returns A named list with `par`, `value`, `grad`, `grad_norm`, `iterations`,
#'   `n_evals`, `converged`, `status`, and `inv_hessian`.
#' @export
so_fista <- function(
  par,
  fn,
  prox,
  gr = NULL,
  step_size = 1.0,
  max_iter = 1000L,
  grad_tol = 1e-8,
  adaptive_restart = TRUE
) {
  if (!is.function(fn)) {
    stop("`fn` must be an R function.", call. = FALSE)
  }
  if (!is.function(prox)) {
    stop("`prox` must be an R function.", call. = FALSE)
  }
  if (!is.null(gr) && !is.function(gr)) {
    stop("`gr` must be an R function or NULL.", call. = FALSE)
  }
  rs_optim_fista(
    ensure_real_vec(par, "par"),
    fn,
    prox,
    as.double(step_size)[1L],
    as.integer(max_iter)[1L],
    as.double(grad_tol)[1L],
    isTRUE(adaptive_restart),
    gr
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

#' Compute ElasticNet Entry Penalty `lambda_max`
#'
#' Computes the smallest penalty `lambda_max` at which the ElasticNet solution
#' is identically zero (`so-optim::compute_lambda_max`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param alpha L1/L2 mixing parameter in `(0, 1]` (default `1.0`).
#' @param standardize Logical; standardize columns before computing
#'   `lambda_max`? Default `FALSE`.
#' @param fit_intercept Logical; include an unpenalized intercept? Default `TRUE`.
#' @param weights Optional non-negative observation weights of length `n`.
#' @returns Numeric scalar `lambda_max`.
#' @export
so_compute_lambda_max <- function(
  x,
  y,
  alpha = 1.0,
  standardize = FALSE,
  fit_intercept = TRUE,
  weights = NULL
) {
  rs_optim_compute_lambda_max(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(alpha)[1L],
    isTRUE(standardize),
    isTRUE(fit_intercept),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
}

#' Warm-Started ElasticNet Regularization Path via StatOxide
#'
#' Solves an ElasticNet path across `lambdas` using active-set coordinate
#' descent with Tibshirani sequential strong rules (`so-optim::solve_elastic_net_path`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param lambdas Numeric vector of non-negative penalty values.
#' @param alpha L1/L2 mixing parameter in `[0, 1]` (default `1.0`).
#' @param standardize Logical; standardize columns internally and unscale
#'   coefficients back to original feature scale? Default `FALSE`.
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param non_negative Logical; constrain coefficients `>= 0`? Default `FALSE`.
#' @param weights Optional non-negative observation weights of length `n`.
#' @param penalty_factors Optional non-negative per-feature penalty multipliers
#'   of length `p`.
#' @param max_iter Maximum sweeps per lambda (default `10000L`).
#' @param tol Subgradient KKT tolerance (default `1e-8`).
#' @returns A named list with `lambdas`, `intercepts`, `coefs` (`k x p` matrix),
#'   `objectives`, `max_kkt_violations`, `iterations`, and `converged`.
#' @export
so_elastic_net_path <- function(
  x,
  y,
  lambdas,
  alpha = 1.0,
  standardize = FALSE,
  fit_intercept = TRUE,
  non_negative = FALSE,
  weights = NULL,
  penalty_factors = NULL,
  max_iter = 10000L,
  tol = 1e-8
) {
  rs_optim_elastic_net_path(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_real_vec(lambdas, "lambdas"),
    as.double(alpha)[1L],
    isTRUE(standardize),
    isTRUE(fit_intercept),
    isTRUE(non_negative),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    if (is.null(penalty_factors)) NULL else ensure_real_vec(penalty_factors, "penalty_factors")
  )
}

#' ElasticNet Coordinate Descent from Sufficient Gram Statistics
#'
#' Solves ElasticNet directly from `p x p` sufficient statistics
#' `(xtx, xty, n)` via `so-optim::solve_elastic_net_gram_cd`.
#'
#' @param xtx Symmetric `p x p` Gram matrix.
#' @param xty Length-`p` cross-product vector.
#' @param n Positive integer observation count.
#' @param lambda Non-negative penalty strength (default `0.1`).
#' @param alpha L1/L2 mixing parameter in `[0, 1]` (default `1.0`).
#' @param fit_intercept Optional logical; defaults to `TRUE` when `x_mean` or
#'   `y_mean` is supplied, else `FALSE`.
#' @param non_negative Logical; constrain coefficients `>= 0`? Default `FALSE`.
#' @param x_mean Optional length-`p` vector of feature means.
#' @param y_mean Optional scalar response mean.
#' @param warm_start Optional length-`p` warm-start coefficient vector.
#' @param penalty_factors Optional length-`p` penalty multipliers.
#' @param max_iter Maximum coordinate-descent sweeps (default `10000L`).
#' @param tol Exact subgradient KKT tolerance (default `1e-10`).
#' @returns A named list with `intercept`, `coef`, `lambda`, `objective`,
#'   `max_kkt_violation`, `iterations`, and `converged`.
#' @export
so_elastic_net_gram_cd <- function(
  xtx,
  xty,
  n,
  lambda = 0.1,
  alpha = 1.0,
  fit_intercept = NULL,
  non_negative = FALSE,
  x_mean = NULL,
  y_mean = NULL,
  warm_start = NULL,
  penalty_factors = NULL,
  max_iter = 10000L,
  tol = 1e-10
) {
  fit_int <- if (is.null(fit_intercept)) {
    !is.null(x_mean) || !is.null(y_mean)
  } else {
    isTRUE(fit_intercept)
  }
  rs_optim_elastic_net_gram_cd(
    ensure_real_matrix(xtx, "xtx"),
    ensure_real_vec(xty, "xty"),
    as.integer(n)[1L],
    as.double(lambda)[1L],
    as.double(alpha)[1L],
    fit_int,
    isTRUE(non_negative),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    if (is.null(x_mean)) NULL else ensure_real_vec(x_mean, "x_mean"),
    if (is.null(y_mean)) NULL else as.double(y_mean)[1L],
    if (is.null(warm_start)) NULL else ensure_real_vec(warm_start, "warm_start"),
    if (is.null(penalty_factors)) NULL else ensure_real_vec(penalty_factors, "penalty_factors")
  )
}

#' ElasticNet Regularization Path from Sufficient Gram Statistics
#'
#' Solves a warm-started ElasticNet regularization path across `lambdas`
#' directly from `p x p` sufficient statistics (`so-optim::solve_elastic_net_gram_path`).
#'
#' @param xtx Symmetric `p x p` Gram matrix.
#' @param xty Length-`p` cross-product vector.
#' @param n Positive integer observation count.
#' @param lambdas Numeric vector of non-negative penalty values.
#' @param alpha L1/L2 mixing parameter in `[0, 1]` (default `1.0`).
#' @param fit_intercept Optional logical; defaults to `TRUE` when `x_mean` or
#'   `y_mean` is supplied, else `FALSE`.
#' @param non_negative Logical; constrain coefficients `>= 0`? Default `FALSE`.
#' @param x_mean Optional length-`p` vector of feature means.
#' @param y_mean Optional scalar response mean.
#' @param penalty_factors Optional length-`p` penalty multipliers.
#' @param max_iter Maximum sweeps per lambda (default `10000L`).
#' @param tol Subgradient KKT tolerance (default `1e-8`).
#' @returns A named list with `lambdas`, `intercepts`, `coefs` (`k x p` matrix),
#'   `objectives`, `max_kkt_violations`, `iterations`, and `converged`.
#' @export
so_elastic_net_gram_path <- function(
  xtx,
  xty,
  n,
  lambdas,
  alpha = 1.0,
  fit_intercept = NULL,
  non_negative = FALSE,
  x_mean = NULL,
  y_mean = NULL,
  penalty_factors = NULL,
  max_iter = 10000L,
  tol = 1e-8
) {
  fit_int <- if (is.null(fit_intercept)) {
    !is.null(x_mean) || !is.null(y_mean)
  } else {
    isTRUE(fit_intercept)
  }
  rs_optim_elastic_net_gram_path(
    ensure_real_matrix(xtx, "xtx"),
    ensure_real_vec(xty, "xty"),
    as.integer(n)[1L],
    ensure_real_vec(lambdas, "lambdas"),
    as.double(alpha)[1L],
    fit_int,
    isTRUE(non_negative),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    if (is.null(x_mean)) NULL else ensure_real_vec(x_mean, "x_mean"),
    if (is.null(y_mean)) NULL else as.double(y_mean)[1L],
    if (is.null(penalty_factors)) NULL else ensure_real_vec(penalty_factors, "penalty_factors")
  )
}

#' Non-Negative Gram-Matrix Ridge Active-Set Solver
#'
#' Solves the non-negative quadratic program over a PSD Gram matrix via
#' Lawson-Hanson active-set pivoting
#' (`so-optim::solve_non_negative_gram_ridge_active_set`).
#'
#' @param g_psd Symmetric PSD `p x p` Gram matrix.
#' @param xty Length-`p` cross-product vector.
#' @param n Positive integer observation count.
#' @param lambda Non-negative ridge penalty (default `0.0`).
#' @param init_coef Optional length-`p` warm-start coefficient vector.
#' @param tol Positive optimality tolerance (default `1e-12`).
#' @returns Numeric vector of non-negative coefficients.
#' @export
so_nn_gram_ridge_active_set <- function(
  g_psd,
  xty,
  n,
  lambda = 0.0,
  init_coef = NULL,
  tol = 1e-12
) {
  rs_optim_nn_gram_ridge_active_set(
    ensure_real_matrix(g_psd, "g_psd"),
    ensure_real_vec(xty, "xty"),
    as.integer(n)[1L],
    as.double(lambda)[1L],
    as.double(tol)[1L],
    if (is.null(init_coef)) NULL else ensure_real_vec(init_coef, "init_coef")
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

#' Euclidean Projection onto the Box-Constrained Simplex Hyperplane
#'
#' Projects `v` onto `{x : lb <= x <= ub, sum(x) = target_sum}` via
#' `so-optim::project_box_simplex`. Supports scalar or vector bounds including
#' `-Inf` and `Inf`.
#'
#' @param v Numeric vector.
#' @param lb Numeric scalar or vector of lower bounds.
#' @param ub Numeric scalar or vector of upper bounds.
#' @param target_sum Target hyperplane sum (default `1.0`).
#' @returns Projected numeric vector.
#' @export
so_project_box_simplex <- function(v, lb, ub, target_sum = 1.0) {
  rs_optim_project_box_simplex(
    ensure_real_vec(v, "v"),
    ensure_real_vec(lb, "lb"),
    ensure_real_vec(ub, "ub"),
    as.double(target_sum)[1L]
  )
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

#' Composite Convex Quadratic Programming via Over-Relaxed Woodbury-ADMM
#'
#' Solves the composite convex quadratic program with low-rank-plus-diagonal
#' curvature, separable L1 center regularization, coordinate box bounds, and
#' two-sided linear band constraints via `so-optim::solve_woodbury_admm_qp`:
#'
#' `min 0.5 * x' (diag(diag_q) + gamma * B' B) x + c' x + sum(lam_i * |x_i - x0_i|)`
#' subject to `lb <= x <= ub` and `a_lo <= A x <= a_hi`.
#'
#' @param diag_q Numeric vector of non-negative diagonal curvature entries
#'   (length `n`).
#' @param c Numeric linear cost vector (length `n`).
#' @param low_rank_b Optional numeric `k x n` low-rank curvature factor matrix.
#' @param gamma Non-negative scalar multiplier on `t(B) %*% B` (default `1.0`).
#' @param l1_weight Optional `NULL`, non-negative scalar, or length-`n` numeric
#'   vector of coordinate-wise L1 penalty weights.
#' @param l1_center Optional numeric length-`n` L1 regularization center vector
#'   (defaults to zero).
#' @param lb Optional numeric scalar or length-`n` vector of coordinate lower
#'   bounds (`-Inf` allowed; default `-Inf`).
#' @param ub Optional numeric scalar or length-`n` vector of coordinate upper
#'   bounds (`Inf` allowed; default `Inf`).
#' @param a_mat Optional numeric `m x n` linear constraint matrix `A`.
#' @param a_lo Optional numeric scalar or length-`m` lower bounds on `A x`.
#' @param a_hi Optional numeric scalar or length-`m` upper bounds on `A x`.
#' @param rho Optional strictly positive initial ADMM consensus penalty.
#' @param alpha_relax Over-relaxation parameter in `[1.0, 1.95]` (default `1.6`).
#' @param tol Strictly positive relative KKT tolerance (default `1e-7`).
#' @param max_iter Positive integer maximum ADMM iterations (default `1200L`).
#' @param adaptive_rho Logical; enable adaptive `rho` balancing? Default `TRUE`.
#' @param warm_start Optional named list returned as `$warm_start` by a previous
#'   call of the same dimensions `(n, m)`.
#' @returns A named list with `x`, `objective`, `primal_residual`,
#'   `dual_residual`, `max_constraint_violation`, `iterations`, `converged`,
#'   `status`, and `warm_start`.
#' @export
so_solve_woodbury_admm_qp <- function(
  diag_q,
  c,
  low_rank_b = NULL,
  gamma = 1.0,
  l1_weight = NULL,
  l1_center = NULL,
  lb = NULL,
  ub = NULL,
  a_mat = NULL,
  a_lo = NULL,
  a_hi = NULL,
  rho = NULL,
  alpha_relax = 1.6,
  tol = 1e-7,
  max_iter = 1200L,
  adaptive_rho = TRUE,
  warm_start = NULL
) {
  if (!is.null(warm_start) && !is.list(warm_start)) {
    stop("`warm_start` must be a named list or NULL.", call. = FALSE)
  }
  rs_optim_solve_woodbury_admm_qp(
    ensure_real_vec(diag_q, "diag_q"),
    ensure_real_vec(c, "c"),
    as.double(gamma)[1L],
    as.double(alpha_relax)[1L],
    as.double(tol)[1L],
    as.integer(max_iter)[1L],
    isTRUE(adaptive_rho),
    if (is.null(low_rank_b)) NULL else ensure_real_matrix(low_rank_b, "low_rank_b"),
    if (is.null(l1_weight)) NULL else ensure_real_vec(l1_weight, "l1_weight"),
    if (is.null(l1_center)) NULL else ensure_real_vec(l1_center, "l1_center"),
    if (is.null(lb)) NULL else ensure_real_vec(lb, "lb"),
    if (is.null(ub)) NULL else ensure_real_vec(ub, "ub"),
    if (is.null(a_mat)) NULL else ensure_real_matrix(a_mat, "a_mat"),
    if (is.null(a_lo)) NULL else ensure_real_vec(a_lo, "a_lo"),
    if (is.null(a_hi)) NULL else ensure_real_vec(a_hi, "a_hi"),
    if (is.null(rho)) NULL else as.double(rho)[1L],
    warm_start
  )
}

#' Strictly Convex Positive-Orthant Log-Barrier Quadratic Programming
#'
#' Solves `min_{y > 0} 0.5 * y' Q y - sum(b_i * log(y_i))` for symmetric PSD
#' `Q` (with no non-negative nullspace ray) and strictly positive barrier
#' weights `b > 0` via dyadic-equilibrated Spinu self-concordant damped Newton
#' with cancellation-free cyclical coordinate descent fallback
#' (`so-optim::solve_log_barrier_qp`).
#'
#' @param q Symmetric positive-semidefinite numeric matrix (`n x n`).
#' @param b Strictly positive numeric barrier weight vector (length `n`).
#' @param tol Strictly positive dual-metric KKT optimality tolerance
#'   (default `1e-10`).
#' @param max_newton_iter Non-negative integer maximum damped Newton iterations
#'   (default `100L`).
#' @param max_ccd_iter Non-negative integer maximum cyclical coordinate descent
#'   fallback sweeps (`0L` disables CCD fallback; default `5000L`).
#' @returns A named list with `y`, `weights` (simplex-normalized `y`),
#'   `contributions` (`w_i * (Q w)_i / (w' Q w)`), `objective`,
#'   `max_kkt_error`, `iterations`, `converged`, `used_ccd_fallback`, and
#'   `status`.
#' @export
so_solve_log_barrier_qp <- function(
  q,
  b,
  tol = 1e-10,
  max_newton_iter = 100L,
  max_ccd_iter = 5000L
) {
  rs_optim_solve_log_barrier_qp(
    ensure_real_matrix(q, "q"),
    ensure_real_vec(b, "b"),
    as.double(tol)[1L],
    as.integer(max_newton_iter)[1L],
    as.integer(max_ccd_iter)[1L]
  )
}
