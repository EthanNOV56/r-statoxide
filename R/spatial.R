# Spatial econometrics, ESDA, GWR/MGWR, geostatistics, 2D FEM SPDE, and
# 2D spatial point processes (so-spatial).

# ---- Internal helpers ----

.spatial_weights_handle <- function(weights, arg = "weights") {
  if (!inherits(weights, "so_spatial_weights") || is.null(weights$.handle)) {
    stop("`", arg, "` must be a spatial weights object from `so_spatial_weights_*()`.", call. = FALSE)
  }
  weights$.handle
}

.wrap_spatial_weights <- function(handle) {
  out <- handle$to_r()
  out$.handle <- handle
  structure(out, class = c("so_spatial_weights", "list"))
}

.wrap_spatial_reg_fit <- function(handle, cls, call = NULL) {
  out <- handle$to_r()
  out$.handle <- handle
  out$call <- call
  structure(out, class = c(cls, "so_spatial_model", "list"))
}

.coerce_rect_window <- function(window) {
  if (is.null(window)) {
    return(NULL)
  }
  if (is.list(window)) {
    req <- c("x_min", "x_max", "y_min", "y_max")
    if (all(req %in% names(window))) {
      window <- c(window$x_min, window$x_max, window$y_min, window$y_max)
    } else if (length(window) == 2L) {
      window <- c(unlist(window[[1L]]), unlist(window[[2L]]))
    }
  }
  w <- ensure_real_vec(window, "window")
  if (length(w) != 4L) {
    stop("`window` must be c(x_min, x_max, y_min, y_max) or a list with those fields.", call. = FALSE)
  }
  w
}

.wrap_spatial_variogram_fit <- function(handle) {
  out <- handle$to_r()
  out$.handle <- handle
  structure(out, class = c("so_variogram_fit", "list"))
}

.wrap_spatial_mesh <- function(handle) {
  out <- handle$to_r()
  out$.handle <- handle
  structure(out, class = c("so_triangular_mesh", "list"))
}

.wrap_spatial_fem_spde <- function(handle) {
  out <- handle$to_r()
  out$.handle <- handle
  structure(out, class = c("so_fem_spde", "list"))
}

.wrap_spatial_spde_posterior <- function(handle) {
  out <- handle$to_r()
  out$.handle <- handle
  structure(out, class = c("so_spde_posterior", "list"))
}

# ==============================================================================
# 1. Spatial Weights
# ==============================================================================

#' Construct Regular Grid Lattice Spatial Weights
#'
#' @param nrows,ncols Positive integer lattice dimensions.
#' @param contiguity Contiguity rule: `"queen"` (default) or `"rook"`.
#' @param style Weight standardization style: `"row"` (default), `"binary"`,
#'   `"global"`, or `"variance_stabilizing"`.
#' @return An object of class `"so_spatial_weights"`.
#' @export
so_spatial_weights_grid <- function(nrows, ncols, contiguity = "queen", style = "row") {
  h <- SpatialWeightsHandle$from_grid(
    nrows = ensure_scalar_int(nrows, "nrows"),
    ncols = ensure_scalar_int(ncols, "ncols"),
    contiguity = ensure_scalar_chr(contiguity, "contiguity"),
    style = ensure_scalar_chr(style, "style")
  )
  .wrap_spatial_weights(h)
}

#' Construct Polygon Contiguity Spatial Weights
#'
#' @param rings List of `(m x 2)` numeric vertex matrices representing polygon
#'   exterior rings.
#' @param contiguity Contiguity rule: `"queen"` (default) or `"rook"`.
#' @param snap_tol Vertex snapping tolerance (default `1e-9`).
#' @param style Weight standardization style (default `"row"`).
#' @param island_policy Handling of isolated polygons: `"error"` (default) or
#'   `"allow_zero"`.
#' @return An object of class `"so_spatial_weights"`.
#' @export
so_spatial_weights_polygons <- function(
    rings,
    contiguity = "queen",
    snap_tol = 1e-9,
    style = "row",
    island_policy = "error") {
  if (!is.list(rings) || length(rings) == 0L) {
    stop("`rings` must be a non-empty list of (m x 2) numeric matrices.", call. = FALSE)
  }
  coerced <- lapply(seq_along(rings), function(i) {
    ensure_real_matrix(rings[[i]], sprintf("rings[[%d]]", i))
  })
  h <- SpatialWeightsHandle$from_polygons(
    rings = coerced,
    contiguity = ensure_scalar_chr(contiguity, "contiguity"),
    snap_tol = ensure_scalar_real(snap_tol, "snap_tol"),
    style = ensure_scalar_chr(style, "style"),
    island_policy = ensure_scalar_chr(island_policy, "island_policy")
  )
  .wrap_spatial_weights(h)
}

#' Construct k-Nearest-Neighbor Spatial Weights
#'
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param k Positive integer number of nearest neighbors.
#' @param symmetry Symmetrization mode: `"none"` (default), `"mutual"`, or `"union"`.
#' @param style Weight standardization style (default `"row"`).
#' @param island_policy `"error"` (default) or `"allow_zero"`.
#' @return An object of class `"so_spatial_weights"`.
#' @export
so_spatial_weights_knn <- function(
    coords,
    k,
    symmetry = "none",
    style = "row",
    island_policy = "error") {
  h <- SpatialWeightsHandle$from_knn(
    coords = ensure_real_matrix(coords, "coords"),
    k = ensure_scalar_int(k, "k"),
    symmetry = ensure_scalar_chr(symmetry, "symmetry"),
    style = ensure_scalar_chr(style, "style"),
    island_policy = ensure_scalar_chr(island_policy, "island_policy")
  )
  .wrap_spatial_weights(h)
}

#' Construct Distance-Band Spatial Weights
#'
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param d_min Lower distance threshold (`d_min < d_ij <= d_max`).
#' @param d_max Upper distance threshold.
#' @param style Weight standardization style (default `"row"`).
#' @param island_policy `"error"` (default) or `"allow_zero"`.
#' @return An object of class `"so_spatial_weights"`.
#' @export
so_spatial_weights_distance_band <- function(
    coords,
    d_min,
    d_max,
    style = "row",
    island_policy = "error") {
  h <- SpatialWeightsHandle$from_distance_band(
    coords = ensure_real_matrix(coords, "coords"),
    d_min = ensure_scalar_real(d_min, "d_min"),
    d_max = ensure_scalar_real(d_max, "d_max"),
    style = ensure_scalar_chr(style, "style"),
    island_policy = ensure_scalar_chr(island_policy, "island_policy")
  )
  .wrap_spatial_weights(h)
}

#' Construct Inverse-Distance Spatial Weights (IDW)
#'
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param alpha Positive distance decay exponent (default `1.0`).
#' @param cutoff Optional maximum distance cutoff.
#' @param min_dist_floor Optional minimum distance floor.
#' @param style Weight standardization style (default `"row"`).
#' @param island_policy `"error"` (default) or `"allow_zero"`.
#' @return An object of class `"so_spatial_weights"`.
#' @export
so_spatial_weights_idw <- function(
    coords,
    alpha = 1.0,
    cutoff = NULL,
    min_dist_floor = NULL,
    style = "row",
    island_policy = "error") {
  h <- SpatialWeightsHandle$from_idw(
    coords = ensure_real_matrix(coords, "coords"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    cutoff = as_opt_real(cutoff, "cutoff"),
    min_dist_floor = as_opt_real(min_dist_floor, "min_dist_floor"),
    style = ensure_scalar_chr(style, "style"),
    island_policy = ensure_scalar_chr(island_policy, "island_policy")
  )
  .wrap_spatial_weights(h)
}

#' Construct Spatial Weights Directly from CSR Arrays
#'
#' @param n Positive integer number of spatial units.
#' @param row_ptr 0-based CSR row pointer vector of length `n + 1`.
#' @param col_idx 0-based CSR column index vector of length `nnz`.
#' @param values Numeric weight vector of length `nnz`.
#' @param style Weight standardization style (default `"binary"`).
#' @param island_policy `"error"` (default) or `"allow_zero"`.
#' @return An object of class `"so_spatial_weights"`.
#' @export
so_spatial_weights_csr <- function(
    n,
    row_ptr,
    col_idx,
    values,
    style = "binary",
    island_policy = "error") {
  h <- SpatialWeightsHandle$from_csr(
    n = ensure_scalar_int(n, "n"),
    row_ptr = ensure_int_vec(row_ptr, "row_ptr"),
    col_idx = ensure_int_vec(col_idx, "col_idx"),
    values = ensure_real_vec(values, "values"),
    style = ensure_scalar_chr(style, "style"),
    island_policy = ensure_scalar_chr(island_policy, "island_policy")
  )
  .wrap_spatial_weights(h)
}

#' Re-Standardize Spatial Weights
#'
#' @param weights An `"so_spatial_weights"` object.
#' @param style Target style (`"row"`, `"binary"`, `"global"`, `"variance_stabilizing"`).
#' @param island_policy Optional override for island policy.
#' @return A new `"so_spatial_weights"` object.
#' @export
so_spatial_weights_standardize <- function(weights, style = "row", island_policy = NULL) {
  h <- .spatial_weights_handle(weights)
  .wrap_spatial_weights(h$standardize(
    style = ensure_scalar_chr(style, "style"),
    island_policy = as_opt_chr(island_policy, "island_policy")
  ))
}

#' Add Diagonal Self-Weights to Spatial Weights
#'
#' @param weights An `"so_spatial_weights"` object.
#' @param self_weight Non-negative diagonal weight value (default `1.0`).
#' @param style Optional style for re-standardization.
#' @return A new `"so_spatial_weights"` object.
#' @export
so_spatial_weights_self <- function(weights, self_weight = 1.0, style = NULL) {
  h <- .spatial_weights_handle(weights)
  .wrap_spatial_weights(h$with_self_weights(
    self_weight = ensure_scalar_real(self_weight, "self_weight"),
    style = as_opt_chr(style, "style")
  ))
}

#' Compute Spatial Lag W x or W X
#'
#' @param weights An `"so_spatial_weights"` object.
#' @param x Numeric vector of length `n` or numeric `(n x k)` matrix.
#' @return Numeric vector or matrix of spatially lagged values.
#' @export
so_spatial_lag <- function(weights, x) {
  h <- .spatial_weights_handle(weights)
  if (is.matrix(x) || is.data.frame(x)) {
    return(h$lag_mat(ensure_real_matrix(x, "x")))
  }
  h$lag(ensure_real_vec(x, "x"))
}

#' Compute Transposed Spatial Lag W^T x
#'
#' @param weights An `"so_spatial_weights"` object.
#' @param x Numeric vector of length `n`.
#' @return Numeric vector `W^T x`.
#' @export
so_spatial_lag_transpose <- function(weights, x) {
  h <- .spatial_weights_handle(weights)
  h$lag_transpose(ensure_real_vec(x, "x"))
}

#' @export
as.matrix.so_spatial_weights <- function(x, ...) {
  .spatial_weights_handle(x, "x")$to_dense()
}

#' @export
print.so_spatial_weights <- function(x, ...) {
  cat(sprintf(
    "StatOxide SpatialWeights (n = %d, nnz = %d, style = '%s', symmetric = %s, ord_similar = %s)\n",
    x$n, x$nnz, x$style, x$is_symmetric, x$is_symmetric_similar
  ))
  cat(sprintf(
    "  S0 = %.4f, S1 = %.4f, S2 = %.4f, islands = %d\n",
    x$s0, x$s1, x$s2, length(x$islands)
  ))
  invisible(x)
}

# ==============================================================================
# 2. Log-Determinant & ESDA
# ==============================================================================

#' Evaluate Spatial Log-Determinant ln|det(I - rho W)|
#'
#' @param weights An `"so_spatial_weights"` object.
#' @param rho Scalar spatial autoregressive parameter.
#' @param method Method: `"auto"`, `"exact_sparse_sym"`, `"exact_dense_eig"`,
#'   `"chebyshev"`, `"barry_pace_mc"`, or `"exact_sparse_lu"`.
#' @param order Optional Chebyshev / Monte Carlo expansion order.
#' @param n_probes Optional number of stochastic Hutchinson probes.
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_spatial_log_det"`.
#' @export
so_spatial_log_det <- function(
    weights,
    rho,
    method = "auto",
    order = NULL,
    n_probes = NULL,
    seed = 42L) {
  res <- rs_spatial_log_det(
    weights = .spatial_weights_handle(weights),
    rho = ensure_scalar_real(rho, "rho"),
    method = ensure_scalar_chr(method, "method"),
    order = as_opt_int(order, "order"),
    n_probes = as_opt_int(n_probes, "n_probes"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_spatial_log_det", "list"))
}

#' @export
print.so_spatial_log_det <- function(x, ...) {
  cat(sprintf(
    "StatOxide spatial_log_det (method = '%s'): log_det = %.6f, derivative = %.6f\n",
    x$method_used, x$log_det, x$derivative
  ))
  invisible(x)
}

#' Global Moran's I Spatial Autocorrelation Test
#'
#' @param x Numeric vector of length `n`.
#' @param weights An `"so_spatial_weights"` object.
#' @param assumption Variance assumption: `"randomization"` (default) or `"normality"`.
#' @param alternative `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param permutations Non-negative integer number of Monte Carlo permutations (default `0L`).
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_moran"`.
#' @export
so_moran_i <- function(
    x,
    weights,
    assumption = "randomization",
    alternative = "two.sided",
    permutations = 0L,
    seed = 42L) {
  res <- rs_spatial_moran_i(
    x = ensure_real_vec(x, "x"),
    weights = .spatial_weights_handle(weights),
    assumption = ensure_scalar_chr(assumption, "assumption"),
    alternative = ensure_scalar_chr(alternative, "alternative"),
    permutations = ensure_scalar_int(permutations, "permutations"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_moran", "list"))
}

#' Local Moran's I_i (LISA) with Conditional Permutations and BH-FDR
#'
#' @param x Numeric vector of length `n`.
#' @param weights An `"so_spatial_weights"` object.
#' @param assumption `"randomization"` (default) or `"normality"`.
#' @param conditional Logical; use conditional randomization variance (default `TRUE`).
#' @param mlvar Logical; use `n` divisor for variance (default `TRUE`).
#' @param permutations Non-negative integer number of conditional permutations (default `999L`).
#' @param seed Integer RNG seed (default `42L`).
#' @param alpha Significance level for BH-FDR flagging (default `0.05`).
#' @return A list of class `"so_lisa"`.
#' @export
so_local_moran_lisa <- function(
    x,
    weights,
    assumption = "randomization",
    conditional = TRUE,
    mlvar = TRUE,
    permutations = 999L,
    seed = 42L,
    alpha = 0.05) {
  res <- rs_spatial_local_moran_lisa(
    x = ensure_real_vec(x, "x"),
    weights = .spatial_weights_handle(weights),
    assumption = ensure_scalar_chr(assumption, "assumption"),
    conditional = ensure_scalar_bool(conditional, "conditional"),
    mlvar = ensure_scalar_bool(mlvar, "mlvar"),
    permutations = ensure_scalar_int(permutations, "permutations"),
    seed = ensure_scalar_int(seed, "seed"),
    alpha = ensure_scalar_real(alpha, "alpha")
  )
  structure(res, class = c("so_lisa", "list"))
}

#' Bivariate Global Moran's I_xy
#'
#' @param x,y Numeric vectors of length `n`.
#' @param weights An `"so_spatial_weights"` object.
#' @param assumption `"randomization"` (default) or `"normality"`.
#' @param alternative `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param permutations Non-negative integer number of permutations (default `0L`).
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_moran"`.
#' @export
so_bivariate_moran <- function(
    x,
    y,
    weights,
    assumption = "randomization",
    alternative = "two.sided",
    permutations = 0L,
    seed = 42L) {
  res <- rs_spatial_bivariate_moran(
    x = ensure_real_vec(x, "x"),
    y = ensure_real_vec(y, "y"),
    weights = .spatial_weights_handle(weights),
    assumption = ensure_scalar_chr(assumption, "assumption"),
    alternative = ensure_scalar_chr(alternative, "alternative"),
    permutations = ensure_scalar_int(permutations, "permutations"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_moran", "list"))
}

#' Global Geary's C Spatial Autocorrelation Test
#'
#' @param x Numeric vector of length `n`.
#' @param weights An `"so_spatial_weights"` object.
#' @param assumption `"randomization"` (default) or `"normality"`.
#' @param alternative `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param permutations Non-negative integer number of permutations (default `0L`).
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_geary"`.
#' @export
so_geary_c <- function(
    x,
    weights,
    assumption = "randomization",
    alternative = "two.sided",
    permutations = 0L,
    seed = 42L) {
  res <- rs_spatial_geary_c(
    x = ensure_real_vec(x, "x"),
    weights = .spatial_weights_handle(weights),
    assumption = ensure_scalar_chr(assumption, "assumption"),
    alternative = ensure_scalar_chr(alternative, "alternative"),
    permutations = ensure_scalar_int(permutations, "permutations"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_geary", "list"))
}

#' Global Getis-Ord General G Statistic
#'
#' @param x Non-negative numeric vector of length `n`.
#' @param weights An `"so_spatial_weights"` object.
#' @param alternative `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param permutations Non-negative integer number of permutations (default `0L`).
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_getis_ord_g"`.
#' @export
so_getis_ord_g <- function(
    x,
    weights,
    alternative = "two.sided",
    permutations = 0L,
    seed = 42L) {
  res <- rs_spatial_getis_ord_g(
    x = ensure_real_vec(x, "x"),
    weights = .spatial_weights_handle(weights),
    alternative = ensure_scalar_chr(alternative, "alternative"),
    permutations = ensure_scalar_int(permutations, "permutations"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_getis_ord_g", "list"))
}

#' Local Getis-Ord G_i / G_i* Hot-Spot Statistic
#'
#' @param x Numeric vector of length `n`.
#' @param weights An `"so_spatial_weights"` object.
#' @param star Logical; if `TRUE` (default) computes `G_i*` including self-weight.
#' @param self_weight Diagonal self-weight when `star = TRUE` (default `1.0`).
#' @param permutations Non-negative integer number of permutations (default `0L`).
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_getis_ord_local"`.
#' @export
so_getis_ord_gi_star <- function(
    x,
    weights,
    star = TRUE,
    self_weight = 1.0,
    permutations = 0L,
    seed = 42L) {
  res <- rs_spatial_getis_ord_gi_star(
    x = ensure_real_vec(x, "x"),
    weights = .spatial_weights_handle(weights),
    star = ensure_scalar_bool(star, "star"),
    self_weight = ensure_scalar_real(self_weight, "self_weight"),
    permutations = ensure_scalar_int(permutations, "permutations"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_getis_ord_local", "list"))
}

#' Binary Join Count Spatial Autocorrelation Tests (BB, WW, BW)
#'
#' @param x Logical (or 0/1) vector of length `n`.
#' @param weights An `"so_spatial_weights"` object.
#' @param sampling `"non_free"` (default) or `"free"`.
#' @param p_black Optional known black-cell probability under `"free"` sampling.
#' @param permutations Non-negative integer number of permutations (default `0L`).
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_join_counts"`.
#' @export
so_join_counts <- function(
    x,
    weights,
    sampling = "non_free",
    p_black = NULL,
    permutations = 0L,
    seed = 42L) {
  if (!is.logical(x)) {
    if (is.numeric(x) && all(x %in% c(0, 1))) {
      x <- as.logical(x)
    } else {
      stop("`x` must be a logical (or 0/1 numeric) vector.", call. = FALSE)
    }
  }
  res <- rs_spatial_join_counts(
    x = x,
    weights = .spatial_weights_handle(weights),
    sampling = ensure_scalar_chr(sampling, "sampling"),
    p_black = as_opt_real(p_black, "p_black"),
    permutations = ensure_scalar_int(permutations, "permutations"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_join_counts", "list"))
}

#' @export
print.so_moran <- function(x, ...) {
  cat(sprintf(
    "StatOxide Moran's I (%s): I = %.6f, E[I] = %.6f, z = %.4f, p = %.4g\n",
    x$assumption, x$statistic, x$expected, x$z_score, x$p_value
  ))
  invisible(x)
}

#' @export
print.so_lisa <- function(x, ...) {
  cat(sprintf(
    "StatOxide Local Moran LISA (n = %d, significant_fdr = %d, permutations = %d)\n",
    length(x$local_i), sum(x$significant_fdr), x$permutations
  ))
  invisible(x)
}

#' @export
print.so_geary <- function(x, ...) {
  cat(sprintf(
    "StatOxide Geary's C (%s): C = %.6f, E[C] = %.6f, z = %.4f, p = %.4g\n",
    x$assumption, x$statistic, x$expected, x$z_score, x$p_value
  ))
  invisible(x)
}

#' @export
print.so_getis_ord_g <- function(x, ...) {
  cat(sprintf(
    "StatOxide Getis-Ord G: G = %.6f, E[G] = %.6f, z = %.4f, p = %.4g\n",
    x$statistic, x$expected, x$z_score, x$p_value
  ))
  invisible(x)
}

#' @export
print.so_getis_ord_local <- function(x, ...) {
  lbl <- if (isTRUE(x$star)) "Gi*" else "Gi"
  cat(sprintf(
    "StatOxide Local Getis-Ord %s (n = %d, permutations = %d)\n",
    lbl, length(x$z_scores), x$permutations
  ))
  invisible(x)
}

#' @export
print.so_join_counts <- function(x, ...) {
  cat(sprintf(
    "StatOxide Join Counts (%s): BB = %.2f (p=%.4g), WW = %.2f (p=%.4g), BW = %.2f (p=%.4g)\n",
    x$sampling, x$bb$observed, x$bb$p_value, x$ww$observed, x$ww$p_value,
    x$bw$observed, x$bw$p_value
  ))
  invisible(x)
}

# ==============================================================================
# 3. Spatial Econometrics (LM tests, SLX, SAR, SDM, SEM, SARAR, Spatial GM)
# ==============================================================================

#' Anselin (1996) Lagrange Multiplier Spatial Specification Tests
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric `(n x p)` design matrix.
#' @param weights An `"so_spatial_weights"` object.
#' @return A list of class `"so_spatial_lm_tests"` containing `lm_error`,
#'   `lm_lag`, `rlm_error`, `rlm_lag`, and `lm_sarma`.
#' @export
so_spatial_lm_tests <- function(y, x, weights) {
  res <- rs_spatial_lm_tests(
    y = ensure_real_vec(y, "y"),
    x = ensure_real_matrix(x, "x"),
    weights = .spatial_weights_handle(weights)
  )
  structure(res, class = c("so_spatial_lm_tests", "list"))
}

#' @export
print.so_spatial_lm_tests <- function(x, ...) {
  cat("StatOxide Anselin Spatial LM Diagnostics\n")
  for (nm in c("lm_error", "lm_lag", "rlm_error", "rlm_lag", "lm_sarma")) {
    t_res <- x[[nm]]
    cat(sprintf("  %-10s stat = %8.4f, df = %.0f, p = %.4g\n",
                nm, t_res$statistic, t_res$df, t_res$p_value))
  }
  invisible(x)
}

#' Fit a Spatially Lagged X (SLX) Linear Model
#'
#' @param y Numeric response vector (or a formula when `data` is supplied).
#' @param x Numeric `(n x p)` design matrix (ignored when `y` is a formula).
#' @param weights An `"so_spatial_weights"` object.
#' @param col_names Optional character vector of predictor names.
#' @param alpha Significance level (default `0.05`).
#' @param data Optional data frame when `y` is a formula.
#' @param missing Missing-data policy for formula mode (default `"raise"`).
#' @return A fitted object of class `c("so_slx", "so_spatial_model")`.
#' @export
so_slx <- function(
    y,
    x = NULL,
    weights,
    col_names = NULL,
    alpha = 0.05,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_slx_formula(formula = y, data = data, weights = weights, missing = missing, alpha = alpha))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  h <- SpatialSlxHandle$fit(
    y = ensure_real_vec(y, "y"),
    x = x_mat,
    weights = .spatial_weights_handle(weights),
    col_names = as_opt_chr_vec(cn, "col_names"),
    alpha = ensure_scalar_real(alpha, "alpha")
  )
  .wrap_spatial_reg_fit(h, "so_slx", cl)
}

#' Fit an SLX Model from Formula and Data Frame
#'
#' @param formula Wilkinson-Rogers formula or character string.
#' @param data A `data.frame` or named list of columns.
#' @param weights An `"so_spatial_weights"` object.
#' @param missing Missing-data policy (default `"raise"`).
#' @param alpha Significance level (default `0.05`).
#' @return A fitted object of class `c("so_slx", "so_spatial_model")`.
#' @export
so_slx_formula <- function(formula, data, weights, missing = "raise", alpha = 0.05) {
  cl <- match.call()
  h <- SpatialSlxHandle$fit_formula(
    formula = canonicalize_formula(formula),
    data = as_so_table(data),
    weights = .spatial_weights_handle(weights),
    missing = ensure_scalar_chr(missing, "missing"),
    alpha = ensure_scalar_real(alpha, "alpha")
  )
  .wrap_spatial_reg_fit(h, "so_slx", cl)
}

#' Fit a Spatial Autoregressive Lag (SAR) Model via Profile MLE
#'
#' @param y Numeric response vector (or formula when `data` is supplied).
#' @param x Numeric `(n x p)` design matrix.
#' @param weights An `"so_spatial_weights"` object.
#' @param log_det Log-determinant method (default `"auto"`).
#' @param log_det_order Optional Chebyshev/MC expansion order.
#' @param log_det_probes Optional Hutchinson probe count for log-det.
#' @param tol Optimization tolerance (default `1e-8`).
#' @param max_iter Maximum optimizer iterations (default `200L`).
#' @param alpha Significance level (default `0.05`).
#' @param hutchinson_probes Number of Hutchinson probes for Fisher information (default `64L`).
#' @param seed Integer RNG seed (default `42L`).
#' @param col_names Optional character vector of predictor names.
#' @param data Optional data frame when `y` is a formula.
#' @param missing Missing-data policy for formula mode (default `"raise"`).
#' @return A fitted object of class `c("so_sar", "so_spatial_model")`.
#' @export
so_sar <- function(
    y,
    x = NULL,
    weights,
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L,
    col_names = NULL,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_sar_formula(
      formula = y, data = data, weights = weights, missing = missing,
      log_det = log_det, log_det_order = log_det_order, log_det_probes = log_det_probes,
      tol = tol, max_iter = max_iter, alpha = alpha,
      hutchinson_probes = hutchinson_probes, seed = seed
    ))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  h <- SpatialSarHandle$fit(
    y = ensure_real_vec(y, "y"),
    x = x_mat,
    weights = .spatial_weights_handle(weights),
    log_det = ensure_scalar_chr(log_det, "log_det"),
    log_det_order = as_opt_int(log_det_order, "log_det_order"),
    log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
    seed = ensure_scalar_int(seed, "seed"),
    col_names = as_opt_chr_vec(cn, "col_names")
  )
  .wrap_spatial_reg_fit(h, "so_sar", cl)
}

#' Fit a SAR Model from Formula and Data Frame
#'
#' @inheritParams so_sar
#' @param formula Wilkinson-Rogers formula or character string.
#' @return A fitted object of class `c("so_sar", "so_spatial_model")`.
#' @export
so_sar_formula <- function(
    formula,
    data,
    weights,
    missing = "raise",
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L) {
  cl <- match.call()
  h <- SpatialSarHandle$fit_formula(
    formula = canonicalize_formula(formula),
    data = as_so_table(data),
    weights = .spatial_weights_handle(weights),
    missing = ensure_scalar_chr(missing, "missing"),
    log_det = ensure_scalar_chr(log_det, "log_det"),
    log_det_order = as_opt_int(log_det_order, "log_det_order"),
    log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
    seed = ensure_scalar_int(seed, "seed")
  )
  .wrap_spatial_reg_fit(h, "so_sar", cl)
}

#' Fit a Spatial Durbin Model (SDM) via Profile MLE
#'
#' @inheritParams so_sar
#' @return A fitted object of class `c("so_sdm", "so_spatial_model")`.
#' @export
so_sdm <- function(
    y,
    x = NULL,
    weights,
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L,
    col_names = NULL,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_sdm_formula(
      formula = y, data = data, weights = weights, missing = missing,
      log_det = log_det, log_det_order = log_det_order, log_det_probes = log_det_probes,
      tol = tol, max_iter = max_iter, alpha = alpha,
      hutchinson_probes = hutchinson_probes, seed = seed
    ))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  h <- SpatialSdmHandle$fit(
    y = ensure_real_vec(y, "y"),
    x = x_mat,
    weights = .spatial_weights_handle(weights),
    log_det = ensure_scalar_chr(log_det, "log_det"),
    log_det_order = as_opt_int(log_det_order, "log_det_order"),
    log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
    seed = ensure_scalar_int(seed, "seed"),
    col_names = as_opt_chr_vec(cn, "col_names")
  )
  .wrap_spatial_reg_fit(h, "so_sdm", cl)
}

#' Fit an SDM Model from Formula and Data Frame
#'
#' @inheritParams so_sar_formula
#' @return A fitted object of class `c("so_sdm", "so_spatial_model")`.
#' @export
so_sdm_formula <- function(
    formula,
    data,
    weights,
    missing = "raise",
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L) {
  cl <- match.call()
  h <- SpatialSdmHandle$fit_formula(
    formula = canonicalize_formula(formula),
    data = as_so_table(data),
    weights = .spatial_weights_handle(weights),
    missing = ensure_scalar_chr(missing, "missing"),
    log_det = ensure_scalar_chr(log_det, "log_det"),
    log_det_order = as_opt_int(log_det_order, "log_det_order"),
    log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
    seed = ensure_scalar_int(seed, "seed")
  )
  .wrap_spatial_reg_fit(h, "so_sdm", cl)
}

#' Fit a Spatial Error Model (SEM) via Profile MLE
#'
#' @inheritParams so_sar
#' @return A fitted object of class `c("so_spatial_sem", "so_spatial_model")`.
#' @export
so_spatial_sem <- function(
    y,
    x = NULL,
    weights,
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L,
    col_names = NULL,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_spatial_sem_formula(
      formula = y, data = data, weights = weights, missing = missing,
      log_det = log_det, log_det_order = log_det_order, log_det_probes = log_det_probes,
      tol = tol, max_iter = max_iter, alpha = alpha,
      hutchinson_probes = hutchinson_probes, seed = seed
    ))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  h <- SpatialSemHandle$fit(
    y = ensure_real_vec(y, "y"),
    x = x_mat,
    weights = .spatial_weights_handle(weights),
    log_det = ensure_scalar_chr(log_det, "log_det"),
    log_det_order = as_opt_int(log_det_order, "log_det_order"),
    log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
    seed = ensure_scalar_int(seed, "seed"),
    col_names = as_opt_chr_vec(cn, "col_names")
  )
  .wrap_spatial_reg_fit(h, "so_spatial_sem", cl)
}

#' Fit a Spatial Error Model (SEM) from Formula and Data Frame
#'
#' @inheritParams so_sar_formula
#' @return A fitted object of class `c("so_spatial_sem", "so_spatial_model")`.
#' @export
so_spatial_sem_formula <- function(
    formula,
    data,
    weights,
    missing = "raise",
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L) {
  cl <- match.call()
  h <- SpatialSemHandle$fit_formula(
    formula = canonicalize_formula(formula),
    data = as_so_table(data),
    weights = .spatial_weights_handle(weights),
    missing = ensure_scalar_chr(missing, "missing"),
    log_det = ensure_scalar_chr(log_det, "log_det"),
    log_det_order = as_opt_int(log_det_order, "log_det_order"),
    log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
    seed = ensure_scalar_int(seed, "seed")
  )
  .wrap_spatial_reg_fit(h, "so_spatial_sem", cl)
}

#' Fit a Combined SARAR / SAC Model via Profile MLE
#'
#' @param y Numeric response vector (or formula when `data` is supplied).
#' @param x Numeric `(n x p)` design matrix.
#' @param w_lag Spatial weights for the autoregressive lag term.
#' @param w_err Optional spatial weights for the error term (defaults to `w_lag`).
#' @inheritParams so_sar
#' @return A fitted object of class `c("so_sarar", "so_spatial_model")`.
#' @export
so_sarar <- function(
    y,
    x = NULL,
    w_lag,
    w_err = NULL,
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L,
    col_names = NULL,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_sarar_formula(
      formula = y, data = data, w_lag = w_lag, w_err = w_err, missing = missing,
      log_det = log_det, log_det_order = log_det_order, log_det_probes = log_det_probes,
      tol = tol, max_iter = max_iter, alpha = alpha,
      hutchinson_probes = hutchinson_probes, seed = seed
    ))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  wl <- .spatial_weights_handle(w_lag, "w_lag")
  if (is.null(w_err)) {
    h <- SpatialSararHandle$fit(
      y = ensure_real_vec(y, "y"),
      x = x_mat,
      w_lag = wl,
      log_det = ensure_scalar_chr(log_det, "log_det"),
      log_det_order = as_opt_int(log_det_order, "log_det_order"),
      log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
      tol = ensure_scalar_real(tol, "tol"),
      max_iter = ensure_scalar_int(max_iter, "max_iter"),
      alpha = ensure_scalar_real(alpha, "alpha"),
      hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
      seed = ensure_scalar_int(seed, "seed"),
      col_names = as_opt_chr_vec(cn, "col_names")
    )
  } else {
    h <- SpatialSararHandle$fit_with_w_err(
      y = ensure_real_vec(y, "y"),
      x = x_mat,
      w_lag = wl,
      w_err = .spatial_weights_handle(w_err, "w_err"),
      log_det = ensure_scalar_chr(log_det, "log_det"),
      log_det_order = as_opt_int(log_det_order, "log_det_order"),
      log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
      tol = ensure_scalar_real(tol, "tol"),
      max_iter = ensure_scalar_int(max_iter, "max_iter"),
      alpha = ensure_scalar_real(alpha, "alpha"),
      hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
      seed = ensure_scalar_int(seed, "seed"),
      col_names = as_opt_chr_vec(cn, "col_names")
    )
  }
  .wrap_spatial_reg_fit(h, "so_sarar", cl)
}

#' Fit a SARAR / SAC Model from Formula and Data Frame
#'
#' @param formula Wilkinson-Rogers formula or character string.
#' @param data A `data.frame` or named list of columns.
#' @param w_lag Spatial weights for the autoregressive lag term.
#' @param w_err Optional spatial weights for the error term (defaults to `w_lag`).
#' @inheritParams so_sar_formula
#' @return A fitted object of class `c("so_sarar", "so_spatial_model")`.
#' @export
so_sarar_formula <- function(
    formula,
    data,
    w_lag,
    w_err = NULL,
    missing = "raise",
    log_det = "auto",
    log_det_order = NULL,
    log_det_probes = NULL,
    tol = 1e-8,
    max_iter = 200L,
    alpha = 0.05,
    hutchinson_probes = 64L,
    seed = 42L) {
  cl <- match.call()
  wl <- .spatial_weights_handle(w_lag, "w_lag")
  if (is.null(w_err)) {
    h <- SpatialSararHandle$fit_formula(
      formula = canonicalize_formula(formula),
      data = as_so_table(data),
      w_lag = wl,
      missing = ensure_scalar_chr(missing, "missing"),
      log_det = ensure_scalar_chr(log_det, "log_det"),
      log_det_order = as_opt_int(log_det_order, "log_det_order"),
      log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
      tol = ensure_scalar_real(tol, "tol"),
      max_iter = ensure_scalar_int(max_iter, "max_iter"),
      alpha = ensure_scalar_real(alpha, "alpha"),
      hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
      seed = ensure_scalar_int(seed, "seed")
    )
  } else {
    h <- SpatialSararHandle$fit_formula_with_w_err(
      formula = canonicalize_formula(formula),
      data = as_so_table(data),
      w_lag = wl,
      w_err = .spatial_weights_handle(w_err, "w_err"),
      missing = ensure_scalar_chr(missing, "missing"),
      log_det = ensure_scalar_chr(log_det, "log_det"),
      log_det_order = as_opt_int(log_det_order, "log_det_order"),
      log_det_probes = as_opt_int(log_det_probes, "log_det_probes"),
      tol = ensure_scalar_real(tol, "tol"),
      max_iter = ensure_scalar_int(max_iter, "max_iter"),
      alpha = ensure_scalar_real(alpha, "alpha"),
      hutchinson_probes = ensure_scalar_int(hutchinson_probes, "hutchinson_probes"),
      seed = ensure_scalar_int(seed, "seed")
    )
  }
  .wrap_spatial_reg_fit(h, "so_sarar", cl)
}

#' Fit a Kelejian-Prucha Spatial IV / GMM Model
#'
#' @param y Numeric response vector (or formula when `data` is supplied).
#' @param x Numeric `(n x p)` design matrix.
#' @param weights An `"so_spatial_weights"` object.
#' @param method Estimator: `"combo_gstsls"` (default), `"lag_2sls"`,
#'   `"error_gm"`, or `"error_gm_het"`.
#' @param robust Logical; use heteroskedasticity-robust variance (default `TRUE`).
#' @param w_lags Positive integer number of spatial instrument lags (default `2L`).
#' @param alpha Significance level (default `0.05`).
#' @param col_names Optional character vector of predictor names.
#' @param data Optional data frame when `y` is a formula.
#' @param missing Missing-data policy for formula mode (default `"raise"`).
#' @return A fitted object of class `c("so_spatial_gm", "so_spatial_model")`.
#' @export
so_spatial_gm <- function(
    y,
    x = NULL,
    weights,
    method = "combo_gstsls",
    robust = TRUE,
    w_lags = 2L,
    alpha = 0.05,
    col_names = NULL,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_spatial_gm_formula(
      formula = y, data = data, weights = weights, method = method,
      robust = robust, w_lags = w_lags, missing = missing, alpha = alpha
    ))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  h <- SpatialGmHandle$fit(
    y = ensure_real_vec(y, "y"),
    x = x_mat,
    weights = .spatial_weights_handle(weights),
    method = ensure_scalar_chr(method, "method"),
    robust = ensure_scalar_bool(robust, "robust"),
    w_lags = ensure_scalar_int(w_lags, "w_lags"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    col_names = as_opt_chr_vec(cn, "col_names")
  )
  .wrap_spatial_reg_fit(h, "so_spatial_gm", cl)
}

#' Fit a Spatial GM Model from Formula and Data Frame
#'
#' @param formula Wilkinson-Rogers formula or character string.
#' @param data A `data.frame` or named list of columns.
#' @param weights An `"so_spatial_weights"` object.
#' @param method Estimator: `"combo_gstsls"`, `"lag_2sls"`, `"error_gm"`, or `"error_gm_het"`.
#' @param robust Logical; use heteroskedasticity-robust variance (default `TRUE`).
#' @param w_lags Positive integer spatial instrument lags (default `2L`).
#' @param missing Missing-data policy (default `"raise"`).
#' @param alpha Significance level (default `0.05`).
#' @return A fitted object of class `c("so_spatial_gm", "so_spatial_model")`.
#' @export
so_spatial_gm_formula <- function(
    formula,
    data,
    weights,
    method = "combo_gstsls",
    robust = TRUE,
    w_lags = 2L,
    missing = "raise",
    alpha = 0.05) {
  cl <- match.call()
  h <- SpatialGmHandle$fit_formula(
    formula = canonicalize_formula(formula),
    data = as_so_table(data),
    weights = .spatial_weights_handle(weights),
    method = ensure_scalar_chr(method, "method"),
    robust = ensure_scalar_bool(robust, "robust"),
    w_lags = ensure_scalar_int(w_lags, "w_lags"),
    missing = ensure_scalar_chr(missing, "missing"),
    alpha = ensure_scalar_real(alpha, "alpha")
  )
  .wrap_spatial_reg_fit(h, "so_spatial_gm", cl)
}

#' Compute LeSage-Pace Direct, Indirect, and Total Spatial Spillover Impacts
#'
#' @param object A fitted `"so_sar"`, `"so_sdm"`, or `"so_sarar"` model.
#' @param weights An `"so_spatial_weights"` object (lag weights `W`).
#' @param n_sim Number of Monte Carlo draws from the asymptotic parameter distribution (default `500L`).
#' @param seed Integer RNG seed (default `42L`).
#' @param alpha Significance level for impact intervals (default `0.05`).
#' @return A list of class `"so_spatial_impacts"`.
#' @export
so_spatial_impacts <- function(object, weights, n_sim = 500L, seed = 42L, alpha = 0.05) {
  if (!inherits(object, c("so_sar", "so_sdm", "so_sarar")) || is.null(object$.handle)) {
    stop("`object` must be a fitted `so_sar`, `so_sdm`, or `so_sarar` model.", call. = FALSE)
  }
  res <- object$.handle$impacts(
    .spatial_weights_handle(weights),
    ensure_scalar_int(n_sim, "n_sim"),
    ensure_scalar_int(seed, "seed"),
    ensure_scalar_real(alpha, "alpha")
  )
  structure(res, class = c("so_spatial_impacts", "list"))
}

#' Export a Fitted Spatial Econometric Model as an AutoInfer 2.0 EstimateVec
#'
#' @param object A fitted `"so_spatial_model"` (`so_slx`, `so_sar`, `so_sdm`,
#'   `so_sem`, `so_sarar`, or `so_spatial_gm`).
#' @param sample An `"so_infer_sample"` created via `so_infer_sample()`.
#' @return An `"so_infer_estimate_vec"` object compatible with `so_infer_vcov()`,
#'   `so_infer_wald_test()`, `so_infer_simultaneous_ci()`, and `so_pool_rubin()`.
#' @export
so_spatial_to_infer <- function(object, sample) {
  if (!inherits(object, "so_spatial_model") || is.null(object$.handle)) {
    stop("`object` must be a fitted spatial econometric model (`so_spatial_model`).", call. = FALSE)
  }
  require_infer_sample(sample)
  wrap_infer_estimate_vec(object$.handle$to_estimate_vec(sample$.handle))
}

#' @export
print.so_spatial_impacts <- function(x, ...) {
  cat(sprintf("StatOxide LeSage-Pace Spatial Impacts (n_sim = %d, alpha = %.3f)\n", x$n_sim, x$alpha))
  tab <- cbind(
    Direct = x$direct,
    Direct.SE = x$direct_se,
    Indirect = x$indirect,
    Indirect.SE = x$indirect_se,
    Total = x$total,
    Total.SE = x$total_se
  )
  print(round(tab, 5L))
  invisible(x)
}

#' @export
coef.so_spatial_model <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.so_spatial_model <- function(object, ...) {
  object$vcov
}

#' @export
confint.so_spatial_model <- function(object, parm = NULL, level = NULL, ...) {
  ci <- object$conf_int
  if (!is.null(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
summary.so_spatial_model <- function(object, ...) {
  structure(
    list(
      model_class = class(object)[1L],
      summary_text = object$summary_text,
      coefficients = object$coefficients,
      std_errors = object$std_errors,
      p_values = object$p_values,
      n_obs = object$n_obs,
      sigma2 = object$sigma2
    ),
    class = c("summary.so_spatial_model", "list")
  )
}

#' @export
print.summary.so_spatial_model <- function(x, ...) {
  cat(x$summary_text, "\n")
  invisible(x)
}

#' @export
print.so_spatial_model <- function(x, ...) {
  cat(x$summary_text, "\n")
  invisible(x)
}

#' @export
predict.so_slx <- function(object, newdata, weights, ...) {
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    .spatial_weights_handle(weights)
  )
}

#' @export
predict.so_sar <- function(object, newdata, weights, ...) {
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    .spatial_weights_handle(weights)
  )
}

#' @export
predict.so_sdm <- function(object, newdata, weights, ...) {
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    .spatial_weights_handle(weights)
  )
}

#' @export
predict.so_spatial_sem <- function(object, newdata, ...) {
  object$.handle$predict(ensure_real_matrix(newdata, "newdata"))
}

#' @export
predict.so_sarar <- function(object, newdata, w_lag, ...) {
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    .spatial_weights_handle(w_lag, "w_lag")
  )
}

#' @export
predict.so_spatial_gm <- function(object, newdata, weights = NULL, ...) {
  x_mat <- ensure_real_matrix(newdata, "newdata")
  if (is.null(weights)) {
    return(object$.handle$predict(x_mat))
  }
  object$.handle$predict_with_weights(x_mat, .spatial_weights_handle(weights))
}

# ==============================================================================
# 4. Geographically Weighted Regression (GWR & MGWR)
# ==============================================================================

#' Fit a Geographically Weighted Regression (GWR) Model
#'
#' @param y Numeric response vector (or formula when `data` is supplied).
#' @param x Numeric `(n x p)` design matrix.
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param kernel Kernel: `"bisquare"` (default), `"gaussian"`, `"exponential"`, or `"tricube"`.
#' @param adaptive Logical; use adaptive k-NN bandwidth (default `TRUE`).
#' @param bandwidth Optional fixed or adaptive bandwidth (selected via golden section when `NULL`).
#' @param criterion Bandwidth selection criterion: `"aicc"` (default) or `"cv"`.
#' @param sigma_mode Variance trace estimator: `"normalized_trace"` (default) or `"simple_trace"`.
#' @param alpha Significance level (default `0.05`).
#' @param tol Optimizer tolerance (default `1e-4`).
#' @param max_iter Maximum optimizer iterations (default `120L`).
#' @param col_names Optional character vector of predictor names.
#' @param data Optional data frame when `y` is a formula.
#' @param missing Missing-data policy for formula mode (default `"raise"`).
#' @return A fitted object of class `"so_gwr"`.
#' @export
so_gwr <- function(
    y,
    x = NULL,
    coords,
    kernel = "bisquare",
    adaptive = TRUE,
    bandwidth = NULL,
    criterion = "aicc",
    sigma_mode = "normalized_trace",
    alpha = 0.05,
    tol = 1e-4,
    max_iter = 120L,
    col_names = NULL,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_gwr_formula(
      formula = y, data = data, coords = coords, kernel = kernel,
      adaptive = adaptive, bandwidth = bandwidth, criterion = criterion,
      sigma_mode = sigma_mode, missing = missing, alpha = alpha,
      tol = tol, max_iter = max_iter
    ))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  h <- SpatialGwrHandle$fit(
    y = ensure_real_vec(y, "y"),
    x = x_mat,
    coords = ensure_real_matrix(coords, "coords"),
    kernel = ensure_scalar_chr(kernel, "kernel"),
    adaptive = ensure_scalar_bool(adaptive, "adaptive"),
    bandwidth = as_opt_real(bandwidth, "bandwidth"),
    criterion = ensure_scalar_chr(criterion, "criterion"),
    sigma_mode = ensure_scalar_chr(sigma_mode, "sigma_mode"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    col_names = as_opt_chr_vec(cn, "col_names")
  )
  out <- h$to_r()
  out$.handle <- h
  out$call <- cl
  structure(out, class = c("so_gwr", "list"))
}

#' Fit a GWR Model from Formula and Data Frame
#'
#' @inheritParams so_gwr
#' @param formula Wilkinson-Rogers formula or character string.
#' @return A fitted object of class `"so_gwr"`.
#' @export
so_gwr_formula <- function(
    formula,
    data,
    coords,
    kernel = "bisquare",
    adaptive = TRUE,
    bandwidth = NULL,
    criterion = "aicc",
    sigma_mode = "normalized_trace",
    missing = "raise",
    alpha = 0.05,
    tol = 1e-4,
    max_iter = 120L) {
  cl <- match.call()
  h <- SpatialGwrHandle$fit_formula(
    formula = canonicalize_formula(formula),
    data = as_so_table(data),
    coords = ensure_real_matrix(coords, "coords"),
    kernel = ensure_scalar_chr(kernel, "kernel"),
    adaptive = ensure_scalar_bool(adaptive, "adaptive"),
    bandwidth = as_opt_real(bandwidth, "bandwidth"),
    criterion = ensure_scalar_chr(criterion, "criterion"),
    sigma_mode = ensure_scalar_chr(sigma_mode, "sigma_mode"),
    missing = ensure_scalar_chr(missing, "missing"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter")
  )
  out <- h$to_r()
  out$.handle <- h
  out$call <- cl
  structure(out, class = c("so_gwr", "list"))
}

#' @export
predict.so_gwr <- function(object, newdata, coords_new, ...) {
  object$.handle$predict(
    ensure_real_matrix(newdata, "newdata"),
    ensure_real_matrix(coords_new, "coords_new")
  )
}

#' @export
print.so_gwr <- function(x, ...) {
  cat(sprintf(
    "StatOxide GWR (n = %d, kernel = '%s', adaptive = %s, bw = %.3f)\n",
    x$n_obs, x$kernel, x$adaptive, x$bandwidth
  ))
  cat(sprintf(
    "  ENP = %.2f, R^2 = %.4f, Adj R^2 = %.4f, AICc = %.2f\n",
    x$enp, x$r_squared, x$adj_r_squared, x$aicc
  ))
  invisible(x)
}

#' Fit a Multiscale Geographically Weighted Regression (MGWR) Model
#'
#' @param y Numeric response vector (or formula when `data` is supplied).
#' @param x Numeric `(n x p)` design matrix.
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param kernel Kernel: `"bisquare"` (default), `"gaussian"`, `"exponential"`, or `"tricube"`.
#' @param adaptive Logical; use adaptive k-NN bandwidths (default `TRUE`).
#' @param criterion Bandwidth selection criterion: `"aicc"` (default) or `"cv"`.
#' @param sigma_mode `"simple_trace"` (default) or `"normalized_trace"`.
#' @param convergence Backfitting convergence metric: `"soc_f"` (default) or `"soc_rss"`.
#' @param tol Backfitting tolerance (default `1e-5`).
#' @param max_iter Maximum backfitting iterations (default `200L`).
#' @param bw_tol Inner bandwidth search tolerance (default `1e-3`).
#' @param alpha Significance level (default `0.05`).
#' @param col_names Optional character vector of predictor names.
#' @param data Optional data frame when `y` is a formula.
#' @param missing Missing-data policy for formula mode (default `"raise"`).
#' @return A fitted object of class `"so_mgwr"`.
#' @export
so_mgwr <- function(
    y,
    x = NULL,
    coords,
    kernel = "bisquare",
    adaptive = TRUE,
    criterion = "aicc",
    sigma_mode = "simple_trace",
    convergence = "soc_f",
    tol = 1e-5,
    max_iter = 200L,
    bw_tol = 1e-3,
    alpha = 0.05,
    col_names = NULL,
    data = NULL,
    missing = "raise") {
  cl <- match.call()
  if (inherits(y, "formula") || is.character(y)) {
    return(so_mgwr_formula(
      formula = y, data = data, coords = coords, kernel = kernel,
      adaptive = adaptive, criterion = criterion, sigma_mode = sigma_mode,
      convergence = convergence, missing = missing, tol = tol,
      max_iter = max_iter, bw_tol = bw_tol, alpha = alpha
    ))
  }
  x_mat <- ensure_real_matrix(x, "x")
  cn <- if (is.null(col_names)) colnames(x_mat) else col_names
  h <- SpatialMgwrHandle$fit(
    y = ensure_real_vec(y, "y"),
    x = x_mat,
    coords = ensure_real_matrix(coords, "coords"),
    kernel = ensure_scalar_chr(kernel, "kernel"),
    adaptive = ensure_scalar_bool(adaptive, "adaptive"),
    criterion = ensure_scalar_chr(criterion, "criterion"),
    sigma_mode = ensure_scalar_chr(sigma_mode, "sigma_mode"),
    convergence = ensure_scalar_chr(convergence, "convergence"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    bw_tol = ensure_scalar_real(bw_tol, "bw_tol"),
    alpha = ensure_scalar_real(alpha, "alpha"),
    col_names = as_opt_chr_vec(cn, "col_names")
  )
  out <- h$to_r()
  out$.handle <- h
  out$call <- cl
  structure(out, class = c("so_mgwr", "list"))
}

#' Fit an MGWR Model from Formula and Data Frame
#'
#' @inheritParams so_mgwr
#' @param formula Wilkinson-Rogers formula or character string.
#' @return A fitted object of class `"so_mgwr"`.
#' @export
so_mgwr_formula <- function(
    formula,
    data,
    coords,
    kernel = "bisquare",
    adaptive = TRUE,
    criterion = "aicc",
    sigma_mode = "simple_trace",
    convergence = "soc_f",
    missing = "raise",
    tol = 1e-5,
    max_iter = 200L,
    bw_tol = 1e-3,
    alpha = 0.05) {
  cl <- match.call()
  h <- SpatialMgwrHandle$fit_formula(
    formula = canonicalize_formula(formula),
    data = as_so_table(data),
    coords = ensure_real_matrix(coords, "coords"),
    kernel = ensure_scalar_chr(kernel, "kernel"),
    adaptive = ensure_scalar_bool(adaptive, "adaptive"),
    criterion = ensure_scalar_chr(criterion, "criterion"),
    sigma_mode = ensure_scalar_chr(sigma_mode, "sigma_mode"),
    convergence = ensure_scalar_chr(convergence, "convergence"),
    missing = ensure_scalar_chr(missing, "missing"),
    tol = ensure_scalar_real(tol, "tol"),
    max_iter = ensure_scalar_int(max_iter, "max_iter"),
    bw_tol = ensure_scalar_real(bw_tol, "bw_tol"),
    alpha = ensure_scalar_real(alpha, "alpha")
  )
  out <- h$to_r()
  out$.handle <- h
  out$call <- cl
  structure(out, class = c("so_mgwr", "list"))
}

#' @export
print.so_mgwr <- function(x, ...) {
  cat(sprintf(
    "StatOxide MGWR (n = %d, converged = %s in %d iter, ENP = %.2f, R^2 = %.4f, AICc = %.2f)\n",
    x$n_obs, x$converged, x$iterations, x$enp, x$r_squared, x$aicc
  ))
  cat("  Bandwidths:\n")
  print(round(x$bandwidths, 3L))
  invisible(x)
}

# ==============================================================================
# 5. Geostatistics (Variograms, Ordinary & Universal Kriging) & 2D FEM SPDE
# ==============================================================================

#' Compute an Empirical Semivariogram
#'
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param z Numeric observation vector of length `n`.
#' @param n_bins Positive integer number of distance bins (default `15L`).
#' @param max_dist Optional maximum lag distance cutoff.
#' @param estimator `"matheron"` (default) or `"cressie_hawkins"`.
#' @return An object of class `"so_empirical_variogram"`.
#' @export
so_empirical_variogram <- function(
    coords,
    z,
    n_bins = 15L,
    max_dist = NULL,
    estimator = "matheron") {
  h <- SpatialEmpiricalVariogramHandle$compute(
    coords = ensure_real_matrix(coords, "coords"),
    z = ensure_real_vec(z, "z"),
    n_bins = ensure_scalar_int(n_bins, "n_bins"),
    max_dist = as_opt_real(max_dist, "max_dist"),
    estimator = ensure_scalar_chr(estimator, "estimator")
  )
  out <- h$to_r()
  out$.handle <- h
  structure(out, class = c("so_empirical_variogram", "list"))
}

#' @export
print.so_empirical_variogram <- function(x, ...) {
  cat(sprintf(
    "StatOxide EmpiricalVariogram (%s, %d bins)\n",
    x$estimator, length(x$lags)
  ))
  invisible(x)
}

#' Fit a Parametric Isotropic Variogram Model
#'
#' @param empirical An `"so_empirical_variogram"` object from `so_empirical_variogram()`.
#' @param model Variogram family: `"spherical"` (default), `"exponential"`,
#'   `"gaussian"`, or `"matern"`.
#' @param nu Smoothness parameter for `"matern"` (default `1.0`).
#' @return An object of class `"so_variogram_fit"`.
#' @export
so_fit_variogram <- function(empirical, model = "spherical", nu = 1.0) {
  if (!inherits(empirical, "so_empirical_variogram") || is.null(empirical$.handle)) {
    stop("`empirical` must be an `so_empirical_variogram` object.", call. = FALSE)
  }
  h <- SpatialVariogramFitHandle$fit(
    empirical = empirical$.handle,
    model = ensure_scalar_chr(model, "model"),
    nu = ensure_scalar_real(nu, "nu")
  )
  .wrap_spatial_variogram_fit(h)
}

#' Construct a Parametric Isotropic Variogram from Known Parameters
#'
#' @param model `"spherical"`, `"exponential"`, `"gaussian"`, or `"matern"`.
#' @param nugget Non-negative nugget variance.
#' @param partial_sill Positive partial sill variance.
#' @param range Positive range parameter.
#' @param nu Smoothness parameter for `"matern"` (default `1.0`).
#' @return An object of class `"so_variogram_fit"`.
#' @export
so_variogram <- function(model, nugget, partial_sill, range, nu = 1.0) {
  h <- SpatialVariogramFitHandle$new(
    model = ensure_scalar_chr(model, "model"),
    nugget = ensure_scalar_real(nugget, "nugget"),
    partial_sill = ensure_scalar_real(partial_sill, "partial_sill"),
    range = ensure_scalar_real(range, "range"),
    nu = ensure_scalar_real(nu, "nu")
  )
  .wrap_spatial_variogram_fit(h)
}

#' Evaluate a Parametric Variogram's Correlation, Semivariance, or Covariance
#'
#' @param variogram An `"so_variogram_fit"` object.
#' @param h Numeric vector of lag distances.
#' @param what Quantity to evaluate: `"semivariance"` (default), `"covariance"`,
#'   or `"correlation"`.
#' @return Numeric vector of evaluated values.
#' @export
so_variogram_eval <- function(variogram, h, what = c("semivariance", "covariance", "correlation")) {
  if (!inherits(variogram, "so_variogram_fit") || is.null(variogram$.handle)) {
    stop("`variogram` must be an `so_variogram_fit` object.", call. = FALSE)
  }
  what <- match.arg(what)
  hv <- ensure_real_vec(h, "h")
  switch(what,
    semivariance = variogram$.handle$semivariance(hv),
    covariance = variogram$.handle$covariance(hv),
    correlation = variogram$.handle$correlation(hv)
  )
}

#' @export
print.so_variogram_fit <- function(x, ...) {
  cat(sprintf(
    "StatOxide VariogramFit (%s): nugget = %.4f, partial_sill = %.4f, range = %.4f, sill = %.4f\n",
    x$model, x$nugget, x$partial_sill, x$range, x$sill
  ))
  invisible(x)
}

#' Fit an Ordinary Kriging Spatial Interpolator
#'
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param z Numeric observation vector of length `n`.
#' @param variogram An `"so_variogram_fit"` object.
#' @return An object of class `c("so_ordinary_kriging", "so_kriging")`.
#' @export
so_ordinary_kriging <- function(coords, z, variogram) {
  if (!inherits(variogram, "so_variogram_fit") || is.null(variogram$.handle)) {
    stop("`variogram` must be an `so_variogram_fit` object.", call. = FALSE)
  }
  h <- SpatialOrdinaryKrigingHandle$fit(
    coords = ensure_real_matrix(coords, "coords"),
    z = ensure_real_vec(z, "z"),
    variogram = variogram$.handle
  )
  out <- h$to_r()
  out$.handle <- h
  structure(out, class = c("so_ordinary_kriging", "so_kriging", "list"))
}

#' Fit a Universal Kriging Spatial Interpolator
#'
#' @param coords Numeric `(n x d)` coordinate matrix.
#' @param z Numeric observation vector of length `n`.
#' @param variogram An `"so_variogram_fit"` object.
#' @param drift Optional explicit `(n x q)` drift design matrix.
#' @param degree Optional polynomial drift degree (`0L`, `1L`, or `2L`; default `1L`
#'   when `drift` is `NULL`).
#' @return An object of class `c("so_universal_kriging", "so_kriging")`.
#' @export
so_universal_kriging <- function(coords, z, variogram, drift = NULL, degree = NULL) {
  if (!inherits(variogram, "so_variogram_fit") || is.null(variogram$.handle)) {
    stop("`variogram` must be an `so_variogram_fit` object.", call. = FALSE)
  }
  if (!is.null(drift) && !is.null(degree)) {
    stop("Specify either `drift` or `degree`, not both.", call. = FALSE)
  }
  c_mat <- ensure_real_matrix(coords, "coords")
  z_vec <- ensure_real_vec(z, "z")
  if (!is.null(drift)) {
    h <- SpatialUniversalKrigingHandle$fit(
      coords = c_mat,
      z = z_vec,
      drift = ensure_real_matrix(drift, "drift"),
      variogram = variogram$.handle
    )
  } else {
    deg <- if (is.null(degree)) 1L else ensure_scalar_int(degree, "degree")
    h <- SpatialUniversalKrigingHandle$fit_polynomial(
      coords = c_mat,
      z = z_vec,
      degree = deg,
      variogram = variogram$.handle
    )
  }
  out <- h$to_r()
  out$.handle <- h
  structure(out, class = c("so_universal_kriging", "so_kriging", "list"))
}

#' @export
predict.so_ordinary_kriging <- function(object, newdata, ...) {
  res <- object$.handle$predict(ensure_real_matrix(newdata, "newdata"))
  structure(res, class = c("so_kriging_prediction", "list"))
}

#' @export
predict.so_universal_kriging <- function(object, newdata, query_drift = NULL, ...) {
  qd <- if (is.null(query_drift)) NULL else ensure_real_matrix(query_drift, "query_drift")
  res <- object$.handle$predict(ensure_real_matrix(newdata, "newdata"), qd)
  structure(res, class = c("so_kriging_prediction", "list"))
}

#' Exact Dubrule (1983) Leave-One-Out Cross-Validation for Kriging
#'
#' @param object An `"so_ordinary_kriging"` or `"so_universal_kriging"` object.
#' @return A list of class `"so_kriging_loo_cv"`.
#' @export
so_kriging_loo_cv <- function(object) {
  if (!inherits(object, "so_kriging") || is.null(object$.handle)) {
    stop("`object` must be an `so_ordinary_kriging` or `so_universal_kriging` object.", call. = FALSE)
  }
  res <- object$.handle$loo_cv()
  structure(res, class = c("so_kriging_loo_cv", "list"))
}

#' @export
print.so_ordinary_kriging <- function(x, ...) {
  cat(sprintf(
    "StatOxide OrdinaryKriging (gls_mean = %.4f, model = '%s')\n",
    x$gls_mean, x$variogram$model
  ))
  invisible(x)
}

#' @export
print.so_universal_kriging <- function(x, ...) {
  cat(sprintf(
    "StatOxide UniversalKriging (p_drift = %d, model = '%s')\n",
    length(x$gls_beta), x$variogram$model
  ))
  invisible(x)
}

#' @export
print.so_kriging_loo_cv <- function(x, ...) {
  cat(sprintf(
    "StatOxide Kriging LOO-CV (n = %d): RMSE = %.4f, MAE = %.4f, MSSE = %.4f\n",
    length(x$predicted), x$rmse, x$mae, x$mean_standardized_sq_error
  ))
  invisible(x)
}

#' Construct a 2D Triangular Finite-Element Mesh
#'
#' @param vertices Numeric `(n_v x 2)` vertex coordinate matrix.
#' @param triangles 1-based integer `(n_t x 3)` vertex index matrix.
#' @return An object of class `"so_triangular_mesh"`.
#' @export
so_triangular_mesh <- function(vertices, triangles) {
  t_mat <- as.matrix(triangles)
  storage.mode(t_mat) <- "integer"
  h <- SpatialMesh2dHandle$new(
    vertices = ensure_real_matrix(vertices, "vertices"),
    triangles = t_mat
  )
  .wrap_spatial_mesh(h)
}

#' Construct a Regular Triangulated 2D Grid Mesh
#'
#' @param nx,ny Positive integer grid vertex counts (`>= 2L`).
#' @param x_bounds Length-2 numeric vector `c(x_min, x_max)` (default `c(0, 1)`).
#' @param y_bounds Length-2 numeric vector `c(y_min, y_max)` (default `c(0, 1)`).
#' @return An object of class `"so_triangular_mesh"`.
#' @export
so_triangular_mesh_grid <- function(nx, ny, x_bounds = c(0, 1), y_bounds = c(0, 1)) {
  h <- SpatialMesh2dHandle$from_regular_grid(
    nx = ensure_scalar_int(nx, "nx"),
    ny = ensure_scalar_int(ny, "ny"),
    x_bounds = if (is.null(x_bounds)) NULL else ensure_real_vec(x_bounds, "x_bounds"),
    y_bounds = if (is.null(y_bounds)) NULL else ensure_real_vec(y_bounds, "y_bounds")
  )
  .wrap_spatial_mesh(h)
}

#' Locate a 2D Point in a Triangular Mesh (Barycentric Coordinates)
#'
#' @param mesh An `"so_triangular_mesh"` object.
#' @param point Length-2 numeric vector `c(x, y)`.
#' @return `NULL` if outside the mesh, or `list(triangle = <1-based index>, weights = c(w1, w2, w3))`.
#' @export
so_mesh_locate <- function(mesh, point) {
  if (!inherits(mesh, "so_triangular_mesh") || is.null(mesh$.handle)) {
    stop("`mesh` must be an `so_triangular_mesh` object.", call. = FALSE)
  }
  mesh$.handle$barycentric_locate(ensure_real_vec(point, "point"))
}

#' Build Sparse Barycentric Observation Projection Matrix A
#'
#' @param mesh An `"so_triangular_mesh"` object.
#' @param points Numeric `(n x 2)` query coordinate matrix.
#' @return Sparse CSC list with `nrows`, `ncols`, `nnz`, `col_ptr`, `row_idx`, `values`.
#' @export
so_mesh_observation_matrix <- function(mesh, points) {
  if (!inherits(mesh, "so_triangular_mesh") || is.null(mesh$.handle)) {
    stop("`mesh` must be an `so_triangular_mesh` object.", call. = FALSE)
  }
  mesh$.handle$observation_matrix(ensure_real_matrix(points, "points"))
}

#' @export
print.so_triangular_mesh <- function(x, ...) {
  cat(sprintf(
    "StatOxide TriangularMesh2d (n_vertices = %d, n_triangles = %d)\n",
    x$n_vertices, x$n_triangles
  ))
  invisible(x)
}

#' Construct a 2D FEM SPDE Matern (nu = 1) Gaussian Markov Random Field
#'
#' @param mesh An `"so_triangular_mesh"` object.
#' @param kappa,tau Optional SPDE parameters `(kappa, tau)`.
#' @param range,marginal_std Optional intuitive Matern parameterization `(range, marginal_std)`.
#' @return An object of class `"so_fem_spde"`.
#' @export
so_fem_spde <- function(mesh, kappa = NULL, tau = NULL, range = NULL, marginal_std = NULL) {
  if (!inherits(mesh, "so_triangular_mesh") || is.null(mesh$.handle)) {
    stop("`mesh` must be an `so_triangular_mesh` object.", call. = FALSE)
  }
  has_kt <- !is.null(kappa) || !is.null(tau)
  has_rs <- !is.null(range) || !is.null(marginal_std)
  if (has_kt && has_rs) {
    stop("Specify either (kappa, tau) or (range, marginal_std), not both.", call. = FALSE)
  }
  if (has_kt) {
    if (is.null(kappa) || is.null(tau)) {
      stop("Both `kappa` and `tau` must be provided together.", call. = FALSE)
    }
    h <- SpatialFemSpdeHandle$new(
      mesh = mesh$.handle,
      kappa = ensure_scalar_real(kappa, "kappa"),
      tau = ensure_scalar_real(tau, "tau")
    )
  } else if (has_rs) {
    if (is.null(range) || is.null(marginal_std)) {
      stop("Both `range` and `marginal_std` must be provided together.", call. = FALSE)
    }
    h <- SpatialFemSpdeHandle$from_range_and_sigma(
      mesh = mesh$.handle,
      range = ensure_scalar_real(range, "range"),
      marginal_std = ensure_scalar_real(marginal_std, "marginal_std")
    )
  } else {
    stop("Specify either (kappa, tau) or (range, marginal_std).", call. = FALSE)
  }
  .wrap_spatial_fem_spde(h)
}

#' Refactor an FEM SPDE GMRF at Updated (kappa, tau) Reusing AMD Symbolic Analysis
#'
#' @param spde An `"so_fem_spde"` object.
#' @param kappa,tau New positive SPDE parameters.
#' @return A new `"so_fem_spde"` object.
#' @export
so_fem_spde_update <- function(spde, kappa, tau) {
  if (!inherits(spde, "so_fem_spde") || is.null(spde$.handle)) {
    stop("`spde` must be an `so_fem_spde` object.", call. = FALSE)
  }
  h <- spde$.handle$with_params(
    ensure_scalar_real(kappa, "kappa"),
    ensure_scalar_real(tau, "tau")
  )
  .wrap_spatial_fem_spde(h)
}

#' Compute Exact Log-Determinant ln det Q(kappa, tau) of an FEM SPDE Prior
#'
#' @param spde An `"so_fem_spde"` object.
#' @return Numeric scalar log-determinant.
#' @export
so_fem_spde_log_det <- function(spde) {
  if (!inherits(spde, "so_fem_spde") || is.null(spde$.handle)) {
    stop("`spde` must be an `so_fem_spde` object.", call. = FALSE)
  }
  spde$.handle$log_det()
}

#' Compute Exact Prior Vertex Variances diag(Q^-1) via Takahashi Selected Inverse
#'
#' @param spde An `"so_fem_spde"` object.
#' @return Numeric vector of prior marginal variances at each mesh vertex.
#' @export
so_fem_spde_prior_variances <- function(spde) {
  if (!inherits(spde, "so_fem_spde") || is.null(spde$.handle)) {
    stop("`spde` must be an `so_fem_spde` object.", call. = FALSE)
  }
  spde$.handle$prior_variances()
}

#' Extract Lower-Triangle Sparse Precision Matrix Q(kappa, tau) in CSC Format
#'
#' @param spde An `"so_fem_spde"` object.
#' @return Sparse CSC list with `nrows`, `ncols`, `nnz`, `col_ptr`, `row_idx`, `values`.
#' @export
so_fem_spde_precision <- function(spde) {
  if (!inherits(spde, "so_fem_spde") || is.null(spde$.handle)) {
    stop("`spde` must be an `so_fem_spde` object.", call. = FALSE)
  }
  spde$.handle$precision_lower_csc()
}

#' Condition a 2D FEM SPDE Prior on Gaussian Observations
#'
#' @param spde An `"so_fem_spde"` object.
#' @param obs_points Numeric `(n x 2)` observation coordinate matrix.
#' @param y Numeric response vector of length `n`.
#' @param noise_var Positive Gaussian observation noise variance.
#' @return An object of class `"so_spde_posterior"`.
#' @export
so_fem_spde_posterior <- function(spde, obs_points, y, noise_var) {
  if (!inherits(spde, "so_fem_spde") || is.null(spde$.handle)) {
    stop("`spde` must be an `so_fem_spde` object.", call. = FALSE)
  }
  h <- spde$.handle$posterior(
    obs_points = ensure_real_matrix(obs_points, "obs_points"),
    y = ensure_real_vec(y, "y"),
    noise_var = ensure_scalar_real(noise_var, "noise_var")
  )
  .wrap_spatial_spde_posterior(h)
}

#' @export
predict.so_spde_posterior <- function(object, newdata, ...) {
  res <- object$.handle$predict(ensure_real_matrix(newdata, "newdata"))
  structure(res, class = c("so_kriging_prediction", "list"))
}

#' @export
print.so_fem_spde <- function(x, ...) {
  cat(sprintf(
    "StatOxide FemSpdeMatern (n_vertices = %d, kappa = %.4f, tau = %.4f, range = %.4f)\n",
    x$n_vertices, x$kappa, x$tau, x$theoretical_range
  ))
  invisible(x)
}

#' @export
print.so_spde_posterior <- function(x, ...) {
  cat(sprintf(
    "StatOxide SpdePosterior (n_vertices = %d, marginal_log_lik = %.4f)\n",
    length(x$vertex_mean), x$marginal_log_likelihood
  ))
  invisible(x)
}

# ==============================================================================
# 6. Track 4: 2D Spatial Point Processes (Ripley K/L, PCF g, CSR Envelopes)
# ==============================================================================

#' Estimate Ripley's K(r) Function for a 2D Spatial Point Pattern
#'
#' @param coords Numeric `(n x 2)` point coordinate matrix.
#' @param radii Numeric vector of positive evaluation radii.
#' @param window Optional rectangular window `c(x_min, x_max, y_min, y_max)` or
#'   named list; defaults to tight bounding box of `coords`.
#' @param correction Edge correction: `"isotropic"` (default), `"translation"`,
#'   `"border"`, or `"none"`.
#' @return A list of class `"so_ripley_k"`.
#' @export
so_ripley_k <- function(coords, radii, window = NULL, correction = "isotropic") {
  res <- rs_spatial_ripley_k(
    coords = ensure_real_matrix(coords, "coords"),
    radii = ensure_real_vec(radii, "radii"),
    window = .coerce_rect_window(window),
    correction = ensure_scalar_chr(correction, "correction")
  )
  structure(res, class = c("so_ripley_k", "list"))
}

#' Estimate Besag's L(r) and Centered L(r) - r Function
#'
#' @inheritParams so_ripley_k
#' @return A list of class `"so_ripley_l"`.
#' @export
so_ripley_l <- function(coords, radii, window = NULL, correction = "isotropic") {
  res <- rs_spatial_ripley_l(
    coords = ensure_real_matrix(coords, "coords"),
    radii = ensure_real_vec(radii, "radii"),
    window = .coerce_rect_window(window),
    correction = ensure_scalar_chr(correction, "correction")
  )
  structure(res, class = c("so_ripley_l", "list"))
}

#' Estimate the Epanechnikov Kernel Pair-Correlation Function g(r)
#'
#' @inheritParams so_ripley_k
#' @param bandwidth Optional Epanechnikov kernel bandwidth (Stoyan rule when `NULL`).
#' @return A list of class `"so_pair_correlation"`.
#' @export
so_pair_correlation_g <- function(
    coords,
    radii,
    window = NULL,
    correction = "isotropic",
    bandwidth = NULL) {
  res <- rs_spatial_pair_correlation_g(
    coords = ensure_real_matrix(coords, "coords"),
    radii = ensure_real_vec(radii, "radii"),
    window = .coerce_rect_window(window),
    correction = ensure_scalar_chr(correction, "correction"),
    bandwidth = as_opt_real(bandwidth, "bandwidth")
  )
  structure(res, class = c("so_pair_correlation", "list"))
}

#' Complete Spatial Randomness (CSR) Monte Carlo Envelopes with MAD and DCLF Tests
#'
#' @inheritParams so_ripley_k
#' @param n_sim Number of CSR Monte Carlo simulations (default `99L`).
#' @param rank Envelope rank (default `1L`).
#' @param summary Summary functional: `"centered_l"` (default), `"k"`, `"l"`, or `"g"`.
#' @param process Null CSR process: `"binomial_fixed_n"` (default) or `"poisson"`.
#' @param bandwidth Optional Epanechnikov bandwidth when `summary = "g"`.
#' @param use_theoretical_mean Logical; center MAD/DCLF around theoretical CSR curve (default `FALSE`).
#' @param seed Integer RNG seed (default `42L`).
#' @return A list of class `"so_csr_envelope"`.
#' @export
so_csr_envelope <- function(
    coords,
    radii,
    window = NULL,
    n_sim = 99L,
    rank = 1L,
    summary = "centered_l",
    correction = "isotropic",
    process = "binomial_fixed_n",
    bandwidth = NULL,
    use_theoretical_mean = FALSE,
    seed = 42L) {
  res <- rs_spatial_csr_envelope(
    coords = ensure_real_matrix(coords, "coords"),
    radii = ensure_real_vec(radii, "radii"),
    window = .coerce_rect_window(window),
    n_sim = ensure_scalar_int(n_sim, "n_sim"),
    rank = ensure_scalar_int(rank, "rank"),
    summary = ensure_scalar_chr(summary, "summary"),
    correction = ensure_scalar_chr(correction, "correction"),
    process = ensure_scalar_chr(process, "process"),
    bandwidth = as_opt_real(bandwidth, "bandwidth"),
    use_theoretical_mean = ensure_scalar_bool(use_theoretical_mean, "use_theoretical_mean"),
    seed = ensure_scalar_int(seed, "seed")
  )
  structure(res, class = c("so_csr_envelope", "list"))
}

#' @export
print.so_ripley_k <- function(x, ...) {
  cat(sprintf(
    "StatOxide Ripley K(r) (n = %d, %d radii, correction = '%s', intensity = %.4f)\n",
    x$n_points, length(x$radii), x$correction, x$intensity
  ))
  invisible(x)
}

#' @export
print.so_ripley_l <- function(x, ...) {
  cat(sprintf(
    "StatOxide Besag L(r) (n = %d, %d radii, correction = '%s', intensity = %.4f)\n",
    x$n_points, length(x$radii), x$correction, x$intensity
  ))
  invisible(x)
}

#' @export
print.so_pair_correlation <- function(x, ...) {
  cat(sprintf(
    "StatOxide Pair Correlation g(r) (n = %d, %d radii, bw = %.4f, correction = '%s')\n",
    x$n_points, length(x$radii), x$bandwidth, x$correction
  ))
  invisible(x)
}

#' @export
print.so_csr_envelope <- function(x, ...) {
  cat(sprintf(
    "StatOxide CSR Envelope (summary = '%s', n_sim = %d, rank = %d)\n",
    x$summary, x$n_sim, x$rank
  ))
  cat(sprintf(
    "  MAD test:  stat = %.5f, p = %.4g\n",
    x$mad_test$statistic, x$mad_test$p_value
  ))
  cat(sprintf(
    "  DCLF test: stat = %.5f, p = %.4g\n",
    x$dclf_test$statistic, x$dclf_test$p_value
  ))
  invisible(x)
}
