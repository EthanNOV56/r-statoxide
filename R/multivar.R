# Layer 1 API: Multivariate Analysis (`so-multivar`)

#' Principal Component Analysis (PCA) via StatOxide
#'
#' Fits exact SVD-based Principal Component Analysis (`so-multivar`) using
#' `Pca::fit_with_config`, supporting optional centering, unit-dispersion
#' scaling, and rank-deficient zero-padding.
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_components Optional integer number of components (defaults to
#'   `min(n, p)`).
#' @param standardize Logical; scale columns to unit sample dispersion (`ddof = 1`)
#'   before PCA? Default `FALSE`.
#' @param center Logical; subtract training column means before SVD? Default
#'   `TRUE`.
#' @param zero_pad_rank_deficient Logical; allow `n_components <= ncol(x)` when
#'   `nrow(x) < ncol(x)` or `x` is rank-deficient by zero-padding trailing
#'   components? Default `FALSE`.
#' @param weights Optional non-negative observation weights vector of length
#'   `nrow(x)`.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"` (exact integer row replication), or
#'   `"sampling"` (survey weights).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"` (listwise
#'   row removal), or `"propagate"` (rejected at estimation).
#' @returns An S3 object of class `c("so_pca", "so_multivar")`.
#' @export
so_pca <- function(
  x,
  n_components = NULL,
  standardize = FALSE,
  center = TRUE,
  zero_pad_rank_deficient = FALSE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate")
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- PcaHandle$fit(
    ensure_real_matrix(x, "x"),
    isTRUE(center),
    isTRUE(standardize),
    isTRUE(zero_pad_rank_deficient),
    missing,
    as_opt_int(n_components, "n_components"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "pca"), d),
    class = c("so_pca", "so_multivar")
  )
}

#' Exploratory Factor Analysis via StatOxide
#'
#' Fits Exploratory Factor Analysis (`"ml"`, `"paf"`, or `"minres"`) with
#' optional `"varimax"`, `"promax"`, `"oblimin"`, or `"none"` rotation
#' (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_factors Positive integer number of latent factors.
#' @param method Extraction method: `"ml"` (default), `"paf"`, or `"minres"`.
#' @param rotation Rotation criterion: `"varimax"` (default), `"promax"`,
#'   `"oblimin"`, or `"none"`.
#' @param max_iter Maximum optimization iterations (default `500L`).
#' @param tol Convergence tolerance (default `1e-7`).
#' @returns An S3 object of class `c("so_fa", "so_multivar")`.
#' @export
so_fa <- function(
  x,
  n_factors,
  method = c("ml", "paf", "minres"),
  rotation = c("varimax", "promax", "oblimin", "none"),
  max_iter = 500L,
  tol = 1e-7
) {
  method <- match.arg(method)
  rotation <- match.arg(rotation)
  handle <- FaHandle$fit(
    ensure_real_matrix(x, "x"),
    as.integer(n_factors)[1L],
    method,
    rotation,
    as.integer(max_iter)[1L],
    as.double(tol)[1L]
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "fa"), d),
    class = c("so_fa", "so_multivar")
  )
}

#' Canonical Correlation Analysis (CCA) via StatOxide
#'
#' Fits Canonical Correlation Analysis (or Regularized CCA) via whitened SVD
#' with sequential Wilks' Lambda Rao F-tests (`so-multivar`).
#'
#' @param x Numeric matrix (`n x p_x`).
#' @param y Numeric matrix (`n x p_y`).
#' @param n_components Optional number of canonical dimensions (defaults to
#'   `min(p_x, p_y)`).
#' @param reg_x Non-negative ridge regularization on `S_xx` (default `0.0`).
#' @param reg_y Non-negative ridge regularization on `S_yy` (default `0.0`).
#' @returns An S3 object of class `c("so_cca", "so_multivar")`.
#' @export
so_cca <- function(x, y, n_components = NULL, reg_x = 0.0, reg_y = 0.0) {
  handle <- CcaHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_matrix(y, "y"),
    as.double(reg_x)[1L],
    as.double(reg_y)[1L],
    as_opt_int(n_components, "n_components")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "cca"), d),
    class = c("so_cca", "so_multivar")
  )
}

#' Gaussian Mixture Model (GMM) Clustering via StatOxide
#'
#' Fits an EM Gaussian Mixture Model with deterministic k-means++ multi-start
#' initialization (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_components Positive integer number of mixture components.
#' @param cov_type Covariance parameterization: `"full"` (default), `"tied"`,
#'   `"diag"`, or `"spherical"`.
#' @param max_iter Maximum EM iterations per restart (default `200L`).
#' @param tol Absolute log-likelihood convergence tolerance (default `1e-6`).
#' @param reg_covar Non-negative covariance diagonal floor (default `1e-6`).
#' @param n_init Number of deterministic k-means++ restarts (default `5L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_gmm", "so_multivar")`.
#' @export
so_gmm <- function(
  x,
  n_components,
  cov_type = c("full", "tied", "diag", "spherical"),
  max_iter = 200L,
  tol = 1e-6,
  reg_covar = 1e-6,
  n_init = 5L,
  seed = 42L
) {
  cov_type <- match.arg(cov_type)
  x_mat <- ensure_real_matrix(x, "x")
  handle <- GmmHandle$fit(
    x_mat,
    as.integer(n_components)[1L],
    cov_type,
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.double(reg_covar)[1L],
    as.integer(n_init)[1L],
    as.integer(seed)[1L]
  )
  d <- handle$details()
  d$cluster <- handle$predict(x_mat)
  structure(
    c(list(.handle = handle, call = match.call(), kind = "gmm"), d),
    class = c("so_gmm", "so_multivar")
  )
}

#' Linear Discriminant Analysis (LDA) via StatOxide
#'
#' Fits Linear Discriminant Analysis with optional shrinkage covariance
#' (`so-multivar`).
#'
#' @param x Numeric feature matrix (`n x p`).
#' @param y Class labels (factor, character, integer, or numeric).
#' @param shrinkage Optional covariance shrinkage in `[0, 1]` (default `NULL`
#'   for classical unregularized LDA).
#' @returns An S3 object of class `c("so_lda", "so_multivar")`.
#' @export
so_lda <- function(x, y, shrinkage = NULL) {
  x_mat <- ensure_real_matrix(x, "x")
  yf <- as.factor(y)
  y_codes <- as.integer(yf)
  class_labels <- levels(yf)
  handle <- LdaHandle$fit(
    x_mat,
    y_codes,
    class_labels,
    if (is.null(shrinkage)) NULL else as.double(shrinkage)[1L]
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "lda"), d),
    class = c("so_lda", "so_multivar")
  )
}

#' Quadratic Discriminant Analysis (QDA) via StatOxide
#'
#' Fits Quadratic Discriminant Analysis with per-class covariance matrices
#' (`so-multivar`).
#'
#' @param x Numeric feature matrix (`n x p`).
#' @param y Class labels (factor, character, integer, or numeric).
#' @param reg_param Covariance regularization in `[0, 1]` (default `0.0`).
#' @returns An S3 object of class `c("so_qda", "so_multivar")`.
#' @export
so_qda <- function(x, y, reg_param = 0.0) {
  x_mat <- ensure_real_matrix(x, "x")
  yf <- as.factor(y)
  y_codes <- as.integer(yf)
  class_labels <- levels(yf)
  handle <- QdaHandle$fit(
    x_mat,
    y_codes,
    class_labels,
    as.double(reg_param)[1L]
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "qda"), d),
    class = c("so_qda", "so_multivar")
  )
}

#' One-Way Multivariate Analysis of Variance (MANOVA) via StatOxide
#'
#' Computes Pillai's trace, Wilks' Lambda, Hotelling-Lawley trace, and Roy's
#' largest root with exact/approximate F-tests (`so-multivar`).
#'
#' @param y Numeric response matrix (`n x p`).
#' @param groups Group membership vector of length `n`.
#' @returns An S3 object of class `c("so_manova", "so_multivar")`.
#' @export
so_manova <- function(y, groups) {
  raw <- rs_multivar_manova(ensure_real_matrix(y, "y"), groups)
  structure(
    c(list(call = match.call(), kind = "manova"), raw),
    class = c("so_manova", "so_multivar")
  )
}

#' One-Sample or Two-Sample Hotelling's T-Squared Test via StatOxide
#'
#' Tests `H0: mu = mu0` (one-sample) or `H0: mu1 = mu2` (two-sample) using
#' exact F-distribution inference (`so-multivar`).
#'
#' @param x Numeric matrix (`n x p`).
#' @param y Optional second numeric matrix (`n2 x p`) for a two-sample test.
#' @param mu0 Null mean vector of length `p` for a one-sample test (default
#'   zeros).
#' @returns An S3 object of class `c("so_hotelling", "so_multivar")`.
#' @export
so_hotelling_t2 <- function(x, y = NULL, mu0 = NULL) {
  x_mat <- ensure_real_matrix(x, "x")
  raw <- if (!is.null(y)) {
    rs_multivar_hotelling_t2_2samp(x_mat, ensure_real_matrix(y, "y"))
  } else {
    mu_vec <- if (is.null(mu0)) rep(0.0, ncol(x_mat)) else ensure_real_vec(mu0, "mu0")
    rs_multivar_hotelling_t2_1samp(x_mat, mu_vec)
  }
  structure(
    c(list(call = match.call(), kind = "hotelling_t2", two_sample = !is.null(y)), raw),
    class = c("so_hotelling", "so_multivar")
  )
}

#' Partial Least Squares (PLS) Regression via StatOxide
#'
#' Fits NIPALS Partial Least Squares regression (`so-multivar`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector or matrix (`n x q`).
#' @param n_components Positive integer number of latent PLS components
#'   (default `2L`).
#' @param scale Logical; standardize columns? Default `TRUE`.
#' @param max_iter Maximum NIPALS iterations (default `500L`).
#' @param tol Convergence tolerance (default `1e-9`).
#' @returns An S3 object of class `c("so_pls", "so_multivar")`.
#' @export
so_pls <- function(x, y, n_components = 2L, scale = TRUE, max_iter = 500L, tol = 1e-9) {
  x_mat <- ensure_real_matrix(x, "x")
  y_mat <- if (is.matrix(y)) {
    ensure_real_matrix(y, "y")
  } else {
    matrix(ensure_real_vec(y, "y"), ncol = 1L)
  }
  handle <- PlsHandle$fit(
    x_mat,
    y_mat,
    as.integer(n_components)[1L],
    isTRUE(scale),
    as.integer(max_iter)[1L],
    as.double(tol)[1L]
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "pls"), d),
    class = c("so_pls", "so_multivar")
  )
}

#' FastICA Independent Component Analysis via StatOxide
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_components Optional number of independent components.
#' @param algorithm `"parallel"` (default) or `"deflation"`.
#' @param fun Contrast function: `"logcosh"` (default), `"exp"`, or `"cube"`.
#' @param max_iter Maximum iterations (default `200L`).
#' @param tol Convergence tolerance (default `1e-4`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_fast_ica", "so_multivar")`.
#' @export
so_fast_ica <- function(
  x,
  n_components = NULL,
  algorithm = c("parallel", "deflation"),
  fun = c("logcosh", "exp", "cube"),
  max_iter = 200L,
  tol = 1e-4,
  seed = 42L
) {
  algorithm <- match.arg(algorithm)
  fun <- match.arg(fun)
  raw <- rs_multivar_fast_ica(
    ensure_real_matrix(x, "x"),
    algorithm,
    fun,
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.integer(seed)[1L],
    as_opt_int(n_components, "n_components")
  )
  structure(
    c(list(call = match.call(), kind = "fast_ica"), raw),
    class = c("so_fast_ica", "so_multivar")
  )
}

#' Ledoit-Wolf Optimal Shrinkage Covariance Estimator via StatOxide
#'
#' @param x Numeric data matrix (`n x p`).
#' @param ddof Optional non-negative integer degrees-of-freedom adjustment
#'   (`NULL` uses the default `ddof = 0` MLE Ledoit-Wolf convention; pass `1L`
#'   for unbiased `n - 1` scaling).
#' @returns A named list with `covariance`, `shrinkage`, and `target_scale`.
#' @export
so_ledoit_wolf <- function(x, ddof = NULL) {
  x_mat <- ensure_real_matrix(x, "x")
  if (is.null(ddof)) {
    return(rs_multivar_ledoit_wolf(x_mat))
  }
  rs_multivar_ledoit_wolf_with_ddof(x_mat, as.integer(ddof)[1L])
}

#' Graphical Lasso Sparse Precision Matrix Estimator via StatOxide
#'
#' @param sample_cov Symmetric positive semi-definite sample covariance matrix.
#' @param alpha Non-negative L1 sparsity penalty on off-diagonal precision
#'   entries.
#' @param tol Duality gap convergence tolerance (default `1e-6`).
#' @param max_iter Maximum iterations (default `200L`).
#' @returns A named list with `covariance`, `precision`, `dual_gap`,
#'   `iterations`, and `converged`.
#' @export
so_graphical_lasso <- function(sample_cov, alpha, tol = 1e-6, max_iter = 200L) {
  rs_multivar_graphical_lasso(
    ensure_real_matrix(sample_cov, "sample_cov"),
    as.double(alpha)[1L],
    as.double(tol)[1L],
    as.integer(max_iter)[1L]
  )
}

#' Mardia's Multivariate Normality Test via StatOxide
#'
#' @param x Numeric data matrix (`n x p`).
#' @returns A named list with `skewness`, `skewness_df`, `skewness_p_value`,
#'   `kurtosis`, `kurtosis_z`, and `kurtosis_p_value`.
#' @export
so_mardia_test <- function(x) {
  rs_multivar_mardia_test(ensure_real_matrix(x, "x"))
}

#' Box's M Test for Equality of Covariance Matrices via StatOxide
#'
#' @param groups List of numeric group matrices (each `n_g x p`).
#' @returns A named list with `m_stat`, `df`, `p_value`, `f_stat`, and
#'   `f_p_value`.
#' @export
so_box_m <- function(groups) {
  if (!is.list(groups) || length(groups) < 2L) {
    stop("`groups` must be a list of at least 2 numeric matrices.", call. = FALSE)
  }
  mats <- lapply(seq_along(groups), function(i) {
    ensure_real_matrix(groups[[i]], sprintf("groups[[%d]]", i))
  })
  rs_multivar_box_m(mats)
}

#' lavaan-Style Structural Equation Modeling (SEM) via StatOxide
#'
#' @param syntax Character string containing lavaan-style SEM equations
#'   (`=~`, `~`, `~~`).
#' @param data A `data.frame` or named numeric `matrix` containing the manifest
#'   variables.
#' @param std_lv Logical; standardize exogenous latent variances to `1.0`?
#'   Default `FALSE`.
#' @param estimator Discrepancy estimator: `"ml"` (default), `"gls"`, `"uls"`,
#'   `"dwls"`, or `"wlsmv"`.
#' @param se Standard error strategy: `"expected"` (default), `"observed"`, or
#'   `"robust"` (Satorra-Bentler sandwich SEs and scaled chi-square).
#' @returns An S3 object of class `c("so_sem", "so_multivar")`.
#' @export
so_sem <- function(
  syntax,
  data,
  std_lv = FALSE,
  estimator = c("ml", "gls", "uls", "dwls", "wlsmv"),
  se = c("expected", "observed", "robust")
) {
  estimator <- match.arg(estimator)
  se <- match.arg(se)
  mat <- if (is.matrix(data)) {
    ensure_real_matrix(data, "data")
  } else {
    ensure_real_matrix(as.matrix(as.data.frame(as_so_table(data))), "data")
  }
  cnames <- colnames(mat)
  if (is.null(cnames)) {
    stop("`data` must have column names matching `syntax`.", call. = FALSE)
  }
  raw <- rs_multivar_sem(as.character(syntax)[1L], mat, cnames, estimator, se, isTRUE(std_lv))
  params <- data.frame(
    lhs = raw$lhs,
    op = raw$op,
    rhs = raw$rhs,
    estimate = raw$estimate,
    std.error = raw$std_error,
    z.value = raw$z_value,
    p.value = raw$p_value,
    std.all = raw$std_all,
    stringsAsFactors = FALSE
  )
  structure(
    list(
      call = match.call(),
      kind = "sem",
      estimator = estimator,
      se = se,
      params = params,
      chisq = raw$chisq,
      df = raw$df,
      cfi = raw$cfi,
      tli = raw$tli,
      rmsea = raw$rmsea,
      srmr = raw$srmr,
      aic = raw$aic,
      bic = raw$bic,
      sb_scaling_factor = raw$sb_scaling_factor,
      sb_chi2 = raw$sb_chi2,
      sb_p_value = raw$sb_p_value,
      converged = raw$converged
    ),
    class = c("so_sem", "so_multivar")
  )
}

#' @export
print.so_multivar <- function(x, ...) {
  if (inherits(x, "so_pca")) {
    cat(sprintf(
      "StatOxide PCA (n = %d, components = %d, cumulative var = %.2f%%)\n",
      x$nobs,
      x$n_components,
      100 * sum(x$explained_variance_ratio)
    ))
  } else if (inherits(x, "so_fa")) {
    cat(sprintf(
      "StatOxide Factor Analysis (n = %d, factors = %d, converged = %s)\n",
      x$nobs,
      x$n_factors,
      x$converged
    ))
  } else if (inherits(x, "so_cca")) {
    cat("StatOxide CCA canonical correlations:", paste(round(x$cor, 4), collapse = ", "), "\n")
  } else if (inherits(x, "so_gmm")) {
    cat(sprintf(
      "StatOxide GMM (n = %d, k = %d, logLik = %.2f, BIC = %.2f)\n",
      x$nobs,
      x$n_components,
      x$log_likelihood,
      x$bic
    ))
  } else if (inherits(x, c("so_lda", "so_qda"))) {
    cat(sprintf(
      "StatOxide %s (%d classes: %s)\n",
      toupper(x$kind),
      length(x$classes),
      paste(x$classes, collapse = ", ")
    ))
  } else if (inherits(x, "so_manova")) {
    cat(sprintf(
      "StatOxide One-Way MANOVA (n = %d, vars = %d, groups = %d, Pillai = %.4f, p = %.4g)\n",
      x$nobs,
      x$n_vars,
      x$n_groups,
      x$pillai$value,
      x$pillai$p_value
    ))
  } else if (inherits(x, "so_hotelling")) {
    cat(sprintf(
      "StatOxide Hotelling's T^2 = %.4f (F = %.4f, df = %.0f, %.0f, p = %.4g)\n",
      x$t2_stat,
      x$f_stat,
      x$df1,
      x$df2,
      x$p_value
    ))
  } else if (inherits(x, "so_pls")) {
    cat(sprintf(
      "StatOxide PLS Regression (n = %d, components = %d)\n",
      x$nobs,
      x$n_components
    ))
  } else if (inherits(x, "so_sem_wlsmv")) {
    cat(sprintf(
      "StatOxide Ordinal WLSMV SEM (wlsmv_chi2 = %.4f, df = %d, p = %.4g, CFI = %.4f, RMSEA = %.4f)\n",
      x$wlsmv_chi2,
      x$df,
      x$wlsmv_p_value,
      x$cfi,
      x$rmsea
    ))
  } else if (inherits(x, "so_sem_fiml")) {
    cat(sprintf(
      "StatOxide FIML SEM (patterns = %d, chisq = %.4f, df = %d, CFI = %.4f, RMSEA = %.4f)\n",
      x$n_patterns,
      x$chisq,
      x$df,
      x$cfi,
      x$rmsea
    ))
  } else if (inherits(x, "so_sem")) {
    cat(sprintf(
      "StatOxide SEM (chisq = %.4f, df = %d, CFI = %.4f, RMSEA = %.4f)\n",
      x$chisq,
      x$df,
      x$cfi,
      x$rmsea
    ))
  } else if (inherits(x, "so_mirt")) {
    cat(sprintf(
      "StatOxide MIRT (%s, n = %d, items = %d, factors = %d, logLik = %.2f, BIC = %.2f, converged = %s)\n",
      x$algorithm,
      x$nobs,
      x$n_items,
      x$n_factors,
      x$log_likelihood,
      x$bic,
      x$converged
    ))
  } else if (inherits(x, "so_dif")) {
    cat(sprintf(
      "StatOxide DIF (%s, items = %d)\n",
      x$method,
      nrow(x$rows)
    ))
  } else if (inherits(x, "so_polychoric")) {
    cat(sprintf(
      "StatOxide Polychoric Correlation (rho = %.4f, SE = %.4f, n = %d)\n",
      x$rho,
      x$std_error,
      x$nobs
    ))
  } else if (inherits(x, "so_polyserial")) {
    cat(sprintf(
      "StatOxide Polyserial Correlation (rho = %.4f, SE = %.4f, n = %d)\n",
      x$rho,
      x$std_error,
      x$nobs
    ))
  } else if (inherits(x, "so_polychoric_matrix")) {
    cat(sprintf(
      "StatOxide Polychoric Correlation Matrix (vars = %d, n = %d)\n",
      length(x$n_categories),
      x$nobs
    ))
  } else if (inherits(x, "so_lca")) {
    cat(sprintf(
      "StatOxide LCA (n = %d, items = %d, classes = %d, logLik = %.2f, BIC = %.2f, entropy = %.4f)\n",
      x$nobs,
      x$n_items,
      x$n_classes,
      x$log_likelihood,
      x$bic,
      x$entropy
    ))
  } else if (inherits(x, "so_lpa")) {
    cat(sprintf(
      "StatOxide LPA (%s, n = %d, features = %d, profiles = %d, logLik = %.2f, BIC = %.2f, entropy = %.4f)\n",
      x$profile,
      x$nobs,
      x$n_features,
      x$n_profiles,
      x$log_likelihood,
      x$bic,
      x$entropy
    ))
  } else if (inherits(x, "so_blrt")) {
    cat(sprintf(
      "StatOxide BLRT (%d vs %d, LR = %.4f, p = %.4g, n_boot = %d)\n",
      x$c_null,
      x$c_alt,
      x$lr_stat,
      x$p_value,
      x$n_boot
    ))
  } else if (inherits(x, "so_compositional_regression")) {
    cat(sprintf(
      "StatOxide Compositional Regression (n = %d, parts = %d, predictors = %d, R2_A = %.4f)\n",
      x$nobs,
      x$n_parts,
      x$n_predictors,
      x$r_squared_aitchison
    ))
  } else if (inherits(x, "so_compositional_predictor_regression")) {
    cat(sprintf(
      "StatOxide Compositional Predictor Regression (n = %d, parts = %d, R2 = %.4f, sigma = %.4f)\n",
      x$nobs,
      x$n_parts,
      x$r_squared,
      x$sigma
    ))
  } else if (inherits(x, "so_ca")) {
    cat(sprintf(
      "StatOxide Correspondence Analysis (%d x %d, dims = %d, total inertia = %.4f, chi2 = %.4f, p = %.4g)\n",
      x$n_rows,
      x$n_cols,
      x$n_components,
      x$total_inertia,
      x$chi2_stat,
      x$chi2_p_value
    ))
  } else if (inherits(x, "so_mca")) {
    cat(sprintf(
      "StatOxide Multiple Correspondence Analysis (%s, n = %d, vars = %d, cats = %d, dims = %d, inertia = %.4f)\n",
      x$method,
      x$nobs,
      x$n_vars,
      x$total_categories,
      x$n_components,
      x$total_inertia
    ))
  } else if (inherits(x, "so_mds")) {
    cat(sprintf(
      "StatOxide MDS (%s, n = %d, dims = %d, stress_1 = %.4f, converged = %s)\n",
      x$method,
      x$n_samples,
      x$n_components,
      x$stress_1,
      x$converged
    ))
  } else if (inherits(x, "so_randomized_pca")) {
    cat(sprintf(
      "StatOxide Randomized PCA (n = %d, components = %d, cumulative var = %.2f%%)\n",
      x$nobs,
      x$n_components,
      100 * sum(x$explained_variance_ratio)
    ))
  } else if (inherits(x, "so_probabilistic_pca")) {
    cat(sprintf(
      "StatOxide Probabilistic PCA (n = %d, components = %d, noise_var = %.4g, BIC = %.2f)\n",
      x$nobs,
      x$n_components,
      x$noise_variance,
      x$bic
    ))
  } else if (inherits(x, "so_sparse_pca")) {
    cat(sprintf(
      "StatOxide Sparse PCA (n = %d, components = %d, alpha = %g, converged = %s)\n",
      x$nobs,
      x$n_components,
      x$alpha,
      x$converged
    ))
  } else if (inherits(x, "so_bivariate_copula")) {
    cat(sprintf(
      "StatOxide BivariateCopula (family = %s, tau = %.4f)\n",
      x$family,
      x$kendall_tau
    ))
  } else if (inherits(x, "so_gaussian_copula")) {
    cat(sprintf("StatOxide GaussianCopula (dim = %d)\n", x$dim))
  } else if (inherits(x, "so_student_t_copula")) {
    cat(sprintf("StatOxide StudentTCopula (dim = %d, df = %.4f)\n", x$dim, x$df))
  } else if (inherits(x, "so_vine_copula")) {
    cat(sprintf(
      "StatOxide VineCopula (dim = %d, structure = %s, logLik = %.2f, AIC = %.2f)\n",
      x$dim,
      x$structure,
      x$log_likelihood,
      x$aic
    ))
  } else if (inherits(x, "so_gev")) {
    cat(sprintf(
      "StatOxide GEV Fit (%s, n = %d, loc = %.4f, scale = %.4f, shape = %.4f)\n",
      x$method,
      x$nobs,
      x$loc,
      x$scale,
      x$shape
    ))
  } else if (inherits(x, "so_gpd")) {
    cat(sprintf(
      "StatOxide GPD Fit (%s, n_exceed = %d/%d, u = %.4f, scale = %.4f, shape = %.4f)\n",
      x$method,
      x$n_exceed,
      x$n_total,
      x$threshold,
      x$scale,
      x$shape
    ))
  } else {
    cat(sprintf("StatOxide multivariate object (%s)\n", x$kind))
  }
  invisible(x)
}

#' @export
summary.so_multivar <- function(object, ...) {
  if (inherits(object, c("so_pca", "so_randomized_pca"))) {
    return(data.frame(
      component = paste0("PC", seq_len(object$n_components)),
      sdev = object$sdev,
      variance = object$explained_variance,
      proportion = object$explained_variance_ratio,
      cumulative = cumsum(object$explained_variance_ratio),
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(object, "so_manova")) {
    return(data.frame(
      test = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"),
      statistic = c(object$pillai$value, object$wilks$value, object$hotelling_lawley$value, object$roy$value),
      f.stat = c(object$pillai$f_stat, object$wilks$f_stat, object$hotelling_lawley$f_stat, object$roy$f_stat),
      df1 = c(object$pillai$df1, object$wilks$df1, object$hotelling_lawley$df1, object$roy$df1),
      df2 = c(object$pillai$df2, object$wilks$df2, object$hotelling_lawley$df2, object$roy$df2),
      p.value = c(object$pillai$p_value, object$wilks$p_value, object$hotelling_lawley$p_value, object$roy$p_value),
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(object, "so_sem")) {
    return(object$params)
  }
  if (inherits(object, "so_dif")) {
    return(object$rows)
  }
  if (inherits(object, c("so_ca", "so_mca"))) {
    return(data.frame(
      dimension = paste0("Dim", seq_len(object$n_components)),
      singular_value = object$singular_values,
      eigenvalue = object$eigenvalues,
      proportion = object$explained_inertia_ratio,
      cumulative = cumsum(object$explained_inertia_ratio),
      stringsAsFactors = FALSE
    ))
  }
  object
}

#' @export
predict.so_multivar <- function(object, newdata, type = c("class", "prob", "loglik"), ...) {
  x_mat <- ensure_real_matrix(newdata, "newdata")
  if (inherits(object, c("so_pca", "so_randomized_pca", "so_probabilistic_pca", "so_sparse_pca"))) {
    return(object$.handle$transform(x_mat))
  }
  if (inherits(object, "so_fa")) {
    method <- if (length(list(...)) > 0L && !is.null(list(...)$method)) list(...)$method else "regression"
    return(object$.handle$scores(x_mat, as.character(method)[1L]))
  }
  if (inherits(object, "so_gmm")) {
    type <- match.arg(type)
    if (type == "prob") {
      return(object$.handle$predict_proba(x_mat))
    }
    if (type == "loglik") {
      return(object$.handle$score_samples(x_mat))
    }
    return(object$.handle$predict(x_mat))
  }
  if (inherits(object, c("so_lda", "so_qda", "so_lca", "so_lpa"))) {
    type <- match.arg(type, c("class", "prob"))
    if (type == "prob") {
      return(object$.handle$predict_proba(x_mat))
    }
    return(object$.handle$predict(x_mat))
  }
  if (inherits(object, c("so_pls", "so_compositional_regression", "so_compositional_predictor_regression"))) {
    return(object$.handle$predict(x_mat))
  }
  if (inherits(object, "so_mirt")) {
    score_type <- if (missing(type)) "eap" else match.arg(type, c("eap", "map", "mle"))
    if (score_type == "map") {
      return(object$.handle$score_map(x_mat))
    }
    if (score_type == "mle") {
      return(object$.handle$score_mle(x_mat))
    }
    return(object$.handle$score_eap(x_mat))
  }
  stop(
    sprintf("`predict()` is not supported for objects of class `%s`.", class(object)[1L]),
    call. = FALSE
  )
}

# ============================================================================
# Phase 2: GMM score_samples, PLS transform / transform_y, PCA Variants,
# Copulas, Extreme Value Theory, Henze-Zirkler & High-Dim Covariance
# ============================================================================

#' Per-Observation GMM Log-Likelihood Scores
#'
#' Evaluates the marginal log-density at each row of `newdata` under a fitted
#' Gaussian Mixture Model (`so-multivar`).
#'
#' @param object An `"so_gmm"` object returned by `so_gmm()`.
#' @param newdata Numeric matrix (`m x p`).
#' @returns Numeric vector of length `m` giving per-observation log-likelihoods.
#' @export
so_gmm_score_samples <- function(object, newdata) {
  if (!inherits(object, "so_gmm")) {
    stop("`object` must be an object of class `so_gmm`.", call. = FALSE)
  }
  object$.handle$score_samples(ensure_real_matrix(newdata, "newdata"))
}

#' Project Predictors onto Fitted PLS Latent Scores
#'
#' @param object An `"so_pls"` object returned by `so_pls()`.
#' @param newdata Numeric predictor matrix (`m x p`).
#' @returns Numeric matrix (`m x n_components`) of X latent scores.
#' @export
so_pls_transform <- function(object, newdata) {
  if (!inherits(object, "so_pls")) {
    stop("`object` must be an object of class `so_pls`.", call. = FALSE)
  }
  object$.handle$transform(ensure_real_matrix(newdata, "newdata"))
}

#' Project Responses onto Fitted PLS Y Latent Scores
#'
#' @param object An `"so_pls"` object returned by `so_pls()`.
#' @param y_new Numeric response vector or matrix (`m x q`).
#' @returns Numeric matrix (`m x n_components`) of Y latent scores.
#' @export
so_pls_transform_y <- function(object, y_new) {
  if (!inherits(object, "so_pls")) {
    stop("`object` must be an object of class `so_pls`.", call. = FALSE)
  }
  y_mat <- if (is.matrix(y_new)) {
    ensure_real_matrix(y_new, "y_new")
  } else {
    matrix(ensure_real_vec(y_new, "y_new"), ncol = 1L)
  }
  object$.handle$transform_y(y_mat)
}

#' Randomized Principal Component Analysis (Halko-Martinsson-Tropp)
#'
#' Fits fast randomized SVD-based PCA with power iterations (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_components Positive integer number of components.
#' @param n_oversamples Oversampling count (default `10L`).
#' @param n_power_iter Subspace power iterations (default `4L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_randomized_pca", "so_multivar")`.
#' @export
so_randomized_pca <- function(
  x,
  n_components,
  n_oversamples = 10L,
  n_power_iter = 4L,
  seed = 42L
) {
  handle <- RandomizedPcaHandle$fit(
    ensure_real_matrix(x, "x"),
    as.integer(n_components)[1L],
    as.integer(n_oversamples)[1L],
    as.integer(n_power_iter)[1L],
    as.integer(seed)[1L]
  )
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "randomized_pca",
        inverse_transform = function(scores) handle$inverse_transform(ensure_real_matrix(scores, "scores"))
      ),
      d
    ),
    class = c("so_randomized_pca", "so_multivar")
  )
}

#' Probabilistic Principal Component Analysis (Tipping & Bishop 1999)
#'
#' Fits closed-form MLE Probabilistic PCA with marginal log-likelihood, AIC,
#' BIC, and implied covariance (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_components Positive integer latent dimension `q < p`.
#' @returns An S3 object of class `c("so_probabilistic_pca", "so_multivar")`.
#' @export
so_probabilistic_pca <- function(x, n_components) {
  handle <- ProbabilisticPcaHandle$fit(
    ensure_real_matrix(x, "x"),
    as.integer(n_components)[1L]
  )
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "probabilistic_pca",
        covariance = function() handle$covariance()
      ),
      d
    ),
    class = c("so_probabilistic_pca", "so_multivar")
  )
}

#' Sparse Principal Component Analysis (Zou-Hastie-Tibshirani 2006)
#'
#' Fits L1-penalized Sparse PCA with QR-decorrelated adjusted explained
#' variance (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_components Positive integer number of sparse components.
#' @param alpha Non-negative L1 sparsity penalty (default `1.0`).
#' @param max_iter Maximum alternating iterations (default `200L`).
#' @param tol Optional convergence tolerance.
#' @returns An S3 object of class `c("so_sparse_pca", "so_multivar")`.
#' @export
so_sparse_pca <- function(x, n_components, alpha = 1.0, max_iter = 200L, tol = NULL) {
  handle <- SparsePcaHandle$fit(
    ensure_real_matrix(x, "x"),
    as.integer(n_components)[1L],
    as.double(alpha)[1L],
    as.integer(max_iter)[1L],
    if (is.null(tol)) NULL else as.double(tol)[1L]
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "sparse_pca"), d),
    class = c("so_sparse_pca", "so_multivar")
  )
}

#' Rank-Based Copula Pseudo-Observations
#'
#' Transforms each column of `x` to `(rank_i) / (n + 1)` in `(0, 1)`
#' (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x d`).
#' @returns Numeric matrix (`n x d`) of pseudo-observations in `(0, 1)`.
#' @export
so_pseudo_observations <- function(x) {
  rs_multivar_pseudo_observations(ensure_real_matrix(x, "x"))
}

wrap_bivariate_copula <- function(handle, call) {
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = call,
        kind = "bivariate_copula",
        log_pdf = function(u, v) handle$log_pdf(ensure_real_vec(u, "u"), ensure_real_vec(v, "v")),
        pdf = function(u, v) handle$pdf(ensure_real_vec(u, "u"), ensure_real_vec(v, "v")),
        cdf = function(u, v) handle$cdf(ensure_real_vec(u, "u"), ensure_real_vec(v, "v")),
        h_func = function(u, v) handle$h_func(ensure_real_vec(u, "u"), ensure_real_vec(v, "v")),
        h_inv = function(p, v) handle$h_inv(ensure_real_vec(p, "p"), ensure_real_vec(v, "v")),
        total_log_likelihood = function(u, v) {
          handle$total_log_likelihood(ensure_real_vec(u, "u"), ensure_real_vec(v, "v"))
        },
        sample = function(n, seed = 42L) handle$sample(as.integer(n)[1L], as.integer(seed)[1L])
      ),
      d
    ),
    class = c("so_bivariate_copula", "so_copula", "so_multivar")
  )
}

#' Construct a Bivariate Parametric Copula
#'
#' Builds an Independence, Gaussian, Student-t, Clayton, Gumbel, Frank, or Joe
#' bivariate copula supporting `pdf`, `log_pdf`, `cdf`, conditional `h_func`,
#' inverse conditional `h_inv`, `total_log_likelihood`, and `sample`
#' (`so-multivar`).
#'
#' @param family Copula family: `"independence"`, `"gaussian"`, `"student_t"`,
#'   `"clayton"`, `"gumbel"`, `"frank"`, or `"joe"`.
#' @param theta Optional dependence parameter for Archimedean families.
#' @param rho Optional linear correlation parameter in `(-1, 1)` for Gaussian
#'   and Student-t families.
#' @param df Optional degrees of freedom `> 0` for Student-t family.
#' @returns An S3 object of class `c("so_bivariate_copula", "so_copula", "so_multivar")`.
#' @export
so_bivariate_copula <- function(
  family = c("gaussian", "student_t", "clayton", "gumbel", "frank", "joe", "independence"),
  theta = NULL,
  rho = NULL,
  df = NULL
) {
  family <- match.arg(family)
  handle <- BivariateCopulaHandle$new_copula(
    family,
    if (is.null(theta)) NULL else as.double(theta)[1L],
    if (is.null(rho)) NULL else as.double(rho)[1L],
    if (is.null(df)) NULL else as.double(df)[1L]
  )
  wrap_bivariate_copula(handle, match.call())
}

#' Fit a Bivariate Parametric Copula via MLE or Kendall's Tau Inversion
#'
#' @param u Numeric vector of first pseudo-observations in `(0, 1)`.
#' @param v Numeric vector of second pseudo-observations in `(0, 1)`.
#' @param family Copula family: `"gaussian"`, `"student_t"`, `"clayton"`,
#'   `"gumbel"`, `"frank"`, `"joe"`, or `"independence"`.
#' @param method Fitting method: `"mle"` (default) or `"itau"`.
#' @returns An S3 object of class `c("so_bivariate_copula", "so_copula", "so_multivar")`.
#' @export
so_fit_bivariate_copula <- function(
  u,
  v,
  family = c("gaussian", "student_t", "clayton", "gumbel", "frank", "joe", "independence"),
  method = c("mle", "itau")
) {
  family <- match.arg(family)
  method <- match.arg(method)
  handle <- BivariateCopulaHandle$fit(
    ensure_real_vec(u, "u"),
    ensure_real_vec(v, "v"),
    family,
    method
  )
  wrap_bivariate_copula(handle, match.call())
}

#' Multivariate Gaussian Copula
#'
#' Fits a `d`-dimensional Gaussian copula from pseudo-observations `u`, or
#' constructs one from a correlation matrix `corr` (`so-multivar`).
#'
#' @param u Optional `n x d` matrix of pseudo-observations in `(0, 1)` to fit.
#' @param corr Optional `d x d` SPD correlation matrix (used when `u = NULL`).
#' @returns An S3 object of class `c("so_gaussian_copula", "so_copula", "so_multivar")`
#'   with methods `$log_pdf(u)`, `$total_log_likelihood(u)`, and
#'   `$sample(n, seed = 42L)`.
#' @export
so_gaussian_copula <- function(u = NULL, corr = NULL) {
  handle <- if (!is.null(u)) {
    GaussianCopulaHandle$fit(ensure_real_matrix(u, "u"))
  } else if (!is.null(corr)) {
    GaussianCopulaHandle$new_copula(ensure_real_matrix(corr, "corr"))
  } else {
    stop("Provide either `u` (to fit) or `corr` (to construct).", call. = FALSE)
  }
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "gaussian_copula",
        log_pdf = function(u_eval) {
          arg <- if (is.matrix(u_eval)) ensure_real_matrix(u_eval, "u") else ensure_real_vec(u_eval, "u")
          handle$log_pdf(arg)
        },
        total_log_likelihood = function(u_eval) handle$total_log_likelihood(ensure_real_matrix(u_eval, "u")),
        sample = function(n, seed = 42L) handle$sample(as.integer(n)[1L], as.integer(seed)[1L])
      ),
      d
    ),
    class = c("so_gaussian_copula", "so_copula", "so_multivar")
  )
}

#' Multivariate Student-t Copula
#'
#' Fits a `d`-dimensional Student-t copula from pseudo-observations `u`, or
#' constructs one from `(corr, df)` (`so-multivar`).
#'
#' @param u Optional `n x d` matrix of pseudo-observations in `(0, 1)` to fit.
#' @param corr Optional `d x d` SPD correlation matrix (used when `u = NULL`).
#' @param df Optional degrees of freedom `> 0` (required when `u = NULL`).
#' @returns An S3 object of class `c("so_student_t_copula", "so_copula", "so_multivar")`
#'   with methods `$log_pdf(u)`, `$total_log_likelihood(u)`, and
#'   `$sample(n, seed = 42L)`.
#' @export
so_student_t_copula <- function(u = NULL, corr = NULL, df = NULL) {
  handle <- if (!is.null(u)) {
    StudentTCopulaHandle$fit(ensure_real_matrix(u, "u"))
  } else if (!is.null(corr) && !is.null(df)) {
    StudentTCopulaHandle$new_copula(ensure_real_matrix(corr, "corr"), as.double(df)[1L])
  } else {
    stop("Provide either `u` (to fit) or both `corr` and `df` (to construct).", call. = FALSE)
  }
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "student_t_copula",
        log_pdf = function(u_eval) {
          arg <- if (is.matrix(u_eval)) ensure_real_matrix(u_eval, "u") else ensure_real_vec(u_eval, "u")
          handle$log_pdf(arg)
        },
        total_log_likelihood = function(u_eval) handle$total_log_likelihood(ensure_real_matrix(u_eval, "u")),
        sample = function(n, seed = 42L) handle$sample(as.integer(n)[1L], as.integer(seed)[1L])
      ),
      d
    ),
    class = c("so_student_t_copula", "so_copula", "so_multivar")
  )
}

#' Vine Copula (R-Vine / C-Vine / D-Vine) via Dissmann Sequential Selection
#'
#' Fits an R-Vine, C-Vine, or D-Vine pair-copula decomposition selecting pair
#' families by AIC or BIC (`so-multivar`).
#'
#' @param u Numeric `n x d` matrix of pseudo-observations in `(0, 1)`.
#' @param structure Vine structure: `"rvine"` (default), `"cvine"`, or `"dvine"`.
#' @param criterion Pair-copula selection criterion: `"aic"` (default) or `"bic"`.
#' @param families Optional character vector of candidate bivariate copula
#'   families (e.g., `c("gaussian", "clayton", "gumbel")`).
#' @returns An S3 object of class `c("so_vine_copula", "so_copula", "so_multivar")`
#'   with methods `$log_pdf(u)`, `$total_log_likelihood(u)`, and
#'   `$sample(n, seed = 42L)`.
#' @export
so_vine_copula <- function(
  u,
  structure = c("rvine", "cvine", "dvine"),
  criterion = c("aic", "bic"),
  families = NULL
) {
  structure <- match.arg(structure)
  criterion <- match.arg(criterion)
  fams <- if (is.null(families)) NULL else as.character(families)
  handle <- VineCopulaHandle$fit(ensure_real_matrix(u, "u"), structure, criterion, fams)
  d <- handle$details()
  storage.mode(d$matrix) <- "integer"
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "vine_copula",
        log_pdf = function(u_eval) {
          arg <- if (is.matrix(u_eval)) ensure_real_matrix(u_eval, "u") else ensure_real_vec(u_eval, "u")
          handle$log_pdf(arg)
        },
        total_log_likelihood = function(u_eval) handle$total_log_likelihood(ensure_real_matrix(u_eval, "u")),
        sample = function(n, seed = 42L) handle$sample(as.integer(n)[1L], as.integer(seed)[1L])
      ),
      d
    ),
    class = c("so_vine_copula", "so_copula", "so_multivar")
  )
}

#' Generalized Extreme Value (GEV) Block-Maxima Fit
#'
#' Fits a GEV distribution to block maxima via MLE or Probability-Weighted
#' Moments (PWM) with delta-method and profile-likelihood return levels
#' (`so-multivar`).
#'
#' @param block_maxima Numeric vector of block maxima (length `>= 3`).
#' @param method Estimation method: `"mle"` (default) or `"pwm"`.
#' @returns An S3 object of class `c("so_gev", "so_multivar")` with methods
#'   `$return_level(return_period, level = 0.95)` and
#'   `$profile_return_level_ci(block_maxima, return_period, level = 0.95)`.
#' @export
so_gev_fit <- function(block_maxima, method = c("mle", "pwm", "mom")) {
  method <- match.arg(method)
  handle <- GevFitHandle$fit(ensure_real_vec(block_maxima, "block_maxima"), method)
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "gev",
        return_level = function(return_period, level = 0.95) {
          handle$return_level(as.double(return_period)[1L], as.double(level)[1L])
        },
        profile_return_level_ci = function(block_maxima_arg, return_period, level = 0.95) {
          handle$profile_return_level_ci(
            ensure_real_vec(block_maxima_arg, "block_maxima"),
            as.double(return_period)[1L],
            as.double(level)[1L]
          )
        }
      ),
      d
    ),
    class = c("so_gev", "so_multivar")
  )
}

#' Generalized Pareto Distribution (GPD) Peaks-Over-Threshold Fit
#'
#' Fits a GPD model to strict exceedances above `threshold` via MLE, PWM, or
#' Method of Moments (`so-multivar`).
#'
#' @param data Numeric observation vector.
#' @param threshold Numeric threshold `u`.
#' @param method Estimation method: `"mle"` (default), `"pwm"`, or `"mom"`.
#' @returns An S3 object of class `c("so_gpd", "so_multivar")` with method
#'   `$return_level(m_periods, level = 0.95)`.
#' @export
so_gpd_fit <- function(data, threshold, method = c("mle", "pwm", "mom")) {
  method <- match.arg(method)
  handle <- GpdFitHandle$fit(
    ensure_real_vec(data, "data"),
    as.double(threshold)[1L],
    method
  )
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "gpd",
        return_level = function(m_periods, level = 0.95) {
          handle$return_level(as.double(m_periods)[1L], as.double(level)[1L])
        }
      ),
      d
    ),
    class = c("so_gpd", "so_multivar")
  )
}

#' Mean Residual Life (MRL) Threshold Diagnostic
#'
#' Computes sample mean excess and confidence bounds across candidate
#' thresholds for GPD threshold selection (`so-multivar`).
#'
#' @param data Numeric observation vector.
#' @param thresholds Numeric vector of candidate thresholds.
#' @param level Confidence level (default `0.95`).
#' @returns A `data.frame` with columns `threshold`, `n_exceed`, `mean_excess`,
#'   `std_error`, `ci_lower`, and `ci_upper`.
#' @export
so_mean_residual_life <- function(data, thresholds, level = 0.95) {
  raw <- rs_multivar_mean_residual_life(
    ensure_real_vec(data, "data"),
    ensure_real_vec(thresholds, "thresholds"),
    as.double(level)[1L]
  )
  as.data.frame(raw, stringsAsFactors = FALSE)
}

#' Hill Tail-Index Estimator
#'
#' Estimates the heavy-tail extreme value index `gamma` and Pareto exponent
#' `1 / gamma` from the `k` largest order statistics (`so-multivar`).
#'
#' @param data Numeric positive tail data vector.
#' @param k Positive integer number of upper order statistics.
#' @returns A named list with `k`, `gamma`, `tail_alpha`, `std_error`,
#'   `ci_lower`, and `ci_upper`.
#' @export
so_hill_estimator <- function(data, k) {
  rs_multivar_hill_estimator(ensure_real_vec(data, "data"), as.integer(k)[1L])
}

#' Pickands Extreme Value Index Estimator
#'
#' Estimates the general extreme value index `gamma` across Frechet, Gumbel,
#' and Weibull domains from upper order statistics (`so-multivar`).
#'
#' @param data Numeric observation vector.
#' @param k Positive integer order-statistic parameter (`4 * k <= n`).
#' @returns A named list with `k`, `gamma`, `tail_alpha`, `std_error`,
#'   `ci_lower`, and `ci_upper`.
#' @export
so_pickands_estimator <- function(data, k) {
  rs_multivar_pickands_estimator(ensure_real_vec(data, "data"), as.integer(k)[1L])
}

#' Henze-Zirkler Multivariate Normality Test
#'
#' Tests multivariate normality using the affine-invariant Henze-Zirkler
#' characteristic-function statistic (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @returns A named list with `statistic`, `beta`, `p_value`, `lognorm_mu`,
#'   and `lognorm_sigma`.
#' @export
so_henze_zirkler_test <- function(x) {
  rs_multivar_henze_zirkler_test(ensure_real_matrix(x, "x"))
}

#' Exponentially Weighted Moving Average (EWMA) Covariance
#'
#' Computes causal exponentially weighted covariance with optional diagonal
#' shrinkage (`so-multivar`).
#'
#' @param x Numeric matrix (`T x p`).
#' @param half_life Positive decay half-life.
#' @param diag_shrinkage Shrinkage toward diagonal in `[0, 1]` (default `0.0`).
#' @returns Numeric `p x p` covariance matrix.
#' @export
so_ewma_cov <- function(x, half_life, diag_shrinkage = 0.0) {
  rs_multivar_ewma_cov(
    ensure_real_matrix(x, "x"),
    as.double(half_life)[1L],
    as.double(diag_shrinkage)[1L]
  )
}

#' Oracle Approximating Shrinkage (OAS) Covariance Estimator
#'
#' Computes Chen-Wiesel-Eldar-Hero (2010) analytical OAS shrinkage covariance
#' (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @returns A named list with `covariance`, `shrinkage`, and `target_scale`.
#' @export
so_oas_cov <- function(x) {
  rs_multivar_oas_cov(ensure_real_matrix(x, "x"))
}

#' Low-Rank Plus Diagonal Ledoit-Wolf Covariance Factor
#'
#' Computes compact `O(T * N)` low-rank factor `B` and `diag_shift` such that
#' `Sigma = t(B) %*% B + diag_shift * I` without materializing an `N x N`
#' matrix (`so-multivar`).
#'
#' @param x Numeric data matrix (`T x N`).
#' @param ddof Optional non-negative integer degrees-of-freedom adjustment.
#' @returns A named list with `factor`, `diag_shift`, `shrinkage`, and
#'   `target_scale`.
#' @export
so_ledoit_wolf_low_rank <- function(x, ddof = NULL) {
  rs_multivar_ledoit_wolf_low_rank(
    ensure_real_matrix(x, "x"),
    as_opt_int(ddof, "ddof")
  )
}

#' Pairwise-Complete NaN-Aware Ledoit-Wolf Shrinkage Covariance
#'
#' Estimates PSD-floored Ledoit-Wolf shrinkage covariance in the presence of
#' missing (`NA`/`NaN`) entries (`so-multivar`).
#'
#' @param x Numeric matrix (`T x N`, may contain `NA` / `NaN`, rejects `Inf`).
#' @param min_periods Minimum jointly observed pairs per entry (default `2L`).
#' @param ddof Optional non-negative integer degrees-of-freedom adjustment
#'   (`0L` or `1L`).
#' @param low_overlap Optional off-diagonal policy when overlap `< min_periods`:
#'   `"error"` or `"zero_off_diag"`.
#' @returns A named list with `covariance`, `shrinkage`, and `target_scale`.
#' @export
so_ledoit_wolf_pairwise_nan <- function(
  x,
  min_periods = 2L,
  ddof = NULL,
  low_overlap = NULL
) {
  lo <- if (is.null(low_overlap)) {
    NULL
  } else {
    match.arg(low_overlap, c("error", "zero_off_diag"))
  }
  rs_multivar_ledoit_wolf_pairwise_nan(
    ensure_real_matrix(x, "x"),
    as.integer(min_periods)[1L],
    as_opt_int(ddof, "ddof"),
    lo
  )
}

#' Compact Low-Rank Sample Covariance Factor
#'
#' Returns the `T x N` centered scaled factor `B` satisfying
#' `t(B) %*% B = cov(x)` without materializing `N x N` (`so-multivar`).
#'
#' @param x Numeric data matrix (`T x N`).
#' @param ddof Non-negative integer degrees-of-freedom adjustment (default `1L`).
#' @returns Numeric `T x N` matrix `B`.
#' @export
so_sample_cov_low_rank <- function(x, ddof = 1L) {
  rs_multivar_sample_cov_low_rank(
    ensure_real_matrix(x, "x"),
    as.integer(ddof)[1L]
  )
}

# ============================================================================
# 0.9.0 Additions: SEM WLSMV/FIML, Polychoric/Polyserial/Tetrachoric,
# MIRT & DIF, LCA/LPA & BLRT, CoDA (14 fns), CA/MCA, and MDS
# ============================================================================

sem_params_df <- function(raw_sem) {
  data.frame(
    lhs = raw_sem$lhs,
    op = raw_sem$op,
    rhs = raw_sem$rhs,
    estimate = raw_sem$estimate,
    std.error = raw_sem$std_error,
    z.value = raw_sem$z_value,
    p.value = raw_sem$p_value,
    std.all = raw_sem$std_all,
    stringsAsFactors = FALSE
  )
}

prepare_sem_matrix <- function(data) {
  mat <- if (is.matrix(data)) {
    ensure_real_matrix(data, "data")
  } else {
    ensure_real_matrix(as.matrix(as.data.frame(as_so_table(data))), "data")
  }
  cnames <- colnames(mat)
  if (is.null(cnames) || anyNA(cnames)) {
    stop("`data` must have non-missing column names matching `syntax`.", call. = FALSE)
  }
  list(mat = mat, cnames = cnames)
}

#' Ordinal Structural Equation Modeling via WLSMV (`so-multivar`)
#'
#' Fits an ordinal Structural Equation Model using polychoric/tetrachoric
#' correlations, Delta parameterization, robust sandwich standard errors, and
#' the Asparouhov-Muthen (2010) mean-and-variance-adjusted scaled-shifted
#' chi-square statistic (`so-multivar`).
#'
#' @param syntax Character string containing lavaan-style SEM equations
#'   (`=~`, `~`, `~~`).
#' @param data A `data.frame` or named numeric/integer `matrix` of ordinal
#'   indicators matching `syntax`.
#' @param std_lv Logical; standardize exogenous latent variances to `1.0`?
#'   Default `FALSE`.
#' @param max_iter Maximum L-BFGS-B iterations (default `1000L`).
#' @param tol Gradient convergence tolerance (default `1e-9`).
#' @returns An S3 object of class `c("so_sem_wlsmv", "so_sem", "so_multivar")`.
#' @export
so_sem_wlsmv <- function(syntax, data, std_lv = FALSE, max_iter = 1000L, tol = 1e-9) {
  prep <- prepare_sem_matrix(data)
  raw <- rs_multivar_sem_wlsmv(
    ensure_scalar_chr(syntax, "syntax"),
    prep$mat,
    prep$cnames,
    ensure_scalar_bool(std_lv, "std_lv"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol")
  )
  sf <- raw$sem_fit
  params <- sem_params_df(sf)
  structure(
    list(
      call = match.call(),
      kind = "sem_wlsmv",
      estimator = "wlsmv",
      se = "robust",
      params = params,
      chisq = sf$chisq,
      df = sf$df,
      cfi = sf$cfi,
      tli = sf$tli,
      rmsea = sf$rmsea,
      srmr = sf$srmr,
      aic = sf$aic,
      bic = sf$bic,
      sb_scaling_factor = sf$sb_scaling_factor,
      sb_chi2 = sf$sb_chi2,
      sb_p_value = sf$sb_p_value,
      converged = sf$converged,
      thresholds = raw$thresholds,
      polychoric_corr = raw$polychoric_corr,
      gamma_corr = raw$gamma_corr,
      naive_chi2 = raw$naive_chi2,
      shift_scale_a = raw$shift_scale_a,
      shift_b = raw$shift_b,
      wlsmv_chi2 = raw$wlsmv_chi2,
      wlsmv_p_value = raw$wlsmv_p_value,
      mv_df = raw$mv_df,
      mv_chi2 = raw$mv_chi2
    ),
    class = c("so_sem_wlsmv", "so_sem", "so_multivar")
  )
}

#' Missing-Data Structural Equation Modeling via FIML (`so-multivar`)
#'
#' Fits a Structural Equation Model under MAR missingness (`NA`/`NaN`) via
#' pattern-sufficient Full Information Maximum Likelihood with observed Hessian
#' standard errors and SQUAREM saturated `H1` baseline (`so-multivar`).
#'
#' @param syntax Character string containing lavaan-style SEM equations
#'   (`=~`, `~`, `~~`).
#' @param data A `data.frame` or named numeric `matrix` (may contain `NA`/`NaN`,
#'   rejects `Inf` and all-missing rows).
#' @param std_lv Logical; standardize exogenous latent variances to `1.0`?
#'   Default `FALSE`.
#' @param max_iter Maximum L-BFGS-B iterations (default `1000L`).
#' @param tol Gradient convergence tolerance (default `1e-9`).
#' @returns An S3 object of class `c("so_sem_fiml", "so_sem", "so_multivar")`.
#' @export
so_sem_fiml <- function(syntax, data, std_lv = FALSE, max_iter = 1000L, tol = 1e-9) {
  prep <- prepare_sem_matrix(data)
  raw <- rs_multivar_sem_fiml(
    ensure_scalar_chr(syntax, "syntax"),
    prep$mat,
    prep$cnames,
    ensure_scalar_bool(std_lv, "std_lv"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol")
  )
  sf <- raw$sem_fit
  params <- sem_params_df(sf)
  structure(
    list(
      call = match.call(),
      kind = "sem_fiml",
      estimator = "ml",
      se = "observed",
      params = params,
      chisq = sf$chisq,
      df = sf$df,
      cfi = sf$cfi,
      tli = sf$tli,
      rmsea = sf$rmsea,
      srmr = sf$srmr,
      aic = sf$aic,
      bic = sf$bic,
      sb_scaling_factor = sf$sb_scaling_factor,
      sb_chi2 = sf$sb_chi2,
      sb_p_value = sf$sb_p_value,
      converged = sf$converged,
      intercepts = raw$intercepts,
      intercept_std_errors = raw$intercept_std_errors,
      implied_means = raw$implied_means,
      h1_means = raw$h1_means,
      h1_cov = raw$h1_cov,
      h1_log_likelihood = raw$h1_log_likelihood,
      baseline_log_likelihood = raw$baseline_log_likelihood,
      n_patterns = raw$n_patterns
    ),
    class = c("so_sem_fiml", "so_sem", "so_multivar")
  )
}

#' Standard Bivariate Normal CDF via StatOxide
#'
#' Evaluates the standard bivariate normal cumulative distribution function
#' `P(X <= h, Y <= k)` with correlation `rho` to `< 1e-14` accuracy using
#' Owen's T function and Genz's trigonometric quadrature (`so-multivar`).
#'
#' @param h Numeric scalar or vector of upper limits for `X`.
#' @param k Numeric scalar or vector of upper limits for `Y`.
#' @param rho Numeric scalar or vector of correlations in `[-1, 1]`.
#' @returns Numeric vector of bivariate normal probabilities.
#' @export
so_bivariate_normal_cdf <- function(h, k, rho) {
  rs_multivar_bivariate_normal_cdf(
    ensure_real_vec(h, "h"),
    ensure_real_vec(k, "k"),
    ensure_real_vec(rho, "rho")
  )
}

#' Two-Step Polychoric Correlation via StatOxide
#'
#' Estimates the two-step Olsson (1979) polychoric correlation between two
#' ordinal variables with exact casewise-influence standard error (`so-multivar`).
#'
#' @param x Ordinal vector (integer, factor, or integer-valued numeric).
#' @param y Ordinal vector of the same length as `x`.
#' @param zero_add Optional non-negative continuity correction added strictly
#'   to zero cells of `2 x 2` tables (e.g. `0.5`).
#' @returns An S3 object of class `c("so_polychoric", "so_multivar")`.
#' @export
so_polychoric_corr <- function(x, y, zero_add = NULL) {
  xv <- if (is.factor(x)) as.integer(x) else x
  yv <- if (is.factor(y)) as.integer(y) else y
  raw <- rs_multivar_polychoric_corr(xv, yv, as_opt_real(zero_add, "zero_add"))
  structure(
    c(list(call = match.call(), kind = "polychoric"), raw),
    class = c("so_polychoric", "so_multivar")
  )
}

#' Tetrachoric Correlation via StatOxide
#'
#' Estimates the tetrachoric correlation between two binary variables
#' (`so-multivar`).
#'
#' @param x Binary vector (logical or `0`/`1` integer/numeric).
#' @param y Binary vector of the same length as `x`.
#' @param zero_add Optional non-negative continuity correction for zero cells.
#' @returns An S3 object of class `c("so_polychoric", "so_multivar")`.
#' @export
so_tetrachoric_corr <- function(x, y, zero_add = NULL) {
  raw <- rs_multivar_tetrachoric_corr(x, y, as_opt_real(zero_add, "zero_add"))
  structure(
    c(list(call = match.call(), kind = "tetrachoric"), raw),
    class = c("so_polychoric", "so_multivar")
  )
}

#' Two-Step Polyserial Correlation via StatOxide
#'
#' Estimates the two-step Olsson (1982) polyserial correlation between a
#' continuous variable `x_cont` and an ordinal variable `y_ord` (`so-multivar`).
#'
#' @param x_cont Numeric vector of continuous observations.
#' @param y_ord Ordinal vector (integer, factor, or integer-valued numeric).
#' @returns An S3 object of class `c("so_polyserial", "so_multivar")`.
#' @export
so_polyserial_corr <- function(x_cont, y_ord) {
  yv <- if (is.factor(y_ord)) as.integer(y_ord) else y_ord
  raw <- rs_multivar_polyserial_corr(ensure_real_vec(x_cont, "x_cont"), yv)
  structure(
    c(list(call = match.call(), kind = "polyserial"), raw),
    class = c("so_polyserial", "so_multivar")
  )
}

#' Polychoric Correlation Matrix & Asymptotic Covariance via StatOxide
#'
#' Computes the pairwise polychoric correlation matrix, per-variable thresholds,
#' and exact Olsson / Muthen-Satorra joint asymptotic covariance matrix `gamma`
#' (`so-multivar`).
#'
#' @param data An integer-valued ordinal numeric `matrix` (`n x p`),
#'   `data.frame`, or list of equal-length ordinal column vectors.
#' @param zero_add Optional non-negative continuity correction applied strictly
#'   to `2 x 2` tables with a zero cell.
#' @returns An S3 object of class `c("so_polychoric_matrix", "so_multivar")`.
#' @export
so_polychoric_matrix <- function(data, zero_add = NULL) {
  za <- as_opt_real(zero_add, "zero_add")
  raw <- if (is.matrix(data)) {
    rs_multivar_polychoric_matrix(ensure_real_matrix(data, "data"), za)
  } else if (is.list(data)) {
    cols <- lapply(data, function(col) if (is.factor(col)) as.integer(col) else col)
    rs_multivar_polychoric_matrix_list(cols, za)
  } else {
    stop("`data` must be a numeric/integer matrix, data.frame, or list of ordinal vectors.", call. = FALSE)
  }
  structure(
    c(list(call = match.call(), kind = "polychoric_matrix"), raw),
    class = c("so_polychoric_matrix", "so_multivar")
  )
}

#' Multidimensional Item Response Theory (MIRT) via StatOxide
#'
#' Fits dichotomous (`"1pl"`, `"2pl"`, `"3pl"`, `"4pl"`) and polytomous
#' (`"grm"`, `"gpcm"`) multidimensional IRT models via Bock-Aitkin
#' Gauss-Hermite EM or Cai (2010) MHRM (`so-multivar`).
#'
#' @param responses Numeric/integer response matrix (`n x J`) with `0..K_j-1`
#'   codes (`NA`/`NaN` allowed for missing item responses).
#' @param n_factors Positive integer number of latent factors `D` (default `1L`).
#' @param item_types Optional character scalar or length-`J` vector of item
#'   model types (`"1pl"`, `"2pl"`, `"3pl"`, `"4pl"`, `"grm"`, `"gpcm"`).
#' @param algorithm Estimation algorithm: `"em"` (default) or `"mhrm"`.
#' @param n_quad Optional positive integer quadrature points per dimension.
#' @param factor_mask Optional `J x D` logical (or `0`/`1`) confirmatory loading
#'   mask (`NULL` for exploratory echelon identification).
#' @param estimate_factor_cov Logical; estimate free off-diagonal factor
#'   correlations in confirmatory `D >= 2` models? Default `FALSE`.
#' @param rasch_fixed_slope Logical; fix Rasch slope to `1.0` (`TRUE`, default)
#'   vs. estimate a shared 1PL slope (`FALSE`)?
#' @param guessing_prior Optional length-2 numeric vector `c(mean, sd)` for
#'   normal prior on logit guessing parameter in 3PL/4PL items, or `NULL`.
#' @param max_iter Maximum EM iterations (default `300L`).
#' @param tol Convergence tolerance (default `1e-5`).
#' @param mhrm_burnin MHRM burn-in steps (default `80L`).
#' @param mhrm_iter MHRM stochastic-approximation steps (default `200L`).
#' @param mhrm_avg MHRM Polyak-Ruppert averaging window (default `80L`).
#' @param mhrm_step_power MHRM gain decay exponent in `(0.5, 1]` (default `0.75`).
#' @param seed Deterministic RNG seed for MHRM (default `42L`).
#' @returns An S3 object of class `c("so_mirt", "so_multivar")` with methods
#'   `$item_probs(item_idx, theta)`, `$item_information(item_idx, theta)`,
#'   `$test_information(theta)`, `$score_eap(responses)`, `$score_map(responses)`,
#'   `$score_mle(responses)`, `$item_fit_s_chi2(responses)`, and
#'   `$m2_fit(responses)`. Note that `item_idx` is 1-based.
#' @export
so_mirt <- function(
  responses,
  n_factors = 1L,
  item_types = NULL,
  algorithm = c("em", "mhrm"),
  n_quad = NULL,
  factor_mask = NULL,
  estimate_factor_cov = FALSE,
  rasch_fixed_slope = TRUE,
  guessing_prior = c(-1.3862943611198906, 1.0),
  max_iter = 300L,
  tol = 1e-5,
  mhrm_burnin = 80L,
  mhrm_iter = 200L,
  mhrm_avg = 80L,
  mhrm_step_power = 0.75,
  seed = 42L
) {
  algorithm <- match.arg(algorithm)
  gp <- if (is.null(guessing_prior)) NULL else ensure_real_vec(guessing_prior, "guessing_prior")
  handle <- MirtHandle$fit(
    ensure_real_matrix(responses, "responses"),
    ensure_scalar_int(n_factors, "n_factors"),
    algorithm,
    ensure_scalar_bool(estimate_factor_cov, "estimate_factor_cov"),
    ensure_scalar_bool(rasch_fixed_slope, "rasch_fixed_slope"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(mhrm_burnin, "mhrm_burnin"),
    ensure_scalar_int(mhrm_iter, "mhrm_iter"),
    ensure_scalar_int(mhrm_avg, "mhrm_avg"),
    ensure_scalar_real(mhrm_step_power, "mhrm_step_power"),
    ensure_scalar_int(seed, "seed"),
    as_opt_chr_vec(item_types, "item_types"),
    as_opt_int(n_quad, "n_quad"),
    factor_mask,
    gp
  )
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "mirt",
        item_probs = function(item_idx, theta) {
          handle$item_probs(ensure_scalar_int(item_idx, "item_idx"), ensure_real_vec(theta, "theta"))
        },
        item_information = function(item_idx, theta) {
          handle$item_information(ensure_scalar_int(item_idx, "item_idx"), ensure_real_vec(theta, "theta"))
        },
        test_information = function(theta) {
          handle$test_information(ensure_real_vec(theta, "theta"))
        },
        score_eap = function(resp) handle$score_eap(ensure_real_matrix(resp, "responses")),
        score_map = function(resp) handle$score_map(ensure_real_matrix(resp, "responses")),
        score_mle = function(resp) handle$score_mle(ensure_real_matrix(resp, "responses")),
        item_fit_s_chi2 = function(resp) {
          as.data.frame(
            handle$item_fit_s_chi2(ensure_real_matrix(resp, "responses")),
            stringsAsFactors = FALSE
          )
        },
        m2_fit = function(resp) handle$m2_fit(ensure_real_matrix(resp, "responses"))
      ),
      d
    ),
    class = c("so_mirt", "so_multivar")
  )
}

#' Mantel-Haenszel Differential Item Functioning (DIF) Test via StatOxide
#'
#' Tests binary items for uniform DIF stratified by total test score with ETS
#' delta effect sizes (`"A"`, `"B"`, `"C"`) (`so-multivar`).
#'
#' @param responses Binary (`0`/`1`) response matrix (`n x J`).
#' @param focal_mask Logical (or `0`/`1`) vector of length `n` marking focal
#'   group examinees (`TRUE` = focal, `FALSE` = reference).
#' @param yates_correction Logical; apply Yates `0.5` continuity correction?
#'   Default `TRUE`.
#' @returns An S3 object of class `c("so_dif", "so_multivar")` containing
#'   `rows` (`data.frame` with 1-based `item_index`) and vector fields.
#' @export
so_mantel_haenszel_dif <- function(responses, focal_mask, yates_correction = TRUE) {
  raw <- rs_multivar_mantel_haenszel_dif(
    ensure_real_matrix(responses, "responses"),
    focal_mask,
    ensure_scalar_bool(yates_correction, "yates_correction")
  )
  rows <- data.frame(
    item_index = raw$item_index,
    alpha_mh = raw$alpha_mh,
    delta_mh = raw$delta_mh,
    log_alpha_se = raw$log_alpha_se,
    chi2 = raw$chi2,
    p_value = raw$p_value,
    ets_flag = raw$ets_flag,
    stringsAsFactors = FALSE
  )
  structure(
    list(
      call = match.call(),
      kind = "dif",
      method = raw$method,
      dif_type = NULL,
      n_items = nrow(rows),
      item_indices = raw$item_index,
      statistics = raw$chi2,
      df = rep(1L, nrow(rows)),
      p_values = raw$p_value,
      p_values_adj = NULL,
      ets_flags = raw$ets_flag,
      alpha_mh = raw$alpha_mh,
      delta_mh = raw$delta_mh,
      log_alpha_se = raw$log_alpha_se,
      rows = rows
    ),
    class = c("so_dif", "so_multivar")
  )
}

#' Two-Group Likelihood-Ratio DIF Test via StatOxide
#'
#' Performs the Thissen et al. (1993) likelihood-ratio DIF test across all
#' items with Benjamini-Hochberg FDR-adjusted p-values (`so-multivar`).
#'
#' @param responses Numeric/integer response matrix (`n x J`, `NA`/`NaN` allowed).
#' @param focal_mask Logical (or `0`/`1`) vector of length `n` marking focal
#'   group examinees.
#' @param dif_type Hypothesis family: `"omnibus"` (default), `"uniform"`, or
#'   `"non_uniform"`.
#' @param n_factors Positive integer number of latent factors (default `1L`).
#' @param item_types Optional character scalar or length-`J` vector of item
#'   model types.
#' @param n_quad Optional positive integer quadrature points per dimension.
#' @param factor_mask Optional `J x D` logical confirmatory loading mask.
#' @param rasch_fixed_slope Logical; fix Rasch slope to `1.0`? Default `TRUE`.
#' @param guessing_prior Optional length-2 numeric vector `c(mean, sd)` or `NULL`.
#' @param max_iter Maximum EM iterations (default `300L`).
#' @param tol Convergence tolerance (default `1e-5`).
#' @returns An S3 object of class `c("so_dif", "so_multivar")` containing
#'   `rows` (`data.frame` with 1-based `item_index`, `g2`, `df`, `p_value`,
#'   `p_value_adj`) and vector fields.
#' @export
so_lr_dif <- function(
  responses,
  focal_mask,
  dif_type = c("omnibus", "uniform", "non_uniform"),
  n_factors = 1L,
  item_types = NULL,
  n_quad = NULL,
  factor_mask = NULL,
  rasch_fixed_slope = TRUE,
  guessing_prior = c(-1.3862943611198906, 1.0),
  max_iter = 300L,
  tol = 1e-5
) {
  dif_type <- match.arg(dif_type)
  gp <- if (is.null(guessing_prior)) NULL else ensure_real_vec(guessing_prior, "guessing_prior")
  raw <- rs_multivar_lr_dif(
    ensure_real_matrix(responses, "responses"),
    focal_mask,
    dif_type,
    ensure_scalar_int(n_factors, "n_factors"),
    ensure_scalar_bool(rasch_fixed_slope, "rasch_fixed_slope"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    as_opt_chr_vec(item_types, "item_types"),
    as_opt_int(n_quad, "n_quad"),
    factor_mask,
    gp
  )
  rows <- data.frame(
    item_index = raw$item_index,
    g2 = raw$g2,
    df = raw$df,
    p_value = raw$p_value,
    p_value_adj = raw$p_value_adj,
    stringsAsFactors = FALSE
  )
  structure(
    list(
      call = match.call(),
      kind = "dif",
      method = raw$method,
      dif_type = raw$dif_type,
      n_items = nrow(rows),
      item_indices = raw$item_index,
      statistics = raw$g2,
      df = raw$df,
      p_values = raw$p_value,
      p_values_adj = raw$p_value_adj,
      ets_flags = NULL,
      alpha_mh = NULL,
      delta_mh = NULL,
      log_alpha_se = NULL,
      rows = rows
    ),
    class = c("so_dif", "so_multivar")
  )
}

#' Polytomous Latent Class Analysis (LCA) via StatOxide
#'
#' Fits polytomous Latent Class Analysis via multi-start log-space EM with
#' AIC/BIC/aBIC, relative entropy, pattern `G2`, and exact all-cells Pearson
#' chi-square (`so-multivar`).
#'
#' @param y Numeric/integer matrix (`n x J`) of `0..K_j-1` category codes.
#' @param n_classes Positive integer number of latent classes (default `2L`).
#' @param n_categories Optional integer vector of length `J` giving category
#'   counts `K_j >= 2` per manifest item.
#' @param dirichlet_prior Non-negative symmetric Dirichlet smoothing pseudo-count
#'   (default `0.0`).
#' @param n_init Number of random EM restarts (default `10L`).
#' @param max_iter Maximum EM iterations per restart (default `500L`).
#' @param tol Absolute log-likelihood convergence tolerance (default `1e-8`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_lca", "so_multivar")` with 1-based
#'   `predicted_class` labels and `predict(..., type = c("class", "prob"))`.
#' @export
so_lca <- function(
  y,
  n_classes = 2L,
  n_categories = NULL,
  dirichlet_prior = 0.0,
  n_init = 10L,
  max_iter = 500L,
  tol = 1e-8,
  seed = 42L
) {
  handle <- LcaHandle$fit(
    ensure_real_matrix(y, "y"),
    ensure_scalar_int(n_classes, "n_classes"),
    ensure_scalar_real(dirichlet_prior, "dirichlet_prior"),
    ensure_scalar_int(n_init, "n_init"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(seed, "seed"),
    if (is.null(n_categories)) NULL else ensure_int_vec(n_categories, "n_categories")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "lca"), d),
    class = c("so_lca", "so_multivar")
  )
}

#' Parametric Bootstrap Likelihood Ratio Test (BLRT) for LCA via StatOxide
#'
#' Compares `c_null` latent classes against `c_null + 1` classes via parallel
#' parametric bootstrap (`so-multivar`).
#'
#' @param y Numeric/integer matrix (`n x J`) of `0..K_j-1` category codes.
#' @param c_null Positive integer number of classes under `H0` (default `1L`).
#' @param n_boot Positive integer number of bootstrap replicates (default `50L`).
#' @param n_categories Optional integer vector of category counts per item.
#' @param dirichlet_prior Symmetric Dirichlet prior pseudo-count (default `0.0`).
#' @param n_init Number of random EM restarts (default `10L`).
#' @param max_iter Maximum EM iterations per restart (default `500L`).
#' @param tol Convergence tolerance (default `1e-8`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_blrt", "so_multivar")`.
#' @export
so_lca_blrt <- function(
  y,
  c_null = 1L,
  n_boot = 50L,
  n_categories = NULL,
  dirichlet_prior = 0.0,
  n_init = 10L,
  max_iter = 500L,
  tol = 1e-8,
  seed = 42L
) {
  raw <- rs_multivar_lca_blrt(
    ensure_real_matrix(y, "y"),
    ensure_scalar_int(c_null, "c_null"),
    ensure_scalar_int(n_boot, "n_boot"),
    ensure_scalar_real(dirichlet_prior, "dirichlet_prior"),
    ensure_scalar_int(n_init, "n_init"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(seed, "seed"),
    if (is.null(n_categories)) NULL else ensure_int_vec(n_categories, "n_categories")
  )
  structure(
    c(list(call = match.call(), kind = "lca_blrt"), raw),
    class = c("so_blrt", "so_multivar")
  )
}

#' Gaussian Latent Profile Analysis (LPA) via StatOxide
#'
#' Fits Gaussian Latent Profile Analysis across all four covariance profiles
#' (`"equal_diag"`/`EEI`, `"free_diag"`/`VVI`, `"equal_full"`/`EEE`,
#' `"free_full"`/`VVV`) (`so-multivar`).
#'
#' @param x Numeric indicator matrix (`n x D`).
#' @param n_profiles Positive integer number of latent profiles (default `2L`).
#' @param profile Covariance profile: `"equal_diag"` (default), `"free_diag"`,
#'   `"equal_full"`, or `"free_full"`.
#' @param reg_covar Positive variance/eigenvalue floor (default `1e-6`).
#' @param n_init Number of k-means++ EM restarts (default `10L`).
#' @param max_iter Maximum EM iterations per restart (default `300L`).
#' @param tol Relative log-likelihood convergence tolerance (default `1e-6`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_lpa", "so_multivar")` with 1-based
#'   `predicted_profile` labels and `predict(..., type = c("class", "prob"))`.
#' @export
so_lpa <- function(
  x,
  n_profiles = 2L,
  profile = c("equal_diag", "free_diag", "equal_full", "free_full"),
  reg_covar = 1e-6,
  n_init = 10L,
  max_iter = 300L,
  tol = 1e-6,
  seed = 42L
) {
  profile <- match.arg(profile)
  handle <- LpaHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_scalar_int(n_profiles, "n_profiles"),
    profile,
    ensure_scalar_real(reg_covar, "reg_covar"),
    ensure_scalar_int(n_init, "n_init"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(seed, "seed")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "lpa"), d),
    class = c("so_lpa", "so_multivar")
  )
}

#' Parametric Bootstrap Likelihood Ratio Test (BLRT) for LPA via StatOxide
#'
#' Compares `c_null` latent profiles against `c_null + 1` profiles via parallel
#' parametric bootstrap (`so-multivar`).
#'
#' @param x Numeric indicator matrix (`n x D`).
#' @param c_null Positive integer number of profiles under `H0` (default `1L`).
#' @param n_boot Positive integer number of bootstrap replicates (default `50L`).
#' @param profile Covariance profile: `"equal_diag"` (default), `"free_diag"`,
#'   `"equal_full"`, or `"free_full"`.
#' @param reg_covar Positive variance/eigenvalue floor (default `1e-6`).
#' @param n_init Number of k-means++ EM restarts (default `10L`).
#' @param max_iter Maximum EM iterations per restart (default `300L`).
#' @param tol Convergence tolerance (default `1e-6`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_blrt", "so_multivar")`.
#' @export
so_lpa_blrt <- function(
  x,
  c_null = 1L,
  n_boot = 50L,
  profile = c("equal_diag", "free_diag", "equal_full", "free_full"),
  reg_covar = 1e-6,
  n_init = 10L,
  max_iter = 300L,
  tol = 1e-6,
  seed = 42L
) {
  profile <- match.arg(profile)
  raw <- rs_multivar_lpa_blrt(
    ensure_real_matrix(x, "x"),
    ensure_scalar_int(c_null, "c_null"),
    ensure_scalar_int(n_boot, "n_boot"),
    profile,
    ensure_scalar_real(reg_covar, "reg_covar"),
    ensure_scalar_int(n_init, "n_init"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(seed, "seed")
  )
  structure(
    c(list(call = match.call(), kind = "lpa_blrt"), raw),
    class = c("so_blrt", "so_multivar")
  )
}

#' Simplex Closure Operator (CoDA) via StatOxide
#'
#' Closes each row of a non-negative compositional matrix to constant sum
#' `kappa > 0` (`so-multivar`).
#'
#' @param x Non-negative numeric matrix (`n x D`, `D >= 2`).
#' @param kappa Positive closure constant (default `1.0`).
#' @returns Closed numeric matrix (`n x D`).
#' @export
so_coda_closure <- function(x, kappa = 1.0) {
  rs_multivar_coda_closure(ensure_real_matrix(x, "x"), ensure_scalar_real(kappa, "kappa"))
}

#' Multiplicative Zero Replacement (CoDA) via StatOxide
#'
#' Applies Martin-Fernandez et al. (2003) multiplicative zero replacement on
#' the `kappa`-simplex (`so-multivar`).
#'
#' @param x Non-negative numeric matrix (`n x D`).
#' @param detection_limits Positive numeric vector of length `D`.
#' @param kappa Positive closure constant (default `1.0`).
#' @returns Strictly positive closed numeric matrix (`n x D`).
#' @export
so_coda_replace_zeros <- function(x, detection_limits, kappa = 1.0) {
  rs_multivar_coda_replace_zeros(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(detection_limits, "detection_limits"),
    ensure_scalar_real(kappa, "kappa")
  )
}

#' Centered Log-Ratio Transform (CLR) via StatOxide
#'
#' @param x Strictly positive compositional matrix (`n x D`).
#' @returns Zero-row-sum CLR numeric matrix (`n x D`).
#' @export
so_coda_clr <- function(x) {
  rs_multivar_coda_clr(ensure_real_matrix(x, "x"))
}

#' Inverse Centered Log-Ratio Transform (`inv_clr`) via StatOxide
#'
#' @param z Numeric matrix (`n x D`) in CLR space.
#' @param kappa Positive closure constant (default `1.0`).
#' @returns Closed compositional matrix (`n x D`).
#' @export
so_coda_inv_clr <- function(z, kappa = 1.0) {
  rs_multivar_coda_inv_clr(ensure_real_matrix(z, "z"), ensure_scalar_real(kappa, "kappa"))
}

#' Additive Log-Ratio Transform (ALR) via StatOxide
#'
#' @param x Strictly positive compositional matrix (`n x D`).
#' @param ref_idx Optional 1-based reference part index in `1..D` (defaults to
#'   the last column `D`).
#' @returns Numeric ALR matrix (`n x (D - 1)`).
#' @export
so_coda_alr <- function(x, ref_idx = NULL) {
  rs_multivar_coda_alr(ensure_real_matrix(x, "x"), as_opt_int(ref_idx, "ref_idx"))
}

#' Inverse Additive Log-Ratio Transform (`inv_alr`) via StatOxide
#'
#' @param y Numeric matrix (`n x (D - 1)`) in ALR space.
#' @param ref_idx Optional 1-based reference part index in `1..D` (defaults to `D`).
#' @param kappa Positive closure constant (default `1.0`).
#' @returns Closed compositional matrix (`n x D`).
#' @export
so_coda_inv_alr <- function(y, ref_idx = NULL, kappa = 1.0) {
  rs_multivar_coda_inv_alr(
    ensure_real_matrix(y, "y"),
    ensure_scalar_real(kappa, "kappa"),
    as_opt_int(ref_idx, "ref_idx")
  )
}

#' Orthonormal ILR Contrast Basis Matrix via StatOxide
#'
#' Constructs and validates the `(D - 1) x D` orthonormal contrast matrix `Psi`
#' for `"helmert"` or custom Sequential Binary Partition (`"sbp"`) coordinates
#' (`so-multivar`).
#'
#' @param d Integer compositional dimension `D >= 2`.
#' @param basis Contrast basis: `"helmert"` (default) or `"sbp"`.
#' @param sbp Optional `(D - 1) x D` integer/numeric sign matrix in `{-1, 0, +1}`
#'   required when `basis = "sbp"`.
#' @returns Orthonormal `(D - 1) x D` numeric matrix.
#' @export
so_coda_ilr_basis_matrix <- function(d, basis = c("helmert", "sbp"), sbp = NULL) {
  basis <- match.arg(basis)
  rs_multivar_coda_ilr_basis_matrix(ensure_scalar_int(d, "d"), basis, sbp)
}

#' Isometric Log-Ratio Transform (ILR) via StatOxide
#'
#' @param x Strictly positive compositional matrix (`n x D`).
#' @param basis Contrast basis: `"helmert"` (default) or `"sbp"`.
#' @param sbp Optional `(D - 1) x D` sign matrix when `basis = "sbp"`.
#' @returns Numeric ILR coordinate matrix (`n x (D - 1)`).
#' @export
so_coda_ilr <- function(x, basis = c("helmert", "sbp"), sbp = NULL) {
  basis <- match.arg(basis)
  rs_multivar_coda_ilr(ensure_real_matrix(x, "x"), basis, sbp)
}

#' Inverse Isometric Log-Ratio Transform (`inv_ilr`) via StatOxide
#'
#' @param v Numeric ILR coordinate matrix (`n x (D - 1)`).
#' @param basis Contrast basis: `"helmert"` (default) or `"sbp"`.
#' @param sbp Optional `(D - 1) x D` sign matrix when `basis = "sbp"`.
#' @param kappa Positive closure constant (default `1.0`).
#' @returns Closed compositional matrix (`n x D`).
#' @export
so_coda_inv_ilr <- function(v, basis = c("helmert", "sbp"), sbp = NULL, kappa = 1.0) {
  basis <- match.arg(basis)
  rs_multivar_coda_inv_ilr(
    ensure_real_matrix(v, "v"),
    basis,
    ensure_scalar_real(kappa, "kappa"),
    sbp
  )
}

#' Aitchison Distance Between Two Compositions via StatOxide
#'
#' @param x Strictly positive numeric composition vector of length `D >= 2`.
#' @param y Strictly positive numeric composition vector of length `D`.
#' @returns Non-negative scalar Aitchison distance.
#' @export
so_coda_aitchison_distance <- function(x, y) {
  rs_multivar_coda_aitchison_distance(ensure_real_vec(x, "x"), ensure_real_vec(y, "y"))
}

#' Aitchison Geometric Center (Closed Geometric Mean) via StatOxide
#'
#' @param x Strictly positive compositional matrix (`n x D`).
#' @param kappa Positive closure constant (default `1.0`).
#' @returns Numeric vector of length `D` summing to `kappa`.
#' @export
so_coda_aitchison_center <- function(x, kappa = 1.0) {
  rs_multivar_coda_aitchison_center(
    ensure_real_matrix(x, "x"),
    ensure_scalar_real(kappa, "kappa")
  )
}

#' Aitchison Variation Matrix via StatOxide
#'
#' Computes `T[j, k] = Var(log(x_j / x_k))` with `ddof = 1` (`so-multivar`).
#'
#' @param x Strictly positive compositional matrix (`n x D`, `n >= 2`).
#' @returns Symmetric `D x D` numeric variation matrix with zero diagonal.
#' @export
so_coda_variation_matrix <- function(x) {
  rs_multivar_coda_variation_matrix(ensure_real_matrix(x, "x"))
}

#' Compositional-Response Regression via StatOxide
#'
#' Fits simplex-response regression `ilr(Y) = [1, X] B + E` via column-equilibrated
#' QR OLS with basis-invariant `clr_coef`, `fitted_comp`, and Aitchison
#' `r_squared_aitchison` (`so-multivar`).
#'
#' @param y_comp Strictly positive compositional response matrix (`n x D`).
#' @param x Real predictor matrix (`n x p`).
#' @param basis Contrast basis: `"helmert"` (default) or `"sbp"`.
#' @param sbp Optional `(D - 1) x D` sign matrix when `basis = "sbp"`.
#' @param kappa Positive closure constant for simplex predictions (default `1.0`).
#' @returns An S3 object of class `c("so_compositional_regression", "so_multivar")`.
#' @export
so_compositional_regression <- function(
  y_comp,
  x,
  basis = c("helmert", "sbp"),
  sbp = NULL,
  kappa = 1.0
) {
  basis <- match.arg(basis)
  handle <- CompositionalRegHandle$fit(
    ensure_real_matrix(y_comp, "y_comp"),
    ensure_real_matrix(x, "x"),
    basis,
    ensure_scalar_real(kappa, "kappa"),
    sbp
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "compositional_regression"), d),
    class = c("so_compositional_regression", "so_multivar")
  )
}

#' Regression on Compositional Predictors via StatOxide
#'
#' Fits real-response regression `y = alpha + ilr(X) gamma + eps` and recovers
#' basis-invariant zero-sum CLR coefficients, standard errors, t-statistics,
#' and p-values (`so-multivar`).
#'
#' @param y Numeric response vector of length `n`.
#' @param x_comp Strictly positive compositional predictor matrix (`n x D`).
#' @param basis Contrast basis: `"helmert"` (default) or `"sbp"`.
#' @param sbp Optional `(D - 1) x D` sign matrix when `basis = "sbp"`.
#' @returns An S3 object of class `c("so_compositional_predictor_regression", "so_multivar")`.
#' @export
so_compositional_predictor_regression <- function(
  y,
  x_comp,
  basis = c("helmert", "sbp"),
  sbp = NULL
) {
  basis <- match.arg(basis)
  handle <- CompositionalPredHandle$fit(
    ensure_real_vec(y, "y"),
    ensure_real_matrix(x_comp, "x_comp"),
    basis,
    sbp
  )
  d <- handle$details()
  structure(
    c(
      list(.handle = handle, call = match.call(), kind = "compositional_predictor_regression"),
      d
    ),
    class = c("so_compositional_predictor_regression", "so_multivar")
  )
}

#' Simple Correspondence Analysis (CA) via StatOxide
#'
#' Performs two-way contingency table Correspondence Analysis on standardized
#' Pearson residuals with row/column principal and standard coordinates,
#' squared cosines (`cos2`), contributions, chi-square inertia test, and
#' supplementary row/column projection (`so-multivar`).
#'
#' @param table Non-negative two-way contingency matrix (`I x J`, `I >= 2`, `J >= 2`).
#' @param n_components Optional positive integer number of retained dimensions
#'   (defaults to `min(I - 1, J - 1)`).
#' @returns An S3 object of class `c("so_ca", "so_multivar")` with methods
#'   `$project_supplementary_rows(rows)` and `$project_supplementary_cols(cols)`.
#' @export
so_ca <- function(table, n_components = NULL) {
  handle <- CaHandle$fit(
    ensure_real_matrix(table, "table"),
    as_opt_int(n_components, "n_components")
  )
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        kind = "ca",
        project_supplementary_rows = function(rows) {
          handle$project_supplementary_rows(ensure_real_matrix(rows, "rows"))
        },
        project_supplementary_cols = function(cols) {
          handle$project_supplementary_cols(ensure_real_matrix(cols, "cols"))
        }
      ),
      d
    ),
    class = c("so_ca", "so_multivar")
  )
}

#' Multiple Correspondence Analysis (MCA) via StatOxide
#'
#' Performs multi-way categorical Multiple Correspondence Analysis supporting
#' `"indicator"` and `"burt"` parameterizations with Benzécri and Greenacre
#' adjusted inertias (`so-multivar`).
#'
#' @param categories Numeric/integer matrix (`n x Q`) of contiguous `0..J_q-1`
#'   category codes (`Q >= 2`, `J_q >= 2`).
#' @param n_components Optional positive integer number of retained dimensions.
#' @param method Parameterization: `"indicator"` (default) or `"burt"`.
#' @returns An S3 object of class `c("so_mca", "so_multivar")`.
#' @export
so_mca <- function(categories, n_components = NULL, method = c("indicator", "burt")) {
  method <- match.arg(method)
  handle <- McaHandle$fit(
    ensure_real_matrix(categories, "categories"),
    method,
    as_opt_int(n_components, "n_components")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "mca"), d),
    class = c("so_mca", "so_multivar")
  )
}

#' Multidimensional Scaling (MDS) via StatOxide
#'
#' Fits Classical Torgerson MDS, Metric SMACOF, or provably monotone Non-Metric
#' SMACOF with optional symmetric non-negative weights and missing (`NA`/`NaN`)
#' dissimilarities (`so-multivar`).
#'
#' @param dissimilarities Symmetric `n x n` dissimilarity matrix (or base R
#'   `"dist"` object). Off-diagonal `NA`/`NaN` pairs are permitted for SMACOF
#'   methods.
#' @param n_components Positive integer target embedding dimension (default `2L`).
#' @param method MDS algorithm: `"classical"` (default), `"metric_smacof"`, or
#'   `"non_metric_smacof"`.
#' @param tie_handling Tie-breaking rule for `"non_metric_smacof"`: `"primary"`
#'   (default) or `"secondary"`.
#' @param weights Optional symmetric non-negative `n x n` weight matrix.
#' @param n_init Number of SMACOF starts (`>= 1L`, default `1L`).
#' @param max_iter Maximum SMACOF iterations (default `300L`).
#' @param tol Stress-1 convergence tolerance (default `1e-7`).
#' @param seed Deterministic RNG seed for extra SMACOF starts (default `42L`).
#' @returns An S3 object of class `c("so_mds", "so_multivar")`.
#' @export
so_mds <- function(
  dissimilarities,
  n_components = 2L,
  method = c("classical", "metric_smacof", "non_metric_smacof"),
  tie_handling = c("primary", "secondary"),
  weights = NULL,
  n_init = 1L,
  max_iter = 300L,
  tol = 1e-7,
  seed = 42L
) {
  method <- match.arg(method)
  tie_handling <- match.arg(tie_handling)
  d_mat <- if (inherits(dissimilarities, "dist")) {
    as.matrix(dissimilarities)
  } else {
    ensure_real_matrix(dissimilarities, "dissimilarities")
  }
  w_mat <- if (is.null(weights)) NULL else ensure_real_matrix(weights, "weights")
  raw <- rs_multivar_mds(
    d_mat,
    ensure_scalar_int(n_components, "n_components"),
    method,
    tie_handling,
    ensure_scalar_int(n_init, "n_init"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(seed, "seed"),
    w_mat
  )
  structure(
    c(list(call = match.call(), kind = "mds"), raw),
    class = c("so_mds", "so_multivar")
  )
}
