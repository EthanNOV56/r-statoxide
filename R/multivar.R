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
#'   or `"dwls"`.
#' @param se Standard error strategy: `"expected"` (default), `"observed"`, or
#'   `"robust"` (Satorra-Bentler sandwich SEs and scaled chi-square).
#' @returns An S3 object of class `c("so_sem", "so_multivar")`.
#' @export
so_sem <- function(
  syntax,
  data,
  std_lv = FALSE,
  estimator = c("ml", "gls", "uls", "dwls"),
  se = c("expected", "observed", "robust")
) {
  estimator <- match.arg(estimator)
  se <- match.arg(se)
  mat <- if (is.matrix(data)) {
    ensure_real_matrix(data, "data")
  } else {
    as.matrix(as.data.frame(as_so_table(data)))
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
  } else if (inherits(x, "so_sem")) {
    cat(sprintf(
      "StatOxide SEM (chisq = %.4f, df = %d, CFI = %.4f, RMSEA = %.4f)\n",
      x$chisq,
      x$df,
      x$cfi,
      x$rmsea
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
  if (inherits(object, c("so_lda", "so_qda"))) {
    type <- match.arg(type, c("class", "prob"))
    if (type == "prob") {
      return(object$.handle$predict_proba(x_mat))
    }
    return(object$.handle$predict(x_mat))
  }
  if (inherits(object, "so_pls")) {
    return(object$.handle$predict(x_mat))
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
