# Layer 1 API: Multivariate Analysis (`so-multivar`)

#' Principal Component Analysis (PCA) via StatOxide
#'
#' Fits exact SVD-based Principal Component Analysis (`so-multivar`).
#'
#' @param x Numeric data matrix (`n x p`).
#' @param n_components Optional integer number of components (defaults to
#'   `min(n, p)`).
#' @param standardize Logical; scale columns to unit variance before PCA?
#'   Default `FALSE`.
#' @returns An S3 object of class `c("so_pca", "so_multivar")`.
#' @export
so_pca <- function(x, n_components = NULL, standardize = FALSE) {
  handle <- PcaHandle$fit(
    ensure_real_matrix(x, "x"),
    isTRUE(standardize),
    as_opt_int(n_components, "n_components")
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
#' @returns A named list with `covariance`, `shrinkage`, and `target_scale`.
#' @export
so_ledoit_wolf <- function(x) {
  rs_multivar_ledoit_wolf(ensure_real_matrix(x, "x"))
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
  } else {
    cat(sprintf("StatOxide multivariate object (%s)\n", x$kind))
  }
  invisible(x)
}

#' @export
summary.so_multivar <- function(object, ...) {
  if (inherits(object, "so_pca")) {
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
predict.so_multivar <- function(object, newdata, type = c("class", "prob"), ...) {
  x_mat <- ensure_real_matrix(newdata, "newdata")
  if (inherits(object, "so_pca")) {
    return(object$.handle$transform(x_mat))
  }
  if (inherits(object, "so_fa")) {
    method <- if (length(list(...)) > 0L && !is.null(list(...)$method)) list(...)$method else "regression"
    return(object$.handle$scores(x_mat, as.character(method)[1L]))
  }
  if (inherits(object, c("so_gmm", "so_lda", "so_qda"))) {
    type <- match.arg(type)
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
