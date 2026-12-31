# Internal helpers for `so-stats` wrappers.

stats_as_double1 <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L) {
    stop(sprintf("`%s` must be a single numeric value.", name), call. = FALSE)
  }
  as.double(x)[1L]
}

stats_as_opt_double1 <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  stats_as_double1(x, name)
}

stats_as_int1 <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L) {
    stop(sprintf("`%s` must be a single integer value.", name), call. = FALSE)
  }
  as.integer(x)[1L]
}

stats_ensure_groups <- function(groups, name = "groups") {
  if (!is.list(groups)) {
    stop(sprintf("`%s` must be a list of numeric vectors.", name), call. = FALSE)
  }
  lapply(seq_along(groups), function(i) {
    ensure_real_vec(groups[[i]], sprintf("%s[[%d]]", name, i))
  })
}

stats_resolve_cdf_values <- function(xv, cdf, cdf_values, ...) {
  if (!is.null(cdf_values)) {
    return(ensure_real_vec(cdf_values, "cdf_values"))
  }
  if (is.function(cdf)) {
    return(ensure_real_vec(cdf(xv, ...), "cdf(x)"))
  }
  if (is.character(cdf) && length(cdf) == 1L && !is.na(cdf)) {
    short_map <- c(
      norm = "pnorm",
      normal = "pnorm",
      exp = "pexp",
      exponential = "pexp",
      unif = "punif",
      uniform = "punif",
      t = "pt",
      chisq = "pchisq",
      gamma = "pgamma",
      beta = "pbeta",
      lnorm = "plnorm",
      lognormal = "plnorm",
      cauchy = "pcauchy",
      weibull = "pweibull",
      logis = "plogis",
      logistic = "plogis",
      f = "pf"
    )
    key <- tolower(cdf)
    fn_name <- if (key %in% names(short_map)) unname(short_map[key]) else cdf
    fn <- match.fun(fn_name)
    return(ensure_real_vec(fn(xv, ...), "cdf(x)"))
  }
  stop("`cdf` must be a function, a CDF name (e.g. 'pnorm'), or `cdf_values` must be provided.", call. = FALSE)
}

stats_resolve_bw <- function(bw) {
  if (is.numeric(bw) && length(bw) == 1L) {
    return(list(rule = "fixed", fixed_bw = as.double(bw)[1L]))
  }
  if (is.character(bw) && length(bw) == 1L && !is.na(bw)) {
    return(list(rule = bw, fixed_bw = NULL))
  }
  stop("`bw` must be a bandwidth rule name ('silverman', 'scott', 'sheather_jones') or a positive number.", call. = FALSE)
}

# ---------------------------------------------------------------------------
# Phase-0 Hypothesis Tests & Descriptive Summary
# ---------------------------------------------------------------------------

#' Student's and Welch's t-Test via StatOxide
#'
#' Performs one-sample, two-sample (Welch or Student pooled-variance), or paired
#' t-tests in pure Rust via `so-stats`.
#'
#' @param x Numeric vector of observations.
#' @param y Optional numeric vector for two-sample or paired tests.
#' @param mu Hypothesized mean (for one-sample test, default `0`).
#' @param paired Logical; perform a paired t-test on `x - y`? Default `FALSE`.
#' @param var.equal Logical; assume equal variances (Student pooled-variance
#'   t-test) for two-sample tests? Default `FALSE` (Welch t-test).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_t_test <- function(
  x,
  y = NULL,
  mu = 0,
  paired = FALSE,
  var.equal = FALSE,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  xv <- ensure_real_vec(x, "x")
  if (is.null(y)) {
    raw <- rs_stats_t_test_one_sample(xv, as.double(mu), alternative)
    return(new_so_htest(raw, data_name = deparse(substitute(x))))
  }
  yv <- ensure_real_vec(y, "y")
  dname <- paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  raw <- if (isTRUE(paired)) {
    rs_stats_t_test_paired(xv, yv, alternative)
  } else {
    rs_stats_t_test_two_sample(xv, yv, isTRUE(var.equal), alternative)
  }
  new_so_htest(raw, data_name = dname)
}

#' Two-Sample Kolmogorov-Smirnov Test via StatOxide
#'
#' Computes the exact lattice-DP (small/moderate samples) or asymptotic
#' two-sample Kolmogorov-Smirnov test in pure Rust via `so-stats`.
#'
#' @param x Numeric vector of observations for sample 1.
#' @param y Numeric vector of observations for sample 2.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_ks_test <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_ks_test_two_sample(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Pearson Correlation Test via StatOxide
#'
#' Computes the compensated Pearson correlation coefficient, exact Student-t
#' p-value, and Fisher-z 95% confidence interval via `so-stats`.
#'
#' @param x Numeric vector.
#' @param y Numeric vector of the same length as `x`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_pearson_corr <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_pearson_corr(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Spearman Rank Correlation Test via StatOxide
#'
#' Computes Spearman's rank correlation with average-tie ranks via `so-stats`.
#'
#' @param x Numeric vector.
#' @param y Numeric vector of the same length as `x`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_spearman_corr <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_spearman_corr(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Shapiro-Wilk Normality Test via StatOxide
#'
#' Runs Royston's Algorithm AS R94 Shapiro-Wilk normality test (`3 <= n <= 5000`)
#' in pure Rust via `so-stats`.
#'
#' @param x Numeric vector with between 3 and 5000 finite observations.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_shapiro_test <- function(x) {
  raw <- rs_stats_shapiro_wilk(ensure_real_vec(x, "x"))
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Descriptive Summary Statistics via StatOxide
#'
#' Computes numerically stable univariate descriptive statistics (`count`,
#' `mean`, `std`, `variance`, `min`, `q25`, `median`, `q75`, `max`, `iqr`,
#' `mad`, `skewness`, `kurtosis`) via `so-stats`.
#'
#' @param x Numeric vector of finite observations.
#' @returns A named list of descriptive statistics.
#' @export
so_describe <- function(x) {
  rs_stats_describe(ensure_real_vec(x, "x"))
}

# ---------------------------------------------------------------------------
# Group 1: Descriptive Statistics & Robust Location / Scale
# ---------------------------------------------------------------------------

#' Arithmetic Mean via StatOxide
#'
#' Computes the compensated arithmetic mean via `so_stats::mean`.
#'
#' @param x Numeric vector of finite observations.
#' @returns Numeric scalar mean.
#' @export
so_mean <- function(x) {
  rs_stats_mean(ensure_real_vec(x, "x"))
}

#' Weighted Mean via StatOxide
#'
#' Computes the weighted arithmetic mean with non-negative weights via
#' `so_stats::weighted_mean`.
#'
#' @param x Numeric vector of finite observations.
#' @param weights Numeric vector of non-negative weights matching `x`.
#' @returns Numeric scalar weighted mean.
#' @export
so_weighted_mean <- function(x, weights) {
  rs_stats_weighted_mean(
    ensure_real_vec(x, "x"),
    ensure_real_vec(weights, "weights")
  )
}

#' Sample Variance via StatOxide
#'
#' Computes numerically stable variance with delta degrees of freedom `ddof`
#' via `so_stats::variance`.
#'
#' @param x Numeric vector of finite observations.
#' @param ddof Non-negative integer delta degrees of freedom (default `1L`).
#' @returns Numeric scalar variance.
#' @export
so_variance <- function(x, ddof = 1L) {
  rs_stats_variance(ensure_real_vec(x, "x"), stats_as_int1(ddof, "ddof"))
}

#' Sample Standard Deviation via StatOxide
#'
#' Computes numerically stable standard deviation with delta degrees of freedom
#' `ddof` via `so_stats::std_dev`.
#'
#' @param x Numeric vector of finite observations.
#' @param ddof Non-negative integer delta degrees of freedom (default `1L`).
#' @returns Numeric scalar standard deviation.
#' @export
so_std_dev <- function(x, ddof = 1L) {
  rs_stats_std_dev(ensure_real_vec(x, "x"), stats_as_int1(ddof, "ddof"))
}

#' Weighted Variance via StatOxide
#'
#' Computes weighted variance using population (`reliability_weights = FALSE`)
#' or Kish unbiased reliability-weight (`reliability_weights = TRUE`) scaling
#' via `so_stats::weighted_variance`.
#'
#' @param x Numeric vector of finite observations.
#' @param weights Numeric vector of non-negative weights matching `x`.
#' @param reliability_weights Logical; use Kish unbiased reliability-weight
#'   denominator? Default `FALSE`.
#' @returns Numeric scalar weighted variance.
#' @export
so_weighted_variance <- function(x, weights, reliability_weights = FALSE) {
  rs_stats_weighted_variance(
    ensure_real_vec(x, "x"),
    ensure_real_vec(weights, "weights"),
    isTRUE(reliability_weights)
  )
}

#' Typed Weighted Summary, Covariance & Correlation Statistics via StatOxide
#'
#' Computes ADR-005 typed weighted statistics via `so_stats::WeightedStatsConfig`.
#' For a numeric vector `x`, returns `mean`, `variance`, `std_dev`, `weight_kind`,
#' and `ddof`. For a numeric matrix `x`, returns `cov`, `corr`, `weight_kind`,
#' and `ddof`.
#'
#' @param x Numeric vector or 2D numeric matrix.
#' @param weights Optional non-negative observation weights vector matching
#'   `length(x)` (or `nrow(x)` for matrices).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"` (exact integer replication counts),
#'   or `"sampling"` (survey weights matching `survey::svyvar`).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"` (rejected at estimation).
#' @param ddof Non-negative integer delta degrees of freedom (`0L` or `1L`,
#'   default `1L`).
#' @returns A named list of typed weighted descriptive or covariance/correlation
#'   statistics.
#' @export
so_weighted_stats <- function(
  x,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate"),
  ddof = 1L
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  dd <- stats_as_int1(ddof, "ddof")
  w_arg <- if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  if (is.matrix(x)) {
    return(rs_stats_weighted_cov_corr(
      ensure_real_matrix(x, "x"),
      dd,
      missing,
      w_arg,
      wt
    ))
  }
  rs_stats_weighted_summary(
    ensure_real_vec(x, "x"),
    dd,
    missing,
    w_arg,
    wt
  )
}

#' Sample Skewness via StatOxide
#'
#' Computes Fisher-Pearson skewness via `so_stats::skewness`.
#'
#' @param x Numeric vector of finite observations.
#' @param bias Logical; if `FALSE` (default), applies the adjusted unbiased
#'   Fisher-Pearson correction (`n >= 3`).
#' @returns Numeric scalar skewness.
#' @export
so_skewness <- function(x, bias = FALSE) {
  rs_stats_skewness(ensure_real_vec(x, "x"), isTRUE(bias))
}

#' Sample Kurtosis via StatOxide
#'
#' Computes Fisher (excess) or Pearson kurtosis via `so_stats::kurtosis`.
#'
#' @param x Numeric vector of finite observations.
#' @param fisher Logical; if `TRUE` (default), returns excess kurtosis (normal = 0).
#' @param bias Logical; if `FALSE` (default), applies the unbiased correction (`n >= 4`).
#' @returns Numeric scalar kurtosis.
#' @export
so_kurtosis <- function(x, fisher = TRUE, bias = FALSE) {
  rs_stats_kurtosis(ensure_real_vec(x, "x"), isTRUE(fisher), isTRUE(bias))
}

#' Univariate Sample Quantile via StatOxide
#'
#' Computes a single Hyndman-Fan sample quantile (`r1`..`r9`) via
#' `so_stats::quantile`.
#'
#' @param x Numeric vector of finite observations.
#' @param q Numeric scalar probability in `[0, 1]`.
#' @param method Hyndman-Fan rule `"r1"`..`"r9"` or integer `1`..`9` (default `"r7"`).
#' @returns Numeric scalar quantile.
#' @export
so_quantile <- function(x, q, method = "r7") {
  rs_stats_quantile(
    ensure_real_vec(x, "x"),
    stats_as_double1(q, "q"),
    as.character(method)[1L]
  )
}

#' Quantile on Pre-Sorted Vector via StatOxide
#'
#' Evaluates a Hyndman-Fan quantile directly on an already sorted numeric vector
#' in O(1) time via `so_stats::quantile_sorted`.
#'
#' @param sorted Pre-sorted ascending numeric vector of finite observations.
#' @param q Numeric scalar probability in `[0, 1]`.
#' @param method Hyndman-Fan rule `"r1"`..`"r9"` or integer `1`..`9` (default `"r7"`).
#' @returns Numeric scalar quantile.
#' @export
so_quantile_sorted <- function(sorted, q, method = "r7") {
  rs_stats_quantile_sorted(
    ensure_real_vec(sorted, "sorted"),
    stats_as_double1(q, "q"),
    as.character(method)[1L]
  )
}

#' Multiple Sample Quantiles via StatOxide
#'
#' Computes a vector of Hyndman-Fan quantiles in a single sort pass via
#' `so_stats::quantiles`.
#'
#' @param x Numeric vector of finite observations.
#' @param probs Numeric vector of probabilities in `[0, 1]`.
#' @param method Hyndman-Fan rule `"r1"`..`"r9"` or integer `1`..`9` (default `"r7"`).
#' @returns Numeric vector of quantiles matching `probs`.
#' @export
so_quantiles <- function(x, probs, method = "r7") {
  rs_stats_quantiles(
    ensure_real_vec(x, "x"),
    ensure_real_vec(probs, "probs"),
    as.character(method)[1L]
  )
}

#' Sample Median via StatOxide
#'
#' Computes the sample median via `so_stats::median`.
#'
#' @param x Numeric vector of finite observations.
#' @returns Numeric scalar median.
#' @export
so_median <- function(x) {
  rs_stats_median(ensure_real_vec(x, "x"))
}

#' Interquartile Range via StatOxide
#'
#' Computes the interquartile range (`Q0.75 - Q0.25`) under any Hyndman-Fan
#' quantile rule via `so_stats::iqr`.
#'
#' @param x Numeric vector of finite observations.
#' @param method Hyndman-Fan rule `"r1"`..`"r9"` or integer `1`..`9` (default `"r7"`).
#' @returns Numeric scalar IQR.
#' @export
so_iqr <- function(x, method = "r7") {
  rs_stats_iqr(ensure_real_vec(x, "x"), as.character(method)[1L])
}

#' Median Absolute Deviation via StatOxide
#'
#' Computes raw or normal-consistent median absolute deviation via
#' `so_stats::mad`.
#'
#' @param x Numeric vector of finite observations.
#' @param scale_to_normal Logical; multiply by `1 / qnorm(0.75)` (default `TRUE`)?
#' @returns Numeric scalar MAD.
#' @export
so_mad <- function(x, scale_to_normal = TRUE) {
  rs_stats_mad(ensure_real_vec(x, "x"), isTRUE(scale_to_normal))
}

#' Mean Absolute Deviation via StatOxide
#'
#' Computes the mean absolute deviation around the sample mean via
#' `so_stats::mean_abs_dev`.
#'
#' @param x Numeric vector of finite observations.
#' @returns Numeric scalar mean absolute deviation.
#' @export
so_mean_abs_dev <- function(x) {
  rs_stats_mean_abs_dev(ensure_real_vec(x, "x"))
}

#' Symmetric Trimmed Mean via StatOxide
#'
#' Computes the symmetric trimmed mean discarding `trim` proportion from each
#' tail via `so_stats::trimmed_mean`.
#'
#' @param x Numeric vector of finite observations.
#' @param trim Proportion in `[0, 0.5)` to trim from each tail (default `0.1`).
#' @returns Numeric scalar trimmed mean.
#' @export
so_trimmed_mean <- function(x, trim = 0.1) {
  rs_stats_trimmed_mean(ensure_real_vec(x, "x"), stats_as_double1(trim, "trim"))
}

#' Winsorize Vector via StatOxide
#'
#' Clamps extreme lower and upper order statistics to their boundary values
#' while preserving element ordering via `so_stats::winsorize`.
#'
#' @param x Numeric vector of finite observations.
#' @param lower_prop Lower tail proportion in `[0, 1)` (default `0.05`).
#' @param upper_prop Upper tail proportion in `[0, 1)` (default `lower_prop`).
#' @returns Numeric vector of winsorized values.
#' @export
so_winsorize <- function(x, lower_prop = 0.05, upper_prop = lower_prop) {
  rs_stats_winsorize(
    ensure_real_vec(x, "x"),
    stats_as_double1(lower_prop, "lower_prop"),
    stats_as_double1(upper_prop, "upper_prop")
  )
}

#' Quantile Winsorization Bounds via StatOxide
#'
#' Computes lower and upper quantile clamping thresholds in a single sort pass
#' via `so_stats::winsorize_bounds`.
#'
#' @param x Numeric vector of finite observations.
#' @param lower_q Lower quantile probability in `[0, 1]` (default `0.05`).
#' @param upper_q Upper quantile probability in `[lower_q, 1]` (default `1 - lower_q`).
#' @param method Hyndman-Fan rule `"r1"`..`"r9"` (default `"r7"`).
#' @returns Named list with numeric scalars `lower` and `upper`.
#' @export
so_winsorize_bounds <- function(x, lower_q = 0.05, upper_q = 1 - lower_q, method = "r7") {
  rs_stats_winsorize_bounds(
    ensure_real_vec(x, "x"),
    stats_as_double1(lower_q, "lower_q"),
    stats_as_double1(upper_q, "upper_q"),
    as.character(method)[1L]
  )
}

#' Standardize (Z-Score) Vector via StatOxide
#'
#' Standardizes `x` to zero mean and unit standard deviation via
#' `so_stats::zscore`.
#'
#' @param x Numeric vector of finite observations.
#' @param ddof Non-negative integer delta degrees of freedom (default `1L`).
#' @returns Numeric vector of standardized values.
#' @export
so_zscore <- function(x, ddof = 1L) {
  rs_stats_zscore(ensure_real_vec(x, "x"), stats_as_int1(ddof, "ddof"))
}

#' Weighted Z-Score Standardization via StatOxide
#'
#' Standardizes `x` using non-negative weights via `so_stats::weighted_zscore`.
#'
#' @param x Numeric vector of finite observations.
#' @param weights Numeric vector of non-negative weights matching `x`.
#' @param reliability_weights Logical; use Kish unbiased reliability-weight
#'   denominator? Default `FALSE`.
#' @returns Numeric vector of weighted z-scores.
#' @export
so_weighted_zscore <- function(x, weights, reliability_weights = FALSE) {
  rs_stats_weighted_zscore(
    ensure_real_vec(x, "x"),
    ensure_real_vec(weights, "weights"),
    isTRUE(reliability_weights)
  )
}

#' Huber M-Estimator of Location via StatOxide
#'
#' Computes the robust Huber location estimate with fixed normal-consistent MAD
#' scale via `so_stats::huber_location`.
#'
#' @param x Numeric vector of finite observations.
#' @param c Positive Huber tuning constant (default `1.5`).
#' @param tol Positive convergence tolerance (default `1e-6`).
#' @param max_iter Positive maximum IRLS iterations (default `100L`).
#' @returns Numeric scalar Huber location estimate.
#' @export
so_huber_location <- function(x, c = 1.5, tol = 1e-6, max_iter = 100L) {
  rs_stats_huber_location(
    ensure_real_vec(x, "x"),
    stats_as_double1(c, "c"),
    stats_as_double1(tol, "tol"),
    stats_as_int1(max_iter, "max_iter")
  )
}

#' Rousseeuw-Croux Sn Scale Estimator via StatOxide
#'
#' Computes the 50% breakdown point Sn scale estimator with finite-sample
#' consistency correction via `so_stats::sn_scale`.
#'
#' @param x Numeric vector of at least 2 finite observations.
#' @returns Numeric scalar Sn scale estimate.
#' @export
so_sn_scale <- function(x) {
  rs_stats_sn_scale(ensure_real_vec(x, "x"))
}

#' Rousseeuw-Croux Qn Scale Estimator via StatOxide
#'
#' Computes the 50% breakdown point, 82% Gaussian-efficiency Qn scale estimator
#' with finite-sample consistency correction via `so_stats::qn_scale`.
#'
#' @param x Numeric vector of at least 2 finite observations.
#' @returns Numeric scalar Qn scale estimate.
#' @export
so_qn_scale <- function(x) {
  rs_stats_qn_scale(ensure_real_vec(x, "x"))
}

#' Rank Observations with Tie Handling via StatOxide
#'
#' Assigns 1-based ranks using `"average"`, `"min"`, `"max"`, `"dense"`, or
#' `"ordinal"` tie resolution via `so_stats::rank_data`.
#'
#' @param x Numeric vector of finite observations.
#' @param method Tie method: `"average"` (default), `"min"`, `"max"`, `"dense"`,
#'   or `"ordinal"`.
#' @returns Numeric vector of ranks.
#' @export
so_rank_data <- function(x, method = "average") {
  rs_stats_rank_data(ensure_real_vec(x, "x"), as.character(method)[1L])
}

#' Rank-Gauss (Van der Waerden) Transformation via StatOxide
#'
#' Applies the rank-based inverse normal transformation via
#' `so_stats::rank_gauss`.
#'
#' @param x Numeric vector of finite observations.
#' @param method Tie method: `"average"` (default), `"min"`, `"max"`, `"dense"`,
#'   or `"ordinal"`.
#' @returns Numeric vector of normal scores.
#' @export
so_rank_gauss <- function(x, method = "average") {
  rs_stats_rank_gauss(ensure_real_vec(x, "x"), as.character(method)[1L])
}

#' Empirical Cumulative Distribution Function via StatOxide
#'
#' Evaluates the step ECDF returning unique sorted support values and cumulative
#' probabilities via `so_stats::ecdf`.
#'
#' @param x Numeric vector of finite observations.
#' @returns Named list with numeric vectors `values` and `cdf`.
#' @export
so_ecdf <- function(x) {
  rs_stats_ecdf(ensure_real_vec(x, "x"))
}

# ---------------------------------------------------------------------------
# Group 2: Correlation, Covariance & Simple 1D Regression
# ---------------------------------------------------------------------------

#' Sample Covariance via StatOxide
#'
#' Computes numerically stable covariance between `x` and `y` via
#' `so_stats::covariance`.
#'
#' @param x Numeric vector.
#' @param y Numeric vector matching `x`.
#' @param ddof Non-negative integer delta degrees of freedom (default `1L`).
#' @returns Numeric scalar covariance.
#' @export
so_covariance <- function(x, y, ddof = 1L) {
  rs_stats_covariance(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    stats_as_int1(ddof, "ddof")
  )
}

#' Sample Covariance Matrix via StatOxide
#'
#' Computes the `p x p` sample covariance matrix for an `n x p` observation
#' matrix via `so_stats::cov_matrix`.
#'
#' @param data Numeric `n x p` observation matrix.
#' @param ddof Non-negative integer delta degrees of freedom (default `1L`).
#' @returns Numeric `p x p` covariance matrix.
#' @export
so_cov_matrix <- function(data, ddof = 1L) {
  rs_stats_cov_matrix(
    ensure_real_matrix(data, "data"),
    stats_as_int1(ddof, "ddof")
  )
}

#' Sample Pearson Correlation Matrix via StatOxide
#'
#' Computes the `p x p` equilibrated Pearson correlation matrix for an `n x p`
#' observation matrix via `so_stats::corr_matrix`.
#'
#' @param data Numeric `n x p` observation matrix.
#' @returns Numeric `p x p` correlation matrix.
#' @export
so_corr_matrix <- function(data) {
  rs_stats_corr_matrix(ensure_real_matrix(data, "data"))
}

#' Sample Spearman Rank Correlation Matrix via StatOxide
#'
#' Computes the `p x p` Spearman rank correlation matrix for an `n x p`
#' observation matrix by ranking each column once via `so_stats::spearman_corr_matrix`.
#'
#' @param data Numeric `n x p` observation matrix.
#' @returns Numeric `p x p` Spearman correlation matrix.
#' @export
so_spearman_corr_matrix <- function(data) {
  rs_stats_spearman_corr_matrix(ensure_real_matrix(data, "data"))
}

#' Spearman Rank Correlation from Precomputed Ranks via StatOxide
#'
#' Computes zero-allocation Spearman rank correlation directly from precomputed
#' 1-based average-tie rank vectors (`0`-ULP parity with `so_spearman_corr`) via
#' `so_stats::spearman_corr_from_ranks`.
#'
#' @param rx Numeric vector of 1-based average-tie ranks for `x`.
#' @param ry Numeric vector of 1-based average-tie ranks for `y`.
#' @returns Scalar numeric Spearman rank correlation in `[-1, 1]`.
#' @export
so_spearman_corr_from_ranks <- function(rx, ry) {
  rs_stats_spearman_corr_from_ranks(
    ensure_real_vec(rx, "rx"),
    ensure_real_vec(ry, "ry")
  )
}

#' Pairwise-Finite Pearson Correlation via StatOxide
#'
#' Computes zero-allocation pairwise-finite Pearson correlation dropping pairs
#' where either entry is `NA`, `NaN`, or `±Inf`, via `so_stats::pearson_corr_nan`.
#'
#' @param x Numeric vector (may contain `NA`/`NaN`/`±Inf`).
#' @param y Numeric vector matching `x` (may contain `NA`/`NaN`/`±Inf`).
#' @returns Scalar numeric Pearson correlation in `[-1, 1]`.
#' @export
so_pearson_corr_nan <- function(x, y) {
  rs_stats_pearson_corr_nan(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y")
  )
}

#' Pairwise-Finite Spearman Rank Correlation via StatOxide
#'
#' Computes pairwise-finite Spearman rank correlation dropping pairs where either
#' entry is `NA`, `NaN`, or `±Inf`, via `so_stats::spearman_corr_nan`.
#'
#' @param x Numeric vector (may contain `NA`/`NaN`/`±Inf`).
#' @param y Numeric vector matching `x` (may contain `NA`/`NaN`/`±Inf`).
#' @returns Scalar numeric Spearman rank correlation in `[-1, 1]`.
#' @export
so_spearman_corr_nan <- function(x, y) {
  rs_stats_spearman_corr_nan(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y")
  )
}

#' Kendall Rank Correlation Test via StatOxide
#'
#' Computes Kendall's tau (`"tau_a"`, `"tau_b"`, or `"tau_c"`) and hypothesis
#' test via `so_stats::kendall_tau`.
#'
#' @param x Numeric vector.
#' @param y Numeric vector matching `x`.
#' @param variant Kendall variant: `"tau_b"` (default), `"tau_a"`, or `"tau_c"`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_kendall_tau <- function(
  x,
  y,
  variant = "tau_b",
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_kendall_tau(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    as.character(variant)[1L],
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Empirical Distance Correlation via StatOxide
#'
#' Computes Szekely-Rizzo-Bakirov empirical distance correlation in `[0, 1]`
#' via `so_stats::distance_correlation`.
#'
#' @param x Numeric vector.
#' @param y Numeric vector matching `x`.
#' @returns Numeric scalar distance correlation.
#' @export
so_distance_correlation <- function(x, y) {
  rs_stats_distance_correlation(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y")
  )
}

#' Unbiased U-Centered Distance Correlation via StatOxide
#'
#' Computes Szekely-Rizzo unbiased U-centered squared distance correlation via
#' `so_stats::distance_correlation_u`.
#'
#' @param x Numeric vector of length at least 4.
#' @param y Numeric vector matching `x`.
#' @returns Numeric scalar unbiased U-centered distance correlation.
#' @export
so_distance_correlation_u <- function(x, y) {
  rs_stats_distance_correlation_u(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y")
  )
}

#' Hilbert-Schmidt Independence Criterion (HSIC) via StatOxide
#'
#' Computes the biased RBF-kernel HSIC statistic via `so_stats::hsic`.
#'
#' @param x Numeric vector.
#' @param y Numeric vector matching `x`.
#' @param sigma_x Optional positive RBF bandwidth for `x` (median heuristic if `NULL`).
#' @param sigma_y Optional positive RBF bandwidth for `y` (median heuristic if `NULL`).
#' @returns Numeric scalar HSIC statistic.
#' @export
so_hsic <- function(x, y, sigma_x = NULL, sigma_y = NULL) {
  rs_stats_hsic(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    stats_as_opt_double1(sigma_x, "sigma_x"),
    stats_as_opt_double1(sigma_y, "sigma_y")
  )
}

#' Partial Pearson Correlation Test via StatOxide
#'
#' Computes partial Pearson correlation between `x` and `y` controlling for a
#' matrix of covariates `controls` via `so_stats::partial_correlation`.
#'
#' @param x Numeric vector of length `n`.
#' @param y Numeric vector of length `n`.
#' @param controls Numeric `n x k` matrix (or length-`n` numeric vector) of control covariates.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_partial_correlation <- function(
  x,
  y,
  controls,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  ctrl_mat <- if (is.matrix(controls)) {
    ensure_real_matrix(controls, "controls")
  } else {
    matrix(ensure_real_vec(controls, "controls"), ncol = 1L)
  }
  raw <- rs_stats_partial_correlation(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    ctrl_mat,
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Simple 1D Ordinary Least Squares via StatOxide
#'
#' Computes scale- and shift-invariant simple 1D OLS (`y = intercept + slope * x`)
#' via `so_stats::ols_1d`.
#'
#' @param x Numeric predictor vector.
#' @param y Numeric response vector matching `x`.
#' @returns Named list with `slope`, `intercept`, `r_squared`, `residual_se`, and `n_obs`.
#' @export
so_ols_1d <- function(x, y) {
  rs_stats_ols_1d(ensure_real_vec(x, "x"), ensure_real_vec(y, "y"))
}

#' Simple 1D Weighted Least Squares via StatOxide
#'
#' Computes scale- and shift-invariant simple 1D WLS with non-negative `weights`
#' via `so_stats::wls_1d`.
#'
#' @param x Numeric predictor vector.
#' @param y Numeric response vector matching `x`.
#' @param weights Numeric vector of non-negative weights matching `x`.
#' @returns Named list with `slope`, `intercept`, `r_squared`, `residual_se`, and `n_obs`.
#' @export
so_wls_1d <- function(x, y, weights) {
  rs_stats_wls_1d(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_real_vec(weights, "weights")
  )
}

# ---------------------------------------------------------------------------
# Group 3: Parametric Tests, Variance Homogeneity, Normality, GOF & ANOVA
# ---------------------------------------------------------------------------

#' One-Sample Z-Test via StatOxide
#'
#' Performs a one-sample z-test with known population standard deviation `sigma`
#' via `so_stats::z_test_1samp`.
#'
#' @param x Numeric vector of observations.
#' @param mu Hypothesized mean (default `0`).
#' @param sigma Known positive population standard deviation (default `1`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_z_test_1samp <- function(
  x,
  mu = 0,
  sigma = 1,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_z_test_1samp(
    ensure_real_vec(x, "x"),
    stats_as_double1(mu, "mu"),
    stats_as_double1(sigma, "sigma"),
    alternative
  )
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Two-Sample Z-Test via StatOxide
#'
#' Performs a two-sample z-test with known population standard deviations via
#' `so_stats::z_test_2samp`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param sigma_x Known positive standard deviation of sample 1 (default `1`).
#' @param sigma_y Known positive standard deviation of sample 2 (default `1`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_z_test_2samp <- function(
  x,
  y,
  sigma_x = 1,
  sigma_y = 1,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_z_test_2samp(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    stats_as_double1(sigma_x, "sigma_x"),
    stats_as_double1(sigma_y, "sigma_y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Two-Sample Variance-Ratio F-Test via StatOxide
#'
#' Tests equality of two normal variances with exact 95% confidence interval
#' via `so_stats::f_test_var`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_f_test_var <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_f_test_var(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Levene / Brown-Forsythe Test for Homogeneity of Variance via StatOxide
#'
#' Tests equality of variances across `k >= 2` groups centered at `"median"`
#' (Brown-Forsythe default), `"mean"`, or `"trimmed"` mean via
#' `so_stats::levene_test`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @param center Centering rule: `"median"` (default), `"mean"`, or `"trimmed"`.
#' @param trim_prop Optional tail trim proportion when `center = "trimmed"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_levene_test <- function(groups, center = "median", trim_prop = NULL) {
  raw <- rs_stats_levene_test(
    stats_ensure_groups(groups, "groups"),
    as.character(center)[1L],
    stats_as_opt_double1(trim_prop, "trim_prop")
  )
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Bartlett Test for Homogeneity of Variance via StatOxide
#'
#' Performs Bartlett's chi-squared test of equal variances across `k >= 2`
#' normal groups via `so_stats::bartlett_test`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_bartlett_test <- function(groups) {
  raw <- rs_stats_bartlett_test(stats_ensure_groups(groups, "groups"))
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Fligner-Killeen Test for Homogeneity of Variance via StatOxide
#'
#' Performs the robust nonparametric Fligner-Killeen test across `k >= 2` groups
#' via `so_stats::fligner_killeen_test`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_fligner_killeen_test <- function(groups) {
  raw <- rs_stats_fligner_killeen_test(stats_ensure_groups(groups, "groups"))
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Jarque-Bera Normality Test via StatOxide
#'
#' Performs the skewness-kurtosis Jarque-Bera normality test via
#' `so_stats::jarque_bera`.
#'
#' @param x Numeric vector of finite observations.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_jarque_bera <- function(x) {
  raw <- rs_stats_jarque_bera(ensure_real_vec(x, "x"))
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' D'Agostino-Pearson Omnibus Normality Test via StatOxide
#'
#' Performs the D'Agostino-Pearson K^2 omnibus normality test (`n >= 8`) via
#' `so_stats::dagostino_pearson`.
#'
#' @param x Numeric vector of at least 8 finite observations.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_dagostino_pearson <- function(x) {
  raw <- rs_stats_dagostino_pearson(ensure_real_vec(x, "x"))
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Anderson-Darling Normality Test via StatOxide
#'
#' Performs the composite Anderson-Darling test of normality with Stephens
#' finite-sample adjustment via `so_stats::anderson_darling_normal`.
#'
#' @param x Numeric vector of finite observations.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_anderson_darling_normal <- function(x) {
  raw <- rs_stats_anderson_darling_normal(ensure_real_vec(x, "x"))
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' One-Sample Kolmogorov-Smirnov Goodness-of-Fit Test via StatOxide
#'
#' Evaluates the one-sample KS test against any continuous CDF function,
#' named R CDF (e.g. `"pnorm"`, `"pexp"`, `"punif"`), or precomputed
#' `cdf_values` via `so_stats::ks_1samp`.
#'
#' @param x Numeric vector of finite observations.
#' @param cdf Reference CDF function or distribution/CDF name (default `"pnorm"`).
#' @param ... Additional parameters forwarded to `cdf` (e.g. `mean`, `sd`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @param cdf_values Optional numeric vector of precomputed `F(x)` values in `[0, 1]`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_ks_1samp <- function(
  x,
  cdf = "pnorm",
  ...,
  alternative = c("two.sided", "less", "greater"),
  cdf_values = NULL
) {
  alternative <- match.arg(alternative)
  xv <- ensure_real_vec(x, "x")
  uv <- stats_resolve_cdf_values(xv, cdf, cdf_values, ...)
  raw <- rs_stats_ks_1samp(xv, uv, alternative)
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' One-Sample Cramer-von Mises Goodness-of-Fit Test via StatOxide
#'
#' Evaluates the one-sample Cramer-von Mises test against a continuous CDF
#' function, named CDF, or precomputed `cdf_values` via
#' `so_stats::cramer_von_mises_1samp`.
#'
#' @param x Numeric vector of finite observations.
#' @param cdf Reference CDF function or distribution/CDF name (default `"pnorm"`).
#' @param ... Additional parameters forwarded to `cdf`.
#' @param cdf_values Optional numeric vector of precomputed `F(x)` values in `[0, 1]`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_cramer_von_mises_1samp <- function(x, cdf = "pnorm", ..., cdf_values = NULL) {
  xv <- ensure_real_vec(x, "x")
  uv <- stats_resolve_cdf_values(xv, cdf, cdf_values, ...)
  raw <- rs_stats_cramer_von_mises_1samp(xv, uv)
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Two-Sample Cramer-von Mises Test via StatOxide
#'
#' Evaluates Anderson's two-sample Cramer-von Mises test via
#' `so_stats::cramer_von_mises_2samp`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_cramer_von_mises_2samp <- function(x, y) {
  raw <- rs_stats_cramer_von_mises_2samp(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y")
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' One-Way ANOVA F-Test via StatOxide
#'
#' Performs classical equal-variance one-way ANOVA across `k >= 2` groups via
#' `so_stats::anova_oneway`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_anova_oneway <- function(groups) {
  raw <- rs_stats_anova_oneway(stats_ensure_groups(groups, "groups"))
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Welch Heteroskedastic One-Way ANOVA via StatOxide
#'
#' Performs Welch's unequal-variance one-way ANOVA across `k >= 2` groups via
#' `so_stats::welch_anova`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_welch_anova <- function(groups) {
  raw <- rs_stats_welch_anova(stats_ensure_groups(groups, "groups"))
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Studentized Range Survival Function via StatOxide
#'
#' Computes the upper-tail probability `P(Q(k, df) > q)` of the Studentized
#' range distribution via `so_stats::studentized_range_sf`.
#'
#' @param q Numeric quantile.
#' @param k Integer number of groups (`k >= 2`).
#' @param df Positive degrees of freedom.
#' @returns Numeric scalar upper-tail survival probability.
#' @export
so_studentized_range_sf <- function(q, k, df) {
  rs_stats_studentized_range_sf(
    stats_as_double1(q, "q"),
    stats_as_int1(k, "k"),
    stats_as_double1(df, "df")
  )
}

#' Tukey-Kramer HSD Post-Hoc Comparisons via StatOxide
#'
#' Computes all-pairs Tukey-Kramer Honestly Significant Difference comparisons
#' and simultaneous confidence intervals via `so_stats::tukey_hsd`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @param alpha Family-wise significance level in `(0, 1)` (default `0.05`).
#' @returns A `data.frame` of pairwise comparisons (1-based `group_i`, `group_j`).
#' @export
so_tukey_hsd <- function(groups, alpha = 0.05) {
  raw <- rs_stats_tukey_hsd(
    stats_ensure_groups(groups, "groups"),
    stats_as_double1(alpha, "alpha")
  )
  as.data.frame(raw, stringsAsFactors = FALSE)
}

#' Games-Howell Heteroskedastic Post-Hoc Comparisons via StatOxide
#'
#' Computes all-pairs Games-Howell post-hoc comparisons using Welch-Satterthwaite
#' degrees of freedom via `so_stats::games_howell`.
#'
#' @param groups List of numeric vectors (at least 2 groups, each length >= 2).
#' @param alpha Family-wise significance level in `(0, 1)` (default `0.05`).
#' @returns A `data.frame` of pairwise comparisons (1-based `group_i`, `group_j`).
#' @export
so_games_howell <- function(groups, alpha = 0.05) {
  raw <- rs_stats_games_howell(
    stats_ensure_groups(groups, "groups"),
    stats_as_double1(alpha, "alpha")
  )
  as.data.frame(raw, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------
# Group 4: Nonparametric & Contingency Tests
# ---------------------------------------------------------------------------

#' Mann-Whitney U (Wilcoxon Rank-Sum) Test via StatOxide
#'
#' Performs the exact or tie-corrected asymptotic two-sample Mann-Whitney U test
#' via `so_stats::mann_whitney_u`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @param continuity Logical; apply continuity correction in asymptotic mode?
#'   Default `TRUE`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_mann_whitney_u <- function(
  x,
  y,
  alternative = c("two.sided", "less", "greater"),
  continuity = TRUE
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_mann_whitney_u(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative,
    isTRUE(continuity)
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Wilcoxon Signed-Rank Test via StatOxide
#'
#' Performs the one-sample or paired Wilcoxon signed-rank test supporting
#' `"wilcox"` and `"pratt"` zero-difference handling via
#' `so_stats::wilcoxon_signed_rank`.
#'
#' @param x Numeric vector of observations (or first paired sample).
#' @param y Optional numeric vector for paired differences `x - y`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @param zero_method Zero-difference method: `"wilcox"` (default) or `"pratt"`.
#' @param continuity Logical; apply continuity correction in asymptotic mode?
#'   Default `TRUE`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_wilcoxon_signed_rank <- function(
  x,
  y = NULL,
  alternative = c("two.sided", "less", "greater"),
  zero_method = "wilcox",
  continuity = TRUE
) {
  alternative <- match.arg(alternative)
  xv <- ensure_real_vec(x, "x")
  yv <- if (is.null(y)) NULL else ensure_real_vec(y, "y")
  dname <- if (is.null(y)) {
    deparse(substitute(x))
  } else {
    paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  }
  raw <- rs_stats_wilcoxon_signed_rank(
    xv,
    alternative,
    as.character(zero_method)[1L],
    isTRUE(continuity),
    yv
  )
  new_so_htest(raw, data_name = dname)
}

#' Kruskal-Wallis Rank-Sum Test via StatOxide
#'
#' Performs the tie-corrected Kruskal-Wallis k-sample rank test via
#' `so_stats::kruskal_wallis`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_kruskal_wallis <- function(groups) {
  raw <- rs_stats_kruskal_wallis(stats_ensure_groups(groups, "groups"))
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Friedman Repeated-Measures Rank Test via StatOxide
#'
#' Performs Friedman's rank test on an `n x k` block-by-treatment matrix via
#' `so_stats::friedman_test`.
#'
#' @param blocks Numeric `n x k` matrix with blocks in rows and `k >= 2` treatments in columns.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_friedman_test <- function(blocks) {
  raw <- rs_stats_friedman_test(ensure_real_matrix(blocks, "blocks"))
  new_so_htest(raw, data_name = deparse(substitute(blocks)))
}

#' Brunner-Munzel Stochastic Equality Test via StatOxide
#'
#' Performs the rank-based Brunner-Munzel test without assuming equal variances
#' or equal shapes via `so_stats::brunner_munzel`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_brunner_munzel <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_brunner_munzel(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Mood's Median Test via StatOxide
#'
#' Tests equality of group medians across `k >= 2` groups via
#' `so_stats::mood_median_test`.
#'
#' @param groups List of numeric vectors (at least 2 groups).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_mood_median_test <- function(groups) {
  raw <- rs_stats_mood_median_test(stats_ensure_groups(groups, "groups"))
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Exact One-Sample Sign Test via StatOxide
#'
#' Performs the exact binomial sign test for the population median via
#' `so_stats::sign_test`.
#'
#' @param x Numeric vector of observations.
#' @param median0 Hypothesized median (default `0`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_sign_test <- function(
  x,
  median0 = 0,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_sign_test(
    ensure_real_vec(x, "x"),
    stats_as_double1(median0, "median0"),
    alternative
  )
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Wald-Wolfowitz Runs Test of Randomness via StatOxide
#'
#' Tests randomness of observations above and below the sample median via
#' `so_stats::runs_test`.
#'
#' @param x Numeric vector of finite observations.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_runs_test <- function(x) {
  raw <- rs_stats_runs_test(ensure_real_vec(x, "x"))
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Pearson Chi-Squared Goodness-of-Fit Test via StatOxide
#'
#' Tests observed frequencies against uniform or supplied `expected` counts
#' via `so_stats::chi2_gof`.
#'
#' @param observed Numeric vector of non-negative observed frequencies.
#' @param expected Optional numeric vector of positive expected frequencies.
#' @param ddof Non-negative integer adjustment to degrees of freedom (default `0L`).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_chi2_gof <- function(observed, expected = NULL, ddof = 0L) {
  obs <- ensure_real_vec(observed, "observed")
  exp_v <- if (is.null(expected)) NULL else ensure_real_vec(expected, "expected")
  raw <- rs_stats_chi2_gof(obs, stats_as_int1(ddof, "ddof"), exp_v)
  new_so_htest(raw, data_name = deparse(substitute(observed)))
}

#' Two-Way Contingency Table Chi-Squared & G-Test via StatOxide
#'
#' Computes Pearson's chi-squared test (with optional Yates correction for 2x2),
#' likelihood-ratio G-test, expected cell frequencies, and Cramer's V via
#' `so_stats::chi2_contingency`.
#'
#' @param table Numeric or integer contingency matrix (`nrow >= 2`, `ncol >= 2`).
#' @param correction Logical; apply Yates continuity correction on 2x2 tables?
#'   Default `TRUE`.
#' @returns Named list with `pearson` (`so_htest`), `g_test` (`so_htest`),
#'   `expected` matrix, `nrows`, `ncols`, and `cramers_v`.
#' @export
so_chi2_contingency <- function(table, correction = TRUE) {
  dname <- deparse(substitute(table))
  mat <- ensure_real_matrix(table, "table")
  raw <- rs_stats_chi2_contingency(mat, isTRUE(correction))
  raw$pearson <- new_so_htest(raw$pearson, data_name = dname)
  raw$g_test <- new_so_htest(raw$g_test, data_name = dname)
  raw
}

#' Fisher's Exact Test for 2x2 Tables via StatOxide
#'
#' Performs the exact hypergeometric test on a 2x2 contingency table via
#' `so_stats::fisher_exact_2x2`.
#'
#' @param table Numeric or integer 2x2 contingency count matrix.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_fisher_exact_2x2 <- function(table, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_fisher_exact_2x2(ensure_real_matrix(table, "table"), alternative)
  new_so_htest(raw, data_name = deparse(substitute(table)))
}

#' McNemar Test for Paired 2x2 Contingency Tables via StatOxide
#'
#' Performs exact binomial or chi-squared McNemar's test on a 2x2 paired count
#' matrix via `so_stats::mcnemar_test`.
#'
#' @param table Numeric or integer 2x2 paired contingency count matrix.
#' @param exact Logical; use exact binomial test (`TRUE`, default) or asymptotic
#'   chi-squared (`FALSE`)?
#' @param continuity Logical; apply Edwards continuity correction when
#'   `exact = FALSE`? Default `TRUE`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_mcnemar_test <- function(table, exact = TRUE, continuity = TRUE) {
  raw <- rs_stats_mcnemar_test(
    ensure_real_matrix(table, "table"),
    isTRUE(exact),
    isTRUE(continuity)
  )
  new_so_htest(raw, data_name = deparse(substitute(table)))
}

#' Cochran's Q Test for Matched Binary Treatments via StatOxide
#'
#' Tests equal success probabilities across `k >= 2` matched binary treatments
#' via `so_stats::cochran_q`.
#'
#' @param binary_matrix Numeric, integer, or logical `n x k` binary (0/1) matrix.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_cochran_q <- function(binary_matrix) {
  dname <- deparse(substitute(binary_matrix))
  if (is.matrix(binary_matrix) && is.logical(binary_matrix)) {
    storage.mode(binary_matrix) <- "double"
  }
  raw <- rs_stats_cochran_q(ensure_real_matrix(binary_matrix, "binary_matrix"))
  new_so_htest(raw, data_name = dname)
}

#' Exact Binomial Test via StatOxide
#'
#' Performs the exact Binomial test with Clopper-Pearson 95% confidence interval
#' via `so_stats::binomial_test`.
#'
#' @param k Non-negative integer count of successes (`0 <= k <= n`).
#' @param n Positive integer count of trials.
#' @param p0 Hypothesized success probability in `[0, 1]` (default `0.5`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_binomial_test <- function(
  k,
  n,
  p0 = 0.5,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_binomial_test(
    stats_as_double1(k, "k"),
    stats_as_double1(n, "n"),
    stats_as_double1(p0, "p0"),
    alternative
  )
  new_so_htest(raw, data_name = sprintf("k = %s, n = %s", k, n))
}

# ---------------------------------------------------------------------------
# Group 5: Extended Tests
# ---------------------------------------------------------------------------

#' Ansari-Bradley Two-Sample Scale Test via StatOxide
#'
#' Performs the nonparametric Ansari-Bradley dispersion test via
#' `so_stats::ansari_bradley_test`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_ansari_bradley_test <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_ansari_bradley_test(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Mood Two-Sample Scale Test via StatOxide
#'
#' Performs Mood's rank-based dispersion test via `so_stats::mood_scale_test`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_mood_scale_test <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_mood_scale_test(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Epps-Singleton Two-Sample ECF Test via StatOxide
#'
#' Performs the Epps-Singleton empirical characteristic function test of
#' distributional equality via `so_stats::epps_singleton_2samp`.
#'
#' @param x Numeric vector of at least 5 observations.
#' @param y Numeric vector of at least 5 observations.
#' @param t Optional numeric vector of positive evaluation points (defaults to `c(0.4, 0.8)`).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_epps_singleton_2samp <- function(x, y, t = NULL) {
  tv <- if (is.null(t)) NULL else ensure_real_vec(t, "t")
  raw <- rs_stats_epps_singleton_2samp(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    tv
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Baumgartner-Weiss-Schindler (BWS) Two-Sample Test via StatOxide
#'
#' Performs the deterministic permutation BWS nonparametric test via
#' `so_stats::bws_test`.
#'
#' @param x Numeric vector of at least 2 observations.
#' @param y Numeric vector of at least 2 observations.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @param n_resamples Optional positive integer number of permutations (default `9999L` when `NULL`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_bws_test <- function(
  x,
  y,
  alternative = c("two.sided", "less", "greater"),
  n_resamples = NULL,
  seed = 42L
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_bws_test(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative,
    stats_as_int1(seed, "seed"),
    as_opt_int(n_resamples, "n_resamples")
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Scholz-Stephens k-Sample Anderson-Darling Test via StatOxide
#'
#' Performs the k-sample Anderson-Darling test for equality of `k >= 2`
#' distributions via `so_stats::anderson_ksamp`.
#'
#' @param groups List of numeric vectors (at least 2 groups, total N >= 4).
#' @param midrank Logical; use tie-adjusted midrank statistic (`TRUE`, default)
#'   or right-continuous version (`FALSE`)?
#' @returns Named list with `statistic`, `raw_statistic`, `critical_values`,
#'   `significance_levels`, and `p_value`.
#' @export
so_anderson_ksamp <- function(groups, midrank = TRUE) {
  rs_stats_anderson_ksamp(stats_ensure_groups(groups, "groups"), isTRUE(midrank))
}

#' Multi-Distribution Anderson-Darling Goodness-of-Fit Test via StatOxide
#'
#' Tests goodness-of-fit against `"normal"`, `"exponential"`, `"logistic"`,
#' `"gumbel_right"`, or `"gumbel_left"` distributions via
#' `so_stats::anderson_darling_test`.
#'
#' @param x Numeric vector of at least 3 finite observations.
#' @param dist Family name: `"normal"` (default), `"exponential"`, `"logistic"`,
#'   `"gumbel_right"`, or `"gumbel_left"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_anderson_darling_test <- function(x, dist = "normal") {
  raw <- rs_stats_anderson_darling_test(
    ensure_real_vec(x, "x"),
    as.character(dist)[1L]
  )
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Lilliefors Composite Goodness-of-Fit Test via StatOxide
#'
#' Performs Lilliefors' composite KS test for `"normal"` (`n >= 4`) or
#' `"exponential"` (`n >= 3`) distributions via `so_stats::lilliefors_test`.
#'
#' @param x Numeric vector of finite observations.
#' @param dist Family name: `"normal"` (default) or `"exponential"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_lilliefors_test <- function(x, dist = "normal") {
  raw <- rs_stats_lilliefors_test(
    ensure_real_vec(x, "x"),
    as.character(dist)[1L]
  )
  new_so_htest(raw, data_name = deparse(substitute(x)))
}

#' Dunnett Many-to-One Multiple Comparison Test via StatOxide
#'
#' Compares `k >= 1` treatment groups against a single `control` group using
#' exact equicorrelated multivariate-t quadrature via `so_stats::dunnett_test`.
#'
#' @param treatments List of numeric treatment group vectors (length >= 1).
#' @param control Numeric vector for the control group.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns Named list with `statistics`, `p_values`, `df`, `mean_diffs`,
#'   `pooled_std`, and `alternative`.
#' @export
so_dunnett_test <- function(
  treatments,
  control,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_dunnett_test(
    stats_ensure_groups(treatments, "treatments"),
    ensure_real_vec(control, "control"),
    alternative
  )
}

#' Somers' D Asymmetric Ordinal Association Test via StatOxide
#'
#' Computes Somers' D(Y | X) and asymptotic standard error via
#' `so_stats::somers_d`.
#'
#' @param x Numeric predictor vector.
#' @param y Numeric response vector matching `x`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_somers_d <- function(x, y, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_somers_d(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    alternative
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Chatterjee's Rank Correlation Coefficient (Xi) via StatOxide
#'
#' Computes Chatterjee's tie-aware rank correlation coefficient and asymptotic
#' independence test via `so_stats::chatterjee_xi`.
#'
#' @param x Numeric vector.
#' @param y Numeric vector matching `x`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_chatterjee_xi <- function(x, y) {
  raw <- rs_stats_chatterjee_xi(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y")
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

#' Sample Odds Ratio and Woolf CI for 2x2 Tables via StatOxide
#'
#' Computes the sample odds ratio, log-OR, Woolf SE, Wald z-test, and
#' `(1 - alpha)` confidence interval via `so_stats::odds_ratio_2x2`.
#'
#' @param table Numeric or integer 2x2 contingency count matrix.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `odds_ratio`, `log_odds_ratio`, `log_se`, `z_stat`,
#'   `p_value`, and `conf_int`.
#' @export
so_odds_ratio_2x2 <- function(table, alpha = 0.05) {
  rs_stats_odds_ratio_2x2(
    ensure_real_matrix(table, "table"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Sample Relative Risk and Katz CI for 2x2 Tables via StatOxide
#'
#' Computes relative risk, incidence proportions, Katz log-SE, Wald z-test,
#' and `(1 - alpha)` confidence interval via `so_stats::relative_risk_2x2`.
#'
#' @param exposed_cases Non-negative count of cases in the exposed group.
#' @param exposed_total Positive total count in the exposed group.
#' @param control_cases Non-negative count of cases in the control group.
#' @param control_total Positive total count in the control group.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `relative_risk`, `exposed_risk`, `control_risk`,
#'   `log_se`, `z_stat`, `p_value`, and `conf_int`.
#' @export
so_relative_risk_2x2 <- function(
  exposed_cases,
  exposed_total,
  control_cases,
  control_total,
  alpha = 0.05
) {
  rs_stats_relative_risk_2x2(
    stats_as_double1(exposed_cases, "exposed_cases"),
    stats_as_double1(exposed_total, "exposed_total"),
    stats_as_double1(control_cases, "control_cases"),
    stats_as_double1(control_total, "control_total"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Binomial Proportion Confidence Interval via StatOxide
#'
#' Computes a `(1 - alpha)` binomial proportion confidence interval using
#' `"wilson"`, `"normal"`, `"agresti_coull"`, `"beta"`, or `"jeffreys"` via
#' `so_stats::proportion_confint`.
#'
#' @param count Non-negative integer count of successes (`0 <= count <= nobs`).
#' @param nobs Positive integer count of trials.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param method Method: `"wilson"` (default), `"normal"`, `"agresti_coull"`,
#'   `"beta"`, or `"jeffreys"`.
#' @returns Named list with `lower`, `upper`, and `level`.
#' @export
so_proportion_confint <- function(count, nobs, alpha = 0.05, method = "wilson") {
  rs_stats_proportion_confint(
    stats_as_double1(count, "count"),
    stats_as_double1(nobs, "nobs"),
    stats_as_double1(alpha, "alpha"),
    as.character(method)[1L]
  )
}

#' One- or Two-Sample Proportions Z-Test via StatOxide
#'
#' Performs the asymptotic normal z-test for one (`length == 1`) or two
#' (`length == 2`) binomial proportions via `so_stats::proportions_ztest`.
#'
#' @param count Non-negative integer or numeric vector of length 1 or 2.
#' @param nobs Positive integer or numeric vector of trial counts matching `count`.
#' @param value Null proportion `p0` (required for 1-sample) or null difference
#'   (default `0.0` when `NULL` for 2-sample).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_proportions_ztest <- function(
  count,
  nobs,
  value = NULL,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_proportions_ztest(
    count,
    nobs,
    alternative,
    stats_as_opt_double1(value, "value")
  )
  new_so_htest(raw, data_name = paste(deparse(substitute(count)), "out of", deparse(substitute(nobs))))
}

#' Two One-Sided Tests (TOST) for Equivalence via StatOxide
#'
#' Tests mean equivalence `low < mean(x) - mean(y) < high` using Welch or
#' pooled Student t-tests via `so_stats::tost_ind`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param low Lower equivalence margin (`low < high`).
#' @param high Upper equivalence margin (`low < high`).
#' @param equal_var Logical; assume equal variances (`FALSE` = Welch default)?
#' @returns Named list with overall `p_value`, `lower_test` (`so_htest`),
#'   `upper_test` (`so_htest`), `mean_diff`, `low`, and `high`.
#' @export
so_tost_ind <- function(x, y, low, high, equal_var = FALSE) {
  dname <- paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  raw <- rs_stats_tost_ind(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    stats_as_double1(low, "low"),
    stats_as_double1(high, "high"),
    isTRUE(equal_var)
  )
  raw$lower_test <- new_so_htest(raw$lower_test, data_name = dname)
  raw$upper_test <- new_so_htest(raw$upper_test, data_name = dname)
  raw
}

# ---------------------------------------------------------------------------
# Group 6: Inter-Rater Agreement & Meta-Analysis
# ---------------------------------------------------------------------------

#' Cohen's Kappa Inter-Rater Agreement via StatOxide
#'
#' Computes unweighted, linear-weighted, or quadratic-weighted Cohen's kappa
#' and Fleiss-Cohen-Everitt asymptotic inference via `so_stats::cohens_kappa`.
#'
#' @param table Square `k x k` (`k >= 2`) contingency matrix of non-negative counts.
#' @param weights Weighting scheme: `"unweighted"` (default), `"linear"`, or
#'   `"quadratic"`.
#' @returns Named list with `kappa`, `std_error`, `std_error_null`, `z_stat`,
#'   `p_value`, `observed_agreement`, `expected_agreement`, `kappa_max`, and `conf_int`.
#' @export
so_cohens_kappa <- function(table, weights = "unweighted") {
  rs_stats_cohens_kappa(
    ensure_real_matrix(table, "table"),
    as.character(weights)[1L]
  )
}

#' Fleiss' Multi-Rater Kappa via StatOxide
#'
#' Computes Fleiss' kappa for multiple raters scoring subjects into `k >= 2`
#' categories via `so_stats::fleiss_kappa`.
#'
#' @param ratings Numeric `n_subjects x n_categories` matrix of rater counts per subject.
#' @returns Named list with `kappa`, `std_error`, `std_error_null`, `z_stat`,
#'   `p_value`, `observed_agreement`, `expected_agreement`, `kappa_max`, and `conf_int`.
#' @export
so_fleiss_kappa <- function(ratings) {
  rs_stats_fleiss_kappa(ensure_real_matrix(ratings, "ratings"))
}

#' Fixed- and Random-Effects Meta-Analysis via StatOxide
#'
#' Pools study-level effect estimates and sampling variances under `"fixed"`,
#' DerSimonian-Laird (`"dl"`), Paule-Mandel (`"pm"`), or `"reml"` estimators
#' via `so_stats::meta_analysis`.
#'
#' @param effects Numeric vector of study effect estimates.
#' @param variances Numeric vector of strictly positive within-study variances.
#' @param method Estimator: `"dl"` (default), `"fixed"`, `"pm"`, or `"reml"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `effect`, `std_error`, `z_stat`, `p_value`,
#'   `conf_int`, `tau2`, `q_stat`, `q_df`, `q_p_value`, `i2`, `h2`, `weights`, and `method`.
#' @export
so_meta_analysis <- function(effects, variances, method = "dl", alpha = 0.05) {
  rs_stats_meta_analysis(
    ensure_real_vec(effects, "effects"),
    ensure_real_vec(variances, "variances"),
    as.character(method)[1L],
    stats_as_double1(alpha, "alpha")
  )
}

# ---------------------------------------------------------------------------
# Group 7: Multiple Testing
# ---------------------------------------------------------------------------

#' Multiple-Testing P-Value Adjustment via StatOxide
#'
#' Adjusts raw p-values using FWER (`"bonferroni"`, `"sidak"`, `"holm"`,
#' `"holm_sidak"`, `"hochberg"`, `"hommel"`) or FDR (`"bh"`, `"by"`,
#' `"storey"`) procedures via `so_stats::adjust_pvalues`.
#'
#' @param pvalues Numeric vector of raw p-values in `[0, 1]`.
#' @param method Procedure name: `"bh"` (default), `"bonferroni"`, `"sidak"`,
#'   `"holm"`, `"holm_sidak"`, `"hochberg"`, `"hommel"`, `"by"`, or `"storey"`.
#' @param alpha Nominal FWER/FDR significance level in `(0, 1)` (default `0.05`).
#' @param lambda Optional tuning threshold in `(0, 1)` for `method = "storey"`
#'   (default `0.5` when `NULL`).
#' @returns Named list with `method`, `alpha`, `adjusted_pvalues`, `rejected`,
#'   and `pi0_hat`.
#' @export
so_adjust_pvalues <- function(pvalues, method = "bh", alpha = 0.05, lambda = NULL) {
  rs_stats_adjust_pvalues(
    ensure_real_vec(pvalues, "pvalues"),
    stats_as_double1(alpha, "alpha"),
    as.character(method)[1L],
    stats_as_opt_double1(lambda, "lambda")
  )
}

#' 106-Bit Double-Double Multiple-Testing P-Value Adjustment via StatOxide
#'
#' Adjusts raw p-values using pure-Rust, non-FMA 106-bit double-double arithmetic
#' for deterministic boundary decisions across `"bh"`, `"by"`, `"bonferroni"`,
#' `"holm"`, `"hochberg"`, `"hommel"`, and `"storey"`, via
#' `so_stats::adjust_pvalues_dd`.
#'
#' @param pvalues Numeric vector of raw p-values in `[0, 1]`.
#' @param method Procedure name: `"bh"` (default), `"by"`, `"bonferroni"`,
#'   `"holm"`, `"hochberg"`, `"hommel"`, or `"storey"`.
#' @param alpha Nominal FWER/FDR significance level in `(0, 1)` (default `0.05`).
#' @param lambda Optional tuning threshold in `(0, 1)` for `method = "storey"`
#'   (default `0.5` when `NULL`).
#' @returns Named list with `method`, `alpha`, `adjusted_pvalues`, `rejected`,
#'   and `pi0_hat`.
#' @export
so_adjust_pvalues_dd <- function(pvalues, method = "bh", alpha = 0.05, lambda = NULL) {
  rs_stats_adjust_pvalues_dd(
    ensure_real_vec(pvalues, "pvalues"),
    stats_as_double1(alpha, "alpha"),
    as.character(method)[1L],
    stats_as_opt_double1(lambda, "lambda")
  )
}

#' Romano-Wolf Stepdown FWER P-Value Adjustment via StatOxide
#'
#' Computes correlation-aware Romano-Wolf stepdown adjusted p-values from
#' observed statistics `t_obs` and `B x S` null bootstrap/permutation matrix
#' `t_boot` via `so_stats::romano_wolf_stepdown`.
#'
#' @param t_obs Numeric vector of `S` observed test statistics.
#' @param t_boot Numeric `B x S` matrix of null bootstrap/permutation statistics.
#' @returns Numeric vector of `S` Romano-Wolf FWER-adjusted p-values.
#' @export
so_romano_wolf_stepdown <- function(t_obs, t_boot) {
  rs_stats_romano_wolf_stepdown(
    ensure_real_vec(t_obs, "t_obs"),
    ensure_real_matrix(t_boot, "t_boot")
  )
}

# ---------------------------------------------------------------------------
# Group 8: Entropy & Power Transforms
# ---------------------------------------------------------------------------

#' Discrete Shannon Entropy and KL Divergence via StatOxide
#'
#' Computes Shannon entropy `H(pk)` or Kullback-Leibler divergence `KL(pk || qk)`
#' via `so_stats::shannon_entropy`.
#'
#' @param pk Numeric vector of non-negative probabilities or weights.
#' @param qk Optional numeric vector of reference weights matching `pk`.
#' @param base Optional positive logarithm base (`!= 1`; natural log if `NULL`).
#' @returns Numeric scalar entropy or KL divergence.
#' @export
so_shannon_entropy <- function(pk, qk = NULL, base = NULL) {
  qv <- if (is.null(qk)) NULL else ensure_real_vec(qk, "qk")
  rs_stats_shannon_entropy(
    ensure_real_vec(pk, "pk"),
    qv,
    stats_as_opt_double1(base, "base")
  )
}

#' Continuous Differential Entropy via StatOxide
#'
#' Estimates continuous differential entropy using `"ebrahimi"`, `"vasicek"`,
#' `"van_es"`, or `"correa"` spacing estimators via
#' `so_stats::differential_entropy`.
#'
#' @param x Numeric vector of continuous observations.
#' @param method Estimator: `"ebrahimi"` (default), `"vasicek"`, `"van_es"`,
#'   or `"correa"`.
#' @param window_length Optional positive integer spacing window (heuristic if `NULL`).
#' @param base Optional positive logarithm base (`!= 1`; natural log if `NULL`).
#' @returns Numeric scalar differential entropy estimate.
#' @export
so_differential_entropy <- function(x, method = "ebrahimi", window_length = NULL, base = NULL) {
  rs_stats_differential_entropy(
    ensure_real_vec(x, "x"),
    as.character(method)[1L],
    as_opt_int(window_length, "window_length"),
    stats_as_opt_double1(base, "base")
  )
}

#' Box-Cox Profile Log-Likelihood via StatOxide
#'
#' Evaluates the Box-Cox profile log-likelihood at power exponent `lambda` for
#' strictly positive data via `so_stats::boxcox_llf`.
#'
#' @param x Numeric vector of strictly positive observations (`length >= 2`).
#' @param lambda Numeric scalar power exponent.
#' @returns Numeric scalar profile log-likelihood.
#' @export
so_boxcox_llf <- function(x, lambda) {
  rs_stats_boxcox_llf(
    ensure_real_vec(x, "x"),
    stats_as_double1(lambda, "lambda")
  )
}

#' Box-Cox Power Transformation via StatOxide
#'
#' Applies the Box-Cox transformation at a fixed `lambda` or at the profile-MLE
#' `lambda`, optionally returning a `(1 - alpha)` profile-likelihood confidence
#' interval via `so_stats::boxcox_transform`.
#'
#' @param x Numeric vector of strictly positive observations (`length >= 2`).
#' @param lambda Optional fixed power exponent (estimated via MLE if `NULL`).
#' @param alpha Optional significance level in `(0, 1)` for a profile-likelihood CI.
#' @returns Named list with `transformed`, `lambda`, `max_log_likelihood`, and `conf_int`.
#' @export
so_boxcox_transform <- function(x, lambda = NULL, alpha = NULL) {
  rs_stats_boxcox_transform(
    ensure_real_vec(x, "x"),
    stats_as_opt_double1(lambda, "lambda"),
    stats_as_opt_double1(alpha, "alpha")
  )
}

#' Yeo-Johnson Profile Log-Likelihood via StatOxide
#'
#' Evaluates the Yeo-Johnson profile log-likelihood at power exponent `lambda`
#' on arbitrary real-valued data via `so_stats::yeojohnson_llf`.
#'
#' @param x Numeric vector of real observations (`length >= 2`).
#' @param lambda Numeric scalar power exponent.
#' @returns Numeric scalar profile log-likelihood.
#' @export
so_yeojohnson_llf <- function(x, lambda) {
  rs_stats_yeojohnson_llf(
    ensure_real_vec(x, "x"),
    stats_as_double1(lambda, "lambda")
  )
}

#' Yeo-Johnson Power Transformation via StatOxide
#'
#' Applies the Yeo-Johnson transformation on arbitrary real-valued data at a
#' fixed or MLE `lambda` via `so_stats::yeojohnson_transform`.
#'
#' @param x Numeric vector of real observations (`length >= 2`).
#' @param lambda Optional fixed power exponent (estimated via MLE if `NULL`).
#' @returns Named list with `transformed`, `lambda`, `max_log_likelihood`, and `conf_int`.
#' @export
so_yeojohnson_transform <- function(x, lambda = NULL) {
  rs_stats_yeojohnson_transform(
    ensure_real_vec(x, "x"),
    stats_as_opt_double1(lambda, "lambda")
  )
}

# ---------------------------------------------------------------------------
# Group 9: Resampling
# ---------------------------------------------------------------------------

#' Deterministic Nonparametric Bootstrap Confidence Interval via StatOxide
#'
#' Runs Rayon-parallel, bitwise-reproducible bootstrap confidence intervals
#' (`"bca"`, `"percentile"`, `"basic"`, or `"studentized"`) for built-in pure
#' Rust statistics via `so_stats::bootstrap_ci`.
#'
#' @param data Numeric vector of at least 2 finite observations.
#' @param statistic Built-in statistic name: `"mean"` (default), `"median"`,
#'   `"sd"`, `"variance"`, `"iqr"`, `"mad"`, `"trimmed_mean"`, `"skewness"`,
#'   or `"kurtosis"`.
#' @param n_boot Integer number of bootstrap replicates (`>= 10`, default `2000L`).
#' @param confidence_level Confidence level in `(0, 1)` (default `0.95`).
#' @param method Interval method: `"bca"` (default), `"percentile"`, `"basic"`,
#'   or `"studentized"`.
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @param trim Optional tail trim proportion when `statistic = "trimmed_mean"` (default `0.1`).
#' @returns Named list with `estimate`, `bias`, `std_error`, `conf_int`,
#'   `method`, `n_boot`, and `replicates`.
#' @export
so_bootstrap_ci <- function(
  data,
  statistic = "mean",
  n_boot = 2000L,
  confidence_level = 0.95,
  method = "bca",
  seed = 42L,
  trim = NULL
) {
  rs_stats_bootstrap_ci(
    ensure_real_vec(data, "data"),
    as.character(statistic)[1L],
    stats_as_int1(n_boot, "n_boot"),
    stats_as_double1(confidence_level, "confidence_level"),
    as.character(method)[1L],
    stats_as_int1(seed, "seed"),
    stats_as_opt_double1(trim, "trim")
  )
}

#' Delete-1 Quenouille-Tukey Jackknife via StatOxide
#'
#' Computes leave-one-out jackknife bias, bias-corrected estimate, standard
#' error, leave-one-out replicates, and Tukey pseudo-values via
#' `so_stats::jackknife`.
#'
#' @param data Numeric vector of at least 2 finite observations.
#' @param statistic Built-in statistic name: `"mean"` (default), `"median"`,
#'   `"sd"`, `"variance"`, `"iqr"`, `"mad"`, `"trimmed_mean"`, `"skewness"`,
#'   or `"kurtosis"`.
#' @param trim Optional tail trim proportion when `statistic = "trimmed_mean"` (default `0.1`).
#' @returns Named list with `estimate`, `bias`, `bias_corrected_estimate`,
#'   `std_error`, `leave_one_out`, and `pseudo_values`.
#' @export
so_jackknife <- function(data, statistic = "mean", trim = NULL) {
  rs_stats_jackknife(
    ensure_real_vec(data, "data"),
    as.character(statistic)[1L],
    stats_as_opt_double1(trim, "trim")
  )
}

#' Deterministic Permutation Hypothesis Test via StatOxide
#'
#' Performs a two-sample difference-in-means (`"two_sample"`), paired sign-flip
#' (`"paired"`), or Pearson correlation (`"correlation"`) permutation test via
#' `so_stats::permutation_test`.
#'
#' @param x Numeric vector for sample 1.
#' @param y Numeric vector for sample 2.
#' @param kind Test kind: `"two_sample"` (default), `"paired"`, or `"correlation"`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @param n_perm Positive integer number of permutations (default `1000L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_permutation_test <- function(
  x,
  y,
  kind = "two_sample",
  alternative = c("two.sided", "less", "greater"),
  n_perm = 1000L,
  seed = 42L
) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_permutation_test(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    as.character(kind)[1L],
    alternative,
    stats_as_int1(n_perm, "n_perm"),
    stats_as_int1(seed, "seed")
  )
  new_so_htest(
    raw,
    data_name = paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  )
}

# ---------------------------------------------------------------------------
# Group 10: Online Experiments, Power Analysis & Sequential Testing
# ---------------------------------------------------------------------------

#' Two-Sided Wald Z-Test Statistical Power via StatOxide
#'
#' Computes two-sided Wald z-test power for true effect `effect` and standard
#' error `se` at level `alpha` via `so_stats::statistical_power`.
#'
#' @param effect Numeric scalar true effect size.
#' @param se Positive scalar standard error.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Numeric scalar power in `[alpha, 1]`.
#' @export
so_statistical_power <- function(effect, se, alpha = 0.05) {
  rs_stats_statistical_power(
    stats_as_double1(effect, "effect"),
    stats_as_double1(se, "se"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Exact Power for Balanced Two-Sample t-Test via StatOxide
#'
#' Computes exact noncentral-t power for a balanced two-sample t-test via
#' `so_stats::power_two_sample_mean`.
#'
#' @param n_per_group Integer sample size per arm (`>= 2`).
#' @param delta Numeric mean difference.
#' @param sigma Positive common standard deviation (default `1`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns Numeric scalar power.
#' @export
so_power_two_sample_mean <- function(
  n_per_group,
  delta,
  sigma = 1,
  alpha = 0.05,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_power_two_sample_mean(
    stats_as_int1(n_per_group, "n_per_group"),
    stats_as_double1(delta, "delta"),
    stats_as_double1(sigma, "sigma"),
    stats_as_double1(alpha, "alpha"),
    alternative
  )
}

#' Required Per-Group Sample Size for Two-Sample t-Test via StatOxide
#'
#' Finds minimum per-arm sample size achieving target `power` via exact
#' noncentral-t search in `so_stats::sample_size_two_sample_mean`.
#'
#' @param delta Non-zero mean difference.
#' @param sigma Positive common standard deviation (default `1`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(alpha, 1)` (default `0.8`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns Integer minimum sample size per group.
#' @export
so_sample_size_two_sample_mean <- function(
  delta,
  sigma = 1,
  alpha = 0.05,
  power = 0.8,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_sample_size_two_sample_mean(
    stats_as_double1(delta, "delta"),
    stats_as_double1(sigma, "sigma"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power"),
    alternative
  )
}

#' Power for Balanced Two-Proportion Z-Test via StatOxide
#'
#' Computes normal-approximation power comparing proportions `p1` and `p2` via
#' `so_stats::power_two_proportions`.
#'
#' @param n_per_group Positive integer sample size per arm.
#' @param p1 Proportion in group 1 in `(0, 1)`.
#' @param p2 Proportion in group 2 in `(0, 1)`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns Numeric scalar power.
#' @export
so_power_two_proportions <- function(
  n_per_group,
  p1,
  p2,
  alpha = 0.05,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_power_two_proportions(
    stats_as_int1(n_per_group, "n_per_group"),
    stats_as_double1(p1, "p1"),
    stats_as_double1(p2, "p2"),
    stats_as_double1(alpha, "alpha"),
    alternative
  )
}

#' Required Per-Group Sample Size for Two-Proportion Test via StatOxide
#'
#' Finds minimum per-arm sample size comparing `p1` vs `p2` at target `power`
#' via `so_stats::sample_size_two_proportions`.
#'
#' @param p1 Proportion in group 1 in `(0, 1)`.
#' @param p2 Proportion in group 2 in `(0, 1)` (`p2 != p1`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(alpha, 1)` (default `0.8`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns Integer minimum sample size per group.
#' @export
so_sample_size_two_proportions <- function(
  p1,
  p2,
  alpha = 0.05,
  power = 0.8,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_sample_size_two_proportions(
    stats_as_double1(p1, "p1"),
    stats_as_double1(p2, "p2"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power"),
    alternative
  )
}

#' Schoenfeld Log-Rank Survival Trial Sample Size via StatOxide
#'
#' Computes required failure events and arm sample sizes for a two-sided
#' log-rank survival trial via `so_stats::sample_size_log_rank`.
#'
#' @param hazard_ratio Positive target hazard ratio (`!= 1.0`).
#' @param alpha Two-sided significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(alpha, 1)` (default `0.8`).
#' @param allocation_ratio Positive allocation ratio `n_treatment / n_control` (default `1.0`).
#' @param event_prob Overall probability of observing an event in `(0, 1]` (default `1.0`).
#' @returns Named list with `required_events`, `total_sample_size`,
#'   `n_treatment`, and `n_control`.
#' @export
so_sample_size_log_rank <- function(
  hazard_ratio,
  alpha = 0.05,
  power = 0.8,
  allocation_ratio = 1.0,
  event_prob = 1.0
) {
  rs_stats_sample_size_log_rank(
    stats_as_double1(hazard_ratio, "hazard_ratio"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power"),
    stats_as_double1(allocation_ratio, "allocation_ratio"),
    stats_as_double1(event_prob, "event_prob")
  )
}

#' CUPED Covariate-Adjusted A/B Test via StatOxide
#'
#' Performs Deng et al. (2013) univariate CUPED variance-reduced A/B testing
#' via `so_stats::cuped_ab_test`.
#'
#' @param y_ctrl Numeric vector of control outcomes.
#' @param x_ctrl Numeric vector of control pre-experiment covariates.
#' @param y_trt Numeric vector of treatment outcomes.
#' @param x_trt Numeric vector of treatment pre-experiment covariates.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `theta`, `ate`, `std_error`, `raw_ate`,
#'   `raw_std_error`, `variance_reduction_pct`, and `test` (`so_htest`).
#' @export
so_cuped_ab_test <- function(y_ctrl, x_ctrl, y_trt, x_trt, alpha = 0.05) {
  raw <- rs_stats_cuped_ab_test(
    ensure_real_vec(y_ctrl, "y_ctrl"),
    ensure_real_vec(x_ctrl, "x_ctrl"),
    ensure_real_vec(y_trt, "y_trt"),
    ensure_real_vec(x_trt, "x_trt"),
    stats_as_double1(alpha, "alpha")
  )
  raw$test <- new_so_htest(raw$test, data_name = "CUPED A/B test")
  raw
}

#' Lin (2013) Multivariate CUPAC A/B Test via StatOxide
#'
#' Performs Lin's fully interacted covariate-adjusted A/B test with HC2
#' leverage-adjusted robust standard errors via `so_stats::cupac_lin_ab_test`.
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Logical or binary (0/1) treatment indicator vector of length `n`.
#' @param covariates Numeric `n x p` matrix (or length-`n` vector) of covariates.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `theta`, `ate`, `std_error`, `raw_ate`,
#'   `raw_std_error`, `variance_reduction_pct`, and `test` (`so_htest`).
#' @export
so_cupac_lin_ab_test <- function(y, treat, covariates, alpha = 0.05) {
  cov_mat <- if (is.matrix(covariates)) {
    ensure_real_matrix(covariates, "covariates")
  } else {
    matrix(ensure_real_vec(covariates, "covariates"), ncol = 1L)
  }
  raw <- rs_stats_cupac_lin_ab_test(
    ensure_real_vec(y, "y"),
    treat,
    cov_mat,
    stats_as_double1(alpha, "alpha")
  )
  raw$test <- new_so_htest(raw$test, data_name = "CUPAC Lin A/B test")
  raw
}

#' Clustered Delta-Method Ratio Metric A/B Test via StatOxide
#'
#' Compares user-level ratio metrics (`mean(num) / mean(den)`) across treatment
#' and control arms via `so_stats::ratio_metric_ab_test`.
#'
#' @param num_ctrl Numeric vector of control numerators.
#' @param den_ctrl Numeric vector of control denominators.
#' @param num_trt Numeric vector of treatment numerators.
#' @param den_trt Numeric vector of treatment denominators.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `ratio_ctrl`, `ratio_trt`, `diff`, `rel_lift`,
#'   `std_error`, and `test` (`so_htest`).
#' @export
so_ratio_metric_ab_test <- function(num_ctrl, den_ctrl, num_trt, den_trt, alpha = 0.05) {
  raw <- rs_stats_ratio_metric_ab_test(
    ensure_real_vec(num_ctrl, "num_ctrl"),
    ensure_real_vec(den_ctrl, "den_ctrl"),
    ensure_real_vec(num_trt, "num_trt"),
    ensure_real_vec(den_trt, "den_trt"),
    stats_as_double1(alpha, "alpha")
  )
  raw$test <- new_so_htest(raw$test, data_name = "Ratio metric A/B test")
  raw
}

#' Always-Valid Gaussian Mixture SPRT (mSPRT) via StatOxide
#'
#' Computes Johari et al. Gaussian mixture likelihood ratio, anytime-valid
#' p-value, and always-valid confidence sequence via `so_stats::msprt_normal`.
#'
#' @param diff_mean Observed sample mean difference.
#' @param diff_var Positive per-observation difference variance.
#' @param n Positive integer sample size.
#' @param tau_sq Positive Gaussian mixing prior variance.
#' @param alpha Anytime-valid Type-I error bound in `(0, 1)` (default `0.05`).
#' @returns Named list with `n`, `diff_mean`, `likelihood_ratio`,
#'   `always_valid_p`, `rejected`, and `conf_seq`.
#' @export
so_msprt_normal <- function(diff_mean, diff_var, n, tau_sq, alpha = 0.05) {
  rs_stats_msprt_normal(
    stats_as_double1(diff_mean, "diff_mean"),
    stats_as_double1(diff_var, "diff_var"),
    stats_as_int1(n, "n"),
    stats_as_double1(tau_sq, "tau_sq"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Sequential Gaussian mSPRT Stream via StatOxide
#'
#' Evaluates the Gaussian mSPRT sequentially across a stream of difference
#' observations via `so_stats::msprt_stream`.
#'
#' @param diffs Numeric vector of sequential difference observations.
#' @param sigma_sq Positive per-observation variance.
#' @param tau_sq Positive Gaussian mixing prior variance.
#' @param alpha Anytime-valid Type-I error bound in `(0, 1)` (default `0.05`).
#' @returns A `data.frame` with columns `n`, `diff_mean`, `likelihood_ratio`,
#'   `always_valid_p`, `rejected`, `conf_low`, and `conf_high`.
#' @export
so_msprt_stream <- function(diffs, sigma_sq, tau_sq, alpha = 0.05) {
  raw <- rs_stats_msprt_stream(
    ensure_real_vec(diffs, "diffs"),
    stats_as_double1(sigma_sq, "sigma_sq"),
    stats_as_double1(tau_sq, "tau_sq"),
    stats_as_double1(alpha, "alpha")
  )
  as.data.frame(raw, stringsAsFactors = FALSE)
}

#' Lan-DeMets Group-Sequential Critical Z-Bounds via StatOxide
#'
#' Computes exact two-sided group-sequential boundaries under O'Brien-Fleming
#' or Pocock alpha-spending via `so_stats::group_sequential_bounds`.
#'
#' @param info_fracs Strictly increasing numeric vector of information fractions in `(0, 1]`.
#' @param alpha Overall two-sided Type-I error in `(0, 1)` (default `0.05`).
#' @param spending Alpha-spending function: `"obrien_fleming"` (default) or `"pocock"`.
#' @returns A `data.frame` with columns `stage`, `info_frac`, `alpha_spent`,
#'   `incremental_alpha`, `z_bound`, and `nominal_p`.
#' @export
so_group_sequential_bounds <- function(info_fracs, alpha = 0.05, spending = "obrien_fleming") {
  raw <- rs_stats_group_sequential_bounds(
    ensure_real_vec(info_fracs, "info_fracs"),
    stats_as_double1(alpha, "alpha"),
    as.character(spending)[1L]
  )
  as.data.frame(raw, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------
# Group 11: Distribution-Free Conformal Prediction
# ---------------------------------------------------------------------------

#' Split Conformal Regression Intervals via StatOxide
#'
#' Computes finite-sample valid split conformal prediction intervals via
#' `so_stats::split_conformal_regression`.
#'
#' @param cal_y Numeric vector of calibration targets.
#' @param cal_pred Numeric vector of calibration point predictions.
#' @param test_pred Numeric vector of test point predictions.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, and `mean_width`.
#' @export
so_split_conformal_regression <- function(cal_y, cal_pred, test_pred, alpha = 0.1) {
  rs_stats_split_conformal_regression(
    ensure_real_vec(cal_y, "cal_y"),
    ensure_real_vec(cal_pred, "cal_pred"),
    ensure_real_vec(test_pred, "test_pred"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Conformalized Quantile Regression (CQR) Intervals via StatOxide
#'
#' Calibrates lower and upper quantile regression predictions for finite-sample
#' marginal coverage via `so_stats::cqr_intervals`.
#'
#' @param cal_y Numeric vector of calibration targets.
#' @param cal_q_lo Numeric vector of calibration lower quantile predictions.
#' @param cal_q_hi Numeric vector of calibration upper quantile predictions.
#' @param test_q_lo Numeric vector of test lower quantile predictions.
#' @param test_q_hi Numeric vector of test upper quantile predictions.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, and `mean_width`.
#' @export
so_cqr_intervals <- function(cal_y, cal_q_lo, cal_q_hi, test_q_lo, test_q_hi, alpha = 0.1) {
  rs_stats_cqr_intervals(
    ensure_real_vec(cal_y, "cal_y"),
    ensure_real_vec(cal_q_lo, "cal_q_lo"),
    ensure_real_vec(cal_q_hi, "cal_q_hi"),
    ensure_real_vec(test_q_lo, "test_q_lo"),
    ensure_real_vec(test_q_hi, "test_q_hi"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Jackknife+ Conformal Prediction Intervals via StatOxide
#'
#' Computes Jackknife+ prediction intervals from leave-one-out residuals and
#' leave-one-out test prediction matrix via `so_stats::jackknife_plus_intervals`.
#'
#' @param loo_residuals Numeric vector of `n` non-negative LOO absolute residuals.
#' @param loo_test_preds Numeric `m x n` matrix where entry `(j, i)` is the
#'   prediction on test point `j` from the model omitting training point `i`.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, and `mean_width`.
#' @export
so_jackknife_plus_intervals <- function(loo_residuals, loo_test_preds, alpha = 0.1) {
  rs_stats_jackknife_plus_intervals(
    ensure_real_vec(loo_residuals, "loo_residuals"),
    ensure_real_matrix(loo_test_preds, "loo_test_preds"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Adaptive Prediction Sets (APS) for Multi-Class Classification via StatOxide
#'
#' Computes conservative or randomized finite-sample Adaptive Prediction Sets
#' via `so_stats::adaptive_prediction_sets`.
#'
#' @param cal_probs Numeric `n_cal x K` calibration class probability matrix.
#' @param cal_labels Non-negative 0-based integer class labels in `0..(K - 1)`.
#' @param test_probs Numeric `n_test x K` test class probability matrix.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @param randomized Logical; apply randomized boundary smoothing? Default `FALSE`.
#' @param seed Optional non-negative integer RNG seed used when `randomized = TRUE` (default `42L`).
#' @returns Named list with `sets` (list of 0-based integer vectors), `quantile`,
#'   `alpha`, `randomized`, and `mean_set_size`.
#' @export
so_adaptive_prediction_sets <- function(
  cal_probs,
  cal_labels,
  test_probs,
  alpha = 0.1,
  randomized = FALSE,
  seed = 42L
) {
  rs_stats_adaptive_prediction_sets(
    ensure_real_matrix(cal_probs, "cal_probs"),
    cal_labels,
    ensure_real_matrix(test_probs, "test_probs"),
    stats_as_double1(alpha, "alpha"),
    isTRUE(randomized),
    as_opt_int(seed, "seed")
  )
}

# ---------------------------------------------------------------------------
# Group 12: Kernel Density Estimation (`Kde1d`, `KdeNd`)
# ---------------------------------------------------------------------------

#' Univariate Kernel Density Estimation (Exact & FFT) via StatOxide
#'
#' Fits a 1D kernel density estimator supporting 6 kernels (`"gaussian"`,
#' `"epanechnikov"`, `"triangular"`, `"biweight"`, `"cosine"`, `"uniform"`)
#' and 4 bandwidth rules (`"silverman"`, `"scott"`, `"sheather_jones"`, or a
#' positive numeric bandwidth) via `so_stats::Kde1d`.
#'
#' @param x Numeric vector of finite observations.
#' @param kernel Kernel name: `"gaussian"` (default), `"epanechnikov"`,
#'   `"triangular"`, `"biweight"`, `"cosine"`, or `"uniform"`.
#' @param bw Bandwidth rule (`"silverman"`, `"scott"`, `"sheather_jones"`) or
#'   a single strictly positive numeric bandwidth.
#' @param grid Optional numeric evaluation grid (used when `method = "exact"`).
#' @param method Evaluation method: `"exact"` (default) or `"fft"`.
#' @param n_grid Positive integer number of grid points when `grid` is `NULL`
#'   or `method = "fft"` (default `512L`).
#' @param grid_min Optional lower grid endpoint for `method = "fft"`.
#' @param grid_max Optional upper grid endpoint for `method = "fft"`.
#' @returns An S3 object of class `"so_kde1d"` containing `bandwidth`, `kernel`,
#'   `grid`, `density`, and underlying handle `.handle`.
#' @export
so_kde1d <- function(
  x,
  kernel = "gaussian",
  bw = "silverman",
  grid = NULL,
  method = c("exact", "fft"),
  n_grid = 512L,
  grid_min = NULL,
  grid_max = NULL
) {
  method <- match.arg(method)
  xv <- ensure_real_vec(x, "x")
  bw_spec <- stats_resolve_bw(bw)
  h <- Kde1dHandle$fit(xv, as.character(kernel)[1L], bw_spec$rule, bw_spec$fixed_bw)
  bw_val <- h$bandwidth()
  kern_val <- h$kernel()
  ng <- stats_as_int1(n_grid, "n_grid")

  if (method == "fft") {
    lo <- if (is.null(grid_min)) min(xv) - 3.0 * bw_val else stats_as_double1(grid_min, "grid_min")
    hi <- if (is.null(grid_max)) max(xv) + 3.0 * bw_val else stats_as_double1(grid_max, "grid_max")
    res <- h$evaluate_grid_fft(lo, hi, ng)
    g <- res$grid
    dens <- res$density
  } else {
    g <- if (is.null(grid)) {
      seq(min(xv) - 3.0 * bw_val, max(xv) + 3.0 * bw_val, length.out = ng)
    } else {
      ensure_real_vec(grid, "grid")
    }
    dens <- h$evaluate(g)
  }

  structure(
    list(
      bandwidth = bw_val,
      kernel = kern_val,
      grid = g,
      density = dens,
      .handle = h
    ),
    class = "so_kde1d"
  )
}

#' Multivariate Gaussian Kernel Density Estimation via StatOxide
#'
#' Fits a multivariate Gaussian KDE with Cholesky-factored covariance bandwidth
#' matrix via `so_stats::KdeNd` and optionally evaluates density or log-density
#' at query points.
#'
#' @param data Numeric `n x d` observation matrix (`n > d`).
#' @param eval_points Optional numeric length-`d` vector or `m x d` matrix of
#'   query points.
#' @param bw Bandwidth rule (`"scott"` default, `"silverman"`) or a strictly
#'   positive numeric covariance scale factor.
#' @param log Logical; return log-density instead of density when `eval_points`
#'   is provided? Default `FALSE`.
#' @returns An S3 object of class `"so_kdend"` containing `dim`,
#'   `bandwidth_factor`, `density` (or `NULL`), and underlying handle `.handle`.
#' @export
so_kdend <- function(data, eval_points = NULL, bw = "scott", log = FALSE) {
  xm <- ensure_real_matrix(data, "data")
  bw_spec <- stats_resolve_bw(bw)
  h <- KdeNdHandle$fit(xm, bw_spec$rule, bw_spec$fixed_bw)

  dens <- NULL
  if (!is.null(eval_points)) {
    if (is.matrix(eval_points)) {
      em <- ensure_real_matrix(eval_points, "eval_points")
      dens <- if (isTRUE(log)) h$log_pdf_mat(em) else h$pdf_mat(em)
    } else {
      ev <- ensure_real_vec(eval_points, "eval_points")
      dens <- if (isTRUE(log)) h$log_pdf(ev) else h$pdf(ev)
    }
  }

  structure(
    list(
      dim = h$dim(),
      bandwidth_factor = h$bandwidth_factor(),
      density = dens,
      .handle = h
    ),
    class = "so_kdend"
  )
}

#' Out-of-Sample Predictive R-Squared via StatOxide
#'
#' Computes out-of-sample predictive `R^2` comparing predictions `y_pred`
#' against realized values `y_true` via `so_stats::r2_oos`, using either the
#' sample-mean benchmark (`zero_benchmark = FALSE`, default) or the zero
#' benchmark (`zero_benchmark = TRUE`). Uses power-of-two equilibration and
#' compensated centering for numerical stability across extreme scales and
#' strictly rejects `NA`, `NaN`, and `±Inf`.
#'
#' @param y_true Numeric vector of realized target values (`length >= 2`).
#' @param y_pred Numeric vector of predicted values matching `y_true`.
#' @param zero_benchmark Logical; use `sum(y_true^2)` as the benchmark
#'   denominator (`TRUE`) instead of `sum((y_true - mean(y_true))^2)`
#'   (`FALSE`, default)?
#' @returns Numeric scalar out-of-sample `R^2`.
#' @export
so_r2_oos <- function(y_true, y_pred, zero_benchmark = FALSE) {
  rs_stats_r2_oos(
    ensure_real_vec(y_true, "y_true"),
    ensure_real_vec(y_pred, "y_pred"),
    isTRUE(zero_benchmark)
  )
}

# ---------------------------------------------------------------------------
# Group 13: Track 2 Conformal Prediction Expansion
# ---------------------------------------------------------------------------

#' Cross-Validation+ (CV+) Conformal Prediction Intervals via StatOxide
#'
#' Computes CV+ finite-sample prediction intervals from out-of-fold residuals,
#' fold assignments, and per-fold test predictions via `so_stats::cv_plus_intervals`.
#'
#' @param oof_residuals Numeric vector of `n` non-negative out-of-fold absolute residuals.
#' @param fold_ids Non-negative 0-based integer fold assignment vector of length `n`.
#' @param fold_test_preds Numeric `m x K` matrix of test predictions from each of `K` fold models.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, and `mean_width`.
#' @export
so_cv_plus_intervals <- function(oof_residuals, fold_ids, fold_test_preds, alpha = 0.1) {
  rs_stats_cv_plus_intervals(
    ensure_real_vec(oof_residuals, "oof_residuals"),
    fold_ids,
    ensure_real_matrix(fold_test_preds, "fold_test_preds"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Jackknife+-after-Bootstrap (J+aB) Conformal Intervals via StatOxide
#'
#' Computes Jackknife+-after-Bootstrap prediction intervals via
#' `so_stats::jackknife_plus_after_bootstrap`.
#'
#' @param y_train Numeric vector of `n` training targets.
#' @param in_bag_counts Numeric `n x B` matrix of bootstrap replicate multiplicity counts.
#' @param boot_train_preds Numeric `n x B` matrix of bootstrap training predictions.
#' @param boot_test_preds Numeric `m x B` matrix of bootstrap test predictions.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @param aggregation Ensemble aggregation rule: `"mean"` (default) or `"median"`.
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, and `mean_width`.
#' @export
so_jackknife_plus_after_bootstrap <- function(
  y_train,
  in_bag_counts,
  boot_train_preds,
  boot_test_preds,
  alpha = 0.1,
  aggregation = "mean"
) {
  rs_stats_jackknife_plus_after_bootstrap(
    ensure_real_vec(y_train, "y_train"),
    ensure_real_matrix(in_bag_counts, "in_bag_counts"),
    ensure_real_matrix(boot_train_preds, "boot_train_preds"),
    ensure_real_matrix(boot_test_preds, "boot_test_preds"),
    stats_as_double1(alpha, "alpha"),
    as.character(aggregation)[1L]
  )
}

#' Regularized Adaptive Prediction Sets (RAPS) via StatOxide
#'
#' Computes Angelopoulos et al. Regularized Adaptive Prediction Sets for
#' multi-class classification via `so_stats::raps_prediction_sets`.
#'
#' @param cal_probs Numeric `n_cal x K` calibration probability matrix.
#' @param cal_labels Non-negative 0-based integer calibration labels in `0..(K - 1)`.
#' @param test_probs Numeric `n_test x K` test probability matrix.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @param lambda_reg Non-negative set-size regularization weight (default `0.01`).
#' @param k_reg Non-negative integer rank threshold before penalty applies (default `1L`).
#' @param randomized Logical; apply randomized boundary smoothing? Default `FALSE`.
#' @param disallow_zero_sets Logical; guarantee non-empty prediction sets? Default `FALSE`.
#' @param seed Optional non-negative integer RNG seed used when `randomized = TRUE` (default `42L`).
#' @returns Named list with `sets`, `quantile`, `alpha`, `randomized`, and `mean_set_size`.
#' @export
so_raps_prediction_sets <- function(
  cal_probs,
  cal_labels,
  test_probs,
  alpha = 0.1,
  lambda_reg = 0.01,
  k_reg = 1L,
  randomized = FALSE,
  disallow_zero_sets = FALSE,
  seed = 42L
) {
  rs_stats_raps_prediction_sets(
    ensure_real_matrix(cal_probs, "cal_probs"),
    cal_labels,
    ensure_real_matrix(test_probs, "test_probs"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(lambda_reg, "lambda_reg"),
    stats_as_int1(k_reg, "k_reg"),
    isTRUE(randomized),
    isTRUE(disallow_zero_sets),
    as_opt_int(seed, "seed")
  )
}

#' Group-Conditional Mondrian Split Conformal Regression via StatOxide
#'
#' Calibrates separate per-group conformal quantiles for group-conditional
#' coverage via `so_stats::mondrian_conformal_regression`.
#'
#' @param cal_y Numeric vector of calibration targets.
#' @param cal_pred Numeric vector of calibration point predictions.
#' @param cal_groups Non-negative integer group IDs for calibration observations.
#' @param test_pred Numeric vector of test point predictions.
#' @param test_groups Non-negative integer group IDs for test observations.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @param allow_unseen_groups Logical; fall back to global quantile for unseen test groups? Default `FALSE`.
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, `mean_width`,
#'   and named numeric vector `group_quantiles`.
#' @export
so_mondrian_conformal_regression <- function(
  cal_y,
  cal_pred,
  cal_groups,
  test_pred,
  test_groups,
  alpha = 0.1,
  allow_unseen_groups = FALSE
) {
  rs_stats_mondrian_conformal_regression(
    ensure_real_vec(cal_y, "cal_y"),
    ensure_real_vec(cal_pred, "cal_pred"),
    cal_groups,
    ensure_real_vec(test_pred, "test_pred"),
    test_groups,
    stats_as_double1(alpha, "alpha"),
    isTRUE(allow_unseen_groups)
  )
}

#' Group-Conditional Mondrian Adaptive Prediction Sets (APS) via StatOxide
#'
#' Computes group-conditional Mondrian APS multi-class prediction sets via
#' `so_stats::mondrian_aps`.
#'
#' @param cal_probs Numeric `n_cal x K` calibration class probability matrix.
#' @param cal_labels Non-negative 0-based integer calibration class labels.
#' @param cal_groups Non-negative integer calibration group IDs.
#' @param test_probs Numeric `n_test x K` test class probability matrix.
#' @param test_groups Non-negative integer test group IDs.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @param randomized Logical; apply randomized boundary smoothing? Default `FALSE`.
#' @param allow_unseen_groups Logical; fall back to global quantile for unseen test groups? Default `FALSE`.
#' @param seed Optional non-negative integer RNG seed used when `randomized = TRUE` (default `42L`).
#' @returns Named list with `sets`, `quantile`, `alpha`, `randomized`,
#'   `mean_set_size`, and `group_quantiles`.
#' @export
so_mondrian_aps <- function(
  cal_probs,
  cal_labels,
  cal_groups,
  test_probs,
  test_groups,
  alpha = 0.1,
  randomized = FALSE,
  allow_unseen_groups = FALSE,
  seed = 42L
) {
  rs_stats_mondrian_aps(
    ensure_real_matrix(cal_probs, "cal_probs"),
    cal_labels,
    cal_groups,
    ensure_real_matrix(test_probs, "test_probs"),
    test_groups,
    stats_as_double1(alpha, "alpha"),
    isTRUE(randomized),
    isTRUE(allow_unseen_groups),
    as_opt_int(seed, "seed")
  )
}

#' Weighted Split Conformal Regression under Covariate Shift via StatOxide
#'
#' Computes Tibshirani et al. (2019) likelihood-ratio weighted split conformal
#' intervals via `so_stats::weighted_conformal_regression`.
#'
#' @param cal_y Numeric vector of calibration targets.
#' @param cal_pred Numeric vector of calibration predictions.
#' @param cal_weights Positive likelihood-ratio weights for calibration observations.
#' @param test_pred Numeric vector of test predictions.
#' @param test_weights Positive likelihood-ratio weights for test observations.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, and `mean_width`.
#' @export
so_weighted_conformal_regression <- function(
  cal_y,
  cal_pred,
  cal_weights,
  test_pred,
  test_weights,
  alpha = 0.1
) {
  rs_stats_weighted_conformal_regression(
    ensure_real_vec(cal_y, "cal_y"),
    ensure_real_vec(cal_pred, "cal_pred"),
    ensure_real_vec(cal_weights, "cal_weights"),
    ensure_real_vec(test_pred, "test_pred"),
    ensure_real_vec(test_weights, "test_weights"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Ensemble Batch Prediction Intervals (EnbPI) for Time Series via StatOxide
#'
#' Computes Xu & Xie (2021) sequential EnbPI conformal intervals via
#' `so_stats::enbpi_intervals`.
#'
#' @param y_train Numeric vector of `n` training targets.
#' @param in_bag_counts Numeric `n x B` bootstrap multiplicity matrix.
#' @param boot_train_preds Numeric `n x B` bootstrap training prediction matrix.
#' @param boot_test_preds Numeric `m x B` bootstrap test prediction matrix.
#' @param y_test Optional numeric vector of `m` realized test targets for online residual updates.
#' @param alpha Target miscoverage level in `(0, 1)` (default `0.1`).
#' @param aggregation Ensemble aggregation rule: `"mean"` (default) or `"median"`.
#' @param symmetric Logical; use symmetric absolute residuals (`TRUE`, default) or signed residuals (`FALSE`)?
#' @param window_size Optional positive integer sliding residual window size.
#' @param stride Positive integer batch update stride (default `1L`).
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, and `mean_width`.
#' @export
so_enbpi_intervals <- function(
  y_train,
  in_bag_counts,
  boot_train_preds,
  boot_test_preds,
  y_test = NULL,
  alpha = 0.1,
  aggregation = "mean",
  symmetric = TRUE,
  window_size = NULL,
  stride = 1L
) {
  rs_stats_enbpi_intervals(
    ensure_real_vec(y_train, "y_train"),
    ensure_real_matrix(in_bag_counts, "in_bag_counts"),
    ensure_real_matrix(boot_train_preds, "boot_train_preds"),
    ensure_real_matrix(boot_test_preds, "boot_test_preds"),
    stats_as_double1(alpha, "alpha"),
    as.character(aggregation)[1L],
    isTRUE(symmetric),
    stats_as_int1(stride, "stride"),
    if (is.null(y_test)) NULL else ensure_real_vec(y_test, "y_test"),
    as_opt_int(window_size, "window_size")
  )
}

#' Adaptive Conformal Inference (ACI / AgACI) via StatOxide
#'
#' Runs Gibbs & Candes (2021) Adaptive Conformal Inference (`method = "aci"`) or
#' Zaffran et al. (2022) Aggregated ACI (`method = "ag_aci"`) via
#' `so_stats::aci_conformal`.
#'
#' @param cal_scores Numeric vector of initial non-negative calibration conformity scores.
#' @param test_preds Numeric vector of sequential test point predictions.
#' @param test_y Numeric vector of sequential realized test targets.
#' @param alpha Target long-run miscoverage level in `(0, 1)` (default `0.1`).
#' @param method Adaptation rule: `"aci"` (default) or `"ag_aci"`.
#' @param gamma Positive learning rate for `method = "aci"` (default `0.01`).
#' @param gammas Optional numeric vector of expert step sizes for `method = "ag_aci"`.
#' @param window_size Optional positive integer sliding score window size.
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, `mean_width`,
#'   `alpha_trajectory`, `errors`, and `empirical_miscoverage`.
#' @export
so_aci_conformal <- function(
  cal_scores,
  test_preds,
  test_y,
  alpha = 0.1,
  method = "aci",
  gamma = 0.01,
  gammas = NULL,
  window_size = NULL
) {
  rs_stats_aci_conformal(
    ensure_real_vec(cal_scores, "cal_scores"),
    ensure_real_vec(test_preds, "test_preds"),
    ensure_real_vec(test_y, "test_y"),
    stats_as_double1(alpha, "alpha"),
    as.character(method)[1L],
    stats_as_double1(gamma, "gamma"),
    if (is.null(gammas)) NULL else ensure_real_vec(gammas, "gammas"),
    as_opt_int(window_size, "window_size")
  )
}

#' Aggregated Adaptive Conformal Inference (AgACI) via StatOxide
#'
#' Convenience wrapper for Zaffran et al. (2022) BOA-aggregated ACI calling
#' `so_aci_conformal(..., method = "ag_aci")`.
#'
#' @param cal_scores Numeric vector of initial calibration conformity scores.
#' @param test_preds Numeric vector of sequential test point predictions.
#' @param test_y Numeric vector of sequential realized test targets.
#' @param alpha Target long-run miscoverage level in `(0, 1)` (default `0.1`).
#' @param gammas Optional numeric vector of expert step sizes (defaults to StatOxide AgACI grid).
#' @param window_size Optional positive integer sliding score window size.
#' @returns Named list with `lower`, `upper`, `quantile`, `alpha`, `mean_width`,
#'   `alpha_trajectory`, `errors`, and `empirical_miscoverage`.
#' @export
so_ag_aci_conformal <- function(
  cal_scores,
  test_preds,
  test_y,
  alpha = 0.1,
  gammas = NULL,
  window_size = NULL
) {
  so_aci_conformal(
    cal_scores = cal_scores,
    test_preds = test_preds,
    test_y = test_y,
    alpha = alpha,
    method = "ag_aci",
    gammas = gammas,
    window_size = window_size
  )
}

#' Split Conformal Predictive System (CPS) via StatOxide
#'
#' Constructs a Vovk et al. (2019) Split Conformal Predictive System providing
#' calibrated predictive CDF bounds, randomized CDF values, quantiles, and
#' prediction intervals for each test observation via
#' `so_stats::conformal_predictive_system`.
#'
#' @param cal_y Numeric vector of calibration targets.
#' @param cal_pred Numeric vector of calibration point predictions.
#' @param test_pred Numeric vector of test point predictions.
#' @param cal_scales Optional positive calibration difficulty scales.
#' @param test_scales Optional positive test difficulty scales.
#' @returns An S3 object of class `"so_cps"` with fields `len`,
#'   `sorted_residuals`, `test_preds`, `test_scales`, methods `cdf_bounds`,
#'   `cdf`, `cdf_randomized`, `quantile`, `interval` (using 1-based `test_idx`),
#'   and underlying handle `.handle`.
#' @export
so_conformal_predictive_system <- function(
  cal_y,
  cal_pred,
  test_pred,
  cal_scales = NULL,
  test_scales = NULL
) {
  h <- ConformalPredictiveSystemHandle$fit(
    ensure_real_vec(cal_y, "cal_y"),
    ensure_real_vec(cal_pred, "cal_pred"),
    ensure_real_vec(test_pred, "test_pred"),
    if (is.null(cal_scales)) NULL else ensure_real_vec(cal_scales, "cal_scales"),
    if (is.null(test_scales)) NULL else ensure_real_vec(test_scales, "test_scales")
  )
  structure(
    list(
      len = h$len(),
      sorted_residuals = h$sorted_residuals(),
      test_preds = h$test_preds(),
      test_scales = h$test_scales(),
      cdf_bounds = function(test_idx, y) {
        h$cdf_bounds(stats_as_int1(test_idx, "test_idx"), stats_as_double1(y, "y"))
      },
      cdf = function(test_idx, y, tau = 0.5) {
        h$cdf(
          stats_as_int1(test_idx, "test_idx"),
          stats_as_double1(y, "y"),
          stats_as_double1(tau, "tau")
        )
      },
      cdf_randomized = function(test_idx, y, seed = 42L) {
        h$cdf_randomized(
          stats_as_int1(test_idx, "test_idx"),
          stats_as_double1(y, "y"),
          stats_as_int1(seed, "seed")
        )
      },
      quantile = function(test_idx, p) {
        h$quantile(stats_as_int1(test_idx, "test_idx"), stats_as_double1(p, "p"))
      },
      interval = function(test_idx, alpha = 0.1) {
        h$interval(stats_as_int1(test_idx, "test_idx"), stats_as_double1(alpha, "alpha"))
      },
      .handle = h
    ),
    class = "so_cps"
  )
}

#' @export
print.so_cps <- function(x, ...) {
  cat(sprintf(
    "StatOxide Conformal Predictive System (n_test = %d, n_cal = %d)\n",
    x$len,
    length(x$sorted_residuals)
  ))
  invisible(x)
}

#' Risk-Controlling Prediction Sets (RCPS) Threshold Selection via StatOxide
#'
#' Selects the smallest risk-controlling hyperparameter threshold `lambda_hat`
#' via Bates et al. (2021) Hoeffding-Bentkus or Waudby-Smith-Ramdas upper
#' confidence bounds via `so_stats::rcps_threshold`.
#'
#' @param losses Numeric `n x K` matrix of bounded `[0, 1]` calibration losses
#'   (monotonically non-increasing across columns `1..K`).
#' @param lambdas Numeric vector of `K` candidate threshold values.
#' @param alpha Target risk level in `(0, 1)` (default `0.1`).
#' @param delta Failure probability in `(0, 1)` (default `0.1`).
#' @param bound Upper confidence bound method: `"hoeffding_bentkus"` (default)
#'   or `"waudby_smith_ramdas"`.
#' @returns Named list with `lambda_hat`, `selected_index` (1-based or `NULL`),
#'   `empirical_risks`, `upper_confidence_bounds`, `alpha`, `delta`, and `bound`.
#' @export
so_rcps_threshold <- function(
  losses,
  lambdas,
  alpha = 0.1,
  delta = 0.1,
  bound = "hoeffding_bentkus"
) {
  rs_stats_rcps_threshold(
    ensure_real_matrix(losses, "losses"),
    ensure_real_vec(lambdas, "lambdas"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(delta, "delta"),
    as.character(bound)[1L]
  )
}

# ---------------------------------------------------------------------------
# Group 14: Track 3 QMC, Sobol Sensitivity & Low-Discrepancy Generators
# ---------------------------------------------------------------------------

#' Joe-Kuo Sobol Low-Discrepancy Sequence Generator via StatOxide
#'
#' Constructs a stateful Joe-Kuo Sobol sequence generator supporting `"none"`,
#' `"owen"`, `"digital_shift"`, and `"cranley_patterson"` scrambling via
#' `so_stats::SobolSequence`.
#'
#' @param dim Positive integer dimension (`1 <= dim <= 1024`).
#' @param scramble Scrambling mode: `"owen"` (default), `"none"`,
#'   `"digital_shift"`, or `"cranley_patterson"`.
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns An S3 object of class `"so_sobol_sequence"` with methods `dim()`,
#'   `index()`, `reset()`, `fast_forward(n)`, `next_point()`, `generate(n)`,
#'   `generate_pow2(m)`, and handle `.handle`.
#' @export
so_sobol_sequence <- function(dim, scramble = "owen", seed = 42L) {
  h <- SobolSequenceHandle$new(
    stats_as_int1(dim, "dim"),
    as.character(scramble)[1L],
    stats_as_int1(seed, "seed")
  )
  structure(
    list(
      dim = function() h$dim(),
      index = function() h$index(),
      reset = function() {
        h$reset()
        invisible(NULL)
      },
      fast_forward = function(n) {
        h$fast_forward(stats_as_int1(n, "n"))
        invisible(NULL)
      },
      next_point = function() h$next_point(),
      generate = function(n) h$generate(stats_as_int1(n, "n")),
      generate_pow2 = function(m) h$generate_pow2(stats_as_int1(m, "m")),
      .handle = h
    ),
    class = "so_sobol_sequence"
  )
}

#' @export
print.so_sobol_sequence <- function(x, ...) {
  cat(sprintf("StatOxide SobolSequence (dim = %d, index = %d)\n", x$dim(), x$index()))
  invisible(x)
}

#' Halton Low-Discrepancy Sequence Generator via StatOxide
#'
#' Constructs a stateful Halton sequence generator supporting `"none"`,
#' `"faure"`, and `"owen"` scrambling via `so_stats::HaltonSequence`.
#'
#' @param dim Positive integer dimension.
#' @param scramble Scrambling mode: `"none"` (default), `"faure"`, or `"owen"`.
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns An S3 object of class `"so_halton_sequence"` with methods `dim()`,
#'   `index()`, `reset()`, `fast_forward(n)`, `next_point()`, `generate(n)`,
#'   and handle `.handle`.
#' @export
so_halton_sequence <- function(dim, scramble = "none", seed = 42L) {
  h <- HaltonSequenceHandle$new(
    stats_as_int1(dim, "dim"),
    as.character(scramble)[1L],
    stats_as_int1(seed, "seed")
  )
  structure(
    list(
      dim = function() h$dim(),
      index = function() h$index(),
      reset = function() {
        h$reset()
        invisible(NULL)
      },
      fast_forward = function(n) {
        h$fast_forward(stats_as_int1(n, "n"))
        invisible(NULL)
      },
      next_point = function() h$next_point(),
      generate = function(n) h$generate(stats_as_int1(n, "n")),
      .handle = h
    ),
    class = "so_halton_sequence"
  )
}

#' @export
print.so_halton_sequence <- function(x, ...) {
  cat(sprintf("StatOxide HaltonSequence (dim = %d, index = %d)\n", x$dim(), x$index()))
  invisible(x)
}

#' Latin Hypercube Sampler via StatOxide
#'
#' Constructs a Latin Hypercube Sampling (LHS) generator supporting `"random"`,
#' `"centered"`, and `"maximin"` modes via `so_stats::LatinHypercube`.
#'
#' @param dim Positive integer dimension.
#' @param mode Sampling mode: `"random"` (default), `"centered"`, or `"maximin"`.
#' @param iterations Positive integer exchange iterations for `mode = "maximin"` (default `100L`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns An S3 object of class `"so_latin_hypercube"` with methods `dim()`,
#'   `generate(n)`, and handle `.handle`.
#' @export
so_latin_hypercube <- function(dim, mode = "random", iterations = 100L, seed = 42L) {
  h <- LatinHypercubeHandle$new(
    stats_as_int1(dim, "dim"),
    as.character(mode)[1L],
    stats_as_int1(iterations, "iterations"),
    stats_as_int1(seed, "seed")
  )
  structure(
    list(
      dim = function() h$dim(),
      generate = function(n) h$generate(stats_as_int1(n, "n")),
      .handle = h
    ),
    class = "so_latin_hypercube"
  )
}

#' @export
print.so_latin_hypercube <- function(x, ...) {
  cat(sprintf("StatOxide LatinHypercube (dim = %d)\n", x$dim()))
  invisible(x)
}

#' Affine Hyperrectangle Scaling for QMC Points via StatOxide
#'
#' Maps unit-hypercube points in `[0, 1]^d` onto `[lower, upper]` via
#' `so_stats::qmc_scale`.
#'
#' @param points Numeric `n x d` matrix of points.
#' @param lower Numeric vector of length `d` lower bounds.
#' @param upper Numeric vector of length `d` upper bounds (`lower < upper`).
#' @returns Numeric `n x d` scaled point matrix.
#' @export
so_qmc_scale <- function(points, lower, upper) {
  rs_stats_qmc_scale(
    ensure_real_matrix(points, "points"),
    ensure_real_vec(lower, "lower"),
    ensure_real_vec(upper, "upper")
  )
}

#' Hickernell Squared Centered L2-Discrepancy via StatOxide
#'
#' Computes the exact squared centered L2-discrepancy of a point set in
#' `[0, 1]^d` via `so_stats::centered_discrepancy`.
#'
#' @param points Numeric `n x d` matrix with entries in `[0, 1]`.
#' @returns Numeric scalar squared centered L2-discrepancy.
#' @export
so_centered_discrepancy <- function(points) {
  rs_stats_centered_discrepancy(ensure_real_matrix(points, "points"))
}

#' Randomized Quasi-Monte Carlo Integration via StatOxide
#'
#' Integrates a scalar R function `f(x)` over `[lower, upper]` using independent
#' Owen-scrambled Sobol replicates via `so_stats::qmc_integrate`.
#'
#' @param f R function taking a numeric vector `x` of length `d` and returning a finite numeric scalar.
#' @param lower Numeric vector of length `d` lower integration bounds.
#' @param upper Numeric vector of length `d` upper integration bounds.
#' @param n_points_pow2 Integer exponent `m` giving `2^m` Sobol points per replicate (default `8L`).
#' @param n_replicates Integer number of independent Owen-scrambled replicates (`>= 2L`, default `8L`).
#' @param alpha Significance level in `(0, 1)` for Student-t confidence interval (default `0.05`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns Named list with `estimate`, `std_error`, `conf_int`, `replicates`,
#'   `n_points`, and `n_replicates`.
#' @export
so_qmc_integrate <- function(
  f,
  lower,
  upper,
  n_points_pow2 = 8L,
  n_replicates = 8L,
  alpha = 0.05,
  seed = 42L
) {
  if (!is.function(f)) {
    stop("`f` must be an R function.", call. = FALSE)
  }
  rs_stats_qmc_integrate(
    f,
    ensure_real_vec(lower, "lower"),
    ensure_real_vec(upper, "upper"),
    stats_as_int1(n_points_pow2, "n_points_pow2"),
    stats_as_int1(n_replicates, "n_replicates"),
    stats_as_double1(alpha, "alpha"),
    stats_as_int1(seed, "seed")
  )
}

#' Saltelli / Jansen Sobol Global Sensitivity Indices via StatOxide
#'
#' Computes first-order (`S_i`, Saltelli 2010) and total-effect (`S_Ti`, Jansen 1999)
#' Sobol global sensitivity indices with analytical Janon delta-method SEs and
#' optional paired row-bootstrap SEs/CIs via `so_stats::sobol_sensitivity_indices`.
#'
#' @param f R function taking a numeric vector `x` of length `d` and returning a finite numeric scalar.
#' @param lower Numeric vector of length `d` lower parameter bounds.
#' @param upper Numeric vector of length `d` upper parameter bounds.
#' @param n_base_pow2 Integer exponent `m` (`2 <= m <= 20`) giving base sample size `2^m` (default `7L`).
#' @param n_boot Non-negative integer number of bootstrap resamples (`0L` for analytical CIs, default `100L`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns Named list with `first_order`, `total_order`,
#'   `first_order_se_analytical`, `total_order_se_analytical`,
#'   `first_order_se_boot`, `total_order_se_boot`, `first_order_ci`,
#'   `total_order_ci`, `output_variance`, `n_base`, and `n_evals`.
#' @export
so_sobol_sensitivity_indices <- function(
  f,
  lower,
  upper,
  n_base_pow2 = 7L,
  n_boot = 100L,
  alpha = 0.05,
  seed = 42L
) {
  if (!is.function(f)) {
    stop("`f` must be an R function.", call. = FALSE)
  }
  rs_stats_sobol_sensitivity_indices(
    f,
    ensure_real_vec(lower, "lower"),
    ensure_real_vec(upper, "upper"),
    stats_as_int1(n_base_pow2, "n_base_pow2"),
    stats_as_int1(n_boot, "n_boot"),
    stats_as_double1(alpha, "alpha"),
    stats_as_int1(seed, "seed")
  )
}

# ---------------------------------------------------------------------------
# Group 15: Track 3 MICE Multiple Imputation (`MiceEngine`)
# ---------------------------------------------------------------------------

#' Multiple Imputation by Chained Equations (MICE) via StatOxide
#'
#' Fits MICE on a numeric matrix `x` containing `NA`/`NaN` missing entries using
#' predictive mean matching (`"pmm"`), Bayesian linear (`"bayesian_linear"`),
#' Bayesian logistic (`"bayesian_logit"`), random forest (`"random_forest"`),
#' or random observed sampling (`"sample"`) via `so_stats::MiceEngine`.
#'
#' @param x Numeric `n x p` matrix with `NA`/`NaN` indicating missing entries.
#' @param m Positive integer number of multiple imputations (default `5L`).
#' @param max_iter Positive integer Gibbs chained-equation iterations (default `10L`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @param method Default imputation method: `"pmm"` (default), `"bayesian_linear"`,
#'   `"bayesian_logit"`, `"random_forest"`, or `"sample"`.
#' @param pmm_donors Positive integer number of PMM donors (default `5L`).
#' @param pmm_match_type PMM matching variant: `"type1"` (default) or `"type2"`.
#' @param rf_n_trees Positive integer number of trees for `"random_forest"` (default `10L`).
#' @param rf_min_leaf Positive integer minimum leaf size for `"random_forest"` (default `5L`).
#' @param column_methods Optional named character vector or list mapping 1-based column
#'   indices (as names, e.g. `c("2" = "bayesian_logit")`) to per-column method names.
#' @param predictor_matrix Optional numeric/logical `p x p` binary matrix specifying predictors.
#' @param visit_sequence Column visit order: `"left_to_right"` (default), `"monotone"`,
#'   `"random"`, or a 1-based integer vector of column indices.
#' @returns An S3 object of class `"so_mice"` containing `imputed_datasets`,
#'   `missing_counts`, `trace`, `n_obs`, `n_cols`, `m`, `max_iter`, `seed`,
#'   `impute_new_data`, and `.handle`.
#' @export
so_mice_impute <- function(
  x,
  m = 5L,
  max_iter = 10L,
  seed = 42L,
  method = "pmm",
  pmm_donors = 5L,
  pmm_match_type = "type1",
  rf_n_trees = 10L,
  rf_min_leaf = 5L,
  column_methods = NULL,
  predictor_matrix = NULL,
  visit_sequence = "left_to_right"
) {
  xm <- ensure_real_matrix(x, "x")
  cm_cols <- NULL
  cm_names <- NULL
  if (!is.null(column_methods)) {
    nm <- names(column_methods)
    if (is.null(nm) || any(!nzchar(nm))) {
      stop("`column_methods` must be a named vector/list with 1-based column index names.", call. = FALSE)
    }
    col_idx <- suppressWarnings(as.integer(nm))
    if (anyNA(col_idx) || any(col_idx < 1L)) {
      stop("`column_methods` names must be positive 1-based column indices.", call. = FALSE)
    }
    cm_cols <- as.integer(col_idx - 1L)
    cm_names <- as.character(unlist(column_methods, use.names = FALSE))
  }
  pm_arg <- NULL
  if (!is.null(predictor_matrix)) {
    pm <- if (is.logical(predictor_matrix) && is.matrix(predictor_matrix)) {
      storage.mode(predictor_matrix) <- "double"
      predictor_matrix
    } else {
      ensure_real_matrix(predictor_matrix, "predictor_matrix")
    }
    pm_arg <- pm
  }
  vs_name <- NULL
  vs_custom <- NULL
  if (is.numeric(visit_sequence)) {
    vi <- ensure_int_vec(visit_sequence, "visit_sequence")
    if (any(vi < 1L)) {
      stop("Custom `visit_sequence` indices must be >= 1.", call. = FALSE)
    }
    vs_name <- "custom"
    vs_custom <- as.integer(vi - 1L)
  } else {
    vs_name <- ensure_scalar_chr(visit_sequence, "visit_sequence")
  }

  h <- MiceResultHandle$fit(
    xm,
    stats_as_int1(m, "m"),
    stats_as_int1(max_iter, "max_iter"),
    stats_as_int1(seed, "seed"),
    as.character(method)[1L],
    stats_as_int1(pmm_donors, "pmm_donors"),
    as.character(pmm_match_type)[1L],
    stats_as_int1(rf_n_trees, "rf_n_trees"),
    stats_as_int1(rf_min_leaf, "rf_min_leaf"),
    vs_name,
    cm_cols,
    cm_names,
    pm_arg,
    vs_custom
  )
  meta <- h$meta()
  structure(
    list(
      imputed_datasets = h$imputed_datasets(),
      missing_counts = h$missing_counts(),
      trace = h$trace(),
      n_obs = meta$n_obs,
      n_cols = meta$n_cols,
      m = meta$m,
      max_iter = meta$max_iter,
      seed = meta$seed,
      impute_new_data = function(x_new, seed = 42L) {
        h$impute_new_data(ensure_real_matrix(x_new, "x_new"), stats_as_int1(seed, "seed"))
      },
      .handle = h
    ),
    class = "so_mice"
  )
}

#' @export
print.so_mice <- function(x, ...) {
  cat(sprintf(
    "StatOxide MICE Imputation (m = %d, n_obs = %d, n_cols = %d, max_iter = %d, total_missing = %d)\n",
    x$m,
    x$n_obs,
    x$n_cols,
    x$max_iter,
    sum(x$missing_counts)
  ))
  invisible(x)
}

#' @export
predict.so_mice <- function(object, newdata, seed = 42L, ...) {
  object$.handle$impute_new_data(
    ensure_real_matrix(newdata, "newdata"),
    stats_as_int1(seed, "seed")
  )
}

# ---------------------------------------------------------------------------
# Group 16: Track 3 Streaming Online Statistics (5 flagship structs)
# ---------------------------------------------------------------------------

#' Streaming 4-Moment Univariate Accumulator (`OnlineMeanVar`) via StatOxide
#'
#' Creates a Pébay (2008) single-pass and parallel-mergeable 4-moment streaming
#' accumulator via `so_stats::OnlineMeanVar`.
#'
#' @returns An S3 object of class `"so_online_mean_var"` with streaming methods
#'   `fit_one`, `fit_slice`, `merge`, `n_obs`, `mean`, `variance`, `std_dev`,
#'   `skewness`, `excess_kurtosis`, `min`, `max`, `sum_sq_dev`,
#'   `sum_sq_uncentered`, and handle `.handle`.
#' @export
so_online_mean_var <- function() {
  h <- OnlineMeanVarHandle$new()
  structure(
    list(
      fit_one = function(obs) {
        h$fit_one(stats_as_double1(obs, "obs"))
        invisible(NULL)
      },
      fit_slice = function(batch) {
        h$fit_slice(ensure_real_vec(batch, "batch"))
        invisible(NULL)
      },
      merge = function(other) {
        if (!inherits(other, "so_online_mean_var")) {
          stop("`other` must be an `so_online_mean_var` object.", call. = FALSE)
        }
        h$merge(other$.handle)
        invisible(NULL)
      },
      n_obs = function() h$n_obs(),
      mean = function() h$mean(),
      variance = function(ddof = 1L) h$variance(stats_as_int1(ddof, "ddof")),
      std_dev = function(ddof = 1L) h$std_dev(stats_as_int1(ddof, "ddof")),
      skewness = function() h$skewness(),
      excess_kurtosis = function() h$excess_kurtosis(),
      min = function() h$min(),
      max = function() h$max(),
      sum_sq_dev = function() h$sum_sq_dev(),
      sum_sq_uncentered = function() h$sum_sq_uncentered(),
      .handle = h
    ),
    class = "so_online_mean_var"
  )
}

#' @export
print.so_online_mean_var <- function(x, ...) {
  cat(sprintf("StatOxide OnlineMeanVar (n_obs = %d)\n", x$n_obs()))
  invisible(x)
}

#' Streaming Multivariate Covariance & Correlation Accumulator (`OnlineCov`) via StatOxide
#'
#' Creates a Pébay (2008) streaming multivariate mean, covariance, and
#' correlation accumulator via `so_stats::OnlineCov`.
#'
#' @param dim Positive integer number of variables.
#' @returns An S3 object of class `"so_online_cov"` with methods `dim`, `n_obs`,
#'   `fit_one`, `fit_slice`, `merge`, `mean`, `cov`, `corr`, and handle `.handle`.
#' @export
so_online_cov <- function(dim) {
  h <- OnlineCovHandle$new(stats_as_int1(dim, "dim"))
  structure(
    list(
      dim = function() h$dim(),
      n_obs = function() h$n_obs(),
      fit_one = function(obs) {
        h$fit_one(ensure_real_vec(obs, "obs"))
        invisible(NULL)
      },
      fit_slice = function(batch) {
        h$fit_slice(ensure_real_matrix(batch, "batch"))
        invisible(NULL)
      },
      merge = function(other) {
        if (!inherits(other, "so_online_cov")) {
          stop("`other` must be an `so_online_cov` object.", call. = FALSE)
        }
        h$merge(other$.handle)
        invisible(NULL)
      },
      mean = function() h$mean(),
      cov = function(ddof = 1L) h$cov(stats_as_int1(ddof, "ddof")),
      corr = function() h$corr(),
      .handle = h
    ),
    class = "so_online_cov"
  )
}

#' @export
print.so_online_cov <- function(x, ...) {
  cat(sprintf("StatOxide OnlineCov (dim = %d, n_obs = %d)\n", x$dim(), x$n_obs()))
  invisible(x)
}

#' Jain-Chlamtac O(1)-Memory Streaming P-Squared Quantile Estimator via StatOxide
#'
#' Creates a streaming P2 quantile estimator via `so_stats::P2Quantile`.
#'
#' @param q Target quantile probability strictly in `(0, 1)`.
#' @returns An S3 object of class `"so_p2_quantile"` with methods `target_q`,
#'   `n_obs`, `fit_one`, `fit_slice`, `merge`, `quantile`, and handle `.handle`.
#' @export
so_p2_quantile <- function(q = 0.5) {
  h <- P2QuantileHandle$new(stats_as_double1(q, "q"))
  structure(
    list(
      target_q = function() h$target_q(),
      n_obs = function() h$n_obs(),
      fit_one = function(obs) {
        h$fit_one(stats_as_double1(obs, "obs"))
        invisible(NULL)
      },
      fit_slice = function(batch) {
        h$fit_slice(ensure_real_vec(batch, "batch"))
        invisible(NULL)
      },
      merge = function(other) {
        if (!inherits(other, "so_p2_quantile")) {
          stop("`other` must be an `so_p2_quantile` object.", call. = FALSE)
        }
        h$merge(other$.handle)
        invisible(NULL)
      },
      quantile = function() h$quantile(),
      .handle = h
    ),
    class = "so_p2_quantile"
  )
}

#' @export
print.so_p2_quantile <- function(x, ...) {
  cat(sprintf("StatOxide P2Quantile (q = %g, n_obs = %d)\n", x$target_q(), x$n_obs()))
  invisible(x)
}

#' Streaming Block-QR Factorizer (`OnlineQr`) via StatOxide
#'
#' Creates an O(k^2)-memory MapReduce-mergeable upper-triangular QR factorizer
#' via `so_stats::OnlineQr`.
#'
#' @param ncols Positive integer number of columns.
#' @returns An S3 object of class `"so_online_qr"` with methods `ncols`, `n_obs`,
#'   `fit_one`, `fit_slice`, `merge`, `flush`, `r_matrix`, and handle `.handle`.
#' @export
so_online_qr <- function(ncols) {
  h <- OnlineQrHandle$new(stats_as_int1(ncols, "ncols"))
  structure(
    list(
      ncols = function() h$ncols(),
      n_obs = function() h$n_obs(),
      fit_one = function(obs) {
        h$fit_one(ensure_real_vec(obs, "obs"))
        invisible(NULL)
      },
      fit_slice = function(batch) {
        h$fit_slice(ensure_real_matrix(batch, "batch"))
        invisible(NULL)
      },
      merge = function(other) {
        if (!inherits(other, "so_online_qr")) {
          stop("`other` must be an `so_online_qr` object.", call. = FALSE)
        }
        h$merge(other$.handle)
        invisible(NULL)
      },
      flush = function() {
        h$flush()
        invisible(NULL)
      },
      r_matrix = function() h$r_matrix(),
      .handle = h
    ),
    class = "so_online_qr"
  )
}

#' @export
print.so_online_qr <- function(x, ...) {
  cat(sprintf("StatOxide OnlineQr (ncols = %d, n_obs = %d)\n", x$ncols(), x$n_obs()))
  invisible(x)
}

#' Streaming QR Ordinary Least Squares (`OnlineOls`) via StatOxide
#'
#' Creates a streaming & parallel-mergeable QR-based OLS estimator via
#' `so_stats::OnlineOls`.
#'
#' @param n_features Positive integer number of predictor features.
#' @param fit_intercept Logical; include an intercept term? Default `TRUE`.
#' @returns An S3 object of class `"so_online_ols"` with methods `n_features`,
#'   `fit_intercept`, `design_dim`, `n_obs`, `fit_one`, `fit_slice`, `merge`,
#'   `solve`, and handle `.handle`.
#' @export
so_online_ols <- function(n_features, fit_intercept = TRUE) {
  h <- OnlineOlsHandle$new(stats_as_int1(n_features, "n_features"), isTRUE(fit_intercept))
  structure(
    list(
      n_features = function() h$n_features(),
      fit_intercept = function() h$fit_intercept(),
      design_dim = function() h$design_dim(),
      n_obs = function() h$n_obs(),
      fit_one = function(x, y) {
        h$fit_one(ensure_real_vec(x, "x"), stats_as_double1(y, "y"))
        invisible(NULL)
      },
      fit_slice = function(x, y) {
        h$fit_slice(ensure_real_matrix(x, "x"), ensure_real_vec(y, "y"))
        invisible(NULL)
      },
      merge = function(other) {
        if (!inherits(other, "so_online_ols")) {
          stop("`other` must be an `so_online_ols` object.", call. = FALSE)
        }
        h$merge(other$.handle)
        invisible(NULL)
      },
      solve = function(alpha = 0.05, names = NULL) {
        h$solve(stats_as_double1(alpha, "alpha"), as_opt_chr_vec(names, "names"))
      },
      .handle = h
    ),
    class = "so_online_ols"
  )
}

#' @export
print.so_online_ols <- function(x, ...) {
  cat(sprintf(
    "StatOxide OnlineOls (n_features = %d, fit_intercept = %s, n_obs = %d)\n",
    x$n_features(),
    x$fit_intercept(),
    x$n_obs()
  ))
  invisible(x)
}

# ---------------------------------------------------------------------------
# Group 17: Track 3 Applied Statistics Expansion
# ---------------------------------------------------------------------------

#' Barnard's Unconditional Exact Test for 2x2 Tables via StatOxide
#'
#' Computes Barnard's unconditional exact test using pooled score or unpooled
#' Wald statistics via `so_stats::barnard_exact_2x2`.
#'
#' @param table Numeric/integer 2x2 contingency table of non-negative counts.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param statistic Test statistic: `"score"` (default) or `"wald"`.
#' @returns Named list with `statistic`, `p_value`, `nuisance_param`,
#'   `alternative`, and `statistic_kind`.
#' @export
so_barnard_exact_2x2 <- function(
  table,
  alternative = c("two.sided", "less", "greater"),
  statistic = "score"
) {
  alternative <- match.arg(alternative)
  rs_stats_barnard_exact_2x2(
    ensure_real_matrix(table, "table"),
    alternative,
    as.character(statistic)[1L]
  )
}

#' Boschloo's Unconditional Exact Test for 2x2 Tables via StatOxide
#'
#' Computes Boschloo's uniformly more powerful unconditional exact test via
#' `so_stats::boschloo_exact_2x2`.
#'
#' @param table Numeric/integer 2x2 contingency table of non-negative counts.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns Named list with `fisher_p_value`, `p_value`, `nuisance_param`, and `alternative`.
#' @export
so_boschloo_exact_2x2 <- function(table, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  rs_stats_boschloo_exact_2x2(ensure_real_matrix(table, "table"), alternative)
}

#' Jonckheere-Terpstra Ordered Alternatives Test via StatOxide
#'
#' Tests for a monotonic ordering across `k >= 2` independent groups via
#' `so_stats::jonckheere_terpstra_test`.
#'
#' @param groups List of numeric vectors representing ordered groups.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_jonckheere_terpstra_test <- function(groups, alternative = c("two.sided", "less", "greater")) {
  alternative <- match.arg(alternative)
  raw <- rs_stats_jonckheere_terpstra_test(stats_ensure_groups(groups), alternative)
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

#' Page's L Trend Test for Ordered Repeated Measures via StatOxide
#'
#' Tests for a monotonically increasing trend across ordered columns of a
#' complete block design matrix via `so_stats::page_trend_test`.
#'
#' @param data Numeric `n_blocks x k` matrix (rows = blocks/subjects, cols = ordered conditions).
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_page_trend_test <- function(data) {
  raw <- rs_stats_page_trend_test(ensure_real_matrix(data, "data"))
  new_so_htest(raw, data_name = deparse(substitute(data)))
}

#' One-Sample Two One-Sided Tests (TOST) Equivalence Test via StatOxide
#'
#' Tests equivalence of a sample mean within `(low, high)` via
#' `so_stats::tost_1samp`.
#'
#' @param x Numeric vector of observations.
#' @param low Lower equivalence margin.
#' @param high Upper equivalence margin (`low < high`).
#' @returns Named list with `p_value`, `lower_test`, `upper_test`, `mean_diff`,
#'   `low`, and `high`.
#' @export
so_tost_1samp <- function(x, low, high) {
  raw <- rs_stats_tost_1samp(
    ensure_real_vec(x, "x"),
    stats_as_double1(low, "low"),
    stats_as_double1(high, "high")
  )
  raw$lower_test <- new_so_htest(raw$lower_test, data_name = deparse(substitute(x)))
  raw$upper_test <- new_so_htest(raw$upper_test, data_name = deparse(substitute(x)))
  raw
}

#' Paired Two One-Sided Tests (TOST) Equivalence Test via StatOxide
#'
#' Tests equivalence of paired differences `x - y` within `(low, high)` via
#' `so_stats::tost_paired`.
#'
#' @param x Numeric vector of observations for condition 1.
#' @param y Numeric vector of observations for condition 2.
#' @param low Lower equivalence margin.
#' @param high Upper equivalence margin (`low < high`).
#' @returns Named list with `p_value`, `lower_test`, `upper_test`, `mean_diff`,
#'   `low`, and `high`.
#' @export
so_tost_paired <- function(x, y, low, high) {
  dname <- paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  raw <- rs_stats_tost_paired(
    ensure_real_vec(x, "x"),
    ensure_real_vec(y, "y"),
    stats_as_double1(low, "low"),
    stats_as_double1(high, "high")
  )
  raw$lower_test <- new_so_htest(raw$lower_test, data_name = dname)
  raw$upper_test <- new_so_htest(raw$upper_test, data_name = dname)
  raw
}

#' Two-Proportion TOST Equivalence Test via StatOxide
#'
#' Tests equivalence of two independent proportions `p1 - p2` within `(low, high)`
#' via `so_stats::tost_two_proportions`.
#'
#' @param count1 Non-negative integer successes in group 1.
#' @param n1 Positive integer trials in group 1.
#' @param count2 Non-negative integer successes in group 2.
#' @param n2 Positive integer trials in group 2.
#' @param low Lower equivalence margin.
#' @param high Upper equivalence margin (`low < high`).
#' @returns Named list with `p_value`, `lower_test`, `upper_test`, `mean_diff`,
#'   `low`, and `high`.
#' @export
so_tost_two_proportions <- function(count1, n1, count2, n2, low, high) {
  raw <- rs_stats_tost_two_proportions(
    stats_as_double1(count1, "count1"),
    stats_as_double1(n1, "n1"),
    stats_as_double1(count2, "count2"),
    stats_as_double1(n2, "n2"),
    stats_as_double1(low, "low"),
    stats_as_double1(high, "high")
  )
  raw$lower_test <- new_so_htest(raw$lower_test, data_name = "two proportions")
  raw$upper_test <- new_so_htest(raw$upper_test, data_name = "two proportions")
  raw
}

#' Fisher-Z Correlation TOST Equivalence Test via StatOxide
#'
#' Tests equivalence of an observed Pearson correlation `r` (sample size `n`)
#' within `(low, high)` via `so_stats::tost_correlation`.
#'
#' @param r Observed Pearson correlation strictly in `(-1, 1)`.
#' @param n Integer sample size (`>= 4L`).
#' @param low Lower equivalence margin in `(-1, 1)`.
#' @param high Upper equivalence margin in `(-1, 1)` (`low < high`).
#' @returns Named list with `p_value`, `lower_test`, `upper_test`, `mean_diff`,
#'   `low`, and `high`.
#' @export
so_tost_correlation <- function(r, n, low, high) {
  raw <- rs_stats_tost_correlation(
    stats_as_double1(r, "r"),
    stats_as_int1(n, "n"),
    stats_as_double1(low, "low"),
    stats_as_double1(high, "high")
  )
  raw$lower_test <- new_so_htest(raw$lower_test, data_name = "correlation")
  raw$upper_test <- new_so_htest(raw$upper_test, data_name = "correlation")
  raw
}

#' Power for One-Sample t-Test via StatOxide
#'
#' Computes exact noncentral-t power for a one-sample mean test via
#' `so_stats::power_one_sample_mean`.
#'
#' @param n Positive integer sample size.
#' @param d Standardized effect size (Cohen's d).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns Numeric scalar power in `[0, 1]`.
#' @export
so_power_one_sample_mean <- function(
  n,
  d,
  alpha = 0.05,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_power_one_sample_mean(
    stats_as_int1(n, "n"),
    stats_as_double1(d, "d"),
    stats_as_double1(alpha, "alpha"),
    alternative
  )
}

#' Power for Paired t-Test via StatOxide
#'
#' Computes exact noncentral-t power for a paired mean test via
#' `so_stats::power_paired_mean`.
#'
#' @param n Positive integer number of pairs.
#' @param d Standardized paired effect size (Cohen's dz).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns Numeric scalar power in `[0, 1]`.
#' @export
so_power_paired_mean <- function(
  n,
  d,
  alpha = 0.05,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_power_paired_mean(
    stats_as_int1(n, "n"),
    stats_as_double1(d, "d"),
    stats_as_double1(alpha, "alpha"),
    alternative
  )
}

#' Power for Balanced One-Way ANOVA via StatOxide
#'
#' Computes exact noncentral-F power for a balanced one-way ANOVA via
#' `so_stats::power_anova_oneway`.
#'
#' @param k Integer number of groups (`>= 2L`).
#' @param n_per_group Integer observations per group (`>= 2L`).
#' @param f Cohen's f effect size (`>= 0`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Numeric scalar power in `[0, 1]`.
#' @export
so_power_anova_oneway <- function(k, n_per_group, f, alpha = 0.05) {
  rs_stats_power_anova_oneway(
    stats_as_int1(k, "k"),
    stats_as_int1(n_per_group, "n_per_group"),
    stats_as_double1(f, "f"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Power for Chi-Squared Goodness-of-Fit / Independence Test via StatOxide
#'
#' Computes exact noncentral chi-squared power via `so_stats::power_chi2_gof`.
#'
#' @param n Positive integer total sample size.
#' @param df Positive integer degrees of freedom.
#' @param w Cohen's w effect size (`>= 0`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Numeric scalar power in `[0, 1]`.
#' @export
so_power_chi2_gof <- function(n, df, w, alpha = 0.05) {
  rs_stats_power_chi2_gof(
    stats_as_int1(n, "n"),
    stats_as_int1(df, "df"),
    stats_as_double1(w, "w"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Power for Pearson Correlation Test via StatOxide
#'
#' Computes power for testing `H0: rho = 0` via `so_stats::power_correlation`.
#'
#' @param n Integer sample size (`>= 4L`).
#' @param r True correlation in `(-1, 1)`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns Numeric scalar power in `[0, 1]`.
#' @export
so_power_correlation <- function(
  n,
  r,
  alpha = 0.05,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_power_correlation(
    stats_as_int1(n, "n"),
    stats_as_double1(r, "r"),
    stats_as_double1(alpha, "alpha"),
    alternative
  )
}

#' Sample Size for One-Sample t-Test via StatOxide
#'
#' Computes minimum sample size achieving target `power` via
#' `so_stats::sample_size_one_sample_mean`.
#'
#' @param d Non-zero standardized effect size (Cohen's d).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(0, 1)` (default `0.8`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns Integer required sample size.
#' @export
so_sample_size_one_sample_mean <- function(
  d,
  alpha = 0.05,
  power = 0.8,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_sample_size_one_sample_mean(
    stats_as_double1(d, "d"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power"),
    alternative
  )
}

#' Sample Size for Paired t-Test via StatOxide
#'
#' Computes minimum number of pairs achieving target `power` via
#' `so_stats::sample_size_paired_mean`.
#'
#' @param d Non-zero standardized paired effect size (Cohen's dz).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(0, 1)` (default `0.8`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns Integer required number of pairs.
#' @export
so_sample_size_paired_mean <- function(
  d,
  alpha = 0.05,
  power = 0.8,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_sample_size_paired_mean(
    stats_as_double1(d, "d"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power"),
    alternative
  )
}

#' Sample Size per Group for Balanced One-Way ANOVA via StatOxide
#'
#' Computes minimum per-group sample size achieving target `power` via
#' `so_stats::sample_size_anova_oneway`.
#'
#' @param k Integer number of groups (`>= 2L`).
#' @param f Positive Cohen's f effect size.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(0, 1)` (default `0.8`).
#' @returns Integer required observations per group.
#' @export
so_sample_size_anova_oneway <- function(k, f, alpha = 0.05, power = 0.8) {
  rs_stats_sample_size_anova_oneway(
    stats_as_int1(k, "k"),
    stats_as_double1(f, "f"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power")
  )
}

#' Sample Size for Chi-Squared Goodness-of-Fit Test via StatOxide
#'
#' Computes minimum total sample size achieving target `power` via
#' `so_stats::sample_size_chi2_gof`.
#'
#' @param df Positive integer degrees of freedom.
#' @param w Positive Cohen's w effect size.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(0, 1)` (default `0.8`).
#' @returns Integer required total sample size.
#' @export
so_sample_size_chi2_gof <- function(df, w, alpha = 0.05, power = 0.8) {
  rs_stats_sample_size_chi2_gof(
    stats_as_int1(df, "df"),
    stats_as_double1(w, "w"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power")
  )
}

#' Sample Size for Pearson Correlation Test via StatOxide
#'
#' Computes minimum sample size achieving target `power` via
#' `so_stats::sample_size_correlation`.
#'
#' @param r Non-zero correlation in `(-1, 1)`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param power Target statistical power in `(0, 1)` (default `0.8`).
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @returns Integer required sample size.
#' @export
so_sample_size_correlation <- function(
  r,
  alpha = 0.05,
  power = 0.8,
  alternative = c("two.sided", "less", "greater")
) {
  alternative <- match.arg(alternative)
  rs_stats_sample_size_correlation(
    stats_as_double1(r, "r"),
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(power, "power"),
    alternative
  )
}

#' Shrout-Fleiss Intraclass Correlation Coefficient (ICC) via StatOxide
#'
#' Computes ICC(1,1), ICC(1,k), ICC(2,1), ICC(2,k), ICC(3,1), or ICC(3,k)
#' with F-test and exact confidence interval via `so_stats::icc`.
#'
#' @param ratings Numeric `n_subjects x n_raters` matrix of ratings.
#' @param icc_type ICC form: `"icc11"`, `"icc1k"`, `"icc21"` (default), `"icc2k"`, `"icc31"`, or `"icc3k"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `icc_type`, `icc`, `f_stat`, `df1`, `df2`, `p_value`,
#'   `conf_int`, `n_subjects`, and `n_raters`.
#' @export
so_icc <- function(ratings, icc_type = "icc21", alpha = 0.05) {
  rs_stats_icc(
    ensure_real_matrix(ratings, "ratings"),
    as.character(icc_type)[1L],
    stats_as_double1(alpha, "alpha")
  )
}

#' Cronbach's Alpha Internal Consistency Reliability via StatOxide
#'
#' Computes Cronbach's alpha with Feldt exact F confidence interval via
#' `so_stats::cronbach_alpha`.
#'
#' @param items Numeric `n_obs x n_items` matrix of item scores.
#' @param alpha Significance level in `(0, 1)` for Feldt CI (default `0.05`).
#' @returns Named list with `alpha`, `conf_int`, `n_obs`, and `n_items`.
#' @export
so_cronbach_alpha <- function(items, alpha = 0.05) {
  rs_stats_cronbach_alpha(
    ensure_real_matrix(items, "items"),
    stats_as_double1(alpha, "alpha")
  )
}

#' Krippendorff's Alpha Inter-Rater Reliability via StatOxide
#'
#' Computes Krippendorff's alpha allowing `NA`/`NaN` missing ratings across
#' nominal, ordinal, interval, or ratio scales via `so_stats::krippendorff_alpha`.
#'
#' @param data Numeric `n_raters x n_units` reliability matrix (`NA` allowed for missing ratings).
#' @param scale Measurement scale: `"nominal"` (default), `"ordinal"`, `"interval"`, or `"ratio"`.
#' @returns Named list with `alpha`, `observed_disagreement`, `expected_disagreement`,
#'   `n_pairable_units`, `n_pairable_values`, and `scale`.
#' @export
so_krippendorff_alpha <- function(data, scale = "nominal") {
  rs_stats_krippendorff_alpha(
    ensure_real_matrix(data, "data"),
    as.character(scale)[1L]
  )
}

#' One-Way Repeated-Measures ANOVA with Sphericity Corrections via StatOxide
#'
#' Computes one-way within-subjects ANOVA, Mauchly's sphericity test, and
#' Greenhouse-Geisser / Huynh-Feldt epsilon corrections via `so_stats::rm_anova`.
#'
#' @param data Numeric `n_subjects x k_conditions` matrix of complete measurements.
#' @returns Named list with `f_stat`, `df_num`, `df_den`, `p_value`,
#'   `partial_eta_sq`, sums/mean squares, Mauchly test fields, `epsilon_gg`,
#'   `p_value_gg`, `epsilon_hf`, `p_value_hf`, `n_subjects`, and `n_conditions`.
#' @export
so_rm_anova <- function(data) {
  rs_stats_rm_anova(ensure_real_matrix(data, "data"))
}

#' Oaxaca-Blinder Wage/Outcome Gap Decomposition via StatOxide
#'
#' Computes two-fold or three-fold Oaxaca-Blinder decomposition with Jann (2008)
#' asymptotic standard errors via `so_stats::oaxaca_blinder`.
#'
#' @param x_a Numeric `n_a x p` design matrix for group A (without intercept; intercept is added internally).
#' @param y_a Numeric outcome vector of length `n_a` for group A.
#' @param x_b Numeric `n_b x p` design matrix for group B.
#' @param y_b Numeric outcome vector of length `n_b` for group B.
#' @param fold Decomposition type: `"two_fold"` (default) or `"three_fold"`.
#' @param reference Reference coefficient vector for `"two_fold"`: `"neumark_pooled"` (default),
#'   `"group_a"`, `"group_b"`, `"reimers"`, or `"cotton"`.
#' @param vcov Variance estimator: `"hc1"` (default) or `"homoskedastic"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `mean_a`, `mean_b`, `total_gap`, `gap_se`, `explained`,
#'   `unexplained`, `interaction`, detailed data.frames, `beta_a`, `beta_b`,
#'   `beta_ref`, `n_a`, `n_b`, and `alpha`.
#' @export
so_oaxaca_blinder <- function(
  x_a,
  y_a,
  x_b,
  y_b,
  fold = "two_fold",
  reference = "neumark_pooled",
  vcov = "hc1",
  alpha = 0.05
) {
  raw <- rs_stats_oaxaca_blinder(
    ensure_real_matrix(x_a, "x_a"),
    ensure_real_vec(y_a, "y_a"),
    ensure_real_matrix(x_b, "x_b"),
    ensure_real_vec(y_b, "y_b"),
    as.character(fold)[1L],
    as.character(reference)[1L],
    as.character(vcov)[1L],
    stats_as_double1(alpha, "alpha")
  )
  raw$detailed_explained <- as.data.frame(raw$detailed_explained, stringsAsFactors = FALSE)
  raw$detailed_unexplained <- as.data.frame(raw$detailed_unexplained, stringsAsFactors = FALSE)
  if (!is.null(raw$detailed_interaction)) {
    raw$detailed_interaction <- as.data.frame(raw$detailed_interaction, stringsAsFactors = FALSE)
  }
  raw
}

#' Circular Mean Direction via StatOxide
#'
#' Computes the circular mean direction in `(-pi, pi]` for angles in radians
#' via `so_stats::circular_mean`.
#'
#' @param angles Numeric vector of angles in radians.
#' @returns Numeric scalar mean angle in radians.
#' @export
so_circular_mean <- function(angles) {
  rs_stats_circular_mean(ensure_real_vec(angles, "angles"))
}

#' Circular Mean Resultant Length via StatOxide
#'
#' Computes the mean resultant length `R_bar` in `[0, 1]` for angles in radians
#' via `so_stats::circular_resultant_length`.
#'
#' @param angles Numeric vector of angles in radians.
#' @returns Numeric scalar mean resultant length.
#' @export
so_circular_resultant_length <- function(angles) {
  rs_stats_circular_resultant_length(ensure_real_vec(angles, "angles"))
}

#' Rayleigh Test of Circular Uniformity via StatOxide
#'
#' Tests the null hypothesis of uniformity around the circle against a unimodal
#' von Mises alternative via `so_stats::rayleigh_test`.
#'
#' @param angles Numeric vector of angles in radians.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_rayleigh_test <- function(angles) {
  raw <- rs_stats_rayleigh_test(ensure_real_vec(angles, "angles"))
  new_so_htest(raw, data_name = deparse(substitute(angles)))
}

#' Watson-Williams Multi-Sample Circular Mean Direction Test via StatOxide
#'
#' Tests equality of mean directions across `k >= 2` circular samples via
#' `so_stats::watson_williams_test`.
#'
#' @param groups List of numeric vectors of angles in radians.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_watson_williams_test <- function(groups) {
  raw <- rs_stats_watson_williams_test(stats_ensure_groups(groups))
  new_so_htest(raw, data_name = deparse(substitute(groups)))
}

# ---------------------------------------------------------------------------
# Group 18: Track 4 ROC, Precision-Recall, DeLong & Reclassification
# ---------------------------------------------------------------------------

#' Receiver Operating Characteristic (ROC) Curve & AUC via StatOxide
#'
#' Computes exact empirical ROC curve thresholds, TPR, FPR, specificity, PPV,
#' NPV, and trapezoidal AUC via `so_stats::roc_curve`.
#'
#' @param labels Binary outcome vector (logical or 0/1 integer/numeric).
#' @param scores Numeric predictor score vector matching `labels`.
#' @param direction Score direction: `"controls_lt_cases"` (default, higher score = case),
#'   `"controls_gt_cases"`, or `"auto"`.
#' @returns Named list with `thresholds`, `tpr`, `fpr`, `specificity`, `ppv`,
#'   `npv`, `auc`, `direction`, `n_pos`, and `n_neg`.
#' @export
so_roc_curve <- function(labels, scores, direction = "controls_lt_cases") {
  rs_stats_roc_curve(
    labels,
    ensure_real_vec(scores, "scores"),
    as.character(direction)[1L]
  )
}

#' DeLong Exact Nonparametric ROC AUC Confidence Interval via StatOxide
#'
#' Computes Sun-Xu O(n log n) DeLong AUC variance and normal or logit-scale
#' confidence interval via `so_stats::delong_roc_ci`.
#'
#' @param labels Binary outcome vector (logical or 0/1 integer/numeric).
#' @param scores Numeric predictor score vector.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @param method Confidence interval scale: `"delong"` (default) or `"logit"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `auc`, `std_error`, `variance`, `conf_int`, `method`,
#'   `direction`, `n_pos`, and `n_neg`.
#' @export
so_delong_roc_ci <- function(
  labels,
  scores,
  direction = "controls_lt_cases",
  method = "delong",
  alpha = 0.05
) {
  rs_stats_delong_roc_ci(
    labels,
    ensure_real_vec(scores, "scores"),
    as.character(direction)[1L],
    as.character(method)[1L],
    stats_as_double1(alpha, "alpha")
  )
}

#' Multi-Model DeLong AUC Covariance Matrix via StatOxide
#'
#' Computes AUCs and the full `K x K` DeLong covariance matrix for `K` models
#' evaluated on the same cohort via `so_stats::delong_covariance_matrix`.
#'
#' @param labels Binary outcome vector of length `n`.
#' @param scores_mat Numeric `n x K` matrix of model scores.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @returns Named list with `aucs`, `covariance`, `n_pos`, and `n_neg`.
#' @export
so_delong_covariance_matrix <- function(labels, scores_mat, direction = "controls_lt_cases") {
  rs_stats_delong_covariance_matrix(
    labels,
    ensure_real_matrix(scores_mat, "scores_mat"),
    as.character(direction)[1L]
  )
}

#' Paired DeLong Test for Two Correlated ROC Curves via StatOxide
#'
#' Compares two models' AUCs on the same cohort accounting for covariance via
#' `so_stats::delong_test_paired`.
#'
#' @param labels Binary outcome vector of length `n`.
#' @param scores_1 Numeric score vector for model 1.
#' @param scores_2 Numeric score vector for model 2.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `auc_1`, `auc_2`, `diff`, `std_error`, `cov_12`,
#'   `statistic`, `df`, `p_value`, `conf_int`, `alternative`, and `paired`.
#' @export
so_delong_test_paired <- function(
  labels,
  scores_1,
  scores_2,
  direction = "controls_lt_cases",
  alternative = c("two.sided", "less", "greater"),
  alpha = 0.05
) {
  alternative <- match.arg(alternative)
  rs_stats_delong_test_paired(
    labels,
    ensure_real_vec(scores_1, "scores_1"),
    ensure_real_vec(scores_2, "scores_2"),
    as.character(direction)[1L],
    alternative,
    stats_as_double1(alpha, "alpha")
  )
}

#' Unpaired DeLong Test for Two Independent ROC Curves via StatOxide
#'
#' Compares two models' AUCs across independent cohorts via
#' `so_stats::delong_test_unpaired`.
#'
#' @param labels_1 Binary outcome vector for cohort 1.
#' @param scores_1 Numeric score vector for cohort 1.
#' @param labels_2 Binary outcome vector for cohort 2.
#' @param scores_2 Numeric score vector for cohort 2.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `auc_1`, `auc_2`, `diff`, `std_error`, `cov_12`,
#'   `statistic`, `df`, `p_value`, `conf_int`, `alternative`, and `paired`.
#' @export
so_delong_test_unpaired <- function(
  labels_1,
  scores_1,
  labels_2,
  scores_2,
  direction = "controls_lt_cases",
  alternative = c("two.sided", "less", "greater"),
  alpha = 0.05
) {
  alternative <- match.arg(alternative)
  rs_stats_delong_test_unpaired(
    labels_1,
    ensure_real_vec(scores_1, "scores_1"),
    labels_2,
    ensure_real_vec(scores_2, "scores_2"),
    as.character(direction)[1L],
    alternative,
    stats_as_double1(alpha, "alpha")
  )
}

#' Unified Paired or Unpaired DeLong ROC Comparison Test via StatOxide
#'
#' Compares two ROC curves via `so_stats::delong_roc_test`, dispatching to
#' paired or unpaired DeLong inference.
#'
#' @param labels_1 Binary outcome vector for model 1 (and model 2 when `paired = TRUE`).
#' @param scores_1 Numeric score vector for model 1.
#' @param scores_2 Numeric score vector for model 2.
#' @param labels_2 Optional binary outcome vector for model 2 (required when `paired = FALSE`).
#' @param paired Logical; are scores paired on the same subjects? Default `TRUE`.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`, or `"greater"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `auc_1`, `auc_2`, `diff`, `std_error`, `cov_12`,
#'   `statistic`, `df`, `p_value`, `conf_int`, `alternative`, and `paired`.
#' @export
so_delong_roc_test <- function(
  labels_1,
  scores_1,
  scores_2,
  labels_2 = NULL,
  paired = TRUE,
  direction = "controls_lt_cases",
  alternative = c("two.sided", "less", "greater"),
  alpha = 0.05
) {
  alternative <- match.arg(alternative)
  rs_stats_delong_roc_test(
    labels_1,
    ensure_real_vec(scores_1, "scores_1"),
    ensure_real_vec(scores_2, "scores_2"),
    isTRUE(paired),
    as.character(direction)[1L],
    alternative,
    stats_as_double1(alpha, "alpha"),
    labels_2
  )
}

#' Partial ROC Area Under the Curve (pAUC) via StatOxide
#'
#' Computes partial ROC AUC over a specified specificity, sensitivity, or FPR
#' sub-interval with optional McClish (1989) standardization via
#' `so_stats::partial_auc`.
#'
#' @param labels Binary outcome vector.
#' @param scores Numeric predictor score vector.
#' @param range Length-2 numeric vector `c(low, high)` inside `[0, 1]`.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @param focus Axis focus: `"specificity"` (default), `"sensitivity"`, or `"fpr"`.
#' @param mcclish_correct Logical; compute McClish standardized pAUC in `[0.5, 1]`? Default `FALSE`.
#' @returns Named list with `partial_auc`, `corrected_partial_auc`, `focus`,
#'   `range`, `min_area`, and `max_area`.
#' @export
so_partial_auc <- function(
  labels,
  scores,
  range,
  direction = "controls_lt_cases",
  focus = "specificity",
  mcclish_correct = FALSE
) {
  rng <- ensure_real_vec(range, "range")
  if (length(rng) != 2L) {
    stop("`range` must be a numeric vector of length 2.", call. = FALSE)
  }
  rs_stats_partial_auc(
    labels,
    ensure_real_vec(scores, "scores"),
    rng[1L],
    rng[2L],
    as.character(direction)[1L],
    as.character(focus)[1L],
    isTRUE(mcclish_correct)
  )
}

#' Precision-Recall Curve (PRC) via StatOxide
#'
#' Computes the Precision-Recall curve, Average Precision, and Davis-Goadrich
#' nonlinearly interpolated PR-AUC via `so_stats::prc_curve`.
#'
#' @param labels Binary outcome vector.
#' @param scores Numeric predictor score vector.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @returns Named list with `thresholds`, `precision`, `recall`, `auc_ap`,
#'   `auc_davis_goadrich`, `n_pos`, and `n_neg`.
#' @export
so_prc_curve <- function(labels, scores, direction = "controls_lt_cases") {
  rs_stats_prc_curve(
    labels,
    ensure_real_vec(scores, "scores"),
    as.character(direction)[1L]
  )
}

#' Precision-Recall Area Under the Curve (PR-AUC) via StatOxide
#'
#' Computes Davis-Goadrich or Average Precision PR-AUC via `so_stats::prc_auc`.
#'
#' @param labels Binary outcome vector.
#' @param scores Numeric predictor score vector.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @param method Integration method: `"davis_goadrich"` (default) or `"average_precision"`.
#' @returns Numeric scalar PR-AUC.
#' @export
so_prc_auc <- function(
  labels,
  scores,
  direction = "controls_lt_cases",
  method = "davis_goadrich"
) {
  rs_stats_prc_auc(
    labels,
    ensure_real_vec(scores, "scores"),
    as.character(direction)[1L],
    as.character(method)[1L]
  )
}

#' Optimal ROC Operating Cutoff via StatOxide
#'
#' Selects the optimal diagnostic cutoff maximizing Youden's J, minimizing
#' distance to `(0, 1)`, maximizing F1, or minimizing expected misclassification
#' cost via `so_stats::optimal_roc_cutoff`.
#'
#' @param labels Binary outcome vector.
#' @param scores Numeric predictor score vector.
#' @param direction Score direction: `"controls_lt_cases"` (default), `"controls_gt_cases"`, or `"auto"`.
#' @param criterion Cutoff criterion: `"youden"` (default), `"closest_top_left"`,
#'   `"f1_max"`, or `"cost_weighted"`.
#' @param fp_cost Positive false-positive cost for `"cost_weighted"` (default `1.0`).
#' @param fn_cost Positive false-negative cost for `"cost_weighted"` (default `1.0`).
#' @param prevalence Optional prior event prevalence in `(0, 1)` for `"cost_weighted"`.
#' @returns Named list with `threshold`, `sensitivity`, `specificity`, `ppv`,
#'   `npv`, `score`, `criterion`, and `direction`.
#' @export
so_optimal_roc_cutoff <- function(
  labels,
  scores,
  direction = "controls_lt_cases",
  criterion = "youden",
  fp_cost = 1.0,
  fn_cost = 1.0,
  prevalence = NULL
) {
  rs_stats_optimal_roc_cutoff(
    labels,
    ensure_real_vec(scores, "scores"),
    as.character(direction)[1L],
    as.character(criterion)[1L],
    stats_as_double1(fp_cost, "fp_cost"),
    stats_as_double1(fn_cost, "fn_cost"),
    stats_as_opt_double1(prevalence, "prevalence")
  )
}

#' Net Reclassification Improvement (NRI) & Integrated Discrimination Improvement (IDI) via StatOxide
#'
#' Computes Pencina et al. (2008) continuous or categorical NRI and IDI with
#' asymptotic standard errors, z-tests, and confidence intervals via
#' `so_stats::nri_idi`.
#'
#' @param labels Binary event indicator vector.
#' @param prob_old Numeric predicted risk probabilities from baseline model.
#' @param prob_new Numeric predicted risk probabilities from updated model.
#' @param cutoffs Optional strictly increasing numeric risk category cutoffs in `(0, 1)`
#'   (if `NULL`, computes continuous/category-free NRI).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `nri`, `nri_events`, `nri_nonevents`, `nri_se`,
#'   `nri_z`, `nri_p_value`, `nri_ci`, `idi`, `idi_se`, `idi_z`, `idi_p_value`,
#'   `idi_ci`, `n_events`, and `n_nonevents`.
#' @export
so_nri_idi <- function(labels, prob_old, prob_new, cutoffs = NULL, alpha = 0.05) {
  rs_stats_nri_idi(
    labels,
    ensure_real_vec(prob_old, "prob_old"),
    ensure_real_vec(prob_new, "prob_new"),
    stats_as_double1(alpha, "alpha"),
    if (is.null(cutoffs)) NULL else ensure_real_vec(cutoffs, "cutoffs")
  )
}

# ---------------------------------------------------------------------------
# Group 19: Track 4 Meta-Analysis Extensions, Meta-Regression & NMA
# ---------------------------------------------------------------------------

#' Hartung-Knapp-Sidik-Jonkman (HKSJ) Random-Effects Meta-Analysis via StatOxide
#'
#' Computes HKSJ t-distribution adjusted random-effects meta-analysis via
#' `so_stats::meta_analysis_hksj`.
#'
#' @param effects Numeric vector of study effect estimates.
#' @param variances Numeric vector of strictly positive within-study variances.
#' @param method Tau-squared estimator: `"reml"` (default), `"dl"`, `"pm"`, or `"fixed"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param truncate_q_at_1 Logical; apply ad-hoc truncation `q_eff = max(1, q_scale)`? Default `FALSE`.
#' @returns Named list with `base`, `q_scale`, `q_eff`, `std_error`, `t_stat`,
#'   `df`, `p_value`, `conf_int`, and `truncated_at_1`.
#' @export
so_meta_analysis_hksj <- function(
  effects,
  variances,
  method = "reml",
  alpha = 0.05,
  truncate_q_at_1 = FALSE
) {
  rs_stats_meta_analysis_hksj(
    ensure_real_vec(effects, "effects"),
    ensure_real_vec(variances, "variances"),
    as.character(method)[1L],
    stats_as_double1(alpha, "alpha"),
    isTRUE(truncate_q_at_1)
  )
}

#' Mixed-Effects Meta-Regression (`MetaRegression`) via StatOxide
#'
#' Fits fixed- or mixed-effects meta-regression with study moderators and
#' optional Knapp-Hartung (`knha`) adjustment via `so_stats::MetaRegression`.
#'
#' @param effects Numeric vector of `k` study effect estimates.
#' @param variances Numeric vector of `k` strictly positive study variances.
#' @param moderators Numeric `k x p` moderator matrix (or length-`k` vector).
#' @param method Tau-squared estimator: `"reml"` (default), `"ml"`, `"dl"`, `"pm"`, or `"fixed"`.
#' @param fit_intercept Logical; prepend intercept column? Default `TRUE`.
#' @param knha Logical; apply Knapp-Hartung t/F adjustment? Default `FALSE`.
#' @param truncate_knha_at_1 Logical; truncate KNHA scale factor at `>= 1`? Default `FALSE`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns An S3 object of class `"so_meta_regression"` containing estimated
#'   coefficients, SEs, test statistics, p-values, CIs, vcov, heterogeneity
#'   statistics (`tau2`, `q_e`, `q_m`, `i2`, `h2`, `r2`), and handle `.handle`.
#' @export
so_meta_regression <- function(
  effects,
  variances,
  moderators,
  method = "reml",
  fit_intercept = TRUE,
  knha = FALSE,
  truncate_knha_at_1 = FALSE,
  alpha = 0.05
) {
  mod_mat <- if (is.matrix(moderators)) {
    ensure_real_matrix(moderators, "moderators")
  } else {
    matrix(ensure_real_vec(moderators, "moderators"), ncol = 1L)
  }
  h <- MetaRegressionHandle$fit(
    ensure_real_vec(effects, "effects"),
    ensure_real_vec(variances, "variances"),
    mod_mat,
    as.character(method)[1L],
    isTRUE(fit_intercept),
    isTRUE(knha),
    isTRUE(truncate_knha_at_1),
    stats_as_double1(alpha, "alpha")
  )
  res <- h$results()
  res$.handle <- h
  structure(res, class = "so_meta_regression")
}

#' @export
predict.so_meta_regression <- function(object, newdata, ...) {
  mod_mat <- if (is.matrix(newdata)) {
    ensure_real_matrix(newdata, "newdata")
  } else {
    matrix(ensure_real_vec(newdata, "newdata"), ncol = 1L)
  }
  object$.handle$predict(mod_mat)
}

#' @export
print.so_meta_regression <- function(x, ...) {
  cat(sprintf(
    "StatOxide MetaRegression (method = %s, k = %d, p = %d, tau2 = %.4g, I2 = %.1f%%)\n",
    x$method,
    x$n_studies,
    x$n_params,
    x$tau2,
    100 * x$i2
  ))
  invisible(x)
}

#' Egger's Funnel-Plot Asymmetry Regression Test via StatOxide
#'
#' Performs classical or mixed-effects meta-regression Egger test for
#' small-study effects via `so_stats::egger_test`.
#'
#' @param effects Numeric vector of study effect estimates.
#' @param variances Numeric vector of strictly positive within-study variances.
#' @param model Test model: `"mixed_rma"` (default) or `"classical_lm"`.
#' @param method Tau-squared estimator when `model = "mixed_rma"`: `"reml"` (default),
#'   `"ml"`, `"dl"`, `"pm"`, or `"fixed"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `asymmetry`, `std_error`, `statistic`, `df`,
#'   `p_value`, `limit_estimate`, `conf_int`, and `model`.
#' @export
so_egger_test <- function(
  effects,
  variances,
  model = "mixed_rma",
  method = "reml",
  alpha = 0.05
) {
  rs_stats_egger_test(
    ensure_real_vec(effects, "effects"),
    ensure_real_vec(variances, "variances"),
    as.character(model)[1L],
    as.character(method)[1L],
    stats_as_double1(alpha, "alpha")
  )
}

#' Begg-Mazumdar Rank-Correlation Funnel Asymmetry Test via StatOxide
#'
#' Tests for publication bias via Kendall rank correlation between standardized
#' effects and variances via `so_stats::begg_mazumdar_test`.
#'
#' @param effects Numeric vector of study effect estimates.
#' @param variances Numeric vector of strictly positive within-study variances.
#' @returns An S3 object of class `"so_htest"`.
#' @export
so_begg_mazumdar_test <- function(effects, variances) {
  raw <- rs_stats_begg_mazumdar_test(
    ensure_real_vec(effects, "effects"),
    ensure_real_vec(variances, "variances")
  )
  new_so_htest(raw, data_name = "meta-analysis studies")
}

#' Duval-Tweedie Trim-and-Fill Publication-Bias Adjustment via StatOxide
#'
#' Estimates missing studies and recomputes pooled meta-analysis estimates via
#' `so_stats::trim_and_fill`.
#'
#' @param effects Numeric vector of study effect estimates.
#' @param variances Numeric vector of strictly positive within-study variances.
#' @param method Meta-analysis method: `"reml"` (default), `"dl"`, `"pm"`, or `"fixed"`.
#' @param estimator Missing-study estimator: `"l0"` (default) or `"r0"`.
#' @param side Funnel side for imputation: `"auto"` (default), `"left"`, or `"right"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns Named list with `side`, `estimator`, `k0`, `k0_se`, `p_k0`,
#'   `converged`, `iterations`, `original`, `filled`, `filled_effects`, and
#'   `filled_variances`.
#' @export
so_trim_and_fill <- function(
  effects,
  variances,
  method = "reml",
  estimator = "l0",
  side = "auto",
  alpha = 0.05
) {
  rs_stats_trim_and_fill(
    ensure_real_vec(effects, "effects"),
    ensure_real_vec(variances, "variances"),
    as.character(method)[1L],
    as.character(estimator)[1L],
    as.character(side)[1L],
    stats_as_double1(alpha, "alpha")
  )
}

#' Graph-Theoretical Network Meta-Analysis (`NmaModel`) via StatOxide
#'
#' Fits Rücker (2012) graph-theoretical frequentist Network Meta-Analysis with
#' Rücker-Schwarzer P-scores, heterogeneity decomposition (`Q_total = Q_within + Q_between`),
#' and node-splitting (`net_split`) via `so_stats::NmaModel`.
#'
#' @param study_id Character vector of study identifiers (one per pairwise contrast;
#'   multi-arm studies share the same `study_id`).
#' @param treat_1 Non-negative integer treatment IDs for arm 1 of each contrast.
#' @param treat_2 Non-negative integer treatment IDs for arm 2 of each contrast.
#' @param effect Numeric contrast treatment effects (`treat_1 - treat_2`).
#' @param std_error Numeric strictly positive contrast standard errors.
#' @param random_effects Logical; fit DerSimonian-Laird random-effects NMA (`TRUE`, default)
#'   or common-effect NMA (`FALSE`)?
#' @param small_values Direction for P-score ranking: `"undesirable"` (default, larger is better)
#'   or `"desirable"` (smaller is better).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param tol_multiarm Multi-arm consistency tolerance (default `1e-4`).
#' @returns An S3 object of class `"so_nma"` containing `league_effects`,
#'   `league_se`, `p_scores`, `tau2`, heterogeneity tests, and `net_split`
#'   (`data.frame`).
#' @export
so_nma <- function(
  study_id,
  treat_1,
  treat_2,
  effect,
  std_error,
  random_effects = TRUE,
  small_values = "undesirable",
  alpha = 0.05,
  tol_multiarm = 1e-4
) {
  sids <- as.character(study_id)
  if (anyNA(sids)) {
    stop("`study_id` must not contain NA values.", call. = FALSE)
  }
  raw <- rs_stats_nma(
    sids,
    treat_1,
    treat_2,
    ensure_real_vec(effect, "effect"),
    ensure_real_vec(std_error, "std_error"),
    isTRUE(random_effects),
    as.character(small_values)[1L],
    stats_as_double1(alpha, "alpha"),
    stats_as_double1(tol_multiarm, "tol_multiarm")
  )
  raw$net_split <- as.data.frame(raw$net_split, stringsAsFactors = FALSE)
  structure(raw, class = "so_nma")
}

#' @export
print.so_nma <- function(x, ...) {
  cat(sprintf(
    "StatOxide Network Meta-Analysis (%s, treatments = %d, studies = %d, tau2 = %.4g, I2 = %.1f%%)\n",
    if (isTRUE(x$random_effects)) "random-effects" else "fixed-effect",
    x$n_treatments,
    x$n_studies,
    x$tau2,
    100 * x$i2
  ))
  invisible(x)
}

# ---------------------------------------------------------------------------
# Group 20: Track 4 Design of Experiments (DoE)
# ---------------------------------------------------------------------------

#' General Full Factorial Experimental Design via StatOxide
#'
#' Generates a general mixed-level full factorial design matrix via
#' `so_stats::full_factorial`.
#'
#' @param levels Positive integer vector giving the number of levels per factor.
#' @returns Numeric design matrix with `prod(levels)` rows and `length(levels)` columns.
#' @export
so_full_factorial <- function(levels) {
  rs_stats_full_factorial(levels)
}

#' Two-Level Full Factorial (`2^k`) Design via StatOxide
#'
#' Generates a coded `{-1, +1}` two-level full factorial design via
#' `so_stats::full_factorial_2level`.
#'
#' @param k Positive integer number of factors.
#' @returns Numeric `2^k x k` design matrix with entries in `{-1, +1}`.
#' @export
so_full_factorial_2level <- function(k) {
  rs_stats_full_factorial_2level(stats_as_int1(k, "k"))
}

#' Regular `2^(k-p)` Fractional Factorial Design via StatOxide
#'
#' Generates a minimum-aberration or custom-generator regular fractional
#' factorial design with defining words, word-length pattern, resolution, and
#' alias structure via `so_stats::fractional_factorial`.
#'
#' @param k Positive integer total number of factors.
#' @param p Non-negative integer number of generators (`k - p >= 1`).
#' @param generators Optional integer vector of `p` bitmask generators.
#' @returns Named list with `design`, `k`, `p`, `generators`, `defining_words`,
#'   `word_length_pattern`, `resolution`, and `aliases`.
#' @export
so_fractional_factorial <- function(k, p, generators = NULL) {
  rs_stats_fractional_factorial(
    stats_as_int1(k, "k"),
    stats_as_int1(p, "p"),
    generators
  )
}

#' Plackett-Burman Orthogonal Screening Design via StatOxide
#'
#' Generates a saturated Plackett-Burman two-level screening design for `k`
#' factors via `so_stats::plackett_burman`.
#'
#' @param k Positive integer number of screening factors.
#' @returns Numeric design matrix with entries in `{-1, +1}`.
#' @export
so_plackett_burman <- function(k) {
  rs_stats_plackett_burman(stats_as_int1(k, "k"))
}

#' Central Composite Response Surface Design (CCD) via StatOxide
#'
#' Generates circumscribed (CCC), face-centered (CCF), or inscribed (CCI)
#' central composite designs via `so_stats::central_composite`.
#'
#' @param k Positive integer number of factors (`k >= 2`).
#' @param kind CCD type: `"circumscribed"` (default), `"face_centered"`, or `"inscribed"`.
#' @param alpha Axial distance rule (`"rotatable"` default, `"spherical"`, `"orthogonal"`)
#'   or a positive numeric scalar custom axial distance.
#' @param n_center Non-negative integer number of center runs (default `4L`).
#' @param fraction_p Non-negative integer fractional factorial reduction `p` (default `0L`).
#' @returns Named list with `design`, `alpha`, `n_factorial`, `n_axial`, and `n_center`.
#' @export
so_central_composite <- function(
  k,
  kind = "circumscribed",
  alpha = "rotatable",
  n_center = 4L,
  fraction_p = 0L
) {
  if (is.numeric(alpha) && length(alpha) == 1L) {
    alpha_rule <- "custom"
    custom_alpha <- as.double(alpha)[1L]
  } else if (is.character(alpha) && length(alpha) == 1L && !is.na(alpha)) {
    alpha_rule <- alpha
    custom_alpha <- NULL
  } else {
    stop("`alpha` must be 'rotatable', 'spherical', 'orthogonal', or a positive numeric value.", call. = FALSE)
  }
  rs_stats_central_composite(
    stats_as_int1(k, "k"),
    as.character(kind)[1L],
    alpha_rule,
    stats_as_int1(n_center, "n_center"),
    stats_as_int1(fraction_p, "fraction_p"),
    custom_alpha
  )
}

#' Box-Behnken Three-Level Response Surface Design via StatOxide
#'
#' Generates a spherical three-level Box-Behnken design avoiding extreme corner
#' points via `so_stats::box_behnken`.
#'
#' @param k Integer number of factors (`k >= 3`).
#' @param n_center Non-negative integer number of center runs (default `3L`).
#' @returns Numeric design matrix with entries in `{-1, 0, +1}`.
#' @export
so_box_behnken <- function(k, n_center = 3L) {
  rs_stats_box_behnken(
    stats_as_int1(k, "k"),
    stats_as_int1(n_center, "n_center")
  )
}

#' Expand Experimental Factors into Polynomial Model Matrix via StatOxide
#'
#' Expands coded factor matrix `factors` into a linear, two-factor interaction,
#' or full quadratic response-surface model matrix via
#' `so_stats::expand_design_model`.
#'
#' @param factors Numeric `n x k` coded factor matrix.
#' @param model Expansion model: `"quadratic"` (default), `"interaction"`, or `"linear"`.
#' @returns Numeric expanded design model matrix including intercept column.
#' @export
so_expand_design_model <- function(factors, model = "quadratic") {
  rs_stats_expand_design_model(
    ensure_real_matrix(factors, "factors"),
    as.character(model)[1L]
  )
}

#' Fedorov Exchange D-/A-/I-Optimal Experimental Design via StatOxide
#'
#' Selects an `n_runs`-row subset from `candidates` optimizing D-, A-, or
#' I-optimality via `so_stats::optimal_design`.
#'
#' @param candidates Numeric `N x p` candidate model matrix.
#' @param n_runs Positive integer number of runs to select (`p <= n_runs <= N`).
#' @param criterion Optimality criterion: `"d"` (default), `"a"`, or `"i"`.
#' @param n_starts Positive integer multi-start count (default `10L`).
#' @param max_iter Positive integer Fedorov exchange iterations per start (default `200L`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @param moment_matrix Optional `p x p` symmetric PSD moment matrix for `criterion = "i"`.
#' @returns Named list with `selected_indices` (1-based), `design`, `info_matrix`,
#'   `d_eff`, `a_eff`, `g_eff`, `i_crit`, `log_det`, `trace_inv`, and `iterations`.
#' @export
so_optimal_design <- function(
  candidates,
  n_runs,
  criterion = "d",
  n_starts = 10L,
  max_iter = 200L,
  seed = 42L,
  moment_matrix = NULL
) {
  rs_stats_optimal_design(
    ensure_real_matrix(candidates, "candidates"),
    stats_as_int1(n_runs, "n_runs"),
    as.character(criterion)[1L],
    stats_as_int1(n_starts, "n_starts"),
    stats_as_int1(max_iter, "max_iter"),
    stats_as_int1(seed, "seed"),
    if (is.null(moment_matrix)) NULL else ensure_real_matrix(moment_matrix, "moment_matrix")
  )
}

# ---------------------------------------------------------------------------
# Group 21: Track 4 Statistical Process Control (SPC)
# ---------------------------------------------------------------------------

#' Exact Shewhart Control Chart Constants via StatOxide
#'
#' Computes exact unbiasing and control-limit factors (`c4`, `d2`, `d3`, `a2`,
#' `a3`, `b3`, `b4`, `d3_factor`, `d4_factor`) for subgroup size `n` via
#' `so_stats::spc_constants`.
#'
#' @param n Integer subgroup size (`n >= 2L`).
#' @returns Named list of Shewhart SPC constants.
#' @export
so_spc_constants <- function(n) {
  rs_stats_spc_constants(stats_as_int1(n, "n"))
}

#' Evaluate Western Electric / Nelson / qcc Run Rules via StatOxide
#'
#' Evaluates standard SPC run-rule presets on a sequence of plotted statistics
#' via `so_stats::evaluate_spc_rules`.
#'
#' @param values Numeric vector of plotted control-chart statistics.
#' @param center Numeric vector (or scalar recycled to `length(values)`) of center-line values.
#' @param sigma Numeric vector (or scalar recycled to `length(values)`) of 1-sigma standard errors.
#' @param preset Rule preset: `"nelson"` (default), `"western_electric"`, or `"qcc"`.
#' @returns A `data.frame` with columns `index` (1-based) and `rule`.
#' @export
so_evaluate_spc_rules <- function(values, center, sigma, preset = "nelson") {
  vv <- ensure_real_vec(values, "values")
  cv <- ensure_real_vec(center, "center")
  sv <- ensure_real_vec(sigma, "sigma")
  if (length(cv) == 1L) {
    cv <- rep(cv, length(vv))
  }
  if (length(sv) == 1L) {
    sv <- rep(sv, length(vv))
  }
  raw <- rs_stats_evaluate_spc_rules(vv, cv, sv, as.character(preset)[1L])
  as.data.frame(raw, stringsAsFactors = FALSE)
}

#' Shewhart Xbar-R Control Chart via StatOxide
#'
#' Computes paired Xbar (mean) and R (range) Shewhart charts via
#' `so_stats::xbar_r_chart`.
#'
#' @param subgroups Numeric `m x n` matrix where each row is a rational subgroup (`n >= 2`).
#' @returns Named list with `primary` (Xbar chart) and `dispersion` (R chart).
#' @export
so_xbar_r_chart <- function(subgroups) {
  rs_stats_xbar_r_chart(ensure_real_matrix(subgroups, "subgroups"))
}

#' Shewhart Xbar-S Control Chart via StatOxide
#'
#' Computes paired Xbar (mean) and S (standard deviation) Shewhart charts via
#' `so_stats::xbar_s_chart`.
#'
#' @param subgroups Numeric `m x n` matrix where each row is a rational subgroup (`n >= 2`).
#' @returns Named list with `primary` (Xbar chart) and `dispersion` (S chart).
#' @export
so_xbar_s_chart <- function(subgroups) {
  rs_stats_xbar_s_chart(ensure_real_matrix(subgroups, "subgroups"))
}

#' Individuals and Moving-Range (I-MR) Control Chart via StatOxide
#'
#' Computes paired Individuals (I) and Moving-Range (MR) Shewhart charts via
#' `so_stats::i_mr_chart`.
#'
#' @param values Numeric vector of individual measurements.
#' @returns Named list with `primary` (I chart) and `dispersion` (MR chart).
#' @export
so_i_mr_chart <- function(values) {
  rs_stats_i_mr_chart(ensure_real_vec(values, "values"))
}

#' Attribute p-Chart (Proportion Nonconforming) via StatOxide
#'
#' Computes variable-sample-size proportion nonconforming chart via
#' `so_stats::p_chart`.
#'
#' @param defects Non-negative integer vector of defect counts per subgroup.
#' @param sample_sizes Positive integer vector of subgroup sample sizes.
#' @returns Named list with `values`, `center`, `lcl`, `ucl`, `sigma_hat`, and
#'   1-based `out_of_control` indices.
#' @export
so_p_chart <- function(defects, sample_sizes) {
  rs_stats_p_chart(defects, sample_sizes)
}

#' Attribute np-Chart (Count Nonconforming) via StatOxide
#'
#' Computes constant-sample-size count nonconforming chart via
#' `so_stats::np_chart`.
#'
#' @param defects Non-negative integer vector of nonconforming counts.
#' @param sample_size Constant positive integer subgroup sample size.
#' @returns Named list with `values`, `center`, `lcl`, `ucl`, `sigma_hat`, and
#'   1-based `out_of_control` indices.
#' @export
so_np_chart <- function(defects, sample_size) {
  rs_stats_np_chart(defects, stats_as_int1(sample_size, "sample_size"))
}

#' Attribute c-Chart (Nonconformities per Constant Unit) via StatOxide
#'
#' Computes Poisson c-chart via `so_stats::c_chart`.
#'
#' @param counts Non-negative integer vector of defect counts.
#' @returns Named list with `values`, `center`, `lcl`, `ucl`, `sigma_hat`, and
#'   1-based `out_of_control` indices.
#' @export
so_c_chart <- function(counts) {
  rs_stats_c_chart(counts)
}

#' Attribute u-Chart (Nonconformities per Inspection Unit) via StatOxide
#'
#' Computes variable-area Poisson u-chart via `so_stats::u_chart`.
#'
#' @param counts Non-negative integer vector of defect counts.
#' @param units Strictly positive numeric vector of inspection unit sizes.
#' @returns Named list with `values`, `center`, `lcl`, `ucl`, `sigma_hat`, and
#'   1-based `out_of_control` indices.
#' @export
so_u_chart <- function(counts, units) {
  rs_stats_u_chart(counts, ensure_real_vec(units, "units"))
}

#' Exponentially Weighted Moving Average (EWMA) Control Chart via StatOxide
#'
#' Computes Roberts EWMA chart with exact finite-time control limits via
#' `so_stats::ewma_chart`.
#'
#' @param values Numeric vector of observations.
#' @param lambda Smoothing weight in `(0, 1]` (default `0.2`).
#' @param l_factor Control limit width multiplier `L > 0` (default `3.0`).
#' @param target Optional known in-control target mean (estimated if `NULL`).
#' @param sigma Optional known in-control standard deviation (estimated if `NULL`).
#' @returns Named list with `ewma`, `target`, `sigma`, `lcl`, `ucl`,
#'   1-based `out_of_control`, `lambda`, and `l_factor`.
#' @export
so_ewma_chart <- function(values, lambda = 0.2, l_factor = 3.0, target = NULL, sigma = NULL) {
  rs_stats_ewma_chart(
    ensure_real_vec(values, "values"),
    stats_as_double1(lambda, "lambda"),
    stats_as_double1(l_factor, "l_factor"),
    stats_as_opt_double1(target, "target"),
    stats_as_opt_double1(sigma, "sigma")
  )
}

#' Two-Sided Tabular CUSUM Control Chart via StatOxide
#'
#' Computes Page's two-sided tabular CUSUM chart via `so_stats::cusum_chart`.
#'
#' @param values Numeric vector of observations.
#' @param k_slack Reference/slack value in sigma units (default `0.5`).
#' @param h_limit Decision interval in sigma units (default `5.0`).
#' @param target Optional known target mean (estimated if `NULL`).
#' @param sigma Optional known standard deviation (estimated if `NULL`).
#' @returns Named list with `c_plus`, `c_minus`, `target`, `sigma`, `k_slack`,
#'   `h_limit`, `upper_alarms`, `lower_alarms`, and `out_of_control` (1-based).
#' @export
so_cusum_chart <- function(values, k_slack = 0.5, h_limit = 5.0, target = NULL, sigma = NULL) {
  rs_stats_cusum_chart(
    ensure_real_vec(values, "values"),
    stats_as_double1(k_slack, "k_slack"),
    stats_as_double1(h_limit, "h_limit"),
    stats_as_opt_double1(target, "target"),
    stats_as_opt_double1(sigma, "sigma")
  )
}

#' Multivariate Hotelling T-Squared Control Chart via StatOxide
#'
#' Computes Phase I (Beta) or Phase II (F) Hotelling T^2 multivariate control
#' chart via `so_stats::hotelling_t2_chart`.
#'
#' @param data Numeric `N x p` observation matrix.
#' @param subgroup_size Positive integer subgroup size `n` (default `1L`).
#' @param phase Control chart phase: `"phase1"` (default) or `"phase2"`.
#' @param alpha False-alarm rate in `(0, 1)` (default `0.0027`).
#' @param reference_data Optional `N_ref x p` Phase I reference matrix for `"phase2"`.
#' @returns Named list with `t2`, `ucl`, 1-based `out_of_control`, `mean`, `cov`,
#'   `phase`, `n_ref_subgroups`, and `subgroup_size`.
#' @export
so_hotelling_t2_chart <- function(
  data,
  subgroup_size = 1L,
  phase = "phase1",
  alpha = 0.0027,
  reference_data = NULL
) {
  rs_stats_hotelling_t2_chart(
    ensure_real_matrix(data, "data"),
    stats_as_int1(subgroup_size, "subgroup_size"),
    as.character(phase)[1L],
    stats_as_double1(alpha, "alpha"),
    if (is.null(reference_data)) NULL else ensure_real_matrix(reference_data, "reference_data")
  )
}

#' Multivariate EWMA (MEWMA) Control Chart via StatOxide
#'
#' Computes Lowry et al. (1992) Multivariate EWMA chart via `so_stats::mewma_chart`.
#'
#' @param data Numeric `m x p` multivariate observation matrix.
#' @param r Smoothing parameter in `(0, 1]` (default `0.2`).
#' @param mu_0 Numeric length-`p` in-control mean vector.
#' @param sigma_0 Numeric `p x p` SPD in-control covariance matrix.
#' @param h_limit Optional explicit positive UCL threshold (calibrated from `alpha` if `NULL`).
#' @param alpha False-alarm rate in `(0, 1)` when `h_limit` is `NULL` (default `0.0027`).
#' @returns Named list with `t2`, `ucl`, 1-based `out_of_control`, and `r`.
#' @export
so_mewma_chart <- function(data, r = 0.2, mu_0, sigma_0, h_limit = NULL, alpha = 0.0027) {
  rs_stats_mewma_chart(
    ensure_real_matrix(data, "data"),
    stats_as_double1(r, "r"),
    ensure_real_vec(mu_0, "mu_0"),
    ensure_real_matrix(sigma_0, "sigma_0"),
    stats_as_double1(alpha, "alpha"),
    stats_as_opt_double1(h_limit, "h_limit")
  )
}

#' Process Capability Indices (`Cp`, `Cpk`, `Cpm`, `Pp`, `Ppk`) via StatOxide
#'
#' Computes short-term and long-term process capability indices with exact
#' chi-squared, Bissell, and exact noncentral-t confidence intervals via
#' `so_stats::process_capability`.
#'
#' @param data Numeric vector of process measurements.
#' @param lsl Lower specification limit.
#' @param usl Upper specification limit (`lsl < usl`).
#' @param target Optional target value for Taguchi `Cpm`.
#' @param sigma_within Optional known/subgroup within-sigma (must pair with `df_within`).
#' @param df_within Optional positive degrees of freedom for `sigma_within`.
#' @param alpha Significance level in `(0, 1)` for CIs (default `0.05`).
#' @returns Named list of capability indices, standard deviations, and CIs.
#' @export
so_process_capability <- function(
  data,
  lsl,
  usl,
  target = NULL,
  sigma_within = NULL,
  df_within = NULL,
  alpha = 0.05
) {
  rs_stats_process_capability(
    ensure_real_vec(data, "data"),
    stats_as_double1(lsl, "lsl"),
    stats_as_double1(usl, "usl"),
    stats_as_double1(alpha, "alpha"),
    stats_as_opt_double1(target, "target"),
    stats_as_opt_double1(sigma_within, "sigma_within"),
    stats_as_opt_double1(df_within, "df_within")
  )
}

#' Two-Way Crossed ANOVA Gage R&R Measurement Systems Analysis via StatOxide
#'
#' Performs AIAG MSA two-way random-effects crossed ANOVA Gage R&R with
#' optional interaction pooling via `so_stats::gage_rr_anova`.
#'
#' @param measurements Numeric vector of length `n_parts * n_operators * n_replicates`
#'   in row-major `(part, operator, replicate)` order.
#' @param n_parts Integer number of parts (`>= 2L`).
#' @param n_operators Integer number of operators (`>= 2L`).
#' @param n_replicates Integer number of replicates per part-operator cell (`>= 2L`).
#' @param alpha_interaction Optional pooling threshold in `(0, 1)` (default `0.25`;
#'   set `NULL` to never pool interaction).
#' @returns Named list with ANOVA sums/mean squares, variance components,
#'   `pct_grr`, `pct_contribution`, and `ndc`.
#' @export
so_gage_rr_anova <- function(
  measurements,
  n_parts,
  n_operators,
  n_replicates,
  alpha_interaction = 0.25
) {
  rs_stats_gage_rr_anova(
    ensure_real_vec(measurements, "measurements"),
    stats_as_int1(n_parts, "n_parts"),
    stats_as_int1(n_operators, "n_operators"),
    stats_as_int1(n_replicates, "n_replicates"),
    stats_as_opt_double1(alpha_interaction, "alpha_interaction")
  )
}

# ---------------------------------------------------------------------------
# Group 22: Track 4 Optimal Transport & Kernel Two-Sample Distances
# ---------------------------------------------------------------------------

#' 1D Energy Distance via StatOxide
#'
#' Computes exact 1D Szekely-Rizzo energy distance in O((n + m) log(n + m))
#' with optional non-negative sample weights via `so_stats::energy_distance_1d`.
#'
#' @param u Numeric vector for sample 1.
#' @param v Numeric vector for sample 2.
#' @param u_weights Optional non-negative weights for `u`.
#' @param v_weights Optional non-negative weights for `v`.
#' @returns Numeric scalar energy distance.
#' @export
so_energy_distance_1d <- function(u, v, u_weights = NULL, v_weights = NULL) {
  rs_stats_energy_distance_1d(
    ensure_real_vec(u, "u"),
    ensure_real_vec(v, "v"),
    if (is.null(u_weights)) NULL else ensure_real_vec(u_weights, "u_weights"),
    if (is.null(v_weights)) NULL else ensure_real_vec(v_weights, "v_weights")
  )
}

#' Multivariate Two-Sample Energy Distance Permutation Test via StatOxide
#'
#' Tests equality of two multivariate distributions via Szekely-Rizzo energy
#' distance and exact permutation testing via `so_stats::energy_distance_test`.
#'
#' @param x Numeric `n_x x d` matrix (or length-`n_x` numeric vector).
#' @param y Numeric `n_y x d` matrix (or length-`n_y` numeric vector).
#' @param n_permutations Non-negative integer number of permutations (default `999L`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns Named list with `energy_distance`, `e_statistic`, `t_statistic`,
#'   `p_value`, `n_x`, `n_y`, `dim`, and `n_permutations`.
#' @export
so_energy_distance_test <- function(x, y, n_permutations = 999L, seed = 42L) {
  xm <- if (is.matrix(x)) ensure_real_matrix(x, "x") else matrix(ensure_real_vec(x, "x"), ncol = 1L)
  ym <- if (is.matrix(y)) ensure_real_matrix(y, "y") else matrix(ensure_real_vec(y, "y"), ncol = 1L)
  rs_stats_energy_distance_test(
    xm,
    ym,
    stats_as_int1(n_permutations, "n_permutations"),
    stats_as_int1(seed, "seed")
  )
}

#' Unbiased Squared Maximum Mean Discrepancy (`MMD_u^2`) via StatOxide
#'
#' Computes Gretton et al. (2012) unbiased squared MMD with RBF, Laplacian, or
#' polynomial kernels via `so_stats::mmd_u2`.
#'
#' @param x Numeric `n_x x d` matrix (or vector).
#' @param y Numeric `n_y x d` matrix (or vector).
#' @param kernel Kernel family: `"rbf"` (default), `"laplacian"`, or `"polynomial"`.
#' @param sigma Optional positive bandwidth for `"rbf"` / `"laplacian"` (median heuristic if `NULL`).
#' @param degree Positive integer degree for `"polynomial"` (default `3L`).
#' @param gamma Positive scale factor for `"polynomial"` (default `1.0`).
#' @param coef0 Non-negative offset for `"polynomial"` (default `1.0`).
#' @returns Numeric scalar unbiased squared MMD.
#' @export
so_mmd_u2 <- function(
  x,
  y,
  kernel = "rbf",
  sigma = NULL,
  degree = 3L,
  gamma = 1.0,
  coef0 = 1.0
) {
  xm <- if (is.matrix(x)) ensure_real_matrix(x, "x") else matrix(ensure_real_vec(x, "x"), ncol = 1L)
  ym <- if (is.matrix(y)) ensure_real_matrix(y, "y") else matrix(ensure_real_vec(y, "y"), ncol = 1L)
  rs_stats_mmd_u2(
    xm,
    ym,
    as.character(kernel)[1L],
    stats_as_int1(degree, "degree"),
    stats_as_double1(gamma, "gamma"),
    stats_as_double1(coef0, "coef0"),
    stats_as_opt_double1(sigma, "sigma")
  )
}

#' Kernel Maximum Mean Discrepancy (MMD) Two-Sample Test via StatOxide
#'
#' Performs Gretton et al. (2012) MMD two-sample test using permutation or
#' moment-matched Gamma null approximation via `so_stats::mmd_test`.
#'
#' @param x Numeric `n_x x d` matrix (or vector).
#' @param y Numeric `n_y x d` matrix (or vector).
#' @param kernel Kernel family: `"rbf"` (default), `"laplacian"`, or `"polynomial"`.
#' @param sigma Optional positive bandwidth for `"rbf"` / `"laplacian"`.
#' @param degree Positive integer degree for `"polynomial"` (default `3L`).
#' @param gamma Positive scale factor for `"polynomial"` (default `1.0`).
#' @param coef0 Non-negative offset for `"polynomial"` (default `1.0`).
#' @param method Null approximation: `"permutation"` (default) or `"gamma_approx"`.
#' @param n_permutations Positive integer permutation count when `method = "permutation"` (default `999L`).
#' @param seed Non-negative integer RNG seed (default `42L`).
#' @returns Named list with `mmd_u2`, `mmd_b2`, `statistic`, `p_value`,
#'   `bandwidth`, `n_x`, `n_y`, `dim`, and `method`.
#' @export
so_mmd_test <- function(
  x,
  y,
  kernel = "rbf",
  sigma = NULL,
  degree = 3L,
  gamma = 1.0,
  coef0 = 1.0,
  method = "permutation",
  n_permutations = 999L,
  seed = 42L
) {
  xm <- if (is.matrix(x)) ensure_real_matrix(x, "x") else matrix(ensure_real_vec(x, "x"), ncol = 1L)
  ym <- if (is.matrix(y)) ensure_real_matrix(y, "y") else matrix(ensure_real_vec(y, "y"), ncol = 1L)
  rs_stats_mmd_test(
    xm,
    ym,
    as.character(kernel)[1L],
    stats_as_int1(degree, "degree"),
    stats_as_double1(gamma, "gamma"),
    stats_as_double1(coef0, "coef0"),
    as.character(method)[1L],
    stats_as_int1(n_permutations, "n_permutations"),
    stats_as_int1(seed, "seed"),
    stats_as_opt_double1(sigma, "sigma")
  )
}

#' 1D p-Wasserstein Optimal Transport Distance via StatOxide
#'
#' Computes exact 1D `W_p` distance (`p >= 1`) with optional non-negative
#' weights via `so_stats::wasserstein_1d`.
#'
#' @param u Numeric vector for distribution 1.
#' @param v Numeric vector for distribution 2.
#' @param p Order `p >= 1` (default `1.0`, Earth Mover's Distance).
#' @param u_weights Optional non-negative weights for `u`.
#' @param v_weights Optional non-negative weights for `v`.
#' @returns Numeric scalar `W_p` distance.
#' @export
so_wasserstein_1d <- function(u, v, p = 1.0, u_weights = NULL, v_weights = NULL) {
  rs_stats_wasserstein_1d(
    ensure_real_vec(u, "u"),
    ensure_real_vec(v, "v"),
    stats_as_double1(p, "p"),
    if (is.null(u_weights)) NULL else ensure_real_vec(u_weights, "u_weights"),
    if (is.null(v_weights)) NULL else ensure_real_vec(v_weights, "v_weights")
  )
}

#' Log-Domain Stabilized Sinkhorn Entropic Optimal Transport via StatOxide
#'
#' Solves entropically regularized discrete optimal transport via
#' `so_stats::sinkhorn_ot`.
#'
#' @param a Numeric simplex probability vector of length `n`.
#' @param b Numeric simplex probability vector of length `m`.
#' @param cost Numeric `n x m` ground cost matrix.
#' @param reg Strictly positive entropic regularization parameter `epsilon` (default `0.1`).
#' @param max_iter Positive integer maximum Sinkhorn iterations (default `1000L`).
#' @param tol Positive marginal error convergence tolerance (default `1e-9`).
#' @returns Named list with `plan`, `transport_cost`, `regularized_cost`,
#'   `f_dual`, `g_dual`, `iterations`, `converged`, and `marginal_error`.
#' @export
so_sinkhorn_ot <- function(a, b, cost, reg = 0.1, max_iter = 1000L, tol = 1e-9) {
  rs_stats_sinkhorn_ot(
    ensure_real_vec(a, "a"),
    ensure_real_vec(b, "b"),
    ensure_real_matrix(cost, "cost"),
    stats_as_double1(reg, "reg"),
    stats_as_int1(max_iter, "max_iter"),
    stats_as_double1(tol, "tol")
  )
}

#' Debiased Sinkhorn Divergence (`S_eps(a, b)`) via StatOxide
#'
#' Computes the symmetric, positive-definite debiased Sinkhorn divergence
#' `OT_eps(a, b) - 0.5 * OT_eps(a, a) - 0.5 * OT_eps(b, b)` via
#' `so_stats::sinkhorn_divergence`.
#'
#' @param a Numeric simplex probability vector of length `n`.
#' @param b Numeric simplex probability vector of length `m`.
#' @param cost_ab Numeric `n x m` cross-cost matrix.
#' @param cost_aa Numeric `n x n` self-cost matrix for `a`.
#' @param cost_bb Numeric `m x m` self-cost matrix for `b`.
#' @param reg Strictly positive entropic regularization parameter `epsilon` (default `0.1`).
#' @param max_iter Positive integer maximum Sinkhorn iterations (default `1000L`).
#' @param tol Positive convergence tolerance (default `1e-9`).
#' @returns Named list with `divergence`, `ot_ab`, `ot_aa`, `ot_bb`, `converged`,
#'   and `marginal_error`.
#' @export
so_sinkhorn_divergence <- function(
  a,
  b,
  cost_ab,
  cost_aa,
  cost_bb,
  reg = 0.1,
  max_iter = 1000L,
  tol = 1e-9
) {
  rs_stats_sinkhorn_divergence(
    ensure_real_vec(a, "a"),
    ensure_real_vec(b, "b"),
    ensure_real_matrix(cost_ab, "cost_ab"),
    ensure_real_matrix(cost_aa, "cost_aa"),
    ensure_real_matrix(cost_bb, "cost_bb"),
    stats_as_double1(reg, "reg"),
    stats_as_int1(max_iter, "max_iter"),
    stats_as_double1(tol, "tol")
  )
}
