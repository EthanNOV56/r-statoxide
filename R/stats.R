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
