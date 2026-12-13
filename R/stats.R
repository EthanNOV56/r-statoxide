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
