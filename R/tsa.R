#' Exact State-Space ARIMA / SARIMA Estimation via StatOxide
#'
#' Fits an `ARIMA(p, d, q)` or seasonal `SARIMA(p, d, q)(P, D, Q)[s]` model via
#' exact Harvey-Gardner Kalman MLE and Jones-Monahan stationarity/invertibility
#' transforms in `so-tsa`.
#'
#' @param y Numeric univariate time series vector.
#' @param order Length-3 integer vector `c(p, d, q)` (default `c(1L, 0L, 0L)`).
#' @param seasonal Length-4 integer vector `c(P, D, Q, s)` (default
#'   `c(0L, 0L, 0L, 0L)` for non-seasonal models).
#' @param include_constant Optional logical indicating whether to include a
#'   constant/drift term on the differenced series (`NULL` defaults to `TRUE`
#'   when `d + D == 0`, `FALSE` otherwise).
#' @param enforce_stationarity Logical; enforce stationarity and invertibility
#'   via PACF transforms? Default `TRUE`.
#' @returns An S3 object of class `c("so_arima", "so_fit")`.
#' @export
so_arima <- function(
  y,
  order = c(1L, 0L, 0L),
  seasonal = c(0L, 0L, 0L, 0L),
  include_constant = NULL,
  enforce_stationarity = TRUE
) {
  if (!is.numeric(order) || length(order) != 3L || anyNA(order)) {
    stop("`order` must be a length-3 non-negative integer vector c(p, d, q).", call. = FALSE)
  }
  if (!is.numeric(seasonal) || length(seasonal) != 4L || anyNA(seasonal)) {
    stop(
      "`seasonal` must be a length-4 non-negative integer vector c(P, D, Q, period).",
      call. = FALSE
    )
  }
  ord <- as.integer(order)
  seas <- as.integer(seasonal)
  inc_c <- if (is.null(include_constant)) NULL else isTRUE(include_constant)

  handle <- ArimaHandle$fit(
    ensure_real_vec(as.numeric(y), "y"),
    ord[1L],
    ord[2L],
    ord[3L],
    seas[1L],
    seas[2L],
    seas[3L],
    seas[4L],
    isTRUE(enforce_stationarity),
    inc_c
  )
  structure(
    list(
      .handle = handle,
      call = match.call(),
      order = ord,
      seasonal = seas
    ),
    class = c("so_arima", "so_fit")
  )
}

#' Multi-Step ARIMA Forecasting via StatOxide
#'
#' Generates exact h-step-ahead point forecasts, standard errors, and symmetric
#' Gaussian prediction intervals from a fitted [so_arima()] object.
#'
#' @param object A fitted `so_arima` model.
#' @param h Forecast horizon (positive integer, default `1L`).
#' @param level Prediction interval coverage level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_forecast"` containing `mean`, `se`,
#'   `lower`, `upper`, and `level`.
#' @export
so_forecast <- function(object, h = 1L, level = 0.95) {
  if (!inherits(object, "so_arima")) {
    stop("`object` must be a fitted `so_arima` model.", call. = FALSE)
  }
  res <- object$.handle$forecast(as.integer(h)[1L], as.double(level)[1L])
  class(res) <- "so_forecast"
  res
}

#' @export
print.so_forecast <- function(x, ...) {
  df <- data.frame(
    step = seq_along(x$mean),
    mean = x$mean,
    se = x$se,
    lower = x$lower,
    upper = x$upper
  )
  cat(sprintf("StatOxide ARIMA Forecast (%.0f%% intervals):\n", 100 * x$level))
  print(df, row.names = FALSE, ...)
  invisible(x)
}

#' Augmented Dickey-Fuller Unit-Root Test via StatOxide
#'
#' Runs the Augmented Dickey-Fuller (ADF) unit-root test with MacKinnon
#' (1994/2010) finite-sample critical values and approximate p-values via
#' `so-tsa`.
#'
#' @param x Numeric time series vector.
#' @param trend Deterministic trend specification: `"c"` (constant, default),
#'   `"n"` (no constant), or `"ct"` (constant + linear trend).
#' @param lag_rule Automatic lag selection rule when `lags` is `NULL`: `"aic"`
#'   (default), `"bic"`, or `"tstat"`.
#' @param max_lags Optional integer cap for automatic lag selection.
#' @param lags Optional fixed non-negative integer lag order (overrides
#'   `lag_rule`).
#' @returns An S3 object of class `c("so_adf_test", "so_htest")`.
#' @export
so_adf_test <- function(
  x,
  trend = c("c", "n", "ct"),
  lag_rule = c("aic", "bic", "tstat"),
  max_lags = NULL,
  lags = NULL
) {
  trend <- match.arg(trend)
  lag_rule <- match.arg(lag_rule)
  raw <- rs_tsa_adf_test(
    ensure_real_vec(as.numeric(x), "x"),
    trend,
    lag_rule,
    as_opt_int(max_lags, "max_lags"),
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      method = "Augmented Dickey-Fuller unit-root test",
      statistic = raw$statistic,
      p.value = raw$p_value,
      parameter = raw$used_lags,
      used_lags = raw$used_lags,
      nobs = raw$nobs,
      critical_values = raw$critical_values,
      ic_best = raw$ic_best,
      trend = raw$trend,
      alternative = "stationary",
      data.name = deparse(substitute(x))
    ),
    class = c("so_adf_test", "so_htest")
  )
}

#' FFT-Accelerated Sample Autocorrelation Function via StatOxide
#'
#' Computes sample autocorrelations `0..nlags`, Bartlett large-lag standard
#' errors, and 95% confidence bands via `so-tsa`.
#'
#' @param x Numeric time series vector.
#' @param nlags Maximum lag (defaults to `min(length(x) - 1L, floor(10 * log10(length(x))))`).
#' @param adjusted Logical; use unbiased `n - k` autocovariance denominators?
#'   Default `FALSE`.
#' @returns A named list with `lags`, `values`, `std_errors`, `conf_int_lower`,
#'   and `conf_int_upper`.
#' @export
so_acf <- function(x, nlags = NULL, adjusted = FALSE) {
  xv <- ensure_real_vec(as.numeric(x), "x")
  if (is.null(nlags)) {
    nlags <- min(length(xv) - 1L, max(1L, as.integer(floor(10 * log10(length(xv))))))
  }
  res <- rs_tsa_acf(xv, as.integer(nlags)[1L], isTRUE(adjusted))
  res$lags <- seq.int(0L, as.integer(nlags)[1L])
  res
}

#' Sample Partial Autocorrelation Function via StatOxide
#'
#' Computes sample partial autocorrelations `0..nlags` via exact Levinson-Durbin
#' Yule-Walker recursion (`pacf[1] = 1.0` at lag 0) in `so-tsa`.
#'
#' @param x Numeric time series vector.
#' @param nlags Maximum lag (defaults to `min(length(x) - 1L, floor(10 * log10(length(x))))`).
#' @returns Numeric vector of length `nlags + 1` corresponding to lags `0..nlags`.
#' @export
so_pacf <- function(x, nlags = NULL) {
  xv <- ensure_real_vec(as.numeric(x), "x")
  if (is.null(nlags)) {
    nlags <- min(length(xv) - 1L, max(1L, as.integer(floor(10 * log10(length(xv))))))
  }
  rs_tsa_pacf(xv, as.integer(nlags)[1L])
}
