# Time series estimation, diagnostics, state-space modeling, multivariate
# econometrics, regime switching, volatility models, and dependent time-series
# inference (`so-tsa`).

# Internal helpers -------------------------------------------------------------

tsa_as_matrix_or_vec <- function(x, name = "x") {
  if (is.matrix(x)) {
    return(ensure_real_matrix(x, name))
  }
  if (is.data.frame(x)) {
    return(ensure_real_matrix(as.matrix(x), name))
  }
  xv <- ensure_real_vec(as.numeric(x), name)
  matrix(xv, ncol = 1L)
}

tsa_as_opt_matrix <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  tsa_as_matrix_or_vec(x, name)
}

tsa_as_opt_double <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite numeric scalar or NULL.", name), call. = FALSE)
  }
  as.double(x)[1L]
}

tsa_level_to_alpha <- function(level, name = "level") {
  lv <- as.double(level)[1L]
  if (!is.finite(lv) || lv <= 0.0 || lv >= 1.0) {
    stop(sprintf("`%s` must be finite and strictly inside (0, 1).", name), call. = FALSE)
  }
  1.0 - lv
}

tsa_prepare_time_matrix <- function(x, name) {
  if (is.list(x) && !is.data.frame(x)) {
    return(lapply(x, function(el) tsa_as_matrix_or_vec(el, name)))
  }
  tsa_as_matrix_or_vec(x, name)
}

tsa_prepare_time_vector <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.matrix(x)) {
    return(ensure_real_matrix(x, name))
  }
  if (is.data.frame(x)) {
    return(ensure_real_matrix(as.matrix(x), name))
  }
  ensure_real_vec(as.numeric(x), name)
}

tsa_as_mask_matrix <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.matrix(x)) {
    stop(sprintf("`%s` must be a numeric matrix (use NA for free entries).", name), call. = FALSE)
  }
  storage.mode(x) <- "double"
  x
}

tsa_default_nlags <- function(n) {
  min(n - 1L, max(1L, as.integer(floor(10 * log10(n)))))
}

# ARIMA / SARIMAX & Auto-ARIMA -------------------------------------------------

#' Exact State-Space ARIMA / SARIMAX Estimation via StatOxide
#'
#' Fits an `ARIMA(p, d, q)` or seasonal `SARIMAX(p, d, q)(P, D, Q)[s]` model via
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
#' @param exog Optional exogenous regressor vector or numeric matrix with
#'   `length(y)` rows.
#' @param max_iter Maximum optimizer iterations (default `250L`).
#' @param compute_se Logical; compute observed-Hessian standard errors and
#'   covariance matrix? Default `TRUE`.
#' @returns An S3 object of class `c("so_arima", "so_fit")`.
#' @export
so_arima <- function(
  y,
  order = c(1L, 0L, 0L),
  seasonal = c(0L, 0L, 0L, 0L),
  include_constant = NULL,
  enforce_stationarity = TRUE,
  exog = NULL,
  max_iter = 250L,
  compute_se = TRUE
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
    inc_c,
    tsa_as_opt_matrix(exog, "exog"),
    as_opt_int(max_iter, "max_iter"),
    isTRUE(compute_se)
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

#' Hyndman-Khandakar Stepwise Auto-ARIMA Selection via StatOxide
#'
#' Automatically selects non-seasonal and seasonal differencing orders and runs
#' stepwise information-criterion search (`AICc`, `AIC`, or `BIC`) to fit the
#' optimal `ARIMA` / `SARIMA` model in `so-tsa`.
#'
#' @param y Numeric univariate time series vector.
#' @param max_p Maximum non-seasonal AR order (default `5L`).
#' @param max_d Maximum non-seasonal differencing order (default `2L`).
#' @param max_q Maximum non-seasonal MA order (default `5L`).
#' @param d Optional fixed non-seasonal differencing order (`NULL` selects
#'   automatically).
#' @param period Seasonal period (`0L` for non-seasonal, default `0L`).
#' @param max_sp Maximum seasonal AR order (default `2L`).
#' @param max_sd Maximum seasonal differencing order (default `1L`).
#' @param max_sq Maximum seasonal MA order (default `2L`).
#' @param sd Optional fixed seasonal differencing order (`NULL` selects
#'   automatically).
#' @param criterion Information criterion for model selection: `"aicc"`
#'   (default), `"aic"`, or `"bic"`.
#' @param max_models Maximum candidate models evaluated during stepwise search
#'   (default `40L`).
#' @returns An S3 object of class `c("so_arima", "so_fit")` supporting `coef()`,
#'   `vcov()`, `confint()`, `summary()`, `residuals()`, `logLik()`, `predict()`,
#'   and [so_forecast()].
#' @export
so_auto_arima <- function(
  y,
  max_p = 5L,
  max_d = 2L,
  max_q = 5L,
  d = NULL,
  period = 0L,
  max_sp = 2L,
  max_sd = 1L,
  max_sq = 2L,
  sd = NULL,
  criterion = c("aicc", "aic", "bic"),
  max_models = 40L
) {
  criterion <- match.arg(criterion)
  handle <- ArimaHandle$fit_auto(
    ensure_real_vec(as.numeric(y), "y"),
    as.integer(max_p)[1L],
    as.integer(max_d)[1L],
    as.integer(max_q)[1L],
    as.integer(period)[1L],
    as.integer(max_sp)[1L],
    as.integer(max_sd)[1L],
    as.integer(max_sq)[1L],
    criterion,
    as.integer(max_models)[1L],
    as_opt_int(d, "d"),
    as_opt_int(sd, "sd")
  )
  diag <- handle$diagnostics()
  structure(
    list(
      .handle = handle,
      call = match.call(),
      order = as.integer(diag$order),
      seasonal = as.integer(diag$seasonal)
    ),
    class = c("so_arima", "so_fit")
  )
}

#' Multi-Step Forecasting via StatOxide
#'
#' Generates h-step-ahead point forecasts, standard errors, and prediction
#' intervals from a fitted [so_arima()], [so_auto_arima()], [so_tbats()],
#' [so_auto_ces()], intermittent demand ([so_croston_classic()],
#' [so_croston_sba()], [so_tsb()], [so_adida()], [so_imapa()]), or
#' [so_dfm_mq()] object.
#'
#' @param object A fitted StatOxide forecasting model (`so_arima`, `so_tbats`,
#'   `so_auto_ces`, `so_intermittent`, or `so_dfm_mq`).
#' @param h Forecast horizon (positive integer, default `1L`).
#' @param level Prediction interval coverage level in `(0, 1)` (default `0.95`,
#'   ignored for `so_dfm_mq` which returns state-space mean and covariance
#'   matrices).
#' @param exog_future Optional `h x k` matrix (or length-`h` vector) of future
#'   exogenous regressors when an `so_arima` model was fit with `exog`.
#' @returns An S3 object of class `"so_forecast"` (or `"so_ss_forecast"` for
#'   `so_dfm_mq`).
#' @export
so_forecast <- function(object, h = 1L, level = 0.95, exog_future = NULL) {
  h_int <- as.integer(h)[1L]
  if (inherits(object, "so_arima")) {
    res <- object$.handle$forecast(
      h_int,
      as.double(level)[1L],
      tsa_as_opt_matrix(exog_future, "exog_future")
    )
    class(res) <- "so_forecast"
    return(res)
  }
  if (inherits(object, c("so_tbats", "so_auto_ces", "so_intermittent"))) {
    alpha <- tsa_level_to_alpha(level, "level")
    res <- object$.handle$forecast(h_int, alpha)
    class(res) <- "so_forecast"
    return(res)
  }
  if (inherits(object, "so_dfm_mq")) {
    res <- object$.handle$forecast(h_int)
    class(res) <- "so_ss_forecast"
    return(res)
  }
  stop(
    "`object` must be a fitted `so_arima`, `so_tbats`, `so_auto_ces`, `so_intermittent`, or `so_dfm_mq` model.",
    call. = FALSE
  )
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
  cat(sprintf("StatOxide Forecast (%.0f%% intervals):\n", 100 * x$level))
  print(df, row.names = FALSE, ...)
  invisible(x)
}

#' Schur-Cohn AR Stationarity Check via StatOxide
#'
#' Tests whether an `AR(p)` lag polynomial `1 - sum(phi_k * z^k)` has all roots
#' strictly outside the unit circle via step-down Levinson-Durbin recursion.
#'
#' @param phi Numeric vector of AR coefficients `(phi_1, ..., phi_p)`.
#' @returns Logical scalar (`TRUE` if stationary, `FALSE` otherwise).
#' @export
so_is_ar_stationary <- function(phi) {
  rs_tsa_is_ar_stationary(ensure_real_vec(as.numeric(phi), "phi"))
}

#' Two-Stage Hannan-Rissanen ARMA Estimation via StatOxide
#'
#' Fast two-stage Hannan-Rissanen (1982) `ARMA(p, q)` estimator via sequential
#' pivoted QR in `so-tsa`.
#'
#' @param y Numeric univariate time series vector.
#' @param p Non-negative integer AR order (default `1L`).
#' @param q Non-negative integer MA order (default `1L`).
#' @param enforce_stability Logical; project unstable AR/MA roots inside the
#'   stationary/invertible region? Default `TRUE`.
#' @returns A named list with `ar`, `ma`, `intercept`, `sigma2`, and `residuals`.
#' @export
so_hannan_rissanen_arma <- function(y, p = 1L, q = 1L, enforce_stability = TRUE) {
  rs_tsa_hannan_rissanen_arma(
    ensure_real_vec(as.numeric(y), "y"),
    as.integer(p)[1L],
    as.integer(q)[1L],
    isTRUE(enforce_stability)
  )
}

#' Innovations State-Space Exponential Smoothing (ETS) via StatOxide
#'
#' Fits an `ETS(error, trend, seasonal)` innovations state-space exponential
#' smoothing model via maximum likelihood with optional multi-step forecasting.
#'
#' @param y Numeric univariate time series vector.
#' @param error Error component: `"additive"` (default) or `"multiplicative"`.
#' @param trend Trend component: `"none"` (default), `"additive"`, or
#'   `"additive_damped"`.
#' @param seasonal Seasonal component: `"none"` (default), `"additive"`, or
#'   `"multiplicative"`.
#' @param period Optional positive integer seasonal period (required when
#'   `seasonal != "none"`).
#' @param max_iter Maximum optimizer iterations (default `250L`).
#' @param forecast_steps Number of forecast steps to compute (`0L` skips
#'   forecasting, default `0L`).
#' @param level Prediction interval coverage level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_ets"` with smoothing parameters, states,
#'   `fitted`, `residuals`, information criteria, and optional `forecast`.
#' @export
so_ets <- function(
  y,
  error = c("additive", "multiplicative"),
  trend = c("none", "additive", "additive_damped"),
  seasonal = c("none", "additive", "multiplicative"),
  period = NULL,
  max_iter = 250L,
  forecast_steps = 0L,
  level = 0.95
) {
  error <- match.arg(error)
  trend <- match.arg(trend)
  seasonal <- match.arg(seasonal)
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_ets(
    ensure_real_vec(as.numeric(y), "y"),
    error,
    trend,
    seasonal,
    as.integer(max_iter)[1L],
    as.integer(forecast_steps)[1L],
    alpha,
    as_opt_int(period, "period")
  )
  if (!is.null(res$forecast)) {
    class(res$forecast) <- "so_forecast"
  }
  class(res) <- "so_ets"
  res
}

#' Assimakopoulos-Nikolopoulos Theta Forecasting Model via StatOxide
#'
#' Fits the Theta forecasting model (with optional seasonal adjustment when
#' `period > 1`) and optionally produces multi-step point and interval forecasts.
#'
#' @param y Numeric univariate time series vector.
#' @param period Seasonal period (`1L` for non-seasonal, default `1L`).
#' @param forecast_steps Number of forecast steps (`0L` skips forecasting,
#'   default `0L`).
#' @param level Prediction interval coverage level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_theta"` containing `alpha`, `b0`,
#'   `final_level`, `sigma2`, `period`, `seasonal_cycle`,
#'   `multiplicative_seasonal`, `nobs`, and optional `forecast`.
#' @export
so_theta <- function(y, period = 1L, forecast_steps = 0L, level = 0.95) {
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_theta(
    ensure_real_vec(as.numeric(y), "y"),
    as.integer(period)[1L],
    as.integer(forecast_steps)[1L],
    alpha
  )
  if (!is.null(res$forecast)) {
    class(res$forecast) <- "so_forecast"
  }
  class(res) <- "so_theta"
  res
}

# Autocorrelation, Diagnostics, Unit-Root & Cointegration Tests ----------------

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
    nlags <- tsa_default_nlags(length(xv))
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
    nlags <- tsa_default_nlags(length(xv))
  }
  rs_tsa_pacf(xv, as.integer(nlags)[1L])
}

#' FFT-Accelerated Sample Cross-Correlation Function via StatOxide
#'
#' Computes sample cross-correlations `Corr(x[t + k], y[t])` for lags
#' `k = 0..nlags` via `so-tsa`.
#'
#' @param x Numeric time series vector.
#' @param y Numeric time series vector of the same length as `x`.
#' @param nlags Maximum lag (defaults to `min(length(x) - 1L, floor(10 * log10(length(x))))`).
#' @returns Numeric vector of length `nlags + 1` corresponding to lags `0..nlags`.
#' @export
so_ccf <- function(x, y, nlags = NULL) {
  xv <- ensure_real_vec(as.numeric(x), "x")
  yv <- ensure_real_vec(as.numeric(y), "y")
  if (is.null(nlags)) {
    nlags <- tsa_default_nlags(length(xv))
  }
  rs_tsa_ccf(xv, yv, as.integer(nlags)[1L])
}

#' Ljung-Box Portmanteau White-Noise Test via StatOxide
#'
#' Runs the Ljung-Box (1978) portmanteau autocorrelation test on a univariate
#' series or model residual vector.
#'
#' @param x Numeric time series or residual vector.
#' @param lags Positive integer number of lags (default `10L`).
#' @param model_df Non-negative integer degrees-of-freedom adjustment for fitted
#'   ARMA parameters (default `0L`).
#' @returns An S3 object of class `c("so_ljung_box", "so_htest")`.
#' @export
so_ljung_box_test <- function(x, lags = 10L, model_df = 0L) {
  raw <- rs_tsa_ljung_box_test(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(lags)[1L],
    as.integer(model_df)[1L]
  )
  new_so_htest(raw, data_name = deparse(substitute(x)), extra_class = "so_ljung_box")
}

#' Box-Pierce Portmanteau White-Noise Test via StatOxide
#'
#' Runs the Box-Pierce (1970) portmanteau autocorrelation test on a univariate
#' series or model residual vector.
#'
#' @param x Numeric time series or residual vector.
#' @param lags Positive integer number of lags (default `10L`).
#' @param model_df Non-negative integer degrees-of-freedom adjustment for fitted
#'   ARMA parameters (default `0L`).
#' @returns An S3 object of class `c("so_box_pierce", "so_htest")`.
#' @export
so_box_pierce_test <- function(x, lags = 10L, model_df = 0L) {
  raw <- rs_tsa_box_pierce_test(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(lags)[1L],
    as.integer(model_df)[1L]
  )
  new_so_htest(raw, data_name = deparse(substitute(x)), extra_class = "so_box_pierce")
}

#' Engle ARCH-LM Heteroskedasticity Test via StatOxide
#'
#' Tests for autoregressive conditional heteroskedasticity (ARCH) effects in a
#' residual series via Lagrange Multiplier and F statistics.
#'
#' @param resid Numeric residual vector.
#' @param lags Positive integer lag order (default `5L`).
#' @returns An S3 object of class `c("so_arch_lm_test", "so_htest")` containing
#'   `statistic` (LM), `p.value`, `lm_statistic`, `lm_p_value`, `f_statistic`,
#'   `f_p_value`, `lags`, and `nobs`.
#' @export
so_arch_lm_test <- function(resid, lags = 5L) {
  raw <- rs_tsa_arch_lm_test(ensure_real_vec(as.numeric(resid), "resid"), as.integer(lags)[1L])
  structure(
    list(
      method = "Engle ARCH-LM test",
      statistic = raw$lm_statistic,
      p.value = raw$lm_p_value,
      parameter = raw$lags,
      lm_statistic = raw$lm_statistic,
      lm_p_value = raw$lm_p_value,
      f_statistic = raw$f_statistic,
      f_p_value = raw$f_p_value,
      lags = raw$lags,
      nobs = raw$nobs,
      alternative = "ARCH effects present",
      data.name = deparse(substitute(resid))
    ),
    class = c("so_arch_lm_test", "so_htest")
  )
}

#' KPSS Stationarity Test via StatOxide
#'
#' Runs the Kwiatkowski-Phillips-Schmidt-Shin (1992) test of the null hypothesis
#' of level (`"c"`) or trend (`"ct"`) stationarity.
#'
#' @param x Numeric time series vector.
#' @param trend Deterministic specification: `"c"` (level stationarity, default)
#'   or `"ct"` (trend stationarity).
#' @param lags Optional non-negative integer Newey-West truncation lag (`NULL`
#'   uses the Schwert/Hobijn automatic bandwidth rule).
#' @returns An S3 object of class `c("so_kpss_test", "so_htest")`.
#' @export
so_kpss_test <- function(x, trend = c("c", "ct"), lags = NULL) {
  trend <- match.arg(trend)
  raw <- rs_tsa_kpss_test(
    ensure_real_vec(as.numeric(x), "x"),
    trend,
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      method = "KPSS stationarity test",
      statistic = raw$statistic,
      p.value = raw$p_value,
      parameter = raw$used_lags,
      used_lags = raw$used_lags,
      nobs = raw$nobs,
      critical_values = raw$critical_values,
      trend = raw$trend,
      alternative = "non-stationary (unit root)",
      data.name = deparse(substitute(x))
    ),
    class = c("so_kpss_test", "so_htest")
  )
}

#' Phillips-Perron Unit-Root Test via StatOxide
#'
#' Runs the Phillips-Perron (1988) nonparametric unit-root test returning both
#' `z_t` and `z_alpha` statistics with Newey-West long-run variance adjustment.
#'
#' @param x Numeric time series vector.
#' @param trend Deterministic trend specification: `"c"` (default), `"n"`, or
#'   `"ct"`.
#' @param lags Optional non-negative integer truncation lag (`NULL` uses the
#'   automatic Schwert bandwidth rule).
#' @returns An S3 object of class `c("so_phillips_perron_test", "so_htest")`.
#' @export
so_phillips_perron_test <- function(x, trend = c("c", "n", "ct"), lags = NULL) {
  trend <- match.arg(trend)
  raw <- rs_tsa_phillips_perron_test(
    ensure_real_vec(as.numeric(x), "x"),
    trend,
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      method = "Phillips-Perron unit-root test",
      statistic = raw$z_t,
      p.value = raw$p_value,
      parameter = raw$used_lags,
      z_t = raw$z_t,
      z_alpha = raw$z_alpha,
      used_lags = raw$used_lags,
      nobs = raw$nobs,
      critical_values = raw$critical_values,
      trend = raw$trend,
      alternative = "stationary",
      data.name = deparse(substitute(x))
    ),
    class = c("so_phillips_perron_test", "so_htest")
  )
}

#' Elliott-Rothenberg-Stock DF-GLS Unit-Root Test via StatOxide
#'
#' Runs the GLS-detrended Dickey-Fuller (DF-GLS) unit-root test with automatic
#' or fixed lag selection.
#'
#' @param x Numeric time series vector.
#' @param trend Deterministic GLS detrending: `"c"` (constant, default) or `"ct"`
#'   (constant + linear trend).
#' @param lag_rule Automatic lag selection rule when `lags` is `NULL`: `"aic"`
#'   (default), `"bic"`, or `"tstat"`.
#' @param max_lags Optional integer cap for automatic lag selection.
#' @param lags Optional fixed non-negative integer lag order.
#' @returns An S3 object of class `c("so_df_gls_test", "so_htest")`.
#' @export
so_df_gls_test <- function(
  x,
  trend = c("c", "ct"),
  lag_rule = c("aic", "bic", "tstat"),
  max_lags = NULL,
  lags = NULL
) {
  trend <- match.arg(trend)
  lag_rule <- match.arg(lag_rule)
  raw <- rs_tsa_df_gls_test(
    ensure_real_vec(as.numeric(x), "x"),
    trend,
    lag_rule,
    as_opt_int(max_lags, "max_lags"),
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      method = "Elliott-Rothenberg-Stock DF-GLS unit-root test",
      statistic = raw$statistic,
      p.value = raw$p_value,
      parameter = raw$used_lags,
      used_lags = raw$used_lags,
      nobs = raw$nobs,
      critical_values = raw$critical_values,
      trend = raw$trend,
      alternative = "stationary",
      data.name = deparse(substitute(x))
    ),
    class = c("so_df_gls_test", "so_htest")
  )
}

#' Zivot-Andrews Endogenous Structural-Break Unit-Root Test via StatOxide
#'
#' Tests for a unit root allowing a single endogenous structural break in
#' intercept (`"c"`), trend (`"t"`), or both (`"both"`). `break_index` is
#' returned as a 1-based R index into `x`.
#'
#' @param x Numeric time series vector.
#' @param break_kind Break specification: `"c"` (intercept, default), `"t"`
#'   (trend), or `"both"` (intercept and trend).
#' @param lag_rule Automatic lag selection rule when `lags` is `NULL`: `"aic"`
#'   (default), `"bic"`, or `"tstat"`.
#' @param max_lags Optional integer cap for automatic lag selection.
#' @param lags Optional fixed non-negative integer lag order.
#' @param trim Trimming fraction on each end of the sample (default `0.15`).
#' @returns A named list of class `"so_zivot_andrews_test"` with `statistic`,
#'   `break_index` (1-based), `used_lags`, `nobs`, `critical_values`, and
#'   `break_kind`.
#' @export
so_zivot_andrews_test <- function(
  x,
  break_kind = c("c", "t", "both"),
  lag_rule = c("aic", "bic", "tstat"),
  max_lags = NULL,
  lags = NULL,
  trim = 0.15
) {
  break_kind <- match.arg(break_kind)
  lag_rule <- match.arg(lag_rule)
  res <- rs_tsa_zivot_andrews_test(
    ensure_real_vec(as.numeric(x), "x"),
    break_kind,
    lag_rule,
    as.double(trim)[1L],
    as_opt_int(max_lags, "max_lags"),
    as_opt_int(lags, "lags")
  )
  class(res) <- "so_zivot_andrews_test"
  res
}

#' Lo-MacKinlay Variance Ratio Random-Walk Test via StatOxide
#'
#' Computes the Lo-MacKinlay (1988) variance ratio test statistic and both
#' homoskedastic and heteroskedastic-robust z-statistics and p-values.
#'
#' @param x Numeric price/level series vector (differenced internally).
#' @param period Holding period integer `q >= 2` (default `2L`).
#' @returns An S3 object of class `c("so_variance_ratio_test", "so_htest")`.
#' @export
so_variance_ratio_test <- function(x, period = 2L) {
  raw <- rs_tsa_variance_ratio_test(ensure_real_vec(as.numeric(x), "x"), as.integer(period)[1L])
  structure(
    list(
      method = "Lo-MacKinlay Variance Ratio test",
      statistic = raw$z_heteroskedastic,
      p.value = raw$p_heteroskedastic,
      parameter = raw$period,
      estimate = raw$ratio,
      ratio = raw$ratio,
      z_homoskedastic = raw$z_homoskedastic,
      p_homoskedastic = raw$p_homoskedastic,
      z_heteroskedastic = raw$z_heteroskedastic,
      p_heteroskedastic = raw$p_heteroskedastic,
      period = raw$period,
      nobs = raw$nobs,
      alternative = "not a random walk",
      data.name = deparse(substitute(x))
    ),
    class = c("so_variance_ratio_test", "so_htest")
  )
}

#' Engle-Granger Two-Step Cointegration Test via StatOxide
#'
#' Runs the Engle-Granger (1987) residual-based cointegration test with
#' MacKinnon (1994/2010) critical values and p-values.
#'
#' @param y Numeric dependent I(1) series vector.
#' @param x Numeric vector or matrix of I(1) regressors with `length(y)` rows.
#' @param trend Deterministic trend specification: `"c"` (default), `"n"`, or
#'   `"ct"`.
#' @param lag_rule Automatic lag selection rule when `lags` is `NULL`: `"aic"`
#'   (default), `"bic"`, or `"tstat"`.
#' @param max_lags Optional integer cap for automatic lag selection.
#' @param lags Optional fixed non-negative integer lag order.
#' @returns An S3 object of class `c("so_engle_granger_test", "so_htest")`.
#' @export
so_engle_granger_test <- function(
  y,
  x,
  trend = c("c", "n", "ct"),
  lag_rule = c("aic", "bic", "tstat"),
  max_lags = NULL,
  lags = NULL
) {
  trend <- match.arg(trend)
  lag_rule <- match.arg(lag_rule)
  raw <- rs_tsa_engle_granger_test(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_matrix_or_vec(x, "x"),
    trend,
    lag_rule,
    as_opt_int(max_lags, "max_lags"),
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      method = "Engle-Granger cointegration test",
      statistic = raw$statistic,
      p.value = raw$p_value,
      parameter = raw$used_lags,
      critical_values = raw$critical_values,
      coint_coefficients = raw$coint_coefficients,
      residuals = raw$residuals,
      used_lags = raw$used_lags,
      n_vars = raw$n_vars,
      nobs = raw$nobs,
      trend = raw$trend,
      alternative = "cointegrated",
      data.name = paste(deparse(substitute(y)), "~", deparse(substitute(x)))
    ),
    class = c("so_engle_granger_test", "so_htest")
  )
}

#' Brock-Dechert-Scheinkman-LeBaron (BDS) Independence Test via StatOxide
#'
#' Tests the null hypothesis that a univariate series is i.i.d. against linear
#' or nonlinear serial dependence across embedding dimensions `2..max_dim`.
#'
#' @param x Numeric time series vector.
#' @param max_dim Maximum embedding dimension (`>= 2L`, default `2L`).
#' @param epsilon Optional proximity threshold (`NULL` uses `distance * sd(x)`).
#' @param distance Multiplier of sample standard deviation used when `epsilon`
#'   is `NULL` (default `1.5`).
#' @returns A named list of class `"so_bds_test"` with `dimensions`,
#'   `statistics`, `p_values`, `correlation_integrals`, `epsilon`, and `nobs`.
#' @export
so_bds_test <- function(x, max_dim = 2L, epsilon = NULL, distance = 1.5) {
  res <- rs_tsa_bds_test(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(max_dim)[1L],
    as.double(distance)[1L],
    tsa_as_opt_double(epsilon, "epsilon")
  )
  class(res) <- "so_bds_test"
  res
}

#' Yule-Walker AR(p) Estimation via StatOxide
#'
#' Estimates an autoregressive `AR(p)` model via the Yule-Walker equations and
#' Levinson-Durbin recursion.
#'
#' @param x Numeric univariate time series vector.
#' @param order Positive integer AR order `p` (default `1L`).
#' @param adjusted Logical; use unbiased `n - k` autocovariance scaling? Default
#'   `FALSE`.
#' @param demean Logical; subtract sample mean before estimation? Default `TRUE`.
#' @returns A named list with `rho`, `sigma`, `mean`, `pacf`, `order`, and `nobs`.
#' @export
so_yule_walker <- function(x, order = 1L, adjusted = FALSE, demean = TRUE) {
  rs_tsa_yule_walker(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(order)[1L],
    isTRUE(adjusted),
    isTRUE(demean)
  )
}

#' Burg Maximum-Entropy AR(p) Estimation via StatOxide
#'
#' Estimates a guaranteed-stationary `AR(p)` model via Burg's harmonic-mean
#' reflection-coefficient recursion.
#'
#' @param x Numeric univariate time series vector.
#' @param order Positive integer AR order `p` (default `1L`).
#' @param demean Logical; subtract sample mean before estimation? Default `TRUE`.
#' @returns A named list with `rho`, `sigma`, `mean`, `pacf`, `order`, and `nobs`.
#' @export
so_burg <- function(x, order = 1L, demean = TRUE) {
  rs_tsa_burg(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(order)[1L],
    isTRUE(demean)
  )
}

#' Andrews (1991) Automatic HAC Bandwidth Selection via StatOxide
#'
#' Computes Andrews' (1991) AR(1) plug-in optimal HAC kernel bandwidth for a
#' univariate vector or multivariate residual matrix.
#'
#' @param u Numeric residual vector or matrix.
#' @param kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @returns Numeric scalar bandwidth.
#' @export
so_andrews_bandwidth <- function(
  u,
  kernel = c("bartlett", "parzen", "quadratic_spectral")
) {
  kernel <- match.arg(kernel)
  rs_tsa_andrews_bandwidth(tsa_as_matrix_or_vec(u, "u"), kernel)
}

#' Phillips-Ouliaris Residual-Based Cointegration Test via StatOxide
#'
#' Runs the Phillips-Ouliaris (1990) `Z_t` or `Z_alpha` residual-based
#' cointegration test using nonparametric HAC long-run variance estimation.
#'
#' @param y Numeric dependent I(1) series vector.
#' @param x Numeric vector or matrix of I(1) regressors with `length(y)` rows.
#' @param trend Deterministic trend specification: `"c"` (default), `"n"`, or
#'   `"ct"`.
#' @param test_type Statistic variant: `"zt"` (default) or `"za"`.
#' @param lags Optional numeric bandwidth alias (mutually exclusive with
#'   `bandwidth`).
#' @param kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @param bandwidth Optional explicit positive kernel bandwidth (`NULL` uses
#'   Andrews' automatic bandwidth).
#' @returns An S3 object of class `c("so_phillips_ouliaris_test", "so_htest")`.
#' @export
so_phillips_ouliaris_test <- function(
  y,
  x,
  trend = c("c", "n", "ct"),
  test_type = c("zt", "za"),
  lags = NULL,
  kernel = c("bartlett", "parzen", "quadratic_spectral"),
  bandwidth = NULL
) {
  if (!is.null(lags) && !is.null(bandwidth)) {
    stop("Pass either `lags` or `bandwidth`, not both.", call. = FALSE)
  }
  trend <- match.arg(trend)
  test_type <- match.arg(test_type)
  kernel <- match.arg(kernel)
  bw <- if (!is.null(bandwidth)) bandwidth else lags
  raw <- rs_tsa_phillips_ouliaris_test(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_matrix_or_vec(x, "x"),
    trend,
    test_type,
    kernel,
    tsa_as_opt_double(bw, "bandwidth")
  )
  structure(
    list(
      method = sprintf("Phillips-Ouliaris cointegration test (%s)", raw$test_type),
      statistic = raw$statistic,
      p.value = raw$p_value,
      parameter = raw$bandwidth,
      critical_values = raw$critical_values,
      test_type = raw$test_type,
      trend = raw$trend,
      kernel = raw$kernel,
      bandwidth = raw$bandwidth,
      coint_coefficients = raw$coint_coefficients,
      residuals = raw$residuals,
      n_vars = raw$n_vars,
      nobs = raw$nobs,
      alternative = "cointegrated",
      data.name = paste(deparse(substitute(y)), "~", deparse(substitute(x)))
    ),
    class = c("so_phillips_ouliaris_test", "so_htest")
  )
}

#' Stock-Watson Dynamic OLS (DOLS) Cointegrating Regression via StatOxide
#'
#' Estimates a cointegrating vector via Stock & Watson (1993) Dynamic OLS with
#' leads and lags of first-differenced I(1) regressors and HAC inference.
#'
#' @param y Numeric dependent I(1) series vector.
#' @param x Numeric vector or matrix of I(1) regressors.
#' @param trend Deterministic trend: `"c"` (default), `"n"`, or `"ct"`.
#' @param lags Optional non-negative integer number of lags of differenced `x`.
#' @param leads Optional non-negative integer number of leads of differenced `x`.
#' @param kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @param bandwidth Optional explicit positive kernel bandwidth (`NULL` selects
#'   automatically via Andrews' rule).
#' @param df_adjust Logical; apply finite-sample degrees-of-freedom adjustment?
#'   Default `FALSE`.
#' @param level Confidence interval level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_coint_reg"`.
#' @export
so_dols <- function(
  y,
  x,
  trend = c("c", "n", "ct"),
  lags = NULL,
  leads = NULL,
  kernel = c("bartlett", "parzen", "quadratic_spectral"),
  bandwidth = NULL,
  df_adjust = FALSE,
  level = 0.95
) {
  trend <- match.arg(trend)
  kernel <- match.arg(kernel)
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_fit_dols(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_matrix_or_vec(x, "x"),
    trend,
    kernel,
    isTRUE(df_adjust),
    alpha,
    as_opt_int(lags, "lags"),
    as_opt_int(leads, "leads"),
    tsa_as_opt_double(bandwidth, "bandwidth")
  )
  class(res) <- "so_coint_reg"
  res
}

#' Phillips-Hansen Fully Modified OLS (FMOLS) Cointegrating Regression via StatOxide
#'
#' Estimates a cointegrating vector via Phillips & Hansen (1990) Fully Modified
#' OLS correcting for endogeneity and serial correlation via nonparametric
#' long-run covariance matrices.
#'
#' @param y Numeric dependent I(1) series vector.
#' @param x Numeric vector or matrix of I(1) regressors.
#' @param trend Deterministic trend: `"c"` (default), `"n"`, or `"ct"`.
#' @param kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @param bandwidth Optional explicit positive kernel bandwidth (`NULL` selects
#'   automatically via Andrews' rule).
#' @param df_adjust Logical; apply finite-sample degrees-of-freedom adjustment?
#'   Default `FALSE`.
#' @param level Confidence interval level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_coint_reg"`.
#' @export
so_fmols <- function(
  y,
  x,
  trend = c("c", "n", "ct"),
  kernel = c("bartlett", "parzen", "quadratic_spectral"),
  bandwidth = NULL,
  df_adjust = FALSE,
  level = 0.95
) {
  trend <- match.arg(trend)
  kernel <- match.arg(kernel)
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_fit_fmols(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_matrix_or_vec(x, "x"),
    trend,
    kernel,
    isTRUE(df_adjust),
    alpha,
    tsa_as_opt_double(bandwidth, "bandwidth")
  )
  class(res) <- "so_coint_reg"
  res
}

#' Park Canonical Cointegrating Regression (CCR) via StatOxide
#'
#' Estimates a cointegrating vector via Park's (1992) Canonical Cointegrating
#' Regression transformation removing asymptotic endogeneity and second-order
#' bias.
#'
#' @param y Numeric dependent I(1) series vector.
#' @param x Numeric vector or matrix of I(1) regressors.
#' @param trend Deterministic trend: `"c"` (default), `"n"`, or `"ct"`.
#' @param kernel HAC kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"`.
#' @param bandwidth Optional explicit positive kernel bandwidth (`NULL` selects
#'   automatically via Andrews' rule).
#' @param df_adjust Logical; apply finite-sample degrees-of-freedom adjustment?
#'   Default `FALSE`.
#' @param level Confidence interval level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_coint_reg"`.
#' @export
so_ccr <- function(
  y,
  x,
  trend = c("c", "n", "ct"),
  kernel = c("bartlett", "parzen", "quadratic_spectral"),
  bandwidth = NULL,
  df_adjust = FALSE,
  level = 0.95
) {
  trend <- match.arg(trend)
  kernel <- match.arg(kernel)
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_fit_ccr(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_matrix_or_vec(x, "x"),
    trend,
    kernel,
    isTRUE(df_adjust),
    alpha,
    tsa_as_opt_double(bandwidth, "bandwidth")
  )
  class(res) <- "so_coint_reg"
  res
}

# Decomposition, Macroeconomic Filters & Spectral Density ----------------------

#' Classical Moving-Average Seasonal Decomposition via StatOxide
#'
#' Decomposes a univariate time series into `trend`, `seasonal`, and `resid`
#' components using centered moving averages.
#'
#' @param x Numeric univariate time series vector.
#' @param period Positive integer seasonal period (`>= 2L`).
#' @param kind Decomposition model: `"additive"` (default) or
#'   `"multiplicative"`.
#' @returns A named list with `trend`, `seasonal`, `resid`, and `weights`.
#' @export
so_classical_decompose <- function(x, period, kind = c("additive", "multiplicative")) {
  kind <- match.arg(kind)
  rs_tsa_classical_decompose(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(period)[1L],
    kind
  )
}

#' STL (Seasonal-Trend Decomposition using LOESS) via StatOxide
#'
#' Runs Cleveland et al. (1990) STL decomposition with configurable seasonal,
#' trend, and low-pass LOESS smoothers and optional robustness iterations.
#'
#' @param x Numeric univariate time series vector.
#' @param period Positive integer seasonal period (`>= 2L`).
#' @param seasonal Odd integer seasonal smoother window (`>= 7L`, default `7L`).
#' @param trend Optional odd integer trend smoother window.
#' @param low_pass Optional odd integer low-pass filter window.
#' @param seasonal_deg Degree of seasonal LOESS polynomial (`0L` or `1L`,
#'   default `1L`).
#' @param trend_deg Degree of trend LOESS polynomial (`0L` or `1L`, default `1L`).
#' @param low_pass_deg Degree of low-pass LOESS polynomial (`0L` or `1L`,
#'   default `1L`).
#' @param robust Logical; enable bisquare robustness outer iterations? Default
#'   `TRUE`.
#' @param inner_iter Optional integer number of inner loop passes.
#' @param outer_iter Optional integer number of outer robustness passes.
#' @returns A named list with `trend`, `seasonal`, `resid`, and `weights`.
#' @export
so_stl_decompose <- function(
  x,
  period,
  seasonal = 7L,
  trend = NULL,
  low_pass = NULL,
  seasonal_deg = 1L,
  trend_deg = 1L,
  low_pass_deg = 1L,
  robust = TRUE,
  inner_iter = NULL,
  outer_iter = NULL
) {
  rs_tsa_stl_decompose(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(period)[1L],
    as.integer(seasonal)[1L],
    as.integer(seasonal_deg)[1L],
    as.integer(trend_deg)[1L],
    as.integer(low_pass_deg)[1L],
    isTRUE(robust),
    as_opt_int(trend, "trend"),
    as_opt_int(low_pass, "low_pass"),
    as_opt_int(inner_iter, "inner_iter"),
    as_opt_int(outer_iter, "outer_iter")
  )
}

#' Multiple-Seasonal STL (MSTL) Decomposition via StatOxide
#'
#' Decomposes a time series with multiple seasonal periods (e.g., daily and
#' weekly) by iteratively applying STL across sorted seasonal periods.
#'
#' @param x Numeric univariate time series vector.
#' @param periods Integer vector of seasonal periods (each `>= 2L`).
#' @param iterate Positive integer number of MSTL outer iterations (default `2L`).
#' @param robust Logical; use robust STL iterations? Default `TRUE`.
#' @param seasonal Odd integer seasonal LOESS smoother window (default `7L`).
#' @returns A named list with `periods`, `trend`, `seasonals` (matrix with one
#'   row per period), and `resid`.
#' @export
so_mstl_decompose <- function(x, periods, iterate = 2L, robust = TRUE, seasonal = 7L) {
  rs_tsa_mstl_decompose(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(periods),
    as.integer(iterate)[1L],
    isTRUE(robust),
    as.integer(seasonal)[1L]
  )
}

#' Hodrick-Prescott (HP) Trend-Cycle Filter via StatOxide
#'
#' Applies the exact O(T) banded Cholesky Hodrick-Prescott (1997) trend-cycle
#' filter.
#'
#' @param x Numeric univariate time series vector.
#' @param lambda Positive smoothing parameter (default `1600.0` for quarterly
#'   data; `6.25` annual, `129600` monthly).
#' @returns A named list with `trend` and `cycle` (`x == trend + cycle`).
#' @export
so_hp_filter <- function(x, lambda = 1600.0) {
  rs_tsa_hp_filter(ensure_real_vec(as.numeric(x), "x"), as.double(lambda)[1L])
}

#' Baxter-King Symmetric Band-Pass Filter via StatOxide
#'
#' Applies the Baxter-King (1999) fixed-length symmetric band-pass filter,
#' returning the cyclical component of length `length(x) - 2 * k`.
#'
#' @param x Numeric univariate time series vector.
#' @param low Minimum oscillation period (default `6.0`).
#' @param high Maximum oscillation period (default `32.0`).
#' @param k Positive integer lead/lag truncation length (default `12L`).
#' @returns Numeric vector of filtered cycle values.
#' @export
so_bk_filter <- function(x, low = 6.0, high = 32.0, k = 12L) {
  rs_tsa_bk_filter(
    ensure_real_vec(as.numeric(x), "x"),
    as.double(low)[1L],
    as.double(high)[1L],
    as.integer(k)[1L]
  )
}

#' Christiano-Fitzgerald Asymmetric Band-Pass Filter via StatOxide
#'
#' Applies the Christiano-Fitzgerald (2003) full-sample asymmetric random-walk
#' band-pass filter.
#'
#' @param x Numeric univariate time series vector.
#' @param low Minimum oscillation period (default `6.0`).
#' @param high Maximum oscillation period (default `32.0`).
#' @param drift Logical; remove linear drift prior to filtering? Default `TRUE`.
#' @returns A named list with `trend` and `cycle`.
#' @export
so_cf_filter <- function(x, low = 6.0, high = 32.0, drift = TRUE) {
  rs_tsa_cf_filter(
    ensure_real_vec(as.numeric(x), "x"),
    as.double(low)[1L],
    as.double(high)[1L],
    isTRUE(drift)
  )
}

#' Hamilton (2018) Regression Trend-Cycle Filter via StatOxide
#'
#' Decomposes a time series via Hamilton's (2018) OLS projection of `x[t + h]`
#' onto a constant and `p` lags `x[t], ..., x[t - p + 1]`. `start_index` is
#' returned as a 1-based R index aligning `trend` and `cycle` with `x`.
#'
#' @param x Numeric univariate time series vector.
#' @param h Positive integer forecast horizon (default `8L`).
#' @param p Positive integer number of lags (default `4L`).
#' @returns A named list with `trend`, `cycle`, `coefficients`, and
#'   `start_index` (1-based).
#' @export
so_hamilton_filter <- function(x, h = 8L, p = 4L) {
  rs_tsa_hamilton_filter(
    ensure_real_vec(as.numeric(x), "x"),
    as.integer(h)[1L],
    as.integer(p)[1L]
  )
}

#' One-Sided FFT Periodogram Power Spectral Density via StatOxide
#'
#' Computes the one-sided FFT periodogram power spectral density over
#' frequencies in `[0, 0.5]`.
#'
#' @param x Numeric univariate time series vector.
#' @returns A named list with `frequencies` and `psd`.
#' @export
so_periodogram <- function(x) {
  rs_tsa_periodogram(ensure_real_vec(as.numeric(x), "x"))
}

#' Welch Overlapped Power Spectral Density via StatOxide
#'
#' Estimates power spectral density using Welch's overlapped Hann-windowed
#' averaged periodograms.
#'
#' @param x Numeric univariate time series vector.
#' @param nperseg Segment length (positive integer, default `256L`).
#' @param noverlap Number of overlapping samples between segments (default
#'   `floor(nperseg / 2)`).
#' @returns A named list with `frequencies` and `psd`.
#' @export
so_welch_psd <- function(x, nperseg = 256L, noverlap = NULL) {
  nps <- as.integer(nperseg)[1L]
  nov <- if (is.null(noverlap)) as.integer(floor(nps / 2L)) else as.integer(noverlap)[1L]
  rs_tsa_welch_psd(ensure_real_vec(as.numeric(x), "x"), nps, nov)
}

# State-Space Kalman Filter / Smoother / Simulation Smoother, UCM & DFM --------

#' Exact Joseph-Form Linear Gaussian Kalman Filter via StatOxide
#'
#' Runs the exact linear Gaussian Kalman filter with missing-observation (`NA`)
#' support, constant or time-varying system matrices/intercepts, and optional
#' multi-step forecasting.
#'
#' @param y Numeric observation vector (univariate) or `T x p` matrix (`NA`
#'   entries mark missing observations; `Inf`/`-Inf` are rejected).
#' @param z Design matrix `p x m`, or a list of `T` matrices for time-varying
#'   design.
#' @param t_mat State transition matrix `m x m`, or a list of `T` matrices.
#' @param r_mat State disturbance selection matrix `m x r`, or a list of `T`
#'   matrices.
#' @param q_mat State disturbance covariance matrix (`r`-by-`r`), or a list of `T`
#'   matrices.
#' @param h_mat Observation noise covariance matrix `p x p`, or a list of `T`
#'   matrices.
#' @param d Optional observation intercept (length-`p` vector or `T x p` matrix).
#' @param c Optional state intercept (length-`m` vector or `T x m` matrix).
#' @param init Initial state prior: `"diffuse"` (default), `"stationary"`, or
#'   `"known"`.
#' @param init_mean Optional initial state mean vector (required when
#'   `init = "known"`).
#' @param init_cov Optional initial state covariance matrix (required when
#'   `init = "known"`).
#' @param diffuse_kappa Large finite diffuse variance scalar used when
#'   `init = "diffuse"` (default `1e6`).
#' @param forecast_steps Number of forecast steps (`0L` skips forecasting,
#'   default `0L`).
#' @returns A named list of class `"so_kalman_filter"` with `log_likelihood`,
#'   `n_obs_valid`, `predicted_states`, `predicted_covs`, `filtered_states`,
#'   `filtered_covs`, `next_state`, `next_cov`, `innovations`,
#'   `innovation_covs`, `standardized_innovations`, and optional `forecast`.
#' @export
so_kalman_filter <- function(
  y,
  z,
  t_mat,
  r_mat,
  q_mat,
  h_mat,
  d = NULL,
  c = NULL,
  init = c("diffuse", "stationary", "known"),
  init_mean = NULL,
  init_cov = NULL,
  diffuse_kappa = 1e6,
  forecast_steps = 0L
) {
  init <- match.arg(init)
  ym <- if (is.matrix(y)) {
    storage.mode(y) <- "double"
    y
  } else if (is.data.frame(y)) {
    m <- as.matrix(y)
    storage.mode(m) <- "double"
    m
  } else {
    matrix(as.double(y), ncol = 1L)
  }
  res <- rs_tsa_kalman_filter(
    ym,
    tsa_prepare_time_matrix(z, "z"),
    tsa_prepare_time_matrix(t_mat, "t_mat"),
    tsa_prepare_time_matrix(r_mat, "r_mat"),
    tsa_prepare_time_matrix(q_mat, "q_mat"),
    tsa_prepare_time_matrix(h_mat, "h_mat"),
    init,
    as.double(diffuse_kappa)[1L],
    as.integer(forecast_steps)[1L],
    tsa_prepare_time_vector(d, "d"),
    tsa_prepare_time_vector(c, "c"),
    if (is.null(init_mean)) NULL else ensure_real_vec(as.numeric(init_mean), "init_mean"),
    tsa_as_opt_matrix(init_cov, "init_cov")
  )
  class(res) <- "so_kalman_filter"
  res
}

#' Durbin-Koopman Backward State and Disturbance Smoother via StatOxide
#'
#' Runs the forward Kalman filter followed by the exact Durbin-Koopman backward
#' state, disturbance, and lag-one covariance smoother.
#'
#' @inheritParams so_kalman_filter
#' @returns A named list of class `"so_kalman_smoother"` containing `filter`,
#'   `smoothed_states`, `smoothed_covs`, `smoothed_state_disturbances`,
#'   `smoothed_obs_disturbances`, and `lag_one_covs`.
#' @export
so_kalman_smoother <- function(
  y,
  z,
  t_mat,
  r_mat,
  q_mat,
  h_mat,
  d = NULL,
  c = NULL,
  init = c("diffuse", "stationary", "known"),
  init_mean = NULL,
  init_cov = NULL,
  diffuse_kappa = 1e6
) {
  init <- match.arg(init)
  ym <- if (is.matrix(y)) {
    storage.mode(y) <- "double"
    y
  } else if (is.data.frame(y)) {
    m <- as.matrix(y)
    storage.mode(m) <- "double"
    m
  } else {
    matrix(as.double(y), ncol = 1L)
  }
  res <- rs_tsa_kalman_smoother(
    ym,
    tsa_prepare_time_matrix(z, "z"),
    tsa_prepare_time_matrix(t_mat, "t_mat"),
    tsa_prepare_time_matrix(r_mat, "r_mat"),
    tsa_prepare_time_matrix(q_mat, "q_mat"),
    tsa_prepare_time_matrix(h_mat, "h_mat"),
    init,
    as.double(diffuse_kappa)[1L],
    tsa_prepare_time_vector(d, "d"),
    tsa_prepare_time_vector(c, "c"),
    if (is.null(init_mean)) NULL else ensure_real_vec(as.numeric(init_mean), "init_mean"),
    tsa_as_opt_matrix(init_cov, "init_cov")
  )
  class(res) <- "so_kalman_smoother"
  res
}

#' Durbin-Koopman (2002) Exact State-Space Simulation Smoother via StatOxide
#'
#' Draws deterministic joint posterior state trajectories from a linear Gaussian
#' state-space model (preserving missing-observation `NA` masks).
#'
#' @inheritParams so_kalman_filter
#' @param n_draws Positive integer number of posterior trajectory draws (default
#'   `1L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns A named list containing `draws` (3D array of shape
#'   `c(n_draws, nobs, state_dim)`), `n_draws`, `nobs`, and `state_dim`.
#' @export
so_simulation_smoother <- function(
  y,
  z,
  t_mat,
  r_mat,
  q_mat,
  h_mat,
  d = NULL,
  c = NULL,
  init = c("diffuse", "stationary", "known"),
  init_mean = NULL,
  init_cov = NULL,
  n_draws = 1L,
  seed = 42L,
  diffuse_kappa = 1e6
) {
  init <- match.arg(init)
  ym <- if (is.matrix(y)) {
    storage.mode(y) <- "double"
    y
  } else if (is.data.frame(y)) {
    m <- as.matrix(y)
    storage.mode(m) <- "double"
    m
  } else {
    matrix(as.double(y), ncol = 1L)
  }
  rs_tsa_simulation_smoother(
    ym,
    tsa_prepare_time_matrix(z, "z"),
    tsa_prepare_time_matrix(t_mat, "t_mat"),
    tsa_prepare_time_matrix(r_mat, "r_mat"),
    tsa_prepare_time_matrix(q_mat, "q_mat"),
    tsa_prepare_time_matrix(h_mat, "h_mat"),
    init,
    as.double(diffuse_kappa)[1L],
    as.integer(n_draws)[1L],
    as.integer(seed)[1L],
    tsa_prepare_time_vector(d, "d"),
    tsa_prepare_time_vector(c, "c"),
    if (is.null(init_mean)) NULL else ensure_real_vec(as.numeric(init_mean), "init_mean"),
    tsa_as_opt_matrix(init_cov, "init_cov")
  )
}

#' Structural Time Series / Unobserved Components Model (UCM) via StatOxide
#'
#' Estimates a Harvey structural time series model (local level, local linear
#' trend, or random walk with drift, with optional stochastic seasonal and
#' damped cycle components) via Kalman MLE.
#'
#' @param y Numeric univariate time series vector.
#' @param level Level/trend specification: `"local_linear_trend"` (default),
#'   `"local_level"`, or `"random_walk_with_drift"`.
#' @param seasonal Optional positive integer seasonal period (`>= 2L`).
#' @param cycle Logical; include a stochastic trigonometric cycle? Default
#'   `FALSE`.
#' @param max_iter Maximum optimizer iterations (default `200L`).
#' @param forecast_steps Number of forecast steps (`0L` skips forecasting,
#'   default `0L`).
#' @returns An S3 object of class `"so_ucm"` with smoothed components, variance
#'   hyperparameters, information criteria, and optional `forecast`.
#' @export
so_ucm <- function(
  y,
  level = c("local_linear_trend", "local_level", "random_walk_with_drift"),
  seasonal = NULL,
  cycle = FALSE,
  max_iter = 200L,
  forecast_steps = 0L
) {
  level <- match.arg(level)
  res <- rs_tsa_ucm(
    ensure_real_vec(as.numeric(y), "y"),
    level,
    isTRUE(cycle),
    as.integer(max_iter)[1L],
    as.integer(forecast_steps)[1L],
    as_opt_int(seasonal, "seasonal")
  )
  class(res) <- "so_ucm"
  res
}

#' Dynamic Factor Model (DFM) via StatOxide
#'
#' Estimates a multivariate Dynamic Factor Model via Shumway-Stoffer EM and
#' exact Durbin-Koopman smoothing.
#'
#' @param y Numeric `T x N` matrix of observed time series.
#' @param n_factors Positive integer number of latent factors (default `1L`).
#' @param factor_order Positive integer VAR lag order of latent factors (default
#'   `1L`).
#' @param max_iter Maximum EM iterations (default `100L`).
#' @param tol Log-likelihood convergence tolerance (default `1e-6`).
#' @returns An S3 object of class `"so_dfm"` containing `loadings`, `factor_ar`,
#'   `factor_cov`, `obs_noise_var`, `means`, `smoothed_factors`,
#'   `log_likelihood`, `aic`, `bic`, `iterations`, and `converged`.
#' @export
so_dfm <- function(y, n_factors = 1L, factor_order = 1L, max_iter = 100L, tol = 1e-6) {
  res <- rs_tsa_dfm(
    ensure_real_matrix(as.matrix(y), "y"),
    as.integer(n_factors)[1L],
    as.integer(factor_order)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L]
  )
  class(res) <- "so_dfm"
  res
}

# VAR, SVAR, Johansen Cointegration, VECM & Local Projections ------------------

#' Reduced-Form Vector Autoregression (VAR) via StatOxide
#'
#' Estimates a multivariate `VAR(p)` model by equation-by-equation OLS with
#' companion stability diagnostics and optional multi-step forecasts, impulse
#' responses (IRF/OIRF with optional residual bootstrap CIs), forecast error
#' variance decomposition (FEVD), and pairwise Granger causality tests.
#'
#' @param y Numeric `T x K` matrix of endogenous variables.
#' @param lags Positive integer VAR lag order `p` (default `1L`).
#' @param trend Deterministic term: `"c"` (constant, default), `"n"` (none), or
#'   `"ct"` (constant + linear trend).
#' @param forecast_steps Number of forecast steps (`0L` skips forecasting,
#'   default `0L`).
#' @param irf_steps Maximum IRF/OIRF horizon (`0L` skips IRF/OIRF, default `0L`).
#' @param fevd_steps Maximum FEVD horizon (`0L` skips FEVD, default `0L`).
#' @param irf_boot Number of residual bootstrap replications for IRF/OIRF CIs
#'   (`0L` disables bootstrap bands, default `0L`).
#' @param irf_level Confidence level in `(0, 1)` for IRF/OIRF bootstrap bands
#'   (default `0.95`).
#' @param irf_seed Deterministic RNG seed for IRF/OIRF bootstrap (default `42L`).
#' @param granger_pairs Optional list of Granger causality specifications, each
#'   a list `list(caused = c(...), causing = c(...))` using 1-based column
#'   indices of `y`.
#' @returns An S3 object of class `"so_var"`.
#' @export
so_var <- function(
  y,
  lags = 1L,
  trend = c("c", "n", "ct"),
  forecast_steps = 0L,
  irf_steps = 0L,
  fevd_steps = 0L,
  irf_boot = 0L,
  irf_level = 0.95,
  irf_seed = 42L,
  granger_pairs = NULL
) {
  trend <- match.arg(trend)
  irf_alpha <- tsa_level_to_alpha(irf_level, "irf_level")
  res <- rs_tsa_var(
    ensure_real_matrix(as.matrix(y), "y"),
    as.integer(lags)[1L],
    trend,
    as.integer(forecast_steps)[1L],
    as.integer(irf_steps)[1L],
    as.integer(fevd_steps)[1L],
    as.integer(irf_boot)[1L],
    irf_alpha,
    as.integer(irf_seed)[1L],
    granger_pairs
  )
  res$companion_eigenvalues <- complex(
    real = res$companion_eigenvalues_re,
    imaginary = res$companion_eigenvalues_im
  )
  class(res) <- "so_var"
  res
}

#' VAR Lag Order Selection via StatOxide
#'
#' Evaluates `VAR(0)` through `VAR(max_lags)` on a common effective sample and
#' selects optimal lag orders under AIC, BIC, HQIC, and FPE.
#'
#' @param y Numeric `T x K` matrix of endogenous variables.
#' @param max_lags Maximum lag order to evaluate (default `8L`).
#' @param trend Deterministic term: `"c"` (default), `"n"`, or `"ct"`.
#' @returns A named list containing `scores` (data.frame), `best_aic`,
#'   `best_bic`, `best_hqic`, `best_fpe`, and `nobs`.
#' @export
so_select_var_order <- function(y, max_lags = 8L, trend = c("c", "n", "ct")) {
  trend <- match.arg(trend)
  res <- rs_tsa_select_var_order(
    ensure_real_matrix(as.matrix(y), "y"),
    as.integer(max_lags)[1L],
    trend
  )
  res$scores <- as.data.frame(res$scores, stringsAsFactors = FALSE)
  res
}

#' Structural Vector Autoregression (SVAR) via StatOxide
#'
#' Fits a Structural VAR under recursive Cholesky identification, Amisano-
#' Giannini AB-model equality/free constraints, or Blanchard-Quah long-run
#' identification, with optional structural IRF and FEVD.
#'
#' @param y Numeric `T x K` matrix of endogenous variables.
#' @param lags Positive integer VAR lag order (default `1L`).
#' @param trend Deterministic term: `"c"` (default), `"n"`, or `"ct"`.
#' @param ident Structural identification scheme: `"cholesky"` (default), `"ab"`,
#'   or `"blanchard_quah"`.
#' @param a_mask Optional `K x K` numeric constraint matrix for `A` when
#'   `ident = "ab"` (`NA` marks free parameters; finite numbers fix entries).
#' @param b_mask Optional `K x K` numeric constraint matrix for `B` when
#'   `ident = "ab"` (`NA` marks free parameters; finite numbers fix entries).
#' @param irf_steps Maximum structural IRF horizon (`0L` skips IRF, default `0L`).
#' @param fevd_steps Maximum structural FEVD horizon (`0L` skips FEVD, default
#'   `0L`).
#' @returns An S3 object of class `"so_svar"`.
#' @export
so_svar <- function(
  y,
  lags = 1L,
  trend = c("c", "n", "ct"),
  ident = c("cholesky", "ab", "blanchard_quah"),
  a_mask = NULL,
  b_mask = NULL,
  irf_steps = 0L,
  fevd_steps = 0L
) {
  trend <- match.arg(trend)
  ident <- match.arg(ident)
  res <- rs_tsa_svar(
    ensure_real_matrix(as.matrix(y), "y"),
    as.integer(lags)[1L],
    trend,
    ident,
    as.integer(irf_steps)[1L],
    as.integer(fevd_steps)[1L],
    tsa_as_mask_matrix(a_mask, "a_mask"),
    tsa_as_mask_matrix(b_mask, "b_mask")
  )
  if (!is.null(res$var_fit)) {
    res$var_fit$companion_eigenvalues <- complex(
      real = res$var_fit$companion_eigenvalues_re,
      imaginary = res$var_fit$companion_eigenvalues_im
    )
    class(res$var_fit) <- "so_var"
  }
  class(res) <- "so_svar"
  res
}

#' Johansen Reduced-Rank Cointegration Test via StatOxide
#'
#' Computes Johansen's (1991, 1995) trace and maximum-eigenvalue cointegration
#' rank tests across all five deterministic specifications.
#'
#' @param y Numeric `T x K` matrix of I(1) variables.
#' @param lags Positive integer number of lagged differences in the VECM
#'   (default `1L`).
#' @param det_order Deterministic specification: `"const"` (default), `"no_det"`,
#'   `"restricted_const"`, `"restricted_trend"`, or `"trend"`.
#' @returns An S3 object of class `"so_johansen_test"`.
#' @export
so_johansen_test <- function(
  y,
  lags = 1L,
  det_order = c("const", "no_det", "restricted_const", "restricted_trend", "trend")
) {
  det_order <- match.arg(det_order)
  res <- rs_tsa_johansen_test(
    ensure_real_matrix(as.matrix(y), "y"),
    as.integer(lags)[1L],
    det_order
  )
  class(res) <- "so_johansen_test"
  res
}

#' Vector Error Correction Model (VECM) via StatOxide
#'
#' Estimates a Vector Error Correction Model of cointegration rank `coint_rank`
#' by Johansen reduced-rank maximum likelihood, with optional multi-step level
#' forecasting.
#'
#' @param y Numeric `T x K` matrix of I(1) variables.
#' @param lags Positive integer number of lagged difference terms (default `1L`).
#' @param coint_rank Positive integer cointegration rank `r` (default `1L`).
#' @param det_order Deterministic specification: `"const"` (default), `"no_det"`,
#'   `"restricted_const"`, `"restricted_trend"`, or `"trend"`.
#' @param forecast_steps Number of forecast steps (`0L` skips forecasting,
#'   default `0L`).
#' @returns An S3 object of class `"so_vecm"`.
#' @export
so_vecm <- function(
  y,
  lags = 1L,
  coint_rank = 1L,
  det_order = c("const", "no_det", "restricted_const", "restricted_trend", "trend"),
  forecast_steps = 0L
) {
  det_order <- match.arg(det_order)
  res <- rs_tsa_vecm(
    ensure_real_matrix(as.matrix(y), "y"),
    as.integer(lags)[1L],
    as.integer(coint_rank)[1L],
    det_order,
    as.integer(forecast_steps)[1L]
  )
  class(res) <- "so_vecm"
  res
}

#' Jorda (2005) Local Projections Impulse Responses via StatOxide
#'
#' Estimates dynamic impulse response functions by horizon-by-horizon direct
#' regressions with Newey-West HAC standard errors and confidence intervals.
#'
#' @param y Numeric outcome series vector.
#' @param shock Numeric structural shock or impulse vector (same length as `y`).
#' @param controls Optional numeric vector or matrix of contemporaneous/lagged
#'   control variables.
#' @param max_horizon Non-negative integer maximum horizon `H` (default `12L`).
#' @param lags Non-negative integer number of own lags of `y` and `shock`
#'   (default `4L`).
#' @param level Confidence interval coverage level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_local_projections"`.
#' @export
so_local_projections <- function(
  y,
  shock,
  controls = NULL,
  max_horizon = 12L,
  lags = 4L,
  level = 0.95
) {
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_local_projections(
    ensure_real_vec(as.numeric(y), "y"),
    ensure_real_vec(as.numeric(shock), "shock"),
    as.integer(max_horizon)[1L],
    as.integer(lags)[1L],
    alpha,
    tsa_as_opt_matrix(controls, "controls")
  )
  class(res) <- "so_local_projections"
  res
}

# Markov Regime-Switching ------------------------------------------------------

#' Hamilton (1989) Markov Regime-Switching Regression / AR via StatOxide
#'
#' Estimates a `K`-regime Markov-switching regression or autoregressive model
#' via EM with the Hamilton filter, Kim smoother, and optional L-BFGS direct
#' likelihood polishing.
#'
#' @param y Numeric univariate time series vector.
#' @param x Optional numeric regressor vector or matrix.
#' @param k_regimes Positive integer number of latent regimes (`>= 2L`, default
#'   `2L`).
#' @param ar_order Non-negative integer autoregressive lag order (default `0L`).
#' @param switching_variance Logical; allow regime-specific innovation
#'   variances? Default `FALSE`.
#' @param max_em_iter Maximum EM iterations (default `200L`).
#' @param em_tol EM log-likelihood convergence tolerance (default `1e-7`).
#' @param polish_lbfgs Logical; run L-BFGS direct MLE polish after EM? Default
#'   `TRUE`.
#' @param lbfgs_max_iter Maximum L-BFGS polish iterations (default `150L`).
#' @returns An S3 object of class `"so_markov_switching"`.
#' @export
so_markov_switching <- function(
  y,
  x = NULL,
  k_regimes = 2L,
  ar_order = 0L,
  switching_variance = FALSE,
  max_em_iter = 200L,
  em_tol = 1e-7,
  polish_lbfgs = TRUE,
  lbfgs_max_iter = 150L
) {
  res <- rs_tsa_markov_switching(
    ensure_real_vec(as.numeric(y), "y"),
    as.integer(k_regimes)[1L],
    as.integer(ar_order)[1L],
    isTRUE(switching_variance),
    as.integer(max_em_iter)[1L],
    as.double(em_tol)[1L],
    isTRUE(polish_lbfgs),
    as.integer(lbfgs_max_iter)[1L],
    tsa_as_opt_matrix(x, "x")
  )
  class(res) <- "so_markov_switching"
  res
}

# Financial Volatility (GARCH, DCC-GARCH & Realized Measures) ------------------

#' Univariate GARCH-Family Volatility Modeling via StatOxide
#'
#' Fits `ARCH`, `GARCH`, `GJR-GARCH`, `TARCH`, `EGARCH`, `APARCH`, `FIGARCH`,
#' or RiskMetrics `EWMA` volatility models with `zero`, `constant`, `arx`, or
#' `harx` mean specifications and `normal`, `student_t`, `hansen_skew_t`, or
#' `ged` innovation distributions, Bollerslev-Wooldridge QML robust standard
#' errors, and analytic, simulation, or filtered historical bootstrap forecasts.
#'
#' @param y Numeric return series vector.
#' @param mean Mean model: `"constant"` (default), `"zero"`, `"arx"`, or
#'   `"harx"`.
#' @param vol Volatility specification: `"garch"` (default), `"arch"`,
#'   `"gjr_garch"`, `"tarch"`, `"egarch"`, `"aparch"`, `"figarch"`, or `"ewma"`.
#' @param p Non-negative integer lagged variance order (default `1L`).
#' @param o Optional asymmetric shock order (defaults to `1L` for asymmetric
#'   models).
#' @param q Non-negative integer ARCH shock order (default `1L`).
#' @param dist Innovation distribution: `"normal"` (default), `"student_t"`,
#'   `"hansen_skew_t"`, or `"ged"`.
#' @param ar_lags Lag order for `mean = "arx"` (default `1L`).
#' @param har_lags Optional integer vector of HAR aggregation horizons for
#'   `mean = "harx"` (`NULL` uses daily/weekly/monthly `c(1L, 5L, 22L)`).
#' @param d_trunc Fractional differencing truncation lag for `vol = "figarch"`
#'   (default `500L`).
#' @param ewma_lambda Decay factor for `vol = "ewma"` (default `0.94`).
#' @param exog Optional exogenous regressor vector or matrix for the mean
#'   equation.
#' @param max_iter Maximum optimizer iterations (default `300L`).
#' @param forecast_steps Number of forecast steps (`0L` skips forecasting,
#'   default `0L`).
#' @param forecast_method Forecast method: `"analytic"` (default),
#'   `"simulation"`, or `"bootstrap"`.
#' @param forecast_sims Number of Monte Carlo / bootstrap paths (default `1000L`).
#' @param forecast_seed Deterministic RNG seed for simulation/bootstrap
#'   forecasts (default `42L`).
#' @returns An S3 object of class `"so_garch"`.
#' @export
so_garch <- function(
  y,
  mean = c("constant", "zero", "arx", "harx"),
  vol = c("garch", "arch", "gjr_garch", "tarch", "egarch", "aparch", "figarch", "ewma"),
  p = 1L,
  o = NULL,
  q = 1L,
  dist = c("normal", "student_t", "hansen_skew_t", "ged"),
  ar_lags = 1L,
  har_lags = NULL,
  d_trunc = 500L,
  ewma_lambda = 0.94,
  exog = NULL,
  max_iter = 300L,
  forecast_steps = 0L,
  forecast_method = c("analytic", "simulation", "bootstrap"),
  forecast_sims = 1000L,
  forecast_seed = 42L
) {
  mean <- match.arg(mean)
  vol <- match.arg(vol)
  dist <- match.arg(dist)
  forecast_method <- match.arg(forecast_method)
  res <- rs_tsa_garch(
    ensure_real_vec(as.numeric(y), "y"),
    mean,
    vol,
    as.integer(p)[1L],
    as.integer(q)[1L],
    dist,
    as.integer(ar_lags)[1L],
    as.integer(d_trunc)[1L],
    as.double(ewma_lambda)[1L],
    as.integer(max_iter)[1L],
    as.integer(forecast_steps)[1L],
    forecast_method,
    as.integer(forecast_sims)[1L],
    as.integer(forecast_seed)[1L],
    as_opt_int(o, "o"),
    if (is.null(har_lags)) NULL else as.integer(har_lags),
    tsa_as_opt_matrix(exog, "exog")
  )
  class(res) <- "so_garch"
  res
}

#' Engle (2002) Dynamic Conditional Correlation (DCC-GARCH) via StatOxide
#'
#' Fits two-step Dynamic Conditional Correlation (`DCC(1, 1)`) multivariate
#' volatility models with univariate GARCH-family marginals.
#'
#' @param returns Numeric `T x N` matrix of multivariate asset returns.
#' @param mean Marginal mean model: `"constant"` (default), `"zero"`, `"arx"`,
#'   or `"harx"`.
#' @param vol Marginal volatility model: `"garch"` (default), `"arch"`,
#'   `"gjr_garch"`, `"tarch"`, `"egarch"`, `"aparch"`, `"figarch"`, or `"ewma"`.
#' @param p Marginal variance lag order (default `1L`).
#' @param o Optional asymmetric shock order.
#' @param q Marginal ARCH lag order (default `1L`).
#' @param dist Marginal innovation distribution: `"normal"` (default),
#'   `"student_t"`, `"hansen_skew_t"`, or `"ged"`.
#' @param max_iter Maximum optimizer iterations (default `200L`).
#' @returns An S3 object of class `"so_dcc_garch"` containing `marginals`, `a`,
#'   `b`, `q_bar`, `correlations`, `covariances`, log-likelihoods, and ICs.
#' @export
so_dcc_garch <- function(
  returns,
  mean = c("constant", "zero", "arx", "harx"),
  vol = c("garch", "arch", "gjr_garch", "tarch", "egarch", "aparch", "figarch", "ewma"),
  p = 1L,
  o = NULL,
  q = 1L,
  dist = c("normal", "student_t", "hansen_skew_t", "ged"),
  max_iter = 200L
) {
  mean <- match.arg(mean)
  vol <- match.arg(vol)
  dist <- match.arg(dist)
  res <- rs_tsa_dcc_garch(
    ensure_real_matrix(as.matrix(returns), "returns"),
    mean,
    vol,
    as.integer(p)[1L],
    as.integer(q)[1L],
    dist,
    as.integer(max_iter)[1L],
    as_opt_int(o, "o")
  )
  class(res) <- "so_dcc_garch"
  res
}

#' Realized Variance from High-Frequency Returns via StatOxide
#'
#' Computes realized variance `sum(r_i^2)` from high-frequency intraday returns.
#'
#' @param returns Numeric vector of intraday returns.
#' @returns Numeric scalar realized variance.
#' @export
so_realized_variance <- function(returns) {
  rs_tsa_realized_variance(ensure_real_vec(as.numeric(returns), "returns"))
}

#' Barndorff-Nielsen & Shephard Bipower Variation via StatOxide
#'
#' Computes the jump-robust bipower variation estimator of integrated variance
#' from high-frequency intraday returns.
#'
#' @param returns Numeric vector of intraday returns.
#' @returns Numeric scalar bipower variation.
#' @export
so_bipower_variation <- function(returns) {
  rs_tsa_bipower_variation(ensure_real_vec(as.numeric(returns), "returns"))
}

#' Barndorff-Nielsen & Shephard (2006) Jump Test via StatOxide
#'
#' Tests for price jumps in high-frequency returns by comparing realized
#' variance against jump-robust bipower variation with tripower quarticity
#' scaling.
#'
#' @param returns Numeric vector of intraday returns.
#' @returns An S3 object of class `c("so_bns_jump_test", "so_htest")`.
#' @export
so_bns_jump_test <- function(returns) {
  raw <- rs_tsa_bns_jump_test(ensure_real_vec(as.numeric(returns), "returns"))
  structure(
    list(
      method = "Barndorff-Nielsen & Shephard jump test",
      statistic = raw$z_statistic,
      p.value = raw$p_value,
      realized_variance = raw$realized_variance,
      bipower_variation = raw$bipower_variation,
      tripower_quarticity = raw$tripower_quarticity,
      jump_component = raw$jump_component,
      z_statistic = raw$z_statistic,
      nobs = raw$nobs,
      alternative = "jumps present",
      data.name = deparse(substitute(returns))
    ),
    class = c("so_bns_jump_test", "so_htest")
  )
}

#' Barndorff-Nielsen et al. (2008) Realized Kernel Variance via StatOxide
#'
#' Computes the Parzen-kernel microstructure-noise-robust realized kernel
#' variance estimator from high-frequency intraday returns.
#'
#' @param returns Numeric vector of intraday returns.
#' @param bandwidth Non-negative integer Parzen kernel bandwidth (default `5L`).
#' @returns Numeric scalar realized kernel variance estimate.
#' @export
so_realized_kernel <- function(returns, bandwidth = 5L) {
  rs_tsa_realized_kernel(
    ensure_real_vec(as.numeric(returns), "returns"),
    as.integer(bandwidth)[1L]
  )
}

# Dependent Time-Series Bootstrap, Hansen SPA & Model Confidence Set -----------

#' Politis-Romano Circular Block Bootstrap Indices via StatOxide
#'
#' Generates a deterministic `n_boot x n` integer matrix of 1-based R indices
#' (`1..n`) using the Politis-Romano (1992) circular block bootstrap.
#'
#' @param n Positive integer series length.
#' @param block_len Positive integer fixed block length.
#' @param n_boot Positive integer number of bootstrap replications (default
#'   `1000L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An `n_boot x n` integer matrix of 1-based R indices.
#' @export
so_circular_block_bootstrap <- function(n, block_len, n_boot = 1000L, seed = 42L) {
  rs_tsa_circular_block_bootstrap(
    as.integer(n)[1L],
    as.integer(block_len)[1L],
    as.integer(n_boot)[1L],
    as.integer(seed)[1L]
  )
}

#' Kunsch Moving Block Bootstrap Indices via StatOxide
#'
#' Generates a deterministic `n_boot x n` integer matrix of 1-based R indices
#' (`1..n`) using the Kunsch (1989) moving block bootstrap.
#'
#' @param n Positive integer series length.
#' @param block_len Positive integer fixed block length.
#' @param n_boot Positive integer number of bootstrap replications (default
#'   `1000L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An `n_boot x n` integer matrix of 1-based R indices.
#' @export
so_moving_block_bootstrap <- function(n, block_len, n_boot = 1000L, seed = 42L) {
  rs_tsa_moving_block_bootstrap(
    as.integer(n)[1L],
    as.integer(block_len)[1L],
    as.integer(n_boot)[1L],
    as.integer(seed)[1L]
  )
}

#' Politis-Romano Stationary Bootstrap Indices via StatOxide
#'
#' Generates a deterministic `n_boot x n` integer matrix of 1-based R indices
#' (`1..n`) using the Politis-Romano (1994) stationary bootstrap with
#' geometrically distributed random block lengths.
#'
#' @param n Positive integer series length.
#' @param avg_block_len Positive numeric expected block length (default `10.0`).
#' @param n_boot Positive integer number of bootstrap replications (default
#'   `1000L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An `n_boot x n` integer matrix of 1-based R indices.
#' @export
so_stationary_bootstrap <- function(n, avg_block_len = 10.0, n_boot = 1000L, seed = 42L) {
  rs_tsa_stationary_bootstrap(
    as.integer(n)[1L],
    as.double(avg_block_len)[1L],
    as.integer(n_boot)[1L],
    as.integer(seed)[1L]
  )
}

#' Hansen (2005) Superior Predictive Ability (SPA) Test via StatOxide
#'
#' Tests whether any competing forecast model outperforms a benchmark model
#' using stationary bootstrap lower, consistent, and upper p-values.
#' `best_model_index` is returned as a 1-based column index of `model_losses`.
#'
#' @param benchmark_loss Numeric vector of length `T` of benchmark forecast
#'   losses.
#' @param model_losses Numeric `T x M` matrix (or length-`T` vector) of
#'   competing model losses.
#' @param avg_block_len Expected stationary bootstrap block length (default
#'   `10.0`).
#' @param n_boot Number of stationary bootstrap replications (default `1000L`).
#' @param studentized Logical; studentize loss differentials by HAC standard
#'   errors? Default `TRUE`.
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_spa_test", "so_htest")`.
#' @export
so_spa_test <- function(
  benchmark_loss,
  model_losses,
  avg_block_len = 10.0,
  n_boot = 1000L,
  studentized = TRUE,
  seed = 42L
) {
  raw <- rs_tsa_spa_test(
    ensure_real_vec(as.numeric(benchmark_loss), "benchmark_loss"),
    tsa_as_matrix_or_vec(model_losses, "model_losses"),
    as.double(avg_block_len)[1L],
    as.integer(n_boot)[1L],
    isTRUE(studentized),
    as.integer(seed)[1L]
  )
  structure(
    list(
      method = "Hansen Superior Predictive Ability (SPA) test",
      statistic = raw$statistic,
      p.value = raw$p_consistent,
      p_lower = raw$p_lower,
      p_consistent = raw$p_consistent,
      p_upper = raw$p_upper,
      mean_diff = raw$mean_diff,
      omega_hat = raw$omega_hat,
      best_model_index = raw$best_model_index,
      nobs = raw$nobs,
      n_models = raw$n_models,
      alternative = "at least one model beats benchmark",
      data.name = paste(deparse(substitute(benchmark_loss)), "vs", deparse(substitute(model_losses)))
    ),
    class = c("so_spa_test", "so_htest")
  )
}

#' Hansen-Lunde-Nason (2011) Model Confidence Set (MCS) via StatOxide
#'
#' Identifies the set of superior forecasting models at significance level
#' `alpha` via sequential stationary-bootstrap elimination. Returned model
#' indices (`included`, `excluded`, `elimination_order`) are 1-based column
#' indices of `losses`.
#'
#' @param losses Numeric `T x M` matrix of forecast losses across `M >= 2`
#'   models.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param avg_block_len Expected stationary bootstrap block length (default
#'   `10.0`).
#' @param n_boot Number of stationary bootstrap replications (default `1000L`).
#' @param stat Equivalence test statistic: `"range"` (default) or `"max"`.
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_mcs"` containing `included`, `excluded`,
#'   `p_values`, `elimination_order`, `mean_losses`, `alpha`, `stat`, `nobs`,
#'   and `n_models`.
#' @export
so_model_confidence_set <- function(
  losses,
  alpha = 0.05,
  avg_block_len = 10.0,
  n_boot = 1000L,
  stat = c("range", "max"),
  seed = 42L
) {
  stat <- match.arg(stat)
  res <- rs_tsa_model_confidence_set(
    ensure_real_matrix(as.matrix(losses), "losses"),
    as.double(alpha)[1L],
    as.double(avg_block_len)[1L],
    as.integer(n_boot)[1L],
    stat,
    as.integer(seed)[1L]
  )
  class(res) <- "so_mcs"
  res
}

#' Combinatorially Symmetric Cross-Validation (CSCV) Overfitting Test via StatOxide
#'
#' Quantifies model-selection overfitting across balanced temporal half-splits
#' of a `T x N` matrix of sequential performance scores (`N >= 2` candidate
#' models; higher values indicate better performance) via
#' `so_tsa::cscv_overfitting_test`. Returned winning column indices
#' (`selected_models`) are 1-based column indices into `scores`.
#'
#' @param scores Numeric `T x N` matrix of sequential model performance scores
#'   (`N >= 2`).
#' @param n_blocks Even positive integer number of contiguous equal-length
#'   blocks `S >= 2` dividing `nrow(scores)` (default `16L`).
#' @param metric Half-sample model scoring functional: `"mean"` (default) or
#'   `"studentized"` (`mean / sd`).
#' @param ddof Non-negative integer degrees-of-freedom adjustment used when
#'   `metric = "studentized"` (default `1L`).
#' @param max_combinations Optional positive integer cap on evaluated balanced
#'   splits (`NULL` enumerates all `choose(S, S / 2)` splits).
#' @param oos_threshold Numeric threshold `tau` for `prob_oos_below_threshold`
#'   (default `0.0`).
#' @param seed Non-negative integer deterministic RNG seed used when subsampling
#'   splits (default `42L`).
#' @returns An S3 object of class `"so_cscv"` containing `p_overfit`,
#'   `logit_mean`, `logit_std`, `logit_median`, `logit_q05`, `logit_q25`,
#'   `logit_q75`, `logit_q95`, `degradation_slope`, `degradation_intercept`,
#'   `prob_oos_below_threshold`, `logits`, `relative_ranks`,
#'   `selected_is_scores`, `selected_oos_scores`, `selected_models` (1-based),
#'   `n_combinations`, `n_blocks`, `block_len`, `n_obs`, `n_models`,
#'   `subsampled`, and `oos_threshold`.
#' @export
so_cscv_overfitting_test <- function(
  scores,
  n_blocks = 16L,
  metric = c("mean", "studentized"),
  ddof = 1L,
  max_combinations = NULL,
  oos_threshold = 0.0,
  seed = 42L
) {
  metric <- match.arg(metric)
  res <- rs_tsa_cscv_overfitting_test(
    ensure_real_matrix(scores, "scores"),
    as.integer(n_blocks)[1L],
    metric,
    as.integer(ddof)[1L],
    as.double(oos_threshold)[1L],
    as.integer(seed)[1L],
    as_opt_int(max_combinations, "max_combinations")
  )
  class(res) <- "so_cscv"
  res
}

# Internal helpers for Batch R-3 extensions -----------------------------------

tsa_as_hmm_input <- function(x, name = "x") {
  if (is.list(x) && !is.data.frame(x)) {
    return(lapply(x, function(el) tsa_as_matrix_or_vec(el, name)))
  }
  tsa_as_matrix_or_vec(x, name)
}

tsa_as_hawkes_alpha <- function(alpha, name = "alpha") {
  if (is.list(alpha) && !is.data.frame(alpha)) {
    return(lapply(alpha, function(m) ensure_real_matrix(as.matrix(m), name)))
  }
  if (is.array(alpha) && length(dim(alpha)) == 3L) {
    return(ensure_real_array3(alpha, name))
  }
  if (is.matrix(alpha)) {
    return(ensure_real_matrix(alpha, name))
  }
  ensure_real_vec(as.numeric(alpha), name)
}

tsa_as_permbu_samples <- function(samples, name = "marginal_samples") {
  if (is.list(samples) && !is.data.frame(samples)) {
    return(lapply(samples, function(m) ensure_real_matrix(as.matrix(m), name)))
  }
  ensure_real_array3(samples, name)
}

tsa_as_panel_series <- function(series) {
  if (is.data.frame(series)) {
    if (!all(c("unique_id", "y") %in% names(series))) {
      stop("`series` data.frame must contain columns `unique_id` and `y` (and optional `ds`).", call. = FALSE)
    }
    ids <- as.character(series$unique_id)
    if (anyNA(ids)) {
      stop("`series$unique_id` must not contain NA.", call. = FALSE)
    }
    u_ids <- unique(ids)
    y_all <- ensure_real_vec(as.numeric(series$y), "y")
    has_ds <- "ds" %in% names(series)
    ds_all <- if (has_ds) ensure_real_vec(as.numeric(series$ds), "ds") else NULL
    return(lapply(u_ids, function(uid) {
      idx <- which(ids == uid)
      yv <- y_all[idx]
      dv <- if (has_ds) ds_all[idx] else as.double(seq_along(yv))
      list(unique_id = uid, ds = dv, y = yv)
    }))
  }
  if (is.list(series)) {
    if (length(series) == 0L) {
      stop("`series` must not be empty.", call. = FALSE)
    }
    nms <- names(series)
    return(lapply(seq_along(series), function(i) {
      el <- series[[i]]
      if (is.list(el) && !is.data.frame(el)) {
        uid <- el$unique_id
        if (is.null(uid) && !is.null(nms) && nzchar(nms[i])) {
          uid <- nms[i]
        }
        if (is.null(uid)) {
          stop(sprintf("`series[[%d]]` missing `unique_id`.", i), call. = FALSE)
        }
        yv <- ensure_real_vec(as.numeric(el$y), "y")
        dv <- if (is.null(el$ds)) as.double(seq_along(yv)) else ensure_real_vec(as.numeric(el$ds), "ds")
        list(unique_id = as.character(uid)[1L], ds = dv, y = yv)
      } else {
        uid <- if (!is.null(nms) && nzchar(nms[i])) nms[i] else paste0("series_", i)
        yv <- ensure_real_vec(as.numeric(el), uid)
        list(unique_id = uid, ds = as.double(seq_along(yv)), y = yv)
      }
    }))
  }
  stop("`series` must be a data.frame(unique_id, y[, ds]), a list of series lists, or a named list of numeric vectors.", call. = FALSE)
}

tsa_as_batch_models <- function(models) {
  if (is.character(models)) {
    if (length(models) == 0L || anyNA(models)) {
      stop("`models` must be a non-empty character vector without NA.", call. = FALSE)
    }
    return(as.list(models))
  }
  if (is.list(models) && !is.data.frame(models)) {
    if (length(models) == 0L) {
      stop("`models` must not be empty.", call. = FALSE)
    }
    return(models)
  }
  stop("`models` must be a character vector of model names or a list of model names / config lists.", call. = FALSE)
}

# Changepoint Detection (PELT, BinSeg, Kernel CPD & BOCPD) --------------------

#' Pruned Exact Linear Time (PELT) Changepoint Detection via StatOxide
#'
#' Exact O(n) global dynamic programming changepoint detection (Killick,
#' Fearnhead & Eckley 2012) across 6 segment cost functionals (`"l2"`,
#' `"normal"`, `"poisson"`, `"linear_trend"`, `"rbf_kernel"`, `"rank"`) and 4
#' penalty rules (`"bic"`, `"aic"`, `"mbic"`, or a non-negative numeric manual
#' penalty).
#'
#' @param data Numeric vector or `T x D` matrix of observations.
#' @param cost Segment cost functional: `"l2"` (default), `"normal"`,
#'   `"poisson"`, `"linear_trend"`, `"rbf_kernel"`, or `"rank"`.
#' @param penalty Complexity penalty: `"bic"` (default), `"aic"`, `"mbic"`, or
#'   a non-negative numeric scalar.
#' @param min_size Positive integer minimum segment length (default `2L`).
#' @param var_floor Positive variance ridge floor for `cost = "normal"`
#'   (default `1e-6`).
#' @param gamma Optional positive RBF bandwidth for `cost = "rbf_kernel"`
#'   (`NULL` uses the median pairwise squared-distance heuristic).
#' @param clip_exponent Logical; clip RBF kernel exponents? Default `FALSE`.
#' @param nystrom_threshold Sample size threshold above which `rbf_kernel`
#'   switches to Nystrom RKHS approximation (default `4096L`).
#' @param nystrom_rank Nystrom landmark rank (default `256L`).
#' @returns An S3 object of class `"so_changepoint"` containing `changepoints`,
#'   `segments` (1-based inclusive `[start, end]` matrix), `total_cost`,
#'   `penalty_value`, `nobs`, and `n_dims`.
#' @export
so_pelt_detect <- function(
  data,
  cost = c("l2", "normal", "poisson", "linear_trend", "rbf_kernel", "rank"),
  penalty = "bic",
  min_size = 2L,
  var_floor = 1e-6,
  gamma = NULL,
  clip_exponent = FALSE,
  nystrom_threshold = 4096L,
  nystrom_rank = 256L
) {
  cost <- match.arg(cost)
  res <- rs_tsa_pelt_detect(
    tsa_as_matrix_or_vec(data, "data"),
    cost,
    penalty,
    as.integer(min_size)[1L],
    as.double(var_floor)[1L],
    isTRUE(clip_exponent),
    as.integer(nystrom_threshold)[1L],
    as.integer(nystrom_rank)[1L],
    tsa_as_opt_double(gamma, "gamma")
  )
  class(res) <- "so_changepoint"
  res
}

#' Binary Segmentation Changepoint Detection via StatOxide
#'
#' Max-heap greedy binary segmentation offline changepoint detection with
#' optional maximum changepoint count `max_bkps`.
#'
#' @inheritParams so_pelt_detect
#' @param max_bkps Optional positive integer cap on the number of detected
#'   changepoints (`NULL` imposes no cap).
#' @returns An S3 object of class `"so_changepoint"`.
#' @export
so_binseg_detect <- function(
  data,
  cost = c("l2", "normal", "poisson", "linear_trend", "rbf_kernel", "rank"),
  penalty = "bic",
  min_size = 2L,
  max_bkps = NULL,
  var_floor = 1e-6,
  gamma = NULL,
  clip_exponent = FALSE,
  nystrom_threshold = 4096L,
  nystrom_rank = 256L
) {
  cost <- match.arg(cost)
  res <- rs_tsa_binseg_detect(
    tsa_as_matrix_or_vec(data, "data"),
    cost,
    penalty,
    as.integer(min_size)[1L],
    as.double(var_floor)[1L],
    isTRUE(clip_exponent),
    as.integer(nystrom_threshold)[1L],
    as.integer(nystrom_rank)[1L],
    as_opt_int(max_bkps, "max_bkps"),
    tsa_as_opt_double(gamma, "gamma")
  )
  class(res) <- "so_changepoint"
  res
}

#' Nonparametric RBF Kernel Changepoint Detection via StatOxide
#'
#' Detects distributional changepoints using exact RBF Gram prefix sums (for
#' `n <= nystrom_threshold`) or Nystrom RKHS features with exact PELT pruning.
#'
#' @param data Numeric vector or `T x D` matrix of observations.
#' @param gamma Optional positive RBF bandwidth (`NULL` uses the median
#'   heuristic).
#' @param penalty Complexity penalty: `"bic"` (default), `"aic"`, `"mbic"`, or
#'   a non-negative numeric scalar.
#' @param min_size Positive integer minimum segment length (default `2L`).
#' @param nystrom_threshold Exact-vs-Nystrom sample threshold (default `4096L`).
#' @param nystrom_rank Nystrom landmark rank (default `256L`).
#' @returns An S3 object of class `"so_changepoint"`.
#' @export
so_kernel_cpd_detect <- function(
  data,
  gamma = NULL,
  penalty = "bic",
  min_size = 2L,
  nystrom_threshold = 4096L,
  nystrom_rank = 256L
) {
  res <- rs_tsa_kernel_cpd_detect(
    tsa_as_matrix_or_vec(data, "data"),
    penalty,
    as.integer(min_size)[1L],
    as.integer(nystrom_threshold)[1L],
    as.integer(nystrom_rank)[1L],
    tsa_as_opt_double(gamma, "gamma")
  )
  class(res) <- "so_changepoint"
  res
}

#' @export
print.so_changepoint <- function(x, ...) {
  cat(sprintf(
    "StatOxide Changepoint Detection (n = %d, dims = %d, cost = %.4f, penalty = %.4f)\n",
    x$nobs,
    x$n_dims,
    x$total_cost,
    x$penalty_value
  ))
  if (length(x$changepoints) == 0L) {
    cat("Detected changepoints: none\n")
  } else {
    cat("Detected changepoints:", paste(x$changepoints, collapse = ", "), "\n")
  }
  invisible(x)
}

#' Bayesian Online Changepoint Detection (BOCPD) via StatOxide
#'
#' Runs exact log-space Adams & MacKay (2007) Bayesian Online Changepoint
#' Detection with Normal-Inverse-Gamma (`"normal"`) or Poisson-Gamma
#' (`"poisson_gamma"`) conjugate predictive models. `detected_changepoints` are
#' returned as 1-based R indices into `y`.
#'
#' @param y Numeric univariate time series vector.
#' @param model Conjugate model: `"normal"` (default) or `"poisson_gamma"`.
#' @param hazard Constant hazard rate in `(0, 1)` (default `0.01`).
#' @param prune_tol Run-length probability pruning threshold in `[0, 1)`
#'   (default `1e-6`).
#' @param cp_threshold Posterior changepoint probability threshold in `[0, 1]`
#'   for flagging `detected_changepoints` (default `0.5`).
#' @param mu0 Normal-Inverse-Gamma prior mean (default `0.0`).
#' @param kappa0 Normal-Inverse-Gamma prior precision weight `> 0` (default
#'   `1.0`).
#' @param alpha0 Prior Gamma shape `> 0` (default `1.0`).
#' @param beta0 Prior Gamma rate `> 0` (default `1.0`).
#' @returns An S3 object of class `"so_bocpd"` with `map_run_lengths`,
#'   `changepoint_probs`, `expected_run_lengths`, `detected_changepoints`
#'   (1-based), and `log_evidence`.
#' @export
so_bocpd_detect <- function(
  y,
  model = c("normal", "poisson_gamma"),
  hazard = 0.01,
  prune_tol = 1e-6,
  cp_threshold = 0.5,
  mu0 = 0.0,
  kappa0 = 1.0,
  alpha0 = 1.0,
  beta0 = 1.0
) {
  model <- match.arg(model)
  res <- rs_tsa_bocpd_detect(
    ensure_real_vec(as.numeric(y), "y"),
    model,
    as.double(hazard)[1L],
    as.double(prune_tol)[1L],
    as.double(cp_threshold)[1L],
    as.double(mu0)[1L],
    as.double(kappa0)[1L],
    as.double(alpha0)[1L],
    as.double(beta0)[1L]
  )
  class(res) <- "so_bocpd"
  res
}

#' @export
print.so_bocpd <- function(x, ...) {
  cat(sprintf(
    "StatOxide BOCPD (n = %d, log_evidence = %.4f)\n",
    length(x$map_run_lengths),
    x$log_evidence
  ))
  if (length(x$detected_changepoints) == 0L) {
    cat("Detected changepoints: none\n")
  } else {
    cat("Detected changepoints (1-based):", paste(x$detected_changepoints, collapse = ", "), "\n")
  }
  invisible(x)
}

# Hierarchical & Probabilistic Forecast Reconciliation -------------------------

#' Hierarchical & Grouped Forecast Reconciliation via StatOxide
#'
#' Reconciles base forecasts to satisfy exact hierarchical/grouped coherence
#' `Y_tilde = S %*% Y_bot_tilde` using Bottom-Up, Top-Down (`top_down_ahp`,
#' `top_down_pha`, `top_down_forecast`), Minimum Trace (`mint_ols`,
#' `mint_wls_struct`, `mint_wls_var`, `mint_shrink`), or Empirical Risk
#' Minimization (`erm_closed`, `erm_reg`, `erm_reg_bu`).
#'
#' @param hierarchy Binary summing matrix `S` of shape `n_all x n_bot`.
#' @param base_forecasts Numeric `n_all x H` matrix (or length-`n_all` vector)
#'   of base forecasts.
#' @param method Reconciliation method (default `"mint_shrink"`).
#' @param residuals Optional `T x n_all` matrix of 1-step in-sample forecast
#'   residuals (required for `"mint_wls_var"` and `"mint_shrink"`).
#' @param actuals Optional `T x n_all` matrix of historical actuals (required
#'   for `"top_down_ahp"`, `"top_down_pha"`, and ERM variants).
#' @param base_in_sample Optional `T x n_all` matrix of in-sample base
#'   forecasts (for ERM variants).
#' @param erm_lambda Non-negative L1 penalty for `"erm_reg"` and `"erm_reg_bu"`
#'   (default `0.0`).
#' @returns An S3 object of class `"so_reconcile"` containing `reconciled`,
#'   `bottom_forecasts`, `p_matrix`, `shrinkage_lambda`, `reconciled_cov`, and
#'   `coherence_error`.
#' @export
so_reconcile_forecasts <- function(
  hierarchy,
  base_forecasts,
  method = c(
    "mint_shrink",
    "bottom_up",
    "top_down_ahp",
    "top_down_pha",
    "top_down_forecast",
    "mint_ols",
    "mint_wls_struct",
    "mint_wls_var",
    "erm_closed",
    "erm_reg",
    "erm_reg_bu"
  ),
  residuals = NULL,
  actuals = NULL,
  base_in_sample = NULL,
  erm_lambda = 0.0
) {
  method <- match.arg(method)
  res <- rs_tsa_reconcile_forecasts(
    ensure_real_matrix(as.matrix(hierarchy), "hierarchy"),
    tsa_as_matrix_or_vec(base_forecasts, "base_forecasts"),
    method,
    as.double(erm_lambda)[1L],
    tsa_as_opt_matrix(residuals, "residuals"),
    tsa_as_opt_matrix(actuals, "actuals"),
    tsa_as_opt_matrix(base_in_sample, "base_in_sample")
  )
  class(res) <- "so_reconcile"
  res
}

#' @export
print.so_reconcile <- function(x, ...) {
  cat(sprintf(
    "StatOxide Forecast Reconciliation (%d series x %d horizons, coherence_error = %.3e)\n",
    nrow(x$reconciled),
    ncol(x$reconciled),
    x$coherence_error
  ))
  invisible(x)
}

#' Probabilistic PERMBU Forecast Reconciliation via StatOxide
#'
#' Produces coherent joint predictive sample trajectories via the Taieb, Taylor
#' & Hyndman (2017) PERMBU empirical rank-copula algorithm.
#'
#' @param hierarchy Binary summing matrix `S` of shape `n_all x n_bot`.
#' @param marginal_samples Either a 3D numeric array of dim `(H, n_all, M)` or
#'   a list of `H` numeric matrices each of shape `n_all x M`.
#' @param residuals Numeric `T x n_all` matrix of in-sample residuals supplying
#'   the empirical rank copula.
#' @param seed Optional non-negative integer RNG seed for subsampling residuals
#'   when `M != nrow(residuals)`.
#' @returns An S3 object of class `"so_permbu"` containing `samples` (3D array
#'   `H x n_all x M`), `mean` (`n_all x H` matrix), and `coherence_error`.
#' @export
so_reconcile_permbu <- function(hierarchy, marginal_samples, residuals, seed = NULL) {
  res <- rs_tsa_reconcile_permbu(
    ensure_real_matrix(as.matrix(hierarchy), "hierarchy"),
    tsa_as_permbu_samples(marginal_samples, "marginal_samples"),
    ensure_real_matrix(as.matrix(residuals), "residuals"),
    as_opt_int(seed, "seed")
  )
  class(res) <- "so_permbu"
  res
}

#' @export
print.so_permbu <- function(x, ...) {
  d <- dim(x$samples)
  cat(sprintf(
    "StatOxide PERMBU Reconciliation (%d horizons x %d series x %d draws, coherence_error = %.3e)\n",
    d[1L],
    d[2L],
    d[3L],
    x$coherence_error
  ))
  invisible(x)
}

# Macroeconometrics: MIDAS, ARDL-ECM, Politis-White, DM, CW, VaR/ES & DFM-MQ --

#' Mixed Data Sampling (MIDAS) Regression via StatOxide
#'
#' Fits a Ghysels, Sinko & Valkanov (2007) MIDAS regression with Exponential
#' Almon (`"exp_almon"`), Beta (`"beta"`), Zero-end Beta (`"beta_zero"`), or
#' linear Almon polynomial (`"almon_poly"`) lag weights and Newey-West HAC
#' standard errors.
#'
#' @param y Numeric vector of low-frequency target observations (length `T`).
#' @param x_hf Numeric `T x K` matrix of high-frequency lagged regressors.
#' @param z_lf Optional numeric `T x d` matrix (or vector) of low-frequency
#'   exogenous regressors.
#' @param weight Lag weight polynomial: `"exp_almon"` (default), `"beta"`,
#'   `"beta_zero"`, or `"almon_poly"`.
#' @param degree Non-negative integer polynomial degree for `"exp_almon"`
#'   (`>= 1L`, default `2L`) or `"almon_poly"` (`>= 0L`).
#' @param include_intercept Logical; include low-frequency intercept? Default
#'   `TRUE`.
#' @param hac_lags Optional non-negative integer Newey-West Bartlett lag
#'   truncation (`NULL` selects automatically).
#' @param max_iter Maximum Levenberg-Marquardt iterations (default `250L`).
#' @returns An S3 object of class `"so_midas"` supporting `predict()`,
#'   `coef()`, `vcov()`, `fitted()`, `residuals()`, `print()`, and `summary()`.
#' @export
so_midas <- function(
  y,
  x_hf,
  z_lf = NULL,
  weight = c("exp_almon", "beta", "beta_zero", "almon_poly"),
  degree = 2L,
  include_intercept = TRUE,
  hac_lags = NULL,
  max_iter = 250L
) {
  weight <- match.arg(weight)
  handle <- MidasHandle$fit(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_matrix_or_vec(x_hf, "x_hf"),
    weight,
    as.integer(degree)[1L],
    isTRUE(include_intercept),
    as.integer(max_iter)[1L],
    tsa_as_opt_matrix(z_lf, "z_lf"),
    as_opt_int(hac_lags, "hac_lags")
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- "so_midas"
  res
}

#' @export
predict.so_midas <- function(object, newdata, z_lf = NULL, ...) {
  object$.handle$predict(
    tsa_as_matrix_or_vec(newdata, "newdata"),
    tsa_as_opt_matrix(z_lf, "z_lf")
  )
}

#' @export
coef.so_midas <- function(object, ...) {
  object$params
}

#' @export
vcov.so_midas <- function(object, hac = TRUE, ...) {
  if (isTRUE(hac)) object$hac_vcov else object$vcov
}

#' @export
fitted.so_midas <- function(object, ...) {
  object$fitted
}

#' @export
residuals.so_midas <- function(object, ...) {
  object$residuals
}

#' @export
print.so_midas <- function(x, ...) {
  cat(sprintf(
    "StatOxide MIDAS (%s, K = %d, n = %d, R2 = %.4f, converged = %s)\n",
    x$weight,
    x$k_lags,
    x$nobs,
    x$r_squared,
    x$converged
  ))
  print(x$params, ...)
  invisible(x)
}

#' @export
summary.so_midas <- function(object, ...) {
  tbl <- cbind(
    Estimate = object$params,
    `HAC Std. Error` = object$hac_std_errors,
    `z value` = object$t_values,
    `Pr(>|z|)` = object$p_values
  )
  cat(sprintf(
    "StatOxide MIDAS Summary (%s, K = %d, n = %d)\nR2 = %.4f, Adj. R2 = %.4f, AIC = %.4f, BIC = %.4f\n\n",
    object$weight,
    object$k_lags,
    object$nobs,
    object$r_squared,
    object$adj_r_squared,
    object$aic,
    object$bic
  ))
  print(tbl, ...)
  invisible(tbl)
}

#' ARDL-ECM & Pesaran-Shin-Smith (2001) Bounds Test via StatOxide
#'
#' Estimates an Autoregressive Distributed Lag Error-Correction Model
#' (`ARDL-ECM`) with automatic or fixed lag selection, Delta-method long-run
#' multipliers, and exact Pesaran, Shin & Smith (2001) Cases I-V cointegration
#' bounds F and t tests.
#'
#' @param y Numeric vector of dependent series observations.
#' @param x Numeric vector or `T x k` matrix of exogenous regressor series.
#' @param max_p Positive integer maximum AR lag order for automatic selection
#'   (default `4L`).
#' @param max_q Non-negative integer maximum distributed lag order for
#'   automatic selection (default `4L`).
#' @param p Optional fixed AR lag order `>= 1L`.
#' @param q Optional fixed integer vector of distributed lag orders (length `k`,
#'   or scalar replicated to `k`).
#' @param case PSS deterministic specification: `"case_iii"` (default),
#'   `"case_i"`, `"case_ii"`, `"case_iv"`, or `"case_v"`.
#' @param criterion Information criterion for lag selection: `"bic"` (default),
#'   `"aic"`, or `"aicc"`.
#' @param mc_reps Non-negative integer Monte Carlo replications for finite-sample
#'   bounds p-values (`0L` uses exact PSS 2001 asymptotic tables for `k <= 10`).
#' @param mc_seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_ardl"` containing `p`, `q`, `case`,
#'   `ect_coef`, `ect_se`, `long_run_coefs`, `long_run_se`, `long_run_vcov`,
#'   `uecm_params`, `uecm_se`, `residuals`, `sigma2`, `r_squared`, `aic`,
#'   `bic`, and `bounds_test`.
#' @export
so_ardl <- function(
  y,
  x,
  max_p = 4L,
  max_q = 4L,
  p = NULL,
  q = NULL,
  case = c("case_iii", "case_i", "case_ii", "case_iv", "case_v"),
  criterion = c("bic", "aic", "aicc"),
  mc_reps = 0L,
  mc_seed = 42L
) {
  case <- match.arg(case)
  criterion <- match.arg(criterion)
  x_mat <- tsa_as_matrix_or_vec(x, "x")
  q_arg <- if (is.null(q)) {
    NULL
  } else {
    qv <- ensure_int_vec(q, "q")
    if (length(qv) == 1L && ncol(x_mat) > 1L) rep(qv, ncol(x_mat)) else qv
  }
  res <- rs_tsa_ardl(
    ensure_real_vec(as.numeric(y), "y"),
    x_mat,
    as.integer(max_p)[1L],
    as.integer(max_q)[1L],
    case,
    criterion,
    as.integer(mc_reps)[1L],
    as.integer(mc_seed)[1L],
    as_opt_int(p, "p"),
    q_arg
  )
  class(res) <- "so_ardl"
  res
}

#' @export
print.so_ardl <- function(x, ...) {
  cat(sprintf(
    "StatOxide ARDL(%d; %s) [%s, n = %d]\nECT = %.4f (SE = %.4f), PSS Bounds F = %.4f\n",
    x$p,
    paste(x$q, collapse = ","),
    x$case,
    x$nobs,
    x$ect_coef,
    x$ect_se,
    x$bounds_test$f_stat
  ))
  invisible(x)
}

#' @export
summary.so_ardl <- function(object, ...) {
  print.so_ardl(object)
  if (length(object$long_run_coefs) > 0L) {
    cat("\nLong-run multipliers:\n")
    lr <- cbind(Estimate = object$long_run_coefs, `Std. Error` = object$long_run_se)
    print(lr, ...)
  }
  cat("\nPSS Bounds F critical values:\n")
  print(object$bounds_test$f_crit, ...)
  invisible(object)
}

#' Politis-White / Patton-Politis-White Optimal Block Length via StatOxide
#'
#' Automatically selects optimal stationary and circular block-bootstrap
#' lengths using the Politis & White (2004) / Patton, Politis & White (2009)
#' flat-top spectral bandwidth rule.
#'
#' @param y Numeric time series vector (length `>= 10`).
#' @returns An S3 object of class `"so_politis_white"` containing
#'   `stationary_block_length`, `circular_block_length`, `bandwidth_m`,
#'   `spectral_g`, and `long_run_var_c0`.
#' @export
so_politis_white_block_length <- function(y) {
  res <- rs_tsa_politis_white_block_length(ensure_real_vec(as.numeric(y), "y"))
  class(res) <- "so_politis_white"
  res
}

#' @export
print.so_politis_white <- function(x, ...) {
  cat(sprintf(
    "Politis-White Optimal Block Length: stationary = %.3f, circular = %.3f (M = %d)\n",
    x$stationary_block_length,
    x$circular_block_length,
    x$bandwidth_m
  ))
  invisible(x)
}

#' Diebold-Mariano Predictive Accuracy Test via StatOxide
#'
#' Runs the Diebold-Mariano (1995) forecast comparison test with optional
#' Harvey-Leybourne-Newbold (1997) small-sample correction and Bartlett LRV
#' fallback.
#'
#' @param e1 Numeric vector of forecast errors from model 1.
#' @param e2 Numeric vector of forecast errors from model 2.
#' @param horizon Positive integer forecast horizon `h` (default `1L`).
#' @param loss Loss function: `"squared"` (default), `"absolute"`, or `"power"`.
#' @param power Positive exponent `p` required when `loss = "power"`.
#' @param hln_correction Logical; apply Harvey-Leybourne-Newbold small-sample
#'   adjustment? Default `TRUE`.
#' @param use_bartlett Logical; force Newey-West Bartlett LRV weights? Default
#'   `FALSE`.
#' @param alternative Alternative hypothesis: `"two.sided"` (default), `"less"`,
#'   or `"greater"`.
#' @returns An S3 object of class `c("so_diebold_mariano_test", "so_htest")`.
#' @export
so_diebold_mariano_test <- function(
  e1,
  e2,
  horizon = 1L,
  loss = c("squared", "absolute", "power"),
  power = NULL,
  hln_correction = TRUE,
  use_bartlett = FALSE,
  alternative = c("two.sided", "less", "greater")
) {
  loss <- match.arg(loss)
  alternative <- match.arg(alternative)
  raw <- rs_tsa_diebold_mariano_test(
    ensure_real_vec(as.numeric(e1), "e1"),
    ensure_real_vec(as.numeric(e2), "e2"),
    as.integer(horizon)[1L],
    loss,
    isTRUE(hln_correction),
    isTRUE(use_bartlett),
    alternative,
    tsa_as_opt_double(power, "power")
  )
  structure(
    list(
      method = "Diebold-Mariano predictive accuracy test",
      statistic = raw$statistic,
      p.value = raw$p_value,
      parameter = raw$df,
      estimate = raw$mean_loss_diff,
      mean_loss_diff = raw$mean_loss_diff,
      lrv = raw$lrv,
      df = raw$df,
      used_bartlett_fallback = raw$used_bartlett_fallback,
      hln_corrected = raw$hln_corrected,
      alternative = alternative,
      data.name = paste(deparse(substitute(e1)), "vs", deparse(substitute(e2)))
    ),
    class = c("so_diebold_mariano_test", "so_htest")
  )
}

#' Clark-West (2007) Nested Forecast Comparison Test via StatOxide
#'
#' Runs the Clark & West (2007) MSPE-adjusted test comparing a parsimonious
#' benchmark forecast `y_hat1` against a larger nested model `y_hat2`.
#'
#' @param y Numeric vector of realized outcomes.
#' @param y_hat1 Numeric vector of benchmark (restricted) model forecasts.
#' @param y_hat2 Numeric vector of nesting (unrestricted) model forecasts.
#' @param horizon Positive integer forecast horizon `h` (default `1L`).
#' @returns An S3 object of class `c("so_clark_west_test", "so_htest")`.
#' @export
so_clark_west_test <- function(y, y_hat1, y_hat2, horizon = 1L) {
  raw <- rs_tsa_clark_west_test(
    ensure_real_vec(as.numeric(y), "y"),
    ensure_real_vec(as.numeric(y_hat1), "y_hat1"),
    ensure_real_vec(as.numeric(y_hat2), "y_hat2"),
    as.integer(horizon)[1L]
  )
  structure(
    list(
      method = "Clark-West MSPE-adjusted nested forecast test",
      statistic = raw$statistic,
      p.value = raw$p_value,
      estimate = raw$mean_adj_diff,
      mean_adj_diff = raw$mean_adj_diff,
      lrv = raw$lrv,
      nobs = raw$nobs,
      alternative = "nesting model has strictly lower MSPE",
      data.name = paste(deparse(substitute(y_hat1)), "vs", deparse(substitute(y_hat2)))
    ),
    class = c("so_clark_west_test", "so_htest")
  )
}

#' Kupiec (1995) Proportion-of-Failures VaR Coverage Test via StatOxide
#'
#' Tests unconditional Value-at-Risk coverage using realized losses `losses`
#' and positive VaR thresholds `var_forecasts` at nominal tail rate `alpha_tail`.
#'
#' @param losses Numeric vector of realized losses `L_t = -R_t`.
#' @param var_forecasts Numeric vector of positive VaR thresholds.
#' @param alpha_tail Nominal tail exceedance probability in `(0, 1)` (default
#'   `0.05`).
#' @returns An S3 object of class `c("so_var_kupiec_test", "so_htest")`.
#' @export
so_var_kupiec_test <- function(losses, var_forecasts, alpha_tail = 0.05) {
  raw <- rs_tsa_var_kupiec_test(
    ensure_real_vec(as.numeric(losses), "losses"),
    ensure_real_vec(as.numeric(var_forecasts), "var_forecasts"),
    as.double(alpha_tail)[1L]
  )
  structure(
    list(
      method = "Kupiec unconditional VaR coverage test",
      statistic = raw$lr_uc,
      p.value = raw$p_value,
      parameter = 1,
      estimate = raw$empirical_rate,
      lr_uc = raw$lr_uc,
      n_exceedances = raw$n_exceedances,
      nobs = raw$nobs,
      empirical_rate = raw$empirical_rate,
      expected_rate = raw$expected_rate,
      alternative = "exceedance rate differs from alpha_tail",
      data.name = deparse(substitute(losses))
    ),
    class = c("so_var_kupiec_test", "so_htest")
  )
}

#' Christoffersen (1998) Conditional VaR Coverage Test via StatOxide
#'
#' Jointly tests unconditional VaR coverage and first-order Markov independence
#' of VaR exceedances.
#'
#' @param losses Numeric vector of realized losses `L_t = -R_t`.
#' @param var_forecasts Numeric vector of positive VaR thresholds.
#' @param alpha_tail Nominal tail exceedance probability in `(0, 1)` (default
#'   `0.05`).
#' @returns An S3 object of class `c("so_var_christoffersen_test", "so_htest")`
#'   with `lr_uc`, `p_value_uc`, `lr_ind`, `p_value_ind`, `lr_cc`,
#'   `p_value_cc`, `n_exceedances`, `nobs`, and `transitions`.
#' @export
so_var_christoffersen_test <- function(losses, var_forecasts, alpha_tail = 0.05) {
  raw <- rs_tsa_var_christoffersen_test(
    ensure_real_vec(as.numeric(losses), "losses"),
    ensure_real_vec(as.numeric(var_forecasts), "var_forecasts"),
    as.double(alpha_tail)[1L]
  )
  structure(
    list(
      method = "Christoffersen conditional VaR coverage test",
      statistic = raw$lr_cc,
      p.value = raw$p_value_cc,
      parameter = 2,
      lr_uc = raw$lr_uc,
      p_value_uc = raw$p_value_uc,
      lr_ind = raw$lr_ind,
      p_value_ind = raw$p_value_ind,
      lr_cc = raw$lr_cc,
      p_value_cc = raw$p_value_cc,
      n_exceedances = raw$n_exceedances,
      nobs = raw$nobs,
      transitions = raw$transitions,
      alternative = "mis-specified coverage or clustered exceedances",
      data.name = deparse(substitute(losses))
    ),
    class = c("so_var_christoffersen_test", "so_htest")
  )
}

#' McNeil & Frey (2000) Expected Shortfall Backtest via StatOxide
#'
#' Tests whether standardized exceedance residuals `(L_t - ES_t) / sigma_t`
#' conditional on VaR exceedances have zero mean against one-sided risk
#' underestimation, with Student-t and optional recentered bootstrap p-values.
#'
#' @param losses Numeric vector of realized losses `L_t = -R_t`.
#' @param var_forecasts Numeric vector of positive VaR thresholds.
#' @param es_forecasts Numeric vector of Expected Shortfall forecasts.
#' @param scales Optional positive volatility scale vector `sigma_t`.
#' @param n_boot Non-negative integer bootstrap replications (`0L` disables
#'   bootstrap p-value, default `0L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_es_mcneil_frey_test", "so_htest")`.
#' @export
so_es_mcneil_frey_test <- function(
  losses,
  var_forecasts,
  es_forecasts,
  scales = NULL,
  n_boot = 0L,
  seed = 42L
) {
  sc <- if (is.null(scales)) NULL else ensure_real_vec(as.numeric(scales), "scales")
  raw <- rs_tsa_es_mcneil_frey_test(
    ensure_real_vec(as.numeric(losses), "losses"),
    ensure_real_vec(as.numeric(var_forecasts), "var_forecasts"),
    ensure_real_vec(as.numeric(es_forecasts), "es_forecasts"),
    as.integer(n_boot)[1L],
    as.integer(seed)[1L],
    sc
  )
  structure(
    list(
      method = "McNeil-Frey Expected Shortfall backtest",
      statistic = raw$statistic,
      p.value = raw$p_value_t,
      parameter = raw$n_exceedances - 1L,
      estimate = raw$mean_exceedance_resid,
      p_value_t = raw$p_value_t,
      p_value_boot = raw$p_value_boot,
      mean_exceedance_resid = raw$mean_exceedance_resid,
      n_exceedances = raw$n_exceedances,
      alternative = "risk underestimation (mean exceedance residual > 0)",
      data.name = deparse(substitute(losses))
    ),
    class = c("so_es_mcneil_frey_test", "so_htest")
  )
}

#' Acerbi & Szekely (2014) Z1/Z2 Expected Shortfall Backtest via StatOxide
#'
#' Computes the Acerbi & Szekely (2014) `Z1` and `Z2` Expected Shortfall test
#' statistics with optional simulation-based left-tail p-values when
#' `sim_losses` (`B x T` matrix) is supplied.
#'
#' @param losses Numeric vector of realized losses `L_t = -R_t`.
#' @param var_forecasts Numeric vector of positive VaR thresholds.
#' @param es_forecasts Numeric vector of strictly positive ES forecasts.
#' @param alpha_tail Nominal tail probability in `(0, 1)` (default `0.05`).
#' @param sim_losses Optional `B x T` numeric matrix of simulated null loss
#'   trajectories.
#' @returns An S3 object of class `"so_es_acerbi_szekely_test"` containing
#'   `z1`, `p_value_z1`, `z2`, `p_value_z2`, `n_exceedances`, and `nobs`.
#' @export
so_es_acerbi_szekely_test <- function(
  losses,
  var_forecasts,
  es_forecasts,
  alpha_tail = 0.05,
  sim_losses = NULL
) {
  res <- rs_tsa_es_acerbi_szekely_test(
    ensure_real_vec(as.numeric(losses), "losses"),
    ensure_real_vec(as.numeric(var_forecasts), "var_forecasts"),
    ensure_real_vec(as.numeric(es_forecasts), "es_forecasts"),
    as.double(alpha_tail)[1L],
    tsa_as_opt_matrix(sim_losses, "sim_losses")
  )
  class(res) <- "so_es_acerbi_szekely_test"
  res
}

#' @export
print.so_es_acerbi_szekely_test <- function(x, ...) {
  z1_str <- if (is.null(x$z1)) "NULL" else sprintf("%.4f", x$z1)
  cat(sprintf(
    "Acerbi-Szekely Expected Shortfall Test (n = %d, exceedances = %d)\nZ1 = %s, Z2 = %.4f\n",
    x$nobs,
    x$n_exceedances,
    z1_str,
    x$z2
  ))
  if (!is.null(x$p_value_z2)) {
    p1_str <- if (is.null(x$p_value_z1)) "NULL" else sprintf("%.4g", x$p_value_z1)
    cat(sprintf("Simulation p-values: p(Z1) = %s, p(Z2) = %.4g\n", p1_str, x$p_value_z2))
  }
  invisible(x)
}

#' Mixed-Frequency Monthly/Quarterly Dynamic Factor Model via StatOxide
#'
#' Estimates a Mariano-Murasawa (2003) / Banbura-Modugno (2014) mixed-frequency
#' dynamic factor model via EM-Kalman smoothing with arbitrary ragged-edge `NA`
#' missingness. The first `n_monthly` columns of `y` are monthly indicators and
#' the last `n_quarterly` columns are quarterly flow indicators (observed at
#' quarter-end months, `NA` elsewhere).
#'
#' @param y Numeric `T x (n_monthly + n_quarterly)` matrix allowing `NA` for
#'   missing / ragged-edge observations.
#' @param n_factors Positive integer number of latent monthly factors (default
#'   `1L`).
#' @param factor_order Positive integer factor VAR(p) lag order (default `1L`).
#' @param n_monthly Optional non-negative integer count of monthly columns
#'   (`NULL` infers `ncol(y) - n_quarterly`).
#' @param n_quarterly Non-negative integer count of quarterly columns (default
#'   `0L`).
#' @param max_iter Maximum EM iterations (default `200L`).
#' @param tol Relative log-likelihood convergence tolerance (default `1e-5`).
#' @returns An S3 object of class `"so_dfm_mq"` supporting [so_forecast()],
#'   `predict()`, `print()`, and `summary()`.
#' @export
so_dfm_mq <- function(
  y,
  n_factors = 1L,
  factor_order = 1L,
  n_monthly = NULL,
  n_quarterly = 0L,
  max_iter = 200L,
  tol = 1e-5
) {
  handle <- DfmMqHandle$fit(
    ensure_real_matrix(as.matrix(y), "y"),
    as.integer(n_factors)[1L],
    as.integer(factor_order)[1L],
    as.integer(n_quarterly)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as_opt_int(n_monthly, "n_monthly")
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- "so_dfm_mq"
  res
}

#' @export
predict.so_dfm_mq <- function(object, h = 1L, ...) {
  so_forecast(object, h = h)
}

#' @export
print.so_dfm_mq <- function(x, ...) {
  cat(sprintf(
    "StatOxide DFM-MQ (%d monthly, %d quarterly, %d factor(s), logLik = %.4f, converged = %s)\n",
    nrow(x$loadings_monthly),
    nrow(x$loadings_quarterly),
    ncol(x$smoothed_factors),
    x$log_likelihood,
    x$converged
  ))
  invisible(x)
}

#' @export
summary.so_dfm_mq <- function(object, ...) {
  print.so_dfm_mq(object)
  cat(sprintf("AIC = %.4f, BIC = %.4f, iterations = %d\n", object$aic, object$bic, object$iterations))
  invisible(object)
}

# Hidden Markov Models (HmmModel) ---------------------------------------------

#' Hidden Markov Model Estimation via StatOxide
#'
#' Fits a single- or multi-sequence multivariate Hidden Markov Model with
#' `"gaussian_diag"`, `"gaussian_full"`, `"discrete"`, or `"poisson"` emissions
#' via parallel multi-start Baum-Welch EM. Decoded hidden states are 1-based
#' (`1..n_states`); discrete emission symbols are 0-based (`0..(n_symbols - 1)`).
#'
#' @param x Numeric vector, `T x D` matrix, or list of sequences.
#' @param n_states Positive integer number of hidden Markov states (default
#'   `2L`).
#' @param emission Emission family: `"gaussian_diag"` (default),
#'   `"gaussian_full"`, `"discrete"`, or `"poisson"`.
#' @param n_symbols Optional positive integer number of discrete symbols for
#'   `emission = "discrete"` (`NULL` infers from data).
#' @param lengths Optional integer vector of sequence lengths when `x` is a
#'   single concatenated matrix.
#' @param max_iter Maximum Baum-Welch EM iterations per restart (default
#'   `200L`).
#' @param tol Convergence tolerance on MAP log-likelihood (default `1e-6`).
#' @param n_init Number of parallel multi-start initializations (default `5L`).
#' @param init_method Initialization strategy: `"kmeans"` (default),
#'   `"quantile"`, or `"random"`.
#' @param cov_reg Positive covariance eigenvalue / variance floor (default
#'   `1e-6`).
#' @param dirichlet_prior Non-negative symmetric Dirichlet pseudo-count
#'   (default `0.0` for MLE).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_hmm"` supporting `predict()`,
#'   [so_hmm_score()], [so_hmm_viterbi()], [so_hmm_posterior()],
#'   [so_hmm_sample()], `print()`, and `summary()`.
#' @export
so_hmm <- function(
  x,
  n_states = 2L,
  emission = c("gaussian_diag", "gaussian_full", "discrete", "poisson"),
  n_symbols = NULL,
  lengths = NULL,
  max_iter = 200L,
  tol = 1e-6,
  n_init = 5L,
  init_method = c("kmeans", "quantile", "random"),
  cov_reg = 1e-6,
  dirichlet_prior = 0.0,
  seed = 42L
) {
  emission <- match.arg(emission)
  init_method <- match.arg(init_method)
  x_in <- if (!is.null(lengths)) tsa_as_matrix_or_vec(x, "x") else tsa_as_hmm_input(x, "x")
  len_arg <- if (is.null(lengths)) NULL else ensure_int_vec(lengths, "lengths")
  handle <- HmmHandle$fit(
    x_in,
    as.integer(n_states)[1L],
    emission,
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.integer(n_init)[1L],
    init_method,
    as.double(cov_reg)[1L],
    as.double(dirichlet_prior)[1L],
    as.integer(seed)[1L],
    as_opt_int(n_symbols, "n_symbols"),
    len_arg
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- "so_hmm"
  res
}

#' Exact Marginal Log-Likelihood of a Fitted HMM via StatOxide
#'
#' @param object A fitted `so_hmm` model.
#' @param x Numeric vector, `T x D` matrix, or list of sequences.
#' @param lengths Optional integer vector of sequence lengths when `x` is a
#'   concatenated matrix.
#' @returns Numeric scalar exact marginal log-likelihood.
#' @export
so_hmm_score <- function(object, x, lengths = NULL) {
  if (!inherits(object, "so_hmm")) {
    stop("`object` must be a fitted `so_hmm` model.", call. = FALSE)
  }
  x_in <- if (!is.null(lengths)) tsa_as_matrix_or_vec(x, "x") else tsa_as_hmm_input(x, "x")
  len_arg <- if (is.null(lengths)) NULL else ensure_int_vec(lengths, "lengths")
  object$.handle$score(x_in, len_arg)
}

#' Viterbi Decoding for a Fitted HMM via StatOxide
#'
#' @param object A fitted `so_hmm` model.
#' @param x Numeric vector or `T x D` observation matrix.
#' @returns Integer vector of 1-based most likely hidden states (`1..n_states`).
#' @export
so_hmm_viterbi <- function(object, x) {
  if (!inherits(object, "so_hmm")) {
    stop("`object` must be a fitted `so_hmm` model.", call. = FALSE)
  }
  object$.handle$predict(tsa_as_matrix_or_vec(x, "x"))
}

#' Smoothed State Posterior Probabilities for a Fitted HMM via StatOxide
#'
#' @param object A fitted `so_hmm` model.
#' @param x Numeric vector or `T x D` observation matrix.
#' @returns Numeric `T x n_states` matrix of smoothed posterior probabilities.
#' @export
so_hmm_posterior <- function(object, x) {
  if (!inherits(object, "so_hmm")) {
    stop("`object` must be a fitted `so_hmm` model.", call. = FALSE)
  }
  object$.handle$predict_proba(tsa_as_matrix_or_vec(x, "x"))
}

#' Simulate Synthetic Observations and Hidden States from a Fitted HMM
#'
#' @param object A fitted `so_hmm` model.
#' @param n_steps Positive integer sequence length to simulate.
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns A named list with `observations` (`n_steps x D` matrix) and
#'   `states` (1-based integer vector).
#' @export
so_hmm_sample <- function(object, n_steps, seed = 42L) {
  if (!inherits(object, "so_hmm")) {
    stop("`object` must be a fitted `so_hmm` model.", call. = FALSE)
  }
  object$.handle$sample(as.integer(n_steps)[1L], as.integer(seed)[1L])
}

#' @export
predict.so_hmm <- function(object, newdata, type = c("states", "proba"), ...) {
  type <- match.arg(type)
  if (identical(type, "states")) {
    so_hmm_viterbi(object, newdata)
  } else {
    so_hmm_posterior(object, newdata)
  }
}

#' @export
print.so_hmm <- function(x, ...) {
  cat(sprintf(
    "StatOxide HMM (%d states, emission = '%s', n = %d, logLik = %.4f, converged = %s)\n",
    x$n_states,
    x$emission,
    x$nobs,
    x$log_likelihood,
    x$converged
  ))
  invisible(x)
}

#' @export
summary.so_hmm <- function(object, ...) {
  print.so_hmm(object)
  cat(sprintf("AIC = %.4f, BIC = %.4f, iterations = %d\n", object$aic, object$bic, object$n_iter))
  cat("\nInitial state probabilities:\n")
  print(object$start_prob, ...)
  cat("\nTransition matrix:\n")
  print(object$trans_mat, ...)
  invisible(object)
}

# Hawkes Self-Exciting Point Processes (HawkesProcess) ------------------------

#' Univariate & Multivariate Exponential Hawkes Process via StatOxide
#'
#' Estimates a univariate or `D`-variate exponential / sum-of-exponentials
#' Hawkes self-exciting point process via box-constrained L-BFGS-B with exact
#' recursive log-likelihood and analytic gradient. Event dimension indices
#' `dims` use 1-based R indexing (`1..n_dims`).
#'
#' @param times Strictly increasing non-negative numeric vector of event
#'   timestamps.
#' @param dims Optional integer vector of 1-based event dimensions (`1..n_dims`);
#'   omit for univariate (`D = 1`) processes.
#' @param n_dims Optional positive integer total event dimensions (`NULL` infers
#'   from `dims` or defaults to `1L`).
#' @param t_end Optional positive observation horizon `T >= max(times)`.
#' @param decay Decay kernel mode: `"estimated"` (default) or `"fixed"`.
#' @param n_exp Positive integer number of exponential kernel components when
#'   `decay = "estimated"` (default `1L`).
#' @param fixed_beta Optional positive numeric vector of fixed decay rates when
#'   `decay = "fixed"`.
#' @param max_iter Maximum L-BFGS-B iterations per restart (default `500L`).
#' @param tol Projected-gradient KKT convergence tolerance (default `1e-8`).
#' @param n_restarts Positive integer number of multi-start initializations
#'   (default `3L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_hawkes"` supporting
#'   [so_hawkes_intensity()], [so_hawkes_gof()], [so_hawkes_compensator()],
#'   [so_hawkes_loglik()], [so_hawkes_simulate()], `print()`, and `summary()`.
#' @export
so_hawkes <- function(
  times,
  dims = NULL,
  n_dims = NULL,
  t_end = NULL,
  decay = c("estimated", "fixed"),
  n_exp = 1L,
  fixed_beta = NULL,
  max_iter = 500L,
  tol = 1e-8,
  n_restarts = 3L,
  seed = 42L
) {
  decay <- match.arg(decay)
  dims_arg <- if (is.null(dims)) NULL else ensure_int_vec(dims, "dims")
  fb_arg <- if (is.null(fixed_beta)) NULL else ensure_real_vec(as.numeric(fixed_beta), "fixed_beta")
  handle <- HawkesHandle$fit(
    ensure_real_vec(as.numeric(times), "times"),
    decay,
    as.integer(n_exp)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.integer(n_restarts)[1L],
    as.integer(seed)[1L],
    dims_arg,
    as_opt_int(n_dims, "n_dims"),
    tsa_as_opt_double(t_end, "t_end"),
    fb_arg
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- "so_hawkes"
  res
}

#' Conditional Intensity Evaluation for a Fitted Hawkes Process
#'
#' @param object A fitted `so_hawkes` model.
#' @param query_times Numeric vector of query timestamps `>= 0`.
#' @param history_times Strictly increasing numeric vector of observed event
#'   timestamps.
#' @param history_dims Optional 1-based integer vector of event dimensions.
#' @returns Numeric `length(query_times) x n_dims` matrix of conditional
#'   intensities.
#' @export
so_hawkes_intensity <- function(object, query_times, history_times, history_dims = NULL) {
  if (!inherits(object, "so_hawkes")) {
    stop("`object` must be a fitted `so_hawkes` model.", call. = FALSE)
  }
  hd <- if (is.null(history_dims)) NULL else ensure_int_vec(history_dims, "history_dims")
  object$.handle$intensity_at(
    ensure_real_vec(as.numeric(query_times), "query_times"),
    ensure_real_vec(as.numeric(history_times), "history_times"),
    hd
  )
}

#' Ogata (1988) Time-Rescaling Goodness-of-Fit Diagnostics for Hawkes Processes
#'
#' @param object A fitted `so_hawkes` model.
#' @param times Strictly increasing numeric vector of event timestamps.
#' @param dims Optional 1-based integer vector of event dimensions.
#' @returns A named list with `pooled` (`so_htest`), `per_dim` (list of
#'   `so_htest` objects), and `rescaled_interarrivals` (list of numeric vectors).
#' @export
so_hawkes_gof <- function(object, times, dims = NULL) {
  if (!inherits(object, "so_hawkes")) {
    stop("`object` must be a fitted `so_hawkes` model.", call. = FALSE)
  }
  d_arg <- if (is.null(dims)) NULL else ensure_int_vec(dims, "dims")
  raw <- object$.handle$ks_goodness_of_fit(
    ensure_real_vec(as.numeric(times), "times"),
    d_arg
  )
  raw$pooled <- new_so_htest(raw$pooled, extra_class = "so_hawkes_ks")
  raw$per_dim <- lapply(raw$per_dim, function(ht) new_so_htest(ht, extra_class = "so_hawkes_ks"))
  raw
}

#' Exact Compensator Inter-Arrival Increments for a Fitted Hawkes Process
#'
#' @param object A fitted `so_hawkes` model.
#' @param times Strictly increasing numeric vector of event timestamps.
#' @param dims Optional 1-based integer vector of event dimensions.
#' @returns A list of length `n_dims` containing rescaled inter-arrival vectors.
#' @export
so_hawkes_compensator <- function(object, times, dims = NULL) {
  if (!inherits(object, "so_hawkes")) {
    stop("`object` must be a fitted `so_hawkes` model.", call. = FALSE)
  }
  d_arg <- if (is.null(dims)) NULL else ensure_int_vec(dims, "dims")
  object$.handle$compensator(ensure_real_vec(as.numeric(times), "times"), d_arg)
}

#' Evaluate Log-Likelihood on New Events for a Fitted Hawkes Process
#'
#' @param object A fitted `so_hawkes` model.
#' @param times Strictly increasing numeric vector of event timestamps.
#' @param dims Optional 1-based integer vector of event dimensions.
#' @param t_end Optional positive horizon `T >= max(times)`.
#' @returns Numeric scalar log-likelihood.
#' @export
so_hawkes_loglik <- function(object, times, dims = NULL, t_end = NULL) {
  if (!inherits(object, "so_hawkes")) {
    stop("`object` must be a fitted `so_hawkes` model.", call. = FALSE)
  }
  d_arg <- if (is.null(dims)) NULL else ensure_int_vec(dims, "dims")
  object$.handle$log_likelihood_at(
    ensure_real_vec(as.numeric(times), "times"),
    d_arg,
    tsa_as_opt_double(t_end, "t_end")
  )
}

#' Simulate an Exponential Hawkes Process via Ogata Thinning
#'
#' Simulates either from a fitted `so_hawkes` object (pass it as the first
#' argument `baseline`) or directly from explicit `(baseline, alpha, beta)`
#' parameters. Returned `dims` use 1-based R indexing (`1..n_dims`).
#'
#' @param baseline Either a fitted `so_hawkes` object or a positive numeric
#'   vector of baseline intensities `mu` (length `D`).
#' @param alpha Excitation parameter(s): scalar (for `D=1, M=1`), `D x D`
#'   matrix (`M=1`), 3D `M x D x D` array, or list of `M` `D x D` matrices
#'   (ignored when `baseline` is an `so_hawkes` object).
#' @param beta Positive numeric vector of `M` decay rates (ignored when
#'   `baseline` is an `so_hawkes` object).
#' @param t_end Positive simulation horizon `T` (default `10.0`).
#' @param max_events Positive integer cap on simulated event count (default
#'   `100000L`).
#' @param seed Non-negative integer deterministic RNG seed (default `42L`).
#' @returns A named list with `times`, `dims` (1-based), `t_end`, and
#'   `truncated`.
#' @export
so_hawkes_simulate <- function(
  baseline,
  alpha = NULL,
  beta = NULL,
  t_end = 10.0,
  max_events = 100000L,
  seed = 42L
) {
  if (inherits(baseline, "so_hawkes")) {
    return(baseline$.handle$simulate(
      as.double(t_end)[1L],
      as.integer(max_events)[1L],
      as.integer(seed)[1L]
    ))
  }
  if (is.null(alpha) || is.null(beta)) {
    stop("`alpha` and `beta` are required when `baseline` is numeric.", call. = FALSE)
  }
  rs_tsa_hawkes_simulate(
    ensure_real_vec(as.numeric(baseline), "baseline"),
    tsa_as_hawkes_alpha(alpha, "alpha"),
    ensure_real_vec(as.numeric(beta), "beta"),
    as.double(t_end)[1L],
    as.integer(max_events)[1L],
    as.integer(seed)[1L]
  )
}

#' Exact Recursive Hawkes Log-Likelihood and Analytic Gradient via StatOxide
#'
#' @param times Strictly increasing numeric vector of event timestamps.
#' @param t_end Positive observation horizon `T >= max(times)`.
#' @param baseline Positive numeric baseline intensity vector (length `D`).
#' @param alpha Excitation scalar, `D x D` matrix, `M x D x D` array, or list
#'   of `M` matrices.
#' @param beta Positive numeric vector of `M` decay rates.
#' @param dims Optional 1-based integer vector of event dimensions.
#' @returns A named list with `log_likelihood`, `grad_baseline`, `grad_alpha`,
#'   and `grad_beta`.
#' @export
so_hawkes_loglik_grad <- function(times, t_end, baseline, alpha, beta, dims = NULL) {
  d_arg <- if (is.null(dims)) NULL else ensure_int_vec(dims, "dims")
  rs_tsa_hawkes_loglik_grad(
    ensure_real_vec(as.numeric(times), "times"),
    as.double(t_end)[1L],
    ensure_real_vec(as.numeric(baseline), "baseline"),
    tsa_as_hawkes_alpha(alpha, "alpha"),
    ensure_real_vec(as.numeric(beta), "beta"),
    d_arg
  )
}

#' @export
print.so_hawkes <- function(x, ...) {
  cat(sprintf(
    "StatOxide Hawkes Process (dims = %d, n_exp = %d, events = %d, branching_ratio = %.4f, stable = %s, logLik = %.4f)\n",
    x$n_dims,
    x$n_exp,
    x$n_events,
    x$branching_ratio,
    x$is_stable,
    x$log_likelihood
  ))
  invisible(x)
}

#' @export
summary.so_hawkes <- function(object, ...) {
  print.so_hawkes(object)
  cat(sprintf(
    "AIC = %.4f, BIC = %.4f, converged = %s (iterations = %d, grad_norm = %.3e)\n",
    object$aic,
    object$bic,
    object$converged,
    object$iterations,
    object$grad_norm
  ))
  cat("\nBaseline intensities:\n")
  print(object$baseline, ...)
  cat("\nDecay rates (beta):\n")
  print(object$beta, ...)
  invisible(object)
}

# Intermittent Demand, AutoCes, TBATS, Seasonal Naive & Batch ForecastRunner --

#' Seasonal Naive Forecasting Baseline via StatOxide
#'
#' Produces `h`-step-ahead seasonal naive forecasts
#' `y_{T+h|T} = y_{T + ((h-1) mod period) - period}` with exact seasonal
#' random-walk prediction intervals.
#'
#' @param y Numeric univariate time series vector (length `> period`).
#' @param period Positive integer seasonal period (default `1L`).
#' @param h Positive integer forecast horizon (default `1L`).
#' @param level Prediction interval coverage level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_forecast"`.
#' @export
so_seasonal_naive_forecast <- function(y, period = 1L, h = 1L, level = 0.95) {
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_seasonal_naive_forecast(
    ensure_real_vec(as.numeric(y), "y"),
    as.integer(period)[1L],
    as.integer(h)[1L],
    alpha
  )
  class(res) <- "so_forecast"
  res
}

#' Classical Croston (1972) Intermittent Demand Forecaster via StatOxide
#'
#' @param y Non-negative numeric intermittent demand vector.
#' @param alpha Optional smoothing parameter in `(0, 1)` (`NULL` defaults to
#'   `0.1`).
#' @returns An S3 object of class `c("so_croston_classic", "so_intermittent")`
#'   supporting [so_forecast()], `predict()`, `print()`, and `summary()`.
#' @export
so_croston_classic <- function(y, alpha = NULL) {
  handle <- IntermittentHandle$fit_croston_classic(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_opt_double(alpha, "alpha")
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- c("so_croston_classic", "so_intermittent")
  res
}

#' Syntetos-Boylan Approximation (SBA) Intermittent Demand Forecaster
#'
#' @param y Non-negative numeric intermittent demand vector.
#' @param alpha Optional smoothing parameter in `(0, 1)` (`NULL` defaults to
#'   `0.1`).
#' @returns An S3 object of class `c("so_croston_sba", "so_intermittent")`
#'   supporting [so_forecast()], `predict()`, `print()`, and `summary()`.
#' @export
so_croston_sba <- function(y, alpha = NULL) {
  handle <- IntermittentHandle$fit_croston_sba(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_opt_double(alpha, "alpha")
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- c("so_croston_sba", "so_intermittent")
  res
}

#' Teunter-Syntetos-Babai (TSB) Intermittent Demand Forecaster via StatOxide
#'
#' @param y Non-negative numeric intermittent demand vector.
#' @param alpha_d Optional demand-size smoothing parameter in `(0, 1)` (`NULL`
#'   defaults to `0.1`).
#' @param alpha_p Optional demand-probability smoothing parameter in `(0, 1)`
#'   (`NULL` defaults to `0.1`).
#' @returns An S3 object of class `c("so_tsb", "so_intermittent")` supporting
#'   [so_forecast()], `predict()`, `print()`, and `summary()`.
#' @export
so_tsb <- function(y, alpha_d = NULL, alpha_p = NULL) {
  handle <- IntermittentHandle$fit_tsb(
    ensure_real_vec(as.numeric(y), "y"),
    tsa_as_opt_double(alpha_d, "alpha_d"),
    tsa_as_opt_double(alpha_p, "alpha_p")
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- c("so_tsb", "so_intermittent")
  res
}

#' ADIDA Intermittent Demand Forecaster via StatOxide
#'
#' @param y Non-negative numeric intermittent demand vector.
#' @returns An S3 object of class `c("so_adida", "so_intermittent")` supporting
#'   [so_forecast()], `predict()`, `print()`, and `summary()`.
#' @export
so_adida <- function(y) {
  handle <- IntermittentHandle$fit_adida(ensure_real_vec(as.numeric(y), "y"))
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- c("so_adida", "so_intermittent")
  res
}

#' IMAPA Intermittent Demand Forecaster via StatOxide
#'
#' @param y Non-negative numeric intermittent demand vector.
#' @returns An S3 object of class `c("so_imapa", "so_intermittent")` supporting
#'   [so_forecast()], `predict()`, `print()`, and `summary()`.
#' @export
so_imapa <- function(y) {
  handle <- IntermittentHandle$fit_imapa(ensure_real_vec(as.numeric(y), "y"))
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- c("so_imapa", "so_intermittent")
  res
}

#' @export
predict.so_intermittent <- function(object, h = 1L, level = 0.95, ...) {
  so_forecast(object, h = h, level = level)
}

#' @export
print.so_intermittent <- function(x, ...) {
  cat(sprintf(
    "StatOxide %s (n = %d, nonzero = %d, point_forecast = %.4f, sigma = %.4f)\n",
    x$model_name,
    x$nobs,
    x$n_nonzero,
    x$point_forecast,
    x$sigma
  ))
  invisible(x)
}

#' @export
summary.so_intermittent <- function(object, ...) {
  print.so_intermittent(object)
  cat(sprintf(
    "alpha_demand = %.4f, alpha_interval = %s, aggregation_level = %s\n",
    object$alpha_demand,
    if (is.null(object$alpha_interval)) "NULL" else sprintf("%.4f", object$alpha_interval),
    if (is.null(object$aggregation_level)) "NULL" else as.character(object$aggregation_level)
  ))
  invisible(object)
}

#' Automatic Complex Exponential Smoothing (AutoCES) via StatOxide
#'
#' Fits Svetunkov, Kourentzes & Ord (2022) Complex Exponential Smoothing with
#' automatic AICc seasonality selection (`"none"`, `"simple"`, `"partial"`,
#' `"full"`).
#'
#' @param y Numeric univariate time series vector.
#' @param period Positive integer seasonal period (`1L` restricts to
#'   non-seasonal, default `1L`).
#' @param seasonality Optional fixed seasonality: `"none"`, `"simple"`,
#'   `"partial"`, or `"full"` (`NULL` selects automatically by AICc).
#' @param max_iter Maximum optimizer iterations per candidate (default `200L`).
#' @returns An S3 object of class `"so_auto_ces"` supporting [so_forecast()],
#'   `predict()`, `print()`, and `summary()`.
#' @export
so_auto_ces <- function(y, period = 1L, seasonality = NULL, max_iter = 200L) {
  seas <- if (is.null(seasonality)) {
    NULL
  } else {
    match.arg(seasonality, c("none", "simple", "partial", "full"))
  }
  handle <- AutoCesHandle$fit(
    ensure_real_vec(as.numeric(y), "y"),
    as.integer(period)[1L],
    as.integer(max_iter)[1L],
    seas
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- "so_auto_ces"
  res
}

#' @export
predict.so_auto_ces <- function(object, h = 1L, level = 0.95, ...) {
  so_forecast(object, h = h, level = level)
}

#' @export
print.so_auto_ces <- function(x, ...) {
  cat(sprintf(
    "StatOxide AutoCES (seasonality = '%s', period = %d, n = %d, AICc = %.4f)\n",
    x$seasonality,
    x$period,
    x$nobs,
    x$aicc
  ))
  invisible(x)
}

#' @export
summary.so_auto_ces <- function(object, ...) {
  print.so_auto_ces(object)
  cat(sprintf(
    "alpha_0 = %.4f, alpha_1 = %.4f, sigma2 = %.6f, logLik = %.4f, AIC = %.4f, BIC = %.4f\n",
    object$alpha_0,
    object$alpha_1,
    object$sigma2,
    object$log_likelihood,
    object$aic,
    object$bic
  ))
  invisible(object)
}

#' TBATS Multi-Seasonal Box-Cox Trigonometric State-Space Model via StatOxide
#'
#' Fits De Livera, Hyndman & Snyder (2011) TBATS with Box-Cox transformation,
#' multi-seasonal Fourier harmonics, optional damped trend, and ARMA error
#' modeling.
#'
#' @param y Numeric univariate time series vector.
#' @param seasonal_periods Optional integer vector of seasonal periods (each
#'   `>= 2L`; `NULL` disables seasonality).
#' @param use_box_cox Optional logical (`NULL` compares Box-Cox off vs on when
#'   `min(y) > 0`).
#' @param use_trend Optional logical (`NULL` compares trend off vs on).
#' @param use_damped_trend Optional logical (`NULL` compares undamped vs damped
#'   when trend is active).
#' @param use_arma_errors Logical; model innovations with ARMA? Default `TRUE`.
#' @param bias_adjust Logical; apply second-order Box-Cox bias adjustment to
#'   point forecasts? Default `TRUE`.
#' @param max_harmonics Positive integer cap on Fourier harmonics per seasonal
#'   period (default `12L`).
#' @param max_iter Maximum optimizer iterations per candidate (default `150L`).
#' @returns An S3 object of class `"so_tbats"` supporting [so_forecast()],
#'   `predict()`, `print()`, and `summary()`.
#' @export
so_tbats <- function(
  y,
  seasonal_periods = NULL,
  use_box_cox = NULL,
  use_trend = NULL,
  use_damped_trend = NULL,
  use_arma_errors = TRUE,
  bias_adjust = TRUE,
  max_harmonics = 12L,
  max_iter = 150L
) {
  sp_arg <- if (is.null(seasonal_periods)) NULL else ensure_int_vec(seasonal_periods, "seasonal_periods")
  handle <- TbatsHandle$fit(
    ensure_real_vec(as.numeric(y), "y"),
    isTRUE(use_arma_errors),
    isTRUE(bias_adjust),
    as.integer(max_harmonics)[1L],
    as.integer(max_iter)[1L],
    sp_arg,
    as_opt_bool(use_box_cox, "use_box_cox"),
    as_opt_bool(use_trend, "use_trend"),
    as_opt_bool(use_damped_trend, "use_damped_trend")
  )
  res <- handle$to_list()
  res$.handle <- handle
  res$call <- match.call()
  class(res) <- "so_tbats"
  res
}

#' @export
predict.so_tbats <- function(object, h = 1L, level = 0.95, ...) {
  so_forecast(object, h = h, level = level)
}

#' @export
print.so_tbats <- function(x, ...) {
  per_str <- if (length(x$seasonal_periods) == 0L) "none" else paste(x$seasonal_periods, collapse = ",")
  cat(sprintf(
    "StatOxide TBATS (periods = [%s], trend = %s, damped = %s, n = %d, AIC = %.4f)\n",
    per_str,
    x$use_trend,
    x$use_damped_trend,
    x$nobs,
    x$aic
  ))
  invisible(x)
}

#' @export
summary.so_tbats <- function(object, ...) {
  print.so_tbats(object)
  bc_str <- if (is.null(object$box_cox_lambda)) "none" else sprintf("%.4f", object$box_cox_lambda)
  cat(sprintf(
    "Box-Cox lambda = %s, alpha = %.4f, AR(%d), MA(%d), logLik = %.4f, AICc = %.4f, BIC = %.4f\n",
    bc_str,
    object$alpha,
    length(object$ar_coefs),
    length(object$ma_coefs),
    object$log_likelihood,
    object$aicc,
    object$bic
  ))
  invisible(object)
}

#' Parallel Batch Panel Forecaster (ForecastRunner) via StatOxide
#'
#' Fits and forecasts a panel of independent time series across one or more
#' StatOxide forecasting models (`"auto_arima"`, `"ets"`, `"theta"`,
#' `"croston_classic"`, `"croston_sba"`, `"tsb"`, `"adida"`, `"imapa"`,
#' `"auto_ces"`, `"tbats"`, `"seasonal_naive"`) in parallel via Rayon while
#' preserving deterministic input series order.
#'
#' @param series Either a long `data.frame` with columns `unique_id`, `y` (and
#'   optional `ds`), a list of `list(unique_id = ..., y = ...[, ds = ...])`
#'   entries, or a named list of numeric vectors.
#' @param models Character vector of model names or a list combining model names
#'   and named configuration lists (each containing `model = "..."` plus
#'   model-specific options).
#' @param h Positive integer forecast horizon (default `1L`).
#' @param level Prediction interval coverage level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_forecast_panel"` containing `horizon`,
#'   `alpha`, `level`, and `series` (a named list of per-series forecasts where
#'   each model entry is an `"so_forecast"` object).
#' @export
so_forecast_runner <- function(series, models, h = 1L, level = 0.95) {
  alpha <- tsa_level_to_alpha(level, "level")
  res <- rs_tsa_forecast_runner(
    tsa_as_panel_series(series),
    tsa_as_batch_models(models),
    as.integer(h)[1L],
    alpha
  )
  for (i in seq_along(res$series)) {
    for (j in seq_along(res$series[[i]]$forecasts)) {
      class(res$series[[i]]$forecasts[[j]]) <- "so_forecast"
    }
  }
  class(res) <- "so_forecast_panel"
  res
}

#' @export
print.so_forecast_panel <- function(x, ...) {
  n_s <- length(x$series)
  models <- if (n_s > 0L) paste(x$series[[1L]]$model_names, collapse = ", ") else "none"
  cat(sprintf(
    "StatOxide ForecastRunner (%d series, h = %d, level = %.0f%%, models = [%s])\n",
    n_s,
    x$horizon,
    100 * x$level,
    models
  ))
  invisible(x)
}
