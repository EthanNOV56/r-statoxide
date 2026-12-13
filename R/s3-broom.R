# Broom-compatible tidy/glance implementations registered lazily in `.onLoad()`
# plus standalone `so_tidy()` / `so_glance()` helpers usable without `{broom}`.

tidy.so_fit <- function(
  x,
  conf.int = FALSE,
  conf.level = 0.95,
  vcov = NULL,
  cluster = NULL,
  lags = NULL,
  ...
) {
  if (inherits(x, "so_penalized")) {
    b <- coef(x)
    return(data.frame(
      term = names(b),
      estimate = unname(as.numeric(b)),
      stringsAsFactors = FALSE
    ))
  }

  ct <- if (inherits(x, "so_ols")) {
    x$.handle$coef_table(conf.level, vcov, as_opt_int(lags, "lags"), cluster)
  } else {
    x$.handle$coef_table(conf.level)
  }

  df <- data.frame(
    term = ct$term,
    estimate = ct$estimate,
    std.error = ct$std_error,
    statistic = ct$statistic,
    p.value = ct$p_value,
    stringsAsFactors = FALSE
  )
  if (isTRUE(conf.int)) {
    df$conf.low <- ct$conf_low
    df$conf.high <- ct$conf_high
  }
  df
}

glance.so_fit <- function(x, ...) {
  diag <- x$.handle$diagnostics()
  if (inherits(x, "so_ols")) {
    return(data.frame(
      r.squared = diag$r_squared,
      adj.r.squared = diag$adj_r_squared,
      sigma = diag$sigma,
      statistic = diag$f_statistic,
      p.value = diag$f_p_value,
      df = diag$df_model,
      logLik = diag$log_likelihood,
      AIC = diag$aic,
      BIC = diag$bic,
      df.residual = diag$df_resid,
      nobs = diag$nobs,
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_glm")) {
    return(data.frame(
      null.deviance = diag$null_deviance,
      deviance = diag$deviance,
      logLik = diag$log_likelihood,
      AIC = diag$aic,
      BIC = diag$bic,
      df.residual = diag$df_resid,
      nobs = diag$nobs,
      converged = diag$converged,
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_feols")) {
    return(data.frame(
      within.r.squared = diag$within_r2,
      adj.within.r.squared = diag$adj_within_r2,
      overall.r.squared = diag$overall_r2,
      sigma = diag$sigma,
      statistic = diag$f_statistic,
      p.value = diag$f_p_value,
      df.residual = diag$df_resid,
      absorbed.dof = diag$absorbed_dof,
      nobs = diag$nobs,
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_arima")) {
    return(data.frame(
      sigma = sqrt(diag$sigma2),
      logLik = diag$log_likelihood,
      AIC = diag$aic,
      BIC = diag$bic,
      nobs = diag$nobs,
      converged = diag$converged,
      stringsAsFactors = FALSE
    ))
  }
  data.frame(
    lambda = diag$lambda,
    alpha = diag$alpha,
    effective.df = diag$effective_df,
    nobs = diag$nobs,
    converged = diag$converged,
    stringsAsFactors = FALSE
  )
}

tidy.so_htest <- function(x, ...) {
  data.frame(
    estimate = if (is.null(x$estimate)) NA_real_ else x$estimate,
    statistic = x$statistic,
    p.value = x$p.value,
    parameter = if (is.null(x$parameter)) NA_real_ else x$parameter,
    conf.low = if (is.null(x$conf.int)) NA_real_ else x$conf.int[1L],
    conf.high = if (is.null(x$conf.int)) NA_real_ else x$conf.int[2L],
    method = x$method,
    alternative = if (is.null(x$alternative)) NA_character_ else x$alternative,
    stringsAsFactors = FALSE
  )
}

glance.so_htest <- function(x, ...) {
  tidy.so_htest(x, ...)
}

#' Tidy a StatOxide Model or Hypothesis Test
#'
#' Broom-compatible coefficient/result table helper that works even when
#' `{broom}` is not installed. When `{broom}` is installed, `broom::tidy()`
#' automatically dispatches to this implementation via lazy S3 registration.
#'
#' @param x A StatOxide model (`so_fit`) or hypothesis test (`so_htest`).
#' @param conf.int Logical; include confidence interval columns (`conf.low`,
#'   `conf.high`)? Defaults to `FALSE`.
#' @param conf.level Confidence level for intervals (default `0.95`).
#' @param ... Additional arguments (e.g., `vcov`, `cluster`, `lags` for
#'   `so_ols`).
#' @returns A `data.frame` with broom-standard columns (`term`, `estimate`,
#'   `std.error`, `statistic`, `p.value`, and optionally `conf.low`,
#'   `conf.high`).
#' @export
so_tidy <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  if (inherits(x, "so_fit")) {
    return(tidy.so_fit(x, conf.int = conf.int, conf.level = conf.level, ...))
  }
  if (inherits(x, "so_htest")) {
    return(tidy.so_htest(x, ...))
  }
  stop("`x` must inherit from `so_fit` or `so_htest`.", call. = FALSE)
}

#' Glance One-Row Summary of a StatOxide Model or Hypothesis Test
#'
#' Broom-compatible model-level summary helper that works even when `{broom}` is
#' not installed. When `{broom}` is installed, `broom::glance()` automatically
#' dispatches to this implementation via lazy S3 registration.
#'
#' @param x A StatOxide model (`so_fit`) or hypothesis test (`so_htest`).
#' @param ... Reserved for future extensions.
#' @returns A 1-row `data.frame` of model-level fit diagnostics.
#' @export
so_glance <- function(x, ...) {
  if (inherits(x, "so_fit")) {
    return(glance.so_fit(x, ...))
  }
  if (inherits(x, "so_htest")) {
    return(glance.so_htest(x, ...))
  }
  stop("`x` must inherit from `so_fit` or `so_htest`.", call. = FALSE)
}
