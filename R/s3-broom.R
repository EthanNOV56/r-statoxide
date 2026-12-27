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
  if (inherits(x, "so_iv")) {
    return(data.frame(
      r.squared = diag$r_squared,
      sigma = diag$sigma,
      rss = diag$rss,
      estimator = diag$estimator,
      cragg.donald.f = diag$cragg_donald_f,
      kleibergen.paap.rk.f = diag$kleibergen_paap_rk_f,
      df.residual = diag$df_resid,
      absorbed.dof = diag$absorbed_dof,
      nobs = diag$nobs,
      weight.kind = diag$weight_kind,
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
  if (inherits(x, "so_cox")) {
    return(data.frame(
      nobs = diag$nobs,
      nevent = diag$n_events,
      logLik = diag$log_likelihood,
      concordance = diag$concordance,
      statistic.log = diag$lr_stat,
      p.value.log = diag$lr_p_value,
      statistic.wald = diag$wald_stat,
      statistic.sc = diag$score_stat,
      converged = diag$converged,
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_aft")) {
    return(data.frame(
      family = diag$family,
      scale = diag$scale,
      logLik = diag$log_likelihood,
      AIC = diag$aic,
      BIC = diag$bic,
      nobs = diag$nobs,
      nevent = diag$n_events,
      converged = diag$converged,
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_fine_gray")) {
    return(data.frame(
      nobs = diag$nobs,
      n.target = diag$n_target_events,
      n.competing = diag$n_competing_events,
      logLik = diag$log_likelihood,
      statistic.log = diag$lr_stat,
      converged = diag$converged,
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_causal")) {
    return(data.frame(
      method = diag$method,
      nobs = diag$nobs,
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

tidy.so_survival <- function(x, ...) {
  summary.so_survival(x, ...)
}

tidy.so_multivar <- function(x, ...) {
  if (inherits(x, "so_pca")) {
    return(summary.so_multivar(x))
  }
  if (inherits(x, "so_manova")) {
    return(summary.so_multivar(x))
  }
  if (inherits(x, "so_hotelling")) {
    return(data.frame(
      t2.stat = x$t2_stat,
      f.stat = x$f_stat,
      df1 = x$df1,
      df2 = x$df2,
      p.value = x$p_value,
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_cca")) {
    return(data.frame(
      dimension = seq_along(x$cor),
      correlation = x$cor,
      wilks.lambda = x$wilks_lambda[seq_along(x$cor)],
      f.stat = x$wilks_f[seq_along(x$cor)],
      p.value = x$wilks_p[seq_along(x$cor)],
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(x, "so_sem")) {
    return(x$params)
  }
  if (inherits(x, "so_gmm")) {
    return(data.frame(
      component = seq_len(x$n_components),
      weight = x$weights,
      stringsAsFactors = FALSE
    ))
  }
  data.frame(kind = x$kind, stringsAsFactors = FALSE)
}

tidy.so_bayes_idata <- function(x, hdi_prob = 0.94, ...) {
  df <- so_bayes_summary(x, hdi_prob = hdi_prob)
  names(df)[names(df) == "param"] <- "term"
  names(df)[names(df) == "mean"] <- "estimate"
  names(df)[names(df) == "sd"] <- "std.error"
  names(df)[names(df) == "hdi_low"] <- "conf.low"
  names(df)[names(df) == "hdi_high"] <- "conf.high"
  df
}

#' Tidy a StatOxide Model, Survival Curve, Multivariate Fit, or Bayesian Posterior
#'
#' Broom-compatible result table helper that works even when `{broom}` is not
#' installed. When `{broom}` is installed, `broom::tidy()` automatically
#' dispatches to this implementation via lazy S3 registration.
#'
#' @param x A StatOxide model (`so_fit`, `so_htest`, `so_survival`,
#'   `so_multivar`, `so_bayes_idata`, `so_post_result`, or `so_hypothesis_result`).
#' @param conf.int Logical; include confidence interval columns (`conf.low`,
#'   `conf.high`) for `so_fit` models? Defaults to `FALSE`.
#' @param conf.level Confidence level for intervals (default `0.95`).
#' @param ... Additional arguments (e.g., `vcov`, `cluster`, `lags`, `hdi_prob`).
#' @returns A `data.frame` with broom-standard columns.
#' @export
so_tidy <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  if (inherits(x, "so_fit")) {
    return(tidy.so_fit(x, conf.int = conf.int, conf.level = conf.level, ...))
  }
  if (inherits(x, "so_htest")) {
    return(tidy.so_htest(x, ...))
  }
  if (inherits(x, "so_survival")) {
    return(tidy.so_survival(x, ...))
  }
  if (inherits(x, "so_multivar")) {
    return(tidy.so_multivar(x, ...))
  }
  if (inherits(x, "so_bayes_idata")) {
    return(tidy.so_bayes_idata(x, ...))
  }
  if (inherits(x, "so_post_result")) {
    return(tidy.so_post_result(
      x,
      conf.int = if (missing(conf.int)) TRUE else conf.int,
      conf.level = if (missing(conf.level)) NULL else conf.level,
      ...
    ))
  }
  if (inherits(x, "so_hypothesis_result")) {
    return(tidy.so_hypothesis_result(
      x,
      conf.int = if (missing(conf.int)) TRUE else conf.int,
      conf.level = if (missing(conf.level)) NULL else conf.level,
      ...
    ))
  }
  stop(
    "`x` must inherit from `so_fit`, `so_htest`, `so_survival`, `so_multivar`, `so_bayes_idata`, `so_post_result`, or `so_hypothesis_result`.",
    call. = FALSE
  )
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
