# Base S3 methods for `so_fit`, `so_summary`, and `so_htest`.

#' @importFrom stats coef confint fitted logLik nobs predict residuals vcov
NULL

#' @export
print.so_fit <- function(x, ...) {
  if (inherits(x, "so_penalized")) {
    diag <- x$.handle$diagnostics()
    cat(sprintf(
      "StatOxide %s fit (n = %d, lambda = %g, alpha = %g, df = %.2f)\n",
      toupper(diag$model_kind),
      diag$nobs,
      diag$lambda,
      diag$alpha,
      diag$effective_df
    ))
    print(coef(x), ...)
    return(invisible(x))
  }
  cat(x$.handle$summary_text(), "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_fit <- function(
  object,
  vcov = NULL,
  cluster = NULL,
  lags = NULL,
  level = 0.95,
  small_sample_correction = NULL,
  ...
) {
  if (inherits(object, "so_ols")) {
    ssc <- as_opt_bool(small_sample_correction, "small_sample_correction")
    ct <- object$.handle$coef_table(level, vcov, as_opt_int(lags, "lags"), cluster, ssc)
    txt <- object$.handle$summary_text(vcov, as_opt_int(lags, "lags"), cluster, ssc)
    diag <- object$.handle$diagnostics()
    stat_col <- "t value"
    p_col <- "Pr(>|t|)"
  } else if (inherits(object, "so_glm")) {
    ct <- object$.handle$coef_table(level)
    txt <- object$.handle$summary_text()
    diag <- object$.handle$diagnostics()
    stat_col <- "z value"
    p_col <- "Pr(>|z|)"
  } else if (inherits(object, "so_feols")) {
    ct <- object$.handle$coef_table(level)
    txt <- object$.handle$summary_text()
    diag <- object$.handle$diagnostics()
    stat_col <- "t value"
    p_col <- "Pr(>|t|)"
  } else if (inherits(object, "so_iv")) {
    ct <- object$.handle$coef_table(level)
    txt <- object$.handle$summary_text()
    diag <- object$.handle$diagnostics()
    stat_col <- if (isTRUE(diag$small_sample)) "t value" else "z value"
    p_col <- if (isTRUE(diag$small_sample)) "Pr(>|t|)" else "Pr(>|z|)"
  } else if (inherits(object, "so_arima")) {
    ct <- object$.handle$coef_table(level)
    txt <- object$.handle$summary_text()
    diag <- object$.handle$diagnostics()
    stat_col <- "z value"
    p_col <- "Pr(>|z|)"
  } else if (inherits(object, c("so_causal", "so_cox", "so_aft", "so_fine_gray"))) {
    ct <- object$.handle$coef_table(level)
    txt <- object$.handle$summary_text()
    diag <- object$.handle$diagnostics()
    stat_col <- "z value"
    p_col <- "Pr(>|z|)"
  } else if (inherits(object, "so_penalized")) {
    b <- object$.handle$coef()
    diag <- object$.handle$diagnostics()
    out <- list(
      call = object$call,
      coefficients = cbind(Estimate = b),
      diagnostics = diag,
      text = paste0(
        sprintf(
          "StatOxide %s fit (n = %d, lambda = %g, alpha = %g, df = %.2f)",
          toupper(diag$model_kind),
          diag$nobs,
          diag$lambda,
          diag$alpha,
          diag$effective_df
        )
      )
    )
    class(out) <- "so_summary"
    return(out)
  } else {
    stop("Unsupported `so_fit` subclass in summary().", call. = FALSE)
  }

  coef_mat <- cbind(ct$estimate, ct$std_error, ct$statistic, ct$p_value)
  rownames(coef_mat) <- ct$term
  colnames(coef_mat) <- c("Estimate", "Std. Error", stat_col, p_col)

  ci_mat <- cbind(ct$conf_low, ct$conf_high)
  rownames(ci_mat) <- ct$term
  alpha <- 1 - level
  colnames(ci_mat) <- sprintf("%.1f %%", 100 * c(alpha / 2, 1 - alpha / 2))

  out <- list(
    call = object$call,
    coefficients = coef_mat,
    confint = ci_mat,
    vcov_kind = ct$vcov_kind,
    diagnostics = diag,
    text = txt
  )
  class(out) <- "so_summary"
  out
}

#' @export
print.so_summary <- function(x, ...) {
  cat(x$text, "\n", sep = "")
  invisible(x)
}

#' @export
coef.so_fit <- function(object, ...) {
  object$.handle$coef()
}

#' @export
vcov.so_fit <- function(
  object,
  type = NULL,
  cluster = NULL,
  lags = NULL,
  small_sample_correction = NULL,
  ...
) {
  if (inherits(object, "so_ols")) {
    return(object$.handle$vcov_matrix(
      type,
      as_opt_int(lags, "lags"),
      cluster,
      as_opt_bool(small_sample_correction, "small_sample_correction")
    ))
  }
  if (inherits(object, "so_feols")) {
    if (is.null(type)) {
      return(object$.handle$vcov_matrix())
    }
    dots <- list(...)
    hac_kernel <- if (is.null(dots$hac_kernel)) "bartlett" else as.character(dots$hac_kernel)[1L]
    ssc_opt <- as_opt_bool(small_sample_correction, "small_sample_correction")
    ssc <- if (is.null(ssc_opt)) TRUE else ssc_opt
    clip_opt <- as_opt_bool(dots$clip_psd, "clip_psd")
    clip_psd <- if (is.null(clip_opt)) TRUE else clip_opt
    if (
      !is.null(cluster) &&
        is.character(cluster) &&
        length(cluster) >= 1L &&
        length(cluster) < nobs(object)
    ) {
      stop(
        sprintf(
          "Post-fit `vcov(fit, cluster = ...)` requires the cluster grouping vector (or list of vectors) directly (e.g., `cluster = data$%s`), not column-name string(s).",
          cluster[1L]
        ),
        call. = FALSE
      )
    }
    return(object$.handle$recompute_vcov(
      as.character(type)[1L],
      hac_kernel,
      ssc,
      clip_psd,
      cluster,
      dots$time_ids,
      as_opt_int(lags, "lags")
    ))
  }
  if (inherits(object, c("so_glm", "so_iv", "so_arima", "so_causal", "so_cox", "so_aft", "so_fine_gray"))) {
    return(object$.handle$vcov_matrix())
  }
  stop("`vcov()` is not defined for penalized regression models.", call. = FALSE)
}

#' @export
confint.so_fit <- function(object, parm, level = 0.95, ...) {
  ci <- if (inherits(object, "so_ols")) {
    dots <- list(...)
    object$.handle$confint(
      level,
      dots$vcov,
      as_opt_int(dots$lags, "lags"),
      dots$cluster,
      as_opt_bool(dots$small_sample_correction, "small_sample_correction")
    )
  } else if (inherits(object, c("so_glm", "so_feols", "so_iv", "so_arima", "so_causal", "so_cox", "so_aft", "so_fine_gray"))) {
    object$.handle$confint(level)
  } else {
    stop("`confint()` is not defined for penalized regression models.", call. = FALSE)
  }

  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
fitted.so_fit <- function(object, ...) {
  if (inherits(object, c("so_ols", "so_glm", "so_iv", "so_penalized"))) {
    return(object$.handle$fitted())
  }
  stop(
    sprintf("`fitted()` is not supported for objects of class `%s`.", class(object)[1L]),
    call. = FALSE
  )
}

#' @export
residuals.so_fit <- function(object, type = "response", ...) {
  if (inherits(object, "so_glm")) {
    type <- match.arg(type, c("response", "deviance", "pearson", "working"))
    return(object$.handle$residuals(type))
  }
  if (inherits(object, "so_cox")) {
    if (identical(type, "response")) {
      type <- "martingale"
    }
    type <- match.arg(type, c("martingale", "deviance", "score", "schoenfeld", "scaled_schoenfeld"))
    return(object$.handle$residuals(type))
  }
  if (inherits(object, c("so_ols", "so_feols", "so_iv", "so_arima", "so_penalized"))) {
    return(object$.handle$residuals())
  }
  stop("Unsupported `so_fit` subclass in residuals().", call. = FALSE)
}

#' @export
nobs.so_fit <- function(object, ...) {
  as.integer(object$.handle$diagnostics()$nobs)
}

#' @export
logLik.so_fit <- function(object, ...) {
  diag <- object$.handle$diagnostics()
  if (is.null(diag$log_likelihood)) {
    stop(
      sprintf("`logLik()` is not defined for objects of class `%s`.", class(object)[1L]),
      call. = FALSE
    )
  }
  df_val <- if (inherits(object, "so_ols")) {
    # Match stats::logLik.lm convention: rank + 1 (includes sigma^2 parameter)
    as.numeric(diag$rank) + 1
  } else if (inherits(object, "so_glm")) {
    as.numeric(diag$rank) + if (diag$family %in% c("Gaussian", "Gamma", "InverseGaussian")) 1 else 0
  } else if (inherits(object, "so_arima")) {
    as.numeric(diag$n_params)
  } else {
    as.numeric(diag$rank)
  }
  structure(
    as.numeric(diag$log_likelihood),
    df = df_val,
    nobs = as.integer(diag$nobs),
    class = "logLik"
  )
}

#' @export
predict.so_fit <- function(
  object,
  newdata = NULL,
  type = "response",
  interval = c("none", "confidence", "prediction"),
  level = 0.95,
  ...
) {
  dots <- list(...)
  if (inherits(object, "so_arima")) {
    h <- if (!is.null(dots$n.ahead)) dots$n.ahead else if (!is.null(dots$h)) dots$h else 1L
    return(so_forecast(object, h = as.integer(h), level = level))
  }

  if (inherits(object, "so_linear_dml")) {
    if (is.null(newdata)) {
      stop("`newdata` matrix is required for `predict()` on `so_linear_dml`.", call. = FALSE)
    }
    se_fit <- isTRUE(dots$se.fit)
    res <- object$.handle$predict_effect(ensure_real_matrix(newdata, "newdata"), se_fit, as.double(level)[1L])
    return(if (se_fit) as.data.frame(res) else res)
  }

  if (inherits(object, "so_cox")) {
    if (is.null(newdata)) {
      stop("`newdata` is required for `predict()` on `so_cox`.", call. = FALSE)
    }
    pred_type <- if (identical(type, "response")) "risk" else match.arg(type, c("risk", "lp", "survival"))
    ts <- if (is.null(dots$times)) NULL else ensure_real_vec(dots$times, "times")
    if (is.matrix(newdata)) {
      return(object$.handle$predict_matrix(ensure_real_matrix(newdata, "newdata"), pred_type, ts))
    }
    return(object$.handle$predict_df(as_so_table(newdata), pred_type, ts))
  }

  if (inherits(object, "so_aft")) {
    if (is.null(newdata)) {
      stop("`newdata` is required for `predict()` on `so_aft`.", call. = FALSE)
    }
    pred_type <- if (identical(type, "response")) "median" else match.arg(type, c("median", "expectation", "survival"))
    ts <- if (is.null(dots$times)) NULL else ensure_real_vec(dots$times, "times")
    if (is.matrix(newdata)) {
      return(object$.handle$predict_matrix(ensure_real_matrix(newdata, "newdata"), pred_type, ts))
    }
    return(object$.handle$predict_df(as_so_table(newdata), pred_type, ts))
  }

  if (inherits(object, "so_fine_gray")) {
    if (is.null(newdata)) {
      stop("`newdata` matrix is required for `predict()` on `so_fine_gray`.", call. = FALSE)
    }
    ts <- if (is.null(dots$times)) NULL else ensure_real_vec(dots$times, "times")
    return(object$.handle$predict_cif(ensure_real_matrix(newdata, "newdata"), ts))
  }

  if (is.null(newdata)) {
    if (inherits(object, "so_glm")) {
      type <- match.arg(type, c("response", "link"))
      return(if (type == "link") object$.handle$linear_predictors() else object$.handle$fitted())
    }
    return(fitted(object))
  }

  if (inherits(object, "so_ols")) {
    interval <- match.arg(interval)
    if (is.matrix(newdata)) {
      return(object$.handle$predict_matrix(ensure_real_matrix(newdata, "newdata"), interval, level))
    }
    return(object$.handle$predict_df(as_so_table(newdata), interval, level))
  }

  if (inherits(object, "so_glm")) {
    type <- match.arg(type, c("response", "link"))
    if (is.matrix(newdata)) {
      return(object$.handle$predict_matrix(ensure_real_matrix(newdata, "newdata"), type))
    }
    return(object$.handle$predict_df(as_so_table(newdata), type))
  }

  if (inherits(object, "so_iv")) {
    if (is.matrix(newdata)) {
      return(object$.handle$predict_matrix(ensure_real_matrix(newdata, "newdata")))
    }
    return(object$.handle$predict_df(as_so_table(newdata)))
  }

  if (inherits(object, "so_penalized")) {
    return(object$.handle$predict_matrix(ensure_real_matrix(newdata, "newdata")))
  }

  stop(
    sprintf("`predict()` is not supported for objects of class `%s`.", class(object)[1L]),
    call. = FALSE
  )
}

#' @export
print.so_htest <- function(x, ...) {
  cat("\n\t", x$method, "\n\n", sep = "")
  if (!is.null(x$data.name)) {
    cat("data:  ", x$data.name, "\n", sep = "")
  }
  parts <- sprintf("statistic = %.4f", x$statistic)
  if (!is.null(x$parameter)) {
    parts <- c(parts, sprintf("df = %.4g", x$parameter))
  }
  parts <- c(parts, sprintf("p-value = %.4g", x$p.value))
  cat(paste(parts, collapse = ", "), "\n", sep = "")
  if (!is.null(x$alternative)) {
    cat("alternative hypothesis: ", x$alternative, "\n", sep = "")
  }
  if (!is.null(x$conf.int)) {
    lvl <- attr(x$conf.int, "conf.level")
    cat(sprintf(
      "%.0f percent confidence interval: [%.4f, %.4f]\n",
      100 * (if (is.null(lvl)) 0.95 else lvl),
      x$conf.int[1L],
      x$conf.int[2L]
    ))
  }
  if (!is.null(x$estimate)) {
    cat(sprintf("sample estimate: %.6g\n", x$estimate))
  }
  cat("\n")
  invisible(x)
}
