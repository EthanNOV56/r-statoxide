# Layer 1 API: Model-Agnostic Exact AD Post-Estimation (`so-infer::post`)
# (`so_predictions`, `so_avg_predictions`, `so_comparisons`, `so_avg_comparisons`,
#  `so_slopes`, `so_avg_slopes`, `so_hypotheses`, `so_datagrid`)

ensure_post_scalar_real <- function(x, name) {
  if (is.logical(x) || !is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite numeric value.", name), call. = FALSE)
  }
  as.double(x)
}

as_opt_post_real <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  ensure_post_scalar_real(x, name)
}

ensure_post_scalar_chr <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be a single non-missing character string.", name), call. = FALSE)
  }
  x
}

as_opt_post_chr <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  ensure_post_scalar_chr(x, name)
}

ensure_post_chr_vec <- function(x, name) {
  if (!is.character(x) || length(x) == 0L || anyNA(x)) {
    stop(sprintf("`%s` must be a non-empty character vector without NA.", name), call. = FALSE)
  }
  x
}

as_opt_post_chr_vec <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.character(x) || anyNA(x)) {
    stop(sprintf("`%s` must be a character vector without NA or NULL.", name), call. = FALSE)
  }
  x
}

as_opt_post_equiv <- function(equivalence) {
  if (is.null(equivalence)) {
    return(NULL)
  }
  if (is.logical(equivalence) || !is.numeric(equivalence) || length(equivalence) != 2L) {
    stop(
      "`equivalence` must be a numeric vector of length 2 (c(low, high)) or NULL.",
      call. = FALSE
    )
  }
  as.double(equivalence)
}

as_opt_post_vec <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  ensure_real_vec(x, name)
}

validate_post_table <- function(data, name = "newdata") {
  tbl <- as_so_table(data)
  if (!is.list(tbl) || length(tbl) == 0L) {
    stop(sprintf("`%s` must be a non-empty data.frame or named list of columns.", name), call. = FALSE)
  }
  lens <- lengths(tbl)
  if (length(unique(lens)) != 1L) {
    stop(
      sprintf("`%s` has mismatched column lengths (%s).", name, paste(lens, collapse = ", ")),
      call. = FALSE
    )
  }
  tbl
}

as_post_target <- function(model, allow_post = FALSE, vcov = NULL, dots = list()) {
  vcov_chr <- as_opt_post_chr(vcov, "vcov")
  if (length(dots) > 0L) {
    dnames <- names(dots)
    if (is.null(dnames) || any(!nzchar(dnames)) || anyNA(dnames)) {
      stop("All extra `...` arguments must be named.", call. = FALSE)
    }
    allowed_dots <- c(
      "cluster",
      "lags",
      "small_sample_correction",
      "hac_kernel",
      "clip_psd",
      "time_ids"
    )
    bad <- setdiff(dnames, allowed_dots)
    if (length(bad) > 0L) {
      stop(
        sprintf(
          "Unsupported argument(s) in `...`: %s. Allowed VCOV auxiliary arguments are: %s.",
          paste(bad, collapse = ", "),
          paste(allowed_dots, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    if (is.null(vcov_chr)) {
      stop(
        sprintf(
          "Auxiliary VCOV argument(s) (%s) require specifying `vcov = ...`.",
          paste(dnames, collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }
  lags_int <- as_opt_int(dots$lags, "lags")
  ssc_bool <- as_opt_bool(dots$small_sample_correction, "small_sample_correction")
  clip_bool <- as_opt_bool(dots$clip_psd, "clip_psd")
  hac_chr <- as_opt_post_chr(dots$hac_kernel, "hac_kernel")

  if (inherits(model, "so_ols")) {
    return(PostTargetHandle$from_ols(
      model$.handle,
      vcov_chr,
      hac_chr,
      lags_int,
      dots$cluster,
      dots$time_ids,
      ssc_bool,
      clip_bool,
      if (is.null(vcov_chr)) NULL else model$.x_mat
    ))
  }
  if (inherits(model, "so_feols")) {
    return(PostTargetHandle$from_feols(
      model$.handle,
      vcov_chr,
      hac_chr,
      ssc_bool,
      clip_bool,
      dots$cluster,
      dots$time_ids,
      lags_int
    ))
  }
  if (inherits(model, "so_feglm")) {
    return(PostTargetHandle$from_feglm(
      model$.handle,
      vcov_chr,
      hac_chr,
      ssc_bool,
      clip_bool,
      dots$cluster,
      dots$time_ids,
      lags_int
    ))
  }
  if (inherits(model, "so_fenegbin")) {
    return(PostTargetHandle$from_fenegbin(
      model$.handle,
      vcov_chr,
      hac_chr,
      ssc_bool,
      clip_bool,
      dots$cluster,
      dots$time_ids,
      lags_int
    ))
  }
  if (!is.null(vcov_chr)) {
    stop(
      sprintf(
        "`vcov` override in post-estimation is only supported for `so_ols`, `so_feols`, `so_feglm`, `so_fepois`, and `so_fenegbin` (got `%s`); specify `vcov` when fitting the model.",
        paste(class(model), collapse = "/")
      ),
      call. = FALSE
    )
  }
  if (inherits(model, "so_glm")) {
    return(PostTargetHandle$from_glm(model$.handle))
  }
  if (inherits(model, "so_iv")) {
    return(PostTargetHandle$from_iv(model$.handle))
  }
  if (inherits(model, "so_cox")) {
    return(PostTargetHandle$from_cox(model$.handle))
  }
  if (inherits(model, "so_aft")) {
    return(PostTargetHandle$from_aft(model$.handle))
  }
  if (allow_post && inherits(model, "so_post_result")) {
    return(PostTargetHandle$from_post(model$.handle))
  }
  expected <- if (allow_post) {
    "so_ols, so_glm, so_feols, so_feglm, so_fepois, so_fenegbin, so_iv, so_cox, so_aft, or so_post_result"
  } else {
    "so_ols, so_glm, so_feols, so_feglm, so_fepois, so_fenegbin, so_iv, so_cox, or so_aft"
  }
  stop(
    sprintf(
      "`model` has unsupported class `%s`; expected %s.",
      paste(class(model), collapse = "/"),
      expected
    ),
    call. = FALSE
  )
}

new_so_post_result <- function(handle) {
  tidy_df <- as.data.frame(handle$tidy_list(), stringsAsFactors = FALSE, check.names = FALSE)
  meta <- handle$metadata()
  structure(
    list(
      .handle = handle,
      table = tidy_df,
      estimates = handle$estimates(),
      std_errors = handle$std_errors(),
      statistics = handle$statistics(),
      p_values = handle$p_values(),
      conf_low = handle$conf_low(),
      conf_high = handle$conf_high(),
      row_names = handle$row_names(),
      scale = meta$scale,
      variance_scope = meta$variance_scope,
      vcov_kind = meta$vcov_kind,
      weight_kind = meta$weight_kind,
      n_obs = meta$n_obs,
      n_active = meta$n_active,
      dist_kind = meta$dist_kind,
      dist_df = meta$dist_df,
      conf_level = meta$conf_level
    ),
    class = "so_post_result"
  )
}

new_so_hypothesis_result <- function(handle) {
  tidy_df <- as.data.frame(handle$tidy_list(), stringsAsFactors = FALSE, check.names = FALSE)
  meta <- handle$metadata()
  structure(
    list(
      .handle = handle,
      table = tidy_df,
      expressions = handle$expressions(),
      estimates = handle$estimates(),
      std_errors = handle$std_errors(),
      statistics = handle$statistics(),
      p_values = handle$p_values(),
      conf_low = handle$conf_low(),
      conf_high = handle$conf_high(),
      joint = handle$joint(),
      jacobian = handle$jacobian(),
      vcov_kind = meta$vcov_kind,
      weight_kind = meta$weight_kind,
      dist_kind = meta$dist_kind,
      dist_df = meta$dist_df,
      conf_level = meta$conf_level
    ),
    class = "so_hypothesis_result"
  )
}

# ---------------------------------------------------------------------------
# S3 Methods for `so_post_result` and `so_hypothesis_result`
# ---------------------------------------------------------------------------

#' @export
print.so_post_result <- function(x, ...) {
  cat(x$.handle$summary_text(), sep = "")
  invisible(x)
}

#' @export
summary.so_post_result <- function(object, ...) {
  out <- list(
    table = object$table,
    vcov_kind = object$vcov_kind,
    scale = object$scale,
    variance_scope = object$variance_scope,
    weight_kind = object$weight_kind,
    n_obs = object$n_obs,
    n_active = object$n_active,
    text = object$.handle$summary_text()
  )
  class(out) <- "so_summary"
  out
}

#' @export
as.data.frame.so_post_result <- function(x, row.names = NULL, optional = FALSE, ...) {
  df <- x$table
  if (!is.null(row.names)) {
    rownames(df) <- row.names
  }
  df
}

#' @export
vcov.so_post_result <- function(object, ...) {
  object$.handle$vcov_matrix()
}

#' @export
confint.so_post_result <- function(object, parm, level = NULL, ...) {
  if (!is.null(level)) {
    lvl <- ensure_post_scalar_real(level, "level")
    if (lvl <= 0 || lvl >= 1) {
      stop("`level` must lie strictly in (0, 1).", call. = FALSE)
    }
    if (abs(lvl - object$conf_level) > 1e-12) {
      stop(
        sprintf(
          "Recomputing `confint()` at a different `level` (%g != %g) is not supported on `so_post_result`; pass `conf_level = ...` when calling `so_predictions()` / `so_comparisons()` / `so_slopes()`.",
          lvl,
          object$conf_level
        ),
        call. = FALSE
      )
    }
  }
  ci <- object$.handle$confint()
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
coef.so_post_result <- function(object, ...) {
  object$estimates
}

tidy.so_post_result <- function(x, conf.int = TRUE, conf.level = NULL, ...) {
  ci_flag <- ensure_scalar_bool(conf.int, "conf.int")
  if (!is.null(conf.level)) {
    lvl <- ensure_post_scalar_real(conf.level, "conf.level")
    if (lvl <= 0 || lvl >= 1) {
      stop("`conf.level` must lie strictly in (0, 1).", call. = FALSE)
    }
    if (abs(lvl - x$conf_level) > 1e-12) {
      stop(
        sprintf(
          "Recomputing `tidy()` at a different `conf.level` (%g != %g) is not supported on `so_post_result`; pass `conf_level = ...` when computing the result.",
          lvl,
          x$conf_level
        ),
        call. = FALSE
      )
    }
  }
  df <- x$table
  nm <- names(df)
  nm[nm == "std_error"] <- "std.error"
  nm[nm == "p_value"] <- "p.value"
  nm[nm == "conf_low"] <- "conf.low"
  nm[nm == "conf_high"] <- "conf.high"
  names(df) <- nm
  if (!ci_flag) {
    df$conf.low <- NULL
    df$conf.high <- NULL
  }
  df
}

#' @export
print.so_hypothesis_result <- function(x, ...) {
  cat(x$.handle$summary_text(), sep = "")
  invisible(x)
}

#' @export
summary.so_hypothesis_result <- function(object, ...) {
  out <- list(
    table = object$table,
    joint = object$joint,
    vcov_kind = object$vcov_kind,
    weight_kind = object$weight_kind,
    text = object$.handle$summary_text()
  )
  class(out) <- "so_summary"
  out
}

#' @export
as.data.frame.so_hypothesis_result <- function(x, row.names = NULL, optional = FALSE, ...) {
  df <- x$table
  if (!is.null(row.names)) {
    rownames(df) <- row.names
  }
  df
}

#' @export
vcov.so_hypothesis_result <- function(object, ...) {
  object$.handle$vcov_matrix()
}

#' @export
confint.so_hypothesis_result <- function(object, parm, level = NULL, ...) {
  if (!is.null(level)) {
    lvl <- ensure_post_scalar_real(level, "level")
    if (lvl <= 0 || lvl >= 1) {
      stop("`level` must lie strictly in (0, 1).", call. = FALSE)
    }
    if (abs(lvl - object$conf_level) > 1e-12) {
      stop(
        sprintf(
          "Recomputing `confint()` at a different `level` (%g != %g) is not supported on `so_hypothesis_result`; pass `conf_level = ...` when calling `so_hypotheses()`.",
          lvl,
          object$conf_level
        ),
        call. = FALSE
      )
    }
  }
  ci <- object$.handle$confint()
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
coef.so_hypothesis_result <- function(object, ...) {
  object$estimates
}

tidy.so_hypothesis_result <- function(x, conf.int = TRUE, conf.level = NULL, ...) {
  ci_flag <- ensure_scalar_bool(conf.int, "conf.int")
  if (!is.null(conf.level)) {
    lvl <- ensure_post_scalar_real(conf.level, "conf.level")
    if (lvl <= 0 || lvl >= 1) {
      stop("`conf.level` must lie strictly in (0, 1).", call. = FALSE)
    }
    if (abs(lvl - x$conf_level) > 1e-12) {
      stop(
        sprintf(
          "Recomputing `tidy()` at a different `conf.level` (%g != %g) is not supported on `so_hypothesis_result`; pass `conf_level = ...` when calling `so_hypotheses()`.",
          lvl,
          x$conf_level
        ),
        call. = FALSE
      )
    }
  }
  df <- x$table
  nm <- names(df)
  nm[nm == "expression"] <- "term"
  nm[nm == "std_error"] <- "std.error"
  nm[nm == "p_value"] <- "p.value"
  nm[nm == "conf_low"] <- "conf.low"
  nm[nm == "conf_high"] <- "conf.high"
  names(df) <- nm
  if (!ci_flag) {
    df$conf.low <- NULL
    df$conf.high <- NULL
  }
  df
}

# ---------------------------------------------------------------------------
# Exported Layer-1 Post-Estimation Functions
# ---------------------------------------------------------------------------

#' Unit-Level Model Predictions with Exact Delta-Method Inference
#'
#' Evaluates unit-level predictions on `newdata` with exact automatic-differentiation
#' delta-method standard errors, confidence intervals, Wald p-values, and optional
#' Schuirmann TOST equivalence bounds across `so_ols`, `so_glm`, `so_feols`, `so_iv`,
#' `so_cox`, and `so_aft` fits.
#'
#' @param model A fitted StatOxide model (`so_ols`, `so_glm`, `so_feols`, `so_iv`,
#'   `so_cox`, or `so_aft`).
#' @param newdata A `data.frame`, `tibble`, `data.table`, `matrix`, named `list`,
#'   or `{nanoarrow}` table containing predictor columns.
#' @param scale Evaluation scale: `"response"` (default) or `"link"`.
#' @param missing Missing-value policy: `"raise"` (default) or `"omit"`.
#' @param weights Optional numeric vector of observation weights.
#' @param weight_type Optional ADR-005 weight semantics (`"uniform"`, `"analytic"`,
#'   `"frequency"`, or `"sampling"`). Defaults to `"analytic"` when `weights` is
#'   supplied.
#' @param conf_level Confidence interval level in `(0, 1)` (default `0.95`).
#' @param dist Optional reference distribution (`"normal"` or `"student_t"`).
#' @param df Optional positive finite degrees of freedom for `dist = "student_t"`.
#' @param null_value Finite scalar null hypothesis value (default `0.0`).
#' @param equivalence Optional length-2 numeric vector `c(low, high)` (`low < high`)
#'   for Schuirmann TOST equivalence testing.
#' @param offset Optional numeric vector of per-row offset overrides aligned with `newdata`.
#' @param compute_vcov Optional logical (`TRUE`, `FALSE`, or `NULL`) controlling full
#'   covariance matrix materialization for unit-level queries.
#' @param vcov Optional VCOV estimator override string (supported on `so_ols` and
#'   `so_feols`, e.g., `"HC1"`, `"HC3"`).
#' @param ... Optional VCOV auxiliary arguments (`cluster`, `lags`,
#'   `small_sample_correction`, `hac_kernel`, `clip_psd`, `time_ids`) when `vcov`
#'   is supplied.
#' @returns An S3 object of class `so_post_result` supporting `print()`, `summary()`,
#'   `as.data.frame()`, `vcov()`, `confint()`, `coef()`, and `so_tidy()`.
#' @export
so_predictions <- function(
  model,
  newdata,
  scale = "response",
  missing = "raise",
  weights = NULL,
  weight_type = NULL,
  conf_level = 0.95,
  dist = NULL,
  df = NULL,
  null_value = 0.0,
  equivalence = NULL,
  offset = NULL,
  compute_vcov = NULL,
  vcov = NULL,
  ...
) {
  target <- as_post_target(model, allow_post = FALSE, vcov = vcov, dots = list(...))
  tbl <- validate_post_table(newdata, "newdata")
  handle <- target$predictions(
    tbl,
    ensure_post_scalar_chr(scale, "scale"),
    ensure_post_scalar_chr(missing, "missing"),
    ensure_post_scalar_real(conf_level, "conf_level"),
    ensure_post_scalar_real(null_value, "null_value"),
    as_opt_post_vec(weights, "weights"),
    as_opt_post_chr(weight_type, "weight_type"),
    as_opt_post_chr(dist, "dist"),
    as_opt_post_real(df, "df"),
    as_opt_post_equiv(equivalence),
    as_opt_post_vec(offset, "offset"),
    as_opt_bool(compute_vcov, "compute_vcov")
  )
  new_so_post_result(handle)
}

#' Average Model Predictions (Overall or Subgrouped) with Exact Delta-Method Inference
#'
#' Computes ADR-005 weighted average predictions (overall or grouped by `by`) with
#' exact delta-method standard errors and materialized group covariance matrix
#' suitable for follow-up `so_hypotheses()`.
#'
#' @inheritParams so_predictions
#' @param by Optional character vector of subgrouping column names in `newdata`.
#' @returns An S3 object of class `so_post_result`.
#' @export
so_avg_predictions <- function(
  model,
  newdata,
  by = NULL,
  scale = "response",
  missing = "raise",
  weights = NULL,
  weight_type = NULL,
  conf_level = 0.95,
  dist = NULL,
  df = NULL,
  null_value = 0.0,
  equivalence = NULL,
  offset = NULL,
  vcov = NULL,
  ...
) {
  target <- as_post_target(model, allow_post = FALSE, vcov = vcov, dots = list(...))
  tbl <- validate_post_table(newdata, "newdata")
  handle <- target$avg_predictions(
    tbl,
    ensure_post_scalar_chr(scale, "scale"),
    ensure_post_scalar_chr(missing, "missing"),
    ensure_post_scalar_real(conf_level, "conf_level"),
    ensure_post_scalar_real(null_value, "null_value"),
    as_opt_post_chr_vec(by, "by"),
    as_opt_post_vec(weights, "weights"),
    as_opt_post_chr(weight_type, "weight_type"),
    as_opt_post_chr(dist, "dist"),
    as_opt_post_real(df, "df"),
    as_opt_post_equiv(equivalence),
    as_opt_post_vec(offset, "offset")
  )
  new_so_post_result(handle)
}

#' Unit-Level Counterfactual Comparisons with Exact Dual Derivatives
#'
#' Computes unit-level counterfactual contrasts \eqn{h(f(\hat\theta; x_1), f(\hat\theta; x_0))}
#' with exact forward-mode Dual derivatives and delta-method inference.
#'
#' @inheritParams so_predictions
#' @param variable Scalar character name of the focal predictor column in `newdata`.
#' @param shift Optional shift specification: `"unit"`, `"sd"`, `"iqr"`, `"minmax"`,
#'   `"reference"`, `"pairwise"`, `"sequential"`, a nonzero finite numeric step,
#'   or a length-2 vector/list `c(low, high)` / `c(ref, target)`. Defaults to
#'   `"reference"` for categorical/logical predictors and `"unit"` for numeric predictors.
#' @param contrast Contrast transformation: `"difference"` (default), `"ratio"`,
#'   `"ratio_avg"`, `"ln_ratio"`, `"ln_ratio_avg"`, `"lift"`, `"lift_avg"`,
#'   `"odds_ratio"`, `"odds_ratio_avg"`, `"ln_odds_ratio"`, `"ln_odds_ratio_avg"`,
#'   or a smooth custom expression string over `p1` and `p0` (e.g., `"custom: (p1 - p0) / p0"`).
#' @returns An S3 object of class `so_post_result`.
#' @export
so_comparisons <- function(
  model,
  newdata,
  variable,
  shift = NULL,
  contrast = "difference",
  scale = "response",
  missing = "raise",
  weights = NULL,
  weight_type = NULL,
  conf_level = 0.95,
  dist = NULL,
  df = NULL,
  null_value = 0.0,
  equivalence = NULL,
  offset = NULL,
  compute_vcov = NULL,
  vcov = NULL,
  ...
) {
  target <- as_post_target(model, allow_post = FALSE, vcov = vcov, dots = list(...))
  tbl <- validate_post_table(newdata, "newdata")
  handle <- target$comparisons(
    tbl,
    ensure_post_scalar_chr(variable, "variable"),
    ensure_post_scalar_chr(contrast, "contrast"),
    ensure_post_scalar_chr(scale, "scale"),
    ensure_post_scalar_chr(missing, "missing"),
    ensure_post_scalar_real(conf_level, "conf_level"),
    ensure_post_scalar_real(null_value, "null_value"),
    shift,
    as_opt_post_vec(weights, "weights"),
    as_opt_post_chr(weight_type, "weight_type"),
    as_opt_post_chr(dist, "dist"),
    as_opt_post_real(df, "df"),
    as_opt_post_equiv(equivalence),
    as_opt_post_vec(offset, "offset"),
    as_opt_bool(compute_vcov, "compute_vcov")
  )
  new_so_post_result(handle)
}

#' Average Counterfactual Comparisons (Unit-Average or Marginal g-Computation)
#'
#' Computes ADR-005 weighted average comparisons (overall or grouped by `by`)
#' supporting both unit-average contrasts and marginal `*_avg` g-computation
#' contrasts with exact Dual derivatives and O(Np) zero-Jacobian contraction.
#'
#' @inheritParams so_comparisons
#' @param by Optional character vector of subgrouping column names in `newdata`.
#' @returns An S3 object of class `so_post_result`.
#' @export
so_avg_comparisons <- function(
  model,
  newdata,
  variable,
  shift = NULL,
  contrast = "difference",
  by = NULL,
  scale = "response",
  missing = "raise",
  weights = NULL,
  weight_type = NULL,
  conf_level = 0.95,
  dist = NULL,
  df = NULL,
  null_value = 0.0,
  equivalence = NULL,
  offset = NULL,
  vcov = NULL,
  ...
) {
  target <- as_post_target(model, allow_post = FALSE, vcov = vcov, dots = list(...))
  tbl <- validate_post_table(newdata, "newdata")
  handle <- target$avg_comparisons(
    tbl,
    ensure_post_scalar_chr(variable, "variable"),
    ensure_post_scalar_chr(contrast, "contrast"),
    ensure_post_scalar_chr(scale, "scale"),
    ensure_post_scalar_chr(missing, "missing"),
    ensure_post_scalar_real(conf_level, "conf_level"),
    ensure_post_scalar_real(null_value, "null_value"),
    shift,
    as_opt_post_chr_vec(by, "by"),
    as_opt_post_vec(weights, "weights"),
    as_opt_post_chr(weight_type, "weight_type"),
    as_opt_post_chr(dist, "dist"),
    as_opt_post_real(df, "df"),
    as_opt_post_equiv(equivalence),
    as_opt_post_vec(offset, "offset")
  )
  new_so_post_result(handle)
}

#' Unit-Level Exact Covariate Slopes and Elasticities
#'
#' Computes unit-level partial derivatives or elasticities (`"dydx"`, `"eyex"`,
#' `"eydx"`, `"dyex"`) using exact forward-mode Dual formula differentiation and
#' HyperDual parameter Jacobians.
#'
#' @inheritParams so_predictions
#' @param variable Scalar character name of the continuous predictor column in `newdata`.
#' @param kind Slope/elasticity estimand: `"dydx"` (default), `"eyex"`, `"eydx"`,
#'   or `"dyex"`.
#' @returns An S3 object of class `so_post_result`.
#' @export
so_slopes <- function(
  model,
  newdata,
  variable,
  kind = "dydx",
  scale = "response",
  missing = "raise",
  weights = NULL,
  weight_type = NULL,
  conf_level = 0.95,
  dist = NULL,
  df = NULL,
  null_value = 0.0,
  equivalence = NULL,
  offset = NULL,
  compute_vcov = NULL,
  vcov = NULL,
  ...
) {
  target <- as_post_target(model, allow_post = FALSE, vcov = vcov, dots = list(...))
  tbl <- validate_post_table(newdata, "newdata")
  handle <- target$slopes(
    tbl,
    ensure_post_scalar_chr(variable, "variable"),
    ensure_post_scalar_chr(kind, "kind"),
    ensure_post_scalar_chr(scale, "scale"),
    ensure_post_scalar_chr(missing, "missing"),
    ensure_post_scalar_real(conf_level, "conf_level"),
    ensure_post_scalar_real(null_value, "null_value"),
    as_opt_post_vec(weights, "weights"),
    as_opt_post_chr(weight_type, "weight_type"),
    as_opt_post_chr(dist, "dist"),
    as_opt_post_real(df, "df"),
    as_opt_post_equiv(equivalence),
    as_opt_post_vec(offset, "offset"),
    as_opt_bool(compute_vcov, "compute_vcov")
  )
  new_so_post_result(handle)
}

#' Average Exact Covariate Slopes and Elasticities (AME)
#'
#' Computes ADR-005 weighted average marginal effects or elasticities (`"dydx"`,
#' `"eyex"`, `"eydx"`, `"dyex"`, overall or grouped by `by`) using exact Dual +
#' HyperDual automatic differentiation.
#'
#' @inheritParams so_slopes
#' @param by Optional character vector of subgrouping column names in `newdata`.
#' @returns An S3 object of class `so_post_result`.
#' @export
so_avg_slopes <- function(
  model,
  newdata,
  variable,
  kind = "dydx",
  by = NULL,
  scale = "response",
  missing = "raise",
  weights = NULL,
  weight_type = NULL,
  conf_level = 0.95,
  dist = NULL,
  df = NULL,
  null_value = 0.0,
  equivalence = NULL,
  offset = NULL,
  vcov = NULL,
  ...
) {
  target <- as_post_target(model, allow_post = FALSE, vcov = vcov, dots = list(...))
  tbl <- validate_post_table(newdata, "newdata")
  handle <- target$avg_slopes(
    tbl,
    ensure_post_scalar_chr(variable, "variable"),
    ensure_post_scalar_chr(kind, "kind"),
    ensure_post_scalar_chr(scale, "scale"),
    ensure_post_scalar_chr(missing, "missing"),
    ensure_post_scalar_real(conf_level, "conf_level"),
    ensure_post_scalar_real(null_value, "null_value"),
    as_opt_post_chr_vec(by, "by"),
    as_opt_post_vec(weights, "weights"),
    as_opt_post_chr(weight_type, "weight_type"),
    as_opt_post_chr(dist, "dist"),
    as_opt_post_real(df, "df"),
    as_opt_post_equiv(equivalence),
    as_opt_post_vec(offset, "offset")
  )
  new_so_post_result(handle)
}

#' Linear and Nonlinear Parameter Hypothesis Tests & Schuirmann TOST Equivalence
#'
#' Tests one or more linear or nonlinear parameter constraints \eqn{g_k(\theta) = c_k}
#' on any fitted StatOxide model (`so_ols`, `so_glm`, `so_feols`, `so_iv`, `so_cox`,
#' `so_aft`) or materialized `so_post_result` using exact forward-mode Dual Jacobians,
#' multivariate joint Wald chi-squared / F tests, and optional Schuirmann TOST
#' equivalence bounds.
#'
#' @param model A fitted StatOxide model or a materialized `so_post_result`.
#' @param expressions Non-empty character vector of constraint expressions (e.g.,
#'   `"x1 = 0"`, `c("x1 = x2", "exp(x1) = 2")`, or positional `"b1 = b2"`).
#' @param conf_level Confidence interval level in `(0, 1)` (default `0.95`).
#' @param dist Optional reference distribution (`"normal"` or `"student_t"`).
#' @param df Optional positive finite degrees of freedom for `dist = "student_t"`.
#' @param equivalence Optional length-2 numeric vector `c(low, high)` (`low < high`)
#'   for Schuirmann TOST equivalence testing.
#' @param vcov Optional VCOV override string (supported on `so_ols` and `so_feols`).
#' @param ... Optional VCOV auxiliary arguments when `vcov` is supplied.
#' @returns An S3 object of class `so_hypothesis_result` supporting `print()`,
#'   `summary()`, `as.data.frame()`, `vcov()`, `confint()`, `coef()`, and `so_tidy()`.
#' @export
so_hypotheses <- function(
  model,
  expressions,
  conf_level = 0.95,
  dist = NULL,
  df = NULL,
  equivalence = NULL,
  vcov = NULL,
  ...
) {
  target <- as_post_target(model, allow_post = TRUE, vcov = vcov, dots = list(...))
  exprs <- ensure_post_chr_vec(expressions, "expressions")
  handle <- target$hypotheses(
    exprs,
    ensure_post_scalar_real(conf_level, "conf_level"),
    as_opt_post_chr(dist, "dist"),
    as_opt_post_real(df, "df"),
    as_opt_post_equiv(equivalence)
  )
  new_so_hypothesis_result(handle)
}

#' Construct a Representative or Counterfactual Data Grid (`datagrid`)
#'
#' Builds a reference or counterfactual `data.frame` under `"mean_or_mode"`,
#' `"balanced"`, or `"counterfactual"` mode, optionally restricted to a fitted
#' model's predictors and carrying ADR-005 replicated observation weights.
#'
#' @param data A `data.frame`, `tibble`, `data.table`, `matrix`, named `list`,
#'   or `{nanoarrow}` table.
#' @param overrides Optional named `list` mapping column names to vectors of
#'   override values (numeric, integer, logical, factor, or character).
#' @param model Optional fitted StatOxide model (`so_ols`, `so_glm`, `so_feols`,
#'   `so_iv`, `so_cox`, or `so_aft`) to restrict grid construction to referenced
#'   predictors and carry fitted categorical metadata.
#' @param mode Grid construction strategy: `"mean_or_mode"` (default),
#'   `"balanced"`, or `"counterfactual"`.
#' @param missing Missing-value policy: `"raise"` (default) or `"omit"`.
#' @param weights Optional numeric vector of observation weights.
#' @param weight_type Optional ADR-005 weight semantics (`"uniform"`, `"analytic"`,
#'   `"frequency"`, or `"sampling"`).
#' @param categorical_columns Optional character vector of integer column names
#'   to treat as categorical (using active weighted mode instead of mean).
#' @param return_weights Logical scalar (`FALSE` default). When `TRUE`, returns
#'   a metadata list `list(data = <data.frame>, weights = ..., weight_kind = ...,
#'   grid_columns = ..., mode = ..., kept_rows = ...)`.
#' @returns A `data.frame` ready for `so_predictions()` / `so_comparisons()` /
#'   `so_slopes()`, or a metadata list when `return_weights = TRUE`.
#' @export
so_datagrid <- function(
  data,
  overrides = NULL,
  model = NULL,
  mode = "mean_or_mode",
  missing = "raise",
  weights = NULL,
  weight_type = NULL,
  categorical_columns = NULL,
  return_weights = FALSE
) {
  tbl <- validate_post_table(data, "data")
  if (!is.null(overrides)) {
    if (!is.list(overrides)) {
      stop("`overrides` must be a named list or NULL.", call. = FALSE)
    }
    if (length(overrides) > 0L) {
      nm <- names(overrides)
      if (is.null(nm) || any(!nzchar(nm)) || anyNA(nm)) {
        stop("`overrides` must be a named list with non-empty, non-NA names.", call. = FALSE)
      }
    }
  }
  ret_w <- ensure_scalar_bool(return_weights, "return_weights")
  mode_chr <- ensure_post_scalar_chr(mode, "mode")
  miss_chr <- ensure_post_scalar_chr(missing, "missing")
  w_vec <- as_opt_post_vec(weights, "weights")
  wt_chr <- as_opt_post_chr(weight_type, "weight_type")
  cats_vec <- as_opt_post_chr_vec(categorical_columns, "categorical_columns")

  raw <- if (!is.null(model)) {
    target <- as_post_target(model, allow_post = FALSE)
    target$datagrid(tbl, mode_chr, miss_chr, ret_w, overrides, w_vec, wt_chr, cats_vec)
  } else {
    rs_post_datagrid(tbl, mode_chr, miss_chr, ret_w, overrides, w_vec, wt_chr, cats_vec)
  }

  if (!ret_w) {
    return(as.data.frame(raw, stringsAsFactors = FALSE, check.names = FALSE))
  }
  raw$data <- as.data.frame(raw$data, stringsAsFactors = FALSE, check.names = FALSE)
  raw
}
