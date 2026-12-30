# Layer 1 API & S3 methods: Composable First-Order Inference (`so-infer`)

wrap_infer_sample <- function(handle, data = NULL, unit = NULL, row_subset = NULL) {
  structure(
    list(
      .handle = handle,
      .data = data,
      .unit = unit,
      .row_subset = row_subset
    ),
    class = "so_infer_sample"
  )
}

wrap_infer_estimate <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_estimate"
  )
}

wrap_infer_estimate_vec <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_estimate_vec"
  )
}

wrap_rubin_multivar <- function(handle) {
  raw <- handle$to_r()
  attr(raw, ".handle") <- handle
  class(raw) <- "so_rubin_multivar"
  raw
}

wrap_infer_ols_stage <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_ols_stage"
  )
}

wrap_infer_logit_stage <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_logit_stage"
  )
}

wrap_infer_generated <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_generated"
  )
}

wrap_infer_resampling_plan <- function(handle, data = NULL, unit = NULL, row_subset = NULL) {
  structure(
    list(
      .handle = handle,
      .data = data,
      .unit = unit,
      .row_subset = row_subset,
      n_time_periods = function() handle$n_time_periods()
    ),
    class = "so_infer_resampling_plan"
  )
}

wrap_infer_bootstrap <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_bootstrap"
  )
}

wrap_infer_bootstrap_joint <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_bootstrap_joint"
  )
}

wrap_infer_prepared_fe_ols <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_prepared_fe_ols"
  )
}

wrap_infer_posterior <- function(handle) {
  structure(
    list(.handle = handle),
    class = "so_infer_posterior"
  )
}

wrap_infer_result_list <- function(raw_list) {
  nms <- names(raw_list)
  out <- lapply(raw_list, function(item) {
    class(item) <- "so_infer_result"
    item
  })
  if (!is.null(nms)) {
    names(out) <- nms
  }
  out
}

require_infer_resampling_plan <- function(plan, arg = "plan") {
  if (!inherits(plan, "so_infer_resampling_plan")) {
    stop(sprintf("`%s` must be a `so_infer_resampling_plan` object.", arg), call. = FALSE)
  }
  plan
}

require_infer_bootstrap <- function(bootstrap, arg = "bootstrap") {
  if (!inherits(bootstrap, "so_infer_bootstrap")) {
    stop(sprintf("`%s` must be a `so_infer_bootstrap` object.", arg), call. = FALSE)
  }
  bootstrap
}

require_infer_bootstrap_joint <- function(joint, arg = "joint") {
  if (!inherits(joint, "so_infer_bootstrap_joint")) {
    stop(sprintf("`%s` must be a `so_infer_bootstrap_joint` object.", arg), call. = FALSE)
  }
  joint
}

require_infer_prepared_fe_ols <- function(prepared, arg = "prepared") {
  if (!inherits(prepared, "so_infer_prepared_fe_ols")) {
    stop(sprintf("`%s` must be a `so_infer_prepared_fe_ols` object.", arg), call. = FALSE)
  }
  prepared
}

require_infer_posterior <- function(posterior, arg = "posterior") {
  if (!inherits(posterior, "so_infer_posterior")) {
    stop(sprintf("`%s` must be a `so_infer_posterior` object.", arg), call. = FALSE)
  }
  posterior
}

require_infer_sample <- function(sample, arg = "sample") {
  if (!inherits(sample, "so_infer_sample")) {
    stop(sprintf("`%s` must be a `so_infer_sample` object.", arg), call. = FALSE)
  }
  sample
}

require_infer_estimate <- function(estimate, arg = "estimate") {
  if (!inherits(estimate, "so_infer_estimate")) {
    stop(sprintf("`%s` must be a `so_infer_estimate` object.", arg), call. = FALSE)
  }
  estimate
}

require_infer_estimate_vec <- function(estimate_vec, arg = "estimate_vec") {
  if (!inherits(estimate_vec, "so_infer_estimate_vec")) {
    stop(sprintf("`%s` must be a `so_infer_estimate_vec` object.", arg), call. = FALSE)
  }
  estimate_vec
}

require_infer_stage <- function(stage, arg = "stage") {
  if (!inherits(stage, "so_infer_ols_stage") && !inherits(stage, "so_infer_logit_stage")) {
    stop(
      sprintf("`%s` must be a `so_infer_ols_stage` or `so_infer_logit_stage` object.", arg),
      call. = FALSE
    )
  }
  stage
}

require_infer_generated <- function(predicted, arg = "predicted") {
  if (!inherits(predicted, "so_infer_generated")) {
    stop(sprintf("`%s` must be a `so_infer_generated` object.", arg), call. = FALSE)
  }
  predicted
}

require_pos_1based_int <- function(x, name = "term_index") {
  if (!is_strict_scalar_num(x) || is.na(x) || !is.finite(x) ||
      x != trunc(x) || x < 1 || x > .Machine$integer.max) {
    stop(sprintf("`%s` must be a 1-based positive integer.", name), call. = FALSE)
  }
  as.integer(x)
}

ensure_strict_real_vec <- function(x, name = "x") {
  if (is.object(x) || is.factor(x) || is.logical(x) || is.character(x) ||
      is.list(x) || (!is.null(dim(x)) && length(dim(x)) > 1L)) {
    stop(
      sprintf(
        "`%s` must be an unclassed 1D numeric vector (not S3 object, factor, logical, character, or multi-dimensional array).",
        name
      ),
      call. = FALSE
    )
  }
  if (is.double(x)) {
    return(x)
  }
  if (is.integer(x)) {
    if (anyNA(x)) {
      stop(sprintf("Missing value (NA_integer_) in integer `%s`.", name), call. = FALSE)
    }
    return(as.double(x))
  }
  stop(sprintf("`%s` must be an unclassed 1D numeric vector.", name), call. = FALSE)
}

ensure_strict_real_matrix <- function(x, name = "x") {
  if (!is.matrix(x) || is.object(x) || is.factor(x) || is.logical(x) || is.character(x)) {
    stop(sprintf("`%s` must be an unclassed 2D numeric matrix.", name), call. = FALSE)
  }
  if (is.double(x)) {
    return(x)
  }
  if (is.integer(x)) {
    if (anyNA(x)) {
      stop(sprintf("Missing value (NA_integer_) in integer matrix `%s`.", name), call. = FALSE)
    }
    out <- as.double(x)
    dim(out) <- dim(x)
    return(out)
  }
  stop(sprintf("`%s` must be an unclassed 2D numeric matrix.", name), call. = FALSE)
}

ensure_strict_design_matrix <- function(x, name = "x") {
  if (is.matrix(x)) {
    return(ensure_strict_real_matrix(x, name))
  }
  vec <- ensure_strict_real_vec(x, name)
  matrix(vec, ncol = 1L)
}

require_strict_scalar_bool <- function(x, name) {
  if (is.object(x) || !is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be a non-missing length-1 logical scalar.", name), call. = FALSE)
  }
  x
}

is_strict_scalar_num <- function(x) {
  !is.object(x) && is.numeric(x) && !is.logical(x) && length(x) == 1L &&
    (is.null(dim(x)) || length(dim(x)) == 1L)
}

require_strict_scalar_num <- function(x, name) {
  if (!is_strict_scalar_num(x)) {
    stop(sprintf("`%s` must be an unclassed length-1 numeric scalar.", name), call. = FALSE)
  }
  as.double(x)
}

require_scalar_string <- function(x, name) {
  if (is.object(x) || !is.character(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be an unclassed non-missing length-1 character string.", name), call. = FALSE)
  }
  x
}

slice_r_table_rows <- function(tbl, idx) {
  out <- lapply(tbl, function(col) col[idx])
  names(out) <- names(tbl)
  out
}

resolve_infer_table <- function(sample, data = NULL, unit = NULL) {
  if (!is.null(data)) {
    tbl <- as_so_table(data)
    ucol <- if (!is.null(unit)) require_scalar_string(unit, "unit") else sample$.unit
    if (is.null(ucol)) {
      stop(
        "Table-backed estimation requires a `unit` column name to verify ID alignment.",
        call. = FALSE
      )
    }
    return(list(table = tbl, unit = ucol))
  }
  if (is.null(sample$.data)) {
    stop(
      "Sample has no attached table; pass `data` explicitly or construct via `so$infer$sample(data, unit)`.",
      call. = FALSE
    )
  }
  ucol <- if (!is.null(unit)) require_scalar_string(unit, "unit") else sample$.unit
  if (is.null(ucol)) {
    stop("Sample has no `unit` column name; pass `unit` explicitly.", call. = FALSE)
  }
  tbl <- if (!is.null(sample$.row_subset)) {
    slice_r_table_rows(sample$.data, sample$.row_subset)
  } else {
    sample$.data
  }
  list(table = tbl, unit = ucol)
}

split_where_arg <- function(where) {
  if (is.null(where)) {
    return(list(col = NULL, mask = NULL))
  }
  if (is.character(where) && length(where) == 1L && !is.na(where)) {
    return(list(col = where, mask = NULL))
  }
  list(col = NULL, mask = where)
}

#' Create a Table-Backed Root Sample for Composable Inference (`so-infer`)
#'
#' Interns unique non-missing integer unit IDs (and optional one-way cluster IDs
#' and integer time axis) into a Rust-owned root [`so_infer_sample`] handle while
#' retaining `data` only for leaf extraction. Extracted estimates hold purely
#' Rust-owned state and remain valid after `data` and the sample handle are
#' removed.
#'
#' @param data A tabular object accepted by [as_so_table()].
#' @param unit Character name of the unique integer unit ID column in `data`.
#' @param cluster Optional character name of the one-way integer cluster ID
#'   column in `data`.
#' @param time Optional character name of the integer time axis column in `data`
#'   (required for `"hac"`, `"driscoll_kraay"`, and time-block resampling).
#' @returns An S3 object of class `"so_infer_sample"`.
#' @export
so_infer_sample <- function(
  data,
  unit,
  cluster = NULL,
  time = NULL,
  second_cluster = NULL
) {
  tbl <- as_so_table(data)
  ucol <- require_scalar_string(unit, "unit")
  ccol <- if (!is.null(cluster)) require_scalar_string(cluster, "cluster") else NULL
  tcol <- if (!is.null(time)) require_scalar_string(time, "time") else NULL
  scol <- if (!is.null(second_cluster)) require_scalar_string(second_cluster, "second_cluster") else NULL
  handle <- InferSampleHandle$new_from_table(tbl, ucol, ccol, tcol, scol)
  wrap_infer_sample(handle, data = tbl, unit = ucol, row_subset = NULL)
}

#' Create an Array-Only Root Sample from Integer Unit IDs (`so-infer`)
#'
#' Constructs a root [`so_infer_sample`] handle directly from unique non-missing
#' integer unit IDs, optional one-way cluster IDs, optional integer time axis
#' IDs, and optional second-axis cluster IDs (for `"two_way_cluster"`) without
#' attaching a table.
#'
#' @param unit_ids Non-missing integer vector of unique root unit IDs.
#' @param cluster_ids Optional non-missing integer vector of one-way cluster IDs
#'   aligned with `unit_ids`.
#' @param time_ids Optional non-missing integer vector of time axis IDs aligned
#'   with `unit_ids` (required for `"hac"`, `"driscoll_kraay"`, and time-block
#'   resampling).
#' @param second_cluster_ids Optional non-missing integer vector of second-axis
#'   cluster IDs aligned with `unit_ids` (required for `"two_way_cluster"`).
#' @returns An S3 object of class `"so_infer_sample"`.
#' @export
so_infer_sample_from_ids <- function(
  unit_ids,
  cluster_ids = NULL,
  time_ids = NULL,
  second_cluster_ids = NULL
) {
  handle <- InferSampleHandle$new_from_ids(unit_ids, cluster_ids, time_ids, second_cluster_ids)
  wrap_infer_sample(handle, data = NULL, unit = NULL, row_subset = NULL)
}

#' Select and Reorder Units from a Root Sample (`so-infer`)
#'
#' Derives a child [`so_infer_sample`] aligned to the explicit unique `ids` in
#' input order. When `data` is supplied, validates `data[[unit]]` immediately
#' via `Rows::verify_table_ids`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param ids Non-missing integer vector of unique known root unit IDs.
#' @param data Optional tabular object aligned with `ids`.
#' @param unit Optional unit ID column name (defaults to `sample`'s unit column).
#' @returns A child `"so_infer_sample"` object sharing the same root identity.
#' @export
so_infer_select <- function(sample, ids, data = NULL, unit = NULL) {
  require_infer_sample(sample)
  child_handle <- sample$.handle$select_ids(ids)

  if (!is.null(data)) {
    tbl <- as_so_table(data)
    ucol <- if (!is.null(unit)) require_scalar_string(unit, "unit") else sample$.unit
    if (is.null(ucol)) {
      stop("`so_infer_select(..., data = ...)` requires a `unit` column name.", call. = FALSE)
    }
    child_handle$verify_table_ids(tbl, ucol)
    return(wrap_infer_sample(child_handle, data = tbl, unit = ucol, row_subset = NULL))
  }

  if (!is.null(sample$.data) && !is.null(sample$.unit)) {
    ucol <- sample$.unit
    base_ids <- sample$.data[[ucol]]
    if (anyDuplicated(base_ids)) {
      stop(sprintf("Duplicate unit ID detected in attached column `%s`.", ucol), call. = FALSE)
    }
    pos <- match(as.double(ids), as.double(base_ids))
    if (!anyNA(pos)) {
      return(wrap_infer_sample(child_handle, data = sample$.data, unit = ucol, row_subset = pos))
    }
  }
  wrap_infer_sample(child_handle, data = NULL, unit = sample$.unit, row_subset = NULL)
}

#' Filter a Sample Selection by a Strict Logical Mask (`so-infer`)
#'
#' Composes a non-missing logical filter onto an existing [`so_infer_sample`].
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param mask Either a non-missing logical vector of length equal to the current
#'   selection, or the character name of a non-missing logical column in the
#'   attached table.
#' @returns A filtered `"so_infer_sample"` object sharing the same root identity.
#' @export
so_infer_filter <- function(sample, mask) {
  require_infer_sample(sample)
  if (is.character(mask) && length(mask) == 1L && !is.na(mask)) {
    resolved <- resolve_infer_table(sample)
    sample$.handle$verify_table_ids(resolved$table, resolved$unit)
    if (!(mask %in% names(resolved$table))) {
      stop(sprintf("Filter column `%s` not found in attached table.", mask), call. = FALSE)
    }
    bool_mask <- resolved$table[[mask]]
  } else {
    bool_mask <- mask
  }
  child_handle <- sample$.handle$filter_mask(bool_mask)
  child_subset <- NULL
  if (!is.null(sample$.data)) {
    kept_local <- which(bool_mask)
    child_subset <- if (is.null(sample$.row_subset)) {
      kept_local
    } else {
      sample$.row_subset[kept_local]
    }
  }
  wrap_infer_sample(
    child_handle,
    data = sample$.data,
    unit = sample$.unit,
    row_subset = child_subset
  )
}

#' Extract a Composable OLS Coefficient Estimate via Formula (`so-infer`)
#'
#' Reborrows the table owner (or `data`), verifies unit ID alignment via
#' `Rows::verify_table_ids`, fits full-rank OLS once in Rust (`MissingPolicy::Raise`),
#' and returns a self-contained `"so_infer_estimate"` handle.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param formula An R formula or formula string (first raw-numeric OLS subset).
#' @param term Exact character name of the target design column (e.g. `"t"` or
#'   `"(Intercept)"`).
#' @param data Optional tabular override aligned with `sample`.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_ols <- function(sample, formula, term, data = NULL, where = NULL, unit = NULL) {
  require_infer_sample(sample)
  f_str <- canonicalize_formula(formula)
  term_str <- require_scalar_string(term, "term")
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  est_handle <- sample$.handle$ols_formula(
    resolved$table,
    resolved$unit,
    f_str,
    term_str,
    w$col,
    w$mask
  )
  wrap_infer_estimate(est_handle)
}

#' Extract a Composable OLS Coefficient Estimate from Design Matrix and Response (`so-infer`)
#'
#' Fits full-rank OLS directly on column-major numeric matrix `x` and response `y`
#' aligned with `sample`, converting the 1-based R column index `term_index` at
#' the boundary.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param x Numeric design matrix (`m x p`) aligned with `sample`.
#' @param y Numeric response vector of length `m`.
#' @param term_index Positive 1-based integer column index into `x`.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_ols_xy <- function(sample, x, y, term_index) {
  require_infer_sample(sample)
  idx_1 <- require_pos_1based_int(term_index, "term_index")
  x_mat <- ensure_strict_real_matrix(x, "x")
  y_vec <- ensure_strict_real_vec(y, "y")
  est_handle <- sample$.handle$ols_xy(x_mat, y_vec, idx_1)
  wrap_infer_estimate(est_handle)
}

#' Extract a Composable Sample Mean Estimate from a Table Column (`so-infer`)
#'
#' Reborrows the table owner (or `data`), verifies unit ID alignment via
#' `Rows::verify_table_ids`, applies optional strict logical `where` filtering,
#' and returns a self-contained `"so_infer_estimate"` handle.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param column Character name of the numeric column to average.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param data Optional tabular override aligned with `sample`.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_mean <- function(sample, column, where = NULL, data = NULL, unit = NULL) {
  require_infer_sample(sample)
  col_str <- require_scalar_string(column, "column")
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  est_handle <- sample$.handle$mean_column(
    resolved$table,
    resolved$unit,
    col_str,
    w$col,
    w$mask
  )
  wrap_infer_estimate(est_handle)
}

#' Extract a Composable Sample Mean Estimate from a Numeric Vector (`so-infer`)
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param y Numeric vector aligned with `sample`.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_mean_values <- function(sample, y) {
  require_infer_sample(sample)
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_estimate(sample$.handle$mean_values(y_vec))
}

#' Estimate a Composable Hájek Weighted Mean (`so-infer`)
#'
#' Constructs a composable `"so_infer_estimate"` for the Hájek weighted sample
#' mean aligned to the active retained units of `sample`, delegating directly
#' to `so_infer::weighted_mean_estimate`. Supports `"analytic"`, `"sampling"`,
#' and `"uniform"` weights (refusing compressed `"frequency"` weights because
#' each `Sample` row represents an independent unit in HC0/CR0 reductions).
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param y Numeric response vector aligned with `sample`.
#' @param weights Optional non-negative numeric observation weights aligned with
#'   `sample`.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"sampling"`, or `"frequency"` (refused loudly).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"` (refused loudly).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_weighted_mean_estimate <- function(
  sample,
  y,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate")
) {
  require_infer_sample(sample)
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  y_vec <- ensure_strict_real_vec(y, "y")
  wt_vec <- if (is.null(weights)) NULL else ensure_strict_real_vec(weights, "weights")
  wrap_infer_estimate(sample$.handle$weighted_mean_values(y_vec, missing, wt_vec, wt))
}

#' Fit a First-Stage Full-Rank OLS Provider via Formula (`so-infer`)
#'
#' Fits an immutable first-stage OLS model in Rust (`MissingPolicy::Raise`)
#' after verifying unit ID alignment and optional selection-first `where`
#' filtering. The returned `"so_infer_ols_stage"` retains purely Rust-owned
#' state with zero R table references.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param formula An R formula or formula string (raw-numeric OLS subset).
#' @param data Optional tabular override aligned with `sample`.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_ols_stage"`.
#' @export
so_infer_fit_ols <- function(sample, formula, data = NULL, where = NULL, unit = NULL) {
  require_infer_sample(sample)
  f_str <- canonicalize_formula(formula)
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  stage_handle <- sample$.handle$fit_ols_formula(
    resolved$table,
    resolved$unit,
    f_str,
    w$col,
    w$mask
  )
  wrap_infer_ols_stage(stage_handle)
}

#' Fit a First-Stage Full-Rank OLS Provider from Matrix and Response (`so-infer`)
#'
#' Fits an immutable first-stage OLS model directly on column-major numeric
#' design matrix `x` and response vector `y` aligned with `sample`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param x Numeric design matrix (`m x p`) aligned with `sample`.
#' @param y Numeric response vector of length `m`.
#' @param label Descriptive stage label (default `"ols_stage"`).
#' @returns An S3 object of class `"so_infer_ols_stage"`.
#' @export
so_infer_fit_ols_xy <- function(sample, x, y, label = "ols_stage") {
  require_infer_sample(sample)
  lbl <- require_scalar_string(label, "label")
  x_mat <- ensure_strict_real_matrix(x, "x")
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_ols_stage(sample$.handle$fit_ols_xy(x_mat, y_vec, lbl))
}

#' Fit a First-Stage Canonical Bernoulli Logit Provider via Formula (`so-infer`)
#'
#' Fits an immutable unpenalized canonical Bernoulli logistic regression stage
#' via column-equilibrated damped QR-Newton in Rust after verifying unit ID
#' alignment and optional selection-first `where` filtering.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param formula An R formula or formula string with binary response (`0`/`1`).
#' @param data Optional tabular override aligned with `sample`.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_logit_stage"`.
#' @export
so_infer_fit_logit <- function(sample, formula, data = NULL, where = NULL, unit = NULL) {
  require_infer_sample(sample)
  f_str <- canonicalize_formula(formula)
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  stage_handle <- sample$.handle$fit_logit_formula(
    resolved$table,
    resolved$unit,
    f_str,
    w$col,
    w$mask
  )
  wrap_infer_logit_stage(stage_handle)
}

#' Fit a First-Stage Canonical Bernoulli Logit Provider from Matrix and Response (`so-infer`)
#'
#' Fits an immutable unpenalized canonical Bernoulli logistic regression stage
#' directly on column-major numeric design matrix `x` and binary response `y`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param x Numeric design matrix (`m x p`) aligned with `sample`.
#' @param y Binary numeric response vector (`0`/`1`) of length `m`.
#' @param label Descriptive stage label (default `"logit_stage"`).
#' @returns An S3 object of class `"so_infer_logit_stage"`.
#' @export
so_infer_fit_logit_xy <- function(sample, x, y, label = "logit_stage") {
  require_infer_sample(sample)
  lbl <- require_scalar_string(label, "label")
  x_mat <- ensure_strict_real_matrix(x, "x")
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_logit_stage(sample$.handle$fit_logit_xy(x_mat, y_vec, lbl))
}

#' Predict a Generated Column from a Fitted Stage and Design Matrix (`so-infer`)
#'
#' Generates predictions bound to the stage's reverse-mode first-order pullback
#' on `sample` for observed or counterfactual design matrix `x` without refitting.
#'
#' @param stage A `"so_infer_ols_stage"` or `"so_infer_logit_stage"` handle.
#' @param sample A `"so_infer_sample"` handle on the same root sample.
#' @param x Numeric design matrix (`m_eval x p`) aligned with `sample`.
#' @returns An S3 object of class `"so_infer_generated"`.
#' @export
so_infer_predict <- function(stage, sample, x) {
  require_infer_stage(stage)
  require_infer_sample(sample)
  x_mat <- ensure_strict_real_matrix(x, "x")
  wrap_infer_generated(stage$.handle$predict(sample$.handle, x_mat))
}

#' Predict a Generated Column from a Formula-Fitted Stage and Table (`so-infer`)
#'
#' Verifies unit ID alignment and projects strictly the stage's required
#' predictor columns on active rows, supporting counterfactual tables that omit
#' the Stage-1 response column.
#'
#' @param stage A formula-fitted `"so_infer_ols_stage"` or `"so_infer_logit_stage"`.
#' @param sample A `"so_infer_sample"` handle on the same root sample.
#' @param data Optional tabular override aligned with `sample` (e.g. counterfactual data).
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_generated"`.
#' @export
so_infer_predict_table <- function(stage, sample, data = NULL, where = NULL, unit = NULL) {
  require_infer_stage(stage)
  require_infer_sample(sample)
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  col_handle <- stage$.handle$predict_table(
    sample$.handle,
    resolved$table,
    resolved$unit,
    w$col,
    w$mask
  )
  wrap_infer_generated(col_handle)
}

#' Compute the Composable Mean of a Generated Column (`so-infer`)
#'
#' Propagates both evaluation-sample variation and Stage-1 parameter uncertainty
#' via reverse-mode adjoint pullback.
#'
#' @param predicted A `"so_infer_generated"` handle.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_mean_generated <- function(predicted) {
  require_infer_generated(predicted)
  wrap_infer_estimate(predicted$.handle$mean_generated())
}

#' Compute a Composable Residual Mean from a Generated Column and Table Column (`so-infer`)
#'
#' Evaluates `mean(table[[column]] - predicted)` propagating Stage-1 uncertainty
#' after verifying unit ID alignment, `where` filtering, and exact row-selection
#' match against `predicted`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param predicted A `"so_infer_generated"` handle matching the active selection.
#' @param column Character name of the numeric response column in the table.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param data Optional tabular override aligned with `sample`.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_residual_mean <- function(
  sample,
  predicted,
  column,
  where = NULL,
  data = NULL,
  unit = NULL
) {
  require_infer_sample(sample)
  require_infer_generated(predicted)
  col_str <- require_scalar_string(column, "column")
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  est_handle <- sample$.handle$residual_mean_column(
    predicted$.handle,
    resolved$table,
    resolved$unit,
    col_str,
    w$col,
    w$mask
  )
  wrap_infer_estimate(est_handle)
}

#' Compute a Composable Residual Mean from a Generated Column and Numeric Vector (`so-infer`)
#'
#' Evaluates `mean(y - predicted)` propagating upstream Stage-1 uncertainty.
#'
#' @param predicted A `"so_infer_generated"` handle.
#' @param y Numeric response vector aligned with `predicted`.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_residual_mean_values <- function(predicted, y) {
  require_infer_generated(predicted)
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_estimate(predicted$.handle$residual_mean_values(y_vec))
}

#' Fit Stage-2 OLS over Fixed and Generated Columns (`so-infer`)
#'
#' Fits full-rank OLS over a non-empty `list` of fixed 1D numeric vectors and/or
#' `"so_infer_generated"` objects aligned with `sample`, propagating upstream
#' first-order uncertainty for the 1-based `term_index` regressor.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param columns Non-empty `list` whose elements are 1D numeric vectors or
#'   `"so_infer_generated"` objects aligned with `sample`.
#' @param y Numeric response vector aligned with `sample`.
#' @param term_index Positive 1-based integer column index into `columns`.
#' @param label Optional descriptive leaf label (defaults to `"ols_columns[k]"`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_ols_columns <- function(sample, columns, y, term_index, label = NULL) {
  require_infer_sample(sample)
  if (!is.list(columns) || is.data.frame(columns) || inherits(columns, "so_infer_generated") ||
      length(columns) == 0L) {
    stop(
      "`columns` must be a non-empty list of 1D numeric vectors and/or `so_infer_generated` objects.",
      call. = FALSE
    )
  }
  idx_1 <- require_pos_1based_int(term_index, "term_index")
  lbl <- if (is.null(label)) {
    sprintf("ols_columns[%d]", idx_1)
  } else {
    require_scalar_string(label, "label")
  }
  y_vec <- ensure_strict_real_vec(y, "y")

  builder <- InferDesignColumnsHandle$new()
  for (j in seq_along(columns)) {
    item <- columns[[j]]
    if (inherits(item, "so_infer_generated")) {
      require_infer_generated(item)
      builder$push_generated(item$.handle)
    } else {
      col_vec <- ensure_strict_real_vec(item, sprintf("columns[[%d]]", j))
      builder$push_fixed(col_vec, as.integer(j))
    }
  }
  wrap_infer_estimate(sample$.handle$ols_columns(builder, y_vec, idx_1, lbl))
}

#' Construct a Custom Leaf Estimate from Signed Unit Contributions (`so-infer`)
#'
#' External extension entry point accepting already-scaled signed unit
#' contributions aligned to `sample`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param value Finite scalar point estimate.
#' @param signed Numeric vector of signed contributions aligned with `sample`.
#' @param label Descriptive leaf label (default `"custom"`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_from_contributions <- function(sample, value, signed, label = "custom") {
  require_infer_sample(sample)
  val <- require_strict_scalar_num(value, "value")
  lbl <- require_scalar_string(label, "label")
  c_vec <- ensure_strict_real_vec(signed, "signed")
  wrap_infer_estimate(sample$.handle$from_contributions(val, c_vec, lbl))
}

#' Compute Pointwise First-Order Normal Inference on an Estimate (`so-infer`)
#'
#' Requires an explicit variance design (`"hc0"`, `"cr0"`, `"hac"`, or
#' `"driscoll_kraay"`). Forwards all native fields verbatim without recomputing
#' test statistics, p-values, intervals, or diagnostics; absent optional fields
#' are returned as `NULL`.
#'
#' @param estimate A `"so_infer_estimate"` handle.
#' @param vcov Explicit variance design: `"hc0"`, `"cr0"`, `"hac"`, or
#'   `"driscoll_kraay"` (required).
#' @param alpha Two-sided significance level strictly inside `(0, 1)` (default `0.05`).
#' @param null Hypothesized two-sided point null (default `0.0`).
#' @param kernel Optional HAC kernel (`"bartlett"`, `"parzen"`, or
#'   `"quadratic_spectral"` / `"qs"`); valid only for `"hac"` / `"driscoll_kraay"`.
#' @param lags Optional non-negative integer lag truncation (`0L` matches HC0 /
#'   one-way time CR0); mutually exclusive with `bandwidth` and `auto`.
#' @param bandwidth Optional positive numeric continuous kernel bandwidth;
#'   mutually exclusive with `lags` and `auto`.
#' @param auto Optional automatic bandwidth selector (`"nw94"` /
#'   `"newey_west_1994"` or `"andrews"` / `"andrews_1991"`); mutually exclusive
#'   with `lags` and `bandwidth`.
#' @returns An S3 list of class `"so_infer_result"`.
#' @export
so_infer_infer <- function(
  estimate,
  vcov,
  alpha = 0.05,
  null = 0.0,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero"
) {
  require_infer_estimate(estimate)
  if (missing(vcov)) {
    stop(
      "`vcov` must be specified explicitly ('hc0', 'cr0', 'two_way_cluster', 'hac', or 'driscoll_kraay').",
      call. = FALSE
    )
  }
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  raw <- estimate$.handle$infer(vcov_str, a, h0, k_str, lags, bandwidth, auto_str, psd_str)
  class(raw) <- "so_infer_result"
  raw
}

#' Produce a Structured Audit Trail for an Estimate (`so-infer`)
#'
#' Shares exact validation and numerical refusal semantics with [so_infer_infer()]
#' without refitting or exposing raw IDs or outcome data. Retains a hidden native
#' handle so [so_infer_evidence()] converts it directly to an `EvidenceReport`
#' without recomputation.
#'
#' @param estimate A `"so_infer_estimate"` handle.
#' @param vcov Explicit variance design: `"hc0"`, `"cr0"`, `"two_way_cluster"`,
#'   `"hac"`, or `"driscoll_kraay"` (required).
#' @param alpha Two-sided significance level strictly inside `(0, 1)` (default `0.05`).
#' @param null Hypothesized two-sided point null (default `0.0`).
#' @param kernel Optional HAC kernel (`"bartlett"`, `"parzen"`, or
#'   `"quadratic_spectral"` / `"qs"`); valid only for `"hac"` / `"driscoll_kraay"`.
#' @param lags Optional non-negative integer lag truncation; mutually exclusive
#'   with `bandwidth` and `auto`.
#' @param bandwidth Optional positive numeric continuous kernel bandwidth;
#'   mutually exclusive with `lags` and `auto`.
#' @param auto Optional automatic bandwidth selector (`"nw94"` or `"andrews"`);
#'   mutually exclusive with `lags` and `bandwidth`.
#' @param psd_policy Two-way cluster PSD policy: `"clip_zero"` (default),
#'   `"raw_unclipped"`, or `"strict_reject"`.
#' @returns An S3 list of class `"so_infer_explanation"`.
#' @export
so_infer_explain <- function(
  estimate,
  vcov,
  alpha = 0.05,
  null = 0.0,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero"
) {
  require_infer_estimate(estimate)
  if (missing(vcov)) {
    stop(
      "`vcov` must be specified explicitly ('hc0', 'cr0', 'two_way_cluster', 'hac', or 'driscoll_kraay').",
      call. = FALSE
    )
  }
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  exp_handle <- estimate$.handle$explain(vcov_str, a, h0, k_str, lags, bandwidth, auto_str, psd_str)
  raw <- exp_handle$to_r()
  attr(raw, ".handle") <- exp_handle
  class(raw) <- "so_infer_explanation"
  raw
}

#' Extract a Composable Coefficient Estimate from a Fitted Stage (`so-infer`)
#'
#' Reuses a fitted `"so_infer_ols_stage"` or `"so_infer_logit_stage"` factorization
#' without refitting to extract the 1-based `col_index` coefficient estimate.
#'
#' @param stage A `"so_infer_ols_stage"` or `"so_infer_logit_stage"` handle.
#' @param col_index Positive 1-based integer column index into the stage design matrix.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_stage_coef <- function(stage, col_index) {
  require_infer_stage(stage)
  idx_1 <- require_pos_1based_int(col_index, "col_index")
  wrap_infer_estimate(stage$.handle$estimate_coef(idx_1))
}

#' Extract a Named Formula Term Estimate from a Fitted Stage (`so-infer`)
#'
#' Reuses a formula-fitted `"so_infer_ols_stage"` or `"so_infer_logit_stage"`
#' factorization without refitting to extract the named `term` coefficient
#' (including `"(Intercept)"`).
#'
#' @param stage A formula-fitted `"so_infer_ols_stage"` or `"so_infer_logit_stage"`.
#' @param term Exact character name of the target formula term.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_stage_term <- function(stage, term) {
  require_infer_stage(stage)
  term_str <- require_scalar_string(term, "term")
  wrap_infer_estimate(stage$.handle$estimate_term(term_str))
}

#' Extract a Linear Contrast Estimate from a Fitted Stage (`so-infer`)
#'
#' Extracts the composable scalar estimate `sum(contrast * coef(stage))` reusing
#' the fitted stage's retained factorization without refitting.
#'
#' @param stage A `"so_infer_ols_stage"` or `"so_infer_logit_stage"` handle.
#' @param contrast Unclassed 1D numeric contrast vector of length `n_features`.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_stage_contrast <- function(stage, contrast) {
  require_infer_stage(stage)
  c_vec <- ensure_strict_real_vec(contrast, "contrast")
  wrap_infer_estimate(stage$.handle$estimate_contrast(c_vec))
}

#' Batch-Infer Linear Contrasts from a Fitted Stage (`so-infer`)
#'
#' Evaluates a column-major `n_features x K` contrast matrix directly to a list
#' of `K` `"so_infer_result"` objects reusing the fitted stage's retained
#' factorization without refitting.
#'
#' @param stage A `"so_infer_ols_stage"` or `"so_infer_logit_stage"` handle.
#' @param contrasts Unclassed 2D numeric matrix of shape `n_features x K`.
#' @param vcov Variance design (`"hc0"`, `"cr0"`, `"hac"`, or `"driscoll_kraay"`;
#'   default `"hc0"`).
#' @param alpha Two-sided significance level strictly inside `(0, 1)` (default `0.05`).
#' @param null Hypothesized two-sided point null (default `0.0`).
#' @param kernel Optional HAC kernel (`"bartlett"`, `"parzen"`, or
#'   `"quadratic_spectral"` / `"qs"`).
#' @param lags Optional non-negative integer lag truncation.
#' @param bandwidth Optional positive numeric continuous kernel bandwidth.
#' @param auto Optional automatic bandwidth selector (`"nw94"` or `"andrews"`).
#' @returns A `list` of `"so_infer_result"` objects of length `ncol(contrasts)`.
#' @export
so_infer_stage_infer_contrasts <- function(
  stage,
  contrasts,
  vcov = "hc0",
  alpha = 0.05,
  null = 0.0,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero"
) {
  require_infer_stage(stage)
  c_mat <- ensure_strict_real_matrix(contrasts, "contrasts")
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  raw <- stage$.handle$infer_contrasts(c_mat, vcov_str, a, h0, k_str, lags, bandwidth, auto_str, psd_str)
  wrap_infer_result_list(raw)
}

#' Batch-Infer All Coefficients from a Fitted Stage (`so-infer`)
#'
#' Evaluates inference for all fitted coefficients of `stage` in a single pass
#' reusing its retained factorization without refitting. Named by design term
#' names when formula-fitted.
#'
#' @param stage A `"so_infer_ols_stage"` or `"so_infer_logit_stage"` handle.
#' @param vcov Variance design (`"hc0"`, `"cr0"`, `"two_way_cluster"`, `"hac"`,
#'   or `"driscoll_kraay"`; default `"hc0"`).
#' @param alpha Two-sided significance level strictly inside `(0, 1)` (default `0.05`).
#' @param null Hypothesized two-sided point null (default `0.0`).
#' @param kernel Optional HAC kernel (`"bartlett"`, `"parzen"`, or
#'   `"quadratic_spectral"` / `"qs"`).
#' @param lags Optional non-negative integer lag truncation.
#' @param bandwidth Optional positive numeric continuous kernel bandwidth.
#' @param auto Optional automatic bandwidth selector (`"nw94"` or `"andrews"`).
#' @param psd_policy Two-way cluster PSD policy (`"clip_zero"`, `"raw_unclipped"`,
#'   or `"strict_reject"`).
#' @returns A `list` of `"so_infer_result"` objects (named when formula-fitted).
#' @export
so_infer_stage_infer_coefs <- function(
  stage,
  vcov = "hc0",
  alpha = 0.05,
  null = 0.0,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero"
) {
  require_infer_stage(stage)
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  raw <- stage$.handle$infer_coefs(vcov_str, a, h0, k_str, lags, bandwidth, auto_str, psd_str)
  wrap_infer_result_list(raw)
}

#' Create a Nominal Resampling Plan for Paired Bootstrap Inference (`so-infer`)
#'
#' Binds a deterministic counter-keyed resampling plan with nominal identity to
#' `sample` so multiple bootstrap estimators evaluated under the same plan can
#' be composed algebraically across shared resampled worlds.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param scheme Resampling scheme: `"iid"`, `"cluster"`, `"moving_block"`,
#'   `"circular_block"`, `"stationary_block"`, `"panel_moving_block"`,
#'   `"panel_circular_block"`, or `"panel_stationary_block"` (default `"iid"`).
#' @param n_replicates Positive integer count of bootstrap replicates (default `1000L`).
#' @param seed Non-negative exact integer seed up to `2^53` (default `0`).
#' @param block_length Positive integer block length for `"moving_block"`,
#'   `"circular_block"`, `"panel_moving_block"`, and `"panel_circular_block"`.
#' @param avg_block_len Positive numeric expected block length for
#'   `"stationary_block"` and `"panel_stationary_block"`.
#' @returns An S3 object of class `"so_infer_resampling_plan"` (exposing
#'   `$n_time_periods()` for time-block and panel-time-block plans).
#' @export
so_infer_resampling_plan <- function(
  sample,
  scheme = "iid",
  n_replicates = 1000L,
  seed = 0,
  block_length = NULL,
  avg_block_len = NULL
) {
  require_infer_sample(sample)
  scheme_str <- require_scalar_string(scheme, "scheme")
  handle <- sample$.handle$resampling_plan(
    scheme_str,
    n_replicates,
    seed,
    block_length,
    avg_block_len
  )
  wrap_infer_resampling_plan(
    handle,
    data = sample$.data,
    unit = sample$.unit,
    row_subset = sample$.row_subset
  )
}

#' Bootstrap a Table Column Sample Mean under a Shared Resampling Plan (`so-infer`)
#'
#' Evaluates the paired bootstrap sample mean of `column` (optionally restricted
#' to subgroup `where`, tolerating out-of-subgroup missing values) on `plan`'s
#' shared resampled worlds.
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param column Character name of the numeric column to average.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param data Optional tabular override aligned with `plan`.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_mean <- function(plan, column, where = NULL, data = NULL, unit = NULL) {
  require_infer_resampling_plan(plan)
  col_str <- require_scalar_string(column, "column")
  resolved <- resolve_infer_table(plan, data = data, unit = unit)
  w <- split_where_arg(where)
  handle <- plan$.handle$mean_column(resolved$table, resolved$unit, col_str, w$col, w$mask)
  wrap_infer_bootstrap(handle)
}

#' Bootstrap a Numeric Vector Sample Mean under a Shared Resampling Plan (`so-infer`)
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param y Unclassed 1D numeric vector aligned with `plan`.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_mean_values <- function(plan, y) {
  require_infer_resampling_plan(plan)
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_bootstrap(plan$.handle$mean_values(y_vec))
}

#' Bootstrap a Table Column Sample Standard Deviation under a Resampling Plan (`so-infer`)
#'
#' Evaluates the paired bootstrap sample standard deviation (`ddof = 1`) of
#' `column` (optionally restricted to subgroup `where`) on `plan`'s shared
#' resampled worlds using replicate-local Sterbenz anchoring.
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param column Character name of the numeric column.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param data Optional tabular override aligned with `plan`.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_sd <- function(plan, column, where = NULL, data = NULL, unit = NULL) {
  require_infer_resampling_plan(plan)
  col_str <- require_scalar_string(column, "column")
  resolved <- resolve_infer_table(plan, data = data, unit = unit)
  w <- split_where_arg(where)
  handle <- plan$.handle$sd_column(resolved$table, resolved$unit, col_str, w$col, w$mask)
  wrap_infer_bootstrap(handle)
}

#' Bootstrap a Numeric Vector Sample Standard Deviation under a Resampling Plan (`so-infer`)
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param y Unclassed 1D numeric vector aligned with `plan`.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_sd_values <- function(plan, y) {
  require_infer_resampling_plan(plan)
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_bootstrap(plan$.handle$sd_values(y_vec))
}

#' Bootstrap an Annualized Sharpe Ratio from a Table Column (`so-infer`)
#'
#' Evaluates the paired block-bootstrap annualized Sharpe ratio of return column
#' `column` on a 1D time-block plan's shared resampled worlds.
#'
#' @param plan A 1D time-block `"so_infer_resampling_plan"` handle.
#' @param column Character name of the numeric return column.
#' @param risk_free Per-period risk-free rate (default `0.0`).
#' @param periods_per_year Positive annualization factor (default `1.0`).
#' @param where Optional logical selector (strict subsets are rejected because
#'   dropping intermediate dates breaks regular time spacing).
#' @param data Optional tabular override aligned with `plan`.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_sharpe <- function(
  plan,
  column,
  risk_free = 0.0,
  periods_per_year = 1.0,
  where = NULL,
  data = NULL,
  unit = NULL
) {
  require_infer_resampling_plan(plan)
  col_str <- require_scalar_string(column, "column")
  rf <- require_strict_scalar_num(risk_free, "risk_free")
  ppy <- require_strict_scalar_num(periods_per_year, "periods_per_year")
  resolved <- resolve_infer_table(plan, data = data, unit = unit)
  w <- split_where_arg(where)
  handle <- plan$.handle$sharpe_column(
    resolved$table,
    resolved$unit,
    col_str,
    rf,
    ppy,
    w$col,
    w$mask
  )
  wrap_infer_bootstrap(handle)
}

#' Bootstrap an Annualized Sharpe Ratio from a Numeric Returns Vector (`so-infer`)
#'
#' @param plan A 1D time-block `"so_infer_resampling_plan"` handle.
#' @param returns Unclassed 1D numeric returns vector aligned with `plan`.
#' @param risk_free Per-period risk-free rate (default `0.0`).
#' @param periods_per_year Positive annualization factor (default `1.0`).
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_sharpe_values <- function(
  plan,
  returns,
  risk_free = 0.0,
  periods_per_year = 1.0
) {
  require_infer_resampling_plan(plan)
  r_vec <- ensure_strict_real_vec(returns, "returns")
  rf <- require_strict_scalar_num(risk_free, "risk_free")
  ppy <- require_strict_scalar_num(periods_per_year, "periods_per_year")
  wrap_infer_bootstrap(plan$.handle$sharpe_values(r_vec, rf, ppy))
}

#' Bootstrap Lag-k Autocorrelation via Kuensch Blocks-of-Blocks from a Table Column (`so-infer`)
#'
#' Evaluates the paired block-bootstrap lag-`lag` autocorrelation of `column`
#' via Kuensch's Blocks-of-Blocks paired-lag estimator (eliminating concatenated
#' block-boundary stitch bias).
#'
#' @param plan A 1D time-block `"so_infer_resampling_plan"` handle.
#' @param column Character name of the numeric series column.
#' @param lag Positive integer lag (default `1L`).
#' @param where Optional logical selector (strict subsets are rejected because
#'   dropping intermediate dates destroys physical lag spacing).
#' @param data Optional tabular override aligned with `plan`.
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_acf <- function(
  plan,
  column,
  lag = 1L,
  where = NULL,
  data = NULL,
  unit = NULL
) {
  require_infer_resampling_plan(plan)
  col_str <- require_scalar_string(column, "column")
  resolved <- resolve_infer_table(plan, data = data, unit = unit)
  w <- split_where_arg(where)
  handle <- plan$.handle$acf_column(resolved$table, resolved$unit, col_str, lag, w$col, w$mask)
  wrap_infer_bootstrap(handle)
}

#' Bootstrap Lag-k Autocorrelation via Kuensch Blocks-of-Blocks from a Numeric Vector (`so-infer`)
#'
#' @param plan A 1D time-block `"so_infer_resampling_plan"` handle.
#' @param series Unclassed 1D numeric series aligned with `plan`.
#' @param lag Positive integer lag (default `1L`).
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_acf_values <- function(plan, series, lag = 1L) {
  require_infer_resampling_plan(plan)
  s_vec <- ensure_strict_real_vec(series, "series")
  wrap_infer_bootstrap(plan$.handle$acf_values(s_vec, lag))
}

#' Bootstrap a Full-Rank OLS Coefficient via Formula under a Resampling Plan (`so-infer`)
#'
#' Evaluates paired full-rank OLS across `plan`'s resampled worlds on the full
#' plan frame and extracts the paired `"so_infer_bootstrap"` handle for `term`.
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param formula An R formula or formula string.
#' @param term Exact character name of the target design column (e.g. `"t"` or
#'   `"(Intercept)"`).
#' @param data Optional tabular override aligned with `plan`.
#' @param where Optional logical selector (strict subsets are rejected; filter
#'   the sample via [so_infer_filter()] before building the plan).
#' @param unit Optional unit ID column name override.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_ols <- function(
  plan,
  formula,
  term,
  data = NULL,
  where = NULL,
  unit = NULL
) {
  require_infer_resampling_plan(plan)
  f_str <- canonicalize_formula(formula)
  term_str <- require_scalar_string(term, "term")
  resolved <- resolve_infer_table(plan, data = data, unit = unit)
  w <- split_where_arg(where)
  handle <- plan$.handle$ols_formula(
    resolved$table,
    resolved$unit,
    f_str,
    term_str,
    w$col,
    w$mask
  )
  wrap_infer_bootstrap(handle)
}

#' Bootstrap a Full-Rank OLS Coefficient from Matrix and Response (`so-infer`)
#'
#' Evaluates paired full-rank OLS on numeric design matrix `x` and response `y`
#' aligned with `plan`, extracting the 1-based `term_index` coefficient.
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param x Unclassed 2D numeric design matrix (`m x p`) aligned with `plan`.
#' @param y Unclassed 1D numeric response vector of length `m`.
#' @param term_index Positive 1-based integer column index into `x`.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_ols_xy <- function(plan, x, y, term_index) {
  require_infer_resampling_plan(plan)
  idx_1 <- require_pos_1based_int(term_index, "term_index")
  x_mat <- ensure_strict_real_matrix(x, "x")
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_bootstrap(plan$.handle$ols_xy(x_mat, y_vec, idx_1))
}

#' Compute a Confidence Interval for a Paired Bootstrap Estimate (`so-infer`)
#'
#' Returns a two-sided confidence interval (`list(lower, upper, level)`) under
#' `"bca"`, `"percentile"`, `"basic"`, `"normal"`, or `"normal_bias_corrected"`,
#' or `NULL` when the estimate status is `"degenerate"` or
#' `"unstable_denominator"`.
#'
#' @param bootstrap A `"so_infer_bootstrap"` handle.
#' @param method Bootstrap CI rule (`"bca"`, `"percentile"`, `"basic"`,
#'   `"normal"`, or `"normal_bias_corrected"`; default `"bca"`).
#' @param conf_level Two-sided confidence level strictly inside `(0, 1)`
#'   (default `0.95`).
#' @returns `NULL` or a named `list(lower, upper, level)`.
#' @export
so_infer_bootstrap_ci <- function(bootstrap, method = "bca", conf_level = 0.95) {
  require_infer_bootstrap(bootstrap)
  method_str <- require_scalar_string(method, "method")
  lvl <- require_strict_scalar_num(conf_level, "conf_level")
  bootstrap$.handle$ci(method_str, lvl)
}

#' Extract the Raw Bootstrap Replicate Vector (`so-infer`)
#'
#' Returns the numeric vector of `n_replicates` bootstrap draws stored inside
#' `bootstrap`.
#'
#' @param bootstrap A `"so_infer_bootstrap"` handle.
#' @returns A numeric vector of length `n_replicates`.
#' @export
so_infer_bootstrap_replicates <- function(bootstrap) {
  require_infer_bootstrap(bootstrap)
  bootstrap$.handle$replicates()
}

#' Fit a Composable DoubleML Partially Linear Regression Estimate (`so-infer`)
#'
#' Cross-fits a DoubleML PLR model aligned to `sample` (automatically using
#' cluster-grouped cross-fitting folds when `sample` carries clusters) and
#' returns a composable `"so_infer_estimate"` handle for 1-based treatment
#' column `target_col`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param y Unclassed 1D numeric outcome vector aligned with `sample`.
#' @param d Unclassed 1D numeric treatment vector or 2D treatment matrix (`m x p_d`).
#' @param x Unclassed 2D numeric confounder matrix (`m x p_x`) or 1D vector.
#' @param target_col Positive 1-based integer treatment column index into `d` (default `1L`).
#' @param ml_l Nuisance regressor for `E[Y|X]` (default `"ridge"`).
#' @param ml_m Nuisance regressor for `E[D|X]` (default `"ridge"`).
#' @param score Neyman-orthogonal PLR score: `"partialling_out"` (default) or `"iv_type"`.
#' @param n_folds Positive integer number of cross-fitting folds (default `5L`).
#' @param seed Non-negative exact integer seed up to `2^53` (default `42`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_dml_plr <- function(
  sample,
  y,
  d,
  x,
  target_col = 1L,
  ml_l = "ridge",
  ml_m = "ridge",
  score = "partialling_out",
  n_folds = 5L,
  seed = 42
) {
  require_infer_sample(sample)
  y_vec <- ensure_strict_real_vec(y, "y")
  d_mat <- ensure_strict_design_matrix(d, "d")
  x_mat <- ensure_strict_design_matrix(x, "x")
  idx_1 <- require_pos_1based_int(target_col, "target_col")
  ml_l_str <- require_scalar_string(ml_l, "ml_l")
  ml_m_str <- require_scalar_string(ml_m, "ml_m")
  score_str <- require_scalar_string(score, "score")
  handle <- sample$.handle$dml_plr(
    y_vec,
    d_mat,
    x_mat,
    idx_1,
    ml_l_str,
    ml_m_str,
    score_str,
    n_folds,
    seed
  )
  wrap_infer_estimate(handle)
}

#' Fit a Composable DoubleML Interactive Regression Model Estimate (`so-infer`)
#'
#' Cross-fits a DoubleML IRM (`"ate"` or `"atte"`) model aligned to `sample`
#' with cluster-grouped folds when clustered and exact ATTE treatment-probability
#' orthogonality, returning a composable `"so_infer_estimate"` handle.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param y Unclassed 1D numeric outcome vector aligned with `sample`.
#' @param d Unclassed 1D numeric binary treatment vector (`0`/`1`) aligned with `sample`.
#' @param x Unclassed 2D numeric confounder matrix (`m x p_x`) or 1D vector.
#' @param ml_g Nuisance outcome regressor (default `"ridge"`).
#' @param ml_m Nuisance propensity classifier (default `"logit"`).
#' @param score IRM estimand score: `"ate"` (default) or `"atte"`.
#' @param trim Propensity overlap trimming bound inside `(0, 0.5)` (default `0.01`).
#' @param n_folds Positive integer number of cross-fitting folds (default `5L`).
#' @param seed Non-negative exact integer seed up to `2^53` (default `42`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_dml_irm <- function(
  sample,
  y,
  d,
  x,
  ml_g = "ridge",
  ml_m = "logit",
  score = "ate",
  trim = 0.01,
  n_folds = 5L,
  seed = 42
) {
  require_infer_sample(sample)
  y_vec <- ensure_strict_real_vec(y, "y")
  d_vec <- ensure_strict_real_vec(d, "d")
  x_mat <- ensure_strict_design_matrix(x, "x")
  ml_g_str <- require_scalar_string(ml_g, "ml_g")
  ml_m_str <- require_scalar_string(ml_m, "ml_m")
  score_str <- require_scalar_string(score, "score")
  trim_val <- require_strict_scalar_num(trim, "trim")
  handle <- sample$.handle$dml_irm(
    y_vec,
    d_vec,
    x_mat,
    ml_g_str,
    ml_m_str,
    score_str,
    trim_val,
    n_folds,
    seed
  )
  wrap_infer_estimate(handle)
}

#' Fit a Composable Multi-Way HDFE Panel OLS Estimate via Formula (`so-infer`)
#'
#' Absorbs multi-way fixed effects specified in a `fixest`-style formula (e.g.
#' `y ~ x1 + x2 | firm + year`) verified against `sample`, enforcing Conley-Taber
#' cluster-variation guards and returning a composable `"so_infer_estimate"` for
#' `term`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param formula An R formula or formula string (e.g. `y ~ x1 + x2 | firm + year`).
#' @param term Exact character name of the target slope term.
#' @param data Optional tabular override aligned with `sample`.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param unit Optional unit ID column name override.
#' @param weights Optional non-negative numeric observation weights vector.
#' @param drop_singletons Logical; iteratively prune fixed-effect singletons? Default `TRUE`.
#' @param hdfe_tol Positive numeric CG demeaning tolerance (default `1e-10`).
#' @param hdfe_max_iter Positive integer maximum CG demeaning iterations (default `10000L`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_fe_ols <- function(
  sample,
  formula,
  term,
  data = NULL,
  where = NULL,
  unit = NULL,
  weights = NULL,
  drop_singletons = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L
) {
  require_infer_sample(sample)
  f_str <- canonicalize_formula(formula)
  term_str <- require_scalar_string(term, "term")
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  ds <- require_strict_scalar_bool(drop_singletons, "drop_singletons")
  tol_val <- require_strict_scalar_num(hdfe_tol, "hdfe_tol")
  handle <- sample$.handle$fe_ols_formula(
    resolved$table,
    resolved$unit,
    f_str,
    term_str,
    ds,
    tol_val,
    hdfe_max_iter,
    w$col,
    w$mask,
    wt_vec
  )
  wrap_infer_estimate(handle)
}

#' Fit a Composable Multi-Way HDFE Panel OLS Estimate from Arrays (`so-infer`)
#'
#' Direct matrix escape hatch for [so_infer_fe_ols()], converting 1-based
#' `target_col` at the R boundary.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param y Unclassed 1D numeric response vector aligned with `sample`.
#' @param x Unclassed 2D numeric design matrix (`m x p`) or 1D vector aligned with `sample`.
#' @param fe_groups A grouping vector or `list` of grouping vectors (or `NULL` / empty `list()`).
#' @param target_col Positive 1-based integer slope column index into `x` (default `1L`).
#' @param weights Optional non-negative numeric observation weights vector.
#' @param drop_singletons Logical; iteratively prune fixed-effect singletons? Default `TRUE`.
#' @param hdfe_tol Positive numeric CG demeaning tolerance (default `1e-10`).
#' @param hdfe_max_iter Positive integer maximum CG demeaning iterations (default `10000L`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_fe_ols_xy <- function(
  sample,
  y,
  x,
  fe_groups,
  target_col = 1L,
  weights = NULL,
  drop_singletons = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L
) {
  require_infer_sample(sample)
  y_vec <- ensure_strict_real_vec(y, "y")
  x_mat <- ensure_strict_design_matrix(x, "x")
  fe_list <- if (is.null(fe_groups)) {
    list()
  } else if (!is.list(fe_groups)) {
    list(fe_groups)
  } else {
    fe_groups
  }
  idx_1 <- require_pos_1based_int(target_col, "target_col")
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  ds <- require_strict_scalar_bool(drop_singletons, "drop_singletons")
  tol_val <- require_strict_scalar_num(hdfe_tol, "hdfe_tol")
  handle <- sample$.handle$fe_ols_xy(
    y_vec,
    x_mat,
    fe_list,
    idx_1,
    ds,
    tol_val,
    hdfe_max_iter,
    wt_vec
  )
  wrap_infer_estimate(handle)
}

#' Prepare a Reusable Multi-Way HDFE Panel OLS Design Handle (`so-infer`)
#'
#' Caches the demeaned regressor matrix and column-pivoted QR factorization of
#' `x` absorbed against `fe_groups` once on `sample`, allowing multiple outcomes
#' to be estimated without re-demeaning or re-factorizing `x` while propagating
#' exact cross-outcome SUR covariance under `"hc0"`, `"cr0"`, and
#' `"driscoll_kraay"`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param x Unclassed 2D numeric design matrix (`m x p`) or 1D vector aligned with `sample`.
#' @param fe_groups Optional grouping vector or `list` of grouping vectors (or `NULL` / empty `list()`).
#' @param weights Optional non-negative numeric observation weights vector.
#' @param drop_singletons Logical; iteratively prune fixed-effect singletons? Default `TRUE`.
#' @param hdfe_tol Positive numeric CG demeaning tolerance (default `1e-10`).
#' @param hdfe_max_iter Positive integer maximum CG demeaning iterations (default `10000L`).
#' @returns An S3 object of class `"so_infer_prepared_fe_ols"`.
#' @export
so_infer_prepare_fe_ols <- function(
  sample,
  x,
  fe_groups = NULL,
  weights = NULL,
  drop_singletons = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L
) {
  require_infer_sample(sample)
  x_mat <- ensure_strict_design_matrix(x, "x")
  fe_list <- if (is.null(fe_groups)) {
    NULL
  } else if (!is.list(fe_groups)) {
    list(fe_groups)
  } else {
    fe_groups
  }
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  ds <- require_strict_scalar_bool(drop_singletons, "drop_singletons")
  tol_val <- require_strict_scalar_num(hdfe_tol, "hdfe_tol")
  handle <- sample$.handle$prepare_fe_ols_xy(
    x_mat,
    ds,
    tol_val,
    hdfe_max_iter,
    fe_list,
    wt_vec
  )
  wrap_infer_prepared_fe_ols(handle)
}

#' Estimate One Outcome Column Using a Prepared HDFE Design (`so-infer`)
#'
#' Reuses a prepared `"so_infer_prepared_fe_ols"` handle to estimate a new
#' outcome vector `y` and return a composable `"so_infer_estimate"` for 1-based
#' slope column `target_col` without re-demeaning `x`.
#'
#' @param prepared A `"so_infer_prepared_fe_ols"` handle from [so_infer_prepare_fe_ols()].
#' @param y Unclassed 1D numeric response vector aligned with `prepared`.
#' @param target_col Positive 1-based integer slope column index (default `1L`).
#' @param weights Optional non-negative numeric weights vector proportional to prepared weights.
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_prepared_fe_ols_estimate <- function(
  prepared,
  y,
  target_col = 1L,
  weights = NULL
) {
  require_infer_prepared_fe_ols(prepared)
  y_vec <- ensure_strict_real_vec(y, "y")
  idx_1 <- require_pos_1based_int(target_col, "target_col")
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  wrap_infer_estimate(prepared$.handle$estimate_outcome(y_vec, idx_1, wt_vec))
}

#' Estimate All Slope Columns for an Outcome Using a Prepared HDFE Design (`so-infer`)
#'
#' Reuses a prepared `"so_infer_prepared_fe_ols"` handle to estimate all `p`
#' slope coefficients for `y` sharing a single `StageIdentity`.
#'
#' @param prepared A `"so_infer_prepared_fe_ols"` handle from [so_infer_prepare_fe_ols()].
#' @param y Unclassed 1D numeric response vector aligned with `prepared`.
#' @param weights Optional non-negative numeric weights vector proportional to prepared weights.
#' @returns A `list` of length `p` containing `"so_infer_estimate"` objects.
#' @export
so_infer_prepared_fe_ols_estimate_all <- function(prepared, y, weights = NULL) {
  require_infer_prepared_fe_ols(prepared)
  y_vec <- ensure_strict_real_vec(y, "y")
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  batch <- prepared$.handle$estimate_outcome_all(y_vec, wt_vec)
  n <- batch$len()
  lapply(seq_len(n), function(i) wrap_infer_estimate(batch$get(i)))
}

#' Bootstrap All OLS Coefficients Jointly from Matrix and Response (`so-infer`)
#'
#' Evaluates full-rank OLS across every replicate of `plan` and returns a
#' `"so_infer_bootstrap_joint"` handle preserving the full `(B x p)` replicate
#' matrix and delete-1 jackknife matrix for covariance matrices, standard errors,
#' components, and linear contrasts.
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param x Unclassed 2D numeric design matrix (`m x p`) aligned with `plan`.
#' @param y Unclassed 1D numeric response vector aligned with `plan`.
#' @returns An S3 object of class `"so_infer_bootstrap_joint"`.
#' @export
so_infer_bootstrap_ols_joint_xy <- function(plan, x, y) {
  require_infer_resampling_plan(plan)
  x_mat <- ensure_strict_real_matrix(x, "x")
  y_vec <- ensure_strict_real_vec(y, "y")
  wrap_infer_bootstrap_joint(plan$.handle$ols_joint_xy(x_mat, y_vec))
}

#' Construct a Multi-Parameter Bootstrap Joint Estimate from Replicates (`so-infer`)
#'
#' Builds a validated `"so_infer_bootstrap_joint"` handle bound to `plan` from a
#' length-`p` vector of point `estimates`, a `(B x p)` matrix of `replicates`,
#' an optional `(U x p)` matrix of delete-1 `jackknife_loo` values, and optional
#' parameter `col_names`.
#'
#' @param plan A `"so_infer_resampling_plan"` handle.
#' @param estimates Unclassed 1D numeric vector of length `p`.
#' @param replicates Unclassed 2D numeric matrix of shape `(n_replicates x p)`.
#' @param jackknife_loo Optional unclassed 2D numeric matrix of shape `(n_units x p)`.
#' @param col_names Optional character vector of length `p`.
#' @returns An S3 object of class `"so_infer_bootstrap_joint"`.
#' @export
so_infer_bootstrap_joint_from_replicates <- function(
  plan,
  estimates,
  replicates,
  jackknife_loo = NULL,
  col_names = NULL
) {
  require_infer_resampling_plan(plan)
  est_vec <- ensure_strict_real_vec(estimates, "estimates")
  rep_mat <- ensure_strict_real_matrix(replicates, "replicates")
  loo_mat <- if (!is.null(jackknife_loo)) {
    ensure_strict_real_matrix(jackknife_loo, "jackknife_loo")
  } else {
    NULL
  }
  if (!is.null(col_names) && (!is.character(col_names) || anyNA(col_names))) {
    stop("`col_names` must be a non-missing character vector or NULL.", call. = FALSE)
  }
  handle <- InferBootstrapJointEstimateHandle$from_replicates(
    plan$.handle,
    est_vec,
    rep_mat,
    loo_mat,
    col_names
  )
  wrap_infer_bootstrap_joint(handle)
}

#' Bootstrap Sample Covariance Matrix of a Joint Estimate (`so-infer`)
#'
#' Computes the symmetric `(p x p)` bootstrap sample covariance matrix (`ddof = 1`).
#'
#' @param joint A `"so_infer_bootstrap_joint"` handle.
#' @returns A numeric `(p x p)` covariance matrix.
#' @export
so_infer_bootstrap_joint_vcov <- function(joint) {
  require_infer_bootstrap_joint(joint)
  joint$.handle$vcov()
}

#' Per-Parameter Bootstrap Standard Errors of a Joint Estimate (`so-infer`)
#'
#' @param joint A `"so_infer_bootstrap_joint"` handle.
#' @returns A numeric vector of length `p`.
#' @export
so_infer_bootstrap_joint_std_errors <- function(joint) {
  require_infer_bootstrap_joint(joint)
  joint$.handle$std_errors()
}

#' Extract a Single Parameter Component from a Joint Bootstrap Estimate (`so-infer`)
#'
#' Extracts 1-based parameter `index` as a composable `"so_infer_bootstrap"`
#' handle bound to the exact same `ResamplingPlan`.
#'
#' @param joint A `"so_infer_bootstrap_joint"` handle.
#' @param index Positive 1-based integer parameter index (`1..p`).
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_joint_component <- function(joint, index) {
  require_infer_bootstrap_joint(joint)
  idx_1 <- require_pos_1based_int(index, "index")
  wrap_infer_bootstrap(joint$.handle$component(idx_1))
}

#' Evaluate a Linear Contrast of a Joint Bootstrap Estimate (`so-infer`)
#'
#' Evaluates `sum(weights * estimates)` as a composable `"so_infer_bootstrap"`
#' handle bound to the exact same `ResamplingPlan`.
#'
#' @param joint A `"so_infer_bootstrap_joint"` handle.
#' @param weights Unclassed 1D numeric contrast weight vector of length `p`.
#' @param label Optional scalar character label for the resulting bootstrap estimate.
#' @returns An S3 object of class `"so_infer_bootstrap"`.
#' @export
so_infer_bootstrap_joint_contrast <- function(joint, weights, label = NULL) {
  require_infer_bootstrap_joint(joint)
  w_vec <- ensure_strict_real_vec(weights, "weights")
  lbl <- if (!is.null(label)) require_scalar_string(label, "label") else NULL
  wrap_infer_bootstrap(joint$.handle$contrast(w_vec, lbl))
}

#' Split-Chain Basic Effective Sample Size (ESS) on a Draw Matrix (`so-infer`)
#'
#' Computes split-chain basic Effective Sample Size on a 2D
#' `(n_chains x n_draws)` numeric draw matrix (or a 1D single-chain vector).
#'
#' @param draws Unclassed 2D numeric matrix (`n_chains x n_draws`) or 1D numeric vector.
#' @returns Scalar numeric basic ESS.
#' @export
so_infer_ess_basic_matrix <- function(draws) {
  x <- if (is.matrix(draws)) {
    ensure_strict_real_matrix(draws, "draws")
  } else {
    ensure_strict_real_vec(draws, "draws")
  }
  rs_infer_ess_basic_matrix(x)
}

#' Lightweight 1D HAC Mean Test (`so-infer`)
#'
#' Tests `H0: mean(x) == 0` on a regularly-spaced 1D series `x` using
#' power-of-two equilibrated HAC kernels (`"bartlett"`, `"parzen"`,
#' `"quadratic_spectral"` / `"qs"`) and fixed or automatic bandwidth selection
#' (`"nw94"` default, or `"andrews"`).
#'
#' @param x Unclassed 1D numeric vector.
#' @param kernel Lag kernel: `"bartlett"` (default), `"parzen"`, or
#'   `"quadratic_spectral"` / `"qs"`.
#' @param lags Optional non-negative integer lag cutoff (mutually exclusive with
#'   `bandwidth` and `auto`).
#' @param bandwidth Optional positive real bandwidth (mutually exclusive with
#'   `lags` and `auto`).
#' @param auto Optional automatic bandwidth rule (`"nw94"` or `"andrews"`;
#'   defaults to `"nw94"` when all three of `lags`, `bandwidth`, `auto` are `NULL`).
#' @param small_sample_adjust Logical; scale long-run variance by `n / (n - 1)`
#'   (matching `sandwich::NeweyWest(..., adjust = TRUE)`)? Default `FALSE`.
#' @returns A named `list(mean, se, t_stat, p_value, long_run_variance, bandwidth, n)`.
#' @export
so_infer_hac_mean_test <- function(
  x,
  kernel = "bartlett",
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  small_sample_adjust = FALSE
) {
  x_vec <- ensure_strict_real_vec(x, "x")
  k_str <- require_scalar_string(kernel, "kernel")
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  ssa <- require_strict_scalar_bool(small_sample_adjust, "small_sample_adjust")
  rs_infer_hac_mean_test(x_vec, k_str, ssa, lags, bandwidth, auto_str)
}

#' Fit a Composable Cox Proportional Hazards Estimate from Arrays (`so-infer`)
#'
#' Fits an unpenalized right-censored Cox PH model (`"efron"` or `"breslow"`)
#' aligned to `sample` with exact Lin-Wei score residuals and returns a
#' composable `"so_infer_estimate"` (log-hazard-ratio scale) for 1-based
#' covariate `target_col`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param time Unclassed 1D numeric survival/censoring times aligned with `sample`.
#' @param event Event indicator vector (`0`/`1` numeric/integer or logical) aligned with `sample`.
#' @param x Unclassed 2D numeric covariate matrix (`m x p`) or 1D vector aligned with `sample`.
#' @param target_col Positive 1-based integer covariate column index into `x` (default `1L`).
#' @param ties Tie-handling method: `"efron"` (default) or `"breslow"`.
#' @param strata Optional stratification vector aligned with `sample`.
#' @param weights Optional non-negative numeric observation weights vector.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"`.
#' @param max_iter Positive integer maximum Newton iterations (default `100L`).
#' @param tol Positive numeric convergence tolerance (default `1e-9`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_cox_ph <- function(
  sample,
  time,
  event,
  x,
  target_col = 1L,
  ties = "efron",
  strata = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  max_iter = 100L,
  tol = 1e-9
) {
  require_infer_sample(sample)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  t_vec <- ensure_strict_real_vec(time, "time")
  x_mat <- ensure_strict_design_matrix(x, "x")
  idx_1 <- require_pos_1based_int(target_col, "target_col")
  ties_str <- require_scalar_string(ties, "ties")
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  tol_val <- require_strict_scalar_num(tol, "tol")
  handle <- sample$.handle$cox_ph_xy(
    t_vec,
    event,
    x_mat,
    idx_1,
    ties_str,
    max_iter,
    tol_val,
    strata,
    wt_vec,
    wt
  )
  wrap_infer_estimate(handle)
}

#' Fit a Composable Cox Proportional Hazards Estimate via Formula (`so-infer`)
#'
#' Fits an unpenalized right-censored Cox PH model (`"efron"` or `"breslow"`)
#' using a Wilkinson-Rogers RHS formula (e.g. `~ x1 + x2` or `"x1 + x2"`) and
#' explicit `duration_col` / `event_col` table columns verified against `sample`,
#' returning a composable `"so_infer_estimate"` for `term`.
#'
#' @param sample A `"so_infer_sample"` handle.
#' @param formula An R one-sided formula or RHS formula string (e.g. `~ age + rx`).
#' @param duration_col Character name of the duration/time column in the table.
#' @param event_col Character name of the event indicator column in the table.
#' @param term Exact character name of the target covariate term.
#' @param data Optional tabular override aligned with `sample`.
#' @param where Optional logical column name or non-missing logical mask vector.
#' @param unit Optional unit ID column name override.
#' @param ties Tie-handling method: `"efron"` (default) or `"breslow"`.
#' @param strata Optional stratification vector aligned with `sample`.
#' @param weights Optional non-negative numeric observation weights vector.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"`.
#' @param max_iter Positive integer maximum Newton iterations (default `100L`).
#' @param tol Positive numeric convergence tolerance (default `1e-9`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_cox_ph_formula <- function(
  sample,
  formula,
  duration_col,
  event_col,
  term,
  data = NULL,
  where = NULL,
  unit = NULL,
  ties = "efron",
  strata = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  max_iter = 100L,
  tol = 1e-9
) {
  require_infer_sample(sample)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  f_str <- canonicalize_formula(formula)
  dur_str <- require_scalar_string(duration_col, "duration_col")
  ev_str <- require_scalar_string(event_col, "event_col")
  term_str <- require_scalar_string(term, "term")
  ties_str <- require_scalar_string(ties, "ties")
  resolved <- resolve_infer_table(sample, data = data, unit = unit)
  w <- split_where_arg(where)
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  tol_val <- require_strict_scalar_num(tol, "tol")
  handle <- sample$.handle$cox_ph_formula(
    resolved$table,
    resolved$unit,
    f_str,
    dur_str,
    ev_str,
    term_str,
    ties_str,
    max_iter,
    tol_val,
    w$col,
    w$mask,
    strata,
    wt_vec,
    wt
  )
  wrap_infer_estimate(handle)
}

#' Fit a Composable Time-Varying (Andersen-Gill) Cox Estimate (`so-infer`)
#'
#' Fits an unpenalized counting-process `(start, stop, event)` Cox model
#' (`"efron"` or `"breslow"`), aggregates weighted episode Lin-Wei score
#' residuals onto unique root subjects in `sample` via `subject_ids`, and
#' returns a composable `"so_infer_estimate"` for 1-based covariate `target_col`.
#'
#' @param sample A `"so_infer_sample"` handle indexed by unique subject IDs.
#' @param start Unclassed 1D numeric episode start times.
#' @param stop Unclassed 1D numeric episode stop times (`stop > start`).
#' @param event Episode event indicator vector (`0`/`1` or logical).
#' @param x Unclassed 2D numeric episode covariate matrix (`n_ep x p`) or 1D vector.
#' @param subject_ids Non-missing integer subject ID vector mapping each episode
#'   row to a known unit ID in `sample`.
#' @param target_col Positive 1-based integer covariate column index into `x` (default `1L`).
#' @param ties Tie-handling method: `"efron"` (default) or `"breslow"`.
#' @param strata Optional episode stratification vector.
#' @param weights Optional non-negative numeric episode weights vector.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"`.
#' @param max_iter Positive integer maximum Newton iterations (default `100L`).
#' @param tol Positive numeric convergence tolerance (default `1e-9`).
#' @returns An S3 object of class `"so_infer_estimate"`.
#' @export
so_infer_cox_time_varying <- function(
  sample,
  start,
  stop,
  event,
  x,
  subject_ids,
  target_col = 1L,
  ties = "efron",
  strata = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  max_iter = 100L,
  tol = 1e-9
) {
  require_infer_sample(sample)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  s_vec <- ensure_strict_real_vec(start, "start")
  e_vec <- ensure_strict_real_vec(stop, "stop")
  x_mat <- ensure_strict_design_matrix(x, "x")
  idx_1 <- require_pos_1based_int(target_col, "target_col")
  ties_str <- require_scalar_string(ties, "ties")
  wt_vec <- if (!is.null(weights)) ensure_strict_real_vec(weights, "weights") else NULL
  tol_val <- require_strict_scalar_num(tol, "tol")
  handle <- sample$.handle$cox_time_varying(
    s_vec,
    e_vec,
    event,
    x_mat,
    subject_ids,
    idx_1,
    ties_str,
    max_iter,
    tol_val,
    strata,
    wt_vec,
    wt
  )
  wrap_infer_estimate(handle)
}

#' Extract a Composable Bayesian Posterior Estimate from InferenceData (`so-infer`)
#'
#' Bridges a `"so_bayes_idata"` MCMC or Laplace run into a composable 2D
#' `(n_chains, n_draws)` `"so_infer_posterior"` handle bound to the run's
#' nominal `PosteriorDrawPlan`, enabling draw-by-draw paired arithmetic via
#' [Ops.so_infer_posterior()] while preserving Markov chain geometry.
#'
#' @param idata A `"so_bayes_idata"` object from [so_sample_nuts()],
#'   [so_sample_hmc()], [so_fit_laplace()], [so_fit_advi()],
#'   [so_fit_pathfinder()], [so_sample_smc()], [so_bayes_lm()], or
#'   [so_bayes_logit()].
#' @param param Character name of the posterior parameter in `idata`.
#' @returns An S3 object of class `"so_infer_posterior"`.
#' @export
so_infer_posterior <- function(idata, param) {
  if (!inherits(idata, "so_bayes_idata")) {
    stop("`idata` must be a `so_bayes_idata` object.", call. = FALSE)
  }
  param_str <- require_scalar_string(param, "param")
  wrap_infer_posterior(InferPosteriorEstimateHandle$from_idata(idata$.handle, param_str))
}

#' Compute a Credible Interval for a Posterior Estimate (`so-infer`)
#'
#' Returns an equal-tailed (`"equal_tailed"`) or shortest contiguous HPD
#' (`"shortest_hpd"`) credible interval (`list(lower, upper, level)`), or `NULL`
#' when status is `"degenerate"` or `"unstable_denominator"`.
#'
#' @param posterior A `"so_infer_posterior"` handle.
#' @param kind Credible interval rule: `"equal_tailed"` (default) or
#'   `"shortest_hpd"`.
#' @param prob Posterior probability mass strictly inside `(0, 1)` (default `0.95`).
#' @returns `NULL` or a named `list(lower, upper, level)`.
#' @export
so_infer_posterior_ci <- function(posterior, kind = "equal_tailed", prob = 0.95) {
  require_infer_posterior(posterior)
  kind_str <- require_scalar_string(kind, "kind")
  p <- require_strict_scalar_num(prob, "prob")
  posterior$.handle$credible_interval(kind_str, p)
}

#' Extract the 2D Chain-by-Draw Matrix from a Posterior Estimate (`so-infer`)
#'
#' Returns an `n_chains x n_draws` column-major numeric R matrix preserving the
#' exact 2D chain geometry of `posterior`.
#'
#' @param posterior A `"so_infer_posterior"` handle.
#' @returns A numeric matrix with dimensions `c(n_chains, n_draws)`.
#' @export
so_infer_posterior_draws <- function(posterior) {
  require_infer_posterior(posterior)
  posterior$.handle$draws_matrix()
}

#' Summarize a Posterior Estimate with 2D Chain Diagnostics (`so-infer`)
#'
#' Computes posterior point/spread summaries alongside Vehtari et al. (2021)
#' split rank-normalized `r_hat`, `ess_bulk`, `ess_tail`, `mcse_mean`, and
#' `mcse_sd`. Absent or withheld diagnostics (e.g. `mcse_mean`/`mcse_sd` under
#' `"unstable_denominator"`, non-finite `r_hat` on constant chains, or
#' `n_draws < 4`) are returned as `NULL`.
#'
#' @param posterior A `"so_infer_posterior"` handle.
#' @returns A named `list(label, status, n_chains, n_draws, mean, median, sd,
#'   r_hat, ess_bulk, ess_tail, mcse_mean, mcse_sd)`.
#' @export
so_infer_posterior_summary <- function(posterior) {
  require_infer_posterior(posterior)
  posterior$.handle$summary()
}

evidence_for_estimate <- function(
  x,
  vcov,
  alpha = 0.05,
  null = 0.0,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero",
  format = "list"
) {
  if (missing(vcov)) {
    stop(
      "`vcov` must be specified explicitly ('hc0', 'cr0', 'two_way_cluster', 'hac', or 'driscoll_kraay').",
      call. = FALSE
    )
  }
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  if (format == "json") {
    return(x$.handle$evidence_json(vcov_str, a, h0, k_str, lags, bandwidth, auto_str, psd_str))
  }
  raw <- x$.handle$evidence_list(vcov_str, a, h0, k_str, lags, bandwidth, auto_str, psd_str)
  class(raw) <- "so_infer_evidence"
  raw
}

evidence_for_explanation <- function(x, format = "list") {
  h <- attr(x, ".handle")
  if (is.null(h)) {
    stop(
      "`x` is missing its native explanation handle; construct via `so_infer_explain()`.",
      call. = FALSE
    )
  }
  if (format == "json") {
    return(h$evidence_json())
  }
  raw <- h$evidence_list()
  class(raw) <- "so_infer_evidence"
  raw
}

evidence_for_bootstrap <- function(x, method = "bca", conf_level = 0.95, format = "list") {
  method_str <- require_scalar_string(method, "method")
  lvl <- require_strict_scalar_num(conf_level, "conf_level")
  if (format == "json") {
    return(x$.handle$evidence_json(method_str, lvl))
  }
  raw <- x$.handle$evidence_list(method_str, lvl)
  class(raw) <- "so_infer_evidence"
  raw
}

evidence_for_posterior <- function(x, kind = "equal_tailed", prob = 0.95, format = "list") {
  kind_str <- require_scalar_string(kind, "kind")
  p <- require_strict_scalar_num(prob, "prob")
  if (format == "json") {
    return(x$.handle$evidence_json(kind_str, p))
  }
  raw <- x$.handle$evidence_list(kind_str, p)
  class(raw) <- "so_infer_evidence"
  raw
}

#' Assemble a Structured Unified EvidenceReport (`so-infer`)
#'
#' Materializes a `schema_version == 1L` `EvidenceReport` separating
#' mechanically verified runtime checks (`verified_checks`) from untestable
#' statistical assumptions (`unverified_assumptions`) across all three
#' inference paradigms without exposing raw IDs or draw arrays.
#'
#' @param x An object of class `"so_infer_estimate"`, `"so_infer_explanation"`,
#'   `"so_infer_bootstrap"`, or `"so_infer_posterior"`.
#' @param ... Paradigm-specific arguments:
#'   - For `"so_infer_estimate"`: `vcov` (required), `alpha = 0.05`,
#'     `null = 0.0`, `kernel = NULL`, `lags = NULL`, `bandwidth = NULL`,
#'     `auto = NULL`.
#'   - For `"so_infer_explanation"`: none (uses the already-evaluated audit).
#'   - For `"so_infer_bootstrap"`: `method = "bca"`, `conf_level = 0.95`.
#'   - For `"so_infer_posterior"`: `kind = "equal_tailed"`, `prob = 0.95`.
#' @param format Output format: `"list"` (default, returns an S3
#'   `"so_infer_evidence"` named list) or `"json"` (returns a length-1 UTF-8
#'   JSON string matching Rust/Python wire output).
#' @returns An S3 list of class `"so_infer_evidence"` when `format = "list"`,
#'   or a length-1 character JSON string when `format = "json"`.
#' @export
so_infer_evidence <- function(x, ..., format = c("list", "json")) {
  fmt <- match.arg(format)
  if (inherits(x, "so_infer_estimate")) {
    return(evidence_for_estimate(x, ..., format = fmt))
  }
  if (inherits(x, "so_infer_explanation")) {
    return(evidence_for_explanation(x, ..., format = fmt))
  }
  if (inherits(x, "so_infer_bootstrap")) {
    return(evidence_for_bootstrap(x, ..., format = fmt))
  }
  if (inherits(x, "so_infer_posterior")) {
    return(evidence_for_posterior(x, ..., format = fmt))
  }
  stop(
    "`x` must be a `so_infer_estimate`, `so_infer_explanation`, `so_infer_bootstrap`, or `so_infer_posterior` object.",
    call. = FALSE
  )
}

#' Arithmetic Group Generic for Composable Estimates (`so-infer`)
#'
#' Forwards unary (`+`, `-`) and binary (`+`, `-`, `*`, `/`) arithmetic between
#' `so_infer_estimate` objects on the same root sample and/or length-1 numeric
#' constants (including reverse scalar forms `k - e` and `k / e`) directly to the
#' native Rust `so-infer` kernel.
#'
#' @param e1 Left operand (`so_infer_estimate` or length-1 numeric scalar).
#' @param e2 Optional right operand (`so_infer_estimate` or length-1 numeric scalar).
#' @returns A new `"so_infer_estimate"` handle.
#' @export
Ops.so_infer_estimate <- function(e1, e2) {
  op <- .Generic
  if (missing(e2)) {
    if (op == "-") {
      return(wrap_infer_estimate(e1$.handle$neg()))
    }
    if (op == "+") {
      return(e1)
    }
    stop(sprintf("Unsupported unary operator '%s' for `so_infer_estimate`.", op), call. = FALSE)
  }

  if (!(op %in% c("+", "-", "*", "/"))) {
    stop(sprintf("Unsupported operator '%s' for `so_infer_estimate`.", op), call. = FALSE)
  }

  lhs_is_est <- inherits(e1, "so_infer_estimate")
  rhs_is_est <- inherits(e2, "so_infer_estimate")

  if (lhs_is_est && rhs_is_est) {
    res <- switch(
      op,
      "+" = e1$.handle$add(e2$.handle),
      "-" = e1$.handle$sub(e2$.handle),
      "*" = e1$.handle$mul(e2$.handle),
      "/" = e1$.handle$div(e2$.handle)
    )
    return(wrap_infer_estimate(res))
  }

  if (lhs_is_est) {
    k <- require_strict_scalar_num(e2, "rhs")
    res <- switch(
      op,
      "+" = e1$.handle$add_const(k),
      "-" = e1$.handle$sub_const(k),
      "*" = e1$.handle$mul_const(k),
      "/" = e1$.handle$div_const(k)
    )
    return(wrap_infer_estimate(res))
  }

  if (rhs_is_est) {
    k <- require_strict_scalar_num(e1, "lhs")
    res <- switch(
      op,
      "+" = e2$.handle$add_const(k),
      "-" = e2$.handle$rsub_const(k),
      "*" = e2$.handle$mul_const(k),
      "/" = e2$.handle$rdiv_const(k)
    )
    return(wrap_infer_estimate(res))
  }

  stop("Invalid operands for `Ops.so_infer_estimate`.", call. = FALSE)
}

#' Arithmetic Group Generic for Paired Bootstrap Estimates (`so-infer`)
#'
#' Forwards unary (`+`, `-`) and binary (`+`, `-`, `*`, `/`) arithmetic between
#' `so_infer_bootstrap` objects sharing the exact same nominal `ResamplingPlan`
#' and/or length-1 numeric constants (including reverse scalar forms `k - b` and
#' `k / b`) directly to the native Rust `so-infer` kernel.
#'
#' @param e1 Left operand (`so_infer_bootstrap` or length-1 numeric scalar).
#' @param e2 Optional right operand (`so_infer_bootstrap` or length-1 numeric scalar).
#' @returns A new `"so_infer_bootstrap"` handle.
#' @export
Ops.so_infer_bootstrap <- function(e1, e2) {
  op <- .Generic
  if (missing(e2)) {
    if (op == "-") {
      return(wrap_infer_bootstrap(e1$.handle$neg()))
    }
    if (op == "+") {
      return(e1)
    }
    stop(sprintf("Unsupported unary operator '%s' for `so_infer_bootstrap`.", op), call. = FALSE)
  }

  if (!(op %in% c("+", "-", "*", "/"))) {
    stop(sprintf("Unsupported operator '%s' for `so_infer_bootstrap`.", op), call. = FALSE)
  }

  lhs_is_boot <- inherits(e1, "so_infer_bootstrap")
  rhs_is_boot <- inherits(e2, "so_infer_bootstrap")

  if (lhs_is_boot && rhs_is_boot) {
    res <- switch(
      op,
      "+" = e1$.handle$add(e2$.handle),
      "-" = e1$.handle$sub(e2$.handle),
      "*" = e1$.handle$mul(e2$.handle),
      "/" = e1$.handle$div(e2$.handle)
    )
    return(wrap_infer_bootstrap(res))
  }

  if (lhs_is_boot) {
    k <- require_strict_scalar_num(e2, "rhs")
    res <- switch(
      op,
      "+" = e1$.handle$add_const(k),
      "-" = e1$.handle$sub_const(k),
      "*" = e1$.handle$mul_const(k),
      "/" = e1$.handle$div_const(k)
    )
    return(wrap_infer_bootstrap(res))
  }

  if (rhs_is_boot) {
    k <- require_strict_scalar_num(e1, "lhs")
    res <- switch(
      op,
      "+" = e2$.handle$add_const(k),
      "-" = e2$.handle$rsub_const(k),
      "*" = e2$.handle$mul_const(k),
      "/" = e2$.handle$rdiv_const(k)
    )
    return(wrap_infer_bootstrap(res))
  }

  stop("Invalid operands for `Ops.so_infer_bootstrap`.", call. = FALSE)
}

#' Arithmetic Group Generic for Paired Posterior Estimates (`so-infer`)
#'
#' Forwards unary (`+`, `-`) and binary (`+`, `-`, `*`, `/`) arithmetic between
#' `so_infer_posterior` objects sharing the exact same nominal joint MCMC run
#' (`PosteriorDrawPlan`) and/or length-1 numeric constants (including reverse
#' scalar forms `k - p` and `k / p`) directly to the native Rust `so-infer`
#' kernel while preserving 2D chain geometry.
#'
#' @param e1 Left operand (`so_infer_posterior` or length-1 numeric scalar).
#' @param e2 Optional right operand (`so_infer_posterior` or length-1 numeric scalar).
#' @returns A new `"so_infer_posterior"` handle.
#' @export
Ops.so_infer_posterior <- function(e1, e2) {
  op <- .Generic
  if (missing(e2)) {
    if (op == "-") {
      return(wrap_infer_posterior(e1$.handle$neg()))
    }
    if (op == "+") {
      return(e1)
    }
    stop(sprintf("Unsupported unary operator '%s' for `so_infer_posterior`.", op), call. = FALSE)
  }

  if (!(op %in% c("+", "-", "*", "/"))) {
    stop(sprintf("Unsupported operator '%s' for `so_infer_posterior`.", op), call. = FALSE)
  }

  lhs_is_post <- inherits(e1, "so_infer_posterior")
  rhs_is_post <- inherits(e2, "so_infer_posterior")

  if (lhs_is_post && rhs_is_post) {
    res <- switch(
      op,
      "+" = e1$.handle$add(e2$.handle),
      "-" = e1$.handle$sub(e2$.handle),
      "*" = e1$.handle$mul(e2$.handle),
      "/" = e1$.handle$div(e2$.handle)
    )
    return(wrap_infer_posterior(res))
  }

  if (lhs_is_post) {
    k <- require_strict_scalar_num(e2, "rhs")
    res <- switch(
      op,
      "+" = e1$.handle$add_const(k),
      "-" = e1$.handle$sub_const(k),
      "*" = e1$.handle$mul_const(k),
      "/" = e1$.handle$div_const(k)
    )
    return(wrap_infer_posterior(res))
  }

  if (rhs_is_post) {
    k <- require_strict_scalar_num(e1, "lhs")
    res <- switch(
      op,
      "+" = e2$.handle$add_const(k),
      "-" = e2$.handle$rsub_const(k),
      "*" = e2$.handle$mul_const(k),
      "/" = e2$.handle$rdiv_const(k)
    )
    return(wrap_infer_posterior(res))
  }

  stop("Invalid operands for `Ops.so_infer_posterior`.", call. = FALSE)
}

#' @export
print.so_infer_sample <- function(x, ...) {
  cl <- x$.handle$n_clusters()
  cl_str <- if (is.null(cl)) "none" else as.character(cl)
  ta_str <- if (isTRUE(x$.handle$has_time_axis())) "yes" else "none"
  cat(sprintf(
    "<so_infer_sample: n_root=%d, n_selected=%d, clusters=%s, time_axis=%s>\n",
    x$.handle$n_root(),
    x$.handle$n_selected(),
    cl_str,
    ta_str
  ))
  invisible(x)
}

#' @export
print.so_infer_estimate <- function(x, ...) {
  cat(sprintf(
    "<so_infer_estimate: label='%s', value=%s, support_len=%d>\n",
    x$.handle$label(),
    format(x$.handle$value(), digits = 12L),
    x$.handle$support_len()
  ))
  invisible(x)
}

#' @export
print.so_infer_result <- function(x, ...) {
  cat(sprintf(
    "StatOxide Inference [status=%s, vcov=%s, alpha=%g, null=%g]\n",
    x$status,
    x$vcov,
    x$alpha,
    x$null
  ))
  cat(sprintf("  estimate  : %s\n", format(x$estimate, digits = 12L)))
  if (!is.null(x$std_error)) {
    cat(sprintf("  std_error : %s\n", format(x$std_error, digits = 12L)))
  }
  if (!is.null(x$conf_int)) {
    cat(sprintf(
      "  conf_int  : [%s, %s] (level=%g)\n",
      format(x$conf_int$lower, digits = 12L),
      format(x$conf_int$upper, digits = 12L),
      x$conf_int$level
    ))
  }
  if (!is.null(x$statistic)) {
    cat(sprintf("  statistic : %s\n", format(x$statistic, digits = 12L)))
  }
  if (!is.null(x$p_value)) {
    cat(sprintf("  p_value   : %s\n", format(x$p_value, digits = 12L)))
  }
  if (length(x$diagnostics) > 0L) {
    cat("  diagnostics:\n")
    for (msg in x$diagnostics) {
      cat(sprintf("    - %s\n", msg))
    }
  }
  invisible(x)
}

#' @export
print.so_infer_explanation <- function(x, ...) {
  cat(sprintf(
    "StatOxide Explanation [label='%s', vcov=%s, n_root=%d, union_support=%d, leaves=%d]\n",
    x$label,
    x$vcov,
    x$n_root,
    x$union_support_len,
    length(x$leaves)
  ))
  if (length(x$diagnostics) > 0L) {
    cat("  diagnostics:\n")
    for (msg in x$diagnostics) {
      cat(sprintf("    - %s\n", msg))
    }
  }
  invisible(x)
}

#' @export
print.so_infer_ols_stage <- function(x, ...) {
  cat(sprintf(
    "<so_infer_ols_stage: label='%s', n_selected=%d, n_features=%d>\n",
    x$.handle$label(),
    x$.handle$n_selected(),
    x$.handle$n_features()
  ))
  invisible(x)
}

#' @export
print.so_infer_logit_stage <- function(x, ...) {
  cat(sprintf(
    "<so_infer_logit_stage: label='%s', n_selected=%d, n_features=%d>\n",
    x$.handle$label(),
    x$.handle$n_selected(),
    x$.handle$n_features()
  ))
  invisible(x)
}

#' @export
print.so_infer_generated <- function(x, ...) {
  cat(sprintf(
    "<so_infer_generated: label='%s', n_selected=%d, n_root=%d>\n",
    x$.handle$label(),
    x$.handle$n_selected(),
    x$.handle$n_root()
  ))
  invisible(x)
}

#' @export
print.so_infer_resampling_plan <- function(x, ...) {
  cl <- x$.handle$n_clusters()
  tp <- x$.handle$n_time_periods()
  cl_part <- if (is.null(cl)) "" else sprintf(", clusters=%d", cl)
  tp_part <- if (is.null(tp)) "" else sprintf(", time_periods=%d", tp)
  cat(sprintf(
    "<so_infer_resampling_plan: scheme='%s', n_units=%d, n_replicates=%d, seed=%.0f%s%s>\n",
    x$.handle$scheme(),
    x$.handle$n_units(),
    x$.handle$n_replicates(),
    x$.handle$seed(),
    cl_part,
    tp_part
  ))
  invisible(x)
}

#' @export
print.so_infer_bootstrap <- function(x, ...) {
  cat(sprintf(
    "<so_infer_bootstrap: label='%s', estimate=%s, std_error=%s, status=%s, n_replicates=%d>\n",
    x$.handle$label(),
    format(x$.handle$estimate(), digits = 12L),
    format(x$.handle$std_error(), digits = 12L),
    x$.handle$status(),
    x$.handle$n_replicates()
  ))
  invisible(x)
}

#' @export
print.so_infer_bootstrap_joint <- function(x, ...) {
  cat(sprintf(
    "<so_infer_bootstrap_joint: n_params=%d, n_replicates=%d>\n",
    x$.handle$n_params(),
    x$.handle$n_replicates()
  ))
  invisible(x)
}

#' @export
print.so_infer_prepared_fe_ols <- function(x, ...) {
  cat(sprintf(
    "<so_infer_prepared_fe_ols: n_obs_input=%d, n_obs=%d, n_features=%d, absorbed_dof=%d>\n",
    x$.handle$n_obs_input(),
    x$.handle$n_obs(),
    x$.handle$n_features(),
    x$.handle$absorbed_dof()
  ))
  invisible(x)
}

#' @export
print.so_infer_posterior <- function(x, ...) {
  cat(sprintf(
    "<so_infer_posterior: label='%s', status=%s, shape=(%d, %d), mean=%s, median=%s>\n",
    x$.handle$label(),
    x$.handle$status(),
    x$.handle$n_chains(),
    x$.handle$n_draws(),
    format(x$.handle$mean(), digits = 12L),
    format(x$.handle$median(), digits = 12L)
  ))
  invisible(x)
}

#' @export
print.so_infer_evidence <- function(x, ...) {
  cat(sprintf(
    "StatOxide EvidenceReport [v%d, paradigm=%s, label='%s']\n",
    x$schema_version,
    x$paradigm,
    x$label
  ))
  cat(sprintf("  estimate        : %s\n", format(x$estimate, digits = 12L)))
  if (!is.null(x$std_error_or_sd)) {
    cat(sprintf("  std_error_or_sd : %s\n", format(x$std_error_or_sd, digits = 12L)))
  }
  if (!is.null(x$interval)) {
    cat(sprintf(
      "  interval        : [%s, %s] (level=%g)\n",
      format(x$interval$lower, digits = 12L),
      format(x$interval$upper, digits = 12L),
      x$interval$level
    ))
  }
  cat(sprintf(
    "  checks          : %d verified, %d unverified assumptions\n",
    length(x$verified_checks),
    length(x$unverified_assumptions)
  ))
  if (length(x$diagnostics) > 0L) {
    cat("  diagnostics:\n")
    for (msg in x$diagnostics) {
      cat(sprintf("    - %s\n", msg))
    }
  }
  invisible(x)
}

#' @export
coef.so_infer_ols_stage <- function(object, ...) {
  object$.handle$coefficients()
}

#' @export
coef.so_infer_logit_stage <- function(object, ...) {
  object$.handle$coefficients()
}

# ============================================================================
# AutoInfer 2.0: EstimateVec, compare_inference, and RubinPool
# ============================================================================

#' Construct a Joint Vector of Composable Estimates (`so-infer`)
#'
#' Bundles one or more `"so_infer_estimate"` objects sharing the exact same
#' nominal root sample into a `"so_infer_estimate_vec"` handle supporting exact
#' joint covariance matrices (`vcov`), joint Wald chi-squared tests, linear
#' contrasts, and deterministic multiplier simultaneous sup-t confidence bands.
#'
#' @param estimates Non-empty `list` of `"so_infer_estimate"` objects.
#' @param names Optional character vector of coordinate names of length
#'   `length(estimates)`.
#' @returns An S3 object of class `"so_infer_estimate_vec"`.
#' @export
so_infer_estimate_vec <- function(estimates, names = NULL) {
  if (!is.list(estimates) || inherits(estimates, "so_infer_estimate") || length(estimates) == 0L) {
    stop("`estimates` must be a non-empty list of `so_infer_estimate` objects.", call. = FALSE)
  }
  builder <- InferEstimateVecBuilderHandle$new()
  for (i in seq_along(estimates)) {
    est <- require_infer_estimate(estimates[[i]], sprintf("estimates[[%d]]", i))
    builder$push(est$.handle)
  }
  ns <- as_opt_chr_vec(names, "names")
  wrap_infer_estimate_vec(builder$build(ns))
}

#' Compute the Joint Variance-Covariance Matrix of an EstimateVec (`so-infer`)
#'
#' @param estimate_vec A `"so_infer_estimate_vec"` handle.
#' @param vcov Variance design: `"hc0"` (default), `"cr0"`, `"two_way_cluster"`,
#'   `"hac"`, or `"driscoll_kraay"`.
#' @param kernel Optional HAC kernel.
#' @param lags Optional non-negative integer lag truncation.
#' @param bandwidth Optional positive continuous HAC bandwidth.
#' @param auto Optional automatic HAC bandwidth selector (`"nw94"` or `"andrews"`).
#' @param psd_policy Two-way cluster PSD policy (`"clip_zero"`, `"raw_unclipped"`,
#'   or `"strict_reject"`).
#' @param report Logical; if `TRUE`, return the full `JointVcovReport` list
#'   with PSD/HAC diagnostics instead of the bare matrix (default `FALSE`).
#' @returns A `k x k` numeric matrix (or named list when `report = TRUE`).
#' @export
so_infer_vcov <- function(
  estimate_vec,
  vcov = "hc0",
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero",
  report = FALSE
) {
  require_infer_estimate_vec(estimate_vec)
  vcov_str <- require_scalar_string(vcov, "vcov")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  if (isTRUE(report)) {
    return(estimate_vec$.handle$vcov_report(vcov_str, k_str, lags, bandwidth, auto_str, psd_str))
  }
  estimate_vec$.handle$vcov(vcov_str, k_str, lags, bandwidth, auto_str, psd_str)
}

#' Joint Asymptotic Chi-Squared Wald Test on an EstimateVec (`so-infer`)
#'
#' @param estimate_vec A `"so_infer_estimate_vec"` handle.
#' @param vcov Variance design (`"hc0"` default, `"cr0"`, `"two_way_cluster"`,
#'   `"hac"`, or `"driscoll_kraay"`).
#' @param null Optional scalar or length-`k` numeric null vector (default `0.0`).
#' @param alpha Significance level strictly inside `(0, 1)` (default `0.05`).
#' @param kernel Optional HAC kernel.
#' @param lags Optional non-negative integer lag truncation.
#' @param bandwidth Optional positive continuous HAC bandwidth.
#' @param auto Optional automatic HAC bandwidth selector.
#' @param psd_policy Two-way cluster PSD policy.
#' @returns Named list with `statistic`, `df`, `p_value`, `log_p_value`,
#'   `p_value_underflow`, `estimates`, `null`, `std_errors`, `vcov`, `status`,
#'   `alpha`, `vcov_kind`, `denominator_checks`, and `diagnostics`.
#' @export
so_infer_wald_test <- function(
  estimate_vec,
  vcov = "hc0",
  null = 0.0,
  alpha = 0.05,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero"
) {
  require_infer_estimate_vec(estimate_vec)
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  if (is_strict_scalar_num(null)) {
    null_scalar <- as.double(null)
    null_vec <- NULL
  } else {
    null_scalar <- 0.0
    null_vec <- ensure_strict_real_vec(null, "null")
  }
  estimate_vec$.handle$joint_wald(
    vcov_str,
    a,
    null_scalar,
    null_vec,
    k_str,
    lags,
    bandwidth,
    auto_str,
    psd_str
  )
}

#' Simultaneous Sup-t Confidence Bands on an EstimateVec (`so-infer`)
#'
#' @param estimate_vec A `"so_infer_estimate_vec"` handle.
#' @param vcov Variance design (`"hc0"` default).
#' @param alpha Family-wise significance level strictly in `(0, 1)` (default `0.05`).
#' @param null Scalar null value for FWER-adjusted p-values (default `0.0`).
#' @param n_draws Number of Gaussian multiplier draws (`>= 100L`, default `10000L`).
#' @param seed Deterministic integer RNG seed (default `42`).
#' @param kernel Optional HAC kernel.
#' @param lags Optional lag truncation.
#' @param bandwidth Optional continuous HAC bandwidth.
#' @param auto Optional automatic HAC bandwidth selector.
#' @param psd_policy Two-way cluster PSD policy.
#' @returns Named list with `names`, `estimates`, `std_errors`, `conf_int`,
#'   `half_widths`, `adj_p_values`, `crit_value`, `pointwise_crit_value`,
#'   `bonferroni_crit_value`, `correlation_rank`, `status`, `alpha`, `vcov`,
#'   `n_draws`, `seed`, `denominator_checks`, and `diagnostics`.
#' @export
so_infer_simultaneous_ci <- function(
  estimate_vec,
  vcov = "hc0",
  alpha = 0.05,
  null = 0.0,
  n_draws = 10000L,
  seed = 42,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero"
) {
  require_infer_estimate_vec(estimate_vec)
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  estimate_vec$.handle$simultaneous_ci(
    vcov_str,
    a,
    h0,
    n_draws,
    seed,
    k_str,
    lags,
    bandwidth,
    auto_str,
    psd_str
  )
}

#' Form a Linear Contrast Estimate from an EstimateVec (`so-infer`)
#'
#' @param estimate_vec A `"so_infer_estimate_vec"` handle.
#' @param weights Numeric vector of contrast weights of length `k`.
#' @param label Optional character label for the contrast.
#' @returns An S3 `"so_infer_estimate"` handle.
#' @export
so_infer_linear_contrast <- function(estimate_vec, weights, label = NULL) {
  require_infer_estimate_vec(estimate_vec)
  w_vec <- ensure_strict_real_vec(weights, "weights")
  lbl <- if (!is.null(label)) require_scalar_string(label, "label") else NULL
  wrap_infer_estimate(estimate_vec$.handle$linear_contrast(w_vec, lbl))
}

#' Apply a Matrix of Linear Contrasts to an EstimateVec (`so-infer`)
#'
#' @param estimate_vec A `"so_infer_estimate_vec"` handle.
#' @param contrast_mat Numeric `q x k` contrast matrix.
#' @param labels Optional character vector of length `q`.
#' @returns An S3 `"so_infer_estimate_vec"` handle of length `q`.
#' @export
so_infer_linear_contrasts <- function(estimate_vec, contrast_mat, labels = NULL) {
  require_infer_estimate_vec(estimate_vec)
  cm <- ensure_strict_real_matrix(contrast_mat, "contrast_mat")
  lbls <- as_opt_chr_vec(labels, "labels")
  wrap_infer_estimate_vec(estimate_vec$.handle$linear_contrasts(cm, lbls))
}

#' Evaluate Pointwise Inference Across All Coordinates of an EstimateVec (`so-infer`)
#'
#' @param estimate_vec A `"so_infer_estimate_vec"` handle.
#' @param vcov Variance design (`"hc0"` default).
#' @param alpha Significance level (default `0.05`).
#' @param null Scalar point null (default `0.0`).
#' @param kernel Optional HAC kernel.
#' @param lags Optional lag truncation.
#' @param bandwidth Optional continuous HAC bandwidth.
#' @param auto Optional automatic HAC bandwidth selector.
#' @param psd_policy Two-way cluster PSD policy.
#' @returns Named list of `"so_infer_result"` objects.
#' @export
so_infer_pointwise <- function(
  estimate_vec,
  vcov = "hc0",
  alpha = 0.05,
  null = 0.0,
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL,
  psd_policy = "clip_zero"
) {
  require_infer_estimate_vec(estimate_vec)
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  raw <- estimate_vec$.handle$infer_pointwise(
    vcov_str,
    a,
    h0,
    k_str,
    lags,
    bandwidth,
    auto_str,
    psd_str
  )
  wrap_infer_result_list(raw)
}

#' Compare Inference Across Multiple Variance Designs and Paradigms (`so-infer`)
#'
#' Evaluates `so_infer::compare_inference` (schema version 2) comparing two or
#' more first-order variance designs (plus optional paired bootstrap and/or
#' Bayesian posterior estimates) for the same estimand.
#'
#' @param estimate A `"so_infer_estimate"` handle.
#' @param vcovs Character vector or list of variance design specifications. Each
#'   element may be a string (e.g. `"hc0"`, `"cr0"`, `"two_way_cluster"`) or a
#'   named list `list(vcov = "hac", kernel = "bartlett", lags = 3L, ...)`.
#' @param alpha Significance level strictly in `(0, 1)` (default `0.05`).
#' @param null Scalar point null (default `0.0`).
#' @param psd_policy Default two-way cluster PSD policy (`"clip_zero"`).
#' @param bootstrap Optional `"so_infer_bootstrap"` handle to include.
#' @param bootstrap_ci_method Bootstrap CI method when `bootstrap` is supplied
#'   (default `"bca"`).
#' @param posterior Optional `"so_infer_posterior"` handle to include.
#' @param posterior_interval_kind Credible interval rule when `posterior` is
#'   supplied (default `"equal_tailed"`).
#' @param format Output format: `"list"` (default) or `"json"`.
#' @returns An S3 `"so_infer_comparison"` list (or JSON string when
#'   `format = "json"`).
#' @export
so_infer_compare <- function(
  estimate,
  vcovs = list(),
  alpha = 0.05,
  null = 0.0,
  psd_policy = "clip_zero",
  bootstrap = NULL,
  bootstrap_ci_method = "bca",
  posterior = NULL,
  posterior_interval_kind = "equal_tailed",
  format = c("list", "json")
) {
  require_infer_estimate(estimate)
  fmt <- match.arg(format)
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  default_psd <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL

  builder <- InferCompareBuilderHandle$new()
  specs <- if (is.character(vcovs)) as.list(vcovs) else vcovs
  if (!is.list(specs)) {
    stop("`vcovs` must be a character vector or list of vcov specifications.", call. = FALSE)
  }
  for (item in specs) {
    if (is.character(item) && length(item) == 1L && !is.na(item)) {
      builder$add_vcov(item, a, h0, NULL, NULL, NULL, NULL, default_psd)
    } else if (is.list(item) && !is.null(item$vcov)) {
      v_str <- require_scalar_string(item$vcov, "vcov")
      k_str <- if (!is.null(item$kernel)) require_scalar_string(item$kernel, "kernel") else NULL
      auto_str <- if (!is.null(item$auto)) require_scalar_string(item$auto, "auto") else NULL
      p_str <- if (!is.null(item$psd_policy)) require_scalar_string(item$psd_policy, "psd_policy") else default_psd
      builder$add_vcov(v_str, a, h0, k_str, item$lags, item$bandwidth, auto_str, p_str)
    } else {
      stop("Each entry in `vcovs` must be a vcov string or a list with a `vcov` element.", call. = FALSE)
    }
  }
  if (!is.null(bootstrap)) {
    require_infer_bootstrap(bootstrap)
    builder$set_bootstrap(bootstrap$.handle, require_scalar_string(bootstrap_ci_method, "bootstrap_ci_method"))
  }
  if (!is.null(posterior)) {
    require_infer_posterior(posterior)
    builder$set_posterior(posterior$.handle, require_scalar_string(posterior_interval_kind, "posterior_interval_kind"))
  }
  if (fmt == "json") {
    return(builder$compare_json(estimate$.handle))
  }
  raw <- builder$compare_list(estimate$.handle)
  class(raw) <- "so_infer_comparison"
  raw
}

#' Pool Scalar Multiple-Imputation Estimates via Rubin's Rules (`so-infer`)
#'
#' @param q Numeric vector of `m >= 2` point estimates across imputations.
#' @param u Numeric vector of `m >= 2` non-negative within-imputation variances.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param null Scalar null value (default `0.0`).
#' @param df_com Optional positive complete-data degrees of freedom for
#'   Barnard-Rubin (1999) small-sample adjustment.
#' @returns An S3 list of class `"so_rubin_scalar"`.
#' @export
so_pool_rubin_scalar <- function(q, u, alpha = 0.05, null = 0.0, df_com = NULL) {
  q_vec <- ensure_strict_real_vec(q, "q")
  u_vec <- ensure_strict_real_vec(u, "u")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  dfc <- if (is.null(df_com)) NULL else require_strict_scalar_num(df_com, "df_com")
  raw <- rs_infer_pool_rubin_scalar(q_vec, u_vec, a, h0, dfc)
  class(raw) <- "so_rubin_scalar"
  raw
}

#' Pool Composable Estimate Handles via Rubin's Rules (`so-infer`)
#'
#' @param estimates List of `m >= 2` `"so_infer_estimate"` handles.
#' @param vcov Variance design (`"hc0"` default).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param null Scalar null value (default `0.0`).
#' @param df_com Optional complete-data degrees of freedom.
#' @param psd_policy Two-way cluster PSD policy.
#' @param kernel Optional HAC kernel.
#' @param lags Optional lag truncation.
#' @param bandwidth Optional continuous HAC bandwidth.
#' @param auto Optional automatic HAC bandwidth selector.
#' @returns An S3 list of class `"so_rubin_scalar"`.
#' @export
so_pool_rubin_estimates <- function(
  estimates,
  vcov = "hc0",
  alpha = 0.05,
  null = 0.0,
  df_com = NULL,
  psd_policy = "clip_zero",
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL
) {
  if (!is.list(estimates) || inherits(estimates, "so_infer_estimate") || length(estimates) < 2L) {
    stop("`estimates` must be a list of at least 2 `so_infer_estimate` objects.", call. = FALSE)
  }
  builder <- InferEstimateVecBuilderHandle$new()
  for (i in seq_along(estimates)) {
    est <- require_infer_estimate(estimates[[i]], sprintf("estimates[[%d]]", i))
    builder$push(est$.handle)
  }
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  dfc <- if (is.null(df_com)) NULL else require_strict_scalar_num(df_com, "df_com")
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  raw <- rs_infer_pool_rubin_estimates(
    builder,
    vcov_str,
    a,
    h0,
    dfc,
    psd_str,
    k_str,
    lags,
    bandwidth,
    auto_str
  )
  class(raw) <- "so_rubin_scalar"
  raw
}

normalize_rubin_u_list <- function(u) {
  if (is.array(u) && length(dim(u)) == 3L) {
    m <- dim(u)[3L]
    return(lapply(seq_len(m), function(l) ensure_strict_real_matrix(u[, , l], sprintf("u[,,%d]", l))))
  }
  if (!is.list(u) || length(u) < 2L) {
    stop("`u` must be a list of at least 2 numeric covariance matrices or a (k x k x m) 3D array.", call. = FALSE)
  }
  lapply(seq_along(u), function(l) ensure_strict_real_matrix(u[[l]], sprintf("u[[%d]]", l)))
}

#' Pool Multivariate Multiple-Imputation Estimates via Rubin's Rules (`so-infer`)
#'
#' @param q Numeric `m x k` matrix whose rows are parameter vectors from `m >= 2`
#'   imputations (or a list of `m` numeric vectors of length `k`).
#' @param u List of `m` numeric `k x k` within-imputation covariance matrices
#'   (or a `k x k x m` 3D numeric array).
#' @param names Optional character vector of parameter names (length `k`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param null Scalar null value for coordinate-wise tests (default `0.0`).
#' @param df_com Optional complete-data degrees of freedom.
#' @returns An S3 list of class `"so_rubin_multivar"`.
#' @export
so_pool_rubin_multivar <- function(
  q,
  u,
  names = NULL,
  alpha = 0.05,
  null = 0.0,
  df_com = NULL
) {
  q_mat <- if (is.list(q) && !is.data.frame(q)) {
    do.call(rbind, lapply(seq_along(q), function(i) ensure_strict_real_vec(q[[i]], sprintf("q[[%d]]", i))))
  } else {
    ensure_strict_real_matrix(q, "q")
  }
  u_list <- normalize_rubin_u_list(u)
  ns <- as_opt_chr_vec(names, "names")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  dfc <- if (is.null(df_com)) NULL else require_strict_scalar_num(df_com, "df_com")
  handle <- rs_infer_pool_rubin_multivar(q_mat, u_list, a, h0, ns, dfc)
  wrap_rubin_multivar(handle)
}

#' Pool Composable EstimateVec Handles via Rubin's Rules (`so-infer`)
#'
#' @param estimates List of `m >= 2` `"so_infer_estimate_vec"` handles.
#' @param vcov Variance design (`"hc0"` default).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param null Scalar null value (default `0.0`).
#' @param df_com Optional complete-data degrees of freedom.
#' @param psd_policy Two-way cluster PSD policy.
#' @param kernel Optional HAC kernel.
#' @param lags Optional lag truncation.
#' @param bandwidth Optional continuous HAC bandwidth.
#' @param auto Optional automatic HAC bandwidth selector.
#' @returns An S3 list of class `"so_rubin_multivar"`.
#' @export
so_pool_rubin_estimate_vecs <- function(
  estimates,
  vcov = "hc0",
  alpha = 0.05,
  null = 0.0,
  df_com = NULL,
  psd_policy = "clip_zero",
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL
) {
  if (!is.list(estimates) || inherits(estimates, "so_infer_estimate_vec") || length(estimates) < 2L) {
    stop("`estimates` must be a list of at least 2 `so_infer_estimate_vec` objects.", call. = FALSE)
  }
  builder <- InferEstimateVecListBuilderHandle$new()
  for (i in seq_along(estimates)) {
    ev <- require_infer_estimate_vec(estimates[[i]], sprintf("estimates[[%d]]", i))
    builder$push(ev$.handle)
  }
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  dfc <- if (is.null(df_com)) NULL else require_strict_scalar_num(df_com, "df_com")
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  handle <- rs_infer_pool_rubin_estimate_vecs(
    builder,
    vcov_str,
    a,
    h0,
    dfc,
    psd_str,
    k_str,
    lags,
    bandwidth,
    auto_str
  )
  wrap_rubin_multivar(handle)
}

#' Unified Rubin Multiple-Imputation Pooling Entry Point (`so-infer`)
#'
#' Dispatches to [so_pool_rubin_estimates()] for a list of `"so_infer_estimate"`,
#' [so_pool_rubin_estimate_vecs()] for a list of `"so_infer_estimate_vec"`,
#' [so_pool_rubin_scalar()] for numeric vectors `(q, u)`, or
#' [so_pool_rubin_multivar()] for matrix/list inputs `(q, u)`.
#'
#' @param q Numeric vector, `m x k` matrix, list of `"so_infer_estimate"`, or
#'   list of `"so_infer_estimate_vec"`.
#' @param u Within-imputation variances (vector) or covariances (list of matrices
#'   or 3D array); omit when `q` is a list of composable estimate handles.
#' @param ... Additional arguments forwarded to the specific pooling function.
#' @returns A `"so_rubin_scalar"` or `"so_rubin_multivar"` object.
#' @export
so_pool_rubin <- function(q, u = NULL, ...) {
  if (is.list(q) && !is.data.frame(q) && length(q) >= 1L) {
    if (inherits(q[[1L]], "so_infer_estimate")) {
      return(so_pool_rubin_estimates(q, ...))
    }
    if (inherits(q[[1L]], "so_infer_estimate_vec")) {
      return(so_pool_rubin_estimate_vecs(q, ...))
    }
    return(so_pool_rubin_multivar(q, u, ...))
  }
  if (is.matrix(q)) {
    return(so_pool_rubin_multivar(q, u, ...))
  }
  so_pool_rubin_scalar(q, u, ...)
}

#' Multivariate D1 Pooled Wald Test (`so-infer`)
#'
#' @param q Either a `"so_rubin_multivar"` object OR an `m x k` numeric matrix
#'   (or list of `m` numeric vectors).
#' @param u Within-imputation covariance matrices (required when `q` is raw).
#' @param null Optional length-`k` numeric null vector (defaults to zeros).
#' @param alpha Significance level (default `0.05`).
#' @param df_com Optional complete-data degrees of freedom.
#' @returns Named list with `method`, `statistic`, `df1`, `df2`, `df2_extended`,
#'   `p_value`, `riv`, and `m`.
#' @export
so_pool_rubin_d1 <- function(q, u = NULL, null = NULL, alpha = 0.05, df_com = NULL) {
  if (inherits(q, "so_rubin_multivar")) {
    h <- attr(q, ".handle")
    if (is.null(h)) {
      stop("`q` is missing its native Rubin handle.", call. = FALSE)
    }
    null_vec <- if (is.null(null)) NULL else ensure_strict_real_vec(null, "null")
    return(h$test_d1(null_vec))
  }
  q_mat <- if (is.list(q) && !is.data.frame(q)) {
    do.call(rbind, lapply(seq_along(q), function(i) ensure_strict_real_vec(q[[i]], sprintf("q[[%d]]", i))))
  } else {
    ensure_strict_real_matrix(q, "q")
  }
  u_list <- normalize_rubin_u_list(u)
  null_vec <- if (is.null(null)) NULL else ensure_strict_real_vec(null, "null")
  a <- require_strict_scalar_num(alpha, "alpha")
  dfc <- if (is.null(df_com)) NULL else require_strict_scalar_num(df_com, "df_com")
  rs_infer_pool_rubin_d1(q_mat, u_list, a, null_vec, dfc)
}

#' Multivariate D1 Linear-Contrast Pooled Wald Test (`so-infer`)
#'
#' @param pooled A `"so_rubin_multivar"` object.
#' @param contrast_mat Numeric `r x k` contrast matrix.
#' @param c0 Optional length-`r` numeric null vector (defaults to zeros).
#' @returns Named list with `method`, `statistic`, `df1`, `df2`, `df2_extended`,
#'   `p_value`, `riv`, and `m`.
#' @export
so_pool_rubin_d1_contrast <- function(pooled, contrast_mat, c0 = NULL) {
  if (!inherits(pooled, "so_rubin_multivar")) {
    stop("`pooled` must be a `so_rubin_multivar` object.", call. = FALSE)
  }
  h <- attr(pooled, ".handle")
  if (is.null(h)) {
    stop("`pooled` is missing its native Rubin handle.", call. = FALSE)
  }
  cm <- ensure_strict_real_matrix(contrast_mat, "contrast_mat")
  c0_vec <- if (is.null(c0)) NULL else ensure_strict_real_vec(c0, "c0")
  h$test_d1_contrast(cm, c0_vec)
}

#' Li-Meng-Raghunathan-Rubin D2 Pooled Wald Test (`so-infer`)
#'
#' @param d_stats Numeric vector of `m >= 2` non-negative chi-squared Wald statistics.
#' @param k Positive integer degrees of freedom.
#' @returns Named list with `method`, `statistic`, `df1`, `df2`, `df2_extended`,
#'   `p_value`, `riv`, and `m`.
#' @export
so_pool_rubin_d2 <- function(d_stats, k) {
  ds <- ensure_strict_real_vec(d_stats, "d_stats")
  rs_infer_pool_rubin_d2(ds, k)
}

#' Pool Joint Wald Statistics Across EstimateVecs via D2 (`so-infer`)
#'
#' @param estimates List of `m >= 2` `"so_infer_estimate_vec"` handles.
#' @param null Optional length-`k` numeric null vector (defaults to zeros).
#' @param vcov Variance design (`"hc0"` default).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param psd_policy Two-way cluster PSD policy.
#' @param kernel Optional HAC kernel.
#' @param lags Optional lag truncation.
#' @param bandwidth Optional continuous HAC bandwidth.
#' @param auto Optional automatic HAC bandwidth selector.
#' @returns Named list with `method`, `statistic`, `df1`, `df2`, `df2_extended`,
#'   `p_value`, `riv`, and `m`.
#' @export
so_pool_rubin_d2_estimate_vecs <- function(
  estimates,
  null = NULL,
  vcov = "hc0",
  alpha = 0.05,
  psd_policy = "clip_zero",
  kernel = NULL,
  lags = NULL,
  bandwidth = NULL,
  auto = NULL
) {
  if (!is.list(estimates) || inherits(estimates, "so_infer_estimate_vec") || length(estimates) < 2L) {
    stop("`estimates` must be a list of at least 2 `so_infer_estimate_vec` objects.", call. = FALSE)
  }
  builder <- InferEstimateVecListBuilderHandle$new()
  for (i in seq_along(estimates)) {
    ev <- require_infer_estimate_vec(estimates[[i]], sprintf("estimates[[%d]]", i))
    builder$push(ev$.handle)
  }
  null_vec <- if (is.null(null)) NULL else ensure_strict_real_vec(null, "null")
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  psd_str <- if (!is.null(psd_policy)) require_scalar_string(psd_policy, "psd_policy") else NULL
  k_str <- if (!is.null(kernel)) require_scalar_string(kernel, "kernel") else NULL
  auto_str <- if (!is.null(auto)) require_scalar_string(auto, "auto") else NULL
  rs_infer_pool_rubin_d2_estimate_vecs(
    builder,
    vcov_str,
    a,
    null_vec,
    psd_str,
    k_str,
    lags,
    bandwidth,
    auto_str
  )
}

#' @export
print.so_infer_estimate_vec <- function(x, ...) {
  cat(sprintf(
    "<so_infer_estimate_vec: k=%d, n_root=%d, support_len=%d>\n",
    x$.handle$len(),
    x$.handle$n_root(),
    x$.handle$support_len()
  ))
  invisible(x)
}

#' @export
coef.so_infer_estimate_vec <- function(object, ...) {
  object$.handle$values()
}

#' @export
vcov.so_infer_estimate_vec <- function(object, vcov = "hc0", ...) {
  so_infer_vcov(object, vcov = vcov, ...)
}

#' @export
confint.so_infer_estimate_vec <- function(
  object,
  parm,
  level = 0.95,
  vcov = "hc0",
  simultaneous = TRUE,
  n_draws = 10000L,
  seed = 42,
  ...
) {
  alpha <- 1.0 - require_strict_scalar_num(level, "level")
  if (isTRUE(simultaneous)) {
    res <- so_infer_simultaneous_ci(
      object,
      vcov = vcov,
      alpha = alpha,
      n_draws = n_draws,
      seed = seed,
      ...
    )
    ci <- res$conf_int
  } else {
    pts <- so_infer_pointwise(object, vcov = vcov, alpha = alpha, ...)
    nms <- object$.handle$names()
    lo <- vapply(pts, function(p) if (is.null(p$conf_int)) NA_real_ else p$conf_int$lower, numeric(1L))
    hi <- vapply(pts, function(p) if (is.null(p$conf_int)) NA_real_ else p$conf_int$upper, numeric(1L))
    ci <- cbind(lo, hi)
    rownames(ci) <- nms
    colnames(ci) <- c(
      sprintf("%.1f %%", 100.0 * (alpha * 0.5)),
      sprintf("%.1f %%", 100.0 * (1.0 - alpha * 0.5))
    )
  }
  if (!missing(parm) && !is.null(ci)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
summary.so_infer_estimate_vec <- function(object, ...) {
  raw <- object$.handle$summary()
  class(raw) <- "summary.so_infer_estimate_vec"
  raw
}

#' @export
print.summary.so_infer_estimate_vec <- function(x, ...) {
  cat(sprintf(
    "StatOxide EstimateVec Summary [k=%d, n_root=%d, support_len=%d]\n",
    length(x$names),
    x$n_root,
    x$support_len
  ))
  tab <- data.frame(
    estimate = as.numeric(x$estimates),
    std.error = as.numeric(x$std_errors),
    statistic = as.numeric(x$statistics),
    p.value = as.numeric(x$p_values),
    row.names = x$names,
    check.names = FALSE
  )
  print(tab)
  invisible(x)
}

#' @export
print.so_infer_comparison <- function(x, ...) {
  cat(sprintf(
    "StatOxide InferenceComparison [v%d, label='%s', baseline='%s', designs=%d]\n",
    x$schema_version,
    x$label,
    x$baseline_design,
    length(x$entries)
  ))
  if (!is.null(x$max_se_inflation_ratio)) {
    cat(sprintf(
      "  SE ratio range  : [%.4f, %.4f]\n",
      x$min_se_inflation_ratio,
      x$max_se_inflation_ratio
    ))
  }
  cat(sprintf(
    "  discordance     : rejection=%s, status=%s\n",
    x$rejection_discordance,
    x$status_discordance
  ))
  invisible(x)
}

#' @export
print.so_rubin_scalar <- function(x, ...) {
  cat(sprintf(
    "StatOxide RubinPool Scalar [m=%d, status=%s, alpha=%g]\n",
    x$m,
    x$status,
    x$alpha
  ))
  cat(sprintf("  pooled_estimate : %s\n", format(x$pooled_estimate, digits = 12L)))
  if (!is.null(x$std_error)) {
    cat(sprintf("  std_error       : %s\n", format(x$std_error, digits = 12L)))
  }
  if (!is.null(x$fmi)) {
    cat(sprintf("  fmi             : %.4f\n", x$fmi))
  }
  cat(sprintf("  df              : %s\n", format(x$df_extended, digits = 6L)))
  invisible(x)
}

#' @export
print.so_rubin_multivar <- function(x, ...) {
  cat(sprintf(
    "StatOxide RubinPool Multivar [m=%d, dim=%d, alpha=%g]\n",
    x$m,
    x$dim,
    x$alpha
  ))
  print(x$pooled_estimate)
  invisible(x)
}

#' @export
summary.so_rubin_multivar <- function(object, ...) {
  h <- attr(object, ".handle")
  if (is.null(h)) {
    stop("`object` is missing its native Rubin handle.", call. = FALSE)
  }
  raw <- h$summary()
  class(raw) <- "summary.so_rubin_multivar"
  raw
}

#' @export
print.summary.so_rubin_multivar <- function(x, ...) {
  cat(sprintf(
    "StatOxide RubinPool Summary [m=%d, dim=%d]\n",
    x$m,
    x$dim
  ))
  tab <- data.frame(
    estimate = as.numeric(x$estimates),
    std.error = as.numeric(x$std_errors),
    statistic = as.numeric(x$statistics),
    p.value = as.numeric(x$p_values),
    row.names = x$names,
    check.names = FALSE
  )
  print(tab)
  invisible(x)
}
