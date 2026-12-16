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
#' Interns unique non-missing integer unit IDs (and optional one-way cluster IDs)
#' into a Rust-owned root [`so_infer_sample`] handle while retaining `data` only
#' for leaf extraction. Extracted estimates hold purely Rust-owned state and
#' remain valid after `data` and the sample handle are removed.
#'
#' @param data A tabular object accepted by [as_so_table()].
#' @param unit Character name of the unique integer unit ID column in `data`.
#' @param cluster Optional character name of the one-way integer cluster ID
#'   column in `data`.
#' @returns An S3 object of class `"so_infer_sample"`.
#' @export
so_infer_sample <- function(data, unit, cluster = NULL) {
  tbl <- as_so_table(data)
  ucol <- require_scalar_string(unit, "unit")
  ccol <- if (!is.null(cluster)) require_scalar_string(cluster, "cluster") else NULL
  handle <- InferSampleHandle$new_from_table(tbl, ucol, ccol)
  wrap_infer_sample(handle, data = tbl, unit = ucol, row_subset = NULL)
}

#' Create an Array-Only Root Sample from Integer Unit IDs (`so-infer`)
#'
#' Constructs a root [`so_infer_sample`] handle directly from unique non-missing
#' integer unit IDs and optional one-way cluster IDs without attaching a table.
#'
#' @param unit_ids Non-missing integer vector of unique root unit IDs.
#' @param cluster_ids Optional non-missing integer vector of one-way cluster IDs
#'   aligned with `unit_ids`.
#' @returns An S3 object of class `"so_infer_sample"`.
#' @export
so_infer_sample_from_ids <- function(unit_ids, cluster_ids = NULL) {
  handle <- InferSampleHandle$new_from_ids(unit_ids, cluster_ids)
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
#' Requires an explicit variance design (`"hc0"` or `"cr0"`). Forwards all native
#' fields verbatim without recomputing test statistics, p-values, intervals, or
#' diagnostics; absent optional fields are returned as `NULL`.
#'
#' @param estimate A `"so_infer_estimate"` handle.
#' @param vcov Explicit variance design: `"hc0"` or `"cr0"` (required).
#' @param alpha Two-sided significance level strictly inside `(0, 1)` (default `0.05`).
#' @param null Hypothesized two-sided point null (default `0.0`).
#' @returns An S3 list of class `"so_infer_result"`.
#' @export
so_infer_infer <- function(estimate, vcov, alpha = 0.05, null = 0.0) {
  require_infer_estimate(estimate)
  if (missing(vcov)) {
    stop("`vcov` must be specified explicitly ('hc0' or 'cr0').", call. = FALSE)
  }
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  raw <- estimate$.handle$infer(vcov_str, a, h0)
  class(raw) <- "so_infer_result"
  raw
}

#' Produce a Structured Audit Trail for an Estimate (`so-infer`)
#'
#' Shares exact validation and numerical refusal semantics with [so_infer_infer()]
#' without refitting or exposing raw IDs or outcome data.
#'
#' @param estimate A `"so_infer_estimate"` handle.
#' @param vcov Explicit variance design: `"hc0"` or `"cr0"` (required).
#' @param alpha Two-sided significance level strictly inside `(0, 1)` (default `0.05`).
#' @param null Hypothesized two-sided point null (default `0.0`).
#' @returns An S3 list of class `"so_infer_explanation"`.
#' @export
so_infer_explain <- function(estimate, vcov, alpha = 0.05, null = 0.0) {
  require_infer_estimate(estimate)
  if (missing(vcov)) {
    stop("`vcov` must be specified explicitly ('hc0' or 'cr0').", call. = FALSE)
  }
  vcov_str <- require_scalar_string(vcov, "vcov")
  a <- require_strict_scalar_num(alpha, "alpha")
  h0 <- require_strict_scalar_num(null, "null")
  raw <- estimate$.handle$explain(vcov_str, a, h0)
  class(raw) <- "so_infer_explanation"
  raw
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

#' @export
print.so_infer_sample <- function(x, ...) {
  cl <- x$.handle$n_clusters()
  cl_str <- if (is.null(cl)) "none" else as.character(cl)
  cat(sprintf(
    "<so_infer_sample: n_root=%d, n_selected=%d, clusters=%s>\n",
    x$.handle$n_root(),
    x$.handle$n_selected(),
    cl_str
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
coef.so_infer_ols_stage <- function(object, ...) {
  object$.handle$coefficients()
}

#' @export
coef.so_infer_logit_stage <- function(object, ...) {
  object$.handle$coefficients()
}
