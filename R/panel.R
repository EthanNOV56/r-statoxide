# Layer 1 API: Panel Econometrics, Multi-Equation Systems, Staggered DiD,
# Synthetic DiD / ASCM, and Panel/IV/RDD Diagnostics (`so-panel`)

panel_as_opt_double <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.logical(x) || !is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite numeric value or NULL.", name), call. = FALSE)
  }
  as.double(x)[1L]
}

panel_ensure_scalar_real <- function(x, name) {
  if (is.logical(x) || !is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite numeric value.", name), call. = FALSE)
  }
  as.double(x)[1L]
}

panel_ensure_scalar_chr <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be a single non-missing character string.", name), call. = FALSE)
  }
  x
}

panel_as_opt_chr <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  panel_ensure_scalar_chr(x, name)
}

panel_as_opt_chr_vec <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.character(x) || anyNA(x)) {
    stop(sprintf("`%s` must be a character vector without NA or NULL.", name), call. = FALSE)
  }
  x
}

panel_validate_table <- function(data, name = "data") {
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

panel_resolve_aux_cols <- function(
  tbl,
  cluster,
  time_ids,
  weights,
  offset = NULL,
  formula_str = NULL,
  is_multi = FALSE,
  split_col = NULL
) {
  n_rows <- if (length(tbl) > 0L) length(tbl[[1L]]) else 0L
  tbl_names <- names(tbl)
  aux_col_names <- character(0L)

  if (is.character(cluster)) {
    if (length(cluster) == 0L || anyNA(cluster) || any(!nzchar(cluster))) {
      stop("`cluster` must not be empty or contain NA_character_.", call. = FALSE)
    }
    all_in <- all(cluster %in% tbl_names)
    any_in <- any(cluster %in% tbl_names)
    if (all_in && (length(cluster) == 1L || length(cluster) != n_rows)) {
      aux_col_names <- c(aux_col_names, cluster)
      cluster <- if (length(cluster) == 1L) {
        tbl[[cluster]]
      } else {
        lapply(cluster, function(nm) tbl[[nm]])
      }
    } else if (length(cluster) != n_rows || (any_in && !all_in)) {
      missing_cols <- setdiff(cluster, tbl_names)
      stop(
        sprintf(
          "`cluster` column(s) not found in `data`: %s.",
          paste(missing_cols, collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }
  if (is.character(time_ids)) {
    if (length(time_ids) != 1L || is.na(time_ids) || !nzchar(time_ids)) {
      stop("`time_ids` column name must be a single non-missing character string.", call. = FALSE)
    }
    if (!(time_ids %in% tbl_names)) {
      stop(sprintf("`time_ids` column `%s` not found in `data`.", time_ids), call. = FALSE)
    }
    aux_col_names <- c(aux_col_names, time_ids)
    time_ids <- tbl[[time_ids]]
  }
  if (is.character(weights)) {
    if (length(weights) != 1L || is.na(weights) || !nzchar(weights)) {
      stop("`weights` column name must be a single non-missing character string.", call. = FALSE)
    }
    if (!(weights %in% tbl_names)) {
      stop(sprintf("`weights` column `%s` not found in `data`.", weights), call. = FALSE)
    }
    aux_col_names <- c(aux_col_names, weights)
    weights <- tbl[[weights]]
  }
  if (is.character(offset)) {
    if (length(offset) != 1L || is.na(offset) || !nzchar(offset)) {
      stop("`offset` column name must be a single non-missing character string.", call. = FALSE)
    }
    if (!(offset %in% tbl_names)) {
      stop(sprintf("`offset` column `%s` not found in `data`.", offset), call. = FALSE)
    }
    aux_col_names <- c(aux_col_names, offset)
    offset <- tbl[[offset]]
  }

  if (length(aux_col_names) > 0L && !is.null(formula_str)) {
    ref_vars <- rs_formula_referenced_vars(formula_str, ensure_scalar_bool(is_multi, "is_multi"))
    keep_vars <- unique(c(ref_vars, split_col))
    to_drop <- setdiff(unique(aux_col_names), keep_vars)
    if (length(to_drop) > 0L) {
      keep_cols <- setdiff(tbl_names, to_drop)
      tbl <- as.list(tbl)[keep_cols]
    }
  }

  list(tbl = tbl, cluster = cluster, time_ids = time_ids, weights = weights, offset = offset)
}

panel_resolve_glm_family_link <- function(family, link) {
  if (!is.null(link)) {
    link <- panel_ensure_scalar_chr(link, "link")
  }
  spec <- resolve_glm_family_link(family, link)
  spec$family <- panel_ensure_scalar_chr(spec$family, "family")
  if (!is.null(spec$link)) {
    spec$link <- panel_ensure_scalar_chr(spec$link, "link")
  }
  spec
}

panel_validate_missing_arg <- function(missing, choices = c("omit", "raise", "propagate")) {
  if (!is.character(missing) || length(missing) == 0L || anyNA(missing)) {
    stop("`missing` must be one of 'omit', 'raise', or 'propagate'.", call. = FALSE)
  }
  if (length(missing) > 1L) {
    if (identical(missing, choices)) {
      return(choices[1L])
    }
    stop(
      "`missing` must be a single character string ('omit', 'raise', or 'propagate').",
      call. = FALSE
    )
  }
  match.arg(missing, choices)
}

panel_validate_sep_arg <- function(separation_check) {
  choices <- c("fe_and_relu", "fe_only", "none")
  if (!is.character(separation_check) || length(separation_check) == 0L || anyNA(separation_check)) {
    stop("`separation_check` must be one of 'fe_and_relu', 'fe_only', or 'none'.", call. = FALSE)
  }
  if (length(separation_check) > 1L) {
    if (identical(separation_check, choices)) {
      return(choices[1L])
    }
    stop(
      "`separation_check` must be a single character string ('fe_and_relu', 'fe_only', or 'none').",
      call. = FALSE
    )
  }
  match.arg(separation_check, choices)
}

panel_validate_weight_type <- function(weights, weight_type, wt_missing) {
  if (!wt_missing && !is.null(weight_type)) {
    if (!is.character(weight_type) || length(weight_type) != 1L || is.na(weight_type)) {
      stop("`weight_type` must be a single non-missing character string.", call. = FALSE)
    }
  }
  resolve_weight_type(weights, weight_type, wt_missing)
}

panel_ensure_design_matrix <- function(x, name = "x", default_prefix = "x") {
  if (is.matrix(x)) {
    return(ensure_real_matrix(x, name))
  }
  vec <- ensure_real_vec(x, name)
  matrix(vec, ncol = 1L, dimnames = list(NULL, paste0(default_prefix, "1")))
}

panel_normalize_fe_groups <- function(fe_groups) {
  if (is.null(fe_groups)) {
    return(NULL)
  }
  if (!is.list(fe_groups)) {
    return(list(fe_groups))
  }
  fe_groups
}

panel_normalize_ys <- function(ys) {
  if (is.matrix(ys)) {
    return(ensure_real_matrix(ys, "ys"))
  }
  if (is.list(ys)) {
    out <- lapply(seq_along(ys), function(i) ensure_real_vec(ys[[i]], sprintf("ys[[%d]]", i)))
    names(out) <- names(ys)
    return(out)
  }
  ensure_real_vec(ys, "ys")
}

panel_outcome_names <- function(ys, k) {
  if (is.matrix(ys)) {
    cn <- colnames(ys)
    if (!is.null(cn) && length(cn) == k) {
      return(cn)
    }
  } else if (is.list(ys)) {
    nm <- names(ys)
    if (!is.null(nm) && length(nm) == k) {
      return(nm)
    }
  }
  NULL
}

panel_normalize_equations <- function(equations) {
  if (!is.list(equations) || length(equations) == 0L) {
    stop("`equations` must be a non-empty list of equation specifications.", call. = FALSE)
  }
  outer_names <- names(equations)
  out <- vector("list", length(equations))
  for (i in seq_along(equations)) {
    eq <- equations[[i]]
    if (!is.list(eq) || is.null(eq$y) || is.null(eq$x)) {
      stop(
        sprintf("`equations[[%d]]` must be a list containing `y` and `x`.", i),
        call. = FALSE
      )
    }
    eq_name <- if (!is.null(eq$name)) {
      as.character(eq$name)[1L]
    } else if (!is.null(outer_names) && nzchar(outer_names[i])) {
      outer_names[i]
    } else {
      sprintf("eq%d", i)
    }
    out[[i]] <- list(
      name = eq_name,
      y = ensure_real_vec(eq$y, sprintf("%s$y", eq_name)),
      x = panel_ensure_design_matrix(eq$x, sprintf("%s$x", eq_name), default_prefix = "x"),
      col_names = if (is.null(eq$col_names)) NULL else as.character(eq$col_names)
    )
  }
  names(out) <- vapply(out, function(e) e$name, character(1L))
  out
}

panel_wrap_feols <- function(handle, call, formula = NULL) {
  structure(
    list(
      .handle = handle,
      call = call,
      formula = formula
    ),
    class = c("so_feols", "so_fit")
  )
}

panel_wrap_feglm <- function(handle, call, formula = NULL, is_poisson = FALSE) {
  cls <- if (is_poisson) {
    c("so_fepois", "so_feglm", "so_fit")
  } else {
    c("so_feglm", "so_fit")
  }
  structure(
    list(
      .handle = handle,
      call = call,
      formula = formula
    ),
    class = cls
  )
}

panel_wrap_fenegbin <- function(handle, call, formula = NULL) {
  structure(
    list(
      .handle = handle,
      call = call,
      formula = formula
    ),
    class = c("so_fenegbin", "so_fit")
  )
}

panel_wrap_fixest_multi <- function(handle, kind, call, is_poisson = FALSE) {
  meta <- handle$metadata()
  k <- handle$len()
  models <- vector("list", k)
  for (i in seq_len(k)) {
    f_i <- meta$formulas[[i]]
    models[[i]] <- if (identical(kind, "feols")) {
      panel_wrap_feols(handle$get_feols(as.integer(i)), call, f_i)
    } else if (identical(kind, "feglm")) {
      panel_wrap_feglm(handle$get_feglm(as.integer(i)), call, f_i, is_poisson = is_poisson)
    } else {
      panel_wrap_fenegbin(handle$get_fenegbin(as.integer(i)), call, f_i)
    }
  }
  names(models) <- meta$model_names
  structure(
    list(
      .handle = handle,
      kind = kind,
      call = call,
      raw_formula = meta$raw_formula,
      model_names = meta$model_names,
      formulas = meta$formulas,
      lhs_labels = meta$lhs_labels,
      rhs_step_labels = meta$rhs_step_labels,
      fe_step_labels = meta$fe_step_labels,
      split_labels = meta$split_labels,
      models = models
    ),
    class = "so_fixest_multi"
  )
}

panel_wrap_ritest <- function(raw, call) {
  raw$call <- call
  class(raw) <- "so_ritest"
  raw
}

panel_wrap_iv <- function(handle, call, formula = NULL) {
  structure(
    list(
      .handle = handle,
      call = call,
      formula = formula
    ),
    class = c("so_iv", "so_fit")
  )
}

panel_wrap_feols_multi <- function(batch, ys, call) {
  k <- batch$len()
  fits <- lapply(seq_len(k), function(i) panel_wrap_feols(batch$get(as.integer(i)), call, NULL))
  nm <- panel_outcome_names(ys, k)
  if (!is.null(nm)) {
    names(fits) <- nm
  }
  fits
}

panel_wrap_fit <- function(raw, subclass, call) {
  raw$call <- call
  class(raw) <- c(subclass, "so_panel_fit")
  raw
}

# ============================================================================
# 1. High-Dimensional Fixed Effects (`FeOlsModel`, `PreparedFeOls`, `fit_multi`)
# ============================================================================

#' High-Dimensional Fixed Effects Panel OLS (`fixest`-style) via StatOxide
#'
#' Estimates multi-way absorbed fixed-effects linear models using conjugate
#' gradient alternating projections in `so-panel` / `so-linalg`, accepting
#' `fixest`-style formulas such as `y ~ x1 + x2 | firm + year`.
#'
#' @param formula An R `formula` or character string (e.g. `y ~ x1 + x2 | fe1 + fe2`).
#' @param data A `data.frame`, `tibble`, `data.table`, named `list`, or
#'   `{nanoarrow}` array/stream.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`, `"HC1"`,
#'   `"HC2"`, `"HC3"`, `"HC4"` (note: `"HC2"`–`"HC4"` are only supported when no
#'   fixed effects are absorbed, `absorbed_dof == 0`), `"HAC"`, `"Cluster"`,
#'   `"MultiWayCluster"`, or `"DriscollKraay"`.
#' @param cluster Optional cluster grouping vector, list of grouping vectors
#'   (for multi-way clustering), or column name(s) in `data`.
#' @param lags Optional non-negative integer lag truncation when `vcov = "HAC"`
#'   or `vcov = "DriscollKraay"`.
#' @param drop_singletons Logical; iteratively prune singleton fixed-effect
#'   observations (Correia 2015)? Default `TRUE`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @param time_ids Optional time-period vector (or column name in `data`) when
#'   `vcov = "DriscollKraay"`.
#' @param hac_kernel Lag kernel for `vcov = "HAC"`: `"bartlett"` (default),
#'   `"parzen"`, or `"quadratic_spectral"`.
#' @param small_sample_correction Logical; apply finite-sample cluster
#'   covariance scaling? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster covariance onto the
#'   positive semi-definite cone? Default `TRUE`.
#' @param weights Optional non-negative observation weight vector (or column
#'   name in `data`) for WLS.
#' @param nested_fe_dof_adjust Logical; exclude fixed effects strictly nested
#'   inside clustering dimensions from cluster SSC DOF? Default `TRUE`.
#' @param hdfe_tol Relative convergence tolerance for HDFE CG alternating
#'   projections (default `1e-10`).
#' @param hdfe_max_iter Maximum CG iterations per demeaned column (default
#'   `10000L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @returns An S3 object of class `c("so_feols", "so_fit")`.
#' @export
so_feols <- function(
  formula,
  data,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  drop_singletons = TRUE,
  missing = c("omit", "raise", "propagate"),
  time_ids = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  level = 0.95,
  weight_type = c("analytic", "frequency", "sampling")
) {
  miss_str <- panel_validate_missing_arg(missing, c("omit", "raise", "propagate"))
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  f_str <- canonicalize_formula(formula)
  tbl <- panel_validate_table(data, "data")
  aux <- panel_resolve_aux_cols(tbl, cluster, time_ids, weights, formula_str = f_str)
  handle <- FeolsHandle$fit_formula(
    f_str,
    aux$tbl,
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    aux$cluster,
    aux$time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
    wt
  )
  panel_wrap_feols(handle, match.call(), f_str)
}

#' Matrix-Interface High-Dimensional Fixed Effects Panel OLS
#'
#' Direct matrix escape hatch for `so_feols` accepting response `y`, predictor
#' matrix `x`, and a list of fixed-effect grouping vectors `fe_groups`.
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric predictor matrix (`n x p`).
#' @param fe_groups A vector, list of grouping vectors (each of length `n`), or
#'   `NULL` for unabsorbed OLS.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`-`"HC4"`,
#'   `"HAC"`, `"Cluster"`, `"MultiWayCluster"`, or `"DriscollKraay"`.
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param lags Optional non-negative integer lag truncation for `"HAC"` or
#'   `"DriscollKraay"`.
#' @param drop_singletons Logical; prune singleton fixed-effect observations?
#'   Default `TRUE`.
#' @param col_names Optional character vector of predictor names.
#' @param time_ids Optional time-period vector for `vcov = "DriscollKraay"`.
#' @param hac_kernel Lag kernel for `vcov = "HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC scaling? Default
#'   `TRUE`.
#' @param clip_psd Logical; project multi-way cluster covariance onto the PSD
#'   cone? Default `TRUE`.
#' @param weights Optional non-negative observation weights for WLS.
#' @param nested_fe_dof_adjust Logical; adjust nested FE degrees of freedom in
#'   cluster SSC? Default `TRUE`.
#' @param hdfe_tol HDFE CG convergence tolerance (default `1e-10`).
#' @param hdfe_max_iter Maximum HDFE CG iterations (default `10000L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `c("so_feols", "so_fit")`.
#' @export
so_feols_fit <- function(
  y,
  x,
  fe_groups = NULL,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  drop_singletons = TRUE,
  col_names = NULL,
  time_ids = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  level = 0.95,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate")
) {
  miss_str <- panel_validate_missing_arg(missing, c("raise", "omit", "propagate"))
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  fe_list <- if (is.null(fe_groups)) list() else panel_normalize_fe_groups(fe_groups)
  handle <- FeolsHandle$fit_matrix(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    fe_list,
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    panel_as_opt_chr_vec(col_names, "col_names"),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_feols(handle, match.call(), NULL)
}

#' Multi-Estimation High-Dimensional Fixed Effects Panel OLS (`fixest`-Style & Multi-Outcome Matrix)
#'
#' Supports two modes:
#' 1. **Formula mode (`so-panel::feols_multi`):** Expands `fixest`-style
#'    multi-estimation formulas (e.g., `"y1 + y2 ~ x1 + sw0(x2, x3) | csw0(f1, f2)"`)
#'    with optional sample splitting (`split` / `fsplit`), returning an S3
#'    `"so_fixest_multi"` collection supporting `length()`, `[[` indexing,
#'    `names()`, `print()`, and `so_etable()`.
#' 2. **Matrix multi-outcome mode (`so-panel::FeOlsModel::fit_multi`):** Fits
#'    multiple outcomes `ys` against a shared regressor matrix `x` and fixed
#'    effects `fe_groups`, returning a list of `c("so_feols", "so_fit")` fits.
#'
#' @param formula In formula mode, an R `formula` or character string (e.g.,
#'   `"y1 + y2 ~ x1 + sw0(x2) | csw0(f1, f2)"`). In positional matrix mode,
#'   the outcome matrix or list of outcome vectors `ys`.
#' @param data In formula mode, a `data.frame`, `tibble`, `data.table`, named
#'   `list`, or `{nanoarrow}` array/stream. In positional matrix mode, the
#'   predictor matrix `x`.
#' @param fe_groups Optional vector or list of fixed-effect grouping vectors
#'   (matrix mode only).
#' @param split Optional scalar column name in `data` for sample splitting
#'   (formula mode only; mutually exclusive with `fsplit`).
#' @param fsplit Optional scalar column name in `data` for full-sample plus
#'   per-level sample splitting (formula mode only; mutually exclusive with
#'   `split`).
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector, list of vectors, or column
#'   name(s) in `data` (formula mode).
#' @param time_ids Optional time-period vector (or column name in `data`) for
#'   `vcov = "DriscollKraay"`.
#' @param lags Optional integer lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov to PSD? Default `TRUE`.
#' @param weights Optional non-negative observation weights (or column name in
#'   `data` in formula mode).
#' @param drop_singletons Logical; prune singleton FEs? Default `TRUE`.
#' @param nested_fe_dof_adjust Logical; adjust nested FE DOF? Default `TRUE`.
#' @param hdfe_tol HDFE CG convergence tolerance (default `1e-10`).
#' @param hdfe_max_iter Maximum HDFE CG iterations (default `10000L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of predictor names (matrix mode).
#' @param missing Missing-value policy: defaults to `"omit"` in formula mode
#'   and `"raise"` in matrix mode (`"omit"`, `"raise"`, or `"propagate"`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param ys Optional named numeric outcome matrix (`n x k`) or list of numeric
#'   outcome vectors (explicit matrix mode).
#' @param x Optional named numeric predictor matrix (`n x p`, explicit matrix
#'   mode).
#' @returns An `"so_fixest_multi"` collection in formula mode, or a list of
#'   `c("so_feols", "so_fit")` objects in matrix mode.
#' @export
so_feols_multi <- function(
  formula = NULL,
  data = NULL,
  fe_groups = NULL,
  split = NULL,
  fsplit = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  drop_singletons = TRUE,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  level = 0.95,
  col_names = NULL,
  missing = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  ys = NULL,
  x = NULL
) {
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  vcov_chr <- panel_ensure_scalar_chr(vcov, "vcov")
  hac_chr <- panel_ensure_scalar_chr(hac_kernel, "hac_kernel")
  ssc_flag <- ensure_scalar_bool(small_sample_correction, "small_sample_correction")
  clip_flag <- ensure_scalar_bool(clip_psd, "clip_psd")
  drop_flag <- ensure_scalar_bool(drop_singletons, "drop_singletons")
  nested_flag <- ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust")
  htol_val <- panel_ensure_scalar_real(hdfe_tol, "hdfe_tol")
  hmax_val <- ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter")
  lvl_val <- panel_ensure_scalar_real(level, "level")
  lags_int <- as_opt_int(lags, "lags")

  is_formula_mode <- !is.null(formula) &&
    (inherits(formula, "formula") || (is.character(formula) && length(formula) == 1L))

  if (is_formula_mode) {
    if (!is.null(ys) || !is.null(x)) {
      stop("Do not supply `ys` or `x` when calling `so_feols_multi()` in formula mode.", call. = FALSE)
    }
    if (!is.null(fe_groups)) {
      stop(
        "`fe_groups` is only for matrix mode; specify fixed effects after `|` in `formula`.",
        call. = FALSE
      )
    }
    if (is.null(data)) {
      stop("`data` is required when calling `so_feols_multi()` in formula mode.", call. = FALSE)
    }
    miss_str <- if (is.null(missing)) "omit" else panel_validate_missing_arg(missing)
    f_str <- canonicalize_formula(formula)
    split_chr <- panel_as_opt_chr(split, "split")
    fsplit_chr <- panel_as_opt_chr(fsplit, "fsplit")
    tbl <- panel_validate_table(data, "data")
    split_col_active <- if (!is.null(split_chr)) split_chr else fsplit_chr
    aux <- panel_resolve_aux_cols(
      tbl, cluster, time_ids, weights,
      formula_str = f_str, is_multi = TRUE, split_col = split_col_active
    )
    handle <- FixestMultiHandle$fit_feols(
      f_str,
      aux$tbl,
      vcov_chr,
      hac_chr,
      ssc_flag,
      clip_flag,
      drop_flag,
      nested_flag,
      htol_val,
      hmax_val,
      lvl_val,
      miss_str,
      split_chr,
      fsplit_chr,
      aux$cluster,
      aux$time_ids,
      lags_int,
      if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
      wt
    )
    return(panel_wrap_fixest_multi(handle, "feols", match.call()))
  }

  # Matrix multi-outcome mode (`FeOlsModel::fit_multi`)
  if (!is.null(split) || !is.null(fsplit)) {
    stop("`split` and `fsplit` are only supported in formula mode of `so_feols_multi()`.", call. = FALSE)
  }
  ys_arg <- if (!is.null(ys)) ys else formula
  x_arg <- if (!is.null(x)) x else data
  if (is.null(ys_arg) || is.null(x_arg)) {
    stop(
      "`so_feols_multi()` requires either (`formula`, `data`) or matrix arguments (`ys`, `x`).",
      call. = FALSE
    )
  }
  miss_str <- if (is.null(missing)) "raise" else panel_validate_missing_arg(missing)
  ys_norm <- panel_normalize_ys(ys_arg)
  batch <- PanelFeolsMultiHandle$fit_multi(
    ys_norm,
    panel_ensure_design_matrix(x_arg, "x"),
    vcov_chr,
    hac_chr,
    ssc_flag,
    clip_flag,
    drop_flag,
    nested_flag,
    htol_val,
    hmax_val,
    lvl_val,
    miss_str,
    panel_normalize_fe_groups(fe_groups),
    panel_as_opt_chr_vec(col_names, "col_names"),
    cluster,
    time_ids,
    lags_int,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_feols_multi(batch, ys_norm, match.call())
}

#' Prepare a Reusable High-Dimensional Fixed Effects Design (`PreparedFeOls`)
#'
#' Pre-computes singleton pruning, HDFE regressor demeaning, weighted
#' rank-revealing QR factorization, and covariance bread once so arbitrary
#' outcomes can be fitted repeatedly via `$fit_outcome(y)` or
#' `$fit_outcomes(ys)` without recomputing regressor projections
#' (`so-panel::PreparedFeOls`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param fe_groups Optional vector or list of fixed-effect grouping vectors.
#' @param vcov Default covariance estimator (default `"OLS"`).
#' @param cluster Optional default cluster grouping vector or list of vectors.
#' @param time_ids Optional default time-period vector for `"DriscollKraay"`.
#' @param lags Optional default lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Default HAC kernel (default `"bartlett"`).
#' @param small_sample_correction Logical; default cluster SSC flag (`TRUE`).
#' @param clip_psd Logical; default multi-way PSD clipping flag (`TRUE`).
#' @param weights Optional non-negative observation weights.
#' @param drop_singletons Logical; prune singleton FEs? Default `TRUE`.
#' @param nested_fe_dof_adjust Logical; adjust nested FE DOF? Default `TRUE`.
#' @param hdfe_tol HDFE CG convergence tolerance (default `1e-10`).
#' @param hdfe_max_iter Maximum HDFE CG iterations (default `10000L`).
#' @param level Default confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of predictor names.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `"so_prepared_feols"` exposing metadata fields
#'   plus `$fit_outcome(y, ...)` and `$fit_outcomes(ys, ...)`.
#' @export
so_feols_prepare <- function(
  x,
  fe_groups = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  drop_singletons = TRUE,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  level = 0.95,
  col_names = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate")
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- PanelPreparedFeolsHandle$prepare(
    panel_ensure_design_matrix(x, "x"),
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    isTRUE(drop_singletons),
    isTRUE(nested_fe_dof_adjust),
    as.double(hdfe_tol)[1L],
    as.integer(hdfe_max_iter)[1L],
    as.double(level)[1L],
    missing,
    panel_normalize_fe_groups(fe_groups),
    if (is.null(col_names)) NULL else as.character(col_names),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  meta <- handle$info()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        fit_outcome = function(
          y,
          vcov = NULL,
          cluster = NULL,
          time_ids = NULL,
          lags = NULL,
          hac_kernel = "bartlett",
          small_sample_correction = TRUE,
          clip_psd = TRUE
        ) {
          fit_h <- handle$fit_outcome(
            ensure_real_vec(y, "y"),
            as.character(hac_kernel)[1L],
            isTRUE(small_sample_correction),
            isTRUE(clip_psd),
            if (is.null(vcov)) NULL else as.character(vcov)[1L],
            cluster,
            time_ids,
            as_opt_int(lags, "lags")
          )
          panel_wrap_feols(fit_h, match.call(), NULL)
        },
        fit_outcomes = function(
          ys,
          vcov = NULL,
          cluster = NULL,
          time_ids = NULL,
          lags = NULL,
          hac_kernel = "bartlett",
          small_sample_correction = TRUE,
          clip_psd = TRUE
        ) {
          ys_norm <- panel_normalize_ys(ys)
          batch <- handle$fit_outcomes(
            ys_norm,
            as.character(hac_kernel)[1L],
            isTRUE(small_sample_correction),
            isTRUE(clip_psd),
            if (is.null(vcov)) NULL else as.character(vcov)[1L],
            cluster,
            time_ids,
            as_opt_int(lags, "lags")
          )
          panel_wrap_feols_multi(batch, ys_norm, match.call())
        }
      ),
      meta
    ),
    class = "so_prepared_feols"
  )
}

# ============================================================================
# 1b. Instrumental Variables (`IvModel` / `IvHandle`)
# ============================================================================

#' Instrumental Variables Regression (2SLS / LIML / Fuller / JIVE / UJIVE / GMM / CUE)
#'
#' Fits single-equation Instrumental Variables models with optional absorbed
#' high-dimensional fixed effects, typed observation weights, missing-value
#' handling, weak-IV diagnostics, and full S3 fit methods (`print`, `summary`,
#' `coef`, `vcov`, `confint`, `fitted`, `residuals`, `nobs`, `predict`,
#' `so_tidy`, `so_glance`) backed by an `IvHandle` Rust external pointer
#' (`so-panel::IvModel`).
#'
#' Supports both econometric formula mode (e.g.,
#' `so_iv(y ~ x1 | fe1 + fe2 | (endog ~ z1 + z2), data = df)`) and direct
#' matrix mode (`so_iv(y = y, x_endog = X_endog, z_excl = Z_excl, x_exog = X_exog)`).
#'
#' @param formula Optional econometric IV formula or character string
#'   (`y ~ x_exog | fe_groups | (x_endog ~ z_excl)` or
#'   `y ~ x_exog | (x_endog ~ z_excl)`). Omit (`NULL`) for matrix mode.
#' @param data Optional tabular data (`data.frame`, `tibble`, `data.table`,
#'   named `list`, or `{nanoarrow}` object) required in formula mode.
#' @param y Optional numeric response vector of length `n` (matrix mode).
#' @param x_endog Optional numeric vector or matrix of endogenous regressors
#'   (`n x k2`, matrix mode).
#' @param z_excl Optional numeric vector or matrix of excluded instruments
#'   (`n x l2`, matrix mode).
#' @param x_exog Optional numeric vector or matrix of exogenous regressors
#'   (`n x k1`, matrix mode; include a column of 1s for an intercept when not
#'   absorbing fixed effects).
#' @param fe_groups Optional vector or list of absorbed fixed-effect grouping
#'   vectors (matrix mode).
#' @param estimator IV estimator: `"2sls"` (default), `"liml"`, `"fuller"`,
#'   `"jive"`, `"ujive"`, `"gmm"`, or `"cue"`.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`-`"HC4"`,
#'   `"HAC"`, `"Cluster"`, `"MultiWayCluster"`, or `"DriscollKraay"`.
#' @param cluster Optional cluster grouping vector, list of vectors, or column
#'   name(s) in `data`.
#' @param time_ids Optional time-period vector (or column name in `data`) for
#'   `vcov = "DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation for `"HAC"` or
#'   `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `vcov = "HAC"`: `"bartlett"` (default),
#'   `"parzen"`, or `"quadratic_spectral"`.
#' @param small_sample_correction Logical; apply finite-sample cluster
#'   covariance scaling? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster covariance onto the PSD
#'   cone? Default `TRUE`.
#' @param weights Optional non-negative observation weight vector (or column
#'   name in `data`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @param drop_singletons Logical; iteratively prune HDFE singleton observations?
#'   Default `TRUE`.
#' @param nested_fe_dof_adjust Logical; exclude fixed effects strictly nested
#'   inside clustering dimensions from cluster SSC DOF? Default `TRUE`.
#' @param hdfe_tol Relative convergence tolerance for HDFE CG alternating
#'   projections (default `1e-10`).
#' @param hdfe_max_iter Maximum CG iterations per demeaned column (default
#'   `10000L`).
#' @param small_sample Logical; use finite-sample Student-t inference (`TRUE`,
#'   default) or asymptotic normal z inference (`FALSE`).
#' @param fuller_alpha Non-negative Fuller modification parameter `alpha` when
#'   `estimator = "fuller"` (default `1.0`).
#' @param gmm_steps Positive integer number of GMM steps when `estimator = "gmm"`
#'   (default `2L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of structural regressor names
#'   `[x_exog..., x_endog...]` (matrix mode).
#' @returns An S3 object of class `c("so_iv", "so_fit")`.
#' @export
so_iv <- function(
  formula = NULL,
  data = NULL,
  y = NULL,
  x_endog = NULL,
  z_excl = NULL,
  x_exog = NULL,
  fe_groups = NULL,
  estimator = c("2sls", "liml", "fuller", "jive", "ujive", "gmm", "cue"),
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("omit", "raise", "propagate"),
  drop_singletons = TRUE,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  small_sample = TRUE,
  fuller_alpha = 1.0,
  gmm_steps = 2L,
  level = 0.95,
  col_names = NULL
) {
  estimator <- match.arg(estimator)
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  if (!is.null(formula)) {
    if (is.null(data)) {
      stop("`data` is required when `formula` is provided to `so_iv()`.", call. = FALSE)
    }
    f_str <- canonicalize_formula(formula)
    tbl <- as_so_table(data)
    n_rows <- if (length(tbl) > 0L) length(tbl[[1L]]) else 0L
    if (
      is.character(cluster) &&
        length(cluster) >= 1L &&
        (length(cluster) == 1L || length(cluster) != n_rows) &&
        all(cluster %in% names(tbl))
    ) {
      cluster <- if (length(cluster) == 1L) {
        tbl[[cluster]]
      } else {
        lapply(cluster, function(nm) tbl[[nm]])
      }
    }
    if (is.character(time_ids) && length(time_ids) == 1L && time_ids %in% names(tbl)) {
      time_ids <- tbl[[time_ids]]
    }
    if (is.character(weights) && length(weights) == 1L && weights %in% names(tbl)) {
      weights <- tbl[[weights]]
    }
    handle <- IvHandle$fit_formula(
      f_str,
      tbl,
      estimator,
      as.character(vcov)[1L],
      as.character(hac_kernel)[1L],
      isTRUE(small_sample_correction),
      isTRUE(clip_psd),
      isTRUE(drop_singletons),
      isTRUE(nested_fe_dof_adjust),
      as.double(hdfe_tol)[1L],
      as.integer(hdfe_max_iter)[1L],
      isTRUE(small_sample),
      as.double(fuller_alpha)[1L],
      as.integer(gmm_steps)[1L],
      as.double(level)[1L],
      missing,
      cluster,
      time_ids,
      as_opt_int(lags, "lags"),
      if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
      wt
    )
    return(panel_wrap_iv(handle, match.call(), f_str))
  }

  if (is.null(y) || is.null(x_endog) || is.null(z_excl)) {
    stop(
      "`so_iv()` requires either (`formula`, `data`) or matrix arguments (`y`, `x_endog`, `z_excl`).",
      call. = FALSE
    )
  }
  handle <- IvHandle$fit_matrix(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x_endog, "x_endog", default_prefix = "endog"),
    panel_ensure_design_matrix(z_excl, "z_excl", default_prefix = "z"),
    estimator,
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    isTRUE(drop_singletons),
    isTRUE(nested_fe_dof_adjust),
    as.double(hdfe_tol)[1L],
    as.integer(hdfe_max_iter)[1L],
    isTRUE(small_sample),
    as.double(fuller_alpha)[1L],
    as.integer(gmm_steps)[1L],
    as.double(level)[1L],
    missing,
    if (is.null(x_exog)) NULL else panel_ensure_design_matrix(x_exog, "x_exog", default_prefix = "exog"),
    panel_normalize_fe_groups(fe_groups),
    if (is.null(col_names)) NULL else as.character(col_names),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_iv(handle, match.call(), NULL)
}

# ============================================================================
# 2. Classic Linear Panel Models & Dynamic Panel GMM
# ============================================================================

#' Pooled Panel OLS Estimator via StatOxide
#'
#' Fits Pooled OLS on panel data with full panel covariance support
#' (`Homoskedastic`, `HC0`-`HC4`, `HAC`, one-way/multi-way `Cluster`, and
#' `DriscollKraay`) via `so-panel::PooledOlsModel`.
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric design matrix (`n x p`; include a column of 1s for an
#'   intercept if desired).
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period vector for `vcov = "DriscollKraay"`.
#' @param lags Optional integer lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov to PSD? Default `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of predictor names.
#' @returns An S3 object of class `c("so_pooled_ols", "so_panel_fit")`.
#' @export
so_pooled_ols <- function(
  y,
  x,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  level = 0.95,
  col_names = NULL
) {
  raw <- rs_panel_pooled_ols(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    as.double(level)[1L],
    if (is.null(col_names)) NULL else as.character(col_names),
    cluster,
    time_ids,
    as_opt_int(lags, "lags")
  )
  panel_wrap_fit(raw, "so_pooled_ols", match.call())
}

#' One-Way Random Effects Panel GLS Estimator via StatOxide
#'
#' Fits Swamy-Arora, Wallace-Hussain, or Nerlove Random Effects GLS with exact
#' unbalanced quasi-demeaning (`so-panel::RandomEffectsModel`).
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric design matrix (`n x p`; include a column of 1s for an
#'   intercept).
#' @param entity_ids Entity/unit identifier vector of length `n`.
#' @param method Variance-component estimator: `"swamy_arora"` (default),
#'   `"wallace_hussain"`, or `"nerlove"`.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period vector for `vcov = "DriscollKraay"`.
#' @param lags Optional integer lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov to PSD? Default `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of predictor names.
#' @returns An S3 object of class `c("so_random_effects", "so_panel_fit")`.
#' @export
so_random_effects <- function(
  y,
  x,
  entity_ids,
  method = c("swamy_arora", "wallace_hussain", "nerlove"),
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  level = 0.95,
  col_names = NULL
) {
  method <- match.arg(method)
  raw <- rs_panel_random_effects(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    entity_ids,
    method,
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    as.double(level)[1L],
    if (is.null(col_names)) NULL else as.character(col_names),
    cluster,
    time_ids,
    as_opt_int(lags, "lags")
  )
  panel_wrap_fit(raw, "so_random_effects", match.call())
}

#' Between-Effects Panel Estimator via StatOxide
#'
#' Regresses entity time-averages on entity-averaged predictors
#' (`so-panel::BetweenModel`).
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric design matrix (`n x p`).
#' @param entity_ids Entity/unit identifier vector of length `n`.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector (indexed by entity rows).
#' @param time_ids Optional time-period vector for `"DriscollKraay"`.
#' @param lags Optional lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov to PSD? Default `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of predictor names.
#' @returns An S3 object of class `c("so_between", "so_panel_fit")`.
#' @export
so_between <- function(
  y,
  x,
  entity_ids,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  level = 0.95,
  col_names = NULL
) {
  raw <- rs_panel_between(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    entity_ids,
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    as.double(level)[1L],
    if (is.null(col_names)) NULL else as.character(col_names),
    cluster,
    time_ids,
    as_opt_int(lags, "lags")
  )
  panel_wrap_fit(raw, "so_between", match.call())
}

#' First-Difference Panel Estimator via StatOxide
#'
#' Fits within-entity first-differenced regressions `Delta y_it = Delta x_it' b`
#' (`so-panel::FirstDifferenceModel`).
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric design matrix (`n x p`; do not include time-invariant
#'   columns such as an intercept).
#' @param entity_ids Entity/unit identifier vector of length `n`.
#' @param time_ids Non-negative integer time-period identifier vector of length
#'   `n`.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param lags Optional lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov to PSD? Default `TRUE`.
#' @param require_consecutive Logical; drop non-consecutive time gaps
#'   (`t_curr != t_prev + 1`)? Default `FALSE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of predictor names.
#' @returns An S3 object of class `c("so_first_difference", "so_panel_fit")`.
#' @export
so_first_difference <- function(
  y,
  x,
  entity_ids,
  time_ids,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  require_consecutive = FALSE,
  level = 0.95,
  col_names = NULL
) {
  raw <- rs_panel_first_difference(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    entity_ids,
    time_ids,
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    isTRUE(require_consecutive),
    as.double(level)[1L],
    if (is.null(col_names)) NULL else as.character(col_names),
    cluster,
    as_opt_int(lags, "lags")
  )
  panel_wrap_fit(raw, "so_first_difference", match.call())
}

#' Dynamic Panel GMM (Arellano-Bond & Blundell-Bond) via StatOxide
#'
#' Fits Arellano-Bond (1991) Difference GMM or Blundell-Bond (1998) System GMM
#' with Windmeijer (2005) two-step finite-sample covariance correction,
#' Hansen J overidentification test, and Arellano-Bond AR(1)/AR(2) diagnostics
#' (`so-panel::DynamicPanelGmm`).
#'
#' @param y Numeric response vector of length `n`.
#' @param entity_ids Entity/unit identifier vector of length `n`.
#' @param time_ids Non-negative integer time-period vector of length `n`.
#' @param x_exog Optional numeric matrix of strictly exogenous regressors
#'   (`n x k`).
#' @param method `"difference"` (Arellano-Bond, default) or `"system"`
#'   (Blundell-Bond).
#' @param lags_y Number of autoregressive lags of `y` (default `1L`).
#' @param two_step Logical; compute efficient two-step GMM? Default `TRUE`.
#' @param windmeijer Logical; apply Windmeijer (2005) finite-sample SE
#'   correction to two-step GMM? Default `TRUE`.
#' @param collapse Logical; collapse GMM lag-instrument matrix across time
#'   (Roodman 2009)? Default `FALSE`.
#' @param max_iv_lags Optional positive integer cap on GMM instrument lag depth.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param exog_names Optional character vector of exogenous regressor names.
#' @returns An S3 object of class `c("so_dynamic_panel_gmm", "so_panel_fit")`.
#' @export
so_dynamic_panel_gmm <- function(
  y,
  entity_ids,
  time_ids,
  x_exog = NULL,
  method = c("difference", "system"),
  lags_y = 1L,
  two_step = TRUE,
  windmeijer = TRUE,
  collapse = FALSE,
  max_iv_lags = NULL,
  level = 0.95,
  exog_names = NULL
) {
  method <- match.arg(method)
  raw <- rs_panel_dynamic_gmm(
    ensure_real_vec(y, "y"),
    entity_ids,
    time_ids,
    method,
    as.integer(lags_y)[1L],
    isTRUE(two_step),
    isTRUE(windmeijer),
    isTRUE(collapse),
    as.double(level)[1L],
    if (is.null(x_exog)) NULL else panel_ensure_design_matrix(x_exog, "x_exog", default_prefix = "x"),
    as_opt_int(max_iv_lags, "max_iv_lags"),
    if (is.null(exog_names)) NULL else as.character(exog_names)
  )
  if (!is.null(raw$hansen_j)) {
    raw$hansen_j <- new_so_htest(raw$hansen_j, extra_class = "so_hansen_j")
  }
  if (!is.null(raw$ar1_test)) {
    raw$ar1_test <- new_so_htest(raw$ar1_test, extra_class = "so_ab_ar_test")
  }
  if (!is.null(raw$ar2_test)) {
    raw$ar2_test <- new_so_htest(raw$ar2_test, extra_class = "so_ab_ar_test")
  }
  panel_wrap_fit(raw, "so_dynamic_panel_gmm", match.call())
}

# ============================================================================
# 3. Multi-Equation Systems & Asset Pricing (SUR, 3SLS, Fama-MacBeth)
# ============================================================================

#' Seemingly Unrelated Regressions (Zellner SUR / Iterated SUR) via StatOxide
#'
#' Fits a multi-equation SUR system via Cholesky-whitened stacked QR with
#' McElroy system R-squared and Breusch-Pagan cross-equation independence LM
#' test (`so-panel::SurModel`).
#'
#' @param equations A non-empty list of equation lists, each containing `y`
#'   (numeric vector of length `n`), `x` (numeric matrix `n x k_m`), and
#'   optional `name` and `col_names`.
#' @param iterated Logical; iterate FGLS covariance and parameters until
#'   convergence? Default `FALSE`.
#' @param debiased_sigma Logical; use small-sample denominator
#'   `sqrt((n - k_a)(n - k_b))` for residual covariance `sigma`? Default `FALSE`.
#' @param max_iter Maximum iterations when `iterated = TRUE` (default `100L`).
#' @param tol Infinity-norm parameter convergence tolerance (default `1e-10`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_sur", "so_panel_fit")`.
#' @export
so_sur <- function(
  equations,
  iterated = FALSE,
  debiased_sigma = FALSE,
  max_iter = 100L,
  tol = 1e-10,
  level = 0.95
) {
  eqs <- panel_normalize_equations(equations)
  raw <- rs_panel_sur(
    eqs,
    isTRUE(iterated),
    isTRUE(debiased_sigma),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.double(level)[1L]
  )
  raw$breusch_pagan_lm <- new_so_htest(raw$breusch_pagan_lm, extra_class = "so_bp_lm")
  panel_wrap_fit(raw, "so_sur", match.call())
}

#' Three-Stage Least Squares (Zellner-Theil 3SLS / Iterated 3SLS) via StatOxide
#'
#' Fits a multi-equation simultaneous system using system-wide exogenous
#' instruments (`so-panel::ThreeSlsModel`).
#'
#' @param equations A non-empty list of equation lists, each containing `y`,
#'   `x`, and optional `name` and `col_names`.
#' @param instruments Numeric matrix (`n x L`) of system-wide exogenous
#'   instruments.
#' @param iterated Logical; run iterated 3SLS until convergence? Default
#'   `FALSE`.
#' @param debiased_sigma Logical; use small-sample residual covariance
#'   denominator? Default `FALSE`.
#' @param max_iter Maximum iterations when `iterated = TRUE` (default `100L`).
#' @param tol Parameter convergence tolerance (default `1e-10`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_three_sls", "so_panel_fit")`.
#' @export
so_three_sls <- function(
  equations,
  instruments,
  iterated = FALSE,
  debiased_sigma = FALSE,
  max_iter = 100L,
  tol = 1e-10,
  level = 0.95
) {
  eqs <- panel_normalize_equations(equations)
  raw <- rs_panel_three_sls(
    eqs,
    panel_ensure_design_matrix(instruments, "instruments", default_prefix = "z"),
    isTRUE(iterated),
    isTRUE(debiased_sigma),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.double(level)[1L]
  )
  panel_wrap_fit(raw, "so_three_sls", match.call())
}

#' Two-Pass Fama-MacBeth Asset Pricing Estimator via StatOxide
#'
#' Runs Pass-1 time-series beta regressions and Pass-2 cross-sectional risk
#' premia regressions with classical Fama-MacBeth, Newey-West HAC, and
#' Shanken (1992) EIV-corrected standard errors plus the exact
#' Gibbons-Ross-Shanken (1989) F-test (`so-panel::FamaMacBeth`).
#'
#' @param returns Numeric excess-return matrix (`T x N`, periods by test assets).
#' @param factors Numeric risk-factor matrix (`T x K`, periods by factors).
#' @param time_ids Optional non-negative integer vector of length `T` ordering
#'   the time periods chronologically.
#' @param se_method Active SE method: `"fama_macbeth"` (default),
#'   `"newey_west"`, or `"shanken"`.
#' @param hac_lags Optional non-negative integer Newey-West lag truncation.
#' @param include_intercept Logical; include zero-beta intercept in Pass 2?
#'   Default `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param factor_names Optional character vector of `K` factor names.
#' @returns An S3 object of class `c("so_fama_macbeth", "so_panel_fit")`.
#' @export
so_fama_macbeth <- function(
  returns,
  factors,
  time_ids = NULL,
  se_method = c("fama_macbeth", "newey_west", "shanken"),
  hac_lags = NULL,
  include_intercept = TRUE,
  level = 0.95,
  factor_names = NULL
) {
  se_method <- match.arg(se_method)
  raw <- rs_panel_fama_macbeth(
    ensure_real_matrix(returns, "returns"),
    panel_ensure_design_matrix(factors, "factors", default_prefix = "f"),
    se_method,
    isTRUE(include_intercept),
    as.double(level)[1L],
    time_ids,
    as_opt_int(hac_lags, "hac_lags"),
    if (is.null(factor_names)) NULL else as.character(factor_names)
  )
  if (!is.null(raw$grs_test)) {
    raw$grs_test <- new_so_htest(raw$grs_test, extra_class = "so_grs_test")
  }
  panel_wrap_fit(raw, "so_fama_macbeth", match.call())
}

# ============================================================================
# 4. Staggered DiD, Event Study, HonestDiD & Synthetic DiD / ASCM
# ============================================================================

#' Canonical Two-Way Fixed Effects Event Study via StatOxide
#'
#' Estimates dynamic leads and lags relative to `ref_period` with unit and time
#' fixed effects, optional endpoint binning, and a joint pre-trend Wald F-test
#' (`so-panel::EventStudy`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param unit_id Unit identifier vector of length `n`.
#' @param time_id Non-negative integer time-period vector of length `n`.
#' @param first_treat Integer first-treatment period per observation (`0` or
#'   `NA` for never-treated units).
#' @param ref_period Integer omitted reference event time (default `-1L`).
#' @param min_event Optional integer lower binning endpoint for leads.
#' @param max_event Optional integer upper binning endpoint for lags.
#' @param cluster_by_unit Logical; cluster standard errors by unit? Default
#'   `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_event_study", "so_panel_fit")`.
#' @export
so_event_study <- function(
  y,
  unit_id,
  time_id,
  first_treat,
  ref_period = -1L,
  min_event = NULL,
  max_event = NULL,
  cluster_by_unit = TRUE,
  level = 0.95
) {
  raw <- rs_panel_event_study(
    ensure_real_vec(y, "y"),
    unit_id,
    time_id,
    first_treat,
    as.integer(ref_period)[1L],
    isTRUE(cluster_by_unit),
    as.double(level)[1L],
    as_opt_int(min_event, "min_event"),
    as_opt_int(max_event, "max_event")
  )
  raw$estimates <- as.data.frame(raw$estimates, stringsAsFactors = FALSE)
  if (!is.null(raw$pretrend_test)) {
    raw$pretrend_test <- new_so_htest(raw$pretrend_test, extra_class = "so_pretrend_test")
  }
  panel_wrap_fit(raw, "so_event_study", match.call())
}

#' Sun & Abraham (2021) Interaction-Weighted Staggered DiD via StatOxide
#'
#' Estimates cohort-interacted event-study effects aggregated with exact
#' cohort-share weights and clustered Delta-method inference
#' (`so-panel::SunAbraham`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param unit_id Unit identifier vector of length `n`.
#' @param time_id Non-negative integer time-period vector of length `n`.
#' @param first_treat Integer first-treatment period per observation (`0` or
#'   `NA` for never-treated units).
#' @param ref_period Integer omitted reference event time (default `-1L`).
#' @param cluster_by_unit Logical; cluster standard errors by unit? Default
#'   `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_sun_abraham", "so_panel_fit")`.
#' @export
so_sun_abraham <- function(
  y,
  unit_id,
  time_id,
  first_treat,
  ref_period = -1L,
  cluster_by_unit = TRUE,
  level = 0.95
) {
  raw <- rs_panel_sun_abraham(
    ensure_real_vec(y, "y"),
    unit_id,
    time_id,
    first_treat,
    as.integer(ref_period)[1L],
    isTRUE(cluster_by_unit),
    as.double(level)[1L]
  )
  raw$estimates <- as.data.frame(raw$estimates, stringsAsFactors = FALSE)
  if (!is.null(raw$pretrend_test)) {
    raw$pretrend_test <- new_so_htest(raw$pretrend_test, extra_class = "so_pretrend_test")
  }
  panel_wrap_fit(raw, "so_sun_abraham", match.call())
}

#' Borusyak, Jaravel & Spiess (2024) Imputation DiD Estimator via StatOxide
#'
#' Fits unit and time fixed effects strictly on untreated observations and
#' imputes counterfactual outcomes with exact BJS Theorem-3 conservative
#' standard errors (`so-panel::BorusyakImputation`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param unit_id Unit identifier vector of length `n`.
#' @param time_id Non-negative integer time-period vector of length `n`.
#' @param first_treat Integer first-treatment period per observation (`0` or
#'   `NA` for never-treated units).
#' @param hdfe_tol Relative CG tolerance for untreated HDFE and variance
#'   weights (default `1e-10`).
#' @param hdfe_max_iter Maximum CG iterations (default `10000L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_borusyak_imputation", "so_panel_fit")`.
#' @export
so_borusyak_imputation <- function(
  y,
  unit_id,
  time_id,
  first_treat,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  level = 0.95
) {
  raw <- rs_panel_borusyak_imputation(
    ensure_real_vec(y, "y"),
    unit_id,
    time_id,
    first_treat,
    as.double(hdfe_tol)[1L],
    as.integer(hdfe_max_iter)[1L],
    as.double(level)[1L]
  )
  raw$dynamic_estimates <- as.data.frame(raw$dynamic_estimates, stringsAsFactors = FALSE)
  panel_wrap_fit(raw, "so_borusyak_imputation", match.call())
}

#' Arkhangelsky et al. (2021) Synthetic Difference-in-Differences via StatOxide
#'
#' Computes regularized simplex unit and time weights and estimates the
#' weighted two-way FE Synthetic DiD contrast with placebo, jackknife, or
#' bootstrap standard errors (`so-panel::SyntheticDid`).
#'
#' @param y_panel Numeric balanced panel outcome matrix (`N x T`).
#' @param treated_units Integer vector of 1-based row indices of treated units.
#' @param treat_time 1-based column index of the first treated period
#'   (must satisfy `3 <= treat_time <= T`).
#' @param se_method Variance estimator: `"placebo"` (default), `"jackknife"`,
#'   or `"bootstrap"`.
#' @param n_reps Replication count for `"placebo"` or `"bootstrap"` (default
#'   `200L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param zeta_unit Optional non-negative unit regularization parameter.
#' @param zeta_time Optional non-negative time regularization parameter.
#' @param ipm_tol Interior-point QP convergence tolerance (default `1e-10`).
#' @returns An S3 object of class `c("so_synthetic_did", "so_panel_fit")`.
#' @export
so_synthetic_did <- function(
  y_panel,
  treated_units,
  treat_time,
  se_method = c("placebo", "jackknife", "bootstrap"),
  n_reps = 200L,
  seed = 42L,
  level = 0.95,
  zeta_unit = NULL,
  zeta_time = NULL,
  ipm_tol = 1e-10
) {
  se_method <- match.arg(se_method)
  raw <- rs_panel_synthetic_did(
    ensure_real_matrix(y_panel, "y_panel"),
    treated_units,
    as.integer(treat_time)[1L],
    se_method,
    as.integer(n_reps)[1L],
    as.integer(seed)[1L],
    as.double(level)[1L],
    as.double(ipm_tol)[1L],
    panel_as_opt_double(zeta_unit, "zeta_unit"),
    panel_as_opt_double(zeta_time, "zeta_time")
  )
  panel_wrap_fit(raw, "so_synthetic_did", match.call())
}

#' Ben-Michael, Feller & Rothstein (2021) Ridge-Augmented Synthetic Control
#'
#' Computes base simplex SCM weights and Ridge bias-corrected ASCM weights
#' with optional leave-one-period-out cross-validated penalty selection
#' (`so-panel::AugmentedSynth`).
#'
#' @param y_panel Numeric balanced panel outcome matrix (`N x T`).
#' @param treated_unit 1-based row index of the treated unit.
#' @param treat_time 1-based column index of the first treated period.
#' @param lambda Optional positive Ridge penalty (defaults to LOO-CV selection).
#' @param scm_ridge Small stabilization ridge for base SCM QP (default `1e-10`).
#' @param ipm_tol Interior-point QP convergence tolerance (default `1e-10`).
#' @returns An S3 object of class `c("so_augmented_synth", "so_panel_fit")`.
#' @export
so_augmented_synth <- function(
  y_panel,
  treated_unit,
  treat_time,
  lambda = NULL,
  scm_ridge = 1e-10,
  ipm_tol = 1e-10
) {
  raw <- rs_panel_augmented_synth(
    ensure_real_matrix(y_panel, "y_panel"),
    as.integer(treated_unit)[1L],
    as.integer(treat_time)[1L],
    as.double(scm_ridge)[1L],
    as.double(ipm_tol)[1L],
    panel_as_opt_double(lambda, "lambda")
  )
  panel_wrap_fit(raw, "so_augmented_synth", match.call())
}

#' Rambachan & Roth (2023) HonestDiD Parallel-Trends Sensitivity Analysis
#'
#' Computes sharp identified sets, Imbens-Manski robust confidence intervals,
#' and breakdown values under relative-magnitudes or second-difference
#' smoothness restrictions via linear programming
#' (`so-panel::HonestDidSensitivity`).
#'
#' @param beta_hat Numeric vector of event-study estimates
#'   `c(beta_pre, beta_post)` omitting the reference period.
#' @param vcov Numeric covariance matrix of `beta_hat`.
#' @param n_pre Positive integer count of pre-treatment coefficients in
#'   `beta_hat`.
#' @param l_vec Numeric weight vector of length `length(beta_hat) - n_pre`
#'   defining the target post-treatment linear functional.
#' @param method Restriction class: `"relative_magnitudes"` (default) or
#'   `"smoothness"`.
#' @param m_bar Non-negative relative-magnitude bound (used when
#'   `method = "relative_magnitudes"`; default `1.0`).
#' @param m Non-negative second-difference smoothness bound (used when
#'   `method = "smoothness"`; default `0.0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_honest_did"`.
#' @export
so_honest_did <- function(
  beta_hat,
  vcov,
  n_pre,
  l_vec,
  method = c("relative_magnitudes", "smoothness"),
  m_bar = 1.0,
  m = 0.0,
  level = 0.95
) {
  method <- match.arg(method)
  raw <- rs_panel_honest_did(
    ensure_real_vec(beta_hat, "beta_hat"),
    ensure_real_matrix(vcov, "vcov"),
    as.integer(n_pre)[1L],
    ensure_real_vec(l_vec, "l_vec"),
    method,
    as.double(m_bar)[1L],
    as.double(m)[1L],
    as.double(level)[1L]
  )
  raw$call <- match.call()
  class(raw) <- "so_honest_did"
  raw
}

# ============================================================================
# 5. Panel, IV & RDD Diagnostic Hypothesis Tests
# ============================================================================

#' Hausman (1978) Specification Test (Fixed Effects vs. Random Effects)
#'
#' Computes the Hausman chi-squared specification test comparing Fixed Effects
#' and Random Effects estimators (`so-panel::hausman_test`). Accepts either
#' raw vectors and covariance matrices `(fe_beta, fe_vcov, re_beta, re_vcov)`
#' or two fitted StatOxide models `(fit_fe, fit_re)`.
#'
#' @param fe_beta Numeric vector of Fixed Effects coefficients, or a fitted
#'   Fixed Effects model object when `re_beta` and `re_vcov` are `NULL`.
#' @param fe_vcov Numeric covariance matrix for Fixed Effects, or a fitted
#'   Random Effects model object when `re_beta` and `re_vcov` are `NULL`.
#' @param re_beta Optional numeric vector of Random Effects coefficients.
#' @param re_vcov Optional numeric covariance matrix for Random Effects.
#' @returns An S3 object of class `c("so_hausman_test", "so_htest")`.
#' @export
so_hausman_test <- function(fe_beta, fe_vcov, re_beta = NULL, re_vcov = NULL) {
  if (
    is.null(re_beta) &&
      is.null(re_vcov) &&
      (inherits(fe_beta, "so_fit") || inherits(fe_beta, "so_panel_fit")) &&
      (inherits(fe_vcov, "so_fit") || inherits(fe_vcov, "so_panel_fit"))
  ) {
    b_fe <- coef(fe_beta)
    b_re <- coef(fe_vcov)
    v_fe <- vcov(fe_beta)
    v_re <- vcov(fe_vcov)
    common <- intersect(names(b_fe), names(b_re))
    if (length(common) == 0L) {
      stop("No shared coefficient names found between Fixed Effects and Random Effects models.", call. = FALSE)
    }
    fe_beta <- b_fe[common]
    fe_vcov <- v_fe[common, common, drop = FALSE]
    re_beta <- b_re[common]
    re_vcov <- v_re[common, common, drop = FALSE]
  }
  raw <- rs_panel_hausman_test(
    ensure_real_vec(fe_beta, "fe_beta"),
    ensure_real_matrix(fe_vcov, "fe_vcov"),
    ensure_real_vec(re_beta, "re_beta"),
    ensure_real_matrix(re_vcov, "re_vcov")
  )
  new_so_htest(raw, data_name = "FE vs RE", extra_class = "so_hausman_test")
}

#' Pesaran (2004, 2015) Cross-Sectional Dependence (CD) Test via StatOxide
#'
#' Tests for weak or strong cross-sectional dependence across panel entity
#' residual series (`so-panel::pesaran_cd_test`).
#'
#' @param residuals Numeric vector of panel residuals of length `n`.
#' @param entity_ids Entity/unit identifier vector of length `n`.
#' @param time_ids Non-negative integer time-period vector of length `n`.
#' @returns An S3 object of class `c("so_pesaran_cd_test", "so_htest")`.
#' @export
so_pesaran_cd_test <- function(residuals, entity_ids, time_ids) {
  raw <- rs_panel_pesaran_cd_test(
    ensure_real_vec(residuals, "residuals"),
    entity_ids,
    time_ids
  )
  new_so_htest(
    raw,
    data_name = deparse(substitute(residuals)),
    extra_class = "so_pesaran_cd_test"
  )
}

#' Cattaneo-Jansson-Ma (2020) RDD Density Manipulation Test via StatOxide
#'
#' Tests continuity of the running-variable density at `cutoff` without
#' pre-binning using local quadratic CDF estimation (`so-panel::rdd_density_test`).
#'
#' @param running_var Numeric running/forcing variable vector of length `n >= 20`.
#' @param cutoff Numeric threshold cutoff (default `0.0`).
#' @returns An S3 object of class `c("so_rdd_density_test", "so_htest")`
#'   including `density_left`, `density_right`, `diff`, `std_error`,
#'   `t_statistic`, `p_value`, `bandwidth_left`, `bandwidth_right`, `n_left`,
#'   `n_right`, `n_eff_left`, and `n_eff_right`.
#' @export
so_rdd_density_test <- function(running_var, cutoff = 0.0) {
  raw <- rs_panel_rdd_density_test(
    ensure_real_vec(running_var, "running_var"),
    as.double(cutoff)[1L]
  )
  ht <- new_so_htest(
    raw$test,
    data_name = deparse(substitute(running_var)),
    extra_class = "so_rdd_density_test"
  )
  ht$density_left <- raw$density_left
  ht$density_right <- raw$density_right
  ht$diff <- raw$diff
  ht$std_error <- raw$std_error
  ht$t_statistic <- raw$t_statistic
  ht$p_value <- raw$p_value
  ht$bandwidth_left <- raw$bandwidth_left
  ht$bandwidth_right <- raw$bandwidth_right
  ht$n_left <- raw$n_left
  ht$n_right <- raw$n_right
  ht$n_eff_left <- raw$n_eff_left
  ht$n_eff_right <- raw$n_eff_right
  ht
}

#' GMM C-Statistic (Difference-in-Sargan / Hansen J) Orthogonality Test
#'
#' Tests exogeneity of a subset of excluded instruments `suspect_indices`
#' (`so-panel::c_statistic`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param x_endog Numeric vector or matrix of endogenous regressors (`n x k`).
#' @param z_excl Numeric vector or matrix of excluded instruments (`n x l`).
#' @param suspect_indices Integer vector of 1-based column indices into
#'   `z_excl` whose orthogonality is tested.
#' @param x_exog Optional numeric vector or matrix of exogenous controls.
#' @param fe_groups Optional vector or list of absorbed fixed-effect groups.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period vector for `"DriscollKraay"`.
#' @param lags Optional integer lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov to PSD? Default `TRUE`.
#' @param weights Optional non-negative observation weights.
#' @param drop_singletons Logical; prune singleton FEs? Default `TRUE`.
#' @param nested_fe_dof_adjust Logical; adjust nested FE DOF? Default `TRUE`.
#' @param hdfe_tol HDFE CG convergence tolerance (default `1e-10`).
#' @param hdfe_max_iter Maximum HDFE CG iterations (default `10000L`).
#' @param small_sample Logical; finite-sample adjustment flag? Default `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_iv_c_statistic", "so_htest")`.
#' @export
so_iv_c_statistic <- function(
  y,
  x_endog,
  z_excl,
  suspect_indices,
  x_exog = NULL,
  fe_groups = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  drop_singletons = TRUE,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  small_sample = TRUE,
  level = 0.95
) {
  raw <- rs_panel_iv_c_statistic(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x_endog, "x_endog", default_prefix = "endog"),
    panel_ensure_design_matrix(z_excl, "z_excl", default_prefix = "z"),
    suspect_indices,
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    isTRUE(drop_singletons),
    isTRUE(nested_fe_dof_adjust),
    as.double(hdfe_tol)[1L],
    as.integer(hdfe_max_iter)[1L],
    isTRUE(small_sample),
    as.double(level)[1L],
    if (is.null(x_exog)) NULL else panel_ensure_design_matrix(x_exog, "x_exog", default_prefix = "exog"),
    panel_normalize_fe_groups(fe_groups),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  new_so_htest(raw, data_name = "IV instrument subset", extra_class = "so_iv_c_statistic")
}

#' GMM C-Statistic Endogeneity Test via StatOxide
#'
#' Tests whether `tested_endog_indices` (or all endogenous regressors when
#' `NULL`) can be treated as exogenous (`so-panel::endogeneity_c_statistic`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param x_endog Numeric vector or matrix of endogenous regressors (`n x k`).
#' @param z_excl Numeric vector or matrix of excluded instruments (`n x l`).
#' @param x_exog Optional numeric vector or matrix of exogenous controls.
#' @param tested_endog_indices Optional integer vector of 1-based column
#'   indices into `x_endog` to test (`NULL` tests all columns).
#' @param fe_groups Optional vector or list of absorbed fixed-effect groups.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period vector for `"DriscollKraay"`.
#' @param lags Optional integer lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov to PSD? Default `TRUE`.
#' @param weights Optional non-negative observation weights.
#' @param drop_singletons Logical; prune singleton FEs? Default `TRUE`.
#' @param nested_fe_dof_adjust Logical; adjust nested FE DOF? Default `TRUE`.
#' @param hdfe_tol HDFE CG convergence tolerance (default `1e-10`).
#' @param hdfe_max_iter Maximum HDFE CG iterations (default `10000L`).
#' @param small_sample Logical; finite-sample adjustment flag? Default `TRUE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_iv_endogeneity_c_statistic", "so_htest")`.
#' @export
so_iv_endogeneity_c_statistic <- function(
  y,
  x_endog,
  z_excl,
  x_exog = NULL,
  tested_endog_indices = NULL,
  fe_groups = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  drop_singletons = TRUE,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  small_sample = TRUE,
  level = 0.95
) {
  raw <- rs_panel_iv_endogeneity_c_statistic(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x_endog, "x_endog", default_prefix = "endog"),
    panel_ensure_design_matrix(z_excl, "z_excl", default_prefix = "z"),
    as.character(vcov)[1L],
    as.character(hac_kernel)[1L],
    isTRUE(small_sample_correction),
    isTRUE(clip_psd),
    isTRUE(drop_singletons),
    isTRUE(nested_fe_dof_adjust),
    as.double(hdfe_tol)[1L],
    as.integer(hdfe_max_iter)[1L],
    isTRUE(small_sample),
    as.double(level)[1L],
    if (is.null(x_exog)) NULL else panel_ensure_design_matrix(x_exog, "x_exog", default_prefix = "exog"),
    tested_endog_indices,
    panel_normalize_fe_groups(fe_groups),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  new_so_htest(raw, data_name = "IV endogeneity", extra_class = "so_iv_endogeneity_c_statistic")
}

# ============================================================================
# 6. S3 Methods for `so_panel_fit`, `so_prepared_feols`, and `so_honest_did`
# ============================================================================

#' @export
print.so_panel_fit <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_panel_fit <- function(object, ...) {
  b <- object$coefficients
  if (is.null(object$std_errors)) {
    coef_mat <- cbind(Estimate = b)
  } else {
    is_t <- identical(object$stat_kind, "t")
    stat_vec <- if (is_t) object$t_values else object$z_values
    stat_col <- if (is_t) "t value" else "z value"
    p_col <- if (is_t) "Pr(>|t|)" else "Pr(>|z|)"
    coef_mat <- cbind(b, object$std_errors, stat_vec, object$p_values)
    rownames(coef_mat) <- names(b)
    colnames(coef_mat) <- c("Estimate", "Std. Error", stat_col, p_col)
  }
  out <- list(
    call = object$call,
    coefficients = coef_mat,
    confint = object$conf_int,
    text = object$summary
  )
  class(out) <- "so_summary"
  out
}

#' @export
coef.so_panel_fit <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.so_panel_fit <- function(object, ...) {
  if (is.null(object$vcov)) {
    stop(
      sprintf("`vcov()` is not defined for objects of class `%s`.", class(object)[1L]),
      call. = FALSE
    )
  }
  object$vcov
}

#' @export
confint.so_panel_fit <- function(object, parm, level = 0.95, ...) {
  if (is.null(object$conf_int)) {
    stop(
      sprintf("`confint()` is not defined for objects of class `%s`.", class(object)[1L]),
      call. = FALSE
    )
  }
  ci <- if (!is.null(object$level) && isTRUE(all.equal(as.double(level)[1L], object$level))) {
    object$conf_int
  } else {
    alpha <- 1.0 - as.double(level)[1L]
    if (!is.finite(alpha) || alpha <= 0.0 || alpha >= 1.0) {
      stop("`level` must be strictly inside (0, 1).", call. = FALSE)
    }
    crit <- if (identical(object$stat_kind, "t") && !is.null(object$df_resid) && object$df_resid > 0) {
      stats::qt(1.0 - 0.5 * alpha, df = object$df_resid)
    } else if (identical(object$stat_kind, "t") && !is.null(object$n_periods) && object$n_periods > 1L) {
      stats::qt(1.0 - 0.5 * alpha, df = object$n_periods - 1.0)
    } else {
      stats::qnorm(1.0 - 0.5 * alpha)
    }
    b <- object$coefficients
    se <- object$std_errors
    mat <- cbind(b - crit * se, b + crit * se)
    rownames(mat) <- names(b)
    colnames(mat) <- sprintf("%.1f %%", 100 * c(0.5 * alpha, 1.0 - 0.5 * alpha))
    mat
  }
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
residuals.so_panel_fit <- function(object, ...) {
  if (is.null(object$residuals)) {
    stop(
      sprintf("`residuals()` is not defined for objects of class `%s`.", class(object)[1L]),
      call. = FALSE
    )
  }
  object$residuals
}

#' @export
nobs.so_panel_fit <- function(object, ...) {
  as.integer(object$nobs)
}

#' @export
print.so_prepared_feols <- function(x, ...) {
  cat(sprintf(
    "StatOxide PreparedFeOls (n_input = %d, n_active = %d, p = %d, rank = %d, absorbed_dof = %d, singletons_dropped = %d)\n",
    x$n_obs_input,
    x$nobs,
    x$n_features,
    x$rank,
    x$absorbed_dof,
    x$n_singletons_dropped
  ))
  invisible(x)
}

#' @export
print.so_honest_did <- function(x, ...) {
  cat(sprintf("StatOxide HonestDiD Sensitivity (%s)\n", x$method))
  cat(sprintf("  Point estimate : %.6f (SE = %.6f)\n", x$point_estimate, x$std_error))
  cat(sprintf("  Identified set : [%.6f, %.6f]\n", x$identified_set_lower, x$identified_set_upper))
  cat(sprintf(
    "  %.0f%% Robust CI  : [%.6f, %.6f]\n",
    100 * x$level,
    x$robust_ci[1L],
    x$robust_ci[2L]
  ))
  if (!is.null(x$breakdown_m)) {
    cat(sprintf("  Breakdown M*   : %.6f\n", x$breakdown_m))
  }
  invisible(x)
}

# ============================================================================
# Wave A3: HDFE GLM / PPML / NegBin, FixestMulti & Randomization Inference
# ============================================================================

#' High-Dimensional Fixed Effects Generalized Linear Model (`fixest::feglm`)
#'
#' Estimates multi-way absorbed fixed-effects Generalized Linear Models with
#' two-stage Correia-Guimaraes-Zylkin (2020) separation detection and exact
#' Expected Fisher Information (EIM) sandwich covariance via `so-panel::FeGlmModel`.
#'
#' @param formula An R `formula` or character string (supporting `| fe1 + fe2`,
#'   varying slopes `fe[z]` / `fe[[z]]`, interacted FEs `fe1^fe2`, `i(...)`,
#'   `sunab(...)`, and `offset(...)`).
#' @param data A `data.frame`, `tibble`, `data.table`, named `list`, or
#'   `{nanoarrow}` array/stream.
#' @param family GLM family name or base R `family` object (default `"poisson"`).
#' @param link Optional link function override (defaults to canonical link).
#' @param link_power Optional finite power exponent when `link = "power"`.
#' @param nb_alpha Overdispersion parameter `alpha > 0` for `family = "negbin"`
#'   (default `1.0`).
#' @param tweedie_power Variance power for `family = "tweedie"` (default `1.5`).
#' @param offset Optional numeric offset vector (or column name in `data`).
#' @param scale_method Dispersion scale rule: `"auto"` (default), `"pearson"`,
#'   `"deviance"`, or positive numeric string.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`, `"HC1"`,
#'   `"HC2"`-`"HC4"` (unabsorbed only), `"HAC"`, `"Cluster"`,
#'   `"MultiWayCluster"`, or `"DriscollKraay"`.
#' @param cluster Optional cluster grouping vector, list of vectors, or column
#'   name(s) in `data`.
#' @param time_ids Optional time-period vector (or column name in `data`) for
#'   `vcov = "DriscollKraay"`.
#' @param lags Optional non-negative integer lag truncation for `"HAC"` or
#'   `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply finite-sample cluster SSC?
#'   Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov onto PSD cone?
#'   Default `TRUE`.
#' @param weights Optional non-negative observation weights (or column name in
#'   `data`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, `"sampling"`, or `"uniform"`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @param drop_singletons Logical; iteratively prune 2-core singleton FEs?
#'   Default `TRUE`.
#' @param separation_check Separation detection mode: `"fe_and_relu"` (default),
#'   `"fe_only"`, or `"none"`.
#' @param nested_fe_dof_adjust Logical; adjust nested FE DoF in cluster SSC?
#'   Default `TRUE`.
#' @param tol IRLS convergence tolerance (default `1e-9`).
#' @param max_iter Maximum IRLS iterations (default `50L`).
#' @param hdfe_tol Inner HDFE CG tolerance upper bound (default `1e-11`).
#' @param hdfe_max_iter Maximum inner HDFE CG iterations (default `10000L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_feglm", "so_fit")`.
#' @export
so_feglm <- function(
  formula,
  data,
  family = "poisson",
  link = NULL,
  link_power = NULL,
  nb_alpha = 1.0,
  tweedie_power = 1.5,
  offset = NULL,
  scale_method = "auto",
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("omit", "raise", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95
) {
  miss_str <- panel_validate_missing_arg(missing)
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  fam_spec <- panel_resolve_glm_family_link(family, link)
  f_str <- canonicalize_formula(formula)
  tbl <- panel_validate_table(data, "data")
  aux <- panel_resolve_aux_cols(tbl, cluster, time_ids, weights, offset, formula_str = f_str)
  handle <- FeGlmHandle$fit_formula(
    f_str,
    aux$tbl,
    fam_spec$family,
    panel_ensure_scalar_real(nb_alpha, "nb_alpha"),
    panel_ensure_scalar_real(tweedie_power, "tweedie_power"),
    panel_ensure_scalar_chr(scale_method, "scale_method"),
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    fam_spec$link,
    panel_as_opt_double(link_power, "link_power"),
    if (is.null(aux$offset)) NULL else ensure_real_vec(aux$offset, "offset"),
    aux$cluster,
    aux$time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
    wt
  )
  panel_wrap_feglm(handle, match.call(), f_str, is_poisson = FALSE)
}

#' Matrix-Interface High-Dimensional Fixed Effects GLM (`so-panel::FeGlmModel`)
#'
#' Direct matrix escape hatch for [so_feglm()] accepting response `y`, predictor
#' matrix `x`, and fixed-effect grouping vectors `fe_groups`.
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric predictor matrix (`n x p`).
#' @param fe_groups A vector, list of grouping vectors (each of length `n`), or
#'   `NULL` for unabsorbed GLM.
#' @param family GLM family name or base R `family` object (default `"poisson"`).
#' @param link Optional link function override.
#' @param link_power Optional power link exponent.
#' @param nb_alpha Overdispersion parameter for `family = "negbin"` (default `1.0`).
#' @param tweedie_power Variance power for `family = "tweedie"` (default `1.5`).
#' @param offset Optional numeric offset vector of length `n`.
#' @param scale_method Dispersion scale method (default `"auto"`).
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period vector for `"DriscollKraay"`.
#' @param lags Optional lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov onto PSD cone? Default `TRUE`.
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics (default `"analytic"`).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or `"propagate"`.
#' @param drop_singletons Logical; prune singleton FEs? Default `TRUE`.
#' @param separation_check Separation check mode: `"fe_and_relu"` (default),
#'   `"fe_only"`, or `"none"`.
#' @param nested_fe_dof_adjust Logical; adjust nested FE DoF in cluster SSC? Default `TRUE`.
#' @param tol IRLS tolerance (default `1e-9`).
#' @param max_iter Maximum IRLS iterations (default `50L`).
#' @param hdfe_tol Inner HDFE CG tolerance (default `1e-11`).
#' @param hdfe_max_iter Maximum inner HDFE CG iterations (default `10000L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of predictor names.
#' @returns An S3 object of class `c("so_feglm", "so_fit")`.
#' @export
so_feglm_fit <- function(
  y,
  x,
  fe_groups = NULL,
  family = "poisson",
  link = NULL,
  link_power = NULL,
  nb_alpha = 1.0,
  tweedie_power = 1.5,
  offset = NULL,
  scale_method = "auto",
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95,
  col_names = NULL
) {
  miss_str <- panel_validate_missing_arg(missing, c("raise", "omit", "propagate"))
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  fam_spec <- panel_resolve_glm_family_link(family, link)
  fe_list <- if (is.null(fe_groups)) list() else panel_normalize_fe_groups(fe_groups)
  handle <- FeGlmHandle$fit_matrix(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    fe_list,
    fam_spec$family,
    panel_ensure_scalar_real(nb_alpha, "nb_alpha"),
    panel_ensure_scalar_real(tweedie_power, "tweedie_power"),
    panel_ensure_scalar_chr(scale_method, "scale_method"),
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    fam_spec$link,
    panel_as_opt_double(link_power, "link_power"),
    if (is.null(offset)) NULL else ensure_real_vec(offset, "offset"),
    panel_as_opt_chr_vec(col_names, "col_names"),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_feglm(handle, match.call(), NULL, is_poisson = FALSE)
}

#' High-Dimensional Fixed Effects Poisson / PPML (`fixest::fepois`)
#'
#' Estimates multi-way absorbed fixed-effects Poisson Pseudo-Maximum Likelihood
#' (Silva & Tenreyro 2006) with CGZ (2020) separation detection via
#' `so-panel::FePoissonModel`.
#'
#' @inheritParams so_feglm
#' @returns An S3 object of class `c("so_fepois", "so_feglm", "so_fit")`.
#' @export
so_fepois <- function(
  formula,
  data,
  offset = NULL,
  scale_method = "auto",
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("omit", "raise", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95
) {
  miss_str <- panel_validate_missing_arg(missing)
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  f_str <- canonicalize_formula(formula)
  tbl <- panel_validate_table(data, "data")
  aux <- panel_resolve_aux_cols(tbl, cluster, time_ids, weights, offset, formula_str = f_str)
  handle <- FeGlmHandle$fit_poisson_formula(
    f_str,
    aux$tbl,
    panel_ensure_scalar_chr(scale_method, "scale_method"),
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    if (is.null(aux$offset)) NULL else ensure_real_vec(aux$offset, "offset"),
    aux$cluster,
    aux$time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
    wt
  )
  panel_wrap_feglm(handle, match.call(), f_str, is_poisson = TRUE)
}

#' Matrix-Interface High-Dimensional Fixed Effects Poisson / PPML
#'
#' Direct matrix escape hatch for [so_fepois()] via `so-panel::FePoissonModel`.
#'
#' @inheritParams so_feglm_fit
#' @returns An S3 object of class `c("so_fepois", "so_feglm", "so_fit")`.
#' @export
so_fepois_fit <- function(
  y,
  x,
  fe_groups = NULL,
  offset = NULL,
  scale_method = "auto",
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95,
  col_names = NULL
) {
  miss_str <- panel_validate_missing_arg(missing, c("raise", "omit", "propagate"))
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  fe_list <- if (is.null(fe_groups)) list() else panel_normalize_fe_groups(fe_groups)
  handle <- FeGlmHandle$fit_poisson_matrix(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    fe_list,
    panel_ensure_scalar_chr(scale_method, "scale_method"),
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    if (is.null(offset)) NULL else ensure_real_vec(offset, "offset"),
    panel_as_opt_chr_vec(col_names, "col_names"),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_feglm(handle, match.call(), NULL, is_poisson = TRUE)
}

#' High-Dimensional Fixed Effects Negative Binomial NB2 (`fixest::fenegbin`)
#'
#' Estimates multi-way absorbed fixed-effects Negative Binomial (NB2) models
#' via alternating profile MLE with Step-0 overdispersion boundary score test
#' and Lawless (1987) Fisher-orthogonal covariance (`so-panel::FeNegBinModel`).
#'
#' @inheritParams so_feglm
#' @returns An S3 object of class `c("so_fenegbin", "so_fit")`.
#' @export
so_fenegbin <- function(
  formula,
  data,
  offset = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("omit", "raise", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95
) {
  miss_str <- panel_validate_missing_arg(missing)
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  f_str <- canonicalize_formula(formula)
  tbl <- panel_validate_table(data, "data")
  aux <- panel_resolve_aux_cols(tbl, cluster, time_ids, weights, offset, formula_str = f_str)
  handle <- FeNegBinHandle$fit_formula(
    f_str,
    aux$tbl,
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    if (is.null(aux$offset)) NULL else ensure_real_vec(aux$offset, "offset"),
    aux$cluster,
    aux$time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
    wt
  )
  panel_wrap_fenegbin(handle, match.call(), f_str)
}

#' Matrix-Interface High-Dimensional Fixed Effects Negative Binomial (NB2)
#'
#' Direct matrix escape hatch for [so_fenegbin()] via `so-panel::FeNegBinModel`.
#'
#' @inheritParams so_feglm_fit
#' @returns An S3 object of class `c("so_fenegbin", "so_fit")`.
#' @export
so_fenegbin_fit <- function(
  y,
  x,
  fe_groups = NULL,
  offset = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95,
  col_names = NULL
) {
  miss_str <- panel_validate_missing_arg(missing, c("raise", "omit", "propagate"))
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  fe_list <- if (is.null(fe_groups)) list() else panel_normalize_fe_groups(fe_groups)
  handle <- FeNegBinHandle$fit_matrix(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    fe_list,
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    if (is.null(offset)) NULL else ensure_real_vec(offset, "offset"),
    panel_as_opt_chr_vec(col_names, "col_names"),
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_fenegbin(handle, match.call(), NULL)
}

#' Multi-Estimation HDFE GLM (`so-panel::feglm_multi`)
#'
#' Expands a `fixest`-style multi-estimation formula (with optional `split` or
#' `fsplit`) and fits every specification with [so_feglm()] in deterministic
#' `(split) x (fe_branch) x (lhs) x (rhs_branch)` Cartesian order.
#'
#' @inheritParams so_feglm
#' @param split Optional scalar column name in `data` for per-level sample
#'   splitting (mutually exclusive with `fsplit`).
#' @param fsplit Optional scalar column name in `data` for full-sample plus
#'   per-level sample splitting (mutually exclusive with `split`).
#' @returns An S3 `"so_fixest_multi"` collection supporting `length()`, `[[`,
#'   `names()`, `print()`, and `so_etable()`.
#' @export
so_feglm_multi <- function(
  formula,
  data,
  family = "poisson",
  link = NULL,
  link_power = NULL,
  nb_alpha = 1.0,
  tweedie_power = 1.5,
  split = NULL,
  fsplit = NULL,
  offset = NULL,
  scale_method = "auto",
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("omit", "raise", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95
) {
  miss_str <- panel_validate_missing_arg(missing)
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  fam_spec <- panel_resolve_glm_family_link(family, link)
  f_str <- canonicalize_formula(formula)
  split_chr <- panel_as_opt_chr(split, "split")
  fsplit_chr <- panel_as_opt_chr(fsplit, "fsplit")
  tbl <- panel_validate_table(data, "data")
  split_col_active <- if (!is.null(split_chr)) split_chr else fsplit_chr
  aux <- panel_resolve_aux_cols(
    tbl, cluster, time_ids, weights, offset,
    formula_str = f_str, is_multi = TRUE, split_col = split_col_active
  )
  handle <- FixestMultiHandle$fit_feglm(
    f_str,
    aux$tbl,
    fam_spec$family,
    panel_ensure_scalar_real(nb_alpha, "nb_alpha"),
    panel_ensure_scalar_real(tweedie_power, "tweedie_power"),
    panel_ensure_scalar_chr(scale_method, "scale_method"),
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    split_chr,
    fsplit_chr,
    fam_spec$link,
    panel_as_opt_double(link_power, "link_power"),
    if (is.null(aux$offset)) NULL else ensure_real_vec(aux$offset, "offset"),
    aux$cluster,
    aux$time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
    wt
  )
  panel_wrap_fixest_multi(handle, "feglm", match.call(), is_poisson = FALSE)
}

#' Multi-Estimation HDFE Poisson / PPML (`so-panel::fepois_multi`)
#'
#' Expands a `fixest`-style multi-estimation formula (with optional `split` or
#' `fsplit`) and fits every specification with [so_fepois()].
#'
#' @inheritParams so_feglm_multi
#' @returns An S3 `"so_fixest_multi"` collection supporting `length()`, `[[`,
#'   `names()`, `print()`, and `so_etable()`.
#' @export
so_fepois_multi <- function(
  formula,
  data,
  split = NULL,
  fsplit = NULL,
  offset = NULL,
  scale_method = "auto",
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("omit", "raise", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95
) {
  miss_str <- panel_validate_missing_arg(missing)
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  f_str <- canonicalize_formula(formula)
  split_chr <- panel_as_opt_chr(split, "split")
  fsplit_chr <- panel_as_opt_chr(fsplit, "fsplit")
  tbl <- panel_validate_table(data, "data")
  split_col_active <- if (!is.null(split_chr)) split_chr else fsplit_chr
  aux <- panel_resolve_aux_cols(
    tbl, cluster, time_ids, weights, offset,
    formula_str = f_str, is_multi = TRUE, split_col = split_col_active
  )
  handle <- FixestMultiHandle$fit_fepois(
    f_str,
    aux$tbl,
    panel_ensure_scalar_chr(scale_method, "scale_method"),
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    split_chr,
    fsplit_chr,
    if (is.null(aux$offset)) NULL else ensure_real_vec(aux$offset, "offset"),
    aux$cluster,
    aux$time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
    wt
  )
  panel_wrap_fixest_multi(handle, "feglm", match.call(), is_poisson = TRUE)
}

#' Multi-Estimation HDFE Negative Binomial NB2 (`so-panel::fenegbin_multi`)
#'
#' Expands a `fixest`-style multi-estimation formula (with optional `split` or
#' `fsplit`) and fits every specification with [so_fenegbin()].
#'
#' @inheritParams so_feglm_multi
#' @returns An S3 `"so_fixest_multi"` collection supporting `length()`, `[[`,
#'   `names()`, `print()`, and `so_etable()`.
#' @export
so_fenegbin_multi <- function(
  formula,
  data,
  split = NULL,
  fsplit = NULL,
  offset = NULL,
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("omit", "raise", "propagate"),
  drop_singletons = TRUE,
  separation_check = c("fe_and_relu", "fe_only", "none"),
  nested_fe_dof_adjust = TRUE,
  tol = 1e-9,
  max_iter = 50L,
  hdfe_tol = 1e-11,
  hdfe_max_iter = 10000L,
  level = 0.95
) {
  miss_str <- panel_validate_missing_arg(missing)
  sep_str <- panel_validate_sep_arg(separation_check)
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  f_str <- canonicalize_formula(formula)
  split_chr <- panel_as_opt_chr(split, "split")
  fsplit_chr <- panel_as_opt_chr(fsplit, "fsplit")
  tbl <- panel_validate_table(data, "data")
  split_col_active <- if (!is.null(split_chr)) split_chr else fsplit_chr
  aux <- panel_resolve_aux_cols(
    tbl, cluster, time_ids, weights, offset,
    formula_str = f_str, is_multi = TRUE, split_col = split_col_active
  )
  handle <- FixestMultiHandle$fit_fenegbin(
    f_str,
    aux$tbl,
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    sep_str,
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    split_chr,
    fsplit_chr,
    if (is.null(aux$offset)) NULL else ensure_real_vec(aux$offset, "offset"),
    aux$cluster,
    aux$time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(aux$weights)) NULL else ensure_real_vec(aux$weights, "weights"),
    wt
  )
  panel_wrap_fixest_multi(handle, "fenegbin", match.call())
}

#' @export
length.so_fixest_multi <- function(x) {
  length(x$models)
}

#' @export
names.so_fixest_multi <- function(x) {
  x$model_names
}

#' @export
`[[.so_fixest_multi` <- function(x, i, ...) {
  if (length(list(...)) > 0L) {
    stop("`[[` on `so_fixest_multi` does not accept extra arguments.", call. = FALSE)
  }
  if (is.logical(i)) {
    stop("`so_fixest_multi` index must be a positive integer or model name, not logical.", call. = FALSE)
  }
  if (is.character(i)) {
    if (length(i) != 1L || is.na(i)) {
      stop("`so_fixest_multi` character index must be a single non-NA model name.", call. = FALSE)
    }
    pos <- match(i, x$model_names)
    if (is.na(pos)) {
      stop(sprintf("Model name `%s` not found in `so_fixest_multi`.", i), call. = FALSE)
    }
    return(x$models[[pos]])
  }
  idx <- ensure_scalar_int(i, "i")
  if (idx < 1L || idx > length(x$models)) {
    stop(
      sprintf("`so_fixest_multi` index %d out of range 1..%d.", idx, length(x$models)),
      call. = FALSE
    )
  }
  x$models[[idx]]
}

#' @export
`[.so_fixest_multi` <- function(x, i, ...) {
  if (length(list(...)) > 0L) {
    stop("`[` on `so_fixest_multi` does not accept extra arguments.", call. = FALSE)
  }
  if (missing(i)) {
    return(x$models)
  }
  if (is.logical(i) && anyNA(i)) {
    stop("`so_fixest_multi` logical index must not contain NA.", call. = FALSE)
  }
  if (is.character(i) && anyNA(i)) {
    stop("`so_fixest_multi` character index must not contain NA.", call. = FALSE)
  }
  if (is.numeric(i) && (anyNA(i) || any(!is.finite(i)) || any(i != trunc(i)))) {
    stop("`so_fixest_multi` numeric indices must be finite integers without NA.", call. = FALSE)
  }
  x$models[i]
}

#' @export
print.so_fixest_multi <- function(x, ...) {
  cat(x$.handle$etable("console"), "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_fixest_multi <- function(object, ...) {
  if (length(list(...)) > 0L) {
    stop("`summary()` on `so_fixest_multi` does not accept extra arguments.", call. = FALSE)
  }
  out <- list(
    raw_formula = object$raw_formula,
    model_names = object$model_names,
    formulas = object$formulas,
    n_models = length(object$models),
    text = object$.handle$etable("console")
  )
  class(out) <- "so_summary"
  out
}

#' Fast FWL Randomization Inference for HDFE Panel OLS (`so-panel::ritest_feols`)
#'
#' Runs Young (2019) randomization-$c$ (`stat_kind = "coef"`) or studentized
#' randomization-$t$ (`stat_kind = "t_stat"`) permutation inference for the
#' sharp hypothesis \eqn{H_0: \beta_d = \beta_{d,0}} in multi-way HDFE linear
#' models using single-factorization FWL projection (`so-panel::ritest_feols`).
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric design matrix (`n x p`).
#' @param fe_groups Optional vector or list of fixed-effect grouping vectors.
#' @param target_col 1-based column index of the permuted treatment regressor in
#'   `x` (default `1L`).
#' @param null_value Sharp null value \eqn{\beta_{d,0}} (default `0.0`).
#' @param n_reps Number of Monte Carlo permutations `B >= 19` (default `999L`).
#' @param seed Non-negative integer RNG seed (default `0L`).
#' @param scheme Permutation assignment design: `"unrestricted"` (default),
#'   `"within_strata"`, `"cluster"`, or `"within_strata_and_cluster"`.
#' @param strata Optional stratum vector required when `scheme` is
#'   `"within_strata"` or `"within_strata_and_cluster"`.
#' @param perm_clusters Optional cluster vector required when `scheme` is
#'   `"cluster"` or `"within_strata_and_cluster"`.
#' @param stat_kind Test statistic family: `"t_stat"` (default) or `"coef"`.
#' @param vcov Covariance estimator used when `stat_kind = "t_stat"` (default
#'   `"OLS"`).
#' @param cluster Optional SE cluster grouping vector or list of vectors.
#' @param time_ids Optional time-period vector for `"DriscollKraay"`.
#' @param lags Optional lag truncation for `"HAC"` or `"DriscollKraay"`.
#' @param hac_kernel Lag kernel for `"HAC"` (default `"bartlett"`).
#' @param small_sample_correction Logical; apply cluster SSC? Default `TRUE`.
#' @param clip_psd Logical; project multi-way cluster vcov onto PSD cone? Default `TRUE`.
#' @param weights Optional non-negative observation weights (`Uniform`,
#'   `Analytic`, or `Sampling`; `Frequency` is refused).
#' @param weight_type Observation weight semantics (default `"analytic"`).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or `"propagate"`.
#' @param drop_singletons Logical; prune singleton FEs? Default `TRUE`.
#' @param nested_fe_dof_adjust Logical; adjust nested FE DoF in cluster SSC? Default `TRUE`.
#' @param hdfe_tol HDFE CG convergence tolerance (default `1e-10`).
#' @param hdfe_max_iter Maximum HDFE CG iterations (default `10000L`).
#' @param level Confidence level in `(0, 1)` for Clopper-Pearson MC p-value CI
#'   (default `0.95`).
#' @param store_draws Logical; retain permutation test-statistic draws? Default `FALSE`.
#' @returns An S3 object of class `"so_ritest"`.
#' @export
so_ritest_feols <- function(
  y,
  x,
  fe_groups = NULL,
  target_col = 1L,
  null_value = 0.0,
  n_reps = 999L,
  seed = 0L,
  scheme = c("unrestricted", "within_strata", "cluster", "within_strata_and_cluster"),
  strata = NULL,
  perm_clusters = NULL,
  stat_kind = c("t_stat", "coef"),
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate"),
  drop_singletons = TRUE,
  nested_fe_dof_adjust = TRUE,
  hdfe_tol = 1e-10,
  hdfe_max_iter = 10000L,
  level = 0.95,
  store_draws = FALSE
) {
  if (!is.character(scheme) || length(scheme) == 0L || anyNA(scheme)) {
    stop("`scheme` must be a non-missing character string.", call. = FALSE)
  }
  scheme <- match.arg(scheme)
  if (!is.character(stat_kind) || length(stat_kind) == 0L || anyNA(stat_kind)) {
    stop("`stat_kind` must be 't_stat' or 'coef'.", call. = FALSE)
  }
  stat_kind <- match.arg(stat_kind)
  miss_str <- panel_validate_missing_arg(missing, c("raise", "omit", "propagate"))
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  raw <- rs_panel_ritest_feols(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    ensure_scalar_int(target_col, "target_col"),
    panel_ensure_scalar_real(null_value, "null_value"),
    ensure_scalar_int(n_reps, "n_reps"),
    ensure_scalar_int(seed, "seed"),
    scheme,
    stat_kind,
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    ensure_scalar_bool(drop_singletons, "drop_singletons"),
    ensure_scalar_bool(nested_fe_dof_adjust, "nested_fe_dof_adjust"),
    panel_ensure_scalar_real(hdfe_tol, "hdfe_tol"),
    ensure_scalar_int(hdfe_max_iter, "hdfe_max_iter"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    ensure_scalar_bool(store_draws, "store_draws"),
    panel_normalize_fe_groups(fe_groups),
    strata,
    perm_clusters,
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_ritest(raw, match.call())
}

#' Fast FWL Randomization Inference for Linear OLS / WLS (`so-panel::ritest_ols`)
#'
#' Runs Young (2019) randomization-$c$ or studentized randomization-$t$
#' permutation inference for linear OLS / WLS models (`so-panel::ritest_ols`).
#'
#' @inheritParams so_ritest_feols
#' @returns An S3 object of class `"so_ritest"`.
#' @export
so_ritest_ols <- function(
  y,
  x,
  target_col = 1L,
  null_value = 0.0,
  n_reps = 999L,
  seed = 0L,
  scheme = c("unrestricted", "within_strata", "cluster", "within_strata_and_cluster"),
  strata = NULL,
  perm_clusters = NULL,
  stat_kind = c("t_stat", "coef"),
  vcov = "OLS",
  cluster = NULL,
  time_ids = NULL,
  lags = NULL,
  hac_kernel = "bartlett",
  small_sample_correction = TRUE,
  clip_psd = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  missing = c("raise", "omit", "propagate"),
  level = 0.95,
  store_draws = FALSE
) {
  if (!is.character(scheme) || length(scheme) == 0L || anyNA(scheme)) {
    stop("`scheme` must be a non-missing character string.", call. = FALSE)
  }
  scheme <- match.arg(scheme)
  if (!is.character(stat_kind) || length(stat_kind) == 0L || anyNA(stat_kind)) {
    stop("`stat_kind` must be 't_stat' or 'coef'.", call. = FALSE)
  }
  stat_kind <- match.arg(stat_kind)
  miss_str <- panel_validate_missing_arg(missing, c("raise", "omit", "propagate"))
  wt <- panel_validate_weight_type(weights, weight_type, missing(weight_type))
  raw <- rs_panel_ritest_ols(
    ensure_real_vec(y, "y"),
    panel_ensure_design_matrix(x, "x"),
    ensure_scalar_int(target_col, "target_col"),
    panel_ensure_scalar_real(null_value, "null_value"),
    ensure_scalar_int(n_reps, "n_reps"),
    ensure_scalar_int(seed, "seed"),
    scheme,
    stat_kind,
    panel_ensure_scalar_chr(vcov, "vcov"),
    panel_ensure_scalar_chr(hac_kernel, "hac_kernel"),
    ensure_scalar_bool(small_sample_correction, "small_sample_correction"),
    ensure_scalar_bool(clip_psd, "clip_psd"),
    panel_ensure_scalar_real(level, "level"),
    miss_str,
    ensure_scalar_bool(store_draws, "store_draws"),
    strata,
    perm_clusters,
    cluster,
    time_ids,
    as_opt_int(lags, "lags"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  panel_wrap_ritest(raw, match.call())
}

#' @export
print.so_ritest <- function(x, ...) {
  cat(sprintf("StatOxide Randomization Inference (%s)\n", x$stat_kind))
  cat(sprintf(
    "  Observed coef : %.6f (null = %.6f)\n",
    x$observed_coef,
    x$null_value
  ))
  cat(sprintf(
    "  Observed stat : %.6f\n  RI p-value    : %.6g (MC SE = %.6g, CI = [%.6g, %.6g])\n",
    x$observed_stat,
    x$p_value,
    x$mc_se,
    x$p_value_ci[1L],
    x$p_value_ci[2L]
  ))
  cat(sprintf(
    "  Replications  : %d valid / %d requested (%d degenerate skipped)\n",
    x$n_reps_valid,
    x$n_reps_requested,
    x$n_degenerate_skipped
  ))
  invisible(x)
}

# ============================================================================
# 10. Nonlinear GMM (`NonlinearGmmModel`) & Owen (2001) Empirical Likelihood
# ============================================================================

#' Nonlinear Generalized Method of Moments (`NonlinearGmmModel`)
#'
#' Estimates nonlinear GMM models (`"one_step"`, `"two_step"`, `"iterated"`, or
#' continuously updated `"cue"`) with HC0, clustered, or Newey-West HAC moment
#' covariances, Hansen J overidentification tests, and Difference-in-Sargan
#' C-tests via `so-panel`.
#'
#' @param data Numeric vector or `(n x d)` numeric matrix passed to `moments_fn`.
#' @param moments_fn R function `function(data, theta)` returning an `(n x q)`
#'   numeric matrix of per-observation moment conditions (or length-`n` vector
#'   when `q = 1`).
#' @param theta_init Numeric vector of initial parameter values.
#' @param n_moments Optional positive integer number of moment conditions `q`
#'   (inferred automatically by probing `moments_fn` when `NULL`).
#' @param weighting GMM weighting scheme: `"two_step"` (default), `"one_step"`,
#'   `"iterated"`, or `"cue"`.
#' @param moment_cov Moment covariance estimator: `"hc0"` (default), `"cluster"`,
#'   or `"newey_west"`.
#' @param clusters Optional cluster grouping vector required when
#'   `moment_cov = "cluster"`.
#' @param newey_west_lags Optional non-negative integer bandwidth when
#'   `moment_cov = "newey_west"`.
#' @param centered_moment_cov Logical; center moments when computing the moment
#'   covariance matrix? Default `FALSE`.
#' @param efficient_vcov Logical; use the efficient asymptotic covariance formula
#'   for multi-step / CUE estimators? Default `TRUE`.
#' @param init_weight Optional `(q x q)` symmetric positive-definite initial
#'   weight matrix `W0`.
#' @param jac_fn Optional R function `function(data, theta)` returning either a
#'   list of `p` `(n x q)` numeric matrices or a `(p, n, q)` 3D numeric array of
#'   analytical moment Jacobians `dg_{i,m}/dtheta_k`.
#' @param iterated_max_iter Maximum outer iterations when `weighting = "iterated"`
#'   (default `25L`).
#' @param iterated_tol Outer convergence tolerance when `weighting = "iterated"`
#'   (default `1e-7`).
#' @param max_iter Maximum inner optimizer iterations (default `400L`).
#' @param tol Optimizer gradient tolerance (default `1e-9`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param param_names Optional character vector of parameter names.
#' @returns An S3 object of class `c("so_nonlinear_gmm", "so_panel_fit")`.
#' @export
so_nonlinear_gmm <- function(
  data,
  moments_fn,
  theta_init,
  n_moments = NULL,
  weighting = c("two_step", "one_step", "iterated", "cue"),
  moment_cov = c("hc0", "cluster", "newey_west"),
  clusters = NULL,
  newey_west_lags = NULL,
  centered_moment_cov = FALSE,
  efficient_vcov = TRUE,
  init_weight = NULL,
  jac_fn = NULL,
  iterated_max_iter = 25L,
  iterated_tol = 1e-7,
  max_iter = 400L,
  tol = 1e-9,
  level = 0.95,
  param_names = NULL
) {
  if (!is.function(moments_fn)) {
    stop("`moments_fn` must be an R function(data, theta).", call. = FALSE)
  }
  if (!is.null(jac_fn) && !is.function(jac_fn)) {
    stop("`jac_fn` must be an R function(data, theta) or NULL.", call. = FALSE)
  }
  weighting <- match.arg(weighting)
  moment_cov <- match.arg(moment_cov)
  data_mat <- panel_ensure_design_matrix(data, "data")
  handle <- NonlinearGmmHandle$fit(
    data_mat,
    moments_fn,
    ensure_real_vec(theta_init, "theta_init"),
    weighting,
    moment_cov,
    ensure_scalar_bool(centered_moment_cov, "centered_moment_cov"),
    ensure_scalar_bool(efficient_vcov, "efficient_vcov"),
    ensure_scalar_int(iterated_max_iter, "iterated_max_iter"),
    panel_ensure_scalar_real(iterated_tol, "iterated_tol"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(tol, "tol"),
    panel_ensure_scalar_real(level, "level"),
    as_opt_int(n_moments, "n_moments"),
    clusters,
    as_opt_int(newey_west_lags, "newey_west_lags"),
    if (is.null(init_weight)) NULL else ensure_real_matrix(init_weight, "init_weight"),
    jac_fn,
    panel_as_opt_chr_vec(param_names, "param_names")
  )
  raw <- handle$to_list()
  raw$.handle <- handle
  raw$moments_fn <- moments_fn
  raw$jac_fn <- jac_fn
  panel_wrap_fit(raw, "so_nonlinear_gmm", match.call())
}

#' Difference-in-Sargan C-Test for Fitted Nonlinear GMM (`so_nonlinear_gmm`)
#'
#' Tests the validity of a suspect subset of moment conditions (`1`-based column
#' indices) holding the full-model moment covariance matrix fixed so
#' `C = J_full - J_kept >= 0` is algebraically guaranteed.
#'
#' @param fit A fitted `"so_nonlinear_gmm"` object.
#' @param data Numeric vector or `(n x d)` matrix used for estimation.
#' @param suspect_moment_indices Integer vector of 1-based suspect moment indices.
#' @param moments_fn Optional override moment function (defaults to `fit$moments_fn`).
#' @param jac_fn Optional override Jacobian function (defaults to `fit$jac_fn`).
#' @returns An S3 `"so_htest"` object.
#' @export
so_nonlinear_gmm_c_test <- function(
  fit,
  data,
  suspect_moment_indices,
  moments_fn = NULL,
  jac_fn = NULL
) {
  if (!inherits(fit, "so_nonlinear_gmm") || is.null(fit$.handle)) {
    stop("`fit` must be a fitted `so_nonlinear_gmm` object.", call. = FALSE)
  }
  mf <- if (is.null(moments_fn)) fit$moments_fn else moments_fn
  jf <- if (is.null(jac_fn)) fit$jac_fn else jac_fn
  if (!is.function(mf)) {
    stop("`moments_fn` must be an R function.", call. = FALSE)
  }
  if (!is.null(jf) && !is.function(jf)) {
    stop("`jac_fn` must be an R function or NULL.", call. = FALSE)
  }
  raw <- fit$.handle$c_test(
    panel_ensure_design_matrix(data, "data"),
    ensure_int_vec(suspect_moment_indices, "suspect_moment_indices"),
    mf,
    jf
  )
  new_so_htest(raw)
}

#' Owen (2001) Empirical Likelihood for General Estimating Equations
#'
#' Evaluates the Wilks empirical likelihood ratio statistic `-2 log R`,
#' probability weights, dual multiplier `lambda`, convex-hull feasibility, and
#' optional DiCiccio-Hall-Romano Bartlett correction for an `(n x q)` moment
#' matrix `g` (`so-panel::empirical_likelihood_estimating_eq`).
#'
#' @param g Numeric vector or `(n x q)` numeric matrix of estimating-equation values.
#' @param max_iter Maximum damped Newton iterations (default `100L`).
#' @param tol Dual optimality tolerance (default `1e-11`).
#' @param bartlett Logical; apply Bartlett correction? Default `FALSE`.
#' @returns An S3 object of class `"so_el"`.
#' @export
so_el_estimating_eq <- function(g, max_iter = 100L, tol = 1e-11, bartlett = FALSE) {
  raw <- rs_panel_el_estimating_eq(
    panel_ensure_design_matrix(g, "g"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_bool(bartlett, "bartlett")
  )
  raw$call <- match.call()
  class(raw) <- "so_el"
  raw
}

#' Owen (2001) Empirical Likelihood for Multivariate Mean `E[X] = mu0`
#'
#' @param x Numeric vector or `(n x q)` data matrix.
#' @param mu0 Numeric hypothesized mean vector of length `q`.
#' @param max_iter Maximum damped Newton iterations (default `100L`).
#' @param tol Dual optimality tolerance (default `1e-11`).
#' @param bartlett Logical; apply Bartlett correction? Default `FALSE`.
#' @returns An S3 object of class `"so_el"`.
#' @export
so_el_mean <- function(x, mu0, max_iter = 100L, tol = 1e-11, bartlett = FALSE) {
  raw <- rs_panel_el_mean(
    panel_ensure_design_matrix(x, "x"),
    ensure_real_vec(mu0, "mu0"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_bool(bartlett, "bartlett")
  )
  raw$call <- match.call()
  class(raw) <- "so_el"
  raw
}

#' Owen (2001) Empirical Likelihood for Univariate Mean `E[X] = mu0`
#'
#' @param x Numeric sample vector.
#' @param mu0 Scalar hypothesized mean.
#' @param max_iter Maximum damped Newton iterations (default `100L`).
#' @param tol Dual optimality tolerance (default `1e-11`).
#' @param bartlett Logical; apply Bartlett correction? Default `FALSE`.
#' @returns An S3 object of class `"so_el"`.
#' @export
so_el_mean_1d <- function(x, mu0, max_iter = 100L, tol = 1e-11, bartlett = FALSE) {
  raw <- rs_panel_el_mean_1d(
    ensure_real_vec(x, "x"),
    panel_ensure_scalar_real(mu0, "mu0"),
    ensure_scalar_int(max_iter, "max_iter"),
    panel_ensure_scalar_real(tol, "tol"),
    ensure_scalar_bool(bartlett, "bartlett")
  )
  raw$call <- match.call()
  class(raw) <- "so_el"
  raw
}

#' Exact 1D Profile Empirical Likelihood Confidence Interval for the Mean
#'
#' Computes the exact `(1 - alpha)` profile empirical likelihood confidence
#' interval for a univariate population mean with optional Bartlett correction
#' (`so-panel::el_mean_ci`).
#'
#' @param x Numeric sample vector.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param bartlett Logical; apply Bartlett correction? Default `FALSE`.
#' @returns An S3 object of class `"so_el_ci"`.
#' @export
so_el_mean_ci <- function(x, level = 0.95, bartlett = FALSE) {
  raw <- rs_panel_el_mean_ci(
    ensure_real_vec(x, "x"),
    panel_ensure_scalar_real(level, "level"),
    ensure_scalar_bool(bartlett, "bartlett")
  )
  raw$call <- match.call()
  class(raw) <- "so_el_ci"
  raw
}

#' @export
print.so_el <- function(x, ...) {
  cat(sprintf(
    "StatOxide Empirical Likelihood (df = %d, in_hull = %s, converged = %s)\n",
    x$df,
    if (isTRUE(x$in_convex_hull)) "TRUE" else "FALSE",
    if (isTRUE(x$converged)) "TRUE" else "FALSE"
  ))
  cat(sprintf("  -2 log R : %.6f (p-value = %.6g)\n", x$neg_two_log_r, x$p_value))
  if (!is.null(x$neg_two_log_r_bartlett)) {
    cat(sprintf(
      "  Bartlett : %.6f (factor = %.6f)\n",
      x$neg_two_log_r_bartlett,
      x$bartlett_factor
    ))
  }
  invisible(x)
}

#' @export
print.so_el_ci <- function(x, ...) {
  cat(sprintf(
    "StatOxide Empirical Likelihood %.1f%% Mean CI (bartlett = %s): [%.6f, %.6f]\n",
    100.0 * x$level,
    if (isTRUE(x$bartlett)) "TRUE" else "FALSE",
    x$lower,
    x$upper
  ))
  invisible(x)
}
