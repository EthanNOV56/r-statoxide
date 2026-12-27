# Layer 1 API: Multi-Model Publication Tables (`so_core::table::etable`)

#' Multi-Model Publication Comparison Table (`etable`) via StatOxide
#'
#' Aligns parameter estimates, significance stars, uncertainty sub-rows,
#' absorbed fixed-effects rows, and model-fit diagnostics across one or more
#' fitted StatOxide models (`so_ols`, `so_glm`, `so_feols`, `so_feglm`,
#' `so_fepois`, `so_fenegbin`, `so_fixest_multi`, `so_iv`, `so_cox`, `so_aft`),
#' delegating directly to `so_core::table::etable` with zero duplicated
#' formatting logic.
#'
#' @param models A fitted StatOxide model (`so_fit`), a `so_fixest_multi`
#'   collection, or a list of fitted StatOxide models (`so_ols`, `so_glm`,
#'   `so_feols`, `so_feglm`, `so_fepois`, `so_fenegbin`, `so_fixest_multi`,
#'   `so_iv`, `so_cox`, `so_aft`). When `models` is a named list (or a
#'   `so_fixest_multi` collection) and `names` is `NULL`, those names are used
#'   as column headers.
#' @param names Optional character vector of custom column header labels
#'   matching `length(models)`.
#' @param title Optional scalar character table title / caption.
#' @param fmt Output format: `"console"` (default), `"markdown"`, `"latex"`,
#'   `"html"`, or `"typst"`.
#' @param stars Significance-star preset: `"default"` (R `stats`: `*** < 0.001`,
#'   `** < 0.01`, `* < 0.05`, `. < 0.10`), `"econ"` (`fixest`/Stata: `*** < 0.01`,
#'   `** < 0.05`, `* < 0.10`), or `"none"`. Logical `TRUE`/`FALSE` are also
#'   accepted as aliases for `"default"`/`"none"`.
#' @param uncertainty Uncertainty metric shown below each estimate: `"se"`
#'   (default, standard errors in parentheses), `"t"` (test statistics in square
#'   brackets), `"ci"` (confidence intervals in square brackets), or `"p"`
#'   (p-values in parentheses).
#' @param digits Non-negative integer decimal digits in `0..=15` (default `4L`).
#' @param keep Optional character vector of canonical parameter names to retain.
#' @param drop Optional character vector of canonical parameter names to omit.
#' @param rename Optional named character vector mapping canonical parameter
#'   names (names) to display labels (values).
#' @param notes Optional character vector of custom table footnotes.
#' @param intercept_pos Ordering rule for intercept terms: `"first"` (default),
#'   `"last"`, or `"as_seen"`.
#' @param fe_display Absorbed fixed-effects display style: `"checkmark"`
#'   (default, `"Yes"`/`"No"`), `"count"` (`"Yes (G)"`/`"No"`), or `"none"`
#'   (suppress absorbed fixed-effects rows).
#' @returns A length-1 character string containing the rendered publication
#'   table.
#' @export
so_etable <- function(
  models,
  names = NULL,
  title = NULL,
  fmt = c("console", "markdown", "latex", "html", "typst"),
  stars = c("default", "econ", "none"),
  uncertainty = c("se", "t", "ci", "p"),
  digits = 4L,
  keep = NULL,
  drop = NULL,
  rename = NULL,
  notes = NULL,
  intercept_pos = c("first", "last", "as_seen"),
  fe_display = c("checkmark", "count", "none")
) {
  fmt <- match.arg(fmt)
  if (is.null(stars) || identical(stars, FALSE)) {
    stars <- "none"
  } else if (identical(stars, TRUE)) {
    stars <- "default"
  } else {
    stars <- match.arg(stars)
  }
  uncertainty <- match.arg(uncertainty)
  intercept_pos <- match.arg(intercept_pos)
  fe_display <- match.arg(fe_display)

  if (
    is.logical(digits) ||
      !is.numeric(digits) ||
      length(digits) != 1L ||
      is.na(digits) ||
      !is.finite(digits) ||
      digits < 0 ||
      digits != floor(digits)
  ) {
    stop("`digits` must be a single non-negative integer in 0..=15.", call. = FALSE)
  }
  digits_int <- as.integer(digits)

  if (!is.null(title)) {
    if (!is.character(title) || length(title) != 1L || is.na(title)) {
      stop("`title` must be a single non-missing character string or NULL.", call. = FALSE)
    }
  }
  if (!is.null(names)) {
    if (!is.character(names)) {
      stop("`names` must be a character vector or NULL.", call. = FALSE)
    }
  }
  if (!is.null(keep)) {
    if (!is.character(keep)) {
      stop("`keep` must be a character vector or NULL.", call. = FALSE)
    }
  }
  if (!is.null(drop)) {
    if (!is.character(drop)) {
      stop("`drop` must be a character vector or NULL.", call. = FALSE)
    }
  }
  if (!is.null(notes)) {
    if (!is.character(notes)) {
      stop("`notes` must be a character vector or NULL.", call. = FALSE)
    }
  }

  rename_keys <- NULL
  rename_vals <- NULL
  if (!is.null(rename)) {
    if (!is.character(rename)) {
      stop("`rename` must be a named character vector or NULL.", call. = FALSE)
    }
    rk <- base::names(rename)
    if (length(rename) > 0L && (is.null(rk) || any(!nzchar(rk)) || anyNA(rk))) {
      stop("`rename` must have non-empty, non-NA names mapping canonical terms to labels.", call. = FALSE)
    }
    if (length(rename) > 0L) {
      rename_keys <- as.character(rk)
      rename_vals <- unname(as.character(rename))
    }
  }

  if (inherits(models, "so_fixest_multi")) {
    model_list <- models$models
    if (is.null(names) && length(models$model_names) == length(model_list)) {
      names <- as.character(models$model_names)
    }
  } else if (inherits(models, "so_fit")) {
    model_list <- list(models)
  } else if (is.list(models)) {
    raw_names <- base::names(models)
    has_multi_elem <- any(vapply(models, inherits, logical(1L), what = "so_fixest_multi"))
    if (has_multi_elem) {
      model_list <- list()
      auto_names <- character(0L)
      all_named <- TRUE
      for (i in seq_along(models)) {
        elem <- models[[i]]
        if (inherits(elem, "so_fixest_multi")) {
          model_list <- c(model_list, elem$models)
          auto_names <- c(auto_names, as.character(elem$model_names))
        } else {
          model_list <- c(model_list, list(elem))
          nm_i <- if (!is.null(raw_names)) raw_names[i] else ""
          if (!nzchar(nm_i) || is.na(nm_i)) {
            all_named <- FALSE
          } else {
            auto_names <- c(auto_names, nm_i)
          }
        }
      }
      if (is.null(names) && all_named && length(auto_names) == length(model_list)) {
        names <- auto_names
      }
    } else {
      model_list <- models
      if (
        is.null(names) &&
          length(model_list) > 0L &&
          !is.null(raw_names) &&
          all(nzchar(raw_names)) &&
          !anyNA(raw_names)
      ) {
        names <- as.character(raw_names)
      }
    }
  } else {
    stop(
      "`models` must be a fitted `so_fit` model, a `so_fixest_multi` collection, or a list of fitted models.",
      call. = FALSE
    )
  }

  builder <- ModelTableHandle$new()
  for (i in seq_along(model_list)) {
    m <- model_list[[i]]
    if (inherits(m, "so_ols")) {
      builder$push_ols(m$.handle)
    } else if (inherits(m, "so_glm")) {
      builder$push_glm(m$.handle)
    } else if (inherits(m, "so_feols")) {
      builder$push_feols(m$.handle)
    } else if (inherits(m, "so_feglm")) {
      builder$push_feglm(m$.handle)
    } else if (inherits(m, "so_fenegbin")) {
      builder$push_fenegbin(m$.handle)
    } else if (inherits(m, "so_iv")) {
      builder$push_iv(m$.handle)
    } else if (inherits(m, "so_cox")) {
      builder$push_cox(m$.handle)
    } else if (inherits(m, "so_aft")) {
      builder$push_aft(m$.handle)
    } else {
      stop(
        sprintf(
          "`models[[%d]]` has unsupported class `%s`; expected so_ols, so_glm, so_feols, so_feglm, so_fepois, so_fenegbin, so_iv, so_cox, or so_aft.",
          i,
          paste(class(m), collapse = "/")
        ),
        call. = FALSE
      )
    }
  }

  builder$render(
    fmt,
    stars,
    uncertainty,
    digits_int,
    intercept_pos,
    fe_display,
    names,
    title,
    keep,
    drop,
    rename_keys,
    rename_vals,
    notes
  )
}
