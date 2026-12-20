#' StatOxide Native Core Version
#'
#' Returns the semantic version string of the linked pure-Rust `so-core` crate.
#'
#' @returns A length-1 character vector (e.g. `"0.7.0"`).
#' @export
so_version <- function() {
  rs_so_version()
}

#' StatOxide Build and Crate Information
#'
#' Reports the linked StatOxide core version, Wave coverage status, Rust build
#' profile, binding framework, and active pure-Rust crates.
#'
#' @returns A named list containing `version`, `wave`, `build_mode`, `binding`,
#'   `crates`, and `json`.
#' @export
so_info <- function() {
  rs_so_info()
}

#' Inspect Tabular Data Ingestion and R Missing-Sentinel Diagnostics
#'
#' Passes a tabular R object (`data.frame`, `tibble`, `data.table`, named `list`,
#' or `{nanoarrow}` array/stream) through StatOxide's explicit `na_bridge`
#' validator and reports column types, `NA`/`NaN` counts, and categorical levels.
#'
#' @param data A tabular object accepted by [as_so_table()].
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`. Non-finite `Inf`/`-Inf` values are always rejected.
#' @returns A named list with `nrows`, `ncols`, `columns`, `dtypes`,
#'   `na_counts`, `nan_counts`, and `categories`.
#' @export
so_ingest_table_summary <- function(data, missing = c("omit", "raise", "propagate")) {
  missing <- match.arg(missing)
  tbl <- as_so_table(data)
  rs_so_ingest_table_summary(tbl, missing)
}

#' Materialize a Wilkinson-Rogers Formula via `so-formula`
#'
#' Compiles an R formula string or object directly in Rust using `so-formula`,
#' producing the exact design matrix `x`, optional response vector `y`,
#' predictor names, and 1-based kept row indices.
#'
#' @param formula An R `formula` or formula character string.
#' @param data A tabular object accepted by [as_so_table()].
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @returns A named list with `x` (numeric matrix), `y` (numeric vector or
#'   `NULL`), `col_names`, and `kept_rows`.
#' @export
so_materialize_formula <- function(formula, data, missing = c("omit", "raise", "propagate")) {
  missing <- match.arg(missing)
  f_str <- canonicalize_formula(formula)
  tbl <- as_so_table(data)
  rs_formula_materialize(f_str, tbl, missing)
}
