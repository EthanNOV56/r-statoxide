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
#'   `"HC2"`, `"HC3"`, `"HC4"`, `"HAC"`, or `"Cluster"`.
#' @param cluster Optional cluster grouping vector (or column name in `data`)
#'   when `vcov = "Cluster"`.
#' @param lags Optional integer lag truncation when `vcov = "HAC"`.
#' @param drop_singletons Logical; iteratively prune singleton fixed-effect
#'   observations (Correia 2015)? Default `TRUE`.
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `c("so_feols", "so_fit")`.
#' @export
so_feols <- function(
  formula,
  data,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  drop_singletons = TRUE,
  missing = c("omit", "raise", "propagate")
) {
  missing <- match.arg(missing)
  f_str <- canonicalize_formula(formula)
  tbl <- as_so_table(data)
  if (is.character(cluster) && length(cluster) == 1L && cluster %in% names(tbl)) {
    cluster <- tbl[[cluster]]
  }
  handle <- FeolsHandle$fit_formula(
    f_str,
    tbl,
    as.character(vcov)[1L],
    isTRUE(drop_singletons),
    missing,
    cluster,
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      .handle = handle,
      call = match.call(),
      formula = f_str
    ),
    class = c("so_feols", "so_fit")
  )
}

#' Matrix-Interface High-Dimensional Fixed Effects Panel OLS
#'
#' Direct matrix escape hatch for `so_feols` accepting response `y`, predictor
#' matrix `x`, and a list of fixed-effect grouping vectors `fe_groups`.
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric predictor matrix (`n x p`).
#' @param fe_groups A vector or list of grouping vectors (each of length `n`) to
#'   absorb as fixed effects.
#' @param vcov Covariance estimator (default `"OLS"`).
#' @param cluster Optional cluster grouping vector of length `n`.
#' @param lags Optional integer lag truncation for `vcov = "HAC"`.
#' @param drop_singletons Logical; prune singleton fixed-effect observations?
#'   Default `TRUE`.
#' @param col_names Optional character vector of predictor names.
#' @returns An S3 object of class `c("so_feols", "so_fit")`.
#' @export
so_feols_fit <- function(
  y,
  x,
  fe_groups,
  vcov = "OLS",
  cluster = NULL,
  lags = NULL,
  drop_singletons = TRUE,
  col_names = NULL
) {
  if (!is.list(fe_groups)) {
    fe_groups <- list(fe_groups)
  }
  handle <- FeolsHandle$fit_matrix(
    ensure_real_vec(y, "y"),
    ensure_real_matrix(x, "x"),
    fe_groups,
    as.character(vcov)[1L],
    isTRUE(drop_singletons),
    col_names,
    cluster,
    as_opt_int(lags, "lags")
  )
  structure(
    list(
      .handle = handle,
      call = match.call(),
      formula = NULL
    ),
    class = c("so_feols", "so_fit")
  )
}
