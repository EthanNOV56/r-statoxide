# Internal & exported data/formula preparation helpers for statoxide.

canonicalize_formula <- function(formula) {
  if (inherits(formula, "formula")) {
    return(paste(deparse(formula, width.cutoff = 500L), collapse = " "))
  }
  if (is.character(formula) && length(formula) == 1L && !is.na(formula)) {
    return(formula)
  }
  stop("`formula` must be an R formula or a single character string.", call. = FALSE)
}

#' Normalize Tabular Objects for StatOxide Ingestion
#'
#' S3 generic accepting base R `data.frame`, `{tibble}`, `{data.table}`,
#' numeric `matrix`, named column `list`, and `{nanoarrow}` `nanoarrow_array` /
#' `nanoarrow_array_stream` objects, returning a column-list representation
#' suitable for zero-copy ingestion by StatOxide's Rust core.
#'
#' @param data A `data.frame`, `tibble`, `data.table`, `matrix`, named `list`
#'   of equal-length atomic/factor columns, or `{nanoarrow}` array/stream.
#' @param ... Additional arguments passed to S3 methods.
#' @returns A `data.frame` or named `list` ready for zero-copy StatOxide
#'   ingestion. Base `data.frame`, `tibble`, and `data.table` inputs are
#'   returned without copying numeric columns.
#' @export
as_so_table <- function(data, ...) {
  UseMethod("as_so_table")
}

#' @rdname as_so_table
#' @export
as_so_table.data.frame <- function(data, ...) {
  data
}

#' @rdname as_so_table
#' @export
as_so_table.matrix <- function(data, ...) {
  df <- as.data.frame(data, stringsAsFactors = FALSE)
  if (is.null(colnames(data))) {
    names(df) <- paste0("V", seq_len(ncol(data)))
  }
  df
}

#' @rdname as_so_table
#' @export
as_so_table.nanoarrow_array <- function(data, ...) {
  if (requireNamespace("nanoarrow", quietly = TRUE)) {
    return(as.data.frame(data))
  }
  method <- utils::getS3method("as.data.frame", "nanoarrow_array", optional = TRUE)
  if (is.function(method)) {
    return(method(data))
  }
  stop(
    "The `{nanoarrow}` package is required to ingest nanoarrow arrays/streams.",
    call. = FALSE
  )
}

#' @rdname as_so_table
#' @export
as_so_table.nanoarrow_array_stream <- function(data, ...) {
  if (requireNamespace("nanoarrow", quietly = TRUE)) {
    return(as.data.frame(data))
  }
  method <- utils::getS3method("as.data.frame", "nanoarrow_array_stream", optional = TRUE)
  if (is.function(method)) {
    return(method(data))
  }
  stop(
    "The `{nanoarrow}` package is required to ingest nanoarrow arrays/streams.",
    call. = FALSE
  )
}

#' @rdname as_so_table
#' @export
as_so_table.default <- function(data, ...) {
  if (is.list(data) && !is.null(names(data)) && all(nzchar(names(data)))) {
    return(data)
  }

  # Optional Arrow C Data Interface duck-typing when `{nanoarrow}` is installed.
  if (requireNamespace("nanoarrow", quietly = TRUE)) {
    stream <- tryCatch(
      nanoarrow::as_nanoarrow_array_stream(data),
      error = function(e) NULL
    )
    if (!is.null(stream)) {
      return(as.data.frame(stream))
    }
  }

  stop(
    "`data` must be a data.frame, tibble, data.table, matrix, named list of columns, or nanoarrow array/stream.",
    call. = FALSE
  )
}

ensure_real_vec <- function(x, name = "x") {
  if (is.object(x)) {
    stop(sprintf("`%s` must be an unclassed numeric vector (got S3 class %s).", name, paste(class(x), collapse = "/")), call. = FALSE)
  }
  if (is.double(x)) {
    return(x)
  }
  if (is.integer(x)) {
    return(as.double(x))
  }
  stop(sprintf("`%s` must be a numeric vector.", name), call. = FALSE)
}

ensure_real_matrix <- function(x, name = "x") {
  if (is.object(x)) {
    stop(sprintf("`%s` must be an unclassed numeric matrix (got S3 class %s).", name, paste(class(x), collapse = "/")), call. = FALSE)
  }
  if (!is.matrix(x)) {
    stop(sprintf("`%s` must be a numeric matrix.", name), call. = FALSE)
  }
  if (is.double(x)) {
    return(x)
  }
  if (is.integer(x)) {
    storage.mode(x) <- "double"
    return(x)
  }
  stop(sprintf("`%s` must be a numeric matrix.", name), call. = FALSE)
}

as_opt_int <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (
    is.object(x) ||
      is.logical(x) ||
      !is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !is.finite(x) ||
      x != trunc(x) ||
      abs(x) > .Machine$integer.max
  ) {
    stop(sprintf("`%s` must be a single finite integer or NULL.", name), call. = FALSE)
  }
  as.integer(x)
}

ensure_scalar_int <- function(x, name) {
  if (
    is.object(x) ||
      is.logical(x) ||
      !is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !is.finite(x) ||
      x != trunc(x) ||
      abs(x) > .Machine$integer.max
  ) {
    stop(sprintf("`%s` must be a single finite integer.", name), call. = FALSE)
  }
  as.integer(x)
}

ensure_scalar_bool <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be TRUE or FALSE (not NA).", name), call. = FALSE)
  }
  x
}

as_opt_bool <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be TRUE, FALSE, or NULL.", name), call. = FALSE)
  }
  x
}

ensure_scalar_real <- function(x, name) {
  if (is.object(x) || is.logical(x) || !is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite numeric value.", name), call. = FALSE)
  }
  as.double(x)[1L]
}

as_opt_real <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  ensure_scalar_real(x, name)
}

ensure_scalar_chr <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be a single non-missing character string.", name), call. = FALSE)
  }
  x
}

as_opt_chr <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  ensure_scalar_chr(x, name)
}

as_opt_chr_vec <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.character(x) || anyNA(x)) {
    stop(sprintf("`%s` must be a character vector without NA or NULL.", name), call. = FALSE)
  }
  x
}

ensure_int_vec <- function(x, name) {
  if (
    is.object(x) ||
      is.logical(x) ||
      !is.numeric(x) ||
      anyNA(x) ||
      any(!is.finite(x)) ||
      any(x != trunc(x)) ||
      any(abs(x) > .Machine$integer.max)
  ) {
    stop(sprintf("`%s` must be a finite integer vector without NA or fractional values.", name), call. = FALSE)
  }
  as.integer(x)
}

ensure_real_array3 <- function(x, name) {
  if (is.object(x) || is.logical(x) || !is.numeric(x) || !is.array(x) || length(dim(x)) != 3L) {
    stop(sprintf("`%s` must be a 3D numeric array.", name), call. = FALSE)
  }
  if (is.integer(x)) {
    storage.mode(x) <- "double"
  }
  x
}

resolve_weight_type <- function(weights, weight_type, weight_type_missing = FALSE) {
  if (is.null(weights)) {
    if (isTRUE(weight_type_missing) || is.null(weight_type) || length(weight_type) > 1L) {
      return("uniform")
    }
    return(as.character(weight_type)[1L])
  }
  if (is.null(weight_type)) {
    return("analytic")
  }
  if (length(weight_type) > 1L) {
    return(as.character(weight_type)[1L])
  }
  as.character(weight_type)[1L]
}

new_so_htest <- function(raw, method_override = NULL, data_name = NULL, extra_class = NULL) {
  obj <- list(
    method = if (!is.null(method_override)) method_override else raw$test_name,
    statistic = raw$statistic,
    p.value = raw$p_value,
    parameter = raw$df,
    alternative = raw$alternative,
    estimate = raw$estimate,
    null.value = raw$null_value,
    conf.int = raw$conf_int,
    data.name = data_name
  )
  class(obj) <- unique(c(extra_class, "so_htest"))
  obj
}
