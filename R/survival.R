# Layer 1 API: Survival & Reliability Analysis (`so-survival`)

parse_surv_formula <- function(formula, time_col = NULL, event_col = NULL) {
  f_str <- canonicalize_formula(formula)
  if (!is.null(time_col) && !is.null(event_col)) {
    rhs <- if (grepl("~", f_str, fixed = TRUE)) {
      paste0("~", sub("^[^~]*~", "", f_str))
    } else {
      paste0("~ ", f_str)
    }
    return(list(formula = trimws(rhs), time_col = as.character(time_col)[1L], event_col = as.character(event_col)[1L]))
  }
  # Support idiomatic R `Surv(time, event) ~ x1 + x2` syntax
  m <- regexec(
    "^\\s*(?:survival::)?Surv\\(\\s*([^,\\s)]+)\\s*,\\s*([^,\\s)]+)\\s*\\)\\s*~(.*)$",
    f_str,
    perl = TRUE
  )
  parts <- regmatches(f_str, m)[[1L]]
  if (length(parts) == 4L) {
    return(list(
      formula = paste0("~", parts[4L]),
      time_col = trimws(parts[2L]),
      event_col = trimws(parts[3L])
    ))
  }
  stop(
    "Provide either `Surv(time, event) ~ rhs` or explicit `time_col` and `event_col` arguments.",
    call. = FALSE
  )
}

#' Kaplan-Meier Product-Limit Survival Estimator via StatOxide
#'
#' Computes the Kaplan-Meier survival curve with Greenwood variance,
#' confidence intervals (`"log_log"`, `"log"`, or `"linear"`), median survival,
#' and Restricted Mean Survival Time (`so-survival`).
#'
#' @param time Numeric vector of observed survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"` (Horvitz-Thompson
#'   infinitesimal-jackknife variance).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param ci_method Confidence interval scale: `"log_log"` (default), `"log"`,
#'   or `"linear"`.
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"` (rejected at estimation).
#' @returns An S3 object of class `c("so_km", "so_survival")`.
#' @export
so_kaplan_meier <- function(
  time,
  event,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  level = 0.95,
  ci_method = c("log_log", "log", "linear"),
  missing = c("raise", "omit", "propagate")
) {
  ci_method <- match.arg(ci_method)
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- KmHandle$fit(
    ensure_real_vec(time, "time"),
    event,
    as.double(level)[1L],
    ci_method,
    missing,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  tbl <- handle$table()
  med <- handle$median_survival()
  structure(
    list(
      .handle = handle,
      call = match.call(),
      time = tbl$time,
      n.risk = tbl$n_risk,
      n.event = tbl$n_event,
      n.censor = tbl$n_censor,
      surv = tbl$surv,
      std.err = tbl$std_err,
      lower = tbl$lower,
      upper = tbl$upper,
      nobs = tbl$nobs,
      n.events = tbl$n_events,
      weight_kind = tbl$weight_kind,
      n_obs_raw = tbl$n_obs_raw,
      n_active = tbl$n_active,
      n_eff = tbl$n_eff,
      median = med$median,
      median_ci = c(lower = med$lower, upper = med$upper)
    ),
    class = c("so_km", "so_survival")
  )
}

#' Extract Actuarial Life Table from a Kaplan-Meier Fit via StatOxide
#'
#' Returns the full actuarial life table (`time`, `n.risk`, `n.event`,
#' `n.censor`, `surv`, `std.err`, `lower`, `upper`) from `KaplanMeierFit::life_table`.
#'
#' @param object A fitted `so_km` object returned by [so_kaplan_meier()].
#' @returns A `data.frame` containing one row per distinct observed time point.
#' @export
so_km_life_table <- function(object) {
  if (!inherits(object, "so_km")) {
    stop("`object` must be a `so_km` object returned by `so_kaplan_meier()`.", call. = FALSE)
  }
  lt <- object$.handle$life_table()
  data.frame(
    time = lt$time,
    n.risk = lt$n_risk,
    n.event = lt$n_event,
    n.censor = lt$n_censor,
    surv = lt$surv,
    std.err = lt$std_err,
    lower = lt$lower,
    upper = lt$upper,
    stringsAsFactors = FALSE
  )
}

#' Fleming-Harrington Tie-Adjusted Cumulative Hazard & Survival Estimator
#'
#' Computes the tie-adjusted Fleming-Harrington cumulative hazard and survival
#' curve matching R `survival::survfit(type = "fh")` (`so-survival`).
#'
#' @param time Numeric vector of observed survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"` (Horvitz-Thompson
#'   infinitesimal-jackknife variance).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"` (rejected at estimation).
#' @returns An S3 object of class `c("so_fh", "so_survival")`.
#' @export
so_fleming_harrington <- function(
  time,
  event,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  level = 0.95,
  missing = c("raise", "omit", "propagate")
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- FlemingHarringtonHandle$fit(
    ensure_real_vec(time, "time"),
    event,
    as.double(level)[1L],
    missing,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  tbl <- handle$table()
  structure(
    list(
      .handle = handle,
      call = match.call(),
      time = tbl$time,
      n.risk = tbl$n_risk,
      n.event = tbl$n_event,
      cumhaz = tbl$cumhaz,
      std.err = tbl$std_err,
      lower = tbl$lower,
      upper = tbl$upper,
      surv = tbl$surv,
      nobs = tbl$nobs,
      weight_kind = tbl$weight_kind,
      n_obs_raw = tbl$n_obs_raw,
      n_active = tbl$n_active,
      n_eff = tbl$n_eff
    ),
    class = c("so_fh", "so_survival")
  )
}

#' Nelson-Aalen Cumulative Hazard Estimator via StatOxide
#'
#' Computes the Nelson-Aalen cumulative hazard and Breslow survival curve
#' (`so-survival`).
#'
#' @param time Numeric vector of observed survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"` (Horvitz-Thompson
#'   infinitesimal-jackknife variance).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"` (rejected at estimation).
#' @returns An S3 object of class `c("so_na", "so_survival")`.
#' @export
so_nelson_aalen <- function(
  time,
  event,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  level = 0.95,
  missing = c("raise", "omit", "propagate")
) {
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- NelsonAalenHandle$fit(
    ensure_real_vec(time, "time"),
    event,
    as.double(level)[1L],
    missing,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  tbl <- handle$table()
  structure(
    list(
      .handle = handle,
      call = match.call(),
      time = tbl$time,
      n.risk = tbl$n_risk,
      n.event = tbl$n_event,
      cumhaz = tbl$cumhaz,
      std.err = tbl$std_err,
      lower = tbl$lower,
      upper = tbl$upper,
      surv = tbl$surv,
      nobs = tbl$nobs,
      weight_kind = tbl$weight_kind,
      n_obs_raw = tbl$n_obs_raw,
      n_active = tbl$n_active,
      n_eff = tbl$n_eff
    ),
    class = c("so_na", "so_survival")
  )
}

#' Weighted K-Sample Log-Rank Survival Test via StatOxide
#'
#' Compares survival curves across two or more groups using exact
#' hypergeometric covariance (`so-survival`).
#'
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param group Group membership vector (factor, character, integer, or numeric).
#' @param strata Optional stratification vector.
#' @param weight Weighting scheme: `"logrank"` (default), `"gehan_breslow"`,
#'   `"tarone_ware"`, `"peto_peto"`, or `"fleming_harrington"`.
#' @param rho Non-negative Fleming-Harrington exponent `rho` on `S(t^-)` when
#'   `weight = "fleming_harrington"` (default `0.0`).
#' @param gamma Non-negative Fleming-Harrington exponent `gamma` on `1 - S(t^-)`
#'   when `weight = "fleming_harrington"` (default `0.0`).
#' @returns An S3 object of class `c("so_logrank", "so_htest")`.
#' @export
so_logrank_test <- function(
  time,
  event,
  group,
  strata = NULL,
  weight = c("logrank", "gehan_breslow", "tarone_ware", "peto_peto", "fleming_harrington"),
  rho = 0.0,
  gamma = 0.0
) {
  weight <- match.arg(weight)
  res <- rs_survival_logrank_test(
    ensure_real_vec(time, "time"),
    event,
    group,
    weight,
    as.double(rho)[1L],
    as.double(gamma)[1L],
    strata
  )
  obj <- new_so_htest(
    res$test,
    data_name = sprintf(
      "(%s, %s) by %s",
      deparse(substitute(time)),
      deparse(substitute(event)),
      deparse(substitute(group))
    ),
    extra_class = "so_logrank"
  )
  obj$observed <- res$observed
  obj$expected <- res$expected
  obj$n_strata <- res$n_strata
  obj
}

#' Tarone (1975) Ordered Log-Rank Trend Test via StatOxide
#'
#' Performs the 1-df ordered log-rank trend test across `K >= 2` ordered groups
#' using exact hypergeometric covariance (`so-survival`).
#'
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param group Ordered group membership vector (factor, integer, numeric, or
#'   character). Factor levels define group order; numeric/character vectors
#'   are ordered ascending.
#' @param scores Optional numeric trend score vector of length `K` (one per
#'   distinct ordered group; defaults to `1, 2, ..., K`).
#' @param strata Optional stratification vector.
#' @param weight Weighting scheme: `"logrank"` (default), `"gehan_breslow"`,
#'   `"tarone_ware"`, `"peto_peto"`, or `"fleming_harrington"`.
#' @param rho Non-negative Fleming-Harrington exponent `rho` (default `0.0`).
#' @param gamma Non-negative Fleming-Harrington exponent `gamma` (default `0.0`).
#' @returns An S3 object of class `c("so_logrank_trend", "so_htest")`.
#' @export
so_logrank_trend_test <- function(
  time,
  event,
  group,
  scores = NULL,
  strata = NULL,
  weight = c("logrank", "gehan_breslow", "tarone_ware", "peto_peto", "fleming_harrington"),
  rho = 0.0,
  gamma = 0.0
) {
  weight <- match.arg(weight)
  if (is.factor(group)) {
    grp_ids <- as.integer(group)
  } else if (is.character(group)) {
    if (anyNA(group)) {
      stop("`group` must not contain NA values.", call. = FALSE)
    }
    grp_ids <- as.integer(factor(group, levels = sort(unique(group))))
  } else if (is.numeric(group)) {
    if (anyNA(group)) {
      stop("`group` must not contain NA values.", call. = FALSE)
    }
    if (any(!is.finite(group))) {
      stop("`group` must contain finite values.", call. = FALSE)
    }
    grp_ids <- match(group, sort(unique(group)))
  } else {
    stop("`group` must be a factor, numeric, integer, or character vector.", call. = FALSE)
  }
  raw <- rs_survival_logrank_trend_test(
    ensure_real_vec(time, "time"),
    event,
    grp_ids,
    weight,
    as.double(rho)[1L],
    as.double(gamma)[1L],
    if (is.null(scores)) NULL else ensure_real_vec(scores, "scores"),
    strata
  )
  new_so_htest(
    raw,
    data_name = sprintf(
      "(%s, %s) ordered by %s",
      deparse(substitute(time)),
      deparse(substitute(event)),
      deparse(substitute(group))
    ),
    extra_class = "so_logrank_trend"
  )
}

#' Cox Proportional Hazards Regression (Formula Interface) via StatOxide
#'
#' Fits a semi-parametric Cox PH model compiling `formula` via `so-formula` and
#' optimizing the partial log-likelihood in `so-survival` with Efron, Breslow,
#' or Exact ties, optional stratification, and Lin-Wei robust/cluster SEs.
#'
#' @param formula Either `Surv(time, event) ~ x1 + x2` or `~ x1 + x2` paired
#'   with explicit `time_col` and `event_col`.
#' @param data A tabular object accepted by [as_so_table()].
#' @param time_col Optional character name of the duration column in `data`
#'   (inferred automatically when `formula` uses `Surv(time, event) ~ ...`).
#' @param event_col Optional character name of the event column in `data`.
#' @param ties Tie-handling method: `"efron"` (default), `"breslow"`, or
#'   `"exact"`.
#' @param strata Optional stratification vector or column name in `data`.
#' @param weights Optional non-negative case weights (numeric vector or column
#'   name in `data`).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"` (exact integer row replication), or
#'   `"sampling"` (survey inverse-probability weights; requires `robust = TRUE`
#'   or non-NULL `cluster`).
#' @param cluster Optional cluster ID vector or column name in `data`.
#' @param robust Logical; use Lin-Wei robust sandwich SEs? Default `FALSE`.
#' @param penalizer Non-negative elastic-net penalty (default `0.0`).
#' @param l1_ratio L1 mixing ratio in `[0, 1]` when `penalizer > 0` (default
#'   `0.0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `c("so_cox", "so_fit")`.
#' @export
so_cox_ph <- function(
  formula,
  data,
  time_col = NULL,
  event_col = NULL,
  ties = c("efron", "breslow", "exact"),
  strata = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  cluster = NULL,
  robust = FALSE,
  penalizer = 0.0,
  l1_ratio = 0.0,
  level = 0.95,
  missing = c("omit", "raise", "propagate")
) {
  ties <- match.arg(ties)
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  spec <- parse_surv_formula(formula, time_col = time_col, event_col = event_col)
  tbl <- as_so_table(data)
  if (is.character(strata) && length(strata) == 1L && strata %in% names(tbl)) {
    strata <- tbl[[strata]]
  }
  if (is.character(weights) && length(weights) == 1L && weights %in% names(tbl)) {
    weights <- tbl[[weights]]
  }
  if (is.character(cluster) && length(cluster) == 1L && cluster %in% names(tbl)) {
    cluster <- tbl[[cluster]]
  }
  handle <- CoxPhHandle$fit_formula(
    spec$formula,
    tbl,
    spec$time_col,
    spec$event_col,
    ties,
    isTRUE(robust),
    as.double(penalizer)[1L],
    as.double(l1_ratio)[1L],
    as.double(level)[1L],
    missing,
    strata,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt,
    cluster
  )
  structure(
    list(.handle = handle, call = match.call(), formula = spec$formula),
    class = c("so_cox", "so_fit")
  )
}

#' Cox Proportional Hazards Regression (Matrix Interface) via StatOxide
#'
#' Zero-copy column-major matrix interface to `so_survival::CoxPhModel::fit`.
#'
#' @param x Numeric covariate matrix (`n x p`, without intercept column).
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param ties Tie-handling method: `"efron"` (default), `"breslow"`, or
#'   `"exact"`.
#' @param strata Optional stratification vector.
#' @param weights Optional non-negative case weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"` (requires
#'   `robust = TRUE` or non-NULL `cluster`).
#' @param cluster Optional cluster grouping vector.
#' @param robust Logical; compute Lin-Wei robust sandwich SEs? Default `FALSE`.
#' @param penalizer Non-negative penalty strength (default `0.0`).
#' @param l1_ratio L1 mixing ratio in `[0, 1]` (default `0.0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of covariate names.
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or
#'   `"propagate"`.
#' @returns An S3 object of class `c("so_cox", "so_fit")`.
#' @export
so_cox_ph_fit <- function(
  x,
  time,
  event,
  ties = c("efron", "breslow", "exact"),
  strata = NULL,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  cluster = NULL,
  robust = FALSE,
  penalizer = 0.0,
  l1_ratio = 0.0,
  level = 0.95,
  col_names = NULL,
  missing = c("raise", "omit", "propagate")
) {
  ties <- match.arg(ties)
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- CoxPhHandle$fit_matrix(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event,
    ties,
    isTRUE(robust),
    as.double(penalizer)[1L],
    as.double(l1_ratio)[1L],
    as.double(level)[1L],
    missing,
    strata,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt,
    cluster,
    col_names
  )
  structure(
    list(.handle = handle, call = match.call(), formula = NULL),
    class = c("so_cox", "so_fit")
  )
}

#' Grambsch-Therneau Proportional Hazards Test (`cox.zph`) via StatOxide
#'
#' @param object A fitted `so_cox` model returned by [so_cox_ph()] or
#'   [so_cox_ph_fit()].
#' @param transform Time transformation: `"km"` (default), `"rank"`,
#'   `"identity"`, or `"log"`.
#' @returns A named list with `table` (data.frame of covariate tests) and
#'   `global` (`so_htest`).
#' @export
so_cox_zph <- function(object, transform = c("km", "rank", "identity", "log")) {
  if (!inherits(object, "so_cox")) {
    stop("`object` must be a `so_cox` model.", call. = FALSE)
  }
  transform <- match.arg(transform)
  raw <- object$.handle$cox_zph(transform)
  list(
    table = data.frame(
      term = raw$term,
      rho = raw$rho,
      chisq = raw$chisq,
      p.value = raw$p_value,
      stringsAsFactors = FALSE
    ),
    global = new_so_htest(raw$global)
  )
}

#' Parametric Accelerated Failure Time (AFT) Survival Model via StatOxide
#'
#' Fits Weibull, Exponential, Log-Normal, Log-Logistic, Generalized Gamma, or
#' Piecewise-Exponential AFT survival models (`so-survival`). Accepts either a
#' formula + `data` OR a numeric design matrix `x` + `time` + `event`.
#'
#' @param x Either a numeric covariate matrix (`n x p`) OR a survival formula
#'   (`Surv(time, event) ~ rhs` or `~ rhs` with `time_col`/`event_col`).
#' @param time Numeric duration vector (matrix mode) OR tabular `data` (formula
#'   mode).
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`, matrix mode)
#'   OR `NULL` (formula mode).
#' @param family Parametric AFT family: `"weibull"` (default), `"exponential"`,
#'   `"lognormal"`, `"loglogistic"`, `"gengamma"`, or `"piecewise_exponential"`.
#' @param fit_intercept Logical; fit an intercept? Default `TRUE` (matrix mode).
#' @param weights Optional non-negative observation weights (numeric vector, or
#'   column name in `data` in formula mode).
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"` (requires
#'   `robust = TRUE` or non-NULL `cluster`).
#' @param robust Logical; compute Huber-White / cluster-robust sandwich SEs?
#'   Default `FALSE` (automatically enabled when `cluster` is provided).
#' @param cluster Optional cluster ID vector (or column name in `data` in
#'   formula mode) for cluster-robust sandwich SEs.
#' @param ridge Non-negative L2 ridge penalty (default `0.0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of covariate names (matrix mode).
#' @param time_col Optional duration column name (formula mode).
#' @param event_col Optional event column name (formula mode).
#' @param missing Missing-value policy: `"omit"` (default), `"raise"`, or
#'   `"propagate"` (rejected at estimation).
#' @param knots Optional strictly increasing positive knot boundaries required
#'   when `family = "piecewise_exponential"`.
#' @returns An S3 object of class `c("so_aft", "so_fit")`.
#' @export
so_aft <- function(
  x,
  time,
  event = NULL,
  family = c(
    "weibull",
    "exponential",
    "lognormal",
    "loglogistic",
    "gengamma",
    "piecewise_exponential"
  ),
  fit_intercept = TRUE,
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  robust = FALSE,
  cluster = NULL,
  ridge = 0.0,
  level = 0.95,
  col_names = NULL,
  time_col = NULL,
  event_col = NULL,
  missing = c("omit", "raise", "propagate"),
  knots = NULL
) {
  family <- match.arg(family)
  missing <- match.arg(missing)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  knots_arg <- if (is.null(knots)) NULL else ensure_real_vec(knots, "knots")
  if (inherits(x, "formula") || (is.character(x) && length(x) == 1L)) {
    spec <- parse_surv_formula(x, time_col = time_col, event_col = event_col)
    tbl <- as_so_table(time)
    if (is.character(weights) && length(weights) == 1L && weights %in% names(tbl)) {
      weights <- tbl[[weights]]
    }
    if (is.character(cluster) && length(cluster) == 1L && cluster %in% names(tbl)) {
      cluster <- tbl[[cluster]]
    }
    handle <- AftHandle$fit_formula(
      spec$formula,
      tbl,
      spec$time_col,
      spec$event_col,
      family,
      isTRUE(robust),
      as.double(ridge)[1L],
      as.double(level)[1L],
      missing,
      if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
      wt,
      cluster,
      knots_arg
    )
    return(structure(
      list(.handle = handle, call = match.call(), formula = spec$formula, family = family),
      class = c("so_aft", "so_fit")
    ))
  }
  handle <- AftHandle$fit_matrix(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event,
    family,
    isTRUE(fit_intercept),
    isTRUE(robust),
    as.double(ridge)[1L],
    as.double(level)[1L],
    missing,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt,
    cluster,
    col_names,
    knots_arg
  )
  structure(
    list(.handle = handle, call = match.call(), formula = NULL, family = family),
    class = c("so_aft", "so_fit")
  )
}

#' Royston-Parmar Flexible Parametric Natural-Cubic-Spline Survival Model
#'
#' Fits Royston & Parmar (2002) flexible parametric spline survival models on
#' the proportional hazards (`"hazard"`), proportional odds (`"odds"`), or
#' generalized probit (`"normal"`) scale (`so-survival`).
#'
#' @param x Numeric covariate matrix (`n x p`, without intercept), or `NULL`
#'   for a covariate-free baseline spline survival curve.
#' @param time Numeric vector of strictly positive survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param df Positive integer spline degrees of freedom (default `3L`).
#' @param scale Link scale: `"hazard"` (default), `"odds"`, or `"normal"`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of covariate names.
#' @returns An S3 object of class `"so_royston_parmar"`.
#' @export
so_royston_parmar <- function(
  x,
  time,
  event,
  df = 3L,
  scale = c("hazard", "odds", "normal"),
  level = 0.95,
  col_names = NULL
) {
  scale <- match.arg(scale)
  x_arg <- if (is.null(x)) NULL else ensure_real_matrix(x, "x")
  handle <- RoystonParmarHandle$fit(
    ensure_real_vec(time, "time"),
    event,
    as.integer(df)[1L],
    scale,
    as.double(level)[1L],
    x_arg,
    col_names
  )
  structure(
    list(.handle = handle, call = match.call(), scale = scale, df = as.integer(df)[1L]),
    class = "so_royston_parmar"
  )
}

#' @export
print.so_royston_parmar <- function(x, ...) {
  cat(x$.handle$summary_text(), "\n", sep = "")
  invisible(x)
}

#' @export
summary.so_royston_parmar <- function(object, level = 0.95, ...) {
  ct <- object$.handle$coef_table(as.double(level)[1L])
  diag <- object$.handle$diagnostics()
  coef_mat <- cbind(ct$estimate, ct$std_error, ct$statistic, ct$p_value)
  rownames(coef_mat) <- ct$term
  colnames(coef_mat) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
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
    text = object$.handle$summary_text()
  )
  class(out) <- "so_summary"
  out
}

#' @export
coef.so_royston_parmar <- function(object, ...) {
  object$.handle$coef()
}

#' @export
vcov.so_royston_parmar <- function(object, ...) {
  object$.handle$vcov_matrix()
}

#' @export
confint.so_royston_parmar <- function(object, parm, level = 0.95, ...) {
  ci <- object$.handle$confint(as.double(level)[1L])
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
nobs.so_royston_parmar <- function(object, ...) {
  as.integer(object$.handle$diagnostics()$nobs)
}

#' @export
logLik.so_royston_parmar <- function(object, ...) {
  diag <- object$.handle$diagnostics()
  structure(
    as.numeric(diag$log_likelihood),
    df = as.numeric(diag$rank),
    nobs = as.integer(diag$nobs),
    class = "logLik"
  )
}

#' @export
predict.so_royston_parmar <- function(
  object,
  newdata = NULL,
  times,
  type = c("survival", "hazard"),
  ...
) {
  type <- match.arg(type)
  ts <- ensure_real_vec(times, "times")
  x_arg <- if (is.null(newdata)) NULL else ensure_real_matrix(newdata, "newdata")
  if (type == "hazard") {
    return(object$.handle$predict_hazard(ts, x_arg))
  }
  object$.handle$predict_survival(ts, x_arg)
}

#' Harrell's Concordance Index (C-Index) via StatOxide
#'
#' Computes exact tie-aware Harrell's C-index in `O(n log n)` (`so-survival`).
#' Follows the `lifelines` / StatOxide `0.4.0` survival-score convention:
#' higher `predicted_scores` indicate longer predicted survival (e.g.,
#' predicted median survival or `-eta` for Cox PH).
#'
#' @param time Numeric vector of observed times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param predicted_scores Numeric survival scores (higher = longer survival).
#' @param details Logical; return detailed concordant/discordant/tied pair
#'   counts? Default `FALSE` (returns scalar numeric C-index).
#' @returns Scalar numeric C-index (or named list when `details = TRUE`).
#' @export
so_concordance_index <- function(time, event, predicted_scores, details = FALSE) {
  res <- rs_survival_concordance_index(
    ensure_real_vec(time, "time"),
    event,
    ensure_real_vec(predicted_scores, "predicted_scores")
  )
  if (isTRUE(details)) {
    return(res)
  }
  res$c_index
}

#' Uno's IPCW Concordance Index via StatOxide
#'
#' Computes Uno et al. (2011) IPCW concordance index (`so-survival`). Follows
#' the `survC1` / StatOxide `0.4.0` risk-score convention: higher `risk_scores`
#' indicate higher risk / shorter survival (e.g., Cox linear predictor `eta`).
#'
#' @param train_time Numeric training survival/censoring times (for censoring
#'   KM weights).
#' @param train_event Training event indicators.
#' @param test_time Numeric evaluation survival/censoring times.
#' @param test_event Evaluation event indicators.
#' @param risk_scores Numeric risk scores (higher = higher risk).
#' @param tau Optional truncation horizon `tau`.
#' @returns Scalar numeric Uno C-index.
#' @export
so_uno_c_index <- function(
  train_time,
  train_event,
  test_time,
  test_event,
  risk_scores,
  tau = NULL
) {
  rs_survival_uno_c_index(
    ensure_real_vec(train_time, "train_time"),
    train_event,
    ensure_real_vec(test_time, "test_time"),
    test_event,
    ensure_real_vec(risk_scores, "risk_scores"),
    if (is.null(tau)) NULL else as.double(tau)[1L]
  )
}

#' Graf et al. (1999) IPCW Brier Score at a Fixed Horizon via StatOxide
#'
#' Computes the inverse-probability-of-censoring weighted (IPCW) Brier score
#' at evaluation horizon `time` (`so-survival`).
#'
#' @param train_time Numeric training survival/censoring times (for censoring
#'   KM weights).
#' @param train_event Training event indicators (`TRUE`/`FALSE` or `1`/`0`).
#' @param test_time Numeric evaluation survival/censoring times.
#' @param test_event Evaluation event indicators.
#' @param survival_probs Numeric vector of predicted survival probabilities
#'   `S(time | x_i)` in `[0, 1]` of length `length(test_time)`.
#' @param time Strictly positive evaluation horizon `t`.
#' @returns Scalar numeric IPCW Brier score.
#' @export
so_ipcw_brier_score <- function(
  train_time,
  train_event,
  test_time,
  test_event,
  survival_probs,
  time
) {
  rs_survival_ipcw_brier_score(
    ensure_real_vec(train_time, "train_time"),
    train_event,
    ensure_real_vec(test_time, "test_time"),
    test_event,
    ensure_real_vec(survival_probs, "survival_probs"),
    as.double(time)[1L]
  )
}

#' Graf et al. (1999) Integrated Brier Score (IBS) via StatOxide
#'
#' Computes the trapezoidal Integrated Brier Score over strictly increasing
#' positive evaluation horizons `times` (`so-survival`).
#'
#' @param train_time Numeric training survival/censoring times.
#' @param train_event Training event indicators.
#' @param test_time Numeric evaluation survival/censoring times.
#' @param test_event Evaluation event indicators.
#' @param survival_probs Numeric matrix of predicted survival probabilities of
#'   shape `(length(test_time), length(times))` with entries in `[0, 1]`.
#' @param times Strictly increasing numeric vector of at least 2 positive
#'   evaluation horizons.
#' @returns Scalar numeric Integrated Brier Score.
#' @export
so_integrated_brier_score <- function(
  train_time,
  train_event,
  test_time,
  test_event,
  survival_probs,
  times
) {
  rs_survival_integrated_brier_score(
    ensure_real_vec(train_time, "train_time"),
    train_event,
    ensure_real_vec(test_time, "test_time"),
    test_event,
    ensure_real_matrix(survival_probs, "survival_probs"),
    ensure_real_vec(times, "times")
  )
}

#' Hung-Chiang / Uno IPCW Time-Dependent ROC-AUC via StatOxide
#'
#' Computes cumulative/dynamic IPCW time-dependent ROC-AUC at evaluation
#' horizon `time` in `O(n log n)` (`so-survival`). Higher `risk_scores` predict
#' higher event risk by `time`.
#'
#' @param train_time Numeric training survival/censoring times.
#' @param train_event Training event indicators.
#' @param test_time Numeric evaluation survival/censoring times.
#' @param test_event Evaluation event indicators.
#' @param risk_scores Numeric risk scores (higher = higher risk).
#' @param time Strictly positive evaluation horizon `t`.
#' @returns Scalar numeric time-dependent AUC in `[0, 1]`.
#' @export
so_time_dependent_auc <- function(
  train_time,
  train_event,
  test_time,
  test_event,
  risk_scores,
  time
) {
  rs_survival_time_dependent_auc(
    ensure_real_vec(train_time, "train_time"),
    train_event,
    ensure_real_vec(test_time, "test_time"),
    test_event,
    ensure_real_vec(risk_scores, "risk_scores"),
    as.double(time)[1L]
  )
}

#' Aalen-Johansen Cumulative Incidence Function (Competing Risks)
#'
#' Estimates the non-parametric Cumulative Incidence Function (CIF) for
#' `target_cause` in the presence of competing events (`0` = censored,
#' positive integers = event causes) via `so-survival`.
#'
#' @param time Numeric vector of survival/censoring times.
#' @param event_type Non-negative integer cause vector (`0` = censored).
#' @param target_cause Positive integer cause of interest (default `1L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `c("so_aj", "so_survival")`.
#' @export
so_aalen_johansen <- function(time, event_type, target_cause = 1L, level = 0.95) {
  handle <- AalenJohansenHandle$fit(
    ensure_real_vec(time, "time"),
    event_type,
    as.integer(target_cause)[1L],
    as.double(level)[1L]
  )
  tbl <- handle$table()
  structure(
    list(
      .handle = handle,
      call = match.call(),
      target_cause = as.integer(target_cause)[1L],
      time = tbl$time,
      n.risk = tbl$n_risk,
      n.target = tbl$n_target,
      n.competing = tbl$n_competing,
      cif = tbl$cif,
      std.err = tbl$std_err,
      lower = tbl$lower,
      upper = tbl$upper,
      overall_surv = tbl$overall_surv,
      nobs = tbl$nobs
    ),
    class = c("so_aj", "so_survival")
  )
}

#' Fine-Gray Proportional Subdistribution Hazards Model (Competing Risks)
#'
#' Fits the Fine & Gray (1999) IPCW subdistribution hazard regression model for
#' competing risks via `so-survival`.
#'
#' @param x Numeric covariate matrix (`n x p`, without intercept).
#' @param time Numeric vector of survival/censoring times.
#' @param event_type Non-negative integer cause vector (`0` = censored).
#' @param target_cause Positive integer cause of interest (default `1L`).
#' @param penalizer Non-negative L2 ridge penalty (default `0.0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of covariate names.
#' @returns An S3 object of class `c("so_fine_gray", "so_fit")`.
#' @export
so_fine_gray <- function(
  x,
  time,
  event_type,
  target_cause = 1L,
  penalizer = 0.0,
  level = 0.95,
  col_names = NULL
) {
  handle <- FineGrayHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event_type,
    as.integer(target_cause)[1L],
    as.double(penalizer)[1L],
    as.double(level)[1L],
    col_names
  )
  structure(
    list(.handle = handle, call = match.call(), target_cause = as.integer(target_cause)[1L]),
    class = c("so_fine_gray", "so_fit")
  )
}

#' @export
print.so_survival <- function(x, ...) {
  if (inherits(x, "so_km")) {
    cat(sprintf(
      "StatOxide Kaplan-Meier fit (n = %d, events = %.0f, median = %g)\n",
      x$nobs,
      x$n.events,
      x$median
    ))
  } else if (inherits(x, "so_na")) {
    cat(sprintf(
      "StatOxide Nelson-Aalen fit (n = %d, timepoints = %d)\n",
      x$nobs,
      length(x$time)
    ))
  } else if (inherits(x, "so_fh")) {
    cat(sprintf(
      "StatOxide Fleming-Harrington fit (n = %d, timepoints = %d)\n",
      x$nobs,
      length(x$time)
    ))
  } else if (inherits(x, "so_aj")) {
    cat(sprintf(
      "StatOxide Aalen-Johansen CIF fit (n = %d, cause = %d, max CIF = %.4f)\n",
      x$nobs,
      x$target_cause,
      if (length(x$cif) > 0L) max(x$cif) else 0
    ))
  }
  invisible(x)
}

#' @export
summary.so_survival <- function(object, ...) {
  df <- if (inherits(object, "so_km")) {
    data.frame(
      time = object$time,
      n.risk = object$n.risk,
      n.event = object$n.event,
      surv = object$surv,
      std.err = object$std.err,
      lower = object$lower,
      upper = object$upper
    )
  } else if (inherits(object, c("so_na", "so_fh"))) {
    data.frame(
      time = object$time,
      n.risk = object$n.risk,
      n.event = object$n.event,
      cumhaz = object$cumhaz,
      std.err = object$std.err,
      lower = object$lower,
      upper = object$upper,
      surv = object$surv
    )
  } else {
    data.frame(
      time = object$time,
      n.risk = object$n.risk,
      n.target = object$n.target,
      cif = object$cif,
      std.err = object$std.err,
      lower = object$lower,
      upper = object$upper
    )
  }
  df
}

#' @export
predict.so_survival <- function(object, times, type = c("cumhaz", "survival"), ...) {
  ts <- ensure_real_vec(times, "times")
  if (inherits(object, "so_km")) {
    return(object$.handle$survival_at(ts))
  }
  if (inherits(object, "so_na")) {
    return(object$.handle$cumhaz_at(ts))
  }
  if (inherits(object, "so_fh")) {
    type <- match.arg(type)
    if (type == "survival") {
      return(object$.handle$survival_at(ts))
    }
    return(object$.handle$cumhaz_at(ts))
  }
  if (inherits(object, "so_aj")) {
    return(object$.handle$cif_at(ts))
  }
  stop("Unsupported `so_survival` subclass in predict().", call. = FALSE)
}

# ==============================================================================
# Track 2-4 Survival Models: RSF, Coxnet, CV-Coxnet, Mixture Cure,
# Shared Frailty Cox, Aalen Additive, Turnbull NPMLE, Survival Calibration,
# Multi-State (Aalen-Johansen & Markov Cox), Recurrent Events, and MCF
# ==============================================================================

#' Random Survival Forest (Ishwaran et al. 2008) via StatOxide
#'
#' Fits a self-contained pure-Rust Random Survival Forest ensemble with
#' pre-sorted linear-time node partitioning, Log-Rank or Log-Rank Score
#' splitting, out-of-bag Harrell concordance, and optional Ishwaran-Kogalur
#' permutation variable importance (`so-survival`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param n_trees Number of survival trees in the ensemble (default `100L`).
#' @param max_depth Optional maximum tree depth (`NULL` for unlimited).
#' @param min_node_size Minimum in-bag sample weight required per terminal
#'   leaf (default `15L`).
#' @param min_events Minimum in-bag events required to split a node
#'   (default `2L`).
#' @param min_child_events Minimum in-bag events required in each child node
#'   (default `1L`).
#' @param mtry Optional number of candidate features per split (`NULL`
#'   defaults to `ceiling(sqrt(ncol(x)))`).
#' @param split_rule Splitting criterion: `"logrank"` (default) or
#'   `"logrank_score"`.
#' @param split_search Cutpoint search strategy: `"quantile"` (default),
#'   `"random"`, or `"exact"`.
#' @param n_split Maximum candidate cutpoints per feature for `"quantile"` or
#'   `"random"` search (default `32L`).
#' @param sample_mode Resampling mode: `"subsample"` (default, without
#'   replacement) or `"bootstrap"` (with replacement).
#' @param subsample_fraction Subsampling fraction in `(0, 1)` when
#'   `sample_mode = "subsample"` (default `0.632`).
#' @param seed Deterministic non-negative RNG seed (default `42L`).
#' @param compute_vimp Logical; compute OOB permutation VIMP during fitting?
#'   Default `FALSE`.
#' @returns An S3 object of class `"so_rsf"`.
#' @export
so_rsf <- function(
  x,
  time,
  event,
  n_trees = 100L,
  max_depth = NULL,
  min_node_size = 15L,
  min_events = 2L,
  min_child_events = 1L,
  mtry = NULL,
  split_rule = c("logrank", "logrank_score"),
  split_search = c("quantile", "random", "exact"),
  n_split = 32L,
  sample_mode = c("subsample", "bootstrap"),
  subsample_fraction = 0.632,
  seed = 42L,
  compute_vimp = FALSE
) {
  split_rule <- match.arg(split_rule)
  split_search <- match.arg(split_search)
  sample_mode <- match.arg(sample_mode)
  handle <- RsfHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event,
    ensure_scalar_int(n_trees, "n_trees"),
    ensure_scalar_int(min_node_size, "min_node_size"),
    ensure_scalar_int(min_events, "min_events"),
    ensure_scalar_int(min_child_events, "min_child_events"),
    split_rule,
    split_search,
    ensure_scalar_int(n_split, "n_split"),
    sample_mode,
    ensure_scalar_real(subsample_fraction, "subsample_fraction"),
    ensure_scalar_int(seed, "seed"),
    ensure_scalar_bool(compute_vimp, "compute_vimp"),
    as_opt_int(max_depth, "max_depth"),
    as_opt_int(mtry, "mtry")
  )
  info <- handle$info()
  structure(
    c(list(.handle = handle, call = match.call()), info),
    class = "so_rsf"
  )
}

#' Permutation Variable Importance (VIMP) for a Random Survival Forest
#'
#' Computes Ishwaran-Kogalur OOB permutation variable importance on a fitted
#' `so_rsf` object (`so-survival`).
#'
#' @param object A fitted `so_rsf` object returned by [so_rsf()].
#' @param x Training predictor matrix (`n x p`).
#' @param time Training survival/censoring times.
#' @param event Training event indicators.
#' @returns Numeric vector of VIMP scores (one per feature; higher = more
#'   important).
#' @export
so_rsf_vimp <- function(object, x, time, event) {
  if (!inherits(object, "so_rsf")) {
    stop("`object` must be an `so_rsf` object returned by `so_rsf()`.", call. = FALSE)
  }
  object$.handle$permutation_vimp(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event
  )
}

#' @export
print.so_rsf <- function(x, ...) {
  cat(sprintf(
    "StatOxide Random Survival Forest (n = %d, p = %d, trees = %d, split = %s, OOB C-index = %s)\n",
    x$nobs,
    x$n_features,
    x$n_trees,
    x$split_rule,
    if (is.null(x$oob_c_index)) "NA" else sprintf("%.4f", x$oob_c_index)
  ))
  invisible(x)
}

#' @export
summary.so_rsf <- function(object, ...) {
  list(
    call = object$call,
    nobs = object$nobs,
    n_features = object$n_features,
    n_trees = object$n_trees,
    split_rule = object$split_rule,
    split_search = object$split_search,
    sample_mode = object$sample_mode,
    min_node_size = object$min_node_size,
    max_depth = object$max_depth,
    mtry = object$mtry,
    oob_c_index = object$oob_c_index,
    oob_error = object$oob_error,
    vimp = object$vimp
  )
}

#' @export
nobs.so_rsf <- function(object, ...) {
  as.integer(object$nobs)
}

#' @export
predict.so_rsf <- function(
  object,
  newdata,
  type = c("risk", "survival", "chf"),
  times = NULL,
  ...
) {
  type <- match.arg(type)
  x_mat <- ensure_real_matrix(newdata, "newdata")
  if (type == "risk") {
    return(object$.handle$predict_risk(x_mat))
  }
  ts <- if (is.null(times)) NULL else ensure_real_vec(times, "times")
  if (type == "chf") {
    return(object$.handle$predict_chf(x_mat, ts))
  }
  object$.handle$predict_survival(x_mat, ts)
}

#' Elastic-Net Cox Proportional Hazards Regularization Path via StatOxide
#'
#' Fits a warm-started Elastic-Net Cox regularization path (`glmnet` family
#' `"cox"` parity) with sequential strong rules, exact Breslow/Efron working
#' derivatives, and KKT optimality verification (`so-survival`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param l1_ratio Elastic-net mixing parameter in `[0, 1]` (`1.0` = Lasso,
#'   `0.0` = Ridge; default `1.0`).
#' @param n_lambdas Number of automatically generated `lambda` values when
#'   `lambdas` is `NULL` (default `100L`).
#' @param lambda_min_ratio Optional ratio `lambda_min / lambda_max` in `(0, 1)`.
#' @param lambdas Optional explicit non-negative `lambda` sequence.
#' @param penalty_factor Optional non-negative per-feature penalty multipliers
#'   of length `ncol(x)` (`0` = unpenalized).
#' @param ties Tie-handling approximation: `"breslow"` (default) or `"efron"`.
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"`.
#' @param standardize Logical; internally standardize predictors? Default `TRUE`.
#' @param max_iter Maximum outer proximal-Newton iterations per `lambda`
#'   (default `200L`).
#' @param tol KKT / relative convergence tolerance (default `1e-7`).
#' @returns An S3 object of class `"so_coxnet"`.
#' @export
so_coxnet <- function(
  x,
  time,
  event,
  l1_ratio = 1.0,
  n_lambdas = 100L,
  lambda_min_ratio = NULL,
  lambdas = NULL,
  penalty_factor = NULL,
  ties = c("breslow", "efron"),
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  standardize = TRUE,
  max_iter = 200L,
  tol = 1e-7
) {
  ties <- match.arg(ties)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- CoxnetHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event,
    ensure_scalar_real(l1_ratio, "l1_ratio"),
    ensure_scalar_int(n_lambdas, "n_lambdas"),
    ties,
    ensure_scalar_bool(standardize, "standardize"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    as_opt_real(lambda_min_ratio, "lambda_min_ratio"),
    if (is.null(lambdas)) NULL else ensure_real_vec(lambdas, "lambdas"),
    if (is.null(penalty_factor)) NULL else ensure_real_vec(penalty_factor, "penalty_factor"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  info <- handle$info()
  structure(
    c(list(.handle = handle, call = match.call(), nobs = info$n_obs), info),
    class = "so_coxnet"
  )
}

#' @export
print.so_coxnet <- function(x, ...) {
  cat(sprintf(
    "StatOxide Coxnet Path (n = %d, p = %d, n_lambdas = %d, l1_ratio = %.3f, ties = %s)\n",
    x$n_obs,
    x$n_features,
    length(x$lambdas),
    x$l1_ratio,
    x$ties
  ))
  invisible(x)
}

#' @export
summary.so_coxnet <- function(object, ...) {
  data.frame(
    lambda = object$lambdas,
    n_nonzero = object$n_nonzero,
    log_partial_likelihood = object$log_partial_likelihoods,
    deviance_ratio = object$deviance_ratios,
    kkt_violation = object$kkt_violations,
    converged = object$converged,
    stringsAsFactors = FALSE
  )
}

#' @export
nobs.so_coxnet <- function(object, ...) {
  as.integer(object$n_obs)
}

#' @export
coef.so_coxnet <- function(object, idx = NULL, ...) {
  if (is.null(idx)) {
    return(object$coefficients)
  }
  object$.handle$coefficients_at(ensure_scalar_int(idx, "idx"))
}

#' @export
predict.so_coxnet <- function(
  object,
  newdata,
  idx = length(object$lambdas),
  type = c("risk", "survival"),
  times = NULL,
  ...
) {
  type <- match.arg(type)
  x_mat <- ensure_real_matrix(newdata, "newdata")
  idx_i <- ensure_scalar_int(idx, "idx")
  if (type == "survival") {
    ts <- if (is.null(times)) NULL else ensure_real_vec(times, "times")
    return(object$.handle$predict_survival_at(x_mat, idx_i, ts))
  }
  object$.handle$predict_risk_at(x_mat, idx_i)
}

#' Stratified K-Fold Cross-Validation for Elastic-Net Cox (`cv_coxnet`)
#'
#' Performs Verweij & van Houwelingen (1993) stratified K-fold cross-validation
#' along an elastic-net Cox regularization path (`glmnet::cv.glmnet(family = "cox")`
#' parity), reporting `lambda_min`, `lambda_1se`, and 1-based `best_idx` /
#' `one_se_idx` (`so-survival`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param n_folds Number of stratified cross-validation folds (`>= 2L`,
#'   default `5L`).
#' @param seed Deterministic non-negative RNG seed (default `42L`).
#' @param l1_ratio Elastic-net mixing parameter in `[0, 1]` (default `1.0`).
#' @param n_lambdas Number of automatically generated `lambda` values
#'   (default `100L`).
#' @param lambda_min_ratio Optional ratio `lambda_min / lambda_max`.
#' @param lambdas Optional explicit non-negative `lambda` sequence.
#' @param penalty_factor Optional non-negative per-feature penalty multipliers.
#' @param ties Tie-handling approximation: `"breslow"` (default) or `"efron"`.
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"`.
#' @param standardize Logical; internally standardize predictors? Default `TRUE`.
#' @param max_iter Maximum outer proximal-Newton iterations per `lambda`
#'   (default `200L`).
#' @param tol KKT / relative convergence tolerance (default `1e-7`).
#' @returns An S3 object of class `"so_cv_coxnet"`.
#' @export
so_cv_coxnet <- function(
  x,
  time,
  event,
  n_folds = 5L,
  seed = 42L,
  l1_ratio = 1.0,
  n_lambdas = 100L,
  lambda_min_ratio = NULL,
  lambdas = NULL,
  penalty_factor = NULL,
  ties = c("breslow", "efron"),
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  standardize = TRUE,
  max_iter = 200L,
  tol = 1e-7
) {
  ties <- match.arg(ties)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- CvCoxnetHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event,
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_int(seed, "seed"),
    ensure_scalar_real(l1_ratio, "l1_ratio"),
    ensure_scalar_int(n_lambdas, "n_lambdas"),
    ties,
    ensure_scalar_bool(standardize, "standardize"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    as_opt_real(lambda_min_ratio, "lambda_min_ratio"),
    if (is.null(lambdas)) NULL else ensure_real_vec(lambdas, "lambdas"),
    if (is.null(penalty_factor)) NULL else ensure_real_vec(penalty_factor, "penalty_factor"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt
  )
  info <- handle$info()
  structure(
    c(list(.handle = handle, call = match.call(), nobs = info$full_fit$n_obs), info),
    class = "so_cv_coxnet"
  )
}

resolve_cv_coxnet_idx <- function(object, s, idx) {
  if (!is.null(idx)) {
    return(ensure_scalar_int(idx, "idx"))
  }
  s <- match.arg(s, c("lambda.min", "lambda.1se"))
  if (s == "lambda.1se") {
    return(as.integer(object$one_se_idx))
  }
  as.integer(object$best_idx)
}

#' @export
print.so_cv_coxnet <- function(x, ...) {
  cat(sprintf(
    "StatOxide CV-Coxnet (n = %d, p = %d, n_lambdas = %d, lambda_min = %.6g [idx=%d], lambda_1se = %.6g [idx=%d])\n",
    x$full_fit$n_obs,
    x$full_fit$n_features,
    length(x$lambdas),
    x$lambda_min,
    x$best_idx,
    x$lambda_1se,
    x$one_se_idx
  ))
  invisible(x)
}

#' @export
summary.so_cv_coxnet <- function(object, ...) {
  data.frame(
    lambda = object$lambdas,
    cvm = object$cvm,
    cvsd = object$cvsd,
    n_nonzero = object$full_fit$n_nonzero,
    stringsAsFactors = FALSE
  )
}

#' @export
nobs.so_cv_coxnet <- function(object, ...) {
  as.integer(object$full_fit$n_obs)
}

#' @export
coef.so_cv_coxnet <- function(object, s = c("lambda.min", "lambda.1se"), idx = NULL, ...) {
  idx_i <- resolve_cv_coxnet_idx(object, s, idx)
  object$.handle$coefficients_at(idx_i)
}

#' @export
predict.so_cv_coxnet <- function(
  object,
  newdata,
  s = c("lambda.min", "lambda.1se"),
  idx = NULL,
  type = c("risk", "survival"),
  times = NULL,
  ...
) {
  type <- match.arg(type)
  x_mat <- ensure_real_matrix(newdata, "newdata")
  idx_i <- resolve_cv_coxnet_idx(object, s, idx)
  if (type == "survival") {
    ts <- if (is.null(times)) NULL else ensure_real_vec(times, "times")
    return(object$.handle$predict_survival_at(x_mat, idx_i, ts))
  }
  object$.handle$predict_risk_at(x_mat, idx_i)
}

#' Mixture Cure Survival Model (Weibull or Cox Latency) via StatOxide
#'
#' Fits a logistic-incidence Mixture Cure survival model with either parametric
#' Weibull AFT latency (exact Louis observed Fisher SEs) or semi-parametric Cox
#' PH latency (Sy-Taylor zero-tail constraint and stratified bootstrap SEs)
#' (`so-survival`).
#'
#' @param x_latency Numeric latency covariate matrix (`n x p`).
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param z_incidence Optional numeric incidence covariate matrix (`n x q`);
#'   defaults to `x_latency` when `NULL`.
#' @param latency Latency sub-model family: `"weibull"` (default) or `"cox"`.
#' @param max_iter Maximum EM iterations (default `500L`).
#' @param tol EM convergence tolerance (default `1e-7`).
#' @param n_boot Stratified bootstrap replicates for Cox latency SEs (`0L`
#'   skips bootstrap; default `200L`).
#' @param seed Deterministic non-negative RNG seed for Cox bootstrap
#'   (default `42L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_mixture_cure"`.
#' @export
so_mixture_cure <- function(
  x_latency,
  time,
  event,
  z_incidence = NULL,
  latency = c("weibull", "cox"),
  max_iter = 500L,
  tol = 1e-7,
  n_boot = 200L,
  seed = 42L,
  level = 0.95
) {
  latency <- match.arg(latency)
  handle <- MixtureCureHandle$fit(
    ensure_real_matrix(x_latency, "x_latency"),
    ensure_real_vec(time, "time"),
    event,
    latency,
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_int(n_boot, "n_boot"),
    ensure_scalar_int(seed, "seed"),
    ensure_scalar_real(level, "level"),
    if (is.null(z_incidence)) NULL else ensure_real_matrix(z_incidence, "z_incidence")
  )
  info <- handle$info()
  structure(
    c(list(.handle = handle, call = match.call()), info),
    class = "so_mixture_cure"
  )
}

#' @export
print.so_mixture_cure <- function(x, ...) {
  cat(sprintf(
    "StatOxide Mixture Cure Model (latency = %s, n = %d, events = %d, logLik = %.4f, converged = %s)\n",
    x$latency,
    x$nobs,
    x$n_events,
    x$log_likelihood,
    if (isTRUE(x$converged)) "TRUE" else "FALSE"
  ))
  invisible(x)
}

#' @export
summary.so_mixture_cure <- function(object, ...) {
  inc_tbl <- data.frame(
    estimate = object$incidence_coef,
    std.error = object$incidence_std_errors,
    p.value = object$incidence_p_values,
    stringsAsFactors = FALSE
  )
  lat_tbl <- data.frame(
    estimate = object$latency_coef,
    std.error = object$latency_std_errors,
    p.value = object$latency_p_values,
    stringsAsFactors = FALSE
  )
  list(
    call = object$call,
    latency = object$latency,
    incidence = inc_tbl,
    latency_table = lat_tbl,
    log_scale = object$log_scale,
    log_scale_std_error = object$log_scale_std_error,
    scale = object$scale,
    log_likelihood = object$log_likelihood,
    aic = object$aic,
    bic = object$bic,
    nobs = object$nobs,
    n_events = object$n_events,
    converged = object$converged,
    iterations = object$iterations
  )
}

#' @export
coef.so_mixture_cure <- function(object, ...) {
  list(
    incidence = object$incidence_coef,
    latency = object$latency_coef,
    log_scale = object$log_scale
  )
}

#' @export
vcov.so_mixture_cure <- function(object, ...) {
  object$vcov
}

#' @export
nobs.so_mixture_cure <- function(object, ...) {
  as.integer(object$nobs)
}

#' @export
logLik.so_mixture_cure <- function(object, ...) {
  df_val <- length(object$incidence_coef) +
    length(object$latency_coef) +
    if (is.null(object$log_scale)) 0L else 1L
  structure(
    as.numeric(object$log_likelihood),
    df = as.numeric(df_val),
    nobs = as.integer(object$nobs),
    class = "logLik"
  )
}

#' @export
predict.so_mixture_cure <- function(
  object,
  newdata,
  z_newdata = NULL,
  times = NULL,
  type = c("survival", "incidence", "latency_survival"),
  ...
) {
  type <- match.arg(type)
  if (type == "incidence") {
    z_mat <- ensure_real_matrix(if (is.null(z_newdata)) newdata else z_newdata, "z_newdata")
    return(object$.handle$predict_incidence(z_mat))
  }
  if (is.null(times)) {
    stop("`times` numeric vector is required for survival prediction.", call. = FALSE)
  }
  x_mat <- ensure_real_matrix(newdata, "newdata")
  ts <- ensure_real_vec(times, "times")
  if (type == "latency_survival") {
    return(object$.handle$predict_latency_survival(x_mat, ts))
  }
  z_mat <- if (is.null(z_newdata)) x_mat else ensure_real_matrix(z_newdata, "z_newdata")
  object$.handle$predict_survival(x_mat, z_mat, ts)
}

#' Shared Frailty Cox Proportional Hazards Model via StatOxide
#'
#' Fits an exact Gamma or Log-Normal (Laplace / Gauss-Hermite quadrature)
#' Shared Frailty Cox PH model with block-Schur fixed-effect covariance,
#' Kendall's tau (for Gamma frailty), effective degrees of freedom, and
#' 50:50 mixture boundary LRT for frailty variance (`so-survival`).
#'
#' @param x Numeric covariate matrix (`n x p`, without intercept).
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param clusters Cluster membership vector (integer, numeric, factor, or
#'   character) with at least 2 distinct clusters.
#' @param dist Frailty distribution: `"gamma"` (default) or `"log_normal"`.
#' @param ties Tie-handling method: `"breslow"` (default) or `"efron"`.
#' @param n_quad Number of Gauss-Hermite quadrature nodes for `"log_normal"`
#'   refinement (default `20L`).
#' @param use_ghq Logical; apply Gauss-Hermite quadrature refinement for
#'   `"log_normal"` frailty? Default `TRUE`.
#' @param max_iter Maximum inner PPL/EM iterations (default `200L`).
#' @param tol Convergence tolerance (default `1e-8`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of covariate names.
#' @returns An S3 object of class `"so_shared_frailty_cox"`.
#' @export
so_shared_frailty_cox <- function(
  x,
  time,
  event,
  clusters,
  dist = c("gamma", "log_normal"),
  ties = c("breslow", "efron"),
  n_quad = 20L,
  use_ghq = TRUE,
  max_iter = 200L,
  tol = 1e-8,
  level = 0.95,
  col_names = NULL
) {
  dist <- match.arg(dist)
  ties <- match.arg(ties)
  handle <- SharedFrailtyHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event,
    clusters,
    dist,
    ties,
    ensure_scalar_int(n_quad, "n_quad"),
    ensure_scalar_bool(use_ghq, "use_ghq"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(level, "level"),
    as_opt_chr_vec(col_names, "col_names")
  )
  info <- handle$info()
  structure(
    c(list(.handle = handle, call = match.call()), info),
    class = "so_shared_frailty_cox"
  )
}

#' @export
print.so_shared_frailty_cox <- function(x, ...) {
  cat(sprintf(
    "StatOxide Shared Frailty Cox (dist = %s, n = %d, events = %d, clusters = %d, theta = %.4f, edf = %.2f, frailty LRT p = %.4g)\n",
    x$dist,
    x$nobs,
    x$n_events,
    x$n_clusters,
    x$frailty_variance,
    x$edf,
    x$frailty_lr_p_value
  ))
  invisible(x)
}

#' @export
summary.so_shared_frailty_cox <- function(object, ...) {
  coef_mat <- cbind(
    Estimate = object$coef,
    `Std. Error` = object$se,
    `z value` = object$z_stats,
    `Pr(>|z|)` = object$p_values
  )
  rownames(coef_mat) <- object$feature_names
  list(
    call = object$call,
    dist = object$dist,
    coefficients = coef_mat,
    frailty_variance = object$frailty_variance,
    kendall_tau = object$kendall_tau,
    edf = object$edf,
    marginal_log_likelihood = object$marginal_log_likelihood,
    null_frailty_log_likelihood = object$null_frailty_log_likelihood,
    frailty_lr_stat = object$frailty_lr_stat,
    frailty_lr_p_value = object$frailty_lr_p_value,
    nobs = object$nobs,
    n_events = object$n_events,
    n_clusters = object$n_clusters
  )
}

#' @export
coef.so_shared_frailty_cox <- function(object, ...) {
  object$.handle$coef()
}

#' @export
vcov.so_shared_frailty_cox <- function(object, ...) {
  object$.handle$vcov_matrix()
}

#' @export
confint.so_shared_frailty_cox <- function(object, parm, level = 0.95, ...) {
  ci <- object$.handle$confint(ensure_scalar_real(level, "level"))
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
nobs.so_shared_frailty_cox <- function(object, ...) {
  as.integer(object$nobs)
}

#' @export
logLik.so_shared_frailty_cox <- function(object, ...) {
  structure(
    as.numeric(object$marginal_log_likelihood),
    df = as.numeric(object$edf),
    nobs = as.integer(object$nobs),
    class = "logLik"
  )
}

#' Aalen Additive Hazard Regression (Aalen 1989) via StatOxide
#'
#' Fits Aalen's non-parametric additive hazard regression model with
#' descending suffix-Gram increments, pointwise standard errors, terminal
#' covariance matrix, and variance-inverse or uniform integrated hypothesis
#' tests matching R `survival::aareg` (`so-survival`).
#'
#' @param x Numeric covariate matrix (`n x p`).
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param fit_intercept Logical; prepend baseline intercept column? Default
#'   `TRUE`.
#' @param weight_kind Integrated test weighting scheme: `"variance_inverse"`
#'   (default) or `"uniform"`.
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"`.
#' @param allow_rank_deficient_tail Logical; continue past the last full-rank
#'   event time via spectral pseudoinverse? Default `FALSE`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param col_names Optional character vector of covariate names.
#' @returns An S3 object of class `"so_aalen_additive"`.
#' @export
so_aalen_additive <- function(
  x,
  time,
  event,
  fit_intercept = TRUE,
  weight_kind = c("variance_inverse", "uniform"),
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  allow_rank_deficient_tail = FALSE,
  level = 0.95,
  col_names = NULL
) {
  weight_kind <- match.arg(weight_kind)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- AalenAdditiveHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(time, "time"),
    event,
    ensure_scalar_bool(fit_intercept, "fit_intercept"),
    weight_kind,
    ensure_scalar_bool(allow_rank_deficient_tail, "allow_rank_deficient_tail"),
    ensure_scalar_real(level, "level"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt,
    as_opt_chr_vec(col_names, "col_names")
  )
  info <- handle$info()
  structure(
    c(list(.handle = handle, call = match.call()), info),
    class = "so_aalen_additive"
  )
}

#' @export
print.so_aalen_additive <- function(x, ...) {
  cat(sprintf(
    "StatOxide Aalen Additive Hazard Model (n = %d, event times = %d, params = %d)\n",
    x$nobs,
    x$n_event_times,
    length(x$param_names)
  ))
  invisible(x)
}

#' @export
summary.so_aalen_additive <- function(object, ...) {
  data.frame(
    term = object$param_names,
    statistic = as.numeric(object$test_statistics),
    std.error = as.numeric(object$test_std_errors),
    z.value = as.numeric(object$z_values),
    p.value = as.numeric(object$p_values),
    stringsAsFactors = FALSE
  )
}

#' @export
nobs.so_aalen_additive <- function(object, ...) {
  as.integer(object$nobs)
}

#' @export
predict.so_aalen_additive <- function(object, times, ...) {
  object$.handle$cumulative_coef_at(ensure_real_vec(times, "times"))
}

#' Turnbull NPMLE for Interval-, Left-, and Right-Censored Survival Data
#'
#' Computes the non-parametric maximum likelihood estimator (NPMLE) of the
#' survival function for arbitrarily interval-, left-, and right-censored data
#' via hybrid EM-ICM active-set optimization (`interval::icfit` parity)
#' (`so-survival`).
#'
#' @param left Numeric vector of finite non-negative left endpoints `L_i`.
#' @param right Numeric vector of right endpoints `R_i >= L_i` (`Inf` denotes
#'   right-censoring `(L_i, Inf)`).
#' @param left_open Optional logical vector indicating open left boundaries
#'   (must be supplied together with `right_open`, or both omitted for standard
#'   `interval2` semantics).
#' @param right_open Optional logical vector indicating open right boundaries.
#' @param weights Optional non-negative observation weights.
#' @param max_iter Maximum hybrid EM-ICM iterations (default `500L`).
#' @param tol Simplex KKT convergence tolerance (default `1e-10`).
#' @param use_icm Logical; enable PAVA ICM acceleration? Default `TRUE`.
#' @returns An S3 object of class `"so_turnbull"`.
#' @export
so_turnbull <- function(
  left,
  right,
  left_open = NULL,
  right_open = NULL,
  weights = NULL,
  max_iter = 500L,
  tol = 1e-10,
  use_icm = TRUE
) {
  handle <- TurnbullHandle$fit(
    ensure_real_vec(left, "left"),
    ensure_real_vec(right, "right"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_bool(use_icm, "use_icm"),
    left_open,
    right_open,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  tbl <- handle$table()
  intervals_df <- data.frame(
    left = tbl$left,
    right = tbl$right,
    mass = tbl$mass,
    survival_after = tbl$survival_after,
    stringsAsFactors = FALSE
  )
  structure(
    list(
      .handle = handle,
      call = match.call(),
      intervals = intervals_df,
      left = tbl$left,
      right = tbl$right,
      mass = tbl$mass,
      survival_after = tbl$survival_after,
      log_likelihood = tbl$log_likelihood,
      max_kkt_violation = tbl$max_kkt_violation,
      converged = tbl$converged,
      iterations = tbl$iterations,
      nobs = tbl$nobs
    ),
    class = "so_turnbull"
  )
}

#' @export
print.so_turnbull <- function(x, ...) {
  cat(sprintf(
    "StatOxide Turnbull NPMLE (n = %d, intervals = %d, logLik = %.4f, converged = %s)\n",
    x$nobs,
    nrow(x$intervals),
    x$log_likelihood,
    if (isTRUE(x$converged)) "TRUE" else "FALSE"
  ))
  invisible(x)
}

#' @export
summary.so_turnbull <- function(object, ...) {
  object$intervals
}

#' @export
nobs.so_turnbull <- function(object, ...) {
  as.integer(object$nobs)
}

#' @export
logLik.so_turnbull <- function(object, ...) {
  structure(
    as.numeric(object$log_likelihood),
    df = as.numeric(nrow(object$intervals)),
    nobs = as.integer(object$nobs),
    class = "logLik"
  )
}

#' @export
predict.so_turnbull <- function(object, times, type = c("survival", "bounds"), ...) {
  type <- match.arg(type)
  ts <- ensure_real_vec(times, "times")
  if (type == "bounds") {
    res <- object$.handle$survival_bounds_at(ts)
    return(data.frame(
      time = res$time,
      lower = res$lower,
      upper = res$upper,
      stringsAsFactors = FALSE
    ))
  }
  object$.handle$survival_at(ts)
}

#' Survival Calibration Diagnostics (Austin, Harrell & van Klaveren 2020)
#'
#' Evaluates horizon calibration slope, calibration-in-the-large intercept,
#' smoothed calibration curve (natural cubic spline or IPCW-LOESS), and
#' Integrated Calibration Index (`ici`, `e50`, `e90`, `e_max`) at `horizon`
#' (`so-survival`).
#'
#' @param time Numeric vector of survival/censoring times.
#' @param event Event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param predicted_survival Numeric vector of predicted survival probabilities
#'   `S(horizon | x_i)` in `[0, 1]`.
#' @param horizon Strictly positive evaluation horizon `t*`.
#' @param method Calibration smoother: `"natural_spline"` (default) or
#'   `"ipcw_loess"`.
#' @returns An S3 object of class `"so_survival_calibration"`.
#' @export
so_survival_calibration <- function(
  time,
  event,
  predicted_survival,
  horizon,
  method = c("natural_spline", "ipcw_loess")
) {
  method <- match.arg(method)
  res <- rs_survival_calibration(
    ensure_real_vec(time, "time"),
    event,
    ensure_real_vec(predicted_survival, "predicted_survival"),
    ensure_scalar_real(horizon, "horizon"),
    method
  )
  structure(
    c(list(method = method), res),
    class = "so_survival_calibration"
  )
}

#' @export
print.so_survival_calibration <- function(x, ...) {
  cat(sprintf(
    "StatOxide Survival Calibration (horizon = %g, method = %s, ICI = %.4f, slope = %.4f, intercept = %.4f)\n",
    x$horizon,
    x$method,
    x$ici,
    x$slope,
    x$intercept
  ))
  invisible(x)
}

#' General-Graph Aalen-Johansen Multi-State Survival Model via StatOxide
#'
#' Estimates non-parametric matrix-product Aalen-Johansen transition
#' probability matrices `P(s, t)`, exact recursive Greenwood covariance,
#' state occupation probabilities, and Restricted Mean Time in State (RMST)
#' over arbitrary (including cyclic/reversible) transition graphs (`so-survival`).
#'
#' State indices are 0-based (`0` to `n_states - 1`); `NA` or `-1` in
#' `to_state` indicates right-censoring in `from_state`.
#'
#' @param subject_id Subject identifier vector (integer, numeric, factor, or
#'   character).
#' @param start Numeric vector of episode entry times (`0 <= start < stop`).
#' @param stop Numeric vector of episode exit/censoring times.
#' @param from_state Non-negative 0-based integer vector of origin states.
#' @param to_state Non-negative 0-based integer vector of destination states
#'   (`NA` or `-1` if right-censored).
#' @param n_states Total number of states `S >= 2L`.
#' @param transitions Either a preset string (`"illness_death"`,
#'   `"illness_death_reversible"`, `"complete"`, `"competing_risks"`), a
#'   2-column matrix of 0-based `(from_state, to_state)` pairs, or a list of
#'   length-2 integer vectors.
#' @param start_time Landmark start time `s >= 0` (default `0.0`).
#' @param weights Optional positive episode weights.
#' @param state_names Optional character vector of state labels of length
#'   `n_states`.
#' @returns An S3 object of class `"so_multistate_aj"` with 3D arrays
#'   (`dim = c(M, S, S)` for transitions/hazards/SEs and `c(M, S^2, S^2)` for
#'   covariances).
#' @export
so_multistate_aj <- function(
  subject_id,
  start,
  stop,
  from_state,
  to_state,
  n_states,
  transitions,
  start_time = 0.0,
  weights = NULL,
  state_names = NULL
) {
  handle <- MultiStateAjHandle$fit(
    subject_id,
    ensure_real_vec(start, "start"),
    ensure_real_vec(stop, "stop"),
    from_state,
    to_state,
    ensure_scalar_int(n_states, "n_states"),
    transitions,
    ensure_scalar_real(start_time, "start_time"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    as_opt_chr_vec(state_names, "state_names")
  )
  info <- handle$info()
  structure(
    c(list(.handle = handle, call = match.call()), info),
    class = "so_multistate_aj"
  )
}

#' State Occupation Probabilities from a Multi-State Aalen-Johansen Fit
#'
#' Computes state occupation probabilities `pi(t)` and exact Greenwood
#' covariance at evaluation time `time` given initial state distribution
#' `initial_probs` (`so-survival`).
#'
#' @param object A fitted `so_multistate_aj` object returned by
#'   [so_multistate_aj()].
#' @param initial_probs Numeric probability vector of length `object$n_states`.
#' @param time Evaluation time `t`.
#' @returns Named list with `time`, `probs`, `cov`, and `std_errors`.
#' @export
so_multistate_state_occupation <- function(object, initial_probs, time) {
  if (!inherits(object, "so_multistate_aj")) {
    stop("`object` must be an `so_multistate_aj` object returned by `so_multistate_aj()`.", call. = FALSE)
  }
  object$.handle$state_occupation(
    ensure_real_vec(initial_probs, "initial_probs"),
    ensure_scalar_real(time, "time")
  )
}

#' Restricted Mean Time in State (RMST) for a Multi-State Aalen-Johansen Fit
#'
#' Computes exact backward-recursion Restricted Mean Time in State
#' `RMST_{ih}(s, tau)` with Greenwood variance and confidence intervals
#' (`so-survival`).
#'
#' @param object A fitted `so_multistate_aj` object returned by
#'   [so_multistate_aj()].
#' @param tau Horizon time `tau > object$start_time`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns Named list with `start_time`, `tau`, `rmst`, `variance`,
#'   `std_errors`, `ci_lower`, `ci_upper`, and `alpha`.
#' @export
so_multistate_rmst <- function(object, tau, level = 0.95) {
  if (!inherits(object, "so_multistate_aj")) {
    stop("`object` must be an `so_multistate_aj` object returned by `so_multistate_aj()`.", call. = FALSE)
  }
  object$.handle$rmst(
    ensure_scalar_real(tau, "tau"),
    ensure_scalar_real(level, "level")
  )
}

#' @export
print.so_multistate_aj <- function(x, ...) {
  cat(sprintf(
    "StatOxide Multi-State Aalen-Johansen (states = %d, start_time = %g, timepoints = %d)\n",
    x$n_states,
    x$start_time,
    length(x$timeline)
  ))
  invisible(x)
}

#' @export
summary.so_multistate_aj <- function(object, ...) {
  list(
    call = object$call,
    n_states = object$n_states,
    start_time = object$start_time,
    n_times = length(object$timeline),
    final_transition_probs = if (length(object$timeline) > 0L) {
      object$.handle$transition_prob_at(object$timeline[length(object$timeline)])
    } else {
      diag(object$n_states)
    }
  )
}

#' @export
predict.so_multistate_aj <- function(
  object,
  time,
  type = c("transition_prob", "std_error", "cov"),
  ...
) {
  type <- match.arg(type)
  t_val <- ensure_scalar_real(time, "time")
  if (type == "std_error") {
    return(object$.handle$std_error_at(t_val))
  }
  if (type == "cov") {
    return(object$.handle$cov_at(t_val))
  }
  object$.handle$transition_prob_at(t_val)
}

#' Markov Cox Multi-State Regression Model via StatOxide
#'
#' Fits transition-specific or shared-covariate Markov Cox multi-state
#' regression models on counting-process episodes (`so-survival`).
#'
#' State indices are 0-based (`0` to `n_states - 1`); `NA` or `-1` in
#' `to_state` indicates right-censoring.
#'
#' @param subject_id Subject identifier vector.
#' @param start Numeric vector of episode entry times.
#' @param stop Numeric vector of episode exit/censoring times.
#' @param from_state Non-negative 0-based origin state indices.
#' @param to_state Non-negative 0-based destination state indices (`NA` or `-1`
#'   if right-censored).
#' @param x Numeric covariate matrix (`n_episodes x p`).
#' @param n_states Number of states `S >= 2L`.
#' @param transitions Preset string (`"illness_death"`,
#'   `"illness_death_reversible"`, `"complete"`, `"competing_risks"`), 2-column
#'   matrix of 0-based `(from, to)` edges, or list of length-2 pairs.
#' @param mode Covariate sharing mode: `"transition_specific"` (default) or
#'   `"shared"`.
#' @param ties Tie-handling method: `"efron"` (default), `"breslow"`, or
#'   `"exact"`.
#' @param weights Optional positive episode weights.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param l1_ratio L1 penalty mixing ratio in `[0, 1]` (default `0.0`).
#' @param penalizer Non-negative elastic-net penalty (default `0.0`).
#' @param max_iter Maximum Cox Newton iterations (default `100L`).
#' @param tol Convergence tolerance (default `1e-9`).
#' @param col_names Optional character vector of covariate names.
#' @param state_names Optional character vector of state labels.
#' @returns An S3 object of class `"so_multistate_cox"`.
#' @export
so_multistate_cox <- function(
  subject_id,
  start,
  stop,
  from_state,
  to_state,
  x,
  n_states,
  transitions,
  mode = c("transition_specific", "shared"),
  ties = c("efron", "breslow", "exact"),
  weights = NULL,
  level = 0.95,
  l1_ratio = 0.0,
  penalizer = 0.0,
  max_iter = 100L,
  tol = 1e-9,
  col_names = NULL,
  state_names = NULL
) {
  mode <- match.arg(mode)
  ties <- match.arg(ties)
  handle <- MultiStateCoxHandle$fit(
    subject_id,
    ensure_real_vec(start, "start"),
    ensure_real_vec(stop, "stop"),
    from_state,
    to_state,
    ensure_real_matrix(x, "x"),
    ensure_scalar_int(n_states, "n_states"),
    transitions,
    mode,
    ties,
    ensure_scalar_real(level, "level"),
    ensure_scalar_real(l1_ratio, "l1_ratio"),
    ensure_scalar_real(penalizer, "penalizer"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    as_opt_chr_vec(col_names, "col_names"),
    as_opt_chr_vec(state_names, "state_names")
  )
  info <- handle$info()
  allowed_mat <- cbind(from = info$allowed_from, to = info$allowed_to)
  structure(
    list(
      .handle = handle,
      call = match.call(),
      n_states = info$n_states,
      mode = info$mode,
      n_covariates = info$n_covariates,
      state_names = info$state_names,
      allowed_transitions = allowed_mat,
      shared_fit = info$shared_fit,
      transitions = info$transitions
    ),
    class = "so_multistate_cox"
  )
}

#' @export
print.so_multistate_cox <- function(x, ...) {
  cat(sprintf(
    "StatOxide Multi-State Markov Cox (states = %d, mode = %s, transitions = %d, covariates = %d)\n",
    x$n_states,
    x$mode,
    length(x$transitions),
    x$n_covariates
  ))
  invisible(x)
}

#' @export
summary.so_multistate_cox <- function(object, ...) {
  trans_df <- data.frame(
    transition_id = vapply(object$transitions, function(tr) tr$transition_id, integer(1L)),
    from_state = vapply(object$transitions, function(tr) tr$from_state, integer(1L)),
    to_state = vapply(object$transitions, function(tr) tr$to_state, integer(1L)),
    n_events = vapply(object$transitions, function(tr) tr$n_events, integer(1L)),
    n_at_risk_episodes = vapply(object$transitions, function(tr) tr$n_at_risk_episodes, integer(1L)),
    stringsAsFactors = FALSE
  )
  list(
    call = object$call,
    n_states = object$n_states,
    mode = object$mode,
    n_covariates = object$n_covariates,
    transitions = trans_df,
    shared_fit = object$shared_fit
  )
}

#' @export
predict.so_multistate_cox <- function(object, newdata, s, t, ...) {
  x_vec <- ensure_real_vec(as.numeric(newdata), "newdata")
  object$.handle$predict_transition_probs(
    x_vec,
    ensure_scalar_real(s, "s"),
    ensure_scalar_real(t, "t")
  )
}

#' Recurrent Event Cox Regression (AG / PWP-TT / PWP-GT / WLW) via StatOxide
#'
#' Fits recurrent-event Cox models (`"andersen_gill"`, `"pwp_total_time"`,
#' `"pwp_gap_time"`, or `"wlw_marginal"`) with exact subject-clustered Lin-Wei
#' sandwich covariance (`so-survival`).
#'
#' @param subject_id Subject identifier vector.
#' @param start Numeric vector of interval entry times (`0 <= start < stop`).
#' @param stop Numeric vector of interval exit/censoring times.
#' @param event Recurrent event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param x Numeric covariate matrix (`n_intervals x p`).
#' @param method Recurrent-event formulation: `"andersen_gill"` (default),
#'   `"pwp_total_time"`, `"pwp_gap_time"`, or `"wlw_marginal"`.
#' @param max_order Optional positive integer cap `K_max` on event-order strata
#'   for PWP and WLW formulations.
#' @param stratum_specific_coefs Logical; estimate stratum-specific covariate
#'   blocks in `"wlw_marginal"`? Default `FALSE`.
#' @param ties Tie-handling method: `"efron"` (default), `"breslow"`, or
#'   `"exact"`.
#' @param weights Optional non-negative observation weights.
#' @param weight_type Observation weight semantics when `weights` is provided:
#'   `"analytic"` (default), `"frequency"`, or `"sampling"`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param l1_ratio L1 penalty mixing ratio in `[0, 1]` (default `0.0`).
#' @param penalizer Non-negative elastic-net penalty (default `0.0`).
#' @param max_iter Maximum Newton iterations (default `100L`).
#' @param tol Convergence tolerance (default `1e-9`).
#' @param col_names Optional character vector of covariate names.
#' @returns An S3 object of class `"so_recurrent_events"`.
#' @export
so_recurrent_events <- function(
  subject_id,
  start,
  stop,
  event,
  x,
  method = c("andersen_gill", "pwp_total_time", "pwp_gap_time", "wlw_marginal"),
  max_order = NULL,
  stratum_specific_coefs = FALSE,
  ties = c("efron", "breslow", "exact"),
  weights = NULL,
  weight_type = c("analytic", "frequency", "sampling"),
  level = 0.95,
  l1_ratio = 0.0,
  penalizer = 0.0,
  max_iter = 100L,
  tol = 1e-9,
  col_names = NULL
) {
  method <- match.arg(method)
  ties <- match.arg(ties)
  wt <- resolve_weight_type(weights, weight_type, missing(weight_type))
  handle <- RecurrentEventHandle$fit(
    ensure_real_matrix(x, "x"),
    subject_id,
    ensure_real_vec(start, "start"),
    ensure_real_vec(stop, "stop"),
    event,
    method,
    ensure_scalar_bool(stratum_specific_coefs, "stratum_specific_coefs"),
    ties,
    ensure_scalar_real(level, "level"),
    ensure_scalar_real(l1_ratio, "l1_ratio"),
    ensure_scalar_real(penalizer, "penalizer"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    as_opt_int(max_order, "max_order"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    wt,
    as_opt_chr_vec(col_names, "col_names")
  )
  info <- handle$info()
  info$wald_test <- new_so_htest(info$wald_test)
  structure(
    c(list(.handle = handle, call = match.call(), nobs = info$n_intervals), info),
    class = "so_recurrent_events"
  )
}

#' @export
print.so_recurrent_events <- function(x, ...) {
  cat(sprintf(
    "StatOxide Recurrent Event Cox (method = %s, subjects = %d, intervals = %d, events = %d, strata = %d, converged = %s)\n",
    x$method,
    x$n_subjects,
    x$n_intervals,
    x$n_events,
    x$n_strata,
    if (isTRUE(x$converged)) "TRUE" else "FALSE"
  ))
  invisible(x)
}

#' @export
summary.so_recurrent_events <- function(object, ...) {
  coef_mat <- cbind(
    Estimate = object$coef,
    `exp(coef)` = object$hazard_ratios,
    `Robust SE` = object$se,
    `Naive SE` = object$naive_se,
    `z value` = object$z_stats,
    `Pr(>|z|)` = object$p_values
  )
  rownames(coef_mat) <- object$feature_names
  list(
    call = object$call,
    method = object$method,
    coefficients = coef_mat,
    confint = object$conf_int,
    log_likelihood = object$log_likelihood,
    null_log_likelihood = object$null_log_likelihood,
    wald_test = object$wald_test,
    n_subjects = object$n_subjects,
    n_intervals = object$n_intervals,
    n_events = object$n_events,
    n_strata = object$n_strata,
    converged = object$converged
  )
}

#' @export
coef.so_recurrent_events <- function(object, ...) {
  object$.handle$coef()
}

#' @export
vcov.so_recurrent_events <- function(object, ...) {
  object$.handle$vcov_matrix()
}

#' @export
confint.so_recurrent_events <- function(object, parm, level = 0.95, ...) {
  ci <- object$.handle$confint(ensure_scalar_real(level, "level"))
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

#' @export
nobs.so_recurrent_events <- function(object, ...) {
  as.integer(object$n_intervals)
}

#' @export
logLik.so_recurrent_events <- function(object, ...) {
  structure(
    as.numeric(object$log_likelihood),
    df = as.numeric(length(object$coef)),
    nobs = as.integer(object$n_intervals),
    class = "logLik"
  )
}

#' Nelson-Aalen Mean Cumulative Function (Lawless & Nadeau 1995) via StatOxide
#'
#' Estimates the non-parametric Mean Cumulative Function (MCF) for recurrent
#' events with Lawless & Nadeau (1995) robust influence-function variance and
#' log-scale confidence intervals (`so-survival`).
#'
#' @param subject_id Subject identifier vector.
#' @param start Numeric vector of interval entry times (`0 <= start < stop`).
#' @param stop Numeric vector of interval exit/censoring times.
#' @param event Recurrent event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_mcf"`.
#' @export
so_mcf_nelson_aalen <- function(subject_id, start, stop, event, level = 0.95) {
  handle <- McfHandle$fit_nelson_aalen(
    subject_id,
    ensure_real_vec(start, "start"),
    ensure_real_vec(stop, "stop"),
    event,
    ensure_scalar_real(level, "level")
  )
  tbl <- handle$table()
  structure(
    c(list(.handle = handle, call = match.call(), estimator = "nelson_aalen"), tbl),
    class = "so_mcf"
  )
}

#' Ghosh-Lin Mean Cumulative Function with Competing Terminal Event
#'
#' Estimates the Ghosh & Lin (2000) Mean Cumulative Function (MCF) accounting
#' for a competing terminal event (e.g., death) with exact influence-function
#' variance and log-scale confidence intervals (`so-survival`).
#'
#' @param followup Numeric vector of subject follow-up times `X_i = min(D_i, C_i) > 0`.
#' @param terminal_event Terminal event indicator vector (`TRUE`/`FALSE` or `1`/`0`).
#' @param recurrent_times List of length `length(followup)` where each element
#'   is a numeric vector of that subject's recurrent event times in
#'   `(0, followup[i]]` (or `numeric(0)` / `NULL` for zero recurrent events).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns An S3 object of class `"so_mcf"`.
#' @export
so_mcf_ghosh_lin <- function(followup, terminal_event, recurrent_times, level = 0.95) {
  if (!is.list(recurrent_times)) {
    stop("`recurrent_times` must be a list of numeric vectors (one per subject).", call. = FALSE)
  }
  handle <- McfHandle$fit_ghosh_lin(
    ensure_real_vec(followup, "followup"),
    terminal_event,
    recurrent_times,
    ensure_scalar_real(level, "level")
  )
  tbl <- handle$table()
  structure(
    c(list(.handle = handle, call = match.call(), estimator = "ghosh_lin"), tbl),
    class = "so_mcf"
  )
}

#' @export
print.so_mcf <- function(x, ...) {
  cat(sprintf(
    "StatOxide Mean Cumulative Function (%s, subjects = %d, timepoints = %d, terminal_aware = %s)\n",
    x$estimator,
    x$n_subjects,
    length(x$timeline),
    if (is.null(x$n_terminal_events)) "FALSE" else "TRUE"
  ))
  invisible(x)
}

#' @export
summary.so_mcf <- function(object, ...) {
  df <- data.frame(
    time = object$timeline,
    mcf = object$mcf,
    variance = object$variance,
    std.err = object$std_error,
    lower = object$ci_lower,
    upper = object$ci_upper,
    n.risk = object$n_at_risk,
    n.event = object$n_events,
    stringsAsFactors = FALSE
  )
  if (!is.null(object$n_terminal_events)) {
    df$n.terminal <- object$n_terminal_events
    df$terminal.surv <- object$terminal_survival
  }
  df
}

#' @export
predict.so_mcf <- function(object, times, ...) {
  object$.handle$mcf_at(ensure_real_vec(times, "times"))
}
