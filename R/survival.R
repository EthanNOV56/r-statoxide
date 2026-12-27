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
