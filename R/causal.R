# Layer 1 API: Causal Inference & Econometric Identification (`so-causal` & `so-panel`)

wrap_causal_fit <- function(handle, call, extra_class = NULL) {
  diag <- handle$diagnostics()
  structure(
    c(
      list(.handle = handle, call = call, method = diag$method),
      diag$extras
    ),
    class = unique(c(extra_class, "so_causal", "so_fit"))
  )
}

#' Double/Debiased ML Partially Linear Regression (DML-PLR)
#'
#' Estimates causal treatment effects via Chernozhukov et al. (2018) cross-fitted
#' Partially Linear Regression (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Numeric treatment vector of length `n` or treatment matrix (`n x p_d`).
#' @param x Numeric confounder matrix (`n x p`).
#' @param ml_l Outcome nuisance regressor (`"ridge"`, `"lasso"`, `"elastic_net"`,
#'   `"spline_gam"`, `"tree"`, `"rf"`, `"honest_rf"`, `"gbdt"`). Default `"ridge"`.
#' @param ml_m Treatment nuisance regressor. Default `"ridge"`.
#' @param score Orthogonal score: `"partialling_out"` (default) or `"iv_type"`.
#' @param n_folds Cross-fitting fold count (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_plr <- function(
  y,
  d,
  x,
  ml_l = "ridge",
  ml_m = "ridge",
  score = c("partialling_out", "iv_type"),
  n_folds = 5L,
  n_rep = 1L,
  level = 0.95,
  seed = 42L
) {
  score <- match.arg(score)
  d_arg <- if (is.matrix(d)) ensure_real_matrix(d, "d") else ensure_real_vec(d, "d")
  handle <- CausalFitHandle$fit_dml_plr(
    ensure_real_vec(y, "y"),
    d_arg,
    ensure_real_matrix(x, "x"),
    as.character(ml_l)[1L],
    as.character(ml_m)[1L],
    score,
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L]
  )
  wrap_causal_fit(handle, match.call())
}

#' Double/Debiased ML Interactive Regression Model (DML-IRM)
#'
#' Estimates ATE or ATTE for binary treatments via cross-fitted Neyman-orthogonal
#' Interactive Regression Model (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Binary treatment vector (`0`/`1` or `FALSE`/`TRUE`).
#' @param x Numeric confounder matrix (`n x p`).
#' @param ml_g Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Propensity classifier (`"logit"`, `"lasso_logit"`, `"spline_gam"`,
#'   `"tree"`, `"rf"`, `"honest_rf"`, `"gbdt"`). Default `"logit"`.
#' @param score Target estimand: `"ate"` (default) or `"atte"`.
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param propensity_clip Propensity score clipping floor (default `0.01`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_irm <- function(
  y,
  d,
  x,
  ml_g = "ridge",
  ml_m = "logit",
  score = c("ate", "atte"),
  n_folds = 5L,
  n_rep = 1L,
  propensity_clip = 0.01,
  level = 0.95,
  seed = 42L
) {
  score <- match.arg(score)
  handle <- CausalFitHandle$fit_dml_irm(
    ensure_real_vec(y, "y"),
    d,
    ensure_real_matrix(x, "x"),
    as.character(ml_g)[1L],
    as.character(ml_m)[1L],
    score,
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(propensity_clip)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L]
  )
  wrap_causal_fit(handle, match.call())
}

#' Inverse Probability Weighting (IPW) Causal Estimator
#'
#' Estimates ATE or ATT via Horvitz-Thompson or stabilized Hajek IPW with
#' cross-fitted propensity scores (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or `FALSE`/`TRUE`).
#' @param x Numeric confounder matrix (`n x p`).
#' @param estimand `"ate"` (default) or `"att"`.
#' @param propensity Propensity classifier name (default `"logit"`).
#' @param stabilized Logical; use Hajek stabilized weights? Default `TRUE`.
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param propensity_clip Propensity score clipping threshold (default `0.01`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_ipw <- function(
  y,
  treat,
  x,
  estimand = c("ate", "att"),
  propensity = "logit",
  stabilized = TRUE,
  n_folds = 5L,
  propensity_clip = 0.01,
  level = 0.95,
  seed = 42L
) {
  estimand <- match.arg(estimand)
  handle <- CausalFitHandle$fit_ipw(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x, "x"),
    estimand,
    as.character(propensity)[1L],
    isTRUE(stabilized),
    as.integer(n_folds)[1L],
    as.double(propensity_clip)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L]
  )
  wrap_causal_fit(handle, match.call())
}

#' Augmented Inverse Probability Weighting (Doubly Robust AIPW)
#'
#' Estimates ATE or ATT via cross-fitted Doubly Robust AIPW (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or `FALSE`/`TRUE`).
#' @param x Numeric confounder matrix (`n x p`).
#' @param estimand `"ate"` (default) or `"att"`.
#' @param outcome Outcome nuisance regressor name (default `"ridge"`).
#' @param propensity Propensity classifier name (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param propensity_clip Propensity clipping floor (default `0.01`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_aipw <- function(
  y,
  treat,
  x,
  estimand = c("ate", "att"),
  outcome = "ridge",
  propensity = "logit",
  n_folds = 5L,
  propensity_clip = 0.01,
  level = 0.95,
  seed = 42L
) {
  estimand <- match.arg(estimand)
  handle <- CausalFitHandle$fit_aipw(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x, "x"),
    estimand,
    as.character(outcome)[1L],
    as.character(propensity)[1L],
    as.integer(n_folds)[1L],
    as.double(propensity_clip)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L]
  )
  wrap_causal_fit(handle, match.call())
}

#' Propensity Score & Mahalanobis Matching (Abadie-Imbens)
#'
#' Estimates ATE or ATT via bias-corrected nearest-k matching with
#' Abadie-Imbens variance (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or `FALSE`/`TRUE`).
#' @param x Numeric covariate matrix (`n x p`).
#' @param estimand `"ate"` (default) or `"att"`.
#' @param metric Distance metric: `"mahalanobis"` (default), `"euclidean"`, or
#'   `"propensity"`.
#' @param n_neighbors Number of nearest neighbors `M >= 1` (default `4L`).
#' @param caliper Optional maximum distance caliper.
#' @param bias_adjustment Logical; apply Abadie-Imbens (2011) linear bias
#'   correction? Default `TRUE`.
#' @param propensity_scores Optional precomputed propensity score vector when
#'   `metric = "propensity"`.
#' @param level Confidence level (default `0.95`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_psm <- function(
  y,
  treat,
  x,
  estimand = c("ate", "att"),
  metric = c("mahalanobis", "euclidean", "propensity"),
  n_neighbors = 4L,
  caliper = NULL,
  bias_adjustment = TRUE,
  propensity_scores = NULL,
  level = 0.95
) {
  estimand <- match.arg(estimand)
  metric <- match.arg(metric)
  handle <- CausalFitHandle$fit_psm(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x, "x"),
    estimand,
    metric,
    as.integer(n_neighbors)[1L],
    isTRUE(bias_adjustment),
    as.double(level)[1L],
    if (is.null(caliper)) NULL else as.double(caliper)[1L],
    if (is.null(propensity_scores)) NULL else ensure_real_vec(propensity_scores, "propensity_scores")
  )
  wrap_causal_fit(handle, match.call())
}

#' Instrumental Variables Estimation (2SLS / LIML / Fuller / JIVE / UJIVE / GMM / CUE)
#'
#' Fits 2SLS, LIML, Fuller(`alpha`), JIVE1, UJIVE, two-step GMM, or CUE
#' instrumental-variable models with optional high-dimensional fixed effects and
#' weak-IV diagnostics (`so-panel`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param x_endog Numeric vector or matrix of endogenous regressors (`n x k`).
#' @param z_excl Numeric vector or matrix of excluded instruments (`n x l`).
#' @param x_exog Optional numeric matrix of exogenous controls (include a
#'   column of 1s for an intercept when not absorbing fixed effects).
#' @param fe_groups Optional list of fixed-effect grouping vectors.
#' @param estimator `"2sls"` (default), `"liml"`, `"fuller"`, `"jive"`,
#'   `"ujive"`, `"gmm"`, or `"cue"`.
#' @param vcov Covariance estimator: `"OLS"` (default), `"HC0"`-`"HC4"`,
#'   `"HAC"`, `"Cluster"`, `"MultiWayCluster"`, or `"DriscollKraay"`.
#' @param cluster Optional cluster grouping vector (for one-way clustering) or
#'   list of grouping vectors (for multi-way clustering).
#' @param level Confidence level (default `0.95`).
#' @param fuller_alpha Non-negative Fuller modification parameter `alpha` when
#'   `estimator = "fuller"` (default `1.0`).
#' @param time_ids Optional time-period identifier vector when
#'   `vcov = "DriscollKraay"`.
#' @param lags Optional non-negative lag bandwidth for `"HAC"` or
#'   `"DriscollKraay"` covariance.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_iv_2sls <- function(
  y,
  x_endog,
  z_excl,
  x_exog = NULL,
  fe_groups = NULL,
  estimator = c("2sls", "liml", "fuller", "jive", "ujive", "gmm", "cue"),
  vcov = "OLS",
  cluster = NULL,
  level = 0.95,
  fuller_alpha = 1.0,
  time_ids = NULL,
  lags = NULL
) {
  estimator <- match.arg(estimator)
  en_mat <- if (is.matrix(x_endog)) {
    ensure_real_matrix(x_endog, "x_endog")
  } else {
    matrix(ensure_real_vec(x_endog, "x_endog"), ncol = 1L, dimnames = list(NULL, "endog1"))
  }
  z_mat <- if (is.matrix(z_excl)) {
    ensure_real_matrix(z_excl, "z_excl")
  } else {
    matrix(ensure_real_vec(z_excl, "z_excl"), ncol = 1L, dimnames = list(NULL, "z1"))
  }
  ex_mat <- if (is.null(x_exog)) {
    NULL
  } else if (is.matrix(x_exog)) {
    ensure_real_matrix(x_exog, "x_exog")
  } else {
    matrix(ensure_real_vec(x_exog, "x_exog"), ncol = 1L, dimnames = list(NULL, "exog1"))
  }
  handle <- CausalFitHandle$fit_iv_2sls(
    ensure_real_vec(y, "y"),
    en_mat,
    z_mat,
    estimator,
    as.character(vcov)[1L],
    as.double(level)[1L],
    as.double(fuller_alpha)[1L],
    ex_mat,
    fe_groups,
    cluster,
    time_ids,
    as_opt_int(lags, "lags")
  )
  wrap_causal_fit(handle, match.call())
}

#' Two-Way Fixed Effects Difference-in-Differences (TWFE DiD)
#'
#' Absorbs unit and time fixed effects via StatOxide's HDFE alternating
#' projections (`so-panel`) and estimates the treatment effect with unit-,
#' multi-way-, Driscoll-Kraay, HAC, HC, or classical standard errors.
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric treatment indicator vector of length `n`.
#' @param unit_id Unit identifier vector of length `n`.
#' @param time_id Time-period identifier vector of length `n`.
#' @param x Optional numeric matrix of time-varying covariates (`n x p`).
#' @param vcov Covariance estimator: `"Cluster"` (default, clusters by `unit_id`
#'   when `cluster = NULL`), `"MultiWayCluster"` (defaults to `list(unit_id, time_id)`
#'   when `cluster = NULL`), `"DriscollKraay"` (uses `time_id`), `"HAC"`,
#'   `"OLS"`, or `"HC0"`-`"HC4"`.
#' @param cluster Optional custom cluster grouping vector or list of vectors.
#' @param lags Optional non-negative lag bandwidth for `"HAC"` or
#'   `"DriscollKraay"` covariance.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_did_twfe <- function(
  y,
  treat,
  unit_id,
  time_id,
  x = NULL,
  vcov = "Cluster",
  cluster = NULL,
  lags = NULL
) {
  handle <- CausalFitHandle$fit_did_twfe(
    ensure_real_vec(y, "y"),
    ensure_real_vec(treat, "treat"),
    unit_id,
    time_id,
    as.character(vcov)[1L],
    if (is.null(x)) NULL else ensure_real_matrix(x, "x"),
    cluster,
    as_opt_int(lags, "lags")
  )
  wrap_causal_fit(handle, match.call())
}

#' Callaway & Sant'Anna (2021) Staggered Difference-in-Differences
#'
#' Estimates cohort-time average treatment effects `ATT(g, t)` and requested
#' aggregation (`"simple"`, `"dynamic"`, `"group"`, `"calendar"`) with
#' multiplier bootstrap inference (`so-panel`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param unit_id Non-negative integer unit identifiers of length `n`.
#' @param time_id Non-negative integer time-period identifiers of length `n`.
#' @param first_treat Integer first adoption period per observation (`0` or
#'   `NA` for never-treated units).
#' @param covariates Optional numeric covariate matrix (`n x p`).
#' @param control_group `"never_treated"` (default) or `"not_yet_treated"`.
#' @param method `"doubly_robust"` (default), `"outcome_regression"`, or `"ipw"`.
#' @param aggregation `"simple"` (default), `"dynamic"`, `"group"`, or
#'   `"calendar"`.
#' @param n_boot Multiplier bootstrap draws (default `200L`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_did_cs <- function(
  y,
  unit_id,
  time_id,
  first_treat,
  covariates = NULL,
  control_group = c("never_treated", "not_yet_treated"),
  method = c("doubly_robust", "outcome_regression", "ipw"),
  aggregation = c("simple", "dynamic", "group", "calendar"),
  n_boot = 200L,
  level = 0.95,
  seed = 42L
) {
  control_group <- match.arg(control_group)
  method <- match.arg(method)
  aggregation <- match.arg(aggregation)
  handle <- CausalFitHandle$fit_did_cs(
    ensure_real_vec(y, "y"),
    unit_id,
    time_id,
    first_treat,
    control_group,
    method,
    aggregation,
    as.integer(n_boot)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    if (is.null(covariates)) NULL else ensure_real_matrix(covariates, "covariates")
  )
  wrap_causal_fit(handle, match.call())
}

#' Sharp Regression Discontinuity Design (Calonico-Cattaneo-Titiunik)
#'
#' Estimates the sharp RDD local treatment effect with MSE-optimal bandwidth
#' selection and CCT robust bias-corrected inference (`so-panel`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param running_var Numeric running/forcing variable of length `n`.
#' @param cutoff Treatment cutoff threshold (default `0.0`).
#' @param kernel Local polynomial kernel: `"triangular"` (default),
#'   `"epanechnikov"`, or `"uniform"`.
#' @param poly_order Local polynomial order (default `1L`, local linear).
#' @param bandwidth Optional fixed bandwidth (defaults to MSE-optimal IK/CCT).
#' @param level Confidence level (default `0.95`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_rd_sharp <- function(
  y,
  running_var,
  cutoff = 0.0,
  kernel = c("triangular", "epanechnikov", "uniform"),
  poly_order = 1L,
  bandwidth = NULL,
  level = 0.95
) {
  kernel <- match.arg(kernel)
  handle <- CausalFitHandle$fit_rd_sharp(
    ensure_real_vec(y, "y"),
    ensure_real_vec(running_var, "running_var"),
    as.double(cutoff)[1L],
    kernel,
    as.integer(poly_order)[1L],
    as.double(level)[1L],
    if (is.null(bandwidth)) NULL else as.double(bandwidth)[1L]
  )
  wrap_causal_fit(handle, match.call())
}

#' Abadie-Diamond-Hainmueller Synthetic Control Method
#'
#' Fits simplex-constrained Synthetic Control weights via StatOxide's IPM QP
#' solver (`so-panel`).
#'
#' @param y_panel Numeric balanced panel matrix (`n_units x n_periods`).
#' @param treated_unit 1-based row index of the treated unit.
#' @param treat_time 1-based column index of the first treatment period.
#' @param ridge Optional non-negative L2 ridge regularization on donor weights
#'   (default `0.0`).
#' @param run_placebo Logical; compute in-space placebo permutation p-value?
#'   Default `FALSE`.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_synth_control <- function(
  y_panel,
  treated_unit,
  treat_time,
  ridge = 0.0,
  run_placebo = FALSE
) {
  handle <- CausalFitHandle$fit_synth_control(
    ensure_real_matrix(y_panel, "y_panel"),
    as.integer(treated_unit)[1L],
    as.integer(treat_time)[1L],
    as.double(ridge)[1L],
    isTRUE(run_placebo)
  )
  wrap_causal_fit(handle, match.call())
}

#' Linear DoubleML Heterogeneous Treatment Effect (CATE) Estimator
#'
#' Fits EconML-style LinearDML estimating `tau(x) = beta0 + x' beta` with
#' cross-fitted nuisance models and HC3 sandwich inference (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric treatment vector of length `n`.
#' @param x_het Numeric effect-modifier matrix (`n x p_x`).
#' @param w_controls Optional numeric confounder matrix (`n x p_w`).
#' @param model_y Outcome nuisance regressor (default `"ridge"`).
#' @param model_t Treatment nuisance regressor (default `"ridge"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param fit_intercept Logical; include baseline CATE intercept? Default `TRUE`.
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_linear_dml", "so_causal", "so_fit")`.
#' @export
so_linear_dml <- function(
  y,
  treat,
  x_het,
  w_controls = NULL,
  model_y = "ridge",
  model_t = "ridge",
  n_folds = 5L,
  fit_intercept = TRUE,
  level = 0.95,
  seed = 42L
) {
  handle <- LinearDmlHandle$fit(
    ensure_real_vec(y, "y"),
    ensure_real_vec(treat, "treat"),
    ensure_real_matrix(x_het, "x_het"),
    as.character(model_y)[1L],
    as.character(model_t)[1L],
    as.integer(n_folds)[1L],
    isTRUE(fit_intercept),
    as.double(level)[1L],
    as.integer(seed)[1L],
    if (is.null(w_controls)) NULL else ensure_real_matrix(w_controls, "w_controls")
  )
  diag <- handle$diagnostics()
  structure(
    list(
      .handle = handle,
      call = match.call(),
      method = "linear_dml",
      ate = diag$ate,
      ate_se = diag$ate_se
    ),
    class = c("so_linear_dml", "so_causal", "so_fit")
  )
}

#' Structural Causal Model Graph (ADMG) & Shpitser-Pearl ID
#'
#' Builds an Acyclic Directed Mixed Graph (`so-causal`) supporting exact
#' Bayes-Ball d-separation, minimal backdoor/frontdoor/IV discovery, and the
#' complete Shpitser-Pearl (2006) recursive identification (`ID`) algorithm.
#'
#' @param directed Optional list of length-2 character vectors `c(from, to)` or
#'   2-column character matrix of directed edges `from -> to`.
#' @param bidirected Optional list of length-2 character vectors `c(u, v)` or
#'   2-column character matrix of bidirected latent-confounder arcs `u <-> v`.
#' @param dot Optional Graphviz DOT specification string.
#' @returns An S3 object of class `"so_causal_graph"` with methods `$nodes()`,
#'   `$topological_order()`, `$is_d_separated(x, y, z)`,
#'   `$find_backdoor_sets(treatment, outcome)`,
#'   `$find_frontdoor_sets(treatment, outcome)`,
#'   `$find_ivs(treatment, outcome, conditioning = character(0))`, and
#'   `$identify(treatment, outcome)`.
#' @export
so_causal_graph <- function(directed = NULL, bidirected = NULL, dot = NULL) {
  split_edge_pairs <- function(edges, label) {
    if (is.null(edges)) {
      return(list(from = NULL, to = NULL))
    }
    if (is.matrix(edges) && ncol(edges) == 2L) {
      return(list(from = as.character(edges[, 1L]), to = as.character(edges[, 2L])))
    }
    if (is.list(edges)) {
      from <- vapply(edges, function(e) as.character(e)[1L], character(1L))
      to <- vapply(edges, function(e) as.character(e)[2L], character(1L))
      return(list(from = from, to = to))
    }
    stop(sprintf("`%s` must be a list of pairs or 2-column matrix.", label), call. = FALSE)
  }
  d_edges <- split_edge_pairs(directed, "directed")
  b_edges <- split_edge_pairs(bidirected, "bidirected")
  handle <- CausalGraphHandle$from_edges(
    d_edges$from,
    d_edges$to,
    b_edges$from,
    b_edges$to,
    if (is.null(dot)) NULL else as.character(dot)[1L]
  )
  structure(
    list(
      .handle = handle,
      nodes = function() handle$nodes(),
      topological_order = function() handle$topological_order(),
      is_d_separated = function(x, y, z = character(0)) {
        handle$is_d_separated(as.character(x), as.character(y), as.character(z))
      },
      find_backdoor_sets = function(treatment, outcome) {
        handle$find_backdoor_sets(as.character(treatment)[1L], as.character(outcome)[1L])
      },
      find_frontdoor_sets = function(treatment, outcome) {
        handle$find_frontdoor_sets(as.character(treatment)[1L], as.character(outcome)[1L])
      },
      find_ivs = function(treatment, outcome, conditioning = character(0)) {
        cond <- if (length(conditioning) == 0L) NULL else as.character(conditioning)
        handle$find_ivs(as.character(treatment)[1L], as.character(outcome)[1L], cond)
      },
      identify = function(treatment, outcome) {
        handle$identify(as.character(treatment)[1L], as.character(outcome)[1L])
      }
    ),
    class = "so_causal_graph"
  )
}

#' @export
print.so_causal_graph <- function(x, ...) {
  nds <- x$nodes()
  cat(sprintf("StatOxide CausalGraph (%d nodes: %s)\n", length(nds), paste(nds, collapse = ", ")))
  invisible(x)
}

# ============================================================================
# Phase 2: Classical Causal Diagnostics & TMLE
# ============================================================================

#' Covariate Balance Standardized Mean Differences (SMD)
#'
#' Computes treated and control means, variances, standardized mean differences
#' (SMD), and variance ratios across all covariates with optional observation
#' weights (`so-causal`).
#'
#' @param x Numeric covariate matrix (`n x p`).
#' @param treat Binary treatment vector (`0`/`1` or `FALSE`/`TRUE`).
#' @param weights Optional non-negative observation weight vector of length `n`.
#' @returns A named list with `covariate`, `mean_treated`, `mean_control`,
#'   `var_treated`, `var_control`, `smd`, `variance_ratio`, and `max_abs_smd`.
#' @export
so_covariate_balance_smd <- function(x, treat, weights = NULL) {
  rs_causal_covariate_balance_smd(
    ensure_real_matrix(x, "x"),
    treat,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
}

#' Crump et al. (2009) Optimal Overlap Trimming Mask
#'
#' Computes the optimal or fixed symmetric propensity-score overlap mask
#' retaining units in `[threshold, 1 - threshold]` (`so-causal`).
#'
#' @param propensity Numeric propensity score vector in `(0, 1)`.
#' @param trim_tol Optional fixed symmetric trimming threshold in `(0, 0.5)`.
#'   Defaults to `NULL` for Crump et al. (2009) optimal data-driven threshold.
#' @returns A named list with logical `mask`, numeric `threshold`, integer
#'   `n_kept`, and integer `n_trimmed`.
#' @export
so_crump_overlap_mask <- function(propensity, trim_tol = NULL) {
  rs_causal_crump_overlap_mask(
    ensure_real_vec(propensity, "propensity"),
    if (is.null(trim_tol)) NULL else as.double(trim_tol)[1L]
  )
}

#' Targeted Maximum Likelihood Estimation (TMLE)
#'
#' Estimates ATE or ATT via van der Laan and Rubin (2006) cross-fitted
#' Targeted Maximum Likelihood Estimation with logistic fluctuation targeting
#' and Efficient Influence Function standard errors (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or `FALSE`/`TRUE`).
#' @param x Numeric confounder matrix (`n x p`).
#' @param estimand `"ate"` (default) or `"att"`.
#' @param outcome Outcome nuisance regressor name (default `"ridge"`).
#' @param propensity Propensity classifier name (default `"logit"`).
#' @param n_folds Cross-fitting folds (`>= 2` for CV-TMLE, `1L` for in-sample;
#'   default `5L`).
#' @param propensity_clip Propensity clipping floor (default `0.01`).
#' @param max_iter Maximum 1D Newton targeting iterations (default `100L`).
#' @param tol Convergence tolerance on targeting score (default `1e-10`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_tmle <- function(
  y,
  treat,
  x,
  estimand = c("ate", "att"),
  outcome = "ridge",
  propensity = "logit",
  n_folds = 5L,
  propensity_clip = 0.01,
  max_iter = 100L,
  tol = 1e-10,
  level = 0.95,
  seed = 42L
) {
  estimand <- match.arg(estimand)
  handle <- CausalFitHandle$fit_tmle(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x, "x"),
    estimand,
    as.character(outcome)[1L],
    as.character(propensity)[1L],
    as.integer(n_folds)[1L],
    as.double(propensity_clip)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L]
  )
  wrap_causal_fit(handle, match.call())
}

# ============================================================================
# Phase 2: DoubleML Models, Sensitivity Bounds & Multiplier Bootstrap
# ============================================================================

#' Double/Debiased ML Partially Linear IV Regression (DML-PLIV)
#'
#' Estimates causal effects under endogeneity via cross-fitted Partially Linear
#' Instrumental Variable regression (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Numeric endogenous treatment vector of length `n`.
#' @param z Numeric instrument vector of length `n`.
#' @param x Numeric confounder matrix (`n x p`).
#' @param ml_l Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Instrument nuisance regressor (default `"ridge"`).
#' @param ml_r Treatment nuisance regressor (default `"ridge"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector for cluster-grouped
#'   cross-fitting and cluster-robust standard errors.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_pliv <- function(
  y,
  d,
  z,
  x,
  ml_l = "ridge",
  ml_m = "ridge",
  ml_r = "ridge",
  n_folds = 5L,
  n_rep = 1L,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- CausalFitHandle$fit_dml_pliv(
    ensure_real_vec(y, "y"),
    ensure_real_vec(d, "d"),
    ensure_real_vec(z, "z"),
    ensure_real_matrix(x, "x"),
    as.character(ml_l)[1L],
    as.character(ml_m)[1L],
    as.character(ml_r)[1L],
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    clusters
  )
  wrap_causal_fit(handle, match.call())
}

#' Double/Debiased ML Interactive IV Model (DML-IIVM / LATE)
#'
#' Estimates the Local Average Treatment Effect (LATE) for binary treatment and
#' binary instrument via cross-fitted Interactive IV Model (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Binary endogenous treatment vector (`0`/`1` or logical).
#' @param z Binary instrument vector (`0`/`1` or logical).
#' @param x Numeric confounder matrix (`n x p`).
#' @param ml_g Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Instrument propensity classifier (default `"logit"`).
#' @param ml_r Treatment compliance classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param propensity_clip Propensity score clipping floor (default `0.01`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_iivm <- function(
  y,
  d,
  z,
  x,
  ml_g = "ridge",
  ml_m = "logit",
  ml_r = "logit",
  n_folds = 5L,
  n_rep = 1L,
  propensity_clip = 0.01,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- CausalFitHandle$fit_dml_iivm(
    ensure_real_vec(y, "y"),
    d,
    z,
    ensure_real_matrix(x, "x"),
    as.character(ml_g)[1L],
    as.character(ml_m)[1L],
    as.character(ml_r)[1L],
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(propensity_clip)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    clusters
  )
  wrap_causal_fit(handle, match.call())
}

#' Double/Debiased ML Difference-in-Differences for Panel Data (DML-DiD)
#'
#' Estimates ATT in two-period panel data via Chang (2020) / Sant'Anna-Zhao
#' Neyman-orthogonal cross-fitted DiD (`so-causal`).
#'
#' @param y0 Numeric pre-treatment outcome vector of length `n`.
#' @param y1 Numeric post-treatment outcome vector of length `n`.
#' @param d Binary treatment group indicator (`0`/`1` or logical).
#' @param x Numeric covariate matrix (`n x p`).
#' @param ml_g Outcome change nuisance regressor (default `"ridge"`).
#' @param ml_m Treatment propensity classifier (default `"logit"`).
#' @param in_sample_normalization Logical; apply Hajek in-sample IPW
#'   normalization? Default `TRUE`.
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param propensity_clip Propensity clipping floor (default `0.01`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_did <- function(
  y0,
  y1,
  d,
  x,
  ml_g = "ridge",
  ml_m = "logit",
  in_sample_normalization = TRUE,
  n_folds = 5L,
  n_rep = 1L,
  propensity_clip = 0.01,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- CausalFitHandle$fit_dml_did(
    ensure_real_vec(y0, "y0"),
    ensure_real_vec(y1, "y1"),
    d,
    ensure_real_matrix(x, "x"),
    as.character(ml_g)[1L],
    as.character(ml_m)[1L],
    isTRUE(in_sample_normalization),
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(propensity_clip)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    clusters
  )
  wrap_causal_fit(handle, match.call())
}

#' Double/Debiased ML Difference-in-Differences for Repeated Cross-Sections
#'
#' Estimates ATT in two-period repeated cross-sections via cross-fitted
#' Neyman-orthogonal DiD (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Binary treatment group indicator (`0`/`1` or logical).
#' @param t_post Binary post-period indicator (`0`/`1` or logical).
#' @param x Numeric covariate matrix (`n x p`).
#' @param ml_g Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Treatment propensity classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param propensity_clip Propensity clipping floor (default `0.01`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_did_cs <- function(
  y,
  d,
  t_post,
  x,
  ml_g = "ridge",
  ml_m = "logit",
  n_folds = 5L,
  n_rep = 1L,
  propensity_clip = 0.01,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- CausalFitHandle$fit_dml_did_cs(
    ensure_real_vec(y, "y"),
    d,
    t_post,
    ensure_real_matrix(x, "x"),
    as.character(ml_g)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(propensity_clip)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    clusters
  )
  wrap_causal_fit(handle, match.call())
}

#' Double/Debiased ML Sample Selection Model under MAR (DML-SSM)
#'
#' Estimates ATE under Missing-At-Random (MAR) outcome selection via
#' Bia-Huber-Laffers cross-fitted Neyman-orthogonal score (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n` (`NA` permitted when
#'   `s_selected == 0`).
#' @param d Binary treatment indicator (`0`/`1` or logical).
#' @param s_selected Binary outcome observation/selection indicator (`0`/`1`
#'   or logical).
#' @param x Numeric covariate matrix (`n x p`).
#' @param ml_g Outcome nuisance regressor (default `"ridge"`).
#' @param ml_pi Selection probability classifier (default `"logit"`).
#' @param ml_m Treatment propensity classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param propensity_clip Propensity clipping floor (default `0.01`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_ssm <- function(
  y,
  d,
  s_selected,
  x,
  ml_g = "ridge",
  ml_pi = "logit",
  ml_m = "logit",
  n_folds = 5L,
  n_rep = 1L,
  propensity_clip = 0.01,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- CausalFitHandle$fit_dml_ssm(
    ensure_real_vec(y, "y"),
    d,
    s_selected,
    ensure_real_matrix(x, "x"),
    as.character(ml_g)[1L],
    as.character(ml_pi)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(propensity_clip)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    clusters
  )
  wrap_causal_fit(handle, match.call())
}

#' Double/Debiased ML Average Potential Outcomes (DML-APO)
#'
#' Estimates Average Potential Outcomes `E[Y(d_0)]` for one or multiple discrete
#' multi-valued treatment arms (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Non-negative integer discrete treatment level vector of length `n`.
#' @param x Numeric covariate matrix (`n x p`).
#' @param treatment_levels Non-negative integer scalar or vector of target
#'   treatment levels.
#' @param ml_g Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Propensity classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param trimming_threshold Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `FALSE`.
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_apo <- function(
  y,
  d,
  x,
  treatment_levels,
  ml_g = "ridge",
  ml_m = "logit",
  n_folds = 5L,
  n_rep = 1L,
  trimming_threshold = 0.01,
  normalize_ipw = FALSE,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- CausalFitHandle$fit_dml_apo(
    ensure_real_vec(y, "y"),
    d,
    ensure_real_matrix(x, "x"),
    treatment_levels,
    as.character(ml_g)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(trimming_threshold)[1L],
    isTRUE(normalize_ipw),
    as.double(level)[1L],
    as.integer(seed)[1L],
    clusters
  )
  wrap_causal_fit(handle, match.call())
}

#' Double/Debiased ML Pairwise APO Contrast (`E[Y(d_1) - Y(d_0)]`)
#'
#' Estimates the pairwise causal contrast between two discrete treatment levels
#' accounting for exact cross-arm score covariance (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Non-negative integer discrete treatment level vector of length `n`.
#' @param x Numeric covariate matrix (`n x p`).
#' @param level_1 Target treated arm level (non-negative integer).
#' @param level_0 Reference baseline arm level (non-negative integer).
#' @param ml_g Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Propensity classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_rep Repeated cross-fitting splits (default `1L`).
#' @param trimming_threshold Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `FALSE`.
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_causal", "so_fit")`.
#' @export
so_dml_apo_contrast <- function(
  y,
  d,
  x,
  level_1,
  level_0,
  ml_g = "ridge",
  ml_m = "logit",
  n_folds = 5L,
  n_rep = 1L,
  trimming_threshold = 0.01,
  normalize_ipw = FALSE,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- CausalFitHandle$fit_dml_apo_contrast(
    ensure_real_vec(y, "y"),
    d,
    ensure_real_matrix(x, "x"),
    as.integer(level_1)[1L],
    as.integer(level_0)[1L],
    as.character(ml_g)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L],
    as.integer(n_rep)[1L],
    as.double(trimming_threshold)[1L],
    isTRUE(normalize_ipw),
    as.double(level)[1L],
    as.integer(seed)[1L],
    clusters
  )
  wrap_causal_fit(handle, match.call())
}

#' Chernozhukov et al. (2022) Nonparametric DML Sensitivity Bounds
#'
#' Computes omitted-variable bias point bounds, confidence bounds, and
#' robustness values (`rv`, `rva`) either directly from a supported DoubleML
#' fit (`so_dml_plr`, `so_dml_irm`, `so_dml_did`, `so_dml_apo`) or from raw
#' orthogonal score and Riesz-representer sensitivity elements (`so-causal`).
#'
#' @param x Either a fitted DoubleML `"so_causal"` object or a scalar numeric
#'   point estimate `theta`.
#' @param cf_y Outcome confounding variance share in `[0, 1)` (default `0.03`).
#' @param cf_d Treatment/Riesz confounding share in `[0, 1)` (default `0.03`).
#' @param rho Adversarial correlation in `[-1, 1]` (default `1.0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param null_hypothesis Null hypothesis value for robustness values (default
#'   `0.0`).
#' @param clusters Optional cluster identifier vector.
#' @param psi Optional orthogonal score vector (required when `x` is numeric).
#' @param psi_a Optional score Jacobian vector (required when `x` is numeric).
#' @param sigma2 Optional residual outcome variance (required when `x` is
#'   numeric).
#' @param nu2 Optional Riesz second moment (required when `x` is numeric).
#' @param psi_sigma2 Optional influence function vector for `sigma2`.
#' @param psi_nu2 Optional influence function vector for `nu2`.
#' @param riesz_rep Optional Riesz representer evaluations.
#' @returns A named list of sensitivity bounds, standard errors, confidence
#'   bounds, and robustness values (`rv`, `rva`).
#' @export
so_dml_sensitivity_bounds <- function(
  x,
  cf_y = 0.03,
  cf_d = 0.03,
  rho = 1.0,
  level = 0.95,
  null_hypothesis = 0.0,
  clusters = NULL,
  psi = NULL,
  psi_a = NULL,
  sigma2 = NULL,
  nu2 = NULL,
  psi_sigma2 = NULL,
  psi_nu2 = NULL,
  riesz_rep = NULL
) {
  if (inherits(x, "so_causal")) {
    return(x$.handle$dml_sensitivity(
      as.double(cf_y)[1L],
      as.double(cf_d)[1L],
      as.double(rho)[1L],
      as.double(level)[1L],
      as.double(null_hypothesis)[1L],
      clusters
    ))
  }
  rs_causal_dml_sensitivity_bounds(
    as.double(x)[1L],
    ensure_real_vec(psi, "psi"),
    ensure_real_vec(psi_a, "psi_a"),
    as.double(sigma2)[1L],
    as.double(nu2)[1L],
    ensure_real_vec(psi_sigma2, "psi_sigma2"),
    ensure_real_vec(psi_nu2, "psi_nu2"),
    as.double(cf_y)[1L],
    as.double(cf_d)[1L],
    as.double(rho)[1L],
    as.double(level)[1L],
    as.double(null_hypothesis)[1L],
    if (is.null(riesz_rep)) NULL else ensure_real_vec(riesz_rep, "riesz_rep"),
    clusters
  )
}

#' Simultaneous Multiplier Bootstrap & Romano-Wolf Stepdown Inference
#'
#' Computes simultaneous uniform confidence bands and Romano-Wolf FWER-adjusted
#' p-values for a fitted DoubleML object or raw orthogonal score matrices
#' (`so-causal`).
#'
#' @param x Either a fitted DoubleML `"so_causal"` object or a numeric vector
#'   of point estimates of length `K`.
#' @param n_boot Number of multiplier bootstrap draws (default `500L`).
#' @param method Multiplier distribution: `"normal"` (default), `"rademacher"`,
#'   or `"wild"` (Mammen two-point).
#' @param level Family-wise confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param psi Optional `n x K` orthogonal score matrix (required when `x` is
#'   numeric).
#' @param psi_a Optional `n x K` score Jacobian matrix (required when `x` is
#'   numeric).
#' @returns A named list with `critical_value`, `std_errors`, `t_stats`,
#'   `joint_conf_int`, `romano_wolf_p_values`, `unadjusted_p_values`, `n_boot`,
#'   and `alpha`.
#' @export
so_multiplier_bootstrap <- function(
  x,
  n_boot = 500L,
  method = c("normal", "rademacher", "wild"),
  level = 0.95,
  seed = 42L,
  psi = NULL,
  psi_a = NULL
) {
  method <- match.arg(method)
  if (inherits(x, "so_causal")) {
    return(x$.handle$dml_multiplier_bootstrap(
      as.integer(n_boot)[1L],
      method,
      as.double(level)[1L],
      as.integer(seed)[1L]
    ))
  }
  psi_mat <- if (is.matrix(psi)) {
    ensure_real_matrix(psi, "psi")
  } else {
    matrix(ensure_real_vec(psi, "psi"), ncol = 1L)
  }
  psi_a_mat <- if (is.matrix(psi_a)) {
    ensure_real_matrix(psi_a, "psi_a")
  } else {
    matrix(ensure_real_vec(psi_a, "psi_a"), ncol = 1L)
  }
  rs_causal_multiplier_bootstrap(
    ensure_real_vec(x, "x"),
    psi_mat,
    psi_a_mat,
    as.integer(n_boot)[1L],
    method,
    as.double(level)[1L],
    as.integer(seed)[1L]
  )
}

# ============================================================================
# Phase 2: EconML CATE Learners, Heterogeneity Tests & PolicyTree
# ============================================================================

#' Sparse Linear DoubleML (Debiased Lasso CATE)
#'
#' Fits high-dimensional SparseLinearDML using cross-fitted orthogonalization
#' and Zhang-Zhang / van de Geer Debiased Lasso post-selection inference
#' (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric treatment vector of length `n`.
#' @param x_het Numeric effect-modifier matrix (`n x p_x`).
#' @param w_controls Optional numeric confounder matrix (`n x p_w`).
#' @param model_y Outcome nuisance regressor (default `"ridge"`).
#' @param model_t Treatment nuisance regressor (default `"ridge"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param fit_intercept Logical; include baseline CATE intercept? Default `TRUE`.
#' @param debiased_folds CV folds for Debiased Lasso tuning (default `5L`).
#' @param lambda_init Optional fixed initial Lasso penalty.
#' @param lambda_nodewise Optional fixed nodewise Lasso penalty.
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_sparse_linear_dml", "so_causal", "so_fit")`.
#' @export
so_sparse_linear_dml <- function(
  y,
  treat,
  x_het,
  w_controls = NULL,
  model_y = "ridge",
  model_t = "ridge",
  n_folds = 5L,
  fit_intercept = TRUE,
  debiased_folds = 5L,
  lambda_init = NULL,
  lambda_nodewise = NULL,
  level = 0.95,
  seed = 42L
) {
  handle <- SparseLinearDmlHandle$fit(
    ensure_real_vec(y, "y"),
    ensure_real_vec(treat, "treat"),
    ensure_real_matrix(x_het, "x_het"),
    as.character(model_y)[1L],
    as.character(model_t)[1L],
    as.integer(n_folds)[1L],
    isTRUE(fit_intercept),
    as.integer(debiased_folds)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    if (is.null(w_controls)) NULL else ensure_real_matrix(w_controls, "w_controls"),
    if (is.null(lambda_init)) NULL else as.double(lambda_init)[1L],
    if (is.null(lambda_nodewise)) NULL else as.double(lambda_nodewise)[1L]
  )
  diag <- handle$diagnostics()
  structure(
    list(
      .handle = handle,
      call = match.call(),
      method = "sparse_linear_dml",
      ate = diag$ate,
      ate_se = diag$ate_se,
      lasso_coef = handle$lasso_coef(),
      y_tilde = diag$y_tilde,
      t_tilde = diag$t_tilde
    ),
    class = c("so_sparse_linear_dml", "so_causal", "so_fit")
  )
}

#' @export
predict.so_sparse_linear_dml <- function(object, newdata, se.fit = FALSE, level = 0.95, ...) {
  if (missing(newdata) || is.null(newdata)) {
    stop("`newdata` matrix is required for `predict()` on `so_sparse_linear_dml`.", call. = FALSE)
  }
  res <- object$.handle$predict_effect(
    ensure_real_matrix(newdata, "newdata"),
    isTRUE(se.fit),
    as.double(level)[1L]
  )
  if (isTRUE(se.fit)) as.data.frame(res) else res
}

#' Nonparametric DoubleML CATE Estimator (NonParamDML)
#'
#' Fits flexible nonparametric R-loss CATE models via cross-fitted residual
#' orthogonalization (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric treatment vector of length `n`.
#' @param x_het Numeric effect-modifier matrix (`n x p_x`).
#' @param w_controls Optional numeric confounder matrix (`n x p_w`).
#' @param model_y Outcome nuisance regressor (default `"ridge"`).
#' @param model_t Treatment nuisance regressor (default `"ridge"`).
#' @param model_final Final-stage CATE regressor (default `"ridge"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param min_t_tilde_tol Minimum absolute treatment residual threshold
#'   (default `1e-4`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_nonparam_dml", "so_cate")`.
#' @export
so_nonparam_dml <- function(
  y,
  treat,
  x_het,
  w_controls = NULL,
  model_y = "ridge",
  model_t = "ridge",
  model_final = "ridge",
  n_folds = 5L,
  min_t_tilde_tol = 1e-4,
  seed = 42L
) {
  handle <- NonParamDmlHandle$fit(
    ensure_real_vec(y, "y"),
    ensure_real_vec(treat, "treat"),
    ensure_real_matrix(x_het, "x_het"),
    as.character(model_y)[1L],
    as.character(model_t)[1L],
    as.character(model_final)[1L],
    as.integer(n_folds)[1L],
    as.double(min_t_tilde_tol)[1L],
    as.integer(seed)[1L],
    if (is.null(w_controls)) NULL else ensure_real_matrix(w_controls, "w_controls")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "nonparam_dml"), d),
    class = c("so_nonparam_dml", "so_cate")
  )
}

#' Causal Forest DoubleML CATE Estimator (CausalForestDML)
#'
#' Combines cross-fitted DoubleML orthogonalization with an honest Generalized
#' Random Forest (`GrfCausalForest`) yielding pointwise CATEs and BLB
#' confidence intervals (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric treatment vector of length `n`.
#' @param x_het Numeric effect-modifier matrix (`n x p_x`).
#' @param w_controls Optional numeric confounder matrix (`n x p_w`).
#' @param model_y Outcome nuisance regressor (default `"ridge"`).
#' @param model_t Treatment nuisance regressor (default `"ridge"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param n_trees Number of GRF trees (default `200L`).
#' @param sample_fraction Subsample fraction per tree (default `0.5`).
#' @param honesty Logical; enable Athey-Wager honesty? Default `TRUE`.
#' @param honesty_fraction Fraction of subsample for tree structure (default
#'   `0.5`).
#' @param min_node_size Minimum observations per child leaf (default `5L`).
#' @param max_depth Maximum tree depth (default `12L`).
#' @param mtry Optional number of candidate features per split.
#' @param alpha_imbalance Leaf balance constraint in `[0, 0.25]` (default
#'   `0.05`).
#' @param num_groups Number of BLB tree groups for variance estimation (default
#'   `50L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal_forest_dml", "so_cate")`.
#' @export
so_causal_forest_dml <- function(
  y,
  treat,
  x_het,
  w_controls = NULL,
  model_y = "ridge",
  model_t = "ridge",
  n_folds = 5L,
  n_trees = 200L,
  sample_fraction = 0.5,
  honesty = TRUE,
  honesty_fraction = 0.5,
  min_node_size = 5L,
  max_depth = 12L,
  mtry = NULL,
  alpha_imbalance = 0.05,
  num_groups = 50L,
  seed = 42L
) {
  handle <- CausalForestDmlHandle$fit(
    ensure_real_vec(y, "y"),
    ensure_real_vec(treat, "treat"),
    ensure_real_matrix(x_het, "x_het"),
    as.character(model_y)[1L],
    as.character(model_t)[1L],
    as.integer(n_folds)[1L],
    as.integer(n_trees)[1L],
    as.double(sample_fraction)[1L],
    isTRUE(honesty),
    as.double(honesty_fraction)[1L],
    as.integer(min_node_size)[1L],
    as.integer(max_depth)[1L],
    as.double(alpha_imbalance)[1L],
    as.integer(num_groups)[1L],
    as.integer(seed)[1L],
    if (is.null(w_controls)) NULL else ensure_real_matrix(w_controls, "w_controls"),
    as_opt_int(mtry, "mtry")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "causal_forest_dml"), d),
    class = c("so_causal_forest_dml", "so_cate")
  )
}

#' Doubly Robust CATE Learner (DR-Learner)
#'
#' Fits Kennedy (2023) cross-fitted Doubly Robust CATE regression with a
#' `"linear"`, `"forest"`, or nonparametric regressor final stage (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or logical).
#' @param x_het Numeric effect-modifier matrix (`n x p_x`).
#' @param w_controls Optional numeric confounder matrix (`n x p_w`).
#' @param model_y Outcome nuisance regressor (default `"ridge"`).
#' @param model_t Propensity classifier (default `"logit"`).
#' @param final_model Final CATE stage: `"linear"` (default), `"forest"`, or
#'   any regressor name (`"ridge"`, `"lasso"`, `"rf"`, `"gbdt"`, etc.).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param propensity_clip Propensity clipping floor (default `0.01`).
#' @param fit_intercept Logical; include intercept when `final_model = "linear"`?
#'   Default `TRUE`.
#' @param vcov Covariance type when `final_model = "linear"` (default `"HC3"`).
#' @param n_trees Number of trees when `final_model = "forest"` (default `100L`).
#' @param min_node_size Minimum leaf size when `final_model = "forest"`
#'   (default `5L`).
#' @param max_depth Maximum tree depth when `final_model = "forest"` (default
#'   `10L`).
#' @param level Confidence level (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_dr_learner", "so_cate")`.
#' @export
so_dr_learner <- function(
  y,
  treat,
  x_het,
  w_controls = NULL,
  model_y = "ridge",
  model_t = "logit",
  final_model = "linear",
  n_folds = 5L,
  propensity_clip = 0.01,
  fit_intercept = TRUE,
  vcov = "HC3",
  n_trees = 100L,
  min_node_size = 5L,
  max_depth = 10L,
  level = 0.95,
  seed = 42L
) {
  handle <- DrLearnerHandle$fit(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x_het, "x_het"),
    as.character(model_y)[1L],
    as.character(model_t)[1L],
    as.character(final_model)[1L],
    as.integer(n_folds)[1L],
    as.double(propensity_clip)[1L],
    isTRUE(fit_intercept),
    as.character(vcov)[1L],
    as.integer(n_trees)[1L],
    as.integer(min_node_size)[1L],
    as.integer(max_depth)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    if (is.null(w_controls)) NULL else ensure_real_matrix(w_controls, "w_controls")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "dr_learner"), d),
    class = c("so_dr_learner", "so_cate")
  )
}

#' S-Learner Meta-Learner for CATE
#'
#' Fits a single outcome model on `(X, T)` and estimates CATE as
#' `mu(x, 1) - mu(x, 0)` (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or logical).
#' @param x Numeric feature matrix (`n x p`).
#' @param model_overall Regressor name (default `"rf"`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_s_learner", "so_cate")`.
#' @export
so_s_learner <- function(y, treat, x, model_overall = "rf", seed = 42L) {
  handle <- SLearnerHandle$fit(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x, "x"),
    as.character(model_overall)[1L],
    as.integer(seed)[1L]
  )
  structure(
    list(.handle = handle, call = match.call(), kind = "s_learner", ate = handle$ate()),
    class = c("so_s_learner", "so_cate")
  )
}

#' T-Learner Meta-Learner for CATE
#'
#' Fits separate outcome regressors for control (`T = 0`) and treated (`T = 1`)
#' arms (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or logical).
#' @param x Numeric feature matrix (`n x p`).
#' @param model_0 Control-arm outcome regressor (default `"ridge"`).
#' @param model_1 Treated-arm outcome regressor (default `"ridge"`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_t_learner", "so_cate")`.
#' @export
so_t_learner <- function(y, treat, x, model_0 = "ridge", model_1 = "ridge", seed = 42L) {
  handle <- TLearnerHandle$fit(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x, "x"),
    as.character(model_0)[1L],
    as.character(model_1)[1L],
    as.integer(seed)[1L]
  )
  structure(
    list(.handle = handle, call = match.call(), kind = "t_learner", ate = handle$ate()),
    class = c("so_t_learner", "so_cate")
  )
}

#' X-Learner Meta-Learner for CATE (Kunzel et al. 2019)
#'
#' Fits imputed-effect CATE models weighted by estimated propensity scores for
#' unbalanced binary treatment designs (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Binary treatment vector (`0`/`1` or logical).
#' @param x Numeric feature matrix (`n x p`).
#' @param model_0 Control-arm outcome regressor (default `"ridge"`).
#' @param model_1 Treated-arm outcome regressor (default `"ridge"`).
#' @param cate_0 Control-imputed CATE regressor (default `"ridge"`).
#' @param cate_1 Treated-imputed CATE regressor (default `"ridge"`).
#' @param propensity_model Propensity classifier (default `"logit"`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_x_learner", "so_cate")`.
#' @export
so_x_learner <- function(
  y,
  treat,
  x,
  model_0 = "ridge",
  model_1 = "ridge",
  cate_0 = "ridge",
  cate_1 = "ridge",
  propensity_model = "logit",
  seed = 42L
) {
  handle <- XLearnerHandle$fit(
    ensure_real_vec(y, "y"),
    treat,
    ensure_real_matrix(x, "x"),
    as.character(model_0)[1L],
    as.character(model_1)[1L],
    as.character(cate_0)[1L],
    as.character(cate_1)[1L],
    as.character(propensity_model)[1L],
    as.integer(seed)[1L]
  )
  structure(
    list(.handle = handle, call = match.call(), kind = "x_learner", ate = handle$ate()),
    class = c("so_x_learner", "so_cate")
  )
}

#' R-Learner Meta-Learner for CATE (Nie & Wager 2021)
#'
#' Fits Robinson orthogonalization R-loss CATE models (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric treatment vector of length `n`.
#' @param x Numeric feature matrix (`n x p`).
#' @param model_y Outcome nuisance regressor (default `"ridge"`).
#' @param model_t Treatment nuisance regressor (default `"ridge"`).
#' @param model_tau Final CATE regressor (default `"ridge"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_r_learner", "so_cate")`.
#' @export
so_r_learner <- function(
  y,
  treat,
  x,
  model_y = "ridge",
  model_t = "ridge",
  model_tau = "ridge",
  n_folds = 5L,
  seed = 42L
) {
  handle <- RLearnerHandle$fit(
    ensure_real_vec(y, "y"),
    ensure_real_vec(treat, "treat"),
    ensure_real_matrix(x, "x"),
    as.character(model_y)[1L],
    as.character(model_t)[1L],
    as.character(model_tau)[1L],
    as.integer(n_folds)[1L],
    as.integer(seed)[1L]
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call(), kind = "r_learner"), d),
    class = c("so_r_learner", "so_cate")
  )
}

#' @export
predict.so_cate <- function(object, newdata, se.fit = FALSE, level = 0.95, ...) {
  x_mat <- ensure_real_matrix(newdata, "newdata")
  if (isTRUE(se.fit)) {
    if (inherits(object, c("so_causal_forest_dml", "so_dr_learner"))) {
      return(as.data.frame(object$.handle$effect_interval(x_mat, as.double(level)[1L])))
    }
    stop(
      sprintf("`se.fit = TRUE` is not supported for objects of class `%s`.", class(object)[1L]),
      call. = FALSE
    )
  }
  object$.handle$effect(x_mat)
}

#' @export
print.so_cate <- function(x, ...) {
  cat(sprintf("StatOxide CATE learner (%s, ATE = %.6f)\n", x$kind, x$ate))
  invisible(x)
}

#' Best Linear Predictor (BLP) Calibration & Heterogeneity Test
#'
#' Implements the Chernozhukov-Demirer-Duflo-Fernandez-Val (2018) BLP test of
#' ATE calibration (`ate_coef`) and CATE heterogeneity (`het_coef`) (`so-causal`).
#'
#' @param y_tilde Numeric cross-fitted outcome residuals of length `n`.
#' @param t_tilde Numeric cross-fitted treatment residuals of length `n`.
#' @param cate_hat Numeric predicted CATE vector of length `n`.
#' @param level Confidence level (default `0.95`).
#' @returns A named list with `ate_coef`, `ate_se`, `ate_t_stat`, `ate_p_value`,
#'   `ate_conf_int`, `het_coef`, `het_se`, `het_t_stat`, `het_p_value`,
#'   `het_conf_int`, and `nobs`.
#' @export
so_blp_test <- function(y_tilde, t_tilde, cate_hat, level = 0.95) {
  rs_causal_blp_test(
    ensure_real_vec(y_tilde, "y_tilde"),
    ensure_real_vec(t_tilde, "t_tilde"),
    ensure_real_vec(cate_hat, "cate_hat"),
    as.double(level)[1L]
  )
}

#' Group Average Treatment Effects (GATES) Quantile Heterogeneity Test
#'
#' Partitions observations into `n_groups` quantile bins by `cate_hat` and
#' tests group ATE equality and top-minus-bottom contrast (`so-causal`).
#'
#' @param dr_scores Numeric Doubly Robust pseudo-outcome vector of length `n`.
#' @param cate_hat Numeric predicted CATE vector of length `n`.
#' @param n_groups Number of quantile groups `>= 2` (default `5L`).
#' @param level Confidence level (default `0.95`).
#' @returns A named list with `group_ates`, `group_ses`, `group_conf_ints`,
#'   `group_sizes`, `top_minus_bottom`, `top_minus_bottom_se`,
#'   `top_minus_bottom_p_value`, `top_minus_bottom_conf_int`,
#'   `omnibus_wald_stat`, and `omnibus_p_value`.
#' @export
so_gates_test <- function(dr_scores, cate_hat, n_groups = 5L, level = 0.95) {
  rs_causal_gates_test(
    ensure_real_vec(dr_scores, "dr_scores"),
    ensure_real_vec(cate_hat, "cate_hat"),
    as.integer(n_groups)[1L],
    as.double(level)[1L]
  )
}

#' Uplift, Qini Coefficient & RATE / AUTOC Targeting Evaluation
#'
#' Computes cumulative uplift, Qini curve, TOC curve, Qini AUC, and Yadlowsky
#' et al. (2025) AUTOC / RATE with analytical influence-function SE (`so-causal`).
#'
#' @param dr_scores Numeric Doubly Robust pseudo-outcome vector of length `n`.
#' @param cate_hat Numeric predicted CATE prioritization scores of length `n`.
#' @param level Confidence level (default `0.95`).
#' @returns A named list with `autoc`, `autoc_se`, `autoc_z_stat`,
#'   `autoc_p_value`, `autoc_conf_int`, `qini_auc`, `uplift_auc`, `fractions`,
#'   `uplift_curve`, `qini_curve`, and `toc_curve`.
#' @export
so_uplift_qini_autoc <- function(dr_scores, cate_hat, level = 0.95) {
  rs_causal_uplift_qini_autoc(
    ensure_real_vec(dr_scores, "dr_scores"),
    ensure_real_vec(cate_hat, "cate_hat"),
    as.double(level)[1L]
  )
}

#' Globally Optimal Depth-1/2/3 Policy Tree (Athey & Wager 2021)
#'
#' Learns a globally optimal shallow decision-tree treatment policy maximizing
#' Doubly Robust welfare (`so-causal`).
#'
#' @param x Numeric covariate matrix (`n x p`).
#' @param dr_scores Numeric Doubly Robust reward vector of length `n`.
#' @param max_depth Maximum tree depth (`1L`, `2L`, or `3L`; default `2L`).
#' @param min_leaf_size Minimum observations per terminal leaf (default `5L`).
#' @param max_thresholds Optional maximum candidate split thresholds per feature.
#' @returns An S3 object of class `"so_policy_tree"`.
#' @export
so_policy_tree <- function(
  x,
  dr_scores,
  max_depth = 2L,
  min_leaf_size = 5L,
  max_thresholds = NULL
) {
  handle <- PolicyTreeHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(dr_scores, "dr_scores"),
    as.integer(max_depth)[1L],
    as.integer(min_leaf_size)[1L],
    as_opt_int(max_thresholds, "max_thresholds")
  )
  d <- handle$details()
  structure(
    c(list(.handle = handle, call = match.call()), d),
    class = "so_policy_tree"
  )
}

#' Evaluate a Fitted PolicyTree on Evaluation Data
#'
#' Computes Doubly Robust policy value, analytical SE, confidence interval,
#' treatment fraction, and gains over always-treat and never-treat baselines.
#'
#' @param tree An `"so_policy_tree"` object returned by `so_policy_tree()`.
#' @param x_eval Numeric evaluation covariate matrix (`m x p`).
#' @param dr_scores_eval Numeric evaluation DR reward vector of length `m`.
#' @param level Confidence level (default `0.95`).
#' @returns A named list with `policy_value`, `std_error`, `conf_int`,
#'   `treat_fraction`, `always_treat_value`, `never_treat_value`,
#'   `gain_over_always_treat`, `gain_over_always_treat_se`,
#'   `gain_over_always_treat_p_value`, and `gain_over_never_treat_p_value`.
#' @export
so_evaluate_policy <- function(tree, x_eval, dr_scores_eval, level = 0.95) {
  if (!inherits(tree, "so_policy_tree")) {
    stop("`tree` must be an object of class `so_policy_tree`.", call. = FALSE)
  }
  tree$.handle$evaluate(
    ensure_real_matrix(x_eval, "x_eval"),
    ensure_real_vec(dr_scores_eval, "dr_scores_eval"),
    as.double(level)[1L]
  )
}

#' @export
predict.so_policy_tree <- function(object, newdata, ...) {
  object$.handle$predict_action(ensure_real_matrix(newdata, "newdata"))
}

#' @export
print.so_policy_tree <- function(x, ...) {
  cat(sprintf(
    "StatOxide PolicyTree (depth = %d, in-sample value = %.6f, always-treat = %.6f)\n",
    x$depth,
    x$in_sample_value,
    x$always_treat_value
  ))
  invisible(x)
}

# ============================================================================
# Phase 2: DoWhy-Style Refuters, E-Value & Cinelli-Hazlett OVB Sensitivity
# ============================================================================

#' Placebo Treatment Refutation Test
#'
#' Randomly permutes treatment across deterministic parallel draws and tests
#' whether the refuted estimate collapses to zero (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric or binary treatment vector of length `n`.
#' @param x Numeric covariate matrix (`n x p`).
#' @param estimator Built-in pure-Rust causal estimator: `"ols"` (default),
#'   `"dml_plr"`, `"dml_irm"`, `"ipw"`, `"aipw"`, `"tmle"`, or `"psm"`.
#' @param n_sims Number of refutation simulations (default `50L`).
#' @param level Confidence level (`alpha = 1 - level`; default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param ml_l Outcome nuisance regressor name for DML/AIPW/TMLE (default
#'   `"ridge"`).
#' @param ml_m Treatment/propensity nuisance learner name (default `"ridge"`
#'   for continuous estimators, or `"logit"` for binary estimators).
#' @param n_folds Cross-fitting folds for ML estimators (default `5L`).
#' @returns A named list with `method`, `original_estimate`, `refuted_estimate`,
#'   `std_error`, `p_value`, `passed`, `n_sims`, and `simulated_estimates`.
#' @export
so_placebo_treatment_refuter <- function(
  y,
  treat,
  x,
  estimator = c("ols", "dml_plr", "dml_irm", "ipw", "aipw", "tmle", "psm"),
  n_sims = 50L,
  level = 0.95,
  seed = 42L,
  ml_l = "ridge",
  ml_m = NULL,
  n_folds = 5L
) {
  estimator <- match.arg(estimator)
  if (is.null(ml_m)) {
    ml_m <- if (estimator %in% c("dml_irm", "ipw", "aipw", "tmle")) "logit" else "ridge"
  }
  rs_causal_placebo_treatment_refuter(
    ensure_real_vec(y, "y"),
    ensure_real_vec(as.numeric(treat), "treat"),
    ensure_real_matrix(x, "x"),
    estimator,
    as.integer(n_sims)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    as.character(ml_l)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L]
  )
}

#' Random Common Cause Refutation Test
#'
#' Appends an independent standard normal confounder column to `x` across
#' deterministic draws and checks stability against the original estimate
#' (`so-causal`).
#'
#' @inheritParams so_placebo_treatment_refuter
#' @returns A named list with `method`, `original_estimate`, `refuted_estimate`,
#'   `std_error`, `p_value`, `passed`, `n_sims`, and `simulated_estimates`.
#' @export
so_random_common_cause_refuter <- function(
  y,
  treat,
  x,
  estimator = c("ols", "dml_plr", "dml_irm", "ipw", "aipw", "tmle", "psm"),
  n_sims = 50L,
  level = 0.95,
  seed = 42L,
  ml_l = "ridge",
  ml_m = NULL,
  n_folds = 5L
) {
  estimator <- match.arg(estimator)
  if (is.null(ml_m)) {
    ml_m <- if (estimator %in% c("dml_irm", "ipw", "aipw", "tmle")) "logit" else "ridge"
  }
  rs_causal_random_common_cause_refuter(
    ensure_real_vec(y, "y"),
    ensure_real_vec(as.numeric(treat), "treat"),
    ensure_real_matrix(x, "x"),
    estimator,
    as.integer(n_sims)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    as.character(ml_l)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L]
  )
}

#' Data Subset Refutation Test
#'
#' Subsamples `subset_fraction` of rows without replacement across
#' deterministic draws and tests stability against the original estimate
#' (`so-causal`).
#'
#' @inheritParams so_placebo_treatment_refuter
#' @param subset_fraction Fraction of rows retained per draw in `(0, 1)`
#'   (default `0.8`).
#' @returns A named list with `method`, `original_estimate`, `refuted_estimate`,
#'   `std_error`, `p_value`, `passed`, `n_sims`, and `simulated_estimates`.
#' @export
so_data_subset_refuter <- function(
  y,
  treat,
  x,
  estimator = c("ols", "dml_plr", "dml_irm", "ipw", "aipw", "tmle", "psm"),
  subset_fraction = 0.8,
  n_sims = 50L,
  level = 0.95,
  seed = 42L,
  ml_l = "ridge",
  ml_m = NULL,
  n_folds = 5L
) {
  estimator <- match.arg(estimator)
  if (is.null(ml_m)) {
    ml_m <- if (estimator %in% c("dml_irm", "ipw", "aipw", "tmle")) "logit" else "ridge"
  }
  rs_causal_data_subset_refuter(
    ensure_real_vec(y, "y"),
    ensure_real_vec(as.numeric(treat), "treat"),
    ensure_real_matrix(x, "x"),
    estimator,
    as.double(subset_fraction)[1L],
    as.integer(n_sims)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    as.character(ml_l)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L]
  )
}

#' Bootstrap Refutation Test
#'
#' Resamples observations with replacement across deterministic draws and tests
#' estimate stability (`so-causal`).
#'
#' @inheritParams so_placebo_treatment_refuter
#' @returns A named list with `method`, `original_estimate`, `refuted_estimate`,
#'   `std_error`, `p_value`, `passed`, `n_sims`, and `simulated_estimates`.
#' @export
so_bootstrap_refuter <- function(
  y,
  treat,
  x,
  estimator = c("ols", "dml_plr", "dml_irm", "ipw", "aipw", "tmle", "psm"),
  n_sims = 50L,
  level = 0.95,
  seed = 42L,
  ml_l = "ridge",
  ml_m = NULL,
  n_folds = 5L
) {
  estimator <- match.arg(estimator)
  if (is.null(ml_m)) {
    ml_m <- if (estimator %in% c("dml_irm", "ipw", "aipw", "tmle")) "logit" else "ridge"
  }
  rs_causal_bootstrap_refuter(
    ensure_real_vec(y, "y"),
    ensure_real_vec(as.numeric(treat), "treat"),
    ensure_real_matrix(x, "x"),
    estimator,
    as.integer(n_sims)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    as.character(ml_l)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L]
  )
}

#' Dummy Outcome Refutation Test
#'
#' Replaces `y` with matched Gaussian noise across deterministic draws and tests
#' null collapse (`so-causal`).
#'
#' @inheritParams so_placebo_treatment_refuter
#' @returns A named list with `method`, `original_estimate`, `refuted_estimate`,
#'   `std_error`, `p_value`, `passed`, `n_sims`, and `simulated_estimates`.
#' @export
so_dummy_outcome_refuter <- function(
  y,
  treat,
  x,
  estimator = c("ols", "dml_plr", "dml_irm", "ipw", "aipw", "tmle", "psm"),
  n_sims = 50L,
  level = 0.95,
  seed = 42L,
  ml_l = "ridge",
  ml_m = NULL,
  n_folds = 5L
) {
  estimator <- match.arg(estimator)
  if (is.null(ml_m)) {
    ml_m <- if (estimator %in% c("dml_irm", "ipw", "aipw", "tmle")) "logit" else "ridge"
  }
  rs_causal_dummy_outcome_refuter(
    ensure_real_vec(y, "y"),
    ensure_real_vec(as.numeric(treat), "treat"),
    ensure_real_matrix(x, "x"),
    estimator,
    as.integer(n_sims)[1L],
    as.double(level)[1L],
    as.integer(seed)[1L],
    as.character(ml_l)[1L],
    as.character(ml_m)[1L],
    as.integer(n_folds)[1L]
  )
}

#' VanderWeele & Ding (2017) E-Value Sensitivity Metric
#'
#' Computes minimum unmeasured confounding strength on the risk-ratio scale
#' required to explain away an observed causal association (`so-causal`).
#'
#' @param estimate Observed effect estimate on the specified `scale`.
#' @param ci_bound Optional confidence-interval bound closest to the null.
#' @param scale Effect-measure scale: `"risk_ratio"` (default), `"odds_ratio"`,
#'   `"odds_ratio_rare"`, `"hazard_ratio"`, `"hazard_ratio_rare"`, or `"smd"`.
#' @returns A named list with `e_value_point`, `e_value_ci`, `approx_rr`, and
#'   `scale`.
#' @export
so_e_value <- function(
  estimate,
  ci_bound = NULL,
  scale = c(
    "risk_ratio",
    "odds_ratio",
    "odds_ratio_rare",
    "hazard_ratio",
    "hazard_ratio_rare",
    "smd"
  )
) {
  scale <- match.arg(scale)
  rs_causal_e_value(
    as.double(estimate)[1L],
    scale,
    if (is.null(ci_bound)) NULL else as.double(ci_bound)[1L]
  )
}

#' Cinelli & Hazlett (2020) Omitted Variable Bias Sensitivity Analysis
#'
#' Computes partial R^2, robustness values `rv_q` and `rv_q_alpha`, and
#' bias-adjusted point estimate, standard error, t-statistic, and p-value
#' (`so-causal`).
#'
#' @param estimate Original OLS/regression point estimate.
#' @param se Original standard error (`> 0`).
#' @param df Residual degrees of freedom (`> 1`).
#' @param r2_dz Assumed confounder partial R^2 with treatment in `[0, 1)`
#'   (default `0.0`).
#' @param r2_yz_dx Assumed confounder partial R^2 with outcome in `[0, 1)`
#'   (default `0.0`).
#' @param q Target effect reduction fraction in `(0, 1]` (default `1.0`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @returns A named list of Cinelli-Hazlett sensitivity diagnostics.
#' @export
so_cinelli_hazlett_sensitivity <- function(
  estimate,
  se,
  df,
  r2_dz = 0.0,
  r2_yz_dx = 0.0,
  q = 1.0,
  level = 0.95
) {
  rs_causal_cinelli_hazlett_sensitivity(
    as.double(estimate)[1L],
    as.double(se)[1L],
    as.double(df)[1L],
    as.double(r2_dz)[1L],
    as.double(r2_yz_dx)[1L],
    as.double(q)[1L],
    as.double(level)[1L]
  )
}

#' Cinelli & Hazlett (2020) Observed-Covariate Confounder Benchmarking
#'
#' Calibrates hypothetical omitted confounder bounds relative to an observed
#' benchmark covariate with multipliers `k_d` and `k_y` (`so-causal`).
#'
#' @param estimate Original point estimate.
#' @param se Original standard error (`> 0`).
#' @param df Residual degrees of freedom (`> 1`).
#' @param r2_dxj Partial R^2 of benchmark covariate with treatment.
#' @param r2_yxj_d Partial R^2 of benchmark covariate with outcome given
#'   treatment.
#' @param k_d Confounder-to-benchmark multiplier on treatment (default `1.0`).
#' @param k_y Confounder-to-benchmark multiplier on outcome (default `1.0`).
#' @param q Target effect reduction fraction (default `1.0`).
#' @param level Confidence level (default `0.95`).
#' @returns A named list with `r2_dz`, `r2_yz_dx`, `k_d`, `k_y`, and nested
#'   `sensitivity` diagnostics.
#' @export
so_benchmark_confounder <- function(
  estimate,
  se,
  df,
  r2_dxj,
  r2_yxj_d,
  k_d = 1.0,
  k_y = 1.0,
  q = 1.0,
  level = 0.95
) {
  rs_causal_benchmark_confounder_from_stats(
    as.double(estimate)[1L],
    as.double(se)[1L],
    as.double(df)[1L],
    as.double(r2_dxj)[1L],
    as.double(r2_yxj_d)[1L],
    as.double(k_d)[1L],
    as.double(k_y)[1L],
    as.double(q)[1L],
    as.double(level)[1L]
  )
}
