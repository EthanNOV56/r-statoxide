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
