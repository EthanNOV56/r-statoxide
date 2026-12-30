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

wrap_causal_graph_handle <- function(handle) {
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
      },
      directed_adjacency = function() handle$directed_adjacency(),
      endpoint_matrix = function() handle$endpoint_matrix()
    ),
    class = "so_causal_graph"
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
#'   `$find_ivs(treatment, outcome, conditioning = character(0))`,
#'   `$identify(treatment, outcome)`, `$directed_adjacency()`, and
#'   `$endpoint_matrix()`.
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
  wrap_causal_graph_handle(handle)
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

# ============================================================================
# Wave B4: Propensity Processing & DoubleML+ / EconML+ Suite
# ============================================================================

wrap_dml_ext_fit <- function(handle, call, extra_class = NULL, extra_fields = list()) {
  diag <- handle$diagnostics()
  structure(
    c(
      list(
        .handle = handle,
        call = call,
        method = diag$method,
        estimate = diag$estimate,
        se = diag$se,
        std_error = diag$std_error,
        t_stat = diag$t_stat,
        p_value = diag$p_value,
        conf_int = diag$conf_int,
        psi = diag$psi,
        jacobian = diag$jacobian,
        unit_contributions = diag$unit_contributions,
        n_obs = diag$nobs,
        n_units = diag$n_units,
        alpha = diag$alpha
      ),
      extra_fields
    ),
    class = unique(c(extra_class, "so_dml_ext", "so_causal", "so_fit"))
  )
}

ensure_real_vec_or_mat <- function(x, name) {
  if (is.matrix(x)) {
    return(ensure_real_matrix(x, name))
  }
  matrix(ensure_real_vec(x, name), ncol = 1L)
}

#' Propensity-Score Calibration, Overlap Trimming & Kish ESS Diagnostics
#'
#' Calibrates raw propensity estimates (uncalibrated, Isotonic PAVA, or Platt
#' sigmoid, in-sample or cross-fitted), applies overlap trimming (`"none"`,
#' `"fixed"`, `"quantile"`, or Crump et al. 2009), clips and optionally applies
#' Hajek IPW normalization, and computes Kish effective sample sizes (`so-causal`).
#'
#' @param e_raw Numeric vector of raw propensity scores in `[0, 1]`.
#' @param d Binary treatment vector (`0`/`1` or logical).
#' @param calibration `"none"` (default), `"isotonic"`, or `"platt"`.
#' @param calibration_cv Logical; fit calibration out-of-fold across CV folds?
#'   Default `FALSE`.
#' @param trim Overlap trimming rule: `"none"` (default), `"fixed"`,
#'   `"quantile"`, or `"crump"`.
#' @param trim_threshold Optional trimming threshold in `(0, 0.5)` for `"fixed"`
#'   or `"quantile"` trimming (default `NULL`, which uses `0.05` when required).
#' @param clip Symmetric propensity clipping margin in `(0, 0.5)` (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `FALSE`.
#' @param folds Optional list of 1-based integer index vectors specifying custom
#'   CV folds when `calibration_cv = TRUE`.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_propensity"` containing `raw`,
#'   `calibrated`, `processed`, `keep_mask`, `n_kept`, `n_trimmed`, `n_extreme`,
#'   `trim_bounds`, `ess_treated`, `ess_control`, `ess_ate`, `ess_overlap`,
#'   `platt_params`, and `summary`.
#' @export
so_process_propensity <- function(
  e_raw,
  d,
  calibration = c("none", "isotonic", "platt"),
  calibration_cv = FALSE,
  trim = c("none", "fixed", "quantile", "crump"),
  trim_threshold = NULL,
  clip = 0.01,
  normalize_ipw = FALSE,
  folds = NULL,
  seed = 42L
) {
  calibration <- match.arg(calibration)
  trim <- match.arg(trim)
  res <- rs_causal_process_propensity(
    ensure_real_vec(e_raw, "e_raw"),
    d,
    calibration,
    ensure_scalar_bool(calibration_cv, "calibration_cv"),
    trim,
    ensure_scalar_real(clip, "clip"),
    ensure_scalar_bool(normalize_ipw, "normalize_ipw"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real(trim_threshold, "trim_threshold"),
    folds
  )
  structure(res, class = "so_propensity")
}

#' @export
print.so_propensity <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' Logistic Partially Linear Regression DoubleML (DML-LPLR)
#'
#' Estimates causal log-odds treatment effects for binary outcomes via Liu, Lin
#' & Chernozhukov (2021) double cross-fitted Logistic Partially Linear
#' Regression (`so-causal`).
#'
#' @param y Binary outcome vector (`0`/`1` or logical).
#' @param d Numeric treatment vector of length `n`.
#' @param x Numeric confounder matrix (`n x p`).
#' @param ml_m_prob Binary classifier for `P(Y = 1 | D, X)` (default `"logit"`).
#' @param ml_a Regressor for `E[D | X]` (default `"ridge"`).
#' @param ml_t Regressor for `E[logit(M(D, X)) | X]` (default `"ridge"`).
#' @param ml_m Regressor for `D` on `X` (default `"ridge"`).
#' @param score Orthogonal score: `"nuisance_space"` (default) or `"instrument"`.
#' @param n_folds Outer cross-fitting folds (default `5L`).
#' @param n_folds_inner Inner cross-fitting folds (default `5L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_lplr <- function(
  y,
  d,
  x,
  ml_m_prob = "logit",
  ml_a = "ridge",
  ml_t = "ridge",
  ml_m = "ridge",
  score = c("nuisance_space", "instrument"),
  n_folds = 5L,
  n_folds_inner = 5L,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  score <- match.arg(score)
  handle <- DmlExtHandle$fit_dml_lplr(
    y,
    ensure_real_vec(d, "d"),
    ensure_real_matrix(x, "x"),
    ensure_scalar_chr(ml_m_prob, "ml_m_prob"),
    ensure_scalar_chr(ml_a, "ml_a"),
    ensure_scalar_chr(ml_t, "ml_t"),
    ensure_scalar_chr(ml_m, "ml_m"),
    score,
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_int(n_folds_inner, "n_folds_inner"),
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    clusters
  )
  wrap_dml_ext_fit(handle, match.call())
}

#' Panel Partially Linear Regression DoubleML (DML-PLPR)
#'
#' Estimates panel causal effects via Clarke & Polselli (2025) Panel Partially
#' Linear Regression with unit-clustered cross-fitting and standard errors
#' (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Numeric treatment vector or matrix (`n x p_d`).
#' @param x Numeric confounder matrix (`n x p`).
#' @param unit_ids Unit identifier vector of length `n`.
#' @param time_ids Integer-valued time period vector of length `n`.
#' @param ml_l Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Treatment nuisance regressor (default `"ridge"`).
#' @param transform Panel transformation: `"within"` (default), `"first_diff"`,
#'   `"cre_mundlak"`, or `"cre_normal"`.
#' @param score Orthogonal PLR score: `"partialling_out"` (default) or
#'   `"iv_type"`.
#' @param n_folds Unit-grouped cross-fitting folds (default `5L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_plpr <- function(
  y,
  d,
  x,
  unit_ids,
  time_ids,
  ml_l = "ridge",
  ml_m = "ridge",
  transform = c("within", "first_diff", "cre_mundlak", "cre_normal"),
  score = c("partialling_out", "iv_type"),
  n_folds = 5L,
  level = 0.95,
  seed = 42L
) {
  transform <- match.arg(transform)
  score <- match.arg(score)
  handle <- DmlExtHandle$fit_dml_plpr(
    ensure_real_vec(y, "y"),
    ensure_real_vec_or_mat(d, "d"),
    ensure_real_matrix(x, "x"),
    unit_ids,
    time_ids,
    ensure_scalar_chr(ml_l, "ml_l"),
    ensure_scalar_chr(ml_m, "ml_m"),
    transform,
    score,
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed")
  )
  wrap_dml_ext_fit(handle, match.call())
}

#' Potential Quantile DoubleML (DML-PQ)
#'
#' Estimates a potential outcome quantile `Q_tau(Y(d))` via DoubleML with
#' propensity processing and weighted Silverman Gaussian KDE Jacobian
#' (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Binary treatment vector (`0`/`1` or logical).
#' @param x Numeric confounder matrix (`n x p`).
#' @param quantile Target quantile `tau` in `(0, 1)` (default `0.5`).
#' @param treatment_level Target binary arm (`0L` or `1L`, default `1L`).
#' @param ml_g Outcome CDF classifier (default `"logit"`).
#' @param ml_m Propensity classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param clip Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `TRUE`.
#' @param calibration Propensity calibration: `"none"` (default), `"isotonic"`,
#'   or `"platt"`.
#' @param calibration_cv Logical; use out-of-fold calibration? Default `FALSE`.
#' @param trim Overlap trimming: `"none"` (default), `"fixed"`, `"quantile"`,
#'   or `"crump"`.
#' @param trim_threshold Optional trimming threshold in `(0, 0.5)`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_pq <- function(
  y,
  d,
  x,
  quantile = 0.5,
  treatment_level = 1L,
  ml_g = "logit",
  ml_m = "logit",
  n_folds = 5L,
  clip = 0.01,
  normalize_ipw = TRUE,
  calibration = c("none", "isotonic", "platt"),
  calibration_cv = FALSE,
  trim = c("none", "fixed", "quantile", "crump"),
  trim_threshold = NULL,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  calibration <- match.arg(calibration)
  trim <- match.arg(trim)
  handle <- DmlExtHandle$fit_dml_pq(
    ensure_real_vec(y, "y"),
    d,
    ensure_real_matrix(x, "x"),
    ensure_scalar_real(quantile, "quantile"),
    ensure_scalar_int(treatment_level, "treatment_level"),
    ensure_scalar_chr(ml_g, "ml_g"),
    ensure_scalar_chr(ml_m, "ml_m"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(clip, "clip"),
    ensure_scalar_bool(normalize_ipw, "normalize_ipw"),
    calibration,
    ensure_scalar_bool(calibration_cv, "calibration_cv"),
    trim,
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real(trim_threshold, "trim_threshold"),
    clusters
  )
  wrap_dml_ext_fit(handle, match.call())
}

#' Local Potential Quantile (IV) DoubleML (DML-LPQ)
#'
#' Estimates complier potential outcome quantiles under a binary instrument `z`
#' via DoubleML Local Potential Quantiles (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Binary endogenous treatment vector (`0`/`1` or logical).
#' @param z Binary instrument vector (`0`/`1` or logical).
#' @param x Numeric confounder matrix (`n x p`).
#' @param quantile Target quantile `tau` in `(0, 1)` (default `0.5`).
#' @param treatment_level Target binary arm (`0L` or `1L`, default `1L`).
#' @param ml_g Joint outcome-treatment indicator classifier (default `"logit"`).
#' @param ml_m_z Instrument propensity classifier (default `"logit"`).
#' @param ml_m_d Treatment compliance classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param clip Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `TRUE`.
#' @param calibration Propensity calibration: `"none"` (default), `"isotonic"`,
#'   or `"platt"`.
#' @param calibration_cv Logical; use out-of-fold calibration? Default `FALSE`.
#' @param trim Overlap trimming: `"none"` (default), `"fixed"`, `"quantile"`,
#'   or `"crump"`.
#' @param trim_threshold Optional trimming threshold in `(0, 0.5)`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_lpq <- function(
  y,
  d,
  z,
  x,
  quantile = 0.5,
  treatment_level = 1L,
  ml_g = "logit",
  ml_m_z = "logit",
  ml_m_d = "logit",
  n_folds = 5L,
  clip = 0.01,
  normalize_ipw = TRUE,
  calibration = c("none", "isotonic", "platt"),
  calibration_cv = FALSE,
  trim = c("none", "fixed", "quantile", "crump"),
  trim_threshold = NULL,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  calibration <- match.arg(calibration)
  trim <- match.arg(trim)
  handle <- DmlExtHandle$fit_dml_lpq(
    ensure_real_vec(y, "y"),
    d,
    z,
    ensure_real_matrix(x, "x"),
    ensure_scalar_real(quantile, "quantile"),
    ensure_scalar_int(treatment_level, "treatment_level"),
    ensure_scalar_chr(ml_g, "ml_g"),
    ensure_scalar_chr(ml_m_z, "ml_m_z"),
    ensure_scalar_chr(ml_m_d, "ml_m_d"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(clip, "clip"),
    ensure_scalar_bool(normalize_ipw, "normalize_ipw"),
    calibration,
    ensure_scalar_bool(calibration_cv, "calibration_cv"),
    trim,
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real(trim_threshold, "trim_threshold"),
    clusters
  )
  wrap_dml_ext_fit(handle, match.call())
}

#' Conditional Value-at-Risk DoubleML (DML-CVaR)
#'
#' Estimates potential outcome Conditional Value-at-Risk
#' `CVaR_tau(Y(d)) = E[Y(d) | Y(d) >= Q_tau(Y(d))]` via Rockafellar-Uryasev
#' orthogonal scoring (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Binary treatment vector (`0`/`1` or logical).
#' @param x Numeric confounder matrix (`n x p`).
#' @param quantile Target tail quantile `tau` in `(0, 1)` (default `0.5`).
#' @param treatment_level Target binary arm (`0L` or `1L`, default `1L`).
#' @param ml_g Outcome tail regressor (default `"ridge"`).
#' @param ml_m Propensity classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param clip Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `TRUE`.
#' @param calibration Propensity calibration: `"none"` (default), `"isotonic"`,
#'   or `"platt"`.
#' @param calibration_cv Logical; use out-of-fold calibration? Default `FALSE`.
#' @param trim Overlap trimming: `"none"` (default), `"fixed"`, `"quantile"`,
#'   or `"crump"`.
#' @param trim_threshold Optional trimming threshold in `(0, 0.5)`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_cvar <- function(
  y,
  d,
  x,
  quantile = 0.5,
  treatment_level = 1L,
  ml_g = "ridge",
  ml_m = "logit",
  n_folds = 5L,
  clip = 0.01,
  normalize_ipw = TRUE,
  calibration = c("none", "isotonic", "platt"),
  calibration_cv = FALSE,
  trim = c("none", "fixed", "quantile", "crump"),
  trim_threshold = NULL,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  calibration <- match.arg(calibration)
  trim <- match.arg(trim)
  handle <- DmlExtHandle$fit_dml_cvar(
    ensure_real_vec(y, "y"),
    d,
    ensure_real_matrix(x, "x"),
    ensure_scalar_real(quantile, "quantile"),
    ensure_scalar_int(treatment_level, "treatment_level"),
    ensure_scalar_chr(ml_g, "ml_g"),
    ensure_scalar_chr(ml_m, "ml_m"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(clip, "clip"),
    ensure_scalar_bool(normalize_ipw, "normalize_ipw"),
    calibration,
    ensure_scalar_bool(calibration_cv, "calibration_cv"),
    trim,
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real(trim_threshold, "trim_threshold"),
    clusters
  )
  wrap_dml_ext_fit(handle, match.call())
}

#' Quantile / Local Quantile / CVaR Treatment Effects DoubleML (DML-QTE)
#'
#' Estimates synchronized Quantile Treatment Effects across multiple quantiles
#' on shared cross-fitting folds with exact joint covariance (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Binary treatment vector (`0`/`1` or logical).
#' @param x Numeric confounder matrix (`n x p`).
#' @param quantiles Numeric vector of target quantiles in `(0, 1)` (default
#'   `c(0.25, 0.5, 0.75)`).
#' @param method Underlying estimator: `"pq"` (default), `"lpq"`, or `"cvar"`.
#' @param z Optional binary instrument vector (required when `method = "lpq"`).
#' @param ml_g Outcome nuisance learner (defaults to `"logit"` for `"pq"`/`"lpq"`,
#'   or `"ridge"` for `"cvar"`).
#' @param ml_m Propensity (or instrument propensity for `"lpq"`) classifier
#'   (default `"logit"`).
#' @param ml_m_d Treatment compliance classifier for `method = "lpq"` (default
#'   `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param clip Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `TRUE`.
#' @param calibration Propensity calibration: `"none"` (default), `"isotonic"`,
#'   or `"platt"`.
#' @param calibration_cv Logical; use out-of-fold calibration? Default `FALSE`.
#' @param trim Overlap trimming: `"none"` (default), `"fixed"`, `"quantile"`,
#'   or `"crump"`.
#' @param trim_threshold Optional trimming threshold in `(0, 0.5)`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_qte <- function(
  y,
  d,
  x,
  quantiles = c(0.25, 0.5, 0.75),
  method = c("pq", "lpq", "cvar"),
  z = NULL,
  ml_g = NULL,
  ml_m = "logit",
  ml_m_d = "logit",
  n_folds = 5L,
  clip = 0.01,
  normalize_ipw = TRUE,
  calibration = c("none", "isotonic", "platt"),
  calibration_cv = FALSE,
  trim = c("none", "fixed", "quantile", "crump"),
  trim_threshold = NULL,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  method <- match.arg(method)
  calibration <- match.arg(calibration)
  trim <- match.arg(trim)
  if (is.null(ml_g)) {
    ml_g <- if (identical(method, "cvar")) "ridge" else "logit"
  }
  handle <- DmlExtHandle$fit_dml_qte(
    ensure_real_vec(y, "y"),
    d,
    ensure_real_matrix(x, "x"),
    ensure_real_vec(quantiles, "quantiles"),
    method,
    ensure_scalar_chr(ml_g, "ml_g"),
    ensure_scalar_chr(ml_m, "ml_m"),
    ensure_scalar_chr(ml_m_d, "ml_m_d"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(clip, "clip"),
    ensure_scalar_bool(normalize_ipw, "normalize_ipw"),
    calibration,
    ensure_scalar_bool(calibration_cv, "calibration_cv"),
    trim,
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    z,
    as_opt_real(trim_threshold, "trim_threshold"),
    clusters
  )
  wrap_dml_ext_fit(handle, match.call())
}

#' Multi-Valued Discrete Average Potential Outcomes DoubleML (DML-APOS)
#'
#' Estimates joint Average Potential Outcomes across discrete treatment levels
#' on shared stratified folds with propensity processing and exact pairwise
#' causal contrasts (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param d Non-negative integer vector of discrete treatment arms.
#' @param x Numeric confounder matrix (`n x p`).
#' @param levels Optional integer vector of treatment levels to evaluate
#'   (defaults to sorted unique levels of `d`).
#' @param ml_g Outcome nuisance regressor (default `"ridge"`).
#' @param ml_m Treatment propensity classifier (default `"logit"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param clip Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `TRUE`.
#' @param calibration Propensity calibration: `"none"` (default), `"isotonic"`,
#'   or `"platt"`.
#' @param calibration_cv Logical; use out-of-fold calibration? Default `FALSE`.
#' @param trim Overlap trimming: `"none"` (default), `"fixed"`, `"quantile"`,
#'   or `"crump"`.
#' @param trim_threshold Optional trimming threshold in `(0, 0.5)`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_dml_apos", "so_dml_ext", "so_causal", "so_fit")`
#'   with `$levels` and `$causal_contrast(ref_level)`.
#' @export
so_dml_apos <- function(
  y,
  d,
  x,
  levels = NULL,
  ml_g = "ridge",
  ml_m = "logit",
  n_folds = 5L,
  clip = 0.01,
  normalize_ipw = TRUE,
  calibration = c("none", "isotonic", "platt"),
  calibration_cv = FALSE,
  trim = c("none", "fixed", "quantile", "crump"),
  trim_threshold = NULL,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  calibration <- match.arg(calibration)
  trim <- match.arg(trim)
  handle <- DmlAposHandle$fit(
    ensure_real_vec(y, "y"),
    d,
    ensure_real_matrix(x, "x"),
    ensure_scalar_chr(ml_g, "ml_g"),
    ensure_scalar_chr(ml_m, "ml_m"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(clip, "clip"),
    ensure_scalar_bool(normalize_ipw, "normalize_ipw"),
    calibration,
    ensure_scalar_bool(calibration_cv, "calibration_cv"),
    trim,
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    levels,
    as_opt_real(trim_threshold, "trim_threshold"),
    clusters
  )
  wrap_dml_ext_fit(
    handle,
    match.call(),
    extra_class = "so_dml_apos",
    extra_fields = list(
      levels = handle$levels(),
      causal_contrast = function(ref_level) {
        c_handle <- handle$causal_contrast(ensure_scalar_int(ref_level, "ref_level"))
        wrap_dml_ext_fit(c_handle, match.call())
      }
    )
  )
}

#' Causal Contrasts from a Fitted Multi-Valued DML-APOS Model
#'
#' Computes pairwise causal contrasts `theta(d_k) - theta(ref_level)` for all
#' treatment levels `d_k != ref_level` using exact paired unit contributions.
#'
#' @param object An `"so_dml_apos"` object returned by [so_dml_apos()].
#' @param ref_level Non-negative integer reference treatment level present in
#'   `object$levels`.
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_apos_contrast <- function(object, ref_level) {
  if (!inherits(object, "so_dml_apos")) {
    stop("`object` must be an object of class `so_dml_apos`.", call. = FALSE)
  }
  c_handle <- object$.handle$causal_contrast(ensure_scalar_int(ref_level, "ref_level"))
  wrap_dml_ext_fit(c_handle, match.call())
}

#' Staggered Multi-Period Difference-in-Differences DoubleML (DML-DID-Multi)
#'
#' Estimates cohort-time `ATT(g, t)` cells on a balanced panel with propensity
#' processing and supports event-study, group, and calendar-time aggregations
#' (`so-causal`).
#'
#' @param y Numeric balanced panel outcome matrix (`n_units x n_periods`).
#' @param time_periods Strictly increasing integer-valued vector of length
#'   `n_periods`.
#' @param cohorts Integer-valued vector of length `n_units` giving each unit's
#'   first treatment period (`NA` or `Inf` for never-treated units).
#' @param x Numeric pre-treatment covariate matrix (`n_units x p`).
#' @param ml_g Outcome-change nuisance regressor (default `"ridge"`).
#' @param ml_m Cohort propensity classifier (default `"logit"`).
#' @param control_group `"never_treated"` (default) or `"not_yet_treated"`.
#' @param pre_period_mode `"standard"` (default), `"universal"`, or `"all"`.
#' @param score `"observational"` (default) or `"experimental"`.
#' @param anticipation Non-negative anticipation horizon (default `0L`).
#' @param n_folds Cross-fitting folds per cell (default `5L`).
#' @param clip Propensity clipping floor (default `0.01`).
#' @param normalize_ipw Logical; apply Hajek IPW normalization? Default `TRUE`.
#' @param calibration Propensity calibration: `"none"` (default), `"isotonic"`,
#'   or `"platt"`.
#' @param calibration_cv Logical; use out-of-fold calibration? Default `FALSE`.
#' @param trim Overlap trimming: `"none"` (default), `"fixed"`, `"quantile"`,
#'   or `"crump"`.
#' @param trim_threshold Optional trimming threshold in `(0, 0.5)`.
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_dml_did_multi", "so_dml_ext", "so_causal", "so_fit")`
#'   with `$cells` (`data.frame`) and aggregation methods
#'   `$aggregate_event_study()`, `$aggregate_group()`, and
#'   `$aggregate_calendar()`.
#' @export
so_dml_did_multi <- function(
  y,
  time_periods,
  cohorts,
  x,
  ml_g = "ridge",
  ml_m = "logit",
  control_group = c("never_treated", "not_yet_treated"),
  pre_period_mode = c("standard", "universal", "all"),
  score = c("observational", "experimental"),
  anticipation = 0L,
  n_folds = 5L,
  clip = 0.01,
  normalize_ipw = TRUE,
  calibration = c("none", "isotonic", "platt"),
  calibration_cv = FALSE,
  trim = c("none", "fixed", "quantile", "crump"),
  trim_threshold = NULL,
  level = 0.95,
  seed = 42L
) {
  control_group <- match.arg(control_group)
  pre_period_mode <- match.arg(pre_period_mode)
  score <- match.arg(score)
  calibration <- match.arg(calibration)
  trim <- match.arg(trim)
  handle <- DmlDidMultiHandle$fit(
    ensure_real_matrix(y, "y"),
    time_periods,
    cohorts,
    ensure_real_matrix(x, "x"),
    ensure_scalar_chr(ml_g, "ml_g"),
    ensure_scalar_chr(ml_m, "ml_m"),
    control_group,
    pre_period_mode,
    score,
    ensure_scalar_int(anticipation, "anticipation"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(clip, "clip"),
    ensure_scalar_bool(normalize_ipw, "normalize_ipw"),
    calibration,
    ensure_scalar_bool(calibration_cv, "calibration_cv"),
    trim,
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real(trim_threshold, "trim_threshold")
  )
  cells_df <- as.data.frame(handle$cells())
  wrap_dml_ext_fit(
    handle,
    match.call(),
    extra_class = "so_dml_did_multi",
    extra_fields = list(
      cells = cells_df,
      aggregate_event_study = function() {
        wrap_dml_ext_fit(handle$aggregate_event_study(), match.call())
      },
      aggregate_group = function() {
        wrap_dml_ext_fit(handle$aggregate_group(), match.call())
      },
      aggregate_calendar = function() {
        wrap_dml_ext_fit(handle$aggregate_calendar(), match.call())
      }
    )
  )
}

#' Aggregate Staggered Multi-Period DML-DID Estimates
#'
#' Aggregates cohort-time `ATT(g, t)` cells from [so_dml_did_multi()] by
#' relative event time (`"event_study"`), treated cohort (`"group"`), or
#' calendar period (`"calendar"`).
#'
#' @param object An `"so_dml_did_multi"` object returned by [so_dml_did_multi()].
#' @param type Aggregation scheme: `"event_study"` (default), `"group"`, or
#'   `"calendar"`.
#' @returns An S3 object of class `c("so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dml_did_multi_aggregate <- function(
  object,
  type = c("event_study", "group", "calendar")
) {
  if (!inherits(object, "so_dml_did_multi")) {
    stop("`object` must be an object of class `so_dml_did_multi`.", call. = FALSE)
  }
  type <- match.arg(type)
  agg_handle <- switch(
    type,
    event_study = object$.handle$aggregate_event_study(),
    group = object$.handle$aggregate_group(),
    calendar = object$.handle$aggregate_calendar()
  )
  wrap_dml_ext_fit(agg_handle, match.call())
}

#' Orthogonal Instrumental Variable CATE Estimator (OrthoIV)
#'
#' Estimates heterogeneous treatment effects under endogeneity via direct
#' orthogonalization or optimal instrument projection (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric endogenous treatment vector or matrix (`n x d_t`).
#' @param z Numeric instrument vector or matrix (`n x d_z`, `d_z >= d_t`).
#' @param x_het Numeric effect-modifier matrix (`n x p_x`).
#' @param w_ctrl Optional numeric confounder matrix (`n x p_w`).
#' @param ml_y Outcome nuisance regressor (default `"ridge"`).
#' @param ml_t Treatment nuisance regressor (default `"ridge"`).
#' @param ml_z Instrument nuisance regressor (default `"ridge"`).
#' @param projection Logical; use optimal instrument projection? Default `FALSE`.
#' @param fit_intercept Logical; include CATE intercept? Default `TRUE`.
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @param clusters Optional cluster identifier vector.
#' @returns An S3 object of class `c("so_ortho_iv", "so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_ortho_iv <- function(
  y,
  treat,
  z,
  x_het,
  w_ctrl = NULL,
  ml_y = "ridge",
  ml_t = "ridge",
  ml_z = "ridge",
  projection = FALSE,
  fit_intercept = TRUE,
  n_folds = 5L,
  level = 0.95,
  seed = 42L,
  clusters = NULL
) {
  handle <- OrthoIvHandle$fit(
    ensure_real_vec(y, "y"),
    ensure_real_vec_or_mat(treat, "treat"),
    ensure_real_vec_or_mat(z, "z"),
    ensure_real_matrix(x_het, "x_het"),
    ensure_scalar_chr(ml_y, "ml_y"),
    ensure_scalar_chr(ml_t, "ml_t"),
    ensure_scalar_chr(ml_z, "ml_z"),
    ensure_scalar_bool(projection, "projection"),
    ensure_scalar_bool(fit_intercept, "fit_intercept"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed"),
    if (is.null(w_ctrl)) NULL else ensure_real_matrix(w_ctrl, "w_ctrl"),
    clusters
  )
  meta <- handle$meta()
  wrap_dml_ext_fit(
    handle,
    match.call(),
    extra_class = "so_ortho_iv",
    extra_fields = meta
  )
}

#' @export
predict.so_ortho_iv <- function(object, newdata, ...) {
  if (missing(newdata) || is.null(newdata)) {
    stop("`newdata` matrix is required for `predict()` on `so_ortho_iv`.", call. = FALSE)
  }
  object$.handle$effect(ensure_real_matrix(newdata, "newdata"))
}

#' Dynamic DoubleML Multi-Period Sequential Orthogonalization
#'
#' Estimates dynamic multi-period causal treatment effects across `T` periods
#' via Lewis & Syrgkanis (2021) sequential orthogonalization (`so-causal`).
#'
#' @param y_final Numeric terminal outcome vector of length `n_units`.
#' @param t_seq List of `T` numeric vectors or matrices (`n_units x d_t`), one
#'   per period.
#' @param x_seq List of `T` numeric vectors or matrices (`n_units x p_t`), one
#'   per period.
#' @param ml_y Outcome nuisance regressor (default `"ridge"`).
#' @param ml_t Treatment nuisance regressor (default `"ridge"`).
#' @param fit_intercept Logical; include intercept in initial-state features?
#'   Default `TRUE`.
#' @param n_folds Unit-grouped cross-fitting folds (default `5L`).
#' @param level Confidence level in `(0, 1)` (default `0.95`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_dynamic_dml", "so_dml_ext", "so_causal", "so_fit")`.
#' @export
so_dynamic_dml <- function(
  y_final,
  t_seq,
  x_seq,
  ml_y = "ridge",
  ml_t = "ridge",
  fit_intercept = TRUE,
  n_folds = 5L,
  level = 0.95,
  seed = 42L
) {
  if (!is.list(t_seq) || length(t_seq) == 0L) {
    stop("`t_seq` must be a non-empty list of numeric vectors or matrices.", call. = FALSE)
  }
  if (!is.list(x_seq) || length(x_seq) == 0L) {
    stop("`x_seq` must be a non-empty list of numeric vectors or matrices.", call. = FALSE)
  }
  t_list <- lapply(seq_along(t_seq), function(k) {
    ensure_real_vec_or_mat(t_seq[[k]], sprintf("t_seq[[%d]]", k))
  })
  x_list <- lapply(seq_along(x_seq), function(k) {
    ensure_real_vec_or_mat(x_seq[[k]], sprintf("x_seq[[%d]]", k))
  })
  handle <- DynamicDmlHandle$fit(
    ensure_real_vec(y_final, "y_final"),
    t_list,
    x_list,
    ensure_scalar_chr(ml_y, "ml_y"),
    ensure_scalar_chr(ml_t, "ml_t"),
    ensure_scalar_bool(fit_intercept, "fit_intercept"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_real(level, "level"),
    ensure_scalar_int(seed, "seed")
  )
  meta <- handle$meta()
  wrap_dml_ext_fit(
    handle,
    match.call(),
    extra_class = "so_dynamic_dml",
    extra_fields = meta
  )
}

#' @export
predict.so_dynamic_dml <- function(object, newdata, period = 1L, ...) {
  if (missing(newdata) || is.null(newdata)) {
    stop("`newdata` matrix is required for `predict()` on `so_dynamic_dml`.", call. = FALSE)
  }
  object$.handle$period_effect(
    ensure_scalar_int(period, "period"),
    ensure_real_matrix(newdata, "newdata")
  )
}

#' Nie & Wager (2021) R-Loss CATE Validation Scorer & Ensembler (RScorer)
#'
#' Evaluates candidate CATE prediction vectors/matrices using cross-fitted
#' R-loss (`R_m = 1 - L_m / L_base`), exact standard errors, paired model
#' difference SEs, and softmax ensemble weights (`so-causal`).
#'
#' @param y Numeric outcome vector of length `n`.
#' @param treat Numeric treatment vector or matrix (`n x d_t`).
#' @param x Numeric covariate matrix (`n x p`).
#' @param candidate_cates Named or unnamed list of candidate CATE numeric
#'   vectors or `(n x d_t)` matrices (or a single numeric vector/matrix).
#' @param names Optional character vector of candidate model names.
#' @param ml_y Outcome nuisance regressor (default `"ridge"`).
#' @param ml_t Treatment nuisance regressor (default `"ridge"`).
#' @param n_folds Cross-fitting folds (default `5L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_r_scorer"` with `$scores`, `$losses`,
#'   `$std_errors`, `$baseline_loss`, `$baseline_tau`, `$best_index` (1-based),
#'   `$best_model`, `$paired_diff_se(m1, m2)`, and `$softmax_weights(eta = 1.0)`.
#' @export
so_r_scorer <- function(
  y,
  treat,
  x,
  candidate_cates,
  names = NULL,
  ml_y = "ridge",
  ml_t = "ridge",
  n_folds = 5L,
  seed = 42L
) {
  cand_raw <- if (is.list(candidate_cates)) candidate_cates else list(candidate_cates)
  if (length(cand_raw) == 0L) {
    stop("`candidate_cates` must contain at least one candidate CATE array.", call. = FALSE)
  }
  cand_list <- lapply(seq_along(cand_raw), function(k) {
    ensure_real_vec_or_mat(cand_raw[[k]], sprintf("candidate_cates[[%d]]", k))
  })
  if (!is.null(names(cand_raw))) {
    names(cand_list) <- names(cand_raw)
  }
  handle <- RScorerHandle$score(
    ensure_real_vec(y, "y"),
    ensure_real_vec_or_mat(treat, "treat"),
    ensure_real_matrix(x, "x"),
    cand_list,
    ensure_scalar_chr(ml_y, "ml_y"),
    ensure_scalar_chr(ml_t, "ml_t"),
    ensure_scalar_int(n_folds, "n_folds"),
    ensure_scalar_int(seed, "seed"),
    as_opt_chr_vec(names, "names")
  )
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = match.call(),
        paired_diff_se = function(m1, m2) {
          handle$paired_diff_se(
            ensure_scalar_int(m1, "m1"),
            ensure_scalar_int(m2, "m2")
          )
        },
        softmax_weights = function(eta = 1.0) {
          handle$softmax_weights(ensure_scalar_real(eta, "eta"))
        }
      ),
      d
    ),
    class = "so_r_scorer"
  )
}

#' @export
print.so_r_scorer <- function(x, ...) {
  cat(x$.handle$summary_text(), "\n", sep = "")
  invisible(x)
}

# ============================================================================
# Wave C3: Causal Discovery (CI Tests, PC, FCI, GES, DirectLiNGAM, DAGMA)
# ============================================================================

wrap_discovery_result <- function(handle, call) {
  d <- handle$details()
  structure(
    c(
      list(
        .handle = handle,
        call = call,
        to_causal_graph = function() {
          wrap_causal_graph_handle(handle$to_causal_graph())
        }
      ),
      d
    ),
    class = "so_discovery"
  )
}

#' @export
print.so_discovery <- function(x, ...) {
  cat(x$.handle$summary_text(), "\n", sep = "")
  invisible(x)
}

resolve_discovery_node_names <- function(x, node_names) {
  if (!is.null(node_names)) {
    return(as_opt_chr_vec(node_names, "node_names"))
  }
  cn <- colnames(x)
  if (!is.null(cn) && !anyNA(cn) && all(nzchar(cn))) {
    return(cn)
  }
  NULL
}

coerce_endpoint_matrix <- function(obj, name) {
  if (inherits(obj, "so_discovery")) {
    return(obj$adjacency)
  }
  if (inherits(obj, "so_causal_graph")) {
    return(obj$.handle$endpoint_matrix())
  }
  if (!is.matrix(obj) || nrow(obj) != ncol(obj) || nrow(obj) == 0L) {
    stop(
      sprintf(
        "`%s` must be an `so_discovery`, `so_causal_graph`, or non-empty square adjacency matrix.",
        name
      ),
      call. = FALSE
    )
  }
  if (anyNA(obj)) {
    stop(sprintf("`%s` must not contain NA values.", name), call. = FALSE)
  }
  if (is.numeric(obj)) {
    if (any(!is.finite(obj))) {
      stop(sprintf("`%s` must contain finite entries.", name), call. = FALSE)
    }
    bin <- obj != 0
  } else if (is.logical(obj)) {
    bin <- obj
  } else {
    stop(sprintf("`%s` must be a logical or numeric square matrix.", name), call. = FALSE)
  }
  d <- nrow(bin)
  ep <- matrix(0L, nrow = d, ncol = d)
  if (d >= 2L) {
    for (i in seq_len(d - 1L)) {
      for (j in seq.int(i + 1L, d)) {
        ij <- isTRUE(bin[i, j])
        ji <- isTRUE(bin[j, i])
        if (ij && !ji) {
          ep[i, j] <- 2L
          ep[j, i] <- 1L
        } else if (!ij && ji) {
          ep[j, i] <- 2L
          ep[i, j] <- 1L
        } else if (ij && ji) {
          ep[i, j] <- 1L
          ep[j, i] <- 1L
        }
      }
    }
  }
  ep
}

#' Conditional Independence Test (`FisherZ`, `Gsq`, `Kci`, `Rcit`)
#'
#' Tests conditional independence `X_a _|_ X_b | X_cond` on data matrix `x`
#' using Fisher-z partial correlation, discrete G^2 likelihood ratio, Kernel CI
#' (Zhang et al. 2011), or Randomized CI (Strobl et al. 2019) (`so-causal`).
#'
#' @param x Numeric data matrix (`n x d`).
#' @param a 1-based column index of the first variable.
#' @param b 1-based column index of the second variable.
#' @param cond Optional integer vector of 1-based conditioning column indices.
#' @param test Test kind: `"fisher_z"` (default), `"gsq"`, `"kci"`, or `"rcit"`.
#' @param gamma Optional RBF precision `gamma` for `test = "kci"`.
#' @param num_f Number of random Fourier features for `test = "rcit"` (default
#'   `25L`).
#' @param seed Deterministic RNG seed for `test = "rcit"` (default `42L`).
#' @returns A named list with `statistic`, `p_value`, and `df`.
#' @export
so_ci_test <- function(
  x,
  a,
  b,
  cond = NULL,
  test = c("fisher_z", "gsq", "kci", "rcit"),
  gamma = NULL,
  num_f = 25L,
  seed = 42L
) {
  test <- match.arg(test)
  cond_arg <- if (is.null(cond) || length(cond) == 0L) NULL else ensure_int_vec(cond, "cond")
  rs_causal_ci_test(
    ensure_real_matrix(x, "x"),
    ensure_scalar_int(a, "a"),
    ensure_scalar_int(b, "b"),
    test,
    ensure_scalar_int(num_f, "num_f"),
    ensure_scalar_int(seed, "seed"),
    cond_arg,
    as_opt_real(gamma, "gamma")
  )
}

#' Order-Independent Stable-PC Causal Discovery (CPDAG)
#'
#' Discovers a Completed Partially Directed Acyclic Graph (CPDAG) via Stable-PC
#' skeleton discovery and Meek R1-R4 orientation rules (`so-causal`).
#'
#' @param x Numeric data matrix (`n x d`).
#' @param node_names Optional character vector of variable names (defaults to
#'   `colnames(x)` if present).
#' @param ci_test Conditional independence test: `"fisher_z"` (default),
#'   `"gsq"`, `"kci"`, or `"rcit"`.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param max_cond_set Optional maximum conditioning set size.
#' @param standardize_inputs Logical; z-score columns before discovery? Default
#'   `FALSE`.
#' @param gamma Optional RBF precision for `ci_test = "kci"`.
#' @param num_f Number of random Fourier features for `ci_test = "rcit"`
#'   (default `25L`).
#' @param seed Deterministic RNG seed for `ci_test = "rcit"` (default `42L`).
#' @returns An S3 object of class `"so_discovery"`.
#' @export
so_discover_pc <- function(
  x,
  node_names = NULL,
  ci_test = c("fisher_z", "gsq", "kci", "rcit"),
  alpha = 0.05,
  max_cond_set = NULL,
  standardize_inputs = FALSE,
  gamma = NULL,
  num_f = 25L,
  seed = 42L
) {
  ci_test <- match.arg(ci_test)
  x_mat <- ensure_real_matrix(x, "x")
  handle <- DiscoveryResultHandle$fit_pc(
    x_mat,
    ci_test,
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_bool(standardize_inputs, "standardize_inputs"),
    ensure_scalar_int(num_f, "num_f"),
    ensure_scalar_int(seed, "seed"),
    resolve_discovery_node_names(x_mat, node_names),
    as_opt_int(max_cond_set, "max_cond_set"),
    as_opt_real(gamma, "gamma")
  )
  wrap_discovery_result(handle, match.call())
}

#' Fast Causal Inference (FCI) Discovery (PAG)
#'
#' Discovers a Partial Ancestral Graph (PAG) allowing latent confounders via
#' Possible-D-Sep pruning and Zhang (2008) R0-R10 orientation rules
#' (`so-causal`).
#'
#' @inheritParams so_discover_pc
#' @param max_cond_set Optional maximum conditioning set size (default `3L`).
#' @returns An S3 object of class `"so_discovery"`.
#' @export
so_discover_fci <- function(
  x,
  node_names = NULL,
  ci_test = c("fisher_z", "gsq", "kci", "rcit"),
  alpha = 0.05,
  max_cond_set = 3L,
  standardize_inputs = FALSE,
  gamma = NULL,
  num_f = 25L,
  seed = 42L
) {
  ci_test <- match.arg(ci_test)
  x_mat <- ensure_real_matrix(x, "x")
  handle <- DiscoveryResultHandle$fit_fci(
    x_mat,
    ci_test,
    ensure_scalar_real(alpha, "alpha"),
    ensure_scalar_bool(standardize_inputs, "standardize_inputs"),
    ensure_scalar_int(num_f, "num_f"),
    ensure_scalar_int(seed, "seed"),
    resolve_discovery_node_names(x_mat, node_names),
    as_opt_int(max_cond_set, "max_cond_set"),
    as_opt_real(gamma, "gamma")
  )
  wrap_discovery_result(handle, match.call())
}

#' Greedy Equivalence Search (GES) Causal Discovery (CPDAG)
#'
#' Discovers a Markov equivalence class CPDAG via Chickering (2002) forward and
#' backward Greedy Equivalence Search with Gaussian BIC or discrete BDeu score
#' (`so-causal`).
#'
#' @param x Numeric data matrix (`n x d`).
#' @param node_names Optional character vector of variable names.
#' @param score Local decomposable score: `"bic"` (default) or `"bdeu"`.
#' @param penalty_discount BIC penalty multiplier `> 0` (default `0.5`).
#' @param ess BDeu equivalent sample size `> 0` (default `10.0`).
#' @param max_parents Optional maximum parent set size per node.
#' @param standardize_inputs Logical; z-score columns before discovery? Default
#'   `FALSE`.
#' @returns An S3 object of class `"so_discovery"`.
#' @export
so_discover_ges <- function(
  x,
  node_names = NULL,
  score = c("bic", "bdeu"),
  penalty_discount = 0.5,
  ess = 10.0,
  max_parents = NULL,
  standardize_inputs = FALSE
) {
  score <- match.arg(score)
  x_mat <- ensure_real_matrix(x, "x")
  handle <- DiscoveryResultHandle$fit_ges(
    x_mat,
    score,
    ensure_scalar_real(penalty_discount, "penalty_discount"),
    ensure_scalar_real(ess, "ess"),
    ensure_scalar_bool(standardize_inputs, "standardize_inputs"),
    resolve_discovery_node_names(x_mat, node_names),
    as_opt_int(max_parents, "max_parents")
  )
  wrap_discovery_result(handle, match.call())
}

#' DirectLiNGAM Linear Non-Gaussian Causal Discovery (DAG)
#'
#' Discovers a fully oriented weighted DAG via Shimizu et al. (2011) and
#' Hyvarinen-Smith (2013) pairwise likelihood causal ordering with BIC-selected
#' Adaptive Lasso pruning (`so-causal`).
#'
#' @param x Numeric data matrix (`n x d`).
#' @param node_names Optional character vector of variable names.
#' @param weight_threshold Edge-weight pruning threshold (default `1e-4`).
#' @param n_lambdas Number of Adaptive Lasso penalty grid points (default `25L`).
#' @param standardize_inputs Logical; standardize columns prior to final weight
#'   estimation? Default `FALSE`.
#' @returns An S3 object of class `"so_discovery"` with `$weights` and 1-based
#'   `$causal_order`.
#' @export
so_discover_direct_lingam <- function(
  x,
  node_names = NULL,
  weight_threshold = 1e-4,
  n_lambdas = 25L,
  standardize_inputs = FALSE
) {
  x_mat <- ensure_real_matrix(x, "x")
  handle <- DiscoveryResultHandle$fit_direct_lingam(
    x_mat,
    ensure_scalar_real(weight_threshold, "weight_threshold"),
    ensure_scalar_int(n_lambdas, "n_lambdas"),
    ensure_scalar_bool(standardize_inputs, "standardize_inputs"),
    resolve_discovery_node_names(x_mat, node_names)
  )
  wrap_discovery_result(handle, match.call())
}

#' DAGMA Continuous Log-Det Acyclicity Causal Discovery (DAG)
#'
#' Discovers a weighted DAG via Bello et al. (2022) DAGMA central-path log-det
#' acyclicity optimization (`so-causal`).
#'
#' @param x Numeric data matrix (`n x d`).
#' @param node_names Optional character vector of variable names.
#' @param lambda1 L1 sparsity penalty `>= 0` (default `0.02`).
#' @param w_threshold Post-optimization edge-weight threshold (default `0.3`).
#' @param s_schedule Optional numeric vector of log-det domain parameters.
#' @param mu_schedule Optional numeric vector of central-path multipliers.
#' @param max_iter_per_stage Maximum L-BFGS-B iterations per stage (default
#'   `300L`).
#' @param standardize_inputs Logical; z-score columns before discovery? Default
#'   `FALSE`.
#' @returns An S3 object of class `"so_discovery"` with `$weights`.
#' @export
so_discover_dagma <- function(
  x,
  node_names = NULL,
  lambda1 = 0.02,
  w_threshold = 0.3,
  s_schedule = NULL,
  mu_schedule = NULL,
  max_iter_per_stage = 300L,
  standardize_inputs = FALSE
) {
  x_mat <- ensure_real_matrix(x, "x")
  handle <- DiscoveryResultHandle$fit_dagma(
    x_mat,
    ensure_scalar_real(lambda1, "lambda1"),
    ensure_scalar_real(w_threshold, "w_threshold"),
    ensure_scalar_int(max_iter_per_stage, "max_iter_per_stage"),
    ensure_scalar_bool(standardize_inputs, "standardize_inputs"),
    resolve_discovery_node_names(x_mat, node_names),
    if (is.null(s_schedule)) NULL else ensure_real_vec(s_schedule, "s_schedule"),
    if (is.null(mu_schedule)) NULL else ensure_real_vec(mu_schedule, "mu_schedule")
  )
  wrap_discovery_result(handle, match.call())
}

#' Reisach et al. (2021) Varsortability Diagnostic
#'
#' Computes the varsortability score in `[0, 1]` measuring variance ordering
#' along directed causal paths (`so-causal`).
#'
#' @param x Numeric data matrix (`n x d`).
#' @param directed_adj An `"so_discovery"`, `"so_causal_graph"`, or square
#'   `(d x d)` logical/numeric directed adjacency matrix (`A[i, j] != 0` iff
#'   `i -> j`).
#' @returns Numeric scalar varsortability in `[0, 1]`.
#' @export
so_varsortability <- function(x, directed_adj) {
  adj_arg <- if (inherits(directed_adj, "so_discovery")) {
    directed_adj$directed_adjacency
  } else if (inherits(directed_adj, "so_causal_graph")) {
    directed_adj$.handle$directed_adjacency()
  } else {
    directed_adj
  }
  rs_causal_varsortability(ensure_real_matrix(x, "x"), adj_arg)
}

#' Structural Hamming Distance (SHD) Between Causal Graphs
#'
#' Counts unordered vertex pairs whose endpoint pair differs between two graphs
#' (`so-causal`).
#'
#' @param est Estimated graph (`"so_discovery"`, `"so_causal_graph"`, or square
#'   adjacency matrix).
#' @param truth Ground-truth graph (`"so_discovery"`, `"so_causal_graph"`, or
#'   square adjacency matrix).
#' @returns Non-negative integer Structural Hamming Distance.
#' @export
so_structural_hamming_distance <- function(est, truth) {
  rs_causal_structural_hamming_distance(
    coerce_endpoint_matrix(est, "est"),
    coerce_endpoint_matrix(truth, "truth")
  )
}

#' Undirected Skeleton F1 Score Between Causal Graphs
#'
#' Computes the F1 score over undirected adjacencies between `est` and `truth`
#' (`so-causal`).
#'
#' @inheritParams so_structural_hamming_distance
#' @returns Numeric scalar F1 score in `[0, 1]`.
#' @export
so_skeleton_f1 <- function(est, truth) {
  rs_causal_skeleton_f1(
    coerce_endpoint_matrix(est, "est"),
    coerce_endpoint_matrix(truth, "truth")
  )
}

#' Directed / Arrowhead Orientation F1 Score Between Causal Graphs
#'
#' Computes the F1 score over ordered arrowheads between `est` and `truth`
#' (`so-causal`).
#'
#' @inheritParams so_structural_hamming_distance
#' @returns Numeric scalar orientation F1 score in `[0, 1]`.
#' @export
so_orientation_f1 <- function(est, truth) {
  rs_causal_orientation_f1(
    coerce_endpoint_matrix(est, "est"),
    coerce_endpoint_matrix(truth, "truth")
  )
}

# ============================================================================
# Wave C3: Graphical Causal Models (`DoWhy.gcm` Parity)
# ============================================================================

extract_intervention_vectors <- function(interventions) {
  if (is.null(interventions) || length(interventions) == 0L) {
    return(list(nodes = character(0), values = numeric(0)))
  }
  nms <- names(interventions)
  if (is.null(nms) || anyNA(nms) || any(!nzchar(nms))) {
    stop(
      "`interventions` must be a named numeric vector or named list (e.g. c(X = 1.0)).",
      call. = FALSE
    )
  }
  vals <- if (is.list(interventions)) {
    vapply(interventions, function(v) ensure_scalar_real(v, "interventions"), double(1L))
  } else {
    ensure_real_vec(unname(interventions), "interventions")
  }
  list(nodes = as.character(nms), values = as.double(vals))
}

#' Graphical Structural Causal Model (`DoWhy.gcm` Parity)
#'
#' Wraps a DAG `"so_causal_graph"` with per-node structural mechanisms
#' (`"empirical_root"`, `"linear_additive"`, `"non_linear_additive"`,
#' `"conditional_discrete"`), supporting `$set_mechanism()`, `$fit()`,
#' `$sample()`, `$intervene()`, and Pearl 3-step `$counterfactual()`
#' (`so-causal`).
#'
#' @param graph An `"so_causal_graph"` object representing a DAG (no bidirected
#'   edges).
#' @returns An S3 object of class `"so_scm"`.
#' @export
so_scm <- function(graph) {
  if (!inherits(graph, "so_causal_graph")) {
    stop("`graph` must be an object of class `so_causal_graph`.", call. = FALSE)
  }
  handle <- StructuralCausalModelHandle$from_graph(graph$.handle)
  scm_obj <- NULL
  scm_obj <- structure(
    list(
      .handle = handle,
      set_mechanism = function(
        node,
        mechanism = c(
          "empirical_root",
          "linear_additive",
          "non_linear_additive",
          "conditional_discrete"
        ),
        gbdt_n_estimators = 50L,
        gbdt_max_depth = 4L,
        gbdt_learning_rate = 0.1,
        gbdt_min_samples_leaf = 10L,
        gbdt_seed = 42L
      ) {
        mechanism <- match.arg(mechanism)
        handle$set_mechanism(
          ensure_scalar_chr(node, "node"),
          mechanism,
          ensure_scalar_int(gbdt_n_estimators, "gbdt_n_estimators"),
          ensure_scalar_int(gbdt_max_depth, "gbdt_max_depth"),
          ensure_scalar_real(gbdt_learning_rate, "gbdt_learning_rate"),
          ensure_scalar_int(gbdt_min_samples_leaf, "gbdt_min_samples_leaf"),
          ensure_scalar_int(gbdt_seed, "gbdt_seed")
        )
        invisible(scm_obj)
      },
      fit = function(data, columns = NULL) {
        data_mat <- if (is.data.frame(data)) {
          m <- as.matrix(data)
          storage.mode(m) <- "double"
          m
        } else {
          ensure_real_matrix(data, "data")
        }
        cols <- if (is.null(columns)) colnames(data_mat) else as.character(columns)
        if (is.null(cols) || length(cols) != ncol(data_mat)) {
          stop("`columns` must be a character vector matching `ncol(data)`.", call. = FALSE)
        }
        handle$fit(data_mat, cols)
        invisible(scm_obj)
      },
      sample = function(n_samples, seed = 42L) {
        handle$sample(
          ensure_scalar_int(n_samples, "n_samples"),
          ensure_scalar_int(seed, "seed")
        )
      },
      intervene = function(interventions, n_samples, seed = 42L) {
        iv <- extract_intervention_vectors(interventions)
        handle$intervene(
          iv$nodes,
          iv$values,
          ensure_scalar_int(n_samples, "n_samples"),
          ensure_scalar_int(seed, "seed")
        )
      },
      counterfactual = function(observed_row, interventions, columns = NULL) {
        cols <- if (is.null(columns)) names(observed_row) else as.character(columns)
        if (is.null(cols) || length(cols) != length(observed_row)) {
          stop(
            "`columns` must be provided (or `observed_row` must be named) matching length(observed_row).",
            call. = FALSE
          )
        }
        iv <- extract_intervention_vectors(interventions)
        handle$counterfactual(
          ensure_real_vec(unname(observed_row), "observed_row"),
          cols,
          iv$nodes,
          iv$values
        )
      },
      nodes_topological = function() handle$nodes_topological(),
      is_fitted = function() handle$is_fitted(),
      summary = function() handle$summary_text()
    ),
    class = "so_scm"
  )
  scm_obj
}

#' @export
print.so_scm <- function(x, ...) {
  cat(x$.handle$summary_text(), "\n", sep = "")
  invisible(x)
}

#' @export
print.so_gcm_attribution <- function(x, ...) {
  cat(x$summary, "\n", sep = "")
  invisible(x)
}

#' Information-Theoretic Causal Anomaly Attribution (`DoWhy.gcm`)
#'
#' Attributes a single anomalous observation's target value to ancestral causal
#' mechanisms via Budhathoki et al. (2022) IT Shapley attribution (`so-causal`).
#'
#' @param scm A fitted `"so_scm"` object returned by [so_scm()].
#' @param target Target node name (character scalar).
#' @param anomalous_row Numeric vector of observed node values for the anomalous
#'   instance.
#' @param columns Optional character vector of node names aligned to
#'   `anomalous_row` (defaults to `names(anomalous_row)`).
#' @param scorer Anomaly scorer: `"median_cdf_quantile"` (default), `"z_score"`,
#'   or `"mad"`.
#' @param n_background Number of background noise draws (default `3000L`).
#' @param n_permutations Number of Shapley permutations when ancestor count
#'   exceeds 5 (default `200L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_gcm_attribution"`.
#' @export
so_attribute_anomalies <- function(
  scm,
  target,
  anomalous_row,
  columns = NULL,
  scorer = c("median_cdf_quantile", "z_score", "mad"),
  n_background = 3000L,
  n_permutations = 200L,
  seed = 42L
) {
  if (!inherits(scm, "so_scm")) {
    stop("`scm` must be an object of class `so_scm`.", call. = FALSE)
  }
  scorer <- match.arg(scorer)
  cols <- if (is.null(columns)) names(anomalous_row) else as.character(columns)
  if (is.null(cols) || length(cols) != length(anomalous_row)) {
    stop(
      "`columns` must be provided (or `anomalous_row` must be named) matching length(anomalous_row).",
      call. = FALSE
    )
  }
  res <- rs_causal_attribute_anomalies(
    scm$.handle,
    ensure_scalar_chr(target, "target"),
    ensure_real_vec(unname(anomalous_row), "anomalous_row"),
    cols,
    scorer,
    ensure_scalar_int(n_background, "n_background"),
    ensure_scalar_int(n_permutations, "n_permutations"),
    ensure_scalar_int(seed, "seed")
  )
  structure(res, class = "so_gcm_attribution")
}

#' Causal Distribution Change Attribution (`DoWhy.gcm`)
#'
#' Attributes a distributional shift in `target` between two fitted SCMs
#' sharing the same DAG to individual causal mechanism changes via Budhathoki
#' et al. (2021) mechanism-swap Shapley attribution (`so-causal`).
#'
#' @param scm_old Fitted baseline `"so_scm"` object.
#' @param scm_new Fitted shifted `"so_scm"` object sharing the same DAG.
#' @param target Target node name (character scalar).
#' @param metric Discrepancy metric: `"mean_diff"` (default), `"variance_diff"`,
#'   or `"kl_divergence"`.
#' @param n_samples Monte Carlo draws per coalition (default `2000L`).
#' @param n_permutations Shapley permutations when active mechanism count
#'   exceeds 5 (default `200L`).
#' @param fdr_alpha Optional Benjamini-Hochberg FDR threshold in `(0, 1)` to
#'   screen unchanged mechanisms.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_gcm_attribution"`.
#' @export
so_distribution_change_attribution <- function(
  scm_old,
  scm_new,
  target,
  metric = c("mean_diff", "variance_diff", "kl_divergence"),
  n_samples = 2000L,
  n_permutations = 200L,
  fdr_alpha = NULL,
  seed = 42L
) {
  if (!inherits(scm_old, "so_scm")) {
    stop("`scm_old` must be an object of class `so_scm`.", call. = FALSE)
  }
  if (!inherits(scm_new, "so_scm")) {
    stop("`scm_new` must be an object of class `so_scm`.", call. = FALSE)
  }
  metric <- match.arg(metric)
  res <- rs_causal_distribution_change_attribution(
    scm_old$.handle,
    scm_new$.handle,
    ensure_scalar_chr(target, "target"),
    metric,
    ensure_scalar_int(n_samples, "n_samples"),
    ensure_scalar_int(n_permutations, "n_permutations"),
    ensure_scalar_int(seed, "seed"),
    as_opt_real(fdr_alpha, "fdr_alpha")
  )
  structure(res, class = "so_gcm_attribution")
}

#' Intrinsic Causal Influence Decomposition (`DoWhy.gcm`)
#'
#' Decomposes target variance or discrete Shannon entropy across upstream
#' exogenous noises via Janzing et al. (2020) Shapley intrinsic causal
#' influence (`so-causal`).
#'
#' @param scm A fitted `"so_scm"` object returned by [so_scm()].
#' @param target Target node name (character scalar).
#' @param metric Uncertainty metric: `"variance"` (default) or `"entropy"`.
#' @param n_base Number of outer baseline noise draws (default `200L`).
#' @param n_rand Number of inner randomization draws (default `100L`).
#' @param n_permutations Shapley permutations when ancestor count exceeds 5
#'   (default `200L`).
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `"so_gcm_attribution"`.
#' @export
so_intrinsic_causal_influence <- function(
  scm,
  target,
  metric = c("variance", "entropy"),
  n_base = 200L,
  n_rand = 100L,
  n_permutations = 200L,
  seed = 42L
) {
  if (!inherits(scm, "so_scm")) {
    stop("`scm` must be an object of class `so_scm`.", call. = FALSE)
  }
  metric <- match.arg(metric)
  res <- rs_causal_intrinsic_causal_influence(
    scm$.handle,
    ensure_scalar_chr(target, "target"),
    metric,
    ensure_scalar_int(n_base, "n_base"),
    ensure_scalar_int(n_rand, "n_rand"),
    ensure_scalar_int(n_permutations, "n_permutations"),
    ensure_scalar_int(seed, "seed")
  )
  structure(res, class = "so_gcm_attribution")
}
