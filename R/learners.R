# Layer 1 API: Pure-Rust Statistical ML Learners (`so-learners`)

#' CART Decision Tree Regressor via StatOxide
#'
#' Fits an exact pure-Rust CART regression tree (`so-learners`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric target vector of length `n`.
#' @param max_depth Maximum tree depth (default `8L`).
#' @param min_samples_split Minimum samples required to split (default `2L`).
#' @param min_samples_leaf Minimum samples required per leaf (default `1L`).
#' @param max_features Optional number of candidate features per split.
#' @param weights Optional non-negative sample weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_decision_tree_reg", "so_learner")`.
#' @export
so_decision_tree_reg <- function(
  x,
  y,
  max_depth = 8L,
  min_samples_split = 2L,
  min_samples_leaf = 1L,
  max_features = NULL,
  weights = NULL,
  seed = 42L
) {
  handle <- DecisionTreeRegHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(max_depth)[1L],
    as.integer(min_samples_split)[1L],
    as.integer(min_samples_leaf)[1L],
    as.integer(seed)[1L],
    as_opt_int(max_features, "max_features"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_decision_tree_reg", "so_learner")
  )
}

#' CART Decision Tree Binary Classifier via StatOxide
#'
#' Fits an exact pure-Rust CART binary classification tree (`so-learners`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary target vector (`0`/`1` or `FALSE`/`TRUE`) of length `n`.
#' @param max_depth Maximum tree depth (default `8L`).
#' @param min_samples_split Minimum samples required to split (default `2L`).
#' @param min_samples_leaf Minimum samples required per leaf (default `1L`).
#' @param max_features Optional number of candidate features per split.
#' @param weights Optional non-negative sample weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @param criterion Splitting impurity criterion: `"gini"` (default) or
#'   `"entropy"`.
#' @returns An S3 object of class `c("so_decision_tree_clf", "so_learner")`.
#' @export
so_decision_tree_clf <- function(
  x,
  y,
  max_depth = 8L,
  min_samples_split = 2L,
  min_samples_leaf = 1L,
  max_features = NULL,
  weights = NULL,
  seed = 42L,
  criterion = c("gini", "entropy")
) {
  criterion <- match.arg(criterion)
  handle <- DecisionTreeClfHandle$fit(
    ensure_real_matrix(x, "x"),
    y,
    as.integer(max_depth)[1L],
    as.integer(min_samples_split)[1L],
    as.integer(min_samples_leaf)[1L],
    criterion,
    as.integer(seed)[1L],
    as_opt_int(max_features, "max_features"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "classification"),
    class = c("so_decision_tree_clf", "so_learner")
  )
}

#' Pure-Rust Random Forest Regressor via StatOxide
#'
#' Fits a Rayon-parallel, seed-deterministic Random Forest regressor (with
#' optional Athey-Imbens honesty) via `so-learners`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param n_trees Number of trees (default `100L`).
#' @param max_depth Maximum tree depth (default `12L`).
#' @param min_samples_leaf Minimum samples per leaf (default `1L`).
#' @param max_features Optional feature subsample count per split.
#' @param sample_fraction Subsampling fraction per tree (default `0.8`).
#' @param honesty Logical; use Athey-Imbens honest splitting? Default `FALSE`.
#' @param weights Optional non-negative sample weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_random_forest_reg", "so_learner")`.
#' @export
so_random_forest_reg <- function(
  x,
  y,
  n_trees = 100L,
  max_depth = 12L,
  min_samples_leaf = 1L,
  max_features = NULL,
  sample_fraction = 0.8,
  honesty = FALSE,
  weights = NULL,
  seed = 42L
) {
  handle <- RandomForestRegHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(n_trees)[1L],
    as.integer(max_depth)[1L],
    as.integer(min_samples_leaf)[1L],
    as.double(sample_fraction)[1L],
    isTRUE(honesty),
    as.integer(seed)[1L],
    as_opt_int(max_features, "max_features"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_random_forest_reg", "so_learner")
  )
}

#' Pure-Rust Random Forest Binary Classifier via StatOxide
#'
#' Fits a Rayon-parallel, seed-deterministic Random Forest binary classifier
#' via `so-learners`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary target vector (`0`/`1` or `FALSE`/`TRUE`) of length `n`.
#' @param n_trees Number of trees (default `100L`).
#' @param max_depth Maximum tree depth (default `12L`).
#' @param min_samples_leaf Minimum samples per leaf (default `1L`).
#' @param max_features Optional feature subsample count per split.
#' @param sample_fraction Subsampling fraction per tree (default `0.8`).
#' @param honesty Logical; use Athey-Imbens honest splitting? Default `FALSE`.
#' @param weights Optional non-negative sample weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @param criterion Splitting impurity criterion: `"gini"` (default) or
#'   `"entropy"`.
#' @returns An S3 object of class `c("so_random_forest_clf", "so_learner")`.
#' @export
so_random_forest_clf <- function(
  x,
  y,
  n_trees = 100L,
  max_depth = 12L,
  min_samples_leaf = 1L,
  max_features = NULL,
  sample_fraction = 0.8,
  honesty = FALSE,
  weights = NULL,
  seed = 42L,
  criterion = c("gini", "entropy")
) {
  criterion <- match.arg(criterion)
  handle <- RandomForestClfHandle$fit(
    ensure_real_matrix(x, "x"),
    y,
    as.integer(n_trees)[1L],
    as.integer(max_depth)[1L],
    as.integer(min_samples_leaf)[1L],
    as.double(sample_fraction)[1L],
    isTRUE(honesty),
    criterion,
    as.integer(seed)[1L],
    as_opt_int(max_features, "max_features"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "classification"),
    class = c("so_random_forest_clf", "so_learner")
  )
}

#' 256-Bin Histogram Gradient Boosted Decision Tree Regressor
#'
#' Fits a pure-Rust LightGBM-style leaf-wise Histogram GBDT regressor supporting
#' squared error (`"squared"` / `"l2"`), `"huber"`, `"quantile"`, `"poisson"`,
#' `"tweedie"`, `"gamma"`, `"l1"` (`"mae"`), `"mape"`, `"multi_quantile"`, and
#' `"normal_nll"` losses via `so-learners`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param n_estimators Number of boosting rounds (default `100L`).
#' @param learning_rate Shrinkage rate (default `0.1`).
#' @param max_depth Maximum tree depth (default `6L`).
#' @param max_leaves Maximum leaves per tree (default `31L`).
#' @param min_child_samples Minimum observations per leaf (default `20L`).
#' @param reg_lambda L2 leaf weight regularization (default `1.0`).
#' @param reg_alpha L1 leaf weight regularization (default `0.0`).
#' @param weights Optional non-negative observation weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @param loss Regression loss function: `"squared"` (default), `"l2"`,
#'   `"huber"`, `"quantile"`, `"poisson"`, `"tweedie"`, `"gamma"`, `"l1"`,
#'   `"mae"`, `"mape"`, `"multi_quantile"`, or `"normal_nll"`.
#' @param huber_delta Positive transition threshold `delta` when
#'   `loss = "huber"` (default `1.0`).
#' @param quantile_tau Target quantile `tau` in `(0, 1)` when
#'   `loss = "quantile"` (default `0.5`).
#' @param tweedie_variance_power Variance power strictly in `(1, 2)` when
#'   `loss = "tweedie"` (default `1.5`).
#' @param quantiles Optional strictly ascending numeric vector in `(0, 1)`
#'   required when `loss = "multi_quantile"`.
#' @param subsample Row subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param colsample Feature subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param allow_nan_features Logical; allow `NA`/`NaN` features with learned
#'   missing-value routing? Default `FALSE`.
#' @returns An S3 object of class `c("so_hist_gbdt_reg", "so_learner")`.
#' @export
so_hist_gbdt_reg <- function(
  x,
  y,
  n_estimators = 100L,
  learning_rate = 0.1,
  max_depth = 6L,
  max_leaves = 31L,
  min_child_samples = 20L,
  reg_lambda = 1.0,
  reg_alpha = 0.0,
  weights = NULL,
  seed = 42L,
  loss = c(
    "squared",
    "l2",
    "huber",
    "quantile",
    "poisson",
    "tweedie",
    "gamma",
    "l1",
    "mae",
    "mape",
    "multi_quantile",
    "normal_nll"
  ),
  huber_delta = 1.0,
  quantile_tau = 0.5,
  tweedie_variance_power = 1.5,
  quantiles = NULL,
  subsample = 1.0,
  colsample = 1.0,
  allow_nan_features = FALSE
) {
  loss <- match.arg(loss)
  handle <- HistGbdtRegHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(n_estimators)[1L],
    as.double(learning_rate)[1L],
    as.integer(max_depth)[1L],
    as.integer(max_leaves)[1L],
    as.integer(min_child_samples)[1L],
    as.double(reg_lambda)[1L],
    as.double(reg_alpha)[1L],
    loss,
    as.double(huber_delta)[1L],
    as.double(quantile_tau)[1L],
    as.double(tweedie_variance_power)[1L],
    as.double(subsample)[1L],
    as.double(colsample)[1L],
    isTRUE(allow_nan_features),
    as.integer(seed)[1L],
    if (is.null(quantiles)) NULL else ensure_real_vec(quantiles, "quantiles"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_hist_gbdt_reg", "so_learner")
  )
}

#' 256-Bin Histogram Gradient Boosted Decision Tree Classifier
#'
#' Fits a pure-Rust Histogram GBDT binary (`"logloss"`) or multiclass softmax
#' (`"multiclass"` / `"softmax"`) classifier via `so-learners`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary target vector (`0`/`1` or `FALSE`/`TRUE`) for `loss = "logloss"`,
#'   or 0-based integer/numeric class labels `0..(K-1)` for `loss = "multiclass"`.
#' @param n_estimators Number of boosting rounds (default `100L`).
#' @param learning_rate Shrinkage rate (default `0.1`).
#' @param max_depth Maximum tree depth (default `6L`).
#' @param max_leaves Maximum leaves per tree (default `31L`).
#' @param min_child_samples Minimum observations per leaf (default `20L`).
#' @param reg_lambda L2 leaf weight regularization (default `1.0`).
#' @param reg_alpha L1 leaf weight regularization (default `0.0`).
#' @param weights Optional non-negative observation weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @param loss Classification loss: `"logloss"` (default) or `"multiclass"`
#'   (`"softmax"`).
#' @param n_classes Optional integer number of classes (`>= 3` for multiclass).
#' @param subsample Row subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param colsample Feature subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param allow_nan_features Logical; allow `NA`/`NaN` features with learned
#'   missing-value routing? Default `FALSE`.
#' @returns An S3 object of class `c("so_hist_gbdt_clf", "so_learner")`.
#' @export
so_hist_gbdt_clf <- function(
  x,
  y,
  n_estimators = 100L,
  learning_rate = 0.1,
  max_depth = 6L,
  max_leaves = 31L,
  min_child_samples = 20L,
  reg_lambda = 1.0,
  reg_alpha = 0.0,
  weights = NULL,
  seed = 42L,
  loss = c("logloss", "multiclass", "softmax"),
  n_classes = NULL,
  subsample = 1.0,
  colsample = 1.0,
  allow_nan_features = FALSE
) {
  loss <- match.arg(loss)
  handle <- HistGbdtClfHandle$fit(
    ensure_real_matrix(x, "x"),
    y,
    as.integer(n_estimators)[1L],
    as.double(learning_rate)[1L],
    as.integer(max_depth)[1L],
    as.integer(max_leaves)[1L],
    as.integer(min_child_samples)[1L],
    as.double(reg_lambda)[1L],
    as.double(reg_alpha)[1L],
    loss,
    as.double(subsample)[1L],
    as.double(colsample)[1L],
    isTRUE(allow_nan_features),
    as.integer(seed)[1L],
    as_opt_int(n_classes, "n_classes"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "classification"),
    class = c("so_hist_gbdt_clf", "so_learner")
  )
}

#' Cox Proportional Hazards Histogram GBDT (`HistGbdtSurvival`)
#'
#' Fits a pure-Rust Cox partial-likelihood Histogram GBDT survival model
#' supporting Efron and Breslow tie handling via `so-learners`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param times Positive observed survival/censoring times vector of length `n`.
#' @param events Event indicator (`TRUE`/`FALSE` or `1`/`0`).
#' @param tie_method Partial-likelihood tie handling: `"efron"` (default) or
#'   `"breslow"`.
#' @param n_estimators Number of boosting rounds (default `100L`).
#' @param learning_rate Shrinkage rate (default `0.1`).
#' @param max_depth Maximum tree depth (default `6L`).
#' @param max_leaves Maximum leaves per tree (default `31L`).
#' @param min_child_samples Minimum observations per leaf (default `20L`).
#' @param reg_lambda L2 leaf weight regularization (default `1.0`).
#' @param reg_alpha L1 leaf weight regularization (default `0.0`).
#' @param subsample Row subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param colsample Feature subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param allow_nan_features Logical; allow `NA`/`NaN` features? Default `FALSE`.
#' @param weights Optional non-negative observation weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_hist_gbdt_survival", "so_learner")`.
#' @export
so_hist_gbdt_survival_cox <- function(
  x,
  times,
  events,
  tie_method = c("efron", "breslow"),
  n_estimators = 100L,
  learning_rate = 0.1,
  max_depth = 6L,
  max_leaves = 31L,
  min_child_samples = 20L,
  reg_lambda = 1.0,
  reg_alpha = 0.0,
  subsample = 1.0,
  colsample = 1.0,
  allow_nan_features = FALSE,
  weights = NULL,
  seed = 42L
) {
  tie_method <- match.arg(tie_method)
  handle <- HistGbdtSurvivalHandle$fit_cox(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(times, "times"),
    events,
    tie_method,
    as.integer(n_estimators)[1L],
    as.double(learning_rate)[1L],
    as.integer(max_depth)[1L],
    as.integer(max_leaves)[1L],
    as.integer(min_child_samples)[1L],
    as.double(reg_lambda)[1L],
    as.double(reg_alpha)[1L],
    as.double(subsample)[1L],
    as.double(colsample)[1L],
    isTRUE(allow_nan_features),
    as.integer(seed)[1L],
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "survival"),
    class = c("so_hist_gbdt_survival", "so_learner")
  )
}

#' Interval-Censored Accelerated Failure Time (AFT) Histogram GBDT (`HistGbdtSurvival`)
#'
#' Fits a pure-Rust interval-censored AFT Histogram GBDT survival model
#' supporting `"normal"`, `"logistic"`, and `"extreme"` error distributions via
#' `so-learners`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param lower Non-negative lower survival time bounds (`0` for left-censored).
#' @param upper Positive upper survival time bounds (`Inf` for right-censored).
#' @param dist Parametric log-time error distribution: `"normal"` (default),
#'   `"logistic"`, or `"extreme"`.
#' @param scale Fixed positive AFT scale parameter `sigma > 0` (default `1.0`).
#' @param n_estimators Number of boosting rounds (default `100L`).
#' @param learning_rate Shrinkage rate (default `0.1`).
#' @param max_depth Maximum tree depth (default `6L`).
#' @param max_leaves Maximum leaves per tree (default `31L`).
#' @param min_child_samples Minimum observations per leaf (default `20L`).
#' @param reg_lambda L2 leaf weight regularization (default `1.0`).
#' @param reg_alpha L1 leaf weight regularization (default `0.0`).
#' @param subsample Row subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param colsample Feature subsampling ratio per tree in `(0, 1]` (default `1.0`).
#' @param allow_nan_features Logical; allow `NA`/`NaN` features? Default `FALSE`.
#' @param weights Optional non-negative observation weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_hist_gbdt_survival", "so_learner")`.
#' @export
so_hist_gbdt_survival_aft <- function(
  x,
  lower,
  upper,
  dist = c("normal", "logistic", "extreme"),
  scale = 1.0,
  n_estimators = 100L,
  learning_rate = 0.1,
  max_depth = 6L,
  max_leaves = 31L,
  min_child_samples = 20L,
  reg_lambda = 1.0,
  reg_alpha = 0.0,
  subsample = 1.0,
  colsample = 1.0,
  allow_nan_features = FALSE,
  weights = NULL,
  seed = 42L
) {
  dist <- match.arg(dist)
  handle <- HistGbdtSurvivalHandle$fit_aft(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(lower, "lower"),
    ensure_real_vec(upper, "upper"),
    dist,
    as.double(scale)[1L],
    as.integer(n_estimators)[1L],
    as.double(learning_rate)[1L],
    as.integer(max_depth)[1L],
    as.integer(max_leaves)[1L],
    as.integer(min_child_samples)[1L],
    as.double(reg_lambda)[1L],
    as.double(reg_alpha)[1L],
    as.double(subsample)[1L],
    as.double(colsample)[1L],
    isTRUE(allow_nan_features),
    as.integer(seed)[1L],
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "survival"),
    class = c("so_hist_gbdt_survival", "so_learner")
  )
}

#' Harrell Concordance Index (`c_index`) for `so_hist_gbdt_survival`
#'
#' Evaluates Harrell's concordance index on `(x, times, events)` using a fitted
#' `so_hist_gbdt_survival` model.
#'
#' @param object A fitted `"so_hist_gbdt_survival"` object.
#' @param x Numeric predictor matrix (`n x p`).
#' @param times Observed survival/censoring times vector.
#' @param events Event indicator (`TRUE`/`FALSE` or `1`/`0`).
#' @param weights Optional non-negative observation weights.
#' @returns Scalar numeric concordance index in `[0, 1]`.
#' @export
so_hist_gbdt_survival_c_index <- function(object, x, times, events, weights = NULL) {
  if (!inherits(object, "so_hist_gbdt_survival")) {
    stop("`object` must be a fitted `so_hist_gbdt_survival` model.", call. = FALSE)
  }
  object$.handle$c_index(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(times, "times"),
    events,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
}

#' Exact TreeSHAP Explainer (`TreeShapExplainer`)
#'
#' Constructs an exact TreeSHAP feature attribution explainer supporting fitted
#' `so_hist_gbdt_reg`, `so_hist_gbdt_clf`, `so_hist_gbdt_survival`,
#' `so_random_forest_reg`, and `so_random_forest_clf` models.
#'
#' @param model A fitted GBDT or Random Forest learner from `statoxide`.
#' @param algorithm TreeSHAP algorithm: `"auto"` (default), `"linear"`, or
#'   `"path_dependent"`.
#' @param background Optional numeric background matrix for cover calibration
#'   (supported for `HistGbdt*` models only).
#' @returns An S3 object of class `c("so_tree_shap_explainer", "so_explainer")`.
#' @export
so_tree_shap_explainer <- function(
  model,
  algorithm = c("auto", "linear", "path_dependent"),
  background = NULL
) {
  algorithm <- match.arg(algorithm)
  bg_mat <- if (is.null(background)) NULL else ensure_real_matrix(background, "background")
  handle <- if (inherits(model, "so_hist_gbdt_reg")) {
    TreeShapExplainerHandle$from_gbdt_reg(model$.handle, algorithm, bg_mat)
  } else if (inherits(model, "so_hist_gbdt_clf")) {
    TreeShapExplainerHandle$from_gbdt_clf(model$.handle, algorithm, bg_mat)
  } else if (inherits(model, "so_hist_gbdt_survival")) {
    TreeShapExplainerHandle$from_gbdt_survival(model$.handle, algorithm, bg_mat)
  } else if (inherits(model, "so_random_forest_reg")) {
    if (!is.null(bg_mat)) {
      stop(
        "`background` cover calibration is only supported for HistGbdt* models; use `so_interventional_tree_shap_explainer()` for Random Forest background explanations.",
        call. = FALSE
      )
    }
    TreeShapExplainerHandle$from_rf_reg(model$.handle, algorithm)
  } else if (inherits(model, "so_random_forest_clf")) {
    if (!is.null(bg_mat)) {
      stop(
        "`background` cover calibration is only supported for HistGbdt* models; use `so_interventional_tree_shap_explainer()` for Random Forest background explanations.",
        call. = FALSE
      )
    }
    TreeShapExplainerHandle$from_rf_clf(model$.handle, algorithm)
  } else {
    stop(
      "`model` must be a fitted HistGbdt or RandomForest learner.",
      call. = FALSE
    )
  }
  structure(
    list(.handle = handle, call = match.call(), algorithm = algorithm),
    class = c("so_tree_shap_explainer", "so_explainer")
  )
}

#' Exact Interventional TreeSHAP Explainer (`InterventionalTreeShapExplainer`)
#'
#' Constructs an interventional TreeSHAP explainer against an empirical
#' `background` dataset for any fitted GBDT or Random Forest learner.
#'
#' @param model A fitted GBDT or Random Forest learner from `statoxide`.
#' @param background Numeric background reference matrix (`n_bg x p`).
#' @returns An S3 object of class
#'   `c("so_interventional_tree_shap_explainer", "so_explainer")`.
#' @export
so_interventional_tree_shap_explainer <- function(model, background) {
  bg_mat <- ensure_real_matrix(background, "background")
  handle <- if (inherits(model, "so_hist_gbdt_reg")) {
    InterventionalTreeShapHandle$from_gbdt_reg(model$.handle, bg_mat)
  } else if (inherits(model, "so_hist_gbdt_clf")) {
    InterventionalTreeShapHandle$from_gbdt_clf(model$.handle, bg_mat)
  } else if (inherits(model, "so_hist_gbdt_survival")) {
    InterventionalTreeShapHandle$from_gbdt_survival(model$.handle, bg_mat)
  } else if (inherits(model, "so_random_forest_reg")) {
    InterventionalTreeShapHandle$from_rf_reg(model$.handle, bg_mat)
  } else if (inherits(model, "so_random_forest_clf")) {
    InterventionalTreeShapHandle$from_rf_clf(model$.handle, bg_mat)
  } else {
    stop(
      "`model` must be a fitted HistGbdt or RandomForest learner.",
      call. = FALSE
    )
  }
  structure(
    list(.handle = handle, call = match.call()),
    class = c("so_interventional_tree_shap_explainer", "so_explainer")
  )
}

#' Compute Exact TreeSHAP Feature Attributions
#'
#' @param explainer An `"so_tree_shap_explainer"` or
#'   `"so_interventional_tree_shap_explainer"` object.
#' @param x Numeric feature matrix (`n x p`) to explain.
#' @returns A named list containing `shap_values`, `base_values`,
#'   `expected_value`, `n_rows`, `n_features`, and `num_outputs`.
#' @export
so_shap_values <- function(explainer, x) {
  if (!inherits(explainer, "so_explainer")) {
    stop("`explainer` must be an `so_explainer` object.", call. = FALSE)
  }
  explainer$.handle$shap_values(ensure_real_matrix(x, "x"))
}

#' Compute Exact TreeSHAP Pairwise Interaction Matrices
#'
#' @param explainer An `"so_tree_shap_explainer"` object.
#' @param x Numeric feature matrix (`n x p`) to explain.
#' @returns A named list containing `interactions`, `base_values`,
#'   `expected_value`, `n_rows`, `n_features`, and `num_outputs`.
#' @export
so_shap_interaction_values <- function(explainer, x) {
  if (!inherits(explainer, "so_tree_shap_explainer")) {
    stop("`explainer` must be an `so_tree_shap_explainer` object.", call. = FALSE)
  }
  explainer$.handle$shap_interaction_values(ensure_real_matrix(x, "x"))
}

#' @export
print.so_explainer <- function(x, ...) {
  info <- x$.handle$info()
  cat(sprintf(
    "StatOxide %s (p = %d, outputs = %d",
    info$kind,
    info$n_features,
    info$num_outputs
  ))
  if (!is.null(info$algorithm)) {
    cat(sprintf(", algorithm = %s", info$algorithm))
  }
  if (!is.null(info$background_rows)) {
    cat(sprintf(", background_rows = %d", info$background_rows))
  }
  cat(")\n")
  invisible(x)
}

#' GRF Honest Causal Forest via StatOxide
#'
#' Fits an Athey-Tibshirani-Wager (2019) Generalized Random Forest for
#' heterogeneous treatment effect (CATE) estimation with Robinson
#' orthogonalization and bootstrap-of-little-bags standard errors (`so-learners`).
#'
#' @param x Numeric covariate matrix (`n x p`).
#' @param y Numeric outcome vector of length `n`.
#' @param w Numeric treatment vector of length `n` (binary or continuous).
#' @param n_trees Number of trees (default `100L`).
#' @param sample_fraction Subsampling fraction per tree (default `0.5`).
#' @param honesty Logical; use honest subsample splitting? Default `TRUE`.
#' @param min_node_size Minimum observations per leaf (default `5L`).
#' @param max_depth Maximum tree depth (default `12L`).
#' @param mtry Optional number of features tried per split.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_causal_forest", "so_learner")`.
#' @export
so_causal_forest <- function(
  x,
  y,
  w,
  n_trees = 100L,
  sample_fraction = 0.5,
  honesty = TRUE,
  min_node_size = 5L,
  max_depth = 12L,
  mtry = NULL,
  seed = 42L
) {
  handle <- CausalForestHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_real_vec(w, "w"),
    as.integer(n_trees)[1L],
    as.double(sample_fraction)[1L],
    isTRUE(honesty),
    as.integer(min_node_size)[1L],
    as.integer(max_depth)[1L],
    as.integer(seed)[1L],
    as_opt_int(mtry, "mtry")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "cate"),
    class = c("so_causal_forest", "so_learner")
  )
}

#' GRF Honest Regression Forest via StatOxide
#'
#' Fits an Athey-Tibshirani-Wager (2019) Generalized Random Forest for
#' conditional mean regression with honesty and Bootstrap-of-Little-Bags
#' standard errors (`so-learners`).
#'
#' @param x Numeric covariate matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param n_trees Number of trees (default `100L`).
#' @param sample_fraction Subsampling fraction per tree (default `0.5`).
#' @param honesty Logical; use honest subsample splitting? Default `TRUE`.
#' @param min_node_size Minimum observations per leaf (default `5L`).
#' @param max_depth Maximum tree depth (default `12L`).
#' @param mtry Optional number of features tried per split.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_grf_regression_forest", "so_learner")`.
#' @export
so_grf_regression_forest <- function(
  x,
  y,
  n_trees = 100L,
  sample_fraction = 0.5,
  honesty = TRUE,
  min_node_size = 5L,
  max_depth = 12L,
  mtry = NULL,
  seed = 42L
) {
  handle <- GrfRegressionForestHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(n_trees)[1L],
    as.double(sample_fraction)[1L],
    isTRUE(honesty),
    as.integer(min_node_size)[1L],
    as.integer(max_depth)[1L],
    as.integer(seed)[1L],
    as_opt_int(mtry, "mtry")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_grf_regression_forest", "so_learner")
  )
}

#' GRF Honest Quantile Forest via StatOxide
#'
#' Fits an Athey-Tibshirani-Wager (2019) Generalized Random Forest for
#' conditional quantile estimation via multi-quantile splitting and weighted
#' empirical CDF inversion (`so-learners`).
#'
#' @param x Numeric covariate matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param split_quantiles Quantile levels in `(0, 1)` used during tree
#'   splitting (default `c(0.1, 0.5, 0.9)`).
#' @param n_trees Number of trees (default `100L`).
#' @param sample_fraction Subsampling fraction per tree (default `0.5`).
#' @param honesty Logical; use honest subsample splitting? Default `TRUE`.
#' @param min_node_size Minimum observations per leaf (default `5L`).
#' @param max_depth Maximum tree depth (default `12L`).
#' @param mtry Optional number of features tried per split.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_grf_quantile_forest", "so_learner")`.
#' @export
so_grf_quantile_forest <- function(
  x,
  y,
  split_quantiles = c(0.1, 0.5, 0.9),
  n_trees = 100L,
  sample_fraction = 0.5,
  honesty = TRUE,
  min_node_size = 5L,
  max_depth = 12L,
  mtry = NULL,
  seed = 42L
) {
  handle <- GrfQuantileForestHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.integer(n_trees)[1L],
    as.double(sample_fraction)[1L],
    isTRUE(honesty),
    as.integer(min_node_size)[1L],
    as.integer(max_depth)[1L],
    as.integer(seed)[1L],
    if (is.null(split_quantiles)) NULL else ensure_real_vec(split_quantiles, "split_quantiles"),
    as_opt_int(mtry, "mtry")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "quantile"),
    class = c("so_grf_quantile_forest", "so_learner")
  )
}

#' GRF Honest Instrumental Variable (IV) Forest via StatOxide
#'
#' Fits an Athey-Tibshirani-Wager (2019) Generalized Random Forest for
#' heterogeneous Local Average Treatment Effect (LATE) estimation with
#' cross-fitted nuisance orthogonalization and BLB standard errors
#' (`so-learners`).
#'
#' @param x Numeric covariate matrix (`n x p`).
#' @param y Numeric outcome vector of length `n`.
#' @param w Numeric endogenous treatment vector of length `n`.
#' @param z Numeric instrument vector of length `n`.
#' @param n_trees Number of trees (default `100L`).
#' @param sample_fraction Subsampling fraction per tree (default `0.5`).
#' @param honesty Logical; use honest subsample splitting? Default `TRUE`.
#' @param min_node_size Minimum observations per leaf (default `5L`).
#' @param max_depth Maximum tree depth (default `12L`).
#' @param mtry Optional number of features tried per split.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_grf_iv_forest", "so_learner")`.
#' @export
so_grf_iv_forest <- function(
  x,
  y,
  w,
  z,
  n_trees = 100L,
  sample_fraction = 0.5,
  honesty = TRUE,
  min_node_size = 5L,
  max_depth = 12L,
  mtry = NULL,
  seed = 42L
) {
  handle <- GrfIvForestHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    ensure_real_vec(w, "w"),
    ensure_real_vec(z, "z"),
    as.integer(n_trees)[1L],
    as.double(sample_fraction)[1L],
    isTRUE(honesty),
    as.integer(min_node_size)[1L],
    as.integer(max_depth)[1L],
    as.integer(seed)[1L],
    as_opt_int(mtry, "mtry")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "late"),
    class = c("so_grf_iv_forest", "so_learner")
  )
}

#' Ridge Regression Nuisance Learner (SVD / Analytic GCV & LOOCV) via StatOxide
#'
#' Fits a `so_learners::RidgeLearner` with fixed `lambda` or analytic
#' GCV / LOOCV selection and optional sample weights.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric target vector of length `n`.
#' @param lambda Optional fixed non-negative regularization strength (`NULL`
#'   selects via `criterion`).
#' @param lambdas Optional candidate regularization grid for CV.
#' @param criterion Analytic CV criterion: `"gcv"` (default) or `"loocv"`.
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param weights Optional non-negative sample weights.
#' @returns An S3 object of class `c("so_ridge_learner", "so_learner")`.
#' @export
so_ridge_learner <- function(
  x,
  y,
  lambda = NULL,
  lambdas = NULL,
  criterion = c("gcv", "loocv"),
  fit_intercept = TRUE,
  weights = NULL
) {
  criterion <- match.arg(criterion)
  handle <- RidgeLearnerHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    criterion,
    isTRUE(fit_intercept),
    if (is.null(lambda)) NULL else as.double(lambda)[1L],
    if (is.null(lambdas)) NULL else ensure_real_vec(lambdas, "lambdas"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_ridge_learner", "so_learner")
  )
}

#' ElasticNet / Lasso Nuisance Learner (Warm-Started CD & K-Fold CV)
#'
#' Fits a `so_learners::ElasticNetLearner` with fixed `lambda` or deterministic
#' K-fold cross-validation (`lambda_min` or `lambda_1se`).
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric target vector of length `n`.
#' @param alpha L1/L2 mixing ratio in `[0, 1]` (`1.0` = Lasso, `0.0` = Ridge;
#'   default `0.5`).
#' @param lambda Optional fixed non-negative regularization strength (`NULL`
#'   runs K-fold CV).
#' @param lambdas Optional candidate `lambda` grid for CV.
#' @param n_folds Number of CV folds when `lambda = NULL` (default `5L`).
#' @param use_1se Logical; choose sparser `lambda_1se` over `lambda_min`?
#'   Default `FALSE`.
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param max_iter Maximum coordinate-descent iterations (default `10000L`).
#' @param tol KKT convergence tolerance (default `1e-8`).
#' @param weights Optional non-negative sample weights.
#' @param seed Deterministic RNG seed for CV splits (default `42L`).
#' @returns An S3 object of class `c("so_elastic_net_learner", "so_learner")`.
#' @export
so_elastic_net_learner <- function(
  x,
  y,
  alpha = 0.5,
  lambda = NULL,
  lambdas = NULL,
  n_folds = 5L,
  use_1se = FALSE,
  fit_intercept = TRUE,
  max_iter = 10000L,
  tol = 1e-8,
  weights = NULL,
  seed = 42L
) {
  handle <- ElasticNetLearnerHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    as.double(alpha)[1L],
    as.integer(n_folds)[1L],
    isTRUE(use_1se),
    isTRUE(fit_intercept),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.integer(seed)[1L],
    if (is.null(lambda)) NULL else as.double(lambda)[1L],
    if (is.null(lambdas)) NULL else ensure_real_vec(lambdas, "lambdas"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_elastic_net_learner", "so_learner")
  )
}

#' Penalized Logistic Regression Nuisance Classifier via StatOxide
#'
#' Fits a `so_learners::PenalizedLogitLearner` with L1/L2 ElasticNet penalty
#' and fixed `lambda` or deterministic stratified K-fold log-loss CV.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary target vector (`0`/`1` or `FALSE`/`TRUE`) of length `n`.
#' @param alpha L1/L2 mixing ratio in `[0, 1]` (`0.0` = L2 Ridge, `1.0` = L1
#'   Lasso; default `0.0`).
#' @param lambda Optional fixed non-negative regularization strength (`NULL`
#'   selects via K-fold CV).
#' @param lambdas Optional candidate `lambda` grid for CV.
#' @param n_folds Number of CV folds when `lambda = NULL` (default `5L`).
#' @param fit_intercept Logical; fit an unpenalized intercept? Default `TRUE`.
#' @param max_iter Maximum proximal-Newton IRLS iterations (default `100L`).
#' @param tol Convergence tolerance (default `1e-7`).
#' @param weights Optional non-negative sample weights.
#' @param seed Deterministic RNG seed for CV splits (default `42L`).
#' @returns An S3 object of class `c("so_penalized_logit_learner", "so_learner")`.
#' @export
so_penalized_logit_learner <- function(
  x,
  y,
  alpha = 0.0,
  lambda = NULL,
  lambdas = NULL,
  n_folds = 5L,
  fit_intercept = TRUE,
  max_iter = 100L,
  tol = 1e-7,
  weights = NULL,
  seed = 42L
) {
  handle <- PenalizedLogitLearnerHandle$fit(
    ensure_real_matrix(x, "x"),
    y,
    as.double(alpha)[1L],
    as.integer(n_folds)[1L],
    isTRUE(fit_intercept),
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.integer(seed)[1L],
    if (is.null(lambda)) NULL else as.double(lambda)[1L],
    if (is.null(lambdas)) NULL else ensure_real_vec(lambdas, "lambdas"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "classification"),
    class = c("so_penalized_logit_learner", "so_learner")
  )
}

#' Additive Spline GAM Regression Learner via StatOxide
#'
#' Fits an additive spline Generalized Additive Model regressor using either
#' B-splines (`"bspline"`) or natural cubic splines (`"natural"`) via
#' `so_learners::SplineGamLearner`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Numeric response vector of length `n`.
#' @param basis_kind Spline basis family: `"bspline"` (default) or `"natural"`.
#' @param n_basis Basis functions / degrees of freedom per continuous feature
#'   (default `6L`).
#' @param degree B-spline polynomial degree when `basis_kind = "bspline"`
#'   (default `3L`).
#' @param lambdas Optional per-feature roughness penalties.
#' @param max_iter Maximum PIRLS iterations (default `100L`).
#' @param tol Convergence tolerance (default `1e-7`).
#' @param weights Optional non-negative sample weights.
#' @returns An S3 object of class `c("so_spline_gam_reg", "so_learner")`.
#' @export
so_spline_gam_reg <- function(
  x,
  y,
  basis_kind = c("bspline", "natural"),
  n_basis = 6L,
  degree = 3L,
  lambdas = NULL,
  max_iter = 100L,
  tol = 1e-7,
  weights = NULL
) {
  basis_kind <- match.arg(basis_kind)
  handle <- SplineGamRegHandle$fit(
    ensure_real_matrix(x, "x"),
    ensure_real_vec(y, "y"),
    basis_kind,
    as.integer(n_basis)[1L],
    as.integer(degree)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    if (is.null(lambdas)) NULL else ensure_real_vec(lambdas, "lambdas"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_spline_gam_reg", "so_learner")
  )
}

#' Additive Spline GAM Binary Classification Learner via StatOxide
#'
#' Fits an additive spline Generalized Additive Model binary classifier using
#' either B-splines (`"bspline"`) or natural cubic splines (`"natural"`) via
#' `so_learners::SplineGamLearner`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary target vector (`0`/`1` or `FALSE`/`TRUE`) of length `n`.
#' @param basis_kind Spline basis family: `"bspline"` (default) or `"natural"`.
#' @param n_basis Basis functions / degrees of freedom per continuous feature
#'   (default `6L`).
#' @param degree B-spline polynomial degree when `basis_kind = "bspline"`
#'   (default `3L`).
#' @param lambdas Optional per-feature roughness penalties.
#' @param max_iter Maximum IRLS iterations (default `100L`).
#' @param tol Convergence tolerance (default `1e-7`).
#' @param weights Optional non-negative sample weights.
#' @param seed Deterministic RNG seed (default `42L`).
#' @returns An S3 object of class `c("so_spline_gam_clf", "so_learner")`.
#' @export
so_spline_gam_clf <- function(
  x,
  y,
  basis_kind = c("bspline", "natural"),
  n_basis = 6L,
  degree = 3L,
  lambdas = NULL,
  max_iter = 100L,
  tol = 1e-7,
  weights = NULL,
  seed = 42L
) {
  basis_kind <- match.arg(basis_kind)
  handle <- SplineGamClfHandle$fit(
    ensure_real_matrix(x, "x"),
    y,
    basis_kind,
    as.integer(n_basis)[1L],
    as.integer(degree)[1L],
    as.integer(max_iter)[1L],
    as.double(tol)[1L],
    as.integer(seed)[1L],
    if (is.null(lambdas)) NULL else ensure_real_vec(lambdas, "lambdas"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "classification"),
    class = c("so_spline_gam_clf", "so_learner")
  )
}

#' Exact O(n) Weighted PAVA Isotonic Regression (`IsotonicRegression`)
#'
#' Fits an exact weighted Pool Adjacent Violators Algorithm (PAVA) isotonic
#' regression curve with piecewise-linear out-of-sample interpolation via
#' `so-learners`.
#'
#' @param x Numeric predictor vector (or 1-column matrix) of length `n`.
#' @param y Numeric response vector of length `n`.
#' @param direction Monotonicity direction: `"increasing"` (default),
#'   `"decreasing"`, or `"auto"` (selects sign via Spearman rank correlation).
#' @param y_min Optional lower clamp applied to fitted values.
#' @param y_max Optional upper clamp applied to fitted values.
#' @param out_of_bounds Handling for queries outside `[min(x), max(x)]`:
#'   `"clip"` (default), `"nan"`, or `"raise"`.
#' @param weights Optional non-negative sample weights.
#' @returns An S3 object of class `c("so_isotonic", "so_learner")`.
#' @export
so_isotonic <- function(
  x,
  y,
  direction = c("increasing", "decreasing", "auto"),
  y_min = NULL,
  y_max = NULL,
  out_of_bounds = c("clip", "nan", "raise"),
  weights = NULL
) {
  direction <- match.arg(direction)
  out_of_bounds <- match.arg(out_of_bounds)
  x_vec <- if (is.matrix(x)) {
    if (ncol(x) != 1L) {
      stop("`x` matrix must have exactly 1 column for `so_isotonic()`.", call. = FALSE)
    }
    ensure_real_vec(as.numeric(x[, 1L]), "x")
  } else {
    ensure_real_vec(x, "x")
  }
  handle <- IsotonicRegressionHandle$fit(
    x_vec,
    ensure_real_vec(y, "y"),
    direction,
    out_of_bounds,
    as_opt_real(y_min, "y_min"),
    as_opt_real(y_max, "y_max"),
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "isotonic"),
    class = c("so_isotonic", "so_learner")
  )
}

#' Non-Decreasing Isotonic Probability Calibrator (`IsotonicCalibrator`)
#'
#' Fits a monotone probability calibrator mapping uncalibrated scores to
#' calibrated probabilities in `[0, 1]` via weighted PAVA (`so-learners`).
#'
#' @param scores Numeric vector (or 1-column matrix) of raw model scores.
#' @param y Binary or `[0, 1]` target vector of length `n`.
#' @param weights Optional non-negative sample weights.
#' @returns An S3 object of class `c("so_isotonic_calibrator", "so_learner")`.
#' @export
so_isotonic_calibrator <- function(scores, y, weights = NULL) {
  s_vec <- if (is.matrix(scores)) {
    if (ncol(scores) != 1L) {
      stop("`scores` matrix must have exactly 1 column for `so_isotonic_calibrator()`.", call. = FALSE)
    }
    ensure_real_vec(as.numeric(scores[, 1L]), "scores")
  } else {
    ensure_real_vec(scores, "scores")
  }
  handle <- IsotonicCalibratorHandle$fit(
    s_vec,
    y,
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "calibration"),
    class = c("so_isotonic_calibrator", "so_learner")
  )
}

#' @export
print.so_learner <- function(x, ...) {
  info <- x$.handle$info()
  cat(sprintf(
    "StatOxide %s (n = %d, p = %d",
    info$kind,
    info$nobs,
    info$n_features
  ))
  if (!is.null(info$n_trees)) {
    cat(sprintf(", n_trees = %d", info$n_trees))
  }
  if (!is.null(info$n_classes) && info$n_classes >= 3L) {
    cat(sprintf(", n_classes = %d", info$n_classes))
  }
  if (!is.null(info$num_outputs) && info$num_outputs > 1L) {
    cat(sprintf(", outputs = %d", info$num_outputs))
  }
  if (!is.null(info$loss)) {
    cat(sprintf(", loss = %s", info$loss))
  }
  if (!is.null(info$n_knots)) {
    cat(sprintf(", n_knots = %d", info$n_knots))
  }
  if (!is.null(info$depth)) {
    cat(sprintf(", depth = %d, leaves = %d", info$depth, info$n_leaves))
  }
  if (!is.null(info$global_ate)) {
    cat(sprintf(", global_ate = %.4f", info$global_ate))
  }
  if (!is.null(info$global_late)) {
    cat(sprintf(", global_late = %.4f", info$global_late))
  }
  if (!is.null(info$lambda)) {
    cat(sprintf(", lambda = %g", info$lambda))
  }
  if (!is.null(info$basis_kind)) {
    cat(sprintf(", basis = %s", info$basis_kind))
  }
  cat(")\n")
  invisible(x)
}

#' @export
summary.so_learner <- function(object, ...) {
  info <- object$.handle$info()
  imp <- if (inherits(
    object,
    c(
      "so_causal_forest",
      "so_grf_regression_forest",
      "so_grf_quantile_forest",
      "so_grf_iv_forest"
    )
  )) {
    object$.handle$variable_importances()
  } else if (inherits(
    object,
    c(
      "so_ridge_learner",
      "so_elastic_net_learner",
      "so_penalized_logit_learner",
      "so_spline_gam_reg",
      "so_spline_gam_clf",
      "so_isotonic",
      "so_isotonic_calibrator"
    )
  )) {
    NULL
  } else {
    object$.handle$feature_importances()
  }
  out <- list(
    call = object$call,
    info = info,
    feature_importances = imp,
    text = sprintf(
      "StatOxide %s (n = %d, p = %d)",
      info$kind,
      info$nobs,
      info$n_features
    )
  )
  class(out) <- "so_summary"
  out
}

#' @export
coef.so_learner <- function(object, ...) {
  if (inherits(
    object,
    c("so_ridge_learner", "so_elastic_net_learner", "so_penalized_logit_learner")
  )) {
    return(object$.handle$coef())
  }
  stop(
    sprintf("`coef()` is not defined for learner class `%s`.", class(object)[1L]),
    call. = FALSE
  )
}

#' @export
predict.so_learner <- function(
  object,
  newdata,
  type = c("response", "prob", "class", "raw", "risk"),
  se.fit = FALSE,
  level = 0.95,
  quantiles = c(0.1, 0.5, 0.9),
  ...
) {
  if (inherits(object, "so_isotonic")) {
    x_vec <- if (is.matrix(newdata)) {
      if (ncol(newdata) != 1L) {
        stop("`newdata` matrix must have 1 column for `so_isotonic`.", call. = FALSE)
      }
      ensure_real_vec(as.numeric(newdata[, 1L]), "newdata")
    } else {
      ensure_real_vec(newdata, "newdata")
    }
    return(object$.handle$predict(x_vec))
  }
  if (inherits(object, "so_isotonic_calibrator")) {
    type <- match.arg(type)
    s_vec <- if (is.matrix(newdata)) {
      if (ncol(newdata) != 1L) {
        stop("`newdata` matrix must have 1 column for `so_isotonic_calibrator`.", call. = FALSE)
      }
      ensure_real_vec(as.numeric(newdata[, 1L]), "newdata")
    } else {
      ensure_real_vec(newdata, "newdata")
    }
    if (type == "raw") {
      return(object$.handle$calibrate_unclipped(s_vec))
    }
    probs <- object$.handle$calibrate(s_vec)
    if (type == "class") {
      return(as.integer(probs >= 0.5))
    }
    return(probs)
  }
  x_mat <- ensure_real_matrix(newdata, "newdata")
  if (inherits(object, "so_hist_gbdt_survival")) {
    type <- match.arg(type)
    if (type == "raw") {
      return(object$.handle$predict_raw(x_mat))
    }
    if (type == "risk") {
      return(object$.handle$predict_risk(x_mat))
    }
    return(object$.handle$predict(x_mat))
  }
  if (inherits(object, "so_hist_gbdt_reg")) {
    type <- match.arg(type)
    info <- object$.handle$info()
    if (!is.null(info$num_outputs) && info$num_outputs > 1L) {
      if (type == "raw") {
        return(object$.handle$predict_multi_raw(x_mat))
      }
      return(object$.handle$predict_multi(x_mat))
    }
    if (type == "raw") {
      return(object$.handle$predict_raw(x_mat))
    }
    return(object$.handle$predict(x_mat))
  }
  if (inherits(object, c("so_causal_forest", "so_grf_regression_forest", "so_grf_iv_forest"))) {
    if (isTRUE(se.fit)) {
      return(as.data.frame(object$.handle$predict_with_se(x_mat, as.double(level)[1L])))
    }
    return(object$.handle$predict(x_mat))
  }
  if (inherits(object, "so_grf_quantile_forest")) {
    return(object$.handle$predict_quantiles(x_mat, ensure_real_vec(quantiles, "quantiles")))
  }
  if (identical(object$task, "classification")) {
    type <- match.arg(type)
    if (inherits(object, "so_hist_gbdt_clf")) {
      info <- object$.handle$info()
      if (!is.null(info$n_classes) && info$n_classes >= 3L) {
        if (type == "raw") {
          return(object$.handle$predict_raw_matrix(x_mat))
        }
        if (type == "class") {
          return(object$.handle$predict_multiclass(x_mat))
        }
        return(object$.handle$predict_proba_matrix(x_mat))
      }
      if (type == "raw") {
        return(object$.handle$predict_raw(x_mat))
      }
    }
    probs <- object$.handle$predict_proba(x_mat)
    if (type == "class") {
      return(as.integer(probs >= 0.5))
    }
    return(probs)
  }
  object$.handle$predict(x_mat)
}
