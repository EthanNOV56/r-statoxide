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
#' squared error, Huber, and quantile (pinball) losses via `so-learners`.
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
#' @param loss Regression loss function: `"squared"` (default), `"huber"`, or
#'   `"quantile"`.
#' @param huber_delta Positive transition threshold `delta` when
#'   `loss = "huber"` (default `1.0`).
#' @param quantile_tau Target quantile `tau` in `(0, 1)` when
#'   `loss = "quantile"` (default `0.5`).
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
  loss = c("squared", "huber", "quantile"),
  huber_delta = 1.0,
  quantile_tau = 0.5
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
    as.integer(seed)[1L],
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "regression"),
    class = c("so_hist_gbdt_reg", "so_learner")
  )
}

#' 256-Bin Histogram Gradient Boosted Decision Tree Classifier
#'
#' Fits a pure-Rust Histogram GBDT binary classifier (log-loss) via
#' `so-learners`.
#'
#' @param x Numeric predictor matrix (`n x p`).
#' @param y Binary target vector (`0`/`1` or `FALSE`/`TRUE`) of length `n`.
#' @param n_estimators Number of boosting rounds (default `100L`).
#' @param learning_rate Shrinkage rate (default `0.1`).
#' @param max_depth Maximum tree depth (default `6L`).
#' @param max_leaves Maximum leaves per tree (default `31L`).
#' @param min_child_samples Minimum observations per leaf (default `20L`).
#' @param reg_lambda L2 leaf weight regularization (default `1.0`).
#' @param reg_alpha L1 leaf weight regularization (default `0.0`).
#' @param weights Optional non-negative observation weights.
#' @param seed Deterministic RNG seed (default `42L`).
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
  seed = 42L
) {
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
    as.integer(seed)[1L],
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  )
  structure(
    list(.handle = handle, call = match.call(), task = "classification"),
    class = c("so_hist_gbdt_clf", "so_learner")
  )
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
      "so_spline_gam_clf"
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
  type = c("response", "prob", "class", "raw"),
  se.fit = FALSE,
  level = 0.95,
  quantiles = c(0.1, 0.5, 0.9),
  ...
) {
  x_mat <- ensure_real_matrix(newdata, "newdata")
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
    if (type == "raw" && inherits(object, "so_hist_gbdt_clf")) {
      return(object$.handle$predict_raw(x_mat))
    }
    probs <- object$.handle$predict_proba(x_mat)
    if (type == "class") {
      return(as.integer(probs >= 0.5))
    }
    return(probs)
  }
  object$.handle$predict(x_mat)
}
