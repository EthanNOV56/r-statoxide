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
  seed = 42L
) {
  handle <- DecisionTreeClfHandle$fit(
    ensure_real_matrix(x, "x"),
    y,
    as.integer(max_depth)[1L],
    as.integer(min_samples_split)[1L],
    as.integer(min_samples_leaf)[1L],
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
  seed = 42L
) {
  handle <- RandomForestClfHandle$fit(
    ensure_real_matrix(x, "x"),
    y,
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
    list(.handle = handle, call = match.call(), task = "classification"),
    class = c("so_random_forest_clf", "so_learner")
  )
}

#' 256-Bin Histogram Gradient Boosted Decision Tree Regressor
#'
#' Fits a pure-Rust LightGBM-style leaf-wise Histogram GBDT regressor via
#' `so-learners`.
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
  seed = 42L
) {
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
  cat(")\n")
  invisible(x)
}

#' @export
summary.so_learner <- function(object, ...) {
  info <- object$.handle$info()
  imp <- if (inherits(object, "so_causal_forest")) {
    object$.handle$variable_importances()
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
predict.so_learner <- function(
  object,
  newdata,
  type = c("response", "prob", "class", "raw"),
  se.fit = FALSE,
  level = 0.95,
  ...
) {
  x_mat <- ensure_real_matrix(newdata, "newdata")
  if (inherits(object, "so_causal_forest")) {
    if (isTRUE(se.fit)) {
      return(as.data.frame(object$.handle$predict_with_se(x_mat, as.double(level)[1L])))
    }
    return(object$.handle$predict(x_mat))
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
