//! Pure-Rust statistical ML learners (`so-learners`) via `savvy` `ExternalPtr` handles.
//!
//! Exposes CART Decision Trees, Honest/Breiman Random Forests, 256-bin Histogram GBDT,
//! Generalized Random Forests (Regression, Quantile, Causal, IV), and penalized linear,
//! logistic, and spline-GAM nuisance learners.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims for hyperparameter configurations"
)]

use savvy::{
    savvy, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp,
};
use so_learners::{
    DecisionTreeClassifier, DecisionTreeRegressor, ElasticNetLearner, FittedElasticNet,
    FittedPenalizedLogit, FittedRidge, FittedSplineGamClassifier, FittedSplineGamRegressor,
    ForestConfig, GbdtConfig, GbdtLoss, GrfCausalForest, GrfConfig, GrfIvForest, GrfPrediction,
    GrfQuantileForest, GrfRegressionForest, HistGbdtClassifier, HistGbdtRegressor,
    PenalizedLogitLearner, RandomForestClassifier, RandomForestRegressor, RidgeLearner,
    SplineBasisKind, SplineGamLearner, TreeConfig, TreeCriterion,
};
use so_reg::RidgeCvCriterion;

use crate::convert::{
    level_to_alpha, mat_to_r_matrix, opt_real_vec, scalar_bool, so_err, usize_to_i32,
};
use crate::na_bridge::{
    real_matrix_as_mat_ref, validate_binary_f64_sexp, validate_finite_real_slice,
    validate_positive_usize, validate_scalar_f64, validate_seed,
};

fn parse_opt_positive_usize(v: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match v {
        None => Ok(None),
        Some(n) => Ok(Some(validate_positive_usize(n, name)?)),
    }
}

fn parse_opt_scalar_f64(v: Option<f64>, name: &str) -> savvy::Result<Option<f64>> {
    match v {
        None => Ok(None),
        Some(x) => Ok(Some(validate_scalar_f64(x, name)?)),
    }
}

fn parse_cls_tree_criterion(name: &str) -> savvy::Result<TreeCriterion> {
    match name.to_ascii_lowercase().as_str() {
        "gini" => Ok(TreeCriterion::Gini),
        "entropy" | "log_loss" | "logloss" => Ok(TreeCriterion::Entropy),
        other => Err(savvy::Error::new(format!(
            "invalid classification tree criterion `{other}` (expected 'gini' or 'entropy')"
        ))),
    }
}

fn parse_gbdt_reg_loss(name: &str, huber_delta: f64, quantile_tau: f64) -> savvy::Result<GbdtLoss> {
    match name.to_ascii_lowercase().as_str() {
        "squared" | "l2" | "mse" | "ls" => Ok(GbdtLoss::Squared),
        "huber" => Ok(GbdtLoss::Huber {
            delta: validate_scalar_f64(huber_delta, "huber_delta")?,
        }),
        "quantile" | "pinball" | "l1" => Ok(GbdtLoss::Quantile {
            tau: validate_scalar_f64(quantile_tau, "quantile_tau")?,
        }),
        other => Err(savvy::Error::new(format!(
            "invalid HistGbdtRegressor loss `{other}` (expected 'squared', 'huber', or 'quantile')"
        ))),
    }
}

fn parse_ridge_cv_criterion(name: &str) -> savvy::Result<RidgeCvCriterion> {
    match name.to_ascii_lowercase().as_str() {
        "gcv" => Ok(RidgeCvCriterion::Gcv),
        "loocv" | "loo" => Ok(RidgeCvCriterion::Loocv),
        other => Err(savvy::Error::new(format!(
            "invalid Ridge CV criterion `{other}` (expected 'gcv' or 'loocv')"
        ))),
    }
}

fn parse_spline_basis_kind(name: &str) -> savvy::Result<SplineBasisKind> {
    match name.to_ascii_lowercase().as_str() {
        "bspline" | "b_spline" | "b-spline" | "bs" => Ok(SplineBasisKind::BSpline),
        "natural" | "natural_spline" | "natural-spline" | "ns" => {
            Ok(SplineBasisKind::NaturalSpline)
        }
        other => Err(savvy::Error::new(format!(
            "invalid spline basis_kind `{other}` (expected 'bspline' or 'natural')"
        ))),
    }
}

fn spline_basis_label(kind: SplineBasisKind) -> &'static str {
    match kind {
        SplineBasisKind::BSpline => "bspline",
        SplineBasisKind::NaturalSpline => "natural",
    }
}

fn grf_prediction_to_r(pred: GrfPrediction) -> savvy::Result<Sexp> {
    let lower: Vec<f64> = pred.conf_int.iter().map(|ci| ci.lower).collect();
    let upper: Vec<f64> = pred.conf_int.iter().map(|ci| ci.upper).collect();
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "estimate",
        OwnedRealSexp::try_from_slice(&pred.estimates)?,
    )?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_slice(&pred.std_errors)?,
    )?;
    out.set_name_and_value(2, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
    out.set_name_and_value(3, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
    Ok(out.into())
}

#[savvy]
struct DecisionTreeRegHandle {
    model: DecisionTreeRegressor,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl DecisionTreeRegHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        max_depth: i32,
        min_samples_split: i32,
        min_samples_leaf: i32,
        seed: i32,
        max_features: Option<i32>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = TreeConfig {
            criterion: TreeCriterion::Mse,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            min_samples_split: validate_positive_usize(min_samples_split, "min_samples_split")?,
            min_samples_leaf: validate_positive_usize(min_samples_leaf, "min_samples_leaf")?,
            max_features: parse_opt_positive_usize(max_features, "max_features")?,
            ..TreeConfig::default()
        };
        let model =
            DecisionTreeRegressor::fit(x_ref, y_s, w.as_deref(), &cfg, validate_seed(seed)?)
                .map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("decision_tree_reg")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "depth",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.depth()))?,
        )?;
        out.set_name_and_value(
            4,
            "n_leaves",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_leaves()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct DecisionTreeClfHandle {
    model: DecisionTreeClassifier,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl DecisionTreeClfHandle {
    fn fit(
        x: RealSexp,
        y: Sexp,
        max_depth: i32,
        min_samples_split: i32,
        min_samples_leaf: i32,
        criterion: &str,
        seed: i32,
        max_features: Option<i32>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_v = validate_binary_f64_sexp(y, "y")?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = TreeConfig {
            criterion: parse_cls_tree_criterion(criterion)?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            min_samples_split: validate_positive_usize(min_samples_split, "min_samples_split")?,
            min_samples_leaf: validate_positive_usize(min_samples_leaf, "min_samples_leaf")?,
            max_features: parse_opt_positive_usize(max_features, "max_features")?,
            ..TreeConfig::default()
        };
        let model =
            DecisionTreeClassifier::fit(x_ref, &y_v, w.as_deref(), &cfg, validate_seed(seed)?)
                .map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict_proba(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("decision_tree_clf")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "depth",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.depth()))?,
        )?;
        out.set_name_and_value(
            4,
            "n_leaves",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_leaves()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct RandomForestRegHandle {
    model: RandomForestRegressor,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl RandomForestRegHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        n_trees: i32,
        max_depth: i32,
        min_samples_leaf: i32,
        sample_fraction: f64,
        honesty: bool,
        seed: i32,
        max_features: Option<i32>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = ForestConfig {
            n_trees: validate_positive_usize(n_trees, "n_trees")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            min_samples_leaf: validate_positive_usize(min_samples_leaf, "min_samples_leaf")?,
            max_features: parse_opt_positive_usize(max_features, "max_features")?,
            sample_fraction: validate_scalar_f64(sample_fraction, "sample_fraction")?,
            honesty,
            criterion: TreeCriterion::Mse,
            seed: validate_seed(seed)?,
            ..ForestConfig::default()
        };
        let model = RandomForestRegressor::fit(x_ref, y_s, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn oob_predictions(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.oob_predictions())?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("random_forest_reg")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_trees()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct RandomForestClfHandle {
    model: RandomForestClassifier,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl RandomForestClfHandle {
    fn fit(
        x: RealSexp,
        y: Sexp,
        n_trees: i32,
        max_depth: i32,
        min_samples_leaf: i32,
        sample_fraction: f64,
        honesty: bool,
        criterion: &str,
        seed: i32,
        max_features: Option<i32>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_v = validate_binary_f64_sexp(y, "y")?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = ForestConfig {
            n_trees: validate_positive_usize(n_trees, "n_trees")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            min_samples_leaf: validate_positive_usize(min_samples_leaf, "min_samples_leaf")?,
            max_features: parse_opt_positive_usize(max_features, "max_features")?,
            sample_fraction: validate_scalar_f64(sample_fraction, "sample_fraction")?,
            honesty,
            criterion: parse_cls_tree_criterion(criterion)?,
            seed: validate_seed(seed)?,
            ..ForestConfig::default()
        };
        let model = RandomForestClassifier::fit(x_ref, &y_v, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict_proba(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn oob_predictions(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.oob_predictions())?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("random_forest_clf")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_trees()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct HistGbdtRegHandle {
    model: HistGbdtRegressor,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl HistGbdtRegHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        n_estimators: i32,
        learning_rate: f64,
        max_depth: i32,
        max_leaves: i32,
        min_child_samples: i32,
        reg_lambda: f64,
        reg_alpha: f64,
        loss: &str,
        huber_delta: f64,
        quantile_tau: f64,
        seed: i32,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = GbdtConfig {
            loss: parse_gbdt_reg_loss(loss, huber_delta, quantile_tau)?,
            n_estimators: validate_positive_usize(n_estimators, "n_estimators")?,
            learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            max_leaves: validate_positive_usize(max_leaves, "max_leaves")?,
            min_child_samples: validate_positive_usize(min_child_samples, "min_child_samples")?,
            reg_lambda: validate_scalar_f64(reg_lambda, "reg_lambda")?,
            reg_alpha: validate_scalar_f64(reg_alpha, "reg_alpha")?,
            seed: validate_seed(seed)?,
            ..GbdtConfig::default()
        };
        let model = HistGbdtRegressor::fit(x_ref, y_s, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("hist_gbdt_reg")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_trees()))?,
        )?;
        out.set_name_and_value(
            4,
            "best_iteration",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.best_iteration()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct HistGbdtClfHandle {
    model: HistGbdtClassifier,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl HistGbdtClfHandle {
    fn fit(
        x: RealSexp,
        y: Sexp,
        n_estimators: i32,
        learning_rate: f64,
        max_depth: i32,
        max_leaves: i32,
        min_child_samples: i32,
        reg_lambda: f64,
        reg_alpha: f64,
        seed: i32,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_v = validate_binary_f64_sexp(y, "y")?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = GbdtConfig {
            loss: GbdtLoss::LogLoss,
            n_estimators: validate_positive_usize(n_estimators, "n_estimators")?,
            learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            max_leaves: validate_positive_usize(max_leaves, "max_leaves")?,
            min_child_samples: validate_positive_usize(min_child_samples, "min_child_samples")?,
            reg_lambda: validate_scalar_f64(reg_lambda, "reg_lambda")?,
            reg_alpha: validate_scalar_f64(reg_alpha, "reg_alpha")?,
            seed: validate_seed(seed)?,
            ..GbdtConfig::default()
        };
        let model = HistGbdtClassifier::fit(x_ref, &y_v, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict_proba(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn predict_raw(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let raw = self.model.predict_raw(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&raw)?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("hist_gbdt_clf")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_trees()))?,
        )?;
        out.set_name_and_value(
            4,
            "best_iteration",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.best_iteration()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct CausalForestHandle {
    model: GrfCausalForest,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl CausalForestHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        w: RealSexp,
        n_trees: i32,
        sample_fraction: f64,
        honesty: bool,
        min_node_size: i32,
        max_depth: i32,
        seed: i32,
        mtry: Option<i32>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let w_s = validate_finite_real_slice("w", w.as_slice())?;
        let cfg = GrfConfig {
            n_trees: validate_positive_usize(n_trees, "n_trees")?,
            sample_fraction: validate_scalar_f64(sample_fraction, "sample_fraction")?,
            honesty,
            min_node_size: validate_positive_usize(min_node_size, "min_node_size")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            mtry: parse_opt_positive_usize(mtry, "mtry")?,
            seed: validate_seed(seed)?,
            ..GrfConfig::default()
        };
        let model = GrfCausalForest::fit(x_ref, y_s, w_s, &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_with_se(&self, x: RealSexp, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let alpha = level_to_alpha(level)?;
        let pred = self.model.predict_with_se(x_ref, alpha).map_err(so_err)?;
        grf_prediction_to_r(pred)
    }

    fn variable_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.variable_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("causal_forest")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_trees()))?,
        )?;
        out.set_name_and_value(
            4,
            "global_ate",
            OwnedRealSexp::try_from_scalar(self.model.global_ate())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct GrfRegressionForestHandle {
    model: GrfRegressionForest,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl GrfRegressionForestHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        n_trees: i32,
        sample_fraction: f64,
        honesty: bool,
        min_node_size: i32,
        max_depth: i32,
        seed: i32,
        mtry: Option<i32>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let cfg = GrfConfig {
            n_trees: validate_positive_usize(n_trees, "n_trees")?,
            sample_fraction: validate_scalar_f64(sample_fraction, "sample_fraction")?,
            honesty,
            min_node_size: validate_positive_usize(min_node_size, "min_node_size")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            mtry: parse_opt_positive_usize(mtry, "mtry")?,
            seed: validate_seed(seed)?,
            ..GrfConfig::default()
        };
        let model = GrfRegressionForest::fit(x_ref, y_s, &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_with_se(&self, x: RealSexp, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let alpha = level_to_alpha(level)?;
        let pred = self.model.predict_with_se(x_ref, alpha).map_err(so_err)?;
        grf_prediction_to_r(pred)
    }

    fn variable_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.variable_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("grf_regression_forest")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_trees()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct GrfQuantileForestHandle {
    model: GrfQuantileForest,
    n_train: usize,
    n_features: usize,
    n_trees: usize,
}

#[savvy]
impl GrfQuantileForestHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        n_trees: i32,
        sample_fraction: f64,
        honesty: bool,
        min_node_size: i32,
        max_depth: i32,
        seed: i32,
        split_quantiles: Option<RealSexp>,
        mtry: Option<i32>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let qs = opt_real_vec(split_quantiles, "split_quantiles")?;
        let n_trees_u = validate_positive_usize(n_trees, "n_trees")?;
        let cfg = GrfConfig {
            n_trees: n_trees_u,
            sample_fraction: validate_scalar_f64(sample_fraction, "sample_fraction")?,
            honesty,
            min_node_size: validate_positive_usize(min_node_size, "min_node_size")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            mtry: parse_opt_positive_usize(mtry, "mtry")?,
            seed: validate_seed(seed)?,
            ..GrfConfig::default()
        };
        let model = GrfQuantileForest::fit(x_ref, y_s, qs.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            n_trees: n_trees_u,
        })
    }

    fn predict_quantiles(&self, x: RealSexp, taus: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let ts = validate_finite_real_slice("quantiles", taus.as_slice())?;
        let mat = self.model.predict_quantiles(x_ref, ts).map_err(so_err)?;
        let col_labels: Vec<String> = ts.iter().map(|t| format!("q={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), None, Some(&col_labels))
    }

    fn variable_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.variable_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("grf_quantile_forest")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_trees))?,
        )?;
        out.set_name_and_value(
            4,
            "split_quantiles",
            OwnedRealSexp::try_from_slice(self.model.split_quantiles())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct GrfIvForestHandle {
    model: GrfIvForest,
    n_train: usize,
    n_features: usize,
    n_trees: usize,
}

#[savvy]
impl GrfIvForestHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        w: RealSexp,
        z: RealSexp,
        n_trees: i32,
        sample_fraction: f64,
        honesty: bool,
        min_node_size: i32,
        max_depth: i32,
        seed: i32,
        mtry: Option<i32>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let w_s = validate_finite_real_slice("w", w.as_slice())?;
        let z_s = validate_finite_real_slice("z", z.as_slice())?;
        let n_trees_u = validate_positive_usize(n_trees, "n_trees")?;
        let cfg = GrfConfig {
            n_trees: n_trees_u,
            sample_fraction: validate_scalar_f64(sample_fraction, "sample_fraction")?,
            honesty,
            min_node_size: validate_positive_usize(min_node_size, "min_node_size")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            mtry: parse_opt_positive_usize(mtry, "mtry")?,
            seed: validate_seed(seed)?,
            ..GrfConfig::default()
        };
        let model = GrfIvForest::fit(x_ref, y_s, w_s, z_s, &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            n_trees: n_trees_u,
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_with_se(&self, x: RealSexp, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let alpha = level_to_alpha(level)?;
        let pred = self.model.predict_with_se(x_ref, alpha).map_err(so_err)?;
        grf_prediction_to_r(pred)
    }

    fn variable_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.variable_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("grf_iv_forest")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_trees))?,
        )?;
        out.set_name_and_value(
            4,
            "global_late",
            OwnedRealSexp::try_from_scalar(self.model.global_late())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct RidgeLearnerHandle {
    model: FittedRidge,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl RidgeLearnerHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        criterion: &str,
        fit_intercept: bool,
        lambda: Option<f64>,
        lambdas: Option<RealSexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let lam = parse_opt_scalar_f64(lambda, "lambda")?;
        let lams = opt_real_vec(lambdas, "lambdas")?;
        let w = opt_real_vec(weights, "weights")?;
        let learner = RidgeLearner {
            lambda: lam,
            lambdas: lams,
            criterion: parse_ridge_cv_criterion(criterion)?,
            fit_intercept,
        };
        let model = learner
            .fit_model(x_ref, y_s, w.as_deref())
            .map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "intercept",
            OwnedRealSexp::try_from_scalar(self.model.fit.intercept)?,
        )?;
        out.set_name_and_value(
            1,
            "coefficients",
            OwnedRealSexp::try_from_slice(&self.model.fit.coefficients)?,
        )?;
        out.set_name_and_value(
            2,
            "lambda",
            OwnedRealSexp::try_from_scalar(self.model.fit.lambda)?,
        )?;
        out.set_name_and_value(
            3,
            "effective_df",
            OwnedRealSexp::try_from_scalar(self.model.fit.effective_df)?,
        )?;
        out.set_name_and_value(
            4,
            "gcv",
            OwnedRealSexp::try_from_scalar(self.model.fit.gcv)?,
        )?;
        out.set_name_and_value(
            5,
            "loocv",
            OwnedRealSexp::try_from_scalar(self.model.fit.loocv)?,
        )?;
        Ok(out.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("ridge_learner")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "lambda",
            OwnedRealSexp::try_from_scalar(self.model.fit.lambda)?,
        )?;
        out.set_name_and_value(
            4,
            "effective_df",
            OwnedRealSexp::try_from_scalar(self.model.fit.effective_df)?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct ElasticNetLearnerHandle {
    model: FittedElasticNet,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl ElasticNetLearnerHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        alpha: f64,
        n_folds: i32,
        use_1se: bool,
        fit_intercept: bool,
        max_iter: i32,
        tol: f64,
        seed: i32,
        lambda: Option<f64>,
        lambdas: Option<RealSexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let lam = parse_opt_scalar_f64(lambda, "lambda")?;
        let lams = opt_real_vec(lambdas, "lambdas")?;
        let w = opt_real_vec(weights, "weights")?;
        let learner = ElasticNetLearner {
            alpha: validate_scalar_f64(alpha, "alpha")?,
            lambda: lam,
            lambdas: lams,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            use_1se,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let model = learner
            .fit_model(x_ref, y_s, w.as_deref(), validate_seed(seed)?)
            .map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "intercept",
            OwnedRealSexp::try_from_scalar(self.model.result.intercept)?,
        )?;
        out.set_name_and_value(
            1,
            "coefficients",
            OwnedRealSexp::try_from_slice(&self.model.result.coef)?,
        )?;
        out.set_name_and_value(
            2,
            "lambda",
            OwnedRealSexp::try_from_scalar(self.model.result.lambda)?,
        )?;
        out.set_name_and_value(
            3,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.result.iterations))?,
        )?;
        out.set_name_and_value(4, "converged", scalar_bool(self.model.result.converged)?)?;
        Ok(out.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("elastic_net_learner")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "lambda",
            OwnedRealSexp::try_from_scalar(self.model.result.lambda)?,
        )?;
        out.set_name_and_value(4, "converged", scalar_bool(self.model.result.converged)?)?;
        Ok(out.into())
    }
}

#[savvy]
struct PenalizedLogitLearnerHandle {
    model: FittedPenalizedLogit,
    n_train: usize,
    n_features: usize,
}

#[savvy]
impl PenalizedLogitLearnerHandle {
    fn fit(
        x: RealSexp,
        y: Sexp,
        alpha: f64,
        n_folds: i32,
        fit_intercept: bool,
        max_iter: i32,
        tol: f64,
        seed: i32,
        lambda: Option<f64>,
        lambdas: Option<RealSexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_v = validate_binary_f64_sexp(y, "y")?;
        let lam = parse_opt_scalar_f64(lambda, "lambda")?;
        let lams = opt_real_vec(lambdas, "lambdas")?;
        let w = opt_real_vec(weights, "weights")?;
        let learner = PenalizedLogitLearner {
            lambda: lam,
            lambdas: lams,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let model = learner
            .fit_model(x_ref, &y_v, w.as_deref(), validate_seed(seed)?)
            .map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
        })
    }

    fn predict_proba(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "intercept",
            OwnedRealSexp::try_from_scalar(self.model.fit.intercept)?,
        )?;
        out.set_name_and_value(
            1,
            "coefficients",
            OwnedRealSexp::try_from_slice(&self.model.fit.coefficients)?,
        )?;
        out.set_name_and_value(
            2,
            "lambda",
            OwnedRealSexp::try_from_scalar(self.model.fit.lambda)?,
        )?;
        out.set_name_and_value(
            3,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.model.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(
            4,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.fit.iterations))?,
        )?;
        out.set_name_and_value(5, "converged", scalar_bool(self.model.fit.converged)?)?;
        Ok(out.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("penalized_logit_learner")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "lambda",
            OwnedRealSexp::try_from_scalar(self.model.fit.lambda)?,
        )?;
        out.set_name_and_value(4, "converged", scalar_bool(self.model.fit.converged)?)?;
        Ok(out.into())
    }
}

#[savvy]
struct SplineGamRegHandle {
    model: FittedSplineGamRegressor,
    n_train: usize,
    n_features: usize,
    basis_kind: &'static str,
}

#[savvy]
impl SplineGamRegHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        basis_kind: &str,
        n_basis: i32,
        degree: i32,
        max_iter: i32,
        tol: f64,
        lambdas: Option<RealSexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let bk = parse_spline_basis_kind(basis_kind)?;
        let lams = opt_real_vec(lambdas, "lambdas")?;
        let w = opt_real_vec(weights, "weights")?;
        let learner = SplineGamLearner {
            basis_kind: bk,
            n_basis: validate_positive_usize(n_basis, "n_basis")?,
            degree: validate_positive_usize(degree, "degree")?,
            lambdas: lams,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let model = learner
            .fit_regressor(x_ref, y_s, w.as_deref())
            .map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            basis_kind: spline_basis_label(bk),
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let preds = self.model.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("spline_gam_reg")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "basis_kind",
            OwnedStringSexp::try_from_scalar(self.basis_kind)?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct SplineGamClfHandle {
    model: FittedSplineGamClassifier,
    n_train: usize,
    n_features: usize,
    basis_kind: &'static str,
}

#[savvy]
impl SplineGamClfHandle {
    fn fit(
        x: RealSexp,
        y: Sexp,
        basis_kind: &str,
        n_basis: i32,
        degree: i32,
        max_iter: i32,
        tol: f64,
        seed: i32,
        lambdas: Option<RealSexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_v = validate_binary_f64_sexp(y, "y")?;
        let bk = parse_spline_basis_kind(basis_kind)?;
        let lams = opt_real_vec(lambdas, "lambdas")?;
        let w = opt_real_vec(weights, "weights")?;
        let learner = SplineGamLearner {
            basis_kind: bk,
            n_basis: validate_positive_usize(n_basis, "n_basis")?,
            degree: validate_positive_usize(degree, "degree")?,
            lambdas: lams,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let model = learner
            .fit_classifier(x_ref, &y_v, w.as_deref(), validate_seed(seed)?)
            .map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            basis_kind: spline_basis_label(bk),
        })
    }

    fn predict_proba(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("spline_gam_clf")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_train))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "basis_kind",
            OwnedStringSexp::try_from_scalar(self.basis_kind)?,
        )?;
        Ok(out.into())
    }
}
