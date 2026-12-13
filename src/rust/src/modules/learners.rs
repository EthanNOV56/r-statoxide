//! Pure-Rust statistical ML learners (`so-learners`) via `savvy` `ExternalPtr` handles.
//!
//! Exposes CART Decision Trees, Honest/Breiman Random Forests, 256-bin Histogram GBDT,
//! and GRF Honest Causal Forests.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims for hyperparameter configurations"
)]

use savvy::{
    savvy, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp,
};
use so_learners::{
    DecisionTreeClassifier, DecisionTreeRegressor, ForestConfig, GbdtConfig, GbdtLoss,
    GrfCausalForest, GrfConfig, HistGbdtClassifier, HistGbdtRegressor, RandomForestClassifier,
    RandomForestRegressor, TreeConfig, TreeCriterion,
};

use crate::convert::{level_to_alpha, opt_real_vec, so_err, usize_to_i32};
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
        seed: i32,
        max_features: Option<i32>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_v = validate_binary_f64_sexp(y, "y")?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = TreeConfig {
            criterion: TreeCriterion::Gini,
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
            criterion: TreeCriterion::Gini,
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
        seed: i32,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = GbdtConfig {
            loss: GbdtLoss::Squared,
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
