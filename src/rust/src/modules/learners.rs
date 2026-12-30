//! Pure-Rust statistical ML learners (`so-learners`) via `savvy` `ExternalPtr` handles.
//!
//! Exposes CART Decision Trees, Honest/Breiman Random Forests, 256-bin Histogram GBDT,
//! Generalized Random Forests (Regression, Quantile, Causal, IV), and penalized linear,
//! logistic, and spline-GAM nuisance learners.

#![forbid(unsafe_code)]
#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims for hyperparameter configurations"
)]

use savvy::{
    savvy, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp,
    Sexp, TypedSexp,
};
use so_core::MissingPolicy;
use so_learners::{
    DecisionTreeClassifier, DecisionTreeRegressor, ElasticNetLearner, FittedElasticNet,
    FittedPenalizedLogit, FittedRidge, FittedSplineGamClassifier, FittedSplineGamRegressor,
    ForestConfig, GbdtConfig, GbdtLoss, GrfCausalForest, GrfConfig, GrfIvForest, GrfPrediction,
    GrfQuantileForest, GrfRegressionForest, HistGbdtClassifier, HistGbdtRegressor,
    HistGbdtSurvival, InterventionalTreeShapExplainer, IsotonicCalibrator, IsotonicConfig,
    IsotonicDirection, IsotonicOutOfBounds, IsotonicRegression, PenalizedLogitLearner,
    RandomForestClassifier, RandomForestRegressor, RidgeLearner, SplineBasisKind, SplineGamLearner,
    SurvivalAftDist, SurvivalGbdtConfig, SurvivalGbdtLoss, SurvivalTieMethod, TreeConfig,
    TreeCriterion, TreeShapAlgorithm, TreeShapExplainer, TreeShapInteractions, TreeShapValues,
};
use so_reg::RidgeCvCriterion;

use crate::convert::{
    level_to_alpha, mat_to_r_matrix, opt_real_vec, scalar_bool, so_err, usize_to_i32,
};
use crate::na_bridge::{
    extract_matrix_for_policy, is_r_na_int, real_matrix_as_mat_ref, validate_binary_f64_sexp,
    validate_bool_event_sexp, validate_finite_real_slice, validate_nonneg_usize,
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

fn parse_gbdt_reg_loss(
    name: &str,
    huber_delta: f64,
    quantile_tau: f64,
    tweedie_variance_power: f64,
    quantiles: Option<RealSexp>,
) -> savvy::Result<GbdtLoss> {
    match name.to_ascii_lowercase().as_str() {
        "squared" | "l2" | "mse" | "ls" => Ok(GbdtLoss::Squared),
        "huber" => Ok(GbdtLoss::Huber {
            delta: validate_scalar_f64(huber_delta, "huber_delta")?,
        }),
        "quantile" | "pinball" => Ok(GbdtLoss::Quantile {
            tau: validate_scalar_f64(quantile_tau, "quantile_tau")?,
        }),
        "poisson" => Ok(GbdtLoss::Poisson),
        "tweedie" => Ok(GbdtLoss::Tweedie {
            variance_power: validate_scalar_f64(tweedie_variance_power, "tweedie_variance_power")?,
        }),
        "gamma" => Ok(GbdtLoss::Gamma),
        "l1" | "mae" | "lad" => Ok(GbdtLoss::L1),
        "mape" => Ok(GbdtLoss::Mape),
        "multi_quantile" | "multiquantile" | "multi-quantile" => {
            let alphas = opt_real_vec(quantiles, "quantiles")?.ok_or_else(|| {
                savvy::Error::new(
                    "loss = 'multi_quantile' requires non-NULL `quantiles` (strictly ascending in (0, 1))",
                )
            })?;
            Ok(GbdtLoss::MultiQuantile { alphas })
        }
        "normal_nll" | "normalnll" | "normal-nll" | "gaussian_nll" => Ok(GbdtLoss::NormalNll),
        other => Err(savvy::Error::new(format!(
            "invalid HistGbdtRegressor loss `{other}` (expected 'squared'/'l2', 'huber', 'quantile', 'poisson', 'tweedie', 'gamma', 'l1'/'mae', 'mape', 'multi_quantile', or 'normal_nll')"
        ))),
    }
}

fn parse_gbdt_cls_loss(name: &str, n_classes: Option<usize>, y: &[f64]) -> savvy::Result<GbdtLoss> {
    match name.to_ascii_lowercase().as_str() {
        "logloss" | "log_loss" | "binary" | "binary_logloss" => match n_classes {
            None | Some(2) => Ok(GbdtLoss::LogLoss),
            Some(k) if k >= 3 => Ok(GbdtLoss::MulticlassSoftmax { n_classes: k }),
            Some(k) => Err(savvy::Error::new(format!(
                "`n_classes` must be 2 for binary logloss or >= 3 for multiclass, got {k}"
            ))),
        },
        "multiclass" | "softmax" | "multiclass_softmax" | "multiclass-softmax" => {
            let k = match n_classes {
                Some(k) => k,
                None => {
                    let mut max_cls = 0.0_f64;
                    for &v in y {
                        if v.is_finite() && v > max_cls {
                            max_cls = v;
                        }
                    }
                    (max_cls as usize).saturating_add(1)
                }
            };
            Ok(GbdtLoss::MulticlassSoftmax { n_classes: k })
        }
        other => Err(savvy::Error::new(format!(
            "invalid HistGbdtClassifier loss `{other}` (expected 'logloss' or 'multiclass'/'softmax')"
        ))),
    }
}

fn extract_gbdt_cls_y(sexp: Sexp, is_multiclass: bool) -> savvy::Result<Vec<f64>> {
    if !is_multiclass {
        return validate_binary_f64_sexp(sexp, "y");
    }
    match sexp.into_typed() {
        TypedSexp::Integer(iv) => {
            let raw = iv.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `y` at 1-based index {}",
                        idx + 1
                    )));
                }
                if v < 0 {
                    return Err(savvy::Error::new(format!(
                        "multiclass `y` must be non-negative 0-based class labels; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(f64::from(v));
            }
            Ok(out)
        }
        TypedSexp::Real(rv) => {
            let s = validate_finite_real_slice("y", rv.as_slice())?;
            Ok(s.to_vec())
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "multiclass `y` must be an integer or numeric vector of 0-based class indices, got `{ty}`"
            )))
        }
    }
}

fn parse_survival_tie_method(name: &str) -> savvy::Result<SurvivalTieMethod> {
    match name.to_ascii_lowercase().as_str() {
        "efron" => Ok(SurvivalTieMethod::Efron),
        "breslow" => Ok(SurvivalTieMethod::Breslow),
        other => Err(savvy::Error::new(format!(
            "invalid tie_method `{other}` (expected 'efron' or 'breslow')"
        ))),
    }
}

fn parse_survival_aft_dist(name: &str) -> savvy::Result<SurvivalAftDist> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "lognormal" | "gaussian" => Ok(SurvivalAftDist::Normal),
        "logistic" | "loglogistic" => Ok(SurvivalAftDist::Logistic),
        "extreme" | "weibull" | "gumbel" => Ok(SurvivalAftDist::Extreme),
        other => Err(savvy::Error::new(format!(
            "invalid survival AFT dist `{other}` (expected 'normal', 'logistic', or 'extreme')"
        ))),
    }
}

fn survival_loss_label(loss: SurvivalGbdtLoss) -> &'static str {
    match loss {
        SurvivalGbdtLoss::Cox {
            tie_method: SurvivalTieMethod::Efron,
        } => "cox_efron",
        SurvivalGbdtLoss::Cox {
            tie_method: SurvivalTieMethod::Breslow,
        } => "cox_breslow",
        SurvivalGbdtLoss::Aft {
            dist: SurvivalAftDist::Normal,
            ..
        } => "aft_normal",
        SurvivalGbdtLoss::Aft {
            dist: SurvivalAftDist::Logistic,
            ..
        } => "aft_logistic",
        SurvivalGbdtLoss::Aft {
            dist: SurvivalAftDist::Extreme,
            ..
        } => "aft_extreme",
    }
}

fn validate_aft_bound_slice<'a>(name: &str, data: &'a [f64]) -> savvy::Result<&'a [f64]> {
    for (idx, &v) in data.iter().enumerate() {
        if v.is_nan() {
            return Err(savvy::Error::new(format!(
                "missing NA/NaN in `{name}` at 1-based index {}",
                idx + 1
            )));
        }
    }
    Ok(data)
}

fn parse_isotonic_direction(name: &str) -> savvy::Result<IsotonicDirection> {
    match name.to_ascii_lowercase().as_str() {
        "increasing" | "inc" => Ok(IsotonicDirection::Increasing),
        "decreasing" | "dec" => Ok(IsotonicDirection::Decreasing),
        "auto" => Ok(IsotonicDirection::Auto),
        other => Err(savvy::Error::new(format!(
            "invalid isotonic direction `{other}` (expected 'increasing', 'decreasing', or 'auto')"
        ))),
    }
}

fn parse_isotonic_oob(name: &str) -> savvy::Result<IsotonicOutOfBounds> {
    match name.to_ascii_lowercase().as_str() {
        "clip" => Ok(IsotonicOutOfBounds::Clip),
        "nan" => Ok(IsotonicOutOfBounds::Nan),
        "raise" => Ok(IsotonicOutOfBounds::Raise),
        other => Err(savvy::Error::new(format!(
            "invalid isotonic out_of_bounds `{other}` (expected 'clip', 'nan', or 'raise')"
        ))),
    }
}

fn isotonic_oob_label(oob: IsotonicOutOfBounds) -> &'static str {
    match oob {
        IsotonicOutOfBounds::Clip => "clip",
        IsotonicOutOfBounds::Nan => "nan",
        IsotonicOutOfBounds::Raise => "raise",
    }
}

fn parse_tree_shap_algorithm(name: &str) -> savvy::Result<TreeShapAlgorithm> {
    match name.to_ascii_lowercase().as_str() {
        "auto" => Ok(TreeShapAlgorithm::Auto),
        "linear" => Ok(TreeShapAlgorithm::Linear),
        "path_dependent" | "path-dependent" | "tree_path_dependent" => {
            Ok(TreeShapAlgorithm::PathDependent)
        }
        other => Err(savvy::Error::new(format!(
            "invalid TreeSHAP algorithm `{other}` (expected 'auto', 'linear', or 'path_dependent')"
        ))),
    }
}

fn tree_shap_algorithm_label(alg: TreeShapAlgorithm) -> &'static str {
    match alg {
        TreeShapAlgorithm::Auto => "auto",
        TreeShapAlgorithm::Linear => "linear",
        TreeShapAlgorithm::PathDependent => "path_dependent",
    }
}

fn tree_shap_values_to_r(sv: TreeShapValues) -> savvy::Result<Sexp> {
    let n = sv.n_rows;
    let k = sv.num_outputs;
    let p = sv.n_features;
    let mut arr = OwnedRealSexp::new(n * k * p)?;
    {
        let buf = arr.as_mut_slice();
        if k == 1 {
            for j in 0..p {
                for r in 0..n {
                    buf[j * n + r] = sv.values[r * p + j];
                }
            }
        } else {
            for j in 0..p {
                for c in 0..k {
                    for r in 0..n {
                        buf[r + n * (c + k * j)] = sv.values[(r * k + c) * p + j];
                    }
                }
            }
        }
    }
    if k == 1 {
        arr.set_dim(&[n, p])?;
    } else {
        arr.set_dim(&[n, k, p])?;
    }
    let exp_val: Sexp = if sv.base_values.len() == 1 {
        OwnedRealSexp::try_from_scalar(sv.base_values[0])?.into()
    } else {
        OwnedRealSexp::try_from_slice(&sv.base_values)?.into()
    };
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "shap_values", arr)?;
    out.set_name_and_value(
        1,
        "base_values",
        OwnedRealSexp::try_from_slice(&sv.base_values)?,
    )?;
    out.set_name_and_value(2, "expected_value", exp_val)?;
    out.set_name_and_value(
        3,
        "n_rows",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(n))?,
    )?;
    out.set_name_and_value(
        4,
        "n_features",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(p))?,
    )?;
    out.set_name_and_value(
        5,
        "num_outputs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(k))?,
    )?;
    Ok(out.into())
}

fn tree_shap_interactions_to_r(si: TreeShapInteractions) -> savvy::Result<Sexp> {
    let n = si.n_rows;
    let k = si.num_outputs;
    let p = si.n_features;
    let mut arr = OwnedRealSexp::new(n * k * p * p)?;
    {
        let buf = arr.as_mut_slice();
        if k == 1 {
            for b in 0..p {
                for a in 0..p {
                    for r in 0..n {
                        buf[r + n * (a + p * b)] = si.values[(r * p + a) * p + b];
                    }
                }
            }
        } else {
            for b in 0..p {
                for a in 0..p {
                    for c in 0..k {
                        for r in 0..n {
                            buf[r + n * (c + k * (a + p * b))] =
                                si.values[((r * k + c) * p + a) * p + b];
                        }
                    }
                }
            }
        }
    }
    if k == 1 {
        arr.set_dim(&[n, p, p])?;
    } else {
        arr.set_dim(&[n, k, p, p])?;
    }
    let exp_val: Sexp = if si.base_values.len() == 1 {
        OwnedRealSexp::try_from_scalar(si.base_values[0])?.into()
    } else {
        OwnedRealSexp::try_from_slice(&si.base_values)?.into()
    };
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "interactions", arr)?;
    out.set_name_and_value(
        1,
        "base_values",
        OwnedRealSexp::try_from_slice(&si.base_values)?,
    )?;
    out.set_name_and_value(2, "expected_value", exp_val)?;
    out.set_name_and_value(
        3,
        "n_rows",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(n))?,
    )?;
    out.set_name_and_value(
        4,
        "n_features",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(p))?,
    )?;
    out.set_name_and_value(
        5,
        "num_outputs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(k))?,
    )?;
    Ok(out.into())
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
    allow_nan_features: bool,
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
        tweedie_variance_power: f64,
        subsample: f64,
        colsample: f64,
        allow_nan_features: bool,
        seed: i32,
        quantiles: Option<RealSexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let policy = if allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = GbdtConfig {
            loss: parse_gbdt_reg_loss(
                loss,
                huber_delta,
                quantile_tau,
                tweedie_variance_power,
                quantiles,
            )?,
            n_estimators: validate_positive_usize(n_estimators, "n_estimators")?,
            learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
            max_depth: validate_nonneg_usize(max_depth, "max_depth")?,
            max_leaves: validate_positive_usize(max_leaves, "max_leaves")?,
            min_child_samples: validate_positive_usize(min_child_samples, "min_child_samples")?,
            reg_lambda: validate_scalar_f64(reg_lambda, "reg_lambda")?,
            reg_alpha: validate_scalar_f64(reg_alpha, "reg_alpha")?,
            subsample: validate_scalar_f64(subsample, "subsample")?,
            colsample_bytree: validate_scalar_f64(colsample, "colsample")?,
            allow_nan_features,
            seed: validate_seed(seed)?,
            ..GbdtConfig::default()
        };
        let model = HistGbdtRegressor::fit(x_ref, y_s, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            allow_nan_features,
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let preds = self.model.predict(x_mat.as_mat_ref()).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_raw(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let preds = self.model.predict_raw(x_mat.as_mat_ref()).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_multi(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let mat = self
            .model
            .predict_multi(x_mat.as_mat_ref())
            .map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn predict_multi_raw(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let mat = self
            .model
            .predict_multi_raw(x_mat.as_mat_ref())
            .map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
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
        out.set_name_and_value(
            5,
            "num_outputs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.num_outputs()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct HistGbdtClfHandle {
    model: HistGbdtClassifier,
    n_train: usize,
    n_features: usize,
    allow_nan_features: bool,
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
        loss: &str,
        subsample: f64,
        colsample: f64,
        allow_nan_features: bool,
        seed: i32,
        n_classes: Option<i32>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let policy = if allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let n_cls_opt = parse_opt_positive_usize(n_classes, "n_classes")?;
        let loss_lower = loss.to_ascii_lowercase();
        let is_multiclass = matches!(
            loss_lower.as_str(),
            "multiclass" | "softmax" | "multiclass_softmax" | "multiclass-softmax"
        ) || n_cls_opt.is_some_and(|k| k >= 3);
        let y_v = extract_gbdt_cls_y(y, is_multiclass)?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = GbdtConfig {
            loss: parse_gbdt_cls_loss(loss, n_cls_opt, &y_v)?,
            n_estimators: validate_positive_usize(n_estimators, "n_estimators")?,
            learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
            max_depth: validate_nonneg_usize(max_depth, "max_depth")?,
            max_leaves: validate_positive_usize(max_leaves, "max_leaves")?,
            min_child_samples: validate_positive_usize(min_child_samples, "min_child_samples")?,
            reg_lambda: validate_scalar_f64(reg_lambda, "reg_lambda")?,
            reg_alpha: validate_scalar_f64(reg_alpha, "reg_alpha")?,
            subsample: validate_scalar_f64(subsample, "subsample")?,
            colsample_bytree: validate_scalar_f64(colsample, "colsample")?,
            allow_nan_features,
            seed: validate_seed(seed)?,
            ..GbdtConfig::default()
        };
        let model = HistGbdtClassifier::fit(x_ref, &y_v, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            allow_nan_features,
        })
    }

    fn predict_proba(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let probs = self
            .model
            .predict_proba(x_mat.as_mat_ref())
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn predict_raw(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let raw = self.model.predict_raw(x_mat.as_mat_ref()).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&raw)?.into())
    }

    fn predict_proba_matrix(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let mat = self
            .model
            .predict_proba_matrix(x_mat.as_mat_ref())
            .map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn predict_raw_matrix(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let mat = self
            .model
            .predict_raw_matrix(x_mat.as_mat_ref())
            .map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn predict_multiclass(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let classes = self
            .model
            .predict_multiclass(x_mat.as_mat_ref())
            .map_err(so_err)?;
        let ints: Vec<i32> = classes.into_iter().map(usize_to_i32).collect();
        Ok(OwnedIntegerSexp::try_from_slice(&ints)?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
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
        out.set_name_and_value(
            5,
            "n_classes",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_classes()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct HistGbdtSurvivalHandle {
    model: HistGbdtSurvival,
    n_train: usize,
    n_features: usize,
    allow_nan_features: bool,
}

#[savvy]
impl HistGbdtSurvivalHandle {
    fn fit_cox(
        x: RealSexp,
        times: RealSexp,
        events: Sexp,
        tie_method: &str,
        n_estimators: i32,
        learning_rate: f64,
        max_depth: i32,
        max_leaves: i32,
        min_child_samples: i32,
        reg_lambda: f64,
        reg_alpha: f64,
        subsample: f64,
        colsample: f64,
        allow_nan_features: bool,
        seed: i32,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let policy = if allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let ev = validate_bool_event_sexp(events, "events")?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = SurvivalGbdtConfig {
            loss: SurvivalGbdtLoss::Cox {
                tie_method: parse_survival_tie_method(tie_method)?,
            },
            n_estimators: validate_positive_usize(n_estimators, "n_estimators")?,
            learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
            max_depth: validate_nonneg_usize(max_depth, "max_depth")?,
            max_leaves: validate_positive_usize(max_leaves, "max_leaves")?,
            min_child_samples: validate_positive_usize(min_child_samples, "min_child_samples")?,
            reg_lambda: validate_scalar_f64(reg_lambda, "reg_lambda")?,
            reg_alpha: validate_scalar_f64(reg_alpha, "reg_alpha")?,
            subsample: validate_scalar_f64(subsample, "subsample")?,
            colsample_bytree: validate_scalar_f64(colsample, "colsample")?,
            allow_nan_features,
            seed: validate_seed(seed)?,
            ..SurvivalGbdtConfig::default()
        };
        let model =
            HistGbdtSurvival::fit_cox(x_ref, ts, &ev, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            allow_nan_features,
        })
    }

    fn fit_aft(
        x: RealSexp,
        lower: RealSexp,
        upper: RealSexp,
        dist: &str,
        scale: f64,
        n_estimators: i32,
        learning_rate: f64,
        max_depth: i32,
        max_leaves: i32,
        min_child_samples: i32,
        reg_lambda: f64,
        reg_alpha: f64,
        subsample: f64,
        colsample: f64,
        allow_nan_features: bool,
        seed: i32,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let policy = if allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let ls = validate_aft_bound_slice("lower", lower.as_slice())?;
        let us = validate_aft_bound_slice("upper", upper.as_slice())?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = SurvivalGbdtConfig {
            loss: SurvivalGbdtLoss::Aft {
                dist: parse_survival_aft_dist(dist)?,
                scale: validate_scalar_f64(scale, "scale")?,
            },
            n_estimators: validate_positive_usize(n_estimators, "n_estimators")?,
            learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
            max_depth: validate_nonneg_usize(max_depth, "max_depth")?,
            max_leaves: validate_positive_usize(max_leaves, "max_leaves")?,
            min_child_samples: validate_positive_usize(min_child_samples, "min_child_samples")?,
            reg_lambda: validate_scalar_f64(reg_lambda, "reg_lambda")?,
            reg_alpha: validate_scalar_f64(reg_alpha, "reg_alpha")?,
            subsample: validate_scalar_f64(subsample, "subsample")?,
            colsample_bytree: validate_scalar_f64(colsample, "colsample")?,
            allow_nan_features,
            seed: validate_seed(seed)?,
            ..SurvivalGbdtConfig::default()
        };
        let model = HistGbdtSurvival::fit_aft(x_ref, ls, us, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self {
            model,
            n_train: x_ref.nrows(),
            n_features: x_ref.ncols(),
            allow_nan_features,
        })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let preds = self.model.predict(x_mat.as_mat_ref()).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_raw(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let preds = self.model.predict_raw(x_mat.as_mat_ref()).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_risk(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "newdata", policy)?;
        let risk = self
            .model
            .predict_risk(x_mat.as_mat_ref())
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&risk)?.into())
    }

    fn c_index(
        &self,
        x: RealSexp,
        times: RealSexp,
        events: Sexp,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let policy = if self.allow_nan_features {
            MissingPolicy::Propagate
        } else {
            MissingPolicy::Raise
        };
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let ev = validate_bool_event_sexp(events, "events")?;
        let w = opt_real_vec(weights, "weights")?;
        let ci = self
            .model
            .c_index(x_mat.as_mat_ref(), ts, &ev, w.as_deref())
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(ci)?.into())
    }

    fn feature_importances(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.model.feature_importances())?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("hist_gbdt_survival")?,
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
        out.set_name_and_value(
            5,
            "loss",
            OwnedStringSexp::try_from_scalar(survival_loss_label(self.model.loss()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct TreeShapExplainerHandle {
    explainer: TreeShapExplainer,
}

#[savvy]
impl TreeShapExplainerHandle {
    fn from_gbdt_reg(
        model: &HistGbdtRegHandle,
        algorithm: &str,
        background: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let alg = parse_tree_shap_algorithm(algorithm)?;
        let explainer = match background {
            Some(bg) => {
                let bg_mat =
                    extract_matrix_for_policy(&bg, "background", MissingPolicy::Propagate)?;
                TreeShapExplainer::from_gbdt_regressor_with_background(
                    &model.model,
                    bg_mat.as_mat_ref(),
                    alg,
                )
                .map_err(so_err)?
            }
            None => TreeShapExplainer::from_gbdt_regressor(&model.model, alg).map_err(so_err)?,
        };
        Ok(Self { explainer })
    }

    fn from_gbdt_clf(
        model: &HistGbdtClfHandle,
        algorithm: &str,
        background: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let alg = parse_tree_shap_algorithm(algorithm)?;
        let explainer = match background {
            Some(bg) => {
                let bg_mat =
                    extract_matrix_for_policy(&bg, "background", MissingPolicy::Propagate)?;
                TreeShapExplainer::from_gbdt_classifier_with_background(
                    &model.model,
                    bg_mat.as_mat_ref(),
                    alg,
                )
                .map_err(so_err)?
            }
            None => TreeShapExplainer::from_gbdt_classifier(&model.model, alg).map_err(so_err)?,
        };
        Ok(Self { explainer })
    }

    fn from_gbdt_survival(
        model: &HistGbdtSurvivalHandle,
        algorithm: &str,
        background: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let alg = parse_tree_shap_algorithm(algorithm)?;
        let explainer = match background {
            Some(bg) => {
                let bg_mat =
                    extract_matrix_for_policy(&bg, "background", MissingPolicy::Propagate)?;
                TreeShapExplainer::from_gbdt_survival_with_background(
                    &model.model,
                    bg_mat.as_mat_ref(),
                    alg,
                )
                .map_err(so_err)?
            }
            None => TreeShapExplainer::from_gbdt_survival(&model.model, alg).map_err(so_err)?,
        };
        Ok(Self { explainer })
    }

    fn from_rf_reg(model: &RandomForestRegHandle, algorithm: &str) -> savvy::Result<Self> {
        let alg = parse_tree_shap_algorithm(algorithm)?;
        let explainer =
            TreeShapExplainer::from_random_forest_regressor(&model.model, alg).map_err(so_err)?;
        Ok(Self { explainer })
    }

    fn from_rf_clf(model: &RandomForestClfHandle, algorithm: &str) -> savvy::Result<Self> {
        let alg = parse_tree_shap_algorithm(algorithm)?;
        let explainer =
            TreeShapExplainer::from_random_forest_classifier(&model.model, alg).map_err(so_err)?;
        Ok(Self { explainer })
    }

    fn shap_values(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_mat = extract_matrix_for_policy(&x, "x", MissingPolicy::Propagate)?;
        let sv = self
            .explainer
            .shap_values(x_mat.as_mat_ref())
            .map_err(so_err)?;
        tree_shap_values_to_r(sv)
    }

    fn shap_interaction_values(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_mat = extract_matrix_for_policy(&x, "x", MissingPolicy::Propagate)?;
        let si = self
            .explainer
            .shap_interaction_values(x_mat.as_mat_ref())
            .map_err(so_err)?;
        tree_shap_interactions_to_r(si)
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("tree_shap_explainer")?,
        )?;
        out.set_name_and_value(
            1,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.explainer.n_features()))?,
        )?;
        out.set_name_and_value(
            2,
            "num_outputs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.explainer.num_outputs()))?,
        )?;
        out.set_name_and_value(
            3,
            "algorithm",
            OwnedStringSexp::try_from_scalar(tree_shap_algorithm_label(
                self.explainer.algorithm(),
            ))?,
        )?;
        out.set_name_and_value(
            4,
            "base_values",
            OwnedRealSexp::try_from_slice(self.explainer.base_values())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct InterventionalTreeShapHandle {
    explainer: InterventionalTreeShapExplainer,
}

#[savvy]
impl InterventionalTreeShapHandle {
    fn from_gbdt_reg(model: &HistGbdtRegHandle, background: RealSexp) -> savvy::Result<Self> {
        let bg_mat =
            extract_matrix_for_policy(&background, "background", MissingPolicy::Propagate)?;
        let explainer =
            InterventionalTreeShapExplainer::from_gbdt_regressor(&model.model, bg_mat.as_mat_ref())
                .map_err(so_err)?;
        Ok(Self { explainer })
    }

    fn from_gbdt_clf(model: &HistGbdtClfHandle, background: RealSexp) -> savvy::Result<Self> {
        let bg_mat =
            extract_matrix_for_policy(&background, "background", MissingPolicy::Propagate)?;
        let explainer = InterventionalTreeShapExplainer::from_gbdt_classifier(
            &model.model,
            bg_mat.as_mat_ref(),
        )
        .map_err(so_err)?;
        Ok(Self { explainer })
    }

    fn from_gbdt_survival(
        model: &HistGbdtSurvivalHandle,
        background: RealSexp,
    ) -> savvy::Result<Self> {
        let bg_mat =
            extract_matrix_for_policy(&background, "background", MissingPolicy::Propagate)?;
        let explainer =
            InterventionalTreeShapExplainer::from_gbdt_survival(&model.model, bg_mat.as_mat_ref())
                .map_err(so_err)?;
        Ok(Self { explainer })
    }

    fn from_rf_reg(model: &RandomForestRegHandle, background: RealSexp) -> savvy::Result<Self> {
        let bg_mat =
            extract_matrix_for_policy(&background, "background", MissingPolicy::Propagate)?;
        let explainer = InterventionalTreeShapExplainer::from_random_forest_regressor(
            &model.model,
            bg_mat.as_mat_ref(),
        )
        .map_err(so_err)?;
        Ok(Self { explainer })
    }

    fn from_rf_clf(model: &RandomForestClfHandle, background: RealSexp) -> savvy::Result<Self> {
        let bg_mat =
            extract_matrix_for_policy(&background, "background", MissingPolicy::Propagate)?;
        let explainer = InterventionalTreeShapExplainer::from_random_forest_classifier(
            &model.model,
            bg_mat.as_mat_ref(),
        )
        .map_err(so_err)?;
        Ok(Self { explainer })
    }

    fn shap_values(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_mat = extract_matrix_for_policy(&x, "x", MissingPolicy::Propagate)?;
        let sv = self
            .explainer
            .shap_values(x_mat.as_mat_ref())
            .map_err(so_err)?;
        tree_shap_values_to_r(sv)
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("interventional_tree_shap_explainer")?,
        )?;
        out.set_name_and_value(
            1,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.explainer.n_features()))?,
        )?;
        out.set_name_and_value(
            2,
            "num_outputs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.explainer.num_outputs()))?,
        )?;
        out.set_name_and_value(
            3,
            "background_rows",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.explainer.background_rows()))?,
        )?;
        out.set_name_and_value(
            4,
            "base_values",
            OwnedRealSexp::try_from_slice(self.explainer.base_values())?,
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

#[savvy]
struct IsotonicRegressionHandle {
    model: IsotonicRegression,
}

#[savvy]
impl IsotonicRegressionHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        direction: &str,
        out_of_bounds: &str,
        y_min: Option<f64>,
        y_max: Option<f64>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let w = opt_real_vec(weights, "weights")?;
        let cfg = IsotonicConfig {
            direction: parse_isotonic_direction(direction)?,
            y_min: parse_opt_scalar_f64(y_min, "y_min")?,
            y_max: parse_opt_scalar_f64(y_max, "y_max")?,
            out_of_bounds: parse_isotonic_oob(out_of_bounds)?,
        };
        let model = IsotonicRegression::fit(xs, ys, w.as_deref(), &cfg).map_err(so_err)?;
        Ok(Self { model })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("newdata", x.as_slice())?;
        let preds = self.model.predict_slice(xs).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(13, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("isotonic_regression")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(2, "n_features", OwnedIntegerSexp::try_from_scalar(1)?)?;
        out.set_name_and_value(
            3,
            "n_knots",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.x_thresholds.len()))?,
        )?;
        out.set_name_and_value(4, "increasing", scalar_bool(self.model.increasing)?)?;
        out.set_name_and_value(
            5,
            "out_of_bounds",
            OwnedStringSexp::try_from_scalar(isotonic_oob_label(self.model.out_of_bounds))?,
        )?;
        out.set_name_and_value(
            6,
            "x_min",
            OwnedRealSexp::try_from_scalar(self.model.x_min)?,
        )?;
        out.set_name_and_value(
            7,
            "x_max",
            OwnedRealSexp::try_from_scalar(self.model.x_max)?,
        )?;
        match self.model.y_min {
            Some(v) => out.set_name_and_value(8, "y_min", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(8, "y_min", NullSexp)?,
        }
        match self.model.y_max {
            Some(v) => out.set_name_and_value(9, "y_max", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(9, "y_max", NullSexp)?,
        }
        out.set_name_and_value(
            10,
            "x_thresholds",
            OwnedRealSexp::try_from_slice(&self.model.x_thresholds)?,
        )?;
        out.set_name_and_value(
            11,
            "y_thresholds",
            OwnedRealSexp::try_from_slice(&self.model.y_thresholds)?,
        )?;
        out.set_name_and_value(
            12,
            "summary",
            OwnedStringSexp::try_from_scalar(self.model.summary())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct IsotonicCalibratorHandle {
    model: IsotonicCalibrator,
}

#[savvy]
impl IsotonicCalibratorHandle {
    fn fit(scores: RealSexp, y: Sexp, weights: Option<RealSexp>) -> savvy::Result<Self> {
        let s = validate_finite_real_slice("scores", scores.as_slice())?;
        let ys = match y.into_typed() {
            TypedSexp::Real(r) => validate_finite_real_slice("y", r.as_slice())?.to_vec(),
            other => validate_binary_f64_sexp(Sexp(other.into()), "y")?,
        };
        let w = opt_real_vec(weights, "weights")?;
        let model = IsotonicCalibrator::fit(s, &ys, w.as_deref()).map_err(so_err)?;
        Ok(Self { model })
    }

    fn calibrate(&self, scores: RealSexp) -> savvy::Result<Sexp> {
        let s = validate_finite_real_slice("newdata", scores.as_slice())?;
        let probs = self.model.calibrate(s).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn calibrate_unclipped(&self, scores: RealSexp) -> savvy::Result<Sexp> {
        let s = validate_finite_real_slice("newdata", scores.as_slice())?;
        let probs = self.model.calibrate_unclipped(s).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let curve = self.model.inner();
        let mut out = OwnedListSexp::new(9, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar("isotonic_calibrator")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(curve.n_obs))?,
        )?;
        out.set_name_and_value(2, "n_features", OwnedIntegerSexp::try_from_scalar(1)?)?;
        out.set_name_and_value(
            3,
            "n_knots",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(curve.x_thresholds.len()))?,
        )?;
        out.set_name_and_value(4, "x_min", OwnedRealSexp::try_from_scalar(curve.x_min)?)?;
        out.set_name_and_value(5, "x_max", OwnedRealSexp::try_from_scalar(curve.x_max)?)?;
        out.set_name_and_value(
            6,
            "x_thresholds",
            OwnedRealSexp::try_from_slice(&curve.x_thresholds)?,
        )?;
        out.set_name_and_value(
            7,
            "y_thresholds",
            OwnedRealSexp::try_from_slice(&curve.y_thresholds)?,
        )?;
        out.set_name_and_value(
            8,
            "summary",
            OwnedStringSexp::try_from_scalar(self.model.summary())?,
        )?;
        Ok(out.into())
    }
}
