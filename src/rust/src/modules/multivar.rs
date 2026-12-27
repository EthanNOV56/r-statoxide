//! Multivariate analysis (`so-multivar`) via `savvy`.
//!
//! Exposes PCA, Exploratory Factor Analysis, Canonical Correlation Analysis,
//! Gaussian Mixture Models, Linear/Quadratic Discriminant Analysis, MANOVA,
//! Hotelling's T^2 (1-sample & 2-sample), PLS Regression, FastICA,
//! Ledoit-Wolf shrinkage covariance, Graphical Lasso, Mardia's normality test,
//! Box's M test, and lavaan-style Structural Equation Modeling (SEM).

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with multivariate model options"
)]

use savvy::{
    savvy, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp,
    OwnedStringSexp, RealSexp, Sexp, StringSexp,
};
use so_core::{MissingPolicy, SoRng};
use so_linalg::Mat;
use so_multivar::{
    box_m_test, ewma_cov, graphical_lasso, henze_zirkler_test, hill_estimator, hotelling_t2_1samp,
    hotelling_t2_2samp, ledoit_wolf_cov, ledoit_wolf_cov_low_rank,
    ledoit_wolf_cov_low_rank_with_ddof, ledoit_wolf_cov_pairwise_nan,
    ledoit_wolf_cov_pairwise_nan_with_options, ledoit_wolf_cov_with_ddof, manova,
    mardia_normality_test, mean_residual_life, oas_cov, pickands_estimator, pseudo_observations,
    sample_cov_low_rank, BivariateCopula, BivariateCopulaFamily, Cca, EvtMethod, FactorAnalysis,
    FactorAnalysisConfig, FactorMethod, FactorRotation, FactorScoreMethod, FastIca, FastIcaConfig,
    GaussianCopula, GaussianMixture, GevFit, GmmConfig, GmmCovType, GpdFit, HotellingResult,
    IcaAlgorithm, IcaFun, LdaModel, LowOverlapPolicy, LowRankLedoitWolfResult, ManovaStat, Pca,
    PcaConfig, PlsRegression, ProbabilisticPca, QdaModel, RandomizedPca, ReturnLevelResult,
    SemConfig, SemEstimator, SemModel, SemModelSpec, SemSeKind, ShrinkageCovResult, SparsePca,
    StudentTCopula, TailIndexEstimate, VineCopula, VineCriterion, VineStructure,
};

use crate::convert::{
    extract_opt_weights, level_to_alpha, mat_to_r_matrix, scalar_bool, so_err, usize_to_i32,
    weight_kind_label,
};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy, parse_missing_policy,
    process_real_slice, real_matrix_as_mat_ref, validate_finite_real_slice, validate_nonneg_usize,
    validate_positive_usize, validate_scalar_f64, validate_seed,
};

fn parse_factor_method(name: &str) -> savvy::Result<FactorMethod> {
    match name.to_ascii_lowercase().as_str() {
        "ml" | "mle" => Ok(FactorMethod::Ml),
        "paf" | "pa" | "principal_axis" => Ok(FactorMethod::Paf),
        "minres" | "uls" => Ok(FactorMethod::MinRes),
        other => Err(savvy::Error::new(format!(
            "invalid factor method `{other}` (expected 'ml', 'paf', or 'minres')"
        ))),
    }
}

fn parse_factor_rotation(name: &str) -> savvy::Result<FactorRotation> {
    match name.to_ascii_lowercase().as_str() {
        "none" => Ok(FactorRotation::None),
        "varimax" => Ok(FactorRotation::Varimax),
        "promax" => Ok(FactorRotation::Promax),
        "oblimin" | "quartimin" => Ok(FactorRotation::Oblimin),
        other => Err(savvy::Error::new(format!(
            "invalid factor rotation `{other}` (expected 'none', 'varimax', 'promax', or 'oblimin')"
        ))),
    }
}

fn parse_gmm_cov_type(name: &str) -> savvy::Result<GmmCovType> {
    match name.to_ascii_lowercase().as_str() {
        "full" => Ok(GmmCovType::Full),
        "tied" => Ok(GmmCovType::Tied),
        "diag" | "diagonal" => Ok(GmmCovType::Diag),
        "spherical" => Ok(GmmCovType::Spherical),
        other => Err(savvy::Error::new(format!(
            "invalid GMM covariance type `{other}` (expected 'full', 'tied', 'diag', or 'spherical')"
        ))),
    }
}

fn manova_stat_to_r(s: &ManovaStat) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "value", OwnedRealSexp::try_from_scalar(s.value)?)?;
    out.set_name_and_value(1, "f_stat", OwnedRealSexp::try_from_scalar(s.f_stat)?)?;
    out.set_name_and_value(2, "df1", OwnedRealSexp::try_from_scalar(s.df1)?)?;
    out.set_name_and_value(3, "df2", OwnedRealSexp::try_from_scalar(s.df2)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(s.p_value)?)?;
    Ok(out.into())
}

fn hotelling_to_r(r: HotellingResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "t2_stat", OwnedRealSexp::try_from_scalar(r.t2_stat)?)?;
    out.set_name_and_value(1, "f_stat", OwnedRealSexp::try_from_scalar(r.f_stat)?)?;
    out.set_name_and_value(2, "df1", OwnedRealSexp::try_from_scalar(r.df1)?)?;
    out.set_name_and_value(3, "df2", OwnedRealSexp::try_from_scalar(r.df2)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(r.p_value)?)?;
    out.set_name_and_value(5, "mean_diff", OwnedRealSexp::try_from_slice(&r.mean_diff)?)?;
    Ok(out.into())
}

#[savvy]
struct PcaHandle {
    model: Pca,
    col_names: Vec<String>,
}

#[savvy]
impl PcaHandle {
    fn fit(
        x: RealSexp,
        center: bool,
        standardize: bool,
        zero_pad_rank_deficient: bool,
        missing: &str,
        n_components: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_pca").map_err(so_err)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let k = match n_components {
            None => None,
            Some(v) => Some(validate_positive_usize(v, "n_components")?),
        };
        let col_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
        let cfg = PcaConfig {
            n_components: k,
            center,
            standardize,
            zero_pad_rank_deficient,
            weights: typed_weights,
            missing: policy,
        };
        let model = Pca::fit_with_config(x_ref, &cfg).map_err(so_err)?;
        Ok(Self { model, col_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("PC{j}"))
            .collect();
        let sdev: Vec<f64> = self
            .model
            .explained_variance
            .iter()
            .map(|&v| v.max(0.0).sqrt())
            .collect();
        let mut out = OwnedListSexp::new(18, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_components))?,
        )?;
        out.set_name_and_value(2, "sdev", OwnedRealSexp::try_from_slice(&sdev)?)?;
        out.set_name_and_value(
            3,
            "explained_variance",
            OwnedRealSexp::try_from_slice(&self.model.explained_variance)?,
        )?;
        out.set_name_and_value(
            4,
            "explained_variance_ratio",
            OwnedRealSexp::try_from_slice(&self.model.explained_variance_ratio)?,
        )?;
        out.set_name_and_value(
            5,
            "singular_values",
            OwnedRealSexp::try_from_slice(&self.model.singular_values)?,
        )?;
        out.set_name_and_value(
            6,
            "center",
            OwnedRealSexp::try_from_slice(&self.model.mean)?,
        )?;
        out.set_name_and_value(
            7,
            "scale",
            OwnedRealSexp::try_from_slice(&self.model.scale)?,
        )?;
        out.set_name_and_value(
            8,
            "rotation",
            mat_to_r_matrix(
                self.model.components.as_ref(),
                Some(&self.col_names),
                Some(&pc_names),
            )?,
        )?;
        out.set_name_and_value(
            9,
            "scores",
            mat_to_r_matrix(self.model.scores.as_ref(), None, Some(&pc_names))?,
        )?;
        out.set_name_and_value(
            10,
            "loadings",
            mat_to_r_matrix(
                self.model.loadings.as_ref(),
                Some(&self.col_names),
                Some(&pc_names),
            )?,
        )?;
        out.set_name_and_value(11, "centered", scalar_bool(self.model.center)?)?;
        out.set_name_and_value(12, "standardized", scalar_bool(self.model.standardize)?)?;
        out.set_name_and_value(
            13,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.model.weight_kind))?,
        )?;
        out.set_name_and_value(
            14,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs_raw))?,
        )?;
        out.set_name_and_value(
            15,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_active))?,
        )?;
        out.set_name_and_value(
            16,
            "n_eff",
            OwnedRealSexp::try_from_scalar(self.model.n_eff)?,
        )?;
        match &self.model.kept_rows {
            Some(rows) => {
                let kept_1based: Vec<i32> = rows.iter().map(|&r| usize_to_i32(r + 1)).collect();
                out.set_name_and_value(
                    17,
                    "kept_rows",
                    OwnedIntegerSexp::try_from_slice(&kept_1based)?,
                )?;
            }
            None => {
                out.set_name_and_value(17, "kept_rows", NullSexp)?;
            }
        }
        Ok(out.into())
    }

    fn transform(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let scores = self.model.transform(x_ref).map_err(so_err)?;
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("PC{j}"))
            .collect();
        mat_to_r_matrix(scores.as_ref(), None, Some(&pc_names))
    }

    fn inverse_transform(&self, scores: RealSexp) -> savvy::Result<Sexp> {
        let s_ref = real_matrix_as_mat_ref(&scores, "scores")?;
        let recon = self.model.inverse_transform(s_ref).map_err(so_err)?;
        mat_to_r_matrix(recon.as_ref(), None, Some(&self.col_names))
    }
}

#[savvy]
struct FaHandle {
    model: FactorAnalysis,
    col_names: Vec<String>,
}

#[savvy]
impl FaHandle {
    fn fit(
        x: RealSexp,
        n_factors: i32,
        method: &str,
        rotation: &str,
        max_iter: i32,
        tol: f64,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let col_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
        let cfg = FactorAnalysisConfig {
            n_factors: validate_positive_usize(n_factors, "n_factors")?,
            method: parse_factor_method(method)?,
            rotation: parse_factor_rotation(rotation)?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let model = FactorAnalysis::fit_with_config(x_ref, &cfg).map_err(so_err)?;
        Ok(Self { model, col_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let f_names: Vec<String> = (1..=self.model.n_factors)
            .map(|j| format!("Factor{j}"))
            .collect();
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_factors",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_factors))?,
        )?;
        out.set_name_and_value(
            2,
            "loadings",
            mat_to_r_matrix(
                self.model.loadings.as_ref(),
                Some(&self.col_names),
                Some(&f_names),
            )?,
        )?;
        out.set_name_and_value(
            3,
            "communalities",
            OwnedRealSexp::try_from_slice(&self.model.communalities)?,
        )?;
        out.set_name_and_value(
            4,
            "uniquenesses",
            OwnedRealSexp::try_from_slice(&self.model.uniquenesses)?,
        )?;
        out.set_name_and_value(
            5,
            "ss_loadings",
            OwnedRealSexp::try_from_slice(&self.model.ss_loadings)?,
        )?;
        out.set_name_and_value(
            6,
            "proportion_var",
            OwnedRealSexp::try_from_slice(&self.model.proportion_var)?,
        )?;
        out.set_name_and_value(
            7,
            "factor_corr",
            mat_to_r_matrix(
                self.model.factor_corr.as_ref(),
                Some(&f_names),
                Some(&f_names),
            )?,
        )?;
        out.set_name_and_value(8, "converged", scalar_bool(self.model.converged)?)?;
        out.set_name_and_value(
            9,
            "p_value",
            OwnedRealSexp::try_from_scalar(self.model.p_value.unwrap_or(f64::NAN))?,
        )?;
        Ok(out.into())
    }

    fn scores(&self, x_new: RealSexp, method: &str) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let sm = match method.to_ascii_lowercase().as_str() {
            "regression" => FactorScoreMethod::Regression,
            "bartlett" => FactorScoreMethod::Bartlett,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid factor score method `{other}` (expected 'regression' or 'bartlett')"
                )));
            }
        };
        let sc = self.model.scores(x_ref, sm).map_err(so_err)?;
        let f_names: Vec<String> = (1..=self.model.n_factors)
            .map(|j| format!("Factor{j}"))
            .collect();
        mat_to_r_matrix(sc.as_ref(), None, Some(&f_names))
    }
}

#[savvy]
struct CcaHandle {
    model: Cca,
    x_names: Vec<String>,
    y_names: Vec<String>,
}

#[savvy]
impl CcaHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        reg_x: f64,
        reg_y: f64,
        n_components: Option<i32>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_ref = real_matrix_as_mat_ref(&y, "y")?;
        let k = match n_components {
            None => x_ref.ncols().min(y_ref.ncols()),
            Some(v) => validate_positive_usize(v, "n_components")?,
        };
        let rx = validate_scalar_f64(reg_x, "reg_x")?;
        let ry = validate_scalar_f64(reg_y, "reg_y")?;
        let x_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("X{j}")).collect());
        let y_names = extract_matrix_colnames(&y, y_ref.ncols())
            .unwrap_or_else(|| (1..=y_ref.ncols()).map(|j| format!("Y{j}")).collect());
        let model = Cca::fit(x_ref, y_ref, k, rx, ry).map_err(so_err)?;
        Ok(Self {
            model,
            x_names,
            y_names,
        })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let c_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("CC{j}"))
            .collect();
        let wilks_l: Vec<f64> = self
            .model
            .wilks_tests
            .iter()
            .map(|t| t.wilks_lambda)
            .collect();
        let wilks_f: Vec<f64> = self.model.wilks_tests.iter().map(|t| t.f_stat).collect();
        let wilks_p: Vec<f64> = self.model.wilks_tests.iter().map(|t| t.p_value).collect();
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "cor",
            OwnedRealSexp::try_from_slice(&self.model.correlations)?,
        )?;
        out.set_name_and_value(
            1,
            "xcoef",
            mat_to_r_matrix(
                self.model.x_weights.as_ref(),
                Some(&self.x_names),
                Some(&c_names),
            )?,
        )?;
        out.set_name_and_value(
            2,
            "ycoef",
            mat_to_r_matrix(
                self.model.y_weights.as_ref(),
                Some(&self.y_names),
                Some(&c_names),
            )?,
        )?;
        out.set_name_and_value(
            3,
            "xscores",
            mat_to_r_matrix(self.model.x_scores.as_ref(), None, Some(&c_names))?,
        )?;
        out.set_name_and_value(
            4,
            "yscores",
            mat_to_r_matrix(self.model.y_scores.as_ref(), None, Some(&c_names))?,
        )?;
        out.set_name_and_value(
            5,
            "xcenter",
            OwnedRealSexp::try_from_slice(&self.model.x_mean)?,
        )?;
        out.set_name_and_value(
            6,
            "ycenter",
            OwnedRealSexp::try_from_slice(&self.model.y_mean)?,
        )?;
        out.set_name_and_value(7, "wilks_lambda", OwnedRealSexp::try_from_slice(&wilks_l)?)?;
        out.set_name_and_value(8, "wilks_f", OwnedRealSexp::try_from_slice(&wilks_f)?)?;
        out.set_name_and_value(9, "wilks_p", OwnedRealSexp::try_from_slice(&wilks_p)?)?;
        Ok(out.into())
    }
}

#[savvy]
struct GmmHandle {
    model: GaussianMixture,
}

#[savvy]
impl GmmHandle {
    fn fit(
        x: RealSexp,
        n_components: i32,
        cov_type: &str,
        max_iter: i32,
        tol: f64,
        reg_covar: f64,
        n_init: i32,
        seed: i32,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let k = validate_positive_usize(n_components, "n_components")?;
        let ct = parse_gmm_cov_type(cov_type)?;
        let cfg = GmmConfig {
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            reg_covar: validate_scalar_f64(reg_covar, "reg_covar")?,
            n_init: validate_positive_usize(n_init, "n_init")?,
            seed: validate_seed(seed)?,
        };
        let model = GaussianMixture::fit(x_ref, k, ct, &cfg).map_err(so_err)?;
        Ok(Self { model })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(9, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_components))?,
        )?;
        out.set_name_and_value(
            2,
            "weights",
            OwnedRealSexp::try_from_slice(&self.model.weights)?,
        )?;
        out.set_name_and_value(
            3,
            "means",
            mat_to_r_matrix(self.model.means.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            4,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.model.log_likelihood)?,
        )?;
        out.set_name_and_value(5, "aic", OwnedRealSexp::try_from_scalar(self.model.aic)?)?;
        out.set_name_and_value(6, "bic", OwnedRealSexp::try_from_scalar(self.model.bic)?)?;
        out.set_name_and_value(7, "icl", OwnedRealSexp::try_from_scalar(self.model.icl)?)?;
        out.set_name_and_value(8, "converged", scalar_bool(self.model.converged)?)?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let labels = self.model.predict(x_ref).map_err(so_err)?;
        let out: Vec<i32> = labels.into_iter().map(|c| usize_to_i32(c + 1)).collect();
        Ok(OwnedIntegerSexp::try_from_slice(&out)?.into())
    }

    fn predict_proba(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        mat_to_r_matrix(probs.as_ref(), None, None)
    }

    fn score_samples(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let scores = self.model.score_samples(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&scores)?.into())
    }
}

#[savvy]
struct LdaHandle {
    model: LdaModel,
    class_labels: Vec<String>,
}

#[savvy]
impl LdaHandle {
    fn fit(
        x: RealSexp,
        y: Sexp,
        class_labels: StringSexp,
        shrinkage: Option<f64>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_ids = extract_group_ids(y, "y")?;
        let sh = match shrinkage {
            None => None,
            Some(v) => Some(validate_scalar_f64(v, "shrinkage")?),
        };
        let model = LdaModel::fit(x_ref, &y_ids, sh).map_err(so_err)?;
        let labels: Vec<String> = class_labels.iter().map(str::to_owned).collect();
        Ok(Self {
            model,
            class_labels: labels,
        })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "classes",
            OwnedStringSexp::try_from_slice(&self.class_labels)?,
        )?;
        out.set_name_and_value(
            1,
            "priors",
            OwnedRealSexp::try_from_slice(&self.model.priors)?,
        )?;
        out.set_name_and_value(
            2,
            "means",
            mat_to_r_matrix(self.model.means.as_ref(), Some(&self.class_labels), None)?,
        )?;
        out.set_name_and_value(
            3,
            "covariance",
            mat_to_r_matrix(self.model.covariance.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            4,
            "shrinkage",
            OwnedRealSexp::try_from_scalar(self.model.shrinkage)?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let idx = self.model.predict(x_ref).map_err(so_err)?;
        let labels: Vec<&str> = idx
            .iter()
            .map(|&c| self.class_labels.get(c).map_or("", String::as_str))
            .collect();
        Ok(OwnedStringSexp::try_from_slice(&labels)?.into())
    }

    fn predict_proba(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        mat_to_r_matrix(probs.as_ref(), None, Some(&self.class_labels))
    }
}

#[savvy]
struct QdaHandle {
    model: QdaModel,
    class_labels: Vec<String>,
}

#[savvy]
impl QdaHandle {
    fn fit(x: RealSexp, y: Sexp, class_labels: StringSexp, reg_param: f64) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_ids = extract_group_ids(y, "y")?;
        let reg = validate_scalar_f64(reg_param, "reg_param")?;
        let model = QdaModel::fit(x_ref, &y_ids, reg).map_err(so_err)?;
        let labels: Vec<String> = class_labels.iter().map(str::to_owned).collect();
        Ok(Self {
            model,
            class_labels: labels,
        })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "classes",
            OwnedStringSexp::try_from_slice(&self.class_labels)?,
        )?;
        out.set_name_and_value(
            1,
            "priors",
            OwnedRealSexp::try_from_slice(&self.model.priors)?,
        )?;
        out.set_name_and_value(
            2,
            "means",
            mat_to_r_matrix(self.model.means.as_ref(), Some(&self.class_labels), None)?,
        )?;
        out.set_name_and_value(
            3,
            "reg_param",
            OwnedRealSexp::try_from_scalar(self.model.reg_param)?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let idx = self.model.predict(x_ref).map_err(so_err)?;
        let labels: Vec<&str> = idx
            .iter()
            .map(|&c| self.class_labels.get(c).map_or("", String::as_str))
            .collect();
        Ok(OwnedStringSexp::try_from_slice(&labels)?.into())
    }

    fn predict_proba(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let probs = self.model.predict_proba(x_ref).map_err(so_err)?;
        mat_to_r_matrix(probs.as_ref(), None, Some(&self.class_labels))
    }
}

#[savvy]
struct PlsHandle {
    model: PlsRegression,
}

#[savvy]
impl PlsHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        n_components: i32,
        scale: bool,
        max_iter: i32,
        tol: f64,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_ref = real_matrix_as_mat_ref(&y, "y")?;
        let k = validate_positive_usize(n_components, "n_components")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let t = validate_scalar_f64(tol, "tol")?;
        let model = PlsRegression::fit(x_ref, y_ref, k, scale, mi, t).map_err(so_err)?;
        Ok(Self { model })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(7, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_components))?,
        )?;
        out.set_name_and_value(
            2,
            "coef",
            mat_to_r_matrix(self.model.coef.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            3,
            "intercept",
            OwnedRealSexp::try_from_slice(&self.model.intercept)?,
        )?;
        out.set_name_and_value(
            4,
            "x_scores",
            mat_to_r_matrix(self.model.x_scores.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            5,
            "x_loadings",
            mat_to_r_matrix(self.model.x_loadings.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            6,
            "x_weights",
            mat_to_r_matrix(self.model.x_weights.as_ref(), None, None)?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let pred = self.model.predict(x_ref).map_err(so_err)?;
        mat_to_r_matrix(pred.as_ref(), None, None)
    }

    fn transform(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let sc = self.model.transform(x_ref).map_err(so_err)?;
        mat_to_r_matrix(sc.as_ref(), None, None)
    }

    fn transform_y(&self, y_new: RealSexp) -> savvy::Result<Sexp> {
        let y_ref = real_matrix_as_mat_ref(&y_new, "y_new")?;
        let sc = self.model.transform_y(y_ref).map_err(so_err)?;
        mat_to_r_matrix(sc.as_ref(), None, None)
    }
}

#[savvy]
fn rs_multivar_manova(y: RealSexp, groups: Sexp) -> savvy::Result<Sexp> {
    let y_ref = real_matrix_as_mat_ref(&y, "y")?;
    let grp = extract_group_ids(groups, "groups")?;
    let res = manova(y_ref, &grp).map_err(so_err)?;
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        1,
        "n_vars",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_vars))?,
    )?;
    out.set_name_and_value(
        2,
        "n_groups",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_groups))?,
    )?;
    out.set_name_and_value(
        3,
        "df_hypothesis",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df_hypothesis))?,
    )?;
    out.set_name_and_value(
        4,
        "df_error",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df_error))?,
    )?;
    out.set_name_and_value(
        5,
        "eigenvalues",
        OwnedRealSexp::try_from_slice(&res.eigenvalues)?,
    )?;
    out.set_name_and_value(6, "pillai", manova_stat_to_r(&res.pillai)?)?;
    out.set_name_and_value(7, "wilks", manova_stat_to_r(&res.wilks)?)?;
    out.set_name_and_value(
        8,
        "hotelling_lawley",
        manova_stat_to_r(&res.hotelling_lawley)?,
    )?;
    out.set_name_and_value(9, "roy", manova_stat_to_r(&res.roy)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_hotelling_t2_1samp(x: RealSexp, mu0: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let mu = validate_finite_real_slice("mu0", mu0.as_slice())?;
    let res = hotelling_t2_1samp(x_ref, mu).map_err(so_err)?;
    hotelling_to_r(res)
}

#[savvy]
fn rs_multivar_hotelling_t2_2samp(x1: RealSexp, x2: RealSexp) -> savvy::Result<Sexp> {
    let x1_ref = real_matrix_as_mat_ref(&x1, "x1")?;
    let x2_ref = real_matrix_as_mat_ref(&x2, "x2")?;
    let res = hotelling_t2_2samp(x1_ref, x2_ref).map_err(so_err)?;
    hotelling_to_r(res)
}

#[savvy]
fn rs_multivar_fast_ica(
    x: RealSexp,
    algorithm: &str,
    fun: &str,
    max_iter: i32,
    tol: f64,
    seed: i32,
    n_components: Option<i32>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let k = match n_components {
        None => None,
        Some(v) => Some(validate_positive_usize(v, "n_components")?),
    };
    let alg = match algorithm.to_ascii_lowercase().as_str() {
        "parallel" => IcaAlgorithm::Parallel,
        "deflation" => IcaAlgorithm::Deflation,
        other => {
            return Err(savvy::Error::new(format!(
                "invalid FastICA algorithm `{other}` (expected 'parallel' or 'deflation')"
            )));
        }
    };
    let f = match fun.to_ascii_lowercase().as_str() {
        "logcosh" => IcaFun::Logcosh,
        "exp" => IcaFun::Exp,
        "cube" => IcaFun::Cube,
        other => {
            return Err(savvy::Error::new(format!(
                "invalid FastICA contrast `{other}` (expected 'logcosh', 'exp', or 'cube')"
            )));
        }
    };
    let cfg = FastIcaConfig {
        n_components: k,
        algorithm: alg,
        fun: f,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        seed: validate_seed(seed)?,
        ..FastIcaConfig::default()
    };
    let model = FastIca::fit(x_ref, &cfg).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "sources",
        mat_to_r_matrix(model.sources.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "mixing",
        mat_to_r_matrix(model.mixing.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "components",
        mat_to_r_matrix(model.components.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        3,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(model.iterations))?,
    )?;
    out.set_name_and_value(4, "converged", scalar_bool(model.converged)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_ledoit_wolf(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let res = ledoit_wolf_cov(x_ref).map_err(so_err)?;
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(
        0,
        "covariance",
        mat_to_r_matrix(res.covariance.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "shrinkage",
        OwnedRealSexp::try_from_scalar(res.shrinkage)?,
    )?;
    out.set_name_and_value(
        2,
        "target_scale",
        OwnedRealSexp::try_from_scalar(res.target_scale)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_graphical_lasso(
    sample_cov: RealSexp,
    alpha: f64,
    tol: f64,
    max_iter: i32,
) -> savvy::Result<Sexp> {
    let s_ref = real_matrix_as_mat_ref(&sample_cov, "sample_cov")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let res = graphical_lasso(s_ref, a, t, mi).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "covariance",
        mat_to_r_matrix(res.covariance.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "precision",
        mat_to_r_matrix(res.precision.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(2, "dual_gap", OwnedRealSexp::try_from_scalar(res.dual_gap)?)?;
    out.set_name_and_value(
        3,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(4, "converged", scalar_bool(res.converged)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_mardia_test(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let res = mardia_normality_test(x_ref).map_err(so_err)?;
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "skewness", OwnedRealSexp::try_from_scalar(res.skewness)?)?;
    out.set_name_and_value(
        1,
        "skewness_df",
        OwnedRealSexp::try_from_scalar(res.skewness_df)?,
    )?;
    out.set_name_and_value(
        2,
        "skewness_p_value",
        OwnedRealSexp::try_from_scalar(res.skewness_p_value)?,
    )?;
    out.set_name_and_value(3, "kurtosis", OwnedRealSexp::try_from_scalar(res.kurtosis)?)?;
    out.set_name_and_value(
        4,
        "kurtosis_z",
        OwnedRealSexp::try_from_scalar(res.kurtosis_z)?,
    )?;
    out.set_name_and_value(
        5,
        "kurtosis_p_value",
        OwnedRealSexp::try_from_scalar(res.kurtosis_p_value)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_box_m(groups_list: ListSexp) -> savvy::Result<Sexp> {
    let mut mats = Vec::with_capacity(groups_list.len());
    for (idx, (_, sexp)) in groups_list.iter().enumerate() {
        let r = RealSexp::try_from(sexp)?;
        let mat_ref = real_matrix_as_mat_ref(&r, &format!("groups[[{}]]", idx + 1))?;
        mats.push(mat_ref.to_owned_mat());
    }
    let refs: Vec<so_linalg::MatRef<'_, f64>> = mats.iter().map(|m| m.as_ref()).collect();
    let res = box_m_test(&refs).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "m_stat", OwnedRealSexp::try_from_scalar(res.m_stat)?)?;
    out.set_name_and_value(1, "df", OwnedRealSexp::try_from_scalar(res.df)?)?;
    out.set_name_and_value(2, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(3, "f_stat", OwnedRealSexp::try_from_scalar(res.f_stat)?)?;
    out.set_name_and_value(
        4,
        "f_p_value",
        OwnedRealSexp::try_from_scalar(res.f_p_value)?,
    )?;
    Ok(out.into())
}

fn parse_sem_estimator(name: &str) -> savvy::Result<SemEstimator> {
    match name.to_ascii_lowercase().as_str() {
        "ml" | "mle" => Ok(SemEstimator::Ml),
        "gls" => Ok(SemEstimator::Gls),
        "uls" => Ok(SemEstimator::Uls),
        "dwls" | "wlsmv" => Ok(SemEstimator::Dwls),
        other => Err(savvy::Error::new(format!(
            "invalid SEM estimator `{other}` (expected 'ml', 'gls', 'uls', or 'dwls')"
        ))),
    }
}

fn parse_sem_se_kind(name: &str) -> savvy::Result<SemSeKind> {
    match name.to_ascii_lowercase().as_str() {
        "expected" | "standard" => Ok(SemSeKind::Expected),
        "observed" => Ok(SemSeKind::Observed),
        "robust" | "satorra_bentler" | "mlm" => Ok(SemSeKind::Robust),
        other => Err(savvy::Error::new(format!(
            "invalid SEM SE method `{other}` (expected 'expected', 'observed', or 'robust')"
        ))),
    }
}

#[savvy]
fn rs_multivar_sem(
    syntax: &str,
    data: RealSexp,
    col_names: StringSexp,
    estimator: &str,
    se: &str,
    std_lv: bool,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&data, "data")?;
    let names: Vec<&str> = col_names.iter().collect();
    let spec = SemModelSpec::parse(syntax).map_err(so_err)?;
    let cfg = SemConfig {
        estimator: parse_sem_estimator(estimator)?,
        se_kind: parse_sem_se_kind(se)?,
        std_lv,
        ..SemConfig::default()
    };
    let fit = SemModel::fit(&spec, x_ref, &names, &cfg).map_err(so_err)?;
    let lhs: Vec<String> = fit.params.iter().map(|p| p.lhs.clone()).collect();
    let op: Vec<String> = fit.params.iter().map(|p| format!("{:?}", p.op)).collect();
    let rhs: Vec<String> = fit.params.iter().map(|p| p.rhs.clone()).collect();
    let est: Vec<f64> = fit.params.iter().map(|p| p.estimate).collect();
    let se_vals: Vec<f64> = fit.params.iter().map(|p| p.std_error).collect();
    let z: Vec<f64> = fit.params.iter().map(|p| p.z_value).collect();
    let pval: Vec<f64> = fit.params.iter().map(|p| p.p_value).collect();
    let std_all: Vec<f64> = fit.params.iter().map(|p| p.std_all).collect();

    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(0, "lhs", OwnedStringSexp::try_from_slice(&lhs)?)?;
    out.set_name_and_value(1, "op", OwnedStringSexp::try_from_slice(&op)?)?;
    out.set_name_and_value(2, "rhs", OwnedStringSexp::try_from_slice(&rhs)?)?;
    out.set_name_and_value(3, "estimate", OwnedRealSexp::try_from_slice(&est)?)?;
    out.set_name_and_value(4, "std_error", OwnedRealSexp::try_from_slice(&se_vals)?)?;
    out.set_name_and_value(5, "z_value", OwnedRealSexp::try_from_slice(&z)?)?;
    out.set_name_and_value(6, "p_value", OwnedRealSexp::try_from_slice(&pval)?)?;
    out.set_name_and_value(7, "std_all", OwnedRealSexp::try_from_slice(&std_all)?)?;
    out.set_name_and_value(
        8,
        "chisq",
        OwnedRealSexp::try_from_scalar(fit.fit_indices.chi2)?,
    )?;
    out.set_name_and_value(
        9,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.fit_indices.df))?,
    )?;
    out.set_name_and_value(
        10,
        "cfi",
        OwnedRealSexp::try_from_scalar(fit.fit_indices.cfi)?,
    )?;
    out.set_name_and_value(
        11,
        "tli",
        OwnedRealSexp::try_from_scalar(fit.fit_indices.tli)?,
    )?;
    out.set_name_and_value(
        12,
        "rmsea",
        OwnedRealSexp::try_from_scalar(fit.fit_indices.rmsea)?,
    )?;
    out.set_name_and_value(
        13,
        "srmr",
        OwnedRealSexp::try_from_scalar(fit.fit_indices.srmr)?,
    )?;
    out.set_name_and_value(
        14,
        "aic",
        OwnedRealSexp::try_from_scalar(fit.fit_indices.aic)?,
    )?;
    out.set_name_and_value(
        15,
        "bic",
        OwnedRealSexp::try_from_scalar(fit.fit_indices.bic)?,
    )?;
    match fit.fit_indices.sb_scaling_factor {
        Some(v) => {
            out.set_name_and_value(16, "sb_scaling_factor", OwnedRealSexp::try_from_scalar(v)?)?
        }
        None => out.set_name_and_value(16, "sb_scaling_factor", NullSexp)?,
    }
    match fit.fit_indices.sb_chi2 {
        Some(v) => out.set_name_and_value(17, "sb_chi2", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(17, "sb_chi2", NullSexp)?,
    }
    match fit.fit_indices.sb_p_value {
        Some(v) => out.set_name_and_value(18, "sb_p_value", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(18, "sb_p_value", NullSexp)?,
    }
    out.set_name_and_value(19, "converged", scalar_bool(fit.converged)?)?;
    Ok(out.into())
}

// ============================================================================
// Phase 2 Additions: PCA Variants, Copulas, EVT, Henze-Zirkler & Covariance
// ============================================================================

fn real_matrix_allow_nan_as_mat(x: &RealSexp, name: &str) -> savvy::Result<Mat<f64>> {
    let dim = x.get_dim().ok_or_else(|| {
        savvy::Error::new(format!(
            "`{name}` must be a 2D numeric matrix with a `dim` attribute"
        ))
    })?;
    if dim.len() != 2 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a 2D matrix, got {}-dimensional array",
            dim.len()
        )));
    }
    let nrow = validate_positive_usize(dim[0], &format!("{name} nrow"))?;
    let ncol = validate_positive_usize(dim[1], &format!("{name} ncol"))?;
    let vals = process_real_slice(name, x.as_slice(), MissingPolicy::Propagate)?;
    if vals.len() != nrow.saturating_mul(ncol) {
        return Err(savvy::Error::new(format!(
            "`{name}` length ({}) does not match dim ({nrow}, {ncol})",
            vals.len()
        )));
    }
    Ok(Mat::from_fn(nrow, ncol, |i, j| vals[j * nrow + i]))
}

fn shrinkage_cov_to_r(res: ShrinkageCovResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(
        0,
        "covariance",
        mat_to_r_matrix(res.covariance.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "shrinkage",
        OwnedRealSexp::try_from_scalar(res.shrinkage)?,
    )?;
    out.set_name_and_value(
        2,
        "target_scale",
        OwnedRealSexp::try_from_scalar(res.target_scale)?,
    )?;
    Ok(out.into())
}

fn parse_low_overlap_policy(name: &str) -> savvy::Result<LowOverlapPolicy> {
    match name.to_ascii_lowercase().as_str() {
        "error" | "raise" => Ok(LowOverlapPolicy::Error),
        "zero_off_diag" | "zero-off-diag" | "zero" => Ok(LowOverlapPolicy::ZeroOffDiag),
        other => Err(savvy::Error::new(format!(
            "invalid low_overlap policy `{other}` (expected 'error' or 'zero_off_diag')"
        ))),
    }
}

fn parse_bivar_copula_family(name: &str) -> savvy::Result<BivariateCopulaFamily> {
    match name.to_ascii_lowercase().as_str() {
        "independence" | "indep" => Ok(BivariateCopulaFamily::Independence),
        "gaussian" | "normal" => Ok(BivariateCopulaFamily::Gaussian),
        "student_t" | "student-t" | "t" => Ok(BivariateCopulaFamily::StudentT),
        "clayton" => Ok(BivariateCopulaFamily::Clayton),
        "gumbel" => Ok(BivariateCopulaFamily::Gumbel),
        "frank" => Ok(BivariateCopulaFamily::Frank),
        "joe" => Ok(BivariateCopulaFamily::Joe),
        other => Err(savvy::Error::new(format!(
            "invalid bivariate copula family `{other}` (expected 'independence', 'gaussian', 'student_t', 'clayton', 'gumbel', 'frank', or 'joe')"
        ))),
    }
}

fn parse_vine_structure(name: &str) -> savvy::Result<VineStructure> {
    match name.to_ascii_lowercase().as_str() {
        "cvine" | "c_vine" | "c-vine" | "canonical" => Ok(VineStructure::CVine),
        "dvine" | "d_vine" | "d-vine" | "drawable" => Ok(VineStructure::DVine),
        "rvine" | "r_vine" | "r-vine" | "regular" => Ok(VineStructure::RVine),
        other => Err(savvy::Error::new(format!(
            "invalid vine structure `{other}` (expected 'cvine', 'dvine', or 'rvine')"
        ))),
    }
}

fn vine_structure_str(s: VineStructure) -> &'static str {
    match s {
        VineStructure::CVine => "cvine",
        VineStructure::DVine => "dvine",
        VineStructure::RVine => "rvine",
    }
}

fn parse_vine_criterion(name: &str) -> savvy::Result<VineCriterion> {
    match name.to_ascii_lowercase().as_str() {
        "aic" => Ok(VineCriterion::Aic),
        "bic" => Ok(VineCriterion::Bic),
        other => Err(savvy::Error::new(format!(
            "invalid vine criterion `{other}` (expected 'aic' or 'bic')"
        ))),
    }
}

fn vine_criterion_str(c: VineCriterion) -> &'static str {
    match c {
        VineCriterion::Aic => "aic",
        VineCriterion::Bic => "bic",
    }
}

fn parse_evt_method(name: &str) -> savvy::Result<EvtMethod> {
    match name.to_ascii_lowercase().as_str() {
        "mle" | "ml" => Ok(EvtMethod::Mle),
        "pwm" | "lmom" | "l_moments" => Ok(EvtMethod::Pwm),
        "mom" | "moments" => Ok(EvtMethod::Mom),
        other => Err(savvy::Error::new(format!(
            "invalid EVT method `{other}` (expected 'mle', 'pwm', or 'mom')"
        ))),
    }
}

fn evt_method_str(m: EvtMethod) -> &'static str {
    match m {
        EvtMethod::Mle => "mle",
        EvtMethod::Pwm => "pwm",
        EvtMethod::Mom => "mom",
    }
}

fn build_bivariate_copula(
    family: &str,
    theta: Option<f64>,
    rho: Option<f64>,
    df: Option<f64>,
) -> savvy::Result<BivariateCopula> {
    let fam = parse_bivar_copula_family(family)?;
    let cop = match fam {
        BivariateCopulaFamily::Independence => BivariateCopula::Independence,
        BivariateCopulaFamily::Gaussian => {
            let r = rho
                .or(theta)
                .ok_or_else(|| savvy::Error::new("Gaussian copula requires `rho`"))?;
            BivariateCopula::Gaussian {
                rho: validate_scalar_f64(r, "rho")?,
            }
        }
        BivariateCopulaFamily::StudentT => {
            let r = rho
                .or(theta)
                .ok_or_else(|| savvy::Error::new("StudentT copula requires `rho` and `df`"))?;
            let nu = df.ok_or_else(|| savvy::Error::new("StudentT copula requires `df`"))?;
            BivariateCopula::StudentT {
                rho: validate_scalar_f64(r, "rho")?,
                df: validate_scalar_f64(nu, "df")?,
            }
        }
        BivariateCopulaFamily::Clayton => {
            let t = theta.ok_or_else(|| savvy::Error::new("Clayton copula requires `theta`"))?;
            BivariateCopula::Clayton {
                theta: validate_scalar_f64(t, "theta")?,
            }
        }
        BivariateCopulaFamily::Gumbel => {
            let t = theta.ok_or_else(|| savvy::Error::new("Gumbel copula requires `theta`"))?;
            BivariateCopula::Gumbel {
                theta: validate_scalar_f64(t, "theta")?,
            }
        }
        BivariateCopulaFamily::Frank => {
            let t = theta.ok_or_else(|| savvy::Error::new("Frank copula requires `theta`"))?;
            BivariateCopula::Frank {
                theta: validate_scalar_f64(t, "theta")?,
            }
        }
        BivariateCopulaFamily::Joe => {
            let t = theta.ok_or_else(|| savvy::Error::new("Joe copula requires `theta`"))?;
            BivariateCopula::Joe {
                theta: validate_scalar_f64(t, "theta")?,
            }
        }
    };
    cop.validate().map_err(so_err)?;
    Ok(cop)
}

fn bivariate_copula_params(
    cop: &BivariateCopula,
) -> (&'static str, Option<f64>, Option<f64>, Option<f64>) {
    match *cop {
        BivariateCopula::Independence => ("independence", None, None, None),
        BivariateCopula::Gaussian { rho } => ("gaussian", Some(rho), None, None),
        BivariateCopula::StudentT { rho, df } => ("student_t", Some(rho), Some(df), None),
        BivariateCopula::Clayton { theta } => ("clayton", None, None, Some(theta)),
        BivariateCopula::Gumbel { theta } => ("gumbel", None, None, Some(theta)),
        BivariateCopula::Frank { theta } => ("frank", None, None, Some(theta)),
        BivariateCopula::Joe { theta } => ("joe", None, None, Some(theta)),
    }
}

fn bivariate_copula_details_to_r(cop: &BivariateCopula) -> savvy::Result<Sexp> {
    let (fam, rho, df, theta) = bivariate_copula_params(cop);
    let tau = cop.kendall_tau().map_err(so_err)?;
    let (td_low, td_high) = cop.tail_dependence().map_err(so_err)?;
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "family", OwnedStringSexp::try_from_scalar(fam)?)?;
    match rho {
        Some(v) => out.set_name_and_value(1, "rho", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(1, "rho", NullSexp)?,
    }
    match df {
        Some(v) => out.set_name_and_value(2, "df", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(2, "df", NullSexp)?,
    }
    match theta {
        Some(v) => out.set_name_and_value(3, "theta", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(3, "theta", NullSexp)?,
    }
    out.set_name_and_value(4, "kendall_tau", OwnedRealSexp::try_from_scalar(tau)?)?;
    out.set_name_and_value(5, "tail_dep_lower", OwnedRealSexp::try_from_scalar(td_low)?)?;
    out.set_name_and_value(
        6,
        "tail_dep_upper",
        OwnedRealSexp::try_from_scalar(td_high)?,
    )?;
    Ok(out.into())
}

fn return_level_to_r(rl: ReturnLevelResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "return_period",
        OwnedRealSexp::try_from_scalar(rl.return_period)?,
    )?;
    out.set_name_and_value(1, "level", OwnedRealSexp::try_from_scalar(rl.level)?)?;
    out.set_name_and_value(
        2,
        "std_error",
        OwnedRealSexp::try_from_scalar(rl.std_error)?,
    )?;
    out.set_name_and_value(3, "ci_lower", OwnedRealSexp::try_from_scalar(rl.ci_lower)?)?;
    out.set_name_and_value(4, "ci_upper", OwnedRealSexp::try_from_scalar(rl.ci_upper)?)?;
    out.set_name_and_value(5, "alpha", OwnedRealSexp::try_from_scalar(rl.alpha)?)?;
    Ok(out.into())
}

fn tail_index_to_r(ti: TailIndexEstimate) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "k",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(ti.k))?,
    )?;
    out.set_name_and_value(1, "gamma", OwnedRealSexp::try_from_scalar(ti.gamma)?)?;
    match ti.tail_alpha {
        Some(v) => out.set_name_and_value(2, "tail_alpha", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(2, "tail_alpha", NullSexp)?,
    }
    out.set_name_and_value(
        3,
        "std_error",
        OwnedRealSexp::try_from_scalar(ti.std_error)?,
    )?;
    out.set_name_and_value(4, "ci_lower", OwnedRealSexp::try_from_scalar(ti.ci_lower)?)?;
    out.set_name_and_value(5, "ci_upper", OwnedRealSexp::try_from_scalar(ti.ci_upper)?)?;
    Ok(out.into())
}

// --- PCA Variants: RandomizedPca, ProbabilisticPca, SparsePca ---

#[savvy]
struct RandomizedPcaHandle {
    model: RandomizedPca,
    col_names: Vec<String>,
}

#[savvy]
impl RandomizedPcaHandle {
    fn fit(
        x: RealSexp,
        n_components: i32,
        n_oversamples: i32,
        n_power_iter: i32,
        seed: i32,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let k = validate_positive_usize(n_components, "n_components")?;
        let ov = validate_nonneg_usize(n_oversamples, "n_oversamples")?;
        let pi = validate_nonneg_usize(n_power_iter, "n_power_iter")?;
        let seed_u = validate_seed(seed)?;
        let col_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
        let model = RandomizedPca::fit(x_ref, k, ov, pi, seed_u).map_err(so_err)?;
        Ok(Self { model, col_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("PC{j}"))
            .collect();
        let sdev: Vec<f64> = self
            .model
            .explained_variance
            .iter()
            .map(|&v| v.max(0.0).sqrt())
            .collect();
        let mut out = OwnedListSexp::new(11, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_components))?,
        )?;
        out.set_name_and_value(2, "sdev", OwnedRealSexp::try_from_slice(&sdev)?)?;
        out.set_name_and_value(
            3,
            "explained_variance",
            OwnedRealSexp::try_from_slice(&self.model.explained_variance)?,
        )?;
        out.set_name_and_value(
            4,
            "explained_variance_ratio",
            OwnedRealSexp::try_from_slice(&self.model.explained_variance_ratio)?,
        )?;
        out.set_name_and_value(
            5,
            "singular_values",
            OwnedRealSexp::try_from_slice(&self.model.singular_values)?,
        )?;
        out.set_name_and_value(
            6,
            "total_variance",
            OwnedRealSexp::try_from_scalar(self.model.total_variance)?,
        )?;
        out.set_name_and_value(
            7,
            "center",
            OwnedRealSexp::try_from_slice(&self.model.mean)?,
        )?;
        out.set_name_and_value(
            8,
            "rotation",
            mat_to_r_matrix(
                self.model.components.as_ref(),
                Some(&self.col_names),
                Some(&pc_names),
            )?,
        )?;
        out.set_name_and_value(
            9,
            "scores",
            mat_to_r_matrix(self.model.scores.as_ref(), None, Some(&pc_names))?,
        )?;
        out.set_name_and_value(
            10,
            "loadings",
            mat_to_r_matrix(
                self.model.loadings.as_ref(),
                Some(&self.col_names),
                Some(&pc_names),
            )?,
        )?;
        Ok(out.into())
    }

    fn transform(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let scores = self.model.transform(x_ref).map_err(so_err)?;
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("PC{j}"))
            .collect();
        mat_to_r_matrix(scores.as_ref(), None, Some(&pc_names))
    }

    fn inverse_transform(&self, scores: RealSexp) -> savvy::Result<Sexp> {
        let sc_ref = real_matrix_as_mat_ref(&scores, "scores")?;
        let recon = self.model.inverse_transform(sc_ref).map_err(so_err)?;
        mat_to_r_matrix(recon.as_ref(), None, Some(&self.col_names))
    }
}

#[savvy]
struct ProbabilisticPcaHandle {
    model: ProbabilisticPca,
    col_names: Vec<String>,
}

#[savvy]
impl ProbabilisticPcaHandle {
    fn fit(x: RealSexp, n_components: i32) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let k = validate_positive_usize(n_components, "n_components")?;
        let col_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
        let model = ProbabilisticPca::fit(x_ref, k).map_err(so_err)?;
        Ok(Self { model, col_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("PC{j}"))
            .collect();
        let mut out = OwnedListSexp::new(9, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_components))?,
        )?;
        out.set_name_and_value(2, "mean", OwnedRealSexp::try_from_slice(&self.model.mean)?)?;
        out.set_name_and_value(
            3,
            "w_loadings",
            mat_to_r_matrix(
                self.model.w_loadings.as_ref(),
                Some(&self.col_names),
                Some(&pc_names),
            )?,
        )?;
        out.set_name_and_value(
            4,
            "noise_variance",
            OwnedRealSexp::try_from_scalar(self.model.noise_variance)?,
        )?;
        out.set_name_and_value(
            5,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.model.log_likelihood)?,
        )?;
        out.set_name_and_value(6, "aic", OwnedRealSexp::try_from_scalar(self.model.aic)?)?;
        out.set_name_and_value(7, "bic", OwnedRealSexp::try_from_scalar(self.model.bic)?)?;
        out.set_name_and_value(
            8,
            "scores",
            mat_to_r_matrix(self.model.scores.as_ref(), None, Some(&pc_names))?,
        )?;
        Ok(out.into())
    }

    fn covariance(&self) -> savvy::Result<Sexp> {
        let cov = self.model.covariance().map_err(so_err)?;
        mat_to_r_matrix(cov.as_ref(), Some(&self.col_names), Some(&self.col_names))
    }

    fn transform(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let sc = self.model.transform(x_ref).map_err(so_err)?;
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("PC{j}"))
            .collect();
        mat_to_r_matrix(sc.as_ref(), None, Some(&pc_names))
    }
}

#[savvy]
struct SparsePcaHandle {
    model: SparsePca,
    col_names: Vec<String>,
}

#[savvy]
impl SparsePcaHandle {
    fn fit(
        x: RealSexp,
        n_components: i32,
        alpha: f64,
        max_iter: i32,
        tol: Option<f64>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let k = validate_positive_usize(n_components, "n_components")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let col_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
        let model = match tol {
            None => SparsePca::fit(x_ref, k, a, mi).map_err(so_err)?,
            Some(t) => {
                let tv = validate_scalar_f64(t, "tol")?;
                SparsePca::fit_with_tol(x_ref, k, a, mi, tv).map_err(so_err)?
            }
        };
        Ok(Self { model, col_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("SPC{j}"))
            .collect();
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_components))?,
        )?;
        out.set_name_and_value(
            2,
            "alpha",
            OwnedRealSexp::try_from_scalar(self.model.alpha)?,
        )?;
        out.set_name_and_value(3, "mean", OwnedRealSexp::try_from_slice(&self.model.mean)?)?;
        out.set_name_and_value(
            4,
            "components",
            mat_to_r_matrix(
                self.model.components.as_ref(),
                Some(&self.col_names),
                Some(&pc_names),
            )?,
        )?;
        out.set_name_and_value(
            5,
            "scores",
            mat_to_r_matrix(self.model.scores.as_ref(), None, Some(&pc_names))?,
        )?;
        out.set_name_and_value(
            6,
            "adjusted_explained_variance",
            OwnedRealSexp::try_from_slice(&self.model.adjusted_explained_variance)?,
        )?;
        out.set_name_and_value(
            7,
            "explained_variance_ratio",
            OwnedRealSexp::try_from_slice(&self.model.explained_variance_ratio)?,
        )?;
        out.set_name_and_value(
            8,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.iterations))?,
        )?;
        out.set_name_and_value(9, "converged", scalar_bool(self.model.converged)?)?;
        Ok(out.into())
    }

    fn transform(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let sc = self.model.transform(x_ref).map_err(so_err)?;
        let pc_names: Vec<String> = (1..=self.model.n_components)
            .map(|j| format!("SPC{j}"))
            .collect();
        mat_to_r_matrix(sc.as_ref(), None, Some(&pc_names))
    }
}

// --- Copulas: pseudo_observations, BivariateCopula, GaussianCopula, StudentTCopula, VineCopula ---

#[savvy]
fn rs_multivar_pseudo_observations(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let col_names = extract_matrix_colnames(&x, x_ref.ncols());
    let u = pseudo_observations(x_ref).map_err(so_err)?;
    mat_to_r_matrix(u.as_ref(), None, col_names.as_deref())
}

#[savvy]
struct BivariateCopulaHandle {
    copula: BivariateCopula,
}

#[savvy]
impl BivariateCopulaHandle {
    fn new_copula(
        family: &str,
        theta: Option<f64>,
        rho: Option<f64>,
        df: Option<f64>,
    ) -> savvy::Result<Self> {
        let copula = build_bivariate_copula(family, theta, rho, df)?;
        Ok(Self { copula })
    }

    fn fit(u: RealSexp, v: RealSexp, family: &str, method: &str) -> savvy::Result<Self> {
        let u_s = validate_finite_real_slice("u", u.as_slice())?;
        let v_s = validate_finite_real_slice("v", v.as_slice())?;
        let fam = parse_bivar_copula_family(family)?;
        let copula = match method.to_ascii_lowercase().as_str() {
            "mle" | "ml" => BivariateCopula::fit_mle(fam, u_s, v_s).map_err(so_err)?,
            "itau" | "tau" | "kendall" => {
                BivariateCopula::fit_itau(fam, u_s, v_s).map_err(so_err)?
            }
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid bivariate copula fitting method `{other}` (expected 'mle' or 'itau')"
                )));
            }
        };
        Ok(Self { copula })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        bivariate_copula_details_to_r(&self.copula)
    }

    fn log_pdf(&self, u: RealSexp, v: RealSexp) -> savvy::Result<Sexp> {
        let u_s = validate_finite_real_slice("u", u.as_slice())?;
        let v_s = validate_finite_real_slice("v", v.as_slice())?;
        if u_s.len() != v_s.len() {
            return Err(savvy::Error::new(format!(
                "`u` length ({}) does not match `v` ({})",
                u_s.len(),
                v_s.len()
            )));
        }
        let mut out = Vec::with_capacity(u_s.len());
        for (&ui, &vi) in u_s.iter().zip(v_s.iter()) {
            out.push(self.copula.log_pdf(ui, vi).map_err(so_err)?);
        }
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn pdf(&self, u: RealSexp, v: RealSexp) -> savvy::Result<Sexp> {
        let u_s = validate_finite_real_slice("u", u.as_slice())?;
        let v_s = validate_finite_real_slice("v", v.as_slice())?;
        if u_s.len() != v_s.len() {
            return Err(savvy::Error::new(format!(
                "`u` length ({}) does not match `v` ({})",
                u_s.len(),
                v_s.len()
            )));
        }
        let mut out = Vec::with_capacity(u_s.len());
        for (&ui, &vi) in u_s.iter().zip(v_s.iter()) {
            out.push(self.copula.pdf(ui, vi).map_err(so_err)?);
        }
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn cdf(&self, u: RealSexp, v: RealSexp) -> savvy::Result<Sexp> {
        let u_s = validate_finite_real_slice("u", u.as_slice())?;
        let v_s = validate_finite_real_slice("v", v.as_slice())?;
        if u_s.len() != v_s.len() {
            return Err(savvy::Error::new(format!(
                "`u` length ({}) does not match `v` ({})",
                u_s.len(),
                v_s.len()
            )));
        }
        let mut out = Vec::with_capacity(u_s.len());
        for (&ui, &vi) in u_s.iter().zip(v_s.iter()) {
            out.push(self.copula.cdf(ui, vi).map_err(so_err)?);
        }
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn h_func(&self, u: RealSexp, v: RealSexp) -> savvy::Result<Sexp> {
        let u_s = validate_finite_real_slice("u", u.as_slice())?;
        let v_s = validate_finite_real_slice("v", v.as_slice())?;
        if u_s.len() != v_s.len() {
            return Err(savvy::Error::new(format!(
                "`u` length ({}) does not match `v` ({})",
                u_s.len(),
                v_s.len()
            )));
        }
        let mut out = Vec::with_capacity(u_s.len());
        for (&ui, &vi) in u_s.iter().zip(v_s.iter()) {
            out.push(self.copula.h_func(ui, vi).map_err(so_err)?);
        }
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn h_inv(&self, p: RealSexp, v: RealSexp) -> savvy::Result<Sexp> {
        let p_s = validate_finite_real_slice("p", p.as_slice())?;
        let v_s = validate_finite_real_slice("v", v.as_slice())?;
        if p_s.len() != v_s.len() {
            return Err(savvy::Error::new(format!(
                "`p` length ({}) does not match `v` ({})",
                p_s.len(),
                v_s.len()
            )));
        }
        let mut out = Vec::with_capacity(p_s.len());
        for (&pi, &vi) in p_s.iter().zip(v_s.iter()) {
            out.push(self.copula.h_inv(pi, vi).map_err(so_err)?);
        }
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn total_log_likelihood(&self, u: RealSexp, v: RealSexp) -> savvy::Result<Sexp> {
        let u_s = validate_finite_real_slice("u", u.as_slice())?;
        let v_s = validate_finite_real_slice("v", v.as_slice())?;
        let ll = self.copula.total_log_likelihood(u_s, v_s).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(ll)?.into())
    }

    fn sample(&self, n: i32, seed: i32) -> savvy::Result<Sexp> {
        let n_u = validate_positive_usize(n, "n")?;
        let mut rng = SoRng::seed(validate_seed(seed)?);
        let pairs = self.copula.sample(n_u, &mut rng).map_err(so_err)?;
        let mat = Mat::from_fn(n_u, 2, |i, j| if j == 0 { pairs[i].0 } else { pairs[i].1 });
        let cols = vec!["u".to_owned(), "v".to_owned()];
        mat_to_r_matrix(mat.as_ref(), None, Some(&cols))
    }
}

#[savvy]
struct GaussianCopulaHandle {
    copula: GaussianCopula,
}

#[savvy]
impl GaussianCopulaHandle {
    fn new_copula(corr: RealSexp) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&corr, "corr")?;
        let copula = GaussianCopula::new(c_ref).map_err(so_err)?;
        Ok(Self { copula })
    }

    fn fit(u: RealSexp) -> savvy::Result<Self> {
        let u_ref = real_matrix_as_mat_ref(&u, "u")?;
        let copula = GaussianCopula::fit(u_ref).map_err(so_err)?;
        Ok(Self { copula })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(
            0,
            "dim",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.copula.dim))?,
        )?;
        out.set_name_and_value(
            1,
            "corr",
            mat_to_r_matrix(self.copula.corr.as_ref(), None, None)?,
        )?;
        Ok(out.into())
    }

    fn log_pdf(&self, u: RealSexp) -> savvy::Result<Sexp> {
        if u.get_dim().is_some() {
            let u_ref = real_matrix_as_mat_ref(&u, "u")?;
            let n = u_ref.nrows();
            let d = u_ref.ncols();
            let mut row = vec![0.0_f64; d];
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                for j in 0..d {
                    row[j] = u_ref[(i, j)];
                }
                out.push(self.copula.log_pdf(&row).map_err(so_err)?);
            }
            Ok(OwnedRealSexp::try_from_slice(&out)?.into())
        } else {
            let row = validate_finite_real_slice("u", u.as_slice())?;
            let val = self.copula.log_pdf(row).map_err(so_err)?;
            Ok(OwnedRealSexp::try_from_scalar(val)?.into())
        }
    }

    fn total_log_likelihood(&self, u: RealSexp) -> savvy::Result<Sexp> {
        let u_ref = real_matrix_as_mat_ref(&u, "u")?;
        let ll = self.copula.total_log_likelihood(u_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(ll)?.into())
    }

    fn sample(&self, n: i32, seed: i32) -> savvy::Result<Sexp> {
        let n_u = validate_positive_usize(n, "n")?;
        let mut rng = SoRng::seed(validate_seed(seed)?);
        let draws = self.copula.sample(n_u, &mut rng).map_err(so_err)?;
        mat_to_r_matrix(draws.as_ref(), None, None)
    }
}

#[savvy]
struct StudentTCopulaHandle {
    copula: StudentTCopula,
}

#[savvy]
impl StudentTCopulaHandle {
    fn new_copula(corr: RealSexp, df: f64) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&corr, "corr")?;
        let df_v = validate_scalar_f64(df, "df")?;
        let copula = StudentTCopula::new(c_ref, df_v).map_err(so_err)?;
        Ok(Self { copula })
    }

    fn fit(u: RealSexp) -> savvy::Result<Self> {
        let u_ref = real_matrix_as_mat_ref(&u, "u")?;
        let copula = StudentTCopula::fit(u_ref).map_err(so_err)?;
        Ok(Self { copula })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(3, true)?;
        out.set_name_and_value(
            0,
            "dim",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.copula.dim))?,
        )?;
        out.set_name_and_value(
            1,
            "corr",
            mat_to_r_matrix(self.copula.corr.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(2, "df", OwnedRealSexp::try_from_scalar(self.copula.df)?)?;
        Ok(out.into())
    }

    fn log_pdf(&self, u: RealSexp) -> savvy::Result<Sexp> {
        if u.get_dim().is_some() {
            let u_ref = real_matrix_as_mat_ref(&u, "u")?;
            let n = u_ref.nrows();
            let d = u_ref.ncols();
            let mut row = vec![0.0_f64; d];
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                for j in 0..d {
                    row[j] = u_ref[(i, j)];
                }
                out.push(self.copula.log_pdf(&row).map_err(so_err)?);
            }
            Ok(OwnedRealSexp::try_from_slice(&out)?.into())
        } else {
            let row = validate_finite_real_slice("u", u.as_slice())?;
            let val = self.copula.log_pdf(row).map_err(so_err)?;
            Ok(OwnedRealSexp::try_from_scalar(val)?.into())
        }
    }

    fn total_log_likelihood(&self, u: RealSexp) -> savvy::Result<Sexp> {
        let u_ref = real_matrix_as_mat_ref(&u, "u")?;
        let ll = self.copula.total_log_likelihood(u_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(ll)?.into())
    }

    fn sample(&self, n: i32, seed: i32) -> savvy::Result<Sexp> {
        let n_u = validate_positive_usize(n, "n")?;
        let mut rng = SoRng::seed(validate_seed(seed)?);
        let draws = self.copula.sample(n_u, &mut rng).map_err(so_err)?;
        mat_to_r_matrix(draws.as_ref(), None, None)
    }
}

#[savvy]
struct VineCopulaHandle {
    copula: VineCopula,
}

#[savvy]
impl VineCopulaHandle {
    fn fit(
        u: RealSexp,
        structure: &str,
        criterion: &str,
        families: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let u_ref = real_matrix_as_mat_ref(&u, "u")?;
        let st = parse_vine_structure(structure)?;
        let cr = parse_vine_criterion(criterion)?;
        let fam_vec = match families {
            None => None,
            Some(fams) => {
                let mut v = Vec::with_capacity(fams.len());
                for (idx, s) in fams.iter().enumerate() {
                    if s.is_na() {
                        return Err(savvy::Error::new(format!(
                            "NA_character_ in `families` at 1-based index {}",
                            idx + 1
                        )));
                    }
                    v.push(parse_bivar_copula_family(s)?);
                }
                Some(v)
            }
        };
        let copula = VineCopula::fit(u_ref, st, cr, fam_vec.as_deref()).map_err(so_err)?;
        Ok(Self { copula })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let d = self.copula.dim;
        let perm_1: Vec<i32> = self
            .copula
            .perm
            .iter()
            .map(|&p| usize_to_i32(p + 1))
            .collect();
        let mat_f = Mat::from_fn(d, d, |i, j| (self.copula.matrix[i][j] + 1) as f64);
        let mut pair_list = Vec::new();
        for (i, row) in self.copula.pair_copulas.iter().enumerate().take(d) {
            for (k, entry) in row.iter().enumerate().take(i) {
                if let Some(ref pc) = entry {
                    pair_list.push((i + 1, k + 1, pc));
                }
            }
        }
        let mut pairs_sexp = OwnedListSexp::new(pair_list.len(), false)?;
        for (idx, (row_1, col_1, pc)) in pair_list.into_iter().enumerate() {
            let (fam, rho, df, theta) = bivariate_copula_params(pc);
            let mut item = OwnedListSexp::new(6, true)?;
            item.set_name_and_value(
                0,
                "row",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(row_1))?,
            )?;
            item.set_name_and_value(
                1,
                "col",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(col_1))?,
            )?;
            item.set_name_and_value(2, "family", OwnedStringSexp::try_from_scalar(fam)?)?;
            match rho {
                Some(v) => item.set_name_and_value(3, "rho", OwnedRealSexp::try_from_scalar(v)?)?,
                None => item.set_name_and_value(3, "rho", NullSexp)?,
            }
            match df {
                Some(v) => item.set_name_and_value(4, "df", OwnedRealSexp::try_from_scalar(v)?)?,
                None => item.set_name_and_value(4, "df", NullSexp)?,
            }
            match theta {
                Some(v) => {
                    item.set_name_and_value(5, "theta", OwnedRealSexp::try_from_scalar(v)?)?
                }
                None => item.set_name_and_value(5, "theta", NullSexp)?,
            }
            pairs_sexp.set_value(idx, item)?;
        }

        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "dim",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(d))?,
        )?;
        out.set_name_and_value(
            1,
            "structure",
            OwnedStringSexp::try_from_scalar(vine_structure_str(self.copula.structure))?,
        )?;
        out.set_name_and_value(
            2,
            "criterion",
            OwnedStringSexp::try_from_scalar(vine_criterion_str(self.copula.criterion))?,
        )?;
        out.set_name_and_value(3, "perm", OwnedIntegerSexp::try_from_slice(&perm_1)?)?;
        out.set_name_and_value(4, "matrix", mat_to_r_matrix(mat_f.as_ref(), None, None)?)?;
        out.set_name_and_value(
            5,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.copula.log_likelihood)?,
        )?;
        out.set_name_and_value(
            6,
            "n_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.copula.n_params))?,
        )?;
        out.set_name_and_value(7, "aic", OwnedRealSexp::try_from_scalar(self.copula.aic)?)?;
        out.set_name_and_value(8, "bic", OwnedRealSexp::try_from_scalar(self.copula.bic)?)?;
        out.set_name_and_value(9, "pair_copulas", pairs_sexp)?;
        Ok(out.into())
    }

    fn log_pdf(&self, u: RealSexp) -> savvy::Result<Sexp> {
        if u.get_dim().is_some() {
            let u_ref = real_matrix_as_mat_ref(&u, "u")?;
            let n = u_ref.nrows();
            let d = u_ref.ncols();
            let mut row = vec![0.0_f64; d];
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                for j in 0..d {
                    row[j] = u_ref[(i, j)];
                }
                out.push(self.copula.log_pdf(&row).map_err(so_err)?);
            }
            Ok(OwnedRealSexp::try_from_slice(&out)?.into())
        } else {
            let row = validate_finite_real_slice("u", u.as_slice())?;
            let val = self.copula.log_pdf(row).map_err(so_err)?;
            Ok(OwnedRealSexp::try_from_scalar(val)?.into())
        }
    }

    fn total_log_likelihood(&self, u: RealSexp) -> savvy::Result<Sexp> {
        let u_ref = real_matrix_as_mat_ref(&u, "u")?;
        let ll = self.copula.total_log_likelihood(u_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(ll)?.into())
    }

    fn sample(&self, n: i32, seed: i32) -> savvy::Result<Sexp> {
        let n_u = validate_positive_usize(n, "n")?;
        let mut rng = SoRng::seed(validate_seed(seed)?);
        let draws = self.copula.sample(n_u, &mut rng).map_err(so_err)?;
        mat_to_r_matrix(draws.as_ref(), None, None)
    }
}

// --- Extreme Value Theory: GevFit, GpdFit, mean_residual_life, hill, pickands ---

#[savvy]
struct GevFitHandle {
    fit: GevFit,
}

#[savvy]
impl GevFitHandle {
    fn fit(block_maxima: RealSexp, method: &str) -> savvy::Result<Self> {
        let bm = validate_finite_real_slice("block_maxima", block_maxima.as_slice())?;
        let m = parse_evt_method(method)?;
        let fit = GevFit::fit(bm, m).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let pnames = vec!["loc".to_owned(), "scale".to_owned(), "shape".to_owned()];
        let mut out = OwnedListSexp::new(14, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "method",
            OwnedStringSexp::try_from_scalar(evt_method_str(self.fit.method))?,
        )?;
        out.set_name_and_value(2, "loc", OwnedRealSexp::try_from_scalar(self.fit.loc)?)?;
        out.set_name_and_value(3, "scale", OwnedRealSexp::try_from_scalar(self.fit.scale)?)?;
        out.set_name_and_value(4, "shape", OwnedRealSexp::try_from_scalar(self.fit.shape)?)?;
        out.set_name_and_value(
            5,
            "se_loc",
            OwnedRealSexp::try_from_scalar(self.fit.se_loc)?,
        )?;
        out.set_name_and_value(
            6,
            "se_scale",
            OwnedRealSexp::try_from_scalar(self.fit.se_scale)?,
        )?;
        out.set_name_and_value(
            7,
            "se_shape",
            OwnedRealSexp::try_from_scalar(self.fit.se_shape)?,
        )?;
        out.set_name_and_value(
            8,
            "vcov",
            mat_to_r_matrix(self.fit.vcov.as_ref(), Some(&pnames), Some(&pnames))?,
        )?;
        out.set_name_and_value(
            9,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(10, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(11, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(12, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            13,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        Ok(out.into())
    }

    fn return_level(&self, return_period: f64, level: f64) -> savvy::Result<Sexp> {
        let rp = validate_scalar_f64(return_period, "return_period")?;
        let alpha = level_to_alpha(level)?;
        let rl = self.fit.return_level(rp, alpha).map_err(so_err)?;
        return_level_to_r(rl)
    }

    fn profile_return_level_ci(
        &self,
        block_maxima: RealSexp,
        return_period: f64,
        level: f64,
    ) -> savvy::Result<Sexp> {
        let bm = validate_finite_real_slice("block_maxima", block_maxima.as_slice())?;
        let rp = validate_scalar_f64(return_period, "return_period")?;
        let alpha = level_to_alpha(level)?;
        let rl = self
            .fit
            .profile_return_level_ci(bm, rp, alpha)
            .map_err(so_err)?;
        return_level_to_r(rl)
    }
}

#[savvy]
struct GpdFitHandle {
    fit: GpdFit,
}

#[savvy]
impl GpdFitHandle {
    fn fit(data: RealSexp, threshold: f64, method: &str) -> savvy::Result<Self> {
        let d = validate_finite_real_slice("data", data.as_slice())?;
        let u = validate_scalar_f64(threshold, "threshold")?;
        let m = parse_evt_method(method)?;
        let fit = GpdFit::fit(d, u, m).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let pnames = vec!["scale".to_owned(), "shape".to_owned()];
        let mut out = OwnedListSexp::new(15, true)?;
        out.set_name_and_value(
            0,
            "n_total",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_total))?,
        )?;
        out.set_name_and_value(
            1,
            "n_exceed",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_exceed))?,
        )?;
        out.set_name_and_value(
            2,
            "threshold",
            OwnedRealSexp::try_from_scalar(self.fit.threshold)?,
        )?;
        out.set_name_and_value(
            3,
            "exceed_rate",
            OwnedRealSexp::try_from_scalar(self.fit.exceed_rate)?,
        )?;
        out.set_name_and_value(
            4,
            "method",
            OwnedStringSexp::try_from_scalar(evt_method_str(self.fit.method))?,
        )?;
        out.set_name_and_value(5, "scale", OwnedRealSexp::try_from_scalar(self.fit.scale)?)?;
        out.set_name_and_value(6, "shape", OwnedRealSexp::try_from_scalar(self.fit.shape)?)?;
        out.set_name_and_value(
            7,
            "se_scale",
            OwnedRealSexp::try_from_scalar(self.fit.se_scale)?,
        )?;
        out.set_name_and_value(
            8,
            "se_shape",
            OwnedRealSexp::try_from_scalar(self.fit.se_shape)?,
        )?;
        out.set_name_and_value(
            9,
            "vcov",
            mat_to_r_matrix(self.fit.vcov.as_ref(), Some(&pnames), Some(&pnames))?,
        )?;
        out.set_name_and_value(
            10,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(11, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(12, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(13, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            14,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        Ok(out.into())
    }

    fn return_level(&self, m_periods: f64, level: f64) -> savvy::Result<Sexp> {
        let mp = validate_scalar_f64(m_periods, "m_periods")?;
        let alpha = level_to_alpha(level)?;
        let rl = self.fit.return_level(mp, alpha).map_err(so_err)?;
        return_level_to_r(rl)
    }
}

#[savvy]
fn rs_multivar_mean_residual_life(
    data: RealSexp,
    thresholds: RealSexp,
    level: f64,
) -> savvy::Result<Sexp> {
    let d = validate_finite_real_slice("data", data.as_slice())?;
    let th = validate_finite_real_slice("thresholds", thresholds.as_slice())?;
    let alpha = level_to_alpha(level)?;
    let pts = mean_residual_life(d, th, alpha).map_err(so_err)?;
    let n = pts.len();
    let mut t_vec = Vec::with_capacity(n);
    let mut nex_vec = Vec::with_capacity(n);
    let mut me_vec = Vec::with_capacity(n);
    let mut se_vec = Vec::with_capacity(n);
    let mut lo_vec = Vec::with_capacity(n);
    let mut hi_vec = Vec::with_capacity(n);
    for p in pts {
        t_vec.push(p.threshold);
        nex_vec.push(usize_to_i32(p.n_exceed));
        me_vec.push(p.mean_excess);
        se_vec.push(p.std_error);
        lo_vec.push(p.ci_lower);
        hi_vec.push(p.ci_upper);
    }
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "threshold", OwnedRealSexp::try_from_slice(&t_vec)?)?;
    out.set_name_and_value(1, "n_exceed", OwnedIntegerSexp::try_from_slice(&nex_vec)?)?;
    out.set_name_and_value(2, "mean_excess", OwnedRealSexp::try_from_slice(&me_vec)?)?;
    out.set_name_and_value(3, "std_error", OwnedRealSexp::try_from_slice(&se_vec)?)?;
    out.set_name_and_value(4, "ci_lower", OwnedRealSexp::try_from_slice(&lo_vec)?)?;
    out.set_name_and_value(5, "ci_upper", OwnedRealSexp::try_from_slice(&hi_vec)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_hill_estimator(data: RealSexp, k: i32) -> savvy::Result<Sexp> {
    let d = validate_finite_real_slice("data", data.as_slice())?;
    let ku = validate_positive_usize(k, "k")?;
    let res = hill_estimator(d, ku).map_err(so_err)?;
    tail_index_to_r(res)
}

#[savvy]
fn rs_multivar_pickands_estimator(data: RealSexp, k: i32) -> savvy::Result<Sexp> {
    let d = validate_finite_real_slice("data", data.as_slice())?;
    let ku = validate_positive_usize(k, "k")?;
    let res = pickands_estimator(d, ku).map_err(so_err)?;
    tail_index_to_r(res)
}

// --- Henze-Zirkler & High-Dimensional Covariance Estimators ---

#[savvy]
fn rs_multivar_henze_zirkler_test(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let res = henze_zirkler_test(x_ref).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "beta", OwnedRealSexp::try_from_scalar(res.beta)?)?;
    out.set_name_and_value(2, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        3,
        "lognorm_mu",
        OwnedRealSexp::try_from_scalar(res.lognorm_mu)?,
    )?;
    out.set_name_and_value(
        4,
        "lognorm_sigma",
        OwnedRealSexp::try_from_scalar(res.lognorm_sigma)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_ewma_cov(x: RealSexp, half_life: f64, diag_shrinkage: f64) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let hl = validate_scalar_f64(half_life, "half_life")?;
    let ds = validate_scalar_f64(diag_shrinkage, "diag_shrinkage")?;
    let cov = ewma_cov(x_ref, hl, ds).map_err(so_err)?;
    mat_to_r_matrix(cov.as_ref(), None, None)
}

#[savvy]
fn rs_multivar_oas_cov(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let res = oas_cov(x_ref).map_err(so_err)?;
    shrinkage_cov_to_r(res)
}

#[savvy]
fn rs_multivar_ledoit_wolf_with_ddof(x: RealSexp, ddof: i32) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let d = validate_nonneg_usize(ddof, "ddof")?;
    let res = ledoit_wolf_cov_with_ddof(x_ref, d).map_err(so_err)?;
    shrinkage_cov_to_r(res)
}

#[savvy]
fn rs_multivar_ledoit_wolf_low_rank(x: RealSexp, ddof: Option<i32>) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let res: LowRankLedoitWolfResult = match ddof {
        None => ledoit_wolf_cov_low_rank(x_ref).map_err(so_err)?,
        Some(d) => {
            let du = validate_nonneg_usize(d, "ddof")?;
            ledoit_wolf_cov_low_rank_with_ddof(x_ref, du).map_err(so_err)?
        }
    };
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "factor",
        mat_to_r_matrix(res.factor.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "diag_shift",
        OwnedRealSexp::try_from_scalar(res.diag_shift)?,
    )?;
    out.set_name_and_value(
        2,
        "shrinkage",
        OwnedRealSexp::try_from_scalar(res.shrinkage)?,
    )?;
    out.set_name_and_value(
        3,
        "target_scale",
        OwnedRealSexp::try_from_scalar(res.target_scale)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_ledoit_wolf_pairwise_nan(
    x: RealSexp,
    min_periods: i32,
    ddof: Option<i32>,
    low_overlap: Option<&str>,
) -> savvy::Result<Sexp> {
    let mat = real_matrix_allow_nan_as_mat(&x, "x")?;
    let mp = validate_positive_usize(min_periods, "min_periods")?;
    let res = match (ddof, low_overlap) {
        (None, None) => ledoit_wolf_cov_pairwise_nan(mat.as_ref(), mp).map_err(so_err)?,
        (d_opt, lo_opt) => {
            let du = match d_opt {
                Some(d) => validate_nonneg_usize(d, "ddof")?,
                None => 1,
            };
            let policy = match lo_opt {
                Some(name) => parse_low_overlap_policy(name)?,
                None => LowOverlapPolicy::Error,
            };
            ledoit_wolf_cov_pairwise_nan_with_options(mat.as_ref(), mp, du, policy)
                .map_err(so_err)?
        }
    };
    shrinkage_cov_to_r(res)
}

#[savvy]
fn rs_multivar_sample_cov_low_rank(x: RealSexp, ddof: i32) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let du = validate_nonneg_usize(ddof, "ddof")?;
    let factor = sample_cov_low_rank(x_ref, du).map_err(so_err)?;
    mat_to_r_matrix(factor.as_ref(), None, None)
}
