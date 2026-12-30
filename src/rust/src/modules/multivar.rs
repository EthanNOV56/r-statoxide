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
    savvy, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_core::{MissingPolicy, SoRng};
use so_linalg::Mat;
use so_multivar::{
    aitchison_center, aitchison_distance, alr, bivariate_normal_cdf, box_m_test, closure, clr,
    compositional_predictor_regression, compositional_regression, ewma_cov, fit_fiml, fit_wlsmv,
    graphical_lasso, henze_zirkler_test, hill_estimator, hotelling_t2_1samp, hotelling_t2_2samp,
    ilr, ilr_basis_matrix, inv_alr, inv_clr, inv_ilr, ledoit_wolf_cov, ledoit_wolf_cov_low_rank,
    ledoit_wolf_cov_low_rank_with_ddof, ledoit_wolf_cov_pairwise_nan,
    ledoit_wolf_cov_pairwise_nan_with_options, ledoit_wolf_cov_with_ddof, lr_dif, manova,
    mantel_haenszel_dif, mardia_normality_test, mean_residual_life, oas_cov, pickands_estimator,
    polychoric_corr, polychoric_matrix, polychoric_matrix_from_mat, polyserial_corr,
    pseudo_observations, replace_zeros_multiplicative, sample_cov_low_rank, tetrachoric_corr,
    variation_matrix, BivariateCopula, BivariateCopulaFamily, BlrtResult, CaFit, Cca,
    CompositionalPredictorFit, CompositionalRegressionFit, CorrespondenceAnalysis, DifType,
    EtsDifFlag, EvtMethod, FactorAnalysis, FactorAnalysisConfig, FactorMethod, FactorRotation,
    FactorScoreMethod, FastIca, FastIcaConfig, GaussianCopula, GaussianMixture, GevFit, GmmConfig,
    GmmCovType, GpdFit, HotellingResult, IcaAlgorithm, IcaFun, IlrBasis, ItemType, LcaConfig,
    LcaFit, LcaModel, LdaModel, LowOverlapPolicy, LowRankLedoitWolfResult, LpaConfig,
    LpaCovProfile, LpaFit, LpaModel, ManovaStat, McaFit, McaMethod, Mds, MdsConfig, MdsMethod,
    MdsTieHandling, MirtAlgorithm, MirtConfig, MirtFit, MirtModel, Pca, PcaConfig,
    PersonScoreResult, PlsRegression, PolychoricMatrixResult, PolychoricResult, ProbabilisticPca,
    QdaModel, RandomizedPca, ReturnLevelResult, SemConfig, SemEstimator, SemFit, SemMissing,
    SemModel, SemModelSpec, SemSeKind, ShrinkageCovResult, SparsePca, StudentTCopula,
    TailIndexEstimate, VineCopula, VineCriterion, VineStructure,
};

use crate::convert::{
    extract_opt_weights, level_to_alpha, mat_to_r_matrix, scalar_bool, so_err, usize_to_i32,
    weight_kind_label,
};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy, is_r_na_int,
    is_r_na_logical, is_r_na_real, parse_missing_policy, process_real_slice,
    real_matrix_as_mat_ref, validate_bool_event_sexp, validate_finite_real_slice,
    validate_nonneg_usize, validate_nonneg_usize_sexp, validate_positive_usize,
    validate_scalar_f64, validate_seed,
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
        "dwls" | "wls" => Ok(SemEstimator::Dwls),
        "wlsmv" => Ok(SemEstimator::Wlsmv),
        other => Err(savvy::Error::new(format!(
            "invalid SEM estimator `{other}` (expected 'ml', 'gls', 'uls', 'dwls', or 'wlsmv')"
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

fn sem_fit_to_r(fit: &SemFit) -> savvy::Result<Sexp> {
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
    sem_fit_to_r(&fit)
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

// ============================================================================
// 0.9.0 Additions: SEM WLSMV/FIML, Polychoric/Polyserial/Tetrachoric,
// MIRT & DIF, LCA/LPA & BLRT, CoDA (14 fns), CA/MCA, and MDS
// ============================================================================

fn vec_mat_to_r_array3(mats: &[Mat<f64>]) -> savvy::Result<Sexp> {
    let k = mats.len();
    let nr = mats.first().map_or(0, Mat::nrows);
    let nc = mats.first().map_or(0, Mat::ncols);
    let mut out = OwnedRealSexp::new(k * nr * nc)?;
    {
        let buf = out.as_mut_slice();
        for c in 0..k {
            for j in 0..nc {
                for i in 0..nr {
                    buf[c + k * (i + nr * j)] = mats[c][(i, j)];
                }
            }
        }
    }
    out.set_dim(&[k, nr, nc])?;
    Ok(out.into())
}

fn thresholds_to_r_list(thresholds: &[Vec<f64>]) -> savvy::Result<Sexp> {
    let mut list = OwnedListSexp::new(thresholds.len(), false)?;
    for (idx, ts) in thresholds.iter().enumerate() {
        list.set_value(idx, OwnedRealSexp::try_from_slice(ts)?)?;
    }
    Ok(list.into())
}

fn extract_ordinal_dense(sexp: Sexp, name: &str) -> savvy::Result<Vec<usize>> {
    let raw_i64: Vec<i64> = match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            let slice = int_s.as_slice();
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(i64::from(v));
            }
            out
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice(name, real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if (v - v.round()).abs() > 1e-9 || v < (i32::MIN as f64) || v > (i32::MAX as f64) {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must be integer-valued ordinal codes; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(v.round() as i64);
            }
            out
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            return Err(savvy::Error::new(format!(
                "`{name}` must be an integer, factor, or integer-valued numeric vector, got `{ty_name}`"
            )));
        }
    };
    if raw_i64.is_empty() {
        return Ok(Vec::new());
    }
    let mut levels = raw_i64.clone();
    levels.sort_unstable();
    levels.dedup();
    if levels.len() <= 1 {
        return Ok(vec![0; raw_i64.len()]);
    }
    Ok(raw_i64
        .iter()
        .map(|&v| levels.partition_point(|&lv| lv < v))
        .collect())
}

fn extract_bool_matrix_2d(sexp: Sexp, name: &str) -> savvy::Result<Vec<Vec<bool>>> {
    let dim = sexp.get_dim().ok_or_else(|| {
        savvy::Error::new(format!(
            "`{name}` must be a 2D logical or binary 0/1 matrix with a `dim` attribute"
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
    let flat: Vec<bool> = match sexp.into_typed() {
        TypedSexp::Logical(lgl) => {
            let raw = lgl.as_slice_raw();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_logical(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_logical_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(v != 0);
            }
            out
        }
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                match v {
                    0 => out.push(false),
                    1 => out.push(true),
                    other => {
                        return Err(savvy::Error::new(format!(
                            "`{name}` must contain logical or 0/1 values; found {other} at 1-based index {}",
                            idx + 1
                        )));
                    }
                }
            }
            out
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice(name, real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v == 0.0 {
                    out.push(false);
                } else if v == 1.0 {
                    out.push(true);
                } else {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain logical or 0/1 values; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
            }
            out
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            return Err(savvy::Error::new(format!(
                "`{name}` must be a 2D logical or binary 0/1 matrix, got `{ty_name}`"
            )));
        }
    };
    if flat.len() != nrow.saturating_mul(ncol) {
        return Err(savvy::Error::new(format!(
            "`{name}` length ({}) does not match dim ({nrow}, {ncol})",
            flat.len()
        )));
    }
    let mut rows = Vec::with_capacity(nrow);
    for i in 0..nrow {
        let mut row = Vec::with_capacity(ncol);
        for j in 0..ncol {
            row.push(flat[j * nrow + i]);
        }
        rows.push(row);
    }
    Ok(rows)
}

fn extract_sbp_i8(sexp: Sexp) -> savvy::Result<Vec<Vec<i8>>> {
    let dim = sexp.get_dim().ok_or_else(|| {
        savvy::Error::new("`sbp` must be a 2D integer/numeric matrix with entries in {-1, 0, +1}")
    })?;
    if dim.len() != 2 {
        return Err(savvy::Error::new(format!(
            "`sbp` must be a 2D matrix, got {}-dimensional array",
            dim.len()
        )));
    }
    let nrow = validate_positive_usize(dim[0], "sbp nrow")?;
    let ncol = validate_positive_usize(dim[1], "sbp ncol")?;
    let flat: Vec<i8> = match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `sbp` at 1-based index {}",
                        idx + 1
                    )));
                }
                let code = i8::try_from(v).map_err(|_| {
                    savvy::Error::new(format!(
                        "`sbp` entry {v} at 1-based index {} out of i8 range",
                        idx + 1
                    ))
                })?;
                out.push(code);
            }
            out
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice("sbp", real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v.fract() != 0.0 || v < -128.0 || v > 127.0 {
                    return Err(savvy::Error::new(format!(
                        "`sbp` entry {v} at 1-based index {} must be an integer in {{-1, 0, +1}}",
                        idx + 1
                    )));
                }
                out.push(v as i8);
            }
            out
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            return Err(savvy::Error::new(format!(
                "`sbp` must be a 2D integer or numeric matrix, got `{ty_name}`"
            )));
        }
    };
    if flat.len() != nrow.saturating_mul(ncol) {
        return Err(savvy::Error::new(format!(
            "`sbp` length ({}) does not match dim ({nrow}, {ncol})",
            flat.len()
        )));
    }
    let mut rows = Vec::with_capacity(nrow);
    for i in 0..nrow {
        let mut row = Vec::with_capacity(ncol);
        for j in 0..ncol {
            row.push(flat[j * nrow + i]);
        }
        rows.push(row);
    }
    Ok(rows)
}

fn parse_ilr_basis(basis: &str, sbp: Option<Sexp>) -> savvy::Result<IlrBasis> {
    match basis.to_ascii_lowercase().as_str() {
        "helmert" | "default" => {
            if sbp.is_some() {
                return Err(savvy::Error::new(
                    "`sbp` must be NULL when basis = 'helmert'; pass basis = 'sbp' for a custom SBP matrix",
                ));
            }
            Ok(IlrBasis::Helmert)
        }
        "sbp" | "custom" => {
            let Some(sexp) = sbp else {
                return Err(savvy::Error::new(
                    "basis = 'sbp' requires a 2D `sbp` sign matrix with entries in {-1, 0, +1}",
                ));
            };
            Ok(IlrBasis::Sbp(extract_sbp_i8(sexp)?))
        }
        other => Err(savvy::Error::new(format!(
            "invalid ILR basis `{other}` (expected 'helmert' or 'sbp')"
        ))),
    }
}

fn ilr_basis_label(basis: &IlrBasis) -> &'static str {
    match basis {
        IlrBasis::Helmert => "helmert",
        IlrBasis::Sbp(_) => "sbp",
    }
}

fn parse_item_type(name: &str) -> savvy::Result<ItemType> {
    match name.to_ascii_lowercase().as_str() {
        "1pl" | "rasch" | "rasch1pl" | "rasch_1pl" | "1_pl" => Ok(ItemType::Rasch1Pl),
        "2pl" | "two_pl" | "2_pl" => Ok(ItemType::TwoPl),
        "3pl" | "three_pl" | "3_pl" => Ok(ItemType::ThreePl),
        "4pl" | "four_pl" | "4_pl" => Ok(ItemType::FourPl),
        "grm" | "graded" => Ok(ItemType::Grm),
        "gpcm" | "partial_credit" => Ok(ItemType::Gpcm),
        other => Err(savvy::Error::new(format!(
            "invalid MIRT item type `{other}` (expected '1pl', '2pl', '3pl', '4pl', 'grm', or 'gpcm')"
        ))),
    }
}

fn item_type_label(it: ItemType) -> &'static str {
    match it {
        ItemType::Rasch1Pl => "1pl",
        ItemType::TwoPl => "2pl",
        ItemType::ThreePl => "3pl",
        ItemType::FourPl => "4pl",
        ItemType::Grm => "grm",
        ItemType::Gpcm => "gpcm",
    }
}

fn parse_mirt_item_types(item_types: Option<StringSexp>) -> savvy::Result<Vec<ItemType>> {
    let Some(sexp) = item_types else {
        return Ok(Vec::new());
    };
    let mut out = Vec::with_capacity(sexp.len());
    for (idx, s) in sexp.iter().enumerate() {
        if s.is_na() {
            return Err(savvy::Error::new(format!(
                "NA_character_ in `item_types` at 1-based index {}",
                idx + 1
            )));
        }
        out.push(parse_item_type(s)?);
    }
    Ok(out)
}

fn parse_mirt_algorithm(name: &str) -> savvy::Result<MirtAlgorithm> {
    match name.to_ascii_lowercase().as_str() {
        "em" | "ghq" | "bock_aitkin" => Ok(MirtAlgorithm::Em),
        "mhrm" | "mh_rm" | "mh-rm" => Ok(MirtAlgorithm::Mhrm),
        other => Err(savvy::Error::new(format!(
            "invalid MIRT algorithm `{other}` (expected 'em' or 'mhrm')"
        ))),
    }
}

fn mirt_algorithm_label(alg: MirtAlgorithm) -> &'static str {
    match alg {
        MirtAlgorithm::Em => "em",
        MirtAlgorithm::Mhrm => "mhrm",
    }
}

fn parse_dif_type(name: &str) -> savvy::Result<DifType> {
    match name.to_ascii_lowercase().as_str() {
        "uniform" => Ok(DifType::Uniform),
        "non_uniform" | "non-uniform" | "nonuniform" => Ok(DifType::NonUniform),
        "omnibus" | "both" | "all" => Ok(DifType::Omnibus),
        other => Err(savvy::Error::new(format!(
            "invalid DIF type `{other}` (expected 'uniform', 'non_uniform', or 'omnibus')"
        ))),
    }
}

fn dif_type_label(dt: DifType) -> &'static str {
    match dt {
        DifType::Uniform => "uniform",
        DifType::NonUniform => "non_uniform",
        DifType::Omnibus => "omnibus",
    }
}

fn ets_dif_flag_label(flag: EtsDifFlag) -> &'static str {
    match flag {
        EtsDifFlag::A => "A",
        EtsDifFlag::B => "B",
        EtsDifFlag::C => "C",
    }
}

fn parse_guessing_prior(prior: Option<RealSexp>) -> savvy::Result<Option<(f64, f64)>> {
    let Some(r) = prior else {
        return Ok(None);
    };
    let s = validate_finite_real_slice("guessing_prior", r.as_slice())?;
    if s.len() != 2 {
        return Err(savvy::Error::new(format!(
            "`guessing_prior` must have length 2 (mean, sd), got {}",
            s.len()
        )));
    }
    Ok(Some((s[0], s[1])))
}

fn parse_lpa_cov_profile(name: &str) -> savvy::Result<LpaCovProfile> {
    match name.to_ascii_lowercase().as_str() {
        "equal_diag" | "equal-diag" | "eei" | "model1" => Ok(LpaCovProfile::EqualDiag),
        "free_diag" | "free-diag" | "vvi" | "model2" => Ok(LpaCovProfile::FreeDiag),
        "equal_full" | "equal-full" | "eee" | "model3" => Ok(LpaCovProfile::EqualFull),
        "free_full" | "free-full" | "vvv" | "model6" => Ok(LpaCovProfile::FreeFull),
        other => Err(savvy::Error::new(format!(
            "invalid LPA covariance profile `{other}` (expected 'equal_diag', 'free_diag', 'equal_full', or 'free_full')"
        ))),
    }
}

fn lpa_cov_profile_label(profile: LpaCovProfile) -> &'static str {
    match profile {
        LpaCovProfile::EqualDiag => "equal_diag",
        LpaCovProfile::FreeDiag => "free_diag",
        LpaCovProfile::EqualFull => "equal_full",
        LpaCovProfile::FreeFull => "free_full",
    }
}

fn parse_mca_method(name: &str) -> savvy::Result<McaMethod> {
    match name.to_ascii_lowercase().as_str() {
        "indicator" => Ok(McaMethod::Indicator),
        "burt" => Ok(McaMethod::Burt),
        other => Err(savvy::Error::new(format!(
            "invalid MCA method `{other}` (expected 'indicator' or 'burt')"
        ))),
    }
}

fn mca_method_label(method: McaMethod) -> &'static str {
    match method {
        McaMethod::Indicator => "indicator",
        McaMethod::Burt => "burt",
    }
}

fn parse_mds_method(name: &str) -> savvy::Result<MdsMethod> {
    match name.to_ascii_lowercase().as_str() {
        "classical" | "torgerson" | "cmdscale" => Ok(MdsMethod::Classical),
        "metric_smacof" | "metric-smacof" | "metric" | "smacof" => Ok(MdsMethod::MetricSmacof),
        "non_metric_smacof" | "non-metric-smacof" | "nonmetric_smacof" | "non_metric"
        | "non-metric" | "nonmetric" | "ordinal" => Ok(MdsMethod::NonMetricSmacof),
        other => Err(savvy::Error::new(format!(
            "invalid MDS method `{other}` (expected 'classical', 'metric_smacof', or 'non_metric_smacof')"
        ))),
    }
}

fn mds_method_label(method: MdsMethod) -> &'static str {
    match method {
        MdsMethod::Classical => "classical",
        MdsMethod::MetricSmacof => "metric_smacof",
        MdsMethod::NonMetricSmacof => "non_metric_smacof",
    }
}

fn parse_mds_tie_handling(name: &str) -> savvy::Result<MdsTieHandling> {
    match name.to_ascii_lowercase().as_str() {
        "primary" => Ok(MdsTieHandling::Primary),
        "secondary" => Ok(MdsTieHandling::Secondary),
        other => Err(savvy::Error::new(format!(
            "invalid MDS tie_handling `{other}` (expected 'primary' or 'secondary')"
        ))),
    }
}

// --- SEM WLSMV & FIML ---

#[savvy]
fn rs_multivar_sem_wlsmv(
    syntax: &str,
    data: RealSexp,
    col_names: StringSexp,
    std_lv: bool,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&data, "data")?;
    let names: Vec<&str> = col_names.iter().collect();
    let spec = SemModelSpec::parse(syntax).map_err(so_err)?;
    let cfg = SemConfig {
        estimator: SemEstimator::Wlsmv,
        se_kind: SemSeKind::Robust,
        std_lv,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        missing: SemMissing::Listwise,
    };
    let res = fit_wlsmv(&spec, x_ref, &names, &cfg).map_err(so_err)?;
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "sem_fit", sem_fit_to_r(&res.sem_fit)?)?;
    out.set_name_and_value(1, "thresholds", thresholds_to_r_list(&res.thresholds)?)?;
    out.set_name_and_value(
        2,
        "polychoric_corr",
        mat_to_r_matrix(
            res.polychoric_corr.as_ref(),
            Some(&res.sem_fit.observed_vars),
            Some(&res.sem_fit.observed_vars),
        )?,
    )?;
    out.set_name_and_value(
        3,
        "gamma_corr",
        mat_to_r_matrix(res.gamma_corr.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        4,
        "naive_chi2",
        OwnedRealSexp::try_from_scalar(res.naive_chi2)?,
    )?;
    out.set_name_and_value(
        5,
        "shift_scale_a",
        OwnedRealSexp::try_from_scalar(res.shift_scale_a)?,
    )?;
    out.set_name_and_value(6, "shift_b", OwnedRealSexp::try_from_scalar(res.shift_b)?)?;
    out.set_name_and_value(
        7,
        "wlsmv_chi2",
        OwnedRealSexp::try_from_scalar(res.wlsmv_chi2)?,
    )?;
    out.set_name_and_value(
        8,
        "wlsmv_p_value",
        OwnedRealSexp::try_from_scalar(res.wlsmv_p_value)?,
    )?;
    out.set_name_and_value(9, "mv_df", OwnedRealSexp::try_from_scalar(res.mv_df)?)?;
    out.set_name_and_value(10, "mv_chi2", OwnedRealSexp::try_from_scalar(res.mv_chi2)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_sem_fiml(
    syntax: &str,
    data: RealSexp,
    col_names: StringSexp,
    std_lv: bool,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let mat = real_matrix_allow_nan_as_mat(&data, "data")?;
    let names: Vec<&str> = col_names.iter().collect();
    let spec = SemModelSpec::parse(syntax).map_err(so_err)?;
    let cfg = SemConfig {
        estimator: SemEstimator::Ml,
        se_kind: SemSeKind::Observed,
        std_lv,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        missing: SemMissing::Fiml,
    };
    let res = fit_fiml(&spec, mat.as_ref(), &names, &cfg).map_err(so_err)?;
    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "sem_fit", sem_fit_to_r(&res.sem_fit)?)?;
    out.set_name_and_value(
        1,
        "intercepts",
        OwnedRealSexp::try_from_slice(&res.intercepts)?,
    )?;
    out.set_name_and_value(
        2,
        "intercept_std_errors",
        OwnedRealSexp::try_from_slice(&res.intercept_std_errors)?,
    )?;
    out.set_name_and_value(
        3,
        "implied_means",
        OwnedRealSexp::try_from_slice(&res.implied_means)?,
    )?;
    out.set_name_and_value(4, "h1_means", OwnedRealSexp::try_from_slice(&res.h1_means)?)?;
    out.set_name_and_value(
        5,
        "h1_cov",
        mat_to_r_matrix(
            res.h1_cov.as_ref(),
            Some(&res.sem_fit.observed_vars),
            Some(&res.sem_fit.observed_vars),
        )?,
    )?;
    out.set_name_and_value(
        6,
        "h1_log_likelihood",
        OwnedRealSexp::try_from_scalar(res.h1_log_likelihood)?,
    )?;
    out.set_name_and_value(
        7,
        "baseline_log_likelihood",
        OwnedRealSexp::try_from_scalar(res.baseline_log_likelihood)?,
    )?;
    out.set_name_and_value(
        8,
        "n_patterns",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_patterns))?,
    )?;
    Ok(out.into())
}

// --- Polychoric, Tetrachoric, Polyserial & Bivariate Normal CDF ---

fn polychoric_result_to_r(res: &PolychoricResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "rho", OwnedRealSexp::try_from_scalar(res.rho)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(
        2,
        "thresholds_x",
        OwnedRealSexp::try_from_slice(&res.thresholds_x)?,
    )?;
    out.set_name_and_value(
        3,
        "thresholds_y",
        OwnedRealSexp::try_from_slice(&res.thresholds_y)?,
    )?;
    out.set_name_and_value(
        4,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(res.log_likelihood)?,
    )?;
    out.set_name_and_value(
        5,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

fn polychoric_matrix_to_r(
    res: &PolychoricMatrixResult,
    col_names: Option<&[String]>,
) -> savvy::Result<Sexp> {
    let n_cat_i: Vec<i32> = res.n_categories.iter().map(|&k| usize_to_i32(k)).collect();
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "corr",
        mat_to_r_matrix(res.corr.as_ref(), col_names, col_names)?,
    )?;
    out.set_name_and_value(1, "thresholds", thresholds_to_r_list(&res.thresholds)?)?;
    out.set_name_and_value(
        2,
        "n_categories",
        OwnedIntegerSexp::try_from_slice(&n_cat_i)?,
    )?;
    out.set_name_and_value(3, "gamma", mat_to_r_matrix(res.gamma.as_ref(), None, None)?)?;
    out.set_name_and_value(
        4,
        "gamma_corr",
        mat_to_r_matrix(res.gamma_corr.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        5,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_bivariate_normal_cdf(
    h: RealSexp,
    k: RealSexp,
    rho: RealSexp,
) -> savvy::Result<Sexp> {
    let hs = h.as_slice();
    let ks = k.as_slice();
    let rs = rho.as_slice();
    let nh = hs.len();
    let nk = ks.len();
    let nr = rs.len();
    if nh == 0 || nk == 0 || nr == 0 {
        return Ok(OwnedRealSexp::new(0)?.into());
    }
    let n = nh.max(nk).max(nr);
    if (nh != 1 && nh != n) || (nk != 1 && nk != n) || (nr != 1 && nr != n) {
        return Err(savvy::Error::new(format!(
            "`h` ({nh}), `k` ({nk}), and `rho` ({nr}) must have equal length or length 1"
        )));
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let hi = hs[if nh == 1 { 0 } else { i }];
        let ki = ks[if nk == 1 { 0 } else { i }];
        let ri = rs[if nr == 1 { 0 } else { i }];
        if is_r_na_real(hi) || is_r_na_real(ki) || is_r_na_real(ri) {
            out.push(f64::na());
        } else {
            out.push(bivariate_normal_cdf(hi, ki, ri));
        }
    }
    Ok(OwnedRealSexp::try_from_slice(&out)?.into())
}

#[savvy]
fn rs_multivar_polychoric_corr(x: Sexp, y: Sexp, zero_add: Option<f64>) -> savvy::Result<Sexp> {
    let xu = extract_ordinal_dense(x, "x")?;
    let yu = extract_ordinal_dense(y, "y")?;
    let za = match zero_add {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "zero_add")?),
    };
    let res = polychoric_corr(&xu, &yu, za).map_err(so_err)?;
    polychoric_result_to_r(&res)
}

#[savvy]
fn rs_multivar_tetrachoric_corr(x: Sexp, y: Sexp, zero_add: Option<f64>) -> savvy::Result<Sexp> {
    let xb = validate_bool_event_sexp(x, "x")?;
    let yb = validate_bool_event_sexp(y, "y")?;
    let za = match zero_add {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "zero_add")?),
    };
    let res = tetrachoric_corr(&xb, &yb, za).map_err(so_err)?;
    polychoric_result_to_r(&res)
}

#[savvy]
fn rs_multivar_polyserial_corr(x_cont: RealSexp, y_ord: Sexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x_cont", x_cont.as_slice())?;
    let yu = extract_ordinal_dense(y_ord, "y_ord")?;
    let res = polyserial_corr(xs, &yu).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "rho", OwnedRealSexp::try_from_scalar(res.rho)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(
        2,
        "thresholds",
        OwnedRealSexp::try_from_slice(&res.thresholds)?,
    )?;
    out.set_name_and_value(
        3,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(res.log_likelihood)?,
    )?;
    out.set_name_and_value(
        4,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_polychoric_matrix(data: RealSexp, zero_add: Option<f64>) -> savvy::Result<Sexp> {
    let mref = real_matrix_as_mat_ref(&data, "data")?;
    let col_names = extract_matrix_colnames(&data, mref.ncols());
    let za = match zero_add {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "zero_add")?),
    };
    let res = polychoric_matrix_from_mat(mref, za).map_err(so_err)?;
    polychoric_matrix_to_r(&res, col_names.as_deref())
}

#[savvy]
fn rs_multivar_polychoric_matrix_list(
    columns: ListSexp,
    zero_add: Option<f64>,
) -> savvy::Result<Sexp> {
    let mut cols = Vec::with_capacity(columns.len());
    let mut names = Vec::with_capacity(columns.len());
    let mut has_names = false;
    for (idx, (nm, sexp)) in columns.iter().enumerate() {
        if !nm.is_empty() {
            has_names = true;
            names.push(nm.to_owned());
        } else {
            names.push(format!("V{}", idx + 1));
        }
        cols.push(extract_ordinal_dense(
            sexp,
            &format!("data[[{}]]", idx + 1),
        )?);
    }
    let za = match zero_add {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "zero_add")?),
    };
    let res = polychoric_matrix(&cols, za).map_err(so_err)?;
    let col_names = if has_names {
        Some(names.as_slice())
    } else {
        None
    };
    polychoric_matrix_to_r(&res, col_names)
}

// --- Multidimensional IRT (`MirtHandle`) & DIF ---

fn person_score_to_r(res: &PersonScoreResult) -> savvy::Result<Sexp> {
    let f_names: Vec<String> = (1..=res.scores.ncols()).map(|d| format!("F{d}")).collect();
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(
        0,
        "scores",
        mat_to_r_matrix(res.scores.as_ref(), None, Some(&f_names))?,
    )?;
    out.set_name_and_value(
        1,
        "std_errors",
        mat_to_r_matrix(res.std_errors.as_ref(), None, Some(&f_names))?,
    )?;
    out.set_name_and_value(
        2,
        "at_boundary",
        OwnedLogicalSexp::try_from_slice(&res.at_boundary)?,
    )?;
    Ok(out.into())
}

#[savvy]
struct MirtHandle {
    fit: MirtFit,
    item_names: Vec<String>,
}

#[savvy]
impl MirtHandle {
    fn fit(
        responses: RealSexp,
        n_factors: i32,
        algorithm: &str,
        estimate_factor_cov: bool,
        rasch_fixed_slope: bool,
        max_iter: i32,
        tol: f64,
        mhrm_burnin: i32,
        mhrm_iter: i32,
        mhrm_avg: i32,
        mhrm_step_power: f64,
        seed: i32,
        item_types: Option<StringSexp>,
        n_quad: Option<i32>,
        factor_mask: Option<Sexp>,
        guessing_prior: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let mat = real_matrix_allow_nan_as_mat(&responses, "responses")?;
        let item_names = extract_matrix_colnames(&responses, mat.ncols())
            .unwrap_or_else(|| (1..=mat.ncols()).map(|j| format!("Item{j}")).collect());
        let nq = match n_quad {
            None => None,
            Some(v) => Some(validate_positive_usize(v, "n_quad")?),
        };
        let mask = match factor_mask {
            None => None,
            Some(s) => Some(extract_bool_matrix_2d(s, "factor_mask")?),
        };
        let cfg = MirtConfig {
            n_factors: validate_positive_usize(n_factors, "n_factors")?,
            item_types: parse_mirt_item_types(item_types)?,
            algorithm: parse_mirt_algorithm(algorithm)?,
            n_quad: nq,
            factor_mask: mask,
            estimate_factor_cov,
            rasch_fixed_slope,
            guessing_prior: parse_guessing_prior(guessing_prior)?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            mhrm_burnin: validate_nonneg_usize(mhrm_burnin, "mhrm_burnin")?,
            mhrm_iter: validate_positive_usize(mhrm_iter, "mhrm_iter")?,
            mhrm_avg: validate_positive_usize(mhrm_avg, "mhrm_avg")?,
            mhrm_step_power: validate_scalar_f64(mhrm_step_power, "mhrm_step_power")?,
            seed: validate_seed(seed)?,
        };
        let fit = MirtModel::fit(mat.as_ref(), &cfg).map_err(so_err)?;
        Ok(Self { fit, item_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let f_names: Vec<String> = (1..=self.fit.n_factors).map(|d| format!("F{d}")).collect();
        let slopes = Mat::from_fn(self.fit.n_items, self.fit.n_factors, |j, d| {
            self.fit.items[j].slopes[d]
        });
        let mut items_list = OwnedListSexp::new(self.fit.n_items, true)?;
        for (j, item) in self.fit.items.iter().enumerate() {
            let mut it = OwnedListSexp::new(7, true)?;
            it.set_name_and_value(
                0,
                "item_type",
                OwnedStringSexp::try_from_scalar(item_type_label(item.item_type))?,
            )?;
            it.set_name_and_value(
                1,
                "n_categories",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(item.n_categories))?,
            )?;
            it.set_name_and_value(2, "slopes", OwnedRealSexp::try_from_slice(&item.slopes)?)?;
            it.set_name_and_value(
                3,
                "intercepts",
                OwnedRealSexp::try_from_slice(&item.intercepts)?,
            )?;
            it.set_name_and_value(
                4,
                "guessing",
                OwnedRealSexp::try_from_scalar(item.guessing)?,
            )?;
            it.set_name_and_value(
                5,
                "upper_asymptote",
                OwnedRealSexp::try_from_scalar(item.upper_asymptote)?,
            )?;
            match item.difficulty {
                Some(b) => {
                    it.set_name_and_value(6, "difficulty", OwnedRealSexp::try_from_scalar(b)?)?
                }
                None => it.set_name_and_value(6, "difficulty", NullSexp)?,
            }
            items_list.set_name_and_value(j, &self.item_names[j], it)?;
        }

        let mut mask_flat = Vec::with_capacity(self.fit.n_items * self.fit.n_factors);
        for d in 0..self.fit.n_factors {
            for row in self.fit.free_slope_mask.iter().take(self.fit.n_items) {
                mask_flat.push(row[d]);
            }
        }
        let mut mask_sexp = OwnedLogicalSexp::try_from_slice(&mask_flat)?;
        mask_sexp.set_dim(&[self.fit.n_items, self.fit.n_factors])?;

        let mut out = OwnedListSexp::new(15, true)?;
        out.set_name_and_value(
            0,
            "n_factors",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_factors))?,
        )?;
        out.set_name_and_value(
            1,
            "n_items",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_items))?,
        )?;
        out.set_name_and_value(
            2,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(3, "items", items_list)?;
        out.set_name_and_value(
            4,
            "slopes",
            mat_to_r_matrix(slopes.as_ref(), Some(&self.item_names), Some(&f_names))?,
        )?;
        out.set_name_and_value(
            5,
            "factor_cov",
            mat_to_r_matrix(self.fit.factor_cov.as_ref(), Some(&f_names), Some(&f_names))?,
        )?;
        out.set_name_and_value(6, "free_slope_mask", mask_sexp)?;
        out.set_name_and_value(
            7,
            "n_free_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_free_params))?,
        )?;
        out.set_name_and_value(
            8,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(9, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(10, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(
            11,
            "algorithm",
            OwnedStringSexp::try_from_scalar(mirt_algorithm_label(self.fit.algorithm))?,
        )?;
        out.set_name_and_value(
            12,
            "n_quad",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_quad))?,
        )?;
        out.set_name_and_value(13, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            14,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        Ok(out.into())
    }

    fn item_probs(&self, item_idx: i32, theta: RealSexp) -> savvy::Result<Sexp> {
        let idx = validate_positive_usize(item_idx, "item_idx")? - 1;
        let th = validate_finite_real_slice("theta", theta.as_slice())?;
        let probs = self.fit.item_probs(idx, th).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn item_information(&self, item_idx: i32, theta: RealSexp) -> savvy::Result<Sexp> {
        let idx = validate_positive_usize(item_idx, "item_idx")? - 1;
        let th = validate_finite_real_slice("theta", theta.as_slice())?;
        let info = self.fit.item_information(idx, th).map_err(so_err)?;
        mat_to_r_matrix(info.as_ref(), None, None)
    }

    fn test_information(&self, theta: RealSexp) -> savvy::Result<Sexp> {
        let th = validate_finite_real_slice("theta", theta.as_slice())?;
        let info = self.fit.test_information(th).map_err(so_err)?;
        mat_to_r_matrix(info.as_ref(), None, None)
    }

    fn score_eap(&self, responses: RealSexp) -> savvy::Result<Sexp> {
        let mat = real_matrix_allow_nan_as_mat(&responses, "responses")?;
        let res = self.fit.score_eap(mat.as_ref()).map_err(so_err)?;
        person_score_to_r(&res)
    }

    fn score_map(&self, responses: RealSexp) -> savvy::Result<Sexp> {
        let mat = real_matrix_allow_nan_as_mat(&responses, "responses")?;
        let res = self.fit.score_map(mat.as_ref()).map_err(so_err)?;
        person_score_to_r(&res)
    }

    fn score_mle(&self, responses: RealSexp) -> savvy::Result<Sexp> {
        let mat = real_matrix_allow_nan_as_mat(&responses, "responses")?;
        let res = self.fit.score_mle(mat.as_ref()).map_err(so_err)?;
        person_score_to_r(&res)
    }

    fn item_fit_s_chi2(&self, responses: RealSexp) -> savvy::Result<Sexp> {
        let mat = real_matrix_allow_nan_as_mat(&responses, "responses")?;
        let rows = self.fit.item_fit_s_chi2(mat.as_ref()).map_err(so_err)?;
        let n = rows.len();
        let mut idx_v = Vec::with_capacity(n);
        let mut stat_v = Vec::with_capacity(n);
        let mut df_v = Vec::with_capacity(n);
        let mut p_v = Vec::with_capacity(n);
        let mut bins_v = Vec::with_capacity(n);
        for r in rows {
            idx_v.push(usize_to_i32(r.item_index + 1));
            stat_v.push(r.s_chi2);
            df_v.push(usize_to_i32(r.df));
            p_v.push(r.p_value);
            bins_v.push(usize_to_i32(r.n_bins));
        }
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "item_index", OwnedIntegerSexp::try_from_slice(&idx_v)?)?;
        out.set_name_and_value(1, "s_chi2", OwnedRealSexp::try_from_slice(&stat_v)?)?;
        out.set_name_and_value(2, "df", OwnedIntegerSexp::try_from_slice(&df_v)?)?;
        out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_slice(&p_v)?)?;
        out.set_name_and_value(4, "n_bins", OwnedIntegerSexp::try_from_slice(&bins_v)?)?;
        Ok(out.into())
    }

    fn m2_fit(&self, responses: RealSexp) -> savvy::Result<Sexp> {
        let mat = real_matrix_allow_nan_as_mat(&responses, "responses")?;
        let res = self.fit.m2_fit(mat.as_ref()).map_err(so_err)?;
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(0, "m2", OwnedRealSexp::try_from_scalar(res.m2)?)?;
        out.set_name_and_value(
            1,
            "df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df))?,
        )?;
        out.set_name_and_value(2, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
        out.set_name_and_value(3, "rmsea2", OwnedRealSexp::try_from_scalar(res.rmsea2)?)?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_multivar_mantel_haenszel_dif(
    responses: RealSexp,
    focal_mask: Sexp,
    yates_correction: bool,
) -> savvy::Result<Sexp> {
    let r_ref = real_matrix_as_mat_ref(&responses, "responses")?;
    let fmask = validate_bool_event_sexp(focal_mask, "focal_mask")?;
    let rows = mantel_haenszel_dif(r_ref, &fmask, yates_correction).map_err(so_err)?;
    let n = rows.len();
    let mut item_idx = Vec::with_capacity(n);
    let mut alpha_mh = Vec::with_capacity(n);
    let mut delta_mh = Vec::with_capacity(n);
    let mut log_alpha_se = Vec::with_capacity(n);
    let mut chi2 = Vec::with_capacity(n);
    let mut p_val = Vec::with_capacity(n);
    let mut flags = Vec::with_capacity(n);
    for r in rows {
        item_idx.push(usize_to_i32(r.item_index + 1));
        alpha_mh.push(r.alpha_mh);
        delta_mh.push(r.delta_mh);
        log_alpha_se.push(r.log_alpha_se);
        chi2.push(r.chi2);
        p_val.push(r.p_value);
        flags.push(ets_dif_flag_label(r.ets_flag));
    }
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar("mantel_haenszel")?,
    )?;
    out.set_name_and_value(
        1,
        "item_index",
        OwnedIntegerSexp::try_from_slice(&item_idx)?,
    )?;
    out.set_name_and_value(2, "alpha_mh", OwnedRealSexp::try_from_slice(&alpha_mh)?)?;
    out.set_name_and_value(3, "delta_mh", OwnedRealSexp::try_from_slice(&delta_mh)?)?;
    out.set_name_and_value(
        4,
        "log_alpha_se",
        OwnedRealSexp::try_from_slice(&log_alpha_se)?,
    )?;
    out.set_name_and_value(5, "chi2", OwnedRealSexp::try_from_slice(&chi2)?)?;
    out.set_name_and_value(6, "p_value", OwnedRealSexp::try_from_slice(&p_val)?)?;
    out.set_name_and_value(7, "ets_flag", OwnedStringSexp::try_from_slice(&flags)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_multivar_lr_dif(
    responses: RealSexp,
    focal_mask: Sexp,
    dif_type: &str,
    n_factors: i32,
    rasch_fixed_slope: bool,
    max_iter: i32,
    tol: f64,
    item_types: Option<StringSexp>,
    n_quad: Option<i32>,
    factor_mask: Option<Sexp>,
    guessing_prior: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let mat = real_matrix_allow_nan_as_mat(&responses, "responses")?;
    let fmask = validate_bool_event_sexp(focal_mask, "focal_mask")?;
    let dt = parse_dif_type(dif_type)?;
    let nq = match n_quad {
        None => None,
        Some(v) => Some(validate_positive_usize(v, "n_quad")?),
    };
    let mask = match factor_mask {
        None => None,
        Some(s) => Some(extract_bool_matrix_2d(s, "factor_mask")?),
    };
    let cfg = MirtConfig {
        n_factors: validate_positive_usize(n_factors, "n_factors")?,
        item_types: parse_mirt_item_types(item_types)?,
        algorithm: MirtAlgorithm::Em,
        n_quad: nq,
        factor_mask: mask,
        estimate_factor_cov: false,
        rasch_fixed_slope,
        guessing_prior: parse_guessing_prior(guessing_prior)?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        ..MirtConfig::default()
    };
    let rows = lr_dif(mat.as_ref(), &fmask, &cfg, dt).map_err(so_err)?;
    let n = rows.len();
    let mut item_idx = Vec::with_capacity(n);
    let mut g2 = Vec::with_capacity(n);
    let mut df = Vec::with_capacity(n);
    let mut p_val = Vec::with_capacity(n);
    let mut p_adj = Vec::with_capacity(n);
    for r in rows {
        item_idx.push(usize_to_i32(r.item_index + 1));
        g2.push(r.g2);
        df.push(usize_to_i32(r.df));
        p_val.push(r.p_value);
        p_adj.push(r.p_value_adj);
    }
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar("likelihood_ratio")?,
    )?;
    out.set_name_and_value(
        1,
        "dif_type",
        OwnedStringSexp::try_from_scalar(dif_type_label(dt))?,
    )?;
    out.set_name_and_value(
        2,
        "item_index",
        OwnedIntegerSexp::try_from_slice(&item_idx)?,
    )?;
    out.set_name_and_value(3, "g2", OwnedRealSexp::try_from_slice(&g2)?)?;
    out.set_name_and_value(4, "df", OwnedIntegerSexp::try_from_slice(&df)?)?;
    out.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_slice(&p_val)?)?;
    out.set_name_and_value(6, "p_value_adj", OwnedRealSexp::try_from_slice(&p_adj)?)?;
    Ok(out.into())
}

// --- Latent Class Analysis (`LcaHandle`), Latent Profile Analysis (`LpaHandle`) & BLRT ---

fn blrt_result_to_r(res: &BlrtResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "c_null",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.c_null))?,
    )?;
    out.set_name_and_value(
        1,
        "c_alt",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.c_alt))?,
    )?;
    out.set_name_and_value(2, "ll_null", OwnedRealSexp::try_from_scalar(res.ll_null)?)?;
    out.set_name_and_value(3, "ll_alt", OwnedRealSexp::try_from_scalar(res.ll_alt)?)?;
    out.set_name_and_value(4, "lr_stat", OwnedRealSexp::try_from_scalar(res.lr_stat)?)?;
    out.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        6,
        "n_boot",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_boot))?,
    )?;
    out.set_name_and_value(
        7,
        "boot_lr_stats",
        OwnedRealSexp::try_from_slice(&res.boot_lr_stats)?,
    )?;
    out.set_name_and_value(
        8,
        "test_name",
        OwnedStringSexp::try_from_scalar(&res.test.test_name)?,
    )?;
    Ok(out.into())
}

#[savvy]
struct LcaHandle {
    fit: LcaFit,
    item_names: Vec<String>,
}

#[savvy]
impl LcaHandle {
    fn fit(
        y: RealSexp,
        n_classes: i32,
        dirichlet_prior: f64,
        n_init: i32,
        max_iter: i32,
        tol: f64,
        seed: i32,
        n_categories: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y_ref = real_matrix_as_mat_ref(&y, "y")?;
        let item_names = extract_matrix_colnames(&y, y_ref.ncols())
            .unwrap_or_else(|| (1..=y_ref.ncols()).map(|j| format!("Item{j}")).collect());
        let cats = match n_categories {
            None => None,
            Some(s) => Some(validate_nonneg_usize_sexp(s, "n_categories")?),
        };
        let cfg = LcaConfig {
            n_classes: validate_positive_usize(n_classes, "n_classes")?,
            n_categories: cats,
            dirichlet_prior: validate_scalar_f64(dirichlet_prior, "dirichlet_prior")?,
            n_init: validate_positive_usize(n_init, "n_init")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            seed: validate_seed(seed)?,
        };
        let fit = LcaModel::fit(y_ref, &cfg).map_err(so_err)?;
        Ok(Self { fit, item_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let c_names: Vec<String> = (1..=self.fit.n_classes)
            .map(|c| format!("Class{c}"))
            .collect();
        let n_cats_i: Vec<i32> = self
            .fit
            .n_categories
            .iter()
            .map(|&k| usize_to_i32(k))
            .collect();
        let pred_1: Vec<i32> = self
            .fit
            .predicted_class
            .iter()
            .map(|&c| usize_to_i32(c + 1))
            .collect();
        let mut probs_list = OwnedListSexp::new(self.fit.item_probs.len(), true)?;
        for (j, mat) in self.fit.item_probs.iter().enumerate() {
            let cat_names: Vec<String> = (0..mat.ncols()).map(|k| format!("Cat{k}")).collect();
            probs_list.set_name_and_value(
                j,
                &self.item_names[j],
                mat_to_r_matrix(mat.as_ref(), Some(&c_names), Some(&cat_names))?,
            )?;
        }
        let mut out = OwnedListSexp::new(19, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_items",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_items))?,
        )?;
        out.set_name_and_value(
            2,
            "n_classes",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_classes))?,
        )?;
        out.set_name_and_value(
            3,
            "n_categories",
            OwnedIntegerSexp::try_from_slice(&n_cats_i)?,
        )?;
        out.set_name_and_value(
            4,
            "class_probs",
            OwnedRealSexp::try_from_slice(&self.fit.class_probs)?,
        )?;
        out.set_name_and_value(5, "item_probs", probs_list)?;
        out.set_name_and_value(
            6,
            "responsibilities",
            mat_to_r_matrix(self.fit.responsibilities.as_ref(), None, Some(&c_names))?,
        )?;
        out.set_name_and_value(
            7,
            "predicted_class",
            OwnedIntegerSexp::try_from_slice(&pred_1)?,
        )?;
        out.set_name_and_value(
            8,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(
            9,
            "n_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_params))?,
        )?;
        out.set_name_and_value(10, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(11, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(12, "abic", OwnedRealSexp::try_from_scalar(self.fit.abic)?)?;
        out.set_name_and_value(
            13,
            "entropy",
            OwnedRealSexp::try_from_scalar(self.fit.entropy)?,
        )?;
        out.set_name_and_value(
            14,
            "g2_stat",
            OwnedRealSexp::try_from_scalar(self.fit.g2_stat)?,
        )?;
        out.set_name_and_value(
            15,
            "pearson_chi2",
            OwnedRealSexp::try_from_scalar(self.fit.pearson_chi2)?,
        )?;
        out.set_name_and_value(
            16,
            "df_gof",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.df_gof))?,
        )?;
        out.set_name_and_value(17, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            18,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, y_new: RealSexp) -> savvy::Result<Sexp> {
        let y_ref = real_matrix_as_mat_ref(&y_new, "newdata")?;
        let cls = self.fit.predict(y_ref).map_err(so_err)?;
        let out: Vec<i32> = cls.into_iter().map(|c| usize_to_i32(c + 1)).collect();
        Ok(OwnedIntegerSexp::try_from_slice(&out)?.into())
    }

    fn predict_proba(&self, y_new: RealSexp) -> savvy::Result<Sexp> {
        let y_ref = real_matrix_as_mat_ref(&y_new, "newdata")?;
        let probs = self.fit.predict_proba(y_ref).map_err(so_err)?;
        let c_names: Vec<String> = (1..=self.fit.n_classes)
            .map(|c| format!("Class{c}"))
            .collect();
        mat_to_r_matrix(probs.as_ref(), None, Some(&c_names))
    }
}

#[savvy]
fn rs_multivar_lca_blrt(
    y: RealSexp,
    c_null: i32,
    n_boot: i32,
    dirichlet_prior: f64,
    n_init: i32,
    max_iter: i32,
    tol: f64,
    seed: i32,
    n_categories: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let y_ref = real_matrix_as_mat_ref(&y, "y")?;
    let c0 = validate_positive_usize(c_null, "c_null")?;
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let cats = match n_categories {
        None => None,
        Some(s) => Some(validate_nonneg_usize_sexp(s, "n_categories")?),
    };
    let cfg = LcaConfig {
        n_classes: c0,
        n_categories: cats,
        dirichlet_prior: validate_scalar_f64(dirichlet_prior, "dirichlet_prior")?,
        n_init: validate_positive_usize(n_init, "n_init")?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        seed: validate_seed(seed)?,
    };
    let res = LcaModel::blrt(y_ref, c0, nb, &cfg).map_err(so_err)?;
    blrt_result_to_r(&res)
}

#[savvy]
struct LpaHandle {
    fit: LpaFit,
    col_names: Vec<String>,
}

#[savvy]
impl LpaHandle {
    fn fit(
        x: RealSexp,
        n_profiles: i32,
        profile: &str,
        reg_covar: f64,
        n_init: i32,
        max_iter: i32,
        tol: f64,
        seed: i32,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let col_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
        let cfg = LpaConfig {
            n_profiles: validate_positive_usize(n_profiles, "n_profiles")?,
            profile: parse_lpa_cov_profile(profile)?,
            reg_covar: validate_scalar_f64(reg_covar, "reg_covar")?,
            n_init: validate_positive_usize(n_init, "n_init")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            seed: validate_seed(seed)?,
        };
        let fit = LpaModel::fit(x_ref, &cfg).map_err(so_err)?;
        Ok(Self { fit, col_names })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let p_names: Vec<String> = (1..=self.fit.n_profiles)
            .map(|c| format!("Profile{c}"))
            .collect();
        let pred_1: Vec<i32> = self
            .fit
            .predicted_profile
            .iter()
            .map(|&c| usize_to_i32(c + 1))
            .collect();
        let mut out = OwnedListSexp::new(17, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_features))?,
        )?;
        out.set_name_and_value(
            2,
            "n_profiles",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_profiles))?,
        )?;
        out.set_name_and_value(
            3,
            "profile",
            OwnedStringSexp::try_from_scalar(lpa_cov_profile_label(self.fit.profile))?,
        )?;
        out.set_name_and_value(
            4,
            "weights",
            OwnedRealSexp::try_from_slice(&self.fit.weights)?,
        )?;
        out.set_name_and_value(
            5,
            "means",
            mat_to_r_matrix(
                self.fit.means.as_ref(),
                Some(&p_names),
                Some(&self.col_names),
            )?,
        )?;
        out.set_name_and_value(
            6,
            "covariances",
            vec_mat_to_r_array3(&self.fit.covariances)?,
        )?;
        out.set_name_and_value(
            7,
            "responsibilities",
            mat_to_r_matrix(self.fit.responsibilities.as_ref(), None, Some(&p_names))?,
        )?;
        out.set_name_and_value(
            8,
            "predicted_profile",
            OwnedIntegerSexp::try_from_slice(&pred_1)?,
        )?;
        out.set_name_and_value(
            9,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(
            10,
            "n_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_params))?,
        )?;
        out.set_name_and_value(11, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(12, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(13, "abic", OwnedRealSexp::try_from_scalar(self.fit.abic)?)?;
        out.set_name_and_value(
            14,
            "entropy",
            OwnedRealSexp::try_from_scalar(self.fit.entropy)?,
        )?;
        out.set_name_and_value(15, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            16,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let prof = self.fit.predict(x_ref).map_err(so_err)?;
        let out: Vec<i32> = prof.into_iter().map(|c| usize_to_i32(c + 1)).collect();
        Ok(OwnedIntegerSexp::try_from_slice(&out)?.into())
    }

    fn predict_proba(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let probs = self.fit.predict_proba(x_ref).map_err(so_err)?;
        let p_names: Vec<String> = (1..=self.fit.n_profiles)
            .map(|c| format!("Profile{c}"))
            .collect();
        mat_to_r_matrix(probs.as_ref(), None, Some(&p_names))
    }
}

#[savvy]
fn rs_multivar_lpa_blrt(
    x: RealSexp,
    c_null: i32,
    n_boot: i32,
    profile: &str,
    reg_covar: f64,
    n_init: i32,
    max_iter: i32,
    tol: f64,
    seed: i32,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let c0 = validate_positive_usize(c_null, "c_null")?;
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let cfg = LpaConfig {
        n_profiles: c0,
        profile: parse_lpa_cov_profile(profile)?,
        reg_covar: validate_scalar_f64(reg_covar, "reg_covar")?,
        n_init: validate_positive_usize(n_init, "n_init")?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        seed: validate_seed(seed)?,
    };
    let res = LpaModel::blrt(x_ref, c0, nb, &cfg).map_err(so_err)?;
    blrt_result_to_r(&res)
}

// --- Compositional Data Analysis (CoDA — all 14 functions) ---

#[savvy]
fn rs_multivar_coda_closure(x: RealSexp, kappa: f64) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let col_names = extract_matrix_colnames(&x, x_ref.ncols());
    let k = validate_scalar_f64(kappa, "kappa")?;
    let res = closure(x_ref, k).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, col_names.as_deref())
}

#[savvy]
fn rs_multivar_coda_replace_zeros(
    x: RealSexp,
    detection_limits: RealSexp,
    kappa: f64,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let col_names = extract_matrix_colnames(&x, x_ref.ncols());
    let dl = validate_finite_real_slice("detection_limits", detection_limits.as_slice())?;
    let k = validate_scalar_f64(kappa, "kappa")?;
    let res = replace_zeros_multiplicative(x_ref, dl, k).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, col_names.as_deref())
}

#[savvy]
fn rs_multivar_coda_clr(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let col_names = extract_matrix_colnames(&x, x_ref.ncols());
    let res = clr(x_ref).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, col_names.as_deref())
}

#[savvy]
fn rs_multivar_coda_inv_clr(z: RealSexp, kappa: f64) -> savvy::Result<Sexp> {
    let z_ref = real_matrix_as_mat_ref(&z, "z")?;
    let col_names = extract_matrix_colnames(&z, z_ref.ncols());
    let k = validate_scalar_f64(kappa, "kappa")?;
    let res = inv_clr(z_ref, k).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, col_names.as_deref())
}

#[savvy]
fn rs_multivar_coda_alr(x: RealSexp, ref_idx: Option<i32>) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let r = match ref_idx {
        None => None,
        Some(v) => Some(validate_positive_usize(v, "ref_idx")? - 1),
    };
    let res = alr(x_ref, r).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, None)
}

#[savvy]
fn rs_multivar_coda_inv_alr(y: RealSexp, kappa: f64, ref_idx: Option<i32>) -> savvy::Result<Sexp> {
    let y_ref = real_matrix_as_mat_ref(&y, "y")?;
    let k = validate_scalar_f64(kappa, "kappa")?;
    let r = match ref_idx {
        None => None,
        Some(v) => Some(validate_positive_usize(v, "ref_idx")? - 1),
    };
    let res = inv_alr(y_ref, r, k).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, None)
}

#[savvy]
fn rs_multivar_coda_ilr_basis_matrix(
    d: i32,
    basis: &str,
    sbp: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let du = validate_positive_usize(d, "d")?;
    let ilr_basis = parse_ilr_basis(basis, sbp)?;
    let psi = ilr_basis_matrix(du, &ilr_basis).map_err(so_err)?;
    mat_to_r_matrix(psi.as_ref(), None, None)
}

#[savvy]
fn rs_multivar_coda_ilr(x: RealSexp, basis: &str, sbp: Option<Sexp>) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let ilr_basis = parse_ilr_basis(basis, sbp)?;
    let res = ilr(x_ref, &ilr_basis).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, None)
}

#[savvy]
fn rs_multivar_coda_inv_ilr(
    v: RealSexp,
    basis: &str,
    kappa: f64,
    sbp: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let v_ref = real_matrix_as_mat_ref(&v, "v")?;
    let k = validate_scalar_f64(kappa, "kappa")?;
    let ilr_basis = parse_ilr_basis(basis, sbp)?;
    let res = inv_ilr(v_ref, &ilr_basis, k).map_err(so_err)?;
    mat_to_r_matrix(res.as_ref(), None, None)
}

#[savvy]
fn rs_multivar_coda_aitchison_distance(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let d = aitchison_distance(xs, ys).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(d)?.into())
}

#[savvy]
fn rs_multivar_coda_aitchison_center(x: RealSexp, kappa: f64) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let k = validate_scalar_f64(kappa, "kappa")?;
    let cen = aitchison_center(x_ref, k).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&cen)?.into())
}

#[savvy]
fn rs_multivar_coda_variation_matrix(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let col_names = extract_matrix_colnames(&x, x_ref.ncols());
    let t_mat = variation_matrix(x_ref).map_err(so_err)?;
    mat_to_r_matrix(t_mat.as_ref(), col_names.as_deref(), col_names.as_deref())
}

#[savvy]
struct CompositionalRegHandle {
    fit: CompositionalRegressionFit,
    part_names: Vec<String>,
    pred_names: Vec<String>,
}

#[savvy]
impl CompositionalRegHandle {
    fn fit(
        y_comp: RealSexp,
        x: RealSexp,
        basis: &str,
        kappa: f64,
        sbp: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y_ref = real_matrix_as_mat_ref(&y_comp, "y_comp")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let k = validate_scalar_f64(kappa, "kappa")?;
        let ilr_basis = parse_ilr_basis(basis, sbp)?;
        let part_names = extract_matrix_colnames(&y_comp, y_ref.ncols())
            .unwrap_or_else(|| (1..=y_ref.ncols()).map(|j| format!("Part{j}")).collect());
        let mut pred_names = Vec::with_capacity(x_ref.ncols() + 1);
        pred_names.push("(Intercept)".to_owned());
        let x_cols = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("X{j}")).collect());
        pred_names.extend(x_cols);
        let fit = compositional_regression(y_ref, x_ref, &ilr_basis, k).map_err(so_err)?;
        Ok(Self {
            fit,
            part_names,
            pred_names,
        })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let ilr_names: Vec<String> = (1..self.fit.n_parts).map(|k| format!("ILR{k}")).collect();
        let mut out = OwnedListSexp::new(12, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_parts",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_parts))?,
        )?;
        out.set_name_and_value(
            2,
            "n_predictors",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_predictors))?,
        )?;
        out.set_name_and_value(
            3,
            "basis",
            OwnedStringSexp::try_from_scalar(ilr_basis_label(&self.fit.basis))?,
        )?;
        out.set_name_and_value(4, "kappa", OwnedRealSexp::try_from_scalar(self.fit.kappa)?)?;
        out.set_name_and_value(
            5,
            "ilr_coef",
            mat_to_r_matrix(
                self.fit.ilr_coef.as_ref(),
                Some(&self.pred_names),
                Some(&ilr_names),
            )?,
        )?;
        out.set_name_and_value(
            6,
            "clr_coef",
            mat_to_r_matrix(
                self.fit.clr_coef.as_ref(),
                Some(&self.pred_names),
                Some(&self.part_names),
            )?,
        )?;
        out.set_name_and_value(
            7,
            "fitted_comp",
            mat_to_r_matrix(self.fit.fitted_comp.as_ref(), None, Some(&self.part_names))?,
        )?;
        out.set_name_and_value(
            8,
            "residuals_ilr",
            mat_to_r_matrix(self.fit.residuals_ilr.as_ref(), None, Some(&ilr_names))?,
        )?;
        out.set_name_and_value(
            9,
            "r_squared_aitchison",
            OwnedRealSexp::try_from_scalar(self.fit.r_squared_aitchison)?,
        )?;
        out.set_name_and_value(
            10,
            "sse_aitchison",
            OwnedRealSexp::try_from_scalar(self.fit.sse_aitchison)?,
        )?;
        out.set_name_and_value(
            11,
            "sst_aitchison",
            OwnedRealSexp::try_from_scalar(self.fit.sst_aitchison)?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let pred = self.fit.predict(x_ref).map_err(so_err)?;
        mat_to_r_matrix(pred.as_ref(), None, Some(&self.part_names))
    }
}

#[savvy]
struct CompositionalPredHandle {
    fit: CompositionalPredictorFit,
}

#[savvy]
impl CompositionalPredHandle {
    fn fit(y: RealSexp, x_comp: RealSexp, basis: &str, sbp: Option<Sexp>) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x_comp, "x_comp")?;
        let ilr_basis = parse_ilr_basis(basis, sbp)?;
        let fit = compositional_predictor_regression(ys, x_ref, &ilr_basis).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(20, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_parts",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_parts))?,
        )?;
        out.set_name_and_value(
            2,
            "df_resid",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.df_resid))?,
        )?;
        out.set_name_and_value(
            3,
            "basis",
            OwnedStringSexp::try_from_scalar(ilr_basis_label(&self.fit.basis))?,
        )?;
        out.set_name_and_value(
            4,
            "intercept",
            OwnedRealSexp::try_from_scalar(self.fit.intercept)?,
        )?;
        out.set_name_and_value(
            5,
            "intercept_se",
            OwnedRealSexp::try_from_scalar(self.fit.intercept_se)?,
        )?;
        out.set_name_and_value(
            6,
            "intercept_t",
            OwnedRealSexp::try_from_scalar(self.fit.intercept_t)?,
        )?;
        out.set_name_and_value(
            7,
            "intercept_p",
            OwnedRealSexp::try_from_scalar(self.fit.intercept_p)?,
        )?;
        out.set_name_and_value(
            8,
            "ilr_coef",
            OwnedRealSexp::try_from_slice(&self.fit.ilr_coef)?,
        )?;
        out.set_name_and_value(
            9,
            "clr_coef",
            OwnedRealSexp::try_from_slice(&self.fit.clr_coef)?,
        )?;
        out.set_name_and_value(
            10,
            "clr_std_errors",
            OwnedRealSexp::try_from_slice(&self.fit.clr_std_errors)?,
        )?;
        out.set_name_and_value(
            11,
            "clr_t_stats",
            OwnedRealSexp::try_from_slice(&self.fit.clr_t_stats)?,
        )?;
        out.set_name_and_value(
            12,
            "clr_p_values",
            OwnedRealSexp::try_from_slice(&self.fit.clr_p_values)?,
        )?;
        out.set_name_and_value(13, "sigma", OwnedRealSexp::try_from_scalar(self.fit.sigma)?)?;
        out.set_name_and_value(
            14,
            "r_squared",
            OwnedRealSexp::try_from_scalar(self.fit.r_squared)?,
        )?;
        out.set_name_and_value(
            15,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(self.fit.adj_r_squared)?,
        )?;
        out.set_name_and_value(
            16,
            "f_stat",
            OwnedRealSexp::try_from_scalar(self.fit.f_stat)?,
        )?;
        out.set_name_and_value(
            17,
            "f_p_value",
            OwnedRealSexp::try_from_scalar(self.fit.f_p_value)?,
        )?;
        out.set_name_and_value(
            18,
            "fitted",
            OwnedRealSexp::try_from_slice(&self.fit.fitted)?,
        )?;
        out.set_name_and_value(
            19,
            "residuals",
            OwnedRealSexp::try_from_slice(&self.fit.residuals)?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, x_comp_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_comp_new, "newdata")?;
        let pred = self.fit.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&pred)?.into())
    }
}

// --- Simple & Multiple Correspondence Analysis (`CaHandle`, `McaHandle`) ---

#[savvy]
struct CaHandle {
    fit: CaFit,
}

#[savvy]
impl CaHandle {
    fn fit(table: RealSexp, n_components: Option<i32>) -> savvy::Result<Self> {
        let t_ref = real_matrix_as_mat_ref(&table, "table")?;
        let k = match n_components {
            None => None,
            Some(v) => Some(validate_positive_usize(v, "n_components")?),
        };
        let fit = CorrespondenceAnalysis::fit_ca(t_ref, k).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let d_names: Vec<String> = (1..=self.fit.n_components)
            .map(|k| format!("Dim{k}"))
            .collect();
        let mut out = OwnedListSexp::new(21, true)?;
        out.set_name_and_value(
            0,
            "n_rows",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_rows))?,
        )?;
        out.set_name_and_value(
            1,
            "n_cols",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_cols))?,
        )?;
        out.set_name_and_value(
            2,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_components))?,
        )?;
        out.set_name_and_value(
            3,
            "total_count",
            OwnedRealSexp::try_from_scalar(self.fit.total_count)?,
        )?;
        out.set_name_and_value(
            4,
            "row_masses",
            OwnedRealSexp::try_from_slice(&self.fit.row_masses)?,
        )?;
        out.set_name_and_value(
            5,
            "col_masses",
            OwnedRealSexp::try_from_slice(&self.fit.col_masses)?,
        )?;
        out.set_name_and_value(
            6,
            "singular_values",
            OwnedRealSexp::try_from_slice(&self.fit.singular_values)?,
        )?;
        out.set_name_and_value(
            7,
            "eigenvalues",
            OwnedRealSexp::try_from_slice(&self.fit.eigenvalues)?,
        )?;
        out.set_name_and_value(
            8,
            "explained_inertia_ratio",
            OwnedRealSexp::try_from_slice(&self.fit.explained_inertia_ratio)?,
        )?;
        out.set_name_and_value(
            9,
            "total_inertia",
            OwnedRealSexp::try_from_scalar(self.fit.total_inertia)?,
        )?;
        out.set_name_and_value(
            10,
            "chi2_stat",
            OwnedRealSexp::try_from_scalar(self.fit.chi2_stat)?,
        )?;
        out.set_name_and_value(
            11,
            "chi2_df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.chi2_df))?,
        )?;
        out.set_name_and_value(
            12,
            "chi2_p_value",
            OwnedRealSexp::try_from_scalar(self.fit.chi2_p_value)?,
        )?;
        out.set_name_and_value(
            13,
            "row_standard_coords",
            mat_to_r_matrix(self.fit.row_standard_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            14,
            "col_standard_coords",
            mat_to_r_matrix(self.fit.col_standard_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            15,
            "row_principal_coords",
            mat_to_r_matrix(self.fit.row_principal_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            16,
            "col_principal_coords",
            mat_to_r_matrix(self.fit.col_principal_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            17,
            "row_cos2",
            mat_to_r_matrix(self.fit.row_cos2.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            18,
            "col_cos2",
            mat_to_r_matrix(self.fit.col_cos2.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            19,
            "row_contrib",
            mat_to_r_matrix(self.fit.row_contrib.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            20,
            "col_contrib",
            mat_to_r_matrix(self.fit.col_contrib.as_ref(), None, Some(&d_names))?,
        )?;
        Ok(out.into())
    }

    fn project_supplementary_rows(&self, rows: RealSexp) -> savvy::Result<Sexp> {
        let r_ref = real_matrix_as_mat_ref(&rows, "rows")?;
        let d_names: Vec<String> = (1..=self.fit.n_components)
            .map(|k| format!("Dim{k}"))
            .collect();
        let proj = self.fit.project_supplementary_rows(r_ref).map_err(so_err)?;
        mat_to_r_matrix(proj.as_ref(), None, Some(&d_names))
    }

    fn project_supplementary_cols(&self, cols: RealSexp) -> savvy::Result<Sexp> {
        let c_ref = real_matrix_as_mat_ref(&cols, "cols")?;
        let d_names: Vec<String> = (1..=self.fit.n_components)
            .map(|k| format!("Dim{k}"))
            .collect();
        let proj = self.fit.project_supplementary_cols(c_ref).map_err(so_err)?;
        mat_to_r_matrix(proj.as_ref(), None, Some(&d_names))
    }
}

#[savvy]
struct McaHandle {
    fit: McaFit,
}

#[savvy]
impl McaHandle {
    fn fit(categories: RealSexp, method: &str, n_components: Option<i32>) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&categories, "categories")?;
        let mca_method = parse_mca_method(method)?;
        let k = match n_components {
            None => None,
            Some(v) => Some(validate_positive_usize(v, "n_components")?),
        };
        let fit = CorrespondenceAnalysis::fit_mca(c_ref, k, mca_method).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let d_names: Vec<String> = (1..=self.fit.n_components)
            .map(|k| format!("Dim{k}"))
            .collect();
        let n_cats_i: Vec<i32> = self
            .fit
            .n_categories_per_var
            .iter()
            .map(|&j| usize_to_i32(j))
            .collect();
        let mut out = OwnedListSexp::new(26, true)?;
        out.set_name_and_value(
            0,
            "method",
            OwnedStringSexp::try_from_scalar(mca_method_label(self.fit.method))?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            2,
            "n_vars",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_vars))?,
        )?;
        out.set_name_and_value(
            3,
            "n_categories_per_var",
            OwnedIntegerSexp::try_from_slice(&n_cats_i)?,
        )?;
        out.set_name_and_value(
            4,
            "total_categories",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.total_categories))?,
        )?;
        out.set_name_and_value(
            5,
            "n_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_components))?,
        )?;
        out.set_name_and_value(
            6,
            "singular_values",
            OwnedRealSexp::try_from_slice(&self.fit.singular_values)?,
        )?;
        out.set_name_and_value(
            7,
            "eigenvalues",
            OwnedRealSexp::try_from_slice(&self.fit.eigenvalues)?,
        )?;
        out.set_name_and_value(
            8,
            "indicator_eigenvalues",
            OwnedRealSexp::try_from_slice(&self.fit.indicator_eigenvalues)?,
        )?;
        out.set_name_and_value(
            9,
            "total_inertia",
            OwnedRealSexp::try_from_scalar(self.fit.total_inertia)?,
        )?;
        out.set_name_and_value(
            10,
            "explained_inertia_ratio",
            OwnedRealSexp::try_from_slice(&self.fit.explained_inertia_ratio)?,
        )?;
        out.set_name_and_value(
            11,
            "benzecri_eigenvalues",
            OwnedRealSexp::try_from_slice(&self.fit.benzecri_eigenvalues)?,
        )?;
        out.set_name_and_value(
            12,
            "benzecri_inertia_ratio",
            OwnedRealSexp::try_from_slice(&self.fit.benzecri_inertia_ratio)?,
        )?;
        out.set_name_and_value(
            13,
            "greenacre_total_inertia",
            OwnedRealSexp::try_from_scalar(self.fit.greenacre_total_inertia)?,
        )?;
        out.set_name_and_value(
            14,
            "greenacre_inertia_ratio",
            OwnedRealSexp::try_from_slice(&self.fit.greenacre_inertia_ratio)?,
        )?;
        out.set_name_and_value(
            15,
            "row_masses",
            OwnedRealSexp::try_from_slice(&self.fit.row_masses)?,
        )?;
        out.set_name_and_value(
            16,
            "col_masses",
            OwnedRealSexp::try_from_slice(&self.fit.col_masses)?,
        )?;
        out.set_name_and_value(
            17,
            "row_principal_coords",
            mat_to_r_matrix(self.fit.row_principal_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            18,
            "row_standard_coords",
            mat_to_r_matrix(self.fit.row_standard_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            19,
            "col_principal_coords",
            mat_to_r_matrix(self.fit.col_principal_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            20,
            "col_standard_coords",
            mat_to_r_matrix(self.fit.col_standard_coords.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            21,
            "row_cos2",
            mat_to_r_matrix(self.fit.row_cos2.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            22,
            "col_cos2",
            mat_to_r_matrix(self.fit.col_cos2.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            23,
            "row_contrib",
            mat_to_r_matrix(self.fit.row_contrib.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            24,
            "col_contrib",
            mat_to_r_matrix(self.fit.col_contrib.as_ref(), None, Some(&d_names))?,
        )?;
        out.set_name_and_value(
            25,
            "burt_matrix",
            mat_to_r_matrix(self.fit.burt_matrix.as_ref(), None, None)?,
        )?;
        Ok(out.into())
    }
}

// --- Multidimensional Scaling (`Mds`) ---

#[savvy]
fn rs_multivar_mds(
    dissimilarities: RealSexp,
    n_components: i32,
    method: &str,
    tie_handling: &str,
    n_init: i32,
    max_iter: i32,
    tol: f64,
    seed: i32,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let d_mat = real_matrix_allow_nan_as_mat(&dissimilarities, "dissimilarities")?;
    let w_mat = match weights {
        None => None,
        Some(w) => Some(real_matrix_as_mat_ref(&w, "weights")?.to_owned_mat()),
    };
    let cfg = MdsConfig {
        n_components: validate_positive_usize(n_components, "n_components")?,
        method: parse_mds_method(method)?,
        tie_handling: parse_mds_tie_handling(tie_handling)?,
        n_init: validate_positive_usize(n_init, "n_init")?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        seed: validate_seed(seed)?,
    };
    let fit =
        Mds::fit_weighted(d_mat.as_ref(), w_mat.as_ref().map(Mat::as_ref), &cfg).map_err(so_err)?;
    let d_names: Vec<String> = (1..=fit.n_components).map(|k| format!("Dim{k}")).collect();
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar(mds_method_label(fit.method))?,
    )?;
    out.set_name_and_value(
        1,
        "n_samples",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_samples))?,
    )?;
    out.set_name_and_value(
        2,
        "n_components",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_components))?,
    )?;
    out.set_name_and_value(
        3,
        "coords",
        mat_to_r_matrix(fit.coords.as_ref(), None, Some(&d_names))?,
    )?;
    match &fit.eigenvalues {
        Some(ev) => out.set_name_and_value(4, "eigenvalues", OwnedRealSexp::try_from_slice(ev)?)?,
        None => out.set_name_and_value(4, "eigenvalues", NullSexp)?,
    }
    match fit.gof_1 {
        Some(v) => out.set_name_and_value(5, "gof_1", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(5, "gof_1", NullSexp)?,
    }
    match fit.gof_2 {
        Some(v) => out.set_name_and_value(6, "gof_2", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(6, "gof_2", NullSexp)?,
    }
    out.set_name_and_value(
        7,
        "raw_stress",
        OwnedRealSexp::try_from_scalar(fit.raw_stress)?,
    )?;
    out.set_name_and_value(8, "stress_1", OwnedRealSexp::try_from_scalar(fit.stress_1)?)?;
    match fit.disparities_mat() {
        Some(dm) => {
            out.set_name_and_value(9, "disparities", mat_to_r_matrix(dm.as_ref(), None, None)?)?
        }
        None => out.set_name_and_value(9, "disparities", NullSexp)?,
    }
    out.set_name_and_value(
        10,
        "stress_history",
        OwnedRealSexp::try_from_slice(&fit.stress_history)?,
    )?;
    out.set_name_and_value(11, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        12,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    Ok(out.into())
}
