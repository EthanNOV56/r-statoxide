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
    savvy, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp,
    RealSexp, Sexp, StringSexp,
};
use so_multivar::{
    box_m_test, graphical_lasso, hotelling_t2_1samp, hotelling_t2_2samp, ledoit_wolf_cov, manova,
    mardia_normality_test, Cca, FactorAnalysis, FactorAnalysisConfig, FactorMethod, FactorRotation,
    FactorScoreMethod, FastIca, FastIcaConfig, GaussianMixture, GmmConfig, GmmCovType,
    HotellingResult, IcaAlgorithm, IcaFun, LdaModel, ManovaStat, Pca, PlsRegression, QdaModel,
    SemConfig, SemEstimator, SemModel, SemModelSpec, SemSeKind,
};

use crate::convert::{mat_to_r_matrix, scalar_bool, so_err, usize_to_i32};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, real_matrix_as_mat_ref, validate_finite_real_slice,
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
    fn fit(x: RealSexp, standardize: bool, n_components: Option<i32>) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let max_k = x_ref.nrows().min(x_ref.ncols());
        let k = match n_components {
            None => max_k,
            Some(v) => validate_positive_usize(v, "n_components")?,
        };
        let col_names = extract_matrix_colnames(&x, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
        let model = Pca::fit(x_ref, k, standardize).map_err(so_err)?;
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
