//! Regression handles (`so-reg`): OLS, GLM, Ridge, and Lasso/ElasticNet via `savvy`.

use std::collections::BTreeSet;

use savvy::{
    savvy, ListSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp,
    Sexp, StringSexp,
};
use so_core::{MissingPolicy, VcovKind};
use so_dist::{ContinuousDist, StudentT};
use so_formula::{Formula, FormulaEncoding};
use so_linalg::{col_to_vec, Mat};
use so_optim::CoordinateDescentConfig;
use so_reg::{
    ClusterSpec, ElasticNetModel, GlmConfig, GlmFit, GlmModel, LinearFit, OlsModel, RidgeModel,
    VcovRequest,
};
use so_special::norm_isf;

use crate::convert::{
    confint_matrix, level_to_alpha, mat_to_r_matrix, named_real_vec, opt_string_vec,
    parse_glm_family, parse_glm_link, parse_vcov_kind, scalar_bool, so_err,
};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, extract_r_table, parse_missing_policy,
    real_matrix_as_mat_ref, validate_finite_real_slice,
};

fn count_distinct_groups(ids: &[usize]) -> usize {
    let set: BTreeSet<usize> = ids.iter().copied().collect();
    set.len()
}

fn parse_opt_lags(lags: Option<i32>) -> savvy::Result<Option<usize>> {
    match lags {
        None => Ok(None),
        Some(v) if v < 0 => Err(savvy::Error::new(format!(
            "lags must be non-negative, got {v}"
        ))),
        Some(v) => Ok(Some(usize::try_from(v).unwrap_or(0))),
    }
}

fn subset_cluster_ids(
    cluster_opt: Option<Sexp>,
    kept_rows: Option<&[usize]>,
    orig_n: usize,
    active_n: usize,
) -> savvy::Result<Option<Vec<usize>>> {
    let Some(sexp) = cluster_opt else {
        return Ok(None);
    };
    if sexp.is_null() {
        return Ok(None);
    }
    let raw = extract_group_ids(sexp, "cluster")?;
    if raw.len() == active_n {
        return Ok(Some(raw));
    }
    if let Some(kept) = kept_rows {
        if raw.len() == orig_n {
            let sub: Vec<usize> = kept.iter().map(|&i| raw[i]).collect();
            return Ok(Some(sub));
        }
    }
    Err(savvy::Error::new(format!(
        "cluster length ({}) does not match observation count ({active_n})",
        raw.len()
    )))
}

fn apply_ols_vcov(
    base_fit: &LinearFit,
    x_design: &Mat<f64>,
    vcov_type: &str,
    lags: Option<i32>,
    cluster_ids: Option<&[usize]>,
) -> savvy::Result<LinearFit> {
    let lags_u = parse_opt_lags(lags)?;
    let n_groups = cluster_ids.map_or(0, count_distinct_groups);
    let kind = parse_vcov_kind(vcov_type, lags_u, n_groups)?;

    if matches!(kind, VcovKind::Homoskedastic) {
        if matches!(base_fit.vcov_kind, VcovKind::Homoskedastic) {
            return Ok(base_fit.clone());
        }
        let req = VcovRequest::new(VcovKind::Homoskedastic, base_fit.df_resid);
        return base_fit.with_vcov(x_design.as_ref(), &req).map_err(so_err);
    }

    let mut req = VcovRequest::new(kind, base_fit.df_resid);
    if matches!(kind, VcovKind::Clustered { .. }) {
        let ids = cluster_ids.ok_or_else(|| {
            savvy::Error::new("vcov = 'Cluster' requires a non-NULL `cluster` grouping vector")
        })?;
        req = req.with_cluster(ClusterSpec::OneWay(ids));
    }
    base_fit.with_vcov(x_design.as_ref(), &req).map_err(so_err)
}

fn ols_prediction_to_r(
    fit: &LinearFit,
    x_new: &Mat<f64>,
    interval: &str,
    level: f64,
) -> savvy::Result<Sexp> {
    let mode = interval.to_ascii_lowercase();
    if mode == "none" {
        let pred = fit.predict(x_new.as_ref()).map_err(so_err)?;
        return Ok(OwnedRealSexp::try_from_slice(&pred)?.into());
    }
    let alpha = level_to_alpha(level)?;
    let pred = fit
        .predict_with_intervals(x_new.as_ref(), alpha)
        .map_err(so_err)?;
    let (lwr, upr) = match mode.as_str() {
        "confidence" => (&pred.ci_lower, &pred.ci_upper),
        "prediction" => (&pred.pi_lower, &pred.pi_upper),
        other => {
            return Err(savvy::Error::new(format!(
                "invalid interval `{other}` (expected 'none', 'confidence', or 'prediction')"
            )));
        }
    };
    let n = pred.mean.len();
    let mut out = OwnedRealSexp::new(n * 3)?;
    {
        let buf = out.as_mut_slice();
        for i in 0..n {
            buf[i] = pred.mean[i];
            buf[n + i] = lwr[i];
            buf[2 * n + i] = upr[i];
        }
    }
    out.set_dim(&[n, 3])?;
    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, savvy::NullSexp)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(["fit", "lwr", "upr"])?)?;
    out.set_attrib("dimnames", dimnames.into())?;
    Ok(out.into())
}

#[savvy]
struct OlsHandle {
    fit: LinearFit,
    x_design: Mat<f64>,
    encoding: Option<FormulaEncoding>,
    kept_rows: Option<Vec<usize>>,
    orig_nrows: usize,
}

#[savvy]
impl OlsHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        vcov: &str,
        missing: &str,
        lags: Option<i32>,
        cluster: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, policy)?;
        let orig_nrows = table.nrows;
        let view = table.as_view()?;

        let parsed = Formula::parse(formula).map_err(so_err)?;
        let dm = parsed.materialize(&view, policy).map_err(so_err)?;
        let y_col = dm.y.as_ref().ok_or_else(|| {
            savvy::Error::new("so_ols requires a two-sided formula with a response variable")
        })?;
        let y = col_to_vec(y_col.as_ref());
        let base_fit = OlsModel::fit(dm.x.as_ref(), &y, Some(&dm.col_names)).map_err(so_err)?;
        let cluster_ids =
            subset_cluster_ids(cluster, Some(&dm.kept_rows), orig_nrows, base_fit.n_obs)?;
        let fit = apply_ols_vcov(&base_fit, &dm.x, vcov, lags, cluster_ids.as_deref())?;

        Ok(Self {
            fit,
            x_design: dm.x,
            encoding: Some(dm.encoding),
            kept_rows: Some(dm.kept_rows),
            orig_nrows,
        })
    }

    fn fit_matrix(
        x: RealSexp,
        y: RealSexp,
        vcov: &str,
        col_names: Option<StringSexp>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let base_fit = OlsModel::fit(x_ref, y_slice, names.as_deref()).map_err(so_err)?;
        let x_owned = x_ref.to_owned_mat();
        let cluster_ids = subset_cluster_ids(cluster, None, x_ref.nrows(), base_fit.n_obs)?;
        let fit = apply_ols_vcov(&base_fit, &x_owned, vcov, lags, cluster_ids.as_deref())?;

        Ok(Self {
            fit,
            x_design: x_owned,
            encoding: None,
            kept_rows: None,
            orig_nrows: x_ref.nrows(),
        })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.coefficients, &self.fit.col_names)
    }

    fn col_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(&self.fit.col_names)?.into())
    }

    fn vcov_matrix(
        &self,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let active = match vcov_type {
            Some(vt) => {
                let cluster_ids = subset_cluster_ids(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                apply_ols_vcov(&self.fit, &self.x_design, vt, lags, cluster_ids.as_deref())?
            }
            None => self.fit.clone(),
        };
        mat_to_r_matrix(
            active.vcov.as_ref(),
            Some(&active.col_names),
            Some(&active.col_names),
        )
    }

    fn coef_table(
        &self,
        level: f64,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let active = match vcov_type {
            Some(vt) => {
                let cluster_ids = subset_cluster_ids(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                apply_ols_vcov(&self.fit, &self.x_design, vt, lags, cluster_ids.as_deref())?
            }
            None => self.fit.clone(),
        };
        let crit = if active.df_resid.is_finite() && active.df_resid > 0.0 {
            StudentT::new(active.df_resid)
                .map_err(so_err)?
                .isf(0.5 * alpha)
        } else {
            norm_isf(0.5 * alpha)
        };
        let lower: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "term",
            OwnedStringSexp::try_from_slice(&active.col_names)?,
        )?;
        out.set_name_and_value(
            1,
            "estimate",
            OwnedRealSexp::try_from_slice(&active.coefficients)?,
        )?;
        out.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_slice(&active.std_errors)?,
        )?;
        out.set_name_and_value(
            3,
            "statistic",
            OwnedRealSexp::try_from_slice(&active.t_values)?,
        )?;
        out.set_name_and_value(
            4,
            "p_value",
            OwnedRealSexp::try_from_slice(&active.p_values)?,
        )?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(
            7,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(active.vcov_kind.to_string())?,
        )?;
        Ok(out.into())
    }

    fn confint(
        &self,
        level: f64,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let active = match vcov_type {
            Some(vt) => {
                let cluster_ids = subset_cluster_ids(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                apply_ols_vcov(&self.fit, &self.x_design, vt, lags, cluster_ids.as_deref())?
            }
            None => self.fit.clone(),
        };
        let crit = if active.df_resid.is_finite() && active.df_resid > 0.0 {
            StudentT::new(active.df_resid)
                .map_err(so_err)?
                .isf(0.5 * alpha)
        } else {
            norm_isf(0.5 * alpha)
        };
        let lower: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&active.col_names, &lower, &upper, level)
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.fitted)?.into())
    }

    fn residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.residuals)?.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(14, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(i32::try_from(self.fit.n_obs).unwrap_or(i32::MAX))?,
        )?;
        out.set_name_and_value(
            1,
            "rank",
            OwnedIntegerSexp::try_from_scalar(i32::try_from(self.fit.rank).unwrap_or(i32::MAX))?,
        )?;
        out.set_name_and_value(
            2,
            "df_model",
            OwnedRealSexp::try_from_scalar(self.fit.df_model)?,
        )?;
        out.set_name_and_value(
            3,
            "df_resid",
            OwnedRealSexp::try_from_scalar(self.fit.df_resid)?,
        )?;
        out.set_name_and_value(
            4,
            "r_squared",
            OwnedRealSexp::try_from_scalar(self.fit.r_squared)?,
        )?;
        out.set_name_and_value(
            5,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(self.fit.adj_r_squared)?,
        )?;
        out.set_name_and_value(6, "sigma", OwnedRealSexp::try_from_scalar(self.fit.sigma)?)?;
        out.set_name_and_value(
            7,
            "f_statistic",
            OwnedRealSexp::try_from_scalar(self.fit.f_statistic)?,
        )?;
        out.set_name_and_value(
            8,
            "f_p_value",
            OwnedRealSexp::try_from_scalar(self.fit.f_p_value)?,
        )?;
        out.set_name_and_value(
            9,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(10, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(11, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(12, "rss", OwnedRealSexp::try_from_scalar(self.fit.rss)?)?;
        out.set_name_and_value(
            13,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(self.fit.vcov_kind.to_string())?,
        )?;
        Ok(out.into())
    }

    fn summary_text(
        &self,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let active = match vcov_type {
            Some(vt) => {
                let cluster_ids = subset_cluster_ids(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                apply_ols_vcov(&self.fit, &self.x_design, vt, lags, cluster_ids.as_deref())?
            }
            None => self.fit.clone(),
        };
        let text = active.summary().to_string();
        Ok(OwnedStringSexp::try_from_scalar(&text)?.into())
    }

    fn predict_df(&self, newdata: ListSexp, interval: &str, level: f64) -> savvy::Result<Sexp> {
        let enc = self.encoding.as_ref().ok_or_else(|| {
            savvy::Error::new("predict with `newdata` data.frame requires a formula-fitted model")
        })?;
        let table = extract_r_table(&newdata, MissingPolicy::Raise)?;
        let view = table.as_view()?;
        let dm = enc
            .transform_with_policy(&view, MissingPolicy::Raise)
            .map_err(so_err)?;
        ols_prediction_to_r(&self.fit, &dm.x, interval, level)
    }

    fn predict_matrix(&self, x_new: RealSexp, interval: &str, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let x_owned = x_ref.to_owned_mat();
        ols_prediction_to_r(&self.fit, &x_owned, interval, level)
    }
}

#[savvy]
struct GlmHandle {
    fit: GlmFit,
    y_obs: Vec<f64>,
    encoding: Option<FormulaEncoding>,
}

#[savvy]
impl GlmHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        family: &str,
        vcov: &str,
        missing: &str,
        link: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        let fam = parse_glm_family(family)?;
        let mut cfg = GlmConfig::new(fam);
        if let Some(lk) = link {
            if !lk.is_empty() {
                cfg = cfg.with_link(parse_glm_link(lk)?);
            }
        }
        let vcov_kind = parse_vcov_kind(vcov, None, 0)?;
        cfg = cfg.with_vcov_kind(vcov_kind);

        let table = extract_r_table(&data, policy)?;
        let view = table.as_view()?;
        let parsed = Formula::parse(formula).map_err(so_err)?;
        let dm = parsed.materialize(&view, policy).map_err(so_err)?;
        let y_col = dm.y.as_ref().ok_or_else(|| {
            savvy::Error::new("so_glm requires a two-sided formula with a response variable")
        })?;
        let y = col_to_vec(y_col.as_ref());
        if let Some(off) = dm.offset {
            cfg = cfg.with_offset(off);
        }
        let fit = GlmModel::fit(dm.x.as_ref(), &y, &cfg, Some(&dm.col_names)).map_err(so_err)?;

        Ok(Self {
            fit,
            y_obs: y,
            encoding: Some(dm.encoding),
        })
    }

    fn fit_matrix(
        x: RealSexp,
        y: RealSexp,
        family: &str,
        vcov: &str,
        col_names: Option<StringSexp>,
        link: Option<&str>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let fam = parse_glm_family(family)?;
        let mut cfg = GlmConfig::new(fam);
        if let Some(lk) = link {
            if !lk.is_empty() {
                cfg = cfg.with_link(parse_glm_link(lk)?);
            }
        }
        let vcov_kind = parse_vcov_kind(vcov, None, 0)?;
        cfg = cfg.with_vcov_kind(vcov_kind);
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let fit = GlmModel::fit(x_ref, y_slice, &cfg, names.as_deref()).map_err(so_err)?;

        Ok(Self {
            fit,
            y_obs: y_slice.to_vec(),
            encoding: None,
        })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.coefficients, &self.fit.col_names)
    }

    fn col_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(&self.fit.col_names)?.into())
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(
            self.fit.vcov.as_ref(),
            Some(&self.fit.col_names),
            Some(&self.fit.col_names),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
            .collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "term",
            OwnedStringSexp::try_from_slice(&self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            1,
            "estimate",
            OwnedRealSexp::try_from_slice(&self.fit.coefficients)?,
        )?;
        out.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_slice(&self.fit.std_errors)?,
        )?;
        out.set_name_and_value(
            3,
            "statistic",
            OwnedRealSexp::try_from_slice(&self.fit.z_values)?,
        )?;
        out.set_name_and_value(
            4,
            "p_value",
            OwnedRealSexp::try_from_slice(&self.fit.p_values)?,
        )?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(
            7,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(self.fit.vcov_kind.to_string())?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
            .collect();
        confint_matrix(&self.fit.col_names, &lower, &upper, level)
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.mu)?.into())
    }

    fn linear_predictors(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.eta)?.into())
    }

    fn residuals(&self, resid_type: &str) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = match resid_type.to_ascii_lowercase().as_str() {
            "deviance" => self.fit.deviance_residuals.clone(),
            "pearson" => self.fit.pearson_residuals.clone(),
            "working" => self.fit.working_residuals.clone(),
            "response" => self
                .y_obs
                .iter()
                .zip(self.fit.mu.iter())
                .map(|(&yi, &mui)| yi - mui)
                .collect(),
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid GLM residual type `{other}` (expected 'deviance', 'pearson', 'working', or 'response')"
                )));
            }
        };
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(14, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(i32::try_from(self.fit.n_obs).unwrap_or(i32::MAX))?,
        )?;
        out.set_name_and_value(
            1,
            "rank",
            OwnedIntegerSexp::try_from_scalar(i32::try_from(self.fit.rank).unwrap_or(i32::MAX))?,
        )?;
        out.set_name_and_value(
            2,
            "df_resid",
            OwnedRealSexp::try_from_scalar(self.fit.df_resid)?,
        )?;
        out.set_name_and_value(
            3,
            "deviance",
            OwnedRealSexp::try_from_scalar(self.fit.deviance)?,
        )?;
        out.set_name_and_value(
            4,
            "null_deviance",
            OwnedRealSexp::try_from_scalar(self.fit.null_deviance)?,
        )?;
        out.set_name_and_value(
            5,
            "pearson_chi2",
            OwnedRealSexp::try_from_scalar(self.fit.pearson_chi2)?,
        )?;
        out.set_name_and_value(6, "scale", OwnedRealSexp::try_from_scalar(self.fit.scale)?)?;
        out.set_name_and_value(
            7,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(8, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(9, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(10, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            11,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(
                i32::try_from(self.fit.iterations).unwrap_or(i32::MAX),
            )?,
        )?;
        out.set_name_and_value(
            12,
            "family",
            OwnedStringSexp::try_from_scalar(format!("{:?}", self.fit.family))?,
        )?;
        out.set_name_and_value(
            13,
            "link",
            OwnedStringSexp::try_from_scalar(format!("{:?}", self.fit.link))?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }

    fn predict_df(&self, newdata: ListSexp, pred_type: &str) -> savvy::Result<Sexp> {
        let enc = self.encoding.as_ref().ok_or_else(|| {
            savvy::Error::new("predict with `newdata` data.frame requires a formula-fitted model")
        })?;
        let table = extract_r_table(&newdata, MissingPolicy::Raise)?;
        let view = table.as_view()?;
        let dm = enc
            .transform_with_policy(&view, MissingPolicy::Raise)
            .map_err(so_err)?;
        let preds = match pred_type.to_ascii_lowercase().as_str() {
            "response" => self
                .fit
                .predict_mean(dm.x.as_ref(), dm.offset.as_deref())
                .map_err(so_err)?,
            "link" => self
                .fit
                .predict_linear(dm.x.as_ref(), dm.offset.as_deref())
                .map_err(so_err)?,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid prediction type `{other}` (expected 'response' or 'link')"
                )));
            }
        };
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_matrix(&self, x_new: RealSexp, pred_type: &str) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let preds = match pred_type.to_ascii_lowercase().as_str() {
            "response" => self.fit.predict_mean(x_ref, None).map_err(so_err)?,
            "link" => self.fit.predict_linear(x_ref, None).map_err(so_err)?,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid prediction type `{other}` (expected 'response' or 'link')"
                )));
            }
        };
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }
}

#[savvy]
struct PenalizedHandle {
    model_kind: String,
    intercept: f64,
    coefficients: Vec<f64>,
    col_names: Vec<String>,
    lambda: f64,
    alpha: f64,
    fit_intercept: bool,
    fitted: Vec<f64>,
    residuals: Vec<f64>,
    effective_df: f64,
    converged: bool,
    n_obs: usize,
}

#[savvy]
impl PenalizedHandle {
    fn fit_ridge(
        x: RealSexp,
        y: RealSexp,
        lambda: f64,
        fit_intercept: bool,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let fit = RidgeModel::fit(x_ref, y_slice, lambda, fit_intercept).map_err(so_err)?;
        let names = opt_string_vec(col_names)
            .or_else(|| extract_matrix_colnames(&x, x_ref.ncols()))
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("x{j}")).collect());
        Ok(Self {
            model_kind: "ridge".to_owned(),
            intercept: fit.intercept,
            coefficients: fit.coefficients,
            col_names: names,
            lambda: fit.lambda,
            alpha: 0.0,
            fit_intercept,
            fitted: fit.fitted,
            residuals: fit.residuals,
            effective_df: fit.effective_df,
            converged: true,
            n_obs: x_ref.nrows(),
        })
    }

    fn fit_lasso(
        x: RealSexp,
        y: RealSexp,
        lambda: f64,
        alpha: f64,
        fit_intercept: bool,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let cfg = CoordinateDescentConfig {
            alpha,
            fit_intercept,
            ..CoordinateDescentConfig::default()
        };
        let res = ElasticNetModel::fit(x_ref, y_slice, lambda, &cfg).map_err(so_err)?;
        let n = x_ref.nrows();
        let p = x_ref.ncols();
        let mut fitted = vec![res.intercept; n];
        for j in 0..p {
            let bj = res.coef[j];
            if bj != 0.0 {
                for (i, slot) in fitted.iter_mut().enumerate() {
                    *slot += x_ref[(i, j)] * bj;
                }
            }
        }
        let residuals: Vec<f64> = y_slice
            .iter()
            .zip(fitted.iter())
            .map(|(&yi, &fi)| yi - fi)
            .collect();
        let df_nonzero = res.coef.iter().filter(|&&b| b.abs() > 1e-12).count() as f64
            + if fit_intercept { 1.0 } else { 0.0 };
        let names = opt_string_vec(col_names)
            .or_else(|| extract_matrix_colnames(&x, p))
            .unwrap_or_else(|| (1..=p).map(|j| format!("x{j}")).collect());
        let kind = if (alpha - 1.0).abs() < 1e-12 {
            "lasso"
        } else {
            "elastic_net"
        };
        Ok(Self {
            model_kind: kind.to_owned(),
            intercept: res.intercept,
            coefficients: res.coef,
            col_names: names,
            lambda: res.lambda,
            alpha,
            fit_intercept,
            fitted,
            residuals,
            effective_df: df_nonzero,
            converged: res.converged,
            n_obs: n,
        })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        if self.fit_intercept {
            let mut vals = Vec::with_capacity(self.coefficients.len() + 1);
            let mut names = Vec::with_capacity(self.col_names.len() + 1);
            vals.push(self.intercept);
            names.push("(Intercept)".to_owned());
            vals.extend_from_slice(&self.coefficients);
            names.extend(self.col_names.iter().cloned());
            named_real_vec(&vals, &names)
        } else {
            named_real_vec(&self.coefficients, &self.col_names)
        }
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fitted)?.into())
    }

    fn residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.residuals)?.into())
    }

    fn predict_matrix(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        if x_ref.ncols() != self.coefficients.len() {
            return Err(savvy::Error::new(format!(
                "newdata column count ({}) does not match predictor count ({})",
                x_ref.ncols(),
                self.coefficients.len()
            )));
        }
        let n = x_ref.nrows();
        let mut pred = vec![self.intercept; n];
        for (j, &bj) in self.coefficients.iter().enumerate() {
            if bj != 0.0 {
                for (i, slot) in pred.iter_mut().enumerate() {
                    *slot += x_ref[(i, j)] * bj;
                }
            }
        }
        Ok(OwnedRealSexp::try_from_slice(&pred)?.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "model_kind",
            OwnedStringSexp::try_from_scalar(&self.model_kind)?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(i32::try_from(self.n_obs).unwrap_or(i32::MAX))?,
        )?;
        out.set_name_and_value(2, "lambda", OwnedRealSexp::try_from_scalar(self.lambda)?)?;
        out.set_name_and_value(3, "alpha", OwnedRealSexp::try_from_scalar(self.alpha)?)?;
        out.set_name_and_value(
            4,
            "effective_df",
            OwnedRealSexp::try_from_scalar(self.effective_df)?,
        )?;
        out.set_name_and_value(5, "converged", scalar_bool(self.converged)?)?;
        Ok(out.into())
    }
}
