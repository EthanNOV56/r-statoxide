//! High-dimensional fixed effects panel estimator (`so-panel`) via `savvy`.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with 8 arguments"
)]

use savvy::{
    savvy, ListSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp,
    Sexp, StringSexp,
};
use so_dist::{ContinuousDist, StudentT};
use so_panel::{FeOlsConfig, FeOlsFit, FeOlsModel, PanelVcovSpec};
use so_special::norm_isf;

use crate::convert::{
    confint_matrix, level_to_alpha, mat_to_r_matrix, named_real_vec, opt_string_vec,
    parse_hac_kernel, so_err,
};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, extract_r_table, parse_missing_policy,
    real_matrix_as_mat_ref, validate_finite_real_slice,
};

fn build_panel_vcov(
    vcov_type: &str,
    cluster: Option<Sexp>,
    lags: Option<i32>,
) -> savvy::Result<PanelVcovSpec> {
    let lags_u = match lags {
        None => None,
        Some(v) if v < 0 => {
            return Err(savvy::Error::new(format!(
                "lags must be non-negative, got {v}"
            )));
        }
        Some(v) => Some(usize::try_from(v).unwrap_or(0)),
    };
    match vcov_type.to_ascii_lowercase().as_str() {
        "ols" | "iid" | "classical" | "homoskedastic" => Ok(PanelVcovSpec::Homoskedastic),
        "hc0" => Ok(PanelVcovSpec::HC0),
        "hc1" => Ok(PanelVcovSpec::HC1),
        "hc2" => Ok(PanelVcovSpec::HC2),
        "hc3" => Ok(PanelVcovSpec::HC3),
        "hc4" => Ok(PanelVcovSpec::HC4),
        "hac" | "nw" | "newey_west" => Ok(PanelVcovSpec::Hac {
            kernel: parse_hac_kernel("bartlett")?,
            lags: lags_u,
        }),
        "cluster" | "clustered" | "cl" => {
            let sexp = cluster.ok_or_else(|| {
                savvy::Error::new("vcov = 'Cluster' requires a non-NULL `cluster` vector")
            })?;
            if sexp.is_null() {
                return Err(savvy::Error::new(
                    "vcov = 'Cluster' requires a non-NULL `cluster` vector",
                ));
            }
            let clusters = extract_group_ids(sexp, "cluster")?;
            Ok(PanelVcovSpec::OneWayCluster {
                clusters,
                small_sample_correction: true,
            })
        }
        other => Err(savvy::Error::new(format!(
            "invalid panel vcov `{other}` (expected 'OLS', 'HC0', 'HC1', 'HC2', 'HC3', 'HC4', 'HAC', or 'Cluster')"
        ))),
    }
}

#[savvy]
struct FeolsHandle {
    fit: FeOlsFit,
}

#[savvy]
impl FeolsHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        vcov: &str,
        drop_singletons: bool,
        missing: &str,
        cluster: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, policy)?;
        let view = table.as_view()?;
        let vcov_spec = build_panel_vcov(vcov, cluster, lags)?;
        let cfg = FeOlsConfig {
            vcov: vcov_spec,
            drop_singletons,
            ..FeOlsConfig::default()
        };
        let fit = FeOlsModel::fit_formula(formula, &view, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn fit_matrix(
        y: RealSexp,
        x: RealSexp,
        fe_groups: ListSexp,
        vcov: &str,
        drop_singletons: bool,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let mut fe_vecs: Vec<Vec<usize>> = Vec::with_capacity(fe_groups.len());
        for (idx, (_, sexp)) in fe_groups.iter().enumerate() {
            fe_vecs.push(extract_group_ids(
                sexp,
                &format!("fe_groups[[{}]]", idx + 1),
            )?);
        }
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let vcov_spec = build_panel_vcov(vcov, cluster, lags)?;
        let cfg = FeOlsConfig {
            vcov: vcov_spec,
            drop_singletons,
            col_names: names,
            ..FeOlsConfig::default()
        };
        let fit = FeOlsModel::fit(y_slice, x_ref, &fe_refs, &cfg).map_err(so_err)?;
        Ok(Self { fit })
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
        let crit = if self.fit.df_t.is_finite() && self.fit.df_t > 0.0 {
            StudentT::new(self.fit.df_t)
                .map_err(so_err)?
                .isf(0.5 * alpha)
        } else {
            norm_isf(0.5 * alpha)
        };
        let lower: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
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
            OwnedRealSexp::try_from_slice(&self.fit.t_values)?,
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
        let crit = if self.fit.df_t.is_finite() && self.fit.df_t > 0.0 {
            StudentT::new(self.fit.df_t)
                .map_err(so_err)?
                .isf(0.5 * alpha)
        } else {
            norm_isf(0.5 * alpha)
        };
        let lower: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&self.fit.col_names, &lower, &upper, level)
    }

    fn residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.residuals)?.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(13, true)?;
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
            "absorbed_dof",
            OwnedIntegerSexp::try_from_scalar(
                i32::try_from(self.fit.absorbed_dof).unwrap_or(i32::MAX),
            )?,
        )?;
        out.set_name_and_value(
            3,
            "n_singletons_dropped",
            OwnedIntegerSexp::try_from_scalar(
                i32::try_from(self.fit.n_singletons_dropped).unwrap_or(i32::MAX),
            )?,
        )?;
        out.set_name_and_value(
            4,
            "df_resid",
            OwnedRealSexp::try_from_scalar(self.fit.df_resid)?,
        )?;
        out.set_name_and_value(5, "df_t", OwnedRealSexp::try_from_scalar(self.fit.df_t)?)?;
        out.set_name_and_value(6, "sigma", OwnedRealSexp::try_from_scalar(self.fit.sigma)?)?;
        out.set_name_and_value(
            7,
            "within_r2",
            OwnedRealSexp::try_from_scalar(self.fit.within_r2)?,
        )?;
        out.set_name_and_value(
            8,
            "adj_within_r2",
            OwnedRealSexp::try_from_scalar(self.fit.adj_within_r2)?,
        )?;
        out.set_name_and_value(
            9,
            "overall_r2",
            OwnedRealSexp::try_from_scalar(self.fit.overall_r2)?,
        )?;
        out.set_name_and_value(
            10,
            "f_statistic",
            OwnedRealSexp::try_from_scalar(self.fit.f_statistic)?,
        )?;
        out.set_name_and_value(
            11,
            "f_p_value",
            OwnedRealSexp::try_from_scalar(self.fit.f_p_value)?,
        )?;
        out.set_name_and_value(
            12,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(self.fit.vcov_kind.to_string())?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }
}
