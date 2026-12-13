//! Time series estimation and diagnostics (`so-tsa`): ARIMA, ADF, ACF, and PACF via `savvy`.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims for ARIMA/SARIMA orders"
)]

use savvy::{
    savvy, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp,
    Sexp,
};
use so_core::{CoefficientRow, ConfInt, SummaryTable};
use so_special::norm_isf;
use so_tsa::{
    acf, adf_test, pacf, AdfTrend, ArimaConfig, ArimaFit, ArimaModel, ArimaOrder, LagSelection,
    SeasonalOrder,
};

use crate::convert::{
    confint_matrix, level_to_alpha, mat_to_r_matrix, named_real_vec, scalar_bool, so_err,
};
use crate::na_bridge::validate_finite_real_slice;

fn nonneg_usize(v: i32, name: &str) -> savvy::Result<usize> {
    if v < 0 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be non-negative, got {v}"
        )));
    }
    Ok(usize::try_from(v).unwrap_or(0))
}

fn arima_summary_table(fit: &ArimaFit) -> SummaryTable {
    let mut tbl = SummaryTable::new(format!(
        "ARIMA({}, {}, {}) Results",
        fit.order.p, fit.order.d, fit.order.q
    ));
    tbl.metadata
        .push(("Observations".to_owned(), format!("{}", fit.n_obs)));
    tbl.metadata.push((
        "Log-Likelihood".to_owned(),
        format!("{:.4}", fit.log_likelihood),
    ));
    tbl.metadata
        .push(("AIC".to_owned(), format!("{:.4}", fit.aic)));
    tbl.metadata
        .push(("AICc".to_owned(), format!("{:.4}", fit.aicc)));
    tbl.metadata
        .push(("BIC".to_owned(), format!("{:.4}", fit.bic)));
    tbl.metadata
        .push(("Sigma2".to_owned(), format!("{:.6}", fit.sigma2)));
    tbl.metadata
        .push(("Converged".to_owned(), format!("{}", fit.converged)));

    let z95 = norm_isf(0.025);
    for i in 0..fit.params.len() {
        let est = fit.params[i];
        let se = fit.std_errors.get(i).copied().unwrap_or(0.0);
        let z = fit.z_values.get(i).copied().unwrap_or(0.0);
        let p = fit.p_values.get(i).copied().unwrap_or(1.0);
        let ci = ConfInt::new(est - z95 * se, est + z95 * se, 0.95).unwrap_or(ConfInt {
            lower: est,
            upper: est,
            level: 0.95,
        });
        tbl.rows.push(CoefficientRow {
            name: fit
                .param_names
                .get(i)
                .cloned()
                .unwrap_or_else(|| format!("param_{i}")),
            estimate: est,
            std_error: se,
            statistic: z,
            p_value: p,
            conf_int: ci,
        });
    }
    tbl
}

#[savvy]
struct ArimaHandle {
    fit: ArimaFit,
    y_len: usize,
}

#[savvy]
impl ArimaHandle {
    fn fit(
        y: RealSexp,
        p: i32,
        d: i32,
        q: i32,
        sp: i32,
        sd: i32,
        sq: i32,
        period: i32,
        enforce_stationarity: bool,
        include_constant: Option<bool>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let order = ArimaOrder::new(
            nonneg_usize(p, "p")?,
            nonneg_usize(d, "d")?,
            nonneg_usize(q, "q")?,
        );
        let seasonal = SeasonalOrder::new(
            nonneg_usize(sp, "sp")?,
            nonneg_usize(sd, "sd")?,
            nonneg_usize(sq, "sq")?,
            nonneg_usize(period, "period")?,
        );
        let cfg = ArimaConfig {
            include_constant,
            enforce_stationarity,
            ..ArimaConfig::default()
        };
        let fit = ArimaModel::fit(ys, order, seasonal, None, &cfg).map_err(so_err)?;
        Ok(Self {
            fit,
            y_len: ys.len(),
        })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.params, &self.fit.param_names)
    }

    fn ar_coefs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.ar_coefs)?.into())
    }

    fn ma_coefs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.ma_coefs)?.into())
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(
            self.fit.vcov.as_ref(),
            Some(&self.fit.param_names),
            Some(&self.fit.param_names),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
            .collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "term",
            OwnedStringSexp::try_from_slice(&self.fit.param_names)?,
        )?;
        out.set_name_and_value(
            1,
            "estimate",
            OwnedRealSexp::try_from_slice(&self.fit.params)?,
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
            OwnedStringSexp::try_from_scalar("Observed Hessian MLE")?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
            .collect();
        confint_matrix(&self.fit.param_names, &lower, &upper, level)
    }

    fn residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.residuals)?.into())
    }

    fn forecast(&self, steps: i32, level: f64) -> savvy::Result<Sexp> {
        if steps < 1 {
            return Err(savvy::Error::new("forecast steps `h` must be >= 1"));
        }
        let h = usize::try_from(steps).unwrap_or(1);
        let alpha = level_to_alpha(level)?;
        let fc = self.fit.forecast(h, None, alpha).map_err(so_err)?;

        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&fc.mean)?)?;
        out.set_name_and_value(1, "se", OwnedRealSexp::try_from_slice(&fc.std_errors)?)?;
        out.set_name_and_value(2, "lower", OwnedRealSexp::try_from_slice(&fc.lower)?)?;
        out.set_name_and_value(3, "upper", OwnedRealSexp::try_from_slice(&fc.upper)?)?;
        out.set_name_and_value(4, "level", OwnedRealSexp::try_from_scalar(level)?)?;
        Ok(out.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(11, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(i32::try_from(self.fit.n_obs).unwrap_or(i32::MAX))?,
        )?;
        out.set_name_and_value(
            1,
            "y_len",
            OwnedIntegerSexp::try_from_scalar(i32::try_from(self.y_len).unwrap_or(i32::MAX))?,
        )?;
        out.set_name_and_value(
            2,
            "n_params",
            OwnedIntegerSexp::try_from_scalar(
                i32::try_from(self.fit.params.len()).unwrap_or(i32::MAX),
            )?,
        )?;
        out.set_name_and_value(
            3,
            "sigma2",
            OwnedRealSexp::try_from_scalar(self.fit.sigma2)?,
        )?;
        out.set_name_and_value(
            4,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(5, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(6, "aicc", OwnedRealSexp::try_from_scalar(self.fit.aicc)?)?;
        out.set_name_and_value(7, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(8, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            9,
            "order",
            OwnedIntegerSexp::try_from_slice([
                i32::try_from(self.fit.order.p).unwrap_or(0),
                i32::try_from(self.fit.order.d).unwrap_or(0),
                i32::try_from(self.fit.order.q).unwrap_or(0),
            ])?,
        )?;
        out.set_name_and_value(
            10,
            "seasonal",
            OwnedIntegerSexp::try_from_slice([
                i32::try_from(self.fit.seasonal.p).unwrap_or(0),
                i32::try_from(self.fit.seasonal.d).unwrap_or(0),
                i32::try_from(self.fit.seasonal.q).unwrap_or(0),
                i32::try_from(self.fit.seasonal.period).unwrap_or(0),
            ])?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        let tbl = arima_summary_table(&self.fit);
        Ok(OwnedStringSexp::try_from_scalar(tbl.to_string())?.into())
    }
}

#[savvy]
fn rs_tsa_adf_test(
    x: RealSexp,
    trend: &str,
    lag_rule: &str,
    max_lags: Option<i32>,
    fixed_lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let adf_trend = match trend.to_ascii_lowercase().as_str() {
        "n" | "nc" | "none" | "no_const" => AdfTrend::NoConst,
        "c" | "const" | "constant" => AdfTrend::Const,
        "ct" | "trend" | "const_trend" => AdfTrend::ConstTrend,
        other => {
            return Err(savvy::Error::new(format!(
                "invalid ADF trend `{other}` (expected 'n', 'c', or 'ct')"
            )));
        }
    };
    let max_l = match max_lags {
        None => None,
        Some(v) => Some(nonneg_usize(v, "max_lags")?),
    };
    let rule = if let Some(k) = fixed_lags {
        LagSelection::Fixed(nonneg_usize(k, "lags")?)
    } else {
        match lag_rule.to_ascii_lowercase().as_str() {
            "aic" => LagSelection::Aic { max_lags: max_l },
            "bic" => LagSelection::Bic { max_lags: max_l },
            "tstat" | "t-stat" | "t_stat" => LagSelection::TStat { max_lags: max_l },
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid lag_rule `{other}` (expected 'aic', 'bic', or 'tstat')"
                )));
            }
        }
    };

    let res = adf_test(xs, adf_trend, rule).map_err(so_err)?;
    let mut cv = OwnedRealSexp::try_from_slice([
        res.critical_values.cv_1pct,
        res.critical_values.cv_5pct,
        res.critical_values.cv_10pct,
    ])?;
    cv.set_names(["1%", "5%", "10%"])?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "used_lags",
        OwnedIntegerSexp::try_from_scalar(i32::try_from(res.used_lags).unwrap_or(i32::MAX))?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(i32::try_from(res.n_obs).unwrap_or(i32::MAX))?,
    )?;
    out.set_name_and_value(4, "critical_values", cv)?;
    match res.ic_best {
        Some(v) => out.set_name_and_value(5, "ic_best", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(5, "ic_best", NullSexp)?,
    }
    out.set_name_and_value(
        6,
        "trend",
        OwnedStringSexp::try_from_scalar(format!("{:?}", res.trend))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_acf(x: RealSexp, nlags: i32, adjusted: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let k = nonneg_usize(nlags, "nlags")?;
    let res = acf(xs, k, adjusted).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "values", OwnedRealSexp::try_from_slice(&res.values)?)?;
    out.set_name_and_value(
        1,
        "std_errors",
        OwnedRealSexp::try_from_slice(&res.std_errors)?,
    )?;
    out.set_name_and_value(
        2,
        "conf_int_lower",
        OwnedRealSexp::try_from_slice(&res.conf_int_lower)?,
    )?;
    out.set_name_and_value(
        3,
        "conf_int_upper",
        OwnedRealSexp::try_from_slice(&res.conf_int_upper)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_pacf(x: RealSexp, nlags: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let k = nonneg_usize(nlags, "nlags")?;
    let vals = pacf(xs, k).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}
