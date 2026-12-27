//! Survival and reliability analysis (`so-survival`) via `savvy`.
//!
//! Exposes Kaplan-Meier, Nelson-Aalen, weighted K-sample Log-Rank tests,
//! Cox PH (formula & matrix), AFT (Weibull/Exponential/LogNormal/LogLogistic/GenGamma),
//! Harrell's C-index, Uno's IPCW C-index, Aalen-Johansen CIF, and Fine-Gray competing risks.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with survival model parameters"
)]

use savvy::{
    savvy, ListSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp,
    Sexp, StringSexp,
};
use so_core::MissingPolicy;
use so_linalg::Mat;
use so_special::norm_isf;
use so_survival::{
    concordance_index_details, integrated_brier_score, ipcw_brier_score, logrank_trend_test,
    time_dependent_auc, uno_c_index, weighted_logrank_test, AalenJohansen, AalenJohansenFit,
    AftConfig, AftFamily, AftFit, AftModel, CoxConfig, CoxPhFit, CoxPhModel, FineGrayConfig,
    FineGrayFit, FineGrayModel, FlemingHarrington, FlemingHarringtonFit, KaplanMeier,
    KaplanMeierFit, KmCiMethod, LogRankWeight, NelsonAalen, NelsonAalenFit, RoystonParmarConfig,
    RoystonParmarFit, RoystonParmarModel, RoystonParmarScale, TieMethod, ZphTransform,
};

use crate::convert::{
    confint_matrix, extract_opt_weights, hypothesis_test_to_r, level_to_alpha, mat_to_r_matrix,
    named_real_vec, opt_real_vec, opt_string_vec, scalar_bool, so_err, usize_to_i32,
    weight_kind_label,
};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy, extract_r_table,
    extract_real_vec_for_policy, parse_missing_policy, real_matrix_as_mat_ref,
    validate_bool_event_sexp, validate_finite_real_slice, validate_nonneg_usize,
    validate_nonneg_usize_sexp, validate_positive_usize, validate_scalar_f64,
};

fn parse_km_ci_method(name: &str) -> savvy::Result<KmCiMethod> {
    match name.to_ascii_lowercase().as_str() {
        "log_log" | "log-log" | "loglog" => Ok(KmCiMethod::LogLog),
        "log" => Ok(KmCiMethod::Log),
        "plain" | "linear" => Ok(KmCiMethod::Linear),
        other => Err(savvy::Error::new(format!(
            "invalid KM CI method `{other}` (expected 'log_log', 'log', or 'linear')"
        ))),
    }
}

pub(crate) fn parse_tie_method(name: &str) -> savvy::Result<TieMethod> {
    match name.to_ascii_lowercase().as_str() {
        "efron" => Ok(TieMethod::Efron),
        "breslow" => Ok(TieMethod::Breslow),
        "exact" => Ok(TieMethod::Exact),
        other => Err(savvy::Error::new(format!(
            "invalid Cox tie method `{other}` (expected 'efron', 'breslow', or 'exact')"
        ))),
    }
}

fn parse_aft_family(name: &str, knots: Option<Vec<f64>>) -> savvy::Result<AftFamily> {
    match name.to_ascii_lowercase().as_str() {
        "weibull" => Ok(AftFamily::Weibull),
        "exponential" | "exp" => Ok(AftFamily::Exponential),
        "lognormal" | "log_normal" | "log-normal" => Ok(AftFamily::LogNormal),
        "loglogistic" | "log_logistic" | "log-logistic" => Ok(AftFamily::LogLogistic),
        "generalized_gamma" | "gengamma" | "gen_gamma" => Ok(AftFamily::GeneralizedGamma),
        "piecewise_exponential" | "piecewise-exponential" | "piecewise" | "pwexp" => {
            let k = knots.ok_or_else(|| {
                savvy::Error::new(
                    "family = 'piecewise_exponential' requires a numeric `knots` vector of strictly increasing positive boundaries",
                )
            })?;
            Ok(AftFamily::PiecewiseExponential { knots: k })
        }
        other => Err(savvy::Error::new(format!(
            "invalid AFT family `{other}` (expected 'weibull', 'exponential', 'lognormal', 'loglogistic', 'gengamma', or 'piecewise_exponential')"
        ))),
    }
}

fn parse_logrank_weight(name: &str, rho: f64, gamma: f64) -> savvy::Result<LogRankWeight> {
    match name.to_ascii_lowercase().as_str() {
        "logrank" | "log_rank" | "mantel_haenszel" => Ok(LogRankWeight::LogRank),
        "gehan_breslow" | "gehan" | "breslow" | "wilcoxon" => Ok(LogRankWeight::WilcoxonBreslow),
        "tarone_ware" | "tarone-ware" => Ok(LogRankWeight::TaroneWare),
        "peto_peto" | "peto" => Ok(LogRankWeight::PetoPeto),
        "fleming_harrington" | "fleming-harrington" | "fh" | "g_rho_gamma" => {
            let r = validate_scalar_f64(rho, "rho")?;
            let g = validate_scalar_f64(gamma, "gamma")?;
            Ok(LogRankWeight::FlemingHarrington { rho: r, gamma: g })
        }
        other => Err(savvy::Error::new(format!(
            "invalid log-rank weight `{other}` (expected 'logrank', 'gehan_breslow', 'tarone_ware', 'peto_peto', or 'fleming_harrington')"
        ))),
    }
}

fn parse_rp_scale(name: &str) -> savvy::Result<RoystonParmarScale> {
    match name.to_ascii_lowercase().as_str() {
        "hazard" | "ph" => Ok(RoystonParmarScale::Hazard),
        "odds" | "po" => Ok(RoystonParmarScale::Odds),
        "normal" | "probit" => Ok(RoystonParmarScale::Normal),
        other => Err(savvy::Error::new(format!(
            "invalid Royston-Parmar scale `{other}` (expected 'hazard', 'odds', or 'normal')"
        ))),
    }
}

#[savvy]
struct KmHandle {
    fit: KaplanMeierFit,
}

#[savvy]
impl KmHandle {
    fn fit(
        time: RealSexp,
        event: Sexp,
        level: f64,
        ci_method: &str,
        missing: &str,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        let t_s = extract_real_vec_for_policy(&time, "time", policy)?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let alpha = level_to_alpha(level)?;
        let method = parse_km_ci_method(ci_method)?;
        let fit = KaplanMeier::fit_weighted(&t_s, &ev, &typed_weights, policy, alpha, method)
            .map_err(so_err)?;
        Ok(Self { fit })
    }

    fn table(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(14, true)?;
        out.set_name_and_value(
            0,
            "time",
            OwnedRealSexp::try_from_slice(&self.fit.timeline)?,
        )?;
        out.set_name_and_value(
            1,
            "n_risk",
            OwnedRealSexp::try_from_slice(&self.fit.n_at_risk)?,
        )?;
        out.set_name_and_value(
            2,
            "n_event",
            OwnedRealSexp::try_from_slice(&self.fit.n_events)?,
        )?;
        out.set_name_and_value(
            3,
            "n_censor",
            OwnedRealSexp::try_from_slice(&self.fit.n_censored)?,
        )?;
        out.set_name_and_value(
            4,
            "surv",
            OwnedRealSexp::try_from_slice(&self.fit.survival)?,
        )?;
        out.set_name_and_value(
            5,
            "std_err",
            OwnedRealSexp::try_from_slice(&self.fit.std_error)?,
        )?;
        out.set_name_and_value(
            6,
            "lower",
            OwnedRealSexp::try_from_slice(&self.fit.ci_lower)?,
        )?;
        out.set_name_and_value(
            7,
            "upper",
            OwnedRealSexp::try_from_slice(&self.fit.ci_upper)?,
        )?;
        out.set_name_and_value(
            8,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            9,
            "n_events",
            OwnedRealSexp::try_from_scalar(self.fit.total_events)?,
        )?;
        out.set_name_and_value(
            10,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            11,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs_raw))?,
        )?;
        out.set_name_and_value(
            12,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_active))?,
        )?;
        out.set_name_and_value(13, "n_eff", OwnedRealSexp::try_from_scalar(self.fit.n_eff)?)?;
        Ok(out.into())
    }

    fn survival_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let vals: Vec<f64> = ts.iter().map(|&t| self.fit.survival_at(t)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn median_survival(&self) -> savvy::Result<Sexp> {
        let m = self.fit.median_survival();
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "median",
            OwnedRealSexp::try_from_scalar(m.estimate.unwrap_or(f64::NAN))?,
        )?;
        out.set_name_and_value(
            1,
            "lower",
            OwnedRealSexp::try_from_scalar(m.ci_lower.unwrap_or(f64::NAN))?,
        )?;
        out.set_name_and_value(
            2,
            "upper",
            OwnedRealSexp::try_from_scalar(m.ci_upper.unwrap_or(f64::NAN))?,
        )?;
        out.set_name_and_value(3, "level", OwnedRealSexp::try_from_scalar(m.level)?)?;
        Ok(out.into())
    }

    fn rmst(&self, tau: f64) -> savvy::Result<Sexp> {
        let r = self
            .fit
            .rmst(validate_scalar_f64(tau, "tau")?)
            .map_err(so_err)?;
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "tau", OwnedRealSexp::try_from_scalar(r.tau)?)?;
        out.set_name_and_value(1, "rmst", OwnedRealSexp::try_from_scalar(r.rmst)?)?;
        out.set_name_and_value(2, "std_error", OwnedRealSexp::try_from_scalar(r.std_error)?)?;
        out.set_name_and_value(
            3,
            "lower",
            OwnedRealSexp::try_from_scalar(r.conf_int.lower)?,
        )?;
        out.set_name_and_value(
            4,
            "upper",
            OwnedRealSexp::try_from_scalar(r.conf_int.upper)?,
        )?;
        Ok(out.into())
    }

    fn life_table(&self) -> savvy::Result<Sexp> {
        let rows = self.fit.life_table();
        let m = rows.len();
        let mut time = Vec::with_capacity(m);
        let mut n_at_risk = Vec::with_capacity(m);
        let mut n_events = Vec::with_capacity(m);
        let mut n_censored = Vec::with_capacity(m);
        let mut survival = Vec::with_capacity(m);
        let mut std_error = Vec::with_capacity(m);
        let mut ci_lower = Vec::with_capacity(m);
        let mut ci_upper = Vec::with_capacity(m);
        for row in rows {
            time.push(row.time);
            n_at_risk.push(row.n_at_risk);
            n_events.push(row.n_events);
            n_censored.push(row.n_censored);
            survival.push(row.survival);
            std_error.push(row.std_error);
            ci_lower.push(row.ci_lower);
            ci_upper.push(row.ci_upper);
        }
        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(0, "time", OwnedRealSexp::try_from_slice(&time)?)?;
        out.set_name_and_value(1, "n_risk", OwnedRealSexp::try_from_slice(&n_at_risk)?)?;
        out.set_name_and_value(2, "n_event", OwnedRealSexp::try_from_slice(&n_events)?)?;
        out.set_name_and_value(3, "n_censor", OwnedRealSexp::try_from_slice(&n_censored)?)?;
        out.set_name_and_value(4, "surv", OwnedRealSexp::try_from_slice(&survival)?)?;
        out.set_name_and_value(5, "std_err", OwnedRealSexp::try_from_slice(&std_error)?)?;
        out.set_name_and_value(6, "lower", OwnedRealSexp::try_from_slice(&ci_lower)?)?;
        out.set_name_and_value(7, "upper", OwnedRealSexp::try_from_slice(&ci_upper)?)?;
        Ok(out.into())
    }
}

#[savvy]
struct FlemingHarringtonHandle {
    fit: FlemingHarringtonFit,
}

#[savvy]
impl FlemingHarringtonHandle {
    fn fit(
        time: RealSexp,
        event: Sexp,
        level: f64,
        missing: &str,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        let t_s = extract_real_vec_for_policy(&time, "time", policy)?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let alpha = level_to_alpha(level)?;
        let fit = FlemingHarrington::fit_weighted(&t_s, &ev, &typed_weights, policy, alpha)
            .map_err(so_err)?;
        Ok(Self { fit })
    }

    fn table(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(13, true)?;
        out.set_name_and_value(
            0,
            "time",
            OwnedRealSexp::try_from_slice(&self.fit.timeline)?,
        )?;
        out.set_name_and_value(
            1,
            "n_risk",
            OwnedRealSexp::try_from_slice(&self.fit.n_at_risk)?,
        )?;
        out.set_name_and_value(
            2,
            "n_event",
            OwnedRealSexp::try_from_slice(&self.fit.n_events)?,
        )?;
        out.set_name_and_value(
            3,
            "cumhaz",
            OwnedRealSexp::try_from_slice(&self.fit.cumulative_hazard)?,
        )?;
        out.set_name_and_value(
            4,
            "std_err",
            OwnedRealSexp::try_from_slice(&self.fit.std_error)?,
        )?;
        out.set_name_and_value(
            5,
            "lower",
            OwnedRealSexp::try_from_slice(&self.fit.ci_lower)?,
        )?;
        out.set_name_and_value(
            6,
            "upper",
            OwnedRealSexp::try_from_slice(&self.fit.ci_upper)?,
        )?;
        out.set_name_and_value(
            7,
            "surv",
            OwnedRealSexp::try_from_slice(&self.fit.survival)?,
        )?;
        out.set_name_and_value(
            8,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            9,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            10,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs_raw))?,
        )?;
        out.set_name_and_value(
            11,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_active))?,
        )?;
        out.set_name_and_value(12, "n_eff", OwnedRealSexp::try_from_scalar(self.fit.n_eff)?)?;
        Ok(out.into())
    }

    fn cumhaz_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let vals: Vec<f64> = ts
            .iter()
            .map(|&t| self.fit.cumulative_hazard_at(t))
            .collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn survival_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let vals: Vec<f64> = ts.iter().map(|&t| self.fit.survival_at(t)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }
}

#[savvy]
struct NelsonAalenHandle {
    fit: NelsonAalenFit,
}

#[savvy]
impl NelsonAalenHandle {
    fn fit(
        time: RealSexp,
        event: Sexp,
        level: f64,
        missing: &str,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        let t_s = extract_real_vec_for_policy(&time, "time", policy)?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let alpha = level_to_alpha(level)?;
        let fit =
            NelsonAalen::fit_weighted(&t_s, &ev, &typed_weights, policy, alpha).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn table(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(13, true)?;
        out.set_name_and_value(
            0,
            "time",
            OwnedRealSexp::try_from_slice(&self.fit.timeline)?,
        )?;
        out.set_name_and_value(
            1,
            "n_risk",
            OwnedRealSexp::try_from_slice(&self.fit.n_at_risk)?,
        )?;
        out.set_name_and_value(
            2,
            "n_event",
            OwnedRealSexp::try_from_slice(&self.fit.n_events)?,
        )?;
        out.set_name_and_value(
            3,
            "cumhaz",
            OwnedRealSexp::try_from_slice(&self.fit.cumulative_hazard)?,
        )?;
        out.set_name_and_value(
            4,
            "std_err",
            OwnedRealSexp::try_from_slice(&self.fit.std_error)?,
        )?;
        out.set_name_and_value(
            5,
            "lower",
            OwnedRealSexp::try_from_slice(&self.fit.ci_lower)?,
        )?;
        out.set_name_and_value(
            6,
            "upper",
            OwnedRealSexp::try_from_slice(&self.fit.ci_upper)?,
        )?;
        out.set_name_and_value(
            7,
            "surv",
            OwnedRealSexp::try_from_slice(&self.fit.breslow_survival)?,
        )?;
        out.set_name_and_value(
            8,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            9,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            10,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs_raw))?,
        )?;
        out.set_name_and_value(
            11,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_active))?,
        )?;
        out.set_name_and_value(12, "n_eff", OwnedRealSexp::try_from_scalar(self.fit.n_eff)?)?;
        Ok(out.into())
    }

    fn cumhaz_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let vals: Vec<f64> = ts
            .iter()
            .map(|&t| self.fit.cumulative_hazard_at(t))
            .collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }
}

#[savvy]
fn rs_survival_logrank_test(
    time: RealSexp,
    event: Sexp,
    group: Sexp,
    weight: &str,
    rho: f64,
    gamma: f64,
    strata: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let t_s = validate_finite_real_slice("time", time.as_slice())?;
    let ev = validate_bool_event_sexp(event, "event")?;
    let grp = extract_group_ids(group, "group")?;
    let st = match strata {
        Some(s) if !s.is_null() => Some(extract_group_ids(s, "strata")?),
        _ => None,
    };
    let w = parse_logrank_weight(weight, rho, gamma)?;
    let res = weighted_logrank_test(t_s, &ev, &grp, st.as_deref(), w).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "test", hypothesis_test_to_r(res.test)?)?;
    out.set_name_and_value(1, "observed", OwnedRealSexp::try_from_slice(&res.observed)?)?;
    out.set_name_and_value(2, "expected", OwnedRealSexp::try_from_slice(&res.expected)?)?;
    out.set_name_and_value(
        3,
        "n_strata",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_strata))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_survival_logrank_trend_test(
    time: RealSexp,
    event: Sexp,
    group: Sexp,
    weight: &str,
    rho: f64,
    gamma: f64,
    scores: Option<RealSexp>,
    strata: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let t_s = validate_finite_real_slice("time", time.as_slice())?;
    let ev = validate_bool_event_sexp(event, "event")?;
    let grp = validate_nonneg_usize_sexp(group, "group")?;
    let sc = opt_real_vec(scores, "scores")?;
    let st = match strata {
        Some(s) if !s.is_null() => Some(extract_group_ids(s, "strata")?),
        _ => None,
    };
    let w = parse_logrank_weight(weight, rho, gamma)?;
    let ht = logrank_trend_test(t_s, &ev, &grp, sc.as_deref(), st.as_deref(), w).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
pub(crate) struct CoxPhHandle {
    fit: CoxPhFit,
}

impl CoxPhHandle {
    pub(crate) fn fit_ref(&self) -> &CoxPhFit {
        &self.fit
    }
}

#[savvy]
impl CoxPhHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        time_col: &str,
        event_col: &str,
        ties: &str,
        robust: bool,
        penalizer: f64,
        l1_ratio: f64,
        level: f64,
        missing: &str,
        strata: Option<Sexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        cluster: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_cox_ph")
            .map_err(so_err)?;
        let table = extract_r_table(&data, policy)?;
        let view = table.as_view()?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let mut cfg = CoxConfig {
            tie_method: parse_tie_method(ties)?,
            weights: typed_weights,
            missing: policy,
            robust,
            alpha: level_to_alpha(level)?,
            ..CoxConfig::default()
        };
        if let Some(s) = strata {
            if !s.is_null() {
                cfg.strata = Some(extract_group_ids(s, "strata")?);
            }
        }
        if let Some(cl) = cluster {
            if !cl.is_null() {
                cfg.clusters = Some(extract_group_ids(cl, "cluster")?);
            }
        }
        let pen = validate_scalar_f64(penalizer, "penalizer")?;
        let l1 = validate_scalar_f64(l1_ratio, "l1_ratio")?;
        if pen > 0.0 {
            cfg = cfg.with_penalizer(pen, l1);
        }
        let fit =
            CoxPhModel::fit_formula(formula, &view, time_col, event_col, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn fit_matrix(
        x: RealSexp,
        time: RealSexp,
        event: Sexp,
        ties: &str,
        robust: bool,
        penalizer: f64,
        l1_ratio: f64,
        level: f64,
        missing: &str,
        strata: Option<Sexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        cluster: Option<Sexp>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_cox_ph_fit")
            .map_err(so_err)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let t_s = extract_real_vec_for_policy(&time, "time", policy)?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let mut cfg = CoxConfig {
            tie_method: parse_tie_method(ties)?,
            weights: typed_weights,
            missing: policy,
            robust,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..CoxConfig::default()
        };
        if let Some(s) = strata {
            if !s.is_null() {
                cfg.strata = Some(extract_group_ids(s, "strata")?);
            }
        }
        if let Some(cl) = cluster {
            if !cl.is_null() {
                cfg.clusters = Some(extract_group_ids(cl, "cluster")?);
            }
        }
        let pen = validate_scalar_f64(penalizer, "penalizer")?;
        let l1 = validate_scalar_f64(l1_ratio, "l1_ratio")?;
        if pen > 0.0 {
            cfg = cfg.with_penalizer(pen, l1);
        }
        let fit = CoxPhModel::fit(x_ref, &t_s, &ev, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.coefficients, &self.fit.col_names)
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
        let crit = norm_isf(0.5 * alpha);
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
            OwnedStringSexp::try_from_scalar(if self.fit.robust { "robust" } else { "naive" })?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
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

    fn predict_matrix(
        &self,
        x_new: RealSexp,
        pred_type: &str,
        times: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        match pred_type.to_ascii_lowercase().as_str() {
            "risk" | "partial_hazard" => {
                let ph = self.fit.predict_partial_hazard(x_ref).map_err(so_err)?;
                Ok(OwnedRealSexp::try_from_slice(&ph)?.into())
            }
            "lp" | "linear_predictor" | "log_partial_hazard" => {
                let ph = self.fit.predict_partial_hazard(x_ref).map_err(so_err)?;
                let lp: Vec<f64> = ph.into_iter().map(f64::ln).collect();
                Ok(OwnedRealSexp::try_from_slice(&lp)?.into())
            }
            "survival" => {
                let ts = match &times {
                    Some(t) => validate_finite_real_slice("times", t.as_slice())?.to_vec(),
                    None => self
                        .fit
                        .baseline_hazards
                        .first()
                        .map(|b| b.timeline.clone())
                        .unwrap_or_default(),
                };
                let surv = self
                    .fit
                    .predict_survival_function(x_ref, &ts, Some(0))
                    .map_err(so_err)?;
                let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
                mat_to_r_matrix(surv.as_ref(), None, Some(&col_labels))
            }
            other => Err(savvy::Error::new(format!(
                "invalid Cox prediction type `{other}` (expected 'risk', 'lp', or 'survival')"
            ))),
        }
    }

    fn predict_df(
        &self,
        data: ListSexp,
        pred_type: &str,
        times: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let enc = self.fit.encoding.as_ref().ok_or_else(|| {
            savvy::Error::new(
                "this Cox model was fitted from a matrix; pass a numeric matrix to `newdata`",
            )
        })?;
        let tbl = extract_r_table(&data, MissingPolicy::Raise)?;
        let view = tbl.as_view()?;
        let dm = enc.transform(&view).map_err(so_err)?;
        let x_mat = if self.fit.dropped_intercept && dm.x.ncols() == self.fit.coefficients.len() + 1
        {
            Mat::from_fn(dm.x.nrows(), self.fit.coefficients.len(), |i, j| {
                dm.x[(i, j + 1)]
            })
        } else {
            dm.x
        };
        match pred_type.to_ascii_lowercase().as_str() {
            "risk" | "partial_hazard" => {
                let ph = self
                    .fit
                    .predict_partial_hazard(x_mat.as_ref())
                    .map_err(so_err)?;
                Ok(OwnedRealSexp::try_from_slice(&ph)?.into())
            }
            "lp" | "linear_predictor" | "log_partial_hazard" => {
                let ph = self
                    .fit
                    .predict_partial_hazard(x_mat.as_ref())
                    .map_err(so_err)?;
                let lp: Vec<f64> = ph.into_iter().map(f64::ln).collect();
                Ok(OwnedRealSexp::try_from_slice(&lp)?.into())
            }
            "survival" => {
                let ts = match &times {
                    Some(t) => validate_finite_real_slice("times", t.as_slice())?.to_vec(),
                    None => self
                        .fit
                        .baseline_hazards
                        .first()
                        .map(|b| b.timeline.clone())
                        .unwrap_or_default(),
                };
                let surv = self
                    .fit
                    .predict_survival_function(x_mat.as_ref(), &ts, Some(0))
                    .map_err(so_err)?;
                let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
                mat_to_r_matrix(surv.as_ref(), None, Some(&col_labels))
            }
            other => Err(savvy::Error::new(format!(
                "invalid Cox prediction type `{other}` (expected 'risk', 'lp', or 'survival')"
            ))),
        }
    }

    fn residuals(&self, res_type: &str) -> savvy::Result<Sexp> {
        match res_type.to_ascii_lowercase().as_str() {
            "martingale" => Ok(OwnedRealSexp::try_from_slice(&self.fit.martingale_residuals)?.into()),
            "deviance" => Ok(OwnedRealSexp::try_from_slice(&self.fit.deviance_residuals)?.into()),
            "score" => mat_to_r_matrix(
                self.fit.score_residuals.as_ref(),
                None,
                Some(&self.fit.col_names),
            ),
            "schoenfeld" => mat_to_r_matrix(
                self.fit.schoenfeld_residuals.as_ref(),
                None,
                Some(&self.fit.col_names),
            ),
            "scaled_schoenfeld" => mat_to_r_matrix(
                self.fit.scaled_schoenfeld_residuals.as_ref(),
                None,
                Some(&self.fit.col_names),
            ),
            other => Err(savvy::Error::new(format!(
                "invalid Cox residual type `{other}` (expected 'martingale', 'deviance', 'score', 'schoenfeld', or 'scaled_schoenfeld')"
            ))),
        }
    }

    fn cox_zph(&self, transform: &str) -> savvy::Result<Sexp> {
        let tr = match transform.to_ascii_lowercase().as_str() {
            "km" | "kaplan_meier" => ZphTransform::KaplanMeier,
            "rank" => ZphTransform::Rank,
            "identity" => ZphTransform::Identity,
            "log" => ZphTransform::Log,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid zph transform `{other}` (expected 'km', 'rank', 'identity', or 'log')"
                )));
            }
        };
        let res = self.fit.cox_zph_test(tr).map_err(so_err)?;
        let names: Vec<String> = res.covariates.iter().map(|r| r.name.clone()).collect();
        let rhos: Vec<f64> = res.covariates.iter().map(|r| r.rho).collect();
        let chisqs: Vec<f64> = res.covariates.iter().map(|r| r.chisq).collect();
        let pvals: Vec<f64> = res.covariates.iter().map(|r| r.p_value).collect();
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "term", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(1, "rho", OwnedRealSexp::try_from_slice(&rhos)?)?;
        out.set_name_and_value(2, "chisq", OwnedRealSexp::try_from_slice(&chisqs)?)?;
        out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_slice(&pvals)?)?;
        out.set_name_and_value(4, "global", hypothesis_test_to_r(res.global_test)?)?;
        Ok(out.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(15, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_events))?,
        )?;
        out.set_name_and_value(
            2,
            "rank",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.coefficients.len()))?,
        )?;
        out.set_name_and_value(
            3,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_partial_likelihood)?,
        )?;
        out.set_name_and_value(
            4,
            "null_log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.null_log_partial_likelihood)?,
        )?;
        out.set_name_and_value(
            5,
            "concordance",
            OwnedRealSexp::try_from_scalar(self.fit.concordance)?,
        )?;
        out.set_name_and_value(
            6,
            "lr_stat",
            OwnedRealSexp::try_from_scalar(self.fit.lr_test.statistic)?,
        )?;
        out.set_name_and_value(
            7,
            "lr_p_value",
            OwnedRealSexp::try_from_scalar(self.fit.lr_test.p_value)?,
        )?;
        out.set_name_and_value(
            8,
            "wald_stat",
            OwnedRealSexp::try_from_scalar(self.fit.wald_test.statistic)?,
        )?;
        out.set_name_and_value(
            9,
            "score_stat",
            OwnedRealSexp::try_from_scalar(self.fit.score_test.statistic)?,
        )?;
        out.set_name_and_value(10, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            11,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            12,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs_raw))?,
        )?;
        out.set_name_and_value(
            13,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_active))?,
        )?;
        out.set_name_and_value(14, "n_eff", OwnedRealSexp::try_from_scalar(self.fit.n_eff)?)?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }
}

#[savvy]
pub(crate) struct AftHandle {
    fit: AftFit,
}

impl AftHandle {
    pub(crate) fn fit_ref(&self) -> &AftFit {
        &self.fit
    }
}

#[savvy]
impl AftHandle {
    fn fit_matrix(
        x: RealSexp,
        time: RealSexp,
        event: Sexp,
        family: &str,
        fit_intercept: bool,
        robust: bool,
        ridge: f64,
        level: f64,
        missing: &str,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        cluster: Option<Sexp>,
        col_names: Option<StringSexp>,
        knots: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_aft").map_err(so_err)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let t_s = extract_real_vec_for_policy(&time, "time", policy)?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let clusters = match cluster {
            Some(cl) if !cl.is_null() => Some(extract_group_ids(cl, "cluster")?),
            _ => None,
        };
        let knots_vec = opt_real_vec(knots, "knots")?;
        let fam = parse_aft_family(family, knots_vec)?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let cfg = AftConfig {
            fit_intercept,
            weights: typed_weights,
            missing: policy,
            robust,
            clusters,
            ridge: validate_scalar_f64(ridge, "ridge")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..AftConfig::default()
        };
        let fit = AftModel::fit(x_ref, &t_s, &ev, fam, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn fit_formula(
        formula: &str,
        data: ListSexp,
        time_col: &str,
        event_col: &str,
        family: &str,
        robust: bool,
        ridge: f64,
        level: f64,
        missing: &str,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        cluster: Option<Sexp>,
        knots: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_aft").map_err(so_err)?;
        let tbl = extract_r_table(&data, policy)?;
        let view = tbl.as_view()?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let clusters = match cluster {
            Some(cl) if !cl.is_null() => Some(extract_group_ids(cl, "cluster")?),
            _ => None,
        };
        let knots_vec = opt_real_vec(knots, "knots")?;
        let fam = parse_aft_family(family, knots_vec)?;
        let cfg = AftConfig {
            weights: typed_weights,
            missing: policy,
            robust,
            clusters,
            ridge: validate_scalar_f64(ridge, "ridge")?,
            alpha: level_to_alpha(level)?,
            ..AftConfig::default()
        };
        let fit = AftModel::fit_formula(formula, &view, time_col, event_col, fam, &cfg)
            .map_err(so_err)?;
        Ok(Self { fit })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.params, &self.fit.param_names)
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
        let crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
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
            OwnedStringSexp::try_from_scalar(if self.fit.robust { "robust" } else { "MLE" })?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&self.fit.param_names, &lower, &upper, level)
    }

    fn predict_matrix(
        &self,
        x_new: RealSexp,
        pred_type: &str,
        times: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        self.predict_mat_ref(x_ref, pred_type, times)
    }

    fn predict_df(
        &self,
        data: ListSexp,
        pred_type: &str,
        times: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let enc = self.fit.encoding.as_ref().ok_or_else(|| {
            savvy::Error::new(
                "this AFT model was fitted from a matrix; pass a numeric matrix to `newdata`",
            )
        })?;
        let tbl = extract_r_table(&data, MissingPolicy::Raise)?;
        let view = tbl.as_view()?;
        let dm = enc.transform(&view).map_err(so_err)?;
        let has_int = dm.col_names.first().is_some_and(|n| n == "(Intercept)");
        let x_mat = if has_int && dm.x.ncols() == self.fit.coefficients.len() + 1 {
            Mat::from_fn(dm.x.nrows(), self.fit.coefficients.len(), |i, j| {
                dm.x[(i, j + 1)]
            })
        } else {
            dm.x
        };
        self.predict_mat_ref(x_mat.as_ref(), pred_type, times)
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(15, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_events))?,
        )?;
        out.set_name_and_value(
            2,
            "rank",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.params.len()))?,
        )?;
        out.set_name_and_value(3, "scale", OwnedRealSexp::try_from_scalar(self.fit.scale)?)?;
        out.set_name_and_value(
            4,
            "log_scale",
            OwnedRealSexp::try_from_scalar(self.fit.log_scale)?,
        )?;
        out.set_name_and_value(
            5,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(6, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(7, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(8, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            9,
            "family",
            OwnedStringSexp::try_from_scalar(format!("{:?}", self.fit.family))?,
        )?;
        out.set_name_and_value(10, "robust", scalar_bool(self.fit.robust)?)?;
        out.set_name_and_value(
            11,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            12,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs_raw))?,
        )?;
        out.set_name_and_value(
            13,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_active))?,
        )?;
        out.set_name_and_value(14, "n_eff", OwnedRealSexp::try_from_scalar(self.fit.n_eff)?)?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }
}

impl AftHandle {
    fn predict_mat_ref(
        &self,
        x_ref: so_linalg::MatRef<'_, f64>,
        pred_type: &str,
        times: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        match pred_type.to_ascii_lowercase().as_str() {
            "median" | "response" => {
                let med = self.fit.predict_median(x_ref).map_err(so_err)?;
                Ok(OwnedRealSexp::try_from_slice(&med)?.into())
            }
            "expectation" | "mean" => {
                let exp = self.fit.predict_expectation(x_ref).map_err(so_err)?;
                let vals: Vec<f64> = exp.into_iter().map(|v| v.unwrap_or(f64::NAN)).collect();
                Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
            }
            "survival" => {
                let ts_sexp = times.ok_or_else(|| {
                    savvy::Error::new("predict(type = 'survival') requires a numeric `times` vector")
                })?;
                let ts = validate_finite_real_slice("times", ts_sexp.as_slice())?;
                let surv = self
                    .fit
                    .predict_survival_function(x_ref, ts)
                    .map_err(so_err)?;
                let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
                mat_to_r_matrix(surv.as_ref(), None, Some(&col_labels))
            }
            other => Err(savvy::Error::new(format!(
                "invalid AFT prediction type `{other}` (expected 'median', 'expectation', or 'survival')"
            ))),
        }
    }
}

#[savvy]
fn rs_survival_concordance_index(
    time: RealSexp,
    event: Sexp,
    predicted_scores: RealSexp,
) -> savvy::Result<Sexp> {
    let t_s = validate_finite_real_slice("time", time.as_slice())?;
    let ev = validate_bool_event_sexp(event, "event")?;
    let sc = validate_finite_real_slice("predicted_scores", predicted_scores.as_slice())?;
    let res = concordance_index_details(t_s, &ev, sc).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "c_index", OwnedRealSexp::try_from_scalar(res.c_index)?)?;
    out.set_name_and_value(
        1,
        "concordant",
        OwnedRealSexp::try_from_scalar(res.concordant as f64)?,
    )?;
    out.set_name_and_value(
        2,
        "discordant",
        OwnedRealSexp::try_from_scalar(res.discordant as f64)?,
    )?;
    out.set_name_and_value(
        3,
        "tied_risk",
        OwnedRealSexp::try_from_scalar(res.tied_risk as f64)?,
    )?;
    out.set_name_and_value(
        4,
        "comparable",
        OwnedRealSexp::try_from_scalar(res.comparable as f64)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_survival_uno_c_index(
    train_time: RealSexp,
    train_event: Sexp,
    test_time: RealSexp,
    test_event: Sexp,
    risk_scores: RealSexp,
    tau: Option<f64>,
) -> savvy::Result<Sexp> {
    let tr_t = validate_finite_real_slice("train_time", train_time.as_slice())?;
    let tr_e = validate_bool_event_sexp(train_event, "train_event")?;
    let te_t = validate_finite_real_slice("test_time", test_time.as_slice())?;
    let te_e = validate_bool_event_sexp(test_event, "test_event")?;
    let rs = validate_finite_real_slice("risk_scores", risk_scores.as_slice())?;
    let tau_v = match tau {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "tau")?),
    };
    let val = uno_c_index(tr_t, &tr_e, te_t, &te_e, rs, tau_v).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
struct AalenJohansenHandle {
    fit: AalenJohansenFit,
}

#[savvy]
impl AalenJohansenHandle {
    fn fit(time: RealSexp, event_type: Sexp, target_cause: i32, level: f64) -> savvy::Result<Self> {
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let et = validate_nonneg_usize_sexp(event_type, "event_type")?;
        let tc = validate_nonneg_usize(target_cause, "target_cause")?;
        let alpha = level_to_alpha(level)?;
        let fit = AalenJohansen::fit(t_s, &et, tc, alpha).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn table(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "time",
            OwnedRealSexp::try_from_slice(&self.fit.timeline)?,
        )?;
        out.set_name_and_value(
            1,
            "n_risk",
            OwnedRealSexp::try_from_slice(&self.fit.n_at_risk)?,
        )?;
        out.set_name_and_value(
            2,
            "n_target",
            OwnedRealSexp::try_from_slice(&self.fit.n_target_events)?,
        )?;
        out.set_name_and_value(
            3,
            "n_competing",
            OwnedRealSexp::try_from_slice(&self.fit.n_competing_events)?,
        )?;
        out.set_name_and_value(4, "cif", OwnedRealSexp::try_from_slice(&self.fit.cif)?)?;
        out.set_name_and_value(
            5,
            "std_err",
            OwnedRealSexp::try_from_slice(&self.fit.std_error)?,
        )?;
        out.set_name_and_value(
            6,
            "lower",
            OwnedRealSexp::try_from_slice(&self.fit.ci_lower)?,
        )?;
        out.set_name_and_value(
            7,
            "upper",
            OwnedRealSexp::try_from_slice(&self.fit.ci_upper)?,
        )?;
        out.set_name_and_value(
            8,
            "overall_surv",
            OwnedRealSexp::try_from_slice(&self.fit.overall_survival)?,
        )?;
        out.set_name_and_value(
            9,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        Ok(out.into())
    }

    fn cif_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let vals: Vec<f64> = ts.iter().map(|&t| self.fit.cif_at(t)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }
}

#[savvy]
struct FineGrayHandle {
    fit: FineGrayFit,
}

#[savvy]
impl FineGrayHandle {
    fn fit(
        x: RealSexp,
        time: RealSexp,
        event_type: Sexp,
        target_cause: i32,
        penalizer: f64,
        level: f64,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let et = validate_nonneg_usize_sexp(event_type, "event_type")?;
        let tc = validate_nonneg_usize(target_cause, "target_cause")?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let cfg = FineGrayConfig {
            penalizer: validate_scalar_f64(penalizer, "penalizer")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..FineGrayConfig::default()
        };
        let fit = FineGrayModel::fit(x_ref, t_s, &et, tc, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.coefficients, &self.fit.col_names)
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
        let crit = norm_isf(0.5 * alpha);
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
            OwnedStringSexp::try_from_scalar("sandwich")?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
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

    fn predict_cif(&self, x_new: RealSexp, times: Option<RealSexp>) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let ts = match &times {
            Some(t) => validate_finite_real_slice("times", t.as_slice())?.to_vec(),
            None => self.fit.baseline_times.clone(),
        };
        let cif = self.fit.predict_cif(x_ref, &ts).map_err(so_err)?;
        let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(cif.as_ref(), None, Some(&col_labels))
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_target_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_target_events))?,
        )?;
        out.set_name_and_value(
            2,
            "n_competing_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_competing_events))?,
        )?;
        out.set_name_and_value(
            3,
            "rank",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.coefficients.len()))?,
        )?;
        out.set_name_and_value(
            4,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_partial_likelihood)?,
        )?;
        out.set_name_and_value(
            5,
            "null_log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.null_log_partial_likelihood)?,
        )?;
        out.set_name_and_value(
            6,
            "lr_stat",
            OwnedRealSexp::try_from_scalar(self.fit.lr_test.statistic)?,
        )?;
        out.set_name_and_value(7, "converged", scalar_bool(self.fit.converged)?)?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }
}

#[savvy]
struct RoystonParmarHandle {
    fit: RoystonParmarFit,
}

#[savvy]
impl RoystonParmarHandle {
    fn fit(
        time: RealSexp,
        event: Sexp,
        df: i32,
        scale: &str,
        level: f64,
        x: Option<RealSexp>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let df_u = validate_positive_usize(df, "df")?;
        let rp_scale = parse_rp_scale(scale)?;
        let alpha = level_to_alpha(level)?;
        let fit = match &x {
            Some(xm) => {
                let x_ref = real_matrix_as_mat_ref(xm, "x")?;
                let names = opt_string_vec(col_names)
                    .or_else(|| extract_matrix_colnames(xm, x_ref.ncols()));
                let cfg = RoystonParmarConfig {
                    alpha,
                    col_names: names,
                    ..RoystonParmarConfig::default()
                };
                RoystonParmarModel::fit(x_ref, t_s, &ev, df_u, rp_scale, &cfg).map_err(so_err)?
            }
            None => {
                let x_empty = Mat::<f64>::zeros(t_s.len(), 0);
                let cfg = RoystonParmarConfig {
                    alpha,
                    col_names: None,
                    ..RoystonParmarConfig::default()
                };
                RoystonParmarModel::fit(x_empty.as_ref(), t_s, &ev, df_u, rp_scale, &cfg)
                    .map_err(so_err)?
            }
        };
        Ok(Self { fit })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.params, &self.fit.param_names)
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
        let crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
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
        out.set_name_and_value(7, "vcov_kind", OwnedStringSexp::try_from_scalar("MLE")?)?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&self.fit.param_names, &lower, &upper, level)
    }

    fn predict_survival(&self, times: RealSexp, x_new: Option<RealSexp>) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let surv = match &x_new {
            Some(xm) => {
                let x_ref = real_matrix_as_mat_ref(xm, "newdata")?;
                self.fit
                    .predict_survival_function(x_ref, ts)
                    .map_err(so_err)?
            }
            None => {
                if !self.fit.coefficients.is_empty() {
                    return Err(savvy::Error::new(
                        "`newdata` numeric matrix is required when the Royston-Parmar model includes covariates",
                    ));
                }
                let x_empty = Mat::<f64>::zeros(1, 0);
                self.fit
                    .predict_survival_function(x_empty.as_ref(), ts)
                    .map_err(so_err)?
            }
        };
        let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(surv.as_ref(), None, Some(&col_labels))
    }

    fn predict_hazard(&self, times: RealSexp, x_new: Option<RealSexp>) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let haz = match &x_new {
            Some(xm) => {
                let x_ref = real_matrix_as_mat_ref(xm, "newdata")?;
                self.fit
                    .predict_hazard_function(x_ref, ts)
                    .map_err(so_err)?
            }
            None => {
                if !self.fit.coefficients.is_empty() {
                    return Err(savvy::Error::new(
                        "`newdata` numeric matrix is required when the Royston-Parmar model includes covariates",
                    ));
                }
                let x_empty = Mat::<f64>::zeros(1, 0);
                self.fit
                    .predict_hazard_function(x_empty.as_ref(), ts)
                    .map_err(so_err)?
            }
        };
        let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(haz.as_ref(), None, Some(&col_labels))
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_events))?,
        )?;
        out.set_name_and_value(
            2,
            "df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.df))?,
        )?;
        out.set_name_and_value(
            3,
            "rank",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.params.len()))?,
        )?;
        out.set_name_and_value(
            4,
            "scale",
            OwnedStringSexp::try_from_scalar(format!("{:?}", self.fit.scale))?,
        )?;
        out.set_name_and_value(
            5,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(6, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(7, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(8, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            9,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }
}

#[savvy]
fn rs_survival_ipcw_brier_score(
    train_time: RealSexp,
    train_event: Sexp,
    test_time: RealSexp,
    test_event: Sexp,
    survival_probs: RealSexp,
    time: f64,
) -> savvy::Result<Sexp> {
    let tr_t = validate_finite_real_slice("train_time", train_time.as_slice())?;
    let tr_e = validate_bool_event_sexp(train_event, "train_event")?;
    let te_t = validate_finite_real_slice("test_time", test_time.as_slice())?;
    let te_e = validate_bool_event_sexp(test_event, "test_event")?;
    let sp = validate_finite_real_slice("survival_probs", survival_probs.as_slice())?;
    let t_eval = validate_scalar_f64(time, "time")?;
    let val = ipcw_brier_score(tr_t, &tr_e, te_t, &te_e, sp, t_eval).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_survival_integrated_brier_score(
    train_time: RealSexp,
    train_event: Sexp,
    test_time: RealSexp,
    test_event: Sexp,
    survival_probs: RealSexp,
    times: RealSexp,
) -> savvy::Result<Sexp> {
    let tr_t = validate_finite_real_slice("train_time", train_time.as_slice())?;
    let tr_e = validate_bool_event_sexp(train_event, "train_event")?;
    let te_t = validate_finite_real_slice("test_time", test_time.as_slice())?;
    let te_e = validate_bool_event_sexp(test_event, "test_event")?;
    let sp_ref = real_matrix_as_mat_ref(&survival_probs, "survival_probs")?;
    let ts = validate_finite_real_slice("times", times.as_slice())?;
    let val = integrated_brier_score(tr_t, &tr_e, te_t, &te_e, sp_ref, ts).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_survival_time_dependent_auc(
    train_time: RealSexp,
    train_event: Sexp,
    test_time: RealSexp,
    test_event: Sexp,
    risk_scores: RealSexp,
    time: f64,
) -> savvy::Result<Sexp> {
    let tr_t = validate_finite_real_slice("train_time", train_time.as_slice())?;
    let tr_e = validate_bool_event_sexp(train_event, "train_event")?;
    let te_t = validate_finite_real_slice("test_time", test_time.as_slice())?;
    let te_e = validate_bool_event_sexp(test_event, "test_event")?;
    let rs = validate_finite_real_slice("risk_scores", risk_scores.as_slice())?;
    let t_eval = validate_scalar_f64(time, "time")?;
    let val = time_dependent_auc(tr_t, &tr_e, te_t, &te_e, rs, t_eval).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}
