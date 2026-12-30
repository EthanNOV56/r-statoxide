//! Survival and reliability analysis (`so-survival`) via `savvy`.
//!
//! Exposes Kaplan-Meier, Nelson-Aalen, Fleming-Harrington, weighted K-sample Log-Rank &
//! trend tests, Cox PH (formula & matrix), AFT (Weibull/Exponential/LogNormal/LogLogistic/
//! GenGamma/PiecewiseExponential), Royston-Parmar splines, Harrell's & Uno's C-index,
//! IPCW Brier / IBS, time-dependent ROC-AUC, Aalen-Johansen CIF, Fine-Gray competing risks,
//! Random Survival Forests, Elastic-Net Coxnet & CV-Coxnet, Mixture Cure models, Shared
//! Frailty Cox, Aalen Additive Hazards, Turnbull NPMLE, Survival Calibration, Multi-State
//! models (Aalen-Johansen & Markov Cox), Recurrent Event regression, and MCF estimators.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with survival model parameters"
)]

use std::collections::BTreeMap;

use savvy::{
    savvy, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_core::MissingPolicy;
use so_linalg::Mat;
use so_special::norm_isf;
use so_survival::{
    concordance_index_details, cv_coxnet, integrated_brier_score, ipcw_brier_score,
    logrank_trend_test, mcf_ghosh_lin, mcf_nelson_aalen, survival_calibration, time_dependent_auc,
    uno_c_index, weighted_logrank_test, AalenAdditiveModel, AalenConfig, AalenFit, AalenJohansen,
    AalenJohansenFit, AalenWeightKind, AftConfig, AftFamily, AftFit, AftModel, CoxConfig, CoxPhFit,
    CoxPhModel, CoxTimeVaryingFit, CoxnetConfig, CoxnetModel, CureLatency, CvCoxnetConfig,
    CvCoxnetResult, FineGrayConfig, FineGrayFit, FineGrayModel, FlemingHarrington,
    FlemingHarringtonFit, FrailtyDist, KaplanMeier, KaplanMeierFit, KmCiMethod, LogRankWeight,
    McfResult, MixtureCureConfig, MixtureCureFit, MixtureCureModel, MultiStateAjFit,
    MultiStateCoxConfig, MultiStateCoxFit, MultiStateEpisode, MultiStateModel, NelsonAalen,
    NelsonAalenFit, RandomSurvivalForest, RecurrentConfig, RecurrentEventFit, RecurrentEventModel,
    RecurrentMethod, RoystonParmarConfig, RoystonParmarFit, RoystonParmarModel, RoystonParmarScale,
    RsfConfig, RsfSampleMode, RsfSplitRule, RsfSplitSearch, SharedFrailtyConfig, SharedFrailtyCox,
    SharedFrailtyFit, StratumBaseline, SurvCalibMethod, TieMethod, TransitionCovariateMode,
    TransitionGraph, TurnbullConfig, TurnbullFit, TurnbullNpmle, ZphTransform,
};

use crate::convert::{
    conf_ints_to_r_matrix, confint_matrix, extract_opt_weights, hypothesis_test_to_r,
    level_to_alpha, mat_to_r_matrix, named_real_vec, opt_real_vec, opt_string_vec,
    rows_to_r_matrix, scalar_bool, so_err, usize_to_i32, weight_kind_label,
};
use crate::na_bridge::{
    classify_real, extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy,
    extract_r_table, extract_real_vec_for_policy, is_r_na_int, parse_missing_policy,
    real_matrix_as_mat_ref, validate_bool_event_sexp, validate_finite_real_slice,
    validate_nonneg_usize, validate_nonneg_usize_sexp, validate_positive_usize,
    validate_scalar_f64, validate_seed, RealSentinel,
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
            "martingale" => {
                Ok(OwnedRealSexp::try_from_slice(&self.fit.martingale_residuals)?.into())
            }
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
                    savvy::Error::new(
                        "predict(type = 'survival') requires a numeric `times` vector",
                    )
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

// ============================================================================
// Parsing & marshaling helpers for Track 2-4 Survival Models
// ============================================================================

fn tie_method_label(method: TieMethod) -> &'static str {
    match method {
        TieMethod::Efron => "efron",
        TieMethod::Breslow => "breslow",
        TieMethod::Exact => "exact",
    }
}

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

fn parse_rsf_split_rule(name: &str) -> savvy::Result<RsfSplitRule> {
    match name.to_ascii_lowercase().as_str() {
        "logrank" | "log_rank" | "log-rank" => Ok(RsfSplitRule::LogRank),
        "logrank_score" | "log_rank_score" | "log-rank-score" | "score" => {
            Ok(RsfSplitRule::LogRankScore)
        }
        other => Err(savvy::Error::new(format!(
            "invalid RSF split_rule `{other}` (expected 'logrank' or 'logrank_score')"
        ))),
    }
}

fn rsf_split_rule_label(rule: RsfSplitRule) -> &'static str {
    match rule {
        RsfSplitRule::LogRank => "logrank",
        RsfSplitRule::LogRankScore => "logrank_score",
    }
}

fn parse_rsf_sample_mode(name: &str, subsample_fraction: f64) -> savvy::Result<RsfSampleMode> {
    match name.to_ascii_lowercase().as_str() {
        "bootstrap" | "swr" => Ok(RsfSampleMode::Bootstrap),
        "subsample" | "swor" => Ok(RsfSampleMode::Subsample {
            fraction: validate_scalar_f64(subsample_fraction, "subsample_fraction")?,
        }),
        other => Err(savvy::Error::new(format!(
            "invalid RSF sample_mode `{other}` (expected 'bootstrap' or 'subsample')"
        ))),
    }
}

fn rsf_sample_mode_label(mode: RsfSampleMode) -> &'static str {
    match mode {
        RsfSampleMode::Bootstrap => "bootstrap",
        RsfSampleMode::Subsample { .. } => "subsample",
    }
}

fn parse_rsf_split_search(name: &str, n_split: usize) -> savvy::Result<RsfSplitSearch> {
    match name.to_ascii_lowercase().as_str() {
        "exact" => Ok(RsfSplitSearch::Exact),
        "random" => Ok(RsfSplitSearch::Random { n_split }),
        "quantile" => Ok(RsfSplitSearch::Quantile { n_split }),
        other => Err(savvy::Error::new(format!(
            "invalid RSF split_search `{other}` (expected 'exact', 'random', or 'quantile')"
        ))),
    }
}

fn rsf_split_search_label(search: RsfSplitSearch) -> &'static str {
    match search {
        RsfSplitSearch::Exact => "exact",
        RsfSplitSearch::Random { .. } => "random",
        RsfSplitSearch::Quantile { .. } => "quantile",
    }
}

fn parse_cure_latency(name: &str) -> savvy::Result<CureLatency> {
    match name.to_ascii_lowercase().as_str() {
        "weibull" => Ok(CureLatency::Weibull),
        "cox" | "ph" => Ok(CureLatency::Cox),
        other => Err(savvy::Error::new(format!(
            "invalid mixture cure latency `{other}` (expected 'weibull' or 'cox')"
        ))),
    }
}

fn cure_latency_label(latency: CureLatency) -> &'static str {
    match latency {
        CureLatency::Weibull => "weibull",
        CureLatency::Cox => "cox",
    }
}

fn parse_frailty_dist(name: &str) -> savvy::Result<FrailtyDist> {
    match name.to_ascii_lowercase().as_str() {
        "gamma" => Ok(FrailtyDist::Gamma),
        "log_normal" | "lognormal" | "log-normal" | "gaussian" => Ok(FrailtyDist::LogNormal),
        other => Err(savvy::Error::new(format!(
            "invalid frailty dist `{other}` (expected 'gamma' or 'log_normal')"
        ))),
    }
}

fn frailty_dist_label(dist: FrailtyDist) -> &'static str {
    match dist {
        FrailtyDist::Gamma => "gamma",
        FrailtyDist::LogNormal => "log_normal",
    }
}

fn parse_aalen_weight_kind(name: &str) -> savvy::Result<AalenWeightKind> {
    match name.to_ascii_lowercase().as_str() {
        "variance_inverse" | "variance-inverse" | "var_inv" | "aalen" => {
            Ok(AalenWeightKind::VarianceInverse)
        }
        "uniform" | "unit" => Ok(AalenWeightKind::Uniform),
        other => Err(savvy::Error::new(format!(
            "invalid Aalen weight_kind `{other}` (expected 'variance_inverse' or 'uniform')"
        ))),
    }
}

fn parse_surv_calib_method(name: &str) -> savvy::Result<SurvCalibMethod> {
    match name.to_ascii_lowercase().as_str() {
        "natural_spline" | "natural-spline" | "spline" => Ok(SurvCalibMethod::NaturalSpline),
        "ipcw_loess" | "ipcw-loess" | "loess" => Ok(SurvCalibMethod::IpcwLoess),
        other => Err(savvy::Error::new(format!(
            "invalid survival calibration method `{other}` (expected 'natural_spline' or 'ipcw_loess')"
        ))),
    }
}

fn parse_transition_covariate_mode(name: &str) -> savvy::Result<TransitionCovariateMode> {
    match name.to_ascii_lowercase().as_str() {
        "transition_specific" | "transition-specific" | "specific" => {
            Ok(TransitionCovariateMode::TransitionSpecific)
        }
        "shared" | "common" => Ok(TransitionCovariateMode::Shared),
        other => Err(savvy::Error::new(format!(
            "invalid transition covariate mode `{other}` (expected 'transition_specific' or 'shared')"
        ))),
    }
}

fn transition_covariate_mode_label(mode: TransitionCovariateMode) -> &'static str {
    match mode {
        TransitionCovariateMode::TransitionSpecific => "transition_specific",
        TransitionCovariateMode::Shared => "shared",
    }
}

fn parse_recurrent_method(name: &str) -> savvy::Result<RecurrentMethod> {
    match name.to_ascii_lowercase().as_str() {
        "andersen_gill" | "andersen-gill" | "ag" => Ok(RecurrentMethod::AndersenGill),
        "pwp_total_time" | "pwp-total-time" | "pwp_tt" | "pwp-tt" => {
            Ok(RecurrentMethod::PwpTotalTime)
        }
        "pwp_gap_time" | "pwp-gap-time" | "pwp_gt" | "pwp-gt" => Ok(RecurrentMethod::PwpGapTime),
        "wlw_marginal" | "wlw-marginal" | "wlw" => Ok(RecurrentMethod::WlwMarginal),
        other => Err(savvy::Error::new(format!(
            "invalid recurrent event method `{other}` (expected 'andersen_gill', 'pwp_total_time', 'pwp_gap_time', or 'wlw_marginal')"
        ))),
    }
}

fn recurrent_method_label(method: RecurrentMethod) -> &'static str {
    match method {
        RecurrentMethod::AndersenGill => "andersen_gill",
        RecurrentMethod::PwpTotalTime => "pwp_total_time",
        RecurrentMethod::PwpGapTime => "pwp_gap_time",
        RecurrentMethod::WlwMarginal => "wlw_marginal",
    }
}

fn diag_se_from_mat(m: &Mat<f64>) -> Vec<f64> {
    let p = m.nrows().min(m.ncols());
    (0..p).map(|j| m[(j, j)].max(0.0).sqrt()).collect()
}

fn extract_id_vec(sexp: Sexp, name: &str) -> savvy::Result<Vec<usize>> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            let is_factor = int_s.get_attrib("levels")?.is_some();
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            if is_factor {
                for (idx, &v) in raw.iter().enumerate() {
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "missing NA in factor `{name}` at 1-based index {}",
                            idx + 1
                        )));
                    }
                    if v < 1 {
                        return Err(savvy::Error::new(format!(
                            "invalid factor code {v} in `{name}` at 1-based index {}",
                            idx + 1
                        )));
                    }
                    out.push(usize::try_from(v - 1).map_err(|_| {
                        savvy::Error::new(format!("factor code {v} in `{name}` out of range"))
                    })?);
                }
            } else {
                for (idx, &v) in raw.iter().enumerate() {
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "missing NA_integer_ in `{name}` at 1-based index {}",
                            idx + 1
                        )));
                    }
                    if v < 0 {
                        return Err(savvy::Error::new(format!(
                            "`{name}` must be non-negative; found {v} at 1-based index {}",
                            idx + 1
                        )));
                    }
                    out.push(usize::try_from(v).map_err(|_| {
                        savvy::Error::new(format!("`{name}` value {v} out of range"))
                    })?);
                }
            }
            Ok(out)
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice(name, real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v < 0.0 || v.fract() != 0.0 || v > (i32::MAX as f64) {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain non-negative integer values; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(v as usize);
            }
            Ok(out)
        }
        TypedSexp::String(str_s) => {
            let mut map: BTreeMap<&str, usize> = BTreeMap::new();
            let mut out = Vec::with_capacity(str_s.len());
            for (idx, s) in str_s.iter().enumerate() {
                if s.is_na() {
                    return Err(savvy::Error::new(format!(
                        "missing NA_character_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                let next_id = map.len();
                let id = *map.entry(s).or_insert(next_id);
                out.push(id);
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be an integer, numeric, factor, or character vector, got `{ty_name}`"
            )))
        }
    }
}

fn validate_turnbull_right_slice(data: &[f64]) -> savvy::Result<&[f64]> {
    for (idx, &v) in data.iter().enumerate() {
        match classify_real(v) {
            RealSentinel::Finite => {}
            RealSentinel::Infinite if v.is_sign_positive() => {}
            RealSentinel::Infinite => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `right` at 1-based index {}: found -Inf (only +Inf is allowed for right-censored endpoints)",
                    idx + 1
                )));
            }
            RealSentinel::NaReal => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `right` at 1-based index {}: found NA_real_",
                    idx + 1
                )));
            }
            RealSentinel::Nan => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `right` at 1-based index {}: found NaN",
                    idx + 1
                )));
            }
        }
    }
    Ok(data)
}

fn extract_to_state_sexp(sexp: Sexp) -> savvy::Result<Vec<Option<usize>>> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) || v == -1 {
                    out.push(None);
                } else if v < 0 {
                    return Err(savvy::Error::new(format!(
                        "`to_state` requires non-negative state indices or NA/-1 for right-censored; found {v} at 1-based index {}",
                        idx + 1
                    )));
                } else {
                    out.push(Some(usize::try_from(v).map_err(|_| {
                        savvy::Error::new(format!("`to_state` value {v} out of range"))
                    })?));
                }
            }
            Ok(out)
        }
        TypedSexp::Real(real_s) => {
            let mut out = Vec::with_capacity(real_s.len());
            for (idx, &v) in real_s.as_slice().iter().enumerate() {
                match classify_real(v) {
                    RealSentinel::Infinite => {
                        return Err(savvy::Error::new(format!(
                            "non-finite Inf/-Inf in `to_state` at 1-based index {}",
                            idx + 1
                        )));
                    }
                    RealSentinel::NaReal | RealSentinel::Nan => out.push(None),
                    RealSentinel::Finite => {
                        if v == -1.0 {
                            out.push(None);
                        } else if v < 0.0 || v.fract() != 0.0 || v > (i32::MAX as f64) {
                            return Err(savvy::Error::new(format!(
                                "`to_state` requires non-negative integer state indices or NA/-1; found {v} at 1-based index {}",
                                idx + 1
                            )));
                        } else {
                            out.push(Some(v as usize));
                        }
                    }
                }
            }
            Ok(out)
        }
        TypedSexp::Logical(lgl_s) => {
            let raw = lgl_s.as_slice_raw();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    out.push(None);
                } else {
                    return Err(savvy::Error::new(format!(
                        "`to_state` logical vector may only contain NA (use integer state indices); found non-NA logical at 1-based index {}",
                        idx + 1
                    )));
                }
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`to_state` must be an integer or numeric vector (with NA or -1 for right-censored), got `{ty_name}`"
            )))
        }
    }
}

fn extract_transition_graph_sexp(
    n_states: usize,
    transitions: Sexp,
    state_names: Option<Vec<String>>,
) -> savvy::Result<TransitionGraph> {
    let mut graph = match transitions.into_typed() {
        TypedSexp::String(str_s) => {
            if str_s.len() != 1 {
                return Err(savvy::Error::new(
                    "`transitions` preset must be a single character string",
                ));
            }
            let preset = str_s.iter().next().unwrap_or("");
            if preset.is_na() {
                return Err(savvy::Error::new(
                    "`transitions` preset must not be NA_character_",
                ));
            }
            match preset.to_ascii_lowercase().as_str() {
                "illness_death" | "illness-death" => {
                    if n_states != 3 {
                        return Err(savvy::Error::new(format!(
                            "preset 'illness_death' requires n_states = 3, got {n_states}"
                        )));
                    }
                    TransitionGraph::illness_death(false)
                }
                "illness_death_reversible" | "illness-death-reversible" => {
                    if n_states != 3 {
                        return Err(savvy::Error::new(format!(
                            "preset 'illness_death_reversible' requires n_states = 3, got {n_states}"
                        )));
                    }
                    TransitionGraph::illness_death(true)
                }
                "complete" => TransitionGraph::complete(n_states).map_err(so_err)?,
                "competing_risks" | "competing-risks" => {
                    if n_states < 2 {
                        return Err(savvy::Error::new(format!(
                            "preset 'competing_risks' requires n_states >= 2, got {n_states}"
                        )));
                    }
                    TransitionGraph::competing_risks(n_states - 1).map_err(so_err)?
                }
                other => {
                    return Err(savvy::Error::new(format!(
                        "invalid transitions preset `{other}` (expected 2-column matrix of (from, to) pairs or 'illness_death', 'illness_death_reversible', 'complete', 'competing_risks')"
                    )));
                }
            }
        }
        TypedSexp::Integer(int_s) => {
            let dim = int_s.get_dim().ok_or_else(|| {
                savvy::Error::new(
                    "`transitions` integer input must be a 2-column matrix of (from_state, to_state) pairs",
                )
            })?;
            if dim.len() != 2 || dim[1] != 2 {
                return Err(savvy::Error::new(format!(
                    "`transitions` matrix must have 2 columns, got dim {:?}",
                    dim
                )));
            }
            let nrow = usize::try_from(dim[0]).map_err(|_| {
                savvy::Error::new(format!("invalid `transitions` row count {}", dim[0]))
            })?;
            let raw = int_s.as_slice();
            let mut edges = Vec::with_capacity(nrow);
            for r in 0..nrow {
                let u_raw = raw[r];
                let v_raw = raw[nrow + r];
                if is_r_na_int(u_raw) || is_r_na_int(v_raw) || u_raw < 0 || v_raw < 0 {
                    return Err(savvy::Error::new(format!(
                        "`transitions` row {} must contain non-negative non-NA state indices",
                        r + 1
                    )));
                }
                let u = usize::try_from(u_raw)
                    .map_err(|_| savvy::Error::new("`transitions` index out of range"))?;
                let v = usize::try_from(v_raw)
                    .map_err(|_| savvy::Error::new("`transitions` index out of range"))?;
                edges.push((u, v));
            }
            TransitionGraph::new(n_states, &edges).map_err(so_err)?
        }
        TypedSexp::Real(real_s) => {
            let dim = real_s.get_dim().ok_or_else(|| {
                savvy::Error::new(
                    "`transitions` numeric input must be a 2-column matrix of (from_state, to_state) pairs",
                )
            })?;
            if dim.len() != 2 || dim[1] != 2 {
                return Err(savvy::Error::new(format!(
                    "`transitions` matrix must have 2 columns, got dim {:?}",
                    dim
                )));
            }
            let nrow = usize::try_from(dim[0]).map_err(|_| {
                savvy::Error::new(format!("invalid `transitions` row count {}", dim[0]))
            })?;
            let slice = validate_finite_real_slice("transitions", real_s.as_slice())?;
            let mut edges = Vec::with_capacity(nrow);
            for r in 0..nrow {
                let u_f = slice[r];
                let v_f = slice[nrow + r];
                if u_f < 0.0
                    || v_f < 0.0
                    || u_f.fract() != 0.0
                    || v_f.fract() != 0.0
                    || u_f > (i32::MAX as f64)
                    || v_f > (i32::MAX as f64)
                {
                    return Err(savvy::Error::new(format!(
                        "`transitions` row {} must contain non-negative integer state indices",
                        r + 1
                    )));
                }
                edges.push((u_f as usize, v_f as usize));
            }
            TransitionGraph::new(n_states, &edges).map_err(so_err)?
        }
        TypedSexp::List(list_s) => {
            let mut edges = Vec::with_capacity(list_s.len());
            for (idx, (_, elem)) in list_s.iter().enumerate() {
                let pair =
                    validate_nonneg_usize_sexp(elem, &format!("transitions[[{}]]", idx + 1))?;
                if pair.len() != 2 {
                    return Err(savvy::Error::new(format!(
                        "`transitions[[{}]]` must be a length-2 (from_state, to_state) pair, got length {}",
                        idx + 1,
                        pair.len()
                    )));
                }
                edges.push((pair[0], pair[1]));
            }
            TransitionGraph::new(n_states, &edges).map_err(so_err)?
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            return Err(savvy::Error::new(format!(
                "`transitions` must be a preset string, a 2-column matrix, or a list of (from, to) pairs, got `{ty_name}`"
            )));
        }
    };
    if let Some(names) = state_names {
        graph = graph.with_state_names(names).map_err(so_err)?;
    }
    Ok(graph)
}

fn build_multistate_episodes_r(
    subject_id: Sexp,
    start: &RealSexp,
    stop: &RealSexp,
    from_state: Sexp,
    to_state: Sexp,
    weights: Option<RealSexp>,
) -> savvy::Result<Vec<MultiStateEpisode>> {
    let sids = extract_id_vec(subject_id, "subject_id")?;
    let starts = validate_finite_real_slice("start", start.as_slice())?;
    let stops = validate_finite_real_slice("stop", stop.as_slice())?;
    let froms = validate_nonneg_usize_sexp(from_state, "from_state")?;
    let tos = extract_to_state_sexp(to_state)?;
    let n = sids.len();
    if starts.len() != n || stops.len() != n || froms.len() != n || tos.len() != n {
        return Err(savvy::Error::new(format!(
            "multistate episode vectors must have equal length (subject_id={}, start={}, stop={}, from_state={}, to_state={})",
            n,
            starts.len(),
            stops.len(),
            froms.len(),
            tos.len()
        )));
    }
    let ws = opt_real_vec(weights, "weights")?;
    if let Some(ref wv) = ws {
        if wv.len() != n {
            return Err(savvy::Error::new(format!(
                "`weights` length ({}) must match episode count ({n})",
                wv.len()
            )));
        }
    }
    let mut eps = Vec::with_capacity(n);
    for i in 0..n {
        let mut ep = MultiStateEpisode::new(sids[i], starts[i], stops[i], froms[i], tos[i]);
        if let Some(ref wv) = ws {
            ep = ep.with_weight(wv[i]);
        }
        eps.push(ep);
    }
    Ok(eps)
}

fn vec_mat_to_r_array3(mats: &[Mat<f64>], nrows: usize, ncols: usize) -> savvy::Result<Sexp> {
    let m = mats.len();
    let mut out = OwnedRealSexp::new(m * nrows * ncols)?;
    {
        let buf = out.as_mut_slice();
        for (k, mat) in mats.iter().enumerate() {
            for c in 0..ncols {
                for r in 0..nrows {
                    buf[k + m * (r + nrows * c)] = mat[(r, c)];
                }
            }
        }
    }
    out.set_dim(&[m, nrows, ncols])?;
    Ok(out.into())
}

fn stratum_baselines_to_r(baselines: &[StratumBaseline]) -> savvy::Result<Sexp> {
    let mut list = OwnedListSexp::new(baselines.len(), false)?;
    for (idx, b) in baselines.iter().enumerate() {
        let mut entry = OwnedListSexp::new(5, true)?;
        entry.set_name_and_value(
            0,
            "stratum_id",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(b.stratum_id))?,
        )?;
        entry.set_name_and_value(1, "timeline", OwnedRealSexp::try_from_slice(&b.timeline)?)?;
        entry.set_name_and_value(
            2,
            "cumulative_hazard",
            OwnedRealSexp::try_from_slice(&b.cumulative_hazard)?,
        )?;
        entry.set_name_and_value(
            3,
            "centered_cumulative_hazard",
            OwnedRealSexp::try_from_slice(&b.centered_cumulative_hazard)?,
        )?;
        entry.set_name_and_value(
            4,
            "baseline_survival",
            OwnedRealSexp::try_from_slice(&b.baseline_survival)?,
        )?;
        list.set_value(idx, entry)?;
    }
    Ok(list.into())
}

fn cox_tv_fit_to_r(fit: &CoxTimeVaryingFit) -> savvy::Result<Sexp> {
    let naive_se = diag_se_from_mat(&fit.naive_vcov);
    let robust_se = diag_se_from_mat(&fit.robust_vcov);
    let mut out = OwnedListSexp::new(26, true)?;
    out.set_name_and_value(
        0,
        "coef",
        named_real_vec(&fit.coefficients, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        1,
        "hazard_ratios",
        named_real_vec(&fit.hazard_ratios, &fit.col_names)?,
    )?;
    out.set_name_and_value(2, "se", named_real_vec(&fit.std_errors, &fit.col_names)?)?;
    out.set_name_and_value(3, "naive_se", named_real_vec(&naive_se, &fit.col_names)?)?;
    out.set_name_and_value(4, "robust_se", named_real_vec(&robust_se, &fit.col_names)?)?;
    out.set_name_and_value(
        5,
        "vcov",
        mat_to_r_matrix(
            fit.vcov.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(
        6,
        "naive_vcov",
        mat_to_r_matrix(
            fit.naive_vcov.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(
        7,
        "robust_vcov",
        mat_to_r_matrix(
            fit.robust_vcov.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(8, "z_stats", named_real_vec(&fit.z_values, &fit.col_names)?)?;
    out.set_name_and_value(
        9,
        "p_values",
        named_real_vec(&fit.p_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        10,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(&fit.col_names))?,
    )?;
    out.set_name_and_value(
        11,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_partial_likelihood)?,
    )?;
    out.set_name_and_value(
        12,
        "null_log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.null_log_partial_likelihood)?,
    )?;
    out.set_name_and_value(13, "lr_test", hypothesis_test_to_r(fit.lr_test.clone())?)?;
    out.set_name_and_value(
        14,
        "wald_test",
        hypothesis_test_to_r(fit.wald_test.clone())?,
    )?;
    out.set_name_and_value(
        15,
        "score_test",
        hypothesis_test_to_r(fit.score_test.clone())?,
    )?;
    out.set_name_and_value(
        16,
        "baseline_hazards",
        stratum_baselines_to_r(&fit.baseline_hazards)?,
    )?;
    out.set_name_and_value(
        17,
        "score_residuals",
        mat_to_r_matrix(fit.score_residuals.as_ref(), None, Some(&fit.col_names))?,
    )?;
    out.set_name_and_value(18, "x_mean", named_real_vec(&fit.x_mean, &fit.col_names)?)?;
    out.set_name_and_value(
        19,
        "feature_names",
        OwnedStringSexp::try_from_slice(&fit.col_names)?,
    )?;
    out.set_name_and_value(
        20,
        "n_intervals",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_intervals))?,
    )?;
    out.set_name_and_value(
        21,
        "n_subjects",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_subjects))?,
    )?;
    out.set_name_and_value(
        22,
        "n_events",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_events))?,
    )?;
    out.set_name_and_value(23, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        24,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(25, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    Ok(out.into())
}

fn build_coxnet_config_r(
    l1_ratio: f64,
    n_lambdas: i32,
    ties: &str,
    standardize: bool,
    max_iter: i32,
    tol: f64,
    lambda_min_ratio: Option<f64>,
    lambdas: Option<RealSexp>,
    penalty_factor: Option<RealSexp>,
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
) -> savvy::Result<CoxnetConfig> {
    let typed_weights = extract_opt_weights(weights, weight_type, MissingPolicy::Raise)?;
    Ok(CoxnetConfig {
        l1_ratio: validate_scalar_f64(l1_ratio, "l1_ratio")?,
        n_lambdas: validate_positive_usize(n_lambdas, "n_lambdas")?,
        lambda_min_ratio: parse_opt_scalar_f64(lambda_min_ratio, "lambda_min_ratio")?,
        lambdas: opt_real_vec(lambdas, "lambdas")?,
        penalty_factor: opt_real_vec(penalty_factor, "penalty_factor")?,
        tie_method: parse_tie_method(ties)?,
        weights: typed_weights,
        standardize,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
    })
}

fn coxnet_model_to_r(fit: &CoxnetModel) -> savvy::Result<Sexp> {
    let n_nz: Vec<i32> = fit.n_nonzero.iter().map(|&v| usize_to_i32(v)).collect();
    let mut out = OwnedListSexp::new(17, true)?;
    out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&fit.lambdas)?)?;
    out.set_name_and_value(
        1,
        "coefficients",
        mat_to_r_matrix(fit.coefficients.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(2, "n_nonzero", OwnedIntegerSexp::try_from_slice(&n_nz)?)?;
    out.set_name_and_value(
        3,
        "log_partial_likelihoods",
        OwnedRealSexp::try_from_slice(&fit.log_partial_likelihoods)?,
    )?;
    out.set_name_and_value(
        4,
        "deviance_ratios",
        OwnedRealSexp::try_from_slice(&fit.deviance_ratios)?,
    )?;
    out.set_name_and_value(
        5,
        "null_log_partial_likelihood",
        OwnedRealSexp::try_from_scalar(fit.null_log_partial_likelihood)?,
    )?;
    out.set_name_and_value(
        6,
        "saturated_log_partial_likelihood",
        OwnedRealSexp::try_from_scalar(fit.saturated_log_partial_likelihood)?,
    )?;
    out.set_name_and_value(
        7,
        "kkt_violations",
        OwnedRealSexp::try_from_slice(&fit.kkt_violations)?,
    )?;
    out.set_name_and_value(
        8,
        "converged",
        OwnedLogicalSexp::try_from_slice(&fit.converged)?,
    )?;
    out.set_name_and_value(
        9,
        "col_means",
        OwnedRealSexp::try_from_slice(&fit.col_means)?,
    )?;
    out.set_name_and_value(
        10,
        "col_scales",
        OwnedRealSexp::try_from_slice(&fit.col_scales)?,
    )?;
    out.set_name_and_value(
        11,
        "event_times",
        OwnedRealSexp::try_from_slice(&fit.event_times)?,
    )?;
    out.set_name_and_value(
        12,
        "baseline_chf",
        mat_to_r_matrix(fit.baseline_chf.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        13,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        14,
        "n_features",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_features))?,
    )?;
    out.set_name_and_value(
        15,
        "l1_ratio",
        OwnedRealSexp::try_from_scalar(fit.l1_ratio)?,
    )?;
    out.set_name_and_value(
        16,
        "ties",
        OwnedStringSexp::try_from_scalar(tie_method_label(fit.tie_method))?,
    )?;
    Ok(out.into())
}

fn extract_recurrent_times_list(list: &ListSexp) -> savvy::Result<Vec<Vec<f64>>> {
    let mut out = Vec::with_capacity(list.len());
    for (idx, (_, elem)) in list.iter().enumerate() {
        let label = format!("recurrent_times[[{}]]", idx + 1);
        if elem.is_null() {
            out.push(Vec::new());
            continue;
        }
        match elem.into_typed() {
            TypedSexp::Real(r) => {
                let s = validate_finite_real_slice(&label, r.as_slice())?;
                out.push(s.to_vec());
            }
            TypedSexp::Integer(iv) => {
                let raw = iv.as_slice();
                let mut v = Vec::with_capacity(raw.len());
                for (j, &x) in raw.iter().enumerate() {
                    if is_r_na_int(x) {
                        return Err(savvy::Error::new(format!(
                            "missing NA_integer_ in `{label}` at 1-based index {}",
                            j + 1
                        )));
                    }
                    v.push(f64::from(x));
                }
                out.push(v);
            }
            other => {
                let ty_name = Sexp(other.into()).get_human_readable_type_name();
                return Err(savvy::Error::new(format!(
                    "`{label}` must be a numeric/integer vector or NULL, got `{ty_name}`"
                )));
            }
        }
    }
    Ok(out)
}

// ============================================================================
// 1. Random Survival Forest (`RsfHandle`)
// ============================================================================

#[savvy]
struct RsfHandle {
    fit: RandomSurvivalForest,
}

#[savvy]
impl RsfHandle {
    fn fit(
        x: RealSexp,
        time: RealSexp,
        event: Sexp,
        n_trees: i32,
        min_node_size: i32,
        min_events: i32,
        min_child_events: i32,
        split_rule: &str,
        split_search: &str,
        n_split: i32,
        sample_mode: &str,
        subsample_fraction: f64,
        seed: i32,
        compute_vimp: bool,
        max_depth: Option<i32>,
        mtry: Option<i32>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let n_split_u = validate_positive_usize(n_split, "n_split")?;
        let cfg = RsfConfig {
            n_trees: validate_positive_usize(n_trees, "n_trees")?,
            max_depth: parse_opt_positive_usize(max_depth, "max_depth")?,
            min_node_size: validate_positive_usize(min_node_size, "min_node_size")?,
            min_events: validate_nonneg_usize(min_events, "min_events")?,
            min_child_events: validate_nonneg_usize(min_child_events, "min_child_events")?,
            mtry: parse_opt_positive_usize(mtry, "mtry")?,
            split_rule: parse_rsf_split_rule(split_rule)?,
            split_search: parse_rsf_split_search(split_search, n_split_u)?,
            sample_mode: parse_rsf_sample_mode(sample_mode, subsample_fraction)?,
            seed: validate_seed(seed)?,
            compute_vimp,
        };
        let fit = RandomSurvivalForest::fit(x_ref, t_s, &ev, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(15, true)?;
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
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_trees))?,
        )?;
        out.set_name_and_value(
            3,
            "event_times",
            OwnedRealSexp::try_from_slice(&self.fit.event_times)?,
        )?;
        out.set_name_and_value(
            4,
            "oob_mortality",
            OwnedRealSexp::try_from_slice(&self.fit.oob_mortality)?,
        )?;
        match self.fit.oob_c_index {
            Some(c) => {
                out.set_name_and_value(5, "oob_c_index", OwnedRealSexp::try_from_scalar(c)?)?
            }
            None => out.set_name_and_value(5, "oob_c_index", NullSexp)?,
        }
        match self.fit.oob_error {
            Some(e) => {
                out.set_name_and_value(6, "oob_error", OwnedRealSexp::try_from_scalar(e)?)?
            }
            None => out.set_name_and_value(6, "oob_error", NullSexp)?,
        }
        match &self.fit.vimp {
            Some(v) => out.set_name_and_value(7, "vimp", OwnedRealSexp::try_from_slice(v)?)?,
            None => out.set_name_and_value(7, "vimp", NullSexp)?,
        }
        out.set_name_and_value(
            8,
            "split_rule",
            OwnedStringSexp::try_from_scalar(rsf_split_rule_label(self.fit.config.split_rule))?,
        )?;
        out.set_name_and_value(
            9,
            "split_search",
            OwnedStringSexp::try_from_scalar(rsf_split_search_label(self.fit.config.split_search))?,
        )?;
        out.set_name_and_value(
            10,
            "sample_mode",
            OwnedStringSexp::try_from_scalar(rsf_sample_mode_label(self.fit.config.sample_mode))?,
        )?;
        out.set_name_and_value(
            11,
            "min_node_size",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.config.min_node_size))?,
        )?;
        match self.fit.config.max_depth {
            Some(d) => out.set_name_and_value(
                12,
                "max_depth",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(d))?,
            )?,
            None => out.set_name_and_value(12, "max_depth", NullSexp)?,
        }
        match self.fit.config.mtry {
            Some(m) => out.set_name_and_value(
                13,
                "mtry",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(m))?,
            )?,
            None => out.set_name_and_value(13, "mtry", NullSexp)?,
        }
        out.set_name_and_value(
            14,
            "seed",
            OwnedIntegerSexp::try_from_scalar(
                i32::try_from(self.fit.config.seed).unwrap_or(i32::MAX),
            )?,
        )?;
        Ok(out.into())
    }

    fn predict_chf(&self, x_new: RealSexp, times: Option<RealSexp>) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let ts_opt = opt_real_vec(times, "times")?;
        let mat = self
            .fit
            .predict_chf(x_ref, ts_opt.as_deref())
            .map_err(so_err)?;
        let grid = ts_opt.as_deref().unwrap_or(&self.fit.event_times);
        let col_labels: Vec<String> = grid.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), None, Some(&col_labels))
    }

    fn predict_survival(&self, x_new: RealSexp, times: Option<RealSexp>) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let ts_opt = opt_real_vec(times, "times")?;
        let mat = self
            .fit
            .predict_survival(x_ref, ts_opt.as_deref())
            .map_err(so_err)?;
        let grid = ts_opt.as_deref().unwrap_or(&self.fit.event_times);
        let col_labels: Vec<String> = grid.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), None, Some(&col_labels))
    }

    fn predict_risk(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let risks = self.fit.predict_risk(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&risks)?.into())
    }

    fn permutation_vimp(&self, x: RealSexp, time: RealSexp, event: Sexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let vimp = self.fit.permutation_vimp(x_ref, t_s, &ev).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&vimp)?.into())
    }
}

// ============================================================================
// 2. Elastic-Net Cox Path & Cross-Validation (`CoxnetHandle`, `CvCoxnetHandle`)
// ============================================================================

#[savvy]
struct CoxnetHandle {
    fit: CoxnetModel,
}

#[savvy]
impl CoxnetHandle {
    fn fit(
        x: RealSexp,
        time: RealSexp,
        event: Sexp,
        l1_ratio: f64,
        n_lambdas: i32,
        ties: &str,
        standardize: bool,
        max_iter: i32,
        tol: f64,
        lambda_min_ratio: Option<f64>,
        lambdas: Option<RealSexp>,
        penalty_factor: Option<RealSexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let cfg = build_coxnet_config_r(
            l1_ratio,
            n_lambdas,
            ties,
            standardize,
            max_iter,
            tol,
            lambda_min_ratio,
            lambdas,
            penalty_factor,
            weights,
            weight_type,
        )?;
        let fit = CoxnetModel::fit(x_ref, t_s, &ev, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        coxnet_model_to_r(&self.fit)
    }

    fn coefficients_at(&self, idx: i32) -> savvy::Result<Sexp> {
        let i0 = validate_positive_usize(idx, "idx")? - 1;
        let coef = self.fit.coefficients_at(i0).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&coef)?.into())
    }

    fn predict_risk_at(&self, x_new: RealSexp, idx: i32) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let i0 = validate_positive_usize(idx, "idx")? - 1;
        let risk = self.fit.predict_risk_at(x_ref, i0).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&risk)?.into())
    }

    fn predict_survival_at(
        &self,
        x_new: RealSexp,
        idx: i32,
        times: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let i0 = validate_positive_usize(idx, "idx")? - 1;
        let ts_opt = opt_real_vec(times, "times")?;
        let mat = self
            .fit
            .predict_survival_at(x_ref, i0, ts_opt.as_deref())
            .map_err(so_err)?;
        let grid = ts_opt.as_deref().unwrap_or(&self.fit.event_times);
        let col_labels: Vec<String> = grid.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), None, Some(&col_labels))
    }
}

#[savvy]
struct CvCoxnetHandle {
    fit: CvCoxnetResult,
}

#[savvy]
impl CvCoxnetHandle {
    fn fit(
        x: RealSexp,
        time: RealSexp,
        event: Sexp,
        n_folds: i32,
        seed: i32,
        l1_ratio: f64,
        n_lambdas: i32,
        ties: &str,
        standardize: bool,
        max_iter: i32,
        tol: f64,
        lambda_min_ratio: Option<f64>,
        lambdas: Option<RealSexp>,
        penalty_factor: Option<RealSexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let coxnet_cfg = build_coxnet_config_r(
            l1_ratio,
            n_lambdas,
            ties,
            standardize,
            max_iter,
            tol,
            lambda_min_ratio,
            lambdas,
            penalty_factor,
            weights,
            weight_type,
        )?;
        let cfg = CvCoxnetConfig {
            coxnet: coxnet_cfg,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            seed: validate_seed(seed)?,
        };
        let fit = cv_coxnet(x_ref, t_s, &ev, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "lambdas",
            OwnedRealSexp::try_from_slice(&self.fit.lambdas)?,
        )?;
        out.set_name_and_value(1, "cvm", OwnedRealSexp::try_from_slice(&self.fit.cvm)?)?;
        out.set_name_and_value(2, "cvsd", OwnedRealSexp::try_from_slice(&self.fit.cvsd)?)?;
        out.set_name_and_value(
            3,
            "best_idx",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.best_idx + 1))?,
        )?;
        out.set_name_and_value(
            4,
            "one_se_idx",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.one_se_idx + 1))?,
        )?;
        out.set_name_and_value(
            5,
            "lambda_min",
            OwnedRealSexp::try_from_scalar(self.fit.lambda_min)?,
        )?;
        out.set_name_and_value(
            6,
            "lambda_1se",
            OwnedRealSexp::try_from_scalar(self.fit.lambda_1se)?,
        )?;
        out.set_name_and_value(7, "full_fit", coxnet_model_to_r(&self.fit.full_fit)?)?;
        Ok(out.into())
    }

    fn coefficients_at(&self, idx: i32) -> savvy::Result<Sexp> {
        let i0 = validate_positive_usize(idx, "idx")? - 1;
        let coef = self.fit.full_fit.coefficients_at(i0).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&coef)?.into())
    }

    fn predict_risk_at(&self, x_new: RealSexp, idx: i32) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let i0 = validate_positive_usize(idx, "idx")? - 1;
        let risk = self
            .fit
            .full_fit
            .predict_risk_at(x_ref, i0)
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&risk)?.into())
    }

    fn predict_survival_at(
        &self,
        x_new: RealSexp,
        idx: i32,
        times: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let i0 = validate_positive_usize(idx, "idx")? - 1;
        let ts_opt = opt_real_vec(times, "times")?;
        let mat = self
            .fit
            .full_fit
            .predict_survival_at(x_ref, i0, ts_opt.as_deref())
            .map_err(so_err)?;
        let grid = ts_opt.as_deref().unwrap_or(&self.fit.full_fit.event_times);
        let col_labels: Vec<String> = grid.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), None, Some(&col_labels))
    }
}

// ============================================================================
// 3. Mixture Cure Model (`MixtureCureHandle`)
// ============================================================================

#[savvy]
struct MixtureCureHandle {
    fit: MixtureCureFit,
}

#[savvy]
impl MixtureCureHandle {
    fn fit(
        x_latency: RealSexp,
        time: RealSexp,
        event: Sexp,
        latency: &str,
        max_iter: i32,
        tol: f64,
        n_boot: i32,
        seed: i32,
        level: f64,
        z_incidence: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x_latency, "x_latency")?;
        let z_ref = match &z_incidence {
            Some(zm) => real_matrix_as_mat_ref(zm, "z_incidence")?,
            None => x_ref,
        };
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let cfg = MixtureCureConfig {
            latency: parse_cure_latency(latency)?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            n_boot: validate_nonneg_usize(n_boot, "n_boot")?,
            seed: validate_seed(seed)?,
            alpha: level_to_alpha(level)?,
        };
        let fit = MixtureCureModel::fit(x_ref, z_ref, t_s, &ev, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(24, true)?;
        out.set_name_and_value(
            0,
            "latency",
            OwnedStringSexp::try_from_scalar(cure_latency_label(self.fit.latency))?,
        )?;
        out.set_name_and_value(
            1,
            "incidence_coef",
            OwnedRealSexp::try_from_slice(&self.fit.incidence_coef)?,
        )?;
        out.set_name_and_value(
            2,
            "incidence_std_errors",
            OwnedRealSexp::try_from_slice(&self.fit.incidence_std_errors)?,
        )?;
        out.set_name_and_value(
            3,
            "incidence_p_values",
            OwnedRealSexp::try_from_slice(&self.fit.incidence_p_values)?,
        )?;
        out.set_name_and_value(
            4,
            "latency_coef",
            OwnedRealSexp::try_from_slice(&self.fit.latency_coef)?,
        )?;
        out.set_name_and_value(
            5,
            "latency_std_errors",
            OwnedRealSexp::try_from_slice(&self.fit.latency_std_errors)?,
        )?;
        out.set_name_and_value(
            6,
            "latency_p_values",
            OwnedRealSexp::try_from_slice(&self.fit.latency_p_values)?,
        )?;
        match self.fit.log_scale {
            Some(v) => {
                out.set_name_and_value(7, "log_scale", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => out.set_name_and_value(7, "log_scale", NullSexp)?,
        }
        match self.fit.log_scale_std_error {
            Some(v) => out.set_name_and_value(
                8,
                "log_scale_std_error",
                OwnedRealSexp::try_from_scalar(v)?,
            )?,
            None => out.set_name_and_value(8, "log_scale_std_error", NullSexp)?,
        }
        match self.fit.scale {
            Some(v) => out.set_name_and_value(9, "scale", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(9, "scale", NullSexp)?,
        }
        out.set_name_and_value(
            10,
            "vcov",
            mat_to_r_matrix(self.fit.vcov.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            11,
            "uncured_weights",
            OwnedRealSexp::try_from_slice(&self.fit.uncured_weights)?,
        )?;
        out.set_name_and_value(
            12,
            "event_times",
            OwnedRealSexp::try_from_slice(&self.fit.event_times)?,
        )?;
        out.set_name_and_value(
            13,
            "baseline_chf",
            OwnedRealSexp::try_from_slice(&self.fit.baseline_chf)?,
        )?;
        out.set_name_and_value(
            14,
            "max_event_time",
            OwnedRealSexp::try_from_scalar(self.fit.max_event_time)?,
        )?;
        out.set_name_and_value(
            15,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(16, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(17, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(
            18,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            19,
            "n_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_events))?,
        )?;
        out.set_name_and_value(
            20,
            "n_incidence_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_incidence_features))?,
        )?;
        out.set_name_and_value(
            21,
            "n_latency_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_latency_features))?,
        )?;
        out.set_name_and_value(22, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            23,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        Ok(out.into())
    }

    fn predict_incidence(&self, z_incidence: RealSexp) -> savvy::Result<Sexp> {
        let z_ref = real_matrix_as_mat_ref(&z_incidence, "z_newdata")?;
        let probs = self.fit.predict_incidence(z_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&probs)?.into())
    }

    fn predict_latency_survival(
        &self,
        x_latency: RealSexp,
        times: RealSexp,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_latency, "newdata")?;
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let mat = self
            .fit
            .predict_latency_survival(x_ref, ts)
            .map_err(so_err)?;
        let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), None, Some(&col_labels))
    }

    fn predict_survival(
        &self,
        x_latency: RealSexp,
        z_incidence: RealSexp,
        times: RealSexp,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_latency, "newdata")?;
        let z_ref = real_matrix_as_mat_ref(&z_incidence, "z_newdata")?;
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let mat = self
            .fit
            .predict_survival(x_ref, z_ref, ts)
            .map_err(so_err)?;
        let col_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), None, Some(&col_labels))
    }
}

// ============================================================================
// 4. Shared Frailty Cox PH (`SharedFrailtyHandle`)
// ============================================================================

#[savvy]
struct SharedFrailtyHandle {
    fit: SharedFrailtyFit,
}

#[savvy]
impl SharedFrailtyHandle {
    fn fit(
        x: RealSexp,
        time: RealSexp,
        event: Sexp,
        clusters: Sexp,
        dist: &str,
        ties: &str,
        n_quad: i32,
        use_ghq: bool,
        max_iter: i32,
        tol: f64,
        level: f64,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let clust = extract_id_vec(clusters, "clusters")?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let cfg = SharedFrailtyConfig {
            dist: parse_frailty_dist(dist)?,
            tie_method: parse_tie_method(ties)?,
            n_quad: validate_positive_usize(n_quad, "n_quad")?,
            use_ghq,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
        };
        let fit = SharedFrailtyCox::fit(x_ref, t_s, &ev, &clust, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let cids: Vec<i32> = self
            .fit
            .cluster_ids
            .iter()
            .map(|&v| usize_to_i32(v))
            .collect();
        let mut out = OwnedListSexp::new(20, true)?;
        out.set_name_and_value(
            0,
            "dist",
            OwnedStringSexp::try_from_scalar(frailty_dist_label(self.fit.dist))?,
        )?;
        out.set_name_and_value(
            1,
            "feature_names",
            OwnedStringSexp::try_from_slice(&self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            2,
            "coef",
            named_real_vec(&self.fit.coefficients, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            3,
            "se",
            named_real_vec(&self.fit.std_errors, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            4,
            "z_stats",
            named_real_vec(&self.fit.z_values, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            5,
            "p_values",
            named_real_vec(&self.fit.p_values, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            6,
            "vcov",
            mat_to_r_matrix(
                self.fit.vcov.as_ref(),
                Some(&self.fit.col_names),
                Some(&self.fit.col_names),
            )?,
        )?;
        out.set_name_and_value(
            7,
            "frailty_variance",
            OwnedRealSexp::try_from_scalar(self.fit.frailty_variance)?,
        )?;
        out.set_name_and_value(8, "cluster_ids", OwnedIntegerSexp::try_from_slice(&cids)?)?;
        out.set_name_and_value(
            9,
            "cluster_log_frailties",
            OwnedRealSexp::try_from_slice(&self.fit.cluster_log_frailties)?,
        )?;
        out.set_name_and_value(
            10,
            "cluster_frailties",
            OwnedRealSexp::try_from_slice(&self.fit.cluster_frailties)?,
        )?;
        match self.fit.kendall_tau {
            Some(tau) => {
                out.set_name_and_value(11, "kendall_tau", OwnedRealSexp::try_from_scalar(tau)?)?
            }
            None => out.set_name_and_value(11, "kendall_tau", NullSexp)?,
        }
        out.set_name_and_value(12, "edf", OwnedRealSexp::try_from_scalar(self.fit.edf)?)?;
        out.set_name_and_value(
            13,
            "marginal_log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.marginal_log_likelihood)?,
        )?;
        out.set_name_and_value(
            14,
            "null_frailty_log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.null_frailty_log_likelihood)?,
        )?;
        out.set_name_and_value(
            15,
            "frailty_lr_stat",
            OwnedRealSexp::try_from_scalar(self.fit.frailty_lr_stat)?,
        )?;
        out.set_name_and_value(
            16,
            "frailty_lr_p_value",
            OwnedRealSexp::try_from_scalar(self.fit.frailty_lr_p_value)?,
        )?;
        out.set_name_and_value(
            17,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            18,
            "n_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_events))?,
        )?;
        out.set_name_and_value(
            19,
            "n_clusters",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_clusters))?,
        )?;
        Ok(out.into())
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
}

// ============================================================================
// 5. Aalen Additive Hazard Regression (`AalenAdditiveHandle`)
// ============================================================================

#[savvy]
struct AalenAdditiveHandle {
    fit: AalenFit,
}

#[savvy]
impl AalenAdditiveHandle {
    fn fit(
        x: RealSexp,
        time: RealSexp,
        event: Sexp,
        fit_intercept: bool,
        weight_kind: &str,
        allow_rank_deficient_tail: bool,
        level: f64,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let t_s = validate_finite_real_slice("time", time.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let typed_weights = extract_opt_weights(weights, weight_type, MissingPolicy::Raise)?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let cfg = AalenConfig {
            fit_intercept,
            weight_kind: parse_aalen_weight_kind(weight_kind)?,
            weights: typed_weights,
            allow_rank_deficient_tail,
            alpha: level_to_alpha(level)?,
            col_names: names,
        };
        let fit = AalenAdditiveModel::fit(x_ref, t_s, &ev, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(12, true)?;
        out.set_name_and_value(
            0,
            "param_names",
            OwnedStringSexp::try_from_slice(&self.fit.param_names)?,
        )?;
        out.set_name_and_value(
            1,
            "event_times",
            OwnedRealSexp::try_from_slice(&self.fit.event_times)?,
        )?;
        out.set_name_and_value(
            2,
            "increments",
            mat_to_r_matrix(
                self.fit.increments.as_ref(),
                None,
                Some(&self.fit.param_names),
            )?,
        )?;
        out.set_name_and_value(
            3,
            "cumulative_coefficients",
            mat_to_r_matrix(
                self.fit.cumulative_coefficients.as_ref(),
                None,
                Some(&self.fit.param_names),
            )?,
        )?;
        out.set_name_and_value(
            4,
            "cumulative_std_errors",
            mat_to_r_matrix(
                self.fit.cumulative_std_errors.as_ref(),
                None,
                Some(&self.fit.param_names),
            )?,
        )?;
        out.set_name_and_value(
            5,
            "terminal_cov",
            mat_to_r_matrix(
                self.fit.terminal_cov.as_ref(),
                Some(&self.fit.param_names),
                Some(&self.fit.param_names),
            )?,
        )?;
        out.set_name_and_value(
            6,
            "test_statistics",
            named_real_vec(&self.fit.test_statistics, &self.fit.param_names)?,
        )?;
        out.set_name_and_value(
            7,
            "test_std_errors",
            named_real_vec(&self.fit.test_std_errors, &self.fit.param_names)?,
        )?;
        out.set_name_and_value(
            8,
            "z_values",
            named_real_vec(&self.fit.z_values, &self.fit.param_names)?,
        )?;
        out.set_name_and_value(
            9,
            "p_values",
            named_real_vec(&self.fit.p_values, &self.fit.param_names)?,
        )?;
        out.set_name_and_value(
            10,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            11,
            "n_event_times",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_event_times))?,
        )?;
        Ok(out.into())
    }

    fn cumulative_coef_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let d = self.fit.param_names.len();
        let mut mat = Mat::<f64>::zeros(ts.len(), d);
        for (i, &t) in ts.iter().enumerate() {
            let row = self.fit.cumulative_coef_at(t);
            for (j, &v) in row.iter().enumerate() {
                mat[(i, j)] = v;
            }
        }
        let row_labels: Vec<String> = ts.iter().map(|t| format!("t={t}")).collect();
        mat_to_r_matrix(mat.as_ref(), Some(&row_labels), Some(&self.fit.param_names))
    }
}

// ============================================================================
// 6. Turnbull NPMLE (`TurnbullHandle`)
// ============================================================================

#[savvy]
struct TurnbullHandle {
    fit: TurnbullFit,
}

#[savvy]
impl TurnbullHandle {
    fn fit(
        left: RealSexp,
        right: RealSexp,
        max_iter: i32,
        tol: f64,
        use_icm: bool,
        left_open: Option<Sexp>,
        right_open: Option<Sexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let ls = validate_finite_real_slice("left", left.as_slice())?;
        let rs = validate_turnbull_right_slice(right.as_slice())?;
        let ws = opt_real_vec(weights, "weights")?;
        let cfg = TurnbullConfig {
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            use_icm,
        };
        let lo_opt = match left_open {
            Some(s) if !s.is_null() => Some(validate_bool_event_sexp(s, "left_open")?),
            _ => None,
        };
        let ro_opt = match right_open {
            Some(s) if !s.is_null() => Some(validate_bool_event_sexp(s, "right_open")?),
            _ => None,
        };
        let fit = match (lo_opt, ro_opt) {
            (None, None) => TurnbullNpmle::fit(ls, rs, ws.as_deref(), &cfg).map_err(so_err)?,
            (Some(lo), Some(ro)) => {
                TurnbullNpmle::fit_with_open_flags(ls, rs, &lo, &ro, ws.as_deref(), &cfg)
                    .map_err(so_err)?
            }
            _ => {
                return Err(savvy::Error::new(
                    "`left_open` and `right_open` must both be provided or both omitted",
                ));
            }
        };
        Ok(Self { fit })
    }

    fn table(&self) -> savvy::Result<Sexp> {
        let left: Vec<f64> = self.fit.intervals.iter().map(|iv| iv.left).collect();
        let right: Vec<f64> = self.fit.intervals.iter().map(|iv| iv.right).collect();
        let mass: Vec<f64> = self.fit.intervals.iter().map(|iv| iv.mass).collect();
        let surv_after: Vec<f64> = self
            .fit
            .intervals
            .iter()
            .map(|iv| iv.survival_after)
            .collect();
        let mut out = OwnedListSexp::new(9, true)?;
        out.set_name_and_value(0, "left", OwnedRealSexp::try_from_slice(&left)?)?;
        out.set_name_and_value(1, "right", OwnedRealSexp::try_from_slice(&right)?)?;
        out.set_name_and_value(2, "mass", OwnedRealSexp::try_from_slice(&mass)?)?;
        out.set_name_and_value(
            3,
            "survival_after",
            OwnedRealSexp::try_from_slice(&surv_after)?,
        )?;
        out.set_name_and_value(
            4,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(
            5,
            "max_kkt_violation",
            OwnedRealSexp::try_from_scalar(self.fit.max_kkt_violation)?,
        )?;
        out.set_name_and_value(6, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            7,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        out.set_name_and_value(
            8,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        Ok(out.into())
    }

    fn survival_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let vals: Vec<f64> = ts.iter().map(|&t| self.fit.survival_at(t)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn survival_bounds_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let mut lower = Vec::with_capacity(ts.len());
        let mut upper = Vec::with_capacity(ts.len());
        for &t in ts {
            let (lo, hi) = self.fit.survival_bounds_at(t);
            lower.push(lo);
            upper.push(hi);
        }
        let mut out = OwnedListSexp::new(3, true)?;
        out.set_name_and_value(0, "time", OwnedRealSexp::try_from_slice(ts)?)?;
        out.set_name_and_value(1, "lower", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(2, "upper", OwnedRealSexp::try_from_slice(&upper)?)?;
        Ok(out.into())
    }
}

// ============================================================================
// 7. Survival Calibration (`rs_survival_calibration`)
// ============================================================================

#[savvy]
fn rs_survival_calibration(
    time: RealSexp,
    event: Sexp,
    predicted_survival: RealSexp,
    horizon: f64,
    method: &str,
) -> savvy::Result<Sexp> {
    let t_s = validate_finite_real_slice("time", time.as_slice())?;
    let ev = validate_bool_event_sexp(event, "event")?;
    let ps = validate_finite_real_slice("predicted_survival", predicted_survival.as_slice())?;
    let h = validate_scalar_f64(horizon, "horizon")?;
    let m = parse_surv_calib_method(method)?;
    let res = survival_calibration(t_s, &ev, ps, h, m).map_err(so_err)?;
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "horizon", OwnedRealSexp::try_from_scalar(res.horizon)?)?;
    out.set_name_and_value(1, "ici", OwnedRealSexp::try_from_scalar(res.ici)?)?;
    out.set_name_and_value(2, "e50", OwnedRealSexp::try_from_scalar(res.e50)?)?;
    out.set_name_and_value(3, "e90", OwnedRealSexp::try_from_scalar(res.e90)?)?;
    out.set_name_and_value(4, "e_max", OwnedRealSexp::try_from_scalar(res.e_max)?)?;
    out.set_name_and_value(5, "slope", OwnedRealSexp::try_from_scalar(res.slope)?)?;
    out.set_name_and_value(6, "slope_se", OwnedRealSexp::try_from_scalar(res.slope_se)?)?;
    out.set_name_and_value(
        7,
        "intercept",
        OwnedRealSexp::try_from_scalar(res.intercept)?,
    )?;
    out.set_name_and_value(
        8,
        "predicted_risk",
        OwnedRealSexp::try_from_slice(&res.predicted_risk)?,
    )?;
    out.set_name_and_value(
        9,
        "calibrated_risk",
        OwnedRealSexp::try_from_slice(&res.calibrated_risk)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 8. Multi-State Survival (`MultiStateAjHandle`, `MultiStateCoxHandle`)
// ============================================================================

#[savvy]
struct MultiStateAjHandle {
    fit: MultiStateAjFit,
}

#[savvy]
impl MultiStateAjHandle {
    fn fit(
        subject_id: Sexp,
        start: RealSexp,
        stop: RealSexp,
        from_state: Sexp,
        to_state: Sexp,
        n_states: i32,
        transitions: Sexp,
        start_time: f64,
        weights: Option<RealSexp>,
        state_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let n_st = validate_positive_usize(n_states, "n_states")?;
        let s_t = validate_scalar_f64(start_time, "start_time")?;
        let eps =
            build_multistate_episodes_r(subject_id, &start, &stop, from_state, to_state, weights)?;
        let graph = extract_transition_graph_sexp(n_st, transitions, opt_string_vec(state_names))?;
        let fit = MultiStateModel::fit_aalen_johansen(&eps, &graph, s_t).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let s = self.fit.n_states;
        let s2 = s * s;
        let n_at_risk_sexp = if self.fit.n_at_risk.is_empty() {
            let mut empty = OwnedRealSexp::new(0)?;
            empty.set_dim(&[0, s])?;
            empty.into()
        } else {
            rows_to_r_matrix(&self.fit.n_at_risk)?
        };
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "n_states",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(s))?,
        )?;
        out.set_name_and_value(
            1,
            "start_time",
            OwnedRealSexp::try_from_scalar(self.fit.start_time)?,
        )?;
        out.set_name_and_value(
            2,
            "timeline",
            OwnedRealSexp::try_from_slice(&self.fit.timeline)?,
        )?;
        out.set_name_and_value(
            3,
            "transition_probs",
            vec_mat_to_r_array3(&self.fit.transition_probs, s, s)?,
        )?;
        out.set_name_and_value(
            4,
            "cov_matrices",
            vec_mat_to_r_array3(&self.fit.cov_matrices, s2, s2)?,
        )?;
        out.set_name_and_value(
            5,
            "std_errors",
            vec_mat_to_r_array3(&self.fit.std_errors, s, s)?,
        )?;
        out.set_name_and_value(
            6,
            "cum_hazards",
            vec_mat_to_r_array3(&self.fit.cum_hazards, s, s)?,
        )?;
        out.set_name_and_value(
            7,
            "d_hazards",
            vec_mat_to_r_array3(&self.fit.d_hazards, s, s)?,
        )?;
        out.set_name_and_value(8, "n_at_risk", n_at_risk_sexp)?;
        out.set_name_and_value(
            9,
            "n_transitions",
            vec_mat_to_r_array3(&self.fit.n_transitions, s, s)?,
        )?;
        Ok(out.into())
    }

    fn transition_prob_at(&self, t: f64) -> savvy::Result<Sexp> {
        let t_v = validate_scalar_f64(t, "time")?;
        let m = self.fit.transition_prob_at(t_v);
        mat_to_r_matrix(m.as_ref(), None, None)
    }

    fn std_error_at(&self, t: f64) -> savvy::Result<Sexp> {
        let t_v = validate_scalar_f64(t, "time")?;
        let m = self.fit.std_error_at(t_v);
        mat_to_r_matrix(m.as_ref(), None, None)
    }

    fn cov_at(&self, t: f64) -> savvy::Result<Sexp> {
        let t_v = validate_scalar_f64(t, "time")?;
        let m = self.fit.cov_at(t_v);
        mat_to_r_matrix(m.as_ref(), None, None)
    }

    fn state_occupation(&self, initial_probs: RealSexp, t: f64) -> savvy::Result<Sexp> {
        let init_s = validate_finite_real_slice("initial_probs", initial_probs.as_slice())?;
        let t_v = validate_scalar_f64(t, "time")?;
        let res = self.fit.state_occupation(init_s, t_v).map_err(so_err)?;
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(0, "time", OwnedRealSexp::try_from_scalar(res.time)?)?;
        out.set_name_and_value(1, "probs", OwnedRealSexp::try_from_slice(&res.probs)?)?;
        out.set_name_and_value(2, "cov", mat_to_r_matrix(res.cov.as_ref(), None, None)?)?;
        out.set_name_and_value(
            3,
            "std_errors",
            OwnedRealSexp::try_from_slice(&res.std_errors)?,
        )?;
        Ok(out.into())
    }

    fn rmst(&self, tau: f64, level: f64) -> savvy::Result<Sexp> {
        let tau_v = validate_scalar_f64(tau, "tau")?;
        let alpha = level_to_alpha(level)?;
        let res = self.fit.rmst(tau_v, alpha).map_err(so_err)?;
        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "start_time",
            OwnedRealSexp::try_from_scalar(res.start_time)?,
        )?;
        out.set_name_and_value(1, "tau", OwnedRealSexp::try_from_scalar(res.tau)?)?;
        out.set_name_and_value(2, "rmst", mat_to_r_matrix(res.rmst.as_ref(), None, None)?)?;
        out.set_name_and_value(
            3,
            "variance",
            mat_to_r_matrix(res.variance.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            4,
            "std_errors",
            mat_to_r_matrix(res.std_errors.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            5,
            "ci_lower",
            mat_to_r_matrix(res.ci_lower.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            6,
            "ci_upper",
            mat_to_r_matrix(res.ci_upper.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(7, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
        Ok(out.into())
    }
}

#[savvy]
struct MultiStateCoxHandle {
    fit: MultiStateCoxFit,
}

#[savvy]
impl MultiStateCoxHandle {
    fn fit(
        subject_id: Sexp,
        start: RealSexp,
        stop: RealSexp,
        from_state: Sexp,
        to_state: Sexp,
        x: RealSexp,
        n_states: i32,
        transitions: Sexp,
        mode: &str,
        ties: &str,
        level: f64,
        l1_ratio: f64,
        penalizer: f64,
        max_iter: i32,
        tol: f64,
        weights: Option<RealSexp>,
        col_names: Option<StringSexp>,
        state_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let n_st = validate_positive_usize(n_states, "n_states")?;
        let eps =
            build_multistate_episodes_r(subject_id, &start, &stop, from_state, to_state, weights)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let graph = extract_transition_graph_sexp(n_st, transitions, opt_string_vec(state_names))?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let cox_cfg = CoxConfig {
            tie_method: parse_tie_method(ties)?,
            penalizer: validate_scalar_f64(penalizer, "penalizer")?,
            l1_ratio: validate_scalar_f64(l1_ratio, "l1_ratio")?,
            robust: true,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..CoxConfig::default()
        };
        let cfg = MultiStateCoxConfig::default()
            .with_mode(parse_transition_covariate_mode(mode)?)
            .with_cox(cox_cfg);
        let fit = MultiStateModel::fit_cox(&eps, x_ref, &graph, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let edges = self.fit.graph.transitions();
        let allowed_from: Vec<i32> = edges.iter().map(|&(u, _)| usize_to_i32(u)).collect();
        let allowed_to: Vec<i32> = edges.iter().map(|&(_, v)| usize_to_i32(v)).collect();

        let mut trans_list = OwnedListSexp::new(self.fit.transitions.len(), false)?;
        for (idx, entry) in self.fit.transitions.iter().enumerate() {
            let mut item = OwnedListSexp::new(6, true)?;
            item.set_name_and_value(
                0,
                "from_state",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(entry.from_state))?,
            )?;
            item.set_name_and_value(
                1,
                "to_state",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(entry.to_state))?,
            )?;
            item.set_name_and_value(
                2,
                "transition_id",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(entry.transition_id))?,
            )?;
            item.set_name_and_value(
                3,
                "n_events",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(entry.n_events))?,
            )?;
            item.set_name_and_value(
                4,
                "n_at_risk_episodes",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(entry.n_at_risk_episodes))?,
            )?;
            match &entry.fit {
                Some(f) => item.set_name_and_value(5, "fit", cox_tv_fit_to_r(f)?)?,
                None => item.set_name_and_value(5, "fit", NullSexp)?,
            }
            trans_list.set_value(idx, item)?;
        }

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "n_states",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.graph.n_states))?,
        )?;
        out.set_name_and_value(
            1,
            "mode",
            OwnedStringSexp::try_from_scalar(transition_covariate_mode_label(self.fit.mode))?,
        )?;
        out.set_name_and_value(
            2,
            "n_covariates",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_covariates))?,
        )?;
        match &self.fit.graph.state_names {
            Some(names) => {
                out.set_name_and_value(3, "state_names", OwnedStringSexp::try_from_slice(names)?)?
            }
            None => out.set_name_and_value(3, "state_names", NullSexp)?,
        }
        out.set_name_and_value(
            4,
            "allowed_from",
            OwnedIntegerSexp::try_from_slice(&allowed_from)?,
        )?;
        out.set_name_and_value(
            5,
            "allowed_to",
            OwnedIntegerSexp::try_from_slice(&allowed_to)?,
        )?;
        match &self.fit.shared_fit {
            Some(sf) => out.set_name_and_value(6, "shared_fit", cox_tv_fit_to_r(sf)?)?,
            None => out.set_name_and_value(6, "shared_fit", NullSexp)?,
        }
        out.set_name_and_value(7, "transitions", trans_list)?;
        Ok(out.into())
    }

    fn predict_transition_probs(&self, x_new: RealSexp, s: f64, t: f64) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("newdata", x_new.as_slice())?;
        let s_v = validate_scalar_f64(s, "s")?;
        let t_v = validate_scalar_f64(t, "t")?;
        let mat = self
            .fit
            .predict_transition_probs(xs, s_v, t_v)
            .map_err(so_err)?;
        let names = self.fit.graph.state_names.as_deref();
        mat_to_r_matrix(mat.as_ref(), names, names)
    }
}

// ============================================================================
// 9. Recurrent Event Cox Regression (`RecurrentEventHandle`)
// ============================================================================

#[savvy]
struct RecurrentEventHandle {
    fit: RecurrentEventFit,
}

#[savvy]
impl RecurrentEventHandle {
    fn fit(
        x: RealSexp,
        subject_id: Sexp,
        start: RealSexp,
        stop: RealSexp,
        event: Sexp,
        method: &str,
        stratum_specific_coefs: bool,
        ties: &str,
        level: f64,
        l1_ratio: f64,
        penalizer: f64,
        max_iter: i32,
        tol: f64,
        max_order: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let sids = extract_id_vec(subject_id, "subject_id")?;
        let s_s = validate_finite_real_slice("start", start.as_slice())?;
        let e_s = validate_finite_real_slice("stop", stop.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let typed_weights = extract_opt_weights(weights, weight_type, MissingPolicy::Raise)?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let cox_cfg = CoxConfig {
            tie_method: parse_tie_method(ties)?,
            weights: typed_weights,
            penalizer: validate_scalar_f64(penalizer, "penalizer")?,
            l1_ratio: validate_scalar_f64(l1_ratio, "l1_ratio")?,
            robust: true,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..CoxConfig::default()
        };
        let cfg = RecurrentConfig::new(parse_recurrent_method(method)?)
            .with_cox(cox_cfg)
            .with_max_order(parse_opt_positive_usize(max_order, "max_order")?)
            .with_stratum_specific_coefs(stratum_specific_coefs);
        let fit = RecurrentEventModel::fit(x_ref, &sids, s_s, e_s, &ev, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let naive_se = diag_se_from_mat(&self.fit.naive_vcov);
        let mut out = OwnedListSexp::new(22, true)?;
        out.set_name_and_value(
            0,
            "method",
            OwnedStringSexp::try_from_scalar(recurrent_method_label(self.fit.method))?,
        )?;
        out.set_name_and_value(
            1,
            "coef",
            named_real_vec(&self.fit.coefficients, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            2,
            "hazard_ratios",
            named_real_vec(&self.fit.hazard_ratios, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            3,
            "se",
            named_real_vec(&self.fit.std_errors, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            4,
            "naive_se",
            named_real_vec(&naive_se, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            5,
            "vcov",
            mat_to_r_matrix(
                self.fit.vcov.as_ref(),
                Some(&self.fit.col_names),
                Some(&self.fit.col_names),
            )?,
        )?;
        out.set_name_and_value(
            6,
            "naive_vcov",
            mat_to_r_matrix(
                self.fit.naive_vcov.as_ref(),
                Some(&self.fit.col_names),
                Some(&self.fit.col_names),
            )?,
        )?;
        out.set_name_and_value(
            7,
            "z_stats",
            named_real_vec(&self.fit.z_values, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            8,
            "p_values",
            named_real_vec(&self.fit.p_values, &self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            9,
            "conf_int",
            conf_ints_to_r_matrix(&self.fit.conf_int, Some(&self.fit.col_names))?,
        )?;
        out.set_name_and_value(
            10,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_partial_likelihood)?,
        )?;
        out.set_name_and_value(
            11,
            "null_log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.null_log_partial_likelihood)?,
        )?;
        out.set_name_and_value(
            12,
            "wald_test",
            hypothesis_test_to_r(self.fit.wald_test.clone())?,
        )?;
        out.set_name_and_value(
            13,
            "baseline_hazards",
            stratum_baselines_to_r(&self.fit.baseline_hazards)?,
        )?;
        out.set_name_and_value(
            14,
            "feature_names",
            OwnedStringSexp::try_from_slice(&self.fit.col_names)?,
        )?;
        out.set_name_and_value(
            15,
            "n_subjects",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_subjects))?,
        )?;
        out.set_name_and_value(
            16,
            "n_intervals",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_intervals))?,
        )?;
        out.set_name_and_value(
            17,
            "n_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_events))?,
        )?;
        out.set_name_and_value(
            18,
            "n_strata",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_strata))?,
        )?;
        out.set_name_and_value(19, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            20,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        out.set_name_and_value(21, "alpha", OwnedRealSexp::try_from_scalar(self.fit.alpha)?)?;
        Ok(out.into())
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
}

// ============================================================================
// 10. Mean Cumulative Function (`McfHandle`: Nelson-Aalen & Ghosh-Lin)
// ============================================================================

#[savvy]
struct McfHandle {
    inner: McfResult,
}

#[savvy]
impl McfHandle {
    fn fit_nelson_aalen(
        subject_id: Sexp,
        start: RealSexp,
        stop: RealSexp,
        event: Sexp,
        level: f64,
    ) -> savvy::Result<Self> {
        let sids = extract_id_vec(subject_id, "subject_id")?;
        let s_s = validate_finite_real_slice("start", start.as_slice())?;
        let e_s = validate_finite_real_slice("stop", stop.as_slice())?;
        let ev = validate_bool_event_sexp(event, "event")?;
        let alpha = level_to_alpha(level)?;
        let inner = mcf_nelson_aalen(&sids, s_s, e_s, &ev, alpha).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn fit_ghosh_lin(
        followup: RealSexp,
        terminal_event: Sexp,
        recurrent_times: ListSexp,
        level: f64,
    ) -> savvy::Result<Self> {
        let f_s = validate_finite_real_slice("followup", followup.as_slice())?;
        let term_ev = validate_bool_event_sexp(terminal_event, "terminal_event")?;
        let rec_vecs = extract_recurrent_times_list(&recurrent_times)?;
        let alpha = level_to_alpha(level)?;
        let inner = mcf_ghosh_lin(f_s, &term_ev, &rec_vecs, alpha).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn table(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(12, true)?;
        out.set_name_and_value(
            0,
            "timeline",
            OwnedRealSexp::try_from_slice(&self.inner.timeline)?,
        )?;
        out.set_name_and_value(1, "mcf", OwnedRealSexp::try_from_slice(&self.inner.mcf)?)?;
        out.set_name_and_value(
            2,
            "variance",
            OwnedRealSexp::try_from_slice(&self.inner.variance)?,
        )?;
        out.set_name_and_value(
            3,
            "std_error",
            OwnedRealSexp::try_from_slice(&self.inner.std_error)?,
        )?;
        out.set_name_and_value(
            4,
            "ci_lower",
            OwnedRealSexp::try_from_slice(&self.inner.ci_lower)?,
        )?;
        out.set_name_and_value(
            5,
            "ci_upper",
            OwnedRealSexp::try_from_slice(&self.inner.ci_upper)?,
        )?;
        out.set_name_and_value(
            6,
            "n_at_risk",
            OwnedRealSexp::try_from_slice(&self.inner.n_at_risk)?,
        )?;
        out.set_name_and_value(
            7,
            "n_events",
            OwnedRealSexp::try_from_slice(&self.inner.n_events)?,
        )?;
        match &self.inner.n_terminal_events {
            Some(v) => {
                out.set_name_and_value(8, "n_terminal_events", OwnedRealSexp::try_from_slice(v)?)?
            }
            None => out.set_name_and_value(8, "n_terminal_events", NullSexp)?,
        }
        match &self.inner.terminal_survival {
            Some(v) => {
                out.set_name_and_value(9, "terminal_survival", OwnedRealSexp::try_from_slice(v)?)?
            }
            None => out.set_name_and_value(9, "terminal_survival", NullSexp)?,
        }
        out.set_name_and_value(
            10,
            "alpha",
            OwnedRealSexp::try_from_scalar(self.inner.alpha)?,
        )?;
        out.set_name_and_value(
            11,
            "n_subjects",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_subjects))?,
        )?;
        Ok(out.into())
    }

    fn mcf_at(&self, times: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let vals: Vec<f64> = ts.iter().map(|&t| self.inner.mcf_at(t)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }
}
