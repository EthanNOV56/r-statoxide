//! Native R bindings (`so$survey`) for complex survey sampling and small area estimation
//! (`so-survey`) via `savvy`.
//!
//! Exposes multi-stage stratified cluster designs (`SurveyDesign`), replicate-weight designs
//! (`ReplicateDesign`: BRR, Fay's BRR, JK1, JKn, Rao-Wu-Yue bootstrap, custom weights),
//! Deville-Sarndal calibration (`post_stratify`, `rake`, `calibrate_greg` + replicate
//! variants), survey estimators (`svy_mean`, `svy_total`, `svy_ratio`, `svy_quantile`,
//! `svy_glm`, `svy_glm_formula`, Rao-Scott working-Wald / working-LRT tests), complex-survey
//! survival (`svy_km`, `svy_coxph`), Fay-Herriot Small Area Estimation (`sae_fay_herriot`),
//! and AutoInfer 2.0 `Estimate` / `EstimateVec` interoperability.

#![forbid(unsafe_code)]

use savvy::{
    savvy, ListSexp, LogicalSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_core::ConfigBuilder;
use so_optim::IrlsConfig;
use so_survey::{
    calibrate_greg, calibrate_greg_replicates, post_stratify, post_stratify_replicates, rake,
    rake_replicates, sae_fay_herriot, svy_coxph, svy_glm, svy_glm_formula, svy_km, svy_mean,
    svy_quantile, svy_ratio, svy_total, CalibrationFun, FayHerriotResult, FpcSpec, LonelyPsuPolicy,
    QuantileCiMethod, QuantileRule, RakeMargin, RaoScottTestMethod, RaoScottTestResult,
    ReplicateDesign, ReplicateEstimate, ReplicateMethod, SaeMethod, SurveyCoxConfig,
    SurveyCoxPhFit, SurveyCoxTieMethod, SurveyDesign, SurveyDesignBuilder, SurveyEstimateResult,
    SurveyGlmConfig, SurveyGlmFit, SurveyKmResult, SurveyLinearizedInference, SurveyQuantileResult,
};

use crate::convert::{
    conf_ints_to_r_matrix, mat_to_r_matrix, named_real_vec, opt_real_vec, opt_string_vec,
    parse_glm_family_ext, resolve_glm_link, so_err, usize_to_i32,
};
use crate::modules::infer::{InferEstimateHandle, InferEstimateVecHandle, InferSampleHandle};
use crate::na_bridge::{
    extract_group_ids, extract_r_table, is_r_na_int, parse_missing_policy, process_logical_slice,
    real_matrix_as_mat_ref, validate_bool_event_sexp, validate_finite_real_slice,
    validate_nonneg_usize, validate_positive_usize, validate_scalar_f64, validate_seed,
};

// ============================================================================
// Enum & argument parsing helpers
// ============================================================================

fn parse_lonely_psu(name: &str) -> savvy::Result<LonelyPsuPolicy> {
    match name.to_ascii_lowercase().as_str() {
        "fail" => Ok(LonelyPsuPolicy::Fail),
        "certainty" | "remove" => Ok(LonelyPsuPolicy::Certainty),
        "adjust" => Ok(LonelyPsuPolicy::Adjust),
        "average" => Ok(LonelyPsuPolicy::Average),
        other => Err(savvy::Error::new(format!(
            "invalid lonely_psu policy `{other}` (expected 'fail', 'certainty', 'adjust', or 'average')"
        ))),
    }
}

fn lonely_psu_str(policy: LonelyPsuPolicy) -> &'static str {
    match policy {
        LonelyPsuPolicy::Fail => "fail",
        LonelyPsuPolicy::Certainty => "certainty",
        LonelyPsuPolicy::Adjust => "adjust",
        LonelyPsuPolicy::Average => "average",
    }
}

fn parse_replicate_method(
    name: &str,
    rho: f64,
    n_replicates: i32,
    seed: i32,
) -> savvy::Result<ReplicateMethod> {
    match name.to_ascii_lowercase().as_str() {
        "brr" => Ok(ReplicateMethod::Brr),
        "fay" => Ok(ReplicateMethod::Fay {
            rho: validate_scalar_f64(rho, "rho")?,
        }),
        "jk1" => Ok(ReplicateMethod::Jk1),
        "jkn" => Ok(ReplicateMethod::Jkn),
        "rao_wu_bootstrap" | "rao-wu-bootstrap" | "rao_wu" | "bootstrap" | "subbootstrap" => {
            let r = validate_positive_usize(n_replicates, "n_replicates")?;
            let s = validate_seed(seed)?;
            Ok(ReplicateMethod::RaoWuBootstrap {
                n_replicates: r,
                seed: s,
            })
        }
        "custom" => Ok(ReplicateMethod::Custom),
        other => Err(savvy::Error::new(format!(
            "invalid replicate method `{other}` (expected 'brr', 'fay', 'jk1', 'jkn', 'rao_wu_bootstrap', or 'custom')"
        ))),
    }
}

fn replicate_method_str(method: ReplicateMethod) -> &'static str {
    match method {
        ReplicateMethod::Brr => "brr",
        ReplicateMethod::Fay { .. } => "fay",
        ReplicateMethod::Jk1 => "jk1",
        ReplicateMethod::Jkn => "jkn",
        ReplicateMethod::RaoWuBootstrap { .. } => "rao_wu_bootstrap",
        ReplicateMethod::Custom => "custom",
    }
}

fn parse_calibration_fun(
    name: &str,
    lower: Option<f64>,
    upper: Option<f64>,
) -> savvy::Result<CalibrationFun> {
    match name.to_ascii_lowercase().as_str() {
        "linear" | "greg" => {
            if lower.is_some() || upper.is_some() {
                return Err(savvy::Error::new(
                    "`lower` and `upper` bounds are only valid when cal_fun = 'logit'",
                ));
            }
            Ok(CalibrationFun::Linear)
        }
        "raking" | "rake" => {
            if lower.is_some() || upper.is_some() {
                return Err(savvy::Error::new(
                    "`lower` and `upper` bounds are only valid when cal_fun = 'logit'",
                ));
            }
            Ok(CalibrationFun::Raking)
        }
        "logit" => {
            let lo = lower.ok_or_else(|| {
                savvy::Error::new("cal_fun = 'logit' requires `lower` bound (0 <= lower < 1)")
            })?;
            let hi = upper.ok_or_else(|| {
                savvy::Error::new("cal_fun = 'logit' requires `upper` bound (upper > 1)")
            })?;
            Ok(CalibrationFun::Logit {
                lower: validate_scalar_f64(lo, "lower")?,
                upper: validate_scalar_f64(hi, "upper")?,
            })
        }
        other => Err(savvy::Error::new(format!(
            "invalid cal_fun `{other}` (expected 'linear', 'raking', or 'logit')"
        ))),
    }
}

fn parse_quantile_rule(name: &str) -> savvy::Result<QuantileRule> {
    match name.to_ascii_lowercase().as_str() {
        "math" => Ok(QuantileRule::Math),
        "hf7" => Ok(QuantileRule::Hf7),
        other => Err(savvy::Error::new(format!(
            "invalid quantile rule `{other}` (expected 'math' or 'hf7')"
        ))),
    }
}

fn quantile_rule_str(rule: QuantileRule) -> &'static str {
    match rule {
        QuantileRule::Math => "math",
        QuantileRule::Hf7 => "hf7",
    }
}

fn parse_quantile_ci_method(name: &str) -> savvy::Result<QuantileCiMethod> {
    match name.to_ascii_lowercase().as_str() {
        "woodruff" | "mean" => Ok(QuantileCiMethod::Woodruff),
        "beta_wald" | "beta-wald" | "beta" => Ok(QuantileCiMethod::BetaWald),
        other => Err(savvy::Error::new(format!(
            "invalid ci_method `{other}` (expected 'woodruff' or 'beta_wald')"
        ))),
    }
}

fn quantile_ci_method_str(method: QuantileCiMethod) -> &'static str {
    match method {
        QuantileCiMethod::Woodruff => "woodruff",
        QuantileCiMethod::BetaWald => "beta_wald",
    }
}

fn parse_rao_scott_method(name: &str) -> savvy::Result<RaoScottTestMethod> {
    match name.to_ascii_lowercase().as_str() {
        "working_wald" | "working-wald" | "wald" => Ok(RaoScottTestMethod::WorkingWald),
        "working_lrt" | "working-lrt" | "lrt" => Ok(RaoScottTestMethod::WorkingLrt),
        other => Err(savvy::Error::new(format!(
            "invalid Rao-Scott test method `{other}` (expected 'working_wald' or 'working_lrt')"
        ))),
    }
}

fn rao_scott_method_str(method: RaoScottTestMethod) -> &'static str {
    match method {
        RaoScottTestMethod::WorkingWald => "working_wald",
        RaoScottTestMethod::WorkingLrt => "working_lrt",
    }
}

fn parse_cox_tie_method(name: &str) -> savvy::Result<SurveyCoxTieMethod> {
    match name.to_ascii_lowercase().as_str() {
        "efron" => Ok(SurveyCoxTieMethod::Efron),
        "breslow" => Ok(SurveyCoxTieMethod::Breslow),
        other => Err(savvy::Error::new(format!(
            "invalid tie_method `{other}` (expected 'efron' or 'breslow')"
        ))),
    }
}

fn cox_tie_method_str(method: SurveyCoxTieMethod) -> &'static str {
    match method {
        SurveyCoxTieMethod::Efron => "efron",
        SurveyCoxTieMethod::Breslow => "breslow",
    }
}

fn parse_sae_method(name: &str) -> savvy::Result<SaeMethod> {
    match name.to_ascii_lowercase().as_str() {
        "reml" => Ok(SaeMethod::Reml),
        "ml" => Ok(SaeMethod::Ml),
        "fay_herriot" | "fay-herriot" | "fh" => Ok(SaeMethod::FayHerriot),
        "prasad_rao" | "prasad-rao" | "pr" => Ok(SaeMethod::PrasadRao),
        other => Err(savvy::Error::new(format!(
            "invalid SAE method `{other}` (expected 'reml', 'ml', 'fay_herriot', or 'prasad_rao')"
        ))),
    }
}

fn sae_method_str(method: SaeMethod) -> &'static str {
    match method {
        SaeMethod::Reml => "reml",
        SaeMethod::Ml => "ml",
        SaeMethod::FayHerriot => "fay_herriot",
        SaeMethod::PrasadRao => "prasad_rao",
    }
}

fn parse_1based_index(raw: i32, name: &str) -> savvy::Result<usize> {
    if is_r_na_int(raw) || raw < 1 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a 1-based positive integer, got {raw}"
        )));
    }
    usize::try_from(raw - 1).map_err(|_| {
        savvy::Error::new(format!(
            "`{name}` must be a 1-based positive integer, got {raw}"
        ))
    })
}

/// Convert a 1-based R integer/numeric cell index vector (`1..=K`, including R factors)
/// into 0-based `Vec<usize>` indices for `post_stratify`, `rake`, and `rao_scott_test`.
fn extract_1based_usize_vec(sexp: Sexp, name: &str) -> savvy::Result<Vec<usize>> {
    match sexp.into_typed() {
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
                if v < 1 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain 1-based positive integers; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(usize::try_from(v - 1).unwrap_or(0));
            }
            Ok(out)
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice(name, real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v < 1.0 || v.fract() != 0.0 || v > (i32::MAX as f64) {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain 1-based positive integers; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push((v as usize) - 1);
            }
            Ok(out)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be an integer, factor, or integer-valued numeric vector, got `{ty}`"
            )))
        }
    }
}

fn sexp_to_scalar_str(sexp: Sexp, name: &str) -> savvy::Result<String> {
    match sexp.into_typed() {
        TypedSexp::String(st) => {
            if st.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a length-1 character string"
                )));
            }
            let s = st.iter().next().unwrap_or("");
            if s.is_na() {
                return Err(savvy::Error::new(format!(
                    "`{name}` must not be NA_character_"
                )));
            }
            Ok(s.to_owned())
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a character string"
        ))),
    }
}

fn sexp_to_f64_vec(sexp: Sexp, name: &str) -> savvy::Result<Vec<f64>> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => Ok(validate_finite_real_slice(name, r.as_slice())?.to_vec()),
        TypedSexp::Integer(iv) => {
            let raw = iv.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(f64::from(v));
            }
            Ok(out)
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a numeric vector"
        ))),
    }
}

fn extract_fpc_specs(fpc_list: &ListSexp) -> savvy::Result<Vec<FpcSpec>> {
    if fpc_list.is_empty() {
        return Err(savvy::Error::new("`fpc` stage list must not be empty"));
    }
    let mut specs = Vec::with_capacity(fpc_list.len());
    for (idx, (_, elem)) in fpc_list.iter().enumerate() {
        let item = match elem.into_typed() {
            TypedSexp::List(l) => l,
            _ => {
                return Err(savvy::Error::new(format!(
                    "`fpc[[{}]]` must be a list(kind = ..., values = ...)",
                    idx + 1
                )));
            }
        };
        let kind_sexp = item.get("kind").ok_or_else(|| {
            savvy::Error::new(format!("`fpc[[{}]]` requires a `kind` string", idx + 1))
        })?;
        let vals_sexp = item.get("values").ok_or_else(|| {
            savvy::Error::new(format!("`fpc[[{}]]` requires a `values` vector", idx + 1))
        })?;
        let kind = sexp_to_scalar_str(kind_sexp, "fpc$kind")?;
        let vals = sexp_to_f64_vec(vals_sexp, "fpc$values")?;
        let spec = match kind.to_ascii_lowercase().as_str() {
            "population_size" | "population-size" | "pop_size" | "population" | "n" => {
                FpcSpec::PopulationSize(vals)
            }
            "sampling_fraction" | "sampling-fraction" | "fraction" | "frac" | "f" => {
                FpcSpec::SamplingFraction(vals)
            }
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid fpc kind `{other}` (expected 'population_size' or 'sampling_fraction')"
                )));
            }
        };
        specs.push(spec);
    }
    Ok(specs)
}

fn extract_rake_margins(margins: &ListSexp) -> savvy::Result<Vec<RakeMargin>> {
    if margins.is_empty() {
        return Err(savvy::Error::new("`margins` must be a non-empty list"));
    }
    let mut out = Vec::with_capacity(margins.len());
    for (idx, (_, elem)) in margins.iter().enumerate() {
        let item = match elem.into_typed() {
            TypedSexp::List(l) => l,
            _ => {
                return Err(savvy::Error::new(format!(
                    "`margins[[{}]]` must be a list(strata = ..., pop_totals = ...)",
                    idx + 1
                )));
            }
        };
        let strata_sexp = item
            .get("strata")
            .or_else(|| item.get_by_index(0))
            .ok_or_else(|| {
                savvy::Error::new(format!(
                    "`margins[[{}]]` requires a `strata` vector",
                    idx + 1
                ))
            })?;
        let pop_sexp = item
            .get("pop_totals")
            .or_else(|| item.get_by_index(1))
            .ok_or_else(|| {
                savvy::Error::new(format!(
                    "`margins[[{}]]` requires a `pop_totals` vector",
                    idx + 1
                ))
            })?;
        let strata =
            extract_1based_usize_vec(strata_sexp, &format!("margins[[{}]]$strata", idx + 1))?;
        let pop_totals = sexp_to_f64_vec(pop_sexp, &format!("margins[[{}]]$pop_totals", idx + 1))?;
        out.push(RakeMargin::new(strata, pop_totals));
    }
    Ok(out)
}

#[allow(
    clippy::too_many_arguments,
    reason = "shared SurveyGlmConfig builder parsing full GLM family, link, offset, and IRLS options"
)]
fn build_survey_glm_config(
    family: &str,
    link: Option<&str>,
    link_power: Option<f64>,
    nb_alpha: f64,
    tweedie_power: f64,
    offset: Option<Vec<f64>>,
    max_iter: i32,
    tol: f64,
    alpha: f64,
    col_names: Option<Vec<String>>,
) -> savvy::Result<SurveyGlmConfig> {
    let nb_a = validate_scalar_f64(nb_alpha, "nb_alpha")?;
    let tw_p = validate_scalar_f64(tweedie_power, "tweedie_power")?;
    let lp_opt = match link_power {
        Some(v) => Some(validate_scalar_f64(v, "link_power")?),
        None => None,
    };
    let max_it = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let fam = parse_glm_family_ext(family, nb_a, tw_p)?;
    let lnk = resolve_glm_link(link, lp_opt)?;
    let mut cfg = SurveyGlmConfig::new(fam)
        .with_irls(IrlsConfig {
            max_iter: max_it,
            tol: tol_v,
            ..IrlsConfig::default()
        })
        .with_alpha(alpha_v);
    if let Some(l) = lnk {
        cfg = cfg.with_link(l);
    }
    if let Some(off) = offset {
        cfg = cfg.with_offset(off);
    }
    if let Some(names) = col_names {
        cfg = cfg.with_col_names(names);
    }
    Ok(cfg)
}

// ============================================================================
// Result conversion helpers
// ============================================================================

fn survey_design_to_r(design: &SurveyDesign) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(12, true)?;
    out.set_name_and_value(
        0,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(design.n_obs()))?,
    )?;
    out.set_name_and_value(
        1,
        "n_active",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(design.n_active()))?,
    )?;
    out.set_name_and_value(
        2,
        "n_stages",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(design.n_stages()))?,
    )?;
    out.set_name_and_value(
        3,
        "n_strata",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(design.n_strata()))?,
    )?;
    out.set_name_and_value(
        4,
        "n_psu",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(design.n_psu()))?,
    )?;
    out.set_name_and_value(
        5,
        "weights",
        OwnedRealSexp::try_from_slice(design.weights())?,
    )?;
    out.set_name_and_value(
        6,
        "domain_mask",
        OwnedLogicalSexp::try_from_slice(design.domain_mask())?,
    )?;
    out.set_name_and_value(
        7,
        "lonely_psu",
        OwnedStringSexp::try_from_scalar(lonely_psu_str(design.lonely_psu()))?,
    )?;
    out.set_name_and_value(
        8,
        "is_nested",
        OwnedLogicalSexp::try_from_scalar(design.is_nested())?,
    )?;
    out.set_name_and_value(
        9,
        "is_calibrated",
        OwnedLogicalSexp::try_from_scalar(design.is_calibrated())?,
    )?;
    out.set_name_and_value(
        10,
        "degf",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(design.degf()))?,
    )?;
    out.set_name_and_value(
        11,
        "kish_n_eff",
        OwnedRealSexp::try_from_scalar(design.kish_n_eff())?,
    )?;
    Ok(out.into())
}

fn survey_linearized_to_r(res: &SurveyLinearizedInference) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "names", OwnedStringSexp::try_from_slice(&res.names)?)?;
    out.set_name_and_value(1, "estimates", named_real_vec(&res.estimates, &res.names)?)?;
    out.set_name_and_value(
        2,
        "vcov",
        mat_to_r_matrix(res.vcov.as_ref(), Some(&res.names), Some(&res.names))?,
    )?;
    out.set_name_and_value(
        3,
        "std_errors",
        named_real_vec(&res.std_errors, &res.names)?,
    )?;
    out.set_name_and_value(4, "t_values", named_real_vec(&res.t_values, &res.names)?)?;
    out.set_name_and_value(5, "p_values", named_real_vec(&res.p_values, &res.names)?)?;
    out.set_name_and_value(
        6,
        "conf_int",
        conf_ints_to_r_matrix(&res.conf_int, Some(&res.names))?,
    )?;
    out.set_name_and_value(
        7,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df))?,
    )?;
    out.set_name_and_value(8, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        9,
        "scores",
        mat_to_r_matrix(res.scores.as_ref(), None, Some(&res.names))?,
    )?;
    Ok(out.into())
}

fn replicate_design_to_r(rep: &ReplicateDesign) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(rep.n_obs()))?,
    )?;
    out.set_name_and_value(
        1,
        "n_replicates",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(rep.n_replicates()))?,
    )?;
    out.set_name_and_value(2, "weights", OwnedRealSexp::try_from_slice(rep.weights())?)?;
    out.set_name_and_value(
        3,
        "rep_weights",
        mat_to_r_matrix(rep.rep_weights(), None, None)?,
    )?;
    out.set_name_and_value(
        4,
        "domain_mask",
        OwnedLogicalSexp::try_from_slice(rep.domain_mask())?,
    )?;
    out.set_name_and_value(5, "scale", OwnedRealSexp::try_from_scalar(rep.scale())?)?;
    out.set_name_and_value(6, "rscales", OwnedRealSexp::try_from_slice(rep.rscales())?)?;
    out.set_name_and_value(7, "mse", OwnedLogicalSexp::try_from_scalar(rep.mse())?)?;
    match rep.df() {
        Some(df) => out.set_name_and_value(
            8,
            "df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(df))?,
        )?,
        None => out.set_name_and_value(8, "df", NullSexp)?,
    }
    out.set_name_and_value(
        9,
        "method",
        OwnedStringSexp::try_from_scalar(replicate_method_str(rep.method()))?,
    )?;
    Ok(out.into())
}

fn replicate_estimate_to_r(res: &ReplicateEstimate) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(0, "names", OwnedStringSexp::try_from_slice(&res.names)?)?;
    out.set_name_and_value(1, "estimates", named_real_vec(&res.estimates, &res.names)?)?;
    out.set_name_and_value(
        2,
        "replicates",
        mat_to_r_matrix(res.replicates.as_ref(), None, Some(&res.names))?,
    )?;
    out.set_name_and_value(
        3,
        "vcov",
        mat_to_r_matrix(res.vcov.as_ref(), Some(&res.names), Some(&res.names))?,
    )?;
    out.set_name_and_value(
        4,
        "std_errors",
        named_real_vec(&res.std_errors, &res.names)?,
    )?;
    out.set_name_and_value(5, "t_values", named_real_vec(&res.t_values, &res.names)?)?;
    out.set_name_and_value(6, "p_values", named_real_vec(&res.p_values, &res.names)?)?;
    out.set_name_and_value(
        7,
        "conf_int",
        conf_ints_to_r_matrix(&res.conf_int, Some(&res.names))?,
    )?;
    match res.df {
        Some(df) => out.set_name_and_value(
            8,
            "df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(df))?,
        )?,
        None => out.set_name_and_value(8, "df", NullSexp)?,
    }
    out.set_name_and_value(9, "mse", OwnedLogicalSexp::try_from_scalar(res.mse)?)?;
    out.set_name_and_value(10, "scale", OwnedRealSexp::try_from_scalar(res.scale)?)?;
    out.set_name_and_value(11, "rscales", OwnedRealSexp::try_from_slice(&res.rscales)?)?;
    out.set_name_and_value(12, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    Ok(out.into())
}

fn survey_estimate_to_r(res: &SurveyEstimateResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(14, true)?;
    out.set_name_and_value(
        0,
        "estimator",
        OwnedStringSexp::try_from_scalar(&res.estimator)?,
    )?;
    out.set_name_and_value(1, "names", OwnedStringSexp::try_from_slice(&res.names)?)?;
    out.set_name_and_value(2, "estimates", named_real_vec(&res.estimates, &res.names)?)?;
    out.set_name_and_value(
        3,
        "vcov",
        mat_to_r_matrix(res.vcov.as_ref(), Some(&res.names), Some(&res.names))?,
    )?;
    out.set_name_and_value(
        4,
        "std_errors",
        named_real_vec(&res.std_errors, &res.names)?,
    )?;
    out.set_name_and_value(5, "t_values", named_real_vec(&res.t_values, &res.names)?)?;
    out.set_name_and_value(6, "p_values", named_real_vec(&res.p_values, &res.names)?)?;
    out.set_name_and_value(
        7,
        "conf_int",
        conf_ints_to_r_matrix(&res.conf_int, Some(&res.names))?,
    )?;
    out.set_name_and_value(8, "deff", named_real_vec(&res.deff, &res.names)?)?;
    out.set_name_and_value(
        9,
        "kish_n_eff",
        OwnedRealSexp::try_from_scalar(res.kish_n_eff)?,
    )?;
    out.set_name_and_value(
        10,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df))?,
    )?;
    out.set_name_and_value(
        11,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(12, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        13,
        "scores",
        mat_to_r_matrix(res.scores.as_ref(), None, Some(&res.names))?,
    )?;
    Ok(out.into())
}

fn survey_quantile_to_r(res: &SurveyQuantileResult) -> savvy::Result<Sexp> {
    let prob_labels: Vec<String> = res
        .probs
        .iter()
        .map(|p| format!("{:.1}%", 100.0 * p))
        .collect();
    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "probs", OwnedRealSexp::try_from_slice(&res.probs)?)?;
    out.set_name_and_value(
        1,
        "quantiles",
        named_real_vec(&res.quantiles, &prob_labels)?,
    )?;
    out.set_name_and_value(
        2,
        "std_errors",
        named_real_vec(&res.std_errors, &prob_labels)?,
    )?;
    out.set_name_and_value(
        3,
        "conf_int",
        conf_ints_to_r_matrix(&res.conf_int, Some(&prob_labels))?,
    )?;
    out.set_name_and_value(
        4,
        "rule",
        OwnedStringSexp::try_from_scalar(quantile_rule_str(res.rule))?,
    )?;
    out.set_name_and_value(
        5,
        "ci_method",
        OwnedStringSexp::try_from_scalar(quantile_ci_method_str(res.ci_method))?,
    )?;
    out.set_name_and_value(
        6,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df))?,
    )?;
    out.set_name_and_value(
        7,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(8, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    Ok(out.into())
}

fn rao_scott_to_r(res: &RaoScottTestResult) -> savvy::Result<Sexp> {
    let idx_1based: Vec<i32> = res
        .term_indices
        .iter()
        .map(|&i| usize_to_i32(i + 1))
        .collect();
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar(rao_scott_method_str(res.method))?,
    )?;
    out.set_name_and_value(
        1,
        "term_indices",
        OwnedIntegerSexp::try_from_slice(&idx_1based)?,
    )?;
    out.set_name_and_value(
        2,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(4, "df_num", OwnedRealSexp::try_from_scalar(res.df_num)?)?;
    out.set_name_and_value(5, "df_denom", OwnedRealSexp::try_from_scalar(res.df_denom)?)?;
    out.set_name_and_value(
        6,
        "eigenvalues",
        OwnedRealSexp::try_from_slice(&res.eigenvalues)?,
    )?;
    out.set_name_and_value(
        7,
        "used_saddlepoint",
        OwnedLogicalSexp::try_from_scalar(res.used_saddlepoint)?,
    )?;
    Ok(out.into())
}

fn survey_glm_to_r(fit: &SurveyGlmFit) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(22, true)?;
    out.set_name_and_value(
        0,
        "family",
        OwnedStringSexp::try_from_scalar(format!("{:?}", fit.family))?,
    )?;
    out.set_name_and_value(
        1,
        "link",
        OwnedStringSexp::try_from_scalar(format!("{:?}", fit.link))?,
    )?;
    out.set_name_and_value(
        2,
        "coefficients",
        named_real_vec(&fit.coefficients, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        3,
        "vcov",
        mat_to_r_matrix(
            fit.vcov.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(
        4,
        "bread_inv",
        mat_to_r_matrix(
            fit.bread_inv.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(
        5,
        "std_errors",
        named_real_vec(&fit.std_errors, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        6,
        "t_values",
        named_real_vec(&fit.t_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        7,
        "p_values",
        named_real_vec(&fit.p_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        8,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(&fit.col_names))?,
    )?;
    out.set_name_and_value(9, "mu", OwnedRealSexp::try_from_slice(&fit.mu)?)?;
    out.set_name_and_value(10, "eta", OwnedRealSexp::try_from_slice(&fit.eta)?)?;
    out.set_name_and_value(
        11,
        "deviance",
        OwnedRealSexp::try_from_scalar(fit.deviance)?,
    )?;
    out.set_name_and_value(
        12,
        "null_deviance",
        OwnedRealSexp::try_from_scalar(fit.null_deviance)?,
    )?;
    out.set_name_and_value(
        13,
        "dispersion",
        OwnedRealSexp::try_from_scalar(fit.dispersion)?,
    )?;
    out.set_name_and_value(
        14,
        "converged",
        OwnedLogicalSexp::try_from_scalar(fit.converged)?,
    )?;
    out.set_name_and_value(
        15,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(
        16,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.rank))?,
    )?;
    out.set_name_and_value(
        17,
        "df_resid",
        OwnedRealSexp::try_from_scalar(fit.df_resid)?,
    )?;
    out.set_name_and_value(
        18,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(19, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(
        20,
        "col_names",
        OwnedStringSexp::try_from_slice(&fit.col_names)?,
    )?;
    out.set_name_and_value(
        21,
        "scores",
        mat_to_r_matrix(fit.scores.as_ref(), None, Some(&fit.col_names))?,
    )?;
    Ok(out.into())
}

fn survey_km_to_r(res: &SurveyKmResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "times", OwnedRealSexp::try_from_slice(&res.times)?)?;
    out.set_name_and_value(1, "survival", OwnedRealSexp::try_from_slice(&res.survival)?)?;
    out.set_name_and_value(
        2,
        "survival_km",
        OwnedRealSexp::try_from_slice(&res.survival_km)?,
    )?;
    out.set_name_and_value(
        3,
        "survival_aalen",
        OwnedRealSexp::try_from_slice(&res.survival_aalen)?,
    )?;
    out.set_name_and_value(
        4,
        "cum_hazard",
        OwnedRealSexp::try_from_slice(&res.cum_hazard)?,
    )?;
    match &res.std_errors {
        Some(v) => out.set_name_and_value(5, "std_errors", OwnedRealSexp::try_from_slice(v)?)?,
        None => out.set_name_and_value(5, "std_errors", NullSexp)?,
    }
    match &res.var_log {
        Some(v) => out.set_name_and_value(6, "var_log", OwnedRealSexp::try_from_slice(v)?)?,
        None => out.set_name_and_value(6, "var_log", NullSexp)?,
    }
    match &res.conf_int {
        Some(cis) => out.set_name_and_value(7, "conf_int", conf_ints_to_r_matrix(cis, None)?)?,
        None => out.set_name_and_value(7, "conf_int", NullSexp)?,
    }
    out.set_name_and_value(
        8,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        9,
        "n_events",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_events))?,
    )?;
    out.set_name_and_value(10, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    Ok(out.into())
}

fn survey_coxph_to_r(fit: &SurveyCoxPhFit) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.coefficients, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        1,
        "hazard_ratios",
        named_real_vec(&fit.hazard_ratios, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        2,
        "vcov",
        mat_to_r_matrix(
            fit.vcov.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(
        3,
        "naive_vcov",
        mat_to_r_matrix(
            fit.naive_vcov.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(
        4,
        "std_errors",
        named_real_vec(&fit.std_errors, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        5,
        "z_values",
        named_real_vec(&fit.z_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        6,
        "p_values",
        named_real_vec(&fit.p_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        7,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(&fit.col_names))?,
    )?;
    out.set_name_and_value(
        8,
        "log_partial_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_partial_likelihood)?,
    )?;
    out.set_name_and_value(
        9,
        "null_log_partial_likelihood",
        OwnedRealSexp::try_from_scalar(fit.null_log_partial_likelihood)?,
    )?;
    out.set_name_and_value(
        10,
        "converged",
        OwnedLogicalSexp::try_from_scalar(fit.converged)?,
    )?;
    out.set_name_and_value(
        11,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(
        12,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        13,
        "n_events",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_events))?,
    )?;
    out.set_name_and_value(
        14,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.df))?,
    )?;
    out.set_name_and_value(15, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(
        16,
        "tie_method",
        OwnedStringSexp::try_from_scalar(cox_tie_method_str(fit.tie_method))?,
    )?;
    out.set_name_and_value(
        17,
        "col_names",
        OwnedStringSexp::try_from_slice(&fit.col_names)?,
    )?;
    out.set_name_and_value(
        18,
        "x_center",
        named_real_vec(&fit.x_center, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        19,
        "scores",
        mat_to_r_matrix(fit.scores.as_ref(), None, Some(&fit.col_names))?,
    )?;
    Ok(out.into())
}

fn fay_herriot_to_r(res: &FayHerriotResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(24, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar(sae_method_str(res.method))?,
    )?;
    out.set_name_and_value(1, "eblup", OwnedRealSexp::try_from_slice(&res.eblup)?)?;
    out.set_name_and_value(2, "mse", OwnedRealSexp::try_from_slice(&res.mse)?)?;
    out.set_name_and_value(3, "rmse", OwnedRealSexp::try_from_slice(&res.rmse)?)?;
    out.set_name_and_value(4, "g1", OwnedRealSexp::try_from_slice(&res.g1)?)?;
    out.set_name_and_value(5, "g2", OwnedRealSexp::try_from_slice(&res.g2)?)?;
    out.set_name_and_value(6, "g3", OwnedRealSexp::try_from_slice(&res.g3)?)?;
    out.set_name_and_value(
        7,
        "bias_term",
        OwnedRealSexp::try_from_slice(&res.bias_term)?,
    )?;
    out.set_name_and_value(
        8,
        "shrinkage",
        OwnedRealSexp::try_from_slice(&res.shrinkage)?,
    )?;
    out.set_name_and_value(9, "sigma2_u", OwnedRealSexp::try_from_scalar(res.sigma2_u)?)?;
    out.set_name_and_value(10, "beta", named_real_vec(&res.beta, &res.col_names)?)?;
    out.set_name_and_value(
        11,
        "beta_vcov",
        mat_to_r_matrix(
            res.beta_vcov.as_ref(),
            Some(&res.col_names),
            Some(&res.col_names),
        )?,
    )?;
    out.set_name_and_value(
        12,
        "beta_std_errors",
        named_real_vec(&res.beta_std_errors, &res.col_names)?,
    )?;
    out.set_name_and_value(
        13,
        "beta_z_values",
        named_real_vec(&res.beta_z_values, &res.col_names)?,
    )?;
    out.set_name_and_value(
        14,
        "beta_p_values",
        named_real_vec(&res.beta_p_values, &res.col_names)?,
    )?;
    out.set_name_and_value(
        15,
        "beta_conf_int",
        conf_ints_to_r_matrix(&res.beta_conf_int, Some(&res.col_names))?,
    )?;
    out.set_name_and_value(
        16,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(res.log_likelihood)?,
    )?;
    out.set_name_and_value(
        17,
        "reml_log_likelihood",
        OwnedRealSexp::try_from_scalar(res.reml_log_likelihood)?,
    )?;
    out.set_name_and_value(18, "aic", OwnedRealSexp::try_from_scalar(res.aic)?)?;
    out.set_name_and_value(19, "bic", OwnedRealSexp::try_from_scalar(res.bic)?)?;
    out.set_name_and_value(
        20,
        "converged",
        OwnedLogicalSexp::try_from_scalar(res.converged)?,
    )?;
    out.set_name_and_value(
        21,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(
        22,
        "n_areas",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_areas))?,
    )?;
    out.set_name_and_value(
        23,
        "col_names",
        OwnedStringSexp::try_from_slice(&res.col_names)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// Savvy ExternalPtr Handles
// ============================================================================

#[savvy]
struct SurveyDesignHandle {
    inner: SurveyDesign,
}

#[savvy]
struct SurveyLinearizedHandle {
    inner: SurveyLinearizedInference,
}

#[savvy]
struct ReplicateDesignHandle {
    inner: ReplicateDesign,
}

#[savvy]
struct SurveyEstimateHandle {
    inner: SurveyEstimateResult,
}

#[savvy]
struct SurveyGlmHandle {
    inner: SurveyGlmFit,
}

#[savvy]
struct SurveyCoxPhHandle {
    inner: SurveyCoxPhFit,
}

#[savvy]
impl SurveyDesignHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors R survey::svydesign and SurveyDesignBuilder options"
    )]
    fn new(
        n_obs: i32,
        nest: bool,
        lonely_psu: &str,
        ids: Option<ListSexp>,
        strata: Option<Sexp>,
        stage_strata: Option<ListSexp>,
        weights: Option<RealSexp>,
        probs: Option<RealSexp>,
        fpc: Option<ListSexp>,
    ) -> savvy::Result<Self> {
        let n = validate_positive_usize(n_obs, "n_obs")?;
        let mut builder = SurveyDesignBuilder::new(n)
            .with_nest(nest)
            .with_lonely_psu(parse_lonely_psu(lonely_psu)?);

        if let Some(ids_list) = ids {
            let mut stages = Vec::with_capacity(ids_list.len());
            for (idx, (_, elem)) in ids_list.iter().enumerate() {
                stages.push(extract_group_ids(elem, &format!("ids[[{}]]", idx + 1))?);
            }
            if !stages.is_empty() {
                builder = builder.with_ids(stages);
            }
        }

        let has_strata = strata.as_ref().is_some_and(|s| !s.is_null());
        if has_strata && stage_strata.is_some() {
            return Err(savvy::Error::new(
                "specify either `strata` or `stage_strata`, not both",
            ));
        }
        if let Some(st_sexp) = strata {
            if !st_sexp.is_null() {
                let st = extract_group_ids(st_sexp, "strata")?;
                builder = builder.with_strata(st);
            }
        }
        if let Some(ss_list) = stage_strata {
            let mut ss = Vec::with_capacity(ss_list.len());
            for (idx, (_, elem)) in ss_list.iter().enumerate() {
                if elem.is_null() {
                    ss.push(None);
                } else {
                    ss.push(Some(extract_group_ids(
                        elem,
                        &format!("stage_strata[[{}]]", idx + 1),
                    )?));
                }
            }
            builder = builder.with_stage_strata(ss);
        }

        if let Some(w_vec) = opt_real_vec(weights, "weights")? {
            builder = builder.with_weights(w_vec);
        }
        if let Some(p_vec) = opt_real_vec(probs, "probs")? {
            builder = builder.with_probs(p_vec);
        }
        if let Some(fpc_list) = fpc {
            let mut specs = extract_fpc_specs(&fpc_list)?;
            if specs.len() == 1 {
                if let Some(single) = specs.pop() {
                    builder = builder.with_stage1_fpc(single);
                }
            } else {
                builder = builder.with_fpc(specs);
            }
        }

        let design = builder.build().map_err(so_err)?;
        Ok(Self { inner: design })
    }

    fn srs(n_obs: i32, weights: Option<RealSexp>) -> savvy::Result<Self> {
        let n = validate_positive_usize(n_obs, "n_obs")?;
        let w = opt_real_vec(weights, "weights")?;
        let design = SurveyDesign::srs(n, w).map_err(so_err)?;
        Ok(Self { inner: design })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        survey_design_to_r(&self.inner)
    }

    fn subset_domain(&self, mask: LogicalSexp) -> savvy::Result<Self> {
        let m = process_logical_slice("mask", mask.as_slice_raw(), so_core::MissingPolicy::Raise)?;
        let out = self.inner.subset_domain(&m).map_err(so_err)?;
        Ok(Self { inner: out })
    }

    fn with_lonely_psu(&self, policy: &str) -> savvy::Result<Self> {
        let p = parse_lonely_psu(policy)?;
        Ok(Self {
            inner: self.inner.with_lonely_psu(p),
        })
    }

    fn taylor_vcov(&self, scores: RealSexp) -> savvy::Result<Sexp> {
        let scores_ref = real_matrix_as_mat_ref(&scores, "scores")?;
        let vcov = self.inner.taylor_vcov(scores_ref).map_err(so_err)?;
        mat_to_r_matrix(vcov.as_ref(), None, None)
    }

    fn infer_linearized(
        &self,
        estimates: RealSexp,
        scores: RealSexp,
        alpha: f64,
        names: Option<StringSexp>,
    ) -> savvy::Result<SurveyLinearizedHandle> {
        let est = validate_finite_real_slice("estimates", estimates.as_slice())?;
        let scores_ref = real_matrix_as_mat_ref(&scores, "scores")?;
        let alpha_v = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .infer_linearized(est, scores_ref, opt_string_vec(names), alpha_v)
            .map_err(so_err)?;
        Ok(SurveyLinearizedHandle { inner: res })
    }

    fn to_replicate(
        &self,
        method: &str,
        rho: f64,
        n_replicates: i32,
        seed: i32,
    ) -> savvy::Result<ReplicateDesignHandle> {
        let parsed = parse_replicate_method(method, rho, n_replicates, seed)?;
        let rep = ReplicateDesign::from_design(&self.inner, parsed).map_err(so_err)?;
        Ok(ReplicateDesignHandle { inner: rep })
    }
}

#[savvy]
impl SurveyLinearizedHandle {
    fn to_r(&self) -> savvy::Result<Sexp> {
        survey_linearized_to_r(&self.inner)
    }

    fn linear_contrast(
        &self,
        design: &SurveyDesignHandle,
        contrast: RealSexp,
        alpha: f64,
        label: Option<&str>,
    ) -> savvy::Result<Self> {
        let c = validate_finite_real_slice("contrast", contrast.as_slice())?;
        let alpha_v = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .linear_contrast(&design.inner, c, label.map(str::to_owned), alpha_v)
            .map_err(so_err)?;
        Ok(Self { inner: res })
    }

    fn to_estimate(
        &self,
        sample: &InferSampleHandle,
        index: i32,
    ) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(index, "index")?;
        let est = self.inner.to_estimate(&sample.root, idx).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }
}

#[savvy]
impl ReplicateDesignHandle {
    fn from_design(
        design: &SurveyDesignHandle,
        method: &str,
        rho: f64,
        n_replicates: i32,
        seed: i32,
    ) -> savvy::Result<Self> {
        let parsed = parse_replicate_method(method, rho, n_replicates, seed)?;
        let rep = ReplicateDesign::from_design(&design.inner, parsed).map_err(so_err)?;
        Ok(Self { inner: rep })
    }

    fn from_weights(
        weights: RealSexp,
        rep_weights: RealSexp,
        scale: f64,
        mse: bool,
        rscales: Option<RealSexp>,
        df: Option<i32>,
    ) -> savvy::Result<Self> {
        let w = validate_finite_real_slice("weights", weights.as_slice())?.to_vec();
        let rw = real_matrix_as_mat_ref(&rep_weights, "rep_weights")?.to_owned_mat();
        let scale_v = validate_scalar_f64(scale, "scale")?;
        let r_count = rw.ncols();
        let rs = match opt_real_vec(rscales, "rscales")? {
            Some(v) => v,
            None => vec![1.0_f64; r_count],
        };
        let df_opt = match df {
            Some(v) => Some(validate_nonneg_usize(v, "df")?),
            None => None,
        };
        let rep = ReplicateDesign::from_weights(w, rw, scale_v, rs, mse, df_opt).map_err(so_err)?;
        Ok(Self { inner: rep })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        replicate_design_to_r(&self.inner)
    }

    fn with_mse(&self, mse: bool) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.clone().with_mse(mse),
        })
    }

    fn with_df(&self, df: Option<i32>) -> savvy::Result<Self> {
        let df_opt = match df {
            Some(v) => Some(validate_nonneg_usize(v, "df")?),
            None => None,
        };
        Ok(Self {
            inner: self.inner.clone().with_df(df_opt),
        })
    }

    fn subset_domain(&self, mask: LogicalSexp) -> savvy::Result<Self> {
        let m = process_logical_slice("mask", mask.as_slice_raw(), so_core::MissingPolicy::Raise)?;
        let out = self.inner.subset_domain(&m).map_err(so_err)?;
        Ok(Self { inner: out })
    }

    fn svy_mean(&self, y: RealSexp, alpha: f64, names: Option<StringSexp>) -> savvy::Result<Sexp> {
        let y_ref = real_matrix_as_mat_ref(&y, "y")?;
        let alpha_v = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .svy_mean(y_ref, opt_string_vec(names), alpha_v)
            .map_err(so_err)?;
        replicate_estimate_to_r(&res)
    }

    fn svy_total(&self, y: RealSexp, alpha: f64, names: Option<StringSexp>) -> savvy::Result<Sexp> {
        let y_ref = real_matrix_as_mat_ref(&y, "y")?;
        let alpha_v = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .svy_total(y_ref, opt_string_vec(names), alpha_v)
            .map_err(so_err)?;
        replicate_estimate_to_r(&res)
    }

    fn svy_ratio(
        &self,
        numerator: RealSexp,
        denominator: RealSexp,
        alpha: f64,
        names: Option<StringSexp>,
    ) -> savvy::Result<Sexp> {
        let num_ref = real_matrix_as_mat_ref(&numerator, "numerator")?;
        let den_ref = real_matrix_as_mat_ref(&denominator, "denominator")?;
        let alpha_v = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .svy_ratio(num_ref, den_ref, opt_string_vec(names), alpha_v)
            .map_err(so_err)?;
        replicate_estimate_to_r(&res)
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors svy_glm GLM family, link, offset, and convergence parameters"
    )]
    fn svy_glm(
        &self,
        x: RealSexp,
        y: RealSexp,
        family: &str,
        nb_alpha: f64,
        tweedie_power: f64,
        max_iter: i32,
        tol: f64,
        alpha: f64,
        link: Option<&str>,
        link_power: Option<f64>,
        offset: Option<RealSexp>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let off_vec = opt_real_vec(offset, "offset")?;
        let cfg = build_survey_glm_config(
            family,
            link,
            link_power,
            nb_alpha,
            tweedie_power,
            off_vec,
            max_iter,
            tol,
            alpha,
            opt_string_vec(col_names),
        )?;
        let res = self.inner.svy_glm(x_ref, y_slice, &cfg).map_err(so_err)?;
        replicate_estimate_to_r(&res)
    }
}

#[savvy]
impl SurveyEstimateHandle {
    fn to_r(&self) -> savvy::Result<Sexp> {
        survey_estimate_to_r(&self.inner)
    }

    fn to_estimate(
        &self,
        sample: &InferSampleHandle,
        index: i32,
    ) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(index, "index")?;
        let est = self.inner.to_estimate(&sample.root, idx).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }
}

#[savvy]
impl SurveyGlmHandle {
    fn to_r(&self) -> savvy::Result<Sexp> {
        survey_glm_to_r(&self.inner)
    }

    fn predict_linear(&self, x_new: RealSexp, offset: Option<RealSexp>) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let off_vec = opt_real_vec(offset, "offset")?;
        let out = self
            .inner
            .predict_linear(x_ref, off_vec.as_deref())
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn predict_mean(&self, x_new: RealSexp, offset: Option<RealSexp>) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let off_vec = opt_real_vec(offset, "offset")?;
        let out = self
            .inner
            .predict_mean(x_ref, off_vec.as_deref())
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn rao_scott_test(
        &self,
        design: &SurveyDesignHandle,
        x: RealSexp,
        y: RealSexp,
        term_indices: Sexp,
        method: &str,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let terms = extract_1based_usize_vec(term_indices, "term_indices")?;
        let m = parse_rao_scott_method(method)?;
        let res = self
            .inner
            .rao_scott_test(&design.inner, x_ref, y_slice, &terms, m)
            .map_err(so_err)?;
        rao_scott_to_r(&res)
    }

    fn to_estimate(
        &self,
        sample: &InferSampleHandle,
        index: i32,
    ) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(index, "index")?;
        let est = self.inner.to_estimate(&sample.root, idx).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }
}

#[savvy]
impl SurveyCoxPhHandle {
    fn to_r(&self) -> savvy::Result<Sexp> {
        survey_coxph_to_r(&self.inner)
    }

    fn predict_linear(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let out = self.inner.predict_linear(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn predict_risk(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let out = self.inner.predict_risk(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn to_estimate(
        &self,
        sample: &InferSampleHandle,
        index: i32,
    ) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(index, "index")?;
        let est = self.inner.to_estimate(&sample.root, idx).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }
}

// ============================================================================
// Top-level survey functions (15)
// ============================================================================

#[savvy]
fn rs_survey_post_stratify(
    design: &SurveyDesignHandle,
    strata_post: Sexp,
    pop_totals: RealSexp,
) -> savvy::Result<SurveyDesignHandle> {
    let sp = extract_1based_usize_vec(strata_post, "strata_post")?;
    let pt = validate_finite_real_slice("pop_totals", pop_totals.as_slice())?;
    let out = post_stratify(&design.inner, &sp, pt).map_err(so_err)?;
    Ok(SurveyDesignHandle { inner: out })
}

#[savvy]
fn rs_survey_rake(
    design: &SurveyDesignHandle,
    margins: ListSexp,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<SurveyDesignHandle> {
    let parsed = extract_rake_margins(&margins)?;
    let max_it = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let out = rake(&design.inner, &parsed, max_it, tol_v).map_err(so_err)?;
    Ok(SurveyDesignHandle { inner: out })
}

#[allow(
    clippy::too_many_arguments,
    reason = "mirrors Deville-Sarndal GREG calibration with explicit bounds and tolerances"
)]
#[savvy]
fn rs_survey_calibrate_greg(
    design: &SurveyDesignHandle,
    x_aux: RealSexp,
    pop_totals: RealSexp,
    cal_fun: &str,
    max_iter: i32,
    tol: f64,
    lower: Option<f64>,
    upper: Option<f64>,
) -> savvy::Result<SurveyDesignHandle> {
    let x_ref = real_matrix_as_mat_ref(&x_aux, "x_aux")?;
    let pt = validate_finite_real_slice("pop_totals", pop_totals.as_slice())?;
    let fun = parse_calibration_fun(cal_fun, lower, upper)?;
    let max_it = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let out = calibrate_greg(&design.inner, x_ref, pt, fun, max_it, tol_v).map_err(so_err)?;
    Ok(SurveyDesignHandle { inner: out })
}

#[savvy]
fn rs_survey_post_stratify_replicates(
    rep_design: &ReplicateDesignHandle,
    strata_post: Sexp,
    pop_totals: RealSexp,
) -> savvy::Result<ReplicateDesignHandle> {
    let sp = extract_1based_usize_vec(strata_post, "strata_post")?;
    let pt = validate_finite_real_slice("pop_totals", pop_totals.as_slice())?;
    let out = post_stratify_replicates(&rep_design.inner, &sp, pt).map_err(so_err)?;
    Ok(ReplicateDesignHandle { inner: out })
}

#[savvy]
fn rs_survey_rake_replicates(
    rep_design: &ReplicateDesignHandle,
    margins: ListSexp,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<ReplicateDesignHandle> {
    let parsed = extract_rake_margins(&margins)?;
    let max_it = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let out = rake_replicates(&rep_design.inner, &parsed, max_it, tol_v).map_err(so_err)?;
    Ok(ReplicateDesignHandle { inner: out })
}

#[allow(
    clippy::too_many_arguments,
    reason = "mirrors Deville-Sarndal replicate calibration with explicit bounds and tolerances"
)]
#[savvy]
fn rs_survey_calibrate_greg_replicates(
    rep_design: &ReplicateDesignHandle,
    x_aux: RealSexp,
    pop_totals: RealSexp,
    cal_fun: &str,
    max_iter: i32,
    tol: f64,
    lower: Option<f64>,
    upper: Option<f64>,
) -> savvy::Result<ReplicateDesignHandle> {
    let x_ref = real_matrix_as_mat_ref(&x_aux, "x_aux")?;
    let pt = validate_finite_real_slice("pop_totals", pop_totals.as_slice())?;
    let fun = parse_calibration_fun(cal_fun, lower, upper)?;
    let max_it = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let out = calibrate_greg_replicates(&rep_design.inner, x_ref, pt, fun, max_it, tol_v)
        .map_err(so_err)?;
    Ok(ReplicateDesignHandle { inner: out })
}

#[savvy]
fn rs_survey_mean(
    design: &SurveyDesignHandle,
    y: RealSexp,
    deff_wor: bool,
    alpha: f64,
    names: Option<StringSexp>,
) -> savvy::Result<SurveyEstimateHandle> {
    let y_ref = real_matrix_as_mat_ref(&y, "y")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let inner = svy_mean(
        &design.inner,
        y_ref,
        opt_string_vec(names),
        deff_wor,
        alpha_v,
    )
    .map_err(so_err)?;
    Ok(SurveyEstimateHandle { inner })
}

#[savvy]
fn rs_survey_total(
    design: &SurveyDesignHandle,
    y: RealSexp,
    deff_wor: bool,
    alpha: f64,
    names: Option<StringSexp>,
) -> savvy::Result<SurveyEstimateHandle> {
    let y_ref = real_matrix_as_mat_ref(&y, "y")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let inner = svy_total(
        &design.inner,
        y_ref,
        opt_string_vec(names),
        deff_wor,
        alpha_v,
    )
    .map_err(so_err)?;
    Ok(SurveyEstimateHandle { inner })
}

#[savvy]
fn rs_survey_ratio(
    design: &SurveyDesignHandle,
    numerator: RealSexp,
    denominator: RealSexp,
    alpha: f64,
    names: Option<StringSexp>,
) -> savvy::Result<SurveyEstimateHandle> {
    let num_ref = real_matrix_as_mat_ref(&numerator, "numerator")?;
    let den_ref = real_matrix_as_mat_ref(&denominator, "denominator")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let inner = svy_ratio(
        &design.inner,
        num_ref,
        den_ref,
        opt_string_vec(names),
        alpha_v,
    )
    .map_err(so_err)?;
    Ok(SurveyEstimateHandle { inner })
}

#[savvy]
fn rs_survey_quantile(
    design: &SurveyDesignHandle,
    y: RealSexp,
    probs: RealSexp,
    rule: &str,
    ci_method: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let y_slice = validate_finite_real_slice("y", y.as_slice())?;
    let p_slice = validate_finite_real_slice("probs", probs.as_slice())?;
    let r = parse_quantile_rule(rule)?;
    let ci = parse_quantile_ci_method(ci_method)?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let res = svy_quantile(&design.inner, y_slice, p_slice, r, ci, alpha_v).map_err(so_err)?;
    survey_quantile_to_r(&res)
}

#[allow(
    clippy::too_many_arguments,
    reason = "mirrors R survey::svyglm family, link, offset, and convergence parameters"
)]
#[savvy]
fn rs_survey_glm(
    design: &SurveyDesignHandle,
    x: RealSexp,
    y: RealSexp,
    family: &str,
    nb_alpha: f64,
    tweedie_power: f64,
    max_iter: i32,
    tol: f64,
    alpha: f64,
    link: Option<&str>,
    link_power: Option<f64>,
    offset: Option<RealSexp>,
    col_names: Option<StringSexp>,
) -> savvy::Result<SurveyGlmHandle> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_slice = validate_finite_real_slice("y", y.as_slice())?;
    let off_vec = opt_real_vec(offset, "offset")?;
    let cfg = build_survey_glm_config(
        family,
        link,
        link_power,
        nb_alpha,
        tweedie_power,
        off_vec,
        max_iter,
        tol,
        alpha,
        opt_string_vec(col_names),
    )?;
    let inner = svy_glm(&design.inner, x_ref, y_slice, &cfg).map_err(so_err)?;
    Ok(SurveyGlmHandle { inner })
}

#[allow(
    clippy::too_many_arguments,
    reason = "mirrors R survey::svyglm formula workflow with family, link, offset, and missing controls"
)]
#[savvy]
fn rs_survey_glm_formula(
    design: &SurveyDesignHandle,
    formula: &str,
    data: ListSexp,
    family: &str,
    nb_alpha: f64,
    tweedie_power: f64,
    max_iter: i32,
    tol: f64,
    alpha: f64,
    missing: &str,
    link: Option<&str>,
    link_power: Option<f64>,
    offset: Option<RealSexp>,
) -> savvy::Result<SurveyGlmHandle> {
    let policy = parse_missing_policy(missing)?;
    let table = extract_r_table(&data, policy)?;
    let view = table.as_view()?;
    let off_vec = opt_real_vec(offset, "offset")?;
    let cfg = build_survey_glm_config(
        family,
        link,
        link_power,
        nb_alpha,
        tweedie_power,
        off_vec,
        max_iter,
        tol,
        alpha,
        None,
    )?;
    let inner = svy_glm_formula(&design.inner, formula, &view, &cfg, policy).map_err(so_err)?;
    Ok(SurveyGlmHandle { inner })
}

#[savvy]
fn rs_survey_km(
    design: &SurveyDesignHandle,
    time: RealSexp,
    event: Sexp,
    compute_se: bool,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let t_slice = validate_finite_real_slice("time", time.as_slice())?;
    let ev = validate_bool_event_sexp(event, "event")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let res = svy_km(&design.inner, t_slice, &ev, compute_se, alpha_v).map_err(so_err)?;
    survey_km_to_r(&res)
}

#[allow(
    clippy::too_many_arguments,
    reason = "mirrors R survey::svycoxph with tie handling, baseline strata, offset, and convergence controls"
)]
#[savvy]
fn rs_survey_coxph(
    design: &SurveyDesignHandle,
    x: RealSexp,
    time: RealSexp,
    event: Sexp,
    tie_method: &str,
    max_iter: i32,
    tol: f64,
    alpha: f64,
    strata: Option<Sexp>,
    offset: Option<RealSexp>,
    col_names: Option<StringSexp>,
) -> savvy::Result<SurveyCoxPhHandle> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let t_slice = validate_finite_real_slice("time", time.as_slice())?;
    let ev = validate_bool_event_sexp(event, "event")?;
    let max_it = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;

    let mut cfg = SurveyCoxConfig::default()
        .with_tie_method(parse_cox_tie_method(tie_method)?)
        .with_max_iter(max_it)
        .with_tol(tol_v)
        .with_alpha(alpha_v);
    if let Some(st_sexp) = strata {
        if !st_sexp.is_null() {
            cfg = cfg.with_strata(extract_group_ids(st_sexp, "strata")?);
        }
    }
    if let Some(off_vec) = opt_real_vec(offset, "offset")? {
        cfg = cfg.with_offset(off_vec);
    }
    if let Some(names) = opt_string_vec(col_names) {
        cfg = cfg.with_col_names(names);
    }

    let inner = svy_coxph(&design.inner, x_ref, t_slice, &ev, &cfg).map_err(so_err)?;
    Ok(SurveyCoxPhHandle { inner })
}

#[allow(
    clippy::too_many_arguments,
    reason = "mirrors R sae::mseFH area-level Fay-Herriot API with method and convergence controls"
)]
#[savvy]
fn rs_survey_sae_fay_herriot(
    y: RealSexp,
    x: RealSexp,
    sampling_var: RealSexp,
    method: &str,
    max_iter: i32,
    tol: f64,
    alpha: f64,
    col_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let y_slice = validate_finite_real_slice("y", y.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let d_slice = validate_finite_real_slice("sampling_var", sampling_var.as_slice())?;
    let m = parse_sae_method(method)?;
    let max_it = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let res = sae_fay_herriot(
        y_slice,
        x_ref,
        d_slice,
        m,
        max_it,
        tol_v,
        alpha_v,
        opt_string_vec(col_names),
    )
    .map_err(so_err)?;
    fay_herriot_to_r(&res)
}
