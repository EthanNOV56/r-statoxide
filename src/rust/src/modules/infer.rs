//! Native R bindings (`so$infer`) for `so-infer`, `so-stats` (`mean_estimate`,
//! `mean_generated`, `residual_mean_estimate`, `residual_mean_table`,
//! `bootstrap_mean_with_plan`, `bootstrap_subgroup_mean_with_plan`), `so-reg`
//! (`OlsModel`, `OlsStage`, `LogitModel`, `LogitStage`), and `so-bayes`
//! (`InferenceData::posterior_estimate`) via `savvy`.
//!
//! Zero statistical arithmetic lives here: Rust owns all root sample identity,
//! time axes, signed contribution buffers, scalar arithmetic, upstream pullbacks,
//! denominator tracking, HC0/CR0/HAC/Driscoll-Kraay reductions, paired resampling
//! plans, joint posterior chain diagnostics, and structured `EvidenceReport`
//! assembly. Table-backed producers re-verify selected unit IDs via
//! `Rows::verify_table_ids` before every operation; extracted stage,
//! generated-column, estimate, explanation, resampling-plan, bootstrap, and
//! posterior handles retain purely Rust-owned state independent of R lifetimes.

#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};

use savvy::{
    savvy, IntegerSexp, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_causal::{DmlConfig, DmlIrm, DmlPlr};
use so_core::{
    ColumnView, ConfInt, HacKernel, MissingPolicy, OwnedColumn, SoError, Table, TableView,
    TabularFit,
};
use so_formula::{ArithExpr, Factor, Formula};
use so_infer::{
    compare_inference, ess_basic_matrix, hac_mean_test, weighted_mean_estimate, BootstrapCiMethod,
    BootstrapEstimate, BootstrapJointEstimate, BootstrapStatus, CheckOutcome, Cr0RestrictionKind,
    DenominatorCheck, Estimate, EstimateVec, EvidenceParadigm, EvidenceReport, Explanation,
    GeneratedColumn, HacBandwidth, HacSpec, Inference, InferenceComparison, InferenceRequest,
    InferenceStatus, InferenceVcov, JointVcovReport, JointWaldResult, LeafInfo, PosteriorEstimate,
    PosteriorIntervalKind, PosteriorStatus, ResamplingPlan, ResamplingScheme, Rows, RubinConfig,
    RubinMultivarResult, RubinPool, RubinScalarResult, RubinWaldResult, Sample,
    SimultaneousCiResult, TimeBlockKind, TwoWayPsdPolicy,
};
use so_linalg::{mat_to_row_major, Col, Mat};
use so_panel::{FeOlsConfig, FeOlsModel, PreparedFeOls};
use so_reg::{DesignColumn, LogitModel, LogitStage, OlsModel, OlsStage};
use so_stats::{
    bootstrap_mean_with_plan, bootstrap_sd_with_plan, bootstrap_subgroup_mean_with_plan,
    bootstrap_subgroup_sd_with_plan, mean_estimate, mean_generated, residual_mean_estimate,
    residual_mean_table,
};
use so_survival::{CoxConfig, CoxPhModel, CoxTimeVarying};
use so_tsa::{bootstrap_acf_with_plan, bootstrap_sharpe_with_plan};

use crate::convert::{
    conf_ints_to_r_matrix, extract_opt_weights, mat_to_r_matrix, named_real_vec, opt_string_vec,
    parse_classifier_factory, parse_hac_kernel, parse_regressor_factory, parse_weights,
    scalar_bool, so_err, usize_to_i32,
};
use crate::modules::bayes::BayesIdataHandle;
use crate::modules::causal::{parse_irm_score, parse_plr_score};
use crate::modules::survival::parse_tie_method;
use crate::na_bridge::{
    classify_real, extract_group_ids, extract_real_vec_for_policy, is_r_na_int, is_r_na_logical,
    parse_missing_policy, process_logical_slice, real_matrix_as_mat_ref, validate_bool_event_sexp,
    validate_finite_real_slice, RealSentinel,
};

const MAX_EXACT_F64_INT: f64 = 9_007_199_254_740_992.0; // 2^53

// ============================================================================
// Strict R boundary extraction & verification helpers
// ============================================================================

fn extract_strict_nonneg_u64_sexp(sexp: Sexp, name: &str) -> savvy::Result<u64> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_sexp) => {
            if int_sexp
                .get_attrib("levels")?
                .and_then(|lv| StringSexp::try_from(lv).ok())
                .is_some()
            {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a non-negative scalar integer, not a factor"
                )));
            }
            reject_unsupported_s3_class(int_sexp.get_attrib("class")?, name, false)?;
            reject_multidim_vector(int_sexp.get_attrib("dim")?, name)?;
            let raw = int_sexp.as_slice();
            if raw.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a length-1 scalar integer, got length {}",
                    raw.len()
                )));
            }
            let v = raw.first().copied().unwrap_or(i32::MIN);
            if is_r_na_int(v) {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: missing value in `{name}`: found NA_integer_"
                )));
            }
            if v < 0 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a non-negative integer, got {v}"
                )));
            }
            u64::try_from(v).map_err(|_| {
                savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a non-negative integer, got {v}"
                ))
            })
        }
        TypedSexp::Real(real_sexp) => {
            reject_unsupported_s3_class(real_sexp.get_attrib("class")?, name, false)?;
            reject_multidim_vector(real_sexp.get_attrib("dim")?, name)?;
            let slice = validate_finite_real_slice(name, real_sexp.as_slice())?;
            if slice.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a length-1 scalar integer, got length {}",
                    slice.len()
                )));
            }
            let v = slice.first().copied().unwrap_or(f64::NAN);
            if v < 0.0 || v.fract() != 0.0 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a non-negative exact integer, got {v}"
                )));
            }
            if v > MAX_EXACT_F64_INT {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` value {v} exceeds lossless integer range 2^53"
                )));
            }
            Ok(v as u64)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "InvalidInput: `{name}` must be a non-negative scalar integer, got `{ty_name}`"
            )))
        }
    }
}

fn extract_strict_nonneg_usize_sexp(sexp: Sexp, name: &str) -> savvy::Result<usize> {
    let u = extract_strict_nonneg_u64_sexp(sexp, name)?;
    usize::try_from(u).map_err(|_| {
        savvy::Error::new(format!(
            "InvalidInput: `{name}` value {u} exceeds platform integer range"
        ))
    })
}

fn extract_strict_scalar_f64_sexp(sexp: Sexp, name: &str) -> savvy::Result<f64> {
    match sexp.into_typed() {
        TypedSexp::Real(real_sexp) => {
            reject_unsupported_s3_class(real_sexp.get_attrib("class")?, name, false)?;
            reject_multidim_vector(real_sexp.get_attrib("dim")?, name)?;
            let slice = validate_finite_real_slice(name, real_sexp.as_slice())?;
            if slice.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a length-1 finite numeric scalar, got length {}",
                    slice.len()
                )));
            }
            Ok(slice.first().copied().unwrap_or(f64::NAN))
        }
        TypedSexp::Integer(int_sexp) => {
            if int_sexp
                .get_attrib("levels")?
                .and_then(|lv| StringSexp::try_from(lv).ok())
                .is_some()
            {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a finite numeric scalar, not a factor"
                )));
            }
            reject_unsupported_s3_class(int_sexp.get_attrib("class")?, name, false)?;
            reject_multidim_vector(int_sexp.get_attrib("dim")?, name)?;
            let raw = int_sexp.as_slice();
            if raw.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{name}` must be a length-1 finite numeric scalar, got length {}",
                    raw.len()
                )));
            }
            let v = raw.first().copied().unwrap_or(i32::MIN);
            if is_r_na_int(v) {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: missing value in `{name}`: found NA_integer_"
                )));
            }
            Ok(f64::from(v))
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "InvalidInput: `{name}` must be a length-1 finite numeric scalar, got `{ty_name}`"
            )))
        }
    }
}

fn parse_two_way_psd_policy(name: Option<&str>) -> savvy::Result<TwoWayPsdPolicy> {
    match name.map(str::to_ascii_lowercase).as_deref() {
        None | Some("clip_zero" | "clip-zero" | "clip") => Ok(TwoWayPsdPolicy::ClipZero),
        Some("raw_unclipped" | "raw-unclipped" | "raw" | "unclipped") => {
            Ok(TwoWayPsdPolicy::RawUnclipped)
        }
        Some("strict_reject" | "strict-reject" | "strict") => Ok(TwoWayPsdPolicy::StrictReject),
        Some(other) => Err(savvy::Error::new(format!(
            "InvalidInput: invalid psd_policy '{other}' (expected 'clip_zero', 'raw_unclipped', or 'strict_reject')"
        ))),
    }
}

fn psd_policy_str(policy: TwoWayPsdPolicy) -> &'static str {
    match policy {
        TwoWayPsdPolicy::ClipZero => "clip_zero",
        TwoWayPsdPolicy::RawUnclipped => "raw_unclipped",
        TwoWayPsdPolicy::StrictReject => "strict_reject",
    }
}

#[allow(
    clippy::too_many_arguments,
    reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
)]
fn parse_infer_request(
    vcov: &str,
    alpha: f64,
    null: f64,
    kernel: Option<&str>,
    lags: Option<Sexp>,
    bandwidth: Option<Sexp>,
    auto_rule: Option<&str>,
    psd_policy: Option<&str>,
) -> savvy::Result<InferenceRequest> {
    let a = validate_not_na_real(alpha, "alpha")?;
    let h0 = validate_not_na_real(null, "null")?;
    let vcov_norm = vcov.to_ascii_lowercase();
    let lags_opt = lags.filter(|s| !s.is_null());
    let bw_opt = bandwidth.filter(|s| !s.is_null());
    let has_lags = lags_opt.is_some();
    let has_bw = bw_opt.is_some();
    let has_auto = auto_rule.is_some();
    let policy = parse_two_way_psd_policy(psd_policy)?;

    let design = match vcov_norm.as_str() {
        "hc0" | "cr0" | "two_way_cluster" | "two-way-cluster" | "twoway" | "two_way"
        | "cr0_twoway" => {
            if kernel.is_some() || has_lags || has_bw || has_auto {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: HAC parameters (kernel, lags, bandwidth, auto) are not valid when vcov='{vcov_norm}'"
                )));
            }
            if vcov_norm == "hc0" {
                InferenceVcov::Hc0
            } else if vcov_norm == "cr0" {
                InferenceVcov::Cr0
            } else {
                InferenceVcov::TwoWayCluster
            }
        }
        "hac" | "driscoll_kraay" | "driscoll-kraay" => {
            let k = match kernel {
                None => HacKernel::Bartlett,
                Some(name) => parse_hac_kernel(name)?,
            };
            let n_specs = usize::from(has_lags) + usize::from(has_bw) + usize::from(has_auto);
            if n_specs == 0 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: vcov='{vcov_norm}' requires exactly one of `lags`, `bandwidth`, or `auto`"
                )));
            }
            if n_specs > 1 {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: vcov='{vcov_norm}' accepts at most one of `lags`, `bandwidth`, or `auto` (mutually exclusive)"
                )));
            }
            let bw = if let Some(l_sexp) = lags_opt {
                HacBandwidth::FixedLags(extract_strict_nonneg_usize_sexp(l_sexp, "lags")?)
            } else if let Some(b_sexp) = bw_opt {
                HacBandwidth::FixedBandwidth(extract_strict_scalar_f64_sexp(b_sexp, "bandwidth")?)
            } else if let Some(auto_name) = auto_rule {
                match auto_name.to_ascii_lowercase().as_str() {
                    "nw94" | "newey_west_1994" | "newey-west-1994" => {
                        HacBandwidth::AutoNeweyWest1994
                    }
                    "andrews" | "andrews_1991" | "andrews-1991" => HacBandwidth::AutoAndrews1991,
                    other => {
                        return Err(savvy::Error::new(format!(
                            "InvalidInput: invalid HAC auto bandwidth rule '{other}' (expected 'nw94'/'newey_west_1994' or 'andrews'/'andrews_1991')"
                        )));
                    }
                }
            } else {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: vcov='{vcov_norm}' requires one of `lags`, `bandwidth`, or `auto`"
                )));
            };
            let spec = HacSpec {
                kernel: k,
                bandwidth: bw,
            };
            if vcov_norm == "hac" {
                InferenceVcov::Hac(spec)
            } else {
                InferenceVcov::DriscollKraay(spec)
            }
        }
        other => {
            return Err(savvy::Error::new(format!(
                "UnsupportedOperation: so-infer supports 'hc0', 'cr0', 'two_way_cluster', 'hac', and 'driscoll_kraay'; got '{other}'"
            )));
        }
    };

    Ok(InferenceRequest::new(design)
        .with_alpha(a)
        .with_null(h0)
        .with_psd_policy(policy))
}

fn parse_resampling_scheme(
    scheme: &str,
    block_length: Option<Sexp>,
    avg_block_len: Option<Sexp>,
) -> savvy::Result<ResamplingScheme> {
    let scheme_norm = scheme.to_ascii_lowercase();
    let bl_opt = block_length.filter(|s| !s.is_null());
    let abl_opt = avg_block_len.filter(|s| !s.is_null());
    let has_bl = bl_opt.is_some();
    let has_abl = abl_opt.is_some();

    match scheme_norm.as_str() {
        "iid" | "iid_units" => {
            if has_bl || has_abl {
                return Err(savvy::Error::new(
                    "InvalidInput: block_length and avg_block_len are not valid for scheme='iid'",
                ));
            }
            Ok(ResamplingScheme::IidUnits)
        }
        "cluster" | "one_way_cluster" => {
            if has_bl || has_abl {
                return Err(savvy::Error::new(
                    "InvalidInput: block_length and avg_block_len are not valid for scheme='cluster'",
                ));
            }
            Ok(ResamplingScheme::OneWayCluster)
        }
        "moving_block" | "circular_block" | "panel_moving_block" | "panel_circular_block" => {
            if has_abl {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: avg_block_len is not valid for scheme='{scheme_norm}'; pass block_length"
                )));
            }
            let Some(bl_sexp) = bl_opt else {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: scheme='{scheme_norm}' requires `block_length`"
                )));
            };
            let block_len = extract_strict_nonneg_usize_sexp(bl_sexp, "block_length")?;
            match scheme_norm.as_str() {
                "moving_block" => Ok(ResamplingScheme::TimeBlock(TimeBlockKind::MovingBlock {
                    block_len,
                })),
                "circular_block" => Ok(ResamplingScheme::TimeBlock(TimeBlockKind::CircularBlock {
                    block_len,
                })),
                "panel_moving_block" => Ok(ResamplingScheme::PanelTimeBlock(
                    TimeBlockKind::MovingBlock { block_len },
                )),
                _ => Ok(ResamplingScheme::PanelTimeBlock(
                    TimeBlockKind::CircularBlock { block_len },
                )),
            }
        }
        "stationary_block" | "stationary" | "panel_stationary_block" | "panel_stationary" => {
            if has_bl {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: block_length is not valid for scheme='{scheme_norm}'; pass avg_block_len"
                )));
            }
            let Some(abl_sexp) = abl_opt else {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: scheme='{scheme_norm}' requires `avg_block_len`"
                )));
            };
            let abl = extract_strict_scalar_f64_sexp(abl_sexp, "avg_block_len")?;
            if scheme_norm.starts_with("panel_") {
                Ok(ResamplingScheme::PanelTimeBlock(
                    TimeBlockKind::Stationary { avg_block_len: abl },
                ))
            } else {
                Ok(ResamplingScheme::TimeBlock(TimeBlockKind::Stationary {
                    avg_block_len: abl,
                }))
            }
        }
        other => Err(savvy::Error::new(format!(
            "InvalidInput: invalid resampling scheme '{other}' (expected 'iid', 'cluster', 'moving_block', 'circular_block', 'stationary_block', 'panel_moving_block', 'panel_circular_block', or 'panel_stationary_block')"
        ))),
    }
}

fn scheme_str(scheme: ResamplingScheme) -> &'static str {
    match scheme {
        ResamplingScheme::IidUnits => "iid",
        ResamplingScheme::OneWayCluster => "cluster",
        ResamplingScheme::TimeBlock(TimeBlockKind::MovingBlock { .. }) => "moving_block",
        ResamplingScheme::TimeBlock(TimeBlockKind::CircularBlock { .. }) => "circular_block",
        ResamplingScheme::TimeBlock(TimeBlockKind::Stationary { .. }) => "stationary_block",
        ResamplingScheme::PanelTimeBlock(TimeBlockKind::MovingBlock { .. }) => "panel_moving_block",
        ResamplingScheme::PanelTimeBlock(TimeBlockKind::CircularBlock { .. }) => {
            "panel_circular_block"
        }
        ResamplingScheme::PanelTimeBlock(TimeBlockKind::Stationary { .. }) => {
            "panel_stationary_block"
        }
    }
}

fn parse_bootstrap_ci_method(name: &str) -> savvy::Result<BootstrapCiMethod> {
    match name.to_ascii_lowercase().as_str() {
        "bca" => Ok(BootstrapCiMethod::Bca),
        "percentile" => Ok(BootstrapCiMethod::Percentile),
        "basic" => Ok(BootstrapCiMethod::Basic),
        "normal" => Ok(BootstrapCiMethod::Normal),
        "normal_bias_corrected" | "normal-bias-corrected" | "normal_bc" => {
            Ok(BootstrapCiMethod::NormalBiasCorrected)
        }
        other => Err(savvy::Error::new(format!(
            "InvalidInput: invalid bootstrap CI method '{other}' (expected 'bca', 'percentile', 'basic', 'normal', or 'normal_bias_corrected')"
        ))),
    }
}

fn parse_posterior_interval_kind(name: &str) -> savvy::Result<PosteriorIntervalKind> {
    match name.to_ascii_lowercase().as_str() {
        "equal_tailed" | "equal-tailed" | "eti" => Ok(PosteriorIntervalKind::EqualTailed),
        "shortest_hpd" | "shortest-hpd" | "hpd" | "hdi" => Ok(PosteriorIntervalKind::ShortestHpd),
        other => Err(savvy::Error::new(format!(
            "InvalidInput: invalid posterior credible interval kind '{other}' (expected 'equal_tailed' or 'shortest_hpd')"
        ))),
    }
}

fn bootstrap_status_str(status: BootstrapStatus) -> &'static str {
    match status {
        BootstrapStatus::Ok => "ok",
        BootstrapStatus::Degenerate => "degenerate",
        BootstrapStatus::UnstableDenominator => "unstable_denominator",
    }
}

fn posterior_status_str(status: PosteriorStatus) -> &'static str {
    match status {
        PosteriorStatus::Ok => "ok",
        PosteriorStatus::Degenerate => "degenerate",
        PosteriorStatus::UnstableDenominator => "unstable_denominator",
    }
}

fn evidence_paradigm_str(paradigm: EvidenceParadigm) -> &'static str {
    match paradigm {
        EvidenceParadigm::FirstOrderAsymptotic => "first_order_asymptotic",
        EvidenceParadigm::ResamplingBootstrap => "resampling_bootstrap",
        EvidenceParadigm::BayesianPosterior => "bayesian_posterior",
    }
}

fn check_outcome_str(outcome: CheckOutcome) -> &'static str {
    match outcome {
        CheckOutcome::Passed => "passed",
        CheckOutcome::Warning => "warning",
        CheckOutcome::Withheld => "withheld",
    }
}

fn format_bounded_label(raw: String) -> String {
    const MAX_BYTES: usize = 128;
    if raw.len() <= MAX_BYTES {
        return raw;
    }
    let mut end = MAX_BYTES - 3;
    while end > 0 && !raw.is_char_boundary(end) {
        end -= 1;
    }
    let mut out = String::with_capacity(end + 3);
    out.push_str(&raw[..end]);
    out.push_str("...");
    out
}

fn vcov_str(vcov: InferenceVcov) -> &'static str {
    match vcov {
        InferenceVcov::Hc0 => "hc0",
        InferenceVcov::Cr0 => "cr0",
        InferenceVcov::TwoWayCluster => "two_way_cluster",
        InferenceVcov::Hac(_) => "hac",
        InferenceVcov::DriscollKraay(_) => "driscoll_kraay",
    }
}

fn status_str(status: InferenceStatus) -> &'static str {
    match status {
        InferenceStatus::Ok => "ok",
        InferenceStatus::Degenerate => "degenerate",
        InferenceStatus::UnstableDenominator => "unstable_denominator",
    }
}

fn stage_coef_names(predictor_cols: Option<Vec<&str>>, n_features: usize) -> Option<Vec<String>> {
    let cols = predictor_cols?;
    if cols.len() == n_features {
        Some(cols.into_iter().map(str::to_owned).collect())
    } else if cols.len() + 1 == n_features {
        let mut names = Vec::with_capacity(n_features);
        names.push("(Intercept)".to_owned());
        names.extend(cols.into_iter().map(str::to_owned));
        Some(names)
    } else {
        None
    }
}

/// Reject S3-classed atomic vectors (such as `bit64::integer64`, `Date`, `POSIXct`,
/// `difftime`, or custom S3 wrappers) so raw underlying IEEE-754 / `i32` / `LGLSXP`
/// payloads are never silently reinterpreted. When `allow_factor` is `true`, only
/// standard `"factor"` / `"ordered"` class vectors are accepted.
fn reject_unsupported_s3_class(
    class_attr: Option<Sexp>,
    name: &str,
    allow_factor: bool,
) -> savvy::Result<()> {
    let Some(cls_sexp) = class_attr else {
        return Ok(());
    };
    if let Ok(cls_strs) = StringSexp::try_from(cls_sexp) {
        let classes: Vec<&str> = cls_strs.iter().collect();
        if allow_factor
            && !classes.is_empty()
            && classes.iter().all(|&c| c == "factor" || c == "ordered")
        {
            return Ok(());
        }
        let desc = classes.join(", ");
        return Err(savvy::Error::new(format!(
            "InvalidInput: `{name}` has unsupported S3 class ({desc}); convert explicitly to an unclassed atomic vector"
        )));
    }
    Err(savvy::Error::new(format!(
        "InvalidInput: `{name}` has an unsupported non-character `class` attribute"
    )))
}

/// Reject multi-dimensional (`length(dim) > 1`) atomic arrays passed into 1D vector slots.
fn reject_multidim_vector(dim_attr: Option<Sexp>, name: &str) -> savvy::Result<()> {
    let Some(dim_sexp) = dim_attr else {
        return Ok(());
    };
    if let Ok(dims) = IntegerSexp::try_from(dim_sexp) {
        if dims.len() > 1 {
            return Err(savvy::Error::new(format!(
                "InvalidInput: `{name}` must be a 1D vector, got a {}D array",
                dims.len()
            )));
        }
        return Ok(());
    }
    Err(savvy::Error::new(format!(
        "InvalidInput: `{name}` has an invalid `dim` attribute"
    )))
}

/// Validate an unclassed, 1D, finite `RealSexp` slice without copying.
fn validate_unclassed_real_vec<'a>(sexp: &'a RealSexp, name: &str) -> savvy::Result<&'a [f64]> {
    reject_unsupported_s3_class(sexp.get_attrib("class")?, name, false)?;
    reject_multidim_vector(sexp.get_attrib("dim")?, name)?;
    validate_finite_real_slice(name, sexp.as_slice())
}

/// Strictly extract lossless non-missing integer IDs (`Vec<i64>`) from an R `integer`
/// (rejecting factors, S3-classed objects, multi-dim arrays, and `NA_integer_`) or exact
/// integer-valued `double` within `±2^53` (rejecting S3 classes such as `bit64::integer64`,
/// `Date`/`POSIXct`, `NA_real_`, `NaN`, `±Inf`, and fractional values).
fn extract_strict_i64_ids(sexp: Sexp, name: &str) -> savvy::Result<Vec<i64>> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_sexp) => {
            if int_sexp
                .get_attrib("levels")?
                .and_then(|lv| StringSexp::try_from(lv).ok())
                .is_some()
            {
                return Err(savvy::Error::new(format!(
                    "`{name}` must contain non-missing integers, not a factor"
                )));
            }
            reject_unsupported_s3_class(int_sexp.get_attrib("class")?, name, false)?;
            reject_multidim_vector(int_sexp.get_attrib("dim")?, name)?;
            let raw = int_sexp.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing value in integer `{name}` at 1-based index {}: found NA_integer_",
                        idx + 1
                    )));
                }
                out.push(i64::from(v));
            }
            Ok(out)
        }
        TypedSexp::Real(real_sexp) => {
            reject_unsupported_s3_class(real_sexp.get_attrib("class")?, name, false)?;
            reject_multidim_vector(real_sexp.get_attrib("dim")?, name)?;
            let slice = validate_finite_real_slice(name, real_sexp.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v.fract() != 0.0 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain exact non-missing integers; found non-integer {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                if v.abs() > MAX_EXACT_F64_INT {
                    return Err(savvy::Error::new(format!(
                        "`{name}` value {v} at 1-based index {} exceeds lossless integer range ±2^53",
                        idx + 1
                    )));
                }
                out.push(v as i64);
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a non-missing integer vector, got `{ty_name}`"
            )))
        }
    }
}

/// Strictly extract a non-missing logical mask (`Vec<bool>`) rejecting `NA_logical_`,
/// S3-classed logical vectors, multi-dimensional arrays, and any non-logical R vector type.
fn extract_strict_logical_mask(sexp: Sexp, name: &str) -> savvy::Result<Vec<bool>> {
    match sexp.into_typed() {
        TypedSexp::Logical(lgl) => {
            reject_unsupported_s3_class(lgl.get_attrib("class")?, name, false)?;
            reject_multidim_vector(lgl.get_attrib("dim")?, name)?;
            process_logical_slice(name, lgl.as_slice_raw(), MissingPolicy::Raise)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a non-missing logical vector, got `{ty_name}`"
            )))
        }
    }
}

fn find_column_sexp(df: &ListSexp, col_name: &str) -> savvy::Result<Sexp> {
    for (name, sexp) in df.iter() {
        if name == col_name {
            return Ok(sexp);
        }
    }
    Err(savvy::Error::new(format!(
        "column `{col_name}` not found in data table"
    )))
}

/// Return the vector length of an R column `Sexp`, rejecting non-vector objects with a
/// catchable error naming the offending column.
fn r_column_len(sexp: Sexp, col_name: &str) -> savvy::Result<usize> {
    match sexp.into_typed() {
        TypedSexp::Real(x) => Ok(x.len()),
        TypedSexp::Integer(x) => Ok(x.len()),
        TypedSexp::Logical(x) => Ok(x.len()),
        TypedSexp::String(x) => Ok(x.len()),
        TypedSexp::Raw(x) => Ok(x.len()),
        TypedSexp::List(x) => Ok(x.len()),
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "InvalidInput: column `{col_name}` has unsupported non-vector type `{ty_name}`"
            )))
        }
    }
}

/// Validate that every column in an R tabular object (`data.frame` / named `list`) is
/// named, unique, and has exact length `expected_len` BEFORE any row indexing occurs.
fn validate_r_table_shape(df: &ListSexp, expected_len: usize) -> savvy::Result<()> {
    if df.is_empty() {
        return Err(savvy::Error::new(
            "InvalidInput: data table must have at least one column",
        ));
    }
    let mut seen_names: BTreeSet<&str> = BTreeSet::new();
    for (col_idx, (raw_name, col_sexp)) in df.iter().enumerate() {
        if raw_name.is_empty() {
            return Err(savvy::Error::new(format!(
                "InvalidInput: column {} in data table is unnamed",
                col_idx + 1
            )));
        }
        if !seen_names.insert(raw_name) {
            return Err(savvy::Error::new(format!(
                "InvalidInput: duplicate column name `{raw_name}` in data table"
            )));
        }
        let col_len = r_column_len(col_sexp, raw_name)?;
        if col_len != expected_len {
            return Err(savvy::Error::new(format!(
                "InvalidInput: column `{raw_name}` has length {col_len}, expected {expected_len}"
            )));
        }
    }
    Ok(())
}

/// Validate full table shape (`rows.len()` for every column) and verify that `df[[unit_col]]`
/// matches `rows` in exact length, identity, and order via `so_infer::Rows::verify_table_ids`.
fn verify_r_table_ids(rows: &Rows, df: &ListSexp, unit_col: &str) -> savvy::Result<Vec<i64>> {
    validate_r_table_shape(df, rows.len())?;
    let id_sexp = find_column_sexp(df, unit_col)?;
    let unit_ids = extract_strict_i64_ids(id_sexp, unit_col)?;
    let mut id_view = TableView::new();
    id_view
        .insert(unit_col, ColumnView::I64(&unit_ids))
        .map_err(so_err)?;
    rows.verify_table_ids(&id_view, unit_col).map_err(so_err)?;
    Ok(unit_ids)
}

/// Resolve and length-check an optional `where` selector (`where_col` column name OR
/// `where_mask` logical vector) against the full selection length `expected_len`.
fn resolve_where_mask(
    df: &ListSexp,
    expected_len: usize,
    where_col: Option<&str>,
    where_mask: Option<Sexp>,
) -> savvy::Result<Option<Vec<bool>>> {
    if let Some(col) = where_col {
        let sexp = find_column_sexp(df, col)?;
        let mask = extract_strict_logical_mask(sexp, col)?;
        if mask.len() != expected_len {
            return Err(savvy::Error::new(format!(
                "InvalidInput: column `{col}` has length {}, expected {expected_len}",
                mask.len()
            )));
        }
        return Ok(Some(mask));
    }
    if let Some(sexp) = where_mask {
        if !sexp.is_null() {
            let mask = extract_strict_logical_mask(sexp, "where")?;
            if mask.len() != expected_len {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `where` mask has length {}, expected {expected_len}",
                    mask.len()
                )));
            }
            return Ok(Some(mask));
        }
    }
    Ok(None)
}

/// Apply an optional `where` mask to `rows` and `unit_ids`, returning
/// `(active_rows, kept_local, active_unit_ids)` after re-verifying unit ID alignment
/// on the filtered subset.
fn apply_verified_where(
    rows: &Rows,
    unit_col: &str,
    unit_ids: &[i64],
    mask_opt: Option<Vec<bool>>,
) -> savvy::Result<(Rows, Option<Vec<usize>>, Vec<i64>)> {
    let Some(mask) = mask_opt else {
        return Ok((rows.clone(), None, unit_ids.to_vec()));
    };
    let active_rows = rows.filter(&mask).map_err(so_err)?;
    let kept_local: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &keep)| keep.then_some(i))
        .collect();
    let mut active_ids = Vec::with_capacity(kept_local.len());
    for &idx in &kept_local {
        let &id = unit_ids.get(idx).ok_or_else(|| {
            savvy::Error::new(format!(
                "InvalidInput: selection index {} out of bounds for `{unit_col}` of length {}",
                idx + 1,
                unit_ids.len()
            ))
        })?;
        active_ids.push(id);
    }
    let mut id_view = TableView::new();
    id_view
        .insert(unit_col, ColumnView::I64(&active_ids))
        .map_err(so_err)?;
    active_rows
        .verify_table_ids(&id_view, unit_col)
        .map_err(so_err)?;
    Ok((active_rows, Some(kept_local), active_ids))
}

/// Extract a strictly numeric finite vector from `sexp` (`REALSXP` or non-factor `INTSXP`),
/// verifying exact full length `expected_len` first and then applying `MissingPolicy::Raise`
/// ONLY to `kept_local` (or all rows when `kept_local` is `None`).
fn extract_projected_numeric_raise(
    sexp: Sexp,
    column: &str,
    expected_len: usize,
    kept_local: Option<&[usize]>,
) -> savvy::Result<Vec<f64>> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            reject_unsupported_s3_class(r.get_attrib("class")?, column, false)?;
            reject_multidim_vector(r.get_attrib("dim")?, column)?;
            let raw = r.as_slice();
            if raw.len() != expected_len {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: column `{column}` has length {}, expected {expected_len}",
                    raw.len()
                )));
            }
            if let Some(indices) = kept_local {
                let mut out = Vec::with_capacity(indices.len());
                for &orig_idx in indices {
                    let &v = raw.get(orig_idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: column `{column}` has length {}, index {} out of bounds",
                            raw.len(),
                            orig_idx + 1
                        ))
                    })?;
                    match classify_real(v) {
                        RealSentinel::Finite => out.push(v),
                        RealSentinel::NaReal => {
                            return Err(savvy::Error::new(format!(
                                "non-finite input in `{column}` at 1-based index {}: found NA_real_",
                                orig_idx + 1
                            )));
                        }
                        RealSentinel::Nan => {
                            return Err(savvy::Error::new(format!(
                                "non-finite input in `{column}` at 1-based index {}: found NaN",
                                orig_idx + 1
                            )));
                        }
                        RealSentinel::Infinite => {
                            return Err(savvy::Error::new(format!(
                                "non-finite input in `{column}` at 1-based index {}: found Inf/-Inf",
                                orig_idx + 1
                            )));
                        }
                    }
                }
                Ok(out)
            } else {
                Ok(validate_finite_real_slice(column, raw)?.to_vec())
            }
        }
        TypedSexp::Integer(int_sexp) => {
            if int_sexp
                .get_attrib("levels")?
                .and_then(|lv| StringSexp::try_from(lv).ok())
                .is_some()
            {
                return Err(savvy::Error::new(format!(
                    "column `{column}` must be numeric, not a factor"
                )));
            }
            reject_unsupported_s3_class(int_sexp.get_attrib("class")?, column, false)?;
            reject_multidim_vector(int_sexp.get_attrib("dim")?, column)?;
            let raw = int_sexp.as_slice();
            if raw.len() != expected_len {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: column `{column}` has length {}, expected {expected_len}",
                    raw.len()
                )));
            }
            let n_out = kept_local.map_or(raw.len(), <[usize]>::len);
            let mut out = Vec::with_capacity(n_out);
            if let Some(indices) = kept_local {
                for &orig_idx in indices {
                    let &v = raw.get(orig_idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: column `{column}` has length {}, index {} out of bounds",
                            raw.len(),
                            orig_idx + 1
                        ))
                    })?;
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "missing value in integer column `{column}` at 1-based row {}: found NA_integer_",
                            orig_idx + 1
                        )));
                    }
                    out.push(f64::from(v));
                }
            } else {
                for (idx, &v) in raw.iter().enumerate() {
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "missing value in integer column `{column}` at 1-based row {}: found NA_integer_",
                            idx + 1
                        )));
                    }
                    out.push(f64::from(v));
                }
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "column `{column}` must be numeric (double or integer), got `{ty_name}`"
            )))
        }
    }
}

/// Extract a single projected R column into an `OwnedColumn` under `MissingPolicy::Raise`,
/// validating full length `expected_len` first and inspecting ONLY selected rows.
fn extract_projected_column_raise(
    sexp: Sexp,
    col_name: &str,
    expected_len: usize,
    kept_local: Option<&[usize]>,
) -> savvy::Result<OwnedColumn> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            reject_unsupported_s3_class(r.get_attrib("class")?, col_name, false)?;
            reject_multidim_vector(r.get_attrib("dim")?, col_name)?;
            let raw = r.as_slice();
            if raw.len() != expected_len {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: column `{col_name}` has length {}, expected {expected_len}",
                    raw.len()
                )));
            }
            let n_out = kept_local.map_or(raw.len(), <[usize]>::len);
            let mut vals = Vec::with_capacity(n_out);
            let check_val = |orig_idx: usize, v: f64| -> savvy::Result<f64> {
                match classify_real(v) {
                    RealSentinel::Finite => Ok(v),
                    RealSentinel::NaReal => Err(savvy::Error::new(format!(
                        "non-finite input in column `{col_name}` at 1-based row {}: found NA_real_",
                        orig_idx + 1
                    ))),
                    RealSentinel::Nan => Err(savvy::Error::new(format!(
                        "non-finite input in column `{col_name}` at 1-based row {}: found NaN",
                        orig_idx + 1
                    ))),
                    RealSentinel::Infinite => Err(savvy::Error::new(format!(
                        "non-finite input in column `{col_name}` at 1-based row {}: found Inf/-Inf",
                        orig_idx + 1
                    ))),
                }
            };
            if let Some(indices) = kept_local {
                for &orig_idx in indices {
                    let &v = raw.get(orig_idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: column `{col_name}` has length {}, index {} out of bounds",
                            raw.len(),
                            orig_idx + 1
                        ))
                    })?;
                    vals.push(check_val(orig_idx, v)?);
                }
            } else {
                for (orig_idx, &v) in raw.iter().enumerate() {
                    vals.push(check_val(orig_idx, v)?);
                }
            }
            Ok(OwnedColumn::F64(vals))
        }
        TypedSexp::Integer(int_sexp) => {
            reject_multidim_vector(int_sexp.get_attrib("dim")?, col_name)?;
            let raw = int_sexp.as_slice();
            if raw.len() != expected_len {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: column `{col_name}` has length {}, expected {expected_len}",
                    raw.len()
                )));
            }
            let levels_opt = int_sexp
                .get_attrib("levels")?
                .and_then(|lv| StringSexp::try_from(lv).ok());
            if let Some(levels_sexp) = levels_opt {
                reject_unsupported_s3_class(int_sexp.get_attrib("class")?, col_name, true)?;
                let mut levels = Vec::with_capacity(levels_sexp.len());
                for (idx, lv) in levels_sexp.iter().enumerate() {
                    if lv.is_na() {
                        return Err(savvy::Error::new(format!(
                            "factor `{col_name}` contains NA level label at 1-based level index {}",
                            idx + 1
                        )));
                    }
                    levels.push(lv.to_owned());
                }
                let n_levels = levels.len();
                let n_out = kept_local.map_or(raw.len(), <[usize]>::len);
                let mut codes = Vec::with_capacity(n_out);
                let check_code = |orig_idx: usize, v: i32| -> savvy::Result<i32> {
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "missing value in factor `{col_name}` at 1-based row {}: found NA",
                            orig_idx + 1
                        )));
                    }
                    let valid = v >= 1 && usize::try_from(v - 1).is_ok_and(|u| u < n_levels);
                    if !valid {
                        return Err(savvy::Error::new(format!(
                            "factor `{col_name}` has out-of-range code {v} at 1-based row {} for {n_levels} level(s)",
                            orig_idx + 1
                        )));
                    }
                    Ok(v - 1)
                };
                if let Some(indices) = kept_local {
                    for &orig_idx in indices {
                        let &v = raw.get(orig_idx).ok_or_else(|| {
                            savvy::Error::new(format!(
                                "InvalidInput: column `{col_name}` has length {}, index {} out of bounds",
                                raw.len(),
                                orig_idx + 1
                            ))
                        })?;
                        codes.push(check_code(orig_idx, v)?);
                    }
                } else {
                    for (orig_idx, &v) in raw.iter().enumerate() {
                        codes.push(check_code(orig_idx, v)?);
                    }
                }
                Ok(OwnedColumn::Categorical { codes, levels })
            } else {
                reject_unsupported_s3_class(int_sexp.get_attrib("class")?, col_name, false)?;
                let n_out = kept_local.map_or(raw.len(), <[usize]>::len);
                let mut vals = Vec::with_capacity(n_out);
                if let Some(indices) = kept_local {
                    for &orig_idx in indices {
                        let &v = raw.get(orig_idx).ok_or_else(|| {
                            savvy::Error::new(format!(
                                "InvalidInput: column `{col_name}` has length {}, index {} out of bounds",
                                raw.len(),
                                orig_idx + 1
                            ))
                        })?;
                        if is_r_na_int(v) {
                            return Err(savvy::Error::new(format!(
                                "missing value in integer column `{col_name}` at 1-based row {}: found NA_integer_",
                                orig_idx + 1
                            )));
                        }
                        vals.push(i64::from(v));
                    }
                } else {
                    for (orig_idx, &v) in raw.iter().enumerate() {
                        if is_r_na_int(v) {
                            return Err(savvy::Error::new(format!(
                                "missing value in integer column `{col_name}` at 1-based row {}: found NA_integer_",
                                orig_idx + 1
                            )));
                        }
                        vals.push(i64::from(v));
                    }
                }
                Ok(OwnedColumn::I64(vals))
            }
        }
        TypedSexp::Logical(lgl_sexp) => {
            reject_unsupported_s3_class(lgl_sexp.get_attrib("class")?, col_name, false)?;
            reject_multidim_vector(lgl_sexp.get_attrib("dim")?, col_name)?;
            let raw = lgl_sexp.as_slice_raw();
            if raw.len() != expected_len {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: column `{col_name}` has length {}, expected {expected_len}",
                    raw.len()
                )));
            }
            let n_out = kept_local.map_or(raw.len(), <[usize]>::len);
            let mut vals = Vec::with_capacity(n_out);
            if let Some(indices) = kept_local {
                for &orig_idx in indices {
                    let &v = raw.get(orig_idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: column `{col_name}` has length {}, index {} out of bounds",
                            raw.len(),
                            orig_idx + 1
                        ))
                    })?;
                    if is_r_na_logical(v) {
                        return Err(savvy::Error::new(format!(
                            "missing value in logical column `{col_name}` at 1-based row {}: found NA_logical_",
                            orig_idx + 1
                        )));
                    }
                    vals.push(v != 0);
                }
            } else {
                for (orig_idx, &v) in raw.iter().enumerate() {
                    if is_r_na_logical(v) {
                        return Err(savvy::Error::new(format!(
                            "missing value in logical column `{col_name}` at 1-based row {}: found NA_logical_",
                            orig_idx + 1
                        )));
                    }
                    vals.push(v != 0);
                }
            }
            Ok(OwnedColumn::Bool(vals))
        }
        TypedSexp::String(str_sexp) => {
            reject_unsupported_s3_class(str_sexp.get_attrib("class")?, col_name, false)?;
            reject_multidim_vector(str_sexp.get_attrib("dim")?, col_name)?;
            if str_sexp.len() != expected_len {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: column `{col_name}` has length {}, expected {expected_len}",
                    str_sexp.len()
                )));
            }
            let all_strs: Vec<&str> = str_sexp.iter().collect();
            let mut unique: BTreeSet<&str> = BTreeSet::new();
            let mut selected: Vec<&str> =
                Vec::with_capacity(kept_local.map_or(all_strs.len(), <[usize]>::len));
            if let Some(indices) = kept_local {
                for &orig_idx in indices {
                    let &s = all_strs.get(orig_idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: column `{col_name}` has length {}, index {} out of bounds",
                            all_strs.len(),
                            orig_idx + 1
                        ))
                    })?;
                    if s.is_na() {
                        return Err(savvy::Error::new(format!(
                            "missing value in character column `{col_name}` at 1-based row {}: found NA_character_",
                            orig_idx + 1
                        )));
                    }
                    unique.insert(s);
                    selected.push(s);
                }
            } else {
                for (orig_idx, &s) in all_strs.iter().enumerate() {
                    if s.is_na() {
                        return Err(savvy::Error::new(format!(
                            "missing value in character column `{col_name}` at 1-based row {}: found NA_character_",
                            orig_idx + 1
                        )));
                    }
                    unique.insert(s);
                    selected.push(s);
                }
            }
            let levels: Vec<String> = unique.iter().map(|&s| s.to_owned()).collect();
            let code_map: BTreeMap<&str, i32> = unique
                .into_iter()
                .enumerate()
                .map(|(idx, s)| (s, idx as i32))
                .collect();
            let codes: Vec<i32> = selected
                .into_iter()
                .map(|s| code_map.get(s).copied().unwrap_or(-1))
                .collect();
            Ok(OwnedColumn::Categorical { codes, levels })
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "unsupported column type `{ty_name}` in column `{col_name}` (expected numeric, integer, logical, factor, or character)"
            )))
        }
    }
}

fn collect_arith_var_names(
    expr: &ArithExpr,
    seen: &mut BTreeSet<String>,
    ordered: &mut Vec<String>,
) {
    match expr {
        ArithExpr::Var(name) => {
            if seen.insert(name.clone()) {
                ordered.push(name.clone());
            }
        }
        ArithExpr::Literal(_) => {}
        ArithExpr::Unary { expr: inner, .. } => collect_arith_var_names(inner, seen, ordered),
        ArithExpr::Binary { lhs, rhs, .. } => {
            collect_arith_var_names(lhs, seen, ordered);
            collect_arith_var_names(rhs, seen, ordered);
        }
    }
}

fn collect_factor_var_names(
    factor: &Factor,
    seen: &mut BTreeSet<String>,
    ordered: &mut Vec<String>,
    has_dot: &mut bool,
) {
    match factor {
        Factor::Var(v)
        | Factor::Categorical { var: v, .. }
        | Factor::Lag { var: v, .. }
        | Factor::Diff { var: v, .. } => {
            if seen.insert(v.clone()) {
                ordered.push(v.clone());
            }
        }
        Factor::Dot => {
            *has_dot = true;
        }
        Factor::Identity(e)
        | Factor::Log(e)
        | Factor::Exp(e)
        | Factor::Sqrt(e)
        | Factor::Abs(e)
        | Factor::Center(e)
        | Factor::Scale(e)
        | Factor::Poly { expr: e, .. }
        | Factor::BSpline { expr: e, .. }
        | Factor::NaturalSpline { expr: e, .. } => collect_arith_var_names(e, seen, ordered),
        Factor::Indicator(_) | Factor::SunAb(_) => {
            let mut iset = indexmap::IndexSet::new();
            factor.referenced_vars(&mut iset);
            for v in iset {
                if seen.insert(v.clone()) {
                    ordered.push(v);
                }
            }
        }
    }
}

/// Collect all column names referenced across a parsed formula (`lhs`, `terms`, `fe_terms`,
/// `offsets`), returning `(ordered_names, has_dot_wildcard)`.
fn collect_formula_var_names_ext(parsed: &Formula) -> (Vec<String>, bool) {
    let mut seen: BTreeSet<String> = BTreeSet::new();
    let mut ordered = Vec::new();
    let mut has_dot = false;
    if let Some(lhs) = &parsed.lhs {
        collect_factor_var_names(lhs, &mut seen, &mut ordered, &mut has_dot);
    }
    for term in &parsed.terms {
        for factor in &term.factors {
            collect_factor_var_names(factor, &mut seen, &mut ordered, &mut has_dot);
        }
    }
    for fe in &parsed.fe_terms {
        let mut iset = indexmap::IndexSet::new();
        fe.referenced_vars(&mut iset);
        for var in iset {
            if seen.insert(var.clone()) {
                ordered.push(var);
            }
        }
    }
    for off in &parsed.offsets {
        collect_arith_var_names(off, &mut seen, &mut ordered);
    }
    (ordered, has_dot)
}

fn collect_formula_var_names(parsed: &Formula) -> Vec<String> {
    collect_formula_var_names_ext(parsed).0
}

/// Validate full table shape, verify unit IDs, apply selection-first `where`, and project
/// ONLY columns referenced by `formula` plus `extra_cols` into a fresh `Table` (always
/// retaining `active_ids` under `unit_col` if not already projected so
/// `projected.nrows() == active_rows.len()`), also returning `kept_local` for subsetting
/// side vectors such as `weights` and `strata`.
#[allow(
    clippy::too_many_arguments,
    reason = "Internal table-projection helper threads formula, extra columns, and selection-first where"
)]
fn project_formula_table_with_extras(
    rows: &Rows,
    data: &ListSexp,
    unit_col: &str,
    formula: &str,
    extra_cols: &[&str],
    where_col: Option<&str>,
    where_mask: Option<Sexp>,
) -> savvy::Result<(Rows, Table, Option<Vec<usize>>)> {
    let full_len = rows.len();
    let unit_ids = verify_r_table_ids(rows, data, unit_col)?;
    let mask_opt = resolve_where_mask(data, full_len, where_col, where_mask)?;
    let (active_rows, kept_local, active_ids) =
        apply_verified_where(rows, unit_col, &unit_ids, mask_opt)?;

    let parsed = Formula::parse(formula).map_err(so_err)?;
    let (mut col_names, has_dot) = collect_formula_var_names_ext(&parsed);
    let mut seen: BTreeSet<String> = col_names.iter().cloned().collect();
    if has_dot {
        for (name, _) in data.iter() {
            if name != unit_col && seen.insert(name.to_owned()) {
                col_names.push(name.to_owned());
            }
        }
    }
    for &extra in extra_cols {
        if seen.insert(extra.to_owned()) {
            col_names.push(extra.to_owned());
        }
    }

    let mut projected = Table::new();
    let mut inserted_unit = false;
    for col_name in col_names {
        if let Ok(col_sexp) = find_column_sexp(data, &col_name) {
            if col_name == unit_col {
                inserted_unit = true;
            }
            let col = extract_projected_column_raise(
                col_sexp,
                &col_name,
                full_len,
                kept_local.as_deref(),
            )?;
            projected.insert(col_name, col).map_err(so_err)?;
        }
    }
    if !inserted_unit {
        projected
            .insert(unit_col.to_owned(), OwnedColumn::I64(active_ids))
            .map_err(so_err)?;
    }
    Ok((active_rows, projected, kept_local))
}

/// Validate full table shape, verify unit IDs, apply selection-first `where`, and project
/// ONLY columns referenced by `formula` into a fresh `Table` (always retaining `active_ids`
/// under `unit_col` if not already projected so `projected.nrows() == active_rows.len()`).
fn project_formula_table(
    rows: &Rows,
    data: &ListSexp,
    unit_col: &str,
    formula: &str,
    where_col: Option<&str>,
    where_mask: Option<Sexp>,
) -> savvy::Result<(Rows, Table)> {
    let (active_rows, projected, _) = project_formula_table_with_extras(
        rows,
        data,
        unit_col,
        formula,
        &[],
        where_col,
        where_mask,
    )?;
    Ok((active_rows, projected))
}

/// Validate full table shape, verify unit IDs, apply selection-first `where`, and project
/// ONLY the stage's required `predictor_columns` (plus `active_ids` under `unit_col` if
/// absent, so `projected.nrows() == active_rows.len()` even for intercept-only formulas or
/// missing-predictor error reporting, while omitted/NA response columns are never touched).
fn project_predictor_table(
    rows: &Rows,
    data: &ListSexp,
    unit_col: &str,
    predictor_cols: Option<Vec<&str>>,
    where_col: Option<&str>,
    where_mask: Option<Sexp>,
) -> savvy::Result<(Rows, Table)> {
    let full_len = rows.len();
    let unit_ids = verify_r_table_ids(rows, data, unit_col)?;
    let mask_opt = resolve_where_mask(data, full_len, where_col, where_mask)?;
    let (active_rows, kept_local, active_ids) =
        apply_verified_where(rows, unit_col, &unit_ids, mask_opt)?;

    let mut projected = Table::new();
    let mut inserted_unit = false;
    if let Some(cols) = predictor_cols {
        for col_name in cols {
            if let Ok(col_sexp) = find_column_sexp(data, col_name) {
                if col_name == unit_col {
                    inserted_unit = true;
                }
                let col = extract_projected_column_raise(
                    col_sexp,
                    col_name,
                    full_len,
                    kept_local.as_deref(),
                )?;
                projected.insert(col_name.to_owned(), col).map_err(so_err)?;
            }
        }
    }
    if !inserted_unit {
        projected
            .insert(unit_col.to_owned(), OwnedColumn::I64(active_ids))
            .map_err(so_err)?;
    }
    Ok((active_rows, projected))
}

/// Parse a strictly positive 1-based R integer column index into a 0-based `usize`,
/// checking `NA_integer_` (`i32::MIN`) before any conversion.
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

fn validate_not_na_real(v: f64, name: &str) -> savvy::Result<f64> {
    match classify_real(v) {
        RealSentinel::NaReal => Err(savvy::Error::new(format!(
            "non-finite input in `{name}`: found NA_real_"
        ))),
        _ => Ok(v),
    }
}

// ============================================================================
// Result conversion helpers (verbatim fields; `NULL` for absent `Option::None`)
// ============================================================================

fn denom_checks_to_r(checks: &[DenominatorCheck]) -> savvy::Result<Sexp> {
    let mut list = OwnedListSexp::new(checks.len(), false)?;
    for (idx, chk) in checks.iter().enumerate() {
        let mut item = OwnedListSexp::new(5, true)?;
        item.set_name_and_value(0, "label", OwnedStringSexp::try_from_scalar(&chk.label)?)?;
        item.set_name_and_value(1, "value", OwnedRealSexp::try_from_scalar(chk.value)?)?;
        item.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_scalar(chk.std_error)?,
        )?;
        item.set_name_and_value(
            3,
            "threshold",
            OwnedRealSexp::try_from_scalar(chk.threshold)?,
        )?;
        item.set_name_and_value(4, "stable", OwnedLogicalSexp::try_from_scalar(chk.stable)?)?;
        list.set_value(idx, item)?;
    }
    Ok(list.into())
}

fn leaves_to_r(leaves: &[LeafInfo]) -> savvy::Result<Sexp> {
    let mut list = OwnedListSexp::new(leaves.len(), false)?;
    for (idx, leaf) in leaves.iter().enumerate() {
        let mut item = OwnedListSexp::new(9, true)?;
        item.set_name_and_value(0, "label", OwnedStringSexp::try_from_scalar(&leaf.label)?)?;
        item.set_name_and_value(
            1,
            "selected_count",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(leaf.selected_count))?,
        )?;
        item.set_name_and_value(
            2,
            "centering_residual",
            OwnedRealSexp::try_from_scalar(leaf.centering_residual)?,
        )?;
        match leaf.relative_centering_residual {
            Some(r) => {
                item.set_name_and_value(
                    3,
                    "relative_centering_residual",
                    OwnedRealSexp::try_from_scalar(r)?,
                )?;
            }
            None => item.set_name_and_value(3, "relative_centering_residual", NullSexp)?,
        }
        item.set_name_and_value(
            4,
            "all_zero_contributions",
            OwnedLogicalSexp::try_from_scalar(leaf.all_zero_contributions)?,
        )?;
        match leaf.active_clusters {
            Some(g) => item.set_name_and_value(
                5,
                "active_clusters",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(g))?,
            )?,
            None => item.set_name_and_value(5, "active_clusters", NullSexp)?,
        }
        match &leaf.cr0_restriction {
            Some(r) => {
                let kind_str = match r.kind {
                    Cr0RestrictionKind::InsufficientIndependentClusters { .. } => {
                        "insufficient_independent_clusters"
                    }
                    Cr0RestrictionKind::NumericalUncertainty => "numerical_uncertainty",
                };
                item.set_name_and_value(
                    6,
                    "cr0_restriction_reason",
                    OwnedStringSexp::try_from_scalar(&r.reason)?,
                )?;
                item.set_name_and_value(
                    7,
                    "cr0_restriction_kind",
                    OwnedStringSexp::try_from_scalar(kind_str)?,
                )?;
                match r.effective_clusters() {
                    Some(k) => item.set_name_and_value(
                        8,
                        "cr0_effective_clusters",
                        OwnedIntegerSexp::try_from_scalar(usize_to_i32(k))?,
                    )?,
                    None => item.set_name_and_value(8, "cr0_effective_clusters", NullSexp)?,
                }
            }
            None => {
                item.set_name_and_value(6, "cr0_restriction_reason", NullSexp)?;
                item.set_name_and_value(7, "cr0_restriction_kind", NullSexp)?;
                item.set_name_and_value(8, "cr0_effective_clusters", NullSexp)?;
            }
        }
        list.set_value(idx, item)?;
    }
    Ok(list.into())
}

fn conf_int_to_r(ci: &ConfInt) -> savvy::Result<OwnedListSexp> {
    let mut ci_list = OwnedListSexp::new(3, true)?;
    ci_list.set_name_and_value(0, "lower", OwnedRealSexp::try_from_scalar(ci.lower)?)?;
    ci_list.set_name_and_value(1, "upper", OwnedRealSexp::try_from_scalar(ci.upper)?)?;
    ci_list.set_name_and_value(2, "level", OwnedRealSexp::try_from_scalar(ci.level)?)?;
    Ok(ci_list)
}

fn json_value_to_r(val: &serde_json::Value) -> savvy::Result<Sexp> {
    match val {
        serde_json::Value::Null => Ok(NullSexp.into()),
        serde_json::Value::Bool(b) => Ok(OwnedLogicalSexp::try_from_scalar(*b)?.into()),
        serde_json::Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                // Never emit i32::MIN as R INTSXP because R interprets i32::MIN as NA_integer_.
                if i > i64::from(i32::MIN) && i <= i64::from(i32::MAX) {
                    Ok(OwnedIntegerSexp::try_from_scalar(i as i32)?.into())
                } else {
                    Ok(OwnedRealSexp::try_from_scalar(i as f64)?.into())
                }
            } else if let Some(u) = n.as_u64() {
                if let Ok(i) = i32::try_from(u) {
                    Ok(OwnedIntegerSexp::try_from_scalar(i)?.into())
                } else {
                    Ok(OwnedRealSexp::try_from_scalar(u as f64)?.into())
                }
            } else if let Some(f) = n.as_f64() {
                Ok(OwnedRealSexp::try_from_scalar(f)?.into())
            } else {
                Err(savvy::Error::new(
                    "NumericalInstability: non-representable JSON number in EvidenceReport",
                ))
            }
        }
        serde_json::Value::String(s) => Ok(OwnedStringSexp::try_from_scalar(s)?.into()),
        serde_json::Value::Array(items) => {
            let mut list = OwnedListSexp::new(items.len(), false)?;
            for (idx, item) in items.iter().enumerate() {
                list.set_value(idx, json_value_to_r(item)?)?;
            }
            Ok(list.into())
        }
        serde_json::Value::Object(map) => {
            let mut list = OwnedListSexp::new(map.len(), true)?;
            for (idx, (k, v)) in map.iter().enumerate() {
                list.set_name_and_value(idx, k, json_value_to_r(v)?)?;
            }
            Ok(list.into())
        }
    }
}

fn evidence_report_to_r(rep: &EvidenceReport) -> savvy::Result<Sexp> {
    let method_val = serde_json::to_value(&rep.method).map_err(|e| {
        savvy::Error::new(format!(
            "NumericalInstability: failed to serialize EvidenceReport method metadata: {e}"
        ))
    })?;
    let method_sexp = json_value_to_r(&method_val)?;

    let mut checks_list = OwnedListSexp::new(rep.verified_checks.len(), false)?;
    for (idx, chk) in rep.verified_checks.iter().enumerate() {
        let mut item = OwnedListSexp::new(3, true)?;
        item.set_name_and_value(0, "code", OwnedStringSexp::try_from_scalar(&chk.code)?)?;
        item.set_name_and_value(
            1,
            "outcome",
            OwnedStringSexp::try_from_scalar(check_outcome_str(chk.outcome))?,
        )?;
        item.set_name_and_value(2, "detail", OwnedStringSexp::try_from_scalar(&chk.detail)?)?;
        checks_list.set_value(idx, item)?;
    }

    let mut assumptions_list = OwnedListSexp::new(rep.unverified_assumptions.len(), false)?;
    for (idx, asm) in rep.unverified_assumptions.iter().enumerate() {
        let mut item = OwnedListSexp::new(3, true)?;
        item.set_name_and_value(0, "code", OwnedStringSexp::try_from_scalar(&asm.code)?)?;
        item.set_name_and_value(
            1,
            "domain_scope",
            OwnedStringSexp::try_from_scalar(&asm.domain_scope)?,
        )?;
        item.set_name_and_value(
            2,
            "statement",
            OwnedStringSexp::try_from_scalar(&asm.statement)?,
        )?;
        assumptions_list.set_value(idx, item)?;
    }

    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "schema_version",
        OwnedIntegerSexp::try_from_scalar(i32::try_from(rep.schema_version).unwrap_or(1))?,
    )?;
    out.set_name_and_value(1, "label", OwnedStringSexp::try_from_scalar(&rep.label)?)?;
    out.set_name_and_value(
        2,
        "paradigm",
        OwnedStringSexp::try_from_scalar(evidence_paradigm_str(rep.paradigm))?,
    )?;
    out.set_name_and_value(3, "estimate", OwnedRealSexp::try_from_scalar(rep.estimate)?)?;
    match rep.std_error_or_sd {
        Some(se) => {
            out.set_name_and_value(4, "std_error_or_sd", OwnedRealSexp::try_from_scalar(se)?)?
        }
        None => out.set_name_and_value(4, "std_error_or_sd", NullSexp)?,
    }
    match &rep.interval {
        Some(ci) => out.set_name_and_value(5, "interval", conf_int_to_r(ci)?)?,
        None => out.set_name_and_value(5, "interval", NullSexp)?,
    }
    out.set_name_and_value(6, "method", method_sexp)?;
    out.set_name_and_value(7, "verified_checks", checks_list)?;
    out.set_name_and_value(8, "unverified_assumptions", assumptions_list)?;
    out.set_name_and_value(
        9,
        "diagnostics",
        OwnedStringSexp::try_from_slice(&rep.diagnostics)?,
    )?;
    Ok(out.into())
}

fn evidence_report_to_json(rep: &EvidenceReport) -> savvy::Result<Sexp> {
    let json = serde_json::to_string(rep).map_err(|e| {
        savvy::Error::new(format!(
            "NumericalInstability: failed to serialize EvidenceReport to JSON: {e}"
        ))
    })?;
    Ok(OwnedStringSexp::try_from_scalar(&json)?.into())
}

fn inference_to_r(inf: Inference) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(16, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(inf.estimate)?)?;
    match inf.std_error {
        Some(se) => out.set_name_and_value(1, "std_error", OwnedRealSexp::try_from_scalar(se)?)?,
        None => out.set_name_and_value(1, "std_error", NullSexp)?,
    }
    match &inf.conf_int {
        Some(ci) => out.set_name_and_value(2, "conf_int", conf_int_to_r(ci)?)?,
        None => out.set_name_and_value(2, "conf_int", NullSexp)?,
    }
    match inf.half_width {
        Some(hw) => out.set_name_and_value(3, "half_width", OwnedRealSexp::try_from_scalar(hw)?)?,
        None => out.set_name_and_value(3, "half_width", NullSexp)?,
    }
    out.set_name_and_value(
        4,
        "ci_resolution_loss",
        OwnedLogicalSexp::try_from_scalar(inf.ci_resolution_loss)?,
    )?;
    match inf.statistic {
        Some(z) => out.set_name_and_value(5, "statistic", OwnedRealSexp::try_from_scalar(z)?)?,
        None => out.set_name_and_value(5, "statistic", NullSexp)?,
    }
    match inf.p_value {
        Some(p) => out.set_name_and_value(6, "p_value", OwnedRealSexp::try_from_scalar(p)?)?,
        None => out.set_name_and_value(6, "p_value", NullSexp)?,
    }
    match inf.log_p_value {
        Some(lp) => {
            out.set_name_and_value(7, "log_p_value", OwnedRealSexp::try_from_scalar(lp)?)?
        }
        None => out.set_name_and_value(7, "log_p_value", NullSexp)?,
    }
    out.set_name_and_value(
        8,
        "p_value_underflow",
        OwnedLogicalSexp::try_from_scalar(inf.p_value_underflow)?,
    )?;
    out.set_name_and_value(
        9,
        "status",
        OwnedStringSexp::try_from_scalar(status_str(inf.status))?,
    )?;
    out.set_name_and_value(10, "alpha", OwnedRealSexp::try_from_scalar(inf.alpha)?)?;
    out.set_name_and_value(11, "null", OwnedRealSexp::try_from_scalar(inf.null)?)?;
    out.set_name_and_value(
        12,
        "vcov",
        OwnedStringSexp::try_from_scalar(vcov_str(inf.vcov))?,
    )?;
    out.set_name_and_value(
        13,
        "reference_law",
        OwnedStringSexp::try_from_scalar(inf.reference_law)?,
    )?;
    out.set_name_and_value(
        14,
        "denominator_checks",
        denom_checks_to_r(&inf.denominator_checks)?,
    )?;
    out.set_name_and_value(
        15,
        "diagnostics",
        OwnedStringSexp::try_from_slice(&inf.diagnostics)?,
    )?;
    Ok(out.into())
}

fn inference_vec_to_r(results: Vec<Inference>, names: Option<&[String]>) -> savvy::Result<Sexp> {
    let use_names = names.filter(|ns| ns.len() == results.len());
    let mut list = OwnedListSexp::new(results.len(), use_names.is_some())?;
    for (idx, inf) in results.into_iter().enumerate() {
        let item = inference_to_r(inf)?;
        if let Some(ns) = use_names {
            let nm = ns.get(idx).map_or("", String::as_str);
            list.set_name_and_value(idx, nm, item)?;
        } else {
            list.set_value(idx, item)?;
        }
    }
    Ok(list.into())
}

fn explanation_to_r(exp: &Explanation) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(15, true)?;
    out.set_name_and_value(0, "label", OwnedStringSexp::try_from_scalar(&exp.label)?)?;
    out.set_name_and_value(1, "estimate", OwnedRealSexp::try_from_scalar(exp.estimate)?)?;
    out.set_name_and_value(
        2,
        "vcov",
        OwnedStringSexp::try_from_scalar(vcov_str(exp.vcov))?,
    )?;
    out.set_name_and_value(3, "alpha", OwnedRealSexp::try_from_scalar(exp.alpha)?)?;
    out.set_name_and_value(4, "null", OwnedRealSexp::try_from_scalar(exp.null)?)?;
    out.set_name_and_value(5, "leaves", leaves_to_r(&exp.leaves)?)?;
    out.set_name_and_value(
        6,
        "n_root",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(exp.n_root))?,
    )?;
    out.set_name_and_value(
        7,
        "union_support_len",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(exp.union_support_len))?,
    )?;
    match exp.union_active_clusters {
        Some(g) => out.set_name_and_value(
            8,
            "union_active_clusters",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(g))?,
        )?,
        None => out.set_name_and_value(8, "union_active_clusters", NullSexp)?,
    }
    out.set_name_and_value(
        9,
        "correction_policy",
        OwnedStringSexp::try_from_scalar(exp.correction_policy)?,
    )?;
    out.set_name_and_value(
        10,
        "reference_law",
        OwnedStringSexp::try_from_scalar(exp.reference_law)?,
    )?;
    out.set_name_and_value(
        11,
        "denominator_checks",
        denom_checks_to_r(&exp.denominator_checks)?,
    )?;
    out.set_name_and_value(
        12,
        "checked_inputs",
        OwnedStringSexp::try_from_slice(&exp.checked_inputs)?,
    )?;
    out.set_name_and_value(
        13,
        "assumptions",
        OwnedStringSexp::try_from_slice(&exp.assumptions)?,
    )?;
    out.set_name_and_value(
        14,
        "diagnostics",
        OwnedStringSexp::try_from_slice(&exp.diagnostics)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// Savvy ExternalPtr handles
// ============================================================================

#[savvy]
pub(crate) struct InferSampleHandle {
    pub(crate) root: Sample,
    pub(crate) rows: Rows,
}

#[savvy]
pub(crate) struct InferEstimateHandle {
    pub(crate) inner: Estimate,
}

#[savvy]
pub(crate) struct InferEstimateVecHandle {
    pub(crate) inner: EstimateVec,
}

#[savvy]
struct InferEstimateVecBuilderHandle {
    items: Vec<Estimate>,
}

#[savvy]
struct InferEstimateVecListBuilderHandle {
    items: Vec<EstimateVec>,
}

#[savvy]
struct InferCompareBuilderHandle {
    requests: Vec<InferenceRequest>,
    bootstrap: Option<(BootstrapEstimate, BootstrapCiMethod)>,
    posterior: Option<(PosteriorEstimate, PosteriorIntervalKind)>,
}

#[savvy]
struct InferRubinMultivarHandle {
    inner: RubinMultivarResult,
}

#[savvy]
struct InferExplanationHandle {
    inner: Explanation,
}

#[savvy]
struct InferOlsStageHandle {
    inner: OlsStage,
}

#[savvy]
struct InferLogitStageHandle {
    inner: LogitStage,
}

#[savvy]
struct InferGeneratedColumnHandle {
    inner: GeneratedColumn,
}

#[savvy]
struct InferResamplingPlanHandle {
    inner: ResamplingPlan,
}

#[savvy]
struct InferBootstrapEstimateHandle {
    inner: BootstrapEstimate,
    label: String,
}

#[savvy]
struct InferBootstrapJointEstimateHandle {
    inner: BootstrapJointEstimate,
}

#[savvy]
struct InferPreparedFeOlsHandle {
    inner: PreparedFeOls,
    rows: Rows,
}

#[savvy]
struct InferEstimateBatchHandle {
    items: Vec<Estimate>,
}

#[savvy]
struct InferPosteriorEstimateHandle {
    inner: PosteriorEstimate,
}

enum OwnedDesignCol {
    Fixed(Vec<f64>),
    Generated(GeneratedColumn),
}

#[savvy]
struct InferDesignColumnsHandle {
    cols: Vec<OwnedDesignCol>,
}

#[savvy]
impl InferSampleHandle {
    fn new_from_table(
        data: ListSexp,
        unit_col: &str,
        cluster_col: Option<&str>,
        time_col: Option<&str>,
        second_cluster_col: Option<&str>,
    ) -> savvy::Result<Self> {
        let id_sexp = find_column_sexp(&data, unit_col)?;
        let ids = extract_strict_i64_ids(id_sexp, unit_col)?;
        validate_r_table_shape(&data, ids.len())?;
        let clusters = match cluster_col {
            Some(ccol) => {
                let c_sexp = find_column_sexp(&data, ccol)?;
                Some(extract_strict_i64_ids(c_sexp, ccol)?)
            }
            None => None,
        };
        let second_clusters = match second_cluster_col {
            Some(scol) => {
                let s_sexp = find_column_sexp(&data, scol)?;
                Some(extract_strict_i64_ids(s_sexp, scol)?)
            }
            None => None,
        };
        let times = match time_col {
            Some(tcol) => {
                let t_sexp = find_column_sexp(&data, tcol)?;
                Some(extract_strict_i64_ids(t_sexp, tcol)?)
            }
            None => None,
        };
        let s = Sample::new(&ids, clusters.as_deref()).map_err(so_err)?;
        let s = match second_clusters.as_deref() {
            Some(c2) => s.with_second_cluster(c2).map_err(so_err)?,
            None => s,
        };
        let root = match times.as_deref() {
            Some(ts) => s.with_time_axis(ts).map_err(so_err)?,
            None => s,
        };
        let rows = root.rows();
        Ok(Self { root, rows })
    }

    fn new_from_ids(
        unit_ids: Sexp,
        cluster_ids: Option<Sexp>,
        time_ids: Option<Sexp>,
        second_cluster_ids: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let ids = extract_strict_i64_ids(unit_ids, "unit")?;
        let clusters = match cluster_ids {
            Some(sexp) if !sexp.is_null() => Some(extract_strict_i64_ids(sexp, "cluster")?),
            _ => None,
        };
        let second_clusters = match second_cluster_ids {
            Some(sexp) if !sexp.is_null() => Some(extract_strict_i64_ids(sexp, "second_cluster")?),
            _ => None,
        };
        let times = match time_ids {
            Some(sexp) if !sexp.is_null() => Some(extract_strict_i64_ids(sexp, "time")?),
            _ => None,
        };
        let s = Sample::new(&ids, clusters.as_deref()).map_err(so_err)?;
        let s = match second_clusters.as_deref() {
            Some(c2) => s.with_second_cluster(c2).map_err(so_err)?,
            None => s,
        };
        let root = match times.as_deref() {
            Some(ts) => s.with_time_axis(ts).map_err(so_err)?,
            None => s,
        };
        let rows = root.rows();
        Ok(Self { root, rows })
    }

    fn has_second_cluster(&self) -> savvy::Result<Sexp> {
        scalar_bool(self.root.has_second_cluster())
    }

    fn n_second_clusters(&self) -> savvy::Result<Sexp> {
        match self.root.n_second_clusters() {
            Some(g) => Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(g))?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn verify_table_ids(&self, data: ListSexp, unit_col: &str) -> savvy::Result<Sexp> {
        let _ = verify_r_table_ids(&self.rows, &data, unit_col)?;
        scalar_bool(true)
    }

    fn select_ids(&self, unit_ids: Sexp) -> savvy::Result<Self> {
        let ids = extract_strict_i64_ids(unit_ids, "ids")?;
        let rows = self.root.select(&ids).map_err(so_err)?;
        Ok(Self {
            root: self.root.clone(),
            rows,
        })
    }

    fn filter_mask(&self, mask: Sexp) -> savvy::Result<Self> {
        let bools = extract_strict_logical_mask(mask, "mask")?;
        let rows = self.rows.filter(&bools).map_err(so_err)?;
        Ok(Self {
            root: self.root.clone(),
            rows,
        })
    }

    fn ols_formula(
        &self,
        data: ListSexp,
        unit_col: &str,
        formula: &str,
        term: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferEstimateHandle> {
        let (active_rows, projected) =
            project_formula_table(&self.rows, &data, unit_col, formula, where_col, where_mask)?;
        let est = OlsModel::estimate_formula(&active_rows, &projected.as_view(), formula, term)
            .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn ols_xy(
        &self,
        x: RealSexp,
        y: RealSexp,
        term_index: i32,
    ) -> savvy::Result<InferEstimateHandle> {
        let col_idx = parse_1based_index(term_index, "term_index")?;
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let est = OlsModel::estimate(&self.rows, x_ref, y_slice, col_idx).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn fit_ols_formula(
        &self,
        data: ListSexp,
        unit_col: &str,
        formula: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferOlsStageHandle> {
        let (active_rows, projected) =
            project_formula_table(&self.rows, &data, unit_col, formula, where_col, where_mask)?;
        let stage = OlsModel::fit_stage_formula(&active_rows, &projected.as_view(), formula)
            .map_err(so_err)?;
        Ok(InferOlsStageHandle { inner: stage })
    }

    fn fit_ols_xy(
        &self,
        x: RealSexp,
        y: RealSexp,
        label: &str,
    ) -> savvy::Result<InferOlsStageHandle> {
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let stage = OlsModel::fit_stage(&self.rows, x_ref, y_slice, label).map_err(so_err)?;
        Ok(InferOlsStageHandle { inner: stage })
    }

    fn fit_logit_formula(
        &self,
        data: ListSexp,
        unit_col: &str,
        formula: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferLogitStageHandle> {
        let (active_rows, projected) =
            project_formula_table(&self.rows, &data, unit_col, formula, where_col, where_mask)?;
        let stage = LogitModel::fit_stage_formula(&active_rows, &projected.as_view(), formula)
            .map_err(so_err)?;
        Ok(InferLogitStageHandle { inner: stage })
    }

    fn fit_logit_xy(
        &self,
        x: RealSexp,
        y: RealSexp,
        label: &str,
    ) -> savvy::Result<InferLogitStageHandle> {
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let stage = LogitModel::fit_stage(&self.rows, x_ref, y_slice, label).map_err(so_err)?;
        Ok(InferLogitStageHandle { inner: stage })
    }

    fn residual_mean_column(
        &self,
        predicted: &InferGeneratedColumnHandle,
        data: ListSexp,
        unit_col: &str,
        column: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferEstimateHandle> {
        let full_len = self.rows.len();
        let unit_ids = verify_r_table_ids(&self.rows, &data, unit_col)?;
        let mask_opt = resolve_where_mask(&data, full_len, where_col, where_mask)?;
        let (active_rows, kept_local, _) =
            apply_verified_where(&self.rows, unit_col, &unit_ids, mask_opt)?;

        if !predicted.inner.rows().same_selection(&active_rows) {
            return Err(savvy::Error::new(
                "InvalidInput: predicted GeneratedColumn row selection or order does not match Sample selection",
            ));
        }

        let col_sexp = find_column_sexp(&data, column)?;
        let active_vals =
            extract_projected_numeric_raise(col_sexp, column, full_len, kept_local.as_deref())?;
        let mut projected = Table::new();
        projected
            .insert(column.to_owned(), OwnedColumn::F64(active_vals))
            .map_err(so_err)?;
        let est =
            residual_mean_table(&predicted.inner, &projected.as_view(), column).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn ols_columns(
        &self,
        columns: &InferDesignColumnsHandle,
        y: RealSexp,
        term_index: i32,
        label: &str,
    ) -> savvy::Result<InferEstimateHandle> {
        let col_idx = parse_1based_index(term_index, "term_index")?;
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let mut design_cols = Vec::with_capacity(columns.cols.len());
        for col in &columns.cols {
            match col {
                OwnedDesignCol::Fixed(vals) => {
                    design_cols.push(DesignColumn::Fixed(vals.as_slice()));
                }
                OwnedDesignCol::Generated(gen_col) => {
                    design_cols.push(DesignColumn::Generated(gen_col));
                }
            }
        }
        let est = OlsModel::estimate_columns(&self.rows, &design_cols, y_slice, col_idx, label)
            .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn mean_column(
        &self,
        data: ListSexp,
        unit_col: &str,
        column: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferEstimateHandle> {
        let full_len = self.rows.len();
        let unit_ids = verify_r_table_ids(&self.rows, &data, unit_col)?;
        let mask_opt = resolve_where_mask(&data, full_len, where_col, where_mask)?;
        let (active_rows, kept_local, _) =
            apply_verified_where(&self.rows, unit_col, &unit_ids, mask_opt)?;

        let col_sexp = find_column_sexp(&data, column)?;
        let active_vals =
            extract_projected_numeric_raise(col_sexp, column, full_len, kept_local.as_deref())?;
        let est = mean_estimate(&active_rows, &active_vals).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn mean_values(&self, y: RealSexp) -> savvy::Result<InferEstimateHandle> {
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let est = mean_estimate(&self.rows, y_slice).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn weighted_mean_values(
        &self,
        y: RealSexp,
        missing: &str,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<InferEstimateHandle> {
        let policy = parse_missing_policy(missing)?;
        reject_unsupported_s3_class(y.get_attrib("class")?, "y", false)?;
        if let Some(ref w) = weights {
            reject_unsupported_s3_class(w.get_attrib("class")?, "weights", false)?;
        }
        let y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let est =
            weighted_mean_estimate(&self.rows, &y_vec, &typed_weights, policy).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn from_contributions(
        &self,
        value: f64,
        signed: RealSexp,
        label: &str,
    ) -> savvy::Result<InferEstimateHandle> {
        let val = validate_not_na_real(value, "value")?;
        let signed_slice = validate_unclassed_real_vec(&signed, "signed")?;
        let est =
            Estimate::from_contributions(&self.rows, val, signed_slice, label).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn n_root(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.rows.n_root()))?.into())
    }

    fn n_selected(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.rows.len()))?.into())
    }

    fn has_clusters(&self) -> savvy::Result<Sexp> {
        scalar_bool(self.rows.root_n_clusters().is_some())
    }

    fn has_time_axis(&self) -> savvy::Result<Sexp> {
        scalar_bool(self.root.time_axis().is_some())
    }

    fn n_clusters(&self) -> savvy::Result<Sexp> {
        match self.rows.root_n_clusters() {
            Some(g) => Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(g))?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn resampling_plan(
        &self,
        scheme: &str,
        n_replicates: Sexp,
        seed: Sexp,
        block_length: Option<Sexp>,
        avg_block_len: Option<Sexp>,
    ) -> savvy::Result<InferResamplingPlanHandle> {
        let parsed_scheme = parse_resampling_scheme(scheme, block_length, avg_block_len)?;
        let n_rep = extract_strict_nonneg_usize_sexp(n_replicates, "n_replicates")?;
        let seed_u64 = extract_strict_nonneg_u64_sexp(seed, "seed")?;
        let plan = match parsed_scheme {
            ResamplingScheme::PanelTimeBlock(kind) => {
                ResamplingPlan::panel_time_block(&self.rows, kind, n_rep, seed_u64)
            }
            other => ResamplingPlan::new(&self.rows, other, n_rep, seed_u64),
        }
        .map_err(so_err)?;
        Ok(InferResamplingPlanHandle { inner: plan })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes canonical DoubleML PLR parameters"
    )]
    fn dml_plr(
        &self,
        y: RealSexp,
        d: RealSexp,
        x: RealSexp,
        target_col: i32,
        ml_l: &str,
        ml_m: &str,
        score: &str,
        n_folds: Sexp,
        seed: Sexp,
    ) -> savvy::Result<InferEstimateHandle> {
        let col_idx = parse_1based_index(target_col, "target_col")?;
        let ys = validate_unclassed_real_vec(&y, "y")?;
        reject_unsupported_s3_class(d.get_attrib("class")?, "d", false)?;
        let d_ref = real_matrix_as_mat_ref(&d, "d")?;
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let n_folds_u = extract_strict_nonneg_usize_sexp(n_folds, "n_folds")?;
        let seed_u64 = extract_strict_nonneg_u64_sexp(seed, "seed")?;
        let l_reg = parse_regressor_factory(ml_l, seed_u64)?;
        let m_reg = parse_regressor_factory(ml_m, seed_u64)?;
        let score_kind = parse_plr_score(score)?;
        let cfg = DmlConfig {
            n_folds: n_folds_u,
            n_rep: 1,
            seed: seed_u64,
            ..DmlConfig::default()
        };
        let est = DmlPlr::estimate(
            &self.rows,
            ys,
            d_ref,
            x_ref,
            col_idx,
            l_reg.as_ref(),
            m_reg.as_ref(),
            score_kind,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes canonical DoubleML IRM parameters"
    )]
    fn dml_irm(
        &self,
        y: RealSexp,
        d: RealSexp,
        x: RealSexp,
        ml_g: &str,
        ml_m: &str,
        score: &str,
        trim: f64,
        n_folds: Sexp,
        seed: Sexp,
    ) -> savvy::Result<InferEstimateHandle> {
        let ys = validate_unclassed_real_vec(&y, "y")?;
        let ds = validate_unclassed_real_vec(&d, "d")?;
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let trim_val = validate_not_na_real(trim, "trim")?;
        let n_folds_u = extract_strict_nonneg_usize_sexp(n_folds, "n_folds")?;
        let seed_u64 = extract_strict_nonneg_u64_sexp(seed, "seed")?;
        let g_reg = parse_regressor_factory(ml_g, seed_u64)?;
        let m_clf = parse_classifier_factory(ml_m, seed_u64)?;
        let score_kind = parse_irm_score(score)?;
        let cfg = DmlConfig {
            n_folds: n_folds_u,
            n_rep: 1,
            propensity_clip: trim_val,
            seed: seed_u64,
            ..DmlConfig::default()
        };
        let est = DmlIrm::estimate(
            &self.rows,
            ys,
            ds,
            x_ref,
            g_reg.as_ref(),
            m_clf.as_ref(),
            score_kind,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes table source and HDFE configuration options"
    )]
    fn fe_ols_formula(
        &self,
        data: ListSexp,
        unit_col: &str,
        formula: &str,
        term: &str,
        drop_singletons: bool,
        hdfe_tol: f64,
        hdfe_max_iter: Sexp,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<InferEstimateHandle> {
        let base_nrows = self.rows.len();
        let w_full = match weights {
            Some(ref w) => {
                let s = validate_unclassed_real_vec(w, "weights")?;
                if s.len() != base_nrows {
                    return Err(so_err(SoError::DimensionMismatch {
                        context: "Sample::fe_ols weights".to_owned(),
                        expected: base_nrows,
                        actual: s.len(),
                    }));
                }
                Some(s.to_vec())
            }
            None => None,
        };
        let tol_val = validate_not_na_real(hdfe_tol, "hdfe_tol")?;
        let max_iter_u = extract_strict_nonneg_usize_sexp(hdfe_max_iter, "hdfe_max_iter")?;
        let (active_rows, projected, kept_local_opt) = project_formula_table_with_extras(
            &self.rows,
            &data,
            unit_col,
            formula,
            &[],
            where_col,
            where_mask,
        )?;
        let w_active = match (w_full, kept_local_opt.as_deref()) {
            (Some(w), Some(kept)) => {
                let mut sub = Vec::with_capacity(kept.len());
                for &i in kept {
                    let &v = w.get(i).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: weight index {} out of bounds for length {}",
                            i + 1,
                            w.len()
                        ))
                    })?;
                    sub.push(v);
                }
                Some(sub)
            }
            (w, _) => w,
        };
        let cfg = FeOlsConfig {
            weights: w_active.map_or(so_core::Weights::Uniform, so_core::Weights::Analytic),
            drop_singletons,
            hdfe_tol: tol_val,
            hdfe_max_iter: max_iter_u,
            ..FeOlsConfig::default()
        };
        let est = FeOlsModel::estimate_formula(
            &active_rows,
            formula,
            &projected.as_view(),
            unit_col,
            term,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes HDFE array arguments and configuration options"
    )]
    fn fe_ols_xy(
        &self,
        y: RealSexp,
        x: RealSexp,
        fe_groups: ListSexp,
        target_col: i32,
        drop_singletons: bool,
        hdfe_tol: f64,
        hdfe_max_iter: Sexp,
        weights: Option<RealSexp>,
    ) -> savvy::Result<InferEstimateHandle> {
        let col_idx = parse_1based_index(target_col, "target_col")?;
        let ys = validate_unclassed_real_vec(&y, "y")?;
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let mut fe_vecs: Vec<Vec<usize>> = Vec::with_capacity(fe_groups.len());
        for (idx, (_, sexp)) in fe_groups.iter().enumerate() {
            fe_vecs.push(extract_group_ids(
                sexp,
                &format!("fe_groups[[{}]]", idx + 1),
            )?);
        }
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let w_vec = match weights {
            Some(ref w) => Some(validate_unclassed_real_vec(w, "weights")?.to_vec()),
            None => None,
        };
        let tol_val = validate_not_na_real(hdfe_tol, "hdfe_tol")?;
        let max_iter_u = extract_strict_nonneg_usize_sexp(hdfe_max_iter, "hdfe_max_iter")?;
        let cfg = FeOlsConfig {
            weights: w_vec.map_or(so_core::Weights::Uniform, so_core::Weights::Analytic),
            drop_singletons,
            hdfe_tol: tol_val,
            hdfe_max_iter: max_iter_u,
            ..FeOlsConfig::default()
        };
        let est =
            FeOlsModel::estimate(&self.rows, ys, x_ref, &fe_refs, col_idx, &cfg).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes PreparedFeOls HDFE array arguments and configuration options"
    )]
    fn prepare_fe_ols_xy(
        &self,
        x: RealSexp,
        drop_singletons: bool,
        hdfe_tol: f64,
        hdfe_max_iter: Sexp,
        fe_groups: Option<ListSexp>,
        weights: Option<RealSexp>,
    ) -> savvy::Result<InferPreparedFeOlsHandle> {
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        if x_ref.nrows() != self.rows.len() {
            return Err(so_err(SoError::DimensionMismatch {
                context: "Sample::prepare_fe_ols_xy rows vs x".to_owned(),
                expected: self.rows.len(),
                actual: x_ref.nrows(),
            }));
        }
        let mut fe_vecs: Vec<Vec<usize>> = Vec::new();
        if let Some(ref list) = fe_groups {
            fe_vecs.reserve(list.len());
            for (idx, (_, sexp)) in list.iter().enumerate() {
                fe_vecs.push(extract_group_ids(
                    sexp,
                    &format!("fe_groups[[{}]]", idx + 1),
                )?);
            }
        }
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let w_vec = match weights {
            Some(ref w) => Some(validate_unclassed_real_vec(w, "weights")?.to_vec()),
            None => None,
        };
        let tol_val = validate_not_na_real(hdfe_tol, "hdfe_tol")?;
        let max_iter_u = extract_strict_nonneg_usize_sexp(hdfe_max_iter, "hdfe_max_iter")?;
        let cfg = FeOlsConfig {
            weights: w_vec.map_or(so_core::Weights::Uniform, so_core::Weights::Analytic),
            drop_singletons,
            hdfe_tol: tol_val,
            hdfe_max_iter: max_iter_u,
            ..FeOlsConfig::default()
        };
        let inner = FeOlsModel::prepare(x_ref, &fe_refs, &cfg).map_err(so_err)?;
        Ok(InferPreparedFeOlsHandle {
            inner,
            rows: self.rows.clone(),
        })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes survival arrays and Cox configuration options"
    )]
    fn cox_ph_xy(
        &self,
        time: RealSexp,
        event: Sexp,
        x: RealSexp,
        target_col: i32,
        ties: &str,
        max_iter: Sexp,
        tol: f64,
        strata: Option<Sexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<InferEstimateHandle> {
        let col_idx = parse_1based_index(target_col, "target_col")?;
        let ts = validate_unclassed_real_vec(&time, "time")?;
        let ev = validate_bool_event_sexp(event, "event")?;
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let tie_method = parse_tie_method(ties)?;
        let strata_vec = match strata {
            Some(s) if !s.is_null() => Some(extract_group_ids(s, "strata")?),
            _ => None,
        };
        let w_vec = match weights {
            Some(ref w) => Some(validate_unclassed_real_vec(w, "weights")?.to_vec()),
            None => None,
        };
        let typed_weights = parse_weights(w_vec, weight_type)?;
        let max_iter_u = extract_strict_nonneg_usize_sexp(max_iter, "max_iter")?;
        let tol_val = validate_not_na_real(tol, "tol")?;
        let cfg = CoxConfig {
            tie_method,
            strata: strata_vec,
            weights: typed_weights,
            max_iter: max_iter_u,
            tol: tol_val,
            ..CoxConfig::default()
        };
        let est =
            CoxPhModel::estimate(&self.rows, x_ref, ts, &ev, col_idx, &cfg).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes formula, survival columns, table source, and Cox options"
    )]
    fn cox_ph_formula(
        &self,
        data: ListSexp,
        unit_col: &str,
        formula: &str,
        duration_col: &str,
        event_col: &str,
        term: &str,
        ties: &str,
        max_iter: Sexp,
        tol: f64,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
        strata: Option<Sexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<InferEstimateHandle> {
        let base_nrows = self.rows.len();
        let tie_method = parse_tie_method(ties)?;
        let strata_full = match strata {
            Some(s) if !s.is_null() => {
                let sv = extract_group_ids(s, "strata")?;
                if sv.len() != base_nrows {
                    return Err(so_err(SoError::DimensionMismatch {
                        context: "Sample::cox_ph_formula strata".to_owned(),
                        expected: base_nrows,
                        actual: sv.len(),
                    }));
                }
                Some(sv)
            }
            _ => None,
        };
        let w_full = match weights {
            Some(ref w) => {
                let s = validate_unclassed_real_vec(w, "weights")?;
                if s.len() != base_nrows {
                    return Err(so_err(SoError::DimensionMismatch {
                        context: "Sample::cox_ph_formula weights".to_owned(),
                        expected: base_nrows,
                        actual: s.len(),
                    }));
                }
                Some(s.to_vec())
            }
            None => None,
        };
        let max_iter_u = extract_strict_nonneg_usize_sexp(max_iter, "max_iter")?;
        let tol_val = validate_not_na_real(tol, "tol")?;
        let normalized = if formula.contains('~') {
            formula.to_owned()
        } else {
            format!("~ {formula}")
        };
        let (active_rows, projected, kept_local_opt) = project_formula_table_with_extras(
            &self.rows,
            &data,
            unit_col,
            &normalized,
            &[duration_col, event_col],
            where_col,
            where_mask,
        )?;
        let strata_active = match (strata_full, kept_local_opt.as_deref()) {
            (Some(sv), Some(kept)) => {
                let mut sub = Vec::with_capacity(kept.len());
                for &i in kept {
                    let &v = sv.get(i).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: strata index {} out of bounds for length {}",
                            i + 1,
                            sv.len()
                        ))
                    })?;
                    sub.push(v);
                }
                Some(sub)
            }
            (sv, _) => sv,
        };
        let w_active = match (w_full, kept_local_opt.as_deref()) {
            (Some(w), Some(kept)) => {
                let mut sub = Vec::with_capacity(kept.len());
                for &i in kept {
                    let &v = w.get(i).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "InvalidInput: weight index {} out of bounds for length {}",
                            i + 1,
                            w.len()
                        ))
                    })?;
                    sub.push(v);
                }
                Some(sub)
            }
            (w, _) => w,
        };
        let typed_weights = parse_weights(w_active, weight_type)?;
        let cfg = CoxConfig {
            tie_method,
            strata: strata_active,
            weights: typed_weights,
            max_iter: max_iter_u,
            tol: tol_val,
            ..CoxConfig::default()
        };
        let est = CoxPhModel::estimate_formula(
            &active_rows,
            formula,
            &projected.as_view(),
            unit_col,
            duration_col,
            event_col,
            term,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim exposes counting-process survival arrays and Cox options"
    )]
    fn cox_time_varying(
        &self,
        start: RealSexp,
        stop: RealSexp,
        event: Sexp,
        x: RealSexp,
        subject_ids: Sexp,
        target_col: i32,
        ties: &str,
        max_iter: Sexp,
        tol: f64,
        strata: Option<Sexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<InferEstimateHandle> {
        let col_idx = parse_1based_index(target_col, "target_col")?;
        let ss = validate_unclassed_real_vec(&start, "start")?;
        let es = validate_unclassed_real_vec(&stop, "stop")?;
        let ev = validate_bool_event_sexp(event, "event")?;
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let subj_ids = extract_strict_i64_ids(subject_ids, "subject_ids")?;
        let tie_method = parse_tie_method(ties)?;
        let strata_vec = match strata {
            Some(s) if !s.is_null() => Some(extract_group_ids(s, "strata")?),
            _ => None,
        };
        let w_vec = match weights {
            Some(ref w) => Some(validate_unclassed_real_vec(w, "weights")?.to_vec()),
            None => None,
        };
        let typed_weights = parse_weights(w_vec, weight_type)?;
        let max_iter_u = extract_strict_nonneg_usize_sexp(max_iter, "max_iter")?;
        let tol_val = validate_not_na_real(tol, "tol")?;
        let cfg = CoxConfig {
            tie_method,
            strata: strata_vec,
            weights: typed_weights,
            max_iter: max_iter_u,
            tol: tol_val,
            ..CoxConfig::default()
        };
        let est =
            CoxTimeVarying::estimate(&self.rows, x_ref, ss, es, &ev, &subj_ids, col_idx, &cfg)
                .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }
}

#[savvy]
impl InferEstimateHandle {
    fn value(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.value())?.into())
    }

    fn label(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.label())?.into())
    }

    fn n_root(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_root()))?.into())
    }

    fn support_len(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.support_len()))?.into())
    }

    fn active_clusters(&self) -> savvy::Result<Sexp> {
        match self.inner.active_clusters() {
            Some(g) => Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(g))?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn leaves(&self) -> savvy::Result<Sexp> {
        let leaf_vec: Vec<LeafInfo> = self.inner.leaves().cloned().collect();
        leaves_to_r(&leaf_vec)
    }

    fn same_identity(&self, other: &InferEstimateHandle) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.same_identity(&other.inner))
    }

    fn with_cr0_restriction(&self, reason: &str, effective_clusters: i32) -> savvy::Result<Self> {
        if is_r_na_int(effective_clusters) || effective_clusters < 0 {
            return Err(savvy::Error::new(format!(
                "`effective_clusters` must be a non-negative integer, got {effective_clusters}"
            )));
        }
        let k = usize::try_from(effective_clusters).map_err(|_| {
            savvy::Error::new(format!(
                "`effective_clusters` must be a non-negative integer, got {effective_clusters}"
            ))
        })?;
        let inner = self.inner.with_cr0_restriction(reason, k).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn with_cr0_numerical_uncertainty(&self, reason: &str) -> savvy::Result<Self> {
        let inner = self
            .inner
            .with_cr0_numerical_uncertainty(reason)
            .map_err(so_err)?;
        Ok(Self { inner })
    }

    fn neg(&self) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_neg().map_err(so_err)?,
        })
    }

    fn add(&self, rhs: &InferEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_add(&rhs.inner).map_err(so_err)?,
        })
    }

    fn sub(&self, rhs: &InferEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_sub(&rhs.inner).map_err(so_err)?,
        })
    }

    fn mul(&self, rhs: &InferEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_mul(&rhs.inner).map_err(so_err)?,
        })
    }

    fn div(&self, rhs: &InferEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_div(&rhs.inner).map_err(so_err)?,
        })
    }

    fn add_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.try_add_const(kv).map_err(so_err)?,
        })
    }

    fn sub_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.try_sub_const(kv).map_err(so_err)?,
        })
    }

    fn rsub_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.try_rsub_const(kv).map_err(so_err)?,
        })
    }

    fn mul_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.try_mul_const(kv).map_err(so_err)?,
        })
    }

    fn div_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.try_div_const(kv).map_err(so_err)?,
        })
    }

    fn rdiv_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.try_rdiv_const(kv).map_err(so_err)?,
        })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn infer(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let out = self.inner.infer(&req).map_err(so_err)?;
        inference_to_r(out)
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn explain(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<InferExplanationHandle> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let out = self.inner.explain(&req).map_err(so_err)?;
        Ok(InferExplanationHandle { inner: out })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn evidence_list(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let rep = self.inner.evidence(&req).map_err(so_err)?;
        evidence_report_to_r(&rep)
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn evidence_json(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let rep = self.inner.evidence(&req).map_err(so_err)?;
        evidence_report_to_json(&rep)
    }
}

#[savvy]
impl InferExplanationHandle {
    fn to_r(&self) -> savvy::Result<Sexp> {
        explanation_to_r(&self.inner)
    }

    fn evidence_list(&self) -> savvy::Result<Sexp> {
        let rep = self.inner.to_evidence_report();
        evidence_report_to_r(&rep)
    }

    fn evidence_json(&self) -> savvy::Result<Sexp> {
        let rep = self.inner.to_evidence_report();
        evidence_report_to_json(&rep)
    }
}

#[savvy]
impl InferOlsStageHandle {
    fn label(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.label())?.into())
    }

    fn n_root(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rows().n_root()))?.into())
    }

    fn n_selected(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rows().len()))?.into())
    }

    fn n_features(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_features()))?.into())
    }

    fn coefficients(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.inner.coefficients())?.into())
    }

    fn predictor_columns(&self) -> savvy::Result<Sexp> {
        match self.inner.predictor_columns() {
            Some(cols) => Ok(OwnedStringSexp::try_from_slice(&cols)?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn same_stage(&self, other: &InferOlsStageHandle) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.same_stage(&other.inner))
    }

    fn predict(
        &self,
        sample: &InferSampleHandle,
        x: RealSexp,
    ) -> savvy::Result<InferGeneratedColumnHandle> {
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let col = self.inner.predict(&sample.rows, x_ref).map_err(so_err)?;
        Ok(InferGeneratedColumnHandle { inner: col })
    }

    fn predict_table(
        &self,
        sample: &InferSampleHandle,
        data: ListSexp,
        unit_col: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferGeneratedColumnHandle> {
        let (active_rows, projected) = project_predictor_table(
            &sample.rows,
            &data,
            unit_col,
            self.inner.predictor_columns(),
            where_col,
            where_mask,
        )?;
        let col = self
            .inner
            .predict_table(&active_rows, &projected.as_view())
            .map_err(so_err)?;
        Ok(InferGeneratedColumnHandle { inner: col })
    }

    fn estimate_coef(&self, col_index: i32) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(col_index, "col_index")?;
        let est = self.inner.estimate_coef(idx).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn estimate_term(&self, term: &str) -> savvy::Result<InferEstimateHandle> {
        let est = self.inner.estimate_term(term).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn estimate_contrast(&self, contrast: RealSexp) -> savvy::Result<InferEstimateHandle> {
        let c_slice = validate_unclassed_real_vec(&contrast, "contrast")?;
        let est = self.inner.estimate_contrast(c_slice).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn infer_contrasts(
        &self,
        contrasts: RealSexp,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        reject_unsupported_s3_class(contrasts.get_attrib("class")?, "contrasts", false)?;
        let c_ref = real_matrix_as_mat_ref(&contrasts, "contrasts")?;
        let out = self.inner.infer_contrasts(c_ref, &req).map_err(so_err)?;
        inference_vec_to_r(out, None)
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn infer_coefs(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let out = self.inner.infer_coefs(&req).map_err(so_err)?;
        let names = stage_coef_names(self.inner.predictor_columns(), self.inner.n_features());
        inference_vec_to_r(out, names.as_deref())
    }
}

#[savvy]
impl InferLogitStageHandle {
    fn label(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.label())?.into())
    }

    fn n_root(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rows().n_root()))?.into())
    }

    fn n_selected(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rows().len()))?.into())
    }

    fn n_features(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_features()))?.into())
    }

    fn coefficients(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.inner.coefficients())?.into())
    }

    fn predictor_columns(&self) -> savvy::Result<Sexp> {
        match self.inner.predictor_columns() {
            Some(cols) => Ok(OwnedStringSexp::try_from_slice(&cols)?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn same_stage(&self, other: &InferLogitStageHandle) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.same_stage(&other.inner))
    }

    fn predict(
        &self,
        sample: &InferSampleHandle,
        x: RealSexp,
    ) -> savvy::Result<InferGeneratedColumnHandle> {
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let col = self.inner.predict(&sample.rows, x_ref).map_err(so_err)?;
        Ok(InferGeneratedColumnHandle { inner: col })
    }

    fn predict_table(
        &self,
        sample: &InferSampleHandle,
        data: ListSexp,
        unit_col: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferGeneratedColumnHandle> {
        let (active_rows, projected) = project_predictor_table(
            &sample.rows,
            &data,
            unit_col,
            self.inner.predictor_columns(),
            where_col,
            where_mask,
        )?;
        let col = self
            .inner
            .predict_table(&active_rows, &projected.as_view())
            .map_err(so_err)?;
        Ok(InferGeneratedColumnHandle { inner: col })
    }

    fn estimate_coef(&self, col_index: i32) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(col_index, "col_index")?;
        let est = self.inner.estimate_coef(idx).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn estimate_term(&self, term: &str) -> savvy::Result<InferEstimateHandle> {
        let est = self.inner.estimate_term(term).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn estimate_contrast(&self, contrast: RealSexp) -> savvy::Result<InferEstimateHandle> {
        let c_slice = validate_unclassed_real_vec(&contrast, "contrast")?;
        let est = self.inner.estimate_contrast(c_slice).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn infer_contrasts(
        &self,
        contrasts: RealSexp,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        reject_unsupported_s3_class(contrasts.get_attrib("class")?, "contrasts", false)?;
        let c_ref = real_matrix_as_mat_ref(&contrasts, "contrasts")?;
        let out = self.inner.infer_contrasts(c_ref, &req).map_err(so_err)?;
        inference_vec_to_r(out, None)
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn infer_coefs(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let out = self.inner.infer_coefs(&req).map_err(so_err)?;
        let names = stage_coef_names(self.inner.predictor_columns(), self.inner.n_features());
        inference_vec_to_r(out, names.as_deref())
    }
}

#[savvy]
impl InferGeneratedColumnHandle {
    fn label(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.label())?.into())
    }

    fn n_root(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rows().n_root()))?.into())
    }

    fn n_selected(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.len()))?.into())
    }

    fn values(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.inner.values())?.into())
    }

    fn has_two_part(&self) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.values_lo().is_some())
    }

    fn err_bound(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.err_bound())?.into())
    }

    fn mean_generated(&self) -> savvy::Result<InferEstimateHandle> {
        let est = mean_generated(&self.inner).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn residual_mean_values(&self, y: RealSexp) -> savvy::Result<InferEstimateHandle> {
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let est = residual_mean_estimate(&self.inner, y_slice).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }
}

#[savvy]
impl InferDesignColumnsHandle {
    fn new() -> savvy::Result<Self> {
        Ok(Self { cols: Vec::new() })
    }

    fn push_fixed(&mut self, col: RealSexp, col_index_1based: i32) -> savvy::Result<()> {
        let _ = parse_1based_index(col_index_1based, "col_index_1based")?;
        let col_name = format!("columns[[{col_index_1based}]]");
        let slice = validate_unclassed_real_vec(&col, &col_name)?;
        self.cols.push(OwnedDesignCol::Fixed(slice.to_vec()));
        Ok(())
    }

    fn push_generated(&mut self, col: &InferGeneratedColumnHandle) -> savvy::Result<()> {
        self.cols.push(OwnedDesignCol::Generated(col.inner.clone()));
        Ok(())
    }
}

#[savvy]
impl InferResamplingPlanHandle {
    fn scheme(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(scheme_str(self.inner.scheme()))?.into())
    }

    fn n_units(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_units()))?.into())
    }

    fn n_replicates(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_replicates()))?.into())
    }

    fn seed(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.seed() as f64)?.into())
    }

    fn n_clusters(&self) -> savvy::Result<Sexp> {
        match self.inner.n_clusters() {
            Some(g) => Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(g))?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn n_time_periods(&self) -> savvy::Result<Sexp> {
        match self.inner.n_time_periods() {
            Some(t) => Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(t))?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn same_plan(&self, other: &InferResamplingPlanHandle) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.is_same_plan(&other.inner))
    }

    fn mean_column(
        &self,
        data: ListSexp,
        unit_col: &str,
        column: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let full_len = self.inner.rows().len();
        let unit_ids = verify_r_table_ids(self.inner.rows(), &data, unit_col)?;
        let mask_opt = resolve_where_mask(&data, full_len, where_col, where_mask)?;
        let (active_rows, kept_local, _) =
            apply_verified_where(self.inner.rows(), unit_col, &unit_ids, mask_opt)?;

        let col_sexp = find_column_sexp(&data, column)?;
        let active_vals =
            extract_projected_numeric_raise(col_sexp, column, full_len, kept_local.as_deref())?;
        let est = if active_rows.same_selection(self.inner.rows()) {
            bootstrap_mean_with_plan(&self.inner, &active_vals).map_err(so_err)?
        } else {
            bootstrap_subgroup_mean_with_plan(&self.inner, &active_rows, &active_vals)
                .map_err(so_err)?
        };
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: format_bounded_label(format!("mean:{column}")),
        })
    }

    fn mean_values(&self, y: RealSexp) -> savvy::Result<InferBootstrapEstimateHandle> {
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let est = bootstrap_mean_with_plan(&self.inner, y_slice).map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: "mean".to_owned(),
        })
    }

    fn sd_column(
        &self,
        data: ListSexp,
        unit_col: &str,
        column: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let full_len = self.inner.rows().len();
        let unit_ids = verify_r_table_ids(self.inner.rows(), &data, unit_col)?;
        let mask_opt = resolve_where_mask(&data, full_len, where_col, where_mask)?;
        let (active_rows, kept_local, _) =
            apply_verified_where(self.inner.rows(), unit_col, &unit_ids, mask_opt)?;

        let col_sexp = find_column_sexp(&data, column)?;
        let active_vals =
            extract_projected_numeric_raise(col_sexp, column, full_len, kept_local.as_deref())?;
        let est = if active_rows.same_selection(self.inner.rows()) {
            bootstrap_sd_with_plan(&self.inner, &active_vals).map_err(so_err)?
        } else {
            bootstrap_subgroup_sd_with_plan(&self.inner, &active_rows, &active_vals)
                .map_err(so_err)?
        };
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: format_bounded_label(format!("sd:{column}")),
        })
    }

    fn sd_values(&self, y: RealSexp) -> savvy::Result<InferBootstrapEstimateHandle> {
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let est = bootstrap_sd_with_plan(&self.inner, y_slice).map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: "sd".to_owned(),
        })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads Sharpe risk_free, periods_per_year, and table selection"
    )]
    fn sharpe_column(
        &self,
        data: ListSexp,
        unit_col: &str,
        column: &str,
        risk_free: f64,
        periods_per_year: f64,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let rf = validate_not_na_real(risk_free, "risk_free")?;
        let ppy = validate_not_na_real(periods_per_year, "periods_per_year")?;
        let full_len = self.inner.rows().len();
        let unit_ids = verify_r_table_ids(self.inner.rows(), &data, unit_col)?;
        let mask_opt = resolve_where_mask(&data, full_len, where_col, where_mask)?;
        let (active_rows, kept_local, _) =
            apply_verified_where(self.inner.rows(), unit_col, &unit_ids, mask_opt)?;
        if !active_rows.same_selection(self.inner.rows()) {
            return Err(savvy::Error::new(
                "UnsupportedOperation: bootstrap_sharpe requires the full plan frame; subgroup masks drop intermediate dates and break regular time spacing",
            ));
        }

        let col_sexp = find_column_sexp(&data, column)?;
        let active_vals =
            extract_projected_numeric_raise(col_sexp, column, full_len, kept_local.as_deref())?;
        let est = bootstrap_sharpe_with_plan(&self.inner, &active_vals, rf, ppy).map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: format_bounded_label(format!("sharpe:{column}")),
        })
    }

    fn sharpe_values(
        &self,
        returns: RealSexp,
        risk_free: f64,
        periods_per_year: f64,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let r_slice = validate_unclassed_real_vec(&returns, "returns")?;
        let rf = validate_not_na_real(risk_free, "risk_free")?;
        let ppy = validate_not_na_real(periods_per_year, "periods_per_year")?;
        let est = bootstrap_sharpe_with_plan(&self.inner, r_slice, rf, ppy).map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: "sharpe".to_owned(),
        })
    }

    fn acf_column(
        &self,
        data: ListSexp,
        unit_col: &str,
        column: &str,
        lag: Sexp,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let lag_u = extract_strict_nonneg_usize_sexp(lag, "lag")?;
        let full_len = self.inner.rows().len();
        let unit_ids = verify_r_table_ids(self.inner.rows(), &data, unit_col)?;
        let mask_opt = resolve_where_mask(&data, full_len, where_col, where_mask)?;
        let (active_rows, kept_local, _) =
            apply_verified_where(self.inner.rows(), unit_col, &unit_ids, mask_opt)?;
        if !active_rows.same_selection(self.inner.rows()) {
            return Err(savvy::Error::new(
                "UnsupportedOperation: bootstrap_acf requires the full plan frame; subgroup masks drop intermediate dates and destroy physical lag spacing",
            ));
        }

        let col_sexp = find_column_sexp(&data, column)?;
        let active_vals =
            extract_projected_numeric_raise(col_sexp, column, full_len, kept_local.as_deref())?;
        let est = bootstrap_acf_with_plan(&self.inner, &active_vals, lag_u).map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: format_bounded_label(format!("acf({lag_u}):{column}")),
        })
    }

    fn acf_values(
        &self,
        series: RealSexp,
        lag: Sexp,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let s_slice = validate_unclassed_real_vec(&series, "series")?;
        let lag_u = extract_strict_nonneg_usize_sexp(lag, "lag")?;
        let est = bootstrap_acf_with_plan(&self.inner, s_slice, lag_u).map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: format!("acf({lag_u})"),
        })
    }

    fn ols_formula(
        &self,
        data: ListSexp,
        unit_col: &str,
        formula: &str,
        term: &str,
        where_col: Option<&str>,
        where_mask: Option<Sexp>,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let full_len = self.inner.rows().len();
        let unit_ids = verify_r_table_ids(self.inner.rows(), &data, unit_col)?;
        let mask_opt = resolve_where_mask(&data, full_len, where_col, where_mask)?;
        let (active_rows, kept_local, active_ids) =
            apply_verified_where(self.inner.rows(), unit_col, &unit_ids, mask_opt)?;
        if !active_rows.same_selection(self.inner.rows()) {
            return Err(savvy::Error::new(
                "UnsupportedOperation: bootstrap_ols requires the full plan frame; construct a resampling_plan on so_infer_filter(sample, where) for subgroup OLS bootstrap",
            ));
        }

        let parsed = Formula::parse(formula).map_err(so_err)?;
        let mut projected = Table::new();
        let mut inserted_unit = false;
        for col_name in collect_formula_var_names(&parsed) {
            if let Ok(col_sexp) = find_column_sexp(&data, &col_name) {
                if col_name == unit_col {
                    inserted_unit = true;
                }
                let col = extract_projected_column_raise(
                    col_sexp,
                    &col_name,
                    full_len,
                    kept_local.as_deref(),
                )?;
                projected.insert(col_name, col).map_err(so_err)?;
            }
        }
        if !inserted_unit {
            projected
                .insert(unit_col.to_owned(), OwnedColumn::I64(active_ids))
                .map_err(so_err)?;
        }

        let est =
            OlsModel::bootstrap_formula_with_plan(&projected.as_view(), formula, term, &self.inner)
                .map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: format_bounded_label(format!("ols:{term}")),
        })
    }

    fn ols_xy(
        &self,
        x: RealSexp,
        y: RealSexp,
        term_index: i32,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let col_idx = parse_1based_index(term_index, "term_index")?;
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let joint = OlsModel::bootstrap_with_plan(x_ref, y_slice, &self.inner).map_err(so_err)?;
        let est = joint.component(col_idx).map_err(so_err)?;
        Ok(InferBootstrapEstimateHandle {
            inner: est,
            label: format!("ols[{term_index}]"),
        })
    }

    fn ols_joint_xy(
        &self,
        x: RealSexp,
        y: RealSexp,
    ) -> savvy::Result<InferBootstrapJointEstimateHandle> {
        reject_unsupported_s3_class(x.get_attrib("class")?, "x", false)?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_unclassed_real_vec(&y, "y")?;
        let inner = OlsModel::bootstrap_with_plan(x_ref, y_slice, &self.inner).map_err(so_err)?;
        Ok(InferBootstrapJointEstimateHandle { inner })
    }
}

#[savvy]
impl InferBootstrapEstimateHandle {
    fn estimate(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.estimate())?.into())
    }

    fn std_error(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.std_error())?.into())
    }

    fn bias(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.bias())?.into())
    }

    fn replicates(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.inner.replicates())?.into())
    }

    fn status(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(bootstrap_status_str(self.inner.status()))?.into())
    }

    fn label(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(&self.label)?.into())
    }

    fn n_replicates(&self) -> savvy::Result<Sexp> {
        Ok(
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.plan().n_replicates()))?
                .into(),
        )
    }

    fn same_plan(&self, other: &InferBootstrapEstimateHandle) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.plan().is_same_plan(other.inner.plan()))
    }

    fn ci(&self, method: &str, conf_level: f64) -> savvy::Result<Sexp> {
        let ci_method = parse_bootstrap_ci_method(method)?;
        let lvl = validate_not_na_real(conf_level, "conf_level")?;
        match self.inner.ci(ci_method, lvl).map_err(so_err)? {
            Some(ci) => Ok(conf_int_to_r(&ci)?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn evidence_list(&self, method: &str, conf_level: f64) -> savvy::Result<Sexp> {
        let ci_method = parse_bootstrap_ci_method(method)?;
        let lvl = validate_not_na_real(conf_level, "conf_level")?;
        let rep = self
            .inner
            .evidence(self.label.clone(), ci_method, lvl)
            .map_err(so_err)?;
        evidence_report_to_r(&rep)
    }

    fn evidence_json(&self, method: &str, conf_level: f64) -> savvy::Result<Sexp> {
        let ci_method = parse_bootstrap_ci_method(method)?;
        let lvl = validate_not_na_real(conf_level, "conf_level")?;
        let rep = self
            .inner
            .evidence(self.label.clone(), ci_method, lvl)
            .map_err(so_err)?;
        evidence_report_to_json(&rep)
    }

    fn neg(&self) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.scale(-1.0).map_err(so_err)?,
            label: format_bounded_label(format!("(-{})", self.label)),
        })
    }

    fn add(&self, rhs: &InferBootstrapEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_add(&rhs.inner).map_err(so_err)?,
            label: format_bounded_label(format!("({} + {})", self.label, rhs.label)),
        })
    }

    fn sub(&self, rhs: &InferBootstrapEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_sub(&rhs.inner).map_err(so_err)?,
            label: format_bounded_label(format!("({} - {})", self.label, rhs.label)),
        })
    }

    fn mul(&self, rhs: &InferBootstrapEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_mul(&rhs.inner).map_err(so_err)?,
            label: format_bounded_label(format!("({} * {})", self.label, rhs.label)),
        })
    }

    fn div(&self, rhs: &InferBootstrapEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_div(&rhs.inner).map_err(so_err)?,
            label: format_bounded_label(format!("({} / {})", self.label, rhs.label)),
        })
    }

    fn add_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.shift(kv).map_err(so_err)?,
            label: format_bounded_label(format!("({} + {kv})", self.label)),
        })
    }

    fn sub_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.shift(-kv).map_err(so_err)?,
            label: format_bounded_label(format!("({} - {kv})", self.label)),
        })
    }

    fn rsub_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        let negated = self.inner.scale(-1.0).map_err(so_err)?;
        Ok(Self {
            inner: negated.shift(kv).map_err(so_err)?,
            label: format_bounded_label(format!("({kv} - {})", self.label)),
        })
    }

    fn mul_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.scale(kv).map_err(so_err)?,
            label: format_bounded_label(format!("({} * {kv})", self.label)),
        })
    }

    fn div_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.div_scalar(kv).map_err(so_err)?,
            label: format_bounded_label(format!("({} / {kv})", self.label)),
        })
    }

    fn rdiv_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        if !kv.is_finite() {
            return Err(so_err(SoError::NonFiniteInput {
                name: "numerator".to_owned(),
                index: 0,
            }));
        }
        let plan = self.inner.plan().clone();
        let reps = vec![kv; plan.n_replicates()];
        let deltas = plan.jackknife_units().map(|u| vec![0.0_f64; u]);
        let k_est = BootstrapEstimate::from_replicates_with_deltas(plan, kv, reps, deltas)
            .map_err(so_err)?;
        Ok(Self {
            inner: k_est.try_div(&self.inner).map_err(so_err)?,
            label: format_bounded_label(format!("({kv} / {})", self.label)),
        })
    }
}

#[savvy]
impl InferPosteriorEstimateHandle {
    fn from_idata(idata: &BayesIdataHandle, param: &str) -> savvy::Result<Self> {
        let inner = idata.idata.posterior_estimate(param).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn label(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.label())?.into())
    }

    fn status(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(posterior_status_str(self.inner.status()))?.into())
    }

    fn n_chains(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_chains()))?.into())
    }

    fn n_draws(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_draws()))?.into())
    }

    fn mean(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.mean())?.into())
    }

    fn median(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.median())?.into())
    }

    fn sd(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.sd())?.into())
    }

    fn draws_matrix(&self) -> savvy::Result<Sexp> {
        let n_c = self.inner.n_chains();
        let n_d = self.inner.n_draws();
        let flat = self.inner.draws();
        let total = n_c
            .checked_mul(n_d)
            .ok_or_else(|| savvy::Error::new("posterior draws matrix size overflow"))?;
        if flat.len() != total {
            return Err(savvy::Error::new(format!(
                "internal error: posterior draws length {} != {n_c} x {n_d}",
                flat.len()
            )));
        }
        let mut out = OwnedRealSexp::new(total)?;
        {
            let buf = out.as_mut_slice();
            for d in 0..n_d {
                for c in 0..n_c {
                    if let (Some(&val), Some(slot)) =
                        (flat.get(c * n_d + d), buf.get_mut(d * n_c + c))
                    {
                        *slot = val;
                    }
                }
            }
        }
        out.set_dim(&[n_c, n_d])?;
        Ok(out.into())
    }

    fn same_plan(&self, other: &InferPosteriorEstimateHandle) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.plan().is_same_plan(other.inner.plan()))
    }

    fn credible_interval(&self, kind: &str, prob: f64) -> savvy::Result<Sexp> {
        let interval_kind = parse_posterior_interval_kind(kind)?;
        let p = validate_not_na_real(prob, "prob")?;
        match self
            .inner
            .credible_interval(interval_kind, p)
            .map_err(so_err)?
        {
            Some(ci) => Ok(conf_int_to_r(&ci)?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn summary(&self) -> savvy::Result<Sexp> {
        let n_c = self.inner.n_chains();
        let n_d = self.inner.n_draws();
        let (r_hat_opt, ess_bulk_opt, ess_tail_opt, mcse_mean_opt, mcse_sd_opt) = if n_d >= 4 {
            let rh = self.inner.r_hat().ok().filter(|v| v.is_finite());
            let eb = self.inner.ess_bulk().ok().filter(|v| v.is_finite());
            let et = self.inner.ess_tail().ok().filter(|v| v.is_finite());
            let mm = self
                .inner
                .mcse_mean()
                .ok()
                .flatten()
                .filter(|v| v.is_finite());
            let ms = self
                .inner
                .mcse_sd()
                .ok()
                .flatten()
                .filter(|v| v.is_finite());
            (rh, eb, et, mm, ms)
        } else {
            (None, None, None, None, None)
        };

        let mut out = OwnedListSexp::new(12, true)?;
        out.set_name_and_value(
            0,
            "label",
            OwnedStringSexp::try_from_scalar(self.inner.label())?,
        )?;
        out.set_name_and_value(
            1,
            "status",
            OwnedStringSexp::try_from_scalar(posterior_status_str(self.inner.status()))?,
        )?;
        out.set_name_and_value(
            2,
            "n_chains",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_c))?,
        )?;
        out.set_name_and_value(
            3,
            "n_draws",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_d))?,
        )?;
        out.set_name_and_value(
            4,
            "mean",
            OwnedRealSexp::try_from_scalar(self.inner.mean())?,
        )?;
        out.set_name_and_value(
            5,
            "median",
            OwnedRealSexp::try_from_scalar(self.inner.median())?,
        )?;
        out.set_name_and_value(6, "sd", OwnedRealSexp::try_from_scalar(self.inner.sd())?)?;
        match r_hat_opt {
            Some(v) => out.set_name_and_value(7, "r_hat", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(7, "r_hat", NullSexp)?,
        }
        match ess_bulk_opt {
            Some(v) => out.set_name_and_value(8, "ess_bulk", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(8, "ess_bulk", NullSexp)?,
        }
        match ess_tail_opt {
            Some(v) => out.set_name_and_value(9, "ess_tail", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(9, "ess_tail", NullSexp)?,
        }
        match mcse_mean_opt {
            Some(v) => {
                out.set_name_and_value(10, "mcse_mean", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => out.set_name_and_value(10, "mcse_mean", NullSexp)?,
        }
        match mcse_sd_opt {
            Some(v) => out.set_name_and_value(11, "mcse_sd", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(11, "mcse_sd", NullSexp)?,
        }
        Ok(out.into())
    }

    fn evidence_list(&self, kind: &str, prob: f64) -> savvy::Result<Sexp> {
        let interval_kind = parse_posterior_interval_kind(kind)?;
        let p = validate_not_na_real(prob, "prob")?;
        let rep = self.inner.evidence(interval_kind, p).map_err(so_err)?;
        evidence_report_to_r(&rep)
    }

    fn evidence_json(&self, kind: &str, prob: f64) -> savvy::Result<Sexp> {
        let interval_kind = parse_posterior_interval_kind(kind)?;
        let p = validate_not_na_real(prob, "prob")?;
        let rep = self.inner.evidence(interval_kind, p).map_err(so_err)?;
        evidence_report_to_json(&rep)
    }

    fn neg(&self) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.neg().map_err(so_err)?,
        })
    }

    fn add(&self, rhs: &InferPosteriorEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_add(&rhs.inner).map_err(so_err)?,
        })
    }

    fn sub(&self, rhs: &InferPosteriorEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_sub(&rhs.inner).map_err(so_err)?,
        })
    }

    fn mul(&self, rhs: &InferPosteriorEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_mul(&rhs.inner).map_err(so_err)?,
        })
    }

    fn div(&self, rhs: &InferPosteriorEstimateHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: self.inner.try_div(&rhs.inner).map_err(so_err)?,
        })
    }

    fn add_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.shift(kv).map_err(so_err)?,
        })
    }

    fn sub_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.sub_scalar(kv).map_err(so_err)?,
        })
    }

    fn rsub_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.rsub_scalar(kv).map_err(so_err)?,
        })
    }

    fn mul_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.scale(kv).map_err(so_err)?,
        })
    }

    fn div_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        Ok(Self {
            inner: self.inner.div_scalar(kv).map_err(so_err)?,
        })
    }

    fn rdiv_const(&self, k: f64) -> savvy::Result<Self> {
        let kv = validate_not_na_real(k, "k")?;
        if !kv.is_finite() {
            return Err(so_err(SoError::NonFiniteInput {
                name: "numerator".to_owned(),
                index: 0,
            }));
        }
        let plan = self.inner.plan().clone();
        let k_est = PosteriorEstimate::from_draws(
            plan.clone(),
            vec![kv; plan.total_draws()],
            format!("{kv}"),
        )
        .map_err(so_err)?;
        Ok(Self {
            inner: k_est.try_div(&self.inner).map_err(so_err)?,
        })
    }
}

#[savvy]
impl InferPreparedFeOlsHandle {
    fn n_obs_input(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_obs_input()))?.into())
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_obs()))?.into())
    }

    fn n_features(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_features()))?.into())
    }

    fn n_singletons_dropped(&self) -> savvy::Result<Sexp> {
        Ok(
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_singletons_dropped()))?
                .into(),
        )
    }

    fn rank(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rank()))?.into())
    }

    fn absorbed_dof(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.absorbed_dof()))?.into())
    }

    fn estimate_outcome(
        &self,
        y: RealSexp,
        target_col: i32,
        weights: Option<RealSexp>,
    ) -> savvy::Result<InferEstimateHandle> {
        let col_idx = parse_1based_index(target_col, "target_col")?;
        let ys = validate_unclassed_real_vec(&y, "y")?;
        let w_vec = match weights {
            Some(ref w) => Some(validate_unclassed_real_vec(w, "weights")?.to_vec()),
            None => None,
        };
        let est = self
            .inner
            .estimate_outcome(&self.rows, ys, w_vec.as_deref(), col_idx)
            .map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn estimate_outcome_all(
        &self,
        y: RealSexp,
        weights: Option<RealSexp>,
    ) -> savvy::Result<InferEstimateBatchHandle> {
        let ys = validate_unclassed_real_vec(&y, "y")?;
        let w_vec = match weights {
            Some(ref w) => Some(validate_unclassed_real_vec(w, "weights")?.to_vec()),
            None => None,
        };
        let items = self
            .inner
            .estimate_outcome_all(&self.rows, ys, w_vec.as_deref())
            .map_err(so_err)?;
        Ok(InferEstimateBatchHandle { items })
    }
}

#[savvy]
impl InferEstimateBatchHandle {
    fn len(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.items.len()))?.into())
    }

    fn get(&self, index: i32) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(index, "index")?;
        let inner = self.items.get(idx).cloned().ok_or_else(|| {
            savvy::Error::new(format!(
                "InvalidInput: index {index} out of bounds for {} estimate(s)",
                self.items.len()
            ))
        })?;
        Ok(InferEstimateHandle { inner })
    }
}

fn row_major_to_r_matrix(
    flat: &[f64],
    nrow: usize,
    ncol: usize,
    colnames: Option<&[String]>,
) -> savvy::Result<Sexp> {
    let total = nrow
        .checked_mul(ncol)
        .ok_or_else(|| savvy::Error::new("matrix dimensions overflow"))?;
    if flat.len() != total {
        return Err(savvy::Error::new(format!(
            "internal error: flat length {} != {nrow} x {ncol}",
            flat.len()
        )));
    }
    let mut out = OwnedRealSexp::new(total)?;
    {
        let buf = out.as_mut_slice();
        for j in 0..ncol {
            for i in 0..nrow {
                if let (Some(&val), Some(slot)) =
                    (flat.get(i * ncol + j), buf.get_mut(j * nrow + i))
                {
                    *slot = val;
                }
            }
        }
    }
    out.set_dim(&[nrow, ncol])?;
    if let Some(cn) = colnames {
        if cn.len() == ncol {
            let mut dimnames = OwnedListSexp::new(2, false)?;
            dimnames.set_value(0, NullSexp)?;
            dimnames.set_value(1, OwnedStringSexp::try_from_slice(cn)?)?;
            out.set_attrib("dimnames", dimnames.into())?;
        }
    }
    Ok(out.into())
}

#[savvy]
impl InferBootstrapJointEstimateHandle {
    fn from_replicates(
        plan: &InferResamplingPlanHandle,
        estimates: RealSexp,
        replicates: RealSexp,
        jackknife_loo: Option<RealSexp>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let est_slice = validate_unclassed_real_vec(&estimates, "estimates")?;
        reject_unsupported_s3_class(replicates.get_attrib("class")?, "replicates", false)?;
        let reps_ref = real_matrix_as_mat_ref(&replicates, "replicates")?;
        let p = est_slice.len();
        let b_len = plan.inner.n_replicates();
        if reps_ref.nrows() != b_len || reps_ref.ncols() != p {
            return Err(so_err(SoError::DimensionMismatch {
                context: format!(
                    "BootstrapJointEstimate::from_replicates replicates shape (expected ({b_len}, {p}), got ({}, {}))",
                    reps_ref.nrows(),
                    reps_ref.ncols()
                ),
                expected: b_len.saturating_mul(p),
                actual: reps_ref.nrows().saturating_mul(reps_ref.ncols()),
            }));
        }
        let loo_flat = match jackknife_loo {
            Some(ref loo) => {
                reject_unsupported_s3_class(loo.get_attrib("class")?, "jackknife_loo", false)?;
                let m = real_matrix_as_mat_ref(loo, "jackknife_loo")?;
                if m.ncols() != p {
                    return Err(so_err(SoError::DimensionMismatch {
                        context: "BootstrapJointEstimate::from_replicates jackknife_loo columns"
                            .to_owned(),
                        expected: p,
                        actual: m.ncols(),
                    }));
                }
                Some(mat_to_row_major(m))
            }
            None => None,
        };
        let reps_flat = mat_to_row_major(reps_ref);
        let names = opt_string_vec(col_names);
        let inner = BootstrapJointEstimate::from_replicates(
            plan.inner.clone(),
            est_slice.to_vec(),
            reps_flat,
            loo_flat,
            names,
        )
        .map_err(so_err)?;
        Ok(Self { inner })
    }

    fn n_params(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_params()))?.into())
    }

    fn n_replicates(&self) -> savvy::Result<Sexp> {
        Ok(
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.plan().n_replicates()))?
                .into(),
        )
    }

    fn estimates(&self) -> savvy::Result<Sexp> {
        match self.inner.col_names() {
            Some(names) => named_real_vec(self.inner.estimates(), names),
            None => Ok(OwnedRealSexp::try_from_slice(self.inner.estimates())?.into()),
        }
    }

    fn replicates(&self) -> savvy::Result<Sexp> {
        row_major_to_r_matrix(
            self.inner.replicates(),
            self.inner.plan().n_replicates(),
            self.inner.n_params(),
            self.inner.col_names(),
        )
    }

    fn jackknife_loo(&self) -> savvy::Result<Sexp> {
        let p = self.inner.n_params();
        match self.inner.jackknife_loo() {
            Some(flat) if p > 0 => {
                let u_len = flat.len() / p;
                row_major_to_r_matrix(flat, u_len, p, self.inner.col_names())
            }
            _ => Ok(NullSexp.into()),
        }
    }

    fn col_names(&self) -> savvy::Result<Sexp> {
        match self.inner.col_names() {
            Some(names) => Ok(OwnedStringSexp::try_from_slice(names)?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn same_plan(&self, other: &InferBootstrapJointEstimateHandle) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.plan().is_same_plan(other.inner.plan()))
    }

    fn vcov(&self) -> savvy::Result<Sexp> {
        let m = self.inner.vcov();
        mat_to_r_matrix(m.as_ref(), self.inner.col_names(), self.inner.col_names())
    }

    fn std_errors(&self) -> savvy::Result<Sexp> {
        let ses = self.inner.std_errors();
        match self.inner.col_names() {
            Some(names) => named_real_vec(&ses, names),
            None => Ok(OwnedRealSexp::try_from_slice(&ses)?.into()),
        }
    }

    fn component(&self, index: i32) -> savvy::Result<InferBootstrapEstimateHandle> {
        let idx = parse_1based_index(index, "index")?;
        let inner = self.inner.component(idx).map_err(so_err)?;
        let label = self
            .inner
            .col_names()
            .and_then(|names| names.get(idx))
            .map_or_else(
                || format!("param[{index}]"),
                |name| format_bounded_label(name.clone()),
            );
        Ok(InferBootstrapEstimateHandle { inner, label })
    }

    fn contrast(
        &self,
        weights: RealSexp,
        label: Option<&str>,
    ) -> savvy::Result<InferBootstrapEstimateHandle> {
        let w_slice = validate_unclassed_real_vec(&weights, "weights")?;
        let inner = self.inner.contrast(w_slice).map_err(so_err)?;
        let lbl = label.map_or_else(
            || "contrast".to_owned(),
            |s| format_bounded_label(s.to_owned()),
        );
        Ok(InferBootstrapEstimateHandle { inner, label: lbl })
    }
}

#[savvy]
fn rs_infer_ess_basic_matrix(draws: RealSexp) -> savvy::Result<Sexp> {
    reject_unsupported_s3_class(draws.get_attrib("class")?, "draws", false)?;
    let val = match draws.get_dim() {
        Some(dim) if dim.len() == 2 => {
            let mat = real_matrix_as_mat_ref(&draws, "draws")?;
            let flat = mat_to_row_major(mat);
            ess_basic_matrix(&flat, mat.nrows(), mat.ncols()).map_err(so_err)?
        }
        Some(dim) if dim.len() == 1 => {
            let slice = validate_finite_real_slice("draws", draws.as_slice())?;
            ess_basic_matrix(slice, 1, slice.len()).map_err(so_err)?
        }
        Some(dim) => {
            return Err(savvy::Error::new(format!(
                "InvalidInput: `draws` must be a 1D vector or 2D (n_chains x n_draws) matrix, got {}D array",
                dim.len()
            )));
        }
        None => {
            let slice = validate_finite_real_slice("draws", draws.as_slice())?;
            ess_basic_matrix(slice, 1, slice.len()).map_err(so_err)?
        }
    };
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_infer_hac_mean_test(
    x: RealSexp,
    kernel: &str,
    small_sample_adjust: bool,
    lags: Option<Sexp>,
    bandwidth: Option<Sexp>,
    auto: Option<&str>,
) -> savvy::Result<Sexp> {
    let x_slice = validate_unclassed_real_vec(&x, "x")?;
    let k = parse_hac_kernel(kernel)?;
    let lags_opt = lags.filter(|s| !s.is_null());
    let bw_opt = bandwidth.filter(|s| !s.is_null());
    let has_lags = lags_opt.is_some();
    let has_bw = bw_opt.is_some();
    let has_auto = auto.is_some();
    if usize::from(has_lags) + usize::from(has_bw) + usize::from(has_auto) > 1 {
        return Err(savvy::Error::new(
            "InvalidInput: hac_mean_test accepts at most one of `lags`, `bandwidth`, or `auto` (mutually exclusive)",
        ));
    }
    let bw = if let Some(l_sexp) = lags_opt {
        HacBandwidth::FixedLags(extract_strict_nonneg_usize_sexp(l_sexp, "lags")?)
    } else if let Some(b_sexp) = bw_opt {
        HacBandwidth::FixedBandwidth(extract_strict_scalar_f64_sexp(b_sexp, "bandwidth")?)
    } else if let Some(auto_name) = auto {
        match auto_name.to_ascii_lowercase().as_str() {
            "nw94" | "newey_west_1994" | "newey-west-1994" => HacBandwidth::AutoNeweyWest1994,
            "andrews" | "andrews_1991" | "andrews-1991" => HacBandwidth::AutoAndrews1991,
            other => {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: invalid HAC auto bandwidth rule '{other}' (expected 'nw94'/'newey_west_1994' or 'andrews'/'andrews_1991')"
                )));
            }
        }
    } else {
        HacBandwidth::AutoNeweyWest1994
    };
    let spec = HacSpec {
        kernel: k,
        bandwidth: bw,
    };
    let res = hac_mean_test(x_slice, spec, small_sample_adjust).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_scalar(res.mean)?)?;
    out.set_name_and_value(1, "se", OwnedRealSexp::try_from_scalar(res.se)?)?;
    out.set_name_and_value(2, "t_stat", OwnedRealSexp::try_from_scalar(res.t_stat)?)?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        4,
        "long_run_variance",
        OwnedRealSexp::try_from_scalar(res.long_run_variance)?,
    )?;
    out.set_name_and_value(
        5,
        "bandwidth",
        OwnedRealSexp::try_from_scalar(res.bandwidth)?,
    )?;
    out.set_name_and_value(
        6,
        "n",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n))?,
    )?;
    Ok(out.into())
}

// ============================================================================
// AutoInfer 2.0: EstimateVec, compare_inference, and RubinPool
// ============================================================================

fn parse_rubin_config(alpha: f64, null: f64, df_com: Option<f64>) -> savvy::Result<RubinConfig> {
    let a = validate_not_na_real(alpha, "alpha")?;
    let h0 = validate_not_na_real(null, "null")?;
    let df_opt = match df_com {
        Some(v) => Some(validate_not_na_real(v, "df_com")?),
        None => None,
    };
    let cfg = RubinConfig::new()
        .with_alpha(a)
        .with_null(h0)
        .with_df_com(df_opt);
    cfg.validate().map_err(so_err)?;
    Ok(cfg)
}

fn joint_vcov_report_to_r(rep: &JointVcovReport, names: &[String]) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "vcov",
        mat_to_r_matrix(rep.vcov.as_ref(), Some(names), Some(names))?,
    )?;
    out.set_name_and_value(
        1,
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(vcov_str(rep.vcov_kind))?,
    )?;
    out.set_name_and_value(
        2,
        "psd_policy",
        OwnedStringSexp::try_from_scalar(psd_policy_str(rep.psd_policy))?,
    )?;
    out.set_name_and_value(
        3,
        "was_non_psd",
        OwnedLogicalSexp::try_from_scalar(rep.was_non_psd)?,
    )?;
    out.set_name_and_value(
        4,
        "was_psd_clipped",
        OwnedLogicalSexp::try_from_scalar(rep.was_psd_clipped)?,
    )?;
    match rep.min_raw_eigenvalue {
        Some(v) => {
            out.set_name_and_value(5, "min_raw_eigenvalue", OwnedRealSexp::try_from_scalar(v)?)?
        }
        None => out.set_name_and_value(5, "min_raw_eigenvalue", NullSexp)?,
    }
    match rep.resolved_hac_bandwidth {
        Some(v) => out.set_name_and_value(
            6,
            "resolved_hac_bandwidth",
            OwnedRealSexp::try_from_scalar(v)?,
        )?,
        None => out.set_name_and_value(6, "resolved_hac_bandwidth", NullSexp)?,
    }
    match rep.resolved_hac_max_lag {
        Some(v) => out.set_name_and_value(
            7,
            "resolved_hac_max_lag",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(v))?,
        )?,
        None => out.set_name_and_value(7, "resolved_hac_max_lag", NullSexp)?,
    }
    out.set_name_and_value(
        8,
        "diagnostics",
        OwnedStringSexp::try_from_slice(&rep.diagnostics)?,
    )?;
    Ok(out.into())
}

fn joint_wald_to_r(res: &JointWaldResult, names: &[String]) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(14, true)?;
    match res.statistic {
        Some(v) => out.set_name_and_value(0, "statistic", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(0, "statistic", NullSexp)?,
    }
    out.set_name_and_value(
        1,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df))?,
    )?;
    match res.p_value {
        Some(v) => out.set_name_and_value(2, "p_value", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(2, "p_value", NullSexp)?,
    }
    match res.log_p_value {
        Some(v) => out.set_name_and_value(3, "log_p_value", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(3, "log_p_value", NullSexp)?,
    }
    out.set_name_and_value(
        4,
        "p_value_underflow",
        OwnedLogicalSexp::try_from_scalar(res.p_value_underflow)?,
    )?;
    out.set_name_and_value(5, "estimates", named_real_vec(&res.estimates, names)?)?;
    out.set_name_and_value(6, "null", named_real_vec(&res.null, names)?)?;
    match &res.std_errors {
        Some(se) => out.set_name_and_value(7, "std_errors", named_real_vec(se, names)?)?,
        None => out.set_name_and_value(7, "std_errors", NullSexp)?,
    }
    match &res.vcov_mat {
        Some(m) => out.set_name_and_value(
            8,
            "vcov",
            mat_to_r_matrix(m.as_ref(), Some(names), Some(names))?,
        )?,
        None => out.set_name_and_value(8, "vcov", NullSexp)?,
    }
    out.set_name_and_value(
        9,
        "status",
        OwnedStringSexp::try_from_scalar(status_str(res.status))?,
    )?;
    out.set_name_and_value(10, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        11,
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(vcov_str(res.vcov))?,
    )?;
    out.set_name_and_value(
        12,
        "denominator_checks",
        denom_checks_to_r(&res.denominator_checks)?,
    )?;
    out.set_name_and_value(
        13,
        "diagnostics",
        OwnedStringSexp::try_from_slice(&res.diagnostics)?,
    )?;
    Ok(out.into())
}

fn simultaneous_ci_to_r(res: &SimultaneousCiResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(17, true)?;
    out.set_name_and_value(0, "names", OwnedStringSexp::try_from_slice(&res.names)?)?;
    out.set_name_and_value(1, "estimates", named_real_vec(&res.estimates, &res.names)?)?;
    match &res.std_errors {
        Some(se) => out.set_name_and_value(2, "std_errors", named_real_vec(se, &res.names)?)?,
        None => out.set_name_and_value(2, "std_errors", NullSexp)?,
    }
    match &res.conf_ints {
        Some(cis) => {
            out.set_name_and_value(3, "conf_int", conf_ints_to_r_matrix(cis, Some(&res.names))?)?
        }
        None => out.set_name_and_value(3, "conf_int", NullSexp)?,
    }
    match &res.half_widths {
        Some(hw) => out.set_name_and_value(4, "half_widths", named_real_vec(hw, &res.names)?)?,
        None => out.set_name_and_value(4, "half_widths", NullSexp)?,
    }
    match &res.adj_p_values {
        Some(pv) => out.set_name_and_value(5, "adj_p_values", named_real_vec(pv, &res.names)?)?,
        None => out.set_name_and_value(5, "adj_p_values", NullSexp)?,
    }
    match res.crit_value {
        Some(v) => out.set_name_and_value(6, "crit_value", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(6, "crit_value", NullSexp)?,
    }
    out.set_name_and_value(
        7,
        "pointwise_crit_value",
        OwnedRealSexp::try_from_scalar(res.pointwise_crit_value)?,
    )?;
    out.set_name_and_value(
        8,
        "bonferroni_crit_value",
        OwnedRealSexp::try_from_scalar(res.bonferroni_crit_value)?,
    )?;
    match res.correlation_rank {
        Some(r) => out.set_name_and_value(
            9,
            "correlation_rank",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(r))?,
        )?,
        None => out.set_name_and_value(9, "correlation_rank", NullSexp)?,
    }
    out.set_name_and_value(
        10,
        "status",
        OwnedStringSexp::try_from_scalar(status_str(res.status))?,
    )?;
    out.set_name_and_value(11, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        12,
        "vcov",
        OwnedStringSexp::try_from_scalar(vcov_str(res.vcov))?,
    )?;
    out.set_name_and_value(
        13,
        "n_draws",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_draws))?,
    )?;
    out.set_name_and_value(14, "seed", OwnedRealSexp::try_from_scalar(res.seed as f64)?)?;
    out.set_name_and_value(
        15,
        "denominator_checks",
        denom_checks_to_r(&res.denominator_checks)?,
    )?;
    out.set_name_and_value(
        16,
        "diagnostics",
        OwnedStringSexp::try_from_slice(&res.diagnostics)?,
    )?;
    Ok(out.into())
}

fn comparison_to_r(cmp: &InferenceComparison) -> savvy::Result<Sexp> {
    let val = serde_json::to_value(cmp).map_err(|e| {
        savvy::Error::new(format!(
            "NumericalInstability: failed to serialize InferenceComparison: {e}"
        ))
    })?;
    json_value_to_r(&val)
}

fn comparison_to_json(cmp: &InferenceComparison) -> savvy::Result<Sexp> {
    let json = serde_json::to_string(cmp).map_err(|e| {
        savvy::Error::new(format!(
            "NumericalInstability: failed to serialize InferenceComparison to JSON: {e}"
        ))
    })?;
    Ok(OwnedStringSexp::try_from_scalar(&json)?.into())
}

fn rubin_scalar_to_r(res: &RubinScalarResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(21, true)?;
    out.set_name_and_value(
        0,
        "m",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.m))?,
    )?;
    out.set_name_and_value(
        1,
        "pooled_estimate",
        OwnedRealSexp::try_from_scalar(res.pooled_estimate)?,
    )?;
    match res.within_var {
        Some(v) => out.set_name_and_value(2, "within_var", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(2, "within_var", NullSexp)?,
    }
    match res.between_var {
        Some(v) => out.set_name_and_value(3, "between_var", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(3, "between_var", NullSexp)?,
    }
    match res.total_var {
        Some(v) => out.set_name_and_value(4, "total_var", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(4, "total_var", NullSexp)?,
    }
    match res.std_error {
        Some(v) => out.set_name_and_value(5, "std_error", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(5, "std_error", NullSexp)?,
    }
    match res.lambda {
        Some(v) => out.set_name_and_value(6, "lambda", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(6, "lambda", NullSexp)?,
    }
    match res.riv {
        Some(v) => out.set_name_and_value(7, "riv", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(7, "riv", NullSexp)?,
    }
    out.set_name_and_value(
        8,
        "riv_extended",
        OwnedRealSexp::try_from_scalar(res.riv())?,
    )?;
    match res.fmi {
        Some(v) => out.set_name_and_value(9, "fmi", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(9, "fmi", NullSexp)?,
    }
    match res.df_old {
        Some(v) => out.set_name_and_value(10, "df_old", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(10, "df_old", NullSexp)?,
    }
    match res.df {
        Some(v) => out.set_name_and_value(11, "df", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(11, "df", NullSexp)?,
    }
    out.set_name_and_value(12, "df_extended", OwnedRealSexp::try_from_scalar(res.df())?)?;
    match res.df_com {
        Some(v) => out.set_name_and_value(13, "df_com", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(13, "df_com", NullSexp)?,
    }
    match res.statistic {
        Some(v) => out.set_name_and_value(14, "statistic", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(14, "statistic", NullSexp)?,
    }
    match res.p_value {
        Some(v) => out.set_name_and_value(15, "p_value", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(15, "p_value", NullSexp)?,
    }
    match &res.conf_int {
        Some(ci) => out.set_name_and_value(16, "conf_int", conf_int_to_r(ci)?)?,
        None => out.set_name_and_value(16, "conf_int", NullSexp)?,
    }
    out.set_name_and_value(17, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(18, "null", OwnedRealSexp::try_from_scalar(res.null)?)?;
    out.set_name_and_value(
        19,
        "status",
        OwnedStringSexp::try_from_scalar(status_str(res.status))?,
    )?;
    match &res.label {
        Some(lbl) => out.set_name_and_value(20, "label", OwnedStringSexp::try_from_scalar(lbl)?)?,
        None => out.set_name_and_value(20, "label", NullSexp)?,
    }
    Ok(out.into())
}

fn rubin_wald_to_r(res: &RubinWaldResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "method", OwnedStringSexp::try_from_scalar(&res.method)?)?;
    out.set_name_and_value(
        1,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(2, "df1", OwnedRealSexp::try_from_scalar(res.df1)?)?;
    match res.df2 {
        Some(v) => out.set_name_and_value(3, "df2", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(3, "df2", NullSexp)?,
    }
    out.set_name_and_value(
        4,
        "df2_extended",
        OwnedRealSexp::try_from_scalar(res.df2())?,
    )?;
    out.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(6, "riv", OwnedRealSexp::try_from_scalar(res.riv)?)?;
    out.set_name_and_value(
        7,
        "m",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.m))?,
    )?;
    Ok(out.into())
}

fn rubin_multivar_to_r(res: &RubinMultivarResult) -> savvy::Result<Sexp> {
    let est_vec: Vec<f64> = (0..res.dim).map(|i| res.pooled_estimate[i]).collect();
    let mut coords_list = OwnedListSexp::new(res.coords.len(), true)?;
    for (idx, c) in res.coords.iter().enumerate() {
        let nm = res.names.get(idx).map_or("", String::as_str);
        coords_list.set_name_and_value(idx, nm, rubin_scalar_to_r(c)?)?;
    }
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "m",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.m))?,
    )?;
    out.set_name_and_value(
        1,
        "dim",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.dim))?,
    )?;
    out.set_name_and_value(2, "names", OwnedStringSexp::try_from_slice(&res.names)?)?;
    out.set_name_and_value(3, "pooled_estimate", named_real_vec(&est_vec, &res.names)?)?;
    out.set_name_and_value(
        4,
        "within_cov",
        mat_to_r_matrix(res.within_cov.as_ref(), Some(&res.names), Some(&res.names))?,
    )?;
    out.set_name_and_value(
        5,
        "between_cov",
        mat_to_r_matrix(res.between_cov.as_ref(), Some(&res.names), Some(&res.names))?,
    )?;
    out.set_name_and_value(
        6,
        "total_cov",
        mat_to_r_matrix(res.total_cov.as_ref(), Some(&res.names), Some(&res.names))?,
    )?;
    out.set_name_and_value(7, "coords", coords_list)?;
    out.set_name_and_value(8, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    match res.df_com {
        Some(v) => out.set_name_and_value(9, "df_com", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(9, "df_com", NullSexp)?,
    }
    Ok(out.into())
}

fn extract_q_cols_from_r_matrix(q_mat: &RealSexp) -> savvy::Result<Vec<Col<f64>>> {
    reject_unsupported_s3_class(q_mat.get_attrib("class")?, "q", false)?;
    let mat = real_matrix_as_mat_ref(q_mat, "q")?;
    let m = mat.nrows();
    let k = mat.ncols();
    let mut out = Vec::with_capacity(m);
    for l in 0..m {
        out.push(Col::from_fn(k, |j| mat[(l, j)]));
    }
    Ok(out)
}

fn extract_u_mats_from_r_list(u_list: &ListSexp) -> savvy::Result<Vec<Mat<f64>>> {
    let mut out = Vec::with_capacity(u_list.len());
    for (idx, (_, sexp)) in u_list.iter().enumerate() {
        let label = format!("u[[{}]]", idx + 1);
        match sexp.into_typed() {
            TypedSexp::Real(r) => {
                reject_unsupported_s3_class(r.get_attrib("class")?, &label, false)?;
                let mref = real_matrix_as_mat_ref(&r, &label)?;
                out.push(mref.to_owned_mat());
            }
            _ => {
                return Err(savvy::Error::new(format!(
                    "InvalidInput: `{label}` must be a 2D numeric covariance matrix"
                )));
            }
        }
    }
    Ok(out)
}

#[savvy]
impl InferEstimateVecBuilderHandle {
    fn new() -> savvy::Result<Self> {
        Ok(Self { items: Vec::new() })
    }

    fn push(&mut self, est: &InferEstimateHandle) -> savvy::Result<()> {
        self.items.push(est.inner.clone());
        Ok(())
    }

    fn build(&self, names: Option<StringSexp>) -> savvy::Result<InferEstimateVecHandle> {
        let ev = EstimateVec::from_slice(&self.items).map_err(so_err)?;
        let ev = match opt_string_vec(names) {
            Some(ns) => ev.with_names(ns).map_err(so_err)?,
            None => ev,
        };
        Ok(InferEstimateVecHandle { inner: ev })
    }
}

#[savvy]
impl InferEstimateVecListBuilderHandle {
    fn new() -> savvy::Result<Self> {
        Ok(Self { items: Vec::new() })
    }

    fn push(&mut self, ev: &InferEstimateVecHandle) -> savvy::Result<()> {
        self.items.push(ev.inner.clone());
        Ok(())
    }
}

#[savvy]
impl InferEstimateVecHandle {
    fn len(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.len()))?.into())
    }

    fn names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.inner.names())?.into())
    }

    fn values(&self) -> savvy::Result<Sexp> {
        named_real_vec(self.inner.values(), self.inner.names())
    }

    fn n_root(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_root()))?.into())
    }

    fn support_len(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.support_len()))?.into())
    }

    fn get(&self, index: i32) -> savvy::Result<InferEstimateHandle> {
        let idx = parse_1based_index(index, "index")?;
        let est = self.inner.get(idx).cloned().ok_or_else(|| {
            savvy::Error::new(format!(
                "InvalidInput: index {index} out of bounds for EstimateVec of length {}",
                self.inner.len()
            ))
        })?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn with_names(&self, names: StringSexp) -> savvy::Result<Self> {
        let ns: Vec<String> = names.iter().map(str::to_owned).collect();
        let inner = self.inner.with_names(ns).map_err(so_err)?;
        Ok(Self { inner })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn vcov(
        &self,
        vcov: &str,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, 0.05, 0.0, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let rep = self
            .inner
            .vcov_with_policy(req.vcov, req.psd_policy)
            .map_err(so_err)?;
        let names = self.inner.names();
        mat_to_r_matrix(rep.vcov.as_ref(), Some(names), Some(names))
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn vcov_report(
        &self,
        vcov: &str,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, 0.05, 0.0, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let rep = self
            .inner
            .vcov_with_policy(req.vcov, req.psd_policy)
            .map_err(so_err)?;
        joint_vcov_report_to_r(&rep, self.inner.names())
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD and null options"
    )]
    fn joint_wald(
        &self,
        vcov: &str,
        alpha: f64,
        null_scalar: f64,
        null_vec: Option<RealSexp>,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov,
            alpha,
            null_scalar,
            kernel,
            lags,
            bandwidth,
            auto_rule,
            psd_policy,
        )?;
        let null_owned = match null_vec {
            Some(ref v) => Some(validate_unclassed_real_vec(v, "null")?.to_vec()),
            None => None,
        };
        let res = self
            .inner
            .joint_wald(&req, null_owned.as_deref())
            .map_err(so_err)?;
        joint_wald_to_r(&res, self.inner.names())
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD and multiplier options"
    )]
    fn simultaneous_ci(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        n_draws: Sexp,
        seed: Sexp,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let nd = extract_strict_nonneg_usize_sexp(n_draws, "n_draws")?;
        let sd = extract_strict_nonneg_u64_sexp(seed, "seed")?;
        let res = self.inner.simultaneous_ci(&req, nd, sd).map_err(so_err)?;
        simultaneous_ci_to_r(&res)
    }

    fn linear_contrast(
        &self,
        weights: RealSexp,
        label: Option<&str>,
    ) -> savvy::Result<InferEstimateHandle> {
        let ws = validate_unclassed_real_vec(&weights, "weights")?;
        let est = self.inner.linear_contrast(ws, label).map_err(so_err)?;
        Ok(InferEstimateHandle { inner: est })
    }

    fn linear_contrasts(
        &self,
        contrast_mat: RealSexp,
        labels: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        reject_unsupported_s3_class(contrast_mat.get_attrib("class")?, "contrast_mat", false)?;
        let cm = real_matrix_as_mat_ref(&contrast_mat, "contrast_mat")?;
        let lbls = opt_string_vec(labels);
        let inner = self
            .inner
            .linear_contrasts(cm, lbls.as_deref())
            .map_err(so_err)?;
        Ok(Self { inner })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn infer_pointwise(
        &self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<Sexp> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        let out = self.inner.infer_pointwise(&req).map_err(so_err)?;
        inference_vec_to_r(out, Some(self.inner.names()))
    }

    fn summary(&self) -> savvy::Result<Sexp> {
        let rows = self.inner.coefficient_rows();
        let names: Vec<String> = rows.iter().map(|r| r.name.clone()).collect();
        let estimates: Vec<f64> = rows.iter().map(|r| r.estimate).collect();
        let std_errors: Vec<f64> = rows.iter().map(|r| r.std_error).collect();
        let statistics: Vec<f64> = rows.iter().map(|r| r.statistic).collect();
        let p_values: Vec<f64> = rows.iter().map(|r| r.p_value).collect();
        let cis: Vec<ConfInt> = rows.iter().map(|r| r.conf_int).collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(0, "names", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(1, "estimates", named_real_vec(&estimates, &names)?)?;
        out.set_name_and_value(2, "std_errors", named_real_vec(&std_errors, &names)?)?;
        out.set_name_and_value(3, "statistics", named_real_vec(&statistics, &names)?)?;
        out.set_name_and_value(4, "p_values", named_real_vec(&p_values, &names)?)?;
        out.set_name_and_value(5, "conf_int", conf_ints_to_r_matrix(&cis, Some(&names))?)?;
        out.set_name_and_value(
            6,
            "n_root",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_root()))?,
        )?;
        out.set_name_and_value(
            7,
            "support_len",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.support_len()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
impl InferCompareBuilderHandle {
    fn new() -> savvy::Result<Self> {
        Ok(Self {
            requests: Vec::new(),
            bootstrap: None,
            posterior: None,
        })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "savvy C-ABI shim threads explicit HAC/Driscoll-Kraay/TwoWayCluster PSD options"
    )]
    fn add_vcov(
        &mut self,
        vcov: &str,
        alpha: f64,
        null: f64,
        kernel: Option<&str>,
        lags: Option<Sexp>,
        bandwidth: Option<Sexp>,
        auto_rule: Option<&str>,
        psd_policy: Option<&str>,
    ) -> savvy::Result<()> {
        let req = parse_infer_request(
            vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
        )?;
        self.requests.push(req);
        Ok(())
    }

    fn set_bootstrap(
        &mut self,
        bootstrap: &InferBootstrapEstimateHandle,
        ci_method: &str,
    ) -> savvy::Result<()> {
        let method = parse_bootstrap_ci_method(ci_method)?;
        self.bootstrap = Some((bootstrap.inner.clone(), method));
        Ok(())
    }

    fn set_posterior(
        &mut self,
        posterior: &InferPosteriorEstimateHandle,
        interval_kind: &str,
    ) -> savvy::Result<()> {
        let kind = parse_posterior_interval_kind(interval_kind)?;
        self.posterior = Some((posterior.inner.clone(), kind));
        Ok(())
    }

    fn compare_list(&self, estimate: &InferEstimateHandle) -> savvy::Result<Sexp> {
        let boot_ref = self.bootstrap.as_ref().map(|(b, m)| (b, *m));
        let post_ref = self.posterior.as_ref().map(|(p, k)| (p, *k));
        let cmp = compare_inference(&estimate.inner, &self.requests, boot_ref, post_ref)
            .map_err(so_err)?;
        comparison_to_r(&cmp)
    }

    fn compare_json(&self, estimate: &InferEstimateHandle) -> savvy::Result<Sexp> {
        let boot_ref = self.bootstrap.as_ref().map(|(b, m)| (b, *m));
        let post_ref = self.posterior.as_ref().map(|(p, k)| (p, *k));
        let cmp = compare_inference(&estimate.inner, &self.requests, boot_ref, post_ref)
            .map_err(so_err)?;
        comparison_to_json(&cmp)
    }
}

#[savvy]
impl InferRubinMultivarHandle {
    fn to_r(&self) -> savvy::Result<Sexp> {
        rubin_multivar_to_r(&self.inner)
    }

    fn test_d1(&self, null: Option<RealSexp>) -> savvy::Result<Sexp> {
        let null_vec = match null {
            Some(ref v) => validate_unclassed_real_vec(v, "null")?.to_vec(),
            None => vec![0.0; self.inner.dim],
        };
        let res = self.inner.test_d1(&null_vec).map_err(so_err)?;
        rubin_wald_to_r(&res)
    }

    fn test_d1_contrast(
        &self,
        contrast_mat: RealSexp,
        c0: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        reject_unsupported_s3_class(contrast_mat.get_attrib("class")?, "contrast_mat", false)?;
        let cm = real_matrix_as_mat_ref(&contrast_mat, "contrast_mat")?;
        let c0_vec = match c0 {
            Some(ref v) => validate_unclassed_real_vec(v, "c0")?.to_vec(),
            None => vec![0.0; cm.nrows()],
        };
        let res = self.inner.test_d1_contrast(cm, &c0_vec).map_err(so_err)?;
        rubin_wald_to_r(&res)
    }

    fn summary(&self) -> savvy::Result<Sexp> {
        let tbl = self.inner.summary_table();
        let names: Vec<String> = tbl.rows.iter().map(|r| r.name.clone()).collect();
        let estimates: Vec<f64> = tbl.rows.iter().map(|r| r.estimate).collect();
        let std_errors: Vec<f64> = tbl.rows.iter().map(|r| r.std_error).collect();
        let statistics: Vec<f64> = tbl.rows.iter().map(|r| r.statistic).collect();
        let p_values: Vec<f64> = tbl.rows.iter().map(|r| r.p_value).collect();
        let cis: Vec<ConfInt> = tbl.rows.iter().map(|r| r.conf_int).collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(0, "names", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(1, "estimates", named_real_vec(&estimates, &names)?)?;
        out.set_name_and_value(2, "std_errors", named_real_vec(&std_errors, &names)?)?;
        out.set_name_and_value(3, "statistics", named_real_vec(&statistics, &names)?)?;
        out.set_name_and_value(4, "p_values", named_real_vec(&p_values, &names)?)?;
        out.set_name_and_value(5, "conf_int", conf_ints_to_r_matrix(&cis, Some(&names))?)?;
        out.set_name_and_value(
            6,
            "m",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.m))?,
        )?;
        out.set_name_and_value(
            7,
            "dim",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.dim))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_infer_pool_rubin_scalar(
    q: RealSexp,
    u: RealSexp,
    alpha: f64,
    null: f64,
    df_com: Option<f64>,
) -> savvy::Result<Sexp> {
    let qs = validate_unclassed_real_vec(&q, "q")?;
    let us = validate_unclassed_real_vec(&u, "u")?;
    let cfg = parse_rubin_config(alpha, null, df_com)?;
    let res = RubinPool::pool_scalar(qs, us, &cfg).map_err(so_err)?;
    rubin_scalar_to_r(&res)
}

#[allow(
    clippy::too_many_arguments,
    reason = "savvy C-ABI shim threads full InferenceRequest and RubinConfig options"
)]
#[savvy]
fn rs_infer_pool_rubin_estimates(
    batch: &InferEstimateVecBuilderHandle,
    vcov: &str,
    alpha: f64,
    null: f64,
    df_com: Option<f64>,
    psd_policy: Option<&str>,
    kernel: Option<&str>,
    lags: Option<Sexp>,
    bandwidth: Option<Sexp>,
    auto_rule: Option<&str>,
) -> savvy::Result<Sexp> {
    let req = parse_infer_request(
        vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
    )?;
    let cfg = parse_rubin_config(alpha, null, df_com)?;
    let res = RubinPool::pool_estimates(&batch.items, &req, &cfg).map_err(so_err)?;
    rubin_scalar_to_r(&res)
}

#[savvy]
fn rs_infer_pool_rubin_multivar(
    q_mat: RealSexp,
    u_list: ListSexp,
    alpha: f64,
    null: f64,
    names: Option<StringSexp>,
    df_com: Option<f64>,
) -> savvy::Result<InferRubinMultivarHandle> {
    let q_cols = extract_q_cols_from_r_matrix(&q_mat)?;
    let u_mats = extract_u_mats_from_r_list(&u_list)?;
    let name_vec = opt_string_vec(names);
    let cfg = parse_rubin_config(alpha, null, df_com)?;
    let inner =
        RubinPool::pool_multivar(&q_cols, &u_mats, name_vec.as_deref(), &cfg).map_err(so_err)?;
    Ok(InferRubinMultivarHandle { inner })
}

#[allow(
    clippy::too_many_arguments,
    reason = "savvy C-ABI shim threads full InferenceRequest and RubinConfig options"
)]
#[savvy]
fn rs_infer_pool_rubin_estimate_vecs(
    vecs: &InferEstimateVecListBuilderHandle,
    vcov: &str,
    alpha: f64,
    null: f64,
    df_com: Option<f64>,
    psd_policy: Option<&str>,
    kernel: Option<&str>,
    lags: Option<Sexp>,
    bandwidth: Option<Sexp>,
    auto_rule: Option<&str>,
) -> savvy::Result<InferRubinMultivarHandle> {
    let req = parse_infer_request(
        vcov, alpha, null, kernel, lags, bandwidth, auto_rule, psd_policy,
    )?;
    let cfg = parse_rubin_config(alpha, null, df_com)?;
    let inner = RubinPool::pool_estimate_vecs(&vecs.items, req.vcov, req.psd_policy, &cfg)
        .map_err(so_err)?;
    Ok(InferRubinMultivarHandle { inner })
}

#[savvy]
fn rs_infer_pool_rubin_d1(
    q_mat: RealSexp,
    u_list: ListSexp,
    alpha: f64,
    null_vec: Option<RealSexp>,
    df_com: Option<f64>,
) -> savvy::Result<Sexp> {
    let q_cols = extract_q_cols_from_r_matrix(&q_mat)?;
    let u_mats = extract_u_mats_from_r_list(&u_list)?;
    let k = q_cols.first().map_or(0, Col::len);
    let null_v = match null_vec {
        Some(ref v) => validate_unclassed_real_vec(v, "null")?.to_vec(),
        None => vec![0.0; k],
    };
    let cfg = parse_rubin_config(alpha, 0.0, df_com)?;
    let res = RubinPool::pool_d1(&q_cols, &u_mats, &null_v, &cfg).map_err(so_err)?;
    rubin_wald_to_r(&res)
}

#[savvy]
fn rs_infer_pool_rubin_d2(d_stats: RealSexp, k: Sexp) -> savvy::Result<Sexp> {
    let ds = validate_unclassed_real_vec(&d_stats, "d_stats")?;
    let k_u = extract_strict_nonneg_usize_sexp(k, "k")?;
    let res = RubinPool::pool_d2(ds, k_u).map_err(so_err)?;
    rubin_wald_to_r(&res)
}

#[allow(
    clippy::too_many_arguments,
    reason = "savvy C-ABI shim threads full InferenceRequest options for D2 pooling"
)]
#[savvy]
fn rs_infer_pool_rubin_d2_estimate_vecs(
    vecs: &InferEstimateVecListBuilderHandle,
    vcov: &str,
    alpha: f64,
    null_vec: Option<RealSexp>,
    psd_policy: Option<&str>,
    kernel: Option<&str>,
    lags: Option<Sexp>,
    bandwidth: Option<Sexp>,
    auto_rule: Option<&str>,
) -> savvy::Result<Sexp> {
    let k = vecs.items.first().map_or(0, EstimateVec::len);
    let null_v = match null_vec {
        Some(ref v) => validate_unclassed_real_vec(v, "null")?.to_vec(),
        None => vec![0.0; k],
    };
    let req = parse_infer_request(
        vcov, alpha, 0.0, kernel, lags, bandwidth, auto_rule, psd_policy,
    )?;
    let res = RubinPool::pool_d2_estimate_vecs(&vecs.items, &null_v, req.vcov, req.alpha)
        .map_err(so_err)?;
    rubin_wald_to_r(&res)
}
