//! Panel econometrics, multi-equation systems, staggered DiD, synthetic DiD/ASCM,
//! and panel/IV/RDD diagnostic tests (`so-panel`) via `savvy`.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with full panel configuration options"
)]

use savvy::{
    savvy, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_core::{ConfInt, MissingPolicy, Weights};
use so_dist::{ContinuousDist, StudentT};
use so_formula::{Formula, FormulaEncoding};
use so_linalg::{HdfeSpec, Mat, MatRef};
use so_panel::{
    c_statistic, endogeneity_c_statistic, hausman_test, pesaran_cd_test, rdd_density_test,
    AugSynthConfig, AugSynthFit, AugmentedSynth, BetweenModel, BorusyakConfig, BorusyakFit,
    BorusyakImputation, DynamicPanelConfig, DynamicPanelGmm, DynamicPanelGmmFit,
    DynamicPanelMethod, EquationFit, EventStudy, EventStudyConfig, EventStudyFit,
    EventTimeEstimate, FamaMacBeth, FamaMacBethConfig, FamaMacBethFit, FamaMacBethSeMethod,
    FeOlsConfig, FeOlsFit, FeOlsModel, FirstDifferenceModel, HonestDidMethod, HonestDidResult,
    HonestDidSensitivity, IvConfig, IvEstimator, IvFit, IvModel, PanelLinearConfig, PanelLinearFit,
    PanelVcovSpec, PooledOlsModel, PreparedFeOls, RandomEffectsConfig, RandomEffectsFit,
    RandomEffectsModel, ReVarianceMethod, SdidConfig, SdidFit, SdidSeMethod, SunAbraham,
    SunAbrahamConfig, SunAbrahamFit, SurConfig, SurFit, SurModel, SyntheticDid, SystemEquation,
    ThreeSlsFit, ThreeSlsModel,
};
use so_special::norm_isf;

use crate::convert::{
    conf_int_to_r, confint_matrix, extract_opt_weights, hypothesis_test_to_r, level_to_alpha,
    mat_to_r_matrix, named_real_vec, opt_real_vec, opt_string_vec, parse_hac_kernel, parse_weights,
    scalar_bool, so_err, usize_to_i32, weight_kind_label,
};
use crate::na_bridge::{
    classify_real, extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy,
    extract_r_table, extract_real_vec_for_policy, is_r_na_int, parse_missing_policy,
    real_matrix_as_mat_ref, validate_finite_real_slice, validate_nonneg_usize,
    validate_nonneg_usize_sexp, validate_opt_first_treat_sexp, validate_positive_usize,
    validate_scalar_f64, validate_seed, RealSentinel,
};

// ============================================================================
// Parsing & marshaling helpers
// ============================================================================

fn parse_opt_nonneg_usize(val: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match val {
        None => Ok(None),
        Some(v) => Ok(Some(validate_nonneg_usize(v, name)?)),
    }
}

fn parse_opt_positive_usize(val: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match val {
        None => Ok(None),
        Some(v) => Ok(Some(validate_positive_usize(v, name)?)),
    }
}

fn parse_opt_scalar_f64(val: Option<f64>, name: &str) -> savvy::Result<Option<f64>> {
    match val {
        None => Ok(None),
        Some(v) => Ok(Some(validate_scalar_f64(v, name)?)),
    }
}

fn parse_isize_i32(val: i32, name: &str) -> savvy::Result<isize> {
    if is_r_na_int(val) {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a finite integer (found NA_integer_)"
        )));
    }
    Ok(val as isize)
}

fn parse_opt_isize_i32(val: Option<i32>, name: &str) -> savvy::Result<Option<isize>> {
    match val {
        None => Ok(None),
        Some(v) => Ok(Some(parse_isize_i32(v, name)?)),
    }
}

fn isize_to_i32(v: isize) -> i32 {
    i32::try_from(v).unwrap_or(if v < 0 { i32::MIN + 1 } else { i32::MAX })
}

fn opt_sexp_to_time_ids(time_ids: Option<Sexp>) -> savvy::Result<Option<Vec<usize>>> {
    match time_ids {
        None => Ok(None),
        Some(sexp) if sexp.is_null() => Ok(None),
        Some(sexp) => Ok(Some(validate_nonneg_usize_sexp(sexp, "time_ids")?)),
    }
}

fn extract_cluster_ways(sexp: Sexp, name: &str) -> savvy::Result<Vec<Vec<usize>>> {
    if sexp.is_null() {
        return Err(savvy::Error::new(format!(
            "`{name}` must not be NULL when clustering is requested"
        )));
    }
    match sexp.into_typed() {
        TypedSexp::List(list) => {
            if list.is_empty() {
                return Err(savvy::Error::new(format!(
                    "`{name}` list must contain at least one cluster grouping vector"
                )));
            }
            let mut ways = Vec::with_capacity(list.len());
            for (idx, (_, elem)) in list.iter().enumerate() {
                ways.push(extract_group_ids(elem, &format!("{name}[[{}]]", idx + 1))?);
            }
            Ok(ways)
        }
        other => Ok(vec![extract_group_ids(Sexp(other.into()), name)?]),
    }
}

fn extract_fe_list(fe_groups: Option<ListSexp>) -> savvy::Result<Vec<Vec<usize>>> {
    match fe_groups {
        None => Ok(Vec::new()),
        Some(lst) => {
            let mut fe_vecs = Vec::with_capacity(lst.len());
            for (idx, (_, sexp)) in lst.iter().enumerate() {
                fe_vecs.push(extract_group_ids(
                    sexp,
                    &format!("fe_groups[[{}]]", idx + 1),
                )?);
            }
            Ok(fe_vecs)
        }
    }
}

fn validate_1based_index_scalar(val: i32, name: &str, max_bound: usize) -> savvy::Result<usize> {
    let idx_1 = validate_positive_usize(val, name)?;
    if idx_1 > max_bound {
        return Err(savvy::Error::new(format!(
            "`{name}` ({idx_1}) exceeds 1-based upper bound ({max_bound})"
        )));
    }
    Ok(idx_1 - 1)
}

fn validate_positive_1based_indices(
    sexp: Sexp,
    name: &str,
    max_bound: usize,
) -> savvy::Result<Vec<usize>> {
    let raw = validate_nonneg_usize_sexp(sexp, name)?;
    if raw.is_empty() {
        return Err(savvy::Error::new(format!(
            "`{name}` must contain at least one 1-based index"
        )));
    }
    let mut out = Vec::with_capacity(raw.len());
    for &idx_1 in &raw {
        if idx_1 == 0 || idx_1 > max_bound {
            return Err(savvy::Error::new(format!(
                "`{name}` index {idx_1} is out of 1-based range 1..={max_bound}"
            )));
        }
        out.push(idx_1 - 1);
    }
    Ok(out)
}

fn build_panel_vcov(
    vcov_type: &str,
    cluster: Option<Sexp>,
    time_ids: Option<Vec<usize>>,
    lags: Option<i32>,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
) -> savvy::Result<PanelVcovSpec> {
    let lags_u = parse_opt_nonneg_usize(lags, "lags")?;
    match vcov_type.to_ascii_lowercase().as_str() {
        "ols" | "iid" | "classical" | "homoskedastic" | "nonrobust" | "unadjusted" => {
            Ok(PanelVcovSpec::Homoskedastic)
        }
        "hc0" => Ok(PanelVcovSpec::HC0),
        "hc1" | "robust" | "heteroskedastic" => Ok(PanelVcovSpec::HC1),
        "hc2" => Ok(PanelVcovSpec::HC2),
        "hc3" => Ok(PanelVcovSpec::HC3),
        "hc4" => Ok(PanelVcovSpec::HC4),
        "hac" | "nw" | "newey_west" | "newey-west" => Ok(PanelVcovSpec::Hac {
            kernel: parse_hac_kernel(hac_kernel)?,
            lags: lags_u,
        }),
        "cluster" | "clustered" | "cl" | "one_way_cluster" | "one-way-cluster"
        | "onewaycluster" => {
            let sexp = cluster.ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'Cluster' requires a non-NULL `cluster` vector or list of vectors",
                )
            })?;
            let mut ways = extract_cluster_ways(sexp, "cluster")?;
            if ways.len() == 1 {
                Ok(PanelVcovSpec::OneWayCluster {
                    clusters: ways.swap_remove(0),
                    small_sample_correction,
                })
            } else {
                Ok(PanelVcovSpec::MultiWayCluster {
                    clusters: ways,
                    small_sample_correction,
                    clip_psd,
                })
            }
        }
        "multi_way_cluster" | "multi-way-cluster" | "multiway_cluster" | "multiwaycluster"
        | "multiway" | "twoway_cluster" | "two_way_cluster" | "two-way-cluster" => {
            let sexp = cluster.ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'MultiWayCluster' requires a non-NULL `cluster` list of grouping vectors",
                )
            })?;
            let ways = extract_cluster_ways(sexp, "cluster")?;
            Ok(PanelVcovSpec::MultiWayCluster {
                clusters: ways,
                small_sample_correction,
                clip_psd,
            })
        }
        "driscoll_kraay" | "driscoll-kraay" | "driscollkraay" | "dk" => {
            let tids = time_ids.ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'DriscollKraay' requires a non-NULL `time_ids` period vector",
                )
            })?;
            Ok(PanelVcovSpec::DriscollKraay {
                time_ids: tids,
                lags: lags_u,
            })
        }
        other => Err(savvy::Error::new(format!(
            "invalid panel vcov `{other}` (expected 'OLS', 'HC0', 'HC1', 'HC2', 'HC3', 'HC4', 'HAC', 'Cluster', 'MultiWayCluster', or 'DriscollKraay')"
        ))),
    }
}

fn parse_re_method(name: &str) -> savvy::Result<ReVarianceMethod> {
    match name.to_ascii_lowercase().as_str() {
        "swamy_arora" | "swamy-arora" | "sa" => Ok(ReVarianceMethod::SwamyArora),
        "wallace_hussain" | "wallace-hussain" | "wh" => Ok(ReVarianceMethod::WallaceHussain),
        "nerlove" => Ok(ReVarianceMethod::Nerlove),
        other => Err(savvy::Error::new(format!(
            "invalid random-effects variance method `{other}` (expected 'swamy_arora', 'wallace_hussain', or 'nerlove')"
        ))),
    }
}

fn parse_dynamic_panel_method(name: &str) -> savvy::Result<DynamicPanelMethod> {
    match name.to_ascii_lowercase().as_str() {
        "difference" | "diff" | "ab" | "arellano_bond" | "arellano-bond" => {
            Ok(DynamicPanelMethod::Difference)
        }
        "system" | "sys" | "bb" | "blundell_bond" | "blundell-bond" => {
            Ok(DynamicPanelMethod::System)
        }
        other => Err(savvy::Error::new(format!(
            "invalid dynamic panel GMM method `{other}` (expected 'difference' or 'system')"
        ))),
    }
}

fn parse_fm_se_method(name: &str) -> savvy::Result<FamaMacBethSeMethod> {
    match name.to_ascii_lowercase().as_str() {
        "fama_macbeth" | "fama-macbeth" | "fm" | "classical" => {
            Ok(FamaMacBethSeMethod::FamaMacBeth)
        }
        "newey_west" | "newey-west" | "nw" | "hac" => Ok(FamaMacBethSeMethod::NeweyWest),
        "shanken" => Ok(FamaMacBethSeMethod::Shanken),
        other => Err(savvy::Error::new(format!(
            "invalid Fama-MacBeth SE method `{other}` (expected 'fama_macbeth', 'newey_west', or 'shanken')"
        ))),
    }
}

fn parse_sdid_se_method(name: &str) -> savvy::Result<SdidSeMethod> {
    match name.to_ascii_lowercase().as_str() {
        "placebo" => Ok(SdidSeMethod::Placebo),
        "jackknife" | "jk" => Ok(SdidSeMethod::Jackknife),
        "bootstrap" | "boot" => Ok(SdidSeMethod::Bootstrap),
        other => Err(savvy::Error::new(format!(
            "invalid SDID se_method `{other}` (expected 'placebo', 'jackknife', or 'bootstrap')"
        ))),
    }
}

fn parse_iv_estimator(name: &str, fuller_alpha: f64, gmm_steps: i32) -> savvy::Result<IvEstimator> {
    match name.to_ascii_lowercase().as_str() {
        "2sls" | "tsls" | "twosls" => Ok(IvEstimator::TwoSls),
        "liml" => Ok(IvEstimator::Liml),
        "fuller" => {
            let alpha = validate_scalar_f64(fuller_alpha, "fuller_alpha")?;
            Ok(IvEstimator::Fuller(alpha))
        }
        "jive" | "jive1" => Ok(IvEstimator::Jive),
        "ujive" => Ok(IvEstimator::Ujive),
        "gmm" | "gmm2s" | "two_step_gmm" => {
            let steps = validate_positive_usize(gmm_steps, "gmm_steps")?;
            Ok(IvEstimator::Gmm { steps })
        }
        "cue" | "gmm_cue" => Ok(IvEstimator::Cue),
        other => Err(savvy::Error::new(format!(
            "invalid IV estimator `{other}` (expected '2sls', 'liml', 'fuller', 'jive', 'ujive', 'gmm', or 'cue')"
        ))),
    }
}

fn iv_estimator_label(est: IvEstimator) -> String {
    match est {
        IvEstimator::TwoSls => "2sls".to_owned(),
        IvEstimator::Liml => "liml".to_owned(),
        IvEstimator::Fuller(a) => format!("fuller({a})"),
        IvEstimator::Jive => "jive".to_owned(),
        IvEstimator::Ujive => "ujive".to_owned(),
        IvEstimator::Gmm { steps } => format!("gmm({steps})"),
        IvEstimator::Cue => "cue".to_owned(),
    }
}

fn compute_iv_fitted_values(
    x_exog: Option<MatRef<'_, f64>>,
    x_endog: MatRef<'_, f64>,
    weights_retained: &Weights,
    fe_groups_retained: Option<&[Vec<usize>]>,
    drop_singletons: bool,
    coefficients: &[f64],
) -> savvy::Result<Vec<f64>> {
    let n = x_endog.nrows();
    let k1 = x_exog.map_or(0, |m| m.ncols());
    let k2 = x_endog.ncols();
    let active_indices: Vec<usize> = match fe_groups_retained {
        Some(fes) if !fes.is_empty() => {
            let fe_refs: Vec<&[usize]> = fes.iter().map(Vec::as_slice).collect();
            let mut spec = HdfeSpec::new(&fe_refs)
                .map_err(so_err)?
                .with_drop_singletons(drop_singletons);
            if !weights_retained.is_uniform() {
                spec = spec.with_typed_weights(weights_retained).map_err(so_err)?;
            }
            let hdfe = spec.prepare().map_err(so_err)?;
            hdfe.active_indices().to_vec()
        }
        _ => match weights_retained.as_slice() {
            Some(w) => w
                .iter()
                .enumerate()
                .filter_map(|(i, &wi)| (wi > 0.0).then_some(i))
                .collect(),
            None => (0..n).collect(),
        },
    };
    let mut fitted = Vec::with_capacity(active_indices.len());
    for orig_i in active_indices {
        let mut val = 0.0_f64;
        if let Some(xe) = x_exog {
            for j in 0..k1 {
                val += xe[(orig_i, j)] * coefficients[j];
            }
        }
        for j in 0..k2 {
            val += x_endog[(orig_i, j)] * coefficients[k1 + j];
        }
        fitted.push(val);
    }
    Ok(fitted)
}

fn validate_outcome_vec(
    name: &str,
    data: &[f64],
    expected_len: usize,
    allow_missing: bool,
) -> savvy::Result<Vec<f64>> {
    if data.len() != expected_len {
        return Err(savvy::Error::new(format!(
            "`{name}` length ({}) does not match expected observation count ({expected_len})",
            data.len()
        )));
    }
    if !allow_missing {
        return Ok(validate_finite_real_slice(name, data)?.to_vec());
    }
    let mut out = Vec::with_capacity(data.len());
    for (idx, &v) in data.iter().enumerate() {
        match classify_real(v) {
            RealSentinel::Finite => out.push(v),
            RealSentinel::NaReal | RealSentinel::Nan => out.push(f64::NAN),
            RealSentinel::Infinite => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `{name}` at 1-based index {}: found Inf/-Inf",
                    idx + 1
                )));
            }
        }
    }
    Ok(out)
}

fn extract_multi_outcomes_sexp(
    ys: Sexp,
    n_obs: usize,
    allow_missing: bool,
) -> savvy::Result<Vec<Vec<f64>>> {
    match ys.into_typed() {
        TypedSexp::Real(r) => {
            if let Some(dim) = r.get_dim() {
                if dim.len() != 2 {
                    return Err(savvy::Error::new(format!(
                        "`ys` must be a 2D numeric matrix or list of numeric vectors, got {}-dimensional array",
                        dim.len()
                    )));
                }
                let nrow = usize::try_from(dim[0]).map_err(|_| {
                    savvy::Error::new(format!("`ys` has invalid row count {}", dim[0]))
                })?;
                let ncol = usize::try_from(dim[1]).map_err(|_| {
                    savvy::Error::new(format!("`ys` has invalid column count {}", dim[1]))
                })?;
                if nrow != n_obs || ncol == 0 {
                    return Err(savvy::Error::new(format!(
                        "`ys` matrix dimensions ({nrow} x {ncol}) must have {n_obs} rows and >= 1 column"
                    )));
                }
                let slice = r.as_slice();
                let mut out = Vec::with_capacity(ncol);
                for j in 0..ncol {
                    let col_slice = &slice[(j * nrow)..((j + 1) * nrow)];
                    out.push(validate_outcome_vec(
                        &format!("ys[, {}]", j + 1),
                        col_slice,
                        n_obs,
                        allow_missing,
                    )?);
                }
                Ok(out)
            } else {
                Ok(vec![validate_outcome_vec(
                    "ys",
                    r.as_slice(),
                    n_obs,
                    allow_missing,
                )?])
            }
        }
        TypedSexp::List(lst) => {
            if lst.is_empty() {
                return Err(savvy::Error::new(
                    "`ys` list must contain at least one numeric outcome vector",
                ));
            }
            let mut out = Vec::with_capacity(lst.len());
            for (idx, (_, elem)) in lst.iter().enumerate() {
                let r = RealSexp::try_from(elem).map_err(|_| {
                    savvy::Error::new(format!("`ys[[{}]]` must be a numeric vector", idx + 1))
                })?;
                out.push(validate_outcome_vec(
                    &format!("ys[[{}]]", idx + 1),
                    r.as_slice(),
                    n_obs,
                    allow_missing,
                )?);
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`ys` must be a numeric matrix or list of numeric vectors, got `{ty_name}`"
            )))
        }
    }
}

struct ExtractedEquation {
    name: String,
    y: RealSexp,
    x: RealSexp,
    col_names: Option<Vec<String>>,
}

fn extract_system_equations(equations: ListSexp) -> savvy::Result<Vec<ExtractedEquation>> {
    if equations.is_empty() {
        return Err(savvy::Error::new(
            "`equations` must contain at least one equation specification",
        ));
    }
    let mut out = Vec::with_capacity(equations.len());
    for (idx, (outer_name, elem)) in equations.iter().enumerate() {
        let eq_list = ListSexp::try_from(elem).map_err(|_| {
            savvy::Error::new(format!(
                "`equations[[{}]]` must be a named list containing `y` and `x`",
                idx + 1
            ))
        })?;
        let mut eq_name: Option<String> = None;
        let mut y_opt: Option<RealSexp> = None;
        let mut x_opt: Option<RealSexp> = None;
        let mut col_names: Option<Vec<String>> = None;

        for (k, v) in eq_list.iter() {
            match k {
                "name" => {
                    if !v.is_null() {
                        let s = StringSexp::try_from(v).map_err(|_| {
                            savvy::Error::new(format!(
                                "`equations[[{}]]$name` must be a character string",
                                idx + 1
                            ))
                        })?;
                        if let Some(first) = s.iter().next() {
                            if !first.is_na() && !first.is_empty() {
                                eq_name = Some(first.to_owned());
                            }
                        }
                    }
                }
                "y" => {
                    y_opt = Some(RealSexp::try_from(v).map_err(|_| {
                        savvy::Error::new(format!(
                            "`equations[[{}]]$y` must be a numeric vector",
                            idx + 1
                        ))
                    })?);
                }
                "x" => {
                    x_opt = Some(RealSexp::try_from(v).map_err(|_| {
                        savvy::Error::new(format!(
                            "`equations[[{}]]$x` must be a numeric matrix",
                            idx + 1
                        ))
                    })?);
                }
                "col_names" if !v.is_null() => {
                    let s = StringSexp::try_from(v).map_err(|_| {
                        savvy::Error::new(format!(
                            "`equations[[{}]]$col_names` must be a character vector",
                            idx + 1
                        ))
                    })?;
                    let mut names = Vec::with_capacity(s.len());
                    for (c_idx, cname) in s.iter().enumerate() {
                        if cname.is_na() || cname.is_empty() {
                            names.push(format!("x{}", c_idx + 1));
                        } else {
                            names.push(cname.to_owned());
                        }
                    }
                    col_names = Some(names);
                }
                _ => {}
            }
        }

        let name = match eq_name {
            Some(n) => n,
            None if !outer_name.is_empty() => outer_name.to_owned(),
            None => format!("eq{}", idx + 1),
        };
        let y = y_opt.ok_or_else(|| {
            savvy::Error::new(format!("equation `{name}` is missing required field `y`"))
        })?;
        let x = x_opt.ok_or_else(|| {
            savvy::Error::new(format!("equation `{name}` is missing required field `x`"))
        })?;
        out.push(ExtractedEquation {
            name,
            y,
            x,
            col_names,
        });
    }
    Ok(out)
}

// ============================================================================
// Result converters -> R lists
// ============================================================================

fn conf_ints_to_r_matrix(names: &[String], cis: &[ConfInt], level: f64) -> savvy::Result<Sexp> {
    let lower: Vec<f64> = cis.iter().map(|c| c.lower).collect();
    let upper: Vec<f64> = cis.iter().map(|c| c.upper).collect();
    confint_matrix(names, &lower, &upper, level)
}

fn event_time_estimates_to_r(ests: &[EventTimeEstimate]) -> savvy::Result<Sexp> {
    let event_times: Vec<i32> = ests.iter().map(|e| isize_to_i32(e.event_time)).collect();
    let estimates: Vec<f64> = ests.iter().map(|e| e.estimate).collect();
    let std_errors: Vec<f64> = ests.iter().map(|e| e.std_error).collect();
    let statistics: Vec<f64> = ests.iter().map(|e| e.statistic).collect();
    let p_values: Vec<f64> = ests.iter().map(|e| e.p_value).collect();
    let conf_low: Vec<f64> = ests.iter().map(|e| e.conf_int.lower).collect();
    let conf_high: Vec<f64> = ests.iter().map(|e| e.conf_int.upper).collect();

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "event_time",
        OwnedIntegerSexp::try_from_slice(&event_times)?,
    )?;
    out.set_name_and_value(1, "estimate", OwnedRealSexp::try_from_slice(&estimates)?)?;
    out.set_name_and_value(2, "std_error", OwnedRealSexp::try_from_slice(&std_errors)?)?;
    out.set_name_and_value(3, "statistic", OwnedRealSexp::try_from_slice(&statistics)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_slice(&p_values)?)?;
    out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&conf_low)?)?;
    out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&conf_high)?)?;
    Ok(out.into())
}

fn equation_fits_to_r(eqs: &[EquationFit], level: f64) -> savvy::Result<Sexp> {
    let mut list = OwnedListSexp::new(eqs.len(), true)?;
    for (idx, eq) in eqs.iter().enumerate() {
        let mut item = OwnedListSexp::new(9, true)?;
        item.set_name_and_value(0, "name", OwnedStringSexp::try_from_scalar(&eq.name)?)?;
        item.set_name_and_value(
            1,
            "coefficients",
            named_real_vec(&eq.coefficients, &eq.col_names)?,
        )?;
        item.set_name_and_value(
            2,
            "std_errors",
            named_real_vec(&eq.std_errors, &eq.col_names)?,
        )?;
        item.set_name_and_value(3, "t_values", named_real_vec(&eq.t_values, &eq.col_names)?)?;
        item.set_name_and_value(4, "p_values", named_real_vec(&eq.p_values, &eq.col_names)?)?;
        item.set_name_and_value(
            5,
            "conf_int",
            conf_ints_to_r_matrix(&eq.col_names, &eq.conf_int, level)?,
        )?;
        item.set_name_and_value(
            6,
            "residuals",
            OwnedRealSexp::try_from_slice(&eq.residuals)?,
        )?;
        item.set_name_and_value(
            7,
            "r_squared",
            OwnedRealSexp::try_from_scalar(eq.r_squared)?,
        )?;
        item.set_name_and_value(
            8,
            "col_names",
            OwnedStringSexp::try_from_slice(&eq.col_names)?,
        )?;
        list.set_name_and_value(idx, &eq.name, item)?;
    }
    Ok(list.into())
}

fn panel_linear_fit_to_r(fit: PanelLinearFit, level: f64) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let vcov_label = fit.vcov_kind.to_string();
    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(
        0,
        "estimator_name",
        OwnedStringSexp::try_from_scalar(&fit.estimator_name)?,
    )?;
    out.set_name_and_value(
        1,
        "coefficients",
        named_real_vec(&fit.coefficients, &fit.col_names)?,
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
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(vcov_label)?,
    )?;
    out.set_name_and_value(
        4,
        "std_errors",
        named_real_vec(&fit.std_errors, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        5,
        "t_values",
        named_real_vec(&fit.t_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        6,
        "p_values",
        named_real_vec(&fit.p_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        7,
        "conf_int",
        conf_ints_to_r_matrix(&fit.col_names, &fit.conf_int, level)?,
    )?;
    out.set_name_and_value(
        8,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(9, "rss", OwnedRealSexp::try_from_scalar(fit.rss)?)?;
    out.set_name_and_value(10, "sigma", OwnedRealSexp::try_from_scalar(fit.sigma)?)?;
    out.set_name_and_value(
        11,
        "r_squared",
        OwnedRealSexp::try_from_scalar(fit.r_squared)?,
    )?;
    out.set_name_and_value(
        12,
        "adj_r_squared",
        OwnedRealSexp::try_from_scalar(fit.adj_r_squared)?,
    )?;
    out.set_name_and_value(
        13,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        14,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.rank))?,
    )?;
    out.set_name_and_value(
        15,
        "df_resid",
        OwnedRealSexp::try_from_scalar(fit.df_resid)?,
    )?;
    out.set_name_and_value(
        16,
        "col_names",
        OwnedStringSexp::try_from_slice(&fit.col_names)?,
    )?;
    out.set_name_and_value(
        17,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(18, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(19, "stat_kind", OwnedStringSexp::try_from_scalar("t")?)?;
    Ok(out.into())
}

fn random_effects_fit_to_r(fit: RandomEffectsFit, level: f64) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let vcov_label = fit.vcov_kind.to_string();
    let method_label = match fit.method {
        ReVarianceMethod::SwamyArora => "swamy_arora",
        ReVarianceMethod::WallaceHussain => "wallace_hussain",
        ReVarianceMethod::Nerlove => "nerlove",
    };
    let mut out = OwnedListSexp::new(28, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.coefficients, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        1,
        "vcov",
        mat_to_r_matrix(
            fit.vcov.as_ref(),
            Some(&fit.col_names),
            Some(&fit.col_names),
        )?,
    )?;
    out.set_name_and_value(
        2,
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(vcov_label)?,
    )?;
    out.set_name_and_value(
        3,
        "std_errors",
        named_real_vec(&fit.std_errors, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        4,
        "t_values",
        named_real_vec(&fit.t_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        5,
        "p_values",
        named_real_vec(&fit.p_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        6,
        "conf_int",
        conf_ints_to_r_matrix(&fit.col_names, &fit.conf_int, level)?,
    )?;
    out.set_name_and_value(7, "sigma_u2", OwnedRealSexp::try_from_scalar(fit.sigma_u2)?)?;
    out.set_name_and_value(
        8,
        "sigma_alpha2",
        OwnedRealSexp::try_from_scalar(fit.sigma_alpha2)?,
    )?;
    out.set_name_and_value(9, "rho", OwnedRealSexp::try_from_scalar(fit.rho)?)?;
    out.set_name_and_value(
        10,
        "theta_mean",
        OwnedRealSexp::try_from_scalar(fit.theta_mean)?,
    )?;
    out.set_name_and_value(
        11,
        "theta_min",
        OwnedRealSexp::try_from_scalar(fit.theta_min)?,
    )?;
    out.set_name_and_value(
        12,
        "theta_max",
        OwnedRealSexp::try_from_scalar(fit.theta_max)?,
    )?;
    out.set_name_and_value(
        13,
        "r2_overall",
        OwnedRealSexp::try_from_scalar(fit.r2_overall)?,
    )?;
    out.set_name_and_value(
        14,
        "r2_within",
        OwnedRealSexp::try_from_scalar(fit.r2_within)?,
    )?;
    out.set_name_and_value(
        15,
        "r2_between",
        OwnedRealSexp::try_from_scalar(fit.r2_between)?,
    )?;
    out.set_name_and_value(16, "r2_gls", OwnedRealSexp::try_from_scalar(fit.r2_gls)?)?;
    out.set_name_and_value(
        17,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(
        18,
        "gls_residuals",
        OwnedRealSexp::try_from_slice(&fit.gls_residuals)?,
    )?;
    out.set_name_and_value(
        19,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        20,
        "n_entities",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_entities))?,
    )?;
    out.set_name_and_value(
        21,
        "df_resid",
        OwnedRealSexp::try_from_scalar(fit.df_resid)?,
    )?;
    out.set_name_and_value(
        22,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.rank))?,
    )?;
    out.set_name_and_value(
        23,
        "method",
        OwnedStringSexp::try_from_scalar(method_label)?,
    )?;
    out.set_name_and_value(
        24,
        "col_names",
        OwnedStringSexp::try_from_slice(&fit.col_names)?,
    )?;
    out.set_name_and_value(
        25,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(26, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(27, "stat_kind", OwnedStringSexp::try_from_scalar("t")?)?;
    Ok(out.into())
}

fn dynamic_panel_fit_to_r(fit: DynamicPanelGmmFit, level: f64) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let method_label = match fit.method {
        DynamicPanelMethod::Difference => "difference",
        DynamicPanelMethod::System => "system",
    };
    let mut out = OwnedListSexp::new(22, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.coefficients, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        1,
        "step1_coefficients",
        named_real_vec(&fit.step1_coefficients, &fit.col_names)?,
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
        "vcov_naive",
        mat_to_r_matrix(
            fit.vcov_naive.as_ref(),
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
        conf_ints_to_r_matrix(&fit.col_names, &fit.conf_int, level)?,
    )?;
    match fit.hansen_j {
        Some(ht) => out.set_name_and_value(8, "hansen_j", hypothesis_test_to_r(ht)?)?,
        None => out.set_name_and_value(8, "hansen_j", NullSexp)?,
    }
    match fit.ar1_test {
        Some(ht) => out.set_name_and_value(9, "ar1_test", hypothesis_test_to_r(ht)?)?,
        None => out.set_name_and_value(9, "ar1_test", NullSexp)?,
    }
    match fit.ar2_test {
        Some(ht) => out.set_name_and_value(10, "ar2_test", hypothesis_test_to_r(ht)?)?,
        None => out.set_name_and_value(10, "ar2_test", NullSexp)?,
    }
    out.set_name_and_value(
        11,
        "n_entities",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_entities))?,
    )?;
    out.set_name_and_value(
        12,
        "n_diff_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_diff_obs))?,
    )?;
    out.set_name_and_value(
        13,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_total_obs))?,
    )?;
    out.set_name_and_value(
        14,
        "n_instruments",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_instruments))?,
    )?;
    out.set_name_and_value(
        15,
        "method",
        OwnedStringSexp::try_from_scalar(method_label)?,
    )?;
    out.set_name_and_value(16, "two_step", scalar_bool(fit.two_step)?)?;
    out.set_name_and_value(
        17,
        "windmeijer_applied",
        scalar_bool(fit.windmeijer_applied)?,
    )?;
    out.set_name_and_value(
        18,
        "col_names",
        OwnedStringSexp::try_from_slice(&fit.col_names)?,
    )?;
    out.set_name_and_value(
        19,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(20, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(21, "stat_kind", OwnedStringSexp::try_from_scalar("z")?)?;
    Ok(out.into())
}

fn fama_macbeth_fit_to_r(fit: FamaMacBethFit, level: f64) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let se_label = match fit.se_method {
        FamaMacBethSeMethod::FamaMacBeth => "fama_macbeth",
        FamaMacBethSeMethod::NeweyWest => "newey_west",
        FamaMacBethSeMethod::Shanken => "shanken",
    };
    let factor_names: Vec<String> = if fit.param_names.len() == fit.n_factors + 1 {
        fit.param_names[1..].to_vec()
    } else {
        fit.param_names.clone()
    };
    let mut out = OwnedListSexp::new(26, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.risk_premia, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        1,
        "risk_premia",
        named_real_vec(&fit.risk_premia, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        2,
        "vcov",
        mat_to_r_matrix(
            fit.vcov.as_ref(),
            Some(&fit.param_names),
            Some(&fit.param_names),
        )?,
    )?;
    out.set_name_and_value(
        3,
        "vcov_fm",
        mat_to_r_matrix(
            fit.vcov_fm.as_ref(),
            Some(&fit.param_names),
            Some(&fit.param_names),
        )?,
    )?;
    out.set_name_and_value(
        4,
        "vcov_hac",
        mat_to_r_matrix(
            fit.vcov_hac.as_ref(),
            Some(&fit.param_names),
            Some(&fit.param_names),
        )?,
    )?;
    out.set_name_and_value(
        5,
        "vcov_shanken",
        mat_to_r_matrix(
            fit.vcov_shanken.as_ref(),
            Some(&fit.param_names),
            Some(&fit.param_names),
        )?,
    )?;
    out.set_name_and_value(
        6,
        "shanken_factor",
        OwnedRealSexp::try_from_scalar(fit.shanken_factor)?,
    )?;
    out.set_name_and_value(
        7,
        "std_errors",
        named_real_vec(&fit.std_errors, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        8,
        "t_values",
        named_real_vec(&fit.t_values, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        9,
        "p_values",
        named_real_vec(&fit.p_values, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        10,
        "conf_int",
        conf_ints_to_r_matrix(&fit.param_names, &fit.conf_int, level)?,
    )?;
    out.set_name_and_value(11, "alphas", OwnedRealSexp::try_from_slice(&fit.alphas)?)?;
    out.set_name_and_value(
        12,
        "betas",
        mat_to_r_matrix(fit.betas.as_ref(), None, Some(&factor_names))?,
    )?;
    out.set_name_and_value(
        13,
        "lambda_series",
        mat_to_r_matrix(fit.lambda_series.as_ref(), None, Some(&fit.param_names))?,
    )?;
    out.set_name_and_value(
        14,
        "mean_cross_sectional_r2",
        OwnedRealSexp::try_from_scalar(fit.mean_cross_sectional_r2)?,
    )?;
    match fit.grs_test {
        Some(ht) => out.set_name_and_value(15, "grs_test", hypothesis_test_to_r(ht)?)?,
        None => out.set_name_and_value(15, "grs_test", NullSexp)?,
    }
    out.set_name_and_value(
        16,
        "n_periods",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_periods))?,
    )?;
    out.set_name_and_value(
        17,
        "n_assets",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_assets))?,
    )?;
    out.set_name_and_value(
        18,
        "n_factors",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_factors))?,
    )?;
    out.set_name_and_value(
        19,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_periods))?,
    )?;
    out.set_name_and_value(20, "se_method", OwnedStringSexp::try_from_scalar(se_label)?)?;
    out.set_name_and_value(
        21,
        "param_names",
        OwnedStringSexp::try_from_slice(&fit.param_names)?,
    )?;
    out.set_name_and_value(
        22,
        "col_names",
        OwnedStringSexp::try_from_slice(&fit.param_names)?,
    )?;
    out.set_name_and_value(
        23,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(24, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(25, "stat_kind", OwnedStringSexp::try_from_scalar("t")?)?;
    Ok(out.into())
}

type StackedSystemFields = (
    Vec<String>,
    Vec<String>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<ConfInt>,
);

fn collect_stacked_system_fields(equations: &[EquationFit]) -> StackedSystemFields {
    let mut eq_names = Vec::with_capacity(equations.len());
    let mut param_names = Vec::new();
    let mut std_errors = Vec::new();
    let mut t_values = Vec::new();
    let mut p_values = Vec::new();
    let mut conf_ints = Vec::new();
    for eq in equations {
        eq_names.push(eq.name.clone());
        for (j, cname) in eq.col_names.iter().enumerate() {
            param_names.push(format!("{}:{cname}", eq.name));
            std_errors.push(eq.std_errors[j]);
            t_values.push(eq.t_values[j]);
            p_values.push(eq.p_values[j]);
            conf_ints.push(eq.conf_int[j]);
        }
    }
    (
        eq_names,
        param_names,
        std_errors,
        t_values,
        p_values,
        conf_ints,
    )
}

fn sur_fit_to_r(fit: SurFit, level: f64) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let (eq_names, param_names, std_errors, t_values, p_values, conf_ints) =
        collect_stacked_system_fields(&fit.equations);
    let mut out = OwnedListSexp::new(17, true)?;
    out.set_name_and_value(0, "equations", equation_fits_to_r(&fit.equations, level)?)?;
    out.set_name_and_value(
        1,
        "coefficients",
        named_real_vec(&fit.coefficients, &param_names)?,
    )?;
    out.set_name_and_value(
        2,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(&param_names), Some(&param_names))?,
    )?;
    out.set_name_and_value(
        3,
        "sigma",
        mat_to_r_matrix(fit.sigma.as_ref(), Some(&eq_names), Some(&eq_names))?,
    )?;
    out.set_name_and_value(4, "std_errors", named_real_vec(&std_errors, &param_names)?)?;
    out.set_name_and_value(5, "t_values", named_real_vec(&t_values, &param_names)?)?;
    out.set_name_and_value(6, "p_values", named_real_vec(&p_values, &param_names)?)?;
    out.set_name_and_value(
        7,
        "conf_int",
        conf_ints_to_r_matrix(&param_names, &conf_ints, level)?,
    )?;
    out.set_name_and_value(
        8,
        "system_r2",
        OwnedRealSexp::try_from_scalar(fit.system_r2)?,
    )?;
    out.set_name_and_value(
        9,
        "breusch_pagan_lm",
        hypothesis_test_to_r(fit.breusch_pagan_lm)?,
    )?;
    out.set_name_and_value(
        10,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(11, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        12,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        13,
        "col_names",
        OwnedStringSexp::try_from_slice(&param_names)?,
    )?;
    out.set_name_and_value(
        14,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(15, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(16, "stat_kind", OwnedStringSexp::try_from_scalar("t")?)?;
    Ok(out.into())
}

fn three_sls_fit_to_r(fit: ThreeSlsFit, level: f64) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let (eq_names, param_names, std_errors, t_values, p_values, conf_ints) =
        collect_stacked_system_fields(&fit.equations);
    let mut out = OwnedListSexp::new(17, true)?;
    out.set_name_and_value(0, "equations", equation_fits_to_r(&fit.equations, level)?)?;
    out.set_name_and_value(
        1,
        "coefficients",
        named_real_vec(&fit.coefficients, &param_names)?,
    )?;
    out.set_name_and_value(
        2,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(&param_names), Some(&param_names))?,
    )?;
    out.set_name_and_value(
        3,
        "sigma",
        mat_to_r_matrix(fit.sigma.as_ref(), Some(&eq_names), Some(&eq_names))?,
    )?;
    out.set_name_and_value(4, "std_errors", named_real_vec(&std_errors, &param_names)?)?;
    out.set_name_and_value(5, "t_values", named_real_vec(&t_values, &param_names)?)?;
    out.set_name_and_value(6, "p_values", named_real_vec(&p_values, &param_names)?)?;
    out.set_name_and_value(
        7,
        "conf_int",
        conf_ints_to_r_matrix(&param_names, &conf_ints, level)?,
    )?;
    out.set_name_and_value(
        8,
        "system_r2",
        OwnedRealSexp::try_from_scalar(fit.system_r2)?,
    )?;
    out.set_name_and_value(
        9,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(10, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        11,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        12,
        "n_instruments",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_instruments))?,
    )?;
    out.set_name_and_value(
        13,
        "col_names",
        OwnedStringSexp::try_from_slice(&param_names)?,
    )?;
    out.set_name_and_value(
        14,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(15, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(16, "stat_kind", OwnedStringSexp::try_from_scalar("t")?)?;
    Ok(out.into())
}

fn format_event_study_summary(
    title: &str,
    n_obs: usize,
    ref_period: isize,
    ests: &[EventTimeEstimate],
    extra_line: Option<&str>,
) -> String {
    let mut s = format!("StatOxide {title} (n = {n_obs}, ref_period = {ref_period})\n");
    s.push_str(&format!(
        "{:<10} {:>12} {:>12} {:>10} {:>12}\n",
        "Event", "Estimate", "Std. Error", "Stat", "p-value"
    ));
    for e in ests {
        s.push_str(&format!(
            "{:<10} {:>12.6} {:>12.6} {:>10.4} {:>12.4e}\n",
            format!("e={}", e.event_time),
            e.estimate,
            e.std_error,
            e.statistic,
            e.p_value
        ));
    }
    if let Some(line) = extra_line {
        s.push_str(line);
        s.push('\n');
    }
    s
}

fn event_study_fit_to_r(fit: EventStudyFit, level: f64) -> savvy::Result<Sexp> {
    let col_names: Vec<String> = fit
        .estimates
        .iter()
        .map(|e| format!("e={}", e.event_time))
        .collect();
    let coefs: Vec<f64> = fit.estimates.iter().map(|e| e.estimate).collect();
    let ses: Vec<f64> = fit.estimates.iter().map(|e| e.std_error).collect();
    let stats: Vec<f64> = fit.estimates.iter().map(|e| e.statistic).collect();
    let pvals: Vec<f64> = fit.estimates.iter().map(|e| e.p_value).collect();
    let cis: Vec<ConfInt> = fit.estimates.iter().map(|e| e.conf_int).collect();
    let summary_text = format_event_study_summary(
        "TWFE Event Study",
        fit.n_obs,
        fit.ref_period,
        &fit.estimates,
        None,
    );

    let mut out = OwnedListSexp::new(15, true)?;
    out.set_name_and_value(0, "estimates", event_time_estimates_to_r(&fit.estimates)?)?;
    out.set_name_and_value(1, "coefficients", named_real_vec(&coefs, &col_names)?)?;
    out.set_name_and_value(2, "std_errors", named_real_vec(&ses, &col_names)?)?;
    out.set_name_and_value(3, "t_values", named_real_vec(&stats, &col_names)?)?;
    out.set_name_and_value(4, "p_values", named_real_vec(&pvals, &col_names)?)?;
    out.set_name_and_value(
        5,
        "conf_int",
        conf_ints_to_r_matrix(&col_names, &cis, level)?,
    )?;
    out.set_name_and_value(
        6,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(&col_names), Some(&col_names))?,
    )?;
    match fit.pretrend_test {
        Some(ht) => out.set_name_and_value(7, "pretrend_test", hypothesis_test_to_r(ht)?)?,
        None => out.set_name_and_value(7, "pretrend_test", NullSexp)?,
    }
    out.set_name_and_value(
        8,
        "ref_period",
        OwnedIntegerSexp::try_from_scalar(isize_to_i32(fit.ref_period))?,
    )?;
    out.set_name_and_value(
        9,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        10,
        "n_pre",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_pre))?,
    )?;
    out.set_name_and_value(
        11,
        "col_names",
        OwnedStringSexp::try_from_slice(&col_names)?,
    )?;
    out.set_name_and_value(
        12,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(13, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(14, "stat_kind", OwnedStringSexp::try_from_scalar("t")?)?;
    Ok(out.into())
}

fn sun_abraham_fit_to_r(fit: SunAbrahamFit, level: f64) -> savvy::Result<Sexp> {
    let col_names: Vec<String> = fit
        .estimates
        .iter()
        .map(|e| format!("e={}", e.event_time))
        .collect();
    let coefs: Vec<f64> = fit.estimates.iter().map(|e| e.estimate).collect();
    let ses: Vec<f64> = fit.estimates.iter().map(|e| e.std_error).collect();
    let stats: Vec<f64> = fit.estimates.iter().map(|e| e.statistic).collect();
    let pvals: Vec<f64> = fit.estimates.iter().map(|e| e.p_value).collect();
    let cis: Vec<ConfInt> = fit.estimates.iter().map(|e| e.conf_int).collect();
    let extra = format!(
        "Overall Post ATT = {:.6} (SE = {:.6}, p = {:.4e})",
        fit.overall_att, fit.overall_se, fit.overall_p_value
    );
    let summary_text = format_event_study_summary(
        "Sun & Abraham (2021) Interaction-Weighted DiD",
        fit.n_obs,
        fit.ref_period,
        &fit.estimates,
        Some(&extra),
    );

    let mut out = OwnedListSexp::new(17, true)?;
    out.set_name_and_value(0, "estimates", event_time_estimates_to_r(&fit.estimates)?)?;
    out.set_name_and_value(1, "coefficients", named_real_vec(&coefs, &col_names)?)?;
    out.set_name_and_value(2, "std_errors", named_real_vec(&ses, &col_names)?)?;
    out.set_name_and_value(3, "z_values", named_real_vec(&stats, &col_names)?)?;
    out.set_name_and_value(4, "p_values", named_real_vec(&pvals, &col_names)?)?;
    out.set_name_and_value(
        5,
        "conf_int",
        conf_ints_to_r_matrix(&col_names, &cis, level)?,
    )?;
    out.set_name_and_value(
        6,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(&col_names), Some(&col_names))?,
    )?;
    out.set_name_and_value(
        7,
        "overall_att",
        OwnedRealSexp::try_from_scalar(fit.overall_att)?,
    )?;
    out.set_name_and_value(
        8,
        "overall_se",
        OwnedRealSexp::try_from_scalar(fit.overall_se)?,
    )?;
    out.set_name_and_value(
        9,
        "overall_p_value",
        OwnedRealSexp::try_from_scalar(fit.overall_p_value)?,
    )?;
    match fit.pretrend_test {
        Some(ht) => out.set_name_and_value(10, "pretrend_test", hypothesis_test_to_r(ht)?)?,
        None => out.set_name_and_value(10, "pretrend_test", NullSexp)?,
    }
    out.set_name_and_value(
        11,
        "ref_period",
        OwnedIntegerSexp::try_from_scalar(isize_to_i32(fit.ref_period))?,
    )?;
    out.set_name_and_value(
        12,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        13,
        "col_names",
        OwnedStringSexp::try_from_slice(&col_names)?,
    )?;
    out.set_name_and_value(
        14,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(15, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(16, "stat_kind", OwnedStringSexp::try_from_scalar("z")?)?;
    Ok(out.into())
}

fn borusyak_fit_to_r(fit: BorusyakFit, level: f64) -> savvy::Result<Sexp> {
    let col_names = vec!["ATT".to_owned()];
    let coefs = vec![fit.overall_att];
    let ses = vec![fit.overall_se];
    let zs = vec![fit.overall_z];
    let pvals = vec![fit.overall_p_value];
    let cis = vec![fit.overall_ci];
    let vcov = Mat::from_fn(1, 1, |_, _| fit.overall_se * fit.overall_se);
    let summary_text = format!(
        "StatOxide Borusyak-Jaravel-Spiess (2024) Imputation DiD\n\
         Untreated: {}, Identified treated: {}, Unidentified treated: {}\n\
         Overall ATT = {:.6} (SE = {:.6}, z = {:.4}, p = {:.4e})\n",
        fit.n_untreated,
        fit.n_treated_identified,
        fit.n_treated_unidentified,
        fit.overall_att,
        fit.overall_se,
        fit.overall_z,
        fit.overall_p_value
    );

    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(
        0,
        "overall_att",
        OwnedRealSexp::try_from_scalar(fit.overall_att)?,
    )?;
    out.set_name_and_value(
        1,
        "overall_se",
        OwnedRealSexp::try_from_scalar(fit.overall_se)?,
    )?;
    out.set_name_and_value(
        2,
        "overall_z",
        OwnedRealSexp::try_from_scalar(fit.overall_z)?,
    )?;
    out.set_name_and_value(
        3,
        "overall_p_value",
        OwnedRealSexp::try_from_scalar(fit.overall_p_value)?,
    )?;
    out.set_name_and_value(4, "overall_ci", conf_int_to_r(fit.overall_ci)?)?;
    out.set_name_and_value(
        5,
        "dynamic_estimates",
        event_time_estimates_to_r(&fit.dynamic_estimates)?,
    )?;
    out.set_name_and_value(6, "coefficients", named_real_vec(&coefs, &col_names)?)?;
    out.set_name_and_value(7, "std_errors", named_real_vec(&ses, &col_names)?)?;
    out.set_name_and_value(8, "z_values", named_real_vec(&zs, &col_names)?)?;
    out.set_name_and_value(9, "p_values", named_real_vec(&pvals, &col_names)?)?;
    out.set_name_and_value(
        10,
        "conf_int",
        conf_ints_to_r_matrix(&col_names, &cis, level)?,
    )?;
    out.set_name_and_value(
        11,
        "vcov",
        mat_to_r_matrix(vcov.as_ref(), Some(&col_names), Some(&col_names))?,
    )?;
    out.set_name_and_value(
        12,
        "n_untreated",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_untreated))?,
    )?;
    out.set_name_and_value(
        13,
        "n_treated_identified",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_treated_identified))?,
    )?;
    out.set_name_and_value(
        14,
        "n_treated_unidentified",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_treated_unidentified))?,
    )?;
    out.set_name_and_value(
        15,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(
            fit.n_untreated + fit.n_treated_identified,
        ))?,
    )?;
    out.set_name_and_value(
        16,
        "col_names",
        OwnedStringSexp::try_from_slice(&col_names)?,
    )?;
    out.set_name_and_value(
        17,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(18, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(19, "stat_kind", OwnedStringSexp::try_from_scalar("z")?)?;
    Ok(out.into())
}

fn sdid_fit_to_r(fit: SdidFit, n_cells: usize, level: f64) -> savvy::Result<Sexp> {
    let se_label = match fit.se_method {
        SdidSeMethod::Placebo => "placebo",
        SdidSeMethod::Jackknife => "jackknife",
        SdidSeMethod::Bootstrap => "bootstrap",
    };
    let col_names = vec!["ATT".to_owned()];
    let coefs = vec![fit.att];
    let ses = vec![fit.std_error];
    let zs = vec![fit.z_value];
    let pvals = vec![fit.p_value];
    let cis = vec![fit.conf_int];
    let vcov = Mat::from_fn(1, 1, |_, _| fit.std_error * fit.std_error);
    let control_1: Vec<i32> = fit
        .control_units
        .iter()
        .map(|&u| usize_to_i32(u + 1))
        .collect();
    let treated_1: Vec<i32> = fit
        .treated_units
        .iter()
        .map(|&u| usize_to_i32(u + 1))
        .collect();
    let summary_text = format!(
        "StatOxide Synthetic Difference-in-Differences (SDID)\n\
         Treated units: {}, Control units: {}, Treat time: {}, SE method: {se_label}\n\
         ATT = {:.6} (SE = {:.6}, z = {:.4}, p = {:.4e})\n",
        fit.treated_units.len(),
        fit.control_units.len(),
        fit.treat_time + 1,
        fit.att,
        fit.std_error,
        fit.z_value,
        fit.p_value
    );

    let mut out = OwnedListSexp::new(24, true)?;
    out.set_name_and_value(0, "att", OwnedRealSexp::try_from_scalar(fit.att)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(fit.std_error)?,
    )?;
    out.set_name_and_value(2, "z_value", OwnedRealSexp::try_from_scalar(fit.z_value)?)?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(fit.p_value)?)?;
    out.set_name_and_value(
        4,
        "conf_int",
        conf_ints_to_r_matrix(&col_names, &cis, level)?,
    )?;
    out.set_name_and_value(5, "coefficients", named_real_vec(&coefs, &col_names)?)?;
    out.set_name_and_value(6, "std_errors", named_real_vec(&ses, &col_names)?)?;
    out.set_name_and_value(7, "z_values", named_real_vec(&zs, &col_names)?)?;
    out.set_name_and_value(8, "p_values", named_real_vec(&pvals, &col_names)?)?;
    out.set_name_and_value(
        9,
        "vcov",
        mat_to_r_matrix(vcov.as_ref(), Some(&col_names), Some(&col_names))?,
    )?;
    out.set_name_and_value(
        10,
        "unit_weights",
        OwnedRealSexp::try_from_slice(&fit.unit_weights)?,
    )?;
    out.set_name_and_value(
        11,
        "time_weights",
        OwnedRealSexp::try_from_slice(&fit.time_weights)?,
    )?;
    out.set_name_and_value(
        12,
        "control_units",
        OwnedIntegerSexp::try_from_slice(&control_1)?,
    )?;
    out.set_name_and_value(
        13,
        "treated_units",
        OwnedIntegerSexp::try_from_slice(&treated_1)?,
    )?;
    out.set_name_and_value(
        14,
        "treat_time",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.treat_time + 1))?,
    )?;
    out.set_name_and_value(
        15,
        "zeta_unit",
        OwnedRealSexp::try_from_scalar(fit.zeta_unit)?,
    )?;
    out.set_name_and_value(
        16,
        "zeta_time",
        OwnedRealSexp::try_from_scalar(fit.zeta_time)?,
    )?;
    out.set_name_and_value(
        17,
        "sigma_delta",
        OwnedRealSexp::try_from_scalar(fit.sigma_delta)?,
    )?;
    out.set_name_and_value(18, "se_method", OwnedStringSexp::try_from_scalar(se_label)?)?;
    out.set_name_and_value(
        19,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_cells))?,
    )?;
    out.set_name_and_value(
        20,
        "col_names",
        OwnedStringSexp::try_from_slice(&col_names)?,
    )?;
    out.set_name_and_value(
        21,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(22, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(23, "stat_kind", OwnedStringSexp::try_from_scalar("z")?)?;
    Ok(out.into())
}

fn aug_synth_fit_to_r(fit: AugSynthFit, n_cells: usize) -> savvy::Result<Sexp> {
    let col_names = vec!["ATT".to_owned()];
    let donor_1: Vec<i32> = fit
        .donor_units
        .iter()
        .map(|&u| usize_to_i32(u + 1))
        .collect();
    let summary_text = format!(
        "StatOxide Ridge-Augmented Synthetic Control (ASCM)\n\
         Treated unit: {}, Treat time: {}, Donors: {}, lambda = {:.4e}\n\
         ATT = {:.6} | Pre-RMSPE (SCM -> ASCM): {:.6} -> {:.6}\n",
        fit.treated_unit + 1,
        fit.treat_time + 1,
        fit.donor_units.len(),
        fit.lambda,
        fit.att,
        fit.pre_rmspe_scm,
        fit.pre_rmspe_ascm
    );

    let mut out = OwnedListSexp::new(18, true)?;
    out.set_name_and_value(
        0,
        "treated_unit",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.treated_unit + 1))?,
    )?;
    out.set_name_and_value(
        1,
        "treat_time",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.treat_time + 1))?,
    )?;
    out.set_name_and_value(
        2,
        "donor_units",
        OwnedIntegerSexp::try_from_slice(&donor_1)?,
    )?;
    out.set_name_and_value(
        3,
        "scm_weights",
        OwnedRealSexp::try_from_slice(&fit.scm_weights)?,
    )?;
    out.set_name_and_value(
        4,
        "ascm_weights",
        OwnedRealSexp::try_from_slice(&fit.ascm_weights)?,
    )?;
    out.set_name_and_value(5, "lambda", OwnedRealSexp::try_from_scalar(fit.lambda)?)?;
    out.set_name_and_value(
        6,
        "synthetic_scm",
        OwnedRealSexp::try_from_slice(&fit.synthetic_scm)?,
    )?;
    out.set_name_and_value(
        7,
        "synthetic_ascm",
        OwnedRealSexp::try_from_slice(&fit.synthetic_ascm)?,
    )?;
    out.set_name_and_value(
        8,
        "att_by_period",
        OwnedRealSexp::try_from_slice(&fit.att_by_period)?,
    )?;
    out.set_name_and_value(9, "att", OwnedRealSexp::try_from_scalar(fit.att)?)?;
    out.set_name_and_value(10, "coefficients", named_real_vec(&[fit.att], &col_names)?)?;
    out.set_name_and_value(
        11,
        "pre_rmspe_scm",
        OwnedRealSexp::try_from_scalar(fit.pre_rmspe_scm)?,
    )?;
    out.set_name_and_value(
        12,
        "pre_rmspe_ascm",
        OwnedRealSexp::try_from_scalar(fit.pre_rmspe_ascm)?,
    )?;
    out.set_name_and_value(
        13,
        "l2_imbalance_scm",
        OwnedRealSexp::try_from_scalar(fit.l2_imbalance_scm)?,
    )?;
    out.set_name_and_value(
        14,
        "l2_imbalance_ascm",
        OwnedRealSexp::try_from_scalar(fit.l2_imbalance_ascm)?,
    )?;
    out.set_name_and_value(
        15,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_cells))?,
    )?;
    out.set_name_and_value(
        16,
        "col_names",
        OwnedStringSexp::try_from_slice(&col_names)?,
    )?;
    out.set_name_and_value(
        17,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    Ok(out.into())
}

fn honest_did_result_to_r(res: HonestDidResult, level: f64) -> savvy::Result<Sexp> {
    let method_str = match res.method {
        HonestDidMethod::RelativeMagnitudes { .. } => "relative_magnitudes",
        HonestDidMethod::Smoothness { .. } => "smoothness",
    };
    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "point_estimate",
        OwnedRealSexp::try_from_scalar(res.point_estimate)?,
    )?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(
        2,
        "identified_set_lower",
        OwnedRealSexp::try_from_scalar(res.identified_set_lower)?,
    )?;
    out.set_name_and_value(
        3,
        "identified_set_upper",
        OwnedRealSexp::try_from_scalar(res.identified_set_upper)?,
    )?;
    out.set_name_and_value(
        4,
        "identified_set",
        OwnedRealSexp::try_from_slice([res.identified_set_lower, res.identified_set_upper])?,
    )?;
    out.set_name_and_value(5, "robust_ci", conf_int_to_r(res.robust_ci)?)?;
    match res.breakdown_m {
        Some(bm) => {
            out.set_name_and_value(6, "breakdown_m", OwnedRealSexp::try_from_scalar(bm)?)?
        }
        None => out.set_name_and_value(6, "breakdown_m", NullSexp)?,
    }
    out.set_name_and_value(7, "method", OwnedStringSexp::try_from_scalar(method_str)?)?;
    out.set_name_and_value(8, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    Ok(out.into())
}

// ============================================================================
// 1. High-Dimensional Fixed Effects (`FeOlsModel` & `PreparedFeOls`)
// ============================================================================

#[savvy]
pub(crate) struct FeolsHandle {
    fit: FeOlsFit,
}

impl FeolsHandle {
    pub(crate) fn fit_ref(&self) -> &FeOlsFit {
        &self.fit
    }

    pub(crate) fn fit_with_vcov(
        &self,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<FeOlsFit> {
        let tids = match time_ids {
            Some(s) => Some(extract_group_ids(s, "time_ids")?),
            None => None,
        };
        let spec = build_panel_vcov(
            vcov,
            cluster,
            tids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        self.fit.with_vcov(&spec).map_err(so_err)
    }
}

#[savvy]
impl FeolsHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        nested_fe_dof_adjust: bool,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_feols").map_err(so_err)?;
        let table = extract_r_table(&data, policy)?;
        let view = table.as_view()?;
        let t_ids = opt_sexp_to_time_ids(time_ids)?;
        let vcov_spec = build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let cfg = FeOlsConfig {
            vcov: vcov_spec,
            weights: typed_weights,
            missing: policy,
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: None,
        };
        let fit = FeOlsModel::fit_formula(formula, &view, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn fit_matrix(
        y: RealSexp,
        x: RealSexp,
        fe_groups: ListSexp,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        nested_fe_dof_adjust: bool,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_feols_fit")
            .map_err(so_err)?;
        let y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let fe_vecs = extract_fe_list(Some(fe_groups))?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let t_ids = opt_sexp_to_time_ids(time_ids)?;
        let vcov_spec = build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let cfg = FeOlsConfig {
            vcov: vcov_spec,
            weights: typed_weights,
            missing: policy,
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
        };
        let fit = FeOlsModel::fit(&y_vec, x_ref, &fe_refs, &cfg).map_err(so_err)?;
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

    fn recompute_vcov(
        &self,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let tids = match time_ids {
            Some(s) => Some(extract_group_ids(s, "time_ids")?),
            None => None,
        };
        let spec = build_panel_vcov(
            vcov,
            cluster,
            tids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        let (mat, _) = self.fit.recompute_vcov(&spec).map_err(so_err)?;
        mat_to_r_matrix(
            mat.as_ref(),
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
        let n_eff = if self.fit.n_eff > 0.0 {
            self.fit.n_eff
        } else {
            self.fit.n_obs as f64
        };
        let mut out = OwnedListSexp::new(16, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "rank",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.rank))?,
        )?;
        out.set_name_and_value(
            2,
            "absorbed_dof",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.absorbed_dof))?,
        )?;
        out.set_name_and_value(
            3,
            "n_singletons_dropped",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_singletons_dropped))?,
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
        out.set_name_and_value(
            13,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            14,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs_input))?,
        )?;
        out.set_name_and_value(15, "n_eff", OwnedRealSexp::try_from_scalar(n_eff)?)?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }
}

#[savvy]
struct PanelFeolsMultiHandle {
    fits: Vec<FeOlsFit>,
}

#[savvy]
impl PanelFeolsMultiHandle {
    fn fit_multi(
        ys: Sexp,
        x: RealSexp,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        nested_fe_dof_adjust: bool,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        fe_groups: Option<ListSexp>,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_feols_multi")
            .map_err(so_err)?;
        let allow_missing = policy == MissingPolicy::Omit;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let ys_owned = extract_multi_outcomes_sexp(ys, x_ref.nrows(), allow_missing)?;
        let y_refs: Vec<&[f64]> = ys_owned.iter().map(Vec::as_slice).collect();
        let fe_vecs = extract_fe_list(fe_groups)?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let t_ids = opt_sexp_to_time_ids(time_ids)?;
        let vcov_spec = build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let cfg = FeOlsConfig {
            vcov: vcov_spec,
            weights: typed_weights,
            missing: policy,
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
        };
        let fits = FeOlsModel::fit_multi(&y_refs, x_ref, &fe_refs, &cfg, policy).map_err(so_err)?;
        Ok(Self { fits })
    }

    fn len(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fits.len()))?.into())
    }

    fn get(&self, idx: i32) -> savvy::Result<FeolsHandle> {
        let i0 = validate_1based_index_scalar(idx, "idx", self.fits.len())?;
        Ok(FeolsHandle {
            fit: self.fits[i0].clone(),
        })
    }
}

#[savvy]
struct PanelPreparedFeolsHandle {
    inner: PreparedFeOls,
}

#[savvy]
impl PanelPreparedFeolsHandle {
    fn prepare(
        x: RealSexp,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        nested_fe_dof_adjust: bool,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        fe_groups: Option<ListSexp>,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_feols_prepare")
            .map_err(so_err)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let fe_vecs = extract_fe_list(fe_groups)?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let t_ids = opt_sexp_to_time_ids(time_ids)?;
        let vcov_spec = build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let cfg = FeOlsConfig {
            vcov: vcov_spec,
            weights: typed_weights,
            missing: policy,
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
        };
        let inner = FeOlsModel::prepare(x_ref, &fe_refs, &cfg).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn info(&self) -> savvy::Result<Sexp> {
        let iters: Vec<i32> = self
            .inner
            .x_demean_iterations()
            .iter()
            .map(|&v| usize_to_i32(v))
            .collect();
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "n_obs_input",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_obs_input()))?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_obs()))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_features()))?,
        )?;
        out.set_name_and_value(
            3,
            "n_singletons_dropped",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_singletons_dropped()))?,
        )?;
        out.set_name_and_value(
            4,
            "rank",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rank()))?,
        )?;
        out.set_name_and_value(
            5,
            "absorbed_dof",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.absorbed_dof()))?,
        )?;
        out.set_name_and_value(
            6,
            "connected_components",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.connected_components()))?,
        )?;
        out.set_name_and_value(
            7,
            "hdfe_tol",
            OwnedRealSexp::try_from_scalar(self.inner.hdfe_tol())?,
        )?;
        out.set_name_and_value(
            8,
            "active_mask",
            OwnedLogicalSexp::try_from_slice(self.inner.active_mask())?,
        )?;
        out.set_name_and_value(
            9,
            "x_demean_iterations",
            OwnedIntegerSexp::try_from_slice(&iters)?,
        )?;
        Ok(out.into())
    }

    fn fit_outcome(
        &self,
        y: RealSexp,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        vcov: Option<&str>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<FeolsHandle> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let vcov_override = match vcov {
            Some(v) => Some(build_panel_vcov(
                v,
                cluster,
                opt_sexp_to_time_ids(time_ids)?,
                lags,
                hac_kernel,
                small_sample_correction,
                clip_psd,
            )?),
            None => {
                let has_cluster = cluster.is_some_and(|s| !s.is_null());
                let has_time = time_ids.is_some_and(|s| !s.is_null());
                if has_cluster || has_time || lags.is_some() {
                    return Err(savvy::Error::new(
                        "`cluster`, `time_ids`, and `lags` overrides require `vcov` to be specified",
                    ));
                }
                None
            }
        };
        let fit = self
            .inner
            .fit_outcome(y_s, vcov_override.as_ref())
            .map_err(so_err)?;
        Ok(FeolsHandle { fit })
    }

    fn fit_outcomes(
        &self,
        ys: Sexp,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        vcov: Option<&str>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<PanelFeolsMultiHandle> {
        let ys_owned = extract_multi_outcomes_sexp(ys, self.inner.n_obs_input(), false)?;
        let y_refs: Vec<&[f64]> = ys_owned.iter().map(Vec::as_slice).collect();
        let vcov_override = match vcov {
            Some(v) => Some(build_panel_vcov(
                v,
                cluster,
                opt_sexp_to_time_ids(time_ids)?,
                lags,
                hac_kernel,
                small_sample_correction,
                clip_psd,
            )?),
            None => {
                let has_cluster = cluster.is_some_and(|s| !s.is_null());
                let has_time = time_ids.is_some_and(|s| !s.is_null());
                if has_cluster || has_time || lags.is_some() {
                    return Err(savvy::Error::new(
                        "`cluster`, `time_ids`, and `lags` overrides require `vcov` to be specified",
                    ));
                }
                None
            }
        };
        let fits = self
            .inner
            .fit_outcomes(&y_refs, vcov_override.as_ref())
            .map_err(so_err)?;
        Ok(PanelFeolsMultiHandle { fits })
    }
}

// ============================================================================
// 1b. Instrumental Variables Handle (`IvModel` / `IvFit`)
// ============================================================================

#[savvy]
pub(crate) struct IvHandle {
    fit: IvFit,
    fitted_vals: Vec<f64>,
    encoding: Option<FormulaEncoding>,
    small_sample: bool,
}

impl IvHandle {
    pub(crate) fn fit_ref(&self) -> &IvFit {
        &self.fit
    }
}

#[savvy]
impl IvHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        estimator: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        nested_fe_dof_adjust: bool,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        small_sample: bool,
        fuller_alpha: f64,
        gmm_steps: i32,
        level: f64,
        missing: &str,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_iv").map_err(so_err)?;
        let table = extract_r_table(&data, policy)?;
        let view = table.as_view()?;
        let t_ids = opt_sexp_to_time_ids(time_ids)?;
        let vcov_spec = build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let cfg = IvConfig {
            estimator: parse_iv_estimator(estimator, fuller_alpha, gmm_steps)?,
            vcov: vcov_spec,
            weights: typed_weights.clone(),
            missing: policy,
            fe_groups: None,
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            small_sample,
            alpha: level_to_alpha(level)?,
            col_names: None,
            ..IvConfig::default()
        };
        let fit = IvModel::fit_formula(formula, &view, &cfg).map_err(so_err)?;

        let parsed = Formula::parse(formula).map_err(so_err)?;
        let mut aux_numeric: Vec<(&str, &[f64])> = Vec::new();
        if let Some(w_raw) = typed_weights.as_slice() {
            aux_numeric.push(("weights", w_raw));
        }
        let dm = parsed
            .materialize_with_aux(&view, policy, &aux_numeric, &[])
            .map_err(so_err)?;
        let weights_kept = typed_weights.select_rows(&dm.kept_rows).map_err(so_err)?;
        let x_exog_ref = if dm.x.ncols() > 0 {
            Some(dm.x.as_ref())
        } else {
            None
        };
        let (x_endog_mat, _) = dm.iv_endog.as_ref().ok_or_else(|| {
            savvy::Error::new("so_iv formula requires an IV block `| (endog ~ z1 + z2)`")
        })?;
        let fe_vecs_kept: Vec<Vec<usize>> = dm.fe_groups.iter().map(|(_, v)| v.clone()).collect();
        let fe_opt = if fe_vecs_kept.is_empty() {
            None
        } else {
            Some(fe_vecs_kept.as_slice())
        };
        let fitted_vals = compute_iv_fitted_values(
            x_exog_ref,
            x_endog_mat.as_ref(),
            &weights_kept,
            fe_opt,
            drop_singletons,
            &fit.coefficients,
        )?;
        let encoding = fit.encoding.clone();

        Ok(Self {
            fit,
            fitted_vals,
            encoding,
            small_sample,
        })
    }

    fn fit_matrix(
        y: RealSexp,
        x_endog: RealSexp,
        z_excl: RealSexp,
        estimator: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        nested_fe_dof_adjust: bool,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        small_sample: bool,
        fuller_alpha: f64,
        gmm_steps: i32,
        level: f64,
        missing: &str,
        x_exog: Option<RealSexp>,
        fe_groups: Option<ListSexp>,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_iv").map_err(so_err)?;
        let y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let x_en_mat = extract_matrix_for_policy(&x_endog, "x_endog", policy)?;
        let x_en_ref = x_en_mat.as_mat_ref();
        let z_mat = extract_matrix_for_policy(&z_excl, "z_excl", policy)?;
        let z_ref = z_mat.as_mat_ref();
        let x_ex_mat = match &x_exog {
            Some(m) => Some(extract_matrix_for_policy(m, "x_exog", policy)?),
            None => None,
        };
        let x_ex_ref = x_ex_mat.as_ref().map(|m| m.as_mat_ref());
        let fe_vecs = extract_fe_list(fe_groups)?;
        let fe_opt = if fe_vecs.is_empty() {
            None
        } else {
            Some(fe_vecs.clone())
        };

        let names = match opt_string_vec(col_names) {
            Some(n) => Some(n),
            None => {
                let mut auto = Vec::new();
                if let (Some(ex_sexp), Some(ex_ref)) = (&x_exog, x_ex_ref) {
                    let ex_cols = ex_ref.ncols();
                    let ex_names = extract_matrix_colnames(ex_sexp, ex_cols)
                        .unwrap_or_else(|| (1..=ex_cols).map(|j| format!("exog{j}")).collect());
                    auto.extend(ex_names);
                }
                let en_cols = x_en_ref.ncols();
                let en_names = extract_matrix_colnames(&x_endog, en_cols)
                    .unwrap_or_else(|| (1..=en_cols).map(|j| format!("endog{j}")).collect());
                auto.extend(en_names);
                Some(auto)
            }
        };

        let t_ids = opt_sexp_to_time_ids(time_ids)?;
        let vcov_spec = build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let cfg = IvConfig {
            estimator: parse_iv_estimator(estimator, fuller_alpha, gmm_steps)?,
            vcov: vcov_spec,
            weights: typed_weights.clone(),
            missing: policy,
            fe_groups: fe_opt.clone(),
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            small_sample,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..IvConfig::default()
        };
        let fit = IvModel::fit(&y_vec, x_ex_ref, x_en_ref, z_ref, &cfg).map_err(so_err)?;

        let n_raw = y_vec.len();
        let fitted_vals = if policy == MissingPolicy::Omit {
            let k1 = x_ex_ref.map_or(0, |m| m.ncols());
            let k2 = x_en_ref.ncols();
            let l2 = z_ref.ncols();
            let mut owned_cols: Vec<Vec<f64>> = Vec::with_capacity(k1 + k2 + l2);
            if let Some(xe) = x_ex_ref {
                for j in 0..k1 {
                    owned_cols.push((0..n_raw).map(|i| xe[(i, j)]).collect());
                }
            }
            for j in 0..k2 {
                owned_cols.push((0..n_raw).map(|i| x_en_ref[(i, j)]).collect());
            }
            for j in 0..l2 {
                owned_cols.push((0..n_raw).map(|i| z_ref[(i, j)]).collect());
            }
            let mut scan_cols: Vec<(&str, &[f64])> = Vec::with_capacity(owned_cols.len() + 2);
            scan_cols.push(("y", &y_vec));
            for col in &owned_cols {
                scan_cols.push(("design", col.as_slice()));
            }
            if let Some(w_raw) = typed_weights.as_slice() {
                scan_cols.push(("weights", w_raw));
            }
            let kept = policy
                .listwise_kept_rows(n_raw, &scan_cols)
                .map_err(so_err)?;
            let weights_kept = typed_weights.select_rows(&kept).map_err(so_err)?;
            let xe_sub = x_ex_ref.map(|m| Mat::from_fn(kept.len(), k1, |r, c| m[(kept[r], c)]));
            let en_sub = Mat::from_fn(kept.len(), k2, |r, c| x_en_ref[(kept[r], c)]);
            let fe_sub: Option<Vec<Vec<usize>>> = fe_opt.as_ref().map(|fes| {
                fes.iter()
                    .map(|g| kept.iter().map(|&i| g[i]).collect())
                    .collect()
            });
            compute_iv_fitted_values(
                xe_sub.as_ref().map(Mat::as_ref),
                en_sub.as_ref(),
                &weights_kept,
                fe_sub.as_deref(),
                drop_singletons,
                &fit.coefficients,
            )?
        } else {
            compute_iv_fitted_values(
                x_ex_ref,
                x_en_ref,
                &typed_weights,
                fe_opt.as_deref(),
                drop_singletons,
                &fit.coefficients,
            )?
        };

        Ok(Self {
            fit,
            fitted_vals,
            encoding: None,
            small_sample,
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
        let crit = match self.fit.df_t {
            Some(df) if df.is_finite() && df > 0.0 => {
                StudentT::new(df).map_err(so_err)?.isf(0.5 * alpha)
            }
            _ => norm_isf(0.5 * alpha),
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
            OwnedRealSexp::try_from_slice(&self.fit.statistics)?,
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
        let crit = match self.fit.df_t {
            Some(df) if df.is_finite() && df > 0.0 => {
                StudentT::new(df).map_err(so_err)?.isf(0.5 * alpha)
            }
            _ => norm_isf(0.5 * alpha),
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

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fitted_vals)?.into())
    }

    fn residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.residuals)?.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let n_obs_raw = if self.fit.n_obs_raw > 0 {
            self.fit.n_obs_raw
        } else {
            self.fit.n_obs
        };
        let n_eff = if self.fit.n_eff > 0.0 {
            self.fit.n_eff
        } else {
            self.fit.n_obs as f64
        };
        let mut out = OwnedListSexp::new(28, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_obs_raw))?,
        )?;
        out.set_name_and_value(2, "n_eff", OwnedRealSexp::try_from_scalar(n_eff)?)?;
        out.set_name_and_value(
            3,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            4,
            "df_resid",
            OwnedRealSexp::try_from_scalar(self.fit.df_resid)?,
        )?;
        out.set_name_and_value(
            5,
            "absorbed_dof",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.absorbed_dof))?,
        )?;
        out.set_name_and_value(
            6,
            "n_singletons_dropped",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_singletons_dropped))?,
        )?;
        out.set_name_and_value(
            7,
            "n_exog",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_exog))?,
        )?;
        out.set_name_and_value(
            8,
            "n_endog",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_endog))?,
        )?;
        out.set_name_and_value(
            9,
            "n_excl_instruments",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_excl_instruments))?,
        )?;
        out.set_name_and_value(
            10,
            "r_squared",
            OwnedRealSexp::try_from_scalar(self.fit.r_squared)?,
        )?;
        out.set_name_and_value(11, "sigma", OwnedRealSexp::try_from_scalar(self.fit.sigma)?)?;
        out.set_name_and_value(12, "rss", OwnedRealSexp::try_from_scalar(self.fit.rss)?)?;
        match self.fit.kappa {
            Some(k) => out.set_name_and_value(13, "kappa", OwnedRealSexp::try_from_scalar(k)?)?,
            None => out.set_name_and_value(13, "kappa", NullSexp)?,
        }
        match self.fit.gmm_objective {
            Some(obj) => {
                out.set_name_and_value(14, "gmm_objective", OwnedRealSexp::try_from_scalar(obj)?)?
            }
            None => out.set_name_and_value(14, "gmm_objective", NullSexp)?,
        }
        out.set_name_and_value(
            15,
            "estimator",
            OwnedStringSexp::try_from_scalar(iv_estimator_label(self.fit.estimator))?,
        )?;
        out.set_name_and_value(
            16,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(self.fit.vcov_kind.to_string())?,
        )?;
        out.set_name_and_value(17, "small_sample", scalar_bool(self.small_sample)?)?;
        out.set_name_and_value(
            18,
            "first_stage_f",
            OwnedRealSexp::try_from_slice(&self.fit.diagnostics.first_stage_f)?,
        )?;
        out.set_name_and_value(
            19,
            "first_stage_p_values",
            OwnedRealSexp::try_from_slice(&self.fit.diagnostics.first_stage_p_values)?,
        )?;
        out.set_name_and_value(
            20,
            "cragg_donald_f",
            OwnedRealSexp::try_from_scalar(self.fit.diagnostics.cragg_donald_f)?,
        )?;
        out.set_name_and_value(
            21,
            "kleibergen_paap_rk_f",
            OwnedRealSexp::try_from_scalar(self.fit.diagnostics.kleibergen_paap_rk_f)?,
        )?;
        out.set_name_and_value(
            22,
            "anderson_rubin_stat",
            OwnedRealSexp::try_from_scalar(self.fit.diagnostics.anderson_rubin_test.statistic)?,
        )?;
        out.set_name_and_value(
            23,
            "anderson_rubin_p",
            OwnedRealSexp::try_from_scalar(self.fit.diagnostics.anderson_rubin_test.p_value)?,
        )?;
        out.set_name_and_value(
            24,
            "endogeneity_stat",
            OwnedRealSexp::try_from_scalar(self.fit.diagnostics.endogeneity_test.statistic)?,
        )?;
        out.set_name_and_value(
            25,
            "endogeneity_p",
            OwnedRealSexp::try_from_scalar(self.fit.diagnostics.endogeneity_test.p_value)?,
        )?;
        match &self.fit.diagnostics.overid_test {
            Some(ov) => {
                out.set_name_and_value(
                    26,
                    "overid_stat",
                    OwnedRealSexp::try_from_scalar(ov.statistic)?,
                )?;
                out.set_name_and_value(
                    27,
                    "overid_p",
                    OwnedRealSexp::try_from_scalar(ov.p_value)?,
                )?;
            }
            None => {
                out.set_name_and_value(26, "overid_stat", NullSexp)?;
                out.set_name_and_value(27, "overid_p", NullSexp)?;
            }
        }
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }

    fn predict_df(&self, newdata: ListSexp) -> savvy::Result<Sexp> {
        let enc = self.encoding.as_ref().ok_or_else(|| {
            savvy::Error::new(
                "predict with `newdata` data.frame requires a formula-fitted IV model",
            )
        })?;
        let mut pred_enc = enc.clone();
        pred_enc.lhs = None;
        pred_enc.fe_specs.clear();
        pred_enc.iv_instruments = None;
        pred_enc.random_effects.clear();
        let table = extract_r_table(&newdata, MissingPolicy::Omit)?;
        let view = table.as_view()?;
        let dm = pred_enc
            .transform_with_policy(&view, MissingPolicy::Raise)
            .map_err(so_err)?;
        let (x_endog, _) = dm.iv_endog.as_ref().ok_or_else(|| {
            savvy::Error::new(
                "`newdata` is missing endogenous regressor column(s) required by this IV formula",
            )
        })?;
        let k1 = dm.x.ncols();
        let k2 = x_endog.ncols();
        if k1 != self.fit.n_exog || k2 != self.fit.n_endog {
            return Err(savvy::Error::new(format!(
                "newdata design dimensions ({k1} exog, {k2} endog) do not match fitted model ({} exog, {} endog)",
                self.fit.n_exog, self.fit.n_endog
            )));
        }
        let n = x_endog.nrows();
        let mut pred = vec![0.0_f64; n];
        for (i, slot) in pred.iter_mut().enumerate() {
            let mut val = 0.0_f64;
            for j in 0..k1 {
                val += dm.x[(i, j)] * self.fit.coefficients[j];
            }
            for j in 0..k2 {
                val += x_endog[(i, j)] * self.fit.coefficients[k1 + j];
            }
            *slot = val;
        }
        Ok(OwnedRealSexp::try_from_slice(&pred)?.into())
    }

    fn predict_matrix(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let p = self.fit.coefficients.len();
        if x_ref.ncols() != p {
            return Err(savvy::Error::new(format!(
                "newdata column count ({}) does not match structural regressor count ({p})",
                x_ref.ncols()
            )));
        }
        let n = x_ref.nrows();
        let mut pred = vec![0.0_f64; n];
        for (i, slot) in pred.iter_mut().enumerate() {
            let mut val = 0.0_f64;
            for j in 0..p {
                val += x_ref[(i, j)] * self.fit.coefficients[j];
            }
            *slot = val;
        }
        Ok(OwnedRealSexp::try_from_slice(&pred)?.into())
    }
}

// ============================================================================
// 2. Classic Linear Panel Models & Dynamic Panel GMM
// ============================================================================

#[savvy]
fn rs_panel_pooled_ols(
    y: RealSexp,
    x: RealSexp,
    vcov: &str,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    level: f64,
    col_names: Option<StringSexp>,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let t_ids = opt_sexp_to_time_ids(time_ids)?;
    let cfg = PanelLinearConfig {
        vcov: build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?,
        require_consecutive: false,
        alpha: level_to_alpha(level)?,
        col_names: names,
    };
    let fit = PooledOlsModel::fit(y_s, x_ref, &cfg).map_err(so_err)?;
    panel_linear_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_random_effects(
    y: RealSexp,
    x: RealSexp,
    entity_ids: Sexp,
    method: &str,
    vcov: &str,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    level: f64,
    col_names: Option<StringSexp>,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let eids = extract_group_ids(entity_ids, "entity_ids")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let t_ids = opt_sexp_to_time_ids(time_ids)?;
    let cfg = RandomEffectsConfig {
        method: parse_re_method(method)?,
        vcov: build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?,
        alpha: level_to_alpha(level)?,
        col_names: names,
    };
    let fit = RandomEffectsModel::fit(y_s, x_ref, &eids, &cfg).map_err(so_err)?;
    random_effects_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_between(
    y: RealSexp,
    x: RealSexp,
    entity_ids: Sexp,
    vcov: &str,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    level: f64,
    col_names: Option<StringSexp>,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let eids = extract_group_ids(entity_ids, "entity_ids")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let t_ids = opt_sexp_to_time_ids(time_ids)?;
    let cfg = PanelLinearConfig {
        vcov: build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?,
        require_consecutive: false,
        alpha: level_to_alpha(level)?,
        col_names: names,
    };
    let fit = BetweenModel::fit(y_s, x_ref, &eids, &cfg).map_err(so_err)?;
    panel_linear_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_first_difference(
    y: RealSexp,
    x: RealSexp,
    entity_ids: Sexp,
    time_ids: Sexp,
    vcov: &str,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    require_consecutive: bool,
    level: f64,
    col_names: Option<StringSexp>,
    cluster: Option<Sexp>,
    lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let eids = extract_group_ids(entity_ids, "entity_ids")?;
    let tids = validate_nonneg_usize_sexp(time_ids, "time_ids")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = PanelLinearConfig {
        vcov: build_panel_vcov(
            vcov,
            cluster,
            Some(tids.clone()),
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?,
        require_consecutive,
        alpha: level_to_alpha(level)?,
        col_names: names,
    };
    let fit = FirstDifferenceModel::fit(y_s, x_ref, &eids, &tids, &cfg).map_err(so_err)?;
    panel_linear_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_dynamic_gmm(
    y: RealSexp,
    entity_ids: Sexp,
    time_ids: Sexp,
    method: &str,
    lags_y: i32,
    two_step: bool,
    windmeijer: bool,
    collapse: bool,
    level: f64,
    x_exog: Option<RealSexp>,
    max_iv_lags: Option<i32>,
    exog_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let eids = extract_group_ids(entity_ids, "entity_ids")?;
    let tids = validate_nonneg_usize_sexp(time_ids, "time_ids")?;
    let x_exog_ref = match &x_exog {
        Some(xm) => Some(real_matrix_as_mat_ref(xm, "x_exog")?),
        None => None,
    };
    let names = opt_string_vec(exog_names).or_else(|| {
        x_exog
            .as_ref()
            .and_then(|xm| x_exog_ref.and_then(|r| extract_matrix_colnames(xm, r.ncols())))
    });
    let cfg = DynamicPanelConfig {
        method: parse_dynamic_panel_method(method)?,
        lags_y: validate_positive_usize(lags_y, "lags_y")?,
        two_step,
        windmeijer,
        collapse,
        max_iv_lags: parse_opt_positive_usize(max_iv_lags, "max_iv_lags")?,
        alpha: level_to_alpha(level)?,
        exog_names: names,
    };
    let fit = DynamicPanelGmm::fit(y_s, x_exog_ref, &eids, &tids, &cfg).map_err(so_err)?;
    dynamic_panel_fit_to_r(fit, level)
}

// ============================================================================
// 3. Multi-Equation Systems & Asset Pricing (SUR, 3SLS, Fama-MacBeth)
// ============================================================================

#[savvy]
fn rs_panel_sur(
    equations: ListSexp,
    iterated: bool,
    debiased_sigma: bool,
    max_iter: i32,
    tol: f64,
    level: f64,
) -> savvy::Result<Sexp> {
    let extracted = extract_system_equations(equations)?;
    let mut sys_eqs = Vec::with_capacity(extracted.len());
    for eq in &extracted {
        let y_s = validate_finite_real_slice(&format!("{}.y", eq.name), eq.y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&eq.x, &format!("{}.x", eq.name))?;
        let mut s = SystemEquation::new(eq.name.clone(), y_s, x_ref);
        let cnames = eq
            .col_names
            .clone()
            .or_else(|| extract_matrix_colnames(&eq.x, x_ref.ncols()));
        if let Some(names) = cnames {
            s = s.with_col_names(names);
        }
        sys_eqs.push(s);
    }
    let cfg = SurConfig {
        iterated,
        debiased_sigma,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        alpha: level_to_alpha(level)?,
    };
    let fit = SurModel::fit(&sys_eqs, &cfg).map_err(so_err)?;
    sur_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_three_sls(
    equations: ListSexp,
    instruments: RealSexp,
    iterated: bool,
    debiased_sigma: bool,
    max_iter: i32,
    tol: f64,
    level: f64,
) -> savvy::Result<Sexp> {
    let extracted = extract_system_equations(equations)?;
    let mut sys_eqs = Vec::with_capacity(extracted.len());
    for eq in &extracted {
        let y_s = validate_finite_real_slice(&format!("{}.y", eq.name), eq.y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&eq.x, &format!("{}.x", eq.name))?;
        let mut s = SystemEquation::new(eq.name.clone(), y_s, x_ref);
        let cnames = eq
            .col_names
            .clone()
            .or_else(|| extract_matrix_colnames(&eq.x, x_ref.ncols()));
        if let Some(names) = cnames {
            s = s.with_col_names(names);
        }
        sys_eqs.push(s);
    }
    let z_ref = real_matrix_as_mat_ref(&instruments, "instruments")?;
    let cfg = SurConfig {
        iterated,
        debiased_sigma,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        alpha: level_to_alpha(level)?,
    };
    let fit = ThreeSlsModel::fit(&sys_eqs, z_ref, &cfg).map_err(so_err)?;
    three_sls_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_fama_macbeth(
    returns: RealSexp,
    factors: RealSexp,
    se_method: &str,
    include_intercept: bool,
    level: f64,
    time_ids: Option<Sexp>,
    hac_lags: Option<i32>,
    factor_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let r_ref = real_matrix_as_mat_ref(&returns, "returns")?;
    let f_ref = real_matrix_as_mat_ref(&factors, "factors")?;
    let tids = match opt_sexp_to_time_ids(time_ids)? {
        Some(v) => v,
        None => (0..r_ref.nrows()).collect(),
    };
    let fnames =
        opt_string_vec(factor_names).or_else(|| extract_matrix_colnames(&factors, f_ref.ncols()));
    let cfg = FamaMacBethConfig {
        se_method: parse_fm_se_method(se_method)?,
        hac_lags: parse_opt_nonneg_usize(hac_lags, "hac_lags")?,
        include_intercept,
        alpha: level_to_alpha(level)?,
        factor_names: fnames,
    };
    let fit = FamaMacBeth::fit(r_ref, f_ref, &tids, &cfg).map_err(so_err)?;
    fama_macbeth_fit_to_r(fit, level)
}

// ============================================================================
// 4. Staggered DiD, Event Study, HonestDiD & Synthetic DiD / ASCM
// ============================================================================

#[savvy]
fn rs_panel_event_study(
    y: RealSexp,
    unit_id: Sexp,
    time_id: Sexp,
    first_treat: Sexp,
    ref_period: i32,
    cluster_by_unit: bool,
    level: f64,
    min_event: Option<i32>,
    max_event: Option<i32>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let u_ids = extract_group_ids(unit_id, "unit_id")?;
    let t_ids = validate_nonneg_usize_sexp(time_id, "time_id")?;
    let ft_ids = validate_opt_first_treat_sexp(first_treat, "first_treat")?;
    let cfg = EventStudyConfig {
        ref_period: parse_isize_i32(ref_period, "ref_period")?,
        min_event: parse_opt_isize_i32(min_event, "min_event")?,
        max_event: parse_opt_isize_i32(max_event, "max_event")?,
        cluster_by_unit,
        alpha: level_to_alpha(level)?,
    };
    let fit = EventStudy::fit(y_s, &u_ids, &t_ids, &ft_ids, &cfg).map_err(so_err)?;
    event_study_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_sun_abraham(
    y: RealSexp,
    unit_id: Sexp,
    time_id: Sexp,
    first_treat: Sexp,
    ref_period: i32,
    cluster_by_unit: bool,
    level: f64,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let u_ids = extract_group_ids(unit_id, "unit_id")?;
    let t_ids = validate_nonneg_usize_sexp(time_id, "time_id")?;
    let ft_ids = validate_opt_first_treat_sexp(first_treat, "first_treat")?;
    let cfg = SunAbrahamConfig {
        ref_period: parse_isize_i32(ref_period, "ref_period")?,
        cluster_by_unit,
        alpha: level_to_alpha(level)?,
    };
    let fit = SunAbraham::fit(y_s, &u_ids, &t_ids, &ft_ids, &cfg).map_err(so_err)?;
    sun_abraham_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_borusyak_imputation(
    y: RealSexp,
    unit_id: Sexp,
    time_id: Sexp,
    first_treat: Sexp,
    hdfe_tol: f64,
    hdfe_max_iter: i32,
    level: f64,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let u_ids = extract_group_ids(unit_id, "unit_id")?;
    let t_ids = validate_nonneg_usize_sexp(time_id, "time_id")?;
    let ft_ids = validate_opt_first_treat_sexp(first_treat, "first_treat")?;
    let cfg = BorusyakConfig {
        hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
        hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
        alpha: level_to_alpha(level)?,
    };
    let fit = BorusyakImputation::fit(y_s, &u_ids, &t_ids, &ft_ids, &cfg).map_err(so_err)?;
    borusyak_fit_to_r(fit, level)
}

#[savvy]
fn rs_panel_synthetic_did(
    y_panel: RealSexp,
    treated_units: Sexp,
    treat_time: i32,
    se_method: &str,
    n_reps: i32,
    seed: i32,
    level: f64,
    ipm_tol: f64,
    zeta_unit: Option<f64>,
    zeta_time: Option<f64>,
) -> savvy::Result<Sexp> {
    let y_ref = real_matrix_as_mat_ref(&y_panel, "y_panel")?;
    let treated_0 =
        validate_positive_1based_indices(treated_units, "treated_units", y_ref.nrows())?;
    let tt_0 = validate_1based_index_scalar(treat_time, "treat_time", y_ref.ncols())?;
    let cfg = SdidConfig {
        se_method: parse_sdid_se_method(se_method)?,
        n_reps: validate_positive_usize(n_reps, "n_reps")?,
        seed: validate_seed(seed)?,
        alpha: level_to_alpha(level)?,
        zeta_unit: parse_opt_scalar_f64(zeta_unit, "zeta_unit")?,
        zeta_time: parse_opt_scalar_f64(zeta_time, "zeta_time")?,
        ipm_tol: validate_scalar_f64(ipm_tol, "ipm_tol")?,
    };
    let fit = SyntheticDid::fit(y_ref, &treated_0, tt_0, &cfg).map_err(so_err)?;
    sdid_fit_to_r(fit, y_ref.nrows() * y_ref.ncols(), level)
}

#[savvy]
fn rs_panel_augmented_synth(
    y_panel: RealSexp,
    treated_unit: i32,
    treat_time: i32,
    scm_ridge: f64,
    ipm_tol: f64,
    lambda: Option<f64>,
) -> savvy::Result<Sexp> {
    let y_ref = real_matrix_as_mat_ref(&y_panel, "y_panel")?;
    let tu_0 = validate_1based_index_scalar(treated_unit, "treated_unit", y_ref.nrows())?;
    let tt_0 = validate_1based_index_scalar(treat_time, "treat_time", y_ref.ncols())?;
    let cfg = AugSynthConfig {
        lambda: parse_opt_scalar_f64(lambda, "lambda")?,
        scm_ridge: validate_scalar_f64(scm_ridge, "scm_ridge")?,
        ipm_tol: validate_scalar_f64(ipm_tol, "ipm_tol")?,
    };
    let fit = AugmentedSynth::fit(y_ref, tu_0, tt_0, &cfg).map_err(so_err)?;
    aug_synth_fit_to_r(fit, y_ref.nrows() * y_ref.ncols())
}

#[savvy]
fn rs_panel_honest_did(
    beta_hat: RealSexp,
    vcov: RealSexp,
    n_pre: i32,
    l_vec: RealSexp,
    method: &str,
    m_bar: f64,
    m: f64,
    level: f64,
) -> savvy::Result<Sexp> {
    let b_s = validate_finite_real_slice("beta_hat", beta_hat.as_slice())?;
    let v_ref = real_matrix_as_mat_ref(&vcov, "vcov")?;
    let l_s = validate_finite_real_slice("l_vec", l_vec.as_slice())?;
    let n_pre_u = validate_positive_usize(n_pre, "n_pre")?;
    let hd_method = match method.to_ascii_lowercase().as_str() {
        "relative_magnitudes" | "relative-magnitudes" | "rm" => {
            HonestDidMethod::RelativeMagnitudes {
                m_bar: validate_scalar_f64(m_bar, "m_bar")?,
            }
        }
        "smoothness" | "sd" | "second_differences" => HonestDidMethod::Smoothness {
            m: validate_scalar_f64(m, "m")?,
        },
        other => {
            return Err(savvy::Error::new(format!(
                "invalid HonestDiD method `{other}` (expected 'relative_magnitudes' or 'smoothness')"
            )));
        }
    };
    let alpha = level_to_alpha(level)?;
    let res = HonestDidSensitivity::compute(b_s, v_ref, n_pre_u, l_s, hd_method, alpha)
        .map_err(so_err)?;
    honest_did_result_to_r(res, level)
}

// ============================================================================
// 5. Panel, IV & RDD Diagnostic Hypothesis Tests
// ============================================================================

#[savvy]
fn rs_panel_hausman_test(
    fe_beta: RealSexp,
    fe_vcov: RealSexp,
    re_beta: RealSexp,
    re_vcov: RealSexp,
) -> savvy::Result<Sexp> {
    let fb = validate_finite_real_slice("fe_beta", fe_beta.as_slice())?;
    let fv = real_matrix_as_mat_ref(&fe_vcov, "fe_vcov")?;
    let rb = validate_finite_real_slice("re_beta", re_beta.as_slice())?;
    let rv = real_matrix_as_mat_ref(&re_vcov, "re_vcov")?;
    let ht = hausman_test(fb, fv, rb, rv).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_panel_pesaran_cd_test(
    residuals: RealSexp,
    entity_ids: Sexp,
    time_ids: Sexp,
) -> savvy::Result<Sexp> {
    let r_s = validate_finite_real_slice("residuals", residuals.as_slice())?;
    let eids = extract_group_ids(entity_ids, "entity_ids")?;
    let tids = validate_nonneg_usize_sexp(time_ids, "time_ids")?;
    let ht = pesaran_cd_test(r_s, &eids, &tids).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_panel_rdd_density_test(running_var: RealSexp, cutoff: f64) -> savvy::Result<Sexp> {
    let r_s = validate_finite_real_slice("running_var", running_var.as_slice())?;
    let c = validate_scalar_f64(cutoff, "cutoff")?;
    let res = rdd_density_test(r_s, c).map_err(so_err)?;
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(
        0,
        "density_left",
        OwnedRealSexp::try_from_scalar(res.density_left)?,
    )?;
    out.set_name_and_value(
        1,
        "density_right",
        OwnedRealSexp::try_from_scalar(res.density_right)?,
    )?;
    out.set_name_and_value(2, "diff", OwnedRealSexp::try_from_scalar(res.diff)?)?;
    out.set_name_and_value(
        3,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(
        4,
        "t_statistic",
        OwnedRealSexp::try_from_scalar(res.t_statistic)?,
    )?;
    out.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        6,
        "bandwidth_left",
        OwnedRealSexp::try_from_scalar(res.bandwidth_left)?,
    )?;
    out.set_name_and_value(
        7,
        "bandwidth_right",
        OwnedRealSexp::try_from_scalar(res.bandwidth_right)?,
    )?;
    out.set_name_and_value(
        8,
        "n_left",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_left))?,
    )?;
    out.set_name_and_value(
        9,
        "n_right",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_right))?,
    )?;
    out.set_name_and_value(
        10,
        "n_eff_left",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_eff_left))?,
    )?;
    out.set_name_and_value(
        11,
        "n_eff_right",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_eff_right))?,
    )?;
    out.set_name_and_value(12, "test", hypothesis_test_to_r(res.test)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_panel_iv_c_statistic(
    y: RealSexp,
    x_endog: RealSexp,
    z_excl: RealSexp,
    suspect_indices: Sexp,
    vcov: &str,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    drop_singletons: bool,
    nested_fe_dof_adjust: bool,
    hdfe_tol: f64,
    hdfe_max_iter: i32,
    small_sample: bool,
    level: f64,
    x_exog: Option<RealSexp>,
    fe_groups: Option<ListSexp>,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let x_en_ref = real_matrix_as_mat_ref(&x_endog, "x_endog")?;
    let z_ref = real_matrix_as_mat_ref(&z_excl, "z_excl")?;
    let x_ex_ref = match &x_exog {
        Some(m) => Some(real_matrix_as_mat_ref(m, "x_exog")?),
        None => None,
    };
    let suspect_0 =
        validate_positive_1based_indices(suspect_indices, "suspect_indices", z_ref.ncols())?;
    let fe_vecs = extract_fe_list(fe_groups)?;
    let t_ids = opt_sexp_to_time_ids(time_ids)?;
    let cfg = IvConfig {
        vcov: build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?,
        weights: parse_weights(opt_real_vec(weights, "weights")?, None)?,
        fe_groups: if fe_vecs.is_empty() {
            None
        } else {
            Some(fe_vecs)
        },
        drop_singletons,
        nested_fe_dof_adjust,
        hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
        hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
        small_sample,
        alpha: level_to_alpha(level)?,
        ..IvConfig::default()
    };
    let ht = c_statistic(y_s, x_ex_ref, x_en_ref, z_ref, &suspect_0, &cfg).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_panel_iv_endogeneity_c_statistic(
    y: RealSexp,
    x_endog: RealSexp,
    z_excl: RealSexp,
    vcov: &str,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    drop_singletons: bool,
    nested_fe_dof_adjust: bool,
    hdfe_tol: f64,
    hdfe_max_iter: i32,
    small_sample: bool,
    level: f64,
    x_exog: Option<RealSexp>,
    tested_endog_indices: Option<Sexp>,
    fe_groups: Option<ListSexp>,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let x_en_ref = real_matrix_as_mat_ref(&x_endog, "x_endog")?;
    let z_ref = real_matrix_as_mat_ref(&z_excl, "z_excl")?;
    let x_ex_ref = match &x_exog {
        Some(m) => Some(real_matrix_as_mat_ref(m, "x_exog")?),
        None => None,
    };
    let tested_0 = match tested_endog_indices {
        None => None,
        Some(sexp) if sexp.is_null() => None,
        Some(sexp) => Some(validate_positive_1based_indices(
            sexp,
            "tested_endog_indices",
            x_en_ref.ncols(),
        )?),
    };
    let fe_vecs = extract_fe_list(fe_groups)?;
    let t_ids = opt_sexp_to_time_ids(time_ids)?;
    let cfg = IvConfig {
        vcov: build_panel_vcov(
            vcov,
            cluster,
            t_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
        )?,
        weights: parse_weights(opt_real_vec(weights, "weights")?, None)?,
        fe_groups: if fe_vecs.is_empty() {
            None
        } else {
            Some(fe_vecs)
        },
        drop_singletons,
        nested_fe_dof_adjust,
        hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
        hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
        small_sample,
        alpha: level_to_alpha(level)?,
        ..IvConfig::default()
    };
    let ht = endogeneity_c_statistic(y_s, x_ex_ref, x_en_ref, z_ref, tested_0.as_deref(), &cfg)
        .map_err(so_err)?;
    hypothesis_test_to_r(ht)
}
