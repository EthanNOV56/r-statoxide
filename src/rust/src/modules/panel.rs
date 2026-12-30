//! Panel econometrics, multi-equation systems, staggered DiD, synthetic DiD/ASCM,
//! and panel/IV/RDD diagnostic tests (`so-panel`) via `savvy`.

#![forbid(unsafe_code)]
#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with full panel configuration options"
)]

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};

use indexmap::IndexSet;
use savvy::{
    savvy, FunctionArgs, FunctionSexp, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp,
    OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp,
    TypedSexp,
};
use so_core::{ConfInt, MissingPolicy, OwnedColumn, SoError, SoResult, Table, WeightKind, Weights};
use so_dist::{ContinuousDist, StudentT};
use so_formula::{Factor, Formula, FormulaEncoding};
use so_linalg::{HdfeSpec, Mat, MatRef};
use so_optim::OptimConfig;
use so_panel::{
    c_statistic, el_mean_ci, empirical_likelihood_estimating_eq, empirical_likelihood_mean,
    empirical_likelihood_mean_1d, endogeneity_c_statistic, feglm_multi, fenegbin_multi,
    feols_multi, fepois_multi, hausman_test, pesaran_cd_test, rdd_density_test, ritest_feols,
    ritest_ols, AugSynthConfig, AugSynthFit, AugmentedSynth, BetweenModel, BorusyakConfig,
    BorusyakFit, BorusyakImputation, DynamicPanelConfig, DynamicPanelGmm, DynamicPanelGmmFit,
    DynamicPanelMethod, ElConfig, EmpiricalLikelihoodResult, EquationFit, EventStudy,
    EventStudyConfig, EventStudyFit, EventTimeEstimate, FamaMacBeth, FamaMacBethConfig,
    FamaMacBethFit, FamaMacBethSeMethod, FeGlmConfig, FeGlmFit, FeGlmModel, FeNegBinFit,
    FeNegBinModel, FeOlsConfig, FeOlsFit, FeOlsModel, FePoissonModel, FirstDifferenceModel,
    FixestMulti, GmmMomentCov, GmmMomentFunction, GmmWeighting, HonestDidMethod, HonestDidResult,
    HonestDidSensitivity, IvConfig, IvEstimator, IvFit, IvModel, MultiSplitMode,
    NonlinearGmmConfig, NonlinearGmmFit, NonlinearGmmModel, PanelLinearConfig, PanelLinearFit,
    PanelVcovSpec, PooledOlsModel, PreparedFeOls, RandomEffectsConfig, RandomEffectsFit,
    RandomEffectsModel, ReVarianceMethod, RiPermutationScheme, RiStatKind, RiTestConfig,
    RiTestResult, SdidConfig, SdidFit, SdidSeMethod, SeparationCheck, SunAbraham, SunAbrahamConfig,
    SunAbrahamFit, SurConfig, SurFit, SurModel, SyntheticDid, SystemEquation, ThreeSlsFit,
    ThreeSlsModel,
};
use so_special::norm_isf;

use crate::convert::{
    conf_int_to_r, confint_matrix, extract_opt_weights, hypothesis_test_to_r, level_to_alpha,
    mat_to_r_matrix, named_bool_vec, named_real_vec, opt_real_vec, opt_string_vec,
    parse_glm_family_ext, parse_hac_kernel, parse_scale_method, parse_weights, resolve_glm_link,
    scalar_bool, so_err, usize_to_i32, weight_kind_label,
};
use crate::modules::table::parse_table_format;
use crate::na_bridge::{
    classify_real, extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy,
    extract_r_table, extract_real_vec_for_policy, is_r_na_int, is_r_na_logical,
    parse_missing_policy, real_matrix_as_mat_ref, validate_finite_real_slice,
    validate_nonneg_usize, validate_nonneg_usize_sexp, validate_opt_first_treat_sexp,
    validate_positive_usize, validate_scalar_f64, validate_seed, RealSentinel,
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
        Some(sexp) => {
            let raw = extract_time_ids_with_na(sexp, "time_ids")?;
            Ok(Some(unwrap_non_na_ids(&raw, None, "time_ids")?))
        }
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
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.active_mask,
            self.fit.n_obs,
            self.fit.n_obs_input,
            self.fit.has_interior_omission,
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
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let h_tol = validate_scalar_f64(hdfe_tol, "hdfe_tol")?;
        let h_max = validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?;
        let alpha = level_to_alpha(level)?;
        let prep = prepare_formula_panel(
            &data,
            formula,
            false,
            &MultiSplitMode::None,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            None,
        )?;
        let cfg = FeOlsConfig {
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: h_tol,
            hdfe_max_iter: h_max,
            alpha,
            col_names: None,
        };
        let mut fit = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                FeOlsModel::fit_formula(formula, &view, &cfg).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                FeOlsModel::fit_formula(formula, &t.as_view(), &cfg).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            remap_feols_fit_rows(&mut fit, kept, prep.orig_nrows, prep.has_interior);
        }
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
        let mut y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let n_rows = x_ref.nrows();
        if y_vec.len() != n_rows {
            return Err(savvy::Error::new(format!(
                "`y` length ({}) does not match row count of `x` ({n_rows})",
                y_vec.len()
            )));
        }
        let mut missing_rows = vec![false; n_rows];
        let fe_vecs =
            extract_fe_list_for_policy(Some(fe_groups), n_rows, policy, &mut missing_rows)?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let vcov_spec = build_panel_vcov_for_policy(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            n_rows,
            policy,
            &mut missing_rows,
        )?;
        for (i, &is_missing) in missing_rows.iter().enumerate() {
            if is_missing {
                y_vec[i] = f64::NAN;
            }
        }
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
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.active_mask,
            self.fit.n_obs,
            self.fit.n_obs_input,
            self.fit.has_interior_omission,
        )?;
        let (mat, _) = self.fit.recompute_vcov(&spec).map_err(so_err)?;
        mat_to_r_matrix(
            mat.as_ref(),
            Some(&self.fit.col_names),
            Some(&self.fit.col_names),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        feols_coef_table_r(&self.fit, level)
    }

    fn coef_table_with_vcov(
        &self,
        level: f64,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let updated = self.fit_with_vcov(
            vcov,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            cluster,
            time_ids,
            lags,
        )?;
        feols_coef_table_r(&updated, level)
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        feols_confint_r(&self.fit, level)
    }

    fn confint_with_vcov(
        &self,
        level: f64,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let updated = self.fit_with_vcov(
            vcov,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            cluster,
            time_ids,
            lags,
        )?;
        feols_confint_r(&updated, level)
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
        let n_rows = x_ref.nrows();
        let mut ys_owned = extract_multi_outcomes_sexp(ys, n_rows, allow_missing)?;
        let mut missing_rows = vec![false; n_rows];
        let fe_vecs = extract_fe_list_for_policy(fe_groups, n_rows, policy, &mut missing_rows)?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let vcov_spec = build_panel_vcov_for_policy(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            n_rows,
            policy,
            &mut missing_rows,
        )?;
        for (i, &is_missing) in missing_rows.iter().enumerate() {
            if is_missing {
                for y_col in &mut ys_owned {
                    y_col[i] = f64::NAN;
                }
            }
        }
        let y_refs: Vec<&[f64]> = ys_owned.iter().map(Vec::as_slice).collect();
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

// ============================================================================
// Wave A3: HDFE GLM / PPML / NegBin, FixestMulti & Randomization Inference
// ============================================================================

fn parse_separation_check(name: &str) -> savvy::Result<SeparationCheck> {
    match name.to_ascii_lowercase().as_str() {
        "none" | "off" => Ok(SeparationCheck::None),
        "fe_only" | "fe-only" | "fe" => Ok(SeparationCheck::FeOnly),
        "fe_and_relu" | "fe-and-relu" | "cgz" | "relu" | "default" => {
            Ok(SeparationCheck::FeAndReLu)
        }
        other => Err(savvy::Error::new(format!(
            "invalid separation_check `{other}` (expected 'none', 'fe_only', or 'fe_and_relu')"
        ))),
    }
}

fn parse_multi_split_mode(
    split: Option<&str>,
    fsplit: Option<&str>,
) -> savvy::Result<MultiSplitMode> {
    match (split, fsplit) {
        (Some(_), Some(_)) => Err(savvy::Error::new(
            "cannot specify both `split` and `fsplit`; provide at most one",
        )),
        (Some(col), None) => {
            if col.is_empty() {
                return Err(savvy::Error::new("`split` column name must be non-empty"));
            }
            Ok(MultiSplitMode::Split(col.to_owned()))
        }
        (None, Some(col)) => {
            if col.is_empty() {
                return Err(savvy::Error::new("`fsplit` column name must be non-empty"));
            }
            Ok(MultiSplitMode::FSplit(col.to_owned()))
        }
        (None, None) => Ok(MultiSplitMode::None),
    }
}

fn parse_ri_stat_kind(name: &str) -> savvy::Result<RiStatKind> {
    match name.to_ascii_lowercase().as_str() {
        "coef" | "c" | "randomization_c" | "randomization-c" => Ok(RiStatKind::Coef),
        "t_stat" | "t-stat" | "tstat" | "t" | "randomization_t" | "randomization-t" => {
            Ok(RiStatKind::TStat)
        }
        other => Err(savvy::Error::new(format!(
            "invalid stat_kind `{other}` (expected 'coef' or 't_stat')"
        ))),
    }
}

fn parse_ri_scheme_for_policy(
    scheme: &str,
    strata: Option<Sexp>,
    perm_clusters: Option<Sexp>,
    n_rows: usize,
    policy: MissingPolicy,
    missing_rows: &mut [bool],
) -> savvy::Result<RiPermutationScheme> {
    let strata_opt = strata.filter(|s| !s.is_null());
    let perm_cl_opt = perm_clusters.filter(|s| !s.is_null());
    match scheme.to_ascii_lowercase().as_str() {
        "unrestricted" | "free" => {
            if strata_opt.is_some() || perm_cl_opt.is_some() {
                return Err(savvy::Error::new(
                    "scheme = 'unrestricted' does not accept `strata` or `perm_clusters`",
                ));
            }
            Ok(RiPermutationScheme::Unrestricted)
        }
        "within_strata" | "within-strata" | "strata" => {
            if perm_cl_opt.is_some() {
                return Err(savvy::Error::new(
                    "scheme = 'within_strata' does not accept `perm_clusters`; use 'within_strata_and_cluster'",
                ));
            }
            let st_sexp = strata_opt.ok_or_else(|| {
                savvy::Error::new("scheme = 'within_strata' requires non-NULL `strata`")
            })?;
            let raw = extract_group_ids_with_na(st_sexp, "strata")?;
            Ok(RiPermutationScheme::WithinStrata {
                strata: resolve_ids_for_policy(raw, n_rows, "strata", policy, missing_rows)?,
            })
        }
        "cluster" | "clustered" => {
            if strata_opt.is_some() {
                return Err(savvy::Error::new(
                    "scheme = 'cluster' does not accept `strata`; use 'within_strata_and_cluster'",
                ));
            }
            let cl_sexp = perm_cl_opt.ok_or_else(|| {
                savvy::Error::new("scheme = 'cluster' requires non-NULL `perm_clusters`")
            })?;
            let raw = extract_group_ids_with_na(cl_sexp, "perm_clusters")?;
            Ok(RiPermutationScheme::Cluster {
                clusters: resolve_ids_for_policy(
                    raw,
                    n_rows,
                    "perm_clusters",
                    policy,
                    missing_rows,
                )?,
            })
        }
        "within_strata_and_cluster" | "within-strata-and-cluster" | "strata_cluster" => {
            let st_sexp = strata_opt.ok_or_else(|| {
                savvy::Error::new("scheme = 'within_strata_and_cluster' requires non-NULL `strata`")
            })?;
            let cl_sexp = perm_cl_opt.ok_or_else(|| {
                savvy::Error::new(
                    "scheme = 'within_strata_and_cluster' requires non-NULL `perm_clusters`",
                )
            })?;
            let raw_st = extract_group_ids_with_na(st_sexp, "strata")?;
            let raw_cl = extract_group_ids_with_na(cl_sexp, "perm_clusters")?;
            Ok(RiPermutationScheme::WithinStrataAndCluster {
                strata: resolve_ids_for_policy(raw_st, n_rows, "strata", policy, missing_rows)?,
                clusters: resolve_ids_for_policy(
                    raw_cl,
                    n_rows,
                    "perm_clusters",
                    policy,
                    missing_rows,
                )?,
            })
        }
        other => Err(savvy::Error::new(format!(
            "invalid scheme `{other}` (expected 'unrestricted', 'within_strata', 'cluster', or 'within_strata_and_cluster')"
        ))),
    }
}

fn extract_opt_offset(
    offset: Option<RealSexp>,
    policy: MissingPolicy,
) -> savvy::Result<Option<Vec<f64>>> {
    match offset {
        None => Ok(None),
        Some(r) => Ok(Some(extract_real_vec_for_policy(&r, "offset", policy)?)),
    }
}

fn collect_formula_referenced_vars(parsed: &Formula) -> IndexSet<String> {
    let mut iset = IndexSet::new();
    if let Some(ref lhs) = parsed.lhs {
        lhs.referenced_vars(&mut iset);
    }
    for term in &parsed.terms {
        term.referenced_vars(&mut iset);
    }
    for fe in &parsed.fe_terms {
        fe.referenced_vars(&mut iset);
    }
    for off in &parsed.offsets {
        off.referenced_vars(&mut iset);
    }
    if let Some(ref iv) = parsed.iv {
        for t in &iv.endog {
            t.referenced_vars(&mut iset);
        }
        for t in &iv.instruments {
            t.referenced_vars(&mut iset);
        }
    }
    for re in &parsed.random_effects {
        for t in &re.terms {
            t.referenced_vars(&mut iset);
        }
        for g in &re.group_vars {
            iset.insert(g.clone());
        }
    }
    iset
}

fn feols_coef_table_r(fit: &FeOlsFit, level: f64) -> savvy::Result<Sexp> {
    let alpha = level_to_alpha(level)?;
    let crit = if fit.df_t.is_finite() && fit.df_t > 0.0 {
        StudentT::new(fit.df_t).map_err(so_err)?.isf(0.5 * alpha)
    } else {
        norm_isf(0.5 * alpha)
    };
    let lower: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(fit.std_errors.iter())
        .map(|(&b, &se)| b - crit * se)
        .collect();
    let upper: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(fit.std_errors.iter())
        .map(|(&b, &se)| b + crit * se)
        .collect();

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "term", OwnedStringSexp::try_from_slice(&fit.col_names)?)?;
    out.set_name_and_value(
        1,
        "estimate",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(
        2,
        "std_error",
        OwnedRealSexp::try_from_slice(&fit.std_errors)?,
    )?;
    out.set_name_and_value(
        3,
        "statistic",
        OwnedRealSexp::try_from_slice(&fit.t_values)?,
    )?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_slice(&fit.p_values)?)?;
    out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
    out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
    out.set_name_and_value(
        7,
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(fit.vcov_kind.to_string())?,
    )?;
    Ok(out.into())
}

fn feols_confint_r(fit: &FeOlsFit, level: f64) -> savvy::Result<Sexp> {
    let alpha = level_to_alpha(level)?;
    let crit = if fit.df_t.is_finite() && fit.df_t > 0.0 {
        StudentT::new(fit.df_t).map_err(so_err)?.isf(0.5 * alpha)
    } else {
        norm_isf(0.5 * alpha)
    };
    let lower: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(fit.std_errors.iter())
        .map(|(&b, &se)| b - crit * se)
        .collect();
    let upper: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(fit.std_errors.iter())
        .map(|(&b, &se)| b + crit * se)
        .collect();
    confint_matrix(&fit.col_names, &lower, &upper, level)
}

fn formula_has_dot(parsed: &Formula) -> bool {
    parsed
        .terms
        .iter()
        .any(|t| t.factors.iter().any(|f| matches!(f, Factor::Dot)))
}

/// Extract chronological non-negative integer `time_ids` preserving true numeric period values,
/// mapping `NA_integer_` / `NA_real_` / `NaN` to `None` while unconditionally rejecting `±Inf`,
/// negative values, fractional floats, factors, strings, and logicals.
fn extract_time_ids_with_na(sexp: Sexp, name: &str) -> savvy::Result<Vec<Option<usize>>> {
    const MAX_EXACT_F64_INT: f64 = 9_007_199_254_740_992.0; // 2^53

    match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            if int_s.get_attrib("levels")?.is_some() {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a non-negative integer period vector, not a factor"
                )));
            }
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    out.push(None);
                } else if v < 0 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain non-negative integers, got {v} at 1-based index {}",
                        idx + 1
                    )));
                } else {
                    out.push(Some(v as usize));
                }
            }
            Ok(out)
        }
        TypedSexp::Real(r) => {
            let slice = r.as_slice();
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                match classify_real(v) {
                    RealSentinel::Infinite => {
                        return Err(savvy::Error::new(format!(
                            "non-finite input in `{name}` at 1-based index {}: found Inf/-Inf",
                            idx + 1
                        )));
                    }
                    RealSentinel::NaReal | RealSentinel::Nan => out.push(None),
                    RealSentinel::Finite => {
                        if v < 0.0 || v.fract() != 0.0 || v > MAX_EXACT_F64_INT {
                            return Err(savvy::Error::new(format!(
                                "`{name}` must contain non-negative integer periods, got {v} at 1-based index {}",
                                idx + 1
                            )));
                        }
                        out.push(Some(v as usize));
                    }
                }
            }
            Ok(out)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a non-negative integer or integer-valued numeric vector, got `{ty}`"
            )))
        }
    }
}

/// Extract deterministic 0-based group IDs mapping R missing sentinels (`NA_integer_`,
/// `NA_character_`, `NA_real_`/`NaN`, `NA_logical_`) to `None` while unconditionally rejecting `±Inf`.
fn extract_group_ids_with_na(sexp: Sexp, name: &str) -> savvy::Result<Vec<Option<usize>>> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            let mut map: BTreeMap<i32, usize> = BTreeMap::new();
            let mut out = Vec::with_capacity(raw.len());
            for &v in raw {
                if is_r_na_int(v) {
                    out.push(None);
                } else {
                    let next_id = map.len();
                    let id = *map.entry(v).or_insert(next_id);
                    out.push(Some(id));
                }
            }
            Ok(out)
        }
        TypedSexp::String(str_s) => {
            let mut map: BTreeMap<&str, usize> = BTreeMap::new();
            let mut out = Vec::with_capacity(str_s.len());
            for s in str_s.iter() {
                if s.is_na() {
                    out.push(None);
                } else {
                    let next_id = map.len();
                    let id = *map.entry(s).or_insert(next_id);
                    out.push(Some(id));
                }
            }
            Ok(out)
        }
        TypedSexp::Real(r) => {
            let slice = r.as_slice();
            let mut map: BTreeMap<u64, usize> = BTreeMap::new();
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                match classify_real(v) {
                    RealSentinel::Infinite => {
                        return Err(savvy::Error::new(format!(
                            "non-finite input in grouping vector `{name}` at 1-based index {}: found Inf/-Inf",
                            idx + 1
                        )));
                    }
                    RealSentinel::NaReal | RealSentinel::Nan => out.push(None),
                    RealSentinel::Finite => {
                        let norm = if v == 0.0 { 0.0_f64 } else { v };
                        let bits = norm.to_bits();
                        let next_id = map.len();
                        let id = *map.entry(bits).or_insert(next_id);
                        out.push(Some(id));
                    }
                }
            }
            Ok(out)
        }
        TypedSexp::Logical(lgl_s) => {
            let raw = lgl_s.as_slice_raw();
            let mut out = Vec::with_capacity(raw.len());
            for &v in raw {
                if is_r_na_logical(v) {
                    out.push(None);
                } else {
                    out.push(Some(usize::from(v != 0)));
                }
            }
            Ok(out)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "unsupported grouping vector type `{ty}` for `{name}`"
            )))
        }
    }
}

fn extract_cluster_ways_with_na(sexp: Sexp, name: &str) -> savvy::Result<Vec<Vec<Option<usize>>>> {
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
                ways.push(extract_group_ids_with_na(
                    elem,
                    &format!("{name}[[{}]]", idx + 1),
                )?);
            }
            Ok(ways)
        }
        other => Ok(vec![extract_group_ids_with_na(Sexp(other.into()), name)?]),
    }
}

fn unwrap_non_na_ids(
    ids: &[Option<usize>],
    orig_indices: Option<&[usize]>,
    name: &str,
) -> savvy::Result<Vec<usize>> {
    let mut out = Vec::with_capacity(ids.len());
    for (pos, &opt) in ids.iter().enumerate() {
        match opt {
            Some(v) => out.push(v),
            None => {
                let row_1based = orig_indices.map_or(pos + 1, |idx| idx[pos] + 1);
                return Err(savvy::Error::new(format!(
                    "missing NA value in `{name}` at active 1-based row {row_1based}"
                )));
            }
        }
    }
    Ok(out)
}

fn resolve_ids_for_policy(
    ids_opt: Vec<Option<usize>>,
    n_rows: usize,
    name: &str,
    policy: MissingPolicy,
    missing_rows: &mut [bool],
) -> savvy::Result<Vec<usize>> {
    if ids_opt.len() != n_rows {
        return Err(savvy::Error::new(format!(
            "`{name}` length ({}) does not match row count ({n_rows})",
            ids_opt.len()
        )));
    }
    let mut out = Vec::with_capacity(n_rows);
    for (i, opt) in ids_opt.into_iter().enumerate() {
        match opt {
            Some(v) => out.push(v),
            None if policy == MissingPolicy::Omit => {
                missing_rows[i] = true;
                out.push(0);
            }
            None => {
                return Err(savvy::Error::new(format!(
                    "missing NA value in `{name}` at 1-based index {}",
                    i + 1
                )));
            }
        }
    }
    Ok(out)
}

fn extract_fe_list_for_policy(
    fe_groups: Option<ListSexp>,
    n_rows: usize,
    policy: MissingPolicy,
    missing_rows: &mut [bool],
) -> savvy::Result<Vec<Vec<usize>>> {
    match fe_groups {
        None => Ok(Vec::new()),
        Some(lst) => {
            let mut fe_vecs = Vec::with_capacity(lst.len());
            for (idx, (_, sexp)) in lst.iter().enumerate() {
                let name = format!("fe_groups[[{}]]", idx + 1);
                let raw = extract_group_ids_with_na(sexp, &name)?;
                fe_vecs.push(resolve_ids_for_policy(
                    raw,
                    n_rows,
                    &name,
                    policy,
                    missing_rows,
                )?);
            }
            Ok(fe_vecs)
        }
    }
}

fn build_panel_vcov_for_policy(
    vcov_type: &str,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    n_rows: usize,
    policy: MissingPolicy,
    missing_rows: &mut [bool],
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
        | "onewaycluster" | "multi_way_cluster" | "multi-way-cluster" | "multiway_cluster"
        | "multiwaycluster" | "multiway" | "twoway_cluster" | "two_way_cluster"
        | "two-way-cluster" => {
            let force_multi = matches!(
                vcov_type.to_ascii_lowercase().as_str(),
                "multi_way_cluster"
                    | "multi-way-cluster"
                    | "multiway_cluster"
                    | "multiwaycluster"
                    | "multiway"
                    | "twoway_cluster"
                    | "two_way_cluster"
                    | "two-way-cluster"
            );
            let sexp = cluster.ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'Cluster' requires a non-NULL `cluster` vector or list of vectors",
                )
            })?;
            let raw_ways = extract_cluster_ways_with_na(sexp, "cluster")?;
            let n_ways = raw_ways.len();
            let mut ways = Vec::with_capacity(n_ways);
            for (idx, w) in raw_ways.into_iter().enumerate() {
                let w_name = if n_ways == 1 {
                    "cluster".to_owned()
                } else {
                    format!("cluster[[{}]]", idx + 1)
                };
                ways.push(resolve_ids_for_policy(
                    w,
                    n_rows,
                    &w_name,
                    policy,
                    missing_rows,
                )?);
            }
            if !force_multi && ways.len() == 1 {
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
        "driscoll_kraay" | "driscoll-kraay" | "driscollkraay" | "dk" => {
            let sexp = time_ids.filter(|s| !s.is_null()).ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'DriscollKraay' requires a non-NULL `time_ids` period vector",
                )
            })?;
            let raw_tids = extract_time_ids_with_na(sexp, "time_ids")?;
            let tids = resolve_ids_for_policy(raw_tids, n_rows, "time_ids", policy, missing_rows)?;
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

fn collect_factor_cat_and_numeric_vars(
    factor: &Factor,
    cat_vars: &mut IndexSet<String>,
    numeric_vars: &mut IndexSet<String>,
) {
    match factor {
        Factor::Categorical { var, .. } => {
            cat_vars.insert(var.clone());
        }
        Factor::Indicator(spec) => {
            cat_vars.insert(spec.factor_var.clone());
            if let Some(v) = &spec.interact_var {
                numeric_vars.insert(v.clone());
            }
        }
        Factor::Dot => {}
        other => {
            other.referenced_vars(numeric_vars);
        }
    }
}

fn collect_formula_cat_and_numeric_vars(
    parsed: &Formula,
    cat_vars: &mut IndexSet<String>,
    numeric_vars: &mut IndexSet<String>,
) {
    if let Some(lhs) = &parsed.lhs {
        lhs.referenced_vars(numeric_vars);
    }
    for term in &parsed.terms {
        for f in &term.factors {
            collect_factor_cat_and_numeric_vars(f, cat_vars, numeric_vars);
        }
    }
    for fe in &parsed.fe_terms {
        for v in &fe.vars {
            cat_vars.insert(v.clone());
        }
        for s in &fe.slope_vars {
            numeric_vars.insert(s.clone());
        }
    }
    if let Some(iv) = &parsed.iv {
        for term in iv.endog.iter().chain(iv.instruments.iter()) {
            for f in &term.factors {
                collect_factor_cat_and_numeric_vars(f, cat_vars, numeric_vars);
            }
        }
    }
    for re in &parsed.random_effects {
        for v in &re.group_vars {
            cat_vars.insert(v.clone());
        }
        for term in &re.terms {
            for f in &term.factors {
                collect_factor_cat_and_numeric_vars(f, cat_vars, numeric_vars);
            }
        }
    }
    for off in &parsed.offsets {
        off.referenced_vars(numeric_vars);
    }
}

/// Build a post-fit [`PanelVcovSpec`] with chronological `time_ids`, active-row `NA` masking
/// when full `n_obs_input`-length vectors are supplied, and strict interior-omission `HAC` refusal.
fn build_panel_vcov_for_active_fit(
    vcov_type: &str,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    active_mask: &[bool],
    n_obs: usize,
    n_obs_input: usize,
    has_interior_omission: bool,
) -> savvy::Result<PanelVcovSpec> {
    let lags_u = parse_opt_nonneg_usize(lags, "lags")?;
    let active_indices: Vec<usize> = active_mask
        .iter()
        .enumerate()
        .filter_map(|(i, &k)| k.then_some(i))
        .collect();
    match vcov_type.to_ascii_lowercase().as_str() {
        "ols" | "iid" | "classical" | "homoskedastic" | "nonrobust" | "unadjusted" => {
            Ok(PanelVcovSpec::Homoskedastic)
        }
        "hc0" => Ok(PanelVcovSpec::HC0),
        "hc1" | "robust" | "heteroskedastic" => Ok(PanelVcovSpec::HC1),
        "hc2" => Ok(PanelVcovSpec::HC2),
        "hc3" => Ok(PanelVcovSpec::HC3),
        "hc4" => Ok(PanelVcovSpec::HC4),
        "hac" | "nw" | "newey_west" | "newey-west" => {
            if has_interior_omission {
                return Err(savvy::Error::new(
                    "VcovKind::HAC is undefined when interior observations were omitted by MissingPolicy::Omit",
                ));
            }
            Ok(PanelVcovSpec::Hac {
                kernel: parse_hac_kernel(hac_kernel)?,
                lags: lags_u,
            })
        }
        "cluster" | "clustered" | "cl" | "one_way_cluster" | "one-way-cluster"
        | "onewaycluster" | "multi_way_cluster" | "multi-way-cluster" | "multiway_cluster"
        | "multiwaycluster" | "multiway" | "twoway_cluster" | "two_way_cluster"
        | "two-way-cluster" => {
            let force_multi = matches!(
                vcov_type.to_ascii_lowercase().as_str(),
                "multi_way_cluster"
                    | "multi-way-cluster"
                    | "multiway_cluster"
                    | "multiwaycluster"
                    | "multiway"
                    | "twoway_cluster"
                    | "two_way_cluster"
                    | "two-way-cluster"
            );
            let sexp = cluster.ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'Cluster' requires a non-NULL `cluster` vector or list of vectors",
                )
            })?;
            let raw_ways = extract_cluster_ways_with_na(sexp, "cluster")?;
            let slice_to_active = n_obs != n_obs_input
                && active_indices.len() == n_obs
                && raw_ways.iter().all(|w| w.len() == n_obs_input);
            let mut ways = Vec::with_capacity(raw_ways.len());
            for (idx, w) in raw_ways.iter().enumerate() {
                let w_name = if raw_ways.len() == 1 {
                    "cluster".to_owned()
                } else {
                    format!("cluster[[{}]]", idx + 1)
                };
                if slice_to_active {
                    let sub: Vec<Option<usize>> = active_indices.iter().map(|&i| w[i]).collect();
                    ways.push(unwrap_non_na_ids(&sub, Some(&active_indices), &w_name)?);
                } else {
                    ways.push(unwrap_non_na_ids(w, None, &w_name)?);
                }
            }
            if !force_multi && ways.len() == 1 {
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
        "driscoll_kraay" | "driscoll-kraay" | "driscollkraay" | "dk" => {
            let sexp = time_ids.filter(|s| !s.is_null()).ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'DriscollKraay' requires a non-NULL `time_ids` period vector",
                )
            })?;
            let raw_tids = extract_time_ids_with_na(sexp, "time_ids")?;
            let tids = if n_obs != n_obs_input
                && active_indices.len() == n_obs
                && raw_tids.len() == n_obs_input
            {
                let sub: Vec<Option<usize>> = active_indices.iter().map(|&i| raw_tids[i]).collect();
                unwrap_non_na_ids(&sub, Some(&active_indices), "time_ids")?
            } else {
                unwrap_non_na_ids(&raw_tids, None, "time_ids")?
            };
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

enum PanelFormulaTable {
    Borrowed(crate::na_bridge::BorrowedRTable),
    Owned(Table),
}

struct PreparedFormulaPanel {
    table: PanelFormulaTable,
    vcov_spec: PanelVcovSpec,
    weights: Weights,
    offset: Option<Vec<f64>>,
    kept_rows: Option<Vec<usize>>,
    orig_nrows: usize,
    has_interior: bool,
}

fn validate_weights_full_vector(weights: &Weights, orig_nrows: usize) -> savvy::Result<()> {
    let Some(w) = weights.as_slice() else {
        return Ok(());
    };
    if w.len() != orig_nrows {
        return Err(savvy::Error::new(format!(
            "`weights` length ({}) does not match row count ({orig_nrows})",
            w.len()
        )));
    }
    let is_freq = weights.kind() == WeightKind::Frequency;
    for (idx, &v) in w.iter().enumerate() {
        if v.is_infinite() {
            return Err(savvy::Error::new(format!(
                "non-finite input in `weights` at 1-based index {}: found Inf/-Inf",
                idx + 1
            )));
        }
        if v.is_nan() {
            continue;
        }
        if v < 0.0 {
            return Err(savvy::Error::new(format!(
                "`weights` must be non-negative, got {v} at 1-based index {}",
                idx + 1
            )));
        }
        if is_freq && (v.fract() != 0.0 || v > 9_007_199_254_740_992.0) {
            return Err(savvy::Error::new(format!(
                "frequency `weights` must be non-negative integers, got {v} at 1-based index {}",
                idx + 1
            )));
        }
    }
    Ok(())
}

/// Unified formula-table + auxiliary-vector (`weights`, `offset`, `cluster`, `time_ids`)
/// validator and pre-slicer for all formula panel estimators (`so_feols`, `so_feglm`,
/// `so_fepois`, `so_fenegbin`, and `so_*_multi`).
fn prepare_formula_panel(
    df: &ListSexp,
    formula: &str,
    is_multi: bool,
    split_mode: &MultiSplitMode,
    policy: MissingPolicy,
    vcov_type: &str,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    typed_weights: Weights,
    offset_vec: Option<Vec<f64>>,
) -> savvy::Result<PreparedFormulaPanel> {
    if df.is_empty() {
        return Err(savvy::Error::new(
            "data table must have at least one column",
        ));
    }

    // 1. Determine which columns are referenced in ALL specs (safe to pre-slice for Bool/I64
    //    without altering per-branch I4 sample masks) and which logical columns are used in
    //    `split`/`fsplit` or partial categorical/FE/RE branches (encoded as Categorical).
    let mut all_spec_ref: IndexSet<String> = IndexSet::new();
    let mut all_specs_have_dot = false;
    let mut cat_only_bool_cols: IndexSet<String> = IndexSet::new();

    if is_multi {
        let multi = Formula::parse_multi(formula).map_err(so_err)?;
        let mut any_spec_has_dot = false;
        let mut cat_vars: IndexSet<String> = IndexSet::new();
        let mut numeric_vars: IndexSet<String> = IndexSet::new();
        let mut iter = multi.specs.iter();
        if let Some(first) = iter.next() {
            let mut common_dot = formula_has_dot(&first.formula);
            any_spec_has_dot |= common_dot;
            collect_formula_cat_and_numeric_vars(&first.formula, &mut cat_vars, &mut numeric_vars);
            let mut common_vars = collect_formula_referenced_vars(&first.formula);
            for spec in iter {
                let spec_dot = formula_has_dot(&spec.formula);
                any_spec_has_dot |= spec_dot;
                if !spec_dot {
                    common_dot = false;
                }
                collect_formula_cat_and_numeric_vars(
                    &spec.formula,
                    &mut cat_vars,
                    &mut numeric_vars,
                );
                let sv = collect_formula_referenced_vars(&spec.formula);
                common_vars.retain(|v| sv.contains(v));
            }
            all_specs_have_dot = common_dot;
            all_spec_ref = common_vars;
        }
        match split_mode {
            MultiSplitMode::Split(c) | MultiSplitMode::FSplit(c) => {
                cat_vars.insert(c.clone());
            }
            MultiSplitMode::None => {}
        }
        if policy == MissingPolicy::Omit {
            if !any_spec_has_dot {
                for v in cat_vars {
                    if !numeric_vars.contains(&v) {
                        cat_only_bool_cols.insert(v);
                    }
                }
            } else if let MultiSplitMode::Split(c) | MultiSplitMode::FSplit(c) = split_mode {
                if !numeric_vars.contains(c) {
                    cat_only_bool_cols.insert(c.clone());
                }
            }
        }
    } else {
        let parsed = Formula::parse(formula).map_err(so_err)?;
        all_specs_have_dot = formula_has_dot(&parsed);
        all_spec_ref = collect_formula_referenced_vars(&parsed);
    }

    // 2. Scan df structure & detect ±Inf / duplicate names / mismatched lengths / Bool&I64 NAs.
    let mut expected_rows: Option<usize> = None;
    let mut seen_names: BTreeSet<&str> = BTreeSet::new();
    let mut need_owned_table = false;
    let mut need_row_preslice = false;

    for (col_idx, (raw_name, col_sexp)) in df.iter().enumerate() {
        if raw_name.is_empty() {
            return Err(savvy::Error::new(format!(
                "column {} in data table is unnamed",
                col_idx + 1
            )));
        }
        if !seen_names.insert(raw_name) {
            return Err(savvy::Error::new(format!(
                "duplicate column name `{raw_name}` in data table"
            )));
        }
        let is_all_ref = all_specs_have_dot || all_spec_ref.contains(raw_name);
        let col_len = match col_sexp.into_typed() {
            TypedSexp::Real(r) => {
                let s = r.as_slice();
                for (row_idx, &v) in s.iter().enumerate() {
                    if matches!(classify_real(v), RealSentinel::Infinite) {
                        return Err(savvy::Error::new(format!(
                            "non-finite input in column `{raw_name}` at 1-based row {}: found Inf/-Inf",
                            row_idx + 1
                        )));
                    }
                }
                s.len()
            }
            TypedSexp::Integer(int_s) => {
                let raw = int_s.as_slice();
                let is_factor = int_s
                    .get_attrib("levels")?
                    .and_then(|lv| StringSexp::try_from(lv).ok())
                    .is_some();
                if policy == MissingPolicy::Omit
                    && is_all_ref
                    && !is_factor
                    && raw.iter().any(|&v| is_r_na_int(v))
                {
                    need_row_preslice = true;
                    need_owned_table = true;
                }
                raw.len()
            }
            TypedSexp::Logical(lgl_s) => {
                let raw = lgl_s.as_slice_raw();
                if policy == MissingPolicy::Omit && raw.iter().any(|&v| is_r_na_logical(v)) {
                    if is_all_ref {
                        need_row_preslice = true;
                        need_owned_table = true;
                    } else if cat_only_bool_cols.contains(raw_name) {
                        need_owned_table = true;
                    }
                }
                raw.len()
            }
            TypedSexp::String(str_s) => str_s.len(),
            other => {
                let ty = Sexp(other.into()).get_human_readable_type_name();
                return Err(savvy::Error::new(format!(
                    "unsupported column type `{ty}` in column `{raw_name}` (expected numeric, integer, logical, factor, or character)"
                )));
            }
        };
        if let Some(exp) = expected_rows {
            if col_len != exp {
                return Err(savvy::Error::new(format!(
                    "column `{raw_name}` has length {col_len}, expected {exp}"
                )));
            }
        } else {
            expected_rows = Some(col_len);
        }
    }

    let orig_nrows = expected_rows.unwrap_or(0);

    // 3. Validate weights, offset, cluster, and time_ids up front against `orig_nrows`.
    validate_weights_full_vector(&typed_weights, orig_nrows)?;
    if let Some(ref o) = offset_vec {
        if o.len() != orig_nrows {
            return Err(savvy::Error::new(format!(
                "`offset` length ({}) does not match row count ({orig_nrows})",
                o.len()
            )));
        }
    }

    let vcov_lower = vcov_type.to_ascii_lowercase();
    let lags_u = parse_opt_nonneg_usize(lags, "lags")?;
    let is_cluster_vcov = matches!(
        vcov_lower.as_str(),
        "cluster"
            | "clustered"
            | "cl"
            | "one_way_cluster"
            | "one-way-cluster"
            | "onewaycluster"
            | "multi_way_cluster"
            | "multi-way-cluster"
            | "multiway_cluster"
            | "multiwaycluster"
            | "multiway"
            | "twoway_cluster"
            | "two_way_cluster"
            | "two-way-cluster"
    );
    let force_multi_cluster = matches!(
        vcov_lower.as_str(),
        "multi_way_cluster"
            | "multi-way-cluster"
            | "multiway_cluster"
            | "multiwaycluster"
            | "multiway"
            | "twoway_cluster"
            | "two_way_cluster"
            | "two-way-cluster"
    );
    let is_dk_vcov = matches!(
        vcov_lower.as_str(),
        "driscoll_kraay" | "driscoll-kraay" | "driscollkraay" | "dk"
    );
    let is_hac_vcov = matches!(
        vcov_lower.as_str(),
        "hac" | "nw" | "newey_west" | "newey-west"
    );

    let cluster_ways_opt: Option<Vec<Vec<Option<usize>>>> = if is_cluster_vcov {
        let sexp = cluster.ok_or_else(|| {
            savvy::Error::new(
                "vcov = 'Cluster' requires a non-NULL `cluster` vector or list of vectors",
            )
        })?;
        let ways = extract_cluster_ways_with_na(sexp, "cluster")?;
        for (idx, w) in ways.iter().enumerate() {
            if w.len() != orig_nrows {
                return Err(savvy::Error::new(format!(
                    "`cluster[[{}]]` length ({}) does not match row count ({orig_nrows})",
                    idx + 1,
                    w.len()
                )));
            }
        }
        Some(ways)
    } else {
        None
    };

    let dk_tids_opt: Option<Vec<Option<usize>>> = if is_dk_vcov {
        let sexp = time_ids.filter(|s| !s.is_null()).ok_or_else(|| {
            savvy::Error::new("vcov = 'DriscollKraay' requires a non-NULL `time_ids` period vector")
        })?;
        let tids = extract_time_ids_with_na(sexp, "time_ids")?;
        if tids.len() != orig_nrows {
            return Err(savvy::Error::new(format!(
                "`time_ids` length ({}) does not match row count ({orig_nrows})",
                tids.len()
            )));
        }
        Some(tids)
    } else {
        None
    };

    // Check whether auxiliary vectors have NAs requiring listwise omission under `Omit`.
    if policy == MissingPolicy::Omit {
        if let Some(w) = typed_weights.as_slice() {
            if w.iter().any(|v| v.is_nan()) {
                need_row_preslice = true;
                need_owned_table = true;
            }
        }
        if let Some(ref o) = offset_vec {
            if o.iter().any(|v| v.is_nan()) {
                need_row_preslice = true;
                need_owned_table = true;
            }
        }
        if let Some(ref ways) = cluster_ways_opt {
            if ways.iter().any(|w| w.iter().any(Option::is_none)) {
                need_row_preslice = true;
                need_owned_table = true;
            }
        }
        if let Some(ref tids) = dk_tids_opt {
            if tids.iter().any(Option::is_none) {
                need_row_preslice = true;
                need_owned_table = true;
            }
        }
    }

    // 4. Compute pre-slice mask `kept_rows` if needed.
    let kept_rows_opt: Option<Vec<usize>> = if need_row_preslice {
        let mut keep = vec![true; orig_nrows];
        if let Some(w) = typed_weights.as_slice() {
            for (i, &v) in w.iter().enumerate() {
                if v.is_nan() {
                    keep[i] = false;
                }
            }
        }
        if let Some(ref o) = offset_vec {
            for (i, &v) in o.iter().enumerate() {
                if v.is_nan() {
                    keep[i] = false;
                }
            }
        }
        if let Some(ref ways) = cluster_ways_opt {
            for w in ways {
                for (i, v) in w.iter().enumerate() {
                    if v.is_none() {
                        keep[i] = false;
                    }
                }
            }
        }
        if let Some(ref tids) = dk_tids_opt {
            for (i, v) in tids.iter().enumerate() {
                if v.is_none() {
                    keep[i] = false;
                }
            }
        }
        for (raw_name, col_sexp) in df.iter() {
            let is_all_ref = all_specs_have_dot || all_spec_ref.contains(raw_name);
            if !is_all_ref {
                continue;
            }
            match col_sexp.into_typed() {
                TypedSexp::Integer(int_s) => {
                    let is_factor = int_s
                        .get_attrib("levels")?
                        .and_then(|lv| StringSexp::try_from(lv).ok())
                        .is_some();
                    if !is_factor {
                        for (i, &v) in int_s.as_slice().iter().enumerate() {
                            if is_r_na_int(v) {
                                keep[i] = false;
                            }
                        }
                    }
                }
                TypedSexp::Logical(lgl_s) => {
                    for (i, &v) in lgl_s.as_slice_raw().iter().enumerate() {
                        if is_r_na_logical(v) {
                            keep[i] = false;
                        }
                    }
                }
                _ => {}
            }
        }
        let kept: Vec<usize> = keep
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| k.then_some(i))
            .collect();
        if kept.len() < orig_nrows {
            Some(kept)
        } else {
            None
        }
    } else {
        None
    };

    let has_interior = kept_rows_opt
        .as_deref()
        .is_some_and(MissingPolicy::has_interior_omission);
    if has_interior && is_hac_vcov {
        return Err(savvy::Error::new(
            "VcovKind::HAC is undefined when interior observations were omitted by MissingPolicy::Omit",
        ));
    }

    // 5. Build final PanelVcovSpec, weights, offset on kept_rows (or full orig_nrows).
    let vcov_spec = match vcov_lower.as_str() {
        "ols" | "iid" | "classical" | "homoskedastic" | "nonrobust" | "unadjusted" => {
            PanelVcovSpec::Homoskedastic
        }
        "hc0" => PanelVcovSpec::HC0,
        "hc1" | "robust" | "heteroskedastic" => PanelVcovSpec::HC1,
        "hc2" => PanelVcovSpec::HC2,
        "hc3" => PanelVcovSpec::HC3,
        "hc4" => PanelVcovSpec::HC4,
        "hac" | "nw" | "newey_west" | "newey-west" => PanelVcovSpec::Hac {
            kernel: parse_hac_kernel(hac_kernel)?,
            lags: lags_u,
        },
        _ if is_cluster_vcov => {
            let raw_ways = cluster_ways_opt.as_deref().ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'Cluster' requires a non-NULL `cluster` vector or list of vectors",
                )
            })?;
            let mut ways = Vec::with_capacity(raw_ways.len());
            for (idx, w) in raw_ways.iter().enumerate() {
                let w_name = if raw_ways.len() == 1 {
                    "cluster".to_owned()
                } else {
                    format!("cluster[[{}]]", idx + 1)
                };
                if let Some(ref kept) = kept_rows_opt {
                    let sub: Vec<Option<usize>> = kept.iter().map(|&i| w[i]).collect();
                    ways.push(unwrap_non_na_ids(&sub, Some(kept), &w_name)?);
                } else {
                    ways.push(unwrap_non_na_ids(w, None, &w_name)?);
                }
            }
            if !force_multi_cluster && ways.len() == 1 {
                PanelVcovSpec::OneWayCluster {
                    clusters: ways.swap_remove(0),
                    small_sample_correction,
                }
            } else {
                PanelVcovSpec::MultiWayCluster {
                    clusters: ways,
                    small_sample_correction,
                    clip_psd,
                }
            }
        }
        _ if is_dk_vcov => {
            let raw_tids = dk_tids_opt.as_deref().ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'DriscollKraay' requires a non-NULL `time_ids` period vector",
                )
            })?;
            let tids = if let Some(ref kept) = kept_rows_opt {
                let sub: Vec<Option<usize>> = kept.iter().map(|&i| raw_tids[i]).collect();
                unwrap_non_na_ids(&sub, Some(kept), "time_ids")?
            } else {
                unwrap_non_na_ids(raw_tids, None, "time_ids")?
            };
            PanelVcovSpec::DriscollKraay {
                time_ids: tids,
                lags: lags_u,
            }
        }
        other => {
            return Err(savvy::Error::new(format!(
                "invalid panel vcov `{other}` (expected 'OLS', 'HC0', 'HC1', 'HC2', 'HC3', 'HC4', 'HAC', 'Cluster', 'MultiWayCluster', or 'DriscollKraay')"
            )));
        }
    };

    let final_weights = match &kept_rows_opt {
        Some(kept) => typed_weights.select_rows(kept).map_err(so_err)?,
        None => typed_weights,
    };
    let final_offset = match (&offset_vec, &kept_rows_opt) {
        (Some(o), Some(kept)) => Some(kept.iter().map(|&i| o[i]).collect()),
        (other, _) => other.clone(),
    };

    // 6. Fast path: zero-copy BorrowedRTable when no pre-slicing or special Logical encoding is needed.
    if !need_owned_table {
        let borrowed = extract_r_table(df, policy)?;
        return Ok(PreparedFormulaPanel {
            table: PanelFormulaTable::Borrowed(borrowed),
            vcov_spec,
            weights: final_weights,
            offset: final_offset,
            kept_rows: None,
            orig_nrows,
            has_interior: false,
        });
    }

    // 7. Build owned Table on kept_rows (or 0..orig_nrows), preserving Bool/I64 types.
    let row_indices: Vec<usize> = match &kept_rows_opt {
        Some(kept) => kept.clone(),
        None => (0..orig_nrows).collect(),
    };
    let mut cols: Vec<(String, OwnedColumn)> = Vec::with_capacity(df.len());
    for (raw_name, col_sexp) in df.iter() {
        let col = match col_sexp.into_typed() {
            TypedSexp::Real(r) => {
                let s = r.as_slice();
                OwnedColumn::F64(
                    row_indices
                        .iter()
                        .map(|&i| if s[i].is_nan() { f64::NAN } else { s[i] })
                        .collect(),
                )
            }
            TypedSexp::Integer(int_s) => {
                let raw = int_s.as_slice();
                let levels_opt = int_s
                    .get_attrib("levels")?
                    .and_then(|lv| StringSexp::try_from(lv).ok());
                if let Some(levels_sexp) = levels_opt {
                    let mut levels = Vec::with_capacity(levels_sexp.len());
                    for (idx, lv) in levels_sexp.iter().enumerate() {
                        if lv.is_na() {
                            return Err(savvy::Error::new(format!(
                                "factor `{raw_name}` contains NA level label at 1-based level index {}",
                                idx + 1
                            )));
                        }
                        levels.push(lv.to_owned());
                    }
                    let n_levels = levels.len();
                    let mut codes = Vec::with_capacity(row_indices.len());
                    for &i in &row_indices {
                        let v = raw[i];
                        if is_r_na_int(v) {
                            codes.push(-1_i32);
                        } else if v >= 1 && usize::try_from(v - 1).is_ok_and(|u| u < n_levels) {
                            codes.push(v - 1);
                        } else {
                            return Err(savvy::Error::new(format!(
                                "factor `{raw_name}` has out-of-range code {v} at 1-based row {} for {n_levels} level(s)",
                                i + 1
                            )));
                        }
                    }
                    OwnedColumn::Categorical { codes, levels }
                } else if row_indices.iter().all(|&i| !is_r_na_int(raw[i])) {
                    OwnedColumn::I64(row_indices.iter().map(|&i| i64::from(raw[i])).collect())
                } else {
                    OwnedColumn::F64(
                        row_indices
                            .iter()
                            .map(|&i| {
                                if is_r_na_int(raw[i]) {
                                    f64::NAN
                                } else {
                                    f64::from(raw[i])
                                }
                            })
                            .collect(),
                    )
                }
            }
            TypedSexp::Logical(lgl_s) => {
                let raw = lgl_s.as_slice_raw();
                if row_indices.iter().all(|&i| !is_r_na_logical(raw[i])) {
                    OwnedColumn::Bool(row_indices.iter().map(|&i| raw[i] != 0).collect())
                } else if cat_only_bool_cols.contains(raw_name) {
                    let mut has_false = false;
                    let mut has_true = false;
                    for &i in &row_indices {
                        if !is_r_na_logical(raw[i]) {
                            if raw[i] != 0 {
                                has_true = true;
                            } else {
                                has_false = true;
                            }
                        }
                    }
                    let mut levels = Vec::with_capacity(2);
                    let mut false_code = -1_i32;
                    let mut true_code = -1_i32;
                    if has_false {
                        false_code = levels.len() as i32;
                        levels.push("false".to_owned());
                    }
                    if has_true {
                        true_code = levels.len() as i32;
                        levels.push("true".to_owned());
                    }
                    let codes: Vec<i32> = row_indices
                        .iter()
                        .map(|&i| {
                            if is_r_na_logical(raw[i]) {
                                -1_i32
                            } else if raw[i] != 0 {
                                true_code
                            } else {
                                false_code
                            }
                        })
                        .collect();
                    OwnedColumn::Categorical { codes, levels }
                } else {
                    OwnedColumn::F64(
                        row_indices
                            .iter()
                            .map(|&i| {
                                if is_r_na_logical(raw[i]) {
                                    f64::NAN
                                } else if raw[i] != 0 {
                                    1.0
                                } else {
                                    0.0
                                }
                            })
                            .collect(),
                    )
                }
            }
            TypedSexp::String(str_s) => {
                let mut unique: BTreeSet<&str> = BTreeSet::new();
                let all_items: Vec<Option<&str>> = str_s
                    .iter()
                    .map(|s| {
                        if s.is_na() {
                            None
                        } else {
                            unique.insert(s);
                            Some(s)
                        }
                    })
                    .collect();
                let levels: Vec<String> = unique.iter().map(|&s| s.to_owned()).collect();
                let code_map: BTreeMap<&str, i32> = unique
                    .into_iter()
                    .enumerate()
                    .map(|(idx, s)| (s, idx as i32))
                    .collect();
                let codes: Vec<i32> = row_indices
                    .iter()
                    .map(|&i| {
                        all_items[i]
                            .and_then(|s| code_map.get(s).copied())
                            .unwrap_or(-1)
                    })
                    .collect();
                OwnedColumn::Categorical { codes, levels }
            }
            _ => continue,
        };
        cols.push((raw_name.to_owned(), col));
    }
    let owned = Table::from_columns(cols).map_err(so_err)?;
    Ok(PreparedFormulaPanel {
        table: PanelFormulaTable::Owned(owned),
        vcov_spec,
        weights: final_weights,
        offset: final_offset,
        kept_rows: kept_rows_opt,
        orig_nrows,
        has_interior,
    })
}

fn remap_feols_fit_rows(
    fit: &mut FeOlsFit,
    kept_rows: &[usize],
    orig_nrows: usize,
    has_interior: bool,
) {
    let mut full_mask = vec![false; orig_nrows];
    for (&orig_i, &is_act) in kept_rows.iter().zip(fit.active_mask.iter()) {
        full_mask[orig_i] = is_act;
    }
    fit.n_obs_input = orig_nrows;
    fit.active_mask = full_mask;
    fit.has_interior_omission = fit.has_interior_omission || has_interior;
}

fn remap_feglm_fit_rows(
    fit: &mut FeGlmFit,
    kept_rows: &[usize],
    orig_nrows: usize,
    has_interior: bool,
) {
    let mut full_mask = vec![false; orig_nrows];
    for (&orig_i, &is_act) in kept_rows.iter().zip(fit.active_mask.iter()) {
        full_mask[orig_i] = is_act;
    }
    fit.n_obs_input = orig_nrows;
    fit.active_mask = full_mask;
    fit.separated_rows = fit.separated_rows.iter().map(|&r| kept_rows[r]).collect();
    fit.has_interior_omission = fit.has_interior_omission || has_interior;
}

fn feglm_crit_val(df_t: Option<f64>, level: f64) -> savvy::Result<f64> {
    let alpha = level_to_alpha(level)?;
    match df_t {
        Some(df) if df.is_finite() && df > 0.0 => {
            Ok(StudentT::new(df).map_err(so_err)?.isf(0.5 * alpha))
        }
        _ => Ok(norm_isf(0.5 * alpha)),
    }
}

fn feglm_coef_table_r(fit: &FeGlmFit, level: f64) -> savvy::Result<Sexp> {
    let crit = feglm_crit_val(fit.df_t, level)?;
    let lower: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(fit.std_errors.iter())
        .map(|(&b, &se)| b - crit * se)
        .collect();
    let upper: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(fit.std_errors.iter())
        .map(|(&b, &se)| b + crit * se)
        .collect();

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "term", OwnedStringSexp::try_from_slice(&fit.col_names)?)?;
    out.set_name_and_value(
        1,
        "estimate",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(
        2,
        "std_error",
        OwnedRealSexp::try_from_slice(&fit.std_errors)?,
    )?;
    out.set_name_and_value(
        3,
        "statistic",
        OwnedRealSexp::try_from_slice(&fit.statistics)?,
    )?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_slice(&fit.p_values)?)?;
    out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
    out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
    out.set_name_and_value(
        7,
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(fit.vcov_kind.to_string())?,
    )?;
    out.set_name_and_value(
        8,
        "is_fixed_dispersion",
        scalar_bool(fit.is_fixed_dispersion)?,
    )?;
    Ok(out.into())
}

fn feglm_confint_r(
    fit: &FeGlmFit,
    level: f64,
    override_vcov: Option<(&Mat<f64>, Option<f64>)>,
) -> savvy::Result<Sexp> {
    let (se_owned, df_t): (Vec<f64>, Option<f64>) = match override_vcov {
        Some((vmat, df)) => {
            let ses: Vec<f64> = (0..vmat.nrows())
                .map(|j| {
                    if fit.aliased[j] {
                        0.0
                    } else {
                        vmat[(j, j)].max(0.0).sqrt()
                    }
                })
                .collect();
            (ses, df)
        }
        None => (fit.std_errors.clone(), fit.df_t),
    };
    let crit = feglm_crit_val(df_t, level)?;
    let lower: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(se_owned.iter())
        .map(|(&b, &se)| b - crit * se)
        .collect();
    let upper: Vec<f64> = fit
        .coefficients
        .iter()
        .zip(se_owned.iter())
        .map(|(&b, &se)| b + crit * se)
        .collect();
    confint_matrix(&fit.col_names, &lower, &upper, level)
}

fn feglm_residuals_r(fit: &FeGlmFit, rtype: &str) -> savvy::Result<Sexp> {
    let slice = match rtype.to_ascii_lowercase().as_str() {
        "deviance" => &fit.deviance_residuals,
        "pearson" => &fit.pearson_residuals,
        "working" => &fit.working_residuals,
        other => {
            return Err(savvy::Error::new(format!(
                "invalid FE-GLM residual type `{other}` (expected 'deviance', 'pearson', or 'working')"
            )));
        }
    };
    Ok(OwnedRealSexp::try_from_slice(slice)?.into())
}

fn fill_feglm_diagnostics(out: &mut OwnedListSexp, fit: &FeGlmFit) -> savvy::Result<()> {
    let sep_1based: Vec<i32> = fit
        .separated_rows
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();
    let fe_counts: Vec<i32> = fit
        .fe_group_counts
        .iter()
        .map(|&c| usize_to_i32(c))
        .collect();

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
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        3,
        "n_obs_input",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs_input))?,
    )?;
    out.set_name_and_value(
        4,
        "n_obs_retained",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs_retained))?,
    )?;
    out.set_name_and_value(5, "n_eff", OwnedRealSexp::try_from_scalar(fit.n_eff)?)?;
    out.set_name_and_value(
        6,
        "n_separated_dropped",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_separated_dropped))?,
    )?;
    out.set_name_and_value(
        7,
        "separated_rows",
        OwnedIntegerSexp::try_from_slice(&sep_1based)?,
    )?;
    out.set_name_and_value(
        8,
        "n_singletons_dropped",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_singletons_dropped))?,
    )?;
    out.set_name_and_value(
        9,
        "active_mask",
        OwnedLogicalSexp::try_from_slice(&fit.active_mask)?,
    )?;
    out.set_name_and_value(10, "aliased", named_bool_vec(&fit.aliased, &fit.col_names)?)?;
    out.set_name_and_value(
        11,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.rank))?,
    )?;
    out.set_name_and_value(
        12,
        "absorbed_dof",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.absorbed_dof))?,
    )?;
    out.set_name_and_value(
        13,
        "fe_group_counts",
        OwnedIntegerSexp::try_from_slice(&fe_counts)?,
    )?;
    out.set_name_and_value(
        14,
        "connected_components",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.connected_components))?,
    )?;
    out.set_name_and_value(
        15,
        "df_resid",
        OwnedRealSexp::try_from_scalar(fit.df_resid)?,
    )?;
    match fit.df_t {
        Some(df) => out.set_name_and_value(16, "df_t", OwnedRealSexp::try_from_scalar(df)?)?,
        None => out.set_name_and_value(16, "df_t", NullSexp)?,
    }
    out.set_name_and_value(
        17,
        "deviance",
        OwnedRealSexp::try_from_scalar(fit.deviance)?,
    )?;
    out.set_name_and_value(
        18,
        "null_deviance",
        OwnedRealSexp::try_from_scalar(fit.null_deviance)?,
    )?;
    out.set_name_and_value(
        19,
        "fe_null_deviance",
        OwnedRealSexp::try_from_scalar(fit.fe_null_deviance)?,
    )?;
    out.set_name_and_value(
        20,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(21, "ll_null", OwnedRealSexp::try_from_scalar(fit.ll_null)?)?;
    out.set_name_and_value(
        22,
        "ll_fe_null",
        OwnedRealSexp::try_from_scalar(fit.ll_fe_null)?,
    )?;
    out.set_name_and_value(
        23,
        "mcfadden_r2",
        OwnedRealSexp::try_from_scalar(fit.mcfadden_r2)?,
    )?;
    out.set_name_and_value(
        24,
        "within_pseudo_r2",
        OwnedRealSexp::try_from_scalar(fit.within_pseudo_r2)?,
    )?;
    out.set_name_and_value(
        25,
        "squared_cor",
        OwnedRealSexp::try_from_scalar(fit.squared_cor)?,
    )?;
    out.set_name_and_value(
        26,
        "pearson_chi2",
        OwnedRealSexp::try_from_scalar(fit.pearson_chi2)?,
    )?;
    out.set_name_and_value(27, "scale", OwnedRealSexp::try_from_scalar(fit.scale)?)?;
    out.set_name_and_value(
        28,
        "is_fixed_dispersion",
        scalar_bool(fit.is_fixed_dispersion)?,
    )?;
    out.set_name_and_value(29, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(30, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(31, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        32,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(
        33,
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(fit.vcov_kind.to_string())?,
    )?;
    out.set_name_and_value(
        34,
        "weight_kind",
        OwnedStringSexp::try_from_scalar(weight_kind_label(fit.weight_kind))?,
    )?;
    Ok(())
}

fn feglm_diagnostics_r(fit: &FeGlmFit) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(35, true)?;
    fill_feglm_diagnostics(&mut out, fit)?;
    Ok(out.into())
}

fn fenegbin_diagnostics_r(fit: &FeNegBinFit) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(40, true)?;
    fill_feglm_diagnostics(&mut out, &fit.glm)?;
    out.set_name_and_value(35, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(36, "theta", OwnedRealSexp::try_from_scalar(fit.theta)?)?;
    match fit.theta_std_error {
        Some(se) => {
            out.set_name_and_value(37, "theta_std_error", OwnedRealSexp::try_from_scalar(se)?)?
        }
        None => out.set_name_and_value(37, "theta_std_error", NullSexp)?,
    }
    out.set_name_and_value(38, "poisson_boundary", scalar_bool(fit.poisson_boundary)?)?;
    out.set_name_and_value(
        39,
        "outer_iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.outer_iterations))?,
    )?;
    Ok(out.into())
}

fn ri_test_result_to_r(res: RiTestResult) -> savvy::Result<Sexp> {
    let stat_label = match res.stat_kind {
        RiStatKind::Coef => "coef",
        RiStatKind::TStat => "t_stat",
    };
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "observed_stat",
        OwnedRealSexp::try_from_scalar(res.observed_stat)?,
    )?;
    out.set_name_and_value(
        1,
        "observed_coef",
        OwnedRealSexp::try_from_scalar(res.observed_coef)?,
    )?;
    out.set_name_and_value(2, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(3, "mc_se", OwnedRealSexp::try_from_scalar(res.mc_se)?)?;
    out.set_name_and_value(
        4,
        "p_value_ci",
        OwnedRealSexp::try_from_slice([res.p_value_ci.0, res.p_value_ci.1])?,
    )?;
    out.set_name_and_value(
        5,
        "n_reps_requested",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_reps_requested))?,
    )?;
    out.set_name_and_value(
        6,
        "n_reps_valid",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_reps_valid))?,
    )?;
    out.set_name_and_value(
        7,
        "n_degenerate_skipped",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_degenerate_skipped))?,
    )?;
    out.set_name_and_value(
        8,
        "stat_kind",
        OwnedStringSexp::try_from_scalar(stat_label)?,
    )?;
    out.set_name_and_value(
        9,
        "null_value",
        OwnedRealSexp::try_from_scalar(res.null_value)?,
    )?;
    match res.draws {
        Some(v) => out.set_name_and_value(10, "draws", OwnedRealSexp::try_from_slice(&v)?)?,
        None => out.set_name_and_value(10, "draws", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
pub(crate) struct FeGlmHandle {
    fit: FeGlmFit,
}

impl FeGlmHandle {
    pub(crate) fn fit_ref(&self) -> &FeGlmFit {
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
    ) -> savvy::Result<FeGlmFit> {
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.active_mask,
            self.fit.n_obs,
            self.fit.n_obs_input,
            self.fit.has_interior_omission,
        )?;
        self.fit.with_vcov(&spec).map_err(so_err)
    }
}

#[savvy]
impl FeGlmHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        family: &str,
        nb_alpha: f64,
        tweedie_power: f64,
        scale_method: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        link: Option<&str>,
        link_power: Option<f64>,
        offset: Option<RealSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_feglm").map_err(so_err)?;
        let fam = parse_glm_family_ext(
            family,
            validate_scalar_f64(nb_alpha, "nb_alpha")?,
            validate_scalar_f64(tweedie_power, "tweedie_power")?,
        )?;
        let lk = resolve_glm_link(link, parse_opt_scalar_f64(link_power, "link_power")?)?;
        let sm = parse_scale_method(scale_method)?;
        let sep = parse_separation_check(separation_check)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let tol_v = validate_scalar_f64(tol, "tol")?;
        let max_it = validate_positive_usize(max_iter, "max_iter")?;
        let h_tol = validate_scalar_f64(hdfe_tol, "hdfe_tol")?;
        let h_max = validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?;
        let alpha = level_to_alpha(level)?;

        let prep = prepare_formula_panel(
            &data,
            formula,
            false,
            &MultiSplitMode::None,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            offset_vec,
        )?;
        let cfg = FeGlmConfig {
            family: fam,
            link: lk,
            offset: prep.offset,
            scale_method: sm,
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            separation_check: sep,
            nested_fe_dof_adjust,
            tol: tol_v,
            max_iter: max_it,
            hdfe_tol: h_tol,
            hdfe_max_iter: h_max,
            alpha,
            col_names: None,
        };
        let mut fit = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                FeGlmModel::fit_formula(formula, &view, &cfg).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                FeGlmModel::fit_formula(formula, &t.as_view(), &cfg).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            remap_feglm_fit_rows(&mut fit, kept, prep.orig_nrows, prep.has_interior);
        }
        Ok(Self { fit })
    }

    fn fit_matrix(
        y: RealSexp,
        x: RealSexp,
        fe_groups: ListSexp,
        family: &str,
        nb_alpha: f64,
        tweedie_power: f64,
        scale_method: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        link: Option<&str>,
        link_power: Option<f64>,
        offset: Option<RealSexp>,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_feglm_fit")
            .map_err(so_err)?;
        let mut y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let n_rows = x_ref.nrows();
        if y_vec.len() != n_rows {
            return Err(savvy::Error::new(format!(
                "`y` length ({}) does not match row count of `x` ({n_rows})",
                y_vec.len()
            )));
        }
        let mut missing_rows = vec![false; n_rows];
        let fe_vecs =
            extract_fe_list_for_policy(Some(fe_groups), n_rows, policy, &mut missing_rows)?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let fam = parse_glm_family_ext(
            family,
            validate_scalar_f64(nb_alpha, "nb_alpha")?,
            validate_scalar_f64(tweedie_power, "tweedie_power")?,
        )?;
        let lk = resolve_glm_link(link, parse_opt_scalar_f64(link_power, "link_power")?)?;
        let vcov_spec = build_panel_vcov_for_policy(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            n_rows,
            policy,
            &mut missing_rows,
        )?;
        for (i, &is_missing) in missing_rows.iter().enumerate() {
            if is_missing {
                y_vec[i] = f64::NAN;
            }
        }
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let cfg = FeGlmConfig {
            family: fam,
            link: lk,
            offset: offset_vec,
            scale_method: parse_scale_method(scale_method)?,
            vcov: vcov_spec,
            weights: typed_weights,
            missing: policy,
            drop_singletons,
            separation_check: parse_separation_check(separation_check)?,
            nested_fe_dof_adjust,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
        };
        let fit = FeGlmModel::fit(&y_vec, x_ref, &fe_refs, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn fit_poisson_formula(
        formula: &str,
        data: ListSexp,
        scale_method: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        offset: Option<RealSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_fepois")
            .map_err(so_err)?;
        let sm = parse_scale_method(scale_method)?;
        let sep = parse_separation_check(separation_check)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let tol_v = validate_scalar_f64(tol, "tol")?;
        let max_it = validate_positive_usize(max_iter, "max_iter")?;
        let h_tol = validate_scalar_f64(hdfe_tol, "hdfe_tol")?;
        let h_max = validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?;
        let alpha = level_to_alpha(level)?;

        let prep = prepare_formula_panel(
            &data,
            formula,
            false,
            &MultiSplitMode::None,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            offset_vec,
        )?;
        let cfg = FeGlmConfig {
            offset: prep.offset,
            scale_method: sm,
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            separation_check: sep,
            nested_fe_dof_adjust,
            tol: tol_v,
            max_iter: max_it,
            hdfe_tol: h_tol,
            hdfe_max_iter: h_max,
            alpha,
            ..FeGlmConfig::default()
        };
        let mut fit = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                FePoissonModel::fit_formula(formula, &view, &cfg).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                FePoissonModel::fit_formula(formula, &t.as_view(), &cfg).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            remap_feglm_fit_rows(&mut fit, kept, prep.orig_nrows, prep.has_interior);
        }
        Ok(Self { fit })
    }

    fn fit_poisson_matrix(
        y: RealSexp,
        x: RealSexp,
        fe_groups: ListSexp,
        scale_method: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        offset: Option<RealSexp>,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_fepois_fit")
            .map_err(so_err)?;
        let mut y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let n_rows = x_ref.nrows();
        if y_vec.len() != n_rows {
            return Err(savvy::Error::new(format!(
                "`y` length ({}) does not match row count of `x` ({n_rows})",
                y_vec.len()
            )));
        }
        let mut missing_rows = vec![false; n_rows];
        let fe_vecs =
            extract_fe_list_for_policy(Some(fe_groups), n_rows, policy, &mut missing_rows)?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let vcov_spec = build_panel_vcov_for_policy(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            n_rows,
            policy,
            &mut missing_rows,
        )?;
        for (i, &is_missing) in missing_rows.iter().enumerate() {
            if is_missing {
                y_vec[i] = f64::NAN;
            }
        }
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let cfg = FeGlmConfig {
            offset: offset_vec,
            scale_method: parse_scale_method(scale_method)?,
            vcov: vcov_spec,
            weights: typed_weights,
            missing: policy,
            drop_singletons,
            separation_check: parse_separation_check(separation_check)?,
            nested_fe_dof_adjust,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..FeGlmConfig::default()
        };
        let fit = FePoissonModel::fit(&y_vec, x_ref, &fe_refs, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.coefficients, &self.fit.col_names)
    }

    fn col_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(&self.fit.col_names)?.into())
    }

    fn aliased(&self) -> savvy::Result<Sexp> {
        named_bool_vec(&self.fit.aliased, &self.fit.col_names)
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
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.active_mask,
            self.fit.n_obs,
            self.fit.n_obs_input,
            self.fit.has_interior_omission,
        )?;
        let (mat, _) = self.fit.recompute_vcov(&spec).map_err(so_err)?;
        mat_to_r_matrix(
            mat.as_ref(),
            Some(&self.fit.col_names),
            Some(&self.fit.col_names),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        feglm_coef_table_r(&self.fit, level)
    }

    fn coef_table_with_vcov(
        &self,
        level: f64,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let updated = self.fit_with_vcov(
            vcov,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            cluster,
            time_ids,
            lags,
        )?;
        feglm_coef_table_r(&updated, level)
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        feglm_confint_r(&self.fit, level, None)
    }

    fn confint_with_vcov(
        &self,
        level: f64,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.active_mask,
            self.fit.n_obs,
            self.fit.n_obs_input,
            self.fit.has_interior_omission,
        )?;
        let (mat, df_t) = self.fit.recompute_vcov(&spec).map_err(so_err)?;
        feglm_confint_r(&self.fit, level, Some((&mat, df_t)))
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.mu)?.into())
    }

    fn linear_predictors(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.eta)?.into())
    }

    fn fe_fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.fe_fitted)?.into())
    }

    fn residuals(&self, rtype: &str) -> savvy::Result<Sexp> {
        feglm_residuals_r(&self.fit, rtype)
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        feglm_diagnostics_r(&self.fit)
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }

    fn wald_test(&self, r_mat: RealSexp, q_vec: RealSexp) -> savvy::Result<Sexp> {
        let r_ref = real_matrix_as_mat_ref(&r_mat, "r_mat")?;
        let q_s = validate_finite_real_slice("q_vec", q_vec.as_slice())?;
        let ht = self.fit.wald_test(r_ref, q_s).map_err(so_err)?;
        hypothesis_test_to_r(ht)
    }
}

#[savvy]
pub(crate) struct FeNegBinHandle {
    fit: FeNegBinFit,
}

impl FeNegBinHandle {
    pub(crate) fn fit_ref(&self) -> &FeNegBinFit {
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
    ) -> savvy::Result<FeNegBinFit> {
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.glm.active_mask,
            self.fit.glm.n_obs,
            self.fit.glm.n_obs_input,
            self.fit.glm.has_interior_omission,
        )?;
        self.fit.with_vcov(&spec).map_err(so_err)
    }
}

#[savvy]
impl FeNegBinHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        offset: Option<RealSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_fenegbin")
            .map_err(so_err)?;
        let sep = parse_separation_check(separation_check)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let tol_v = validate_scalar_f64(tol, "tol")?;
        let max_it = validate_positive_usize(max_iter, "max_iter")?;
        let h_tol = validate_scalar_f64(hdfe_tol, "hdfe_tol")?;
        let h_max = validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?;
        let alpha = level_to_alpha(level)?;

        let prep = prepare_formula_panel(
            &data,
            formula,
            false,
            &MultiSplitMode::None,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            offset_vec,
        )?;
        let cfg = FeGlmConfig {
            offset: prep.offset,
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            separation_check: sep,
            nested_fe_dof_adjust,
            tol: tol_v,
            max_iter: max_it,
            hdfe_tol: h_tol,
            hdfe_max_iter: h_max,
            alpha,
            ..FeGlmConfig::default()
        };
        let mut fit = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                FeNegBinModel::fit_formula(formula, &view, &cfg).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                FeNegBinModel::fit_formula(formula, &t.as_view(), &cfg).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            remap_feglm_fit_rows(&mut fit.glm, kept, prep.orig_nrows, prep.has_interior);
        }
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
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        offset: Option<RealSexp>,
        col_names: Option<StringSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_fenegbin_fit")
            .map_err(so_err)?;
        let mut y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let n_rows = x_ref.nrows();
        if y_vec.len() != n_rows {
            return Err(savvy::Error::new(format!(
                "`y` length ({}) does not match row count of `x` ({n_rows})",
                y_vec.len()
            )));
        }
        let mut missing_rows = vec![false; n_rows];
        let fe_vecs =
            extract_fe_list_for_policy(Some(fe_groups), n_rows, policy, &mut missing_rows)?;
        let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let vcov_spec = build_panel_vcov_for_policy(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            n_rows,
            policy,
            &mut missing_rows,
        )?;
        for (i, &is_missing) in missing_rows.iter().enumerate() {
            if is_missing {
                y_vec[i] = f64::NAN;
            }
        }
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let cfg = FeGlmConfig {
            offset: offset_vec,
            vcov: vcov_spec,
            weights: typed_weights,
            missing: policy,
            drop_singletons,
            separation_check: parse_separation_check(separation_check)?,
            nested_fe_dof_adjust,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: names,
            ..FeGlmConfig::default()
        };
        let fit = FeNegBinModel::fit(&y_vec, x_ref, &fe_refs, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.glm.coefficients, &self.fit.glm.col_names)
    }

    fn col_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(&self.fit.glm.col_names)?.into())
    }

    fn aliased(&self) -> savvy::Result<Sexp> {
        named_bool_vec(&self.fit.glm.aliased, &self.fit.glm.col_names)
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(
            self.fit.glm.vcov.as_ref(),
            Some(&self.fit.glm.col_names),
            Some(&self.fit.glm.col_names),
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
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.glm.active_mask,
            self.fit.glm.n_obs,
            self.fit.glm.n_obs_input,
            self.fit.glm.has_interior_omission,
        )?;
        let (mat, _) = self.fit.recompute_vcov(&spec).map_err(so_err)?;
        mat_to_r_matrix(
            mat.as_ref(),
            Some(&self.fit.glm.col_names),
            Some(&self.fit.glm.col_names),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        feglm_coef_table_r(&self.fit.glm, level)
    }

    fn coef_table_with_vcov(
        &self,
        level: f64,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let updated = self.fit_with_vcov(
            vcov,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            cluster,
            time_ids,
            lags,
        )?;
        feglm_coef_table_r(&updated.glm, level)
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        feglm_confint_r(&self.fit.glm, level, None)
    }

    fn confint_with_vcov(
        &self,
        level: f64,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let spec = build_panel_vcov_for_active_fit(
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            &self.fit.glm.active_mask,
            self.fit.glm.n_obs,
            self.fit.glm.n_obs_input,
            self.fit.glm.has_interior_omission,
        )?;
        let (mat, df_t) = self.fit.recompute_vcov(&spec).map_err(so_err)?;
        feglm_confint_r(&self.fit.glm, level, Some((&mat, df_t)))
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.glm.mu)?.into())
    }

    fn linear_predictors(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.glm.eta)?.into())
    }

    fn fe_fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.glm.fe_fitted)?.into())
    }

    fn residuals(&self, rtype: &str) -> savvy::Result<Sexp> {
        feglm_residuals_r(&self.fit.glm, rtype)
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        fenegbin_diagnostics_r(&self.fit)
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }

    fn wald_test(&self, r_mat: RealSexp, q_vec: RealSexp) -> savvy::Result<Sexp> {
        let r_ref = real_matrix_as_mat_ref(&r_mat, "r_mat")?;
        let q_s = validate_finite_real_slice("q_vec", q_vec.as_slice())?;
        let ht = self.fit.wald_test(r_ref, q_s).map_err(so_err)?;
        hypothesis_test_to_r(ht)
    }
}

enum FixestMultiKind {
    Ols(FixestMulti<FeOlsFit>),
    Glm(FixestMulti<FeGlmFit>),
    NegBin(FixestMulti<FeNegBinFit>),
}

#[savvy]
struct FixestMultiHandle {
    inner: FixestMultiKind,
}

impl FixestMultiHandle {
    fn len_inner(&self) -> usize {
        match &self.inner {
            FixestMultiKind::Ols(m) => m.len(),
            FixestMultiKind::Glm(m) => m.len(),
            FixestMultiKind::NegBin(m) => m.len(),
        }
    }
}

#[savvy]
impl FixestMultiHandle {
    fn fit_feols(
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
        split: Option<&str>,
        fsplit: Option<&str>,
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
        let split_mode = parse_multi_split_mode(split, fsplit)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let prep = prepare_formula_panel(
            &data,
            formula,
            true,
            &split_mode,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            None,
        )?;
        let cfg = FeOlsConfig {
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            nested_fe_dof_adjust,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: None,
        };
        let mut multi = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                feols_multi(formula, &view, &cfg, &split_mode).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                feols_multi(formula, &t.as_view(), &cfg, &split_mode).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            for (fit, sp_lbl) in multi.fits.iter_mut().zip(multi.split_labels.iter()) {
                if sp_lbl.is_none() || sp_lbl.as_deref() == Some("Full sample") {
                    remap_feols_fit_rows(fit, kept, prep.orig_nrows, prep.has_interior);
                } else {
                    fit.has_interior_omission = fit.has_interior_omission || prep.has_interior;
                }
            }
        }
        Ok(Self {
            inner: FixestMultiKind::Ols(multi),
        })
    }

    fn fit_feglm(
        formula: &str,
        data: ListSexp,
        family: &str,
        nb_alpha: f64,
        tweedie_power: f64,
        scale_method: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        split: Option<&str>,
        fsplit: Option<&str>,
        link: Option<&str>,
        link_power: Option<f64>,
        offset: Option<RealSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_feglm_multi")
            .map_err(so_err)?;
        let split_mode = parse_multi_split_mode(split, fsplit)?;
        let fam = parse_glm_family_ext(
            family,
            validate_scalar_f64(nb_alpha, "nb_alpha")?,
            validate_scalar_f64(tweedie_power, "tweedie_power")?,
        )?;
        let lk = resolve_glm_link(link, parse_opt_scalar_f64(link_power, "link_power")?)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let prep = prepare_formula_panel(
            &data,
            formula,
            true,
            &split_mode,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            offset_vec,
        )?;
        let cfg = FeGlmConfig {
            family: fam,
            link: lk,
            offset: prep.offset,
            scale_method: parse_scale_method(scale_method)?,
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            separation_check: parse_separation_check(separation_check)?,
            nested_fe_dof_adjust,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            col_names: None,
        };
        let mut multi = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                feglm_multi(formula, &view, &cfg, &split_mode).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                feglm_multi(formula, &t.as_view(), &cfg, &split_mode).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            for (fit, sp_lbl) in multi.fits.iter_mut().zip(multi.split_labels.iter()) {
                if sp_lbl.is_none() || sp_lbl.as_deref() == Some("Full sample") {
                    remap_feglm_fit_rows(fit, kept, prep.orig_nrows, prep.has_interior);
                } else {
                    fit.has_interior_omission = fit.has_interior_omission || prep.has_interior;
                }
            }
        }
        Ok(Self {
            inner: FixestMultiKind::Glm(multi),
        })
    }

    fn fit_fepois(
        formula: &str,
        data: ListSexp,
        scale_method: &str,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        split: Option<&str>,
        fsplit: Option<&str>,
        offset: Option<RealSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_fepois_multi")
            .map_err(so_err)?;
        let split_mode = parse_multi_split_mode(split, fsplit)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let prep = prepare_formula_panel(
            &data,
            formula,
            true,
            &split_mode,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            offset_vec,
        )?;
        let cfg = FeGlmConfig {
            offset: prep.offset,
            scale_method: parse_scale_method(scale_method)?,
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            separation_check: parse_separation_check(separation_check)?,
            nested_fe_dof_adjust,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            ..FeGlmConfig::default()
        };
        let mut multi = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                fepois_multi(formula, &view, &cfg, &split_mode).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                fepois_multi(formula, &t.as_view(), &cfg, &split_mode).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            for (fit, sp_lbl) in multi.fits.iter_mut().zip(multi.split_labels.iter()) {
                if sp_lbl.is_none() || sp_lbl.as_deref() == Some("Full sample") {
                    remap_feglm_fit_rows(fit, kept, prep.orig_nrows, prep.has_interior);
                } else {
                    fit.has_interior_omission = fit.has_interior_omission || prep.has_interior;
                }
            }
        }
        Ok(Self {
            inner: FixestMultiKind::Glm(multi),
        })
    }

    fn fit_fenegbin(
        formula: &str,
        data: ListSexp,
        vcov: &str,
        hac_kernel: &str,
        small_sample_correction: bool,
        clip_psd: bool,
        drop_singletons: bool,
        separation_check: &str,
        nested_fe_dof_adjust: bool,
        tol: f64,
        max_iter: i32,
        hdfe_tol: f64,
        hdfe_max_iter: i32,
        level: f64,
        missing: &str,
        split: Option<&str>,
        fsplit: Option<&str>,
        offset: Option<RealSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_fenegbin_multi")
            .map_err(so_err)?;
        let split_mode = parse_multi_split_mode(split, fsplit)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let offset_vec = extract_opt_offset(offset, policy)?;
        let prep = prepare_formula_panel(
            &data,
            formula,
            true,
            &split_mode,
            policy,
            vcov,
            cluster,
            time_ids,
            lags,
            hac_kernel,
            small_sample_correction,
            clip_psd,
            typed_weights,
            offset_vec,
        )?;
        let cfg = FeGlmConfig {
            offset: prep.offset,
            vcov: prep.vcov_spec,
            weights: prep.weights,
            missing: policy,
            drop_singletons,
            separation_check: parse_separation_check(separation_check)?,
            nested_fe_dof_adjust,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
            hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
            alpha: level_to_alpha(level)?,
            ..FeGlmConfig::default()
        };
        let mut multi = match &prep.table {
            PanelFormulaTable::Borrowed(b) => {
                let view = b.as_view()?;
                fenegbin_multi(formula, &view, &cfg, &split_mode).map_err(so_err)?
            }
            PanelFormulaTable::Owned(t) => {
                fenegbin_multi(formula, &t.as_view(), &cfg, &split_mode).map_err(so_err)?
            }
        };
        if let Some(ref kept) = prep.kept_rows {
            for (fit, sp_lbl) in multi.fits.iter_mut().zip(multi.split_labels.iter()) {
                if sp_lbl.is_none() || sp_lbl.as_deref() == Some("Full sample") {
                    remap_feglm_fit_rows(&mut fit.glm, kept, prep.orig_nrows, prep.has_interior);
                } else {
                    fit.glm.has_interior_omission =
                        fit.glm.has_interior_omission || prep.has_interior;
                }
            }
        }
        Ok(Self {
            inner: FixestMultiKind::NegBin(multi),
        })
    }

    fn kind(&self) -> savvy::Result<Sexp> {
        let tag = match &self.inner {
            FixestMultiKind::Ols(_) => "feols",
            FixestMultiKind::Glm(_) => "feglm",
            FixestMultiKind::NegBin(_) => "fenegbin",
        };
        Ok(OwnedStringSexp::try_from_scalar(tag)?.into())
    }

    fn len(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.len_inner()))?.into())
    }

    fn metadata(&self) -> savvy::Result<Sexp> {
        struct FixestMultiMeta<'a> {
            raw: &'a str,
            names: &'a [String],
            formulas: &'a [String],
            lhs: &'a [String],
            rhs: &'a [String],
            fe: &'a [String],
            splits: &'a [Option<String>],
        }
        let meta = match &self.inner {
            FixestMultiKind::Ols(m) => FixestMultiMeta {
                raw: &m.raw_formula,
                names: &m.model_names,
                formulas: &m.formulas,
                lhs: &m.lhs_labels,
                rhs: &m.rhs_step_labels,
                fe: &m.fe_step_labels,
                splits: &m.split_labels,
            },
            FixestMultiKind::Glm(m) => FixestMultiMeta {
                raw: &m.raw_formula,
                names: &m.model_names,
                formulas: &m.formulas,
                lhs: &m.lhs_labels,
                rhs: &m.rhs_step_labels,
                fe: &m.fe_step_labels,
                splits: &m.split_labels,
            },
            FixestMultiKind::NegBin(m) => FixestMultiMeta {
                raw: &m.raw_formula,
                names: &m.model_names,
                formulas: &m.formulas,
                lhs: &m.lhs_labels,
                rhs: &m.rhs_step_labels,
                fe: &m.fe_step_labels,
                splits: &m.split_labels,
            },
        };

        let mut split_sexp = OwnedStringSexp::new(meta.splits.len())?;
        for (i, sp) in meta.splits.iter().enumerate() {
            match sp {
                Some(s) => split_sexp.set_elt(i, s)?,
                None => split_sexp.set_na(i)?,
            }
        }

        let mut out = OwnedListSexp::new(7, true)?;
        out.set_name_and_value(
            0,
            "raw_formula",
            OwnedStringSexp::try_from_scalar(meta.raw)?,
        )?;
        out.set_name_and_value(
            1,
            "model_names",
            OwnedStringSexp::try_from_slice(meta.names)?,
        )?;
        out.set_name_and_value(
            2,
            "formulas",
            OwnedStringSexp::try_from_slice(meta.formulas)?,
        )?;
        out.set_name_and_value(3, "lhs_labels", OwnedStringSexp::try_from_slice(meta.lhs)?)?;
        out.set_name_and_value(
            4,
            "rhs_step_labels",
            OwnedStringSexp::try_from_slice(meta.rhs)?,
        )?;
        out.set_name_and_value(
            5,
            "fe_step_labels",
            OwnedStringSexp::try_from_slice(meta.fe)?,
        )?;
        out.set_name_and_value(6, "split_labels", split_sexp)?;
        Ok(out.into())
    }

    fn get_feols(&self, idx: i32) -> savvy::Result<FeolsHandle> {
        let FixestMultiKind::Ols(m) = &self.inner else {
            return Err(savvy::Error::new(
                "FixestMultiHandle does not hold FE-OLS models",
            ));
        };
        let i0 = validate_1based_index_scalar(idx, "idx", m.fits.len())?;
        Ok(FeolsHandle {
            fit: m.fits[i0].clone(),
        })
    }

    fn get_feglm(&self, idx: i32) -> savvy::Result<FeGlmHandle> {
        let FixestMultiKind::Glm(m) = &self.inner else {
            return Err(savvy::Error::new(
                "FixestMultiHandle does not hold FE-GLM/PPML models",
            ));
        };
        let i0 = validate_1based_index_scalar(idx, "idx", m.fits.len())?;
        Ok(FeGlmHandle {
            fit: m.fits[i0].clone(),
        })
    }

    fn get_fenegbin(&self, idx: i32) -> savvy::Result<FeNegBinHandle> {
        let FixestMultiKind::NegBin(m) = &self.inner else {
            return Err(savvy::Error::new(
                "FixestMultiHandle does not hold FE-NegBin models",
            ));
        };
        let i0 = validate_1based_index_scalar(idx, "idx", m.fits.len())?;
        Ok(FeNegBinHandle {
            fit: m.fits[i0].clone(),
        })
    }

    fn etable(&self, fmt: &str) -> savvy::Result<Sexp> {
        let table_fmt = parse_table_format(fmt)?;
        let rendered = match &self.inner {
            FixestMultiKind::Ols(m) => m.etable(table_fmt),
            FixestMultiKind::Glm(m) => m.etable(table_fmt),
            FixestMultiKind::NegBin(m) => m.etable(table_fmt),
        }
        .map_err(so_err)?;
        Ok(OwnedStringSexp::try_from_scalar(rendered)?.into())
    }
}

#[savvy]
fn rs_panel_ritest_feols(
    y: RealSexp,
    x: RealSexp,
    target_col: i32,
    null_value: f64,
    n_reps: i32,
    seed: i32,
    scheme: &str,
    stat_kind: &str,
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
    store_draws: bool,
    fe_groups: Option<ListSexp>,
    strata: Option<Sexp>,
    perm_clusters: Option<Sexp>,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    policy
        .validate_for_estimation("so_ritest_feols")
        .map_err(so_err)?;
    let mut y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
    let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
    let x_ref = x_mat.as_mat_ref();
    let n_rows = x_ref.nrows();
    if y_vec.len() != n_rows {
        return Err(savvy::Error::new(format!(
            "`y` length ({}) does not match row count of `x` ({n_rows})",
            y_vec.len()
        )));
    }
    let target_0 = validate_1based_index_scalar(target_col, "target_col", x_ref.ncols())?;
    let mut missing_rows = vec![false; n_rows];
    let fe_vecs = extract_fe_list_for_policy(fe_groups, n_rows, policy, &mut missing_rows)?;
    let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
    let vcov_spec = build_panel_vcov_for_policy(
        vcov,
        cluster,
        time_ids,
        lags,
        hac_kernel,
        small_sample_correction,
        clip_psd,
        n_rows,
        policy,
        &mut missing_rows,
    )?;
    let ri_scheme = parse_ri_scheme_for_policy(
        scheme,
        strata,
        perm_clusters,
        n_rows,
        policy,
        &mut missing_rows,
    )?;
    for (i, &is_missing) in missing_rows.iter().enumerate() {
        if is_missing {
            y_vec[i] = f64::NAN;
        }
    }
    let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
    let cfg = RiTestConfig {
        target_col: target_0,
        null_value: validate_scalar_f64(null_value, "null_value")?,
        n_reps: validate_positive_usize(n_reps, "n_reps")?,
        seed: validate_seed(seed)?,
        scheme: ri_scheme,
        stat_kind: parse_ri_stat_kind(stat_kind)?,
        vcov: vcov_spec,
        weights: typed_weights,
        missing: policy,
        drop_singletons,
        nested_fe_dof_adjust,
        hdfe_tol: validate_scalar_f64(hdfe_tol, "hdfe_tol")?,
        hdfe_max_iter: validate_positive_usize(hdfe_max_iter, "hdfe_max_iter")?,
        alpha: level_to_alpha(level)?,
        store_draws,
    };
    let res = ritest_feols(&y_vec, x_ref, &fe_refs, &cfg).map_err(so_err)?;
    ri_test_result_to_r(res)
}

#[savvy]
fn rs_panel_ritest_ols(
    y: RealSexp,
    x: RealSexp,
    target_col: i32,
    null_value: f64,
    n_reps: i32,
    seed: i32,
    scheme: &str,
    stat_kind: &str,
    vcov: &str,
    hac_kernel: &str,
    small_sample_correction: bool,
    clip_psd: bool,
    level: f64,
    missing: &str,
    store_draws: bool,
    strata: Option<Sexp>,
    perm_clusters: Option<Sexp>,
    cluster: Option<Sexp>,
    time_ids: Option<Sexp>,
    lags: Option<i32>,
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    policy
        .validate_for_estimation("so_ritest_ols")
        .map_err(so_err)?;
    let mut y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
    let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
    let x_ref = x_mat.as_mat_ref();
    let n_rows = x_ref.nrows();
    if y_vec.len() != n_rows {
        return Err(savvy::Error::new(format!(
            "`y` length ({}) does not match row count of `x` ({n_rows})",
            y_vec.len()
        )));
    }
    let target_0 = validate_1based_index_scalar(target_col, "target_col", x_ref.ncols())?;
    let mut missing_rows = vec![false; n_rows];
    let vcov_spec = build_panel_vcov_for_policy(
        vcov,
        cluster,
        time_ids,
        lags,
        hac_kernel,
        small_sample_correction,
        clip_psd,
        n_rows,
        policy,
        &mut missing_rows,
    )?;
    let ri_scheme = parse_ri_scheme_for_policy(
        scheme,
        strata,
        perm_clusters,
        n_rows,
        policy,
        &mut missing_rows,
    )?;
    for (i, &is_missing) in missing_rows.iter().enumerate() {
        if is_missing {
            y_vec[i] = f64::NAN;
        }
    }
    let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
    let cfg = RiTestConfig {
        target_col: target_0,
        null_value: validate_scalar_f64(null_value, "null_value")?,
        n_reps: validate_positive_usize(n_reps, "n_reps")?,
        seed: validate_seed(seed)?,
        scheme: ri_scheme,
        stat_kind: parse_ri_stat_kind(stat_kind)?,
        vcov: vcov_spec,
        weights: typed_weights,
        missing: policy,
        alpha: level_to_alpha(level)?,
        store_draws,
        ..RiTestConfig::default()
    };
    let res = ritest_ols(&y_vec, x_ref, &cfg).map_err(so_err)?;
    ri_test_result_to_r(res)
}

// ============================================================================
// Track 4: Nonlinear GMM (`NonlinearGmmModel`) & Owen (2001) Empirical Likelihood
// ============================================================================

fn gmm_weighting_label(w: GmmWeighting) -> &'static str {
    match w {
        GmmWeighting::OneStep => "one_step",
        GmmWeighting::TwoStep => "two_step",
        GmmWeighting::Iterated { .. } => "iterated",
        GmmWeighting::Cue => "cue",
    }
}

fn parse_gmm_weighting(
    name: &str,
    iterated_max_iter: usize,
    iterated_tol: f64,
) -> savvy::Result<GmmWeighting> {
    match name.to_ascii_lowercase().as_str() {
        "one_step" | "one-step" | "1step" | "onestep" => Ok(GmmWeighting::OneStep),
        "two_step" | "two-step" | "2step" | "twostep" => Ok(GmmWeighting::TwoStep),
        "iterated" | "iterative" | "iter" => Ok(GmmWeighting::Iterated {
            max_iter: iterated_max_iter,
            tol: iterated_tol,
        }),
        "cue" | "continuous" | "continuously_updated" => Ok(GmmWeighting::Cue),
        other => Err(savvy::Error::new(format!(
            "invalid GMM weighting `{other}` (expected 'one_step', 'two_step', 'iterated', or 'cue')"
        ))),
    }
}

fn parse_gmm_moment_cov(
    name: &str,
    clusters: Option<Sexp>,
    newey_west_lags: Option<usize>,
) -> savvy::Result<GmmMomentCov> {
    match name.to_ascii_lowercase().as_str() {
        "hc0" | "white" | "iid" | "heteroskedastic" => Ok(GmmMomentCov::Hc0),
        "cluster" | "clustered" | "cl" => {
            let cl_sexp = clusters.filter(|s| !s.is_null()).ok_or_else(|| {
                savvy::Error::new("moment_cov = 'cluster' requires non-NULL `clusters`")
            })?;
            let cl = extract_group_ids(cl_sexp, "clusters")?;
            Ok(GmmMomentCov::Cluster { clusters: cl })
        }
        "newey_west" | "newey-west" | "nw" | "hac" => Ok(GmmMomentCov::NeweyWest {
            bandwidth: newey_west_lags,
        }),
        other => Err(savvy::Error::new(format!(
            "invalid GMM moment_cov `{other}` (expected 'hc0', 'cluster', or 'newey_west')"
        ))),
    }
}

fn extract_2d_or_1d_mat_panel(x: &RealSexp, name: &str) -> savvy::Result<Mat<f64>> {
    if x.get_dim().is_some() {
        Ok(real_matrix_as_mat_ref(x, name)?.to_owned_mat())
    } else {
        let s = validate_finite_real_slice(name, x.as_slice())?;
        if s.is_empty() {
            return Err(savvy::Error::new(format!("`{name}` must not be empty")));
        }
        Ok(Mat::from_fn(s.len(), 1, |i, _| s[i]))
    }
}

struct GmmCallbackSlots {
    moments_fn: FunctionSexp,
    jac_fn: Option<FunctionSexp>,
}

thread_local! {
    static GMM_CALLBACKS: RefCell<Option<GmmCallbackSlots>> = const { RefCell::new(None) };
}

struct GmmCallbackGuard;

impl GmmCallbackGuard {
    fn install(moments_fn: FunctionSexp, jac_fn: Option<FunctionSexp>) -> Self {
        GMM_CALLBACKS.with(|slot| {
            *slot.borrow_mut() = Some(GmmCallbackSlots { moments_fn, jac_fn });
        });
        Self
    }
}

impl Drop for GmmCallbackGuard {
    fn drop(&mut self) {
        GMM_CALLBACKS.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

fn copy_r_moment_mat(sexp: Sexp, n: usize, q: usize, g_out: &mut Mat<f64>) -> SoResult<()> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            if let Some(dim) = r.get_dim() {
                if dim.len() != 2 {
                    return Err(SoError::InvalidInput(format!(
                        "moments_fn must return a 2D numeric matrix ({n} x {q}), got {}-D array",
                        dim.len()
                    )));
                }
                let nrow = usize::try_from(dim[0]).unwrap_or(0);
                let ncol = usize::try_from(dim[1]).unwrap_or(0);
                if nrow != n || ncol != q {
                    return Err(SoError::DimensionMismatch {
                        context: format!(
                            "moments_fn output shape (expected ({n}, {q}), got ({nrow}, {ncol}))"
                        ),
                        expected: n * q,
                        actual: nrow * ncol,
                    });
                }
                let slice = r.as_slice();
                for j in 0..q {
                    for i in 0..n {
                        let v = slice[j * n + i];
                        if !v.is_finite() {
                            return Err(SoError::NumericalInstability(format!(
                                "moments_fn returned non-finite value at ({i}, {j})"
                            )));
                        }
                        g_out[(i, j)] = v;
                    }
                }
                Ok(())
            } else if q == 1 {
                let slice = r.as_slice();
                if slice.len() != n {
                    return Err(SoError::DimensionMismatch {
                        context: "moments_fn 1D output length".to_owned(),
                        expected: n,
                        actual: slice.len(),
                    });
                }
                for (i, &v) in slice.iter().enumerate() {
                    if !v.is_finite() {
                        return Err(SoError::NumericalInstability(format!(
                            "moments_fn returned non-finite value at ({i}, 0)"
                        )));
                    }
                    g_out[(i, 0)] = v;
                }
                Ok(())
            } else {
                Err(SoError::InvalidInput(format!(
                    "moments_fn must return a ({n} x {q}) numeric matrix"
                )))
            }
        }
        _ => Err(SoError::InvalidInput(format!(
            "moments_fn must return a numeric matrix of shape ({n}, {q})"
        ))),
    }
}

struct RMainThreadGmmAdapter {
    n_moments: usize,
    has_jac: bool,
}

impl GmmMomentFunction for RMainThreadGmmAdapter {
    fn n_moments(&self) -> usize {
        self.n_moments
    }

    fn eval_moments(
        &self,
        data: MatRef<'_, f64>,
        theta: &[f64],
        g_out: &mut Mat<f64>,
    ) -> SoResult<()> {
        let n = data.nrows();
        let q = self.n_moments;
        if g_out.nrows() != n || g_out.ncols() != q {
            return Err(SoError::DimensionMismatch {
                context: "RMainThreadGmmAdapter::eval_moments g_out".to_owned(),
                expected: n * q,
                actual: g_out.nrows() * g_out.ncols(),
            });
        }
        GMM_CALLBACKS.with(|slot| -> SoResult<()> {
            let borrow = slot.borrow();
            let cb = borrow.as_ref().ok_or_else(|| {
                SoError::InvalidInput(
                    "NonlinearGmm R callback must execute on the R main thread".to_owned(),
                )
            })?;
            let data_sexp = mat_to_r_matrix(data, None, None)
                .map_err(|e| SoError::InvalidInput(format!("moments_fn data error: {e}")))?;
            let theta_sexp = OwnedRealSexp::try_from_slice(theta)
                .map_err(|e| SoError::InvalidInput(format!("moments_fn theta error: {e}")))?;
            let mut args = FunctionArgs::new();
            args.add("", data_sexp)
                .map_err(|e| SoError::InvalidInput(format!("moments_fn args error: {e}")))?;
            args.add("", theta_sexp)
                .map_err(|e| SoError::InvalidInput(format!("moments_fn args error: {e}")))?;
            let res = cb
                .moments_fn
                .call(args)
                .map_err(|e| SoError::InvalidInput(format!("moments_fn evaluation failed: {e}")))?;
            let sexp = Sexp(res.inner());
            let copy_res = copy_r_moment_mat(sexp, n, q, g_out);
            drop(res);
            copy_res
        })
    }

    fn eval_moment_jacobians(
        &self,
        data: MatRef<'_, f64>,
        theta: &[f64],
        g_out: &mut Mat<f64>,
        g_jac_out: &mut [Mat<f64>],
    ) -> SoResult<()> {
        let n = data.nrows();
        let q = self.n_moments;
        let p = theta.len();
        if g_jac_out.len() != p {
            return Err(SoError::DimensionMismatch {
                context: "RMainThreadGmmAdapter::eval_moment_jacobians g_jac_out".to_owned(),
                expected: p,
                actual: g_jac_out.len(),
            });
        }
        self.eval_moments(data, theta, g_out)?;
        if !self.has_jac {
            let scale = f64::EPSILON.cbrt();
            let mut work = theta.to_vec();
            let mut g_plus = Mat::<f64>::zeros(n, q);
            let mut g_minus = Mat::<f64>::zeros(n, q);
            for (k, jac_k) in g_jac_out.iter_mut().enumerate() {
                let tk = theta[k];
                let hk = scale * tk.abs().max(1.0);
                let tp = tk + hk;
                let tm = tk - hk;
                let span = tp - tm;
                work[k] = tp;
                self.eval_moments(data, &work, &mut g_plus)?;
                work[k] = tm;
                self.eval_moments(data, &work, &mut g_minus)?;
                work[k] = tk;
                for m in 0..q {
                    for i in 0..n {
                        let d = (g_plus[(i, m)] - g_minus[(i, m)]) / span;
                        if !d.is_finite() {
                            return Err(SoError::NumericalInstability(format!(
                                "NonlinearGmm FD Jacobian non-finite at ({i}, {m}, {k})"
                            )));
                        }
                        jac_k[(i, m)] = d;
                    }
                }
            }
            return Ok(());
        }
        GMM_CALLBACKS.with(|slot| -> SoResult<()> {
            let borrow = slot.borrow();
            let cb = borrow.as_ref().ok_or_else(|| {
                SoError::InvalidInput(
                    "NonlinearGmm jac_fn R callback must execute on the R main thread".to_owned(),
                )
            })?;
            let jf = cb.jac_fn.as_ref().ok_or_else(|| {
                SoError::InvalidInput("NonlinearGmm jac_fn callback not installed".to_owned())
            })?;
            let data_sexp = mat_to_r_matrix(data, None, None)
                .map_err(|e| SoError::InvalidInput(format!("jac_fn data error: {e}")))?;
            let theta_sexp = OwnedRealSexp::try_from_slice(theta)
                .map_err(|e| SoError::InvalidInput(format!("jac_fn theta error: {e}")))?;
            let mut args = FunctionArgs::new();
            args.add("", data_sexp)
                .map_err(|e| SoError::InvalidInput(format!("jac_fn args error: {e}")))?;
            args.add("", theta_sexp)
                .map_err(|e| SoError::InvalidInput(format!("jac_fn args error: {e}")))?;
            let res = jf
                .call(args)
                .map_err(|e| SoError::InvalidInput(format!("jac_fn evaluation failed: {e}")))?;
            let sexp = Sexp(res.inner());
            let parse_res: SoResult<()> = match sexp.into_typed() {
                TypedSexp::List(lst) => {
                    if lst.len() != p {
                        Err(SoError::DimensionMismatch {
                            context: "jac_fn list length (must equal n_params)".to_owned(),
                            expected: p,
                            actual: lst.len(),
                        })
                    } else {
                        for (k, (_, elem)) in lst.iter().enumerate() {
                            copy_r_moment_mat(elem, n, q, &mut g_jac_out[k])?;
                        }
                        Ok(())
                    }
                }
                TypedSexp::Real(r) => {
                    if let Some(dim) = r.get_dim() {
                        if dim.len() == 3
                            && usize::try_from(dim[0]).unwrap_or(0) == p
                            && usize::try_from(dim[1]).unwrap_or(0) == n
                            && usize::try_from(dim[2]).unwrap_or(0) == q
                        {
                            let slice = r.as_slice();
                            for m in 0..q {
                                for i in 0..n {
                                    for k in 0..p {
                                        let v = slice[k + p * (i + n * m)];
                                        if !v.is_finite() {
                                            return Err(SoError::NumericalInstability(format!(
                                                "jac_fn returned non-finite value at ({k}, {i}, {m})"
                                            )));
                                        }
                                        g_jac_out[k][(i, m)] = v;
                                    }
                                }
                            }
                            Ok(())
                        } else {
                            Err(SoError::InvalidInput(format!(
                                "jac_fn must return a list of {p} ({n} x {q}) matrices or a ({p}, {n}, {q}) 3D array"
                            )))
                        }
                    } else {
                        Err(SoError::InvalidInput(format!(
                            "jac_fn must return a list of {p} ({n} x {q}) matrices or a ({p}, {n}, {q}) 3D array"
                        )))
                    }
                }
                _ => Err(SoError::InvalidInput(format!(
                    "jac_fn must return a list of {p} ({n} x {q}) matrices or a ({p}, {n}, {q}) 3D array"
                ))),
            };
            drop(res);
            parse_res
        })
    }
}

fn probe_n_moments_r(
    moments_fn: &FunctionSexp,
    data: MatRef<'_, f64>,
    theta: &[f64],
) -> savvy::Result<usize> {
    let data_sexp = mat_to_r_matrix(data, None, None)?;
    let theta_sexp = OwnedRealSexp::try_from_slice(theta)?;
    let mut args = FunctionArgs::new();
    args.add("", data_sexp)?;
    args.add("", theta_sexp)?;
    let res = moments_fn.call(args)?;
    let sexp = Sexp(res.inner());
    let q_res = match sexp.into_typed() {
        TypedSexp::Real(r) => {
            if let Some(dim) = r.get_dim() {
                if dim.len() != 2 {
                    Err(savvy::Error::new(
                        "`moments_fn` must return a 1D vector or 2D numeric matrix",
                    ))
                } else {
                    validate_positive_usize(dim[1], "n_moments")
                }
            } else {
                Ok(1)
            }
        }
        _ => Err(savvy::Error::new(
            "`moments_fn` must return a 1D vector or 2D numeric matrix",
        )),
    };
    drop(res);
    q_res
}

fn nonlinear_gmm_fit_to_r(fit: &NonlinearGmmFit, level: f64) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let mut out = OwnedListSexp::new(23, true)?;
    out.set_name_and_value(0, "params", named_real_vec(&fit.params, &fit.param_names)?)?;
    out.set_name_and_value(
        1,
        "coefficients",
        named_real_vec(&fit.params, &fit.param_names)?,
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
        "std_errors",
        named_real_vec(&fit.std_errors, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        4,
        "z_values",
        named_real_vec(&fit.z_values, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        5,
        "p_values",
        named_real_vec(&fit.p_values, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        6,
        "conf_int",
        conf_ints_to_r_matrix(&fit.param_names, &fit.conf_int, level)?,
    )?;
    out.set_name_and_value(
        7,
        "objective_value",
        OwnedRealSexp::try_from_scalar(fit.objective_value)?,
    )?;
    match &fit.j_test {
        Some(jt) => out.set_name_and_value(8, "j_test", hypothesis_test_to_r(jt.clone())?)?,
        None => out.set_name_and_value(8, "j_test", NullSexp)?,
    }
    out.set_name_and_value(
        9,
        "mean_moments",
        OwnedRealSexp::try_from_slice(&fit.mean_moments)?,
    )?;
    out.set_name_and_value(
        10,
        "jacobian",
        mat_to_r_matrix(fit.jacobian.as_ref(), None, Some(&fit.param_names))?,
    )?;
    out.set_name_and_value(
        11,
        "moment_cov",
        mat_to_r_matrix(fit.moment_cov.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        12,
        "weight_matrix",
        mat_to_r_matrix(fit.weight_matrix.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        13,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        14,
        "n_moments",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_moments))?,
    )?;
    out.set_name_and_value(
        15,
        "weighting",
        OwnedStringSexp::try_from_scalar(gmm_weighting_label(fit.weighting))?,
    )?;
    out.set_name_and_value(
        16,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(17, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        18,
        "param_names",
        OwnedStringSexp::try_from_slice(&fit.param_names)?,
    )?;
    match fit.newey_west_lags {
        Some(l) => out.set_name_and_value(
            19,
            "newey_west_lags",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(l))?,
        )?,
        None => out.set_name_and_value(19, "newey_west_lags", NullSexp)?,
    }
    out.set_name_and_value(
        20,
        "summary",
        OwnedStringSexp::try_from_scalar(summary_text)?,
    )?;
    out.set_name_and_value(21, "level", OwnedRealSexp::try_from_scalar(level)?)?;
    out.set_name_and_value(22, "stat_kind", OwnedStringSexp::try_from_scalar("z")?)?;
    Ok(out.into())
}

#[savvy]
struct NonlinearGmmHandle {
    fit: NonlinearGmmFit,
    level: f64,
}

#[savvy]
impl NonlinearGmmHandle {
    fn fit(
        data: RealSexp,
        moments_fn: Sexp,
        theta_init: RealSexp,
        weighting: &str,
        moment_cov: &str,
        centered_moment_cov: bool,
        efficient_vcov: bool,
        iterated_max_iter: i32,
        iterated_tol: f64,
        max_iter: i32,
        tol: f64,
        level: f64,
        n_moments: Option<i32>,
        clusters: Option<Sexp>,
        newey_west_lags: Option<i32>,
        init_weight: Option<RealSexp>,
        jac_fn: Option<Sexp>,
        param_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let data_mat = extract_2d_or_1d_mat_panel(&data, "data")?;
        let theta_vec = validate_finite_real_slice("theta_init", theta_init.as_slice())?.to_vec();
        let mf = FunctionSexp::try_from(moments_fn)?;
        let jf = match jac_fn {
            Some(s) if !s.is_null() => Some(FunctionSexp::try_from(s)?),
            _ => None,
        };
        let q = match parse_opt_positive_usize(n_moments, "n_moments")? {
            Some(q_val) => q_val,
            None => probe_n_moments_r(&mf, data_mat.as_ref(), &theta_vec)?,
        };
        let init_w = match init_weight {
            Some(w) => Some(real_matrix_as_mat_ref(&w, "init_weight")?.to_owned_mat()),
            None => None,
        };
        let iter_max = validate_positive_usize(iterated_max_iter, "iterated_max_iter")?;
        let iter_tol = validate_scalar_f64(iterated_tol, "iterated_tol")?;
        let max_it = validate_positive_usize(max_iter, "max_iter")?;
        let tol_v = validate_scalar_f64(tol, "tol")?;
        let nw_lags = parse_opt_nonneg_usize(newey_west_lags, "newey_west_lags")?;
        let cfg = NonlinearGmmConfig {
            weighting: parse_gmm_weighting(weighting, iter_max, iter_tol)?,
            moment_cov: parse_gmm_moment_cov(moment_cov, clusters, nw_lags)?,
            centered_moment_cov,
            efficient_vcov,
            init_weight: init_w,
            optim: OptimConfig {
                max_iter: max_it,
                grad_tol: tol_v,
                f_tol: tol_v * 1e-4,
                x_tol: tol_v * 1e-4,
            },
            alpha: level_to_alpha(level)?,
        };
        let pnames = opt_string_vec(param_names);
        let has_jac = jf.is_some();
        let _guard = GmmCallbackGuard::install(mf, jf);
        let adapter = RMainThreadGmmAdapter {
            n_moments: q,
            has_jac,
        };
        let fit = NonlinearGmmModel::fit(
            data_mat.as_ref(),
            &adapter,
            &theta_vec,
            &cfg,
            pnames.as_deref(),
        )
        .map_err(so_err)?;
        Ok(Self { fit, level })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        nonlinear_gmm_fit_to_r(&self.fit, self.level)
    }

    fn c_test(
        &self,
        data: RealSexp,
        suspect_moment_indices: Sexp,
        moments_fn: Sexp,
        jac_fn: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let data_mat = extract_2d_or_1d_mat_panel(&data, "data")?;
        let suspect = validate_positive_1based_indices(
            suspect_moment_indices,
            "suspect_moment_indices",
            self.fit.n_moments,
        )?;
        let mf = FunctionSexp::try_from(moments_fn)?;
        let jf = match jac_fn {
            Some(s) if !s.is_null() => Some(FunctionSexp::try_from(s)?),
            _ => None,
        };
        let has_jac = jf.is_some();
        let _guard = GmmCallbackGuard::install(mf, jf);
        let adapter = RMainThreadGmmAdapter {
            n_moments: self.fit.n_moments,
            has_jac,
        };
        let ht = self
            .fit
            .c_test(data_mat.as_ref(), &adapter, &suspect)
            .map_err(so_err)?;
        hypothesis_test_to_r(ht)
    }
}

fn el_result_to_r(res: EmpiricalLikelihoodResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "neg_two_log_r",
        OwnedRealSexp::try_from_scalar(res.neg_two_log_r)?,
    )?;
    match res.neg_two_log_r_bartlett {
        Some(v) => out.set_name_and_value(
            1,
            "neg_two_log_r_bartlett",
            OwnedRealSexp::try_from_scalar(v)?,
        )?,
        None => out.set_name_and_value(1, "neg_two_log_r_bartlett", NullSexp)?,
    }
    match res.bartlett_factor {
        Some(v) => {
            out.set_name_and_value(2, "bartlett_factor", OwnedRealSexp::try_from_scalar(v)?)?
        }
        None => out.set_name_and_value(2, "bartlett_factor", NullSexp)?,
    }
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        4,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df))?,
    )?;
    out.set_name_and_value(5, "lambda", OwnedRealSexp::try_from_slice(&res.lambda)?)?;
    out.set_name_and_value(6, "weights", OwnedRealSexp::try_from_slice(&res.weights)?)?;
    out.set_name_and_value(7, "in_convex_hull", scalar_bool(res.in_convex_hull)?)?;
    out.set_name_and_value(
        8,
        "moment_residual",
        OwnedRealSexp::try_from_scalar(res.moment_residual)?,
    )?;
    out.set_name_and_value(
        9,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(10, "converged", scalar_bool(res.converged)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_panel_el_estimating_eq(
    g: RealSexp,
    max_iter: i32,
    tol: f64,
    bartlett: bool,
) -> savvy::Result<Sexp> {
    let g_mat = extract_2d_or_1d_mat_panel(&g, "g")?;
    let cfg = ElConfig {
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        bartlett,
    };
    let res = empirical_likelihood_estimating_eq(g_mat.as_ref(), &cfg).map_err(so_err)?;
    el_result_to_r(res)
}

#[savvy]
fn rs_panel_el_mean(
    x: RealSexp,
    mu0: RealSexp,
    max_iter: i32,
    tol: f64,
    bartlett: bool,
) -> savvy::Result<Sexp> {
    let x_mat = extract_2d_or_1d_mat_panel(&x, "x")?;
    let mu_s = validate_finite_real_slice("mu0", mu0.as_slice())?;
    let cfg = ElConfig {
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        bartlett,
    };
    let res = empirical_likelihood_mean(x_mat.as_ref(), mu_s, &cfg).map_err(so_err)?;
    el_result_to_r(res)
}

#[savvy]
fn rs_panel_el_mean_1d(
    x: RealSexp,
    mu0: f64,
    max_iter: i32,
    tol: f64,
    bartlett: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let mu = validate_scalar_f64(mu0, "mu0")?;
    let cfg = ElConfig {
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        bartlett,
    };
    let res = empirical_likelihood_mean_1d(xs, mu, &cfg).map_err(so_err)?;
    el_result_to_r(res)
}

#[savvy]
fn rs_panel_el_mean_ci(x: RealSexp, level: f64, bartlett: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let alpha = level_to_alpha(level)?;
    let ci = el_mean_ci(xs, alpha, bartlett).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "lower", OwnedRealSexp::try_from_scalar(ci.lower)?)?;
    out.set_name_and_value(1, "upper", OwnedRealSexp::try_from_scalar(ci.upper)?)?;
    out.set_name_and_value(2, "level", OwnedRealSexp::try_from_scalar(ci.level)?)?;
    out.set_name_and_value(3, "bartlett", scalar_bool(bartlett)?)?;
    out.set_name_and_value(4, "conf_int", conf_int_to_r(ci)?)?;
    Ok(out.into())
}

#[cfg(test)]
mod wave_a3_tests {
    use super::*;

    #[test]
    fn parse_wave_a3_enum_options() {
        assert_eq!(
            parse_separation_check("none").ok(),
            Some(SeparationCheck::None)
        );
        assert_eq!(
            parse_separation_check("fe_only").ok(),
            Some(SeparationCheck::FeOnly)
        );
        assert_eq!(
            parse_separation_check("fe_and_relu").ok(),
            Some(SeparationCheck::FeAndReLu)
        );
        assert!(parse_separation_check("bogus").is_err());

        assert_eq!(
            parse_multi_split_mode(None, None).ok(),
            Some(MultiSplitMode::None)
        );
        assert_eq!(
            parse_multi_split_mode(Some("grp"), None).ok(),
            Some(MultiSplitMode::Split("grp".to_owned()))
        );
        assert_eq!(
            parse_multi_split_mode(None, Some("grp")).ok(),
            Some(MultiSplitMode::FSplit("grp".to_owned()))
        );
        assert!(parse_multi_split_mode(Some("a"), Some("b")).is_err());
        assert!(parse_multi_split_mode(Some(""), None).is_err());

        assert_eq!(parse_ri_stat_kind("coef").ok(), Some(RiStatKind::Coef));
        assert_eq!(parse_ri_stat_kind("t_stat").ok(), Some(RiStatKind::TStat));
        assert!(parse_ri_stat_kind("bogus").is_err());
    }
}
