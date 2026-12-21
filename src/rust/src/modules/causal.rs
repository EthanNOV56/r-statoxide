//! Causal inference (`so-causal`) & panel-econometric causal estimators (`so-panel`) via `savvy`.
//!
//! Exposes DoubleML PLR/IRM, IPW, AIPW, Abadie-Imbens Matching (PSM/Mahalanobis),
//! 2SLS/LIML/GMM IV, Two-Way FE DiD, Callaway-Sant'Anna staggered DiD, Sharp RDD,
//! Synthetic Control, LinearDML CATE, and ADMG Shpitser-Pearl CausalGraph ID.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with estimator configuration parameters"
)]

use savvy::{
    savvy, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp,
    OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_causal::{
    benchmark_confounder_from_stats, blp_test, bootstrap_refuter, cinelli_hazlett_sensitivity,
    covariate_balance_smd, crump_overlap_mask, data_subset_refuter, dml_sensitivity_bounds,
    dummy_outcome_refuter, e_value, gates_test, multiplier_bootstrap, placebo_treatment_refuter,
    random_common_cause_refuter, uplift_qini_autoc, AipwConfig, AipwEstimator,
    BenchmarkConfounderResult, BlpTestResult, CausalEstimand, CausalForestDml,
    CausalForestDmlConfig, CausalGraph, CinelliHazlettResult, DmlApo, DmlApoConfig, DmlConfig,
    DmlDid, DmlDidCs, DmlIivm, DmlIrm, DmlPliv, DmlPlr, DmlResult, DmlSensitivityConfig,
    DmlSensitivityElements, DmlSensitivityResult, DmlSsm, DrFinalKind, DrLearner, DrLearnerConfig,
    EValueScale, GatesTestResult, IdentificationMethod, IdentificationResult, IpwConfig,
    IpwEstimator, IrmScore, LinearDml, LinearDmlConfig, MatchingConfig, MatchingEstimator,
    MatchingMetric, MultiplierBootMethod, MultiplierBootstrapResult, NonParamDml,
    NonParamDmlConfig, PlrScore, PolicyEvaluation, PolicyNode, PolicyTree, RLearner,
    RefutationResult, SLearner, SparseLinearDml, SparseLinearDmlConfig, TLearner, TmleConfig,
    TmleEstimator, UpliftRateResult, XLearner,
};
use so_core::{HacKernel, SoError, SoResult, VcovKind};
use so_learners::{GrfConfig, LearnerSpec};
use so_linalg::{col_ref_from_slice, col_to_vec, ColPivQrSolver, Mat, MatRef};
use so_panel::{
    CallawaySantAnna, CallawaySantAnnaConfig, ControlGroup, DidAggregation, DidEstMethod,
    FeOlsConfig, FeOlsModel, IvConfig, IvEstimator, IvModel, PanelVcovSpec, RddConfig, RddKernel,
    RddModel, SynthConfig, SyntheticControl,
};
use so_reg::DebiasedLassoConfig;
use so_special::norm_isf;

use crate::convert::{
    conf_int_to_r, conf_ints_to_r_matrix, confint_matrix, level_to_alpha, mat_to_r_matrix,
    named_real_vec, opt_real_vec, parse_classifier_factory, parse_regressor_factory,
    parse_vcov_kind, scalar_bool, so_err, usize_to_i32,
};
use crate::na_bridge::{
    classify_real, extract_group_ids, extract_matrix_colnames, is_r_na_int, is_r_na_logical,
    real_matrix_as_mat_ref, validate_binary_f64_sexp, validate_finite_real_slice,
    validate_nonneg_usize, validate_nonneg_usize_sexp, validate_opt_first_treat_sexp,
    validate_positive_usize, validate_scalar_f64, validate_seed, RealSentinel,
};

fn parse_estimand(name: &str) -> savvy::Result<CausalEstimand> {
    match name.to_ascii_lowercase().as_str() {
        "ate" => Ok(CausalEstimand::Ate),
        "att" | "atte" => Ok(CausalEstimand::Att),
        other => Err(savvy::Error::new(format!(
            "invalid estimand `{other}` (expected 'ate' or 'att')"
        ))),
    }
}

pub(crate) fn parse_plr_score(name: &str) -> savvy::Result<PlrScore> {
    match name.to_ascii_lowercase().as_str() {
        "partialling_out" | "partialling-out" | "robinson" => Ok(PlrScore::PartiallingOut),
        "iv_type" | "iv-type" => Ok(PlrScore::IvType),
        other => Err(savvy::Error::new(format!(
            "invalid PLR score `{other}` (expected 'partialling_out' or 'iv_type')"
        ))),
    }
}

pub(crate) fn parse_irm_score(name: &str) -> savvy::Result<IrmScore> {
    match name.to_ascii_lowercase().as_str() {
        "ate" => Ok(IrmScore::Ate),
        "atte" | "att" => Ok(IrmScore::Atte),
        other => Err(savvy::Error::new(format!(
            "invalid IRM score `{other}` (expected 'ate' or 'atte')"
        ))),
    }
}

fn parse_opt_nonneg_usize(v: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match v {
        None => Ok(None),
        Some(n) => Ok(Some(validate_nonneg_usize(n, name)?)),
    }
}

fn parse_iv_estimator(name: &str, fuller_alpha: f64) -> savvy::Result<IvEstimator> {
    match name.to_ascii_lowercase().as_str() {
        "2sls" | "tsls" | "twosls" => Ok(IvEstimator::TwoSls),
        "liml" => Ok(IvEstimator::Liml),
        "fuller" => {
            let alpha = validate_scalar_f64(fuller_alpha, "fuller_alpha")?;
            Ok(IvEstimator::Fuller(alpha))
        }
        "jive" | "jive1" => Ok(IvEstimator::Jive),
        "ujive" => Ok(IvEstimator::Ujive),
        "gmm" | "gmm2s" | "two_step_gmm" => Ok(IvEstimator::Gmm { steps: 2 }),
        "cue" | "gmm_cue" => Ok(IvEstimator::Cue),
        other => Err(savvy::Error::new(format!(
            "invalid IV estimator `{other}` (expected '2sls', 'liml', 'fuller', 'jive', 'ujive', 'gmm', or 'cue')"
        ))),
    }
}

/// Extract cluster identifier vector(s) from either a single vector or a list of vectors.
fn extract_cluster_ways(sexp: Sexp) -> savvy::Result<Vec<Vec<usize>>> {
    match sexp.into_typed() {
        TypedSexp::List(lst) => {
            if lst.is_empty() {
                return Err(savvy::Error::new(
                    "`cluster` list must contain at least one grouping vector",
                ));
            }
            let mut ways = Vec::with_capacity(lst.len());
            for (idx, (_, item)) in lst.iter().enumerate() {
                ways.push(extract_group_ids(item, &format!("cluster[[{}]]", idx + 1))?);
            }
            Ok(ways)
        }
        other => Ok(vec![extract_group_ids(Sexp(other.into()), "cluster")?]),
    }
}

/// Extract order-preserving 0-based time period IDs (`0..T`) so Driscoll-Kraay lag ordering
/// matches ascending temporal order regardless of input row order.
fn extract_ordered_time_ids(sexp: Sexp, name: &str) -> savvy::Result<Vec<usize>> {
    use std::collections::{BTreeMap, BTreeSet};

    match sexp.into_typed() {
        TypedSexp::Integer(int_sexp) => {
            let raw = int_sexp.as_slice();
            let mut uniq = BTreeSet::new();
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                uniq.insert(v);
            }
            let rank: BTreeMap<i32, usize> =
                uniq.into_iter().enumerate().map(|(r, v)| (v, r)).collect();
            Ok(raw
                .iter()
                .map(|v| rank.get(v).copied().unwrap_or(0))
                .collect())
        }
        TypedSexp::Real(real_sexp) => {
            let slice = validate_finite_real_slice(name, real_sexp.as_slice())?;
            let mut uniq: Vec<f64> = slice
                .iter()
                .map(|&v| if v == 0.0 { 0.0 } else { v })
                .collect();
            uniq.sort_by(f64::total_cmp);
            uniq.dedup();
            Ok(slice
                .iter()
                .map(|&v| {
                    let nv = if v == 0.0 { 0.0 } else { v };
                    uniq.partition_point(|u| u.total_cmp(&nv).is_lt())
                })
                .collect())
        }
        TypedSexp::String(str_sexp) => {
            use savvy::NotAvailableValue;

            let mut uniq = BTreeSet::new();
            let mut vals = Vec::with_capacity(str_sexp.len());
            for (idx, s) in str_sexp.iter().enumerate() {
                if s.is_na() {
                    return Err(savvy::Error::new(format!(
                        "missing NA_character_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                uniq.insert(s);
                vals.push(s);
            }
            let rank: BTreeMap<&str, usize> =
                uniq.into_iter().enumerate().map(|(r, v)| (v, r)).collect();
            Ok(vals
                .into_iter()
                .map(|s| rank.get(s).copied().unwrap_or(0))
                .collect())
        }
        TypedSexp::Logical(lgl_sexp) => {
            let raw = lgl_sexp.as_slice_raw();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_logical(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_logical_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(usize::from(v != 0));
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "unsupported time identifier type `{ty_name}` for `{name}`"
            )))
        }
    }
}

fn parse_panel_vcov_causal(
    vcov: &str,
    cluster: Option<Sexp>,
    time_ids: Option<Vec<usize>>,
    lags: Option<usize>,
) -> savvy::Result<PanelVcovSpec> {
    match vcov.to_ascii_lowercase().as_str() {
        "ols" | "iid" | "classical" | "homoskedastic" => Ok(PanelVcovSpec::Homoskedastic),
        "hc0" => Ok(PanelVcovSpec::HC0),
        "hc1" => Ok(PanelVcovSpec::HC1),
        "hc2" => Ok(PanelVcovSpec::HC2),
        "hc3" => Ok(PanelVcovSpec::HC3),
        "hc4" => Ok(PanelVcovSpec::HC4),
        "hac" | "nw" | "newey_west" | "newey-west" => Ok(PanelVcovSpec::Hac {
            kernel: HacKernel::Bartlett,
            lags,
        }),
        "hac_parzen" => Ok(PanelVcovSpec::Hac {
            kernel: HacKernel::Parzen,
            lags,
        }),
        "hac_qs" => Ok(PanelVcovSpec::Hac {
            kernel: HacKernel::QuadraticSpectral,
            lags,
        }),
        "cluster" | "clustered" | "cl" => {
            let sexp = cluster.ok_or_else(|| {
                savvy::Error::new("vcov = 'Cluster' requires a non-NULL `cluster` vector or list")
            })?;
            if sexp.is_null() {
                return Err(savvy::Error::new(
                    "vcov = 'Cluster' requires a non-NULL `cluster` vector or list",
                ));
            }
            let ways = extract_cluster_ways(sexp)?;
            if ways.len() == 1 {
                let mut iter = ways.into_iter();
                let clusters = iter.next().ok_or_else(|| {
                    savvy::Error::new("`cluster` must contain at least one grouping vector")
                })?;
                Ok(PanelVcovSpec::OneWayCluster {
                    clusters,
                    small_sample_correction: true,
                })
            } else {
                Ok(PanelVcovSpec::MultiWayCluster {
                    clusters: ways,
                    small_sample_correction: true,
                    clip_psd: true,
                })
            }
        }
        "multiway" | "multi_way" | "multiway_cluster" | "multi_way_cluster"
        | "multi-way-cluster" | "multiwaycluster" | "twoway" | "two_way" | "two_way_cluster"
        | "tw" => {
            let sexp = cluster.ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'MultiWayCluster' requires a non-NULL list of cluster vectors in `cluster`",
                )
            })?;
            if sexp.is_null() {
                return Err(savvy::Error::new(
                    "vcov = 'MultiWayCluster' requires a non-NULL list of cluster vectors in `cluster`",
                ));
            }
            let ways = extract_cluster_ways(sexp)?;
            if ways.len() < 2 {
                return Err(savvy::Error::new(
                    "vcov = 'MultiWayCluster' requires a list of at least 2 cluster vectors",
                ));
            }
            Ok(PanelVcovSpec::MultiWayCluster {
                clusters: ways,
                small_sample_correction: true,
                clip_psd: true,
            })
        }
        "driscoll_kraay" | "driscoll-kraay" | "driscollkraay" | "dk" | "scc" => {
            let tids = time_ids.ok_or_else(|| {
                savvy::Error::new(
                    "vcov = 'DriscollKraay' requires a non-NULL `time_ids` vector",
                )
            })?;
            Ok(PanelVcovSpec::DriscollKraay {
                time_ids: tids,
                lags,
            })
        }
        other => Err(savvy::Error::new(format!(
            "invalid vcov `{other}` (expected 'OLS', 'HC0'-'HC4', 'HAC', 'Cluster', 'MultiWayCluster', or 'DriscollKraay')"
        ))),
    }
}

fn format_causal_summary(
    title: &str,
    n_obs: usize,
    terms: &[String],
    est: &[f64],
    se: &[f64],
    stat: &[f64],
    pval: &[f64],
    extra_lines: &[String],
) -> String {
    let mut s = format!("StatOxide {title} (n = {n_obs})\n");
    s.push_str(&format!(
        "{:<18} {:>12} {:>12} {:>10} {:>12}\n",
        "Term", "Estimate", "Std. Error", "Stat", "p-value"
    ));
    for i in 0..terms.len() {
        s.push_str(&format!(
            "{:<18} {:>12.6} {:>12.6} {:>10.4} {:>12.4e}\n",
            terms[i], est[i], se[i], stat[i], pval[i]
        ));
    }
    for line in extra_lines {
        s.push_str(line);
        s.push('\n');
    }
    s
}

#[savvy]
struct CausalFitHandle {
    method: String,
    terms: Vec<String>,
    estimates: Vec<f64>,
    std_errors: Vec<f64>,
    statistics: Vec<f64>,
    p_values: Vec<f64>,
    vcov: Mat<f64>,
    n_obs: usize,
    summary_text: String,
    extras_num: Vec<(String, Vec<f64>)>,
    dml_result: Option<DmlResult>,
}

impl CausalFitHandle {
    fn from_scalar(
        method: &str,
        term: &str,
        estimate: f64,
        std_error: f64,
        statistic: f64,
        p_value: f64,
        n_obs: usize,
        extra_lines: &[String],
        extras_num: Vec<(String, Vec<f64>)>,
    ) -> Self {
        let terms = vec![term.to_owned()];
        let estimates = vec![estimate];
        let std_errors = vec![std_error];
        let statistics = vec![statistic];
        let p_values = vec![p_value];
        let vcov = Mat::from_fn(1, 1, |_, _| std_error * std_error);
        let summary_text = format_causal_summary(
            method,
            n_obs,
            &terms,
            &estimates,
            &std_errors,
            &statistics,
            &p_values,
            extra_lines,
        );
        Self {
            method: method.to_owned(),
            terms,
            estimates,
            std_errors,
            statistics,
            p_values,
            vcov,
            n_obs,
            summary_text,
            extras_num,
            dml_result: None,
        }
    }

    fn from_dml_result(
        method: &str,
        title: &str,
        terms: Vec<String>,
        res: DmlResult,
        n_folds: usize,
        extra_lines: &[String],
        mut extras_num: Vec<(String, Vec<f64>)>,
    ) -> Self {
        extras_num.push(("n_folds".to_owned(), vec![n_folds as f64]));
        extras_num.push(("n_rep".to_owned(), vec![res.n_rep as f64]));
        let summary_text = format_causal_summary(
            title,
            res.n_obs,
            &terms,
            &res.coef,
            &res.std_error,
            &res.t_stat,
            &res.p_value,
            extra_lines,
        );
        Self {
            method: method.to_owned(),
            terms,
            estimates: res.coef.clone(),
            std_errors: res.std_error.clone(),
            statistics: res.t_stat.clone(),
            p_values: res.p_value.clone(),
            vcov: res.vcov.clone(),
            n_obs: res.n_obs,
            summary_text,
            extras_num,
            dml_result: Some(res),
        }
    }
}

#[savvy]
impl CausalFitHandle {
    fn fit_dml_plr(
        y: RealSexp,
        d: RealSexp,
        x: RealSexp,
        ml_l: &str,
        ml_m: &str,
        score: &str,
        n_folds: i32,
        n_rep: i32,
        level: f64,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let alpha = level_to_alpha(level)?;
        let seed_u = validate_seed(seed)?;
        let cfg = DmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            alpha,
            seed: seed_u,
            ..DmlConfig::default()
        };
        let l_fac = parse_regressor_factory(ml_l, seed_u)?;
        let m_fac = parse_regressor_factory(ml_m, seed_u.wrapping_add(1))?;
        let sc = parse_plr_score(score)?;

        let (res, terms) = if d.get_dim().is_some() {
            let d_ref = real_matrix_as_mat_ref(&d, "d")?;
            let names = extract_matrix_colnames(&d, d_ref.ncols())
                .unwrap_or_else(|| (1..=d_ref.ncols()).map(|j| format!("d{j}")).collect());
            let r = DmlPlr::fit(y_s, d_ref, x_ref, l_fac.as_ref(), m_fac.as_ref(), sc, &cfg)
                .map_err(so_err)?;
            (r, names)
        } else {
            let d_s = validate_finite_real_slice("d", d.as_slice())?;
            let r = DmlPlr::fit_single(y_s, d_s, x_ref, l_fac.as_ref(), m_fac.as_ref(), sc, &cfg)
                .map_err(so_err)?;
            (r, vec!["treatment".to_owned()])
        };

        let extra_lines = [format!("Folds: {}, Reps: {}", cfg.n_folds, res.n_rep)];
        Ok(Self::from_dml_result(
            "dml_plr",
            "DoubleML PLR",
            terms,
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_irm(
        y: RealSexp,
        d: Sexp,
        x: RealSexp,
        ml_g: &str,
        ml_m: &str,
        score: &str,
        n_folds: i32,
        n_rep: i32,
        propensity_clip: f64,
        level: f64,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let d_v = validate_binary_f64_sexp(d, "d")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let alpha = level_to_alpha(level)?;
        let seed_u = validate_seed(seed)?;
        let clip = validate_scalar_f64(propensity_clip, "propensity_clip")?;
        let cfg = DmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            propensity_clip: clip,
            alpha,
            seed: seed_u,
            ..DmlConfig::default()
        };
        let g_fac = parse_regressor_factory(ml_g, seed_u)?;
        let m_fac = parse_classifier_factory(ml_m, seed_u.wrapping_add(1))?;
        let sc = parse_irm_score(score)?;
        let res = DmlIrm::fit(y_s, &d_v, x_ref, g_fac.as_ref(), m_fac.as_ref(), sc, &cfg)
            .map_err(so_err)?;

        let label = match sc {
            IrmScore::Ate => "ATE",
            IrmScore::Atte => "ATTE",
        };
        let extra_lines = [format!("Score: {label}, Folds: {}", cfg.n_folds)];
        Ok(Self::from_dml_result(
            "dml_irm",
            "DoubleML IRM",
            vec![label.to_owned()],
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_pliv(
        y: RealSexp,
        d: RealSexp,
        z: RealSexp,
        x: RealSexp,
        ml_l: &str,
        ml_m: &str,
        ml_r: &str,
        n_folds: i32,
        n_rep: i32,
        level: f64,
        seed: i32,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let d_s = validate_finite_real_slice("d", d.as_slice())?;
        let z_s = validate_finite_real_slice("z", z.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
            clusters: cluster_ids,
            ..DmlConfig::default()
        };
        let l_fac = parse_regressor_factory(ml_l, seed_u)?;
        let m_fac = parse_regressor_factory(ml_m, seed_u.wrapping_add(1))?;
        let r_fac = parse_regressor_factory(ml_r, seed_u.wrapping_add(2))?;
        let res = DmlPliv::fit(
            y_s,
            d_s,
            z_s,
            x_ref,
            l_fac.as_ref(),
            m_fac.as_ref(),
            r_fac.as_ref(),
            &cfg,
        )
        .map_err(so_err)?;
        let extra_lines = [format!("Folds: {}, Reps: {}", cfg.n_folds, res.n_rep)];
        Ok(Self::from_dml_result(
            "dml_pliv",
            "DoubleML PLIV",
            vec!["treatment".to_owned()],
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_iivm(
        y: RealSexp,
        d: Sexp,
        z: Sexp,
        x: RealSexp,
        ml_g: &str,
        ml_m: &str,
        ml_r: &str,
        n_folds: i32,
        n_rep: i32,
        propensity_clip: f64,
        level: f64,
        seed: i32,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let d_v = validate_binary_f64_sexp(d, "d")?;
        let z_v = validate_binary_f64_sexp(z, "z")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
            clusters: cluster_ids,
        };
        let g_fac = parse_regressor_factory(ml_g, seed_u)?;
        let m_fac = parse_classifier_factory(ml_m, seed_u.wrapping_add(1))?;
        let r_fac = parse_classifier_factory(ml_r, seed_u.wrapping_add(2))?;
        let res = DmlIivm::fit(
            y_s,
            &d_v,
            &z_v,
            x_ref,
            g_fac.as_ref(),
            m_fac.as_ref(),
            r_fac.as_ref(),
            &cfg,
        )
        .map_err(so_err)?;
        let extra_lines = [format!("Folds: {}, Reps: {}", cfg.n_folds, res.n_rep)];
        Ok(Self::from_dml_result(
            "dml_iivm",
            "DoubleML IIVM (LATE)",
            vec!["LATE".to_owned()],
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_did(
        y0: RealSexp,
        y1: RealSexp,
        d: Sexp,
        x: RealSexp,
        ml_g: &str,
        ml_m: &str,
        in_sample_normalization: bool,
        n_folds: i32,
        n_rep: i32,
        propensity_clip: f64,
        level: f64,
        seed: i32,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y0_s = validate_finite_real_slice("y0", y0.as_slice())?;
        let y1_s = validate_finite_real_slice("y1", y1.as_slice())?;
        let d_v = validate_binary_f64_sexp(d, "d")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
            clusters: cluster_ids,
        };
        let g_fac = parse_regressor_factory(ml_g, seed_u)?;
        let m_fac = parse_classifier_factory(ml_m, seed_u.wrapping_add(1))?;
        let res = DmlDid::fit(
            y0_s,
            y1_s,
            &d_v,
            x_ref,
            g_fac.as_ref(),
            m_fac.as_ref(),
            in_sample_normalization,
            &cfg,
        )
        .map_err(so_err)?;
        let extra_lines = [format!(
            "Folds: {}, Reps: {}, In-sample norm: {in_sample_normalization}",
            cfg.n_folds, res.n_rep
        )];
        Ok(Self::from_dml_result(
            "dml_did",
            "DoubleML DiD (Panel)",
            vec!["ATT".to_owned()],
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_did_cs(
        y: RealSexp,
        d: Sexp,
        t_post: Sexp,
        x: RealSexp,
        ml_g: &str,
        ml_m: &str,
        n_folds: i32,
        n_rep: i32,
        propensity_clip: f64,
        level: f64,
        seed: i32,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let d_v = validate_binary_f64_sexp(d, "d")?;
        let t_v = validate_binary_f64_sexp(t_post, "t_post")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
            clusters: cluster_ids,
        };
        let g_fac = parse_regressor_factory(ml_g, seed_u)?;
        let m_fac = parse_classifier_factory(ml_m, seed_u.wrapping_add(1))?;
        let res = DmlDidCs::fit(y_s, &d_v, &t_v, x_ref, g_fac.as_ref(), m_fac.as_ref(), &cfg)
            .map_err(so_err)?;
        let extra_lines = [format!("Folds: {}, Reps: {}", cfg.n_folds, res.n_rep)];
        Ok(Self::from_dml_result(
            "dml_did_cs",
            "DoubleML DiD (Repeated Cross-Section)",
            vec!["ATT".to_owned()],
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_ssm(
        y: RealSexp,
        d: Sexp,
        s_selected: Sexp,
        x: RealSexp,
        ml_g: &str,
        ml_pi: &str,
        ml_m: &str,
        n_folds: i32,
        n_rep: i32,
        propensity_clip: f64,
        level: f64,
        seed: i32,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let d_v = validate_binary_f64_sexp(d, "d")?;
        let s_v = validate_binary_f64_sexp(s_selected, "s_selected")?;
        let raw_y = y.as_slice();
        if raw_y.len() != s_v.len() {
            return Err(savvy::Error::new(format!(
                "`y` length ({}) does not match `s_selected` ({})",
                raw_y.len(),
                s_v.len()
            )));
        }
        let mut y_clean = Vec::with_capacity(raw_y.len());
        for (idx, (&yv, &sv)) in raw_y.iter().zip(s_v.iter()).enumerate() {
            match classify_real(yv) {
                RealSentinel::Finite => y_clean.push(yv),
                RealSentinel::Infinite => {
                    return Err(savvy::Error::new(format!(
                        "non-finite input in `y` at 1-based index {}: found Inf/-Inf",
                        idx + 1
                    )));
                }
                RealSentinel::NaReal | RealSentinel::Nan => {
                    if sv >= 0.5 {
                        return Err(savvy::Error::new(format!(
                            "missing/NaN outcome `y` on selected observation at 1-based index {}",
                            idx + 1
                        )));
                    }
                    y_clean.push(0.0);
                }
            }
        }
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
            clusters: cluster_ids,
        };
        let g_fac = parse_regressor_factory(ml_g, seed_u)?;
        let pi_fac = parse_classifier_factory(ml_pi, seed_u.wrapping_add(1))?;
        let m_fac = parse_classifier_factory(ml_m, seed_u.wrapping_add(2))?;
        let res = DmlSsm::fit(
            &y_clean,
            &d_v,
            &s_v,
            x_ref,
            g_fac.as_ref(),
            pi_fac.as_ref(),
            m_fac.as_ref(),
            &cfg,
        )
        .map_err(so_err)?;
        let extra_lines = [format!("Folds: {}, Reps: {}", cfg.n_folds, res.n_rep)];
        Ok(Self::from_dml_result(
            "dml_ssm",
            "DoubleML Sample Selection (MAR)",
            vec!["ATE".to_owned()],
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_apo(
        y: RealSexp,
        d: Sexp,
        x: RealSexp,
        treatment_levels: Sexp,
        ml_g: &str,
        ml_m: &str,
        n_folds: i32,
        n_rep: i32,
        trimming_threshold: f64,
        normalize_ipw: bool,
        level: f64,
        seed: i32,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let d_u = validate_nonneg_usize_sexp(d, "d")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let levels = validate_nonneg_usize_sexp(treatment_levels, "treatment_levels")?;
        if levels.is_empty() {
            return Err(savvy::Error::new(
                "`treatment_levels` must contain at least one treatment level",
            ));
        }
        let seed_u = validate_seed(seed)?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlApoConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            trimming_threshold: validate_scalar_f64(trimming_threshold, "trimming_threshold")?,
            normalize_ipw,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
            clusters: cluster_ids,
        };
        let g_fac = parse_regressor_factory(ml_g, seed_u)?;
        let m_fac = parse_classifier_factory(ml_m, seed_u.wrapping_add(1))?;
        let (res, terms) = if levels.len() == 1 {
            let lv = levels[0];
            let r = DmlApo::fit(y_s, &d_u, x_ref, lv, g_fac.as_ref(), m_fac.as_ref(), &cfg)
                .map_err(so_err)?;
            (r, vec![format!("APO({lv})")])
        } else {
            let r = DmlApo::fit_all(
                y_s,
                &d_u,
                x_ref,
                &levels,
                g_fac.as_ref(),
                m_fac.as_ref(),
                &cfg,
            )
            .map_err(so_err)?;
            let tnames: Vec<String> = levels.iter().map(|&lv| format!("APO({lv})")).collect();
            (r, tnames)
        };
        let extra_lines = [format!(
            "Folds: {}, Reps: {}, Normalize IPW: {normalize_ipw}",
            cfg.n_folds, res.n_rep
        )];
        Ok(Self::from_dml_result(
            "dml_apo",
            "DoubleML APO",
            terms,
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_dml_apo_contrast(
        y: RealSexp,
        d: Sexp,
        x: RealSexp,
        level_1: i32,
        level_0: i32,
        ml_g: &str,
        ml_m: &str,
        n_folds: i32,
        n_rep: i32,
        trimming_threshold: f64,
        normalize_ipw: bool,
        level: f64,
        seed: i32,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let d_u = validate_nonneg_usize_sexp(d, "d")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let lv1 = validate_nonneg_usize(level_1, "level_1")?;
        let lv0 = validate_nonneg_usize(level_0, "level_0")?;
        let seed_u = validate_seed(seed)?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlApoConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            n_rep: validate_positive_usize(n_rep, "n_rep")?,
            trimming_threshold: validate_scalar_f64(trimming_threshold, "trimming_threshold")?,
            normalize_ipw,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
            clusters: cluster_ids,
        };
        let g_fac = parse_regressor_factory(ml_g, seed_u)?;
        let m_fac = parse_classifier_factory(ml_m, seed_u.wrapping_add(1))?;
        let res = DmlApo::fit_contrast(
            y_s,
            &d_u,
            x_ref,
            lv1,
            lv0,
            g_fac.as_ref(),
            m_fac.as_ref(),
            &cfg,
        )
        .map_err(so_err)?;
        let term = format!("ATE({lv1}-{lv0})");
        let extra_lines = [format!("Contrast {lv1} vs {lv0}, Folds: {}", cfg.n_folds)];
        Ok(Self::from_dml_result(
            "dml_apo_contrast",
            "DoubleML APO Contrast",
            vec![term],
            res,
            cfg.n_folds,
            &extra_lines,
            Vec::new(),
        ))
    }

    fn fit_tmle(
        y: RealSexp,
        treat: Sexp,
        x: RealSexp,
        estimand: &str,
        outcome: &str,
        propensity: &str,
        n_folds: i32,
        propensity_clip: f64,
        max_iter: i32,
        tol: f64,
        level: f64,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let est_kind = parse_estimand(estimand)?;
        let seed_u = validate_seed(seed)?;
        let o_fac = parse_regressor_factory(outcome, seed_u)?;
        let p_fac = parse_classifier_factory(propensity, seed_u.wrapping_add(1))?;
        let cfg = TmleConfig {
            estimand: est_kind,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
        };
        let res = TmleEstimator::fit(y_s, &t_v, x_ref, o_fac.as_ref(), p_fac.as_ref(), &cfg)
            .map_err(so_err)?;
        let term = if matches!(est_kind, CausalEstimand::Ate) {
            "ATE"
        } else {
            "ATT"
        };
        let extras_num = vec![
            ("epsilon".to_owned(), vec![res.epsilon]),
            (
                "converged".to_owned(),
                vec![f64::from(u8::from(res.converged))],
            ),
            ("iterations".to_owned(), vec![res.iterations as f64]),
            ("influence_function".to_owned(), res.influence_function),
            ("propensity_scores".to_owned(), res.propensity_scores),
        ];
        Ok(Self::from_scalar(
            "tmle",
            term,
            res.estimate,
            res.std_error,
            res.z_stat,
            res.p_value,
            res.n_obs,
            &[format!(
                "Estimand: {term} (TMLE), epsilon = {:.6}, converged = {}",
                res.epsilon, res.converged
            )],
            extras_num,
        ))
    }

    fn fit_ipw(
        y: RealSexp,
        treat: Sexp,
        x: RealSexp,
        estimand: &str,
        propensity: &str,
        stabilized: bool,
        n_folds: i32,
        propensity_clip: f64,
        level: f64,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let est_kind = parse_estimand(estimand)?;
        let seed_u = validate_seed(seed)?;
        let p_fac = parse_classifier_factory(propensity, seed_u)?;
        let cfg = IpwConfig {
            estimand: est_kind,
            stabilized,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
        };
        let res = IpwEstimator::fit(y_s, &t_v, x_ref, p_fac.as_ref(), &cfg).map_err(so_err)?;
        let term = if matches!(est_kind, CausalEstimand::Ate) {
            "ATE"
        } else {
            "ATT"
        };
        let extras_num = vec![("propensity_scores".to_owned(), res.propensity_scores)];
        Ok(Self::from_scalar(
            "ipw",
            term,
            res.estimate,
            res.std_error,
            res.z_stat,
            res.p_value,
            res.n_obs,
            &[format!("Estimand: {term}, Stabilized: {stabilized}")],
            extras_num,
        ))
    }

    fn fit_aipw(
        y: RealSexp,
        treat: Sexp,
        x: RealSexp,
        estimand: &str,
        outcome: &str,
        propensity: &str,
        n_folds: i32,
        propensity_clip: f64,
        level: f64,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let est_kind = parse_estimand(estimand)?;
        let seed_u = validate_seed(seed)?;
        let o_fac = parse_regressor_factory(outcome, seed_u)?;
        let p_fac = parse_classifier_factory(propensity, seed_u.wrapping_add(1))?;
        let cfg = AipwConfig {
            estimand: est_kind,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
        };
        let res = AipwEstimator::fit(y_s, &t_v, x_ref, o_fac.as_ref(), p_fac.as_ref(), &cfg)
            .map_err(so_err)?;
        let term = if matches!(est_kind, CausalEstimand::Ate) {
            "ATE"
        } else {
            "ATT"
        };
        let extras_num = vec![("propensity_scores".to_owned(), res.propensity_scores)];
        Ok(Self::from_scalar(
            "aipw",
            term,
            res.estimate,
            res.std_error,
            res.z_stat,
            res.p_value,
            res.n_obs,
            &[format!("Estimand: {term} (Doubly Robust AIPW)")],
            extras_num,
        ))
    }

    fn fit_psm(
        y: RealSexp,
        treat: Sexp,
        x: RealSexp,
        estimand: &str,
        metric: &str,
        n_neighbors: i32,
        bias_adjustment: bool,
        level: f64,
        caliper: Option<f64>,
        propensity_scores: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let est_kind = parse_estimand(estimand)?;
        let cal = match caliper {
            None => None,
            Some(c) => Some(validate_scalar_f64(c, "caliper")?),
        };
        let match_metric = match metric.to_ascii_lowercase().as_str() {
            "mahalanobis" => MatchingMetric::Mahalanobis,
            "euclidean" | "standardized_euclidean" => MatchingMetric::StandardizedEuclidean,
            "propensity" | "psm" => {
                let scores = match propensity_scores {
                    Some(ps) => {
                        validate_finite_real_slice("propensity_scores", ps.as_slice())?.to_vec()
                    }
                    None => {
                        let fac = LearnerSpec::penalized_logit(0.0)
                            .into_classifier()
                            .map_err(so_err)?;
                        let fitted = fac.fit(x_ref, &t_v, None, 42).map_err(so_err)?;
                        fitted.predict_proba(x_ref).map_err(so_err)?
                    }
                };
                MatchingMetric::Propensity { scores }
            }
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid matching metric `{other}` (expected 'mahalanobis', 'euclidean', or 'propensity')"
                )));
            }
        };
        let cfg = MatchingConfig {
            estimand: est_kind,
            metric: match_metric,
            n_neighbors: validate_positive_usize(n_neighbors, "n_neighbors")?,
            caliper: cal,
            bias_adjustment,
            alpha: level_to_alpha(level)?,
        };
        let res = MatchingEstimator::fit(y_s, &t_v, x_ref, &cfg).map_err(so_err)?;
        let term = if matches!(est_kind, CausalEstimand::Ate) {
            "ATE"
        } else {
            "ATT"
        };
        let extras_num = vec![
            ("n_matched".to_owned(), vec![res.n_matched as f64]),
            ("n_dropped".to_owned(), vec![res.n_dropped as f64]),
        ];
        Ok(Self::from_scalar(
            "psm",
            term,
            res.estimate,
            res.std_error,
            res.z_stat,
            res.p_value,
            y_s.len(),
            &[format!(
                "Matched: {}, Dropped: {}, Metric: {metric}",
                res.n_matched, res.n_dropped
            )],
            extras_num,
        ))
    }

    fn fit_iv_2sls(
        y: RealSexp,
        x_endog: RealSexp,
        z_excl: RealSexp,
        estimator: &str,
        vcov: &str,
        level: f64,
        fuller_alpha: f64,
        x_exog: Option<RealSexp>,
        fe_groups: Option<ListSexp>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let x_en_ref = real_matrix_as_mat_ref(&x_endog, "x_endog")?;
        let z_ref = real_matrix_as_mat_ref(&z_excl, "z_excl")?;
        let x_ex_ref = match &x_exog {
            Some(m) => Some(real_matrix_as_mat_ref(m, "x_exog")?),
            None => None,
        };
        let fe_vecs = match fe_groups {
            None => None,
            Some(lst) => {
                let mut v = Vec::with_capacity(lst.len());
                for (idx, (_, sexp)) in lst.iter().enumerate() {
                    v.push(extract_group_ids(
                        sexp,
                        &format!("fe_groups[[{}]]", idx + 1),
                    )?);
                }
                Some(v)
            }
        };

        let mut names = Vec::new();
        if let Some(ex) = &x_exog {
            let ex_cols = x_ex_ref.as_ref().map_or(0, |m| m.ncols());
            let ex_names = extract_matrix_colnames(ex, ex_cols)
                .unwrap_or_else(|| (1..=ex_cols).map(|j| format!("exog{j}")).collect());
            names.extend(ex_names);
        }
        let en_names = extract_matrix_colnames(&x_endog, x_en_ref.ncols()).unwrap_or_else(|| {
            (1..=x_en_ref.ncols())
                .map(|j| format!("endog{j}"))
                .collect()
        });
        names.extend(en_names);

        let tids = match time_ids {
            Some(s) if !s.is_null() => Some(extract_ordered_time_ids(s, "time_ids")?),
            _ => None,
        };
        let lag_u = parse_opt_nonneg_usize(lags, "lags")?;

        let cfg = IvConfig {
            estimator: parse_iv_estimator(estimator, fuller_alpha)?,
            vcov: parse_panel_vcov_causal(vcov, cluster, tids, lag_u)?,
            fe_groups: fe_vecs,
            alpha: level_to_alpha(level)?,
            col_names: Some(names),
            ..IvConfig::default()
        };
        let fit = IvModel::fit(y_s, x_ex_ref, x_en_ref, z_ref, &cfg).map_err(so_err)?;

        let summary_text = fit.summary().to_string();
        let mut extras_num = vec![
            ("r_squared".to_owned(), vec![fit.r_squared]),
            ("sigma".to_owned(), vec![fit.sigma]),
            ("first_stage_f".to_owned(), fit.diagnostics.first_stage_f),
            (
                "cragg_donald_f".to_owned(),
                vec![fit.diagnostics.cragg_donald_f],
            ),
            (
                "kleibergen_paap_rk_f".to_owned(),
                vec![fit.diagnostics.kleibergen_paap_rk_f],
            ),
            (
                "endogeneity_stat".to_owned(),
                vec![fit.diagnostics.endogeneity_test.statistic],
            ),
            (
                "endogeneity_p".to_owned(),
                vec![fit.diagnostics.endogeneity_test.p_value],
            ),
        ];
        if let Some(k) = fit.kappa {
            extras_num.push(("kappa".to_owned(), vec![k]));
        }
        if let Some(ov) = &fit.diagnostics.overid_test {
            extras_num.push(("overid_stat".to_owned(), vec![ov.statistic]));
            extras_num.push(("overid_p".to_owned(), vec![ov.p_value]));
        }
        Ok(Self {
            method: "iv_2sls".to_owned(),
            terms: fit.col_names,
            estimates: fit.coefficients,
            std_errors: fit.std_errors,
            statistics: fit.statistics,
            p_values: fit.p_values,
            vcov: fit.vcov,
            n_obs: fit.n_obs,
            summary_text,
            extras_num,
            dml_result: None,
        })
    }

    fn fit_did_twfe(
        y: RealSexp,
        treat: RealSexp,
        unit_id: Sexp,
        time_id: Sexp,
        vcov: &str,
        x_cov: Option<RealSexp>,
        cluster: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let treat_s = validate_finite_real_slice("treat", treat.as_slice())?;
        let n = y_s.len();
        if treat_s.len() != n {
            return Err(savvy::Error::new(format!(
                "`treat` length ({}) does not match `y` ({n})",
                treat_s.len()
            )));
        }
        let u_ids = extract_group_ids(unit_id, "unit_id")?;
        let t_ids = extract_ordered_time_ids(time_id, "time_id")?;

        let (x_mat, col_names) = match &x_cov {
            None => (
                Mat::from_fn(n, 1, |i, _| treat_s[i]),
                vec!["treat".to_owned()],
            ),
            Some(xm) => {
                let x_ref = real_matrix_as_mat_ref(xm, "x")?;
                if x_ref.nrows() != n {
                    return Err(savvy::Error::new(format!(
                        "`x` rows ({}) do not match `y` ({n})",
                        x_ref.nrows()
                    )));
                }
                let p_cov = x_ref.ncols();
                let mat = Mat::from_fn(n, 1 + p_cov, |i, j| {
                    if j == 0 {
                        treat_s[i]
                    } else {
                        x_ref[(i, j - 1)]
                    }
                });
                let mut names = vec!["treat".to_owned()];
                let cov_names = extract_matrix_colnames(xm, p_cov)
                    .unwrap_or_else(|| (1..=p_cov).map(|j| format!("x{j}")).collect());
                names.extend(cov_names);
                (mat, names)
            }
        };

        let lag_u = parse_opt_nonneg_usize(lags, "lags")?;
        let vcov_lower = vcov.to_ascii_lowercase();
        let cluster_missing = cluster.as_ref().is_none_or(Sexp::is_null);
        let vcov_spec =
            if matches!(vcov_lower.as_str(), "cluster" | "clustered" | "cl") && cluster_missing {
                PanelVcovSpec::OneWayCluster {
                    clusters: u_ids.clone(),
                    small_sample_correction: true,
                }
            } else if matches!(
                vcov_lower.as_str(),
                "multiway"
                    | "multi_way"
                    | "multiway_cluster"
                    | "multi_way_cluster"
                    | "multi-way-cluster"
                    | "multiwaycluster"
                    | "twoway"
                    | "two_way"
                    | "two_way_cluster"
                    | "tw"
            ) && cluster_missing
            {
                PanelVcovSpec::MultiWayCluster {
                    clusters: vec![u_ids.clone(), t_ids.clone()],
                    small_sample_correction: true,
                    clip_psd: true,
                }
            } else {
                parse_panel_vcov_causal(vcov, cluster, Some(t_ids.clone()), lag_u)?
            };
        let cfg = FeOlsConfig {
            vcov: vcov_spec,
            col_names: Some(col_names),
            ..FeOlsConfig::default()
        };
        let fit = FeOlsModel::fit(y_s, x_mat.as_ref(), &[&u_ids, &t_ids], &cfg).map_err(so_err)?;
        let extras_num = vec![
            ("absorbed_dof".to_owned(), vec![fit.absorbed_dof as f64]),
            ("within_r2".to_owned(), vec![fit.within_r2]),
            ("overall_r2".to_owned(), vec![fit.overall_r2]),
            ("sigma".to_owned(), vec![fit.sigma]),
        ];
        let summary_text = fit.summary().to_string();
        Ok(Self {
            method: "did_twfe".to_owned(),
            terms: fit.col_names,
            estimates: fit.coefficients,
            std_errors: fit.std_errors,
            statistics: fit.t_values,
            p_values: fit.p_values,
            vcov: fit.vcov,
            n_obs: fit.n_obs,
            summary_text,
            extras_num,
            dml_result: None,
        })
    }

    fn fit_did_cs(
        y: RealSexp,
        unit_id: Sexp,
        time_id: Sexp,
        first_treat: Sexp,
        control_group: &str,
        method: &str,
        aggregation: &str,
        n_boot: i32,
        level: f64,
        seed: i32,
        covariates: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let u_ids = validate_nonneg_usize_sexp(unit_id, "unit_id")?;
        let t_ids = validate_nonneg_usize_sexp(time_id, "time_id")?;
        let ft_ids = validate_opt_first_treat_sexp(first_treat, "first_treat")?;
        let cov_ref = match &covariates {
            Some(m) => Some(real_matrix_as_mat_ref(m, "covariates")?),
            None => None,
        };
        let cg = match control_group.to_ascii_lowercase().as_str() {
            "never_treated" | "nevertreated" => ControlGroup::NeverTreated,
            "not_yet_treated" | "notyettreated" => ControlGroup::NotYetTreated,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid control_group `{other}` (expected 'never_treated' or 'not_yet_treated')"
                )));
            }
        };
        let est_m = match method.to_ascii_lowercase().as_str() {
            "dr" | "doubly_robust" | "doublyrobust" => DidEstMethod::DoublyRobust,
            "reg" | "or" | "outcome_regression" => DidEstMethod::OutcomeRegression,
            "ipw" | "ip_weighting" => DidEstMethod::IpWeighting,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid method `{other}` (expected 'doubly_robust', 'outcome_regression', or 'ipw')"
                )));
            }
        };
        let agg_k = match aggregation.to_ascii_lowercase().as_str() {
            "simple" => DidAggregation::Simple,
            "dynamic" | "event_study" => DidAggregation::Dynamic,
            "group" => DidAggregation::Group,
            "calendar" => DidAggregation::Calendar,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid aggregation `{other}` (expected 'simple', 'dynamic', 'group', or 'calendar')"
                )));
            }
        };
        let cfg = CallawaySantAnnaConfig {
            control_group: cg,
            method: est_m,
            n_boot: validate_positive_usize(n_boot, "n_boot")?,
            seed: validate_seed(seed)?,
            alpha: level_to_alpha(level)?,
            ..CallawaySantAnnaConfig::default()
        };
        let fit =
            CallawaySantAnna::fit(y_s, &u_ids, &t_ids, &ft_ids, cov_ref, &cfg).map_err(so_err)?;
        let agg = fit.aggregate(agg_k).map_err(so_err)?;

        let cell_groups: Vec<f64> = fit.cells.iter().map(|c| c.group as f64).collect();
        let cell_times: Vec<f64> = fit.cells.iter().map(|c| c.time as f64).collect();
        let cell_atts: Vec<f64> = fit.cells.iter().map(|c| c.att).collect();
        let cell_ses: Vec<f64> = fit.cells.iter().map(|c| c.std_error).collect();
        let cell_pvals: Vec<f64> = fit.cells.iter().map(|c| c.p_value).collect();

        let (terms, estimates, std_errors, statistics, p_values) =
            if matches!(agg_k, DidAggregation::Simple) || agg.entries.is_empty() {
                let z = if agg.overall_se > 0.0 {
                    agg.overall_att / agg.overall_se
                } else {
                    f64::NAN
                };
                (
                    vec!["ATT".to_owned()],
                    vec![agg.overall_att],
                    vec![agg.overall_se],
                    vec![z],
                    vec![agg.overall_p_value],
                )
            } else {
                (
                    agg.entries.iter().map(|e| e.label.clone()).collect(),
                    agg.entries.iter().map(|e| e.att).collect(),
                    agg.entries.iter().map(|e| e.std_error).collect(),
                    agg.entries.iter().map(|e| e.z_value).collect(),
                    agg.entries.iter().map(|e| e.p_value).collect(),
                )
            };
        let k = estimates.len();
        let vcov = Mat::from_fn(k, k, |i, j| {
            if i == j {
                std_errors[i] * std_errors[i]
            } else {
                0.0
            }
        });
        let extras_num = vec![
            ("overall_att".to_owned(), vec![agg.overall_att]),
            ("overall_se".to_owned(), vec![agg.overall_se]),
            ("overall_p_value".to_owned(), vec![agg.overall_p_value]),
            ("n_units".to_owned(), vec![fit.n_units as f64]),
            ("cell_group".to_owned(), cell_groups),
            ("cell_time".to_owned(), cell_times),
            ("cell_att".to_owned(), cell_atts),
            ("cell_se".to_owned(), cell_ses),
            ("cell_p_value".to_owned(), cell_pvals),
        ];
        let summary_text = format_causal_summary(
            "Callaway-Sant'Anna Staggered DiD",
            y_s.len(),
            &terms,
            &estimates,
            &std_errors,
            &statistics,
            &p_values,
            &[format!(
                "Overall ATT = {:.6} (SE = {:.6}), Units = {}",
                agg.overall_att, agg.overall_se, fit.n_units
            )],
        );
        Ok(Self {
            method: "did_cs".to_owned(),
            terms,
            estimates,
            std_errors,
            statistics,
            p_values,
            vcov,
            n_obs: y_s.len(),
            summary_text,
            extras_num,
            dml_result: None,
        })
    }

    fn fit_rd_sharp(
        y: RealSexp,
        running_var: RealSexp,
        cutoff: f64,
        kernel: &str,
        poly_order: i32,
        level: f64,
        bandwidth: Option<f64>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let r_s = validate_finite_real_slice("running_var", running_var.as_slice())?;
        let c = validate_scalar_f64(cutoff, "cutoff")?;
        let bw = match bandwidth {
            None => None,
            Some(h) => Some(validate_scalar_f64(h, "bandwidth")?),
        };
        let kern = match kernel.to_ascii_lowercase().as_str() {
            "triangular" | "tri" => RddKernel::Triangular,
            "epanechnikov" | "epa" => RddKernel::Epanechnikov,
            "uniform" | "uni" => RddKernel::Uniform,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid RDD kernel `{other}` (expected 'triangular', 'epanechnikov', or 'uniform')"
                )));
            }
        };
        let cfg = RddConfig {
            kernel: kern,
            poly_order: validate_nonneg_usize(poly_order, "poly_order")?,
            bandwidth: bw,
            alpha: level_to_alpha(level)?,
            ..RddConfig::default()
        };
        let fit = RddModel::fit(y_s, r_s, None, c, &cfg).map_err(so_err)?;
        let extras_num = vec![
            ("cutoff".to_owned(), vec![fit.cutoff]),
            ("bandwidth".to_owned(), vec![fit.bandwidth]),
            ("bias_bandwidth".to_owned(), vec![fit.bias_bandwidth]),
            ("tau_conventional".to_owned(), vec![fit.tau_conventional]),
            ("se_conventional".to_owned(), vec![fit.se_conventional]),
            ("p_conventional".to_owned(), vec![fit.p_conventional]),
            (
                "tau_bias_corrected".to_owned(),
                vec![fit.tau_bias_corrected],
            ),
            ("se_robust".to_owned(), vec![fit.se_robust]),
            ("p_robust".to_owned(), vec![fit.p_robust]),
            ("n_eff_left".to_owned(), vec![fit.n_eff_left as f64]),
            ("n_eff_right".to_owned(), vec![fit.n_eff_right as f64]),
        ];
        let summary_text = fit.summary().to_string();
        let vcov = Mat::from_fn(1, 1, |_, _| fit.se_robust * fit.se_robust);
        Ok(Self {
            method: "rd_sharp".to_owned(),
            terms: vec!["LATE".to_owned()],
            estimates: vec![fit.tau_bias_corrected],
            std_errors: vec![fit.se_robust],
            statistics: vec![fit.z_robust],
            p_values: vec![fit.p_robust],
            vcov,
            n_obs: fit.n_left + fit.n_right,
            summary_text,
            extras_num,
            dml_result: None,
        })
    }

    fn fit_synth_control(
        y_panel: RealSexp,
        treated_unit: i32,
        treat_time: i32,
        ridge: f64,
        run_placebo: bool,
    ) -> savvy::Result<Self> {
        let y_ref = real_matrix_as_mat_ref(&y_panel, "y_panel")?;
        let tu_1 = validate_positive_usize(treated_unit, "treated_unit")?;
        let tt_1 = validate_positive_usize(treat_time, "treat_time")?;
        if tu_1 > y_ref.nrows() {
            return Err(savvy::Error::new(format!(
                "treated_unit ({tu_1}) exceeds panel row count ({})",
                y_ref.nrows()
            )));
        }
        if tt_1 > y_ref.ncols() {
            return Err(savvy::Error::new(format!(
                "treat_time ({tt_1}) exceeds panel period count ({})",
                y_ref.ncols()
            )));
        }
        let cfg = SynthConfig {
            ridge: validate_scalar_f64(ridge, "ridge")?,
            run_placebo,
            ..SynthConfig::default()
        };
        let fit = SyntheticControl::fit(y_ref, tu_1 - 1, tt_1 - 1, &cfg).map_err(so_err)?;
        let donor_1: Vec<f64> = fit.donor_units.iter().map(|&u| (u + 1) as f64).collect();
        let mut extras_num = vec![
            ("treated_unit".to_owned(), vec![tu_1 as f64]),
            ("treat_time".to_owned(), vec![tt_1 as f64]),
            ("donor_units".to_owned(), donor_1),
            ("weights".to_owned(), fit.weights),
            ("treated_outcome".to_owned(), fit.treated_outcome),
            ("synthetic_outcome".to_owned(), fit.synthetic_outcome),
            ("att_by_period".to_owned(), fit.att_by_period),
            ("pre_rmspe".to_owned(), vec![fit.pre_rmspe]),
            ("post_rmspe".to_owned(), vec![fit.post_rmspe]),
            ("rmspe_ratio".to_owned(), vec![fit.rmspe_ratio]),
        ];
        if let Some(pp) = fit.placebo_p_value {
            extras_num.push(("placebo_p_value".to_owned(), vec![pp]));
        }
        let pval = fit.placebo_p_value.unwrap_or(f64::NAN);
        Ok(Self::from_scalar(
            "synth_control",
            "ATT",
            fit.att,
            f64::NAN,
            f64::NAN,
            pval,
            y_ref.nrows() * y_ref.ncols(),
            &[format!(
                "Pre-RMSPE = {:.6}, Post-RMSPE = {:.6}, Ratio = {:.4}",
                fit.pre_rmspe, fit.post_rmspe, fit.rmspe_ratio
            )],
            extras_num,
        ))
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.estimates, &self.terms)
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(self.vcov.as_ref(), Some(&self.terms), Some(&self.terms))
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .estimates
            .iter()
            .zip(self.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .estimates
            .iter()
            .zip(self.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(0, "term", OwnedStringSexp::try_from_slice(&self.terms)?)?;
        out.set_name_and_value(
            1,
            "estimate",
            OwnedRealSexp::try_from_slice(&self.estimates)?,
        )?;
        out.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_slice(&self.std_errors)?,
        )?;
        out.set_name_and_value(
            3,
            "statistic",
            OwnedRealSexp::try_from_slice(&self.statistics)?,
        )?;
        out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_slice(&self.p_values)?)?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(
            7,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(&self.method)?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .estimates
            .iter()
            .zip(self.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = self
            .estimates
            .iter()
            .zip(self.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&self.terms, &lower, &upper, level)
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut extras = OwnedListSexp::new(self.extras_num.len(), true)?;
        for (idx, (k, vals)) in self.extras_num.iter().enumerate() {
            extras.set_name_and_value(idx, k, OwnedRealSexp::try_from_slice(vals)?)?;
        }
        let mut out = OwnedListSexp::new(3, true)?;
        out.set_name_and_value(0, "method", OwnedStringSexp::try_from_scalar(&self.method)?)?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_obs))?,
        )?;
        out.set_name_and_value(2, "extras", extras)?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(&self.summary_text)?.into())
    }

    fn dml_sensitivity(
        &self,
        cf_y: f64,
        cf_d: f64,
        rho: f64,
        level: f64,
        null_hypothesis: f64,
        clusters: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let res = self.dml_result.as_ref().ok_or_else(|| {
            savvy::Error::new(format!(
                "DML sensitivity analysis is only available on DoubleML fits, not `{}`",
                self.method
            ))
        })?;
        let elems = res.sensitivity_elements.as_ref().ok_or_else(|| {
            savvy::Error::new(format!(
                "sensitivity elements are not populated for `{}` (supported: dml_plr, dml_irm, dml_did, dml_apo)",
                self.method
            ))
        })?;
        let cluster_ids = extract_opt_cluster_ids(clusters)?;
        let cfg = DmlSensitivityConfig {
            cf_y: validate_scalar_f64(cf_y, "cf_y")?,
            cf_d: validate_scalar_f64(cf_d, "cf_d")?,
            rho: validate_scalar_f64(rho, "rho")?,
            alpha: level_to_alpha(level)?,
            null_hypothesis: validate_scalar_f64(null_hypothesis, "null_hypothesis")?,
            clusters: cluster_ids,
        };
        if elems.len() == 1 {
            let sr =
                dml_sensitivity_bounds(res.coef[0], &res.psi[0], &res.psi_a[0], &elems[0], &cfg)
                    .map_err(so_err)?;
            return dml_sensitivity_result_to_r(sr);
        }
        let mut out = OwnedListSexp::new(elems.len(), true)?;
        for (k, elem) in elems.iter().enumerate() {
            let sr = dml_sensitivity_bounds(res.coef[k], &res.psi[k], &res.psi_a[k], elem, &cfg)
                .map_err(so_err)?;
            let name = self.terms.get(k).map_or("term", String::as_str);
            out.set_name_and_value(k, name, dml_sensitivity_result_to_r(sr)?)?;
        }
        Ok(out.into())
    }

    fn dml_multiplier_bootstrap(
        &self,
        n_boot: i32,
        method: &str,
        level: f64,
        seed: i32,
    ) -> savvy::Result<Sexp> {
        let res = self.dml_result.as_ref().ok_or_else(|| {
            savvy::Error::new(format!(
                "multiplier bootstrap is only available on DoubleML fits, not `{}`",
                self.method
            ))
        })?;
        let boot_method = parse_multiplier_boot_method(method)?;
        let alpha = level_to_alpha(level)?;
        let nb = validate_positive_usize(n_boot, "n_boot")?;
        let seed_u = validate_seed(seed)?;
        let mb = multiplier_bootstrap(
            &res.coef,
            &res.psi,
            &res.psi_a,
            nb,
            boot_method,
            alpha,
            seed_u,
        )
        .map_err(so_err)?;
        multiplier_bootstrap_to_r(mb, Some(&self.terms))
    }
}

#[savvy]
struct LinearDmlHandle {
    model: LinearDml,
    terms: Vec<String>,
}

#[savvy]
impl LinearDmlHandle {
    fn fit(
        y: RealSexp,
        treat: RealSexp,
        x_het: RealSexp,
        model_y: &str,
        model_t: &str,
        n_folds: i32,
        fit_intercept: bool,
        level: f64,
        seed: i32,
        w_controls: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x_het, "x_het")?;
        let w_ref = match &w_controls {
            Some(wm) => Some(real_matrix_as_mat_ref(wm, "w_controls")?),
            None => None,
        };
        let seed_u = validate_seed(seed)?;
        let my = parse_regressor_factory(model_y, seed_u)?;
        let mt = parse_regressor_factory(model_t, seed_u.wrapping_add(1))?;
        let cfg = LinearDmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            fit_intercept,
            vcov_kind: VcovKind::HC3,
            clusters: None,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
        };
        let model = LinearDml::fit(y_s, t_s, x_ref, w_ref, my.as_ref(), mt.as_ref(), &cfg)
            .map_err(so_err)?;
        let mut terms = Vec::new();
        if fit_intercept {
            terms.push("(Intercept)".to_owned());
        }
        let het_names = extract_matrix_colnames(&x_het, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("x{j}")).collect());
        terms.extend(het_names);
        Ok(Self { model, terms })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        let mut vals = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            vals.push(self.model.intercept);
        }
        vals.extend_from_slice(&self.model.coef);
        named_real_vec(&vals, &self.terms)
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(
            self.model.vcov.as_ref(),
            Some(&self.terms),
            Some(&self.terms),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let mut est = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            est.push(self.model.intercept);
        }
        est.extend_from_slice(&self.model.coef);
        let stats: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| if se > 0.0 { b / se } else { f64::NAN })
            .collect();
        let lower: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(0, "term", OwnedStringSexp::try_from_slice(&self.terms)?)?;
        out.set_name_and_value(1, "estimate", OwnedRealSexp::try_from_slice(&est)?)?;
        out.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_slice(&self.model.std_errors)?,
        )?;
        out.set_name_and_value(3, "statistic", OwnedRealSexp::try_from_slice(&stats)?)?;
        out.set_name_and_value(
            4,
            "p_value",
            OwnedRealSexp::try_from_slice(&self.model.p_values)?,
        )?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(7, "vcov_kind", OwnedStringSexp::try_from_scalar("HC3")?)?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let mut est = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            est.push(self.model.intercept);
        }
        est.extend_from_slice(&self.model.coef);
        let lower: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&self.terms, &lower, &upper, level)
    }

    fn predict_effect(&self, x_new: RealSexp, se_fit: bool, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        if !se_fit {
            let eff = self.model.effect(x_ref).map_err(so_err)?;
            return Ok(OwnedRealSexp::try_from_slice(&eff)?.into());
        }
        let alpha = level_to_alpha(level)?;
        let pred = self.model.effect_interval(x_ref, alpha).map_err(so_err)?;
        let lower: Vec<f64> = pred.conf_int.iter().map(|ci| ci.lower).collect();
        let upper: Vec<f64> = pred.conf_int.iter().map(|ci| ci.upper).collect();
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "estimate",
            OwnedRealSexp::try_from_slice(&pred.estimates)?,
        )?;
        out.set_name_and_value(
            1,
            "std_error",
            OwnedRealSexp::try_from_slice(&pred.std_errors)?,
        )?;
        out.set_name_and_value(2, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(3, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        Ok(out.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let (ate, ate_se, ate_ci) = self.model.ate_interval(0.05).map_err(so_err)?;
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(0, "method", OwnedStringSexp::try_from_scalar("linear_dml")?)?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(2, "ate", OwnedRealSexp::try_from_scalar(ate)?)?;
        out.set_name_and_value(3, "ate_se", OwnedRealSexp::try_from_scalar(ate_se)?)?;
        out.set_name_and_value(
            4,
            "ate_ci_low",
            OwnedRealSexp::try_from_scalar(ate_ci.lower)?,
        )?;
        out.set_name_and_value(
            5,
            "ate_ci_high",
            OwnedRealSexp::try_from_scalar(ate_ci.upper)?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        let mut est = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            est.push(self.model.intercept);
        }
        est.extend_from_slice(&self.model.coef);
        let stats: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| if se > 0.0 { b / se } else { f64::NAN })
            .collect();
        let txt = format_causal_summary(
            "LinearDML CATE",
            self.model.n_obs,
            &self.terms,
            &est,
            &self.model.std_errors,
            &stats,
            &self.model.p_values,
            &[format!("ATE = {:.6}", self.model.ate())],
        );
        Ok(OwnedStringSexp::try_from_scalar(&txt)?.into())
    }
}

#[savvy]
struct CausalGraphHandle {
    graph: CausalGraph,
}

#[savvy]
impl CausalGraphHandle {
    fn from_edges(
        dir_from: Option<StringSexp>,
        dir_to: Option<StringSexp>,
        bi_u: Option<StringSexp>,
        bi_v: Option<StringSexp>,
        dot: Option<&str>,
    ) -> savvy::Result<Self> {
        if let Some(dot_spec) = dot {
            let graph = CausalGraph::from_dot(dot_spec).map_err(so_err)?;
            return Ok(Self { graph });
        }
        let mut graph = CausalGraph::new();
        if let (Some(from_s), Some(to_s)) = (dir_from, dir_to) {
            if from_s.len() != to_s.len() {
                return Err(savvy::Error::new(
                    "directed edge `from` and `to` vectors must have equal length",
                ));
            }
            for (u, v) in from_s.iter().zip(to_s.iter()) {
                graph.add_directed(u, v).map_err(so_err)?;
            }
        }
        if let (Some(u_s), Some(v_s)) = (bi_u, bi_v) {
            if u_s.len() != v_s.len() {
                return Err(savvy::Error::new(
                    "bidirected edge `u` and `v` vectors must have equal length",
                ));
            }
            for (u, v) in u_s.iter().zip(v_s.iter()) {
                graph.add_bidirected(u, v).map_err(so_err)?;
            }
        }
        Ok(Self { graph })
    }

    fn nodes(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.graph.nodes())?.into())
    }

    fn topological_order(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.graph.topological_order())?.into())
    }

    fn is_d_separated(&self, x: StringSexp, y: StringSexp, z: StringSexp) -> savvy::Result<Sexp> {
        let xv: Vec<&str> = x.iter().collect();
        let yv: Vec<&str> = y.iter().collect();
        let zv: Vec<&str> = z.iter().collect();
        let sep = self.graph.is_d_separated(&xv, &yv, &zv).map_err(so_err)?;
        scalar_bool(sep)
    }

    fn find_backdoor_sets(&self, treatment: &str, outcome: &str) -> savvy::Result<Sexp> {
        let sets = self
            .graph
            .find_backdoor_sets(treatment, outcome)
            .map_err(so_err)?;
        let mut out = OwnedListSexp::new(sets.len(), false)?;
        for (i, set) in sets.iter().enumerate() {
            out.set_value(i, OwnedStringSexp::try_from_slice(set)?)?;
        }
        Ok(out.into())
    }

    fn find_frontdoor_sets(&self, treatment: &str, outcome: &str) -> savvy::Result<Sexp> {
        let sets = self
            .graph
            .find_frontdoor_sets(treatment, outcome)
            .map_err(so_err)?;
        let mut out = OwnedListSexp::new(sets.len(), false)?;
        for (i, set) in sets.iter().enumerate() {
            out.set_value(i, OwnedStringSexp::try_from_slice(set)?)?;
        }
        Ok(out.into())
    }

    fn find_ivs(
        &self,
        treatment: &str,
        outcome: &str,
        conditioning: Option<StringSexp>,
    ) -> savvy::Result<Sexp> {
        let cond: Vec<&str> = conditioning
            .as_ref()
            .map(|c| c.iter().collect())
            .unwrap_or_default();
        let ivs = self
            .graph
            .find_instrumental_variables(treatment, outcome, &cond)
            .map_err(so_err)?;
        Ok(OwnedStringSexp::try_from_slice(&ivs)?.into())
    }

    fn identify(&self, treatment: &str, outcome: &str) -> savvy::Result<Sexp> {
        let id = self
            .graph
            .identify_causal_effect(treatment, outcome)
            .map_err(so_err)?;
        match id {
            IdentificationResult::Identifiable {
                method,
                estimand,
                backdoor_sets,
                frontdoor_sets,
                iv_candidates,
            } => {
                let m_str = match method {
                    IdentificationMethod::Backdoor => "backdoor",
                    IdentificationMethod::Frontdoor => "frontdoor",
                    IdentificationMethod::GeneralId => "general_id",
                };
                let mut bd_list = OwnedListSexp::new(backdoor_sets.len(), false)?;
                for (i, s) in backdoor_sets.iter().enumerate() {
                    bd_list.set_value(i, OwnedStringSexp::try_from_slice(s)?)?;
                }
                let mut fd_list = OwnedListSexp::new(frontdoor_sets.len(), false)?;
                for (i, s) in frontdoor_sets.iter().enumerate() {
                    fd_list.set_value(i, OwnedStringSexp::try_from_slice(s)?)?;
                }
                let mut out = OwnedListSexp::new(6, true)?;
                out.set_name_and_value(0, "identifiable", scalar_bool(true)?)?;
                out.set_name_and_value(1, "method", OwnedStringSexp::try_from_scalar(m_str)?)?;
                out.set_name_and_value(
                    2,
                    "estimand",
                    OwnedStringSexp::try_from_scalar(estimand.to_string())?,
                )?;
                out.set_name_and_value(3, "backdoor_sets", bd_list)?;
                out.set_name_and_value(4, "frontdoor_sets", fd_list)?;
                out.set_name_and_value(
                    5,
                    "iv_candidates",
                    OwnedStringSexp::try_from_slice(&iv_candidates)?,
                )?;
                Ok(out.into())
            }
            IdentificationResult::NonIdentifiable {
                hedge_f,
                hedge_f_prime,
                iv_candidates,
            } => {
                let mut out = OwnedListSexp::new(5, true)?;
                out.set_name_and_value(0, "identifiable", scalar_bool(false)?)?;
                out.set_name_and_value(1, "method", NullSexp)?;
                out.set_name_and_value(2, "hedge_f", OwnedStringSexp::try_from_slice(&hedge_f)?)?;
                out.set_name_and_value(
                    3,
                    "hedge_f_prime",
                    OwnedStringSexp::try_from_slice(&hedge_f_prime)?,
                )?;
                out.set_name_and_value(
                    4,
                    "iv_candidates",
                    OwnedStringSexp::try_from_slice(&iv_candidates)?,
                )?;
                Ok(out.into())
            }
        }
    }
}

// ============================================================================
// Phase 2 Additions: Classical Diagnostics, DoubleML Inference/Sensitivity,
// EconML CATE Learners, Heterogeneity Tests, PolicyTree, Refutation & OVB
// ============================================================================

fn extract_opt_cluster_ids(clusters: Option<Sexp>) -> savvy::Result<Option<Vec<usize>>> {
    match clusters {
        None => Ok(None),
        Some(s) if s.is_null() => Ok(None),
        Some(s) => Ok(Some(extract_group_ids(s, "clusters")?)),
    }
}

fn parse_multiplier_boot_method(name: &str) -> savvy::Result<MultiplierBootMethod> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "gaussian" => Ok(MultiplierBootMethod::Normal),
        "rademacher" => Ok(MultiplierBootMethod::Rademacher),
        "wild" | "mammen" => Ok(MultiplierBootMethod::Wild),
        other => Err(savvy::Error::new(format!(
            "invalid multiplier bootstrap method `{other}` (expected 'normal', 'rademacher', or 'wild')"
        ))),
    }
}

fn parse_e_value_scale(name: &str) -> savvy::Result<EValueScale> {
    match name.to_ascii_lowercase().as_str() {
        "rr" | "risk_ratio" | "risk-ratio" => Ok(EValueScale::RiskRatio),
        "or" | "odds_ratio" | "odds-ratio" => Ok(EValueScale::OddsRatio),
        "or_rare" | "odds_ratio_rare" | "odds-ratio-rare" => Ok(EValueScale::OddsRatioRare),
        "hr" | "hazard_ratio" | "hazard-ratio" => Ok(EValueScale::HazardRatio),
        "hr_rare" | "hazard_ratio_rare" | "hazard-ratio-rare" => Ok(EValueScale::HazardRatioRare),
        "smd" | "cohens_d" | "cohen_d" | "d" => Ok(EValueScale::Smd),
        other => Err(savvy::Error::new(format!(
            "invalid E-value scale `{other}` (expected 'risk_ratio', 'odds_ratio', 'odds_ratio_rare', 'hazard_ratio', 'hazard_ratio_rare', or 'smd')"
        ))),
    }
}

fn e_value_scale_str(scale: EValueScale) -> &'static str {
    match scale {
        EValueScale::RiskRatio => "risk_ratio",
        EValueScale::OddsRatio => "odds_ratio",
        EValueScale::OddsRatioRare => "odds_ratio_rare",
        EValueScale::HazardRatio => "hazard_ratio",
        EValueScale::HazardRatioRare => "hazard_ratio_rare",
        EValueScale::Smd => "smd",
    }
}

fn dml_sensitivity_result_to_r(sr: DmlSensitivityResult) -> savvy::Result<Sexp> {
    let summary_str = sr.summary();
    let mut out = OwnedListSexp::new(22, true)?;
    out.set_name_and_value(0, "theta", OwnedRealSexp::try_from_scalar(sr.theta)?)?;
    out.set_name_and_value(1, "se", OwnedRealSexp::try_from_scalar(sr.se)?)?;
    out.set_name_and_value(
        2,
        "theta_lower",
        OwnedRealSexp::try_from_scalar(sr.theta_lower)?,
    )?;
    out.set_name_and_value(
        3,
        "theta_upper",
        OwnedRealSexp::try_from_scalar(sr.theta_upper)?,
    )?;
    out.set_name_and_value(4, "se_lower", OwnedRealSexp::try_from_scalar(sr.se_lower)?)?;
    out.set_name_and_value(5, "se_upper", OwnedRealSexp::try_from_scalar(sr.se_upper)?)?;
    out.set_name_and_value(6, "ci_lower", OwnedRealSexp::try_from_scalar(sr.ci_lower)?)?;
    out.set_name_and_value(7, "ci_upper", OwnedRealSexp::try_from_scalar(sr.ci_upper)?)?;
    out.set_name_and_value(
        8,
        "calibration_factor",
        OwnedRealSexp::try_from_scalar(sr.calibration_factor)?,
    )?;
    out.set_name_and_value(9, "max_bias", OwnedRealSexp::try_from_scalar(sr.max_bias)?)?;
    out.set_name_and_value(
        10,
        "bias_bound",
        OwnedRealSexp::try_from_scalar(sr.bias_bound)?,
    )?;
    out.set_name_and_value(11, "sigma2", OwnedRealSexp::try_from_scalar(sr.sigma2)?)?;
    out.set_name_and_value(12, "nu2", OwnedRealSexp::try_from_scalar(sr.nu2)?)?;
    out.set_name_and_value(13, "rv", OwnedRealSexp::try_from_scalar(sr.rv)?)?;
    out.set_name_and_value(14, "rva", OwnedRealSexp::try_from_scalar(sr.rva)?)?;
    out.set_name_and_value(15, "cf_y", OwnedRealSexp::try_from_scalar(sr.cf_y)?)?;
    out.set_name_and_value(16, "cf_d", OwnedRealSexp::try_from_scalar(sr.cf_d)?)?;
    out.set_name_and_value(17, "rho", OwnedRealSexp::try_from_scalar(sr.rho)?)?;
    out.set_name_and_value(18, "alpha", OwnedRealSexp::try_from_scalar(sr.alpha)?)?;
    out.set_name_and_value(
        19,
        "null_hypothesis",
        OwnedRealSexp::try_from_scalar(sr.null_hypothesis)?,
    )?;
    out.set_name_and_value(
        20,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_str)?,
    )?;
    out.set_name_and_value(
        21,
        "bounds",
        OwnedRealSexp::try_from_slice([sr.theta_lower, sr.theta_upper])?,
    )?;
    Ok(out.into())
}

fn multiplier_bootstrap_to_r(
    mb: MultiplierBootstrapResult,
    names: Option<&[String]>,
) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "critical_value",
        OwnedRealSexp::try_from_scalar(mb.critical_value)?,
    )?;
    out.set_name_and_value(
        1,
        "std_errors",
        OwnedRealSexp::try_from_slice(&mb.std_errors)?,
    )?;
    out.set_name_and_value(2, "t_stats", OwnedRealSexp::try_from_slice(&mb.t_stats)?)?;
    out.set_name_and_value(
        3,
        "joint_conf_int",
        conf_ints_to_r_matrix(&mb.joint_conf_int, names)?,
    )?;
    out.set_name_and_value(
        4,
        "romano_wolf_p_values",
        OwnedRealSexp::try_from_slice(&mb.romano_wolf_p_values)?,
    )?;
    out.set_name_and_value(
        5,
        "unadjusted_p_values",
        OwnedRealSexp::try_from_slice(&mb.unadjusted_p_values)?,
    )?;
    out.set_name_and_value(
        6,
        "n_boot",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(mb.n_boot))?,
    )?;
    out.set_name_and_value(7, "alpha", OwnedRealSexp::try_from_scalar(mb.alpha)?)?;
    Ok(out.into())
}

fn mat_cols_to_vecs(mat: MatRef<'_, f64>) -> Vec<Vec<f64>> {
    let n = mat.nrows();
    let k = mat.ncols();
    let mut cols = Vec::with_capacity(k);
    for j in 0..k {
        let mut col = Vec::with_capacity(n);
        for i in 0..n {
            col.push(mat[(i, j)]);
        }
        cols.push(col);
    }
    cols
}

#[savvy]
fn rs_causal_covariate_balance_smd(
    x: RealSexp,
    treat: Sexp,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let t_v = validate_binary_f64_sexp(treat, "treat")?;
    let w_vec = opt_real_vec(weights, "weights")?;
    let col_names = extract_matrix_colnames(&x, x_ref.ncols())
        .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("V{j}")).collect());
    let bal = covariate_balance_smd(x_ref, &t_v, w_vec.as_deref()).map_err(so_err)?;

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "covariate", OwnedStringSexp::try_from_slice(&col_names)?)?;
    out.set_name_and_value(
        1,
        "mean_treated",
        named_real_vec(&bal.mean_treated, &col_names)?,
    )?;
    out.set_name_and_value(
        2,
        "mean_control",
        named_real_vec(&bal.mean_control, &col_names)?,
    )?;
    out.set_name_and_value(
        3,
        "var_treated",
        named_real_vec(&bal.var_treated, &col_names)?,
    )?;
    out.set_name_and_value(
        4,
        "var_control",
        named_real_vec(&bal.var_control, &col_names)?,
    )?;
    out.set_name_and_value(5, "smd", named_real_vec(&bal.smd, &col_names)?)?;
    out.set_name_and_value(
        6,
        "variance_ratio",
        named_real_vec(&bal.variance_ratio, &col_names)?,
    )?;
    out.set_name_and_value(
        7,
        "max_abs_smd",
        OwnedRealSexp::try_from_scalar(bal.max_abs_smd)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_causal_crump_overlap_mask(
    propensity: RealSexp,
    trim_tol: Option<f64>,
) -> savvy::Result<Sexp> {
    let p_s = validate_finite_real_slice("propensity", propensity.as_slice())?;
    let tol = match trim_tol {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "trim_tol")?),
    };
    let res = crump_overlap_mask(p_s, tol).map_err(so_err)?;
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "mask", OwnedLogicalSexp::try_from_slice(&res.mask)?)?;
    out.set_name_and_value(
        1,
        "threshold",
        OwnedRealSexp::try_from_scalar(res.threshold)?,
    )?;
    out.set_name_and_value(
        2,
        "n_kept",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_kept))?,
    )?;
    out.set_name_and_value(
        3,
        "n_trimmed",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_trimmed))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_causal_dml_sensitivity_bounds(
    theta: f64,
    psi: RealSexp,
    psi_a: RealSexp,
    sigma2: f64,
    nu2: f64,
    psi_sigma2: RealSexp,
    psi_nu2: RealSexp,
    cf_y: f64,
    cf_d: f64,
    rho: f64,
    level: f64,
    null_hypothesis: f64,
    riesz_rep: Option<RealSexp>,
    clusters: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let theta_v = validate_scalar_f64(theta, "theta")?;
    let psi_s = validate_finite_real_slice("psi", psi.as_slice())?;
    let psi_a_s = validate_finite_real_slice("psi_a", psi_a.as_slice())?;
    let ps2_s = validate_finite_real_slice("psi_sigma2", psi_sigma2.as_slice())?;
    let pn2_s = validate_finite_real_slice("psi_nu2", psi_nu2.as_slice())?;
    let riesz = opt_real_vec(riesz_rep, "riesz_rep")?.unwrap_or_default();
    let cluster_ids = extract_opt_cluster_ids(clusters)?;
    let elements = DmlSensitivityElements {
        sigma2: validate_scalar_f64(sigma2, "sigma2")?,
        nu2: validate_scalar_f64(nu2, "nu2")?,
        psi_sigma2: ps2_s.to_vec(),
        psi_nu2: pn2_s.to_vec(),
        riesz_rep: riesz,
    };
    let cfg = DmlSensitivityConfig {
        cf_y: validate_scalar_f64(cf_y, "cf_y")?,
        cf_d: validate_scalar_f64(cf_d, "cf_d")?,
        rho: validate_scalar_f64(rho, "rho")?,
        alpha: level_to_alpha(level)?,
        null_hypothesis: validate_scalar_f64(null_hypothesis, "null_hypothesis")?,
        clusters: cluster_ids,
    };
    let sr = dml_sensitivity_bounds(theta_v, psi_s, psi_a_s, &elements, &cfg).map_err(so_err)?;
    dml_sensitivity_result_to_r(sr)
}

#[savvy]
fn rs_causal_multiplier_bootstrap(
    estimates: RealSexp,
    psi: RealSexp,
    psi_a: RealSexp,
    n_boot: i32,
    method: &str,
    level: f64,
    seed: i32,
) -> savvy::Result<Sexp> {
    let est_s = validate_finite_real_slice("estimates", estimates.as_slice())?;
    let psi_ref = real_matrix_as_mat_ref(&psi, "psi")?;
    let psi_a_ref = real_matrix_as_mat_ref(&psi_a, "psi_a")?;
    let psi_vecs = mat_cols_to_vecs(psi_ref);
    let psi_a_vecs = mat_cols_to_vecs(psi_a_ref);
    let boot_method = parse_multiplier_boot_method(method)?;
    let alpha = level_to_alpha(level)?;
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let names = extract_matrix_colnames(&psi, psi_ref.ncols());
    let mb = multiplier_bootstrap(
        est_s,
        &psi_vecs,
        &psi_a_vecs,
        nb,
        boot_method,
        alpha,
        seed_u,
    )
    .map_err(so_err)?;
    multiplier_bootstrap_to_r(mb, names.as_deref())
}

// ============================================================================
// EconML CATE Learners: SparseLinearDml, NonParamDml, CausalForestDml,
// DrLearner, SLearner, TLearner, XLearner, RLearner
// ============================================================================

#[savvy]
struct SparseLinearDmlHandle {
    model: SparseLinearDml,
    terms: Vec<String>,
}

#[savvy]
impl SparseLinearDmlHandle {
    fn fit(
        y: RealSexp,
        treat: RealSexp,
        x_het: RealSexp,
        model_y: &str,
        model_t: &str,
        n_folds: i32,
        fit_intercept: bool,
        debiased_folds: i32,
        level: f64,
        seed: i32,
        w_controls: Option<RealSexp>,
        lambda_init: Option<f64>,
        lambda_nodewise: Option<f64>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x_het, "x_het")?;
        let w_ref = match &w_controls {
            Some(wm) => Some(real_matrix_as_mat_ref(wm, "w_controls")?),
            None => None,
        };
        let lam_init = match lambda_init {
            None => None,
            Some(v) => Some(validate_scalar_f64(v, "lambda_init")?),
        };
        let lam_nw = match lambda_nodewise {
            None => None,
            Some(v) => Some(validate_scalar_f64(v, "lambda_nodewise")?),
        };
        let seed_u = validate_seed(seed)?;
        let my = parse_regressor_factory(model_y, seed_u)?;
        let mt = parse_regressor_factory(model_t, seed_u.wrapping_add(1))?;
        let alpha = level_to_alpha(level)?;
        let cfg = SparseLinearDmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            fit_intercept,
            debiased_config: DebiasedLassoConfig {
                fit_intercept,
                lambda_init: lam_init,
                lambda_nodewise: lam_nw,
                n_folds: validate_positive_usize(debiased_folds, "debiased_folds")?,
                seed: seed_u,
                alpha,
            },
            seed: seed_u,
        };
        let model = SparseLinearDml::fit(y_s, t_s, x_ref, w_ref, my.as_ref(), mt.as_ref(), &cfg)
            .map_err(so_err)?;
        let mut terms = Vec::new();
        if fit_intercept {
            terms.push("(Intercept)".to_owned());
        }
        let het_names = extract_matrix_colnames(&x_het, x_ref.ncols())
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("x{j}")).collect());
        terms.extend(het_names);
        Ok(Self { model, terms })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        let mut vals = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            vals.push(self.model.intercept);
        }
        vals.extend_from_slice(&self.model.coef);
        named_real_vec(&vals, &self.terms)
    }

    fn lasso_coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.model.lasso_coef, &self.terms)
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(
            self.model.vcov.as_ref(),
            Some(&self.terms),
            Some(&self.terms),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let mut est = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            est.push(self.model.intercept);
        }
        est.extend_from_slice(&self.model.coef);
        let stats: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| if se > 0.0 { b / se } else { f64::NAN })
            .collect();
        let lower: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(0, "term", OwnedStringSexp::try_from_slice(&self.terms)?)?;
        out.set_name_and_value(1, "estimate", OwnedRealSexp::try_from_slice(&est)?)?;
        out.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_slice(&self.model.std_errors)?,
        )?;
        out.set_name_and_value(3, "statistic", OwnedRealSexp::try_from_slice(&stats)?)?;
        out.set_name_and_value(
            4,
            "p_value",
            OwnedRealSexp::try_from_slice(&self.model.p_values)?,
        )?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(
            7,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar("DebiasedLasso")?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let crit = norm_isf(0.5 * alpha);
        let mut est = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            est.push(self.model.intercept);
        }
        est.extend_from_slice(&self.model.coef);
        let lower: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&self.terms, &lower, &upper, level)
    }

    fn predict_effect(&self, x_new: RealSexp, se_fit: bool, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        if !se_fit {
            let eff = self.model.effect(x_ref).map_err(so_err)?;
            return Ok(OwnedRealSexp::try_from_slice(&eff)?.into());
        }
        let alpha = level_to_alpha(level)?;
        let pred = self.model.effect_interval(x_ref, alpha).map_err(so_err)?;
        let lower: Vec<f64> = pred.conf_int.iter().map(|ci| ci.lower).collect();
        let upper: Vec<f64> = pred.conf_int.iter().map(|ci| ci.upper).collect();
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "estimate",
            OwnedRealSexp::try_from_slice(&pred.estimates)?,
        )?;
        out.set_name_and_value(
            1,
            "std_error",
            OwnedRealSexp::try_from_slice(&pred.std_errors)?,
        )?;
        out.set_name_and_value(2, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(3, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        Ok(out.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let (ate, ate_se, ate_ci) = self.model.ate_interval(0.05).map_err(so_err)?;
        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "method",
            OwnedStringSexp::try_from_scalar("sparse_linear_dml")?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs))?,
        )?;
        out.set_name_and_value(2, "ate", OwnedRealSexp::try_from_scalar(ate)?)?;
        out.set_name_and_value(3, "ate_se", OwnedRealSexp::try_from_scalar(ate_se)?)?;
        out.set_name_and_value(
            4,
            "ate_ci_low",
            OwnedRealSexp::try_from_scalar(ate_ci.lower)?,
        )?;
        out.set_name_and_value(
            5,
            "ate_ci_high",
            OwnedRealSexp::try_from_scalar(ate_ci.upper)?,
        )?;
        out.set_name_and_value(
            6,
            "y_tilde",
            OwnedRealSexp::try_from_slice(&self.model.y_tilde)?,
        )?;
        out.set_name_and_value(
            7,
            "t_tilde",
            OwnedRealSexp::try_from_slice(&self.model.t_tilde)?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        let mut est = Vec::with_capacity(self.terms.len());
        if self.model.fit_intercept {
            est.push(self.model.intercept);
        }
        est.extend_from_slice(&self.model.coef);
        let stats: Vec<f64> = est
            .iter()
            .zip(self.model.std_errors.iter())
            .map(|(&b, &se)| if se > 0.0 { b / se } else { f64::NAN })
            .collect();
        let txt = format_causal_summary(
            "SparseLinearDML CATE",
            self.model.n_obs,
            &self.terms,
            &est,
            &self.model.std_errors,
            &stats,
            &self.model.p_values,
            &[format!("ATE = {:.6}", self.model.ate())],
        );
        Ok(OwnedStringSexp::try_from_scalar(&txt)?.into())
    }
}

#[savvy]
struct NonParamDmlHandle {
    model: NonParamDml,
}

#[savvy]
impl NonParamDmlHandle {
    fn fit(
        y: RealSexp,
        treat: RealSexp,
        x_het: RealSexp,
        model_y: &str,
        model_t: &str,
        model_final: &str,
        n_folds: i32,
        min_t_tilde_tol: f64,
        seed: i32,
        w_controls: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x_het, "x_het")?;
        let w_ref = match &w_controls {
            Some(wm) => Some(real_matrix_as_mat_ref(wm, "w_controls")?),
            None => None,
        };
        let seed_u = validate_seed(seed)?;
        let my = parse_regressor_factory(model_y, seed_u)?;
        let mt = parse_regressor_factory(model_t, seed_u.wrapping_add(1))?;
        let mf = parse_regressor_factory(model_final, seed_u.wrapping_add(2))?;
        let cfg = NonParamDmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            min_t_tilde_tol: validate_scalar_f64(min_t_tilde_tol, "min_t_tilde_tol")?,
            seed: seed_u,
        };
        let model = NonParamDml::fit(
            y_s,
            t_s,
            x_ref,
            w_ref,
            my.as_ref(),
            mt.as_ref(),
            mf.as_ref(),
            &cfg,
        )
        .map_err(so_err)?;
        Ok(Self { model })
    }

    fn effect(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let eff = self.model.effect(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&eff)?.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "ate", OwnedRealSexp::try_from_scalar(self.model.ate())?)?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs()))?,
        )?;
        out.set_name_and_value(
            2,
            "n_used",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_used()))?,
        )?;
        out.set_name_and_value(
            3,
            "y_tilde",
            OwnedRealSexp::try_from_slice(self.model.y_tilde())?,
        )?;
        out.set_name_and_value(
            4,
            "t_tilde",
            OwnedRealSexp::try_from_slice(self.model.t_tilde())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct CausalForestDmlHandle {
    model: CausalForestDml,
}

#[savvy]
impl CausalForestDmlHandle {
    fn fit(
        y: RealSexp,
        treat: RealSexp,
        x_het: RealSexp,
        model_y: &str,
        model_t: &str,
        n_folds: i32,
        n_trees: i32,
        sample_fraction: f64,
        honesty: bool,
        honesty_fraction: f64,
        min_node_size: i32,
        max_depth: i32,
        alpha_imbalance: f64,
        num_groups: i32,
        seed: i32,
        w_controls: Option<RealSexp>,
        mtry: Option<i32>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x_het, "x_het")?;
        let w_ref = match &w_controls {
            Some(wm) => Some(real_matrix_as_mat_ref(wm, "w_controls")?),
            None => None,
        };
        let mtry_opt = match mtry {
            None => None,
            Some(v) => Some(validate_positive_usize(v, "mtry")?),
        };
        let seed_u = validate_seed(seed)?;
        let my = parse_regressor_factory(model_y, seed_u)?;
        let mt = parse_regressor_factory(model_t, seed_u.wrapping_add(1))?;
        let grf_config = GrfConfig {
            n_trees: validate_positive_usize(n_trees, "n_trees")?,
            sample_fraction: validate_scalar_f64(sample_fraction, "sample_fraction")?,
            honesty,
            honesty_fraction: validate_scalar_f64(honesty_fraction, "honesty_fraction")?,
            min_node_size: validate_positive_usize(min_node_size, "min_node_size")?,
            max_depth: validate_positive_usize(max_depth, "max_depth")?,
            mtry: mtry_opt,
            alpha_imbalance: validate_scalar_f64(alpha_imbalance, "alpha_imbalance")?,
            num_groups: validate_nonneg_usize(num_groups, "num_groups")?,
            seed: seed_u.wrapping_add(2),
        };
        let cfg = CausalForestDmlConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            grf_config,
            seed: seed_u,
        };
        let model = CausalForestDml::fit(y_s, t_s, x_ref, w_ref, my.as_ref(), mt.as_ref(), &cfg)
            .map_err(so_err)?;
        Ok(Self { model })
    }

    fn effect(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let eff = self.model.effect(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&eff)?.into())
    }

    fn effect_interval(&self, x_new: RealSexp, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let alpha = level_to_alpha(level)?;
        let pred = self.model.effect_interval(x_ref, alpha).map_err(so_err)?;
        let lower: Vec<f64> = pred.conf_int.iter().map(|ci| ci.lower).collect();
        let upper: Vec<f64> = pred.conf_int.iter().map(|ci| ci.upper).collect();
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "estimate",
            OwnedRealSexp::try_from_slice(&pred.estimates)?,
        )?;
        out.set_name_and_value(
            1,
            "std_error",
            OwnedRealSexp::try_from_slice(&pred.std_errors)?,
        )?;
        out.set_name_and_value(2, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(3, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        Ok(out.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(0, "ate", OwnedRealSexp::try_from_scalar(self.model.ate())?)?;
        out.set_name_and_value(
            1,
            "variable_importances",
            OwnedRealSexp::try_from_slice(self.model.variable_importances())?,
        )?;
        out.set_name_and_value(
            2,
            "y_tilde",
            OwnedRealSexp::try_from_slice(self.model.y_tilde())?,
        )?;
        out.set_name_and_value(
            3,
            "t_tilde",
            OwnedRealSexp::try_from_slice(self.model.t_tilde())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct DrLearnerHandle {
    model: DrLearner,
}

#[savvy]
impl DrLearnerHandle {
    fn fit(
        y: RealSexp,
        treat: Sexp,
        x_het: RealSexp,
        model_y: &str,
        model_t: &str,
        final_model: &str,
        n_folds: i32,
        propensity_clip: f64,
        fit_intercept: bool,
        vcov: &str,
        n_trees: i32,
        min_node_size: i32,
        max_depth: i32,
        level: f64,
        seed: i32,
        w_controls: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x_het, "x_het")?;
        let w_ref = match &w_controls {
            Some(wm) => Some(real_matrix_as_mat_ref(wm, "w_controls")?),
            None => None,
        };
        let seed_u = validate_seed(seed)?;
        let my = parse_regressor_factory(model_y, seed_u)?;
        let mt = parse_classifier_factory(model_t, seed_u.wrapping_add(1))?;
        let cfg = DrLearnerConfig {
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            propensity_clip: validate_scalar_f64(propensity_clip, "propensity_clip")?,
            alpha: level_to_alpha(level)?,
            seed: seed_u,
        };
        let fm_lower = final_model.to_ascii_lowercase();
        let model = match fm_lower.as_str() {
            "linear" => {
                let vk = parse_vcov_kind(vcov, None, 0)?;
                let kind = DrFinalKind::Linear {
                    fit_intercept,
                    vcov_kind: vk,
                };
                DrLearner::fit(
                    y_s,
                    &t_v,
                    x_ref,
                    w_ref,
                    my.as_ref(),
                    mt.as_ref(),
                    kind,
                    &cfg,
                )
                .map_err(so_err)?
            }
            "forest" | "grf" | "grf_forest" => {
                let grf_cfg = GrfConfig {
                    n_trees: validate_positive_usize(n_trees, "n_trees")?,
                    min_node_size: validate_positive_usize(min_node_size, "min_node_size")?,
                    max_depth: validate_positive_usize(max_depth, "max_depth")?,
                    seed: seed_u.wrapping_add(2),
                    ..GrfConfig::default()
                };
                let kind = DrFinalKind::Forest(grf_cfg);
                DrLearner::fit(
                    y_s,
                    &t_v,
                    x_ref,
                    w_ref,
                    my.as_ref(),
                    mt.as_ref(),
                    kind,
                    &cfg,
                )
                .map_err(so_err)?
            }
            other => {
                let reg_name = if other == "nonparam" { "ridge" } else { other };
                let mf = parse_regressor_factory(reg_name, seed_u.wrapping_add(2))?;
                let kind = DrFinalKind::NonParam(mf.as_ref());
                DrLearner::fit(
                    y_s,
                    &t_v,
                    x_ref,
                    w_ref,
                    my.as_ref(),
                    mt.as_ref(),
                    kind,
                    &cfg,
                )
                .map_err(so_err)?
            }
        };
        Ok(Self { model })
    }

    fn effect(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let eff = self.model.effect(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&eff)?.into())
    }

    fn effect_interval(&self, x_new: RealSexp, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let alpha = level_to_alpha(level)?;
        let pred = self.model.effect_interval(x_ref, alpha).map_err(so_err)?;
        let lower: Vec<f64> = pred.conf_int.iter().map(|ci| ci.lower).collect();
        let upper: Vec<f64> = pred.conf_int.iter().map(|ci| ci.upper).collect();
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "estimate",
            OwnedRealSexp::try_from_slice(&pred.estimates)?,
        )?;
        out.set_name_and_value(
            1,
            "std_error",
            OwnedRealSexp::try_from_slice(&pred.std_errors)?,
        )?;
        out.set_name_and_value(2, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(3, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        Ok(out.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(0, "ate", OwnedRealSexp::try_from_scalar(self.model.ate())?)?;
        out.set_name_and_value(
            1,
            "ate_se",
            OwnedRealSexp::try_from_scalar(self.model.ate_se())?,
        )?;
        out.set_name_and_value(
            2,
            "dr_scores",
            OwnedRealSexp::try_from_slice(self.model.dr_scores())?,
        )?;
        out.set_name_and_value(
            3,
            "propensity_scores",
            OwnedRealSexp::try_from_slice(self.model.propensity_scores())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct SLearnerHandle {
    model: SLearner,
}

#[savvy]
impl SLearnerHandle {
    fn fit(
        y: RealSexp,
        treat: Sexp,
        x: RealSexp,
        model_overall: &str,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let fac = parse_regressor_factory(model_overall, seed_u)?;
        let model = SLearner::fit(y_s, &t_v, x_ref, fac.as_ref(), seed_u).map_err(so_err)?;
        Ok(Self { model })
    }

    fn effect(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let eff = self.model.effect(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&eff)?.into())
    }

    fn ate(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.model.ate())?.into())
    }
}

#[savvy]
struct TLearnerHandle {
    model: TLearner,
}

#[savvy]
impl TLearnerHandle {
    fn fit(
        y: RealSexp,
        treat: Sexp,
        x: RealSexp,
        model_0: &str,
        model_1: &str,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let m0 = parse_regressor_factory(model_0, seed_u)?;
        let m1 = parse_regressor_factory(model_1, seed_u.wrapping_add(1))?;
        let model =
            TLearner::fit(y_s, &t_v, x_ref, m0.as_ref(), m1.as_ref(), seed_u).map_err(so_err)?;
        Ok(Self { model })
    }

    fn effect(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let eff = self.model.effect(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&eff)?.into())
    }

    fn ate(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.model.ate())?.into())
    }
}

#[savvy]
struct XLearnerHandle {
    model: XLearner,
}

#[savvy]
impl XLearnerHandle {
    fn fit(
        y: RealSexp,
        treat: Sexp,
        x: RealSexp,
        model_0: &str,
        model_1: &str,
        cate_0: &str,
        cate_1: &str,
        propensity_model: &str,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_v = validate_binary_f64_sexp(treat, "treat")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let seed_u = validate_seed(seed)?;
        let m0 = parse_regressor_factory(model_0, seed_u)?;
        let m1 = parse_regressor_factory(model_1, seed_u.wrapping_add(1))?;
        let c0 = parse_regressor_factory(cate_0, seed_u.wrapping_add(2))?;
        let c1 = parse_regressor_factory(cate_1, seed_u.wrapping_add(3))?;
        let prop = parse_classifier_factory(propensity_model, seed_u.wrapping_add(4))?;
        let model = XLearner::fit(
            y_s,
            &t_v,
            x_ref,
            m0.as_ref(),
            m1.as_ref(),
            c0.as_ref(),
            c1.as_ref(),
            prop.as_ref(),
            seed_u,
        )
        .map_err(so_err)?;
        Ok(Self { model })
    }

    fn effect(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let eff = self.model.effect(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&eff)?.into())
    }

    fn ate(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.model.ate())?.into())
    }
}

#[savvy]
struct RLearnerHandle {
    model: RLearner,
}

#[savvy]
impl RLearnerHandle {
    fn fit(
        y: RealSexp,
        treat: RealSexp,
        x: RealSexp,
        model_y: &str,
        model_t: &str,
        model_tau: &str,
        n_folds: i32,
        seed: i32,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let nf = validate_positive_usize(n_folds, "n_folds")?;
        let seed_u = validate_seed(seed)?;
        let my = parse_regressor_factory(model_y, seed_u)?;
        let mt = parse_regressor_factory(model_t, seed_u.wrapping_add(1))?;
        let mtau = parse_regressor_factory(model_tau, seed_u.wrapping_add(2))?;
        let model = RLearner::fit(
            y_s,
            t_s,
            x_ref,
            my.as_ref(),
            mt.as_ref(),
            mtau.as_ref(),
            nf,
            seed_u,
        )
        .map_err(so_err)?;
        Ok(Self { model })
    }

    fn effect(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let eff = self.model.effect(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&eff)?.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(3, true)?;
        out.set_name_and_value(0, "ate", OwnedRealSexp::try_from_scalar(self.model.ate())?)?;
        out.set_name_and_value(
            1,
            "y_tilde",
            OwnedRealSexp::try_from_slice(self.model.y_tilde())?,
        )?;
        out.set_name_and_value(
            2,
            "t_tilde",
            OwnedRealSexp::try_from_slice(self.model.t_tilde())?,
        )?;
        Ok(out.into())
    }
}

// ============================================================================
// Heterogeneity Diagnostics (`blp_test`, `gates_test`, `uplift_qini_autoc`)
// and Optimal `PolicyTree`
// ============================================================================

#[savvy]
fn rs_causal_blp_test(
    y_tilde: RealSexp,
    t_tilde: RealSexp,
    cate_hat: RealSexp,
    level: f64,
) -> savvy::Result<Sexp> {
    let yt = validate_finite_real_slice("y_tilde", y_tilde.as_slice())?;
    let tt = validate_finite_real_slice("t_tilde", t_tilde.as_slice())?;
    let ch = validate_finite_real_slice("cate_hat", cate_hat.as_slice())?;
    let alpha = level_to_alpha(level)?;
    let r: BlpTestResult = blp_test(yt, tt, ch, alpha).map_err(so_err)?;
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "ate_coef", OwnedRealSexp::try_from_scalar(r.ate_coef)?)?;
    out.set_name_and_value(1, "ate_se", OwnedRealSexp::try_from_scalar(r.ate_se)?)?;
    out.set_name_and_value(
        2,
        "ate_t_stat",
        OwnedRealSexp::try_from_scalar(r.ate_t_stat)?,
    )?;
    out.set_name_and_value(
        3,
        "ate_p_value",
        OwnedRealSexp::try_from_scalar(r.ate_p_value)?,
    )?;
    out.set_name_and_value(4, "ate_conf_int", conf_int_to_r(r.ate_conf_int)?)?;
    out.set_name_and_value(5, "het_coef", OwnedRealSexp::try_from_scalar(r.het_coef)?)?;
    out.set_name_and_value(6, "het_se", OwnedRealSexp::try_from_scalar(r.het_se)?)?;
    out.set_name_and_value(
        7,
        "het_t_stat",
        OwnedRealSexp::try_from_scalar(r.het_t_stat)?,
    )?;
    out.set_name_and_value(
        8,
        "het_p_value",
        OwnedRealSexp::try_from_scalar(r.het_p_value)?,
    )?;
    out.set_name_and_value(9, "het_conf_int", conf_int_to_r(r.het_conf_int)?)?;
    out.set_name_and_value(
        10,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(r.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_causal_gates_test(
    dr_scores: RealSexp,
    cate_hat: RealSexp,
    n_groups: i32,
    level: f64,
) -> savvy::Result<Sexp> {
    let dr = validate_finite_real_slice("dr_scores", dr_scores.as_slice())?;
    let ch = validate_finite_real_slice("cate_hat", cate_hat.as_slice())?;
    let ng = validate_positive_usize(n_groups, "n_groups")?;
    let alpha = level_to_alpha(level)?;
    let r: GatesTestResult = gates_test(dr, ch, ng, alpha).map_err(so_err)?;
    let g_names: Vec<String> = (1..=r.group_ates.len()).map(|j| format!("G{j}")).collect();
    let g_sizes: Vec<i32> = r.group_sizes.iter().map(|&sz| usize_to_i32(sz)).collect();
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "group_ates", named_real_vec(&r.group_ates, &g_names)?)?;
    out.set_name_and_value(1, "group_ses", named_real_vec(&r.group_ses, &g_names)?)?;
    out.set_name_and_value(
        2,
        "group_conf_ints",
        conf_ints_to_r_matrix(&r.group_conf_ints, Some(&g_names))?,
    )?;
    out.set_name_and_value(
        3,
        "group_sizes",
        OwnedIntegerSexp::try_from_slice(&g_sizes)?,
    )?;
    out.set_name_and_value(
        4,
        "top_minus_bottom",
        OwnedRealSexp::try_from_scalar(r.top_minus_bottom)?,
    )?;
    out.set_name_and_value(
        5,
        "top_minus_bottom_se",
        OwnedRealSexp::try_from_scalar(r.top_minus_bottom_se)?,
    )?;
    out.set_name_and_value(
        6,
        "top_minus_bottom_p_value",
        OwnedRealSexp::try_from_scalar(r.top_minus_bottom_p_value)?,
    )?;
    out.set_name_and_value(
        7,
        "top_minus_bottom_conf_int",
        conf_int_to_r(r.top_minus_bottom_conf_int)?,
    )?;
    out.set_name_and_value(
        8,
        "omnibus_wald_stat",
        OwnedRealSexp::try_from_scalar(r.omnibus_wald_stat)?,
    )?;
    out.set_name_and_value(
        9,
        "omnibus_p_value",
        OwnedRealSexp::try_from_scalar(r.omnibus_p_value)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_causal_uplift_qini_autoc(
    dr_scores: RealSexp,
    cate_hat: RealSexp,
    level: f64,
) -> savvy::Result<Sexp> {
    let dr = validate_finite_real_slice("dr_scores", dr_scores.as_slice())?;
    let ch = validate_finite_real_slice("cate_hat", cate_hat.as_slice())?;
    let alpha = level_to_alpha(level)?;
    let r: UpliftRateResult = uplift_qini_autoc(dr, ch, alpha).map_err(so_err)?;
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "autoc", OwnedRealSexp::try_from_scalar(r.autoc)?)?;
    out.set_name_and_value(1, "autoc_se", OwnedRealSexp::try_from_scalar(r.autoc_se)?)?;
    out.set_name_and_value(
        2,
        "autoc_z_stat",
        OwnedRealSexp::try_from_scalar(r.autoc_z_stat)?,
    )?;
    out.set_name_and_value(
        3,
        "autoc_p_value",
        OwnedRealSexp::try_from_scalar(r.autoc_p_value)?,
    )?;
    out.set_name_and_value(4, "autoc_conf_int", conf_int_to_r(r.autoc_conf_int)?)?;
    out.set_name_and_value(5, "qini_auc", OwnedRealSexp::try_from_scalar(r.qini_auc)?)?;
    out.set_name_and_value(
        6,
        "uplift_auc",
        OwnedRealSexp::try_from_scalar(r.uplift_auc)?,
    )?;
    out.set_name_and_value(7, "fractions", OwnedRealSexp::try_from_slice(&r.fractions)?)?;
    out.set_name_and_value(
        8,
        "uplift_curve",
        OwnedRealSexp::try_from_slice(&r.uplift_curve)?,
    )?;
    out.set_name_and_value(
        9,
        "qini_curve",
        OwnedRealSexp::try_from_slice(&r.qini_curve)?,
    )?;
    out.set_name_and_value(
        10,
        "toc_curve",
        OwnedRealSexp::try_from_slice(&r.toc_curve)?,
    )?;
    Ok(out.into())
}

fn policy_node_to_r(node: &PolicyNode) -> savvy::Result<Sexp> {
    match node {
        PolicyNode::Leaf {
            action,
            n_samples,
            sum_gamma,
        } => {
            let mut out = OwnedListSexp::new(4, true)?;
            out.set_name_and_value(0, "type", OwnedStringSexp::try_from_scalar("leaf")?)?;
            out.set_name_and_value(
                1,
                "action",
                OwnedIntegerSexp::try_from_scalar(i32::from(*action))?,
            )?;
            out.set_name_and_value(
                2,
                "n_samples",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(*n_samples))?,
            )?;
            out.set_name_and_value(3, "sum_gamma", OwnedRealSexp::try_from_scalar(*sum_gamma)?)?;
            Ok(out.into())
        }
        PolicyNode::Split {
            feature,
            threshold,
            left,
            right,
        } => {
            let mut out = OwnedListSexp::new(5, true)?;
            out.set_name_and_value(0, "type", OwnedStringSexp::try_from_scalar("split")?)?;
            out.set_name_and_value(
                1,
                "feature",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(*feature + 1))?,
            )?;
            out.set_name_and_value(2, "threshold", OwnedRealSexp::try_from_scalar(*threshold)?)?;
            out.set_name_and_value(3, "left", policy_node_to_r(left)?)?;
            out.set_name_and_value(4, "right", policy_node_to_r(right)?)?;
            Ok(out.into())
        }
    }
}

fn policy_eval_to_r(ev: PolicyEvaluation) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "policy_value",
        OwnedRealSexp::try_from_scalar(ev.policy_value)?,
    )?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(ev.std_error)?,
    )?;
    out.set_name_and_value(2, "conf_int", conf_int_to_r(ev.conf_int)?)?;
    out.set_name_and_value(
        3,
        "treat_fraction",
        OwnedRealSexp::try_from_scalar(ev.treat_fraction)?,
    )?;
    out.set_name_and_value(
        4,
        "always_treat_value",
        OwnedRealSexp::try_from_scalar(ev.always_treat_value)?,
    )?;
    out.set_name_and_value(
        5,
        "never_treat_value",
        OwnedRealSexp::try_from_scalar(ev.never_treat_value)?,
    )?;
    out.set_name_and_value(
        6,
        "gain_over_always_treat",
        OwnedRealSexp::try_from_scalar(ev.gain_over_always_treat)?,
    )?;
    out.set_name_and_value(
        7,
        "gain_over_always_treat_se",
        OwnedRealSexp::try_from_scalar(ev.gain_over_always_treat_se)?,
    )?;
    out.set_name_and_value(
        8,
        "gain_over_always_treat_p_value",
        OwnedRealSexp::try_from_scalar(ev.gain_over_always_treat_p_value)?,
    )?;
    out.set_name_and_value(
        9,
        "gain_over_never_treat_p_value",
        OwnedRealSexp::try_from_scalar(ev.gain_over_never_treat_p_value)?,
    )?;
    Ok(out.into())
}

#[savvy]
struct PolicyTreeHandle {
    model: PolicyTree,
}

#[savvy]
impl PolicyTreeHandle {
    fn fit(
        x: RealSexp,
        dr_scores: RealSexp,
        max_depth: i32,
        min_leaf_size: i32,
        max_thresholds: Option<i32>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let dr = validate_finite_real_slice("dr_scores", dr_scores.as_slice())?;
        let md = validate_positive_usize(max_depth, "max_depth")?;
        let mls = validate_positive_usize(min_leaf_size, "min_leaf_size")?;
        let model = match max_thresholds {
            None => PolicyTree::fit(x_ref, dr, md, mls).map_err(so_err)?,
            Some(mt) => {
                let mt_u = validate_positive_usize(mt, "max_thresholds")?;
                PolicyTree::fit_with_max_thresholds(x_ref, dr, md, mls, mt_u).map_err(so_err)?
            }
        };
        Ok(Self { model })
    }

    fn predict_action(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let actions = self.model.predict_action(x_ref).map_err(so_err)?;
        let as_i32: Vec<i32> = actions.into_iter().map(i32::from).collect();
        Ok(OwnedIntegerSexp::try_from_slice(&as_i32)?.into())
    }

    fn evaluate(
        &self,
        x_eval: RealSexp,
        dr_scores_eval: RealSexp,
        level: f64,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_eval, "x_eval")?;
        let dr = validate_finite_real_slice("dr_scores_eval", dr_scores_eval.as_slice())?;
        let alpha = level_to_alpha(level)?;
        let ev = self
            .model
            .evaluate_policy(x_ref, dr, alpha)
            .map_err(so_err)?;
        policy_eval_to_r(ev)
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "in_sample_value",
            OwnedRealSexp::try_from_scalar(self.model.in_sample_value())?,
        )?;
        out.set_name_and_value(
            1,
            "always_treat_value",
            OwnedRealSexp::try_from_scalar(self.model.always_treat_value())?,
        )?;
        out.set_name_and_value(
            2,
            "depth",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.depth()))?,
        )?;
        out.set_name_and_value(
            3,
            "max_depth",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.max_depth()))?,
        )?;
        out.set_name_and_value(
            4,
            "min_leaf_size",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.min_leaf_size()))?,
        )?;
        out.set_name_and_value(5, "tree", policy_node_to_r(self.model.root())?)?;
        Ok(out.into())
    }
}

// ============================================================================
// DoWhy-Style Refuters, E-Value, and Cinelli-Hazlett OVB Sensitivity
// ============================================================================

#[derive(Clone, Copy)]
enum BuiltinRefuterEstimator {
    Ols,
    DmlPlr,
    DmlIrm,
    Ipw,
    Aipw,
    Tmle,
    Psm,
}

fn parse_refuter_estimator(name: &str) -> savvy::Result<BuiltinRefuterEstimator> {
    match name.to_ascii_lowercase().as_str() {
        "ols" | "lm" => Ok(BuiltinRefuterEstimator::Ols),
        "dml_plr" | "plr" => Ok(BuiltinRefuterEstimator::DmlPlr),
        "dml_irm" | "irm" => Ok(BuiltinRefuterEstimator::DmlIrm),
        "ipw" => Ok(BuiltinRefuterEstimator::Ipw),
        "aipw" | "dr" => Ok(BuiltinRefuterEstimator::Aipw),
        "tmle" => Ok(BuiltinRefuterEstimator::Tmle),
        "psm" | "matching" => Ok(BuiltinRefuterEstimator::Psm),
        other => Err(savvy::Error::new(format!(
            "invalid refuter estimator `{other}` (expected 'ols', 'dml_plr', 'dml_irm', 'ipw', 'aipw', 'tmle', or 'psm')"
        ))),
    }
}

type RefuterEstimatorFn =
    Box<dyn Fn(&[f64], &[f64], MatRef<'_, f64>) -> SoResult<f64> + Send + Sync>;

fn build_refuter_closure(
    estimator: &str,
    ml_l: &str,
    ml_m: &str,
    n_folds: i32,
    seed: u64,
) -> savvy::Result<RefuterEstimatorFn> {
    let kind = parse_refuter_estimator(estimator)?;
    let nf = validate_positive_usize(n_folds, "n_folds")?;
    // Validate learner names upfront before launching parallel Rayon draws.
    match kind {
        BuiltinRefuterEstimator::Ols | BuiltinRefuterEstimator::Psm => {}
        BuiltinRefuterEstimator::DmlPlr => {
            let _ = parse_regressor_factory(ml_l, seed)?;
            let _ = parse_regressor_factory(ml_m, seed.wrapping_add(1))?;
        }
        BuiltinRefuterEstimator::Ipw => {
            let _ = parse_classifier_factory(ml_m, seed)?;
        }
        BuiltinRefuterEstimator::DmlIrm
        | BuiltinRefuterEstimator::Aipw
        | BuiltinRefuterEstimator::Tmle => {
            let _ = parse_regressor_factory(ml_l, seed)?;
            let _ = parse_classifier_factory(ml_m, seed.wrapping_add(1))?;
        }
    }
    let ml_l_owned = ml_l.to_owned();
    let ml_m_owned = ml_m.to_owned();

    Ok(Box::new(
        move |y: &[f64], d: &[f64], x: MatRef<'_, f64>| -> SoResult<f64> {
            match kind {
                BuiltinRefuterEstimator::Ols => {
                    let n = y.len();
                    let p = x.ncols();
                    let design = Mat::from_fn(n, 2 + p, |i, j| {
                        if j == 0 {
                            1.0
                        } else if j == 1 {
                            d[i]
                        } else {
                            x[(i, j - 2)]
                        }
                    });
                    let qr = ColPivQrSolver::factor(design.as_ref(), None)?;
                    let beta = col_to_vec(qr.solve_ls(col_ref_from_slice(y))?.as_ref());
                    beta.get(1).copied().ok_or_else(|| {
                        SoError::InvalidInput(
                            "OLS refuter design missing treatment coefficient".to_owned(),
                        )
                    })
                }
                BuiltinRefuterEstimator::DmlPlr => {
                    let l_fac = parse_regressor_factory(&ml_l_owned, seed)
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let m_fac = parse_regressor_factory(&ml_m_owned, seed.wrapping_add(1))
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let cfg = DmlConfig {
                        n_folds: nf,
                        seed,
                        ..DmlConfig::default()
                    };
                    let res = DmlPlr::fit_single(
                        y,
                        d,
                        x,
                        l_fac.as_ref(),
                        m_fac.as_ref(),
                        PlrScore::PartiallingOut,
                        &cfg,
                    )?;
                    Ok(res.estimate())
                }
                BuiltinRefuterEstimator::DmlIrm => {
                    let g_fac = parse_regressor_factory(&ml_l_owned, seed)
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let m_fac = parse_classifier_factory(&ml_m_owned, seed.wrapping_add(1))
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let cfg = DmlConfig {
                        n_folds: nf,
                        seed,
                        ..DmlConfig::default()
                    };
                    let res =
                        DmlIrm::fit(y, d, x, g_fac.as_ref(), m_fac.as_ref(), IrmScore::Ate, &cfg)?;
                    Ok(res.estimate())
                }
                BuiltinRefuterEstimator::Ipw => {
                    let p_fac = parse_classifier_factory(&ml_m_owned, seed)
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let cfg = IpwConfig {
                        n_folds: nf,
                        seed,
                        ..IpwConfig::default()
                    };
                    let res = IpwEstimator::fit(y, d, x, p_fac.as_ref(), &cfg)?;
                    Ok(res.estimate)
                }
                BuiltinRefuterEstimator::Aipw => {
                    let o_fac = parse_regressor_factory(&ml_l_owned, seed)
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let p_fac = parse_classifier_factory(&ml_m_owned, seed.wrapping_add(1))
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let cfg = AipwConfig {
                        n_folds: nf,
                        seed,
                        ..AipwConfig::default()
                    };
                    let res = AipwEstimator::fit(y, d, x, o_fac.as_ref(), p_fac.as_ref(), &cfg)?;
                    Ok(res.estimate)
                }
                BuiltinRefuterEstimator::Tmle => {
                    let o_fac = parse_regressor_factory(&ml_l_owned, seed)
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let p_fac = parse_classifier_factory(&ml_m_owned, seed.wrapping_add(1))
                        .map_err(|e| SoError::InvalidInput(e.to_string()))?;
                    let cfg = TmleConfig {
                        n_folds: nf,
                        seed,
                        ..TmleConfig::default()
                    };
                    let res = TmleEstimator::fit(y, d, x, o_fac.as_ref(), p_fac.as_ref(), &cfg)?;
                    Ok(res.estimate)
                }
                BuiltinRefuterEstimator::Psm => {
                    let cfg = MatchingConfig::default();
                    let res = MatchingEstimator::fit(y, d, x, &cfg)?;
                    Ok(res.estimate)
                }
            }
        },
    ))
}

fn refutation_result_to_r(res: RefutationResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "method", OwnedStringSexp::try_from_scalar(&res.method)?)?;
    out.set_name_and_value(
        1,
        "original_estimate",
        OwnedRealSexp::try_from_scalar(res.original_estimate)?,
    )?;
    out.set_name_and_value(
        2,
        "refuted_estimate",
        OwnedRealSexp::try_from_scalar(res.refuted_estimate)?,
    )?;
    out.set_name_and_value(
        3,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(5, "passed", scalar_bool(res.passed)?)?;
    out.set_name_and_value(
        6,
        "n_sims",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_sims))?,
    )?;
    out.set_name_and_value(
        7,
        "simulated_estimates",
        OwnedRealSexp::try_from_slice(&res.simulated_estimates)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_causal_placebo_treatment_refuter(
    y: RealSexp,
    treat: RealSexp,
    x: RealSexp,
    estimator: &str,
    n_sims: i32,
    level: f64,
    seed: i32,
    ml_l: &str,
    ml_m: &str,
    n_folds: i32,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let ns = validate_positive_usize(n_sims, "n_sims")?;
    let alpha = level_to_alpha(level)?;
    let seed_u = validate_seed(seed)?;
    let est = build_refuter_closure(estimator, ml_l, ml_m, n_folds, seed_u)?;
    let res = placebo_treatment_refuter(y_s, t_s, x_ref, est, ns, alpha, seed_u).map_err(so_err)?;
    refutation_result_to_r(res)
}

#[savvy]
fn rs_causal_random_common_cause_refuter(
    y: RealSexp,
    treat: RealSexp,
    x: RealSexp,
    estimator: &str,
    n_sims: i32,
    level: f64,
    seed: i32,
    ml_l: &str,
    ml_m: &str,
    n_folds: i32,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let ns = validate_positive_usize(n_sims, "n_sims")?;
    let alpha = level_to_alpha(level)?;
    let seed_u = validate_seed(seed)?;
    let est = build_refuter_closure(estimator, ml_l, ml_m, n_folds, seed_u)?;
    let res =
        random_common_cause_refuter(y_s, t_s, x_ref, est, ns, alpha, seed_u).map_err(so_err)?;
    refutation_result_to_r(res)
}

#[savvy]
fn rs_causal_data_subset_refuter(
    y: RealSexp,
    treat: RealSexp,
    x: RealSexp,
    estimator: &str,
    subset_fraction: f64,
    n_sims: i32,
    level: f64,
    seed: i32,
    ml_l: &str,
    ml_m: &str,
    n_folds: i32,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let frac = validate_scalar_f64(subset_fraction, "subset_fraction")?;
    let ns = validate_positive_usize(n_sims, "n_sims")?;
    let alpha = level_to_alpha(level)?;
    let seed_u = validate_seed(seed)?;
    let est = build_refuter_closure(estimator, ml_l, ml_m, n_folds, seed_u)?;
    let res = data_subset_refuter(y_s, t_s, x_ref, est, frac, ns, alpha, seed_u).map_err(so_err)?;
    refutation_result_to_r(res)
}

#[savvy]
fn rs_causal_bootstrap_refuter(
    y: RealSexp,
    treat: RealSexp,
    x: RealSexp,
    estimator: &str,
    n_sims: i32,
    level: f64,
    seed: i32,
    ml_l: &str,
    ml_m: &str,
    n_folds: i32,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let ns = validate_positive_usize(n_sims, "n_sims")?;
    let alpha = level_to_alpha(level)?;
    let seed_u = validate_seed(seed)?;
    let est = build_refuter_closure(estimator, ml_l, ml_m, n_folds, seed_u)?;
    let res = bootstrap_refuter(y_s, t_s, x_ref, est, ns, alpha, seed_u).map_err(so_err)?;
    refutation_result_to_r(res)
}

#[savvy]
fn rs_causal_dummy_outcome_refuter(
    y: RealSexp,
    treat: RealSexp,
    x: RealSexp,
    estimator: &str,
    n_sims: i32,
    level: f64,
    seed: i32,
    ml_l: &str,
    ml_m: &str,
    n_folds: i32,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let t_s = validate_finite_real_slice("treat", treat.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let ns = validate_positive_usize(n_sims, "n_sims")?;
    let alpha = level_to_alpha(level)?;
    let seed_u = validate_seed(seed)?;
    let est = build_refuter_closure(estimator, ml_l, ml_m, n_folds, seed_u)?;
    let res = dummy_outcome_refuter(y_s, t_s, x_ref, est, ns, alpha, seed_u).map_err(so_err)?;
    refutation_result_to_r(res)
}

#[savvy]
fn rs_causal_e_value(estimate: f64, scale: &str, ci_bound: Option<f64>) -> savvy::Result<Sexp> {
    let est_v = validate_scalar_f64(estimate, "estimate")?;
    let ci_v = match ci_bound {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "ci_bound")?),
    };
    let sc = parse_e_value_scale(scale)?;
    let res = e_value(est_v, ci_v, sc).map_err(so_err)?;
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "e_value_point",
        OwnedRealSexp::try_from_scalar(res.e_value_point)?,
    )?;
    match res.e_value_ci {
        Some(v) => out.set_name_and_value(1, "e_value_ci", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(1, "e_value_ci", NullSexp)?,
    }
    out.set_name_and_value(
        2,
        "approx_rr",
        OwnedRealSexp::try_from_scalar(res.approx_rr)?,
    )?;
    out.set_name_and_value(
        3,
        "scale",
        OwnedStringSexp::try_from_scalar(e_value_scale_str(res.scale))?,
    )?;
    Ok(out.into())
}

fn cinelli_hazlett_to_r(r: CinelliHazlettResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(16, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(r.estimate)?)?;
    out.set_name_and_value(1, "se", OwnedRealSexp::try_from_scalar(r.se)?)?;
    out.set_name_and_value(2, "df", OwnedRealSexp::try_from_scalar(r.df)?)?;
    out.set_name_and_value(3, "t_stat", OwnedRealSexp::try_from_scalar(r.t_stat)?)?;
    out.set_name_and_value(
        4,
        "partial_r2_yd_x",
        OwnedRealSexp::try_from_scalar(r.partial_r2_yd_x)?,
    )?;
    out.set_name_and_value(5, "rv_q", OwnedRealSexp::try_from_scalar(r.rv_q)?)?;
    out.set_name_and_value(
        6,
        "rv_q_alpha",
        OwnedRealSexp::try_from_scalar(r.rv_q_alpha)?,
    )?;
    out.set_name_and_value(7, "q", OwnedRealSexp::try_from_scalar(r.q)?)?;
    out.set_name_and_value(8, "alpha", OwnedRealSexp::try_from_scalar(r.alpha)?)?;
    out.set_name_and_value(9, "r2_dz", OwnedRealSexp::try_from_scalar(r.r2_dz)?)?;
    out.set_name_and_value(10, "r2_yz_dx", OwnedRealSexp::try_from_scalar(r.r2_yz_dx)?)?;
    out.set_name_and_value(
        11,
        "bias_magnitude",
        OwnedRealSexp::try_from_scalar(r.bias_magnitude)?,
    )?;
    out.set_name_and_value(
        12,
        "adjusted_estimate",
        OwnedRealSexp::try_from_scalar(r.adjusted_estimate)?,
    )?;
    out.set_name_and_value(
        13,
        "adjusted_se",
        OwnedRealSexp::try_from_scalar(r.adjusted_se)?,
    )?;
    out.set_name_and_value(
        14,
        "adjusted_t_stat",
        OwnedRealSexp::try_from_scalar(r.adjusted_t_stat)?,
    )?;
    out.set_name_and_value(
        15,
        "adjusted_p_value",
        OwnedRealSexp::try_from_scalar(r.adjusted_p_value)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_causal_cinelli_hazlett_sensitivity(
    estimate: f64,
    se: f64,
    df: f64,
    r2_dz: f64,
    r2_yz_dx: f64,
    q: f64,
    level: f64,
) -> savvy::Result<Sexp> {
    let est_v = validate_scalar_f64(estimate, "estimate")?;
    let se_v = validate_scalar_f64(se, "se")?;
    let df_v = validate_scalar_f64(df, "df")?;
    let r2_dz_v = validate_scalar_f64(r2_dz, "r2_dz")?;
    let r2_yz_v = validate_scalar_f64(r2_yz_dx, "r2_yz_dx")?;
    let q_v = validate_scalar_f64(q, "q")?;
    let alpha = level_to_alpha(level)?;
    let res = cinelli_hazlett_sensitivity(est_v, se_v, df_v, r2_dz_v, r2_yz_v, q_v, alpha)
        .map_err(so_err)?;
    cinelli_hazlett_to_r(res)
}

#[savvy]
fn rs_causal_benchmark_confounder_from_stats(
    estimate: f64,
    se: f64,
    df: f64,
    r2_dxj: f64,
    r2_yxj_d: f64,
    k_d: f64,
    k_y: f64,
    q: f64,
    level: f64,
) -> savvy::Result<Sexp> {
    let est_v = validate_scalar_f64(estimate, "estimate")?;
    let se_v = validate_scalar_f64(se, "se")?;
    let df_v = validate_scalar_f64(df, "df")?;
    let r2_dxj_v = validate_scalar_f64(r2_dxj, "r2_dxj")?;
    let r2_yxj_v = validate_scalar_f64(r2_yxj_d, "r2_yxj_d")?;
    let kd_v = validate_scalar_f64(k_d, "k_d")?;
    let ky_v = validate_scalar_f64(k_y, "k_y")?;
    let q_v = validate_scalar_f64(q, "q")?;
    let alpha = level_to_alpha(level)?;
    let res: BenchmarkConfounderResult = benchmark_confounder_from_stats(
        est_v, se_v, df_v, r2_dxj_v, r2_yxj_v, kd_v, ky_v, q_v, alpha,
    )
    .map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "r2_dz", OwnedRealSexp::try_from_scalar(res.r2_dz)?)?;
    out.set_name_and_value(1, "r2_yz_dx", OwnedRealSexp::try_from_scalar(res.r2_yz_dx)?)?;
    out.set_name_and_value(2, "k_d", OwnedRealSexp::try_from_scalar(res.k_d)?)?;
    out.set_name_and_value(3, "k_y", OwnedRealSexp::try_from_scalar(res.k_y)?)?;
    out.set_name_and_value(4, "sensitivity", cinelli_hazlett_to_r(res.sensitivity)?)?;
    Ok(out.into())
}
