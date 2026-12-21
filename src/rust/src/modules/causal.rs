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
    savvy, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp,
    RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_causal::{
    AipwConfig, AipwEstimator, CausalEstimand, CausalGraph, DmlConfig, DmlIrm, DmlPlr,
    IdentificationMethod, IdentificationResult, IpwConfig, IpwEstimator, IrmScore, LinearDml,
    LinearDmlConfig, MatchingConfig, MatchingEstimator, MatchingMetric, PlrScore,
};
use so_core::{HacKernel, VcovKind};
use so_learners::LearnerSpec;
use so_linalg::Mat;
use so_panel::{
    CallawaySantAnna, CallawaySantAnnaConfig, ControlGroup, DidAggregation, DidEstMethod,
    FeOlsConfig, FeOlsModel, IvConfig, IvEstimator, IvModel, PanelVcovSpec, RddConfig, RddKernel,
    RddModel, SynthConfig, SyntheticControl,
};
use so_special::norm_isf;

use crate::convert::{
    confint_matrix, level_to_alpha, mat_to_r_matrix, named_real_vec, parse_classifier_factory,
    parse_regressor_factory, scalar_bool, so_err, usize_to_i32,
};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, is_r_na_int, is_r_na_logical,
    real_matrix_as_mat_ref, validate_binary_f64_sexp, validate_finite_real_slice,
    validate_nonneg_usize, validate_nonneg_usize_sexp, validate_opt_first_treat_sexp,
    validate_positive_usize, validate_scalar_f64, validate_seed,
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

        let extras_num = vec![
            ("n_folds".to_owned(), vec![cfg.n_folds as f64]),
            ("n_rep".to_owned(), vec![res.n_rep as f64]),
        ];
        let summary_text = format_causal_summary(
            "DoubleML PLR",
            res.n_obs,
            &terms,
            &res.coef,
            &res.std_error,
            &res.t_stat,
            &res.p_value,
            &[format!("Folds: {}, Reps: {}", cfg.n_folds, res.n_rep)],
        );
        Ok(Self {
            method: "dml_plr".to_owned(),
            terms,
            estimates: res.coef,
            std_errors: res.std_error,
            statistics: res.t_stat,
            p_values: res.p_value,
            vcov: res.vcov,
            n_obs: res.n_obs,
            summary_text,
            extras_num,
        })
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
        let extras_num = vec![
            ("n_folds".to_owned(), vec![cfg.n_folds as f64]),
            ("n_rep".to_owned(), vec![res.n_rep as f64]),
        ];
        Ok(Self::from_scalar(
            "dml_irm",
            label,
            res.estimate(),
            res.se(),
            res.t_stat[0],
            res.p_value[0],
            res.n_obs,
            &[format!("Score: {label}, Folds: {}", cfg.n_folds)],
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
