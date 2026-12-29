//! Regression handles and adapters (`so-reg`): OLS, WLS, GLS, GLSAR, Restricted/Rolling/Recursive
//! LS, unified HC/HAC/Cluster/Driscoll-Kraay/CR2/Wild-Bootstrap covariance, diagnostics, GLM/GEE,
//! Beta regression, discrete choice/count/selection models, robust & quantile regression,
//! mixed-effects (LMM/GLMM), penalized & debiased high-dimensional models, and nonparametric/GAM
//! smoothers via `savvy`.

#![forbid(unsafe_code)]
#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with regression model parameters"
)]

use std::collections::BTreeSet;

use savvy::{
    savvy, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp,
    OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_core::{HacKernel, MissingPolicy, VcovKind, Weights};
use so_dist::{ContinuousDist, StudentT};
use so_formula::{Factor, Formula, FormulaEncoding};
use so_linalg::{col_to_vec, mat_ref_col_major, Mat, MatRef};
use so_optim::{CoordinateDescentConfig, GramSufficientStats, IpmConfig, OptimConfig};
use so_reg::{
    anova_lm_nested, breusch_godfrey_test, breusch_pagan_test, chow_test, compute_cr2_vcov,
    compute_linear_sandwich_vcov, compute_sandwich_vcov, covratio, delta_method, dfbetas,
    durbin_watson, goldfeld_quandt_test, internally_studentized_residuals, likelihood_ratio_test,
    lowess, ramsey_reset_test, solve_ridge_gram, solve_ridge_gram_path, theil_sen_1d, white_test,
    wild_cluster_bootstrap, BetaLink, BetaRegConfig, BetaRegModel, BinaryChoiceFit, ClusterSpec,
    DebiasedLasso, DebiasedLassoConfig, DiscreteConfig, ElasticNetModel, GamConfig, GamModel,
    GeeConfig, GeeModel, GlmConfig, GlmFit, GlmModel, GlmmConfig, GlmmFamily, GlmmModel, GlsModel,
    GlsarModel, HeckmanTwoStep, HurdleKind, HurdleModel, KernelReg, KernelRegKind, LinearFit,
    LinearPrediction, LmFTestResult, LmmConfig, LmmModel, LogitModel, MarginalEffectsResult,
    MmEstimator, MultinomialLogit, NegBinModel, OlsModel, OrderedLink, OrderedModel,
    PenalizedLogitConfig, PenalizedLogitModel, ProbitModel, QuantRegConfig, QuantRegFit,
    QuantRegModel, QuantRegSeMethod, RecursiveLs, RestrictedLsModel, RidgeCvCriterion, RidgeModel,
    RlmConfig, RlmCovType, RlmFit, RlmModel, RobustNorm, RollingOls, RollingOlsConfig,
    ScaleEstimator, SmoothKernel, SmoothingSpline, TobitModel, VcovRequest, WildBootstrapConfig,
    WildBootstrapWeight, WlsModel, WorkingCorrelation, ZeroInflatedFit, ZeroInflatedKind,
    ZeroInflatedModel,
};
use so_special::norm_isf;

use crate::convert::{
    conf_int_to_r, conf_ints_to_r_matrix, confint_matrix, extract_opt_weights,
    hypothesis_test_to_r, level_to_alpha, mat_to_r_matrix, named_real_vec, opt_real_vec,
    opt_string_vec, parse_glm_family, parse_glm_family_ext, parse_hac_kernel, parse_scale_method,
    parse_vcov_kind_ext, parse_weights, resolve_glm_link, rows_to_r_matrix, scalar_bool, so_err,
    usize_to_i32, weight_kind_label,
};
use crate::na_bridge::{
    extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy, extract_r_table,
    extract_real_vec_for_policy, is_r_na_int, parse_missing_policy, process_real_slice,
    real_matrix_as_mat_ref, real_matrix_as_mat_ref_raw, validate_bool_event_sexp,
    validate_finite_real_slice, validate_nonneg_usize, validate_nonneg_usize_sexp,
    validate_positive_usize, validate_scalar_f64, validate_seed,
};

// ============================================================================
// Parsing, validation, and R marshaling helpers
// ============================================================================

fn count_distinct_groups(ids: &[usize]) -> usize {
    let set: BTreeSet<usize> = ids.iter().copied().collect();
    set.len()
}

fn opt_scalar_f64(v: Option<f64>, name: &str) -> savvy::Result<Option<f64>> {
    match v {
        Some(x) => Ok(Some(validate_scalar_f64(x, name)?)),
        None => Ok(None),
    }
}

fn opt_pos_usize(v: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match v {
        Some(x) => Ok(Some(validate_positive_usize(x, name)?)),
        None => Ok(None),
    }
}

fn opt_nonneg_usize(v: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match v {
        Some(x) => Ok(Some(validate_nonneg_usize(x, name)?)),
        None => Ok(None),
    }
}

fn usize_slice_to_r_int(vals: &[usize]) -> savvy::Result<Sexp> {
    let ints: Vec<i32> = vals.iter().map(|&v| usize_to_i32(v)).collect();
    Ok(OwnedIntegerSexp::try_from_slice(&ints)?.into())
}

fn extract_cluster_ways(sexp: Sexp, name: &str) -> savvy::Result<Vec<Vec<usize>>> {
    match sexp.into_typed() {
        TypedSexp::List(list) => {
            if list.is_empty() {
                return Err(savvy::Error::new(format!(
                    "`{name}` list must not be empty"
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

fn extract_opt_cluster_ways(
    cluster_opt: Option<Sexp>,
    name: &str,
) -> savvy::Result<Option<Vec<Vec<usize>>>> {
    let Some(sexp) = cluster_opt else {
        return Ok(None);
    };
    if sexp.is_null() {
        return Ok(None);
    }
    Ok(Some(extract_cluster_ways(sexp, name)?))
}

fn extract_opt_time_ids(time_opt: Option<Sexp>, name: &str) -> savvy::Result<Option<Vec<usize>>> {
    let Some(sexp) = time_opt else {
        return Ok(None);
    };
    if sexp.is_null() {
        return Ok(None);
    }
    Ok(Some(extract_group_ids(sexp, name)?))
}

fn subset_cluster_ways(
    cluster_opt: Option<Sexp>,
    kept_rows: Option<&[usize]>,
    orig_n: usize,
    active_n: usize,
) -> savvy::Result<Option<Vec<Vec<usize>>>> {
    let Some(ways) = extract_opt_cluster_ways(cluster_opt, "cluster")? else {
        return Ok(None);
    };
    let mut aligned = Vec::with_capacity(ways.len());
    for (idx, raw) in ways.into_iter().enumerate() {
        if raw.len() == active_n {
            aligned.push(raw);
        } else if let Some(kept) = kept_rows {
            if raw.len() == orig_n {
                let sub: Vec<usize> = kept.iter().map(|&i| raw[i]).collect();
                aligned.push(sub);
            } else {
                return Err(savvy::Error::new(format!(
                    "cluster[[{}]] length ({}) does not match observation count ({active_n})",
                    idx + 1,
                    raw.len()
                )));
            }
        } else {
            return Err(savvy::Error::new(format!(
                "cluster[[{}]] length ({}) does not match observation count ({active_n})",
                idx + 1,
                raw.len()
            )));
        }
    }
    Ok(Some(aligned))
}

fn count_first_way_groups(cluster_ways: Option<&[Vec<usize>]>) -> usize {
    cluster_ways
        .and_then(<[Vec<usize>]>::first)
        .map_or(0, |c| count_distinct_groups(c))
}

fn build_linear_vcov_request<'a>(
    kind: VcovKind,
    cluster_ways: Option<&'a [Vec<usize>]>,
    ways_refs: &'a [&'a [usize]],
    time_ids: Option<&'a [usize]>,
    hac_lags: Option<usize>,
    clip_psd: bool,
    has_interior_omission: bool,
) -> savvy::Result<VcovRequest<'a>> {
    let mut req = VcovRequest::new(kind, 0.0)
        .with_clip_psd(clip_psd)
        .with_has_interior_omission(has_interior_omission);
    if matches!(kind, VcovKind::Clustered { .. }) {
        let ways = cluster_ways.ok_or_else(|| {
            savvy::Error::new("vcov = 'Cluster' requires a non-NULL `cluster` vector or list")
        })?;
        if ways.len() == 1 {
            req = req.with_cluster(ClusterSpec::OneWay(&ways[0]));
        } else {
            req = req.with_cluster(ClusterSpec::MultiWay(ways_refs.to_vec()));
        }
    } else if matches!(kind, VcovKind::DriscollKraay { .. }) {
        let tids = time_ids.ok_or_else(|| {
            savvy::Error::new(
                "vcov = 'DriscollKraay' requires a non-NULL `time_ids` (or `cluster`) time-period vector",
            )
        })?;
        req = req.with_cluster(ClusterSpec::DriscollKraay {
            time_ids: tids,
            lags: hac_lags,
        });
    }
    Ok(req)
}

fn compute_matrix_kept_rows(
    x_ref: MatRef<'_, f64>,
    y: &[f64],
    weights: &Weights,
    policy: MissingPolicy,
) -> savvy::Result<Vec<usize>> {
    let n_raw = x_ref.nrows();
    if policy == MissingPolicy::Raise {
        return Ok((0..n_raw).collect());
    }
    let p = x_ref.ncols();
    let x_cols: Vec<Vec<f64>> = (0..p)
        .map(|j| (0..n_raw).map(|i| x_ref[(i, j)]).collect())
        .collect();
    let mut scan_cols: Vec<(&str, &[f64])> = Vec::with_capacity(p + 2);
    scan_cols.push(("y", y));
    for col in &x_cols {
        scan_cols.push(("x", col.as_slice()));
    }
    if let Some(w_raw) = weights.as_slice() {
        scan_cols.push(("weights", w_raw));
    }
    policy.listwise_kept_rows(n_raw, &scan_cols).map_err(so_err)
}

fn apply_linear_vcov(
    base_fit: LinearFit,
    x_ref: MatRef<'_, f64>,
    kind: VcovKind,
    cluster_ways: Option<&[Vec<usize>]>,
    time_ids: Option<&[usize]>,
    hac_lags: Option<usize>,
    clip_psd: bool,
) -> savvy::Result<LinearFit> {
    if matches!(kind, VcovKind::Homoskedastic) {
        if matches!(base_fit.vcov_kind, VcovKind::Homoskedastic) {
            return Ok(base_fit);
        }
        let req = VcovRequest::new(VcovKind::Homoskedastic, base_fit.df_resid);
        return base_fit.with_vcov(x_ref, &req).map_err(so_err);
    }

    let mut req = VcovRequest::new(kind, base_fit.df_resid).with_clip_psd(clip_psd);
    let ways_refs: Vec<&[usize]>;
    if matches!(kind, VcovKind::Clustered { .. }) {
        let ways = cluster_ways.ok_or_else(|| {
            savvy::Error::new("vcov = 'Cluster' requires a non-NULL `cluster` vector or list")
        })?;
        if ways.len() == 1 {
            req = req.with_cluster(ClusterSpec::OneWay(&ways[0]));
        } else {
            ways_refs = ways.iter().map(Vec::as_slice).collect();
            req = req.with_cluster(ClusterSpec::MultiWay(ways_refs));
        }
    } else if matches!(kind, VcovKind::DriscollKraay { .. }) {
        let tids = time_ids.ok_or_else(|| {
            savvy::Error::new(
                "vcov = 'DriscollKraay' requires a non-NULL `time_ids` (or `cluster`) time-period vector",
            )
        })?;
        req = req.with_cluster(ClusterSpec::DriscollKraay {
            time_ids: tids,
            lags: hac_lags,
        });
    }
    base_fit.with_vcov(x_ref, &req).map_err(so_err)
}

#[allow(
    clippy::too_many_arguments,
    reason = "internal helper forwarding full VCOV options for OLS post-fit recomputation"
)]
fn apply_ols_vcov_ext(
    base_fit: &LinearFit,
    x_design: MatRef<'_, f64>,
    vcov_type: &str,
    hac_kernel: Option<&str>,
    lags: Option<i32>,
    cluster_ways: Option<&[Vec<usize>]>,
    time_ids_ways: Option<&[Vec<usize>]>,
    small_sample_correction: Option<bool>,
    clip_psd: bool,
) -> savvy::Result<LinearFit> {
    let lags_u = opt_nonneg_usize(lags, "lags")?;
    let n_groups = count_first_way_groups(cluster_ways);
    let kernel = match hac_kernel {
        Some(k) => parse_hac_kernel(k)?,
        None => HacKernel::Bartlett,
    };
    let kind = parse_vcov_kind_ext(
        vcov_type,
        kernel,
        lags_u,
        n_groups,
        small_sample_correction,
        500,
        42,
    )?;
    let time_ids = time_ids_ways
        .and_then(<[Vec<usize>]>::first)
        .or_else(|| cluster_ways.and_then(<[Vec<usize>]>::first))
        .map(Vec::as_slice);
    apply_linear_vcov(
        base_fit.clone(),
        x_design,
        kind,
        cluster_ways,
        time_ids,
        lags_u,
        clip_psd,
    )
}

fn apply_ols_vcov(
    base_fit: &LinearFit,
    x_design: MatRef<'_, f64>,
    vcov_type: &str,
    lags: Option<i32>,
    cluster_ways: Option<&[Vec<usize>]>,
    small_sample_correction: Option<bool>,
) -> savvy::Result<LinearFit> {
    apply_ols_vcov_ext(
        base_fit,
        x_design,
        vcov_type,
        None,
        lags,
        cluster_ways,
        None,
        small_sample_correction,
        true,
    )
}

fn parse_working_corr(name: &str) -> savvy::Result<WorkingCorrelation> {
    match name.to_ascii_lowercase().as_str() {
        "independence" | "ind" => Ok(WorkingCorrelation::Independence),
        "exchangeable" | "exch" => Ok(WorkingCorrelation::Exchangeable),
        "ar1" | "ar(1)" => Ok(WorkingCorrelation::Ar1),
        "unstructured" | "unstr" => Ok(WorkingCorrelation::Unstructured),
        other => Err(savvy::Error::new(format!(
            "invalid working correlation `{other}` (expected 'independence', 'exchangeable', 'ar1', or 'unstructured')"
        ))),
    }
}

fn parse_ordered_link(name: &str) -> savvy::Result<OrderedLink> {
    match name.to_ascii_lowercase().as_str() {
        "logit" | "logistic" => Ok(OrderedLink::Logit),
        "probit" | "normal" => Ok(OrderedLink::Probit),
        other => Err(savvy::Error::new(format!(
            "invalid ordered link `{other}` (expected 'logit' or 'probit')"
        ))),
    }
}

fn parse_robust_norm(name: &str, tuning: Option<f64>) -> savvy::Result<RobustNorm> {
    match name.to_ascii_lowercase().as_str() {
        "huber" | "hubert" | "huber_t" => Ok(RobustNorm::HuberT(tuning.unwrap_or(1.345))),
        "tukey" | "tukey_biweight" | "biweight" | "bisquare" => {
            Ok(RobustNorm::TukeyBiweight(tuning.unwrap_or(4.685)))
        }
        "andrews" | "andrews_wave" => Ok(RobustNorm::AndrewsWave(tuning.unwrap_or(1.339))),
        "hampel" => Ok(RobustNorm::Hampel(2.0, 4.0, 8.0)),
        "ramsay" | "ramsay_e" => Ok(RobustNorm::RamsayE(tuning.unwrap_or(0.3))),
        other => Err(savvy::Error::new(format!(
            "invalid robust norm `{other}` (expected 'huber', 'tukey', 'andrews', 'hampel', or 'ramsay')"
        ))),
    }
}

fn parse_rlm_cov_type(name: &str) -> savvy::Result<RlmCovType> {
    match name.to_ascii_lowercase().as_str() {
        "h1" => Ok(RlmCovType::H1),
        "h2" => Ok(RlmCovType::H2),
        "h3" => Ok(RlmCovType::H3),
        other => Err(savvy::Error::new(format!(
            "invalid RLM cov_type `{other}` (expected 'h1', 'h2', or 'h3')"
        ))),
    }
}

fn parse_scale_estimator(name: &str) -> savvy::Result<ScaleEstimator> {
    match name.to_ascii_lowercase().as_str() {
        "mad" => Ok(ScaleEstimator::Mad),
        "huber_proposal2" | "proposal2" | "huberscale" => Ok(ScaleEstimator::HuberProposal2),
        other => Err(savvy::Error::new(format!(
            "invalid scale_estimator `{other}` (expected 'mad' or 'huber_proposal2')"
        ))),
    }
}

fn parse_glmm_family(name: &str) -> savvy::Result<GlmmFamily> {
    match name.to_ascii_lowercase().as_str() {
        "binomial" | "bernoulli" => Ok(GlmmFamily::Binomial),
        "poisson" => Ok(GlmmFamily::Poisson),
        other => Err(savvy::Error::new(format!(
            "invalid GLMM family `{other}` (expected 'binomial' or 'poisson')"
        ))),
    }
}

fn parse_ridge_criterion(name: &str) -> savvy::Result<RidgeCvCriterion> {
    match name.to_ascii_lowercase().as_str() {
        "gcv" => Ok(RidgeCvCriterion::Gcv),
        "loocv" | "loo" => Ok(RidgeCvCriterion::Loocv),
        other => Err(savvy::Error::new(format!(
            "invalid ridge CV criterion `{other}` (expected 'gcv' or 'loocv')"
        ))),
    }
}

fn parse_wild_weight(name: &str) -> savvy::Result<WildBootstrapWeight> {
    match name.to_ascii_lowercase().as_str() {
        "rademacher" => Ok(WildBootstrapWeight::Rademacher),
        "webb" | "webb6" => Ok(WildBootstrapWeight::Webb6),
        other => Err(savvy::Error::new(format!(
            "invalid wild bootstrap weight `{other}` (expected 'rademacher' or 'webb6')"
        ))),
    }
}

fn parse_quantreg_se_method(
    se_method: &str,
    n_boot: usize,
    seed: u64,
) -> savvy::Result<QuantRegSeMethod> {
    match se_method.to_ascii_lowercase().as_str() {
        "powell" | "powell_kernel" | "ker" => Ok(QuantRegSeMethod::PowellKernel),
        "bootstrap" | "boot" => Ok(QuantRegSeMethod::Bootstrap { n_boot, seed }),
        other => Err(savvy::Error::new(format!(
            "invalid quantreg se_method `{other}` (expected 'powell' or 'bootstrap')"
        ))),
    }
}

fn parse_hurdle_kind(name: &str) -> savvy::Result<HurdleKind> {
    match name.to_ascii_lowercase().as_str() {
        "poisson" | "pois" => Ok(HurdleKind::Poisson),
        "negbin" | "negative_binomial" | "negative-binomial" | "nb" | "nb2" => {
            Ok(HurdleKind::NegBin)
        }
        other => Err(savvy::Error::new(format!(
            "invalid hurdle kind `{other}` (expected 'poisson' or 'negbin')"
        ))),
    }
}

fn parse_zero_inflated_kind(name: &str) -> savvy::Result<ZeroInflatedKind> {
    match name.to_ascii_lowercase().as_str() {
        "zip" | "poisson" => Ok(ZeroInflatedKind::Zip),
        "zinb" | "negbin" | "negative_binomial" | "negative-binomial" => Ok(ZeroInflatedKind::Zinb),
        other => Err(savvy::Error::new(format!(
            "invalid zero-inflated kind `{other}` (expected 'zip' or 'zinb')"
        ))),
    }
}

fn parse_kernel_reg_kind(name: &str) -> savvy::Result<KernelRegKind> {
    match name.to_ascii_lowercase().as_str() {
        "nadaraya_watson" | "nadaraya-watson" | "nw" | "local_constant" => {
            Ok(KernelRegKind::NadarayaWatson)
        }
        "local_linear" | "local-linear" | "ll" => Ok(KernelRegKind::LocalLinear),
        other => Err(savvy::Error::new(format!(
            "invalid kernel regression kind `{other}` (expected 'nadaraya_watson' or 'local_linear')"
        ))),
    }
}

fn parse_smooth_kernel(name: &str) -> savvy::Result<SmoothKernel> {
    match name.to_ascii_lowercase().as_str() {
        "gaussian" | "normal" => Ok(SmoothKernel::Gaussian),
        "epanechnikov" | "epa" => Ok(SmoothKernel::Epanechnikov),
        "tricube" => Ok(SmoothKernel::Tricube),
        other => Err(savvy::Error::new(format!(
            "invalid smoothing kernel `{other}` (expected 'gaussian', 'epanechnikov', or 'tricube')"
        ))),
    }
}

fn parse_beta_link(name: &str) -> savvy::Result<BetaLink> {
    match name.to_ascii_lowercase().as_str() {
        "logit" | "logistic" => Ok(BetaLink::Logit),
        "probit" | "normal" => Ok(BetaLink::Probit),
        "cloglog" | "complementary_log_log" => Ok(BetaLink::Cloglog),
        other => Err(savvy::Error::new(format!(
            "invalid beta regression link `{other}` (expected 'logit', 'probit', or 'cloglog')"
        ))),
    }
}

fn beta_link_name(link: BetaLink) -> &'static str {
    match link {
        BetaLink::Logit => "logit",
        BetaLink::Probit => "probit",
        BetaLink::Cloglog => "cloglog",
    }
}

fn linear_prediction_to_r(pred: LinearPrediction) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&pred.mean)?)?;
    out.set_name_and_value(1, "se_mean", OwnedRealSexp::try_from_slice(&pred.se_mean)?)?;
    out.set_name_and_value(
        2,
        "ci_lower",
        OwnedRealSexp::try_from_slice(&pred.ci_lower)?,
    )?;
    out.set_name_and_value(
        3,
        "ci_upper",
        OwnedRealSexp::try_from_slice(&pred.ci_upper)?,
    )?;
    out.set_name_and_value(4, "se_obs", OwnedRealSexp::try_from_slice(&pred.se_obs)?)?;
    out.set_name_and_value(
        5,
        "pi_lower",
        OwnedRealSexp::try_from_slice(&pred.pi_lower)?,
    )?;
    out.set_name_and_value(
        6,
        "pi_upper",
        OwnedRealSexp::try_from_slice(&pred.pi_upper)?,
    )?;
    Ok(out.into())
}

fn linear_fit_to_r(fit: LinearFit, predictions: Option<LinearPrediction>) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let vcov_label = fit.vcov_kind.to_string();
    let n_obs_raw = if fit.n_obs_raw > 0 {
        fit.n_obs_raw
    } else {
        fit.n_obs
    };
    let n_active = if fit.n_active > 0 {
        fit.n_active
    } else {
        fit.n_obs
    };
    let n_eff = if fit.n_eff > 0.0 {
        fit.n_eff
    } else {
        fit.n_obs as f64
    };
    let mut out = OwnedListSexp::new(36, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.coefficients, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        1,
        "std_errors",
        named_real_vec(&fit.std_errors, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        2,
        "t_values",
        named_real_vec(&fit.t_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        3,
        "p_values",
        named_real_vec(&fit.p_values, &fit.col_names)?,
    )?;
    out.set_name_and_value(
        4,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(&fit.col_names))?,
    )?;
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
        "vcov_kind",
        OwnedStringSexp::try_from_scalar(&vcov_label)?,
    )?;
    out.set_name_and_value(
        7,
        "r_squared",
        OwnedRealSexp::try_from_scalar(fit.r_squared)?,
    )?;
    out.set_name_and_value(
        8,
        "adj_r_squared",
        OwnedRealSexp::try_from_scalar(fit.adj_r_squared)?,
    )?;
    out.set_name_and_value(
        9,
        "f_statistic",
        OwnedRealSexp::try_from_scalar(fit.f_statistic)?,
    )?;
    out.set_name_and_value(
        10,
        "f_p_value",
        OwnedRealSexp::try_from_scalar(fit.f_p_value)?,
    )?;
    out.set_name_and_value(
        11,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(12, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(13, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(14, "sigma", OwnedRealSexp::try_from_scalar(fit.sigma)?)?;
    out.set_name_and_value(15, "rss", OwnedRealSexp::try_from_scalar(fit.rss)?)?;
    out.set_name_and_value(16, "tss", OwnedRealSexp::try_from_scalar(fit.tss)?)?;
    out.set_name_and_value(17, "ess", OwnedRealSexp::try_from_scalar(fit.ess)?)?;
    out.set_name_and_value(
        18,
        "df_model",
        OwnedRealSexp::try_from_scalar(fit.df_model)?,
    )?;
    out.set_name_and_value(
        19,
        "df_resid",
        OwnedRealSexp::try_from_scalar(fit.df_resid)?,
    )?;
    out.set_name_and_value(
        20,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.rank))?,
    )?;
    out.set_name_and_value(
        21,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        22,
        "hat_diag",
        OwnedRealSexp::try_from_slice(&fit.hat_diag)?,
    )?;
    out.set_name_and_value(
        23,
        "cooks_distance",
        OwnedRealSexp::try_from_slice(&fit.cooks_distance)?,
    )?;
    out.set_name_and_value(24, "dffits", OwnedRealSexp::try_from_slice(&fit.dffits)?)?;
    out.set_name_and_value(
        25,
        "studentized_residuals",
        OwnedRealSexp::try_from_slice(&fit.studentized_residuals)?,
    )?;
    out.set_name_and_value(26, "vif", OwnedRealSexp::try_from_slice(&fit.vif)?)?;
    out.set_name_and_value(
        27,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(28, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    out.set_name_and_value(
        29,
        "col_names",
        OwnedStringSexp::try_from_slice(&fit.col_names)?,
    )?;
    out.set_name_and_value(
        30,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    match predictions {
        Some(p) => out.set_name_and_value(31, "predictions", linear_prediction_to_r(p)?)?,
        None => out.set_name_and_value(31, "predictions", NullSexp)?,
    }
    out.set_name_and_value(
        32,
        "weight_kind",
        OwnedStringSexp::try_from_scalar(weight_kind_label(fit.weight_kind))?,
    )?;
    out.set_name_and_value(
        33,
        "n_obs_raw",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_obs_raw))?,
    )?;
    out.set_name_and_value(
        34,
        "n_active",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_active))?,
    )?;
    out.set_name_and_value(35, "n_eff", OwnedRealSexp::try_from_scalar(n_eff)?)?;
    Ok(out.into())
}

fn lm_f_test_to_r(res: LmFTestResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "lm", hypothesis_test_to_r(res.lm)?)?;
    out.set_name_and_value(1, "f_test", hypothesis_test_to_r(res.f_test)?)?;
    Ok(out.into())
}

fn marginal_effects_to_r(me: MarginalEffectsResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "col_names",
        OwnedStringSexp::try_from_slice(&me.col_names)?,
    )?;
    out.set_name_and_value(1, "effects", named_real_vec(&me.effects, &me.col_names)?)?;
    out.set_name_and_value(
        2,
        "std_errors",
        named_real_vec(&me.std_errors, &me.col_names)?,
    )?;
    out.set_name_and_value(3, "z_values", named_real_vec(&me.z_values, &me.col_names)?)?;
    out.set_name_and_value(4, "p_values", named_real_vec(&me.p_values, &me.col_names)?)?;
    out.set_name_and_value(
        5,
        "conf_int",
        conf_ints_to_r_matrix(&me.conf_int, Some(&me.col_names))?,
    )?;
    out.set_name_and_value(
        6,
        "vcov",
        mat_to_r_matrix(me.vcov.as_ref(), Some(&me.col_names), Some(&me.col_names))?,
    )?;
    Ok(out.into())
}

fn binary_choice_to_r(
    fit: BinaryChoiceFit,
    ame: Option<MarginalEffectsResult>,
    mem: Option<MarginalEffectsResult>,
    pred_proba: Option<Vec<f64>>,
) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let names = &fit.glm.col_names;
    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.glm.coefficients, names)?,
    )?;
    out.set_name_and_value(1, "std_errors", named_real_vec(&fit.glm.std_errors, names)?)?;
    out.set_name_and_value(2, "z_values", named_real_vec(&fit.glm.z_values, names)?)?;
    out.set_name_and_value(3, "p_values", named_real_vec(&fit.glm.p_values, names)?)?;
    out.set_name_and_value(
        4,
        "conf_int",
        conf_ints_to_r_matrix(&fit.glm.conf_int, Some(names))?,
    )?;
    out.set_name_and_value(
        5,
        "vcov",
        mat_to_r_matrix(fit.glm.vcov.as_ref(), Some(names), Some(names))?,
    )?;
    out.set_name_and_value(6, "mu", OwnedRealSexp::try_from_slice(&fit.glm.mu)?)?;
    out.set_name_and_value(
        7,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(8, "ll_null", OwnedRealSexp::try_from_scalar(fit.ll_null)?)?;
    out.set_name_and_value(
        9,
        "mcfadden_r2",
        OwnedRealSexp::try_from_scalar(fit.mcfadden_r2)?,
    )?;
    out.set_name_and_value(10, "llr_test", hypothesis_test_to_r(fit.llr_test)?)?;
    out.set_name_and_value(11, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(12, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(13, "converged", scalar_bool(fit.glm.converged)?)?;
    out.set_name_and_value(
        14,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.glm.iterations))?,
    )?;
    out.set_name_and_value(15, "col_names", OwnedStringSexp::try_from_slice(names)?)?;
    out.set_name_and_value(
        16,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    match ame {
        Some(m) => out.set_name_and_value(17, "ame", marginal_effects_to_r(m)?)?,
        None => out.set_name_and_value(17, "ame", NullSexp)?,
    }
    match mem {
        Some(m) => out.set_name_and_value(18, "mem", marginal_effects_to_r(m)?)?,
        None => out.set_name_and_value(18, "mem", NullSexp)?,
    }
    match pred_proba {
        Some(p) => {
            out.set_name_and_value(19, "predicted_proba", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(19, "predicted_proba", NullSexp)?,
    }
    Ok(out.into())
}

fn zero_inflated_to_r(fit: ZeroInflatedFit, pred_mean: Option<Vec<f64>>) -> savvy::Result<Sexp> {
    let kind_str = match fit.kind {
        ZeroInflatedKind::Zip => "zip",
        ZeroInflatedKind::Zinb => "zinb",
    };
    let mut out = OwnedListSexp::new(15, true)?;
    out.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar(kind_str)?)?;
    out.set_name_and_value(
        1,
        "count_coefs",
        OwnedRealSexp::try_from_slice(&fit.count_coefs)?,
    )?;
    out.set_name_and_value(
        2,
        "inflate_coefs",
        OwnedRealSexp::try_from_slice(&fit.inflate_coefs)?,
    )?;
    match fit.alpha {
        Some(a) => out.set_name_and_value(3, "alpha", OwnedRealSexp::try_from_scalar(a)?)?,
        None => out.set_name_and_value(3, "alpha", NullSexp)?,
    }
    out.set_name_and_value(
        4,
        "count_std_errors",
        OwnedRealSexp::try_from_slice(&fit.count_std_errors)?,
    )?;
    out.set_name_and_value(
        5,
        "inflate_std_errors",
        OwnedRealSexp::try_from_slice(&fit.inflate_std_errors)?,
    )?;
    out.set_name_and_value(6, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        7,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(
        8,
        "vuong_stat",
        OwnedRealSexp::try_from_scalar(fit.vuong_stat)?,
    )?;
    out.set_name_and_value(
        9,
        "vuong_p_value",
        OwnedRealSexp::try_from_scalar(fit.vuong_p_value)?,
    )?;
    out.set_name_and_value(10, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(11, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(12, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        13,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    match pred_mean {
        Some(p) => {
            out.set_name_and_value(14, "predicted_mean", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(14, "predicted_mean", NullSexp)?,
    }
    Ok(out.into())
}

fn rlm_fit_to_r(fit: RlmFit, predicted: Option<Vec<f64>>) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let names = &fit.col_names;
    let mut out = OwnedListSexp::new(16, true)?;
    out.set_name_and_value(0, "coefficients", named_real_vec(&fit.coefficients, names)?)?;
    out.set_name_and_value(1, "std_errors", named_real_vec(&fit.std_errors, names)?)?;
    out.set_name_and_value(2, "z_values", named_real_vec(&fit.z_values, names)?)?;
    out.set_name_and_value(3, "p_values", named_real_vec(&fit.p_values, names)?)?;
    out.set_name_and_value(
        4,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(names))?,
    )?;
    out.set_name_and_value(
        5,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(names), Some(names))?,
    )?;
    out.set_name_and_value(6, "scale", OwnedRealSexp::try_from_scalar(fit.scale)?)?;
    out.set_name_and_value(7, "weights", OwnedRealSexp::try_from_slice(&fit.weights)?)?;
    out.set_name_and_value(8, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    out.set_name_and_value(
        9,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(
        10,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(11, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        12,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(13, "col_names", OwnedStringSexp::try_from_slice(names)?)?;
    out.set_name_and_value(
        14,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    match predicted {
        Some(p) => out.set_name_and_value(15, "predicted", OwnedRealSexp::try_from_slice(&p)?)?,
        None => out.set_name_and_value(15, "predicted", NullSexp)?,
    }
    Ok(out.into())
}

fn quantreg_fit_to_r(fit: QuantRegFit, predicted: Option<Vec<f64>>) -> savvy::Result<Sexp> {
    let summary_text = fit.summary().to_string();
    let names = &fit.col_names;
    let mut out = OwnedListSexp::new(17, true)?;
    out.set_name_and_value(0, "tau", OwnedRealSexp::try_from_scalar(fit.tau)?)?;
    out.set_name_and_value(1, "coefficients", named_real_vec(&fit.coefficients, names)?)?;
    out.set_name_and_value(2, "std_errors", named_real_vec(&fit.std_errors, names)?)?;
    out.set_name_and_value(3, "z_values", named_real_vec(&fit.z_values, names)?)?;
    out.set_name_and_value(4, "p_values", named_real_vec(&fit.p_values, names)?)?;
    out.set_name_and_value(
        5,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(names))?,
    )?;
    out.set_name_and_value(
        6,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(names), Some(names))?,
    )?;
    out.set_name_and_value(7, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    out.set_name_and_value(
        8,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(
        9,
        "check_loss",
        OwnedRealSexp::try_from_scalar(fit.check_loss)?,
    )?;
    out.set_name_and_value(
        10,
        "pseudo_r2",
        OwnedRealSexp::try_from_scalar(fit.pseudo_r2)?,
    )?;
    out.set_name_and_value(
        11,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(12, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        13,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(14, "col_names", OwnedStringSexp::try_from_slice(names)?)?;
    out.set_name_and_value(
        15,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    match predicted {
        Some(p) => out.set_name_and_value(16, "predicted", OwnedRealSexp::try_from_slice(&p)?)?,
        None => out.set_name_and_value(16, "predicted", NullSexp)?,
    }
    Ok(out.into())
}

fn ols_prediction_to_r(
    fit: &LinearFit,
    x_new: MatRef<'_, f64>,
    interval: &str,
    level: f64,
) -> savvy::Result<Sexp> {
    let mode = interval.to_ascii_lowercase();
    if mode == "none" {
        let pred = fit.predict(x_new).map_err(so_err)?;
        return Ok(OwnedRealSexp::try_from_slice(&pred)?.into());
    }
    let alpha = level_to_alpha(level)?;
    let pred = fit.predict_with_intervals(x_new, alpha).map_err(so_err)?;
    let (lwr, upr) = match mode.as_str() {
        "confidence" => (&pred.ci_lower, &pred.ci_upper),
        "prediction" => (&pred.pi_lower, &pred.pi_upper),
        other => {
            return Err(savvy::Error::new(format!(
                "invalid interval `{other}` (expected 'none', 'confidence', or 'prediction')"
            )));
        }
    };
    let n = pred.mean.len();
    let mut out = OwnedRealSexp::new(n * 3)?;
    {
        let buf = out.as_mut_slice();
        for i in 0..n {
            buf[i] = pred.mean[i];
            buf[n + i] = lwr[i];
            buf[2 * n + i] = upr[i];
        }
    }
    out.set_dim(&[n, 3])?;
    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, NullSexp)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(["fit", "lwr", "upr"])?)?;
    out.set_attrib("dimnames", dimnames.into())?;
    Ok(out.into())
}

// ============================================================================
// S3 ExternalPtr Handles (OLS, GLM, Penalized)
// ============================================================================

#[savvy]
pub(crate) struct OlsHandle {
    fit: LinearFit,
    x_design: Option<Mat<f64>>,
    encoding: Option<FormulaEncoding>,
    kept_rows: Option<Vec<usize>>,
    orig_nrows: usize,
}

impl OlsHandle {
    pub(crate) fn fit_ref(&self) -> &LinearFit {
        &self.fit
    }

    fn resolve_x_ref<'a>(&'a self, x_mat: Option<&'a RealSexp>) -> savvy::Result<MatRef<'a, f64>> {
        if let Some(ref x_owned) = self.x_design {
            return Ok(x_owned.as_ref());
        }
        let x_sexp = x_mat.ok_or_else(|| {
            savvy::Error::new(
                "design matrix unavailable for post-fit VCOV recomputation on matrix-fitted OLS model",
            )
        })?;
        let x_ref = real_matrix_as_mat_ref(x_sexp, "x")?;
        let p = self.fit.coefficients.len();
        if x_ref.nrows() != self.fit.n_obs || x_ref.ncols() != p {
            return Err(savvy::Error::new(format!(
                "stored design matrix dimensions ({}x{}) do not match fitted model ({}x{})",
                x_ref.nrows(),
                x_ref.ncols(),
                self.fit.n_obs,
                p
            )));
        }
        Ok(x_ref)
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "forwards full VCOV recomputation options from post-estimation bindings"
    )]
    pub(crate) fn fit_with_vcov(
        &self,
        vcov_type: &str,
        hac_kernel: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        small_sample_correction: Option<bool>,
        clip_psd: Option<bool>,
        x_mat: Option<RealSexp>,
    ) -> savvy::Result<LinearFit> {
        let x_ref = self.resolve_x_ref(x_mat.as_ref())?;
        let cluster_ways = subset_cluster_ways(
            cluster,
            self.kept_rows.as_deref(),
            self.orig_nrows,
            self.fit.n_obs,
        )?;
        let time_ways = subset_cluster_ways(
            time_ids,
            self.kept_rows.as_deref(),
            self.orig_nrows,
            self.fit.n_obs,
        )?;
        apply_ols_vcov_ext(
            &self.fit,
            x_ref,
            vcov_type,
            hac_kernel,
            lags,
            cluster_ways.as_deref(),
            time_ways.as_deref(),
            small_sample_correction,
            clip_psd.unwrap_or(true),
        )
    }
}

#[savvy]
impl OlsHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        vcov: &str,
        missing: &str,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        small_sample_correction: Option<bool>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_ols").map_err(so_err)?;
        let table = extract_r_table(&data, policy)?;
        let orig_nrows = table.nrows;
        let view = table.as_view()?;

        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        if let Some(w_raw) = typed_weights.as_slice() {
            if w_raw.len() != orig_nrows {
                return Err(savvy::Error::new(format!(
                    "`weights` length ({}) does not match row count ({orig_nrows})",
                    w_raw.len()
                )));
            }
        }

        let parsed = Formula::parse(formula).map_err(so_err)?;
        let mut aux_numeric: Vec<(&str, &[f64])> = Vec::new();
        if let Some(w_raw) = typed_weights.as_slice() {
            aux_numeric.push(("weights", w_raw));
        }
        let dm = parsed
            .materialize_with_aux(&view, policy, &aux_numeric, &[])
            .map_err(so_err)?;
        let y_col = dm.y.as_ref().ok_or_else(|| {
            savvy::Error::new("so_ols requires a two-sided formula with a response variable")
        })?;
        let y = col_to_vec(y_col.as_ref());
        let has_interior = dm.has_interior_omission();
        let weights_kept = typed_weights.select_rows(&dm.kept_rows).map_err(so_err)?;
        let cluster_ways =
            subset_cluster_ways(cluster, Some(&dm.kept_rows), orig_nrows, dm.kept_rows.len())?;
        let lags_u = opt_nonneg_usize(lags, "lags")?;
        let n_groups = count_first_way_groups(cluster_ways.as_deref());
        let kind = parse_vcov_kind_ext(
            vcov,
            HacKernel::Bartlett,
            lags_u,
            n_groups,
            small_sample_correction,
            500,
            42,
        )?;
        let ways_refs: Vec<&[usize]> = cluster_ways
            .as_deref()
            .map(|w| w.iter().map(Vec::as_slice).collect())
            .unwrap_or_default();
        let time_ids = cluster_ways
            .as_deref()
            .and_then(<[Vec<usize>]>::first)
            .map(Vec::as_slice);
        let req = build_linear_vcov_request(
            kind,
            cluster_ways.as_deref(),
            &ways_refs,
            time_ids,
            lags_u,
            true,
            has_interior,
        )?;
        let mut fit = OlsModel::fit_with_options(
            dm.x.as_ref(),
            &y,
            &weights_kept,
            MissingPolicy::Raise,
            Some(&req),
            Some(&dm.col_names),
        )
        .map_err(so_err)?;
        fit.n_obs_raw = orig_nrows;
        fit.has_interior_omission = has_interior;
        fit.encoding = Some(dm.encoding.clone());

        Ok(Self {
            fit,
            x_design: Some(dm.x),
            encoding: Some(dm.encoding),
            kept_rows: Some(dm.kept_rows),
            orig_nrows,
        })
    }

    fn fit_matrix(
        x: RealSexp,
        y: RealSexp,
        vcov: &str,
        missing: &str,
        col_names: Option<StringSexp>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        small_sample_correction: Option<bool>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_ols_fit")
            .map_err(so_err)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let cluster_ways = extract_opt_cluster_ways(cluster, "cluster")?;
        let lags_u = opt_nonneg_usize(lags, "lags")?;
        let n_groups = count_first_way_groups(cluster_ways.as_deref());
        let kind = parse_vcov_kind_ext(
            vcov,
            HacKernel::Bartlett,
            lags_u,
            n_groups,
            small_sample_correction,
            500,
            42,
        )?;
        let ways_refs: Vec<&[usize]> = cluster_ways
            .as_deref()
            .map(|w| w.iter().map(Vec::as_slice).collect())
            .unwrap_or_default();
        let time_ids = cluster_ways
            .as_deref()
            .and_then(<[Vec<usize>]>::first)
            .map(Vec::as_slice);
        let req = build_linear_vcov_request(
            kind,
            cluster_ways.as_deref(),
            &ways_refs,
            time_ids,
            lags_u,
            true,
            false,
        )?;

        if policy == MissingPolicy::Raise {
            let x_ref = real_matrix_as_mat_ref_raw(&x, "x")?;
            let orig_nrows = x_ref.nrows();
            let y_slice = y.as_slice();
            let names =
                opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
            let fit = match OlsModel::fit_with_options(
                x_ref,
                y_slice,
                &typed_weights,
                policy,
                Some(&req),
                names.as_deref(),
            ) {
                Ok(fit) => fit,
                Err(err) => {
                    validate_finite_real_slice("x", x.as_slice())?;
                    validate_finite_real_slice("y", y_slice)?;
                    return Err(so_err(err));
                }
            };
            return Ok(Self {
                fit,
                x_design: None,
                encoding: None,
                kept_rows: None,
                orig_nrows,
            });
        }

        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let orig_nrows = x_ref.nrows();
        let y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let fit = OlsModel::fit_with_options(
            x_ref,
            &y_vec,
            &typed_weights,
            policy,
            Some(&req),
            names.as_deref(),
        )
        .map_err(so_err)?;
        let (x_design, kept_rows) = if policy == MissingPolicy::Omit && fit.n_obs < orig_nrows {
            let kept = compute_matrix_kept_rows(x_ref, &y_vec, &typed_weights, policy)?;
            let p = x_ref.ncols();
            let x_sub = Mat::from_fn(kept.len(), p, |r, j| x_ref[(kept[r], j)]);
            (Some(x_sub), Some(kept))
        } else {
            (None, None)
        };

        Ok(Self {
            fit,
            x_design,
            encoding: None,
            kept_rows,
            orig_nrows,
        })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.coefficients, &self.fit.col_names)
    }

    fn col_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(&self.fit.col_names)?.into())
    }

    fn vcov_matrix(
        &self,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        small_sample_correction: Option<bool>,
        x_mat: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let recomputed = match vcov_type {
            Some(vt) => {
                let x_ref = self.resolve_x_ref(x_mat.as_ref())?;
                let cluster_ways = subset_cluster_ways(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                Some(apply_ols_vcov(
                    &self.fit,
                    x_ref,
                    vt,
                    lags,
                    cluster_ways.as_deref(),
                    small_sample_correction,
                )?)
            }
            None => None,
        };
        let active = recomputed.as_ref().unwrap_or(&self.fit);
        mat_to_r_matrix(
            active.vcov.as_ref(),
            Some(&active.col_names),
            Some(&active.col_names),
        )
    }

    fn coef_table(
        &self,
        level: f64,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        small_sample_correction: Option<bool>,
        x_mat: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let recomputed = match vcov_type {
            Some(vt) => {
                let x_ref = self.resolve_x_ref(x_mat.as_ref())?;
                let cluster_ways = subset_cluster_ways(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                Some(apply_ols_vcov(
                    &self.fit,
                    x_ref,
                    vt,
                    lags,
                    cluster_ways.as_deref(),
                    small_sample_correction,
                )?)
            }
            None => None,
        };
        let active = recomputed.as_ref().unwrap_or(&self.fit);
        let crit = if active.df_resid.is_finite() && active.df_resid > 0.0 {
            StudentT::new(active.df_resid)
                .map_err(so_err)?
                .isf(0.5 * alpha)
        } else {
            norm_isf(0.5 * alpha)
        };
        let lower: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "term",
            OwnedStringSexp::try_from_slice(&active.col_names)?,
        )?;
        out.set_name_and_value(
            1,
            "estimate",
            OwnedRealSexp::try_from_slice(&active.coefficients)?,
        )?;
        out.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_slice(&active.std_errors)?,
        )?;
        out.set_name_and_value(
            3,
            "statistic",
            OwnedRealSexp::try_from_slice(&active.t_values)?,
        )?;
        out.set_name_and_value(
            4,
            "p_value",
            OwnedRealSexp::try_from_slice(&active.p_values)?,
        )?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(
            7,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(active.vcov_kind.to_string())?,
        )?;
        Ok(out.into())
    }

    fn confint(
        &self,
        level: f64,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        small_sample_correction: Option<bool>,
        x_mat: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let recomputed = match vcov_type {
            Some(vt) => {
                let x_ref = self.resolve_x_ref(x_mat.as_ref())?;
                let cluster_ways = subset_cluster_ways(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                Some(apply_ols_vcov(
                    &self.fit,
                    x_ref,
                    vt,
                    lags,
                    cluster_ways.as_deref(),
                    small_sample_correction,
                )?)
            }
            None => None,
        };
        let active = recomputed.as_ref().unwrap_or(&self.fit);
        let crit = if active.df_resid.is_finite() && active.df_resid > 0.0 {
            StudentT::new(active.df_resid)
                .map_err(so_err)?
                .isf(0.5 * alpha)
        } else {
            norm_isf(0.5 * alpha)
        };
        let lower: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b - crit * se)
            .collect();
        let upper: Vec<f64> = active
            .coefficients
            .iter()
            .zip(active.std_errors.iter())
            .map(|(&b, &se)| b + crit * se)
            .collect();
        confint_matrix(&active.col_names, &lower, &upper, level)
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.fitted)?.into())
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
        let n_active = if self.fit.n_active > 0 {
            self.fit.n_active
        } else {
            self.fit.n_obs
        };
        let n_eff = if self.fit.n_eff > 0.0 {
            self.fit.n_eff
        } else {
            self.fit.n_obs as f64
        };
        let mut out = OwnedListSexp::new(18, true)?;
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
            "df_model",
            OwnedRealSexp::try_from_scalar(self.fit.df_model)?,
        )?;
        out.set_name_and_value(
            3,
            "df_resid",
            OwnedRealSexp::try_from_scalar(self.fit.df_resid)?,
        )?;
        out.set_name_and_value(
            4,
            "r_squared",
            OwnedRealSexp::try_from_scalar(self.fit.r_squared)?,
        )?;
        out.set_name_and_value(
            5,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(self.fit.adj_r_squared)?,
        )?;
        out.set_name_and_value(6, "sigma", OwnedRealSexp::try_from_scalar(self.fit.sigma)?)?;
        out.set_name_and_value(
            7,
            "f_statistic",
            OwnedRealSexp::try_from_scalar(self.fit.f_statistic)?,
        )?;
        out.set_name_and_value(
            8,
            "f_p_value",
            OwnedRealSexp::try_from_scalar(self.fit.f_p_value)?,
        )?;
        out.set_name_and_value(
            9,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(10, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(11, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(12, "rss", OwnedRealSexp::try_from_scalar(self.fit.rss)?)?;
        out.set_name_and_value(
            13,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(self.fit.vcov_kind.to_string())?,
        )?;
        out.set_name_and_value(
            14,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            15,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_obs_raw))?,
        )?;
        out.set_name_and_value(
            16,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_active))?,
        )?;
        out.set_name_and_value(17, "n_eff", OwnedRealSexp::try_from_scalar(n_eff)?)?;
        Ok(out.into())
    }

    fn summary_text(
        &self,
        vcov_type: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        small_sample_correction: Option<bool>,
        x_mat: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let recomputed = match vcov_type {
            Some(vt) => {
                let x_ref = self.resolve_x_ref(x_mat.as_ref())?;
                let cluster_ways = subset_cluster_ways(
                    cluster,
                    self.kept_rows.as_deref(),
                    self.orig_nrows,
                    self.fit.n_obs,
                )?;
                Some(apply_ols_vcov(
                    &self.fit,
                    x_ref,
                    vt,
                    lags,
                    cluster_ways.as_deref(),
                    small_sample_correction,
                )?)
            }
            None => None,
        };
        let active = recomputed.as_ref().unwrap_or(&self.fit);
        let text = active.summary().to_string();
        Ok(OwnedStringSexp::try_from_scalar(&text)?.into())
    }

    fn predict_df(&self, newdata: ListSexp, interval: &str, level: f64) -> savvy::Result<Sexp> {
        let enc = self.encoding.as_ref().ok_or_else(|| {
            savvy::Error::new("predict with `newdata` data.frame requires a formula-fitted model")
        })?;
        let mut pred_enc = enc.clone();
        pred_enc.lhs = None;
        pred_enc.fe_specs.clear();
        pred_enc.iv_endog = None;
        pred_enc.iv_instruments = None;
        pred_enc.random_effects.clear();
        let table = extract_r_table(&newdata, MissingPolicy::Omit)?;
        let view = table.as_view()?;
        let dm = pred_enc
            .transform_with_policy(&view, MissingPolicy::Raise)
            .map_err(so_err)?;
        ols_prediction_to_r(&self.fit, dm.x.as_ref(), interval, level)
    }

    fn predict_matrix(&self, x_new: RealSexp, interval: &str, level: f64) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        ols_prediction_to_r(&self.fit, x_ref, interval, level)
    }
}

#[savvy]
pub(crate) struct GlmHandle {
    fit: GlmFit,
    y_obs: Vec<f64>,
    encoding: Option<FormulaEncoding>,
}

impl GlmHandle {
    pub(crate) fn fit_ref(&self) -> &GlmFit {
        &self.fit
    }
}

#[savvy]
impl GlmHandle {
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        family: &str,
        vcov: &str,
        missing: &str,
        nb_alpha: f64,
        tweedie_power: f64,
        scale_method: &str,
        link: Option<&str>,
        link_power: Option<f64>,
        small_sample_correction: Option<bool>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy.validate_for_estimation("so_glm").map_err(so_err)?;
        let nb_a = validate_scalar_f64(nb_alpha, "nb_alpha")?;
        let tw_p = validate_scalar_f64(tweedie_power, "tweedie_power")?;
        let lp = opt_scalar_f64(link_power, "link_power")?;
        let fam = parse_glm_family_ext(family, nb_a, tw_p)?;
        let mut cfg = GlmConfig::new(fam);
        if let Some(lk) = resolve_glm_link(link, lp)? {
            cfg = cfg.with_link(lk);
        }
        let cluster_ways = extract_opt_cluster_ways(cluster, "cluster")?;
        let tids = extract_opt_time_ids(time_ids, "time_ids")?;
        let lags_u = opt_nonneg_usize(lags, "lags")?;
        let n_groups = count_first_way_groups(cluster_ways.as_deref());
        let vcov_kind = parse_vcov_kind_ext(
            vcov,
            HacKernel::Bartlett,
            lags_u,
            n_groups,
            small_sample_correction,
            500,
            42,
        )?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        cfg = cfg.with_vcov_kind(vcov_kind);
        cfg.weights = typed_weights.clone();
        cfg.missing = policy;
        cfg.clusters = cluster_ways;
        cfg.time_ids = tids;
        cfg.scale_method = parse_scale_method(scale_method)?;

        let table = extract_r_table(&data, policy)?;
        let view = table.as_view()?;
        let fit = GlmModel::fit_formula(formula, &view, policy, &cfg).map_err(so_err)?;

        let parsed = Formula::parse(formula).map_err(so_err)?;
        let y_obs = if fit.n_obs == table.nrows {
            if let Some(Factor::Var(lhs_name)) = &parsed.lhs {
                match view.column(lhs_name) {
                    Ok(so_core::ColumnView::F64(s)) => s.to_vec(),
                    _ => {
                        let mut aux_numeric: Vec<(&str, &[f64])> = Vec::new();
                        if let Some(w_raw) = typed_weights.as_slice() {
                            aux_numeric.push(("weights", w_raw));
                        }
                        let dm = parsed
                            .materialize_with_aux(&view, policy, &aux_numeric, &[])
                            .map_err(so_err)?;
                        let y_col = dm.y.as_ref().ok_or_else(|| {
                            savvy::Error::new(
                                "so_glm requires a two-sided formula with a response variable",
                            )
                        })?;
                        col_to_vec(y_col.as_ref())
                    }
                }
            } else {
                let mut aux_numeric: Vec<(&str, &[f64])> = Vec::new();
                if let Some(w_raw) = typed_weights.as_slice() {
                    aux_numeric.push(("weights", w_raw));
                }
                let dm = parsed
                    .materialize_with_aux(&view, policy, &aux_numeric, &[])
                    .map_err(so_err)?;
                let y_col = dm.y.as_ref().ok_or_else(|| {
                    savvy::Error::new(
                        "so_glm requires a two-sided formula with a response variable",
                    )
                })?;
                col_to_vec(y_col.as_ref())
            }
        } else {
            let mut aux_numeric: Vec<(&str, &[f64])> = Vec::new();
            if let Some(w_raw) = typed_weights.as_slice() {
                aux_numeric.push(("weights", w_raw));
            }
            let dm = parsed
                .materialize_with_aux(&view, policy, &aux_numeric, &[])
                .map_err(so_err)?;
            let y_col = dm.y.as_ref().ok_or_else(|| {
                savvy::Error::new("so_glm requires a two-sided formula with a response variable")
            })?;
            col_to_vec(y_col.as_ref())
        };
        let encoding = fit.encoding.clone();

        Ok(Self {
            fit,
            y_obs,
            encoding,
        })
    }

    fn fit_matrix(
        x: RealSexp,
        y: RealSexp,
        family: &str,
        vcov: &str,
        missing: &str,
        nb_alpha: f64,
        tweedie_power: f64,
        scale_method: &str,
        col_names: Option<StringSexp>,
        link: Option<&str>,
        link_power: Option<f64>,
        small_sample_correction: Option<bool>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let policy = parse_missing_policy(missing)?;
        policy
            .validate_for_estimation("so_glm_fit")
            .map_err(so_err)?;
        let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
        let x_ref = x_mat.as_mat_ref();
        let y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
        let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
        let nb_a = validate_scalar_f64(nb_alpha, "nb_alpha")?;
        let tw_p = validate_scalar_f64(tweedie_power, "tweedie_power")?;
        let lp = opt_scalar_f64(link_power, "link_power")?;
        let fam = parse_glm_family_ext(family, nb_a, tw_p)?;
        let mut cfg = GlmConfig::new(fam);
        if let Some(lk) = resolve_glm_link(link, lp)? {
            cfg = cfg.with_link(lk);
        }
        let cluster_ways = extract_opt_cluster_ways(cluster, "cluster")?;
        let tids = extract_opt_time_ids(time_ids, "time_ids")?;
        let lags_u = opt_nonneg_usize(lags, "lags")?;
        let n_groups = count_first_way_groups(cluster_ways.as_deref());
        let vcov_kind = parse_vcov_kind_ext(
            vcov,
            HacKernel::Bartlett,
            lags_u,
            n_groups,
            small_sample_correction,
            500,
            42,
        )?;
        cfg = cfg.with_vcov_kind(vcov_kind);
        cfg.weights = typed_weights.clone();
        cfg.missing = policy;
        cfg.clusters = cluster_ways;
        cfg.time_ids = tids;
        cfg.scale_method = parse_scale_method(scale_method)?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let fit = GlmModel::fit(x_ref, &y_vec, &cfg, names.as_deref()).map_err(so_err)?;
        let y_obs = if policy == MissingPolicy::Omit && fit.n_obs < y_vec.len() {
            let kept = compute_matrix_kept_rows(x_ref, &y_vec, &typed_weights, policy)?;
            kept.into_iter().map(|i| y_vec[i]).collect()
        } else {
            y_vec
        };

        Ok(Self {
            fit,
            y_obs,
            encoding: None,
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
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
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
            OwnedStringSexp::try_from_scalar(self.fit.vcov_kind.to_string())?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .coefficients
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
            .collect();
        confint_matrix(&self.fit.col_names, &lower, &upper, level)
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.mu)?.into())
    }

    fn linear_predictors(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.eta)?.into())
    }

    fn residuals(&self, resid_type: &str) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = match resid_type.to_ascii_lowercase().as_str() {
            "deviance" => self.fit.deviance_residuals.clone(),
            "pearson" => self.fit.pearson_residuals.clone(),
            "working" => self.fit.working_residuals.clone(),
            "response" => self
                .y_obs
                .iter()
                .zip(self.fit.mu.iter())
                .map(|(&yi, &mui)| yi - mui)
                .collect(),
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid GLM residual type `{other}` (expected 'deviance', 'pearson', 'working', or 'response')"
                )));
            }
        };
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let n_obs_raw = if self.fit.n_obs_raw > 0 {
            self.fit.n_obs_raw
        } else {
            self.fit.n_obs
        };
        let n_active = if self.fit.n_active > 0 {
            self.fit.n_active
        } else {
            self.fit.n_obs
        };
        let n_eff = if self.fit.n_eff > 0.0 {
            self.fit.n_eff
        } else {
            self.fit.n_obs as f64
        };
        let mut out = OwnedListSexp::new(18, true)?;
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
            "df_resid",
            OwnedRealSexp::try_from_scalar(self.fit.df_resid)?,
        )?;
        out.set_name_and_value(
            3,
            "deviance",
            OwnedRealSexp::try_from_scalar(self.fit.deviance)?,
        )?;
        out.set_name_and_value(
            4,
            "null_deviance",
            OwnedRealSexp::try_from_scalar(self.fit.null_deviance)?,
        )?;
        out.set_name_and_value(
            5,
            "pearson_chi2",
            OwnedRealSexp::try_from_scalar(self.fit.pearson_chi2)?,
        )?;
        out.set_name_and_value(6, "scale", OwnedRealSexp::try_from_scalar(self.fit.scale)?)?;
        out.set_name_and_value(
            7,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(8, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(9, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(10, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            11,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.iterations))?,
        )?;
        out.set_name_and_value(
            12,
            "family",
            OwnedStringSexp::try_from_scalar(format!("{:?}", self.fit.family))?,
        )?;
        out.set_name_and_value(
            13,
            "link",
            OwnedStringSexp::try_from_scalar(format!("{:?}", self.fit.link))?,
        )?;
        out.set_name_and_value(
            14,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.fit.weight_kind))?,
        )?;
        out.set_name_and_value(
            15,
            "n_obs_raw",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_obs_raw))?,
        )?;
        out.set_name_and_value(
            16,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(n_active))?,
        )?;
        out.set_name_and_value(17, "n_eff", OwnedRealSexp::try_from_scalar(n_eff)?)?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.fit.summary().to_string())?.into())
    }

    fn predict_df(&self, newdata: ListSexp, pred_type: &str) -> savvy::Result<Sexp> {
        let enc = self.encoding.as_ref().ok_or_else(|| {
            savvy::Error::new("predict with `newdata` data.frame requires a formula-fitted model")
        })?;
        let mut pred_enc = enc.clone();
        pred_enc.lhs = None;
        pred_enc.fe_specs.clear();
        pred_enc.iv_endog = None;
        pred_enc.iv_instruments = None;
        pred_enc.random_effects.clear();
        let table = extract_r_table(&newdata, MissingPolicy::Omit)?;
        let view = table.as_view()?;
        let dm = pred_enc
            .transform_with_policy(&view, MissingPolicy::Raise)
            .map_err(so_err)?;
        let preds = match pred_type.to_ascii_lowercase().as_str() {
            "response" => self
                .fit
                .predict_mean(dm.x.as_ref(), dm.offset.as_deref())
                .map_err(so_err)?,
            "link" => self
                .fit
                .predict_linear(dm.x.as_ref(), dm.offset.as_deref())
                .map_err(so_err)?,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid prediction type `{other}` (expected 'response' or 'link')"
                )));
            }
        };
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_matrix(&self, x_new: RealSexp, pred_type: &str) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        let preds = match pred_type.to_ascii_lowercase().as_str() {
            "response" => self.fit.predict_mean(x_ref, None).map_err(so_err)?,
            "link" => self.fit.predict_linear(x_ref, None).map_err(so_err)?,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid prediction type `{other}` (expected 'response' or 'link')"
                )));
            }
        };
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }
}

#[savvy]
struct PenalizedHandle {
    model_kind: String,
    intercept: f64,
    coefficients: Vec<f64>,
    col_names: Vec<String>,
    lambda: f64,
    alpha: f64,
    fit_intercept: bool,
    fitted: Vec<f64>,
    residuals: Vec<f64>,
    effective_df: f64,
    converged: bool,
    n_obs: usize,
}

#[savvy]
impl PenalizedHandle {
    fn fit_ridge(
        x: RealSexp,
        y: RealSexp,
        lambda: f64,
        fit_intercept: bool,
        non_negative: bool,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let lam = validate_scalar_f64(lambda, "lambda")?;
        let fit = if non_negative {
            RidgeModel::fit_non_negative(x_ref, y_slice, lam, fit_intercept).map_err(so_err)?
        } else {
            RidgeModel::fit(x_ref, y_slice, lam, fit_intercept).map_err(so_err)?
        };
        let names = opt_string_vec(col_names)
            .or_else(|| extract_matrix_colnames(&x, x_ref.ncols()))
            .unwrap_or_else(|| (1..=x_ref.ncols()).map(|j| format!("x{j}")).collect());
        Ok(Self {
            model_kind: "ridge".to_owned(),
            intercept: fit.intercept,
            coefficients: fit.coefficients,
            col_names: names,
            lambda: fit.lambda,
            alpha: 0.0,
            fit_intercept,
            fitted: fit.fitted,
            residuals: fit.residuals,
            effective_df: fit.effective_df,
            converged: true,
            n_obs: x_ref.nrows(),
        })
    }

    fn fit_lasso(
        x: RealSexp,
        y: RealSexp,
        lambda: f64,
        alpha: f64,
        fit_intercept: bool,
        non_negative: bool,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_slice = validate_finite_real_slice("y", y.as_slice())?;
        let lam = validate_scalar_f64(lambda, "lambda")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let cfg = CoordinateDescentConfig {
            alpha: a,
            fit_intercept,
            non_negative,
            ..CoordinateDescentConfig::default()
        };
        let res = ElasticNetModel::fit(x_ref, y_slice, lam, &cfg).map_err(so_err)?;
        let n = x_ref.nrows();
        let p = x_ref.ncols();
        let mut fitted = vec![res.intercept; n];
        for j in 0..p {
            let bj = res.coef[j];
            if bj != 0.0 {
                for (i, slot) in fitted.iter_mut().enumerate() {
                    *slot += x_ref[(i, j)] * bj;
                }
            }
        }
        let residuals: Vec<f64> = y_slice
            .iter()
            .zip(fitted.iter())
            .map(|(&yi, &fi)| yi - fi)
            .collect();
        let df_nonzero = res.coef.iter().filter(|&&b| b.abs() > 1e-12).count() as f64
            + if fit_intercept { 1.0 } else { 0.0 };
        let names = opt_string_vec(col_names)
            .or_else(|| extract_matrix_colnames(&x, p))
            .unwrap_or_else(|| (1..=p).map(|j| format!("x{j}")).collect());
        let kind = if (a - 1.0).abs() < 1e-12 {
            "lasso"
        } else {
            "elastic_net"
        };
        Ok(Self {
            model_kind: kind.to_owned(),
            intercept: res.intercept,
            coefficients: res.coef,
            col_names: names,
            lambda: res.lambda,
            alpha: a,
            fit_intercept,
            fitted,
            residuals,
            effective_df: df_nonzero,
            converged: res.converged,
            n_obs: n,
        })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        if self.fit_intercept {
            let mut vals = Vec::with_capacity(self.coefficients.len() + 1);
            let mut names = Vec::with_capacity(self.col_names.len() + 1);
            vals.push(self.intercept);
            names.push("(Intercept)".to_owned());
            vals.extend_from_slice(&self.coefficients);
            names.extend(self.col_names.iter().cloned());
            named_real_vec(&vals, &names)
        } else {
            named_real_vec(&self.coefficients, &self.col_names)
        }
    }

    fn fitted(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fitted)?.into())
    }

    fn residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.residuals)?.into())
    }

    fn predict_matrix(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "newdata")?;
        if x_ref.ncols() != self.coefficients.len() {
            return Err(savvy::Error::new(format!(
                "newdata column count ({}) does not match predictor count ({})",
                x_ref.ncols(),
                self.coefficients.len()
            )));
        }
        let n = x_ref.nrows();
        let mut pred = vec![self.intercept; n];
        for (j, &bj) in self.coefficients.iter().enumerate() {
            if bj != 0.0 {
                for (i, slot) in pred.iter_mut().enumerate() {
                    *slot += x_ref[(i, j)] * bj;
                }
            }
        }
        Ok(OwnedRealSexp::try_from_slice(&pred)?.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "model_kind",
            OwnedStringSexp::try_from_scalar(&self.model_kind)?,
        )?;
        out.set_name_and_value(
            1,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.n_obs))?,
        )?;
        out.set_name_and_value(2, "lambda", OwnedRealSexp::try_from_scalar(self.lambda)?)?;
        out.set_name_and_value(3, "alpha", OwnedRealSexp::try_from_scalar(self.alpha)?)?;
        out.set_name_and_value(
            4,
            "effective_df",
            OwnedRealSexp::try_from_scalar(self.effective_df)?,
        )?;
        out.set_name_and_value(5, "converged", scalar_bool(self.converged)?)?;
        Ok(out.into())
    }
}

// ============================================================================
// 1. Extended linear models & unified covariance / wild cluster bootstrap
// ============================================================================

#[savvy]
fn rs_reg_fit_wls(
    x: RealSexp,
    y: RealSexp,
    weights: RealSexp,
    weight_type: &str,
    missing: &str,
    vcov_kind: &str,
    hac_kernel: &str,
    clip_psd: bool,
    n_boot: i32,
    seed: i32,
    pred_alpha: f64,
    col_names: Option<StringSexp>,
    clusters: Option<Sexp>,
    time_ids: Option<Sexp>,
    hac_lags: Option<i32>,
    x_new: Option<RealSexp>,
    small_sample_correction: Option<bool>,
) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    policy.validate_for_estimation("so_wls").map_err(so_err)?;
    let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
    let x_ref = x_mat.as_mat_ref();
    let y_vec = extract_real_vec_for_policy(&y, "y", policy)?;
    let w_vec = extract_real_vec_for_policy(&weights, "weights", policy)?;
    let typed_weights = parse_weights(Some(w_vec), Some(weight_type))?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cluster_ways = extract_opt_cluster_ways(clusters, "cluster")?;
    let tids = extract_opt_time_ids(time_ids, "time_ids")?;
    let lags_u = opt_nonneg_usize(hac_lags, "lags")?;
    let kernel = parse_hac_kernel(hac_kernel)?;
    let n_boot_u = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let alpha_v = validate_scalar_f64(pred_alpha, "pred_alpha")?;
    let n_groups = count_first_way_groups(cluster_ways.as_deref());
    let kind = parse_vcov_kind_ext(
        vcov_kind,
        kernel,
        lags_u,
        n_groups,
        small_sample_correction,
        n_boot_u,
        seed_u,
    )?;
    let ways_refs: Vec<&[usize]> = cluster_ways
        .as_deref()
        .map(|w| w.iter().map(Vec::as_slice).collect())
        .unwrap_or_default();
    let req = build_linear_vcov_request(
        kind,
        cluster_ways.as_deref(),
        &ways_refs,
        tids.as_deref(),
        lags_u,
        clip_psd,
        false,
    )?;

    let fit = WlsModel::fit_weighted(
        x_ref,
        &y_vec,
        &typed_weights,
        policy,
        Some(&req),
        names.as_deref(),
    )
    .map_err(so_err)?;
    let preds = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(
                fit.predict_with_intervals(xn_ref, alpha_v)
                    .map_err(so_err)?,
            )
        }
        None => None,
    };
    linear_fit_to_r(fit, preds)
}

#[savvy]
fn rs_reg_fit_gls(
    x: RealSexp,
    y: RealSexp,
    sigma: RealSexp,
    vcov_kind: &str,
    hac_kernel: &str,
    clip_psd: bool,
    n_boot: i32,
    seed: i32,
    pred_alpha: f64,
    col_names: Option<StringSexp>,
    clusters: Option<Sexp>,
    time_ids: Option<Sexp>,
    hac_lags: Option<i32>,
    x_new: Option<RealSexp>,
    small_sample_correction: Option<bool>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let s_ref = real_matrix_as_mat_ref(&sigma, "sigma")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cluster_ways = extract_opt_cluster_ways(clusters, "cluster")?;
    let tids = extract_opt_time_ids(time_ids, "time_ids")?;
    let lags_u = opt_nonneg_usize(hac_lags, "lags")?;
    let kernel = parse_hac_kernel(hac_kernel)?;
    let n_boot_u = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let alpha_v = validate_scalar_f64(pred_alpha, "pred_alpha")?;
    let n_groups = count_first_way_groups(cluster_ways.as_deref());
    let kind = parse_vcov_kind_ext(
        vcov_kind,
        kernel,
        lags_u,
        n_groups,
        small_sample_correction,
        n_boot_u,
        seed_u,
    )?;

    let base = GlsModel::fit(x_ref, y_s, s_ref, names.as_deref()).map_err(so_err)?;
    let fit = apply_linear_vcov(
        base,
        x_ref,
        kind,
        cluster_ways.as_deref(),
        tids.as_deref(),
        lags_u,
        clip_psd,
    )?;
    let preds = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(
                fit.predict_with_intervals(xn_ref, alpha_v)
                    .map_err(so_err)?,
            )
        }
        None => None,
    };
    linear_fit_to_r(fit, preds)
}

#[savvy]
fn rs_reg_fit_glsar(
    x: RealSexp,
    y: RealSexp,
    rho_order: i32,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let order_u = validate_positive_usize(rho_order, "rho_order")?;
    let max_iter_u = validate_positive_usize(max_iter, "max_iter")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let res = GlsarModel::fit(x_ref, y_s, order_u, max_iter_u, tol_v).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "fit", linear_fit_to_r(res.fit, None)?)?;
    out.set_name_and_value(1, "rho", OwnedRealSexp::try_from_slice(&res.rho)?)?;
    out.set_name_and_value(
        2,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(3, "converged", scalar_bool(res.converged)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_restricted_ls(
    x: RealSexp,
    y: RealSexp,
    r_mat: RealSexp,
    q_vec: RealSexp,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let r_ref = real_matrix_as_mat_ref(&r_mat, "r_mat")?;
    let q_s = validate_finite_real_slice("q_vec", q_vec.as_slice())?;
    let fit = RestrictedLsModel::fit(x_ref, y_s, r_ref, q_s).map_err(so_err)?;

    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(
        1,
        "lagrange_multipliers",
        OwnedRealSexp::try_from_slice(&fit.lagrange_multipliers)?,
    )?;
    out.set_name_and_value(2, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        3,
        "std_errors",
        OwnedRealSexp::try_from_slice(&fit.std_errors)?,
    )?;
    out.set_name_and_value(4, "t_values", OwnedRealSexp::try_from_slice(&fit.t_values)?)?;
    out.set_name_and_value(5, "p_values", OwnedRealSexp::try_from_slice(&fit.p_values)?)?;
    out.set_name_and_value(6, "conf_int", conf_ints_to_r_matrix(&fit.conf_int, None)?)?;
    out.set_name_and_value(7, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    out.set_name_and_value(
        8,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(9, "rss", OwnedRealSexp::try_from_scalar(fit.rss)?)?;
    out.set_name_and_value(10, "sigma", OwnedRealSexp::try_from_scalar(fit.sigma)?)?;
    out.set_name_and_value(
        11,
        "df_resid",
        OwnedRealSexp::try_from_scalar(fit.df_resid)?,
    )?;
    out.set_name_and_value(
        12,
        "restriction_test",
        hypothesis_test_to_r(fit.restriction_test)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_rolling_ols(
    x: RealSexp,
    y: RealSexp,
    window: i32,
    missing: &str,
    weights: Option<RealSexp>,
    min_n_obs: Option<i32>,
) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    let window_u = validate_positive_usize(window, "window")?;
    let min_n = opt_pos_usize(min_n_obs, "min_n_obs")?;
    let w_vec = opt_real_vec(weights, "weights")?;
    let cfg = RollingOlsConfig {
        missing_policy: policy,
        weights: w_vec,
        min_n_obs: min_n,
    };

    let res = if policy == MissingPolicy::Raise {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        RollingOls::fit_with_config(x_ref, y_s, window_u, &cfg).map_err(so_err)?
    } else {
        let dim = x
            .get_dim()
            .ok_or_else(|| savvy::Error::new("`x` must be a 2D numeric matrix"))?;
        if dim.len() != 2 {
            return Err(savvy::Error::new(format!(
                "`x` must be a 2D matrix, got {}D array",
                dim.len()
            )));
        }
        let nrow = validate_positive_usize(dim[0], "nrow(x)")?;
        let ncol = validate_positive_usize(dim[1], "ncol(x)")?;
        let x_buf = process_real_slice("x", x.as_slice(), MissingPolicy::Propagate)?;
        let y_buf = process_real_slice("y", y.as_slice(), MissingPolicy::Propagate)?;
        let x_ref = mat_ref_col_major(&x_buf, nrow, ncol).map_err(so_err)?;
        RollingOls::fit_with_config(x_ref, &y_buf, window_u, &cfg).map_err(so_err)?
    };

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "params",
        mat_to_r_matrix(res.params.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "std_errors",
        mat_to_r_matrix(res.std_errors.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "r_squared",
        OwnedRealSexp::try_from_slice(&res.r_squared)?,
    )?;
    out.set_name_and_value(3, "sigma", OwnedRealSexp::try_from_slice(&res.sigma)?)?;
    out.set_name_and_value(4, "rank", usize_slice_to_r_int(&res.rank)?)?;
    out.set_name_and_value(5, "n_obs", usize_slice_to_r_int(&res.n_obs)?)?;
    out.set_name_and_value(
        6,
        "window",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.window))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_recursive_ls(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let res = RecursiveLs::fit(x_ref, y_s).map_err(so_err)?;

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "start_index",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.start_index))?,
    )?;
    out.set_name_and_value(
        1,
        "params",
        mat_to_r_matrix(res.params.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "recursive_residuals",
        OwnedRealSexp::try_from_slice(&res.recursive_residuals)?,
    )?;
    out.set_name_and_value(3, "cusum", OwnedRealSexp::try_from_slice(&res.cusum)?)?;
    out.set_name_and_value(
        4,
        "cusum_upper_5pct",
        OwnedRealSexp::try_from_slice(&res.cusum_upper_5pct)?,
    )?;
    out.set_name_and_value(
        5,
        "cusum_lower_5pct",
        OwnedRealSexp::try_from_slice(&res.cusum_lower_5pct)?,
    )?;
    out.set_name_and_value(
        6,
        "cusum_squares",
        OwnedRealSexp::try_from_slice(&res.cusum_squares)?,
    )?;
    out.set_name_and_value(
        7,
        "cusum_rejects_5pct",
        scalar_bool(res.cusum_rejects_5pct)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_compute_sandwich_vcov(
    x: RealSexp,
    resid: RealSexp,
    vcov_kind: &str,
    hac_kernel: &str,
    clip_psd: bool,
    n_boot: i32,
    seed: i32,
    clusters: Option<Sexp>,
    time_ids: Option<Sexp>,
    hac_lags: Option<i32>,
    weights: Option<RealSexp>,
    small_sample_correction: Option<bool>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let r_s = validate_finite_real_slice("resid", resid.as_slice())?;
    let w_vec = opt_real_vec(weights, "weights")?;
    let cluster_ways = extract_opt_cluster_ways(clusters, "cluster")?;
    let tids = extract_opt_time_ids(time_ids, "time_ids")?;
    let lags_u = opt_nonneg_usize(hac_lags, "lags")?;
    let kernel = parse_hac_kernel(hac_kernel)?;
    let n_boot_u = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let n_groups = count_first_way_groups(cluster_ways.as_deref());
    let kind = parse_vcov_kind_ext(
        vcov_kind,
        kernel,
        lags_u,
        n_groups,
        small_sample_correction,
        n_boot_u,
        seed_u,
    )?;

    let ways_refs: Vec<&[usize]>;
    let cluster = if matches!(kind, VcovKind::Clustered { .. }) {
        let ways = cluster_ways.as_deref().ok_or_else(|| {
            savvy::Error::new("vcov = 'Cluster' requires a non-NULL `cluster` vector or list")
        })?;
        if ways.len() == 1 {
            Some(ClusterSpec::OneWay(&ways[0]))
        } else {
            ways_refs = ways.iter().map(Vec::as_slice).collect();
            Some(ClusterSpec::MultiWay(ways_refs))
        }
    } else if matches!(kind, VcovKind::DriscollKraay { .. }) {
        let t = tids.as_deref().ok_or_else(|| {
            savvy::Error::new("vcov = 'DriscollKraay' requires a non-NULL `time_ids` vector")
        })?;
        Some(ClusterSpec::DriscollKraay {
            time_ids: t,
            lags: lags_u,
        })
    } else {
        None
    };

    let vcov = compute_linear_sandwich_vcov(x_ref, r_s, w_vec.as_deref(), kind, cluster, clip_psd)
        .map_err(so_err)?;
    let col_names = extract_matrix_colnames(&x, x_ref.ncols());
    mat_to_r_matrix(vcov.as_ref(), col_names.as_deref(), col_names.as_deref())
}

#[savvy]
fn rs_reg_compute_sandwich_vcov_from_scores(
    bread: RealSexp,
    scores: RealSexp,
    vcov_kind: &str,
    hac_kernel: &str,
    clip_psd: bool,
    n_boot: i32,
    seed: i32,
    df_resid: Option<f64>,
    hat_diag: Option<RealSexp>,
    sigma2: Option<f64>,
    clusters: Option<Sexp>,
    time_ids: Option<Sexp>,
    hac_lags: Option<i32>,
    weights: Option<RealSexp>,
    small_sample_correction: Option<bool>,
) -> savvy::Result<Sexp> {
    let b_ref = real_matrix_as_mat_ref(&bread, "bread")?;
    let s_ref = real_matrix_as_mat_ref(&scores, "scores")?;
    let h_vec = opt_real_vec(hat_diag, "hat_diag")?;
    let w_vec = opt_real_vec(weights, "weights")?;
    let df_opt = opt_scalar_f64(df_resid, "df_resid")?;
    let s2_opt = opt_scalar_f64(sigma2, "sigma2")?;
    let cluster_ways = extract_opt_cluster_ways(clusters, "cluster")?;
    let tids = extract_opt_time_ids(time_ids, "time_ids")?;
    let lags_u = opt_nonneg_usize(hac_lags, "lags")?;
    let kernel = parse_hac_kernel(hac_kernel)?;
    let n_boot_u = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let n_groups = count_first_way_groups(cluster_ways.as_deref());
    let kind = parse_vcov_kind_ext(
        vcov_kind,
        kernel,
        lags_u,
        n_groups,
        small_sample_correction,
        n_boot_u,
        seed_u,
    )?;
    let eff_df = df_opt.unwrap_or_else(|| s_ref.nrows().saturating_sub(b_ref.nrows()) as f64);

    let mut req = VcovRequest::new(kind, eff_df).with_clip_psd(clip_psd);
    if let Some(ref h) = h_vec {
        req = req.with_hat_diag(h);
    }
    if let Some(ref w) = w_vec {
        req = req.with_weights(w);
    }
    if let Some(s2) = s2_opt {
        req = req.with_sigma2(s2);
    }
    let ways_refs: Vec<&[usize]>;
    if matches!(kind, VcovKind::Clustered { .. }) {
        let ways = cluster_ways.as_deref().ok_or_else(|| {
            savvy::Error::new("vcov = 'Cluster' requires a non-NULL `cluster` vector or list")
        })?;
        if ways.len() == 1 {
            req = req.with_cluster(ClusterSpec::OneWay(&ways[0]));
        } else {
            ways_refs = ways.iter().map(Vec::as_slice).collect();
            req = req.with_cluster(ClusterSpec::MultiWay(ways_refs));
        }
    } else if matches!(kind, VcovKind::DriscollKraay { .. }) {
        let t = tids.as_deref().ok_or_else(|| {
            savvy::Error::new("vcov = 'DriscollKraay' requires a non-NULL `time_ids` vector")
        })?;
        req = req.with_cluster(ClusterSpec::DriscollKraay {
            time_ids: t,
            lags: lags_u,
        });
    }

    let vcov = compute_sandwich_vcov(b_ref, s_ref, &req).map_err(so_err)?;
    mat_to_r_matrix(vcov.as_ref(), None, None)
}

#[savvy]
fn rs_reg_compute_cr2_vcov(
    x: RealSexp,
    resid: RealSexp,
    clusters: Sexp,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let r_s = validate_finite_real_slice("resid", resid.as_slice())?;
    let cl = extract_group_ids(clusters, "cluster")?;
    let w_vec = opt_real_vec(weights, "weights")?;
    let res = compute_cr2_vcov(x_ref, r_s, &cl, w_vec.as_deref()).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "vcov", mat_to_r_matrix(res.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        1,
        "std_errors",
        OwnedRealSexp::try_from_slice(&res.std_errors)?,
    )?;
    out.set_name_and_value(
        2,
        "satterthwaite_df",
        OwnedRealSexp::try_from_slice(&res.satterthwaite_df)?,
    )?;
    out.set_name_and_value(
        3,
        "n_clusters",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_clusters))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_wild_cluster_bootstrap(
    x: RealSexp,
    y: RealSexp,
    clusters: Sexp,
    coef_idx: i32,
    null_val: f64,
    n_boot: i32,
    seed: i32,
    weight: &str,
    small_sample_correction: bool,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let cl = extract_group_ids(clusters, "cluster")?;
    if is_r_na_int(coef_idx) || coef_idx < 1 {
        return Err(savvy::Error::new(format!(
            "`coef_idx` must be a 1-based positive integer, got {coef_idx}"
        )));
    }
    let idx = usize::try_from(coef_idx - 1).unwrap_or(usize::MAX);
    let p = x_ref.ncols();
    if idx >= p {
        return Err(savvy::Error::new(format!(
            "`coef_idx` ({coef_idx}) out of bounds for design matrix with {p} columns"
        )));
    }
    let null_v = validate_scalar_f64(null_val, "null_val")?;
    let n_boot_u = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let mut contrast = vec![0.0_f64; p];
    contrast[idx] = 1.0;
    let cfg = WildBootstrapConfig {
        n_boot: n_boot_u,
        weight: parse_wild_weight(weight)?,
        seed: seed_u,
        small_sample_correction,
    };
    let res = wild_cluster_bootstrap(x_ref, y_s, &cl, &contrast, null_v, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(res.estimate)?)?;
    out.set_name_and_value(
        1,
        "null_value",
        OwnedRealSexp::try_from_scalar(res.null_value)?,
    )?;
    out.set_name_and_value(
        2,
        "t_observed",
        OwnedRealSexp::try_from_scalar(res.t_observed)?,
    )?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        4,
        "boot_t_stats",
        OwnedRealSexp::try_from_slice(&res.boot_t_stats)?,
    )?;
    out.set_name_and_value(
        5,
        "n_boot",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_boot))?,
    )?;
    out.set_name_and_value(
        6,
        "n_clusters",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_clusters))?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 2. Regression diagnostics
// ============================================================================

#[savvy]
fn rs_reg_breusch_pagan_test(x: RealSexp, resid: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let r_s = validate_finite_real_slice("resid", resid.as_slice())?;
    let res = breusch_pagan_test(x_ref, r_s).map_err(so_err)?;
    lm_f_test_to_r(res)
}

#[savvy]
fn rs_reg_white_test(x: RealSexp, resid: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let r_s = validate_finite_real_slice("resid", resid.as_slice())?;
    let res = white_test(x_ref, r_s).map_err(so_err)?;
    lm_f_test_to_r(res)
}

#[savvy]
fn rs_reg_durbin_watson(resid: RealSexp) -> savvy::Result<Sexp> {
    let r_s = validate_finite_real_slice("resid", resid.as_slice())?;
    let val = durbin_watson(r_s).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_reg_breusch_godfrey_test(x: RealSexp, resid: RealSexp, nlags: i32) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let r_s = validate_finite_real_slice("resid", resid.as_slice())?;
    let lags_u = validate_positive_usize(nlags, "nlags")?;
    let res = breusch_godfrey_test(x_ref, r_s, lags_u).map_err(so_err)?;
    lm_f_test_to_r(res)
}

#[savvy]
fn rs_reg_ramsey_reset_test(x: RealSexp, y: RealSexp, max_power: i32) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let mp = validate_positive_usize(max_power, "max_power")?;
    let res = ramsey_reset_test(x_ref, y_s, mp).map_err(so_err)?;
    hypothesis_test_to_r(res)
}

#[savvy]
fn rs_reg_chow_test(x: RealSexp, y: RealSexp, split_idx: i32) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let sp = validate_nonneg_usize(split_idx, "split_idx")?;
    let res = chow_test(x_ref, y_s, sp).map_err(so_err)?;
    hypothesis_test_to_r(res)
}

#[savvy]
fn rs_reg_goldfeld_quandt_test(x: RealSexp, y: RealSexp, split_frac: f64) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let sf = validate_scalar_f64(split_frac, "split_frac")?;
    let res = goldfeld_quandt_test(x_ref, y_s, sf).map_err(so_err)?;
    hypothesis_test_to_r(res)
}

#[savvy]
fn rs_reg_likelihood_ratio_test(
    ll_full: f64,
    ll_restricted: f64,
    df_diff: f64,
) -> savvy::Result<Sexp> {
    let lf = validate_scalar_f64(ll_full, "ll_full")?;
    let lr = validate_scalar_f64(ll_restricted, "ll_restricted")?;
    let df = validate_scalar_f64(df_diff, "df_diff")?;
    let res = likelihood_ratio_test(lf, lr, df).map_err(so_err)?;
    hypothesis_test_to_r(res)
}

#[savvy]
fn rs_reg_delta_method(
    params: RealSexp,
    vcov: RealSexp,
    g_vals: RealSexp,
    jac_mat: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let p_s = validate_finite_real_slice("params", params.as_slice())?;
    let v_ref = real_matrix_as_mat_ref(&vcov, "vcov")?;
    let g_vec = validate_finite_real_slice("g_vals", g_vals.as_slice())?.to_vec();
    let j_mat = real_matrix_as_mat_ref(&jac_mat, "jac_mat")?.to_owned_mat();
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let res = delta_method(
        p_s,
        v_ref,
        |_| Ok(g_vec.clone()),
        |_| Ok(j_mat.clone()),
        alpha_v,
    )
    .map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "estimates",
        OwnedRealSexp::try_from_slice(&res.estimates)?,
    )?;
    out.set_name_and_value(1, "vcov", mat_to_r_matrix(res.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        2,
        "std_errors",
        OwnedRealSexp::try_from_slice(&res.std_errors)?,
    )?;
    out.set_name_and_value(3, "z_values", OwnedRealSexp::try_from_slice(&res.z_values)?)?;
    out.set_name_and_value(4, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(5, "conf_int", conf_ints_to_r_matrix(&res.conf_int, None)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_ols_influence_diagnostics(
    x: RealSexp,
    y: RealSexp,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let w_vec = opt_real_vec(weights, "weights")?;
    let fit = match w_vec.as_deref() {
        Some(w) => WlsModel::fit(x_ref, y_s, w, None).map_err(so_err)?,
        None => OlsModel::fit(x_ref, y_s, None).map_err(so_err)?,
    };
    let dfb = dfbetas(x_ref, &fit).map_err(so_err)?;
    let covr = covratio(&fit).map_err(so_err)?;
    let int_stud = internally_studentized_residuals(&fit).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "dfbetas",
        mat_to_r_matrix(dfb.as_ref(), None, Some(&fit.col_names))?,
    )?;
    out.set_name_and_value(1, "covratio", OwnedRealSexp::try_from_slice(&covr)?)?;
    out.set_name_and_value(
        2,
        "internally_studentized_residuals",
        OwnedRealSexp::try_from_slice(&int_stud)?,
    )?;
    out.set_name_and_value(
        3,
        "studentized_residuals",
        OwnedRealSexp::try_from_slice(&fit.studentized_residuals)?,
    )?;
    out.set_name_and_value(
        4,
        "cooks_distance",
        OwnedRealSexp::try_from_slice(&fit.cooks_distance)?,
    )?;
    out.set_name_and_value(5, "dffits", OwnedRealSexp::try_from_slice(&fit.dffits)?)?;
    out.set_name_and_value(6, "hat_diag", OwnedRealSexp::try_from_slice(&fit.hat_diag)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_anova_lm_nested(x_models: ListSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let mut fits: Vec<LinearFit> = Vec::with_capacity(x_models.len());
    for (idx, (_, elem)) in x_models.iter().enumerate() {
        let r_sexp = RealSexp::try_from(elem).map_err(|_| {
            savvy::Error::new(format!(
                "x_models[[{}]] must be a 2D numeric design matrix",
                idx + 1
            ))
        })?;
        let x_ref = real_matrix_as_mat_ref(&r_sexp, &format!("x_models[[{}]]", idx + 1))?;
        fits.push(OlsModel::fit(x_ref, y_s, None).map_err(so_err)?);
    }
    let fit_refs: Vec<&LinearFit> = fits.iter().collect();
    let res = anova_lm_nested(&fit_refs).map_err(so_err)?;

    let mut rows_list = OwnedListSexp::new(res.rows.len(), false)?;
    for (idx, row) in res.rows.iter().enumerate() {
        let mut r_item = OwnedListSexp::new(6, true)?;
        r_item.set_name_and_value(0, "df_resid", OwnedRealSexp::try_from_scalar(row.df_resid)?)?;
        r_item.set_name_and_value(1, "ssr", OwnedRealSexp::try_from_scalar(row.ssr)?)?;
        match row.df_diff {
            Some(v) => {
                r_item.set_name_and_value(2, "df_diff", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => r_item.set_name_and_value(2, "df_diff", NullSexp)?,
        }
        match row.ss_diff {
            Some(v) => {
                r_item.set_name_and_value(3, "ss_diff", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => r_item.set_name_and_value(3, "ss_diff", NullSexp)?,
        }
        match row.f_statistic {
            Some(v) => {
                r_item.set_name_and_value(4, "f_statistic", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => r_item.set_name_and_value(4, "f_statistic", NullSexp)?,
        }
        match row.p_value {
            Some(v) => {
                r_item.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => r_item.set_name_and_value(5, "p_value", NullSexp)?,
        }
        rows_list.set_value(idx, r_item)?;
    }

    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(0, "rows", rows_list)?;
    out.set_name_and_value(1, "scale", OwnedRealSexp::try_from_scalar(res.scale)?)?;
    out.set_name_and_value(2, "scale_df", OwnedRealSexp::try_from_scalar(res.scale_df)?)?;
    Ok(out.into())
}

// ============================================================================
// 3. GEE & Beta regression
// ============================================================================

#[savvy]
fn rs_reg_fit_gee(
    x: RealSexp,
    y: RealSexp,
    groups: Sexp,
    family: &str,
    corr_kind: &str,
    max_iter: i32,
    tol: f64,
    link: Option<&str>,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
    link_power: Option<f64>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let gr = extract_group_ids(groups, "groups")?;
    let fam = parse_glm_family(family)?;
    let corr = parse_working_corr(corr_kind)?;
    let lp = opt_scalar_f64(link_power, "link_power")?;
    let mut cfg = GeeConfig::new(fam, corr);
    if let Some(lk) = resolve_glm_link(link, lp)? {
        cfg = cfg.with_link(lk);
    }
    cfg.max_iter = validate_positive_usize(max_iter, "max_iter")?;
    cfg.tol = validate_scalar_f64(tol, "tol")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));

    let fit = GeeModel::fit(x_ref, y_s, &gr, &cfg, names.as_deref()).map_err(so_err)?;
    let pred_mean = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_mean(xn_ref).map_err(so_err)?)
        }
        None => None,
    };

    let summary_text = fit.summary().to_string();
    let fnames = &fit.col_names;
    let mut out = OwnedListSexp::new(21, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.coefficients, fnames)?,
    )?;
    out.set_name_and_value(1, "std_errors", named_real_vec(&fit.std_errors, fnames)?)?;
    out.set_name_and_value(
        2,
        "naive_std_errors",
        named_real_vec(&fit.naive_std_errors, fnames)?,
    )?;
    out.set_name_and_value(3, "z_values", named_real_vec(&fit.z_values, fnames)?)?;
    out.set_name_and_value(4, "p_values", named_real_vec(&fit.p_values, fnames)?)?;
    out.set_name_and_value(
        5,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(fnames))?,
    )?;
    out.set_name_and_value(
        6,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(fnames), Some(fnames))?,
    )?;
    out.set_name_and_value(
        7,
        "vcov_naive",
        mat_to_r_matrix(fit.vcov_naive.as_ref(), Some(fnames), Some(fnames))?,
    )?;
    out.set_name_and_value(8, "mu", OwnedRealSexp::try_from_slice(&fit.mu)?)?;
    out.set_name_and_value(9, "scale", OwnedRealSexp::try_from_scalar(fit.scale)?)?;
    out.set_name_and_value(
        10,
        "corr_param",
        OwnedRealSexp::try_from_scalar(fit.corr_param)?,
    )?;
    out.set_name_and_value(
        11,
        "working_corr",
        mat_to_r_matrix(fit.working_corr.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(12, "qic", OwnedRealSexp::try_from_scalar(fit.qic)?)?;
    out.set_name_and_value(13, "qic_u", OwnedRealSexp::try_from_scalar(fit.qic_u)?)?;
    out.set_name_and_value(
        14,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        15,
        "n_clusters",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_clusters))?,
    )?;
    out.set_name_and_value(
        16,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(17, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(18, "col_names", OwnedStringSexp::try_from_slice(fnames)?)?;
    out.set_name_and_value(
        19,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    match pred_mean {
        Some(p) => {
            out.set_name_and_value(20, "predicted_mean", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(20, "predicted_mean", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_beta_reg(
    x: RealSexp,
    y: RealSexp,
    link: &str,
    max_iter: i32,
    tol: f64,
    alpha: f64,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = BetaRegConfig {
        link: parse_beta_link(link)?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        alpha: validate_scalar_f64(alpha, "alpha")?,
    };
    let fit = BetaRegModel::fit(x_ref, y_s, &cfg, names.as_deref()).map_err(so_err)?;
    let pred_mean = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_mean(xn_ref).map_err(so_err)?)
        }
        None => None,
    };

    let summary_text = fit.summary().to_string();
    let fnames = &fit.col_names;
    let mut out = OwnedListSexp::new(24, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        named_real_vec(&fit.coefficients, fnames)?,
    )?;
    out.set_name_and_value(1, "phi", OwnedRealSexp::try_from_scalar(fit.phi)?)?;
    out.set_name_and_value(2, "log_phi", OwnedRealSexp::try_from_scalar(fit.log_phi)?)?;
    out.set_name_and_value(3, "std_errors", named_real_vec(&fit.std_errors, fnames)?)?;
    out.set_name_and_value(4, "phi_se", OwnedRealSexp::try_from_scalar(fit.phi_se)?)?;
    out.set_name_and_value(
        5,
        "log_phi_se",
        OwnedRealSexp::try_from_scalar(fit.log_phi_se)?,
    )?;
    out.set_name_and_value(6, "z_values", named_real_vec(&fit.z_values, fnames)?)?;
    out.set_name_and_value(7, "p_values", named_real_vec(&fit.p_values, fnames)?)?;
    out.set_name_and_value(
        8,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(fnames))?,
    )?;
    out.set_name_and_value(9, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(10, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    out.set_name_and_value(
        11,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(
        12,
        "pearson_residuals",
        OwnedRealSexp::try_from_slice(&fit.pearson_residuals)?,
    )?;
    out.set_name_and_value(
        13,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(14, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(15, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(
        16,
        "pseudo_r2",
        OwnedRealSexp::try_from_scalar(fit.pseudo_r2)?,
    )?;
    out.set_name_and_value(
        17,
        "link",
        OwnedStringSexp::try_from_scalar(beta_link_name(fit.link))?,
    )?;
    out.set_name_and_value(
        18,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(19, "col_names", OwnedStringSexp::try_from_slice(fnames)?)?;
    out.set_name_and_value(
        20,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(21, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        22,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    match pred_mean {
        Some(p) => {
            out.set_name_and_value(23, "predicted_mean", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(23, "predicted_mean", NullSexp)?,
    }
    Ok(out.into())
}

// ============================================================================
// 4. Discrete choice, count & selection models
// ============================================================================

#[savvy]
fn rs_reg_fit_logit(
    x: RealSexp,
    y: RealSexp,
    ridge: f64,
    compute_ame: bool,
    compute_mem: bool,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = LogitModel::fit(x_ref, y_s, &cfg, names.as_deref()).map_err(so_err)?;
    let ame = if compute_ame {
        Some(fit.average_marginal_effects(x_ref).map_err(so_err)?)
    } else {
        None
    };
    let mem = if compute_mem {
        Some(fit.marginal_effects_at_means(x_ref).map_err(so_err)?)
    } else {
        None
    };
    let pred_proba = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_proba(xn_ref).map_err(so_err)?)
        }
        None => None,
    };
    binary_choice_to_r(fit, ame, mem, pred_proba)
}

#[savvy]
fn rs_reg_fit_probit(
    x: RealSexp,
    y: RealSexp,
    ridge: f64,
    compute_ame: bool,
    compute_mem: bool,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = ProbitModel::fit(x_ref, y_s, &cfg, names.as_deref()).map_err(so_err)?;
    let ame = if compute_ame {
        Some(fit.average_marginal_effects(x_ref).map_err(so_err)?)
    } else {
        None
    };
    let mem = if compute_mem {
        Some(fit.marginal_effects_at_means(x_ref).map_err(so_err)?)
    } else {
        None
    };
    let pred_proba = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_proba(xn_ref).map_err(so_err)?)
        }
        None => None,
    };
    binary_choice_to_r(fit, ame, mem, pred_proba)
}

#[savvy]
fn rs_reg_fit_mnlogit(
    x: RealSexp,
    y_classes: Sexp,
    ridge: f64,
    n_classes: Option<i32>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let yc = validate_nonneg_usize_sexp(y_classes, "y_classes")?;
    let k = match opt_pos_usize(n_classes, "n_classes")? {
        Some(v) => v,
        None => yc.iter().copied().max().map_or(0, |m| m + 1),
    };
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = MultinomialLogit::fit(x_ref, &yc, k, &cfg).map_err(so_err)?;
    let pred_proba = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_proba(xn_ref).map_err(so_err)?)
        }
        None => None,
    };

    let mut out = OwnedListSexp::new(14, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        mat_to_r_matrix(fit.coefficients.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "std_errors",
        mat_to_r_matrix(fit.std_errors.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "z_values",
        mat_to_r_matrix(fit.z_values.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        3,
        "p_values",
        mat_to_r_matrix(fit.p_values.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(4, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        5,
        "n_classes",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_classes))?,
    )?;
    out.set_name_and_value(
        6,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(7, "ll_null", OwnedRealSexp::try_from_scalar(fit.ll_null)?)?;
    out.set_name_and_value(
        8,
        "mcfadden_r2",
        OwnedRealSexp::try_from_scalar(fit.mcfadden_r2)?,
    )?;
    out.set_name_and_value(9, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(10, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(11, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        12,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    match pred_proba {
        Some(p) => out.set_name_and_value(
            13,
            "predicted_proba",
            mat_to_r_matrix(p.as_ref(), None, None)?,
        )?,
        None => out.set_name_and_value(13, "predicted_proba", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_ordered(
    x: RealSexp,
    y_levels: Sexp,
    link: &str,
    ridge: f64,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let yl = validate_nonneg_usize_sexp(y_levels, "y_levels")?;
    let olink = parse_ordered_link(link)?;
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = OrderedModel::fit(x_ref, &yl, olink, &cfg).map_err(so_err)?;
    let pred_proba = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_proba(xn_ref).map_err(so_err)?)
        }
        None => None,
    };

    let mut out = OwnedListSexp::new(15, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(
        1,
        "cutpoints",
        OwnedRealSexp::try_from_slice(&fit.cutpoints)?,
    )?;
    out.set_name_and_value(
        2,
        "std_errors",
        OwnedRealSexp::try_from_slice(&fit.std_errors)?,
    )?;
    out.set_name_and_value(
        3,
        "cutpoint_std_errors",
        OwnedRealSexp::try_from_slice(&fit.cutpoint_std_errors)?,
    )?;
    out.set_name_and_value(4, "z_values", OwnedRealSexp::try_from_slice(&fit.z_values)?)?;
    out.set_name_and_value(5, "p_values", OwnedRealSexp::try_from_slice(&fit.p_values)?)?;
    out.set_name_and_value(6, "conf_int", conf_ints_to_r_matrix(&fit.conf_int, None)?)?;
    out.set_name_and_value(7, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        8,
        "n_levels",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_levels))?,
    )?;
    out.set_name_and_value(
        9,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(10, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(11, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(12, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        13,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    match pred_proba {
        Some(p) => out.set_name_and_value(
            14,
            "predicted_proba",
            mat_to_r_matrix(p.as_ref(), None, None)?,
        )?,
        None => out.set_name_and_value(14, "predicted_proba", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_negbin(
    x: RealSexp,
    y: RealSexp,
    ridge: f64,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = NegBinModel::fit(x_ref, y_s, &cfg).map_err(so_err)?;
    let pred_mean = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_mean(xn_ref).map_err(so_err)?)
        }
        None => None,
    };

    let mut out = OwnedListSexp::new(14, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(1, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(
        2,
        "std_errors",
        OwnedRealSexp::try_from_slice(&fit.std_errors)?,
    )?;
    out.set_name_and_value(
        3,
        "alpha_std_error",
        OwnedRealSexp::try_from_scalar(fit.alpha_std_error)?,
    )?;
    out.set_name_and_value(4, "z_values", OwnedRealSexp::try_from_slice(&fit.z_values)?)?;
    out.set_name_and_value(5, "p_values", OwnedRealSexp::try_from_slice(&fit.p_values)?)?;
    out.set_name_and_value(6, "conf_int", conf_ints_to_r_matrix(&fit.conf_int, None)?)?;
    out.set_name_and_value(7, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        8,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(9, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(10, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(11, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        12,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    match pred_mean {
        Some(p) => {
            out.set_name_and_value(13, "predicted_mean", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(13, "predicted_mean", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_zero_inflated(
    x_count: RealSexp,
    y: RealSexp,
    kind: &str,
    ridge: f64,
    x_inflate: Option<RealSexp>,
    x_new: Option<RealSexp>,
    x_inflate_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let xc_ref = real_matrix_as_mat_ref(&x_count, "x_count")?;
    let xi_ref = match x_inflate {
        Some(ref xi) => real_matrix_as_mat_ref(xi, "x_inflate")?,
        None => xc_ref,
    };
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let zkind = parse_zero_inflated_kind(kind)?;
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = ZeroInflatedModel::fit(xc_ref, xi_ref, y_s, zkind, &cfg).map_err(so_err)?;
    let pred_mean = match x_new {
        Some(ref xn) => {
            let xnc_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            let xni_ref = match x_inflate_new {
                Some(ref xin) => real_matrix_as_mat_ref(xin, "x_inflate_new")?,
                None => xnc_ref,
            };
            Some(fit.predict_mean(xnc_ref, xni_ref).map_err(so_err)?)
        }
        None => None,
    };
    zero_inflated_to_r(fit, pred_mean)
}

#[savvy]
fn rs_reg_fit_hurdle(
    x_count: RealSexp,
    y: RealSexp,
    kind: &str,
    ridge: f64,
    x_zero: Option<RealSexp>,
    x_new: Option<RealSexp>,
    x_zero_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let xc_ref = real_matrix_as_mat_ref(&x_count, "x_count")?;
    let xz_ref = match x_zero {
        Some(ref xz) => real_matrix_as_mat_ref(xz, "x_zero")?,
        None => xc_ref,
    };
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let hkind = parse_hurdle_kind(kind)?;
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = HurdleModel::fit(xc_ref, xz_ref, y_s, hkind, &cfg).map_err(so_err)?;
    let pred_mean = match x_new {
        Some(ref xn) => {
            let xnc_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            let xnz_ref = match x_zero_new {
                Some(ref xzn) => real_matrix_as_mat_ref(xzn, "x_zero_new")?,
                None => xnc_ref,
            };
            Some(fit.predict_mean(xnc_ref, xnz_ref).map_err(so_err)?)
        }
        None => None,
    };
    let kind_str = match fit.kind {
        HurdleKind::Poisson => "poisson",
        HurdleKind::NegBin => "negbin",
    };

    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar(kind_str)?)?;
    out.set_name_and_value(
        1,
        "zero_stage",
        binary_choice_to_r(fit.zero_stage, None, None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "count_coefs",
        OwnedRealSexp::try_from_slice(&fit.count_coefs)?,
    )?;
    out.set_name_and_value(
        3,
        "count_std_errors",
        OwnedRealSexp::try_from_slice(&fit.count_std_errors)?,
    )?;
    match fit.alpha {
        Some(a) => out.set_name_and_value(4, "alpha", OwnedRealSexp::try_from_scalar(a)?)?,
        None => out.set_name_and_value(4, "alpha", NullSexp)?,
    }
    out.set_name_and_value(
        5,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(6, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(7, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(8, "converged", scalar_bool(fit.converged)?)?;
    match pred_mean {
        Some(p) => {
            out.set_name_and_value(9, "predicted_mean", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(9, "predicted_mean", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_tobit(
    x: RealSexp,
    y: RealSexp,
    ridge: f64,
    lower_bound: Option<f64>,
    upper_bound: Option<f64>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let lo = opt_scalar_f64(lower_bound, "lower_bound")?;
    let hi = opt_scalar_f64(upper_bound, "upper_bound")?;
    let ridge_v = validate_scalar_f64(ridge, "ridge")?;
    let cfg = DiscreteConfig {
        ridge: ridge_v,
        ..DiscreteConfig::default()
    };
    let fit = TobitModel::fit(x_ref, y_s, lo, hi, &cfg).map_err(so_err)?;
    let pred_latent = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_latent(xn_ref).map_err(so_err)?)
        }
        None => None,
    };

    let mut out = OwnedListSexp::new(17, true)?;
    out.set_name_and_value(
        0,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(1, "sigma", OwnedRealSexp::try_from_scalar(fit.sigma)?)?;
    out.set_name_and_value(
        2,
        "std_errors",
        OwnedRealSexp::try_from_slice(&fit.std_errors)?,
    )?;
    out.set_name_and_value(
        3,
        "sigma_std_error",
        OwnedRealSexp::try_from_scalar(fit.sigma_std_error)?,
    )?;
    out.set_name_and_value(4, "z_values", OwnedRealSexp::try_from_slice(&fit.z_values)?)?;
    out.set_name_and_value(5, "p_values", OwnedRealSexp::try_from_slice(&fit.p_values)?)?;
    out.set_name_and_value(6, "conf_int", conf_ints_to_r_matrix(&fit.conf_int, None)?)?;
    out.set_name_and_value(7, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        8,
        "n_left_censored",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_left_censored))?,
    )?;
    out.set_name_and_value(
        9,
        "n_uncensored",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_uncensored))?,
    )?;
    out.set_name_and_value(
        10,
        "n_right_censored",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_right_censored))?,
    )?;
    out.set_name_and_value(
        11,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(12, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(13, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(14, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        15,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    match pred_latent {
        Some(p) => {
            out.set_name_and_value(16, "predicted_latent", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(16, "predicted_latent", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_heckman(
    x_outcome: RealSexp,
    z_select: RealSexp,
    y_outcome: RealSexp,
    selected: Sexp,
    col_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x_outcome, "x_outcome")?;
    let z_ref = real_matrix_as_mat_ref(&z_select, "z_select")?;
    let y_s = validate_finite_real_slice("y_outcome", y_outcome.as_slice())?;
    let sel = validate_bool_event_sexp(selected, "selected")?;
    let names =
        opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x_outcome, x_ref.ncols()));
    let fit = HeckmanTwoStep::fit(x_ref, z_ref, y_s, &sel, names.as_deref()).map_err(so_err)?;

    let summary_text = fit.summary().to_string();
    let fnames = &fit.col_names;
    let mut out = OwnedListSexp::new(15, true)?;
    out.set_name_and_value(0, "beta", OwnedRealSexp::try_from_slice(&fit.beta)?)?;
    out.set_name_and_value(
        1,
        "lambda_coef",
        OwnedRealSexp::try_from_scalar(fit.lambda_coef)?,
    )?;
    out.set_name_and_value(2, "sigma", OwnedRealSexp::try_from_scalar(fit.sigma)?)?;
    out.set_name_and_value(3, "rho", OwnedRealSexp::try_from_scalar(fit.rho)?)?;
    out.set_name_and_value(4, "gamma", OwnedRealSexp::try_from_slice(&fit.gamma)?)?;
    out.set_name_and_value(
        5,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(fnames), Some(fnames))?,
    )?;
    out.set_name_and_value(6, "std_errors", named_real_vec(&fit.std_errors, fnames)?)?;
    out.set_name_and_value(7, "z_values", named_real_vec(&fit.z_values, fnames)?)?;
    out.set_name_and_value(8, "p_values", named_real_vec(&fit.p_values, fnames)?)?;
    out.set_name_and_value(
        9,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(fnames))?,
    )?;
    out.set_name_and_value(
        10,
        "inverse_mills_ratio",
        OwnedRealSexp::try_from_slice(&fit.inverse_mills_ratio)?,
    )?;
    out.set_name_and_value(
        11,
        "n_total",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_total))?,
    )?;
    out.set_name_and_value(
        12,
        "n_selected",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_selected))?,
    )?;
    out.set_name_and_value(13, "col_names", OwnedStringSexp::try_from_slice(fnames)?)?;
    out.set_name_and_value(
        14,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 5. Robust & quantile regression
// ============================================================================

#[savvy]
fn rs_reg_fit_rlm(
    x: RealSexp,
    y: RealSexp,
    norm: &str,
    cov_type: &str,
    scale_estimator: &str,
    update_scale: bool,
    max_iter: i32,
    tol: f64,
    tuning: Option<f64>,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let tun = opt_scalar_f64(tuning, "tuning")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = RlmConfig {
        norm: parse_robust_norm(norm, tun)?,
        scale_estimator: parse_scale_estimator(scale_estimator)?,
        cov_type: parse_rlm_cov_type(cov_type)?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
        update_scale,
        alpha: 0.05,
    };
    let fit = RlmModel::fit(x_ref, y_s, &cfg, names.as_deref()).map_err(so_err)?;
    let pred = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict(xn_ref).map_err(so_err)?)
        }
        None => None,
    };
    rlm_fit_to_r(fit, pred)
}

#[savvy]
fn rs_reg_fit_mm(
    x: RealSexp,
    y: RealSexp,
    seed: i32,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let seed_u = validate_seed(seed)?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let fit = MmEstimator::fit(x_ref, y_s, seed_u, names.as_deref()).map_err(so_err)?;
    let pred = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict(xn_ref).map_err(so_err)?)
        }
        None => None,
    };
    rlm_fit_to_r(fit, pred)
}

#[savvy]
fn rs_reg_theil_sen_1d(x: RealSexp, y: RealSexp, alpha: f64) -> savvy::Result<Sexp> {
    let x_s = validate_finite_real_slice("x", x.as_slice())?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let res = theil_sen_1d(x_s, y_s, alpha_v).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "slope", OwnedRealSexp::try_from_scalar(res.slope)?)?;
    out.set_name_and_value(
        1,
        "intercept",
        OwnedRealSexp::try_from_scalar(res.intercept)?,
    )?;
    out.set_name_and_value(2, "slope_conf_int", conf_int_to_r(res.slope_conf_int)?)?;
    out.set_name_and_value(
        3,
        "n_pairs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_pairs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_quantreg(
    x: RealSexp,
    y: RealSexp,
    tau: f64,
    se_method: &str,
    n_boot: i32,
    seed: i32,
    tol: f64,
    max_iter: i32,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let tau_v = validate_scalar_f64(tau, "tau")?;
    let n_boot_u = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let max_iter_u = validate_positive_usize(max_iter, "max_iter")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = QuantRegConfig {
        se_method: parse_quantreg_se_method(se_method, n_boot_u, seed_u)?,
        ipm: IpmConfig {
            max_iter: max_iter_u,
            tol: tol_v,
            ..IpmConfig::default()
        },
        alpha: 0.05,
    };
    let fit = QuantRegModel::fit(x_ref, y_s, tau_v, &cfg, names.as_deref()).map_err(so_err)?;
    let pred = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict(xn_ref).map_err(so_err)?)
        }
        None => None,
    };
    quantreg_fit_to_r(fit, pred)
}

#[savvy]
fn rs_reg_fit_quantreg_multi(
    x: RealSexp,
    y: RealSexp,
    taus: RealSexp,
    se_method: &str,
    n_boot: i32,
    seed: i32,
    tol: f64,
    max_iter: i32,
    col_names: Option<StringSexp>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let t_s = validate_finite_real_slice("taus", taus.as_slice())?;
    let n_boot_u = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u = validate_seed(seed)?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let max_iter_u = validate_positive_usize(max_iter, "max_iter")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = QuantRegConfig {
        se_method: parse_quantreg_se_method(se_method, n_boot_u, seed_u)?,
        ipm: IpmConfig {
            max_iter: max_iter_u,
            tol: tol_v,
            ..IpmConfig::default()
        },
        alpha: 0.05,
    };
    let fits = QuantRegModel::fit_multi(x_ref, y_s, t_s, &cfg, names.as_deref()).map_err(so_err)?;
    let xn_ref = match x_new {
        Some(ref xn) => Some(real_matrix_as_mat_ref(xn, "x_new")?),
        None => None,
    };

    let mut list = OwnedListSexp::new(fits.len(), false)?;
    for (idx, fit) in fits.into_iter().enumerate() {
        let pred = match xn_ref {
            Some(xn) => Some(fit.predict(xn).map_err(so_err)?),
            None => None,
        };
        list.set_value(idx, quantreg_fit_to_r(fit, pred)?)?;
    }
    Ok(list.into())
}

// ============================================================================
// 6. Mixed-effects models (LMM & GLMM)
// ============================================================================

#[savvy]
fn rs_reg_fit_lmm(
    x: RealSexp,
    y: RealSexp,
    z: RealSexp,
    groups: Sexp,
    reml: bool,
    col_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let z_ref = real_matrix_as_mat_ref(&z, "z")?;
    let gr = extract_group_ids(groups, "groups")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = LmmConfig {
        reml,
        optim: OptimConfig::default(),
        alpha: 0.05,
    };
    let fit = LmmModel::fit(x_ref, y_s, z_ref, &gr, &cfg, names.as_deref()).map_err(so_err)?;
    let summary_text = fit.summary().to_string();
    let fnames = &fit.col_names;

    let mut out = OwnedListSexp::new(26, true)?;
    out.set_name_and_value(0, "beta", named_real_vec(&fit.beta, fnames)?)?;
    out.set_name_and_value(
        1,
        "vcov_beta",
        mat_to_r_matrix(fit.vcov_beta.as_ref(), Some(fnames), Some(fnames))?,
    )?;
    out.set_name_and_value(2, "std_errors", named_real_vec(&fit.std_errors, fnames)?)?;
    out.set_name_and_value(3, "t_values", named_real_vec(&fit.t_values, fnames)?)?;
    out.set_name_and_value(4, "p_values", named_real_vec(&fit.p_values, fnames)?)?;
    out.set_name_and_value(
        5,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(fnames))?,
    )?;
    out.set_name_and_value(
        6,
        "random_cov",
        mat_to_r_matrix(fit.random_cov.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(7, "sigma2", OwnedRealSexp::try_from_scalar(fit.sigma2)?)?;
    out.set_name_and_value(8, "theta", OwnedRealSexp::try_from_slice(&fit.theta)?)?;
    out.set_name_and_value(9, "blups", mat_to_r_matrix(fit.blups.as_ref(), None, None)?)?;
    out.set_name_and_value(10, "group_ids", usize_slice_to_r_int(&fit.group_ids)?)?;
    out.set_name_and_value(
        11,
        "fitted_fixed",
        OwnedRealSexp::try_from_slice(&fit.fitted_fixed)?,
    )?;
    out.set_name_and_value(
        12,
        "fitted_conditional",
        OwnedRealSexp::try_from_slice(&fit.fitted_conditional)?,
    )?;
    out.set_name_and_value(
        13,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(
        14,
        "deviance",
        OwnedRealSexp::try_from_scalar(fit.deviance)?,
    )?;
    out.set_name_and_value(15, "reml", scalar_bool(fit.reml)?)?;
    out.set_name_and_value(16, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(17, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(18, "icc", OwnedRealSexp::try_from_scalar(fit.icc)?)?;
    out.set_name_and_value(
        19,
        "r2_marginal",
        OwnedRealSexp::try_from_scalar(fit.r2_marginal)?,
    )?;
    out.set_name_and_value(
        20,
        "r2_conditional",
        OwnedRealSexp::try_from_scalar(fit.r2_conditional)?,
    )?;
    out.set_name_and_value(
        21,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        22,
        "n_groups",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_groups))?,
    )?;
    out.set_name_and_value(23, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(24, "col_names", OwnedStringSexp::try_from_slice(fnames)?)?;
    out.set_name_and_value(
        25,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_glmm(
    x: RealSexp,
    y: RealSexp,
    groups: Sexp,
    family: &str,
    n_agq: i32,
    col_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let gr = extract_group_ids(groups, "groups")?;
    let fam = parse_glmm_family(family)?;
    let agq = validate_positive_usize(n_agq, "n_agq")?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = GlmmConfig::default();
    let fit = GlmmModel::fit(x_ref, y_s, &gr, fam, agq, &cfg, names.as_deref()).map_err(so_err)?;

    let summary_text = fit.summary().to_string();
    let fnames = &fit.col_names;
    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(
        0,
        "n_agq",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_agq))?,
    )?;
    out.set_name_and_value(1, "beta", named_real_vec(&fit.beta, fnames)?)?;
    out.set_name_and_value(2, "tau", OwnedRealSexp::try_from_scalar(fit.tau)?)?;
    out.set_name_and_value(3, "tau2", OwnedRealSexp::try_from_scalar(fit.tau2)?)?;
    out.set_name_and_value(4, "blups", OwnedRealSexp::try_from_slice(&fit.blups)?)?;
    out.set_name_and_value(5, "group_ids", usize_slice_to_r_int(&fit.group_ids)?)?;
    out.set_name_and_value(6, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(7, "std_errors", named_real_vec(&fit.std_errors, fnames)?)?;
    out.set_name_and_value(8, "z_values", named_real_vec(&fit.z_values, fnames)?)?;
    out.set_name_and_value(9, "p_values", named_real_vec(&fit.p_values, fnames)?)?;
    out.set_name_and_value(
        10,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(fnames))?,
    )?;
    out.set_name_and_value(
        11,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(12, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(13, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(
        14,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        15,
        "n_groups",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_groups))?,
    )?;
    out.set_name_and_value(16, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        17,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(18, "col_names", OwnedStringSexp::try_from_slice(fnames)?)?;
    out.set_name_and_value(
        19,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 7. Penalized & debiased high-dimensional regression
// ============================================================================

#[savvy]
fn rs_reg_fit_ridge_cv(
    x: RealSexp,
    y: RealSexp,
    criterion: &str,
    fit_intercept: bool,
    non_negative: bool,
    lambdas: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let lam_vec = opt_real_vec(lambdas, "lambdas")?;
    let crit = parse_ridge_criterion(criterion)?;
    let fit = RidgeModel::fit_cv_with_options(
        x_ref,
        y_s,
        lam_vec.as_deref(),
        crit,
        fit_intercept,
        non_negative,
    )
    .map_err(so_err)?;

    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "intercept",
        OwnedRealSexp::try_from_scalar(fit.best_fit.intercept)?,
    )?;
    out.set_name_and_value(
        1,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.best_fit.coefficients)?,
    )?;
    out.set_name_and_value(
        2,
        "best_lambda",
        OwnedRealSexp::try_from_scalar(fit.best_lambda)?,
    )?;
    out.set_name_and_value(
        3,
        "effective_df",
        OwnedRealSexp::try_from_scalar(fit.best_fit.effective_df)?,
    )?;
    out.set_name_and_value(4, "gcv", OwnedRealSexp::try_from_scalar(fit.best_fit.gcv)?)?;
    out.set_name_and_value(
        5,
        "loocv",
        OwnedRealSexp::try_from_scalar(fit.best_fit.loocv)?,
    )?;
    out.set_name_and_value(
        6,
        "fitted",
        OwnedRealSexp::try_from_slice(&fit.best_fit.fitted)?,
    )?;
    out.set_name_and_value(
        7,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.best_fit.residuals)?,
    )?;
    out.set_name_and_value(8, "lambdas", OwnedRealSexp::try_from_slice(&fit.lambdas)?)?;
    out.set_name_and_value(9, "scores", OwnedRealSexp::try_from_slice(&fit.scores)?)?;
    out.set_name_and_value(
        10,
        "effective_dfs",
        OwnedRealSexp::try_from_slice(&fit.effective_dfs)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_solve_ridge_gram(
    xtx: RealSexp,
    xty: RealSexp,
    n: i32,
    lam: f64,
    non_negative: bool,
    x_mean: Option<RealSexp>,
    y_mean: Option<f64>,
) -> savvy::Result<Sexp> {
    let xtx_ref = real_matrix_as_mat_ref(&xtx, "xtx")?;
    let xty_s = validate_finite_real_slice("xty", xty.as_slice())?;
    let n_u = validate_positive_usize(n, "n")?;
    let lam_v = validate_scalar_f64(lam, "lambda")?;
    let xm_vec = opt_real_vec(x_mean, "x_mean")?;
    let ym = opt_scalar_f64(y_mean, "y_mean")?;
    let gram = GramSufficientStats {
        xtx: xtx_ref,
        xty: xty_s,
        n: n_u,
        x_mean: xm_vec.as_deref(),
        y_mean: ym,
    };
    let fit = solve_ridge_gram(&gram, lam_v, non_negative).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "intercept",
        OwnedRealSexp::try_from_scalar(fit.intercept)?,
    )?;
    out.set_name_and_value(
        1,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(2, "lambda", OwnedRealSexp::try_from_scalar(fit.lambda)?)?;
    out.set_name_and_value(
        3,
        "effective_df",
        OwnedRealSexp::try_from_scalar(fit.effective_df)?,
    )?;
    out.set_name_and_value(4, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        5,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_solve_ridge_gram_path(
    xtx: RealSexp,
    xty: RealSexp,
    n: i32,
    lambdas: RealSexp,
    non_negative: bool,
    x_mean: Option<RealSexp>,
    y_mean: Option<f64>,
) -> savvy::Result<Sexp> {
    let xtx_ref = real_matrix_as_mat_ref(&xtx, "xtx")?;
    let xty_s = validate_finite_real_slice("xty", xty.as_slice())?;
    let n_u = validate_positive_usize(n, "n")?;
    let lam_s = validate_finite_real_slice("lambdas", lambdas.as_slice())?;
    let xm_vec = opt_real_vec(x_mean, "x_mean")?;
    let ym = opt_scalar_f64(y_mean, "y_mean")?;
    let gram = GramSufficientStats {
        xtx: xtx_ref,
        xty: xty_s,
        n: n_u,
        x_mean: xm_vec.as_deref(),
        y_mean: ym,
    };
    let fits = solve_ridge_gram_path(&gram, lam_s, non_negative).map_err(so_err)?;
    let m = fits.len();
    let mut out_lambdas = Vec::with_capacity(m);
    let mut out_intercepts = Vec::with_capacity(m);
    let mut out_coefs = Vec::with_capacity(m);
    let mut out_dfs = Vec::with_capacity(m);
    let mut out_converged = Vec::with_capacity(m);
    let mut out_iterations = Vec::with_capacity(m);
    for fit in fits {
        out_lambdas.push(fit.lambda);
        out_intercepts.push(fit.intercept);
        out_coefs.push(fit.coefficients);
        out_dfs.push(fit.effective_df);
        out_converged.push(fit.converged);
        out_iterations.push(fit.iterations);
    }

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&out_lambdas)?)?;
    out.set_name_and_value(
        1,
        "intercepts",
        OwnedRealSexp::try_from_slice(&out_intercepts)?,
    )?;
    out.set_name_and_value(2, "coefficients", rows_to_r_matrix(&out_coefs)?)?;
    out.set_name_and_value(3, "effective_dfs", OwnedRealSexp::try_from_slice(&out_dfs)?)?;
    out.set_name_and_value(
        4,
        "converged",
        OwnedLogicalSexp::try_from_slice(&out_converged)?,
    )?;
    out.set_name_and_value(5, "iterations", usize_slice_to_r_int(&out_iterations)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_elastic_net_cv(
    x: RealSexp,
    y: RealSexp,
    alpha: f64,
    n_folds: i32,
    seed: i32,
    fit_intercept: bool,
    non_negative: bool,
    tol: f64,
    max_iter: i32,
    lambdas: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let lam_vec = opt_real_vec(lambdas, "lambdas")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let n_folds_u = validate_positive_usize(n_folds, "n_folds")?;
    let seed_u = validate_seed(seed)?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let max_iter_u = validate_positive_usize(max_iter, "max_iter")?;
    let cfg = CoordinateDescentConfig {
        alpha: a,
        fit_intercept,
        non_negative,
        max_iter: max_iter_u,
        tol: tol_v,
        penalty_factors: None,
    };
    let fit = ElasticNetModel::fit_cv(x_ref, y_s, lam_vec.as_deref(), n_folds_u, seed_u, &cfg)
        .map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "lambda_min",
        OwnedRealSexp::try_from_scalar(fit.lambda_min)?,
    )?;
    out.set_name_and_value(
        1,
        "lambda_1se",
        OwnedRealSexp::try_from_scalar(fit.lambda_1se)?,
    )?;
    out.set_name_and_value(2, "lambdas", OwnedRealSexp::try_from_slice(&fit.lambdas)?)?;
    out.set_name_and_value(3, "cv_mse", OwnedRealSexp::try_from_slice(&fit.cv_mse)?)?;
    out.set_name_and_value(4, "cv_se", OwnedRealSexp::try_from_slice(&fit.cv_se)?)?;
    out.set_name_and_value(
        5,
        "intercept_min",
        OwnedRealSexp::try_from_scalar(fit.fit_min.intercept)?,
    )?;
    out.set_name_and_value(
        6,
        "coef_min",
        OwnedRealSexp::try_from_slice(&fit.fit_min.coef)?,
    )?;
    out.set_name_and_value(
        7,
        "intercept_1se",
        OwnedRealSexp::try_from_scalar(fit.fit_1se.intercept)?,
    )?;
    out.set_name_and_value(
        8,
        "coef_1se",
        OwnedRealSexp::try_from_slice(&fit.fit_1se.coef)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_penalized_logit(
    x: RealSexp,
    y: RealSexp,
    lam: f64,
    alpha: f64,
    fit_intercept: bool,
    max_iter: i32,
    tol: f64,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let cfg = PenalizedLogitConfig {
        lambda: validate_scalar_f64(lam, "lambda")?,
        alpha: validate_scalar_f64(alpha, "alpha")?,
        fit_intercept,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
    };
    let fit = PenalizedLogitModel::fit(x_ref, y_s, &cfg).map_err(so_err)?;
    let pred_proba = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            Some(fit.predict_proba(xn_ref).map_err(so_err)?)
        }
        None => None,
    };

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "intercept",
        OwnedRealSexp::try_from_scalar(fit.intercept)?,
    )?;
    out.set_name_and_value(
        1,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(2, "lambda", OwnedRealSexp::try_from_scalar(fit.lambda)?)?;
    out.set_name_and_value(3, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(
        4,
        "objective",
        OwnedRealSexp::try_from_scalar(fit.objective)?,
    )?;
    out.set_name_and_value(
        5,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(
        6,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(7, "converged", scalar_bool(fit.converged)?)?;
    match pred_proba {
        Some(p) => {
            out.set_name_and_value(8, "predicted_proba", OwnedRealSexp::try_from_slice(&p)?)?
        }
        None => out.set_name_and_value(8, "predicted_proba", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_debiased_lasso(
    x: RealSexp,
    y: RealSexp,
    fit_intercept: bool,
    n_folds: i32,
    seed: i32,
    alpha: f64,
    lambda_init: Option<f64>,
    lambda_nodewise: Option<f64>,
    col_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let names = opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
    let cfg = DebiasedLassoConfig {
        fit_intercept,
        lambda_init: opt_scalar_f64(lambda_init, "lambda_init")?,
        lambda_nodewise: opt_scalar_f64(lambda_nodewise, "lambda_nodewise")?,
        n_folds: validate_positive_usize(n_folds, "n_folds")?,
        seed: validate_seed(seed)?,
        alpha: validate_scalar_f64(alpha, "alpha")?,
    };
    let fit = DebiasedLasso::fit(x_ref, y_s, &cfg, names.as_deref()).map_err(so_err)?;

    let summary_text = fit.summary().to_string();
    let fnames = &fit.col_names;
    let mut out = OwnedListSexp::new(14, true)?;
    out.set_name_and_value(
        0,
        "intercept",
        OwnedRealSexp::try_from_scalar(fit.intercept)?,
    )?;
    out.set_name_and_value(
        1,
        "lasso_coefficients",
        named_real_vec(&fit.lasso_coefficients, fnames)?,
    )?;
    out.set_name_and_value(
        2,
        "coefficients",
        named_real_vec(&fit.coefficients, fnames)?,
    )?;
    out.set_name_and_value(
        3,
        "vcov",
        mat_to_r_matrix(fit.vcov.as_ref(), Some(fnames), Some(fnames))?,
    )?;
    out.set_name_and_value(
        4,
        "theta_precision",
        mat_to_r_matrix(fit.theta_precision.as_ref(), Some(fnames), Some(fnames))?,
    )?;
    out.set_name_and_value(5, "std_errors", named_real_vec(&fit.std_errors, fnames)?)?;
    out.set_name_and_value(6, "z_values", named_real_vec(&fit.z_values, fnames)?)?;
    out.set_name_and_value(7, "p_values", named_real_vec(&fit.p_values, fnames)?)?;
    out.set_name_and_value(
        8,
        "conf_int",
        conf_ints_to_r_matrix(&fit.conf_int, Some(fnames))?,
    )?;
    out.set_name_and_value(9, "sigma", OwnedRealSexp::try_from_scalar(fit.sigma)?)?;
    out.set_name_and_value(
        10,
        "lambda_init",
        OwnedRealSexp::try_from_scalar(fit.lambda_init)?,
    )?;
    out.set_name_and_value(
        11,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(12, "col_names", OwnedStringSexp::try_from_slice(fnames)?)?;
    out.set_name_and_value(
        13,
        "summary",
        OwnedStringSexp::try_from_scalar(&summary_text)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 8. Nonparametric & GAM smoothers
// ============================================================================

#[savvy]
fn rs_reg_lowess(
    x: RealSexp,
    y: RealSexp,
    frac: f64,
    iters: i32,
    degree: i32,
) -> savvy::Result<Sexp> {
    let x_s = validate_finite_real_slice("x", x.as_slice())?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let frac_v = validate_scalar_f64(frac, "frac")?;
    let iters_u = validate_nonneg_usize(iters, "iters")?;
    let deg_u = validate_positive_usize(degree, "degree")?;
    let res = lowess(x_s, y_s, frac_v, iters_u, deg_u).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "fitted", OwnedRealSexp::try_from_slice(&res.fitted)?)?;
    out.set_name_and_value(
        1,
        "robustness_weights",
        OwnedRealSexp::try_from_slice(&res.robustness_weights)?,
    )?;
    out.set_name_and_value(2, "frac", OwnedRealSexp::try_from_scalar(res.frac)?)?;
    out.set_name_and_value(
        3,
        "iters",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iters))?,
    )?;
    out.set_name_and_value(
        4,
        "degree",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.degree))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_kernel_reg(
    x: RealSexp,
    y: RealSexp,
    kind: &str,
    kernel: &str,
    x_eval: Option<RealSexp>,
    bandwidth: Option<f64>,
) -> savvy::Result<Sexp> {
    let x_s = validate_finite_real_slice("x", x.as_slice())?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let bw = opt_scalar_f64(bandwidth, "bandwidth")?;
    let kkind = parse_kernel_reg_kind(kind)?;
    let skernel = parse_smooth_kernel(kernel)?;
    let fit = KernelReg::fit(x_s, y_s, kkind, skernel, bw).map_err(so_err)?;
    let pred = match x_eval {
        Some(ref xe) => {
            let xe_s = validate_finite_real_slice("x_eval", xe.as_slice())?;
            Some(fit.predict(xe_s).map_err(so_err)?)
        }
        None => None,
    };
    let kind_str = match fit.kind {
        KernelRegKind::NadarayaWatson => "nadaraya_watson",
        KernelRegKind::LocalLinear => "local_linear",
    };
    let kernel_str = match fit.kernel {
        SmoothKernel::Gaussian => "gaussian",
        SmoothKernel::Epanechnikov => "epanechnikov",
        SmoothKernel::Tricube => "tricube",
    };

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar(kind_str)?)?;
    out.set_name_and_value(1, "kernel", OwnedStringSexp::try_from_scalar(kernel_str)?)?;
    out.set_name_and_value(
        2,
        "bandwidth",
        OwnedRealSexp::try_from_scalar(fit.bandwidth)?,
    )?;
    out.set_name_and_value(
        3,
        "loocv_mse",
        OwnedRealSexp::try_from_scalar(fit.loocv_mse)?,
    )?;
    out.set_name_and_value(4, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    match pred {
        Some(p) => out.set_name_and_value(5, "predicted", OwnedRealSexp::try_from_slice(&p)?)?,
        None => out.set_name_and_value(5, "predicted", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_smoothing_spline(
    x: RealSexp,
    y: RealSexp,
    lam: Option<f64>,
    x_new: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_s = validate_finite_real_slice("x", x.as_slice())?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let lam_opt = opt_scalar_f64(lam, "lambda")?;
    let fit = SmoothingSpline::fit(x_s, y_s, lam_opt).map_err(so_err)?;
    let pred = match x_new {
        Some(ref xn) => {
            let xn_s = validate_finite_real_slice("x_new", xn.as_slice())?;
            Some(fit.predict(xn_s).map_err(so_err)?)
        }
        None => None,
    };

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "knots", OwnedRealSexp::try_from_slice(&fit.knots)?)?;
    out.set_name_and_value(
        1,
        "knot_values",
        OwnedRealSexp::try_from_slice(&fit.knot_values)?,
    )?;
    out.set_name_and_value(
        2,
        "second_derivs",
        OwnedRealSexp::try_from_slice(&fit.second_derivs)?,
    )?;
    out.set_name_and_value(3, "lambda", OwnedRealSexp::try_from_scalar(fit.lambda)?)?;
    out.set_name_and_value(
        4,
        "effective_df",
        OwnedRealSexp::try_from_scalar(fit.effective_df)?,
    )?;
    out.set_name_and_value(5, "gcv", OwnedRealSexp::try_from_scalar(fit.gcv)?)?;
    out.set_name_and_value(6, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    match pred {
        Some(p) => out.set_name_and_value(7, "predicted", OwnedRealSexp::try_from_slice(&p)?)?,
        None => out.set_name_and_value(7, "predicted", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_reg_fit_gam(
    x_smooths: RealSexp,
    y: RealSexp,
    family: &str,
    n_basis: i32,
    degree: i32,
    max_iter: i32,
    tol: f64,
    link: Option<&str>,
    lambdas: Option<RealSexp>,
    x_new: Option<RealSexp>,
    link_power: Option<f64>,
) -> savvy::Result<Sexp> {
    let xm_ref = real_matrix_as_mat_ref(&x_smooths, "x_smooths")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let n = xm_ref.nrows();
    let s = xm_ref.ncols();
    let smooth_vecs: Vec<Vec<f64>> = (0..s)
        .map(|j| (0..n).map(|i| xm_ref[(i, j)]).collect())
        .collect();
    let smooth_refs: Vec<&[f64]> = smooth_vecs.iter().map(Vec::as_slice).collect();

    let fam = parse_glm_family(family)?;
    let lp = opt_scalar_f64(link_power, "link_power")?;
    let parsed_link = resolve_glm_link(link, lp)?;
    let lams = opt_real_vec(lambdas, "lambdas")?;
    let cfg = GamConfig {
        n_basis: validate_positive_usize(n_basis, "n_basis")?,
        degree: validate_nonneg_usize(degree, "degree")?,
        link: parsed_link,
        lambdas: lams,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
    };
    let fit = GamModel::fit(&smooth_refs, y_s, fam, &cfg).map_err(so_err)?;
    let pred = match x_new {
        Some(ref xn) => {
            let xn_ref = real_matrix_as_mat_ref(xn, "x_new")?;
            let m = xn_ref.nrows();
            let sn = xn_ref.ncols();
            let new_vecs: Vec<Vec<f64>> = (0..sn)
                .map(|j| (0..m).map(|i| xn_ref[(i, j)]).collect())
                .collect();
            let new_refs: Vec<&[f64]> = new_vecs.iter().map(Vec::as_slice).collect();
            Some(fit.predict(&new_refs).map_err(so_err)?)
        }
        None => None,
    };

    let mut coefs_list = OwnedListSexp::new(fit.smooth_coefs.len(), false)?;
    for (idx, c) in fit.smooth_coefs.iter().enumerate() {
        coefs_list.set_value(idx, OwnedRealSexp::try_from_slice(c)?)?;
    }

    let mut out = OwnedListSexp::new(12, true)?;
    out.set_name_and_value(
        0,
        "intercept",
        OwnedRealSexp::try_from_scalar(fit.intercept)?,
    )?;
    out.set_name_and_value(1, "smooth_coefs", coefs_list)?;
    out.set_name_and_value(2, "lambdas", OwnedRealSexp::try_from_slice(&fit.lambdas)?)?;
    out.set_name_and_value(
        3,
        "edf_total",
        OwnedRealSexp::try_from_scalar(fit.edf_total)?,
    )?;
    out.set_name_and_value(
        4,
        "edf_per_smooth",
        OwnedRealSexp::try_from_slice(&fit.edf_per_smooth)?,
    )?;
    out.set_name_and_value(5, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    out.set_name_and_value(6, "eta", OwnedRealSexp::try_from_slice(&fit.eta)?)?;
    out.set_name_and_value(7, "deviance", OwnedRealSexp::try_from_scalar(fit.deviance)?)?;
    out.set_name_and_value(8, "gcv", OwnedRealSexp::try_from_scalar(fit.gcv)?)?;
    out.set_name_and_value(9, "converged", scalar_bool(fit.converged)?)?;
    out.set_name_and_value(
        10,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    match pred {
        Some(p) => out.set_name_and_value(11, "predicted", OwnedRealSexp::try_from_slice(&p)?)?,
        None => out.set_name_and_value(11, "predicted", NullSexp)?,
    }
    Ok(out.into())
}
