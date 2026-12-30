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

use std::cell::RefCell;
use std::collections::BTreeSet;

use savvy::{
    savvy, FunctionArgs, FunctionSexp, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp,
    OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp,
    TypedSexp,
};
use so_core::{HacKernel, MissingPolicy, SoError, SoResult, SoRng, VcovKind, Weights};
use so_dist::{ContinuousDist, StudentT};
use so_formula::{Factor, Formula, FormulaEncoding};
use so_linalg::{col_to_vec, mat_ref_col_major, Mat, MatRef};
use so_optim::{Bounds, CoordinateDescentConfig, GramSufficientStats, IpmConfig, OptimConfig};
use so_reg::{
    anova_lm_nested, breusch_godfrey_test, breusch_pagan_test, chow_test, compute_cr2_vcov,
    compute_linear_sandwich_vcov, compute_sandwich_vcov, covratio, delta_method, dfbetas,
    durbin_watson, flsa_1d, fraiman_muniz_depth, goldfeld_quandt_test,
    internally_studentized_residuals, knockoff_threshold, likelihood_ratio_test, lowess,
    modified_band_depth, quadrature_weights, ramsey_reset_test, register_landmark, register_srvf,
    selective_inference_lasso, selective_inference_polyhedral, solve_knockoff_s, solve_ridge_gram,
    solve_ridge_gram_path, theil_sen_1d, white_test, wild_cluster_bootstrap, BamConfig, BamFit,
    BamModel, BetaLink, BetaRegConfig, BetaRegModel, BinaryChoiceFit, ClusterSpec, DebiasedLasso,
    DebiasedLassoConfig, DiscreteConfig, ElasticNetModel, FixedXKnockoffs, FosrConfig, FosrFit,
    Fpca, FpcaConfig, FpcaFit, FunctionOnScalarReg, FunctionalPredictor, FusedLasso,
    FusedLassoConfig, FusedLassoFit, FusedLassoSolver, GamConfig, GamModel, GamSmoothingMethod,
    GamSpec, GamlssAlgorithm, GamlssConfig, GamlssFamily, GamlssFit, GamlssModel,
    GamlssParamDesign, GamlssParamSpec, GeeConfig, GeeModel, GlmConfig, GlmFit, GlmModel,
    GlmmConfig, GlmmFamily, GlmmModel, GlsModel, GlsarModel, GroupLasso, GroupLassoConfig,
    GroupLassoCvFit, GroupLassoFit, GroupLassoPathFit, HeckmanTwoStep, HurdleKind, HurdleModel,
    KernelReg, KernelRegKind, KnockoffConfig, KnockoffFdrMode, KnockoffMethod, KnockoffResult,
    KnockoffStat, LassoLambdaScale, LinearFit, LinearPrediction, LmFTestResult, LmmConfig,
    LmmModel, LogitModel, MarginalEffectsResult, McpRegression, MixedLogitConfig, MixedLogitFit,
    MixedLogitModel, MmEstimator, ModelXKnockoffs, MultinomialLogit, NegBinModel,
    NestedLogitConfig, NestedLogitFit, NestedLogitModel, NlmeConfig, NlmeFit, NlmeFunction,
    NlmeMethod, NlmeModel, NlsConfig, NlsFit, NlsFunction, NlsModel, NonconvexConfig,
    NonconvexCvFit, NonconvexFit, NonconvexMethod, NonconvexPathFit, NonconvexPenalty, OlsModel,
    OrderedLink, OrderedModel, PaceConfig, PaceFit, PenalizedLogitConfig, PenalizedLogitModel,
    PenalizedLoss, PriceParam, ProbitModel, QuadratureRule, QuantRegConfig, QuantRegFit,
    QuantRegModel, QuantRegSeMethod, RandomCoefDist, RandomCovStructure, RecursiveLs,
    RegistrationResult, RestrictedLsModel, RidgeCvCriterion, RidgeModel, RlmConfig, RlmCovType,
    RlmFit, RlmModel, RobustNorm, RollingOls, RollingOlsConfig, ScadRegression,
    ScalarOnFunctionReg, ScaleEstimator, SelectiveInferenceConfig, SmoothBasis, SmoothKernel,
    SmoothTerm, SmoothTestRow, SmoothingSpline, SofrConfig, SofrFit, SparseCurve, SparseGroupLasso,
    SparseGroupLassoConfig, SparseGroupLassoCvFit, SparseGroupLassoFit, SparseGroupLassoPathFit,
    SrvfConfig, TobitModel, VcovRequest, WildBootstrapConfig, WildBootstrapWeight, WlsModel,
    WorkingCorrelation, ZeroInflatedFit, ZeroInflatedKind, ZeroInflatedModel,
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
    classify_real, extract_group_ids, extract_matrix_colnames, extract_matrix_for_policy,
    extract_r_table, extract_real_vec_for_policy, is_r_na_int, is_r_na_logical,
    parse_missing_policy, process_real_slice, real_matrix_as_mat_ref, real_matrix_as_mat_ref_raw,
    validate_bool_event_sexp, validate_finite_real_slice, validate_nonneg_usize,
    validate_nonneg_usize_sexp, validate_positive_usize, validate_scalar_f64, validate_seed,
    RealSentinel,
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

// ============================================================================
// Shared Batch R-3 Parsing & Conversion Helpers
// ============================================================================

fn validate_one_based_index(val: i32, name: &str) -> savvy::Result<usize> {
    Ok(validate_positive_usize(val, name)? - 1)
}

fn extract_one_based_usize_vec(sexp: Sexp, name: &str) -> savvy::Result<Vec<usize>> {
    match sexp.into_typed() {
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            let mut out = Vec::with_capacity(s.len());
            for (idx, &v) in s.iter().enumerate() {
                if is_r_na_int(v) || v < 1 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain 1-based positive integers (invalid at 1-based index {})",
                        idx + 1
                    )));
                }
                out.push((v - 1) as usize);
            }
            Ok(out)
        }
        TypedSexp::Real(rv) => {
            let s = rv.as_slice();
            let mut out = Vec::with_capacity(s.len());
            for (idx, &v) in s.iter().enumerate() {
                if !v.is_finite() || v < 1.0 || v.fract() != 0.0 || v > (usize::MAX as f64) {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain 1-based positive integers (invalid at 1-based index {})",
                        idx + 1
                    )));
                }
                out.push((v as usize) - 1);
            }
            Ok(out)
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be an integer or numeric vector of 1-based indices"
        ))),
    }
}

fn usize_indices_to_r_one_based(vals: &[usize]) -> savvy::Result<Sexp> {
    let ints: Vec<i32> = vals.iter().map(|&v| usize_to_i32(v + 1)).collect();
    Ok(OwnedIntegerSexp::try_from_slice(&ints)?.into())
}

fn extract_one_based_index_groups(sexp: Sexp, name: &str) -> savvy::Result<Vec<Vec<usize>>> {
    match sexp.into_typed() {
        TypedSexp::List(list) => {
            if list.is_empty() {
                return Err(savvy::Error::new(format!(
                    "`{name}` list must not be empty"
                )));
            }
            let mut out = Vec::with_capacity(list.len());
            for (idx, (_, elem)) in list.iter().enumerate() {
                out.push(extract_one_based_usize_vec(
                    elem,
                    &format!("{name}[[{}]]", idx + 1),
                )?);
            }
            Ok(out)
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a list of 1-based integer index vectors"
        ))),
    }
}

fn find_opt_list_field(list: &ListSexp, key: &str) -> Option<Sexp> {
    for (name, sexp) in list.iter() {
        if name == key {
            if sexp.is_null() {
                return None;
            }
            return Some(sexp);
        }
    }
    None
}

fn extract_scalar_str_sexp(sexp: Sexp, name: &str) -> savvy::Result<String> {
    match sexp.into_typed() {
        TypedSexp::String(sv) => {
            let items: Vec<&str> = sv.iter().collect();
            if items.len() != 1 || items[0].is_na() {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a single non-NA character string"
                )));
            }
            Ok(items[0].to_owned())
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a single character string"
        ))),
    }
}

fn extract_scalar_bool_sexp(sexp: Sexp, name: &str) -> savvy::Result<bool> {
    match sexp.into_typed() {
        TypedSexp::Logical(lv) => {
            let raw = lv.as_slice_raw();
            if raw.len() != 1 || is_r_na_logical(raw[0]) {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a single non-NA logical value"
                )));
            }
            Ok(raw[0] != 0)
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a single logical value"
        ))),
    }
}

fn extract_scalar_i32_sexp(sexp: Sexp, name: &str) -> savvy::Result<i32> {
    match sexp.into_typed() {
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != 1 || is_r_na_int(s[0]) {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a single finite integer"
                )));
            }
            Ok(s[0])
        }
        TypedSexp::Real(rv) => {
            let s = rv.as_slice();
            if s.len() != 1
                || !s[0].is_finite()
                || s[0].fract() != 0.0
                || s[0] < f64::from(i32::MIN + 1)
                || s[0] > f64::from(i32::MAX)
            {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a single finite integer"
                )));
            }
            Ok(s[0] as i32)
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a single finite integer"
        ))),
    }
}

fn extract_scalar_f64_sexp(sexp: Sexp, name: &str) -> savvy::Result<f64> {
    match sexp.into_typed() {
        TypedSexp::Real(rv) => {
            let s = rv.as_slice();
            if s.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a single finite numeric value"
                )));
            }
            validate_scalar_f64(s[0], name)
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != 1 || is_r_na_int(s[0]) {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a single finite numeric value"
                )));
            }
            Ok(f64::from(s[0]))
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a single finite numeric value"
        ))),
    }
}

fn extract_finite_vec_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<f64>> {
    match sexp.into_typed() {
        TypedSexp::Real(rv) => Ok(validate_finite_real_slice(name, rv.as_slice())?.to_vec()),
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            let mut out = Vec::with_capacity(s.len());
            for (idx, &v) in s.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing value in `{name}` at 1-based index {}",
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

fn extract_owned_mat_sexp(sexp: Sexp, name: &str) -> savvy::Result<Mat<f64>> {
    match sexp.into_typed() {
        TypedSexp::Real(rv) => {
            let mref = real_matrix_as_mat_ref(&rv, name)?;
            Ok(mref.to_owned_mat())
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a numeric 2D matrix"
        ))),
    }
}

fn extract_string_vec_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<String>> {
    match sexp.into_typed() {
        TypedSexp::String(sv) => {
            let mut out = Vec::with_capacity(sv.len());
            for (idx, s) in sv.iter().enumerate() {
                if s.is_na() {
                    return Err(savvy::Error::new(format!(
                        "`{name}` contains NA_character_ at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(s.to_owned());
            }
            Ok(out)
        }
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be a character vector"
        ))),
    }
}

fn mat_to_owned_real_matrix(mat: MatRef<'_, f64>) -> savvy::Result<OwnedRealSexp> {
    let nrows = mat.nrows();
    let ncols = mat.ncols();
    let mut out = OwnedRealSexp::new(nrows * ncols)?;
    {
        let buf = out.as_mut_slice();
        for j in 0..ncols {
            for i in 0..nrows {
                buf[j * nrows + i] = mat[(i, j)];
            }
        }
    }
    out.set_dim(&[nrows, ncols])?;
    Ok(out)
}

fn parse_box_bounds(
    dim: usize,
    lower: Option<RealSexp>,
    upper: Option<RealSexp>,
) -> savvy::Result<Option<Bounds>> {
    if lower.is_none() && upper.is_none() {
        return Ok(None);
    }
    let lo_vec: Vec<Option<f64>> = match lower {
        None => vec![None; dim],
        Some(r) => {
            let s = r.as_slice();
            let vals: Vec<f64> = if s.len() == 1 {
                vec![s[0]; dim]
            } else if s.len() == dim {
                s.to_vec()
            } else {
                return Err(savvy::Error::new(format!(
                    "`lower` must have length 1 or {dim}, got {}",
                    s.len()
                )));
            };
            let mut out = Vec::with_capacity(dim);
            for (idx, v) in vals.into_iter().enumerate() {
                match classify_real(v) {
                    RealSentinel::Finite => out.push(Some(v)),
                    RealSentinel::Infinite if v.is_sign_negative() => out.push(None),
                    _ => {
                        return Err(savvy::Error::new(format!(
                            "invalid `lower` bound at 1-based index {}: expected finite number or -Inf",
                            idx + 1
                        )));
                    }
                }
            }
            out
        }
    };
    let hi_vec: Vec<Option<f64>> = match upper {
        None => vec![None; dim],
        Some(r) => {
            let s = r.as_slice();
            let vals: Vec<f64> = if s.len() == 1 {
                vec![s[0]; dim]
            } else if s.len() == dim {
                s.to_vec()
            } else {
                return Err(savvy::Error::new(format!(
                    "`upper` must have length 1 or {dim}, got {}",
                    s.len()
                )));
            };
            let mut out = Vec::with_capacity(dim);
            for (idx, v) in vals.into_iter().enumerate() {
                match classify_real(v) {
                    RealSentinel::Finite => out.push(Some(v)),
                    RealSentinel::Infinite if v.is_sign_positive() => out.push(None),
                    _ => {
                        return Err(savvy::Error::new(format!(
                            "invalid `upper` bound at 1-based index {}: expected finite number or +Inf",
                            idx + 1
                        )));
                    }
                }
            }
            out
        }
    };
    let pairs: Vec<(Option<f64>, Option<f64>)> = lo_vec.into_iter().zip(hi_vec).collect();
    Ok(Some(Bounds::new(pairs).map_err(so_err)?))
}

fn parse_nlme_method(name: &str) -> savvy::Result<NlmeMethod> {
    match name.to_ascii_lowercase().as_str() {
        "lindstrom_bates" | "lindstrom-bates" | "lb" | "foce" | "fo" => {
            Ok(NlmeMethod::LindstromBates)
        }
        "laplace" => Ok(NlmeMethod::Laplace),
        other => Err(savvy::Error::new(format!(
            "invalid NLME method `{other}` (expected 'lindstrom_bates' or 'laplace')"
        ))),
    }
}

fn nlme_method_name(m: NlmeMethod) -> &'static str {
    match m {
        NlmeMethod::LindstromBates => "lindstrom_bates",
        NlmeMethod::Laplace => "laplace",
    }
}

fn parse_random_cov_structure(name: &str, rank: Option<i32>) -> savvy::Result<RandomCovStructure> {
    match name.to_ascii_lowercase().as_str() {
        "unstructured" | "us" => Ok(RandomCovStructure::Unstructured),
        "diagonal" | "diag" => Ok(RandomCovStructure::Diagonal),
        "compound_symmetry" | "compound-symmetry" | "cs" => {
            Ok(RandomCovStructure::CompoundSymmetry {
                heterogeneous: false,
            })
        }
        "compound_symmetry_het" | "compound-symmetry-het" | "csh" => {
            Ok(RandomCovStructure::CompoundSymmetry {
                heterogeneous: true,
            })
        }
        "ar1" | "ar(1)" => Ok(RandomCovStructure::Ar1),
        "ornstein_uhlenbeck" | "ornstein-uhlenbeck" | "ou" => {
            Ok(RandomCovStructure::OrnsteinUhlenbeck)
        }
        "toeplitz" | "toep" => Ok(RandomCovStructure::Toeplitz),
        "reduced_rank" | "reduced-rank" | "rr" => {
            let r = match rank {
                Some(v) => validate_positive_usize(v, "cov_rank")?,
                None => 1,
            };
            Ok(RandomCovStructure::ReducedRank { rank: r })
        }
        other => Err(savvy::Error::new(format!(
            "invalid random covariance structure `{other}` (expected 'unstructured', 'diagonal', 'compound_symmetry', 'compound_symmetry_het', 'ar1', 'ornstein_uhlenbeck', 'toeplitz', or 'reduced_rank')"
        ))),
    }
}

fn random_cov_structure_name(s: RandomCovStructure) -> &'static str {
    match s {
        RandomCovStructure::Unstructured => "unstructured",
        RandomCovStructure::Diagonal => "diagonal",
        RandomCovStructure::CompoundSymmetry {
            heterogeneous: false,
        } => "compound_symmetry",
        RandomCovStructure::CompoundSymmetry {
            heterogeneous: true,
        } => "compound_symmetry_het",
        RandomCovStructure::Ar1 => "ar1",
        RandomCovStructure::OrnsteinUhlenbeck => "ornstein_uhlenbeck",
        RandomCovStructure::Toeplitz => "toeplitz",
        RandomCovStructure::ReducedRank { .. } => "reduced_rank",
    }
}

fn parse_gamlss_family(name: &str) -> savvy::Result<GamlssFamily> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "no" | "gaussian" => Ok(GamlssFamily::Normal),
        "log_normal" | "log-normal" | "lognormal" | "logno" => Ok(GamlssFamily::LogNormal),
        "gamma" | "ga" => Ok(GamlssFamily::Gamma),
        "beta" | "be" => Ok(GamlssFamily::Beta),
        "negbin2" | "nbi" | "negbin" | "nb2" | "negative_binomial" => Ok(GamlssFamily::NegBin2),
        "student_t" | "student-t" | "tf" | "t" => Ok(GamlssFamily::StudentT),
        other => Err(savvy::Error::new(format!(
            "invalid GAMLSS family `{other}` (expected 'normal', 'log_normal', 'gamma', 'beta', 'negbin2', or 'student_t')"
        ))),
    }
}

fn gamlss_family_name(f: GamlssFamily) -> &'static str {
    match f {
        GamlssFamily::Normal => "normal",
        GamlssFamily::LogNormal => "log_normal",
        GamlssFamily::Gamma => "gamma",
        GamlssFamily::Beta => "beta",
        GamlssFamily::NegBin2 => "negbin2",
        GamlssFamily::StudentT => "student_t",
    }
}

fn parse_gamlss_algorithm(name: &str) -> savvy::Result<GamlssAlgorithm> {
    match name.to_ascii_lowercase().as_str() {
        "rs" | "rigby_stasinopoulos" => Ok(GamlssAlgorithm::Rs),
        "cg" | "cole_green" => Ok(GamlssAlgorithm::Cg),
        other => Err(savvy::Error::new(format!(
            "invalid GAMLSS algorithm `{other}` (expected 'rs' or 'cg')"
        ))),
    }
}

fn gamlss_algorithm_name(a: GamlssAlgorithm) -> &'static str {
    match a {
        GamlssAlgorithm::Rs => "rs",
        GamlssAlgorithm::Cg => "cg",
    }
}

fn parse_gam_smoothing_method(name: &str) -> savvy::Result<GamSmoothingMethod> {
    match name.to_ascii_lowercase().as_str() {
        "reml" => Ok(GamSmoothingMethod::Reml),
        "ml" => Ok(GamSmoothingMethod::Ml),
        "gcv" => Ok(GamSmoothingMethod::Gcv),
        "ubre" | "cp" => Ok(GamSmoothingMethod::Ubre),
        "fixed" => Ok(GamSmoothingMethod::Fixed),
        other => Err(savvy::Error::new(format!(
            "invalid GAM smoothing method `{other}` (expected 'reml', 'ml', 'gcv', 'ubre', or 'fixed')"
        ))),
    }
}

fn gam_smoothing_method_name(m: GamSmoothingMethod) -> &'static str {
    match m {
        GamSmoothingMethod::Reml => "reml",
        GamSmoothingMethod::Ml => "ml",
        GamSmoothingMethod::Gcv => "gcv",
        GamSmoothingMethod::Ubre => "ubre",
        GamSmoothingMethod::Fixed => "fixed",
    }
}

fn parse_smooth_basis_from_list(list: &ListSexp, dim: usize) -> savvy::Result<SmoothBasis> {
    let basis_str = match find_opt_list_field(list, "basis") {
        Some(s) => extract_scalar_str_sexp(s, "basis")?,
        None => "ps".to_owned(),
    };
    match basis_str.to_ascii_lowercase().as_str() {
        "ps" | "pspline" | "p_spline" | "p-spline" => {
            let n_basis = match find_opt_list_field(list, "n_basis")
                .or_else(|| find_opt_list_field(list, "k"))
            {
                Some(s) => {
                    validate_positive_usize(extract_scalar_i32_sexp(s, "n_basis")?, "n_basis")?
                }
                None => 10,
            };
            let degree = match find_opt_list_field(list, "degree") {
                Some(s) => {
                    validate_positive_usize(extract_scalar_i32_sexp(s, "degree")?, "degree")?
                }
                None => 3,
            };
            let pen_order = match find_opt_list_field(list, "pen_order") {
                Some(s) => {
                    validate_positive_usize(extract_scalar_i32_sexp(s, "pen_order")?, "pen_order")?
                }
                None => 2,
            };
            Ok(SmoothBasis::PSpline {
                n_basis,
                degree,
                pen_order,
            })
        }
        "tp" | "thin_plate" | "thin-plate" | "tprs" => {
            let k = match find_opt_list_field(list, "k")
                .or_else(|| find_opt_list_field(list, "n_basis"))
            {
                Some(s) => validate_positive_usize(extract_scalar_i32_sexp(s, "k")?, "k")?,
                None => {
                    if dim <= 1 {
                        10
                    } else {
                        30
                    }
                }
            };
            let m = match find_opt_list_field(list, "m") {
                Some(s) => Some(validate_positive_usize(
                    extract_scalar_i32_sexp(s, "m")?,
                    "m",
                )?),
                None => None,
            };
            let max_knots = match find_opt_list_field(list, "max_knots") {
                Some(s) => {
                    validate_positive_usize(extract_scalar_i32_sexp(s, "max_knots")?, "max_knots")?
                }
                None => 2000,
            };
            Ok(SmoothBasis::ThinPlate { k, m, max_knots })
        }
        "cc" | "cyclic_cubic" | "cyclic-cubic" => {
            let k = match find_opt_list_field(list, "k")
                .or_else(|| find_opt_list_field(list, "n_basis"))
            {
                Some(s) => validate_positive_usize(extract_scalar_i32_sexp(s, "k")?, "k")?,
                None => 10,
            };
            Ok(SmoothBasis::CyclicCubic { k })
        }
        "ad" | "adaptive" => {
            let k = match find_opt_list_field(list, "k")
                .or_else(|| find_opt_list_field(list, "n_basis"))
            {
                Some(s) => validate_positive_usize(extract_scalar_i32_sexp(s, "k")?, "k")?,
                None => 20,
            };
            let penalty_basis_k = match find_opt_list_field(list, "penalty_basis_k") {
                Some(s) => validate_positive_usize(
                    extract_scalar_i32_sexp(s, "penalty_basis_k")?,
                    "penalty_basis_k",
                )?,
                None => 5,
            };
            Ok(SmoothBasis::Adaptive { k, penalty_basis_k })
        }
        "te" | "tensor_product" | "tensor-product" | "ti" | "tensor_interaction"
        | "tensor-interaction" => {
            let interaction_only = matches!(
                basis_str.to_ascii_lowercase().as_str(),
                "ti" | "tensor_interaction" | "tensor-interaction"
            );
            let marginals = match find_opt_list_field(list, "marginals") {
                Some(m_sexp) => match m_sexp.into_typed() {
                    TypedSexp::List(mlist) => {
                        let mut out = Vec::with_capacity(mlist.len());
                        for (idx, (_, elem)) in mlist.iter().enumerate() {
                            let m_item = match elem.into_typed() {
                                TypedSexp::List(l) => l,
                                _ => {
                                    return Err(savvy::Error::new(format!(
                                        "tensor marginal[[{}]] must be a list",
                                        idx + 1
                                    )));
                                }
                            };
                            out.push(parse_smooth_basis_from_list(&m_item, 1)?);
                        }
                        out
                    }
                    _ => {
                        return Err(savvy::Error::new(
                            "`marginals` in tensor smooth spec must be a list",
                        ));
                    }
                },
                None => {
                    let count = dim.max(2);
                    vec![SmoothBasis::p_spline(10, 3, 2); count]
                }
            };
            Ok(SmoothBasis::TensorProduct {
                marginals,
                interaction_only,
            })
        }
        other => Err(savvy::Error::new(format!(
            "invalid smooth basis `{other}` (expected 'ps', 'tp', 'cc', 'te', 'ti', or 'ad')"
        ))),
    }
}

fn parse_smooth_terms_sexp(sexp: Sexp) -> savvy::Result<Vec<SmoothTerm>> {
    let list = match sexp.into_typed() {
        TypedSexp::List(l) => l,
        _ => {
            return Err(savvy::Error::new(
                "`smooth_terms` must be a list of smooth term specification lists",
            ));
        }
    };
    let mut terms = Vec::with_capacity(list.len());
    for (idx, (elem_name, elem)) in list.iter().enumerate() {
        let item = match elem.into_typed() {
            TypedSexp::List(l) => l,
            _ => {
                return Err(savvy::Error::new(format!(
                    "smooth_terms[[{}]] must be a list",
                    idx + 1
                )));
            }
        };
        let col_indices = match find_opt_list_field(&item, "cols")
            .or_else(|| find_opt_list_field(&item, "col_indices"))
        {
            Some(c) => {
                extract_one_based_usize_vec(c, &format!("smooth_terms[[{}]]$cols", idx + 1))?
            }
            None => vec![idx],
        };
        let basis = parse_smooth_basis_from_list(&item, col_indices.len())?;
        let label = match find_opt_list_field(&item, "label") {
            Some(l) => extract_scalar_str_sexp(l, "label")?,
            None if !elem_name.is_empty() => elem_name.to_owned(),
            None => format!("s{}", idx + 1),
        };
        let scale_penalty = match find_opt_list_field(&item, "scale_penalty") {
            Some(sp) => extract_scalar_bool_sexp(sp, "scale_penalty")?,
            None => true,
        };
        terms.push(SmoothTerm {
            label,
            basis,
            col_indices,
            scale_penalty,
        });
    }
    Ok(terms)
}

fn parse_random_coef_dist(name: &str) -> savvy::Result<RandomCoefDist> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "n" => Ok(RandomCoefDist::Normal),
        "log_normal" | "log-normal" | "lognormal" | "ln" => Ok(RandomCoefDist::LogNormal),
        "triangular" | "tri" | "t" => Ok(RandomCoefDist::Triangular),
        other => Err(savvy::Error::new(format!(
            "invalid random_dist `{other}` (expected 'normal', 'log_normal', or 'triangular')"
        ))),
    }
}

fn random_coef_dist_name(d: RandomCoefDist) -> &'static str {
    match d {
        RandomCoefDist::Normal => "normal",
        RandomCoefDist::LogNormal => "log_normal",
        RandomCoefDist::Triangular => "triangular",
    }
}

fn parse_penalized_loss(name: &str) -> savvy::Result<PenalizedLoss> {
    match name.to_ascii_lowercase().as_str() {
        "squared" | "gaussian" | "ls" => Ok(PenalizedLoss::Squared),
        "logistic" | "binomial" => Ok(PenalizedLoss::Logistic),
        other => Err(savvy::Error::new(format!(
            "invalid penalized loss `{other}` (expected 'squared' or 'logistic')"
        ))),
    }
}

fn penalized_loss_name(l: PenalizedLoss) -> &'static str {
    match l {
        PenalizedLoss::Squared => "squared",
        PenalizedLoss::Logistic => "logistic",
    }
}

fn parse_fused_lasso_solver(name: &str) -> savvy::Result<FusedLassoSolver> {
    match name.to_ascii_lowercase().as_str() {
        "admm" => Ok(FusedLassoSolver::Admm),
        "fista" => Ok(FusedLassoSolver::Fista),
        other => Err(savvy::Error::new(format!(
            "invalid fused lasso solver `{other}` (expected 'admm' or 'fista')"
        ))),
    }
}

fn parse_nonconvex_method(name: &str) -> savvy::Result<NonconvexMethod> {
    match name.to_ascii_lowercase().as_str() {
        "coordinate_descent" | "coordinate-descent" | "cd" => {
            Ok(NonconvexMethod::CoordinateDescent)
        }
        "lla" => Ok(NonconvexMethod::Lla),
        other => Err(savvy::Error::new(format!(
            "invalid nonconvex method `{other}` (expected 'coordinate_descent' or 'lla')"
        ))),
    }
}

fn nonconvex_penalty_name(p: NonconvexPenalty) -> &'static str {
    match p {
        NonconvexPenalty::Scad => "scad",
        NonconvexPenalty::Mcp => "mcp",
    }
}

fn parse_knockoff_method(name: &str) -> savvy::Result<KnockoffMethod> {
    match name.to_ascii_lowercase().as_str() {
        "equi" => Ok(KnockoffMethod::Equi),
        "sdp" => Ok(KnockoffMethod::Sdp),
        "asdp" => Ok(KnockoffMethod::Asdp),
        other => Err(savvy::Error::new(format!(
            "invalid knockoff method `{other}` (expected 'equi', 'sdp', or 'asdp')"
        ))),
    }
}

fn parse_knockoff_stat(name: &str) -> savvy::Result<KnockoffStat> {
    match name.to_ascii_lowercase().as_str() {
        "lasso_coef_diff" | "lasso-coef-diff" | "lcd" => Ok(KnockoffStat::LassoCoefDiff),
        "lasso_signed_max" | "lasso-signed-max" | "lsm" => Ok(KnockoffStat::LassoSignedMax),
        other => Err(savvy::Error::new(format!(
            "invalid knockoff stat `{other}` (expected 'lasso_coef_diff' or 'lasso_signed_max')"
        ))),
    }
}

fn parse_knockoff_fdr_mode(name: &str) -> savvy::Result<KnockoffFdrMode> {
    match name.to_ascii_lowercase().as_str() {
        "knockoff" => Ok(KnockoffFdrMode::Knockoff),
        "knockoff_plus" | "knockoff-plus" | "knockoff+" => Ok(KnockoffFdrMode::KnockoffPlus),
        other => Err(savvy::Error::new(format!(
            "invalid knockoff fdr_mode `{other}` (expected 'knockoff' or 'knockoff_plus')"
        ))),
    }
}

fn knockoff_fdr_mode_name(m: KnockoffFdrMode) -> &'static str {
    match m {
        KnockoffFdrMode::Knockoff => "knockoff",
        KnockoffFdrMode::KnockoffPlus => "knockoff_plus",
    }
}

fn parse_lasso_lambda_scale(name: &str) -> savvy::Result<LassoLambdaScale> {
    match name.to_ascii_lowercase().as_str() {
        "normalized_over_n" | "normalized" | "glmnet" => Ok(LassoLambdaScale::NormalizedOverN),
        "unnormalized_sum_sq" | "unnormalized" | "raw" => Ok(LassoLambdaScale::UnnormalizedSumSq),
        other => Err(savvy::Error::new(format!(
            "invalid lambda_scale `{other}` (expected 'normalized_over_n' or 'unnormalized_sum_sq')"
        ))),
    }
}

fn parse_quadrature_rule(name: &str) -> savvy::Result<QuadratureRule> {
    match name.to_ascii_lowercase().as_str() {
        "trapezoidal" | "trapz" => Ok(QuadratureRule::Trapezoidal),
        "simpson" => Ok(QuadratureRule::Simpson),
        other => Err(savvy::Error::new(format!(
            "invalid quadrature rule `{other}` (expected 'trapezoidal' or 'simpson')"
        ))),
    }
}

fn smooth_test_row_to_r(row: &SmoothTestRow) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "term_label",
        OwnedStringSexp::try_from_scalar(&row.term_label)?,
    )?;
    out.set_name_and_value(1, "edf", OwnedRealSexp::try_from_scalar(row.edf)?)?;
    out.set_name_and_value(2, "ref_df", OwnedRealSexp::try_from_scalar(row.ref_df)?)?;
    out.set_name_and_value(3, "stat", OwnedRealSexp::try_from_scalar(row.stat)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(row.p_value)?)?;
    out.set_name_and_value(5, "is_f_test", scalar_bool(row.is_f_test)?)?;
    Ok(out.into())
}

// ============================================================================
// 9. Nonlinear Least Squares (NlsModel) & Nonlinear Mixed-Effects (NlmeModel)
// ============================================================================

thread_local! {
    static NLS_CALLBACKS: RefCell<Option<(FunctionSexp, Option<FunctionSexp>)>> =
        const { RefCell::new(None) };
    static NLME_CALLBACKS: RefCell<Option<(FunctionSexp, Option<FunctionSexp>)>> =
        const { RefCell::new(None) };
}

struct NlsCallbackGuard;

impl NlsCallbackGuard {
    fn install(func: FunctionSexp, jac: Option<FunctionSexp>) -> Self {
        NLS_CALLBACKS.with(|slot| {
            *slot.borrow_mut() = Some((func, jac));
        });
        Self
    }
}

impl Drop for NlsCallbackGuard {
    fn drop(&mut self) {
        NLS_CALLBACKS.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

struct NlmeCallbackGuard;

impl NlmeCallbackGuard {
    fn install(func: FunctionSexp, jac: Option<FunctionSexp>) -> Self {
        NLME_CALLBACKS.with(|slot| {
            *slot.borrow_mut() = Some((func, jac));
        });
        Self
    }
}

impl Drop for NlmeCallbackGuard {
    fn drop(&mut self) {
        NLME_CALLBACKS.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

fn copy_r_vec_into(sexp: Sexp, expected: usize, out: &mut [f64], ctx: &str) -> SoResult<()> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != expected {
                return Err(SoError::DimensionMismatch {
                    context: ctx.to_owned(),
                    expected,
                    actual: s.len(),
                });
            }
            for (dst, &v) in out.iter_mut().zip(s.iter()) {
                if !v.is_finite() {
                    return Err(SoError::NumericalInstability(format!(
                        "{ctx} returned a non-finite value"
                    )));
                }
                *dst = v;
            }
            Ok(())
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != expected {
                return Err(SoError::DimensionMismatch {
                    context: ctx.to_owned(),
                    expected,
                    actual: s.len(),
                });
            }
            for (dst, &v) in out.iter_mut().zip(s.iter()) {
                if is_r_na_int(v) {
                    return Err(SoError::NumericalInstability(format!(
                        "{ctx} returned NA_integer_"
                    )));
                }
                *dst = f64::from(v);
            }
            Ok(())
        }
        _ => Err(SoError::InvalidInput(format!(
            "{ctx} must return a numeric vector"
        ))),
    }
}

fn copy_r_mat_into(sexp: Sexp, out: &mut Mat<f64>, ctx: &str) -> SoResult<()> {
    let expected_r = out.nrows();
    let expected_c = out.ncols();
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let mref = real_matrix_as_mat_ref(&r, ctx)
                .map_err(|e| SoError::InvalidInput(format!("{ctx}: {e}")))?;
            if mref.nrows() != expected_r || mref.ncols() != expected_c {
                return Err(SoError::DimensionMismatch {
                    context: format!("{ctx} matrix dimensions"),
                    expected: expected_r * expected_c,
                    actual: mref.nrows() * mref.ncols(),
                });
            }
            for j in 0..expected_c {
                for i in 0..expected_r {
                    out[(i, j)] = mref[(i, j)];
                }
            }
            Ok(())
        }
        _ => Err(SoError::InvalidInput(format!(
            "{ctx} must return a numeric 2D matrix"
        ))),
    }
}

struct RNlsFn {
    has_jac: bool,
}

impl NlsFunction for RNlsFn {
    fn eval(&self, x: MatRef<'_, f64>, theta: &[f64], f_out: &mut [f64]) -> SoResult<()> {
        NLS_CALLBACKS.with(|slot| {
            let borrow = slot.borrow();
            let Some((ref func, _)) = *borrow else {
                return Err(SoError::InvalidInput(
                    "R NLS callback invoked outside active R thread scope".to_owned(),
                ));
            };
            let mut args = FunctionArgs::new();
            let x_sexp = mat_to_owned_real_matrix(x)
                .map_err(|e| SoError::InvalidInput(format!("NLS x arg error: {e}")))?;
            let th_sexp = OwnedRealSexp::try_from_slice(theta)
                .map_err(|e| SoError::InvalidInput(format!("NLS theta arg error: {e}")))?;
            args.add("", x_sexp)
                .map_err(|e| SoError::InvalidInput(format!("NLS args error: {e}")))?;
            args.add("", th_sexp)
                .map_err(|e| SoError::InvalidInput(format!("NLS args error: {e}")))?;
            let res = func
                .call(args)
                .map_err(|e| SoError::InvalidInput(format!("R NLS callback failed: {e}")))?;
            let sexp = Sexp(res.inner());
            let copy_res = copy_r_vec_into(sexp, x.nrows(), f_out, "R NLS callback");
            drop(res);
            copy_res
        })
    }

    fn jacobian(&self, x: MatRef<'_, f64>, theta: &[f64], jac_out: &mut Mat<f64>) -> SoResult<()> {
        if self.has_jac {
            return NLS_CALLBACKS.with(|slot| {
                let borrow = slot.borrow();
                let Some((_, Some(ref jac_fn))) = *borrow else {
                    return Err(SoError::InvalidInput(
                        "R NLS jacobian callback invoked outside active R thread scope".to_owned(),
                    ));
                };
                let mut args = FunctionArgs::new();
                let x_sexp = mat_to_owned_real_matrix(x)
                    .map_err(|e| SoError::InvalidInput(format!("NLS jac x arg error: {e}")))?;
                let th_sexp = OwnedRealSexp::try_from_slice(theta)
                    .map_err(|e| SoError::InvalidInput(format!("NLS jac theta arg error: {e}")))?;
                args.add("", x_sexp)
                    .map_err(|e| SoError::InvalidInput(format!("NLS jac args error: {e}")))?;
                args.add("", th_sexp)
                    .map_err(|e| SoError::InvalidInput(format!("NLS jac args error: {e}")))?;
                let res = jac_fn.call(args).map_err(|e| {
                    SoError::InvalidInput(format!("R NLS jacobian callback failed: {e}"))
                })?;
                let sexp = Sexp(res.inner());
                let copy_res = copy_r_mat_into(sexp, jac_out, "R NLS jacobian callback");
                drop(res);
                copy_res
            });
        }
        let n = x.nrows();
        let p = theta.len();
        let mut work = theta.to_vec();
        let mut f_plus = vec![0.0_f64; n];
        let mut f_minus = vec![0.0_f64; n];
        let scale = f64::EPSILON.cbrt();
        for j in 0..p {
            let tj = theta[j];
            let hj = scale * tj.abs().max(1.0);
            let tp = tj + hj;
            let tm = tj - hj;
            let span = tp - tm;
            work[j] = tp;
            self.eval(x, &work, &mut f_plus)?;
            work[j] = tm;
            self.eval(x, &work, &mut f_minus)?;
            work[j] = tj;
            for i in 0..n {
                let d = (f_plus[i] - f_minus[i]) / span;
                if !d.is_finite() {
                    return Err(SoError::NumericalInstability(format!(
                        "RNlsFn::jacobian non-finite entry at ({i}, {j})"
                    )));
                }
                jac_out[(i, j)] = d;
            }
        }
        Ok(())
    }
}

struct RNlmeFn {
    has_jac: bool,
}

impl NlmeFunction for RNlmeFn {
    fn eval(
        &self,
        x_g: MatRef<'_, f64>,
        beta: &[f64],
        b_g: &[f64],
        f_out: &mut [f64],
    ) -> SoResult<()> {
        NLME_CALLBACKS.with(|slot| {
            let borrow = slot.borrow();
            let Some((ref func, _)) = *borrow else {
                return Err(SoError::InvalidInput(
                    "R NLME callback invoked outside active R thread scope".to_owned(),
                ));
            };
            let mut args = FunctionArgs::new();
            let x_sexp = mat_to_owned_real_matrix(x_g)
                .map_err(|e| SoError::InvalidInput(format!("NLME x arg error: {e}")))?;
            let beta_sexp = OwnedRealSexp::try_from_slice(beta)
                .map_err(|e| SoError::InvalidInput(format!("NLME beta arg error: {e}")))?;
            let b_sexp = OwnedRealSexp::try_from_slice(b_g)
                .map_err(|e| SoError::InvalidInput(format!("NLME b arg error: {e}")))?;
            args.add("", x_sexp)
                .map_err(|e| SoError::InvalidInput(format!("NLME args error: {e}")))?;
            args.add("", beta_sexp)
                .map_err(|e| SoError::InvalidInput(format!("NLME args error: {e}")))?;
            args.add("", b_sexp)
                .map_err(|e| SoError::InvalidInput(format!("NLME args error: {e}")))?;
            let res = func
                .call(args)
                .map_err(|e| SoError::InvalidInput(format!("R NLME callback failed: {e}")))?;
            let sexp = Sexp(res.inner());
            let copy_res = copy_r_vec_into(sexp, x_g.nrows(), f_out, "R NLME callback");
            drop(res);
            copy_res
        })
    }

    fn jacobians(
        &self,
        x_g: MatRef<'_, f64>,
        beta: &[f64],
        b_g: &[f64],
        x_jac: &mut Mat<f64>,
        z_jac: &mut Mat<f64>,
    ) -> SoResult<()> {
        if self.has_jac {
            return NLME_CALLBACKS.with(|slot| {
                let borrow = slot.borrow();
                let Some((_, Some(ref jac_fn))) = *borrow else {
                    return Err(SoError::InvalidInput(
                        "R NLME jacobian callback invoked outside active R thread scope".to_owned(),
                    ));
                };
                let mut args = FunctionArgs::new();
                let x_sexp = mat_to_owned_real_matrix(x_g)
                    .map_err(|e| SoError::InvalidInput(format!("NLME jac x arg error: {e}")))?;
                let beta_sexp = OwnedRealSexp::try_from_slice(beta)
                    .map_err(|e| SoError::InvalidInput(format!("NLME jac beta arg error: {e}")))?;
                let b_sexp = OwnedRealSexp::try_from_slice(b_g)
                    .map_err(|e| SoError::InvalidInput(format!("NLME jac b arg error: {e}")))?;
                args.add("", x_sexp)
                    .map_err(|e| SoError::InvalidInput(format!("NLME jac args error: {e}")))?;
                args.add("", beta_sexp)
                    .map_err(|e| SoError::InvalidInput(format!("NLME jac args error: {e}")))?;
                args.add("", b_sexp)
                    .map_err(|e| SoError::InvalidInput(format!("NLME jac args error: {e}")))?;
                let res = jac_fn.call(args).map_err(|e| {
                    SoError::InvalidInput(format!("R NLME jacobian callback failed: {e}"))
                })?;
                let sexp = Sexp(res.inner());
                let copy_res = match sexp.into_typed() {
                    TypedSexp::List(list) => {
                        if list.len() != 2 {
                            Err(SoError::InvalidInput(format!(
                                "R NLME jacobian callback must return a length-2 list(x_jac, z_jac), got length {}",
                                list.len()
                            )))
                        } else {
                            let x_s = find_opt_list_field(&list, "x_jac")
                                .or_else(|| list.iter().next().map(|(_, s)| s));
                            let z_s = find_opt_list_field(&list, "z_jac")
                                .or_else(|| list.iter().nth(1).map(|(_, s)| s));
                            match (x_s, z_s) {
                                (Some(xs), Some(zs)) => {
                                    copy_r_mat_into(xs, x_jac, "R NLME x_jac")?;
                                    copy_r_mat_into(zs, z_jac, "R NLME z_jac")
                                }
                                _ => Err(SoError::InvalidInput(
                                    "R NLME jacobian callback must return list(x_jac, z_jac)"
                                        .to_owned(),
                                )),
                            }
                        }
                    }
                    _ => Err(SoError::InvalidInput(
                        "R NLME jacobian callback must return list(x_jac, z_jac)".to_owned(),
                    )),
                };
                drop(res);
                copy_res
            });
        }
        let ng = x_g.nrows();
        let p = beta.len();
        let q = b_g.len();
        let scale = f64::EPSILON.cbrt();
        let mut f_plus = vec![0.0_f64; ng];
        let mut f_minus = vec![0.0_f64; ng];

        let mut b_work = beta.to_vec();
        for j in 0..p {
            let bj = beta[j];
            let h = scale * bj.abs().max(1.0);
            let bp = bj + h;
            let bm = bj - h;
            b_work[j] = bp;
            self.eval(x_g, &b_work, b_g, &mut f_plus)?;
            b_work[j] = bm;
            self.eval(x_g, &b_work, b_g, &mut f_minus)?;
            b_work[j] = bj;
            let span = bp - bm;
            for i in 0..ng {
                let d = (f_plus[i] - f_minus[i]) / span;
                if !d.is_finite() {
                    return Err(SoError::NumericalInstability(format!(
                        "RNlmeFn::jacobians non-finite d/dbeta at ({i}, {j})"
                    )));
                }
                x_jac[(i, j)] = d;
            }
        }
        let mut r_work = b_g.to_vec();
        for k in 0..q {
            let rk = b_g[k];
            let h = scale * rk.abs().max(1.0);
            let rp = rk + h;
            let rm = rk - h;
            r_work[k] = rp;
            self.eval(x_g, beta, &r_work, &mut f_plus)?;
            r_work[k] = rm;
            self.eval(x_g, beta, &r_work, &mut f_minus)?;
            r_work[k] = rk;
            let span = rp - rm;
            for i in 0..ng {
                let d = (f_plus[i] - f_minus[i]) / span;
                if !d.is_finite() {
                    return Err(SoError::NumericalInstability(format!(
                        "RNlmeFn::jacobians non-finite d/db at ({i}, {k})"
                    )));
                }
                z_jac[(i, k)] = d;
            }
        }
        Ok(())
    }
}

#[savvy]
struct NlsHandle {
    fit: NlsFit,
}

#[savvy]
impl NlsHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        func: Sexp,
        theta_init: RealSexp,
        vcov: &str,
        max_iter: i32,
        conv_tol: f64,
        max_gn_iter: i32,
        alpha: f64,
        jac: Option<Sexp>,
        weights: Option<RealSexp>,
        lower: Option<RealSexp>,
        upper: Option<RealSexp>,
        param_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let th0 = validate_finite_real_slice("theta_init", theta_init.as_slice())?;
        let f_cb = FunctionSexp::try_from(func)?;
        let j_cb = match jac {
            Some(j_sexp) if !j_sexp.is_null() => Some(FunctionSexp::try_from(j_sexp)?),
            _ => None,
        };
        let has_jac = j_cb.is_some();
        let vcov_kind = parse_vcov_kind_ext(vcov, HacKernel::Bartlett, None, 0, None, 500, 42)?;
        let w_vec = opt_real_vec(weights, "weights")?;
        let bounds = parse_box_bounds(th0.len(), lower, upper)?;
        let names = opt_string_vec(param_names);
        let cfg = NlsConfig {
            optim: OptimConfig {
                max_iter: validate_positive_usize(max_iter, "max_iter")?,
                ..NlsConfig::default().optim
            },
            conv_tol: validate_scalar_f64(conv_tol, "conv_tol")?,
            max_gn_iter: validate_nonneg_usize(max_gn_iter, "max_gn_iter")?,
            weights: w_vec,
            vcov: vcov_kind,
            bounds,
            alpha: validate_scalar_f64(alpha, "alpha")?,
        };
        let _guard = NlsCallbackGuard::install(f_cb, j_cb);
        let adapter = RNlsFn { has_jac };
        let fit =
            NlsModel::fit(x_ref, y_s, &adapter, th0, &cfg, names.as_deref()).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let names = &fit.param_names;
        let summary_text = fit.summary().to_string();
        let vcov_label = fit.vcov_kind.to_string();
        let mut out = OwnedListSexp::new(23, true)?;
        out.set_name_and_value(0, "params", named_real_vec(&fit.params, names)?)?;
        out.set_name_and_value(1, "std_errors", named_real_vec(&fit.std_errors, names)?)?;
        out.set_name_and_value(2, "t_values", named_real_vec(&fit.t_values, names)?)?;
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
        out.set_name_and_value(
            6,
            "bread",
            mat_to_r_matrix(fit.bread.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(7, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
        out.set_name_and_value(
            8,
            "residuals",
            OwnedRealSexp::try_from_slice(&fit.residuals)?,
        )?;
        out.set_name_and_value(9, "rss", OwnedRealSexp::try_from_scalar(fit.rss)?)?;
        out.set_name_and_value(10, "sigma2", OwnedRealSexp::try_from_scalar(fit.sigma2)?)?;
        out.set_name_and_value(11, "sigma", OwnedRealSexp::try_from_scalar(fit.sigma)?)?;
        out.set_name_and_value(
            12,
            "df_resid",
            OwnedRealSexp::try_from_scalar(fit.df_resid)?,
        )?;
        out.set_name_and_value(
            13,
            "relative_offset",
            OwnedRealSexp::try_from_scalar(fit.relative_offset)?,
        )?;
        out.set_name_and_value(
            14,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
        )?;
        out.set_name_and_value(15, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
        out.set_name_and_value(16, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
        out.set_name_and_value(
            17,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(&vcov_label)?,
        )?;
        out.set_name_and_value(
            18,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
        )?;
        out.set_name_and_value(
            19,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
        )?;
        out.set_name_and_value(20, "converged", scalar_bool(fit.converged)?)?;
        out.set_name_and_value(21, "param_names", OwnedStringSexp::try_from_slice(names)?)?;
        out.set_name_and_value(
            22,
            "summary",
            OwnedStringSexp::try_from_scalar(&summary_text)?,
        )?;
        Ok(out.into())
    }

    fn predict(
        &self,
        x_new: RealSexp,
        func: Sexp,
        se_fit: bool,
        alpha: f64,
        jac: Option<Sexp>,
        weights_new: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let f_cb = FunctionSexp::try_from(func)?;
        let j_cb = match jac {
            Some(j_sexp) if !j_sexp.is_null() => Some(FunctionSexp::try_from(j_sexp)?),
            _ => None,
        };
        let has_jac = j_cb.is_some();
        let _guard = NlsCallbackGuard::install(f_cb, j_cb);
        let adapter = RNlsFn { has_jac };
        if !se_fit {
            let vals = self.fit.predict_values(xn_ref, &adapter).map_err(so_err)?;
            return Ok(OwnedRealSexp::try_from_slice(&vals)?.into());
        }
        let w_new = opt_real_vec(weights_new, "weights_new")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let pred = self
            .fit
            .predict_with_se(xn_ref, &adapter, w_new.as_deref(), a)
            .map_err(so_err)?;
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&pred.mean)?)?;
        out.set_name_and_value(1, "se_mean", OwnedRealSexp::try_from_slice(&pred.se_mean)?)?;
        out.set_name_and_value(2, "se_pred", OwnedRealSexp::try_from_slice(&pred.se_pred)?)?;
        out.set_name_and_value(3, "mean_ci", conf_ints_to_r_matrix(&pred.mean_ci, None)?)?;
        out.set_name_and_value(4, "pred_ci", conf_ints_to_r_matrix(&pred.pred_ci, None)?)?;
        Ok(out.into())
    }

    fn profile_confint(
        &self,
        x: RealSexp,
        y: RealSexp,
        func: Sexp,
        alpha: f64,
        jac: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let f_cb = FunctionSexp::try_from(func)?;
        let j_cb = match jac {
            Some(j_sexp) if !j_sexp.is_null() => Some(FunctionSexp::try_from(j_sexp)?),
            _ => None,
        };
        let has_jac = j_cb.is_some();
        let _guard = NlsCallbackGuard::install(f_cb, j_cb);
        let adapter = RNlsFn { has_jac };
        let cis = self
            .fit
            .profile_confint(x_ref, y_s, &adapter, a)
            .map_err(so_err)?;
        let p = cis.len();
        let mut names = Vec::with_capacity(p);
        let mut lower = Vec::with_capacity(p);
        let mut upper = Vec::with_capacity(p);
        let mut levels = Vec::with_capacity(p);
        let mut unb_lo = Vec::with_capacity(p);
        let mut unb_hi = Vec::with_capacity(p);
        for c in cis {
            names.push(c.param_name);
            lower.push(c.lower);
            upper.push(c.upper);
            levels.push(c.level);
            unb_lo.push(c.unbounded_lower);
            unb_hi.push(c.unbounded_upper);
        }
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(0, "param_name", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(1, "lower", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(2, "upper", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(3, "level", OwnedRealSexp::try_from_slice(&levels)?)?;
        out.set_name_and_value(
            4,
            "unbounded_lower",
            OwnedLogicalSexp::try_from_slice(&unb_lo)?,
        )?;
        out.set_name_and_value(
            5,
            "unbounded_upper",
            OwnedLogicalSexp::try_from_slice(&unb_hi)?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct NlmeHandle {
    fit: NlmeFit,
}

#[savvy]
impl NlmeHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        groups: Sexp,
        func: Sexp,
        beta_init: RealSexp,
        q_random: i32,
        method: &str,
        reml: bool,
        cov_structure: &str,
        max_iter: i32,
        pnls_max_iter: i32,
        tol: f64,
        alpha: f64,
        jac: Option<Sexp>,
        cov_rank: Option<i32>,
        time_coords: Option<RealSexp>,
        param_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let grp = extract_group_ids(groups, "groups")?;
        let b0 = validate_finite_real_slice("beta_init", beta_init.as_slice())?;
        let q = validate_positive_usize(q_random, "q_random")?;
        let f_cb = FunctionSexp::try_from(func)?;
        let j_cb = match jac {
            Some(j_sexp) if !j_sexp.is_null() => Some(FunctionSexp::try_from(j_sexp)?),
            _ => None,
        };
        let has_jac = j_cb.is_some();
        let m = parse_nlme_method(method)?;
        let cs = parse_random_cov_structure(cov_structure, cov_rank)?;
        let tc = opt_real_vec(time_coords, "time_coords")?;
        let names = opt_string_vec(param_names);
        let cfg = NlmeConfig {
            method: m,
            reml,
            cov_structure: cs,
            time_coords: tc,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            pnls_max_iter: validate_positive_usize(pnls_max_iter, "pnls_max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            optim: NlmeConfig::default().optim,
            alpha: validate_scalar_f64(alpha, "alpha")?,
        };
        let _guard = NlmeCallbackGuard::install(f_cb, j_cb);
        let adapter = RNlmeFn { has_jac };
        let fit = NlmeModel::fit(x_ref, y_s, &grp, &adapter, b0, q, &cfg, names.as_deref())
            .map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let names = &fit.param_names;
        let summary_text = fit.summary().to_string();
        let mut out = OwnedListSexp::new(27, true)?;
        out.set_name_and_value(0, "beta", named_real_vec(&fit.beta, names)?)?;
        out.set_name_and_value(1, "std_errors", named_real_vec(&fit.std_errors, names)?)?;
        out.set_name_and_value(2, "t_values", named_real_vec(&fit.t_values, names)?)?;
        out.set_name_and_value(3, "p_values", named_real_vec(&fit.p_values, names)?)?;
        out.set_name_and_value(
            4,
            "conf_int",
            conf_ints_to_r_matrix(&fit.conf_int, Some(names))?,
        )?;
        out.set_name_and_value(
            5,
            "vcov_beta",
            mat_to_r_matrix(fit.vcov_beta.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(
            6,
            "random_cov",
            mat_to_r_matrix(fit.random_cov.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            7,
            "lambda_rel",
            mat_to_r_matrix(fit.lambda_rel.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(8, "sigma2", OwnedRealSexp::try_from_scalar(fit.sigma2)?)?;
        out.set_name_and_value(
            9,
            "random_effects",
            mat_to_r_matrix(fit.random_effects.as_ref(), None, None)?,
        )?;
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
            "residuals",
            OwnedRealSexp::try_from_slice(&fit.residuals)?,
        )?;
        out.set_name_and_value(
            14,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
        )?;
        out.set_name_and_value(
            15,
            "deviance",
            OwnedRealSexp::try_from_scalar(fit.deviance)?,
        )?;
        out.set_name_and_value(16, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
        out.set_name_and_value(17, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
        out.set_name_and_value(
            18,
            "method",
            OwnedStringSexp::try_from_scalar(nlme_method_name(fit.method))?,
        )?;
        out.set_name_and_value(
            19,
            "cov_structure",
            OwnedStringSexp::try_from_scalar(random_cov_structure_name(fit.cov_structure))?,
        )?;
        out.set_name_and_value(20, "reml", scalar_bool(fit.reml)?)?;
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
        out.set_name_and_value(
            23,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
        )?;
        out.set_name_and_value(24, "converged", scalar_bool(fit.converged)?)?;
        out.set_name_and_value(25, "param_names", OwnedStringSexp::try_from_slice(names)?)?;
        out.set_name_and_value(
            26,
            "summary",
            OwnedStringSexp::try_from_scalar(&summary_text)?,
        )?;
        Ok(out.into())
    }

    fn predict_fixed(&self, x_new: RealSexp, func: Sexp) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let f_cb = FunctionSexp::try_from(func)?;
        let _guard = NlmeCallbackGuard::install(f_cb, None);
        let adapter = RNlmeFn { has_jac: false };
        let vals = self.fit.predict_fixed(xn_ref, &adapter).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn predict_conditional(
        &self,
        x_new: RealSexp,
        groups_new: Sexp,
        func: Sexp,
    ) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let gr = extract_group_ids(groups_new, "groups_new")?;
        let f_cb = FunctionSexp::try_from(func)?;
        let _guard = NlmeCallbackGuard::install(f_cb, None);
        let adapter = RNlmeFn { has_jac: false };
        let vals = self
            .fit
            .predict_conditional(xn_ref, &gr, &adapter)
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }
}

// ============================================================================
// 10. GAMLSS Distributional Regression (GamlssModel)
// ============================================================================

struct OwnedGamlssDesignInput {
    x_param: Option<Mat<f64>>,
    x_smooth: Option<Mat<f64>>,
    param_names: Option<Vec<String>>,
    spec: GamlssParamSpec,
}

fn parse_gamlss_param_list(list: &ListSexp) -> savvy::Result<Vec<OwnedGamlssDesignInput>> {
    let mut out = Vec::with_capacity(list.len());
    for (idx, (_, elem)) in list.iter().enumerate() {
        let item = match elem.into_typed() {
            TypedSexp::List(l) => l,
            _ => {
                return Err(savvy::Error::new(format!(
                    "GAMLSS parameter spec[[{}]] must be a list",
                    idx + 1
                )));
            }
        };
        let x_param = match find_opt_list_field(&item, "x_param") {
            Some(s) => Some(extract_owned_mat_sexp(
                s,
                &format!("param_specs[[{}]]$x_param", idx + 1),
            )?),
            None => None,
        };
        let x_smooth = match find_opt_list_field(&item, "x_smooth") {
            Some(s) => Some(extract_owned_mat_sexp(
                s,
                &format!("param_specs[[{}]]$x_smooth", idx + 1),
            )?),
            None => None,
        };
        let param_names = match find_opt_list_field(&item, "param_names") {
            Some(s) => Some(extract_string_vec_sexp(
                s,
                &format!("param_specs[[{}]]$param_names", idx + 1),
            )?),
            None => None,
        };
        let link_str = match find_opt_list_field(&item, "link") {
            Some(s) => Some(extract_scalar_str_sexp(s, "link")?),
            None => None,
        };
        let link_power = match find_opt_list_field(&item, "link_power") {
            Some(s) => Some(extract_scalar_f64_sexp(s, "link_power")?),
            None => None,
        };
        let link = resolve_glm_link(link_str.as_deref(), link_power)?;
        let include_intercept = match find_opt_list_field(&item, "include_intercept") {
            Some(s) => extract_scalar_bool_sexp(s, "include_intercept")?,
            None => true,
        };
        let smooths = match find_opt_list_field(&item, "smooths") {
            Some(s) => parse_smooth_terms_sexp(s)?,
            None => {
                if let Some(ref xs) = x_smooth {
                    (0..xs.ncols())
                        .map(|c| {
                            SmoothTerm::new(
                                format!("s{}", c + 1),
                                SmoothBasis::p_spline(10, 3, 2),
                                vec![c],
                            )
                        })
                        .collect()
                } else {
                    Vec::new()
                }
            }
        };
        let smoothing_method = match find_opt_list_field(&item, "smoothing_method") {
            Some(s) => {
                parse_gam_smoothing_method(&extract_scalar_str_sexp(s, "smoothing_method")?)?
            }
            None => GamSmoothingMethod::Reml,
        };
        let fixed_lambdas = match find_opt_list_field(&item, "fixed_lambdas") {
            Some(s) => Some(extract_finite_vec_sexp(s, "fixed_lambdas")?),
            None => None,
        };
        let spec = GamlssParamSpec {
            link,
            include_intercept,
            smooths,
            smoothing_method,
            fixed_lambdas,
        };
        out.push(OwnedGamlssDesignInput {
            x_param,
            x_smooth,
            param_names,
            spec,
        });
    }
    Ok(out)
}

#[savvy]
struct GamlssHandle {
    fit: GamlssFit,
}

#[savvy]
impl GamlssHandle {
    fn fit(
        y: RealSexp,
        param_list: ListSexp,
        family: &str,
        algorithm: &str,
        max_outer_iter: i32,
        max_inner_iter: i32,
        tol: f64,
        alpha: f64,
        weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let fam = parse_gamlss_family(family)?;
        let alg = parse_gamlss_algorithm(algorithm)?;
        let w_vec = opt_real_vec(weights, "weights")?;
        let owned_inputs = parse_gamlss_param_list(&param_list)?;
        let specs: Vec<GamlssParamSpec> = owned_inputs.iter().map(|i| i.spec.clone()).collect();
        let designs: Vec<GamlssParamDesign<'_>> = owned_inputs
            .iter()
            .map(|inp| GamlssParamDesign {
                x_param: inp.x_param.as_ref().map(Mat::as_ref),
                x_smooth: inp.x_smooth.as_ref().map(Mat::as_ref),
                param_names: inp.param_names.as_deref(),
            })
            .collect();
        let cfg = GamlssConfig {
            family: fam,
            algorithm: alg,
            param_specs: specs,
            max_outer_iter: validate_positive_usize(max_outer_iter, "max_outer_iter")?,
            max_inner_iter: validate_positive_usize(max_inner_iter, "max_inner_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
            weights: w_vec,
            alpha: validate_scalar_f64(alpha, "alpha")?,
        };
        let fit = GamlssModel::fit(y_s, &designs, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let summary_text = fit.summary().to_string();
        let mut params_list = OwnedListSexp::new(fit.params.len(), true)?;
        for (idx, pfit) in fit.params.iter().enumerate() {
            let names = &pfit.param_names;
            let mut item = OwnedListSexp::new(13, true)?;
            item.set_name_and_value(
                0,
                "param_label",
                OwnedStringSexp::try_from_scalar(&pfit.param_label)?,
            )?;
            item.set_name_and_value(
                1,
                "link",
                OwnedStringSexp::try_from_scalar(format!("{:?}", pfit.link))?,
            )?;
            item.set_name_and_value(
                2,
                "coefficients",
                named_real_vec(&pfit.coefficients, names)?,
            )?;
            item.set_name_and_value(3, "std_errors", named_real_vec(&pfit.std_errors, names)?)?;
            item.set_name_and_value(4, "z_values", named_real_vec(&pfit.z_values, names)?)?;
            item.set_name_and_value(5, "p_values", named_real_vec(&pfit.p_values, names)?)?;
            item.set_name_and_value(
                6,
                "conf_int",
                conf_ints_to_r_matrix(&pfit.conf_int, Some(names))?,
            )?;
            item.set_name_and_value(
                7,
                "vcov",
                mat_to_r_matrix(pfit.vcov.as_ref(), Some(names), Some(names))?,
            )?;
            item.set_name_and_value(8, "param_names", OwnedStringSexp::try_from_slice(names)?)?;
            item.set_name_and_value(9, "lambdas", OwnedRealSexp::try_from_slice(&pfit.lambdas)?)?;
            item.set_name_and_value(10, "edf", OwnedRealSexp::try_from_scalar(pfit.edf)?)?;
            item.set_name_and_value(
                11,
                "fitted_eta",
                OwnedRealSexp::try_from_slice(&pfit.fitted_eta)?,
            )?;
            item.set_name_and_value(
                12,
                "fitted_theta",
                OwnedRealSexp::try_from_slice(&pfit.fitted_theta)?,
            )?;
            params_list.set_name_and_value(idx, &pfit.param_label, item)?;
        }

        let mut out = OwnedListSexp::new(12, true)?;
        out.set_name_and_value(
            0,
            "family",
            OwnedStringSexp::try_from_scalar(gamlss_family_name(fit.family))?,
        )?;
        out.set_name_and_value(
            1,
            "algorithm",
            OwnedStringSexp::try_from_scalar(gamlss_algorithm_name(fit.algorithm))?,
        )?;
        out.set_name_and_value(2, "params", params_list)?;
        out.set_name_and_value(
            3,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
        )?;
        out.set_name_and_value(
            4,
            "global_deviance",
            OwnedRealSexp::try_from_scalar(fit.global_deviance)?,
        )?;
        out.set_name_and_value(
            5,
            "edf_total",
            OwnedRealSexp::try_from_scalar(fit.edf_total)?,
        )?;
        out.set_name_and_value(6, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
        out.set_name_and_value(7, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
        out.set_name_and_value(
            8,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
        )?;
        out.set_name_and_value(
            9,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
        )?;
        out.set_name_and_value(10, "converged", scalar_bool(fit.converged)?)?;
        out.set_name_and_value(
            11,
            "summary",
            OwnedStringSexp::try_from_scalar(&summary_text)?,
        )?;
        Ok(out.into())
    }

    fn predict_params(&self, designs_list: ListSexp) -> savvy::Result<Sexp> {
        let owned = parse_gamlss_param_list(&designs_list)?;
        let designs: Vec<GamlssParamDesign<'_>> = owned
            .iter()
            .map(|inp| GamlssParamDesign {
                x_param: inp.x_param.as_ref().map(Mat::as_ref),
                x_smooth: inp.x_smooth.as_ref().map(Mat::as_ref),
                param_names: None,
            })
            .collect();
        let pred = self.fit.predict_params(&designs).map_err(so_err)?;
        let mut eta_list = OwnedListSexp::new(pred.eta.len(), false)?;
        for (idx, e) in pred.eta.iter().enumerate() {
            eta_list.set_value(idx, OwnedRealSexp::try_from_slice(e)?)?;
        }
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(0, "mu", OwnedRealSexp::try_from_slice(&pred.mu)?)?;
        out.set_name_and_value(1, "sigma", OwnedRealSexp::try_from_slice(&pred.sigma)?)?;
        match pred.nu {
            Some(ref nv) => out.set_name_and_value(2, "nu", OwnedRealSexp::try_from_slice(nv)?)?,
            None => out.set_name_and_value(2, "nu", NullSexp)?,
        }
        out.set_name_and_value(3, "eta", eta_list)?;
        Ok(out.into())
    }

    fn rq_residuals(&self, y: RealSexp, seed: Option<i32>) -> savvy::Result<Sexp> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let mut rng_opt = match seed {
            Some(s) => Some(SoRng::seed(validate_seed(s)?)),
            None => None,
        };
        let res = self
            .fit
            .rq_residuals(y_s, rng_opt.as_mut())
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&res)?.into())
    }

    fn gaic(&self, penalty_k: f64) -> savvy::Result<Sexp> {
        let k = validate_scalar_f64(penalty_k, "k")?;
        Ok(OwnedRealSexp::try_from_scalar(self.fit.gaic(k))?.into())
    }
}

// ============================================================================
// 11. Extended Discrete Choice (NestedLogitModel & MixedLogitModel)
// ============================================================================

#[savvy]
struct NestedLogitHandle {
    fit: NestedLogitFit,
}

#[savvy]
impl NestedLogitHandle {
    fn fit(
        x: RealSexp,
        choices: Sexp,
        nests: Sexp,
        single_lambda: bool,
        max_iter: i32,
        grad_tol: f64,
        alpha: f64,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let ch = extract_one_based_usize_vec(choices, "choices")?;
        let nests_vec = extract_one_based_index_groups(nests, "nests")?;
        let names =
            opt_string_vec(col_names).or_else(|| extract_matrix_colnames(&x, x_ref.ncols()));
        let cfg = NestedLogitConfig {
            single_lambda,
            optim: OptimConfig {
                max_iter: validate_positive_usize(max_iter, "max_iter")?,
                grad_tol: validate_scalar_f64(grad_tol, "grad_tol")?,
                ..NestedLogitConfig::default().optim
            },
            alpha: validate_scalar_f64(alpha, "alpha")?,
        };
        let fit = NestedLogitModel::fit(x_ref, &ch, &nests_vec, &cfg, names.as_deref())
            .map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let names = &fit.param_names;
        let beta_names: Vec<String> = names.iter().take(fit.beta.len()).cloned().collect();
        let summary_text = fit.summary().to_string();

        let mut nests_r = OwnedListSexp::new(fit.nests.len(), false)?;
        for (idx, nvec) in fit.nests.iter().enumerate() {
            nests_r.set_value(idx, usize_indices_to_r_one_based(nvec)?)?;
        }

        let mut diag_r = OwnedListSexp::new(fit.nest_diagnostics.len(), false)?;
        for (idx, d) in fit.nest_diagnostics.iter().enumerate() {
            let mut item = OwnedListSexp::new(7, true)?;
            item.set_name_and_value(
                0,
                "nest_index",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(d.nest_index + 1))?,
            )?;
            item.set_name_and_value(1, "label", OwnedStringSexp::try_from_scalar(&d.label)?)?;
            item.set_name_and_value(2, "lambda", OwnedRealSexp::try_from_scalar(d.lambda)?)?;
            item.set_name_and_value(3, "std_error", OwnedRealSexp::try_from_scalar(d.std_error)?)?;
            item.set_name_and_value(
                4,
                "z_stat_vs_one",
                OwnedRealSexp::try_from_scalar(d.z_stat_vs_one)?,
            )?;
            item.set_name_and_value(
                5,
                "p_value_vs_one",
                OwnedRealSexp::try_from_scalar(d.p_value_vs_one)?,
            )?;
            item.set_name_and_value(6, "rum_consistent", scalar_bool(d.rum_consistent)?)?;
            diag_r.set_value(idx, item)?;
        }

        let mut out = OwnedListSexp::new(24, true)?;
        out.set_name_and_value(0, "beta", named_real_vec(&fit.beta, &beta_names)?)?;
        out.set_name_and_value(1, "lambdas", OwnedRealSexp::try_from_slice(&fit.lambdas)?)?;
        out.set_name_and_value(2, "params", named_real_vec(&fit.params, names)?)?;
        out.set_name_and_value(3, "param_names", OwnedStringSexp::try_from_slice(names)?)?;
        out.set_name_and_value(
            4,
            "vcov",
            mat_to_r_matrix(fit.vcov.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(
            5,
            "vcov_sandwich",
            mat_to_r_matrix(fit.vcov_sandwich.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(6, "std_errors", named_real_vec(&fit.std_errors, names)?)?;
        out.set_name_and_value(7, "z_values", named_real_vec(&fit.z_values, names)?)?;
        out.set_name_and_value(8, "p_values", named_real_vec(&fit.p_values, names)?)?;
        out.set_name_and_value(
            9,
            "conf_int",
            conf_ints_to_r_matrix(&fit.conf_int, Some(names))?,
        )?;
        out.set_name_and_value(10, "nests", nests_r)?;
        out.set_name_and_value(
            11,
            "n_alts",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_alts))?,
        )?;
        out.set_name_and_value(
            12,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
        )?;
        out.set_name_and_value(
            13,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
        )?;
        out.set_name_and_value(14, "ll_mnl", OwnedRealSexp::try_from_scalar(fit.ll_mnl)?)?;
        match fit.iia_lr_test {
            Some(ref ht) => {
                out.set_name_and_value(15, "iia_lr_test", hypothesis_test_to_r(ht.clone())?)?
            }
            None => out.set_name_and_value(15, "iia_lr_test", NullSexp)?,
        }
        out.set_name_and_value(16, "nest_diagnostics", diag_r)?;
        out.set_name_and_value(17, "rum_consistent", scalar_bool(fit.rum_consistent)?)?;
        out.set_name_and_value(18, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
        out.set_name_and_value(19, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
        out.set_name_and_value(
            20,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
        )?;
        out.set_name_and_value(21, "converged", scalar_bool(fit.converged)?)?;
        out.set_name_and_value(22, "single_lambda", scalar_bool(fit.single_lambda)?)?;
        out.set_name_and_value(
            23,
            "summary",
            OwnedStringSexp::try_from_scalar(&summary_text)?,
        )?;
        Ok(out.into())
    }

    fn predict_proba(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let probs = self.fit.predict_proba(xn_ref).map_err(so_err)?;
        mat_to_r_matrix(probs.as_ref(), None, None)
    }
}

#[savvy]
struct MixedLogitHandle {
    fit: MixedLogitFit,
}

#[savvy]
impl MixedLogitHandle {
    fn fit(
        x_rand: RealSexp,
        choices: Sexp,
        n_alts: i32,
        correlated: bool,
        n_draws: i32,
        drop_init: i32,
        max_iter: i32,
        grad_tol: f64,
        alpha: f64,
        x_fixed: Option<RealSexp>,
        individual_ids: Option<Sexp>,
        random_dists: Option<StringSexp>,
        scramble_seed: Option<i32>,
        fixed_names: Option<StringSexp>,
        rand_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let xr_ref = real_matrix_as_mat_ref(&x_rand, "x_rand")?;
        let xf_ref = match x_fixed {
            Some(ref xf) => Some(real_matrix_as_mat_ref(xf, "x_fixed")?),
            None => None,
        };
        let ch = extract_one_based_usize_vec(choices, "choices")?;
        let j_cnt = validate_positive_usize(n_alts, "n_alts")?;
        let ind_ids = match individual_ids {
            Some(s) if !s.is_null() => Some(extract_group_ids(s, "individual_ids")?),
            _ => None,
        };
        let dists: Vec<RandomCoefDist> = match random_dists {
            Some(sv) => {
                let mut out = Vec::with_capacity(sv.len());
                for s in sv.iter() {
                    out.push(parse_random_coef_dist(s)?);
                }
                out
            }
            None => Vec::new(),
        };
        let scram = match scramble_seed {
            Some(s) => Some(validate_seed(s)?),
            None => None,
        };
        let f_names = opt_string_vec(fixed_names).or_else(|| {
            x_fixed
                .as_ref()
                .and_then(|xf| extract_matrix_colnames(xf, xf_ref.map_or(0, |m| m.ncols())))
        });
        let r_names =
            opt_string_vec(rand_names).or_else(|| extract_matrix_colnames(&x_rand, xr_ref.ncols()));

        let cfg = MixedLogitConfig {
            random_dists: dists,
            correlated,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            drop_init: validate_nonneg_usize(drop_init, "drop_init")?,
            scramble_seed: scram,
            optim: OptimConfig {
                max_iter: validate_positive_usize(max_iter, "max_iter")?,
                grad_tol: validate_scalar_f64(grad_tol, "grad_tol")?,
                ..MixedLogitConfig::default().optim
            },
            alpha: validate_scalar_f64(alpha, "alpha")?,
        };
        let fit = MixedLogitModel::fit(
            xf_ref,
            xr_ref,
            &ch,
            j_cnt,
            ind_ids.as_deref(),
            &cfg,
            f_names.as_deref(),
            r_names.as_deref(),
        )
        .map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let names = &fit.param_names;
        let p_f = fit.fixed_coefs.len();
        let p_r = fit.random_means.len();
        let f_names: Vec<String> = names.iter().take(p_f).cloned().collect();
        let r_names: Vec<String> = names.iter().skip(p_f).take(p_r).cloned().collect();
        let dist_names: Vec<&str> = fit
            .random_dists
            .iter()
            .map(|&d| random_coef_dist_name(d))
            .collect();
        let summary_text = fit.summary().to_string();

        let mut out = OwnedListSexp::new(27, true)?;
        out.set_name_and_value(
            0,
            "fixed_coefs",
            named_real_vec(&fit.fixed_coefs, &f_names)?,
        )?;
        out.set_name_and_value(
            1,
            "random_means",
            named_real_vec(&fit.random_means, &r_names)?,
        )?;
        out.set_name_and_value(
            2,
            "cholesky_l",
            mat_to_r_matrix(fit.cholesky_l.as_ref(), Some(&r_names), Some(&r_names))?,
        )?;
        out.set_name_and_value(
            3,
            "random_cov",
            mat_to_r_matrix(fit.random_cov.as_ref(), Some(&r_names), Some(&r_names))?,
        )?;
        out.set_name_and_value(4, "params", named_real_vec(&fit.params, names)?)?;
        out.set_name_and_value(5, "param_names", OwnedStringSexp::try_from_slice(names)?)?;
        out.set_name_and_value(
            6,
            "vcov",
            mat_to_r_matrix(fit.vcov.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(
            7,
            "vcov_sandwich",
            mat_to_r_matrix(fit.vcov_sandwich.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(8, "std_errors", named_real_vec(&fit.std_errors, names)?)?;
        out.set_name_and_value(9, "z_values", named_real_vec(&fit.z_values, names)?)?;
        out.set_name_and_value(10, "p_values", named_real_vec(&fit.p_values, names)?)?;
        out.set_name_and_value(
            11,
            "conf_int",
            conf_ints_to_r_matrix(&fit.conf_int, Some(names))?,
        )?;
        out.set_name_and_value(
            12,
            "individual_means",
            mat_to_r_matrix(fit.individual_means.as_ref(), None, Some(&r_names))?,
        )?;
        out.set_name_and_value(
            13,
            "individual_sds",
            mat_to_r_matrix(fit.individual_sds.as_ref(), None, Some(&r_names))?,
        )?;
        out.set_name_and_value(
            14,
            "individual_ids",
            usize_slice_to_r_int(&fit.individual_ids)?,
        )?;
        out.set_name_and_value(
            15,
            "random_dists",
            OwnedStringSexp::try_from_slice(&dist_names)?,
        )?;
        out.set_name_and_value(16, "correlated", scalar_bool(fit.correlated)?)?;
        out.set_name_and_value(
            17,
            "n_alts",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_alts))?,
        )?;
        out.set_name_and_value(
            18,
            "n_individuals",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_individuals))?,
        )?;
        out.set_name_and_value(
            19,
            "n_occasions",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_occasions))?,
        )?;
        out.set_name_and_value(
            20,
            "n_draws",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_draws))?,
        )?;
        out.set_name_and_value(
            21,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
        )?;
        out.set_name_and_value(22, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
        out.set_name_and_value(23, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
        out.set_name_and_value(
            24,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
        )?;
        out.set_name_and_value(25, "converged", scalar_bool(fit.converged)?)?;
        out.set_name_and_value(
            26,
            "summary",
            OwnedStringSexp::try_from_scalar(&summary_text)?,
        )?;
        Ok(out.into())
    }

    fn predict_proba(
        &self,
        x_rand_new: RealSexp,
        x_fixed_new: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let xr_ref = real_matrix_as_mat_ref(&x_rand_new, "x_rand_new")?;
        let xf_ref = match x_fixed_new {
            Some(ref xf) => Some(real_matrix_as_mat_ref(xf, "x_fixed_new")?),
            None => None,
        };
        let probs = self.fit.predict_proba(xf_ref, xr_ref).map_err(so_err)?;
        mat_to_r_matrix(probs.as_ref(), None, None)
    }

    fn wtp(&self, price_type: &str, price_index: i32) -> savvy::Result<Sexp> {
        let idx = validate_one_based_index(price_index, "price_index")?;
        let pp = match price_type.to_ascii_lowercase().as_str() {
            "fixed" => PriceParam::Fixed(idx),
            "random" => PriceParam::Random(idx),
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid price_type `{other}` (expected 'fixed' or 'random')"
                )));
            }
        };
        let rep = self.fit.wtp(pp).map_err(so_err)?;
        let n_e = rep.entries.len();
        let mut names = Vec::with_capacity(n_e);
        let mut means = Vec::with_capacity(n_e);
        let mut ses = Vec::with_capacity(n_e);
        let mut meds = Vec::with_capacity(n_e);
        let mut sds = Vec::with_capacity(n_e);
        let mut q05s = Vec::with_capacity(n_e);
        let mut q95s = Vec::with_capacity(n_e);
        for e in rep.entries {
            names.push(e.name);
            means.push(e.mean);
            ses.push(e.std_error.unwrap_or(f64::NAN));
            meds.push(e.median.unwrap_or(f64::NAN));
            sds.push(e.sd.unwrap_or(f64::NAN));
            q05s.push(e.q05.unwrap_or(f64::NAN));
            q95s.push(e.q95.unwrap_or(f64::NAN));
        }
        let mut entries_list = OwnedListSexp::new(7, true)?;
        entries_list.set_name_and_value(0, "name", OwnedStringSexp::try_from_slice(&names)?)?;
        entries_list.set_name_and_value(1, "mean", OwnedRealSexp::try_from_slice(&means)?)?;
        entries_list.set_name_and_value(2, "std_error", OwnedRealSexp::try_from_slice(&ses)?)?;
        entries_list.set_name_and_value(3, "median", OwnedRealSexp::try_from_slice(&meds)?)?;
        entries_list.set_name_and_value(4, "sd", OwnedRealSexp::try_from_slice(&sds)?)?;
        entries_list.set_name_and_value(5, "q05", OwnedRealSexp::try_from_slice(&q05s)?)?;
        entries_list.set_name_and_value(6, "q95", OwnedRealSexp::try_from_slice(&q95s)?)?;

        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "entries", entries_list)?;
        out.set_name_and_value(
            1,
            "individual_wtp",
            mat_to_r_matrix(rep.individual_wtp.as_ref(), None, Some(&names))?,
        )?;
        Ok(out.into())
    }
}

// ============================================================================
// 12. Big Additive Models (BamModel)
// ============================================================================

#[savvy]
struct BamHandle {
    fit: BamFit,
}

#[savvy]
impl BamHandle {
    fn fit(
        y: RealSexp,
        family: &str,
        method: &str,
        include_intercept: bool,
        discrete: bool,
        chunk_size: i32,
        n_discrete_bins: i32,
        tensor_marginal_bins: i32,
        max_iter: i32,
        tol: f64,
        alpha: f64,
        x_param: Option<RealSexp>,
        x_smooth: Option<RealSexp>,
        smooth_terms: Option<Sexp>,
        link: Option<&str>,
        link_power: Option<f64>,
        lambdas: Option<RealSexp>,
        weights: Option<RealSexp>,
        offset: Option<RealSexp>,
        param_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let fam = parse_glm_family(family)?;
        let sm_method = parse_gam_smoothing_method(method)?;
        let lp = opt_scalar_f64(link_power, "link_power")?;
        let parsed_link = resolve_glm_link(link, lp)?;
        let lams = opt_real_vec(lambdas, "lambdas")?;
        let w_vec = opt_real_vec(weights, "weights")?;
        let off_vec = opt_real_vec(offset, "offset")?;

        let xp_ref = match x_param {
            Some(ref xp) => Some(real_matrix_as_mat_ref(xp, "x_param")?),
            None => None,
        };
        let xs_ref = match x_smooth {
            Some(ref xs) => Some(real_matrix_as_mat_ref(xs, "x_smooth")?),
            None => None,
        };
        let p_names = opt_string_vec(param_names).or_else(|| {
            x_param
                .as_ref()
                .and_then(|xp| extract_matrix_colnames(xp, xp_ref.map_or(0, |m| m.ncols())))
        });
        let terms: Vec<SmoothTerm> = match smooth_terms {
            Some(s) if !s.is_null() => parse_smooth_terms_sexp(s)?,
            _ => match xs_ref {
                Some(xs) => (0..xs.ncols())
                    .map(|c| {
                        SmoothTerm::new(
                            format!("s{}", c + 1),
                            SmoothBasis::p_spline(10, 3, 2),
                            vec![c],
                        )
                    })
                    .collect(),
                None => Vec::new(),
            },
        };
        let cfg = BamConfig {
            spec: GamSpec {
                method: sm_method,
                link: parsed_link,
                lambdas: lams,
                include_intercept,
                max_iter: validate_positive_usize(max_iter, "max_iter")?,
                tol: validate_scalar_f64(tol, "tol")?,
                alpha: validate_scalar_f64(alpha, "alpha")?,
                param_names: p_names,
            },
            chunk_size: validate_positive_usize(chunk_size, "chunk_size")?,
            discrete,
            n_discrete_bins: validate_positive_usize(n_discrete_bins, "n_discrete_bins")?,
            tensor_marginal_bins: validate_positive_usize(
                tensor_marginal_bins,
                "tensor_marginal_bins",
            )?,
        };
        let fit = BamModel::fit_spec(
            xp_ref,
            xs_ref,
            &terms,
            y_s,
            fam,
            w_vec.as_deref(),
            off_vec.as_deref(),
            &cfg,
        )
        .map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let g = &self.fit.gam;
        let names = &g.param_names;
        let summary_text = self.fit.summary().to_string();

        let mut sc_list = OwnedListSexp::new(g.smooth_coefs.len(), false)?;
        for (idx, c) in g.smooth_coefs.iter().enumerate() {
            sc_list.set_value(idx, OwnedRealSexp::try_from_slice(c)?)?;
        }
        let mut tests_list = OwnedListSexp::new(g.smooth_tests.len(), false)?;
        for (idx, row) in g.smooth_tests.iter().enumerate() {
            tests_list.set_value(idx, smooth_test_row_to_r(row)?)?;
        }

        let mut out = OwnedListSexp::new(30, true)?;
        out.set_name_and_value(
            0,
            "family",
            OwnedStringSexp::try_from_scalar(format!("{:?}", g.family))?,
        )?;
        out.set_name_and_value(
            1,
            "link",
            OwnedStringSexp::try_from_scalar(format!("{:?}", g.link))?,
        )?;
        out.set_name_and_value(
            2,
            "method",
            OwnedStringSexp::try_from_scalar(gam_smoothing_method_name(g.method))?,
        )?;
        out.set_name_and_value(3, "discrete", scalar_bool(self.fit.discrete)?)?;
        out.set_name_and_value(
            4,
            "chunk_size",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.chunk_size))?,
        )?;
        out.set_name_and_value(
            5,
            "n_discrete_bins",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_discrete_bins))?,
        )?;
        out.set_name_and_value(6, "intercept", OwnedRealSexp::try_from_scalar(g.intercept)?)?;
        out.set_name_and_value(7, "coefficients", named_real_vec(&g.coefficients, names)?)?;
        out.set_name_and_value(8, "std_errors", named_real_vec(&g.std_errors, names)?)?;
        out.set_name_and_value(9, "param_names", OwnedStringSexp::try_from_slice(names)?)?;
        out.set_name_and_value(
            10,
            "vcov_beta",
            mat_to_r_matrix(g.vcov_beta.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(
            11,
            "vcov_freq",
            mat_to_r_matrix(g.vcov_freq.as_ref(), Some(names), Some(names))?,
        )?;
        out.set_name_and_value(12, "smooth_coefs", sc_list)?;
        out.set_name_and_value(13, "lambdas", OwnedRealSexp::try_from_slice(&g.lambdas)?)?;
        out.set_name_and_value(
            14,
            "edf_total",
            OwnedRealSexp::try_from_scalar(g.edf_total)?,
        )?;
        out.set_name_and_value(
            15,
            "edf_per_smooth",
            OwnedRealSexp::try_from_slice(&g.edf_per_smooth)?,
        )?;
        out.set_name_and_value(
            16,
            "edf1_per_smooth",
            OwnedRealSexp::try_from_slice(&g.edf1_per_smooth)?,
        )?;
        out.set_name_and_value(17, "smooth_tests", tests_list)?;
        out.set_name_and_value(18, "fitted", OwnedRealSexp::try_from_slice(&g.fitted)?)?;
        out.set_name_and_value(19, "eta", OwnedRealSexp::try_from_slice(&g.eta)?)?;
        out.set_name_and_value(
            20,
            "residuals",
            OwnedRealSexp::try_from_slice(&g.residuals)?,
        )?;
        out.set_name_and_value(21, "deviance", OwnedRealSexp::try_from_scalar(g.deviance)?)?;
        out.set_name_and_value(22, "scale", OwnedRealSexp::try_from_scalar(g.scale)?)?;
        out.set_name_and_value(23, "gcv", OwnedRealSexp::try_from_scalar(g.gcv)?)?;
        out.set_name_and_value(24, "ubre", OwnedRealSexp::try_from_scalar(g.ubre)?)?;
        match g.reml_score {
            Some(v) => {
                out.set_name_and_value(25, "reml_score", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => out.set_name_and_value(25, "reml_score", NullSexp)?,
        }
        match g.ml_score {
            Some(v) => {
                out.set_name_and_value(26, "ml_score", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => out.set_name_and_value(26, "ml_score", NullSexp)?,
        }
        out.set_name_and_value(
            27,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(g.n_obs))?,
        )?;
        out.set_name_and_value(28, "converged", scalar_bool(g.converged)?)?;
        out.set_name_and_value(
            29,
            "summary",
            OwnedStringSexp::try_from_scalar(&summary_text)?,
        )?;
        Ok(out.into())
    }

    fn predict(
        &self,
        response_scale: bool,
        x_param_new: Option<RealSexp>,
        x_smooth_new: Option<RealSexp>,
        offset_new: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let xp_ref = match x_param_new {
            Some(ref xp) => Some(real_matrix_as_mat_ref(xp, "x_param_new")?),
            None => None,
        };
        let xs_ref = match x_smooth_new {
            Some(ref xs) => Some(real_matrix_as_mat_ref(xs, "x_smooth_new")?),
            None => None,
        };
        let off = opt_real_vec(offset_new, "offset_new")?;
        let preds = self
            .fit
            .predict_spec(xp_ref, xs_ref, off.as_deref(), response_scale)
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }

    fn predict_terms(&self, x_smooth_new: RealSexp) -> savvy::Result<Sexp> {
        let xs_ref = real_matrix_as_mat_ref(&x_smooth_new, "x_smooth_new")?;
        let terms = self.fit.predict_terms(xs_ref).map_err(so_err)?;
        let mut out = OwnedListSexp::new(terms.len(), true)?;
        for (idx, t) in terms.iter().enumerate() {
            let mut item = OwnedListSexp::new(3, true)?;
            item.set_name_and_value(
                0,
                "term_label",
                OwnedStringSexp::try_from_scalar(&t.term_label)?,
            )?;
            item.set_name_and_value(1, "fit", OwnedRealSexp::try_from_slice(&t.fit)?)?;
            item.set_name_and_value(
                2,
                "std_errors",
                OwnedRealSexp::try_from_slice(&t.std_errors)?,
            )?;
            out.set_name_and_value(idx, &t.term_label, item)?;
        }
        Ok(out.into())
    }
}

// ============================================================================
// 13. High-Dimensional Structured, Nonconvex, Knockoffs & Selective Inference
// ============================================================================

#[savvy]
fn rs_reg_flsa_1d(y: RealSexp, lambda_1: f64, lambda_2: f64) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let l1 = validate_scalar_f64(lambda_1, "lambda_1")?;
    let l2 = validate_scalar_f64(lambda_2, "lambda_2")?;
    let res = flsa_1d(y_s, l1, l2).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&res)?.into())
}

fn group_lasso_fit_to_r(fit: &GroupLassoFit) -> savvy::Result<Sexp> {
    let mut groups_r = OwnedListSexp::new(fit.groups.len(), false)?;
    for (idx, grp) in fit.groups.iter().enumerate() {
        groups_r.set_value(idx, usize_indices_to_r_one_based(grp)?)?;
    }
    let active = fit.active_groups();
    let mut out = OwnedListSexp::new(10, true)?;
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
        "loss",
        OwnedStringSexp::try_from_scalar(penalized_loss_name(fit.loss))?,
    )?;
    out.set_name_and_value(4, "groups", groups_r)?;
    out.set_name_and_value(5, "active_groups", usize_indices_to_r_one_based(&active)?)?;
    out.set_name_and_value(
        6,
        "objective",
        OwnedRealSexp::try_from_scalar(fit.objective)?,
    )?;
    out.set_name_and_value(
        7,
        "max_kkt_violation",
        OwnedRealSexp::try_from_scalar(fit.max_kkt_violation)?,
    )?;
    out.set_name_and_value(
        8,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(9, "converged", scalar_bool(fit.converged)?)?;
    Ok(out.into())
}

enum GroupLassoState {
    Single(GroupLassoFit),
    Path(GroupLassoPathFit),
    Cv(GroupLassoCvFit),
}

#[savvy]
struct GroupLassoHandle {
    state: GroupLassoState,
}

#[savvy]
impl GroupLassoHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        groups: Sexp,
        lam: f64,
        loss: &str,
        fit_intercept: bool,
        orthonormalize: bool,
        max_iter: i32,
        tol: f64,
        group_weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let grps = extract_one_based_index_groups(groups, "groups")?;
        let cfg = GroupLassoConfig {
            loss: parse_penalized_loss(loss)?,
            group_weights: opt_real_vec(group_weights, "group_weights")?,
            fit_intercept,
            orthonormalize,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = GroupLasso::fit(x_ref, y_s, &grps, validate_scalar_f64(lam, "lambda")?, &cfg)
            .map_err(so_err)?;
        Ok(Self {
            state: GroupLassoState::Single(fit),
        })
    }

    fn fit_path(
        x: RealSexp,
        y: RealSexp,
        groups: Sexp,
        n_lambdas: i32,
        loss: &str,
        fit_intercept: bool,
        orthonormalize: bool,
        max_iter: i32,
        tol: f64,
        lambdas: Option<RealSexp>,
        group_weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let grps = extract_one_based_index_groups(groups, "groups")?;
        let lam_vec = opt_real_vec(lambdas, "lambdas")?;
        let cfg = GroupLassoConfig {
            loss: parse_penalized_loss(loss)?,
            group_weights: opt_real_vec(group_weights, "group_weights")?,
            fit_intercept,
            orthonormalize,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = GroupLasso::fit_path(
            x_ref,
            y_s,
            &grps,
            lam_vec.as_deref(),
            validate_positive_usize(n_lambdas, "n_lambdas")?,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(Self {
            state: GroupLassoState::Path(fit),
        })
    }

    fn fit_cv(
        x: RealSexp,
        y: RealSexp,
        groups: Sexp,
        n_folds: i32,
        seed: i32,
        loss: &str,
        fit_intercept: bool,
        orthonormalize: bool,
        max_iter: i32,
        tol: f64,
        lambdas: Option<RealSexp>,
        group_weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let grps = extract_one_based_index_groups(groups, "groups")?;
        let lam_vec = opt_real_vec(lambdas, "lambdas")?;
        let cfg = GroupLassoConfig {
            loss: parse_penalized_loss(loss)?,
            group_weights: opt_real_vec(group_weights, "group_weights")?,
            fit_intercept,
            orthonormalize,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = GroupLasso::fit_cv(
            x_ref,
            y_s,
            &grps,
            lam_vec.as_deref(),
            validate_positive_usize(n_folds, "n_folds")?,
            validate_seed(seed)?,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(Self {
            state: GroupLassoState::Cv(fit),
        })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        match &self.state {
            GroupLassoState::Single(f) => group_lasso_fit_to_r(f),
            GroupLassoState::Path(p) => {
                let intercepts: Vec<f64> = p.fits.iter().map(|f| f.intercept).collect();
                let coefs: Vec<Vec<f64>> = p.fits.iter().map(|f| f.coefficients.clone()).collect();
                let objectives: Vec<f64> = p.fits.iter().map(|f| f.objective).collect();
                let converged: Vec<bool> = p.fits.iter().map(|f| f.converged).collect();
                let mut out = OwnedListSexp::new(5, true)?;
                out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&p.lambdas)?)?;
                out.set_name_and_value(
                    1,
                    "intercepts",
                    OwnedRealSexp::try_from_slice(&intercepts)?,
                )?;
                out.set_name_and_value(2, "coefficients", rows_to_r_matrix(&coefs)?)?;
                out.set_name_and_value(
                    3,
                    "objectives",
                    OwnedRealSexp::try_from_slice(&objectives)?,
                )?;
                out.set_name_and_value(
                    4,
                    "converged",
                    OwnedLogicalSexp::try_from_slice(&converged)?,
                )?;
                Ok(out.into())
            }
            GroupLassoState::Cv(cv) => {
                let mut out = OwnedListSexp::new(7, true)?;
                out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&cv.lambdas)?)?;
                out.set_name_and_value(
                    1,
                    "mean_cv_loss",
                    OwnedRealSexp::try_from_slice(&cv.mean_cv_loss)?,
                )?;
                out.set_name_and_value(
                    2,
                    "se_cv_loss",
                    OwnedRealSexp::try_from_slice(&cv.se_cv_loss)?,
                )?;
                out.set_name_and_value(
                    3,
                    "lambda_min",
                    OwnedRealSexp::try_from_scalar(cv.lambda_min)?,
                )?;
                out.set_name_and_value(
                    4,
                    "lambda_1se",
                    OwnedRealSexp::try_from_scalar(cv.lambda_1se)?,
                )?;
                out.set_name_and_value(5, "best_fit", group_lasso_fit_to_r(&cv.best_fit)?)?;
                out.set_name_and_value(6, "fit_1se", group_lasso_fit_to_r(&cv.fit_1se)?)?;
                Ok(out.into())
            }
        }
    }

    fn predict(
        &self,
        x_new: RealSexp,
        linear: bool,
        which: Option<&str>,
        path_index: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let pred_one = |f: &GroupLassoFit| -> savvy::Result<Vec<f64>> {
            if linear {
                f.predict_linear(xn_ref).map_err(so_err)
            } else {
                f.predict(xn_ref).map_err(so_err)
            }
        };
        match &self.state {
            GroupLassoState::Single(f) => {
                let p = pred_one(f)?;
                Ok(OwnedRealSexp::try_from_slice(&p)?.into())
            }
            GroupLassoState::Cv(cv) => {
                let target = match which.unwrap_or("lambda_min").to_ascii_lowercase().as_str() {
                    "lambda_min" | "lambda.min" | "min" => &cv.best_fit,
                    "lambda_1se" | "lambda.1se" | "1se" => &cv.fit_1se,
                    other => {
                        return Err(savvy::Error::new(format!(
                            "invalid `s` selector `{other}` (expected 'lambda_min' or 'lambda_1se')"
                        )));
                    }
                };
                let p = pred_one(target)?;
                Ok(OwnedRealSexp::try_from_slice(&p)?.into())
            }
            GroupLassoState::Path(path) => {
                if let Some(idx_r) = path_index {
                    let idx = validate_one_based_index(idx_r, "path_index")?;
                    let fit = path.fits.get(idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "path_index {idx_r} out of range 1..{}",
                            path.fits.len()
                        ))
                    })?;
                    let p = pred_one(fit)?;
                    return Ok(OwnedRealSexp::try_from_slice(&p)?.into());
                }
                let n_new = xn_ref.nrows();
                let k = path.fits.len();
                let mut mat = Mat::zeros(n_new, k);
                for (c, f) in path.fits.iter().enumerate() {
                    let p = pred_one(f)?;
                    for r in 0..n_new {
                        mat[(r, c)] = p[r];
                    }
                }
                mat_to_r_matrix(mat.as_ref(), None, None)
            }
        }
    }
}

fn sgl_fit_to_r(fit: &SparseGroupLassoFit) -> savvy::Result<Sexp> {
    let mut groups_r = OwnedListSexp::new(fit.groups.len(), false)?;
    for (idx, grp) in fit.groups.iter().enumerate() {
        groups_r.set_value(idx, usize_indices_to_r_one_based(grp)?)?;
    }
    let active = fit.active_groups();
    let mut out = OwnedListSexp::new(11, true)?;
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
        "loss",
        OwnedStringSexp::try_from_scalar(penalized_loss_name(fit.loss))?,
    )?;
    out.set_name_and_value(5, "groups", groups_r)?;
    out.set_name_and_value(6, "active_groups", usize_indices_to_r_one_based(&active)?)?;
    out.set_name_and_value(
        7,
        "objective",
        OwnedRealSexp::try_from_scalar(fit.objective)?,
    )?;
    out.set_name_and_value(
        8,
        "max_kkt_violation",
        OwnedRealSexp::try_from_scalar(fit.max_kkt_violation)?,
    )?;
    out.set_name_and_value(
        9,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(10, "converged", scalar_bool(fit.converged)?)?;
    Ok(out.into())
}

enum SparseGroupLassoState {
    Single(SparseGroupLassoFit),
    Path(SparseGroupLassoPathFit),
    Cv(SparseGroupLassoCvFit),
}

#[savvy]
struct SparseGroupLassoHandle {
    state: SparseGroupLassoState,
}

#[savvy]
impl SparseGroupLassoHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        groups: Sexp,
        lam: f64,
        alpha: f64,
        loss: &str,
        fit_intercept: bool,
        max_iter: i32,
        tol: f64,
        group_weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let grps = extract_one_based_index_groups(groups, "groups")?;
        let cfg = SparseGroupLassoConfig {
            loss: parse_penalized_loss(loss)?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            group_weights: opt_real_vec(group_weights, "group_weights")?,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit =
            SparseGroupLasso::fit(x_ref, y_s, &grps, validate_scalar_f64(lam, "lambda")?, &cfg)
                .map_err(so_err)?;
        Ok(Self {
            state: SparseGroupLassoState::Single(fit),
        })
    }

    fn fit_path(
        x: RealSexp,
        y: RealSexp,
        groups: Sexp,
        n_lambdas: i32,
        alpha: f64,
        loss: &str,
        fit_intercept: bool,
        max_iter: i32,
        tol: f64,
        lambdas: Option<RealSexp>,
        group_weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let grps = extract_one_based_index_groups(groups, "groups")?;
        let lam_vec = opt_real_vec(lambdas, "lambdas")?;
        let cfg = SparseGroupLassoConfig {
            loss: parse_penalized_loss(loss)?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            group_weights: opt_real_vec(group_weights, "group_weights")?,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = SparseGroupLasso::fit_path(
            x_ref,
            y_s,
            &grps,
            lam_vec.as_deref(),
            validate_positive_usize(n_lambdas, "n_lambdas")?,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(Self {
            state: SparseGroupLassoState::Path(fit),
        })
    }

    fn fit_cv(
        x: RealSexp,
        y: RealSexp,
        groups: Sexp,
        n_folds: i32,
        seed: i32,
        alpha: f64,
        loss: &str,
        fit_intercept: bool,
        max_iter: i32,
        tol: f64,
        lambdas: Option<RealSexp>,
        group_weights: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let grps = extract_one_based_index_groups(groups, "groups")?;
        let lam_vec = opt_real_vec(lambdas, "lambdas")?;
        let cfg = SparseGroupLassoConfig {
            loss: parse_penalized_loss(loss)?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            group_weights: opt_real_vec(group_weights, "group_weights")?,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = SparseGroupLasso::fit_cv(
            x_ref,
            y_s,
            &grps,
            lam_vec.as_deref(),
            validate_positive_usize(n_folds, "n_folds")?,
            validate_seed(seed)?,
            &cfg,
        )
        .map_err(so_err)?;
        Ok(Self {
            state: SparseGroupLassoState::Cv(fit),
        })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        match &self.state {
            SparseGroupLassoState::Single(f) => sgl_fit_to_r(f),
            SparseGroupLassoState::Path(p) => {
                let intercepts: Vec<f64> = p.fits.iter().map(|f| f.intercept).collect();
                let coefs: Vec<Vec<f64>> = p.fits.iter().map(|f| f.coefficients.clone()).collect();
                let objectives: Vec<f64> = p.fits.iter().map(|f| f.objective).collect();
                let converged: Vec<bool> = p.fits.iter().map(|f| f.converged).collect();
                let mut out = OwnedListSexp::new(5, true)?;
                out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&p.lambdas)?)?;
                out.set_name_and_value(
                    1,
                    "intercepts",
                    OwnedRealSexp::try_from_slice(&intercepts)?,
                )?;
                out.set_name_and_value(2, "coefficients", rows_to_r_matrix(&coefs)?)?;
                out.set_name_and_value(
                    3,
                    "objectives",
                    OwnedRealSexp::try_from_slice(&objectives)?,
                )?;
                out.set_name_and_value(
                    4,
                    "converged",
                    OwnedLogicalSexp::try_from_slice(&converged)?,
                )?;
                Ok(out.into())
            }
            SparseGroupLassoState::Cv(cv) => {
                let mut out = OwnedListSexp::new(7, true)?;
                out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&cv.lambdas)?)?;
                out.set_name_and_value(
                    1,
                    "mean_cv_loss",
                    OwnedRealSexp::try_from_slice(&cv.mean_cv_loss)?,
                )?;
                out.set_name_and_value(
                    2,
                    "se_cv_loss",
                    OwnedRealSexp::try_from_slice(&cv.se_cv_loss)?,
                )?;
                out.set_name_and_value(
                    3,
                    "lambda_min",
                    OwnedRealSexp::try_from_scalar(cv.lambda_min)?,
                )?;
                out.set_name_and_value(
                    4,
                    "lambda_1se",
                    OwnedRealSexp::try_from_scalar(cv.lambda_1se)?,
                )?;
                out.set_name_and_value(5, "best_fit", sgl_fit_to_r(&cv.best_fit)?)?;
                out.set_name_and_value(6, "fit_1se", sgl_fit_to_r(&cv.fit_1se)?)?;
                Ok(out.into())
            }
        }
    }

    fn predict(
        &self,
        x_new: RealSexp,
        linear: bool,
        which: Option<&str>,
        path_index: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let pred_one = |f: &SparseGroupLassoFit| -> savvy::Result<Vec<f64>> {
            if linear {
                f.predict_linear(xn_ref).map_err(so_err)
            } else {
                f.predict(xn_ref).map_err(so_err)
            }
        };
        match &self.state {
            SparseGroupLassoState::Single(f) => {
                let p = pred_one(f)?;
                Ok(OwnedRealSexp::try_from_slice(&p)?.into())
            }
            SparseGroupLassoState::Cv(cv) => {
                let target = match which.unwrap_or("lambda_min").to_ascii_lowercase().as_str() {
                    "lambda_min" | "lambda.min" | "min" => &cv.best_fit,
                    "lambda_1se" | "lambda.1se" | "1se" => &cv.fit_1se,
                    other => {
                        return Err(savvy::Error::new(format!(
                            "invalid `s` selector `{other}` (expected 'lambda_min' or 'lambda_1se')"
                        )));
                    }
                };
                let p = pred_one(target)?;
                Ok(OwnedRealSexp::try_from_slice(&p)?.into())
            }
            SparseGroupLassoState::Path(path) => {
                if let Some(idx_r) = path_index {
                    let idx = validate_one_based_index(idx_r, "path_index")?;
                    let fit = path.fits.get(idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "path_index {idx_r} out of range 1..{}",
                            path.fits.len()
                        ))
                    })?;
                    let p = pred_one(fit)?;
                    return Ok(OwnedRealSexp::try_from_slice(&p)?.into());
                }
                let n_new = xn_ref.nrows();
                let k = path.fits.len();
                let mut mat = Mat::zeros(n_new, k);
                for (c, f) in path.fits.iter().enumerate() {
                    let p = pred_one(f)?;
                    for r in 0..n_new {
                        mat[(r, c)] = p[r];
                    }
                }
                mat_to_r_matrix(mat.as_ref(), None, None)
            }
        }
    }
}

#[savvy]
struct FusedLassoHandle {
    fit: FusedLassoFit,
}

#[savvy]
impl FusedLassoHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        lambda_1: f64,
        lambda_2: f64,
        fit_intercept: bool,
        solver: &str,
        max_iter: i32,
        tol: f64,
        rho: Option<f64>,
        penalty_matrix: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let cfg = FusedLassoConfig {
            lambda_1: validate_scalar_f64(lambda_1, "lambda_1")?,
            lambda_2: validate_scalar_f64(lambda_2, "lambda_2")?,
            fit_intercept,
            solver: parse_fused_lasso_solver(solver)?,
            rho: opt_scalar_f64(rho, "rho")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = match penalty_matrix {
            Some(ref d_mat) => {
                let d_ref = real_matrix_as_mat_ref(d_mat, "penalty_matrix")?;
                FusedLasso::fit_graph(x_ref, y_s, d_ref, &cfg).map_err(so_err)?
            }
            None => FusedLasso::fit(x_ref, y_s, &cfg).map_err(so_err)?,
        };
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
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
        out.set_name_and_value(2, "lambda_1", OwnedRealSexp::try_from_scalar(fit.lambda_1)?)?;
        out.set_name_and_value(3, "lambda_2", OwnedRealSexp::try_from_scalar(fit.lambda_2)?)?;
        out.set_name_and_value(
            4,
            "objective",
            OwnedRealSexp::try_from_scalar(fit.objective)?,
        )?;
        out.set_name_and_value(
            5,
            "primal_residual",
            OwnedRealSexp::try_from_scalar(fit.primal_residual)?,
        )?;
        out.set_name_and_value(
            6,
            "dual_residual",
            OwnedRealSexp::try_from_scalar(fit.dual_residual)?,
        )?;
        out.set_name_and_value(
            7,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
        )?;
        out.set_name_and_value(8, "converged", scalar_bool(fit.converged)?)?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let preds = self.fit.predict(xn_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }
}

fn nonconvex_fit_to_r(fit: &NonconvexFit) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(
        0,
        "penalty",
        OwnedStringSexp::try_from_scalar(nonconvex_penalty_name(fit.penalty))?,
    )?;
    out.set_name_and_value(
        1,
        "intercept",
        OwnedRealSexp::try_from_scalar(fit.intercept)?,
    )?;
    out.set_name_and_value(
        2,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(3, "lambda", OwnedRealSexp::try_from_scalar(fit.lambda)?)?;
    out.set_name_and_value(4, "gamma", OwnedRealSexp::try_from_scalar(fit.gamma)?)?;
    out.set_name_and_value(5, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(
        6,
        "loss",
        OwnedStringSexp::try_from_scalar(penalized_loss_name(fit.loss))?,
    )?;
    out.set_name_and_value(
        7,
        "objective",
        OwnedRealSexp::try_from_scalar(fit.objective)?,
    )?;
    out.set_name_and_value(8, "is_locally_convex", scalar_bool(fit.is_locally_convex)?)?;
    out.set_name_and_value(
        9,
        "min_active_hessian_eig",
        OwnedRealSexp::try_from_scalar(fit.min_active_hessian_eig)?,
    )?;
    out.set_name_and_value(10, "hbic", OwnedRealSexp::try_from_scalar(fit.hbic)?)?;
    out.set_name_and_value(
        11,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(12, "converged", scalar_bool(fit.converged)?)?;
    Ok(out.into())
}

enum NonconvexState {
    Single(NonconvexFit),
    Path(NonconvexPathFit),
    Cv(NonconvexCvFit),
}

#[savvy]
struct NonconvexHandle {
    state: NonconvexState,
}

#[savvy]
impl NonconvexHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        penalty: &str,
        lam: f64,
        loss: &str,
        method: &str,
        alpha: f64,
        fit_intercept: bool,
        max_iter: i32,
        lla_steps: i32,
        tol: f64,
        gamma: Option<f64>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let lam_v = validate_scalar_f64(lam, "lambda")?;
        let cfg = NonconvexConfig {
            loss: parse_penalized_loss(loss)?,
            method: parse_nonconvex_method(method)?,
            gamma: opt_scalar_f64(gamma, "gamma")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            lla_steps: validate_positive_usize(lla_steps, "lla_steps")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = match penalty.to_ascii_lowercase().as_str() {
            "scad" => ScadRegression::fit(x_ref, y_s, lam_v, &cfg).map_err(so_err)?,
            "mcp" => McpRegression::fit(x_ref, y_s, lam_v, &cfg).map_err(so_err)?,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid nonconvex penalty `{other}` (expected 'scad' or 'mcp')"
                )));
            }
        };
        Ok(Self {
            state: NonconvexState::Single(fit),
        })
    }

    fn fit_path(
        x: RealSexp,
        y: RealSexp,
        penalty: &str,
        n_lambdas: i32,
        loss: &str,
        method: &str,
        alpha: f64,
        fit_intercept: bool,
        max_iter: i32,
        lla_steps: i32,
        tol: f64,
        gamma: Option<f64>,
        lambdas: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let lam_vec = opt_real_vec(lambdas, "lambdas")?;
        let n_lam = validate_positive_usize(n_lambdas, "n_lambdas")?;
        let cfg = NonconvexConfig {
            loss: parse_penalized_loss(loss)?,
            method: parse_nonconvex_method(method)?,
            gamma: opt_scalar_f64(gamma, "gamma")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            lla_steps: validate_positive_usize(lla_steps, "lla_steps")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = match penalty.to_ascii_lowercase().as_str() {
            "scad" => ScadRegression::fit_path(x_ref, y_s, lam_vec.as_deref(), n_lam, &cfg)
                .map_err(so_err)?,
            "mcp" => McpRegression::fit_path(x_ref, y_s, lam_vec.as_deref(), n_lam, &cfg)
                .map_err(so_err)?,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid nonconvex penalty `{other}` (expected 'scad' or 'mcp')"
                )));
            }
        };
        Ok(Self {
            state: NonconvexState::Path(fit),
        })
    }

    fn fit_cv(
        x: RealSexp,
        y: RealSexp,
        penalty: &str,
        n_folds: i32,
        seed: i32,
        loss: &str,
        method: &str,
        alpha: f64,
        fit_intercept: bool,
        max_iter: i32,
        lla_steps: i32,
        tol: f64,
        gamma: Option<f64>,
        lambdas: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let lam_vec = opt_real_vec(lambdas, "lambdas")?;
        let nf = validate_positive_usize(n_folds, "n_folds")?;
        let sd = validate_seed(seed)?;
        let cfg = NonconvexConfig {
            loss: parse_penalized_loss(loss)?,
            method: parse_nonconvex_method(method)?,
            gamma: opt_scalar_f64(gamma, "gamma")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            fit_intercept,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            lla_steps: validate_positive_usize(lla_steps, "lla_steps")?,
            tol: validate_scalar_f64(tol, "tol")?,
        };
        let fit = match penalty.to_ascii_lowercase().as_str() {
            "scad" => ScadRegression::fit_cv(x_ref, y_s, lam_vec.as_deref(), nf, sd, &cfg)
                .map_err(so_err)?,
            "mcp" => McpRegression::fit_cv(x_ref, y_s, lam_vec.as_deref(), nf, sd, &cfg)
                .map_err(so_err)?,
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid nonconvex penalty `{other}` (expected 'scad' or 'mcp')"
                )));
            }
        };
        Ok(Self {
            state: NonconvexState::Cv(fit),
        })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        match &self.state {
            NonconvexState::Single(f) => nonconvex_fit_to_r(f),
            NonconvexState::Path(p) => {
                let intercepts: Vec<f64> = p.fits.iter().map(|f| f.intercept).collect();
                let coefs: Vec<Vec<f64>> = p.fits.iter().map(|f| f.coefficients.clone()).collect();
                let hbics: Vec<f64> = p.fits.iter().map(|f| f.hbic).collect();
                let locally_convex: Vec<bool> =
                    p.fits.iter().map(|f| f.is_locally_convex).collect();
                let converged: Vec<bool> = p.fits.iter().map(|f| f.converged).collect();
                let mut out = OwnedListSexp::new(8, true)?;
                out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&p.lambdas)?)?;
                out.set_name_and_value(
                    1,
                    "intercepts",
                    OwnedRealSexp::try_from_slice(&intercepts)?,
                )?;
                out.set_name_and_value(2, "coefficients", rows_to_r_matrix(&coefs)?)?;
                out.set_name_and_value(3, "hbic", OwnedRealSexp::try_from_slice(&hbics)?)?;
                out.set_name_and_value(
                    4,
                    "is_locally_convex",
                    OwnedLogicalSexp::try_from_slice(&locally_convex)?,
                )?;
                out.set_name_and_value(
                    5,
                    "converged",
                    OwnedLogicalSexp::try_from_slice(&converged)?,
                )?;
                match p.convex_min_idx {
                    Some(idx) => out.set_name_and_value(
                        6,
                        "convex_min_idx",
                        OwnedIntegerSexp::try_from_scalar(usize_to_i32(idx + 1))?,
                    )?,
                    None => out.set_name_and_value(6, "convex_min_idx", NullSexp)?,
                }
                out.set_name_and_value(
                    7,
                    "hbic_best_idx",
                    OwnedIntegerSexp::try_from_scalar(usize_to_i32(p.hbic_best_idx + 1))?,
                )?;
                Ok(out.into())
            }
            NonconvexState::Cv(cv) => {
                let mut out = OwnedListSexp::new(7, true)?;
                out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&cv.lambdas)?)?;
                out.set_name_and_value(
                    1,
                    "mean_cv_loss",
                    OwnedRealSexp::try_from_slice(&cv.mean_cv_loss)?,
                )?;
                out.set_name_and_value(
                    2,
                    "se_cv_loss",
                    OwnedRealSexp::try_from_slice(&cv.se_cv_loss)?,
                )?;
                out.set_name_and_value(
                    3,
                    "lambda_min",
                    OwnedRealSexp::try_from_scalar(cv.lambda_min)?,
                )?;
                out.set_name_and_value(
                    4,
                    "lambda_1se",
                    OwnedRealSexp::try_from_scalar(cv.lambda_1se)?,
                )?;
                out.set_name_and_value(5, "best_fit", nonconvex_fit_to_r(&cv.best_fit)?)?;
                out.set_name_and_value(6, "fit_1se", nonconvex_fit_to_r(&cv.fit_1se)?)?;
                Ok(out.into())
            }
        }
    }

    fn predict(
        &self,
        x_new: RealSexp,
        linear: bool,
        which: Option<&str>,
        path_index: Option<i32>,
    ) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let pred_one = |f: &NonconvexFit| -> savvy::Result<Vec<f64>> {
            if linear {
                f.predict_linear(xn_ref).map_err(so_err)
            } else {
                f.predict(xn_ref).map_err(so_err)
            }
        };
        match &self.state {
            NonconvexState::Single(f) => {
                let p = pred_one(f)?;
                Ok(OwnedRealSexp::try_from_slice(&p)?.into())
            }
            NonconvexState::Cv(cv) => {
                let target = match which.unwrap_or("lambda_min").to_ascii_lowercase().as_str() {
                    "lambda_min" | "lambda.min" | "min" => &cv.best_fit,
                    "lambda_1se" | "lambda.1se" | "1se" => &cv.fit_1se,
                    other => {
                        return Err(savvy::Error::new(format!(
                            "invalid `s` selector `{other}` (expected 'lambda_min' or 'lambda_1se')"
                        )));
                    }
                };
                let p = pred_one(target)?;
                Ok(OwnedRealSexp::try_from_slice(&p)?.into())
            }
            NonconvexState::Path(path) => {
                if let Some(idx_r) = path_index {
                    let idx = validate_one_based_index(idx_r, "path_index")?;
                    let fit = path.fits.get(idx).ok_or_else(|| {
                        savvy::Error::new(format!(
                            "path_index {idx_r} out of range 1..{}",
                            path.fits.len()
                        ))
                    })?;
                    let p = pred_one(fit)?;
                    return Ok(OwnedRealSexp::try_from_slice(&p)?.into());
                }
                let n_new = xn_ref.nrows();
                let k = path.fits.len();
                let mut mat = Mat::zeros(n_new, k);
                for (c, f) in path.fits.iter().enumerate() {
                    let p = pred_one(f)?;
                    for r in 0..n_new {
                        mat[(r, c)] = p[r];
                    }
                }
                mat_to_r_matrix(mat.as_ref(), None, None)
            }
        }
    }
}

#[savvy]
fn rs_reg_knockoff_threshold(w_stats: RealSexp, fdr: f64, mode: &str) -> savvy::Result<Sexp> {
    let w = validate_finite_real_slice("w_stats", w_stats.as_slice())?;
    let q = validate_scalar_f64(fdr, "fdr")?;
    let m = parse_knockoff_fdr_mode(mode)?;
    let t = knockoff_threshold(w, q, m).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(t)?.into())
}

#[savvy]
fn rs_reg_solve_knockoff_s(
    sigma: RealSexp,
    method: &str,
    asdp_max_block: i32,
) -> savvy::Result<Sexp> {
    let sig_ref = real_matrix_as_mat_ref(&sigma, "sigma")?;
    let m = parse_knockoff_method(method)?;
    let mb = validate_positive_usize(asdp_max_block, "asdp_max_block")?;
    let s = solve_knockoff_s(sig_ref, m, mb).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&s)?.into())
}

fn knockoff_result_to_r(res: KnockoffResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "selected", usize_indices_to_r_one_based(&res.selected)?)?;
    out.set_name_and_value(1, "w_stats", OwnedRealSexp::try_from_slice(&res.w_stats)?)?;
    out.set_name_and_value(
        2,
        "threshold",
        OwnedRealSexp::try_from_scalar(res.threshold)?,
    )?;
    out.set_name_and_value(3, "s_vec", OwnedRealSexp::try_from_slice(&res.s_vec)?)?;
    out.set_name_and_value(
        4,
        "x_tilde",
        mat_to_r_matrix(res.x_tilde.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(5, "fdr", OwnedRealSexp::try_from_scalar(res.fdr)?)?;
    out.set_name_and_value(
        6,
        "fdr_mode",
        OwnedStringSexp::try_from_scalar(knockoff_fdr_mode_name(res.fdr_mode))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_fixed_x_knockoffs(
    x: RealSexp,
    method: &str,
    stat: &str,
    fdr_mode: &str,
    fdr: f64,
    fit_intercept: bool,
    asdp_max_block: i32,
    n_folds: i32,
    seed: i32,
    y: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let m = parse_knockoff_method(method)?;
    let mb = validate_positive_usize(asdp_max_block, "asdp_max_block")?;
    let sd = validate_seed(seed)?;
    if let Some(y_sexp) = y {
        let y_s = validate_finite_real_slice("y", y_sexp.as_slice())?;
        let cfg = KnockoffConfig {
            method: m,
            stat: parse_knockoff_stat(stat)?,
            fdr_mode: parse_knockoff_fdr_mode(fdr_mode)?,
            fdr: validate_scalar_f64(fdr, "fdr")?,
            fit_intercept,
            asdp_max_block: mb,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            seed: sd,
        };
        let res = FixedXKnockoffs::select(x_ref, y_s, &cfg).map_err(so_err)?;
        return knockoff_result_to_r(res);
    }
    let (x_tilde, s_vec) =
        FixedXKnockoffs::construct(x_ref, m, fit_intercept, mb, sd).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "x_tilde", mat_to_r_matrix(x_tilde.as_ref(), None, None)?)?;
    out.set_name_and_value(1, "s_vec", OwnedRealSexp::try_from_slice(&s_vec)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_model_x_knockoffs(
    x: RealSexp,
    method: &str,
    stat: &str,
    fdr_mode: &str,
    fdr: f64,
    fit_intercept: bool,
    asdp_max_block: i32,
    n_folds: i32,
    seed: i32,
    y: Option<RealSexp>,
    mu: Option<RealSexp>,
    sigma: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let m = parse_knockoff_method(method)?;
    let mb = validate_positive_usize(asdp_max_block, "asdp_max_block")?;
    let sd = validate_seed(seed)?;
    let mu_vec = opt_real_vec(mu, "mu")?;
    let sig_ref = match sigma {
        Some(ref s) => Some(real_matrix_as_mat_ref(s, "sigma")?),
        None => None,
    };
    if let Some(y_sexp) = y {
        let y_s = validate_finite_real_slice("y", y_sexp.as_slice())?;
        let cfg = KnockoffConfig {
            method: m,
            stat: parse_knockoff_stat(stat)?,
            fdr_mode: parse_knockoff_fdr_mode(fdr_mode)?,
            fdr: validate_scalar_f64(fdr, "fdr")?,
            fit_intercept,
            asdp_max_block: mb,
            n_folds: validate_positive_usize(n_folds, "n_folds")?,
            seed: sd,
        };
        let res = ModelXKnockoffs::select(x_ref, y_s, mu_vec.as_deref(), sig_ref, &cfg)
            .map_err(so_err)?;
        return knockoff_result_to_r(res);
    }
    let (x_tilde, s_vec) =
        ModelXKnockoffs::construct(x_ref, mu_vec.as_deref(), sig_ref, m, mb, sd).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "x_tilde", mat_to_r_matrix(x_tilde.as_ref(), None, None)?)?;
    out.set_name_and_value(1, "s_vec", OwnedRealSexp::try_from_slice(&s_vec)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_selective_inference_lasso(
    x: RealSexp,
    y: RealSexp,
    lam: f64,
    sigma: f64,
    lambda_scale: &str,
    fit_intercept: bool,
    alpha: f64,
    active_tol: f64,
    kkt_tol: f64,
    beta_hat: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let bh = opt_real_vec(beta_hat, "beta_hat")?;
    let cfg = SelectiveInferenceConfig {
        lambda_scale: parse_lasso_lambda_scale(lambda_scale)?,
        fit_intercept,
        alpha: validate_scalar_f64(alpha, "alpha")?,
        active_tol: validate_scalar_f64(active_tol, "active_tol")?,
        kkt_tol: validate_scalar_f64(kkt_tol, "kkt_tol")?,
    };
    let res = selective_inference_lasso(
        x_ref,
        y_s,
        validate_scalar_f64(lam, "lambda")?,
        validate_scalar_f64(sigma, "sigma")?,
        bh.as_deref(),
        &cfg,
    )
    .map_err(so_err)?;

    let k = res.rows.len();
    let mut features = Vec::with_capacity(k);
    let mut estimates = Vec::with_capacity(k);
    let mut lasso_coefs = Vec::with_capacity(k);
    let mut std_errors = Vec::with_capacity(k);
    let mut v_minus = Vec::with_capacity(k);
    let mut v_plus = Vec::with_capacity(k);
    let mut p_values = Vec::with_capacity(k);
    let mut conf_low = Vec::with_capacity(k);
    let mut conf_high = Vec::with_capacity(k);
    let mut cis = Vec::with_capacity(k);
    for r in res.rows {
        features.push(usize_to_i32(r.feature + 1));
        estimates.push(r.estimate);
        lasso_coefs.push(r.lasso_coef);
        std_errors.push(r.std_error);
        v_minus.push(r.v_minus);
        v_plus.push(r.v_plus);
        p_values.push(r.p_value);
        conf_low.push(r.conf_int.lower);
        conf_high.push(r.conf_int.upper);
        cis.push(r.conf_int);
    }
    let signs_i32: Vec<i32> = res.signs.iter().map(|&s| i32::from(s)).collect();

    let mut rows_list = OwnedListSexp::new(9, true)?;
    rows_list.set_name_and_value(0, "feature", OwnedIntegerSexp::try_from_slice(&features)?)?;
    rows_list.set_name_and_value(1, "estimate", OwnedRealSexp::try_from_slice(&estimates)?)?;
    rows_list.set_name_and_value(
        2,
        "lasso_coef",
        OwnedRealSexp::try_from_slice(&lasso_coefs)?,
    )?;
    rows_list.set_name_and_value(3, "std_error", OwnedRealSexp::try_from_slice(&std_errors)?)?;
    rows_list.set_name_and_value(4, "v_minus", OwnedRealSexp::try_from_slice(&v_minus)?)?;
    rows_list.set_name_and_value(5, "v_plus", OwnedRealSexp::try_from_slice(&v_plus)?)?;
    rows_list.set_name_and_value(6, "p_value", OwnedRealSexp::try_from_slice(&p_values)?)?;
    rows_list.set_name_and_value(7, "conf_low", OwnedRealSexp::try_from_slice(&conf_low)?)?;
    rows_list.set_name_and_value(8, "conf_high", OwnedRealSexp::try_from_slice(&conf_high)?)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "active_set",
        usize_indices_to_r_one_based(&res.active_set)?,
    )?;
    out.set_name_and_value(1, "signs", OwnedIntegerSexp::try_from_slice(&signs_i32)?)?;
    out.set_name_and_value(
        2,
        "lambda_raw",
        OwnedRealSexp::try_from_scalar(res.lambda_raw)?,
    )?;
    out.set_name_and_value(3, "sigma", OwnedRealSexp::try_from_scalar(res.sigma)?)?;
    out.set_name_and_value(4, "rows", rows_list)?;
    out.set_name_and_value(5, "conf_int", conf_ints_to_r_matrix(&cis, None)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_selective_inference_polyhedral(
    y: RealSexp,
    a_mat: RealSexp,
    b_vec: RealSexp,
    eta: RealSexp,
    sigma: f64,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let a_ref = real_matrix_as_mat_ref(&a_mat, "a_mat")?;
    let b_s = validate_finite_real_slice("b_vec", b_vec.as_slice())?;
    let eta_s = validate_finite_real_slice("eta", eta.as_slice())?;
    let res = selective_inference_polyhedral(
        y_s,
        a_ref,
        b_s,
        eta_s,
        validate_scalar_f64(sigma, "sigma")?,
        validate_scalar_f64(alpha, "alpha")?,
    )
    .map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(res.estimate)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(2, "v_minus", OwnedRealSexp::try_from_scalar(res.v_minus)?)?;
    out.set_name_and_value(3, "v_plus", OwnedRealSexp::try_from_scalar(res.v_plus)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(5, "conf_int", conf_int_to_r(res.conf_int)?)?;
    Ok(out.into())
}

// ============================================================================
// 14. Functional Data Analysis (FDA): Quadrature, Depth, Registration, FPCA,
//     PACE, Scalar-on-Function (SoFR), and Function-on-Scalar (FoSR)
// ============================================================================

#[savvy]
fn rs_reg_quadrature_weights(grid: RealSexp, rule: &str) -> savvy::Result<Sexp> {
    let g = validate_finite_real_slice("grid", grid.as_slice())?;
    let r = parse_quadrature_rule(rule)?;
    let w = quadrature_weights(g, r).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&w)?.into())
}

#[savvy]
fn rs_reg_modified_band_depth(curves: RealSexp, grid: Option<RealSexp>) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&curves, "curves")?;
    let g_vec = opt_real_vec(grid, "grid")?;
    let d = modified_band_depth(c_ref, g_vec.as_deref()).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&d)?.into())
}

#[savvy]
fn rs_reg_fraiman_muniz_depth(curves: RealSexp, grid: Option<RealSexp>) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&curves, "curves")?;
    let g_vec = opt_real_vec(grid, "grid")?;
    let d = fraiman_muniz_depth(c_ref, g_vec.as_deref()).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&d)?.into())
}

fn registration_result_to_r(res: RegistrationResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "registered",
        mat_to_r_matrix(res.registered.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(1, "warps", mat_to_r_matrix(res.warps.as_ref(), None, None)?)?;
    out.set_name_and_value(2, "grid", OwnedRealSexp::try_from_slice(&res.grid)?)?;
    out.set_name_and_value(3, "template", OwnedRealSexp::try_from_slice(&res.template)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_reg_register_landmark(
    curves: RealSexp,
    grid: RealSexp,
    landmarks: RealSexp,
) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&curves, "curves")?;
    let g = validate_finite_real_slice("grid", grid.as_slice())?;
    let l_ref = real_matrix_as_mat_ref(&landmarks, "landmarks")?;
    let res = register_landmark(c_ref, g, l_ref).map_err(so_err)?;
    registration_result_to_r(res)
}

#[savvy]
fn rs_reg_register_srvf(
    curves: RealSexp,
    grid: RealSexp,
    lambda_warp: f64,
    max_karcher_iter: i32,
    dp_nbhd: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&curves, "curves")?;
    let g = validate_finite_real_slice("grid", grid.as_slice())?;
    let cfg = SrvfConfig {
        lambda_warp: validate_scalar_f64(lambda_warp, "lambda_warp")?,
        max_karcher_iter: validate_positive_usize(max_karcher_iter, "max_karcher_iter")?,
        dp_nbhd: validate_positive_usize(dp_nbhd, "dp_nbhd")?,
        tol: validate_scalar_f64(tol, "tol")?,
    };
    let res = register_srvf(c_ref, g, &cfg).map_err(so_err)?;
    registration_result_to_r(res)
}

#[savvy]
struct FpcaHandle {
    fit: FpcaFit,
}

#[savvy]
impl FpcaHandle {
    fn fit(
        curves: RealSexp,
        grid: RealSexp,
        variance_explained: f64,
        smoothing_lambda: f64,
        quadrature: &str,
        n_components: Option<i32>,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&curves, "curves")?;
        let g = validate_finite_real_slice("grid", grid.as_slice())?;
        let cfg = FpcaConfig {
            n_components: opt_pos_usize(n_components, "n_components")?,
            variance_explained: validate_scalar_f64(variance_explained, "variance_explained")?,
            smoothing_lambda: validate_scalar_f64(smoothing_lambda, "smoothing_lambda")?,
            quadrature: parse_quadrature_rule(quadrature)?,
        };
        let fit = Fpca::fit(c_ref, g, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let mut out = OwnedListSexp::new(9, true)?;
        out.set_name_and_value(0, "grid", OwnedRealSexp::try_from_slice(&fit.grid)?)?;
        out.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(&fit.weights)?)?;
        out.set_name_and_value(2, "mean", OwnedRealSexp::try_from_slice(&fit.mean)?)?;
        out.set_name_and_value(
            3,
            "eigenvalues",
            OwnedRealSexp::try_from_slice(&fit.eigenvalues)?,
        )?;
        out.set_name_and_value(
            4,
            "variance_ratio",
            OwnedRealSexp::try_from_slice(&fit.variance_ratio)?,
        )?;
        out.set_name_and_value(
            5,
            "cumulative_variance_ratio",
            OwnedRealSexp::try_from_slice(&fit.cumulative_variance_ratio)?,
        )?;
        out.set_name_and_value(
            6,
            "eigenfunctions",
            mat_to_r_matrix(fit.eigenfunctions.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            7,
            "scores",
            mat_to_r_matrix(fit.scores.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            8,
            "covariance",
            mat_to_r_matrix(fit.covariance.as_ref(), None, None)?,
        )?;
        Ok(out.into())
    }

    fn project(&self, curves: RealSexp) -> savvy::Result<Sexp> {
        let c_ref = real_matrix_as_mat_ref(&curves, "curves")?;
        let scores = self.fit.project(c_ref).map_err(so_err)?;
        mat_to_r_matrix(scores.as_ref(), None, None)
    }

    fn reconstruct(&self, scores: RealSexp) -> savvy::Result<Sexp> {
        let s_ref = real_matrix_as_mat_ref(&scores, "scores")?;
        let curves = self.fit.reconstruct(s_ref).map_err(so_err)?;
        mat_to_r_matrix(curves.as_ref(), None, None)
    }
}

#[savvy]
struct PaceHandle {
    fit: PaceFit,
}

#[savvy]
impl PaceHandle {
    fn fit(
        subjects_list: ListSexp,
        grid_size: i32,
        variance_explained: f64,
        mean_n_basis: i32,
        cov_n_basis: i32,
        grid: Option<RealSexp>,
        n_components: Option<i32>,
    ) -> savvy::Result<Self> {
        let mut subjects = Vec::with_capacity(subjects_list.len());
        for (idx, (_, elem)) in subjects_list.iter().enumerate() {
            let item = match elem.into_typed() {
                TypedSexp::List(l) => l,
                _ => {
                    return Err(savvy::Error::new(format!(
                        "subjects[[{}]] must be a list(times = ..., values = ...)",
                        idx + 1
                    )));
                }
            };
            let t_s = find_opt_list_field(&item, "times").ok_or_else(|| {
                savvy::Error::new(format!("subjects[[{}]] is missing `times`", idx + 1))
            })?;
            let v_s = find_opt_list_field(&item, "values").ok_or_else(|| {
                savvy::Error::new(format!("subjects[[{}]] is missing `values`", idx + 1))
            })?;
            subjects.push(SparseCurve {
                times: extract_finite_vec_sexp(t_s, &format!("subjects[[{}]]$times", idx + 1))?,
                values: extract_finite_vec_sexp(v_s, &format!("subjects[[{}]]$values", idx + 1))?,
            });
        }
        let cfg = PaceConfig {
            grid: opt_real_vec(grid, "grid")?,
            grid_size: validate_positive_usize(grid_size, "grid_size")?,
            n_components: opt_pos_usize(n_components, "n_components")?,
            variance_explained: validate_scalar_f64(variance_explained, "variance_explained")?,
            mean_n_basis: validate_positive_usize(mean_n_basis, "mean_n_basis")?,
            cov_n_basis: validate_positive_usize(cov_n_basis, "cov_n_basis")?,
        };
        let fit = Fpca::fit_sparse(&subjects, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let mut scovs = OwnedListSexp::new(fit.score_covs.len(), false)?;
        for (idx, cov) in fit.score_covs.iter().enumerate() {
            scovs.set_value(idx, mat_to_r_matrix(cov.as_ref(), None, None)?)?;
        }
        let mut out = OwnedListSexp::new(12, true)?;
        out.set_name_and_value(0, "grid", OwnedRealSexp::try_from_slice(&fit.grid)?)?;
        out.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(&fit.weights)?)?;
        out.set_name_and_value(2, "mean", OwnedRealSexp::try_from_slice(&fit.mean)?)?;
        out.set_name_and_value(
            3,
            "eigenvalues",
            OwnedRealSexp::try_from_slice(&fit.eigenvalues)?,
        )?;
        out.set_name_and_value(
            4,
            "variance_ratio",
            OwnedRealSexp::try_from_slice(&fit.variance_ratio)?,
        )?;
        out.set_name_and_value(
            5,
            "eigenfunctions",
            mat_to_r_matrix(fit.eigenfunctions.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            6,
            "covariance_psd",
            mat_to_r_matrix(fit.covariance_psd.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            7,
            "noise_variance",
            OwnedRealSexp::try_from_scalar(fit.noise_variance)?,
        )?;
        out.set_name_and_value(
            8,
            "scores",
            mat_to_r_matrix(fit.scores.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(9, "score_covs", scovs)?;
        out.set_name_and_value(
            10,
            "reconstructed",
            mat_to_r_matrix(fit.reconstructed.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            11,
            "reconstructed_se",
            mat_to_r_matrix(fit.reconstructed_se.as_ref(), None, None)?,
        )?;
        Ok(out.into())
    }

    fn predict_subject(&self, times: RealSexp, values: RealSexp) -> savvy::Result<Sexp> {
        let curve = SparseCurve {
            times: validate_finite_real_slice("times", times.as_slice())?.to_vec(),
            values: validate_finite_real_slice("values", values.as_slice())?.to_vec(),
        };
        let (scores, score_cov, recon, recon_se) =
            self.fit.predict_subject(&curve).map_err(so_err)?;
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(0, "scores", OwnedRealSexp::try_from_slice(&scores)?)?;
        out.set_name_and_value(
            1,
            "score_cov",
            mat_to_r_matrix(score_cov.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(2, "reconstructed", OwnedRealSexp::try_from_slice(&recon)?)?;
        out.set_name_and_value(
            3,
            "reconstructed_se",
            OwnedRealSexp::try_from_slice(&recon_se)?,
        )?;
        Ok(out.into())
    }
}

struct OwnedFuncPred {
    curves: Mat<f64>,
    grid: Vec<f64>,
    n_basis: usize,
    degree: usize,
    pen_order: usize,
}

#[savvy]
struct SofrHandle {
    fit: SofrFit,
}

#[savvy]
impl SofrHandle {
    fn fit(
        y: RealSexp,
        functional_list: ListSexp,
        family: &str,
        method: &str,
        alpha: f64,
        n_sim_draws: i32,
        seed: i32,
        max_iter: i32,
        scalar_x: Option<RealSexp>,
        link: Option<&str>,
        link_power: Option<f64>,
    ) -> savvy::Result<Self> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let sx_ref = match scalar_x {
            Some(ref sx) => Some(real_matrix_as_mat_ref(sx, "scalar_x")?),
            None => None,
        };
        let mut owned = Vec::with_capacity(functional_list.len());
        for (idx, (_, elem)) in functional_list.iter().enumerate() {
            let item = match elem.into_typed() {
                TypedSexp::List(l) => l,
                _ => {
                    return Err(savvy::Error::new(format!(
                        "functional_x[[{}]] must be a list(curves = ..., grid = ...)",
                        idx + 1
                    )));
                }
            };
            let c_s = find_opt_list_field(&item, "curves").ok_or_else(|| {
                savvy::Error::new(format!("functional_x[[{}]] is missing `curves`", idx + 1))
            })?;
            let g_s = find_opt_list_field(&item, "grid").ok_or_else(|| {
                savvy::Error::new(format!("functional_x[[{}]] is missing `grid`", idx + 1))
            })?;
            let curves =
                extract_owned_mat_sexp(c_s, &format!("functional_x[[{}]]$curves", idx + 1))?;
            let grid = extract_finite_vec_sexp(g_s, &format!("functional_x[[{}]]$grid", idx + 1))?;
            let n_basis = match find_opt_list_field(&item, "n_basis") {
                Some(s) => {
                    validate_positive_usize(extract_scalar_i32_sexp(s, "n_basis")?, "n_basis")?
                }
                None => 15,
            };
            let degree = match find_opt_list_field(&item, "degree") {
                Some(s) => {
                    validate_positive_usize(extract_scalar_i32_sexp(s, "degree")?, "degree")?
                }
                None => 3,
            };
            let pen_order = match find_opt_list_field(&item, "pen_order") {
                Some(s) => {
                    validate_positive_usize(extract_scalar_i32_sexp(s, "pen_order")?, "pen_order")?
                }
                None => 2,
            };
            owned.push(OwnedFuncPred {
                curves,
                grid,
                n_basis,
                degree,
                pen_order,
            });
        }
        let preds: Vec<FunctionalPredictor<'_>> = owned
            .iter()
            .map(|fp| FunctionalPredictor {
                curves: fp.curves.as_ref(),
                grid: &fp.grid,
                n_basis: fp.n_basis,
                degree: fp.degree,
                pen_order: fp.pen_order,
            })
            .collect();
        let lp = opt_scalar_f64(link_power, "link_power")?;
        let cfg = SofrConfig {
            family: parse_glm_family(family)?,
            link: resolve_glm_link(link, lp)?,
            method: parse_gam_smoothing_method(method)?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            n_sim_draws: validate_positive_usize(n_sim_draws, "n_sim_draws")?,
            seed: validate_seed(seed)?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
        };
        let fit = ScalarOnFunctionReg::fit(y_s, sx_ref, &preds, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let mut effs = OwnedListSexp::new(fit.functional_effects.len(), false)?;
        for (idx, e) in fit.functional_effects.iter().enumerate() {
            let mut item = OwnedListSexp::new(14, true)?;
            item.set_name_and_value(0, "grid", OwnedRealSexp::try_from_slice(&e.grid)?)?;
            item.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(&e.weights)?)?;
            item.set_name_and_value(
                2,
                "curve_mean",
                OwnedRealSexp::try_from_slice(&e.curve_mean)?,
            )?;
            item.set_name_and_value(
                3,
                "basis_coefs",
                OwnedRealSexp::try_from_slice(&e.basis_coefs)?,
            )?;
            item.set_name_and_value(4, "beta", OwnedRealSexp::try_from_slice(&e.beta)?)?;
            item.set_name_and_value(
                5,
                "std_errors",
                OwnedRealSexp::try_from_slice(&e.std_errors)?,
            )?;
            item.set_name_and_value(
                6,
                "pointwise_lower",
                OwnedRealSexp::try_from_slice(&e.pointwise_lower)?,
            )?;
            item.set_name_and_value(
                7,
                "pointwise_upper",
                OwnedRealSexp::try_from_slice(&e.pointwise_upper)?,
            )?;
            item.set_name_and_value(
                8,
                "simultaneous_lower",
                OwnedRealSexp::try_from_slice(&e.simultaneous_lower)?,
            )?;
            item.set_name_and_value(
                9,
                "simultaneous_upper",
                OwnedRealSexp::try_from_slice(&e.simultaneous_upper)?,
            )?;
            item.set_name_and_value(
                10,
                "simultaneous_crit",
                OwnedRealSexp::try_from_scalar(e.simultaneous_crit)?,
            )?;
            item.set_name_and_value(11, "edf", OwnedRealSexp::try_from_scalar(e.edf)?)?;
            item.set_name_and_value(12, "lambda", OwnedRealSexp::try_from_scalar(e.lambda)?)?;
            item.set_name_and_value(13, "test", smooth_test_row_to_r(&e.test)?)?;
            effs.set_value(idx, item)?;
        }

        let mut out = OwnedListSexp::new(13, true)?;
        out.set_name_and_value(
            0,
            "intercept",
            OwnedRealSexp::try_from_scalar(fit.intercept)?,
        )?;
        out.set_name_and_value(
            1,
            "scalar_coefs",
            OwnedRealSexp::try_from_slice(&fit.scalar_coefs)?,
        )?;
        out.set_name_and_value(
            2,
            "scalar_std_errors",
            OwnedRealSexp::try_from_slice(&fit.scalar_std_errors)?,
        )?;
        out.set_name_and_value(3, "functional_effects", effs)?;
        out.set_name_and_value(4, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
        out.set_name_and_value(
            5,
            "linear_predictor",
            OwnedRealSexp::try_from_slice(&fit.linear_predictor)?,
        )?;
        out.set_name_and_value(
            6,
            "residuals",
            OwnedRealSexp::try_from_slice(&fit.residuals)?,
        )?;
        out.set_name_and_value(7, "scale", OwnedRealSexp::try_from_scalar(fit.scale)?)?;
        out.set_name_and_value(
            8,
            "edf_total",
            OwnedRealSexp::try_from_scalar(fit.edf_total)?,
        )?;
        out.set_name_and_value(
            9,
            "family",
            OwnedStringSexp::try_from_scalar(format!("{:?}", fit.family))?,
        )?;
        out.set_name_and_value(
            10,
            "link",
            OwnedStringSexp::try_from_scalar(format!("{:?}", fit.link))?,
        )?;
        out.set_name_and_value(
            11,
            "method",
            OwnedStringSexp::try_from_scalar(gam_smoothing_method_name(fit.method))?,
        )?;
        out.set_name_and_value(12, "converged", scalar_bool(fit.converged)?)?;
        Ok(out.into())
    }

    fn predict(
        &self,
        functional_mats: ListSexp,
        response_scale: bool,
        scalar_x: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let sx_ref = match scalar_x {
            Some(ref sx) => Some(real_matrix_as_mat_ref(sx, "scalar_x")?),
            None => None,
        };
        let mut owned = Vec::with_capacity(functional_mats.len());
        for (idx, (_, elem)) in functional_mats.iter().enumerate() {
            owned.push(extract_owned_mat_sexp(
                elem,
                &format!("functional_x[[{}]]", idx + 1),
            )?);
        }
        let refs: Vec<MatRef<'_, f64>> = owned.iter().map(Mat::as_ref).collect();
        let preds = if response_scale {
            self.fit.predict(sx_ref, &refs).map_err(so_err)?
        } else {
            self.fit.predict_linear(sx_ref, &refs).map_err(so_err)?
        };
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }
}

#[savvy]
struct FosrHandle {
    fit: FosrFit,
}

#[savvy]
impl FosrHandle {
    fn fit(
        y_curves: RealSexp,
        x: RealSexp,
        grid: RealSexp,
        n_basis: i32,
        degree: i32,
        pen_order: i32,
        fpca_variance_explained: f64,
        alpha: f64,
        n_sim_draws: i32,
        seed: i32,
    ) -> savvy::Result<Self> {
        let yc_ref = real_matrix_as_mat_ref(&y_curves, "y_curves")?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let g = validate_finite_real_slice("grid", grid.as_slice())?;
        let cfg = FosrConfig {
            n_basis: validate_positive_usize(n_basis, "n_basis")?,
            degree: validate_positive_usize(degree, "degree")?,
            pen_order: validate_positive_usize(pen_order, "pen_order")?,
            fpca_variance_explained: validate_scalar_f64(
                fpca_variance_explained,
                "fpca_variance_explained",
            )?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            n_sim_draws: validate_positive_usize(n_sim_draws, "n_sim_draws")?,
            seed: validate_seed(seed)?,
        };
        let fit = FunctionOnScalarReg::fit(yc_ref, x_ref, g, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let fit = &self.fit;
        let mut preds_list = OwnedListSexp::new(fit.predictors.len(), false)?;
        for (idx, p) in fit.predictors.iter().enumerate() {
            let mut item = OwnedListSexp::new(10, true)?;
            item.set_name_and_value(
                0,
                "predictor",
                OwnedIntegerSexp::try_from_scalar(usize_to_i32(p.predictor + 1))?,
            )?;
            item.set_name_and_value(
                1,
                "basis_coefs",
                OwnedRealSexp::try_from_slice(&p.basis_coefs)?,
            )?;
            item.set_name_and_value(2, "beta", OwnedRealSexp::try_from_slice(&p.beta)?)?;
            item.set_name_and_value(
                3,
                "std_errors",
                OwnedRealSexp::try_from_slice(&p.std_errors)?,
            )?;
            item.set_name_and_value(
                4,
                "pointwise_lower",
                OwnedRealSexp::try_from_slice(&p.pointwise_lower)?,
            )?;
            item.set_name_and_value(
                5,
                "pointwise_upper",
                OwnedRealSexp::try_from_slice(&p.pointwise_upper)?,
            )?;
            item.set_name_and_value(
                6,
                "simultaneous_lower",
                OwnedRealSexp::try_from_slice(&p.simultaneous_lower)?,
            )?;
            item.set_name_and_value(
                7,
                "simultaneous_upper",
                OwnedRealSexp::try_from_slice(&p.simultaneous_upper)?,
            )?;
            item.set_name_and_value(
                8,
                "simultaneous_crit",
                OwnedRealSexp::try_from_scalar(p.simultaneous_crit)?,
            )?;
            item.set_name_and_value(9, "lambda", OwnedRealSexp::try_from_scalar(p.lambda)?)?;
            preds_list.set_value(idx, item)?;
        }

        let mut out = OwnedListSexp::new(9, true)?;
        out.set_name_and_value(0, "grid", OwnedRealSexp::try_from_slice(&fit.grid)?)?;
        out.set_name_and_value(1, "predictors", preds_list)?;
        out.set_name_and_value(2, "theta", mat_to_r_matrix(fit.theta.as_ref(), None, None)?)?;
        out.set_name_and_value(
            3,
            "beta_matrix",
            mat_to_r_matrix(fit.beta_matrix.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            4,
            "fitted",
            mat_to_r_matrix(fit.fitted.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            5,
            "residuals",
            mat_to_r_matrix(fit.residuals.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            6,
            "dispersion",
            OwnedRealSexp::try_from_scalar(fit.dispersion)?,
        )?;
        out.set_name_and_value(
            7,
            "residual_nugget",
            OwnedRealSexp::try_from_scalar(fit.residual_nugget)?,
        )?;
        out.set_name_and_value(
            8,
            "edf_total",
            OwnedRealSexp::try_from_scalar(fit.edf_total)?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xn_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let preds = self.fit.predict(xn_ref).map_err(so_err)?;
        mat_to_r_matrix(preds.as_ref(), None, None)
    }
}
