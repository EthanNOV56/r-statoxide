//! Statistical hypothesis tests, correlation, descriptive statistics, resampling,
//! KDE, online experimentation, and conformal prediction (`so-stats`).

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with statistical parameters"
)]

use std::collections::{BTreeMap, HashMap};
use std::sync::Mutex;

use savvy::{
    savvy, FunctionArgs, FunctionSexp, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_core::{ConfigBuilder, MissingPolicy, SoRng};
use so_linalg::Mat;
use so_stats::{
    aci_conformal, adaptive_prediction_sets, adjust_pvalues, adjust_pvalues_dd,
    anderson_darling_normal, anderson_darling_test, anderson_ksamp, anova_oneway,
    ansari_bradley_test, barnard_exact_2x2, bartlett_test, begg_mazumdar_test, binomial_test,
    bootstrap_ci, boschloo_exact_2x2, box_behnken, boxcox_llf, boxcox_transform, brunner_munzel,
    bws_test, c_chart, centered_discrepancy, central_composite, chatterjee_xi, chi2_contingency,
    chi2_gof, circular_mean, circular_resultant_length, cochran_q, cohens_kappa,
    conformal_predictive_system, corr_matrix, cov_matrix, covariance, cqr_intervals,
    cramer_von_mises_1samp, cramer_von_mises_2samp, cronbach_alpha, cupac_lin_ab_test,
    cuped_ab_test, cusum_chart, cv_plus_intervals, dagostino_pearson, delong_covariance_matrix,
    delong_roc_ci, delong_roc_test, delong_test_paired, delong_test_unpaired, describe,
    differential_entropy, distance_correlation, distance_correlation_u, dunnett_test, ecdf,
    egger_test, enbpi_intervals, energy_distance_1d, energy_distance_test, epps_singleton_2samp,
    evaluate_spc_rules, ewma_chart, expand_design_model, f_test_var, fisher_exact_2x2,
    fleiss_kappa, fligner_killeen_test, fractional_factorial, friedman_test, full_factorial,
    full_factorial_2level, gage_rr_anova, games_howell, group_sequential_bounds,
    hotelling_t2_chart, hsic, huber_location, i_mr_chart, icc, iqr, jackknife,
    jackknife_plus_after_bootstrap, jackknife_plus_intervals, jarque_bera,
    jonckheere_terpstra_test, kendall_tau, krippendorff_alpha, kruskal_wallis, ks_1samp, ks_2samp,
    kurtosis, levene_test, lilliefors_test, mad, mann_whitney_u, mcnemar_test, mean, mean_abs_dev,
    median, meta_analysis, meta_analysis_hksj, mewma_chart, mmd_test, mmd_u2, mondrian_aps,
    mondrian_conformal_regression, mood_median_test, mood_scale_test, msprt_normal, msprt_stream,
    np_chart, nri_idi, oaxaca_blinder, odds_ratio_2x2, ols_1d, optimal_design, optimal_roc_cutoff,
    p_chart, page_trend_test, partial_auc, partial_correlation, pearson_corr_nan, pearson_r,
    permutation_test, plackett_burman, power_anova_oneway, power_chi2_gof, power_correlation,
    power_one_sample_mean, power_paired_mean, power_two_proportions, power_two_sample_mean,
    prc_auc, prc_curve, process_capability, proportion_confint, proportions_ztest, qmc_integrate,
    qmc_scale, qn_scale, quantile, quantile_sorted, quantiles, r2_oos, rank_data, rank_gauss,
    raps_prediction_sets, ratio_metric_ab_test, rayleigh_test, rcps_threshold, relative_risk_2x2,
    rm_anova, roc_curve, romano_wolf_stepdown, runs_test, sample_size_anova_oneway,
    sample_size_chi2_gof, sample_size_correlation, sample_size_log_rank,
    sample_size_one_sample_mean, sample_size_paired_mean, sample_size_two_proportions,
    sample_size_two_sample_mean, shannon_entropy, shapiro_wilk, sign_test, sinkhorn_divergence,
    sinkhorn_ot, skewness, sn_scale, sobol_sensitivity_indices, somers_d, spc_constants,
    spearman_corr_from_ranks, spearman_corr_matrix, spearman_corr_nan, spearman_r,
    split_conformal_regression, statistical_power, std_dev, studentized_range_sf, t_test_1samp,
    t_test_ind, t_test_rel, tost_1samp, tost_correlation, tost_ind, tost_paired,
    tost_two_proportions, trim_and_fill, trimmed_mean, tukey_hsd, u_chart, variance,
    wasserstein_1d, watson_williams_test, weighted_conformal_regression, weighted_mean,
    weighted_variance, weighted_zscore, welch_anova, wilcoxon_signed_rank, winsorize,
    winsorize_bounds, wls_1d, xbar_r_chart, xbar_s_chart, yeojohnson_llf, yeojohnson_transform,
    z_test_1samp, z_test_2samp, zscore, AciMethod, AdDistribution, AlphaSpending, ApsResult,
    AucCiMethod, BandwidthRule, BarnardStatistic, BootstrapMethod, BoxCoxResult, CcdAlpha, CcdKind,
    ConformalIntervals, CpsResult, CupedResult, CutoffCriterion, DeLongTestResult, DesignModel,
    DiffEntropyMethod, DualShewhartResult, EggerModel, EnsembleAggregation, HaltonScramble,
    HaltonSequence, IccType, KappaResult, KappaWeights, Kde1d, KdeNd, KendallVariant, KernelKind,
    KrippendorffScale, LatinHypercube, LeveneCenter, LhsMode, LillieforsDist, MetaAnalysisResult,
    MetaMethod, MetaRegMethod, MetaRegression, MetaRegressionConfig, MetaRegressionResult,
    MiceConfig, MiceEngine, MiceMethod, MiceResult, MmdKernel, MmdNullMethod,
    MultipleTestingMethod, NmaConfig, NmaContrast, NmaModel, NmaSmallValues, NmaStudy,
    OaxacaComponent, OaxacaFold, OaxacaReference, OaxacaVcov, Ols1dResult, OnlineCov,
    OnlineMeanVar, OnlineOls, OnlineQr, OnlineStat, OptimalDesignConfig, OptimalityCriterion,
    P2Quantile, PartialAucFocus, PermutationKind, PmmMatchType, PostHocComparison, PrcAucMethod,
    PropCiMethod, QuantileMethod, RcpsBound, RocDirection, ShewhartChartResult, SinkhornConfig,
    SobolScramble, SobolSequence, SpcPhase, SpcRulePreset, TieMethod, TostResult,
    TrimFillEstimator, TrimFillSide, VisitSequence, WeightedStatsConfig, WilcoxonZeroMethod,
};

use crate::convert::{
    conf_int_to_r, conf_ints_to_r_matrix, extract_opt_weights, hypothesis_test_to_r,
    mat_to_r_matrix, opt_string_vec, parse_alternative, scalar_bool, so_err, usize_to_i32,
    weight_kind_label,
};
use crate::na_bridge::{
    extract_matrix_colnames, extract_matrix_for_policy, extract_real_vec_for_policy, is_r_na_int,
    parse_missing_policy, real_matrix_as_mat_ref, validate_bool_event_sexp,
    validate_finite_real_slice, validate_nonneg_usize, validate_nonneg_usize_sexp,
    validate_positive_usize, validate_scalar_f64, validate_seed,
};

// ---------------------------------------------------------------------------
// Validation & conversion helpers
// ---------------------------------------------------------------------------

const MAX_EXACT_F64_INT: f64 = 9_007_199_254_740_992.0;

fn validate_nonneg_u64_f64(v: f64, name: &str) -> savvy::Result<u64> {
    let f = validate_scalar_f64(v, name)?;
    if f < 0.0 || f.fract() != 0.0 || f > MAX_EXACT_F64_INT {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a non-negative integer count, got {f}"
        )));
    }
    Ok(f as u64)
}

fn validate_u64_slice_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<u64>> {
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
                if v < 0 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must be non-negative; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(v as u64);
            }
            Ok(out)
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice(name, real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v < 0.0 || v.fract() != 0.0 || v > MAX_EXACT_F64_INT {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain non-negative integer counts; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(v as u64);
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be an integer or numeric count vector, got `{ty_name}`"
            )))
        }
    }
}

fn extract_table_2x2_u64(table: &RealSexp, name: &str) -> savvy::Result<[[u64; 2]; 2]> {
    let mat = real_matrix_as_mat_ref(table, name)?;
    if mat.nrows() != 2 || mat.ncols() != 2 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a 2x2 matrix, got {}x{}",
            mat.nrows(),
            mat.ncols()
        )));
    }
    Ok([
        [
            validate_nonneg_u64_f64(mat[(0, 0)], name)?,
            validate_nonneg_u64_f64(mat[(0, 1)], name)?,
        ],
        [
            validate_nonneg_u64_f64(mat[(1, 0)], name)?,
            validate_nonneg_u64_f64(mat[(1, 1)], name)?,
        ],
    ])
}

fn extract_groups_list(groups: ListSexp, name: &str) -> savvy::Result<Vec<Vec<f64>>> {
    let mut out = Vec::with_capacity(groups.len());
    for (idx, (_, item)) in groups.iter().enumerate() {
        let label = format!("{name}[[{}]]", idx + 1);
        match item.into_typed() {
            TypedSexp::Real(r) => {
                let s = validate_finite_real_slice(&label, r.as_slice())?;
                out.push(s.to_vec());
            }
            TypedSexp::Integer(iv) => {
                let raw = iv.as_slice();
                let mut vec = Vec::with_capacity(raw.len());
                for (j, &v) in raw.iter().enumerate() {
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "missing NA_integer_ in `{label}` at 1-based index {}",
                            j + 1
                        )));
                    }
                    vec.push(f64::from(v));
                }
                out.push(vec);
            }
            other => {
                let ty_name = Sexp(other.into()).get_human_readable_type_name();
                return Err(savvy::Error::new(format!(
                    "`{label}` must be a numeric vector, got `{ty_name}`"
                )));
            }
        }
    }
    Ok(out)
}

fn opt_scalar_f64(v: Option<f64>, name: &str) -> savvy::Result<Option<f64>> {
    match v {
        Some(x) => Ok(Some(validate_scalar_f64(x, name)?)),
        None => Ok(None),
    }
}

fn opt_positive_usize(v: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match v {
        Some(x) => Ok(Some(validate_positive_usize(x, name)?)),
        None => Ok(None),
    }
}

// ---------------------------------------------------------------------------
// Complete enum parsers (100% variant coverage across all 17 so-stats enums)
// ---------------------------------------------------------------------------

fn parse_quantile_method(name: &str) -> savvy::Result<QuantileMethod> {
    match name.to_ascii_lowercase().as_str() {
        "r1" | "1" | "inverted_cdf" => Ok(QuantileMethod::R1),
        "r2" | "2" | "averaged_inverted_cdf" => Ok(QuantileMethod::R2),
        "r3" | "3" | "closest_observation" => Ok(QuantileMethod::R3),
        "r4" | "4" | "interpolated_inverted_cdf" => Ok(QuantileMethod::R4),
        "r5" | "5" | "hazen" => Ok(QuantileMethod::R5),
        "r6" | "6" | "weibull" => Ok(QuantileMethod::R6),
        "r7" | "7" | "linear" => Ok(QuantileMethod::R7),
        "r8" | "8" | "median_unbiased" => Ok(QuantileMethod::R8),
        "r9" | "9" | "normal_unbiased" => Ok(QuantileMethod::R9),
        other => Err(savvy::Error::new(format!(
            "invalid quantile method `{other}` (expected 'r1'..'r9' or '1'..'9')"
        ))),
    }
}

fn parse_tie_method(name: &str) -> savvy::Result<TieMethod> {
    match name.to_ascii_lowercase().as_str() {
        "average" | "mean" => Ok(TieMethod::Average),
        "min" | "competition" => Ok(TieMethod::Min),
        "max" => Ok(TieMethod::Max),
        "dense" => Ok(TieMethod::Dense),
        "ordinal" | "first" => Ok(TieMethod::Ordinal),
        other => Err(savvy::Error::new(format!(
            "invalid tie method `{other}` (expected 'average', 'min', 'max', 'dense', or 'ordinal')"
        ))),
    }
}

fn parse_kendall_variant(name: &str) -> savvy::Result<KendallVariant> {
    match name.to_ascii_lowercase().as_str() {
        "tau_a" | "tau-a" | "a" | "taua" => Ok(KendallVariant::TauA),
        "tau_b" | "tau-b" | "b" | "taub" => Ok(KendallVariant::TauB),
        "tau_c" | "tau-c" | "c" | "tauc" => Ok(KendallVariant::TauC),
        other => Err(savvy::Error::new(format!(
            "invalid Kendall variant `{other}` (expected 'tau_a', 'tau_b', or 'tau_c')"
        ))),
    }
}

fn parse_levene_center(name: &str, trim_prop: Option<f64>) -> savvy::Result<LeveneCenter> {
    match name.to_ascii_lowercase().as_str() {
        "mean" => {
            if trim_prop.is_some() {
                return Err(savvy::Error::new(
                    "`trim_prop` is only valid when center = 'trimmed'",
                ));
            }
            Ok(LeveneCenter::Mean)
        }
        "median" => {
            if trim_prop.is_some() {
                return Err(savvy::Error::new(
                    "`trim_prop` is only valid when center = 'trimmed'",
                ));
            }
            Ok(LeveneCenter::Median)
        }
        "trimmed" | "trim" => {
            let p = match trim_prop {
                Some(v) => validate_scalar_f64(v, "trim_prop")?,
                None => 0.1,
            };
            Ok(LeveneCenter::Trimmed(p))
        }
        other => Err(savvy::Error::new(format!(
            "invalid Levene center `{other}` (expected 'mean', 'median', or 'trimmed')"
        ))),
    }
}

fn parse_wilcoxon_zero_method(name: &str) -> savvy::Result<WilcoxonZeroMethod> {
    match name.to_ascii_lowercase().as_str() {
        "wilcox" | "wilcoxon" => Ok(WilcoxonZeroMethod::Wilcox),
        "pratt" => Ok(WilcoxonZeroMethod::Pratt),
        other => Err(savvy::Error::new(format!(
            "invalid Wilcoxon zero_method `{other}` (expected 'wilcox' or 'pratt')"
        ))),
    }
}

fn parse_ad_distribution(name: &str) -> savvy::Result<AdDistribution> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "norm" | "gaussian" => Ok(AdDistribution::Normal),
        "exponential" | "exp" | "expon" => Ok(AdDistribution::Exponential),
        "logistic" | "logis" => Ok(AdDistribution::Logistic),
        "gumbel_right" | "gumbel-right" | "gumbel_r" | "gumbel" | "extreme1" => {
            Ok(AdDistribution::GumbelRight)
        }
        "gumbel_left" | "gumbel-left" | "gumbel_l" => Ok(AdDistribution::GumbelLeft),
        other => Err(savvy::Error::new(format!(
            "invalid Anderson-Darling distribution `{other}` (expected 'normal', 'exponential', 'logistic', 'gumbel_right', or 'gumbel_left')"
        ))),
    }
}

fn parse_lilliefors_dist(name: &str) -> savvy::Result<LillieforsDist> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "norm" | "gaussian" => Ok(LillieforsDist::Normal),
        "exponential" | "exp" | "expon" => Ok(LillieforsDist::Exponential),
        other => Err(savvy::Error::new(format!(
            "invalid Lilliefors distribution `{other}` (expected 'normal' or 'exponential')"
        ))),
    }
}

fn parse_prop_ci_method(name: &str) -> savvy::Result<PropCiMethod> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "wald" => Ok(PropCiMethod::Normal),
        "wilson" => Ok(PropCiMethod::Wilson),
        "agresti_coull" | "agresti-coull" | "ac" => Ok(PropCiMethod::AgrestiCoull),
        "beta" | "clopper_pearson" | "clopper-pearson" | "exact" => Ok(PropCiMethod::Beta),
        "jeffreys" | "jeffrey" => Ok(PropCiMethod::Jeffreys),
        other => Err(savvy::Error::new(format!(
            "invalid proportion CI method `{other}` (expected 'normal', 'wilson', 'agresti_coull', 'beta', or 'jeffreys')"
        ))),
    }
}

fn parse_kappa_weights(name: &str) -> savvy::Result<KappaWeights> {
    match name.to_ascii_lowercase().as_str() {
        "unweighted" | "none" | "equal" => Ok(KappaWeights::Unweighted),
        "linear" => Ok(KappaWeights::Linear),
        "quadratic" | "squared" => Ok(KappaWeights::Quadratic),
        other => Err(savvy::Error::new(format!(
            "invalid Cohen's kappa weights `{other}` (expected 'unweighted', 'linear', or 'quadratic')"
        ))),
    }
}

fn parse_meta_method(name: &str) -> savvy::Result<MetaMethod> {
    match name.to_ascii_lowercase().as_str() {
        "fixed" | "fe" | "common" => Ok(MetaMethod::Fixed),
        "dl" | "dersimonian_laird" | "der_simonian_laird" | "dersimonian-laird" => {
            Ok(MetaMethod::DerSimonianLaird)
        }
        "pm" | "paule_mandel" | "paule-mandel" => Ok(MetaMethod::PauleMandel),
        "reml" => Ok(MetaMethod::Reml),
        other => Err(savvy::Error::new(format!(
            "invalid meta-analysis method `{other}` (expected 'fixed', 'dl', 'pm', or 'reml')"
        ))),
    }
}

fn meta_method_str(method: MetaMethod) -> &'static str {
    match method {
        MetaMethod::Fixed => "fixed",
        MetaMethod::DerSimonianLaird => "dl",
        MetaMethod::PauleMandel => "pm",
        MetaMethod::Reml => "reml",
    }
}

fn parse_multiple_testing_method(
    name: &str,
    lambda: Option<f64>,
) -> savvy::Result<MultipleTestingMethod> {
    match name.to_ascii_lowercase().as_str() {
        "bonferroni" | "bonf" => Ok(MultipleTestingMethod::Bonferroni),
        "sidak" => Ok(MultipleTestingMethod::Sidak),
        "holm" => Ok(MultipleTestingMethod::Holm),
        "holm_sidak" | "holm-sidak" | "hs" => Ok(MultipleTestingMethod::HolmSidak),
        "hochberg" => Ok(MultipleTestingMethod::Hochberg),
        "hommel" => Ok(MultipleTestingMethod::Hommel),
        "bh" | "fdr" | "fdr_bh" | "benjamini_hochberg" | "benjamini-hochberg" => {
            Ok(MultipleTestingMethod::BenjaminiHochberg)
        }
        "by" | "fdr_by" | "benjamini_yekutieli" | "benjamini-yekutieli" => {
            Ok(MultipleTestingMethod::BenjaminiYekutieli)
        }
        "storey" | "storey_qvalue" | "storey-qvalue" | "qvalue" => {
            let lam = match lambda {
                Some(v) => validate_scalar_f64(v, "lambda")?,
                None => 0.5,
            };
            Ok(MultipleTestingMethod::StoreyQValue { lambda: lam })
        }
        other => Err(savvy::Error::new(format!(
            "invalid multiple-testing method `{other}` (expected 'bonferroni', 'sidak', 'holm', 'holm_sidak', 'hochberg', 'hommel', 'bh', 'by', or 'storey')"
        ))),
    }
}

fn multiple_testing_method_str(method: MultipleTestingMethod) -> &'static str {
    match method {
        MultipleTestingMethod::Bonferroni => "bonferroni",
        MultipleTestingMethod::Sidak => "sidak",
        MultipleTestingMethod::Holm => "holm",
        MultipleTestingMethod::HolmSidak => "holm_sidak",
        MultipleTestingMethod::Hochberg => "hochberg",
        MultipleTestingMethod::Hommel => "hommel",
        MultipleTestingMethod::BenjaminiHochberg => "bh",
        MultipleTestingMethod::BenjaminiYekutieli => "by",
        MultipleTestingMethod::StoreyQValue { .. } => "storey",
    }
}

fn parse_diff_entropy_method(name: &str) -> savvy::Result<DiffEntropyMethod> {
    match name.to_ascii_lowercase().as_str() {
        "vasicek" => Ok(DiffEntropyMethod::Vasicek),
        "van_es" | "van-es" | "vanes" => Ok(DiffEntropyMethod::VanEs),
        "ebrahimi" => Ok(DiffEntropyMethod::Ebrahimi),
        "correa" => Ok(DiffEntropyMethod::Correa),
        other => Err(savvy::Error::new(format!(
            "invalid differential_entropy method `{other}` (expected 'vasicek', 'van_es', 'ebrahimi', or 'correa')"
        ))),
    }
}

fn parse_bootstrap_method(name: &str) -> savvy::Result<BootstrapMethod> {
    match name.to_ascii_lowercase().as_str() {
        "percentile" | "perc" => Ok(BootstrapMethod::Percentile),
        "basic" => Ok(BootstrapMethod::Basic),
        "bca" => Ok(BootstrapMethod::Bca),
        "studentized" | "stud" | "t" => Ok(BootstrapMethod::Studentized),
        other => Err(savvy::Error::new(format!(
            "invalid bootstrap method `{other}` (expected 'percentile', 'basic', 'bca', or 'studentized')"
        ))),
    }
}

fn bootstrap_method_str(method: BootstrapMethod) -> &'static str {
    match method {
        BootstrapMethod::Percentile => "percentile",
        BootstrapMethod::Basic => "basic",
        BootstrapMethod::Bca => "bca",
        BootstrapMethod::Studentized => "studentized",
    }
}

fn parse_permutation_kind(name: &str) -> savvy::Result<PermutationKind> {
    match name.to_ascii_lowercase().as_str() {
        "two_sample" | "two-sample" | "two.sample" | "ind" => Ok(PermutationKind::TwoSample),
        "paired" => Ok(PermutationKind::Paired),
        "correlation" | "corr" | "pearson" => Ok(PermutationKind::Correlation),
        other => Err(savvy::Error::new(format!(
            "invalid permutation test kind `{other}` (expected 'two_sample', 'paired', or 'correlation')"
        ))),
    }
}

fn parse_alpha_spending(name: &str) -> savvy::Result<AlphaSpending> {
    match name.to_ascii_lowercase().as_str() {
        "obrien_fleming" | "obrien-fleming" | "o_brien_fleming" | "of" | "obf" => {
            Ok(AlphaSpending::OBrienFleming)
        }
        "pocock" | "p" => Ok(AlphaSpending::Pocock),
        other => Err(savvy::Error::new(format!(
            "invalid alpha spending function `{other}` (expected 'obrien_fleming' or 'pocock')"
        ))),
    }
}

fn parse_kernel_kind(name: &str) -> savvy::Result<KernelKind> {
    match name.to_ascii_lowercase().as_str() {
        "gaussian" | "normal" => Ok(KernelKind::Gaussian),
        "epanechnikov" | "epa" => Ok(KernelKind::Epanechnikov),
        "triangular" | "tri" => Ok(KernelKind::Triangular),
        "biweight" | "quartic" => Ok(KernelKind::Biweight),
        "cosine" | "cos" => Ok(KernelKind::Cosine),
        "uniform" | "boxcar" | "rectangular" => Ok(KernelKind::Uniform),
        other => Err(savvy::Error::new(format!(
            "invalid KDE kernel `{other}` (expected 'gaussian', 'epanechnikov', 'triangular', 'biweight', 'cosine', or 'uniform')"
        ))),
    }
}

fn kernel_kind_str(kind: KernelKind) -> &'static str {
    match kind {
        KernelKind::Gaussian => "gaussian",
        KernelKind::Epanechnikov => "epanechnikov",
        KernelKind::Triangular => "triangular",
        KernelKind::Biweight => "biweight",
        KernelKind::Cosine => "cosine",
        KernelKind::Uniform => "uniform",
    }
}

fn parse_bandwidth_rule(rule: &str, fixed_bw: Option<f64>) -> savvy::Result<BandwidthRule> {
    match rule.to_ascii_lowercase().as_str() {
        "scott" => Ok(BandwidthRule::Scott),
        "silverman" => Ok(BandwidthRule::Silverman),
        "sheather_jones" | "sheather-jones" | "sj" => Ok(BandwidthRule::SheatherJones),
        "fixed" => {
            let h = fixed_bw.ok_or_else(|| {
                savvy::Error::new(
                    "bandwidth rule 'fixed' requires a strictly positive numeric `fixed_bw`",
                )
            })?;
            Ok(BandwidthRule::Fixed(validate_scalar_f64(h, "fixed_bw")?))
        }
        other => Err(savvy::Error::new(format!(
            "invalid KDE bandwidth rule `{other}` (expected 'scott', 'silverman', 'sheather_jones', or 'fixed')"
        ))),
    }
}

// ---------------------------------------------------------------------------
// Built-in pure-Rust statistics for Rayon-safe bootstrap_ci and jackknife
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
enum BuiltInStat {
    Mean,
    Median,
    StdDev,
    Variance,
    Iqr,
    Mad,
    TrimmedMean(f64),
    Skewness,
    Kurtosis,
}

impl BuiltInStat {
    fn eval(self, s: &[f64]) -> f64 {
        match self {
            Self::Mean => mean(s).unwrap_or(f64::NAN),
            Self::Median => median(s).unwrap_or(f64::NAN),
            Self::StdDev => std_dev(s, 1).unwrap_or(f64::NAN),
            Self::Variance => variance(s, 1).unwrap_or(f64::NAN),
            Self::Iqr => iqr(s, QuantileMethod::R7).unwrap_or(f64::NAN),
            Self::Mad => mad(s, true).unwrap_or(f64::NAN),
            Self::TrimmedMean(prop) => trimmed_mean(s, prop).unwrap_or(f64::NAN),
            Self::Skewness => skewness(s, false).unwrap_or(f64::NAN),
            Self::Kurtosis => kurtosis(s, true, false).unwrap_or(f64::NAN),
        }
    }
}

fn parse_builtin_stat(name: &str, trim: Option<f64>) -> savvy::Result<BuiltInStat> {
    match name.to_ascii_lowercase().as_str() {
        "mean" => Ok(BuiltInStat::Mean),
        "median" => Ok(BuiltInStat::Median),
        "sd" | "std" | "std_dev" => Ok(BuiltInStat::StdDev),
        "var" | "variance" => Ok(BuiltInStat::Variance),
        "iqr" => Ok(BuiltInStat::Iqr),
        "mad" => Ok(BuiltInStat::Mad),
        "trimmed_mean" | "trimmed-mean" | "trim" => {
            let p = match trim {
                Some(v) => validate_scalar_f64(v, "trim")?,
                None => 0.1,
            };
            Ok(BuiltInStat::TrimmedMean(p))
        }
        "skewness" | "skew" => Ok(BuiltInStat::Skewness),
        "kurtosis" | "kurt" => Ok(BuiltInStat::Kurtosis),
        other => Err(savvy::Error::new(format!(
            "invalid statistic `{other}` (expected 'mean', 'median', 'sd', 'variance', 'iqr', 'mad', 'trimmed_mean', 'skewness', or 'kurtosis')"
        ))),
    }
}

// ---------------------------------------------------------------------------
// Structured result converters
// ---------------------------------------------------------------------------

fn ols_1d_to_r(res: Ols1dResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "slope", OwnedRealSexp::try_from_scalar(res.slope)?)?;
    out.set_name_and_value(
        1,
        "intercept",
        OwnedRealSexp::try_from_scalar(res.intercept)?,
    )?;
    out.set_name_and_value(
        2,
        "r_squared",
        OwnedRealSexp::try_from_scalar(res.r_squared)?,
    )?;
    out.set_name_and_value(
        3,
        "residual_se",
        OwnedRealSexp::try_from_scalar(res.residual_se)?,
    )?;
    out.set_name_and_value(
        4,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

fn post_hoc_to_r(rows: Vec<PostHocComparison>) -> savvy::Result<Sexp> {
    let m = rows.len();
    let mut group_i = Vec::with_capacity(m);
    let mut group_j = Vec::with_capacity(m);
    let mut mean_diff = Vec::with_capacity(m);
    let mut std_error = Vec::with_capacity(m);
    let mut statistic = Vec::with_capacity(m);
    let mut df = Vec::with_capacity(m);
    let mut p_value = Vec::with_capacity(m);
    let mut conf_low = Vec::with_capacity(m);
    let mut conf_high = Vec::with_capacity(m);

    for r in rows {
        group_i.push(usize_to_i32(r.group_i + 1));
        group_j.push(usize_to_i32(r.group_j + 1));
        mean_diff.push(r.mean_diff);
        std_error.push(r.std_error);
        statistic.push(r.statistic);
        df.push(r.df);
        p_value.push(r.p_value);
        match r.conf_int {
            Some(ci) => {
                conf_low.push(ci.lower);
                conf_high.push(ci.upper);
            }
            None => {
                conf_low.push(f64::NAN);
                conf_high.push(f64::NAN);
            }
        }
    }

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "group_i", OwnedIntegerSexp::try_from_slice(&group_i)?)?;
    out.set_name_and_value(1, "group_j", OwnedIntegerSexp::try_from_slice(&group_j)?)?;
    out.set_name_and_value(2, "mean_diff", OwnedRealSexp::try_from_slice(&mean_diff)?)?;
    out.set_name_and_value(3, "std_error", OwnedRealSexp::try_from_slice(&std_error)?)?;
    out.set_name_and_value(4, "statistic", OwnedRealSexp::try_from_slice(&statistic)?)?;
    out.set_name_and_value(5, "df", OwnedRealSexp::try_from_slice(&df)?)?;
    out.set_name_and_value(6, "p_value", OwnedRealSexp::try_from_slice(&p_value)?)?;
    out.set_name_and_value(7, "conf_low", OwnedRealSexp::try_from_slice(&conf_low)?)?;
    out.set_name_and_value(8, "conf_high", OwnedRealSexp::try_from_slice(&conf_high)?)?;
    Ok(out.into())
}

fn kappa_result_to_r(res: KappaResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "kappa", OwnedRealSexp::try_from_scalar(res.kappa)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(
        2,
        "std_error_null",
        OwnedRealSexp::try_from_scalar(res.std_error_null)?,
    )?;
    out.set_name_and_value(3, "z_stat", OwnedRealSexp::try_from_scalar(res.z_stat)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        5,
        "observed_agreement",
        OwnedRealSexp::try_from_scalar(res.observed_agreement)?,
    )?;
    out.set_name_and_value(
        6,
        "expected_agreement",
        OwnedRealSexp::try_from_scalar(res.expected_agreement)?,
    )?;
    match res.kappa_max {
        Some(v) => out.set_name_and_value(7, "kappa_max", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(7, "kappa_max", NullSexp)?,
    }
    match res.conf_int {
        Some(ci) => out.set_name_and_value(8, "conf_int", conf_int_to_r(ci)?)?,
        None => out.set_name_and_value(8, "conf_int", NullSexp)?,
    }
    Ok(out.into())
}

fn boxcox_result_to_r(res: BoxCoxResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "transformed",
        OwnedRealSexp::try_from_slice(&res.transformed)?,
    )?;
    out.set_name_and_value(1, "lambda", OwnedRealSexp::try_from_scalar(res.lambda)?)?;
    out.set_name_and_value(
        2,
        "max_log_likelihood",
        OwnedRealSexp::try_from_scalar(res.max_log_likelihood)?,
    )?;
    match res.conf_int {
        Some(ci) => out.set_name_and_value(3, "conf_int", conf_int_to_r(ci)?)?,
        None => out.set_name_and_value(3, "conf_int", NullSexp)?,
    }
    Ok(out.into())
}

fn cuped_result_to_r(res: CupedResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    match res.theta {
        Some(v) => out.set_name_and_value(0, "theta", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(0, "theta", NullSexp)?,
    }
    out.set_name_and_value(1, "ate", OwnedRealSexp::try_from_scalar(res.ate)?)?;
    out.set_name_and_value(
        2,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(3, "raw_ate", OwnedRealSexp::try_from_scalar(res.raw_ate)?)?;
    out.set_name_and_value(
        4,
        "raw_std_error",
        OwnedRealSexp::try_from_scalar(res.raw_std_error)?,
    )?;
    out.set_name_and_value(
        5,
        "variance_reduction_pct",
        OwnedRealSexp::try_from_scalar(res.variance_reduction_pct)?,
    )?;
    out.set_name_and_value(6, "test", hypothesis_test_to_r(res.test)?)?;
    Ok(out.into())
}

fn conformal_intervals_to_r(res: ConformalIntervals) -> savvy::Result<Sexp> {
    let width = res.mean_width();
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "lower", OwnedRealSexp::try_from_slice(&res.lower)?)?;
    out.set_name_and_value(1, "upper", OwnedRealSexp::try_from_slice(&res.upper)?)?;
    match res.quantile {
        Some(q) => out.set_name_and_value(2, "quantile", OwnedRealSexp::try_from_scalar(q)?)?,
        None => out.set_name_and_value(2, "quantile", NullSexp)?,
    }
    out.set_name_and_value(3, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(4, "mean_width", OwnedRealSexp::try_from_scalar(width)?)?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Existing Phase-0 bindings (preserved verbatim for backwards compatibility)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_t_test_one_sample(x: RealSexp, mu: f64, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = t_test_1samp(xs, mu, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_t_test_two_sample(
    x: RealSexp,
    y: RealSexp,
    var_equal: bool,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = t_test_ind(xs, ys, var_equal, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_t_test_paired(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = t_test_rel(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_ks_test_two_sample(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = ks_2samp(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_pearson_corr(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = pearson_r(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_spearman_corr(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = spearman_r(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_shapiro_wilk(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ht = shapiro_wilk(xs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_describe(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let d = describe(xs).map_err(so_err)?;
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(
        0,
        "count",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(d.count))?,
    )?;
    out.set_name_and_value(1, "mean", OwnedRealSexp::try_from_scalar(d.mean)?)?;
    out.set_name_and_value(2, "std", OwnedRealSexp::try_from_scalar(d.std)?)?;
    out.set_name_and_value(3, "variance", OwnedRealSexp::try_from_scalar(d.variance)?)?;
    out.set_name_and_value(4, "min", OwnedRealSexp::try_from_scalar(d.min)?)?;
    out.set_name_and_value(5, "q25", OwnedRealSexp::try_from_scalar(d.q25)?)?;
    out.set_name_and_value(6, "median", OwnedRealSexp::try_from_scalar(d.median)?)?;
    out.set_name_and_value(7, "q75", OwnedRealSexp::try_from_scalar(d.q75)?)?;
    out.set_name_and_value(8, "max", OwnedRealSexp::try_from_scalar(d.max)?)?;
    out.set_name_and_value(9, "iqr", OwnedRealSexp::try_from_scalar(d.iqr)?)?;
    out.set_name_and_value(10, "mad", OwnedRealSexp::try_from_scalar(d.mad)?)?;
    match d.skewness {
        Some(v) => out.set_name_and_value(11, "skewness", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(11, "skewness", NullSexp)?,
    }
    match d.kurtosis {
        Some(v) => out.set_name_and_value(12, "kurtosis", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(12, "kurtosis", NullSexp)?,
    }
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 1: Descriptive Statistics & Robust Location / Scale (25 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_mean(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = mean(xs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_weighted_mean(x: RealSexp, weights: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ws = validate_finite_real_slice("weights", weights.as_slice())?;
    let val = weighted_mean(xs, ws).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_variance(x: RealSexp, ddof: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let val = variance(xs, dd).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_std_dev(x: RealSexp, ddof: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let val = std_dev(xs, dd).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_weighted_variance(
    x: RealSexp,
    weights: RealSexp,
    reliability_weights: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ws = validate_finite_real_slice("weights", weights.as_slice())?;
    let val = weighted_variance(xs, ws, reliability_weights).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_weighted_summary(
    x: RealSexp,
    ddof: i32,
    missing: &str,
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    policy
        .validate_for_estimation("so_weighted_stats")
        .map_err(so_err)?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let xs = extract_real_vec_for_policy(&x, "x", policy)?;
    let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
    let wk = weight_kind_label(typed_weights.kind());
    let cfg = WeightedStatsConfig::new()
        .with_weights(typed_weights)
        .with_missing(policy)
        .with_ddof(dd);
    let mu = cfg.mean(&xs).map_err(so_err)?;
    let var = cfg.variance(&xs).map_err(so_err)?;
    let sd = cfg.std_dev(&xs).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_scalar(mu)?)?;
    out.set_name_and_value(1, "variance", OwnedRealSexp::try_from_scalar(var)?)?;
    out.set_name_and_value(2, "std_dev", OwnedRealSexp::try_from_scalar(sd)?)?;
    out.set_name_and_value(3, "weight_kind", OwnedStringSexp::try_from_scalar(wk)?)?;
    out.set_name_and_value(
        4,
        "ddof",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(dd))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_weighted_cov_corr(
    x: RealSexp,
    ddof: i32,
    missing: &str,
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    policy
        .validate_for_estimation("so_weighted_stats")
        .map_err(so_err)?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let x_mat = extract_matrix_for_policy(&x, "x", policy)?;
    let x_ref = x_mat.as_mat_ref();
    let col_names = extract_matrix_colnames(&x, x_ref.ncols());
    let typed_weights = extract_opt_weights(weights, weight_type, policy)?;
    let wk = weight_kind_label(typed_weights.kind());
    let cfg = WeightedStatsConfig::new()
        .with_weights(typed_weights)
        .with_missing(policy)
        .with_ddof(dd);
    let cov = cfg.cov_matrix(x_ref).map_err(so_err)?;
    let corr = cfg.corr_matrix(x_ref).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "cov",
        mat_to_r_matrix(cov.as_ref(), col_names.as_deref(), col_names.as_deref())?,
    )?;
    out.set_name_and_value(
        1,
        "corr",
        mat_to_r_matrix(corr.as_ref(), col_names.as_deref(), col_names.as_deref())?,
    )?;
    out.set_name_and_value(2, "weight_kind", OwnedStringSexp::try_from_scalar(wk)?)?;
    out.set_name_and_value(
        3,
        "ddof",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(dd))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_skewness(x: RealSexp, bias: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = skewness(xs, bias).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_kurtosis(x: RealSexp, fisher: bool, bias: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = kurtosis(xs, fisher, bias).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_quantile(x: RealSexp, q: f64, method: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let qv = validate_scalar_f64(q, "q")?;
    let qm = parse_quantile_method(method)?;
    let val = quantile(xs, qv, qm).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_quantile_sorted(sorted: RealSexp, q: f64, method: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("sorted", sorted.as_slice())?;
    let qv = validate_scalar_f64(q, "q")?;
    let qm = parse_quantile_method(method)?;
    let val = quantile_sorted(xs, qv, qm).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_quantiles(x: RealSexp, qs: RealSexp, method: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let qsv = validate_finite_real_slice("probs", qs.as_slice())?;
    let qm = parse_quantile_method(method)?;
    let vals = quantiles(xs, qsv, qm).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_stats_median(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = median(xs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_iqr(x: RealSexp, method: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let qm = parse_quantile_method(method)?;
    let val = iqr(xs, qm).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_mad(x: RealSexp, scale_to_normal: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = mad(xs, scale_to_normal).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_mean_abs_dev(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = mean_abs_dev(xs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_trimmed_mean(x: RealSexp, proportion_to_cut: f64) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let prop = validate_scalar_f64(proportion_to_cut, "trim")?;
    let val = trimmed_mean(xs, prop).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_winsorize(x: RealSexp, lower_prop: f64, upper_prop: f64) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lo = validate_scalar_f64(lower_prop, "lower_prop")?;
    let hi = validate_scalar_f64(upper_prop, "upper_prop")?;
    let vals = winsorize(xs, lo, hi).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_stats_winsorize_bounds(
    x: RealSexp,
    lower_q: f64,
    upper_q: f64,
    method: &str,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lo_q = validate_scalar_f64(lower_q, "lower_q")?;
    let hi_q = validate_scalar_f64(upper_q, "upper_q")?;
    let qm = parse_quantile_method(method)?;
    let (lo, hi) = winsorize_bounds(xs, lo_q, hi_q, qm).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "lower", OwnedRealSexp::try_from_scalar(lo)?)?;
    out.set_name_and_value(1, "upper", OwnedRealSexp::try_from_scalar(hi)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_zscore(x: RealSexp, ddof: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let vals = zscore(xs, dd).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_stats_weighted_zscore(
    x: RealSexp,
    weights: RealSexp,
    reliability_weights: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ws = validate_finite_real_slice("weights", weights.as_slice())?;
    let vals = weighted_zscore(xs, ws, reliability_weights).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_stats_huber_location(x: RealSexp, c: f64, tol: f64, max_iter: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let cv = validate_scalar_f64(c, "c")?;
    let tv = validate_scalar_f64(tol, "tol")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let val = huber_location(xs, cv, tv, mi).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_sn_scale(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = sn_scale(xs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_qn_scale(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let val = qn_scale(xs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_rank_data(x: RealSexp, method: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let tm = parse_tie_method(method)?;
    let vals = rank_data(xs, tm).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_stats_rank_gauss(x: RealSexp, method: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let tm = parse_tie_method(method)?;
    let vals = rank_gauss(xs, tm).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_stats_ecdf(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let (values, cdf) = ecdf(xs).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "values", OwnedRealSexp::try_from_slice(&values)?)?;
    out.set_name_and_value(1, "cdf", OwnedRealSexp::try_from_slice(&cdf)?)?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 2: Correlation, Covariance & Simple 1D Regression (10 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_covariance(x: RealSexp, y: RealSexp, ddof: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let val = covariance(xs, ys, dd).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_cov_matrix(data: RealSexp, ddof: i32) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&data, "data")?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let cn = extract_matrix_colnames(&data, mat.ncols());
    let cov = cov_matrix(mat, dd).map_err(so_err)?;
    mat_to_r_matrix(cov.as_ref(), cn.as_deref(), cn.as_deref())
}

#[savvy]
fn rs_stats_corr_matrix(data: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&data, "data")?;
    let cn = extract_matrix_colnames(&data, mat.ncols());
    let corr = corr_matrix(mat).map_err(so_err)?;
    mat_to_r_matrix(corr.as_ref(), cn.as_deref(), cn.as_deref())
}

#[savvy]
fn rs_stats_spearman_corr_matrix(data: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&data, "data")?;
    let cn = extract_matrix_colnames(&data, mat.ncols());
    let corr = spearman_corr_matrix(mat).map_err(so_err)?;
    mat_to_r_matrix(corr.as_ref(), cn.as_deref(), cn.as_deref())
}

#[savvy]
fn rs_stats_spearman_corr_from_ranks(rx: RealSexp, ry: RealSexp) -> savvy::Result<Sexp> {
    let rxs = validate_finite_real_slice("rx", rx.as_slice())?;
    let rys = validate_finite_real_slice("ry", ry.as_slice())?;
    let val = spearman_corr_from_ranks(rxs, rys).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_pearson_corr_nan(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let val = pearson_corr_nan(x.as_slice(), y.as_slice()).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_spearman_corr_nan(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let val = spearman_corr_nan(x.as_slice(), y.as_slice()).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_kendall_tau(
    x: RealSexp,
    y: RealSexp,
    variant: &str,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let kv = parse_kendall_variant(variant)?;
    let alt = parse_alternative(alternative)?;
    let ht = kendall_tau(xs, ys, kv, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_distance_correlation(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let val = distance_correlation(xs, ys).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_distance_correlation_u(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let val = distance_correlation_u(xs, ys).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_hsic(
    x: RealSexp,
    y: RealSexp,
    sigma_x: Option<f64>,
    sigma_y: Option<f64>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let sx = opt_scalar_f64(sigma_x, "sigma_x")?;
    let sy = opt_scalar_f64(sigma_y, "sigma_y")?;
    let val = hsic(xs, ys, sx, sy).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_partial_correlation(
    x: RealSexp,
    y: RealSexp,
    controls: RealSexp,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let ctrl = real_matrix_as_mat_ref(&controls, "controls")?;
    let alt = parse_alternative(alternative)?;
    let ht = partial_correlation(xs, ys, ctrl, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_ols_1d(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let res = ols_1d(xs, ys).map_err(so_err)?;
    ols_1d_to_r(res)
}

#[savvy]
fn rs_stats_wls_1d(x: RealSexp, y: RealSexp, weights: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let ws = validate_finite_real_slice("weights", weights.as_slice())?;
    let res = wls_1d(xs, ys, ws).map_err(so_err)?;
    ols_1d_to_r(res)
}

// ---------------------------------------------------------------------------
// Group 3: Parametric Tests, Variance Homogeneity, Normality, GOF & ANOVA (17)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_z_test_1samp(
    x: RealSexp,
    mu: f64,
    sigma: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let m = validate_scalar_f64(mu, "mu")?;
    let s = validate_scalar_f64(sigma, "sigma")?;
    let alt = parse_alternative(alternative)?;
    let ht = z_test_1samp(xs, m, s, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_z_test_2samp(
    x: RealSexp,
    y: RealSexp,
    sigma_x: f64,
    sigma_y: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let sx = validate_scalar_f64(sigma_x, "sigma_x")?;
    let sy = validate_scalar_f64(sigma_y, "sigma_y")?;
    let alt = parse_alternative(alternative)?;
    let ht = z_test_2samp(xs, ys, sx, sy, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_f_test_var(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = f_test_var(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_levene_test(
    groups: ListSexp,
    center: &str,
    trim_prop: Option<f64>,
) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ctr = parse_levene_center(center, trim_prop)?;
    let ht = levene_test(&refs, ctr).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_bartlett_test(groups: ListSexp) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ht = bartlett_test(&refs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_fligner_killeen_test(groups: ListSexp) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ht = fligner_killeen_test(&refs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_jarque_bera(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ht = jarque_bera(xs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_dagostino_pearson(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ht = dagostino_pearson(xs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_anderson_darling_normal(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ht = anderson_darling_normal(xs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_ks_1samp(x: RealSexp, cdf_values: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let us = validate_finite_real_slice("cdf_values", cdf_values.as_slice())?;
    if xs.len() != us.len() {
        return Err(savvy::Error::new(format!(
            "`cdf_values` length ({}) must match `x` length ({})",
            us.len(),
            xs.len()
        )));
    }
    let alt = parse_alternative(alternative)?;
    let ht = ks_1samp(us, |v| v, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_cramer_von_mises_1samp(x: RealSexp, cdf_values: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let us = validate_finite_real_slice("cdf_values", cdf_values.as_slice())?;
    if xs.len() != us.len() {
        return Err(savvy::Error::new(format!(
            "`cdf_values` length ({}) must match `x` length ({})",
            us.len(),
            xs.len()
        )));
    }
    let ht = cramer_von_mises_1samp(us, |v| v).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_cramer_von_mises_2samp(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let ht = cramer_von_mises_2samp(xs, ys).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_anova_oneway(groups: ListSexp) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ht = anova_oneway(&refs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_welch_anova(groups: ListSexp) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ht = welch_anova(&refs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_studentized_range_sf(q: f64, k: i32, df: f64) -> savvy::Result<Sexp> {
    let qv = validate_scalar_f64(q, "q")?;
    let kv = validate_positive_usize(k, "k")?;
    let dfv = validate_scalar_f64(df, "df")?;
    let val = studentized_range_sf(qv, kv, dfv).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_tukey_hsd(groups: ListSexp, alpha: f64) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let a = validate_scalar_f64(alpha, "alpha")?;
    let rows = tukey_hsd(&refs, a).map_err(so_err)?;
    post_hoc_to_r(rows)
}

#[savvy]
fn rs_stats_games_howell(groups: ListSexp, alpha: f64) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let a = validate_scalar_f64(alpha, "alpha")?;
    let rows = games_howell(&refs, a).map_err(so_err)?;
    post_hoc_to_r(rows)
}

// ---------------------------------------------------------------------------
// Group 4: Nonparametric & Contingency Tests (14 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_mann_whitney_u(
    x: RealSexp,
    y: RealSexp,
    alternative: &str,
    continuity: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = mann_whitney_u(xs, ys, alt, continuity).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_wilcoxon_signed_rank(
    x: RealSexp,
    alternative: &str,
    zero_method: &str,
    continuity: bool,
    y: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let y_slice = match &y {
        Some(ys) => Some(validate_finite_real_slice("y", ys.as_slice())?),
        None => None,
    };
    let alt = parse_alternative(alternative)?;
    let zm = parse_wilcoxon_zero_method(zero_method)?;
    let ht = wilcoxon_signed_rank(xs, y_slice, alt, zm, continuity).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_kruskal_wallis(groups: ListSexp) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ht = kruskal_wallis(&refs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_friedman_test(blocks: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&blocks, "blocks")?;
    let ht = friedman_test(mat).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_brunner_munzel(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = brunner_munzel(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_mood_median_test(groups: ListSexp) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ht = mood_median_test(&refs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_sign_test(x: RealSexp, median0: f64, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let m0 = validate_scalar_f64(median0, "median0")?;
    let alt = parse_alternative(alternative)?;
    let ht = sign_test(xs, m0, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_runs_test(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ht = runs_test(xs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_chi2_gof(
    observed: RealSexp,
    ddof: i32,
    expected: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let obs = validate_finite_real_slice("observed", observed.as_slice())?;
    let dd = validate_nonneg_usize(ddof, "ddof")?;
    let exp_slice = match &expected {
        Some(es) => Some(validate_finite_real_slice("expected", es.as_slice())?),
        None => None,
    };
    let ht = chi2_gof(obs, exp_slice, dd).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_chi2_contingency(table: RealSexp, correction: bool) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&table, "table")?;
    let res = chi2_contingency(mat, correction).map_err(so_err)?;

    let r = res.nrows;
    let c = res.ncols;
    let mut exp_mat = OwnedRealSexp::new(r * c)?;
    {
        let buf = exp_mat.as_mut_slice();
        for j in 0..c {
            for i in 0..r {
                buf[j * r + i] = res.expected[i * c + j];
            }
        }
    }
    exp_mat.set_dim(&[r, c])?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "pearson", hypothesis_test_to_r(res.pearson)?)?;
    out.set_name_and_value(1, "g_test", hypothesis_test_to_r(res.g_test)?)?;
    out.set_name_and_value(2, "expected", exp_mat)?;
    out.set_name_and_value(
        3,
        "nrows",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(r))?,
    )?;
    out.set_name_and_value(
        4,
        "ncols",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(c))?,
    )?;
    out.set_name_and_value(
        5,
        "cramers_v",
        OwnedRealSexp::try_from_scalar(res.cramers_v)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_fisher_exact_2x2(table: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let tab = extract_table_2x2_u64(&table, "table")?;
    let alt = parse_alternative(alternative)?;
    let ht = fisher_exact_2x2(tab, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_mcnemar_test(table: RealSexp, exact: bool, continuity: bool) -> savvy::Result<Sexp> {
    let tab = extract_table_2x2_u64(&table, "table")?;
    let ht = mcnemar_test(tab, exact, continuity).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_cochran_q(binary_matrix: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&binary_matrix, "binary_matrix")?;
    let ht = cochran_q(mat).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_binomial_test(k: f64, n: f64, p0: f64, alternative: &str) -> savvy::Result<Sexp> {
    let kv = validate_nonneg_u64_f64(k, "k")?;
    let nv = validate_nonneg_u64_f64(n, "n")?;
    let p = validate_scalar_f64(p0, "p0")?;
    let alt = parse_alternative(alternative)?;
    let ht = binomial_test(kv, nv, p, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

// ---------------------------------------------------------------------------
// Group 5: Extended Tests (15 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_ansari_bradley_test(
    x: RealSexp,
    y: RealSexp,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = ansari_bradley_test(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_mood_scale_test(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = mood_scale_test(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_epps_singleton_2samp(
    x: RealSexp,
    y: RealSexp,
    t: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let t_slice = match &t {
        Some(ts) => Some(validate_finite_real_slice("t", ts.as_slice())?),
        None => None,
    };
    let ht = epps_singleton_2samp(xs, ys, t_slice).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_bws_test(
    x: RealSexp,
    y: RealSexp,
    alternative: &str,
    seed: i32,
    n_resamples: Option<i32>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let sd = validate_seed(seed)?;
    let nr = opt_positive_usize(n_resamples, "n_resamples")?;
    let ht = bws_test(xs, ys, alt, nr, sd).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_anderson_ksamp(groups: ListSexp, midrank: bool) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let res = anderson_ksamp(&refs, midrank).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(
        1,
        "raw_statistic",
        OwnedRealSexp::try_from_scalar(res.raw_statistic)?,
    )?;
    out.set_name_and_value(
        2,
        "critical_values",
        OwnedRealSexp::try_from_slice(res.critical_values)?,
    )?;
    out.set_name_and_value(
        3,
        "significance_levels",
        OwnedRealSexp::try_from_slice(res.significance_levels)?,
    )?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_anderson_darling_test(x: RealSexp, dist: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let d = parse_ad_distribution(dist)?;
    let ht = anderson_darling_test(xs, d).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_lilliefors_test(x: RealSexp, dist: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let d = parse_lilliefors_dist(dist)?;
    let ht = lilliefors_test(xs, d).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_dunnett_test(
    treatments: ListSexp,
    control: RealSexp,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let owned = extract_groups_list(treatments, "treatments")?;
    let refs: Vec<&[f64]> = owned.iter().map(Vec::as_slice).collect();
    let ctrl = validate_finite_real_slice("control", control.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let res = dunnett_test(&refs, ctrl, alt).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "statistics",
        OwnedRealSexp::try_from_slice(&res.statistics)?,
    )?;
    out.set_name_and_value(1, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(2, "df", OwnedRealSexp::try_from_scalar(res.df)?)?;
    out.set_name_and_value(
        3,
        "mean_diffs",
        OwnedRealSexp::try_from_slice(&res.mean_diffs)?,
    )?;
    out.set_name_and_value(
        4,
        "pooled_std",
        OwnedRealSexp::try_from_scalar(res.pooled_std)?,
    )?;
    out.set_name_and_value(
        5,
        "alternative",
        OwnedStringSexp::try_from_scalar(res.alternative.to_string())?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_somers_d(x: RealSexp, y: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let alt = parse_alternative(alternative)?;
    let ht = somers_d(xs, ys, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_chatterjee_xi(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let ht = chatterjee_xi(xs, ys).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_odds_ratio_2x2(table: RealSexp, alpha: f64) -> savvy::Result<Sexp> {
    let tab = extract_table_2x2_u64(&table, "table")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = odds_ratio_2x2(tab, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "odds_ratio",
        OwnedRealSexp::try_from_scalar(res.odds_ratio)?,
    )?;
    out.set_name_and_value(
        1,
        "log_odds_ratio",
        OwnedRealSexp::try_from_scalar(res.log_odds_ratio)?,
    )?;
    out.set_name_and_value(2, "log_se", OwnedRealSexp::try_from_scalar(res.log_se)?)?;
    out.set_name_and_value(3, "z_stat", OwnedRealSexp::try_from_scalar(res.z_stat)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(5, "conf_int", conf_int_to_r(res.conf_int)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_relative_risk_2x2(
    exposed_cases: f64,
    exposed_total: f64,
    control_cases: f64,
    control_total: f64,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let ec = validate_nonneg_u64_f64(exposed_cases, "exposed_cases")?;
    let et = validate_nonneg_u64_f64(exposed_total, "exposed_total")?;
    let cc = validate_nonneg_u64_f64(control_cases, "control_cases")?;
    let ct = validate_nonneg_u64_f64(control_total, "control_total")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = relative_risk_2x2(ec, et, cc, ct, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "relative_risk",
        OwnedRealSexp::try_from_scalar(res.relative_risk)?,
    )?;
    out.set_name_and_value(
        1,
        "exposed_risk",
        OwnedRealSexp::try_from_scalar(res.exposed_risk)?,
    )?;
    out.set_name_and_value(
        2,
        "control_risk",
        OwnedRealSexp::try_from_scalar(res.control_risk)?,
    )?;
    out.set_name_and_value(3, "log_se", OwnedRealSexp::try_from_scalar(res.log_se)?)?;
    out.set_name_and_value(4, "z_stat", OwnedRealSexp::try_from_scalar(res.z_stat)?)?;
    out.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(6, "conf_int", conf_int_to_r(res.conf_int)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_proportion_confint(
    count: f64,
    nobs: f64,
    alpha: f64,
    method: &str,
) -> savvy::Result<Sexp> {
    let c = validate_nonneg_u64_f64(count, "count")?;
    let n = validate_nonneg_u64_f64(nobs, "nobs")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let m = parse_prop_ci_method(method)?;
    let ci = proportion_confint(c, n, a, m).map_err(so_err)?;

    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(0, "lower", OwnedRealSexp::try_from_scalar(ci.lower)?)?;
    out.set_name_and_value(1, "upper", OwnedRealSexp::try_from_scalar(ci.upper)?)?;
    out.set_name_and_value(2, "level", OwnedRealSexp::try_from_scalar(ci.level)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_proportions_ztest(
    count: Sexp,
    nobs: Sexp,
    alternative: &str,
    value: Option<f64>,
) -> savvy::Result<Sexp> {
    let cs = validate_u64_slice_sexp(count, "count")?;
    let ns = validate_u64_slice_sexp(nobs, "nobs")?;
    let alt = parse_alternative(alternative)?;
    let val = opt_scalar_f64(value, "value")?;
    let ht = proportions_ztest(&cs, &ns, val, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_tost_ind(
    x: RealSexp,
    y: RealSexp,
    low: f64,
    high: f64,
    equal_var: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let lo = validate_scalar_f64(low, "low")?;
    let hi = validate_scalar_f64(high, "high")?;
    let res = tost_ind(xs, ys, lo, hi, equal_var).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(1, "lower_test", hypothesis_test_to_r(res.lower_test)?)?;
    out.set_name_and_value(2, "upper_test", hypothesis_test_to_r(res.upper_test)?)?;
    out.set_name_and_value(
        3,
        "mean_diff",
        OwnedRealSexp::try_from_scalar(res.mean_diff)?,
    )?;
    out.set_name_and_value(4, "low", OwnedRealSexp::try_from_scalar(res.low)?)?;
    out.set_name_and_value(5, "high", OwnedRealSexp::try_from_scalar(res.high)?)?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 6: Inter-Rater Agreement & Meta-Analysis (3 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_cohens_kappa(table: RealSexp, weights: &str) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&table, "table")?;
    let kw = parse_kappa_weights(weights)?;
    let res = cohens_kappa(mat, kw).map_err(so_err)?;
    kappa_result_to_r(res)
}

#[savvy]
fn rs_stats_fleiss_kappa(ratings: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&ratings, "ratings")?;
    let res = fleiss_kappa(mat).map_err(so_err)?;
    kappa_result_to_r(res)
}

#[savvy]
fn rs_stats_meta_analysis(
    effects: RealSexp,
    variances: RealSexp,
    method: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let eff = validate_finite_real_slice("effects", effects.as_slice())?;
    let var = validate_finite_real_slice("variances", variances.as_slice())?;
    let m = parse_meta_method(method)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = meta_analysis(eff, var, m, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(0, "effect", OwnedRealSexp::try_from_scalar(res.effect)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(2, "z_stat", OwnedRealSexp::try_from_scalar(res.z_stat)?)?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(4, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(5, "tau2", OwnedRealSexp::try_from_scalar(res.tau2)?)?;
    out.set_name_and_value(6, "q_stat", OwnedRealSexp::try_from_scalar(res.q_stat)?)?;
    out.set_name_and_value(7, "q_df", OwnedRealSexp::try_from_scalar(res.q_df)?)?;
    out.set_name_and_value(
        8,
        "q_p_value",
        OwnedRealSexp::try_from_scalar(res.q_p_value)?,
    )?;
    out.set_name_and_value(9, "i2", OwnedRealSexp::try_from_scalar(res.i2)?)?;
    out.set_name_and_value(10, "h2", OwnedRealSexp::try_from_scalar(res.h2)?)?;
    out.set_name_and_value(11, "weights", OwnedRealSexp::try_from_slice(&res.weights)?)?;
    out.set_name_and_value(
        12,
        "method",
        OwnedStringSexp::try_from_scalar(meta_method_str(res.method))?,
    )?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 7: Multiple Testing (2 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_adjust_pvalues(
    pvalues: RealSexp,
    alpha: f64,
    method: &str,
    lambda: Option<f64>,
) -> savvy::Result<Sexp> {
    let ps = validate_finite_real_slice("pvalues", pvalues.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let m = parse_multiple_testing_method(method, lambda)?;
    let res = adjust_pvalues(ps, a, m).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar(multiple_testing_method_str(res.method))?,
    )?;
    out.set_name_and_value(1, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        2,
        "adjusted_pvalues",
        OwnedRealSexp::try_from_slice(&res.adjusted_pvalues)?,
    )?;
    out.set_name_and_value(
        3,
        "rejected",
        OwnedLogicalSexp::try_from_slice(&res.rejected)?,
    )?;
    match res.pi0_hat {
        Some(v) => out.set_name_and_value(4, "pi0_hat", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(4, "pi0_hat", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_stats_adjust_pvalues_dd(
    pvalues: RealSexp,
    alpha: f64,
    method: &str,
    lambda: Option<f64>,
) -> savvy::Result<Sexp> {
    let ps = validate_finite_real_slice("pvalues", pvalues.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let m = parse_multiple_testing_method(method, lambda)?;
    let res = adjust_pvalues_dd(ps, a, m).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar(multiple_testing_method_str(res.method))?,
    )?;
    out.set_name_and_value(1, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        2,
        "adjusted_pvalues",
        OwnedRealSexp::try_from_slice(&res.adjusted_pvalues)?,
    )?;
    out.set_name_and_value(
        3,
        "rejected",
        OwnedLogicalSexp::try_from_slice(&res.rejected)?,
    )?;
    match res.pi0_hat {
        Some(v) => out.set_name_and_value(4, "pi0_hat", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(4, "pi0_hat", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_stats_romano_wolf_stepdown(t_obs: RealSexp, t_boot: RealSexp) -> savvy::Result<Sexp> {
    let obs = validate_finite_real_slice("t_obs", t_obs.as_slice())?;
    let boot = real_matrix_as_mat_ref(&t_boot, "t_boot")?;
    let adj = romano_wolf_stepdown(obs, boot).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&adj)?.into())
}

// ---------------------------------------------------------------------------
// Group 8: Entropy & Power Transforms (6 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_shannon_entropy(
    pk: RealSexp,
    qk: Option<RealSexp>,
    base: Option<f64>,
) -> savvy::Result<Sexp> {
    let ps = validate_finite_real_slice("pk", pk.as_slice())?;
    let qs = match &qk {
        Some(q) => Some(validate_finite_real_slice("qk", q.as_slice())?),
        None => None,
    };
    let b = opt_scalar_f64(base, "base")?;
    let val = shannon_entropy(ps, qs, b).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_differential_entropy(
    x: RealSexp,
    method: &str,
    window_length: Option<i32>,
    base: Option<f64>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let m = parse_diff_entropy_method(method)?;
    let wl = opt_positive_usize(window_length, "window_length")?;
    let b = opt_scalar_f64(base, "base")?;
    let val = differential_entropy(xs, m, wl, b).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_boxcox_llf(x: RealSexp, lambda: f64) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lam = validate_scalar_f64(lambda, "lambda")?;
    let val = boxcox_llf(xs, lam).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_boxcox_transform(
    x: RealSexp,
    lambda: Option<f64>,
    alpha: Option<f64>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lam = opt_scalar_f64(lambda, "lambda")?;
    let a = opt_scalar_f64(alpha, "alpha")?;
    let res = boxcox_transform(xs, lam, a).map_err(so_err)?;
    boxcox_result_to_r(res)
}

#[savvy]
fn rs_stats_yeojohnson_llf(x: RealSexp, lambda: f64) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lam = validate_scalar_f64(lambda, "lambda")?;
    let val = yeojohnson_llf(xs, lam).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_yeojohnson_transform(x: RealSexp, lambda: Option<f64>) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lam = opt_scalar_f64(lambda, "lambda")?;
    let res = yeojohnson_transform(xs, lam).map_err(so_err)?;
    boxcox_result_to_r(res)
}

// ---------------------------------------------------------------------------
// Group 9: Resampling (3 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_bootstrap_ci(
    data: RealSexp,
    statistic: &str,
    n_boot: i32,
    confidence_level: f64,
    method: &str,
    seed: i32,
    trim: Option<f64>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("data", data.as_slice())?;
    let stat = parse_builtin_stat(statistic, trim)?;
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let lvl = validate_scalar_f64(confidence_level, "confidence_level")?;
    let bm = parse_bootstrap_method(method)?;
    let sd = validate_seed(seed)?;

    let res = bootstrap_ci(xs, |s| stat.eval(s), nb, lvl, bm, sd).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(res.estimate)?)?;
    out.set_name_and_value(1, "bias", OwnedRealSexp::try_from_scalar(res.bias)?)?;
    out.set_name_and_value(
        2,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(3, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(
        4,
        "method",
        OwnedStringSexp::try_from_scalar(bootstrap_method_str(res.method))?,
    )?;
    out.set_name_and_value(
        5,
        "n_boot",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_boot))?,
    )?;
    out.set_name_and_value(
        6,
        "replicates",
        OwnedRealSexp::try_from_slice(&res.replicates)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_jackknife(data: RealSexp, statistic: &str, trim: Option<f64>) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("data", data.as_slice())?;
    let stat = parse_builtin_stat(statistic, trim)?;
    let res = jackknife(xs, |s| stat.eval(s)).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(res.estimate)?)?;
    out.set_name_and_value(1, "bias", OwnedRealSexp::try_from_scalar(res.bias)?)?;
    out.set_name_and_value(
        2,
        "bias_corrected_estimate",
        OwnedRealSexp::try_from_scalar(res.bias_corrected_estimate)?,
    )?;
    out.set_name_and_value(
        3,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(
        4,
        "leave_one_out",
        OwnedRealSexp::try_from_slice(&res.leave_one_out)?,
    )?;
    out.set_name_and_value(
        5,
        "pseudo_values",
        OwnedRealSexp::try_from_slice(&res.pseudo_values)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_permutation_test(
    x: RealSexp,
    y: RealSexp,
    kind: &str,
    alternative: &str,
    n_perm: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let pk = parse_permutation_kind(kind)?;
    let alt = parse_alternative(alternative)?;
    let np = validate_positive_usize(n_perm, "n_perm")?;
    let sd = validate_seed(seed)?;
    let ht = permutation_test(xs, ys, pk, alt, np, sd).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

// ---------------------------------------------------------------------------
// Group 10: Online Experiments, Power Analysis & Sequential Testing (12)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_statistical_power(effect: f64, se: f64, alpha: f64) -> savvy::Result<Sexp> {
    let e = validate_scalar_f64(effect, "effect")?;
    let s = validate_scalar_f64(se, "se")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let val = statistical_power(e, s, a).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_power_two_sample_mean(
    n_per_group: i32,
    delta: f64,
    sigma: f64,
    alpha: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let n = validate_positive_usize(n_per_group, "n_per_group")?;
    let d = validate_scalar_f64(delta, "delta")?;
    let s = validate_scalar_f64(sigma, "sigma")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let alt = parse_alternative(alternative)?;
    let val = power_two_sample_mean(n, d, s, a, alt).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_sample_size_two_sample_mean(
    delta: f64,
    sigma: f64,
    alpha: f64,
    power: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let d = validate_scalar_f64(delta, "delta")?;
    let s = validate_scalar_f64(sigma, "sigma")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let p = validate_scalar_f64(power, "power")?;
    let alt = parse_alternative(alternative)?;
    let n = sample_size_two_sample_mean(d, s, a, p, alt).map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(n))?.into())
}

#[savvy]
fn rs_stats_power_two_proportions(
    n_per_group: i32,
    p1: f64,
    p2: f64,
    alpha: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let n = validate_positive_usize(n_per_group, "n_per_group")?;
    let v1 = validate_scalar_f64(p1, "p1")?;
    let v2 = validate_scalar_f64(p2, "p2")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let alt = parse_alternative(alternative)?;
    let val = power_two_proportions(n, v1, v2, a, alt).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_sample_size_two_proportions(
    p1: f64,
    p2: f64,
    alpha: f64,
    power: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let v1 = validate_scalar_f64(p1, "p1")?;
    let v2 = validate_scalar_f64(p2, "p2")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let p = validate_scalar_f64(power, "power")?;
    let alt = parse_alternative(alternative)?;
    let n = sample_size_two_proportions(v1, v2, a, p, alt).map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(n))?.into())
}

#[savvy]
fn rs_stats_sample_size_log_rank(
    hazard_ratio: f64,
    alpha: f64,
    power: f64,
    allocation_ratio: f64,
    event_prob: f64,
) -> savvy::Result<Sexp> {
    let hr = validate_scalar_f64(hazard_ratio, "hazard_ratio")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let p = validate_scalar_f64(power, "power")?;
    let ar = validate_scalar_f64(allocation_ratio, "allocation_ratio")?;
    let ep = validate_scalar_f64(event_prob, "event_prob")?;
    let res = sample_size_log_rank(hr, a, p, ar, ep).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "required_events",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.required_events))?,
    )?;
    out.set_name_and_value(
        1,
        "total_sample_size",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.total_sample_size))?,
    )?;
    out.set_name_and_value(
        2,
        "n_treatment",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_treatment))?,
    )?;
    out.set_name_and_value(
        3,
        "n_control",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_control))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_cuped_ab_test(
    y_ctrl: RealSexp,
    x_ctrl: RealSexp,
    y_trt: RealSexp,
    x_trt: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let yc = validate_finite_real_slice("y_ctrl", y_ctrl.as_slice())?;
    let xc = validate_finite_real_slice("x_ctrl", x_ctrl.as_slice())?;
    let yt = validate_finite_real_slice("y_trt", y_trt.as_slice())?;
    let xt = validate_finite_real_slice("x_trt", x_trt.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = cuped_ab_test(yc, xc, yt, xt, a).map_err(so_err)?;
    cuped_result_to_r(res)
}

#[savvy]
fn rs_stats_cupac_lin_ab_test(
    y: RealSexp,
    treat: Sexp,
    covariates: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let tr = validate_bool_event_sexp(treat, "treat")?;
    let cov = real_matrix_as_mat_ref(&covariates, "covariates")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = cupac_lin_ab_test(ys, &tr, cov, a).map_err(so_err)?;
    cuped_result_to_r(res)
}

#[savvy]
fn rs_stats_ratio_metric_ab_test(
    num_ctrl: RealSexp,
    den_ctrl: RealSexp,
    num_trt: RealSexp,
    den_trt: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let nc = validate_finite_real_slice("num_ctrl", num_ctrl.as_slice())?;
    let dc = validate_finite_real_slice("den_ctrl", den_ctrl.as_slice())?;
    let nt = validate_finite_real_slice("num_trt", num_trt.as_slice())?;
    let dt = validate_finite_real_slice("den_trt", den_trt.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = ratio_metric_ab_test(nc, dc, nt, dt, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "ratio_ctrl",
        OwnedRealSexp::try_from_scalar(res.ratio_ctrl)?,
    )?;
    out.set_name_and_value(
        1,
        "ratio_trt",
        OwnedRealSexp::try_from_scalar(res.ratio_trt)?,
    )?;
    out.set_name_and_value(2, "diff", OwnedRealSexp::try_from_scalar(res.diff)?)?;
    out.set_name_and_value(3, "rel_lift", OwnedRealSexp::try_from_scalar(res.rel_lift)?)?;
    out.set_name_and_value(
        4,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(5, "test", hypothesis_test_to_r(res.test)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_msprt_normal(
    diff_mean: f64,
    diff_var: f64,
    n: i32,
    tau_sq: f64,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let dm = validate_scalar_f64(diff_mean, "diff_mean")?;
    let dv = validate_scalar_f64(diff_var, "diff_var")?;
    let nv = validate_positive_usize(n, "n")?;
    let tsq = validate_scalar_f64(tau_sq, "tau_sq")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = msprt_normal(dm, dv, nv, tsq, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "n",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n))?,
    )?;
    out.set_name_and_value(
        1,
        "diff_mean",
        OwnedRealSexp::try_from_scalar(res.diff_mean)?,
    )?;
    out.set_name_and_value(
        2,
        "likelihood_ratio",
        OwnedRealSexp::try_from_scalar(res.likelihood_ratio)?,
    )?;
    out.set_name_and_value(
        3,
        "always_valid_p",
        OwnedRealSexp::try_from_scalar(res.always_valid_p)?,
    )?;
    out.set_name_and_value(4, "rejected", scalar_bool(res.rejected)?)?;
    out.set_name_and_value(5, "conf_seq", conf_int_to_r(res.conf_seq)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_msprt_stream(
    diffs: RealSexp,
    sigma_sq: f64,
    tau_sq: f64,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let ds = validate_finite_real_slice("diffs", diffs.as_slice())?;
    let ssq = validate_scalar_f64(sigma_sq, "sigma_sq")?;
    let tsq = validate_scalar_f64(tau_sq, "tau_sq")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let rows = msprt_stream(ds, ssq, tsq, a).map_err(so_err)?;

    let m = rows.len();
    let mut n_vec = Vec::with_capacity(m);
    let mut diff_mean = Vec::with_capacity(m);
    let mut lr = Vec::with_capacity(m);
    let mut av_p = Vec::with_capacity(m);
    let mut rejected = Vec::with_capacity(m);
    let mut conf_low = Vec::with_capacity(m);
    let mut conf_high = Vec::with_capacity(m);

    for r in rows {
        n_vec.push(usize_to_i32(r.n));
        diff_mean.push(r.diff_mean);
        lr.push(r.likelihood_ratio);
        av_p.push(r.always_valid_p);
        rejected.push(r.rejected);
        conf_low.push(r.conf_seq.lower);
        conf_high.push(r.conf_seq.upper);
    }

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "n", OwnedIntegerSexp::try_from_slice(&n_vec)?)?;
    out.set_name_and_value(1, "diff_mean", OwnedRealSexp::try_from_slice(&diff_mean)?)?;
    out.set_name_and_value(2, "likelihood_ratio", OwnedRealSexp::try_from_slice(&lr)?)?;
    out.set_name_and_value(3, "always_valid_p", OwnedRealSexp::try_from_slice(&av_p)?)?;
    out.set_name_and_value(4, "rejected", OwnedLogicalSexp::try_from_slice(&rejected)?)?;
    out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&conf_low)?)?;
    out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&conf_high)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_group_sequential_bounds(
    info_fracs: RealSexp,
    alpha: f64,
    spending: &str,
) -> savvy::Result<Sexp> {
    let fracs = validate_finite_real_slice("info_fracs", info_fracs.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let sp = parse_alpha_spending(spending)?;
    let rows = group_sequential_bounds(fracs, a, sp).map_err(so_err)?;

    let m = rows.len();
    let mut stage = Vec::with_capacity(m);
    let mut info_frac = Vec::with_capacity(m);
    let mut alpha_spent = Vec::with_capacity(m);
    let mut incremental_alpha = Vec::with_capacity(m);
    let mut z_bound = Vec::with_capacity(m);
    let mut nominal_p = Vec::with_capacity(m);

    for r in rows {
        stage.push(usize_to_i32(r.stage));
        info_frac.push(r.info_frac);
        alpha_spent.push(r.alpha_spent);
        incremental_alpha.push(r.incremental_alpha);
        z_bound.push(r.z_bound);
        nominal_p.push(r.nominal_p);
    }

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "stage", OwnedIntegerSexp::try_from_slice(&stage)?)?;
    out.set_name_and_value(1, "info_frac", OwnedRealSexp::try_from_slice(&info_frac)?)?;
    out.set_name_and_value(
        2,
        "alpha_spent",
        OwnedRealSexp::try_from_slice(&alpha_spent)?,
    )?;
    out.set_name_and_value(
        3,
        "incremental_alpha",
        OwnedRealSexp::try_from_slice(&incremental_alpha)?,
    )?;
    out.set_name_and_value(4, "z_bound", OwnedRealSexp::try_from_slice(&z_bound)?)?;
    out.set_name_and_value(5, "nominal_p", OwnedRealSexp::try_from_slice(&nominal_p)?)?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 11: Distribution-Free Conformal Prediction (4 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_split_conformal_regression(
    cal_y: RealSexp,
    cal_pred: RealSexp,
    test_pred: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let cy = validate_finite_real_slice("cal_y", cal_y.as_slice())?;
    let cp = validate_finite_real_slice("cal_pred", cal_pred.as_slice())?;
    let tp = validate_finite_real_slice("test_pred", test_pred.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = split_conformal_regression(cy, cp, tp, a).map_err(so_err)?;
    conformal_intervals_to_r(res)
}

#[savvy]
fn rs_stats_cqr_intervals(
    cal_y: RealSexp,
    cal_q_lo: RealSexp,
    cal_q_hi: RealSexp,
    test_q_lo: RealSexp,
    test_q_hi: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let cy = validate_finite_real_slice("cal_y", cal_y.as_slice())?;
    let clo = validate_finite_real_slice("cal_q_lo", cal_q_lo.as_slice())?;
    let chi = validate_finite_real_slice("cal_q_hi", cal_q_hi.as_slice())?;
    let tlo = validate_finite_real_slice("test_q_lo", test_q_lo.as_slice())?;
    let thi = validate_finite_real_slice("test_q_hi", test_q_hi.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = cqr_intervals(cy, clo, chi, tlo, thi, a).map_err(so_err)?;
    conformal_intervals_to_r(res)
}

#[savvy]
fn rs_stats_jackknife_plus_intervals(
    loo_residuals: RealSexp,
    loo_test_preds: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let resid = validate_finite_real_slice("loo_residuals", loo_residuals.as_slice())?;
    let preds = real_matrix_as_mat_ref(&loo_test_preds, "loo_test_preds")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = jackknife_plus_intervals(resid, preds, a).map_err(so_err)?;
    conformal_intervals_to_r(res)
}

#[savvy]
fn rs_stats_adaptive_prediction_sets(
    cal_probs: RealSexp,
    cal_labels: Sexp,
    test_probs: RealSexp,
    alpha: f64,
    randomized: bool,
    seed: Option<i32>,
) -> savvy::Result<Sexp> {
    let cp = real_matrix_as_mat_ref(&cal_probs, "cal_probs")?;
    let labels = validate_nonneg_usize_sexp(cal_labels, "cal_labels")?;
    let tp = real_matrix_as_mat_ref(&test_probs, "test_probs")?;
    let a = validate_scalar_f64(alpha, "alpha")?;

    let mut rng_storage = match seed {
        Some(s) => Some(SoRng::seed(validate_seed(s)?)),
        None => {
            if randomized {
                Some(SoRng::seed(42))
            } else {
                None
            }
        }
    };
    let rng_arg = if randomized {
        rng_storage.as_mut()
    } else {
        None
    };

    let res = adaptive_prediction_sets(cp, &labels, tp, a, randomized, rng_arg).map_err(so_err)?;
    let mean_size = res.mean_set_size();

    let mut sets_list = OwnedListSexp::new(res.sets.len(), false)?;
    for (idx, set) in res.sets.iter().enumerate() {
        let ints: Vec<i32> = set.iter().map(|&c| usize_to_i32(c)).collect();
        sets_list.set_value(idx, OwnedIntegerSexp::try_from_slice(&ints)?)?;
    }

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "sets", sets_list)?;
    out.set_name_and_value(1, "quantile", OwnedRealSexp::try_from_scalar(res.quantile)?)?;
    out.set_name_and_value(2, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(3, "randomized", scalar_bool(res.randomized)?)?;
    out.set_name_and_value(
        4,
        "mean_set_size",
        OwnedRealSexp::try_from_scalar(mean_size)?,
    )?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 12: Kernel Density Estimation (`Kde1d`, `KdeNd`) (2 symbols)
// ---------------------------------------------------------------------------

#[savvy]
struct Kde1dHandle {
    inner: Kde1d,
}

#[savvy]
impl Kde1dHandle {
    fn fit(
        data: RealSexp,
        kernel: &str,
        bw_rule: &str,
        fixed_bw: Option<f64>,
    ) -> savvy::Result<Self> {
        let xs = validate_finite_real_slice("x", data.as_slice())?;
        let kk = parse_kernel_kind(kernel)?;
        let rule = parse_bandwidth_rule(bw_rule, fixed_bw)?;
        let inner = Kde1d::fit(xs, kk, rule).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn bandwidth(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.bandwidth())?.into())
    }

    fn kernel(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(kernel_kind_str(self.inner.kernel()))?.into())
    }

    fn evaluate(&self, grid: RealSexp) -> savvy::Result<Sexp> {
        let gs = validate_finite_real_slice("grid", grid.as_slice())?;
        let vals = self.inner.evaluate_slice(gs);
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn evaluate_grid_fft(&self, min: f64, max: f64, n_grid: i32) -> savvy::Result<Sexp> {
        let lo = validate_scalar_f64(min, "grid_min")?;
        let hi = validate_scalar_f64(max, "grid_max")?;
        let ng = validate_positive_usize(n_grid, "n_grid")?;
        let (grid, density) = self.inner.evaluate_grid_fft(lo, hi, ng).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "grid", OwnedRealSexp::try_from_slice(&grid)?)?;
        out.set_name_and_value(1, "density", OwnedRealSexp::try_from_slice(&density)?)?;
        Ok(out.into())
    }
}

#[savvy]
struct KdeNdHandle {
    inner: KdeNd,
}

#[savvy]
impl KdeNdHandle {
    fn fit(data: RealSexp, bw_rule: &str, fixed_bw: Option<f64>) -> savvy::Result<Self> {
        let mat = real_matrix_as_mat_ref(&data, "data")?;
        let rule = parse_bandwidth_rule(bw_rule, fixed_bw)?;
        let inner = KdeNd::fit(mat, rule).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.dim()))?.into())
    }

    fn bandwidth_factor(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.bandwidth_factor())?.into())
    }

    fn log_pdf(&self, point: RealSexp) -> savvy::Result<Sexp> {
        let pt = validate_finite_real_slice("point", point.as_slice())?;
        let val = self.inner.log_pdf(pt).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(val)?.into())
    }

    fn pdf(&self, point: RealSexp) -> savvy::Result<Sexp> {
        let pt = validate_finite_real_slice("point", point.as_slice())?;
        let val = self.inner.pdf(pt).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(val)?.into())
    }

    fn pdf_mat(&self, points: RealSexp) -> savvy::Result<Sexp> {
        let mat = real_matrix_as_mat_ref(&points, "points")?;
        let vals = self.inner.pdf_mat(mat).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn log_pdf_mat(&self, points: RealSexp) -> savvy::Result<Sexp> {
        let mat = real_matrix_as_mat_ref(&points, "points")?;
        let m = mat.nrows();
        let d = mat.ncols();
        let mut row = vec![0.0_f64; d];
        let mut vals = Vec::with_capacity(m);
        for i in 0..m {
            for (j, slot) in row.iter_mut().enumerate() {
                *slot = mat[(i, j)];
            }
            vals.push(self.inner.log_pdf(&row).map_err(so_err)?);
        }
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }
}

#[savvy]
fn rs_stats_r2_oos(
    y_true: RealSexp,
    y_pred: RealSexp,
    zero_benchmark: bool,
) -> savvy::Result<Sexp> {
    let yt = validate_finite_real_slice("y_true", y_true.as_slice())?;
    let yp = validate_finite_real_slice("y_pred", y_pred.as_slice())?;
    let val = r2_oos(yt, yp, zero_benchmark).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

// ---------------------------------------------------------------------------
// v0.9.0 Helpers, Enum Parsers & Result Converters (Track 2–4 Expansion)
// ---------------------------------------------------------------------------

fn u64_to_i32_sat(v: u64) -> i32 {
    i32::try_from(v).unwrap_or(i32::MAX)
}

fn validate_binary_u8_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<u8>> {
    let flags = validate_bool_event_sexp(sexp, name)?;
    Ok(flags.into_iter().map(u8::from).collect())
}

fn validate_positive_u32(v: i32, name: &str) -> savvy::Result<u32> {
    let u = validate_positive_usize(v, name)?;
    u32::try_from(u).map_err(|_| savvy::Error::new(format!("`{name}` out of u32 range: {v}")))
}

fn validate_nonneg_u32(v: i32, name: &str) -> savvy::Result<u32> {
    let u = validate_nonneg_usize(v, name)?;
    u32::try_from(u).map_err(|_| savvy::Error::new(format!("`{name}` out of u32 range: {v}")))
}

fn eval_r_qmc_scalar(func: &FunctionSexp, x: &[f64]) -> savvy::Result<f64> {
    let mut args = FunctionArgs::new();
    let x_sexp = OwnedRealSexp::try_from_slice(x)?;
    args.add("", x_sexp)?;
    let res = func.call(args)?;
    let sexp = Sexp(res.inner());
    let val = match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "R callback must return a scalar numeric value, got length {}",
                    s.len()
                )));
            }
            s[0]
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != 1 || is_r_na_int(s[0]) {
                return Err(savvy::Error::new(
                    "R callback returned NA_integer_ or non-scalar integer",
                ));
            }
            f64::from(s[0])
        }
        _ => {
            return Err(savvy::Error::new("R callback must return a numeric scalar"));
        }
    };
    drop(res);
    validate_scalar_f64(val, "f(x)")
}

fn pt_bits_key(pt: &[f64]) -> Vec<u64> {
    pt.iter().map(|v| v.to_bits()).collect()
}

fn parse_ensemble_aggregation(name: &str) -> savvy::Result<EnsembleAggregation> {
    match name.to_ascii_lowercase().as_str() {
        "mean" | "avg" => Ok(EnsembleAggregation::Mean),
        "median" | "med" => Ok(EnsembleAggregation::Median),
        other => Err(savvy::Error::new(format!(
            "invalid aggregation `{other}` (expected 'mean' or 'median')"
        ))),
    }
}

fn parse_aci_method(name: &str, gamma: f64, gammas: Option<RealSexp>) -> savvy::Result<AciMethod> {
    match name.to_ascii_lowercase().as_str() {
        "aci" => Ok(AciMethod::Aci {
            gamma: validate_scalar_f64(gamma, "gamma")?,
        }),
        "ag_aci" | "ag-aci" | "agaci" => match gammas {
            Some(g) => {
                let gs = validate_finite_real_slice("gammas", g.as_slice())?;
                Ok(AciMethod::AgAci {
                    gammas: gs.to_vec(),
                })
            }
            None => Ok(AciMethod::ag_aci_default()),
        },
        other => Err(savvy::Error::new(format!(
            "invalid ACI method `{other}` (expected 'aci' or 'ag_aci')"
        ))),
    }
}

fn parse_rcps_bound(name: &str) -> savvy::Result<RcpsBound> {
    match name.to_ascii_lowercase().as_str() {
        "hoeffding_bentkus" | "hoeffding-bentkus" | "hb" => Ok(RcpsBound::HoeffdingBentkus),
        "waudby_smith_ramdas" | "waudby-smith-ramdas" | "wsr" => Ok(RcpsBound::WaudbySmithRamdas),
        other => Err(savvy::Error::new(format!(
            "invalid RCPS bound `{other}` (expected 'hoeffding_bentkus' or 'waudby_smith_ramdas')"
        ))),
    }
}

fn rcps_bound_str(bound: RcpsBound) -> &'static str {
    match bound {
        RcpsBound::HoeffdingBentkus => "hoeffding_bentkus",
        RcpsBound::WaudbySmithRamdas => "waudby_smith_ramdas",
    }
}

fn parse_sobol_scramble(name: &str, seed: u64) -> savvy::Result<SobolScramble> {
    match name.to_ascii_lowercase().as_str() {
        "none" | "unscrambled" => Ok(SobolScramble::None),
        "owen" | "lms" => Ok(SobolScramble::Owen { seed }),
        "digital_shift" | "digital-shift" | "shift" => Ok(SobolScramble::DigitalShift { seed }),
        "cranley_patterson" | "cranley-patterson" | "cp" => {
            Ok(SobolScramble::CranleyPatterson { seed })
        }
        other => Err(savvy::Error::new(format!(
            "invalid Sobol scramble `{other}` (expected 'none', 'owen', 'digital_shift', or 'cranley_patterson')"
        ))),
    }
}

fn parse_halton_scramble(name: &str, seed: u64) -> savvy::Result<HaltonScramble> {
    match name.to_ascii_lowercase().as_str() {
        "none" | "unscrambled" => Ok(HaltonScramble::None),
        "faure" => Ok(HaltonScramble::Faure),
        "owen" | "random" => Ok(HaltonScramble::Owen { seed }),
        other => Err(savvy::Error::new(format!(
            "invalid Halton scramble `{other}` (expected 'none', 'faure', or 'owen')"
        ))),
    }
}

fn parse_lhs_mode(name: &str, iterations: usize) -> savvy::Result<LhsMode> {
    match name.to_ascii_lowercase().as_str() {
        "centered" | "center" => Ok(LhsMode::Centered),
        "random" | "rand" => Ok(LhsMode::Random),
        "maximin" => Ok(LhsMode::Maximin { iterations }),
        other => Err(savvy::Error::new(format!(
            "invalid LHS mode `{other}` (expected 'centered', 'random', or 'maximin')"
        ))),
    }
}

fn parse_pmm_match_type(name: &str) -> savvy::Result<PmmMatchType> {
    match name.to_ascii_lowercase().as_str() {
        "type1" | "type_1" | "1" => Ok(PmmMatchType::Type1),
        "type2" | "type_2" | "2" => Ok(PmmMatchType::Type2),
        other => Err(savvy::Error::new(format!(
            "invalid PMM match type `{other}` (expected 'type1' or 'type2')"
        ))),
    }
}

fn parse_mice_method(
    name: &str,
    pmm_donors: usize,
    match_type: PmmMatchType,
    rf_n_trees: usize,
    rf_min_leaf: usize,
) -> savvy::Result<MiceMethod> {
    match name.to_ascii_lowercase().as_str() {
        "pmm" => Ok(MiceMethod::Pmm {
            donors: pmm_donors,
            match_type,
        }),
        "bayesian_linear" | "bayesian-linear" | "norm" | "linear" => Ok(MiceMethod::BayesianLinear),
        "bayesian_logit" | "bayesian-logit" | "logreg" | "logit" => Ok(MiceMethod::BayesianLogit),
        "random_forest" | "random-forest" | "rf" => Ok(MiceMethod::RandomForest {
            n_trees: rf_n_trees,
            min_leaf: rf_min_leaf,
        }),
        "sample" => Ok(MiceMethod::Sample),
        other => Err(savvy::Error::new(format!(
            "invalid MICE method `{other}` (expected 'pmm', 'bayesian_linear', 'bayesian_logit', 'random_forest', or 'sample')"
        ))),
    }
}

fn parse_visit_sequence(name: &str, custom_order: Option<Sexp>) -> savvy::Result<VisitSequence> {
    match name.to_ascii_lowercase().as_str() {
        "left_to_right" | "left-to-right" | "ltr" => Ok(VisitSequence::LeftToRight),
        "monotone" => Ok(VisitSequence::Monotone),
        "random" => Ok(VisitSequence::Random),
        "custom" => {
            let order_sexp = custom_order.ok_or_else(|| {
                savvy::Error::new(
                    "visit_sequence = 'custom' requires a non-NULL `custom_visit_order` vector",
                )
            })?;
            let order = validate_nonneg_usize_sexp(order_sexp, "custom_visit_order")?;
            Ok(VisitSequence::Custom(order))
        }
        other => Err(savvy::Error::new(format!(
            "invalid visit_sequence `{other}` (expected 'left_to_right', 'monotone', 'random', or 'custom')"
        ))),
    }
}

fn parse_barnard_statistic(name: &str) -> savvy::Result<BarnardStatistic> {
    match name.to_ascii_lowercase().as_str() {
        "score" | "pooled" => Ok(BarnardStatistic::Score),
        "wald" | "unpooled" => Ok(BarnardStatistic::Wald),
        other => Err(savvy::Error::new(format!(
            "invalid Barnard statistic `{other}` (expected 'score' or 'wald')"
        ))),
    }
}

fn barnard_stat_str(kind: BarnardStatistic) -> &'static str {
    match kind {
        BarnardStatistic::Score => "score",
        BarnardStatistic::Wald => "wald",
    }
}

fn parse_icc_type(name: &str) -> savvy::Result<IccType> {
    match name.to_ascii_lowercase().as_str() {
        "icc11" | "icc1" | "icc(1,1)" | "1,1" | "11" => Ok(IccType::Icc11),
        "icc1k" | "icc(1,k)" | "1,k" | "1k" => Ok(IccType::Icc1k),
        "icc21" | "icc2" | "icc(2,1)" | "2,1" | "21" => Ok(IccType::Icc21),
        "icc2k" | "icc(2,k)" | "2,k" | "2k" => Ok(IccType::Icc2k),
        "icc31" | "icc3" | "icc(3,1)" | "3,1" | "31" => Ok(IccType::Icc31),
        "icc3k" | "icc(3,k)" | "3,k" | "3k" => Ok(IccType::Icc3k),
        other => Err(savvy::Error::new(format!(
            "invalid ICC type `{other}` (expected 'icc11', 'icc1k', 'icc21', 'icc2k', 'icc31', or 'icc3k')"
        ))),
    }
}

fn icc_type_str(t: IccType) -> &'static str {
    match t {
        IccType::Icc11 => "icc11",
        IccType::Icc1k => "icc1k",
        IccType::Icc21 => "icc21",
        IccType::Icc2k => "icc2k",
        IccType::Icc31 => "icc31",
        IccType::Icc3k => "icc3k",
    }
}

fn parse_krippendorff_scale(name: &str) -> savvy::Result<KrippendorffScale> {
    match name.to_ascii_lowercase().as_str() {
        "nominal" => Ok(KrippendorffScale::Nominal),
        "ordinal" => Ok(KrippendorffScale::Ordinal),
        "interval" => Ok(KrippendorffScale::Interval),
        "ratio" => Ok(KrippendorffScale::Ratio),
        other => Err(savvy::Error::new(format!(
            "invalid Krippendorff scale `{other}` (expected 'nominal', 'ordinal', 'interval', or 'ratio')"
        ))),
    }
}

fn krippendorff_scale_str(s: KrippendorffScale) -> &'static str {
    match s {
        KrippendorffScale::Nominal => "nominal",
        KrippendorffScale::Ordinal => "ordinal",
        KrippendorffScale::Interval => "interval",
        KrippendorffScale::Ratio => "ratio",
    }
}

fn parse_oaxaca_reference(name: &str) -> savvy::Result<OaxacaReference> {
    match name.to_ascii_lowercase().as_str() {
        "group_a" | "group-a" | "a" => Ok(OaxacaReference::GroupA),
        "group_b" | "group-b" | "b" => Ok(OaxacaReference::GroupB),
        "reimers" => Ok(OaxacaReference::Reimers),
        "cotton" => Ok(OaxacaReference::Cotton),
        "neumark_pooled" | "neumark-pooled" | "neumark" | "pooled" => {
            Ok(OaxacaReference::NeumarkPooled)
        }
        other => Err(savvy::Error::new(format!(
            "invalid Oaxaca reference `{other}` (expected 'group_a', 'group_b', 'reimers', 'cotton', or 'neumark_pooled')"
        ))),
    }
}

fn parse_oaxaca_fold(fold: &str, reference: &str) -> savvy::Result<OaxacaFold> {
    match fold.to_ascii_lowercase().as_str() {
        "two_fold" | "two-fold" | "twofold" | "2" => {
            Ok(OaxacaFold::TwoFold(parse_oaxaca_reference(reference)?))
        }
        "three_fold" | "three-fold" | "threefold" | "3" => Ok(OaxacaFold::ThreeFold),
        other => Err(savvy::Error::new(format!(
            "invalid Oaxaca fold `{other}` (expected 'two_fold' or 'three_fold')"
        ))),
    }
}

fn parse_oaxaca_vcov(name: &str) -> savvy::Result<OaxacaVcov> {
    match name.to_ascii_lowercase().as_str() {
        "homoskedastic" | "ols" | "iid" | "classical" => Ok(OaxacaVcov::Homoskedastic),
        "hc1" | "robust" => Ok(OaxacaVcov::Hc1),
        other => Err(savvy::Error::new(format!(
            "invalid Oaxaca vcov `{other}` (expected 'homoskedastic' or 'hc1')"
        ))),
    }
}

fn parse_roc_direction(name: &str) -> savvy::Result<RocDirection> {
    match name.to_ascii_lowercase().as_str() {
        "controls_lt_cases" | "controls-lt-cases" | "<" | "gt" => Ok(RocDirection::ControlsLtCases),
        "controls_gt_cases" | "controls-gt-cases" | ">" | "lt" => Ok(RocDirection::ControlsGtCases),
        "auto" => Ok(RocDirection::Auto),
        other => Err(savvy::Error::new(format!(
            "invalid ROC direction `{other}` (expected 'controls_lt_cases', 'controls_gt_cases', or 'auto')"
        ))),
    }
}

fn roc_direction_str(dir: RocDirection) -> &'static str {
    match dir {
        RocDirection::ControlsLtCases => "controls_lt_cases",
        RocDirection::ControlsGtCases => "controls_gt_cases",
        RocDirection::Auto => "auto",
    }
}

fn parse_auc_ci_method(name: &str) -> savvy::Result<AucCiMethod> {
    match name.to_ascii_lowercase().as_str() {
        "delong" => Ok(AucCiMethod::DeLong),
        "logit" => Ok(AucCiMethod::Logit),
        other => Err(savvy::Error::new(format!(
            "invalid AUC CI method `{other}` (expected 'delong' or 'logit')"
        ))),
    }
}

fn auc_ci_method_str(m: AucCiMethod) -> &'static str {
    match m {
        AucCiMethod::DeLong => "delong",
        AucCiMethod::Logit => "logit",
    }
}

fn parse_partial_auc_focus(name: &str) -> savvy::Result<PartialAucFocus> {
    match name.to_ascii_lowercase().as_str() {
        "fpr" => Ok(PartialAucFocus::Fpr),
        "specificity" | "sp" => Ok(PartialAucFocus::Specificity),
        "sensitivity" | "se" | "tpr" => Ok(PartialAucFocus::Sensitivity),
        other => Err(savvy::Error::new(format!(
            "invalid partial AUC focus `{other}` (expected 'fpr', 'specificity', or 'sensitivity')"
        ))),
    }
}

fn partial_auc_focus_str(f: PartialAucFocus) -> &'static str {
    match f {
        PartialAucFocus::Fpr => "fpr",
        PartialAucFocus::Specificity => "specificity",
        PartialAucFocus::Sensitivity => "sensitivity",
    }
}

fn parse_prc_auc_method(name: &str) -> savvy::Result<PrcAucMethod> {
    match name.to_ascii_lowercase().as_str() {
        "average_precision" | "average-precision" | "ap" => Ok(PrcAucMethod::AveragePrecision),
        "davis_goadrich" | "davis-goadrich" | "dg" => Ok(PrcAucMethod::DavisGoadrich),
        other => Err(savvy::Error::new(format!(
            "invalid PRC AUC method `{other}` (expected 'average_precision' or 'davis_goadrich')"
        ))),
    }
}

fn parse_cutoff_criterion(
    name: &str,
    fp_cost: f64,
    fn_cost: f64,
    prevalence: Option<f64>,
) -> savvy::Result<CutoffCriterion> {
    match name.to_ascii_lowercase().as_str() {
        "youden" => Ok(CutoffCriterion::Youden),
        "closest_top_left" | "closest-top-left" | "topleft" => Ok(CutoffCriterion::ClosestTopLeft),
        "f1_max" | "f1-max" | "f1" => Ok(CutoffCriterion::F1Max),
        "cost_weighted" | "cost-weighted" | "cost" => Ok(CutoffCriterion::CostWeighted {
            fp_cost: validate_scalar_f64(fp_cost, "fp_cost")?,
            fn_cost: validate_scalar_f64(fn_cost, "fn_cost")?,
            prevalence: opt_scalar_f64(prevalence, "prevalence")?,
        }),
        other => Err(savvy::Error::new(format!(
            "invalid ROC cutoff criterion `{other}` (expected 'youden', 'closest_top_left', 'f1_max', or 'cost_weighted')"
        ))),
    }
}

fn cutoff_criterion_str(c: CutoffCriterion) -> &'static str {
    match c {
        CutoffCriterion::Youden => "youden",
        CutoffCriterion::ClosestTopLeft => "closest_top_left",
        CutoffCriterion::F1Max => "f1_max",
        CutoffCriterion::CostWeighted { .. } => "cost_weighted",
    }
}

fn parse_meta_reg_method(name: &str) -> savvy::Result<MetaRegMethod> {
    match name.to_ascii_lowercase().as_str() {
        "fixed" | "fe" => Ok(MetaRegMethod::Fixed),
        "dl" | "dersimonian_laird" | "der_simonian_laird" => Ok(MetaRegMethod::DerSimonianLaird),
        "pm" | "paule_mandel" => Ok(MetaRegMethod::PauleMandel),
        "ml" => Ok(MetaRegMethod::Ml),
        "reml" => Ok(MetaRegMethod::Reml),
        other => Err(savvy::Error::new(format!(
            "invalid meta-regression method `{other}` (expected 'fixed', 'dl', 'pm', 'ml', or 'reml')"
        ))),
    }
}

fn meta_reg_method_str(m: MetaRegMethod) -> &'static str {
    match m {
        MetaRegMethod::Fixed => "fixed",
        MetaRegMethod::DerSimonianLaird => "dl",
        MetaRegMethod::PauleMandel => "pm",
        MetaRegMethod::Ml => "ml",
        MetaRegMethod::Reml => "reml",
    }
}

fn parse_egger_model(model: &str, method: &str) -> savvy::Result<EggerModel> {
    match model.to_ascii_lowercase().as_str() {
        "classical_lm" | "classical-lm" | "lm" | "classical" => Ok(EggerModel::ClassicalLm),
        "mixed_rma" | "mixed-rma" | "rma" | "mixed" => {
            Ok(EggerModel::MixedRma(parse_meta_reg_method(method)?))
        }
        other => Err(savvy::Error::new(format!(
            "invalid Egger model `{other}` (expected 'classical_lm' or 'mixed_rma')"
        ))),
    }
}

fn egger_model_str(m: EggerModel) -> &'static str {
    match m {
        EggerModel::ClassicalLm => "classical_lm",
        EggerModel::MixedRma(_) => "mixed_rma",
    }
}

fn parse_trim_fill_estimator(name: &str) -> savvy::Result<TrimFillEstimator> {
    match name.to_ascii_lowercase().as_str() {
        "l0" => Ok(TrimFillEstimator::L0),
        "r0" => Ok(TrimFillEstimator::R0),
        other => Err(savvy::Error::new(format!(
            "invalid trim-and-fill estimator `{other}` (expected 'l0' or 'r0')"
        ))),
    }
}

fn trim_fill_estimator_str(e: TrimFillEstimator) -> &'static str {
    match e {
        TrimFillEstimator::L0 => "l0",
        TrimFillEstimator::R0 => "r0",
    }
}

fn parse_trim_fill_side(name: &str) -> savvy::Result<TrimFillSide> {
    match name.to_ascii_lowercase().as_str() {
        "auto" => Ok(TrimFillSide::Auto),
        "left" => Ok(TrimFillSide::Left),
        "right" => Ok(TrimFillSide::Right),
        other => Err(savvy::Error::new(format!(
            "invalid trim-and-fill side `{other}` (expected 'auto', 'left', or 'right')"
        ))),
    }
}

fn trim_fill_side_str(s: TrimFillSide) -> &'static str {
    match s {
        TrimFillSide::Auto => "auto",
        TrimFillSide::Left => "left",
        TrimFillSide::Right => "right",
    }
}

fn parse_nma_small_values(name: &str) -> savvy::Result<NmaSmallValues> {
    match name.to_ascii_lowercase().as_str() {
        "desirable" | "good" => Ok(NmaSmallValues::Desirable),
        "undesirable" | "bad" => Ok(NmaSmallValues::Undesirable),
        other => Err(savvy::Error::new(format!(
            "invalid NMA small_values `{other}` (expected 'desirable' or 'undesirable')"
        ))),
    }
}

fn parse_ccd_alpha(name: &str, custom_alpha: Option<f64>) -> savvy::Result<CcdAlpha> {
    match name.to_ascii_lowercase().as_str() {
        "rotatable" => Ok(CcdAlpha::Rotatable),
        "spherical" => Ok(CcdAlpha::Spherical),
        "orthogonal" => Ok(CcdAlpha::Orthogonal),
        "custom" => {
            let a = custom_alpha.ok_or_else(|| {
                savvy::Error::new("alpha = 'custom' requires a positive numeric `custom_alpha`")
            })?;
            Ok(CcdAlpha::Custom(validate_scalar_f64(a, "custom_alpha")?))
        }
        other => Err(savvy::Error::new(format!(
            "invalid CCD alpha `{other}` (expected 'rotatable', 'spherical', 'orthogonal', or 'custom')"
        ))),
    }
}

fn parse_ccd_kind(kind: &str, alpha: CcdAlpha) -> savvy::Result<CcdKind> {
    match kind.to_ascii_lowercase().as_str() {
        "circumscribed" | "ccc" => Ok(CcdKind::Circumscribed(alpha)),
        "face_centered" | "face-centered" | "ccf" => Ok(CcdKind::FaceCentered),
        "inscribed" | "cci" => Ok(CcdKind::Inscribed),
        other => Err(savvy::Error::new(format!(
            "invalid CCD kind `{other}` (expected 'circumscribed', 'face_centered', or 'inscribed')"
        ))),
    }
}

fn parse_design_model(name: &str) -> savvy::Result<DesignModel> {
    match name.to_ascii_lowercase().as_str() {
        "linear" | "main" => Ok(DesignModel::Linear),
        "interaction" | "interactions" | "2fi" => Ok(DesignModel::Interaction),
        "quadratic" | "quad" | "rsm" | "second_order" => Ok(DesignModel::Quadratic),
        other => Err(savvy::Error::new(format!(
            "invalid design model `{other}` (expected 'linear', 'interaction', or 'quadratic')"
        ))),
    }
}

fn parse_optimality_criterion(name: &str) -> savvy::Result<OptimalityCriterion> {
    match name.to_ascii_lowercase().as_str() {
        "d" | "d_optimal" | "d-optimal" => Ok(OptimalityCriterion::D),
        "a" | "a_optimal" | "a-optimal" => Ok(OptimalityCriterion::A),
        "i" | "i_optimal" | "i-optimal" | "iv" => Ok(OptimalityCriterion::I),
        other => Err(savvy::Error::new(format!(
            "invalid optimality criterion `{other}` (expected 'd', 'a', or 'i')"
        ))),
    }
}

fn parse_spc_rule_preset(name: &str) -> savvy::Result<SpcRulePreset> {
    match name.to_ascii_lowercase().as_str() {
        "qcc" => Ok(SpcRulePreset::Qcc),
        "western_electric" | "western-electric" | "weco" => Ok(SpcRulePreset::WesternElectric),
        "nelson" => Ok(SpcRulePreset::Nelson),
        other => Err(savvy::Error::new(format!(
            "invalid SPC rule preset `{other}` (expected 'qcc', 'western_electric', or 'nelson')"
        ))),
    }
}

fn parse_spc_phase(name: &str) -> savvy::Result<SpcPhase> {
    match name.to_ascii_lowercase().as_str() {
        "phase1" | "phase_1" | "phase_i" | "i" | "1" => Ok(SpcPhase::PhaseI),
        "phase2" | "phase_2" | "phase_ii" | "ii" | "2" => Ok(SpcPhase::PhaseII),
        other => Err(savvy::Error::new(format!(
            "invalid SPC phase `{other}` (expected 'phase1' or 'phase2')"
        ))),
    }
}

fn spc_phase_str(p: SpcPhase) -> &'static str {
    match p {
        SpcPhase::PhaseI => "phase1",
        SpcPhase::PhaseII => "phase2",
    }
}

fn parse_mmd_kernel(
    name: &str,
    sigma: Option<f64>,
    degree: i32,
    gamma: f64,
    coef0: f64,
) -> savvy::Result<MmdKernel> {
    match name.to_ascii_lowercase().as_str() {
        "rbf" | "gaussian" => Ok(MmdKernel::Rbf {
            sigma: opt_scalar_f64(sigma, "sigma")?,
        }),
        "laplacian" | "laplace" => Ok(MmdKernel::Laplacian {
            sigma: opt_scalar_f64(sigma, "sigma")?,
        }),
        "polynomial" | "poly" => Ok(MmdKernel::Polynomial {
            degree: validate_positive_u32(degree, "degree")?,
            gamma: validate_scalar_f64(gamma, "gamma")?,
            coef0: validate_scalar_f64(coef0, "coef0")?,
        }),
        other => Err(savvy::Error::new(format!(
            "invalid MMD kernel `{other}` (expected 'rbf', 'laplacian', or 'polynomial')"
        ))),
    }
}

fn parse_mmd_null_method(
    name: &str,
    n_permutations: i32,
    seed: i32,
) -> savvy::Result<MmdNullMethod> {
    match name.to_ascii_lowercase().as_str() {
        "permutation" | "perm" => Ok(MmdNullMethod::Permutation {
            n_permutations: validate_positive_usize(n_permutations, "n_permutations")?,
            seed: validate_seed(seed)?,
        }),
        "gamma_approx" | "gamma-approx" | "gamma" => Ok(MmdNullMethod::GammaApprox),
        other => Err(savvy::Error::new(format!(
            "invalid MMD null method `{other}` (expected 'permutation' or 'gamma_approx')"
        ))),
    }
}

fn mmd_null_method_str(m: MmdNullMethod) -> &'static str {
    match m {
        MmdNullMethod::Permutation { .. } => "permutation",
        MmdNullMethod::GammaApprox => "gamma_approx",
    }
}

fn group_quantiles_to_r(map: &BTreeMap<usize, f64>) -> savvy::Result<Sexp> {
    let mut vals = Vec::with_capacity(map.len());
    let mut names = Vec::with_capacity(map.len());
    for (&k, &v) in map {
        names.push(k.to_string());
        vals.push(v);
    }
    let mut out = OwnedRealSexp::try_from_slice(&vals)?;
    if !names.is_empty() {
        out.set_names(&names)?;
    }
    Ok(out.into())
}

fn aps_result_to_r(res: ApsResult) -> savvy::Result<Sexp> {
    let mean_size = res.mean_set_size();
    let mut sets_list = OwnedListSexp::new(res.sets.len(), false)?;
    for (idx, set) in res.sets.iter().enumerate() {
        let ints: Vec<i32> = set.iter().map(|&c| usize_to_i32(c)).collect();
        sets_list.set_value(idx, OwnedIntegerSexp::try_from_slice(&ints)?)?;
    }
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "sets", sets_list)?;
    out.set_name_and_value(1, "quantile", OwnedRealSexp::try_from_scalar(res.quantile)?)?;
    out.set_name_and_value(2, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(3, "randomized", scalar_bool(res.randomized)?)?;
    out.set_name_and_value(
        4,
        "mean_set_size",
        OwnedRealSexp::try_from_scalar(mean_size)?,
    )?;
    Ok(out.into())
}

fn tost_result_to_r(res: TostResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(1, "lower_test", hypothesis_test_to_r(res.lower_test)?)?;
    out.set_name_and_value(2, "upper_test", hypothesis_test_to_r(res.upper_test)?)?;
    out.set_name_and_value(
        3,
        "mean_diff",
        OwnedRealSexp::try_from_scalar(res.mean_diff)?,
    )?;
    out.set_name_and_value(4, "low", OwnedRealSexp::try_from_scalar(res.low)?)?;
    out.set_name_and_value(5, "high", OwnedRealSexp::try_from_scalar(res.high)?)?;
    Ok(out.into())
}

fn meta_analysis_result_to_r(res: MetaAnalysisResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(0, "effect", OwnedRealSexp::try_from_scalar(res.effect)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(2, "z_stat", OwnedRealSexp::try_from_scalar(res.z_stat)?)?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(4, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(5, "tau2", OwnedRealSexp::try_from_scalar(res.tau2)?)?;
    out.set_name_and_value(6, "q_stat", OwnedRealSexp::try_from_scalar(res.q_stat)?)?;
    out.set_name_and_value(7, "q_df", OwnedRealSexp::try_from_scalar(res.q_df)?)?;
    out.set_name_and_value(
        8,
        "q_p_value",
        OwnedRealSexp::try_from_scalar(res.q_p_value)?,
    )?;
    out.set_name_and_value(9, "i2", OwnedRealSexp::try_from_scalar(res.i2)?)?;
    out.set_name_and_value(10, "h2", OwnedRealSexp::try_from_scalar(res.h2)?)?;
    out.set_name_and_value(11, "weights", OwnedRealSexp::try_from_slice(&res.weights)?)?;
    out.set_name_and_value(
        12,
        "method",
        OwnedStringSexp::try_from_scalar(meta_method_str(res.method))?,
    )?;
    Ok(out.into())
}

fn oaxaca_component_to_r(c: OaxacaComponent) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(c.estimate)?)?;
    out.set_name_and_value(1, "std_error", OwnedRealSexp::try_from_scalar(c.std_error)?)?;
    out.set_name_and_value(2, "z_stat", OwnedRealSexp::try_from_scalar(c.z_stat)?)?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(c.p_value)?)?;
    out.set_name_and_value(4, "conf_int", conf_int_to_r(c.conf_int)?)?;
    Ok(out.into())
}

fn oaxaca_components_to_r(rows: &[OaxacaComponent]) -> savvy::Result<Sexp> {
    let m = rows.len();
    let mut estimate = Vec::with_capacity(m);
    let mut std_error = Vec::with_capacity(m);
    let mut z_stat = Vec::with_capacity(m);
    let mut p_value = Vec::with_capacity(m);
    let mut conf_low = Vec::with_capacity(m);
    let mut conf_high = Vec::with_capacity(m);
    for r in rows {
        estimate.push(r.estimate);
        std_error.push(r.std_error);
        z_stat.push(r.z_stat);
        p_value.push(r.p_value);
        conf_low.push(r.conf_int.lower);
        conf_high.push(r.conf_int.upper);
    }
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_slice(&estimate)?)?;
    out.set_name_and_value(1, "std_error", OwnedRealSexp::try_from_slice(&std_error)?)?;
    out.set_name_and_value(2, "z_stat", OwnedRealSexp::try_from_slice(&z_stat)?)?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_slice(&p_value)?)?;
    out.set_name_and_value(4, "conf_low", OwnedRealSexp::try_from_slice(&conf_low)?)?;
    out.set_name_and_value(5, "conf_high", OwnedRealSexp::try_from_slice(&conf_high)?)?;
    Ok(out.into())
}

fn delong_test_result_to_r(res: DeLongTestResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "auc_1", OwnedRealSexp::try_from_scalar(res.auc_1)?)?;
    out.set_name_and_value(1, "auc_2", OwnedRealSexp::try_from_scalar(res.auc_2)?)?;
    out.set_name_and_value(2, "diff", OwnedRealSexp::try_from_scalar(res.diff)?)?;
    out.set_name_and_value(
        3,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    match res.cov_12 {
        Some(v) => out.set_name_and_value(4, "cov_12", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(4, "cov_12", NullSexp)?,
    }
    out.set_name_and_value(
        5,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    match res.df {
        Some(v) => out.set_name_and_value(6, "df", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(6, "df", NullSexp)?,
    }
    out.set_name_and_value(7, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(8, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(
        9,
        "alternative",
        OwnedStringSexp::try_from_scalar(res.alternative.to_string())?,
    )?;
    out.set_name_and_value(10, "paired", scalar_bool(res.paired)?)?;
    Ok(out.into())
}

fn shewhart_result_to_r(res: ShewhartChartResult) -> savvy::Result<Sexp> {
    let ooc: Vec<i32> = res
        .out_of_control
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "values", OwnedRealSexp::try_from_slice(&res.values)?)?;
    out.set_name_and_value(1, "center", OwnedRealSexp::try_from_scalar(res.center)?)?;
    out.set_name_and_value(2, "lcl", OwnedRealSexp::try_from_slice(&res.lcl)?)?;
    out.set_name_and_value(3, "ucl", OwnedRealSexp::try_from_slice(&res.ucl)?)?;
    out.set_name_and_value(
        4,
        "sigma_hat",
        OwnedRealSexp::try_from_scalar(res.sigma_hat)?,
    )?;
    out.set_name_and_value(5, "out_of_control", OwnedIntegerSexp::try_from_slice(&ooc)?)?;
    Ok(out.into())
}

fn dual_shewhart_result_to_r(res: DualShewhartResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "primary", shewhart_result_to_r(res.primary)?)?;
    out.set_name_and_value(1, "dispersion", shewhart_result_to_r(res.dispersion)?)?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 13: Track 2 Conformal Expansion (10 symbols + CpsHandle)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_cv_plus_intervals(
    oof_residuals: RealSexp,
    fold_ids: Sexp,
    fold_test_preds: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let resid = validate_finite_real_slice("oof_residuals", oof_residuals.as_slice())?;
    let fids = validate_nonneg_usize_sexp(fold_ids, "fold_ids")?;
    let preds = real_matrix_as_mat_ref(&fold_test_preds, "fold_test_preds")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = cv_plus_intervals(resid, &fids, preds, a).map_err(so_err)?;
    conformal_intervals_to_r(res)
}

#[savvy]
fn rs_stats_jackknife_plus_after_bootstrap(
    y_train: RealSexp,
    in_bag_counts: RealSexp,
    boot_train_preds: RealSexp,
    boot_test_preds: RealSexp,
    alpha: f64,
    aggregation: &str,
) -> savvy::Result<Sexp> {
    let yt = validate_finite_real_slice("y_train", y_train.as_slice())?;
    let ibc = real_matrix_as_mat_ref(&in_bag_counts, "in_bag_counts")?;
    let btr = real_matrix_as_mat_ref(&boot_train_preds, "boot_train_preds")?;
    let bte = real_matrix_as_mat_ref(&boot_test_preds, "boot_test_preds")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let agg = parse_ensemble_aggregation(aggregation)?;
    let res = jackknife_plus_after_bootstrap(yt, ibc, btr, bte, a, agg).map_err(so_err)?;
    conformal_intervals_to_r(res)
}

#[savvy]
fn rs_stats_raps_prediction_sets(
    cal_probs: RealSexp,
    cal_labels: Sexp,
    test_probs: RealSexp,
    alpha: f64,
    lambda_reg: f64,
    k_reg: i32,
    randomized: bool,
    disallow_zero_sets: bool,
    seed: Option<i32>,
) -> savvy::Result<Sexp> {
    let cp = real_matrix_as_mat_ref(&cal_probs, "cal_probs")?;
    let labels = validate_nonneg_usize_sexp(cal_labels, "cal_labels")?;
    let tp = real_matrix_as_mat_ref(&test_probs, "test_probs")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let lreg = validate_scalar_f64(lambda_reg, "lambda_reg")?;
    let kreg = validate_nonneg_usize(k_reg, "k_reg")?;
    let mut rng_storage = match seed {
        Some(s) => Some(SoRng::seed(validate_seed(s)?)),
        None => {
            if randomized {
                Some(SoRng::seed(42))
            } else {
                None
            }
        }
    };
    let rng_arg = if randomized {
        rng_storage.as_mut()
    } else {
        None
    };
    let res = raps_prediction_sets(
        cp,
        &labels,
        tp,
        a,
        lreg,
        kreg,
        randomized,
        disallow_zero_sets,
        rng_arg,
    )
    .map_err(so_err)?;
    aps_result_to_r(res)
}

#[savvy]
fn rs_stats_mondrian_conformal_regression(
    cal_y: RealSexp,
    cal_pred: RealSexp,
    cal_groups: Sexp,
    test_pred: RealSexp,
    test_groups: Sexp,
    alpha: f64,
    allow_unseen_groups: bool,
) -> savvy::Result<Sexp> {
    let cy = validate_finite_real_slice("cal_y", cal_y.as_slice())?;
    let cp = validate_finite_real_slice("cal_pred", cal_pred.as_slice())?;
    let cg = validate_nonneg_usize_sexp(cal_groups, "cal_groups")?;
    let tp = validate_finite_real_slice("test_pred", test_pred.as_slice())?;
    let tg = validate_nonneg_usize_sexp(test_groups, "test_groups")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = mondrian_conformal_regression(cy, cp, &cg, tp, &tg, a, allow_unseen_groups)
        .map_err(so_err)?;
    let width = res.intervals.mean_width();
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "lower",
        OwnedRealSexp::try_from_slice(&res.intervals.lower)?,
    )?;
    out.set_name_and_value(
        1,
        "upper",
        OwnedRealSexp::try_from_slice(&res.intervals.upper)?,
    )?;
    match res.intervals.quantile {
        Some(q) => out.set_name_and_value(2, "quantile", OwnedRealSexp::try_from_scalar(q)?)?,
        None => out.set_name_and_value(2, "quantile", NullSexp)?,
    }
    out.set_name_and_value(
        3,
        "alpha",
        OwnedRealSexp::try_from_scalar(res.intervals.alpha)?,
    )?;
    out.set_name_and_value(4, "mean_width", OwnedRealSexp::try_from_scalar(width)?)?;
    out.set_name_and_value(
        5,
        "group_quantiles",
        group_quantiles_to_r(&res.group_quantiles)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_mondrian_aps(
    cal_probs: RealSexp,
    cal_labels: Sexp,
    cal_groups: Sexp,
    test_probs: RealSexp,
    test_groups: Sexp,
    alpha: f64,
    randomized: bool,
    allow_unseen_groups: bool,
    seed: Option<i32>,
) -> savvy::Result<Sexp> {
    let cp = real_matrix_as_mat_ref(&cal_probs, "cal_probs")?;
    let labels = validate_nonneg_usize_sexp(cal_labels, "cal_labels")?;
    let cg = validate_nonneg_usize_sexp(cal_groups, "cal_groups")?;
    let tp = real_matrix_as_mat_ref(&test_probs, "test_probs")?;
    let tg = validate_nonneg_usize_sexp(test_groups, "test_groups")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let mut rng_storage = match seed {
        Some(s) => Some(SoRng::seed(validate_seed(s)?)),
        None => {
            if randomized {
                Some(SoRng::seed(42))
            } else {
                None
            }
        }
    };
    let rng_arg = if randomized {
        rng_storage.as_mut()
    } else {
        None
    };
    let res = mondrian_aps(
        cp,
        &labels,
        &cg,
        tp,
        &tg,
        a,
        randomized,
        allow_unseen_groups,
        rng_arg,
    )
    .map_err(so_err)?;
    let mean_size = res.aps.mean_set_size();
    let mut sets_list = OwnedListSexp::new(res.aps.sets.len(), false)?;
    for (idx, set) in res.aps.sets.iter().enumerate() {
        let ints: Vec<i32> = set.iter().map(|&c| usize_to_i32(c)).collect();
        sets_list.set_value(idx, OwnedIntegerSexp::try_from_slice(&ints)?)?;
    }
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "sets", sets_list)?;
    out.set_name_and_value(
        1,
        "quantile",
        OwnedRealSexp::try_from_scalar(res.aps.quantile)?,
    )?;
    out.set_name_and_value(2, "alpha", OwnedRealSexp::try_from_scalar(res.aps.alpha)?)?;
    out.set_name_and_value(3, "randomized", scalar_bool(res.aps.randomized)?)?;
    out.set_name_and_value(
        4,
        "mean_set_size",
        OwnedRealSexp::try_from_scalar(mean_size)?,
    )?;
    out.set_name_and_value(
        5,
        "group_quantiles",
        group_quantiles_to_r(&res.group_quantiles)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_weighted_conformal_regression(
    cal_y: RealSexp,
    cal_pred: RealSexp,
    cal_weights: RealSexp,
    test_pred: RealSexp,
    test_weights: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let cy = validate_finite_real_slice("cal_y", cal_y.as_slice())?;
    let cp = validate_finite_real_slice("cal_pred", cal_pred.as_slice())?;
    let cw = validate_finite_real_slice("cal_weights", cal_weights.as_slice())?;
    let tp = validate_finite_real_slice("test_pred", test_pred.as_slice())?;
    let tw = validate_finite_real_slice("test_weights", test_weights.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = weighted_conformal_regression(cy, cp, cw, tp, tw, a).map_err(so_err)?;
    conformal_intervals_to_r(res)
}

#[savvy]
fn rs_stats_enbpi_intervals(
    y_train: RealSexp,
    in_bag_counts: RealSexp,
    boot_train_preds: RealSexp,
    boot_test_preds: RealSexp,
    alpha: f64,
    aggregation: &str,
    symmetric: bool,
    stride: i32,
    y_test: Option<RealSexp>,
    window_size: Option<i32>,
) -> savvy::Result<Sexp> {
    let yt = validate_finite_real_slice("y_train", y_train.as_slice())?;
    let ibc = real_matrix_as_mat_ref(&in_bag_counts, "in_bag_counts")?;
    let btr = real_matrix_as_mat_ref(&boot_train_preds, "boot_train_preds")?;
    let bte = real_matrix_as_mat_ref(&boot_test_preds, "boot_test_preds")?;
    let yte = match &y_test {
        Some(v) => Some(validate_finite_real_slice("y_test", v.as_slice())?),
        None => None,
    };
    let a = validate_scalar_f64(alpha, "alpha")?;
    let agg = parse_ensemble_aggregation(aggregation)?;
    let ws = opt_positive_usize(window_size, "window_size")?;
    let st = validate_positive_usize(stride, "stride")?;
    let res = enbpi_intervals(yt, ibc, btr, bte, yte, a, agg, symmetric, ws, st).map_err(so_err)?;
    conformal_intervals_to_r(res)
}

#[savvy]
fn rs_stats_aci_conformal(
    cal_scores: RealSexp,
    test_preds: RealSexp,
    test_y: RealSexp,
    alpha: f64,
    method: &str,
    gamma: f64,
    gammas: Option<RealSexp>,
    window_size: Option<i32>,
) -> savvy::Result<Sexp> {
    let cs = validate_finite_real_slice("cal_scores", cal_scores.as_slice())?;
    let tp = validate_finite_real_slice("test_preds", test_preds.as_slice())?;
    let ty = validate_finite_real_slice("test_y", test_y.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let m = parse_aci_method(method, gamma, gammas)?;
    let ws = opt_positive_usize(window_size, "window_size")?;
    let res = aci_conformal(cs, tp, ty, a, m, ws).map_err(so_err)?;
    let width = res.intervals.mean_width();
    let errs: Vec<i32> = res.errors.iter().map(|&e| i32::from(e)).collect();

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "lower",
        OwnedRealSexp::try_from_slice(&res.intervals.lower)?,
    )?;
    out.set_name_and_value(
        1,
        "upper",
        OwnedRealSexp::try_from_slice(&res.intervals.upper)?,
    )?;
    match res.intervals.quantile {
        Some(q) => out.set_name_and_value(2, "quantile", OwnedRealSexp::try_from_scalar(q)?)?,
        None => out.set_name_and_value(2, "quantile", NullSexp)?,
    }
    out.set_name_and_value(
        3,
        "alpha",
        OwnedRealSexp::try_from_scalar(res.intervals.alpha)?,
    )?;
    out.set_name_and_value(4, "mean_width", OwnedRealSexp::try_from_scalar(width)?)?;
    out.set_name_and_value(
        5,
        "alpha_trajectory",
        OwnedRealSexp::try_from_slice(&res.alpha_trajectory)?,
    )?;
    out.set_name_and_value(6, "errors", OwnedIntegerSexp::try_from_slice(&errs)?)?;
    out.set_name_and_value(
        7,
        "empirical_miscoverage",
        OwnedRealSexp::try_from_scalar(res.empirical_miscoverage)?,
    )?;
    Ok(out.into())
}

#[savvy]
struct ConformalPredictiveSystemHandle {
    inner: CpsResult,
}

#[savvy]
impl ConformalPredictiveSystemHandle {
    fn fit(
        cal_y: RealSexp,
        cal_pred: RealSexp,
        test_pred: RealSexp,
        cal_scales: Option<RealSexp>,
        test_scales: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let cy = validate_finite_real_slice("cal_y", cal_y.as_slice())?;
        let cp = validate_finite_real_slice("cal_pred", cal_pred.as_slice())?;
        let tp = validate_finite_real_slice("test_pred", test_pred.as_slice())?;
        let cs = match &cal_scales {
            Some(v) => Some(validate_finite_real_slice("cal_scales", v.as_slice())?),
            None => None,
        };
        let ts = match &test_scales {
            Some(v) => Some(validate_finite_real_slice("test_scales", v.as_slice())?),
            None => None,
        };
        let inner = conformal_predictive_system(cy, cp, cs, tp, ts).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn len(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.len()))?.into())
    }

    fn sorted_residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.inner.sorted_residuals)?.into())
    }

    fn test_preds(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.inner.test_preds)?.into())
    }

    fn test_scales(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.inner.test_scales)?.into())
    }

    fn cdf_bounds(&self, test_idx: i32, y: f64) -> savvy::Result<Sexp> {
        let idx = validate_positive_usize(test_idx, "test_idx")? - 1;
        let yv = validate_scalar_f64(y, "y")?;
        let (lo, hi) = self.inner.cdf_bounds(idx, yv).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "lower", OwnedRealSexp::try_from_scalar(lo)?)?;
        out.set_name_and_value(1, "upper", OwnedRealSexp::try_from_scalar(hi)?)?;
        Ok(out.into())
    }

    fn cdf(&self, test_idx: i32, y: f64, tau: f64) -> savvy::Result<Sexp> {
        let idx = validate_positive_usize(test_idx, "test_idx")? - 1;
        let yv = validate_scalar_f64(y, "y")?;
        let tv = validate_scalar_f64(tau, "tau")?;
        let val = self.inner.cdf(idx, yv, tv).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(val)?.into())
    }

    fn cdf_randomized(&self, test_idx: i32, y: f64, seed: i32) -> savvy::Result<Sexp> {
        let idx = validate_positive_usize(test_idx, "test_idx")? - 1;
        let yv = validate_scalar_f64(y, "y")?;
        let mut rng = SoRng::seed(validate_seed(seed)?);
        let val = self
            .inner
            .cdf_randomized(idx, yv, &mut rng)
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(val)?.into())
    }

    fn quantile(&self, test_idx: i32, p: f64) -> savvy::Result<Sexp> {
        let idx = validate_positive_usize(test_idx, "test_idx")? - 1;
        let pv = validate_scalar_f64(p, "p")?;
        let val = self.inner.quantile(idx, pv).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(val)?.into())
    }

    fn interval(&self, test_idx: i32, alpha: f64) -> savvy::Result<Sexp> {
        let idx = validate_positive_usize(test_idx, "test_idx")? - 1;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let (lo, hi) = self.inner.interval(idx, a).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "lower", OwnedRealSexp::try_from_scalar(lo)?)?;
        out.set_name_and_value(1, "upper", OwnedRealSexp::try_from_scalar(hi)?)?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_stats_rcps_threshold(
    losses: RealSexp,
    lambdas: RealSexp,
    alpha: f64,
    delta: f64,
    bound: &str,
) -> savvy::Result<Sexp> {
    let lmat = real_matrix_as_mat_ref(&losses, "losses")?;
    let lams = validate_finite_real_slice("lambdas", lambdas.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let d = validate_scalar_f64(delta, "delta")?;
    let rb = parse_rcps_bound(bound)?;
    let res = rcps_threshold(lmat, lams, a, d, rb).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    match res.lambda_hat {
        Some(v) => out.set_name_and_value(0, "lambda_hat", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(0, "lambda_hat", NullSexp)?,
    }
    match res.selected_index {
        Some(idx) => out.set_name_and_value(
            1,
            "selected_index",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(idx + 1))?,
        )?,
        None => out.set_name_and_value(1, "selected_index", NullSexp)?,
    }
    out.set_name_and_value(
        2,
        "empirical_risks",
        OwnedRealSexp::try_from_slice(&res.empirical_risks)?,
    )?;
    out.set_name_and_value(
        3,
        "upper_confidence_bounds",
        OwnedRealSexp::try_from_slice(&res.upper_confidence_bounds)?,
    )?;
    out.set_name_and_value(4, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(5, "delta", OwnedRealSexp::try_from_scalar(res.delta)?)?;
    out.set_name_and_value(
        6,
        "bound",
        OwnedStringSexp::try_from_scalar(rcps_bound_str(res.bound))?,
    )?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 14: Track 3 QMC, Sobol Sensitivity & Low-Discrepancy Generators
// ---------------------------------------------------------------------------

#[savvy]
struct SobolSequenceHandle {
    inner: SobolSequence,
}

#[savvy]
impl SobolSequenceHandle {
    fn new(dim: i32, scramble: &str, seed: i32) -> savvy::Result<Self> {
        let d = validate_positive_usize(dim, "dim")?;
        let s = validate_seed(seed)?;
        let sc = parse_sobol_scramble(scramble, s)?;
        let inner = SobolSequence::new(d, sc).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.dim()))?.into())
    }

    fn index(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.index()))?.into())
    }

    fn reset(&mut self) -> savvy::Result<()> {
        self.inner.reset();
        Ok(())
    }

    fn fast_forward(&mut self, n: i32) -> savvy::Result<()> {
        let nv = validate_nonneg_usize(n, "n")? as u64;
        self.inner.fast_forward(nv);
        Ok(())
    }

    fn next_point(&mut self) -> savvy::Result<Sexp> {
        let pt = self.inner.next_point();
        Ok(OwnedRealSexp::try_from_slice(&pt)?.into())
    }

    fn generate(&mut self, n: i32) -> savvy::Result<Sexp> {
        let nv = validate_positive_usize(n, "n")?;
        let mat = self.inner.generate(nv);
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn generate_pow2(&mut self, m: i32) -> savvy::Result<Sexp> {
        let mv = validate_nonneg_u32(m, "m")?;
        let mat = self.inner.generate_pow2(mv).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }
}

#[savvy]
struct HaltonSequenceHandle {
    inner: HaltonSequence,
}

#[savvy]
impl HaltonSequenceHandle {
    fn new(dim: i32, scramble: &str, seed: i32) -> savvy::Result<Self> {
        let d = validate_positive_usize(dim, "dim")?;
        let s = validate_seed(seed)?;
        let sc = parse_halton_scramble(scramble, s)?;
        let inner = HaltonSequence::new(d, sc).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.dim()))?.into())
    }

    fn index(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.index()))?.into())
    }

    fn reset(&mut self) -> savvy::Result<()> {
        self.inner.reset();
        Ok(())
    }

    fn fast_forward(&mut self, n: i32) -> savvy::Result<()> {
        let nv = validate_nonneg_usize(n, "n")? as u64;
        self.inner.fast_forward(nv);
        Ok(())
    }

    fn next_point(&mut self) -> savvy::Result<Sexp> {
        let pt = self.inner.next_point();
        Ok(OwnedRealSexp::try_from_slice(&pt)?.into())
    }

    fn generate(&mut self, n: i32) -> savvy::Result<Sexp> {
        let nv = validate_positive_usize(n, "n")?;
        let mat = self.inner.generate(nv);
        mat_to_r_matrix(mat.as_ref(), None, None)
    }
}

#[savvy]
struct LatinHypercubeHandle {
    inner: LatinHypercube,
}

#[savvy]
impl LatinHypercubeHandle {
    fn new(dim: i32, mode: &str, iterations: i32, seed: i32) -> savvy::Result<Self> {
        let d = validate_positive_usize(dim, "dim")?;
        let iters = validate_positive_usize(iterations, "iterations")?;
        let s = validate_seed(seed)?;
        let m = parse_lhs_mode(mode, iters)?;
        let inner = LatinHypercube::new(d, m, s).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.dim()))?.into())
    }

    fn generate(&mut self, n: i32) -> savvy::Result<Sexp> {
        let nv = validate_positive_usize(n, "n")?;
        let mat = self.inner.generate(nv).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }
}

#[savvy]
fn rs_stats_qmc_scale(points: RealSexp, lower: RealSexp, upper: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&points, "points")?;
    let lo = validate_finite_real_slice("lower", lower.as_slice())?;
    let hi = validate_finite_real_slice("upper", upper.as_slice())?;
    let scaled = qmc_scale(mat, lo, hi).map_err(so_err)?;
    mat_to_r_matrix(scaled.as_ref(), None, None)
}

#[savvy]
fn rs_stats_centered_discrepancy(points: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&points, "points")?;
    let val = centered_discrepancy(mat).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_qmc_integrate(
    func: FunctionSexp,
    lower: RealSexp,
    upper: RealSexp,
    n_points_pow2: i32,
    n_replicates: i32,
    alpha: f64,
    seed: i32,
) -> savvy::Result<Sexp> {
    let lo = validate_finite_real_slice("lower", lower.as_slice())?;
    let hi = validate_finite_real_slice("upper", upper.as_slice())?;
    let pow2 = validate_nonneg_u32(n_points_pow2, "n_points_pow2")?;
    let nrep = validate_positive_usize(n_replicates, "n_replicates")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let s = validate_seed(seed)?;

    // Pass 1: validate arguments and collect deterministic evaluation coordinates.
    let collected: Mutex<Vec<Vec<f64>>> = Mutex::new(Vec::new());
    let _ = qmc_integrate(
        |pt| {
            if let Ok(mut guard) = collected.lock() {
                guard.push(pt.to_vec());
            }
            0.0
        },
        lo,
        hi,
        pow2,
        nrep,
        a,
        s,
    )
    .map_err(so_err)?;

    // Evaluate R callback strictly on the single-threaded R main thread.
    let pts = collected
        .into_inner()
        .map_err(|_| savvy::Error::new("failed to collect QMC evaluation points"))?;
    let mut cache: HashMap<Vec<u64>, f64> = HashMap::with_capacity(pts.len());
    for pt in &pts {
        let key = pt_bits_key(pt);
        if let std::collections::hash_map::Entry::Vacant(slot) = cache.entry(key) {
            let val = eval_r_qmc_scalar(&func, pt)?;
            slot.insert(val);
        }
    }

    // Pass 2: run exact parallel randomized QMC integration against the Sync cache.
    let res = qmc_integrate(
        |pt| {
            let key = pt_bits_key(pt);
            cache.get(&key).copied().unwrap_or(f64::NAN)
        },
        lo,
        hi,
        pow2,
        nrep,
        a,
        s,
    )
    .map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "estimate", OwnedRealSexp::try_from_scalar(res.estimate)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(2, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(
        3,
        "replicates",
        OwnedRealSexp::try_from_slice(&res.replicates)?,
    )?;
    out.set_name_and_value(
        4,
        "n_points",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_points))?,
    )?;
    out.set_name_and_value(
        5,
        "n_replicates",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_replicates))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_sobol_sensitivity_indices(
    func: FunctionSexp,
    lower: RealSexp,
    upper: RealSexp,
    n_base_pow2: i32,
    n_boot: i32,
    alpha: f64,
    seed: i32,
) -> savvy::Result<Sexp> {
    let lo = validate_finite_real_slice("lower", lower.as_slice())?;
    let hi = validate_finite_real_slice("upper", upper.as_slice())?;
    let pow2 = validate_nonneg_u32(n_base_pow2, "n_base_pow2")?;
    let nb = validate_nonneg_usize(n_boot, "n_boot")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let s = validate_seed(seed)?;

    // Pass 1: validate inputs and collect all Saltelli design points deterministically.
    let collected: Mutex<Vec<Vec<f64>>> = Mutex::new(Vec::new());
    let dry_res = sobol_sensitivity_indices(
        |pt| {
            if let Ok(mut guard) = collected.lock() {
                guard.push(pt.to_vec());
            }
            0.0
        },
        lo,
        hi,
        pow2,
        0,
        a,
        s,
    );
    let pts = collected
        .into_inner()
        .map_err(|_| savvy::Error::new("failed to collect Sobol sensitivity design points"))?;
    if pts.is_empty() {
        dry_res.map_err(so_err)?;
    }

    // Evaluate R model strictly on the single-threaded R main thread.
    let mut cache: HashMap<Vec<u64>, f64> = HashMap::with_capacity(pts.len());
    for pt in &pts {
        let key = pt_bits_key(pt);
        if let std::collections::hash_map::Entry::Vacant(slot) = cache.entry(key) {
            let val = eval_r_qmc_scalar(&func, pt)?;
            slot.insert(val);
        }
    }

    // Pass 2: compute Saltelli/Jansen Sobol indices & bootstrap CIs against the Sync cache.
    let res = sobol_sensitivity_indices(
        |pt| {
            let key = pt_bits_key(pt);
            cache.get(&key).copied().unwrap_or(f64::NAN)
        },
        lo,
        hi,
        pow2,
        nb,
        a,
        s,
    )
    .map_err(so_err)?;

    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "first_order",
        OwnedRealSexp::try_from_slice(&res.first_order)?,
    )?;
    out.set_name_and_value(
        1,
        "total_order",
        OwnedRealSexp::try_from_slice(&res.total_order)?,
    )?;
    out.set_name_and_value(
        2,
        "first_order_se_analytical",
        OwnedRealSexp::try_from_slice(&res.first_order_se_analytical)?,
    )?;
    out.set_name_and_value(
        3,
        "total_order_se_analytical",
        OwnedRealSexp::try_from_slice(&res.total_order_se_analytical)?,
    )?;
    match &res.first_order_se_boot {
        Some(v) => {
            out.set_name_and_value(4, "first_order_se_boot", OwnedRealSexp::try_from_slice(v)?)?
        }
        None => out.set_name_and_value(4, "first_order_se_boot", NullSexp)?,
    }
    match &res.total_order_se_boot {
        Some(v) => {
            out.set_name_and_value(5, "total_order_se_boot", OwnedRealSexp::try_from_slice(v)?)?
        }
        None => out.set_name_and_value(5, "total_order_se_boot", NullSexp)?,
    }
    out.set_name_and_value(
        6,
        "first_order_ci",
        conf_ints_to_r_matrix(&res.first_order_ci, None)?,
    )?;
    out.set_name_and_value(
        7,
        "total_order_ci",
        conf_ints_to_r_matrix(&res.total_order_ci, None)?,
    )?;
    out.set_name_and_value(
        8,
        "output_variance",
        OwnedRealSexp::try_from_scalar(res.output_variance)?,
    )?;
    out.set_name_and_value(
        9,
        "n_base",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_base))?,
    )?;
    out.set_name_and_value(
        10,
        "n_evals",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_evals))?,
    )?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 15: Track 3 MICE Multiple Imputation (`MiceEngine`)
// ---------------------------------------------------------------------------

#[savvy]
struct MiceResultHandle {
    inner: MiceResult,
}

#[savvy]
impl MiceResultHandle {
    fn fit(
        x: RealSexp,
        m: i32,
        max_iter: i32,
        seed: i32,
        method: &str,
        pmm_donors: i32,
        pmm_match_type: &str,
        rf_n_trees: i32,
        rf_min_leaf: i32,
        visit_sequence: &str,
        column_method_cols: Option<Sexp>,
        column_method_names: Option<StringSexp>,
        predictor_matrix: Option<RealSexp>,
        custom_visit_order: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let mat = extract_matrix_for_policy(&x, "x", MissingPolicy::Propagate)?;
        let xr = mat.as_mat_ref();
        let mv = validate_positive_usize(m, "m")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let sv = validate_seed(seed)?;
        let donors = validate_positive_usize(pmm_donors, "pmm_donors")?;
        let mt = parse_pmm_match_type(pmm_match_type)?;
        let ntrees = validate_positive_usize(rf_n_trees, "rf_n_trees")?;
        let min_leaf = validate_positive_usize(rf_min_leaf, "rf_min_leaf")?;
        let default_m = parse_mice_method(method, donors, mt, ntrees, min_leaf)?;
        let vs = parse_visit_sequence(visit_sequence, custom_visit_order)?;

        let mut builder = MiceConfig::builder()
            .with_m(mv)
            .with_max_iter(mi)
            .with_seed(sv)
            .with_default_method(default_m)
            .with_visit_sequence(vs);

        if let (Some(cols_sexp), Some(names_sexp)) = (column_method_cols, column_method_names) {
            let cols = validate_nonneg_usize_sexp(cols_sexp, "column_method_cols")?;
            let names: Vec<&str> = names_sexp.iter().collect();
            if cols.len() != names.len() {
                return Err(savvy::Error::new(format!(
                    "`column_method_cols` length ({}) must match `column_method_names` length ({})",
                    cols.len(),
                    names.len()
                )));
            }
            for (col, m_name) in cols.into_iter().zip(names) {
                let cm = parse_mice_method(m_name, donors, mt, ntrees, min_leaf)?;
                builder = builder.with_column_method(col, cm);
            }
        }

        if let Some(pm_sexp) = predictor_matrix {
            let pm_ref = real_matrix_as_mat_ref(&pm_sexp, "predictor_matrix")?;
            let mut pm = Vec::with_capacity(pm_ref.nrows());
            for i in 0..pm_ref.nrows() {
                let mut row = Vec::with_capacity(pm_ref.ncols());
                for j in 0..pm_ref.ncols() {
                    row.push(pm_ref[(i, j)] != 0.0);
                }
                pm.push(row);
            }
            builder = builder.with_predictor_matrix(pm);
        }

        let cfg = builder.build().map_err(so_err)?;
        let inner = MiceEngine::fit(xr, &cfg).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn imputed_datasets(&self) -> savvy::Result<Sexp> {
        let mut list = OwnedListSexp::new(self.inner.imputed_datasets.len(), false)?;
        for (idx, ds) in self.inner.imputed_datasets.iter().enumerate() {
            list.set_value(idx, mat_to_r_matrix(ds.as_ref(), None, None)?)?;
        }
        Ok(list.into())
    }

    fn missing_counts(&self) -> savvy::Result<Sexp> {
        let counts: Vec<i32> = self
            .inner
            .missing_counts
            .iter()
            .map(|&c| usize_to_i32(c))
            .collect();
        Ok(OwnedIntegerSexp::try_from_slice(&counts)?.into())
    }

    fn trace(&self) -> savvy::Result<Sexp> {
        let convert_chains = |chains: &[Vec<Vec<Option<f64>>>]| -> savvy::Result<Sexp> {
            let mut chain_list = OwnedListSexp::new(chains.len(), false)?;
            for (c_idx, chain) in chains.iter().enumerate() {
                let n_iter = chain.len();
                let n_cols = chain.first().map_or(0, Vec::len);
                let mat = Mat::from_fn(n_iter, n_cols, |r, c| {
                    chain[r].get(c).copied().flatten().unwrap_or(f64::NAN)
                });
                chain_list.set_value(c_idx, mat_to_r_matrix(mat.as_ref(), None, None)?)?;
            }
            Ok(chain_list.into())
        };
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(
            0,
            "chain_means",
            convert_chains(&self.inner.trace.chain_means)?,
        )?;
        out.set_name_and_value(1, "chain_sds", convert_chains(&self.inner.trace.chain_sds)?)?;
        Ok(out.into())
    }

    fn meta(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "n_cols",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_cols))?,
        )?;
        out.set_name_and_value(
            2,
            "m",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.m))?,
        )?;
        out.set_name_and_value(
            3,
            "max_iter",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.max_iter))?,
        )?;
        out.set_name_and_value(
            4,
            "seed",
            OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.seed))?,
        )?;
        Ok(out.into())
    }

    fn impute_new_data(&self, x_new: RealSexp, seed: i32) -> savvy::Result<Sexp> {
        let mat = extract_matrix_for_policy(&x_new, "x_new", MissingPolicy::Propagate)?;
        let xr = mat.as_mat_ref();
        let sv = validate_seed(seed)?;
        let imputed = self.inner.impute_new_data(xr, sv).map_err(so_err)?;
        let mut list = OwnedListSexp::new(imputed.len(), false)?;
        for (idx, ds) in imputed.iter().enumerate() {
            list.set_value(idx, mat_to_r_matrix(ds.as_ref(), None, None)?)?;
        }
        Ok(list.into())
    }
}

// ---------------------------------------------------------------------------
// Group 16: Track 3 Streaming Online Statistics (5 flagship structs)
// ---------------------------------------------------------------------------

#[savvy]
struct OnlineMeanVarHandle {
    inner: OnlineMeanVar,
}

#[savvy]
impl OnlineMeanVarHandle {
    fn new() -> savvy::Result<Self> {
        Ok(Self {
            inner: OnlineMeanVar::new(),
        })
    }

    fn fit_one(&mut self, obs: f64) -> savvy::Result<()> {
        let v = validate_scalar_f64(obs, "obs")?;
        self.inner.fit_one(v).map_err(so_err)
    }

    fn fit_slice(&mut self, batch: RealSexp) -> savvy::Result<()> {
        let xs = validate_finite_real_slice("batch", batch.as_slice())?;
        self.inner.fit_slice(xs).map_err(so_err)
    }

    fn merge(&mut self, other: &OnlineMeanVarHandle) -> savvy::Result<()> {
        self.inner.merge(&other.inner).map_err(so_err)
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.n_obs()))?.into())
    }

    fn mean(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.mean().map_err(so_err)?)?.into())
    }

    fn variance(&self, ddof: i32) -> savvy::Result<Sexp> {
        let d = validate_nonneg_usize(ddof, "ddof")?;
        Ok(OwnedRealSexp::try_from_scalar(self.inner.variance(d).map_err(so_err)?)?.into())
    }

    fn std_dev(&self, ddof: i32) -> savvy::Result<Sexp> {
        let d = validate_nonneg_usize(ddof, "ddof")?;
        Ok(OwnedRealSexp::try_from_scalar(self.inner.std_dev(d).map_err(so_err)?)?.into())
    }

    fn skewness(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.skewness().map_err(so_err)?)?.into())
    }

    fn excess_kurtosis(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.excess_kurtosis().map_err(so_err)?)?.into())
    }

    fn min(&self) -> savvy::Result<Sexp> {
        match self.inner.min() {
            Some(v) => Ok(OwnedRealSexp::try_from_scalar(v)?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn max(&self) -> savvy::Result<Sexp> {
        match self.inner.max() {
            Some(v) => Ok(OwnedRealSexp::try_from_scalar(v)?.into()),
            None => Ok(NullSexp.into()),
        }
    }

    fn sum_sq_dev(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.sum_sq_dev())?.into())
    }

    fn sum_sq_uncentered(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.sum_sq_uncentered())?.into())
    }
}

#[savvy]
struct OnlineCovHandle {
    inner: OnlineCov,
}

#[savvy]
impl OnlineCovHandle {
    fn new(dim: i32) -> savvy::Result<Self> {
        let d = validate_positive_usize(dim, "dim")?;
        let inner = OnlineCov::new(d).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.dim()))?.into())
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.n_obs()))?.into())
    }

    fn fit_one(&mut self, obs: RealSexp) -> savvy::Result<()> {
        let xs = validate_finite_real_slice("obs", obs.as_slice())?;
        self.inner.fit_one(xs).map_err(so_err)
    }

    fn fit_slice(&mut self, batch: RealSexp) -> savvy::Result<()> {
        let mat = real_matrix_as_mat_ref(&batch, "batch")?;
        self.inner.fit_slice(mat).map_err(so_err)
    }

    fn merge(&mut self, other: &OnlineCovHandle) -> savvy::Result<()> {
        self.inner.merge(&other.inner).map_err(so_err)
    }

    fn mean(&self) -> savvy::Result<Sexp> {
        let m = self.inner.mean().map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(m)?.into())
    }

    fn cov(&self, ddof: i32) -> savvy::Result<Sexp> {
        let d = validate_nonneg_usize(ddof, "ddof")?;
        let mat = self.inner.cov(d).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn corr(&self) -> savvy::Result<Sexp> {
        let mat = self.inner.corr().map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }
}

#[savvy]
struct P2QuantileHandle {
    inner: P2Quantile,
}

#[savvy]
impl P2QuantileHandle {
    fn new(q: f64) -> savvy::Result<Self> {
        let qv = validate_scalar_f64(q, "q")?;
        let inner = P2Quantile::new(qv).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn target_q(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.target_q())?.into())
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.n_obs()))?.into())
    }

    fn fit_one(&mut self, obs: f64) -> savvy::Result<()> {
        let v = validate_scalar_f64(obs, "obs")?;
        self.inner.fit_one(v).map_err(so_err)
    }

    fn fit_slice(&mut self, batch: RealSexp) -> savvy::Result<()> {
        let xs = validate_finite_real_slice("batch", batch.as_slice())?;
        self.inner.fit_slice(xs).map_err(so_err)
    }

    fn merge(&mut self, other: &P2QuantileHandle) -> savvy::Result<()> {
        self.inner.merge(&other.inner).map_err(so_err)
    }

    fn quantile(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_scalar(self.inner.quantile().map_err(so_err)?)?.into())
    }
}

#[savvy]
struct OnlineQrHandle {
    inner: OnlineQr,
}

#[savvy]
impl OnlineQrHandle {
    fn new(ncols: i32) -> savvy::Result<Self> {
        let nc = validate_positive_usize(ncols, "ncols")?;
        let inner = OnlineQr::new(nc).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn ncols(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.ncols()))?.into())
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.n_obs()))?.into())
    }

    fn fit_one(&mut self, obs: RealSexp) -> savvy::Result<()> {
        let xs = validate_finite_real_slice("obs", obs.as_slice())?;
        self.inner.fit_one(xs).map_err(so_err)
    }

    fn fit_slice(&mut self, batch: RealSexp) -> savvy::Result<()> {
        let mat = real_matrix_as_mat_ref(&batch, "batch")?;
        self.inner.fit_slice(mat).map_err(so_err)
    }

    fn merge(&mut self, other: &OnlineQrHandle) -> savvy::Result<()> {
        self.inner.merge(&other.inner).map_err(so_err)
    }

    fn flush(&mut self) -> savvy::Result<()> {
        self.inner.flush().map_err(so_err)
    }

    fn r_matrix(&self) -> savvy::Result<Sexp> {
        let r = self.inner.r_matrix().map_err(so_err)?;
        mat_to_r_matrix(r.as_ref(), None, None)
    }
}

#[savvy]
struct OnlineOlsHandle {
    inner: OnlineOls,
}

#[savvy]
impl OnlineOlsHandle {
    fn new(n_features: i32, fit_intercept: bool) -> savvy::Result<Self> {
        let nf = validate_positive_usize(n_features, "n_features")?;
        let inner = OnlineOls::new(nf, fit_intercept).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn n_features(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_features()))?.into())
    }

    fn fit_intercept(&self) -> savvy::Result<Sexp> {
        scalar_bool(self.inner.fit_intercept())
    }

    fn design_dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.design_dim()))?.into())
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(self.inner.n_obs()))?.into())
    }

    fn fit_one(&mut self, x: RealSexp, y: f64) -> savvy::Result<()> {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let yv = validate_scalar_f64(y, "y")?;
        self.inner.fit_one((xs, yv)).map_err(so_err)
    }

    fn fit_slice(&mut self, x: RealSexp, y: RealSexp) -> savvy::Result<()> {
        let xm = real_matrix_as_mat_ref(&x, "x")?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        self.inner.fit_slice((xm, ys)).map_err(so_err)
    }

    fn merge(&mut self, other: &OnlineOlsHandle) -> savvy::Result<()> {
        self.inner.merge(&other.inner).map_err(so_err)
    }

    fn solve(&self, alpha: f64, names: Option<StringSexp>) -> savvy::Result<Sexp> {
        let a = validate_scalar_f64(alpha, "alpha")?;
        let name_vec = opt_string_vec(names);
        let res = self.inner.solve(a, name_vec.as_deref()).map_err(so_err)?;

        let mut out = OwnedListSexp::new(15, true)?;
        out.set_name_and_value(0, "names", OwnedStringSexp::try_from_slice(&res.names)?)?;
        out.set_name_and_value(
            1,
            "coefficients",
            OwnedRealSexp::try_from_slice(&res.coefficients)?,
        )?;
        out.set_name_and_value(
            2,
            "std_errors",
            OwnedRealSexp::try_from_slice(&res.std_errors)?,
        )?;
        out.set_name_and_value(3, "t_stats", OwnedRealSexp::try_from_slice(&res.t_stats)?)?;
        out.set_name_and_value(4, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
        out.set_name_and_value(
            5,
            "conf_ints",
            conf_ints_to_r_matrix(&res.conf_ints, Some(&res.names))?,
        )?;
        out.set_name_and_value(
            6,
            "vcov",
            mat_to_r_matrix(res.vcov.as_ref(), Some(&res.names), Some(&res.names))?,
        )?;
        out.set_name_and_value(7, "rss", OwnedRealSexp::try_from_scalar(res.rss)?)?;
        out.set_name_and_value(
            8,
            "sigma_hat",
            OwnedRealSexp::try_from_scalar(res.sigma_hat)?,
        )?;
        out.set_name_and_value(
            9,
            "r_squared",
            OwnedRealSexp::try_from_scalar(res.r_squared)?,
        )?;
        out.set_name_and_value(
            10,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(res.adj_r_squared)?,
        )?;
        out.set_name_and_value(
            11,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(u64_to_i32_sat(res.n_obs))?,
        )?;
        out.set_name_and_value(
            12,
            "df_resid",
            OwnedRealSexp::try_from_scalar(res.df_resid)?,
        )?;
        out.set_name_and_value(13, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
        out.set_name_and_value(14, "fit_intercept", scalar_bool(res.fit_intercept)?)?;
        Ok(out.into())
    }
}

// ---------------------------------------------------------------------------
// Group 17: Track 3 Applied Statistics (27 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_barnard_exact_2x2(
    table: RealSexp,
    alternative: &str,
    statistic: &str,
) -> savvy::Result<Sexp> {
    let tab = extract_table_2x2_u64(&table, "table")?;
    let alt = parse_alternative(alternative)?;
    let st = parse_barnard_statistic(statistic)?;
    let res = barnard_exact_2x2(tab, alt, st).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "nuisance_param",
        OwnedRealSexp::try_from_scalar(res.nuisance_param)?,
    )?;
    out.set_name_and_value(
        3,
        "alternative",
        OwnedStringSexp::try_from_scalar(res.alternative.to_string())?,
    )?;
    out.set_name_and_value(
        4,
        "statistic_kind",
        OwnedStringSexp::try_from_scalar(barnard_stat_str(res.statistic_kind))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_boschloo_exact_2x2(table: RealSexp, alternative: &str) -> savvy::Result<Sexp> {
    let tab = extract_table_2x2_u64(&table, "table")?;
    let alt = parse_alternative(alternative)?;
    let res = boschloo_exact_2x2(tab, alt).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "fisher_p_value",
        OwnedRealSexp::try_from_scalar(res.fisher_p_value)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "nuisance_param",
        OwnedRealSexp::try_from_scalar(res.nuisance_param)?,
    )?;
    out.set_name_and_value(
        3,
        "alternative",
        OwnedStringSexp::try_from_scalar(res.alternative.to_string())?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_jonckheere_terpstra_test(groups: ListSexp, alternative: &str) -> savvy::Result<Sexp> {
    let gs = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = gs.iter().map(Vec::as_slice).collect();
    let alt = parse_alternative(alternative)?;
    let ht = jonckheere_terpstra_test(&refs, alt).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_page_trend_test(data: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&data, "data")?;
    let ht = page_trend_test(mat).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_tost_1samp(x: RealSexp, low: f64, high: f64) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lo = validate_scalar_f64(low, "low")?;
    let hi = validate_scalar_f64(high, "high")?;
    let res = tost_1samp(xs, lo, hi).map_err(so_err)?;
    tost_result_to_r(res)
}

#[savvy]
fn rs_stats_tost_paired(x: RealSexp, y: RealSexp, low: f64, high: f64) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let lo = validate_scalar_f64(low, "low")?;
    let hi = validate_scalar_f64(high, "high")?;
    let res = tost_paired(xs, ys, lo, hi).map_err(so_err)?;
    tost_result_to_r(res)
}

#[savvy]
fn rs_stats_tost_two_proportions(
    count1: f64,
    n1: f64,
    count2: f64,
    n2: f64,
    low: f64,
    high: f64,
) -> savvy::Result<Sexp> {
    let c1 = validate_nonneg_u64_f64(count1, "count1")?;
    let nv1 = validate_nonneg_u64_f64(n1, "n1")?;
    let c2 = validate_nonneg_u64_f64(count2, "count2")?;
    let nv2 = validate_nonneg_u64_f64(n2, "n2")?;
    let lo = validate_scalar_f64(low, "low")?;
    let hi = validate_scalar_f64(high, "high")?;
    let res = tost_two_proportions(c1, nv1, c2, nv2, lo, hi).map_err(so_err)?;
    tost_result_to_r(res)
}

#[savvy]
fn rs_stats_tost_correlation(r: f64, n: i32, low: f64, high: f64) -> savvy::Result<Sexp> {
    let rv = validate_scalar_f64(r, "r")?;
    let nv = validate_positive_usize(n, "n")?;
    let lo = validate_scalar_f64(low, "low")?;
    let hi = validate_scalar_f64(high, "high")?;
    let res = tost_correlation(rv, nv, lo, hi).map_err(so_err)?;
    tost_result_to_r(res)
}

#[savvy]
fn rs_stats_power_one_sample_mean(
    n: i32,
    d: f64,
    alpha: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let nv = validate_positive_usize(n, "n")?;
    let dv = validate_scalar_f64(d, "d")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let alt = parse_alternative(alternative)?;
    let val = power_one_sample_mean(nv, dv, a, alt).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_power_paired_mean(
    n: i32,
    d: f64,
    alpha: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let nv = validate_positive_usize(n, "n")?;
    let dv = validate_scalar_f64(d, "d")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let alt = parse_alternative(alternative)?;
    let val = power_paired_mean(nv, dv, a, alt).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_power_anova_oneway(
    k: i32,
    n_per_group: i32,
    f: f64,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let kv = validate_positive_usize(k, "k")?;
    let npg = validate_positive_usize(n_per_group, "n_per_group")?;
    let fv = validate_scalar_f64(f, "f")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let val = power_anova_oneway(kv, npg, fv, a).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_power_chi2_gof(n: i32, df: i32, w: f64, alpha: f64) -> savvy::Result<Sexp> {
    let nv = validate_positive_usize(n, "n")?;
    let dfv = validate_positive_usize(df, "df")?;
    let wv = validate_scalar_f64(w, "w")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let val = power_chi2_gof(nv, dfv, wv, a).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_power_correlation(
    n: i32,
    r: f64,
    alpha: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let nv = validate_positive_usize(n, "n")?;
    let rv = validate_scalar_f64(r, "r")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let alt = parse_alternative(alternative)?;
    let val = power_correlation(nv, rv, a, alt).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_sample_size_one_sample_mean(
    d: f64,
    alpha: f64,
    power: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let dv = validate_scalar_f64(d, "d")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let pw = validate_scalar_f64(power, "power")?;
    let alt = parse_alternative(alternative)?;
    let val = sample_size_one_sample_mean(dv, a, pw, alt).map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(val))?.into())
}

#[savvy]
fn rs_stats_sample_size_paired_mean(
    d: f64,
    alpha: f64,
    power: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let dv = validate_scalar_f64(d, "d")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let pw = validate_scalar_f64(power, "power")?;
    let alt = parse_alternative(alternative)?;
    let val = sample_size_paired_mean(dv, a, pw, alt).map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(val))?.into())
}

#[savvy]
fn rs_stats_sample_size_anova_oneway(
    k: i32,
    f: f64,
    alpha: f64,
    power: f64,
) -> savvy::Result<Sexp> {
    let kv = validate_positive_usize(k, "k")?;
    let fv = validate_scalar_f64(f, "f")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let pw = validate_scalar_f64(power, "power")?;
    let val = sample_size_anova_oneway(kv, fv, a, pw).map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(val))?.into())
}

#[savvy]
fn rs_stats_sample_size_chi2_gof(df: i32, w: f64, alpha: f64, power: f64) -> savvy::Result<Sexp> {
    let dfv = validate_positive_usize(df, "df")?;
    let wv = validate_scalar_f64(w, "w")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let pw = validate_scalar_f64(power, "power")?;
    let val = sample_size_chi2_gof(dfv, wv, a, pw).map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(val))?.into())
}

#[savvy]
fn rs_stats_sample_size_correlation(
    r: f64,
    alpha: f64,
    power: f64,
    alternative: &str,
) -> savvy::Result<Sexp> {
    let rv = validate_scalar_f64(r, "r")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let pw = validate_scalar_f64(power, "power")?;
    let alt = parse_alternative(alternative)?;
    let val = sample_size_correlation(rv, a, pw, alt).map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(val))?.into())
}

#[savvy]
fn rs_stats_icc(ratings: RealSexp, icc_type: &str, alpha: f64) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&ratings, "ratings")?;
    let it = parse_icc_type(icc_type)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = icc(mat, it, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "icc_type",
        OwnedStringSexp::try_from_scalar(icc_type_str(res.icc_type))?,
    )?;
    out.set_name_and_value(1, "icc", OwnedRealSexp::try_from_scalar(res.icc)?)?;
    out.set_name_and_value(2, "f_stat", OwnedRealSexp::try_from_scalar(res.f_stat)?)?;
    out.set_name_and_value(3, "df1", OwnedRealSexp::try_from_scalar(res.df1)?)?;
    out.set_name_and_value(4, "df2", OwnedRealSexp::try_from_scalar(res.df2)?)?;
    out.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(6, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(
        7,
        "n_subjects",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_subjects))?,
    )?;
    out.set_name_and_value(
        8,
        "n_raters",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_raters))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_cronbach_alpha(items: RealSexp, alpha: f64) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&items, "items")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = cronbach_alpha(mat, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(1, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(
        2,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        3,
        "n_items",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_items))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_krippendorff_alpha(data: RealSexp, scale: &str) -> savvy::Result<Sexp> {
    let mat = extract_matrix_for_policy(&data, "data", MissingPolicy::Propagate)?;
    let sc = parse_krippendorff_scale(scale)?;
    let res = krippendorff_alpha(mat.as_mat_ref(), sc).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        1,
        "observed_disagreement",
        OwnedRealSexp::try_from_scalar(res.observed_disagreement)?,
    )?;
    out.set_name_and_value(
        2,
        "expected_disagreement",
        OwnedRealSexp::try_from_scalar(res.expected_disagreement)?,
    )?;
    out.set_name_and_value(
        3,
        "n_pairable_units",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_pairable_units))?,
    )?;
    out.set_name_and_value(
        4,
        "n_pairable_values",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_pairable_values))?,
    )?;
    out.set_name_and_value(
        5,
        "scale",
        OwnedStringSexp::try_from_scalar(krippendorff_scale_str(res.scale))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_rm_anova(data: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&data, "data")?;
    let res = rm_anova(mat).map_err(so_err)?;

    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(0, "f_stat", OwnedRealSexp::try_from_scalar(res.f_stat)?)?;
    out.set_name_and_value(1, "df_num", OwnedRealSexp::try_from_scalar(res.df_num)?)?;
    out.set_name_and_value(2, "df_den", OwnedRealSexp::try_from_scalar(res.df_den)?)?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        4,
        "partial_eta_sq",
        OwnedRealSexp::try_from_scalar(res.partial_eta_sq)?,
    )?;
    out.set_name_and_value(
        5,
        "ss_treatment",
        OwnedRealSexp::try_from_scalar(res.ss_treatment)?,
    )?;
    out.set_name_and_value(
        6,
        "ss_subject",
        OwnedRealSexp::try_from_scalar(res.ss_subject)?,
    )?;
    out.set_name_and_value(7, "ss_error", OwnedRealSexp::try_from_scalar(res.ss_error)?)?;
    out.set_name_and_value(
        8,
        "ms_treatment",
        OwnedRealSexp::try_from_scalar(res.ms_treatment)?,
    )?;
    out.set_name_and_value(9, "ms_error", OwnedRealSexp::try_from_scalar(res.ms_error)?)?;
    match res.mauchly_w {
        Some(v) => out.set_name_and_value(10, "mauchly_w", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(10, "mauchly_w", NullSexp)?,
    }
    match res.mauchly_chi2 {
        Some(v) => {
            out.set_name_and_value(11, "mauchly_chi2", OwnedRealSexp::try_from_scalar(v)?)?
        }
        None => out.set_name_and_value(11, "mauchly_chi2", NullSexp)?,
    }
    match res.mauchly_df {
        Some(v) => out.set_name_and_value(12, "mauchly_df", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(12, "mauchly_df", NullSexp)?,
    }
    match res.mauchly_p_value {
        Some(v) => {
            out.set_name_and_value(13, "mauchly_p_value", OwnedRealSexp::try_from_scalar(v)?)?
        }
        None => out.set_name_and_value(13, "mauchly_p_value", NullSexp)?,
    }
    out.set_name_and_value(
        14,
        "epsilon_gg",
        OwnedRealSexp::try_from_scalar(res.epsilon_gg)?,
    )?;
    out.set_name_and_value(
        15,
        "p_value_gg",
        OwnedRealSexp::try_from_scalar(res.p_value_gg)?,
    )?;
    out.set_name_and_value(
        16,
        "epsilon_hf",
        OwnedRealSexp::try_from_scalar(res.epsilon_hf)?,
    )?;
    out.set_name_and_value(
        17,
        "p_value_hf",
        OwnedRealSexp::try_from_scalar(res.p_value_hf)?,
    )?;
    out.set_name_and_value(
        18,
        "n_subjects",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_subjects))?,
    )?;
    out.set_name_and_value(
        19,
        "n_conditions",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_conditions))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_oaxaca_blinder(
    x_a: RealSexp,
    y_a: RealSexp,
    x_b: RealSexp,
    y_b: RealSexp,
    fold: &str,
    reference: &str,
    vcov: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let xa = real_matrix_as_mat_ref(&x_a, "x_a")?;
    let ya = validate_finite_real_slice("y_a", y_a.as_slice())?;
    let xb = real_matrix_as_mat_ref(&x_b, "x_b")?;
    let yb = validate_finite_real_slice("y_b", y_b.as_slice())?;
    let fl = parse_oaxaca_fold(fold, reference)?;
    let vc = parse_oaxaca_vcov(vcov)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = oaxaca_blinder(xa, ya, xb, yb, fl, vc, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(16, true)?;
    out.set_name_and_value(0, "mean_a", OwnedRealSexp::try_from_scalar(res.mean_a)?)?;
    out.set_name_and_value(1, "mean_b", OwnedRealSexp::try_from_scalar(res.mean_b)?)?;
    out.set_name_and_value(
        2,
        "total_gap",
        OwnedRealSexp::try_from_scalar(res.total_gap)?,
    )?;
    out.set_name_and_value(3, "gap_se", OwnedRealSexp::try_from_scalar(res.gap_se)?)?;
    out.set_name_and_value(4, "explained", oaxaca_component_to_r(res.explained)?)?;
    out.set_name_and_value(5, "unexplained", oaxaca_component_to_r(res.unexplained)?)?;
    match res.interaction {
        Some(c) => out.set_name_and_value(6, "interaction", oaxaca_component_to_r(c)?)?,
        None => out.set_name_and_value(6, "interaction", NullSexp)?,
    }
    out.set_name_and_value(
        7,
        "detailed_explained",
        oaxaca_components_to_r(&res.detailed_explained)?,
    )?;
    out.set_name_and_value(
        8,
        "detailed_unexplained",
        oaxaca_components_to_r(&res.detailed_unexplained)?,
    )?;
    match &res.detailed_interaction {
        Some(v) => out.set_name_and_value(9, "detailed_interaction", oaxaca_components_to_r(v)?)?,
        None => out.set_name_and_value(9, "detailed_interaction", NullSexp)?,
    }
    out.set_name_and_value(10, "beta_a", OwnedRealSexp::try_from_slice(&res.beta_a)?)?;
    out.set_name_and_value(11, "beta_b", OwnedRealSexp::try_from_slice(&res.beta_b)?)?;
    out.set_name_and_value(
        12,
        "beta_ref",
        OwnedRealSexp::try_from_slice(&res.beta_ref)?,
    )?;
    out.set_name_and_value(
        13,
        "n_a",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_a))?,
    )?;
    out.set_name_and_value(
        14,
        "n_b",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_b))?,
    )?;
    out.set_name_and_value(15, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_circular_mean(angles: RealSexp) -> savvy::Result<Sexp> {
    let ang = validate_finite_real_slice("angles", angles.as_slice())?;
    let val = circular_mean(ang).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_circular_resultant_length(angles: RealSexp) -> savvy::Result<Sexp> {
    let ang = validate_finite_real_slice("angles", angles.as_slice())?;
    let val = circular_resultant_length(ang).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_rayleigh_test(angles: RealSexp) -> savvy::Result<Sexp> {
    let ang = validate_finite_real_slice("angles", angles.as_slice())?;
    let ht = rayleigh_test(ang).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_watson_williams_test(groups: ListSexp) -> savvy::Result<Sexp> {
    let gs = extract_groups_list(groups, "groups")?;
    let refs: Vec<&[f64]> = gs.iter().map(Vec::as_slice).collect();
    let ht = watson_williams_test(&refs).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

// ---------------------------------------------------------------------------
// Group 18: Track 4 ROC, Precision-Recall, DeLong & Reclassification (11 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_roc_curve(labels: Sexp, scores: RealSexp, direction: &str) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let sc = validate_finite_real_slice("scores", scores.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let res = roc_curve(&labs, sc, dir).map_err(so_err)?;

    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "thresholds",
        OwnedRealSexp::try_from_slice(&res.thresholds)?,
    )?;
    out.set_name_and_value(1, "tpr", OwnedRealSexp::try_from_slice(&res.tpr)?)?;
    out.set_name_and_value(2, "fpr", OwnedRealSexp::try_from_slice(&res.fpr)?)?;
    out.set_name_and_value(
        3,
        "specificity",
        OwnedRealSexp::try_from_slice(&res.specificity)?,
    )?;
    out.set_name_and_value(4, "ppv", OwnedRealSexp::try_from_slice(&res.ppv)?)?;
    out.set_name_and_value(5, "npv", OwnedRealSexp::try_from_slice(&res.npv)?)?;
    out.set_name_and_value(6, "auc", OwnedRealSexp::try_from_scalar(res.auc)?)?;
    out.set_name_and_value(
        7,
        "direction",
        OwnedStringSexp::try_from_scalar(roc_direction_str(res.direction))?,
    )?;
    out.set_name_and_value(
        8,
        "n_pos",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_pos))?,
    )?;
    out.set_name_and_value(
        9,
        "n_neg",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_neg))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_delong_roc_ci(
    labels: Sexp,
    scores: RealSexp,
    direction: &str,
    method: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let sc = validate_finite_real_slice("scores", scores.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let meth = parse_auc_ci_method(method)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = delong_roc_ci(&labs, sc, dir, meth, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "auc", OwnedRealSexp::try_from_scalar(res.auc)?)?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(2, "variance", OwnedRealSexp::try_from_scalar(res.variance)?)?;
    out.set_name_and_value(3, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(
        4,
        "method",
        OwnedStringSexp::try_from_scalar(auc_ci_method_str(res.method))?,
    )?;
    out.set_name_and_value(
        5,
        "direction",
        OwnedStringSexp::try_from_scalar(roc_direction_str(res.direction))?,
    )?;
    out.set_name_and_value(
        6,
        "n_pos",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_pos))?,
    )?;
    out.set_name_and_value(
        7,
        "n_neg",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_neg))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_delong_covariance_matrix(
    labels: Sexp,
    scores_mat: RealSexp,
    direction: &str,
) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let mat = real_matrix_as_mat_ref(&scores_mat, "scores_mat")?;
    let dir = parse_roc_direction(direction)?;
    let res = delong_covariance_matrix(&labs, mat, dir).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "aucs", OwnedRealSexp::try_from_slice(&res.aucs)?)?;
    out.set_name_and_value(
        1,
        "covariance",
        mat_to_r_matrix(res.covariance.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "n_pos",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_pos))?,
    )?;
    out.set_name_and_value(
        3,
        "n_neg",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_neg))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_delong_test_paired(
    labels: Sexp,
    scores_1: RealSexp,
    scores_2: RealSexp,
    direction: &str,
    alternative: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let s1 = validate_finite_real_slice("scores_1", scores_1.as_slice())?;
    let s2 = validate_finite_real_slice("scores_2", scores_2.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let alt = parse_alternative(alternative)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = delong_test_paired(&labs, s1, s2, dir, alt, a).map_err(so_err)?;
    delong_test_result_to_r(res)
}

#[savvy]
fn rs_stats_delong_test_unpaired(
    labels_1: Sexp,
    scores_1: RealSexp,
    labels_2: Sexp,
    scores_2: RealSexp,
    direction: &str,
    alternative: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let l1 = validate_binary_u8_sexp(labels_1, "labels_1")?;
    let s1 = validate_finite_real_slice("scores_1", scores_1.as_slice())?;
    let l2 = validate_binary_u8_sexp(labels_2, "labels_2")?;
    let s2 = validate_finite_real_slice("scores_2", scores_2.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let alt = parse_alternative(alternative)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = delong_test_unpaired(&l1, s1, &l2, s2, dir, alt, a).map_err(so_err)?;
    delong_test_result_to_r(res)
}

#[savvy]
fn rs_stats_delong_roc_test(
    labels_1: Sexp,
    scores_1: RealSexp,
    scores_2: RealSexp,
    paired: bool,
    direction: &str,
    alternative: &str,
    alpha: f64,
    labels_2: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let l1 = validate_binary_u8_sexp(labels_1, "labels_1")?;
    let s1 = validate_finite_real_slice("scores_1", scores_1.as_slice())?;
    let l2 = match labels_2 {
        Some(v) => Some(validate_binary_u8_sexp(v, "labels_2")?),
        None => None,
    };
    let s2 = validate_finite_real_slice("scores_2", scores_2.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let alt = parse_alternative(alternative)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = delong_roc_test(&l1, s1, l2.as_deref(), s2, paired, dir, alt, a).map_err(so_err)?;
    delong_test_result_to_r(res)
}

#[savvy]
fn rs_stats_partial_auc(
    labels: Sexp,
    scores: RealSexp,
    range_lo: f64,
    range_hi: f64,
    direction: &str,
    focus: &str,
    mcclish_correct: bool,
) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let sc = validate_finite_real_slice("scores", scores.as_slice())?;
    let r0 = validate_scalar_f64(range_lo, "range[1]")?;
    let r1 = validate_scalar_f64(range_hi, "range[2]")?;
    let dir = parse_roc_direction(direction)?;
    let foc = parse_partial_auc_focus(focus)?;
    let res = partial_auc(&labs, sc, dir, foc, (r0, r1), mcclish_correct).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "partial_auc",
        OwnedRealSexp::try_from_scalar(res.partial_auc)?,
    )?;
    match res.corrected_partial_auc {
        Some(v) => out.set_name_and_value(
            1,
            "corrected_partial_auc",
            OwnedRealSexp::try_from_scalar(v)?,
        )?,
        None => out.set_name_and_value(1, "corrected_partial_auc", NullSexp)?,
    }
    out.set_name_and_value(
        2,
        "focus",
        OwnedStringSexp::try_from_scalar(partial_auc_focus_str(res.focus))?,
    )?;
    out.set_name_and_value(
        3,
        "range",
        OwnedRealSexp::try_from_slice([res.range.0, res.range.1])?,
    )?;
    out.set_name_and_value(4, "min_area", OwnedRealSexp::try_from_scalar(res.min_area)?)?;
    out.set_name_and_value(5, "max_area", OwnedRealSexp::try_from_scalar(res.max_area)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_prc_curve(labels: Sexp, scores: RealSexp, direction: &str) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let sc = validate_finite_real_slice("scores", scores.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let res = prc_curve(&labs, sc, dir).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "thresholds",
        OwnedRealSexp::try_from_slice(&res.thresholds)?,
    )?;
    out.set_name_and_value(
        1,
        "precision",
        OwnedRealSexp::try_from_slice(&res.precision)?,
    )?;
    out.set_name_and_value(2, "recall", OwnedRealSexp::try_from_slice(&res.recall)?)?;
    out.set_name_and_value(3, "auc_ap", OwnedRealSexp::try_from_scalar(res.auc_ap)?)?;
    out.set_name_and_value(
        4,
        "auc_davis_goadrich",
        OwnedRealSexp::try_from_scalar(res.auc_davis_goadrich)?,
    )?;
    out.set_name_and_value(
        5,
        "n_pos",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_pos))?,
    )?;
    out.set_name_and_value(
        6,
        "n_neg",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_neg))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_prc_auc(
    labels: Sexp,
    scores: RealSexp,
    direction: &str,
    method: &str,
) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let sc = validate_finite_real_slice("scores", scores.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let meth = parse_prc_auc_method(method)?;
    let val = prc_auc(&labs, sc, dir, meth).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_optimal_roc_cutoff(
    labels: Sexp,
    scores: RealSexp,
    direction: &str,
    criterion: &str,
    fp_cost: f64,
    fn_cost: f64,
    prevalence: Option<f64>,
) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let sc = validate_finite_real_slice("scores", scores.as_slice())?;
    let dir = parse_roc_direction(direction)?;
    let crit = parse_cutoff_criterion(criterion, fp_cost, fn_cost, prevalence)?;
    let res = optimal_roc_cutoff(&labs, sc, dir, crit).map_err(so_err)?;

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "threshold",
        OwnedRealSexp::try_from_scalar(res.threshold)?,
    )?;
    out.set_name_and_value(
        1,
        "sensitivity",
        OwnedRealSexp::try_from_scalar(res.sensitivity)?,
    )?;
    out.set_name_and_value(
        2,
        "specificity",
        OwnedRealSexp::try_from_scalar(res.specificity)?,
    )?;
    out.set_name_and_value(3, "ppv", OwnedRealSexp::try_from_scalar(res.ppv)?)?;
    out.set_name_and_value(4, "npv", OwnedRealSexp::try_from_scalar(res.npv)?)?;
    out.set_name_and_value(5, "score", OwnedRealSexp::try_from_scalar(res.score)?)?;
    out.set_name_and_value(
        6,
        "criterion",
        OwnedStringSexp::try_from_scalar(cutoff_criterion_str(res.criterion))?,
    )?;
    out.set_name_and_value(
        7,
        "direction",
        OwnedStringSexp::try_from_scalar(roc_direction_str(res.direction))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_nri_idi(
    labels: Sexp,
    prob_old: RealSexp,
    prob_new: RealSexp,
    alpha: f64,
    cutoffs: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let labs = validate_binary_u8_sexp(labels, "labels")?;
    let po = validate_finite_real_slice("prob_old", prob_old.as_slice())?;
    let pn = validate_finite_real_slice("prob_new", prob_new.as_slice())?;
    let cuts = match &cutoffs {
        Some(c) => Some(validate_finite_real_slice("cutoffs", c.as_slice())?),
        None => None,
    };
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = nri_idi(&labs, po, pn, cuts, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(14, true)?;
    out.set_name_and_value(0, "nri", OwnedRealSexp::try_from_scalar(res.nri)?)?;
    out.set_name_and_value(
        1,
        "nri_events",
        OwnedRealSexp::try_from_scalar(res.nri_events)?,
    )?;
    out.set_name_and_value(
        2,
        "nri_nonevents",
        OwnedRealSexp::try_from_scalar(res.nri_nonevents)?,
    )?;
    out.set_name_and_value(3, "nri_se", OwnedRealSexp::try_from_scalar(res.nri_se)?)?;
    out.set_name_and_value(4, "nri_z", OwnedRealSexp::try_from_scalar(res.nri_z)?)?;
    out.set_name_and_value(
        5,
        "nri_p_value",
        OwnedRealSexp::try_from_scalar(res.nri_p_value)?,
    )?;
    out.set_name_and_value(6, "nri_ci", conf_int_to_r(res.nri_ci)?)?;
    out.set_name_and_value(7, "idi", OwnedRealSexp::try_from_scalar(res.idi)?)?;
    out.set_name_and_value(8, "idi_se", OwnedRealSexp::try_from_scalar(res.idi_se)?)?;
    out.set_name_and_value(9, "idi_z", OwnedRealSexp::try_from_scalar(res.idi_z)?)?;
    out.set_name_and_value(
        10,
        "idi_p_value",
        OwnedRealSexp::try_from_scalar(res.idi_p_value)?,
    )?;
    out.set_name_and_value(11, "idi_ci", conf_int_to_r(res.idi_ci)?)?;
    out.set_name_and_value(
        12,
        "n_events",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_events))?,
    )?;
    out.set_name_and_value(
        13,
        "n_nonevents",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_nonevents))?,
    )?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 19: Track 4 Meta-Analysis Extensions, Meta-Regression & NMA
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_meta_analysis_hksj(
    effects: RealSexp,
    variances: RealSexp,
    method: &str,
    alpha: f64,
    truncate_q_at_1: bool,
) -> savvy::Result<Sexp> {
    let eff = validate_finite_real_slice("effects", effects.as_slice())?;
    let var = validate_finite_real_slice("variances", variances.as_slice())?;
    let m = parse_meta_method(method)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = meta_analysis_hksj(eff, var, m, a, truncate_q_at_1).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "base", meta_analysis_result_to_r(res.base)?)?;
    out.set_name_and_value(1, "q_scale", OwnedRealSexp::try_from_scalar(res.q_scale)?)?;
    out.set_name_and_value(2, "q_eff", OwnedRealSexp::try_from_scalar(res.q_eff)?)?;
    out.set_name_and_value(
        3,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(4, "t_stat", OwnedRealSexp::try_from_scalar(res.t_stat)?)?;
    out.set_name_and_value(5, "df", OwnedRealSexp::try_from_scalar(res.df)?)?;
    out.set_name_and_value(6, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(7, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(8, "truncated_at_1", scalar_bool(res.truncated_at_1)?)?;
    Ok(out.into())
}

#[savvy]
struct MetaRegressionHandle {
    inner: MetaRegressionResult,
}

#[savvy]
impl MetaRegressionHandle {
    fn fit(
        effects: RealSexp,
        variances: RealSexp,
        moderators: RealSexp,
        method: &str,
        fit_intercept: bool,
        knha: bool,
        truncate_knha_at_1: bool,
        alpha: f64,
    ) -> savvy::Result<Self> {
        let eff = validate_finite_real_slice("effects", effects.as_slice())?;
        let var = validate_finite_real_slice("variances", variances.as_slice())?;
        let mods = real_matrix_as_mat_ref(&moderators, "moderators")?;
        let m = parse_meta_reg_method(method)?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let cfg = MetaRegressionConfig::new()
            .with_method(m)
            .with_intercept(fit_intercept)
            .with_knha(knha)
            .with_truncate_knha_at_1(truncate_knha_at_1)
            .with_alpha(a);
        let inner = MetaRegression::fit(eff, var, mods, &cfg).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn results(&self) -> savvy::Result<Sexp> {
        let r = &self.inner;
        let mut out = OwnedListSexp::new(28, true)?;
        out.set_name_and_value(
            0,
            "coefficients",
            OwnedRealSexp::try_from_slice(&r.coefficients)?,
        )?;
        out.set_name_and_value(
            1,
            "std_errors",
            OwnedRealSexp::try_from_slice(&r.std_errors)?,
        )?;
        out.set_name_and_value(
            2,
            "statistics",
            OwnedRealSexp::try_from_slice(&r.statistics)?,
        )?;
        out.set_name_and_value(3, "p_values", OwnedRealSexp::try_from_slice(&r.p_values)?)?;
        out.set_name_and_value(4, "conf_ints", conf_ints_to_r_matrix(&r.conf_ints, None)?)?;
        out.set_name_and_value(5, "vcov", mat_to_r_matrix(r.vcov.as_ref(), None, None)?)?;
        out.set_name_and_value(6, "tau2", OwnedRealSexp::try_from_scalar(r.tau2)?)?;
        match r.se_tau2 {
            Some(v) => out.set_name_and_value(7, "se_tau2", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(7, "se_tau2", NullSexp)?,
        }
        out.set_name_and_value(8, "q_e", OwnedRealSexp::try_from_scalar(r.q_e)?)?;
        out.set_name_and_value(9, "q_e_df", OwnedRealSexp::try_from_scalar(r.q_e_df)?)?;
        out.set_name_and_value(
            10,
            "q_e_p_value",
            OwnedRealSexp::try_from_scalar(r.q_e_p_value)?,
        )?;
        out.set_name_and_value(11, "q_m", OwnedRealSexp::try_from_scalar(r.q_m)?)?;
        out.set_name_and_value(12, "q_m_df1", OwnedRealSexp::try_from_scalar(r.q_m_df1)?)?;
        match r.q_m_df2 {
            Some(v) => out.set_name_and_value(13, "q_m_df2", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(13, "q_m_df2", NullSexp)?,
        }
        out.set_name_and_value(
            14,
            "q_m_p_value",
            OwnedRealSexp::try_from_scalar(r.q_m_p_value)?,
        )?;
        out.set_name_and_value(15, "i2", OwnedRealSexp::try_from_scalar(r.i2)?)?;
        out.set_name_and_value(16, "h2", OwnedRealSexp::try_from_scalar(r.h2)?)?;
        match r.r2 {
            Some(v) => out.set_name_and_value(17, "r2", OwnedRealSexp::try_from_scalar(v)?)?,
            None => out.set_name_and_value(17, "r2", NullSexp)?,
        }
        match r.knha_scale {
            Some(v) => {
                out.set_name_and_value(18, "knha_scale", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => out.set_name_and_value(18, "knha_scale", NullSexp)?,
        }
        out.set_name_and_value(
            19,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&r.fitted_values)?,
        )?;
        out.set_name_and_value(
            20,
            "residuals",
            OwnedRealSexp::try_from_slice(&r.residuals)?,
        )?;
        out.set_name_and_value(21, "weights", OwnedRealSexp::try_from_slice(&r.weights)?)?;
        out.set_name_and_value(
            22,
            "n_studies",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(r.n_studies))?,
        )?;
        out.set_name_and_value(
            23,
            "n_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(r.n_params))?,
        )?;
        out.set_name_and_value(
            24,
            "method",
            OwnedStringSexp::try_from_scalar(meta_reg_method_str(r.method))?,
        )?;
        out.set_name_and_value(25, "fit_intercept", scalar_bool(r.fit_intercept)?)?;
        out.set_name_and_value(26, "knha", scalar_bool(r.knha)?)?;
        out.set_name_and_value(
            27,
            "n_moderators",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(if r.fit_intercept {
                r.n_params.saturating_sub(1)
            } else {
                r.n_params
            }))?,
        )?;
        Ok(out.into())
    }

    fn predict(&self, moderators: RealSexp) -> savvy::Result<Sexp> {
        let mods = real_matrix_as_mat_ref(&moderators, "moderators")?;
        let preds = self.inner.predict(mods).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }
}

#[savvy]
fn rs_stats_egger_test(
    effects: RealSexp,
    variances: RealSexp,
    model: &str,
    method: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let eff = validate_finite_real_slice("effects", effects.as_slice())?;
    let var = validate_finite_real_slice("variances", variances.as_slice())?;
    let em = parse_egger_model(model, method)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = egger_test(eff, var, em, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "asymmetry",
        OwnedRealSexp::try_from_scalar(res.asymmetry)?,
    )?;
    out.set_name_and_value(
        1,
        "std_error",
        OwnedRealSexp::try_from_scalar(res.std_error)?,
    )?;
    out.set_name_and_value(
        2,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    match res.df {
        Some(v) => out.set_name_and_value(3, "df", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(3, "df", NullSexp)?,
    }
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        5,
        "limit_estimate",
        OwnedRealSexp::try_from_scalar(res.limit_estimate)?,
    )?;
    out.set_name_and_value(6, "conf_int", conf_int_to_r(res.conf_int)?)?;
    out.set_name_and_value(
        7,
        "model",
        OwnedStringSexp::try_from_scalar(egger_model_str(res.model))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_begg_mazumdar_test(effects: RealSexp, variances: RealSexp) -> savvy::Result<Sexp> {
    let eff = validate_finite_real_slice("effects", effects.as_slice())?;
    let var = validate_finite_real_slice("variances", variances.as_slice())?;
    let ht = begg_mazumdar_test(eff, var).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_stats_trim_and_fill(
    effects: RealSexp,
    variances: RealSexp,
    method: &str,
    estimator: &str,
    side: &str,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let eff = validate_finite_real_slice("effects", effects.as_slice())?;
    let var = validate_finite_real_slice("variances", variances.as_slice())?;
    let mm = parse_meta_method(method)?;
    let est = parse_trim_fill_estimator(estimator)?;
    let sd = parse_trim_fill_side(side)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = trim_and_fill(eff, var, mm, est, sd, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "side",
        OwnedStringSexp::try_from_scalar(trim_fill_side_str(res.side))?,
    )?;
    out.set_name_and_value(
        1,
        "estimator",
        OwnedStringSexp::try_from_scalar(trim_fill_estimator_str(res.estimator))?,
    )?;
    out.set_name_and_value(
        2,
        "k0",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.k0))?,
    )?;
    out.set_name_and_value(3, "k0_se", OwnedRealSexp::try_from_scalar(res.k0_se)?)?;
    match res.p_k0 {
        Some(v) => out.set_name_and_value(4, "p_k0", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(4, "p_k0", NullSexp)?,
    }
    out.set_name_and_value(5, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(
        6,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(7, "original", meta_analysis_result_to_r(res.original)?)?;
    out.set_name_and_value(8, "filled", meta_analysis_result_to_r(res.filled)?)?;
    out.set_name_and_value(
        9,
        "filled_effects",
        OwnedRealSexp::try_from_slice(&res.filled_effects)?,
    )?;
    out.set_name_and_value(
        10,
        "filled_variances",
        OwnedRealSexp::try_from_slice(&res.filled_variances)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_nma(
    study_id: StringSexp,
    treat_1: Sexp,
    treat_2: Sexp,
    effect: RealSexp,
    std_error: RealSexp,
    random_effects: bool,
    small_values: &str,
    alpha: f64,
    tol_multiarm: f64,
) -> savvy::Result<Sexp> {
    let sids: Vec<String> = study_id.iter().map(str::to_owned).collect();
    let t1 = validate_nonneg_usize_sexp(treat_1, "treat_1")?;
    let t2 = validate_nonneg_usize_sexp(treat_2, "treat_2")?;
    let eff = validate_finite_real_slice("effect", effect.as_slice())?;
    let se = validate_finite_real_slice("std_error", std_error.as_slice())?;
    let n = sids.len();
    if t1.len() != n || t2.len() != n || eff.len() != n || se.len() != n {
        return Err(savvy::Error::new(format!(
            "`study_id`, `treat_1`, `treat_2`, `effect`, and `std_error` must have identical lengths (got {}, {}, {}, {}, {})",
            n,
            t1.len(),
            t2.len(),
            eff.len(),
            se.len()
        )));
    }

    let mut study_order: Vec<String> = Vec::new();
    let mut grouped: HashMap<String, Vec<NmaContrast>> = HashMap::new();
    for i in 0..n {
        let sid = &sids[i];
        let entry = grouped.entry(sid.clone()).or_insert_with(|| {
            study_order.push(sid.clone());
            Vec::new()
        });
        entry.push(NmaContrast {
            treat_1: t1[i],
            treat_2: t2[i],
            effect: eff[i],
            std_error: se[i],
        });
    }
    let mut studies = Vec::with_capacity(study_order.len());
    for sid in study_order {
        if let Some(contrasts) = grouped.remove(&sid) {
            studies.push(NmaStudy {
                study_id: sid,
                contrasts,
            });
        }
    }

    let sv = parse_nma_small_values(small_values)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let tol = validate_scalar_f64(tol_multiarm, "tol_multiarm")?;
    let cfg = NmaConfig::new()
        .with_random_effects(random_effects)
        .with_small_values(sv)
        .with_alpha(a)
        .with_tol_multiarm(tol);
    let res = NmaModel::fit(&studies, &cfg).map_err(so_err)?;

    let tid_ints: Vec<i32> = res
        .treatment_ids
        .iter()
        .map(|&id| usize_to_i32(id))
        .collect();
    let tid_labels: Vec<String> = res.treatment_ids.iter().map(usize::to_string).collect();

    let ns_len = res.net_split.len();
    let mut ns_t1 = Vec::with_capacity(ns_len);
    let mut ns_t2 = Vec::with_capacity(ns_len);
    let mut ns_k = Vec::with_capacity(ns_len);
    let mut ns_dp = Vec::with_capacity(ns_len);
    let mut ns_nma_eff = Vec::with_capacity(ns_len);
    let mut ns_nma_se = Vec::with_capacity(ns_len);
    let mut ns_dir_eff = Vec::with_capacity(ns_len);
    let mut ns_dir_se = Vec::with_capacity(ns_len);
    let mut ns_ind_eff = Vec::with_capacity(ns_len);
    let mut ns_ind_se = Vec::with_capacity(ns_len);
    let mut ns_diff = Vec::with_capacity(ns_len);
    let mut ns_diff_se = Vec::with_capacity(ns_len);
    let mut ns_z = Vec::with_capacity(ns_len);
    let mut ns_p = Vec::with_capacity(ns_len);
    for row in &res.net_split {
        ns_t1.push(usize_to_i32(row.treat_1));
        ns_t2.push(usize_to_i32(row.treat_2));
        ns_k.push(usize_to_i32(row.k_direct));
        ns_dp.push(row.direct_proportion);
        ns_nma_eff.push(row.nma_effect);
        ns_nma_se.push(row.nma_se);
        ns_dir_eff.push(row.direct_effect);
        ns_dir_se.push(row.direct_se);
        ns_ind_eff.push(row.indirect_effect.unwrap_or(f64::NAN));
        ns_ind_se.push(row.indirect_se.unwrap_or(f64::NAN));
        ns_diff.push(row.diff.unwrap_or(f64::NAN));
        ns_diff_se.push(row.diff_se.unwrap_or(f64::NAN));
        ns_z.push(row.z_stat.unwrap_or(f64::NAN));
        ns_p.push(row.p_value.unwrap_or(f64::NAN));
    }
    let mut ns_list = OwnedListSexp::new(14, true)?;
    ns_list.set_name_and_value(0, "treat_1", OwnedIntegerSexp::try_from_slice(&ns_t1)?)?;
    ns_list.set_name_and_value(1, "treat_2", OwnedIntegerSexp::try_from_slice(&ns_t2)?)?;
    ns_list.set_name_and_value(2, "k_direct", OwnedIntegerSexp::try_from_slice(&ns_k)?)?;
    ns_list.set_name_and_value(
        3,
        "direct_proportion",
        OwnedRealSexp::try_from_slice(&ns_dp)?,
    )?;
    ns_list.set_name_and_value(4, "nma_effect", OwnedRealSexp::try_from_slice(&ns_nma_eff)?)?;
    ns_list.set_name_and_value(5, "nma_se", OwnedRealSexp::try_from_slice(&ns_nma_se)?)?;
    ns_list.set_name_and_value(
        6,
        "direct_effect",
        OwnedRealSexp::try_from_slice(&ns_dir_eff)?,
    )?;
    ns_list.set_name_and_value(7, "direct_se", OwnedRealSexp::try_from_slice(&ns_dir_se)?)?;
    ns_list.set_name_and_value(
        8,
        "indirect_effect",
        OwnedRealSexp::try_from_slice(&ns_ind_eff)?,
    )?;
    ns_list.set_name_and_value(9, "indirect_se", OwnedRealSexp::try_from_slice(&ns_ind_se)?)?;
    ns_list.set_name_and_value(10, "diff", OwnedRealSexp::try_from_slice(&ns_diff)?)?;
    ns_list.set_name_and_value(11, "diff_se", OwnedRealSexp::try_from_slice(&ns_diff_se)?)?;
    ns_list.set_name_and_value(12, "z_stat", OwnedRealSexp::try_from_slice(&ns_z)?)?;
    ns_list.set_name_and_value(13, "p_value", OwnedRealSexp::try_from_slice(&ns_p)?)?;

    let mut out = OwnedListSexp::new(20, true)?;
    out.set_name_and_value(
        0,
        "n_treatments",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_treatments))?,
    )?;
    out.set_name_and_value(
        1,
        "n_studies",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_studies))?,
    )?;
    out.set_name_and_value(
        2,
        "treatment_ids",
        OwnedIntegerSexp::try_from_slice(&tid_ints)?,
    )?;
    out.set_name_and_value(
        3,
        "potentials",
        OwnedRealSexp::try_from_slice(&res.potentials)?,
    )?;
    out.set_name_and_value(
        4,
        "league_effects",
        mat_to_r_matrix(
            res.league_effects.as_ref(),
            Some(&tid_labels),
            Some(&tid_labels),
        )?,
    )?;
    out.set_name_and_value(
        5,
        "league_se",
        mat_to_r_matrix(res.league_se.as_ref(), Some(&tid_labels), Some(&tid_labels))?,
    )?;
    out.set_name_and_value(6, "p_scores", OwnedRealSexp::try_from_slice(&res.p_scores)?)?;
    out.set_name_and_value(7, "tau2", OwnedRealSexp::try_from_scalar(res.tau2)?)?;
    out.set_name_and_value(8, "q_total", OwnedRealSexp::try_from_scalar(res.q_total)?)?;
    out.set_name_and_value(
        9,
        "df_total",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df_total))?,
    )?;
    out.set_name_and_value(
        10,
        "q_total_p_value",
        OwnedRealSexp::try_from_scalar(res.q_total_p_value)?,
    )?;
    out.set_name_and_value(
        11,
        "q_within",
        OwnedRealSexp::try_from_scalar(res.q_within)?,
    )?;
    out.set_name_and_value(
        12,
        "df_within",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df_within))?,
    )?;
    out.set_name_and_value(
        13,
        "q_within_p_value",
        OwnedRealSexp::try_from_scalar(res.q_within_p_value)?,
    )?;
    out.set_name_and_value(
        14,
        "q_between",
        OwnedRealSexp::try_from_scalar(res.q_between)?,
    )?;
    out.set_name_and_value(
        15,
        "df_between",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df_between))?,
    )?;
    out.set_name_and_value(
        16,
        "q_between_p_value",
        OwnedRealSexp::try_from_scalar(res.q_between_p_value)?,
    )?;
    out.set_name_and_value(17, "i2", OwnedRealSexp::try_from_scalar(res.i2)?)?;
    out.set_name_and_value(18, "net_split", ns_list)?;
    out.set_name_and_value(19, "random_effects", scalar_bool(res.random_effects)?)?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 20: Track 4 Design of Experiments (DoE) (8 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_full_factorial(levels: Sexp) -> savvy::Result<Sexp> {
    let lvls = validate_nonneg_usize_sexp(levels, "levels")?;
    let mat = full_factorial(&lvls).map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_stats_full_factorial_2level(k: i32) -> savvy::Result<Sexp> {
    let kv = validate_positive_usize(k, "k")?;
    let mat = full_factorial_2level(kv).map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_stats_fractional_factorial(k: i32, p: i32, generators: Option<Sexp>) -> savvy::Result<Sexp> {
    let kv = validate_positive_usize(k, "k")?;
    let pv = validate_nonneg_usize(p, "p")?;
    let gens = match generators {
        Some(g) => Some(validate_u64_slice_sexp(g, "generators")?),
        None => None,
    };
    let res = fractional_factorial(kv, pv, gens.as_deref()).map_err(so_err)?;

    let gen_ints: Vec<i32> = res.generators.iter().map(|&v| u64_to_i32_sat(v)).collect();
    let dw_ints: Vec<i32> = res
        .defining_words
        .iter()
        .map(|&v| u64_to_i32_sat(v))
        .collect();
    let wlp_ints: Vec<i32> = res
        .word_length_pattern
        .iter()
        .map(|&v| usize_to_i32(v))
        .collect();
    let mut alias_list = OwnedListSexp::new(res.aliases.len(), false)?;
    for (idx, grp) in res.aliases.iter().enumerate() {
        let g_ints: Vec<i32> = grp.iter().map(|&v| u64_to_i32_sat(v)).collect();
        alias_list.set_value(idx, OwnedIntegerSexp::try_from_slice(&g_ints)?)?;
    }

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "design",
        mat_to_r_matrix(res.design.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "k",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.k))?,
    )?;
    out.set_name_and_value(
        2,
        "p",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.p))?,
    )?;
    out.set_name_and_value(
        3,
        "generators",
        OwnedIntegerSexp::try_from_slice(&gen_ints)?,
    )?;
    out.set_name_and_value(
        4,
        "defining_words",
        OwnedIntegerSexp::try_from_slice(&dw_ints)?,
    )?;
    out.set_name_and_value(
        5,
        "word_length_pattern",
        OwnedIntegerSexp::try_from_slice(&wlp_ints)?,
    )?;
    out.set_name_and_value(
        6,
        "resolution",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.resolution))?,
    )?;
    out.set_name_and_value(7, "aliases", alias_list)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_plackett_burman(k: i32) -> savvy::Result<Sexp> {
    let kv = validate_positive_usize(k, "k")?;
    let mat = plackett_burman(kv).map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_stats_central_composite(
    k: i32,
    kind: &str,
    alpha_rule: &str,
    n_center: i32,
    fraction_p: i32,
    custom_alpha: Option<f64>,
) -> savvy::Result<Sexp> {
    let kv = validate_positive_usize(k, "k")?;
    let ca = parse_ccd_alpha(alpha_rule, custom_alpha)?;
    let ck = parse_ccd_kind(kind, ca)?;
    let nc = validate_nonneg_usize(n_center, "n_center")?;
    let fp = validate_nonneg_usize(fraction_p, "fraction_p")?;
    let res = central_composite(kv, ck, nc, fp).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "design",
        mat_to_r_matrix(res.design.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(1, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(
        2,
        "n_factorial",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_factorial))?,
    )?;
    out.set_name_and_value(
        3,
        "n_axial",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_axial))?,
    )?;
    out.set_name_and_value(
        4,
        "n_center",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_center))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_box_behnken(k: i32, n_center: i32) -> savvy::Result<Sexp> {
    let kv = validate_positive_usize(k, "k")?;
    let nc = validate_nonneg_usize(n_center, "n_center")?;
    let mat = box_behnken(kv, nc).map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_stats_expand_design_model(factors: RealSexp, model: &str) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&factors, "factors")?;
    let dm = parse_design_model(model)?;
    let expanded = expand_design_model(mat, dm).map_err(so_err)?;
    mat_to_r_matrix(expanded.as_ref(), None, None)
}

#[savvy]
fn rs_stats_optimal_design(
    candidates: RealSexp,
    n_runs: i32,
    criterion: &str,
    n_starts: i32,
    max_iter: i32,
    seed: i32,
    moment_matrix: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let cand = real_matrix_as_mat_ref(&candidates, "candidates")?;
    let nr = validate_positive_usize(n_runs, "n_runs")?;
    let crit = parse_optimality_criterion(criterion)?;
    let ns = validate_positive_usize(n_starts, "n_starts")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let sv = validate_seed(seed)?;
    let mm = match &moment_matrix {
        Some(m) => Some(real_matrix_as_mat_ref(m, "moment_matrix")?),
        None => None,
    };
    let cfg = OptimalDesignConfig::new(nr)
        .with_criterion(crit)
        .with_n_starts(ns)
        .with_max_iter(mi)
        .with_seed(sv);
    let res = optimal_design(cand, &cfg, mm).map_err(so_err)?;
    let sel_1based: Vec<i32> = res
        .selected_indices
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();

    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "selected_indices",
        OwnedIntegerSexp::try_from_slice(&sel_1based)?,
    )?;
    out.set_name_and_value(
        1,
        "design",
        mat_to_r_matrix(res.design.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "info_matrix",
        mat_to_r_matrix(res.info_matrix.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(3, "d_eff", OwnedRealSexp::try_from_scalar(res.d_eff)?)?;
    out.set_name_and_value(4, "a_eff", OwnedRealSexp::try_from_scalar(res.a_eff)?)?;
    out.set_name_and_value(5, "g_eff", OwnedRealSexp::try_from_scalar(res.g_eff)?)?;
    out.set_name_and_value(6, "i_crit", OwnedRealSexp::try_from_scalar(res.i_crit)?)?;
    out.set_name_and_value(7, "log_det", OwnedRealSexp::try_from_scalar(res.log_det)?)?;
    out.set_name_and_value(
        8,
        "trace_inv",
        OwnedRealSexp::try_from_scalar(res.trace_inv)?,
    )?;
    out.set_name_and_value(
        9,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 21: Track 4 Statistical Process Control (SPC) (15 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_spc_constants(n: i32) -> savvy::Result<Sexp> {
    let nv = validate_positive_usize(n, "n")?;
    let c = spc_constants(nv).map_err(so_err)?;

    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "n",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(c.n))?,
    )?;
    out.set_name_and_value(1, "c4", OwnedRealSexp::try_from_scalar(c.c4)?)?;
    out.set_name_and_value(2, "d2", OwnedRealSexp::try_from_scalar(c.d2)?)?;
    out.set_name_and_value(3, "d3", OwnedRealSexp::try_from_scalar(c.d3)?)?;
    out.set_name_and_value(4, "a2", OwnedRealSexp::try_from_scalar(c.a2)?)?;
    out.set_name_and_value(5, "a3", OwnedRealSexp::try_from_scalar(c.a3)?)?;
    out.set_name_and_value(6, "b3", OwnedRealSexp::try_from_scalar(c.b3)?)?;
    out.set_name_and_value(7, "b4", OwnedRealSexp::try_from_scalar(c.b4)?)?;
    out.set_name_and_value(8, "d3_factor", OwnedRealSexp::try_from_scalar(c.d3_factor)?)?;
    out.set_name_and_value(9, "d4_factor", OwnedRealSexp::try_from_scalar(c.d4_factor)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_evaluate_spc_rules(
    values: RealSexp,
    center: RealSexp,
    sigma: RealSexp,
    preset: &str,
) -> savvy::Result<Sexp> {
    let vs = validate_finite_real_slice("values", values.as_slice())?;
    let cs = validate_finite_real_slice("center", center.as_slice())?;
    let ss = validate_finite_real_slice("sigma", sigma.as_slice())?;
    let pr = parse_spc_rule_preset(preset)?;
    let rows = evaluate_spc_rules(vs, cs, ss, pr).map_err(so_err)?;

    let indices: Vec<i32> = rows.iter().map(|r| usize_to_i32(r.index + 1)).collect();
    let rules: Vec<i32> = rows.iter().map(|r| i32::from(r.rule)).collect();
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "index", OwnedIntegerSexp::try_from_slice(&indices)?)?;
    out.set_name_and_value(1, "rule", OwnedIntegerSexp::try_from_slice(&rules)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_xbar_r_chart(subgroups: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&subgroups, "subgroups")?;
    let res = xbar_r_chart(mat).map_err(so_err)?;
    dual_shewhart_result_to_r(res)
}

#[savvy]
fn rs_stats_xbar_s_chart(subgroups: RealSexp) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&subgroups, "subgroups")?;
    let res = xbar_s_chart(mat).map_err(so_err)?;
    dual_shewhart_result_to_r(res)
}

#[savvy]
fn rs_stats_i_mr_chart(values: RealSexp) -> savvy::Result<Sexp> {
    let vs = validate_finite_real_slice("values", values.as_slice())?;
    let res = i_mr_chart(vs).map_err(so_err)?;
    dual_shewhart_result_to_r(res)
}

#[savvy]
fn rs_stats_p_chart(defects: Sexp, sample_sizes: Sexp) -> savvy::Result<Sexp> {
    let def = validate_nonneg_usize_sexp(defects, "defects")?;
    let ss = validate_nonneg_usize_sexp(sample_sizes, "sample_sizes")?;
    let res = p_chart(&def, &ss).map_err(so_err)?;
    shewhart_result_to_r(res)
}

#[savvy]
fn rs_stats_np_chart(defects: Sexp, sample_size: i32) -> savvy::Result<Sexp> {
    let def = validate_nonneg_usize_sexp(defects, "defects")?;
    let ss = validate_positive_usize(sample_size, "sample_size")?;
    let res = np_chart(&def, ss).map_err(so_err)?;
    shewhart_result_to_r(res)
}

#[savvy]
fn rs_stats_c_chart(counts: Sexp) -> savvy::Result<Sexp> {
    let cnt = validate_nonneg_usize_sexp(counts, "counts")?;
    let res = c_chart(&cnt).map_err(so_err)?;
    shewhart_result_to_r(res)
}

#[savvy]
fn rs_stats_u_chart(counts: Sexp, units: RealSexp) -> savvy::Result<Sexp> {
    let cnt = validate_nonneg_usize_sexp(counts, "counts")?;
    let un = validate_finite_real_slice("units", units.as_slice())?;
    let res = u_chart(&cnt, un).map_err(so_err)?;
    shewhart_result_to_r(res)
}

#[savvy]
fn rs_stats_ewma_chart(
    values: RealSexp,
    lambda: f64,
    l_factor: f64,
    target: Option<f64>,
    sigma: Option<f64>,
) -> savvy::Result<Sexp> {
    let vs = validate_finite_real_slice("values", values.as_slice())?;
    let lam = validate_scalar_f64(lambda, "lambda")?;
    let lf = validate_scalar_f64(l_factor, "l_factor")?;
    let tgt = opt_scalar_f64(target, "target")?;
    let sig = opt_scalar_f64(sigma, "sigma")?;
    let res = ewma_chart(vs, lam, lf, tgt, sig).map_err(so_err)?;
    let ooc: Vec<i32> = res
        .out_of_control
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "ewma", OwnedRealSexp::try_from_slice(&res.ewma)?)?;
    out.set_name_and_value(1, "target", OwnedRealSexp::try_from_scalar(res.target)?)?;
    out.set_name_and_value(2, "sigma", OwnedRealSexp::try_from_scalar(res.sigma)?)?;
    out.set_name_and_value(3, "lcl", OwnedRealSexp::try_from_slice(&res.lcl)?)?;
    out.set_name_and_value(4, "ucl", OwnedRealSexp::try_from_slice(&res.ucl)?)?;
    out.set_name_and_value(5, "out_of_control", OwnedIntegerSexp::try_from_slice(&ooc)?)?;
    out.set_name_and_value(6, "lambda", OwnedRealSexp::try_from_scalar(res.lambda)?)?;
    out.set_name_and_value(7, "l_factor", OwnedRealSexp::try_from_scalar(res.l_factor)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_cusum_chart(
    values: RealSexp,
    k_slack: f64,
    h_limit: f64,
    target: Option<f64>,
    sigma: Option<f64>,
) -> savvy::Result<Sexp> {
    let vs = validate_finite_real_slice("values", values.as_slice())?;
    let ks = validate_scalar_f64(k_slack, "k_slack")?;
    let hl = validate_scalar_f64(h_limit, "h_limit")?;
    let tgt = opt_scalar_f64(target, "target")?;
    let sig = opt_scalar_f64(sigma, "sigma")?;
    let res = cusum_chart(vs, ks, hl, tgt, sig).map_err(so_err)?;
    let up: Vec<i32> = res
        .upper_alarms
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();
    let lo: Vec<i32> = res
        .lower_alarms
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();
    let ooc: Vec<i32> = res
        .out_of_control
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "c_plus", OwnedRealSexp::try_from_slice(&res.c_plus)?)?;
    out.set_name_and_value(1, "c_minus", OwnedRealSexp::try_from_slice(&res.c_minus)?)?;
    out.set_name_and_value(2, "target", OwnedRealSexp::try_from_scalar(res.target)?)?;
    out.set_name_and_value(3, "sigma", OwnedRealSexp::try_from_scalar(res.sigma)?)?;
    out.set_name_and_value(4, "k_slack", OwnedRealSexp::try_from_scalar(res.k_slack)?)?;
    out.set_name_and_value(5, "h_limit", OwnedRealSexp::try_from_scalar(res.h_limit)?)?;
    out.set_name_and_value(6, "upper_alarms", OwnedIntegerSexp::try_from_slice(&up)?)?;
    out.set_name_and_value(7, "lower_alarms", OwnedIntegerSexp::try_from_slice(&lo)?)?;
    out.set_name_and_value(8, "out_of_control", OwnedIntegerSexp::try_from_slice(&ooc)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_hotelling_t2_chart(
    data: RealSexp,
    subgroup_size: i32,
    phase: &str,
    alpha: f64,
    reference_data: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&data, "data")?;
    let ss = validate_positive_usize(subgroup_size, "subgroup_size")?;
    let ph = parse_spc_phase(phase)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let ref_mat = match &reference_data {
        Some(r) => Some(real_matrix_as_mat_ref(r, "reference_data")?),
        None => None,
    };
    let res = hotelling_t2_chart(mat, ss, ph, a, ref_mat).map_err(so_err)?;
    let ooc: Vec<i32> = res
        .out_of_control
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "t2", OwnedRealSexp::try_from_slice(&res.t2)?)?;
    out.set_name_and_value(1, "ucl", OwnedRealSexp::try_from_scalar(res.ucl)?)?;
    out.set_name_and_value(2, "out_of_control", OwnedIntegerSexp::try_from_slice(&ooc)?)?;
    out.set_name_and_value(3, "mean", OwnedRealSexp::try_from_slice(&res.mean)?)?;
    out.set_name_and_value(4, "cov", mat_to_r_matrix(res.cov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        5,
        "phase",
        OwnedStringSexp::try_from_scalar(spc_phase_str(res.phase))?,
    )?;
    out.set_name_and_value(
        6,
        "n_ref_subgroups",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_ref_subgroups))?,
    )?;
    out.set_name_and_value(
        7,
        "subgroup_size",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.subgroup_size))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_mewma_chart(
    data: RealSexp,
    r: f64,
    mu_0: RealSexp,
    sigma_0: RealSexp,
    alpha: f64,
    h_limit: Option<f64>,
) -> savvy::Result<Sexp> {
    let mat = real_matrix_as_mat_ref(&data, "data")?;
    let rv = validate_scalar_f64(r, "r")?;
    let mu = validate_finite_real_slice("mu_0", mu_0.as_slice())?;
    let sig = real_matrix_as_mat_ref(&sigma_0, "sigma_0")?;
    let hl = opt_scalar_f64(h_limit, "h_limit")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = mewma_chart(mat, rv, mu, sig, hl, a).map_err(so_err)?;
    let ooc: Vec<i32> = res
        .out_of_control
        .iter()
        .map(|&idx| usize_to_i32(idx + 1))
        .collect();

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "t2", OwnedRealSexp::try_from_slice(&res.t2)?)?;
    out.set_name_and_value(1, "ucl", OwnedRealSexp::try_from_scalar(res.ucl)?)?;
    out.set_name_and_value(2, "out_of_control", OwnedIntegerSexp::try_from_slice(&ooc)?)?;
    out.set_name_and_value(3, "r", OwnedRealSexp::try_from_scalar(res.r)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_process_capability(
    data: RealSexp,
    lsl: f64,
    usl: f64,
    alpha: f64,
    target: Option<f64>,
    sigma_within: Option<f64>,
    df_within: Option<f64>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("data", data.as_slice())?;
    let lo = validate_scalar_f64(lsl, "lsl")?;
    let hi = validate_scalar_f64(usl, "usl")?;
    let tgt = opt_scalar_f64(target, "target")?;
    let sw_pair = match (
        opt_scalar_f64(sigma_within, "sigma_within")?,
        opt_scalar_f64(df_within, "df_within")?,
    ) {
        (Some(s), Some(df)) => Some((s, df)),
        (None, None) => None,
        _ => {
            return Err(savvy::Error::new(
                "`sigma_within` and `df_within` must either both be provided or both be NULL",
            ));
        }
    };
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = process_capability(xs, lo, hi, tgt, sw_pair, a).map_err(so_err)?;

    let mut out = OwnedListSexp::new(21, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_scalar(res.mean)?)?;
    out.set_name_and_value(
        1,
        "sigma_within",
        OwnedRealSexp::try_from_scalar(res.sigma_within)?,
    )?;
    out.set_name_and_value(
        2,
        "sigma_overall",
        OwnedRealSexp::try_from_scalar(res.sigma_overall)?,
    )?;
    out.set_name_and_value(
        3,
        "df_within",
        OwnedRealSexp::try_from_scalar(res.df_within)?,
    )?;
    out.set_name_and_value(
        4,
        "df_overall",
        OwnedRealSexp::try_from_scalar(res.df_overall)?,
    )?;
    out.set_name_and_value(5, "cp", OwnedRealSexp::try_from_scalar(res.cp)?)?;
    out.set_name_and_value(6, "cpl", OwnedRealSexp::try_from_scalar(res.cpl)?)?;
    out.set_name_and_value(7, "cpu", OwnedRealSexp::try_from_scalar(res.cpu)?)?;
    out.set_name_and_value(8, "cpk", OwnedRealSexp::try_from_scalar(res.cpk)?)?;
    match res.cpm {
        Some(v) => out.set_name_and_value(9, "cpm", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(9, "cpm", NullSexp)?,
    }
    out.set_name_and_value(10, "pp", OwnedRealSexp::try_from_scalar(res.pp)?)?;
    out.set_name_and_value(11, "ppl", OwnedRealSexp::try_from_scalar(res.ppl)?)?;
    out.set_name_and_value(12, "ppu", OwnedRealSexp::try_from_scalar(res.ppu)?)?;
    out.set_name_and_value(13, "ppk", OwnedRealSexp::try_from_scalar(res.ppk)?)?;
    out.set_name_and_value(14, "cp_ci", conf_int_to_r(res.cp_ci)?)?;
    out.set_name_and_value(15, "pp_ci", conf_int_to_r(res.pp_ci)?)?;
    out.set_name_and_value(16, "cpk_ci_bissell", conf_int_to_r(res.cpk_ci_bissell)?)?;
    out.set_name_and_value(17, "cpl_ci_nct", conf_int_to_r(res.cpl_ci_nct)?)?;
    out.set_name_and_value(18, "cpu_ci_nct", conf_int_to_r(res.cpu_ci_nct)?)?;
    out.set_name_and_value(19, "cpk_ci_exact_nct", conf_int_to_r(res.cpk_ci_exact_nct)?)?;
    out.set_name_and_value(20, "ppk_ci_bissell", conf_int_to_r(res.ppk_ci_bissell)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_gage_rr_anova(
    measurements: RealSexp,
    n_parts: i32,
    n_operators: i32,
    n_replicates: i32,
    alpha_interaction: Option<f64>,
) -> savvy::Result<Sexp> {
    let ms = validate_finite_real_slice("measurements", measurements.as_slice())?;
    let np = validate_positive_usize(n_parts, "n_parts")?;
    let no = validate_positive_usize(n_operators, "n_operators")?;
    let nr = validate_positive_usize(n_replicates, "n_replicates")?;
    let ai = opt_scalar_f64(alpha_interaction, "alpha_interaction")?;
    let res = gage_rr_anova(ms, np, no, nr, ai).map_err(so_err)?;

    let mut out = OwnedListSexp::new(24, true)?;
    out.set_name_and_value(
        0,
        "n_parts",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_parts))?,
    )?;
    out.set_name_and_value(
        1,
        "n_operators",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_operators))?,
    )?;
    out.set_name_and_value(
        2,
        "n_replicates",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_replicates))?,
    )?;
    out.set_name_and_value(3, "ss_part", OwnedRealSexp::try_from_scalar(res.ss_part)?)?;
    out.set_name_and_value(
        4,
        "ss_operator",
        OwnedRealSexp::try_from_scalar(res.ss_operator)?,
    )?;
    out.set_name_and_value(
        5,
        "ss_interaction",
        OwnedRealSexp::try_from_scalar(res.ss_interaction)?,
    )?;
    out.set_name_and_value(
        6,
        "ss_repeatability",
        OwnedRealSexp::try_from_scalar(res.ss_repeatability)?,
    )?;
    out.set_name_and_value(7, "ms_part", OwnedRealSexp::try_from_scalar(res.ms_part)?)?;
    out.set_name_and_value(
        8,
        "ms_operator",
        OwnedRealSexp::try_from_scalar(res.ms_operator)?,
    )?;
    out.set_name_and_value(
        9,
        "ms_interaction",
        OwnedRealSexp::try_from_scalar(res.ms_interaction)?,
    )?;
    out.set_name_and_value(
        10,
        "ms_repeatability",
        OwnedRealSexp::try_from_scalar(res.ms_repeatability)?,
    )?;
    out.set_name_and_value(
        11,
        "f_interaction",
        OwnedRealSexp::try_from_scalar(res.f_interaction)?,
    )?;
    out.set_name_and_value(
        12,
        "p_interaction",
        OwnedRealSexp::try_from_scalar(res.p_interaction)?,
    )?;
    out.set_name_and_value(
        13,
        "interaction_pooled",
        scalar_bool(res.interaction_pooled)?,
    )?;
    out.set_name_and_value(
        14,
        "var_repeatability",
        OwnedRealSexp::try_from_scalar(res.var_repeatability)?,
    )?;
    out.set_name_and_value(
        15,
        "var_operator",
        OwnedRealSexp::try_from_scalar(res.var_operator)?,
    )?;
    out.set_name_and_value(
        16,
        "var_interaction",
        OwnedRealSexp::try_from_scalar(res.var_interaction)?,
    )?;
    out.set_name_and_value(
        17,
        "var_reproducibility",
        OwnedRealSexp::try_from_scalar(res.var_reproducibility)?,
    )?;
    out.set_name_and_value(18, "var_grr", OwnedRealSexp::try_from_scalar(res.var_grr)?)?;
    out.set_name_and_value(
        19,
        "var_part",
        OwnedRealSexp::try_from_scalar(res.var_part)?,
    )?;
    out.set_name_and_value(
        20,
        "var_total",
        OwnedRealSexp::try_from_scalar(res.var_total)?,
    )?;
    out.set_name_and_value(21, "pct_grr", OwnedRealSexp::try_from_scalar(res.pct_grr)?)?;
    out.set_name_and_value(
        22,
        "pct_contribution",
        OwnedRealSexp::try_from_scalar(res.pct_contribution)?,
    )?;
    out.set_name_and_value(
        23,
        "ndc",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.ndc))?,
    )?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Group 22: Track 4 Optimal Transport & Kernel Distances (7 symbols)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_stats_energy_distance_1d(
    u: RealSexp,
    v: RealSexp,
    u_weights: Option<RealSexp>,
    v_weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let us = validate_finite_real_slice("u", u.as_slice())?;
    let vs = validate_finite_real_slice("v", v.as_slice())?;
    let uw = match &u_weights {
        Some(w) => Some(validate_finite_real_slice("u_weights", w.as_slice())?),
        None => None,
    };
    let vw = match &v_weights {
        Some(w) => Some(validate_finite_real_slice("v_weights", w.as_slice())?),
        None => None,
    };
    let val = energy_distance_1d(us, vs, uw, vw).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_energy_distance_test(
    x: RealSexp,
    y: RealSexp,
    n_permutations: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let xm = real_matrix_as_mat_ref(&x, "x")?;
    let ym = real_matrix_as_mat_ref(&y, "y")?;
    let np = validate_nonneg_usize(n_permutations, "n_permutations")?;
    let sv = validate_seed(seed)?;
    let res = energy_distance_test(xm, ym, np, sv).map_err(so_err)?;

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "energy_distance",
        OwnedRealSexp::try_from_scalar(res.energy_distance)?,
    )?;
    out.set_name_and_value(
        1,
        "e_statistic",
        OwnedRealSexp::try_from_scalar(res.e_statistic)?,
    )?;
    out.set_name_and_value(
        2,
        "t_statistic",
        OwnedRealSexp::try_from_scalar(res.t_statistic)?,
    )?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        4,
        "n_x",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_x))?,
    )?;
    out.set_name_and_value(
        5,
        "n_y",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_y))?,
    )?;
    out.set_name_and_value(
        6,
        "dim",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.dim))?,
    )?;
    out.set_name_and_value(
        7,
        "n_permutations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_permutations))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_mmd_u2(
    x: RealSexp,
    y: RealSexp,
    kernel: &str,
    degree: i32,
    gamma: f64,
    coef0: f64,
    sigma: Option<f64>,
) -> savvy::Result<Sexp> {
    let xm = real_matrix_as_mat_ref(&x, "x")?;
    let ym = real_matrix_as_mat_ref(&y, "y")?;
    let k = parse_mmd_kernel(kernel, sigma, degree, gamma, coef0)?;
    let val = mmd_u2(xm, ym, k).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_mmd_test(
    x: RealSexp,
    y: RealSexp,
    kernel: &str,
    degree: i32,
    gamma: f64,
    coef0: f64,
    method: &str,
    n_permutations: i32,
    seed: i32,
    sigma: Option<f64>,
) -> savvy::Result<Sexp> {
    let xm = real_matrix_as_mat_ref(&x, "x")?;
    let ym = real_matrix_as_mat_ref(&y, "y")?;
    let k = parse_mmd_kernel(kernel, sigma, degree, gamma, coef0)?;
    let meth = parse_mmd_null_method(method, n_permutations, seed)?;
    let res = mmd_test(xm, ym, k, meth).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "mmd_u2", OwnedRealSexp::try_from_scalar(res.mmd_u2)?)?;
    out.set_name_and_value(1, "mmd_b2", OwnedRealSexp::try_from_scalar(res.mmd_b2)?)?;
    out.set_name_and_value(
        2,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(3, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    match res.bandwidth {
        Some(v) => out.set_name_and_value(4, "bandwidth", OwnedRealSexp::try_from_scalar(v)?)?,
        None => out.set_name_and_value(4, "bandwidth", NullSexp)?,
    }
    out.set_name_and_value(
        5,
        "n_x",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_x))?,
    )?;
    out.set_name_and_value(
        6,
        "n_y",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_y))?,
    )?;
    out.set_name_and_value(
        7,
        "dim",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.dim))?,
    )?;
    out.set_name_and_value(
        8,
        "method",
        OwnedStringSexp::try_from_scalar(mmd_null_method_str(res.method))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_wasserstein_1d(
    u: RealSexp,
    v: RealSexp,
    p: f64,
    u_weights: Option<RealSexp>,
    v_weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let us = validate_finite_real_slice("u", u.as_slice())?;
    let vs = validate_finite_real_slice("v", v.as_slice())?;
    let pv = validate_scalar_f64(p, "p")?;
    let uw = match &u_weights {
        Some(w) => Some(validate_finite_real_slice("u_weights", w.as_slice())?),
        None => None,
    };
    let vw = match &v_weights {
        Some(w) => Some(validate_finite_real_slice("v_weights", w.as_slice())?),
        None => None,
    };
    let val = wasserstein_1d(us, vs, pv, uw, vw).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_stats_sinkhorn_ot(
    a: RealSexp,
    b: RealSexp,
    cost: RealSexp,
    reg: f64,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let av = validate_finite_real_slice("a", a.as_slice())?;
    let bv = validate_finite_real_slice("b", b.as_slice())?;
    let cm = real_matrix_as_mat_ref(&cost, "cost")?;
    let r = validate_scalar_f64(reg, "reg")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let tl = validate_scalar_f64(tol, "tol")?;
    let cfg = SinkhornConfig::new(r).with_max_iter(mi).with_tol(tl);
    let res = sinkhorn_ot(av, bv, cm, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "plan", mat_to_r_matrix(res.plan.as_ref(), None, None)?)?;
    out.set_name_and_value(
        1,
        "transport_cost",
        OwnedRealSexp::try_from_scalar(res.transport_cost)?,
    )?;
    out.set_name_and_value(
        2,
        "regularized_cost",
        OwnedRealSexp::try_from_scalar(res.regularized_cost)?,
    )?;
    out.set_name_and_value(3, "f_dual", OwnedRealSexp::try_from_slice(&res.f_dual)?)?;
    out.set_name_and_value(4, "g_dual", OwnedRealSexp::try_from_slice(&res.g_dual)?)?;
    out.set_name_and_value(
        5,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(6, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(
        7,
        "marginal_error",
        OwnedRealSexp::try_from_scalar(res.marginal_error)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_stats_sinkhorn_divergence(
    a: RealSexp,
    b: RealSexp,
    cost_ab: RealSexp,
    cost_aa: RealSexp,
    cost_bb: RealSexp,
    reg: f64,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let av = validate_finite_real_slice("a", a.as_slice())?;
    let bv = validate_finite_real_slice("b", b.as_slice())?;
    let cab = real_matrix_as_mat_ref(&cost_ab, "cost_ab")?;
    let caa = real_matrix_as_mat_ref(&cost_aa, "cost_aa")?;
    let cbb = real_matrix_as_mat_ref(&cost_bb, "cost_bb")?;
    let r = validate_scalar_f64(reg, "reg")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let tl = validate_scalar_f64(tol, "tol")?;
    let cfg = SinkhornConfig::new(r).with_max_iter(mi).with_tol(tl);
    let res = sinkhorn_divergence(av, bv, cab, caa, cbb, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "divergence",
        OwnedRealSexp::try_from_scalar(res.divergence)?,
    )?;
    out.set_name_and_value(1, "ot_ab", OwnedRealSexp::try_from_scalar(res.ot_ab)?)?;
    out.set_name_and_value(2, "ot_aa", OwnedRealSexp::try_from_scalar(res.ot_aa)?)?;
    out.set_name_and_value(3, "ot_bb", OwnedRealSexp::try_from_scalar(res.ot_bb)?)?;
    out.set_name_and_value(4, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(
        5,
        "marginal_error",
        OwnedRealSexp::try_from_scalar(res.marginal_error)?,
    )?;
    Ok(out.into())
}
