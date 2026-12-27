//! Statistical hypothesis tests, correlation, descriptive statistics, resampling,
//! KDE, online experimentation, and conformal prediction (`so-stats`).

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with statistical parameters"
)]

use savvy::{
    savvy, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp,
    OwnedStringSexp, RealSexp, Sexp, TypedSexp,
};
use so_core::SoRng;
use so_stats::{
    adaptive_prediction_sets, adjust_pvalues, anderson_darling_normal, anderson_darling_test,
    anderson_ksamp, anova_oneway, ansari_bradley_test, bartlett_test, binomial_test, bootstrap_ci,
    boxcox_llf, boxcox_transform, brunner_munzel, bws_test, chatterjee_xi, chi2_contingency,
    chi2_gof, cochran_q, cohens_kappa, corr_matrix, cov_matrix, covariance, cqr_intervals,
    cramer_von_mises_1samp, cramer_von_mises_2samp, cupac_lin_ab_test, cuped_ab_test,
    dagostino_pearson, describe, differential_entropy, distance_correlation,
    distance_correlation_u, dunnett_test, ecdf, epps_singleton_2samp, f_test_var, fisher_exact_2x2,
    fleiss_kappa, fligner_killeen_test, friedman_test, games_howell, group_sequential_bounds, hsic,
    huber_location, iqr, jackknife, jackknife_plus_intervals, jarque_bera, kendall_tau,
    kruskal_wallis, ks_1samp, ks_2samp, kurtosis, levene_test, lilliefors_test, mad,
    mann_whitney_u, mcnemar_test, mean, mean_abs_dev, median, meta_analysis, mood_median_test,
    mood_scale_test, msprt_normal, msprt_stream, odds_ratio_2x2, ols_1d, partial_correlation,
    pearson_r, permutation_test, power_two_proportions, power_two_sample_mean, proportion_confint,
    proportions_ztest, qn_scale, quantile, quantile_sorted, quantiles, r2_oos, rank_data,
    rank_gauss, ratio_metric_ab_test, relative_risk_2x2, romano_wolf_stepdown, runs_test,
    sample_size_log_rank, sample_size_two_proportions, sample_size_two_sample_mean,
    shannon_entropy, shapiro_wilk, sign_test, skewness, sn_scale, somers_d, spearman_r,
    split_conformal_regression, statistical_power, std_dev, studentized_range_sf, t_test_1samp,
    t_test_ind, t_test_rel, tost_ind, trimmed_mean, tukey_hsd, variance, weighted_mean,
    weighted_variance, weighted_zscore, welch_anova, wilcoxon_signed_rank, winsorize,
    winsorize_bounds, wls_1d, yeojohnson_llf, yeojohnson_transform, z_test_1samp, z_test_2samp,
    zscore, AdDistribution, AlphaSpending, BandwidthRule, BootstrapMethod, BoxCoxResult,
    ConformalIntervals, CupedResult, DiffEntropyMethod, KappaResult, KappaWeights, Kde1d, KdeNd,
    KendallVariant, KernelKind, LeveneCenter, LillieforsDist, MetaMethod, MultipleTestingMethod,
    Ols1dResult, PermutationKind, PostHocComparison, PropCiMethod, QuantileMethod, TieMethod,
    WeightedStatsConfig, WilcoxonZeroMethod,
};

use crate::convert::{
    conf_int_to_r, extract_opt_weights, hypothesis_test_to_r, mat_to_r_matrix, parse_alternative,
    scalar_bool, so_err, usize_to_i32, weight_kind_label,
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
