//! Conversions between StatOxide core types and R `SEXP` values via `savvy`.

#![forbid(unsafe_code)]

use savvy::{
    NullSexp, OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp,
    StringSexp,
};
use so_core::{
    Alternative, ConfInt, HacKernel, HypothesisTest, MissingPolicy, SoError, VcovKind, WeightKind,
    Weights,
};
use so_learners::{ClassifierFactory, LearnerSpec, RegressorFactory};
use so_linalg::MatRef;
use so_reg::{GlmFamily, GlmLink, ScaleMethod};

use crate::na_bridge::{
    extract_real_vec_for_policy, validate_finite_real_slice, validate_scalar_f64,
};

/// Convert a native [`SoError`] into a `savvy::Error` (surfaced cleanly via `Rf_errorcall`).
pub(crate) fn so_err(err: SoError) -> savvy::Error {
    savvy::Error::new(err.to_string())
}

/// Convert a [`WeightKind`] discriminant into its canonical lowercase R label.
pub(crate) fn weight_kind_label(kind: WeightKind) -> &'static str {
    match kind {
        WeightKind::Uniform => "uniform",
        WeightKind::Frequency => "frequency",
        WeightKind::Analytic => "analytic",
        WeightKind::Sampling => "sampling",
    }
}

/// Parse optional `weights` values and optional `weight_type` string into typed [`so_core::Weights`].
///
/// Supports all four ADR-005 variants:
/// - `"uniform"` (`"none"`): requires `weights` to be `None` or all-`1.0` unit weights.
/// - `"frequency"` (`"fweight"`, `"freq"`): exact integer replication counts.
/// - `"analytic"` (`"aweight"`, `"precision"`): inverse-variance precision weights (default when
///   `weights` is provided and `weight_type` is omitted).
/// - `"sampling"` (`"pweight"`, `"survey"`): inverse-probability survey weights.
pub(crate) fn parse_weights(
    weights: Option<Vec<f64>>,
    weight_type: Option<&str>,
) -> savvy::Result<Weights> {
    match (weights, weight_type.map(str::to_ascii_lowercase)) {
        (None, None) => Ok(Weights::Uniform),
        (None, Some(ref wt)) if matches!(wt.as_str(), "uniform" | "none") => Ok(Weights::Uniform),
        (None, Some(wt)) => Err(savvy::Error::new(format!(
            "weight_type = '{wt}' requires non-NULL `weights`"
        ))),
        (Some(w), None) => Ok(Weights::Analytic(w)),
        (Some(w), Some(wt)) => match wt.as_str() {
            "uniform" => {
                if !w.is_empty() && w.iter().all(|&v| v == 1.0) {
                    Ok(Weights::Uniform)
                } else {
                    Err(savvy::Error::new(
                        "weight_type = 'uniform' requires omitting `weights` or passing all-1.0 unit weights; use weight_type = 'analytic', 'frequency', or 'sampling'",
                    ))
                }
            }
            "analytic" | "aweight" | "precision" => Ok(Weights::Analytic(w)),
            "frequency" | "fweight" | "freq" => Ok(Weights::Frequency(w)),
            "sampling" | "pweight" | "survey" => Ok(Weights::Sampling(w)),
            other => Err(savvy::Error::new(format!(
                "invalid weight_type `{other}` (expected 'uniform', 'analytic', 'frequency', or 'sampling')"
            ))),
        },
    }
}

/// Extract optional R `weights` vector under `policy` and parse with optional `weight_type`
/// into typed [`so_core::Weights`].
///
/// Rejects `±Inf` under all policies while preserving `NA_real_` / `NaN` as canonical `f64::NAN`
/// under `MissingPolicy::Omit` / `Propagate` for downstream listwise alignment.
pub(crate) fn extract_opt_weights(
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
    policy: MissingPolicy,
) -> savvy::Result<Weights> {
    let w_opt = match weights {
        None => None,
        Some(r) => Some(extract_real_vec_for_policy(&r, "weights", policy)?),
    };
    parse_weights(w_opt, weight_type)
}

/// Parse an R alternative hypothesis string (`"two.sided"`, `"less"`, `"greater"`).
pub(crate) fn parse_alternative(alt: &str) -> savvy::Result<Alternative> {
    match alt.to_ascii_lowercase().as_str() {
        "two.sided" | "two_sided" | "two-sided" => Ok(Alternative::TwoSided),
        "less" | "lower" => Ok(Alternative::Less),
        "greater" | "upper" => Ok(Alternative::Greater),
        other => Err(savvy::Error::new(format!(
            "invalid alternative `{other}` (expected 'two.sided', 'less', or 'greater')"
        ))),
    }
}

/// Parse an optional HAC kernel name string.
pub(crate) fn parse_hac_kernel(name: &str) -> savvy::Result<HacKernel> {
    match name.to_ascii_lowercase().as_str() {
        "bartlett" | "newey_west" | "newey-west" => Ok(HacKernel::Bartlett),
        "parzen" => Ok(HacKernel::Parzen),
        "quadratic_spectral" | "quadratic-spectral" | "qs" => Ok(HacKernel::QuadraticSpectral),
        other => Err(savvy::Error::new(format!(
            "invalid HAC kernel `{other}` (expected 'bartlett', 'parzen', or 'quadratic_spectral')"
        ))),
    }
}

/// Parse a `vcov` type specification string into [`VcovKind`] with explicit HAC kernel,
/// small-sample correction, and bootstrap parameters.
///
/// When `small_sample_correction` is `None`, HAC estimators default to `false` (asymptotic
/// Newey-West / Andrews scaling) while clustered estimators default to `true`.
pub(crate) fn parse_vcov_kind_ext(
    vcov_type: &str,
    hac_kernel: HacKernel,
    lags: Option<usize>,
    n_groups: usize,
    small_sample_correction: Option<bool>,
    n_boot: usize,
    seed: u64,
) -> savvy::Result<VcovKind> {
    let hac_ssc = small_sample_correction.unwrap_or(false);
    let cluster_ssc = small_sample_correction.unwrap_or(true);
    match vcov_type.to_ascii_lowercase().as_str() {
        "ols" | "iid" | "classical" | "homoskedastic" | "nonrobust" => Ok(VcovKind::Homoskedastic),
        "hc0" => Ok(VcovKind::HC0),
        "hc1" => Ok(VcovKind::HC1),
        "hc2" => Ok(VcovKind::HC2),
        "hc3" => Ok(VcovKind::HC3),
        "hc4" => Ok(VcovKind::HC4),
        "hac" | "nw" | "newey_west" | "newey-west" => Ok(VcovKind::HAC {
            kernel: hac_kernel,
            lags,
            small_sample_correction: hac_ssc,
        }),
        "hac_parzen" => Ok(VcovKind::HAC {
            kernel: HacKernel::Parzen,
            lags,
            small_sample_correction: hac_ssc,
        }),
        "hac_qs" => Ok(VcovKind::HAC {
            kernel: HacKernel::QuadraticSpectral,
            lags,
            small_sample_correction: hac_ssc,
        }),
        "cluster" | "clustered" | "cl" => Ok(VcovKind::Clustered {
            groups: n_groups,
            small_sample_correction: cluster_ssc,
        }),
        "driscoll_kraay" | "driscoll-kraay" | "driscollkraay" | "dk" => {
            Ok(VcovKind::DriscollKraay { lags })
        }
        "bootstrap" | "boot" => Ok(VcovKind::Bootstrap { n_boot, seed }),
        other => Err(savvy::Error::new(format!(
            "invalid vcov type `{other}` (expected 'OLS', 'HC0', 'HC1', 'HC2', 'HC3', 'HC4', 'HAC', 'Cluster', 'DriscollKraay', or 'Bootstrap')"
        ))),
    }
}

/// Parse a `vcov` type specification string into [`VcovKind`].
pub(crate) fn parse_vcov_kind(
    vcov_type: &str,
    lags: Option<usize>,
    n_groups: usize,
) -> savvy::Result<VcovKind> {
    parse_vcov_kind_ext(
        vcov_type,
        HacKernel::Bartlett,
        lags,
        n_groups,
        None,
        500,
        42,
    )
}

/// Parse a GLM family name string into [`GlmFamily`] with explicit dispersion/variance power parameters.
pub(crate) fn parse_glm_family_ext(
    family: &str,
    nb_alpha: f64,
    tweedie_power: f64,
) -> savvy::Result<GlmFamily> {
    match family.to_ascii_lowercase().as_str() {
        "gaussian" | "normal" => Ok(GlmFamily::Gaussian),
        "binomial" | "bernoulli" => Ok(GlmFamily::Binomial),
        "poisson" => Ok(GlmFamily::Poisson),
        "gamma" => Ok(GlmFamily::Gamma),
        "inverse.gaussian" | "inverse_gaussian" | "inverse-gaussian" | "inversegaussian"
        | "invgauss" => Ok(GlmFamily::InverseGaussian),
        "negative.binomial" | "negative_binomial" | "negative-binomial" | "negbin" | "nb"
        | "nb2" => Ok(GlmFamily::NegativeBinomial { alpha: nb_alpha }),
        "tweedie" => Ok(GlmFamily::Tweedie {
            var_power: tweedie_power,
        }),
        "quasipoisson" | "quasi_poisson" => Ok(GlmFamily::QuasiPoisson),
        "quasibinomial" | "quasi_binomial" => Ok(GlmFamily::QuasiBinomial),
        other => Err(savvy::Error::new(format!(
            "invalid GLM family `{other}` (expected 'gaussian', 'binomial', 'poisson', 'gamma', 'inverse.gaussian', 'negbin', 'tweedie', 'quasipoisson', or 'quasibinomial')"
        ))),
    }
}

/// Parse a GLM family name string into [`GlmFamily`] using default dispersion/power parameters.
pub(crate) fn parse_glm_family(family: &str) -> savvy::Result<GlmFamily> {
    parse_glm_family_ext(family, 1.0, 1.5)
}

/// Parse an optional GLM link name string and optional power exponent into [`GlmLink`].
pub(crate) fn parse_glm_link_ext(link: &str, link_power: Option<f64>) -> savvy::Result<GlmLink> {
    let lower = link.to_ascii_lowercase();
    if let Some(inner) = lower
        .strip_prefix("power(")
        .and_then(|s| s.strip_suffix(')'))
    {
        if link_power.is_some() {
            return Err(savvy::Error::new(
                "do not pass `link_power` together with inline `power(p)` link string",
            ));
        }
        let p = inner
            .trim()
            .parse::<f64>()
            .map_err(|_| savvy::Error::new(format!("invalid GLM power link exponent `{inner}`")))?;
        return Ok(GlmLink::Power(p));
    }
    if lower == "power" {
        let p = link_power.ok_or_else(|| {
            savvy::Error::new("link = 'power' requires `link_power` (finite numeric exponent)")
        })?;
        return Ok(GlmLink::Power(p));
    }
    if link_power.is_some() {
        return Err(savvy::Error::new(format!(
            "`link_power` is only valid when link = 'power' or link = NULL, got link = '{link}'"
        )));
    }
    match lower.as_str() {
        "identity" => Ok(GlmLink::Identity),
        "log" => Ok(GlmLink::Log),
        "logit" => Ok(GlmLink::Logit),
        "probit" => Ok(GlmLink::Probit),
        "cloglog" => Ok(GlmLink::CLogLog),
        "inverse" | "reciprocal" => Ok(GlmLink::Inverse),
        "1/mu^2" | "inverse_squared" | "inverse-squared" | "inversesquared" | "inv_sq"
        | "inverse_power" => Ok(GlmLink::InverseSquared),
        "sqrt" => Ok(GlmLink::Sqrt),
        other => Err(savvy::Error::new(format!(
            "invalid GLM link `{other}` (expected 'identity', 'log', 'logit', 'probit', 'cloglog', 'inverse', '1/mu^2', 'sqrt', or 'power')"
        ))),
    }
}

/// Parse a GLM link name string into [`GlmLink`] (supporting inline `"power(p)"`).
pub(crate) fn parse_glm_link(link: &str) -> savvy::Result<GlmLink> {
    parse_glm_link_ext(link, None)
}

/// Resolve an optional GLM link string + optional `link_power` into `Option<GlmLink>`.
pub(crate) fn resolve_glm_link(
    link: Option<&str>,
    link_power: Option<f64>,
) -> savvy::Result<Option<GlmLink>> {
    match (link, link_power) {
        (Some(lk), None) if !lk.is_empty() => Ok(Some(parse_glm_link(lk)?)),
        (Some(lk), Some(p)) if !lk.is_empty() => Ok(Some(parse_glm_link_ext(lk, Some(p))?)),
        (_, Some(p)) => Ok(Some(GlmLink::Power(p))),
        (_, None) => Ok(None),
    }
}

/// Parse a GLM dispersion scale method (`"auto"`, `"pearson"`, `"deviance"`, or positive numeric string).
pub(crate) fn parse_scale_method(name: &str) -> savvy::Result<ScaleMethod> {
    match name.to_ascii_lowercase().as_str() {
        "auto" => Ok(ScaleMethod::Auto),
        "pearson" | "x2" => Ok(ScaleMethod::Pearson),
        "deviance" | "dev" => Ok(ScaleMethod::Deviance),
        other => {
            if let Ok(val) = other.parse::<f64>() {
                let v = validate_scalar_f64(val, "scale_method")?;
                return Ok(ScaleMethod::Fixed(v));
            }
            Err(savvy::Error::new(format!(
                "invalid scale_method `{other}` (expected 'auto', 'pearson', 'deviance', or numeric string)"
            )))
        }
    }
}

/// Convert a slice of `f64` into a named R `numeric` vector.
pub(crate) fn named_real_vec(values: &[f64], names: &[String]) -> savvy::Result<Sexp> {
    let mut out = OwnedRealSexp::try_from_slice(values)?;
    if names.len() == values.len() {
        out.set_names(names)?;
    }
    Ok(out.into())
}

/// Convert a slice of `bool` into a named R `logical` vector.
pub(crate) fn named_bool_vec(values: &[bool], names: &[String]) -> savvy::Result<Sexp> {
    let mut out = OwnedLogicalSexp::try_from_slice(values)?;
    if names.len() == values.len() {
        out.set_names(names)?;
    }
    Ok(out.into())
}

/// Convert a column-major `MatRef<'_, f64>` into an R `matrix` with optional `dimnames`.
pub(crate) fn mat_to_r_matrix(
    mat: MatRef<'_, f64>,
    rownames: Option<&[String]>,
    colnames: Option<&[String]>,
) -> savvy::Result<Sexp> {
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

    if rownames.is_some() || colnames.is_some() {
        let mut dimnames = OwnedListSexp::new(2, false)?;
        match rownames {
            Some(rn) => {
                let rn_sexp = OwnedStringSexp::try_from_slice(rn)?;
                dimnames.set_value(0, rn_sexp)?;
            }
            None => {
                dimnames.set_value(0, NullSexp)?;
            }
        }
        match colnames {
            Some(cn) => {
                let cn_sexp = OwnedStringSexp::try_from_slice(cn)?;
                dimnames.set_value(1, cn_sexp)?;
            }
            None => {
                dimnames.set_value(1, NullSexp)?;
            }
        }
        out.set_attrib("dimnames", dimnames.into())?;
    }

    Ok(out.into())
}

/// Build an R 2-column confidence interval matrix matching `stats::confint` labels.
pub(crate) fn confint_matrix(
    names: &[String],
    lower: &[f64],
    upper: &[f64],
    level: f64,
) -> savvy::Result<Sexp> {
    let p = names.len();
    let mut out = OwnedRealSexp::new(p * 2)?;
    {
        let buf = out.as_mut_slice();
        buf[..p].copy_from_slice(&lower[..p]);
        buf[p..(2 * p)].copy_from_slice(&upper[..p]);
    }
    out.set_dim(&[p, 2])?;

    let alpha = 1.0 - level;
    let lo_pct = format!("{:.1} %", 100.0 * (alpha * 0.5));
    let hi_pct = format!("{:.1} %", 100.0 * (1.0 - alpha * 0.5));
    let col_labels = [lo_pct, hi_pct];

    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, OwnedStringSexp::try_from_slice(names)?)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(&col_labels)?)?;
    out.set_attrib("dimnames", dimnames.into())?;
    Ok(out.into())
}

/// Convert a slice of [`ConfInt`] values into an R `p x 2` numeric confidence interval matrix.
pub(crate) fn conf_ints_to_r_matrix(
    cis: &[ConfInt],
    names: Option<&[String]>,
) -> savvy::Result<Sexp> {
    let p = cis.len();
    let mut out = OwnedRealSexp::new(p * 2)?;
    {
        let buf = out.as_mut_slice();
        for (i, ci) in cis.iter().enumerate() {
            buf[i] = ci.lower;
            buf[p + i] = ci.upper;
        }
    }
    out.set_dim(&[p, 2])?;

    let col_labels = match cis.first() {
        Some(ci) if ci.level.is_finite() && ci.level > 0.0 && ci.level < 1.0 => {
            let alpha = 1.0 - ci.level;
            [
                format!("{:.1} %", 100.0 * (alpha * 0.5)),
                format!("{:.1} %", 100.0 * (1.0 - alpha * 0.5)),
            ]
        }
        _ => ["lower".to_owned(), "upper".to_owned()],
    };

    let mut dimnames = OwnedListSexp::new(2, false)?;
    match names {
        Some(rn) if rn.len() == p => {
            dimnames.set_value(0, OwnedStringSexp::try_from_slice(rn)?)?;
        }
        _ => {
            dimnames.set_value(0, NullSexp)?;
        }
    }
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(&col_labels)?)?;
    out.set_attrib("dimnames", dimnames.into())?;
    Ok(out.into())
}

/// Convert a [`HypothesisTest`] into a structured named R `list`.
pub(crate) fn hypothesis_test_to_r(ht: HypothesisTest) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "test_name",
        OwnedStringSexp::try_from_scalar(&ht.test_name)?,
    )?;
    out.set_name_and_value(
        1,
        "statistic",
        OwnedRealSexp::try_from_scalar(ht.statistic)?,
    )?;
    out.set_name_and_value(2, "p_value", OwnedRealSexp::try_from_scalar(ht.p_value)?)?;
    match ht.df {
        Some(df) => out.set_name_and_value(3, "df", OwnedRealSexp::try_from_scalar(df)?)?,
        None => out.set_name_and_value(3, "df", NullSexp)?,
    }
    out.set_name_and_value(
        4,
        "alternative",
        OwnedStringSexp::try_from_scalar(ht.alternative.to_string())?,
    )?;
    match ht.estimate {
        Some(est) => out.set_name_and_value(5, "estimate", OwnedRealSexp::try_from_scalar(est)?)?,
        None => out.set_name_and_value(5, "estimate", NullSexp)?,
    }
    match ht.null_value {
        Some(nv) => out.set_name_and_value(6, "null_value", OwnedRealSexp::try_from_scalar(nv)?)?,
        None => out.set_name_and_value(6, "null_value", NullSexp)?,
    }
    match ht.conf_int {
        Some(ci) => out.set_name_and_value(7, "conf_int", conf_int_to_r(ci)?)?,
        None => out.set_name_and_value(7, "conf_int", NullSexp)?,
    }
    Ok(out.into())
}

/// Convert a [`ConfInt`] into a 2-element R numeric vector with `"conf.level"` attribute.
pub(crate) fn conf_int_to_r(ci: ConfInt) -> savvy::Result<Sexp> {
    let mut vec = OwnedRealSexp::try_from_slice([ci.lower, ci.upper])?;
    vec.set_attrib(
        "conf.level",
        OwnedRealSexp::try_from_scalar(ci.level)?.into(),
    )?;
    Ok(vec.into())
}

/// Extract an optional `Vec<String>` from an `Option<StringSexp>`.
pub(crate) fn opt_string_vec(sexp: Option<StringSexp>) -> Option<Vec<String>> {
    sexp.map(|s| s.iter().map(str::to_owned).collect())
}

/// Validate confidence level `level in (0, 1)` and return `alpha = 1 - level`.
pub(crate) fn level_to_alpha(level: f64) -> savvy::Result<f64> {
    if !level.is_finite() || level <= 0.0 || level >= 1.0 {
        return Err(savvy::Error::new(format!(
            "confidence level must be finite and strictly inside (0, 1), got {level}"
        )));
    }
    Ok(1.0 - level)
}

/// Helper to create a scalar R logical SEXP.
pub(crate) fn scalar_bool(v: bool) -> savvy::Result<Sexp> {
    Ok(OwnedLogicalSexp::try_from_scalar(v)?.into())
}

/// Saturating `usize -> i32` conversion for R integer counts.
pub(crate) fn usize_to_i32(v: usize) -> i32 {
    i32::try_from(v).unwrap_or(i32::MAX)
}

/// Extract an optional finite `Vec<f64>` from an `Option<RealSexp>`.
pub(crate) fn opt_real_vec(sexp: Option<RealSexp>, name: &str) -> savvy::Result<Option<Vec<f64>>> {
    match sexp {
        None => Ok(None),
        Some(r) => {
            let s = validate_finite_real_slice(name, r.as_slice())?;
            Ok(Some(s.to_vec()))
        }
    }
}

/// Parse a string nuisance regressor specification into a `so-learners` [`RegressorFactory`].
pub(crate) fn parse_regressor_factory(
    name: &str,
    seed: u64,
) -> savvy::Result<Box<dyn RegressorFactory>> {
    let spec = match name.to_ascii_lowercase().as_str() {
        "ridge" | "ridge_cv" => LearnerSpec::ridge_cv(),
        "lasso" | "lasso_cv" => LearnerSpec::lasso_cv(),
        "elastic_net" | "elastic_net_cv" | "enet" => LearnerSpec::elastic_net_cv(0.5),
        "spline_gam" | "gam" => LearnerSpec::spline_gam(),
        "tree" | "decision_tree" => LearnerSpec::decision_tree(6),
        "rf" | "random_forest" => {
            let mut cfg = so_learners::ForestConfig {
                n_trees: 50,
                seed,
                ..so_learners::ForestConfig::default()
            };
            cfg.honesty = false;
            LearnerSpec::RandomForest(cfg)
        }
        "honest_rf" | "honest_forest" => {
            let mut cfg = so_learners::ForestConfig::honest(50);
            cfg.seed = seed;
            LearnerSpec::HonestForest(cfg)
        }
        "gbdt" | "hist_gbdt" => {
            let cfg = so_learners::GbdtConfig {
                n_estimators: 50,
                seed,
                ..so_learners::GbdtConfig::default()
            };
            LearnerSpec::HistGbdt(cfg)
        }
        other => {
            return Err(savvy::Error::new(format!(
                "invalid nuisance regressor `{other}` (expected 'ridge', 'lasso', 'elastic_net', 'spline_gam', 'tree', 'rf', 'honest_rf', or 'gbdt')"
            )));
        }
    };
    spec.into_regressor().map_err(so_err)
}

/// Parse a string nuisance classifier specification into a `so-learners` [`ClassifierFactory`].
pub(crate) fn parse_classifier_factory(
    name: &str,
    seed: u64,
) -> savvy::Result<Box<dyn ClassifierFactory>> {
    let spec = match name.to_ascii_lowercase().as_str() {
        "logit" | "logistic" | "penalized_logit" => LearnerSpec::penalized_logit(0.0),
        "lasso_logit" => LearnerSpec::penalized_logit(1.0),
        "spline_gam" | "gam" => LearnerSpec::spline_gam(),
        "tree" | "decision_tree" => LearnerSpec::decision_tree(6),
        "rf" | "random_forest" => {
            let mut cfg = so_learners::ForestConfig {
                n_trees: 50,
                seed,
                ..so_learners::ForestConfig::default()
            };
            cfg.honesty = false;
            LearnerSpec::RandomForest(cfg)
        }
        "honest_rf" | "honest_forest" => {
            let mut cfg = so_learners::ForestConfig::honest(50);
            cfg.seed = seed;
            LearnerSpec::HonestForest(cfg)
        }
        "gbdt" | "hist_gbdt" => {
            let cfg = so_learners::GbdtConfig {
                loss: so_learners::GbdtLoss::LogLoss,
                n_estimators: 50,
                seed,
                ..so_learners::GbdtConfig::default()
            };
            LearnerSpec::HistGbdt(cfg)
        }
        other => {
            return Err(savvy::Error::new(format!(
                "invalid nuisance classifier `{other}` (expected 'logit', 'lasso_logit', 'spline_gam', 'tree', 'rf', 'honest_rf', or 'gbdt')"
            )));
        }
    };
    spec.into_classifier().map_err(so_err)
}

/// Convert a 3D nested `Vec<Vec<Vec<f64>>>` (`[d0][d1][d2]`) into an R column-major 3D array.
pub(crate) fn vec3_to_r_array(data: &[Vec<Vec<f64>>]) -> savvy::Result<Sexp> {
    let d0 = data.len();
    let d1 = data.first().map_or(0, Vec::len);
    let d2 = data.first().and_then(|c| c.first()).map_or(0, Vec::len);
    let mut out = OwnedRealSexp::new(d0 * d1 * d2)?;
    {
        let buf = out.as_mut_slice();
        for k in 0..d2 {
            for j in 0..d1 {
                for i in 0..d0 {
                    buf[i + d0 * (j + d1 * k)] = data[i][j][k];
                }
            }
        }
    }
    out.set_dim(&[d0, d1, d2])?;
    Ok(out.into())
}

/// Convert a 2D nested `Vec<Vec<f64>>` (`[nrow][ncol]`) into an R column-major numeric matrix.
pub(crate) fn rows_to_r_matrix(rows: &[Vec<f64>]) -> savvy::Result<Sexp> {
    let nrow = rows.len();
    let ncol = rows.first().map_or(0, Vec::len);
    let mut out = OwnedRealSexp::new(nrow * ncol)?;
    {
        let buf = out.as_mut_slice();
        for j in 0..ncol {
            for i in 0..nrow {
                buf[j * nrow + i] = rows[i][j];
            }
        }
    }
    out.set_dim(&[nrow, ncol])?;
    Ok(out.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_weights_handles_all_four_variants_and_errors() {
        assert_eq!(parse_weights(None, None).ok(), Some(Weights::Uniform));
        assert_eq!(
            parse_weights(None, Some("uniform")).ok(),
            Some(Weights::Uniform)
        );
        assert_eq!(
            parse_weights(Some(vec![1.0, 1.0]), Some("uniform")).ok(),
            Some(Weights::Uniform)
        );
        assert!(parse_weights(Some(vec![1.0, 2.0]), Some("uniform")).is_err());
        assert!(parse_weights(None, Some("sampling")).is_err());

        assert_eq!(
            parse_weights(Some(vec![0.5, 1.5]), None).ok(),
            Some(Weights::Analytic(vec![0.5, 1.5]))
        );
        assert_eq!(
            parse_weights(Some(vec![0.5, 1.5]), Some("analytic")).ok(),
            Some(Weights::Analytic(vec![0.5, 1.5]))
        );
        assert_eq!(
            parse_weights(Some(vec![0.5, 1.5]), Some("aweight")).ok(),
            Some(Weights::Analytic(vec![0.5, 1.5]))
        );
        assert_eq!(
            parse_weights(Some(vec![2.0, 3.0]), Some("frequency")).ok(),
            Some(Weights::Frequency(vec![2.0, 3.0]))
        );
        assert_eq!(
            parse_weights(Some(vec![2.0, 3.0]), Some("fweight")).ok(),
            Some(Weights::Frequency(vec![2.0, 3.0]))
        );
        assert_eq!(
            parse_weights(Some(vec![1.2, 0.8]), Some("sampling")).ok(),
            Some(Weights::Sampling(vec![1.2, 0.8]))
        );
        assert_eq!(
            parse_weights(Some(vec![1.2, 0.8]), Some("pweight")).ok(),
            Some(Weights::Sampling(vec![1.2, 0.8]))
        );
        assert!(parse_weights(Some(vec![1.0]), Some("bogus")).is_err());

        assert_eq!(weight_kind_label(WeightKind::Uniform), "uniform");
        assert_eq!(weight_kind_label(WeightKind::Frequency), "frequency");
        assert_eq!(weight_kind_label(WeightKind::Analytic), "analytic");
        assert_eq!(weight_kind_label(WeightKind::Sampling), "sampling");
    }
}
