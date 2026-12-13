//! Statistical hypothesis tests, correlation, and descriptive statistics (`so-stats`).

use savvy::{savvy, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, RealSexp, Sexp};
use so_stats::{
    describe, ks_2samp, pearson_r, shapiro_wilk, spearman_r, t_test_1samp, t_test_ind, t_test_rel,
};

use crate::convert::{hypothesis_test_to_r, parse_alternative, so_err};
use crate::na_bridge::validate_finite_real_slice;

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
        OwnedIntegerSexp::try_from_scalar(i32::try_from(d.count).unwrap_or(i32::MAX))?,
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
