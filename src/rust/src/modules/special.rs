//! Audited pure-Rust special functions (`so-special`) exposed to R via `savvy`.

use savvy::{savvy, NotAvailableValue, OwnedRealSexp, RealSexp, Sexp};
use so_special::{
    beta, betainc, digamma, erf, erfc, erfinv, expit, gammainc, lbeta, lgamma, log_ndtr, logit,
    norm_cdf, norm_ppf, tgamma, trigamma,
};

use crate::na_bridge::is_r_na_real;

fn map_unary<F>(x: RealSexp, f: F) -> savvy::Result<Sexp>
where
    F: Fn(f64) -> f64,
{
    let slice = x.as_slice();
    let mut out = OwnedRealSexp::new(slice.len())?;
    for (i, &v) in slice.iter().enumerate() {
        if is_r_na_real(v) {
            out.set_na(i)?;
        } else if v.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, f(v))?;
        }
    }
    Ok(out.into())
}

fn broadcast_len(n1: usize, n2: usize, ctx: &str) -> savvy::Result<usize> {
    if n1 == n2 {
        Ok(n1)
    } else if n1 == 1 {
        Ok(n2)
    } else if n2 == 1 {
        Ok(n1)
    } else {
        Err(savvy::Error::new(format!(
            "{ctx}: incompatible vector lengths {n1} and {n2}"
        )))
    }
}

#[savvy]
fn rs_special_gamma(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, tgamma)
}

#[savvy]
fn rs_special_lgamma(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, lgamma)
}

#[savvy]
fn rs_special_digamma(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, digamma)
}

#[savvy]
fn rs_special_trigamma(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, trigamma)
}

#[savvy]
fn rs_special_beta(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let sa = a.as_slice();
    let sb = b.as_slice();
    let n = broadcast_len(sa.len(), sb.len(), "beta")?;
    let mut out = OwnedRealSexp::new(n)?;
    for i in 0..n {
        let va = sa[if sa.len() == 1 { 0 } else { i }];
        let vb = sb[if sb.len() == 1 { 0 } else { i }];
        if is_r_na_real(va) || is_r_na_real(vb) {
            out.set_na(i)?;
        } else if va.is_nan() || vb.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, beta(va, vb))?;
        }
    }
    Ok(out.into())
}

#[savvy]
fn rs_special_lbeta(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let sa = a.as_slice();
    let sb = b.as_slice();
    let n = broadcast_len(sa.len(), sb.len(), "lbeta")?;
    let mut out = OwnedRealSexp::new(n)?;
    for i in 0..n {
        let va = sa[if sa.len() == 1 { 0 } else { i }];
        let vb = sb[if sb.len() == 1 { 0 } else { i }];
        if is_r_na_real(va) || is_r_na_real(vb) {
            out.set_na(i)?;
        } else if va.is_nan() || vb.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, lbeta(va, vb))?;
        }
    }
    Ok(out.into())
}

#[savvy]
fn rs_special_betainc(a: f64, b: f64, x: RealSexp) -> savvy::Result<Sexp> {
    if a.is_na() || b.is_na() || !a.is_finite() || !b.is_finite() || a <= 0.0 || b <= 0.0 {
        return Err(savvy::Error::new(
            "betainc requires finite positive shape parameters `a` and `b`",
        ));
    }
    map_unary(x, |v| betainc(a, b, v))
}

#[savvy]
fn rs_special_gammainc(a: f64, x: RealSexp) -> savvy::Result<Sexp> {
    if a.is_na() || !a.is_finite() || a <= 0.0 {
        return Err(savvy::Error::new(
            "gammainc requires finite positive shape parameter `a`",
        ));
    }
    map_unary(x, |v| gammainc(a, v))
}

#[savvy]
fn rs_special_erf(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, erf)
}

#[savvy]
fn rs_special_erfc(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, erfc)
}

#[savvy]
fn rs_special_erfinv(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, erfinv)
}

#[savvy]
fn rs_special_ndtr(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, norm_cdf)
}

#[savvy]
fn rs_special_ndtri(p: RealSexp) -> savvy::Result<Sexp> {
    map_unary(p, norm_ppf)
}

#[savvy]
fn rs_special_log_ndtr(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, log_ndtr)
}

#[savvy]
fn rs_special_expit(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, expit)
}

#[savvy]
fn rs_special_logit(p: RealSexp) -> savvy::Result<Sexp> {
    map_unary(p, logit)
}
