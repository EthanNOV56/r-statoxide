//! Probability distribution primitives (`so-dist`) exposed to R via `savvy`.

use savvy::{savvy, OwnedRealSexp, RealSexp, Sexp};
use so_dist::{ChiSquared, ContinuousDist, FisherF, Normal, StudentT};

use crate::convert::so_err;
use crate::na_bridge::is_r_na_real;

fn eval_dist_vec<F>(x: RealSexp, f: F) -> savvy::Result<Sexp>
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

#[savvy]
fn rs_dist_norm_pdf(x: RealSexp, mean: f64, sd: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = Normal::new(mean, sd).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_norm_cdf(q: RealSexp, mean: f64, sd: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = Normal::new(mean, sd).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_norm_ppf(p: RealSexp, mean: f64, sd: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = Normal::new(mean, sd).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}

#[savvy]
fn rs_dist_t_pdf(x: RealSexp, df: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = StudentT::new(df).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_t_cdf(q: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = StudentT::new(df).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_t_ppf(p: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = StudentT::new(df).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}

#[savvy]
fn rs_dist_chisq_pdf(x: RealSexp, df: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = ChiSquared::new(df).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_chisq_cdf(q: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = ChiSquared::new(df).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_chisq_ppf(p: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = ChiSquared::new(df).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}

#[savvy]
fn rs_dist_f_pdf(x: RealSexp, df1: f64, df2: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = FisherF::new(df1, df2).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_f_cdf(q: RealSexp, df1: f64, df2: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = FisherF::new(df1, df2).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_f_ppf(p: RealSexp, df1: f64, df2: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = FisherF::new(df1, df2).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}
