//! Audited pure-Rust special functions, quadrature, and FFT (`so-special`) exposed via `savvy`.

use std::cell::RefCell;

use savvy::{
    savvy, FunctionArgs, FunctionSexp, NotAvailableValue, OwnedIntegerSexp, OwnedListSexp,
    OwnedRealSexp, RealSexp, Sexp, TypedSexp,
};
use so_special::{
    autocovariance_fft, bessel_i0, bessel_i0e, bessel_i1, bessel_i1e, bessel_iv, bessel_ive,
    bessel_j0, bessel_j1, bessel_jn, bessel_k0, bessel_k0e, bessel_k1, bessel_k1e, bessel_kv,
    bessel_kve, bessel_y0, bessel_y1, bessel_yn, beta, betainc, betaincc, betainccinv, betaincinv,
    boxcox, boxcox1p, digamma, erf, erfc, erfcinv, erfcx, erfinv, exp1, expi, expit, fft, gammainc,
    gammaincc, gammainccinv, gammaincinv, gauss_hermite_nodes_weights,
    gauss_legendre_nodes_weights, hurwitz_zeta, hyp1f1, hyp2f1, ifft, lambert_w0, lambert_wm1,
    lbeta, lgamma, lgamma_sign, ln_binomial, ln_factorial, log1mexp, log_ndtr, log_norm_sf,
    logaddexp, logit, logsubexp, logsumexp, ncf_cdf, ncf_log_pdf, ncf_sf, nchisq_cdf, nchisq_sf,
    nct_cdf, ndtri_exp, norm_cdf, norm_isf, norm_pdf, norm_ppf, norm_ppf_slice, norm_sf, owens_t,
    polygamma, quad_adaptive, rfft, softplus, spence, student_t_cdf, tgamma, trigamma,
    wright_omega, xlog1py, xlogy, zeta, Complex64,
};

use crate::na_bridge::{
    is_r_na_int, is_r_na_real, validate_finite_real_slice, validate_positive_usize,
    validate_scalar_f64,
};

const MAX_SAFE_U64_F64: f64 = 9_007_199_254_740_992.0;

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

fn broadcast_many(lens: &[usize], ctx: &str) -> savvy::Result<usize> {
    if lens.contains(&0) {
        return Ok(0);
    }
    let mut n = 1usize;
    for &l in lens {
        n = broadcast_len(n, l, ctx)?;
    }
    Ok(n)
}

#[inline]
fn idx_broadcast(slice: &[f64], i: usize) -> f64 {
    slice[if slice.len() == 1 { 0 } else { i }]
}

fn map_binary<F>(a: RealSexp, b: RealSexp, ctx: &str, f: F) -> savvy::Result<Sexp>
where
    F: Fn(f64, f64) -> f64,
{
    let sa = a.as_slice();
    let sb = b.as_slice();
    let n = broadcast_many(&[sa.len(), sb.len()], ctx)?;
    let mut out = OwnedRealSexp::new(n)?;
    for i in 0..n {
        let va = idx_broadcast(sa, i);
        let vb = idx_broadcast(sb, i);
        if is_r_na_real(va) || is_r_na_real(vb) {
            out.set_na(i)?;
        } else if va.is_nan() || vb.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, f(va, vb))?;
        }
    }
    Ok(out.into())
}

fn map_ternary<F>(a: RealSexp, b: RealSexp, c: RealSexp, ctx: &str, f: F) -> savvy::Result<Sexp>
where
    F: Fn(f64, f64, f64) -> f64,
{
    let sa = a.as_slice();
    let sb = b.as_slice();
    let sc = c.as_slice();
    let n = broadcast_many(&[sa.len(), sb.len(), sc.len()], ctx)?;
    let mut out = OwnedRealSexp::new(n)?;
    for i in 0..n {
        let va = idx_broadcast(sa, i);
        let vb = idx_broadcast(sb, i);
        let vc = idx_broadcast(sc, i);
        if is_r_na_real(va) || is_r_na_real(vb) || is_r_na_real(vc) {
            out.set_na(i)?;
        } else if va.is_nan() || vb.is_nan() || vc.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, f(va, vb, vc))?;
        }
    }
    Ok(out.into())
}

fn map_quaternary<F>(
    a: RealSexp,
    b: RealSexp,
    c: RealSexp,
    d: RealSexp,
    ctx: &str,
    f: F,
) -> savvy::Result<Sexp>
where
    F: Fn(f64, f64, f64, f64) -> f64,
{
    let sa = a.as_slice();
    let sb = b.as_slice();
    let sc = c.as_slice();
    let sd = d.as_slice();
    let n = broadcast_many(&[sa.len(), sb.len(), sc.len(), sd.len()], ctx)?;
    let mut out = OwnedRealSexp::new(n)?;
    for i in 0..n {
        let va = idx_broadcast(sa, i);
        let vb = idx_broadcast(sb, i);
        let vc = idx_broadcast(sc, i);
        let vd = idx_broadcast(sd, i);
        if is_r_na_real(va) || is_r_na_real(vb) || is_r_na_real(vc) || is_r_na_real(vd) {
            out.set_na(i)?;
        } else if va.is_nan() || vb.is_nan() || vc.is_nan() || vd.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, f(va, vb, vc, vd))?;
        }
    }
    Ok(out.into())
}

fn f64_to_u64_exact(v: f64, ctx: &str, idx: usize) -> savvy::Result<u64> {
    if !v.is_finite() || v < 0.0 || v.fract() != 0.0 || v > MAX_SAFE_U64_F64 {
        return Err(savvy::Error::new(format!(
            "{ctx}: expected non-negative integer at 1-based index {}, got {v}",
            idx + 1
        )));
    }
    Ok(v as u64)
}

fn complex_vec_to_r_list(vals: &[Complex64]) -> savvy::Result<Sexp> {
    let re: Vec<f64> = vals.iter().map(|z| z.re).collect();
    let im: Vec<f64> = vals.iter().map(|z| z.im).collect();
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "re", OwnedRealSexp::try_from_slice(&re)?)?;
    out.set_name_and_value(1, "im", OwnedRealSexp::try_from_slice(&im)?)?;
    Ok(out.into())
}

fn build_complex_input(
    re: RealSexp,
    im: Option<RealSexp>,
    ctx: &str,
) -> savvy::Result<Vec<Complex64>> {
    let re_s = validate_finite_real_slice("re", re.as_slice())?;
    match im {
        None => Ok(re_s.iter().map(|&r| Complex64::from_real(r)).collect()),
        Some(im_sexp) => {
            let im_s = validate_finite_real_slice("im", im_sexp.as_slice())?;
            if im_s.len() != re_s.len() {
                return Err(savvy::Error::new(format!(
                    "{ctx}: `re` (length {}) and `im` (length {}) must have equal length",
                    re_s.len(),
                    im_s.len()
                )));
            }
            Ok(re_s
                .iter()
                .zip(im_s.iter())
                .map(|(&r, &i)| Complex64::new(r, i))
                .collect())
        }
    }
}

// ---------------------------------------------------------------------------
// Gamma, Polygamma, Beta & Combinatorial Functions
// ---------------------------------------------------------------------------

#[savvy]
fn rs_special_gamma(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, tgamma)
}

#[savvy]
fn rs_special_lgamma(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, lgamma)
}

#[savvy]
fn rs_special_lgamma_sign(x: RealSexp) -> savvy::Result<Sexp> {
    let slice = x.as_slice();
    let mut lgs = OwnedRealSexp::new(slice.len())?;
    let mut sgns = OwnedIntegerSexp::new(slice.len())?;
    for (i, &v) in slice.iter().enumerate() {
        if is_r_na_real(v) {
            lgs.set_na(i)?;
            sgns.set_na(i)?;
        } else if v.is_nan() {
            lgs.set_elt(i, f64::NAN)?;
            sgns.set_na(i)?;
        } else {
            let (lg, s) = lgamma_sign(v);
            lgs.set_elt(i, lg)?;
            sgns.set_elt(i, s)?;
        }
    }
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "lgamma", lgs)?;
    out.set_name_and_value(1, "sign", sgns)?;
    Ok(out.into())
}

#[savvy]
fn rs_special_ln_factorial(n: RealSexp) -> savvy::Result<Sexp> {
    let s = n.as_slice();
    let mut out = OwnedRealSexp::new(s.len())?;
    for (i, &v) in s.iter().enumerate() {
        if is_r_na_real(v) {
            out.set_na(i)?;
        } else if v.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            let k = f64_to_u64_exact(v, "ln_factorial", i)?;
            out.set_elt(i, ln_factorial(k))?;
        }
    }
    Ok(out.into())
}

#[savvy]
fn rs_special_ln_binomial(n: RealSexp, k: RealSexp) -> savvy::Result<Sexp> {
    let sn = n.as_slice();
    let sk = k.as_slice();
    let len = broadcast_many(&[sn.len(), sk.len()], "ln_binomial")?;
    let mut out = OwnedRealSexp::new(len)?;
    for i in 0..len {
        let vn = idx_broadcast(sn, i);
        let vk = idx_broadcast(sk, i);
        if is_r_na_real(vn) || is_r_na_real(vk) {
            out.set_na(i)?;
        } else if vn.is_nan() || vk.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            let nu = f64_to_u64_exact(vn, "ln_binomial(n)", i)?;
            let ku = f64_to_u64_exact(vk, "ln_binomial(k)", i)?;
            out.set_elt(i, ln_binomial(nu, ku))?;
        }
    }
    Ok(out.into())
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
fn rs_special_polygamma(n: i32, x: RealSexp) -> savvy::Result<Sexp> {
    if is_r_na_int(n) || n < 0 {
        return Err(savvy::Error::new(
            "polygamma requires non-negative integer order `n`",
        ));
    }
    let order = u32::try_from(n).map_err(|_| savvy::Error::new("invalid polygamma order `n`"))?;
    map_unary(x, |v| polygamma(order, v))
}

#[savvy]
fn rs_special_beta(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    map_binary(a, b, "beta", beta)
}

#[savvy]
fn rs_special_lbeta(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    map_binary(a, b, "lbeta", lbeta)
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
fn rs_special_betaincc(a: RealSexp, b: RealSexp, x: RealSexp) -> savvy::Result<Sexp> {
    map_ternary(a, b, x, "betaincc", betaincc)
}

#[savvy]
fn rs_special_betaincinv(a: RealSexp, b: RealSexp, p: RealSexp) -> savvy::Result<Sexp> {
    map_ternary(a, b, p, "betaincinv", betaincinv)
}

#[savvy]
fn rs_special_betainccinv(a: RealSexp, b: RealSexp, q: RealSexp) -> savvy::Result<Sexp> {
    map_ternary(a, b, q, "betainccinv", betainccinv)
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
fn rs_special_gammaincc(a: RealSexp, x: RealSexp) -> savvy::Result<Sexp> {
    map_binary(a, x, "gammaincc", gammaincc)
}

#[savvy]
fn rs_special_gammaincinv(a: RealSexp, p: RealSexp) -> savvy::Result<Sexp> {
    map_binary(a, p, "gammaincinv", gammaincinv)
}

#[savvy]
fn rs_special_gammainccinv(a: RealSexp, q: RealSexp) -> savvy::Result<Sexp> {
    map_binary(a, q, "gammainccinv", gammainccinv)
}

// ---------------------------------------------------------------------------
// Error, Normal Tail & Owen's T Functions
// ---------------------------------------------------------------------------

#[savvy]
fn rs_special_erf(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, erf)
}

#[savvy]
fn rs_special_erfc(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, erfc)
}

#[savvy]
fn rs_special_erfcx(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, erfcx)
}

#[savvy]
fn rs_special_erfinv(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, erfinv)
}

#[savvy]
fn rs_special_erfcinv(y: RealSexp) -> savvy::Result<Sexp> {
    map_unary(y, erfcinv)
}

#[savvy]
fn rs_special_norm_pdf(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, norm_pdf)
}

#[savvy]
fn rs_special_ndtr(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, norm_cdf)
}

#[savvy]
fn rs_special_norm_sf(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, norm_sf)
}

#[savvy]
fn rs_special_ndtri(p: RealSexp) -> savvy::Result<Sexp> {
    let slice = p.as_slice();
    let n = slice.len();
    let mut out = OwnedRealSexp::new(n)?;
    if n == 1 {
        let v = slice[0];
        if is_r_na_real(v) {
            out.set_na(0)?;
        } else if v.is_nan() {
            out.set_elt(0, f64::NAN)?;
        } else {
            out.set_elt(0, norm_ppf(v))?;
        }
    } else {
        norm_ppf_slice(slice, out.as_mut_slice());
        for (i, &v) in slice.iter().enumerate() {
            if is_r_na_real(v) {
                out.set_na(i)?;
            }
        }
    }
    Ok(out.into())
}

#[savvy]
fn rs_special_norm_isf(q: RealSexp) -> savvy::Result<Sexp> {
    map_unary(q, norm_isf)
}

#[savvy]
fn rs_special_log_ndtr(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, log_ndtr)
}

#[savvy]
fn rs_special_log_norm_sf(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, log_norm_sf)
}

#[savvy]
fn rs_special_ndtri_exp(y: RealSexp) -> savvy::Result<Sexp> {
    map_unary(y, ndtri_exp)
}

#[savvy]
fn rs_special_owens_t(h: RealSexp, a: RealSexp) -> savvy::Result<Sexp> {
    map_binary(h, a, "owens_t", owens_t)
}

// ---------------------------------------------------------------------------
// Bessel, Lambert W & Wright Omega Functions
// ---------------------------------------------------------------------------

#[savvy]
fn rs_special_bessel_j0(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_j0)
}

#[savvy]
fn rs_special_bessel_j1(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_j1)
}

#[savvy]
fn rs_special_bessel_jn(n: i32, x: RealSexp) -> savvy::Result<Sexp> {
    if is_r_na_int(n) {
        return Err(savvy::Error::new("bessel_jn: order `n` must not be NA"));
    }
    map_unary(x, |v| bessel_jn(n, v))
}

#[savvy]
fn rs_special_bessel_y0(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_y0)
}

#[savvy]
fn rs_special_bessel_y1(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_y1)
}

#[savvy]
fn rs_special_bessel_yn(n: i32, x: RealSexp) -> savvy::Result<Sexp> {
    if is_r_na_int(n) {
        return Err(savvy::Error::new("bessel_yn: order `n` must not be NA"));
    }
    map_unary(x, |v| bessel_yn(n, v))
}

#[savvy]
fn rs_special_bessel_i0(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_i0)
}

#[savvy]
fn rs_special_bessel_i0e(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_i0e)
}

#[savvy]
fn rs_special_bessel_i1(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_i1)
}

#[savvy]
fn rs_special_bessel_i1e(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_i1e)
}

#[savvy]
fn rs_special_bessel_iv(nu: RealSexp, x: RealSexp) -> savvy::Result<Sexp> {
    map_binary(nu, x, "bessel_iv", bessel_iv)
}

#[savvy]
fn rs_special_bessel_ive(nu: RealSexp, x: RealSexp) -> savvy::Result<Sexp> {
    map_binary(nu, x, "bessel_ive", bessel_ive)
}

#[savvy]
fn rs_special_bessel_k0(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_k0)
}

#[savvy]
fn rs_special_bessel_k0e(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_k0e)
}

#[savvy]
fn rs_special_bessel_k1(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_k1)
}

#[savvy]
fn rs_special_bessel_k1e(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, bessel_k1e)
}

#[savvy]
fn rs_special_bessel_kv(nu: RealSexp, x: RealSexp) -> savvy::Result<Sexp> {
    map_binary(nu, x, "bessel_kv", bessel_kv)
}

#[savvy]
fn rs_special_bessel_kve(nu: RealSexp, x: RealSexp) -> savvy::Result<Sexp> {
    map_binary(nu, x, "bessel_kve", bessel_kve)
}

#[savvy]
fn rs_special_lambert_w0(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, lambert_w0)
}

#[savvy]
fn rs_special_lambert_wm1(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, lambert_wm1)
}

#[savvy]
fn rs_special_wright_omega(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, wright_omega)
}

// ---------------------------------------------------------------------------
// Analytic Special Functions (ExpInt, Zeta, Spence)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_special_exp1(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, exp1)
}

#[savvy]
fn rs_special_expi(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, expi)
}

#[savvy]
fn rs_special_zeta(s: RealSexp) -> savvy::Result<Sexp> {
    map_unary(s, zeta)
}

#[savvy]
fn rs_special_hurwitz_zeta(s: RealSexp, q: RealSexp) -> savvy::Result<Sexp> {
    map_binary(s, q, "hurwitz_zeta", hurwitz_zeta)
}

#[savvy]
fn rs_special_spence(z: RealSexp) -> savvy::Result<Sexp> {
    map_unary(z, spence)
}

// ---------------------------------------------------------------------------
// Noncentral Distribution Kernels & Hypergeometric Functions
// ---------------------------------------------------------------------------

#[savvy]
fn rs_special_nchisq_cdf(x: RealSexp, df: RealSexp, nc: RealSexp) -> savvy::Result<Sexp> {
    map_ternary(x, df, nc, "nchisq_cdf", nchisq_cdf)
}

#[savvy]
fn rs_special_nchisq_sf(x: RealSexp, df: RealSexp, nc: RealSexp) -> savvy::Result<Sexp> {
    map_ternary(x, df, nc, "nchisq_sf", nchisq_sf)
}

#[savvy]
fn rs_special_nct_cdf(x: RealSexp, df: RealSexp, nc: RealSexp) -> savvy::Result<Sexp> {
    map_ternary(x, df, nc, "nct_cdf", nct_cdf)
}

#[savvy]
fn rs_special_student_t_cdf(t: RealSexp, df: RealSexp) -> savvy::Result<Sexp> {
    map_binary(t, df, "student_t_cdf", student_t_cdf)
}

#[savvy]
fn rs_special_ncf_cdf(
    x: RealSexp,
    df1: RealSexp,
    df2: RealSexp,
    nc: RealSexp,
) -> savvy::Result<Sexp> {
    map_quaternary(x, df1, df2, nc, "ncf_cdf", ncf_cdf)
}

#[savvy]
fn rs_special_ncf_sf(
    x: RealSexp,
    df1: RealSexp,
    df2: RealSexp,
    nc: RealSexp,
) -> savvy::Result<Sexp> {
    map_quaternary(x, df1, df2, nc, "ncf_sf", ncf_sf)
}

#[savvy]
fn rs_special_ncf_log_pdf(
    x: RealSexp,
    df1: RealSexp,
    df2: RealSexp,
    nc: RealSexp,
) -> savvy::Result<Sexp> {
    map_quaternary(x, df1, df2, nc, "ncf_log_pdf", ncf_log_pdf)
}

#[savvy]
fn rs_special_hyp1f1(a: RealSexp, b: RealSexp, z: RealSexp) -> savvy::Result<Sexp> {
    map_ternary(a, b, z, "hyp1f1", hyp1f1)
}

#[savvy]
fn rs_special_hyp2f1(a: RealSexp, b: RealSexp, c: RealSexp, z: RealSexp) -> savvy::Result<Sexp> {
    map_quaternary(a, b, c, z, "hyp2f1", hyp2f1)
}

// ---------------------------------------------------------------------------
// Log-Space Numerics, Box-Cox, Quadrature & FFT
// ---------------------------------------------------------------------------

#[savvy]
fn rs_special_expit(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, expit)
}

#[savvy]
fn rs_special_logit(p: RealSexp) -> savvy::Result<Sexp> {
    map_unary(p, logit)
}

#[savvy]
fn rs_special_softplus(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, softplus)
}

#[savvy]
fn rs_special_log1mexp(x: RealSexp) -> savvy::Result<Sexp> {
    map_unary(x, log1mexp)
}

#[savvy]
fn rs_special_logaddexp(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    map_binary(a, b, "logaddexp", logaddexp)
}

#[savvy]
fn rs_special_logsubexp(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    map_binary(a, b, "logsubexp", logsubexp)
}

#[savvy]
fn rs_special_logsumexp(values: RealSexp) -> savvy::Result<Sexp> {
    let slice = values.as_slice();
    for &v in slice {
        if is_r_na_real(v) {
            let mut out = OwnedRealSexp::new(1)?;
            out.set_na(0)?;
            return Ok(out.into());
        }
    }
    Ok(OwnedRealSexp::try_from_scalar(logsumexp(slice))?.into())
}

#[savvy]
fn rs_special_xlogy(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    map_binary(x, y, "xlogy", xlogy)
}

#[savvy]
fn rs_special_xlog1py(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    map_binary(x, y, "xlog1py", xlog1py)
}

#[savvy]
fn rs_special_boxcox(x: RealSexp, lmbda: RealSexp) -> savvy::Result<Sexp> {
    map_binary(x, lmbda, "boxcox", boxcox)
}

#[savvy]
fn rs_special_boxcox1p(x: RealSexp, lmbda: RealSexp) -> savvy::Result<Sexp> {
    map_binary(x, lmbda, "boxcox1p", boxcox1p)
}

#[savvy]
fn rs_special_gauss_legendre_nodes_weights(n: i32) -> savvy::Result<Sexp> {
    let nu = validate_positive_usize(n, "n")?;
    let (nodes, weights) = gauss_legendre_nodes_weights(nu);
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "nodes", OwnedRealSexp::try_from_slice(&nodes)?)?;
    out.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(&weights)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_special_gauss_hermite_nodes_weights(n: i32) -> savvy::Result<Sexp> {
    let nu = validate_positive_usize(n, "n")?;
    let (nodes, weights) = gauss_hermite_nodes_weights(nu);
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "nodes", OwnedRealSexp::try_from_slice(&nodes)?)?;
    out.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(&weights)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_special_quad_adaptive(
    func: Sexp,
    a: f64,
    b: f64,
    abs_tol: f64,
    rel_tol: f64,
    max_subdivisions: i32,
) -> savvy::Result<Sexp> {
    let f = FunctionSexp::try_from(func)?;
    if a.is_na() || a.is_nan() || b.is_na() || b.is_nan() {
        return Err(savvy::Error::new(
            "quad_adaptive: integration bounds `a` and `b` must not be NA or NaN",
        ));
    }
    let atol = validate_scalar_f64(abs_tol, "abs_tol")?;
    let rtol = validate_scalar_f64(rel_tol, "rel_tol")?;
    if atol < 0.0 || rtol < 0.0 {
        return Err(savvy::Error::new(
            "quad_adaptive: tolerances must be non-negative",
        ));
    }
    let max_sub = validate_positive_usize(max_subdivisions, "max_subdivisions")?;

    let cb_err: RefCell<Option<savvy::Error>> = RefCell::new(None);
    let (value, abs_error) = quad_adaptive(
        |x| {
            if cb_err.borrow().is_some() {
                return f64::NAN;
            }
            let eval = (|| -> savvy::Result<f64> {
                let mut args = FunctionArgs::new();
                let x_sexp = OwnedRealSexp::try_from_scalar(x)?;
                args.add("", x_sexp)?;
                let res = f.call(args)?;
                let sexp = Sexp(res.inner());
                let val = match sexp.into_typed() {
                    TypedSexp::Real(r) => {
                        let s = r.as_slice();
                        if s.len() != 1 {
                            return Err(savvy::Error::new(format!(
                                "quad_adaptive callback must return scalar numeric, got length {}",
                                s.len()
                            )));
                        }
                        s[0]
                    }
                    TypedSexp::Integer(iv) => {
                        let s = iv.as_slice();
                        if s.len() != 1 || is_r_na_int(s[0]) {
                            return Err(savvy::Error::new(
                                "quad_adaptive callback returned NA_integer_ or non-scalar",
                            ));
                        }
                        f64::from(s[0])
                    }
                    _ => {
                        return Err(savvy::Error::new(
                            "quad_adaptive callback must return a numeric scalar",
                        ));
                    }
                };
                drop(res);
                Ok(val)
            })();
            match eval {
                Ok(v) => v,
                Err(e) => {
                    *cb_err.borrow_mut() = Some(e);
                    f64::NAN
                }
            }
        },
        a,
        b,
        atol,
        rtol,
        max_sub,
    );
    if let Some(e) = cb_err.into_inner() {
        return Err(e);
    }

    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "value", OwnedRealSexp::try_from_scalar(value)?)?;
    out.set_name_and_value(1, "abs_error", OwnedRealSexp::try_from_scalar(abs_error)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_special_fft(re: RealSexp, im: Option<RealSexp>) -> savvy::Result<Sexp> {
    let input = build_complex_input(re, im, "fft")?;
    let spec = fft(&input);
    complex_vec_to_r_list(&spec)
}

#[savvy]
fn rs_special_ifft(re: RealSexp, im: Option<RealSexp>) -> savvy::Result<Sexp> {
    let input = build_complex_input(re, im, "ifft")?;
    let rec = ifft(&input);
    complex_vec_to_r_list(&rec)
}

#[savvy]
fn rs_special_rfft(x: RealSexp) -> savvy::Result<Sexp> {
    let slice = validate_finite_real_slice("x", x.as_slice())?;
    let spec = rfft(slice);
    complex_vec_to_r_list(&spec)
}

#[savvy]
fn rs_special_autocovariance_fft(x: RealSexp) -> savvy::Result<Sexp> {
    let slice = validate_finite_real_slice("x", x.as_slice())?;
    let acov = autocovariance_fft(slice);
    Ok(OwnedRealSexp::try_from_slice(&acov)?.into())
}
