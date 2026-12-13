//! Numerical optimization kernel (`so-optim`) via `savvy`.
//!
//! Exposes 1D Brent root/minimization, Nelder-Mead, L-BFGS-B (with safe R
//! `FunctionSexp` callbacks), Mehrotra IPM QP/LP/Quantile-LP, NNLS, ElasticNet
//! coordinate descent, and exact simplex projection.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with optional solver arguments"
)]

use savvy::{
    savvy, FunctionArgs, FunctionSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp,
    OwnedStringSexp, RealSexp, Sexp, TypedSexp,
};
use so_core::{SoError, SoResult};
use so_optim::{
    brent_min_try, brent_root_try, minimize_lbfgs_b, nelder_mead, project_simplex,
    solve_elastic_net_cd, solve_lp, solve_qp, solve_quantile_lp, Bounds, CoordinateDescentConfig,
    DiffObjective, FiniteDiffObjective, IpmConfig, LbfgsConfig, NelderMeadConfig, OptimConfig,
    OptimResult, OptimStatus, ScalarObjective,
};

use crate::convert::{opt_real_vec, scalar_bool, so_err, usize_to_i32};
use crate::na_bridge::{
    classify_real, is_r_na_int, real_matrix_as_mat_ref, validate_finite_real_slice,
    validate_positive_usize, validate_scalar_f64, RealSentinel,
};

fn optim_status_str(status: OptimStatus) -> &'static str {
    match status {
        OptimStatus::Converged => "converged",
        OptimStatus::MaxIterations => "max_iterations",
        OptimStatus::LineSearchFailed => "line_search_failed",
        OptimStatus::Stagnated => "stagnated",
    }
}

fn eval_r_scalar(func: &FunctionSexp, x: &[f64]) -> SoResult<f64> {
    let mut args = FunctionArgs::new();
    let x_sexp = OwnedRealSexp::try_from_slice(x)
        .map_err(|e| SoError::InvalidInput(format!("R callback argument error: {e}")))?;
    args.add("", x_sexp)
        .map_err(|e| SoError::InvalidInput(format!("R callback args error: {e}")))?;
    let res = func
        .call(args)
        .map_err(|e| SoError::InvalidInput(format!("R callback evaluation failed: {e}")))?;
    let sexp = Sexp(res.inner());
    let val = match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != 1 {
                return Err(SoError::InvalidInput(format!(
                    "R objective callback must return a scalar numeric value, got length {}",
                    s.len()
                )));
            }
            s[0]
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != 1 || is_r_na_int(s[0]) {
                return Err(SoError::InvalidInput(
                    "R objective callback returned NA_integer_ or non-scalar integer".to_owned(),
                ));
            }
            f64::from(s[0])
        }
        _ => {
            return Err(SoError::InvalidInput(
                "R objective callback must return a numeric scalar".to_owned(),
            ));
        }
    };
    drop(res);
    if !val.is_finite() {
        return Err(SoError::NumericalInstability(
            "R objective callback returned a non-finite value".to_owned(),
        ));
    }
    Ok(val)
}

fn eval_r_vec(func: &FunctionSexp, x: &[f64], expected: usize, out: &mut [f64]) -> SoResult<()> {
    let mut args = FunctionArgs::new();
    let x_sexp = OwnedRealSexp::try_from_slice(x)
        .map_err(|e| SoError::InvalidInput(format!("R gradient callback argument error: {e}")))?;
    args.add("", x_sexp)
        .map_err(|e| SoError::InvalidInput(format!("R gradient callback args error: {e}")))?;
    let res = func
        .call(args)
        .map_err(|e| SoError::InvalidInput(format!("R gradient callback failed: {e}")))?;
    let sexp = Sexp(res.inner());
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != expected {
                return Err(SoError::DimensionMismatch {
                    context: "R gradient callback output".to_owned(),
                    expected,
                    actual: s.len(),
                });
            }
            for (dst, &v) in out.iter_mut().zip(s.iter()) {
                if !v.is_finite() {
                    return Err(SoError::NumericalInstability(
                        "R gradient callback returned a non-finite value".to_owned(),
                    ));
                }
                *dst = v;
            }
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != expected {
                return Err(SoError::DimensionMismatch {
                    context: "R gradient callback output".to_owned(),
                    expected,
                    actual: s.len(),
                });
            }
            for (dst, &v) in out.iter_mut().zip(s.iter()) {
                if is_r_na_int(v) {
                    return Err(SoError::NumericalInstability(
                        "R gradient callback returned NA_integer_".to_owned(),
                    ));
                }
                *dst = f64::from(v);
            }
        }
        _ => {
            return Err(SoError::InvalidInput(
                "R gradient callback must return a numeric vector".to_owned(),
            ));
        }
    }
    drop(res);
    Ok(())
}

struct RScalarObj<'a> {
    func: &'a FunctionSexp,
}

impl ScalarObjective for RScalarObj<'_> {
    fn value(&self, x: &[f64]) -> SoResult<f64> {
        eval_r_scalar(self.func, x)
    }
}

struct RDiffObj<'a> {
    func: &'a FunctionSexp,
    grad: &'a FunctionSexp,
}

impl ScalarObjective for RDiffObj<'_> {
    fn value(&self, x: &[f64]) -> SoResult<f64> {
        eval_r_scalar(self.func, x)
    }
}

impl DiffObjective for RDiffObj<'_> {
    fn value_and_grad(&self, x: &[f64], grad: &mut [f64]) -> SoResult<f64> {
        let v = eval_r_scalar(self.func, x)?;
        eval_r_vec(self.grad, x, x.len(), grad)?;
        Ok(v)
    }
}

fn optim_result_to_r(res: OptimResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "par", OwnedRealSexp::try_from_slice(&res.x)?)?;
    out.set_name_and_value(1, "value", OwnedRealSexp::try_from_scalar(res.value)?)?;
    match res.grad {
        Some(g) => out.set_name_and_value(2, "grad", OwnedRealSexp::try_from_slice(&g)?)?,
        None => out.set_name_and_value(2, "grad", NullSexp)?,
    }
    out.set_name_and_value(
        3,
        "grad_norm",
        OwnedRealSexp::try_from_scalar(res.grad_norm)?,
    )?;
    out.set_name_and_value(
        4,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(
        5,
        "n_evals",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_evals))?,
    )?;
    out.set_name_and_value(6, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(
        7,
        "status",
        OwnedStringSexp::try_from_scalar(optim_status_str(res.status))?,
    )?;
    Ok(out.into())
}

fn parse_bounds(
    dim: usize,
    lower: Option<RealSexp>,
    upper: Option<RealSexp>,
) -> savvy::Result<Bounds> {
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
                            "invalid lower bound at 1-based index {}: expected finite number or -Inf",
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
                            "invalid upper bound at 1-based index {}: expected finite number or +Inf",
                            idx + 1
                        )));
                    }
                }
            }
            out
        }
    };
    let pairs: Vec<(Option<f64>, Option<f64>)> = lo_vec.into_iter().zip(hi_vec).collect();
    Bounds::new(pairs).map_err(so_err)
}

#[savvy]
fn rs_optim_brent_root(
    func: Sexp,
    lower: f64,
    upper: f64,
    tol: f64,
    max_iter: i32,
) -> savvy::Result<Sexp> {
    let f = FunctionSexp::try_from(func)?;
    let a = validate_scalar_f64(lower, "lower")?;
    let b = validate_scalar_f64(upper, "upper")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let root = brent_root_try(|x| eval_r_scalar(&f, &[x]), a, b, t, mi).map_err(so_err)?;
    let f_root = eval_r_scalar(&f, &[root]).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "root", OwnedRealSexp::try_from_scalar(root)?)?;
    out.set_name_and_value(1, "f_root", OwnedRealSexp::try_from_scalar(f_root)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_brent_min(
    func: Sexp,
    lower: f64,
    upper: f64,
    tol: f64,
    max_iter: i32,
) -> savvy::Result<Sexp> {
    let f = FunctionSexp::try_from(func)?;
    let a = validate_scalar_f64(lower, "lower")?;
    let b = validate_scalar_f64(upper, "upper")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let (x_min, f_min) = brent_min_try(|x| eval_r_scalar(&f, &[x]), a, b, t, mi).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "minimum", OwnedRealSexp::try_from_scalar(x_min)?)?;
    out.set_name_and_value(1, "objective", OwnedRealSexp::try_from_scalar(f_min)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_lbfgs_b(
    par: RealSexp,
    func: Sexp,
    max_iter: i32,
    grad_tol: f64,
    grad: Option<Sexp>,
    lower: Option<RealSexp>,
    upper: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    let f = FunctionSexp::try_from(func)?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let gt = validate_scalar_f64(grad_tol, "grad_tol")?;
    let bounds = parse_bounds(x0.len(), lower, upper)?;
    let cfg = LbfgsConfig {
        optim: OptimConfig {
            max_iter: mi,
            grad_tol: gt,
            ..OptimConfig::default()
        },
        ..LbfgsConfig::default()
    };

    let res = match grad {
        Some(g_sexp) if !g_sexp.is_null() => {
            let g_fn = FunctionSexp::try_from(g_sexp)?;
            let obj = RDiffObj {
                func: &f,
                grad: &g_fn,
            };
            minimize_lbfgs_b(&obj, x0, &bounds, &cfg).map_err(so_err)?
        }
        _ => {
            let scalar_obj = RScalarObj { func: &f };
            let fd_obj = FiniteDiffObjective::new(&scalar_obj);
            minimize_lbfgs_b(&fd_obj, x0, &bounds, &cfg).map_err(so_err)?
        }
    };
    optim_result_to_r(res)
}

#[savvy]
fn rs_optim_nelder_mead(
    par: RealSexp,
    func: Sexp,
    f_tol: f64,
    x_tol: f64,
    adaptive: bool,
    max_iter: Option<i32>,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    let f = FunctionSexp::try_from(func)?;
    let mi = match max_iter {
        None => None,
        Some(v) => Some(validate_positive_usize(v, "max_iter")?),
    };
    let ft = validate_scalar_f64(f_tol, "f_tol")?;
    let xt = validate_scalar_f64(x_tol, "x_tol")?;
    let cfg = NelderMeadConfig {
        max_iter: mi,
        f_tol: ft,
        x_tol: xt,
        adaptive,
        ..NelderMeadConfig::default()
    };
    let obj = RScalarObj { func: &f };
    let res = nelder_mead(&obj, x0, &cfg).map_err(so_err)?;
    optim_result_to_r(res)
}

#[savvy]
fn rs_optim_solve_qp(
    h_mat: RealSexp,
    c_vec: RealSexp,
    max_iter: i32,
    tol: f64,
    a_mat: Option<RealSexp>,
    b_vec: Option<RealSexp>,
    g_mat: Option<RealSexp>,
    h_vec: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let h_ref = real_matrix_as_mat_ref(&h_mat, "H")?;
    let c = validate_finite_real_slice("c", c_vec.as_slice())?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let cfg = IpmConfig {
        max_iter: mi,
        tol: t,
        ..IpmConfig::default()
    };

    let eq_pair = match (&a_mat, &b_vec) {
        (Some(am), Some(bv)) => Some((
            real_matrix_as_mat_ref(am, "A")?,
            validate_finite_real_slice("b", bv.as_slice())?,
        )),
        (None, None) => None,
        _ => {
            return Err(savvy::Error::new(
                "equality constraints require both `A` and `b` to be provided",
            ));
        }
    };
    let ineq_pair = match (&g_mat, &h_vec) {
        (Some(gm), Some(hv)) => Some((
            real_matrix_as_mat_ref(gm, "G")?,
            validate_finite_real_slice("h", hv.as_slice())?,
        )),
        (None, None) => None,
        _ => {
            return Err(savvy::Error::new(
                "inequality constraints require both `G` and `h` to be provided",
            ));
        }
    };

    let res = solve_qp(h_ref, c, eq_pair, ineq_pair, &cfg).map_err(so_err)?;
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "x", OwnedRealSexp::try_from_slice(&res.x)?)?;
    out.set_name_and_value(1, "y", OwnedRealSexp::try_from_slice(&res.y)?)?;
    out.set_name_and_value(2, "z", OwnedRealSexp::try_from_slice(&res.z)?)?;
    out.set_name_and_value(3, "s", OwnedRealSexp::try_from_slice(&res.s)?)?;
    out.set_name_and_value(
        4,
        "objective",
        OwnedRealSexp::try_from_scalar(res.objective)?,
    )?;
    out.set_name_and_value(
        5,
        "primal_residual",
        OwnedRealSexp::try_from_scalar(res.primal_residual)?,
    )?;
    out.set_name_and_value(
        6,
        "dual_residual",
        OwnedRealSexp::try_from_scalar(res.dual_residual)?,
    )?;
    out.set_name_and_value(
        7,
        "duality_gap",
        OwnedRealSexp::try_from_scalar(res.duality_gap)?,
    )?;
    out.set_name_and_value(
        8,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(9, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(
        10,
        "status",
        OwnedStringSexp::try_from_scalar(optim_status_str(res.status))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_solve_lp(
    c_vec: RealSexp,
    a_mat: RealSexp,
    b_vec: RealSexp,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let c = validate_finite_real_slice("c", c_vec.as_slice())?;
    let a = real_matrix_as_mat_ref(&a_mat, "A")?;
    let b = validate_finite_real_slice("b", b_vec.as_slice())?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let cfg = IpmConfig {
        max_iter: mi,
        tol: t,
        ..IpmConfig::default()
    };

    let res = solve_lp(c, a, b, &cfg).map_err(so_err)?;
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "x", OwnedRealSexp::try_from_slice(&res.x)?)?;
    out.set_name_and_value(1, "y", OwnedRealSexp::try_from_slice(&res.y)?)?;
    out.set_name_and_value(2, "s", OwnedRealSexp::try_from_slice(&res.s)?)?;
    out.set_name_and_value(
        3,
        "objective",
        OwnedRealSexp::try_from_scalar(res.objective)?,
    )?;
    out.set_name_and_value(
        4,
        "primal_residual",
        OwnedRealSexp::try_from_scalar(res.primal_residual)?,
    )?;
    out.set_name_and_value(
        5,
        "dual_residual",
        OwnedRealSexp::try_from_scalar(res.dual_residual)?,
    )?;
    out.set_name_and_value(
        6,
        "duality_gap",
        OwnedRealSexp::try_from_scalar(res.duality_gap)?,
    )?;
    out.set_name_and_value(
        7,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(8, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(
        9,
        "status",
        OwnedStringSexp::try_from_scalar(optim_status_str(res.status))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_nnls(x: RealSexp, y: RealSexp, max_iter: i32, tol: f64) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let cfg = CoordinateDescentConfig {
        alpha: 1.0,
        fit_intercept: false,
        non_negative: true,
        max_iter: mi,
        tol: t,
        penalty_factors: None,
    };
    let res = solve_elastic_net_cd(x_ref, y_s, None, 0.0, &cfg).map_err(so_err)?;
    let n = x_ref.nrows();
    let p = x_ref.ncols();
    let mut rss = 0.0_f64;
    for (i, &yi) in y_s.iter().enumerate().take(n) {
        let mut pred = 0.0_f64;
        for j in 0..p {
            pred += x_ref[(i, j)] * res.coef[j];
        }
        let r = yi - pred;
        rss += r * r;
    }
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "coef", OwnedRealSexp::try_from_slice(&res.coef)?)?;
    out.set_name_and_value(
        1,
        "residual_norm",
        OwnedRealSexp::try_from_scalar(rss.sqrt())?,
    )?;
    out.set_name_and_value(
        2,
        "max_kkt_violation",
        OwnedRealSexp::try_from_scalar(res.max_kkt_violation)?,
    )?;
    out.set_name_and_value(
        3,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(4, "converged", scalar_bool(res.converged)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_elastic_net_cd(
    x: RealSexp,
    y: RealSexp,
    lambda: f64,
    alpha: f64,
    fit_intercept: bool,
    non_negative: bool,
    max_iter: i32,
    tol: f64,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let lam = validate_scalar_f64(lambda, "lambda")?;
    let alp = validate_scalar_f64(alpha, "alpha")?;
    let w = opt_real_vec(weights, "weights")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let cfg = CoordinateDescentConfig {
        alpha: alp,
        fit_intercept,
        non_negative,
        max_iter: mi,
        tol: t,
        penalty_factors: None,
    };
    let res = solve_elastic_net_cd(x_ref, y_s, w.as_deref(), lam, &cfg).map_err(so_err)?;
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "intercept",
        OwnedRealSexp::try_from_scalar(res.intercept)?,
    )?;
    out.set_name_and_value(1, "coef", OwnedRealSexp::try_from_slice(&res.coef)?)?;
    out.set_name_and_value(2, "lambda", OwnedRealSexp::try_from_scalar(res.lambda)?)?;
    out.set_name_and_value(
        3,
        "objective",
        OwnedRealSexp::try_from_scalar(res.objective)?,
    )?;
    out.set_name_and_value(
        4,
        "max_kkt_violation",
        OwnedRealSexp::try_from_scalar(res.max_kkt_violation)?,
    )?;
    out.set_name_and_value(
        5,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(6, "converged", scalar_bool(res.converged)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_solve_quantile_lp(
    x: RealSexp,
    y: RealSexp,
    tau: f64,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let tau_v = validate_scalar_f64(tau, "tau")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let cfg = IpmConfig {
        max_iter: mi,
        tol: t,
        ..IpmConfig::default()
    };
    let res = solve_quantile_lp(x_ref, y_s, tau_v, &cfg).map_err(so_err)?;
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "coef", OwnedRealSexp::try_from_slice(&res.coef)?)?;
    out.set_name_and_value(
        1,
        "check_loss",
        OwnedRealSexp::try_from_scalar(res.check_loss)?,
    )?;
    out.set_name_and_value(
        2,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(3, "converged", scalar_bool(res.converged)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_project_simplex(v: RealSexp, radius: f64) -> savvy::Result<Sexp> {
    let vs = validate_finite_real_slice("v", v.as_slice())?;
    let r = validate_scalar_f64(radius, "radius")?;
    let out = project_simplex(vs, r).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&out)?.into())
}
