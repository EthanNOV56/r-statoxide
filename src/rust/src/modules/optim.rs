//! Numerical optimization kernel (`so-optim`) via `savvy`.
//!
//! Exposes 1D Brent/Golden-section root & minimization, Nelder-Mead, Powell,
//! BFGS, L-BFGS, L-BFGS-B, Trust-Region Newton-CG, Levenberg-Marquardt,
//! FISTA proximal gradient (all with safe R `FunctionSexp` callbacks),
//! Mehrotra IPM QP/LP/Quantile-LP, NNLS, ElasticNet CD/path/Gram solvers,
//! non-negative Gram Ridge active-set, and exact simplex/box-simplex projection.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with optional solver arguments"
)]

use std::cell::RefCell;

use savvy::{
    savvy, FunctionArgs, FunctionSexp, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, TypedSexp,
};
use so_core::{SoError, SoResult};
use so_linalg::Mat;
use so_optim::{
    brent_min_try, brent_root_try, compute_lambda_max, golden_section_min, minimize_bfgs,
    minimize_fista, minimize_lbfgs, minimize_lbfgs_b, minimize_levenberg_marquardt,
    minimize_trust_region_ncg, nelder_mead, powell, project_box_simplex, project_simplex,
    solve_elastic_net_cd, solve_elastic_net_gram_cd, solve_elastic_net_gram_path,
    solve_elastic_net_path, solve_log_barrier_qp, solve_lp,
    solve_non_negative_gram_ridge_active_set, solve_qp, solve_quantile_lp, solve_woodbury_admm_qp,
    standardize_columns, unscale_elastic_net, AdmmQpConfig, AdmmWarmStart, Bounds,
    CoordinateDescentConfig, DiffObjective, FiniteDiffObjective, FistaConfig, GramSufficientStats,
    IpmConfig, LbfgsConfig, LeastSquaresObjective, LevenbergMarquardtConfig, LogBarrierQpConfig,
    NelderMeadConfig, OptimConfig, OptimResult, OptimStatus, PowellConfig, ScalarObjective,
    TrustRegionConfig, TwiceDiffObjective,
};

use crate::convert::{
    mat_to_r_matrix, opt_real_vec, rows_to_r_matrix, scalar_bool, so_err, usize_to_i32,
};
use crate::na_bridge::{
    classify_real, is_r_na_int, real_matrix_as_mat_ref, validate_finite_real_slice,
    validate_nonneg_usize, validate_positive_usize, validate_scalar_f64, RealSentinel,
};

fn optim_status_str(status: OptimStatus) -> &'static str {
    match status {
        OptimStatus::Converged => "converged",
        OptimStatus::MaxIterations => "max_iterations",
        OptimStatus::LineSearchFailed => "line_search_failed",
        OptimStatus::Stagnated => "stagnated",
        OptimStatus::PrimalInfeasible => "primal_infeasible",
        OptimStatus::DualInfeasible => "dual_infeasible",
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

fn copy_r_vec_sexp(sexp: Sexp, expected: usize, out: &mut [f64], ctx: &str) -> SoResult<()> {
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
        }
        _ => {
            return Err(SoError::InvalidInput(format!(
                "{ctx} must return a numeric vector"
            )));
        }
    }
    Ok(())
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
    let copy_res = copy_r_vec_sexp(sexp, expected, out, "R vector callback");
    drop(res);
    copy_res
}

fn eval_r_vec_two_vecs(
    func: &FunctionSexp,
    x: &[f64],
    v: &[f64],
    expected: usize,
    out: &mut [f64],
    ctx: &str,
) -> SoResult<()> {
    let mut args = FunctionArgs::new();
    let x_sexp = OwnedRealSexp::try_from_slice(x)
        .map_err(|e| SoError::InvalidInput(format!("{ctx} argument 1 error: {e}")))?;
    let v_sexp = OwnedRealSexp::try_from_slice(v)
        .map_err(|e| SoError::InvalidInput(format!("{ctx} argument 2 error: {e}")))?;
    args.add("", x_sexp)
        .map_err(|e| SoError::InvalidInput(format!("{ctx} args error: {e}")))?;
    args.add("", v_sexp)
        .map_err(|e| SoError::InvalidInput(format!("{ctx} args error: {e}")))?;
    let res = func
        .call(args)
        .map_err(|e| SoError::InvalidInput(format!("{ctx} evaluation failed: {e}")))?;
    let sexp = Sexp(res.inner());
    let copy_res = copy_r_vec_sexp(sexp, expected, out, ctx);
    drop(res);
    copy_res
}

fn eval_r_prox(func: &FunctionSexp, v: &[f64], step: f64, out: &mut [f64]) -> SoResult<()> {
    let mut args = FunctionArgs::new();
    let v_sexp = OwnedRealSexp::try_from_slice(v)
        .map_err(|e| SoError::InvalidInput(format!("R prox callback v error: {e}")))?;
    let step_sexp = OwnedRealSexp::try_from_scalar(step)
        .map_err(|e| SoError::InvalidInput(format!("R prox callback step error: {e}")))?;
    args.add("", v_sexp)
        .map_err(|e| SoError::InvalidInput(format!("R prox callback args error: {e}")))?;
    args.add("", step_sexp)
        .map_err(|e| SoError::InvalidInput(format!("R prox callback args error: {e}")))?;
    let res = func
        .call(args)
        .map_err(|e| SoError::InvalidInput(format!("R prox callback failed: {e}")))?;
    let sexp = Sexp(res.inner());
    let copy_res = copy_r_vec_sexp(sexp, out.len(), out, "R prox callback");
    drop(res);
    copy_res
}

fn eval_r_jacobian(func: &FunctionSexp, x: &[f64]) -> SoResult<Mat<f64>> {
    let mut args = FunctionArgs::new();
    let x_sexp = OwnedRealSexp::try_from_slice(x)
        .map_err(|e| SoError::InvalidInput(format!("R jacobian callback argument error: {e}")))?;
    args.add("", x_sexp)
        .map_err(|e| SoError::InvalidInput(format!("R jacobian callback args error: {e}")))?;
    let res = func
        .call(args)
        .map_err(|e| SoError::InvalidInput(format!("R jacobian callback failed: {e}")))?;
    let sexp = Sexp(res.inner());
    let mat_res = match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let mref = real_matrix_as_mat_ref(&r, "jacobian")
                .map_err(|e| SoError::InvalidInput(format!("R jacobian callback error: {e}")))?;
            Ok(mref.to_owned_mat())
        }
        _ => Err(SoError::InvalidInput(
            "R jacobian callback must return a numeric 2D matrix".to_owned(),
        )),
    };
    drop(res);
    mat_res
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

struct RTwiceDiffHvpObj<'a> {
    func: &'a FunctionSexp,
    grad: &'a FunctionSexp,
    hvp: &'a FunctionSexp,
}

impl ScalarObjective for RTwiceDiffHvpObj<'_> {
    fn value(&self, x: &[f64]) -> SoResult<f64> {
        eval_r_scalar(self.func, x)
    }
}

impl DiffObjective for RTwiceDiffHvpObj<'_> {
    fn value_and_grad(&self, x: &[f64], grad: &mut [f64]) -> SoResult<f64> {
        let v = eval_r_scalar(self.func, x)?;
        eval_r_vec(self.grad, x, x.len(), grad)?;
        Ok(v)
    }
}

impl TwiceDiffObjective for RTwiceDiffHvpObj<'_> {
    fn hessian(&self, _x: &[f64]) -> SoResult<Mat<f64>> {
        Err(SoError::UnsupportedOperation(
            "dense Hessian is not provided when using custom HVP".to_owned(),
        ))
    }

    fn has_custom_hvp(&self) -> bool {
        true
    }

    fn hvp(&self, x: &[f64], v: &[f64], out: &mut [f64]) -> SoResult<()> {
        eval_r_vec_two_vecs(self.hvp, x, v, out.len(), out, "R hvp callback")
    }
}

struct RLsFdObj<'a> {
    residuals: &'a FunctionSexp,
    m: usize,
}

impl LeastSquaresObjective for RLsFdObj<'_> {
    fn residual_len(&self) -> usize {
        self.m
    }

    fn residuals(&self, x: &[f64], out: &mut [f64]) -> SoResult<()> {
        eval_r_vec(self.residuals, x, self.m, out)
    }
}

struct RLsJacObj<'a> {
    residuals: &'a FunctionSexp,
    jacobian: &'a FunctionSexp,
    m: usize,
}

impl LeastSquaresObjective for RLsJacObj<'_> {
    fn residual_len(&self) -> usize {
        self.m
    }

    fn residuals(&self, x: &[f64], out: &mut [f64]) -> SoResult<()> {
        eval_r_vec(self.residuals, x, self.m, out)
    }

    fn jacobian(&self, x: &[f64]) -> SoResult<Mat<f64>> {
        eval_r_jacobian(self.jacobian, x)
    }
}

fn optim_result_to_r(res: OptimResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(9, true)?;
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
    match res.inv_hessian {
        Some(h) => {
            out.set_name_and_value(8, "inv_hessian", mat_to_r_matrix(h.as_ref(), None, None)?)?
        }
        None => out.set_name_and_value(8, "inv_hessian", NullSexp)?,
    }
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

fn expand_box_bound(bound: RealSexp, dim: usize, name: &str) -> savvy::Result<Vec<f64>> {
    let s = bound.as_slice();
    let vals: Vec<f64> = if s.len() == 1 {
        vec![s[0]; dim]
    } else if s.len() == dim {
        s.to_vec()
    } else {
        return Err(savvy::Error::new(format!(
            "`{name}` must have length 1 or {dim}, got {}",
            s.len()
        )));
    };
    for (i, &v) in vals.iter().enumerate() {
        if v.is_nan() {
            return Err(savvy::Error::new(format!(
                "`{name}` contains NA/NaN at 1-based index {}",
                i + 1
            )));
        }
    }
    Ok(vals)
}

// ---------------------------------------------------------------------------
// 1D Root & Minimization
// ---------------------------------------------------------------------------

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
fn rs_optim_golden_section_min(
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
    let cb_err: RefCell<Option<SoError>> = RefCell::new(None);
    let res = golden_section_min(
        |x| {
            if cb_err.borrow().is_some() {
                return f64::NAN;
            }
            match eval_r_scalar(&f, &[x]) {
                Ok(v) => v,
                Err(e) => {
                    *cb_err.borrow_mut() = Some(e);
                    f64::NAN
                }
            }
        },
        a,
        b,
        t,
        mi,
    );
    if let Some(e) = cb_err.into_inner() {
        return Err(so_err(e));
    }
    let (x_min, f_min) = res.map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "minimum", OwnedRealSexp::try_from_scalar(x_min)?)?;
    out.set_name_and_value(1, "objective", OwnedRealSexp::try_from_scalar(f_min)?)?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Unconstrained, Box-Constrained, Second-Order, NLS & Proximal Solvers
// ---------------------------------------------------------------------------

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
fn rs_optim_bfgs(
    par: RealSexp,
    func: Sexp,
    max_iter: i32,
    grad_tol: f64,
    grad: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    let f = FunctionSexp::try_from(func)?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let gt = validate_scalar_f64(grad_tol, "grad_tol")?;
    let cfg = OptimConfig {
        max_iter: mi,
        grad_tol: gt,
        ..OptimConfig::default()
    };

    let res = match grad {
        Some(g_sexp) if !g_sexp.is_null() => {
            let g_fn = FunctionSexp::try_from(g_sexp)?;
            let obj = RDiffObj {
                func: &f,
                grad: &g_fn,
            };
            minimize_bfgs(&obj, x0, &cfg).map_err(so_err)?
        }
        _ => {
            let scalar_obj = RScalarObj { func: &f };
            let fd_obj = FiniteDiffObjective::new(&scalar_obj);
            minimize_bfgs(&fd_obj, x0, &cfg).map_err(so_err)?
        }
    };
    optim_result_to_r(res)
}

#[savvy]
fn rs_optim_lbfgs(
    par: RealSexp,
    func: Sexp,
    memory: i32,
    max_iter: i32,
    grad_tol: f64,
    grad: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    let f = FunctionSexp::try_from(func)?;
    let m = validate_positive_usize(memory, "memory")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let gt = validate_scalar_f64(grad_tol, "grad_tol")?;
    let cfg = LbfgsConfig {
        optim: OptimConfig {
            max_iter: mi,
            grad_tol: gt,
            ..OptimConfig::default()
        },
        memory: m,
        ..LbfgsConfig::default()
    };

    let res = match grad {
        Some(g_sexp) if !g_sexp.is_null() => {
            let g_fn = FunctionSexp::try_from(g_sexp)?;
            let obj = RDiffObj {
                func: &f,
                grad: &g_fn,
            };
            minimize_lbfgs(&obj, x0, &cfg).map_err(so_err)?
        }
        _ => {
            let scalar_obj = RScalarObj { func: &f };
            let fd_obj = FiniteDiffObjective::new(&scalar_obj);
            minimize_lbfgs(&fd_obj, x0, &cfg).map_err(so_err)?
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
fn rs_optim_powell(
    par: RealSexp,
    func: Sexp,
    max_iter: i32,
    f_tol: f64,
    x_tol: f64,
    line_tol: f64,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    let f = FunctionSexp::try_from(func)?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let ft = validate_scalar_f64(f_tol, "f_tol")?;
    let xt = validate_scalar_f64(x_tol, "x_tol")?;
    let lt = validate_scalar_f64(line_tol, "line_tol")?;
    let cfg = PowellConfig {
        max_iter: mi,
        f_tol: ft,
        x_tol: xt,
        line_tol: lt,
    };
    let obj = RScalarObj { func: &f };
    let res = powell(&obj, x0, &cfg).map_err(so_err)?;
    optim_result_to_r(res)
}

#[savvy]
fn rs_optim_trust_region_ncg(
    par: RealSexp,
    func: Sexp,
    max_iter: i32,
    grad_tol: f64,
    initial_radius: f64,
    max_radius: f64,
    eta: f64,
    grad: Option<Sexp>,
    hvp: Option<Sexp>,
    cg_max_iter: Option<i32>,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    let f = FunctionSexp::try_from(func)?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let gt = validate_scalar_f64(grad_tol, "grad_tol")?;
    let ir = validate_scalar_f64(initial_radius, "initial_radius")?;
    let mr = validate_scalar_f64(max_radius, "max_radius")?;
    let eta_v = validate_scalar_f64(eta, "eta")?;
    let cg_mi = match cg_max_iter {
        None => None,
        Some(v) => Some(validate_positive_usize(v, "cg_max_iter")?),
    };
    let cfg = TrustRegionConfig {
        optim: OptimConfig {
            max_iter: mi,
            grad_tol: gt,
            ..OptimConfig::default()
        },
        initial_radius: ir,
        max_radius: mr,
        eta: eta_v,
        cg_max_iter: cg_mi,
    };

    let has_grad = matches!(&grad, Some(s) if !s.is_null());
    let has_hvp = matches!(&hvp, Some(s) if !s.is_null());
    let res = match (has_grad, has_hvp) {
        (true, true) => {
            let g_fn = match grad {
                Some(s) => FunctionSexp::try_from(s)?,
                None => return Err(savvy::Error::new("missing `grad` function")),
            };
            let h_fn = match hvp {
                Some(s) => FunctionSexp::try_from(s)?,
                None => return Err(savvy::Error::new("missing `hvp` function")),
            };
            let obj = RTwiceDiffHvpObj {
                func: &f,
                grad: &g_fn,
                hvp: &h_fn,
            };
            minimize_trust_region_ncg(&obj, x0, &cfg).map_err(so_err)?
        }
        (false, false) => {
            let scalar_obj = RScalarObj { func: &f };
            let fd_obj = FiniteDiffObjective::new(&scalar_obj);
            minimize_trust_region_ncg(&fd_obj, x0, &cfg).map_err(so_err)?
        }
        _ => {
            return Err(savvy::Error::new(
                "trust_region_ncg requires either both `grad` and `hvp` or neither (for finite differences)",
            ));
        }
    };
    optim_result_to_r(res)
}

#[savvy]
fn rs_optim_levenberg_marquardt(
    par: RealSexp,
    residuals: Sexp,
    max_iter: i32,
    grad_tol: f64,
    initial_damping: f64,
    jacobian: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    if x0.is_empty() {
        return Err(savvy::Error::new(
            "levenberg_marquardt: `par` must be non-empty",
        ));
    }
    let res_fn = FunctionSexp::try_from(residuals)?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let gt = validate_scalar_f64(grad_tol, "grad_tol")?;
    let damp = validate_scalar_f64(initial_damping, "initial_damping")?;

    // Probe residual length at initial parameters.
    let mut probe_args = FunctionArgs::new();
    probe_args.add("", OwnedRealSexp::try_from_slice(x0)?)?;
    let probe_res = res_fn.call(probe_args)?;
    let probe_sexp = Sexp(probe_res.inner());
    let m = match probe_sexp.into_typed() {
        TypedSexp::Real(r) => r.as_slice().len(),
        TypedSexp::Integer(iv) => iv.as_slice().len(),
        _ => {
            drop(probe_res);
            return Err(savvy::Error::new(
                "levenberg_marquardt: `residuals` must return a numeric vector",
            ));
        }
    };
    drop(probe_res);
    if m == 0 {
        return Err(savvy::Error::new(
            "levenberg_marquardt: `residuals` must return a non-empty vector",
        ));
    }

    let cfg = LevenbergMarquardtConfig {
        optim: OptimConfig {
            max_iter: mi,
            grad_tol: gt,
            ..OptimConfig::default()
        },
        initial_damping: damp,
        ..LevenbergMarquardtConfig::default()
    };

    let res = match jacobian {
        Some(j_sexp) if !j_sexp.is_null() => {
            let j_fn = FunctionSexp::try_from(j_sexp)?;
            let obj = RLsJacObj {
                residuals: &res_fn,
                jacobian: &j_fn,
                m,
            };
            minimize_levenberg_marquardt(&obj, x0, &cfg).map_err(so_err)?
        }
        _ => {
            let obj = RLsFdObj {
                residuals: &res_fn,
                m,
            };
            minimize_levenberg_marquardt(&obj, x0, &cfg).map_err(so_err)?
        }
    };
    optim_result_to_r(res)
}

#[savvy]
fn rs_optim_fista(
    par: RealSexp,
    func: Sexp,
    prox: Sexp,
    step_size: f64,
    max_iter: i32,
    grad_tol: f64,
    adaptive_restart: bool,
    grad: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let x0 = validate_finite_real_slice("par", par.as_slice())?;
    let f_fn = FunctionSexp::try_from(func)?;
    let p_fn = FunctionSexp::try_from(prox)?;
    let ss = validate_scalar_f64(step_size, "step_size")?;
    if ss <= 0.0 {
        return Err(savvy::Error::new(
            "fista: `step_size` must be strictly positive",
        ));
    }
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let gt = validate_scalar_f64(grad_tol, "grad_tol")?;
    let cfg = FistaConfig {
        optim: OptimConfig {
            max_iter: mi,
            grad_tol: gt,
            ..OptimConfig::default()
        },
        initial_lipschitz: 1.0 / ss,
        adaptive_restart,
        ..FistaConfig::default()
    };

    let res = match grad {
        Some(g_sexp) if !g_sexp.is_null() => {
            let g_fn = FunctionSexp::try_from(g_sexp)?;
            let obj = RDiffObj {
                func: &f_fn,
                grad: &g_fn,
            };
            minimize_fista(
                &obj,
                |v, step, out| eval_r_prox(&p_fn, v, step, out),
                x0,
                &cfg,
            )
            .map_err(so_err)?
        }
        _ => {
            let scalar_obj = RScalarObj { func: &f_fn };
            let fd_obj = FiniteDiffObjective::new(&scalar_obj);
            minimize_fista(
                &fd_obj,
                |v, step, out| eval_r_prox(&p_fn, v, step, out),
                x0,
                &cfg,
            )
            .map_err(so_err)?
        }
    };
    optim_result_to_r(res)
}

// ---------------------------------------------------------------------------
// Conic IPM (QP / LP / Quantile LP), NNLS, ElasticNet & Simplex Projections
// ---------------------------------------------------------------------------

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
fn rs_optim_compute_lambda_max(
    x: RealSexp,
    y: RealSexp,
    alpha: f64,
    standardize: bool,
    fit_intercept: bool,
    weights: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let alp = validate_scalar_f64(alpha, "alpha")?;
    let w = opt_real_vec(weights, "weights")?;
    let cfg = CoordinateDescentConfig {
        alpha: alp,
        fit_intercept,
        ..CoordinateDescentConfig::default()
    };
    let lmax = if !standardize || x_ref.nrows() == 0 || x_ref.ncols() == 0 {
        compute_lambda_max(x_ref, y_s, w.as_deref(), &cfg).map_err(so_err)?
    } else {
        let std_cols = standardize_columns(x_ref, w.as_deref(), fit_intercept).map_err(so_err)?;
        compute_lambda_max(std_cols.x.as_ref(), y_s, w.as_deref(), &cfg).map_err(so_err)?
    };
    Ok(OwnedRealSexp::try_from_scalar(lmax)?.into())
}

#[savvy]
fn rs_optim_elastic_net_path(
    x: RealSexp,
    y: RealSexp,
    lambdas: RealSexp,
    alpha: f64,
    standardize: bool,
    fit_intercept: bool,
    non_negative: bool,
    max_iter: i32,
    tol: f64,
    weights: Option<RealSexp>,
    penalty_factors: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let lam_s = validate_finite_real_slice("lambdas", lambdas.as_slice())?;
    let alp = validate_scalar_f64(alpha, "alpha")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let w = opt_real_vec(weights, "weights")?;
    let pf = opt_real_vec(penalty_factors, "penalty_factors")?;
    let cfg = CoordinateDescentConfig {
        alpha: alp,
        fit_intercept,
        non_negative,
        max_iter: mi,
        tol: t,
        penalty_factors: pf,
    };

    let res = if !standardize || x_ref.nrows() == 0 || x_ref.ncols() == 0 {
        solve_elastic_net_path(x_ref, y_s, w.as_deref(), lam_s, &cfg).map_err(so_err)?
    } else {
        let std_cols = standardize_columns(x_ref, w.as_deref(), fit_intercept).map_err(so_err)?;
        let mut path = solve_elastic_net_path(std_cols.x.as_ref(), y_s, w.as_deref(), lam_s, &cfg)
            .map_err(so_err)?;
        for (coef, intercept) in path.coefs.iter_mut().zip(path.intercepts.iter_mut()) {
            unscale_elastic_net(
                coef,
                intercept,
                &std_cols.means,
                &std_cols.stds,
                fit_intercept,
            )
            .map_err(so_err)?;
        }
        path
    };

    let iters_i32: Vec<i32> = res.iterations.iter().map(|&it| usize_to_i32(it)).collect();
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&res.lambdas)?)?;
    out.set_name_and_value(
        1,
        "intercepts",
        OwnedRealSexp::try_from_slice(&res.intercepts)?,
    )?;
    out.set_name_and_value(2, "coefs", rows_to_r_matrix(&res.coefs)?)?;
    out.set_name_and_value(
        3,
        "objectives",
        OwnedRealSexp::try_from_slice(&res.objectives)?,
    )?;
    out.set_name_and_value(
        4,
        "max_kkt_violations",
        OwnedRealSexp::try_from_slice(&res.max_kkt_violations)?,
    )?;
    out.set_name_and_value(
        5,
        "iterations",
        OwnedIntegerSexp::try_from_slice(&iters_i32)?,
    )?;
    out.set_name_and_value(
        6,
        "converged",
        OwnedLogicalSexp::try_from_slice(&res.converged)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_elastic_net_gram_cd(
    xtx: RealSexp,
    xty: RealSexp,
    n: i32,
    lambda: f64,
    alpha: f64,
    fit_intercept: bool,
    non_negative: bool,
    max_iter: i32,
    tol: f64,
    x_mean: Option<RealSexp>,
    y_mean: Option<f64>,
    warm_start: Option<RealSexp>,
    penalty_factors: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let xtx_ref = real_matrix_as_mat_ref(&xtx, "xtx")?;
    let xty_s = validate_finite_real_slice("xty", xty.as_slice())?;
    let n_u = validate_positive_usize(n, "n")?;
    let lam = validate_scalar_f64(lambda, "lambda")?;
    let alp = validate_scalar_f64(alpha, "alpha")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let xm = opt_real_vec(x_mean, "x_mean")?;
    let ym = match y_mean {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "y_mean")?),
    };
    let ws = opt_real_vec(warm_start, "warm_start")?;
    let pf = opt_real_vec(penalty_factors, "penalty_factors")?;

    let cfg = CoordinateDescentConfig {
        alpha: alp,
        fit_intercept,
        non_negative,
        max_iter: mi,
        tol: t,
        penalty_factors: pf,
    };
    let gram = GramSufficientStats {
        xtx: xtx_ref,
        xty: xty_s,
        n: n_u,
        x_mean: xm.as_deref(),
        y_mean: ym,
    };
    let res = solve_elastic_net_gram_cd(&gram, lam, ws.as_deref(), &cfg).map_err(so_err)?;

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
fn rs_optim_elastic_net_gram_path(
    xtx: RealSexp,
    xty: RealSexp,
    n: i32,
    lambdas: RealSexp,
    alpha: f64,
    fit_intercept: bool,
    non_negative: bool,
    max_iter: i32,
    tol: f64,
    x_mean: Option<RealSexp>,
    y_mean: Option<f64>,
    penalty_factors: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let xtx_ref = real_matrix_as_mat_ref(&xtx, "xtx")?;
    let xty_s = validate_finite_real_slice("xty", xty.as_slice())?;
    let n_u = validate_positive_usize(n, "n")?;
    let lam_s = validate_finite_real_slice("lambdas", lambdas.as_slice())?;
    let alp = validate_scalar_f64(alpha, "alpha")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let xm = opt_real_vec(x_mean, "x_mean")?;
    let ym = match y_mean {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "y_mean")?),
    };
    let pf = opt_real_vec(penalty_factors, "penalty_factors")?;

    let cfg = CoordinateDescentConfig {
        alpha: alp,
        fit_intercept,
        non_negative,
        max_iter: mi,
        tol: t,
        penalty_factors: pf,
    };
    let gram = GramSufficientStats {
        xtx: xtx_ref,
        xty: xty_s,
        n: n_u,
        x_mean: xm.as_deref(),
        y_mean: ym,
    };
    let items = solve_elastic_net_gram_path(&gram, lam_s, &cfg).map_err(so_err)?;

    let k = items.len();
    let mut lambdas_out = Vec::with_capacity(k);
    let mut intercepts = Vec::with_capacity(k);
    let mut coefs = Vec::with_capacity(k);
    let mut objectives = Vec::with_capacity(k);
    let mut max_kkt_violations = Vec::with_capacity(k);
    let mut iterations = Vec::with_capacity(k);
    let mut converged = Vec::with_capacity(k);
    for item in items {
        lambdas_out.push(item.lambda);
        intercepts.push(item.intercept);
        coefs.push(item.coef);
        objectives.push(item.objective);
        max_kkt_violations.push(item.max_kkt_violation);
        iterations.push(usize_to_i32(item.iterations));
        converged.push(item.converged);
    }

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "lambdas", OwnedRealSexp::try_from_slice(&lambdas_out)?)?;
    out.set_name_and_value(1, "intercepts", OwnedRealSexp::try_from_slice(&intercepts)?)?;
    out.set_name_and_value(2, "coefs", rows_to_r_matrix(&coefs)?)?;
    out.set_name_and_value(3, "objectives", OwnedRealSexp::try_from_slice(&objectives)?)?;
    out.set_name_and_value(
        4,
        "max_kkt_violations",
        OwnedRealSexp::try_from_slice(&max_kkt_violations)?,
    )?;
    out.set_name_and_value(
        5,
        "iterations",
        OwnedIntegerSexp::try_from_slice(&iterations)?,
    )?;
    out.set_name_and_value(
        6,
        "converged",
        OwnedLogicalSexp::try_from_slice(&converged)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_optim_nn_gram_ridge_active_set(
    g_psd: RealSexp,
    xty: RealSexp,
    n: i32,
    lambda: f64,
    tol: f64,
    init_coef: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let g_ref = real_matrix_as_mat_ref(&g_psd, "g_psd")?;
    let xty_s = validate_finite_real_slice("xty", xty.as_slice())?;
    let n_u = validate_positive_usize(n, "n")?;
    let lam = validate_scalar_f64(lambda, "lambda")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let init = opt_real_vec(init_coef, "init_coef")?;
    let coef = solve_non_negative_gram_ridge_active_set(g_ref, xty_s, n_u, lam, init.as_deref(), t)
        .map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&coef)?.into())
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

#[savvy]
fn rs_optim_project_box_simplex(
    v: RealSexp,
    lb: RealSexp,
    ub: RealSexp,
    target_sum: f64,
) -> savvy::Result<Sexp> {
    let vs = validate_finite_real_slice("v", v.as_slice())?;
    let lb_v = expand_box_bound(lb, vs.len(), "lb")?;
    let ub_v = expand_box_bound(ub, vs.len(), "ub")?;
    let ts = validate_scalar_f64(target_sum, "target_sum")?;
    let out = project_box_simplex(vs, &lb_v, &ub_v, ts).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&out)?.into())
}

fn extract_warm_start_vec(ws_list: &ListSexp, key: &str) -> savvy::Result<Vec<f64>> {
    let field_name = format!("warm_start${key}");
    for (name, val) in ws_list.iter() {
        if name == key {
            if val.is_null() {
                return Ok(Vec::new());
            }
            return match val.into_typed() {
                TypedSexp::Real(r) => {
                    let s = validate_finite_real_slice(&field_name, r.as_slice())?;
                    Ok(s.to_vec())
                }
                TypedSexp::Integer(iv) => {
                    let raw = iv.as_slice();
                    let mut out = Vec::with_capacity(raw.len());
                    for (idx, &v) in raw.iter().enumerate() {
                        if is_r_na_int(v) {
                            return Err(savvy::Error::new(format!(
                                "missing NA_integer_ in `{field_name}` at 1-based index {}",
                                idx + 1
                            )));
                        }
                        out.push(f64::from(v));
                    }
                    Ok(out)
                }
                _ => Err(savvy::Error::new(format!(
                    "`{field_name}` must be a numeric vector"
                ))),
            };
        }
    }
    Ok(Vec::new())
}

fn extract_admm_warm_start(ws_list: &ListSexp) -> savvy::Result<AdmmWarmStart> {
    Ok(AdmmWarmStart {
        x: extract_warm_start_vec(ws_list, "x")?,
        z_box: extract_warm_start_vec(ws_list, "z_box")?,
        z_lin: extract_warm_start_vec(ws_list, "z_lin")?,
        y_box: extract_warm_start_vec(ws_list, "y_box")?,
        y_lin: extract_warm_start_vec(ws_list, "y_lin")?,
    })
}

#[savvy]
fn rs_optim_solve_woodbury_admm_qp(
    diag_q: RealSexp,
    c: RealSexp,
    gamma: f64,
    alpha_relax: f64,
    tol: f64,
    max_iter: i32,
    adaptive_rho: bool,
    low_rank_b: Option<RealSexp>,
    l1_weight: Option<RealSexp>,
    l1_center: Option<RealSexp>,
    lb: Option<RealSexp>,
    ub: Option<RealSexp>,
    a_mat: Option<RealSexp>,
    a_lo: Option<RealSexp>,
    a_hi: Option<RealSexp>,
    rho: Option<f64>,
    warm_start: Option<ListSexp>,
) -> savvy::Result<Sexp> {
    let dq_s = validate_finite_real_slice("diag_q", diag_q.as_slice())?;
    let c_s = validate_finite_real_slice("c", c.as_slice())?;
    let n = dq_s.len();
    let gamma_v = validate_scalar_f64(gamma, "gamma")?;
    let alpha_v = validate_scalar_f64(alpha_relax, "alpha_relax")?;
    let tol_v = validate_scalar_f64(tol, "tol")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let rho_opt = match rho {
        None => None,
        Some(v) => Some(validate_scalar_f64(v, "rho")?),
    };

    let b_ref = match &low_rank_b {
        Some(b) => Some(real_matrix_as_mat_ref(b, "low_rank_b")?),
        None => None,
    };

    let (l1_scalar, l1_factors) = match l1_weight {
        None => (0.0_f64, None),
        Some(w) => {
            let ws = validate_finite_real_slice("l1_weight", w.as_slice())?;
            if ws.len() == 1 {
                (ws[0], None)
            } else {
                (1.0_f64, Some(ws.to_vec()))
            }
        }
    };

    let x0_vec = opt_real_vec(l1_center, "l1_center")?;

    let lb_vec = match lb {
        Some(b) => expand_box_bound(b, n, "lb")?,
        None => vec![f64::NEG_INFINITY; n],
    };
    let ub_vec = match ub {
        Some(b) => expand_box_bound(b, n, "ub")?,
        None => vec![f64::INFINITY; n],
    };

    let a_ref = match &a_mat {
        Some(a) => Some(real_matrix_as_mat_ref(a, "a_mat")?),
        None => None,
    };
    if a_ref.is_none() && (a_lo.is_some() || a_hi.is_some()) {
        return Err(savvy::Error::new(
            "solve_woodbury_admm_qp: `a_lo`/`a_hi` provided while `a_mat` is NULL",
        ));
    }
    let m = a_ref.map_or(0, |a| a.nrows());
    let a_lo_vec = match a_lo {
        Some(v) => Some(expand_box_bound(v, m, "a_lo")?),
        None => None,
    };
    let a_hi_vec = match a_hi {
        Some(v) => Some(expand_box_bound(v, m, "a_hi")?),
        None => None,
    };

    let mut ws = match &warm_start {
        Some(list) => extract_admm_warm_start(list)?,
        None => AdmmWarmStart::default(),
    };

    let cfg = AdmmQpConfig {
        rho: rho_opt,
        alpha_relax: alpha_v,
        tol: tol_v,
        max_iter: mi,
        adaptive_rho,
        l1_penalty_factors: l1_factors,
    };

    let res = solve_woodbury_admm_qp(
        dq_s,
        b_ref,
        gamma_v,
        c_s,
        l1_scalar,
        x0_vec.as_deref(),
        &lb_vec,
        &ub_vec,
        a_ref,
        a_lo_vec.as_deref(),
        a_hi_vec.as_deref(),
        &cfg,
        Some(&mut ws),
    )
    .map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "x", OwnedRealSexp::try_from_slice(&res.x)?)?;
    out.set_name_and_value(
        1,
        "objective",
        OwnedRealSexp::try_from_scalar(res.objective)?,
    )?;
    out.set_name_and_value(
        2,
        "primal_residual",
        OwnedRealSexp::try_from_scalar(res.primal_residual)?,
    )?;
    out.set_name_and_value(
        3,
        "dual_residual",
        OwnedRealSexp::try_from_scalar(res.dual_residual)?,
    )?;
    out.set_name_and_value(
        4,
        "max_constraint_violation",
        OwnedRealSexp::try_from_scalar(res.max_constraint_violation)?,
    )?;
    out.set_name_and_value(
        5,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(6, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(
        7,
        "status",
        OwnedStringSexp::try_from_scalar(optim_status_str(res.status))?,
    )?;
    if ws.x.is_empty() {
        out.set_name_and_value(8, "warm_start", NullSexp)?;
    } else {
        let mut ws_out = OwnedListSexp::new(5, true)?;
        ws_out.set_name_and_value(0, "x", OwnedRealSexp::try_from_slice(&ws.x)?)?;
        ws_out.set_name_and_value(1, "z_box", OwnedRealSexp::try_from_slice(&ws.z_box)?)?;
        ws_out.set_name_and_value(2, "z_lin", OwnedRealSexp::try_from_slice(&ws.z_lin)?)?;
        ws_out.set_name_and_value(3, "y_box", OwnedRealSexp::try_from_slice(&ws.y_box)?)?;
        ws_out.set_name_and_value(4, "y_lin", OwnedRealSexp::try_from_slice(&ws.y_lin)?)?;
        out.set_name_and_value(8, "warm_start", ws_out)?;
    }
    Ok(out.into())
}

#[savvy]
fn rs_optim_solve_log_barrier_qp(
    q: RealSexp,
    b: RealSexp,
    tol: f64,
    max_newton_iter: i32,
    max_ccd_iter: i32,
) -> savvy::Result<Sexp> {
    let q_ref = real_matrix_as_mat_ref(&q, "q")?;
    let b_s = validate_finite_real_slice("b", b.as_slice())?;
    let cfg = LogBarrierQpConfig {
        tol: validate_scalar_f64(tol, "tol")?,
        max_newton_iter: validate_nonneg_usize(max_newton_iter, "max_newton_iter")?,
        max_ccd_iter: validate_nonneg_usize(max_ccd_iter, "max_ccd_iter")?,
    };
    let res = solve_log_barrier_qp(q_ref, b_s, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "y", OwnedRealSexp::try_from_slice(&res.y)?)?;
    out.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(&res.weights)?)?;
    out.set_name_and_value(
        2,
        "contributions",
        OwnedRealSexp::try_from_slice(&res.contributions)?,
    )?;
    out.set_name_and_value(
        3,
        "objective",
        OwnedRealSexp::try_from_scalar(res.objective)?,
    )?;
    out.set_name_and_value(
        4,
        "max_kkt_error",
        OwnedRealSexp::try_from_scalar(res.max_kkt_error)?,
    )?;
    out.set_name_and_value(
        5,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.iterations))?,
    )?;
    out.set_name_and_value(6, "converged", scalar_bool(res.converged)?)?;
    out.set_name_and_value(7, "used_ccd_fallback", scalar_bool(res.used_ccd_fallback)?)?;
    out.set_name_and_value(
        8,
        "status",
        OwnedStringSexp::try_from_scalar(optim_status_str(res.status))?,
    )?;
    Ok(out.into())
}
