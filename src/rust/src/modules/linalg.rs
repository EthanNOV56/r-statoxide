//! Zero-copy column-major dense, banded, sparse, matrix-equation, and HDFE linear algebra
//! primitives (`so-linalg`) exposed via `savvy`.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims for sparse CSC and HDFE linear algebra"
)]

use savvy::{
    savvy, IntegerSexp, ListSexp, OwnedIntegerSexp, OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp,
    RealSexp, Sexp, TypedSexp,
};
use so_linalg::{
    banded_spd_trace_ainv_b, cholesky_with_jitter, col_ref_from_slice, col_to_vec,
    factor_equilibrated_qr_mat, generalized_eigenvalues, gram_xtwx, gram_xtx, khatri_rao,
    kronecker, mat_ref_col_major, real_eigenvalues, shrink_off_diagonal_in_place, solve_banded_spd,
    solve_discrete_lyapunov, solve_discrete_sylvester, solve_symmetric_toeplitz_into,
    sparse_spd_trace_ainv_b_with_workspace, symmetric_inverse_or_pinv, woodbury_update,
    CholeskyJitterPolicy, CholeskySolver, ColPivQrSolver, EquilibratedCholesky, EquilibratedLu,
    GenSymEig, HdfeSlopeSpec, HdfeSpec, LowRankPlusDiag, LuSolver, Mat, SparseCholesky, SparseCsc,
    SvdSolver, SymEigSolver, Workspace,
};

use crate::convert::{mat_to_r_matrix, opt_real_vec, so_err, usize_to_i32};
use crate::na_bridge::{
    extract_group_ids, is_r_na_int, is_r_na_logical, real_matrix_as_mat_ref,
    validate_finite_real_slice, validate_positive_usize, validate_scalar_f64,
};

fn extract_lower_bands_mat(x: &RealSexp, name: &str) -> savvy::Result<Vec<Vec<f64>>> {
    let m = real_matrix_as_mat_ref(x, name)?;
    Ok((0..m.nrows())
        .map(|r| (0..m.ncols()).map(|c| m[(r, c)]).collect())
        .collect())
}

fn csc_to_triplets(
    ncols: usize,
    col_ptr: &[i32],
    row_idx: &[i32],
    values: &[f64],
) -> savvy::Result<Vec<(usize, usize, f64)>> {
    if col_ptr.len() != ncols + 1 {
        return Err(savvy::Error::new(format!(
            "CSC col_ptr length mismatch: expected {} (ncols + 1), got {}",
            ncols + 1,
            col_ptr.len()
        )));
    }
    if row_idx.len() != values.len() {
        return Err(savvy::Error::new(format!(
            "CSC row_idx ({}) and values ({}) lengths must match",
            row_idx.len(),
            values.len()
        )));
    }
    let mut ptrs = Vec::with_capacity(col_ptr.len());
    for (i, &p) in col_ptr.iter().enumerate() {
        if is_r_na_int(p) || p < 0 {
            return Err(savvy::Error::new(format!(
                "CSC col_ptr contains NA or negative value at 1-based index {}",
                i + 1
            )));
        }
        ptrs.push(usize::try_from(p).unwrap_or(0));
    }
    let mut rows = Vec::with_capacity(row_idx.len());
    for (i, &r) in row_idx.iter().enumerate() {
        if is_r_na_int(r) || r < 0 {
            return Err(savvy::Error::new(format!(
                "CSC row_idx contains NA or negative value at 1-based index {}",
                i + 1
            )));
        }
        rows.push(usize::try_from(r).unwrap_or(0));
    }
    if ptrs[0] != 0 || ptrs[ncols] != values.len() {
        return Err(savvy::Error::new(format!(
            "invalid CSC col_ptr endpoints: start={} (expected 0), end={} (expected {})",
            ptrs[0],
            ptrs[ncols],
            values.len()
        )));
    }
    let mut triplets = Vec::with_capacity(values.len());
    for (col, window) in ptrs.windows(2).enumerate() {
        let start = window[0];
        let end = window[1];
        if end < start || end > values.len() {
            return Err(savvy::Error::new(format!(
                "non-monotonic or out-of-bounds CSC col_ptr at column {col}: [{start}, {end})"
            )));
        }
        for (&row, &val) in rows[start..end].iter().zip(&values[start..end]) {
            triplets.push((row, col, val));
        }
    }
    Ok(triplets)
}

// ---------------------------------------------------------------------------
// Existing Phase-0 Entrypoints (signatures preserved verbatim)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_linalg_col_piv_qr_ls(x: RealSexp, y: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_slice = validate_finite_real_slice("y", y.as_slice())?;
    let qr = ColPivQrSolver::factor(x_ref, None).map_err(so_err)?;
    let beta = col_to_vec(
        qr.solve_ls(col_ref_from_slice(y_slice))
            .map_err(so_err)?
            .as_ref(),
    );

    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "coefficients", OwnedRealSexp::try_from_slice(&beta)?)?;
    out.set_name_and_value(
        1,
        "rank",
        OwnedIntegerSexp::try_from_scalar(i32::try_from(qr.rank()).unwrap_or(i32::MAX))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_svd(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let svd = SvdSolver::factor_thin(x_ref).map_err(so_err)?;

    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(
        0,
        "d",
        OwnedRealSexp::try_from_slice(svd.singular_values())?,
    )?;
    out.set_name_and_value(1, "u", mat_to_r_matrix(svd.u(), None, None)?)?;
    out.set_name_and_value(2, "v", mat_to_r_matrix(svd.v(), None, None)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_cholesky_solve(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let b_slice = validate_finite_real_slice("b", b.as_slice())?;
    let chol = CholeskySolver::factor(a_ref).map_err(so_err)?;
    let sol = col_to_vec(
        chol.solve(col_ref_from_slice(b_slice))
            .map_err(so_err)?
            .as_ref(),
    );
    Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
}

// ---------------------------------------------------------------------------
// Dense Solvers: LU, Equilibrated LU/Cholesky/QR, Cholesky, SVD, Eigen
// ---------------------------------------------------------------------------

#[savvy]
fn rs_linalg_lu_solve(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let lu = LuSolver::factor(a_ref).map_err(so_err)?;
    if b.get_dim().is_some() {
        let b_ref = real_matrix_as_mat_ref(&b, "b")?;
        let sol = lu.solve_mat(b_ref).map_err(so_err)?;
        mat_to_r_matrix(sol.as_ref(), None, None)
    } else {
        let b_slice = validate_finite_real_slice("b", b.as_slice())?;
        let sol = col_to_vec(
            lu.solve(col_ref_from_slice(b_slice))
                .map_err(so_err)?
                .as_ref(),
        );
        Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
    }
}

#[savvy]
fn rs_linalg_lu_inverse(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let inv = LuSolver::factor(a_ref)
        .map_err(so_err)?
        .inverse()
        .map_err(so_err)?;
    mat_to_r_matrix(inv.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_lu_det(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let lu = LuSolver::factor(a_ref).map_err(so_err)?;
    let det = lu.det();
    let (sign, log_abs_det) = lu.log_abs_det();
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(0, "det", OwnedRealSexp::try_from_scalar(det)?)?;
    out.set_name_and_value(1, "sign", OwnedRealSexp::try_from_scalar(sign)?)?;
    out.set_name_and_value(
        2,
        "log_abs_det",
        OwnedRealSexp::try_from_scalar(log_abs_det)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_cholesky_logdet(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let chol = CholeskySolver::factor(a_ref).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(chol.log_det())?.into())
}

#[savvy]
fn rs_linalg_cholesky_inverse(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let inv = CholeskySolver::factor(a_ref)
        .map_err(so_err)?
        .inverse()
        .map_err(so_err)?;
    mat_to_r_matrix(inv.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_cholesky_with_jitter(a: RealSexp, scale_floor: f64) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let sf = validate_scalar_f64(scale_floor, "scale_floor")?;
    let chol = cholesky_with_jitter(a_ref, sf).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(
        0,
        "lower",
        mat_to_r_matrix(chol.lower_factor(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "log_det",
        OwnedRealSexp::try_from_scalar(chol.log_det())?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_equilibrated_cholesky_solve(
    a: RealSexp,
    b: RealSexp,
    adaptive_jitter: bool,
) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let policy = if adaptive_jitter {
        CholeskyJitterPolicy::AdaptiveRelative {
            initial_jitter: 1e-12,
            growth: 100.0,
            max_retries: 4,
        }
    } else {
        CholeskyJitterPolicy::Strict
    };
    let chol = match policy {
        CholeskyJitterPolicy::Strict => {
            EquilibratedCholesky::factor_strict(a_ref, "equilibrated_cholesky_solve")
                .map_err(so_err)?
        }
        other => EquilibratedCholesky::factor_with_policy(a_ref, other).map_err(so_err)?,
    };
    if b.get_dim().is_some() {
        let b_ref = real_matrix_as_mat_ref(&b, "b")?;
        let sol = chol.solve_mat(b_ref).map_err(so_err)?;
        mat_to_r_matrix(sol.as_ref(), None, None)
    } else {
        let b_slice = validate_finite_real_slice("b", b.as_slice())?;
        let sol = col_to_vec(
            chol.solve(col_ref_from_slice(b_slice))
                .map_err(so_err)?
                .as_ref(),
        );
        Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
    }
}

#[savvy]
fn rs_linalg_equilibrated_lu_solve(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let lu = EquilibratedLu::factor(a_ref).map_err(so_err)?;
    if b.get_dim().is_some() {
        let b_ref = real_matrix_as_mat_ref(&b, "b")?;
        let sol = lu.solve_mat(b_ref).map_err(so_err)?;
        mat_to_r_matrix(sol.as_ref(), None, None)
    } else {
        let b_slice = validate_finite_real_slice("b", b.as_slice())?;
        let b_col = mat_ref_col_major(b_slice, b_slice.len(), 1).map_err(so_err)?;
        let sol_mat = lu.solve_mat(b_col).map_err(so_err)?;
        let sol: Vec<f64> = (0..sol_mat.nrows()).map(|i| sol_mat[(i, 0)]).collect();
        Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
    }
}

#[savvy]
fn rs_linalg_factor_equilibrated_qr_mat(
    a: RealSexp,
    rel_tol_rows: Option<i32>,
) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let tol_rows = match rel_tol_rows {
        None => a_ref.nrows(),
        Some(v) => validate_positive_usize(v, "rel_tol_rows")?,
    };
    let (qr, scales, is_zero, a_eq) =
        factor_equilibrated_qr_mat(a_ref, tol_rows).map_err(so_err)?;
    let piv_1based: Vec<i32> = qr
        .pivot_order()
        .into_iter()
        .map(|idx| usize_to_i32(idx + 1))
        .collect();

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(qr.rank()))?,
    )?;
    out.set_name_and_value(
        1,
        "pivot_order",
        OwnedIntegerSexp::try_from_slice(&piv_1based)?,
    )?;
    out.set_name_and_value(2, "scales", OwnedRealSexp::try_from_slice(&scales)?)?;
    out.set_name_and_value(3, "is_zero", OwnedLogicalSexp::try_from_slice(&is_zero)?)?;
    out.set_name_and_value(
        4,
        "a_equilibrated",
        mat_to_r_matrix(a_eq.as_ref(), None, None)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_svd_pinv(x: RealSexp, tol: Option<f64>) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let tol_v = match tol {
        None => None,
        Some(t) => Some(validate_scalar_f64(t, "tol")?),
    };
    let pinv = SvdSolver::factor_thin(x_ref)
        .map_err(so_err)?
        .pinv(tol_v)
        .map_err(so_err)?;
    mat_to_r_matrix(pinv.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_svd_solve_ls(a: RealSexp, b: RealSexp, tol: Option<f64>) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let b_slice = validate_finite_real_slice("b", b.as_slice())?;
    let tol_v = match tol {
        None => None,
        Some(t) => Some(validate_scalar_f64(t, "tol")?),
    };
    let sol = col_to_vec(
        SvdSolver::factor_thin(a_ref)
            .map_err(so_err)?
            .solve_ls(col_ref_from_slice(b_slice), tol_v)
            .map_err(so_err)?
            .as_ref(),
    );
    Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
}

#[savvy]
fn rs_linalg_svd_cond(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let cond = SvdSolver::factor_thin(a_ref)
        .map_err(so_err)?
        .condition_number();
    Ok(OwnedRealSexp::try_from_scalar(cond)?.into())
}

#[savvy]
fn rs_linalg_svd_rank(a: RealSexp, tol: Option<f64>) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let tol_v = match tol {
        None => None,
        Some(t) => {
            let v = validate_scalar_f64(t, "tol")?;
            if v < 0.0 {
                return Err(savvy::Error::new("svd_rank: `tol` must be non-negative"));
            }
            Some(v)
        }
    };
    let r = SvdSolver::factor_thin(a_ref)
        .map_err(so_err)?
        .rank(tol_v)
        .map_err(so_err)?;
    Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(r))?.into())
}

#[savvy]
fn rs_linalg_sym_eig(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let evd = SymEigSolver::factor(a_ref).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "values",
        OwnedRealSexp::try_from_slice(evd.eigenvalues())?,
    )?;
    out.set_name_and_value(
        1,
        "vectors",
        mat_to_r_matrix(evd.eigenvectors(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "condition_number",
        OwnedRealSexp::try_from_scalar(evd.condition_number())?,
    )?;
    out.set_name_and_value(
        3,
        "effective_rank",
        OwnedRealSexp::try_from_scalar(evd.effective_rank())?,
    )?;
    out.set_name_and_value(
        4,
        "participation_ratio",
        OwnedRealSexp::try_from_scalar(evd.participation_ratio())?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_sym_eig_participation_ratio(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let pr = SymEigSolver::factor(a_ref)
        .map_err(so_err)?
        .participation_ratio();
    Ok(OwnedRealSexp::try_from_scalar(pr)?.into())
}

#[savvy]
fn rs_linalg_shrink_off_diagonal(mat: RealSexp, shrinkage: f64) -> savvy::Result<Sexp> {
    let m_ref = real_matrix_as_mat_ref(&mat, "mat")?;
    let sh = validate_scalar_f64(shrinkage, "shrinkage")?;
    let mut owned = m_ref.to_owned_mat();
    shrink_off_diagonal_in_place(owned.as_mut(), sh).map_err(so_err)?;
    mat_to_r_matrix(owned.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_sym_eig_sqrt_psd(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let root = SymEigSolver::factor(a_ref)
        .map_err(so_err)?
        .sqrt_psd()
        .map_err(so_err)?;
    mat_to_r_matrix(root.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_inv_sqrt_psd(a: RealSexp, rel_tol: f64) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let rt = validate_scalar_f64(rel_tol, "rel_tol")?;
    let mat = SymEigSolver::factor(a_ref)
        .map_err(so_err)?
        .inv_sqrt_psd(rt)
        .map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_nearest_psd(a: RealSexp, min_eig: f64) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let me = validate_scalar_f64(min_eig, "min_eig")?;
    let mat = SymEigSolver::factor(a_ref)
        .map_err(so_err)?
        .nearest_psd(me)
        .map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_psd_pinv(a: RealSexp, rel_tol: f64) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let rt = validate_scalar_f64(rel_tol, "rel_tol")?;
    let (pinv, rank) = SymEigSolver::factor(a_ref)
        .map_err(so_err)?
        .psd_pinv_with_rank(rt)
        .map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "pinv", mat_to_r_matrix(pinv.as_ref(), None, None)?)?;
    out.set_name_and_value(
        1,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(rank))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_gen_sym_eig(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let b_ref = real_matrix_as_mat_ref(&b, "b")?;
    let geig = GenSymEig::factor(a_ref, b_ref).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(
        0,
        "values",
        OwnedRealSexp::try_from_slice(geig.eigenvalues())?,
    )?;
    out.set_name_and_value(
        1,
        "vectors",
        mat_to_r_matrix(geig.eigenvectors(), None, None)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_generalized_eigenvalues(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let b_ref = real_matrix_as_mat_ref(&b, "b")?;
    let eigs = generalized_eigenvalues(a_ref, b_ref).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&eigs)?.into())
}

#[savvy]
fn rs_linalg_real_eigenvalues(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let roots = real_eigenvalues(a_ref).map_err(so_err)?;
    let re: Vec<f64> = roots.iter().map(|z| z.re).collect();
    let im: Vec<f64> = roots.iter().map(|z| z.im).collect();
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "re", OwnedRealSexp::try_from_slice(&re)?)?;
    out.set_name_and_value(1, "im", OwnedRealSexp::try_from_slice(&im)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_linalg_symmetric_inverse_or_pinv(a: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let inv = symmetric_inverse_or_pinv(a_ref).map_err(so_err)?;
    mat_to_r_matrix(inv.as_ref(), None, None)
}

// ---------------------------------------------------------------------------
// Gram, Low-Rank+Diag, Kronecker, Khatri-Rao, Woodbury & Matrix Equations
// ---------------------------------------------------------------------------

#[savvy]
fn rs_linalg_gram_xtx(x: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let g = gram_xtx(x_ref).map_err(so_err)?;
    mat_to_r_matrix(g.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_gram_xtwx(x: RealSexp, w: RealSexp) -> savvy::Result<Sexp> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let w_slice = validate_finite_real_slice("w", w.as_slice())?;
    let g = gram_xtwx(x_ref, w_slice).map_err(so_err)?;
    mat_to_r_matrix(g.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_low_rank_plus_diag_matvec(
    alpha: f64,
    b: RealSexp,
    diag: RealSexp,
    v: RealSexp,
) -> savvy::Result<Sexp> {
    let a_val = validate_scalar_f64(alpha, "alpha")?;
    let b_ref = real_matrix_as_mat_ref(&b, "b")?;
    let d_slice = validate_finite_real_slice("diag", diag.as_slice())?;
    let v_slice = validate_finite_real_slice("v", v.as_slice())?;
    let op = if d_slice.len() == 1 {
        LowRankPlusDiag::with_scalar_diag(a_val, b_ref, d_slice[0]).map_err(so_err)?
    } else {
        LowRankPlusDiag::with_diag(a_val, b_ref, d_slice).map_err(so_err)?
    };
    let y = col_to_vec(op.matvec(v_slice).map_err(so_err)?.as_ref());
    Ok(OwnedRealSexp::try_from_slice(&y)?.into())
}

#[savvy]
fn rs_linalg_low_rank_plus_diag_quad_form(
    alpha: f64,
    b: RealSexp,
    diag: RealSexp,
    v: RealSexp,
) -> savvy::Result<Sexp> {
    let a_val = validate_scalar_f64(alpha, "alpha")?;
    let b_ref = real_matrix_as_mat_ref(&b, "b")?;
    let d_slice = validate_finite_real_slice("diag", diag.as_slice())?;
    let v_slice = validate_finite_real_slice("v", v.as_slice())?;
    let op = if d_slice.len() == 1 {
        LowRankPlusDiag::with_scalar_diag(a_val, b_ref, d_slice[0]).map_err(so_err)?
    } else {
        LowRankPlusDiag::with_diag(a_val, b_ref, d_slice).map_err(so_err)?
    };
    let q = op.quad_form(v_slice).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(q)?.into())
}

#[savvy]
fn rs_linalg_kronecker(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let b_ref = real_matrix_as_mat_ref(&b, "b")?;
    let out = kronecker(a_ref, b_ref).map_err(so_err)?;
    mat_to_r_matrix(out.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_khatri_rao(a: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let b_ref = real_matrix_as_mat_ref(&b, "b")?;
    let out = khatri_rao(a_ref, b_ref).map_err(so_err)?;
    mat_to_r_matrix(out.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_woodbury_update(
    a_inv: RealSexp,
    u: RealSexp,
    c_inv: RealSexp,
    v: RealSexp,
) -> savvy::Result<Sexp> {
    let a_inv_ref = real_matrix_as_mat_ref(&a_inv, "a_inv")?;
    let u_ref = real_matrix_as_mat_ref(&u, "u")?;
    let c_inv_ref = real_matrix_as_mat_ref(&c_inv, "c_inv")?;
    let v_ref = real_matrix_as_mat_ref(&v, "v")?;
    let out = woodbury_update(a_inv_ref, u_ref, c_inv_ref, v_ref).map_err(so_err)?;
    mat_to_r_matrix(out.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_solve_discrete_lyapunov(a: RealSexp, q: RealSexp) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let q_ref = real_matrix_as_mat_ref(&q, "q")?;
    let x = solve_discrete_lyapunov(a_ref, q_ref).map_err(so_err)?;
    mat_to_r_matrix(x.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_solve_discrete_sylvester(
    a: RealSexp,
    b: RealSexp,
    c: RealSexp,
) -> savvy::Result<Sexp> {
    let a_ref = real_matrix_as_mat_ref(&a, "a")?;
    let b_ref = real_matrix_as_mat_ref(&b, "b")?;
    let c_ref = real_matrix_as_mat_ref(&c, "c")?;
    let x = solve_discrete_sylvester(a_ref, b_ref, c_ref).map_err(so_err)?;
    mat_to_r_matrix(x.as_ref(), None, None)
}

#[savvy]
fn rs_linalg_solve_symmetric_toeplitz(first_col: RealSexp, rhs: RealSexp) -> savvy::Result<Sexp> {
    let fc = validate_finite_real_slice("first_col", first_col.as_slice())?;
    let b = validate_finite_real_slice("rhs", rhs.as_slice())?;
    let mut out = vec![0.0_f64; fc.len()];
    let mut ws = Workspace::new();
    solve_symmetric_toeplitz_into(fc, b, &mut out, &mut ws).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&out)?.into())
}

// ---------------------------------------------------------------------------
// Banded, Sparse CSC & HDFE Demeaning
// ---------------------------------------------------------------------------

#[savvy]
fn rs_linalg_solve_banded_spd(lower_bands: RealSexp, b: RealSexp) -> savvy::Result<Sexp> {
    let bands = extract_lower_bands_mat(&lower_bands, "lower_bands")?;
    let b_slice = validate_finite_real_slice("b", b.as_slice())?;
    let sol = solve_banded_spd(&bands, b_slice).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
}

#[savvy]
fn rs_linalg_banded_spd_trace_ainv_b(
    a_lower_bands: RealSexp,
    b_lower_bands: RealSexp,
) -> savvy::Result<Sexp> {
    let a_bands = extract_lower_bands_mat(&a_lower_bands, "a_lower_bands")?;
    let b_bands = extract_lower_bands_mat(&b_lower_bands, "b_lower_bands")?;
    let tr = banded_spd_trace_ainv_b(&a_bands, &b_bands).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(tr)?.into())
}

#[savvy]
fn rs_linalg_sparse_csc_spmv(
    nrows: i32,
    ncols: i32,
    col_ptr: IntegerSexp,
    row_idx: IntegerSexp,
    values: RealSexp,
    x: RealSexp,
) -> savvy::Result<Sexp> {
    let nr = validate_positive_usize(nrows, "nrows")?;
    let nc = validate_positive_usize(ncols, "ncols")?;
    let val_slice = validate_finite_real_slice("values", values.as_slice())?;
    let x_slice = validate_finite_real_slice("x", x.as_slice())?;
    let triplets = csc_to_triplets(nc, col_ptr.as_slice(), row_idx.as_slice(), val_slice)?;
    let sp = SparseCsc::from_triplets(nr, nc, &triplets).map_err(so_err)?;
    let out = sp.spmv(x_slice).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&out)?.into())
}

#[savvy]
fn rs_linalg_sparse_csc_solve_spd_cg(
    nrows: i32,
    ncols: i32,
    col_ptr: IntegerSexp,
    row_idx: IntegerSexp,
    values: RealSexp,
    b: RealSexp,
    tol: f64,
    max_iter: i32,
) -> savvy::Result<Sexp> {
    let nr = validate_positive_usize(nrows, "nrows")?;
    let nc = validate_positive_usize(ncols, "ncols")?;
    let val_slice = validate_finite_real_slice("values", values.as_slice())?;
    let b_slice = validate_finite_real_slice("b", b.as_slice())?;
    let t = validate_scalar_f64(tol, "tol")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let triplets = csc_to_triplets(nc, col_ptr.as_slice(), row_idx.as_slice(), val_slice)?;
    let sp = SparseCsc::from_triplets(nr, nc, &triplets).map_err(so_err)?;
    let sol = sp.solve_spd_cg(b_slice, t, mi).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
}

#[savvy]
fn rs_linalg_sparse_csc_solve_spd_cholesky(
    nrows: i32,
    ncols: i32,
    col_ptr: IntegerSexp,
    row_idx: IntegerSexp,
    values: RealSexp,
    b: RealSexp,
) -> savvy::Result<Sexp> {
    let nr = validate_positive_usize(nrows, "nrows")?;
    let nc = validate_positive_usize(ncols, "ncols")?;
    let val_slice = validate_finite_real_slice("values", values.as_slice())?;
    let b_slice = validate_finite_real_slice("b", b.as_slice())?;
    let triplets = csc_to_triplets(nc, col_ptr.as_slice(), row_idx.as_slice(), val_slice)?;
    let sp = SparseCsc::from_triplets(nr, nc, &triplets).map_err(so_err)?;
    let sol = sp.solve_spd_cholesky(b_slice).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&sol)?.into())
}

#[savvy]
fn rs_linalg_sparse_spd_trace_ainv_b(
    n: i32,
    a_col_ptr: IntegerSexp,
    a_row_idx: IntegerSexp,
    a_values: RealSexp,
    b_col_ptr: IntegerSexp,
    b_row_idx: IntegerSexp,
    b_values: RealSexp,
) -> savvy::Result<Sexp> {
    let dim = validate_positive_usize(n, "n")?;
    let a_vals = validate_finite_real_slice("a_values", a_values.as_slice())?;
    let b_vals = validate_finite_real_slice("b_values", b_values.as_slice())?;
    let a_triplets = csc_to_triplets(dim, a_col_ptr.as_slice(), a_row_idx.as_slice(), a_vals)?;
    let b_triplets = csc_to_triplets(dim, b_col_ptr.as_slice(), b_row_idx.as_slice(), b_vals)?;
    let a = SparseCsc::from_triplets(dim, dim, &a_triplets).map_err(so_err)?;
    let b = SparseCsc::from_triplets(dim, dim, &b_triplets).map_err(so_err)?;
    let chol = SparseCholesky::factor(&a).map_err(so_err)?;
    let ws_bytes = chol.selinv_workspace_bytes().map_err(so_err)?;
    let mut ws = Workspace::with_capacity_bytes(ws_bytes)
        .map_err(so_linalg::map_error)
        .map_err(so_err)?;
    let tr = sparse_spd_trace_ainv_b_with_workspace(&chol, &b, &mut ws).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(tr)?.into())
}

fn parse_hdfe_slope_spec(item: &ListSexp, idx: usize) -> savvy::Result<HdfeSlopeSpec> {
    let label = format!("slopes[[{}]]", idx + 1);
    let mut dim_opt: Option<usize> = None;
    let mut include_intercept = true;
    let mut slope_vecs: Option<Vec<Vec<f64>>> = None;

    for (k, v) in item.iter() {
        match k {
            "dim" => {
                let d1 = match v.into_typed() {
                    TypedSexp::Integer(iv) if iv.len() == 1 => {
                        validate_positive_usize(iv.as_slice()[0], &format!("{label}$dim"))?
                    }
                    TypedSexp::Real(rv) if rv.len() == 1 => {
                        let f = validate_scalar_f64(rv.as_slice()[0], &format!("{label}$dim"))?;
                        if f < 1.0 || f.fract() != 0.0 || f > (i32::MAX as f64) {
                            return Err(savvy::Error::new(format!(
                                "`{label}$dim` must be a positive 1-based integer"
                            )));
                        }
                        f as usize
                    }
                    _ => {
                        return Err(savvy::Error::new(format!(
                            "`{label}$dim` must be a positive 1-based integer"
                        )));
                    }
                };
                dim_opt = Some(d1 - 1);
            }
            "include_intercept" => {
                include_intercept = match v.into_typed() {
                    TypedSexp::Logical(lv) if lv.len() == 1 => {
                        let raw = lv.as_slice_raw()[0];
                        if is_r_na_logical(raw) {
                            return Err(savvy::Error::new(format!(
                                "`{label}$include_intercept` must not be NA"
                            )));
                        }
                        raw != 0
                    }
                    _ => {
                        return Err(savvy::Error::new(format!(
                            "`{label}$include_intercept` must be a scalar logical"
                        )));
                    }
                };
            }
            "slopes" => {
                let vecs = match v.into_typed() {
                    TypedSexp::Real(rv) => {
                        if rv.get_dim().is_some() {
                            let m = real_matrix_as_mat_ref(&rv, &format!("{label}$slopes"))?;
                            if m.ncols() == 0 {
                                return Err(savvy::Error::new(format!(
                                    "`{label}$slopes` must contain at least one numeric slope column"
                                )));
                            }
                            (0..m.ncols())
                                .map(|j| (0..m.nrows()).map(|i| m[(i, j)]).collect())
                                .collect()
                        } else {
                            let s = validate_finite_real_slice(
                                &format!("{label}$slopes"),
                                rv.as_slice(),
                            )?;
                            vec![s.to_vec()]
                        }
                    }
                    TypedSexp::List(ls) => {
                        if ls.is_empty() {
                            return Err(savvy::Error::new(format!(
                                "`{label}$slopes` must contain at least one numeric slope vector"
                            )));
                        }
                        let mut out = Vec::with_capacity(ls.len());
                        for (j, (_, sv)) in ls.iter().enumerate() {
                            let s_real = RealSexp::try_from(sv).map_err(|_| {
                                savvy::Error::new(format!(
                                    "`{label}$slopes[[{}]]` must be a numeric vector",
                                    j + 1
                                ))
                            })?;
                            let sl = validate_finite_real_slice(
                                &format!("{label}$slopes[[{}]]", j + 1),
                                s_real.as_slice(),
                            )?;
                            out.push(sl.to_vec());
                        }
                        out
                    }
                    _ => {
                        return Err(savvy::Error::new(format!(
                            "`{label}$slopes` must be a numeric vector, matrix, or list of numeric vectors"
                        )));
                    }
                };
                slope_vecs = Some(vecs);
            }
            _ => {}
        }
    }

    let dim = dim_opt.ok_or_else(|| {
        savvy::Error::new(format!("`{label}` is missing required 1-based field `dim`"))
    })?;
    let vecs = slope_vecs.ok_or_else(|| {
        savvy::Error::new(format!("`{label}` is missing required field `slopes`"))
    })?;
    let refs: Vec<&[f64]> = vecs.iter().map(Vec::as_slice).collect();
    HdfeSlopeSpec::new(dim, include_intercept, &refs).map_err(so_err)
}

#[savvy]
fn rs_linalg_hdfe_demean(
    cols: RealSexp,
    fe_groups: ListSexp,
    drop_singletons: bool,
    tol: f64,
    max_iter: i32,
    weights: Option<RealSexp>,
    slopes: Option<ListSexp>,
) -> savvy::Result<Sexp> {
    let m = real_matrix_as_mat_ref(&cols, "cols")?;
    let col_vecs: Vec<Vec<f64>> = (0..m.ncols())
        .map(|j| (0..m.nrows()).map(|i| m[(i, j)]).collect())
        .collect();
    if fe_groups.is_empty() {
        return Err(savvy::Error::new(
            "hdfe_demean requires at least one fixed-effect grouping vector",
        ));
    }
    let mut fe_vecs: Vec<Vec<usize>> = Vec::with_capacity(fe_groups.len());
    for (idx, (_, g_sexp)) in fe_groups.iter().enumerate() {
        let gname = format!("fe_groups[[{}]]", idx + 1);
        fe_vecs.push(extract_group_ids(g_sexp, &gname)?);
    }
    let w_opt = opt_real_vec(weights, "weights")?;
    let t = validate_scalar_f64(tol, "tol")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;

    let fe_refs: Vec<&[usize]> = fe_vecs.iter().map(Vec::as_slice).collect();
    let mut spec = HdfeSpec::new(&fe_refs)
        .map_err(so_err)?
        .with_tol(t)
        .map_err(so_err)?
        .with_max_iter(mi)
        .map_err(so_err)?
        .with_drop_singletons(drop_singletons);
    if let Some(ref w) = w_opt {
        spec = spec.with_weights(w).map_err(so_err)?;
    }
    if let Some(slope_list) = slopes {
        for (idx, (_, entry)) in slope_list.iter().enumerate() {
            let entry_list = ListSexp::try_from(entry).map_err(|_| {
                savvy::Error::new(format!(
                    "`slopes[[{}]]` must be a list with `dim`, `slopes`, and optional `include_intercept`",
                    idx + 1
                ))
            })?;
            let slope_spec = parse_hdfe_slope_spec(&entry_list, idx)?;
            spec = spec.with_slope(slope_spec).map_err(so_err)?;
        }
    }
    let col_refs: Vec<&[f64]> = col_vecs.iter().map(Vec::as_slice).collect();
    let res = spec.demean_columns(&col_refs).map_err(so_err)?;

    let n_active = res.info.n_active;
    let ncols = res.demeaned.len();
    let demeaned_mat = Mat::from_fn(n_active, ncols, |i, j| res.demeaned[j][i]);
    let group_counts_i32: Vec<i32> = res
        .info
        .group_counts
        .iter()
        .map(|&c| usize_to_i32(c))
        .collect();
    let iters_i32: Vec<i32> = res.iterations.iter().map(|&it| usize_to_i32(it)).collect();

    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "demeaned",
        mat_to_r_matrix(demeaned_mat.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "active_mask",
        OwnedLogicalSexp::try_from_slice(&res.info.active_mask)?,
    )?;
    out.set_name_and_value(
        2,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.info.n_obs))?,
    )?;
    out.set_name_and_value(
        3,
        "n_active",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.info.n_active))?,
    )?;
    out.set_name_and_value(
        4,
        "n_singletons_dropped",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.info.n_singletons_dropped))?,
    )?;
    out.set_name_and_value(
        5,
        "absorbed_dof",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.info.absorbed_dof))?,
    )?;
    out.set_name_and_value(
        6,
        "connected_components",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.info.connected_components))?,
    )?;
    out.set_name_and_value(
        7,
        "redundant_fe",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.info.redundant_fe))?,
    )?;
    out.set_name_and_value(
        8,
        "group_counts",
        OwnedIntegerSexp::try_from_slice(&group_counts_i32)?,
    )?;
    out.set_name_and_value(
        9,
        "iterations",
        OwnedIntegerSexp::try_from_slice(&iters_i32)?,
    )?;
    out.set_name_and_value(
        10,
        "max_residual",
        OwnedRealSexp::try_from_scalar(res.max_residual)?,
    )?;
    Ok(out.into())
}
