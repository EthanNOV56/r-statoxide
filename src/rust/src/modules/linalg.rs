//! Zero-copy column-major linear algebra primitives (`so-linalg`) exposed via `savvy`.

use savvy::{savvy, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, RealSexp, Sexp};
use so_linalg::{col_ref_from_slice, col_to_vec, CholeskySolver, ColPivQrSolver, SvdSolver};

use crate::convert::{mat_to_r_matrix, so_err};
use crate::na_bridge::{real_matrix_as_mat_ref, validate_finite_real_slice};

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
