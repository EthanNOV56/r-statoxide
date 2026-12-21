//! Formula compiler, basis constructors, and categorical contrasts (`so-formula`) exposed via `savvy`.

use savvy::{
    savvy, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp,
    RealSexp, Sexp, StringSexp,
};
use so_formula::{
    contrast_column_names, contrast_matrix, BSplineBasis, ContrastKind, Formula,
    NaturalSplineBasis, PolyState,
};
use so_linalg::col_to_vec;

use crate::convert::{mat_to_r_matrix, opt_string_vec, scalar_bool, so_err, usize_to_i32};
use crate::na_bridge::{
    extract_r_table, parse_missing_policy, validate_finite_real_slice, validate_nonneg_usize,
    validate_positive_usize,
};

fn parse_contrast_kind(kind: &str, reference: usize) -> savvy::Result<ContrastKind> {
    match kind.to_ascii_lowercase().as_str() {
        "treatment" | "dummy" => Ok(ContrastKind::Treatment { reference }),
        "sum" | "deviation" => Ok(ContrastKind::Sum),
        "helmert" => Ok(ContrastKind::Helmert),
        "poly" | "polynomial" => Ok(ContrastKind::Poly),
        other => Err(savvy::Error::new(format!(
            "invalid contrast kind `{other}` (expected 'treatment', 'sum', 'helmert', or 'poly')"
        ))),
    }
}

#[savvy]
fn rs_formula_materialize(formula: &str, data: ListSexp, missing: &str) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    let table = extract_r_table(&data, policy)?;
    let view = table.as_view()?;
    let parsed = Formula::parse(formula).map_err(so_err)?;
    let dm = parsed.materialize(&view, policy).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "x",
        mat_to_r_matrix(dm.x.as_ref(), None, Some(&dm.col_names))?,
    )?;
    match dm.y {
        Some(y_col) => {
            let y_vec = col_to_vec(y_col.as_ref());
            out.set_name_and_value(1, "y", OwnedRealSexp::try_from_slice(&y_vec)?)?;
        }
        None => {
            out.set_name_and_value(1, "y", NullSexp)?;
        }
    }
    out.set_name_and_value(
        2,
        "col_names",
        OwnedStringSexp::try_from_slice(&dm.col_names)?,
    )?;
    // 1-based kept row indices for R users.
    let kept_1based: Vec<i32> = dm
        .kept_rows
        .iter()
        .map(|&idx| i32::try_from(idx + 1).unwrap_or(i32::MAX))
        .collect();
    out.set_name_and_value(
        3,
        "kept_rows",
        OwnedIntegerSexp::try_from_slice(&kept_1based)?,
    )?;
    Ok(out.into())
}

#[savvy]
struct BSplineBasisHandle {
    inner: BSplineBasis,
}

#[savvy]
impl BSplineBasisHandle {
    fn fit(x: RealSexp, df: i32, degree: i32, include_intercept: bool) -> savvy::Result<Self> {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let df_u = validate_positive_usize(df, "df")?;
        let deg_u = validate_nonneg_usize(degree, "degree")?;
        let inner = BSplineBasis::fit(xs, df_u, deg_u, include_intercept).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn eval(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("x_new", x_new.as_slice())?;
        let mat = self.inner.eval(xs).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let [lo, hi] = self.inner.boundary_knots();
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.df()))?,
        )?;
        out.set_name_and_value(
            1,
            "degree",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.degree()))?,
        )?;
        out.set_name_and_value(
            2,
            "include_intercept",
            scalar_bool(self.inner.include_intercept())?,
        )?;
        out.set_name_and_value(
            3,
            "boundary_knots",
            OwnedRealSexp::try_from_slice([lo, hi])?,
        )?;
        out.set_name_and_value(
            4,
            "interior_knots",
            OwnedRealSexp::try_from_slice(self.inner.interior_knots())?,
        )?;
        out.set_name_and_value(
            5,
            "knots",
            OwnedRealSexp::try_from_slice(self.inner.knots())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct NaturalSplineBasisHandle {
    inner: NaturalSplineBasis,
}

#[savvy]
impl NaturalSplineBasisHandle {
    fn fit(x: RealSexp, df: i32, include_intercept: bool) -> savvy::Result<Self> {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let df_u = validate_positive_usize(df, "df")?;
        let inner = NaturalSplineBasis::fit(xs, df_u, include_intercept).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn eval(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("x_new", x_new.as_slice())?;
        let mat = self.inner.eval(xs).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn eval_second_deriv(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("x_new", x_new.as_slice())?;
        let mat = self.inner.eval_second_deriv(xs).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let [lo, hi] = self.inner.boundary_knots();
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.df()))?,
        )?;
        out.set_name_and_value(
            1,
            "include_intercept",
            scalar_bool(self.inner.include_intercept())?,
        )?;
        out.set_name_and_value(
            2,
            "boundary_knots",
            OwnedRealSexp::try_from_slice([lo, hi])?,
        )?;
        out.set_name_and_value(
            3,
            "interior_knots",
            OwnedRealSexp::try_from_slice(self.inner.interior_knots())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
struct PolyStateHandle {
    inner: PolyState,
}

#[savvy]
impl PolyStateHandle {
    fn fit(x: RealSexp, degree: i32, raw: bool) -> savvy::Result<Self> {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let deg_u = validate_positive_usize(degree, "degree")?;
        let inner = PolyState::fit(xs, deg_u, raw).map_err(so_err)?;
        Ok(Self { inner })
    }

    fn eval(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("x_new", x_new.as_slice())?;
        let mat = self.inner.eval(xs).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(
            0,
            "degree",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.degree))?,
        )?;
        out.set_name_and_value(1, "raw", scalar_bool(self.inner.raw)?)?;
        out.set_name_and_value(2, "mean", OwnedRealSexp::try_from_scalar(self.inner.mean)?)?;
        out.set_name_and_value(
            3,
            "alpha",
            OwnedRealSexp::try_from_slice(&self.inner.alpha)?,
        )?;
        out.set_name_and_value(
            4,
            "norm2",
            OwnedRealSexp::try_from_slice(&self.inner.norm2)?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_formula_bspline_basis(
    x: RealSexp,
    df: i32,
    degree: i32,
    include_intercept: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let df_u = validate_positive_usize(df, "df")?;
    let deg_u = validate_nonneg_usize(degree, "degree")?;
    let basis = BSplineBasis::fit(xs, df_u, deg_u, include_intercept).map_err(so_err)?;
    let mat = basis.eval(xs).map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_formula_natural_spline_basis(
    x: RealSexp,
    df: i32,
    include_intercept: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let df_u = validate_positive_usize(df, "df")?;
    let basis = NaturalSplineBasis::fit(xs, df_u, include_intercept).map_err(so_err)?;
    let mat = basis.eval(xs).map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_formula_poly_basis(x: RealSexp, degree: i32, raw: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let deg_u = validate_positive_usize(degree, "degree")?;
    let state = PolyState::fit(xs, deg_u, raw).map_err(so_err)?;
    let mat = state.eval(xs).map_err(so_err)?;
    mat_to_r_matrix(mat.as_ref(), None, None)
}

#[savvy]
fn rs_formula_contrast_matrix(
    kind: &str,
    n_levels: i32,
    ref_level: i32,
    full_rank: bool,
    levels: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let k = validate_positive_usize(n_levels, "n_levels")?;
    let ref_1based = validate_positive_usize(ref_level, "ref_level")?;
    let ck = parse_contrast_kind(kind, ref_1based - 1)?;
    let mat = contrast_matrix(ck, k, full_rank).map_err(so_err)?;
    let lvl_vec = match opt_string_vec(levels) {
        Some(v) => {
            if v.len() != k {
                return Err(savvy::Error::new(format!(
                    "`levels` must have length {k}, got {}",
                    v.len()
                )));
            }
            v
        }
        None => (1..=k).map(|i| i.to_string()).collect(),
    };
    let col_names = contrast_column_names("C", &lvl_vec, ck, full_rank).map_err(so_err)?;

    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(
        0,
        "matrix",
        mat_to_r_matrix(mat.as_ref(), Some(&lvl_vec), Some(&col_names))?,
    )?;
    out.set_name_and_value(1, "names", OwnedStringSexp::try_from_slice(&col_names)?)?;
    Ok(out.into())
}
