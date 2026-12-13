//! Formula compiler bindings (`so-formula`) exposed via `savvy`.

use savvy::{
    savvy, ListSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp,
    Sexp,
};
use so_formula::Formula;
use so_linalg::col_to_vec;

use crate::convert::{mat_to_r_matrix, so_err};
use crate::na_bridge::{extract_r_table, parse_missing_policy};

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
