//! Native R extension staticlib (`statoxide_r`) for StatOxide via `savvy`.
//!
//! Contains zero statistical algorithms: only strict R missing-sentinel validation
//! (`na_bridge`), zero-copy column-major matrix and tabular views, `ExternalPtr` model
//! handles, and thin adapters delegating directly to StatOxide's pure-Rust crates.

mod convert;
mod modules;
mod na_bridge;

use savvy::{
    savvy, IntegerSexp, ListSexp, LogicalSexp, OwnedIntegerSexp, OwnedListSexp, OwnedLogicalSexp,
    OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp,
};

use crate::na_bridge::{
    extract_r_table, parse_missing_policy, process_integer_slice, process_logical_slice,
    process_real_slice,
};

#[savvy]
fn rs_so_version() -> savvy::Result<Sexp> {
    Ok(OwnedStringSexp::try_from_scalar(so_core::VERSION)?.into())
}

#[savvy]
fn rs_so_info() -> savvy::Result<Sexp> {
    let build_mode = if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    };
    let crates = [
        "so-core",
        "so-special",
        "so-dist",
        "so-linalg",
        "so-autodiff",
        "so-optim",
        "so-formula",
        "so-infer",
        "so-stats",
        "so-reg",
        "so-panel",
        "so-tsa",
        "so-learners",
        "so-causal",
        "so-survival",
        "so-multivar",
        "so-bayes",
        "so-survey",
        "so-spatial",
    ];
    let info_json = serde_json::json!({
        "version": so_core::VERSION,
        "wave": "Waves 1-5",
        "build_mode": build_mode,
        "binding": "savvy",
        "crates": crates,
    })
    .to_string();

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "version",
        OwnedStringSexp::try_from_scalar(so_core::VERSION)?,
    )?;
    out.set_name_and_value(1, "wave", OwnedStringSexp::try_from_scalar("Waves 1-5")?)?;
    out.set_name_and_value(
        2,
        "build_mode",
        OwnedStringSexp::try_from_scalar(build_mode)?,
    )?;
    out.set_name_and_value(3, "binding", OwnedStringSexp::try_from_scalar("savvy")?)?;
    out.set_name_and_value(4, "crates", OwnedStringSexp::try_from_slice(crates)?)?;
    out.set_name_and_value(5, "json", OwnedStringSexp::try_from_scalar(&info_json)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_so_ingest_table_summary(data: ListSexp, missing: &str) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    let table = extract_r_table(&data, policy)?;
    let view = table.as_view()?;

    let col_names: Vec<&str> = table.stats.iter().map(|s| s.name.as_str()).collect();
    let mut dtypes =
        OwnedStringSexp::try_from_slice(table.stats.iter().map(|s| s.dtype).collect::<Vec<_>>())?;
    dtypes.set_names(&col_names)?;

    let mut na_counts = OwnedIntegerSexp::try_from_slice(
        table
            .stats
            .iter()
            .map(|s| i32::try_from(s.na_count).unwrap_or(i32::MAX))
            .collect::<Vec<_>>(),
    )?;
    na_counts.set_names(&col_names)?;

    let mut nan_counts = OwnedIntegerSexp::try_from_slice(
        table
            .stats
            .iter()
            .map(|s| i32::try_from(s.nan_count).unwrap_or(i32::MAX))
            .collect::<Vec<_>>(),
    )?;
    nan_counts.set_names(&col_names)?;

    let cat_entries: Vec<(&str, &[String])> = table
        .stats
        .iter()
        .filter_map(|s| s.categories.as_deref().map(|lv| (s.name.as_str(), lv)))
        .collect();
    let mut categories = OwnedListSexp::new(cat_entries.len(), true)?;
    for (idx, (cname, levels)) in cat_entries.iter().enumerate() {
        categories.set_name_and_value(idx, cname, OwnedStringSexp::try_from_slice(levels)?)?;
    }

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "nrows",
        OwnedIntegerSexp::try_from_scalar(i32::try_from(view.nrows()).unwrap_or(i32::MAX))?,
    )?;
    out.set_name_and_value(
        1,
        "ncols",
        OwnedIntegerSexp::try_from_scalar(i32::try_from(view.ncols()).unwrap_or(i32::MAX))?,
    )?;
    out.set_name_and_value(2, "columns", OwnedStringSexp::try_from_slice(&col_names)?)?;
    out.set_name_and_value(3, "dtypes", dtypes)?;
    out.set_name_and_value(4, "na_counts", na_counts)?;
    out.set_name_and_value(5, "nan_counts", nan_counts)?;
    out.set_name_and_value(6, "categories", categories)?;
    Ok(out.into())
}

#[savvy]
fn rs_na_validate_real(x: RealSexp, missing: &str) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    let vals = process_real_slice("x", x.as_slice(), policy)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_na_validate_integer(x: IntegerSexp, missing: &str) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    let vals = process_integer_slice("x", x.as_slice(), policy)?;
    let out: Vec<f64> = vals.into_iter().map(|v| v as f64).collect();
    Ok(OwnedRealSexp::try_from_slice(&out)?.into())
}

#[savvy]
fn rs_na_validate_logical(x: LogicalSexp, missing: &str) -> savvy::Result<Sexp> {
    let policy = parse_missing_policy(missing)?;
    let vals = process_logical_slice("x", x.as_slice_raw(), policy)?;
    Ok(OwnedLogicalSexp::try_from_slice(&vals)?.into())
}
