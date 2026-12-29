//! Explicit R missing-sentinel validation and zero-copy R <-> StatOxide bridges.
//!
//! Non-negotiable safety invariant:
//! - Raw `i32` values from `INTSXP` or `LGLSXP` are NEVER cast to `i64`, `f64`, or `bool`
//!   before explicitly testing `v == i32::MIN` (`NA_integer_` / `NA_logical_`).
//! - `±Inf` is rejected under all `MissingPolicy` modes as non-finite numeric (not missing).
//! - Clean R `numeric` (`REALSXP`) columns and column-major R `matrix` objects are borrowed
//!   zero-copy into `so_core::ColumnView::F64` / `so_linalg::MatRef<'_, f64>`.

#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};

use savvy::{IntegerSexp, ListSexp, NotAvailableValue, RealSexp, Sexp, StringSexp, TypedSexp};
use so_core::{ColumnView, MissingPolicy, OwnedColumn, Table, TableView};
use so_linalg::{mat_ref_col_major, Mat, MatRef};

use crate::convert::so_err;

/// R's IEEE-754 quiet-NaN payload for `NA_real_` (low 32 bits == 1954 = 0x07a2).
const R_NA_REAL_LOW_WORD: u32 = 1954;

/// Classification of an IEEE-754 `f64` value arriving from R.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RealSentinel {
    Finite,
    NaReal,
    Nan,
    Infinite,
}

/// Pure-Rust test for R's `NA_real_` IEEE-754 payload (`1954`).
#[inline]
pub(crate) fn is_r_na_real(v: f64) -> bool {
    v.is_nan() && (v.to_bits() as u32) == R_NA_REAL_LOW_WORD
}

/// Classify a double value into finite, `NA_real_`, `NaN`, or `±Inf`.
#[inline]
pub(crate) fn classify_real(v: f64) -> RealSentinel {
    if v.is_finite() {
        RealSentinel::Finite
    } else if v.is_infinite() {
        RealSentinel::Infinite
    } else if is_r_na_real(v) {
        RealSentinel::NaReal
    } else {
        RealSentinel::Nan
    }
}

/// Pure-Rust test for R's `NA_integer_` (`i32::MIN`).
#[inline]
pub(crate) fn is_r_na_int(v: i32) -> bool {
    v == i32::MIN
}

/// Pure-Rust test for R's `NA_logical_` (`i32::MIN`).
#[inline]
pub(crate) fn is_r_na_logical(v: i32) -> bool {
    v == i32::MIN
}

/// Parse a string missing-value policy (`"raise"`, `"omit"`, `"propagate"`).
pub(crate) fn parse_missing_policy(policy: &str) -> savvy::Result<MissingPolicy> {
    match policy.to_ascii_lowercase().as_str() {
        "raise" | "fail" | "error" => Ok(MissingPolicy::Raise),
        "omit" | "drop" | "na.omit" => Ok(MissingPolicy::Omit),
        "propagate" | "pass" | "na.pass" => Ok(MissingPolicy::Propagate),
        other => Err(savvy::Error::new(format!(
            "invalid missing policy `{other}` (expected 'omit', 'raise', or 'propagate')"
        ))),
    }
}

/// Validate a slice of `f64` values from R under `MissingPolicy::Raise` (zero-copy).
///
/// Rejects `NA_real_`, `NaN`, and `±Inf` with precise sentinel diagnostics.
pub(crate) fn validate_finite_real_slice<'a>(
    name: &str,
    data: &'a [f64],
) -> savvy::Result<&'a [f64]> {
    for (idx, &v) in data.iter().enumerate() {
        match classify_real(v) {
            RealSentinel::Finite => {}
            RealSentinel::NaReal => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `{name}` at 1-based index {}: found NA_real_",
                    idx + 1
                )));
            }
            RealSentinel::Nan => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `{name}` at 1-based index {}: found NaN",
                    idx + 1
                )));
            }
            RealSentinel::Infinite => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `{name}` at 1-based index {}: found Inf/-Inf",
                    idx + 1
                )));
            }
        }
    }
    Ok(data)
}

/// Validate and transform a real slice according to `MissingPolicy`.
///
/// - `±Inf` is ALWAYS rejected (not a missing value).
/// - `Raise` rejects `NA_real_` and `NaN`.
/// - `Omit` filters out `NA_real_` and `NaN`.
/// - `Propagate` normalizes `NA_real_` and `NaN` to canonical `f64::NAN`.
pub(crate) fn process_real_slice(
    name: &str,
    data: &[f64],
    policy: MissingPolicy,
) -> savvy::Result<Vec<f64>> {
    let mut out = Vec::with_capacity(data.len());
    for (idx, &v) in data.iter().enumerate() {
        match classify_real(v) {
            RealSentinel::Finite => out.push(v),
            RealSentinel::Infinite => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `{name}` at 1-based index {}: found Inf/-Inf",
                    idx + 1
                )));
            }
            RealSentinel::NaReal => match policy {
                MissingPolicy::Raise => {
                    return Err(savvy::Error::new(format!(
                        "non-finite input in `{name}` at 1-based index {}: found NA_real_",
                        idx + 1
                    )));
                }
                MissingPolicy::Omit => {}
                MissingPolicy::Propagate => out.push(f64::NAN),
            },
            RealSentinel::Nan => match policy {
                MissingPolicy::Raise => {
                    return Err(savvy::Error::new(format!(
                        "non-finite input in `{name}` at 1-based index {}: found NaN",
                        idx + 1
                    )));
                }
                MissingPolicy::Omit => {}
                MissingPolicy::Propagate => out.push(f64::NAN),
            },
        }
    }
    Ok(out)
}

/// Validate an integer slice (`&[i32]`) checking `NA_integer_` (`i32::MIN`) BEFORE widening to `i64`.
pub(crate) fn process_integer_slice(
    name: &str,
    data: &[i32],
    policy: MissingPolicy,
) -> savvy::Result<Vec<i64>> {
    let mut out = Vec::with_capacity(data.len());
    for (idx, &v) in data.iter().enumerate() {
        if is_r_na_int(v) {
            match policy {
                MissingPolicy::Raise => {
                    return Err(savvy::Error::new(format!(
                        "missing value in integer `{name}` at 1-based index {}: found NA_integer_",
                        idx + 1
                    )));
                }
                MissingPolicy::Omit => {}
                MissingPolicy::Propagate => {
                    return Err(savvy::Error::new(format!(
                        "cannot propagate NA_integer_ in integer-only `{name}` at 1-based index {} (use missing = 'omit' or convert to numeric)",
                        idx + 1
                    )));
                }
            }
        } else {
            out.push(i64::from(v));
        }
    }
    Ok(out)
}

/// Validate a raw logical slice (`&[i32]`) checking `NA_logical_` (`i32::MIN`) BEFORE converting to `bool`.
pub(crate) fn process_logical_slice(
    name: &str,
    raw: &[i32],
    policy: MissingPolicy,
) -> savvy::Result<Vec<bool>> {
    let mut out = Vec::with_capacity(raw.len());
    for (idx, &v) in raw.iter().enumerate() {
        if is_r_na_logical(v) {
            match policy {
                MissingPolicy::Raise => {
                    return Err(savvy::Error::new(format!(
                        "missing value in logical `{name}` at 1-based index {}: found NA_logical_",
                        idx + 1
                    )));
                }
                MissingPolicy::Omit => {}
                MissingPolicy::Propagate => {
                    return Err(savvy::Error::new(format!(
                        "cannot propagate NA_logical_ in boolean-only `{name}` at 1-based index {} (use missing = 'omit')",
                        idx + 1
                    )));
                }
            }
        } else {
            out.push(v != 0);
        }
    }
    Ok(out)
}

/// Validate a real slice according to `MissingPolicy` while preserving vector length for
/// downstream listwise alignment.
///
/// - `±Inf` is ALWAYS rejected (not a missing value).
/// - `Raise` rejects `NA_real_` and `NaN` with exact sentinel diagnostics.
/// - `Omit` and `Propagate` normalize `NA_real_` and `NaN` to canonical `f64::NAN` while
///   preserving original length so estimators can listwise-align rows or reject `Propagate`.
pub(crate) fn extract_real_slice_for_policy(
    name: &str,
    data: &[f64],
    policy: MissingPolicy,
) -> savvy::Result<Vec<f64>> {
    match policy {
        MissingPolicy::Raise => Ok(validate_finite_real_slice(name, data)?.to_vec()),
        MissingPolicy::Omit | MissingPolicy::Propagate => {
            let mut out = Vec::with_capacity(data.len());
            for (idx, &v) in data.iter().enumerate() {
                match classify_real(v) {
                    RealSentinel::Finite => out.push(v),
                    RealSentinel::NaReal | RealSentinel::Nan => out.push(f64::NAN),
                    RealSentinel::Infinite => {
                        return Err(savvy::Error::new(format!(
                            "non-finite input in `{name}` at 1-based index {}: found Inf/-Inf",
                            idx + 1
                        )));
                    }
                }
            }
            Ok(out)
        }
    }
}

/// Validate a `RealSexp` vector under `MissingPolicy` while preserving vector length.
pub(crate) fn extract_real_vec_for_policy(
    sexp: &RealSexp,
    name: &str,
    policy: MissingPolicy,
) -> savvy::Result<Vec<f64>> {
    extract_real_slice_for_policy(name, sexp.as_slice(), policy)
}

/// Zero-copy borrowed or NA-normalized owned numeric design matrix.
pub(crate) enum MatrixOrRef<'a> {
    Borrowed(MatRef<'a, f64>),
    Owned(Mat<f64>),
}

impl MatrixOrRef<'_> {
    /// Borrow as a column-major `MatRef<'_, f64>`.
    pub(crate) fn as_mat_ref(&self) -> MatRef<'_, f64> {
        match self {
            Self::Borrowed(r) => *r,
            Self::Owned(m) => m.as_ref(),
        }
    }
}

/// Borrow or NA-normalize an R 2D column-major numeric matrix under `MissingPolicy`.
///
/// - `±Inf` is ALWAYS rejected under all policies.
/// - `MissingPolicy::Raise` borrows zero-copy and rejects `NA_real_` / `NaN`.
/// - `MissingPolicy::Omit` / `Propagate` borrows zero-copy when no `NA_real_` payload is present,
///   or normalizes `NA_real_` to canonical `f64::NAN` in an owned `Mat<f64>`.
pub(crate) fn extract_matrix_for_policy<'a>(
    x: &'a RealSexp,
    name: &str,
    policy: MissingPolicy,
) -> savvy::Result<MatrixOrRef<'a>> {
    if policy == MissingPolicy::Raise {
        return Ok(MatrixOrRef::Borrowed(real_matrix_as_mat_ref(x, name)?));
    }
    let dim = x.get_dim().ok_or_else(|| {
        savvy::Error::new(format!(
            "`{name}` must be a 2D numeric matrix with a `dim` attribute"
        ))
    })?;
    if dim.len() != 2 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a 2D matrix, got {}-dimensional array",
            dim.len()
        )));
    }
    let nrow_i = dim[0];
    let ncol_i = dim[1];
    if nrow_i <= 0 || ncol_i <= 0 {
        return Err(savvy::Error::new(format!(
            "`{name}` must have positive dimensions, got ({nrow_i}, {ncol_i})"
        )));
    }
    let nrow = usize::try_from(nrow_i)
        .map_err(|_| savvy::Error::new(format!("`{name}` has invalid row count {nrow_i}")))?;
    let ncol = usize::try_from(ncol_i)
        .map_err(|_| savvy::Error::new(format!("`{name}` has invalid column count {ncol_i}")))?;

    let slice = x.as_slice();
    let mut has_na_real = false;
    for (idx, &v) in slice.iter().enumerate() {
        match classify_real(v) {
            RealSentinel::Finite | RealSentinel::Nan => {}
            RealSentinel::NaReal => has_na_real = true,
            RealSentinel::Infinite => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `{name}` at 1-based index {}: found Inf/-Inf",
                    idx + 1
                )));
            }
        }
    }
    if !has_na_real {
        Ok(MatrixOrRef::Borrowed(
            mat_ref_col_major(slice, nrow, ncol).map_err(so_err)?,
        ))
    } else {
        let mat = Mat::from_fn(nrow, ncol, |i, j| {
            let v = slice[j * nrow + i];
            if v.is_nan() {
                f64::NAN
            } else {
                v
            }
        });
        Ok(MatrixOrRef::Owned(mat))
    }
}

/// Borrow an R column-major numeric `matrix` zero-copy into a `so_linalg::MatRef<'_, f64>`
/// after validating 2D positive dimensions, without pre-scanning elements for finiteness.
///
/// Callers MUST ensure downstream estimation validates finiteness (e.g., `MissingPolicy::Raise`)
/// and invoke [`validate_finite_real_slice`] on error to preserve exact R sentinel diagnostics.
pub(crate) fn real_matrix_as_mat_ref_raw<'a>(
    x: &'a RealSexp,
    name: &str,
) -> savvy::Result<MatRef<'a, f64>> {
    let dim = x.get_dim().ok_or_else(|| {
        savvy::Error::new(format!(
            "`{name}` must be a 2D numeric matrix with a `dim` attribute"
        ))
    })?;
    if dim.len() != 2 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a 2D matrix, got {}-dimensional array",
            dim.len()
        )));
    }
    let nrow_i = dim[0];
    let ncol_i = dim[1];
    if nrow_i <= 0 || ncol_i <= 0 {
        return Err(savvy::Error::new(format!(
            "`{name}` must have positive dimensions, got ({nrow_i}, {ncol_i})"
        )));
    }
    let nrow = usize::try_from(nrow_i)
        .map_err(|_| savvy::Error::new(format!("`{name}` has invalid row count {nrow_i}")))?;
    let ncol = usize::try_from(ncol_i)
        .map_err(|_| savvy::Error::new(format!("`{name}` has invalid column count {ncol_i}")))?;

    mat_ref_col_major(x.as_slice(), nrow, ncol).map_err(so_err)
}

/// Borrow an R column-major numeric `matrix` zero-copy into a validated `so_linalg::MatRef<'_, f64>`.
pub(crate) fn real_matrix_as_mat_ref<'a>(
    x: &'a RealSexp,
    name: &str,
) -> savvy::Result<MatRef<'a, f64>> {
    let mat = real_matrix_as_mat_ref_raw(x, name)?;
    validate_finite_real_slice(name, x.as_slice())?;
    Ok(mat)
}

/// Extract optional column names from an R matrix's `dimnames` attribute (`dimnames[[2]]`).
pub(crate) fn extract_matrix_colnames(x: &RealSexp, ncol: usize) -> Option<Vec<String>> {
    let dn = x.get_attrib("dimnames").ok()??;
    let dn_list = ListSexp::try_from(dn).ok()?;
    let col_sexp = dn_list.get_by_index(1)?;
    if col_sexp.is_null() {
        return None;
    }
    let sexp = StringSexp::try_from(col_sexp).ok()?;
    if sexp.len() != ncol {
        return None;
    }
    let mut names = Vec::with_capacity(ncol);
    for (j, s) in sexp.iter().enumerate() {
        if s.is_na() || s.is_empty() {
            names.push(format!("x{}", j + 1));
        } else {
            names.push(s.to_owned());
        }
    }
    Some(names)
}

/// Diagnostic counts collected while inspecting an R tabular object (`data.frame` / named `list`).
#[derive(Debug, Clone)]
pub(crate) struct ColumnNaStats {
    pub(crate) name: String,
    pub(crate) dtype: &'static str,
    pub(crate) na_count: usize,
    pub(crate) nan_count: usize,
    pub(crate) categories: Option<Vec<String>>,
}

/// Backing storage enabling zero-copy borrowing of R `REALSXP` columns into `so_core::TableView`.
enum RColumnStore {
    BorrowedReal(RealSexp),
    Owned(OwnedColumn),
}

impl RColumnStore {
    fn as_view(&self) -> ColumnView<'_> {
        match self {
            Self::BorrowedReal(r) => ColumnView::F64(r.as_slice()),
            Self::Owned(col) => col.as_view(),
        }
    }
}

/// Zero-copy R tabular container holding borrowed R `RealSexp` columns alongside owned widened/factor buffers.
pub(crate) struct BorrowedRTable {
    columns: Vec<(String, RColumnStore)>,
    pub(crate) nrows: usize,
    pub(crate) stats: Vec<ColumnNaStats>,
}

impl BorrowedRTable {
    /// Construct a zero-copy [`TableView`] borrowing all columns of this container.
    pub(crate) fn as_view(&self) -> savvy::Result<TableView<'_>> {
        let mut view = TableView::new();
        for (name, col) in &self.columns {
            view.insert(name.as_str(), col.as_view()).map_err(so_err)?;
        }
        Ok(view)
    }

    /// Materialize an owned [`Table`] when owned storage is explicitly required.
    #[allow(
        dead_code,
        reason = "Helper retained for explicit owned Table extraction"
    )]
    pub(crate) fn to_owned_table(&self) -> savvy::Result<Table> {
        let mut table = Table::new();
        for (name, col) in &self.columns {
            let owned = match col {
                RColumnStore::BorrowedReal(r) => OwnedColumn::F64(r.as_slice().to_vec()),
                RColumnStore::Owned(c) => c.clone(),
            };
            table.insert(name.clone(), owned).map_err(so_err)?;
        }
        Ok(table)
    }
}

/// Convert a factor `IntegerSexp` (`levels` attribute) into `OwnedColumn::Categorical`.
fn convert_factor_column(
    name: &str,
    int_sexp: &IntegerSexp,
    levels_sexp: StringSexp,
    policy: MissingPolicy,
) -> savvy::Result<(OwnedColumn, ColumnNaStats)> {
    let mut levels = Vec::with_capacity(levels_sexp.len());
    for (idx, lv) in levels_sexp.iter().enumerate() {
        if lv.is_na() {
            return Err(savvy::Error::new(format!(
                "factor `{name}` contains NA level label at 1-based level index {}",
                idx + 1
            )));
        }
        levels.push(lv.to_owned());
    }
    let n_levels = levels.len();
    let raw = int_sexp.as_slice();
    let mut codes = Vec::with_capacity(raw.len());
    let mut na_count = 0usize;

    for (idx, &v) in raw.iter().enumerate() {
        if is_r_na_int(v) {
            na_count += 1;
            match policy {
                MissingPolicy::Raise => {
                    return Err(savvy::Error::new(format!(
                        "missing value in factor `{name}` at 1-based row {}: found NA",
                        idx + 1
                    )));
                }
                MissingPolicy::Omit | MissingPolicy::Propagate => {
                    codes.push(-1_i32);
                }
            }
        } else {
            let valid = v >= 1 && usize::try_from(v - 1).is_ok_and(|u| u < n_levels);
            if !valid {
                return Err(savvy::Error::new(format!(
                    "factor `{name}` has out-of-range code {v} at 1-based row {} for {n_levels} level(s)",
                    idx + 1
                )));
            }
            codes.push(v - 1);
        }
    }

    let stats = ColumnNaStats {
        name: name.to_owned(),
        dtype: "categorical",
        na_count,
        nan_count: 0,
        categories: Some(levels.clone()),
    };
    Ok((OwnedColumn::Categorical { codes, levels }, stats))
}

/// Convert an R character vector (`StringSexp`) into deterministic lexicographical `OwnedColumn::Categorical`.
fn convert_string_column(
    name: &str,
    str_sexp: &StringSexp,
    policy: MissingPolicy,
) -> savvy::Result<(OwnedColumn, ColumnNaStats)> {
    let mut unique: BTreeSet<&str> = BTreeSet::new();
    let mut na_count = 0usize;
    let raw_items: Vec<Option<&str>> = str_sexp
        .iter()
        .enumerate()
        .map(|(idx, s)| {
            if s.is_na() {
                na_count += 1;
                match policy {
                    MissingPolicy::Raise => Err(savvy::Error::new(format!(
                        "missing value in character column `{name}` at 1-based row {}: found NA_character_",
                        idx + 1
                    ))),
                    MissingPolicy::Omit | MissingPolicy::Propagate => Ok(None),
                }
            } else {
                unique.insert(s);
                Ok(Some(s))
            }
        })
        .collect::<savvy::Result<Vec<_>>>()?;

    let levels: Vec<String> = unique.iter().map(|&s| s.to_owned()).collect();
    let code_map: BTreeMap<&str, i32> = unique
        .into_iter()
        .enumerate()
        .map(|(idx, s)| (s, idx as i32))
        .collect();

    let codes: Vec<i32> = raw_items
        .into_iter()
        .map(|item| match item {
            Some(s) => code_map.get(s).copied().unwrap_or(-1),
            None => -1,
        })
        .collect();

    let stats = ColumnNaStats {
        name: name.to_owned(),
        dtype: "categorical",
        na_count,
        nan_count: 0,
        categories: Some(levels.clone()),
    };
    Ok((OwnedColumn::Categorical { codes, levels }, stats))
}

/// Extract a zero-copy [`BorrowedRTable`] from an R `data.frame`, `tibble`, `data.table`,
/// or named `list` with strict R missing-sentinel validation.
pub(crate) fn extract_r_table(
    df: &ListSexp,
    policy: MissingPolicy,
) -> savvy::Result<BorrowedRTable> {
    if df.is_empty() {
        return Err(savvy::Error::new(
            "data table must have at least one column",
        ));
    }

    let mut columns: Vec<(String, RColumnStore)> = Vec::with_capacity(df.len());
    let mut stats: Vec<ColumnNaStats> = Vec::with_capacity(df.len());
    let mut expected_rows: Option<usize> = None;
    let mut seen_names: BTreeSet<&str> = BTreeSet::new();

    for (col_idx, (raw_name, col_sexp)) in df.iter().enumerate() {
        if raw_name.is_empty() {
            return Err(savvy::Error::new(format!(
                "column {} in data table is unnamed",
                col_idx + 1
            )));
        }
        if !seen_names.insert(raw_name) {
            return Err(savvy::Error::new(format!(
                "duplicate column name `{raw_name}` in data table"
            )));
        }

        let (col_len, backing, col_stat) = match col_sexp.into_typed() {
            TypedSexp::Real(r) => {
                let s = r.as_slice();
                let len = s.len();
                let mut na_count = 0usize;
                let mut nan_count = 0usize;
                for (row_idx, &v) in s.iter().enumerate() {
                    match classify_real(v) {
                        RealSentinel::Finite => {}
                        RealSentinel::Infinite => {
                            return Err(savvy::Error::new(format!(
                                "non-finite input in column `{raw_name}` at 1-based row {}: found Inf/-Inf",
                                row_idx + 1
                            )));
                        }
                        RealSentinel::NaReal => {
                            na_count += 1;
                            if policy == MissingPolicy::Raise {
                                return Err(savvy::Error::new(format!(
                                    "non-finite input in column `{raw_name}` at 1-based row {}: found NA_real_",
                                    row_idx + 1
                                )));
                            }
                        }
                        RealSentinel::Nan => {
                            nan_count += 1;
                            if policy == MissingPolicy::Raise {
                                return Err(savvy::Error::new(format!(
                                    "non-finite input in column `{raw_name}` at 1-based row {}: found NaN",
                                    row_idx + 1
                                )));
                            }
                        }
                    }
                }
                let store = if na_count > 0 && policy == MissingPolicy::Propagate {
                    let values: Vec<f64> = s
                        .iter()
                        .map(|&v| if v.is_nan() { f64::NAN } else { v })
                        .collect();
                    RColumnStore::Owned(OwnedColumn::F64(values))
                } else {
                    // True zero-copy borrow of R's REALSXP memory.
                    RColumnStore::BorrowedReal(r)
                };
                let stat = ColumnNaStats {
                    name: raw_name.to_owned(),
                    dtype: "f64",
                    na_count,
                    nan_count,
                    categories: None,
                };
                (len, store, stat)
            }
            TypedSexp::Integer(int_sexp) => {
                // Distinguish R `factor` (`levels` attribute) from plain integer vector.
                let levels_opt = int_sexp
                    .get_attrib("levels")?
                    .and_then(|lv| StringSexp::try_from(lv).ok());
                if let Some(levels_sexp) = levels_opt {
                    let (col, stat) =
                        convert_factor_column(raw_name, &int_sexp, levels_sexp, policy)?;
                    let len = col.len();
                    (len, RColumnStore::Owned(col), stat)
                } else {
                    let raw = int_sexp.as_slice();
                    let mut na_count = 0usize;
                    for (row_idx, &v) in raw.iter().enumerate() {
                        if is_r_na_int(v) {
                            na_count += 1;
                            match policy {
                                MissingPolicy::Raise => {
                                    return Err(savvy::Error::new(format!(
                                        "missing value in integer column `{raw_name}` at 1-based row {}: found NA_integer_",
                                        row_idx + 1
                                    )));
                                }
                                MissingPolicy::Propagate => {
                                    return Err(savvy::Error::new(format!(
                                        "cannot propagate NA_integer_ in integer column `{raw_name}` at 1-based row {} (use missing = 'omit' or convert to numeric)",
                                        row_idx + 1
                                    )));
                                }
                                MissingPolicy::Omit => {}
                            }
                        }
                    }
                    let col = if na_count == 0 {
                        OwnedColumn::I64(raw.iter().map(|&v| i64::from(v)).collect())
                    } else {
                        // Under MissingPolicy::Omit, encode checked i32 values as lossless f64
                        // with canonical NaN for NA_integer_ so so-formula omits only rows
                        // where this column is actually referenced (zero i32::MIN corruption!).
                        OwnedColumn::F64(
                            raw.iter()
                                .map(|&v| {
                                    if is_r_na_int(v) {
                                        f64::NAN
                                    } else {
                                        f64::from(v)
                                    }
                                })
                                .collect(),
                        )
                    };
                    let stat = ColumnNaStats {
                        name: raw_name.to_owned(),
                        dtype: if na_count == 0 { "i64" } else { "f64" },
                        na_count,
                        nan_count: 0,
                        categories: None,
                    };
                    (raw.len(), RColumnStore::Owned(col), stat)
                }
            }
            TypedSexp::Logical(lgl_sexp) => {
                let raw = lgl_sexp.as_slice_raw();
                let mut na_count = 0usize;
                for (row_idx, &v) in raw.iter().enumerate() {
                    if is_r_na_logical(v) {
                        na_count += 1;
                        match policy {
                            MissingPolicy::Raise => {
                                return Err(savvy::Error::new(format!(
                                    "missing value in logical column `{raw_name}` at 1-based row {}: found NA_logical_",
                                    row_idx + 1
                                )));
                            }
                            MissingPolicy::Propagate => {
                                return Err(savvy::Error::new(format!(
                                    "cannot propagate NA_logical_ in logical column `{raw_name}` at 1-based row {} (use missing = 'omit')",
                                    row_idx + 1
                                )));
                            }
                            MissingPolicy::Omit => {}
                        }
                    }
                }
                let col = if na_count == 0 {
                    OwnedColumn::Bool(raw.iter().map(|&v| v != 0).collect())
                } else {
                    OwnedColumn::F64(
                        raw.iter()
                            .map(|&v| {
                                if is_r_na_logical(v) {
                                    f64::NAN
                                } else if v != 0 {
                                    1.0
                                } else {
                                    0.0
                                }
                            })
                            .collect(),
                    )
                };
                let stat = ColumnNaStats {
                    name: raw_name.to_owned(),
                    dtype: if na_count == 0 { "bool" } else { "f64" },
                    na_count,
                    nan_count: 0,
                    categories: None,
                };
                (raw.len(), RColumnStore::Owned(col), stat)
            }
            TypedSexp::String(str_sexp) => {
                let (col, stat) = convert_string_column(raw_name, &str_sexp, policy)?;
                let len = col.len();
                (len, RColumnStore::Owned(col), stat)
            }
            other => {
                let ty_name = Sexp(other.into()).get_human_readable_type_name();
                return Err(savvy::Error::new(format!(
                    "unsupported column type `{ty_name}` in column `{raw_name}` (expected numeric, integer, logical, factor, or character)"
                )));
            }
        };

        if let Some(exp) = expected_rows {
            if col_len != exp {
                return Err(savvy::Error::new(format!(
                    "column `{raw_name}` has length {col_len}, expected {exp}"
                )));
            }
        } else {
            expected_rows = Some(col_len);
        }

        columns.push((raw_name.to_owned(), backing));
        stats.push(col_stat);
    }

    Ok(BorrowedRTable {
        columns,
        nrows: expected_rows.unwrap_or(0),
        stats,
    })
}

/// Extract deterministic 0-based group IDs (`Vec<usize>`) from an R vector (`integer`, `factor`,
/// `character`, or finite integer-valued `numeric`) for clustering or fixed-effect grouping.
pub(crate) fn extract_group_ids(sexp: Sexp, name: &str) -> savvy::Result<Vec<usize>> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_sexp) => {
            let raw = int_sexp.as_slice();
            let mut map: BTreeMap<i32, usize> = BTreeMap::new();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in grouping vector `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                let next_id = map.len();
                let id = *map.entry(v).or_insert(next_id);
                out.push(id);
            }
            Ok(out)
        }
        TypedSexp::String(str_sexp) => {
            let mut map: BTreeMap<&str, usize> = BTreeMap::new();
            let mut out = Vec::with_capacity(str_sexp.len());
            for (idx, s) in str_sexp.iter().enumerate() {
                if s.is_na() {
                    return Err(savvy::Error::new(format!(
                        "missing NA_character_ in grouping vector `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                let next_id = map.len();
                let id = *map.entry(s).or_insert(next_id);
                out.push(id);
            }
            Ok(out)
        }
        TypedSexp::Real(real_sexp) => {
            let slice = validate_finite_real_slice(name, real_sexp.as_slice())?;
            let mut map: BTreeMap<u64, usize> = BTreeMap::new();
            let mut out = Vec::with_capacity(slice.len());
            for &v in slice {
                let norm = if v == 0.0 { 0.0_f64 } else { v };
                let bits = norm.to_bits();
                let next_id = map.len();
                let id = *map.entry(bits).or_insert(next_id);
                out.push(id);
            }
            Ok(out)
        }
        TypedSexp::Logical(lgl_sexp) => {
            let raw = lgl_sexp.as_slice_raw();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_logical(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_logical_ in grouping vector `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(usize::from(v != 0));
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "unsupported grouping vector type `{ty_name}` for `{name}`"
            )))
        }
    }
}

/// Validate a scalar `f64` from R, rejecting `NA_real_`, `NaN`, and `±Inf`.
pub(crate) fn validate_scalar_f64(v: f64, name: &str) -> savvy::Result<f64> {
    match classify_real(v) {
        RealSentinel::Finite => Ok(v),
        RealSentinel::NaReal => Err(savvy::Error::new(format!(
            "`{name}` must be a finite numeric scalar (found NA_real_)"
        ))),
        RealSentinel::Nan => Err(savvy::Error::new(format!(
            "`{name}` must be a finite numeric scalar (found NaN)"
        ))),
        RealSentinel::Infinite => Err(savvy::Error::new(format!(
            "`{name}` must be a finite numeric scalar (found Inf/-Inf)"
        ))),
    }
}

/// Validate a positive integer scalar (`>= 1`) from R, rejecting `NA_integer_` first.
pub(crate) fn validate_positive_usize(v: i32, name: &str) -> savvy::Result<usize> {
    if is_r_na_int(v) {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a positive integer (found NA_integer_)"
        )));
    }
    if v <= 0 {
        return Err(savvy::Error::new(format!("`{name}` must be >= 1, got {v}")));
    }
    usize::try_from(v)
        .map_err(|_| savvy::Error::new(format!("`{name}` is out of valid range: {v}")))
}

/// Validate a non-negative integer scalar (`>= 0`) from R, rejecting `NA_integer_` first.
pub(crate) fn validate_nonneg_usize(v: i32, name: &str) -> savvy::Result<usize> {
    if is_r_na_int(v) {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a non-negative integer (found NA_integer_)"
        )));
    }
    if v < 0 {
        return Err(savvy::Error::new(format!("`{name}` must be >= 0, got {v}")));
    }
    usize::try_from(v)
        .map_err(|_| savvy::Error::new(format!("`{name}` is out of valid range: {v}")))
}

/// Validate a deterministic RNG seed scalar (`>= 0`) from R, rejecting `NA_integer_` first.
pub(crate) fn validate_seed(v: i32) -> savvy::Result<u64> {
    if is_r_na_int(v) {
        return Err(savvy::Error::new(
            "`seed` must be a non-negative integer (found NA_integer_)",
        ));
    }
    if v < 0 {
        return Err(savvy::Error::new(format!(
            "`seed` must be non-negative, got {v}"
        )));
    }
    u64::try_from(v).map_err(|_| savvy::Error::new(format!("invalid `seed`: {v}")))
}

/// Validate a binary event/treatment indicator vector (`logical`, `integer` 0/1, or `numeric` 0/1)
/// into `Vec<bool>`, checking all R `NA` sentinels before conversion.
pub(crate) fn validate_bool_event_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<bool>> {
    match sexp.into_typed() {
        TypedSexp::Logical(lgl) => {
            process_logical_slice(name, lgl.as_slice_raw(), MissingPolicy::Raise)
        }
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                match v {
                    0 => out.push(false),
                    1 => out.push(true),
                    other => {
                        return Err(savvy::Error::new(format!(
                            "`{name}` must contain binary 0/1 or logical values; found {other} at 1-based index {}",
                            idx + 1
                        )));
                    }
                }
            }
            Ok(out)
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice(name, real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v == 0.0 {
                    out.push(false);
                } else if v == 1.0 {
                    out.push(true);
                } else {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain binary 0/1 or logical values; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be logical, integer (0/1), or numeric (0/1), got `{ty_name}`"
            )))
        }
    }
}

/// Validate a binary indicator vector into `Vec<f64>` (`0.0` or `1.0`).
pub(crate) fn validate_binary_f64_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<f64>> {
    let flags = validate_bool_event_sexp(sexp, name)?;
    Ok(flags
        .into_iter()
        .map(|b| if b { 1.0 } else { 0.0 })
        .collect())
}

/// Validate a non-negative integer vector (`integer` or exact integer-valued `numeric`) into `Vec<usize>`.
pub(crate) fn validate_nonneg_usize_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<usize>> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                if v < 0 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must be non-negative; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(usize::try_from(v).unwrap_or(0));
            }
            Ok(out)
        }
        TypedSexp::Real(real_s) => {
            let slice = validate_finite_real_slice(name, real_s.as_slice())?;
            let mut out = Vec::with_capacity(slice.len());
            for (idx, &v) in slice.iter().enumerate() {
                if v < 0.0 || v.fract() != 0.0 || v > (i32::MAX as f64) {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must contain non-negative integer values; found {v} at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(v as usize);
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be an integer or integer-valued numeric vector, got `{ty_name}`"
            )))
        }
    }
}

/// Validate a Callaway–Sant'Anna `first_treat` vector where `0` or `NA` means never-treated (`None`),
/// and positive integers encode the first adoption period (`Some(g)`).
pub(crate) fn validate_opt_first_treat_sexp(
    sexp: Sexp,
    name: &str,
) -> savvy::Result<Vec<Option<usize>>> {
    match sexp.into_typed() {
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) || v == 0 {
                    out.push(None);
                } else if v < 0 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must be >= 0 (0 or NA for never-treated); found {v} at 1-based index {}",
                        idx + 1
                    )));
                } else {
                    out.push(Some(usize::try_from(v).unwrap_or(0)));
                }
            }
            Ok(out)
        }
        TypedSexp::Real(real_s) => {
            let mut out = Vec::with_capacity(real_s.len());
            for (idx, &v) in real_s.as_slice().iter().enumerate() {
                match classify_real(v) {
                    RealSentinel::Infinite => {
                        return Err(savvy::Error::new(format!(
                            "non-finite Inf/-Inf in `{name}` at 1-based index {}",
                            idx + 1
                        )));
                    }
                    RealSentinel::NaReal | RealSentinel::Nan => out.push(None),
                    RealSentinel::Finite => {
                        if v == 0.0 {
                            out.push(None);
                        } else if v < 0.0 || v.fract() != 0.0 || v > (i32::MAX as f64) {
                            return Err(savvy::Error::new(format!(
                                "`{name}` must be non-negative integers (0/NA for never-treated); found {v} at 1-based index {}",
                                idx + 1
                            )));
                        } else {
                            out.push(Some(v as usize));
                        }
                    }
                }
            }
            Ok(out)
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be an integer or numeric vector, got `{ty_name}`"
            )))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_r_na_real() -> f64 {
        f64::from_bits(0x7ff0_0000_0000_07a2)
    }

    #[test]
    fn classifies_r_real_sentinels_distinctly() {
        let na_real = make_r_na_real();
        assert!(is_r_na_real(na_real));
        assert_eq!(classify_real(na_real), RealSentinel::NaReal);
        assert!(!is_r_na_real(f64::NAN));
        assert_eq!(classify_real(f64::NAN), RealSentinel::Nan);
        assert_eq!(classify_real(f64::INFINITY), RealSentinel::Infinite);
        assert_eq!(classify_real(f64::NEG_INFINITY), RealSentinel::Infinite);
        assert_eq!(classify_real(42.5), RealSentinel::Finite);
    }

    #[test]
    fn real_policy_handles_na_nan_and_rejects_inf() {
        let na_real = make_r_na_real();
        let data = [1.0, na_real, 2.0, f64::NAN, 3.0];

        assert!(process_real_slice("x", &data, MissingPolicy::Raise).is_err());

        let omitted = process_real_slice("x", &data, MissingPolicy::Omit)
            .ok()
            .unwrap_or_default();
        assert_eq!(omitted, vec![1.0, 2.0, 3.0]);

        let prop = process_real_slice("x", &data, MissingPolicy::Propagate)
            .ok()
            .unwrap_or_default();
        assert_eq!(prop.len(), 5);
        assert!(prop[1].is_nan());
        assert!(prop[3].is_nan());

        // Inf/-Inf must fail under ALL policies.
        for policy in [
            MissingPolicy::Raise,
            MissingPolicy::Omit,
            MissingPolicy::Propagate,
        ] {
            assert!(process_real_slice("x", &[1.0, f64::INFINITY], policy).is_err());
            assert!(process_real_slice("x", &[f64::NEG_INFINITY, 1.0], policy).is_err());
        }
    }

    #[test]
    fn integer_and_logical_na_sentinels_never_corrupt() {
        assert!(is_r_na_int(i32::MIN));
        assert!(!is_r_na_int(0));
        assert!(!is_r_na_int(-1));

        let ints = [10, i32::MIN, -5, 42];
        assert!(process_integer_slice("k", &ints, MissingPolicy::Raise).is_err());
        assert!(process_integer_slice("k", &ints, MissingPolicy::Propagate).is_err());
        let ok_ints = process_integer_slice("k", &ints, MissingPolicy::Omit)
            .ok()
            .unwrap_or_default();
        assert_eq!(ok_ints, vec![10_i64, -5_i64, 42_i64]);

        let lgls = [1, 0, i32::MIN, 1];
        assert!(process_logical_slice("flag", &lgls, MissingPolicy::Raise).is_err());
        assert!(process_logical_slice("flag", &lgls, MissingPolicy::Propagate).is_err());
        let ok_lgls = process_logical_slice("flag", &lgls, MissingPolicy::Omit)
            .ok()
            .unwrap_or_default();
        assert_eq!(ok_lgls, vec![true, false, true]);
    }

    #[test]
    fn extract_real_slice_for_policy_separates_na_nan_and_inf() {
        let na_real = make_r_na_real();
        let data = [1.0, na_real, 2.0, f64::NAN, 3.0];

        assert!(extract_real_slice_for_policy("y", &data, MissingPolicy::Raise).is_err());

        let omit_vec = extract_real_slice_for_policy("y", &data, MissingPolicy::Omit)
            .ok()
            .unwrap_or_default();
        assert_eq!(omit_vec.len(), 5);
        assert_eq!(omit_vec[0], 1.0);
        assert!(omit_vec[1].is_nan() && !is_r_na_real(omit_vec[1]));
        assert_eq!(omit_vec[2], 2.0);
        assert!(omit_vec[3].is_nan());
        assert_eq!(omit_vec[4], 3.0);

        for policy in [
            MissingPolicy::Raise,
            MissingPolicy::Omit,
            MissingPolicy::Propagate,
        ] {
            assert!(extract_real_slice_for_policy("y", &[1.0, f64::INFINITY], policy).is_err());
            assert!(extract_real_slice_for_policy("y", &[f64::NEG_INFINITY, 1.0], policy).is_err());
        }
    }
}
