//! Thin `savvy` R bindings for `so-infer::post` (`so$post` / `so_predictions`,
//! `so_avg_predictions`, `so_comparisons`, `so_avg_comparisons`, `so_slopes`,
//! `so_avg_slopes`, `so_hypotheses` + Schuirmann TOST, and `so_datagrid`).
//!
//! Zero `unsafe`, zero panics, zero duplicated statistical algorithms: delegates
//! 100% of exact AD post-estimation math to `so_infer::post`.

#![forbid(unsafe_code)]
#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims mirroring marginaleffects options"
)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use indexmap::{IndexMap, IndexSet};
use savvy::{
    savvy, IntegerSexp, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_autodiff::Dual;
use so_core::{
    ColumnView, MissingPolicy, OwnedColumn, SoError, SoResult, Table, TableView, Weights,
};
use so_infer::{
    avg_comparisons as core_avg_comparisons, avg_predictions as core_avg_predictions,
    avg_slopes as core_avg_slopes, comparisons as core_comparisons, datagrid as core_datagrid,
    datagrid_for_model as core_datagrid_for_model, hypotheses as core_hypotheses,
    predictions as core_predictions, slopes as core_slopes, ContrastKind, DataGridOptions,
    DataGridResult, DifferentiablePredictor, GridMode, GridValue, HypothesisOptions,
    HypothesisResult, HypothesisTarget, InferenceDist, PostOptions, PostResult, PredictScale,
    SlopeKind, VariableShift, VarianceScope,
};
use so_panel::{FeGlmFit, FeNegBinFit, FeOlsFit, IvFit};
use so_reg::{GlmFit, LinearFit};
use so_survival::{AftFit, CoxPhFit};

use crate::convert::{
    conf_ints_to_r_matrix, extract_opt_weights, mat_to_r_matrix, named_real_vec, so_err,
    usize_to_i32, weight_kind_label,
};
use crate::modules::panel::{FeGlmHandle, FeNegBinHandle, FeolsHandle, IvHandle};
use crate::modules::reg::{GlmHandle, OlsHandle};
use crate::modules::survival::{AftHandle, CoxPhHandle};
use crate::na_bridge::{
    classify_real, extract_real_vec_for_policy, is_r_na_int, is_r_na_logical, parse_missing_policy,
    validate_finite_real_slice, validate_scalar_f64, RealSentinel,
};

// ---------------------------------------------------------------------------
// Polymorphic Target Wrapper (Zero-Duplication Dispatch across 6 Models + PostResult)
// ---------------------------------------------------------------------------

enum PostTargetInner {
    Linear(Box<LinearFit>),
    Glm(Box<GlmFit>),
    FeOls(Box<FeOlsFit>),
    FeGlm(Box<FeGlmFit>),
    FeNegBin(Box<FeNegBinFit>),
    Iv(Box<IvFit>),
    CoxPh(Box<CoxPhFit>),
    Aft(Box<AftFit>),
    Post(Box<PostResult>),
}

impl PostTargetInner {
    fn as_predictor(&self) -> savvy::Result<&dyn DifferentiablePredictor> {
        match self {
            Self::Linear(f) => Ok(f.as_ref()),
            Self::Glm(f) => Ok(f.as_ref()),
            Self::FeOls(f) => Ok(f.as_ref()),
            Self::FeGlm(f) => Ok(f.as_ref()),
            Self::FeNegBin(f) => Ok(f.as_ref()),
            Self::Iv(f) => Ok(f.as_ref()),
            Self::CoxPh(f) => Ok(f.as_ref()),
            Self::Aft(f) => Ok(f.as_ref()),
            Self::Post(_) => Err(savvy::Error::new(
                "a `so_post_result` object can only be passed to `so_hypotheses()`, not `so_predictions`/`so_comparisons`/`so_slopes`/`so_datagrid`",
            )),
        }
    }

    fn as_hypothesis_target(&self) -> &dyn HypothesisTarget {
        match self {
            Self::Linear(f) => f.as_ref(),
            Self::Glm(f) => f.as_ref(),
            Self::FeOls(f) => f.as_ref(),
            Self::FeGlm(f) => f.as_ref(),
            Self::FeNegBin(f) => f.as_ref(),
            Self::Iv(f) => f.as_ref(),
            Self::CoxPh(f) => f.as_ref(),
            Self::Aft(f) => f.as_ref(),
            Self::Post(p) => p.as_ref(),
        }
    }
}

// ---------------------------------------------------------------------------
// Strict Option Parsers & Enum Bridges
// ---------------------------------------------------------------------------

fn parse_scale(scale: &str) -> savvy::Result<PredictScale> {
    match scale.trim().to_ascii_lowercase().as_str() {
        "response" | "mean" | "mu" => Ok(PredictScale::Response),
        "link" | "linear" | "eta" => Ok(PredictScale::Link),
        other => Err(savvy::Error::new(format!(
            "invalid scale `{other}` (expected 'response' or 'link')"
        ))),
    }
}

fn parse_slope_kind(kind: &str) -> savvy::Result<SlopeKind> {
    match kind.trim().to_ascii_lowercase().as_str() {
        "dydx" | "dy/dx" => Ok(SlopeKind::DyDx),
        "eyex" | "ey/ex" => Ok(SlopeKind::EyEx),
        "eydx" | "ey/dx" => Ok(SlopeKind::EyDx),
        "dyex" | "dy/ex" => Ok(SlopeKind::DyEx),
        other => Err(savvy::Error::new(format!(
            "invalid slope kind `{other}` (expected 'dydx', 'eyex', 'eydx', or 'dyex')"
        ))),
    }
}

fn parse_grid_mode(mode: &str) -> savvy::Result<GridMode> {
    match mode.trim().to_ascii_lowercase().as_str() {
        "mean_or_mode" | "typical" | "default" => Ok(GridMode::MeanOrMode),
        "balanced" => Ok(GridMode::Balanced),
        "counterfactual" => Ok(GridMode::Counterfactual),
        other => Err(savvy::Error::new(format!(
            "invalid datagrid mode `{other}` (expected 'mean_or_mode', 'balanced', or 'counterfactual')"
        ))),
    }
}

fn variance_scope_label(scope: VarianceScope) -> &'static str {
    match scope {
        VarianceScope::Conditional => "conditional",
        VarianceScope::Unconditional => "unconditional",
    }
}

fn grid_mode_label(mode: GridMode) -> &'static str {
    match mode {
        GridMode::MeanOrMode => "mean_or_mode",
        GridMode::Balanced => "balanced",
        GridMode::Counterfactual => "counterfactual",
    }
}

fn dist_labels(dist: InferenceDist) -> (&'static str, Option<f64>) {
    match dist {
        InferenceDist::Normal => ("normal", None),
        InferenceDist::StudentT(df) => ("student_t", Some(df)),
    }
}

fn parse_inference_dist(
    dist: Option<&str>,
    df: Option<f64>,
    model_df: Option<f64>,
) -> savvy::Result<Option<InferenceDist>> {
    let df_clean = match df {
        Some(v) => Some(validate_scalar_f64(v, "df")?),
        None => None,
    };
    match dist.map(|s| s.trim().to_ascii_lowercase()).as_deref() {
        None => {
            if let Some(d) = df_clean {
                let id = InferenceDist::StudentT(d);
                id.validate().map_err(so_err)?;
                Ok(Some(id))
            } else {
                Ok(None)
            }
        }
        Some("normal" | "z") => {
            if df_clean.is_some() {
                return Err(savvy::Error::new(
                    "`df` cannot be specified when dist = 'normal'",
                ));
            }
            Ok(Some(InferenceDist::Normal))
        }
        Some("t" | "student_t" | "studentt") => {
            let resolved = df_clean.or(model_df).ok_or_else(|| {
                savvy::Error::new(
                    "dist = 'student_t' requires `df` or a model with finite residual degrees of freedom",
                )
            })?;
            let id = InferenceDist::StudentT(resolved);
            id.validate().map_err(so_err)?;
            Ok(Some(id))
        }
        Some(other) => Err(savvy::Error::new(format!(
            "invalid dist `{other}` (expected 'normal' or 'student_t')"
        ))),
    }
}

fn extract_clean_strings(
    sexp: Option<StringSexp>,
    name: &str,
) -> savvy::Result<Option<Vec<String>>> {
    let Some(s) = sexp else {
        return Ok(None);
    };
    let mut out = Vec::with_capacity(s.len());
    for (idx, item) in s.iter().enumerate() {
        if item.is_na() {
            return Err(savvy::Error::new(format!(
                "`{name}` contains NA_character_ at 1-based index {}",
                idx + 1
            )));
        }
        out.push(item.to_owned());
    }
    Ok(Some(out))
}

fn parse_equivalence(eq: Option<RealSexp>) -> savvy::Result<Option<(f64, f64)>> {
    let Some(r) = eq else {
        return Ok(None);
    };
    let slice = validate_finite_real_slice("equivalence", r.as_slice())?;
    if slice.len() != 2 {
        return Err(savvy::Error::new(format!(
            "`equivalence` must contain exactly 2 finite numeric bounds (low, high), got {}",
            slice.len()
        )));
    }
    Ok(Some((slice[0], slice[1])))
}

fn extract_scalar_num_sexp(sexp: Sexp, name: &str) -> savvy::Result<f64> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let slice = validate_finite_real_slice(name, r.as_slice())?;
            if slice.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{name}` element must be a scalar numeric value, got length {}",
                    slice.len()
                )));
            }
            Ok(slice[0])
        }
        TypedSexp::Integer(int_s) => {
            if int_s.get_attrib("levels")?.is_some() {
                return Err(savvy::Error::new(format!(
                    "`{name}` cannot mix factor and numeric values"
                )));
            }
            let slice = int_s.as_slice();
            if slice.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{name}` element must be a scalar integer, got length {}",
                    slice.len()
                )));
            }
            let v = slice[0];
            if is_r_na_int(v) {
                return Err(savvy::Error::new(format!("`{name}` contains NA_integer_")));
            }
            Ok(f64::from(v))
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` element must be a finite numeric scalar, got `{ty}`"
            )))
        }
    }
}

fn extract_scalar_factor_sexp(int_s: &IntegerSexp, name: &str) -> savvy::Result<String> {
    let Some(levels_sexp) = int_s
        .get_attrib("levels")?
        .and_then(|lv| StringSexp::try_from(lv).ok())
    else {
        return Err(savvy::Error::new(format!(
            "`{name}` element is not a factor"
        )));
    };
    let raw = int_s.as_slice();
    if raw.len() != 1 {
        return Err(savvy::Error::new(format!(
            "`{name}` factor element must have length 1, got length {}",
            raw.len()
        )));
    }
    let code = raw[0];
    if is_r_na_int(code) {
        return Err(savvy::Error::new(format!(
            "`{name}` factor element contains NA"
        )));
    }
    let levels: Vec<&str> = levels_sexp.iter().collect();
    let idx = usize::try_from(code - 1).ok().filter(|&u| u < levels.len());
    let Some(u) = idx else {
        return Err(savvy::Error::new(format!(
            "`{name}` factor element has out-of-range level code {code}"
        )));
    };
    if levels[u].is_na() {
        return Err(savvy::Error::new(format!(
            "`{name}` factor element has NA level label"
        )));
    }
    Ok(levels[u].to_owned())
}

fn extract_scalar_bool_sexp(sexp: Sexp, name: &str) -> savvy::Result<bool> {
    match sexp.into_typed() {
        TypedSexp::Logical(lgl) => {
            let raw = lgl.as_slice_raw();
            if raw.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{name}` logical element must have length 1, got length {}",
                    raw.len()
                )));
            }
            if is_r_na_logical(raw[0]) {
                return Err(savvy::Error::new(format!(
                    "`{name}` logical element contains NA_logical_"
                )));
            }
            Ok(raw[0] != 0)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` element must be a scalar logical, got `{ty}`"
            )))
        }
    }
}

fn extract_scalar_str_sexp(sexp: Sexp, name: &str) -> savvy::Result<String> {
    match sexp.into_typed() {
        TypedSexp::String(s) => {
            if s.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{name}` element must be a scalar character string, got length {}",
                    s.len()
                )));
            }
            let item = s
                .iter()
                .next()
                .ok_or_else(|| savvy::Error::new(format!("`{name}` element must be non-empty")))?;
            if item.is_na() {
                return Err(savvy::Error::new(format!(
                    "`{name}` contains NA_character_"
                )));
            }
            Ok(item.to_owned())
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` element must be a character string, got `{ty}`"
            )))
        }
    }
}

fn default_shift_for_column(
    predictor: &dyn DifferentiablePredictor,
    table: &TableView<'_>,
    variable: &str,
) -> VariableShift {
    if let Ok(col) = table.column(variable) {
        if matches!(col, ColumnView::Bool(_) | ColumnView::Categorical { .. }) {
            return VariableShift::FactorReference;
        }
    }
    if let Some(enc) = predictor.formula_encoding() {
        let pred_enc = enc.predictor_only(predictor.include_iv_endog_in_predictors(), false);
        let is_cat = std::iter::once(&pred_enc.main)
            .chain(pred_enc.iv_endog.as_ref())
            .flat_map(|blk| blk.terms.iter())
            .flat_map(|t| t.factors.iter())
            .any(|ef| ef.categorical.as_ref().is_some_and(|c| c.var == variable));
        if is_cat {
            return VariableShift::FactorReference;
        }
    }
    VariableShift::Unit
}

fn parse_shift(
    predictor: &dyn DifferentiablePredictor,
    shift: Option<Sexp>,
    table: &TableView<'_>,
    variable: &str,
) -> savvy::Result<VariableShift> {
    let Some(val) = shift else {
        return Ok(default_shift_for_column(predictor, table, variable));
    };
    if val.is_null() {
        return Ok(default_shift_for_column(predictor, table, variable));
    }
    match val.into_typed() {
        TypedSexp::Logical(lgl) => {
            if matches!(table.column(variable), Ok(ColumnView::Bool(_))) {
                let raw = lgl.as_slice_raw();
                if raw.len() == 2 {
                    if is_r_na_logical(raw[0]) || is_r_na_logical(raw[1]) {
                        return Err(savvy::Error::new("logical `shift` contains NA_logical_"));
                    }
                    let a = if raw[0] != 0 { "true" } else { "false" };
                    let b = if raw[1] != 0 { "true" } else { "false" };
                    return Ok(VariableShift::Levels(a.to_owned(), b.to_owned()));
                }
            }
            Err(savvy::Error::new(
                "`shift` must be a keyword string, nonzero finite numeric step, or length-2 vector/list (low, high) (logical pairs only allowed on logical predictor columns)",
            ))
        }
        TypedSexp::String(s) => {
            let items = extract_clean_strings(Some(s), "shift")?.unwrap_or_default();
            match items.len() {
                1 => match items[0].trim().to_ascii_lowercase().as_str() {
                    "unit" => Ok(VariableShift::Unit),
                    "sd" => Ok(VariableShift::Sd),
                    "iqr" => Ok(VariableShift::Iqr),
                    "minmax" | "min_max" => Ok(VariableShift::MinMax),
                    "reference" | "factor_reference" => Ok(VariableShift::FactorReference),
                    "pairwise" | "factor_pairwise" => Ok(VariableShift::FactorPairwise),
                    "sequential" | "factor_sequential" => Ok(VariableShift::FactorSequential),
                    other => Err(savvy::Error::new(format!(
                        "invalid shift `{other}` (expected 'unit', 'sd', 'iqr', 'minmax', 'reference', 'pairwise', 'sequential', a finite numeric step, or a length-2 pair)"
                    ))),
                },
                2 => Ok(VariableShift::Levels(items[0].clone(), items[1].clone())),
                n => Err(savvy::Error::new(format!(
                    "character `shift` must have length 1 (keyword) or 2 (c(ref, target)), got length {n}"
                ))),
            }
        }
        TypedSexp::Real(r) => {
            let slice = validate_finite_real_slice("shift", r.as_slice())?;
            match slice.len() {
                1 => Ok(VariableShift::Step(slice[0])),
                2 => Ok(VariableShift::Values(slice[0], slice[1])),
                n => Err(savvy::Error::new(format!(
                    "numeric `shift` must have length 1 (step) or 2 (c(low, high)), got length {n}"
                ))),
            }
        }
        TypedSexp::Integer(int_s) => {
            if let Some(levels_sexp) = int_s
                .get_attrib("levels")?
                .and_then(|lv| StringSexp::try_from(lv).ok())
            {
                let raw = int_s.as_slice();
                if raw.len() != 2 {
                    return Err(savvy::Error::new(format!(
                        "factor `shift` must have length 2 (c(ref, target)), got length {}",
                        raw.len()
                    )));
                }
                let levels: Vec<&str> = levels_sexp.iter().collect();
                let mut pair = Vec::with_capacity(2);
                for &code in raw {
                    if is_r_na_int(code) {
                        return Err(savvy::Error::new("factor `shift` contains NA"));
                    }
                    let idx = usize::try_from(code - 1).ok().filter(|&u| u < levels.len());
                    let Some(u) = idx else {
                        return Err(savvy::Error::new(format!(
                            "factor `shift` has out-of-range level code {code}"
                        )));
                    };
                    if levels[u].is_na() {
                        return Err(savvy::Error::new("factor `shift` contains NA level label"));
                    }
                    pair.push(levels[u].to_owned());
                }
                return Ok(VariableShift::Levels(pair[0].clone(), pair[1].clone()));
            }
            let raw = int_s.as_slice();
            let mut vals = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `shift` at 1-based index {}",
                        idx + 1
                    )));
                }
                vals.push(f64::from(v));
            }
            match vals.len() {
                1 => Ok(VariableShift::Step(vals[0])),
                2 => Ok(VariableShift::Values(vals[0], vals[1])),
                n => Err(savvy::Error::new(format!(
                    "integer `shift` must have length 1 (step) or 2 (c(low, high)), got length {n}"
                ))),
            }
        }
        TypedSexp::List(list) => {
            if list.len() != 2 {
                return Err(savvy::Error::new(format!(
                    "list `shift` must have length 2 (list(low, high)), got length {}",
                    list.len()
                )));
            }
            let first = list
                .get_by_index(0)
                .ok_or_else(|| savvy::Error::new("`shift` list missing first element"))?;
            let second = list
                .get_by_index(1)
                .ok_or_else(|| savvy::Error::new("`shift` list missing second element"))?;
            match first.into_typed() {
                TypedSexp::String(s) => {
                    let a = extract_scalar_str_sexp(Sexp(TypedSexp::String(s).into()), "shift")?;
                    let b = extract_scalar_str_sexp(second, "shift")?;
                    Ok(VariableShift::Levels(a, b))
                }
                TypedSexp::Logical(lgl) => {
                    if !matches!(table.column(variable), Ok(ColumnView::Bool(_))) {
                        return Err(savvy::Error::new(
                            "`shift` logical pairs are only allowed on logical predictor columns",
                        ));
                    }
                    let b0 =
                        extract_scalar_bool_sexp(Sexp(TypedSexp::Logical(lgl).into()), "shift")?;
                    let b1 = extract_scalar_bool_sexp(second, "shift")?;
                    let a = if b0 { "true" } else { "false" };
                    let b = if b1 { "true" } else { "false" };
                    Ok(VariableShift::Levels(a.to_owned(), b.to_owned()))
                }
                TypedSexp::Integer(int_s) if int_s.get_attrib("levels")?.is_some() => {
                    let a = extract_scalar_factor_sexp(&int_s, "shift")?;
                    let b = match second.into_typed() {
                        TypedSexp::Integer(s2) if s2.get_attrib("levels")?.is_some() => {
                            extract_scalar_factor_sexp(&s2, "shift")?
                        }
                        TypedSexp::String(s2) => {
                            extract_scalar_str_sexp(Sexp(TypedSexp::String(s2).into()), "shift")?
                        }
                        other => {
                            let ty = Sexp(other.into()).get_human_readable_type_name();
                            return Err(savvy::Error::new(format!(
                                "`shift` list second element must be a factor or character string, got `{ty}`"
                            )));
                        }
                    };
                    Ok(VariableShift::Levels(a, b))
                }
                other => {
                    let lo = extract_scalar_num_sexp(Sexp(other.into()), "shift")?;
                    let hi = extract_scalar_num_sexp(second, "shift")?;
                    Ok(VariableShift::Values(lo, hi))
                }
            }
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "unsupported `shift` type `{ty}` (expected keyword string, finite numeric step, or length-2 vector/list)"
            )))
        }
    }
}

// ---------------------------------------------------------------------------
// Safe Recursive-Descent Dual Contrast AST for `ContrastKind::Custom`
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
enum CExpr {
    Const(f64),
    P1,
    P0,
    Neg(Box<CExpr>),
    Add(Box<CExpr>, Box<CExpr>),
    Sub(Box<CExpr>, Box<CExpr>),
    Mul(Box<CExpr>, Box<CExpr>),
    Div(Box<CExpr>, Box<CExpr>),
    Pow(Box<CExpr>, Box<CExpr>),
    Call(String, Box<CExpr>),
}

#[derive(Debug, Clone, PartialEq)]
enum CTok {
    Num(f64),
    Ident(String),
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    LParen,
    RParen,
}

fn tokenize_contrast(src: &str) -> savvy::Result<Vec<CTok>> {
    let bytes = src.as_bytes();
    let mut i = 0;
    let mut toks = Vec::new();
    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if toks.len() >= 1024 {
            return Err(savvy::Error::new(
                "custom contrast expression exceeds maximum token count (1024)",
            ));
        }
        match b {
            b'+' => {
                toks.push(CTok::Plus);
                i += 1;
            }
            b'-' => {
                toks.push(CTok::Minus);
                i += 1;
            }
            b'*' => {
                toks.push(CTok::Star);
                i += 1;
            }
            b'/' => {
                toks.push(CTok::Slash);
                i += 1;
            }
            b'^' => {
                toks.push(CTok::Caret);
                i += 1;
            }
            b'(' => {
                toks.push(CTok::LParen);
                i += 1;
            }
            b')' => {
                toks.push(CTok::RParen);
                i += 1;
            }
            c if c.is_ascii_digit()
                || (c == b'.' && i + 1 < bytes.len() && bytes[i + 1].is_ascii_digit()) =>
            {
                let start = i;
                while i < bytes.len() && bytes[i].is_ascii_digit() {
                    i += 1;
                }
                if i < bytes.len() && bytes[i] == b'.' {
                    i += 1;
                    while i < bytes.len() && bytes[i].is_ascii_digit() {
                        i += 1;
                    }
                }
                if i < bytes.len() && (bytes[i] == b'e' || bytes[i] == b'E') {
                    let exp_start = i;
                    i += 1;
                    if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
                        i += 1;
                    }
                    let dig_start = i;
                    while i < bytes.len() && bytes[i].is_ascii_digit() {
                        i += 1;
                    }
                    if i == dig_start {
                        i = exp_start;
                    }
                }
                let raw = &src[start..i];
                let v: f64 = raw
                    .parse()
                    .map_err(|_| savvy::Error::new(format!("invalid numeric literal `{raw}`")))?;
                if !v.is_finite() {
                    return Err(savvy::Error::new("non-finite literal in contrast"));
                }
                toks.push(CTok::Num(v));
            }
            c if c.is_ascii_alphabetic() || c == b'_' => {
                let start = i;
                while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                    i += 1;
                }
                toks.push(CTok::Ident(src[start..i].to_owned()));
            }
            other => {
                return Err(savvy::Error::new(format!(
                    "unexpected character `{}` in custom contrast expression",
                    other as char
                )));
            }
        }
    }
    if toks.is_empty() {
        return Err(savvy::Error::new("custom contrast must not be empty"));
    }
    Ok(toks)
}

struct CParser {
    toks: Vec<CTok>,
    pos: usize,
}

impl CParser {
    fn peek(&self) -> Option<&CTok> {
        self.toks.get(self.pos)
    }

    fn parse_add(&mut self, depth: usize) -> savvy::Result<CExpr> {
        if depth > 64 {
            return Err(savvy::Error::new(
                "custom contrast expression nesting exceeds limit (64)",
            ));
        }
        let mut lhs = self.parse_mul(depth + 1)?;
        while let Some(tok) = self.peek() {
            match tok {
                CTok::Plus => {
                    self.pos += 1;
                    let rhs = self.parse_mul(depth + 1)?;
                    lhs = CExpr::Add(Box::new(lhs), Box::new(rhs));
                }
                CTok::Minus => {
                    self.pos += 1;
                    let rhs = self.parse_mul(depth + 1)?;
                    lhs = CExpr::Sub(Box::new(lhs), Box::new(rhs));
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_mul(&mut self, depth: usize) -> savvy::Result<CExpr> {
        let mut lhs = self.parse_unary(depth + 1)?;
        while let Some(tok) = self.peek() {
            match tok {
                CTok::Star => {
                    self.pos += 1;
                    let rhs = self.parse_unary(depth + 1)?;
                    lhs = CExpr::Mul(Box::new(lhs), Box::new(rhs));
                }
                CTok::Slash => {
                    self.pos += 1;
                    let rhs = self.parse_unary(depth + 1)?;
                    lhs = CExpr::Div(Box::new(lhs), Box::new(rhs));
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_unary(&mut self, depth: usize) -> savvy::Result<CExpr> {
        match self.peek() {
            Some(CTok::Plus) => {
                self.pos += 1;
                self.parse_unary(depth + 1)
            }
            Some(CTok::Minus) => {
                self.pos += 1;
                Ok(CExpr::Neg(Box::new(self.parse_unary(depth + 1)?)))
            }
            _ => self.parse_pow(depth + 1),
        }
    }

    fn parse_pow(&mut self, depth: usize) -> savvy::Result<CExpr> {
        let base = self.parse_primary(depth + 1)?;
        if matches!(self.peek(), Some(CTok::Caret)) {
            self.pos += 1;
            let exp = self.parse_unary(depth + 1)?;
            Ok(CExpr::Pow(Box::new(base), Box::new(exp)))
        } else {
            Ok(base)
        }
    }

    fn parse_primary(&mut self, depth: usize) -> savvy::Result<CExpr> {
        let tok = self
            .toks
            .get(self.pos)
            .cloned()
            .ok_or_else(|| savvy::Error::new("unexpected end of custom contrast expression"))?;
        match tok {
            CTok::Num(v) => {
                self.pos += 1;
                Ok(CExpr::Const(v))
            }
            CTok::Ident(name) => {
                self.pos += 1;
                if matches!(self.peek(), Some(CTok::LParen)) {
                    self.pos += 1;
                    let arg = self.parse_add(depth + 1)?;
                    if !matches!(self.peek(), Some(CTok::RParen)) {
                        return Err(savvy::Error::new(
                            "expected `)` after custom contrast function argument",
                        ));
                    }
                    self.pos += 1;
                    let lower = name.to_ascii_lowercase();
                    match lower.as_str() {
                        "exp" | "expm1" | "ln" | "log" | "log1p" | "sqrt" | "expit" | "logit" => {
                            Ok(CExpr::Call(lower, Box::new(arg)))
                        }
                        other => Err(savvy::Error::new(format!(
                            "unsupported function `{other}` in custom contrast expression"
                        ))),
                    }
                } else {
                    match name.as_str() {
                        "p1" => Ok(CExpr::P1),
                        "p0" => Ok(CExpr::P0),
                        other => Err(savvy::Error::new(format!(
                            "unknown symbol `{other}` in custom contrast (expected `p1` or `p0`)"
                        ))),
                    }
                }
            }
            CTok::LParen => {
                self.pos += 1;
                let inner = self.parse_add(depth + 1)?;
                if !matches!(self.peek(), Some(CTok::RParen)) {
                    return Err(savvy::Error::new(
                        "missing closing `)` in custom contrast expression",
                    ));
                }
                self.pos += 1;
                Ok(inner)
            }
            _ => Err(savvy::Error::new(
                "unexpected token in custom contrast expression",
            )),
        }
    }
}

fn eval_cexpr(expr: &CExpr, p1: Dual, p0: Dual) -> SoResult<Dual> {
    let out = match expr {
        CExpr::Const(v) => Dual::constant(*v),
        CExpr::P1 => p1,
        CExpr::P0 => p0,
        CExpr::Neg(a) => -eval_cexpr(a, p1, p0)?,
        CExpr::Add(a, b) => eval_cexpr(a, p1, p0)? + eval_cexpr(b, p1, p0)?,
        CExpr::Sub(a, b) => eval_cexpr(a, p1, p0)? - eval_cexpr(b, p1, p0)?,
        CExpr::Mul(a, b) => eval_cexpr(a, p1, p0)? * eval_cexpr(b, p1, p0)?,
        CExpr::Div(a, b) => {
            let num = eval_cexpr(a, p1, p0)?;
            let den = eval_cexpr(b, p1, p0)?;
            if den.val == 0.0 {
                return Err(SoError::InvalidInput(
                    "custom contrast division by zero".to_owned(),
                ));
            }
            num / den
        }
        CExpr::Pow(a, b) => {
            let base = eval_cexpr(a, p1, p0)?;
            let exp = eval_cexpr(b, p1, p0)?;
            if base.val < 0.0 && (exp.val.fract() != 0.0 || exp.deriv != 0.0) {
                return Err(SoError::InvalidInput(
                    "custom contrast power requires non-negative base for non-integer or varying exponent"
                        .to_owned(),
                ));
            }
            if base.val == 0.0
                && (exp.val < 0.0
                    || (exp.val < 1.0 && base.deriv != 0.0)
                    || (exp.val == 0.0 && exp.deriv != 0.0))
            {
                return Err(SoError::InvalidInput(
                    "custom contrast power domain or derivative singularity at base = 0".to_owned(),
                ));
            }
            base.pow(exp)
        }
        CExpr::Call(name, a) => {
            let v = eval_cexpr(a, p1, p0)?;
            match name.as_str() {
                "exp" => v.exp(),
                "expm1" => v.exp_m1(),
                "ln" | "log" => {
                    if v.val <= 0.0 {
                        return Err(SoError::InvalidInput(
                            "custom contrast log requires strictly positive input".to_owned(),
                        ));
                    }
                    v.ln()
                }
                "log1p" => {
                    if v.val <= -1.0 {
                        return Err(SoError::InvalidInput(
                            "custom contrast log1p requires input > -1".to_owned(),
                        ));
                    }
                    v.ln_1p()
                }
                "sqrt" => {
                    if v.val < 0.0 || (v.val == 0.0 && v.deriv != 0.0) {
                        return Err(SoError::InvalidInput(
                            "custom contrast sqrt domain violation".to_owned(),
                        ));
                    }
                    v.sqrt()
                }
                "expit" => v.expit(),
                "logit" => {
                    if !(v.val > 0.0 && v.val < 1.0) {
                        return Err(SoError::InvalidInput(
                            "custom contrast logit requires input strictly in (0, 1)".to_owned(),
                        ));
                    }
                    v.logit()
                }
                _ => {
                    return Err(SoError::InvalidInput(format!(
                        "unsupported custom contrast function `{name}`"
                    )));
                }
            }
        }
    };
    if !out.is_finite() {
        return Err(SoError::NumericalInstability(
            "custom contrast evaluated to non-finite value or derivative".to_owned(),
        ));
    }
    Ok(out)
}

fn parse_contrast_kind(contrast: &str) -> savvy::Result<ContrastKind> {
    let trimmed = contrast.trim();
    match trimmed.to_ascii_lowercase().as_str() {
        "difference" | "diff" => Ok(ContrastKind::Difference),
        "ratio" => Ok(ContrastKind::Ratio),
        "ratio_avg" | "ratioavg" => Ok(ContrastKind::RatioAvg),
        "ln_ratio" | "lnratio" | "log_ratio" => Ok(ContrastKind::LnRatio),
        "ln_ratio_avg" | "lnratioavg" | "log_ratio_avg" => Ok(ContrastKind::LnRatioAvg),
        "lift" => Ok(ContrastKind::Lift),
        "lift_avg" | "liftavg" => Ok(ContrastKind::LiftAvg),
        "odds_ratio" | "oddsratio" | "or" => Ok(ContrastKind::OddsRatio),
        "odds_ratio_avg" | "oddsratioavg" | "or_avg" => Ok(ContrastKind::OddsRatioAvg),
        "ln_odds_ratio" | "lnoddsratio" | "log_odds_ratio" => Ok(ContrastKind::LnOddsRatio),
        "ln_odds_ratio_avg" | "lnoddsratioavg" | "log_odds_ratio_avg" => {
            Ok(ContrastKind::LnOddsRatioAvg)
        }
        _ => {
            let expr_src = if trimmed.len() >= 7 && trimmed[..7].eq_ignore_ascii_case("custom:") {
                &trimmed[7..]
            } else {
                trimmed
            };
            if !expr_src.contains("p1") && !expr_src.contains("p0") {
                return Err(savvy::Error::new(format!(
                    "invalid contrast `{contrast}` (expected 'difference', 'ratio', 'ratio_avg', 'ln_ratio', 'ln_ratio_avg', 'lift', 'lift_avg', 'odds_ratio', 'odds_ratio_avg', 'ln_odds_ratio', 'ln_odds_ratio_avg', or a custom expression over `p1` and `p0`)"
                )));
            }
            let toks = tokenize_contrast(expr_src)?;
            let mut parser = CParser { toks, pos: 0 };
            let ast = parser.parse_add(0)?;
            if parser.pos < parser.toks.len() {
                return Err(savvy::Error::new(
                    "unexpected trailing tokens in custom contrast expression",
                ));
            }
            Ok(ContrastKind::Custom(Arc::new(move |p1, p0| {
                eval_cexpr(&ast, p1, p0)
            })))
        }
    }
}

// ---------------------------------------------------------------------------
// DataGrid Override Extraction & Owned Table Conversion
// ---------------------------------------------------------------------------

fn extract_grid_value(name: &str, sexp: Sexp) -> savvy::Result<GridValue> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let slice = validate_finite_real_slice(name, r.as_slice())?;
            if slice.is_empty() {
                return Err(savvy::Error::new(format!(
                    "datagrid override `{name}` must be non-empty"
                )));
            }
            Ok(GridValue::F64(slice.to_vec()))
        }
        TypedSexp::Integer(int_s) => {
            let raw = int_s.as_slice();
            if raw.is_empty() {
                return Err(savvy::Error::new(format!(
                    "datagrid override `{name}` must be non-empty"
                )));
            }
            if let Some(levels_sexp) = int_s
                .get_attrib("levels")?
                .and_then(|lv| StringSexp::try_from(lv).ok())
            {
                let levels: Vec<&str> = levels_sexp.iter().collect();
                let mut cats = Vec::with_capacity(raw.len());
                for (idx, &code) in raw.iter().enumerate() {
                    if is_r_na_int(code) {
                        return Err(savvy::Error::new(format!(
                            "datagrid override factor `{name}` contains NA at 1-based index {}",
                            idx + 1
                        )));
                    }
                    let lv_idx = usize::try_from(code - 1).ok().filter(|&u| u < levels.len());
                    let Some(u) = lv_idx else {
                        return Err(savvy::Error::new(format!(
                            "datagrid override factor `{name}` has out-of-range code {code}"
                        )));
                    };
                    if levels[u].is_na() {
                        return Err(savvy::Error::new(format!(
                            "datagrid override factor `{name}` has NA level label"
                        )));
                    }
                    cats.push(levels[u].to_owned());
                }
                return Ok(GridValue::Categorical(cats));
            }
            let mut vals = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "datagrid override integer `{name}` contains NA_integer_ at 1-based index {}",
                        idx + 1
                    )));
                }
                vals.push(i64::from(v));
            }
            Ok(GridValue::I64(vals))
        }
        TypedSexp::Logical(lgl_s) => {
            let raw = lgl_s.as_slice_raw();
            if raw.is_empty() {
                return Err(savvy::Error::new(format!(
                    "datagrid override `{name}` must be non-empty"
                )));
            }
            let mut vals = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_logical(v) {
                    return Err(savvy::Error::new(format!(
                        "datagrid override logical `{name}` contains NA_logical_ at 1-based index {}",
                        idx + 1
                    )));
                }
                vals.push(v != 0);
            }
            Ok(GridValue::Bool(vals))
        }
        TypedSexp::String(str_s) => {
            let vals = extract_clean_strings(Some(str_s), name)?.unwrap_or_default();
            if vals.is_empty() {
                return Err(savvy::Error::new(format!(
                    "datagrid override `{name}` must be non-empty"
                )));
            }
            Ok(GridValue::Categorical(vals))
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "datagrid override `{name}` must be a numeric, integer, logical, factor, or character vector, got `{ty}`"
            )))
        }
    }
}

fn extract_grid_overrides(
    overrides: Option<ListSexp>,
) -> savvy::Result<IndexMap<String, GridValue>> {
    let mut out = IndexMap::new();
    let Some(list) = overrides else {
        return Ok(out);
    };
    for (idx, (raw_name, val_sexp)) in list.iter().enumerate() {
        if raw_name.is_empty() {
            return Err(savvy::Error::new(format!(
                "datagrid `overrides` element {} is unnamed",
                idx + 1
            )));
        }
        if out.contains_key(raw_name) {
            return Err(savvy::Error::new(format!(
                "duplicate datagrid override column `{raw_name}`"
            )));
        }
        let gv = extract_grid_value(raw_name, val_sexp)?;
        out.insert(raw_name.to_owned(), gv);
    }
    Ok(out)
}

fn owned_table_to_r_list(table: &Table) -> savvy::Result<Sexp> {
    let view = table.as_view();
    let mut out = OwnedListSexp::new(view.ncols(), true)?;
    for (idx, (name, col)) in view.iter().enumerate() {
        match col {
            ColumnView::F64(v) => {
                out.set_name_and_value(idx, name, OwnedRealSexp::try_from_slice(v)?)?;
            }
            ColumnView::I64(v) => {
                let fits_i32 = v
                    .iter()
                    .all(|&x| x > i64::from(i32::MIN) && x <= i64::from(i32::MAX));
                if fits_i32 {
                    let ints: Vec<i32> = v.iter().map(|&x| x as i32).collect();
                    out.set_name_and_value(idx, name, OwnedIntegerSexp::try_from_slice(&ints)?)?;
                } else {
                    let reals: Vec<f64> = v.iter().map(|&x| x as f64).collect();
                    out.set_name_and_value(idx, name, OwnedRealSexp::try_from_slice(&reals)?)?;
                }
            }
            ColumnView::Bool(v) => {
                out.set_name_and_value(idx, name, OwnedLogicalSexp::try_from_slice(v)?)?;
            }
            ColumnView::Categorical { codes, levels } => {
                let mut fac = OwnedIntegerSexp::new(codes.len())?;
                for (row_idx, &c) in codes.iter().enumerate() {
                    if c < 0 || (c as usize) >= levels.len() {
                        fac.set_na(row_idx)?;
                    } else {
                        fac.set_elt(row_idx, c + 1)?;
                    }
                }
                fac.set_attrib("levels", OwnedStringSexp::try_from_slice(levels)?.into())?;
                fac.set_class(["factor"])?;
                out.set_name_and_value(idx, name, fac)?;
            }
        }
    }
    Ok(out.into())
}

fn grid_result_to_r(grid: DataGridResult, return_weights: bool) -> savvy::Result<Sexp> {
    let col_list = owned_table_to_r_list(&grid.table)?;
    if !return_weights {
        return Ok(col_list);
    }
    let mut meta = OwnedListSexp::new(6, true)?;
    meta.set_name_and_value(0, "data", col_list)?;
    match grid.weights.as_slice() {
        Some(w) => meta.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(w)?)?,
        None => meta.set_name_and_value(1, "weights", NullSexp)?,
    }
    meta.set_name_and_value(
        2,
        "weight_kind",
        OwnedStringSexp::try_from_scalar(weight_kind_label(grid.weights.kind()))?,
    )?;
    meta.set_name_and_value(
        3,
        "grid_columns",
        OwnedStringSexp::try_from_slice(&grid.grid_columns)?,
    )?;
    meta.set_name_and_value(
        4,
        "mode",
        OwnedStringSexp::try_from_scalar(grid_mode_label(grid.mode))?,
    )?;
    let kept_1based: Vec<i32> = grid
        .kept_rows
        .iter()
        .map(|&r| usize_to_i32(r.saturating_add(1)))
        .collect();
    meta.set_name_and_value(
        5,
        "kept_rows",
        OwnedIntegerSexp::try_from_slice(&kept_1based)?,
    )?;
    Ok(meta.into())
}

// ---------------------------------------------------------------------------
// Scoped Type-Preserving R Table Extraction (`S1` Fix: Bool / I64 NA Hygiene)
// ---------------------------------------------------------------------------

fn collect_referenced_columns(
    predictor: Option<&dyn DifferentiablePredictor>,
    include_formula_offsets: bool,
    extra_cols: &[&str],
) -> Option<BTreeSet<String>> {
    let model = predictor?;
    let mut referenced: IndexSet<String> = IndexSet::new();
    if let Some(formula_enc) = model.formula_encoding() {
        let pred_enc = formula_enc.predictor_only(
            model.include_iv_endog_in_predictors(),
            include_formula_offsets,
        );
        for blk in std::iter::once(&pred_enc.main).chain(pred_enc.iv_endog.as_ref()) {
            for term in &blk.terms {
                for ef in &term.factors {
                    if let Some(cat) = &ef.categorical {
                        referenced.insert(cat.var.clone());
                    } else {
                        ef.factor.referenced_vars(&mut referenced);
                    }
                }
            }
        }
        if include_formula_offsets {
            for off in &pred_enc.offsets {
                off.referenced_vars(&mut referenced);
            }
        }
    } else {
        for name in model.raw_predictor_names() {
            if name != "(Intercept)" {
                referenced.insert(name.clone());
            }
        }
    }
    let mut out: BTreeSet<String> = referenced.into_iter().collect();
    for &c in extra_cols {
        out.insert(c.to_owned());
    }
    Some(out)
}

fn extract_scoped_r_table(
    df: &ListSexp,
    referenced: Option<&BTreeSet<String>>,
    policy: MissingPolicy,
    weights: &Weights,
    offset: Option<&[f64]>,
) -> savvy::Result<(Table, Option<Vec<usize>>)> {
    if df.is_empty() {
        return Err(savvy::Error::new(
            "data table must have at least one column",
        ));
    }

    let mut expected_rows: Option<usize> = None;
    let mut seen_names: BTreeSet<&str> = BTreeSet::new();
    let mut need_listwise_preslice = false;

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
        let is_ref = referenced.is_none_or(|set| set.contains(raw_name));
        let col_len = match col_sexp.into_typed() {
            TypedSexp::Real(r) => {
                let s = r.as_slice();
                if is_ref {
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
                                if policy == MissingPolicy::Raise {
                                    return Err(savvy::Error::new(format!(
                                        "non-finite input in column `{raw_name}` at 1-based row {}: found NA_real_",
                                        row_idx + 1
                                    )));
                                }
                            }
                            RealSentinel::Nan => {
                                if policy == MissingPolicy::Raise {
                                    return Err(savvy::Error::new(format!(
                                        "non-finite input in column `{raw_name}` at 1-based row {}: found NaN",
                                        row_idx + 1
                                    )));
                                }
                            }
                        }
                    }
                }
                s.len()
            }
            TypedSexp::Integer(int_s) => {
                let raw = int_s.as_slice();
                if is_ref {
                    let is_factor = int_s
                        .get_attrib("levels")?
                        .and_then(|lv| StringSexp::try_from(lv).ok())
                        .is_some();
                    for (row_idx, &v) in raw.iter().enumerate() {
                        if is_r_na_int(v) {
                            if policy == MissingPolicy::Raise {
                                let label = if is_factor {
                                    "factor"
                                } else {
                                    "integer column"
                                };
                                return Err(savvy::Error::new(format!(
                                    "missing value in {label} `{raw_name}` at 1-based row {}: found NA",
                                    row_idx + 1
                                )));
                            }
                            if !is_factor && policy == MissingPolicy::Omit {
                                need_listwise_preslice = true;
                            }
                        }
                    }
                }
                raw.len()
            }
            TypedSexp::Logical(lgl_s) => {
                let raw = lgl_s.as_slice_raw();
                if is_ref {
                    for (row_idx, &v) in raw.iter().enumerate() {
                        if is_r_na_logical(v) {
                            if policy == MissingPolicy::Raise {
                                return Err(savvy::Error::new(format!(
                                    "missing value in logical column `{raw_name}` at 1-based row {}: found NA_logical_",
                                    row_idx + 1
                                )));
                            }
                            if policy == MissingPolicy::Omit {
                                need_listwise_preslice = true;
                            }
                        }
                    }
                }
                raw.len()
            }
            TypedSexp::String(str_s) => {
                if is_ref && policy == MissingPolicy::Raise {
                    for (row_idx, item) in str_s.iter().enumerate() {
                        if item.is_na() {
                            return Err(savvy::Error::new(format!(
                                "missing value in character column `{raw_name}` at 1-based row {}: found NA_character_",
                                row_idx + 1
                            )));
                        }
                    }
                }
                str_s.len()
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
    }

    let nrows = expected_rows.unwrap_or(0);
    if let Some(w) = weights.as_slice() {
        if w.len() != nrows {
            return Err(savvy::Error::new(format!(
                "`weights` length ({}) does not match row count ({nrows})",
                w.len()
            )));
        }
    }
    if let Some(off) = offset {
        if off.len() != nrows {
            return Err(savvy::Error::new(format!(
                "`offset` length ({}) does not match row count ({nrows})",
                off.len()
            )));
        }
    }

    let pre_kept: Option<Vec<usize>> = if need_listwise_preslice {
        let mut keep = vec![true; nrows];
        if let Some(w) = weights.as_slice() {
            for (i, &v) in w.iter().enumerate() {
                if v.is_nan() {
                    keep[i] = false;
                }
            }
        }
        if let Some(off) = offset {
            for (i, &v) in off.iter().enumerate() {
                if v.is_nan() {
                    keep[i] = false;
                }
            }
        }
        for (raw_name, col_sexp) in df.iter() {
            if !referenced.is_none_or(|set| set.contains(raw_name)) {
                continue;
            }
            match col_sexp.into_typed() {
                TypedSexp::Real(r) => {
                    for (i, &v) in r.as_slice().iter().enumerate() {
                        if v.is_nan() {
                            keep[i] = false;
                        }
                    }
                }
                TypedSexp::Integer(int_s) => {
                    for (i, &v) in int_s.as_slice().iter().enumerate() {
                        if is_r_na_int(v) {
                            keep[i] = false;
                        }
                    }
                }
                TypedSexp::Logical(lgl_s) => {
                    for (i, &v) in lgl_s.as_slice_raw().iter().enumerate() {
                        if is_r_na_logical(v) {
                            keep[i] = false;
                        }
                    }
                }
                TypedSexp::String(str_s) => {
                    for (i, s) in str_s.iter().enumerate() {
                        if s.is_na() {
                            keep[i] = false;
                        }
                    }
                }
                _ => {}
            }
        }
        let kept_idx: Vec<usize> = keep
            .into_iter()
            .enumerate()
            .filter_map(|(i, ok)| ok.then_some(i))
            .collect();
        Some(kept_idx)
    } else {
        None
    };

    let mut table = Table::new();
    for (raw_name, col_sexp) in df.iter() {
        if !referenced.is_none_or(|set| set.contains(raw_name)) {
            continue;
        }
        let col = match col_sexp.into_typed() {
            TypedSexp::Real(r) => {
                let s = r.as_slice();
                let vals: Vec<f64> = match &pre_kept {
                    Some(idx) => idx.iter().map(|&i| s[i]).collect(),
                    None => s
                        .iter()
                        .map(|&v| if v.is_nan() { f64::NAN } else { v })
                        .collect(),
                };
                OwnedColumn::F64(vals)
            }
            TypedSexp::Integer(int_s) => {
                let levels_opt = int_s
                    .get_attrib("levels")?
                    .and_then(|lv| StringSexp::try_from(lv).ok());
                let raw = int_s.as_slice();
                if let Some(levels_sexp) = levels_opt {
                    let mut levels = Vec::with_capacity(levels_sexp.len());
                    for (idx, lv) in levels_sexp.iter().enumerate() {
                        if lv.is_na() {
                            return Err(savvy::Error::new(format!(
                                "factor `{raw_name}` contains NA level label at 1-based level index {}",
                                idx + 1
                            )));
                        }
                        levels.push(lv.to_owned());
                    }
                    let n_levels = levels.len();
                    let convert_code = |row_idx: usize, v: i32| -> savvy::Result<i32> {
                        if is_r_na_int(v) {
                            Ok(-1_i32)
                        } else if v >= 1 && usize::try_from(v - 1).is_ok_and(|u| u < n_levels) {
                            Ok(v - 1)
                        } else {
                            Err(savvy::Error::new(format!(
                                "factor `{raw_name}` has out-of-range code {v} at 1-based row {} for {n_levels} level(s)",
                                row_idx + 1
                            )))
                        }
                    };
                    let codes: Vec<i32> = match &pre_kept {
                        Some(idx) => idx
                            .iter()
                            .map(|&i| convert_code(i, raw[i]))
                            .collect::<savvy::Result<Vec<_>>>()?,
                        None => raw
                            .iter()
                            .enumerate()
                            .map(|(i, &v)| convert_code(i, v))
                            .collect::<savvy::Result<Vec<_>>>()?,
                    };
                    OwnedColumn::Categorical { codes, levels }
                } else {
                    let vals: Vec<i64> = match &pre_kept {
                        Some(idx) => idx.iter().map(|&i| i64::from(raw[i])).collect(),
                        None => raw
                            .iter()
                            .map(|&v| if is_r_na_int(v) { 0_i64 } else { i64::from(v) })
                            .collect(),
                    };
                    OwnedColumn::I64(vals)
                }
            }
            TypedSexp::Logical(lgl_s) => {
                let raw = lgl_s.as_slice_raw();
                let vals: Vec<bool> = match &pre_kept {
                    Some(idx) => idx.iter().map(|&i| raw[i] != 0).collect(),
                    None => raw.iter().map(|&v| !is_r_na_logical(v) && v != 0).collect(),
                };
                OwnedColumn::Bool(vals)
            }
            TypedSexp::String(str_s) => {
                let mut unique: BTreeSet<&str> = BTreeSet::new();
                let all_items: Vec<Option<&str>> = str_s
                    .iter()
                    .map(|s| {
                        if s.is_na() {
                            None
                        } else {
                            unique.insert(s);
                            Some(s)
                        }
                    })
                    .collect();
                let levels: Vec<String> = unique.iter().map(|&s| s.to_owned()).collect();
                let code_map: BTreeMap<&str, i32> = unique
                    .into_iter()
                    .enumerate()
                    .map(|(idx, s)| (s, idx as i32))
                    .collect();
                let codes: Vec<i32> = match &pre_kept {
                    Some(idx) => idx
                        .iter()
                        .map(|&i| {
                            all_items[i]
                                .and_then(|s| code_map.get(s).copied())
                                .unwrap_or(-1)
                        })
                        .collect(),
                    None => all_items
                        .into_iter()
                        .map(|item| item.and_then(|s| code_map.get(s).copied()).unwrap_or(-1))
                        .collect(),
                };
                OwnedColumn::Categorical { codes, levels }
            }
            _ => continue,
        };
        table.insert(raw_name.to_owned(), col).map_err(so_err)?;
    }

    Ok((table, pre_kept))
}

fn slice_post_options(opts: &mut PostOptions, pre_kept: &[usize]) -> savvy::Result<()> {
    opts.weights = opts.weights.select_rows(pre_kept).map_err(so_err)?;
    if let Some(ref off) = opts.offset {
        opts.offset = Some(pre_kept.iter().map(|&i| off[i]).collect());
    }
    Ok(())
}

fn remap_post_result_rows(res: &mut PostResult, pre_kept: &[usize]) {
    for (row, name) in res.rows.iter_mut().zip(res.row_names.iter_mut()) {
        if let Some(local_id) = row.row_id {
            if let Some(&orig_id) = pre_kept.get(local_id) {
                row.row_id = Some(orig_id);
                let old_suffix = format!("[{local_id}]");
                if let Some(prefix) = name.strip_suffix(&old_suffix) {
                    *name = format!("{prefix}[{orig_id}]");
                }
            }
        }
    }
}

fn remap_grid_result_rows(grid: &mut DataGridResult, pre_kept: &[usize]) {
    for r in &mut grid.kept_rows {
        if let Some(&orig_id) = pre_kept.get(*r) {
            *r = orig_id;
        }
    }
}

// ---------------------------------------------------------------------------
// Shared PostOptions Builder
// ---------------------------------------------------------------------------

fn build_post_options(
    target: &PostTargetInner,
    scale: &str,
    missing: &str,
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
    by: Option<StringSexp>,
    conf_level: f64,
    dist: Option<&str>,
    df: Option<f64>,
    null_value: f64,
    equivalence: Option<RealSexp>,
    offset: Option<RealSexp>,
    compute_vcov: Option<bool>,
) -> savvy::Result<(PostOptions, MissingPolicy)> {
    let scale_enum = parse_scale(scale)?;
    let missing_enum = parse_missing_policy(missing)?;
    let weights_enum = extract_opt_weights(weights, weight_type, missing_enum)?;
    let by_cols = extract_clean_strings(by, "by")?.unwrap_or_default();
    let cl = validate_scalar_f64(conf_level, "conf_level")?;
    let nv = validate_scalar_f64(null_value, "null_value")?;
    let dist_enum = parse_inference_dist(dist, df, target.as_hypothesis_target().residual_df())?;
    let equiv_opt = parse_equivalence(equivalence)?;
    let offset_vec = match offset {
        None => None,
        Some(r) => Some(extract_real_vec_for_policy(&r, "offset", missing_enum)?),
    };

    let mut opts = PostOptions::new()
        .with_scale(scale_enum)
        .with_missing(missing_enum)
        .with_weights(weights_enum)
        .with_by(by_cols)
        .with_conf_level(cl)
        .with_null_value(nv);
    if let Some(d) = dist_enum {
        opts = opts.with_dist(d);
    }
    if let Some((lo, hi)) = equiv_opt {
        opts = opts.with_equivalence(lo, hi);
    }
    if let Some(off) = offset_vec {
        opts = opts.with_offset(off);
    }
    if let Some(cv) = compute_vcov {
        opts = opts.with_compute_vcov(cv);
    }
    Ok((opts, missing_enum))
}

// ---------------------------------------------------------------------------
// Typed Result Handles (`PostResultHandle`, `HypothesisResultHandle`)
// ---------------------------------------------------------------------------

#[savvy]
struct PostResultHandle {
    inner: PostResult,
}

#[savvy]
impl PostResultHandle {
    fn estimates(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.inner.estimates, &self.inner.row_names)
    }

    fn std_errors(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.inner.std_errors(), &self.inner.row_names)
    }

    fn statistics(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.statistic).collect();
        named_real_vec(&vals, &self.inner.row_names)
    }

    fn p_values(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.p_value).collect();
        named_real_vec(&vals, &self.inner.row_names)
    }

    fn conf_low(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.conf_int.lower).collect();
        named_real_vec(&vals, &self.inner.row_names)
    }

    fn conf_high(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.conf_int.upper).collect();
        named_real_vec(&vals, &self.inner.row_names)
    }

    fn confint(&self) -> savvy::Result<Sexp> {
        let cis: Vec<_> = self.inner.rows.iter().map(|r| r.conf_int).collect();
        conf_ints_to_r_matrix(&cis, Some(&self.inner.row_names))
    }

    fn row_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(&self.inner.row_names)?.into())
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        match &self.inner.vcov {
            Some(m) => mat_to_r_matrix(
                m.as_ref(),
                Some(&self.inner.row_names),
                Some(&self.inner.row_names),
            ),
            None => Ok(NullSexp.into()),
        }
    }

    fn tidy_list(&self) -> savvy::Result<Sexp> {
        let n = self.inner.rows.len();
        let has_row_id = self.inner.rows.iter().any(|r| r.row_id.is_some());
        let has_term = self.inner.rows.iter().any(|r| r.term.is_some());
        let has_contrast = self.inner.rows.iter().any(|r| r.contrast.is_some());
        let n_by = self.inner.rows.first().map_or(0, |r| r.by_values.len());
        let has_tost = self.inner.rows.iter().any(|r| r.equivalence.is_some());

        let total_cols = usize::from(has_row_id)
            + usize::from(has_term)
            + usize::from(has_contrast)
            + n_by
            + 6
            + if has_tost { 7 } else { 0 };

        let mut out = OwnedListSexp::new(total_cols, true)?;
        let mut col_idx = 0usize;

        if has_row_id {
            let ids: Vec<i32> = self
                .inner
                .rows
                .iter()
                .map(|r| usize_to_i32(r.row_id.unwrap_or(0).saturating_add(1)))
                .collect();
            out.set_name_and_value(col_idx, "row_id", OwnedIntegerSexp::try_from_slice(&ids)?)?;
            col_idx += 1;
        }
        if has_term {
            let terms: Vec<String> = self
                .inner
                .rows
                .iter()
                .map(|r| r.term.clone().unwrap_or_default())
                .collect();
            out.set_name_and_value(col_idx, "term", OwnedStringSexp::try_from_slice(&terms)?)?;
            col_idx += 1;
        }
        if has_contrast {
            let contrasts: Vec<String> = self
                .inner
                .rows
                .iter()
                .map(|r| r.contrast.clone().unwrap_or_default())
                .collect();
            out.set_name_and_value(
                col_idx,
                "contrast",
                OwnedStringSexp::try_from_slice(&contrasts)?,
            )?;
            col_idx += 1;
        }
        if let Some(first) = self.inner.rows.first() {
            for (by_idx, (col_name, _)) in first.by_values.iter().enumerate() {
                let vals: Vec<String> = self
                    .inner
                    .rows
                    .iter()
                    .map(|r| {
                        r.by_values
                            .get(by_idx)
                            .map_or_else(String::new, |(_, v)| v.clone())
                    })
                    .collect();
                out.set_name_and_value(col_idx, col_name, OwnedStringSexp::try_from_slice(&vals)?)?;
                col_idx += 1;
            }
        }

        let mut ests = Vec::with_capacity(n);
        let mut ses = Vec::with_capacity(n);
        let mut stats = Vec::with_capacity(n);
        let mut pvals = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        for r in &self.inner.rows {
            ests.push(r.estimate);
            ses.push(r.std_error);
            stats.push(r.statistic);
            pvals.push(r.p_value);
            lo.push(r.conf_int.lower);
            hi.push(r.conf_int.upper);
        }
        out.set_name_and_value(col_idx, "estimate", OwnedRealSexp::try_from_slice(&ests)?)?;
        col_idx += 1;
        out.set_name_and_value(col_idx, "std_error", OwnedRealSexp::try_from_slice(&ses)?)?;
        col_idx += 1;
        out.set_name_and_value(col_idx, "statistic", OwnedRealSexp::try_from_slice(&stats)?)?;
        col_idx += 1;
        out.set_name_and_value(col_idx, "p_value", OwnedRealSexp::try_from_slice(&pvals)?)?;
        col_idx += 1;
        out.set_name_and_value(col_idx, "conf_low", OwnedRealSexp::try_from_slice(&lo)?)?;
        col_idx += 1;
        out.set_name_and_value(col_idx, "conf_high", OwnedRealSexp::try_from_slice(&hi)?)?;
        col_idx += 1;

        if has_tost {
            let mut t_lo = Vec::with_capacity(n);
            let mut t_hi = Vec::with_capacity(n);
            let mut s_inf = Vec::with_capacity(n);
            let mut p_inf = Vec::with_capacity(n);
            let mut s_sup = Vec::with_capacity(n);
            let mut p_sup = Vec::with_capacity(n);
            let mut p_eq = Vec::with_capacity(n);
            for r in &self.inner.rows {
                if let Some(t) = r.equivalence {
                    t_lo.push(t.low);
                    t_hi.push(t.high);
                    s_inf.push(t.stat_non_inf);
                    p_inf.push(t.p_non_inf);
                    s_sup.push(t.stat_non_sup);
                    p_sup.push(t.p_non_sup);
                    p_eq.push(t.p_equiv);
                } else {
                    t_lo.push(f64::NAN);
                    t_hi.push(f64::NAN);
                    s_inf.push(f64::NAN);
                    p_inf.push(f64::NAN);
                    s_sup.push(f64::NAN);
                    p_sup.push(f64::NAN);
                    p_eq.push(f64::NAN);
                }
            }
            out.set_name_and_value(col_idx, "tost_low", OwnedRealSexp::try_from_slice(&t_lo)?)?;
            col_idx += 1;
            out.set_name_and_value(col_idx, "tost_high", OwnedRealSexp::try_from_slice(&t_hi)?)?;
            col_idx += 1;
            out.set_name_and_value(
                col_idx,
                "tost_stat_non_inf",
                OwnedRealSexp::try_from_slice(&s_inf)?,
            )?;
            col_idx += 1;
            out.set_name_and_value(
                col_idx,
                "tost_p_non_inf",
                OwnedRealSexp::try_from_slice(&p_inf)?,
            )?;
            col_idx += 1;
            out.set_name_and_value(
                col_idx,
                "tost_stat_non_sup",
                OwnedRealSexp::try_from_slice(&s_sup)?,
            )?;
            col_idx += 1;
            out.set_name_and_value(
                col_idx,
                "tost_p_non_sup",
                OwnedRealSexp::try_from_slice(&p_sup)?,
            )?;
            col_idx += 1;
            out.set_name_and_value(
                col_idx,
                "tost_p_equiv",
                OwnedRealSexp::try_from_slice(&p_eq)?,
            )?;
        }

        Ok(out.into())
    }

    fn metadata(&self) -> savvy::Result<Sexp> {
        let (dist_kind, dist_df) = dist_labels(self.inner.dist);
        let conf_level = self.inner.rows.first().map_or(0.95, |r| r.conf_int.level);
        let mut out = OwnedListSexp::new(12, true)?;
        out.set_name_and_value(
            0,
            "n_rows",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.len()))?,
        )?;
        out.set_name_and_value(
            1,
            "scale",
            OwnedStringSexp::try_from_scalar(self.inner.scale.to_string())?,
        )?;
        out.set_name_and_value(
            2,
            "variance_scope",
            OwnedStringSexp::try_from_scalar(variance_scope_label(self.inner.variance_scope))?,
        )?;
        out.set_name_and_value(
            3,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(self.inner.vcov_kind.to_string())?,
        )?;
        out.set_name_and_value(
            4,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.inner.weight_kind))?,
        )?;
        out.set_name_and_value(
            5,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_obs))?,
        )?;
        out.set_name_and_value(
            6,
            "n_active",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_active))?,
        )?;
        out.set_name_and_value(
            7,
            "has_vcov",
            OwnedLogicalSexp::try_from_scalar(self.inner.vcov.is_some())?,
        )?;
        out.set_name_and_value(
            8,
            "has_equivalence",
            OwnedLogicalSexp::try_from_scalar(
                self.inner.rows.iter().any(|r| r.equivalence.is_some()),
            )?,
        )?;
        out.set_name_and_value(9, "dist_kind", OwnedStringSexp::try_from_scalar(dist_kind)?)?;
        match dist_df {
            Some(d) => out.set_name_and_value(10, "dist_df", OwnedRealSexp::try_from_scalar(d)?)?,
            None => out.set_name_and_value(10, "dist_df", NullSexp)?,
        }
        out.set_name_and_value(
            11,
            "conf_level",
            OwnedRealSexp::try_from_scalar(conf_level)?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.to_string())?.into())
    }

    fn n_rows(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.len()))?.into())
    }
}

#[savvy]
struct HypothesisResultHandle {
    inner: HypothesisResult,
}

impl HypothesisResultHandle {
    fn expr_names(&self) -> Vec<String> {
        self.inner
            .rows
            .iter()
            .map(|r| r.expression.clone())
            .collect()
    }
}

#[savvy]
impl HypothesisResultHandle {
    fn expressions(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.expr_names())?.into())
    }

    fn estimates(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.estimate).collect();
        named_real_vec(&vals, &self.expr_names())
    }

    fn std_errors(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.std_error).collect();
        named_real_vec(&vals, &self.expr_names())
    }

    fn statistics(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.statistic).collect();
        named_real_vec(&vals, &self.expr_names())
    }

    fn p_values(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.p_value).collect();
        named_real_vec(&vals, &self.expr_names())
    }

    fn conf_low(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.conf_int.lower).collect();
        named_real_vec(&vals, &self.expr_names())
    }

    fn conf_high(&self) -> savvy::Result<Sexp> {
        let vals: Vec<f64> = self.inner.rows.iter().map(|r| r.conf_int.upper).collect();
        named_real_vec(&vals, &self.expr_names())
    }

    fn confint(&self) -> savvy::Result<Sexp> {
        let cis: Vec<_> = self.inner.rows.iter().map(|r| r.conf_int).collect();
        conf_ints_to_r_matrix(&cis, Some(&self.expr_names()))
    }

    fn joint(&self) -> savvy::Result<Sexp> {
        let j = self.inner.joint;
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "statistic", OwnedRealSexp::try_from_scalar(j.statistic)?)?;
        out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(j.p_value)?)?;
        out.set_name_and_value(2, "df_num", OwnedRealSexp::try_from_scalar(j.df_num)?)?;
        match j.df_denom {
            Some(df) => {
                out.set_name_and_value(3, "df_denom", OwnedRealSexp::try_from_scalar(df)?)?
            }
            None => out.set_name_and_value(3, "df_denom", NullSexp)?,
        }
        out.set_name_and_value(
            4,
            "is_f_test",
            OwnedLogicalSexp::try_from_scalar(j.is_f_test)?,
        )?;
        Ok(out.into())
    }

    fn jacobian(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(self.inner.jacobian.as_ref(), Some(&self.expr_names()), None)
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        let names = self.expr_names();
        mat_to_r_matrix(self.inner.vcov.as_ref(), Some(&names), Some(&names))
    }

    fn tidy_list(&self) -> savvy::Result<Sexp> {
        let n = self.inner.rows.len();
        let has_tost = self.inner.rows.iter().any(|r| r.equivalence.is_some());
        let total_cols = 7 + if has_tost { 7 } else { 0 };
        let mut out = OwnedListSexp::new(total_cols, true)?;

        let exprs = self.expr_names();
        let mut ests = Vec::with_capacity(n);
        let mut ses = Vec::with_capacity(n);
        let mut stats = Vec::with_capacity(n);
        let mut pvals = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        for r in &self.inner.rows {
            ests.push(r.estimate);
            ses.push(r.std_error);
            stats.push(r.statistic);
            pvals.push(r.p_value);
            lo.push(r.conf_int.lower);
            hi.push(r.conf_int.upper);
        }

        out.set_name_and_value(0, "expression", OwnedStringSexp::try_from_slice(&exprs)?)?;
        out.set_name_and_value(1, "estimate", OwnedRealSexp::try_from_slice(&ests)?)?;
        out.set_name_and_value(2, "std_error", OwnedRealSexp::try_from_slice(&ses)?)?;
        out.set_name_and_value(3, "statistic", OwnedRealSexp::try_from_slice(&stats)?)?;
        out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_slice(&pvals)?)?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lo)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&hi)?)?;

        if has_tost {
            let mut t_lo = Vec::with_capacity(n);
            let mut t_hi = Vec::with_capacity(n);
            let mut s_inf = Vec::with_capacity(n);
            let mut p_inf = Vec::with_capacity(n);
            let mut s_sup = Vec::with_capacity(n);
            let mut p_sup = Vec::with_capacity(n);
            let mut p_eq = Vec::with_capacity(n);
            for r in &self.inner.rows {
                if let Some(t) = r.equivalence {
                    t_lo.push(t.low);
                    t_hi.push(t.high);
                    s_inf.push(t.stat_non_inf);
                    p_inf.push(t.p_non_inf);
                    s_sup.push(t.stat_non_sup);
                    p_sup.push(t.p_non_sup);
                    p_eq.push(t.p_equiv);
                } else {
                    t_lo.push(f64::NAN);
                    t_hi.push(f64::NAN);
                    s_inf.push(f64::NAN);
                    p_inf.push(f64::NAN);
                    s_sup.push(f64::NAN);
                    p_sup.push(f64::NAN);
                    p_eq.push(f64::NAN);
                }
            }
            out.set_name_and_value(7, "tost_low", OwnedRealSexp::try_from_slice(&t_lo)?)?;
            out.set_name_and_value(8, "tost_high", OwnedRealSexp::try_from_slice(&t_hi)?)?;
            out.set_name_and_value(
                9,
                "tost_stat_non_inf",
                OwnedRealSexp::try_from_slice(&s_inf)?,
            )?;
            out.set_name_and_value(10, "tost_p_non_inf", OwnedRealSexp::try_from_slice(&p_inf)?)?;
            out.set_name_and_value(
                11,
                "tost_stat_non_sup",
                OwnedRealSexp::try_from_slice(&s_sup)?,
            )?;
            out.set_name_and_value(12, "tost_p_non_sup", OwnedRealSexp::try_from_slice(&p_sup)?)?;
            out.set_name_and_value(13, "tost_p_equiv", OwnedRealSexp::try_from_slice(&p_eq)?)?;
        }

        Ok(out.into())
    }

    fn metadata(&self) -> savvy::Result<Sexp> {
        let (dist_kind, dist_df) = dist_labels(self.inner.dist);
        let conf_level = self.inner.rows.first().map_or(0.95, |r| r.conf_int.level);
        let mut out = OwnedListSexp::new(7, true)?;
        out.set_name_and_value(
            0,
            "n_constraints",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rows.len()))?,
        )?;
        out.set_name_and_value(
            1,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar(self.inner.vcov_kind.to_string())?,
        )?;
        out.set_name_and_value(
            2,
            "weight_kind",
            OwnedStringSexp::try_from_scalar(weight_kind_label(self.inner.weight_kind))?,
        )?;
        out.set_name_and_value(3, "dist_kind", OwnedStringSexp::try_from_scalar(dist_kind)?)?;
        match dist_df {
            Some(d) => out.set_name_and_value(4, "dist_df", OwnedRealSexp::try_from_scalar(d)?)?,
            None => out.set_name_and_value(4, "dist_df", NullSexp)?,
        }
        out.set_name_and_value(
            5,
            "has_equivalence",
            OwnedLogicalSexp::try_from_scalar(
                self.inner.rows.iter().any(|r| r.equivalence.is_some()),
            )?,
        )?;
        out.set_name_and_value(6, "conf_level", OwnedRealSexp::try_from_scalar(conf_level)?)?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.to_string())?.into())
    }

    fn n_rows(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.rows.len()))?.into())
    }
}

// ---------------------------------------------------------------------------
// PostTargetHandle (`savvy` Polymorphic Entry Point)
// ---------------------------------------------------------------------------

#[savvy]
struct PostTargetHandle {
    inner: PostTargetInner,
}

#[savvy]
impl PostTargetHandle {
    fn from_ols(
        handle: &OlsHandle,
        vcov: Option<&str>,
        hac_kernel: Option<&str>,
        lags: Option<i32>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        small_sample_correction: Option<bool>,
        clip_psd: Option<bool>,
        x_mat: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let fit = match vcov {
            Some(vt) => handle.fit_with_vcov(
                vt,
                hac_kernel,
                lags,
                cluster,
                time_ids,
                small_sample_correction,
                clip_psd,
                x_mat,
            )?,
            None => handle.fit_ref().clone(),
        };
        Ok(Self {
            inner: PostTargetInner::Linear(Box::new(fit)),
        })
    }

    fn from_glm(handle: &GlmHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: PostTargetInner::Glm(Box::new(handle.fit_ref().clone())),
        })
    }

    fn from_feols(
        handle: &FeolsHandle,
        vcov: Option<&str>,
        hac_kernel: Option<&str>,
        small_sample_correction: Option<bool>,
        clip_psd: Option<bool>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let fit = match vcov {
            Some(vt) => handle.fit_with_vcov(
                vt,
                hac_kernel.unwrap_or("bartlett"),
                small_sample_correction.unwrap_or(true),
                clip_psd.unwrap_or(true),
                cluster,
                time_ids,
                lags,
            )?,
            None => handle.fit_ref().clone(),
        };
        Ok(Self {
            inner: PostTargetInner::FeOls(Box::new(fit)),
        })
    }

    fn from_feglm(
        handle: &FeGlmHandle,
        vcov: Option<&str>,
        hac_kernel: Option<&str>,
        small_sample_correction: Option<bool>,
        clip_psd: Option<bool>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let fit = match vcov {
            Some(vt) => handle.fit_with_vcov(
                vt,
                hac_kernel.unwrap_or("bartlett"),
                small_sample_correction.unwrap_or(true),
                clip_psd.unwrap_or(true),
                cluster,
                time_ids,
                lags,
            )?,
            None => handle.fit_ref().clone(),
        };
        Ok(Self {
            inner: PostTargetInner::FeGlm(Box::new(fit)),
        })
    }

    fn from_fenegbin(
        handle: &FeNegBinHandle,
        vcov: Option<&str>,
        hac_kernel: Option<&str>,
        small_sample_correction: Option<bool>,
        clip_psd: Option<bool>,
        cluster: Option<Sexp>,
        time_ids: Option<Sexp>,
        lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let fit = match vcov {
            Some(vt) => handle.fit_with_vcov(
                vt,
                hac_kernel.unwrap_or("bartlett"),
                small_sample_correction.unwrap_or(true),
                clip_psd.unwrap_or(true),
                cluster,
                time_ids,
                lags,
            )?,
            None => handle.fit_ref().clone(),
        };
        Ok(Self {
            inner: PostTargetInner::FeNegBin(Box::new(fit)),
        })
    }

    fn from_iv(handle: &IvHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: PostTargetInner::Iv(Box::new(handle.fit_ref().clone())),
        })
    }

    fn from_cox(handle: &CoxPhHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: PostTargetInner::CoxPh(Box::new(handle.fit_ref().clone())),
        })
    }

    fn from_aft(handle: &AftHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: PostTargetInner::Aft(Box::new(handle.fit_ref().clone())),
        })
    }

    fn from_post(handle: &PostResultHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: PostTargetInner::Post(Box::new(handle.inner.clone())),
        })
    }

    fn predictions(
        &self,
        newdata: ListSexp,
        scale: &str,
        missing: &str,
        conf_level: f64,
        null_value: f64,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        dist: Option<&str>,
        df: Option<f64>,
        equivalence: Option<RealSexp>,
        offset: Option<RealSexp>,
        compute_vcov: Option<bool>,
    ) -> savvy::Result<PostResultHandle> {
        let predictor = self.inner.as_predictor()?;
        let (mut opts, policy) = build_post_options(
            &self.inner,
            scale,
            missing,
            weights,
            weight_type,
            None,
            conf_level,
            dist,
            df,
            null_value,
            equivalence,
            offset,
            compute_vcov,
        )?;
        let referenced = collect_referenced_columns(Some(predictor), opts.offset.is_none(), &[]);
        let (table, pre_kept) = extract_scoped_r_table(
            &newdata,
            referenced.as_ref(),
            policy,
            &opts.weights,
            opts.offset.as_deref(),
        )?;
        if let Some(ref kept) = pre_kept {
            slice_post_options(&mut opts, kept)?;
        }
        let view = table.as_view();
        let mut res = core_predictions(predictor, &view, &opts).map_err(so_err)?;
        if let Some(ref kept) = pre_kept {
            remap_post_result_rows(&mut res, kept);
        }
        Ok(PostResultHandle { inner: res })
    }

    fn avg_predictions(
        &self,
        newdata: ListSexp,
        scale: &str,
        missing: &str,
        conf_level: f64,
        null_value: f64,
        by: Option<StringSexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        dist: Option<&str>,
        df: Option<f64>,
        equivalence: Option<RealSexp>,
        offset: Option<RealSexp>,
    ) -> savvy::Result<PostResultHandle> {
        let predictor = self.inner.as_predictor()?;
        let (mut opts, policy) = build_post_options(
            &self.inner,
            scale,
            missing,
            weights,
            weight_type,
            by,
            conf_level,
            dist,
            df,
            null_value,
            equivalence,
            offset,
            None,
        )?;
        let extra: Vec<&str> = opts.by.iter().map(String::as_str).collect();
        let referenced = collect_referenced_columns(Some(predictor), opts.offset.is_none(), &extra);
        let (table, pre_kept) = extract_scoped_r_table(
            &newdata,
            referenced.as_ref(),
            policy,
            &opts.weights,
            opts.offset.as_deref(),
        )?;
        if let Some(ref kept) = pre_kept {
            slice_post_options(&mut opts, kept)?;
        }
        let view = table.as_view();
        let res = core_avg_predictions(predictor, &view, &opts).map_err(so_err)?;
        Ok(PostResultHandle { inner: res })
    }

    fn comparisons(
        &self,
        newdata: ListSexp,
        variable: &str,
        contrast: &str,
        scale: &str,
        missing: &str,
        conf_level: f64,
        null_value: f64,
        shift: Option<Sexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        dist: Option<&str>,
        df: Option<f64>,
        equivalence: Option<RealSexp>,
        offset: Option<RealSexp>,
        compute_vcov: Option<bool>,
    ) -> savvy::Result<PostResultHandle> {
        let predictor = self.inner.as_predictor()?;
        let (mut opts, policy) = build_post_options(
            &self.inner,
            scale,
            missing,
            weights,
            weight_type,
            None,
            conf_level,
            dist,
            df,
            null_value,
            equivalence,
            offset,
            compute_vcov,
        )?;
        let referenced =
            collect_referenced_columns(Some(predictor), opts.offset.is_none(), &[variable]);
        let (table, pre_kept) = extract_scoped_r_table(
            &newdata,
            referenced.as_ref(),
            policy,
            &opts.weights,
            opts.offset.as_deref(),
        )?;
        if let Some(ref kept) = pre_kept {
            slice_post_options(&mut opts, kept)?;
        }
        let view = table.as_view();
        let shift_enum = parse_shift(predictor, shift, &view, variable)?;
        let contrast_enum = parse_contrast_kind(contrast)?;
        let mut res = core_comparisons(
            predictor,
            &view,
            variable,
            &shift_enum,
            &contrast_enum,
            &opts,
        )
        .map_err(so_err)?;
        if let Some(ref kept) = pre_kept {
            remap_post_result_rows(&mut res, kept);
        }
        Ok(PostResultHandle { inner: res })
    }

    fn avg_comparisons(
        &self,
        newdata: ListSexp,
        variable: &str,
        contrast: &str,
        scale: &str,
        missing: &str,
        conf_level: f64,
        null_value: f64,
        shift: Option<Sexp>,
        by: Option<StringSexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        dist: Option<&str>,
        df: Option<f64>,
        equivalence: Option<RealSexp>,
        offset: Option<RealSexp>,
    ) -> savvy::Result<PostResultHandle> {
        let predictor = self.inner.as_predictor()?;
        let (mut opts, policy) = build_post_options(
            &self.inner,
            scale,
            missing,
            weights,
            weight_type,
            by,
            conf_level,
            dist,
            df,
            null_value,
            equivalence,
            offset,
            None,
        )?;
        let mut extra: Vec<&str> = opts.by.iter().map(String::as_str).collect();
        extra.push(variable);
        let referenced = collect_referenced_columns(Some(predictor), opts.offset.is_none(), &extra);
        let (table, pre_kept) = extract_scoped_r_table(
            &newdata,
            referenced.as_ref(),
            policy,
            &opts.weights,
            opts.offset.as_deref(),
        )?;
        if let Some(ref kept) = pre_kept {
            slice_post_options(&mut opts, kept)?;
        }
        let view = table.as_view();
        let shift_enum = parse_shift(predictor, shift, &view, variable)?;
        let contrast_enum = parse_contrast_kind(contrast)?;
        let res = core_avg_comparisons(
            predictor,
            &view,
            variable,
            &shift_enum,
            &contrast_enum,
            &opts,
        )
        .map_err(so_err)?;
        Ok(PostResultHandle { inner: res })
    }

    fn slopes(
        &self,
        newdata: ListSexp,
        variable: &str,
        kind: &str,
        scale: &str,
        missing: &str,
        conf_level: f64,
        null_value: f64,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        dist: Option<&str>,
        df: Option<f64>,
        equivalence: Option<RealSexp>,
        offset: Option<RealSexp>,
        compute_vcov: Option<bool>,
    ) -> savvy::Result<PostResultHandle> {
        let predictor = self.inner.as_predictor()?;
        let kind_enum = parse_slope_kind(kind)?;
        let (mut opts, policy) = build_post_options(
            &self.inner,
            scale,
            missing,
            weights,
            weight_type,
            None,
            conf_level,
            dist,
            df,
            null_value,
            equivalence,
            offset,
            compute_vcov,
        )?;
        let referenced =
            collect_referenced_columns(Some(predictor), opts.offset.is_none(), &[variable]);
        let (table, pre_kept) = extract_scoped_r_table(
            &newdata,
            referenced.as_ref(),
            policy,
            &opts.weights,
            opts.offset.as_deref(),
        )?;
        if let Some(ref kept) = pre_kept {
            slice_post_options(&mut opts, kept)?;
        }
        let view = table.as_view();
        let mut res = core_slopes(predictor, &view, variable, kind_enum, &opts).map_err(so_err)?;
        if let Some(ref kept) = pre_kept {
            remap_post_result_rows(&mut res, kept);
        }
        Ok(PostResultHandle { inner: res })
    }

    fn avg_slopes(
        &self,
        newdata: ListSexp,
        variable: &str,
        kind: &str,
        scale: &str,
        missing: &str,
        conf_level: f64,
        null_value: f64,
        by: Option<StringSexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        dist: Option<&str>,
        df: Option<f64>,
        equivalence: Option<RealSexp>,
        offset: Option<RealSexp>,
    ) -> savvy::Result<PostResultHandle> {
        let predictor = self.inner.as_predictor()?;
        let kind_enum = parse_slope_kind(kind)?;
        let (mut opts, policy) = build_post_options(
            &self.inner,
            scale,
            missing,
            weights,
            weight_type,
            by,
            conf_level,
            dist,
            df,
            null_value,
            equivalence,
            offset,
            None,
        )?;
        let mut extra: Vec<&str> = opts.by.iter().map(String::as_str).collect();
        extra.push(variable);
        let referenced = collect_referenced_columns(Some(predictor), opts.offset.is_none(), &extra);
        let (table, pre_kept) = extract_scoped_r_table(
            &newdata,
            referenced.as_ref(),
            policy,
            &opts.weights,
            opts.offset.as_deref(),
        )?;
        if let Some(ref kept) = pre_kept {
            slice_post_options(&mut opts, kept)?;
        }
        let view = table.as_view();
        let res = core_avg_slopes(predictor, &view, variable, kind_enum, &opts).map_err(so_err)?;
        Ok(PostResultHandle { inner: res })
    }

    fn hypotheses(
        &self,
        expressions: StringSexp,
        conf_level: f64,
        dist: Option<&str>,
        df: Option<f64>,
        equivalence: Option<RealSexp>,
    ) -> savvy::Result<HypothesisResultHandle> {
        let expr_strings =
            extract_clean_strings(Some(expressions), "expressions")?.unwrap_or_default();
        let cl = validate_scalar_f64(conf_level, "conf_level")?;
        let target = self.inner.as_hypothesis_target();
        let dist_enum = parse_inference_dist(dist, df, target.residual_df())?;
        let equiv_opt = parse_equivalence(equivalence)?;

        let mut opts = HypothesisOptions::new().with_conf_level(cl);
        if let Some(d) = dist_enum {
            opts = opts.with_dist(d);
        }
        if let Some((lo, hi)) = equiv_opt {
            opts = opts.with_equivalence(lo, hi);
        }

        let expr_refs: Vec<&str> = expr_strings.iter().map(String::as_str).collect();
        let res = core_hypotheses(target, &expr_refs, &opts).map_err(so_err)?;
        Ok(HypothesisResultHandle { inner: res })
    }

    fn datagrid(
        &self,
        data: ListSexp,
        mode: &str,
        missing: &str,
        return_weights: bool,
        overrides: Option<ListSexp>,
        weights: Option<RealSexp>,
        weight_type: Option<&str>,
        categorical_columns: Option<StringSexp>,
    ) -> savvy::Result<Sexp> {
        let predictor = self.inner.as_predictor()?;
        let mode_enum = parse_grid_mode(mode)?;
        let missing_enum = parse_missing_policy(missing)?;
        let weights_enum = extract_opt_weights(weights, weight_type, missing_enum)?;
        let ov_map = extract_grid_overrides(overrides)?;
        let cats = extract_clean_strings(categorical_columns, "categorical_columns")?;

        let mut opts = DataGridOptions::new()
            .with_mode(mode_enum)
            .with_missing(missing_enum)
            .with_weights(weights_enum);
        if let Some(c) = cats {
            opts = opts.with_categorical_columns(c);
        }

        let extra: Vec<&str> = ov_map.keys().map(String::as_str).collect();
        let referenced = collect_referenced_columns(Some(predictor), true, &extra);
        let (table, pre_kept) = extract_scoped_r_table(
            &data,
            referenced.as_ref(),
            missing_enum,
            &opts.weights,
            None,
        )?;
        if let Some(ref kept) = pre_kept {
            opts.weights = opts.weights.select_rows(kept).map_err(so_err)?;
        }
        let view = table.as_view();
        let mut grid = core_datagrid_for_model(predictor, &view, &ov_map, &opts).map_err(so_err)?;
        if let Some(ref kept) = pre_kept {
            remap_grid_result_rows(&mut grid, kept);
        }
        grid_result_to_r(grid, return_weights)
    }
}

#[savvy]
fn rs_post_datagrid(
    data: ListSexp,
    mode: &str,
    missing: &str,
    return_weights: bool,
    overrides: Option<ListSexp>,
    weights: Option<RealSexp>,
    weight_type: Option<&str>,
    categorical_columns: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let mode_enum = parse_grid_mode(mode)?;
    let missing_enum = parse_missing_policy(missing)?;
    let weights_enum = extract_opt_weights(weights, weight_type, missing_enum)?;
    let ov_map = extract_grid_overrides(overrides)?;
    let cats = extract_clean_strings(categorical_columns, "categorical_columns")?;

    let mut opts = DataGridOptions::new()
        .with_mode(mode_enum)
        .with_missing(missing_enum)
        .with_weights(weights_enum);
    if let Some(c) = cats {
        opts = opts.with_categorical_columns(c);
    }

    let (table, pre_kept) = extract_scoped_r_table(&data, None, missing_enum, &opts.weights, None)?;
    if let Some(ref kept) = pre_kept {
        opts.weights = opts.weights.select_rows(kept).map_err(so_err)?;
    }
    let view = table.as_view();
    let mut grid = core_datagrid(&view, &ov_map, &opts).map_err(so_err)?;
    if let Some(ref kept) = pre_kept {
        remap_grid_result_rows(&mut grid, kept);
    }
    grid_result_to_r(grid, return_weights)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_post_enums_valid_and_invalid() {
        assert_eq!(parse_scale("response").ok(), Some(PredictScale::Response));
        assert_eq!(parse_scale("link").ok(), Some(PredictScale::Link));
        assert!(parse_scale("invalid").is_err());

        assert_eq!(parse_slope_kind("dydx").ok(), Some(SlopeKind::DyDx));
        assert_eq!(parse_slope_kind("eyex").ok(), Some(SlopeKind::EyEx));
        assert_eq!(parse_slope_kind("eydx").ok(), Some(SlopeKind::EyDx));
        assert_eq!(parse_slope_kind("dyex").ok(), Some(SlopeKind::DyEx));
        assert!(parse_slope_kind("bogus").is_err());

        assert_eq!(
            parse_grid_mode("mean_or_mode").ok(),
            Some(GridMode::MeanOrMode)
        );
        assert_eq!(parse_grid_mode("balanced").ok(), Some(GridMode::Balanced));
        assert_eq!(
            parse_grid_mode("counterfactual").ok(),
            Some(GridMode::Counterfactual)
        );
        assert!(parse_grid_mode("bogus").is_err());

        assert_eq!(
            variance_scope_label(VarianceScope::Conditional),
            "conditional"
        );
        assert_eq!(
            variance_scope_label(VarianceScope::Unconditional),
            "unconditional"
        );
    }

    #[test]
    fn parse_contrast_builtin_and_custom_dual_expr() {
        for kw in [
            "difference",
            "ratio",
            "ratio_avg",
            "ln_ratio",
            "ln_ratio_avg",
            "lift",
            "lift_avg",
            "odds_ratio",
            "odds_ratio_avg",
            "ln_odds_ratio",
            "ln_odds_ratio_avg",
        ] {
            assert!(parse_contrast_kind(kw).is_ok(), "failed on {kw}");
        }
        assert!(parse_contrast_kind("bogus_contrast").is_err());

        let custom = parse_contrast_kind("custom: (p1 - p0) / (p0 + 1)").ok();
        assert!(matches!(custom, Some(ContrastKind::Custom(_))));
        if let Some(ContrastKind::Custom(f)) = custom {
            let out = f(Dual::new(3.0, 1.0), Dual::constant(1.0))
                .ok()
                .unwrap_or_else(|| Dual::constant(0.0));
            assert!((out.val - 1.0).abs() < 1e-12);
            assert!((out.deriv - 0.5).abs() < 1e-12);
        }
    }

    #[test]
    fn parse_inference_dist_validates_df_and_conflicts() {
        assert_eq!(
            parse_inference_dist(Some("normal"), None, Some(10.0)).ok(),
            Some(Some(InferenceDist::Normal))
        );
        assert!(parse_inference_dist(Some("normal"), Some(10.0), None).is_err());
        assert_eq!(
            parse_inference_dist(Some("student_t"), None, Some(12.0)).ok(),
            Some(Some(InferenceDist::StudentT(12.0)))
        );
        assert!(parse_inference_dist(Some("student_t"), None, None).is_err());
        assert!(parse_inference_dist(Some("student_t"), Some(-1.0), None).is_err());
        assert!(parse_inference_dist(Some("student_t"), Some(f64::NAN), None).is_err());
        assert!(parse_inference_dist(Some("student_t"), Some(f64::INFINITY), None).is_err());
    }
}
