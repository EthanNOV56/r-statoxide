//! Multi-model publication tables (`so_etable`) delegating directly to
//! `so_core::table::{ModelColumn, ModelTable, etable}` via `savvy`.

#![forbid(unsafe_code)]
#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with etable rendering options"
)]

use savvy::{savvy, NotAvailableValue, OwnedStringSexp, Sexp, StringSexp};
use so_core::table::{
    etable as core_etable, FixedEffectsDisplay, InterceptPosition, ModelColumn, StarPreset,
    TableFormat, TabularFit, UncertaintyDisplay,
};
use so_core::{CoefficientRow, VcovKind};
use so_survival::{AftFamily, AftFit, CoxPhFit};

use crate::convert::so_err;
use crate::modules::panel::{FeGlmHandle, FeNegBinHandle, FeolsHandle, IvHandle};
use crate::modules::reg::{GlmHandle, OlsHandle};
use crate::modules::survival::{AftHandle, CoxPhHandle};
use crate::na_bridge::validate_nonneg_usize;

pub(crate) fn parse_table_format(name: &str) -> savvy::Result<TableFormat> {
    match name.to_ascii_lowercase().as_str() {
        "console" | "text" | "plain" => Ok(TableFormat::Console),
        "markdown" | "md" | "gfm" => Ok(TableFormat::Markdown),
        "latex" | "tex" => Ok(TableFormat::Latex),
        "html" => Ok(TableFormat::Html),
        "typst" | "typ" => Ok(TableFormat::Typst),
        other => Err(savvy::Error::new(format!(
            "invalid table format `{other}` (expected 'console', 'markdown', 'latex', 'html', or 'typst')"
        ))),
    }
}

fn parse_star_preset(name: &str) -> savvy::Result<StarPreset> {
    match name.to_ascii_lowercase().as_str() {
        "default" | "r" | "r_stats" | "rstats" => Ok(StarPreset::RStats),
        "econ" | "econometrics" | "fixest" | "stata" => Ok(StarPreset::Econometrics),
        "none" | "off" | "false" => Ok(StarPreset::None),
        other => Err(savvy::Error::new(format!(
            "invalid stars preset `{other}` (expected 'default', 'econ', or 'none')"
        ))),
    }
}

fn parse_uncertainty_display(name: &str) -> savvy::Result<UncertaintyDisplay> {
    match name.to_ascii_lowercase().as_str() {
        "se" | "std_error" | "std_errors" | "stderr" => Ok(UncertaintyDisplay::StdError),
        "t" | "z" | "stat" | "statistic" | "tstat" => Ok(UncertaintyDisplay::Statistic),
        "ci" | "conf_int" | "confint" => Ok(UncertaintyDisplay::ConfInt),
        "p" | "p_value" | "pvalue" | "pval" => Ok(UncertaintyDisplay::PValue),
        other => Err(savvy::Error::new(format!(
            "invalid uncertainty display `{other}` (expected 'se', 't', 'ci', or 'p')"
        ))),
    }
}

fn parse_intercept_position(name: &str) -> savvy::Result<InterceptPosition> {
    match name.to_ascii_lowercase().as_str() {
        "first" | "top" => Ok(InterceptPosition::First),
        "last" | "bottom" => Ok(InterceptPosition::Last),
        "as_seen" | "as-seen" | "preserve" => Ok(InterceptPosition::AsSeen),
        other => Err(savvy::Error::new(format!(
            "invalid intercept_pos `{other}` (expected 'first', 'last', or 'as_seen')"
        ))),
    }
}

fn parse_fe_display(name: &str) -> savvy::Result<(FixedEffectsDisplay, bool)> {
    match name.to_ascii_lowercase().as_str() {
        "checkmark" | "check" | "yes_no" | "yesno" => Ok((FixedEffectsDisplay::Check, false)),
        "count" | "groups" | "n_groups" => Ok((FixedEffectsDisplay::Count, false)),
        "none" | "hide" | "off" => Ok((FixedEffectsDisplay::Check, true)),
        other => Err(savvy::Error::new(format!(
            "invalid fe_display `{other}` (expected 'checkmark', 'count', or 'none')"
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

fn cox_to_model_column(fit: &CoxPhFit) -> ModelColumn {
    let coefficients: Vec<CoefficientRow> = fit
        .col_names
        .iter()
        .enumerate()
        .map(|(j, name)| CoefficientRow {
            name: name.clone(),
            estimate: fit.coefficients[j],
            std_error: fit.std_errors[j],
            statistic: fit.z_values[j],
            p_value: fit.p_values[j],
            conf_int: fit.conf_int[j],
        })
        .collect();
    let vcov_kind = if fit.robust {
        VcovKind::HC0
    } else {
        VcovKind::Homoskedastic
    };
    let extra_gof_metrics = if fit.concordance.is_finite() {
        vec![("Concordance".to_owned(), fit.concordance)]
    } else {
        Vec::new()
    };
    ModelColumn {
        label: "Cox PH".to_owned(),
        outcome_name: None,
        coefficients,
        vcov_kind,
        diagnostics: fit.diagnostics(),
        absorbed_fixed_effects: Vec::new(),
        extra_gof_metrics,
    }
}

fn aft_family_label(family: &AftFamily) -> &'static str {
    match family {
        AftFamily::Weibull => "AFT (Weibull)",
        AftFamily::Exponential => "AFT (Exponential)",
        AftFamily::LogNormal => "AFT (LogNormal)",
        AftFamily::LogLogistic => "AFT (LogLogistic)",
        AftFamily::GeneralizedGamma => "AFT (GenGamma)",
        AftFamily::PiecewiseExponential { .. } => "AFT (PiecewiseExp)",
    }
}

fn aft_to_model_column(fit: &AftFit) -> ModelColumn {
    let coefficients: Vec<CoefficientRow> = fit
        .param_names
        .iter()
        .enumerate()
        .map(|(j, name)| CoefficientRow {
            name: name.clone(),
            estimate: fit.params[j],
            std_error: fit.std_errors[j],
            statistic: fit.z_values[j],
            p_value: fit.p_values[j],
            conf_int: fit.conf_int[j],
        })
        .collect();
    let vcov_kind = if fit.robust {
        VcovKind::HC0
    } else {
        VcovKind::Homoskedastic
    };
    ModelColumn {
        label: aft_family_label(&fit.family).to_owned(),
        outcome_name: None,
        coefficients,
        vcov_kind,
        diagnostics: fit.diagnostics(),
        absorbed_fixed_effects: Vec::new(),
        extra_gof_metrics: Vec::new(),
    }
}

#[savvy]
struct ModelTableHandle {
    columns: Vec<ModelColumn>,
}

#[savvy]
impl ModelTableHandle {
    fn new() -> savvy::Result<Self> {
        Ok(Self {
            columns: Vec::new(),
        })
    }

    fn push_ols(&mut self, handle: &OlsHandle) -> savvy::Result<()> {
        self.columns.push(ModelColumn::from_fit(handle.fit_ref()));
        Ok(())
    }

    fn push_glm(&mut self, handle: &GlmHandle) -> savvy::Result<()> {
        self.columns.push(ModelColumn::from_fit(handle.fit_ref()));
        Ok(())
    }

    fn push_feols(&mut self, handle: &FeolsHandle) -> savvy::Result<()> {
        self.columns.push(ModelColumn::from_fit(handle.fit_ref()));
        Ok(())
    }

    fn push_feglm(&mut self, handle: &FeGlmHandle) -> savvy::Result<()> {
        self.columns.push(ModelColumn::from_fit(handle.fit_ref()));
        Ok(())
    }

    fn push_fenegbin(&mut self, handle: &FeNegBinHandle) -> savvy::Result<()> {
        self.columns.push(ModelColumn::from_fit(handle.fit_ref()));
        Ok(())
    }

    fn push_iv(&mut self, handle: &IvHandle) -> savvy::Result<()> {
        self.columns.push(ModelColumn::from_fit(handle.fit_ref()));
        Ok(())
    }

    fn push_cox(&mut self, handle: &CoxPhHandle) -> savvy::Result<()> {
        self.columns.push(cox_to_model_column(handle.fit_ref()));
        Ok(())
    }

    fn push_aft(&mut self, handle: &AftHandle) -> savvy::Result<()> {
        self.columns.push(aft_to_model_column(handle.fit_ref()));
        Ok(())
    }

    fn render(
        &self,
        fmt: &str,
        stars: &str,
        uncertainty: &str,
        digits: i32,
        intercept_pos: &str,
        fe_display: &str,
        names: Option<StringSexp>,
        title: Option<&str>,
        keep: Option<StringSexp>,
        drop: Option<StringSexp>,
        rename_keys: Option<StringSexp>,
        rename_vals: Option<StringSexp>,
        notes: Option<StringSexp>,
    ) -> savvy::Result<Sexp> {
        let table_fmt = parse_table_format(fmt)?;
        let star_preset = parse_star_preset(stars)?;
        let unc_display = parse_uncertainty_display(uncertainty)?;
        let digits_val = validate_nonneg_usize(digits, "digits")?;
        let intercept_position = parse_intercept_position(intercept_pos)?;
        let (fe_style, hide_fe) = parse_fe_display(fe_display)?;

        let names_vec = extract_clean_strings(names, "names")?;
        let keep_vec = extract_clean_strings(keep, "keep")?;
        let drop_vec = extract_clean_strings(drop, "drop")?;
        let rename_k = extract_clean_strings(rename_keys, "rename")?;
        let rename_v = extract_clean_strings(rename_vals, "rename")?;
        let notes_vec = extract_clean_strings(notes, "notes")?;

        let rename_pairs: Vec<(String, String)> = match (rename_k, rename_v) {
            (Some(ks), Some(vs)) => {
                if ks.len() != vs.len() {
                    return Err(savvy::Error::new(format!(
                        "`rename` keys length ({}) does not match values length ({})",
                        ks.len(),
                        vs.len()
                    )));
                }
                ks.into_iter().zip(vs).collect()
            }
            (None, None) => Vec::new(),
            _ => {
                return Err(savvy::Error::new(
                    "`rename` requires both keys and values when specified",
                ));
            }
        };

        let mut cols = self.columns.clone();
        if hide_fe {
            for col in &mut cols {
                col.absorbed_fixed_effects.clear();
            }
        }
        let col_refs: Vec<&dyn TabularFit> = cols.iter().map(|c| c as &dyn TabularFit).collect();
        let mut table = core_etable(&col_refs).map_err(so_err)?;
        table = table
            .with_digits(digits_val)
            .map_err(so_err)?
            .with_stars(star_preset)
            .with_uncertainty(unc_display)
            .with_intercept_position(intercept_position)
            .with_fe_display(fe_style);

        if let Some(ref model_names) = names_vec {
            let refs: Vec<&str> = model_names.iter().map(String::as_str).collect();
            table = table.with_model_names(&refs).map_err(so_err)?;
        }
        if let Some(t) = title {
            table = table.with_title(t);
        }
        if let Some(k) = keep_vec {
            table = table.with_keep(k);
        }
        if let Some(d) = drop_vec {
            table = table.with_drop(d);
        }
        if !rename_pairs.is_empty() {
            table = table.with_rename(rename_pairs);
        }
        if let Some(ns) = notes_vec {
            for note in ns {
                table = table.with_note(note);
            }
        }

        Ok(OwnedStringSexp::try_from_scalar(table.render(table_fmt))?.into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_etable_options_valid_and_invalid() {
        assert_eq!(
            parse_table_format("console").ok(),
            Some(TableFormat::Console)
        );
        assert_eq!(
            parse_table_format("markdown").ok(),
            Some(TableFormat::Markdown)
        );
        assert_eq!(parse_table_format("latex").ok(), Some(TableFormat::Latex));
        assert_eq!(parse_table_format("html").ok(), Some(TableFormat::Html));
        assert_eq!(parse_table_format("typst").ok(), Some(TableFormat::Typst));
        assert!(parse_table_format("docx").is_err());

        assert_eq!(parse_star_preset("default").ok(), Some(StarPreset::RStats));
        assert_eq!(
            parse_star_preset("econ").ok(),
            Some(StarPreset::Econometrics)
        );
        assert_eq!(parse_star_preset("none").ok(), Some(StarPreset::None));
        assert!(parse_star_preset("bogus").is_err());

        assert_eq!(
            parse_uncertainty_display("se").ok(),
            Some(UncertaintyDisplay::StdError)
        );
        assert_eq!(
            parse_uncertainty_display("t").ok(),
            Some(UncertaintyDisplay::Statistic)
        );
        assert_eq!(
            parse_uncertainty_display("ci").ok(),
            Some(UncertaintyDisplay::ConfInt)
        );
        assert_eq!(
            parse_uncertainty_display("p").ok(),
            Some(UncertaintyDisplay::PValue)
        );
        assert!(parse_uncertainty_display("bogus").is_err());

        assert_eq!(
            parse_intercept_position("first").ok(),
            Some(InterceptPosition::First)
        );
        assert_eq!(
            parse_intercept_position("last").ok(),
            Some(InterceptPosition::Last)
        );
        assert_eq!(
            parse_intercept_position("as_seen").ok(),
            Some(InterceptPosition::AsSeen)
        );
        assert!(parse_intercept_position("middle").is_err());

        assert_eq!(
            parse_fe_display("checkmark").ok(),
            Some((FixedEffectsDisplay::Check, false))
        );
        assert_eq!(
            parse_fe_display("count").ok(),
            Some((FixedEffectsDisplay::Count, false))
        );
        assert_eq!(
            parse_fe_display("none").ok(),
            Some((FixedEffectsDisplay::Check, true))
        );
        assert!(parse_fe_display("bogus").is_err());
    }
}
