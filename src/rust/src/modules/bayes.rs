//! Pure-Rust Probabilistic Programming & Bayesian Inference (`so-bayes`) via `savvy`.
//!
//! Exposes `BayesModelHandle` (full 63/63 PPL `ModelBuilder` DSL with `so_autodiff::Var`
//! graph nodes), `BayesCompiledModelHandle`, NUTS / HMC / Slice / Adaptive Metropolis /
//! ADVI / Laplace / Pathfinder / SMC samplers, Bayesian linear/logistic/hierarchical
//! presets, `BayesIdataHandle`, and ArviZ-grade diagnostics (`r_hat`, `ess_bulk`,
//! `ess_tail`, `mcse_mean`, `mcse_sd`, `hdi`, `eti`, `bfmi_per_chain`, `psis_loo`,
//! `psis_smooth_log_weights`, `waic`, `compare_models`, `bayes_factor`,
//! `savage_dickey_bf`, `summarize`).

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with sampler configuration options"
)]

use std::collections::{BTreeMap, BTreeSet};

use indexmap::IndexSet;
use savvy::{
    savvy, IntegerSexp, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_autodiff::Var;
use so_bayes::{
    bayes_factor, bayesian_linear_regression, bayesian_logistic_regression, bfmi_per_chain,
    compare_models, ess_adjusted_bh_test, ess_adjusted_bh_test_from_draws, ess_bulk, ess_tail, eti,
    eval_marginal_laplace, fit_advi, fit_hierarchical_normal, fit_laplace, fit_marginal_laplace,
    fit_pathfinder, hdi, hierarchical_normal_model, hierarchical_normal_model_configured, loo_pit,
    loo_pit_continuous, loo_pit_discrete, loo_pit_discrete_cdf, mcse_mean, mcse_sd, psis_loo,
    psis_smooth_log_weights, r_hat, sample_hmc, sample_mclmc, sample_metropolis, sample_nuts,
    sample_slice, sample_smc, sample_walnuts, savage_dickey_bf, sbc_check, sbc_from_draws,
    sbc_from_ranks, summarize, waic, AdviConfig, AdviMode, AutoScalePrior, BayesFamily,
    BayesFormulaConfig, BayesFormulaModel, BayesLinearConfig, BayesLogisticConfig,
    BhCalibrationConfig, BhCalibrationResult, CalibrationFailure, CompiledBayesModel,
    HierarchicalNormalConfig, HmcConfig, InferenceData, LaplaceConfig, LogDensity, LooPitConfig,
    LooPitResult, MassMatrixKind, MclmcConfig, MclmcDiagnostics, MetropolisConfig, ModelBuilder,
    NutsConfig, Param, PathfinderConfig, PredictiveSamples, PsisLooResult, RandomEffectsParam,
    ReferenceMoments, SbcConfig, SbcResult, SliceConfig, SmcConfig, SmcKernel, SparseLaplaceConfig,
    SparseLaplaceEval, SparseLaplaceResult, TestedMoment, WaicResult, WalnutsConfig, WeightMethod,
};
use so_core::{MissingPolicy, OwnedColumn, Table};
use so_formula::{ArithExpr, Factor, Formula};

use crate::convert::{mat_to_r_matrix, rows_to_r_matrix, so_err, usize_to_i32, vec3_to_r_array};
use crate::na_bridge::{
    classify_real, extract_r_table, extract_real_vec_for_policy, is_r_na_int, is_r_na_logical,
    parse_missing_policy, real_matrix_as_mat_ref, validate_binary_f64_sexp,
    validate_finite_real_slice, validate_nonneg_usize, validate_nonneg_usize_sexp,
    validate_positive_usize, validate_scalar_f64, validate_seed, RealSentinel,
};

fn parse_mass_matrix(name: &str, max_rank: Option<i32>) -> savvy::Result<MassMatrixKind> {
    let rank = match max_rank {
        Some(r) => validate_positive_usize(r, "max_rank")?,
        None => 20,
    };
    match name.to_ascii_lowercase().as_str() {
        "fisher_diag" | "fisher-diag" | "fisherdiag" | "fisher" | "fisher_diagonal" => {
            Ok(MassMatrixKind::FisherDiag)
        }
        "low_rank" | "low-rank" | "lowrank" | "fisher_low_rank" | "fisher-low-rank"
        | "fisherlowrank" => Ok(MassMatrixKind::LowRank { max_rank: rank }),
        "diag" | "diagonal" => Ok(MassMatrixKind::Diagonal),
        "dense" | "full" => Ok(MassMatrixKind::Dense),
        "unit" | "identity" => Ok(MassMatrixKind::Unit),
        other => Err(savvy::Error::new(format!(
            "invalid mass_matrix `{other}` (expected 'fisher_diag', 'low_rank', 'diag'/'diagonal', 'dense', or 'unit')"
        ))),
    }
}

fn mclmc_diagnostics_to_r(diag: &MclmcDiagnostics) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "unadjusted",
        OwnedLogicalSexp::try_from_scalar(diag.unadjusted)?,
    )?;
    out.set_name_and_value(1, "eevpd", OwnedRealSexp::try_from_slice(&diag.eevpd)?)?;
    out.set_name_and_value(
        2,
        "l_adapted",
        OwnedRealSexp::try_from_slice(&diag.l_adapted)?,
    )?;
    out.set_name_and_value(
        3,
        "step_size",
        OwnedRealSexp::try_from_slice(&diag.step_size)?,
    )?;
    Ok(out.into())
}

fn parse_advi_mode(name: &str) -> savvy::Result<AdviMode> {
    match name.to_ascii_lowercase().as_str() {
        "meanfield" | "mean_field" | "diagonal" => Ok(AdviMode::MeanField),
        "fullrank" | "full_rank" | "dense" => Ok(AdviMode::FullRank),
        other => Err(savvy::Error::new(format!(
            "invalid ADVI mode `{other}` (expected 'meanfield' or 'fullrank')"
        ))),
    }
}

fn parse_smc_kernel(name: &str) -> savvy::Result<SmcKernel> {
    match name.to_ascii_lowercase().as_str() {
        "mh" | "rwmh" | "random_walk_mh" => Ok(SmcKernel::RandomWalkMh),
        "hmc" => Ok(SmcKernel::Hmc),
        other => Err(savvy::Error::new(format!(
            "invalid SMC kernel `{other}` (expected 'mh' or 'hmc')"
        ))),
    }
}

fn parse_weight_method(name: &str, n_boot: usize, seed: u64) -> savvy::Result<WeightMethod> {
    match name.to_ascii_lowercase().as_str() {
        "stacking" => Ok(WeightMethod::Stacking),
        "pseudo_bma" | "pseudo-bma" | "pbma" => Ok(WeightMethod::PseudoBma),
        "pseudo_bma_bb" | "pseudo-bma-bb" | "pseudo_bma+" | "bb_pseudo_bma" | "pbma_bb" => {
            Ok(WeightMethod::PseudoBmaBb { n_boot, seed })
        }
        other => Err(savvy::Error::new(format!(
            "invalid model comparison method `{other}` (expected 'stacking', 'pseudo_bma', or 'pseudo_bma_bb')"
        ))),
    }
}

fn weight_method_label(method: WeightMethod) -> &'static str {
    match method {
        WeightMethod::Stacking => "stacking",
        WeightMethod::PseudoBma => "pseudo_bma",
        WeightMethod::PseudoBmaBb { .. } => "pseudo_bma_bb",
    }
}

fn psis_loo_to_r(res: PsisLooResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "elpd_loo", OwnedRealSexp::try_from_scalar(res.elpd_loo)?)?;
    out.set_name_and_value(1, "looic", OwnedRealSexp::try_from_scalar(res.looic)?)?;
    out.set_name_and_value(2, "p_loo", OwnedRealSexp::try_from_scalar(res.p_loo)?)?;
    out.set_name_and_value(3, "se", OwnedRealSexp::try_from_scalar(res.se)?)?;
    out.set_name_and_value(4, "elpd_i", OwnedRealSexp::try_from_slice(&res.elpd_i)?)?;
    out.set_name_and_value(5, "pareto_k", OwnedRealSexp::try_from_slice(&res.pareto_k)?)?;
    out.set_name_and_value(
        6,
        "n_good",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_good))?,
    )?;
    out.set_name_and_value(
        7,
        "n_ok",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_ok))?,
    )?;
    out.set_name_and_value(
        8,
        "n_bad",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_bad))?,
    )?;
    out.set_name_and_value(
        9,
        "n_very_bad",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_very_bad))?,
    )?;
    out.set_name_and_value(10, "p_loo_i", OwnedRealSexp::try_from_slice(&res.p_loo_i)?)?;
    Ok(out.into())
}

fn waic_to_r(res: WaicResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "elpd_waic",
        OwnedRealSexp::try_from_scalar(res.elpd_waic)?,
    )?;
    out.set_name_and_value(1, "waic", OwnedRealSexp::try_from_scalar(res.waic)?)?;
    out.set_name_and_value(2, "p_waic", OwnedRealSexp::try_from_scalar(res.p_waic)?)?;
    out.set_name_and_value(3, "se", OwnedRealSexp::try_from_scalar(res.se)?)?;
    out.set_name_and_value(4, "elpd_i", OwnedRealSexp::try_from_slice(&res.elpd_i)?)?;
    out.set_name_and_value(5, "p_waic_i", OwnedRealSexp::try_from_slice(&res.p_waic_i)?)?;
    Ok(out.into())
}

fn predictive_to_r(pred: PredictiveSamples) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "param_names",
        OwnedStringSexp::try_from_slice(&pred.param_names)?,
    )?;
    out.set_name_and_value(1, "param_draws", rows_to_r_matrix(&pred.param_draws)?)?;
    out.set_name_and_value(
        2,
        "obs_names",
        OwnedStringSexp::try_from_slice(&pred.obs_names)?,
    )?;
    out.set_name_and_value(3, "obs_draws", rows_to_r_matrix(&pred.obs_draws)?)?;
    Ok(out.into())
}

fn extract_chains_matrix(chains: &RealSexp) -> savvy::Result<Vec<Vec<f64>>> {
    let mat = real_matrix_as_mat_ref(chains, "chains")?;
    let n_chains = mat.nrows();
    let n_draws = mat.ncols();
    let mut out = Vec::with_capacity(n_chains);
    for c in 0..n_chains {
        let mut row = Vec::with_capacity(n_draws);
        for d in 0..n_draws {
            row.push(mat[(c, d)]);
        }
        out.push(row);
    }
    Ok(out)
}

fn extract_log_lik_3d(arr: &RealSexp) -> savvy::Result<Vec<Vec<Vec<f64>>>> {
    let dim = arr.get_dim().ok_or_else(|| {
        savvy::Error::new("`log_lik` must be a 3D numeric array [n_chains, n_draws, n_obs]")
    })?;
    if dim.len() != 3 {
        return Err(savvy::Error::new(format!(
            "`log_lik` must be a 3D array [n_chains, n_draws, n_obs], got {}D",
            dim.len()
        )));
    }
    let d0 = validate_positive_usize(dim[0], "dim[1] (n_chains)")?;
    let d1 = validate_positive_usize(dim[1], "dim[2] (n_draws)")?;
    let d2 = validate_positive_usize(dim[2], "dim[3] (n_obs)")?;
    let slice = validate_finite_real_slice("log_lik", arr.as_slice())?;
    let mut out = vec![vec![vec![0.0_f64; d2]; d1]; d0];
    for k in 0..d2 {
        for j in 0..d1 {
            for i in 0..d0 {
                out[i][j][k] = slice[i + d0 * (j + d1 * k)];
            }
        }
    }
    Ok(out)
}

fn find_list_field(list: &ListSexp, key: &str, label: &str) -> savvy::Result<Sexp> {
    for (name, sexp) in list.iter() {
        if name == key {
            return Ok(sexp);
        }
    }
    Err(savvy::Error::new(format!(
        "model `{label}` PSIS-LOO list is missing required field `{key}`"
    )))
}

fn extract_scalar_f64_from_sexp(sexp: Sexp, field: &str) -> savvy::Result<f64> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{field}` must be a scalar numeric, got length {}",
                    s.len()
                )));
            }
            validate_scalar_f64(s[0], field)
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != 1 || is_r_na_int(s[0]) {
                return Err(savvy::Error::new(format!(
                    "`{field}` must be a finite scalar numeric"
                )));
            }
            Ok(f64::from(s[0]))
        }
        _ => Err(savvy::Error::new(format!(
            "`{field}` must be a finite scalar numeric"
        ))),
    }
}

fn extract_psis_loo_from_list(list: &ListSexp, label: &str) -> savvy::Result<PsisLooResult> {
    let elpd_loo =
        extract_scalar_f64_from_sexp(find_list_field(list, "elpd_loo", label)?, "elpd_loo")?;
    let p_loo = extract_scalar_f64_from_sexp(find_list_field(list, "p_loo", label)?, "p_loo")?;
    let se = extract_scalar_f64_from_sexp(find_list_field(list, "se", label)?, "se")?;
    let elpd_i_sexp = find_list_field(list, "elpd_i", label)?;
    let elpd_i_real = RealSexp::try_from(elpd_i_sexp).map_err(|_| {
        savvy::Error::new(format!(
            "model `{label}` field `elpd_i` must be a numeric vector"
        ))
    })?;
    let elpd_i = validate_finite_real_slice("elpd_i", elpd_i_real.as_slice())?.to_vec();
    let n_obs = elpd_i.len();
    Ok(PsisLooResult {
        elpd_loo,
        looic: -2.0 * elpd_loo,
        p_loo,
        se,
        elpd_i,
        p_loo_i: vec![0.0_f64; n_obs],
        pareto_k: vec![0.0_f64; n_obs],
        n_good: 0,
        n_ok: 0,
        n_bad: 0,
        n_very_bad: 0,
    })
}

fn sample_compiled_nuts(
    compiled: &CompiledBayesModel,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    target_accept: f64,
    max_treedepth: i32,
    mass_matrix: &str,
    max_rank: Option<i32>,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = NutsConfig {
        n_chains: validate_positive_usize(n_chains, "n_chains")?,
        n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        target_accept: validate_scalar_f64(target_accept, "target_accept")?,
        max_treedepth: validate_positive_usize(max_treedepth, "max_treedepth")?,
        mass_matrix: parse_mass_matrix(mass_matrix, max_rank)?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..NutsConfig::default()
    };
    let idata = sample_nuts(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![("target_accept".to_owned(), vec![cfg.target_accept])];
    Ok(BayesIdataHandle {
        idata,
        method: "nuts".to_owned(),
        extras_num,
    })
}

fn sample_compiled_hmc(
    compiled: &CompiledBayesModel,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    n_leapfrog: i32,
    target_accept: f64,
    mass_matrix: &str,
    max_rank: Option<i32>,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = HmcConfig {
        n_chains: validate_positive_usize(n_chains, "n_chains")?,
        n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        n_leapfrog: validate_positive_usize(n_leapfrog, "n_leapfrog")?,
        target_accept: validate_scalar_f64(target_accept, "target_accept")?,
        mass_matrix: parse_mass_matrix(mass_matrix, max_rank)?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..HmcConfig::default()
    };
    let idata = sample_hmc(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("n_leapfrog".to_owned(), vec![cfg.n_leapfrog as f64]),
        ("target_accept".to_owned(), vec![cfg.target_accept]),
    ];
    Ok(BayesIdataHandle {
        idata,
        method: "hmc".to_owned(),
        extras_num,
    })
}

fn sample_compiled_walnuts(
    compiled: &CompiledBayesModel,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    target_accept: f64,
    max_treedepth: i32,
    max_delta_h: f64,
    max_halving_level: i32,
    micro_energy_tol: f64,
    max_stop_prob: f64,
    mass_matrix: &str,
    max_rank: Option<i32>,
    init_step_size: Option<f64>,
    init: Option<RealSexp>,
    init_radius: f64,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let init_step = match init_step_size {
        Some(v) => Some(validate_scalar_f64(v, "init_step_size")?),
        None => None,
    };
    let init_vec = match init {
        Some(r) => Some(validate_finite_real_slice("init", r.as_slice())?.to_vec()),
        None => None,
    };
    let cfg = WalnutsConfig {
        n_chains: validate_positive_usize(n_chains, "n_chains")?,
        n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        target_accept: validate_scalar_f64(target_accept, "target_accept")?,
        max_treedepth: validate_positive_usize(max_treedepth, "max_treedepth")?,
        max_delta_h: validate_scalar_f64(max_delta_h, "max_delta_h")?,
        max_halving_level: validate_nonneg_usize(max_halving_level, "max_halving_level")?,
        micro_energy_tol: validate_scalar_f64(micro_energy_tol, "micro_energy_tol")?,
        max_stop_prob: validate_scalar_f64(max_stop_prob, "max_stop_prob")?,
        mass_matrix: parse_mass_matrix(mass_matrix, max_rank)?,
        init_step_size: init_step,
        init: init_vec,
        init_radius: validate_scalar_f64(init_radius, "init_radius")?,
        compute_log_lik,
        seed: validate_seed(seed)?,
    };
    let idata = sample_walnuts(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("target_accept".to_owned(), vec![cfg.target_accept]),
        (
            "max_halving_level".to_owned(),
            vec![cfg.max_halving_level as f64],
        ),
        ("micro_energy_tol".to_owned(), vec![cfg.micro_energy_tol]),
        ("max_stop_prob".to_owned(), vec![cfg.max_stop_prob]),
    ];
    Ok(BayesIdataHandle {
        idata,
        method: "walnuts".to_owned(),
        extras_num,
    })
}

fn sample_compiled_mclmc(
    compiled: &CompiledBayesModel,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    target_eevpd: f64,
    max_eevpd: f64,
    init_step_size: Option<f64>,
    init_l: Option<f64>,
    adapt_mass_matrix: bool,
    init: Option<RealSexp>,
    init_radius: f64,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let init_step = match init_step_size {
        Some(v) => Some(validate_scalar_f64(v, "init_step_size")?),
        None => None,
    };
    let init_l_val = match init_l {
        Some(v) => Some(validate_scalar_f64(v, "init_l")?),
        None => None,
    };
    let init_vec = match init {
        Some(r) => Some(validate_finite_real_slice("init", r.as_slice())?.to_vec()),
        None => None,
    };
    let cfg = MclmcConfig {
        n_chains: validate_positive_usize(n_chains, "n_chains")?,
        n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        target_eevpd: validate_scalar_f64(target_eevpd, "target_eevpd")?,
        max_eevpd: validate_scalar_f64(max_eevpd, "max_eevpd")?,
        init_step_size: init_step,
        init_l: init_l_val,
        adapt_mass_matrix,
        init: init_vec,
        init_radius: validate_scalar_f64(init_radius, "init_radius")?,
        compute_log_lik,
        seed: validate_seed(seed)?,
    };
    let idata = sample_mclmc(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("target_eevpd".to_owned(), vec![cfg.target_eevpd]),
        ("max_eevpd".to_owned(), vec![cfg.max_eevpd]),
    ];
    Ok(BayesIdataHandle {
        idata,
        method: "mclmc".to_owned(),
        extras_num,
    })
}

fn sample_compiled_slice(
    compiled: &CompiledBayesModel,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    initial_width: f64,
    max_stepping_out: i32,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = SliceConfig {
        n_chains: validate_positive_usize(n_chains, "n_chains")?,
        n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        initial_width: validate_scalar_f64(initial_width, "initial_width")?,
        max_stepping_out: validate_positive_usize(max_stepping_out, "max_stepping_out")?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..SliceConfig::default()
    };
    let idata = sample_slice(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("initial_width".to_owned(), vec![cfg.initial_width]),
        (
            "max_stepping_out".to_owned(),
            vec![cfg.max_stepping_out as f64],
        ),
    ];
    Ok(BayesIdataHandle {
        idata,
        method: "slice".to_owned(),
        extras_num,
    })
}

fn sample_compiled_metropolis(
    compiled: &CompiledBayesModel,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    initial_scale: f64,
    target_accept: f64,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = MetropolisConfig {
        n_chains: validate_positive_usize(n_chains, "n_chains")?,
        n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        initial_scale: validate_scalar_f64(initial_scale, "initial_scale")?,
        target_accept: validate_scalar_f64(target_accept, "target_accept")?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..MetropolisConfig::default()
    };
    let idata = sample_metropolis(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("initial_scale".to_owned(), vec![cfg.initial_scale]),
        ("target_accept".to_owned(), vec![cfg.target_accept]),
    ];
    Ok(BayesIdataHandle {
        idata,
        method: "metropolis".to_owned(),
        extras_num,
    })
}

fn fit_compiled_advi(
    compiled: &CompiledBayesModel,
    mode: &str,
    max_iter: i32,
    learning_rate: f64,
    mc_samples: i32,
    n_draws: i32,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = AdviConfig {
        mode: parse_advi_mode(mode)?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
        mc_samples: validate_positive_usize(mc_samples, "mc_samples")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..AdviConfig::default()
    };
    let res = fit_advi(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("final_elbo".to_owned(), vec![res.final_elbo]),
        ("iterations".to_owned(), vec![res.iterations as f64]),
        (
            "converged".to_owned(),
            vec![if res.converged { 1.0 } else { 0.0 }],
        ),
    ];
    Ok(BayesIdataHandle {
        idata: res.draws,
        method: "advi".to_owned(),
        extras_num,
    })
}

fn fit_compiled_laplace(
    compiled: &CompiledBayesModel,
    max_iter: i32,
    n_draws: i32,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = LaplaceConfig {
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..LaplaceConfig::default()
    };
    let res = fit_laplace(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("mode_constrained".to_owned(), res.mode_constrained),
        ("logp_at_mode".to_owned(), vec![res.logp_at_mode]),
        (
            "log_marginal_likelihood".to_owned(),
            vec![res.log_marginal_likelihood],
        ),
        (
            "converged".to_owned(),
            vec![if res.converged { 1.0 } else { 0.0 }],
        ),
        ("iterations".to_owned(), vec![res.iterations as f64]),
    ];
    Ok(BayesIdataHandle {
        idata: res.draws,
        method: "laplace".to_owned(),
        extras_num,
    })
}

fn fit_compiled_pathfinder(
    compiled: &CompiledBayesModel,
    n_paths: i32,
    max_iter: i32,
    n_draws: i32,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = PathfinderConfig {
        n_paths: validate_positive_usize(n_paths, "n_paths")?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        n_draws: validate_positive_usize(n_draws, "n_draws")?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..PathfinderConfig::default()
    };
    let res = fit_pathfinder(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("best_elbo".to_owned(), vec![res.best_elbo]),
        ("pareto_k".to_owned(), vec![res.pareto_k]),
        ("n_paths".to_owned(), vec![cfg.n_paths as f64]),
    ];
    Ok(BayesIdataHandle {
        idata: res.draws,
        method: "pathfinder".to_owned(),
        extras_num,
    })
}

fn sample_compiled_smc(
    compiled: &CompiledBayesModel,
    n_chains: i32,
    n_particles: i32,
    ess_threshold: f64,
    n_rejuvenation_steps: i32,
    kernel: &str,
    compute_log_lik: bool,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let cfg = SmcConfig {
        n_chains: validate_positive_usize(n_chains, "n_chains")?,
        n_particles: validate_positive_usize(n_particles, "n_particles")?,
        ess_threshold: validate_scalar_f64(ess_threshold, "ess_threshold")?,
        n_rejuvenation_steps: validate_positive_usize(
            n_rejuvenation_steps,
            "n_rejuvenation_steps",
        )?,
        kernel: parse_smc_kernel(kernel)?,
        compute_log_lik,
        seed: validate_seed(seed)?,
        ..SmcConfig::default()
    };
    let res = sample_smc(compiled, &cfg).map_err(so_err)?;
    let extras_num = vec![
        (
            "log_marginal_likelihood".to_owned(),
            vec![res.log_marginal_likelihood],
        ),
        (
            "n_stages".to_owned(),
            res.n_stages.iter().map(|&s| s as f64).collect(),
        ),
    ];
    Ok(BayesIdataHandle {
        idata: res.draws,
        method: "smc".to_owned(),
        extras_num,
    })
}

#[savvy]
pub(crate) struct BayesIdataHandle {
    pub(crate) idata: InferenceData,
    method: String,
    extras_num: Vec<(String, Vec<f64>)>,
}

#[savvy]
impl BayesIdataHandle {
    fn param_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(&self.idata.param_names)?.into())
    }

    fn draws_matrix(&self, param: Option<&str>) -> savvy::Result<Sexp> {
        if let Some(p_name) = param {
            let chains = self.idata.param_chains(p_name).map_err(so_err)?;
            return rows_to_r_matrix(&chains);
        }
        let n_chains = self.idata.n_chains;
        let n_draws = self.idata.n_draws;
        let n_params = self.idata.param_names.len();
        let total = n_chains * n_draws;
        let mat = so_linalg::Mat::from_fn(total, n_params, |row, p| {
            let c = row / n_draws;
            let d = row % n_draws;
            self.idata.draws[c][d][p]
        });
        mat_to_r_matrix(mat.as_ref(), None, Some(&self.idata.param_names))
    }

    fn summary(&self, hdi_prob: f64) -> savvy::Result<Sexp> {
        let hp = validate_scalar_f64(hdi_prob, "hdi_prob")?;
        let sum = summarize(&self.idata, hp).map_err(so_err)?;
        let names: Vec<String> = sum.params.iter().map(|p| p.name.clone()).collect();
        let mean: Vec<f64> = sum.params.iter().map(|p| p.mean).collect();
        let sd: Vec<f64> = sum.params.iter().map(|p| p.sd).collect();
        let hdi_low: Vec<f64> = sum.params.iter().map(|p| p.hdi_low).collect();
        let hdi_high: Vec<f64> = sum.params.iter().map(|p| p.hdi_high).collect();
        let eti_low: Vec<f64> = sum.params.iter().map(|p| p.eti_low).collect();
        let eti_high: Vec<f64> = sum.params.iter().map(|p| p.eti_high).collect();
        let mcse_m: Vec<f64> = sum.params.iter().map(|p| p.mcse_mean).collect();
        let mcse_s: Vec<f64> = sum.params.iter().map(|p| p.mcse_sd).collect();
        let ess_b: Vec<f64> = sum.params.iter().map(|p| p.ess_bulk).collect();
        let ess_t: Vec<f64> = sum.params.iter().map(|p| p.ess_tail).collect();
        let rhat: Vec<f64> = sum.params.iter().map(|p| p.r_hat).collect();

        let mut out = OwnedListSexp::new(15, true)?;
        out.set_name_and_value(0, "param", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(1, "mean", OwnedRealSexp::try_from_slice(&mean)?)?;
        out.set_name_and_value(2, "sd", OwnedRealSexp::try_from_slice(&sd)?)?;
        out.set_name_and_value(3, "hdi_low", OwnedRealSexp::try_from_slice(&hdi_low)?)?;
        out.set_name_and_value(4, "hdi_high", OwnedRealSexp::try_from_slice(&hdi_high)?)?;
        out.set_name_and_value(5, "eti_low", OwnedRealSexp::try_from_slice(&eti_low)?)?;
        out.set_name_and_value(6, "eti_high", OwnedRealSexp::try_from_slice(&eti_high)?)?;
        out.set_name_and_value(7, "mcse_mean", OwnedRealSexp::try_from_slice(&mcse_m)?)?;
        out.set_name_and_value(8, "mcse_sd", OwnedRealSexp::try_from_slice(&mcse_s)?)?;
        out.set_name_and_value(9, "ess_bulk", OwnedRealSexp::try_from_slice(&ess_b)?)?;
        out.set_name_and_value(10, "ess_tail", OwnedRealSexp::try_from_slice(&ess_t)?)?;
        out.set_name_and_value(11, "r_hat", OwnedRealSexp::try_from_slice(&rhat)?)?;
        out.set_name_and_value(
            12,
            "n_chains",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(sum.n_chains))?,
        )?;
        out.set_name_and_value(
            13,
            "n_draws",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(sum.n_draws))?,
        )?;
        out.set_name_and_value(
            14,
            "n_divergences",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(sum.n_divergences))?,
        )?;
        Ok(out.into())
    }

    fn bfmi(&self) -> savvy::Result<Sexp> {
        let vals = bfmi_per_chain(&self.idata.sample_stats.energy).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn psis_loo(&self) -> savvy::Result<Sexp> {
        let ll = self.idata.log_likelihood.as_ref().ok_or_else(|| {
            savvy::Error::new(
                "InferenceData has no pointwise log_likelihood (pass compute_log_lik = TRUE when sampling)",
            )
        })?;
        let res = psis_loo(ll).map_err(so_err)?;
        psis_loo_to_r(res)
    }

    fn waic(&self) -> savvy::Result<Sexp> {
        let ll = self.idata.log_likelihood.as_ref().ok_or_else(|| {
            savvy::Error::new(
                "InferenceData has no pointwise log_likelihood (pass compute_log_lik = TRUE when sampling)",
            )
        })?;
        let res = waic(ll).map_err(so_err)?;
        waic_to_r(res)
    }

    fn log_likelihood(&self) -> savvy::Result<Sexp> {
        match &self.idata.log_likelihood {
            Some(ll) => vec3_to_r_array(ll),
            None => Ok(NullSexp.into()),
        }
    }

    fn mclmc_diagnostics(&self) -> savvy::Result<Sexp> {
        match self.idata.mclmc_diagnostics() {
            Some(diag) => mclmc_diagnostics_to_r(diag),
            None => Ok(NullSexp.into()),
        }
    }

    fn draws_table(&self) -> savvy::Result<Sexp> {
        let n_chains = self.idata.n_chains;
        let n_draws = self.idata.n_draws;
        let n_params = self.idata.param_names.len();
        let total_rows = n_chains
            .checked_mul(n_draws)
            .ok_or_else(|| savvy::Error::new("InferenceData row count overflow"))?;

        for name in &self.idata.param_names {
            if name == "chain" || name == "draw" {
                return Err(savvy::Error::new(format!(
                    "parameter name `{name}` collides with reserved draws table coordinate column `{name}`; rename the parameter or use `so_bayes_draws()` directly"
                )));
            }
        }

        let mut chain_col = Vec::with_capacity(total_rows);
        let mut draw_col = Vec::with_capacity(total_rows);
        for c in 0..n_chains {
            let c1 = usize_to_i32(c + 1);
            for d in 0..n_draws {
                chain_col.push(c1);
                draw_col.push(usize_to_i32(d + 1));
            }
        }

        let mut out = OwnedListSexp::new(2 + n_params, true)?;
        out.set_name_and_value(0, "chain", OwnedIntegerSexp::try_from_slice(&chain_col)?)?;
        out.set_name_and_value(1, "draw", OwnedIntegerSexp::try_from_slice(&draw_col)?)?;
        for (p_idx, name) in self.idata.param_names.iter().enumerate() {
            let slice = self.idata.param_slice_at(p_idx).map_err(so_err)?;
            out.set_name_and_value(2 + p_idx, name, OwnedRealSexp::try_from_slice(slice)?)?;
        }
        Ok(out.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut extras = OwnedListSexp::new(self.extras_num.len(), true)?;
        for (idx, (k, vals)) in self.extras_num.iter().enumerate() {
            extras.set_name_and_value(idx, k, OwnedRealSexp::try_from_slice(vals)?)?;
        }
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(0, "method", OwnedStringSexp::try_from_scalar(&self.method)?)?;
        out.set_name_and_value(
            1,
            "n_chains",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.idata.n_chains))?,
        )?;
        out.set_name_and_value(
            2,
            "n_draws",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.idata.n_draws))?,
        )?;
        out.set_name_and_value(
            3,
            "n_warmup",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.idata.n_warmup))?,
        )?;
        out.set_name_and_value(
            4,
            "n_divergences",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.idata.total_divergences()))?,
        )?;
        out.set_name_and_value(5, "extras", extras)?;
        Ok(out.into())
    }
}

#[savvy]
struct BayesCompiledModelHandle {
    model: CompiledBayesModel,
}

#[savvy]
impl BayesCompiledModelHandle {
    fn param_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.model.param_names())?.into())
    }

    fn unconstrained_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.model.unconstrained_names())?.into())
    }

    fn obs_names(&self) -> savvy::Result<Sexp> {
        let names = self.model.obs_names();
        Ok(OwnedStringSexp::try_from_slice(&names)?.into())
    }

    fn unconstrained_dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.unconstrained_dim()))?.into())
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.model.n_obs()))?.into())
    }

    fn eval_logp(&self, z: RealSexp) -> savvy::Result<Sexp> {
        let zs = validate_finite_real_slice("z", z.as_slice())?;
        let val = self.model.logp(zs).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(val)?.into())
    }

    fn eval_logp_and_grad(&self, z: RealSexp) -> savvy::Result<Sexp> {
        let zs = validate_finite_real_slice("z", z.as_slice())?;
        let mut grad = vec![0.0_f64; self.model.unconstrained_dim()];
        let val = self.model.logp_and_grad(zs, &mut grad).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "logp", OwnedRealSexp::try_from_scalar(val)?)?;
        out.set_name_and_value(1, "grad", OwnedRealSexp::try_from_slice(&grad)?)?;
        Ok(out.into())
    }

    fn constrain_draw(&self, z: RealSexp) -> savvy::Result<Sexp> {
        let zs = validate_finite_real_slice("z", z.as_slice())?;
        let vals = self.model.constrain_draw(zs).map_err(so_err)?;
        let mut out = OwnedRealSexp::try_from_slice(&vals)?;
        if vals.len() == self.model.param_names().len() {
            out.set_names(self.model.param_names())?;
        }
        Ok(out.into())
    }

    fn sample_prior_predictive(&self, n_draws: i32, seed: i32) -> savvy::Result<Sexp> {
        let n = validate_positive_usize(n_draws, "n_draws")?;
        let s = validate_seed(seed)?;
        let pred = self.model.sample_prior_predictive(n, s).map_err(so_err)?;
        predictive_to_r(pred)
    }

    fn sample_posterior_predictive(
        &self,
        idata: &BayesIdataHandle,
        seed: i32,
    ) -> savvy::Result<Sexp> {
        let s = validate_seed(seed)?;
        let pred = self
            .model
            .sample_posterior_predictive(&idata.idata.unconstrained_draws, s)
            .map_err(so_err)?;
        predictive_to_r(pred)
    }

    fn eval_pointwise_log_lik(&self, idata: &BayesIdataHandle) -> savvy::Result<Sexp> {
        let ll = self
            .model
            .eval_pointwise_log_lik(&idata.idata.unconstrained_draws)
            .map_err(so_err)?;
        vec3_to_r_array(&ll)
    }

    fn eval_marginal_laplace(
        &self,
        theta: RealSexp,
        theta_indices: IntegerSexp,
        latent_indices: IntegerSexp,
        inner_max_iter: i32,
        inner_grad_tol: f64,
        max_lm_damping: f64,
        u_init: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let th = validate_finite_real_slice("theta", theta.as_slice())?;
        let t_idx = parse_1based_indices(&theta_indices, "theta_indices")?;
        let u_idx = parse_1based_indices(&latent_indices, "latent_indices")?;
        let u0 = match u_init {
            Some(ref r) => Some(validate_finite_real_slice("u_init", r.as_slice())?.to_vec()),
            None => None,
        };
        let cfg = SparseLaplaceConfig {
            inner_max_iter: validate_positive_usize(inner_max_iter, "inner_max_iter")?,
            inner_grad_tol: validate_scalar_f64(inner_grad_tol, "inner_grad_tol")?,
            max_lm_damping: validate_scalar_f64(max_lm_damping, "max_lm_damping")?,
            ..SparseLaplaceConfig::default()
        };
        let ev = eval_marginal_laplace(
            self.model.joint_graph(),
            &t_idx,
            &u_idx,
            th,
            u0.as_deref(),
            &cfg,
        )
        .map_err(so_err)?;
        sparse_laplace_eval_to_r(ev)
    }

    fn fit_marginal_laplace(
        &self,
        theta_indices: IntegerSexp,
        latent_indices: IntegerSexp,
        inner_max_iter: i32,
        inner_grad_tol: f64,
        outer_max_iter: i32,
        outer_grad_tol: f64,
        compute_outer_hessian: bool,
        fd_step: f64,
        max_lm_damping: f64,
        init_theta: Option<RealSexp>,
        init_u: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let t_idx = parse_1based_indices(&theta_indices, "theta_indices")?;
        let u_idx = parse_1based_indices(&latent_indices, "latent_indices")?;
        let init_th = match init_theta {
            Some(ref r) => Some(validate_finite_real_slice("init_theta", r.as_slice())?.to_vec()),
            None => None,
        };
        let init_u_vec = match init_u {
            Some(ref r) => Some(validate_finite_real_slice("init_u", r.as_slice())?.to_vec()),
            None => None,
        };
        let cfg = SparseLaplaceConfig {
            inner_max_iter: validate_positive_usize(inner_max_iter, "inner_max_iter")?,
            inner_grad_tol: validate_scalar_f64(inner_grad_tol, "inner_grad_tol")?,
            outer_max_iter: validate_positive_usize(outer_max_iter, "outer_max_iter")?,
            outer_grad_tol: validate_scalar_f64(outer_grad_tol, "outer_grad_tol")?,
            init_theta: init_th,
            init_u: init_u_vec,
            compute_outer_hessian,
            fd_step: validate_scalar_f64(fd_step, "fd_step")?,
            max_lm_damping: validate_scalar_f64(max_lm_damping, "max_lm_damping")?,
        };
        let res =
            fit_marginal_laplace(self.model.joint_graph(), &t_idx, &u_idx, &cfg).map_err(so_err)?;
        sparse_laplace_result_to_r(res)
    }

    fn sample_nuts(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_accept: f64,
        max_treedepth: i32,
        mass_matrix: &str,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
    ) -> savvy::Result<BayesIdataHandle> {
        sample_compiled_nuts(
            &self.model,
            n_chains,
            n_warmup,
            n_draws,
            target_accept,
            max_treedepth,
            mass_matrix,
            max_rank,
            compute_log_lik,
            seed,
        )
    }

    fn sample_hmc(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        n_leapfrog: i32,
        target_accept: f64,
        mass_matrix: &str,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
    ) -> savvy::Result<BayesIdataHandle> {
        sample_compiled_hmc(
            &self.model,
            n_chains,
            n_warmup,
            n_draws,
            n_leapfrog,
            target_accept,
            mass_matrix,
            max_rank,
            compute_log_lik,
            seed,
        )
    }

    fn sample_walnuts(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_accept: f64,
        max_treedepth: i32,
        max_delta_h: f64,
        max_halving_level: i32,
        micro_energy_tol: f64,
        max_stop_prob: f64,
        mass_matrix: &str,
        init_radius: f64,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
        init_step_size: Option<f64>,
        init: Option<RealSexp>,
    ) -> savvy::Result<BayesIdataHandle> {
        sample_compiled_walnuts(
            &self.model,
            n_chains,
            n_warmup,
            n_draws,
            target_accept,
            max_treedepth,
            max_delta_h,
            max_halving_level,
            micro_energy_tol,
            max_stop_prob,
            mass_matrix,
            max_rank,
            init_step_size,
            init,
            init_radius,
            compute_log_lik,
            seed,
        )
    }

    fn sample_mclmc(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_eevpd: f64,
        max_eevpd: f64,
        adapt_mass_matrix: bool,
        init_radius: f64,
        compute_log_lik: bool,
        seed: i32,
        init_step_size: Option<f64>,
        init_l: Option<f64>,
        init: Option<RealSexp>,
    ) -> savvy::Result<BayesIdataHandle> {
        sample_compiled_mclmc(
            &self.model,
            n_chains,
            n_warmup,
            n_draws,
            target_eevpd,
            max_eevpd,
            init_step_size,
            init_l,
            adapt_mass_matrix,
            init,
            init_radius,
            compute_log_lik,
            seed,
        )
    }

    fn sample_slice(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        initial_width: f64,
        max_stepping_out: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        sample_compiled_slice(
            &self.model,
            n_chains,
            n_warmup,
            n_draws,
            initial_width,
            max_stepping_out,
            compute_log_lik,
            seed,
        )
    }

    fn sample_metropolis(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        initial_scale: f64,
        target_accept: f64,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        sample_compiled_metropolis(
            &self.model,
            n_chains,
            n_warmup,
            n_draws,
            initial_scale,
            target_accept,
            compute_log_lik,
            seed,
        )
    }

    fn fit_advi(
        &self,
        mode: &str,
        max_iter: i32,
        learning_rate: f64,
        mc_samples: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        fit_compiled_advi(
            &self.model,
            mode,
            max_iter,
            learning_rate,
            mc_samples,
            n_draws,
            compute_log_lik,
            seed,
        )
    }

    fn fit_laplace(
        &self,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        fit_compiled_laplace(&self.model, max_iter, n_draws, compute_log_lik, seed)
    }

    fn fit_pathfinder(
        &self,
        n_paths: i32,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        fit_compiled_pathfinder(
            &self.model,
            n_paths,
            max_iter,
            n_draws,
            compute_log_lik,
            seed,
        )
    }

    fn sample_smc(
        &self,
        n_chains: i32,
        n_particles: i32,
        ess_threshold: f64,
        n_rejuvenation_steps: i32,
        kernel: &str,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        sample_compiled_smc(
            &self.model,
            n_chains,
            n_particles,
            ess_threshold,
            n_rejuvenation_steps,
            kernel,
            compute_log_lik,
            seed,
        )
    }
}

#[savvy]
struct BayesModelHandle {
    builder: ModelBuilder,
    vars: BTreeMap<String, Var>,
    vec_vars: BTreeMap<String, Vec<Var>>,
}

impl BayesModelHandle {
    fn resolve_param(&self, sexp: Sexp, arg_name: &str) -> savvy::Result<Param> {
        match sexp.into_typed() {
            TypedSexp::Real(r) => {
                let s = r.as_slice();
                if s.len() != 1 {
                    return Err(savvy::Error::new(format!(
                        "`{arg_name}` must be a scalar numeric or variable name"
                    )));
                }
                Ok(Param::from(validate_scalar_f64(s[0], arg_name)?))
            }
            TypedSexp::Integer(iv) => {
                let s = iv.as_slice();
                if s.len() != 1 || is_r_na_int(s[0]) {
                    return Err(savvy::Error::new(format!(
                        "`{arg_name}` must be a finite scalar or variable name"
                    )));
                }
                Ok(Param::from(f64::from(s[0])))
            }
            TypedSexp::String(sv) => {
                if sv.len() != 1 {
                    return Err(savvy::Error::new(format!(
                        "`{arg_name}` must be a single variable name"
                    )));
                }
                let key = sv.iter().next().unwrap_or("");
                if key.is_na() {
                    return Err(savvy::Error::new(format!(
                        "missing NA_character_ variable name in `{arg_name}`"
                    )));
                }
                let v = self.vars.get(key).copied().ok_or_else(|| {
                    savvy::Error::new(format!(
                        "unknown Bayesian model variable `{key}` referenced in `{arg_name}`"
                    ))
                })?;
                Ok(Param::from(v))
            }
            _ => Err(savvy::Error::new(format!(
                "`{arg_name}` must be a numeric constant or character variable name"
            ))),
        }
    }

    fn resolve_var(&mut self, sexp: Sexp, arg_name: &str) -> savvy::Result<Var> {
        match self.resolve_param(sexp, arg_name)? {
            Param::Var(v) => Ok(v),
            Param::Const(c) => Ok(self.builder.constant(c)),
        }
    }

    fn resolve_var_seq(&mut self, sexp: Sexp, arg_name: &str) -> savvy::Result<Vec<Var>> {
        match sexp.into_typed() {
            TypedSexp::String(sv) => {
                let items: Vec<&str> = sv.iter().collect();
                if let [single] = items.as_slice() {
                    if single.is_na() {
                        return Err(savvy::Error::new(format!(
                            "missing NA_character_ variable name in `{arg_name}`"
                        )));
                    }
                    if let Some(vec) = self.vec_vars.get(*single) {
                        return Ok(vec.clone());
                    }
                }
                let mut out = Vec::with_capacity(items.len());
                for name in items {
                    if name.is_na() {
                        return Err(savvy::Error::new(format!(
                            "missing NA_character_ variable name in `{arg_name}`"
                        )));
                    }
                    let v = self.vars.get(name).copied().ok_or_else(|| {
                        savvy::Error::new(format!(
                            "unknown Bayesian model variable `{name}` in `{arg_name}`"
                        ))
                    })?;
                    out.push(v);
                }
                Ok(out)
            }
            TypedSexp::Real(r) => {
                let slice = validate_finite_real_slice(arg_name, r.as_slice())?;
                Ok(slice.iter().map(|&c| self.builder.constant(c)).collect())
            }
            TypedSexp::Integer(iv) => {
                let raw = iv.as_slice();
                let mut out = Vec::with_capacity(raw.len());
                for (idx, &v) in raw.iter().enumerate() {
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "missing NA_integer_ in `{arg_name}` at 1-based index {}",
                            idx + 1
                        )));
                    }
                    out.push(self.builder.constant(f64::from(v)));
                }
                Ok(out)
            }
            TypedSexp::List(lv) => {
                let mut out = Vec::with_capacity(lv.len());
                for (_, elem) in lv.iter() {
                    out.push(self.resolve_var(elem, arg_name)?);
                }
                Ok(out)
            }
            _ => Err(savvy::Error::new(format!(
                "`{arg_name}` must be a character vector of variable names, a numeric vector, or a list of variables/constants"
            ))),
        }
    }

    fn resolve_var_seq_or_broadcast(
        &mut self,
        sexp: Sexp,
        arg_name: &str,
        target_len: usize,
    ) -> savvy::Result<Vec<Var>> {
        let vars = self.resolve_var_seq(sexp, arg_name)?;
        if let [single] = vars.as_slice() {
            if target_len > 1 {
                return Ok(vec![*single; target_len]);
            }
        }
        Ok(vars)
    }

    fn register_vec(&mut self, name: &str, vars: &[Var]) {
        self.vec_vars.insert(name.to_owned(), vars.to_vec());
        for (idx, &v) in vars.iter().enumerate() {
            self.vars.insert(format!("{name}[{idx}]"), v);
        }
    }

    fn register_lower_tri(&mut self, name: &str, dim: usize, vars: &[Var]) {
        self.vec_vars.insert(name.to_owned(), vars.to_vec());
        let mut idx = 0usize;
        for i in 0..dim {
            for j in 0..=i {
                if let Some(&v) = vars.get(idx) {
                    self.vars.insert(format!("{name}[{i},{j}]"), v);
                }
                idx += 1;
            }
        }
    }
}

#[savvy]
impl BayesModelHandle {
    fn new() -> savvy::Result<Self> {
        Ok(Self {
            builder: ModelBuilder::new(),
            vars: BTreeMap::new(),
            vec_vars: BTreeMap::new(),
        })
    }

    fn param_names(&self) -> savvy::Result<Sexp> {
        let names: Vec<String> = self.vars.keys().cloned().collect();
        Ok(OwnedStringSexp::try_from_slice(&names)?.into())
    }

    fn compile(&self) -> savvy::Result<BayesCompiledModelHandle> {
        let model = self.builder.compile().map_err(so_err)?;
        Ok(BayesCompiledModelHandle { model })
    }

    // ---- Scalar Priors ----

    fn normal(&mut self, name: &str, mu: Sexp, sigma: Sexp) -> savvy::Result<Sexp> {
        let p_mu = self.resolve_param(mu, "mu")?;
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let h = self.builder.normal(name, p_mu, p_sd).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn half_normal(&mut self, name: &str, sigma: Sexp) -> savvy::Result<Sexp> {
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let h = self.builder.half_normal(name, p_sd).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn student_t(&mut self, name: &str, df: Sexp, loc: Sexp, scale: Sexp) -> savvy::Result<Sexp> {
        let p_df = self.resolve_param(df, "df")?;
        let p_loc = self.resolve_param(loc, "loc")?;
        let p_sc = self.resolve_param(scale, "scale")?;
        let h = self
            .builder
            .student_t(name, p_df, p_loc, p_sc)
            .map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn cauchy(&mut self, name: &str, loc: Sexp, scale: Sexp) -> savvy::Result<Sexp> {
        let p_loc = self.resolve_param(loc, "loc")?;
        let p_sc = self.resolve_param(scale, "scale")?;
        let h = self.builder.cauchy(name, p_loc, p_sc).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn half_cauchy(&mut self, name: &str, scale: Sexp) -> savvy::Result<Sexp> {
        let p_sc = self.resolve_param(scale, "scale")?;
        let h = self.builder.half_cauchy(name, p_sc).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn exponential(&mut self, name: &str, rate: Sexp) -> savvy::Result<Sexp> {
        let p_rate = self.resolve_param(rate, "rate")?;
        let h = self.builder.exponential(name, p_rate).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn gamma(&mut self, name: &str, shape: Sexp, rate: Sexp) -> savvy::Result<Sexp> {
        let p_sh = self.resolve_param(shape, "shape")?;
        let p_rt = self.resolve_param(rate, "rate")?;
        let h = self.builder.gamma(name, p_sh, p_rt).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn inverse_gamma(&mut self, name: &str, shape: Sexp, scale: Sexp) -> savvy::Result<Sexp> {
        let p_sh = self.resolve_param(shape, "shape")?;
        let p_sc = self.resolve_param(scale, "scale")?;
        let h = self
            .builder
            .inverse_gamma(name, p_sh, p_sc)
            .map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn beta(&mut self, name: &str, alpha: Sexp, beta: Sexp) -> savvy::Result<Sexp> {
        let p_a = self.resolve_param(alpha, "alpha")?;
        let p_b = self.resolve_param(beta, "beta")?;
        let h = self.builder.beta(name, p_a, p_b).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn log_normal(&mut self, name: &str, mu: Sexp, sigma: Sexp) -> savvy::Result<Sexp> {
        let p_mu = self.resolve_param(mu, "mu")?;
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let h = self.builder.log_normal(name, p_mu, p_sd).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn uniform(&mut self, name: &str, low: f64, high: f64) -> savvy::Result<Sexp> {
        let lo = validate_scalar_f64(low, "low")?;
        let hi = validate_scalar_f64(high, "high")?;
        let h = self.builder.uniform(name, lo, hi).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn laplace(&mut self, name: &str, loc: Sexp, scale: Sexp) -> savvy::Result<Sexp> {
        let p_loc = self.resolve_param(loc, "loc")?;
        let p_sc = self.resolve_param(scale, "scale")?;
        let h = self.builder.laplace(name, p_loc, p_sc).map_err(so_err)?;
        self.vars.insert(name.to_owned(), h.var);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    // ---- Vector & Structured Priors ----

    fn normal_vec(&mut self, name: &str, dim: i32, mu: Sexp, sigma: Sexp) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_mu = self.resolve_param(mu, "mu")?;
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let h = self
            .builder
            .normal_vec(name, d, p_mu, p_sd)
            .map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn ordered_normal(
        &mut self,
        name: &str,
        dim: i32,
        mu: Sexp,
        sigma: Sexp,
    ) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_mu = self.resolve_param(mu, "mu")?;
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let h = self
            .builder
            .ordered_normal(name, d, p_mu, p_sd)
            .map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn half_normal_vec(&mut self, name: &str, dim: i32, sigma: Sexp) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let h = self
            .builder
            .half_normal_vec(name, d, p_sd)
            .map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn student_t_vec(
        &mut self,
        name: &str,
        dim: i32,
        df: Sexp,
        loc: Sexp,
        scale: Sexp,
    ) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_df = self.resolve_param(df, "df")?;
        let p_loc = self.resolve_param(loc, "loc")?;
        let p_sc = self.resolve_param(scale, "scale")?;
        let h = self
            .builder
            .student_t_vec(name, d, p_df, p_loc, p_sc)
            .map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn exponential_vec(&mut self, name: &str, dim: i32, rate: Sexp) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_rate = self.resolve_param(rate, "rate")?;
        let h = self
            .builder
            .exponential_vec(name, d, p_rate)
            .map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn gamma_vec(&mut self, name: &str, dim: i32, shape: Sexp, rate: Sexp) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_sh = self.resolve_param(shape, "shape")?;
        let p_rt = self.resolve_param(rate, "rate")?;
        let h = self
            .builder
            .gamma_vec(name, d, p_sh, p_rt)
            .map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn beta_vec(&mut self, name: &str, dim: i32, alpha: Sexp, beta: Sexp) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_a = self.resolve_param(alpha, "alpha")?;
        let p_b = self.resolve_param(beta, "beta")?;
        let h = self.builder.beta_vec(name, d, p_a, p_b).map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn dirichlet(&mut self, name: &str, alpha: RealSexp) -> savvy::Result<Sexp> {
        let a_s = validate_finite_real_slice("alpha", alpha.as_slice())?;
        let h = self.builder.dirichlet(name, a_s).map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn dirichlet_vars(&mut self, name: &str, alpha: Sexp) -> savvy::Result<Sexp> {
        let a_vars = self.resolve_var_seq(alpha, "alpha")?;
        let h = self.builder.dirichlet_vars(name, &a_vars).map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn lkj_cholesky(&mut self, name: &str, dim: i32, eta: Sexp) -> savvy::Result<Sexp> {
        let d = validate_positive_usize(dim, "dim")?;
        let p_eta = self.resolve_param(eta, "eta")?;
        let h = self.builder.lkj_cholesky(name, d, p_eta).map_err(so_err)?;
        self.register_lower_tri(name, d, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    // ---- Deterministic Algebra & Vector Reductions ----

    fn deterministic(
        &mut self,
        name: &str,
        op: &str,
        a: Sexp,
        b: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let va = self.resolve_var(a, "a")?;
        let expr = match op.to_ascii_lowercase().as_str() {
            "add" => {
                let vb = self.resolve_var(
                    b.ok_or_else(|| savvy::Error::new("`add` requires second operand `b`"))?,
                    "b",
                )?;
                self.builder.add(va, vb)
            }
            "sub" => {
                let vb = self.resolve_var(
                    b.ok_or_else(|| savvy::Error::new("`sub` requires second operand `b`"))?,
                    "b",
                )?;
                self.builder.sub(va, vb)
            }
            "mul" => {
                let vb = self.resolve_var(
                    b.ok_or_else(|| savvy::Error::new("`mul` requires second operand `b`"))?,
                    "b",
                )?;
                self.builder.mul(va, vb)
            }
            "div" => {
                let vb = self.resolve_var(
                    b.ok_or_else(|| savvy::Error::new("`div` requires second operand `b`"))?,
                    "b",
                )?;
                self.builder.div(va, vb)
            }
            "neg" => self.builder.neg(va),
            "abs" => self.builder.abs(va),
            "exp" => self.builder.exp(va),
            "ln" | "log" => self.builder.ln(va),
            "ln_1p" | "log1p" => self.builder.ln_1p(va),
            "sqrt" => self.builder.sqrt(va),
            "square" | "sq" => self.builder.square(va),
            "tanh" => self.builder.tanh(va),
            "expit" | "inv_logit" => self.builder.expit(va),
            "softplus" => self.builder.softplus(va),
            "logit" => self.builder.logit(va),
            "lgamma" => self.builder.lgamma(va),
            other => {
                return Err(savvy::Error::new(format!(
                    "unsupported deterministic op `{other}` (expected 'add', 'sub', 'mul', 'div', 'neg', 'abs', 'exp', 'ln', 'ln_1p', 'sqrt', 'square', 'tanh', 'expit', 'softplus', 'logit', or 'lgamma')"
                )));
            }
        };
        let det = self.builder.deterministic(name, expr);
        self.vars.insert(name.to_owned(), det);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn dot(&mut self, name: &str, lhs: Sexp, rhs: Sexp) -> savvy::Result<Sexp> {
        let va = self.resolve_var_seq(lhs, "lhs")?;
        let vb = self.resolve_var_seq(rhs, "rhs")?;
        let expr = self.builder.dot(&va, &vb).map_err(so_err)?;
        let det = self.builder.deterministic(name, expr);
        self.vars.insert(name.to_owned(), det);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn linear_combination(
        &mut self,
        name: &str,
        weights: RealSexp,
        vars: Sexp,
    ) -> savvy::Result<Sexp> {
        let w_s = validate_finite_real_slice("weights", weights.as_slice())?;
        let vv = self.resolve_var_seq(vars, "vars")?;
        let expr = self.builder.linear_combination(w_s, &vv).map_err(so_err)?;
        let det = self.builder.deterministic(name, expr);
        self.vars.insert(name.to_owned(), det);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn sum(&mut self, name: &str, vars: Sexp) -> savvy::Result<Sexp> {
        let vv = self.resolve_var_seq(vars, "vars")?;
        let expr = self.builder.sum(&vv);
        let det = self.builder.deterministic(name, expr);
        self.vars.insert(name.to_owned(), det);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    fn logsumexp(&mut self, name: &str, vars: Sexp) -> savvy::Result<Sexp> {
        let vv = self.resolve_var_seq(vars, "vars")?;
        let expr = self.builder.logsumexp(&vv);
        let det = self.builder.deterministic(name, expr);
        self.vars.insert(name.to_owned(), det);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

    // ---- Observed Likelihoods & Potentials ----

    fn observe_normal(
        &mut self,
        name: &str,
        mu: Sexp,
        sigma: Sexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let p_mu = self.resolve_param(mu, "mu")?;
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        self.builder
            .observe_normal(name, p_mu, p_sd, y_s)
            .map_err(so_err)
    }

    fn observe_normal_vec(
        &mut self,
        name: &str,
        mu: Sexp,
        sigma: Sexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let mu_vars = self.resolve_var_seq_or_broadcast(mu, "mu", y_s.len())?;
        let p_sd = self.resolve_param(sigma, "sigma")?;
        self.builder
            .observe_normal_vec(name, &mu_vars, p_sd, y_s)
            .map_err(so_err)
    }

    fn observe_normal_known_sd(
        &mut self,
        name: &str,
        mu: Sexp,
        sigma: RealSexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let sig_s = validate_finite_real_slice("sigma", sigma.as_slice())?;
        let mu_vars = self.resolve_var_seq_or_broadcast(mu, "mu", y_s.len())?;
        self.builder
            .observe_normal_known_sd(name, &mu_vars, sig_s, y_s)
            .map_err(so_err)
    }

    fn observe_normal_vec_sd(
        &mut self,
        name: &str,
        mu: Sexp,
        sigma: Sexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let mu_vars = self.resolve_var_seq_or_broadcast(mu, "mu", y_s.len())?;
        let sd_vars = self.resolve_var_seq_or_broadcast(sigma, "sigma", y_s.len())?;
        self.builder
            .observe_normal_vec_sd(name, &mu_vars, &sd_vars, y_s)
            .map_err(so_err)
    }

    fn observe_linear_normal(
        &mut self,
        name: &str,
        x: RealSexp,
        beta: Sexp,
        sigma: Sexp,
        y: RealSexp,
        intercept: Option<&str>,
    ) -> savvy::Result<()> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let b_vars = self.resolve_var_seq(beta, "beta")?;
        let int_var = match intercept {
            None => None,
            Some(iname) => Some(self.vars.get(iname).copied().ok_or_else(|| {
                savvy::Error::new(format!("unknown intercept variable `{iname}`"))
            })?),
        };
        let p_sd = self.resolve_param(sigma, "sigma")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        self.builder
            .observe_linear_normal(name, x_ref, &b_vars, int_var, p_sd, y_s)
            .map_err(so_err)
    }

    fn observe_bernoulli(&mut self, name: &str, p: &str, y: Sexp) -> savvy::Result<()> {
        let pv = self
            .vars
            .get(p)
            .copied()
            .ok_or_else(|| savvy::Error::new(format!("unknown probability variable `{p}`")))?;
        let y_v = validate_binary_f64_sexp(y, "y")?;
        self.builder
            .observe_bernoulli(name, pv, &y_v)
            .map_err(so_err)
    }

    fn observe_binomial(
        &mut self,
        name: &str,
        n_trials: i32,
        p: &str,
        k: i32,
    ) -> savvy::Result<()> {
        let pv = self
            .vars
            .get(p)
            .copied()
            .ok_or_else(|| savvy::Error::new(format!("unknown probability variable `{p}`")))?;
        let n_u = validate_positive_usize(n_trials, "n_trials")? as u64;
        let k_u = validate_nonneg_usize(k, "k")? as u64;
        self.builder
            .observe_binomial(name, n_u, pv, k_u)
            .map_err(so_err)
    }

    fn observe_bernoulli_logit(&mut self, name: &str, logit_p: Sexp, y: Sexp) -> savvy::Result<()> {
        let y_v = validate_binary_f64_sexp(y, "y")?;
        let lp_vars = self.resolve_var_seq_or_broadcast(logit_p, "logit_p", y_v.len())?;
        self.builder
            .observe_bernoulli_logit(name, &lp_vars, &y_v)
            .map_err(so_err)
    }

    fn observe_linear_bernoulli_logit(
        &mut self,
        name: &str,
        x: RealSexp,
        beta: Sexp,
        y: Sexp,
        intercept: Option<&str>,
    ) -> savvy::Result<()> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let b_vars = self.resolve_var_seq(beta, "beta")?;
        let int_var = match intercept {
            None => None,
            Some(iname) => Some(self.vars.get(iname).copied().ok_or_else(|| {
                savvy::Error::new(format!("unknown intercept variable `{iname}`"))
            })?),
        };
        let y_v = validate_binary_f64_sexp(y, "y")?;
        self.builder
            .observe_linear_bernoulli_logit(name, x_ref, &b_vars, int_var, &y_v)
            .map_err(so_err)
    }

    fn observe_poisson(&mut self, name: &str, rate: Sexp, y: RealSexp) -> savvy::Result<()> {
        let rv = self.resolve_var(rate, "rate")?;
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let log_rate = self.builder.ln(rv);
        let lr_vec = vec![log_rate; y_s.len()];
        self.builder
            .observe_poisson_log(name, &lr_vec, y_s)
            .map_err(so_err)
    }

    fn observe_poisson_log(
        &mut self,
        name: &str,
        log_rate: Sexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let lr_vars = self.resolve_var_seq_or_broadcast(log_rate, "log_rate", y_s.len())?;
        self.builder
            .observe_poisson_log(name, &lr_vars, y_s)
            .map_err(so_err)
    }

    fn observe_linear_poisson_log(
        &mut self,
        name: &str,
        x: RealSexp,
        beta: Sexp,
        y: RealSexp,
        intercept: Option<&str>,
    ) -> savvy::Result<()> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let b_vars = self.resolve_var_seq(beta, "beta")?;
        let int_var = match intercept {
            None => None,
            Some(iname) => Some(self.vars.get(iname).copied().ok_or_else(|| {
                savvy::Error::new(format!("unknown intercept variable `{iname}`"))
            })?),
        };
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        self.builder
            .observe_linear_poisson_log(name, x_ref, &b_vars, int_var, y_s)
            .map_err(so_err)
    }

    fn observe_student_t(
        &mut self,
        name: &str,
        df: Sexp,
        loc: Sexp,
        scale: Sexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let p_df = self.resolve_param(df, "df")?;
        let loc_vars = self.resolve_var_seq_or_broadcast(loc, "loc", y_s.len())?;
        let p_sc = self.resolve_param(scale, "scale")?;
        self.builder
            .observe_student_t(name, p_df, &loc_vars, p_sc, y_s)
            .map_err(so_err)
    }

    fn observe_exponential(&mut self, name: &str, rate: Sexp, y: RealSexp) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let rate_vars = self.resolve_var_seq_or_broadcast(rate, "rate", y_s.len())?;
        self.builder
            .observe_exponential(name, &rate_vars, y_s)
            .map_err(so_err)
    }

    fn observe_gamma(
        &mut self,
        name: &str,
        shape: Sexp,
        rate: Sexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let p_sh = self.resolve_param(shape, "shape")?;
        let rate_vars = self.resolve_var_seq_or_broadcast(rate, "rate", y_s.len())?;
        self.builder
            .observe_gamma(name, p_sh, &rate_vars, y_s)
            .map_err(so_err)
    }

    fn observe_beta(
        &mut self,
        name: &str,
        alpha: Sexp,
        beta: Sexp,
        y: RealSexp,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let a_vars = self.resolve_var_seq_or_broadcast(alpha, "alpha", y_s.len())?;
        let b_vars = self.resolve_var_seq_or_broadcast(beta, "beta", y_s.len())?;
        self.builder
            .observe_beta(name, &a_vars, &b_vars, y_s)
            .map_err(so_err)
    }

    fn observe_multinomial(&mut self, name: &str, probs: Sexp, counts: Sexp) -> savvy::Result<()> {
        let cnt_usize = validate_nonneg_usize_sexp(counts, "counts")?;
        let cnt_u64: Vec<u64> = cnt_usize.into_iter().map(|c| c as u64).collect();
        let p_vars = self.resolve_var_seq(probs, "probs")?;
        self.builder
            .observe_multinomial(name, &p_vars, &cnt_u64)
            .map_err(so_err)
    }

    fn add_potential(&mut self, name: &str, logp_var: Sexp) -> savvy::Result<()> {
        let v = self.resolve_var(logp_var, "logp_var")?;
        self.builder.add_potential(name, v);
        Ok(())
    }

    // ---- Inference Entrypoints ----

    fn sample_nuts(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_accept: f64,
        max_treedepth: i32,
        mass_matrix: &str,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        sample_compiled_nuts(
            &compiled,
            n_chains,
            n_warmup,
            n_draws,
            target_accept,
            max_treedepth,
            mass_matrix,
            max_rank,
            compute_log_lik,
            seed,
        )
    }

    fn sample_hmc(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        n_leapfrog: i32,
        target_accept: f64,
        mass_matrix: &str,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        sample_compiled_hmc(
            &compiled,
            n_chains,
            n_warmup,
            n_draws,
            n_leapfrog,
            target_accept,
            mass_matrix,
            max_rank,
            compute_log_lik,
            seed,
        )
    }

    fn sample_walnuts(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_accept: f64,
        max_treedepth: i32,
        max_delta_h: f64,
        max_halving_level: i32,
        micro_energy_tol: f64,
        max_stop_prob: f64,
        mass_matrix: &str,
        init_radius: f64,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
        init_step_size: Option<f64>,
        init: Option<RealSexp>,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        sample_compiled_walnuts(
            &compiled,
            n_chains,
            n_warmup,
            n_draws,
            target_accept,
            max_treedepth,
            max_delta_h,
            max_halving_level,
            micro_energy_tol,
            max_stop_prob,
            mass_matrix,
            max_rank,
            init_step_size,
            init,
            init_radius,
            compute_log_lik,
            seed,
        )
    }

    fn sample_mclmc(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_eevpd: f64,
        max_eevpd: f64,
        adapt_mass_matrix: bool,
        init_radius: f64,
        compute_log_lik: bool,
        seed: i32,
        init_step_size: Option<f64>,
        init_l: Option<f64>,
        init: Option<RealSexp>,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        sample_compiled_mclmc(
            &compiled,
            n_chains,
            n_warmup,
            n_draws,
            target_eevpd,
            max_eevpd,
            init_step_size,
            init_l,
            adapt_mass_matrix,
            init,
            init_radius,
            compute_log_lik,
            seed,
        )
    }

    fn sample_slice(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        initial_width: f64,
        max_stepping_out: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        sample_compiled_slice(
            &compiled,
            n_chains,
            n_warmup,
            n_draws,
            initial_width,
            max_stepping_out,
            compute_log_lik,
            seed,
        )
    }

    fn sample_metropolis(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        initial_scale: f64,
        target_accept: f64,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        sample_compiled_metropolis(
            &compiled,
            n_chains,
            n_warmup,
            n_draws,
            initial_scale,
            target_accept,
            compute_log_lik,
            seed,
        )
    }

    fn fit_advi(
        &self,
        mode: &str,
        max_iter: i32,
        learning_rate: f64,
        mc_samples: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        fit_compiled_advi(
            &compiled,
            mode,
            max_iter,
            learning_rate,
            mc_samples,
            n_draws,
            compute_log_lik,
            seed,
        )
    }

    fn fit_laplace(
        &self,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        fit_compiled_laplace(&compiled, max_iter, n_draws, compute_log_lik, seed)
    }

    fn fit_pathfinder(
        &self,
        n_paths: i32,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        fit_compiled_pathfinder(&compiled, n_paths, max_iter, n_draws, compute_log_lik, seed)
    }

    fn sample_smc(
        &self,
        n_chains: i32,
        n_particles: i32,
        ess_threshold: f64,
        n_rejuvenation_steps: i32,
        kernel: &str,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        sample_compiled_smc(
            &compiled,
            n_chains,
            n_particles,
            ess_threshold,
            n_rejuvenation_steps,
            kernel,
            compute_log_lik,
            seed,
        )
    }

    fn eval_marginal_laplace(
        &self,
        theta: RealSexp,
        theta_indices: IntegerSexp,
        latent_indices: IntegerSexp,
        inner_max_iter: i32,
        inner_grad_tol: f64,
        max_lm_damping: f64,
        u_init: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let compiled = self.builder.compile().map_err(so_err)?;
        let handle = BayesCompiledModelHandle { model: compiled };
        handle.eval_marginal_laplace(
            theta,
            theta_indices,
            latent_indices,
            inner_max_iter,
            inner_grad_tol,
            max_lm_damping,
            u_init,
        )
    }

    fn fit_marginal_laplace(
        &self,
        theta_indices: IntegerSexp,
        latent_indices: IntegerSexp,
        inner_max_iter: i32,
        inner_grad_tol: f64,
        outer_max_iter: i32,
        outer_grad_tol: f64,
        compute_outer_hessian: bool,
        fd_step: f64,
        max_lm_damping: f64,
        init_theta: Option<RealSexp>,
        init_u: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let compiled = self.builder.compile().map_err(so_err)?;
        let handle = BayesCompiledModelHandle { model: compiled };
        handle.fit_marginal_laplace(
            theta_indices,
            latent_indices,
            inner_max_iter,
            inner_grad_tol,
            outer_max_iter,
            outer_grad_tol,
            compute_outer_hessian,
            fd_step,
            max_lm_damping,
            init_theta,
            init_u,
        )
    }
}

// =============================================================================
// Standalone ArviZ-Grade Diagnostics, Model Comparison, and Bayes Factors
// =============================================================================

#[savvy]
fn rs_bayes_rhat(chains: RealSexp) -> savvy::Result<Sexp> {
    let ch = extract_chains_matrix(&chains)?;
    let val = r_hat(&ch).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_bayes_ess_bulk(chains: RealSexp) -> savvy::Result<Sexp> {
    let ch = extract_chains_matrix(&chains)?;
    let val = ess_bulk(&ch).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_bayes_ess_tail(chains: RealSexp) -> savvy::Result<Sexp> {
    let ch = extract_chains_matrix(&chains)?;
    let val = ess_tail(&ch).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_bayes_mcse_mean(chains: RealSexp) -> savvy::Result<Sexp> {
    let ch = extract_chains_matrix(&chains)?;
    let val = mcse_mean(&ch).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_bayes_mcse_sd(chains: RealSexp) -> savvy::Result<Sexp> {
    let ch = extract_chains_matrix(&chains)?;
    let val = mcse_sd(&ch).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_bayes_hdi(samples: RealSexp, prob: f64) -> savvy::Result<Sexp> {
    let s = validate_finite_real_slice("samples", samples.as_slice())?;
    let p = validate_scalar_f64(prob, "prob")?;
    let (lo, hi) = hdi(s, p).map_err(so_err)?;
    let mut out = OwnedRealSexp::try_from_slice([lo, hi])?;
    out.set_names(["lower", "upper"])?;
    out.set_attrib("prob", OwnedRealSexp::try_from_scalar(p)?.into())?;
    Ok(out.into())
}

#[savvy]
fn rs_bayes_eti(samples: RealSexp, prob: f64) -> savvy::Result<Sexp> {
    let s = validate_finite_real_slice("samples", samples.as_slice())?;
    let p = validate_scalar_f64(prob, "prob")?;
    let (lo, hi) = eti(s, p).map_err(so_err)?;
    let mut out = OwnedRealSexp::try_from_slice([lo, hi])?;
    out.set_names(["lower", "upper"])?;
    out.set_attrib("prob", OwnedRealSexp::try_from_scalar(p)?.into())?;
    Ok(out.into())
}

#[savvy]
fn rs_bayes_bfmi_per_chain(energies: RealSexp) -> savvy::Result<Sexp> {
    let en = extract_chains_matrix(&energies)?;
    let vals = bfmi_per_chain(&en).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_bayes_psis_loo(log_lik: RealSexp) -> savvy::Result<Sexp> {
    let ll = extract_log_lik_3d(&log_lik)?;
    let res = psis_loo(&ll).map_err(so_err)?;
    psis_loo_to_r(res)
}

#[savvy]
fn rs_bayes_psis_smooth_log_weights(log_weights: RealSexp, r_eff: f64) -> savvy::Result<Sexp> {
    let lw = validate_finite_real_slice("log_weights", log_weights.as_slice())?;
    let re = validate_scalar_f64(r_eff, "r_eff")?;
    let (smoothed, pareto_k) = psis_smooth_log_weights(lw, re).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(
        0,
        "smoothed_log_weights",
        OwnedRealSexp::try_from_slice(&smoothed)?,
    )?;
    out.set_name_and_value(1, "pareto_k", OwnedRealSexp::try_from_scalar(pareto_k)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_bayes_waic(log_lik: RealSexp) -> savvy::Result<Sexp> {
    let ll = extract_log_lik_3d(&log_lik)?;
    let res = waic(&ll).map_err(so_err)?;
    waic_to_r(res)
}

#[savvy]
fn rs_bayes_compare_models(
    models: ListSexp,
    method: &str,
    n_boot: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let sd = validate_seed(seed)?;
    let w_method = parse_weight_method(method, nb, sd)?;
    let mut entries: Vec<(String, PsisLooResult)> = Vec::with_capacity(models.len());

    for (idx, (raw_name, sexp)) in models.iter().enumerate() {
        let label = if raw_name.is_empty() {
            format!("model_{}", idx + 1)
        } else {
            raw_name.to_owned()
        };
        let loo_res = match sexp.into_typed() {
            TypedSexp::Real(r) => {
                let ll = extract_log_lik_3d(&r)?;
                psis_loo(&ll).map_err(so_err)?
            }
            TypedSexp::List(l) => extract_psis_loo_from_list(&l, &label)?,
            _ => {
                return Err(savvy::Error::new(format!(
                    "model `{label}` must be a 3D numeric log-likelihood array or PSIS-LOO result list"
                )));
            }
        };
        entries.push((label, loo_res));
    }

    let pairs: Vec<(&str, &PsisLooResult)> = entries.iter().map(|(n, r)| (n.as_str(), r)).collect();
    let cmp = compare_models(&pairs, w_method).map_err(so_err)?;

    let names: Vec<String> = cmp.rows.iter().map(|r| r.name.clone()).collect();
    let ranks: Vec<i32> = cmp.rows.iter().map(|r| usize_to_i32(r.rank)).collect();
    let elpd_loo: Vec<f64> = cmp.rows.iter().map(|r| r.elpd_loo).collect();
    let p_loo: Vec<f64> = cmp.rows.iter().map(|r| r.p_loo).collect();
    let elpd_diff: Vec<f64> = cmp.rows.iter().map(|r| r.elpd_diff).collect();
    let se: Vec<f64> = cmp.rows.iter().map(|r| r.se).collect();
    let dse: Vec<f64> = cmp.rows.iter().map(|r| r.dse).collect();
    let weight: Vec<f64> = cmp.rows.iter().map(|r| r.weight).collect();

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "method",
        OwnedStringSexp::try_from_scalar(weight_method_label(cmp.method))?,
    )?;
    out.set_name_and_value(1, "name", OwnedStringSexp::try_from_slice(&names)?)?;
    out.set_name_and_value(2, "rank", OwnedIntegerSexp::try_from_slice(&ranks)?)?;
    out.set_name_and_value(3, "elpd_loo", OwnedRealSexp::try_from_slice(&elpd_loo)?)?;
    out.set_name_and_value(4, "p_loo", OwnedRealSexp::try_from_slice(&p_loo)?)?;
    out.set_name_and_value(5, "elpd_diff", OwnedRealSexp::try_from_slice(&elpd_diff)?)?;
    out.set_name_and_value(6, "se", OwnedRealSexp::try_from_slice(&se)?)?;
    out.set_name_and_value(7, "dse", OwnedRealSexp::try_from_slice(&dse)?)?;
    out.set_name_and_value(8, "weight", OwnedRealSexp::try_from_slice(&weight)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_bayes_factor(log_z_1: f64, log_z_0: f64) -> savvy::Result<Sexp> {
    let lz1 = validate_scalar_f64(log_z_1, "log_z_1")?;
    let lz0 = validate_scalar_f64(log_z_0, "log_z_0")?;
    let res = bayes_factor(lz1, lz0).map_err(so_err)?;
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "log_bf_10",
        OwnedRealSexp::try_from_scalar(res.log_bf_10)?,
    )?;
    out.set_name_and_value(1, "bf_10", OwnedRealSexp::try_from_scalar(res.bf_10)?)?;
    out.set_name_and_value(2, "bf_01", OwnedRealSexp::try_from_scalar(res.bf_01)?)?;
    out.set_name_and_value(
        3,
        "evidence",
        OwnedStringSexp::try_from_scalar(&res.evidence)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_bayes_savage_dickey_bf(
    posterior_draws: RealSexp,
    prior_density_at_null: f64,
    null_value: f64,
) -> savvy::Result<Sexp> {
    let draws = validate_finite_real_slice("posterior_draws", posterior_draws.as_slice())?;
    let prior_d = validate_scalar_f64(prior_density_at_null, "prior_density_at_null")?;
    let nv = validate_scalar_f64(null_value, "null_value")?;
    let res = savage_dickey_bf(draws, prior_d, nv).map_err(so_err)?;
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "null_value",
        OwnedRealSexp::try_from_scalar(res.null_value)?,
    )?;
    out.set_name_and_value(
        1,
        "prior_density",
        OwnedRealSexp::try_from_scalar(res.prior_density)?,
    )?;
    out.set_name_and_value(
        2,
        "posterior_density",
        OwnedRealSexp::try_from_scalar(res.posterior_density)?,
    )?;
    out.set_name_and_value(
        3,
        "bandwidth",
        OwnedRealSexp::try_from_scalar(res.bandwidth)?,
    )?;
    out.set_name_and_value(4, "bf_10", OwnedRealSexp::try_from_scalar(res.bf_10)?)?;
    out.set_name_and_value(5, "bf_01", OwnedRealSexp::try_from_scalar(res.bf_01)?)?;
    out.set_name_and_value(
        6,
        "log_bf_10",
        OwnedRealSexp::try_from_scalar(res.log_bf_10)?,
    )?;
    Ok(out.into())
}

// =============================================================================
// High-Level Bayesian Modeling Presets
// =============================================================================

#[savvy]
fn rs_bayes_lm(
    x: RealSexp,
    y: RealSexp,
    fit_intercept: bool,
    beta_prior_sd: f64,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let cfg = BayesLinearConfig {
        fit_intercept,
        beta_prior_sd: validate_scalar_f64(beta_prior_sd, "beta_prior_sd")?,
        nuts: NutsConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            compute_log_lik: true,
            seed: validate_seed(seed)?,
            ..NutsConfig::default()
        },
        ..BayesLinearConfig::default()
    };
    let res = bayesian_linear_regression(x_ref, y_s, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("elpd_loo".to_owned(), vec![res.loo.elpd_loo]),
        ("waic".to_owned(), vec![res.waic.waic]),
    ];
    Ok(BayesIdataHandle {
        idata: res.inference_data,
        method: "bayes_lm".to_owned(),
        extras_num,
    })
}

#[savvy]
fn rs_bayes_logit(
    x: RealSexp,
    y: Sexp,
    fit_intercept: bool,
    beta_prior_sd: f64,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    seed: i32,
) -> savvy::Result<BayesIdataHandle> {
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let y_v = validate_binary_f64_sexp(y, "y")?;
    let cfg = BayesLogisticConfig {
        fit_intercept,
        beta_prior_sd: validate_scalar_f64(beta_prior_sd, "beta_prior_sd")?,
        nuts: NutsConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            compute_log_lik: true,
            seed: validate_seed(seed)?,
            ..NutsConfig::default()
        },
        ..BayesLogisticConfig::default()
    };
    let res = bayesian_logistic_regression(x_ref, &y_v, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("elpd_loo".to_owned(), vec![res.loo.elpd_loo]),
        ("waic".to_owned(), vec![res.waic.waic]),
    ];
    Ok(BayesIdataHandle {
        idata: res.inference_data,
        method: "bayes_logit".to_owned(),
        extras_num,
    })
}

#[savvy]
fn rs_bayes_hierarchical_normal_model(
    y: RealSexp,
    sigma: RealSexp,
    centered: bool,
    mu_prior_loc: Option<f64>,
    mu_prior_scale: Option<f64>,
    tau_prior_scale: Option<f64>,
) -> savvy::Result<BayesCompiledModelHandle> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let sig_s = validate_finite_real_slice("sigma", sigma.as_slice())?;
    let model = if mu_prior_loc.is_none() && mu_prior_scale.is_none() && tau_prior_scale.is_none() {
        hierarchical_normal_model(y_s, sig_s, centered).map_err(so_err)?
    } else {
        let def = HierarchicalNormalConfig::default();
        let cfg = HierarchicalNormalConfig {
            centered,
            mu_prior_loc: match mu_prior_loc {
                Some(v) => validate_scalar_f64(v, "mu_prior_loc")?,
                None => def.mu_prior_loc,
            },
            mu_prior_scale: match mu_prior_scale {
                Some(v) => validate_scalar_f64(v, "mu_prior_scale")?,
                None => def.mu_prior_scale,
            },
            tau_prior_scale: match tau_prior_scale {
                Some(v) => validate_scalar_f64(v, "tau_prior_scale")?,
                None => def.tau_prior_scale,
            },
            ..def
        };
        hierarchical_normal_model_configured(y_s, sig_s, &cfg).map_err(so_err)?
    };
    Ok(BayesCompiledModelHandle { model })
}

#[savvy]
fn rs_bayes_fit_hierarchical_normal(
    y: RealSexp,
    sigma: RealSexp,
    centered: bool,
    mu_prior_loc: f64,
    mu_prior_scale: f64,
    tau_prior_scale: f64,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    target_accept: f64,
    max_treedepth: i32,
    mass_matrix: &str,
    hdi_prob: f64,
    seed: i32,
    max_rank: Option<i32>,
) -> savvy::Result<BayesIdataHandle> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let sig_s = validate_finite_real_slice("sigma", sigma.as_slice())?;
    let cfg = HierarchicalNormalConfig {
        centered,
        mu_prior_loc: validate_scalar_f64(mu_prior_loc, "mu_prior_loc")?,
        mu_prior_scale: validate_scalar_f64(mu_prior_scale, "mu_prior_scale")?,
        tau_prior_scale: validate_scalar_f64(tau_prior_scale, "tau_prior_scale")?,
        hdi_prob: validate_scalar_f64(hdi_prob, "hdi_prob")?,
        nuts: NutsConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            target_accept: validate_scalar_f64(target_accept, "target_accept")?,
            max_treedepth: validate_positive_usize(max_treedepth, "max_treedepth")?,
            mass_matrix: parse_mass_matrix(mass_matrix, max_rank)?,
            compute_log_lik: true,
            seed: validate_seed(seed)?,
            ..NutsConfig::default()
        },
    };
    let res = fit_hierarchical_normal(y_s, sig_s, &cfg).map_err(so_err)?;
    let extras_num = vec![
        ("elpd_loo".to_owned(), vec![res.loo.elpd_loo]),
        ("waic".to_owned(), vec![res.waic.waic]),
        ("bfmi".to_owned(), res.summary.bfmi),
    ];
    Ok(BayesIdataHandle {
        idata: res.inference_data,
        method: "hierarchical_normal".to_owned(),
        extras_num,
    })
}

// =============================================================================
// Wave A4b + A4c: Sparse Marginal Laplace, BayesFormulaModel & Calibration Suite
// =============================================================================

fn parse_bayes_family(name: &str) -> savvy::Result<BayesFamily> {
    match name.to_ascii_lowercase().as_str() {
        "gaussian" | "normal" => Ok(BayesFamily::Gaussian),
        "student_t" | "student-t" | "studentt" | "t" => Ok(BayesFamily::StudentT),
        "bernoulli" => Ok(BayesFamily::Bernoulli),
        "binomial" => Ok(BayesFamily::Binomial),
        "poisson" => Ok(BayesFamily::Poisson),
        "negative_binomial" | "negative-binomial" | "negbin" | "nb" | "nb2" => {
            Ok(BayesFamily::NegativeBinomial)
        }
        other => Err(savvy::Error::new(format!(
            "invalid Bayes family `{other}` (expected 'gaussian', 'student_t', 'bernoulli', 'binomial', 'poisson', or 'negative_binomial')"
        ))),
    }
}

fn bayes_family_label(family: BayesFamily) -> &'static str {
    match family {
        BayesFamily::Gaussian => "gaussian",
        BayesFamily::StudentT => "student_t",
        BayesFamily::Bernoulli => "bernoulli",
        BayesFamily::Binomial => "binomial",
        BayesFamily::Poisson => "poisson",
        BayesFamily::NegativeBinomial => "negative_binomial",
    }
}

fn parse_random_effects_param(name: &str) -> savvy::Result<RandomEffectsParam> {
    match name.to_ascii_lowercase().as_str() {
        "non_centered" | "non-centered" | "noncentered" | "ncp" => {
            Ok(RandomEffectsParam::NonCentered)
        }
        "centered" | "cp" => Ok(RandomEffectsParam::Centered),
        other => Err(savvy::Error::new(format!(
            "invalid random_effects_param `{other}` (expected 'non_centered' or 'centered')"
        ))),
    }
}

fn random_effects_param_label(param: RandomEffectsParam) -> &'static str {
    match param {
        RandomEffectsParam::NonCentered => "non_centered",
        RandomEffectsParam::Centered => "centered",
    }
}

fn parse_auto_scale_prior(name: &str) -> savvy::Result<AutoScalePrior> {
    match name.to_ascii_lowercase().as_str() {
        "exponential" | "exp" => Ok(AutoScalePrior::Exponential),
        "half_normal" | "half-normal" | "halfnormal" => Ok(AutoScalePrior::HalfNormal),
        "half_cauchy" | "half-cauchy" | "halfcauchy" => Ok(AutoScalePrior::HalfCauchy),
        other => Err(savvy::Error::new(format!(
            "invalid scale_prior `{other}` (expected 'exponential', 'half_normal', or 'half_cauchy')"
        ))),
    }
}

fn parse_1based_indices(sexp: &IntegerSexp, name: &str) -> savvy::Result<Vec<usize>> {
    let raw = sexp.as_slice();
    let mut out = Vec::with_capacity(raw.len());
    for (pos, &v) in raw.iter().enumerate() {
        if is_r_na_int(v) {
            return Err(savvy::Error::new(format!(
                "`{name}` contains NA_integer_ at 1-based position {}",
                pos + 1
            )));
        }
        if v <= 0 {
            return Err(savvy::Error::new(format!(
                "`{name}` must contain positive 1-based integers (>= 1), got {v} at 1-based position {}",
                pos + 1
            )));
        }
        let idx = usize::try_from(v - 1).map_err(|_| {
            savvy::Error::new(format!(
                "`{name}` index {v} out of range at 1-based position {}",
                pos + 1
            ))
        })?;
        out.push(idx);
    }
    Ok(out)
}

fn usize_indices_to_1based_r(indices: &[usize]) -> savvy::Result<OwnedIntegerSexp> {
    let vals: Vec<i32> = indices.iter().map(|&idx| usize_to_i32(idx + 1)).collect();
    OwnedIntegerSexp::try_from_slice(&vals)
}

fn row_major_to_r_matrix(vals: &[f64], nrows: usize, ncols: usize) -> savvy::Result<Sexp> {
    if vals.len() != nrows * ncols {
        return Err(savvy::Error::new(format!(
            "row-major matrix buffer length ({}) does not match {} x {}",
            vals.len(),
            nrows,
            ncols
        )));
    }
    let mut out = OwnedRealSexp::new(nrows * ncols)?;
    {
        let buf = out.as_mut_slice();
        for j in 0..ncols {
            for i in 0..nrows {
                buf[j * nrows + i] = vals[i * ncols + j];
            }
        }
    }
    out.set_dim(&[nrows, ncols])?;
    Ok(out.into())
}

fn extract_3d_real_array(arr: &RealSexp, name: &str) -> savvy::Result<Vec<Vec<Vec<f64>>>> {
    let dim = arr.get_dim().ok_or_else(|| {
        savvy::Error::new(format!("`{name}` must be a 3D numeric array [d1, d2, d3]"))
    })?;
    if dim.len() != 3 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a 3D numeric array, got {}D",
            dim.len()
        )));
    }
    let d0 = validate_positive_usize(dim[0], &format!("{name} dim[1]"))?;
    let d1 = validate_positive_usize(dim[1], &format!("{name} dim[2]"))?;
    let d2 = validate_positive_usize(dim[2], &format!("{name} dim[3]"))?;
    let slice = validate_finite_real_slice(name, arr.as_slice())?;
    let mut out = vec![vec![vec![0.0_f64; d2]; d1]; d0];
    for k in 0..d2 {
        for j in 0..d1 {
            for i in 0..d0 {
                out[i][j][k] = slice[i + d0 * (j + d1 * k)];
            }
        }
    }
    Ok(out)
}

fn extract_2d_real_rows(mat: &RealSexp, name: &str) -> savvy::Result<Vec<Vec<f64>>> {
    let m = real_matrix_as_mat_ref(mat, name)?;
    let nr = m.nrows();
    let nc = m.ncols();
    let mut out = Vec::with_capacity(nr);
    for i in 0..nr {
        let mut row = Vec::with_capacity(nc);
        for j in 0..nc {
            row.push(m[(i, j)]);
        }
        out.push(row);
    }
    Ok(out)
}

fn extract_2d_nonneg_usize_matrix(ranks: Sexp, name: &str) -> savvy::Result<Vec<Vec<usize>>> {
    match ranks.into_typed() {
        TypedSexp::Integer(iv) => {
            let dim = iv.get_dim().ok_or_else(|| {
                savvy::Error::new(format!(
                    "`{name}` must be a 2D integer matrix [n_sims, n_params]"
                ))
            })?;
            if dim.len() != 2 {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a 2D matrix, got {}D",
                    dim.len()
                )));
            }
            let nr = validate_positive_usize(dim[0], &format!("{name} nrow"))?;
            let nc = validate_positive_usize(dim[1], &format!("{name} ncol"))?;
            let raw = iv.as_slice();
            let mut out = vec![vec![0usize; nc]; nr];
            for j in 0..nc {
                for i in 0..nr {
                    let v = raw[j * nr + i];
                    if is_r_na_int(v) {
                        return Err(savvy::Error::new(format!(
                            "`{name}` contains NA_integer_ at row {}, col {}",
                            i + 1,
                            j + 1
                        )));
                    }
                    if v < 0 {
                        return Err(savvy::Error::new(format!(
                            "`{name}` must be non-negative; got {v} at row {}, col {}",
                            i + 1,
                            j + 1
                        )));
                    }
                    out[i][j] = usize::try_from(v).unwrap_or(0);
                }
            }
            Ok(out)
        }
        TypedSexp::Real(rv) => {
            let dim = rv.get_dim().ok_or_else(|| {
                savvy::Error::new(format!(
                    "`{name}` must be a 2D numeric matrix [n_sims, n_params]"
                ))
            })?;
            if dim.len() != 2 {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a 2D matrix, got {}D",
                    dim.len()
                )));
            }
            let nr = validate_positive_usize(dim[0], &format!("{name} nrow"))?;
            let nc = validate_positive_usize(dim[1], &format!("{name} ncol"))?;
            let slice = validate_finite_real_slice(name, rv.as_slice())?;
            let mut out = vec![vec![0usize; nc]; nr];
            for j in 0..nc {
                for i in 0..nr {
                    let v = slice[j * nr + i];
                    if v < 0.0 || v.fract() != 0.0 || v > (i32::MAX as f64) {
                        return Err(savvy::Error::new(format!(
                            "`{name}` must contain non-negative integer values; got {v} at row {}, col {}",
                            i + 1,
                            j + 1
                        )));
                    }
                    out[i][j] = v as usize;
                }
            }
            Ok(out)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a 2D integer or integer-valued numeric matrix, got `{ty}`"
            )))
        }
    }
}

fn parse_opt_param_names(
    names: Option<StringSexp>,
    arg: &str,
) -> savvy::Result<Option<Vec<String>>> {
    match names {
        None => Ok(None),
        Some(sv) => {
            let mut out = Vec::with_capacity(sv.len());
            for (idx, s) in sv.iter().enumerate() {
                if s.is_na() {
                    return Err(savvy::Error::new(format!(
                        "`{arg}` contains NA_character_ at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(s.to_owned());
            }
            Ok(Some(out))
        }
    }
}

fn sparse_laplace_eval_to_r(ev: SparseLaplaceEval) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "theta", OwnedRealSexp::try_from_slice(&ev.theta)?)?;
    out.set_name_and_value(1, "u_hat", OwnedRealSexp::try_from_slice(&ev.u_hat)?)?;
    out.set_name_and_value(
        2,
        "joint_logp",
        OwnedRealSexp::try_from_scalar(ev.joint_logp)?,
    )?;
    out.set_name_and_value(
        3,
        "log_det_h_uu",
        OwnedRealSexp::try_from_scalar(ev.log_det_h_uu)?,
    )?;
    out.set_name_and_value(
        4,
        "marginal_logp",
        OwnedRealSexp::try_from_scalar(ev.marginal_logp)?,
    )?;
    out.set_name_and_value(
        5,
        "grad_theta",
        OwnedRealSexp::try_from_slice(&ev.grad_theta)?,
    )?;
    out.set_name_and_value(
        6,
        "inner_grad_inf_norm",
        OwnedRealSexp::try_from_scalar(ev.inner_grad_inf_norm)?,
    )?;
    out.set_name_and_value(
        7,
        "inner_iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(ev.inner_iterations))?,
    )?;
    out.set_name_and_value(
        8,
        "n_colors",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(ev.n_colors))?,
    )?;
    out.set_name_and_value(
        9,
        "nnz_h_uu_lower",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(ev.nnz_h_uu_lower))?,
    )?;
    Ok(out.into())
}

fn sparse_laplace_result_to_r(res: SparseLaplaceResult) -> savvy::Result<Sexp> {
    let d_theta = res.theta_hat.len();
    let mut out = OwnedListSexp::new(16, true)?;
    out.set_name_and_value(
        0,
        "theta_hat",
        OwnedRealSexp::try_from_slice(&res.theta_hat)?,
    )?;
    out.set_name_and_value(1, "u_hat", OwnedRealSexp::try_from_slice(&res.u_hat)?)?;
    out.set_name_and_value(
        2,
        "joint_logp",
        OwnedRealSexp::try_from_scalar(res.joint_logp)?,
    )?;
    out.set_name_and_value(
        3,
        "log_det_h_uu",
        OwnedRealSexp::try_from_scalar(res.log_det_h_uu)?,
    )?;
    out.set_name_and_value(
        4,
        "marginal_logp",
        OwnedRealSexp::try_from_scalar(res.marginal_logp)?,
    )?;
    out.set_name_and_value(
        5,
        "grad_theta",
        OwnedRealSexp::try_from_slice(&res.grad_theta)?,
    )?;
    match res.outer_hessian_row_major {
        Some(ref h) => out.set_name_and_value(
            6,
            "outer_hessian",
            row_major_to_r_matrix(h, d_theta, d_theta)?,
        )?,
        None => out.set_name_and_value(6, "outer_hessian", NullSexp)?,
    }
    match res.theta_cov_row_major {
        Some(ref c) => {
            out.set_name_and_value(7, "theta_cov", row_major_to_r_matrix(c, d_theta, d_theta)?)?
        }
        None => out.set_name_and_value(7, "theta_cov", NullSexp)?,
    }
    match res.theta_se {
        Some(ref se) => {
            out.set_name_and_value(8, "theta_se", OwnedRealSexp::try_from_slice(se)?)?
        }
        None => out.set_name_and_value(8, "theta_se", NullSexp)?,
    }
    out.set_name_and_value(
        9,
        "u_conditional_var",
        OwnedRealSexp::try_from_slice(&res.u_conditional_var)?,
    )?;
    match res.u_marginal_var {
        Some(ref v) => {
            out.set_name_and_value(10, "u_marginal_var", OwnedRealSexp::try_from_slice(v)?)?
        }
        None => out.set_name_and_value(10, "u_marginal_var", NullSexp)?,
    }
    out.set_name_and_value(
        11,
        "outer_iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.outer_iterations))?,
    )?;
    out.set_name_and_value(
        12,
        "outer_converged",
        OwnedLogicalSexp::try_from_scalar(res.outer_converged)?,
    )?;
    out.set_name_and_value(
        13,
        "n_colors",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_colors))?,
    )?;
    out.set_name_and_value(
        14,
        "nnz_h_uu_lower",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.nnz_h_uu_lower))?,
    )?;
    out.set_name_and_value(
        15,
        "nnz_chol_l",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.nnz_chol_l))?,
    )?;
    Ok(out.into())
}

fn sbc_result_to_r(res: SbcResult) -> savvy::Result<Sexp> {
    let mut params = OwnedListSexp::new(res.params.len(), true)?;
    for (idx, p) in res.params.into_iter().enumerate() {
        let ranks_i32: Vec<i32> = p.ranks.iter().map(|&r| usize_to_i32(r)).collect();
        let mut entry = OwnedListSexp::new(15, true)?;
        entry.set_name_and_value(0, "name", OwnedStringSexp::try_from_scalar(&p.name)?)?;
        entry.set_name_and_value(1, "ranks", OwnedIntegerSexp::try_from_slice(&ranks_i32)?)?;
        entry.set_name_and_value(2, "grid", OwnedRealSexp::try_from_slice(&p.grid)?)?;
        entry.set_name_and_value(3, "ecdf_diff", OwnedRealSexp::try_from_slice(&p.ecdf_diff)?)?;
        entry.set_name_and_value(
            4,
            "envelope_lower",
            OwnedRealSexp::try_from_slice(&p.envelope_lower)?,
        )?;
        entry.set_name_and_value(
            5,
            "envelope_upper",
            OwnedRealSexp::try_from_slice(&p.envelope_upper)?,
        )?;
        entry.set_name_and_value(6, "gamma", OwnedRealSexp::try_from_scalar(p.gamma)?)?;
        entry.set_name_and_value(7, "gamma_obs", OwnedRealSexp::try_from_scalar(p.gamma_obs)?)?;
        entry.set_name_and_value(
            8,
            "ecdf_p_value",
            OwnedRealSexp::try_from_scalar(p.ecdf_p_value)?,
        )?;
        entry.set_name_and_value(
            9,
            "pass_simultaneous_envelope",
            OwnedLogicalSexp::try_from_scalar(p.pass_simultaneous_envelope)?,
        )?;
        entry.set_name_and_value(
            10,
            "chi2_stat",
            OwnedRealSexp::try_from_scalar(p.chi2_stat)?,
        )?;
        entry.set_name_and_value(
            11,
            "chi2_df",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(p.chi2_df))?,
        )?;
        entry.set_name_and_value(
            12,
            "chi2_p_value",
            OwnedRealSexp::try_from_scalar(p.chi2_p_value)?,
        )?;
        entry.set_name_and_value(13, "ks_stat", OwnedRealSexp::try_from_scalar(p.ks_stat)?)?;
        entry.set_name_and_value(
            14,
            "ks_p_value",
            OwnedRealSexp::try_from_scalar(p.ks_p_value)?,
        )?;
        params.set_name_and_value(idx, &p.name, entry)?;
    }

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "n_sims",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_sims))?,
    )?;
    out.set_name_and_value(
        1,
        "max_rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.max_rank))?,
    )?;
    out.set_name_and_value(2, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(3, "params", params)?;
    out.set_name_and_value(
        4,
        "min_p_value",
        OwnedRealSexp::try_from_scalar(res.min_p_value)?,
    )?;
    out.set_name_and_value(
        5,
        "pass_simultaneous_envelope",
        OwnedLogicalSexp::try_from_scalar(res.pass_simultaneous_envelope)?,
    )?;
    out.set_name_and_value(6, "passed", OwnedLogicalSexp::try_from_scalar(res.passed)?)?;
    Ok(out.into())
}

fn loo_pit_result_to_r(res: LooPitResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(0, "u_values", OwnedRealSexp::try_from_slice(&res.u_values)?)?;
    out.set_name_and_value(1, "pareto_k", OwnedRealSexp::try_from_slice(&res.pareto_k)?)?;
    out.set_name_and_value(
        2,
        "n_high_pareto_k",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_high_pareto_k))?,
    )?;
    out.set_name_and_value(3, "grid", OwnedRealSexp::try_from_slice(&res.grid)?)?;
    out.set_name_and_value(
        4,
        "ecdf_diff",
        OwnedRealSexp::try_from_slice(&res.ecdf_diff)?,
    )?;
    out.set_name_and_value(
        5,
        "envelope_lower",
        OwnedRealSexp::try_from_slice(&res.envelope_lower)?,
    )?;
    out.set_name_and_value(
        6,
        "envelope_upper",
        OwnedRealSexp::try_from_slice(&res.envelope_upper)?,
    )?;
    out.set_name_and_value(7, "gamma", OwnedRealSexp::try_from_scalar(res.gamma)?)?;
    out.set_name_and_value(
        8,
        "gamma_obs",
        OwnedRealSexp::try_from_scalar(res.gamma_obs)?,
    )?;
    out.set_name_and_value(
        9,
        "ecdf_p_value",
        OwnedRealSexp::try_from_scalar(res.ecdf_p_value)?,
    )?;
    out.set_name_and_value(
        10,
        "pass_simultaneous_envelope",
        OwnedLogicalSexp::try_from_scalar(res.pass_simultaneous_envelope)?,
    )?;
    out.set_name_and_value(11, "ks_stat", OwnedRealSexp::try_from_scalar(res.ks_stat)?)?;
    out.set_name_and_value(
        12,
        "ks_p_value",
        OwnedRealSexp::try_from_scalar(res.ks_p_value)?,
    )?;
    Ok(out.into())
}

fn bh_calibration_result_to_r(res: BhCalibrationResult) -> savvy::Result<Sexp> {
    let names: Vec<String> = res.params.iter().map(|p| p.name.clone()).collect();
    let mean: Vec<f64> = res.params.iter().map(|p| p.mean).collect();
    let sd: Vec<f64> = res.params.iter().map(|p| p.sd).collect();
    let ref_mean: Vec<f64> = res.params.iter().map(|p| p.ref_mean).collect();
    let ref_sd: Vec<f64> = res.params.iter().map(|p| p.ref_sd).collect();
    let r_hat_v: Vec<f64> = res.params.iter().map(|p| p.r_hat).collect();
    let ess_bulk_v: Vec<f64> = res.params.iter().map(|p| p.ess_bulk).collect();
    let z_mean: Vec<f64> = res.params.iter().map(|p| p.z_mean).collect();
    let z_m2: Vec<f64> = res.params.iter().map(|p| p.z_second_moment).collect();
    let p_mean: Vec<f64> = res.params.iter().map(|p| p.p_mean).collect();
    let p_m2: Vec<f64> = res.params.iter().map(|p| p.p_second_moment).collect();
    let bh_p_mean: Vec<f64> = res.params.iter().map(|p| p.bh_p_mean).collect();
    let bh_p_m2: Vec<f64> = res.params.iter().map(|p| p.bh_p_second_moment).collect();
    let mean_rej: Vec<bool> = res.params.iter().map(|p| p.mean_rejected).collect();
    let m2_rej: Vec<bool> = res
        .params
        .iter()
        .map(|p| p.second_moment_rejected)
        .collect();

    let mut params_cols = OwnedListSexp::new(15, true)?;
    params_cols.set_name_and_value(0, "name", OwnedStringSexp::try_from_slice(&names)?)?;
    params_cols.set_name_and_value(1, "mean", OwnedRealSexp::try_from_slice(&mean)?)?;
    params_cols.set_name_and_value(2, "sd", OwnedRealSexp::try_from_slice(&sd)?)?;
    params_cols.set_name_and_value(3, "ref_mean", OwnedRealSexp::try_from_slice(&ref_mean)?)?;
    params_cols.set_name_and_value(4, "ref_sd", OwnedRealSexp::try_from_slice(&ref_sd)?)?;
    params_cols.set_name_and_value(5, "r_hat", OwnedRealSexp::try_from_slice(&r_hat_v)?)?;
    params_cols.set_name_and_value(6, "ess_bulk", OwnedRealSexp::try_from_slice(&ess_bulk_v)?)?;
    params_cols.set_name_and_value(7, "z_mean", OwnedRealSexp::try_from_slice(&z_mean)?)?;
    params_cols.set_name_and_value(8, "z_second_moment", OwnedRealSexp::try_from_slice(&z_m2)?)?;
    params_cols.set_name_and_value(9, "p_mean", OwnedRealSexp::try_from_slice(&p_mean)?)?;
    params_cols.set_name_and_value(10, "p_second_moment", OwnedRealSexp::try_from_slice(&p_m2)?)?;
    params_cols.set_name_and_value(11, "bh_p_mean", OwnedRealSexp::try_from_slice(&bh_p_mean)?)?;
    params_cols.set_name_and_value(
        12,
        "bh_p_second_moment",
        OwnedRealSexp::try_from_slice(&bh_p_m2)?,
    )?;
    params_cols.set_name_and_value(
        13,
        "mean_rejected",
        OwnedLogicalSexp::try_from_slice(&mean_rej)?,
    )?;
    params_cols.set_name_and_value(
        14,
        "second_moment_rejected",
        OwnedLogicalSexp::try_from_slice(&m2_rej)?,
    )?;

    let mut failures = OwnedListSexp::new(res.failures.len(), false)?;
    for (idx, f) in res.failures.into_iter().enumerate() {
        let entry = match f {
            CalibrationFailure::RhatExceeded {
                param,
                r_hat,
                max_r_hat,
            } => {
                let mut e = OwnedListSexp::new(4, true)?;
                e.set_name_and_value(
                    0,
                    "kind",
                    OwnedStringSexp::try_from_scalar("rhat_exceeded")?,
                )?;
                e.set_name_and_value(1, "param", OwnedStringSexp::try_from_scalar(&param)?)?;
                e.set_name_and_value(2, "r_hat", OwnedRealSexp::try_from_scalar(r_hat)?)?;
                e.set_name_and_value(3, "max_r_hat", OwnedRealSexp::try_from_scalar(max_r_hat)?)?;
                e
            }
            CalibrationFailure::InsufficientEss {
                param,
                ess_bulk,
                min_ess,
            } => {
                let mut e = OwnedListSexp::new(4, true)?;
                e.set_name_and_value(
                    0,
                    "kind",
                    OwnedStringSexp::try_from_scalar("insufficient_ess")?,
                )?;
                e.set_name_and_value(1, "param", OwnedStringSexp::try_from_scalar(&param)?)?;
                e.set_name_and_value(2, "ess_bulk", OwnedRealSexp::try_from_scalar(ess_bulk)?)?;
                e.set_name_and_value(3, "min_ess", OwnedRealSexp::try_from_scalar(min_ess)?)?;
                e
            }
            CalibrationFailure::BhRejected {
                param,
                moment,
                z_score,
                bh_p_value,
                q,
            } => {
                let moment_lbl = match moment {
                    TestedMoment::Mean => "mean",
                    TestedMoment::SecondMoment => "second_moment",
                };
                let mut e = OwnedListSexp::new(6, true)?;
                e.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar("bh_rejected")?)?;
                e.set_name_and_value(1, "param", OwnedStringSexp::try_from_scalar(&param)?)?;
                e.set_name_and_value(2, "moment", OwnedStringSexp::try_from_scalar(moment_lbl)?)?;
                e.set_name_and_value(3, "z_score", OwnedRealSexp::try_from_scalar(z_score)?)?;
                e.set_name_and_value(4, "bh_p_value", OwnedRealSexp::try_from_scalar(bh_p_value)?)?;
                e.set_name_and_value(5, "q", OwnedRealSexp::try_from_scalar(q)?)?;
                e
            }
        };
        failures.set_value(idx, entry)?;
    }

    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(0, "q", OwnedRealSexp::try_from_scalar(res.q)?)?;
    out.set_name_and_value(1, "params", params_cols)?;
    out.set_name_and_value(2, "z_scores", OwnedRealSexp::try_from_slice(&res.z_scores)?)?;
    out.set_name_and_value(3, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(
        4,
        "bh_adjusted_p_values",
        OwnedRealSexp::try_from_slice(&res.bh_adjusted_p_values)?,
    )?;
    out.set_name_and_value(
        5,
        "bh_rejected",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.bh_rejected))?,
    )?;
    out.set_name_and_value(
        6,
        "max_r_hat",
        OwnedRealSexp::try_from_scalar(res.max_r_hat)?,
    )?;
    out.set_name_and_value(
        7,
        "min_ess_bulk",
        OwnedRealSexp::try_from_scalar(res.min_ess_bulk)?,
    )?;
    out.set_name_and_value(
        8,
        "r_hat_passed",
        OwnedLogicalSexp::try_from_scalar(res.r_hat_passed)?,
    )?;
    out.set_name_and_value(
        9,
        "ess_passed",
        OwnedLogicalSexp::try_from_scalar(res.ess_passed)?,
    )?;
    out.set_name_and_value(
        10,
        "bh_passed",
        OwnedLogicalSexp::try_from_scalar(res.bh_passed)?,
    )?;
    out.set_name_and_value(11, "passed", OwnedLogicalSexp::try_from_scalar(res.passed)?)?;
    out.set_name_and_value(12, "failures", failures)?;
    Ok(out.into())
}

fn reject_unsupported_column_class(
    class_attr: Option<Sexp>,
    col_name: &str,
    allow_factor: bool,
) -> savvy::Result<()> {
    let Some(cls_sexp) = class_attr else {
        return Ok(());
    };
    if let Ok(cls_strs) = StringSexp::try_from(cls_sexp) {
        let classes: Vec<&str> = cls_strs.iter().collect();
        if allow_factor
            && !classes.is_empty()
            && classes.iter().all(|&c| c == "factor" || c == "ordered")
        {
            return Ok(());
        }
        return Err(savvy::Error::new(format!(
            "column `{col_name}` has unsupported S3 class ({}); convert explicitly to an unclassed atomic vector",
            classes.join(", ")
        )));
    }
    Err(savvy::Error::new(format!(
        "column `{col_name}` has an unsupported non-character `class` attribute"
    )))
}

fn reject_multidim_column(dim_attr: Option<Sexp>, col_name: &str) -> savvy::Result<()> {
    let Some(dim_sexp) = dim_attr else {
        return Ok(());
    };
    if let Ok(dims) = IntegerSexp::try_from(dim_sexp) {
        if dims.len() > 1 {
            return Err(savvy::Error::new(format!(
                "column `{col_name}` must be a 1D vector, got a {}D array",
                dims.len()
            )));
        }
        return Ok(());
    }
    Err(savvy::Error::new(format!(
        "column `{col_name}` has an invalid `dim` attribute"
    )))
}

fn collect_bayes_formula_vars(parsed: &Formula, trials_col: Option<&str>) -> IndexSet<String> {
    let mut vars = IndexSet::new();
    if let Some(ref lhs) = parsed.lhs {
        lhs.referenced_vars(&mut vars);
    }
    for term in &parsed.terms {
        term.referenced_vars(&mut vars);
    }
    for re in &parsed.random_effects {
        for g in &re.group_vars {
            vars.insert(g.clone());
        }
        for t in &re.terms {
            t.referenced_vars(&mut vars);
        }
    }
    for off in &parsed.offsets {
        off.referenced_vars(&mut vars);
    }
    for fe in &parsed.fe_terms {
        fe.referenced_vars(&mut vars);
    }
    if let Some(ref iv) = parsed.iv {
        for t in &iv.endog {
            t.referenced_vars(&mut vars);
        }
        for t in &iv.instruments {
            t.referenced_vars(&mut vars);
        }
    }
    if let Some(tc) = trials_col {
        vars.insert(tc.to_owned());
    }
    vars
}

/// Scan the unexpanded main RHS of `raw` (between top-level `~` and any top-level `|`,
/// skipping backticks and string literals) for `i(...)` and `sunab(...)` call spans,
/// matching `so-formula`'s `collect_ast_dot_excluded_vars` (`factor_var` only for `i(...)`,
/// `cohort_var` & `period_var` for `sunab(...)`).
fn collect_raw_main_rhs_indicator_sunab_excluded(raw: &str, excluded: &mut IndexSet<String>) {
    let bytes = raw.as_bytes();
    let len = bytes.len();

    // Locate main RHS slice: after first top-level `~`, stopping at first top-level `|`.
    let mut i = 0usize;
    let mut depth = 0usize;
    let mut rhs_start = 0usize;
    let mut found_tilde = false;
    let mut rhs_end = len;

    while i < len {
        let b = bytes[i];
        if b == b'`' {
            i += 1;
            while i < len && bytes[i] != b'`' {
                i += 1;
            }
            if i < len {
                i += 1;
            }
        } else if b == b'"' || b == b'\'' {
            let quote = b;
            i += 1;
            while i < len {
                if bytes[i] == b'\\' && i + 1 < len {
                    i += 2;
                    continue;
                }
                if bytes[i] == quote {
                    i += 1;
                    break;
                }
                i += 1;
            }
        } else if b == b'(' {
            depth += 1;
            i += 1;
        } else if b == b')' {
            depth = depth.saturating_sub(1);
            i += 1;
        } else if depth == 0 && b == b'~' && !found_tilde {
            found_tilde = true;
            rhs_start = i + 1;
            i += 1;
        } else if depth == 0 && b == b'|' && found_tilde {
            rhs_end = i;
            break;
        } else {
            i += 1;
        }
    }

    let rhs = &raw[rhs_start..rhs_end];
    let rbytes = rhs.as_bytes();
    let rlen = rbytes.len();
    let mut pos = 0usize;

    while pos < rlen {
        let b = rbytes[pos];
        if b == b'`' {
            pos += 1;
            while pos < rlen && rbytes[pos] != b'`' {
                pos += 1;
            }
            if pos < rlen {
                pos += 1;
            }
        } else if b == b'"' || b == b'\'' {
            let quote = b;
            pos += 1;
            while pos < rlen {
                if rbytes[pos] == b'\\' && pos + 1 < rlen {
                    pos += 2;
                    continue;
                }
                if rbytes[pos] == quote {
                    pos += 1;
                    break;
                }
                pos += 1;
            }
        } else if b.is_ascii_alphabetic() || b == b'_' {
            let tok_start = pos;
            pos += 1;
            while pos < rlen
                && (rbytes[pos].is_ascii_alphanumeric()
                    || rbytes[pos] == b'_'
                    || rbytes[pos] == b'.')
            {
                pos += 1;
            }
            let ident = &rhs[tok_start..pos];
            if ident == "i" || ident == "sunab" {
                let mut scan = pos;
                while scan < rlen && rbytes[scan].is_ascii_whitespace() {
                    scan += 1;
                }
                if scan < rlen && rbytes[scan] == b'(' {
                    let mut pdepth = 1usize;
                    scan += 1;
                    while scan < rlen && pdepth > 0 {
                        let cb = rbytes[scan];
                        if cb == b'`' {
                            scan += 1;
                            while scan < rlen && rbytes[scan] != b'`' {
                                scan += 1;
                            }
                            if scan < rlen {
                                scan += 1;
                            }
                        } else if cb == b'"' || cb == b'\'' {
                            let q = cb;
                            scan += 1;
                            while scan < rlen {
                                if rbytes[scan] == b'\\' && scan + 1 < rlen {
                                    scan += 2;
                                    continue;
                                }
                                if rbytes[scan] == q {
                                    scan += 1;
                                    break;
                                }
                                scan += 1;
                            }
                        } else if cb == b'(' {
                            pdepth += 1;
                            scan += 1;
                        } else if cb == b')' {
                            pdepth -= 1;
                            scan += 1;
                        } else {
                            scan += 1;
                        }
                    }
                    if pdepth == 0 {
                        let call_span = &rhs[tok_start..scan];
                        if let Ok(sub) = Formula::parse(&format!("~ {call_span}")) {
                            for term in &sub.terms {
                                for f in &term.factors {
                                    match f {
                                        Factor::Indicator(spec) => {
                                            excluded.insert(spec.factor_var.clone());
                                        }
                                        Factor::SunAb(spec) => {
                                            excluded.insert(spec.cohort_var.clone());
                                            excluded.insert(spec.period_var.clone());
                                        }
                                        _ => {}
                                    }
                                }
                            }
                        }
                        pos = scan;
                    }
                }
            }
        } else {
            pos += 1;
        }
    }
}

/// Collect the exact variable set excluded from `.` wildcard expansion, matching `so-formula`
/// (`lhs`, `fe_terms`, `iv`, `random_effects` `group_vars`, `offsets`, `SunAb`/`Indicator`
/// factor columns in the unexpanded main RHS, and Binomial `binomial_trials_col`).
fn collect_dot_excluded_bayes_vars(parsed: &Formula, trials_col: Option<&str>) -> IndexSet<String> {
    let mut excluded = IndexSet::new();
    if let Some(ref lhs) = parsed.lhs {
        lhs.referenced_vars(&mut excluded);
    }
    collect_raw_main_rhs_indicator_sunab_excluded(&parsed.raw, &mut excluded);
    for term in &parsed.terms {
        for f in &term.factors {
            match f {
                Factor::SunAb(spec) => {
                    excluded.insert(spec.cohort_var.clone());
                    excluded.insert(spec.period_var.clone());
                }
                Factor::Indicator(spec) => {
                    excluded.insert(spec.factor_var.clone());
                }
                _ => {}
            }
        }
    }
    for fe in &parsed.fe_terms {
        fe.referenced_vars(&mut excluded);
    }
    if let Some(ref iv) = parsed.iv {
        for t in &iv.endog {
            t.referenced_vars(&mut excluded);
        }
        for t in &iv.instruments {
            t.referenced_vars(&mut excluded);
        }
    }
    for re in &parsed.random_effects {
        for g in &re.group_vars {
            excluded.insert(g.clone());
        }
    }
    for off in &parsed.offsets {
        off.referenced_vars(&mut excluded);
    }
    if let Some(tc) = trials_col {
        excluded.insert(tc.to_owned());
    }
    excluded
}

/// Replace standalone `.` wildcard tokens in a formula string outside backticks, string literals,
/// numeric literals (`.5`, `1.5`), and dotted identifiers (`x.1`, `.x`) with `replacement`.
fn substitute_standalone_dot_token(src: &str, replacement: &str) -> String {
    let bytes = src.as_bytes();
    let len = bytes.len();
    let mut out = String::with_capacity(len + replacement.len());
    let mut i = 0usize;

    while i < len {
        let b = bytes[i];
        if b == b'`' {
            let start = i;
            i += 1;
            while i < len && bytes[i] != b'`' {
                i += 1;
            }
            if i < len {
                i += 1;
            }
            out.push_str(&src[start..i]);
        } else if b == b'"' || b == b'\'' {
            let quote = b;
            let start = i;
            i += 1;
            while i < len {
                if bytes[i] == b'\\' && i + 1 < len {
                    i += 2;
                    continue;
                }
                if bytes[i] == quote {
                    i += 1;
                    break;
                }
                i += 1;
            }
            out.push_str(&src[start..i]);
        } else if b.is_ascii_alphabetic() || b == b'_' {
            let start = i;
            i += 1;
            while i < len
                && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_' || bytes[i] == b'.')
            {
                i += 1;
            }
            out.push_str(&src[start..i]);
        } else if b.is_ascii_digit() {
            let start = i;
            i += 1;
            while i < len && bytes[i].is_ascii_digit() {
                i += 1;
            }
            if i < len && bytes[i] == b'.' {
                i += 1;
                while i < len && bytes[i].is_ascii_digit() {
                    i += 1;
                }
            }
            if i < len && (bytes[i] == b'e' || bytes[i] == b'E') {
                let exp_start = i;
                i += 1;
                if i < len && (bytes[i] == b'+' || bytes[i] == b'-') {
                    i += 1;
                }
                if i < len && bytes[i].is_ascii_digit() {
                    while i < len && bytes[i].is_ascii_digit() {
                        i += 1;
                    }
                } else {
                    i = exp_start;
                }
            }
            out.push_str(&src[start..i]);
        } else if b == b'.' {
            let next = bytes.get(i + 1).copied();
            if next.is_some_and(|nb| nb.is_ascii_digit()) {
                let start = i;
                i += 1;
                while i < len && bytes[i].is_ascii_digit() {
                    i += 1;
                }
                if i < len && (bytes[i] == b'e' || bytes[i] == b'E') {
                    let exp_start = i;
                    i += 1;
                    if i < len && (bytes[i] == b'+' || bytes[i] == b'-') {
                        i += 1;
                    }
                    if i < len && bytes[i].is_ascii_digit() {
                        while i < len && bytes[i].is_ascii_digit() {
                            i += 1;
                        }
                    } else {
                        i = exp_start;
                    }
                }
                out.push_str(&src[start..i]);
            } else if next.is_some_and(|nb| nb.is_ascii_alphabetic() || nb == b'_' || nb == b'.') {
                let start = i;
                i += 1;
                while i < len
                    && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_' || bytes[i] == b'.')
                {
                    i += 1;
                }
                out.push_str(&src[start..i]);
            } else {
                out.push_str(replacement);
                i += 1;
            }
        } else if let Some(ch) = src[i..].chars().next() {
            out.push(ch);
            i += ch.len_utf8();
        } else {
            break;
        }
    }

    out
}

/// Resolve the exact post-subtraction referenced column set for `parsed` given table column names.
fn resolve_exact_bayes_ref_vars(
    parsed: &Formula,
    col_names: &[&str],
    trials_col: Option<&str>,
) -> savvy::Result<IndexSet<String>> {
    if !parsed.contains_dot() {
        return Ok(collect_bayes_formula_vars(parsed, trials_col));
    }
    let excluded = collect_dot_excluded_bayes_vars(parsed, trials_col);
    let dot_vars: Vec<&str> = col_names
        .iter()
        .copied()
        .filter(|name| !excluded.contains(*name))
        .collect();
    if dot_vars.is_empty() {
        return Ok(collect_bayes_formula_vars(parsed, trials_col));
    }
    let quoted: Vec<String> = dot_vars.iter().map(|c| format!("`{c}`")).collect();
    let replacement = format!("({})", quoted.join(" + "));
    let expanded_src = substitute_standalone_dot_token(&parsed.raw, &replacement);
    let mut parsed_expanded = Formula::parse(&expanded_src).map_err(so_err)?;
    if parsed_expanded.offsets.is_empty() && !parsed.offsets.is_empty() {
        parsed_expanded.offsets = parsed.offsets.clone();
    }
    Ok(collect_bayes_formula_vars(&parsed_expanded, trials_col))
}

enum BayesPreparedTable {
    Borrowed(crate::na_bridge::BorrowedRTable),
    Owned(Table),
}

struct PreparedBayesInputs {
    table: BayesPreparedTable,
    preslice_rows: Option<Vec<usize>>,
    binomial_trials: Option<Vec<f64>>,
}

/// Prepare tabular data for [`BayesFormulaModel`] with strict ADR-005/ADR-008 (`N6`) hygiene:
/// - Rejects `MissingPolicy::Propagate` immediately.
/// - Rejects ragged lists, unnamed/duplicate columns, unsupported S3 classes (`bit64::integer64`,
///   `Date`, `POSIXct`), and multi-dimensional columns.
/// - Unconditionally rejects `±Inf` in every numeric column and in `binomial_trials` even under
///   `MissingPolicy::Omit`.
/// - Under `MissingPolicy::Omit`, resolves exact post-subtraction `.` wildcard references and
///   pre-slices rows where referenced non-factor `Integer` or `Logical` columns contain `NA`,
///   preserving `OwnedColumn::I64` and `OwnedColumn::Bool` without silently widening to `F64`.
fn prepare_bayes_formula_inputs(
    df: &ListSexp,
    parsed: &Formula,
    policy: MissingPolicy,
    trials_col: Option<&str>,
    binomial_trials: Option<RealSexp>,
) -> savvy::Result<PreparedBayesInputs> {
    if policy == MissingPolicy::Propagate {
        return Err(savvy::Error::new(
            "BayesFormulaModel refuses missing = 'propagate'; use 'raise' or 'omit'",
        ));
    }
    if df.is_empty() {
        return Err(savvy::Error::new(
            "data table must have at least one column",
        ));
    }

    // First pass: validate column names, uniqueness, shapes, S3 classes, and unconditional ±Inf.
    let mut expected_rows: Option<usize> = None;
    let mut seen_names: BTreeSet<&str> = BTreeSet::new();
    let mut col_names_ordered: Vec<&str> = Vec::with_capacity(df.len());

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
        col_names_ordered.push(raw_name);
        reject_multidim_column(col_sexp.get_attrib("dim")?, raw_name)?;

        let col_len = match col_sexp.into_typed() {
            TypedSexp::Real(r) => {
                reject_unsupported_column_class(r.get_attrib("class")?, raw_name, false)?;
                let s = r.as_slice();
                for (row_idx, &v) in s.iter().enumerate() {
                    if matches!(classify_real(v), RealSentinel::Infinite) {
                        return Err(savvy::Error::new(format!(
                            "non-finite input in column `{raw_name}` at 1-based row {}: found Inf/-Inf",
                            row_idx + 1
                        )));
                    }
                }
                s.len()
            }
            TypedSexp::Integer(int_s) => {
                let levels_opt = int_s
                    .get_attrib("levels")?
                    .and_then(|lv| StringSexp::try_from(lv).ok());
                reject_unsupported_column_class(
                    int_s.get_attrib("class")?,
                    raw_name,
                    levels_opt.is_some(),
                )?;
                int_s.len()
            }
            TypedSexp::Logical(lgl_s) => {
                reject_unsupported_column_class(lgl_s.get_attrib("class")?, raw_name, false)?;
                lgl_s.len()
            }
            TypedSexp::String(str_s) => {
                reject_unsupported_column_class(str_s.get_attrib("class")?, raw_name, false)?;
                str_s.len()
            }
            other => {
                let ty = Sexp(other.into()).get_human_readable_type_name();
                return Err(savvy::Error::new(format!(
                    "unsupported column type `{ty}` in column `{raw_name}` (expected numeric, integer, logical, factor, or character)"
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

    let orig_nrows = expected_rows.unwrap_or(0);
    let ref_vars = resolve_exact_bayes_ref_vars(parsed, &col_names_ordered, trials_col)?;

    let mut need_preslice = false;
    if policy == MissingPolicy::Omit {
        for (raw_name, col_sexp) in df.iter() {
            if !ref_vars.contains(raw_name) {
                continue;
            }
            match col_sexp.into_typed() {
                TypedSexp::Integer(int_s) => {
                    let is_factor = int_s
                        .get_attrib("levels")?
                        .and_then(|lv| StringSexp::try_from(lv).ok())
                        .is_some();
                    if !is_factor && int_s.as_slice().iter().any(|&v| is_r_na_int(v)) {
                        need_preslice = true;
                        break;
                    }
                }
                TypedSexp::Logical(lgl_s)
                    if lgl_s.as_slice_raw().iter().any(|&v| is_r_na_logical(v)) =>
                {
                    need_preslice = true;
                    break;
                }
                _ => {}
            }
        }
    }

    let trials_vec = match binomial_trials {
        None => None,
        Some(ref bt) => {
            reject_multidim_column(bt.get_attrib("dim")?, "binomial_trials")?;
            reject_unsupported_column_class(bt.get_attrib("class")?, "binomial_trials", false)?;
            let v = extract_real_vec_for_policy(bt, "binomial_trials", policy)?;
            if v.len() != orig_nrows {
                return Err(savvy::Error::new(format!(
                    "`binomial_trials` length ({}) does not match row count ({orig_nrows})",
                    v.len()
                )));
            }
            Some(v)
        }
    };

    if !need_preslice {
        let borrowed = extract_r_table(df, policy)?;
        return Ok(PreparedBayesInputs {
            table: BayesPreparedTable::Borrowed(borrowed),
            preslice_rows: None,
            binomial_trials: trials_vec,
        });
    }

    // Build pre-slice mask removing rows with NA in referenced non-factor Integer or Logical
    // columns (and NA in external binomial_trials if supplied), so every referenced Integer
    // column stays OwnedColumn::I64 and every referenced Logical column stays OwnedColumn::Bool.
    let mut keep = vec![true; orig_nrows];
    if let Some(ref bt) = trials_vec {
        for (i, &v) in bt.iter().enumerate() {
            if v.is_nan() {
                keep[i] = false;
            }
        }
    }
    for (raw_name, col_sexp) in df.iter() {
        if !ref_vars.contains(raw_name) {
            continue;
        }
        match col_sexp.into_typed() {
            TypedSexp::Integer(int_s) => {
                let is_factor = int_s
                    .get_attrib("levels")?
                    .and_then(|lv| StringSexp::try_from(lv).ok())
                    .is_some();
                if !is_factor {
                    for (i, &v) in int_s.as_slice().iter().enumerate() {
                        if is_r_na_int(v) {
                            keep[i] = false;
                        }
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
            _ => {}
        }
    }

    let kept: Vec<usize> = keep
        .iter()
        .enumerate()
        .filter_map(|(i, &k)| k.then_some(i))
        .collect();
    if kept.is_empty() {
        return Err(savvy::Error::new(
            "no complete observations remain after omitting missing values",
        ));
    }

    let mut table = Table::new();
    for (raw_name, col_sexp) in df.iter() {
        let col = match col_sexp.into_typed() {
            TypedSexp::Real(r) => {
                let s = r.as_slice();
                OwnedColumn::F64(
                    kept.iter()
                        .map(|&i| if s[i].is_nan() { f64::NAN } else { s[i] })
                        .collect(),
                )
            }
            TypedSexp::Integer(int_s) => {
                let raw = int_s.as_slice();
                let levels_opt = int_s
                    .get_attrib("levels")?
                    .and_then(|lv| StringSexp::try_from(lv).ok());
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
                    let mut codes = Vec::with_capacity(kept.len());
                    for &i in &kept {
                        let v = raw[i];
                        if is_r_na_int(v) {
                            codes.push(-1_i32);
                        } else if v >= 1 && usize::try_from(v - 1).is_ok_and(|u| u < n_levels) {
                            codes.push(v - 1);
                        } else {
                            return Err(savvy::Error::new(format!(
                                "factor `{raw_name}` has out-of-range code {v} at 1-based row {} for {n_levels} level(s)",
                                i + 1
                            )));
                        }
                    }
                    OwnedColumn::Categorical { codes, levels }
                } else if kept.iter().all(|&i| !is_r_na_int(raw[i])) {
                    OwnedColumn::I64(kept.iter().map(|&i| i64::from(raw[i])).collect())
                } else {
                    OwnedColumn::F64(
                        kept.iter()
                            .map(|&i| {
                                if is_r_na_int(raw[i]) {
                                    f64::NAN
                                } else {
                                    f64::from(raw[i])
                                }
                            })
                            .collect(),
                    )
                }
            }
            TypedSexp::Logical(lgl_s) => {
                let raw = lgl_s.as_slice_raw();
                if kept.iter().all(|&i| !is_r_na_logical(raw[i])) {
                    OwnedColumn::Bool(kept.iter().map(|&i| raw[i] != 0).collect())
                } else {
                    OwnedColumn::F64(
                        kept.iter()
                            .map(|&i| {
                                if is_r_na_logical(raw[i]) {
                                    f64::NAN
                                } else if raw[i] != 0 {
                                    1.0
                                } else {
                                    0.0
                                }
                            })
                            .collect(),
                    )
                }
            }
            TypedSexp::String(str_s) => {
                let all_items: Vec<Option<&str>> = str_s
                    .iter()
                    .map(|s| if s.is_na() { None } else { Some(s) })
                    .collect();
                let mut unique: BTreeSet<&str> = BTreeSet::new();
                for &i in &kept {
                    if let Some(s) = all_items[i] {
                        unique.insert(s);
                    }
                }
                let levels: Vec<String> = unique.iter().map(|&s| s.to_owned()).collect();
                let code_map: BTreeMap<&str, i32> = unique
                    .into_iter()
                    .enumerate()
                    .map(|(idx, s)| (s, idx as i32))
                    .collect();
                let codes: Vec<i32> = kept
                    .iter()
                    .map(|&i| match all_items[i] {
                        Some(s) => code_map.get(s).copied().unwrap_or(-1),
                        None => -1,
                    })
                    .collect();
                OwnedColumn::Categorical { codes, levels }
            }
            _ => unreachable!("column type already validated above"),
        };
        table.insert(raw_name.to_owned(), col).map_err(so_err)?;
    }

    let trials_sliced = trials_vec.map(|bt| kept.iter().map(|&i| bt[i]).collect());
    Ok(PreparedBayesInputs {
        table: BayesPreparedTable::Owned(table),
        preslice_rows: Some(kept),
        binomial_trials: trials_sliced,
    })
}

#[savvy]
struct BayesFormulaModelHandle {
    inner: BayesFormulaModel,
    orig_kept_rows: Vec<usize>,
}

#[savvy]
impl BayesFormulaModelHandle {
    fn new(
        formula: &str,
        data: ListSexp,
        family: &str,
        missing: &str,
        random_effects_param: &str,
        center_predictors: bool,
        scale_prior: &str,
        prior_scale_multiplier: f64,
        lkj_eta: f64,
        binomial_trials_col: Option<&str>,
        binomial_trials: Option<RealSexp>,
        offset_col: Option<&str>,
    ) -> savvy::Result<Self> {
        let fam = parse_bayes_family(family)?;
        if fam != BayesFamily::Binomial
            && (binomial_trials_col.is_some() || binomial_trials.is_some())
        {
            return Err(savvy::Error::new(
                "`binomial_trials` and `binomial_trials_col` are only valid when `family = 'binomial'`",
            ));
        }
        let policy = parse_missing_policy(missing)?;
        let re_param = parse_random_effects_param(random_effects_param)?;
        let sp = parse_auto_scale_prior(scale_prior)?;
        let psm = validate_scalar_f64(prior_scale_multiplier, "prior_scale_multiplier")?;
        let eta = validate_scalar_f64(lkj_eta, "lkj_eta")?;

        let mut parsed = Formula::parse(formula).map_err(so_err)?;
        if let Some(off_col) = offset_col {
            if off_col.is_empty() {
                return Err(savvy::Error::new(
                    "`offset_col` must be a non-empty column name or NULL",
                ));
            }
            if !parsed.offsets.is_empty() {
                return Err(savvy::Error::new(
                    "do not pass `offset_col` when `formula` already contains `offset(...)`",
                ));
            }
            parsed.offsets.push(ArithExpr::Var(off_col.to_owned()));
        }
        if let Some(tc) = binomial_trials_col {
            if tc.is_empty() {
                return Err(savvy::Error::new(
                    "`binomial_trials_col` must be a non-empty column name or NULL",
                ));
            }
        }

        let prepared = prepare_bayes_formula_inputs(
            &data,
            &parsed,
            policy,
            binomial_trials_col,
            binomial_trials,
        )?;
        let cfg = BayesFormulaConfig {
            missing: policy,
            random_effects_param: re_param,
            center_predictors,
            scale_prior: sp,
            prior_scale_multiplier: psm,
            lkj_eta: eta,
            binomial_trials_col: binomial_trials_col.map(str::to_owned),
            binomial_trials: prepared.binomial_trials,
        };

        let inner = match &prepared.table {
            BayesPreparedTable::Borrowed(b) => {
                let view = b.as_view()?;
                BayesFormulaModel::from_parsed(&parsed, &view, fam, &cfg).map_err(so_err)?
            }
            BayesPreparedTable::Owned(t) => {
                let view = t.as_view();
                BayesFormulaModel::from_parsed(&parsed, &view, fam, &cfg).map_err(so_err)?
            }
        };

        let orig_kept_rows = match prepared.preslice_rows {
            Some(ref map) => inner.kept_rows().iter().map(|&r| map[r]).collect(),
            None => inner.kept_rows().to_vec(),
        };

        Ok(Self {
            inner,
            orig_kept_rows,
        })
    }

    fn family(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(bayes_family_label(self.inner.family()))?.into())
    }

    fn random_effects_param(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(random_effects_param_label(
            self.inner.random_effects_param(),
        ))?
        .into())
    }

    fn n_obs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_obs()))?.into())
    }

    fn kept_rows(&self) -> savvy::Result<Sexp> {
        Ok(usize_indices_to_1based_r(&self.orig_kept_rows)?.into())
    }

    fn response(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.inner.response())?.into())
    }

    fn binomial_trials(&self) -> savvy::Result<Sexp> {
        match self.inner.binomial_trials() {
            Some(ts) => {
                if ts.iter().all(|&v| v <= i32::MAX as u64) {
                    let ints: Vec<i32> = ts.iter().map(|&v| v as i32).collect();
                    Ok(OwnedIntegerSexp::try_from_slice(&ints)?.into())
                } else {
                    let reals: Vec<f64> = ts.iter().map(|&v| v as f64).collect();
                    Ok(OwnedRealSexp::try_from_slice(&reals)?.into())
                }
            }
            None => Ok(NullSexp.into()),
        }
    }

    fn has_intercept(&self) -> savvy::Result<Sexp> {
        Ok(OwnedLogicalSexp::try_from_scalar(self.inner.has_intercept())?.into())
    }

    fn centered_predictors(&self) -> savvy::Result<Sexp> {
        Ok(OwnedLogicalSexp::try_from_scalar(self.inner.centered_predictors())?.into())
    }

    fn fixed_effect_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.inner.fixed_effect_names())?.into())
    }

    fn predictor_means(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.inner.predictor_means())?.into())
    }

    fn predictor_sds(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(self.inner.predictor_sds())?.into())
    }

    fn param_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.inner.compiled().param_names())?.into())
    }

    fn unconstrained_names(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_slice(self.inner.compiled().unconstrained_names())?.into())
    }

    fn unconstrained_dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(
            self.inner.compiled().unconstrained_dim(),
        ))?
        .into())
    }

    fn theta_indices(&self) -> savvy::Result<Sexp> {
        Ok(usize_indices_to_1based_r(self.inner.theta_indices())?.into())
    }

    fn u_indices(&self) -> savvy::Result<Sexp> {
        Ok(usize_indices_to_1based_r(self.inner.u_indices())?.into())
    }

    fn random_effect_blocks(&self) -> savvy::Result<Sexp> {
        let blocks = self.inner.random_effect_blocks();
        let mut out = OwnedListSexp::new(blocks.len(), false)?;
        for (idx, blk) in blocks.iter().enumerate() {
            let mut item = OwnedListSexp::new(6, true)?;
            item.set_name_and_value(
                0,
                "group_name",
                OwnedStringSexp::try_from_scalar(&blk.group_name)?,
            )?;
            item.set_name_and_value(
                1,
                "group_levels",
                OwnedStringSexp::try_from_slice(&blk.group_levels)?,
            )?;
            item.set_name_and_value(
                2,
                "col_names",
                OwnedStringSexp::try_from_slice(&blk.col_names)?,
            )?;
            item.set_name_and_value(
                3,
                "correlated",
                OwnedLogicalSexp::try_from_scalar(blk.correlated)?,
            )?;
            item.set_name_and_value(4, "u_indices", usize_indices_to_1based_r(&blk.u_indices)?)?;
            item.set_name_and_value(
                5,
                "hyper_indices",
                usize_indices_to_1based_r(&blk.hyper_indices)?,
            )?;
            out.set_value(idx, item)?;
        }
        Ok(out.into())
    }

    fn compiled(&self) -> savvy::Result<BayesCompiledModelHandle> {
        Ok(BayesCompiledModelHandle {
            model: self.inner.compiled().clone(),
        })
    }

    fn sample_nuts(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_accept: f64,
        max_treedepth: i32,
        mass_matrix: &str,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
    ) -> savvy::Result<BayesIdataHandle> {
        let cfg = NutsConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            target_accept: validate_scalar_f64(target_accept, "target_accept")?,
            max_treedepth: validate_positive_usize(max_treedepth, "max_treedepth")?,
            mass_matrix: parse_mass_matrix(mass_matrix, max_rank)?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..NutsConfig::default()
        };
        let idata = self.inner.sample_nuts(&cfg).map_err(so_err)?;
        Ok(BayesIdataHandle {
            idata,
            method: "nuts".to_owned(),
            extras_num: vec![("target_accept".to_owned(), vec![cfg.target_accept])],
        })
    }

    fn sample_walnuts(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_accept: f64,
        max_treedepth: i32,
        max_delta_h: f64,
        max_halving_level: i32,
        micro_energy_tol: f64,
        max_stop_prob: f64,
        mass_matrix: &str,
        init_radius: f64,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
        init_step_size: Option<f64>,
        init: Option<RealSexp>,
    ) -> savvy::Result<BayesIdataHandle> {
        let init_step = match init_step_size {
            Some(v) => Some(validate_scalar_f64(v, "init_step_size")?),
            None => None,
        };
        let init_vec = match init {
            Some(r) => Some(validate_finite_real_slice("init", r.as_slice())?.to_vec()),
            None => None,
        };
        let cfg = WalnutsConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            target_accept: validate_scalar_f64(target_accept, "target_accept")?,
            max_treedepth: validate_positive_usize(max_treedepth, "max_treedepth")?,
            max_delta_h: validate_scalar_f64(max_delta_h, "max_delta_h")?,
            max_halving_level: validate_nonneg_usize(max_halving_level, "max_halving_level")?,
            micro_energy_tol: validate_scalar_f64(micro_energy_tol, "micro_energy_tol")?,
            max_stop_prob: validate_scalar_f64(max_stop_prob, "max_stop_prob")?,
            mass_matrix: parse_mass_matrix(mass_matrix, max_rank)?,
            init_step_size: init_step,
            init: init_vec,
            init_radius: validate_scalar_f64(init_radius, "init_radius")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
        };
        let idata = self.inner.sample_walnuts(&cfg).map_err(so_err)?;
        let extras_num = vec![
            ("target_accept".to_owned(), vec![cfg.target_accept]),
            (
                "max_halving_level".to_owned(),
                vec![cfg.max_halving_level as f64],
            ),
            ("micro_energy_tol".to_owned(), vec![cfg.micro_energy_tol]),
            ("max_stop_prob".to_owned(), vec![cfg.max_stop_prob]),
        ];
        Ok(BayesIdataHandle {
            idata,
            method: "walnuts".to_owned(),
            extras_num,
        })
    }

    fn sample_mclmc(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_eevpd: f64,
        max_eevpd: f64,
        adapt_mass_matrix: bool,
        init_radius: f64,
        compute_log_lik: bool,
        seed: i32,
        init_step_size: Option<f64>,
        init_l: Option<f64>,
        init: Option<RealSexp>,
    ) -> savvy::Result<BayesIdataHandle> {
        let init_step = match init_step_size {
            Some(v) => Some(validate_scalar_f64(v, "init_step_size")?),
            None => None,
        };
        let init_l_val = match init_l {
            Some(v) => Some(validate_scalar_f64(v, "init_l")?),
            None => None,
        };
        let init_vec = match init {
            Some(r) => Some(validate_finite_real_slice("init", r.as_slice())?.to_vec()),
            None => None,
        };
        let cfg = MclmcConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            target_eevpd: validate_scalar_f64(target_eevpd, "target_eevpd")?,
            max_eevpd: validate_scalar_f64(max_eevpd, "max_eevpd")?,
            init_step_size: init_step,
            init_l: init_l_val,
            adapt_mass_matrix,
            init: init_vec,
            init_radius: validate_scalar_f64(init_radius, "init_radius")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
        };
        let idata = self.inner.sample_mclmc(&cfg).map_err(so_err)?;
        let extras_num = vec![
            ("target_eevpd".to_owned(), vec![cfg.target_eevpd]),
            ("max_eevpd".to_owned(), vec![cfg.max_eevpd]),
        ];
        Ok(BayesIdataHandle {
            idata,
            method: "mclmc".to_owned(),
            extras_num,
        })
    }

    fn sample_hmc(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        n_leapfrog: i32,
        target_accept: f64,
        mass_matrix: &str,
        compute_log_lik: bool,
        seed: i32,
        max_rank: Option<i32>,
    ) -> savvy::Result<BayesIdataHandle> {
        let mut h = sample_compiled_hmc(
            self.inner.compiled(),
            n_chains,
            n_warmup,
            n_draws,
            n_leapfrog,
            target_accept,
            mass_matrix,
            max_rank,
            compute_log_lik,
            seed,
        )?;
        if compute_log_lik && h.idata.log_likelihood.is_none() {
            let ll = self
                .inner
                .eval_pointwise_log_lik(&h.idata.unconstrained_draws)
                .map_err(so_err)?;
            h.idata = h.idata.with_log_likelihood(ll);
        }
        Ok(h)
    }

    fn sample_slice(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        initial_width: f64,
        max_stepping_out: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let mut h = sample_compiled_slice(
            self.inner.compiled(),
            n_chains,
            n_warmup,
            n_draws,
            initial_width,
            max_stepping_out,
            compute_log_lik,
            seed,
        )?;
        if compute_log_lik && h.idata.log_likelihood.is_none() {
            let ll = self
                .inner
                .eval_pointwise_log_lik(&h.idata.unconstrained_draws)
                .map_err(so_err)?;
            h.idata = h.idata.with_log_likelihood(ll);
        }
        Ok(h)
    }

    fn sample_metropolis(
        &self,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        initial_scale: f64,
        target_accept: f64,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let mut h = sample_compiled_metropolis(
            self.inner.compiled(),
            n_chains,
            n_warmup,
            n_draws,
            initial_scale,
            target_accept,
            compute_log_lik,
            seed,
        )?;
        if compute_log_lik && h.idata.log_likelihood.is_none() {
            let ll = self
                .inner
                .eval_pointwise_log_lik(&h.idata.unconstrained_draws)
                .map_err(so_err)?;
            h.idata = h.idata.with_log_likelihood(ll);
        }
        Ok(h)
    }

    fn fit_advi(
        &self,
        mode: &str,
        max_iter: i32,
        learning_rate: f64,
        mc_samples: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let cfg = AdviConfig {
            mode: parse_advi_mode(mode)?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            learning_rate: validate_scalar_f64(learning_rate, "learning_rate")?,
            mc_samples: validate_positive_usize(mc_samples, "mc_samples")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..AdviConfig::default()
        };
        let res = self.inner.fit_advi(&cfg).map_err(so_err)?;
        let mut idata = res.draws;
        if compute_log_lik && idata.log_likelihood.is_none() {
            let ll = self
                .inner
                .eval_pointwise_log_lik(&idata.unconstrained_draws)
                .map_err(so_err)?;
            idata = idata.with_log_likelihood(ll);
        }
        let extras_num = vec![
            ("final_elbo".to_owned(), vec![res.final_elbo]),
            ("iterations".to_owned(), vec![res.iterations as f64]),
            (
                "converged".to_owned(),
                vec![if res.converged { 1.0 } else { 0.0 }],
            ),
        ];
        Ok(BayesIdataHandle {
            idata,
            method: "advi".to_owned(),
            extras_num,
        })
    }

    fn fit_laplace(
        &self,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let cfg = LaplaceConfig {
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..LaplaceConfig::default()
        };
        let res = self.inner.fit_laplace(&cfg).map_err(so_err)?;
        let mut idata = res.draws;
        if compute_log_lik && idata.log_likelihood.is_none() {
            let ll = self
                .inner
                .eval_pointwise_log_lik(&idata.unconstrained_draws)
                .map_err(so_err)?;
            idata = idata.with_log_likelihood(ll);
        }
        let extras_num = vec![
            ("mode_constrained".to_owned(), res.mode_constrained),
            ("logp_at_mode".to_owned(), vec![res.logp_at_mode]),
            (
                "log_marginal_likelihood".to_owned(),
                vec![res.log_marginal_likelihood],
            ),
            (
                "converged".to_owned(),
                vec![if res.converged { 1.0 } else { 0.0 }],
            ),
            ("iterations".to_owned(), vec![res.iterations as f64]),
        ];
        Ok(BayesIdataHandle {
            idata,
            method: "laplace".to_owned(),
            extras_num,
        })
    }

    fn fit_pathfinder(
        &self,
        n_paths: i32,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let cfg = PathfinderConfig {
            n_paths: validate_positive_usize(n_paths, "n_paths")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..PathfinderConfig::default()
        };
        let res = self.inner.fit_pathfinder(&cfg).map_err(so_err)?;
        let mut idata = res.draws;
        if compute_log_lik && idata.log_likelihood.is_none() {
            let ll = self
                .inner
                .eval_pointwise_log_lik(&idata.unconstrained_draws)
                .map_err(so_err)?;
            idata = idata.with_log_likelihood(ll);
        }
        let extras_num = vec![
            ("best_elbo".to_owned(), vec![res.best_elbo]),
            ("pareto_k".to_owned(), vec![res.pareto_k]),
            ("n_paths".to_owned(), vec![cfg.n_paths as f64]),
        ];
        Ok(BayesIdataHandle {
            idata,
            method: "pathfinder".to_owned(),
            extras_num,
        })
    }

    fn sample_smc(
        &self,
        n_chains: i32,
        n_particles: i32,
        ess_threshold: f64,
        n_rejuvenation_steps: i32,
        kernel: &str,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let mut h = sample_compiled_smc(
            self.inner.compiled(),
            n_chains,
            n_particles,
            ess_threshold,
            n_rejuvenation_steps,
            kernel,
            compute_log_lik,
            seed,
        )?;
        if compute_log_lik && h.idata.log_likelihood.is_none() {
            let ll = self
                .inner
                .eval_pointwise_log_lik(&h.idata.unconstrained_draws)
                .map_err(so_err)?;
            h.idata = h.idata.with_log_likelihood(ll);
        }
        Ok(h)
    }

    fn eval_marginal_laplace(
        &self,
        theta: RealSexp,
        inner_max_iter: i32,
        inner_grad_tol: f64,
        max_lm_damping: f64,
        theta_indices: Option<IntegerSexp>,
        latent_indices: Option<IntegerSexp>,
        u_init: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let th = validate_finite_real_slice("theta", theta.as_slice())?;
        let t_idx = match theta_indices {
            Some(ref iv) => parse_1based_indices(iv, "theta_indices")?,
            None => self.inner.theta_indices().to_vec(),
        };
        let u_idx = match latent_indices {
            Some(ref iv) => parse_1based_indices(iv, "latent_indices")?,
            None => self.inner.u_indices().to_vec(),
        };
        let u0 = match u_init {
            Some(ref r) => Some(validate_finite_real_slice("u_init", r.as_slice())?.to_vec()),
            None => None,
        };
        let cfg = SparseLaplaceConfig {
            inner_max_iter: validate_positive_usize(inner_max_iter, "inner_max_iter")?,
            inner_grad_tol: validate_scalar_f64(inner_grad_tol, "inner_grad_tol")?,
            max_lm_damping: validate_scalar_f64(max_lm_damping, "max_lm_damping")?,
            ..SparseLaplaceConfig::default()
        };
        let ev = eval_marginal_laplace(
            self.inner.compiled().joint_graph(),
            &t_idx,
            &u_idx,
            th,
            u0.as_deref(),
            &cfg,
        )
        .map_err(so_err)?;
        sparse_laplace_eval_to_r(ev)
    }

    fn fit_marginal_laplace(
        &self,
        inner_max_iter: i32,
        inner_grad_tol: f64,
        outer_max_iter: i32,
        outer_grad_tol: f64,
        compute_outer_hessian: bool,
        fd_step: f64,
        max_lm_damping: f64,
        theta_indices: Option<IntegerSexp>,
        latent_indices: Option<IntegerSexp>,
        init_theta: Option<RealSexp>,
        init_u: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let t_idx = match theta_indices {
            Some(ref iv) => parse_1based_indices(iv, "theta_indices")?,
            None => self.inner.theta_indices().to_vec(),
        };
        let u_idx = match latent_indices {
            Some(ref iv) => parse_1based_indices(iv, "latent_indices")?,
            None => self.inner.u_indices().to_vec(),
        };
        let init_th = match init_theta {
            Some(ref r) => Some(validate_finite_real_slice("init_theta", r.as_slice())?.to_vec()),
            None => None,
        };
        let init_u_vec = match init_u {
            Some(ref r) => Some(validate_finite_real_slice("init_u", r.as_slice())?.to_vec()),
            None => None,
        };
        let cfg = SparseLaplaceConfig {
            inner_max_iter: validate_positive_usize(inner_max_iter, "inner_max_iter")?,
            inner_grad_tol: validate_scalar_f64(inner_grad_tol, "inner_grad_tol")?,
            outer_max_iter: validate_positive_usize(outer_max_iter, "outer_max_iter")?,
            outer_grad_tol: validate_scalar_f64(outer_grad_tol, "outer_grad_tol")?,
            init_theta: init_th,
            init_u: init_u_vec,
            compute_outer_hessian,
            fd_step: validate_scalar_f64(fd_step, "fd_step")?,
            max_lm_damping: validate_scalar_f64(max_lm_damping, "max_lm_damping")?,
        };
        let res = fit_marginal_laplace(self.inner.compiled().joint_graph(), &t_idx, &u_idx, &cfg)
            .map_err(so_err)?;
        sparse_laplace_result_to_r(res)
    }

    fn eval_pointwise_log_lik(&self, idata: &BayesIdataHandle) -> savvy::Result<Sexp> {
        let ll = self
            .inner
            .eval_pointwise_log_lik(&idata.idata.unconstrained_draws)
            .map_err(so_err)?;
        vec3_to_r_array(&ll)
    }

    fn sample_posterior_predictive(
        &self,
        idata: &BayesIdataHandle,
        seed: i32,
    ) -> savvy::Result<Sexp> {
        let s = validate_seed(seed)?;
        let y_rep = self
            .inner
            .sample_posterior_predictive(&idata.idata.unconstrained_draws, s)
            .map_err(so_err)?;
        vec3_to_r_array(&y_rep)
    }
}

// =============================================================================
// Calibration Diagnostics Suite (SBC, LOO-PIT, ESS-Adjusted BH)
// =============================================================================

#[savvy]
fn rs_bayes_sbc_from_ranks(
    ranks: Sexp,
    max_rank: i32,
    alpha: f64,
    max_eval_bins: i32,
    param_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let ranks_2d = extract_2d_nonneg_usize_matrix(ranks, "ranks")?;
    let mr = validate_positive_usize(max_rank, "max_rank")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let bins = validate_positive_usize(max_eval_bins, "max_eval_bins")?;
    let pnames = parse_opt_param_names(param_names, "param_names")?;
    let cfg = SbcConfig {
        alpha: a,
        max_eval_bins: bins,
        ..SbcConfig::default()
    };
    let res = sbc_from_ranks(&ranks_2d, mr, pnames, &cfg).map_err(so_err)?;
    sbc_result_to_r(res)
}

#[savvy]
fn rs_bayes_sbc_from_draws(
    prior_draws: RealSexp,
    posterior_draws: RealSexp,
    alpha: f64,
    max_eval_bins: i32,
    seed: i32,
    param_names: Option<StringSexp>,
    n_post_draws: Option<i32>,
) -> savvy::Result<Sexp> {
    let prior_2d = extract_2d_real_rows(&prior_draws, "prior_draws")?;
    let post_3d = extract_3d_real_array(&posterior_draws, "posterior_draws")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let bins = validate_positive_usize(max_eval_bins, "max_eval_bins")?;
    let s = validate_seed(seed)?;
    let pnames = parse_opt_param_names(param_names, "param_names")?;
    let npd = match n_post_draws {
        Some(v) => Some(validate_positive_usize(v, "n_post_draws")?),
        None => None,
    };
    let cfg = SbcConfig {
        n_post_draws: npd,
        alpha: a,
        max_eval_bins: bins,
        seed: s,
        ..SbcConfig::default()
    };
    let res = sbc_from_draws(&prior_2d, &post_3d, pnames, &cfg).map_err(so_err)?;
    sbc_result_to_r(res)
}

#[savvy]
fn rs_bayes_sbc_check(
    prior_draws_list: ListSexp,
    posterior_draws_list: ListSexp,
    alpha: f64,
    max_eval_bins: i32,
    seed: i32,
    param_names: Option<StringSexp>,
    n_post_draws: Option<i32>,
) -> savvy::Result<Sexp> {
    let n_sims = prior_draws_list.len();
    if n_sims == 0 {
        return Err(savvy::Error::new(
            "sbc_check requires at least one simulation replicate",
        ));
    }
    if posterior_draws_list.len() != n_sims {
        return Err(savvy::Error::new(format!(
            "prior_draws_list length ({n_sims}) does not match posterior_draws_list length ({})",
            posterior_draws_list.len()
        )));
    }
    let a = validate_scalar_f64(alpha, "alpha")?;
    let bins = validate_positive_usize(max_eval_bins, "max_eval_bins")?;
    let s = validate_seed(seed)?;
    let pnames = parse_opt_param_names(param_names, "param_names")?;
    let npd = match n_post_draws {
        Some(v) => Some(validate_positive_usize(v, "n_post_draws")?),
        None => None,
    };

    let mut sims: Vec<(Vec<f64>, Vec<Vec<f64>>)> = Vec::with_capacity(n_sims);
    let mut n_params_opt: Option<usize> = None;

    for (idx, ((_, th_sexp), (_, post_sexp))) in prior_draws_list
        .iter()
        .zip(posterior_draws_list.iter())
        .enumerate()
    {
        let th_real = RealSexp::try_from(th_sexp).map_err(|_| {
            savvy::Error::new(format!(
                "simulation {} `theta` must be a numeric vector",
                idx + 1
            ))
        })?;
        let theta =
            validate_finite_real_slice(&format!("sim[{}]$theta", idx + 1), th_real.as_slice())?
                .to_vec();
        if theta.is_empty() {
            return Err(savvy::Error::new(format!(
                "simulation {} `theta` must be non-empty",
                idx + 1
            )));
        }
        let n_params = match n_params_opt {
            Some(p) if p == theta.len() => p,
            Some(p) => {
                return Err(savvy::Error::new(format!(
                    "simulation {} `theta` length ({}) does not match expected n_params ({p})",
                    idx + 1,
                    theta.len()
                )));
            }
            None => {
                n_params_opt = Some(theta.len());
                theta.len()
            }
        };
        let post_real = RealSexp::try_from(post_sexp).map_err(|_| {
            savvy::Error::new(format!(
                "simulation {} `posterior_draws` must be a numeric matrix",
                idx + 1
            ))
        })?;
        let post_rows =
            extract_2d_real_rows(&post_real, &format!("sim[{}]$posterior_draws", idx + 1))?;
        if post_rows.first().map_or(0, Vec::len) != n_params {
            return Err(savvy::Error::new(format!(
                "simulation {} `posterior_draws` column count ({}) does not match n_params ({n_params})",
                idx + 1,
                post_rows.first().map_or(0, Vec::len)
            )));
        }
        sims.push((theta, post_rows));
    }

    let n_params = n_params_opt.unwrap_or(0);
    let cfg = SbcConfig {
        n_sims,
        n_post_draws: npd,
        alpha: a,
        max_eval_bins: bins,
        seed: s,
    };
    let res = sbc_check(n_params, pnames, &cfg, |sim_idx, _rng| {
        Ok(sims[sim_idx].clone())
    })
    .map_err(so_err)?;
    sbc_result_to_r(res)
}

#[savvy]
fn rs_bayes_loo_pit(
    y: RealSexp,
    y_rep: RealSexp,
    log_lik: RealSexp,
    discrete: bool,
    alpha: f64,
    max_eval_bins: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let y_rep_3d = extract_3d_real_array(&y_rep, "y_rep")?;
    let ll_3d = extract_3d_real_array(&log_lik, "log_lik")?;
    let cfg = LooPitConfig {
        discrete,
        alpha: validate_scalar_f64(alpha, "alpha")?,
        max_eval_bins: validate_positive_usize(max_eval_bins, "max_eval_bins")?,
        seed: validate_seed(seed)?,
    };
    let res = loo_pit(y_s, &y_rep_3d, &ll_3d, &cfg).map_err(so_err)?;
    loo_pit_result_to_r(res)
}

#[savvy]
fn rs_bayes_loo_pit_continuous(
    y: RealSexp,
    y_rep: RealSexp,
    log_lik: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let y_rep_3d = extract_3d_real_array(&y_rep, "y_rep")?;
    let ll_3d = extract_3d_real_array(&log_lik, "log_lik")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = loo_pit_continuous(y_s, &y_rep_3d, &ll_3d, a).map_err(so_err)?;
    loo_pit_result_to_r(res)
}

#[savvy]
fn rs_bayes_loo_pit_discrete(
    y: RealSexp,
    y_rep: RealSexp,
    log_lik: RealSexp,
    seed: i32,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let y_s = validate_finite_real_slice("y", y.as_slice())?;
    let y_rep_3d = extract_3d_real_array(&y_rep, "y_rep")?;
    let ll_3d = extract_3d_real_array(&log_lik, "log_lik")?;
    let s = validate_seed(seed)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = loo_pit_discrete(y_s, &y_rep_3d, &ll_3d, s, a).map_err(so_err)?;
    loo_pit_result_to_r(res)
}

#[savvy]
fn rs_bayes_loo_pit_discrete_cdf(
    cdf_lower: RealSexp,
    cdf_upper: RealSexp,
    log_lik: RealSexp,
    seed: i32,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let lo_3d = extract_3d_real_array(&cdf_lower, "cdf_lower")?;
    let hi_3d = extract_3d_real_array(&cdf_upper, "cdf_upper")?;
    let ll_3d = extract_3d_real_array(&log_lik, "log_lik")?;
    let s = validate_seed(seed)?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let res = loo_pit_discrete_cdf(&lo_3d, &hi_3d, &ll_3d, s, a).map_err(so_err)?;
    loo_pit_result_to_r(res)
}

#[savvy]
fn rs_bayes_ess_adjusted_bh_test_moments(
    idata: &BayesIdataHandle,
    ref_names: StringSexp,
    ref_means: RealSexp,
    ref_sds: RealSexp,
    ref_mean_mcse: RealSexp,
    ref_second_moment_mcse: RealSexp,
    q: f64,
    max_r_hat: f64,
    min_ess: f64,
) -> savvy::Result<Sexp> {
    let means = validate_finite_real_slice("ref_means", ref_means.as_slice())?;
    let sds = validate_finite_real_slice("ref_sds", ref_sds.as_slice())?;
    let m_mcse = validate_finite_real_slice("ref_mean_mcse", ref_mean_mcse.as_slice())?;
    let m2_mcse =
        validate_finite_real_slice("ref_second_moment_mcse", ref_second_moment_mcse.as_slice())?;
    let n = ref_names.len();
    if means.len() != n || sds.len() != n || m_mcse.len() != n || m2_mcse.len() != n {
        return Err(savvy::Error::new(
            "reference moment vectors (name, mean, sd, mean_mcse, second_moment_mcse) must have equal lengths",
        ));
    }
    let mut refs = Vec::with_capacity(n);
    for (idx, name) in ref_names.iter().enumerate() {
        if name.is_na() {
            return Err(savvy::Error::new(format!(
                "reference parameter name is NA_character_ at 1-based index {}",
                idx + 1
            )));
        }
        let mut rm =
            ReferenceMoments::exact(name.to_owned(), means[idx], sds[idx]).map_err(so_err)?;
        rm.mean_mcse = m_mcse[idx];
        rm.second_moment_mcse = m2_mcse[idx];
        refs.push(rm);
    }
    let cfg = BhCalibrationConfig {
        q: validate_scalar_f64(q, "q")?,
        max_r_hat: validate_scalar_f64(max_r_hat, "max_r_hat")?,
        min_ess: validate_scalar_f64(min_ess, "min_ess")?,
    };
    let res = ess_adjusted_bh_test(&idata.idata, &refs, &cfg).map_err(so_err)?;
    bh_calibration_result_to_r(res)
}

#[savvy]
fn rs_bayes_ess_adjusted_bh_test_draws(
    idata: &BayesIdataHandle,
    reference: &BayesIdataHandle,
    q: f64,
    max_r_hat: f64,
    min_ess: f64,
    param_names: Option<StringSexp>,
) -> savvy::Result<Sexp> {
    let pnames = parse_opt_param_names(param_names, "param_names")?;
    let name_refs: Option<Vec<&str>> = pnames
        .as_ref()
        .map(|ns| ns.iter().map(String::as_str).collect());
    let cfg = BhCalibrationConfig {
        q: validate_scalar_f64(q, "q")?,
        max_r_hat: validate_scalar_f64(max_r_hat, "max_r_hat")?,
        min_ess: validate_scalar_f64(min_ess, "min_ess")?,
    };
    let res =
        ess_adjusted_bh_test_from_draws(&idata.idata, &reference.idata, name_refs.as_deref(), &cfg)
            .map_err(so_err)?;
    bh_calibration_result_to_r(res)
}
