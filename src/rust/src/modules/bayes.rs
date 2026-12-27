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

use std::collections::BTreeMap;

use savvy::{
    savvy, ListSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, TypedSexp,
};
use so_autodiff::Var;
use so_bayes::{
    bayes_factor, bayesian_linear_regression, bayesian_logistic_regression, bfmi_per_chain,
    compare_models, ess_bulk, ess_tail, eti, fit_advi, fit_hierarchical_normal, fit_laplace,
    fit_pathfinder, hdi, hierarchical_normal_model, hierarchical_normal_model_configured,
    mcse_mean, mcse_sd, psis_loo, psis_smooth_log_weights, r_hat, sample_hmc, sample_mclmc,
    sample_metropolis, sample_nuts, sample_slice, sample_smc, sample_walnuts, savage_dickey_bf,
    summarize, waic, AdviConfig, AdviMode, BayesLinearConfig, BayesLogisticConfig,
    CompiledBayesModel, HierarchicalNormalConfig, HmcConfig, InferenceData, LaplaceConfig,
    LogDensity, MassMatrixKind, MclmcConfig, MclmcDiagnostics, MetropolisConfig, ModelBuilder,
    NutsConfig, Param, PathfinderConfig, PredictiveSamples, PsisLooResult, SliceConfig, SmcConfig,
    SmcKernel, WaicResult, WalnutsConfig, WeightMethod,
};

use crate::convert::{mat_to_r_matrix, rows_to_r_matrix, so_err, usize_to_i32, vec3_to_r_array};
use crate::na_bridge::{
    is_r_na_int, real_matrix_as_mat_ref, validate_binary_f64_sexp, validate_finite_real_slice,
    validate_nonneg_usize, validate_nonneg_usize_sexp, validate_positive_usize,
    validate_scalar_f64, validate_seed,
};

fn parse_mass_matrix(name: &str, max_rank: Option<i32>) -> savvy::Result<MassMatrixKind> {
    let rank = match max_rank {
        Some(r) => validate_positive_usize(r, "max_rank")?,
        None => 20,
    };
    match name.to_ascii_lowercase().as_str() {
        "fisher_diag" | "fisher-diag" | "fisherdiag" => Ok(MassMatrixKind::FisherDiag),
        "low_rank" | "low-rank" | "lowrank" => Ok(MassMatrixKind::LowRank { max_rank: rank }),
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
