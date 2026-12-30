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
use std::sync::{mpsc, Mutex};

use indexmap::IndexSet;
use savvy::{
    savvy, FunctionArgs, FunctionSexp, IntegerSexp, ListSexp, NotAvailableValue, NullSexp,
    OwnedIntegerSexp, OwnedListSexp, OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp,
    Sexp, StringSexp, TypedSexp,
};
use so_autodiff::{
    ode_rk45, ode_rk45_adjoint, ode_rk45_forward_sens, quad_gk15, quad_gk15_adaptive,
    OdeAdjointResult, OdeConfig, OdeForwardSensResult, OdeSolution, OdeSystem, QuadConfig,
    QuadDomain, QuadResult, Var,
};
use so_bayes::{
    bayes_factor, bayesian_linear_regression, bayesian_logistic_regression, bfmi_per_chain,
    compare_models, ess_adjusted_bh_test, ess_adjusted_bh_test_from_draws, ess_bulk, ess_tail, eti,
    eval_marginal_laplace, fit_advi, fit_hierarchical_normal, fit_laplace, fit_marginal_laplace,
    fit_pathfinder, hdi, hierarchical_normal_model, hierarchical_normal_model_configured,
    hsgp_rq_spectral_density_quad, hsgp_spectral_density, loo_pit, loo_pit_continuous,
    loo_pit_discrete, loo_pit_discrete_cdf, mcse_mean, mcse_sd, psis_loo, psis_smooth_log_weights,
    r_hat, sample_compound_nuts_gibbs, sample_discrete_gibbs, sample_hmc, sample_mclmc,
    sample_metropolis, sample_nuts, sample_slice, sample_smc, sample_smc_abc, sample_walnuts,
    savage_dickey_bf, sbc_check, sbc_from_draws, sbc_from_ranks, summarize, waic, AbcDistance,
    AbcKernel, AdviConfig, AdviMode, ArdBaseKernel, AutoScalePrior, BartConfig, BartFit, BartKind,
    BartModel, BartPrediction, BayesFamily, BayesFormulaConfig, BayesFormulaModel,
    BayesLinearConfig, BayesLogisticConfig, BhCalibrationConfig, BhCalibrationResult,
    CalibrationFailure, ClosureAbcTarget, CompiledBayesModel, CompoundInferenceData,
    CompoundNutsGibbsConfig, CompoundTarget, DiscreteDomain, DiscreteGibbsConfig,
    DiscreteGibbsResult, DiscreteGibbsTarget, DiscreteKernelKind, DiscreteParamDiagnostics,
    DiscreteScanOrder, ExactGp, ExactGpConfig, ExactGpFit, GpKernel, GpPrediction,
    HierarchicalNormalConfig, HmcConfig, HsgpConfig, HsgpFit, HsgpHandle, HsgpKernel, HsgpModel,
    HsgpPriorSpec, InferenceData, LaplaceConfig, LogDensity, LooPitConfig, LooPitResult,
    MarkovKernel1d, MassMatrixKind, MclmcConfig, MclmcDiagnostics, MetropolisConfig, ModelBuilder,
    NutsConfig, Param, PathfinderConfig, PredictiveSamples, PsisLooResult, QuasiseparableGp1d,
    QuasiseparableGp1dConfig, QuasiseparableGp1dFit, RandomEffectsParam, ReferenceMoments,
    SbcConfig, SbcResult, SliceConfig, SmcAbcConfig, SmcAbcResult, SmcAbcStopReason, SmcConfig,
    SmcKernel, SparseGp, SparseGpConfig, SparseGpFit, SparseGpMethod, SparseLaplaceConfig,
    SparseLaplaceEval, SparseLaplaceResult, TestedMoment, WaicResult, WalnutsConfig, WeightMethod,
};
use so_core::{ConfigBuilder, MissingPolicy, OwnedColumn, SoError, SoResult, SoRng, Table};
use so_formula::{ArithExpr, Factor, Formula};
use so_linalg::Mat;

use crate::convert::{
    mat_to_r_matrix, named_real_vec, rows_to_r_matrix, so_err, usize_to_i32, vec3_to_r_array,
};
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
    hsgps: BTreeMap<String, HsgpHandle>,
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

    fn resolve_param_seq(&self, sexp: Sexp, arg_name: &str) -> savvy::Result<Vec<Param>> {
        match sexp.into_typed() {
            TypedSexp::Real(r) => {
                let slice = validate_finite_real_slice(arg_name, r.as_slice())?;
                Ok(slice.iter().map(|&c| Param::from(c)).collect())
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
                    out.push(Param::from(f64::from(v)));
                }
                Ok(out)
            }
            TypedSexp::String(sv) => {
                let items: Vec<&str> = sv.iter().collect();
                if let [single] = items.as_slice() {
                    if single.is_na() {
                        return Err(savvy::Error::new(format!(
                            "missing NA_character_ variable name in `{arg_name}`"
                        )));
                    }
                    if let Some(vec) = self.vec_vars.get(*single) {
                        return Ok(vec.iter().copied().map(Param::from).collect());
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
                    out.push(Param::from(v));
                }
                Ok(out)
            }
            TypedSexp::List(lv) => {
                let mut out = Vec::with_capacity(lv.len());
                for (_, elem) in lv.iter() {
                    out.push(self.resolve_param(elem, arg_name)?);
                }
                Ok(out)
            }
            _ => Err(savvy::Error::new(format!(
                "`{arg_name}` must be a numeric vector, character vector of variable names, or list of constants/variables"
            ))),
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
            hsgps: BTreeMap::new(),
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

    fn add_hsgp(
        &mut self,
        name: &str,
        x: RealSexp,
        kernel: &str,
        n_basis: IntegerSexp,
        boundary_factors: RealSexp,
        variance: Sexp,
        length_scales: Sexp,
        alpha: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let xref = real_matrix_as_mat_ref(&x, "x")?;
        let hk = parse_hsgp_kernel(kernel)?;
        let raw_nb = n_basis.as_slice();
        if raw_nb.is_empty() {
            return Err(savvy::Error::new(
                "`n_basis` must contain at least one positive integer",
            ));
        }
        let mut nb = Vec::with_capacity(raw_nb.len());
        for &m in raw_nb {
            nb.push(validate_positive_usize(m, "n_basis")?);
        }
        let bf = validate_finite_real_slice("boundary_factors", boundary_factors.as_slice())?;
        let var_p = self.resolve_param(variance, "variance")?;
        let ls_p = self.resolve_param_seq(length_scales, "length_scales")?;
        let alpha_p = match alpha {
            Some(a) => Some(self.resolve_param(a, "alpha")?),
            None => None,
        };
        let spec = HsgpPriorSpec {
            kernel: hk,
            n_basis: nb,
            boundary_factors: bf.to_vec(),
            variance: var_p,
            length_scales: ls_p,
            alpha: alpha_p,
        };
        let handle = self.builder.add_hsgp(name, xref, &spec).map_err(so_err)?;
        self.register_vec(name, &handle.f);
        self.register_vec(&format!("{name}_z"), handle.z.vars());
        self.register_vec(&format!("{name}_beta"), &handle.beta);

        let nb_per_dim: Vec<i32> = handle
            .basis
            .n_basis_per_dim()
            .iter()
            .map(|&v| usize_to_i32(v))
            .collect();
        let mut out = OwnedListSexp::new(7, true)?;
        out.set_name_and_value(0, "name", OwnedStringSexp::try_from_scalar(name)?)?;
        out.set_name_and_value(
            1,
            "input_dim",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(handle.basis.input_dim()))?,
        )?;
        out.set_name_and_value(
            2,
            "n_basis_per_dim",
            OwnedIntegerSexp::try_from_slice(&nb_per_dim)?,
        )?;
        out.set_name_and_value(
            3,
            "n_basis_total",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(handle.basis.n_basis_total()))?,
        )?;
        out.set_name_and_value(
            4,
            "centers",
            OwnedRealSexp::try_from_slice(handle.basis.centers())?,
        )?;
        out.set_name_and_value(
            5,
            "boundaries",
            OwnedRealSexp::try_from_slice(handle.basis.boundaries())?,
        )?;
        out.set_name_and_value(
            6,
            "phi",
            mat_to_r_matrix(handle.basis.phi().as_ref(), None, None)?,
        )?;
        self.hsgps.insert(name.to_owned(), handle);
        Ok(out.into())
    }

    fn hsgp_design_matrix(&self, name: &str, x_star: RealSexp) -> savvy::Result<Sexp> {
        let hsgp = self.hsgps.get(name).ok_or_else(|| {
            savvy::Error::new(format!("unknown HSGP handle `{name}` in BayesModelHandle"))
        })?;
        let xr = real_matrix_as_mat_ref(&x_star, "x_star")?;
        let mat = hsgp.basis.design_matrix(xr).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn observe_hsgp_normal(
        &mut self,
        name: &str,
        hsgp_name: &str,
        sigma: Sexp,
        y: RealSexp,
        intercept: Option<Sexp>,
    ) -> savvy::Result<()> {
        let y_s = validate_finite_real_slice("y", y.as_slice())?;
        let sig_p = self.resolve_param(sigma, "sigma")?;
        let int_var = match intercept {
            Some(s) => Some(self.resolve_var(s, "intercept")?),
            None => None,
        };
        let hsgp = self.hsgps.get(hsgp_name).ok_or_else(|| {
            savvy::Error::new(format!(
                "unknown HSGP handle `{hsgp_name}` in observe_hsgp_normal"
            ))
        })?;
        self.builder
            .observe_hsgp_normal(name, hsgp, int_var, sig_p, y_s)
            .map_err(so_err)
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

// ============================================================================
// Wave C2: Composable Gaussian Process Engine (`GpKernel`, `ExactGp`, `Hsgp`,
//          `QuasiseparableGp1d`, `SparseGp`)
// ============================================================================

fn parse_ard_base_kernel(name: &str, alpha: f64) -> savvy::Result<ArdBaseKernel> {
    match name.to_ascii_lowercase().as_str() {
        "rbf" | "se" | "squared_exponential" => Ok(ArdBaseKernel::Rbf),
        "matern12" | "matern_12" | "exp" => Ok(ArdBaseKernel::Matern12),
        "matern32" | "matern_32" => Ok(ArdBaseKernel::Matern32),
        "matern52" | "matern_52" => Ok(ArdBaseKernel::Matern52),
        "rational_quadratic" | "rational-quadratic" | "rq" => {
            Ok(ArdBaseKernel::RationalQuadratic {
                alpha: validate_scalar_f64(alpha, "alpha")?,
            })
        }
        other => Err(savvy::Error::new(format!(
            "invalid ARD base kernel `{other}` (expected 'rbf', 'matern12', 'matern32', 'matern52', or 'rational_quadratic')"
        ))),
    }
}

fn parse_hsgp_kernel(name: &str) -> savvy::Result<HsgpKernel> {
    match name.to_ascii_lowercase().as_str() {
        "rbf" | "se" | "squared_exponential" => Ok(HsgpKernel::Rbf),
        "matern12" | "matern_12" | "exp" => Ok(HsgpKernel::Matern12),
        "matern32" | "matern_32" => Ok(HsgpKernel::Matern32),
        "matern52" | "matern_52" => Ok(HsgpKernel::Matern52),
        "rational_quadratic" | "rational-quadratic" | "rq" => Ok(HsgpKernel::RationalQuadratic),
        other => Err(savvy::Error::new(format!(
            "invalid HSGP kernel `{other}` (expected 'rbf', 'matern12', 'matern32', 'matern52', or 'rational_quadratic')"
        ))),
    }
}

fn hsgp_kernel_label(k: HsgpKernel) -> &'static str {
    match k {
        HsgpKernel::Rbf => "rbf",
        HsgpKernel::Matern12 => "matern12",
        HsgpKernel::Matern32 => "matern32",
        HsgpKernel::Matern52 => "matern52",
        HsgpKernel::RationalQuadratic => "rational_quadratic",
    }
}

fn parse_sparse_gp_method(name: &str) -> savvy::Result<SparseGpMethod> {
    match name.to_ascii_lowercase().as_str() {
        "vfe" | "titsias" => Ok(SparseGpMethod::Vfe),
        "dtc" | "seeger" => Ok(SparseGpMethod::Dtc),
        "fitc" | "snelson" => Ok(SparseGpMethod::Fitc),
        other => Err(savvy::Error::new(format!(
            "invalid SparseGp method `{other}` (expected 'vfe', 'dtc', or 'fitc')"
        ))),
    }
}

fn sparse_gp_method_label(m: SparseGpMethod) -> &'static str {
    match m {
        SparseGpMethod::Vfe => "vfe",
        SparseGpMethod::Dtc => "dtc",
        SparseGpMethod::Fitc => "fitc",
    }
}

fn parse_log_param_bounds(bounds: Option<RealSexp>) -> savvy::Result<(f64, f64)> {
    let Some(b) = bounds else {
        return Ok((-12.0, 12.0));
    };
    let s = validate_finite_real_slice("log_param_bounds", b.as_slice())?;
    if s.len() != 2 {
        return Err(savvy::Error::new(
            "`log_param_bounds` must be a numeric vector of length 2: c(low, high)",
        ));
    }
    Ok((s[0], s[1]))
}

fn gp_prediction_to_r(pred: GpPrediction) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&pred.mean)?)?;
    out.set_name_and_value(
        1,
        "variance",
        OwnedRealSexp::try_from_slice(&pred.variance)?,
    )?;
    out.set_name_and_value(2, "std_dev", OwnedRealSexp::try_from_slice(&pred.std_dev)?)?;
    Ok(out.into())
}

fn gp_mean_cov_to_r(mean: &[f64], cov: &Mat<f64>) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(mean)?)?;
    out.set_name_and_value(1, "cov", mat_to_r_matrix(cov.as_ref(), None, None)?)?;
    Ok(out.into())
}

fn kernel_params_to_r(names: &[String], log_params: &[f64]) -> savvy::Result<Sexp> {
    let vals: Vec<f64> = log_params.iter().map(|&lp| lp.exp()).collect();
    named_real_vec(&vals, names)
}

#[savvy]
struct GpKernelHandle {
    inner: GpKernel,
}

#[savvy]
impl GpKernelHandle {
    fn rbf(length_scale: f64) -> savvy::Result<Self> {
        let k = GpKernel::Rbf {
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn matern12(length_scale: f64) -> savvy::Result<Self> {
        let k = GpKernel::Matern12 {
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn matern32(length_scale: f64) -> savvy::Result<Self> {
        let k = GpKernel::Matern32 {
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn matern52(length_scale: f64) -> savvy::Result<Self> {
        let k = GpKernel::Matern52 {
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn rational_quadratic(length_scale: f64, alpha: f64) -> savvy::Result<Self> {
        let k = GpKernel::RationalQuadratic {
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn periodic(length_scale: f64, period: f64) -> savvy::Result<Self> {
        let k = GpKernel::Periodic {
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
            period: validate_scalar_f64(period, "period")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn linear(sigma_0: f64) -> savvy::Result<Self> {
        let k = GpKernel::Linear {
            sigma_0: validate_scalar_f64(sigma_0, "sigma_0")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn white_noise(variance: f64) -> savvy::Result<Self> {
        let k = GpKernel::WhiteNoise {
            variance: validate_scalar_f64(variance, "variance")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn constant(c: f64) -> savvy::Result<Self> {
        let k = GpKernel::Constant {
            c: validate_scalar_f64(c, "c")?,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn ard(base: &str, length_scales: RealSexp, alpha: f64) -> savvy::Result<Self> {
        let ls = validate_finite_real_slice("length_scales", length_scales.as_slice())?.to_vec();
        let base_enum = parse_ard_base_kernel(base, alpha)?;
        let k = GpKernel::Ard {
            base: base_enum,
            length_scales: ls,
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn scale(&self, variance: f64) -> savvy::Result<Self> {
        let k = GpKernel::Scale {
            variance: validate_scalar_f64(variance, "variance")?,
            kernel: Box::new(self.inner.clone()),
        };
        k.validate(None).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn add(&self, rhs: &GpKernelHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: GpKernel::Sum(Box::new(self.inner.clone()), Box::new(rhs.inner.clone())),
        })
    }

    fn mul(&self, rhs: &GpKernelHandle) -> savvy::Result<Self> {
        Ok(Self {
            inner: GpKernel::Product(Box::new(self.inner.clone()), Box::new(rhs.inner.clone())),
        })
    }

    fn n_params(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_params()))?.into())
    }

    fn param_names(&self) -> savvy::Result<Sexp> {
        let names = self.inner.param_names();
        Ok(OwnedStringSexp::try_from_slice(&names)?.into())
    }

    fn pack_log_params(&self) -> savvy::Result<Sexp> {
        let lp = self.inner.pack_log_params().map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&lp)?.into())
    }

    fn with_log_params(&self, log_params: RealSexp) -> savvy::Result<Self> {
        let lp = validate_finite_real_slice("log_params", log_params.as_slice())?;
        let k = self.inner.with_log_params(lp).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn eval(&self, x1: RealSexp, x2: RealSexp) -> savvy::Result<Sexp> {
        let v1 = validate_finite_real_slice("x1", x1.as_slice())?;
        let v2 = validate_finite_real_slice("x2", x2.as_slice())?;
        let val = self.inner.eval(v1, v2).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(val)?.into())
    }

    fn eval_with_grads(&self, x1: RealSexp, x2: RealSexp) -> savvy::Result<Sexp> {
        let v1 = validate_finite_real_slice("x1", x1.as_slice())?;
        let v2 = validate_finite_real_slice("x2", x2.as_slice())?;
        let (val, grad) = self.inner.eval_with_grads(v1, v2).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "value", OwnedRealSexp::try_from_scalar(val)?)?;
        out.set_name_and_value(1, "grad", OwnedRealSexp::try_from_slice(&grad)?)?;
        Ok(out.into())
    }

    fn eval_diag_with_grads(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let v = validate_finite_real_slice("x", x.as_slice())?;
        let (val, grad) = self.inner.eval_diag_with_grads(v).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "value", OwnedRealSexp::try_from_scalar(val)?)?;
        out.set_name_and_value(1, "grad", OwnedRealSexp::try_from_slice(&grad)?)?;
        Ok(out.into())
    }

    fn eval_spatial_grad(&self, x1: RealSexp, x2: RealSexp) -> savvy::Result<Sexp> {
        let v1 = validate_finite_real_slice("x1", x1.as_slice())?;
        let v2 = validate_finite_real_slice("x2", x2.as_slice())?;
        let (val, grad) = self.inner.eval_spatial_grad(v1, v2).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(0, "value", OwnedRealSexp::try_from_scalar(val)?)?;
        out.set_name_and_value(1, "grad", OwnedRealSexp::try_from_slice(&grad)?)?;
        Ok(out.into())
    }

    fn gram(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x, "x")?;
        let mat = self.inner.gram(xr).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn cross_gram(&self, x1: RealSexp, x2: RealSexp) -> savvy::Result<Sexp> {
        let r1 = real_matrix_as_mat_ref(&x1, "x1")?;
        let r2 = real_matrix_as_mat_ref(&x2, "x2")?;
        let mat = self.inner.cross_gram(r1, r2).map_err(so_err)?;
        mat_to_r_matrix(mat.as_ref(), None, None)
    }

    fn diag(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x, "x")?;
        let d = self.inner.diag(xr).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&d)?.into())
    }
}

#[savvy]
struct MarkovKernel1dHandle {
    inner: MarkovKernel1d,
}

#[savvy]
impl MarkovKernel1dHandle {
    fn matern12(variance: f64, length_scale: f64) -> savvy::Result<Self> {
        let k = MarkovKernel1d::Matern12 {
            variance: validate_scalar_f64(variance, "variance")?,
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
        };
        k.validate().map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn matern32(variance: f64, length_scale: f64) -> savvy::Result<Self> {
        let k = MarkovKernel1d::Matern32 {
            variance: validate_scalar_f64(variance, "variance")?,
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
        };
        k.validate().map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn matern52(variance: f64, length_scale: f64) -> savvy::Result<Self> {
        let k = MarkovKernel1d::Matern52 {
            variance: validate_scalar_f64(variance, "variance")?,
            length_scale: validate_scalar_f64(length_scale, "length_scale")?,
        };
        k.validate().map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn from_gp_kernel(kernel: &GpKernelHandle) -> savvy::Result<Self> {
        let k = MarkovKernel1d::from_gp_kernel(&kernel.inner).map_err(so_err)?;
        Ok(Self { inner: k })
    }

    fn to_gp_kernel(&self) -> savvy::Result<GpKernelHandle> {
        Ok(GpKernelHandle {
            inner: self.inner.to_gp_kernel(),
        })
    }

    fn add(&self, rhs: &MarkovKernel1dHandle) -> savvy::Result<Self> {
        let mut parts = Vec::new();
        match &self.inner {
            MarkovKernel1d::Sum(v) => parts.extend(v.iter().cloned()),
            other => parts.push(other.clone()),
        }
        match &rhs.inner {
            MarkovKernel1d::Sum(v) => parts.extend(v.iter().cloned()),
            other => parts.push(other.clone()),
        }
        Ok(Self {
            inner: MarkovKernel1d::Sum(parts),
        })
    }

    fn state_dim(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.state_dim()))?.into())
    }

    fn n_params(&self) -> savvy::Result<Sexp> {
        Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_params()))?.into())
    }

    fn param_names(&self) -> savvy::Result<Sexp> {
        let names = self.inner.param_names();
        Ok(OwnedStringSexp::try_from_slice(&names)?.into())
    }

    fn pack_log_params(&self) -> savvy::Result<Sexp> {
        let lp = self.inner.pack_log_params().map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&lp)?.into())
    }
}

#[savvy]
struct ExactGpHandle {
    inner: ExactGpFit,
}

#[savvy]
impl ExactGpHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        kernel: &GpKernelHandle,
        noise_variance: f64,
        optimize_hyperparams: bool,
        optimize_noise: bool,
        fit_mean: bool,
        jitter: f64,
        max_iter: i32,
        grad_tol: f64,
        log_param_bounds: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let xr = real_matrix_as_mat_ref(&x, "x")?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let bounds = parse_log_param_bounds(log_param_bounds)?;
        let cfg = ExactGpConfig {
            kernel: kernel.inner.clone(),
            noise_variance: validate_scalar_f64(noise_variance, "noise_variance")?,
            optimize_hyperparams,
            optimize_noise,
            fit_mean,
            jitter: validate_scalar_f64(jitter, "jitter")?,
            log_param_bounds: bounds,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            grad_tol: validate_scalar_f64(grad_tol, "grad_tol")?,
        };
        let fit = ExactGp::fit(xr, ys, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn kernel(&self) -> savvy::Result<GpKernelHandle> {
        Ok(GpKernelHandle {
            inner: self.inner.kernel.clone(),
        })
    }

    fn predict(&self, x_star: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x_star, "x_star")?;
        let pred = self.inner.predict(xr).map_err(so_err)?;
        gp_prediction_to_r(pred)
    }

    fn predict_cov(&self, x_star: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x_star, "x_star")?;
        let (mean, cov) = self.inner.predict_cov(xr).map_err(so_err)?;
        gp_mean_cov_to_r(&mean, &cov)
    }

    fn summary(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.summary().to_string())?.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let names = self.inner.kernel.param_names();
        let lp = self.inner.kernel.pack_log_params().map_err(so_err)?;
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "noise_variance",
            OwnedRealSexp::try_from_scalar(self.inner.noise_variance)?,
        )?;
        out.set_name_and_value(
            1,
            "jitter",
            OwnedRealSexp::try_from_scalar(self.inner.jitter)?,
        )?;
        out.set_name_and_value(
            2,
            "mean_y",
            OwnedRealSexp::try_from_scalar(self.inner.mean_y)?,
        )?;
        out.set_name_and_value(
            3,
            "log_marginal_likelihood",
            OwnedRealSexp::try_from_scalar(self.inner.log_marginal_likelihood)?,
        )?;
        out.set_name_and_value(
            4,
            "n_train",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_train))?,
        )?;
        out.set_name_and_value(
            5,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_features))?,
        )?;
        out.set_name_and_value(
            6,
            "n_iter",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_iter))?,
        )?;
        out.set_name_and_value(
            7,
            "converged",
            OwnedLogicalSexp::try_from_scalar(self.inner.converged)?,
        )?;
        out.set_name_and_value(8, "param_names", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(9, "params", kernel_params_to_r(&names, &lp)?)?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_bayes_exact_gp_lml_and_grad(
    x: RealSexp,
    y: RealSexp,
    kernel: &GpKernelHandle,
    noise_variance: f64,
    jitter: f64,
) -> savvy::Result<Sexp> {
    let xr = real_matrix_as_mat_ref(&x, "x")?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let nv = validate_scalar_f64(noise_variance, "noise_variance")?;
    let jit = validate_scalar_f64(jitter, "jitter")?;
    let (lml, g_k, g_n) = ExactGp::log_marginal_likelihood_and_grad(xr, ys, &kernel.inner, nv, jit)
        .map_err(so_err)?;
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(
        0,
        "log_marginal_likelihood",
        OwnedRealSexp::try_from_scalar(lml)?,
    )?;
    out.set_name_and_value(1, "grad_log_kernel", OwnedRealSexp::try_from_slice(&g_k)?)?;
    out.set_name_and_value(2, "grad_log_noise", OwnedRealSexp::try_from_scalar(g_n)?)?;
    Ok(out.into())
}

#[savvy]
struct HsgpFitHandle {
    inner: HsgpFit,
}

#[savvy]
impl HsgpFitHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        kernel: &str,
        n_basis: IntegerSexp,
        boundary_factors: RealSexp,
        variance: f64,
        length_scales: RealSexp,
        isotropic: bool,
        alpha: f64,
        noise_variance: f64,
        optimize_hyperparams: bool,
        optimize_noise: bool,
        fit_mean: bool,
        max_iter: i32,
        grad_tol: f64,
        log_param_bounds: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let xr = real_matrix_as_mat_ref(&x, "x")?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let hk = parse_hsgp_kernel(kernel)?;
        let raw_nb = n_basis.as_slice();
        if raw_nb.is_empty() {
            return Err(savvy::Error::new(
                "`n_basis` must contain at least one positive integer",
            ));
        }
        let mut nb = Vec::with_capacity(raw_nb.len());
        for &m in raw_nb {
            nb.push(validate_positive_usize(m, "n_basis")?);
        }
        let bf = validate_finite_real_slice("boundary_factors", boundary_factors.as_slice())?;
        let ls = validate_finite_real_slice("length_scales", length_scales.as_slice())?;
        let bounds = parse_log_param_bounds(log_param_bounds)?;
        let cfg = HsgpConfig {
            kernel: hk,
            n_basis: nb,
            boundary_factors: bf.to_vec(),
            variance: validate_scalar_f64(variance, "variance")?,
            length_scales: ls.to_vec(),
            isotropic,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            noise_variance: validate_scalar_f64(noise_variance, "noise_variance")?,
            optimize_hyperparams,
            optimize_noise,
            fit_mean,
            log_param_bounds: bounds,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            grad_tol: validate_scalar_f64(grad_tol, "grad_tol")?,
        };
        let fit = HsgpModel::fit(xr, ys, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x_star: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x_star, "x_star")?;
        let pred = self.inner.predict(xr).map_err(so_err)?;
        gp_prediction_to_r(pred)
    }

    fn predict_cov(&self, x_star: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x_star, "x_star")?;
        let (mean, cov) = self.inner.predict_cov(xr).map_err(so_err)?;
        gp_mean_cov_to_r(&mean, &cov)
    }

    fn summary(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.summary().to_string())?.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let nb_per_dim: Vec<i32> = self
            .inner
            .basis
            .n_basis_per_dim()
            .iter()
            .map(|&v| usize_to_i32(v))
            .collect();
        let mut out = OwnedListSexp::new(16, true)?;
        out.set_name_and_value(
            0,
            "kernel",
            OwnedStringSexp::try_from_scalar(hsgp_kernel_label(self.inner.kernel))?,
        )?;
        out.set_name_and_value(
            1,
            "variance",
            OwnedRealSexp::try_from_scalar(self.inner.variance)?,
        )?;
        out.set_name_and_value(
            2,
            "length_scales",
            OwnedRealSexp::try_from_slice(&self.inner.length_scales)?,
        )?;
        match self.inner.alpha {
            Some(a) => out.set_name_and_value(3, "alpha", OwnedRealSexp::try_from_scalar(a)?)?,
            None => out.set_name_and_value(3, "alpha", NullSexp)?,
        }
        out.set_name_and_value(
            4,
            "noise_variance",
            OwnedRealSexp::try_from_scalar(self.inner.noise_variance)?,
        )?;
        out.set_name_and_value(
            5,
            "mean_y",
            OwnedRealSexp::try_from_scalar(self.inner.mean_y)?,
        )?;
        out.set_name_and_value(
            6,
            "log_marginal_likelihood",
            OwnedRealSexp::try_from_scalar(self.inner.log_marginal_likelihood)?,
        )?;
        out.set_name_and_value(
            7,
            "n_train",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_train))?,
        )?;
        out.set_name_and_value(
            8,
            "n_iter",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_iter))?,
        )?;
        out.set_name_and_value(
            9,
            "converged",
            OwnedLogicalSexp::try_from_scalar(self.inner.converged)?,
        )?;
        out.set_name_and_value(
            10,
            "input_dim",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.basis.input_dim()))?,
        )?;
        out.set_name_and_value(
            11,
            "n_basis_per_dim",
            OwnedIntegerSexp::try_from_slice(&nb_per_dim)?,
        )?;
        out.set_name_and_value(
            12,
            "n_basis_total",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.basis.n_basis_total()))?,
        )?;
        out.set_name_and_value(
            13,
            "boundary_factors",
            OwnedRealSexp::try_from_slice(self.inner.basis.boundary_factors())?,
        )?;
        out.set_name_and_value(
            14,
            "centers",
            OwnedRealSexp::try_from_slice(self.inner.basis.centers())?,
        )?;
        out.set_name_and_value(
            15,
            "boundaries",
            OwnedRealSexp::try_from_slice(self.inner.basis.boundaries())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_bayes_hsgp_spectral_density(
    kernel: &str,
    omega: RealSexp,
    variance: f64,
    length_scales: RealSexp,
    alpha: Option<f64>,
) -> savvy::Result<Sexp> {
    let hk = parse_hsgp_kernel(kernel)?;
    let om = validate_finite_real_slice("omega", omega.as_slice())?;
    let var = validate_scalar_f64(variance, "variance")?;
    let ls = validate_finite_real_slice("length_scales", length_scales.as_slice())?;
    let a = match alpha {
        Some(v) => Some(validate_scalar_f64(v, "alpha")?),
        None => None,
    };
    let val = hsgp_spectral_density(hk, om, var, ls, a).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_bayes_hsgp_rq_spectral_density_quad(
    omega: RealSexp,
    variance: f64,
    length_scales: RealSexp,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let om = validate_finite_real_slice("omega", omega.as_slice())?;
    let var = validate_scalar_f64(variance, "variance")?;
    let ls = validate_finite_real_slice("length_scales", length_scales.as_slice())?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let val = hsgp_rq_spectral_density_quad(om, var, ls, a).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
struct QuasiseparableGp1dHandle {
    inner: QuasiseparableGp1dFit,
}

#[savvy]
impl QuasiseparableGp1dHandle {
    fn fit(
        t: RealSexp,
        y: RealSexp,
        kernel: &MarkovKernel1dHandle,
        noise_variance: f64,
        optimize_hyperparams: bool,
        optimize_noise: bool,
        fit_mean: bool,
        max_iter: i32,
        grad_tol: f64,
        log_param_bounds: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let ts = validate_finite_real_slice("t", t.as_slice())?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let bounds = parse_log_param_bounds(log_param_bounds)?;
        let cfg = QuasiseparableGp1dConfig {
            kernel: kernel.inner.clone(),
            noise_variance: validate_scalar_f64(noise_variance, "noise_variance")?,
            optimize_hyperparams,
            optimize_noise,
            fit_mean,
            log_param_bounds: bounds,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            grad_tol: validate_scalar_f64(grad_tol, "grad_tol")?,
        };
        let fit = QuasiseparableGp1d::fit(ts, ys, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn kernel(&self) -> savvy::Result<MarkovKernel1dHandle> {
        Ok(MarkovKernel1dHandle {
            inner: self.inner.kernel.clone(),
        })
    }

    fn predict(&self, t_star: RealSexp) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("t_star", t_star.as_slice())?;
        let pred = self.inner.predict(ts).map_err(so_err)?;
        gp_prediction_to_r(pred)
    }

    fn summary(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.summary().to_string())?.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let names = self.inner.kernel.param_names();
        let lp = self.inner.kernel.pack_log_params().map_err(so_err)?;
        let mut out = OwnedListSexp::new(9, true)?;
        out.set_name_and_value(
            0,
            "noise_variance",
            OwnedRealSexp::try_from_scalar(self.inner.noise_variance)?,
        )?;
        out.set_name_and_value(
            1,
            "mean_y",
            OwnedRealSexp::try_from_scalar(self.inner.mean_y)?,
        )?;
        out.set_name_and_value(
            2,
            "log_marginal_likelihood",
            OwnedRealSexp::try_from_scalar(self.inner.log_marginal_likelihood)?,
        )?;
        out.set_name_and_value(
            3,
            "n_train",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_train))?,
        )?;
        out.set_name_and_value(
            4,
            "state_dim",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.kernel.state_dim()))?,
        )?;
        out.set_name_and_value(
            5,
            "n_iter",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_iter))?,
        )?;
        out.set_name_and_value(
            6,
            "converged",
            OwnedLogicalSexp::try_from_scalar(self.inner.converged)?,
        )?;
        out.set_name_and_value(7, "param_names", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(8, "params", kernel_params_to_r(&names, &lp)?)?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_bayes_quasiseparable_gp1d_lml_and_grad(
    t: RealSexp,
    y: RealSexp,
    kernel: &MarkovKernel1dHandle,
    noise_variance: f64,
) -> savvy::Result<Sexp> {
    let ts = validate_finite_real_slice("t", t.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let nv = validate_scalar_f64(noise_variance, "noise_variance")?;
    let (lml, g_k, g_n) =
        QuasiseparableGp1d::log_marginal_likelihood_and_grad(ts, ys, &kernel.inner, nv)
            .map_err(so_err)?;
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(
        0,
        "log_marginal_likelihood",
        OwnedRealSexp::try_from_scalar(lml)?,
    )?;
    out.set_name_and_value(1, "grad_log_kernel", OwnedRealSexp::try_from_slice(&g_k)?)?;
    out.set_name_and_value(2, "grad_log_noise", OwnedRealSexp::try_from_scalar(g_n)?)?;
    Ok(out.into())
}

#[savvy]
struct SparseGpHandle {
    inner: SparseGpFit,
}

#[savvy]
impl SparseGpHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        kernel: &GpKernelHandle,
        method: &str,
        n_inducing: i32,
        noise_variance: f64,
        optimize_hyperparams: bool,
        optimize_noise: bool,
        optimize_inducing: bool,
        fit_mean: bool,
        jitter: f64,
        max_iter: i32,
        grad_tol: f64,
        seed: i32,
        inducing_points: Option<RealSexp>,
        log_param_bounds: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let xr = real_matrix_as_mat_ref(&x, "x")?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let z_opt = match inducing_points {
            Some(z_sexp) => {
                let zr = real_matrix_as_mat_ref(&z_sexp, "inducing_points")?;
                Some(Mat::from_fn(zr.nrows(), zr.ncols(), |r, c| zr[(r, c)]))
            }
            None => None,
        };
        let bounds = parse_log_param_bounds(log_param_bounds)?;
        let cfg = SparseGpConfig {
            kernel: kernel.inner.clone(),
            method: parse_sparse_gp_method(method)?,
            n_inducing: validate_positive_usize(n_inducing, "n_inducing")?,
            inducing_points: z_opt,
            noise_variance: validate_scalar_f64(noise_variance, "noise_variance")?,
            optimize_hyperparams,
            optimize_noise,
            optimize_inducing,
            fit_mean,
            jitter: validate_scalar_f64(jitter, "jitter")?,
            log_param_bounds: bounds,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            grad_tol: validate_scalar_f64(grad_tol, "grad_tol")?,
            seed: validate_seed(seed)?,
        };
        let fit = SparseGp::fit(xr, ys, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn kernel(&self) -> savvy::Result<GpKernelHandle> {
        Ok(GpKernelHandle {
            inner: self.inner.kernel.clone(),
        })
    }

    fn predict(&self, x_star: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x_star, "x_star")?;
        let pred = self.inner.predict(xr).map_err(so_err)?;
        gp_prediction_to_r(pred)
    }

    fn predict_cov(&self, x_star: RealSexp) -> savvy::Result<Sexp> {
        let xr = real_matrix_as_mat_ref(&x_star, "x_star")?;
        let (mean, cov) = self.inner.predict_cov(xr).map_err(so_err)?;
        gp_mean_cov_to_r(&mean, &cov)
    }

    fn summary(&self) -> savvy::Result<Sexp> {
        Ok(OwnedStringSexp::try_from_scalar(self.inner.summary().to_string())?.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let names = self.inner.kernel.param_names();
        let lp = self.inner.kernel.pack_log_params().map_err(so_err)?;
        let mut out = OwnedListSexp::new(13, true)?;
        out.set_name_and_value(
            0,
            "method",
            OwnedStringSexp::try_from_scalar(sparse_gp_method_label(self.inner.method))?,
        )?;
        out.set_name_and_value(
            1,
            "noise_variance",
            OwnedRealSexp::try_from_scalar(self.inner.noise_variance)?,
        )?;
        out.set_name_and_value(
            2,
            "jitter",
            OwnedRealSexp::try_from_scalar(self.inner.jitter)?,
        )?;
        out.set_name_and_value(
            3,
            "mean_y",
            OwnedRealSexp::try_from_scalar(self.inner.mean_y)?,
        )?;
        out.set_name_and_value(
            4,
            "objective",
            OwnedRealSexp::try_from_scalar(self.inner.objective)?,
        )?;
        out.set_name_and_value(
            5,
            "n_train",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_train))?,
        )?;
        out.set_name_and_value(
            6,
            "n_inducing",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_inducing))?,
        )?;
        out.set_name_and_value(
            7,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_features))?,
        )?;
        out.set_name_and_value(
            8,
            "n_iter",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_iter))?,
        )?;
        out.set_name_and_value(
            9,
            "converged",
            OwnedLogicalSexp::try_from_scalar(self.inner.converged)?,
        )?;
        out.set_name_and_value(
            10,
            "inducing_points",
            mat_to_r_matrix(self.inner.inducing_points.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(11, "param_names", OwnedStringSexp::try_from_slice(&names)?)?;
        out.set_name_and_value(12, "params", kernel_params_to_r(&names, &lp)?)?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_bayes_sparse_gp_objective_and_grad(
    x: RealSexp,
    z: RealSexp,
    y: RealSexp,
    kernel: &GpKernelHandle,
    noise_variance: f64,
    method: &str,
    jitter: f64,
) -> savvy::Result<Sexp> {
    let xr = real_matrix_as_mat_ref(&x, "x")?;
    let zr = real_matrix_as_mat_ref(&z, "z")?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let nv = validate_scalar_f64(noise_variance, "noise_variance")?;
    let m_enum = parse_sparse_gp_method(method)?;
    let jit = validate_scalar_f64(jitter, "jitter")?;
    let res =
        SparseGp::objective_and_grad(xr, zr, ys, &kernel.inner, nv, m_enum, jit).map_err(so_err)?;
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "objective",
        OwnedRealSexp::try_from_scalar(res.objective)?,
    )?;
    out.set_name_and_value(
        1,
        "grad_log_kernel",
        OwnedRealSexp::try_from_slice(&res.grad_log_kernel)?,
    )?;
    out.set_name_and_value(
        2,
        "grad_log_noise",
        OwnedRealSexp::try_from_scalar(res.grad_log_noise)?,
    )?;
    out.set_name_and_value(
        3,
        "grad_inducing",
        mat_to_r_matrix(res.grad_inducing.as_ref(), None, None)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// Wave C3/D1: Main-Thread R Callback Bridge, SMC-ABC, Discrete Gibbs,
//             Compound NUTS+Gibbs, Gauss-Kronrod GK15 & DOPRI5 ODE RK45
// ============================================================================

type CallbackTx<Req, Resp> = Mutex<mpsc::Sender<(Req, mpsc::SyncSender<SoResult<Resp>>)>>;
type CallbackRx<Req, Resp> = mpsc::Receiver<(Req, mpsc::SyncSender<SoResult<Resp>>)>;

fn send_main_thread_req<Req, Resp>(tx: &CallbackTx<Req, Resp>, req: Req) -> SoResult<Resp> {
    let (reply_tx, reply_rx) = mpsc::sync_channel(1);
    {
        let guard = tx
            .lock()
            .map_err(|_| SoError::InvalidInput("R callback dispatch lock poisoned".to_owned()))?;
        guard
            .send((req, reply_tx))
            .map_err(|_| SoError::InvalidInput("R callback dispatch channel closed".to_owned()))?;
    }
    reply_rx
        .recv()
        .map_err(|_| SoError::InvalidInput("R callback reply channel closed".to_owned()))?
}

fn sexp_to_scalar_f64_allow_neg_inf(sexp: Sexp, ctx: &str, allow_neg_inf: bool) -> SoResult<f64> {
    let val = match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != 1 {
                return Err(SoError::InvalidInput(format!(
                    "{ctx} must return a scalar numeric value, got length {}",
                    s.len()
                )));
            }
            s[0]
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != 1 || is_r_na_int(s[0]) {
                return Err(SoError::InvalidInput(format!(
                    "{ctx} returned NA_integer_ or non-scalar integer"
                )));
            }
            f64::from(s[0])
        }
        _ => {
            return Err(SoError::InvalidInput(format!(
                "{ctx} must return a scalar numeric value"
            )));
        }
    };
    if val.is_finite() || (allow_neg_inf && val.is_infinite() && val.is_sign_negative()) {
        Ok(val)
    } else {
        Err(SoError::NumericalInstability(format!(
            "{ctx} returned an invalid non-finite value"
        )))
    }
}

fn sexp_to_finite_f64_vec(sexp: Sexp, expected: usize, ctx: &str) -> SoResult<Vec<f64>> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != expected {
                return Err(SoError::DimensionMismatch {
                    context: ctx.to_owned(),
                    expected,
                    actual: s.len(),
                });
            }
            for &v in s {
                if !v.is_finite() {
                    return Err(SoError::NumericalInstability(format!(
                        "{ctx} returned a non-finite value"
                    )));
                }
            }
            Ok(s.to_vec())
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != expected {
                return Err(SoError::DimensionMismatch {
                    context: ctx.to_owned(),
                    expected,
                    actual: s.len(),
                });
            }
            let mut out = Vec::with_capacity(expected);
            for &v in s {
                if is_r_na_int(v) {
                    return Err(SoError::NumericalInstability(format!(
                        "{ctx} returned NA_integer_"
                    )));
                }
                out.push(f64::from(v));
            }
            Ok(out)
        }
        _ => Err(SoError::InvalidInput(format!(
            "{ctx} must return a numeric vector"
        ))),
    }
}

fn sexp_to_finite_mat(sexp: Sexp, nrows: usize, ncols: usize, ctx: &str) -> SoResult<Mat<f64>> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let mref = real_matrix_as_mat_ref(&r, ctx)
                .map_err(|e| SoError::InvalidInput(format!("{ctx}: {e}")))?;
            if mref.nrows() != nrows || mref.ncols() != ncols {
                return Err(SoError::DimensionMismatch {
                    context: ctx.to_owned(),
                    expected: nrows * ncols,
                    actual: mref.nrows() * mref.ncols(),
                });
            }
            Ok(Mat::from_fn(nrows, ncols, |i, j| mref[(i, j)]))
        }
        _ => Err(SoError::InvalidInput(format!(
            "{ctx} must return a numeric matrix of dimension ({nrows}, {ncols})"
        ))),
    }
}

fn i64_to_r_int(v: i64, ctx: &str) -> savvy::Result<i32> {
    let out = i32::try_from(v).map_err(|_| {
        savvy::Error::new(format!(
            "{ctx}: integer value {v} exceeds R 32-bit integer range"
        ))
    })?;
    if out == i32::MIN {
        return Err(savvy::Error::new(format!(
            "{ctx}: integer value {v} collides with R NA_integer_"
        )));
    }
    Ok(out)
}

fn extract_i64_vec_from_real(rv: &RealSexp, name: &str) -> savvy::Result<Vec<i64>> {
    let slice = validate_finite_real_slice(name, rv.as_slice())?;
    let mut out = Vec::with_capacity(slice.len());
    for (idx, &v) in slice.iter().enumerate() {
        if v.fract() != 0.0 || v < (i32::MIN as f64) || v > (i32::MAX as f64) {
            return Err(savvy::Error::new(format!(
                "non-integer value in `{name}` at 1-based index {}",
                idx + 1
            )));
        }
        out.push(v as i64);
    }
    Ok(out)
}

fn extract_i64_vec_sexp(sexp: Sexp, name: &str) -> savvy::Result<Vec<i64>> {
    match sexp.into_typed() {
        TypedSexp::Integer(iv) => {
            let raw = iv.as_slice();
            let mut out = Vec::with_capacity(raw.len());
            for (idx, &v) in raw.iter().enumerate() {
                if is_r_na_int(v) {
                    return Err(savvy::Error::new(format!(
                        "missing NA_integer_ in `{name}` at 1-based index {}",
                        idx + 1
                    )));
                }
                out.push(i64::from(v));
            }
            Ok(out)
        }
        TypedSexp::Real(rv) => extract_i64_vec_from_real(&rv, name),
        _ => Err(savvy::Error::new(format!(
            "`{name}` must be an integer vector"
        ))),
    }
}

fn r_seed_from_u64(raw: u64) -> i32 {
    let bounded = (raw % 2_147_483_646_u64) + 1;
    bounded as i32
}

fn parse_abc_kernel(name: &str) -> savvy::Result<AbcKernel> {
    match name.to_ascii_lowercase().as_str() {
        "uniform" | "uniform_indicator" | "uniform-indicator" | "indicator" => {
            Ok(AbcKernel::UniformIndicator)
        }
        "gaussian" | "normal" => Ok(AbcKernel::Gaussian),
        "epanechnikov" => Ok(AbcKernel::Epanechnikov),
        other => Err(savvy::Error::new(format!(
            "invalid ABC kernel `{other}` (expected 'uniform_indicator', 'gaussian', or 'epanechnikov')"
        ))),
    }
}

fn parse_abc_distance(
    name: &str,
    scales: Option<RealSexp>,
    use_mad: bool,
    cov: Option<RealSexp>,
) -> savvy::Result<AbcDistance> {
    match name.to_ascii_lowercase().as_str() {
        "euclidean" => Ok(AbcDistance::Euclidean),
        "weighted" | "weighted_euclidean" | "weighted-euclidean" => {
            let sc = match scales {
                Some(r) => {
                    Some(validate_finite_real_slice("distance_scales", r.as_slice())?.to_vec())
                }
                None => None,
            };
            Ok(AbcDistance::WeightedEuclidean {
                scales: sc,
                use_mad,
            })
        }
        "mahalanobis" => {
            let cov_mat = match cov {
                Some(r) => {
                    let cr = real_matrix_as_mat_ref(&r, "distance_cov")?;
                    Some(Mat::from_fn(cr.nrows(), cr.ncols(), |i, j| cr[(i, j)]))
                }
                None => None,
            };
            Ok(AbcDistance::Mahalanobis { cov: cov_mat })
        }
        other => Err(savvy::Error::new(format!(
            "invalid ABC distance `{other}` (expected 'euclidean', 'weighted_euclidean', or 'mahalanobis')"
        ))),
    }
}

fn abc_stop_reason_label(r: SmcAbcStopReason) -> &'static str {
    match r {
        SmcAbcStopReason::ReachedTargetTolerance => "reached_target_tolerance",
        SmcAbcStopReason::LowAcceptanceRate => "low_acceptance_rate",
        SmcAbcStopReason::ToleranceStalled => "tolerance_stalled",
        SmcAbcStopReason::MaxStagesReached => "max_stages_reached",
    }
}

fn vec_vec_f64_to_r_list(rows: &[Vec<f64>]) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(rows.len(), false)?;
    for (idx, row) in rows.iter().enumerate() {
        out.set_value(idx, OwnedRealSexp::try_from_slice(row)?)?;
    }
    Ok(out.into())
}

enum AbcCallbackReq {
    SamplePrior(i32),
    LogPrior(Vec<f64>),
    Simulate(Vec<f64>, i32),
}

enum AbcCallbackResp {
    Vec(Vec<f64>),
    Scalar(f64),
}

#[savvy]
struct SmcAbcHandle {
    inner: SmcAbcResult,
}

#[savvy]
impl SmcAbcHandle {
    fn sample(
        dim: i32,
        observed_summary: RealSexp,
        sample_prior: Sexp,
        log_prior: Sexp,
        simulate: Sexp,
        n_chains: i32,
        n_particles: i32,
        n_replicates: i32,
        ess_reduction_factor: f64,
        resample_threshold: f64,
        eps_target: f64,
        n_rejuvenation_steps: i32,
        min_accept_rate: f64,
        max_stages: i32,
        distance: &str,
        use_mad: bool,
        kernel: &str,
        seed: i32,
        param_names: Option<StringSexp>,
        distance_scales: Option<RealSexp>,
        distance_cov: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let dim_u = validate_positive_usize(dim, "dim")?;
        let obs =
            validate_finite_real_slice("observed_summary", observed_summary.as_slice())?.to_vec();
        let sp_fn = FunctionSexp::try_from(sample_prior)?;
        let lp_fn = FunctionSexp::try_from(log_prior)?;
        let sim_fn = FunctionSexp::try_from(simulate)?;
        let dist_enum = parse_abc_distance(distance, distance_scales, use_mad, distance_cov)?;
        let kern_enum = parse_abc_kernel(kernel)?;
        let pnames = parse_opt_param_names(param_names, "param_names")?;
        let cfg = SmcAbcConfig::builder()
            .with_n_chains(validate_positive_usize(n_chains, "n_chains")?)
            .with_n_particles(validate_positive_usize(n_particles, "n_particles")?)
            .with_n_replicates(validate_positive_usize(n_replicates, "n_replicates")?)
            .with_ess_reduction_factor(validate_scalar_f64(
                ess_reduction_factor,
                "ess_reduction_factor",
            )?)
            .with_resample_threshold(validate_scalar_f64(
                resample_threshold,
                "resample_threshold",
            )?)
            .with_eps_target(validate_scalar_f64(eps_target, "eps_target")?)
            .with_n_rejuvenation_steps(validate_positive_usize(
                n_rejuvenation_steps,
                "n_rejuvenation_steps",
            )?)
            .with_min_accept_rate(validate_scalar_f64(min_accept_rate, "min_accept_rate")?)
            .with_max_stages(validate_positive_usize(max_stages, "max_stages")?)
            .with_distance(dist_enum)
            .with_kernel(kern_enum)
            .with_seed(validate_seed(seed)?)
            .build()
            .map_err(so_err)?;

        let obs_dim = obs.len();
        let (req_tx, req_rx) =
            mpsc::channel::<(AbcCallbackReq, mpsc::SyncSender<SoResult<AbcCallbackResp>>)>();
        let tx_sp = Mutex::new(req_tx.clone());
        let tx_lp = Mutex::new(req_tx.clone());
        let tx_sim = Mutex::new(req_tx);

        let mut target = ClosureAbcTarget::new(
            dim_u,
            obs,
            move |rng: &mut SoRng| -> SoResult<Vec<f64>> {
                let sub = r_seed_from_u64(rng.next_u64());
                match send_main_thread_req(&tx_sp, AbcCallbackReq::SamplePrior(sub))? {
                    AbcCallbackResp::Vec(v) => Ok(v),
                    AbcCallbackResp::Scalar(_) => Err(SoError::InvalidInput(
                        "unexpected scalar response for sample_prior".to_owned(),
                    )),
                }
            },
            move |z: &[f64]| -> SoResult<f64> {
                match send_main_thread_req(&tx_lp, AbcCallbackReq::LogPrior(z.to_vec()))? {
                    AbcCallbackResp::Scalar(v) => Ok(v),
                    AbcCallbackResp::Vec(_) => Err(SoError::InvalidInput(
                        "unexpected vector response for log_prior".to_owned(),
                    )),
                }
            },
            move |z: &[f64], rng: &mut SoRng, out: &mut [f64]| -> SoResult<()> {
                let sub = r_seed_from_u64(rng.next_u64());
                match send_main_thread_req(&tx_sim, AbcCallbackReq::Simulate(z.to_vec(), sub))? {
                    AbcCallbackResp::Vec(v) => {
                        if v.len() != out.len() {
                            return Err(SoError::DimensionMismatch {
                                context: "simulate summary output".to_owned(),
                                expected: out.len(),
                                actual: v.len(),
                            });
                        }
                        out.copy_from_slice(&v);
                        Ok(())
                    }
                    AbcCallbackResp::Scalar(_) => Err(SoError::InvalidInput(
                        "unexpected scalar response for simulate".to_owned(),
                    )),
                }
            },
        )
        .map_err(so_err)?;

        if let Some(names) = pnames {
            target = target.with_names(names).map_err(so_err)?;
        }

        let res = std::thread::scope(|scope| {
            let worker = scope.spawn(move || {
                let r = sample_smc_abc(&target, &cfg);
                drop(target);
                r
            });
            while let Ok((req, reply_tx)) = req_rx.recv() {
                let reply: SoResult<AbcCallbackResp> = match req {
                    AbcCallbackReq::SamplePrior(sub) => (|| {
                        let mut args = FunctionArgs::new();
                        let s_sexp = OwnedIntegerSexp::try_from_scalar(sub).map_err(|e| {
                            SoError::InvalidInput(format!("sample_prior arg error: {e}"))
                        })?;
                        args.add("", s_sexp).map_err(|e| {
                            SoError::InvalidInput(format!("sample_prior args error: {e}"))
                        })?;
                        let r = sp_fn.call(args).map_err(|e| {
                            SoError::InvalidInput(format!("sample_prior callback failed: {e}"))
                        })?;
                        let v = sexp_to_finite_f64_vec(Sexp(r.inner()), dim_u, "sample_prior")?;
                        drop(r);
                        Ok(AbcCallbackResp::Vec(v))
                    })(),
                    AbcCallbackReq::LogPrior(z) => (|| {
                        let mut args = FunctionArgs::new();
                        let z_sexp = OwnedRealSexp::try_from_slice(&z).map_err(|e| {
                            SoError::InvalidInput(format!("log_prior arg error: {e}"))
                        })?;
                        args.add("", z_sexp).map_err(|e| {
                            SoError::InvalidInput(format!("log_prior args error: {e}"))
                        })?;
                        let r = lp_fn.call(args).map_err(|e| {
                            SoError::InvalidInput(format!("log_prior callback failed: {e}"))
                        })?;
                        let val =
                            sexp_to_scalar_f64_allow_neg_inf(Sexp(r.inner()), "log_prior", true)?;
                        drop(r);
                        Ok(AbcCallbackResp::Scalar(val))
                    })(),
                    AbcCallbackReq::Simulate(z, sub) => (|| {
                        let mut args = FunctionArgs::new();
                        let z_sexp = OwnedRealSexp::try_from_slice(&z).map_err(|e| {
                            SoError::InvalidInput(format!("simulate arg error: {e}"))
                        })?;
                        let s_sexp = OwnedIntegerSexp::try_from_scalar(sub).map_err(|e| {
                            SoError::InvalidInput(format!("simulate seed arg error: {e}"))
                        })?;
                        args.add("", z_sexp).map_err(|e| {
                            SoError::InvalidInput(format!("simulate args error: {e}"))
                        })?;
                        args.add("", s_sexp).map_err(|e| {
                            SoError::InvalidInput(format!("simulate seed args error: {e}"))
                        })?;
                        let r = sim_fn.call(args).map_err(|e| {
                            SoError::InvalidInput(format!("simulate callback failed: {e}"))
                        })?;
                        let v = sexp_to_finite_f64_vec(Sexp(r.inner()), obs_dim, "simulate")?;
                        drop(r);
                        Ok(AbcCallbackResp::Vec(v))
                    })(),
                };
                let _ = reply_tx.send(reply);
            }
            match worker.join() {
                Ok(r) => r.map_err(so_err),
                Err(_) => Err(savvy::Error::new(
                    "SMC-ABC worker thread terminated unexpectedly",
                )),
            }
        })?;

        Ok(Self { inner: res })
    }

    fn idata(&self) -> savvy::Result<BayesIdataHandle> {
        Ok(BayesIdataHandle {
            idata: self.inner.draws.clone(),
            method: "smc_abc".to_owned(),
            extras_num: Vec::new(),
        })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let reasons: Vec<&str> = self
            .inner
            .stop_reason
            .iter()
            .copied()
            .map(abc_stop_reason_label)
            .collect();
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(
            0,
            "epsilon_schedule",
            vec_vec_f64_to_r_list(&self.inner.epsilon_schedule)?,
        )?;
        out.set_name_and_value(
            1,
            "ess_history",
            vec_vec_f64_to_r_list(&self.inner.ess_history)?,
        )?;
        out.set_name_and_value(
            2,
            "accept_rate_history",
            vec_vec_f64_to_r_list(&self.inner.accept_rate_history)?,
        )?;
        out.set_name_and_value(
            3,
            "final_distances",
            rows_to_r_matrix(&self.inner.final_distances)?,
        )?;
        out.set_name_and_value(
            4,
            "final_weights",
            rows_to_r_matrix(&self.inner.final_weights)?,
        )?;
        out.set_name_and_value(5, "stop_reason", OwnedStringSexp::try_from_slice(&reasons)?)?;
        Ok(out.into())
    }
}

// ---- Discrete Gibbs & Compound NUTS + Discrete Gibbs ----

fn parse_discrete_kernel(name: &str) -> savvy::Result<DiscreteKernelKind> {
    match name.to_ascii_lowercase().as_str() {
        "standard" | "standard_gibbs" | "standard-gibbs" | "gibbs" => {
            Ok(DiscreteKernelKind::StandardGibbs)
        }
        "metropolized" | "metropolized_gibbs" | "metropolized-gibbs" | "mg" => {
            Ok(DiscreteKernelKind::MetropolizedGibbs)
        }
        other => Err(savvy::Error::new(format!(
            "invalid discrete kernel `{other}` (expected 'standard_gibbs' or 'metropolized_gibbs')"
        ))),
    }
}

fn parse_discrete_scan_order(name: &str) -> savvy::Result<DiscreteScanOrder> {
    match name.to_ascii_lowercase().as_str() {
        "systematic" => Ok(DiscreteScanOrder::Systematic),
        "random_permutation" | "random-permutation" | "permutation" => {
            Ok(DiscreteScanOrder::RandomPermutation)
        }
        "random_coordinate" | "random-coordinate" | "random" => {
            Ok(DiscreteScanOrder::RandomCoordinate)
        }
        other => Err(savvy::Error::new(format!(
            "invalid discrete scan_order `{other}` (expected 'systematic', 'random_permutation', or 'random_coordinate')"
        ))),
    }
}

fn parse_single_discrete_domain(sexp: Sexp, idx: usize) -> savvy::Result<DiscreteDomain> {
    match sexp.into_typed() {
        TypedSexp::String(sv) => {
            if sv.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "domains[[{}]]: string domain must have length 1",
                    idx + 1
                )));
            }
            let s = sv.iter().next().unwrap_or("");
            if s.is_na() {
                return Err(savvy::Error::new(format!(
                    "domains[[{}]]: NA_character_ domain",
                    idx + 1
                )));
            }
            match s.to_ascii_lowercase().as_str() {
                "binary" | "bool" | "bernoulli" => Ok(DiscreteDomain::Binary),
                other => Err(savvy::Error::new(format!(
                    "domains[[{}]]: invalid domain string `{other}` (expected 'binary')",
                    idx + 1
                ))),
            }
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() == 1 {
                let k = validate_positive_usize(s[0], "domain k")?;
                Ok(DiscreteDomain::FiniteCategorical { k })
            } else if s.len() == 2 {
                if is_r_na_int(s[0]) || is_r_na_int(s[1]) {
                    return Err(savvy::Error::new(format!(
                        "domains[[{}]]: NA_integer_ in bounded_int bounds",
                        idx + 1
                    )));
                }
                Ok(DiscreteDomain::BoundedInt {
                    low: i64::from(s[0]),
                    high: i64::from(s[1]),
                })
            } else {
                Err(savvy::Error::new(format!(
                    "domains[[{}]]: integer domain must have length 1 (categorical k) or 2 (c(low, high))",
                    idx + 1
                )))
            }
        }
        TypedSexp::Real(rv) => {
            let vals = extract_i64_vec_from_real(&rv, &format!("domains[[{}]]", idx + 1))?;
            if vals.len() == 1 {
                if vals[0] <= 0 {
                    return Err(savvy::Error::new(format!(
                        "domains[[{}]]: categorical k must be >= 1",
                        idx + 1
                    )));
                }
                Ok(DiscreteDomain::FiniteCategorical {
                    k: vals[0] as usize,
                })
            } else if vals.len() == 2 {
                Ok(DiscreteDomain::BoundedInt {
                    low: vals[0],
                    high: vals[1],
                })
            } else {
                Err(savvy::Error::new(format!(
                    "domains[[{}]]: numeric domain must have length 1 or 2",
                    idx + 1
                )))
            }
        }
        TypedSexp::List(lv) => {
            let mut kind: Option<String> = None;
            let mut k_val: Option<usize> = None;
            let mut low_val: Option<i64> = None;
            let mut high_val: Option<i64> = None;
            for (nm, item) in lv.iter() {
                match nm {
                    "kind" => {
                        if let TypedSexp::String(sv) = item.into_typed() {
                            if let Some(s) = sv.iter().next() {
                                if !s.is_na() {
                                    kind = Some(s.to_ascii_lowercase());
                                }
                            }
                        }
                    }
                    "k" => {
                        let v = extract_i64_vec_sexp(item, "domain$k")?;
                        if v.len() == 1 && v[0] > 0 {
                            k_val = Some(v[0] as usize);
                        }
                    }
                    "low" => {
                        let v = extract_i64_vec_sexp(item, "domain$low")?;
                        if v.len() == 1 {
                            low_val = Some(v[0]);
                        }
                    }
                    "high" => {
                        let v = extract_i64_vec_sexp(item, "domain$high")?;
                        if v.len() == 1 {
                            high_val = Some(v[0]);
                        }
                    }
                    _ => {}
                }
            }
            match kind.as_deref() {
                Some("binary") => Ok(DiscreteDomain::Binary),
                Some("categorical" | "finite_categorical") => {
                    let k = k_val.ok_or_else(|| {
                        savvy::Error::new(format!(
                            "domains[[{}]]: categorical domain list requires positive integer `k`",
                            idx + 1
                        ))
                    })?;
                    Ok(DiscreteDomain::FiniteCategorical { k })
                }
                Some("bounded_int" | "int" | "range") => {
                    let low = low_val.ok_or_else(|| {
                        savvy::Error::new(format!(
                            "domains[[{}]]: bounded_int domain list requires `low`",
                            idx + 1
                        ))
                    })?;
                    let high = high_val.ok_or_else(|| {
                        savvy::Error::new(format!(
                            "domains[[{}]]: bounded_int domain list requires `high`",
                            idx + 1
                        ))
                    })?;
                    Ok(DiscreteDomain::BoundedInt { low, high })
                }
                other => Err(savvy::Error::new(format!(
                    "domains[[{}]]: invalid domain kind `{other:?}`",
                    idx + 1
                ))),
            }
        }
        _ => Err(savvy::Error::new(format!(
            "domains[[{}]]: expected 'binary', integer k, c(low, high), or named list",
            idx + 1
        ))),
    }
}

fn parse_discrete_domains(domains: ListSexp) -> savvy::Result<Vec<DiscreteDomain>> {
    if domains.is_empty() {
        return Err(savvy::Error::new("`domains` must be a non-empty list"));
    }
    let mut out = Vec::with_capacity(domains.len());
    for (idx, (_, item)) in domains.iter().enumerate() {
        out.push(parse_single_discrete_domain(item, idx)?);
    }
    Ok(out)
}

fn discrete_domains_to_r_list(domains: &[DiscreteDomain]) -> savvy::Result<Sexp> {
    let mut list = OwnedListSexp::new(domains.len(), false)?;
    for (idx, dom) in domains.iter().enumerate() {
        match *dom {
            DiscreteDomain::Binary => {
                let mut d = OwnedListSexp::new(2, true)?;
                d.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar("binary")?)?;
                d.set_name_and_value(1, "cardinality", OwnedIntegerSexp::try_from_scalar(2)?)?;
                list.set_value(idx, d)?;
            }
            DiscreteDomain::FiniteCategorical { k } => {
                let mut d = OwnedListSexp::new(3, true)?;
                d.set_name_and_value(
                    0,
                    "kind",
                    OwnedStringSexp::try_from_scalar("finite_categorical")?,
                )?;
                d.set_name_and_value(1, "k", OwnedIntegerSexp::try_from_scalar(usize_to_i32(k))?)?;
                d.set_name_and_value(
                    2,
                    "cardinality",
                    OwnedIntegerSexp::try_from_scalar(usize_to_i32(k))?,
                )?;
                list.set_value(idx, d)?;
            }
            DiscreteDomain::BoundedInt { low, high } => {
                let mut d = OwnedListSexp::new(4, true)?;
                d.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar("bounded_int")?)?;
                d.set_name_and_value(
                    1,
                    "low",
                    OwnedIntegerSexp::try_from_scalar(i64_to_r_int(low, "domain$low")?)?,
                )?;
                d.set_name_and_value(
                    2,
                    "high",
                    OwnedIntegerSexp::try_from_scalar(i64_to_r_int(high, "domain$high")?)?,
                )?;
                d.set_name_and_value(
                    3,
                    "cardinality",
                    OwnedIntegerSexp::try_from_scalar(usize_to_i32(dom.cardinality()))?,
                )?;
                list.set_value(idx, d)?;
            }
        }
    }
    Ok(list.into())
}

fn discrete_diag_to_r_list(diags: &[DiscreteParamDiagnostics]) -> savvy::Result<Sexp> {
    let mut list = OwnedListSexp::new(diags.len(), false)?;
    for (idx, dg) in diags.iter().enumerate() {
        let vals: Vec<i32> = dg
            .values
            .iter()
            .map(|&v| i64_to_r_int(v, "discrete_diagnostics$values"))
            .collect::<savvy::Result<Vec<_>>>()?;
        let mut d = OwnedListSexp::new(10, true)?;
        d.set_name_and_value(
            0,
            "name",
            OwnedStringSexp::try_from_scalar(dg.name.as_str())?,
        )?;
        d.set_name_and_value(1, "values", OwnedIntegerSexp::try_from_slice(&vals)?)?;
        d.set_name_and_value(
            2,
            "marginal_probs",
            OwnedRealSexp::try_from_slice(&dg.marginal_probs)?,
        )?;
        d.set_name_and_value(
            3,
            "chain_marginal_probs",
            rows_to_r_matrix(&dg.chain_marginal_probs)?,
        )?;
        d.set_name_and_value(
            4,
            "mode",
            OwnedIntegerSexp::try_from_scalar(i64_to_r_int(dg.mode, "discrete_diagnostics$mode")?)?,
        )?;
        d.set_name_and_value(
            5,
            "posterior_entropy",
            OwnedRealSexp::try_from_scalar(dg.posterior_entropy)?,
        )?;
        d.set_name_and_value(
            6,
            "switch_rate",
            OwnedRealSexp::try_from_scalar(dg.switch_rate)?,
        )?;
        d.set_name_and_value(
            7,
            "chain_switch_rates",
            OwnedRealSexp::try_from_slice(&dg.chain_switch_rates)?,
        )?;
        match dg.max_indicator_r_hat {
            Some(v) => {
                d.set_name_and_value(8, "max_indicator_r_hat", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => d.set_name_and_value(8, "max_indicator_r_hat", NullSexp)?,
        }
        match dg.min_indicator_ess {
            Some(v) => {
                d.set_name_and_value(9, "min_indicator_ess", OwnedRealSexp::try_from_scalar(v)?)?
            }
            None => d.set_name_and_value(9, "min_indicator_ess", NullSexp)?,
        }
        list.set_value(idx, d)?;
    }
    Ok(list.into())
}

fn discrete_draws_to_r_array3(draws: &[Vec<Vec<i64>>]) -> savvy::Result<Sexp> {
    let d0 = draws.len();
    let d1 = draws.first().map_or(0, Vec::len);
    let d2 = draws.first().and_then(|c| c.first()).map_or(0, Vec::len);
    let mut out = OwnedIntegerSexp::new(d0 * d1 * d2)?;
    {
        let buf = out.as_mut_slice();
        for k in 0..d2 {
            for j in 0..d1 {
                for i in 0..d0 {
                    buf[i + d0 * (j + d1 * k)] = i64_to_r_int(draws[i][j][k], "discrete_draws")?;
                }
            }
        }
    }
    out.set_dim(&[d0, d1, d2])?;
    Ok(out.into())
}

struct RDiscreteTargetAdapter {
    domains: Vec<DiscreteDomain>,
    names: Vec<String>,
    tx: CallbackTx<(usize, i64, Vec<i64>), f64>,
}

impl DiscreteGibbsTarget for RDiscreteTargetAdapter {
    fn domains(&self) -> &[DiscreteDomain] {
        &self.domains
    }

    fn param_names(&self) -> Vec<String> {
        self.names.clone()
    }

    fn logp_conditional(&self, coord: usize, candidate_val: i64, state: &[i64]) -> SoResult<f64> {
        send_main_thread_req(&self.tx, (coord, candidate_val, state.to_vec()))
    }
}

#[savvy]
fn rs_bayes_sample_discrete_gibbs(
    domains: ListSexp,
    logp_conditional: Sexp,
    n_chains: i32,
    n_warmup: i32,
    n_draws: i32,
    n_sweeps_per_draw: i32,
    kernel: &str,
    scan_order: &str,
    seed: i32,
    param_names: Option<StringSexp>,
    init: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let doms = parse_discrete_domains(domains)?;
    let logp_fn = FunctionSexp::try_from(logp_conditional)?;
    let names = match parse_opt_param_names(param_names, "param_names")? {
        Some(ns) => ns,
        None => (0..doms.len()).map(|j| format!("z[{j}]")).collect(),
    };
    let kern = parse_discrete_kernel(kernel)?;
    let order = parse_discrete_scan_order(scan_order)?;
    let mut builder = DiscreteGibbsConfig::builder()
        .with_n_chains(validate_positive_usize(n_chains, "n_chains")?)
        .with_n_warmup(validate_nonneg_usize(n_warmup, "n_warmup")?)
        .with_n_draws(validate_positive_usize(n_draws, "n_draws")?)
        .with_n_sweeps_per_draw(validate_positive_usize(
            n_sweeps_per_draw,
            "n_sweeps_per_draw",
        )?)
        .with_kernel(kern)
        .with_scan_order(order)
        .with_seed(validate_seed(seed)?);
    if let Some(init_sexp) = init {
        builder = builder.with_init(extract_i64_vec_sexp(init_sexp, "init")?);
    }
    let cfg = builder.build().map_err(so_err)?;

    let (req_tx, req_rx) =
        mpsc::channel::<((usize, i64, Vec<i64>), mpsc::SyncSender<SoResult<f64>>)>();
    let target = RDiscreteTargetAdapter {
        domains: doms,
        names,
        tx: Mutex::new(req_tx),
    };

    let res: DiscreteGibbsResult = std::thread::scope(|scope| {
        let worker = scope.spawn(move || {
            let r = sample_discrete_gibbs(&target, &cfg);
            drop(target);
            r
        });
        while let Ok(((coord, cand, state), reply_tx)) = req_rx.recv() {
            let reply: SoResult<f64> = (|| {
                let mut args = FunctionArgs::new();
                let coord_i32 = usize_to_i32(coord + 1);
                let cand_i32 = i64_to_r_int(cand, "candidate_val")
                    .map_err(|e| SoError::InvalidInput(format!("{e}")))?;
                let state_i32: Vec<i32> = state
                    .iter()
                    .map(|&v| i64_to_r_int(v, "state"))
                    .collect::<savvy::Result<Vec<_>>>()
                    .map_err(|e| SoError::InvalidInput(format!("{e}")))?;
                args.add(
                    "",
                    OwnedIntegerSexp::try_from_scalar(coord_i32)
                        .map_err(|e| SoError::InvalidInput(format!("coord arg error: {e}")))?,
                )
                .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                args.add(
                    "",
                    OwnedIntegerSexp::try_from_scalar(cand_i32)
                        .map_err(|e| SoError::InvalidInput(format!("cand arg error: {e}")))?,
                )
                .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                args.add(
                    "",
                    OwnedIntegerSexp::try_from_slice(&state_i32)
                        .map_err(|e| SoError::InvalidInput(format!("state arg error: {e}")))?,
                )
                .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                let r = logp_fn.call(args).map_err(|e| {
                    SoError::InvalidInput(format!("logp_conditional callback failed: {e}"))
                })?;
                let val =
                    sexp_to_scalar_f64_allow_neg_inf(Sexp(r.inner()), "logp_conditional", true)?;
                drop(r);
                Ok(val)
            })();
            let _ = reply_tx.send(reply);
        }
        match worker.join() {
            Ok(r) => r.map_err(so_err),
            Err(_) => Err(savvy::Error::new(
                "discrete Gibbs worker thread terminated unexpectedly",
            )),
        }
    })?;

    let switch_counts: Vec<i32> = res.switch_counts.iter().map(|&c| usize_to_i32(c)).collect();
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "param_names",
        OwnedStringSexp::try_from_slice(&res.param_names)?,
    )?;
    out.set_name_and_value(1, "domains", discrete_domains_to_r_list(&res.domains)?)?;
    out.set_name_and_value(
        2,
        "n_chains",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_chains))?,
    )?;
    out.set_name_and_value(
        3,
        "n_draws",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_draws))?,
    )?;
    out.set_name_and_value(
        4,
        "n_warmup",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_warmup))?,
    )?;
    out.set_name_and_value(5, "draws", discrete_draws_to_r_array3(&res.draws)?)?;
    out.set_name_and_value(6, "diagnostics", discrete_diag_to_r_list(&res.diagnostics)?)?;
    out.set_name_and_value(
        7,
        "switch_counts",
        OwnedIntegerSexp::try_from_slice(&switch_counts)?,
    )?;
    Ok(out.into())
}

enum CompoundCallbackReq {
    LogpAndGradContinuous(Vec<f64>, Vec<i64>),
    LogpDiscreteConditional(usize, i64, Vec<f64>, Vec<i64>),
}

enum CompoundCallbackResp {
    LogpAndGrad(f64, Vec<f64>),
    Scalar(f64),
}

struct RCompoundTargetAdapter {
    continuous_dim: usize,
    continuous_names: Vec<String>,
    discrete_domains: Vec<DiscreteDomain>,
    discrete_names: Vec<String>,
    tx: CallbackTx<CompoundCallbackReq, CompoundCallbackResp>,
}

impl CompoundTarget for RCompoundTargetAdapter {
    fn continuous_dim(&self) -> usize {
        self.continuous_dim
    }

    fn continuous_param_names(&self) -> Vec<String> {
        self.continuous_names.clone()
    }

    fn discrete_domains(&self) -> &[DiscreteDomain] {
        &self.discrete_domains
    }

    fn discrete_param_names(&self) -> Vec<String> {
        self.discrete_names.clone()
    }

    fn logp_and_grad_continuous(
        &self,
        x_unc: &[f64],
        z: &[i64],
        grad_x: &mut [f64],
    ) -> SoResult<f64> {
        match send_main_thread_req(
            &self.tx,
            CompoundCallbackReq::LogpAndGradContinuous(x_unc.to_vec(), z.to_vec()),
        )? {
            CompoundCallbackResp::LogpAndGrad(lp, g) => {
                if g.len() != grad_x.len() {
                    return Err(SoError::DimensionMismatch {
                        context: "logp_and_grad_continuous grad_x".to_owned(),
                        expected: grad_x.len(),
                        actual: g.len(),
                    });
                }
                grad_x.copy_from_slice(&g);
                Ok(lp)
            }
            CompoundCallbackResp::Scalar(_) => Err(SoError::InvalidInput(
                "unexpected scalar response for logp_and_grad_continuous".to_owned(),
            )),
        }
    }

    fn logp_discrete_conditional(
        &self,
        j: usize,
        val: i64,
        x_unc: &[f64],
        z: &[i64],
    ) -> SoResult<f64> {
        match send_main_thread_req(
            &self.tx,
            CompoundCallbackReq::LogpDiscreteConditional(j, val, x_unc.to_vec(), z.to_vec()),
        )? {
            CompoundCallbackResp::Scalar(v) => Ok(v),
            CompoundCallbackResp::LogpAndGrad(_, _) => Err(SoError::InvalidInput(
                "unexpected pair response for logp_discrete_conditional".to_owned(),
            )),
        }
    }
}

#[savvy]
struct CompoundIdataHandle {
    inner: CompoundInferenceData,
}

#[savvy]
impl CompoundIdataHandle {
    fn sample(
        continuous_dim: i32,
        discrete_domains: ListSexp,
        logp_and_grad_continuous: Sexp,
        logp_discrete_conditional: Sexp,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        target_accept: f64,
        max_treedepth: i32,
        max_delta_h: f64,
        mass_matrix: &str,
        init_radius: f64,
        discrete_kernel: &str,
        discrete_scan_order: &str,
        n_discrete_sweeps: i32,
        compute_log_lik: bool,
        seed: i32,
        continuous_param_names: Option<StringSexp>,
        discrete_param_names: Option<StringSexp>,
        max_rank: Option<i32>,
        init_step_size: Option<f64>,
        init_continuous: Option<RealSexp>,
        init_discrete: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let cdim = validate_positive_usize(continuous_dim, "continuous_dim")?;
        let doms = parse_discrete_domains(discrete_domains)?;
        let cont_fn = FunctionSexp::try_from(logp_and_grad_continuous)?;
        let disc_fn = FunctionSexp::try_from(logp_discrete_conditional)?;
        let c_names = match parse_opt_param_names(continuous_param_names, "continuous_param_names")?
        {
            Some(ns) => ns,
            None => (0..cdim).map(|i| format!("x[{i}]")).collect(),
        };
        let d_names = match parse_opt_param_names(discrete_param_names, "discrete_param_names")? {
            Some(ns) => ns,
            None => (0..doms.len()).map(|j| format!("z[{j}]")).collect(),
        };
        let mm = parse_mass_matrix(mass_matrix, max_rank)?;
        let dk = parse_discrete_kernel(discrete_kernel)?;
        let dso = parse_discrete_scan_order(discrete_scan_order)?;
        let init_step = match init_step_size {
            Some(s) => Some(validate_scalar_f64(s, "init_step_size")?),
            None => None,
        };
        let init_c = match init_continuous {
            Some(r) => Some(validate_finite_real_slice("init_continuous", r.as_slice())?.to_vec()),
            None => None,
        };
        let init_d = match init_discrete {
            Some(s) => Some(extract_i64_vec_sexp(s, "init_discrete")?),
            None => None,
        };
        let cfg = CompoundNutsGibbsConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            target_accept: validate_scalar_f64(target_accept, "target_accept")?,
            max_treedepth: validate_positive_usize(max_treedepth, "max_treedepth")?,
            max_delta_h: validate_scalar_f64(max_delta_h, "max_delta_h")?,
            mass_matrix: mm,
            init_step_size: init_step,
            init_continuous: init_c,
            init_discrete: init_d,
            init_radius: validate_scalar_f64(init_radius, "init_radius")?,
            discrete_kernel: dk,
            discrete_scan_order: dso,
            n_discrete_sweeps: validate_positive_usize(n_discrete_sweeps, "n_discrete_sweeps")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
        };

        let (req_tx, req_rx) = mpsc::channel::<(
            CompoundCallbackReq,
            mpsc::SyncSender<SoResult<CompoundCallbackResp>>,
        )>();
        let target = RCompoundTargetAdapter {
            continuous_dim: cdim,
            continuous_names: c_names,
            discrete_domains: doms,
            discrete_names: d_names,
            tx: Mutex::new(req_tx),
        };

        let inner = std::thread::scope(|scope| {
            let worker = scope.spawn(move || {
                let r = sample_compound_nuts_gibbs(&target, &cfg);
                drop(target);
                r
            });
            while let Ok((req, reply_tx)) = req_rx.recv() {
                let reply: SoResult<CompoundCallbackResp> = match req {
                    CompoundCallbackReq::LogpAndGradContinuous(x, z) => (|| {
                        let z_i32: Vec<i32> = z
                            .iter()
                            .map(|&v| i64_to_r_int(v, "z"))
                            .collect::<savvy::Result<Vec<_>>>()
                            .map_err(|e| SoError::InvalidInput(format!("{e}")))?;
                        let mut args = FunctionArgs::new();
                        args.add(
                            "",
                            OwnedRealSexp::try_from_slice(&x)
                                .map_err(|e| SoError::InvalidInput(format!("x arg error: {e}")))?,
                        )
                        .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                        args.add(
                            "",
                            OwnedIntegerSexp::try_from_slice(&z_i32)
                                .map_err(|e| SoError::InvalidInput(format!("z arg error: {e}")))?,
                        )
                        .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                        let r = cont_fn.call(args).map_err(|e| {
                            SoError::InvalidInput(format!(
                                "logp_and_grad_continuous callback failed: {e}"
                            ))
                        })?;
                        let pair = match Sexp(r.inner()).into_typed() {
                            TypedSexp::List(lst) => {
                                if lst.len() != 2 {
                                    return Err(SoError::InvalidInput(
                                        "logp_and_grad_continuous must return a list of length 2: list(logp = <scalar>, grad = <numeric>)".to_owned(),
                                    ));
                                }
                                let mut lp_opt: Option<f64> = None;
                                let mut grad_opt: Option<Vec<f64>> = None;
                                for (idx, (nm, item)) in lst.iter().enumerate() {
                                    if nm == "logp" || (nm.is_empty() && idx == 0) {
                                        lp_opt = Some(sexp_to_scalar_f64_allow_neg_inf(
                                            item,
                                            "logp_and_grad_continuous$logp",
                                            true,
                                        )?);
                                    } else if nm == "grad" || (nm.is_empty() && idx == 1) {
                                        grad_opt = Some(sexp_to_finite_f64_vec(
                                            item,
                                            cdim,
                                            "logp_and_grad_continuous$grad",
                                        )?);
                                    }
                                }
                                let lp = lp_opt.ok_or_else(|| {
                                    SoError::InvalidInput(
                                        "logp_and_grad_continuous must return list(logp = <scalar>, grad = <numeric>)".to_owned(),
                                    )
                                })?;
                                let grad = grad_opt.ok_or_else(|| {
                                    SoError::InvalidInput(
                                        "logp_and_grad_continuous must return list(logp = <scalar>, grad = <numeric>)".to_owned(),
                                    )
                                })?;
                                (lp, grad)
                            }
                            _ => {
                                return Err(SoError::InvalidInput(
                                    "logp_and_grad_continuous must return list(logp, grad)"
                                        .to_owned(),
                                ));
                            }
                        };
                        drop(r);
                        Ok(CompoundCallbackResp::LogpAndGrad(pair.0, pair.1))
                    })(),
                    CompoundCallbackReq::LogpDiscreteConditional(j, val, x, z) => (|| {
                        let coord_i32 = usize_to_i32(j + 1);
                        let val_i32 = i64_to_r_int(val, "val")
                            .map_err(|e| SoError::InvalidInput(format!("{e}")))?;
                        let z_i32: Vec<i32> = z
                            .iter()
                            .map(|&v| i64_to_r_int(v, "z"))
                            .collect::<savvy::Result<Vec<_>>>()
                            .map_err(|e| SoError::InvalidInput(format!("{e}")))?;
                        let mut args = FunctionArgs::new();
                        args.add(
                            "",
                            OwnedIntegerSexp::try_from_scalar(coord_i32)
                                .map_err(|e| SoError::InvalidInput(format!("coord arg: {e}")))?,
                        )
                        .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                        args.add(
                            "",
                            OwnedIntegerSexp::try_from_scalar(val_i32)
                                .map_err(|e| SoError::InvalidInput(format!("val arg: {e}")))?,
                        )
                        .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                        args.add(
                            "",
                            OwnedRealSexp::try_from_slice(&x)
                                .map_err(|e| SoError::InvalidInput(format!("x arg: {e}")))?,
                        )
                        .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                        args.add(
                            "",
                            OwnedIntegerSexp::try_from_slice(&z_i32)
                                .map_err(|e| SoError::InvalidInput(format!("z arg: {e}")))?,
                        )
                        .map_err(|e| SoError::InvalidInput(format!("args error: {e}")))?;
                        let r = disc_fn.call(args).map_err(|e| {
                            SoError::InvalidInput(format!(
                                "logp_discrete_conditional callback failed: {e}"
                            ))
                        })?;
                        let lp = sexp_to_scalar_f64_allow_neg_inf(
                            Sexp(r.inner()),
                            "logp_discrete_conditional",
                            true,
                        )?;
                        drop(r);
                        Ok(CompoundCallbackResp::Scalar(lp))
                    })(
                    ),
                };
                let _ = reply_tx.send(reply);
            }
            match worker.join() {
                Ok(r) => r.map_err(so_err),
                Err(_) => Err(savvy::Error::new(
                    "compound NUTS-Gibbs worker thread terminated unexpectedly",
                )),
            }
        })?;

        Ok(Self { inner })
    }

    fn continuous(&self) -> savvy::Result<BayesIdataHandle> {
        Ok(BayesIdataHandle {
            idata: self.inner.continuous.clone(),
            method: "compound_nuts_gibbs".to_owned(),
            extras_num: Vec::new(),
        })
    }

    fn discrete_param_chains(&self, name: &str) -> savvy::Result<Sexp> {
        let chains = self.inner.discrete_param_chains(name).map_err(so_err)?;
        let nrow = chains.len();
        let ncol = chains.first().map_or(0, Vec::len);
        let mut out = OwnedIntegerSexp::new(nrow * ncol)?;
        {
            let buf = out.as_mut_slice();
            for j in 0..ncol {
                for i in 0..nrow {
                    buf[j * nrow + i] = i64_to_r_int(chains[i][j], "discrete_param_chains")?;
                }
            }
        }
        out.set_dim(&[nrow, ncol])?;
        Ok(out.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "discrete_param_names",
            OwnedStringSexp::try_from_slice(&self.inner.discrete_param_names)?,
        )?;
        out.set_name_and_value(
            1,
            "discrete_domains",
            discrete_domains_to_r_list(&self.inner.discrete_domains)?,
        )?;
        out.set_name_and_value(
            2,
            "discrete_draws",
            discrete_draws_to_r_array3(&self.inner.discrete_draws)?,
        )?;
        out.set_name_and_value(
            3,
            "discrete_diagnostics",
            discrete_diag_to_r_list(&self.inner.discrete_diagnostics)?,
        )?;
        Ok(out.into())
    }
}

// ---- Differentiable Numerical Kernels (`so-autodiff`): GK15 & DOPRI5 RK45 ----

fn quad_result_to_r(res: QuadResult<f64>) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "value", OwnedRealSexp::try_from_scalar(res.value)?)?;
    out.set_name_and_value(
        1,
        "error_estimate",
        OwnedRealSexp::try_from_scalar(res.error_estimate)?,
    )?;
    out.set_name_and_value(
        2,
        "raw_error",
        OwnedRealSexp::try_from_scalar(res.raw_error)?,
    )?;
    out.set_name_and_value(
        3,
        "max_component_error",
        OwnedRealSexp::try_from_scalar(res.max_component_error)?,
    )?;
    out.set_name_and_value(
        4,
        "n_evals",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_evals))?,
    )?;
    out.set_name_and_value(
        5,
        "n_subdivisions",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_subdivisions))?,
    )?;
    out.set_name_and_value(
        6,
        "converged",
        OwnedLogicalSexp::try_from_scalar(res.converged)?,
    )?;
    Ok(out.into())
}

fn eval_r_quad_integrand(f: &FunctionSexp, t: f64) -> SoResult<f64> {
    let mut args = FunctionArgs::new();
    let t_sexp = OwnedRealSexp::try_from_scalar(t)
        .map_err(|e| SoError::InvalidInput(format!("integrand arg error: {e}")))?;
    args.add("", t_sexp)
        .map_err(|e| SoError::InvalidInput(format!("integrand args error: {e}")))?;
    let r = f
        .call(args)
        .map_err(|e| SoError::InvalidInput(format!("integrand callback failed: {e}")))?;
    let val = sexp_to_scalar_f64_allow_neg_inf(Sexp(r.inner()), "integrand", false)?;
    drop(r);
    Ok(val)
}

#[savvy]
fn rs_autodiff_quad_gk15(func: Sexp, a: f64, b: f64) -> savvy::Result<Sexp> {
    let f = FunctionSexp::try_from(func)?;
    let av = validate_scalar_f64(a, "a")?;
    let bv = validate_scalar_f64(b, "b")?;
    let res = quad_gk15(|t| eval_r_quad_integrand(&f, t), av, bv).map_err(so_err)?;
    quad_result_to_r(res)
}

#[savvy]
fn rs_autodiff_quad_gk15_adaptive(
    func: Sexp,
    abs_tol: f64,
    rel_tol: f64,
    max_subdivisions: i32,
    a: Option<f64>,
    b: Option<f64>,
) -> savvy::Result<Sexp> {
    let f = FunctionSexp::try_from(func)?;
    if let Some(av) = a {
        match classify_real(av) {
            RealSentinel::NaReal | RealSentinel::Nan => {
                return Err(savvy::Error::new("`a` must not be NA or NaN"));
            }
            RealSentinel::Infinite if av.is_sign_positive() => {
                return Err(savvy::Error::new(
                    "`a` (lower bound) cannot be +Inf (use finite value or -Inf/NULL)",
                ));
            }
            RealSentinel::Finite | RealSentinel::Infinite => {}
        }
    }
    if let Some(bv) = b {
        match classify_real(bv) {
            RealSentinel::NaReal | RealSentinel::Nan => {
                return Err(savvy::Error::new("`b` must not be NA or NaN"));
            }
            RealSentinel::Infinite if bv.is_sign_negative() => {
                return Err(savvy::Error::new(
                    "`b` (upper bound) cannot be -Inf (use finite value or +Inf/NULL)",
                ));
            }
            RealSentinel::Finite | RealSentinel::Infinite => {}
        }
    }
    let a_neg_inf = match a {
        None => true,
        Some(av) => av.is_infinite() && av.is_sign_negative(),
    };
    let b_pos_inf = match b {
        None => true,
        Some(bv) => bv.is_infinite() && bv.is_sign_positive(),
    };
    let domain = match (a_neg_inf, b_pos_inf, a, b) {
        (true, true, _, _) => QuadDomain::Infinite,
        (true, false, _, Some(bv)) => QuadDomain::SemiInfiniteLower(bv),
        (false, true, Some(av), _) => QuadDomain::SemiInfiniteUpper(av),
        (false, false, Some(av), Some(bv)) => QuadDomain::Finite(av, bv),
        _ => QuadDomain::Infinite,
    };
    let cfg = QuadConfig::builder()
        .with_abs_tol(validate_scalar_f64(abs_tol, "abs_tol")?)
        .with_rel_tol(validate_scalar_f64(rel_tol, "rel_tol")?)
        .with_max_subdivisions(validate_positive_usize(
            max_subdivisions,
            "max_subdivisions",
        )?)
        .build()
        .map_err(so_err)?;
    let res = quad_gk15_adaptive(|t| eval_r_quad_integrand(&f, t), domain, &cfg).map_err(so_err)?;
    quad_result_to_r(res)
}

enum OdeCallbackReq {
    Rhs(f64, Vec<f64>, Vec<f64>),
    JacY(f64, Vec<f64>, Vec<f64>),
    JacTheta(f64, Vec<f64>, Vec<f64>),
}

enum OdeCallbackResp {
    Vec(Vec<f64>),
    Mat(Mat<f64>),
}

struct ROdeSystemAdapter {
    state_dim: usize,
    param_dim: usize,
    has_jac_y: bool,
    has_jac_theta: bool,
    fd_eps: f64,
    tx: CallbackTx<OdeCallbackReq, OdeCallbackResp>,
}

impl ROdeSystemAdapter {
    fn eval_jac_y(&self, t: f64, y: &[f64], theta: &[f64]) -> SoResult<Mat<f64>> {
        let d = self.state_dim;
        if self.has_jac_y {
            return match send_main_thread_req(
                &self.tx,
                OdeCallbackReq::JacY(t, y.to_vec(), theta.to_vec()),
            )? {
                OdeCallbackResp::Mat(m) => Ok(m),
                OdeCallbackResp::Vec(_) => Err(SoError::InvalidInput(
                    "unexpected vector response for jac_y".to_owned(),
                )),
            };
        }
        let mut jac = Mat::<f64>::zeros(d, d);
        let mut y_pert = y.to_vec();
        let mut f_plus = vec![0.0; d];
        let mut f_minus = vec![0.0; d];
        for j in 0..d {
            let h = self.fd_eps * (1.0 + y[j].abs());
            y_pert[j] = y[j] + h;
            self.rhs_f64(t, &y_pert, theta, &mut f_plus)?;
            y_pert[j] = y[j] - h;
            self.rhs_f64(t, &y_pert, theta, &mut f_minus)?;
            y_pert[j] = y[j];
            let inv_2h = 0.5 / h;
            for i in 0..d {
                jac[(i, j)] = (f_plus[i] - f_minus[i]) * inv_2h;
            }
        }
        Ok(jac)
    }

    fn eval_jac_theta(&self, t: f64, y: &[f64], theta: &[f64]) -> SoResult<Mat<f64>> {
        let d = self.state_dim;
        let p = self.param_dim;
        if p == 0 {
            return Ok(Mat::<f64>::zeros(d, 0));
        }
        if self.has_jac_theta {
            return match send_main_thread_req(
                &self.tx,
                OdeCallbackReq::JacTheta(t, y.to_vec(), theta.to_vec()),
            )? {
                OdeCallbackResp::Mat(m) => Ok(m),
                OdeCallbackResp::Vec(_) => Err(SoError::InvalidInput(
                    "unexpected vector response for jac_theta".to_owned(),
                )),
            };
        }
        let mut jac = Mat::<f64>::zeros(d, p);
        let mut th_pert = theta.to_vec();
        let mut f_plus = vec![0.0; d];
        let mut f_minus = vec![0.0; d];
        for k in 0..p {
            let h = self.fd_eps * (1.0 + theta[k].abs());
            th_pert[k] = theta[k] + h;
            self.rhs_f64(t, y, &th_pert, &mut f_plus)?;
            th_pert[k] = theta[k] - h;
            self.rhs_f64(t, y, &th_pert, &mut f_minus)?;
            th_pert[k] = theta[k];
            let inv_2h = 0.5 / h;
            for i in 0..d {
                jac[(i, k)] = (f_plus[i] - f_minus[i]) * inv_2h;
            }
        }
        Ok(jac)
    }
}

impl OdeSystem for ROdeSystemAdapter {
    fn state_dim(&self) -> usize {
        self.state_dim
    }

    fn param_dim(&self) -> usize {
        self.param_dim
    }

    fn rhs_f64(&self, t: f64, y: &[f64], theta: &[f64], dy: &mut [f64]) -> SoResult<()> {
        match send_main_thread_req(&self.tx, OdeCallbackReq::Rhs(t, y.to_vec(), theta.to_vec()))? {
            OdeCallbackResp::Vec(v) => {
                if v.len() != dy.len() {
                    return Err(SoError::DimensionMismatch {
                        context: "ODE rhs output".to_owned(),
                        expected: dy.len(),
                        actual: v.len(),
                    });
                }
                dy.copy_from_slice(&v);
                Ok(())
            }
            OdeCallbackResp::Mat(_) => Err(SoError::InvalidInput(
                "unexpected matrix response for ODE rhs".to_owned(),
            )),
        }
    }

    fn rhs_jvp(
        &self,
        t: f64,
        y: &[f64],
        y_dot: &[f64],
        theta: &[f64],
        theta_dot: &[f64],
        dy: &mut [f64],
        jvp: &mut [f64],
    ) -> SoResult<()> {
        self.rhs_f64(t, y, theta, dy)?;
        let jy = self.eval_jac_y(t, y, theta)?;
        let jt = self.eval_jac_theta(t, y, theta)?;
        let d = self.state_dim;
        let p = self.param_dim;
        for i in 0..d {
            let mut acc = 0.0_f64;
            for j in 0..d {
                acc += jy[(i, j)] * y_dot[j];
            }
            for k in 0..p {
                acc += jt[(i, k)] * theta_dot[k];
            }
            jvp[i] = acc;
        }
        Ok(())
    }

    fn rhs_vjp(
        &self,
        t: f64,
        y: &[f64],
        theta: &[f64],
        adj_y: &[f64],
        vjp_y: &mut [f64],
        vjp_theta: &mut [f64],
    ) -> SoResult<()> {
        let jy = self.eval_jac_y(t, y, theta)?;
        let jt = self.eval_jac_theta(t, y, theta)?;
        let d = self.state_dim;
        let p = self.param_dim;
        for j in 0..d {
            let mut acc = 0.0_f64;
            for i in 0..d {
                acc += jy[(i, j)] * adj_y[i];
            }
            vjp_y[j] = acc;
        }
        for k in 0..p {
            let mut acc = 0.0_f64;
            for i in 0..d {
                acc += jt[(i, k)] * adj_y[i];
            }
            vjp_theta[k] = acc;
        }
        Ok(())
    }
}

fn build_r_ode_args(t: f64, y: &[f64], theta: &[f64], ctx: &str) -> SoResult<FunctionArgs> {
    let mut args = FunctionArgs::new();
    args.add(
        "",
        OwnedRealSexp::try_from_scalar(t)
            .map_err(|e| SoError::InvalidInput(format!("{ctx} t arg error: {e}")))?,
    )
    .map_err(|e| SoError::InvalidInput(format!("{ctx} args error: {e}")))?;
    args.add(
        "",
        OwnedRealSexp::try_from_slice(y)
            .map_err(|e| SoError::InvalidInput(format!("{ctx} y arg error: {e}")))?,
    )
    .map_err(|e| SoError::InvalidInput(format!("{ctx} args error: {e}")))?;
    args.add(
        "",
        OwnedRealSexp::try_from_slice(theta)
            .map_err(|e| SoError::InvalidInput(format!("{ctx} theta arg error: {e}")))?,
    )
    .map_err(|e| SoError::InvalidInput(format!("{ctx} args error: {e}")))?;
    Ok(args)
}

fn serve_ode_requests(
    req_rx: &CallbackRx<OdeCallbackReq, OdeCallbackResp>,
    rhs_fn: &FunctionSexp,
    jac_y_fn: Option<&FunctionSexp>,
    jac_theta_fn: Option<&FunctionSexp>,
    state_dim: usize,
    param_dim: usize,
) {
    while let Ok((req, reply_tx)) = req_rx.recv() {
        let reply: SoResult<OdeCallbackResp> = match req {
            OdeCallbackReq::Rhs(t, y, th) => (|| {
                let args = build_r_ode_args(t, &y, &th, "ODE rhs")?;
                let r = rhs_fn
                    .call(args)
                    .map_err(|e| SoError::InvalidInput(format!("ODE rhs callback failed: {e}")))?;
                let v = sexp_to_finite_f64_vec(Sexp(r.inner()), state_dim, "ODE rhs")?;
                drop(r);
                Ok(OdeCallbackResp::Vec(v))
            })(),
            OdeCallbackReq::JacY(t, y, th) => (|| {
                let jy = jac_y_fn.ok_or_else(|| {
                    SoError::InvalidInput("jac_y callback was not provided".to_owned())
                })?;
                let args = build_r_ode_args(t, &y, &th, "ODE jac_y")?;
                let r = jy.call(args).map_err(|e| {
                    SoError::InvalidInput(format!("ODE jac_y callback failed: {e}"))
                })?;
                let m = sexp_to_finite_mat(Sexp(r.inner()), state_dim, state_dim, "ODE jac_y")?;
                drop(r);
                Ok(OdeCallbackResp::Mat(m))
            })(),
            OdeCallbackReq::JacTheta(t, y, th) => (|| {
                let jt = jac_theta_fn.ok_or_else(|| {
                    SoError::InvalidInput("jac_theta callback was not provided".to_owned())
                })?;
                let args = build_r_ode_args(t, &y, &th, "ODE jac_theta")?;
                let r = jt.call(args).map_err(|e| {
                    SoError::InvalidInput(format!("ODE jac_theta callback failed: {e}"))
                })?;
                let m = sexp_to_finite_mat(Sexp(r.inner()), state_dim, param_dim, "ODE jac_theta")?;
                drop(r);
                Ok(OdeCallbackResp::Mat(m))
            })(),
        };
        let _ = reply_tx.send(reply);
    }
}

fn build_r_ode_config(
    abs_tol: f64,
    rel_tol: f64,
    max_steps: i32,
    min_step: f64,
    safety: f64,
    fac_min: f64,
    fac_max: f64,
    sens_in_error_control: bool,
    init_step: Option<f64>,
    max_step: Option<f64>,
) -> savvy::Result<OdeConfig> {
    let ms = match max_step {
        None => f64::INFINITY,
        Some(v) => match classify_real(v) {
            RealSentinel::Finite => v,
            RealSentinel::Infinite if v.is_sign_positive() => f64::INFINITY,
            _ => {
                return Err(savvy::Error::new(
                    "`max_step` must be a positive finite number, Inf, or NULL",
                ));
            }
        },
    };
    let mut b = OdeConfig::builder()
        .with_abs_tol(validate_scalar_f64(abs_tol, "abs_tol")?)
        .with_rel_tol(validate_scalar_f64(rel_tol, "rel_tol")?)
        .with_max_steps(validate_positive_usize(max_steps, "max_steps")?)
        .with_min_step(validate_scalar_f64(min_step, "min_step")?)
        .with_max_step(ms)
        .with_safety(validate_scalar_f64(safety, "safety")?)
        .with_fac_min(validate_scalar_f64(fac_min, "fac_min")?)
        .with_fac_max(validate_scalar_f64(fac_max, "fac_max")?)
        .with_sens_in_error_control(sens_in_error_control);
    if let Some(h0) = init_step {
        b = b.with_init_step(validate_scalar_f64(h0, "init_step")?);
    }
    b.build().map_err(so_err)
}

fn mats_to_r_array3(mats: &[Mat<f64>]) -> savvy::Result<Sexp> {
    let d0 = mats.len();
    let d1 = mats.first().map_or(0, Mat::nrows);
    let d2 = mats.first().map_or(0, Mat::ncols);
    let mut out = OwnedRealSexp::new(d0 * d1 * d2)?;
    {
        let buf = out.as_mut_slice();
        for k in 0..d2 {
            for j in 0..d1 {
                for i in 0..d0 {
                    buf[i + d0 * (j + d1 * k)] = mats[i][(j, k)];
                }
            }
        }
    }
    out.set_dim(&[d0, d1, d2])?;
    Ok(out.into())
}

#[savvy]
struct OdeSolutionHandle {
    inner: OdeSolution,
}

#[savvy]
impl OdeSolutionHandle {
    fn solve(
        rhs: Sexp,
        t0: f64,
        y0: RealSexp,
        theta: RealSexp,
        t_obs: RealSexp,
        abs_tol: f64,
        rel_tol: f64,
        max_steps: i32,
        min_step: f64,
        safety: f64,
        fac_min: f64,
        fac_max: f64,
        init_step: Option<f64>,
        max_step: Option<f64>,
    ) -> savvy::Result<Self> {
        let rhs_fn = FunctionSexp::try_from(rhs)?;
        let t0_v = validate_scalar_f64(t0, "t0")?;
        let y0_vec = validate_finite_real_slice("y0", y0.as_slice())?.to_vec();
        let th_vec = validate_finite_real_slice("theta", theta.as_slice())?.to_vec();
        let tobs_vec = validate_finite_real_slice("t_obs", t_obs.as_slice())?.to_vec();
        let cfg = build_r_ode_config(
            abs_tol, rel_tol, max_steps, min_step, safety, fac_min, fac_max, true, init_step,
            max_step,
        )?;
        let state_dim = y0_vec.len();
        let param_dim = th_vec.len();
        let (req_tx, req_rx) =
            mpsc::channel::<(OdeCallbackReq, mpsc::SyncSender<SoResult<OdeCallbackResp>>)>();
        let sys = ROdeSystemAdapter {
            state_dim,
            param_dim,
            has_jac_y: false,
            has_jac_theta: false,
            fd_eps: 1e-7,
            tx: Mutex::new(req_tx),
        };
        let inner = std::thread::scope(|scope| {
            let worker = scope.spawn(move || {
                let r = ode_rk45(&sys, t0_v, &y0_vec, &th_vec, &tobs_vec, &cfg);
                drop(sys);
                r
            });
            serve_ode_requests(&req_rx, &rhs_fn, None, None, state_dim, param_dim);
            match worker.join() {
                Ok(r) => r.map_err(so_err),
                Err(_) => Err(savvy::Error::new(
                    "ODE RK45 worker thread terminated unexpectedly",
                )),
            }
        })?;
        Ok(Self { inner })
    }

    fn eval(&self, t: f64) -> savvy::Result<Sexp> {
        let tv = validate_scalar_f64(t, "t")?;
        let v = self.inner.trajectory.eval(tv).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&v)?.into())
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(7, true)?;
        out.set_name_and_value(
            0,
            "t_obs",
            OwnedRealSexp::try_from_slice(&self.inner.t_obs)?,
        )?;
        out.set_name_and_value(1, "y_obs", rows_to_r_matrix(&self.inner.y_obs)?)?;
        out.set_name_and_value(
            2,
            "t_knots",
            OwnedRealSexp::try_from_slice(self.inner.trajectory.t_knots())?,
        )?;
        out.set_name_and_value(
            3,
            "y_end",
            OwnedRealSexp::try_from_slice(self.inner.trajectory.y_end())?,
        )?;
        out.set_name_and_value(
            4,
            "n_steps",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.trajectory.n_steps()))?,
        )?;
        out.set_name_and_value(
            5,
            "n_rejected",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.trajectory.n_rejected()))?,
        )?;
        out.set_name_and_value(
            6,
            "n_rhs_evals",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.trajectory.n_rhs_evals()))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
fn rs_autodiff_ode_rk45_forward_sens(
    rhs: Sexp,
    t0: f64,
    y0: RealSexp,
    theta: RealSexp,
    t_obs: RealSexp,
    fd_eps: f64,
    abs_tol: f64,
    rel_tol: f64,
    max_steps: i32,
    min_step: f64,
    safety: f64,
    fac_min: f64,
    fac_max: f64,
    sens_in_error_control: bool,
    jac_y: Option<Sexp>,
    jac_theta: Option<Sexp>,
    init_step: Option<f64>,
    max_step: Option<f64>,
) -> savvy::Result<Sexp> {
    let rhs_fn = FunctionSexp::try_from(rhs)?;
    let jy_fn = match jac_y {
        Some(s) => Some(FunctionSexp::try_from(s)?),
        None => None,
    };
    let jt_fn = match jac_theta {
        Some(s) => Some(FunctionSexp::try_from(s)?),
        None => None,
    };
    let t0_v = validate_scalar_f64(t0, "t0")?;
    let y0_vec = validate_finite_real_slice("y0", y0.as_slice())?.to_vec();
    let th_vec = validate_finite_real_slice("theta", theta.as_slice())?.to_vec();
    let tobs_vec = validate_finite_real_slice("t_obs", t_obs.as_slice())?.to_vec();
    let eps = validate_scalar_f64(fd_eps, "fd_eps")?;
    let cfg = build_r_ode_config(
        abs_tol,
        rel_tol,
        max_steps,
        min_step,
        safety,
        fac_min,
        fac_max,
        sens_in_error_control,
        init_step,
        max_step,
    )?;
    let state_dim = y0_vec.len();
    let param_dim = th_vec.len();
    let (req_tx, req_rx) =
        mpsc::channel::<(OdeCallbackReq, mpsc::SyncSender<SoResult<OdeCallbackResp>>)>();
    let sys = ROdeSystemAdapter {
        state_dim,
        param_dim,
        has_jac_y: jy_fn.is_some(),
        has_jac_theta: jt_fn.is_some(),
        fd_eps: eps,
        tx: Mutex::new(req_tx),
    };
    let res: OdeForwardSensResult = std::thread::scope(|scope| {
        let worker = scope.spawn(move || {
            let r = ode_rk45_forward_sens(&sys, t0_v, &y0_vec, &th_vec, &tobs_vec, &cfg);
            drop(sys);
            r
        });
        serve_ode_requests(
            &req_rx,
            &rhs_fn,
            jy_fn.as_ref(),
            jt_fn.as_ref(),
            state_dim,
            param_dim,
        );
        match worker.join() {
            Ok(r) => r.map_err(so_err),
            Err(_) => Err(savvy::Error::new(
                "ODE RK45 forward sensitivity worker thread terminated unexpectedly",
            )),
        }
    })?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "t_obs", OwnedRealSexp::try_from_slice(&res.t_obs)?)?;
    out.set_name_and_value(1, "y_obs", rows_to_r_matrix(&res.y_obs)?)?;
    out.set_name_and_value(2, "dy_dy0", mats_to_r_array3(&res.dy_dy0)?)?;
    out.set_name_and_value(3, "dy_dtheta", mats_to_r_array3(&res.dy_dtheta)?)?;
    out.set_name_and_value(
        4,
        "n_steps",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_steps))?,
    )?;
    out.set_name_and_value(
        5,
        "n_rejected",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_rejected))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_autodiff_ode_rk45_adjoint(
    rhs: Sexp,
    t0: f64,
    y0: RealSexp,
    theta: RealSexp,
    t_obs: RealSexp,
    adj_y_obs: RealSexp,
    fd_eps: f64,
    abs_tol: f64,
    rel_tol: f64,
    max_steps: i32,
    min_step: f64,
    safety: f64,
    fac_min: f64,
    fac_max: f64,
    jac_y: Option<Sexp>,
    jac_theta: Option<Sexp>,
    init_step: Option<f64>,
    max_step: Option<f64>,
) -> savvy::Result<Sexp> {
    let rhs_fn = FunctionSexp::try_from(rhs)?;
    let jy_fn = match jac_y {
        Some(s) => Some(FunctionSexp::try_from(s)?),
        None => None,
    };
    let jt_fn = match jac_theta {
        Some(s) => Some(FunctionSexp::try_from(s)?),
        None => None,
    };
    let t0_v = validate_scalar_f64(t0, "t0")?;
    let y0_vec = validate_finite_real_slice("y0", y0.as_slice())?.to_vec();
    let th_vec = validate_finite_real_slice("theta", theta.as_slice())?.to_vec();
    let tobs_vec = validate_finite_real_slice("t_obs", t_obs.as_slice())?.to_vec();
    let ar = real_matrix_as_mat_ref(&adj_y_obs, "adj_y_obs")?;
    let mut adj_rows = Vec::with_capacity(ar.nrows());
    for r in 0..ar.nrows() {
        adj_rows.push((0..ar.ncols()).map(|c| ar[(r, c)]).collect());
    }
    let eps = validate_scalar_f64(fd_eps, "fd_eps")?;
    let cfg = build_r_ode_config(
        abs_tol, rel_tol, max_steps, min_step, safety, fac_min, fac_max, true, init_step, max_step,
    )?;
    let state_dim = y0_vec.len();
    let param_dim = th_vec.len();
    let (req_tx, req_rx) =
        mpsc::channel::<(OdeCallbackReq, mpsc::SyncSender<SoResult<OdeCallbackResp>>)>();
    let sys = ROdeSystemAdapter {
        state_dim,
        param_dim,
        has_jac_y: jy_fn.is_some(),
        has_jac_theta: jt_fn.is_some(),
        fd_eps: eps,
        tx: Mutex::new(req_tx),
    };
    let res: OdeAdjointResult = std::thread::scope(|scope| {
        let worker = scope.spawn(move || {
            let r = ode_rk45_adjoint(&sys, t0_v, &y0_vec, &th_vec, &tobs_vec, &adj_rows, &cfg);
            drop(sys);
            r
        });
        serve_ode_requests(
            &req_rx,
            &rhs_fn,
            jy_fn.as_ref(),
            jt_fn.as_ref(),
            state_dim,
            param_dim,
        );
        match worker.join() {
            Ok(r) => r.map_err(so_err),
            Err(_) => Err(savvy::Error::new(
                "ODE RK45 adjoint worker thread terminated unexpectedly",
            )),
        }
    })?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "y_obs", rows_to_r_matrix(&res.y_obs)?)?;
    out.set_name_and_value(1, "grad_y0", OwnedRealSexp::try_from_slice(&res.grad_y0)?)?;
    out.set_name_and_value(
        2,
        "grad_theta",
        OwnedRealSexp::try_from_slice(&res.grad_theta)?,
    )?;
    out.set_name_and_value(
        3,
        "n_forward_steps",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_forward_steps))?,
    )?;
    out.set_name_and_value(
        4,
        "n_backward_steps",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_backward_steps))?,
    )?;
    Ok(out.into())
}

// ============================================================================
// Track 4 Slice 4D-2: Chipman-George-McCulloch BART (`BartModel`)
// ============================================================================

fn parse_bart_kind(name: &str) -> savvy::Result<BartKind> {
    match name.to_ascii_lowercase().as_str() {
        "regression" | "gaussian" | "normal" => Ok(BartKind::Regression),
        "probit" | "binary" | "classification" => Ok(BartKind::Probit),
        other => Err(savvy::Error::new(format!(
            "invalid BART kind `{other}` (expected 'regression' or 'probit')"
        ))),
    }
}

fn bart_kind_label(kind: BartKind) -> &'static str {
    match kind {
        BartKind::Regression => "regression",
        BartKind::Probit => "probit",
    }
}

fn bart_prediction_to_r(pred: BartPrediction) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&pred.mean)?)?;
    out.set_name_and_value(
        1,
        "latent_mean",
        OwnedRealSexp::try_from_slice(&pred.latent_mean)?,
    )?;
    out.set_name_and_value(2, "sd", OwnedRealSexp::try_from_slice(&pred.sd)?)?;
    out.set_name_and_value(
        3,
        "credible_lower",
        OwnedRealSexp::try_from_slice(&pred.credible_lower)?,
    )?;
    out.set_name_and_value(
        4,
        "credible_upper",
        OwnedRealSexp::try_from_slice(&pred.credible_upper)?,
    )?;
    out.set_name_and_value(
        5,
        "pred_lower",
        OwnedRealSexp::try_from_slice(&pred.pred_lower)?,
    )?;
    out.set_name_and_value(
        6,
        "pred_upper",
        OwnedRealSexp::try_from_slice(&pred.pred_upper)?,
    )?;
    out.set_name_and_value(7, "alpha", OwnedRealSexp::try_from_scalar(pred.alpha)?)?;
    Ok(out.into())
}

#[savvy]
struct BartHandle {
    fit: BartFit,
}

#[savvy]
impl BartHandle {
    fn fit(
        x: RealSexp,
        y: RealSexp,
        kind: &str,
        n_trees: i32,
        n_chains: i32,
        n_warmup: i32,
        n_draws: i32,
        thin: i32,
        alpha: f64,
        beta: f64,
        k: f64,
        nu: f64,
        q: f64,
        numcut: i32,
        min_leaf_obs: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<Self> {
        let xref = real_matrix_as_mat_ref(&x, "x")?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let bart_kind = parse_bart_kind(kind)?;
        let cfg = BartConfig::builder()
            .with_kind(bart_kind)
            .with_n_trees(validate_positive_usize(n_trees, "n_trees")?)
            .with_n_chains(validate_positive_usize(n_chains, "n_chains")?)
            .with_n_warmup(validate_nonneg_usize(n_warmup, "n_warmup")?)
            .with_n_draws(validate_positive_usize(n_draws, "n_draws")?)
            .with_thin(validate_positive_usize(thin, "thin")?)
            .with_alpha(validate_scalar_f64(alpha, "alpha")?)
            .with_beta(validate_scalar_f64(beta, "beta")?)
            .with_k(validate_scalar_f64(k, "k")?)
            .with_nu(validate_scalar_f64(nu, "nu")?)
            .with_q(validate_scalar_f64(q, "q")?)
            .with_numcut(validate_positive_usize(numcut, "numcut")?)
            .with_min_leaf_obs(validate_positive_usize(min_leaf_obs, "min_leaf_obs")?)
            .with_compute_log_lik(compute_log_lik)
            .with_seed(validate_seed(seed)?)
            .build()
            .map_err(so_err)?;
        let fit = BartModel::fit(xref, ys, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn predict(&self, x_new: RealSexp, alpha: f64, seed: Option<i32>) -> savvy::Result<Sexp> {
        let xref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let rng_seed = match seed {
            Some(s) => validate_seed(s)?,
            None => self.fit.config.seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        };
        let mut rng = SoRng::seed(rng_seed);
        let pred = self.fit.predict(xref, a, &mut rng).map_err(so_err)?;
        bart_prediction_to_r(pred)
    }

    fn predict_mean(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let vals = self.fit.predict_mean(xref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn predict_draws(&self, x_new: RealSexp) -> savvy::Result<Sexp> {
        let xref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let draws = self.fit.predict_draws(xref).map_err(so_err)?;
        mat_to_r_matrix(draws.as_ref(), None, None)
    }

    fn idata(&self) -> savvy::Result<BayesIdataHandle> {
        Ok(BayesIdataHandle {
            idata: self.fit.inference_data.clone(),
            method: format!("bart_{}", bart_kind_label(self.fit.kind)),
            extras_num: Vec::new(),
        })
    }

    fn details(&self) -> savvy::Result<Sexp> {
        let sigma_mean = if self.fit.sigma_draws.is_empty() {
            match self.fit.kind {
                BartKind::Regression => 0.0,
                BartKind::Probit => 1.0,
            }
        } else {
            let sum: f64 = self.fit.sigma_draws.iter().sum();
            sum / (self.fit.sigma_draws.len() as f64)
        };
        let mut out = OwnedListSexp::new(19, true)?;
        out.set_name_and_value(
            0,
            "kind",
            OwnedStringSexp::try_from_scalar(bart_kind_label(self.fit.kind))?,
        )?;
        out.set_name_and_value(
            1,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            2,
            "n_features",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_features))?,
        )?;
        out.set_name_and_value(
            3,
            "n_trees",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.config.n_trees))?,
        )?;
        out.set_name_and_value(
            4,
            "n_chains",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.config.n_chains))?,
        )?;
        out.set_name_and_value(
            5,
            "n_warmup",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.config.n_warmup))?,
        )?;
        out.set_name_and_value(
            6,
            "n_draws",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.config.n_draws))?,
        )?;
        out.set_name_and_value(
            7,
            "thin",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.config.thin))?,
        )?;
        out.set_name_and_value(
            8,
            "y_shift",
            OwnedRealSexp::try_from_scalar(self.fit.y_shift)?,
        )?;
        out.set_name_and_value(
            9,
            "y_scale",
            OwnedRealSexp::try_from_scalar(self.fit.y_scale)?,
        )?;
        out.set_name_and_value(
            10,
            "sigma_mu",
            OwnedRealSexp::try_from_scalar(self.fit.sigma_mu)?,
        )?;
        out.set_name_and_value(
            11,
            "sigma_hat_rough",
            OwnedRealSexp::try_from_scalar(self.fit.sigma_hat_rough)?,
        )?;
        out.set_name_and_value(
            12,
            "prior_lambda",
            OwnedRealSexp::try_from_scalar(self.fit.lambda)?,
        )?;
        out.set_name_and_value(
            13,
            "constant_y",
            OwnedLogicalSexp::try_from_scalar(self.fit.constant_y)?,
        )?;
        out.set_name_and_value(14, "vip", OwnedRealSexp::try_from_slice(&self.fit.vip)?)?;
        out.set_name_and_value(
            15,
            "accept_rate",
            OwnedRealSexp::try_from_slice(&self.fit.accept_rate)?,
        )?;
        out.set_name_and_value(
            16,
            "f_hat_train",
            OwnedRealSexp::try_from_slice(&self.fit.f_hat_train)?,
        )?;
        out.set_name_and_value(
            17,
            "sigma_draws",
            OwnedRealSexp::try_from_slice(&self.fit.sigma_draws)?,
        )?;
        out.set_name_and_value(
            18,
            "sigma_mean",
            OwnedRealSexp::try_from_scalar(sigma_mean)?,
        )?;
        Ok(out.into())
    }
}
