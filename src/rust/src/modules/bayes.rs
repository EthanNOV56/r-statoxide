//! Pure-Rust Probabilistic Programming & Bayesian Inference (`so-bayes`) via `savvy`.
//!
//! Exposes `BayesModelHandle` (PPL `ModelBuilder` with `so_autodiff::Var` graph nodes),
//! NUTS / HMC / ADVI / Laplace / Pathfinder / SMC samplers, Bayesian regression presets,
//! `BayesIdataHandle`, and ArviZ-grade diagnostics (`r_hat`, `ess_bulk`, `ess_tail`,
//! `psis_loo`, `waic`, `summarize`).

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with sampler configuration options"
)]

use std::collections::BTreeMap;

use savvy::{
    savvy, NullSexp, OwnedIntegerSexp, OwnedListSexp, OwnedRealSexp, OwnedStringSexp, RealSexp,
    Sexp, TypedSexp,
};
use so_autodiff::Var;
use so_bayes::{
    bayesian_linear_regression, bayesian_logistic_regression, ess_bulk, ess_tail, fit_advi,
    fit_laplace, fit_pathfinder, psis_loo, r_hat, sample_hmc, sample_nuts, sample_smc, summarize,
    waic, AdviConfig, AdviMode, BayesLinearConfig, BayesLogisticConfig, HmcConfig, InferenceData,
    LaplaceConfig, MassMatrixKind, ModelBuilder, NutsConfig, Param, PathfinderConfig,
    PsisLooResult, SmcConfig, SmcKernel, WaicResult,
};

use crate::convert::{mat_to_r_matrix, rows_to_r_matrix, so_err, usize_to_i32, vec3_to_r_array};
use crate::na_bridge::{
    is_r_na_int, real_matrix_as_mat_ref, validate_binary_f64_sexp, validate_finite_real_slice,
    validate_nonneg_usize, validate_positive_usize, validate_scalar_f64, validate_seed,
};

fn parse_mass_matrix(name: &str) -> savvy::Result<MassMatrixKind> {
    match name.to_ascii_lowercase().as_str() {
        "unit" | "identity" => Ok(MassMatrixKind::Unit),
        "diag" | "diagonal" => Ok(MassMatrixKind::Diagonal),
        "dense" | "full" => Ok(MassMatrixKind::Dense),
        other => Err(savvy::Error::new(format!(
            "invalid mass_matrix `{other}` (expected 'unit', 'diagonal', or 'dense')"
        ))),
    }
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

fn psis_loo_to_r(res: PsisLooResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(10, true)?;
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

    fn resolve_var_vec(&self, sexp: Sexp, arg_name: &str) -> savvy::Result<Vec<Var>> {
        match sexp.into_typed() {
            TypedSexp::String(sv) => {
                let items: Vec<&str> = sv.iter().collect();
                if items.len() == 1 {
                    if let Some(vec) = self.vec_vars.get(items[0]) {
                        return Ok(vec.clone());
                    }
                }
                let mut out = Vec::with_capacity(items.len());
                for name in items {
                    let v = self.vars.get(name).copied().ok_or_else(|| {
                        savvy::Error::new(format!(
                            "unknown Bayesian model variable `{name}` in `{arg_name}`"
                        ))
                    })?;
                    out.push(v);
                }
                Ok(out)
            }
            _ => Err(savvy::Error::new(format!(
                "`{arg_name}` must be a character vector of variable names"
            ))),
        }
    }

    fn register_vec(&mut self, name: &str, vars: &[Var]) {
        self.vec_vars.insert(name.to_owned(), vars.to_vec());
        for (idx, &v) in vars.iter().enumerate() {
            self.vars.insert(format!("{name}[{idx}]"), v);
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

    fn dirichlet(&mut self, name: &str, alpha: RealSexp) -> savvy::Result<Sexp> {
        let a_s = validate_finite_real_slice("alpha", alpha.as_slice())?;
        let h = self.builder.dirichlet(name, a_s).map_err(so_err)?;
        self.register_vec(name, h.vars());
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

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
            "exp" => self.builder.exp(va),
            "ln" | "log" => self.builder.ln(va),
            "sqrt" => self.builder.sqrt(va),
            "expit" | "inv_logit" => self.builder.expit(va),
            "logit" => self.builder.logit(va),
            other => {
                return Err(savvy::Error::new(format!(
                    "unsupported deterministic op `{other}` (expected 'add', 'sub', 'mul', 'div', 'exp', 'ln', 'sqrt', 'expit', or 'logit')"
                )));
            }
        };
        let det = self.builder.deterministic(name, expr);
        self.vars.insert(name.to_owned(), det);
        Ok(OwnedStringSexp::try_from_scalar(name)?.into())
    }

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
        let b_vars = self.resolve_var_vec(beta, "beta")?;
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

    fn observe_linear_bernoulli_logit(
        &mut self,
        name: &str,
        x: RealSexp,
        beta: Sexp,
        y: Sexp,
        intercept: Option<&str>,
    ) -> savvy::Result<()> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let b_vars = self.resolve_var_vec(beta, "beta")?;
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

    fn observe_linear_poisson_log(
        &mut self,
        name: &str,
        x: RealSexp,
        beta: Sexp,
        y: RealSexp,
        intercept: Option<&str>,
    ) -> savvy::Result<()> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let b_vars = self.resolve_var_vec(beta, "beta")?;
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
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        let cfg = NutsConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            target_accept: validate_scalar_f64(target_accept, "target_accept")?,
            max_treedepth: validate_positive_usize(max_treedepth, "max_treedepth")?,
            mass_matrix: parse_mass_matrix(mass_matrix)?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..NutsConfig::default()
        };
        let idata = sample_nuts(&compiled, &cfg).map_err(so_err)?;
        let extras_num = vec![("target_accept".to_owned(), vec![cfg.target_accept])];
        Ok(BayesIdataHandle {
            idata,
            method: "nuts".to_owned(),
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
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        let cfg = HmcConfig {
            n_chains: validate_positive_usize(n_chains, "n_chains")?,
            n_warmup: validate_nonneg_usize(n_warmup, "n_warmup")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            n_leapfrog: validate_positive_usize(n_leapfrog, "n_leapfrog")?,
            target_accept: validate_scalar_f64(target_accept, "target_accept")?,
            mass_matrix: parse_mass_matrix(mass_matrix)?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..HmcConfig::default()
        };
        let idata = sample_hmc(&compiled, &cfg).map_err(so_err)?;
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
        let res = fit_advi(&compiled, &cfg).map_err(so_err)?;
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

    fn fit_laplace(
        &self,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        let cfg = LaplaceConfig {
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..LaplaceConfig::default()
        };
        let res = fit_laplace(&compiled, &cfg).map_err(so_err)?;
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

    fn fit_pathfinder(
        &self,
        n_paths: i32,
        max_iter: i32,
        n_draws: i32,
        compute_log_lik: bool,
        seed: i32,
    ) -> savvy::Result<BayesIdataHandle> {
        let compiled = self.builder.compile().map_err(so_err)?;
        let cfg = PathfinderConfig {
            n_paths: validate_positive_usize(n_paths, "n_paths")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            n_draws: validate_positive_usize(n_draws, "n_draws")?,
            compute_log_lik,
            seed: validate_seed(seed)?,
            ..PathfinderConfig::default()
        };
        let res = fit_pathfinder(&compiled, &cfg).map_err(so_err)?;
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
        let res = sample_smc(&compiled, &cfg).map_err(so_err)?;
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
}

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
fn rs_bayes_psis_loo(log_lik: RealSexp) -> savvy::Result<Sexp> {
    let ll = extract_log_lik_3d(&log_lik)?;
    let res = psis_loo(&ll).map_err(so_err)?;
    psis_loo_to_r(res)
}

#[savvy]
fn rs_bayes_waic(log_lik: RealSexp) -> savvy::Result<Sexp> {
    let ll = extract_log_lik_3d(&log_lik)?;
    let res = waic(&ll).map_err(so_err)?;
    waic_to_r(res)
}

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
