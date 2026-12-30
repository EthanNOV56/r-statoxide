//! Probability distribution primitives, multivariate families, deterministic samplers,
//! and unconstrained parameter bijectors (`so-dist`) exposed to R via `savvy`.

use savvy::{
    savvy, ListSexp, NotAvailableValue, NullSexp, OwnedListSexp, OwnedRealSexp, RealSexp, Sexp,
    TypedSexp,
};
use so_core::{SoResult, SoRng};
use so_dist::{
    Bernoulli, Beta, BetaBinomial, BetaPrime, Bijector, Binomial, Categorical, Cauchy, Censored,
    ChiSquared, ContinuousDist, ConwayMaxwellPoisson, Dirichlet, DiscreteDist, DiscreteUniform,
    Exponential, FisherF, Gamma, GeneralizedError, GeneralizedExtremeValue, GeneralizedGamma,
    GeneralizedPareto, Geometric, Gompertz, Gumbel, HalfNormal, HansenSkewT, Hypergeometric,
    InverseGamma, InverseGaussian, InverseWishart, Laplace, LkjCorr, LogLogistic, LogNormal,
    Logistic, MatrixNormal, Mixture, Multinomial, MultivariateDist, MultivariateNormal,
    MultivariateStudentT, NegativeBinomial, NoncentralChiSquared, NoncentralF, NoncentralT, Normal,
    Pareto, Poisson, Rayleigh, Skellam, SkewNormal, StudentT, Truncated, TruncatedNormal, Uniform,
    VonMises, Weibull, Wishart, ZeroInflatedNegBin, ZeroInflatedPoisson, Zipf,
};
use so_linalg::Mat;

use crate::convert::{mat_to_r_matrix, so_err};
use crate::na_bridge::{
    is_r_na_int, is_r_na_logical, is_r_na_real, real_matrix_as_mat_ref, validate_finite_real_slice,
    validate_nonneg_usize, validate_positive_usize, validate_scalar_f64, validate_seed,
};

const MAX_SAFE_INT_F64: f64 = 9_007_199_254_740_992.0;

fn eval_dist_vec<F>(x: RealSexp, f: F) -> savvy::Result<Sexp>
where
    F: Fn(f64) -> f64,
{
    let slice = x.as_slice();
    let mut out = OwnedRealSexp::new(slice.len())?;
    for (i, &v) in slice.iter().enumerate() {
        if is_r_na_real(v) {
            out.set_na(i)?;
        } else if v.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, f(v))?;
        }
    }
    Ok(out.into())
}

fn eval_slice_preserving_na<F>(slice: &[f64], f: F) -> savvy::Result<OwnedRealSexp>
where
    F: Fn(f64) -> f64,
{
    let mut out = OwnedRealSexp::new(slice.len())?;
    for (i, &v) in slice.iter().enumerate() {
        if is_r_na_real(v) {
            out.set_na(i)?;
        } else if v.is_nan() {
            out.set_elt(i, f64::NAN)?;
        } else {
            out.set_elt(i, f(v))?;
        }
    }
    Ok(out)
}

fn opt_f64_to_sexp(v: Option<f64>) -> savvy::Result<Sexp> {
    match v {
        Some(x) => Ok(OwnedRealSexp::try_from_scalar(x)?.into()),
        None => Ok(NullSexp.into()),
    }
}

// ---------------------------------------------------------------------------
// ListSexp parameter extraction helpers
// ---------------------------------------------------------------------------

fn sexp_to_f64(sexp: Sexp, key: &str, allow_inf: bool) -> savvy::Result<f64> {
    let v = match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let s = r.as_slice();
            if s.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "parameter `{key}` must be a numeric scalar, got length {}",
                    s.len()
                )));
            }
            s[0]
        }
        TypedSexp::Integer(iv) => {
            let s = iv.as_slice();
            if s.len() != 1 || is_r_na_int(s[0]) {
                return Err(savvy::Error::new(format!(
                    "parameter `{key}` must be a non-NA numeric scalar"
                )));
            }
            f64::from(s[0])
        }
        _ => {
            return Err(savvy::Error::new(format!(
                "parameter `{key}` must be numeric"
            )));
        }
    };
    if is_r_na_real(v) || v.is_nan() || (!allow_inf && !v.is_finite()) {
        return Err(savvy::Error::new(format!(
            "parameter `{key}` must be a valid scalar, got {v}"
        )));
    }
    Ok(v)
}

fn has_key(params: &ListSexp, key: &str) -> bool {
    matches!(params.get(key), Some(s) if !s.is_null())
}

fn req_f64(params: &ListSexp, keys: &[&str], dist_name: &str) -> savvy::Result<f64> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                return sexp_to_f64(s, k, false);
            }
        }
    }
    Err(savvy::Error::new(format!(
        "distribution `{dist_name}` requires numeric parameter {}",
        keys.join(" or ")
    )))
}

fn req_f64_allow_inf(params: &ListSexp, keys: &[&str], dist_name: &str) -> savvy::Result<f64> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                return sexp_to_f64(s, k, true);
            }
        }
    }
    Err(savvy::Error::new(format!(
        "distribution `{dist_name}` requires numeric parameter {}",
        keys.join(" or ")
    )))
}

fn opt_f64(params: &ListSexp, keys: &[&str], default: f64) -> savvy::Result<f64> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                return sexp_to_f64(s, k, false);
            }
        }
    }
    Ok(default)
}

fn opt_bool(params: &ListSexp, key: &str, default: bool) -> savvy::Result<bool> {
    if let Some(s) = params.get(key) {
        if !s.is_null() {
            return match s.into_typed() {
                TypedSexp::Logical(lv) => {
                    let raw = lv.as_slice_raw();
                    if raw.len() != 1 || is_r_na_logical(raw[0]) {
                        return Err(savvy::Error::new(format!(
                            "parameter `{key}` must be a non-NA scalar logical"
                        )));
                    }
                    Ok(raw[0] != 0)
                }
                _ => Err(savvy::Error::new(format!(
                    "parameter `{key}` must be logical"
                ))),
            };
        }
    }
    Ok(default)
}

fn req_u64(params: &ListSexp, keys: &[&str], dist_name: &str) -> savvy::Result<u64> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                let v = sexp_to_f64(s, k, false)?;
                if v < 0.0 || v.fract() != 0.0 || v > MAX_SAFE_INT_F64 {
                    return Err(savvy::Error::new(format!(
                        "distribution `{dist_name}` parameter `{k}` must be a non-negative integer, got {v}"
                    )));
                }
                return Ok(v as u64);
            }
        }
    }
    Err(savvy::Error::new(format!(
        "distribution `{dist_name}` requires integer parameter {}",
        keys.join(" or ")
    )))
}

fn req_i64(params: &ListSexp, keys: &[&str], dist_name: &str) -> savvy::Result<i64> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                let v = sexp_to_f64(s, k, false)?;
                if v.fract() != 0.0 || v.abs() > MAX_SAFE_INT_F64 {
                    return Err(savvy::Error::new(format!(
                        "distribution `{dist_name}` parameter `{k}` must be an integer, got {v}"
                    )));
                }
                return Ok(v as i64);
            }
        }
    }
    Err(savvy::Error::new(format!(
        "distribution `{dist_name}` requires integer parameter {}",
        keys.join(" or ")
    )))
}

fn req_vec_f64(params: &ListSexp, keys: &[&str], dist_name: &str) -> savvy::Result<Vec<f64>> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                return match s.into_typed() {
                    TypedSexp::Real(r) => {
                        let sl = validate_finite_real_slice(k, r.as_slice())?;
                        Ok(sl.to_vec())
                    }
                    TypedSexp::Integer(iv) => {
                        let raw = iv.as_slice();
                        let mut out = Vec::with_capacity(raw.len());
                        for (idx, &v) in raw.iter().enumerate() {
                            if is_r_na_int(v) {
                                return Err(savvy::Error::new(format!(
                                    "parameter `{k}` contains NA_integer_ at 1-based index {}",
                                    idx + 1
                                )));
                            }
                            out.push(f64::from(v));
                        }
                        Ok(out)
                    }
                    _ => Err(savvy::Error::new(format!(
                        "parameter `{k}` must be a numeric vector"
                    ))),
                };
            }
        }
    }
    Err(savvy::Error::new(format!(
        "distribution `{dist_name}` requires numeric vector parameter {}",
        keys.join(" or ")
    )))
}

fn req_mat_f64(params: &ListSexp, keys: &[&str], dist_name: &str) -> savvy::Result<Mat<f64>> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                return match s.into_typed() {
                    TypedSexp::Real(r) => {
                        let mref = real_matrix_as_mat_ref(&r, k)?;
                        Ok(mref.to_owned_mat())
                    }
                    TypedSexp::Integer(iv) => {
                        let dim = iv.get_dim().ok_or_else(|| {
                            savvy::Error::new(format!("parameter `{k}` must be a 2D matrix"))
                        })?;
                        if dim.len() != 2 || dim[0] <= 0 || dim[1] <= 0 {
                            return Err(savvy::Error::new(format!(
                                "parameter `{k}` must be a non-empty 2D matrix"
                            )));
                        }
                        let nr = usize::try_from(dim[0]).unwrap_or(0);
                        let nc = usize::try_from(dim[1]).unwrap_or(0);
                        let raw = iv.as_slice();
                        let mut mat = Mat::<f64>::zeros(nr, nc);
                        for j in 0..nc {
                            for i in 0..nr {
                                let v = raw[j * nr + i];
                                if is_r_na_int(v) {
                                    return Err(savvy::Error::new(format!(
                                        "parameter `{k}` contains NA_integer_"
                                    )));
                                }
                                mat[(i, j)] = f64::from(v);
                            }
                        }
                        Ok(mat)
                    }
                    _ => Err(savvy::Error::new(format!(
                        "parameter `{k}` must be a 2D numeric matrix"
                    ))),
                };
            }
        }
    }
    Err(savvy::Error::new(format!(
        "distribution `{dist_name}` requires 2D matrix parameter {}",
        keys.join(" or ")
    )))
}

// ---------------------------------------------------------------------------
// Distribution Builders (All 33 Continuous + 3 Combinators, 14 Discrete, 8 Multivariate, 9 Bijectors)
// ---------------------------------------------------------------------------

struct DynContinuousDist(Box<dyn ContinuousDist>);

impl ContinuousDist for DynContinuousDist {
    fn pdf(&self, x: f64) -> f64 {
        self.0.pdf(x)
    }

    fn log_pdf(&self, x: f64) -> f64 {
        self.0.log_pdf(x)
    }

    fn cdf(&self, x: f64) -> f64 {
        self.0.cdf(x)
    }

    fn sf(&self, x: f64) -> f64 {
        self.0.sf(x)
    }

    fn log_cdf(&self, x: f64) -> f64 {
        self.0.log_cdf(x)
    }

    fn log_sf(&self, x: f64) -> f64 {
        self.0.log_sf(x)
    }

    fn ppf(&self, p: f64) -> f64 {
        self.0.ppf(p)
    }

    fn isf(&self, q: f64) -> f64 {
        self.0.isf(q)
    }

    fn mean(&self) -> Option<f64> {
        self.0.mean()
    }

    fn variance(&self) -> Option<f64> {
        self.0.variance()
    }

    fn skewness(&self) -> Option<f64> {
        self.0.skewness()
    }

    fn excess_kurtosis(&self) -> Option<f64> {
        self.0.excess_kurtosis()
    }

    fn entropy(&self) -> f64 {
        self.0.entropy()
    }

    fn support(&self) -> (f64, f64) {
        self.0.support()
    }

    fn sample(&self, rng: &mut SoRng) -> f64 {
        self.0.sample(rng)
    }

    fn sample_vec(&self, rng: &mut SoRng, n: usize) -> Vec<f64> {
        self.0.sample_vec(rng, n)
    }
}

fn sexp_to_string(sexp: Sexp, key: &str) -> savvy::Result<String> {
    match sexp.into_typed() {
        TypedSexp::String(st) => {
            if st.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "parameter `{key}` must be a length-1 character string, got length {}",
                    st.len()
                )));
            }
            let val = st.iter().next().unwrap_or("");
            if val.is_na() {
                return Err(savvy::Error::new(format!(
                    "parameter `{key}` must not be NA_character_"
                )));
            }
            Ok(val.to_owned())
        }
        _ => Err(savvy::Error::new(format!(
            "parameter `{key}` must be a character string"
        ))),
    }
}

fn opt_f64_allow_inf(params: &ListSexp, keys: &[&str], default: f64) -> savvy::Result<f64> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                return sexp_to_f64(s, k, true);
            }
        }
    }
    Ok(default)
}

fn opt_f64_nullable(params: &ListSexp, keys: &[&str]) -> savvy::Result<Option<f64>> {
    for &k in keys {
        if let Some(s) = params.get(k) {
            if !s.is_null() {
                return Ok(Some(sexp_to_f64(s, k, false)?));
            }
        }
    }
    Ok(None)
}

fn validate_bound_allow_inf(v: f64, name: &str) -> savvy::Result<f64> {
    if is_r_na_real(v) || v.is_nan() {
        return Err(savvy::Error::new(format!(
            "`{name}` must be finite or +/-Inf (found NA/NaN)"
        )));
    }
    Ok(v)
}

fn parse_mixture_components(components: &ListSexp) -> savvy::Result<Vec<DynContinuousDist>> {
    let mut out = Vec::with_capacity(components.len());
    for (idx, (_, elem)) in components.iter().enumerate() {
        let comp_list = match elem.into_typed() {
            TypedSexp::List(l) => l,
            _ => {
                return Err(savvy::Error::new(format!(
                    "mixture component {} must be a list(name = ..., params = list(...)) or 2-element list",
                    idx + 1
                )));
            }
        };
        let (comp_name, comp_params) = if let Some(name_sexp) = comp_list.get("name") {
            let cname = sexp_to_string(name_sexp, "component$name")?;
            let params_list = match comp_list.get("params") {
                Some(ps) if !ps.is_null() => match ps.into_typed() {
                    TypedSexp::List(l) => l,
                    _ => {
                        return Err(savvy::Error::new(format!(
                            "mixture component {} `params` must be a named list",
                            idx + 1
                        )));
                    }
                },
                _ => {
                    return Err(savvy::Error::new(format!(
                        "mixture component {} requires a `params` list (pass list() for defaults)",
                        idx + 1
                    )));
                }
            };
            (cname, params_list)
        } else if comp_list.len() == 2 {
            let s0 = comp_list.get_by_index(0).ok_or_else(|| {
                savvy::Error::new(format!(
                    "mixture component {} missing distribution name",
                    idx + 1
                ))
            })?;
            let s1 = comp_list.get_by_index(1).ok_or_else(|| {
                savvy::Error::new(format!(
                    "mixture component {} missing parameter list",
                    idx + 1
                ))
            })?;
            let cname = sexp_to_string(s0, "component[[1]]")?;
            let params_list = match s1.into_typed() {
                TypedSexp::List(l) => l,
                _ => {
                    return Err(savvy::Error::new(format!(
                        "mixture component {} second element must be a named parameter list",
                        idx + 1
                    )));
                }
            };
            (cname, params_list)
        } else {
            return Err(savvy::Error::new(format!(
                "mixture component {} must be list(name = ..., params = list(...)) or list(name, params)",
                idx + 1
            )));
        };
        out.push(DynContinuousDist(build_continuous(
            &comp_name,
            &comp_params,
        )?));
    }
    Ok(out)
}

fn build_continuous(name: &str, params: &ListSexp) -> savvy::Result<Box<dyn ContinuousDist>> {
    let key = name.to_ascii_lowercase();
    let dist: Box<dyn ContinuousDist> = match key.as_str() {
        "normal" | "norm" => Box::new(
            Normal::new(
                opt_f64(params, &["mu", "mean", "loc"], 0.0)?,
                opt_f64(params, &["sigma", "sd", "scale"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "lognormal" | "log_normal" | "lnorm" => Box::new(
            LogNormal::new(
                opt_f64(params, &["mu", "meanlog", "loc"], 0.0)?,
                opt_f64(params, &["sigma", "sdlog", "scale"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "half_normal" | "halfnormal" | "halfnorm" => {
            Box::new(HalfNormal::new(opt_f64(params, &["sigma", "scale"], 1.0)?).map_err(so_err)?)
        }
        "truncated_normal" | "truncnorm" => Box::new(
            TruncatedNormal::new(
                opt_f64(params, &["mu", "mean", "loc"], 0.0)?,
                opt_f64(params, &["sigma", "sd", "scale"], 1.0)?,
                req_f64_allow_inf(params, &["low", "a"], name)?,
                req_f64_allow_inf(params, &["high", "b"], name)?,
            )
            .map_err(so_err)?,
        ),
        "student_t" | "t" => {
            let df = req_f64(params, &["df", "nu"], name)?;
            if has_key(params, "loc") || has_key(params, "scale") {
                Box::new(
                    StudentT::with_loc_scale(
                        df,
                        opt_f64(params, &["loc"], 0.0)?,
                        opt_f64(params, &["scale"], 1.0)?,
                    )
                    .map_err(so_err)?,
                )
            } else {
                Box::new(StudentT::new(df).map_err(so_err)?)
            }
        }
        "noncentral_t" | "nct" => Box::new(
            NoncentralT::new(
                req_f64(params, &["df", "nu"], name)?,
                req_f64(params, &["nc", "ncp"], name)?,
            )
            .map_err(so_err)?,
        ),
        "cauchy" => Box::new(
            Cauchy::new(
                opt_f64(params, &["loc", "location", "x0"], 0.0)?,
                opt_f64(params, &["scale", "gamma"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "laplace" => Box::new(
            Laplace::new(
                opt_f64(params, &["loc", "mu"], 0.0)?,
                opt_f64(params, &["scale", "b"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "logistic" => Box::new(
            Logistic::new(
                opt_f64(params, &["loc", "location", "mu"], 0.0)?,
                opt_f64(params, &["scale", "s"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "uniform" | "unif" => Box::new(
            Uniform::new(
                opt_f64(params, &["low", "min", "a"], 0.0)?,
                opt_f64(params, &["high", "max", "b"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "exponential" | "exp" => {
            if has_key(params, "scale") && !has_key(params, "rate") {
                Box::new(
                    Exponential::from_scale(req_f64(params, &["scale"], name)?).map_err(so_err)?,
                )
            } else {
                Box::new(
                    Exponential::new(opt_f64(params, &["rate", "lam", "lambda"], 1.0)?)
                        .map_err(so_err)?,
                )
            }
        }
        "gamma" => {
            let shape = req_f64(params, &["shape", "a", "alpha"], name)?;
            if has_key(params, "scale") && !has_key(params, "rate") {
                Box::new(
                    Gamma::from_shape_scale(shape, req_f64(params, &["scale"], name)?)
                        .map_err(so_err)?,
                )
            } else {
                Box::new(
                    Gamma::new(shape, opt_f64(params, &["rate", "beta"], 1.0)?).map_err(so_err)?,
                )
            }
        }
        "invgamma" | "inv_gamma" | "inverse_gamma" => Box::new(
            InverseGamma::new(
                req_f64(params, &["shape", "a", "alpha"], name)?,
                opt_f64(params, &["scale", "beta"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "chi2" | "chisq" | "chi_squared" => {
            Box::new(ChiSquared::new(req_f64(params, &["df"], name)?).map_err(so_err)?)
        }
        "noncentral_chi2" | "noncentral_chisq" | "nchisq" => Box::new(
            NoncentralChiSquared::new(
                req_f64(params, &["df"], name)?,
                req_f64(params, &["nc", "ncp"], name)?,
            )
            .map_err(so_err)?,
        ),
        "f" | "fisher_f" => Box::new(
            FisherF::new(
                req_f64(params, &["df1", "dfn"], name)?,
                req_f64(params, &["df2", "dfd"], name)?,
            )
            .map_err(so_err)?,
        ),
        "noncentral_f" | "ncf" => Box::new(
            NoncentralF::new(
                req_f64(params, &["df1", "dfn"], name)?,
                req_f64(params, &["df2", "dfd"], name)?,
                req_f64(params, &["nc", "ncp"], name)?,
            )
            .map_err(so_err)?,
        ),
        "beta" => Box::new(
            Beta::new(
                req_f64(params, &["alpha", "shape1", "a"], name)?,
                req_f64(params, &["beta", "shape2", "b"], name)?,
            )
            .map_err(so_err)?,
        ),
        "beta_prime" | "betaprime" => Box::new(
            BetaPrime::new(
                req_f64(params, &["alpha", "a"], name)?,
                req_f64(params, &["beta", "b"], name)?,
            )
            .map_err(so_err)?,
        ),
        "skewnorm" | "skew_normal" => Box::new(
            SkewNormal::new(
                opt_f64(params, &["loc", "xi"], 0.0)?,
                opt_f64(params, &["scale", "omega"], 1.0)?,
                req_f64(params, &["alpha", "a"], name)?,
            )
            .map_err(so_err)?,
        ),
        "hansen_skew_t" => Box::new(
            HansenSkewT::new(
                req_f64(params, &["nu", "df"], name)?,
                req_f64(params, &["lambda", "lam"], name)?,
            )
            .map_err(so_err)?,
        ),
        "ged" | "generalized_error" => {
            let beta = req_f64(params, &["beta", "shape"], name)?;
            if opt_bool(params, "unit_variance", false)? {
                Box::new(GeneralizedError::unit_variance(beta).map_err(so_err)?)
            } else {
                Box::new(
                    GeneralizedError::new(
                        opt_f64(params, &["loc", "mu"], 0.0)?,
                        opt_f64(params, &["scale", "sigma"], 1.0)?,
                        beta,
                    )
                    .map_err(so_err)?,
                )
            }
        }
        "weibull" => Box::new(
            Weibull::new(
                req_f64(params, &["shape", "c", "k"], name)?,
                opt_f64(params, &["scale", "lam", "lambda"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "loglogistic" | "log_logistic" => Box::new(
            LogLogistic::new(
                req_f64(params, &["shape", "c", "beta"], name)?,
                opt_f64(params, &["scale", "alpha"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "invgauss" | "inv_gauss" | "inverse_gaussian" => Box::new(
            InverseGaussian::new(
                req_f64(params, &["mu"], name)?,
                req_f64(params, &["lambda", "lam", "shape"], name)?,
            )
            .map_err(so_err)?,
        ),
        "gompertz" => Box::new(
            Gompertz::new(
                req_f64(params, &["shape", "c", "eta"], name)?,
                opt_f64(params, &["scale", "b"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "generalized_gamma" | "gengamma" => {
            if has_key(params, "a") && has_key(params, "c") {
                Box::new(
                    GeneralizedGamma::from_scipy(
                        req_f64(params, &["a"], name)?,
                        req_f64(params, &["c"], name)?,
                        opt_f64(params, &["scale"], 1.0)?,
                    )
                    .map_err(so_err)?,
                )
            } else {
                Box::new(
                    GeneralizedGamma::new(
                        opt_f64(params, &["scale"], 1.0)?,
                        req_f64(params, &["d"], name)?,
                        req_f64(params, &["p"], name)?,
                    )
                    .map_err(so_err)?,
                )
            }
        }
        "rayleigh" => {
            Box::new(Rayleigh::new(opt_f64(params, &["scale", "sigma"], 1.0)?).map_err(so_err)?)
        }
        "gumbel" => Box::new(
            Gumbel::new(
                opt_f64(params, &["loc", "mu"], 0.0)?,
                opt_f64(params, &["scale", "beta"], 1.0)?,
            )
            .map_err(so_err)?,
        ),
        "gev" | "generalized_extreme_value" => Box::new(
            GeneralizedExtremeValue::new(
                opt_f64(params, &["loc", "mu"], 0.0)?,
                opt_f64(params, &["scale", "sigma"], 1.0)?,
                req_f64(params, &["shape", "xi", "c"], name)?,
            )
            .map_err(so_err)?,
        ),
        "gpd" | "generalized_pareto" => Box::new(
            GeneralizedPareto::new(
                opt_f64(params, &["loc", "mu"], 0.0)?,
                opt_f64(params, &["scale", "sigma"], 1.0)?,
                req_f64(params, &["shape", "xi", "c"], name)?,
            )
            .map_err(so_err)?,
        ),
        "pareto" => Box::new(
            Pareto::new(
                opt_f64(params, &["scale", "xm"], 1.0)?,
                req_f64(params, &["shape", "alpha", "b"], name)?,
            )
            .map_err(so_err)?,
        ),
        "vonmises" | "von_mises" => Box::new(
            VonMises::new(
                opt_f64(params, &["mu", "loc"], 0.0)?,
                req_f64(params, &["kappa"], name)?,
            )
            .map_err(so_err)?,
        ),
        "truncated" => {
            let base_name_sexp = params.get("base_name").ok_or_else(|| {
                savvy::Error::new("distribution `truncated` requires `base_name`")
            })?;
            let base_name = sexp_to_string(base_name_sexp, "base_name")?;
            let base_params_sexp = params.get("base_params").ok_or_else(|| {
                savvy::Error::new("distribution `truncated` requires `base_params`")
            })?;
            let base_params = match base_params_sexp.into_typed() {
                TypedSexp::List(l) => l,
                _ => {
                    return Err(savvy::Error::new(
                        "distribution `truncated` requires `base_params` to be a list",
                    ));
                }
            };
            let inner = DynContinuousDist(build_continuous(&base_name, &base_params)?);
            let lo = opt_f64_allow_inf(params, &["lo", "low", "a"], f64::NEG_INFINITY)?;
            let hi = opt_f64_allow_inf(params, &["hi", "high", "b"], f64::INFINITY)?;
            Box::new(Truncated::new(inner, lo, hi).map_err(so_err)?)
        }
        "censored" => {
            let base_name_sexp = params
                .get("base_name")
                .ok_or_else(|| savvy::Error::new("distribution `censored` requires `base_name`"))?;
            let base_name = sexp_to_string(base_name_sexp, "base_name")?;
            let base_params_sexp = params.get("base_params").ok_or_else(|| {
                savvy::Error::new("distribution `censored` requires `base_params`")
            })?;
            let base_params = match base_params_sexp.into_typed() {
                TypedSexp::List(l) => l,
                _ => {
                    return Err(savvy::Error::new(
                        "distribution `censored` requires `base_params` to be a list",
                    ));
                }
            };
            let inner = DynContinuousDist(build_continuous(&base_name, &base_params)?);
            let lo = opt_f64_nullable(params, &["lo", "low", "a"])?;
            let hi = opt_f64_nullable(params, &["hi", "high", "b"])?;
            Box::new(Censored::new(inner, lo, hi).map_err(so_err)?)
        }
        "mixture" => {
            let comps_sexp = params
                .get("components")
                .ok_or_else(|| savvy::Error::new("distribution `mixture` requires `components`"))?;
            let comps_list = match comps_sexp.into_typed() {
                TypedSexp::List(l) => l,
                _ => {
                    return Err(savvy::Error::new(
                        "distribution `mixture` requires `components` to be a list",
                    ));
                }
            };
            let comps = parse_mixture_components(&comps_list)?;
            let weights = req_vec_f64(params, &["weights"], name)?;
            Box::new(Mixture::new(comps, weights).map_err(so_err)?)
        }
        other => {
            return Err(savvy::Error::new(format!(
                "unknown continuous distribution `{other}`"
            )));
        }
    };
    Ok(dist)
}

fn build_discrete(name: &str, params: &ListSexp) -> savvy::Result<Box<dyn DiscreteDist>> {
    let key = name.to_ascii_lowercase();
    let dist: Box<dyn DiscreteDist> = match key.as_str() {
        "bernoulli" => Box::new(Bernoulli::new(req_f64(params, &["p"], name)?).map_err(so_err)?),
        "binomial" | "binom" => Box::new(
            Binomial::new(
                req_u64(params, &["n", "size"], name)?,
                req_f64(params, &["p", "prob"], name)?,
            )
            .map_err(so_err)?,
        ),
        "betabinom" | "beta_binomial" => Box::new(
            BetaBinomial::new(
                req_u64(params, &["n", "size"], name)?,
                req_f64(params, &["alpha", "a"], name)?,
                req_f64(params, &["beta", "b"], name)?,
            )
            .map_err(so_err)?,
        ),
        "poisson" | "pois" => Box::new(
            Poisson::new(req_f64(params, &["lambda", "lam", "mu"], name)?).map_err(so_err)?,
        ),
        "negbin" | "nbinom" | "negative_binomial" => {
            if has_key(params, "mu") && has_key(params, "alpha") {
                Box::new(
                    NegativeBinomial::from_mean_dispersion(
                        req_f64(params, &["mu"], name)?,
                        req_f64(params, &["alpha"], name)?,
                    )
                    .map_err(so_err)?,
                )
            } else {
                Box::new(
                    NegativeBinomial::new(
                        req_f64(params, &["r", "size", "n"], name)?,
                        req_f64(params, &["p", "prob"], name)?,
                    )
                    .map_err(so_err)?,
                )
            }
        }
        "zip" | "zero_inflated_poisson" => Box::new(
            ZeroInflatedPoisson::new(
                req_f64(params, &["pi", "p_zero"], name)?,
                req_f64(params, &["lambda", "lam", "mu"], name)?,
            )
            .map_err(so_err)?,
        ),
        "zinb" | "zero_inflated_negbin" => {
            let pi = req_f64(params, &["pi", "p_zero"], name)?;
            if has_key(params, "mu") && has_key(params, "alpha") {
                Box::new(
                    ZeroInflatedNegBin::from_mean_dispersion(
                        pi,
                        req_f64(params, &["mu"], name)?,
                        req_f64(params, &["alpha"], name)?,
                    )
                    .map_err(so_err)?,
                )
            } else {
                Box::new(
                    ZeroInflatedNegBin::new(
                        pi,
                        req_f64(params, &["r", "size", "n"], name)?,
                        req_f64(params, &["p", "prob"], name)?,
                    )
                    .map_err(so_err)?,
                )
            }
        }
        "geometric" | "geom" => {
            Box::new(Geometric::new(req_f64(params, &["p", "prob"], name)?).map_err(so_err)?)
        }
        "hypergeom" | "hypergeometric" | "hyper" => Box::new(
            Hypergeometric::new(
                req_u64(params, &["population", "M", "total"], name)?,
                req_u64(params, &["successes", "K", "n"], name)?,
                req_u64(params, &["draws", "N"], name)?,
            )
            .map_err(so_err)?,
        ),
        "discrete_uniform" | "dunif" => Box::new(
            DiscreteUniform::new(
                req_i64(params, &["low", "min"], name)?,
                req_i64(params, &["high", "max"], name)?,
            )
            .map_err(so_err)?,
        ),
        "categorical" => {
            Box::new(Categorical::new(req_vec_f64(params, &["probs", "p"], name)?).map_err(so_err)?)
        }
        "skellam" => Box::new(
            Skellam::new(
                req_f64(params, &["mu1"], name)?,
                req_f64(params, &["mu2"], name)?,
            )
            .map_err(so_err)?,
        ),
        "zipf" => Box::new(Zipf::new(req_f64(params, &["a", "s"], name)?).map_err(so_err)?),
        "cmp" | "conway_maxwell_poisson" => Box::new(
            ConwayMaxwellPoisson::new(
                req_f64(params, &["lambda", "lam"], name)?,
                req_f64(params, &["nu"], name)?,
            )
            .map_err(so_err)?,
        ),
        other => {
            return Err(savvy::Error::new(format!(
                "unknown discrete distribution `{other}`"
            )));
        }
    };
    Ok(dist)
}

fn build_mvn(params: &ListSexp, name: &str) -> savvy::Result<MultivariateNormal> {
    let mean = req_vec_f64(params, &["mean", "mu", "loc"], name)?;
    if has_key(params, "precision") {
        let prec = req_mat_f64(params, &["precision"], name)?;
        MultivariateNormal::from_precision(mean, prec.as_ref()).map_err(so_err)
    } else {
        let cov = req_mat_f64(params, &["cov", "sigma"], name)?;
        MultivariateNormal::new(mean, cov.as_ref()).map_err(so_err)
    }
}

fn build_mvt(params: &ListSexp, name: &str) -> savvy::Result<MultivariateStudentT> {
    let loc = req_vec_f64(params, &["loc", "mean", "mu"], name)?;
    let scale = req_mat_f64(params, &["scale", "cov", "sigma"], name)?;
    let df = req_f64(params, &["df", "nu"], name)?;
    MultivariateStudentT::new(loc, scale.as_ref(), df).map_err(so_err)
}

fn build_dirichlet(params: &ListSexp, name: &str) -> savvy::Result<Dirichlet> {
    let alpha = req_vec_f64(params, &["alpha"], name)?;
    Dirichlet::new(alpha).map_err(so_err)
}

fn build_multinomial(params: &ListSexp, name: &str) -> savvy::Result<Multinomial> {
    let n = req_u64(params, &["n", "size"], name)?;
    let probs = req_vec_f64(params, &["probs", "p", "prob"], name)?;
    Multinomial::new(n, probs).map_err(so_err)
}

fn build_wishart(params: &ListSexp, name: &str) -> savvy::Result<Wishart> {
    let df = req_f64(params, &["df", "nu"], name)?;
    let scale = req_mat_f64(params, &["scale", "V", "Sigma"], name)?;
    Wishart::new(df, scale.as_ref()).map_err(so_err)
}

fn build_invwishart(params: &ListSexp, name: &str) -> savvy::Result<InverseWishart> {
    let df = req_f64(params, &["df", "nu"], name)?;
    let scale = req_mat_f64(params, &["scale", "psi", "Psi"], name)?;
    InverseWishart::new(df, scale.as_ref()).map_err(so_err)
}

fn build_lkj(params: &ListSexp, name: &str) -> savvy::Result<LkjCorr> {
    let dim_u64 = req_u64(params, &["dim", "n", "d"], name)?;
    let dim = usize::try_from(dim_u64).map_err(|_| savvy::Error::new("LKJ dim exceeds usize"))?;
    let eta = req_f64(params, &["eta"], name)?;
    LkjCorr::new(dim, eta).map_err(so_err)
}

fn build_matrix_normal(params: &ListSexp, name: &str) -> savvy::Result<MatrixNormal> {
    let mean_m = req_mat_f64(params, &["mean", "M"], name)?;
    let row_cov = req_mat_f64(params, &["row_cov", "U"], name)?;
    let col_cov = req_mat_f64(params, &["col_cov", "V"], name)?;
    MatrixNormal::new(mean_m.as_ref(), row_cov.as_ref(), col_cov.as_ref()).map_err(so_err)
}

fn build_bijector(
    kind: &str,
    low: Option<f64>,
    high: Option<f64>,
    dim: Option<i32>,
) -> savvy::Result<Bijector> {
    match kind.to_ascii_lowercase().as_str() {
        "identity" => Ok(Bijector::Identity),
        "exp" => Ok(Bijector::Exp),
        "lower_bound" => {
            let a = low.ok_or_else(|| {
                savvy::Error::new("bijector `lower_bound` requires `low` parameter")
            })?;
            let av = validate_scalar_f64(a, "low")?;
            Bijector::lower_bound(av).map_err(so_err)
        }
        "upper_bound" => {
            let b = high.ok_or_else(|| {
                savvy::Error::new("bijector `upper_bound` requires `high` parameter")
            })?;
            let bv = validate_scalar_f64(b, "high")?;
            Bijector::upper_bound(bv).map_err(so_err)
        }
        "interval" => {
            let a = low
                .ok_or_else(|| savvy::Error::new("bijector `interval` requires `low` parameter"))?;
            let b = high.ok_or_else(|| {
                savvy::Error::new("bijector `interval` requires `high` parameter")
            })?;
            let av = validate_scalar_f64(a, "low")?;
            let bv = validate_scalar_f64(b, "high")?;
            Bijector::interval(av, bv).map_err(so_err)
        }
        "simplex" => Ok(Bijector::Simplex),
        "ordered" => Ok(Bijector::Ordered),
        "cholesky_corr" => {
            let d = dim.ok_or_else(|| {
                savvy::Error::new("bijector `cholesky_corr` requires `dim` parameter")
            })?;
            let du = validate_positive_usize(d, "dim")?;
            Bijector::cholesky_corr(du).map_err(so_err)
        }
        "lower_cholesky_pos_diag" => {
            let d = dim.ok_or_else(|| {
                savvy::Error::new("bijector `lower_cholesky_pos_diag` requires `dim` parameter")
            })?;
            let du = validate_positive_usize(d, "dim")?;
            Bijector::lower_cholesky_pos_diag(du).map_err(so_err)
        }
        other => Err(savvy::Error::new(format!(
            "unknown bijector `{other}` (expected 'identity', 'exp', 'lower_bound', 'upper_bound', \
             'interval', 'simplex', 'ordered', 'cholesky_corr', or 'lower_cholesky_pos_diag')"
        ))),
    }
}

fn eval_vector_mv<D: MultivariateDist>(dist: &D, x: RealSexp) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(5, true)?;
    if x.get_dim().is_some() {
        let m = real_matrix_as_mat_ref(&x, "x")?;
        let n = m.nrows();
        let d = m.ncols();
        let mut lps = Vec::with_capacity(n);
        let mut ps = Vec::with_capacity(n);
        let mut row = vec![0.0_f64; d];
        for i in 0..n {
            for (j, slot) in row.iter_mut().enumerate() {
                *slot = m[(i, j)];
            }
            let lp = dist.log_pdf(&row).map_err(so_err)?;
            lps.push(lp);
            ps.push(if lp == f64::NEG_INFINITY {
                0.0
            } else {
                lp.exp()
            });
        }
        out.set_name_and_value(0, "log_pdf", OwnedRealSexp::try_from_slice(&lps)?)?;
        out.set_name_and_value(1, "pdf", OwnedRealSexp::try_from_slice(&ps)?)?;
    } else {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let lp = dist.log_pdf(xs).map_err(so_err)?;
        let p = if lp == f64::NEG_INFINITY {
            0.0
        } else {
            lp.exp()
        };
        out.set_name_and_value(0, "log_pdf", OwnedRealSexp::try_from_scalar(lp)?)?;
        out.set_name_and_value(1, "pdf", OwnedRealSexp::try_from_scalar(p)?)?;
    }
    out.set_name_and_value(2, "mean", OwnedRealSexp::try_from_slice(dist.mean())?)?;
    match dist.cov().map_err(so_err)? {
        Some(c) => out.set_name_and_value(3, "cov", mat_to_r_matrix(c.as_ref(), None, None)?)?,
        None => out.set_name_and_value(3, "cov", NullSexp)?,
    }
    out.set_name_and_value(
        4,
        "entropy",
        OwnedRealSexp::try_from_scalar(dist.entropy())?,
    )?;
    Ok(out.into())
}

fn sample_vector_mv<D: MultivariateDist>(
    dist: &D,
    n_samples: usize,
    seed: u64,
) -> savvy::Result<Sexp> {
    let d = dist.dim();
    let mut rng = SoRng::seed(seed);
    let mut mat = Mat::<f64>::zeros(n_samples, d);
    for i in 0..n_samples {
        let draw = dist.sample(&mut rng).map_err(so_err)?;
        for j in 0..d {
            mat[(i, j)] = draw[j];
        }
    }
    mat_to_r_matrix(mat.as_ref(), None, None)
}

fn sample_matrix_mv<F>(
    nrows: usize,
    ncols: usize,
    n_samples: usize,
    seed: u64,
    draw: F,
) -> savvy::Result<Sexp>
where
    F: Fn(&mut SoRng) -> SoResult<Mat<f64>>,
{
    let mut rng = SoRng::seed(seed);
    let mut out = OwnedRealSexp::new(nrows * ncols * n_samples)?;
    {
        let buf = out.as_mut_slice();
        let stride = nrows * ncols;
        for k in 0..n_samples {
            let m = draw(&mut rng).map_err(so_err)?;
            let base = k * stride;
            for j in 0..ncols {
                for i in 0..nrows {
                    buf[base + j * nrows + i] = m[(i, j)];
                }
            }
        }
    }
    out.set_dim(&[nrows, ncols, n_samples])?;
    Ok(out.into())
}

// ---------------------------------------------------------------------------
// Existing Phase-0 Entrypoints (signatures preserved verbatim)
// ---------------------------------------------------------------------------

#[savvy]
fn rs_dist_norm_pdf(x: RealSexp, mean: f64, sd: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = Normal::new(mean, sd).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_norm_cdf(q: RealSexp, mean: f64, sd: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = Normal::new(mean, sd).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_norm_ppf(p: RealSexp, mean: f64, sd: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = Normal::new(mean, sd).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}

#[savvy]
fn rs_dist_t_pdf(x: RealSexp, df: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = StudentT::new(df).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_t_cdf(q: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = StudentT::new(df).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_t_ppf(p: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = StudentT::new(df).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}

#[savvy]
fn rs_dist_chisq_pdf(x: RealSexp, df: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = ChiSquared::new(df).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_chisq_cdf(q: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = ChiSquared::new(df).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_chisq_ppf(p: RealSexp, df: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = ChiSquared::new(df).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}

#[savvy]
fn rs_dist_f_pdf(x: RealSexp, df1: f64, df2: f64, log_p: bool) -> savvy::Result<Sexp> {
    let d = FisherF::new(df1, df2).map_err(so_err)?;
    eval_dist_vec(x, |v| if log_p { d.log_pdf(v) } else { d.pdf(v) })
}

#[savvy]
fn rs_dist_f_cdf(q: RealSexp, df1: f64, df2: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = FisherF::new(df1, df2).map_err(so_err)?;
    eval_dist_vec(q, |v| if lower_tail { d.cdf(v) } else { d.sf(v) })
}

#[savvy]
fn rs_dist_f_ppf(p: RealSexp, df1: f64, df2: f64, lower_tail: bool) -> savvy::Result<Sexp> {
    let d = FisherF::new(df1, df2).map_err(so_err)?;
    eval_dist_vec(p, |v| if lower_tail { d.ppf(v) } else { d.isf(v) })
}

// ---------------------------------------------------------------------------
// Unified Continuous, Discrete, Multivariate & Bijector Entrypoints
// ---------------------------------------------------------------------------

fn eval_continuous_to_r(
    dist: &dyn ContinuousDist,
    x: RealSexp,
    probs: Option<RealSexp>,
    extra_log_normalizer: Option<f64>,
) -> savvy::Result<Sexp> {
    let xs = x.as_slice();
    let ps_slice: &[f64] = match &probs {
        Some(p) => p.as_slice(),
        None => &[],
    };

    let pdf = eval_slice_preserving_na(xs, |v| dist.pdf(v))?;
    let log_pdf = eval_slice_preserving_na(xs, |v| dist.log_pdf(v))?;
    let cdf = eval_slice_preserving_na(xs, |v| dist.cdf(v))?;
    let sf = eval_slice_preserving_na(xs, |v| dist.sf(v))?;
    let log_cdf = eval_slice_preserving_na(xs, |v| dist.log_cdf(v))?;
    let log_sf = eval_slice_preserving_na(xs, |v| dist.log_sf(v))?;
    let ppf = eval_slice_preserving_na(ps_slice, |p| dist.ppf(p))?;
    let isf = eval_slice_preserving_na(ps_slice, |q| dist.isf(q))?;
    let (sup_lo, sup_hi) = dist.support();

    let n_fields = if extra_log_normalizer.is_some() {
        15
    } else {
        14
    };
    let mut out = OwnedListSexp::new(n_fields, true)?;
    out.set_name_and_value(0, "pdf", pdf)?;
    out.set_name_and_value(1, "log_pdf", log_pdf)?;
    out.set_name_and_value(2, "cdf", cdf)?;
    out.set_name_and_value(3, "sf", sf)?;
    out.set_name_and_value(4, "log_cdf", log_cdf)?;
    out.set_name_and_value(5, "log_sf", log_sf)?;
    out.set_name_and_value(6, "ppf", ppf)?;
    out.set_name_and_value(7, "isf", isf)?;
    out.set_name_and_value(8, "mean", opt_f64_to_sexp(dist.mean())?)?;
    out.set_name_and_value(9, "variance", opt_f64_to_sexp(dist.variance())?)?;
    out.set_name_and_value(10, "skewness", opt_f64_to_sexp(dist.skewness())?)?;
    out.set_name_and_value(
        11,
        "excess_kurtosis",
        opt_f64_to_sexp(dist.excess_kurtosis())?,
    )?;
    out.set_name_and_value(
        12,
        "entropy",
        OwnedRealSexp::try_from_scalar(dist.entropy())?,
    )?;
    out.set_name_and_value(
        13,
        "support",
        OwnedRealSexp::try_from_slice([sup_lo, sup_hi])?,
    )?;
    if let Some(ln_z) = extra_log_normalizer {
        out.set_name_and_value(14, "log_normalizer", OwnedRealSexp::try_from_scalar(ln_z)?)?;
    }
    Ok(out.into())
}

#[savvy]
fn rs_dist_eval_continuous(
    name: &str,
    params: ListSexp,
    x: RealSexp,
    probs: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let dist = build_continuous(name, &params)?;
    eval_continuous_to_r(dist.as_ref(), x, probs, None)
}

#[savvy]
fn rs_dist_sample_continuous(
    name: &str,
    params: ListSexp,
    n: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let dist = build_continuous(name, &params)?;
    let n_u = validate_nonneg_usize(n, "n")?;
    let seed_u = validate_seed(seed)?;
    let mut rng = SoRng::seed(seed_u);
    let samples = dist.sample_vec(&mut rng, n_u);
    Ok(OwnedRealSexp::try_from_slice(&samples)?.into())
}

#[savvy]
fn rs_dist_eval_discrete(
    name: &str,
    params: ListSexp,
    k: RealSexp,
    probs: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let dist = build_discrete(name, &params)?;
    let ks_raw = k.as_slice();
    let ps_slice: &[f64] = match &probs {
        Some(p) => p.as_slice(),
        None => &[],
    };

    let mut pmf = OwnedRealSexp::new(ks_raw.len())?;
    let mut log_pmf = OwnedRealSexp::new(ks_raw.len())?;
    let mut cdf = OwnedRealSexp::new(ks_raw.len())?;
    let mut sf = OwnedRealSexp::new(ks_raw.len())?;
    for (i, &v) in ks_raw.iter().enumerate() {
        if is_r_na_real(v) {
            pmf.set_na(i)?;
            log_pmf.set_na(i)?;
            cdf.set_na(i)?;
            sf.set_na(i)?;
        } else if !v.is_finite() || v.fract() != 0.0 || v.abs() > MAX_SAFE_INT_F64 {
            return Err(savvy::Error::new(format!(
                "eval_discrete: `k` must contain finite integers, got {v} at 1-based index {}",
                i + 1
            )));
        } else {
            let ki = v as i64;
            pmf.set_elt(i, dist.pmf(ki))?;
            log_pmf.set_elt(i, dist.log_pmf(ki))?;
            cdf.set_elt(i, dist.cdf(ki))?;
            sf.set_elt(i, dist.sf(ki))?;
        }
    }

    let mut ppf = OwnedRealSexp::new(ps_slice.len())?;
    let mut isf = OwnedRealSexp::new(ps_slice.len())?;
    for (i, &p) in ps_slice.iter().enumerate() {
        if is_r_na_real(p) {
            ppf.set_na(i)?;
            isf.set_na(i)?;
        } else if p.is_nan() {
            ppf.set_elt(i, f64::NAN)?;
            isf.set_elt(i, f64::NAN)?;
        } else {
            ppf.set_elt(i, dist.ppf(p) as f64)?;
            isf.set_elt(i, dist.ppf(1.0 - p) as f64)?;
        }
    }

    let (sup_lo, sup_hi) = dist.support();
    let sup_hi_f = match sup_hi {
        Some(hi) => hi as f64,
        None => f64::INFINITY,
    };

    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "pmf", pmf)?;
    out.set_name_and_value(1, "log_pmf", log_pmf)?;
    out.set_name_and_value(2, "cdf", cdf)?;
    out.set_name_and_value(3, "sf", sf)?;
    out.set_name_and_value(4, "ppf", ppf)?;
    out.set_name_and_value(5, "isf", isf)?;
    out.set_name_and_value(6, "mean", opt_f64_to_sexp(dist.mean())?)?;
    out.set_name_and_value(7, "variance", opt_f64_to_sexp(dist.variance())?)?;
    out.set_name_and_value(
        8,
        "entropy",
        OwnedRealSexp::try_from_scalar(dist.entropy())?,
    )?;
    out.set_name_and_value(
        9,
        "support",
        OwnedRealSexp::try_from_slice([sup_lo as f64, sup_hi_f])?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_dist_sample_discrete(name: &str, params: ListSexp, n: i32, seed: i32) -> savvy::Result<Sexp> {
    let dist = build_discrete(name, &params)?;
    let n_u = validate_nonneg_usize(n, "n")?;
    let seed_u = validate_seed(seed)?;
    let mut rng = SoRng::seed(seed_u);
    let samples: Vec<f64> = dist
        .sample_vec(&mut rng, n_u)
        .into_iter()
        .map(|k| k as f64)
        .collect();
    Ok(OwnedRealSexp::try_from_slice(&samples)?.into())
}

#[savvy]
fn rs_dist_eval_multivariate(name: &str, params: ListSexp, x: RealSexp) -> savvy::Result<Sexp> {
    let key = name.to_ascii_lowercase();
    match key.as_str() {
        "mvn" | "multivariate_normal" => {
            let dist = build_mvn(&params, name)?;
            eval_vector_mv(&dist, x)
        }
        "mvt" | "multivariate_t" | "multivariate_student_t" => {
            let dist = build_mvt(&params, name)?;
            eval_vector_mv(&dist, x)
        }
        "dirichlet" => {
            let dist = build_dirichlet(&params, name)?;
            eval_vector_mv(&dist, x)
        }
        "multinomial" => {
            let dist = build_multinomial(&params, name)?;
            eval_vector_mv(&dist, x)
        }
        "wishart" => {
            let dist = build_wishart(&params, name)?;
            let x_ref = real_matrix_as_mat_ref(&x, "x")?;
            let lp = dist.log_pdf_mat(x_ref).map_err(so_err)?;
            let pdf = if lp == f64::NEG_INFINITY {
                0.0
            } else {
                lp.exp()
            };
            let mut out = OwnedListSexp::new(5, true)?;
            out.set_name_and_value(0, "log_pdf", OwnedRealSexp::try_from_scalar(lp)?)?;
            out.set_name_and_value(1, "pdf", OwnedRealSexp::try_from_scalar(pdf)?)?;
            out.set_name_and_value(
                2,
                "mean",
                mat_to_r_matrix(dist.mean_mat().as_ref(), None, None)?,
            )?;
            match dist.cov().map_err(so_err)? {
                Some(c) => {
                    out.set_name_and_value(3, "cov", mat_to_r_matrix(c.as_ref(), None, None)?)?
                }
                None => out.set_name_and_value(3, "cov", NullSexp)?,
            }
            out.set_name_and_value(
                4,
                "entropy",
                OwnedRealSexp::try_from_scalar(dist.entropy())?,
            )?;
            Ok(out.into())
        }
        "invwishart" | "inv_wishart" | "inverse_wishart" => {
            let dist = build_invwishart(&params, name)?;
            let x_ref = real_matrix_as_mat_ref(&x, "x")?;
            let lp = dist.log_pdf_mat(x_ref).map_err(so_err)?;
            let pdf = if lp == f64::NEG_INFINITY {
                0.0
            } else {
                lp.exp()
            };
            let mut out = OwnedListSexp::new(5, true)?;
            out.set_name_and_value(0, "log_pdf", OwnedRealSexp::try_from_scalar(lp)?)?;
            out.set_name_and_value(1, "pdf", OwnedRealSexp::try_from_scalar(pdf)?)?;
            match dist.mean_mat() {
                Some(m) => {
                    out.set_name_and_value(2, "mean", mat_to_r_matrix(m.as_ref(), None, None)?)?
                }
                None => out.set_name_and_value(2, "mean", NullSexp)?,
            }
            match dist.cov().map_err(so_err)? {
                Some(c) => {
                    out.set_name_and_value(3, "cov", mat_to_r_matrix(c.as_ref(), None, None)?)?
                }
                None => out.set_name_and_value(3, "cov", NullSexp)?,
            }
            out.set_name_and_value(
                4,
                "entropy",
                OwnedRealSexp::try_from_scalar(dist.entropy())?,
            )?;
            Ok(out.into())
        }
        "lkj_cholesky" | "lkj_corr" | "lkj" => {
            let dist = build_lkj(&params, name)?;
            let is_chol = key == "lkj_cholesky";
            let lp = if x.get_dim().is_some() {
                let x_ref = real_matrix_as_mat_ref(&x, "x")?;
                if is_chol {
                    dist.log_pdf_cholesky(x_ref).map_err(so_err)?
                } else {
                    dist.log_pdf_mat(x_ref).map_err(so_err)?
                }
            } else {
                let xs = validate_finite_real_slice("x", x.as_slice())?;
                if is_chol {
                    dist.log_pdf_cholesky_packed(xs).map_err(so_err)?
                } else {
                    dist.log_pdf(xs).map_err(so_err)?
                }
            };
            let pdf = if lp == f64::NEG_INFINITY {
                0.0
            } else {
                lp.exp()
            };
            let mut out = OwnedListSexp::new(5, true)?;
            out.set_name_and_value(0, "log_pdf", OwnedRealSexp::try_from_scalar(lp)?)?;
            out.set_name_and_value(1, "pdf", OwnedRealSexp::try_from_scalar(pdf)?)?;
            out.set_name_and_value(2, "mean", OwnedRealSexp::try_from_slice(dist.mean())?)?;
            match dist.cov().map_err(so_err)? {
                Some(c) => {
                    out.set_name_and_value(3, "cov", mat_to_r_matrix(c.as_ref(), None, None)?)?
                }
                None => out.set_name_and_value(3, "cov", NullSexp)?,
            }
            out.set_name_and_value(
                4,
                "entropy",
                OwnedRealSexp::try_from_scalar(dist.entropy())?,
            )?;
            Ok(out.into())
        }
        "matrix_normal" => {
            let dist = build_matrix_normal(&params, name)?;
            let x_ref = real_matrix_as_mat_ref(&x, "x")?;
            let lp = dist.log_pdf_mat(x_ref).map_err(so_err)?;
            let pdf = if lp == f64::NEG_INFINITY {
                0.0
            } else {
                lp.exp()
            };
            let mut out = OwnedListSexp::new(5, true)?;
            out.set_name_and_value(0, "log_pdf", OwnedRealSexp::try_from_scalar(lp)?)?;
            out.set_name_and_value(1, "pdf", OwnedRealSexp::try_from_scalar(pdf)?)?;
            out.set_name_and_value(2, "mean", mat_to_r_matrix(dist.mean_mat(), None, None)?)?;
            match dist.cov().map_err(so_err)? {
                Some(c) => {
                    out.set_name_and_value(3, "cov", mat_to_r_matrix(c.as_ref(), None, None)?)?
                }
                None => out.set_name_and_value(3, "cov", NullSexp)?,
            }
            out.set_name_and_value(
                4,
                "entropy",
                OwnedRealSexp::try_from_scalar(dist.entropy())?,
            )?;
            Ok(out.into())
        }
        other => Err(savvy::Error::new(format!(
            "unknown multivariate distribution `{other}`"
        ))),
    }
}

#[savvy]
fn rs_dist_sample_multivariate(
    name: &str,
    params: ListSexp,
    n: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let n_u = validate_nonneg_usize(n, "n")?;
    let seed_u = validate_seed(seed)?;
    let key = name.to_ascii_lowercase();
    match key.as_str() {
        "mvn" | "multivariate_normal" => {
            let dist = build_mvn(&params, name)?;
            sample_vector_mv(&dist, n_u, seed_u)
        }
        "mvt" | "multivariate_t" | "multivariate_student_t" => {
            let dist = build_mvt(&params, name)?;
            sample_vector_mv(&dist, n_u, seed_u)
        }
        "dirichlet" => {
            let dist = build_dirichlet(&params, name)?;
            sample_vector_mv(&dist, n_u, seed_u)
        }
        "multinomial" => {
            let dist = build_multinomial(&params, name)?;
            sample_vector_mv(&dist, n_u, seed_u)
        }
        "wishart" => {
            let dist = build_wishart(&params, name)?;
            let d = dist.matrix_dim();
            sample_matrix_mv(d, d, n_u, seed_u, |rng| dist.sample_mat(rng))
        }
        "invwishart" | "inv_wishart" | "inverse_wishart" => {
            let dist = build_invwishart(&params, name)?;
            let d = dist.matrix_dim();
            sample_matrix_mv(d, d, n_u, seed_u, |rng| dist.sample_mat(rng))
        }
        "lkj_cholesky" => {
            let dist = build_lkj(&params, name)?;
            let d = dist.matrix_dim();
            sample_matrix_mv(d, d, n_u, seed_u, |rng| Ok(dist.sample_cholesky(rng)))
        }
        "lkj_corr" | "lkj" => {
            let dist = build_lkj(&params, name)?;
            let d = dist.matrix_dim();
            sample_matrix_mv(d, d, n_u, seed_u, |rng| dist.sample_mat(rng))
        }
        "matrix_normal" => {
            let dist = build_matrix_normal(&params, name)?;
            let (nr, nc) = dist.shape();
            sample_matrix_mv(nr, nc, n_u, seed_u, |rng| dist.sample_mat(rng))
        }
        other => Err(savvy::Error::new(format!(
            "unknown multivariate distribution `{other}`"
        ))),
    }
}

#[savvy]
fn rs_dist_bijector_forward(
    kind: &str,
    z: RealSexp,
    low: Option<f64>,
    high: Option<f64>,
    dim: Option<i32>,
) -> savvy::Result<Sexp> {
    let bij = build_bijector(kind, low, high, dim)?;
    let zs = validate_finite_real_slice("z", z.as_slice())?;
    let x = bij.forward(zs).map_err(so_err)?;
    let ldj = bij.log_det_jacobian_forward(zs).map_err(so_err)?;
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "constrained", OwnedRealSexp::try_from_slice(&x)?)?;
    out.set_name_and_value(1, "log_det_jacobian", OwnedRealSexp::try_from_scalar(ldj)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_dist_bijector_inverse(
    kind: &str,
    x: RealSexp,
    low: Option<f64>,
    high: Option<f64>,
    dim: Option<i32>,
) -> savvy::Result<Sexp> {
    let bij = build_bijector(kind, low, high, dim)?;
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let z = bij.inverse(xs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&z)?.into())
}

#[savvy]
fn rs_dist_lkj_log_normalizer(dim: i32, eta: f64) -> savvy::Result<Sexp> {
    let d = validate_positive_usize(dim, "dim")?;
    let eta_v = validate_scalar_f64(eta, "eta")?;
    let dist = LkjCorr::new(d, eta_v).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(dist.log_normalizer())?.into())
}

// ---------------------------------------------------------------------------
// Track 3 Distribution Combinators: Truncated, Censored, Mixture
// ---------------------------------------------------------------------------

#[savvy]
fn rs_dist_eval_truncated(
    base_name: &str,
    base_params: ListSexp,
    lo: f64,
    hi: f64,
    x: RealSexp,
    probs: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let lo_v = validate_bound_allow_inf(lo, "lo")?;
    let hi_v = validate_bound_allow_inf(hi, "hi")?;
    let inner = DynContinuousDist(build_continuous(base_name, &base_params)?);
    let dist = Truncated::new(inner, lo_v, hi_v).map_err(so_err)?;
    let ln_z = dist.log_normalizer();
    eval_continuous_to_r(&dist, x, probs, Some(ln_z))
}

#[savvy]
fn rs_dist_sample_truncated(
    base_name: &str,
    base_params: ListSexp,
    lo: f64,
    hi: f64,
    n: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let lo_v = validate_bound_allow_inf(lo, "lo")?;
    let hi_v = validate_bound_allow_inf(hi, "hi")?;
    let n_u = validate_nonneg_usize(n, "n")?;
    let seed_u = validate_seed(seed)?;
    let inner = DynContinuousDist(build_continuous(base_name, &base_params)?);
    let dist = Truncated::new(inner, lo_v, hi_v).map_err(so_err)?;
    let mut rng = SoRng::seed(seed_u);
    let samples = dist.sample_vec(&mut rng, n_u);
    Ok(OwnedRealSexp::try_from_slice(&samples)?.into())
}

#[savvy]
fn rs_dist_eval_censored(
    base_name: &str,
    base_params: ListSexp,
    x: RealSexp,
    lo: Option<f64>,
    hi: Option<f64>,
    probs: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let lo_opt = match lo {
        Some(v) => Some(validate_scalar_f64(v, "lo")?),
        None => None,
    };
    let hi_opt = match hi {
        Some(v) => Some(validate_scalar_f64(v, "hi")?),
        None => None,
    };
    let inner = DynContinuousDist(build_continuous(base_name, &base_params)?);
    let dist = Censored::new(inner, lo_opt, hi_opt).map_err(so_err)?;
    eval_continuous_to_r(&dist, x, probs, None)
}

#[savvy]
fn rs_dist_sample_censored(
    base_name: &str,
    base_params: ListSexp,
    n: i32,
    seed: i32,
    lo: Option<f64>,
    hi: Option<f64>,
) -> savvy::Result<Sexp> {
    let lo_opt = match lo {
        Some(v) => Some(validate_scalar_f64(v, "lo")?),
        None => None,
    };
    let hi_opt = match hi {
        Some(v) => Some(validate_scalar_f64(v, "hi")?),
        None => None,
    };
    let n_u = validate_nonneg_usize(n, "n")?;
    let seed_u = validate_seed(seed)?;
    let inner = DynContinuousDist(build_continuous(base_name, &base_params)?);
    let dist = Censored::new(inner, lo_opt, hi_opt).map_err(so_err)?;
    let mut rng = SoRng::seed(seed_u);
    let samples = dist.sample_vec(&mut rng, n_u);
    Ok(OwnedRealSexp::try_from_slice(&samples)?.into())
}

#[savvy]
fn rs_dist_eval_mixture(
    components: ListSexp,
    weights: RealSexp,
    x: RealSexp,
    probs: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let comps = parse_mixture_components(&components)?;
    let w_slice = validate_finite_real_slice("weights", weights.as_slice())?;
    let dist = Mixture::new(comps, w_slice.to_vec()).map_err(so_err)?;
    eval_continuous_to_r(&dist, x, probs, None)
}

#[savvy]
fn rs_dist_sample_mixture(
    components: ListSexp,
    weights: RealSexp,
    n: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let comps = parse_mixture_components(&components)?;
    let w_slice = validate_finite_real_slice("weights", weights.as_slice())?;
    let n_u = validate_nonneg_usize(n, "n")?;
    let seed_u = validate_seed(seed)?;
    let dist = Mixture::new(comps, w_slice.to_vec()).map_err(so_err)?;
    let mut rng = SoRng::seed(seed_u);
    let samples = dist.sample_vec(&mut rng, n_u);
    Ok(OwnedRealSexp::try_from_slice(&samples)?.into())
}
