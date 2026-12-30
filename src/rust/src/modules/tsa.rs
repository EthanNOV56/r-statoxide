//! Time series estimation, diagnostics, state-space modeling, multivariate econometrics,
//! regime switching, volatility models, and dependent time-series inference (`so-tsa`) via `savvy`.

#![allow(
    clippy::too_many_arguments,
    reason = "savvy proc-macro expands flat C-ABI FFI shims with full time-series configuration options"
)]

use savvy::{
    savvy, ListSexp, LogicalSexp, NotAvailableValue, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_core::{CoefficientRow, ConfInt, ConfigBuilder, HacKernel, SoRng, SummaryTable};
use so_linalg::Mat;
use so_special::norm_isf;
use so_tsa::{
    acf, adf_test, andrews_bandwidth, arch_lm_test, bds_test, binseg_detect, bipower_variation,
    bk_filter, bns_jump_test, bocpd_detect, box_pierce_test, burg, ccf, cf_filter,
    circular_block_bootstrap, clark_west_test, classical_decompose, cscv_overfitting_test,
    df_gls_test, diebold_mariano_test, engle_granger_test, es_acerbi_szekely_test,
    es_mcneil_frey_test, fit_ccr, fit_dols, fit_fmols, hamilton_filter, hannan_rissanen_arma,
    hp_filter, is_ar_stationary, johansen_test, kalman_filter, kalman_smoother, kernel_cpd_detect,
    kpss_test, ljung_box_test, model_confidence_set, moving_block_bootstrap, mstl_decompose, pacf,
    pelt_detect, periodogram, phillips_ouliaris_test, phillips_perron_test,
    politis_white_block_length, realized_kernel, realized_variance, reconcile_forecasts,
    reconcile_permbu, seasonal_naive_forecast, select_var_order, simulation_smoother, spa_test,
    stationary_bootstrap, stl_decompose, var_christoffersen_test, var_kupiec_test,
    variance_ratio_test, welch_psd, yule_walker, zivot_andrews_test, AdfTrend, Adida, ArEstimate,
    ArdlBoundsTest, ArdlCase, ArdlConfig, ArdlFit, ArdlModel, ArimaConfig, ArimaFit, ArimaModel,
    ArimaOrder, AutoArima, AutoArimaConfig, AutoArimaCriterion, AutoCes, AutoCesConfig, AutoCesFit,
    BatchModelSpec, BocpdModel, BoundsCriticalValues, CesSeasonality, ChangepointResult,
    CointRegConfig, CointRegFit, CointTrend, CpdCost, CpdPenalty, CriticalValues, CrostonClassic,
    CrostonSba, CscvConfig, CscvMetric, DccConfig, DccGarch, DecomposeKind, DecomposeResult,
    DfGlsTrend, DfmConfig, DfmMqConfig, DfmMqFit, DmLoss, DynamicFactorModel, DynamicFactorMq,
    ErmVariant, EtsConfig, EtsError, EtsModel, EtsSeasonal, EtsSpec, EtsTrend, ForecastResult,
    ForecastRunner, ForecastRunnerConfig, GarchConfig, GarchFit, GarchForecast, GarchModel,
    GrangerResult, HawkesConfig, HawkesDecaySpec, HawkesFit, HawkesProcess, HawkesSimulation,
    HierarchyMatrix, HmmConfig, HmmEmission, HmmEmissionParams, HmmFit, HmmInitMethod, HmmModel,
    Imapa, InnovationDist, IntermittentFit, IrfBootstrapConfig, IrfResult, JohansenDetOrder,
    KalmanFilterResult, KpssCriticalValues, KpssTrend, LagSelection, LocalProjections,
    MarkovSwitchingConfig, MarkovSwitchingModel, McsConfig, McsStat, MeanSpec, MidasConfig,
    MidasFit, MidasModel, MidasWeight, MinTraceMethod, MstlConfig, PanelSeries, PoTestType,
    ReconcileMethod, SeasonalOrder, SpaConfig, SpectralDensity, StateInit, StateSpaceForecast,
    StateSpaceSpec, StlConfig, SvarIdent, SvarModel, Tbats, TbatsConfig, TbatsFit, ThetaModel,
    TimeMatrix, TimeVector, TopDownProportions, TrendCycleResult, Tsb, UcConfig, UcLevel,
    UnobservedComponentsModel, VarFit, VarForecast, VarModel, VarTrend, VecmModel,
    VolForecastMethod, VolSpec, ZaBreak,
};

use crate::convert::{
    conf_ints_to_r_matrix, confint_matrix, hypothesis_test_to_r, level_to_alpha, mat_to_r_matrix,
    named_real_vec, parse_alternative, parse_hac_kernel, rows_to_r_matrix, scalar_bool, so_err,
    usize_to_i32, vec3_to_r_array,
};
use crate::na_bridge::{
    classify_real, is_r_na_int, is_r_na_logical, real_matrix_as_mat_ref,
    validate_finite_real_slice, validate_nonneg_usize, validate_nonneg_usize_sexp,
    validate_positive_usize, validate_scalar_f64, validate_seed, RealSentinel,
};

// ============================================================================
// Parsing, validation & marshaling helpers
// ============================================================================

fn parse_opt_nonneg_usize(val: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match val {
        None => Ok(None),
        Some(v) => Ok(Some(validate_nonneg_usize(v, name)?)),
    }
}

fn parse_opt_positive_usize(val: Option<i32>, name: &str) -> savvy::Result<Option<usize>> {
    match val {
        None => Ok(None),
        Some(v) => Ok(Some(validate_positive_usize(v, name)?)),
    }
}

fn parse_opt_scalar_f64(val: Option<f64>, name: &str) -> savvy::Result<Option<f64>> {
    match val {
        None => Ok(None),
        Some(v) => Ok(Some(validate_scalar_f64(v, name)?)),
    }
}

fn opt_f64_to_sexp(val: Option<f64>) -> savvy::Result<Sexp> {
    match val {
        Some(v) => Ok(OwnedRealSexp::try_from_scalar(v)?.into()),
        None => Ok(NullSexp.into()),
    }
}

fn opt_usize_to_sexp(val: Option<usize>) -> savvy::Result<Sexp> {
    match val {
        Some(v) => Ok(OwnedIntegerSexp::try_from_scalar(usize_to_i32(v))?.into()),
        None => Ok(NullSexp.into()),
    }
}

fn opt_real_vec_to_sexp(val: Option<&[f64]>) -> savvy::Result<Sexp> {
    match val {
        Some(slice) => Ok(OwnedRealSexp::try_from_slice(slice)?.into()),
        None => Ok(NullSexp.into()),
    }
}

fn usize_vec_to_sexp(vals: &[usize]) -> savvy::Result<Sexp> {
    let ints: Vec<i32> = vals.iter().map(|&v| usize_to_i32(v)).collect();
    Ok(OwnedIntegerSexp::try_from_slice(&ints)?.into())
}

fn usize_vec_to_r_1based_sexp(vals: &[usize]) -> savvy::Result<Sexp> {
    let ints: Vec<i32> = vals
        .iter()
        .map(|&v| usize_to_i32(v.saturating_add(1)))
        .collect();
    Ok(OwnedIntegerSexp::try_from_slice(&ints)?.into())
}

fn vec_mat_to_r_array(mats: &[Mat<f64>]) -> savvy::Result<Sexp> {
    let n = mats.len();
    let nrow = mats.first().map_or(0, Mat::nrows);
    let ncol = mats.first().map_or(0, Mat::ncols);
    let mut out = OwnedRealSexp::new(n * nrow * ncol)?;
    {
        let buf = out.as_mut_slice();
        for (t, mat) in mats.iter().enumerate() {
            for j in 0..ncol {
                for i in 0..nrow {
                    buf[t + n * (i + nrow * j)] = mat[(i, j)];
                }
            }
        }
    }
    out.set_dim(&[n, nrow, ncol])?;
    Ok(out.into())
}

fn irf_bounds_to_r_array(rows: &[Vec<f64>], k: usize) -> savvy::Result<Sexp> {
    let n_steps = rows.len();
    let mut out = OwnedRealSexp::new(n_steps * k * k)?;
    {
        let buf = out.as_mut_slice();
        for (h, row) in rows.iter().enumerate() {
            if row.len() != k * k {
                return Err(savvy::Error::new(format!(
                    "IRF bound row length mismatch: expected {}, got {}",
                    k * k,
                    row.len()
                )));
            }
            for i in 0..k {
                for j in 0..k {
                    buf[h + n_steps * (i + k * j)] = row[i * k + j];
                }
            }
        }
    }
    out.set_dim(&[n_steps, k, k])?;
    Ok(out.into())
}

fn crit_values_to_r(cv: CriticalValues) -> savvy::Result<Sexp> {
    let mut out = OwnedRealSexp::try_from_slice([cv.cv_1pct, cv.cv_5pct, cv.cv_10pct])?;
    out.set_names(["1%", "5%", "10%"])?;
    Ok(out.into())
}

fn kpss_crit_values_to_r(cv: KpssCriticalValues) -> savvy::Result<Sexp> {
    let mut out =
        OwnedRealSexp::try_from_slice([cv.cv_10pct, cv.cv_5pct, cv.cv_2_5pct, cv.cv_1pct])?;
    out.set_names(["10%", "5%", "2.5%", "1%"])?;
    Ok(out.into())
}

fn johansen_crit_to_r(rows: &[[f64; 3]]) -> savvy::Result<Sexp> {
    let nrow = rows.len();
    let mut out = OwnedRealSexp::new(nrow * 3)?;
    {
        let buf = out.as_mut_slice();
        for j in 0..3 {
            for (i, row) in rows.iter().enumerate() {
                buf[j * nrow + i] = row[j];
            }
        }
    }
    out.set_dim(&[nrow, 3])?;
    let r_labels: Vec<String> = (0..nrow).map(|r| format!("r <= {r}")).collect();
    let c_labels = ["90%", "95%", "99%"];
    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, OwnedStringSexp::try_from_slice(&r_labels)?)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(c_labels)?)?;
    out.set_attrib("dimnames", dimnames.into())?;
    Ok(out.into())
}

fn bootstrap_indices_to_r_matrix(samples: &[Vec<usize>]) -> savvy::Result<Sexp> {
    let n_boot = samples.len();
    let n_obs = samples.first().map_or(0, Vec::len);
    let mut out = OwnedIntegerSexp::new(n_boot * n_obs)?;
    {
        let buf = out.as_mut_slice();
        for (b, row) in samples.iter().enumerate() {
            if row.len() != n_obs {
                return Err(savvy::Error::new(format!(
                    "ragged bootstrap sample row: expected {n_obs}, got {}",
                    row.len()
                )));
            }
            for (t, &idx) in row.iter().enumerate() {
                buf[t * n_boot + b] = usize_to_i32(idx.saturating_add(1));
            }
        }
    }
    out.set_dim(&[n_boot, n_obs])?;
    Ok(out.into())
}

/// Convert an R column-major 2D numeric matrix allowing `NA_real_`/`NaN` (normalized to `f64::NAN`)
/// for missing state-space observations, while rejecting `±Inf`.
fn real_matrix_allow_na_as_mat(x: &RealSexp, name: &str) -> savvy::Result<Mat<f64>> {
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
    let nrow = validate_positive_usize(dim[0], name)?;
    let ncol = validate_positive_usize(dim[1], name)?;
    let raw = x.as_slice();
    if raw.len() != nrow * ncol {
        return Err(savvy::Error::new(format!(
            "`{name}` length {} does not match dim ({nrow}, {ncol})",
            raw.len()
        )));
    }
    let mut vals = Vec::with_capacity(raw.len());
    for (idx, &v) in raw.iter().enumerate() {
        match classify_real(v) {
            RealSentinel::Finite => vals.push(v),
            RealSentinel::NaReal | RealSentinel::Nan => vals.push(f64::NAN),
            RealSentinel::Infinite => {
                return Err(savvy::Error::new(format!(
                    "non-finite input in `{name}` at 1-based index {}: found Inf/-Inf",
                    idx + 1
                )));
            }
        }
    }
    Ok(Mat::from_fn(nrow, ncol, |i, j| vals[j * nrow + i]))
}

/// Extract a 2D SVAR AB-model constraint mask from an R numeric matrix
/// (`NA_real_`/`NaN` -> `None` free parameter, finite -> `Some(v)` fixed value, `±Inf` rejected).
fn extract_opt_mask_2d(x: &RealSexp, name: &str) -> savvy::Result<Vec<Vec<Option<f64>>>> {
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
    let nrow = validate_positive_usize(dim[0], name)?;
    let ncol = validate_positive_usize(dim[1], name)?;
    let raw = x.as_slice();
    if raw.len() != nrow * ncol {
        return Err(savvy::Error::new(format!(
            "`{name}` length {} does not match dim ({nrow}, {ncol})",
            raw.len()
        )));
    }
    let mut rows = vec![vec![None; ncol]; nrow];
    for j in 0..ncol {
        for i in 0..nrow {
            let v = raw[j * nrow + i];
            match classify_real(v) {
                RealSentinel::Finite => rows[i][j] = Some(v),
                RealSentinel::NaReal | RealSentinel::Nan => rows[i][j] = None,
                RealSentinel::Infinite => {
                    return Err(savvy::Error::new(format!(
                        "non-finite Inf/-Inf in `{name}` at ({}, {})",
                        i + 1,
                        j + 1
                    )));
                }
            }
        }
    }
    Ok(rows)
}

fn extract_time_matrix(sexp: Sexp, name: &str) -> savvy::Result<TimeMatrix> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let mr = real_matrix_as_mat_ref(&r, name)?;
            Ok(TimeMatrix::constant(mr.to_owned_mat()))
        }
        TypedSexp::List(list) => {
            if list.is_empty() {
                return Err(savvy::Error::new(format!(
                    "time-varying state-space matrix list `{name}` must not be empty"
                )));
            }
            let mut mats = Vec::with_capacity(list.len());
            for (idx, (_, elem)) in list.iter().enumerate() {
                let r = RealSexp::try_from(elem).map_err(|_| {
                    savvy::Error::new(format!(
                        "element {} of `{name}` must be a 2D numeric matrix",
                        idx + 1
                    ))
                })?;
                let mr = real_matrix_as_mat_ref(&r, name)?;
                mats.push(mr.to_owned_mat());
            }
            Ok(TimeMatrix::varying(mats))
        }
        other => {
            let ty_name = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a 2D numeric matrix or a list of 2D numeric matrices, got `{ty_name}`"
            )))
        }
    }
}

fn extract_time_vector_opt(sexp: Option<Sexp>, name: &str) -> savvy::Result<Option<TimeVector>> {
    let val = match sexp {
        Some(v) => v,
        None => return Ok(None),
    };
    if val.is_null() {
        return Ok(None);
    }
    let r = RealSexp::try_from(val).map_err(|_| {
        savvy::Error::new(format!(
            "`{name}` must be a numeric vector (constant) or 2D numeric matrix (time-varying)"
        ))
    })?;
    if let Some(dim) = r.get_dim() {
        if dim.len() != 2 {
            return Err(savvy::Error::new(format!(
                "`{name}` array must be 2D (T x dim), got {}-dimensional array",
                dim.len()
            )));
        }
        let mr = real_matrix_as_mat_ref(&r, name)?;
        let mut vecs = Vec::with_capacity(mr.nrows());
        for i in 0..mr.nrows() {
            let mut row = Vec::with_capacity(mr.ncols());
            for j in 0..mr.ncols() {
                row.push(mr[(i, j)]);
            }
            vecs.push(row);
        }
        Ok(Some(TimeVector::varying(vecs)))
    } else {
        let slice = validate_finite_real_slice(name, r.as_slice())?;
        Ok(Some(TimeVector::constant(slice.to_vec())))
    }
}

fn extract_state_space_spec(
    z: Sexp,
    t_mat: Sexp,
    r_mat: Sexp,
    q_mat: Sexp,
    h_mat: Sexp,
    init: &str,
    diffuse_kappa: f64,
    d: Option<Sexp>,
    c: Option<Sexp>,
    init_mean: Option<RealSexp>,
    init_cov: Option<RealSexp>,
) -> savvy::Result<StateSpaceSpec> {
    let zm = extract_time_matrix(z, "z")?;
    let tm = extract_time_matrix(t_mat, "t_mat")?;
    let rm = extract_time_matrix(r_mat, "r_mat")?;
    let qm = extract_time_matrix(q_mat, "q_mat")?;
    let hm = extract_time_matrix(h_mat, "h_mat")?;
    let z0 = zm.at(0);
    let p_dim = z0.nrows();
    let m_dim = z0.ncols();

    let dv = match extract_time_vector_opt(d, "d")? {
        Some(tv) => tv,
        None => TimeVector::constant(vec![0.0; p_dim]),
    };
    let cv = match extract_time_vector_opt(c, "c")? {
        Some(tv) => tv,
        None => TimeVector::constant(vec![0.0; m_dim]),
    };

    let kappa = validate_scalar_f64(diffuse_kappa, "diffuse_kappa")?;
    let state_init = match init.to_ascii_lowercase().as_str() {
        "stationary" => StateInit::Stationary,
        "diffuse" => StateInit::Diffuse { kappa },
        "known" => {
            let mean_r = init_mean.ok_or_else(|| {
                savvy::Error::new("`init = \"known\"` requires `init_mean` to be provided")
            })?;
            let cov_r = init_cov.ok_or_else(|| {
                savvy::Error::new("`init = \"known\"` requires `init_cov` to be provided")
            })?;
            let mean = validate_finite_real_slice("init_mean", mean_r.as_slice())?.to_vec();
            let cov = real_matrix_as_mat_ref(&cov_r, "init_cov")?.to_owned_mat();
            StateInit::Known { mean, cov }
        }
        other => {
            return Err(savvy::Error::new(format!(
                "invalid state-space init `{other}` (expected 'stationary', 'diffuse', or 'known')"
            )));
        }
    };

    Ok(StateSpaceSpec {
        z: zm,
        t: tm,
        r: rm,
        q: qm,
        h: hm,
        d: dv,
        c: cv,
        init: state_init,
    })
}

fn parse_adf_trend(trend: &str) -> savvy::Result<AdfTrend> {
    match trend.to_ascii_lowercase().as_str() {
        "n" | "nc" | "none" | "no_const" | "no-const" => Ok(AdfTrend::NoConst),
        "c" | "const" | "constant" => Ok(AdfTrend::Const),
        "ct" | "trend" | "const_trend" | "const-trend" => Ok(AdfTrend::ConstTrend),
        other => Err(savvy::Error::new(format!(
            "invalid trend `{other}` (expected 'n', 'c', or 'ct')"
        ))),
    }
}

fn adf_trend_label(t: AdfTrend) -> &'static str {
    match t {
        AdfTrend::NoConst => "n",
        AdfTrend::Const => "c",
        AdfTrend::ConstTrend => "ct",
    }
}

fn parse_lag_selection(
    lag_rule: &str,
    max_lags: Option<i32>,
    fixed_lags: Option<i32>,
) -> savvy::Result<LagSelection> {
    let max_l = parse_opt_nonneg_usize(max_lags, "max_lags")?;
    if let Some(k) = fixed_lags {
        return Ok(LagSelection::Fixed(validate_nonneg_usize(k, "lags")?));
    }
    match lag_rule.to_ascii_lowercase().as_str() {
        "aic" => Ok(LagSelection::Aic { max_lags: max_l }),
        "bic" | "sic" => Ok(LagSelection::Bic { max_lags: max_l }),
        "tstat" | "t-stat" | "t_stat" => Ok(LagSelection::TStat { max_lags: max_l }),
        "fixed" => Ok(LagSelection::Fixed(max_l.unwrap_or(0))),
        other => Err(savvy::Error::new(format!(
            "invalid lag_rule `{other}` (expected 'aic', 'bic', 'tstat', or 'fixed')"
        ))),
    }
}

fn parse_kpss_trend(trend: &str) -> savvy::Result<KpssTrend> {
    match trend.to_ascii_lowercase().as_str() {
        "c" | "level" | "const" | "constant" => Ok(KpssTrend::Level),
        "ct" | "trend" | "const_trend" | "const-trend" => Ok(KpssTrend::Trend),
        other => Err(savvy::Error::new(format!(
            "invalid KPSS trend `{other}` (expected 'c'/'level' or 'ct'/'trend')"
        ))),
    }
}

fn parse_dfgls_trend(trend: &str) -> savvy::Result<DfGlsTrend> {
    match trend.to_ascii_lowercase().as_str() {
        "c" | "const" | "constant" => Ok(DfGlsTrend::Const),
        "ct" | "trend" | "const_trend" | "const-trend" => Ok(DfGlsTrend::ConstTrend),
        other => Err(savvy::Error::new(format!(
            "invalid DF-GLS trend `{other}` (expected 'c' or 'ct')"
        ))),
    }
}

fn parse_za_break(break_kind: &str) -> savvy::Result<ZaBreak> {
    match break_kind.to_ascii_lowercase().as_str() {
        "c" | "const" | "intercept" => Ok(ZaBreak::Const),
        "t" | "trend" => Ok(ZaBreak::Trend),
        "ct" | "both" => Ok(ZaBreak::Both),
        other => Err(savvy::Error::new(format!(
            "invalid Zivot-Andrews break_kind `{other}` (expected 'c', 't', or 'both')"
        ))),
    }
}

fn parse_coint_trend(trend: &str) -> savvy::Result<CointTrend> {
    match trend.to_ascii_lowercase().as_str() {
        "n" | "nc" | "none" | "no_const" | "no-const" => Ok(CointTrend::NoConst),
        "c" | "const" | "constant" => Ok(CointTrend::Const),
        "ct" | "trend" | "const_trend" | "const-trend" => Ok(CointTrend::ConstTrend),
        other => Err(savvy::Error::new(format!(
            "invalid cointegration trend `{other}` (expected 'n', 'c', or 'ct')"
        ))),
    }
}

fn coint_trend_label(t: CointTrend) -> &'static str {
    match t {
        CointTrend::NoConst => "n",
        CointTrend::Const => "c",
        CointTrend::ConstTrend => "ct",
    }
}

fn parse_po_test_type(test_type: &str) -> savvy::Result<PoTestType> {
    match test_type.to_ascii_lowercase().as_str() {
        "zt" | "z_t" | "z-t" => Ok(PoTestType::Zt),
        "za" | "z_a" | "z-a" | "z_alpha" | "z-alpha" => Ok(PoTestType::Za),
        other => Err(savvy::Error::new(format!(
            "invalid Phillips-Ouliaris test_type `{other}` (expected 'zt' or 'za')"
        ))),
    }
}

fn hac_kernel_label(k: HacKernel) -> &'static str {
    match k {
        HacKernel::Bartlett => "bartlett",
        HacKernel::Parzen => "parzen",
        HacKernel::QuadraticSpectral => "quadratic_spectral",
    }
}

fn parse_decompose_kind(kind: &str) -> savvy::Result<DecomposeKind> {
    match kind.to_ascii_lowercase().as_str() {
        "additive" | "add" => Ok(DecomposeKind::Additive),
        "multiplicative" | "mul" | "mult" => Ok(DecomposeKind::Multiplicative),
        other => Err(savvy::Error::new(format!(
            "invalid decompose kind `{other}` (expected 'additive' or 'multiplicative')"
        ))),
    }
}

fn parse_uc_level(level: &str) -> savvy::Result<UcLevel> {
    match level.to_ascii_lowercase().as_str() {
        "local_level" | "local-level" | "ll" | "llevel" => Ok(UcLevel::LocalLevel),
        "local_linear_trend" | "local-linear-trend" | "llt" | "lltrend" => {
            Ok(UcLevel::LocalLinearTrend)
        }
        "random_walk_with_drift" | "random-walk-with-drift" | "rwd" | "rwdrift" => {
            Ok(UcLevel::RandomWalkWithDrift)
        }
        other => Err(savvy::Error::new(format!(
            "invalid UCM level `{other}` (expected 'local_level', 'local_linear_trend', or 'random_walk_with_drift')"
        ))),
    }
}

fn parse_auto_arima_criterion(criterion: &str) -> savvy::Result<AutoArimaCriterion> {
    match criterion.to_ascii_lowercase().as_str() {
        "aicc" => Ok(AutoArimaCriterion::Aicc),
        "aic" => Ok(AutoArimaCriterion::Aic),
        "bic" => Ok(AutoArimaCriterion::Bic),
        other => Err(savvy::Error::new(format!(
            "invalid auto_arima criterion `{other}` (expected 'aicc', 'aic', or 'bic')"
        ))),
    }
}

fn parse_ets_spec(
    error: &str,
    trend: &str,
    seasonal: &str,
    period: Option<usize>,
) -> savvy::Result<EtsSpec> {
    let err = match error.to_ascii_lowercase().as_str() {
        "a" | "add" | "additive" => EtsError::Additive,
        "m" | "mul" | "mult" | "multiplicative" => EtsError::Multiplicative,
        other => {
            return Err(savvy::Error::new(format!(
                "invalid ETS error `{other}` (expected 'additive' or 'multiplicative')"
            )));
        }
    };
    let tr = match trend.to_ascii_lowercase().as_str() {
        "n" | "none" => EtsTrend::None,
        "a" | "add" | "additive" => EtsTrend::Additive,
        "ad" | "damped" | "additive_damped" | "additive-damped" => EtsTrend::AdditiveDamped,
        other => {
            return Err(savvy::Error::new(format!(
                "invalid ETS trend `{other}` (expected 'none', 'additive', or 'additive_damped')"
            )));
        }
    };
    let seas = match seasonal.to_ascii_lowercase().as_str() {
        "n" | "none" => EtsSeasonal::None,
        "a" | "add" | "additive" => EtsSeasonal::Additive,
        "m" | "mul" | "mult" | "multiplicative" => EtsSeasonal::Multiplicative,
        other => {
            return Err(savvy::Error::new(format!(
                "invalid ETS seasonal `{other}` (expected 'none', 'additive', or 'multiplicative')"
            )));
        }
    };
    Ok(EtsSpec {
        error: err,
        trend: tr,
        seasonal: seas,
        period,
    })
}

fn parse_var_trend(trend: &str) -> savvy::Result<VarTrend> {
    match trend.to_ascii_lowercase().as_str() {
        "n" | "nc" | "none" => Ok(VarTrend::None),
        "c" | "const" | "constant" => Ok(VarTrend::Const),
        "ct" | "const_trend" | "const-trend" | "trend" => Ok(VarTrend::ConstTrend),
        other => Err(savvy::Error::new(format!(
            "invalid VAR trend `{other}` (expected 'n', 'c', or 'ct')"
        ))),
    }
}

fn parse_johansen_det(det_order: &str) -> savvy::Result<JohansenDetOrder> {
    match det_order.to_ascii_lowercase().as_str() {
        "no_det" | "no-det" | "n" | "nc" | "none" | "-1" => Ok(JohansenDetOrder::NoDet),
        "restricted_const" | "restricted-const" | "ci" => Ok(JohansenDetOrder::RestrictedConst),
        "const" | "constant" | "c" | "co" | "0" => Ok(JohansenDetOrder::Const),
        "restricted_trend" | "restricted-trend" | "li" => Ok(JohansenDetOrder::RestrictedTrend),
        "trend" | "ct" | "lo" | "1" => Ok(JohansenDetOrder::Trend),
        other => Err(savvy::Error::new(format!(
            "invalid Johansen det_order `{other}` (expected 'no_det', 'restricted_const', 'const', 'restricted_trend', or 'trend')"
        ))),
    }
}

fn parse_mean_spec(
    name: &str,
    ar_lags: usize,
    har_lags: Option<Vec<usize>>,
) -> savvy::Result<MeanSpec> {
    match name.to_ascii_lowercase().as_str() {
        "zero" | "none" => Ok(MeanSpec::Zero),
        "constant" | "const" | "c" => Ok(MeanSpec::Constant),
        "ar" | "arx" => Ok(MeanSpec::Arx { lags: ar_lags }),
        "har" | "harx" => Ok(match har_lags {
            Some(lags) => MeanSpec::Harx { lags },
            None => MeanSpec::harx_daily(),
        }),
        other => Err(savvy::Error::new(format!(
            "invalid GARCH mean `{other}` (expected 'zero', 'constant', 'arx', or 'harx')"
        ))),
    }
}

fn parse_vol_spec(
    name: &str,
    p: usize,
    o: Option<usize>,
    q: usize,
    d_trunc: usize,
    ewma_lambda: f64,
) -> savvy::Result<VolSpec> {
    match name.to_ascii_lowercase().as_str() {
        "arch" => Ok(VolSpec::Arch { q }),
        "garch" => Ok(VolSpec::Garch { p, q }),
        "gjr" | "gjr_garch" | "gjr-garch" | "gjrgarch" => Ok(VolSpec::GjrGarch {
            p,
            o: o.unwrap_or(1),
            q,
        }),
        "tarch" | "zarch" | "tgarch" => Ok(VolSpec::Tarch {
            p,
            o: o.unwrap_or(1),
            q,
        }),
        "egarch" => Ok(VolSpec::Egarch {
            p,
            o: o.unwrap_or(1),
            q,
        }),
        "aparch" | "apgarch" => Ok(VolSpec::Aparch {
            p,
            o: o.unwrap_or(1),
            q,
        }),
        "figarch" => Ok(VolSpec::Figarch { p, d_trunc, q }),
        "ewma" | "riskmetrics" => Ok(VolSpec::Ewma {
            lambda: ewma_lambda,
        }),
        other => Err(savvy::Error::new(format!(
            "invalid GARCH vol `{other}` (expected 'arch', 'garch', 'gjr_garch', 'tarch', 'egarch', 'aparch', 'figarch', or 'ewma')"
        ))),
    }
}

fn parse_innovation_dist(name: &str) -> savvy::Result<InnovationDist> {
    match name.to_ascii_lowercase().as_str() {
        "normal" | "gaussian" | "norm" => Ok(InnovationDist::Normal),
        "student_t" | "student-t" | "studentt" | "t" => Ok(InnovationDist::StudentT),
        "hansen_skew_t" | "hansen-skew-t" | "skewt" | "skew_t" | "skew-t" => {
            Ok(InnovationDist::HansenSkewT)
        }
        "ged" | "generalized_error" => Ok(InnovationDist::Ged),
        other => Err(savvy::Error::new(format!(
            "invalid GARCH innovation dist `{other}` (expected 'normal', 'student_t', 'hansen_skew_t', or 'ged')"
        ))),
    }
}

fn parse_vol_forecast_method(
    name: &str,
    n_sims: usize,
    seed: u64,
) -> savvy::Result<VolForecastMethod> {
    match name.to_ascii_lowercase().as_str() {
        "analytic" | "analytical" => Ok(VolForecastMethod::Analytic),
        "simulation" | "sim" | "mc" => Ok(VolForecastMethod::Simulation { n_sims, seed }),
        "bootstrap" | "boot" | "fhs" => Ok(VolForecastMethod::Bootstrap { n_sims, seed }),
        other => Err(savvy::Error::new(format!(
            "invalid GARCH forecast_method `{other}` (expected 'analytic', 'simulation', or 'bootstrap')"
        ))),
    }
}

fn parse_mcs_stat(name: &str) -> savvy::Result<McsStat> {
    match name.to_ascii_lowercase().as_str() {
        "range" | "tr" | "r" => Ok(McsStat::Range),
        "max" | "tmax" => Ok(McsStat::Max),
        other => Err(savvy::Error::new(format!(
            "invalid MCS stat `{other}` (expected 'range' or 'max')"
        ))),
    }
}

// ============================================================================
// Result struct -> R list converters
// ============================================================================

fn ar_estimate_to_r(res: ArEstimate) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "rho", OwnedRealSexp::try_from_slice(&res.rho)?)?;
    out.set_name_and_value(1, "sigma", OwnedRealSexp::try_from_scalar(res.sigma)?)?;
    out.set_name_and_value(2, "mean", OwnedRealSexp::try_from_scalar(res.mean)?)?;
    out.set_name_and_value(3, "pacf", OwnedRealSexp::try_from_slice(&res.pacf)?)?;
    out.set_name_and_value(
        4,
        "order",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.order))?,
    )?;
    out.set_name_and_value(
        5,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

fn coint_reg_fit_to_r(fit: CointRegFit) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(19, true)?;
    out.set_name_and_value(0, "method", OwnedStringSexp::try_from_scalar(&fit.method)?)?;
    out.set_name_and_value(
        1,
        "coefficients",
        OwnedRealSexp::try_from_slice(&fit.coefficients)?,
    )?;
    out.set_name_and_value(
        2,
        "coint_vector",
        OwnedRealSexp::try_from_slice(&fit.coint_vector)?,
    )?;
    out.set_name_and_value(
        3,
        "det_coefficients",
        OwnedRealSexp::try_from_slice(&fit.det_coefficients)?,
    )?;
    out.set_name_and_value(4, "vcov", mat_to_r_matrix(fit.vcov.as_ref(), None, None)?)?;
    out.set_name_and_value(
        5,
        "std_errors",
        OwnedRealSexp::try_from_slice(&fit.std_errors)?,
    )?;
    out.set_name_and_value(6, "z_values", OwnedRealSexp::try_from_slice(&fit.z_values)?)?;
    out.set_name_and_value(7, "p_values", OwnedRealSexp::try_from_slice(&fit.p_values)?)?;
    out.set_name_and_value(8, "conf_int", conf_ints_to_r_matrix(&fit.conf_int, None)?)?;
    out.set_name_and_value(
        9,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(
        10,
        "long_run_variance",
        OwnedRealSexp::try_from_scalar(fit.long_run_variance)?,
    )?;
    out.set_name_and_value(
        11,
        "bandwidth",
        OwnedRealSexp::try_from_scalar(fit.bandwidth)?,
    )?;
    out.set_name_and_value(
        12,
        "kernel",
        OwnedStringSexp::try_from_scalar(hac_kernel_label(fit.kernel))?,
    )?;
    out.set_name_and_value(
        13,
        "trend",
        OwnedStringSexp::try_from_scalar(coint_trend_label(fit.trend))?,
    )?;
    out.set_name_and_value(14, "lags", opt_usize_to_sexp(fit.lags)?)?;
    out.set_name_and_value(15, "leads", opt_usize_to_sexp(fit.leads)?)?;
    out.set_name_and_value(
        16,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        17,
        "n_coint_vars",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_coint_vars))?,
    )?;
    out.set_name_and_value(
        18,
        "r_squared",
        OwnedRealSexp::try_from_scalar(fit.r_squared)?,
    )?;
    Ok(out.into())
}

fn decompose_result_to_r(res: DecomposeResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "trend", OwnedRealSexp::try_from_slice(&res.trend)?)?;
    out.set_name_and_value(1, "seasonal", OwnedRealSexp::try_from_slice(&res.seasonal)?)?;
    out.set_name_and_value(2, "resid", OwnedRealSexp::try_from_slice(&res.resid)?)?;
    out.set_name_and_value(3, "weights", OwnedRealSexp::try_from_slice(&res.weights)?)?;
    Ok(out.into())
}

fn trend_cycle_to_r(res: TrendCycleResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(0, "trend", OwnedRealSexp::try_from_slice(&res.trend)?)?;
    out.set_name_and_value(1, "cycle", OwnedRealSexp::try_from_slice(&res.cycle)?)?;
    Ok(out.into())
}

fn spectral_to_r(res: SpectralDensity) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(2, true)?;
    out.set_name_and_value(
        0,
        "frequencies",
        OwnedRealSexp::try_from_slice(&res.frequencies)?,
    )?;
    out.set_name_and_value(1, "psd", OwnedRealSexp::try_from_slice(&res.psd)?)?;
    Ok(out.into())
}

fn forecast_result_to_r(fc: ForecastResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&fc.mean)?)?;
    out.set_name_and_value(1, "se", OwnedRealSexp::try_from_slice(&fc.std_errors)?)?;
    out.set_name_and_value(2, "lower", OwnedRealSexp::try_from_slice(&fc.lower)?)?;
    out.set_name_and_value(3, "upper", OwnedRealSexp::try_from_slice(&fc.upper)?)?;
    out.set_name_and_value(4, "alpha", OwnedRealSexp::try_from_scalar(fc.alpha)?)?;
    out.set_name_and_value(5, "level", OwnedRealSexp::try_from_scalar(1.0 - fc.alpha)?)?;
    Ok(out.into())
}

fn ss_forecast_to_r(fc: StateSpaceForecast) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "mean", mat_to_r_matrix(fc.mean.as_ref(), None, None)?)?;
    out.set_name_and_value(1, "covs", vec_mat_to_r_array(&fc.covs)?)?;
    out.set_name_and_value(2, "state_means", rows_to_r_matrix(&fc.state_means)?)?;
    out.set_name_and_value(3, "state_covs", vec_mat_to_r_array(&fc.state_covs)?)?;
    Ok(out.into())
}

fn kalman_filter_to_r(
    res: KalmanFilterResult,
    forecast: Option<StateSpaceForecast>,
) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(12, true)?;
    out.set_name_and_value(
        0,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(res.log_likelihood)?,
    )?;
    out.set_name_and_value(
        1,
        "n_obs_valid",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs_valid))?,
    )?;
    out.set_name_and_value(
        2,
        "predicted_states",
        rows_to_r_matrix(&res.predicted_states)?,
    )?;
    out.set_name_and_value(
        3,
        "predicted_covs",
        vec_mat_to_r_array(&res.predicted_covs)?,
    )?;
    out.set_name_and_value(
        4,
        "filtered_states",
        rows_to_r_matrix(&res.filtered_states)?,
    )?;
    out.set_name_and_value(5, "filtered_covs", vec_mat_to_r_array(&res.filtered_covs)?)?;
    out.set_name_and_value(
        6,
        "next_state",
        OwnedRealSexp::try_from_slice(&res.next_state)?,
    )?;
    out.set_name_and_value(
        7,
        "next_cov",
        mat_to_r_matrix(res.next_cov.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(8, "innovations", rows_to_r_matrix(&res.innovations)?)?;
    out.set_name_and_value(
        9,
        "innovation_covs",
        vec_mat_to_r_array(&res.innovation_covs)?,
    )?;
    out.set_name_and_value(
        10,
        "standardized_innovations",
        rows_to_r_matrix(&res.standardized_innovations)?,
    )?;
    match forecast {
        Some(fc) => out.set_name_and_value(11, "forecast", ss_forecast_to_r(fc)?)?,
        None => out.set_name_and_value(11, "forecast", NullSexp)?,
    }
    Ok(out.into())
}

fn irf_result_to_r(irf: IrfResult) -> savvy::Result<Sexp> {
    let k = irf.n_vars;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "responses", vec_mat_to_r_array(&irf.responses)?)?;
    match irf.lower {
        Some(rows) => out.set_name_and_value(1, "lower", irf_bounds_to_r_array(&rows, k)?)?,
        None => out.set_name_and_value(1, "lower", NullSexp)?,
    }
    match irf.upper {
        Some(rows) => out.set_name_and_value(2, "upper", irf_bounds_to_r_array(&rows, k)?)?,
        None => out.set_name_and_value(2, "upper", NullSexp)?,
    }
    out.set_name_and_value(3, "orthogonalized", scalar_bool(irf.orthogonalized)?)?;
    out.set_name_and_value(
        4,
        "n_vars",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(k))?,
    )?;
    Ok(out.into())
}

fn granger_result_to_r(
    g: GrangerResult,
    caused: &[usize],
    causing: &[usize],
) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "caused", usize_vec_to_r_1based_sexp(caused)?)?;
    out.set_name_and_value(1, "causing", usize_vec_to_r_1based_sexp(causing)?)?;
    out.set_name_and_value(
        2,
        "wald_statistic",
        OwnedRealSexp::try_from_scalar(g.wald_statistic)?,
    )?;
    out.set_name_and_value(
        3,
        "wald_p_value",
        OwnedRealSexp::try_from_scalar(g.wald_p_value)?,
    )?;
    out.set_name_and_value(
        4,
        "f_statistic",
        OwnedRealSexp::try_from_scalar(g.f_statistic)?,
    )?;
    out.set_name_and_value(5, "f_p_value", OwnedRealSexp::try_from_scalar(g.f_p_value)?)?;
    out.set_name_and_value(
        6,
        "df_num",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(g.df_num))?,
    )?;
    out.set_name_and_value(
        7,
        "df_denom",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(g.df_denom))?,
    )?;
    Ok(out.into())
}

type GrangerEntry = (Vec<usize>, Vec<usize>, GrangerResult);

fn var_fit_to_r(
    fit: VarFit,
    forecast: Option<VarForecast>,
    irf: Option<IrfResult>,
    oirf: Option<IrfResult>,
    fevd: Option<Vec<Mat<f64>>>,
    granger: Option<Vec<GrangerEntry>>,
) -> savvy::Result<Sexp> {
    let trend_str = match fit.trend {
        VarTrend::None => "n",
        VarTrend::Const => "c",
        VarTrend::ConstTrend => "ct",
    };
    let eig_re: Vec<f64> = fit.companion_eigenvalues.iter().map(|c| c.re).collect();
    let eig_im: Vec<f64> = fit.companion_eigenvalues.iter().map(|c| c.im).collect();

    let mut out = OwnedListSexp::new(28, true)?;
    out.set_name_and_value(
        0,
        "n_vars",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_vars))?,
    )?;
    out.set_name_and_value(
        1,
        "lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.lags))?,
    )?;
    out.set_name_and_value(2, "trend", OwnedStringSexp::try_from_scalar(trend_str)?)?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        4,
        "df_resid",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.df_resid))?,
    )?;
    out.set_name_and_value(
        5,
        "intercept",
        opt_real_vec_to_sexp(fit.intercept.as_deref())?,
    )?;
    out.set_name_and_value(
        6,
        "trend_coefs",
        opt_real_vec_to_sexp(fit.trend_coefs.as_deref())?,
    )?;
    out.set_name_and_value(7, "coefs_ar", vec_mat_to_r_array(&fit.coefs_ar)?)?;
    out.set_name_and_value(
        8,
        "coef_matrix",
        mat_to_r_matrix(fit.coef_matrix.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        9,
        "ztz_inv",
        mat_to_r_matrix(fit.ztz_inv.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        10,
        "sigma",
        mat_to_r_matrix(fit.sigma.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        11,
        "sigma_mle",
        mat_to_r_matrix(fit.sigma_mle.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        12,
        "residuals",
        mat_to_r_matrix(fit.residuals.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        13,
        "companion_eigenvalues_re",
        OwnedRealSexp::try_from_slice(&eig_re)?,
    )?;
    out.set_name_and_value(
        14,
        "companion_eigenvalues_im",
        OwnedRealSexp::try_from_slice(&eig_im)?,
    )?;
    out.set_name_and_value(
        15,
        "max_modulus",
        OwnedRealSexp::try_from_scalar(fit.max_modulus)?,
    )?;
    out.set_name_and_value(16, "is_stable", scalar_bool(fit.is_stable)?)?;
    out.set_name_and_value(
        17,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(18, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(19, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(20, "hqic", OwnedRealSexp::try_from_scalar(fit.hqic)?)?;
    out.set_name_and_value(21, "fpe", OwnedRealSexp::try_from_scalar(fit.fpe)?)?;
    match forecast {
        Some(fc) => {
            let mut flist = OwnedListSexp::new(2, true)?;
            flist.set_name_and_value(0, "mean", mat_to_r_matrix(fc.mean.as_ref(), None, None)?)?;
            flist.set_name_and_value(1, "covs", vec_mat_to_r_array(&fc.covs)?)?;
            out.set_name_and_value(22, "forecast", flist)?;
        }
        None => out.set_name_and_value(22, "forecast", NullSexp)?,
    }
    match irf {
        Some(r) => out.set_name_and_value(23, "irf", irf_result_to_r(r)?)?,
        None => out.set_name_and_value(23, "irf", NullSexp)?,
    }
    match oirf {
        Some(r) => out.set_name_and_value(24, "oirf", irf_result_to_r(r)?)?,
        None => out.set_name_and_value(24, "oirf", NullSexp)?,
    }
    match fevd {
        Some(mats) => out.set_name_and_value(25, "fevd", vec_mat_to_r_array(&mats)?)?,
        None => out.set_name_and_value(25, "fevd", NullSexp)?,
    }
    match granger {
        Some(items) => {
            let mut glist = OwnedListSexp::new(items.len(), false)?;
            for (idx, (caused, causing, gres)) in items.into_iter().enumerate() {
                glist.set_value(idx, granger_result_to_r(gres, &caused, &causing)?)?;
            }
            out.set_name_and_value(26, "granger", glist)?;
        }
        None => out.set_name_and_value(26, "granger", NullSexp)?,
    }
    out.set_name_and_value(
        27,
        "var_dim",
        OwnedIntegerSexp::try_from_slice([usize_to_i32(fit.n_obs), usize_to_i32(fit.n_vars)])?,
    )?;
    Ok(out.into())
}

fn garch_fit_to_r(fit: GarchFit, forecast: Option<GarchForecast>) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(21, true)?;
    out.set_name_and_value(
        0,
        "param_names",
        OwnedStringSexp::try_from_slice(&fit.param_names)?,
    )?;
    out.set_name_and_value(1, "params", named_real_vec(&fit.params, &fit.param_names)?)?;
    out.set_name_and_value(
        2,
        "mean_params",
        OwnedRealSexp::try_from_slice(&fit.mean_params)?,
    )?;
    out.set_name_and_value(
        3,
        "vol_params",
        OwnedRealSexp::try_from_slice(&fit.vol_params)?,
    )?;
    out.set_name_and_value(
        4,
        "dist_params",
        OwnedRealSexp::try_from_slice(&fit.dist_params)?,
    )?;
    out.set_name_and_value(
        5,
        "robust_std_errors",
        named_real_vec(&fit.robust_std_errors, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        6,
        "classical_std_errors",
        named_real_vec(&fit.classical_std_errors, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        7,
        "t_values",
        named_real_vec(&fit.t_values, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        8,
        "p_values",
        named_real_vec(&fit.p_values, &fit.param_names)?,
    )?;
    out.set_name_and_value(
        9,
        "vcov_robust",
        mat_to_r_matrix(
            fit.vcov_robust.as_ref(),
            Some(&fit.param_names),
            Some(&fit.param_names),
        )?,
    )?;
    out.set_name_and_value(
        10,
        "vcov_classical",
        mat_to_r_matrix(
            fit.vcov_classical.as_ref(),
            Some(&fit.param_names),
            Some(&fit.param_names),
        )?,
    )?;
    out.set_name_and_value(
        11,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(12, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(13, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(
        14,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        15,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(
        16,
        "conditional_volatility",
        OwnedRealSexp::try_from_slice(&fit.conditional_volatility)?,
    )?;
    out.set_name_and_value(
        17,
        "standardized_residuals",
        OwnedRealSexp::try_from_slice(&fit.standardized_residuals)?,
    )?;
    out.set_name_and_value(
        18,
        "backcast_variance",
        OwnedRealSexp::try_from_scalar(fit.backcast_variance)?,
    )?;
    out.set_name_and_value(19, "converged", scalar_bool(fit.converged)?)?;
    match forecast {
        Some(fc) => {
            let mut flist = OwnedListSexp::new(3, true)?;
            flist.set_name_and_value(
                0,
                "variance",
                OwnedRealSexp::try_from_slice(&fc.variance)?,
            )?;
            flist.set_name_and_value(
                1,
                "volatility",
                OwnedRealSexp::try_from_slice(&fc.volatility)?,
            )?;
            flist.set_name_and_value(2, "mean", OwnedRealSexp::try_from_slice(&fc.mean)?)?;
            out.set_name_and_value(20, "forecast", flist)?;
        }
        None => out.set_name_and_value(20, "forecast", NullSexp)?,
    }
    Ok(out.into())
}

fn extract_1based_col_indices(sexp: Sexp, name: &str, n_vars: usize) -> savvy::Result<Vec<usize>> {
    let raw = validate_nonneg_usize_sexp(sexp, name)?;
    if raw.is_empty() {
        return Err(savvy::Error::new(format!("`{name}` must not be empty")));
    }
    let mut out = Vec::with_capacity(raw.len());
    for v in raw {
        if v == 0 || v > n_vars {
            return Err(savvy::Error::new(format!(
                "`{name}` indices must be 1-based in 1..={n_vars}, got {v}"
            )));
        }
        out.push(v - 1);
    }
    Ok(out)
}

type GrangerPairList = Vec<(Vec<usize>, Vec<usize>)>;

fn extract_granger_pairs(
    pairs: Option<ListSexp>,
    n_vars: usize,
) -> savvy::Result<Option<GrangerPairList>> {
    let list = match pairs {
        Some(l) => l,
        None => return Ok(None),
    };
    if list.is_empty() {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(list.len());
    for (idx, (_, elem)) in list.iter().enumerate() {
        let pair_list = ListSexp::try_from(elem).map_err(|_| {
            savvy::Error::new(format!(
                "granger_pairs[[{}]] must be a 2-element list(caused = ..., causing = ...)",
                idx + 1
            ))
        })?;
        let mut caused_opt: Option<Sexp> = None;
        let mut causing_opt: Option<Sexp> = None;
        for (nm, val) in pair_list.iter() {
            match nm {
                "caused" => caused_opt = Some(val),
                "causing" => causing_opt = Some(val),
                _ => {}
            }
        }
        let caused_sexp = match caused_opt {
            Some(v) => v,
            None => pair_list.get_by_index(0).ok_or_else(|| {
                savvy::Error::new(format!("granger_pairs[[{}]] missing `caused`", idx + 1))
            })?,
        };
        let causing_sexp = match causing_opt {
            Some(v) => v,
            None => pair_list.get_by_index(1).ok_or_else(|| {
                savvy::Error::new(format!("granger_pairs[[{}]] missing `causing`", idx + 1))
            })?,
        };
        let caused = extract_1based_col_indices(caused_sexp, "caused", n_vars)?;
        let causing = extract_1based_col_indices(causing_sexp, "causing", n_vars)?;
        out.push((caused, causing));
    }
    Ok(Some(out))
}

// ============================================================================
// ARIMA / SARIMAX & Auto-ARIMA Handle
// ============================================================================

fn arima_summary_table(fit: &ArimaFit) -> SummaryTable {
    let mut tbl = SummaryTable::new(format!(
        "ARIMA({}, {}, {}) Results",
        fit.order.p, fit.order.d, fit.order.q
    ));
    tbl.metadata
        .push(("Observations".to_owned(), format!("{}", fit.n_obs)));
    tbl.metadata.push((
        "Log-Likelihood".to_owned(),
        format!("{:.4}", fit.log_likelihood),
    ));
    tbl.metadata
        .push(("AIC".to_owned(), format!("{:.4}", fit.aic)));
    tbl.metadata
        .push(("AICc".to_owned(), format!("{:.4}", fit.aicc)));
    tbl.metadata
        .push(("BIC".to_owned(), format!("{:.4}", fit.bic)));
    tbl.metadata
        .push(("Sigma2".to_owned(), format!("{:.6}", fit.sigma2)));
    tbl.metadata
        .push(("Converged".to_owned(), format!("{}", fit.converged)));

    let z95 = norm_isf(0.025);
    for i in 0..fit.params.len() {
        let est = fit.params[i];
        let se = fit.std_errors.get(i).copied().unwrap_or(0.0);
        let z = fit.z_values.get(i).copied().unwrap_or(0.0);
        let p = fit.p_values.get(i).copied().unwrap_or(1.0);
        let ci = ConfInt::new(est - z95 * se, est + z95 * se, 0.95).unwrap_or(ConfInt {
            lower: est,
            upper: est,
            level: 0.95,
        });
        tbl.rows.push(CoefficientRow {
            name: fit
                .param_names
                .get(i)
                .cloned()
                .unwrap_or_else(|| format!("param_{i}")),
            estimate: est,
            std_error: se,
            statistic: z,
            p_value: p,
            conf_int: ci,
        });
    }
    tbl
}

#[savvy]
struct ArimaHandle {
    fit: ArimaFit,
    y_len: usize,
}

#[savvy]
impl ArimaHandle {
    fn fit(
        y: RealSexp,
        p: i32,
        d: i32,
        q: i32,
        sp: i32,
        sd: i32,
        sq: i32,
        period: i32,
        enforce_stationarity: bool,
        include_constant: Option<bool>,
        exog: Option<RealSexp>,
        max_iter: Option<i32>,
        compute_se: Option<bool>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let order = ArimaOrder::new(
            validate_nonneg_usize(p, "p")?,
            validate_nonneg_usize(d, "d")?,
            validate_nonneg_usize(q, "q")?,
        );
        let seasonal = SeasonalOrder::new(
            validate_nonneg_usize(sp, "sp")?,
            validate_nonneg_usize(sd, "sd")?,
            validate_nonneg_usize(sq, "sq")?,
            validate_nonneg_usize(period, "period")?,
        );
        let exog_ref = match exog.as_ref() {
            Some(ex) => Some(real_matrix_as_mat_ref(ex, "exog")?),
            None => None,
        };
        let default_cfg = ArimaConfig::default();
        let cfg = ArimaConfig {
            include_constant,
            enforce_stationarity,
            max_iter: match max_iter {
                Some(v) => validate_positive_usize(v, "max_iter")?,
                None => default_cfg.max_iter,
            },
            compute_se: compute_se.unwrap_or(default_cfg.compute_se),
        };
        let fit = ArimaModel::fit(ys, order, seasonal, exog_ref, &cfg).map_err(so_err)?;
        Ok(Self {
            fit,
            y_len: ys.len(),
        })
    }

    fn fit_auto(
        y: RealSexp,
        max_p: i32,
        max_d: i32,
        max_q: i32,
        period: i32,
        max_sp: i32,
        max_sd: i32,
        max_sq: i32,
        criterion: &str,
        max_models: i32,
        d: Option<i32>,
        sd: Option<i32>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let cfg = AutoArimaConfig {
            max_p: validate_nonneg_usize(max_p, "max_p")?,
            max_d: validate_nonneg_usize(max_d, "max_d")?,
            max_q: validate_nonneg_usize(max_q, "max_q")?,
            d: parse_opt_nonneg_usize(d, "d")?,
            period: validate_nonneg_usize(period, "period")?,
            max_sp: validate_nonneg_usize(max_sp, "max_sp")?,
            max_sd: validate_nonneg_usize(max_sd, "max_sd")?,
            max_sq: validate_nonneg_usize(max_sq, "max_sq")?,
            sd: parse_opt_nonneg_usize(sd, "sd")?,
            criterion: parse_auto_arima_criterion(criterion)?,
            max_models: validate_positive_usize(max_models, "max_models")?,
        };
        let fit = AutoArima::fit(ys, &cfg).map_err(so_err)?;
        Ok(Self {
            fit,
            y_len: ys.len(),
        })
    }

    fn coef(&self) -> savvy::Result<Sexp> {
        named_real_vec(&self.fit.params, &self.fit.param_names)
    }

    fn ar_coefs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.ar_coefs)?.into())
    }

    fn ma_coefs(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.ma_coefs)?.into())
    }

    fn vcov_matrix(&self) -> savvy::Result<Sexp> {
        mat_to_r_matrix(
            self.fit.vcov.as_ref(),
            Some(&self.fit.param_names),
            Some(&self.fit.param_names),
        )
    }

    fn coef_table(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
            .collect();

        let mut out = OwnedListSexp::new(8, true)?;
        out.set_name_and_value(
            0,
            "term",
            OwnedStringSexp::try_from_slice(&self.fit.param_names)?,
        )?;
        out.set_name_and_value(
            1,
            "estimate",
            OwnedRealSexp::try_from_slice(&self.fit.params)?,
        )?;
        out.set_name_and_value(
            2,
            "std_error",
            OwnedRealSexp::try_from_slice(&self.fit.std_errors)?,
        )?;
        out.set_name_and_value(
            3,
            "statistic",
            OwnedRealSexp::try_from_slice(&self.fit.z_values)?,
        )?;
        out.set_name_and_value(
            4,
            "p_value",
            OwnedRealSexp::try_from_slice(&self.fit.p_values)?,
        )?;
        out.set_name_and_value(5, "conf_low", OwnedRealSexp::try_from_slice(&lower)?)?;
        out.set_name_and_value(6, "conf_high", OwnedRealSexp::try_from_slice(&upper)?)?;
        out.set_name_and_value(
            7,
            "vcov_kind",
            OwnedStringSexp::try_from_scalar("Observed Hessian MLE")?,
        )?;
        Ok(out.into())
    }

    fn confint(&self, level: f64) -> savvy::Result<Sexp> {
        let alpha = level_to_alpha(level)?;
        let z_crit = norm_isf(0.5 * alpha);
        let lower: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b - z_crit * se)
            .collect();
        let upper: Vec<f64> = self
            .fit
            .params
            .iter()
            .zip(self.fit.std_errors.iter())
            .map(|(&b, &se)| b + z_crit * se)
            .collect();
        confint_matrix(&self.fit.param_names, &lower, &upper, level)
    }

    fn residuals(&self) -> savvy::Result<Sexp> {
        Ok(OwnedRealSexp::try_from_slice(&self.fit.residuals)?.into())
    }

    fn forecast(
        &self,
        steps: i32,
        level: f64,
        exog_future: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let h = validate_positive_usize(steps, "h")?;
        let alpha = level_to_alpha(level)?;
        let exog_fut_ref = match exog_future.as_ref() {
            Some(ex) => Some(real_matrix_as_mat_ref(ex, "exog_future")?),
            None => None,
        };
        let fc = self.fit.forecast(h, exog_fut_ref, alpha).map_err(so_err)?;

        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&fc.mean)?)?;
        out.set_name_and_value(1, "se", OwnedRealSexp::try_from_slice(&fc.std_errors)?)?;
        out.set_name_and_value(2, "lower", OwnedRealSexp::try_from_slice(&fc.lower)?)?;
        out.set_name_and_value(3, "upper", OwnedRealSexp::try_from_slice(&fc.upper)?)?;
        out.set_name_and_value(4, "level", OwnedRealSexp::try_from_scalar(level)?)?;
        Ok(out.into())
    }

    fn diagnostics(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(11, true)?;
        out.set_name_and_value(
            0,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.n_obs))?,
        )?;
        out.set_name_and_value(
            1,
            "y_len",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.y_len))?,
        )?;
        out.set_name_and_value(
            2,
            "n_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.fit.params.len()))?,
        )?;
        out.set_name_and_value(
            3,
            "sigma2",
            OwnedRealSexp::try_from_scalar(self.fit.sigma2)?,
        )?;
        out.set_name_and_value(
            4,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(self.fit.log_likelihood)?,
        )?;
        out.set_name_and_value(5, "aic", OwnedRealSexp::try_from_scalar(self.fit.aic)?)?;
        out.set_name_and_value(6, "aicc", OwnedRealSexp::try_from_scalar(self.fit.aicc)?)?;
        out.set_name_and_value(7, "bic", OwnedRealSexp::try_from_scalar(self.fit.bic)?)?;
        out.set_name_and_value(8, "converged", scalar_bool(self.fit.converged)?)?;
        out.set_name_and_value(
            9,
            "order",
            OwnedIntegerSexp::try_from_slice([
                usize_to_i32(self.fit.order.p),
                usize_to_i32(self.fit.order.d),
                usize_to_i32(self.fit.order.q),
            ])?,
        )?;
        out.set_name_and_value(
            10,
            "seasonal",
            OwnedIntegerSexp::try_from_slice([
                usize_to_i32(self.fit.seasonal.p),
                usize_to_i32(self.fit.seasonal.d),
                usize_to_i32(self.fit.seasonal.q),
                usize_to_i32(self.fit.seasonal.period),
            ])?,
        )?;
        Ok(out.into())
    }

    fn summary_text(&self) -> savvy::Result<Sexp> {
        let tbl = arima_summary_table(&self.fit);
        Ok(OwnedStringSexp::try_from_scalar(tbl.to_string())?.into())
    }
}

// ============================================================================
// 1. Autocorrelation, Diagnostic, Unit-Root & Cointegration Tests
// ============================================================================

#[savvy]
fn rs_tsa_adf_test(
    x: RealSexp,
    trend: &str,
    lag_rule: &str,
    max_lags: Option<i32>,
    fixed_lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let adf_trend = parse_adf_trend(trend)?;
    let rule = parse_lag_selection(lag_rule, max_lags, fixed_lags)?;

    let res = adf_test(xs, adf_trend, rule).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "used_lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.used_lags))?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(4, "critical_values", crit_values_to_r(res.critical_values)?)?;
    out.set_name_and_value(5, "ic_best", opt_f64_to_sexp(res.ic_best)?)?;
    out.set_name_and_value(
        6,
        "trend",
        OwnedStringSexp::try_from_scalar(format!("{:?}", res.trend))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_acf(x: RealSexp, nlags: i32, adjusted: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let k = validate_nonneg_usize(nlags, "nlags")?;
    let res = acf(xs, k, adjusted).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "values", OwnedRealSexp::try_from_slice(&res.values)?)?;
    out.set_name_and_value(
        1,
        "std_errors",
        OwnedRealSexp::try_from_slice(&res.std_errors)?,
    )?;
    out.set_name_and_value(
        2,
        "conf_int_lower",
        OwnedRealSexp::try_from_slice(&res.conf_int_lower)?,
    )?;
    out.set_name_and_value(
        3,
        "conf_int_upper",
        OwnedRealSexp::try_from_slice(&res.conf_int_upper)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_pacf(x: RealSexp, nlags: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let k = validate_nonneg_usize(nlags, "nlags")?;
    let vals = pacf(xs, k).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_tsa_ccf(x: RealSexp, y: RealSexp, nlags: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let k = validate_nonneg_usize(nlags, "nlags")?;
    let vals = ccf(xs, ys, k).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_tsa_ljung_box_test(x: RealSexp, lags: i32, model_df: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let k = validate_positive_usize(lags, "lags")?;
    let df = validate_nonneg_usize(model_df, "model_df")?;
    let ht = ljung_box_test(xs, k, df).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_tsa_box_pierce_test(x: RealSexp, lags: i32, model_df: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let k = validate_positive_usize(lags, "lags")?;
    let df = validate_nonneg_usize(model_df, "model_df")?;
    let ht = box_pierce_test(xs, k, df).map_err(so_err)?;
    hypothesis_test_to_r(ht)
}

#[savvy]
fn rs_tsa_arch_lm_test(resid: RealSexp, lags: i32) -> savvy::Result<Sexp> {
    let rs = validate_finite_real_slice("resid", resid.as_slice())?;
    let k = validate_positive_usize(lags, "lags")?;
    let res = arch_lm_test(rs, k).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "lm_statistic",
        OwnedRealSexp::try_from_scalar(res.lm_statistic)?,
    )?;
    out.set_name_and_value(
        1,
        "lm_p_value",
        OwnedRealSexp::try_from_scalar(res.lm_p_value)?,
    )?;
    out.set_name_and_value(
        2,
        "f_statistic",
        OwnedRealSexp::try_from_scalar(res.f_statistic)?,
    )?;
    out.set_name_and_value(
        3,
        "f_p_value",
        OwnedRealSexp::try_from_scalar(res.f_p_value)?,
    )?;
    out.set_name_and_value(
        4,
        "lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.lags))?,
    )?;
    out.set_name_and_value(
        5,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_kpss_test(x: RealSexp, trend: &str, lags: Option<i32>) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let tr = parse_kpss_trend(trend)?;
    let lag_opt = parse_opt_nonneg_usize(lags, "lags")?;
    let res = kpss_test(xs, tr, lag_opt).map_err(so_err)?;
    let tr_str = match res.trend {
        KpssTrend::Level => "c",
        KpssTrend::Trend => "ct",
    };

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "used_lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.used_lags))?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        4,
        "critical_values",
        kpss_crit_values_to_r(res.critical_values)?,
    )?;
    out.set_name_and_value(5, "trend", OwnedStringSexp::try_from_scalar(tr_str)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_phillips_perron_test(x: RealSexp, trend: &str, lags: Option<i32>) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let tr = parse_adf_trend(trend)?;
    let lag_opt = parse_opt_nonneg_usize(lags, "lags")?;
    let res = phillips_perron_test(xs, tr, lag_opt).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "z_t", OwnedRealSexp::try_from_scalar(res.z_t)?)?;
    out.set_name_and_value(1, "z_alpha", OwnedRealSexp::try_from_scalar(res.z_alpha)?)?;
    out.set_name_and_value(2, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        3,
        "used_lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.used_lags))?,
    )?;
    out.set_name_and_value(
        4,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(5, "critical_values", crit_values_to_r(res.critical_values)?)?;
    out.set_name_and_value(
        6,
        "trend",
        OwnedStringSexp::try_from_scalar(adf_trend_label(res.trend))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_df_gls_test(
    x: RealSexp,
    trend: &str,
    lag_rule: &str,
    max_lags: Option<i32>,
    fixed_lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let tr = parse_dfgls_trend(trend)?;
    let rule = parse_lag_selection(lag_rule, max_lags, fixed_lags)?;
    let res = df_gls_test(xs, tr, rule).map_err(so_err)?;
    let tr_str = match res.trend {
        DfGlsTrend::Const => "c",
        DfGlsTrend::ConstTrend => "ct",
    };

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "used_lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.used_lags))?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(4, "critical_values", crit_values_to_r(res.critical_values)?)?;
    out.set_name_and_value(5, "trend", OwnedStringSexp::try_from_scalar(tr_str)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_zivot_andrews_test(
    x: RealSexp,
    break_kind: &str,
    lag_rule: &str,
    trim: f64,
    max_lags: Option<i32>,
    fixed_lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let bk = parse_za_break(break_kind)?;
    let rule = parse_lag_selection(lag_rule, max_lags, fixed_lags)?;
    let trim_v = validate_scalar_f64(trim, "trim")?;
    let res = zivot_andrews_test(xs, bk, rule, trim_v).map_err(so_err)?;
    let bk_str = match res.break_kind {
        ZaBreak::Const => "c",
        ZaBreak::Trend => "t",
        ZaBreak::Both => "both",
    };

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(
        1,
        "break_index",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.break_index.saturating_add(1)))?,
    )?;
    out.set_name_and_value(
        2,
        "used_lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.used_lags))?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(4, "critical_values", crit_values_to_r(res.critical_values)?)?;
    out.set_name_and_value(5, "break_kind", OwnedStringSexp::try_from_scalar(bk_str)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_variance_ratio_test(x: RealSexp, period: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let q = validate_positive_usize(period, "period")?;
    let res = variance_ratio_test(xs, q).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "ratio", OwnedRealSexp::try_from_scalar(res.ratio)?)?;
    out.set_name_and_value(
        1,
        "z_homoskedastic",
        OwnedRealSexp::try_from_scalar(res.z_homoskedastic)?,
    )?;
    out.set_name_and_value(
        2,
        "p_homoskedastic",
        OwnedRealSexp::try_from_scalar(res.p_homoskedastic)?,
    )?;
    out.set_name_and_value(
        3,
        "z_heteroskedastic",
        OwnedRealSexp::try_from_scalar(res.z_heteroskedastic)?,
    )?;
    out.set_name_and_value(
        4,
        "p_heteroskedastic",
        OwnedRealSexp::try_from_scalar(res.p_heteroskedastic)?,
    )?;
    out.set_name_and_value(
        5,
        "period",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.period))?,
    )?;
    out.set_name_and_value(
        6,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_engle_granger_test(
    y: RealSexp,
    x: RealSexp,
    trend: &str,
    lag_rule: &str,
    max_lags: Option<i32>,
    fixed_lags: Option<i32>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let xref = real_matrix_as_mat_ref(&x, "x")?;
    let tr = parse_adf_trend(trend)?;
    let rule = parse_lag_selection(lag_rule, max_lags, fixed_lags)?;
    let res = engle_granger_test(ys, xref, tr, rule).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(2, "critical_values", crit_values_to_r(res.critical_values)?)?;
    out.set_name_and_value(
        3,
        "coint_coefficients",
        OwnedRealSexp::try_from_slice(&res.coint_coefficients)?,
    )?;
    out.set_name_and_value(
        4,
        "residuals",
        OwnedRealSexp::try_from_slice(&res.residuals)?,
    )?;
    out.set_name_and_value(
        5,
        "used_lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.used_lags))?,
    )?;
    out.set_name_and_value(
        6,
        "n_vars",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_vars))?,
    )?;
    out.set_name_and_value(
        7,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        8,
        "trend",
        OwnedStringSexp::try_from_scalar(adf_trend_label(res.trend))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_bds_test(
    x: RealSexp,
    max_dim: i32,
    distance: f64,
    epsilon: Option<f64>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let m = validate_positive_usize(max_dim, "max_dim")?;
    let dist = validate_scalar_f64(distance, "distance")?;
    let eps = parse_opt_scalar_f64(epsilon, "epsilon")?;
    let res = bds_test(xs, m, eps, dist).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "dimensions", usize_vec_to_sexp(&res.dimensions)?)?;
    out.set_name_and_value(
        1,
        "statistics",
        OwnedRealSexp::try_from_slice(&res.statistics)?,
    )?;
    out.set_name_and_value(2, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(
        3,
        "correlation_integrals",
        OwnedRealSexp::try_from_slice(&res.correlation_integrals)?,
    )?;
    out.set_name_and_value(4, "epsilon", OwnedRealSexp::try_from_scalar(res.epsilon)?)?;
    out.set_name_and_value(
        5,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_yule_walker(
    x: RealSexp,
    order: i32,
    adjusted: bool,
    demean: bool,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let p = validate_positive_usize(order, "order")?;
    let res = yule_walker(xs, p, adjusted, demean).map_err(so_err)?;
    ar_estimate_to_r(res)
}

#[savvy]
fn rs_tsa_burg(x: RealSexp, order: i32, demean: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let p = validate_positive_usize(order, "order")?;
    let res = burg(xs, p, demean).map_err(so_err)?;
    ar_estimate_to_r(res)
}

#[savvy]
fn rs_tsa_andrews_bandwidth(u: RealSexp, kernel: &str) -> savvy::Result<Sexp> {
    let uref = real_matrix_as_mat_ref(&u, "u")?;
    let kern = parse_hac_kernel(kernel)?;
    let bw = andrews_bandwidth(uref, kern).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(bw)?.into())
}

#[savvy]
fn rs_tsa_phillips_ouliaris_test(
    y: RealSexp,
    x: RealSexp,
    trend: &str,
    test_type: &str,
    kernel: &str,
    bandwidth: Option<f64>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let xref = real_matrix_as_mat_ref(&x, "x")?;
    let tr = parse_coint_trend(trend)?;
    let tt = parse_po_test_type(test_type)?;
    let kern = parse_hac_kernel(kernel)?;
    let bw = parse_opt_scalar_f64(bandwidth, "bandwidth")?;
    let res = phillips_ouliaris_test(ys, xref, tr, tt, kern, bw).map_err(so_err)?;
    let tt_str = match res.test_type {
        PoTestType::Za => "za",
        PoTestType::Zt => "zt",
    };

    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(2, "critical_values", crit_values_to_r(res.critical_values)?)?;
    out.set_name_and_value(3, "test_type", OwnedStringSexp::try_from_scalar(tt_str)?)?;
    out.set_name_and_value(
        4,
        "trend",
        OwnedStringSexp::try_from_scalar(coint_trend_label(res.trend))?,
    )?;
    out.set_name_and_value(
        5,
        "kernel",
        OwnedStringSexp::try_from_scalar(hac_kernel_label(res.kernel))?,
    )?;
    out.set_name_and_value(
        6,
        "bandwidth",
        OwnedRealSexp::try_from_scalar(res.bandwidth)?,
    )?;
    out.set_name_and_value(
        7,
        "coint_coefficients",
        OwnedRealSexp::try_from_slice(&res.coint_coefficients)?,
    )?;
    out.set_name_and_value(
        8,
        "residuals",
        OwnedRealSexp::try_from_slice(&res.residuals)?,
    )?;
    out.set_name_and_value(
        9,
        "n_vars",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_vars))?,
    )?;
    out.set_name_and_value(
        10,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_fit_dols(
    y: RealSexp,
    x: RealSexp,
    trend: &str,
    kernel: &str,
    df_adjust: bool,
    alpha: f64,
    lags: Option<i32>,
    leads: Option<i32>,
    bandwidth: Option<f64>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let xref = real_matrix_as_mat_ref(&x, "x")?;
    let cfg = CointRegConfig {
        trend: parse_coint_trend(trend)?,
        kernel: parse_hac_kernel(kernel)?,
        bandwidth: parse_opt_scalar_f64(bandwidth, "bandwidth")?,
        lags: parse_opt_nonneg_usize(lags, "lags")?,
        leads: parse_opt_nonneg_usize(leads, "leads")?,
        df_adjust,
        alpha: validate_scalar_f64(alpha, "alpha")?,
    };
    let fit = fit_dols(ys, xref, &cfg).map_err(so_err)?;
    coint_reg_fit_to_r(fit)
}

#[savvy]
fn rs_tsa_fit_fmols(
    y: RealSexp,
    x: RealSexp,
    trend: &str,
    kernel: &str,
    df_adjust: bool,
    alpha: f64,
    bandwidth: Option<f64>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let xref = real_matrix_as_mat_ref(&x, "x")?;
    let cfg = CointRegConfig {
        trend: parse_coint_trend(trend)?,
        kernel: parse_hac_kernel(kernel)?,
        bandwidth: parse_opt_scalar_f64(bandwidth, "bandwidth")?,
        lags: None,
        leads: None,
        df_adjust,
        alpha: validate_scalar_f64(alpha, "alpha")?,
    };
    let fit = fit_fmols(ys, xref, &cfg).map_err(so_err)?;
    coint_reg_fit_to_r(fit)
}

#[savvy]
fn rs_tsa_fit_ccr(
    y: RealSexp,
    x: RealSexp,
    trend: &str,
    kernel: &str,
    df_adjust: bool,
    alpha: f64,
    bandwidth: Option<f64>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let xref = real_matrix_as_mat_ref(&x, "x")?;
    let cfg = CointRegConfig {
        trend: parse_coint_trend(trend)?,
        kernel: parse_hac_kernel(kernel)?,
        bandwidth: parse_opt_scalar_f64(bandwidth, "bandwidth")?,
        lags: None,
        leads: None,
        df_adjust,
        alpha: validate_scalar_f64(alpha, "alpha")?,
    };
    let fit = fit_ccr(ys, xref, &cfg).map_err(so_err)?;
    coint_reg_fit_to_r(fit)
}

// ============================================================================
// 2. Decomposition, Macroeconomic Filters & Spectral Density
// ============================================================================

#[savvy]
fn rs_tsa_classical_decompose(x: RealSexp, period: i32, kind: &str) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let p = validate_positive_usize(period, "period")?;
    let dk = parse_decompose_kind(kind)?;
    let res = classical_decompose(xs, p, dk).map_err(so_err)?;
    decompose_result_to_r(res)
}

#[savvy]
fn rs_tsa_stl_decompose(
    x: RealSexp,
    period: i32,
    seasonal: i32,
    seasonal_deg: i32,
    trend_deg: i32,
    low_pass_deg: i32,
    robust: bool,
    trend: Option<i32>,
    low_pass: Option<i32>,
    inner_iter: Option<i32>,
    outer_iter: Option<i32>,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let cfg = StlConfig {
        period: validate_positive_usize(period, "period")?,
        seasonal: validate_positive_usize(seasonal, "seasonal")?,
        trend: parse_opt_positive_usize(trend, "trend")?,
        low_pass: parse_opt_positive_usize(low_pass, "low_pass")?,
        seasonal_deg: validate_nonneg_usize(seasonal_deg, "seasonal_deg")?,
        trend_deg: validate_nonneg_usize(trend_deg, "trend_deg")?,
        low_pass_deg: validate_nonneg_usize(low_pass_deg, "low_pass_deg")?,
        robust,
        inner_iter: parse_opt_nonneg_usize(inner_iter, "inner_iter")?,
        outer_iter: parse_opt_nonneg_usize(outer_iter, "outer_iter")?,
    };
    let res = stl_decompose(xs, &cfg).map_err(so_err)?;
    decompose_result_to_r(res)
}

#[savvy]
fn rs_tsa_mstl_decompose(
    x: RealSexp,
    periods: Sexp,
    iterate: i32,
    robust: bool,
    seasonal: i32,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ps = validate_nonneg_usize_sexp(periods, "periods")?;
    let cfg = MstlConfig {
        iterate: validate_positive_usize(iterate, "iterate")?,
        robust,
        seasonal: validate_positive_usize(seasonal, "seasonal")?,
    };
    let res = mstl_decompose(xs, &ps, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "periods", usize_vec_to_sexp(&res.periods)?)?;
    out.set_name_and_value(1, "trend", OwnedRealSexp::try_from_slice(&res.trend)?)?;
    out.set_name_and_value(2, "seasonals", rows_to_r_matrix(&res.seasonals)?)?;
    out.set_name_and_value(3, "resid", OwnedRealSexp::try_from_slice(&res.resid)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_hp_filter(x: RealSexp, lambda: f64) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lam = validate_scalar_f64(lambda, "lambda")?;
    let res = hp_filter(xs, lam).map_err(so_err)?;
    trend_cycle_to_r(res)
}

#[savvy]
fn rs_tsa_bk_filter(x: RealSexp, low: f64, high: f64, k: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lo = validate_scalar_f64(low, "low")?;
    let hi = validate_scalar_f64(high, "high")?;
    let ku = validate_positive_usize(k, "k")?;
    let vals = bk_filter(xs, lo, hi, ku).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
}

#[savvy]
fn rs_tsa_cf_filter(x: RealSexp, low: f64, high: f64, drift: bool) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let lo = validate_scalar_f64(low, "low")?;
    let hi = validate_scalar_f64(high, "high")?;
    let res = cf_filter(xs, lo, hi, drift).map_err(so_err)?;
    trend_cycle_to_r(res)
}

#[savvy]
fn rs_tsa_hamilton_filter(x: RealSexp, h: i32, p: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let hu = validate_positive_usize(h, "h")?;
    let pu = validate_positive_usize(p, "p")?;
    let res = hamilton_filter(xs, hu, pu).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "trend", OwnedRealSexp::try_from_slice(&res.trend)?)?;
    out.set_name_and_value(1, "cycle", OwnedRealSexp::try_from_slice(&res.cycle)?)?;
    out.set_name_and_value(
        2,
        "coefficients",
        OwnedRealSexp::try_from_slice(&res.coefficients)?,
    )?;
    out.set_name_and_value(
        3,
        "start_index",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.start_index.saturating_add(1)))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_periodogram(x: RealSexp) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let res = periodogram(xs).map_err(so_err)?;
    spectral_to_r(res)
}

#[savvy]
fn rs_tsa_welch_psd(x: RealSexp, nperseg: i32, noverlap: i32) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let nps = validate_positive_usize(nperseg, "nperseg")?;
    let nov = validate_nonneg_usize(noverlap, "noverlap")?;
    let res = welch_psd(xs, nps, nov).map_err(so_err)?;
    spectral_to_r(res)
}

// ============================================================================
// 3. State-Space Kalman Filter / Smoother / Simulation Smoother, UCM & DFM
// ============================================================================

#[savvy]
fn rs_tsa_kalman_filter(
    y: RealSexp,
    z: Sexp,
    t_mat: Sexp,
    r_mat: Sexp,
    q_mat: Sexp,
    h_mat: Sexp,
    init: &str,
    diffuse_kappa: f64,
    forecast_steps: i32,
    d: Option<Sexp>,
    c: Option<Sexp>,
    init_mean: Option<RealSexp>,
    init_cov: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let y_mat = real_matrix_allow_na_as_mat(&y, "y")?;
    let spec = extract_state_space_spec(
        z,
        t_mat,
        r_mat,
        q_mat,
        h_mat,
        init,
        diffuse_kappa,
        d,
        c,
        init_mean,
        init_cov,
    )?;
    let steps = validate_nonneg_usize(forecast_steps, "forecast_steps")?;
    let kf = kalman_filter(y_mat.as_ref(), &spec).map_err(so_err)?;
    let fc = if steps > 0 {
        Some(kf.forecast(&spec, steps).map_err(so_err)?)
    } else {
        None
    };
    kalman_filter_to_r(kf, fc)
}

#[savvy]
fn rs_tsa_kalman_smoother(
    y: RealSexp,
    z: Sexp,
    t_mat: Sexp,
    r_mat: Sexp,
    q_mat: Sexp,
    h_mat: Sexp,
    init: &str,
    diffuse_kappa: f64,
    d: Option<Sexp>,
    c: Option<Sexp>,
    init_mean: Option<RealSexp>,
    init_cov: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let y_mat = real_matrix_allow_na_as_mat(&y, "y")?;
    let spec = extract_state_space_spec(
        z,
        t_mat,
        r_mat,
        q_mat,
        h_mat,
        init,
        diffuse_kappa,
        d,
        c,
        init_mean,
        init_cov,
    )?;
    let res = kalman_smoother(y_mat.as_ref(), &spec).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "filter", kalman_filter_to_r(res.filter, None)?)?;
    out.set_name_and_value(
        1,
        "smoothed_states",
        rows_to_r_matrix(&res.smoothed_states)?,
    )?;
    out.set_name_and_value(2, "smoothed_covs", vec_mat_to_r_array(&res.smoothed_covs)?)?;
    out.set_name_and_value(
        3,
        "smoothed_state_disturbances",
        rows_to_r_matrix(&res.smoothed_state_disturbances)?,
    )?;
    out.set_name_and_value(
        4,
        "smoothed_obs_disturbances",
        rows_to_r_matrix(&res.smoothed_obs_disturbances)?,
    )?;
    out.set_name_and_value(5, "lag_one_covs", vec_mat_to_r_array(&res.lag_one_covs)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_simulation_smoother(
    y: RealSexp,
    z: Sexp,
    t_mat: Sexp,
    r_mat: Sexp,
    q_mat: Sexp,
    h_mat: Sexp,
    init: &str,
    diffuse_kappa: f64,
    n_draws: i32,
    seed: i32,
    d: Option<Sexp>,
    c: Option<Sexp>,
    init_mean: Option<RealSexp>,
    init_cov: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let y_mat = real_matrix_allow_na_as_mat(&y, "y")?;
    let spec = extract_state_space_spec(
        z,
        t_mat,
        r_mat,
        q_mat,
        h_mat,
        init,
        diffuse_kappa,
        d,
        c,
        init_mean,
        init_cov,
    )?;
    let nd = validate_positive_usize(n_draws, "n_draws")?;
    let seed_u64 = validate_seed(seed)?;
    let mut rng = SoRng::seed(seed_u64);
    let mut draws = Vec::with_capacity(nd);
    for _ in 0..nd {
        draws.push(simulation_smoother(y_mat.as_ref(), &spec, &mut rng).map_err(so_err)?);
    }
    let t_len = draws.first().map_or(0, Vec::len);
    let m_dim = draws.first().and_then(|tr| tr.first()).map_or(0, Vec::len);

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "draws", vec3_to_r_array(&draws)?)?;
    out.set_name_and_value(
        1,
        "n_draws",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(nd))?,
    )?;
    out.set_name_and_value(
        2,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(t_len))?,
    )?;
    out.set_name_and_value(
        3,
        "state_dim",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(m_dim))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_ucm(
    y: RealSexp,
    level: &str,
    cycle: bool,
    max_iter: i32,
    forecast_steps: i32,
    seasonal: Option<i32>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let cfg = UcConfig {
        level: parse_uc_level(level)?,
        seasonal: parse_opt_positive_usize(seasonal, "seasonal")?,
        cycle,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
    };
    let steps = validate_nonneg_usize(forecast_steps, "forecast_steps")?;
    let fit = UnobservedComponentsModel::fit(ys, &cfg).map_err(so_err)?;
    let fc = if steps > 0 {
        Some(fit.forecast(steps).map_err(so_err)?)
    } else {
        None
    };

    let mut out = OwnedListSexp::new(15, true)?;
    out.set_name_and_value(0, "level", OwnedRealSexp::try_from_slice(&fit.level)?)?;
    out.set_name_and_value(1, "trend", opt_real_vec_to_sexp(fit.trend.as_deref())?)?;
    out.set_name_and_value(
        2,
        "seasonal",
        opt_real_vec_to_sexp(fit.seasonal.as_deref())?,
    )?;
    out.set_name_and_value(3, "cycle", opt_real_vec_to_sexp(fit.cycle.as_deref())?)?;
    out.set_name_and_value(
        4,
        "irregular",
        OwnedRealSexp::try_from_slice(&fit.irregular)?,
    )?;
    out.set_name_and_value(
        5,
        "sigma2_irregular",
        OwnedRealSexp::try_from_scalar(fit.sigma2_irregular)?,
    )?;
    out.set_name_and_value(
        6,
        "sigma2_level",
        OwnedRealSexp::try_from_scalar(fit.sigma2_level)?,
    )?;
    out.set_name_and_value(7, "sigma2_trend", opt_f64_to_sexp(fit.sigma2_trend)?)?;
    out.set_name_and_value(8, "sigma2_seasonal", opt_f64_to_sexp(fit.sigma2_seasonal)?)?;
    out.set_name_and_value(9, "sigma2_cycle", opt_f64_to_sexp(fit.sigma2_cycle)?)?;
    match fit.cycle_params {
        Some((rho, lambda)) => {
            let mut cp = OwnedRealSexp::try_from_slice([rho, lambda])?;
            cp.set_names(["damping", "frequency"])?;
            out.set_name_and_value(10, "cycle_params", cp)?;
        }
        None => out.set_name_and_value(10, "cycle_params", NullSexp)?,
    }
    out.set_name_and_value(
        11,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(12, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(13, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    match fc {
        Some(f) => out.set_name_and_value(14, "forecast", ss_forecast_to_r(f)?)?,
        None => out.set_name_and_value(14, "forecast", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_tsa_dfm(
    y: RealSexp,
    n_factors: i32,
    factor_order: i32,
    max_iter: i32,
    tol: f64,
) -> savvy::Result<Sexp> {
    let yref = real_matrix_as_mat_ref(&y, "y")?;
    let cfg = DfmConfig {
        n_factors: validate_positive_usize(n_factors, "n_factors")?,
        factor_order: validate_positive_usize(factor_order, "factor_order")?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        tol: validate_scalar_f64(tol, "tol")?,
    };
    let fit = DynamicFactorModel::fit(yref, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(
        0,
        "loadings",
        mat_to_r_matrix(fit.loadings.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(1, "factor_ar", vec_mat_to_r_array(&fit.factor_ar)?)?;
    out.set_name_and_value(
        2,
        "factor_cov",
        mat_to_r_matrix(fit.factor_cov.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        3,
        "obs_noise_var",
        OwnedRealSexp::try_from_slice(&fit.obs_noise_var)?,
    )?;
    out.set_name_and_value(4, "means", OwnedRealSexp::try_from_slice(&fit.means)?)?;
    out.set_name_and_value(
        5,
        "smoothed_factors",
        mat_to_r_matrix(fit.smoothed_factors.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        6,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(7, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(8, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(
        9,
        "iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.iterations))?,
    )?;
    out.set_name_and_value(10, "converged", scalar_bool(fit.converged)?)?;
    Ok(out.into())
}

// ============================================================================
// 4. AR Stationarity, Hannan-Rissanen ARMA, ETS & Theta Forecasting
// ============================================================================

#[savvy]
fn rs_tsa_is_ar_stationary(phi: RealSexp) -> savvy::Result<Sexp> {
    let ps = validate_finite_real_slice("phi", phi.as_slice())?;
    scalar_bool(is_ar_stationary(ps))
}

#[savvy]
fn rs_tsa_hannan_rissanen_arma(
    y: RealSexp,
    p: i32,
    q: i32,
    enforce_stability: bool,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let pu = validate_nonneg_usize(p, "p")?;
    let qu = validate_nonneg_usize(q, "q")?;
    let fit = hannan_rissanen_arma(ys, pu, qu, enforce_stability).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "ar", OwnedRealSexp::try_from_slice(&fit.ar)?)?;
    out.set_name_and_value(1, "ma", OwnedRealSexp::try_from_slice(&fit.ma)?)?;
    out.set_name_and_value(
        2,
        "intercept",
        OwnedRealSexp::try_from_scalar(fit.intercept)?,
    )?;
    out.set_name_and_value(3, "sigma2", OwnedRealSexp::try_from_scalar(fit.sigma2)?)?;
    out.set_name_and_value(
        4,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_ets(
    y: RealSexp,
    error: &str,
    trend: &str,
    seasonal: &str,
    max_iter: i32,
    forecast_steps: i32,
    alpha: f64,
    period: Option<i32>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let period_opt = parse_opt_positive_usize(period, "period")?;
    let spec = parse_ets_spec(error, trend, seasonal, period_opt)?;
    let cfg = EtsConfig {
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
    };
    let steps = validate_nonneg_usize(forecast_steps, "forecast_steps")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let fit = EtsModel::fit(ys, spec, &cfg).map_err(so_err)?;
    let fc = if steps > 0 {
        Some(fit.forecast(steps, alpha_v).map_err(so_err)?)
    } else {
        None
    };

    let mut out = OwnedListSexp::new(19, true)?;
    out.set_name_and_value(0, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(1, "beta", opt_f64_to_sexp(fit.beta)?)?;
    out.set_name_and_value(2, "gamma", opt_f64_to_sexp(fit.gamma)?)?;
    out.set_name_and_value(3, "phi", opt_f64_to_sexp(fit.phi)?)?;
    out.set_name_and_value(4, "sigma2", OwnedRealSexp::try_from_scalar(fit.sigma2)?)?;
    out.set_name_and_value(
        5,
        "init_level",
        OwnedRealSexp::try_from_scalar(fit.init_level)?,
    )?;
    out.set_name_and_value(6, "init_trend", opt_f64_to_sexp(fit.init_trend)?)?;
    out.set_name_and_value(
        7,
        "init_seasonal",
        opt_real_vec_to_sexp(fit.init_seasonal.as_deref())?,
    )?;
    out.set_name_and_value(8, "fitted", OwnedRealSexp::try_from_slice(&fit.fitted)?)?;
    out.set_name_and_value(
        9,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(
        10,
        "final_level",
        OwnedRealSexp::try_from_scalar(fit.final_level)?,
    )?;
    out.set_name_and_value(
        11,
        "final_trend",
        OwnedRealSexp::try_from_scalar(fit.final_trend)?,
    )?;
    out.set_name_and_value(
        12,
        "final_seasonal",
        OwnedRealSexp::try_from_slice(&fit.final_seasonal)?,
    )?;
    out.set_name_and_value(
        13,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(14, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(15, "aicc", OwnedRealSexp::try_from_scalar(fit.aicc)?)?;
    out.set_name_and_value(16, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(
        17,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    match fc {
        Some(f) => out.set_name_and_value(18, "forecast", forecast_result_to_r(f)?)?,
        None => out.set_name_and_value(18, "forecast", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_tsa_theta(y: RealSexp, period: i32, forecast_steps: i32, alpha: f64) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let per = validate_positive_usize(period, "period")?;
    let steps = validate_nonneg_usize(forecast_steps, "forecast_steps")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let fit = ThetaModel::fit(ys, per).map_err(so_err)?;
    let fc = if steps > 0 {
        Some(fit.forecast(steps, alpha_v).map_err(so_err)?)
    } else {
        None
    };

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "alpha", OwnedRealSexp::try_from_scalar(fit.alpha)?)?;
    out.set_name_and_value(1, "b0", OwnedRealSexp::try_from_scalar(fit.b0)?)?;
    out.set_name_and_value(
        2,
        "final_level",
        OwnedRealSexp::try_from_scalar(fit.final_level)?,
    )?;
    out.set_name_and_value(3, "sigma2", OwnedRealSexp::try_from_scalar(fit.sigma2)?)?;
    out.set_name_and_value(
        4,
        "period",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.period))?,
    )?;
    out.set_name_and_value(
        5,
        "seasonal_cycle",
        OwnedRealSexp::try_from_slice(&fit.seasonal_cycle)?,
    )?;
    out.set_name_and_value(
        6,
        "multiplicative_seasonal",
        scalar_bool(fit.multiplicative_seasonal)?,
    )?;
    out.set_name_and_value(
        7,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    match fc {
        Some(f) => out.set_name_and_value(8, "forecast", forecast_result_to_r(f)?)?,
        None => out.set_name_and_value(8, "forecast", NullSexp)?,
    }
    Ok(out.into())
}

// ============================================================================
// 5. VAR, SVAR, Johansen Cointegration, VECM & Local Projections
// ============================================================================

#[savvy]
fn rs_tsa_var(
    y: RealSexp,
    lags: i32,
    trend: &str,
    forecast_steps: i32,
    irf_steps: i32,
    fevd_steps: i32,
    irf_boot: i32,
    irf_alpha: f64,
    irf_seed: i32,
    granger_pairs: Option<ListSexp>,
) -> savvy::Result<Sexp> {
    let yref = real_matrix_as_mat_ref(&y, "y")?;
    let p = validate_positive_usize(lags, "lags")?;
    let tr = parse_var_trend(trend)?;
    let fc_steps = validate_nonneg_usize(forecast_steps, "forecast_steps")?;
    let irf_h = validate_nonneg_usize(irf_steps, "irf_steps")?;
    let fevd_h = validate_nonneg_usize(fevd_steps, "fevd_steps")?;
    let boot_n = validate_nonneg_usize(irf_boot, "irf_boot")?;
    let boot_cfg = if boot_n > 0 {
        Some(IrfBootstrapConfig {
            n_boot: boot_n,
            alpha: validate_scalar_f64(irf_alpha, "irf_alpha")?,
            seed: validate_seed(irf_seed)?,
        })
    } else {
        None
    };
    let pairs = extract_granger_pairs(granger_pairs, yref.ncols())?;

    let fit = VarModel::fit(yref, p, tr).map_err(so_err)?;
    let fc = if fc_steps > 0 {
        Some(fit.forecast(fc_steps).map_err(so_err)?)
    } else {
        None
    };
    let irf = if irf_h > 0 {
        Some(fit.irf(irf_h, boot_cfg).map_err(so_err)?)
    } else {
        None
    };
    let oirf = if irf_h > 0 {
        Some(fit.oirf(irf_h, boot_cfg).map_err(so_err)?)
    } else {
        None
    };
    let fevd = if fevd_h > 0 {
        Some(fit.fevd(fevd_h).map_err(so_err)?)
    } else {
        None
    };
    let granger = match pairs {
        Some(ps) => {
            let mut g_out = Vec::with_capacity(ps.len());
            for (caused, causing) in ps {
                let gres = fit
                    .granger_causality_test(&caused, &causing)
                    .map_err(so_err)?;
                g_out.push((caused, causing, gres));
            }
            Some(g_out)
        }
        None => None,
    };

    var_fit_to_r(fit, fc, irf, oirf, fevd, granger)
}

#[savvy]
fn rs_tsa_select_var_order(y: RealSexp, max_lags: i32, trend: &str) -> savvy::Result<Sexp> {
    let yref = real_matrix_as_mat_ref(&y, "y")?;
    let ml = validate_positive_usize(max_lags, "max_lags")?;
    let tr = parse_var_trend(trend)?;
    let res = select_var_order(yref, ml, tr).map_err(so_err)?;

    let lags_v: Vec<i32> = res.scores.iter().map(|s| usize_to_i32(s.lag)).collect();
    let aic_v: Vec<f64> = res.scores.iter().map(|s| s.aic).collect();
    let bic_v: Vec<f64> = res.scores.iter().map(|s| s.bic).collect();
    let hqic_v: Vec<f64> = res.scores.iter().map(|s| s.hqic).collect();
    let fpe_v: Vec<f64> = res.scores.iter().map(|s| s.fpe).collect();

    let mut scores = OwnedListSexp::new(5, true)?;
    scores.set_name_and_value(0, "lag", OwnedIntegerSexp::try_from_slice(&lags_v)?)?;
    scores.set_name_and_value(1, "aic", OwnedRealSexp::try_from_slice(&aic_v)?)?;
    scores.set_name_and_value(2, "bic", OwnedRealSexp::try_from_slice(&bic_v)?)?;
    scores.set_name_and_value(3, "hqic", OwnedRealSexp::try_from_slice(&hqic_v)?)?;
    scores.set_name_and_value(4, "fpe", OwnedRealSexp::try_from_slice(&fpe_v)?)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "scores", scores)?;
    out.set_name_and_value(
        1,
        "best_aic",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.best_aic))?,
    )?;
    out.set_name_and_value(
        2,
        "best_bic",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.best_bic))?,
    )?;
    out.set_name_and_value(
        3,
        "best_hqic",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.best_hqic))?,
    )?;
    out.set_name_and_value(
        4,
        "best_fpe",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.best_fpe))?,
    )?;
    out.set_name_and_value(
        5,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_svar(
    y: RealSexp,
    lags: i32,
    trend: &str,
    ident: &str,
    irf_steps: i32,
    fevd_steps: i32,
    a_mask: Option<RealSexp>,
    b_mask: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let yref = real_matrix_as_mat_ref(&y, "y")?;
    let p = validate_positive_usize(lags, "lags")?;
    let tr = parse_var_trend(trend)?;
    let irf_h = validate_nonneg_usize(irf_steps, "irf_steps")?;
    let fevd_h = validate_nonneg_usize(fevd_steps, "fevd_steps")?;

    let svar_ident = match ident.to_ascii_lowercase().as_str() {
        "cholesky" | "chol" | "recursive" => SvarIdent::Cholesky,
        "blanchard_quah" | "blanchard-quah" | "bq" | "long_run" => SvarIdent::BlanchardQuah,
        "ab" | "ab_model" | "ab-model" => {
            let am = a_mask.as_ref().ok_or_else(|| {
                savvy::Error::new("`ident = \"ab\"` requires `a_mask` to be provided")
            })?;
            let bm = b_mask.as_ref().ok_or_else(|| {
                savvy::Error::new("`ident = \"ab\"` requires `b_mask` to be provided")
            })?;
            SvarIdent::ABModel {
                a_mask: extract_opt_mask_2d(am, "a_mask")?,
                b_mask: extract_opt_mask_2d(bm, "b_mask")?,
            }
        }
        other => {
            return Err(savvy::Error::new(format!(
                "invalid SVAR ident `{other}` (expected 'cholesky', 'ab', or 'blanchard_quah')"
            )));
        }
    };

    let fit = SvarModel::fit(yref, p, tr, svar_ident).map_err(so_err)?;
    let irf = if irf_h > 0 {
        Some(fit.irf(irf_h).map_err(so_err)?)
    } else {
        None
    };
    let fevd = if fevd_h > 0 {
        Some(fit.fevd(fevd_h).map_err(so_err)?)
    } else {
        None
    };

    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "var_fit",
        var_fit_to_r(fit.var_fit, None, None, None, None, None)?,
    )?;
    out.set_name_and_value(1, "a_mat", mat_to_r_matrix(fit.a_mat.as_ref(), None, None)?)?;
    out.set_name_and_value(2, "b_mat", mat_to_r_matrix(fit.b_mat.as_ref(), None, None)?)?;
    out.set_name_and_value(
        3,
        "impact_mat",
        mat_to_r_matrix(fit.impact_mat.as_ref(), None, None)?,
    )?;
    match fit.long_run_mat {
        Some(rows) => out.set_name_and_value(4, "long_run_mat", rows_to_r_matrix(&rows)?)?,
        None => out.set_name_and_value(4, "long_run_mat", NullSexp)?,
    }
    out.set_name_and_value(
        5,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    match irf {
        Some(mats) => out.set_name_and_value(6, "irf", vec_mat_to_r_array(&mats)?)?,
        None => out.set_name_and_value(6, "irf", NullSexp)?,
    }
    match fevd {
        Some(mats) => out.set_name_and_value(7, "fevd", vec_mat_to_r_array(&mats)?)?,
        None => out.set_name_and_value(7, "fevd", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_tsa_johansen_test(y: RealSexp, lags: i32, det_order: &str) -> savvy::Result<Sexp> {
    let yref = real_matrix_as_mat_ref(&y, "y")?;
    let p = validate_positive_usize(lags, "lags")?;
    let det = parse_johansen_det(det_order)?;
    let res = johansen_test(yref, p, det).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "eigenvalues",
        OwnedRealSexp::try_from_slice(&res.eigenvalues)?,
    )?;
    out.set_name_and_value(
        1,
        "eigenvectors",
        mat_to_r_matrix(res.eigenvectors.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        2,
        "trace_stats",
        OwnedRealSexp::try_from_slice(&res.trace_stats)?,
    )?;
    out.set_name_and_value(3, "trace_crit", johansen_crit_to_r(&res.trace_crit)?)?;
    out.set_name_and_value(
        4,
        "max_eig_stats",
        OwnedRealSexp::try_from_slice(&res.max_eig_stats)?,
    )?;
    out.set_name_and_value(5, "max_eig_crit", johansen_crit_to_r(&res.max_eig_crit)?)?;
    out.set_name_and_value(
        6,
        "n_vars",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_vars))?,
    )?;
    out.set_name_and_value(
        7,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        8,
        "lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.lags))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_vecm(
    y: RealSexp,
    lags: i32,
    coint_rank: i32,
    det_order: &str,
    forecast_steps: i32,
) -> savvy::Result<Sexp> {
    let yref = real_matrix_as_mat_ref(&y, "y")?;
    let p = validate_positive_usize(lags, "lags")?;
    let rank = validate_positive_usize(coint_rank, "coint_rank")?;
    let det = parse_johansen_det(det_order)?;
    let steps = validate_nonneg_usize(forecast_steps, "forecast_steps")?;
    let fit = VecmModel::fit(yref, p, rank, det).map_err(so_err)?;
    let fc = if steps > 0 {
        Some(fit.forecast(steps).map_err(so_err)?)
    } else {
        None
    };

    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(0, "alpha", mat_to_r_matrix(fit.alpha.as_ref(), None, None)?)?;
    out.set_name_and_value(1, "beta", mat_to_r_matrix(fit.beta.as_ref(), None, None)?)?;
    out.set_name_and_value(
        2,
        "pi_mat",
        mat_to_r_matrix(fit.pi_mat.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(3, "gamma", vec_mat_to_r_array(&fit.gamma)?)?;
    out.set_name_and_value(
        4,
        "det_coefs",
        mat_to_r_matrix(fit.det_coefs.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(5, "sigma", mat_to_r_matrix(fit.sigma.as_ref(), None, None)?)?;
    out.set_name_and_value(
        6,
        "residuals",
        mat_to_r_matrix(fit.residuals.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        7,
        "eigenvalues",
        OwnedRealSexp::try_from_slice(&fit.eigenvalues)?,
    )?;
    out.set_name_and_value(
        8,
        "coint_rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.coint_rank))?,
    )?;
    out.set_name_and_value(
        9,
        "lags",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.lags))?,
    )?;
    out.set_name_and_value(
        10,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(
        11,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    match fc {
        Some(m) => {
            out.set_name_and_value(12, "forecast", mat_to_r_matrix(m.as_ref(), None, None)?)?
        }
        None => out.set_name_and_value(12, "forecast", NullSexp)?,
    }
    Ok(out.into())
}

#[savvy]
fn rs_tsa_local_projections(
    y: RealSexp,
    shock: RealSexp,
    max_horizon: i32,
    lags: i32,
    alpha: f64,
    controls: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let ss = validate_finite_real_slice("shock", shock.as_slice())?;
    let mh = validate_nonneg_usize(max_horizon, "max_horizon")?;
    let lag_u = validate_nonneg_usize(lags, "lags")?;
    let alpha_v = validate_scalar_f64(alpha, "alpha")?;
    let ctrl_ref = match controls.as_ref() {
        Some(c) => Some(real_matrix_as_mat_ref(c, "controls")?),
        None => None,
    };
    let res = LocalProjections::fit(ys, ss, ctrl_ref, mh, lag_u, alpha_v).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "horizons", usize_vec_to_sexp(&res.horizons)?)?;
    out.set_name_and_value(1, "irf", OwnedRealSexp::try_from_slice(&res.irf)?)?;
    out.set_name_and_value(
        2,
        "std_errors",
        OwnedRealSexp::try_from_slice(&res.std_errors)?,
    )?;
    out.set_name_and_value(3, "t_values", OwnedRealSexp::try_from_slice(&res.t_values)?)?;
    out.set_name_and_value(4, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(5, "lower", OwnedRealSexp::try_from_slice(&res.lower)?)?;
    out.set_name_and_value(6, "upper", OwnedRealSexp::try_from_slice(&res.upper)?)?;
    out.set_name_and_value(7, "nobs", usize_vec_to_sexp(&res.n_obs)?)?;
    out.set_name_and_value(8, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    Ok(out.into())
}

// ============================================================================
// 6. Markov Regime-Switching Regression / AR
// ============================================================================

#[savvy]
fn rs_tsa_markov_switching(
    y: RealSexp,
    k_regimes: i32,
    ar_order: i32,
    switching_variance: bool,
    max_em_iter: i32,
    em_tol: f64,
    polish_lbfgs: bool,
    lbfgs_max_iter: i32,
    x: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let kr = validate_positive_usize(k_regimes, "k_regimes")?;
    let ar = validate_nonneg_usize(ar_order, "ar_order")?;
    let xref = match x.as_ref() {
        Some(xm) => Some(real_matrix_as_mat_ref(xm, "x")?),
        None => None,
    };
    let cfg = MarkovSwitchingConfig {
        max_em_iter: validate_positive_usize(max_em_iter, "max_em_iter")?,
        em_tol: validate_scalar_f64(em_tol, "em_tol")?,
        polish_lbfgs,
        lbfgs_max_iter: validate_positive_usize(lbfgs_max_iter, "lbfgs_max_iter")?,
    };
    let fit =
        MarkovSwitchingModel::fit(ys, xref, kr, ar, switching_variance, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(16, true)?;
    out.set_name_and_value(
        0,
        "k_regimes",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.k_regimes))?,
    )?;
    out.set_name_and_value(
        1,
        "ar_order",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.ar_order))?,
    )?;
    out.set_name_and_value(
        2,
        "switching_variance",
        scalar_bool(fit.switching_variance)?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(4, "regime_coefs", rows_to_r_matrix(&fit.regime_coefs)?)?;
    out.set_name_and_value(
        5,
        "regime_variances",
        OwnedRealSexp::try_from_slice(&fit.regime_variances)?,
    )?;
    out.set_name_and_value(
        6,
        "transition_matrix",
        mat_to_r_matrix(fit.transition_matrix.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        7,
        "ergodic_probs",
        OwnedRealSexp::try_from_slice(&fit.ergodic_probs)?,
    )?;
    out.set_name_and_value(
        8,
        "expected_durations",
        OwnedRealSexp::try_from_slice(&fit.expected_durations)?,
    )?;
    out.set_name_and_value(
        9,
        "filtered_probs",
        mat_to_r_matrix(fit.filtered_probs.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        10,
        "smoothed_probs",
        mat_to_r_matrix(fit.smoothed_probs.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        11,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(12, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(13, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(
        14,
        "em_iterations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.em_iterations))?,
    )?;
    out.set_name_and_value(15, "converged", scalar_bool(fit.converged)?)?;
    Ok(out.into())
}

// ============================================================================
// 7. Financial Volatility (GARCH Family, DCC-GARCH & Realized Measures)
// ============================================================================

#[savvy]
fn rs_tsa_garch(
    y: RealSexp,
    mean: &str,
    vol: &str,
    p: i32,
    q: i32,
    dist: &str,
    ar_lags: i32,
    d_trunc: i32,
    ewma_lambda: f64,
    max_iter: i32,
    forecast_steps: i32,
    forecast_method: &str,
    forecast_sims: i32,
    forecast_seed: i32,
    o: Option<i32>,
    har_lags: Option<Sexp>,
    exog: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let pu = validate_nonneg_usize(p, "p")?;
    let qu = validate_nonneg_usize(q, "q")?;
    let ou = parse_opt_nonneg_usize(o, "o")?;
    let ar_u = validate_nonneg_usize(ar_lags, "ar_lags")?;
    let har_vec = match har_lags {
        Some(s) if !s.is_null() => Some(validate_nonneg_usize_sexp(s, "har_lags")?),
        _ => None,
    };
    let dt = validate_positive_usize(d_trunc, "d_trunc")?;
    let lam = validate_scalar_f64(ewma_lambda, "ewma_lambda")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let steps = validate_nonneg_usize(forecast_steps, "forecast_steps")?;
    let n_sims = validate_positive_usize(forecast_sims, "forecast_sims")?;
    let seed_u64 = validate_seed(forecast_seed)?;

    let cfg = GarchConfig {
        mean: parse_mean_spec(mean, ar_u, har_vec)?,
        vol: parse_vol_spec(vol, pu, ou, qu, dt, lam)?,
        dist: parse_innovation_dist(dist)?,
        max_iter: mi,
    };
    let fc_method = parse_vol_forecast_method(forecast_method, n_sims, seed_u64)?;

    let fit = match exog.as_ref() {
        Some(ex) => {
            let ex_ref = real_matrix_as_mat_ref(ex, "exog")?;
            GarchModel::fit_with_exog(ys, Some(ex_ref), &cfg).map_err(so_err)?
        }
        None => GarchModel::fit(ys, &cfg).map_err(so_err)?,
    };
    let fc = if steps > 0 {
        Some(fit.forecast(steps, fc_method).map_err(so_err)?)
    } else {
        None
    };
    garch_fit_to_r(fit, fc)
}

#[savvy]
fn rs_tsa_dcc_garch(
    returns: RealSexp,
    mean: &str,
    vol: &str,
    p: i32,
    q: i32,
    dist: &str,
    max_iter: i32,
    o: Option<i32>,
) -> savvy::Result<Sexp> {
    let rref = real_matrix_as_mat_ref(&returns, "returns")?;
    let pu = validate_nonneg_usize(p, "p")?;
    let qu = validate_nonneg_usize(q, "q")?;
    let ou = parse_opt_nonneg_usize(o, "o")?;
    let mi = validate_positive_usize(max_iter, "max_iter")?;
    let marginal = GarchConfig {
        mean: parse_mean_spec(mean, 1, None)?,
        vol: parse_vol_spec(vol, pu, ou, qu, 500, 0.94)?,
        dist: parse_innovation_dist(dist)?,
        max_iter: mi,
    };
    let cfg = DccConfig {
        marginal,
        max_iter: mi,
    };
    let fit = DccGarch::fit(rref, &cfg).map_err(so_err)?;

    let mut marginals = OwnedListSexp::new(fit.marginals.len(), false)?;
    for (idx, m) in fit.marginals.into_iter().enumerate() {
        marginals.set_value(idx, garch_fit_to_r(m, None)?)?;
    }

    let mut out = OwnedListSexp::new(12, true)?;
    out.set_name_and_value(0, "marginals", marginals)?;
    out.set_name_and_value(1, "a", OwnedRealSexp::try_from_scalar(fit.a)?)?;
    out.set_name_and_value(2, "b", OwnedRealSexp::try_from_scalar(fit.b)?)?;
    out.set_name_and_value(3, "q_bar", mat_to_r_matrix(fit.q_bar.as_ref(), None, None)?)?;
    out.set_name_and_value(4, "correlations", vec_mat_to_r_array(&fit.correlations)?)?;
    out.set_name_and_value(5, "covariances", vec_mat_to_r_array(&fit.covariances)?)?;
    out.set_name_and_value(
        6,
        "dcc_log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.dcc_log_likelihood)?,
    )?;
    out.set_name_and_value(
        7,
        "total_log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.total_log_likelihood)?,
    )?;
    out.set_name_and_value(8, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(9, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(
        10,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(
        11,
        "n_assets",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_assets))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_realized_variance(returns: RealSexp) -> savvy::Result<Sexp> {
    let rs = validate_finite_real_slice("returns", returns.as_slice())?;
    let val = realized_variance(rs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_tsa_bipower_variation(returns: RealSexp) -> savvy::Result<Sexp> {
    let rs = validate_finite_real_slice("returns", returns.as_slice())?;
    let val = bipower_variation(rs).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

#[savvy]
fn rs_tsa_bns_jump_test(returns: RealSexp) -> savvy::Result<Sexp> {
    let rs = validate_finite_real_slice("returns", returns.as_slice())?;
    let res = bns_jump_test(rs).map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "realized_variance",
        OwnedRealSexp::try_from_scalar(res.realized_variance)?,
    )?;
    out.set_name_and_value(
        1,
        "bipower_variation",
        OwnedRealSexp::try_from_scalar(res.bipower_variation)?,
    )?;
    out.set_name_and_value(
        2,
        "tripower_quarticity",
        OwnedRealSexp::try_from_scalar(res.tripower_quarticity)?,
    )?;
    out.set_name_and_value(
        3,
        "jump_component",
        OwnedRealSexp::try_from_scalar(res.jump_component)?,
    )?;
    out.set_name_and_value(
        4,
        "z_statistic",
        OwnedRealSexp::try_from_scalar(res.z_statistic)?,
    )?;
    out.set_name_and_value(5, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        6,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_realized_kernel(returns: RealSexp, bandwidth: i32) -> savvy::Result<Sexp> {
    let rs = validate_finite_real_slice("returns", returns.as_slice())?;
    let bw = validate_nonneg_usize(bandwidth, "bandwidth")?;
    let val = realized_kernel(rs, bw).map_err(so_err)?;
    Ok(OwnedRealSexp::try_from_scalar(val)?.into())
}

// ============================================================================
// 8. Dependent Time-Series Bootstrap, Hansen SPA & Model Confidence Set
// ============================================================================

#[savvy]
fn rs_tsa_circular_block_bootstrap(
    n: i32,
    block_len: i32,
    n_boot: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let nu = validate_positive_usize(n, "n")?;
    let bl = validate_positive_usize(block_len, "block_len")?;
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u64 = validate_seed(seed)?;
    let samples = circular_block_bootstrap(nu, bl, nb, seed_u64).map_err(so_err)?;
    bootstrap_indices_to_r_matrix(&samples)
}

#[savvy]
fn rs_tsa_moving_block_bootstrap(
    n: i32,
    block_len: i32,
    n_boot: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let nu = validate_positive_usize(n, "n")?;
    let bl = validate_positive_usize(block_len, "block_len")?;
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u64 = validate_seed(seed)?;
    let samples = moving_block_bootstrap(nu, bl, nb, seed_u64).map_err(so_err)?;
    bootstrap_indices_to_r_matrix(&samples)
}

#[savvy]
fn rs_tsa_stationary_bootstrap(
    n: i32,
    avg_block_len: f64,
    n_boot: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let nu = validate_positive_usize(n, "n")?;
    let abl = validate_scalar_f64(avg_block_len, "avg_block_len")?;
    let nb = validate_positive_usize(n_boot, "n_boot")?;
    let seed_u64 = validate_seed(seed)?;
    let samples = stationary_bootstrap(nu, abl, nb, seed_u64).map_err(so_err)?;
    bootstrap_indices_to_r_matrix(&samples)
}

#[savvy]
fn rs_tsa_spa_test(
    benchmark_loss: RealSexp,
    model_losses: RealSexp,
    avg_block_len: f64,
    n_boot: i32,
    studentized: bool,
    seed: i32,
) -> savvy::Result<Sexp> {
    let bs = validate_finite_real_slice("benchmark_loss", benchmark_loss.as_slice())?;
    let mref = real_matrix_as_mat_ref(&model_losses, "model_losses")?;
    let cfg = SpaConfig {
        avg_block_len: validate_scalar_f64(avg_block_len, "avg_block_len")?,
        n_boot: validate_positive_usize(n_boot, "n_boot")?,
        studentized,
        seed: validate_seed(seed)?,
    };
    let res = spa_test(bs, mref, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_lower", OwnedRealSexp::try_from_scalar(res.p_lower)?)?;
    out.set_name_and_value(
        2,
        "p_consistent",
        OwnedRealSexp::try_from_scalar(res.p_consistent)?,
    )?;
    out.set_name_and_value(3, "p_upper", OwnedRealSexp::try_from_scalar(res.p_upper)?)?;
    out.set_name_and_value(
        4,
        "mean_diff",
        OwnedRealSexp::try_from_slice(&res.mean_diff)?,
    )?;
    out.set_name_and_value(
        5,
        "omega_hat",
        OwnedRealSexp::try_from_slice(&res.omega_hat)?,
    )?;
    out.set_name_and_value(
        6,
        "best_model_index",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.best_model_index.saturating_add(1)))?,
    )?;
    out.set_name_and_value(
        7,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        8,
        "n_models",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_models))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_model_confidence_set(
    losses: RealSexp,
    alpha: f64,
    avg_block_len: f64,
    n_boot: i32,
    stat: &str,
    seed: i32,
) -> savvy::Result<Sexp> {
    let lref = real_matrix_as_mat_ref(&losses, "losses")?;
    let cfg = McsConfig {
        alpha: validate_scalar_f64(alpha, "alpha")?,
        avg_block_len: validate_scalar_f64(avg_block_len, "avg_block_len")?,
        n_boot: validate_positive_usize(n_boot, "n_boot")?,
        stat: parse_mcs_stat(stat)?,
        seed: validate_seed(seed)?,
    };
    let res = model_confidence_set(lref, &cfg).map_err(so_err)?;
    let stat_str = match res.stat {
        McsStat::Range => "range",
        McsStat::Max => "max",
    };

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "included", usize_vec_to_r_1based_sexp(&res.included)?)?;
    out.set_name_and_value(1, "excluded", usize_vec_to_r_1based_sexp(&res.excluded)?)?;
    out.set_name_and_value(2, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(
        3,
        "elimination_order",
        usize_vec_to_r_1based_sexp(&res.elimination_order)?,
    )?;
    out.set_name_and_value(
        4,
        "mean_losses",
        OwnedRealSexp::try_from_slice(&res.mean_losses)?,
    )?;
    out.set_name_and_value(5, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(6, "stat", OwnedStringSexp::try_from_scalar(stat_str)?)?;
    out.set_name_and_value(
        7,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        8,
        "n_models",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_models))?,
    )?;
    Ok(out.into())
}

fn parse_cscv_metric(name: &str, ddof: i32) -> savvy::Result<CscvMetric> {
    match name.to_ascii_lowercase().as_str() {
        "mean" => Ok(CscvMetric::Mean),
        "studentized" | "t_ratio" | "t-ratio" => Ok(CscvMetric::Studentized {
            ddof: validate_nonneg_usize(ddof, "ddof")?,
        }),
        other => Err(savvy::Error::new(format!(
            "invalid CSCV metric `{other}` (expected 'mean' or 'studentized')"
        ))),
    }
}

#[savvy]
fn rs_tsa_cscv_overfitting_test(
    scores: RealSexp,
    n_blocks: i32,
    metric: &str,
    ddof: i32,
    oos_threshold: f64,
    seed: i32,
    max_combinations: Option<i32>,
) -> savvy::Result<Sexp> {
    let sref = real_matrix_as_mat_ref(&scores, "scores")?;
    let cfg = CscvConfig {
        n_blocks: validate_positive_usize(n_blocks, "n_blocks")?,
        metric: parse_cscv_metric(metric, ddof)?,
        max_combinations: parse_opt_positive_usize(max_combinations, "max_combinations")?,
        oos_threshold: validate_scalar_f64(oos_threshold, "oos_threshold")?,
        seed: validate_seed(seed)?,
    };
    let res = cscv_overfitting_test(sref, &cfg).map_err(so_err)?;

    let mut out = OwnedListSexp::new(23, true)?;
    out.set_name_and_value(
        0,
        "p_overfit",
        OwnedRealSexp::try_from_scalar(res.p_overfit)?,
    )?;
    out.set_name_and_value(
        1,
        "logit_mean",
        OwnedRealSexp::try_from_scalar(res.logit_mean)?,
    )?;
    out.set_name_and_value(
        2,
        "logit_std",
        OwnedRealSexp::try_from_scalar(res.logit_std)?,
    )?;
    out.set_name_and_value(
        3,
        "logit_median",
        OwnedRealSexp::try_from_scalar(res.logit_median)?,
    )?;
    out.set_name_and_value(
        4,
        "logit_q05",
        OwnedRealSexp::try_from_scalar(res.logit_q05)?,
    )?;
    out.set_name_and_value(
        5,
        "logit_q25",
        OwnedRealSexp::try_from_scalar(res.logit_q25)?,
    )?;
    out.set_name_and_value(
        6,
        "logit_q75",
        OwnedRealSexp::try_from_scalar(res.logit_q75)?,
    )?;
    out.set_name_and_value(
        7,
        "logit_q95",
        OwnedRealSexp::try_from_scalar(res.logit_q95)?,
    )?;
    out.set_name_and_value(
        8,
        "degradation_slope",
        OwnedRealSexp::try_from_scalar(res.degradation_slope)?,
    )?;
    out.set_name_and_value(
        9,
        "degradation_intercept",
        OwnedRealSexp::try_from_scalar(res.degradation_intercept)?,
    )?;
    out.set_name_and_value(
        10,
        "prob_oos_below_threshold",
        OwnedRealSexp::try_from_scalar(res.prob_oos_below_threshold)?,
    )?;
    out.set_name_and_value(11, "logits", OwnedRealSexp::try_from_slice(&res.logits)?)?;
    out.set_name_and_value(
        12,
        "relative_ranks",
        OwnedRealSexp::try_from_slice(&res.relative_ranks)?,
    )?;
    out.set_name_and_value(
        13,
        "selected_is_scores",
        OwnedRealSexp::try_from_slice(&res.selected_is_scores)?,
    )?;
    out.set_name_and_value(
        14,
        "selected_oos_scores",
        OwnedRealSexp::try_from_slice(&res.selected_oos_scores)?,
    )?;
    out.set_name_and_value(
        15,
        "selected_models",
        usize_vec_to_r_1based_sexp(&res.selected_models)?,
    )?;
    out.set_name_and_value(
        16,
        "n_combinations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_combinations))?,
    )?;
    out.set_name_and_value(
        17,
        "n_blocks",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_blocks))?,
    )?;
    out.set_name_and_value(
        18,
        "block_len",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.block_len))?,
    )?;
    out.set_name_and_value(
        19,
        "n_obs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        20,
        "n_models",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_models))?,
    )?;
    out.set_name_and_value(21, "subsampled", scalar_bool(res.subsampled)?)?;
    out.set_name_and_value(
        22,
        "oos_threshold",
        OwnedRealSexp::try_from_scalar(res.oos_threshold)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 9. Changepoint Detection (PELT, BinSeg, Kernel CPD & BOCPD)
// ============================================================================

fn parse_cpd_cost(
    cost: &str,
    var_floor: f64,
    gamma: Option<f64>,
    clip_exponent: bool,
    nystrom_threshold: usize,
    nystrom_rank: usize,
) -> savvy::Result<CpdCost> {
    match cost.to_ascii_lowercase().as_str() {
        "l2" | "mean" | "euclidean" => Ok(CpdCost::L2),
        "normal" | "normal_mean_var" | "normal-mean-var" | "gaussian" => {
            Ok(CpdCost::NormalMeanVar { var_floor })
        }
        "poisson" | "count" => Ok(CpdCost::Poisson),
        "linear" | "linear_trend" | "linear-trend" | "trend" => Ok(CpdCost::LinearTrend),
        "rbf" | "rbf_kernel" | "rbf-kernel" | "kernel" => Ok(CpdCost::RbfKernel {
            gamma,
            clip_exponent,
            nystrom_threshold,
            nystrom_rank,
        }),
        "rank" => Ok(CpdCost::Rank),
        other => Err(savvy::Error::new(format!(
            "invalid changepoint cost `{other}` (expected 'l2', 'normal', 'poisson', 'linear_trend', 'rbf_kernel', or 'rank')"
        ))),
    }
}

fn parse_cpd_penalty(penalty: Sexp) -> savvy::Result<CpdPenalty> {
    if penalty.is_null() {
        return Ok(CpdPenalty::Bic);
    }
    match penalty.into_typed() {
        TypedSexp::String(s) => {
            if s.len() != 1 {
                return Err(savvy::Error::new(
                    "`penalty` string must have length 1 ('bic', 'aic', or 'mbic')",
                ));
            }
            let raw = s.iter().next().unwrap_or("");
            if raw.is_na() {
                return Err(savvy::Error::new("`penalty` must not be NA"));
            }
            match raw.to_ascii_lowercase().as_str() {
                "bic" => Ok(CpdPenalty::Bic),
                "aic" => Ok(CpdPenalty::Aic),
                "mbic" => Ok(CpdPenalty::Mbic),
                other => Err(savvy::Error::new(format!(
                    "invalid changepoint penalty `{other}` (expected 'bic', 'aic', 'mbic', or a non-negative numeric scalar)"
                ))),
            }
        }
        TypedSexp::Real(r) => {
            let sl = r.as_slice();
            if sl.len() != 1 {
                return Err(savvy::Error::new(
                    "`penalty` numeric value must be a scalar",
                ));
            }
            let v = validate_scalar_f64(sl[0], "penalty")?;
            Ok(CpdPenalty::Manual(v))
        }
        TypedSexp::Integer(iv) => {
            let sl = iv.as_slice();
            if sl.len() != 1 {
                return Err(savvy::Error::new(
                    "`penalty` integer value must be a scalar",
                ));
            }
            if is_r_na_int(sl[0]) {
                return Err(savvy::Error::new("`penalty` must not be NA_integer_"));
            }
            Ok(CpdPenalty::Manual(f64::from(sl[0])))
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`penalty` must be 'bic', 'aic', 'mbic', or a non-negative numeric scalar, got `{ty}`"
            )))
        }
    }
}

fn parse_bocpd_model(
    model: &str,
    mu0: f64,
    kappa0: f64,
    alpha0: f64,
    beta0: f64,
) -> savvy::Result<BocpdModel> {
    match model.to_ascii_lowercase().as_str() {
        "normal" | "normal_unknown_mean_var" | "normal-unknown-mean-var" | "nig" => {
            Ok(BocpdModel::NormalUnknownMeanVar {
                mu0,
                kappa0,
                alpha0,
                beta0,
            })
        }
        "poisson" | "poisson_gamma" | "poisson-gamma" => {
            Ok(BocpdModel::PoissonGamma { alpha0, beta0 })
        }
        other => Err(savvy::Error::new(format!(
            "invalid BOCPD model `{other}` (expected 'normal' or 'poisson_gamma')"
        ))),
    }
}

fn changepoint_result_to_r(res: ChangepointResult) -> savvy::Result<Sexp> {
    let segs = res.segments();
    let n_segs = segs.len();
    let mut seg_mat = OwnedIntegerSexp::new(n_segs * 2)?;
    {
        let buf = seg_mat.as_mut_slice();
        for (i, &(s, e)) in segs.iter().enumerate() {
            buf[i] = usize_to_i32(s.saturating_add(1));
            buf[n_segs + i] = usize_to_i32(e);
        }
    }
    seg_mat.set_dim(&[n_segs, 2])?;
    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, NullSexp)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(["start", "end"])?)?;
    seg_mat.set_attrib("dimnames", dimnames.into())?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "changepoints", usize_vec_to_sexp(&res.changepoints)?)?;
    out.set_name_and_value(1, "segments", seg_mat)?;
    out.set_name_and_value(
        2,
        "total_cost",
        OwnedRealSexp::try_from_scalar(res.total_cost)?,
    )?;
    out.set_name_and_value(
        3,
        "penalty_value",
        OwnedRealSexp::try_from_scalar(res.penalty_value)?,
    )?;
    out.set_name_and_value(
        4,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        5,
        "n_dims",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_dims))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_pelt_detect(
    data: RealSexp,
    cost: &str,
    penalty: Sexp,
    min_size: i32,
    var_floor: f64,
    clip_exponent: bool,
    nystrom_threshold: i32,
    nystrom_rank: i32,
    gamma: Option<f64>,
) -> savvy::Result<Sexp> {
    let dref = real_matrix_as_mat_ref(&data, "data")?;
    let min_sz = validate_positive_usize(min_size, "min_size")?;
    let vf = validate_scalar_f64(var_floor, "var_floor")?;
    let nt = validate_positive_usize(nystrom_threshold, "nystrom_threshold")?;
    let nr = validate_positive_usize(nystrom_rank, "nystrom_rank")?;
    let gam = parse_opt_scalar_f64(gamma, "gamma")?;
    let cpd_cost = parse_cpd_cost(cost, vf, gam, clip_exponent, nt, nr)?;
    let cpd_pen = parse_cpd_penalty(penalty)?;
    let res = pelt_detect(dref, cpd_cost, cpd_pen, min_sz).map_err(so_err)?;
    changepoint_result_to_r(res)
}

#[savvy]
fn rs_tsa_binseg_detect(
    data: RealSexp,
    cost: &str,
    penalty: Sexp,
    min_size: i32,
    var_floor: f64,
    clip_exponent: bool,
    nystrom_threshold: i32,
    nystrom_rank: i32,
    max_bkps: Option<i32>,
    gamma: Option<f64>,
) -> savvy::Result<Sexp> {
    let dref = real_matrix_as_mat_ref(&data, "data")?;
    let min_sz = validate_positive_usize(min_size, "min_size")?;
    let vf = validate_scalar_f64(var_floor, "var_floor")?;
    let nt = validate_positive_usize(nystrom_threshold, "nystrom_threshold")?;
    let nr = validate_positive_usize(nystrom_rank, "nystrom_rank")?;
    let mb = parse_opt_positive_usize(max_bkps, "max_bkps")?;
    let gam = parse_opt_scalar_f64(gamma, "gamma")?;
    let cpd_cost = parse_cpd_cost(cost, vf, gam, clip_exponent, nt, nr)?;
    let cpd_pen = parse_cpd_penalty(penalty)?;
    let res = binseg_detect(dref, cpd_cost, cpd_pen, min_sz, mb).map_err(so_err)?;
    changepoint_result_to_r(res)
}

#[savvy]
fn rs_tsa_kernel_cpd_detect(
    data: RealSexp,
    penalty: Sexp,
    min_size: i32,
    nystrom_threshold: i32,
    nystrom_rank: i32,
    gamma: Option<f64>,
) -> savvy::Result<Sexp> {
    let dref = real_matrix_as_mat_ref(&data, "data")?;
    let min_sz = validate_positive_usize(min_size, "min_size")?;
    let nt = validate_positive_usize(nystrom_threshold, "nystrom_threshold")?;
    let nr = validate_positive_usize(nystrom_rank, "nystrom_rank")?;
    let gam = parse_opt_scalar_f64(gamma, "gamma")?;
    let cpd_pen = parse_cpd_penalty(penalty)?;
    let res = kernel_cpd_detect(dref, gam, cpd_pen, min_sz, nt, nr).map_err(so_err)?;
    changepoint_result_to_r(res)
}

#[savvy]
fn rs_tsa_bocpd_detect(
    y: RealSexp,
    model: &str,
    hazard: f64,
    prune_tol: f64,
    cp_threshold: f64,
    mu0: f64,
    kappa0: f64,
    alpha0: f64,
    beta0: f64,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let hz = validate_scalar_f64(hazard, "hazard")?;
    let pt = validate_scalar_f64(prune_tol, "prune_tol")?;
    let ct = validate_scalar_f64(cp_threshold, "cp_threshold")?;
    let m0 = validate_scalar_f64(mu0, "mu0")?;
    let k0 = validate_scalar_f64(kappa0, "kappa0")?;
    let a0 = validate_scalar_f64(alpha0, "alpha0")?;
    let b0 = validate_scalar_f64(beta0, "beta0")?;
    let bmodel = parse_bocpd_model(model, m0, k0, a0, b0)?;
    let res = bocpd_detect(ys, bmodel, hz, pt, ct).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "map_run_lengths",
        usize_vec_to_sexp(&res.map_run_lengths)?,
    )?;
    out.set_name_and_value(
        1,
        "changepoint_probs",
        OwnedRealSexp::try_from_slice(&res.changepoint_probs)?,
    )?;
    out.set_name_and_value(
        2,
        "expected_run_lengths",
        OwnedRealSexp::try_from_slice(&res.expected_run_lengths)?,
    )?;
    out.set_name_and_value(
        3,
        "detected_changepoints",
        usize_vec_to_r_1based_sexp(&res.detected_changepoints)?,
    )?;
    out.set_name_and_value(
        4,
        "log_evidence",
        OwnedRealSexp::try_from_scalar(res.log_evidence)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 10. Hierarchical & Probabilistic Forecast Reconciliation (MinT, ERM, PERMBU)
// ============================================================================

fn parse_reconcile_method(method: &str, erm_lambda: f64) -> savvy::Result<ReconcileMethod> {
    match method.to_ascii_lowercase().as_str() {
        "bottom_up" | "bottom-up" | "bu" => Ok(ReconcileMethod::BottomUp),
        "top_down_ahp" | "top-down-ahp" | "average_proportions" | "ahp" => Ok(
            ReconcileMethod::TopDownProportions(TopDownProportions::AverageProportions),
        ),
        "top_down_pha" | "top-down-pha" | "proportion_averages" | "pha" => Ok(
            ReconcileMethod::TopDownProportions(TopDownProportions::ProportionAverages),
        ),
        "top_down_forecast" | "top-down-forecast" | "forecast_proportions" | "td_fp" => {
            Ok(ReconcileMethod::TopDownForecastProportions)
        }
        "ols" | "mint_ols" | "mint-ols" => Ok(ReconcileMethod::MinTrace(MinTraceMethod::Ols)),
        "wls_struct" | "wls-struct" | "mint_wls_struct" | "mint-wls-struct" => {
            Ok(ReconcileMethod::MinTrace(MinTraceMethod::WlsStruct))
        }
        "wls_var" | "wls-var" | "mint_wls_var" | "mint-wls-var" => {
            Ok(ReconcileMethod::MinTrace(MinTraceMethod::WlsVar))
        }
        "mint_shrink" | "mint-shrink" | "shrink" => {
            Ok(ReconcileMethod::MinTrace(MinTraceMethod::Shrink))
        }
        "erm" | "erm_closed" | "erm-closed" | "closed" => {
            Ok(ReconcileMethod::Erm(ErmVariant::Closed))
        }
        "erm_reg" | "erm-reg" => Ok(ReconcileMethod::Erm(ErmVariant::Reg { lambda: erm_lambda })),
        "erm_reg_bu" | "erm-reg-bu" => Ok(ReconcileMethod::Erm(ErmVariant::RegBu {
            lambda: erm_lambda,
        })),
        other => Err(savvy::Error::new(format!(
            "invalid reconcile method `{other}` (expected 'bottom_up', 'top_down_ahp', 'top_down_pha', 'top_down_forecast', 'mint_ols', 'mint_wls_struct', 'mint_wls_var', 'mint_shrink', 'erm_closed', 'erm_reg', or 'erm_reg_bu')"
        ))),
    }
}

fn extract_marginal_samples_3d(sexp: Sexp, name: &str) -> savvy::Result<Vec<Mat<f64>>> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => {
            let dim = r.get_dim().ok_or_else(|| {
                savvy::Error::new(format!(
                    "`{name}` must be a 3D numeric array (H x n_all x M) or list of (n_all x M) matrices"
                ))
            })?;
            if dim.len() != 3 {
                return Err(savvy::Error::new(format!(
                    "`{name}` array must be 3D (H x n_all x M), got {}-dimensional array",
                    dim.len()
                )));
            }
            let h = validate_positive_usize(dim[0], name)?;
            let n_all = validate_positive_usize(dim[1], name)?;
            let m = validate_positive_usize(dim[2], name)?;
            let raw = validate_finite_real_slice(name, r.as_slice())?;
            if raw.len() != h * n_all * m {
                return Err(savvy::Error::new(format!(
                    "`{name}` length {} does not match dim ({h}, {n_all}, {m})",
                    raw.len()
                )));
            }
            let mut out = Vec::with_capacity(h);
            for hi in 0..h {
                out.push(Mat::from_fn(n_all, m, |i, k| raw[hi + h * (i + n_all * k)]));
            }
            Ok(out)
        }
        TypedSexp::List(list) => {
            if list.is_empty() {
                return Err(savvy::Error::new(format!(
                    "`{name}` list must not be empty"
                )));
            }
            let mut out = Vec::with_capacity(list.len());
            for (idx, (_, elem)) in list.iter().enumerate() {
                let r = RealSexp::try_from(elem).map_err(|_| {
                    savvy::Error::new(format!(
                        "`{name}[[{}]]` must be a 2D numeric matrix",
                        idx + 1
                    ))
                })?;
                let mr = real_matrix_as_mat_ref(&r, name)?;
                out.push(mr.to_owned_mat());
            }
            Ok(out)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a 3D numeric array or list of numeric matrices, got `{ty}`"
            )))
        }
    }
}

#[savvy]
fn rs_tsa_reconcile_forecasts(
    s_mat: RealSexp,
    base_forecasts: RealSexp,
    method: &str,
    erm_lambda: f64,
    residuals: Option<RealSexp>,
    actuals: Option<RealSexp>,
    base_in_sample: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let s_ref = real_matrix_as_mat_ref(&s_mat, "hierarchy")?;
    let hierarchy = HierarchyMatrix::new(s_ref.to_owned_mat()).map_err(so_err)?;
    let b_ref = real_matrix_as_mat_ref(&base_forecasts, "base_forecasts")?;
    let lam = validate_scalar_f64(erm_lambda, "erm_lambda")?;
    let r_method = parse_reconcile_method(method, lam)?;
    let r_ref = match residuals.as_ref() {
        Some(r) => Some(real_matrix_as_mat_ref(r, "residuals")?),
        None => None,
    };
    let a_ref = match actuals.as_ref() {
        Some(a) => Some(real_matrix_as_mat_ref(a, "actuals")?),
        None => None,
    };
    let bi_ref = match base_in_sample.as_ref() {
        Some(b) => Some(real_matrix_as_mat_ref(b, "base_in_sample")?),
        None => None,
    };

    let res =
        reconcile_forecasts(&hierarchy, b_ref, r_method, r_ref, a_ref, bi_ref).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "reconciled",
        mat_to_r_matrix(res.reconciled.as_ref(), None, None)?,
    )?;
    out.set_name_and_value(
        1,
        "bottom_forecasts",
        mat_to_r_matrix(res.bottom_forecasts.as_ref(), None, None)?,
    )?;
    match res.p_matrix {
        Some(ref rows) => out.set_name_and_value(2, "p_matrix", rows_to_r_matrix(rows)?)?,
        None => out.set_name_and_value(2, "p_matrix", NullSexp)?,
    }
    out.set_name_and_value(
        3,
        "shrinkage_lambda",
        opt_f64_to_sexp(res.shrinkage_lambda)?,
    )?;
    match res.reconciled_cov {
        Some(ref rows) => out.set_name_and_value(4, "reconciled_cov", rows_to_r_matrix(rows)?)?,
        None => out.set_name_and_value(4, "reconciled_cov", NullSexp)?,
    }
    out.set_name_and_value(
        5,
        "coherence_error",
        OwnedRealSexp::try_from_scalar(res.coherence_error)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_reconcile_permbu(
    s_mat: RealSexp,
    marginal_samples: Sexp,
    residuals: RealSexp,
    seed: Option<i32>,
) -> savvy::Result<Sexp> {
    let s_ref = real_matrix_as_mat_ref(&s_mat, "hierarchy")?;
    let hierarchy = HierarchyMatrix::new(s_ref.to_owned_mat()).map_err(so_err)?;
    let sample_mats = extract_marginal_samples_3d(marginal_samples, "marginal_samples")?;
    let r_ref = real_matrix_as_mat_ref(&residuals, "residuals")?;
    let seed_opt = match seed {
        Some(s) => Some(validate_seed(s)?),
        None => None,
    };
    let refs: Vec<_> = sample_mats.iter().map(Mat::as_ref).collect();
    let res = reconcile_permbu(&hierarchy, &refs, r_ref, seed_opt).map_err(so_err)?;

    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(0, "samples", vec_mat_to_r_array(&res.samples)?)?;
    out.set_name_and_value(1, "mean", mat_to_r_matrix(res.mean.as_ref(), None, None)?)?;
    out.set_name_and_value(
        2,
        "coherence_error",
        OwnedRealSexp::try_from_scalar(res.coherence_error)?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 11. Macroeconometrics (MIDAS, ARDL-ECM, Politis-White, DM, CW, VaR/ES, DFM-MQ)
// ============================================================================

fn parse_midas_weight(weight: &str, degree: usize) -> savvy::Result<MidasWeight> {
    match weight.to_ascii_lowercase().as_str() {
        "exp_almon" | "exp-almon" | "nealmon" => Ok(MidasWeight::ExpAlmon { degree }),
        "beta" => Ok(MidasWeight::Beta),
        "beta_zero" | "beta-zero" | "beta0" => Ok(MidasWeight::BetaZero),
        "almon_poly" | "almon-poly" | "almon" | "pdl" => Ok(MidasWeight::AlmonPoly { degree }),
        other => Err(savvy::Error::new(format!(
            "invalid MIDAS weight `{other}` (expected 'exp_almon', 'beta', 'beta_zero', or 'almon_poly')"
        ))),
    }
}

fn midas_weight_label(w: MidasWeight) -> &'static str {
    match w {
        MidasWeight::ExpAlmon { .. } => "exp_almon",
        MidasWeight::Beta => "beta",
        MidasWeight::BetaZero => "beta_zero",
        MidasWeight::AlmonPoly { .. } => "almon_poly",
    }
}

fn parse_ardl_case(case: &str) -> savvy::Result<ArdlCase> {
    match case.to_ascii_lowercase().as_str() {
        "case_i" | "case-i" | "case1" | "1" | "i" => Ok(ArdlCase::CaseI),
        "case_ii" | "case-ii" | "case2" | "2" | "ii" => Ok(ArdlCase::CaseII),
        "case_iii" | "case-iii" | "case3" | "3" | "iii" => Ok(ArdlCase::CaseIII),
        "case_iv" | "case-iv" | "case4" | "4" | "iv" => Ok(ArdlCase::CaseIV),
        "case_v" | "case-v" | "case5" | "5" | "v" => Ok(ArdlCase::CaseV),
        other => Err(savvy::Error::new(format!(
            "invalid ARDL case `{other}` (expected 'case_i'..'case_v' or '1'..'5')"
        ))),
    }
}

fn ardl_case_label(case: ArdlCase) -> &'static str {
    match case {
        ArdlCase::CaseI => "case_i",
        ArdlCase::CaseII => "case_ii",
        ArdlCase::CaseIII => "case_iii",
        ArdlCase::CaseIV => "case_iv",
        ArdlCase::CaseV => "case_v",
    }
}

fn bounds_crit_to_r_matrix(crits: &[BoundsCriticalValues]) -> savvy::Result<Sexp> {
    let nrow = crits.len();
    let mut out = OwnedRealSexp::new(nrow * 3)?;
    {
        let buf = out.as_mut_slice();
        for (i, c) in crits.iter().enumerate() {
            buf[i] = c.level;
            buf[nrow + i] = c.i0;
            buf[2 * nrow + i] = c.i1;
        }
    }
    out.set_dim(&[nrow, 3])?;
    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, NullSexp)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(["level", "i0", "i1"])?)?;
    out.set_attrib("dimnames", dimnames.into())?;
    Ok(out.into())
}

fn ardl_bounds_to_r(bt: &ArdlBoundsTest) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(12, true)?;
    out.set_name_and_value(
        0,
        "case",
        OwnedStringSexp::try_from_scalar(ardl_case_label(bt.case))?,
    )?;
    out.set_name_and_value(
        1,
        "k_exog",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(bt.k_exog))?,
    )?;
    out.set_name_and_value(2, "f_stat", OwnedRealSexp::try_from_scalar(bt.f_stat)?)?;
    out.set_name_and_value(
        3,
        "f_df1",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(bt.f_df1))?,
    )?;
    out.set_name_and_value(
        4,
        "f_df2",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(bt.f_df2))?,
    )?;
    out.set_name_and_value(5, "f_crit", bounds_crit_to_r_matrix(&bt.f_crit)?)?;
    out.set_name_and_value(6, "f_p_i0", opt_f64_to_sexp(bt.f_p_i0)?)?;
    out.set_name_and_value(7, "f_p_i1", opt_f64_to_sexp(bt.f_p_i1)?)?;
    out.set_name_and_value(8, "t_stat", opt_f64_to_sexp(bt.t_stat)?)?;
    out.set_name_and_value(9, "t_crit", bounds_crit_to_r_matrix(&bt.t_crit)?)?;
    out.set_name_and_value(10, "t_p_i0", opt_f64_to_sexp(bt.t_p_i0)?)?;
    out.set_name_and_value(11, "t_p_i1", opt_f64_to_sexp(bt.t_p_i1)?)?;
    Ok(out.into())
}

fn parse_dm_loss(loss: &str, power: Option<f64>) -> savvy::Result<DmLoss> {
    match loss.to_ascii_lowercase().as_str() {
        "squared" | "mse" | "l2" => Ok(DmLoss::Squared),
        "absolute" | "mae" | "l1" => Ok(DmLoss::Absolute),
        "power" | "lp" => {
            let p = power.ok_or_else(|| {
                savvy::Error::new("loss = 'power' requires explicit positive `power` parameter")
            })?;
            Ok(DmLoss::Power(p))
        }
        other => Err(savvy::Error::new(format!(
            "invalid Diebold-Mariano loss `{other}` (expected 'squared', 'absolute', or 'power')"
        ))),
    }
}

#[savvy]
struct MidasHandle {
    fit: MidasFit,
}

#[savvy]
impl MidasHandle {
    fn fit(
        y: RealSexp,
        x_hf: RealSexp,
        weight: &str,
        degree: i32,
        include_intercept: bool,
        max_iter: i32,
        z_lf: Option<RealSexp>,
        hac_lags: Option<i32>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x_hf, "x_hf")?;
        let z_ref = match z_lf.as_ref() {
            Some(z) => Some(real_matrix_as_mat_ref(z, "z_lf")?),
            None => None,
        };
        let deg = validate_nonneg_usize(degree, "degree")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let hl = parse_opt_nonneg_usize(hac_lags, "hac_lags")?;
        let mut builder = MidasConfig::builder()
            .with_weight(parse_midas_weight(weight, deg)?)
            .with_intercept(include_intercept)
            .with_max_iter(mi);
        if let Some(lags) = hl {
            builder = builder.with_hac_lags(lags);
        }
        let cfg = builder.build().map_err(so_err)?;
        let fit = MidasModel::fit(ys, x_ref, z_ref, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let f = &self.fit;
        let mut out = OwnedListSexp::new(26, true)?;
        out.set_name_and_value(
            0,
            "weight",
            OwnedStringSexp::try_from_scalar(midas_weight_label(f.weight))?,
        )?;
        out.set_name_and_value(1, "include_intercept", scalar_bool(f.include_intercept)?)?;
        out.set_name_and_value(
            2,
            "k_lags",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.k_lags))?,
        )?;
        out.set_name_and_value(
            3,
            "n_low_exog",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_low_exog))?,
        )?;
        out.set_name_and_value(4, "gamma", OwnedRealSexp::try_from_slice(&f.gamma)?)?;
        out.set_name_and_value(5, "beta", OwnedRealSexp::try_from_scalar(f.beta)?)?;
        out.set_name_and_value(6, "theta", OwnedRealSexp::try_from_slice(&f.theta)?)?;
        out.set_name_and_value(7, "weights", OwnedRealSexp::try_from_slice(&f.weights)?)?;
        out.set_name_and_value(
            8,
            "param_names",
            OwnedStringSexp::try_from_slice(&f.param_names)?,
        )?;
        out.set_name_and_value(9, "params", named_real_vec(&f.params, &f.param_names)?)?;
        out.set_name_and_value(
            10,
            "std_errors",
            named_real_vec(&f.std_errors, &f.param_names)?,
        )?;
        out.set_name_and_value(
            11,
            "hac_std_errors",
            named_real_vec(&f.hac_std_errors, &f.param_names)?,
        )?;
        out.set_name_and_value(12, "t_values", named_real_vec(&f.t_values, &f.param_names)?)?;
        out.set_name_and_value(13, "p_values", named_real_vec(&f.p_values, &f.param_names)?)?;
        out.set_name_and_value(
            14,
            "vcov",
            mat_to_r_matrix(f.vcov.as_ref(), Some(&f.param_names), Some(&f.param_names))?,
        )?;
        out.set_name_and_value(
            15,
            "hac_vcov",
            mat_to_r_matrix(
                f.hac_vcov.as_ref(),
                Some(&f.param_names),
                Some(&f.param_names),
            )?,
        )?;
        out.set_name_and_value(16, "fitted", OwnedRealSexp::try_from_slice(&f.fitted)?)?;
        out.set_name_and_value(
            17,
            "residuals",
            OwnedRealSexp::try_from_slice(&f.residuals)?,
        )?;
        out.set_name_and_value(18, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            19,
            "r_squared",
            OwnedRealSexp::try_from_scalar(f.r_squared)?,
        )?;
        out.set_name_and_value(
            20,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(f.adj_r_squared)?,
        )?;
        out.set_name_and_value(
            21,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(22, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(23, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            24,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(25, "converged", scalar_bool(f.converged)?)?;
        Ok(out.into())
    }

    fn predict(&self, x_hf: RealSexp, z_lf: Option<RealSexp>) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_hf, "x_hf")?;
        let z_ref = match z_lf.as_ref() {
            Some(z) => Some(real_matrix_as_mat_ref(z, "z_lf")?),
            None => None,
        };
        let preds = self.fit.predict(x_ref, z_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&preds)?.into())
    }
}

fn ardl_fit_to_r(fit: ArdlFit) -> savvy::Result<Sexp> {
    let lr_names: Vec<String> = (0..fit.long_run_coefs.len())
        .map(|j| format!("x{}", j + 1))
        .collect();
    let mut out = OwnedListSexp::new(19, true)?;
    out.set_name_and_value(
        0,
        "p",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.p))?,
    )?;
    out.set_name_and_value(1, "q", usize_vec_to_sexp(&fit.q)?)?;
    out.set_name_and_value(
        2,
        "case",
        OwnedStringSexp::try_from_scalar(ardl_case_label(fit.case))?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(fit.n_obs))?,
    )?;
    out.set_name_and_value(4, "ect_coef", OwnedRealSexp::try_from_scalar(fit.ect_coef)?)?;
    out.set_name_and_value(5, "ect_se", OwnedRealSexp::try_from_scalar(fit.ect_se)?)?;
    out.set_name_and_value(
        6,
        "long_run_coefs",
        named_real_vec(&fit.long_run_coefs, &lr_names)?,
    )?;
    out.set_name_and_value(
        7,
        "long_run_se",
        named_real_vec(&fit.long_run_se, &lr_names)?,
    )?;
    out.set_name_and_value(
        8,
        "long_run_vcov",
        mat_to_r_matrix(
            fit.long_run_vcov.as_ref(),
            if lr_names.is_empty() {
                None
            } else {
                Some(&lr_names)
            },
            if lr_names.is_empty() {
                None
            } else {
                Some(&lr_names)
            },
        )?,
    )?;
    out.set_name_and_value(
        9,
        "uecm_param_names",
        OwnedStringSexp::try_from_slice(&fit.uecm_param_names)?,
    )?;
    out.set_name_and_value(
        10,
        "uecm_params",
        named_real_vec(&fit.uecm_params, &fit.uecm_param_names)?,
    )?;
    out.set_name_and_value(
        11,
        "uecm_se",
        named_real_vec(&fit.uecm_se, &fit.uecm_param_names)?,
    )?;
    out.set_name_and_value(
        12,
        "residuals",
        OwnedRealSexp::try_from_slice(&fit.residuals)?,
    )?;
    out.set_name_and_value(13, "sigma2", OwnedRealSexp::try_from_scalar(fit.sigma2)?)?;
    out.set_name_and_value(
        14,
        "r_squared",
        OwnedRealSexp::try_from_scalar(fit.r_squared)?,
    )?;
    out.set_name_and_value(
        15,
        "log_likelihood",
        OwnedRealSexp::try_from_scalar(fit.log_likelihood)?,
    )?;
    out.set_name_and_value(16, "aic", OwnedRealSexp::try_from_scalar(fit.aic)?)?;
    out.set_name_and_value(17, "bic", OwnedRealSexp::try_from_scalar(fit.bic)?)?;
    out.set_name_and_value(18, "bounds_test", ardl_bounds_to_r(&fit.bounds_test)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_ardl(
    y: RealSexp,
    x: RealSexp,
    max_p: i32,
    max_q: i32,
    case: &str,
    criterion: &str,
    mc_reps: i32,
    mc_seed: i32,
    p: Option<i32>,
    q: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let mp = validate_positive_usize(max_p, "max_p")?;
    let mq = validate_nonneg_usize(max_q, "max_q")?;
    let p_opt = parse_opt_positive_usize(p, "p")?;
    let q_opt = match q {
        Some(s) if !s.is_null() => Some(validate_nonneg_usize_sexp(s, "q")?),
        _ => None,
    };
    let reps = validate_nonneg_usize(mc_reps, "mc_reps")?;
    let seed = validate_seed(mc_seed)?;
    let mut builder = ArdlConfig::builder()
        .with_max_p(mp)
        .with_max_q(mq)
        .with_case(parse_ardl_case(case)?)
        .with_criterion(parse_auto_arima_criterion(criterion)?)
        .with_mc_reps(reps, seed);
    if let Some(pv) = p_opt {
        builder = builder.with_p(pv);
    }
    if let Some(qv) = q_opt {
        builder = builder.with_q(qv);
    }
    let cfg = builder.build().map_err(so_err)?;
    let fit = ArdlModel::fit(ys, x_ref, &cfg).map_err(so_err)?;
    ardl_fit_to_r(fit)
}

#[savvy]
fn rs_tsa_politis_white_block_length(y: RealSexp) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let res = politis_white_block_length(ys).map_err(so_err)?;
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "stationary_block_length",
        OwnedRealSexp::try_from_scalar(res.stationary_block_length)?,
    )?;
    out.set_name_and_value(
        1,
        "circular_block_length",
        OwnedRealSexp::try_from_scalar(res.circular_block_length)?,
    )?;
    out.set_name_and_value(
        2,
        "bandwidth_m",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.bandwidth_m))?,
    )?;
    out.set_name_and_value(
        3,
        "spectral_g",
        OwnedRealSexp::try_from_scalar(res.spectral_g)?,
    )?;
    out.set_name_and_value(
        4,
        "long_run_var_c0",
        OwnedRealSexp::try_from_scalar(res.long_run_var_c0)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_diebold_mariano_test(
    e1: RealSexp,
    e2: RealSexp,
    horizon: i32,
    loss: &str,
    hln_correction: bool,
    use_bartlett: bool,
    alternative: &str,
    power: Option<f64>,
) -> savvy::Result<Sexp> {
    let s1 = validate_finite_real_slice("e1", e1.as_slice())?;
    let s2 = validate_finite_real_slice("e2", e2.as_slice())?;
    let h = validate_positive_usize(horizon, "horizon")?;
    let pw = parse_opt_scalar_f64(power, "power")?;
    let dm_loss = parse_dm_loss(loss, pw)?;
    let alt = parse_alternative(alternative)?;
    let res = diebold_mariano_test(s1, s2, h, dm_loss, hln_correction, use_bartlett, alt)
        .map_err(so_err)?;

    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "mean_loss_diff",
        OwnedRealSexp::try_from_scalar(res.mean_loss_diff)?,
    )?;
    out.set_name_and_value(3, "lrv", OwnedRealSexp::try_from_scalar(res.lrv)?)?;
    out.set_name_and_value(
        4,
        "df",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.df))?,
    )?;
    out.set_name_and_value(
        5,
        "used_bartlett_fallback",
        scalar_bool(res.used_bartlett_fallback)?,
    )?;
    out.set_name_and_value(6, "hln_corrected", scalar_bool(res.hln_corrected)?)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_clark_west_test(
    y: RealSexp,
    y_hat1: RealSexp,
    y_hat2: RealSexp,
    horizon: i32,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let h1 = validate_finite_real_slice("y_hat1", y_hat1.as_slice())?;
    let h2 = validate_finite_real_slice("y_hat2", y_hat2.as_slice())?;
    let h = validate_positive_usize(horizon, "horizon")?;
    let res = clark_west_test(ys, h1, h2, h).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "mean_adj_diff",
        OwnedRealSexp::try_from_scalar(res.mean_adj_diff)?,
    )?;
    out.set_name_and_value(3, "lrv", OwnedRealSexp::try_from_scalar(res.lrv)?)?;
    out.set_name_and_value(
        4,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_var_kupiec_test(
    losses: RealSexp,
    var_forecasts: RealSexp,
    alpha_tail: f64,
) -> savvy::Result<Sexp> {
    let ls = validate_finite_real_slice("losses", losses.as_slice())?;
    let vf = validate_finite_real_slice("var_forecasts", var_forecasts.as_slice())?;
    let at = validate_scalar_f64(alpha_tail, "alpha_tail")?;
    let res = var_kupiec_test(ls, vf, at).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "lr_uc", OwnedRealSexp::try_from_scalar(res.lr_uc)?)?;
    out.set_name_and_value(1, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(
        2,
        "n_exceedances",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_exceedances))?,
    )?;
    out.set_name_and_value(
        3,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(
        4,
        "empirical_rate",
        OwnedRealSexp::try_from_scalar(res.empirical_rate)?,
    )?;
    out.set_name_and_value(
        5,
        "expected_rate",
        OwnedRealSexp::try_from_scalar(res.expected_rate)?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_var_christoffersen_test(
    losses: RealSexp,
    var_forecasts: RealSexp,
    alpha_tail: f64,
) -> savvy::Result<Sexp> {
    let ls = validate_finite_real_slice("losses", losses.as_slice())?;
    let vf = validate_finite_real_slice("var_forecasts", var_forecasts.as_slice())?;
    let at = validate_scalar_f64(alpha_tail, "alpha_tail")?;
    let res = var_christoffersen_test(ls, vf, at).map_err(so_err)?;

    let mut trans = OwnedIntegerSexp::new(4)?;
    {
        let buf = trans.as_mut_slice();
        buf[0] = usize_to_i32(res.transitions[0][0]);
        buf[1] = usize_to_i32(res.transitions[1][0]);
        buf[2] = usize_to_i32(res.transitions[0][1]);
        buf[3] = usize_to_i32(res.transitions[1][1]);
    }
    trans.set_dim(&[2, 2])?;
    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, OwnedStringSexp::try_from_slice(["0", "1"])?)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(["0", "1"])?)?;
    trans.set_attrib("dimnames", dimnames.into())?;

    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(0, "lr_uc", OwnedRealSexp::try_from_scalar(res.lr_uc)?)?;
    out.set_name_and_value(
        1,
        "p_value_uc",
        OwnedRealSexp::try_from_scalar(res.p_value_uc)?,
    )?;
    out.set_name_and_value(2, "lr_ind", OwnedRealSexp::try_from_scalar(res.lr_ind)?)?;
    out.set_name_and_value(
        3,
        "p_value_ind",
        OwnedRealSexp::try_from_scalar(res.p_value_ind)?,
    )?;
    out.set_name_and_value(4, "lr_cc", OwnedRealSexp::try_from_scalar(res.lr_cc)?)?;
    out.set_name_and_value(
        5,
        "p_value_cc",
        OwnedRealSexp::try_from_scalar(res.p_value_cc)?,
    )?;
    out.set_name_and_value(
        6,
        "n_exceedances",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_exceedances))?,
    )?;
    out.set_name_and_value(
        7,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    out.set_name_and_value(8, "transitions", trans)?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_es_mcneil_frey_test(
    losses: RealSexp,
    var_forecasts: RealSexp,
    es_forecasts: RealSexp,
    n_boot: i32,
    seed: i32,
    scales: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let ls = validate_finite_real_slice("losses", losses.as_slice())?;
    let vf = validate_finite_real_slice("var_forecasts", var_forecasts.as_slice())?;
    let ef = validate_finite_real_slice("es_forecasts", es_forecasts.as_slice())?;
    let sc = match scales.as_ref() {
        Some(s) => Some(validate_finite_real_slice("scales", s.as_slice())?),
        None => None,
    };
    let nb = validate_nonneg_usize(n_boot, "n_boot")?;
    let sd = validate_seed(seed)?;
    let res = es_mcneil_frey_test(ls, vf, ef, sc, nb, sd).map_err(so_err)?;

    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(
        1,
        "p_value_t",
        OwnedRealSexp::try_from_scalar(res.p_value_t)?,
    )?;
    out.set_name_and_value(2, "p_value_boot", opt_f64_to_sexp(res.p_value_boot)?)?;
    out.set_name_and_value(
        3,
        "mean_exceedance_resid",
        OwnedRealSexp::try_from_scalar(res.mean_exceedance_resid)?,
    )?;
    out.set_name_and_value(
        4,
        "n_exceedances",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_exceedances))?,
    )?;
    Ok(out.into())
}

#[savvy]
fn rs_tsa_es_acerbi_szekely_test(
    losses: RealSexp,
    var_forecasts: RealSexp,
    es_forecasts: RealSexp,
    alpha_tail: f64,
    sim_losses: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let ls = validate_finite_real_slice("losses", losses.as_slice())?;
    let vf = validate_finite_real_slice("var_forecasts", var_forecasts.as_slice())?;
    let ef = validate_finite_real_slice("es_forecasts", es_forecasts.as_slice())?;
    let at = validate_scalar_f64(alpha_tail, "alpha_tail")?;
    let sim_ref = match sim_losses.as_ref() {
        Some(s) => Some(real_matrix_as_mat_ref(s, "sim_losses")?),
        None => None,
    };
    let res = es_acerbi_szekely_test(ls, vf, ef, at, sim_ref).map_err(so_err)?;

    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "z1", opt_f64_to_sexp(res.z1)?)?;
    out.set_name_and_value(1, "p_value_z1", opt_f64_to_sexp(res.p_value_z1)?)?;
    out.set_name_and_value(2, "z2", OwnedRealSexp::try_from_scalar(res.z2)?)?;
    out.set_name_and_value(3, "p_value_z2", opt_f64_to_sexp(res.p_value_z2)?)?;
    out.set_name_and_value(
        4,
        "n_exceedances",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_exceedances))?,
    )?;
    out.set_name_and_value(
        5,
        "nobs",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_obs))?,
    )?;
    Ok(out.into())
}

#[savvy]
struct DfmMqHandle {
    fit: DfmMqFit,
}

#[savvy]
impl DfmMqHandle {
    fn fit(
        y: RealSexp,
        n_factors: i32,
        factor_order: i32,
        n_quarterly: i32,
        max_iter: i32,
        tol: f64,
        n_monthly: Option<i32>,
    ) -> savvy::Result<Self> {
        let y_mat = real_matrix_allow_na_as_mat(&y, "y")?;
        let nf = validate_positive_usize(n_factors, "n_factors")?;
        let fo = validate_positive_usize(factor_order, "factor_order")?;
        let nq = validate_nonneg_usize(n_quarterly, "n_quarterly")?;
        let nm = match parse_opt_nonneg_usize(n_monthly, "n_monthly")? {
            Some(v) => v,
            None => y_mat.ncols().saturating_sub(nq),
        };
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let tl = validate_scalar_f64(tol, "tol")?;
        let cfg = DfmMqConfig::builder()
            .with_n_factors(nf)
            .with_factor_order(fo)
            .with_frequencies(nm, nq)
            .with_max_iter(mi)
            .with_tol(tl)
            .build()
            .map_err(so_err)?;
        let fit = DynamicFactorMq::fit(y_mat.as_ref(), &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let f = &self.fit;
        let mut out = OwnedListSexp::new(13, true)?;
        out.set_name_and_value(
            0,
            "loadings_monthly",
            mat_to_r_matrix(f.loadings_monthly.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            1,
            "loadings_quarterly",
            mat_to_r_matrix(f.loadings_quarterly.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(2, "factor_ar", vec_mat_to_r_array(&f.factor_ar)?)?;
        out.set_name_and_value(
            3,
            "factor_cov",
            mat_to_r_matrix(f.factor_cov.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            4,
            "obs_noise_var",
            OwnedRealSexp::try_from_slice(&f.obs_noise_var)?,
        )?;
        out.set_name_and_value(5, "means", OwnedRealSexp::try_from_slice(&f.means)?)?;
        out.set_name_and_value(
            6,
            "smoothed_factors",
            mat_to_r_matrix(f.smoothed_factors.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            7,
            "nowcasts",
            mat_to_r_matrix(f.nowcasts.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            8,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(9, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(10, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            11,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.iterations))?,
        )?;
        out.set_name_and_value(12, "converged", scalar_bool(f.converged)?)?;
        Ok(out.into())
    }

    fn forecast(&self, steps: i32) -> savvy::Result<Sexp> {
        let h = validate_positive_usize(steps, "h")?;
        let fc = self.fit.forecast(h).map_err(so_err)?;
        ss_forecast_to_r(fc)
    }
}

// ============================================================================
// 12. Hidden Markov Models (HmmModel)
// ============================================================================

fn parse_hmm_init_method(name: &str) -> savvy::Result<HmmInitMethod> {
    match name.to_ascii_lowercase().as_str() {
        "kmeans" | "k-means" | "k_means" => Ok(HmmInitMethod::KMeans),
        "quantile" | "quantiles" => Ok(HmmInitMethod::Quantile),
        "random" | "rand" => Ok(HmmInitMethod::Random),
        other => Err(savvy::Error::new(format!(
            "invalid HMM init_method `{other}` (expected 'kmeans', 'quantile', or 'random')"
        ))),
    }
}

fn hmm_emission_label(em: HmmEmission) -> &'static str {
    match em {
        HmmEmission::Discrete { .. } => "discrete",
        HmmEmission::GaussianDiag { .. } => "gaussian_diag",
        HmmEmission::GaussianFull { .. } => "gaussian_full",
        HmmEmission::Poisson { .. } => "poisson",
    }
}

fn extract_real_mat_or_col(r: &RealSexp, name: &str) -> savvy::Result<Mat<f64>> {
    if r.get_dim().is_some() {
        Ok(real_matrix_as_mat_ref(r, name)?.to_owned_mat())
    } else {
        let sl = validate_finite_real_slice(name, r.as_slice())?;
        if sl.is_empty() {
            return Err(savvy::Error::new(format!("`{name}` must not be empty")));
        }
        Ok(Mat::from_fn(sl.len(), 1, |i, _| sl[i]))
    }
}

fn extract_hmm_sequences(sexp: Sexp, name: &str) -> savvy::Result<Vec<Mat<f64>>> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => Ok(vec![extract_real_mat_or_col(&r, name)?]),
        TypedSexp::List(list) => {
            if list.is_empty() {
                return Err(savvy::Error::new(format!(
                    "`{name}` list must not be empty"
                )));
            }
            let mut out = Vec::with_capacity(list.len());
            for (idx, (_, elem)) in list.iter().enumerate() {
                let r = RealSexp::try_from(elem).map_err(|_| {
                    savvy::Error::new(format!(
                        "`{name}[[{}]]` must be a numeric vector or matrix",
                        idx + 1
                    ))
                })?;
                out.push(extract_real_mat_or_col(&r, name)?);
            }
            Ok(out)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a numeric vector, matrix, or list of sequences, got `{ty}`"
            )))
        }
    }
}

fn infer_discrete_n_symbols(seqs: &[Mat<f64>]) -> savvy::Result<usize> {
    let mut max_sym = 0usize;
    for seq in seqs {
        for r in 0..seq.nrows() {
            let v = seq[(r, 0)];
            let rounded = v.round();
            if !v.is_finite() || (v - rounded).abs() > 1e-9 || rounded < 0.0 {
                return Err(savvy::Error::new(format!(
                    "discrete HMM observations must be non-negative integers, got {v}"
                )));
            }
            let u = rounded as usize;
            if u > max_sym {
                max_sym = u;
            }
        }
    }
    Ok((max_sym + 1).max(2))
}

fn parse_hmm_emission(
    emission: &str,
    dim: usize,
    n_symbols: Option<usize>,
    seqs: &[Mat<f64>],
) -> savvy::Result<HmmEmission> {
    match emission.to_ascii_lowercase().as_str() {
        "discrete" | "categorical" => {
            let m = match n_symbols {
                Some(v) => v,
                None => infer_discrete_n_symbols(seqs)?,
            };
            Ok(HmmEmission::Discrete { n_symbols: m })
        }
        "gaussian_diag" | "gaussian-diag" | "diag" | "gaussian" => {
            Ok(HmmEmission::GaussianDiag { dim })
        }
        "gaussian_full" | "gaussian-full" | "full" => Ok(HmmEmission::GaussianFull { dim }),
        "poisson" => Ok(HmmEmission::Poisson { dim }),
        other => Err(savvy::Error::new(format!(
            "invalid HMM emission `{other}` (expected 'discrete', 'gaussian_diag', 'gaussian_full', or 'poisson')"
        ))),
    }
}

fn hmm_emission_params_to_r(params: &HmmEmissionParams) -> savvy::Result<Sexp> {
    match params {
        HmmEmissionParams::Discrete { probs } => {
            let mut out = OwnedListSexp::new(2, true)?;
            out.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar("discrete")?)?;
            out.set_name_and_value(1, "probs", mat_to_r_matrix(probs.as_ref(), None, None)?)?;
            Ok(out.into())
        }
        HmmEmissionParams::GaussianDiag { means, variances } => {
            let mut out = OwnedListSexp::new(3, true)?;
            out.set_name_and_value(
                0,
                "kind",
                OwnedStringSexp::try_from_scalar("gaussian_diag")?,
            )?;
            out.set_name_and_value(1, "means", mat_to_r_matrix(means.as_ref(), None, None)?)?;
            out.set_name_and_value(
                2,
                "variances",
                mat_to_r_matrix(variances.as_ref(), None, None)?,
            )?;
            Ok(out.into())
        }
        HmmEmissionParams::GaussianFull { means, covariances } => {
            let mut out = OwnedListSexp::new(3, true)?;
            out.set_name_and_value(
                0,
                "kind",
                OwnedStringSexp::try_from_scalar("gaussian_full")?,
            )?;
            out.set_name_and_value(1, "means", mat_to_r_matrix(means.as_ref(), None, None)?)?;
            out.set_name_and_value(2, "covariances", vec_mat_to_r_array(covariances)?)?;
            Ok(out.into())
        }
        HmmEmissionParams::Poisson { rates } => {
            let mut out = OwnedListSexp::new(2, true)?;
            out.set_name_and_value(0, "kind", OwnedStringSexp::try_from_scalar("poisson")?)?;
            out.set_name_and_value(1, "rates", mat_to_r_matrix(rates.as_ref(), None, None)?)?;
            Ok(out.into())
        }
    }
}

#[savvy]
struct HmmHandle {
    fit: HmmFit,
}

#[savvy]
impl HmmHandle {
    fn fit(
        x: Sexp,
        n_states: i32,
        emission: &str,
        max_iter: i32,
        tol: f64,
        n_init: i32,
        init_method: &str,
        cov_reg: f64,
        dirichlet_prior: f64,
        seed: i32,
        n_symbols: Option<i32>,
        lengths: Option<Sexp>,
    ) -> savvy::Result<Self> {
        let k = validate_positive_usize(n_states, "n_states")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let tl = validate_scalar_f64(tol, "tol")?;
        let ni = validate_positive_usize(n_init, "n_init")?;
        let init_m = parse_hmm_init_method(init_method)?;
        let cr = validate_scalar_f64(cov_reg, "cov_reg")?;
        let dp = validate_scalar_f64(dirichlet_prior, "dirichlet_prior")?;
        let sd = validate_seed(seed)?;
        let ns = parse_opt_positive_usize(n_symbols, "n_symbols")?;

        if let Some(len_sexp) = lengths {
            if !len_sexp.is_null() {
                let r = RealSexp::try_from(x).map_err(|_| {
                    savvy::Error::new(
                        "when `lengths` is provided, `x` must be a numeric vector or matrix",
                    )
                })?;
                let mat = extract_real_mat_or_col(&r, "x")?;
                let lens = validate_nonneg_usize_sexp(len_sexp, "lengths")?;
                let em = parse_hmm_emission(emission, mat.ncols(), ns, std::slice::from_ref(&mat))?;
                let cfg = HmmConfig::new(k, em)
                    .with_max_iter(mi)
                    .with_tol(tl)
                    .with_n_init(ni)
                    .with_init_method(init_m)
                    .with_cov_reg(cr)
                    .with_dirichlet_prior(dp)
                    .with_seed(sd);
                let fit = HmmModel::fit_concatenated(mat.as_ref(), &lens, &cfg).map_err(so_err)?;
                return Ok(Self { fit });
            }
        }

        let seqs = extract_hmm_sequences(x, "x")?;
        let dim = seqs.first().map_or(0, Mat::ncols);
        let em = parse_hmm_emission(emission, dim, ns, &seqs)?;
        let cfg = HmmConfig::new(k, em)
            .with_max_iter(mi)
            .with_tol(tl)
            .with_n_init(ni)
            .with_init_method(init_m)
            .with_cov_reg(cr)
            .with_dirichlet_prior(dp)
            .with_seed(sd);
        let fit = if seqs.len() == 1 {
            HmmModel::fit(seqs[0].as_ref(), &cfg).map_err(so_err)?
        } else {
            let refs: Vec<_> = seqs.iter().map(Mat::as_ref).collect();
            HmmModel::fit_sequences(&refs, &cfg).map_err(so_err)?
        };
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let f = &self.fit;
        let mut out = OwnedListSexp::new(15, true)?;
        out.set_name_and_value(
            0,
            "n_states",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_states))?,
        )?;
        out.set_name_and_value(
            1,
            "emission",
            OwnedStringSexp::try_from_scalar(hmm_emission_label(f.emission))?,
        )?;
        out.set_name_and_value(
            2,
            "start_prob",
            OwnedRealSexp::try_from_slice(&f.start_prob)?,
        )?;
        out.set_name_and_value(
            3,
            "trans_mat",
            mat_to_r_matrix(f.trans_mat.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            4,
            "emission_params",
            hmm_emission_params_to_r(&f.emission_params)?,
        )?;
        out.set_name_and_value(
            5,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(
            6,
            "map_objective",
            OwnedRealSexp::try_from_scalar(f.map_objective)?,
        )?;
        out.set_name_and_value(
            7,
            "n_free_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_free_params))?,
        )?;
        out.set_name_and_value(
            8,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(
            9,
            "n_sequences",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_sequences))?,
        )?;
        out.set_name_and_value(10, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(11, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            12,
            "n_iter",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_iter))?,
        )?;
        out.set_name_and_value(13, "converged", scalar_bool(f.converged)?)?;
        out.set_name_and_value(
            14,
            "log_likelihood_history",
            OwnedRealSexp::try_from_slice(&f.log_likelihood_history)?,
        )?;
        Ok(out.into())
    }

    fn score(&self, x: Sexp, lengths: Option<Sexp>) -> savvy::Result<Sexp> {
        if let Some(len_sexp) = lengths {
            if !len_sexp.is_null() {
                let r = RealSexp::try_from(x).map_err(|_| {
                    savvy::Error::new(
                        "when `lengths` is provided, `x` must be a numeric vector or matrix",
                    )
                })?;
                let mat = extract_real_mat_or_col(&r, "x")?;
                let lens = validate_nonneg_usize_sexp(len_sexp, "lengths")?;
                let mut total = 0usize;
                for (idx, &l) in lens.iter().enumerate() {
                    if l == 0 {
                        return Err(savvy::Error::new(format!(
                            "lengths[{}] must be >= 1",
                            idx + 1
                        )));
                    }
                    total = total
                        .checked_add(l)
                        .ok_or_else(|| savvy::Error::new("sum(lengths) overflowed usize"))?;
                }
                if total != mat.nrows() {
                    return Err(savvy::Error::new(format!(
                        "sum(lengths) = {total} does not match nrow(x) = {}",
                        mat.nrows()
                    )));
                }
                let d = mat.ncols();
                let mut owned = Vec::with_capacity(lens.len());
                let mut off = 0usize;
                for &l in &lens {
                    owned.push(Mat::from_fn(l, d, |row, col| mat[(off + row, col)]));
                    off += l;
                }
                let refs: Vec<_> = owned.iter().map(Mat::as_ref).collect();
                let ll = self.fit.score_sequences(&refs).map_err(so_err)?;
                return Ok(OwnedRealSexp::try_from_scalar(ll)?.into());
            }
        }

        let seqs = extract_hmm_sequences(x, "x")?;
        let ll = if seqs.len() == 1 {
            self.fit.score(seqs[0].as_ref()).map_err(so_err)?
        } else {
            let refs: Vec<_> = seqs.iter().map(Mat::as_ref).collect();
            self.fit.score_sequences(&refs).map_err(so_err)?
        };
        Ok(OwnedRealSexp::try_from_scalar(ll)?.into())
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let mat = extract_real_mat_or_col(&x, "x")?;
        let path = self.fit.predict(mat.as_ref()).map_err(so_err)?;
        usize_vec_to_r_1based_sexp(&path)
    }

    fn predict_proba(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let mat = extract_real_mat_or_col(&x, "x")?;
        let probs = self.fit.predict_proba(mat.as_ref()).map_err(so_err)?;
        mat_to_r_matrix(probs.as_ref(), None, None)
    }

    fn sample(&self, n_steps: i32, seed: i32) -> savvy::Result<Sexp> {
        let ns = validate_positive_usize(n_steps, "n_steps")?;
        let sd = validate_seed(seed)?;
        let (obs, states) = self.fit.sample(ns, sd).map_err(so_err)?;
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(
            0,
            "observations",
            mat_to_r_matrix(obs.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(1, "states", usize_vec_to_r_1based_sexp(&states)?)?;
        Ok(out.into())
    }
}

// ============================================================================
// 13. Hawkes Self-Exciting Point Processes (HawkesProcess)
// ============================================================================

fn extract_hawkes_dims_1based(
    dims: Option<Sexp>,
    n_events: usize,
    n_dims: usize,
    name: &str,
) -> savvy::Result<Vec<usize>> {
    match dims {
        Some(s) if !s.is_null() => {
            let raw = validate_nonneg_usize_sexp(s, name)?;
            let mut out = Vec::with_capacity(raw.len());
            for (idx, v) in raw.into_iter().enumerate() {
                if v == 0 || v > n_dims {
                    return Err(savvy::Error::new(format!(
                        "`{name}[{}]` must be a 1-based dimension index in 1..={n_dims}, got {v}",
                        idx + 1
                    )));
                }
                out.push(v - 1);
            }
            Ok(out)
        }
        _ => {
            if n_dims != 1 {
                return Err(savvy::Error::new(format!(
                    "`{name}` is required for multivariate Hawkes processes with n_dims = {n_dims}"
                )));
            }
            Ok(vec![0usize; n_events])
        }
    }
}

fn extract_hawkes_alpha(sexp: Sexp, name: &str) -> savvy::Result<Vec<Mat<f64>>> {
    match sexp.into_typed() {
        TypedSexp::Real(r) => match r.get_dim() {
            None => {
                let sl = validate_finite_real_slice(name, r.as_slice())?;
                if sl.len() != 1 {
                    return Err(savvy::Error::new(format!(
                        "`{name}` must be a scalar, 2D (D x D) matrix, 3D (M x D x D) array, or list of matrices"
                    )));
                }
                Ok(vec![Mat::from_fn(1, 1, |_, _| sl[0])])
            }
            Some(dim) if dim.len() == 2 => {
                let mr = real_matrix_as_mat_ref(&r, name)?;
                Ok(vec![mr.to_owned_mat()])
            }
            Some(dim) if dim.len() == 3 => {
                let m_exp = validate_positive_usize(dim[0], name)?;
                let nrow = validate_positive_usize(dim[1], name)?;
                let ncol = validate_positive_usize(dim[2], name)?;
                let raw = validate_finite_real_slice(name, r.as_slice())?;
                if raw.len() != m_exp * nrow * ncol {
                    return Err(savvy::Error::new(format!(
                        "`{name}` length {} does not match dim ({m_exp}, {nrow}, {ncol})",
                        raw.len()
                    )));
                }
                let mut out = Vec::with_capacity(m_exp);
                for m in 0..m_exp {
                    out.push(Mat::from_fn(nrow, ncol, |i, j| {
                        raw[m + m_exp * (i + nrow * j)]
                    }));
                }
                Ok(out)
            }
            Some(dim) => Err(savvy::Error::new(format!(
                "`{name}` array must be 2D or 3D, got {}-dimensional array",
                dim.len()
            ))),
        },
        TypedSexp::List(list) => {
            if list.is_empty() {
                return Err(savvy::Error::new(format!(
                    "`{name}` list must not be empty"
                )));
            }
            let mut out = Vec::with_capacity(list.len());
            for (idx, (_, elem)) in list.iter().enumerate() {
                let r = RealSexp::try_from(elem).map_err(|_| {
                    savvy::Error::new(format!(
                        "`{name}[[{}]]` must be a 2D numeric matrix",
                        idx + 1
                    ))
                })?;
                let mr = real_matrix_as_mat_ref(&r, name)?;
                out.push(mr.to_owned_mat());
            }
            Ok(out)
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "`{name}` must be a scalar, matrix, 3D array, or list of matrices, got `{ty}`"
            )))
        }
    }
}

fn hawkes_sim_to_r(sim: HawkesSimulation) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "times", OwnedRealSexp::try_from_slice(&sim.times)?)?;
    out.set_name_and_value(1, "dims", usize_vec_to_r_1based_sexp(&sim.dims)?)?;
    out.set_name_and_value(2, "t_end", OwnedRealSexp::try_from_scalar(sim.t_end)?)?;
    out.set_name_and_value(3, "truncated", scalar_bool(sim.truncated)?)?;
    Ok(out.into())
}

#[savvy]
struct HawkesHandle {
    fit: HawkesFit,
}

#[savvy]
impl HawkesHandle {
    fn fit(
        times: RealSexp,
        decay: &str,
        n_exp: i32,
        max_iter: i32,
        tol: f64,
        n_restarts: i32,
        seed: i32,
        dims: Option<Sexp>,
        n_dims: Option<i32>,
        t_end: Option<f64>,
        fixed_beta: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let ne = validate_positive_usize(n_exp, "n_exp")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let tl = validate_scalar_f64(tol, "tol")?;
        let nr = validate_positive_usize(n_restarts, "n_restarts")?;
        let sd = validate_seed(seed)?;
        let te = parse_opt_scalar_f64(t_end, "t_end")?;
        let nd_opt = parse_opt_positive_usize(n_dims, "n_dims")?;

        let decay_spec = match decay.to_ascii_lowercase().as_str() {
            "estimated" => {
                if fixed_beta.is_some() {
                    return Err(savvy::Error::new(
                        "`fixed_beta` may only be supplied when decay = 'fixed'",
                    ));
                }
                HawkesDecaySpec::Estimated { n_exp: ne }
            }
            "fixed" => {
                let fb = fixed_beta.ok_or_else(|| {
                    savvy::Error::new("decay = 'fixed' requires `fixed_beta` to be provided")
                })?;
                let sl = validate_finite_real_slice("fixed_beta", fb.as_slice())?;
                HawkesDecaySpec::Fixed(sl.to_vec())
            }
            other => {
                return Err(savvy::Error::new(format!(
                    "invalid Hawkes decay `{other}` (expected 'estimated' or 'fixed')"
                )));
            }
        };

        let cfg = HawkesConfig::default()
            .with_decay(decay_spec)
            .with_max_iter(mi)
            .with_tol(tl)
            .with_n_restarts(nr)
            .with_seed(sd);

        let fit = match dims {
            Some(d_sexp) if !d_sexp.is_null() => {
                let raw_dims = validate_nonneg_usize_sexp(d_sexp, "dims")?;
                let mut zero_dims = Vec::with_capacity(raw_dims.len());
                let mut max_d = 0usize;
                for (idx, v) in raw_dims.into_iter().enumerate() {
                    if v == 0 {
                        return Err(savvy::Error::new(format!(
                            "`dims[{}]` must be a 1-based dimension index >= 1, got 0",
                            idx + 1
                        )));
                    }
                    if v > max_d {
                        max_d = v;
                    }
                    zero_dims.push(v - 1);
                }
                let resolved_d = nd_opt.unwrap_or_else(|| max_d.max(1));
                HawkesProcess::fit(ts, &zero_dims, resolved_d, te, &cfg).map_err(so_err)?
            }
            _ => {
                if let Some(d) = nd_opt {
                    if d != 1 {
                        return Err(savvy::Error::new(format!(
                            "`dims` is required when n_dims = {d} > 1"
                        )));
                    }
                }
                HawkesProcess::fit_univariate(ts, te, &cfg).map_err(so_err)?
            }
        };
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let f = &self.fit;
        let mut out = OwnedListSexp::new(17, true)?;
        out.set_name_and_value(
            0,
            "n_dims",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_dims))?,
        )?;
        out.set_name_and_value(
            1,
            "n_exp",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_exp))?,
        )?;
        out.set_name_and_value(
            2,
            "n_events",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_events))?,
        )?;
        out.set_name_and_value(3, "t_end", OwnedRealSexp::try_from_scalar(f.t_end)?)?;
        out.set_name_and_value(4, "baseline", OwnedRealSexp::try_from_slice(&f.baseline)?)?;
        out.set_name_and_value(5, "alpha", vec_mat_to_r_array(&f.alpha)?)?;
        out.set_name_and_value(6, "beta", OwnedRealSexp::try_from_slice(&f.beta)?)?;
        out.set_name_and_value(
            7,
            "branching_matrix",
            mat_to_r_matrix(f.branching_matrix.as_ref(), None, None)?,
        )?;
        out.set_name_and_value(
            8,
            "branching_ratio",
            OwnedRealSexp::try_from_scalar(f.branching_ratio)?,
        )?;
        out.set_name_and_value(9, "is_stable", scalar_bool(f.is_stable)?)?;
        out.set_name_and_value(
            10,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(11, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(12, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            13,
            "n_free_params",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_free_params))?,
        )?;
        out.set_name_and_value(14, "converged", scalar_bool(f.converged)?)?;
        out.set_name_and_value(
            15,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.iterations))?,
        )?;
        out.set_name_and_value(
            16,
            "grad_norm",
            OwnedRealSexp::try_from_scalar(f.grad_norm)?,
        )?;
        Ok(out.into())
    }

    fn log_likelihood_at(
        &self,
        times: RealSexp,
        dims: Option<Sexp>,
        t_end: Option<f64>,
    ) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let ds = extract_hawkes_dims_1based(dims, ts.len(), self.fit.n_dims, "dims")?;
        let te = parse_opt_scalar_f64(t_end, "t_end")?;
        let ll = self.fit.log_likelihood_at(ts, &ds, te).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(ll)?.into())
    }

    fn intensity_at(
        &self,
        query_times: RealSexp,
        history_times: RealSexp,
        history_dims: Option<Sexp>,
    ) -> savvy::Result<Sexp> {
        let qt = validate_finite_real_slice("query_times", query_times.as_slice())?;
        let ht = validate_finite_real_slice("history_times", history_times.as_slice())?;
        let hd =
            extract_hawkes_dims_1based(history_dims, ht.len(), self.fit.n_dims, "history_dims")?;
        let lam = self.fit.intensity_at(qt, ht, &hd).map_err(so_err)?;
        mat_to_r_matrix(lam.as_ref(), None, None)
    }

    fn compensator(&self, times: RealSexp, dims: Option<Sexp>) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let ds = extract_hawkes_dims_1based(dims, ts.len(), self.fit.n_dims, "dims")?;
        let taus = self.fit.compensator(ts, &ds).map_err(so_err)?;
        let mut out = OwnedListSexp::new(taus.len(), false)?;
        for (i, v) in taus.iter().enumerate() {
            out.set_value(i, OwnedRealSexp::try_from_slice(v)?)?;
        }
        Ok(out.into())
    }

    fn ks_goodness_of_fit(&self, times: RealSexp, dims: Option<Sexp>) -> savvy::Result<Sexp> {
        let ts = validate_finite_real_slice("times", times.as_slice())?;
        let ds = extract_hawkes_dims_1based(dims, ts.len(), self.fit.n_dims, "dims")?;
        let gof = self.fit.ks_goodness_of_fit(ts, &ds).map_err(so_err)?;

        let mut per_dim = OwnedListSexp::new(gof.per_dim.len(), false)?;
        for (i, ht) in gof.per_dim.into_iter().enumerate() {
            per_dim.set_value(i, hypothesis_test_to_r(ht)?)?;
        }
        let mut taus = OwnedListSexp::new(gof.rescaled_interarrivals.len(), false)?;
        for (i, v) in gof.rescaled_interarrivals.iter().enumerate() {
            taus.set_value(i, OwnedRealSexp::try_from_slice(v)?)?;
        }

        let mut out = OwnedListSexp::new(3, true)?;
        out.set_name_and_value(0, "pooled", hypothesis_test_to_r(gof.pooled)?)?;
        out.set_name_and_value(1, "per_dim", per_dim)?;
        out.set_name_and_value(2, "rescaled_interarrivals", taus)?;
        Ok(out.into())
    }

    fn simulate(&self, t_end: f64, max_events: i32, seed: i32) -> savvy::Result<Sexp> {
        let te = validate_scalar_f64(t_end, "t_end")?;
        let me = validate_positive_usize(max_events, "max_events")?;
        let sd = validate_seed(seed)?;
        let sim = self.fit.simulate(te, me, sd).map_err(so_err)?;
        hawkes_sim_to_r(sim)
    }
}

#[savvy]
fn rs_tsa_hawkes_simulate(
    baseline: RealSexp,
    alpha: Sexp,
    beta: RealSexp,
    t_end: f64,
    max_events: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let mu = validate_finite_real_slice("baseline", baseline.as_slice())?;
    let a_mats = extract_hawkes_alpha(alpha, "alpha")?;
    let b_vec = validate_finite_real_slice("beta", beta.as_slice())?;
    let te = validate_scalar_f64(t_end, "t_end")?;
    let me = validate_positive_usize(max_events, "max_events")?;
    let sd = validate_seed(seed)?;
    let sim = HawkesProcess::simulate(mu, &a_mats, b_vec, te, me, sd).map_err(so_err)?;
    hawkes_sim_to_r(sim)
}

#[savvy]
fn rs_tsa_hawkes_loglik_grad(
    times: RealSexp,
    t_end: f64,
    baseline: RealSexp,
    alpha: Sexp,
    beta: RealSexp,
    dims: Option<Sexp>,
) -> savvy::Result<Sexp> {
    let ts = validate_finite_real_slice("times", times.as_slice())?;
    let te = validate_scalar_f64(t_end, "t_end")?;
    let mu = validate_finite_real_slice("baseline", baseline.as_slice())?;
    let a_mats = extract_hawkes_alpha(alpha, "alpha")?;
    let b_vec = validate_finite_real_slice("beta", beta.as_slice())?;
    let ds = extract_hawkes_dims_1based(dims, ts.len(), mu.len(), "dims")?;
    let (ll, g_mu, g_alpha, g_beta) =
        HawkesProcess::log_likelihood_and_grad(ts, &ds, te, mu, &a_mats, b_vec).map_err(so_err)?;

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(0, "log_likelihood", OwnedRealSexp::try_from_scalar(ll)?)?;
    out.set_name_and_value(1, "grad_baseline", OwnedRealSexp::try_from_slice(&g_mu)?)?;
    out.set_name_and_value(2, "grad_alpha", vec_mat_to_r_array(&g_alpha)?)?;
    out.set_name_and_value(3, "grad_beta", OwnedRealSexp::try_from_slice(&g_beta)?)?;
    Ok(out.into())
}

// ============================================================================
// 14. Intermittent Demand, AutoCes, TBATS, Seasonal Naive & Batch ForecastRunner
// ============================================================================

fn parse_ces_seasonality(name: &str) -> savvy::Result<CesSeasonality> {
    match name.to_ascii_lowercase().as_str() {
        "none" | "n" => Ok(CesSeasonality::None),
        "simple" | "s" => Ok(CesSeasonality::Simple),
        "partial" | "p" => Ok(CesSeasonality::Partial),
        "full" | "f" => Ok(CesSeasonality::Full),
        other => Err(savvy::Error::new(format!(
            "invalid CES seasonality `{other}` (expected 'none', 'simple', 'partial', or 'full')"
        ))),
    }
}

fn ces_seasonality_label(s: CesSeasonality) -> &'static str {
    match s {
        CesSeasonality::None => "none",
        CesSeasonality::Simple => "simple",
        CesSeasonality::Partial => "partial",
        CesSeasonality::Full => "full",
    }
}

#[savvy]
fn rs_tsa_seasonal_naive_forecast(
    y: RealSexp,
    period: i32,
    steps: i32,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let per = validate_positive_usize(period, "period")?;
    let h = validate_positive_usize(steps, "h")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let fc = seasonal_naive_forecast(ys, per, h, a).map_err(so_err)?;
    forecast_result_to_r(fc)
}

#[savvy]
struct IntermittentHandle {
    fit: IntermittentFit,
}

#[savvy]
impl IntermittentHandle {
    fn fit_croston_classic(y: RealSexp, alpha: Option<f64>) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let fit = match parse_opt_scalar_f64(alpha, "alpha")? {
            Some(a) => CrostonClassic::fit(ys, a).map_err(so_err)?,
            None => CrostonClassic::fit_default(ys).map_err(so_err)?,
        };
        Ok(Self { fit })
    }

    fn fit_croston_sba(y: RealSexp, alpha: Option<f64>) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let fit = match parse_opt_scalar_f64(alpha, "alpha")? {
            Some(a) => CrostonSba::fit(ys, a).map_err(so_err)?,
            None => CrostonSba::fit_default(ys).map_err(so_err)?,
        };
        Ok(Self { fit })
    }

    fn fit_tsb(y: RealSexp, alpha_d: Option<f64>, alpha_p: Option<f64>) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let ad = parse_opt_scalar_f64(alpha_d, "alpha_d")?;
        let ap = parse_opt_scalar_f64(alpha_p, "alpha_p")?;
        let fit = match (ad, ap) {
            (None, None) => Tsb::fit_default(ys).map_err(so_err)?,
            (d_opt, p_opt) => {
                Tsb::fit(ys, d_opt.unwrap_or(0.1), p_opt.unwrap_or(0.1)).map_err(so_err)?
            }
        };
        Ok(Self { fit })
    }

    fn fit_adida(y: RealSexp) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let fit = Adida::fit(ys).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn fit_imapa(y: RealSexp) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let fit = Imapa::fit(ys).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let f = &self.fit;
        let mut out = OwnedListSexp::new(10, true)?;
        out.set_name_and_value(
            0,
            "model_name",
            OwnedStringSexp::try_from_scalar(&f.model_name)?,
        )?;
        out.set_name_and_value(
            1,
            "point_forecast",
            OwnedRealSexp::try_from_scalar(f.point_forecast)?,
        )?;
        out.set_name_and_value(2, "fitted", OwnedRealSexp::try_from_slice(&f.fitted)?)?;
        out.set_name_and_value(3, "residuals", OwnedRealSexp::try_from_slice(&f.residuals)?)?;
        out.set_name_and_value(4, "sigma", OwnedRealSexp::try_from_scalar(f.sigma)?)?;
        out.set_name_and_value(
            5,
            "alpha_demand",
            OwnedRealSexp::try_from_scalar(f.alpha_demand)?,
        )?;
        out.set_name_and_value(6, "alpha_interval", opt_f64_to_sexp(f.alpha_interval)?)?;
        out.set_name_and_value(
            7,
            "aggregation_level",
            opt_usize_to_sexp(f.aggregation_level)?,
        )?;
        out.set_name_and_value(
            8,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(
            9,
            "n_nonzero",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_nonzero))?,
        )?;
        Ok(out.into())
    }

    fn forecast(&self, steps: i32, alpha: f64) -> savvy::Result<Sexp> {
        let h = validate_positive_usize(steps, "h")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let fc = self.fit.forecast(h, a).map_err(so_err)?;
        forecast_result_to_r(fc)
    }
}

#[savvy]
struct AutoCesHandle {
    fit: AutoCesFit,
}

#[savvy]
impl AutoCesHandle {
    fn fit(
        y: RealSexp,
        period: i32,
        max_iter: i32,
        seasonality: Option<&str>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let per = validate_positive_usize(period, "period")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let mut builder = AutoCesConfig::builder().with_period(per).with_max_iter(mi);
        if let Some(s) = seasonality {
            builder = builder.with_seasonality(parse_ces_seasonality(s)?);
        }
        let cfg = builder.build().map_err(so_err)?;
        let fit = AutoCes::fit(ys, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let f = &self.fit;
        let mut out = OwnedListSexp::new(14, true)?;
        out.set_name_and_value(
            0,
            "seasonality",
            OwnedStringSexp::try_from_scalar(ces_seasonality_label(f.seasonality))?,
        )?;
        out.set_name_and_value(
            1,
            "period",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.period))?,
        )?;
        out.set_name_and_value(2, "alpha_0", OwnedRealSexp::try_from_scalar(f.alpha_0)?)?;
        out.set_name_and_value(3, "alpha_1", OwnedRealSexp::try_from_scalar(f.alpha_1)?)?;
        out.set_name_and_value(4, "beta_0", opt_f64_to_sexp(f.beta_0)?)?;
        out.set_name_and_value(5, "beta_1", opt_f64_to_sexp(f.beta_1)?)?;
        out.set_name_and_value(6, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            7,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(8, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(9, "aicc", OwnedRealSexp::try_from_scalar(f.aicc)?)?;
        out.set_name_and_value(10, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(11, "fitted", OwnedRealSexp::try_from_slice(&f.fitted)?)?;
        out.set_name_and_value(
            12,
            "residuals",
            OwnedRealSexp::try_from_slice(&f.residuals)?,
        )?;
        out.set_name_and_value(
            13,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        Ok(out.into())
    }

    fn forecast(&self, steps: i32, alpha: f64) -> savvy::Result<Sexp> {
        let h = validate_positive_usize(steps, "h")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let fc = self.fit.forecast(h, a).map_err(so_err)?;
        forecast_result_to_r(fc)
    }
}

#[savvy]
struct TbatsHandle {
    fit: TbatsFit,
}

#[savvy]
impl TbatsHandle {
    fn fit(
        y: RealSexp,
        use_arma_errors: bool,
        bias_adjust: bool,
        max_harmonics: i32,
        max_iter: i32,
        seasonal_periods: Option<Sexp>,
        use_box_cox: Option<bool>,
        use_trend: Option<bool>,
        use_damped_trend: Option<bool>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let mh = validate_positive_usize(max_harmonics, "max_harmonics")?;
        let mi = validate_positive_usize(max_iter, "max_iter")?;
        let mut builder = TbatsConfig::builder()
            .with_arma_errors(use_arma_errors)
            .with_bias_adjust(bias_adjust)
            .with_max_harmonics(mh)
            .with_max_iter(mi);
        if let Some(sp) = seasonal_periods {
            if !sp.is_null() {
                let periods = validate_nonneg_usize_sexp(sp, "seasonal_periods")?;
                builder = builder.with_seasonal_periods(periods);
            }
        }
        if let Some(v) = use_box_cox {
            builder = builder.with_box_cox(v);
        }
        if let Some(v) = use_trend {
            builder = builder.with_trend(v);
        }
        if let Some(v) = use_damped_trend {
            builder = builder.with_damped_trend(v);
        }
        let cfg = builder.build().map_err(so_err)?;
        let fit = Tbats::fit(ys, &cfg).map_err(so_err)?;
        Ok(Self { fit })
    }

    fn to_list(&self) -> savvy::Result<Sexp> {
        let f = &self.fit;
        let mut out = OwnedListSexp::new(21, true)?;
        out.set_name_and_value(
            0,
            "seasonal_periods",
            usize_vec_to_sexp(&f.seasonal_periods)?,
        )?;
        out.set_name_and_value(1, "harmonics", usize_vec_to_sexp(&f.harmonics)?)?;
        out.set_name_and_value(2, "box_cox_lambda", opt_f64_to_sexp(f.box_cox_lambda)?)?;
        out.set_name_and_value(3, "use_trend", scalar_bool(f.use_trend)?)?;
        out.set_name_and_value(4, "use_damped_trend", scalar_bool(f.use_damped_trend)?)?;
        out.set_name_and_value(5, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        out.set_name_and_value(6, "beta", opt_f64_to_sexp(f.beta)?)?;
        out.set_name_and_value(7, "phi", opt_f64_to_sexp(f.phi)?)?;
        out.set_name_and_value(8, "gamma_1", OwnedRealSexp::try_from_slice(&f.gamma_1)?)?;
        out.set_name_and_value(9, "gamma_2", OwnedRealSexp::try_from_slice(&f.gamma_2)?)?;
        out.set_name_and_value(10, "ar_coefs", OwnedRealSexp::try_from_slice(&f.ar_coefs)?)?;
        out.set_name_and_value(11, "ma_coefs", OwnedRealSexp::try_from_slice(&f.ma_coefs)?)?;
        out.set_name_and_value(12, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            13,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(14, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(15, "aicc", OwnedRealSexp::try_from_scalar(f.aicc)?)?;
        out.set_name_and_value(16, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(17, "fitted", OwnedRealSexp::try_from_slice(&f.fitted)?)?;
        out.set_name_and_value(
            18,
            "residuals",
            OwnedRealSexp::try_from_slice(&f.residuals)?,
        )?;
        out.set_name_and_value(
            19,
            "nobs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(20, "bias_adjust", scalar_bool(f.bias_adjust)?)?;
        Ok(out.into())
    }

    fn forecast(&self, steps: i32, alpha: f64) -> savvy::Result<Sexp> {
        let h = validate_positive_usize(steps, "h")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let fc = self.fit.forecast(h, a).map_err(so_err)?;
        forecast_result_to_r(fc)
    }
}

fn list_get_named(list: &ListSexp, key: &str) -> Option<Sexp> {
    for (nm, val) in list.iter() {
        if nm == key && !val.is_null() {
            return Some(val);
        }
    }
    None
}

fn list_opt_string(list: &ListSexp, key: &str) -> savvy::Result<Option<String>> {
    match list_get_named(list, key) {
        None => Ok(None),
        Some(val) => {
            let s = StringSexp::try_from(val).map_err(|_| {
                savvy::Error::new(format!("`{key}` in model spec must be a character scalar"))
            })?;
            if s.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{key}` in model spec must have length 1"
                )));
            }
            let raw = s.iter().next().unwrap_or("");
            if raw.is_na() {
                return Err(savvy::Error::new(format!(
                    "`{key}` in model spec must not be NA"
                )));
            }
            Ok(Some(raw.to_owned()))
        }
    }
}

fn list_opt_usize(list: &ListSexp, key: &str) -> savvy::Result<Option<usize>> {
    match list_get_named(list, key) {
        None => Ok(None),
        Some(val) => {
            let vec = validate_nonneg_usize_sexp(val, key)?;
            if vec.len() != 1 {
                return Err(savvy::Error::new(format!(
                    "`{key}` in model spec must be a single non-negative integer"
                )));
            }
            Ok(Some(vec[0]))
        }
    }
}

fn list_opt_f64(list: &ListSexp, key: &str) -> savvy::Result<Option<f64>> {
    match list_get_named(list, key) {
        None => Ok(None),
        Some(val) => match val.into_typed() {
            TypedSexp::Real(r) => {
                let sl = r.as_slice();
                if sl.len() != 1 {
                    return Err(savvy::Error::new(format!(
                        "`{key}` in model spec must be a numeric scalar"
                    )));
                }
                Ok(Some(validate_scalar_f64(sl[0], key)?))
            }
            TypedSexp::Integer(iv) => {
                let sl = iv.as_slice();
                if sl.len() != 1 || is_r_na_int(sl[0]) {
                    return Err(savvy::Error::new(format!(
                        "`{key}` in model spec must be a finite numeric scalar"
                    )));
                }
                Ok(Some(f64::from(sl[0])))
            }
            other => {
                let ty = Sexp(other.into()).get_human_readable_type_name();
                Err(savvy::Error::new(format!(
                    "`{key}` in model spec must be numeric, got `{ty}`"
                )))
            }
        },
    }
}

fn list_opt_bool(list: &ListSexp, key: &str) -> savvy::Result<Option<bool>> {
    match list_get_named(list, key) {
        None => Ok(None),
        Some(val) => {
            let lgl = LogicalSexp::try_from(val).map_err(|_| {
                savvy::Error::new(format!("`{key}` in model spec must be logical TRUE/FALSE"))
            })?;
            let raw = lgl.as_slice_raw();
            if raw.len() != 1 || is_r_na_logical(raw[0]) {
                return Err(savvy::Error::new(format!(
                    "`{key}` in model spec must be a single non-NA logical"
                )));
            }
            Ok(Some(raw[0] != 0))
        }
    }
}

fn parse_batch_model_spec_sexp(elem: Sexp) -> savvy::Result<BatchModelSpec> {
    match elem.into_typed() {
        TypedSexp::String(s) => {
            if s.len() != 1 {
                return Err(savvy::Error::new(
                    "string element of `models` must be a single model name",
                ));
            }
            let name = s.iter().next().unwrap_or("");
            if name.is_na() {
                return Err(savvy::Error::new("model name in `models` must not be NA"));
            }
            match name.to_ascii_lowercase().as_str() {
                "auto_arima" | "auto-arima" => {
                    Ok(BatchModelSpec::AutoArima(AutoArimaConfig::default()))
                }
                "ets" => Ok(BatchModelSpec::Ets {
                    spec: parse_ets_spec("additive", "none", "none", None)?,
                    config: EtsConfig { max_iter: 250 },
                }),
                "theta" => Ok(BatchModelSpec::Theta { period: 1 }),
                "croston_classic" | "croston-classic" => {
                    Ok(BatchModelSpec::CrostonClassic { alpha: 0.1 })
                }
                "croston_sba" | "croston-sba" => Ok(BatchModelSpec::CrostonSba { alpha: 0.1 }),
                "tsb" => Ok(BatchModelSpec::Tsb {
                    alpha_d: 0.1,
                    alpha_p: 0.1,
                }),
                "adida" => Ok(BatchModelSpec::Adida),
                "imapa" => Ok(BatchModelSpec::Imapa),
                "auto_ces" | "auto-ces" | "ces" => {
                    Ok(BatchModelSpec::AutoCes(AutoCesConfig::default()))
                }
                "tbats" => Ok(BatchModelSpec::Tbats(TbatsConfig::default())),
                "seasonal_naive" | "seasonal-naive" | "snaive" => {
                    Ok(BatchModelSpec::SeasonalNaive { period: 1 })
                }
                other => Err(savvy::Error::new(format!(
                    "invalid BatchModelSpec `{other}` (expected 'auto_arima', 'ets', 'theta', 'croston_classic', 'croston_sba', 'tsb', 'adida', 'imapa', 'auto_ces', 'tbats', or 'seasonal_naive')"
                ))),
            }
        }
        TypedSexp::List(list) => {
            let name = list_opt_string(&list, "model")?.ok_or_else(|| {
                savvy::Error::new("list model spec requires a `model` character entry")
            })?;
            match name.to_ascii_lowercase().as_str() {
                "auto_arima" | "auto-arima" => {
                    let mut cfg = AutoArimaConfig::default();
                    if let Some(v) = list_opt_usize(&list, "max_p")? {
                        cfg.max_p = v;
                    }
                    if let Some(v) = list_opt_usize(&list, "max_d")? {
                        cfg.max_d = v;
                    }
                    if let Some(v) = list_opt_usize(&list, "max_q")? {
                        cfg.max_q = v;
                    }
                    if let Some(v) = list_opt_usize(&list, "d")? {
                        cfg.d = Some(v);
                    }
                    if let Some(v) = list_opt_usize(&list, "period")? {
                        cfg.period = v;
                    }
                    if let Some(v) = list_opt_usize(&list, "max_sp")? {
                        cfg.max_sp = v;
                    }
                    if let Some(v) = list_opt_usize(&list, "max_sd")? {
                        cfg.max_sd = v;
                    }
                    if let Some(v) = list_opt_usize(&list, "max_sq")? {
                        cfg.max_sq = v;
                    }
                    if let Some(v) = list_opt_usize(&list, "sd")? {
                        cfg.sd = Some(v);
                    }
                    if let Some(crit) = list_opt_string(&list, "criterion")? {
                        cfg.criterion = parse_auto_arima_criterion(&crit)?;
                    }
                    if let Some(v) = list_opt_usize(&list, "max_models")? {
                        cfg.max_models = v;
                    }
                    Ok(BatchModelSpec::AutoArima(cfg))
                }
                "ets" => {
                    let err =
                        list_opt_string(&list, "error")?.unwrap_or_else(|| "additive".to_owned());
                    let tr = list_opt_string(&list, "trend")?.unwrap_or_else(|| "none".to_owned());
                    let seas =
                        list_opt_string(&list, "seasonal")?.unwrap_or_else(|| "none".to_owned());
                    let period = list_opt_usize(&list, "period")?;
                    let max_iter = list_opt_usize(&list, "max_iter")?.unwrap_or(250);
                    Ok(BatchModelSpec::Ets {
                        spec: parse_ets_spec(&err, &tr, &seas, period)?,
                        config: EtsConfig { max_iter },
                    })
                }
                "theta" => Ok(BatchModelSpec::Theta {
                    period: list_opt_usize(&list, "period")?.unwrap_or(1),
                }),
                "croston_classic" | "croston-classic" => Ok(BatchModelSpec::CrostonClassic {
                    alpha: list_opt_f64(&list, "alpha")?.unwrap_or(0.1),
                }),
                "croston_sba" | "croston-sba" => Ok(BatchModelSpec::CrostonSba {
                    alpha: list_opt_f64(&list, "alpha")?.unwrap_or(0.1),
                }),
                "tsb" => Ok(BatchModelSpec::Tsb {
                    alpha_d: list_opt_f64(&list, "alpha_d")?.unwrap_or(0.1),
                    alpha_p: list_opt_f64(&list, "alpha_p")?.unwrap_or(0.1),
                }),
                "adida" => Ok(BatchModelSpec::Adida),
                "imapa" => Ok(BatchModelSpec::Imapa),
                "auto_ces" | "auto-ces" | "ces" => {
                    let mut b = AutoCesConfig::builder();
                    if let Some(p) = list_opt_usize(&list, "period")? {
                        b = b.with_period(p);
                    }
                    if let Some(s) = list_opt_string(&list, "seasonality")? {
                        b = b.with_seasonality(parse_ces_seasonality(&s)?);
                    }
                    if let Some(m) = list_opt_usize(&list, "max_iter")? {
                        b = b.with_max_iter(m);
                    }
                    Ok(BatchModelSpec::AutoCes(b.build().map_err(so_err)?))
                }
                "tbats" => {
                    let mut b = TbatsConfig::builder();
                    if let Some(sp) = list_get_named(&list, "seasonal_periods") {
                        let periods = validate_nonneg_usize_sexp(sp, "seasonal_periods")?;
                        b = b.with_seasonal_periods(periods);
                    }
                    if let Some(v) = list_opt_bool(&list, "use_box_cox")? {
                        b = b.with_box_cox(v);
                    }
                    if let Some(v) = list_opt_bool(&list, "use_trend")? {
                        b = b.with_trend(v);
                    }
                    if let Some(v) = list_opt_bool(&list, "use_damped_trend")? {
                        b = b.with_damped_trend(v);
                    }
                    if let Some(v) = list_opt_bool(&list, "use_arma_errors")? {
                        b = b.with_arma_errors(v);
                    }
                    if let Some(v) = list_opt_bool(&list, "bias_adjust")? {
                        b = b.with_bias_adjust(v);
                    }
                    if let Some(v) = list_opt_usize(&list, "max_harmonics")? {
                        b = b.with_max_harmonics(v);
                    }
                    if let Some(v) = list_opt_usize(&list, "max_iter")? {
                        b = b.with_max_iter(v);
                    }
                    Ok(BatchModelSpec::Tbats(b.build().map_err(so_err)?))
                }
                "seasonal_naive" | "seasonal-naive" | "snaive" => {
                    Ok(BatchModelSpec::SeasonalNaive {
                        period: list_opt_usize(&list, "period")?.unwrap_or(1),
                    })
                }
                other => Err(savvy::Error::new(format!(
                    "invalid BatchModelSpec model `{other}`"
                ))),
            }
        }
        other => {
            let ty = Sexp(other.into()).get_human_readable_type_name();
            Err(savvy::Error::new(format!(
                "each entry of `models` must be a character string or named config list, got `{ty}`"
            )))
        }
    }
}

fn extract_panel_series_vec(series_list: &ListSexp) -> savvy::Result<Vec<PanelSeries>> {
    if series_list.is_empty() {
        return Err(savvy::Error::new("`series` must not be empty"));
    }
    let mut out = Vec::with_capacity(series_list.len());
    for (idx, (_, elem)) in series_list.iter().enumerate() {
        let entry = ListSexp::try_from(elem).map_err(|_| {
            savvy::Error::new(format!(
                "`series[[{}]]` must be a named list(unique_id, ds, y)",
                idx + 1
            ))
        })?;
        let uid = list_opt_string(&entry, "unique_id")?.ok_or_else(|| {
            savvy::Error::new(format!("`series[[{}]]` missing `unique_id`", idx + 1))
        })?;
        let y_sexp = list_get_named(&entry, "y")
            .ok_or_else(|| savvy::Error::new(format!("`series[[{}]]` missing `y`", idx + 1)))?;
        let y_real = RealSexp::try_from(y_sexp)
            .map_err(|_| savvy::Error::new(format!("`series[[{}]]$y` must be numeric", idx + 1)))?;
        let y_vec = validate_finite_real_slice("y", y_real.as_slice())?.to_vec();
        let ds_vec = match list_get_named(&entry, "ds") {
            Some(ds_sexp) => {
                let ds_real = RealSexp::try_from(ds_sexp).map_err(|_| {
                    savvy::Error::new(format!("`series[[{}]]$ds` must be numeric", idx + 1))
                })?;
                validate_finite_real_slice("ds", ds_real.as_slice())?.to_vec()
            }
            None => (1..=y_vec.len()).map(|i| i as f64).collect(),
        };
        let ps = PanelSeries::new(uid, ds_vec, y_vec).map_err(so_err)?;
        out.push(ps);
    }
    Ok(out)
}

#[savvy]
fn rs_tsa_forecast_runner(
    series: ListSexp,
    models: ListSexp,
    horizon: i32,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let panel = extract_panel_series_vec(&series)?;
    if models.is_empty() {
        return Err(savvy::Error::new("`models` must not be empty"));
    }
    let mut specs = Vec::with_capacity(models.len());
    for (_, elem) in models.iter() {
        specs.push(parse_batch_model_spec_sexp(elem)?);
    }
    let h = validate_positive_usize(horizon, "h")?;
    let a = validate_scalar_f64(alpha, "alpha")?;
    let cfg = ForecastRunnerConfig::builder()
        .with_models(specs)
        .with_horizon(h)
        .with_alpha(a)
        .build()
        .map_err(so_err)?;
    let runner = ForecastRunner::new(cfg).map_err(so_err)?;
    let res = runner.forecast_panel(&panel).map_err(so_err)?;

    let mut series_out = OwnedListSexp::new(res.series.len(), true)?;
    for (idx, sf) in res.series.into_iter().enumerate() {
        let mut fc_list = OwnedListSexp::new(sf.forecasts.len(), true)?;
        for (m_idx, (m_name, fc)) in sf.model_names.iter().zip(sf.forecasts).enumerate() {
            fc_list.set_name_and_value(m_idx, m_name, forecast_result_to_r(fc)?)?;
        }
        let mut item = OwnedListSexp::new(3, true)?;
        item.set_name_and_value(
            0,
            "unique_id",
            OwnedStringSexp::try_from_scalar(&sf.unique_id)?,
        )?;
        item.set_name_and_value(
            1,
            "model_names",
            OwnedStringSexp::try_from_slice(&sf.model_names)?,
        )?;
        item.set_name_and_value(2, "forecasts", fc_list)?;
        series_out.set_name_and_value(idx, &sf.unique_id, item)?;
    }

    let mut out = OwnedListSexp::new(4, true)?;
    out.set_name_and_value(
        0,
        "horizon",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.horizon))?,
    )?;
    out.set_name_and_value(1, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(2, "level", OwnedRealSexp::try_from_scalar(1.0 - res.alpha)?)?;
    out.set_name_and_value(3, "series", series_out)?;
    Ok(out.into())
}
