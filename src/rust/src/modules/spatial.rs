//! Spatial econometrics, exploratory spatial data analysis (ESDA), geographically weighted
//! regression (GWR/MGWR), geostatistics, 2D FEM SPDE Matérn GMRF inference, and 2D spatial
//! point processes (`so-spatial`).

use savvy::{
    savvy, IntegerSexp, ListSexp, LogicalSexp, NullSexp, OwnedIntegerSexp, OwnedListSexp,
    OwnedLogicalSexp, OwnedRealSexp, OwnedStringSexp, RealSexp, Sexp, StringSexp, TypedSexp,
};
use so_linalg::SparseCsc;
use so_spatial::{
    bivariate_moran, csr_envelope, empirical_variogram, fit_variogram, geary_c, getis_ord_g,
    getis_ord_gi_star, join_counts, local_moran_lisa, moran_i, pair_correlation_g, ripley_k,
    ripley_l, spatial_lm_tests, spatial_log_det, Contiguity, CsrEnvelopeConfig, CsrEnvelopeResult,
    CsrEnvelopeSummary, CsrProcessKind, EdgeCorrection, EmpiricalVariogram, EsdaConfig,
    FemSpdeMatern, GearyResult, GetisOrdGResult, GetisOrdLocalResult, GwrConfig, GwrCriterion,
    GwrFit, GwrKernel, GwrModel, GwrSigmaMode, IslandPolicy, JoinCountStat, JoinCountsResult,
    JoinSampling, KnnSymmetry, KrigingLooCv, KrigingPrediction, LisaConfig, LisaQuadrant,
    LisaResult, LogDetMethod, LogDetResult, MgwrConfig, MgwrConvergence, MgwrFit, MgwrModel,
    MoranResult, OrdinaryKriging, PairCorrelationResult, RectWindow, RipleyKResult, RipleyLResult,
    SarFit, SarModel, SararFit, SararModel, SdmFit, SdmModel, SemFit, SemModel, SlxFit, SlxModel,
    SpatialGmConfig, SpatialGmFit, SpatialGmMethod, SpatialGmModel, SpatialImpactRow,
    SpatialImpacts, SpatialLmTests, SpatialMlConfig, SpatialWeights, SpdePosterior,
    TriangularMesh2d, UniversalKriging, VarianceAssumption, VariogramEstimator, VariogramFit,
    VariogramModelKind, WeightStyle,
};

use crate::convert::{
    conf_int_to_r, conf_ints_to_r_matrix, hypothesis_test_to_r, mat_to_r_matrix, named_real_vec,
    opt_string_vec, parse_alternative, scalar_bool, so_err, usize_to_i32,
};
use crate::modules::infer::{InferEstimateVecHandle, InferSampleHandle};
use crate::na_bridge::{
    extract_r_table, is_r_na_int, parse_missing_policy, process_logical_slice,
    real_matrix_as_mat_ref, validate_finite_real_slice, validate_nonneg_usize,
    validate_positive_usize, validate_scalar_f64, validate_seed,
};

// ============================================================================
// Enum & argument parsing helpers
// ============================================================================

fn parse_contiguity(name: &str) -> savvy::Result<Contiguity> {
    match name.to_ascii_lowercase().as_str() {
        "rook" => Ok(Contiguity::Rook),
        "queen" => Ok(Contiguity::Queen),
        other => Err(savvy::Error::new(format!(
            "invalid contiguity `{other}` (expected 'rook' or 'queen')"
        ))),
    }
}

fn parse_knn_symmetry(name: &str) -> savvy::Result<KnnSymmetry> {
    match name.to_ascii_lowercase().as_str() {
        "none" => Ok(KnnSymmetry::None),
        "mutual" => Ok(KnnSymmetry::Mutual),
        "union" => Ok(KnnSymmetry::Union),
        other => Err(savvy::Error::new(format!(
            "invalid knn symmetry `{other}` (expected 'none', 'mutual', or 'union')"
        ))),
    }
}

fn parse_weight_style(name: &str) -> savvy::Result<WeightStyle> {
    match name.to_ascii_lowercase().as_str() {
        "binary" | "b" => Ok(WeightStyle::Binary),
        "row" | "w" => Ok(WeightStyle::Row),
        "global" | "c" => Ok(WeightStyle::Global),
        "variance_stabilizing" | "variance-stabilizing" | "s" | "v" => {
            Ok(WeightStyle::VarianceStabilizing)
        }
        other => Err(savvy::Error::new(format!(
            "invalid weight style `{other}` (expected 'binary', 'row', 'global', or 'variance_stabilizing')"
        ))),
    }
}

fn weight_style_str(style: WeightStyle) -> &'static str {
    match style {
        WeightStyle::Binary => "binary",
        WeightStyle::Row => "row",
        WeightStyle::Global => "global",
        WeightStyle::VarianceStabilizing => "variance_stabilizing",
    }
}

fn parse_island_policy(name: &str) -> savvy::Result<IslandPolicy> {
    match name.to_ascii_lowercase().as_str() {
        "error" => Ok(IslandPolicy::Error),
        "allow_zero" | "allow-zero" | "zero" => Ok(IslandPolicy::AllowZero),
        other => Err(savvy::Error::new(format!(
            "invalid island_policy `{other}` (expected 'error' or 'allow_zero')"
        ))),
    }
}

fn island_policy_str(policy: IslandPolicy) -> &'static str {
    match policy {
        IslandPolicy::Error => "error",
        IslandPolicy::AllowZero => "allow_zero",
    }
}

fn parse_log_det_method(
    name: &str,
    order: Option<i32>,
    n_probes: Option<i32>,
    seed: u64,
) -> savvy::Result<LogDetMethod> {
    let ord = match order {
        Some(v) => Some(validate_positive_usize(v, "log_det_order")?),
        None => None,
    };
    let probes = match n_probes {
        Some(v) => Some(validate_positive_usize(v, "log_det_probes")?),
        None => None,
    };
    match name.to_ascii_lowercase().as_str() {
        "auto" => Ok(LogDetMethod::Auto),
        "exact_sparse_sym" | "exact-sparse-sym" => Ok(LogDetMethod::ExactSparseSym),
        "exact_dense_eig" | "exact-dense-eig" => Ok(LogDetMethod::ExactDenseEig),
        "chebyshev" => Ok(LogDetMethod::Chebyshev {
            order: ord.unwrap_or(5),
            n_probes: probes.unwrap_or(64),
            seed,
        }),
        "barry_pace_mc" | "barry-pace-mc" | "mc" => Ok(LogDetMethod::BarryPaceMc {
            n_probes: probes.unwrap_or(30),
            order: ord.unwrap_or(30),
            seed,
        }),
        "exact_sparse_lu" | "exact-sparse-lu" => Ok(LogDetMethod::ExactSparseLu),
        other => Err(savvy::Error::new(format!(
            "invalid log_det method `{other}` (expected 'auto', 'exact_sparse_sym', 'exact_dense_eig', 'chebyshev', 'barry_pace_mc', or 'exact_sparse_lu')"
        ))),
    }
}

fn log_det_method_str(method: LogDetMethod) -> &'static str {
    match method {
        LogDetMethod::Auto => "auto",
        LogDetMethod::ExactSparseSym => "exact_sparse_sym",
        LogDetMethod::ExactDenseEig => "exact_dense_eig",
        LogDetMethod::Chebyshev { .. } => "chebyshev",
        LogDetMethod::BarryPaceMc { .. } => "barry_pace_mc",
        LogDetMethod::ExactSparseLu => "exact_sparse_lu",
    }
}

fn parse_variance_assumption(name: &str) -> savvy::Result<VarianceAssumption> {
    match name.to_ascii_lowercase().as_str() {
        "randomization" => Ok(VarianceAssumption::Randomization),
        "normality" => Ok(VarianceAssumption::Normality),
        other => Err(savvy::Error::new(format!(
            "invalid assumption `{other}` (expected 'randomization' or 'normality')"
        ))),
    }
}

fn variance_assumption_str(assumption: VarianceAssumption) -> &'static str {
    match assumption {
        VarianceAssumption::Randomization => "randomization",
        VarianceAssumption::Normality => "normality",
    }
}

fn parse_join_sampling(name: &str) -> savvy::Result<JoinSampling> {
    match name.to_ascii_lowercase().as_str() {
        "free" => Ok(JoinSampling::Free),
        "non_free" | "non-free" | "nonfree" => Ok(JoinSampling::NonFree),
        other => Err(savvy::Error::new(format!(
            "invalid sampling `{other}` (expected 'free' or 'non_free')"
        ))),
    }
}

fn join_sampling_str(sampling: JoinSampling) -> &'static str {
    match sampling {
        JoinSampling::Free => "free",
        JoinSampling::NonFree => "non_free",
    }
}

fn lisa_quadrant_str(q: LisaQuadrant) -> &'static str {
    match q {
        LisaQuadrant::HH => "hh",
        LisaQuadrant::LH => "lh",
        LisaQuadrant::LL => "ll",
        LisaQuadrant::HL => "hl",
        LisaQuadrant::Island => "island",
    }
}

fn parse_spatial_gm_method(name: &str) -> savvy::Result<SpatialGmMethod> {
    match name.to_ascii_lowercase().as_str() {
        "lag_2sls" | "lag-2sls" | "2sls" | "stsls" => Ok(SpatialGmMethod::Lag2Sls),
        "error_gm" | "error-gm" => Ok(SpatialGmMethod::ErrorGm),
        "error_gm_het" | "error-gm-het" => Ok(SpatialGmMethod::ErrorGmHet),
        "combo_gstsls" | "combo-gstsls" | "gstsls" => Ok(SpatialGmMethod::ComboGstsls),
        other => Err(savvy::Error::new(format!(
            "invalid spatial GM method `{other}` (expected 'lag_2sls', 'error_gm', 'error_gm_het', or 'combo_gstsls')"
        ))),
    }
}

fn spatial_gm_method_str(method: SpatialGmMethod) -> &'static str {
    match method {
        SpatialGmMethod::Lag2Sls => "lag_2sls",
        SpatialGmMethod::ErrorGm => "error_gm",
        SpatialGmMethod::ErrorGmHet => "error_gm_het",
        SpatialGmMethod::ComboGstsls => "combo_gstsls",
    }
}

fn parse_gwr_kernel(name: &str) -> savvy::Result<GwrKernel> {
    match name.to_ascii_lowercase().as_str() {
        "gaussian" => Ok(GwrKernel::Gaussian),
        "exponential" => Ok(GwrKernel::Exponential),
        "bisquare" => Ok(GwrKernel::Bisquare),
        "tricube" => Ok(GwrKernel::Tricube),
        other => Err(savvy::Error::new(format!(
            "invalid GWR kernel `{other}` (expected 'gaussian', 'exponential', 'bisquare', or 'tricube')"
        ))),
    }
}

fn gwr_kernel_str(kernel: GwrKernel) -> &'static str {
    match kernel {
        GwrKernel::Gaussian => "gaussian",
        GwrKernel::Exponential => "exponential",
        GwrKernel::Bisquare => "bisquare",
        GwrKernel::Tricube => "tricube",
    }
}

fn parse_gwr_criterion(name: &str) -> savvy::Result<GwrCriterion> {
    match name.to_ascii_lowercase().as_str() {
        "aicc" => Ok(GwrCriterion::Aicc),
        "cv" => Ok(GwrCriterion::Cv),
        other => Err(savvy::Error::new(format!(
            "invalid GWR criterion `{other}` (expected 'aicc' or 'cv')"
        ))),
    }
}

fn gwr_criterion_str(criterion: GwrCriterion) -> &'static str {
    match criterion {
        GwrCriterion::Aicc => "aicc",
        GwrCriterion::Cv => "cv",
    }
}

fn parse_gwr_sigma_mode(name: &str) -> savvy::Result<GwrSigmaMode> {
    match name.to_ascii_lowercase().as_str() {
        "normalized_trace" | "normalized-trace" => Ok(GwrSigmaMode::NormalizedTrace),
        "simple_trace" | "simple-trace" => Ok(GwrSigmaMode::SimpleTrace),
        other => Err(savvy::Error::new(format!(
            "invalid sigma_mode `{other}` (expected 'normalized_trace' or 'simple_trace')"
        ))),
    }
}

fn parse_mgwr_convergence(name: &str) -> savvy::Result<MgwrConvergence> {
    match name.to_ascii_lowercase().as_str() {
        "soc_f" | "soc-f" => Ok(MgwrConvergence::SocF),
        "soc_rss" | "soc-rss" => Ok(MgwrConvergence::SocRss),
        other => Err(savvy::Error::new(format!(
            "invalid convergence `{other}` (expected 'soc_f' or 'soc_rss')"
        ))),
    }
}

fn parse_variogram_estimator(name: &str) -> savvy::Result<VariogramEstimator> {
    match name.to_ascii_lowercase().as_str() {
        "matheron" => Ok(VariogramEstimator::Matheron),
        "cressie_hawkins" | "cressie-hawkins" => Ok(VariogramEstimator::CressieHawkins),
        other => Err(savvy::Error::new(format!(
            "invalid variogram estimator `{other}` (expected 'matheron' or 'cressie_hawkins')"
        ))),
    }
}

fn variogram_estimator_str(est: VariogramEstimator) -> &'static str {
    match est {
        VariogramEstimator::Matheron => "matheron",
        VariogramEstimator::CressieHawkins => "cressie_hawkins",
    }
}

fn parse_variogram_model_kind(name: &str, nu: f64) -> savvy::Result<VariogramModelKind> {
    let nu_val = validate_scalar_f64(nu, "nu")?;
    match name.to_ascii_lowercase().as_str() {
        "spherical" | "sph" => Ok(VariogramModelKind::Spherical),
        "exponential" | "exp" => Ok(VariogramModelKind::Exponential),
        "gaussian" | "gau" => Ok(VariogramModelKind::Gaussian),
        "matern" | "mat" => Ok(VariogramModelKind::Matern { nu: nu_val }),
        other => Err(savvy::Error::new(format!(
            "invalid variogram model `{other}` (expected 'spherical', 'exponential', 'gaussian', or 'matern')"
        ))),
    }
}

fn variogram_model_str(kind: VariogramModelKind) -> &'static str {
    match kind {
        VariogramModelKind::Spherical => "spherical",
        VariogramModelKind::Exponential => "exponential",
        VariogramModelKind::Gaussian => "gaussian",
        VariogramModelKind::Matern { .. } => "matern",
    }
}

fn variogram_model_nu(kind: VariogramModelKind) -> Option<f64> {
    match kind {
        VariogramModelKind::Matern { nu } => Some(nu),
        _ => None,
    }
}

fn parse_edge_correction(name: &str) -> savvy::Result<EdgeCorrection> {
    match name.to_ascii_lowercase().as_str() {
        "isotropic" | "iso" | "ripley" => Ok(EdgeCorrection::Isotropic),
        "translation" | "trans" => Ok(EdgeCorrection::Translation),
        "border" => Ok(EdgeCorrection::Border),
        "none" | "uncorrected" => Ok(EdgeCorrection::None),
        other => Err(savvy::Error::new(format!(
            "invalid edge correction `{other}` (expected 'isotropic', 'translation', 'border', or 'none')"
        ))),
    }
}

fn edge_correction_str(corr: EdgeCorrection) -> &'static str {
    match corr {
        EdgeCorrection::Isotropic => "isotropic",
        EdgeCorrection::Translation => "translation",
        EdgeCorrection::Border => "border",
        EdgeCorrection::None => "none",
    }
}

fn parse_csr_summary(name: &str) -> savvy::Result<CsrEnvelopeSummary> {
    match name.to_ascii_lowercase().as_str() {
        "k" | "ripley_k" | "ripley-k" => Ok(CsrEnvelopeSummary::RipleyK),
        "l" | "ripley_l" | "ripley-l" => Ok(CsrEnvelopeSummary::RipleyL),
        "centered_l" | "centered-l" | "l_centered" | "l-centered" | "l_r" | "l-r" => {
            Ok(CsrEnvelopeSummary::CenteredL)
        }
        "g" | "pcf" | "pair_correlation_g" | "pair-correlation-g" => {
            Ok(CsrEnvelopeSummary::PairCorrelationG)
        }
        other => Err(savvy::Error::new(format!(
            "invalid CSR envelope summary `{other}` (expected 'k', 'l', 'centered_l', or 'g')"
        ))),
    }
}

fn csr_summary_str(summary: CsrEnvelopeSummary) -> &'static str {
    match summary {
        CsrEnvelopeSummary::RipleyK => "k",
        CsrEnvelopeSummary::RipleyL => "l",
        CsrEnvelopeSummary::CenteredL => "centered_l",
        CsrEnvelopeSummary::PairCorrelationG => "g",
    }
}

fn parse_csr_process(name: &str) -> savvy::Result<CsrProcessKind> {
    match name.to_ascii_lowercase().as_str() {
        "binomial_fixed_n" | "binomial-fixed-n" | "binomial" | "fixed_n" | "fixed-n" => {
            Ok(CsrProcessKind::BinomialFixedN)
        }
        "poisson" => Ok(CsrProcessKind::Poisson),
        other => Err(savvy::Error::new(format!(
            "invalid CSR null process `{other}` (expected 'binomial_fixed_n' or 'poisson')"
        ))),
    }
}

// ============================================================================
// Geometry, index & sparse marshaling helpers
// ============================================================================

fn extract_nonneg_int_vec(sexp: &IntegerSexp, name: &str) -> savvy::Result<Vec<usize>> {
    let raw = sexp.as_slice();
    let mut out = Vec::with_capacity(raw.len());
    for (idx, &v) in raw.iter().enumerate() {
        if is_r_na_int(v) {
            return Err(savvy::Error::new(format!(
                "missing value in `{name}` at 1-based index {}: found NA_integer_",
                idx + 1
            )));
        }
        let u = usize::try_from(v).map_err(|_| {
            savvy::Error::new(format!(
                "`{name}` must contain non-negative integers, got {v} at 1-based index {}",
                idx + 1
            ))
        })?;
        out.push(u);
    }
    Ok(out)
}

fn extract_points_2d(mat_sexp: &RealSexp, name: &str) -> savvy::Result<Vec<[f64; 2]>> {
    let mat = real_matrix_as_mat_ref(mat_sexp, name)?;
    if mat.ncols() != 2 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be an (n x 2) numeric matrix, got ({} x {})",
            mat.nrows(),
            mat.ncols()
        )));
    }
    let mut out = Vec::with_capacity(mat.nrows());
    for i in 0..mat.nrows() {
        out.push([mat[(i, 0)], mat[(i, 1)]]);
    }
    Ok(out)
}

fn extract_point_2d(vec_sexp: &RealSexp, name: &str) -> savvy::Result<[f64; 2]> {
    let s = validate_finite_real_slice(name, vec_sexp.as_slice())?;
    if s.len() != 2 {
        return Err(savvy::Error::new(format!(
            "`{name}` must be a length-2 numeric vector, got length {}",
            s.len()
        )));
    }
    Ok([s[0], s[1]])
}

fn extract_bounds_pair(
    sexp: Option<RealSexp>,
    name: &str,
    default: (f64, f64),
) -> savvy::Result<(f64, f64)> {
    match sexp {
        None => Ok(default),
        Some(r) => {
            let s = validate_finite_real_slice(name, r.as_slice())?;
            if s.len() != 2 {
                return Err(savvy::Error::new(format!(
                    "`{name}` must be a length-2 (min, max) numeric vector, got length {}",
                    s.len()
                )));
            }
            Ok((s[0], s[1]))
        }
    }
}

fn extract_polygon_rings(rings: &ListSexp) -> savvy::Result<Vec<Vec<[f64; 2]>>> {
    if rings.is_empty() {
        return Err(savvy::Error::new(
            "`rings` must be a non-empty list of (m x 2) numeric vertex matrices",
        ));
    }
    let mut out = Vec::with_capacity(rings.len());
    for (idx, (_, elem)) in rings.iter().enumerate() {
        match elem.into_typed() {
            TypedSexp::Real(r) => {
                out.push(extract_points_2d(&r, &format!("rings[[{}]]", idx + 1))?);
            }
            _ => {
                return Err(savvy::Error::new(format!(
                    "`rings[[{}]]` must be an (m x 2) numeric matrix",
                    idx + 1
                )));
            }
        }
    }
    Ok(out)
}

fn extract_triangles_1based(tris: &IntegerSexp) -> savvy::Result<Vec<[usize; 3]>> {
    let dim = tris.get_dim().ok_or_else(|| {
        savvy::Error::new("`triangles` must be an (m x 3) 1-based integer matrix")
    })?;
    if dim.len() != 2 || dim[1] != 3 || dim[0] <= 0 {
        return Err(savvy::Error::new(format!(
            "`triangles` must have positive shape (m x 3), got {:?}",
            dim
        )));
    }
    let m =
        usize::try_from(dim[0]).map_err(|_| savvy::Error::new("invalid `triangles` row count"))?;
    let raw = tris.as_slice();
    let mut out = Vec::with_capacity(m);
    for i in 0..m {
        let mut tri = [0usize; 3];
        for (c, slot) in tri.iter_mut().enumerate() {
            let v = raw[c * m + i];
            if is_r_na_int(v) {
                return Err(savvy::Error::new(format!(
                    "`triangles` contains NA_integer_ at row {}, col {}",
                    i + 1,
                    c + 1
                )));
            }
            if v < 1 {
                return Err(savvy::Error::new(format!(
                    "`triangles` requires 1-based positive vertex indices, got {v} at row {}, col {}",
                    i + 1,
                    c + 1
                )));
            }
            let u = usize::try_from(v - 1)
                .map_err(|_| savvy::Error::new(format!("invalid triangle vertex index {v}")))?;
            *slot = u;
        }
        out.push(tri);
    }
    Ok(out)
}

fn extract_rect_window(
    window: Option<RealSexp>,
    coords: so_linalg::MatRef<'_, f64>,
) -> savvy::Result<RectWindow> {
    match window {
        None => RectWindow::from_points_padded(coords, 0.0).map_err(so_err),
        Some(w) => {
            let s = validate_finite_real_slice("window", w.as_slice())?;
            if s.len() != 4 {
                return Err(savvy::Error::new(format!(
                    "`window` must be a length-4 numeric vector c(x_min, x_max, y_min, y_max), got length {}",
                    s.len()
                )));
            }
            RectWindow::new(s[0], s[1], s[2], s[3]).map_err(so_err)
        }
    }
}

fn usize_vec_to_r_int(v: &[usize]) -> savvy::Result<Sexp> {
    let vals: Vec<i32> = v.iter().map(|&u| usize_to_i32(u)).collect();
    Ok(OwnedIntegerSexp::try_from_slice(&vals)?.into())
}

fn usize_vec_to_r_1based_int(v: &[usize]) -> savvy::Result<Sexp> {
    let vals: Vec<i32> = v
        .iter()
        .map(|&u| usize_to_i32(u.saturating_add(1)))
        .collect();
    Ok(OwnedIntegerSexp::try_from_slice(&vals)?.into())
}

fn points_2d_to_r_matrix(pts: &[[f64; 2]]) -> savvy::Result<Sexp> {
    let n = pts.len();
    let mut out = OwnedRealSexp::new(n * 2)?;
    {
        let buf = out.as_mut_slice();
        for (i, p) in pts.iter().enumerate() {
            buf[i] = p[0];
            buf[n + i] = p[1];
        }
    }
    out.set_dim(&[n, 2])?;
    let mut dimnames = OwnedListSexp::new(2, false)?;
    dimnames.set_value(0, NullSexp)?;
    dimnames.set_value(1, OwnedStringSexp::try_from_slice(["x", "y"])?)?;
    out.set_attrib("dimnames", dimnames.into())?;
    Ok(out.into())
}

fn triangles_to_r_1based_matrix(tris: &[[usize; 3]]) -> savvy::Result<Sexp> {
    let m = tris.len();
    let mut out = OwnedIntegerSexp::new(m * 3)?;
    {
        let buf = out.as_mut_slice();
        for (i, t) in tris.iter().enumerate() {
            buf[i] = usize_to_i32(t[0].saturating_add(1));
            buf[m + i] = usize_to_i32(t[1].saturating_add(1));
            buf[2 * m + i] = usize_to_i32(t[2].saturating_add(1));
        }
    }
    out.set_dim(&[m, 3])?;
    Ok(out.into())
}

fn sparse_csc_to_r(csc: &SparseCsc) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "nrows",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(csc.nrows()))?,
    )?;
    out.set_name_and_value(
        1,
        "ncols",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(csc.ncols()))?,
    )?;
    out.set_name_and_value(
        2,
        "nnz",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(csc.nnz()))?,
    )?;
    out.set_name_and_value(3, "col_ptr", usize_vec_to_r_int(csc.col_ptr())?)?;
    out.set_name_and_value(4, "row_idx", usize_vec_to_r_int(csc.row_idx())?)?;
    out.set_name_and_value(5, "values", OwnedRealSexp::try_from_slice(csc.values())?)?;
    Ok(out.into())
}

fn opt_f64_to_r(val: Option<f64>) -> savvy::Result<Sexp> {
    match val {
        Some(v) => Ok(OwnedRealSexp::try_from_scalar(v)?.into()),
        None => Ok(NullSexp.into()),
    }
}

fn opt_f64_vec_to_r(val: Option<&[f64]>) -> savvy::Result<Sexp> {
    match val {
        Some(v) => Ok(OwnedRealSexp::try_from_slice(v)?.into()),
        None => Ok(NullSexp.into()),
    }
}

fn pair_f64_to_r(pair: (f64, f64)) -> savvy::Result<Sexp> {
    Ok(OwnedRealSexp::try_from_slice([pair.0, pair.1])?.into())
}

#[allow(
    clippy::too_many_arguments,
    reason = "builds full SpatialMlConfig from R arguments"
)]
fn build_spatial_ml_config(
    log_det: &str,
    log_det_order: Option<i32>,
    log_det_probes: Option<i32>,
    tol: f64,
    max_iter: i32,
    alpha: f64,
    hutchinson_probes: i32,
    seed: i32,
    col_names: Option<Vec<String>>,
) -> savvy::Result<SpatialMlConfig> {
    let seed_u64 = validate_seed(seed)?;
    let method = parse_log_det_method(log_det, log_det_order, log_det_probes, seed_u64)?;
    let cfg = SpatialMlConfig {
        log_det: method,
        tol: validate_scalar_f64(tol, "tol")?,
        max_iter: validate_positive_usize(max_iter, "max_iter")?,
        alpha: validate_scalar_f64(alpha, "alpha")?,
        hutchinson_probes: validate_positive_usize(hutchinson_probes, "hutchinson_probes")?,
        seed: seed_u64,
        col_names,
    };
    cfg.validate().map_err(so_err)?;
    Ok(cfg)
}

// ============================================================================
// Result serializers
// ============================================================================

fn log_det_to_r(res: &LogDetResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "log_det", OwnedRealSexp::try_from_scalar(res.log_det)?)?;
    out.set_name_and_value(
        1,
        "derivative",
        OwnedRealSexp::try_from_scalar(res.derivative)?,
    )?;
    out.set_name_and_value(2, "std_error", opt_f64_to_r(res.std_error)?)?;
    out.set_name_and_value(3, "rho_bounds", pair_f64_to_r(res.rho_bounds)?)?;
    out.set_name_and_value(
        4,
        "method_used",
        OwnedStringSexp::try_from_scalar(log_det_method_str(res.method_used))?,
    )?;
    Ok(out.into())
}

fn moran_to_r(res: &MoranResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "expected", OwnedRealSexp::try_from_scalar(res.expected)?)?;
    out.set_name_and_value(2, "variance", OwnedRealSexp::try_from_scalar(res.variance)?)?;
    out.set_name_and_value(3, "z_score", OwnedRealSexp::try_from_scalar(res.z_score)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(5, "p_perm", opt_f64_to_r(res.p_perm)?)?;
    out.set_name_and_value(6, "z_perm", opt_f64_to_r(res.z_perm)?)?;
    out.set_name_and_value(
        7,
        "permutations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.permutations))?,
    )?;
    out.set_name_and_value(
        8,
        "assumption",
        OwnedStringSexp::try_from_scalar(variance_assumption_str(res.assumption))?,
    )?;
    out.set_name_and_value(
        9,
        "alternative",
        OwnedStringSexp::try_from_scalar(res.alternative.to_string())?,
    )?;
    Ok(out.into())
}

fn lisa_to_r(res: &LisaResult) -> savvy::Result<Sexp> {
    let quads: Vec<&'static str> = res
        .quadrants
        .iter()
        .map(|&q| lisa_quadrant_str(q))
        .collect();
    let mut out = OwnedListSexp::new(11, true)?;
    out.set_name_and_value(0, "local_i", OwnedRealSexp::try_from_slice(&res.local_i)?)?;
    out.set_name_and_value(1, "expected", OwnedRealSexp::try_from_slice(&res.expected)?)?;
    out.set_name_and_value(2, "variance", OwnedRealSexp::try_from_slice(&res.variance)?)?;
    out.set_name_and_value(3, "z_scores", OwnedRealSexp::try_from_slice(&res.z_scores)?)?;
    out.set_name_and_value(4, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(5, "p_perm", opt_f64_vec_to_r(res.p_perm.as_deref())?)?;
    out.set_name_and_value(6, "p_fdr", OwnedRealSexp::try_from_slice(&res.p_fdr)?)?;
    out.set_name_and_value(7, "quadrants", OwnedStringSexp::try_from_slice(&quads)?)?;
    out.set_name_and_value(
        8,
        "significant_fdr",
        OwnedLogicalSexp::try_from_slice(&res.significant_fdr)?,
    )?;
    out.set_name_and_value(
        9,
        "permutations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.permutations))?,
    )?;
    out.set_name_and_value(10, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    Ok(out.into())
}

fn geary_to_r(res: &GearyResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "expected", OwnedRealSexp::try_from_scalar(res.expected)?)?;
    out.set_name_and_value(2, "variance", OwnedRealSexp::try_from_scalar(res.variance)?)?;
    out.set_name_and_value(3, "z_score", OwnedRealSexp::try_from_scalar(res.z_score)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(5, "p_perm", opt_f64_to_r(res.p_perm)?)?;
    out.set_name_and_value(6, "z_perm", opt_f64_to_r(res.z_perm)?)?;
    out.set_name_and_value(
        7,
        "permutations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.permutations))?,
    )?;
    out.set_name_and_value(
        8,
        "assumption",
        OwnedStringSexp::try_from_scalar(variance_assumption_str(res.assumption))?,
    )?;
    out.set_name_and_value(
        9,
        "alternative",
        OwnedStringSexp::try_from_scalar(res.alternative.to_string())?,
    )?;
    Ok(out.into())
}

fn getis_ord_g_to_r(res: &GetisOrdGResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(9, true)?;
    out.set_name_and_value(
        0,
        "statistic",
        OwnedRealSexp::try_from_scalar(res.statistic)?,
    )?;
    out.set_name_and_value(1, "expected", OwnedRealSexp::try_from_scalar(res.expected)?)?;
    out.set_name_and_value(2, "variance", OwnedRealSexp::try_from_scalar(res.variance)?)?;
    out.set_name_and_value(3, "z_score", OwnedRealSexp::try_from_scalar(res.z_score)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(res.p_value)?)?;
    out.set_name_and_value(5, "p_perm", opt_f64_to_r(res.p_perm)?)?;
    out.set_name_and_value(6, "z_perm", opt_f64_to_r(res.z_perm)?)?;
    out.set_name_and_value(
        7,
        "permutations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.permutations))?,
    )?;
    out.set_name_and_value(
        8,
        "alternative",
        OwnedStringSexp::try_from_scalar(res.alternative.to_string())?,
    )?;
    Ok(out.into())
}

fn getis_ord_local_to_r(res: &GetisOrdLocalResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(0, "z_scores", OwnedRealSexp::try_from_slice(&res.z_scores)?)?;
    out.set_name_and_value(1, "p_values", OwnedRealSexp::try_from_slice(&res.p_values)?)?;
    out.set_name_and_value(2, "p_perm", opt_f64_vec_to_r(res.p_perm.as_deref())?)?;
    out.set_name_and_value(3, "p_fdr", OwnedRealSexp::try_from_slice(&res.p_fdr)?)?;
    out.set_name_and_value(4, "star", scalar_bool(res.star)?)?;
    out.set_name_and_value(
        5,
        "permutations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.permutations))?,
    )?;
    Ok(out.into())
}

fn join_count_stat_to_r(stat: JoinCountStat) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(6, true)?;
    out.set_name_and_value(
        0,
        "observed",
        OwnedRealSexp::try_from_scalar(stat.observed)?,
    )?;
    out.set_name_and_value(
        1,
        "expected",
        OwnedRealSexp::try_from_scalar(stat.expected)?,
    )?;
    out.set_name_and_value(
        2,
        "variance",
        OwnedRealSexp::try_from_scalar(stat.variance)?,
    )?;
    out.set_name_and_value(3, "z_score", OwnedRealSexp::try_from_scalar(stat.z_score)?)?;
    out.set_name_and_value(4, "p_value", OwnedRealSexp::try_from_scalar(stat.p_value)?)?;
    out.set_name_and_value(5, "p_perm", opt_f64_to_r(stat.p_perm)?)?;
    Ok(out.into())
}

fn join_counts_to_r(res: &JoinCountsResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "bb", join_count_stat_to_r(res.bb)?)?;
    out.set_name_and_value(1, "ww", join_count_stat_to_r(res.ww)?)?;
    out.set_name_and_value(2, "bw", join_count_stat_to_r(res.bw)?)?;
    out.set_name_and_value(
        3,
        "n_black",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_black))?,
    )?;
    out.set_name_and_value(
        4,
        "n_white",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_white))?,
    )?;
    out.set_name_and_value(
        5,
        "sampling",
        OwnedStringSexp::try_from_scalar(join_sampling_str(res.sampling))?,
    )?;
    out.set_name_and_value(
        6,
        "permutations",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.permutations))?,
    )?;
    Ok(out.into())
}

fn spatial_lm_tests_to_r(res: &SpatialLmTests) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(5, true)?;
    out.set_name_and_value(0, "lm_error", hypothesis_test_to_r(res.lm_error.clone())?)?;
    out.set_name_and_value(1, "lm_lag", hypothesis_test_to_r(res.lm_lag.clone())?)?;
    out.set_name_and_value(2, "rlm_error", hypothesis_test_to_r(res.rlm_error.clone())?)?;
    out.set_name_and_value(3, "rlm_lag", hypothesis_test_to_r(res.rlm_lag.clone())?)?;
    out.set_name_and_value(4, "lm_sarma", hypothesis_test_to_r(res.lm_sarma.clone())?)?;
    Ok(out.into())
}

fn impact_row_to_r(row: &SpatialImpactRow) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(16, true)?;
    out.set_name_and_value(0, "name", OwnedStringSexp::try_from_scalar(&row.name)?)?;
    out.set_name_and_value(1, "direct", OwnedRealSexp::try_from_scalar(row.direct)?)?;
    out.set_name_and_value(
        2,
        "direct_se",
        OwnedRealSexp::try_from_scalar(row.direct_se)?,
    )?;
    out.set_name_and_value(3, "direct_z", OwnedRealSexp::try_from_scalar(row.direct_z)?)?;
    out.set_name_and_value(4, "direct_p", OwnedRealSexp::try_from_scalar(row.direct_p)?)?;
    out.set_name_and_value(5, "direct_ci", conf_int_to_r(row.direct_ci)?)?;
    out.set_name_and_value(6, "indirect", OwnedRealSexp::try_from_scalar(row.indirect)?)?;
    out.set_name_and_value(
        7,
        "indirect_se",
        OwnedRealSexp::try_from_scalar(row.indirect_se)?,
    )?;
    out.set_name_and_value(
        8,
        "indirect_z",
        OwnedRealSexp::try_from_scalar(row.indirect_z)?,
    )?;
    out.set_name_and_value(
        9,
        "indirect_p",
        OwnedRealSexp::try_from_scalar(row.indirect_p)?,
    )?;
    out.set_name_and_value(10, "indirect_ci", conf_int_to_r(row.indirect_ci)?)?;
    out.set_name_and_value(11, "total", OwnedRealSexp::try_from_scalar(row.total)?)?;
    out.set_name_and_value(
        12,
        "total_se",
        OwnedRealSexp::try_from_scalar(row.total_se)?,
    )?;
    out.set_name_and_value(13, "total_z", OwnedRealSexp::try_from_scalar(row.total_z)?)?;
    out.set_name_and_value(14, "total_p", OwnedRealSexp::try_from_scalar(row.total_p)?)?;
    out.set_name_and_value(15, "total_ci", conf_int_to_r(row.total_ci)?)?;
    Ok(out.into())
}

fn spatial_impacts_to_r(res: &SpatialImpacts) -> savvy::Result<Sexp> {
    let names: Vec<String> = res.rows.iter().map(|r| r.name.clone()).collect();
    let direct: Vec<f64> = res.rows.iter().map(|r| r.direct).collect();
    let direct_se: Vec<f64> = res.rows.iter().map(|r| r.direct_se).collect();
    let indirect: Vec<f64> = res.rows.iter().map(|r| r.indirect).collect();
    let indirect_se: Vec<f64> = res.rows.iter().map(|r| r.indirect_se).collect();
    let total: Vec<f64> = res.rows.iter().map(|r| r.total).collect();
    let total_se: Vec<f64> = res.rows.iter().map(|r| r.total_se).collect();

    let mut rows_list = OwnedListSexp::new(res.rows.len(), true)?;
    for (idx, row) in res.rows.iter().enumerate() {
        rows_list.set_name_and_value(idx, &row.name, impact_row_to_r(row)?)?;
    }

    let mut out = OwnedListSexp::new(10, true)?;
    out.set_name_and_value(0, "rows", rows_list)?;
    out.set_name_and_value(
        1,
        "n_sim",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_sim))?,
    )?;
    out.set_name_and_value(2, "alpha", OwnedRealSexp::try_from_scalar(res.alpha)?)?;
    out.set_name_and_value(3, "names", OwnedStringSexp::try_from_slice(&names)?)?;
    out.set_name_and_value(4, "direct", named_real_vec(&direct, &names)?)?;
    out.set_name_and_value(5, "direct_se", named_real_vec(&direct_se, &names)?)?;
    out.set_name_and_value(6, "indirect", named_real_vec(&indirect, &names)?)?;
    out.set_name_and_value(7, "indirect_se", named_real_vec(&indirect_se, &names)?)?;
    out.set_name_and_value(8, "total", named_real_vec(&total, &names)?)?;
    out.set_name_and_value(9, "total_se", named_real_vec(&total_se, &names)?)?;
    Ok(out.into())
}

fn kriging_prediction_to_r(pred: &KrigingPrediction) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(3, true)?;
    out.set_name_and_value(0, "mean", OwnedRealSexp::try_from_slice(&pred.mean)?)?;
    out.set_name_and_value(
        1,
        "variance",
        OwnedRealSexp::try_from_slice(&pred.variance)?,
    )?;
    out.set_name_and_value(
        2,
        "std_error",
        OwnedRealSexp::try_from_slice(&pred.std_error)?,
    )?;
    Ok(out.into())
}

fn kriging_loo_cv_to_r(cv: &KrigingLooCv) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(
        0,
        "predicted",
        OwnedRealSexp::try_from_slice(&cv.predicted)?,
    )?;
    out.set_name_and_value(
        1,
        "residuals",
        OwnedRealSexp::try_from_slice(&cv.residuals)?,
    )?;
    out.set_name_and_value(2, "variance", OwnedRealSexp::try_from_slice(&cv.variance)?)?;
    out.set_name_and_value(3, "z_scores", OwnedRealSexp::try_from_slice(&cv.z_scores)?)?;
    out.set_name_and_value(4, "rmse", OwnedRealSexp::try_from_scalar(cv.rmse)?)?;
    out.set_name_and_value(5, "mae", OwnedRealSexp::try_from_scalar(cv.mae)?)?;
    out.set_name_and_value(
        6,
        "mean_standardized_sq_error",
        OwnedRealSexp::try_from_scalar(cv.mean_standardized_sq_error)?,
    )?;
    Ok(out.into())
}

fn variogram_fit_to_r(fit: &VariogramFit) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(
        0,
        "model",
        OwnedStringSexp::try_from_scalar(variogram_model_str(fit.model))?,
    )?;
    out.set_name_and_value(1, "nu", opt_f64_to_r(variogram_model_nu(fit.model))?)?;
    out.set_name_and_value(2, "nugget", OwnedRealSexp::try_from_scalar(fit.nugget)?)?;
    out.set_name_and_value(
        3,
        "partial_sill",
        OwnedRealSexp::try_from_scalar(fit.partial_sill)?,
    )?;
    out.set_name_and_value(4, "range", OwnedRealSexp::try_from_scalar(fit.range)?)?;
    out.set_name_and_value(5, "sill", OwnedRealSexp::try_from_scalar(fit.sill)?)?;
    out.set_name_and_value(
        6,
        "wls_objective",
        OwnedRealSexp::try_from_scalar(fit.wls_objective)?,
    )?;
    out.set_name_and_value(7, "converged", scalar_bool(fit.converged)?)?;
    Ok(out.into())
}

fn rect_window_to_r(w: RectWindow) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "x_min", OwnedRealSexp::try_from_scalar(w.x_min)?)?;
    out.set_name_and_value(1, "x_max", OwnedRealSexp::try_from_scalar(w.x_max)?)?;
    out.set_name_and_value(2, "y_min", OwnedRealSexp::try_from_scalar(w.y_min)?)?;
    out.set_name_and_value(3, "y_max", OwnedRealSexp::try_from_scalar(w.y_max)?)?;
    out.set_name_and_value(4, "width", OwnedRealSexp::try_from_scalar(w.width())?)?;
    out.set_name_and_value(5, "height", OwnedRealSexp::try_from_scalar(w.height())?)?;
    out.set_name_and_value(6, "area", OwnedRealSexp::try_from_scalar(w.area())?)?;
    Ok(out.into())
}

fn ripley_k_to_r(res: &RipleyKResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(7, true)?;
    out.set_name_and_value(0, "radii", OwnedRealSexp::try_from_slice(&res.radii)?)?;
    out.set_name_and_value(1, "k_hat", OwnedRealSexp::try_from_slice(&res.k_hat)?)?;
    out.set_name_and_value(2, "k_theo", OwnedRealSexp::try_from_slice(&res.k_theo)?)?;
    out.set_name_and_value(
        3,
        "correction",
        OwnedStringSexp::try_from_scalar(edge_correction_str(res.correction))?,
    )?;
    out.set_name_and_value(
        4,
        "intensity",
        OwnedRealSexp::try_from_scalar(res.intensity)?,
    )?;
    out.set_name_and_value(
        5,
        "n_points",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_points))?,
    )?;
    out.set_name_and_value(6, "window", rect_window_to_r(res.window)?)?;
    Ok(out.into())
}

fn ripley_l_to_r(res: &RipleyLResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "radii", OwnedRealSexp::try_from_slice(&res.radii)?)?;
    out.set_name_and_value(1, "l_hat", OwnedRealSexp::try_from_slice(&res.l_hat)?)?;
    out.set_name_and_value(
        2,
        "l_centered",
        OwnedRealSexp::try_from_slice(&res.l_centered)?,
    )?;
    out.set_name_and_value(3, "k_hat", OwnedRealSexp::try_from_slice(&res.k_hat)?)?;
    out.set_name_and_value(
        4,
        "correction",
        OwnedStringSexp::try_from_scalar(edge_correction_str(res.correction))?,
    )?;
    out.set_name_and_value(
        5,
        "intensity",
        OwnedRealSexp::try_from_scalar(res.intensity)?,
    )?;
    out.set_name_and_value(
        6,
        "n_points",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_points))?,
    )?;
    out.set_name_and_value(7, "window", rect_window_to_r(res.window)?)?;
    Ok(out.into())
}

fn pair_correlation_to_r(res: &PairCorrelationResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(8, true)?;
    out.set_name_and_value(0, "radii", OwnedRealSexp::try_from_slice(&res.radii)?)?;
    out.set_name_and_value(1, "g_hat", OwnedRealSexp::try_from_slice(&res.g_hat)?)?;
    out.set_name_and_value(2, "g_theo", OwnedRealSexp::try_from_slice(&res.g_theo)?)?;
    out.set_name_and_value(
        3,
        "bandwidth",
        OwnedRealSexp::try_from_scalar(res.bandwidth)?,
    )?;
    out.set_name_and_value(
        4,
        "correction",
        OwnedStringSexp::try_from_scalar(edge_correction_str(res.correction))?,
    )?;
    out.set_name_and_value(
        5,
        "intensity",
        OwnedRealSexp::try_from_scalar(res.intensity)?,
    )?;
    out.set_name_and_value(
        6,
        "n_points",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_points))?,
    )?;
    out.set_name_and_value(7, "window", rect_window_to_r(res.window)?)?;
    Ok(out.into())
}

fn csr_envelope_to_r(res: &CsrEnvelopeResult) -> savvy::Result<Sexp> {
    let mut out = OwnedListSexp::new(13, true)?;
    out.set_name_and_value(0, "radii", OwnedRealSexp::try_from_slice(&res.radii)?)?;
    out.set_name_and_value(1, "observed", OwnedRealSexp::try_from_slice(&res.observed)?)?;
    out.set_name_and_value(
        2,
        "theoretical",
        OwnedRealSexp::try_from_slice(&res.theoretical)?,
    )?;
    out.set_name_and_value(3, "sim_mean", OwnedRealSexp::try_from_slice(&res.sim_mean)?)?;
    out.set_name_and_value(
        4,
        "pointwise_lower",
        OwnedRealSexp::try_from_slice(&res.pointwise_lower)?,
    )?;
    out.set_name_and_value(
        5,
        "pointwise_upper",
        OwnedRealSexp::try_from_slice(&res.pointwise_upper)?,
    )?;
    out.set_name_and_value(
        6,
        "global_lower",
        OwnedRealSexp::try_from_slice(&res.global_lower)?,
    )?;
    out.set_name_and_value(
        7,
        "global_upper",
        OwnedRealSexp::try_from_slice(&res.global_upper)?,
    )?;
    out.set_name_and_value(8, "mad_test", hypothesis_test_to_r(res.mad_test.clone())?)?;
    out.set_name_and_value(9, "dclf_test", hypothesis_test_to_r(res.dclf_test.clone())?)?;
    out.set_name_and_value(
        10,
        "n_sim",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.n_sim))?,
    )?;
    out.set_name_and_value(
        11,
        "rank",
        OwnedIntegerSexp::try_from_scalar(usize_to_i32(res.rank))?,
    )?;
    out.set_name_and_value(
        12,
        "summary",
        OwnedStringSexp::try_from_scalar(csr_summary_str(res.summary))?,
    )?;
    Ok(out.into())
}

// ============================================================================
// 1. SpatialWeights handle
// ============================================================================

#[savvy]
pub(crate) struct SpatialWeightsHandle {
    inner: SpatialWeights,
}

#[savvy]
impl SpatialWeightsHandle {
    fn from_grid(nrows: i32, ncols: i32, contiguity: &str, style: &str) -> savvy::Result<Self> {
        let nr = validate_positive_usize(nrows, "nrows")?;
        let nc = validate_positive_usize(ncols, "ncols")?;
        let c = parse_contiguity(contiguity)?;
        let s = parse_weight_style(style)?;
        let w = SpatialWeights::from_grid(nr, nc, c, s).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn from_polygons(
        rings: ListSexp,
        contiguity: &str,
        snap_tol: f64,
        style: &str,
        island_policy: &str,
    ) -> savvy::Result<Self> {
        let parsed = extract_polygon_rings(&rings)?;
        let c = parse_contiguity(contiguity)?;
        let tol = validate_scalar_f64(snap_tol, "snap_tol")?;
        let s = parse_weight_style(style)?;
        let ip = parse_island_policy(island_policy)?;
        let w = SpatialWeights::from_polygons(&parsed, c, tol, s, ip).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn from_knn(
        coords: RealSexp,
        k: i32,
        symmetry: &str,
        style: &str,
        island_policy: &str,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let k_u = validate_positive_usize(k, "k")?;
        let sym = parse_knn_symmetry(symmetry)?;
        let s = parse_weight_style(style)?;
        let ip = parse_island_policy(island_policy)?;
        let w = SpatialWeights::from_knn(c_ref, k_u, sym, s, ip).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn from_distance_band(
        coords: RealSexp,
        d_min: f64,
        d_max: f64,
        style: &str,
        island_policy: &str,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let lo = validate_scalar_f64(d_min, "d_min")?;
        let hi = validate_scalar_f64(d_max, "d_max")?;
        let s = parse_weight_style(style)?;
        let ip = parse_island_policy(island_policy)?;
        let w = SpatialWeights::from_distance_band(c_ref, lo, hi, s, ip).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn from_idw(
        coords: RealSexp,
        alpha: f64,
        style: &str,
        island_policy: &str,
        cutoff: Option<f64>,
        min_dist_floor: Option<f64>,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let cut = match cutoff {
            Some(v) => Some(validate_scalar_f64(v, "cutoff")?),
            None => None,
        };
        let floor = match min_dist_floor {
            Some(v) => Some(validate_scalar_f64(v, "min_dist_floor")?),
            None => None,
        };
        let s = parse_weight_style(style)?;
        let ip = parse_island_policy(island_policy)?;
        let w = SpatialWeights::from_idw(c_ref, a, cut, floor, s, ip).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn from_csr(
        n: i32,
        row_ptr: IntegerSexp,
        col_idx: IntegerSexp,
        values: RealSexp,
        style: &str,
        island_policy: &str,
    ) -> savvy::Result<Self> {
        let n_u = validate_positive_usize(n, "n")?;
        let rp = extract_nonneg_int_vec(&row_ptr, "row_ptr")?;
        let ci = extract_nonneg_int_vec(&col_idx, "col_idx")?;
        let vals = validate_finite_real_slice("values", values.as_slice())?.to_vec();
        let s = parse_weight_style(style)?;
        let ip = parse_island_policy(island_policy)?;
        let w = SpatialWeights::from_csr(n_u, rp, ci, vals, s, ip).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn standardize(&self, style: &str, island_policy: Option<&str>) -> savvy::Result<Self> {
        let s = parse_weight_style(style)?;
        let ip = match island_policy {
            Some(p) => parse_island_policy(p)?,
            None => self.inner.island_policy(),
        };
        let w = self.inner.standardize(s, ip).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn with_self_weights(&self, self_weight: f64, style: Option<&str>) -> savvy::Result<Self> {
        let sw = validate_scalar_f64(self_weight, "self_weight")?;
        let s = match style {
            Some(st) => parse_weight_style(st)?,
            None => self.inner.style(),
        };
        let w = self.inner.with_self_weights(sw, s).map_err(so_err)?;
        Ok(Self { inner: w })
    }

    fn lag(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let out = self.inner.lag(xs).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn lag_transpose(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let xs = validate_finite_real_slice("x", x.as_slice())?;
        let out = self.inner.lag_transpose(xs).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn lag_mat(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self.inner.lag_mat(x_ref).map_err(so_err)?;
        mat_to_r_matrix(out.as_ref(), None, None)
    }

    fn to_dense(&self) -> savvy::Result<Sexp> {
        let out = self.inner.to_dense().map_err(so_err)?;
        mat_to_r_matrix(out.as_ref(), None, None)
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let w = &self.inner;
        let mut out = OwnedListSexp::new(18, true)?;
        out.set_name_and_value(
            0,
            "n",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(w.n()))?,
        )?;
        out.set_name_and_value(
            1,
            "nnz",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(w.nnz()))?,
        )?;
        out.set_name_and_value(
            2,
            "n_eff",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(w.n_eff()))?,
        )?;
        out.set_name_and_value(3, "row_ptr", usize_vec_to_r_int(w.row_ptr())?)?;
        out.set_name_and_value(4, "col_idx", usize_vec_to_r_int(w.col_idx())?)?;
        out.set_name_and_value(5, "weights", OwnedRealSexp::try_from_slice(w.values())?)?;
        out.set_name_and_value(6, "row_sums", OwnedRealSexp::try_from_slice(w.row_sums())?)?;
        out.set_name_and_value(7, "col_sums", OwnedRealSexp::try_from_slice(w.col_sums())?)?;
        out.set_name_and_value(8, "s0", OwnedRealSexp::try_from_scalar(w.s0())?)?;
        out.set_name_and_value(9, "s1", OwnedRealSexp::try_from_scalar(w.s1())?)?;
        out.set_name_and_value(10, "s2", OwnedRealSexp::try_from_scalar(w.s2())?)?;
        out.set_name_and_value(11, "islands", usize_vec_to_r_1based_int(w.islands())?)?;
        out.set_name_and_value(12, "has_islands", scalar_bool(w.has_islands())?)?;
        out.set_name_and_value(13, "is_symmetric", scalar_bool(w.is_symmetric())?)?;
        out.set_name_and_value(
            14,
            "is_symmetric_similar",
            scalar_bool(w.is_symmetric_similar())?,
        )?;
        out.set_name_and_value(
            15,
            "style",
            OwnedStringSexp::try_from_scalar(weight_style_str(w.style()))?,
        )?;
        out.set_name_and_value(
            16,
            "island_policy",
            OwnedStringSexp::try_from_scalar(island_policy_str(w.island_policy()))?,
        )?;
        out.set_name_and_value(17, "has_zero_diag", scalar_bool(w.has_zero_diag())?)?;
        Ok(out.into())
    }
}

// ============================================================================
// 2. Log-determinant & ESDA functions
// ============================================================================

#[savvy]
fn rs_spatial_log_det(
    weights: &SpatialWeightsHandle,
    rho: f64,
    method: &str,
    seed: i32,
    order: Option<i32>,
    n_probes: Option<i32>,
) -> savvy::Result<Sexp> {
    let rho_val = validate_scalar_f64(rho, "rho")?;
    let seed_u64 = validate_seed(seed)?;
    let m = parse_log_det_method(method, order, n_probes, seed_u64)?;
    let res = spatial_log_det(&weights.inner, rho_val, m).map_err(so_err)?;
    log_det_to_r(&res)
}

#[savvy]
fn rs_spatial_moran_i(
    x: RealSexp,
    weights: &SpatialWeightsHandle,
    assumption: &str,
    alternative: &str,
    permutations: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let cfg = EsdaConfig {
        assumption: parse_variance_assumption(assumption)?,
        alternative: parse_alternative(alternative)?,
        permutations: validate_nonneg_usize(permutations, "permutations")?,
        seed: validate_seed(seed)?,
    };
    let res = moran_i(xs, &weights.inner, &cfg).map_err(so_err)?;
    moran_to_r(&res)
}

#[savvy]
#[allow(
    clippy::too_many_arguments,
    reason = "mirrors full LisaConfig hyperparameters"
)]
fn rs_spatial_local_moran_lisa(
    x: RealSexp,
    weights: &SpatialWeightsHandle,
    assumption: &str,
    conditional: bool,
    mlvar: bool,
    permutations: i32,
    seed: i32,
    alpha: f64,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let cfg = LisaConfig {
        assumption: parse_variance_assumption(assumption)?,
        conditional,
        mlvar,
        permutations: validate_nonneg_usize(permutations, "permutations")?,
        seed: validate_seed(seed)?,
        alpha: validate_scalar_f64(alpha, "alpha")?,
    };
    let res = local_moran_lisa(xs, &weights.inner, &cfg).map_err(so_err)?;
    lisa_to_r(&res)
}

#[savvy]
fn rs_spatial_bivariate_moran(
    x: RealSexp,
    y: RealSexp,
    weights: &SpatialWeightsHandle,
    assumption: &str,
    alternative: &str,
    permutations: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let cfg = EsdaConfig {
        assumption: parse_variance_assumption(assumption)?,
        alternative: parse_alternative(alternative)?,
        permutations: validate_nonneg_usize(permutations, "permutations")?,
        seed: validate_seed(seed)?,
    };
    let res = bivariate_moran(xs, ys, &weights.inner, &cfg).map_err(so_err)?;
    moran_to_r(&res)
}

#[savvy]
fn rs_spatial_geary_c(
    x: RealSexp,
    weights: &SpatialWeightsHandle,
    assumption: &str,
    alternative: &str,
    permutations: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let cfg = EsdaConfig {
        assumption: parse_variance_assumption(assumption)?,
        alternative: parse_alternative(alternative)?,
        permutations: validate_nonneg_usize(permutations, "permutations")?,
        seed: validate_seed(seed)?,
    };
    let res = geary_c(xs, &weights.inner, &cfg).map_err(so_err)?;
    geary_to_r(&res)
}

#[savvy]
fn rs_spatial_getis_ord_g(
    x: RealSexp,
    weights: &SpatialWeightsHandle,
    alternative: &str,
    permutations: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let cfg = EsdaConfig {
        assumption: VarianceAssumption::Randomization,
        alternative: parse_alternative(alternative)?,
        permutations: validate_nonneg_usize(permutations, "permutations")?,
        seed: validate_seed(seed)?,
    };
    let res = getis_ord_g(xs, &weights.inner, &cfg).map_err(so_err)?;
    getis_ord_g_to_r(&res)
}

#[savvy]
fn rs_spatial_getis_ord_gi_star(
    x: RealSexp,
    weights: &SpatialWeightsHandle,
    star: bool,
    self_weight: f64,
    permutations: i32,
    seed: i32,
) -> savvy::Result<Sexp> {
    let xs = validate_finite_real_slice("x", x.as_slice())?;
    let sw = validate_scalar_f64(self_weight, "self_weight")?;
    let perm = validate_nonneg_usize(permutations, "permutations")?;
    let seed_u64 = validate_seed(seed)?;
    let res = getis_ord_gi_star(xs, &weights.inner, star, sw, perm, seed_u64).map_err(so_err)?;
    getis_ord_local_to_r(&res)
}

#[savvy]
fn rs_spatial_join_counts(
    x: LogicalSexp,
    weights: &SpatialWeightsHandle,
    sampling: &str,
    permutations: i32,
    seed: i32,
    p_black: Option<f64>,
) -> savvy::Result<Sexp> {
    let x_bool = process_logical_slice("x", x.as_slice_raw(), so_core::MissingPolicy::Raise)?;
    let samp = parse_join_sampling(sampling)?;
    let pb = match p_black {
        Some(v) => Some(validate_scalar_f64(v, "p_black")?),
        None => None,
    };
    let perm = validate_nonneg_usize(permutations, "permutations")?;
    let seed_u64 = validate_seed(seed)?;
    let res = join_counts(&x_bool, &weights.inner, samp, pb, perm, seed_u64).map_err(so_err)?;
    join_counts_to_r(&res)
}

// ============================================================================
// 3. Spatial Econometrics (LM tests, SLX, SAR, SDM, SEM, SARAR, Spatial GM)
// ============================================================================

#[savvy]
fn rs_spatial_lm_tests(
    y: RealSexp,
    x: RealSexp,
    weights: &SpatialWeightsHandle,
) -> savvy::Result<Sexp> {
    let ys = validate_finite_real_slice("y", y.as_slice())?;
    let x_ref = real_matrix_as_mat_ref(&x, "x")?;
    let res = spatial_lm_tests(ys, x_ref, &weights.inner).map_err(so_err)?;
    spatial_lm_tests_to_r(&res)
}

#[savvy]
pub(crate) struct SpatialSlxHandle {
    inner: SlxFit,
}

#[savvy]
impl SpatialSlxHandle {
    fn fit(
        y: RealSexp,
        x: RealSexp,
        weights: &SpatialWeightsHandle,
        alpha: f64,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let fit = SlxModel::fit(ys, x_ref, &weights.inner, opt_string_vec(col_names), a)
            .map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn fit_formula(
        formula: &str,
        data: ListSexp,
        weights: &SpatialWeightsHandle,
        missing: &str,
        alpha: f64,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let fit = SlxModel::fit_formula(formula, &view, &weights.inner, mp, a).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x: RealSexp, weights: &SpatialWeightsHandle) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self.inner.predict(x_ref, &weights.inner).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(22, true)?;
        out.set_name_and_value(0, "beta", OwnedRealSexp::try_from_slice(&f.beta)?)?;
        out.set_name_and_value(1, "theta", OwnedRealSexp::try_from_slice(&f.theta)?)?;
        out.set_name_and_value(
            2,
            "coefficients",
            named_real_vec(&f.coefficients, &f.names)?,
        )?;
        out.set_name_and_value(3, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(4, "std_errors", named_real_vec(&f.std_errors, &f.names)?)?;
        out.set_name_and_value(5, "t_stats", named_real_vec(&f.t_stats, &f.names)?)?;
        out.set_name_and_value(6, "p_values", named_real_vec(&f.p_values, &f.names)?)?;
        out.set_name_and_value(
            7,
            "conf_int",
            conf_ints_to_r_matrix(&f.conf_int, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            8,
            "vcov",
            mat_to_r_matrix(f.vcov(), Some(&f.names), Some(&f.names))?,
        )?;
        out.set_name_and_value(9, "residuals", OwnedRealSexp::try_from_slice(&f.residuals)?)?;
        out.set_name_and_value(
            10,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(11, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            12,
            "r_squared",
            OwnedRealSexp::try_from_scalar(f.r_squared)?,
        )?;
        out.set_name_and_value(
            13,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(f.adj_r_squared)?,
        )?;
        out.set_name_and_value(
            14,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(15, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(16, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            17,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(18, "df_resid", OwnedRealSexp::try_from_scalar(f.df_resid)?)?;
        out.set_name_and_value(
            19,
            "lag_col_indices",
            usize_vec_to_r_1based_int(&f.lag_col_indices)?,
        )?;
        out.set_name_and_value(20, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        out.set_name_and_value(
            21,
            "summary_text",
            OwnedStringSexp::try_from_scalar(f.summary().to_string())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialSarHandle {
    inner: SarFit,
}

#[savvy]
impl SpatialSarHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for SAR profile MLE"
    )]
    fn fit(
        y: RealSexp,
        x: RealSexp,
        weights: &SpatialWeightsHandle,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            opt_string_vec(col_names),
        )?;
        let fit = SarModel::fit(ys, x_ref, &weights.inner, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for formula SAR profile MLE"
    )]
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        weights: &SpatialWeightsHandle,
        missing: &str,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            None,
        )?;
        let fit =
            SarModel::fit_formula(formula, &view, &weights.inner, mp, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x: RealSexp, weights: &SpatialWeightsHandle) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self.inner.predict(x_ref, &weights.inner).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn impacts(
        &self,
        weights: &SpatialWeightsHandle,
        n_sim: i32,
        seed: i32,
        alpha: f64,
    ) -> savvy::Result<Sexp> {
        let ns = validate_positive_usize(n_sim, "n_sim")?;
        let sd = validate_seed(seed)?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .impacts(&weights.inner, ns, sd, a)
            .map_err(so_err)?;
        spatial_impacts_to_r(&res)
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(22, true)?;
        out.set_name_and_value(0, "beta", OwnedRealSexp::try_from_slice(&f.beta)?)?;
        out.set_name_and_value(1, "rho", OwnedRealSexp::try_from_scalar(f.rho)?)?;
        out.set_name_and_value(
            2,
            "coefficients",
            named_real_vec(&f.coefficients, &f.names)?,
        )?;
        out.set_name_and_value(3, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(4, "std_errors", named_real_vec(&f.std_errors, &f.names)?)?;
        out.set_name_and_value(5, "z_stats", named_real_vec(&f.z_stats, &f.names)?)?;
        out.set_name_and_value(6, "p_values", named_real_vec(&f.p_values, &f.names)?)?;
        out.set_name_and_value(
            7,
            "conf_int",
            conf_ints_to_r_matrix(&f.conf_int, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            8,
            "vcov",
            mat_to_r_matrix(f.vcov(), Some(&f.names), Some(&f.names))?,
        )?;
        out.set_name_and_value(9, "residuals", OwnedRealSexp::try_from_slice(&f.residuals)?)?;
        out.set_name_and_value(
            10,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(11, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            12,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(13, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(14, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            15,
            "pseudo_r_squared",
            OwnedRealSexp::try_from_scalar(f.pseudo_r_squared)?,
        )?;
        out.set_name_and_value(16, "rho_bounds", pair_f64_to_r(f.rho_bounds)?)?;
        out.set_name_and_value(
            17,
            "log_det_method",
            OwnedStringSexp::try_from_scalar(log_det_method_str(f.log_det_method))?,
        )?;
        out.set_name_and_value(
            18,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(19, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        out.set_name_and_value(
            20,
            "non_constant_cols",
            usize_vec_to_r_1based_int(&f.non_constant_cols)?,
        )?;
        out.set_name_and_value(
            21,
            "summary_text",
            OwnedStringSexp::try_from_scalar(f.summary().to_string())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialSdmHandle {
    inner: SdmFit,
}

#[savvy]
impl SpatialSdmHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for SDM profile MLE"
    )]
    fn fit(
        y: RealSexp,
        x: RealSexp,
        weights: &SpatialWeightsHandle,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            opt_string_vec(col_names),
        )?;
        let fit = SdmModel::fit(ys, x_ref, &weights.inner, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for formula SDM profile MLE"
    )]
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        weights: &SpatialWeightsHandle,
        missing: &str,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            None,
        )?;
        let fit =
            SdmModel::fit_formula(formula, &view, &weights.inner, mp, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x: RealSexp, weights: &SpatialWeightsHandle) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self.inner.predict(x_ref, &weights.inner).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn impacts(
        &self,
        weights: &SpatialWeightsHandle,
        n_sim: i32,
        seed: i32,
        alpha: f64,
    ) -> savvy::Result<Sexp> {
        let ns = validate_positive_usize(n_sim, "n_sim")?;
        let sd = validate_seed(seed)?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .impacts(&weights.inner, ns, sd, a)
            .map_err(so_err)?;
        spatial_impacts_to_r(&res)
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(23, true)?;
        out.set_name_and_value(0, "beta", OwnedRealSexp::try_from_slice(&f.beta)?)?;
        out.set_name_and_value(1, "theta", OwnedRealSexp::try_from_slice(&f.theta)?)?;
        out.set_name_and_value(2, "rho", OwnedRealSexp::try_from_scalar(f.rho)?)?;
        out.set_name_and_value(
            3,
            "coefficients",
            named_real_vec(&f.coefficients, &f.names)?,
        )?;
        out.set_name_and_value(4, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(5, "std_errors", named_real_vec(&f.std_errors, &f.names)?)?;
        out.set_name_and_value(6, "z_stats", named_real_vec(&f.z_stats, &f.names)?)?;
        out.set_name_and_value(7, "p_values", named_real_vec(&f.p_values, &f.names)?)?;
        out.set_name_and_value(
            8,
            "conf_int",
            conf_ints_to_r_matrix(&f.conf_int, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            9,
            "vcov",
            mat_to_r_matrix(f.vcov(), Some(&f.names), Some(&f.names))?,
        )?;
        out.set_name_and_value(
            10,
            "residuals",
            OwnedRealSexp::try_from_slice(&f.residuals)?,
        )?;
        out.set_name_and_value(
            11,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(12, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            13,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(14, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(15, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            16,
            "pseudo_r_squared",
            OwnedRealSexp::try_from_scalar(f.pseudo_r_squared)?,
        )?;
        out.set_name_and_value(17, "rho_bounds", pair_f64_to_r(f.rho_bounds)?)?;
        out.set_name_and_value(
            18,
            "log_det_method",
            OwnedStringSexp::try_from_scalar(log_det_method_str(f.log_det_method))?,
        )?;
        out.set_name_and_value(
            19,
            "lag_col_indices",
            usize_vec_to_r_1based_int(&f.lag_col_indices)?,
        )?;
        out.set_name_and_value(
            20,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(21, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        out.set_name_and_value(
            22,
            "summary_text",
            OwnedStringSexp::try_from_scalar(f.summary().to_string())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialSemHandle {
    inner: SemFit,
}

#[savvy]
impl SpatialSemHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for SEM profile MLE"
    )]
    fn fit(
        y: RealSexp,
        x: RealSexp,
        weights: &SpatialWeightsHandle,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            opt_string_vec(col_names),
        )?;
        let fit = SemModel::fit(ys, x_ref, &weights.inner, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for formula SEM profile MLE"
    )]
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        weights: &SpatialWeightsHandle,
        missing: &str,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            None,
        )?;
        let fit =
            SemModel::fit_formula(formula, &view, &weights.inner, mp, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self.inner.predict(x_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(22, true)?;
        out.set_name_and_value(0, "beta", OwnedRealSexp::try_from_slice(&f.beta)?)?;
        out.set_name_and_value(1, "lambda", OwnedRealSexp::try_from_scalar(f.lambda)?)?;
        out.set_name_and_value(
            2,
            "coefficients",
            named_real_vec(&f.coefficients, &f.names)?,
        )?;
        out.set_name_and_value(3, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(4, "std_errors", named_real_vec(&f.std_errors, &f.names)?)?;
        out.set_name_and_value(5, "z_stats", named_real_vec(&f.z_stats, &f.names)?)?;
        out.set_name_and_value(6, "p_values", named_real_vec(&f.p_values, &f.names)?)?;
        out.set_name_and_value(
            7,
            "conf_int",
            conf_ints_to_r_matrix(&f.conf_int, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            8,
            "vcov",
            mat_to_r_matrix(f.vcov(), Some(&f.names), Some(&f.names))?,
        )?;
        out.set_name_and_value(9, "residuals", OwnedRealSexp::try_from_slice(&f.residuals)?)?;
        out.set_name_and_value(
            10,
            "spatial_errors",
            OwnedRealSexp::try_from_slice(&f.spatial_errors)?,
        )?;
        out.set_name_and_value(
            11,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(12, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            13,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(14, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(15, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            16,
            "pseudo_r_squared",
            OwnedRealSexp::try_from_scalar(f.pseudo_r_squared)?,
        )?;
        out.set_name_and_value(17, "lambda_bounds", pair_f64_to_r(f.lambda_bounds)?)?;
        out.set_name_and_value(
            18,
            "log_det_method",
            OwnedStringSexp::try_from_scalar(log_det_method_str(f.log_det_method))?,
        )?;
        out.set_name_and_value(
            19,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(20, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        out.set_name_and_value(
            21,
            "summary_text",
            OwnedStringSexp::try_from_scalar(f.summary().to_string())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialSararHandle {
    inner: SararFit,
}

#[savvy]
impl SpatialSararHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for SARAR profile MLE"
    )]
    fn fit(
        y: RealSexp,
        x: RealSexp,
        w_lag: &SpatialWeightsHandle,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            opt_string_vec(col_names),
        )?;
        let fit = SararModel::fit(ys, x_ref, &w_lag.inner, &w_lag.inner, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for SARAR profile MLE with separate error weights"
    )]
    fn fit_with_w_err(
        y: RealSexp,
        x: RealSexp,
        w_lag: &SpatialWeightsHandle,
        w_err: &SpatialWeightsHandle,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            opt_string_vec(col_names),
        )?;
        let fit = SararModel::fit(ys, x_ref, &w_lag.inner, &w_err.inner, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for formula SARAR profile MLE"
    )]
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        w_lag: &SpatialWeightsHandle,
        missing: &str,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            None,
        )?;
        let fit = SararModel::fit_formula(formula, &view, &w_lag.inner, &w_lag.inner, mp, &cfg)
            .map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialMlConfig hyperparameters for formula SARAR profile MLE with separate error weights"
    )]
    fn fit_formula_with_w_err(
        formula: &str,
        data: ListSexp,
        w_lag: &SpatialWeightsHandle,
        w_err: &SpatialWeightsHandle,
        missing: &str,
        log_det: &str,
        tol: f64,
        max_iter: i32,
        alpha: f64,
        hutchinson_probes: i32,
        seed: i32,
        log_det_order: Option<i32>,
        log_det_probes: Option<i32>,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let cfg = build_spatial_ml_config(
            log_det,
            log_det_order,
            log_det_probes,
            tol,
            max_iter,
            alpha,
            hutchinson_probes,
            seed,
            None,
        )?;
        let fit = SararModel::fit_formula(formula, &view, &w_lag.inner, &w_err.inner, mp, &cfg)
            .map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x: RealSexp, w_lag: &SpatialWeightsHandle) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self.inner.predict(x_ref, &w_lag.inner).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn impacts(
        &self,
        w_lag: &SpatialWeightsHandle,
        n_sim: i32,
        seed: i32,
        alpha: f64,
    ) -> savvy::Result<Sexp> {
        let ns = validate_positive_usize(n_sim, "n_sim")?;
        let sd = validate_seed(seed)?;
        let a = validate_scalar_f64(alpha, "alpha")?;
        let res = self
            .inner
            .impacts(&w_lag.inner, ns, sd, a)
            .map_err(so_err)?;
        spatial_impacts_to_r(&res)
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(24, true)?;
        out.set_name_and_value(0, "beta", OwnedRealSexp::try_from_slice(&f.beta)?)?;
        out.set_name_and_value(1, "rho", OwnedRealSexp::try_from_scalar(f.rho)?)?;
        out.set_name_and_value(2, "lambda", OwnedRealSexp::try_from_scalar(f.lambda)?)?;
        out.set_name_and_value(
            3,
            "coefficients",
            named_real_vec(&f.coefficients, &f.names)?,
        )?;
        out.set_name_and_value(4, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(5, "std_errors", named_real_vec(&f.std_errors, &f.names)?)?;
        out.set_name_and_value(6, "z_stats", named_real_vec(&f.z_stats, &f.names)?)?;
        out.set_name_and_value(7, "p_values", named_real_vec(&f.p_values, &f.names)?)?;
        out.set_name_and_value(
            8,
            "conf_int",
            conf_ints_to_r_matrix(&f.conf_int, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            9,
            "vcov",
            mat_to_r_matrix(f.vcov(), Some(&f.names), Some(&f.names))?,
        )?;
        out.set_name_and_value(
            10,
            "residuals",
            OwnedRealSexp::try_from_slice(&f.residuals)?,
        )?;
        out.set_name_and_value(
            11,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(12, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            13,
            "log_likelihood",
            OwnedRealSexp::try_from_scalar(f.log_likelihood)?,
        )?;
        out.set_name_and_value(14, "aic", OwnedRealSexp::try_from_scalar(f.aic)?)?;
        out.set_name_and_value(15, "bic", OwnedRealSexp::try_from_scalar(f.bic)?)?;
        out.set_name_and_value(
            16,
            "pseudo_r_squared",
            OwnedRealSexp::try_from_scalar(f.pseudo_r_squared)?,
        )?;
        out.set_name_and_value(17, "rho_bounds", pair_f64_to_r(f.rho_bounds)?)?;
        out.set_name_and_value(18, "lambda_bounds", pair_f64_to_r(f.lambda_bounds)?)?;
        out.set_name_and_value(
            19,
            "log_det_method",
            OwnedStringSexp::try_from_scalar(log_det_method_str(f.log_det_method))?,
        )?;
        out.set_name_and_value(
            20,
            "non_constant_cols",
            usize_vec_to_r_1based_int(&f.non_constant_cols)?,
        )?;
        out.set_name_and_value(
            21,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(22, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        out.set_name_and_value(
            23,
            "summary_text",
            OwnedStringSexp::try_from_scalar(f.summary().to_string())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialGmHandle {
    inner: SpatialGmFit,
}

#[savvy]
impl SpatialGmHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialGmConfig options for Kelejian-Prucha IV/GMM estimators"
    )]
    fn fit(
        y: RealSexp,
        x: RealSexp,
        weights: &SpatialWeightsHandle,
        method: &str,
        robust: bool,
        w_lags: i32,
        alpha: f64,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let cfg = SpatialGmConfig {
            method: parse_spatial_gm_method(method)?,
            robust,
            w_lags: validate_positive_usize(w_lags, "w_lags")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            col_names: opt_string_vec(col_names),
        };
        let fit = SpatialGmModel::fit(ys, x_ref, &weights.inner, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full SpatialGmConfig options for formula Kelejian-Prucha IV/GMM estimators"
    )]
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        weights: &SpatialWeightsHandle,
        method: &str,
        robust: bool,
        w_lags: i32,
        missing: &str,
        alpha: f64,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let cfg = SpatialGmConfig {
            method: parse_spatial_gm_method(method)?,
            robust,
            w_lags: validate_positive_usize(w_lags, "w_lags")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            col_names: None,
        };
        let fit = SpatialGmModel::fit_formula(formula, &view, &weights.inner, mp, &cfg)
            .map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self.inner.predict(x_ref, None).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn predict_with_weights(
        &self,
        x: RealSexp,
        weights: &SpatialWeightsHandle,
    ) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let out = self
            .inner
            .predict(x_ref, Some(&weights.inner))
            .map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn to_estimate_vec(&self, sample: &InferSampleHandle) -> savvy::Result<InferEstimateVecHandle> {
        let ev = self.inner.to_estimate_vec(&sample.root).map_err(so_err)?;
        Ok(InferEstimateVecHandle { inner: ev })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(19, true)?;
        out.set_name_and_value(0, "beta", OwnedRealSexp::try_from_slice(&f.beta)?)?;
        out.set_name_and_value(1, "rho", opt_f64_to_r(f.rho)?)?;
        out.set_name_and_value(2, "lambda", opt_f64_to_r(f.lambda)?)?;
        out.set_name_and_value(
            3,
            "coefficients",
            named_real_vec(&f.coefficients, &f.names)?,
        )?;
        out.set_name_and_value(4, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(5, "std_errors", named_real_vec(&f.std_errors, &f.names)?)?;
        out.set_name_and_value(6, "z_stats", named_real_vec(&f.z_stats, &f.names)?)?;
        out.set_name_and_value(7, "p_values", named_real_vec(&f.p_values, &f.names)?)?;
        out.set_name_and_value(
            8,
            "conf_int",
            conf_ints_to_r_matrix(&f.conf_int, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            9,
            "vcov",
            mat_to_r_matrix(f.vcov(), Some(&f.names), Some(&f.names))?,
        )?;
        out.set_name_and_value(
            10,
            "residuals",
            OwnedRealSexp::try_from_slice(&f.residuals)?,
        )?;
        out.set_name_and_value(
            11,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(12, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(
            13,
            "pseudo_r_squared",
            OwnedRealSexp::try_from_scalar(f.pseudo_r_squared)?,
        )?;
        out.set_name_and_value(
            14,
            "method",
            OwnedStringSexp::try_from_scalar(spatial_gm_method_str(f.method))?,
        )?;
        out.set_name_and_value(15, "robust", scalar_bool(f.robust)?)?;
        out.set_name_and_value(
            16,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(17, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        out.set_name_and_value(
            18,
            "summary_text",
            OwnedStringSexp::try_from_scalar(f.summary().to_string())?,
        )?;
        Ok(out.into())
    }
}

// ============================================================================
// 4. Geographically Weighted Regression (GWR & MGWR)
// ============================================================================

#[savvy]
pub(crate) struct SpatialGwrHandle {
    inner: GwrFit,
}

#[savvy]
impl SpatialGwrHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full GwrConfig hyperparameters"
    )]
    fn fit(
        y: RealSexp,
        x: RealSexp,
        coords: RealSexp,
        kernel: &str,
        adaptive: bool,
        criterion: &str,
        sigma_mode: &str,
        alpha: f64,
        tol: f64,
        max_iter: i32,
        bandwidth: Option<f64>,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let bw = match bandwidth {
            Some(v) => Some(validate_scalar_f64(v, "bandwidth")?),
            None => None,
        };
        let cfg = GwrConfig {
            kernel: parse_gwr_kernel(kernel)?,
            adaptive,
            bandwidth: bw,
            criterion: parse_gwr_criterion(criterion)?,
            sigma_mode: parse_gwr_sigma_mode(sigma_mode)?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            col_names: opt_string_vec(col_names),
        };
        let fit = GwrModel::fit(ys, x_ref, c_ref, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full GwrConfig hyperparameters for formula GWR"
    )]
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        coords: RealSexp,
        kernel: &str,
        adaptive: bool,
        criterion: &str,
        sigma_mode: &str,
        missing: &str,
        alpha: f64,
        tol: f64,
        max_iter: i32,
        bandwidth: Option<f64>,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let bw = match bandwidth {
            Some(v) => Some(validate_scalar_f64(v, "bandwidth")?),
            None => None,
        };
        let cfg = GwrConfig {
            kernel: parse_gwr_kernel(kernel)?,
            adaptive,
            bandwidth: bw,
            criterion: parse_gwr_criterion(criterion)?,
            sigma_mode: parse_gwr_sigma_mode(sigma_mode)?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            col_names: None,
        };
        let fit = GwrModel::fit_formula(formula, &view, c_ref, mp, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn predict(&self, x_new: RealSexp, coords_new: RealSexp) -> savvy::Result<Sexp> {
        let x_ref = real_matrix_as_mat_ref(&x_new, "x_new")?;
        let c_ref = real_matrix_as_mat_ref(&coords_new, "coords_new")?;
        let out = self.inner.predict(x_ref, c_ref).map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&out)?.into())
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(23, true)?;
        out.set_name_and_value(
            0,
            "params",
            mat_to_r_matrix(f.params.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            1,
            "std_errors",
            mat_to_r_matrix(f.std_errors.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            2,
            "t_values",
            mat_to_r_matrix(f.t_values.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            3,
            "p_values",
            mat_to_r_matrix(f.p_values.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            4,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(5, "residuals", OwnedRealSexp::try_from_slice(&f.residuals)?)?;
        out.set_name_and_value(6, "hat_diag", OwnedRealSexp::try_from_slice(&f.hat_diag)?)?;
        out.set_name_and_value(7, "bandwidth", OwnedRealSexp::try_from_scalar(f.bandwidth)?)?;
        out.set_name_and_value(8, "adaptive", scalar_bool(f.adaptive)?)?;
        out.set_name_and_value(
            9,
            "kernel",
            OwnedStringSexp::try_from_scalar(gwr_kernel_str(f.kernel))?,
        )?;
        out.set_name_and_value(
            10,
            "criterion",
            OwnedStringSexp::try_from_scalar(gwr_criterion_str(f.criterion))?,
        )?;
        out.set_name_and_value(11, "enp", OwnedRealSexp::try_from_scalar(f.enp)?)?;
        out.set_name_and_value(12, "tr_sts", OwnedRealSexp::try_from_scalar(f.tr_sts)?)?;
        out.set_name_and_value(13, "df_resid", OwnedRealSexp::try_from_scalar(f.df_resid)?)?;
        out.set_name_and_value(14, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(15, "rss", OwnedRealSexp::try_from_scalar(f.rss)?)?;
        out.set_name_and_value(
            16,
            "r_squared",
            OwnedRealSexp::try_from_scalar(f.r_squared)?,
        )?;
        out.set_name_and_value(
            17,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(f.adj_r_squared)?,
        )?;
        out.set_name_and_value(18, "aicc", OwnedRealSexp::try_from_scalar(f.aicc)?)?;
        out.set_name_and_value(19, "cv_score", OwnedRealSexp::try_from_scalar(f.cv_score)?)?;
        out.set_name_and_value(20, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(
            21,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(22, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialMgwrHandle {
    inner: MgwrFit,
}

#[savvy]
impl SpatialMgwrHandle {
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full MgwrConfig hyperparameters"
    )]
    fn fit(
        y: RealSexp,
        x: RealSexp,
        coords: RealSexp,
        kernel: &str,
        adaptive: bool,
        criterion: &str,
        sigma_mode: &str,
        convergence: &str,
        tol: f64,
        max_iter: i32,
        bw_tol: f64,
        alpha: f64,
        col_names: Option<StringSexp>,
    ) -> savvy::Result<Self> {
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let x_ref = real_matrix_as_mat_ref(&x, "x")?;
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let cfg = MgwrConfig {
            kernel: parse_gwr_kernel(kernel)?,
            adaptive,
            criterion: parse_gwr_criterion(criterion)?,
            sigma_mode: parse_gwr_sigma_mode(sigma_mode)?,
            convergence: parse_mgwr_convergence(convergence)?,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            bw_tol: validate_scalar_f64(bw_tol, "bw_tol")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            col_names: opt_string_vec(col_names),
        };
        let fit = MgwrModel::fit(ys, x_ref, c_ref, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors full MgwrConfig hyperparameters for formula MGWR"
    )]
    fn fit_formula(
        formula: &str,
        data: ListSexp,
        coords: RealSexp,
        kernel: &str,
        adaptive: bool,
        criterion: &str,
        sigma_mode: &str,
        convergence: &str,
        missing: &str,
        tol: f64,
        max_iter: i32,
        bw_tol: f64,
        alpha: f64,
    ) -> savvy::Result<Self> {
        let mp = parse_missing_policy(missing)?;
        let table = extract_r_table(&data, mp)?;
        let view = table.as_view()?;
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let cfg = MgwrConfig {
            kernel: parse_gwr_kernel(kernel)?,
            adaptive,
            criterion: parse_gwr_criterion(criterion)?,
            sigma_mode: parse_gwr_sigma_mode(sigma_mode)?,
            convergence: parse_mgwr_convergence(convergence)?,
            tol: validate_scalar_f64(tol, "tol")?,
            max_iter: validate_positive_usize(max_iter, "max_iter")?,
            bw_tol: validate_scalar_f64(bw_tol, "bw_tol")?,
            alpha: validate_scalar_f64(alpha, "alpha")?,
            col_names: None,
        };
        let fit = MgwrModel::fit_formula(formula, &view, c_ref, mp, &cfg).map_err(so_err)?;
        Ok(Self { inner: fit })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let f = &self.inner;
        let mut out = OwnedListSexp::new(23, true)?;
        out.set_name_and_value(
            0,
            "params",
            mat_to_r_matrix(f.params.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            1,
            "std_errors",
            mat_to_r_matrix(f.std_errors.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            2,
            "t_values",
            mat_to_r_matrix(f.t_values.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(
            3,
            "p_values",
            mat_to_r_matrix(f.p_values.as_ref(), None, Some(&f.names))?,
        )?;
        out.set_name_and_value(4, "bandwidths", named_real_vec(&f.bandwidths, &f.names)?)?;
        out.set_name_and_value(5, "enp_j", named_real_vec(&f.enp_j, &f.names)?)?;
        out.set_name_and_value(6, "enp", OwnedRealSexp::try_from_scalar(f.enp)?)?;
        out.set_name_and_value(7, "tr_sts", OwnedRealSexp::try_from_scalar(f.tr_sts)?)?;
        out.set_name_and_value(8, "adj_alphas", named_real_vec(&f.adj_alphas, &f.names)?)?;
        out.set_name_and_value(
            9,
            "crit_t_values",
            named_real_vec(&f.crit_t_values, &f.names)?,
        )?;
        out.set_name_and_value(
            10,
            "fitted_values",
            OwnedRealSexp::try_from_slice(&f.fitted_values)?,
        )?;
        out.set_name_and_value(
            11,
            "residuals",
            OwnedRealSexp::try_from_slice(&f.residuals)?,
        )?;
        out.set_name_and_value(12, "df_resid", OwnedRealSexp::try_from_scalar(f.df_resid)?)?;
        out.set_name_and_value(13, "sigma2", OwnedRealSexp::try_from_scalar(f.sigma2)?)?;
        out.set_name_and_value(14, "rss", OwnedRealSexp::try_from_scalar(f.rss)?)?;
        out.set_name_and_value(
            15,
            "r_squared",
            OwnedRealSexp::try_from_scalar(f.r_squared)?,
        )?;
        out.set_name_and_value(
            16,
            "adj_r_squared",
            OwnedRealSexp::try_from_scalar(f.adj_r_squared)?,
        )?;
        out.set_name_and_value(17, "aicc", OwnedRealSexp::try_from_scalar(f.aicc)?)?;
        out.set_name_and_value(18, "converged", scalar_bool(f.converged)?)?;
        out.set_name_and_value(
            19,
            "iterations",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.iterations))?,
        )?;
        out.set_name_and_value(20, "names", OwnedStringSexp::try_from_slice(&f.names)?)?;
        out.set_name_and_value(
            21,
            "n_obs",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(f.n_obs))?,
        )?;
        out.set_name_and_value(22, "alpha", OwnedRealSexp::try_from_scalar(f.alpha)?)?;
        Ok(out.into())
    }
}

// ============================================================================
// 5. Geostatistics (Variograms, Ordinary & Universal Kriging) & 2D FEM SPDE
// ============================================================================

#[savvy]
pub(crate) struct SpatialEmpiricalVariogramHandle {
    inner: EmpiricalVariogram,
}

#[savvy]
impl SpatialEmpiricalVariogramHandle {
    fn compute(
        coords: RealSexp,
        z: RealSexp,
        n_bins: i32,
        estimator: &str,
        max_dist: Option<f64>,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let zs = validate_finite_real_slice("z", z.as_slice())?;
        let nb = validate_positive_usize(n_bins, "n_bins")?;
        let md = match max_dist {
            Some(v) => Some(validate_scalar_f64(v, "max_dist")?),
            None => None,
        };
        let est = parse_variogram_estimator(estimator)?;
        let emp = empirical_variogram(c_ref, zs, nb, md, est).map_err(so_err)?;
        Ok(Self { inner: emp })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let e = &self.inner;
        let mut out = OwnedListSexp::new(5, true)?;
        out.set_name_and_value(0, "lags", OwnedRealSexp::try_from_slice(&e.lags)?)?;
        out.set_name_and_value(
            1,
            "semivariance",
            OwnedRealSexp::try_from_slice(&e.semivariance)?,
        )?;
        out.set_name_and_value(2, "pair_counts", usize_vec_to_r_int(&e.pair_counts)?)?;
        out.set_name_and_value(3, "bin_edges", OwnedRealSexp::try_from_slice(&e.bin_edges)?)?;
        out.set_name_and_value(
            4,
            "estimator",
            OwnedStringSexp::try_from_scalar(variogram_estimator_str(e.estimator))?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialVariogramFitHandle {
    inner: VariogramFit,
}

#[savvy]
impl SpatialVariogramFitHandle {
    fn fit(
        empirical: &SpatialEmpiricalVariogramHandle,
        model: &str,
        nu: f64,
    ) -> savvy::Result<Self> {
        let kind = parse_variogram_model_kind(model, nu)?;
        let fitted = fit_variogram(&empirical.inner, kind).map_err(so_err)?;
        Ok(Self { inner: fitted })
    }

    fn new(
        model: &str,
        nugget: f64,
        partial_sill: f64,
        range: f64,
        nu: f64,
    ) -> savvy::Result<Self> {
        let kind = parse_variogram_model_kind(model, nu)?;
        let nug = validate_scalar_f64(nugget, "nugget")?;
        let ps = validate_scalar_f64(partial_sill, "partial_sill")?;
        let rng = validate_scalar_f64(range, "range")?;
        let fitted = VariogramFit::new(kind, nug, ps, rng).map_err(so_err)?;
        Ok(Self { inner: fitted })
    }

    fn correlation(&self, h: RealSexp) -> savvy::Result<Sexp> {
        let hs = validate_finite_real_slice("h", h.as_slice())?;
        let vals: Vec<f64> = hs.iter().map(|&d| self.inner.correlation(d)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn semivariance(&self, h: RealSexp) -> savvy::Result<Sexp> {
        let hs = validate_finite_real_slice("h", h.as_slice())?;
        let vals: Vec<f64> = hs.iter().map(|&d| self.inner.semivariance(d)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn covariance(&self, h: RealSexp) -> savvy::Result<Sexp> {
        let hs = validate_finite_real_slice("h", h.as_slice())?;
        let vals: Vec<f64> = hs.iter().map(|&d| self.inner.covariance(d)).collect();
        Ok(OwnedRealSexp::try_from_slice(&vals)?.into())
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        variogram_fit_to_r(&self.inner)
    }
}

#[savvy]
pub(crate) struct SpatialOrdinaryKrigingHandle {
    inner: OrdinaryKriging,
}

#[savvy]
impl SpatialOrdinaryKrigingHandle {
    fn fit(
        coords: RealSexp,
        z: RealSexp,
        variogram: &SpatialVariogramFitHandle,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let zs = validate_finite_real_slice("z", z.as_slice())?;
        let ok = OrdinaryKriging::fit(c_ref, zs, variogram.inner).map_err(so_err)?;
        Ok(Self { inner: ok })
    }

    fn predict(&self, query_coords: RealSexp) -> savvy::Result<Sexp> {
        let q_ref = real_matrix_as_mat_ref(&query_coords, "query_coords")?;
        let pred = self.inner.predict(q_ref).map_err(so_err)?;
        kriging_prediction_to_r(&pred)
    }

    fn loo_cv(&self) -> savvy::Result<Sexp> {
        let cv = self.inner.loo_cv().map_err(so_err)?;
        kriging_loo_cv_to_r(&cv)
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(
            0,
            "gls_mean",
            OwnedRealSexp::try_from_scalar(self.inner.gls_mean())?,
        )?;
        out.set_name_and_value(1, "variogram", variogram_fit_to_r(&self.inner.variogram())?)?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialUniversalKrigingHandle {
    inner: UniversalKriging,
}

#[savvy]
impl SpatialUniversalKrigingHandle {
    fn fit(
        coords: RealSexp,
        z: RealSexp,
        drift: RealSexp,
        variogram: &SpatialVariogramFitHandle,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let zs = validate_finite_real_slice("z", z.as_slice())?;
        let d_ref = real_matrix_as_mat_ref(&drift, "drift")?;
        let uk = UniversalKriging::fit(c_ref, zs, d_ref, variogram.inner).map_err(so_err)?;
        Ok(Self { inner: uk })
    }

    fn fit_polynomial(
        coords: RealSexp,
        z: RealSexp,
        degree: i32,
        variogram: &SpatialVariogramFitHandle,
    ) -> savvy::Result<Self> {
        let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
        let zs = validate_finite_real_slice("z", z.as_slice())?;
        let deg = validate_nonneg_usize(degree, "degree")?;
        let uk =
            UniversalKriging::fit_polynomial(c_ref, zs, deg, variogram.inner).map_err(so_err)?;
        Ok(Self { inner: uk })
    }

    fn predict(
        &self,
        query_coords: RealSexp,
        query_drift: Option<RealSexp>,
    ) -> savvy::Result<Sexp> {
        let q_ref = real_matrix_as_mat_ref(&query_coords, "query_coords")?;
        let pred = match query_drift {
            Some(ref d) => {
                let d_ref = real_matrix_as_mat_ref(d, "query_drift")?;
                self.inner.predict(q_ref, Some(d_ref)).map_err(so_err)?
            }
            None => self.inner.predict(q_ref, None).map_err(so_err)?,
        };
        kriging_prediction_to_r(&pred)
    }

    fn loo_cv(&self) -> savvy::Result<Sexp> {
        let cv = self.inner.loo_cv().map_err(so_err)?;
        kriging_loo_cv_to_r(&cv)
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(2, true)?;
        out.set_name_and_value(
            0,
            "gls_beta",
            OwnedRealSexp::try_from_slice(self.inner.gls_beta())?,
        )?;
        out.set_name_and_value(1, "variogram", variogram_fit_to_r(&self.inner.variogram())?)?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialMesh2dHandle {
    inner: TriangularMesh2d,
}

#[savvy]
impl SpatialMesh2dHandle {
    fn new(vertices: RealSexp, triangles: IntegerSexp) -> savvy::Result<Self> {
        let verts = extract_points_2d(&vertices, "vertices")?;
        let tris = extract_triangles_1based(&triangles)?;
        let mesh = TriangularMesh2d::new(verts, tris).map_err(so_err)?;
        Ok(Self { inner: mesh })
    }

    fn from_regular_grid(
        nx: i32,
        ny: i32,
        x_bounds: Option<RealSexp>,
        y_bounds: Option<RealSexp>,
    ) -> savvy::Result<Self> {
        let nx_u = validate_positive_usize(nx, "nx")?;
        let ny_u = validate_positive_usize(ny, "ny")?;
        let xb = extract_bounds_pair(x_bounds, "x_bounds", (0.0, 1.0))?;
        let yb = extract_bounds_pair(y_bounds, "y_bounds", (0.0, 1.0))?;
        let mesh = TriangularMesh2d::from_regular_grid(nx_u, ny_u, xb, yb).map_err(so_err)?;
        Ok(Self { inner: mesh })
    }

    fn barycentric_locate(&self, point: RealSexp) -> savvy::Result<Sexp> {
        let pt = extract_point_2d(&point, "point")?;
        match self.inner.barycentric_locate(pt) {
            None => Ok(NullSexp.into()),
            Some((t_idx, bary)) => {
                let mut out = OwnedListSexp::new(2, true)?;
                out.set_name_and_value(
                    0,
                    "triangle",
                    OwnedIntegerSexp::try_from_scalar(usize_to_i32(t_idx.saturating_add(1)))?,
                )?;
                out.set_name_and_value(1, "weights", OwnedRealSexp::try_from_slice(bary)?)?;
                Ok(out.into())
            }
        }
    }

    fn observation_matrix(&self, points: RealSexp) -> savvy::Result<Sexp> {
        let pts = extract_points_2d(&points, "points")?;
        let csc = self.inner.observation_matrix(&pts).map_err(so_err)?;
        sparse_csc_to_r(&csc)
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(4, true)?;
        out.set_name_and_value(
            0,
            "n_vertices",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_vertices()))?,
        )?;
        out.set_name_and_value(
            1,
            "n_triangles",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(self.inner.n_triangles()))?,
        )?;
        out.set_name_and_value(2, "vertices", points_2d_to_r_matrix(self.inner.vertices())?)?;
        out.set_name_and_value(
            3,
            "triangles",
            triangles_to_r_1based_matrix(self.inner.triangles())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialSpdePosteriorHandle {
    inner: SpdePosterior,
    vertex_variances: Vec<f64>,
}

#[savvy]
impl SpatialSpdePosteriorHandle {
    fn predict(&self, query_points: RealSexp) -> savvy::Result<Sexp> {
        let pts = extract_points_2d(&query_points, "query_points")?;
        let pred = self.inner.predict(&pts).map_err(so_err)?;
        kriging_prediction_to_r(&pred)
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let mut out = OwnedListSexp::new(3, true)?;
        out.set_name_and_value(
            0,
            "vertex_mean",
            OwnedRealSexp::try_from_slice(self.inner.vertex_mean())?,
        )?;
        out.set_name_and_value(
            1,
            "vertex_variances",
            OwnedRealSexp::try_from_slice(&self.vertex_variances)?,
        )?;
        out.set_name_and_value(
            2,
            "marginal_log_likelihood",
            OwnedRealSexp::try_from_scalar(self.inner.marginal_log_likelihood())?,
        )?;
        Ok(out.into())
    }
}

#[savvy]
pub(crate) struct SpatialFemSpdeHandle {
    inner: FemSpdeMatern,
}

#[savvy]
impl SpatialFemSpdeHandle {
    fn new(mesh: &SpatialMesh2dHandle, kappa: f64, tau: f64) -> savvy::Result<Self> {
        let k = validate_scalar_f64(kappa, "kappa")?;
        let t = validate_scalar_f64(tau, "tau")?;
        let spde = FemSpdeMatern::new(mesh.inner.clone(), k, t).map_err(so_err)?;
        Ok(Self { inner: spde })
    }

    fn from_range_and_sigma(
        mesh: &SpatialMesh2dHandle,
        range: f64,
        marginal_std: f64,
    ) -> savvy::Result<Self> {
        let r = validate_scalar_f64(range, "range")?;
        let s = validate_scalar_f64(marginal_std, "marginal_std")?;
        let spde = FemSpdeMatern::from_range_and_sigma(mesh.inner.clone(), r, s).map_err(so_err)?;
        Ok(Self { inner: spde })
    }

    fn with_params(&self, kappa: f64, tau: f64) -> savvy::Result<Self> {
        let k = validate_scalar_f64(kappa, "kappa")?;
        let t = validate_scalar_f64(tau, "tau")?;
        let mut cloned = self.inner.clone();
        cloned.update_params(k, t).map_err(so_err)?;
        Ok(Self { inner: cloned })
    }

    fn log_det(&self) -> savvy::Result<Sexp> {
        let ld = self.inner.precision_log_det().map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_scalar(ld)?.into())
    }

    fn prior_variances(&self) -> savvy::Result<Sexp> {
        let vars = self.inner.prior_vertex_variances().map_err(so_err)?;
        Ok(OwnedRealSexp::try_from_slice(&vars)?.into())
    }

    fn precision_lower_csc(&self) -> savvy::Result<Sexp> {
        let csc = self.inner.precision_lower_csc().map_err(so_err)?;
        sparse_csc_to_r(&csc)
    }

    fn posterior(
        &self,
        obs_points: RealSexp,
        y: RealSexp,
        noise_var: f64,
    ) -> savvy::Result<SpatialSpdePosteriorHandle> {
        let pts = extract_points_2d(&obs_points, "obs_points")?;
        let ys = validate_finite_real_slice("y", y.as_slice())?;
        let nv = validate_scalar_f64(noise_var, "noise_var")?;
        let post = self.inner.condition(&pts, ys, nv).map_err(so_err)?;
        let vv = post.vertex_variances().map_err(so_err)?;
        Ok(SpatialSpdePosteriorHandle {
            inner: post,
            vertex_variances: vv,
        })
    }

    fn to_r(&self) -> savvy::Result<Sexp> {
        let s = &self.inner;
        let mut out = OwnedListSexp::new(6, true)?;
        out.set_name_and_value(0, "kappa", OwnedRealSexp::try_from_scalar(s.kappa())?)?;
        out.set_name_and_value(1, "tau", OwnedRealSexp::try_from_scalar(s.tau())?)?;
        out.set_name_and_value(
            2,
            "theoretical_range",
            OwnedRealSexp::try_from_scalar(s.theoretical_range())?,
        )?;
        out.set_name_and_value(
            3,
            "theoretical_variance",
            OwnedRealSexp::try_from_scalar(s.theoretical_variance())?,
        )?;
        out.set_name_and_value(
            4,
            "n_vertices",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(s.mesh().n_vertices()))?,
        )?;
        out.set_name_and_value(
            5,
            "n_triangles",
            OwnedIntegerSexp::try_from_scalar(usize_to_i32(s.mesh().n_triangles()))?,
        )?;
        Ok(out.into())
    }
}

// ============================================================================
// 6. Track 4: 2D Spatial Point Processes (Ripley K/L, PCF g, CSR Envelopes)
// ============================================================================

#[savvy]
fn rs_spatial_ripley_k(
    coords: RealSexp,
    radii: RealSexp,
    correction: &str,
    window: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
    let rs = validate_finite_real_slice("radii", radii.as_slice())?;
    let win = extract_rect_window(window, c_ref)?;
    let corr = parse_edge_correction(correction)?;
    let res = ripley_k(c_ref, &win, rs, corr).map_err(so_err)?;
    ripley_k_to_r(&res)
}

#[savvy]
fn rs_spatial_ripley_l(
    coords: RealSexp,
    radii: RealSexp,
    correction: &str,
    window: Option<RealSexp>,
) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
    let rs = validate_finite_real_slice("radii", radii.as_slice())?;
    let win = extract_rect_window(window, c_ref)?;
    let corr = parse_edge_correction(correction)?;
    let res = ripley_l(c_ref, &win, rs, corr).map_err(so_err)?;
    ripley_l_to_r(&res)
}

#[savvy]
fn rs_spatial_pair_correlation_g(
    coords: RealSexp,
    radii: RealSexp,
    correction: &str,
    window: Option<RealSexp>,
    bandwidth: Option<f64>,
) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
    let rs = validate_finite_real_slice("radii", radii.as_slice())?;
    let win = extract_rect_window(window, c_ref)?;
    let corr = parse_edge_correction(correction)?;
    let bw = match bandwidth {
        Some(v) => Some(validate_scalar_f64(v, "bandwidth")?),
        None => None,
    };
    let res = pair_correlation_g(c_ref, &win, rs, corr, bw).map_err(so_err)?;
    pair_correlation_to_r(&res)
}

#[savvy]
#[allow(
    clippy::too_many_arguments,
    reason = "mirrors full CsrEnvelopeConfig hyperparameters for CSR envelope testing"
)]
fn rs_spatial_csr_envelope(
    coords: RealSexp,
    radii: RealSexp,
    n_sim: i32,
    rank: i32,
    summary: &str,
    correction: &str,
    process: &str,
    use_theoretical_mean: bool,
    seed: i32,
    window: Option<RealSexp>,
    bandwidth: Option<f64>,
) -> savvy::Result<Sexp> {
    let c_ref = real_matrix_as_mat_ref(&coords, "coords")?;
    let rs = validate_finite_real_slice("radii", radii.as_slice())?;
    let win = extract_rect_window(window, c_ref)?;
    let bw = match bandwidth {
        Some(v) => Some(validate_scalar_f64(v, "bandwidth")?),
        None => None,
    };
    let cfg = CsrEnvelopeConfig::default()
        .with_n_sim(validate_positive_usize(n_sim, "n_sim")?)
        .with_rank(validate_positive_usize(rank, "rank")?)
        .with_summary(parse_csr_summary(summary)?)
        .with_correction(parse_edge_correction(correction)?)
        .with_process(parse_csr_process(process)?)
        .with_bandwidth(bw)
        .with_use_theoretical_mean(use_theoretical_mean)
        .with_seed(validate_seed(seed)?);
    let res = csr_envelope(c_ref, &win, rs, &cfg).map_err(so_err)?;
    csr_envelope_to_r(&res)
}
