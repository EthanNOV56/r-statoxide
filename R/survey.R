# Layer 1 API & S3 methods: Complex Survey Sampling & Small Area Estimation (`so-survey`)

wrap_survey_design <- function(handle) {
  raw <- handle$to_r()
  attr(raw, ".handle") <- handle
  class(raw) <- "so_survey_design"
  raw
}

wrap_replicate_design <- function(handle) {
  raw <- handle$to_r()
  attr(raw, ".handle") <- handle
  class(raw) <- "so_replicate_design"
  raw
}

wrap_survey_linearized <- function(handle) {
  raw <- handle$to_r()
  attr(raw, ".handle") <- handle
  class(raw) <- "so_survey_linearized"
  raw
}

wrap_survey_estimate <- function(handle) {
  raw <- handle$to_r()
  attr(raw, ".handle") <- handle
  class(raw) <- "so_survey_estimate"
  raw
}

wrap_survey_glm <- function(handle) {
  raw <- handle$to_r()
  attr(raw, ".handle") <- handle
  class(raw) <- "so_survey_glm"
  raw
}

wrap_survey_coxph <- function(handle) {
  raw <- handle$to_r()
  attr(raw, ".handle") <- handle
  class(raw) <- "so_survey_coxph"
  raw
}

require_survey_design <- function(design, arg = "design") {
  if (!inherits(design, "so_survey_design") || is.null(attr(design, ".handle"))) {
    stop(sprintf("`%s` must be a `so_survey_design` object.", arg), call. = FALSE)
  }
  attr(design, ".handle")
}

require_replicate_design <- function(rep_design, arg = "rep_design") {
  if (!inherits(rep_design, "so_replicate_design") || is.null(attr(rep_design, ".handle"))) {
    stop(sprintf("`%s` must be a `so_replicate_design` object.", arg), call. = FALSE)
  }
  attr(rep_design, ".handle")
}

ensure_survey_mat <- function(x, name = "y") {
  if (is.matrix(x)) {
    return(ensure_real_matrix(x, name))
  }
  matrix(ensure_real_vec(x, name), ncol = 1L)
}

normalize_fpc_arg <- function(fpc, fpc_kind = "population_size") {
  if (is.null(fpc)) {
    return(NULL)
  }
  if (is.list(fpc) && !is.null(fpc$kind) && !is.null(fpc$values)) {
    return(list(list(
      kind = ensure_scalar_chr(fpc$kind, "fpc$kind"),
      values = ensure_real_vec(fpc$values, "fpc$values")
    )))
  }
  if (is.numeric(fpc) && !is.list(fpc)) {
    return(list(list(
      kind = ensure_scalar_chr(fpc_kind, "fpc_kind"),
      values = ensure_real_vec(fpc, "fpc")
    )))
  }
  if (is.list(fpc)) {
    return(lapply(seq_along(fpc), function(i) {
      el <- fpc[[i]]
      if (is.list(el) && !is.null(el$kind) && !is.null(el$values)) {
        list(
          kind = ensure_scalar_chr(el$kind, sprintf("fpc[[%d]]$kind", i)),
          values = ensure_real_vec(el$values, sprintf("fpc[[%d]]$values", i))
        )
      } else {
        list(
          kind = ensure_scalar_chr(fpc_kind, "fpc_kind"),
          values = ensure_real_vec(el, sprintf("fpc[[%d]]", i))
        )
      }
    }))
  }
  stop("`fpc` must be a numeric vector, list(kind, values), or list of per-stage specs.", call. = FALSE)
}

#' Construct a Multi-Stage Stratified Cluster Survey Design (`so-survey`)
#'
#' Builds an immutable `"so_survey_design"` handle supporting multi-stage PSUs,
#' stratification, finite population corrections (`population_size` or
#' `sampling_fraction`), nested PSU relabeling, and all 4 `lonely_psu` rules.
#'
#' @param n_obs Positive integer sample size.
#' @param ids Optional cluster ID vector (single-stage PSU) or list of cluster
#'   ID vectors (multi-stage). Mutually exclusive with `psu`.
#' @param psu Optional single-stage PSU ID vector (alias for `ids`).
#' @param strata Optional Stage-1 stratification vector. Mutually exclusive with
#'   `stage_strata`.
#' @param stage_strata Optional list of per-stage stratification vectors (elements
#'   may be `NULL` for unstratified stages).
#' @param weights Optional strictly positive sampling weight vector.
#' @param probs Optional inclusion probability vector (`weights = 1 / probs`).
#' @param fpc Optional finite population correction: numeric vector,
#'   `list(kind = ..., values = ...)`, or list of per-stage FPC specs.
#' @param fpc_kind Default FPC kind when `fpc` is numeric: `"population_size"`
#'   (default) or `"sampling_fraction"`.
#' @param nest Logical; relabel PSU IDs within strata if `TRUE` (default `FALSE`).
#' @param lonely_psu Lonely-PSU variance rule: `"fail"` (default), `"certainty"`,
#'   `"adjust"`, or `"average"`.
#' @returns An S3 object of class `"so_survey_design"`.
#' @export
so_survey_design <- function(
  n_obs,
  ids = NULL,
  psu = NULL,
  strata = NULL,
  stage_strata = NULL,
  weights = NULL,
  probs = NULL,
  fpc = NULL,
  fpc_kind = "population_size",
  nest = FALSE,
  lonely_psu = "fail"
) {
  if (!is.null(ids) && !is.null(psu)) {
    stop("Specify either `ids` or `psu`, not both.", call. = FALSE)
  }
  ids_list <- if (!is.null(ids)) {
    if (is.list(ids) && !is.data.frame(ids)) ids else list(ids)
  } else if (!is.null(psu)) {
    list(psu)
  } else {
    NULL
  }
  if (!is.null(strata) && !is.null(stage_strata)) {
    stop("Specify either `strata` or `stage_strata`, not both.", call. = FALSE)
  }
  if (!is.null(stage_strata) && (!is.list(stage_strata) || is.data.frame(stage_strata))) {
    stop("`stage_strata` must be a list of optional per-stage strata vectors.", call. = FALSE)
  }
  fpc_norm <- normalize_fpc_arg(fpc, fpc_kind)
  w_vec <- if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  p_vec <- if (is.null(probs)) NULL else ensure_real_vec(probs, "probs")
  handle <- SurveyDesignHandle$new(
    ensure_scalar_int(n_obs, "n_obs"),
    ensure_scalar_bool(nest, "nest"),
    ensure_scalar_chr(lonely_psu, "lonely_psu"),
    ids_list,
    strata,
    stage_strata,
    w_vec,
    p_vec,
    fpc_norm
  )
  wrap_survey_design(handle)
}

#' Construct a Simple Random Sampling (SRS) Survey Design (`so-survey`)
#'
#' @param n_obs Positive integer sample size.
#' @param weights Optional strictly positive numeric weight vector.
#' @returns An S3 object of class `"so_survey_design"`.
#' @export
so_survey_srs <- function(n_obs, weights = NULL) {
  w_vec <- if (is.null(weights)) NULL else ensure_real_vec(weights, "weights")
  handle <- SurveyDesignHandle$srs(ensure_scalar_int(n_obs, "n_obs"), w_vec)
  wrap_survey_design(handle)
}

#' Create a Weight-Preserving Domain Subpopulation Survey Design (`so-survey`)
#'
#' Matches R `survey::subset`: preserves all PSUs, strata, and weights while
#' zeroing out-of-domain estimating equations.
#'
#' @param design A `"so_survey_design"` or `"so_replicate_design"` object.
#' @param mask Logical vector of length `design$n_obs`.
#' @returns A domain-subsetted `"so_survey_design"` or `"so_replicate_design"`.
#' @export
so_svy_subset <- function(design, mask) {
  if (!is.logical(mask) || anyNA(mask)) {
    stop("`mask` must be a non-missing logical vector.", call. = FALSE)
  }
  if (inherits(design, "so_survey_design")) {
    h <- require_survey_design(design)
    return(wrap_survey_design(h$subset_domain(mask)))
  }
  if (inherits(design, "so_replicate_design")) {
    h <- require_replicate_design(design)
    return(wrap_replicate_design(h$subset_domain(mask)))
  }
  stop("`design` must be a `so_survey_design` or `so_replicate_design` object.", call. = FALSE)
}

#' Compute Exact Multi-Stage Taylor Linearization Covariance (`svyrecvar`) (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param scores Numeric `n_obs x k` matrix (or length-`n_obs` vector) of
#'   root-aligned linearized score residuals.
#' @returns A `k x k` numeric covariance matrix.
#' @export
so_svy_taylor_vcov <- function(design, scores) {
  h <- require_survey_design(design)
  h$taylor_vcov(ensure_survey_mat(scores, "scores"))
}

#' Complex-Survey Linearized Taylor Inference for Arbitrary Scores (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param estimates Numeric vector of length `k` point estimates.
#' @param scores Numeric `n_obs x k` matrix (or vector) of score residuals.
#' @param names Optional character vector of length `k` parameter names.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns An S3 object of class `"so_survey_linearized"`.
#' @export
so_svy_infer_linearized <- function(design, estimates, scores, names = NULL, alpha = 0.05) {
  h <- require_survey_design(design)
  res_h <- h$infer_linearized(
    ensure_real_vec(estimates, "estimates"),
    ensure_survey_mat(scores, "scores"),
    ensure_scalar_real(alpha, "alpha"),
    as_opt_chr_vec(names, "names")
  )
  wrap_survey_linearized(res_h)
}

#' Linear Contrast on Complex-Survey Linearized Inference (`so-survey`)
#'
#' @param obj A `"so_survey_linearized"` object.
#' @param design A `"so_survey_design"` object.
#' @param contrast Numeric contrast vector of length `k`.
#' @param label Optional character label.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns An S3 object of class `"so_survey_linearized"`.
#' @export
so_svy_linear_contrast <- function(obj, design, contrast, label = NULL, alpha = 0.05) {
  if (!inherits(obj, "so_survey_linearized") || is.null(attr(obj, ".handle"))) {
    stop("`obj` must be a `so_survey_linearized` object.", call. = FALSE)
  }
  d_h <- require_survey_design(design)
  res_h <- attr(obj, ".handle")$linear_contrast(
    d_h,
    ensure_real_vec(contrast, "contrast"),
    ensure_scalar_real(alpha, "alpha"),
    as_opt_chr(label, "label")
  )
  wrap_survey_linearized(res_h)
}

#' Construct a Replicate-Weight Survey Design (`so-survey`)
#'
#' Converts a `"so_survey_design"` to BRR, Fay's BRR, JK1, JKn, or Rao-Wu-Yue
#' bootstrap replicate weights, or builds a custom replicate design directly
#' from `(weights, rep_weights)`.
#'
#' @param design Optional `"so_survey_design"` object (omit when providing
#'   custom `weights` and `rep_weights`).
#' @param method Replicate method: `"jkn"` (default), `"jk1"`, `"brr"`,
#'   `"fay"`, `"rao_wu_bootstrap"`, or `"custom"`.
#' @param rho Fay perturbation parameter in `[0, 1)` (default `0.5`).
#' @param n_replicates Bootstrap replicate count for `"rao_wu_bootstrap"` (default `100L`).
#' @param seed Non-negative integer RNG seed for `"rao_wu_bootstrap"` (default `0L`).
#' @param weights Optional numeric full-sample weight vector (for custom replicate design).
#' @param rep_weights Optional `n_obs x R` numeric replicate weight matrix.
#' @param scale Overall replicate variance scaling factor (default `1.0`).
#' @param rscales Optional length-`R` per-replicate scale factors.
#' @param mse Logical; center deviations around full-sample estimate if `TRUE`
#'   (default `TRUE`).
#' @param df Optional non-negative integer design degrees of freedom.
#' @returns An S3 object of class `"so_replicate_design"`.
#' @export
so_replicate_design <- function(
  design = NULL,
  method = "jkn",
  rho = 0.5,
  n_replicates = 100L,
  seed = 0L,
  weights = NULL,
  rep_weights = NULL,
  scale = 1.0,
  rscales = NULL,
  mse = TRUE,
  df = NULL
) {
  if (!is.null(design)) {
    d_h <- require_survey_design(design)
    h <- ReplicateDesignHandle$from_design(
      d_h,
      ensure_scalar_chr(method, "method"),
      ensure_scalar_real(rho, "rho"),
      ensure_scalar_int(n_replicates, "n_replicates"),
      ensure_scalar_int(seed, "seed")
    )
    return(wrap_replicate_design(h))
  }
  if (is.null(weights) || is.null(rep_weights)) {
    stop("Provide either `design` or both `weights` and `rep_weights`.", call. = FALSE)
  }
  rs_vec <- if (is.null(rscales)) NULL else ensure_real_vec(rscales, "rscales")
  h <- ReplicateDesignHandle$from_weights(
    ensure_real_vec(weights, "weights"),
    ensure_real_matrix(rep_weights, "rep_weights"),
    ensure_scalar_real(scale, "scale"),
    ensure_scalar_bool(mse, "mse"),
    rs_vec,
    as_opt_int(df, "df")
  )
  wrap_replicate_design(h)
}

#' Post-Stratify a Survey Design (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param strata_post 1-based integer vector or factor mapping each observation
#'   to a post-stratum `1..length(pop_totals)`.
#' @param pop_totals Strictly positive numeric vector of population totals per stratum.
#' @returns A calibrated `"so_survey_design"` object.
#' @export
so_svy_post_stratify <- function(design, strata_post, pop_totals) {
  d_h <- require_survey_design(design)
  sp <- if (is.factor(strata_post)) as.integer(strata_post) else strata_post
  h <- rs_survey_post_stratify(d_h, sp, ensure_real_vec(pop_totals, "pop_totals"))
  wrap_survey_design(h)
}

#' Rake a Survey Design to Multiple Marginal Population Tables (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param margins Non-empty list of margins, each `list(strata = ..., pop_totals = ...)`
#'   where `strata` is a 1-based integer vector or factor.
#' @param max_iter Positive integer maximum IPF iterations (default `50L`).
#' @param tol Positive numeric convergence tolerance (default `1e-10`).
#' @returns A calibrated `"so_survey_design"` object.
#' @export
so_svy_rake <- function(design, margins, max_iter = 50L, tol = 1e-10) {
  d_h <- require_survey_design(design)
  if (!is.list(margins) || length(margins) == 0L) {
    stop("`margins` must be a non-empty list of list(strata, pop_totals).", call. = FALSE)
  }
  norm_margins <- lapply(margins, function(m) {
    st <- if (!is.null(m$strata)) m$strata else m[[1L]]
    pt <- if (!is.null(m$pop_totals)) m$pop_totals else m[[2L]]
    list(
      strata = if (is.factor(st)) as.integer(st) else st,
      pop_totals = ensure_real_vec(pt, "pop_totals")
    )
  })
  h <- rs_survey_rake(
    d_h,
    norm_margins,
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol")
  )
  wrap_survey_design(h)
}

#' Calibrate a Survey Design via Deville-Sarndal GREG (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param x_aux Numeric `n_obs x q` auxiliary calibration matrix (or vector).
#' @param pop_totals Numeric length-`q` vector of known auxiliary population totals.
#' @param cal_fun Calibration distance function: `"linear"` (default), `"raking"`,
#'   or `"logit"`.
#' @param lower Optional lower g-weight bound (required for `"logit"`, `0 <= lower < 1`).
#' @param upper Optional upper g-weight bound (required for `"logit"`, `upper > 1`).
#' @param max_iter Positive integer maximum Newton iterations (default `50L`).
#' @param tol Positive numeric convergence tolerance (default `1e-10`).
#' @returns A calibrated `"so_survey_design"` object.
#' @export
so_svy_calibrate_greg <- function(
  design,
  x_aux,
  pop_totals,
  cal_fun = "linear",
  lower = NULL,
  upper = NULL,
  max_iter = 50L,
  tol = 1e-10
) {
  d_h <- require_survey_design(design)
  h <- rs_survey_calibrate_greg(
    d_h,
    ensure_survey_mat(x_aux, "x_aux"),
    ensure_real_vec(pop_totals, "pop_totals"),
    ensure_scalar_chr(cal_fun, "cal_fun"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    as_opt_real(lower, "lower"),
    as_opt_real(upper, "upper")
  )
  wrap_survey_design(h)
}

#' Post-Stratify a Replicate-Weight Survey Design (`so-survey`)
#'
#' @param rep_design A `"so_replicate_design"` object.
#' @param strata_post 1-based integer vector or factor of post-stratum indices.
#' @param pop_totals Strictly positive numeric vector of population totals.
#' @returns A calibrated `"so_replicate_design"` object.
#' @export
so_svy_post_stratify_replicates <- function(rep_design, strata_post, pop_totals) {
  r_h <- require_replicate_design(rep_design)
  sp <- if (is.factor(strata_post)) as.integer(strata_post) else strata_post
  h <- rs_survey_post_stratify_replicates(r_h, sp, ensure_real_vec(pop_totals, "pop_totals"))
  wrap_replicate_design(h)
}

#' Rake a Replicate-Weight Survey Design (`so-survey`)
#'
#' @param rep_design A `"so_replicate_design"` object.
#' @param margins Non-empty list of margins `list(strata = ..., pop_totals = ...)`.
#' @param max_iter Positive integer maximum iterations (default `50L`).
#' @param tol Positive numeric convergence tolerance (default `1e-10`).
#' @returns A calibrated `"so_replicate_design"` object.
#' @export
so_svy_rake_replicates <- function(rep_design, margins, max_iter = 50L, tol = 1e-10) {
  r_h <- require_replicate_design(rep_design)
  if (!is.list(margins) || length(margins) == 0L) {
    stop("`margins` must be a non-empty list of list(strata, pop_totals).", call. = FALSE)
  }
  norm_margins <- lapply(margins, function(m) {
    st <- if (!is.null(m$strata)) m$strata else m[[1L]]
    pt <- if (!is.null(m$pop_totals)) m$pop_totals else m[[2L]]
    list(
      strata = if (is.factor(st)) as.integer(st) else st,
      pop_totals = ensure_real_vec(pt, "pop_totals")
    )
  })
  h <- rs_survey_rake_replicates(
    r_h,
    norm_margins,
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol")
  )
  wrap_replicate_design(h)
}

#' Calibrate a Replicate-Weight Survey Design via GREG (`so-survey`)
#'
#' @param rep_design A `"so_replicate_design"` object.
#' @param x_aux Numeric `n_obs x q` auxiliary matrix (or vector).
#' @param pop_totals Numeric length-`q` vector of population totals.
#' @param cal_fun Calibration distance function (`"linear"`, `"raking"`, or `"logit"`).
#' @param lower Optional lower g-weight bound (for `"logit"`).
#' @param upper Optional upper g-weight bound (for `"logit"`).
#' @param max_iter Positive integer maximum iterations (default `50L`).
#' @param tol Positive numeric convergence tolerance (default `1e-10`).
#' @returns A calibrated `"so_replicate_design"` object.
#' @export
so_svy_calibrate_greg_replicates <- function(
  rep_design,
  x_aux,
  pop_totals,
  cal_fun = "linear",
  lower = NULL,
  upper = NULL,
  max_iter = 50L,
  tol = 1e-10
) {
  r_h <- require_replicate_design(rep_design)
  h <- rs_survey_calibrate_greg_replicates(
    r_h,
    ensure_survey_mat(x_aux, "x_aux"),
    ensure_real_vec(pop_totals, "pop_totals"),
    ensure_scalar_chr(cal_fun, "cal_fun"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    as_opt_real(lower, "lower"),
    as_opt_real(upper, "upper")
  )
  wrap_replicate_design(h)
}

#' Complex-Survey Mean Estimator (`so-survey`)
#'
#' Works on both Taylor (`"so_survey_design"`) and replicate-weight
#' (`"so_replicate_design"`) designs.
#'
#' @param design A `"so_survey_design"` or `"so_replicate_design"` object.
#' @param y Numeric vector or `n_obs x k` matrix.
#' @param names Optional character vector of variable names.
#' @param deff_wor Logical; use finite-population without-replacement SRS
#'   denominator for DEFF (Taylor designs only; default `FALSE`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns A `"so_survey_estimate"` or `"so_replicate_estimate"` object.
#' @export
so_svy_mean <- function(design, y, names = NULL, deff_wor = FALSE, alpha = 0.05) {
  y_mat <- ensure_survey_mat(y, "y")
  ns <- as_opt_chr_vec(names, "names")
  a <- ensure_scalar_real(alpha, "alpha")
  if (inherits(design, "so_replicate_design")) {
    r_h <- require_replicate_design(design)
    raw <- r_h$svy_mean(y_mat, a, ns)
    class(raw) <- "so_replicate_estimate"
    return(raw)
  }
  d_h <- require_survey_design(design)
  h <- rs_survey_mean(d_h, y_mat, ensure_scalar_bool(deff_wor, "deff_wor"), a, ns)
  wrap_survey_estimate(h)
}

#' Complex-Survey Total Estimator (`so-survey`)
#'
#' Works on both Taylor (`"so_survey_design"`) and replicate-weight
#' (`"so_replicate_design"`) designs.
#'
#' @param design A `"so_survey_design"` or `"so_replicate_design"` object.
#' @param y Numeric vector or `n_obs x k` matrix.
#' @param names Optional character vector of variable names.
#' @param deff_wor Logical; without-replacement DEFF denominator (default `FALSE`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns A `"so_survey_estimate"` or `"so_replicate_estimate"` object.
#' @export
so_svy_total <- function(design, y, names = NULL, deff_wor = FALSE, alpha = 0.05) {
  y_mat <- ensure_survey_mat(y, "y")
  ns <- as_opt_chr_vec(names, "names")
  a <- ensure_scalar_real(alpha, "alpha")
  if (inherits(design, "so_replicate_design")) {
    r_h <- require_replicate_design(design)
    raw <- r_h$svy_total(y_mat, a, ns)
    class(raw) <- "so_replicate_estimate"
    return(raw)
  }
  d_h <- require_survey_design(design)
  h <- rs_survey_total(d_h, y_mat, ensure_scalar_bool(deff_wor, "deff_wor"), a, ns)
  wrap_survey_estimate(h)
}

#' Complex-Survey Ratio Estimator (`so-survey`)
#'
#' Works on both Taylor (`"so_survey_design"`) and replicate-weight
#' (`"so_replicate_design"`) designs.
#'
#' @param design A `"so_survey_design"` or `"so_replicate_design"` object.
#' @param numerator Numeric vector or `n_obs x k` matrix.
#' @param denominator Numeric vector or `n_obs x k` matrix.
#' @param names Optional character vector of ratio names.
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns A `"so_survey_estimate"` or `"so_replicate_estimate"` object.
#' @export
so_svy_ratio <- function(design, numerator, denominator, names = NULL, alpha = 0.05) {
  num_mat <- ensure_survey_mat(numerator, "numerator")
  den_mat <- ensure_survey_mat(denominator, "denominator")
  ns <- as_opt_chr_vec(names, "names")
  a <- ensure_scalar_real(alpha, "alpha")
  if (inherits(design, "so_replicate_design")) {
    r_h <- require_replicate_design(design)
    raw <- r_h$svy_ratio(num_mat, den_mat, a, ns)
    class(raw) <- "so_replicate_estimate"
    return(raw)
  }
  d_h <- require_survey_design(design)
  h <- rs_survey_ratio(d_h, num_mat, den_mat, a, ns)
  wrap_survey_estimate(h)
}

#' Complex-Survey Quantile Estimator (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param y Numeric vector of length `n_obs`.
#' @param probs Numeric vector of quantile probabilities in `(0, 1)`.
#' @param rule Quantile interpolation rule: `"math"` (default) or `"hf7"`.
#' @param ci_method Confidence interval inversion method: `"woodruff"` (default)
#'   or `"beta_wald"` (Korn-Graubard).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns An S3 object of class `"so_survey_quantile"`.
#' @export
so_svy_quantile <- function(
  design,
  y,
  probs = c(0.25, 0.5, 0.75),
  rule = "math",
  ci_method = "woodruff",
  alpha = 0.05
) {
  d_h <- require_survey_design(design)
  raw <- rs_survey_quantile(
    d_h,
    ensure_real_vec(y, "y"),
    ensure_real_vec(probs, "probs"),
    ensure_scalar_chr(rule, "rule"),
    ensure_scalar_chr(ci_method, "ci_method"),
    ensure_scalar_real(alpha, "alpha")
  )
  class(raw) <- "so_survey_quantile"
  raw
}

#' Complex-Survey Generalized Linear Model (`so-survey`)
#'
#' Fits a Binder (1983) pseudo-MLE GLM on a `"so_survey_design"` (or parallel
#' replicate GLM on a `"so_replicate_design"`).
#'
#' @param design A `"so_survey_design"` or `"so_replicate_design"` object.
#' @param x Numeric `n_obs x p` design matrix (or vector).
#' @param y Numeric response vector of length `n_obs`.
#' @param family GLM family (`"gaussian"`, `"binomial"`, `"poisson"`, `"gamma"`,
#'   `"inverse.gaussian"`, `"negbin"`, `"tweedie"`, `"quasipoisson"`, or
#'   `"quasibinomial"`).
#' @param link Optional link function override.
#' @param link_power Optional power link exponent.
#' @param nb_alpha Negative binomial dispersion parameter (default `1.0`).
#' @param tweedie_power Tweedie variance power (default `1.5`).
#' @param offset Optional numeric offset vector.
#' @param max_iter Positive integer maximum IRLS iterations (default `50L`).
#' @param tol Positive convergence tolerance (default `1e-8`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param col_names Optional character vector of covariate names.
#' @returns A `"so_survey_glm"` (for Taylor design) or `"so_replicate_estimate"`
#'   (for replicate design).
#' @export
so_svy_glm <- function(
  design,
  x,
  y,
  family = "gaussian",
  link = NULL,
  link_power = NULL,
  nb_alpha = 1.0,
  tweedie_power = 1.5,
  offset = NULL,
  max_iter = 50L,
  tol = 1e-8,
  alpha = 0.05,
  col_names = NULL
) {
  x_mat <- ensure_survey_mat(x, "x")
  y_vec <- ensure_real_vec(y, "y")
  off_vec <- if (is.null(offset)) NULL else ensure_real_vec(offset, "offset")
  cn <- as_opt_chr_vec(col_names, "col_names")
  if (is.null(cn) && !is.null(colnames(x_mat))) {
    cn <- colnames(x_mat)
  }
  if (inherits(design, "so_replicate_design")) {
    r_h <- require_replicate_design(design)
    raw <- r_h$svy_glm(
      x_mat,
      y_vec,
      ensure_scalar_chr(family, "family"),
      ensure_scalar_real(nb_alpha, "nb_alpha"),
      ensure_scalar_real(tweedie_power, "tweedie_power"),
      ensure_scalar_int(max_iter, "max_iter"),
      ensure_scalar_real(tol, "tol"),
      ensure_scalar_real(alpha, "alpha"),
      as_opt_chr(link, "link"),
      as_opt_real(link_power, "link_power"),
      off_vec,
      cn
    )
    class(raw) <- "so_replicate_estimate"
    return(raw)
  }
  d_h <- require_survey_design(design)
  h <- rs_survey_glm(
    d_h,
    x_mat,
    y_vec,
    ensure_scalar_chr(family, "family"),
    ensure_scalar_real(nb_alpha, "nb_alpha"),
    ensure_scalar_real(tweedie_power, "tweedie_power"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(alpha, "alpha"),
    as_opt_chr(link, "link"),
    as_opt_real(link_power, "link_power"),
    off_vec,
    cn
  )
  wrap_survey_glm(h)
}

#' Complex-Survey Generalized Linear Model via Formula (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param formula An R formula or formula string.
#' @param data A `data.frame`, `tibble`, `data.table`, or named column list.
#' @param family GLM family string (default `"gaussian"`).
#' @param link Optional link function override.
#' @param link_power Optional power link exponent.
#' @param nb_alpha Negative binomial dispersion parameter (default `1.0`).
#' @param tweedie_power Tweedie variance power (default `1.5`).
#' @param offset Optional numeric offset vector.
#' @param max_iter Positive integer maximum IRLS iterations (default `50L`).
#' @param tol Positive convergence tolerance (default `1e-8`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param missing Missing-value policy: `"raise"` (default), `"omit"`, or `"propagate"`.
#' @returns An S3 object of class `"so_survey_glm"`.
#' @export
so_svy_glm_formula <- function(
  design,
  formula,
  data,
  family = "gaussian",
  link = NULL,
  link_power = NULL,
  nb_alpha = 1.0,
  tweedie_power = 1.5,
  offset = NULL,
  max_iter = 50L,
  tol = 1e-8,
  alpha = 0.05,
  missing = c("raise", "omit", "propagate")
) {
  d_h <- require_survey_design(design)
  missing <- match.arg(missing)
  f_str <- canonicalize_formula(formula)
  tbl <- as_so_table(data)
  off_vec <- if (is.null(offset)) NULL else ensure_real_vec(offset, "offset")
  h <- rs_survey_glm_formula(
    d_h,
    f_str,
    tbl,
    ensure_scalar_chr(family, "family"),
    ensure_scalar_real(nb_alpha, "nb_alpha"),
    ensure_scalar_real(tweedie_power, "tweedie_power"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(alpha, "alpha"),
    missing,
    as_opt_chr(link, "link"),
    as_opt_real(link_power, "link_power"),
    off_vec
  )
  wrap_survey_glm(h)
}

#' Rao-Scott Working-Wald / Working-LRT Test on a Survey GLM (`so-survey`)
#'
#' @param fit A `"so_survey_glm"` object.
#' @param design The `"so_survey_design"` used to fit `fit`.
#' @param x Numeric `n_obs x p` design matrix.
#' @param y Numeric response vector.
#' @param term_indices 1-based integer vector of column indices (or character
#'   names matching `fit$col_names`) to test jointly against zero.
#' @param method `"working_wald"` (default) or `"working_lrt"`.
#' @returns Named list with `method`, `term_indices`, `statistic`, `p_value`,
#'   `df_num`, `df_denom`, `eigenvalues`, and `used_saddlepoint`.
#' @export
so_svy_rao_scott_test <- function(
  fit,
  design,
  x,
  y,
  term_indices,
  method = "working_wald"
) {
  if (!inherits(fit, "so_survey_glm") || is.null(attr(fit, ".handle"))) {
    stop("`fit` must be a `so_survey_glm` object.", call. = FALSE)
  }
  d_h <- require_survey_design(design)
  terms <- if (is.character(term_indices)) {
    idx <- match(term_indices, fit$col_names)
    if (anyNA(idx)) {
      stop("Unknown term name(s) in `term_indices`.", call. = FALSE)
    }
    as.integer(idx)
  } else {
    term_indices
  }
  attr(fit, ".handle")$rao_scott_test(
    d_h,
    ensure_survey_mat(x, "x"),
    ensure_real_vec(y, "y"),
    terms,
    ensure_scalar_chr(method, "method")
  )
}

#' Complex-Survey Kaplan-Meier / Nelson-Aalen Survival Estimator (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param time Numeric vector of follow-up times.
#' @param event Binary (`0`/`1` or logical) event indicator vector.
#' @param compute_se Logical; compute linearized standard errors and CIs (default `TRUE`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @returns An S3 object of class `"so_survey_km"`.
#' @export
so_svy_km <- function(design, time, event, compute_se = TRUE, alpha = 0.05) {
  d_h <- require_survey_design(design)
  raw <- rs_survey_km(
    d_h,
    ensure_real_vec(time, "time"),
    event,
    ensure_scalar_bool(compute_se, "compute_se"),
    ensure_scalar_real(alpha, "alpha")
  )
  class(raw) <- "so_survey_km"
  raw
}

#' Complex-Survey Cox Proportional Hazards Model (`so-survey`)
#'
#' @param design A `"so_survey_design"` object.
#' @param x Numeric `n_obs x p` covariate matrix (or vector).
#' @param time Numeric vector of event/censoring times.
#' @param event Binary (`0`/`1` or logical) event indicator vector.
#' @param tie_method Tie handling: `"efron"` (default) or `"breslow"`.
#' @param strata Optional baseline hazard stratification vector.
#' @param offset Optional numeric offset vector.
#' @param max_iter Positive integer maximum Newton iterations (default `50L`).
#' @param tol Positive convergence tolerance (default `1e-10`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param col_names Optional character vector of covariate names.
#' @returns An S3 object of class `"so_survey_coxph"`.
#' @export
so_svy_coxph <- function(
  design,
  x,
  time,
  event,
  tie_method = "efron",
  strata = NULL,
  offset = NULL,
  max_iter = 50L,
  tol = 1e-10,
  alpha = 0.05,
  col_names = NULL
) {
  d_h <- require_survey_design(design)
  x_mat <- ensure_survey_mat(x, "x")
  off_vec <- if (is.null(offset)) NULL else ensure_real_vec(offset, "offset")
  cn <- as_opt_chr_vec(col_names, "col_names")
  if (is.null(cn) && !is.null(colnames(x_mat))) {
    cn <- colnames(x_mat)
  }
  h <- rs_survey_coxph(
    d_h,
    x_mat,
    ensure_real_vec(time, "time"),
    event,
    ensure_scalar_chr(tie_method, "tie_method"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(alpha, "alpha"),
    strata,
    off_vec,
    cn
  )
  wrap_survey_coxph(h)
}

#' Fay-Herriot Area-Level Small Area Estimation (`so-survey`)
#'
#' Fits the Fay-Herriot (1979) area-level random-effects model with exact
#' second-order unbiased MSE across `"reml"`, `"ml"`, `"fay_herriot"`, and
#' `"prasad_rao"`.
#'
#' @param y Numeric vector of direct area-level estimates (length `m`).
#' @param x Numeric `m x p` auxiliary area-level design matrix (or vector).
#' @param sampling_var Strictly positive numeric vector of known area sampling
#'   variances (length `m`).
#' @param method Variance-component estimator: `"reml"` (default), `"ml"`,
#'   `"fay_herriot"`, or `"prasad_rao"`.
#' @param max_iter Positive integer maximum iterations (default `100L`).
#' @param tol Positive convergence tolerance (default `1e-12`).
#' @param alpha Significance level in `(0, 1)` (default `0.05`).
#' @param col_names Optional character vector of covariate names.
#' @returns An S3 object of class `"so_fay_herriot"`.
#' @export
so_sae_fay_herriot <- function(
  y,
  x,
  sampling_var,
  method = "reml",
  max_iter = 100L,
  tol = 1e-12,
  alpha = 0.05,
  col_names = NULL
) {
  x_mat <- ensure_survey_mat(x, "x")
  cn <- as_opt_chr_vec(col_names, "col_names")
  if (is.null(cn) && !is.null(colnames(x_mat))) {
    cn <- colnames(x_mat)
  }
  raw <- rs_survey_sae_fay_herriot(
    ensure_real_vec(y, "y"),
    x_mat,
    ensure_real_vec(sampling_var, "sampling_var"),
    ensure_scalar_chr(method, "method"),
    ensure_scalar_int(max_iter, "max_iter"),
    ensure_scalar_real(tol, "tol"),
    ensure_scalar_real(alpha, "alpha"),
    cn
  )
  class(raw) <- "so_fay_herriot"
  raw
}

#' Export a Survey Fit or Estimate to AutoInfer 2.0 `Estimate` / `EstimateVec` (`so-survey`)
#'
#' @param obj A `"so_survey_estimate"`, `"so_survey_linearized"`, `"so_survey_glm"`,
#'   or `"so_survey_coxph"` object.
#' @param sample A `"so_infer_sample"` handle aligned with the survey observations.
#' @param index Optional 1-based coordinate index; when `NULL` (default), returns
#'   a `"so_infer_estimate_vec"` covering all coordinates, otherwise returns a
#'   scalar `"so_infer_estimate"`.
#' @returns A `"so_infer_estimate_vec"` or `"so_infer_estimate"` handle.
#' @export
so_svy_to_infer <- function(obj, sample, index = NULL) {
  require_infer_sample(sample)
  h <- attr(obj, ".handle")
  if (is.null(h) || !(inherits(obj, "so_survey_estimate") ||
      inherits(obj, "so_survey_linearized") ||
      inherits(obj, "so_survey_glm") ||
      inherits(obj, "so_survey_coxph"))) {
    stop(
      "`obj` must be a `so_survey_estimate`, `so_survey_linearized`, `so_survey_glm`, or `so_survey_coxph` object.",
      call. = FALSE
    )
  }
  if (is.null(index)) {
    return(wrap_infer_estimate_vec(h$to_estimate_vec(sample$.handle)))
  }
  wrap_infer_estimate(h$to_estimate(sample$.handle, ensure_scalar_int(index, "index")))
}

# ============================================================================
# S3 Methods
# ============================================================================

#' @export
print.so_survey_design <- function(x, ...) {
  cat(sprintf(
    "<so_survey_design: n_obs=%d, n_active=%d, stages=%d, strata=%d, psu=%d, degf=%d, calibrated=%s>\n",
    x$n_obs, x$n_active, x$n_stages, x$n_strata, x$n_psu, x$degf, x$is_calibrated
  ))
  invisible(x)
}

#' @export
subset.so_survey_design <- function(x, subset, ...) {
  so_svy_subset(x, subset)
}

#' @export
print.so_replicate_design <- function(x, ...) {
  cat(sprintf(
    "<so_replicate_design: n_obs=%d, n_replicates=%d, method='%s', mse=%s>\n",
    x$n_obs, x$n_replicates, x$method, x$mse
  ))
  invisible(x)
}

#' @export
subset.so_replicate_design <- function(x, subset, ...) {
  so_svy_subset(x, subset)
}

#' @export
print.so_survey_estimate <- function(x, ...) {
  cat(sprintf(
    "StatOxide Survey %s [n_obs=%d, df=%d, kish_n_eff=%.2f]\n",
    x$estimator, x$n_obs, x$df, x$kish_n_eff
  ))
  tab <- data.frame(
    estimate = as.numeric(x$estimates),
    se = as.numeric(x$std_errors),
    deff = as.numeric(x$deff),
    row.names = x$names,
    check.names = FALSE
  )
  print(tab)
  invisible(x)
}

#' @export
coef.so_survey_estimate <- function(object, ...) object$estimates

#' @export
vcov.so_survey_estimate <- function(object, ...) object$vcov

#' @export
confint.so_survey_estimate <- function(object, parm, level = NULL, ...) {
  ci <- object$conf_int
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
summary.so_survey_estimate <- function(object, ...) {
  tab <- data.frame(
    estimate = as.numeric(object$estimates),
    std.error = as.numeric(object$std_errors),
    t.value = as.numeric(object$t_values),
    p.value = as.numeric(object$p_values),
    deff = as.numeric(object$deff),
    row.names = object$names,
    check.names = FALSE
  )
  structure(
    list(estimator = object$estimator, n_obs = object$n_obs, df = object$df, coefficients = tab),
    class = "summary.so_survey_estimate"
  )
}

#' @export
print.so_survey_linearized <- function(x, ...) {
  cat(sprintf("StatOxide Survey Linearized Inference [k=%d, df=%d]\n", length(x$estimates), x$df))
  tab <- data.frame(
    estimate = as.numeric(x$estimates),
    se = as.numeric(x$std_errors),
    t.value = as.numeric(x$t_values),
    p.value = as.numeric(x$p_values),
    row.names = x$names,
    check.names = FALSE
  )
  print(tab)
  invisible(x)
}

#' @export
coef.so_survey_linearized <- function(object, ...) object$estimates

#' @export
vcov.so_survey_linearized <- function(object, ...) object$vcov

#' @export
confint.so_survey_linearized <- function(object, parm, level = NULL, ...) {
  ci <- object$conf_int
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
print.so_replicate_estimate <- function(x, ...) {
  cat(sprintf(
    "StatOxide Replicate Estimate [k=%d, R=%d, mse=%s]\n",
    length(x$estimates), nrow(x$replicates), x$mse
  ))
  tab <- data.frame(
    estimate = as.numeric(x$estimates),
    se = as.numeric(x$std_errors),
    t.value = as.numeric(x$t_values),
    p.value = as.numeric(x$p_values),
    row.names = x$names,
    check.names = FALSE
  )
  print(tab)
  invisible(x)
}

#' @export
coef.so_replicate_estimate <- function(object, ...) object$estimates

#' @export
vcov.so_replicate_estimate <- function(object, ...) object$vcov

#' @export
confint.so_replicate_estimate <- function(object, parm, level = NULL, ...) {
  ci <- object$conf_int
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
print.so_survey_quantile <- function(x, ...) {
  cat(sprintf(
    "StatOxide Survey Quantiles [rule=%s, ci_method=%s, n_obs=%d, df=%d]\n",
    x$rule, x$ci_method, x$n_obs, x$df
  ))
  tab <- data.frame(
    prob = x$probs,
    quantile = as.numeric(x$quantiles),
    se = as.numeric(x$std_errors),
    lower = x$conf_int[, 1L],
    upper = x$conf_int[, 2L],
    check.names = FALSE
  )
  print(tab)
  invisible(x)
}

#' @export
confint.so_survey_quantile <- function(object, parm, level = NULL, ...) {
  ci <- object$conf_int
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
print.so_survey_glm <- function(x, ...) {
  cat(sprintf(
    "StatOxide Survey GLM [family=%s, link=%s, n_obs=%d, df_resid=%.1f, converged=%s]\n",
    x$family, x$link, x$n_obs, x$df_resid, x$converged
  ))
  print(x$coefficients)
  invisible(x)
}

#' @export
coef.so_survey_glm <- function(object, ...) object$coefficients

#' @export
vcov.so_survey_glm <- function(object, ...) object$vcov

#' @export
confint.so_survey_glm <- function(object, parm, level = NULL, ...) {
  ci <- object$conf_int
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
predict.so_survey_glm <- function(
  object,
  newdata,
  type = c("response", "link"),
  offset = NULL,
  ...
) {
  type <- match.arg(type)
  h <- attr(object, ".handle")
  if (is.null(h)) {
    stop("`object` is missing its native SurveyGlmHandle.", call. = FALSE)
  }
  x_mat <- ensure_survey_mat(newdata, "newdata")
  off_vec <- if (is.null(offset)) NULL else ensure_real_vec(offset, "offset")
  if (type == "link") {
    return(h$predict_linear(x_mat, off_vec))
  }
  h$predict_mean(x_mat, off_vec)
}

#' @export
summary.so_survey_glm <- function(object, ...) {
  tab <- data.frame(
    estimate = as.numeric(object$coefficients),
    std.error = as.numeric(object$std_errors),
    t.value = as.numeric(object$t_values),
    p.value = as.numeric(object$p_values),
    row.names = object$col_names,
    check.names = FALSE
  )
  structure(
    list(
      family = object$family,
      link = object$link,
      n_obs = object$n_obs,
      df_resid = object$df_resid,
      deviance = object$deviance,
      dispersion = object$dispersion,
      coefficients = tab
    ),
    class = "summary.so_survey_glm"
  )
}

#' @export
print.so_survey_km <- function(x, ...) {
  cat(sprintf(
    "StatOxide Survey Kaplan-Meier [n_obs=%d, n_events=%d, n_times=%d]\n",
    x$n_obs, x$n_events, length(x$times)
  ))
  invisible(x)
}

#' @export
print.so_survey_coxph <- function(x, ...) {
  cat(sprintf(
    "StatOxide Survey Cox PH [n_obs=%d, n_events=%d, ties=%s, converged=%s]\n",
    x$n_obs, x$n_events, x$tie_method, x$converged
  ))
  print(x$coefficients)
  invisible(x)
}

#' @export
coef.so_survey_coxph <- function(object, ...) object$coefficients

#' @export
vcov.so_survey_coxph <- function(object, ...) object$vcov

#' @export
confint.so_survey_coxph <- function(object, parm, level = NULL, ...) {
  ci <- object$conf_int
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
predict.so_survey_coxph <- function(object, newdata, type = c("risk", "lp"), ...) {
  type <- match.arg(type)
  h <- attr(object, ".handle")
  if (is.null(h)) {
    stop("`object` is missing its native SurveyCoxPhHandle.", call. = FALSE)
  }
  x_mat <- ensure_survey_mat(newdata, "newdata")
  if (type == "lp") {
    return(h$predict_linear(x_mat))
  }
  h$predict_risk(x_mat)
}

#' @export
summary.so_survey_coxph <- function(object, ...) {
  tab <- data.frame(
    estimate = as.numeric(object$coefficients),
    hazard.ratio = as.numeric(object$hazard_ratios),
    std.error = as.numeric(object$std_errors),
    z.value = as.numeric(object$z_values),
    p.value = as.numeric(object$p_values),
    row.names = object$col_names,
    check.names = FALSE
  )
  structure(
    list(n_obs = object$n_obs, n_events = object$n_events, coefficients = tab),
    class = "summary.so_survey_coxph"
  )
}

#' @export
print.so_fay_herriot <- function(x, ...) {
  cat(sprintf(
    "StatOxide Fay-Herriot SAE [method=%s, n_areas=%d, sigma2_u=%.6f, converged=%s]\n",
    x$method, x$n_areas, x$sigma2_u, x$converged
  ))
  print(x$beta)
  invisible(x)
}

#' @export
coef.so_fay_herriot <- function(object, ...) object$beta

#' @export
vcov.so_fay_herriot <- function(object, ...) object$beta_vcov

#' @export
confint.so_fay_herriot <- function(object, parm, level = NULL, ...) {
  ci <- object$beta_conf_int
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
summary.so_fay_herriot <- function(object, ...) {
  tab <- data.frame(
    estimate = as.numeric(object$beta),
    std.error = as.numeric(object$beta_std_errors),
    z.value = as.numeric(object$beta_z_values),
    p.value = as.numeric(object$beta_p_values),
    row.names = object$col_names,
    check.names = FALSE
  )
  structure(
    list(
      method = object$method,
      n_areas = object$n_areas,
      sigma2_u = object$sigma2_u,
      aic = object$aic,
      bic = object$bic,
      coefficients = tab
    ),
    class = "summary.so_fay_herriot"
  )
}
