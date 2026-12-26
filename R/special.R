# Layer 1 API: Special Functions, Quadrature & FFT (`so-special`)

#' Log-Gamma Magnitude and Sign
#'
#' Returns both `log(abs(gamma(x)))` and `sign(gamma(x))` via
#' `so-special::lgamma_sign`.
#'
#' @param x Numeric vector.
#' @returns A named list with numeric vector `lgamma` and integer vector `sign`.
#' @export
so_lgamma_sign <- function(x) {
  rs_special_lgamma_sign(ensure_real_vec(x, "x"))
}

#' Natural Logarithm of the Factorial `log(n!)`
#'
#' @param n Numeric or integer vector of non-negative integers.
#' @returns Numeric vector of `log(n!)` values.
#' @export
so_ln_factorial <- function(n) {
  rs_special_ln_factorial(ensure_real_vec(n, "n"))
}

#' Natural Logarithm of the Binomial Coefficient `log(choose(n, k))`
#'
#' @param n Numeric or integer vector of non-negative integers.
#' @param k Numeric or integer vector of non-negative integers.
#' @returns Numeric vector of log binomial coefficients.
#' @export
so_ln_binomial <- function(n, k) {
  rs_special_ln_binomial(ensure_real_vec(n, "n"), ensure_real_vec(k, "k"))
}

#' Polygamma Function of Non-Negative Integer Order `n`
#'
#' @param n Non-negative integer derivative order (`0L` = digamma, `1L` = trigamma).
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_polygamma <- function(n, x) {
  rs_special_polygamma(as.integer(n)[1L], ensure_real_vec(x, "x"))
}

#' Regularized Upper Incomplete Gamma Function `Q(a, x)`
#'
#' @param a Numeric vector of positive shape parameters.
#' @param x Numeric vector of non-negative evaluation points.
#' @returns Numeric vector.
#' @export
so_gammaincc <- function(a, x) {
  rs_special_gammaincc(ensure_real_vec(a, "a"), ensure_real_vec(x, "x"))
}

#' Inverse Regularized Lower Incomplete Gamma Function
#'
#' Solves `P(a, x) = p` for `x`.
#'
#' @param a Numeric vector of positive shape parameters.
#' @param p Numeric vector of probabilities in `[0, 1]`.
#' @returns Numeric vector.
#' @export
so_gammaincinv <- function(a, p) {
  rs_special_gammaincinv(ensure_real_vec(a, "a"), ensure_real_vec(p, "p"))
}

#' Inverse Regularized Upper Incomplete Gamma Function
#'
#' Solves `Q(a, x) = q` for `x`.
#'
#' @param a Numeric vector of positive shape parameters.
#' @param q Numeric vector of upper-tail probabilities in `[0, 1]`.
#' @returns Numeric vector.
#' @export
so_gammainccinv <- function(a, q) {
  rs_special_gammainccinv(ensure_real_vec(a, "a"), ensure_real_vec(q, "q"))
}

#' Complementary Regularized Incomplete Beta Function `1 - I_x(a, b)`
#'
#' @param a Numeric vector of positive shape parameters.
#' @param b Numeric vector of positive shape parameters.
#' @param x Numeric vector in `[0, 1]`.
#' @returns Numeric vector.
#' @export
so_betaincc <- function(a, b, x) {
  rs_special_betaincc(
    ensure_real_vec(a, "a"),
    ensure_real_vec(b, "b"),
    ensure_real_vec(x, "x")
  )
}

#' Inverse Regularized Incomplete Beta Function
#'
#' Solves `I_x(a, b) = p` for `x`.
#'
#' @param a Numeric vector of positive shape parameters.
#' @param b Numeric vector of positive shape parameters.
#' @param p Numeric vector of probabilities in `[0, 1]`.
#' @returns Numeric vector.
#' @export
so_betaincinv <- function(a, b, p) {
  rs_special_betaincinv(
    ensure_real_vec(a, "a"),
    ensure_real_vec(b, "b"),
    ensure_real_vec(p, "p")
  )
}

#' Inverse Complementary Regularized Incomplete Beta Function
#'
#' Solves `1 - I_x(a, b) = q` for `x`.
#'
#' @param a Numeric vector of positive shape parameters.
#' @param b Numeric vector of positive shape parameters.
#' @param q Numeric vector of upper-tail probabilities in `[0, 1]`.
#' @returns Numeric vector.
#' @export
so_betainccinv <- function(a, b, q) {
  rs_special_betainccinv(
    ensure_real_vec(a, "a"),
    ensure_real_vec(b, "b"),
    ensure_real_vec(q, "q")
  )
}

#' Scaled Complementary Error Function `exp(x^2) * erfc(x)`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_erfcx <- function(x) {
  rs_special_erfcx(ensure_real_vec(x, "x"))
}

#' Inverse Complementary Error Function
#'
#' @param y Numeric vector in `(0, 2)`.
#' @returns Numeric vector.
#' @export
so_erfcinv <- function(y) {
  rs_special_erfcinv(ensure_real_vec(y, "y"))
}

#' Standard Normal Probability Density Function
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_norm_pdf <- function(x) {
  rs_special_norm_pdf(ensure_real_vec(x, "x"))
}

#' Standard Normal Survival Function `1 - Phi(x)`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_norm_sf <- function(x) {
  rs_special_norm_sf(ensure_real_vec(x, "x"))
}

#' Standard Normal Inverse Cumulative Distribution Function (Quantile Function)
#'
#' Computes the standard normal inverse CDF `Phi^{-1}(p)` using StatOxide's
#' vectorized block-SIMD slice kernel (`so-special::norm_ppf_slice`) while
#' preserving `NA_real_` and `NaN` distinctions.
#'
#' @param p Numeric vector of probabilities in `[0, 1]`.
#' @returns Numeric vector of standard normal quantiles.
#' @export
so_norm_ppf <- function(p) {
  rs_special_ndtri(ensure_real_vec(p, "p"))
}

#' Standard Normal Inverse Survival Function
#'
#' @param q Numeric vector of upper-tail probabilities in `[0, 1]`.
#' @returns Numeric vector.
#' @export
so_norm_isf <- function(q) {
  rs_special_norm_isf(ensure_real_vec(q, "q"))
}

#' Log Standard Normal Survival Function `log(1 - Phi(x))`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_log_norm_sf <- function(x) {
  rs_special_log_norm_sf(ensure_real_vec(x, "x"))
}

#' Deep-Tail Inverse Log Standard Normal CDF
#'
#' Solves `log(Phi(x)) = y` for `x` with full deep-tail accuracy.
#'
#' @param y Numeric vector of non-positive log-probabilities.
#' @returns Numeric vector.
#' @export
so_ndtri_exp <- function(y) {
  rs_special_ndtri_exp(ensure_real_vec(y, "y"))
}

#' Owen's T Function `T(h, a)`
#'
#' @param h Numeric vector.
#' @param a Numeric vector.
#' @returns Numeric vector.
#' @export
so_owens_t <- function(h, a) {
  rs_special_owens_t(ensure_real_vec(h, "h"), ensure_real_vec(a, "a"))
}

#' Bessel Function of the First Kind of Order 0 (`J_0`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_j0 <- function(x) {
  rs_special_bessel_j0(ensure_real_vec(x, "x"))
}

#' Bessel Function of the First Kind of Order 1 (`J_1`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_j1 <- function(x) {
  rs_special_bessel_j1(ensure_real_vec(x, "x"))
}

#' Bessel Function of the First Kind of Integer Order `n` (`J_n`)
#'
#' @param n Integer order.
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_jn <- function(n, x) {
  rs_special_bessel_jn(as.integer(n)[1L], ensure_real_vec(x, "x"))
}

#' Bessel Function of the Second Kind of Order 0 (`Y_0`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_y0 <- function(x) {
  rs_special_bessel_y0(ensure_real_vec(x, "x"))
}

#' Bessel Function of the Second Kind of Order 1 (`Y_1`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_y1 <- function(x) {
  rs_special_bessel_y1(ensure_real_vec(x, "x"))
}

#' Bessel Function of the Second Kind of Integer Order `n` (`Y_n`)
#'
#' @param n Integer order.
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_yn <- function(n, x) {
  rs_special_bessel_yn(as.integer(n)[1L], ensure_real_vec(x, "x"))
}

#' Modified Bessel Function of the First Kind of Order 0 (`I_0`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_i0 <- function(x) {
  rs_special_bessel_i0(ensure_real_vec(x, "x"))
}

#' Exponentially Scaled Modified Bessel Function `exp(-abs(x)) * I_0(x)`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_i0e <- function(x) {
  rs_special_bessel_i0e(ensure_real_vec(x, "x"))
}

#' Modified Bessel Function of the First Kind of Order 1 (`I_1`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_i1 <- function(x) {
  rs_special_bessel_i1(ensure_real_vec(x, "x"))
}

#' Exponentially Scaled Modified Bessel Function `exp(-abs(x)) * I_1(x)`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_i1e <- function(x) {
  rs_special_bessel_i1e(ensure_real_vec(x, "x"))
}

#' Modified Bessel Function of the First Kind of Real Order `nu` (`I_nu`)
#'
#' @param nu Numeric vector of real orders.
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_iv <- function(nu, x) {
  rs_special_bessel_iv(ensure_real_vec(nu, "nu"), ensure_real_vec(x, "x"))
}

#' Exponentially Scaled Modified Bessel Function `exp(-abs(x)) * I_nu(x)`
#'
#' @param nu Numeric vector of real orders.
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_ive <- function(nu, x) {
  rs_special_bessel_ive(ensure_real_vec(nu, "nu"), ensure_real_vec(x, "x"))
}

#' Modified Bessel Function of the Second Kind of Order 0 (`K_0`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_k0 <- function(x) {
  rs_special_bessel_k0(ensure_real_vec(x, "x"))
}

#' Exponentially Scaled Modified Bessel Function `exp(x) * K_0(x)`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_k0e <- function(x) {
  rs_special_bessel_k0e(ensure_real_vec(x, "x"))
}

#' Modified Bessel Function of the Second Kind of Order 1 (`K_1`)
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_k1 <- function(x) {
  rs_special_bessel_k1(ensure_real_vec(x, "x"))
}

#' Exponentially Scaled Modified Bessel Function `exp(x) * K_1(x)`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_k1e <- function(x) {
  rs_special_bessel_k1e(ensure_real_vec(x, "x"))
}

#' Modified Bessel Function of the Second Kind of Real Order `nu` (`K_nu`)
#'
#' @param nu Numeric vector of real orders.
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_kv <- function(nu, x) {
  rs_special_bessel_kv(ensure_real_vec(nu, "nu"), ensure_real_vec(x, "x"))
}

#' Exponentially Scaled Modified Bessel Function `exp(x) * K_nu(x)`
#'
#' @param nu Numeric vector of real orders.
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_bessel_kve <- function(nu, x) {
  rs_special_bessel_kve(ensure_real_vec(nu, "nu"), ensure_real_vec(x, "x"))
}

#' Principal Branch `W_0(x)` of the Lambert W Function
#'
#' @param x Numeric vector (`x >= -1 / exp(1)`).
#' @returns Numeric vector.
#' @export
so_lambert_w0 <- function(x) {
  rs_special_lambert_w0(ensure_real_vec(x, "x"))
}

#' Secondary Real Branch `W_{-1}(x)` of the Lambert W Function
#'
#' @param x Numeric vector in `[-1 / exp(1), 0)`.
#' @returns Numeric vector.
#' @export
so_lambert_wm1 <- function(x) {
  rs_special_lambert_wm1(ensure_real_vec(x, "x"))
}

#' Wright Omega Function `omega(x) = W_0(exp(x))`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_wright_omega <- function(x) {
  rs_special_wright_omega(ensure_real_vec(x, "x"))
}

#' Exponential Integral `E_1(x)`
#'
#' @param x Numeric vector of positive values.
#' @returns Numeric vector.
#' @export
so_exp1 <- function(x) {
  rs_special_exp1(ensure_real_vec(x, "x"))
}

#' Exponential Integral `Ei(x)`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_expi <- function(x) {
  rs_special_expi(ensure_real_vec(x, "x"))
}

#' Riemann Zeta Function `zeta(s)`
#'
#' @param s Numeric vector.
#' @returns Numeric vector.
#' @export
so_zeta <- function(s) {
  rs_special_zeta(ensure_real_vec(s, "s"))
}

#' Hurwitz Zeta Function `zeta(s, q)`
#'
#' @param s Numeric vector.
#' @param q Numeric vector (`q > 0`).
#' @returns Numeric vector.
#' @export
so_hurwitz_zeta <- function(s, q) {
  rs_special_hurwitz_zeta(ensure_real_vec(s, "s"), ensure_real_vec(q, "q"))
}

#' Spence's Dilogarithm Function `Li_2(1 - z)`
#'
#' @param z Numeric vector.
#' @returns Numeric vector.
#' @export
so_spence <- function(z) {
  rs_special_spence(ensure_real_vec(z, "z"))
}

#' Noncentral Chi-Squared Cumulative Distribution Function
#'
#' @param x Numeric vector of quantiles.
#' @param df Numeric vector of positive degrees of freedom.
#' @param nc Numeric vector of non-negative noncentrality parameters.
#' @returns Numeric vector.
#' @export
so_nchisq_cdf <- function(x, df, nc) {
  rs_special_nchisq_cdf(
    ensure_real_vec(x, "x"),
    ensure_real_vec(df, "df"),
    ensure_real_vec(nc, "nc")
  )
}

#' Noncentral Chi-Squared Survival Function
#'
#' @param x Numeric vector of quantiles.
#' @param df Numeric vector of positive degrees of freedom.
#' @param nc Numeric vector of non-negative noncentrality parameters.
#' @returns Numeric vector.
#' @export
so_nchisq_sf <- function(x, df, nc) {
  rs_special_nchisq_sf(
    ensure_real_vec(x, "x"),
    ensure_real_vec(df, "df"),
    ensure_real_vec(nc, "nc")
  )
}

#' Noncentral Student-t Cumulative Distribution Function
#'
#' @param x Numeric vector of quantiles.
#' @param df Numeric vector of positive degrees of freedom.
#' @param nc Numeric vector of noncentrality parameters.
#' @returns Numeric vector.
#' @export
so_nct_cdf <- function(x, df, nc) {
  rs_special_nct_cdf(
    ensure_real_vec(x, "x"),
    ensure_real_vec(df, "df"),
    ensure_real_vec(nc, "nc")
  )
}

#' Central Student-t Cumulative Distribution Function
#'
#' @param t Numeric vector of quantiles.
#' @param df Numeric vector of positive degrees of freedom.
#' @returns Numeric vector.
#' @export
so_student_t_cdf <- function(t, df) {
  rs_special_student_t_cdf(ensure_real_vec(t, "t"), ensure_real_vec(df, "df"))
}

#' Noncentral F Cumulative Distribution Function
#'
#' @param x Numeric vector of quantiles.
#' @param df1 Numeric vector of numerator degrees of freedom.
#' @param df2 Numeric vector of denominator degrees of freedom.
#' @param nc Numeric vector of non-negative noncentrality parameters.
#' @returns Numeric vector.
#' @export
so_ncf_cdf <- function(x, df1, df2, nc) {
  rs_special_ncf_cdf(
    ensure_real_vec(x, "x"),
    ensure_real_vec(df1, "df1"),
    ensure_real_vec(df2, "df2"),
    ensure_real_vec(nc, "nc")
  )
}

#' Noncentral F Survival Function
#'
#' @param x Numeric vector of quantiles.
#' @param df1 Numeric vector of numerator degrees of freedom.
#' @param df2 Numeric vector of denominator degrees of freedom.
#' @param nc Numeric vector of non-negative noncentrality parameters.
#' @returns Numeric vector.
#' @export
so_ncf_sf <- function(x, df1, df2, nc) {
  rs_special_ncf_sf(
    ensure_real_vec(x, "x"),
    ensure_real_vec(df1, "df1"),
    ensure_real_vec(df2, "df2"),
    ensure_real_vec(nc, "nc")
  )
}

#' Noncentral F Log-Density Function
#'
#' @param x Numeric vector of evaluation points.
#' @param df1 Numeric vector of numerator degrees of freedom.
#' @param df2 Numeric vector of denominator degrees of freedom.
#' @param nc Numeric vector of non-negative noncentrality parameters.
#' @returns Numeric vector.
#' @export
so_ncf_log_pdf <- function(x, df1, df2, nc) {
  rs_special_ncf_log_pdf(
    ensure_real_vec(x, "x"),
    ensure_real_vec(df1, "df1"),
    ensure_real_vec(df2, "df2"),
    ensure_real_vec(nc, "nc")
  )
}

#' Confluent Hypergeometric Function `1F1(a; b; z)` (Kummer's M)
#'
#' @param a Numeric vector.
#' @param b Numeric vector.
#' @param z Numeric vector.
#' @returns Numeric vector.
#' @export
so_hyp1f1 <- function(a, b, z) {
  rs_special_hyp1f1(
    ensure_real_vec(a, "a"),
    ensure_real_vec(b, "b"),
    ensure_real_vec(z, "z")
  )
}

#' Gauss Hypergeometric Function `2F1(a, b; c; z)`
#'
#' @param a Numeric vector.
#' @param b Numeric vector.
#' @param c Numeric vector.
#' @param z Numeric vector.
#' @returns Numeric vector.
#' @export
so_hyp2f1 <- function(a, b, c, z) {
  rs_special_hyp2f1(
    ensure_real_vec(a, "a"),
    ensure_real_vec(b, "b"),
    ensure_real_vec(c, "c"),
    ensure_real_vec(z, "z")
  )
}

#' Numerically Stable Softplus Function `log(1 + exp(x))`
#'
#' @param x Numeric vector.
#' @returns Numeric vector.
#' @export
so_softplus <- function(x) {
  rs_special_softplus(ensure_real_vec(x, "x"))
}

#' Numerically Stable `log(1 - exp(x))` for `x <= 0`
#'
#' @param x Numeric vector (`x <= 0`; returns `NaN` for `x > 0`).
#' @returns Numeric vector.
#' @export
so_log1mexp <- function(x) {
  rs_special_log1mexp(ensure_real_vec(x, "x"))
}

#' Numerically Stable `log(exp(a) + exp(b))`
#'
#' @param a Numeric vector.
#' @param b Numeric vector.
#' @returns Numeric vector.
#' @export
so_logaddexp <- function(a, b) {
  rs_special_logaddexp(ensure_real_vec(a, "a"), ensure_real_vec(b, "b"))
}

#' Numerically Stable `log(exp(a) - exp(b))`
#'
#' @param a Numeric vector.
#' @param b Numeric vector (`b <= a`).
#' @returns Numeric vector.
#' @export
so_logsubexp <- function(a, b) {
  rs_special_logsubexp(ensure_real_vec(a, "a"), ensure_real_vec(b, "b"))
}

#' Numerically Stable Log-Sum-Exp Reduction
#'
#' @param values Numeric vector.
#' @returns Numeric scalar `log(sum(exp(values)))`.
#' @export
so_logsumexp <- function(values) {
  rs_special_logsumexp(ensure_real_vec(values, "values"))
}

#' Safe `x * log(y)` with `0 * log(0) = 0`
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#' @returns Numeric vector.
#' @export
so_xlogy <- function(x, y) {
  rs_special_xlogy(ensure_real_vec(x, "x"), ensure_real_vec(y, "y"))
}

#' Safe `x * log1p(y)` with `0 * log1p(y) = 0`
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#' @returns Numeric vector.
#' @export
so_xlog1py <- function(x, y) {
  rs_special_xlog1py(ensure_real_vec(x, "x"), ensure_real_vec(y, "y"))
}

#' Box-Cox Power Transformation `(x^lmbda - 1) / lmbda`
#'
#' @param x Numeric vector of positive values.
#' @param lmbda Numeric vector of power exponents.
#' @returns Numeric vector.
#' @export
so_boxcox <- function(x, lmbda) {
  rs_special_boxcox(ensure_real_vec(x, "x"), ensure_real_vec(lmbda, "lmbda"))
}

#' Shifted Box-Cox Transformation `((1 + x)^lmbda - 1) / lmbda`
#'
#' @param x Numeric vector (`x > -1`).
#' @param lmbda Numeric vector of power exponents.
#' @returns Numeric vector.
#' @export
so_boxcox1p <- function(x, lmbda) {
  rs_special_boxcox1p(ensure_real_vec(x, "x"), ensure_real_vec(lmbda, "lmbda"))
}

#' Gauss-Legendre Quadrature Nodes and Weights on `[-1, 1]`
#'
#' @param n Positive integer number of quadrature nodes.
#' @returns A named list with numeric vectors `nodes` and `weights`.
#' @export
so_gauss_legendre_nodes_weights <- function(n) {
  rs_special_gauss_legendre_nodes_weights(as.integer(n)[1L])
}

#' Physicist's Gauss-Hermite Quadrature Nodes and Weights
#'
#' @param n Positive integer number of quadrature nodes.
#' @returns A named list with numeric vectors `nodes` and `weights`.
#' @export
so_gauss_hermite_nodes_weights <- function(n) {
  rs_special_gauss_hermite_nodes_weights(as.integer(n)[1L])
}

#' Adaptive Gauss-Kronrod Numerical Integration
#'
#' Integrates an R scalar function `f` over `[a, b]` (finite or infinite
#' endpoints) using StatOxide's G7-K15 adaptive integrator
#' (`so-special::quad_adaptive`).
#'
#' @param f An R function taking a numeric scalar and returning a numeric scalar.
#' @param a Lower integration limit (may be `-Inf`).
#' @param b Upper integration limit (may be `Inf`).
#' @param abs_tol Non-negative absolute error tolerance (default `1e-10`).
#' @param rel_tol Non-negative relative error tolerance (default `1e-10`).
#' @param max_subdivisions Positive integer subdivision limit (default `64L`).
#' @returns A named list with `value` and `abs_error`.
#' @export
so_quad_adaptive <- function(
  f,
  a,
  b,
  abs_tol = 1e-10,
  rel_tol = 1e-10,
  max_subdivisions = 64L
) {
  if (!is.function(f)) {
    stop("`f` must be an R function.", call. = FALSE)
  }
  rs_special_quad_adaptive(
    f,
    as.double(a)[1L],
    as.double(b)[1L],
    as.double(abs_tol)[1L],
    as.double(rel_tol)[1L],
    as.integer(max_subdivisions)[1L]
  )
}

#' Arbitrary-Length 1D Complex Fast Fourier Transform
#'
#' Computes the unnormalized 1D DFT via Cooley-Tukey / Bluestein FFT in
#' `so-special::fft`.
#'
#' @param x Complex or numeric input vector.
#' @param im Optional numeric imaginary part when `x` is numeric.
#' @returns Complex vector of length `length(x)`.
#' @export
so_fft <- function(x, im = NULL) {
  if (is.complex(x)) {
    if (!is.null(im)) {
      stop("Do not pass `im` when `x` is already complex.", call. = FALSE)
    }
    res <- rs_special_fft(Re(x), Im(x))
  } else {
    res <- rs_special_fft(
      ensure_real_vec(x, "x"),
      if (is.null(im)) NULL else ensure_real_vec(im, "im")
    )
  }
  complex(real = res$re, imaginary = res$im)
}

#' Arbitrary-Length 1D Inverse Complex Fast Fourier Transform
#'
#' Computes the normalized (`1 / n`) 1D inverse DFT via `so-special::ifft`.
#'
#' @param x Complex or numeric spectrum vector.
#' @param im Optional numeric imaginary part when `x` is numeric.
#' @returns Complex vector of length `length(x)`.
#' @export
so_ifft <- function(x, im = NULL) {
  if (is.complex(x)) {
    if (!is.null(im)) {
      stop("Do not pass `im` when `x` is already complex.", call. = FALSE)
    }
    res <- rs_special_ifft(Re(x), Im(x))
  } else {
    res <- rs_special_ifft(
      ensure_real_vec(x, "x"),
      if (is.null(im)) NULL else ensure_real_vec(im, "im")
    )
  }
  complex(real = res$re, imaginary = res$im)
}

#' Real-Input 1D Fast Fourier Transform
#'
#' Computes the `floor(n / 2) + 1` non-negative Hermitian frequency bins via
#' `so-special::rfft`.
#'
#' @param x Real numeric input vector.
#' @returns Complex vector of length `floor(length(x) / 2) + 1`.
#' @export
so_rfft <- function(x) {
  res <- rs_special_rfft(ensure_real_vec(x, "x"))
  complex(real = res$re, imaginary = res$im)
}

#' Biased Sample Autocovariance Sequence via Zero-Padded FFT
#'
#' Computes all lags `0..(n - 1)` of the biased sample autocovariance in
#' `O(n log n)` time via `so-special::autocovariance_fft`.
#'
#' @param x Numeric series vector.
#' @returns Numeric vector of autocovariances at lags `0..(length(x) - 1)`.
#' @export
so_autocovariance_fft <- function(x) {
  rs_special_autocovariance_fft(ensure_real_vec(x, "x"))
}
