# Layer 1 API: Dense, Banded, Sparse, Matrix-Equation & HDFE Linear Algebra (`so-linalg`)

#' Solve a Square Linear System via Partial-Pivoting LU Factorization
#'
#' Solves `A x = b` for a 1D vector or 2D matrix `b` using `so-linalg::LuSolver`.
#'
#' @param a Square numeric matrix (`n x n`).
#' @param b Numeric right-hand-side vector (length `n`) or matrix (`n x k`).
#' @returns Numeric vector or matrix solution `x`.
#' @export
so_lu_solve <- function(a, b) {
  b_in <- if (is.matrix(b)) ensure_real_matrix(b, "b") else ensure_real_vec(b, "b")
  rs_linalg_lu_solve(ensure_real_matrix(a, "a"), b_in)
}

#' Matrix Inverse via Partial-Pivoting LU Factorization
#'
#' @param a Square nonsingular numeric matrix.
#' @returns Numeric inverse matrix.
#' @export
so_lu_inverse <- function(a) {
  rs_linalg_lu_inverse(ensure_real_matrix(a, "a"))
}

#' Determinant and Overflow-Safe Log Absolute Determinant via LU Factorization
#'
#' @param a Square numeric matrix.
#' @returns A named list with `det`, `sign`, and `log_abs_det`.
#' @export
so_lu_det <- function(a) {
  rs_linalg_lu_det(ensure_real_matrix(a, "a"))
}

#' Overflow-Safe Log-Determinant of an SPD Matrix via Cholesky
#'
#' @param a Symmetric positive-definite numeric matrix.
#' @returns Numeric scalar `log(det(a))`.
#' @export
so_cholesky_logdet <- function(a) {
  rs_linalg_cholesky_logdet(ensure_real_matrix(a, "a"))
}

#' Symmetric Inverse of an SPD Matrix via Cholesky
#'
#' @param a Symmetric positive-definite numeric matrix.
#' @returns Numeric inverse matrix.
#' @export
so_cholesky_inverse <- function(a) {
  rs_linalg_cholesky_inverse(ensure_real_matrix(a, "a"))
}

#' Cholesky Factorization with Adaptive Diagonal Jitter
#'
#' Computes a lower-triangular Cholesky factor with adaptive diagonal jitter
#' floored by `scale_floor` via `so-linalg::cholesky_with_jitter`.
#'
#' @param a Symmetric numeric matrix.
#' @param scale_floor Non-negative minimum jitter scale floor (default `0.0`).
#' @returns A named list with `lower` (lower-triangular matrix) and `log_det`.
#' @export
so_cholesky_with_jitter <- function(a, scale_floor = 0.0) {
  rs_linalg_cholesky_with_jitter(ensure_real_matrix(a, "a"), as.double(scale_floor)[1L])
}

#' Solve an SPD System via Diagonally Equilibrated Cholesky Factorization
#'
#' @param a Symmetric positive-definite numeric matrix.
#' @param b Numeric right-hand-side vector or matrix.
#' @param adaptive_jitter Logical; retry with adaptive relative diagonal jitter
#'   if needed? Default `FALSE` (strict SPD check).
#' @returns Numeric vector or matrix solution.
#' @export
so_equilibrated_cholesky_solve <- function(a, b, adaptive_jitter = FALSE) {
  b_in <- if (is.matrix(b)) ensure_real_matrix(b, "b") else ensure_real_vec(b, "b")
  rs_linalg_equilibrated_cholesky_solve(
    ensure_real_matrix(a, "a"),
    b_in,
    isTRUE(adaptive_jitter)
  )
}

#' Solve a Square System via Row- and Column-Equilibrated LU Factorization
#'
#' @param a Square numeric matrix.
#' @param b Numeric right-hand-side vector or matrix.
#' @returns Numeric vector or matrix solution in original units.
#' @export
so_equilibrated_lu_solve <- function(a, b) {
  b_in <- if (is.matrix(b)) ensure_real_matrix(b, "b") else ensure_real_vec(b, "b")
  rs_linalg_equilibrated_lu_solve(ensure_real_matrix(a, "a"), b_in)
}

#' Column-Equilibrated Pivoted QR Factorization
#'
#' @param a Numeric matrix (`n x p`).
#' @param rel_tol_rows Optional positive integer effective row count used in
#'   relative rank tolerance.
#' @returns A named list with `rank`, 1-based `pivot_order`, power-of-two
#'   `scales`, `is_zero` logical mask, and `a_equilibrated`.
#' @export
so_factor_equilibrated_qr_mat <- function(a, rel_tol_rows = NULL) {
  rs_linalg_factor_equilibrated_qr_mat(
    ensure_real_matrix(a, "a"),
    as_opt_int(rel_tol_rows, "rel_tol_rows")
  )
}

#' Moore-Penrose Pseudoinverse via Thin SVD
#'
#' @param x Numeric matrix.
#' @param tol Optional relative singular value cutoff.
#' @returns Numeric pseudoinverse matrix.
#' @export
so_svd_pinv <- function(x, tol = NULL) {
  rs_linalg_svd_pinv(
    ensure_real_matrix(x, "x"),
    if (is.null(tol)) NULL else as.double(tol)[1L]
  )
}

#' Minimum-Norm Least-Squares Solution via Thin SVD
#'
#' @param a Numeric design matrix (`n x p`).
#' @param b Numeric right-hand-side vector of length `n`.
#' @param tol Optional relative singular value cutoff.
#' @returns Numeric least-squares coefficient vector of length `p`.
#' @export
so_svd_solve_ls <- function(a, b, tol = NULL) {
  rs_linalg_svd_solve_ls(
    ensure_real_matrix(a, "a"),
    ensure_real_vec(b, "b"),
    if (is.null(tol)) NULL else as.double(tol)[1L]
  )
}

#' Spectral Condition Number via Thin SVD
#'
#' @param a Numeric matrix.
#' @returns Numeric scalar condition number.
#' @export
so_svd_cond <- function(a) {
  rs_linalg_svd_cond(ensure_real_matrix(a, "a"))
}

#' Numerical Matrix Rank via Thin SVD
#'
#' @param a Numeric matrix.
#' @param tol Optional relative singular value cutoff.
#' @returns Integer numerical rank.
#' @export
so_svd_rank <- function(a, tol = NULL) {
  rs_linalg_svd_rank(
    ensure_real_matrix(a, "a"),
    if (is.null(tol)) NULL else as.double(tol)[1L]
  )
}

#' Symmetric Eigendecomposition via StatOxide
#'
#' Computes eigenvalues in ascending order and orthonormal eigenvectors of a
#' symmetric matrix via `so-linalg::SymEigSolver`.
#'
#' @param a Symmetric numeric matrix (`n x n`).
#' @returns A named list with `values`, `vectors`, `condition_number`,
#'   `effective_rank`, and `participation_ratio`.
#' @export
so_sym_eig <- function(a) {
  rs_linalg_sym_eig(ensure_real_matrix(a, "a"))
}

#' Spectral Participation Ratio of a Symmetric Matrix
#'
#' Computes the effective number of active positive eigenvalues
#' `(sum(lambda_i))^2 / sum(lambda_i^2)` over `lambda_i > 0` via
#' `so-linalg::SymEigSolver::participation_ratio`.
#'
#' @param a Symmetric numeric matrix (`n x n`).
#' @returns Numeric scalar participation ratio (`0` if no positive eigenvalues,
#'   otherwise in `[1, ncol(a)]`).
#' @export
so_sym_eig_participation_ratio <- function(a) {
  rs_linalg_sym_eig_participation_ratio(ensure_real_matrix(a, "a"))
}

#' Shrink Off-Diagonal Entries of a Square Matrix Toward Zero
#'
#' Multiplies every off-diagonal entry `(i != j)` of a square numeric matrix by
#' `(1 - shrinkage)` while preserving diagonal entries bit-for-bit via
#' `so-linalg::shrink_off_diagonal_in_place` (on a fresh copy, never mutating
#' the caller's matrix in place).
#'
#' @param mat Square numeric matrix (`n x n`).
#' @param shrinkage Numeric scalar shrinkage intensity in `[0, 1]`.
#' @returns Square numeric matrix (`n x n`) with shrunk off-diagonal entries.
#' @export
so_shrink_off_diagonal <- function(mat, shrinkage) {
  rs_linalg_shrink_off_diagonal(
    ensure_real_matrix(mat, "mat"),
    as.double(shrinkage)[1L]
  )
}

#' Symmetric PSD Matrix Square Root
#'
#' @param a Symmetric positive-semidefinite numeric matrix.
#' @returns Numeric matrix square root.
#' @export
so_sym_eig_sqrt_psd <- function(a) {
  rs_linalg_sym_eig_sqrt_psd(ensure_real_matrix(a, "a"))
}

#' Symmetric PSD Inverse Square Root
#'
#' @param a Symmetric positive-semidefinite numeric matrix.
#' @param rel_tol Relative eigenvalue cutoff (default `1e-12`).
#' @returns Numeric matrix inverse square root on the retained positive
#'   eigenspace.
#' @export
so_inv_sqrt_psd <- function(a, rel_tol = 1e-12) {
  rs_linalg_inv_sqrt_psd(ensure_real_matrix(a, "a"), as.double(rel_tol)[1L])
}

#' Nearest Symmetric Positive-Semidefinite Matrix Projection
#'
#' @param a Symmetric numeric matrix.
#' @param min_eig Minimum eigenvalue floor (default `0.0`).
#' @returns Projected symmetric numeric matrix.
#' @export
so_nearest_psd <- function(a, min_eig = 0.0) {
  rs_linalg_nearest_psd(ensure_real_matrix(a, "a"), as.double(min_eig)[1L])
}

#' Symmetric PSD Pseudoinverse and Numerical Rank
#'
#' @param a Symmetric positive-semidefinite numeric matrix.
#' @param rel_tol Relative eigenvalue cutoff (default `1e-12`).
#' @returns A named list with `pinv` (numeric matrix) and `rank` (integer).
#' @export
so_psd_pinv <- function(a, rel_tol = 1e-12) {
  rs_linalg_psd_pinv(ensure_real_matrix(a, "a"), as.double(rel_tol)[1L])
}

#' Generalized Symmetric-Definite Eigendecomposition
#'
#' Solves `A v = lambda B v` for symmetric `A` and SPD `B` via
#' `so-linalg::GenSymEig`.
#'
#' @param a Symmetric numeric matrix (`n x n`).
#' @param b Symmetric positive-definite numeric matrix (`n x n`).
#' @returns A named list with ascending `values` and `B`-orthonormal `vectors`.
#' @export
so_gen_sym_eig <- function(a, b) {
  rs_linalg_gen_sym_eig(ensure_real_matrix(a, "a"), ensure_real_matrix(b, "b"))
}

#' Generalized Eigenvalues for a Symmetric-Definite Pencil
#'
#' @param a Symmetric numeric matrix (`n x n`).
#' @param b Symmetric positive-definite numeric matrix (`n x n`).
#' @returns Numeric vector of ascending generalized eigenvalues.
#' @export
so_generalized_eigenvalues <- function(a, b) {
  rs_linalg_generalized_eigenvalues(ensure_real_matrix(a, "a"), ensure_real_matrix(b, "b"))
}

#' Eigenvalues of a General Real Square Matrix
#'
#' Computes all eigenvalues (including complex conjugate pairs) of a general
#' real square matrix via `so-linalg::real_eigenvalues`.
#'
#' @param a Square real numeric matrix (`n x n`).
#' @returns Complex vector of length `n`.
#' @export
so_real_eigenvalues <- function(a) {
  res <- rs_linalg_real_eigenvalues(ensure_real_matrix(a, "a"))
  complex(real = res$re, imaginary = res$im)
}

#' Invert a Symmetric Matrix with Automatic Cholesky, LU, or SVD Fallback
#'
#' @param a Symmetric numeric matrix.
#' @returns Numeric inverse or pseudoinverse matrix.
#' @export
so_symmetric_inverse_or_pinv <- function(a) {
  rs_linalg_symmetric_inverse_or_pinv(ensure_real_matrix(a, "a"))
}

#' Compute Symmetric Gram Matrix `t(X) %*% X`
#'
#' @param x Numeric matrix (`n x p`).
#' @returns Symmetric numeric matrix (`p x p`).
#' @export
so_gram_xtx <- function(x) {
  rs_linalg_gram_xtx(ensure_real_matrix(x, "x"))
}

#' Compute Weighted Symmetric Gram Matrix `t(X) %*% diag(w) %*% X`
#'
#' @param x Numeric matrix (`n x p`).
#' @param w Numeric weight vector of length `n`.
#' @returns Symmetric numeric matrix (`p x p`).
#' @export
so_gram_xtwx <- function(x, w) {
  rs_linalg_gram_xtwx(ensure_real_matrix(x, "x"), ensure_real_vec(w, "w"))
}

#' Matrix-Vector Product with a Low-Rank-Plus-Diagonal Operator
#'
#' Evaluates `(alpha * t(B) %*% B + diag(d)) %*% v` without materializing
#' `t(B) %*% B` via `so-linalg::LowRankPlusDiag`. Accepts either a scalar
#' diagonal value or a coordinate-wise length-`n` diagonal vector.
#'
#' @param alpha Numeric scalar multiplier.
#' @param b Numeric factor matrix (`t x n`).
#' @param diag Numeric scalar diagonal value or length-`n` diagonal vector.
#' @param v Numeric vector of length `n`.
#' @returns Numeric result vector of length `n`.
#' @export
so_low_rank_plus_diag_matvec <- function(alpha, b, diag, v) {
  rs_linalg_low_rank_plus_diag_matvec(
    as.double(alpha)[1L],
    ensure_real_matrix(b, "b"),
    ensure_real_vec(diag, "diag"),
    ensure_real_vec(v, "v")
  )
}

#' Quadratic Form with a Low-Rank-Plus-Diagonal Operator
#'
#' Evaluates `t(v) %*% (alpha * t(B) %*% B + diag(d)) %*% v` without
#' materializing `t(B) %*% B`. Accepts either a scalar diagonal value or a
#' coordinate-wise length-`n` diagonal vector.
#'
#' @param alpha Numeric scalar multiplier.
#' @param b Numeric factor matrix (`t x n`).
#' @param diag Numeric scalar diagonal value or length-`n` diagonal vector.
#' @param v Numeric vector of length `n`.
#' @returns Numeric scalar quadratic form value.
#' @export
so_low_rank_plus_diag_quad_form <- function(alpha, b, diag, v) {
  rs_linalg_low_rank_plus_diag_quad_form(
    as.double(alpha)[1L],
    ensure_real_matrix(b, "b"),
    ensure_real_vec(diag, "diag"),
    ensure_real_vec(v, "v")
  )
}

#' Kronecker Product via StatOxide
#'
#' @param a Numeric matrix.
#' @param b Numeric matrix.
#' @returns Kronecker product matrix.
#' @export
so_kronecker <- function(a, b) {
  rs_linalg_kronecker(ensure_real_matrix(a, "a"), ensure_real_matrix(b, "b"))
}

#' Column-Wise Khatri-Rao Product via StatOxide
#'
#' @param a Numeric matrix (`m x k`).
#' @param b Numeric matrix (`n x k`).
#' @returns Khatri-Rao product matrix (`(m * n) x k`).
#' @export
so_khatri_rao <- function(a, b) {
  rs_linalg_khatri_rao(ensure_real_matrix(a, "a"), ensure_real_matrix(b, "b"))
}

#' Sherman-Morrison-Woodbury Inverse Update
#'
#' Computes `solve(A + U %*% C %*% V)` given `a_inv = solve(A)` and
#' `c_inv = solve(C)` via `so-linalg::woodbury_update`.
#'
#' @param a_inv Numeric matrix (`n x n`).
#' @param u Numeric matrix (`n x k`).
#' @param c_inv Numeric matrix (`k x k`).
#' @param v Numeric matrix (`k x n`).
#' @returns Updated inverse matrix (`n x n`).
#' @export
so_woodbury_update <- function(a_inv, u, c_inv, v) {
  rs_linalg_woodbury_update(
    ensure_real_matrix(a_inv, "a_inv"),
    ensure_real_matrix(u, "u"),
    ensure_real_matrix(c_inv, "c_inv"),
    ensure_real_matrix(v, "v")
  )
}

#' Solve the Discrete-Time Lyapunov Equation `X = A X t(A) + Q`
#'
#' @param a Square numeric transition matrix (`n x n`).
#' @param q Symmetric numeric innovation matrix (`n x n`).
#' @returns Numeric solution matrix `X` (`n x n`).
#' @export
so_solve_discrete_lyapunov <- function(a, q) {
  rs_linalg_solve_discrete_lyapunov(ensure_real_matrix(a, "a"), ensure_real_matrix(q, "q"))
}

#' Solve the Discrete-Time Sylvester Equation `X - A X B = C`
#'
#' @param a Square numeric matrix (`m x m`).
#' @param b Square numeric matrix (`n x n`).
#' @param c Numeric right-hand-side matrix (`m x n`).
#' @returns Numeric solution matrix `X` (`m x n`).
#' @export
so_solve_discrete_sylvester <- function(a, b, c) {
  rs_linalg_solve_discrete_sylvester(
    ensure_real_matrix(a, "a"),
    ensure_real_matrix(b, "b"),
    ensure_real_matrix(c, "c")
  )
}

#' Solve a Symmetric Positive-Definite Toeplitz System via Levinson-Durbin
#'
#' @param first_col Numeric vector specifying the first column of the SPD
#'   Toeplitz matrix.
#' @param rhs Numeric right-hand-side vector of the same length.
#' @returns Numeric solution vector.
#' @export
so_solve_symmetric_toeplitz <- function(first_col, rhs) {
  rs_linalg_solve_symmetric_toeplitz(
    ensure_real_vec(first_col, "first_col"),
    ensure_real_vec(rhs, "rhs")
  )
}

#' Solve a Banded Symmetric Positive-Definite Linear System
#'
#' @param lower_bands Numeric matrix of dimension `(bw + 1) x n` storing the
#'   main diagonal in row 1 and subdiagonals in subsequent rows.
#' @param b Numeric right-hand-side vector of length `n`.
#' @returns Numeric solution vector of length `n`.
#' @export
so_solve_banded_spd <- function(lower_bands, b) {
  rs_linalg_solve_banded_spd(
    ensure_real_matrix(lower_bands, "lower_bands"),
    ensure_real_vec(b, "b")
  )
}

#' Exact Trace `tr(solve(A) %*% B)` for Symmetric Banded Matrices
#'
#' @param a_lower_bands Lower-band storage matrix `(bw_a + 1) x n` for SPD `A`.
#' @param b_lower_bands Lower-band storage matrix `(bw_b + 1) x n` for
#'   symmetric `B`.
#' @returns Numeric scalar trace value.
#' @export
so_banded_spd_trace_ainv_b <- function(a_lower_bands, b_lower_bands) {
  rs_linalg_banded_spd_trace_ainv_b(
    ensure_real_matrix(a_lower_bands, "a_lower_bands"),
    ensure_real_matrix(b_lower_bands, "b_lower_bands")
  )
}

#' Sparse CSC Matrix-Vector Product via StatOxide
#'
#' Computes `A %*% x` for a Compressed Sparse Column (CSC) matrix specified with
#' 0-based `col_ptr` and `row_idx` (matching `Matrix::dgCMatrix@p` and `@i`).
#'
#' @param nrows Positive integer number of rows.
#' @param ncols Positive integer number of columns.
#' @param col_ptr Integer vector of length `ncols + 1` (0-based column pointers).
#' @param row_idx Integer vector of 0-based row indices.
#' @param values Numeric vector of nonzero values.
#' @param x Numeric vector of length `ncols`.
#' @returns Numeric vector of length `nrows`.
#' @export
so_sparse_csc_spmv <- function(nrows, ncols, col_ptr, row_idx, values, x) {
  rs_linalg_sparse_csc_spmv(
    as.integer(nrows)[1L],
    as.integer(ncols)[1L],
    as.integer(col_ptr),
    as.integer(row_idx),
    ensure_real_vec(values, "values"),
    ensure_real_vec(x, "x")
  )
}

#' Solve a Sparse CSC SPD System via Jacobi-Preconditioned Conjugate Gradient
#'
#' @param nrows Positive integer number of rows.
#' @param ncols Positive integer number of columns.
#' @param col_ptr Integer vector of 0-based column pointers.
#' @param row_idx Integer vector of 0-based row indices.
#' @param values Numeric vector of nonzero values.
#' @param b Numeric right-hand-side vector.
#' @param tol Positive relative residual tolerance (default `1e-10`).
#' @param max_iter Positive integer maximum CG iterations (default `1000L`).
#' @returns Numeric solution vector.
#' @export
so_sparse_csc_solve_spd_cg <- function(
  nrows,
  ncols,
  col_ptr,
  row_idx,
  values,
  b,
  tol = 1e-10,
  max_iter = 1000L
) {
  rs_linalg_sparse_csc_solve_spd_cg(
    as.integer(nrows)[1L],
    as.integer(ncols)[1L],
    as.integer(col_ptr),
    as.integer(row_idx),
    ensure_real_vec(values, "values"),
    ensure_real_vec(b, "b"),
    as.double(tol)[1L],
    as.integer(max_iter)[1L]
  )
}

#' Solve a Sparse CSC SPD System via Exact Sparse Cholesky Factorization
#'
#' @param nrows Positive integer number of rows.
#' @param ncols Positive integer number of columns.
#' @param col_ptr Integer vector of 0-based column pointers.
#' @param row_idx Integer vector of 0-based row indices.
#' @param values Numeric vector of nonzero values.
#' @param b Numeric right-hand-side vector.
#' @returns Numeric solution vector.
#' @export
so_sparse_csc_solve_spd_cholesky <- function(nrows, ncols, col_ptr, row_idx, values, b) {
  rs_linalg_sparse_csc_solve_spd_cholesky(
    as.integer(nrows)[1L],
    as.integer(ncols)[1L],
    as.integer(col_ptr),
    as.integer(row_idx),
    ensure_real_vec(values, "values"),
    ensure_real_vec(b, "b")
  )
}

#' Exact Sparse Trace `tr(solve(A) %*% B)` via Sparse Cholesky + Takahashi SelInv
#'
#' Computes `tr(A^{-1} B)` for a sparse symmetric positive-definite matrix `A`
#' and symmetric sparse matrix `B` in 0-based CSC format (matching
#' `Matrix::dgCMatrix@p` and `@i`) via sparse Cholesky factorization and
#' Takahashi selected inversion (`so-linalg::sparse_spd_trace_ainv_b_with_workspace`).
#'
#' @param n Positive integer matrix dimension (`A` and `B` are `n x n`).
#' @param a_col_ptr Integer vector of length `n + 1` (0-based column pointers for `A`).
#' @param a_row_idx Integer vector of 0-based row indices for `A`.
#' @param a_values Numeric vector of nonzero values for `A`.
#' @param b_col_ptr Integer vector of length `n + 1` (0-based column pointers for `B`).
#' @param b_row_idx Integer vector of 0-based row indices for `B`.
#' @param b_values Numeric vector of nonzero values for `B`.
#' @returns Numeric scalar `tr(A^{-1} B)`.
#' @export
so_sparse_spd_trace_ainv_b <- function(
  n,
  a_col_ptr,
  a_row_idx,
  a_values,
  b_col_ptr,
  b_row_idx,
  b_values
) {
  rs_linalg_sparse_spd_trace_ainv_b(
    ensure_scalar_int(n, "n"),
    ensure_int_vec(a_col_ptr, "a_col_ptr"),
    ensure_int_vec(a_row_idx, "a_row_idx"),
    ensure_real_vec(a_values, "a_values"),
    ensure_int_vec(b_col_ptr, "b_col_ptr"),
    ensure_int_vec(b_row_idx, "b_row_idx"),
    ensure_real_vec(b_values, "b_values")
  )
}

#' Multi-Way High-Dimensional Fixed-Effects (HDFE) Demeaning via StatOxide
#'
#' Absorbs arbitrary multi-way fixed effects with optional observation weights
#' and iterative Correia (2015) singleton pruning via `so-linalg::HdfeSpec`.
#'
#' @param cols Numeric matrix (`n x k`) or numeric vector (length `n`) to demean.
#' @param fe_groups List of one or more grouping vectors (integer, character, or
#'   factor), each of length `n`.
#' @param weights Optional non-negative numeric observation weights of length `n`.
#' @param drop_singletons Logical; iteratively drop singleton groups? Default `TRUE`.
#' @param tol Positive convergence tolerance (default `1e-10`).
#' @param max_iter Positive integer iteration budget (default `10000L`).
#' @param slopes Optional list of varying-slope specifications (`HdfeSlopeSpec`),
#'   where each element is a list containing 1-based `dim`, continuous `slopes`
#'   (numeric vector, matrix, or list of vectors of length `n`), and optional
#'   logical `include_intercept` (default `TRUE`).
#' @returns A named list with `demeaned` matrix, `active_mask`, `n_obs`,
#'   `n_active`, `n_singletons_dropped`, `absorbed_dof`, `connected_components`,
#'   `redundant_fe`, `group_counts`, `iterations`, and `max_residual`.
#' @export
so_hdfe_demean <- function(
  cols,
  fe_groups,
  weights = NULL,
  drop_singletons = TRUE,
  tol = 1e-10,
  max_iter = 10000L,
  slopes = NULL
) {
  cols_mat <- if (is.matrix(cols)) {
    ensure_real_matrix(cols, "cols")
  } else {
    matrix(ensure_real_vec(cols, "cols"), ncol = 1L)
  }
  if (!is.list(fe_groups)) {
    fe_groups <- list(fe_groups)
  }
  drop_singletons <- ensure_scalar_bool(drop_singletons, "drop_singletons")
  slopes_norm <- if (is.null(slopes)) {
    NULL
  } else {
    if (!is.list(slopes)) {
      stop("`slopes` must be NULL or a list of varying-slope specifications.", call. = FALSE)
    }
    lapply(seq_along(slopes), function(i) {
      entry <- slopes[[i]]
      if (!is.list(entry) || is.null(entry$dim) || is.null(entry$slopes)) {
        stop(
          sprintf("`slopes[[%d]]` must be a list with `dim` and `slopes`.", i),
          call. = FALSE
        )
      }
      dim_val <- ensure_scalar_int(entry$dim, sprintf("slopes[[%d]]$dim", i))
      sv <- entry$slopes
      sv_norm <- if (is.matrix(sv)) {
        m <- ensure_real_matrix(sv, sprintf("slopes[[%d]]$slopes", i))
        if (ncol(m) == 0L) {
          stop(sprintf("`slopes[[%d]]$slopes` must not be empty.", i), call. = FALSE)
        }
        m
      } else if (is.list(sv)) {
        if (length(sv) == 0L) {
          stop(sprintf("`slopes[[%d]]$slopes` must not be empty.", i), call. = FALSE)
        }
        lapply(seq_along(sv), function(j) {
          ensure_real_vec(sv[[j]], sprintf("slopes[[%d]]$slopes[[%d]]", i, j))
        })
      } else {
        ensure_real_vec(sv, sprintf("slopes[[%d]]$slopes", i))
      }
      inc_opt <- as_opt_bool(entry$include_intercept, sprintf("slopes[[%d]]$include_intercept", i))
      inc <- if (is.null(inc_opt)) TRUE else inc_opt
      list(
        dim = dim_val,
        include_intercept = inc,
        slopes = sv_norm
      )
    })
  }
  rs_linalg_hdfe_demean(
    cols_mat,
    fe_groups,
    drop_singletons,
    as.double(tol)[1L],
    as.integer(max_iter)[1L],
    if (is.null(weights)) NULL else ensure_real_vec(weights, "weights"),
    slopes_norm
  )
}
