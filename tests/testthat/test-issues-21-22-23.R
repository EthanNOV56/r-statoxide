test_that("issue #21: spearman_corr_from_ranks & spearman_corr_matrix match base R", {
  set.seed(20260921L)
  x <- rnorm(300)
  y <- 0.7 * x + 0.3 * rnorm(300)
  x[seq(1, 300, by = 15)] <- 0.0
  rx <- so$stats$rank_data(x, method = "average")
  ry <- so$stats$rank_data(y, method = "average")

  rho_ranks <- so$stats$spearman_corr_from_ranks(rx, ry)
  rho_test <- so$stats$spearman_corr(x, y)$statistic
  rho_r <- stats::cor(x, y, method = "spearman")

  expect_identical(rho_ranks, rho_test)
  expect_equal(rho_ranks, rho_r, tolerance = 1e-13)
  expect_identical(so_spearman_corr_from_ranks(rx, ry), rho_ranks)

  mat <- cbind(a = x, b = y, c = round(rnorm(300), 1), d = rnorm(300))
  sm <- so$stats$spearman_corr_matrix(mat)
  ref_sm <- stats::cor(mat, method = "spearman")
  expect_equal(unname(sm), unname(ref_sm), tolerance = 1e-13)
  expect_identical(colnames(sm), colnames(mat))
  expect_identical(rownames(sm), colnames(mat))
  expect_equal(unname(diag(sm)), rep(1.0, 4L), tolerance = 0)
})

test_that("issue #23: pearson_corr_nan & spearman_corr_nan match pairwise-complete R cor", {
  set.seed(20260923L)
  x <- rnorm(320)
  y <- -0.6 * x + 0.4 * rnorm(320)
  x[seq(1, 320, by = 11)] <- NA_real_
  y[seq(3, 320, by = 13)] <- NA_real_
  x[5] <- Inf
  y[7] <- -Inf

  keep <- is.finite(x) & is.finite(y)
  ref_p <- stats::cor(x[keep], y[keep], method = "pearson")
  ref_s <- stats::cor(x[keep], y[keep], method = "spearman")

  got_p <- so$stats$pearson_corr_nan(x, y)
  got_s <- so$stats$spearman_corr_nan(x, y)
  expect_equal(got_p, ref_p, tolerance = 1e-13)
  expect_equal(got_s, ref_s, tolerance = 1e-13)
  expect_identical(so_pearson_corr_nan(x, y), got_p)
  expect_identical(so_spearman_corr_nan(x, y), got_s)
})

test_that("issue #23: adjust_pvalues_dd matches R p.adjust on BH/BY and tie blocks", {
  pvals <- c(0.0, 0.001, 0.005, 0.02, 0.02, 0.02, 0.15, 0.45, 0.8, 1.0)
  for (pair in list(c("bh", "BH"), c("by", "BY"), c("holm", "holm"), c("bonferroni", "bonferroni"))) {
    got <- so$stats$adjust_pvalues_dd(pvals, method = pair[1], alpha = 0.05)
    ref <- stats::p.adjust(pvals, method = pair[2])
    expect_equal(got$adjusted_pvalues, ref, tolerance = 1e-14)
    expect_identical(got$adjusted_pvalues[4], got$adjusted_pvalues[5])
    expect_identical(got$adjusted_pvalues[5], got$adjusted_pvalues[6])
    expect_identical(got$rejected[4], got$rejected[5])
    expect_identical(got$rejected[5], got$rejected[6])
  }
  expect_error(so$stats$adjust_pvalues_dd(pvals, method = "sidak"))
})
