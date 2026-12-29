SEXP savvy_rs_bayes_bfmi_per_chain__ffi(SEXP c_arg__energies);
SEXP savvy_rs_bayes_compare_models__ffi(SEXP c_arg__models, SEXP c_arg__method, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_bayes_ess_adjusted_bh_test_draws__ffi(SEXP c_arg__idata, SEXP c_arg__reference, SEXP c_arg__q, SEXP c_arg__max_r_hat, SEXP c_arg__min_ess, SEXP c_arg__param_names);
SEXP savvy_rs_bayes_ess_adjusted_bh_test_moments__ffi(SEXP c_arg__idata, SEXP c_arg__ref_names, SEXP c_arg__ref_means, SEXP c_arg__ref_sds, SEXP c_arg__ref_mean_mcse, SEXP c_arg__ref_second_moment_mcse, SEXP c_arg__q, SEXP c_arg__max_r_hat, SEXP c_arg__min_ess);
SEXP savvy_rs_bayes_ess_bulk__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_ess_tail__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_eti__ffi(SEXP c_arg__samples, SEXP c_arg__prob);
SEXP savvy_rs_bayes_factor__ffi(SEXP c_arg__log_z_1, SEXP c_arg__log_z_0);
SEXP savvy_rs_bayes_fit_hierarchical_normal__ffi(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__hdi_prob, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_rs_bayes_hdi__ffi(SEXP c_arg__samples, SEXP c_arg__prob);
SEXP savvy_rs_bayes_hierarchical_normal_model__ffi(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale);
SEXP savvy_rs_bayes_lm__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__beta_prior_sd, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__seed);
SEXP savvy_rs_bayes_logit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__beta_prior_sd, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__seed);
SEXP savvy_rs_bayes_loo_pit__ffi(SEXP c_arg__y, SEXP c_arg__y_rep, SEXP c_arg__log_lik, SEXP c_arg__discrete, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed);
SEXP savvy_rs_bayes_loo_pit_continuous__ffi(SEXP c_arg__y, SEXP c_arg__y_rep, SEXP c_arg__log_lik, SEXP c_arg__alpha);
SEXP savvy_rs_bayes_loo_pit_discrete__ffi(SEXP c_arg__y, SEXP c_arg__y_rep, SEXP c_arg__log_lik, SEXP c_arg__seed, SEXP c_arg__alpha);
SEXP savvy_rs_bayes_loo_pit_discrete_cdf__ffi(SEXP c_arg__cdf_lower, SEXP c_arg__cdf_upper, SEXP c_arg__log_lik, SEXP c_arg__seed, SEXP c_arg__alpha);
SEXP savvy_rs_bayes_mcse_mean__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_mcse_sd__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_psis_loo__ffi(SEXP c_arg__log_lik);
SEXP savvy_rs_bayes_psis_smooth_log_weights__ffi(SEXP c_arg__log_weights, SEXP c_arg__r_eff);
SEXP savvy_rs_bayes_rhat__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_savage_dickey_bf__ffi(SEXP c_arg__posterior_draws, SEXP c_arg__prior_density_at_null, SEXP c_arg__null_value);
SEXP savvy_rs_bayes_sbc_check__ffi(SEXP c_arg__prior_draws_list, SEXP c_arg__posterior_draws_list, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__n_post_draws);
SEXP savvy_rs_bayes_sbc_from_draws__ffi(SEXP c_arg__prior_draws, SEXP c_arg__posterior_draws, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__n_post_draws);
SEXP savvy_rs_bayes_sbc_from_ranks__ffi(SEXP c_arg__ranks, SEXP c_arg__max_rank, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__param_names);
SEXP savvy_rs_bayes_waic__ffi(SEXP c_arg__log_lik);
SEXP savvy_rs_causal_benchmark_confounder_from_stats__ffi(SEXP c_arg__estimate, SEXP c_arg__se, SEXP c_arg__df, SEXP c_arg__r2_dxj, SEXP c_arg__r2_yxj_d, SEXP c_arg__k_d, SEXP c_arg__k_y, SEXP c_arg__q, SEXP c_arg__level);
SEXP savvy_rs_causal_blp_test__ffi(SEXP c_arg__y_tilde, SEXP c_arg__t_tilde, SEXP c_arg__cate_hat, SEXP c_arg__level);
SEXP savvy_rs_causal_bootstrap_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_cinelli_hazlett_sensitivity__ffi(SEXP c_arg__estimate, SEXP c_arg__se, SEXP c_arg__df, SEXP c_arg__r2_dz, SEXP c_arg__r2_yz_dx, SEXP c_arg__q, SEXP c_arg__level);
SEXP savvy_rs_causal_covariate_balance_smd__ffi(SEXP c_arg__x, SEXP c_arg__treat, SEXP c_arg__weights);
SEXP savvy_rs_causal_crump_overlap_mask__ffi(SEXP c_arg__propensity, SEXP c_arg__trim_tol);
SEXP savvy_rs_causal_data_subset_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__subset_fraction, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_dml_sensitivity_bounds__ffi(SEXP c_arg__theta, SEXP c_arg__psi, SEXP c_arg__psi_a, SEXP c_arg__sigma2, SEXP c_arg__nu2, SEXP c_arg__psi_sigma2, SEXP c_arg__psi_nu2, SEXP c_arg__cf_y, SEXP c_arg__cf_d, SEXP c_arg__rho, SEXP c_arg__level, SEXP c_arg__null_hypothesis, SEXP c_arg__riesz_rep, SEXP c_arg__clusters);
SEXP savvy_rs_causal_dummy_outcome_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_e_value__ffi(SEXP c_arg__estimate, SEXP c_arg__scale, SEXP c_arg__ci_bound);
SEXP savvy_rs_causal_gates_test__ffi(SEXP c_arg__dr_scores, SEXP c_arg__cate_hat, SEXP c_arg__n_groups, SEXP c_arg__level);
SEXP savvy_rs_causal_multiplier_bootstrap__ffi(SEXP c_arg__estimates, SEXP c_arg__psi, SEXP c_arg__psi_a, SEXP c_arg__n_boot, SEXP c_arg__method, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_rs_causal_placebo_treatment_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_random_common_cause_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_uplift_qini_autoc__ffi(SEXP c_arg__dr_scores, SEXP c_arg__cate_hat, SEXP c_arg__level);
SEXP savvy_rs_dist_bijector_forward__ffi(SEXP c_arg__kind, SEXP c_arg__z, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__dim);
SEXP savvy_rs_dist_bijector_inverse__ffi(SEXP c_arg__kind, SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__dim);
SEXP savvy_rs_dist_chisq_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_chisq_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__log_p);
SEXP savvy_rs_dist_chisq_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_eval_continuous__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__x, SEXP c_arg__probs);
SEXP savvy_rs_dist_eval_discrete__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__k, SEXP c_arg__probs);
SEXP savvy_rs_dist_eval_multivariate__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__x);
SEXP savvy_rs_dist_f_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_f_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__log_p);
SEXP savvy_rs_dist_f_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_lkj_log_normalizer__ffi(SEXP c_arg__dim, SEXP c_arg__eta);
SEXP savvy_rs_dist_norm_cdf__ffi(SEXP c_arg__q, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_norm_pdf__ffi(SEXP c_arg__x, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__log_p);
SEXP savvy_rs_dist_norm_ppf__ffi(SEXP c_arg__p, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_sample_continuous__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_rs_dist_sample_discrete__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_rs_dist_sample_multivariate__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_rs_dist_t_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_t_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__log_p);
SEXP savvy_rs_dist_t_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_formula_bspline_basis__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__degree, SEXP c_arg__include_intercept);
SEXP savvy_rs_formula_contrast_matrix__ffi(SEXP c_arg__kind, SEXP c_arg__n_levels, SEXP c_arg__ref_level, SEXP c_arg__full_rank, SEXP c_arg__levels);
SEXP savvy_rs_formula_materialize__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__missing);
SEXP savvy_rs_formula_natural_spline_basis__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__include_intercept);
SEXP savvy_rs_formula_parse_multi__ffi(SEXP c_arg__formula);
SEXP savvy_rs_formula_poly_basis__ffi(SEXP c_arg__x, SEXP c_arg__degree, SEXP c_arg__raw);
SEXP savvy_rs_formula_referenced_vars__ffi(SEXP c_arg__formula, SEXP c_arg__is_multi);
SEXP savvy_rs_infer_ess_basic_matrix__ffi(SEXP c_arg__draws);
SEXP savvy_rs_infer_hac_mean_test__ffi(SEXP c_arg__x, SEXP c_arg__kernel, SEXP c_arg__small_sample_adjust, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto);
SEXP savvy_rs_linalg_banded_spd_trace_ainv_b__ffi(SEXP c_arg__a_lower_bands, SEXP c_arg__b_lower_bands);
SEXP savvy_rs_linalg_cholesky_inverse__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_cholesky_logdet__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_cholesky_solve__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_cholesky_with_jitter__ffi(SEXP c_arg__a, SEXP c_arg__scale_floor);
SEXP savvy_rs_linalg_col_piv_qr_ls__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_linalg_equilibrated_cholesky_solve__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__adaptive_jitter);
SEXP savvy_rs_linalg_equilibrated_lu_solve__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_factor_equilibrated_qr_mat__ffi(SEXP c_arg__a, SEXP c_arg__rel_tol_rows);
SEXP savvy_rs_linalg_gen_sym_eig__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_generalized_eigenvalues__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_gram_xtwx__ffi(SEXP c_arg__x, SEXP c_arg__w);
SEXP savvy_rs_linalg_gram_xtx__ffi(SEXP c_arg__x);
SEXP savvy_rs_linalg_hdfe_demean__ffi(SEXP c_arg__cols, SEXP c_arg__fe_groups, SEXP c_arg__drop_singletons, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__weights, SEXP c_arg__slopes);
SEXP savvy_rs_linalg_inv_sqrt_psd__ffi(SEXP c_arg__a, SEXP c_arg__rel_tol);
SEXP savvy_rs_linalg_khatri_rao__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_kronecker__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_low_rank_plus_diag_matvec__ffi(SEXP c_arg__alpha, SEXP c_arg__b, SEXP c_arg__diag, SEXP c_arg__v);
SEXP savvy_rs_linalg_low_rank_plus_diag_quad_form__ffi(SEXP c_arg__alpha, SEXP c_arg__b, SEXP c_arg__diag, SEXP c_arg__v);
SEXP savvy_rs_linalg_lu_det__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_lu_inverse__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_lu_solve__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_nearest_psd__ffi(SEXP c_arg__a, SEXP c_arg__min_eig);
SEXP savvy_rs_linalg_psd_pinv__ffi(SEXP c_arg__a, SEXP c_arg__rel_tol);
SEXP savvy_rs_linalg_real_eigenvalues__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_shrink_off_diagonal__ffi(SEXP c_arg__mat, SEXP c_arg__shrinkage);
SEXP savvy_rs_linalg_solve_banded_spd__ffi(SEXP c_arg__lower_bands, SEXP c_arg__b);
SEXP savvy_rs_linalg_solve_discrete_lyapunov__ffi(SEXP c_arg__a, SEXP c_arg__q);
SEXP savvy_rs_linalg_solve_discrete_sylvester__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__c);
SEXP savvy_rs_linalg_solve_symmetric_toeplitz__ffi(SEXP c_arg__first_col, SEXP c_arg__rhs);
SEXP savvy_rs_linalg_sparse_csc_solve_spd_cg__ffi(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__col_ptr, SEXP c_arg__row_idx, SEXP c_arg__values, SEXP c_arg__b, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_linalg_sparse_csc_solve_spd_cholesky__ffi(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__col_ptr, SEXP c_arg__row_idx, SEXP c_arg__values, SEXP c_arg__b);
SEXP savvy_rs_linalg_sparse_csc_spmv__ffi(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__col_ptr, SEXP c_arg__row_idx, SEXP c_arg__values, SEXP c_arg__x);
SEXP savvy_rs_linalg_sparse_spd_trace_ainv_b__ffi(SEXP c_arg__n, SEXP c_arg__a_col_ptr, SEXP c_arg__a_row_idx, SEXP c_arg__a_values, SEXP c_arg__b_col_ptr, SEXP c_arg__b_row_idx, SEXP c_arg__b_values);
SEXP savvy_rs_linalg_svd__ffi(SEXP c_arg__x);
SEXP savvy_rs_linalg_svd_cond__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_svd_pinv__ffi(SEXP c_arg__x, SEXP c_arg__tol);
SEXP savvy_rs_linalg_svd_rank__ffi(SEXP c_arg__a, SEXP c_arg__tol);
SEXP savvy_rs_linalg_svd_solve_ls__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__tol);
SEXP savvy_rs_linalg_sym_eig__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_sym_eig_participation_ratio__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_sym_eig_sqrt_psd__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_symmetric_inverse_or_pinv__ffi(SEXP c_arg__a);
SEXP savvy_rs_linalg_woodbury_update__ffi(SEXP c_arg__a_inv, SEXP c_arg__u, SEXP c_arg__c_inv, SEXP c_arg__v);
SEXP savvy_rs_multivar_box_m__ffi(SEXP c_arg__groups_list);
SEXP savvy_rs_multivar_ewma_cov__ffi(SEXP c_arg__x, SEXP c_arg__half_life, SEXP c_arg__diag_shrinkage);
SEXP savvy_rs_multivar_fast_ica__ffi(SEXP c_arg__x, SEXP c_arg__algorithm, SEXP c_arg__fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_components);
SEXP savvy_rs_multivar_graphical_lasso__ffi(SEXP c_arg__sample_cov, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_multivar_henze_zirkler_test__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_hill_estimator__ffi(SEXP c_arg__data, SEXP c_arg__k);
SEXP savvy_rs_multivar_hotelling_t2_1samp__ffi(SEXP c_arg__x, SEXP c_arg__mu0);
SEXP savvy_rs_multivar_hotelling_t2_2samp__ffi(SEXP c_arg__x1, SEXP c_arg__x2);
SEXP savvy_rs_multivar_ledoit_wolf__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_ledoit_wolf_low_rank__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_multivar_ledoit_wolf_pairwise_nan__ffi(SEXP c_arg__x, SEXP c_arg__min_periods, SEXP c_arg__ddof, SEXP c_arg__low_overlap);
SEXP savvy_rs_multivar_ledoit_wolf_with_ddof__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_multivar_manova__ffi(SEXP c_arg__y, SEXP c_arg__groups);
SEXP savvy_rs_multivar_mardia_test__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_mean_residual_life__ffi(SEXP c_arg__data, SEXP c_arg__thresholds, SEXP c_arg__level);
SEXP savvy_rs_multivar_oas_cov__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_pickands_estimator__ffi(SEXP c_arg__data, SEXP c_arg__k);
SEXP savvy_rs_multivar_pseudo_observations__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_sample_cov_low_rank__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_multivar_sem__ffi(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__estimator, SEXP c_arg__se, SEXP c_arg__std_lv);
SEXP savvy_rs_na_validate_integer__ffi(SEXP c_arg__x, SEXP c_arg__missing);
SEXP savvy_rs_na_validate_logical__ffi(SEXP c_arg__x, SEXP c_arg__missing);
SEXP savvy_rs_na_validate_real__ffi(SEXP c_arg__x, SEXP c_arg__missing);
SEXP savvy_rs_optim_bfgs__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__grad);
SEXP savvy_rs_optim_brent_min__ffi(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_optim_brent_root__ffi(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_optim_compute_lambda_max__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__standardize, SEXP c_arg__fit_intercept, SEXP c_arg__weights);
SEXP savvy_rs_optim_elastic_net_cd__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__weights);
SEXP savvy_rs_optim_elastic_net_gram_cd__ffi(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__x_mean, SEXP c_arg__y_mean, SEXP c_arg__warm_start, SEXP c_arg__penalty_factors);
SEXP savvy_rs_optim_elastic_net_gram_path__ffi(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambdas, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__x_mean, SEXP c_arg__y_mean, SEXP c_arg__penalty_factors);
SEXP savvy_rs_optim_elastic_net_path__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambdas, SEXP c_arg__alpha, SEXP c_arg__standardize, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__weights, SEXP c_arg__penalty_factors);
SEXP savvy_rs_optim_fista__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__prox, SEXP c_arg__step_size, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__adaptive_restart, SEXP c_arg__grad);
SEXP savvy_rs_optim_golden_section_min__ffi(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_optim_lbfgs__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__memory, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__grad);
SEXP savvy_rs_optim_lbfgs_b__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__grad, SEXP c_arg__lower, SEXP c_arg__upper);
SEXP savvy_rs_optim_levenberg_marquardt__ffi(SEXP c_arg__par, SEXP c_arg__residuals, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__initial_damping, SEXP c_arg__jacobian);
SEXP savvy_rs_optim_nelder_mead__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__f_tol, SEXP c_arg__x_tol, SEXP c_arg__adaptive, SEXP c_arg__max_iter);
SEXP savvy_rs_optim_nn_gram_ridge_active_set__ffi(SEXP c_arg__g_psd, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambda, SEXP c_arg__tol, SEXP c_arg__init_coef);
SEXP savvy_rs_optim_nnls__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_optim_powell__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__f_tol, SEXP c_arg__x_tol, SEXP c_arg__line_tol);
SEXP savvy_rs_optim_project_box_simplex__ffi(SEXP c_arg__v, SEXP c_arg__lb, SEXP c_arg__ub, SEXP c_arg__target_sum);
SEXP savvy_rs_optim_project_simplex__ffi(SEXP c_arg__v, SEXP c_arg__radius);
SEXP savvy_rs_optim_solve_log_barrier_qp__ffi(SEXP c_arg__q, SEXP c_arg__b, SEXP c_arg__tol, SEXP c_arg__max_newton_iter, SEXP c_arg__max_ccd_iter);
SEXP savvy_rs_optim_solve_lp__ffi(SEXP c_arg__c_vec, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_optim_solve_qp__ffi(SEXP c_arg__h_mat, SEXP c_arg__c_vec, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__g_mat, SEXP c_arg__h_vec);
SEXP savvy_rs_optim_solve_quantile_lp__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__tau, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_optim_solve_woodbury_admm_qp__ffi(SEXP c_arg__diag_q, SEXP c_arg__c, SEXP c_arg__gamma, SEXP c_arg__alpha_relax, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__adaptive_rho, SEXP c_arg__low_rank_b, SEXP c_arg__l1_weight, SEXP c_arg__l1_center, SEXP c_arg__lb, SEXP c_arg__ub, SEXP c_arg__a_mat, SEXP c_arg__a_lo, SEXP c_arg__a_hi, SEXP c_arg__rho, SEXP c_arg__warm_start);
SEXP savvy_rs_optim_trust_region_ncg__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__initial_radius, SEXP c_arg__max_radius, SEXP c_arg__eta, SEXP c_arg__grad, SEXP c_arg__hvp, SEXP c_arg__cg_max_iter);
SEXP savvy_rs_panel_augmented_synth__ffi(SEXP c_arg__y_panel, SEXP c_arg__treated_unit, SEXP c_arg__treat_time, SEXP c_arg__scm_ridge, SEXP c_arg__ipm_tol, SEXP c_arg__lambda);
SEXP savvy_rs_panel_between__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__entity_ids, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_rs_panel_borusyak_imputation__ffi(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level);
SEXP savvy_rs_panel_dynamic_gmm__ffi(SEXP c_arg__y, SEXP c_arg__entity_ids, SEXP c_arg__time_ids, SEXP c_arg__method, SEXP c_arg__lags_y, SEXP c_arg__two_step, SEXP c_arg__windmeijer, SEXP c_arg__collapse, SEXP c_arg__level, SEXP c_arg__x_exog, SEXP c_arg__max_iv_lags, SEXP c_arg__exog_names);
SEXP savvy_rs_panel_event_study__ffi(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__ref_period, SEXP c_arg__cluster_by_unit, SEXP c_arg__level, SEXP c_arg__min_event, SEXP c_arg__max_event);
SEXP savvy_rs_panel_fama_macbeth__ffi(SEXP c_arg__returns, SEXP c_arg__factors, SEXP c_arg__se_method, SEXP c_arg__include_intercept, SEXP c_arg__level, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__factor_names);
SEXP savvy_rs_panel_first_difference__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__entity_ids, SEXP c_arg__time_ids, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__require_consecutive, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__lags);
SEXP savvy_rs_panel_hausman_test__ffi(SEXP c_arg__fe_beta, SEXP c_arg__fe_vcov, SEXP c_arg__re_beta, SEXP c_arg__re_vcov);
SEXP savvy_rs_panel_honest_did__ffi(SEXP c_arg__beta_hat, SEXP c_arg__vcov, SEXP c_arg__n_pre, SEXP c_arg__l_vec, SEXP c_arg__method, SEXP c_arg__m_bar, SEXP c_arg__m, SEXP c_arg__level);
SEXP savvy_rs_panel_iv_c_statistic__ffi(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__suspect_indices, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__level, SEXP c_arg__x_exog, SEXP c_arg__fe_groups, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights);
SEXP savvy_rs_panel_iv_endogeneity_c_statistic__ffi(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__level, SEXP c_arg__x_exog, SEXP c_arg__tested_endog_indices, SEXP c_arg__fe_groups, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights);
SEXP savvy_rs_panel_pesaran_cd_test__ffi(SEXP c_arg__residuals, SEXP c_arg__entity_ids, SEXP c_arg__time_ids);
SEXP savvy_rs_panel_pooled_ols__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_rs_panel_random_effects__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__entity_ids, SEXP c_arg__method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_rs_panel_rdd_density_test__ffi(SEXP c_arg__running_var, SEXP c_arg__cutoff);
SEXP savvy_rs_panel_ritest_feols__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__null_value, SEXP c_arg__n_reps, SEXP c_arg__seed, SEXP c_arg__scheme, SEXP c_arg__stat_kind, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__store_draws, SEXP c_arg__fe_groups, SEXP c_arg__strata, SEXP c_arg__perm_clusters, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_rs_panel_ritest_ols__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__null_value, SEXP c_arg__n_reps, SEXP c_arg__seed, SEXP c_arg__scheme, SEXP c_arg__stat_kind, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__store_draws, SEXP c_arg__strata, SEXP c_arg__perm_clusters, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_rs_panel_sun_abraham__ffi(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__ref_period, SEXP c_arg__cluster_by_unit, SEXP c_arg__level);
SEXP savvy_rs_panel_sur__ffi(SEXP c_arg__equations, SEXP c_arg__iterated, SEXP c_arg__debiased_sigma, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level);
SEXP savvy_rs_panel_synthetic_did__ffi(SEXP c_arg__y_panel, SEXP c_arg__treated_units, SEXP c_arg__treat_time, SEXP c_arg__se_method, SEXP c_arg__n_reps, SEXP c_arg__seed, SEXP c_arg__level, SEXP c_arg__ipm_tol, SEXP c_arg__zeta_unit, SEXP c_arg__zeta_time);
SEXP savvy_rs_panel_three_sls__ffi(SEXP c_arg__equations, SEXP c_arg__instruments, SEXP c_arg__iterated, SEXP c_arg__debiased_sigma, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level);
SEXP savvy_rs_post_datagrid__ffi(SEXP c_arg__data, SEXP c_arg__mode, SEXP c_arg__missing, SEXP c_arg__return_weights, SEXP c_arg__overrides, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__categorical_columns);
SEXP savvy_rs_reg_anova_lm_nested__ffi(SEXP c_arg__x_models, SEXP c_arg__y);
SEXP savvy_rs_reg_breusch_godfrey_test__ffi(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__nlags);
SEXP savvy_rs_reg_breusch_pagan_test__ffi(SEXP c_arg__x, SEXP c_arg__resid);
SEXP savvy_rs_reg_chow_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__split_idx);
SEXP savvy_rs_reg_compute_cr2_vcov__ffi(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__clusters, SEXP c_arg__weights);
SEXP savvy_rs_reg_compute_sandwich_vcov__ffi(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__weights, SEXP c_arg__small_sample_correction);
SEXP savvy_rs_reg_compute_sandwich_vcov_from_scores__ffi(SEXP c_arg__bread, SEXP c_arg__scores, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__df_resid, SEXP c_arg__hat_diag, SEXP c_arg__sigma2, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__weights, SEXP c_arg__small_sample_correction);
SEXP savvy_rs_reg_delta_method__ffi(SEXP c_arg__params, SEXP c_arg__vcov, SEXP c_arg__g_vals, SEXP c_arg__jac_mat, SEXP c_arg__alpha);
SEXP savvy_rs_reg_durbin_watson__ffi(SEXP c_arg__resid);
SEXP savvy_rs_reg_fit_beta_reg__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__link, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_debiased_lasso__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__alpha, SEXP c_arg__lambda_init, SEXP c_arg__lambda_nodewise, SEXP c_arg__col_names);
SEXP savvy_rs_reg_fit_elastic_net_cv__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__lambdas);
SEXP savvy_rs_reg_fit_gam__ffi(SEXP c_arg__x_smooths, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__link, SEXP c_arg__lambdas, SEXP c_arg__x_new, SEXP c_arg__link_power);
SEXP savvy_rs_reg_fit_gee__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__family, SEXP c_arg__corr_kind, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__link, SEXP c_arg__col_names, SEXP c_arg__x_new, SEXP c_arg__link_power);
SEXP savvy_rs_reg_fit_glmm__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__family, SEXP c_arg__n_agq, SEXP c_arg__col_names);
SEXP savvy_rs_reg_fit_gls__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__pred_alpha, SEXP c_arg__col_names, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__x_new, SEXP c_arg__small_sample_correction);
SEXP savvy_rs_reg_fit_glsar__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__rho_order, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_reg_fit_heckman__ffi(SEXP c_arg__x_outcome, SEXP c_arg__z_select, SEXP c_arg__y_outcome, SEXP c_arg__selected, SEXP c_arg__col_names);
SEXP savvy_rs_reg_fit_hurdle__ffi(SEXP c_arg__x_count, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__ridge, SEXP c_arg__x_zero, SEXP c_arg__x_new, SEXP c_arg__x_zero_new);
SEXP savvy_rs_reg_fit_kernel_reg__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__kernel, SEXP c_arg__x_eval, SEXP c_arg__bandwidth);
SEXP savvy_rs_reg_fit_lmm__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__groups, SEXP c_arg__reml, SEXP c_arg__col_names);
SEXP savvy_rs_reg_fit_logit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__compute_ame, SEXP c_arg__compute_mem, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_mm__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__seed, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_mnlogit__ffi(SEXP c_arg__x, SEXP c_arg__y_classes, SEXP c_arg__ridge, SEXP c_arg__n_classes, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_negbin__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_ordered__ffi(SEXP c_arg__x, SEXP c_arg__y_levels, SEXP c_arg__link, SEXP c_arg__ridge, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_penalized_logit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lam, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_probit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__compute_ame, SEXP c_arg__compute_mem, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_quantreg__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__tau, SEXP c_arg__se_method, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_quantreg_multi__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__taus, SEXP c_arg__se_method, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_recursive_ls__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_reg_fit_restricted_ls__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__r_mat, SEXP c_arg__q_vec);
SEXP savvy_rs_reg_fit_ridge_cv__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__criterion, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__lambdas);
SEXP savvy_rs_reg_fit_rlm__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__norm, SEXP c_arg__cov_type, SEXP c_arg__scale_estimator, SEXP c_arg__update_scale, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__tuning, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_rolling_ols__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__window, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__min_n_obs);
SEXP savvy_rs_reg_fit_smoothing_spline__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lam, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_tobit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__lower_bound, SEXP c_arg__upper_bound, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_wls__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__missing, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__pred_alpha, SEXP c_arg__col_names, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__x_new, SEXP c_arg__small_sample_correction);
SEXP savvy_rs_reg_fit_zero_inflated__ffi(SEXP c_arg__x_count, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__ridge, SEXP c_arg__x_inflate, SEXP c_arg__x_new, SEXP c_arg__x_inflate_new);
SEXP savvy_rs_reg_goldfeld_quandt_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__split_frac);
SEXP savvy_rs_reg_likelihood_ratio_test__ffi(SEXP c_arg__ll_full, SEXP c_arg__ll_restricted, SEXP c_arg__df_diff);
SEXP savvy_rs_reg_lowess__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__frac, SEXP c_arg__iters, SEXP c_arg__degree);
SEXP savvy_rs_reg_ols_influence_diagnostics__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights);
SEXP savvy_rs_reg_ramsey_reset_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_power);
SEXP savvy_rs_reg_solve_ridge_gram__ffi(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lam, SEXP c_arg__non_negative, SEXP c_arg__x_mean, SEXP c_arg__y_mean);
SEXP savvy_rs_reg_solve_ridge_gram_path__ffi(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambdas, SEXP c_arg__non_negative, SEXP c_arg__x_mean, SEXP c_arg__y_mean);
SEXP savvy_rs_reg_theil_sen_1d__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha);
SEXP savvy_rs_reg_white_test__ffi(SEXP c_arg__x, SEXP c_arg__resid);
SEXP savvy_rs_reg_wild_cluster_bootstrap__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__clusters, SEXP c_arg__coef_idx, SEXP c_arg__null_val, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__weight, SEXP c_arg__small_sample_correction);
SEXP savvy_rs_so_info__ffi(void);
SEXP savvy_rs_so_ingest_table_summary__ffi(SEXP c_arg__data, SEXP c_arg__missing);
SEXP savvy_rs_so_version__ffi(void);
SEXP savvy_rs_special_autocovariance_fft__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_i0__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_i0e__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_i1__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_i1e__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_iv__ffi(SEXP c_arg__nu, SEXP c_arg__x);
SEXP savvy_rs_special_bessel_ive__ffi(SEXP c_arg__nu, SEXP c_arg__x);
SEXP savvy_rs_special_bessel_j0__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_j1__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_jn__ffi(SEXP c_arg__n, SEXP c_arg__x);
SEXP savvy_rs_special_bessel_k0__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_k0e__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_k1__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_k1e__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_kv__ffi(SEXP c_arg__nu, SEXP c_arg__x);
SEXP savvy_rs_special_bessel_kve__ffi(SEXP c_arg__nu, SEXP c_arg__x);
SEXP savvy_rs_special_bessel_y0__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_y1__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_bessel_yn__ffi(SEXP c_arg__n, SEXP c_arg__x);
SEXP savvy_rs_special_beta__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_special_betainc__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__x);
SEXP savvy_rs_special_betaincc__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__x);
SEXP savvy_rs_special_betainccinv__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__q);
SEXP savvy_rs_special_betaincinv__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__p);
SEXP savvy_rs_special_boxcox__ffi(SEXP c_arg__x, SEXP c_arg__lmbda);
SEXP savvy_rs_special_boxcox1p__ffi(SEXP c_arg__x, SEXP c_arg__lmbda);
SEXP savvy_rs_special_digamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_erf__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_erfc__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_erfcinv__ffi(SEXP c_arg__y);
SEXP savvy_rs_special_erfcx__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_erfinv__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_exp1__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_expi__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_expit__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_fft__ffi(SEXP c_arg__re, SEXP c_arg__im);
SEXP savvy_rs_special_gamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_gammainc__ffi(SEXP c_arg__a, SEXP c_arg__x);
SEXP savvy_rs_special_gammaincc__ffi(SEXP c_arg__a, SEXP c_arg__x);
SEXP savvy_rs_special_gammainccinv__ffi(SEXP c_arg__a, SEXP c_arg__q);
SEXP savvy_rs_special_gammaincinv__ffi(SEXP c_arg__a, SEXP c_arg__p);
SEXP savvy_rs_special_gauss_hermite_nodes_weights__ffi(SEXP c_arg__n);
SEXP savvy_rs_special_gauss_legendre_nodes_weights__ffi(SEXP c_arg__n);
SEXP savvy_rs_special_hurwitz_zeta__ffi(SEXP c_arg__s, SEXP c_arg__q);
SEXP savvy_rs_special_hyp1f1__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__z);
SEXP savvy_rs_special_hyp2f1__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__c, SEXP c_arg__z);
SEXP savvy_rs_special_ifft__ffi(SEXP c_arg__re, SEXP c_arg__im);
SEXP savvy_rs_special_lambert_w0__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_lambert_wm1__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_lbeta__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_special_lgamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_lgamma_sign__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_ln_binomial__ffi(SEXP c_arg__n, SEXP c_arg__k);
SEXP savvy_rs_special_ln_factorial__ffi(SEXP c_arg__n);
SEXP savvy_rs_special_log1mexp__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_log_ndtr__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_log_norm_sf__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_logaddexp__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_special_logit__ffi(SEXP c_arg__p);
SEXP savvy_rs_special_logsubexp__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_special_logsumexp__ffi(SEXP c_arg__values);
SEXP savvy_rs_special_ncf_cdf__ffi(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__nc);
SEXP savvy_rs_special_ncf_log_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__nc);
SEXP savvy_rs_special_ncf_sf__ffi(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__nc);
SEXP savvy_rs_special_nchisq_cdf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__nc);
SEXP savvy_rs_special_nchisq_sf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__nc);
SEXP savvy_rs_special_nct_cdf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__nc);
SEXP savvy_rs_special_ndtr__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_ndtri__ffi(SEXP c_arg__p);
SEXP savvy_rs_special_ndtri_exp__ffi(SEXP c_arg__y);
SEXP savvy_rs_special_norm_isf__ffi(SEXP c_arg__q);
SEXP savvy_rs_special_norm_pdf__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_norm_sf__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_owens_t__ffi(SEXP c_arg__h, SEXP c_arg__a);
SEXP savvy_rs_special_polygamma__ffi(SEXP c_arg__n, SEXP c_arg__x);
SEXP savvy_rs_special_quad_adaptive__ffi(SEXP c_arg__func, SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_subdivisions);
SEXP savvy_rs_special_rfft__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_softplus__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_spence__ffi(SEXP c_arg__z);
SEXP savvy_rs_special_student_t_cdf__ffi(SEXP c_arg__t, SEXP c_arg__df);
SEXP savvy_rs_special_trigamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_wright_omega__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_xlog1py__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_special_xlogy__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_special_zeta__ffi(SEXP c_arg__s);
SEXP savvy_rs_stats_adaptive_prediction_sets__ffi(SEXP c_arg__cal_probs, SEXP c_arg__cal_labels, SEXP c_arg__test_probs, SEXP c_arg__alpha, SEXP c_arg__randomized, SEXP c_arg__seed);
SEXP savvy_rs_stats_adjust_pvalues__ffi(SEXP c_arg__pvalues, SEXP c_arg__alpha, SEXP c_arg__method, SEXP c_arg__lambda);
SEXP savvy_rs_stats_anderson_darling_normal__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_anderson_darling_test__ffi(SEXP c_arg__x, SEXP c_arg__dist);
SEXP savvy_rs_stats_anderson_ksamp__ffi(SEXP c_arg__groups, SEXP c_arg__midrank);
SEXP savvy_rs_stats_anova_oneway__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_ansari_bradley_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_bartlett_test__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_binomial_test__ffi(SEXP c_arg__k, SEXP c_arg__n, SEXP c_arg__p0, SEXP c_arg__alternative);
SEXP savvy_rs_stats_bootstrap_ci__ffi(SEXP c_arg__data, SEXP c_arg__statistic, SEXP c_arg__n_boot, SEXP c_arg__confidence_level, SEXP c_arg__method, SEXP c_arg__seed, SEXP c_arg__trim);
SEXP savvy_rs_stats_boxcox_llf__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_stats_boxcox_transform__ffi(SEXP c_arg__x, SEXP c_arg__lambda, SEXP c_arg__alpha);
SEXP savvy_rs_stats_brunner_munzel__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_bws_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative, SEXP c_arg__seed, SEXP c_arg__n_resamples);
SEXP savvy_rs_stats_chatterjee_xi__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_chi2_contingency__ffi(SEXP c_arg__table, SEXP c_arg__correction);
SEXP savvy_rs_stats_chi2_gof__ffi(SEXP c_arg__observed, SEXP c_arg__ddof, SEXP c_arg__expected);
SEXP savvy_rs_stats_cochran_q__ffi(SEXP c_arg__binary_matrix);
SEXP savvy_rs_stats_cohens_kappa__ffi(SEXP c_arg__table, SEXP c_arg__weights);
SEXP savvy_rs_stats_corr_matrix__ffi(SEXP c_arg__data);
SEXP savvy_rs_stats_cov_matrix__ffi(SEXP c_arg__data, SEXP c_arg__ddof);
SEXP savvy_rs_stats_covariance__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ddof);
SEXP savvy_rs_stats_cqr_intervals__ffi(SEXP c_arg__cal_y, SEXP c_arg__cal_q_lo, SEXP c_arg__cal_q_hi, SEXP c_arg__test_q_lo, SEXP c_arg__test_q_hi, SEXP c_arg__alpha);
SEXP savvy_rs_stats_cramer_von_mises_1samp__ffi(SEXP c_arg__x, SEXP c_arg__cdf_values);
SEXP savvy_rs_stats_cramer_von_mises_2samp__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_cupac_lin_ab_test__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__covariates, SEXP c_arg__alpha);
SEXP savvy_rs_stats_cuped_ab_test__ffi(SEXP c_arg__y_ctrl, SEXP c_arg__x_ctrl, SEXP c_arg__y_trt, SEXP c_arg__x_trt, SEXP c_arg__alpha);
SEXP savvy_rs_stats_dagostino_pearson__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_describe__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_differential_entropy__ffi(SEXP c_arg__x, SEXP c_arg__method, SEXP c_arg__window_length, SEXP c_arg__base);
SEXP savvy_rs_stats_distance_correlation__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_distance_correlation_u__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_dunnett_test__ffi(SEXP c_arg__treatments, SEXP c_arg__control, SEXP c_arg__alternative);
SEXP savvy_rs_stats_ecdf__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_epps_singleton_2samp__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__t);
SEXP savvy_rs_stats_f_test_var__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_fisher_exact_2x2__ffi(SEXP c_arg__table, SEXP c_arg__alternative);
SEXP savvy_rs_stats_fleiss_kappa__ffi(SEXP c_arg__ratings);
SEXP savvy_rs_stats_fligner_killeen_test__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_friedman_test__ffi(SEXP c_arg__blocks);
SEXP savvy_rs_stats_games_howell__ffi(SEXP c_arg__groups, SEXP c_arg__alpha);
SEXP savvy_rs_stats_group_sequential_bounds__ffi(SEXP c_arg__info_fracs, SEXP c_arg__alpha, SEXP c_arg__spending);
SEXP savvy_rs_stats_hsic__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma_x, SEXP c_arg__sigma_y);
SEXP savvy_rs_stats_huber_location__ffi(SEXP c_arg__x, SEXP c_arg__c, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_stats_iqr__ffi(SEXP c_arg__x, SEXP c_arg__method);
SEXP savvy_rs_stats_jackknife__ffi(SEXP c_arg__data, SEXP c_arg__statistic, SEXP c_arg__trim);
SEXP savvy_rs_stats_jackknife_plus_intervals__ffi(SEXP c_arg__loo_residuals, SEXP c_arg__loo_test_preds, SEXP c_arg__alpha);
SEXP savvy_rs_stats_jarque_bera__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_kendall_tau__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__variant, SEXP c_arg__alternative);
SEXP savvy_rs_stats_kruskal_wallis__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_ks_1samp__ffi(SEXP c_arg__x, SEXP c_arg__cdf_values, SEXP c_arg__alternative);
SEXP savvy_rs_stats_ks_test_two_sample__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_kurtosis__ffi(SEXP c_arg__x, SEXP c_arg__fisher, SEXP c_arg__bias);
SEXP savvy_rs_stats_levene_test__ffi(SEXP c_arg__groups, SEXP c_arg__center, SEXP c_arg__trim_prop);
SEXP savvy_rs_stats_lilliefors_test__ffi(SEXP c_arg__x, SEXP c_arg__dist);
SEXP savvy_rs_stats_mad__ffi(SEXP c_arg__x, SEXP c_arg__scale_to_normal);
SEXP savvy_rs_stats_mann_whitney_u__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative, SEXP c_arg__continuity);
SEXP savvy_rs_stats_mcnemar_test__ffi(SEXP c_arg__table, SEXP c_arg__exact, SEXP c_arg__continuity);
SEXP savvy_rs_stats_mean__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_mean_abs_dev__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_median__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_meta_analysis__ffi(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__method, SEXP c_arg__alpha);
SEXP savvy_rs_stats_mood_median_test__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_mood_scale_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_msprt_normal__ffi(SEXP c_arg__diff_mean, SEXP c_arg__diff_var, SEXP c_arg__n, SEXP c_arg__tau_sq, SEXP c_arg__alpha);
SEXP savvy_rs_stats_msprt_stream__ffi(SEXP c_arg__diffs, SEXP c_arg__sigma_sq, SEXP c_arg__tau_sq, SEXP c_arg__alpha);
SEXP savvy_rs_stats_odds_ratio_2x2__ffi(SEXP c_arg__table, SEXP c_arg__alpha);
SEXP savvy_rs_stats_ols_1d__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_partial_correlation__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__controls, SEXP c_arg__alternative);
SEXP savvy_rs_stats_pearson_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_permutation_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__alternative, SEXP c_arg__n_perm, SEXP c_arg__seed);
SEXP savvy_rs_stats_power_two_proportions__ffi(SEXP c_arg__n_per_group, SEXP c_arg__p1, SEXP c_arg__p2, SEXP c_arg__alpha, SEXP c_arg__alternative);
SEXP savvy_rs_stats_power_two_sample_mean__ffi(SEXP c_arg__n_per_group, SEXP c_arg__delta, SEXP c_arg__sigma, SEXP c_arg__alpha, SEXP c_arg__alternative);
SEXP savvy_rs_stats_proportion_confint__ffi(SEXP c_arg__count, SEXP c_arg__nobs, SEXP c_arg__alpha, SEXP c_arg__method);
SEXP savvy_rs_stats_proportions_ztest__ffi(SEXP c_arg__count, SEXP c_arg__nobs, SEXP c_arg__alternative, SEXP c_arg__value);
SEXP savvy_rs_stats_qn_scale__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_quantile__ffi(SEXP c_arg__x, SEXP c_arg__q, SEXP c_arg__method);
SEXP savvy_rs_stats_quantile_sorted__ffi(SEXP c_arg__sorted, SEXP c_arg__q, SEXP c_arg__method);
SEXP savvy_rs_stats_quantiles__ffi(SEXP c_arg__x, SEXP c_arg__qs, SEXP c_arg__method);
SEXP savvy_rs_stats_r2_oos__ffi(SEXP c_arg__y_true, SEXP c_arg__y_pred, SEXP c_arg__zero_benchmark);
SEXP savvy_rs_stats_rank_data__ffi(SEXP c_arg__x, SEXP c_arg__method);
SEXP savvy_rs_stats_rank_gauss__ffi(SEXP c_arg__x, SEXP c_arg__method);
SEXP savvy_rs_stats_ratio_metric_ab_test__ffi(SEXP c_arg__num_ctrl, SEXP c_arg__den_ctrl, SEXP c_arg__num_trt, SEXP c_arg__den_trt, SEXP c_arg__alpha);
SEXP savvy_rs_stats_relative_risk_2x2__ffi(SEXP c_arg__exposed_cases, SEXP c_arg__exposed_total, SEXP c_arg__control_cases, SEXP c_arg__control_total, SEXP c_arg__alpha);
SEXP savvy_rs_stats_romano_wolf_stepdown__ffi(SEXP c_arg__t_obs, SEXP c_arg__t_boot);
SEXP savvy_rs_stats_runs_test__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_sample_size_log_rank__ffi(SEXP c_arg__hazard_ratio, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__allocation_ratio, SEXP c_arg__event_prob);
SEXP savvy_rs_stats_sample_size_two_proportions__ffi(SEXP c_arg__p1, SEXP c_arg__p2, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative);
SEXP savvy_rs_stats_sample_size_two_sample_mean__ffi(SEXP c_arg__delta, SEXP c_arg__sigma, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative);
SEXP savvy_rs_stats_shannon_entropy__ffi(SEXP c_arg__pk, SEXP c_arg__qk, SEXP c_arg__base);
SEXP savvy_rs_stats_shapiro_wilk__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_sign_test__ffi(SEXP c_arg__x, SEXP c_arg__median0, SEXP c_arg__alternative);
SEXP savvy_rs_stats_skewness__ffi(SEXP c_arg__x, SEXP c_arg__bias);
SEXP savvy_rs_stats_sn_scale__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_somers_d__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_spearman_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_split_conformal_regression__ffi(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__test_pred, SEXP c_arg__alpha);
SEXP savvy_rs_stats_statistical_power__ffi(SEXP c_arg__effect, SEXP c_arg__se, SEXP c_arg__alpha);
SEXP savvy_rs_stats_std_dev__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_stats_studentized_range_sf__ffi(SEXP c_arg__q, SEXP c_arg__k, SEXP c_arg__df);
SEXP savvy_rs_stats_t_test_one_sample__ffi(SEXP c_arg__x, SEXP c_arg__mu, SEXP c_arg__alternative);
SEXP savvy_rs_stats_t_test_paired__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_t_test_two_sample__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__var_equal, SEXP c_arg__alternative);
SEXP savvy_rs_stats_tost_ind__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__equal_var);
SEXP savvy_rs_stats_trimmed_mean__ffi(SEXP c_arg__x, SEXP c_arg__proportion_to_cut);
SEXP savvy_rs_stats_tukey_hsd__ffi(SEXP c_arg__groups, SEXP c_arg__alpha);
SEXP savvy_rs_stats_variance__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_stats_weighted_cov_corr__ffi(SEXP c_arg__x, SEXP c_arg__ddof, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_rs_stats_weighted_mean__ffi(SEXP c_arg__x, SEXP c_arg__weights);
SEXP savvy_rs_stats_weighted_summary__ffi(SEXP c_arg__x, SEXP c_arg__ddof, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_rs_stats_weighted_variance__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__reliability_weights);
SEXP savvy_rs_stats_weighted_zscore__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__reliability_weights);
SEXP savvy_rs_stats_welch_anova__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_wilcoxon_signed_rank__ffi(SEXP c_arg__x, SEXP c_arg__alternative, SEXP c_arg__zero_method, SEXP c_arg__continuity, SEXP c_arg__y);
SEXP savvy_rs_stats_winsorize__ffi(SEXP c_arg__x, SEXP c_arg__lower_prop, SEXP c_arg__upper_prop);
SEXP savvy_rs_stats_winsorize_bounds__ffi(SEXP c_arg__x, SEXP c_arg__lower_q, SEXP c_arg__upper_q, SEXP c_arg__method);
SEXP savvy_rs_stats_wls_1d__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights);
SEXP savvy_rs_stats_yeojohnson_llf__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_stats_yeojohnson_transform__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_stats_z_test_1samp__ffi(SEXP c_arg__x, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__alternative);
SEXP savvy_rs_stats_z_test_2samp__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma_x, SEXP c_arg__sigma_y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_zscore__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_survival_concordance_index__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__predicted_scores);
SEXP savvy_rs_survival_integrated_brier_score__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__survival_probs, SEXP c_arg__times);
SEXP savvy_rs_survival_ipcw_brier_score__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__survival_probs, SEXP c_arg__time);
SEXP savvy_rs_survival_logrank_test__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__group, SEXP c_arg__weight, SEXP c_arg__rho, SEXP c_arg__gamma, SEXP c_arg__strata);
SEXP savvy_rs_survival_logrank_trend_test__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__group, SEXP c_arg__weight, SEXP c_arg__rho, SEXP c_arg__gamma, SEXP c_arg__scores, SEXP c_arg__strata);
SEXP savvy_rs_survival_time_dependent_auc__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__risk_scores, SEXP c_arg__time);
SEXP savvy_rs_survival_uno_c_index__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__risk_scores, SEXP c_arg__tau);
SEXP savvy_rs_tsa_acf__ffi(SEXP c_arg__x, SEXP c_arg__nlags, SEXP c_arg__adjusted);
SEXP savvy_rs_tsa_adf_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);
SEXP savvy_rs_tsa_andrews_bandwidth__ffi(SEXP c_arg__u, SEXP c_arg__kernel);
SEXP savvy_rs_tsa_arch_lm_test__ffi(SEXP c_arg__resid, SEXP c_arg__lags);
SEXP savvy_rs_tsa_bds_test__ffi(SEXP c_arg__x, SEXP c_arg__max_dim, SEXP c_arg__distance, SEXP c_arg__epsilon);
SEXP savvy_rs_tsa_bipower_variation__ffi(SEXP c_arg__returns);
SEXP savvy_rs_tsa_bk_filter__ffi(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__k);
SEXP savvy_rs_tsa_bns_jump_test__ffi(SEXP c_arg__returns);
SEXP savvy_rs_tsa_box_pierce_test__ffi(SEXP c_arg__x, SEXP c_arg__lags, SEXP c_arg__model_df);
SEXP savvy_rs_tsa_burg__ffi(SEXP c_arg__x, SEXP c_arg__order, SEXP c_arg__demean);
SEXP savvy_rs_tsa_ccf__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__nlags);
SEXP savvy_rs_tsa_cf_filter__ffi(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__drift);
SEXP savvy_rs_tsa_circular_block_bootstrap__ffi(SEXP c_arg__n, SEXP c_arg__block_len, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_tsa_classical_decompose__ffi(SEXP c_arg__x, SEXP c_arg__period, SEXP c_arg__kind);
SEXP savvy_rs_tsa_cscv_overfitting_test__ffi(SEXP c_arg__scores, SEXP c_arg__n_blocks, SEXP c_arg__metric, SEXP c_arg__ddof, SEXP c_arg__oos_threshold, SEXP c_arg__seed, SEXP c_arg__max_combinations);
SEXP savvy_rs_tsa_dcc_garch__ffi(SEXP c_arg__returns, SEXP c_arg__mean, SEXP c_arg__vol, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__dist, SEXP c_arg__max_iter, SEXP c_arg__o);
SEXP savvy_rs_tsa_df_gls_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);
SEXP savvy_rs_tsa_dfm__ffi(SEXP c_arg__y, SEXP c_arg__n_factors, SEXP c_arg__factor_order, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_tsa_engle_granger_test__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);
SEXP savvy_rs_tsa_ets__ffi(SEXP c_arg__y, SEXP c_arg__error, SEXP c_arg__trend, SEXP c_arg__seasonal, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__alpha, SEXP c_arg__period);
SEXP savvy_rs_tsa_fit_ccr__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_fit_dols__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__lags, SEXP c_arg__leads, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_fit_fmols__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_garch__ffi(SEXP c_arg__y, SEXP c_arg__mean, SEXP c_arg__vol, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__dist, SEXP c_arg__ar_lags, SEXP c_arg__d_trunc, SEXP c_arg__ewma_lambda, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__forecast_method, SEXP c_arg__forecast_sims, SEXP c_arg__forecast_seed, SEXP c_arg__o, SEXP c_arg__har_lags, SEXP c_arg__exog);
SEXP savvy_rs_tsa_hamilton_filter__ffi(SEXP c_arg__x, SEXP c_arg__h, SEXP c_arg__p);
SEXP savvy_rs_tsa_hannan_rissanen_arma__ffi(SEXP c_arg__y, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__enforce_stability);
SEXP savvy_rs_tsa_hp_filter__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_tsa_is_ar_stationary__ffi(SEXP c_arg__phi);
SEXP savvy_rs_tsa_johansen_test__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__det_order);
SEXP savvy_rs_tsa_kalman_filter__ffi(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__forecast_steps, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov);
SEXP savvy_rs_tsa_kalman_smoother__ffi(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov);
SEXP savvy_rs_tsa_kpss_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lags);
SEXP savvy_rs_tsa_ljung_box_test__ffi(SEXP c_arg__x, SEXP c_arg__lags, SEXP c_arg__model_df);
SEXP savvy_rs_tsa_local_projections__ffi(SEXP c_arg__y, SEXP c_arg__shock, SEXP c_arg__max_horizon, SEXP c_arg__lags, SEXP c_arg__alpha, SEXP c_arg__controls);
SEXP savvy_rs_tsa_markov_switching__ffi(SEXP c_arg__y, SEXP c_arg__k_regimes, SEXP c_arg__ar_order, SEXP c_arg__switching_variance, SEXP c_arg__max_em_iter, SEXP c_arg__em_tol, SEXP c_arg__polish_lbfgs, SEXP c_arg__lbfgs_max_iter, SEXP c_arg__x);
SEXP savvy_rs_tsa_model_confidence_set__ffi(SEXP c_arg__losses, SEXP c_arg__alpha, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__stat, SEXP c_arg__seed);
SEXP savvy_rs_tsa_moving_block_bootstrap__ffi(SEXP c_arg__n, SEXP c_arg__block_len, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_tsa_mstl_decompose__ffi(SEXP c_arg__x, SEXP c_arg__periods, SEXP c_arg__iterate, SEXP c_arg__robust, SEXP c_arg__seasonal);
SEXP savvy_rs_tsa_pacf__ffi(SEXP c_arg__x, SEXP c_arg__nlags);
SEXP savvy_rs_tsa_periodogram__ffi(SEXP c_arg__x);
SEXP savvy_rs_tsa_phillips_ouliaris_test__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__test_type, SEXP c_arg__kernel, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_phillips_perron_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lags);
SEXP savvy_rs_tsa_realized_kernel__ffi(SEXP c_arg__returns, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_realized_variance__ffi(SEXP c_arg__returns);
SEXP savvy_rs_tsa_select_var_order__ffi(SEXP c_arg__y, SEXP c_arg__max_lags, SEXP c_arg__trend);
SEXP savvy_rs_tsa_simulation_smoother__ffi(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__n_draws, SEXP c_arg__seed, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov);
SEXP savvy_rs_tsa_spa_test__ffi(SEXP c_arg__benchmark_loss, SEXP c_arg__model_losses, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__studentized, SEXP c_arg__seed);
SEXP savvy_rs_tsa_stationary_bootstrap__ffi(SEXP c_arg__n, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_tsa_stl_decompose__ffi(SEXP c_arg__x, SEXP c_arg__period, SEXP c_arg__seasonal, SEXP c_arg__seasonal_deg, SEXP c_arg__trend_deg, SEXP c_arg__low_pass_deg, SEXP c_arg__robust, SEXP c_arg__trend, SEXP c_arg__low_pass, SEXP c_arg__inner_iter, SEXP c_arg__outer_iter);
SEXP savvy_rs_tsa_svar__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__trend, SEXP c_arg__ident, SEXP c_arg__irf_steps, SEXP c_arg__fevd_steps, SEXP c_arg__a_mask, SEXP c_arg__b_mask);
SEXP savvy_rs_tsa_theta__ffi(SEXP c_arg__y, SEXP c_arg__period, SEXP c_arg__forecast_steps, SEXP c_arg__alpha);
SEXP savvy_rs_tsa_ucm__ffi(SEXP c_arg__y, SEXP c_arg__level, SEXP c_arg__cycle, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__seasonal);
SEXP savvy_rs_tsa_var__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__trend, SEXP c_arg__forecast_steps, SEXP c_arg__irf_steps, SEXP c_arg__fevd_steps, SEXP c_arg__irf_boot, SEXP c_arg__irf_alpha, SEXP c_arg__irf_seed, SEXP c_arg__granger_pairs);
SEXP savvy_rs_tsa_variance_ratio_test__ffi(SEXP c_arg__x, SEXP c_arg__period);
SEXP savvy_rs_tsa_vecm__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__coint_rank, SEXP c_arg__det_order, SEXP c_arg__forecast_steps);
SEXP savvy_rs_tsa_welch_psd__ffi(SEXP c_arg__x, SEXP c_arg__nperseg, SEXP c_arg__noverlap);
SEXP savvy_rs_tsa_yule_walker__ffi(SEXP c_arg__x, SEXP c_arg__order, SEXP c_arg__adjusted, SEXP c_arg__demean);
SEXP savvy_rs_tsa_zivot_andrews_test__ffi(SEXP c_arg__x, SEXP c_arg__break_kind, SEXP c_arg__lag_rule, SEXP c_arg__trim, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);

// methods and associated functions for AalenJohansenHandle
SEXP savvy_AalenJohansenHandle_cif_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_AalenJohansenHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event_type, SEXP c_arg__target_cause, SEXP c_arg__level);
SEXP savvy_AalenJohansenHandle_table__ffi(SEXP self__);

// methods and associated functions for AftHandle
SEXP savvy_AftHandle_coef__ffi(SEXP self__);
SEXP savvy_AftHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_AftHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_AftHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_AftHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__time_col, SEXP c_arg__event_col, SEXP c_arg__family, SEXP c_arg__robust, SEXP c_arg__ridge, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__knots);
SEXP savvy_AftHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__family, SEXP c_arg__fit_intercept, SEXP c_arg__robust, SEXP c_arg__ridge, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__col_names, SEXP c_arg__knots);
SEXP savvy_AftHandle_predict_df__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__pred_type, SEXP c_arg__times);
SEXP savvy_AftHandle_predict_matrix__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__pred_type, SEXP c_arg__times);
SEXP savvy_AftHandle_summary_text__ffi(SEXP self__);
SEXP savvy_AftHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for ArimaHandle
SEXP savvy_ArimaHandle_ar_coefs__ffi(SEXP self__);
SEXP savvy_ArimaHandle_coef__ffi(SEXP self__);
SEXP savvy_ArimaHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_ArimaHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_ArimaHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_ArimaHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__p, SEXP c_arg__d, SEXP c_arg__q, SEXP c_arg__sp, SEXP c_arg__sd, SEXP c_arg__sq, SEXP c_arg__period, SEXP c_arg__enforce_stationarity, SEXP c_arg__include_constant, SEXP c_arg__exog, SEXP c_arg__max_iter, SEXP c_arg__compute_se);
SEXP savvy_ArimaHandle_fit_auto__ffi(SEXP c_arg__y, SEXP c_arg__max_p, SEXP c_arg__max_d, SEXP c_arg__max_q, SEXP c_arg__period, SEXP c_arg__max_sp, SEXP c_arg__max_sd, SEXP c_arg__max_sq, SEXP c_arg__criterion, SEXP c_arg__max_models, SEXP c_arg__d, SEXP c_arg__sd);
SEXP savvy_ArimaHandle_forecast__ffi(SEXP self__, SEXP c_arg__steps, SEXP c_arg__level, SEXP c_arg__exog_future);
SEXP savvy_ArimaHandle_ma_coefs__ffi(SEXP self__);
SEXP savvy_ArimaHandle_residuals__ffi(SEXP self__);
SEXP savvy_ArimaHandle_summary_text__ffi(SEXP self__);
SEXP savvy_ArimaHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for BSplineBasisHandle
SEXP savvy_BSplineBasisHandle_details__ffi(SEXP self__);
SEXP savvy_BSplineBasisHandle_eval__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_BSplineBasisHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__degree, SEXP c_arg__include_intercept);

// methods and associated functions for BayesCompiledModelHandle
SEXP savvy_BayesCompiledModelHandle_constrain_draw__ffi(SEXP self__, SEXP c_arg__z);
SEXP savvy_BayesCompiledModelHandle_eval_logp__ffi(SEXP self__, SEXP c_arg__z);
SEXP savvy_BayesCompiledModelHandle_eval_logp_and_grad__ffi(SEXP self__, SEXP c_arg__z);
SEXP savvy_BayesCompiledModelHandle_eval_marginal_laplace__ffi(SEXP self__, SEXP c_arg__theta, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__max_lm_damping, SEXP c_arg__u_init);
SEXP savvy_BayesCompiledModelHandle_eval_pointwise_log_lik__ffi(SEXP self__, SEXP c_arg__idata);
SEXP savvy_BayesCompiledModelHandle_fit_advi__ffi(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_fit_laplace__ffi(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_fit_marginal_laplace__ffi(SEXP self__, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__outer_max_iter, SEXP c_arg__outer_grad_tol, SEXP c_arg__compute_outer_hessian, SEXP c_arg__fd_step, SEXP c_arg__max_lm_damping, SEXP c_arg__init_theta, SEXP c_arg__init_u);
SEXP savvy_BayesCompiledModelHandle_fit_pathfinder__ffi(SEXP self__, SEXP c_arg__n_paths, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_n_obs__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_obs_names__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_param_names__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_sample_hmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_BayesCompiledModelHandle_sample_mclmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_eevpd, SEXP c_arg__max_eevpd, SEXP c_arg__adapt_mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__init_step_size, SEXP c_arg__init_l, SEXP c_arg__init);
SEXP savvy_BayesCompiledModelHandle_sample_metropolis__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_nuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_BayesCompiledModelHandle_sample_posterior_predictive__ffi(SEXP self__, SEXP c_arg__idata, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_prior_predictive__ffi(SEXP self__, SEXP c_arg__n_draws, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_slice__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_smc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_walnuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__max_halving_level, SEXP c_arg__micro_energy_tol, SEXP c_arg__max_stop_prob, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init);
SEXP savvy_BayesCompiledModelHandle_unconstrained_dim__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_unconstrained_names__ffi(SEXP self__);

// methods and associated functions for BayesFormulaModelHandle
SEXP savvy_BayesFormulaModelHandle_binomial_trials__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_centered_predictors__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_compiled__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_eval_marginal_laplace__ffi(SEXP self__, SEXP c_arg__theta, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__max_lm_damping, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__u_init);
SEXP savvy_BayesFormulaModelHandle_eval_pointwise_log_lik__ffi(SEXP self__, SEXP c_arg__idata);
SEXP savvy_BayesFormulaModelHandle_family__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_fit_advi__ffi(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesFormulaModelHandle_fit_laplace__ffi(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesFormulaModelHandle_fit_marginal_laplace__ffi(SEXP self__, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__outer_max_iter, SEXP c_arg__outer_grad_tol, SEXP c_arg__compute_outer_hessian, SEXP c_arg__fd_step, SEXP c_arg__max_lm_damping, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__init_theta, SEXP c_arg__init_u);
SEXP savvy_BayesFormulaModelHandle_fit_pathfinder__ffi(SEXP self__, SEXP c_arg__n_paths, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesFormulaModelHandle_fixed_effect_names__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_has_intercept__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_kept_rows__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_n_obs__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_new__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__missing, SEXP c_arg__random_effects_param, SEXP c_arg__center_predictors, SEXP c_arg__scale_prior, SEXP c_arg__prior_scale_multiplier, SEXP c_arg__lkj_eta, SEXP c_arg__binomial_trials_col, SEXP c_arg__binomial_trials, SEXP c_arg__offset_col);
SEXP savvy_BayesFormulaModelHandle_param_names__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_predictor_means__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_predictor_sds__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_random_effect_blocks__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_random_effects_param__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_response__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_sample_hmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_BayesFormulaModelHandle_sample_mclmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_eevpd, SEXP c_arg__max_eevpd, SEXP c_arg__adapt_mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__init_step_size, SEXP c_arg__init_l, SEXP c_arg__init);
SEXP savvy_BayesFormulaModelHandle_sample_metropolis__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesFormulaModelHandle_sample_nuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_BayesFormulaModelHandle_sample_posterior_predictive__ffi(SEXP self__, SEXP c_arg__idata, SEXP c_arg__seed);
SEXP savvy_BayesFormulaModelHandle_sample_slice__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesFormulaModelHandle_sample_smc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesFormulaModelHandle_sample_walnuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__max_halving_level, SEXP c_arg__micro_energy_tol, SEXP c_arg__max_stop_prob, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init);
SEXP savvy_BayesFormulaModelHandle_theta_indices__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_u_indices__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_unconstrained_dim__ffi(SEXP self__);
SEXP savvy_BayesFormulaModelHandle_unconstrained_names__ffi(SEXP self__);

// methods and associated functions for BayesIdataHandle
SEXP savvy_BayesIdataHandle_bfmi__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_draws_matrix__ffi(SEXP self__, SEXP c_arg__param);
SEXP savvy_BayesIdataHandle_draws_table__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_log_likelihood__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_mclmc_diagnostics__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_param_names__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_psis_loo__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_summary__ffi(SEXP self__, SEXP c_arg__hdi_prob);
SEXP savvy_BayesIdataHandle_waic__ffi(SEXP self__);

// methods and associated functions for BayesModelHandle
SEXP savvy_BayesModelHandle_add_potential__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__logp_var);
SEXP savvy_BayesModelHandle_beta__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha, SEXP c_arg__beta);
SEXP savvy_BayesModelHandle_beta_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__alpha, SEXP c_arg__beta);
SEXP savvy_BayesModelHandle_cauchy__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__loc, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_compile__ffi(SEXP self__);
SEXP savvy_BayesModelHandle_deterministic__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__op, SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_BayesModelHandle_dirichlet__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha);
SEXP savvy_BayesModelHandle_dirichlet_vars__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha);
SEXP savvy_BayesModelHandle_dot__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__lhs, SEXP c_arg__rhs);
SEXP savvy_BayesModelHandle_eval_marginal_laplace__ffi(SEXP self__, SEXP c_arg__theta, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__max_lm_damping, SEXP c_arg__u_init);
SEXP savvy_BayesModelHandle_exponential__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__rate);
SEXP savvy_BayesModelHandle_exponential_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__rate);
SEXP savvy_BayesModelHandle_fit_advi__ffi(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_fit_laplace__ffi(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_fit_marginal_laplace__ffi(SEXP self__, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__outer_max_iter, SEXP c_arg__outer_grad_tol, SEXP c_arg__compute_outer_hessian, SEXP c_arg__fd_step, SEXP c_arg__max_lm_damping, SEXP c_arg__init_theta, SEXP c_arg__init_u);
SEXP savvy_BayesModelHandle_fit_pathfinder__ffi(SEXP self__, SEXP c_arg__n_paths, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_gamma__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__shape, SEXP c_arg__rate);
SEXP savvy_BayesModelHandle_gamma_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__shape, SEXP c_arg__rate);
SEXP savvy_BayesModelHandle_half_cauchy__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_half_normal__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__sigma);
SEXP savvy_BayesModelHandle_half_normal_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__sigma);
SEXP savvy_BayesModelHandle_inverse_gamma__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__shape, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_laplace__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__loc, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_linear_combination__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__weights, SEXP c_arg__vars);
SEXP savvy_BayesModelHandle_lkj_cholesky__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__eta);
SEXP savvy_BayesModelHandle_log_normal__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma);
SEXP savvy_BayesModelHandle_logsumexp__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__vars);
SEXP savvy_BayesModelHandle_new__ffi(void);
SEXP savvy_BayesModelHandle_normal__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma);
SEXP savvy_BayesModelHandle_normal_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__mu, SEXP c_arg__sigma);
SEXP savvy_BayesModelHandle_observe_bernoulli__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__p, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_bernoulli_logit__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__logit_p, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_beta__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_binomial__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__n_trials, SEXP c_arg__p, SEXP c_arg__k);
SEXP savvy_BayesModelHandle_observe_exponential__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__rate, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_gamma__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__shape, SEXP c_arg__rate, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_linear_bernoulli_logit__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__beta, SEXP c_arg__y, SEXP c_arg__intercept);
SEXP savvy_BayesModelHandle_observe_linear_normal__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__beta, SEXP c_arg__sigma, SEXP c_arg__y, SEXP c_arg__intercept);
SEXP savvy_BayesModelHandle_observe_linear_poisson_log__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__beta, SEXP c_arg__y, SEXP c_arg__intercept);
SEXP savvy_BayesModelHandle_observe_multinomial__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__probs, SEXP c_arg__counts);
SEXP savvy_BayesModelHandle_observe_normal__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_normal_known_sd__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_normal_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_normal_vec_sd__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_poisson__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__rate, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_poisson_log__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__log_rate, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_observe_student_t__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale, SEXP c_arg__y);
SEXP savvy_BayesModelHandle_ordered_normal__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__mu, SEXP c_arg__sigma);
SEXP savvy_BayesModelHandle_param_names__ffi(SEXP self__);
SEXP savvy_BayesModelHandle_sample_hmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_BayesModelHandle_sample_mclmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_eevpd, SEXP c_arg__max_eevpd, SEXP c_arg__adapt_mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__init_step_size, SEXP c_arg__init_l, SEXP c_arg__init);
SEXP savvy_BayesModelHandle_sample_metropolis__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_sample_nuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_BayesModelHandle_sample_slice__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_sample_smc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_sample_walnuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__max_halving_level, SEXP c_arg__micro_energy_tol, SEXP c_arg__max_stop_prob, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init);
SEXP savvy_BayesModelHandle_student_t__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_student_t_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_sum__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__vars);
SEXP savvy_BayesModelHandle_uniform__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__low, SEXP c_arg__high);

// methods and associated functions for BivariateCopulaHandle
SEXP savvy_BivariateCopulaHandle_cdf__ffi(SEXP self__, SEXP c_arg__u, SEXP c_arg__v);
SEXP savvy_BivariateCopulaHandle_details__ffi(SEXP self__);
SEXP savvy_BivariateCopulaHandle_fit__ffi(SEXP c_arg__u, SEXP c_arg__v, SEXP c_arg__family, SEXP c_arg__method);
SEXP savvy_BivariateCopulaHandle_h_func__ffi(SEXP self__, SEXP c_arg__u, SEXP c_arg__v);
SEXP savvy_BivariateCopulaHandle_h_inv__ffi(SEXP self__, SEXP c_arg__p, SEXP c_arg__v);
SEXP savvy_BivariateCopulaHandle_log_pdf__ffi(SEXP self__, SEXP c_arg__u, SEXP c_arg__v);
SEXP savvy_BivariateCopulaHandle_new_copula__ffi(SEXP c_arg__family, SEXP c_arg__theta, SEXP c_arg__rho, SEXP c_arg__df);
SEXP savvy_BivariateCopulaHandle_pdf__ffi(SEXP self__, SEXP c_arg__u, SEXP c_arg__v);
SEXP savvy_BivariateCopulaHandle_sample__ffi(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_BivariateCopulaHandle_total_log_likelihood__ffi(SEXP self__, SEXP c_arg__u, SEXP c_arg__v);

// methods and associated functions for CausalFitHandle
SEXP savvy_CausalFitHandle_coef__ffi(SEXP self__);
SEXP savvy_CausalFitHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_CausalFitHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_CausalFitHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_CausalFitHandle_dml_multiplier_bootstrap__ffi(SEXP self__, SEXP c_arg__n_boot, SEXP c_arg__method, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_dml_sensitivity__ffi(SEXP self__, SEXP c_arg__cf_y, SEXP c_arg__cf_d, SEXP c_arg__rho, SEXP c_arg__level, SEXP c_arg__null_hypothesis, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_aipw__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__outcome, SEXP c_arg__propensity, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_did_cs__ffi(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__control_group, SEXP c_arg__method, SEXP c_arg__aggregation, SEXP c_arg__n_boot, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__covariates);
SEXP savvy_CausalFitHandle_fit_did_twfe__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__vcov, SEXP c_arg__x_cov, SEXP c_arg__cluster, SEXP c_arg__lags);
SEXP savvy_CausalFitHandle_fit_dml_apo__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__treatment_levels, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__trimming_threshold, SEXP c_arg__normalize_ipw, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_dml_apo_contrast__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__level_1, SEXP c_arg__level_0, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__trimming_threshold, SEXP c_arg__normalize_ipw, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_dml_did__ffi(SEXP c_arg__y0, SEXP c_arg__y1, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__in_sample_normalization, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_dml_did_cs__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__t_post, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_dml_iivm__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__z, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__ml_r, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_dml_irm__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_dml_pliv__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__z, SEXP c_arg__x, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__ml_r, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_dml_plr__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_dml_ssm__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__s_selected, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_pi, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_CausalFitHandle_fit_ipw__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__propensity, SEXP c_arg__stabilized, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_iv_2sls__ffi(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__estimator, SEXP c_arg__vcov, SEXP c_arg__level, SEXP c_arg__fuller_alpha, SEXP c_arg__x_exog, SEXP c_arg__fe_groups, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_CausalFitHandle_fit_psm__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__metric, SEXP c_arg__n_neighbors, SEXP c_arg__bias_adjustment, SEXP c_arg__level, SEXP c_arg__caliper, SEXP c_arg__propensity_scores);
SEXP savvy_CausalFitHandle_fit_rd_sharp__ffi(SEXP c_arg__y, SEXP c_arg__running_var, SEXP c_arg__cutoff, SEXP c_arg__kernel, SEXP c_arg__poly_order, SEXP c_arg__level, SEXP c_arg__bandwidth);
SEXP savvy_CausalFitHandle_fit_synth_control__ffi(SEXP c_arg__y_panel, SEXP c_arg__treated_unit, SEXP c_arg__treat_time, SEXP c_arg__ridge, SEXP c_arg__run_placebo);
SEXP savvy_CausalFitHandle_fit_tmle__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__outcome, SEXP c_arg__propensity, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_summary_text__ffi(SEXP self__);
SEXP savvy_CausalFitHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for CausalForestDmlHandle
SEXP savvy_CausalForestDmlHandle_details__ffi(SEXP self__);
SEXP savvy_CausalForestDmlHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_CausalForestDmlHandle_effect_interval__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__level);
SEXP savvy_CausalForestDmlHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__n_folds, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__honesty_fraction, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__alpha_imbalance, SEXP c_arg__num_groups, SEXP c_arg__seed, SEXP c_arg__w_controls, SEXP c_arg__mtry);

// methods and associated functions for CausalForestHandle
SEXP savvy_CausalForestHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__w, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__mtry);
SEXP savvy_CausalForestHandle_info__ffi(SEXP self__);
SEXP savvy_CausalForestHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_CausalForestHandle_predict_with_se__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__level);
SEXP savvy_CausalForestHandle_variable_importances__ffi(SEXP self__);

// methods and associated functions for CausalGraphHandle
SEXP savvy_CausalGraphHandle_find_backdoor_sets__ffi(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome);
SEXP savvy_CausalGraphHandle_find_frontdoor_sets__ffi(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome);
SEXP savvy_CausalGraphHandle_find_ivs__ffi(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome, SEXP c_arg__conditioning);
SEXP savvy_CausalGraphHandle_from_edges__ffi(SEXP c_arg__dir_from, SEXP c_arg__dir_to, SEXP c_arg__bi_u, SEXP c_arg__bi_v, SEXP c_arg__dot);
SEXP savvy_CausalGraphHandle_identify__ffi(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome);
SEXP savvy_CausalGraphHandle_is_d_separated__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__z);
SEXP savvy_CausalGraphHandle_nodes__ffi(SEXP self__);
SEXP savvy_CausalGraphHandle_topological_order__ffi(SEXP self__);

// methods and associated functions for CcaHandle
SEXP savvy_CcaHandle_details__ffi(SEXP self__);
SEXP savvy_CcaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__reg_x, SEXP c_arg__reg_y, SEXP c_arg__n_components);

// methods and associated functions for CoxPhHandle
SEXP savvy_CoxPhHandle_coef__ffi(SEXP self__);
SEXP savvy_CoxPhHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_CoxPhHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_CoxPhHandle_cox_zph__ffi(SEXP self__, SEXP c_arg__transform);
SEXP savvy_CoxPhHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_CoxPhHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__time_col, SEXP c_arg__event_col, SEXP c_arg__ties, SEXP c_arg__robust, SEXP c_arg__penalizer, SEXP c_arg__l1_ratio, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster);
SEXP savvy_CoxPhHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__ties, SEXP c_arg__robust, SEXP c_arg__penalizer, SEXP c_arg__l1_ratio, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__col_names);
SEXP savvy_CoxPhHandle_predict_df__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__pred_type, SEXP c_arg__times);
SEXP savvy_CoxPhHandle_predict_matrix__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__pred_type, SEXP c_arg__times);
SEXP savvy_CoxPhHandle_residuals__ffi(SEXP self__, SEXP c_arg__res_type);
SEXP savvy_CoxPhHandle_summary_text__ffi(SEXP self__);
SEXP savvy_CoxPhHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for DecisionTreeClfHandle
SEXP savvy_DecisionTreeClfHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_DecisionTreeClfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_depth, SEXP c_arg__min_samples_split, SEXP c_arg__min_samples_leaf, SEXP c_arg__criterion, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights);
SEXP savvy_DecisionTreeClfHandle_info__ffi(SEXP self__);
SEXP savvy_DecisionTreeClfHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for DecisionTreeRegHandle
SEXP savvy_DecisionTreeRegHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_DecisionTreeRegHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_depth, SEXP c_arg__min_samples_split, SEXP c_arg__min_samples_leaf, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights);
SEXP savvy_DecisionTreeRegHandle_info__ffi(SEXP self__);
SEXP savvy_DecisionTreeRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for DrLearnerHandle
SEXP savvy_DrLearnerHandle_details__ffi(SEXP self__);
SEXP savvy_DrLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_DrLearnerHandle_effect_interval__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__level);
SEXP savvy_DrLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__final_model, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__fit_intercept, SEXP c_arg__vcov, SEXP c_arg__n_trees, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_controls);

// methods and associated functions for ElasticNetLearnerHandle
SEXP savvy_ElasticNetLearnerHandle_coef__ffi(SEXP self__);
SEXP savvy_ElasticNetLearnerHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__use_1se, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_ElasticNetLearnerHandle_info__ffi(SEXP self__);
SEXP savvy_ElasticNetLearnerHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for FaHandle
SEXP savvy_FaHandle_details__ffi(SEXP self__);
SEXP savvy_FaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_factors, SEXP c_arg__method, SEXP c_arg__rotation, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_FaHandle_scores__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__method);

// methods and associated functions for FeGlmHandle
SEXP savvy_FeGlmHandle_aliased__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_coef__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeGlmHandle_coef_table_with_vcov__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeGlmHandle_col_names__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeGlmHandle_confint_with_vcov__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeGlmHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_fe_fitted__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeGlmHandle_fit_matrix__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeGlmHandle_fit_poisson_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeGlmHandle_fit_poisson_matrix__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeGlmHandle_fitted__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_linear_predictors__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_recompute_vcov__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeGlmHandle_residuals__ffi(SEXP self__, SEXP c_arg__rtype);
SEXP savvy_FeGlmHandle_summary_text__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_vcov_matrix__ffi(SEXP self__);
SEXP savvy_FeGlmHandle_wald_test__ffi(SEXP self__, SEXP c_arg__r_mat, SEXP c_arg__q_vec);

// methods and associated functions for FeNegBinHandle
SEXP savvy_FeNegBinHandle_aliased__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_coef__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeNegBinHandle_coef_table_with_vcov__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeNegBinHandle_col_names__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeNegBinHandle_confint_with_vcov__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeNegBinHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_fe_fitted__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeNegBinHandle_fit_matrix__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeNegBinHandle_fitted__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_linear_predictors__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_recompute_vcov__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeNegBinHandle_residuals__ffi(SEXP self__, SEXP c_arg__rtype);
SEXP savvy_FeNegBinHandle_summary_text__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_vcov_matrix__ffi(SEXP self__);
SEXP savvy_FeNegBinHandle_wald_test__ffi(SEXP self__, SEXP c_arg__r_mat, SEXP c_arg__q_vec);

// methods and associated functions for FeolsHandle
SEXP savvy_FeolsHandle_coef__ffi(SEXP self__);
SEXP savvy_FeolsHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeolsHandle_coef_table_with_vcov__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeolsHandle_col_names__ffi(SEXP self__);
SEXP savvy_FeolsHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeolsHandle_confint_with_vcov__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeolsHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_FeolsHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeolsHandle_fit_matrix__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FeolsHandle_recompute_vcov__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_FeolsHandle_residuals__ffi(SEXP self__);
SEXP savvy_FeolsHandle_summary_text__ffi(SEXP self__);
SEXP savvy_FeolsHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for FineGrayHandle
SEXP savvy_FineGrayHandle_coef__ffi(SEXP self__);
SEXP savvy_FineGrayHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FineGrayHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FineGrayHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_FineGrayHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event_type, SEXP c_arg__target_cause, SEXP c_arg__penalizer, SEXP c_arg__level, SEXP c_arg__col_names);
SEXP savvy_FineGrayHandle_predict_cif__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__times);
SEXP savvy_FineGrayHandle_summary_text__ffi(SEXP self__);
SEXP savvy_FineGrayHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for FixestMultiHandle
SEXP savvy_FixestMultiHandle_etable__ffi(SEXP self__, SEXP c_arg__fmt);
SEXP savvy_FixestMultiHandle_fit_feglm__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FixestMultiHandle_fit_fenegbin__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FixestMultiHandle_fit_feols__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FixestMultiHandle_fit_fepois__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FixestMultiHandle_get_feglm__ffi(SEXP self__, SEXP c_arg__idx);
SEXP savvy_FixestMultiHandle_get_fenegbin__ffi(SEXP self__, SEXP c_arg__idx);
SEXP savvy_FixestMultiHandle_get_feols__ffi(SEXP self__, SEXP c_arg__idx);
SEXP savvy_FixestMultiHandle_kind__ffi(SEXP self__);
SEXP savvy_FixestMultiHandle_len__ffi(SEXP self__);
SEXP savvy_FixestMultiHandle_metadata__ffi(SEXP self__);

// methods and associated functions for FlemingHarringtonHandle
SEXP savvy_FlemingHarringtonHandle_cumhaz_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_FlemingHarringtonHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_FlemingHarringtonHandle_survival_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_FlemingHarringtonHandle_table__ffi(SEXP self__);

// methods and associated functions for GaussianCopulaHandle
SEXP savvy_GaussianCopulaHandle_details__ffi(SEXP self__);
SEXP savvy_GaussianCopulaHandle_fit__ffi(SEXP c_arg__u);
SEXP savvy_GaussianCopulaHandle_log_pdf__ffi(SEXP self__, SEXP c_arg__u);
SEXP savvy_GaussianCopulaHandle_new_copula__ffi(SEXP c_arg__corr);
SEXP savvy_GaussianCopulaHandle_sample__ffi(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_GaussianCopulaHandle_total_log_likelihood__ffi(SEXP self__, SEXP c_arg__u);

// methods and associated functions for GevFitHandle
SEXP savvy_GevFitHandle_details__ffi(SEXP self__);
SEXP savvy_GevFitHandle_fit__ffi(SEXP c_arg__block_maxima, SEXP c_arg__method);
SEXP savvy_GevFitHandle_profile_return_level_ci__ffi(SEXP self__, SEXP c_arg__block_maxima, SEXP c_arg__return_period, SEXP c_arg__level);
SEXP savvy_GevFitHandle_return_level__ffi(SEXP self__, SEXP c_arg__return_period, SEXP c_arg__level);

// methods and associated functions for GlmHandle
SEXP savvy_GlmHandle_coef__ffi(SEXP self__);
SEXP savvy_GlmHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_GlmHandle_col_names__ffi(SEXP self__);
SEXP savvy_GlmHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_GlmHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_GlmHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_GlmHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__col_names, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_GlmHandle_fitted__ffi(SEXP self__);
SEXP savvy_GlmHandle_linear_predictors__ffi(SEXP self__);
SEXP savvy_GlmHandle_predict_df__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__pred_type);
SEXP savvy_GlmHandle_predict_matrix__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__pred_type);
SEXP savvy_GlmHandle_residuals__ffi(SEXP self__, SEXP c_arg__resid_type);
SEXP savvy_GlmHandle_summary_text__ffi(SEXP self__);
SEXP savvy_GlmHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for GmmHandle
SEXP savvy_GmmHandle_details__ffi(SEXP self__);
SEXP savvy_GmmHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_components, SEXP c_arg__cov_type, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__reg_covar, SEXP c_arg__n_init, SEXP c_arg__seed);
SEXP savvy_GmmHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_GmmHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_GmmHandle_score_samples__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for GpdFitHandle
SEXP savvy_GpdFitHandle_details__ffi(SEXP self__);
SEXP savvy_GpdFitHandle_fit__ffi(SEXP c_arg__data, SEXP c_arg__threshold, SEXP c_arg__method);
SEXP savvy_GpdFitHandle_return_level__ffi(SEXP self__, SEXP c_arg__m_periods, SEXP c_arg__level);

// methods and associated functions for GrfIvForestHandle
SEXP savvy_GrfIvForestHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__w, SEXP c_arg__z, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__mtry);
SEXP savvy_GrfIvForestHandle_info__ffi(SEXP self__);
SEXP savvy_GrfIvForestHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_GrfIvForestHandle_predict_with_se__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__level);
SEXP savvy_GrfIvForestHandle_variable_importances__ffi(SEXP self__);

// methods and associated functions for GrfQuantileForestHandle
SEXP savvy_GrfQuantileForestHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__split_quantiles, SEXP c_arg__mtry);
SEXP savvy_GrfQuantileForestHandle_info__ffi(SEXP self__);
SEXP savvy_GrfQuantileForestHandle_predict_quantiles__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__taus);
SEXP savvy_GrfQuantileForestHandle_variable_importances__ffi(SEXP self__);

// methods and associated functions for GrfRegressionForestHandle
SEXP savvy_GrfRegressionForestHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__mtry);
SEXP savvy_GrfRegressionForestHandle_info__ffi(SEXP self__);
SEXP savvy_GrfRegressionForestHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_GrfRegressionForestHandle_predict_with_se__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__level);
SEXP savvy_GrfRegressionForestHandle_variable_importances__ffi(SEXP self__);

// methods and associated functions for HistGbdtClfHandle
SEXP savvy_HistGbdtClfHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_HistGbdtClfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__seed, SEXP c_arg__weights);
SEXP savvy_HistGbdtClfHandle_info__ffi(SEXP self__);
SEXP savvy_HistGbdtClfHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtClfHandle_predict_raw__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for HistGbdtRegHandle
SEXP savvy_HistGbdtRegHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_HistGbdtRegHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__loss, SEXP c_arg__huber_delta, SEXP c_arg__quantile_tau, SEXP c_arg__seed, SEXP c_arg__weights);
SEXP savvy_HistGbdtRegHandle_info__ffi(SEXP self__);
SEXP savvy_HistGbdtRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for HypothesisResultHandle
SEXP savvy_HypothesisResultHandle_conf_high__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_conf_low__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_confint__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_estimates__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_expressions__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_jacobian__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_joint__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_metadata__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_n_rows__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_p_values__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_statistics__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_std_errors__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_summary_text__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_tidy_list__ffi(SEXP self__);
SEXP savvy_HypothesisResultHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for InferBootstrapEstimateHandle
SEXP savvy_InferBootstrapEstimateHandle_add__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferBootstrapEstimateHandle_add_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferBootstrapEstimateHandle_bias__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_ci__ffi(SEXP self__, SEXP c_arg__method, SEXP c_arg__conf_level);
SEXP savvy_InferBootstrapEstimateHandle_div__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferBootstrapEstimateHandle_div_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferBootstrapEstimateHandle_estimate__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_evidence_json__ffi(SEXP self__, SEXP c_arg__method, SEXP c_arg__conf_level);
SEXP savvy_InferBootstrapEstimateHandle_evidence_list__ffi(SEXP self__, SEXP c_arg__method, SEXP c_arg__conf_level);
SEXP savvy_InferBootstrapEstimateHandle_label__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_mul__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferBootstrapEstimateHandle_mul_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferBootstrapEstimateHandle_n_replicates__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_neg__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_rdiv_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferBootstrapEstimateHandle_replicates__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_rsub_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferBootstrapEstimateHandle_same_plan__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_InferBootstrapEstimateHandle_status__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_std_error__ffi(SEXP self__);
SEXP savvy_InferBootstrapEstimateHandle_sub__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferBootstrapEstimateHandle_sub_const__ffi(SEXP self__, SEXP c_arg__k);

// methods and associated functions for InferBootstrapJointEstimateHandle
SEXP savvy_InferBootstrapJointEstimateHandle_col_names__ffi(SEXP self__);
SEXP savvy_InferBootstrapJointEstimateHandle_component__ffi(SEXP self__, SEXP c_arg__index);
SEXP savvy_InferBootstrapJointEstimateHandle_contrast__ffi(SEXP self__, SEXP c_arg__weights, SEXP c_arg__label);
SEXP savvy_InferBootstrapJointEstimateHandle_estimates__ffi(SEXP self__);
SEXP savvy_InferBootstrapJointEstimateHandle_from_replicates__ffi(SEXP c_arg__plan, SEXP c_arg__estimates, SEXP c_arg__replicates, SEXP c_arg__jackknife_loo, SEXP c_arg__col_names);
SEXP savvy_InferBootstrapJointEstimateHandle_jackknife_loo__ffi(SEXP self__);
SEXP savvy_InferBootstrapJointEstimateHandle_n_params__ffi(SEXP self__);
SEXP savvy_InferBootstrapJointEstimateHandle_n_replicates__ffi(SEXP self__);
SEXP savvy_InferBootstrapJointEstimateHandle_replicates__ffi(SEXP self__);
SEXP savvy_InferBootstrapJointEstimateHandle_same_plan__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_InferBootstrapJointEstimateHandle_std_errors__ffi(SEXP self__);
SEXP savvy_InferBootstrapJointEstimateHandle_vcov__ffi(SEXP self__);

// methods and associated functions for InferDesignColumnsHandle
SEXP savvy_InferDesignColumnsHandle_new__ffi(void);
SEXP savvy_InferDesignColumnsHandle_push_fixed__ffi(SEXP self__, SEXP c_arg__col, SEXP c_arg__col_index_1based);
SEXP savvy_InferDesignColumnsHandle_push_generated__ffi(SEXP self__, SEXP c_arg__col);

// methods and associated functions for InferEstimateBatchHandle
SEXP savvy_InferEstimateBatchHandle_get__ffi(SEXP self__, SEXP c_arg__index);
SEXP savvy_InferEstimateBatchHandle_len__ffi(SEXP self__);

// methods and associated functions for InferEstimateHandle
SEXP savvy_InferEstimateHandle_active_clusters__ffi(SEXP self__);
SEXP savvy_InferEstimateHandle_add__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferEstimateHandle_add_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferEstimateHandle_div__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferEstimateHandle_div_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferEstimateHandle_evidence_json__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferEstimateHandle_evidence_list__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferEstimateHandle_explain__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferEstimateHandle_infer__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferEstimateHandle_label__ffi(SEXP self__);
SEXP savvy_InferEstimateHandle_leaves__ffi(SEXP self__);
SEXP savvy_InferEstimateHandle_mul__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferEstimateHandle_mul_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferEstimateHandle_n_root__ffi(SEXP self__);
SEXP savvy_InferEstimateHandle_neg__ffi(SEXP self__);
SEXP savvy_InferEstimateHandle_rdiv_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferEstimateHandle_rsub_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferEstimateHandle_same_identity__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_InferEstimateHandle_sub__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferEstimateHandle_sub_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferEstimateHandle_support_len__ffi(SEXP self__);
SEXP savvy_InferEstimateHandle_value__ffi(SEXP self__);
SEXP savvy_InferEstimateHandle_with_cr0_numerical_uncertainty__ffi(SEXP self__, SEXP c_arg__reason);
SEXP savvy_InferEstimateHandle_with_cr0_restriction__ffi(SEXP self__, SEXP c_arg__reason, SEXP c_arg__effective_clusters);

// methods and associated functions for InferExplanationHandle
SEXP savvy_InferExplanationHandle_evidence_json__ffi(SEXP self__);
SEXP savvy_InferExplanationHandle_evidence_list__ffi(SEXP self__);
SEXP savvy_InferExplanationHandle_to_r__ffi(SEXP self__);

// methods and associated functions for InferGeneratedColumnHandle
SEXP savvy_InferGeneratedColumnHandle_err_bound__ffi(SEXP self__);
SEXP savvy_InferGeneratedColumnHandle_has_two_part__ffi(SEXP self__);
SEXP savvy_InferGeneratedColumnHandle_label__ffi(SEXP self__);
SEXP savvy_InferGeneratedColumnHandle_mean_generated__ffi(SEXP self__);
SEXP savvy_InferGeneratedColumnHandle_n_root__ffi(SEXP self__);
SEXP savvy_InferGeneratedColumnHandle_n_selected__ffi(SEXP self__);
SEXP savvy_InferGeneratedColumnHandle_residual_mean_values__ffi(SEXP self__, SEXP c_arg__y);
SEXP savvy_InferGeneratedColumnHandle_values__ffi(SEXP self__);

// methods and associated functions for InferLogitStageHandle
SEXP savvy_InferLogitStageHandle_coefficients__ffi(SEXP self__);
SEXP savvy_InferLogitStageHandle_estimate_coef__ffi(SEXP self__, SEXP c_arg__col_index);
SEXP savvy_InferLogitStageHandle_estimate_contrast__ffi(SEXP self__, SEXP c_arg__contrast);
SEXP savvy_InferLogitStageHandle_estimate_term__ffi(SEXP self__, SEXP c_arg__term);
SEXP savvy_InferLogitStageHandle_infer_coefs__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferLogitStageHandle_infer_contrasts__ffi(SEXP self__, SEXP c_arg__contrasts, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferLogitStageHandle_label__ffi(SEXP self__);
SEXP savvy_InferLogitStageHandle_n_features__ffi(SEXP self__);
SEXP savvy_InferLogitStageHandle_n_root__ffi(SEXP self__);
SEXP savvy_InferLogitStageHandle_n_selected__ffi(SEXP self__);
SEXP savvy_InferLogitStageHandle_predict__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__x);
SEXP savvy_InferLogitStageHandle_predict_table__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferLogitStageHandle_predictor_columns__ffi(SEXP self__);
SEXP savvy_InferLogitStageHandle_same_stage__ffi(SEXP self__, SEXP c_arg__other);

// methods and associated functions for InferOlsStageHandle
SEXP savvy_InferOlsStageHandle_coefficients__ffi(SEXP self__);
SEXP savvy_InferOlsStageHandle_estimate_coef__ffi(SEXP self__, SEXP c_arg__col_index);
SEXP savvy_InferOlsStageHandle_estimate_contrast__ffi(SEXP self__, SEXP c_arg__contrast);
SEXP savvy_InferOlsStageHandle_estimate_term__ffi(SEXP self__, SEXP c_arg__term);
SEXP savvy_InferOlsStageHandle_infer_coefs__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferOlsStageHandle_infer_contrasts__ffi(SEXP self__, SEXP c_arg__contrasts, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_InferOlsStageHandle_label__ffi(SEXP self__);
SEXP savvy_InferOlsStageHandle_n_features__ffi(SEXP self__);
SEXP savvy_InferOlsStageHandle_n_root__ffi(SEXP self__);
SEXP savvy_InferOlsStageHandle_n_selected__ffi(SEXP self__);
SEXP savvy_InferOlsStageHandle_predict__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__x);
SEXP savvy_InferOlsStageHandle_predict_table__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferOlsStageHandle_predictor_columns__ffi(SEXP self__);
SEXP savvy_InferOlsStageHandle_same_stage__ffi(SEXP self__, SEXP c_arg__other);

// methods and associated functions for InferPosteriorEstimateHandle
SEXP savvy_InferPosteriorEstimateHandle_add__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferPosteriorEstimateHandle_add_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferPosteriorEstimateHandle_credible_interval__ffi(SEXP self__, SEXP c_arg__kind, SEXP c_arg__prob);
SEXP savvy_InferPosteriorEstimateHandle_div__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferPosteriorEstimateHandle_div_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferPosteriorEstimateHandle_draws_matrix__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_evidence_json__ffi(SEXP self__, SEXP c_arg__kind, SEXP c_arg__prob);
SEXP savvy_InferPosteriorEstimateHandle_evidence_list__ffi(SEXP self__, SEXP c_arg__kind, SEXP c_arg__prob);
SEXP savvy_InferPosteriorEstimateHandle_from_idata__ffi(SEXP c_arg__idata, SEXP c_arg__param);
SEXP savvy_InferPosteriorEstimateHandle_label__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_mean__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_median__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_mul__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferPosteriorEstimateHandle_mul_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferPosteriorEstimateHandle_n_chains__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_n_draws__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_neg__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_rdiv_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferPosteriorEstimateHandle_rsub_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferPosteriorEstimateHandle_same_plan__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_InferPosteriorEstimateHandle_sd__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_status__ffi(SEXP self__);
SEXP savvy_InferPosteriorEstimateHandle_sub__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_InferPosteriorEstimateHandle_sub_const__ffi(SEXP self__, SEXP c_arg__k);
SEXP savvy_InferPosteriorEstimateHandle_summary__ffi(SEXP self__);

// methods and associated functions for InferPreparedFeOlsHandle
SEXP savvy_InferPreparedFeOlsHandle_absorbed_dof__ffi(SEXP self__);
SEXP savvy_InferPreparedFeOlsHandle_estimate_outcome__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__target_col, SEXP c_arg__weights);
SEXP savvy_InferPreparedFeOlsHandle_estimate_outcome_all__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__weights);
SEXP savvy_InferPreparedFeOlsHandle_n_features__ffi(SEXP self__);
SEXP savvy_InferPreparedFeOlsHandle_n_obs__ffi(SEXP self__);
SEXP savvy_InferPreparedFeOlsHandle_n_obs_input__ffi(SEXP self__);
SEXP savvy_InferPreparedFeOlsHandle_n_singletons_dropped__ffi(SEXP self__);
SEXP savvy_InferPreparedFeOlsHandle_rank__ffi(SEXP self__);

// methods and associated functions for InferResamplingPlanHandle
SEXP savvy_InferResamplingPlanHandle_acf_column__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__lag, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferResamplingPlanHandle_acf_values__ffi(SEXP self__, SEXP c_arg__series, SEXP c_arg__lag);
SEXP savvy_InferResamplingPlanHandle_mean_column__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferResamplingPlanHandle_mean_values__ffi(SEXP self__, SEXP c_arg__y);
SEXP savvy_InferResamplingPlanHandle_n_clusters__ffi(SEXP self__);
SEXP savvy_InferResamplingPlanHandle_n_replicates__ffi(SEXP self__);
SEXP savvy_InferResamplingPlanHandle_n_time_periods__ffi(SEXP self__);
SEXP savvy_InferResamplingPlanHandle_n_units__ffi(SEXP self__);
SEXP savvy_InferResamplingPlanHandle_ols_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__term, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferResamplingPlanHandle_ols_joint_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_InferResamplingPlanHandle_ols_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__term_index);
SEXP savvy_InferResamplingPlanHandle_same_plan__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_InferResamplingPlanHandle_scheme__ffi(SEXP self__);
SEXP savvy_InferResamplingPlanHandle_sd_column__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferResamplingPlanHandle_sd_values__ffi(SEXP self__, SEXP c_arg__y);
SEXP savvy_InferResamplingPlanHandle_seed__ffi(SEXP self__);
SEXP savvy_InferResamplingPlanHandle_sharpe_column__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__risk_free, SEXP c_arg__periods_per_year, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferResamplingPlanHandle_sharpe_values__ffi(SEXP self__, SEXP c_arg__returns, SEXP c_arg__risk_free, SEXP c_arg__periods_per_year);

// methods and associated functions for InferSampleHandle
SEXP savvy_InferSampleHandle_cox_ph_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__duration_col, SEXP c_arg__event_col, SEXP c_arg__term, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__where_col, SEXP c_arg__where_mask, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_InferSampleHandle_cox_ph_xy__ffi(SEXP self__, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_InferSampleHandle_cox_time_varying__ffi(SEXP self__, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__event, SEXP c_arg__x, SEXP c_arg__subject_ids, SEXP c_arg__target_col, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_InferSampleHandle_dml_irm__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__trim, SEXP c_arg__n_folds, SEXP c_arg__seed);
SEXP savvy_InferSampleHandle_dml_plr__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__seed);
SEXP savvy_InferSampleHandle_fe_ols_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__term, SEXP c_arg__drop_singletons, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__where_col, SEXP c_arg__where_mask, SEXP c_arg__weights);
SEXP savvy_InferSampleHandle_fe_ols_xy__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__target_col, SEXP c_arg__drop_singletons, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__weights);
SEXP savvy_InferSampleHandle_filter_mask__ffi(SEXP self__, SEXP c_arg__mask);
SEXP savvy_InferSampleHandle_fit_logit_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_fit_logit_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__label);
SEXP savvy_InferSampleHandle_fit_ols_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_fit_ols_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__label);
SEXP savvy_InferSampleHandle_from_contributions__ffi(SEXP self__, SEXP c_arg__value, SEXP c_arg__signed, SEXP c_arg__label);
SEXP savvy_InferSampleHandle_has_clusters__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_has_time_axis__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_mean_column__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_mean_values__ffi(SEXP self__, SEXP c_arg__y);
SEXP savvy_InferSampleHandle_n_clusters__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_n_root__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_n_selected__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_new_from_ids__ffi(SEXP c_arg__unit_ids, SEXP c_arg__cluster_ids, SEXP c_arg__time_ids);
SEXP savvy_InferSampleHandle_new_from_table__ffi(SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__cluster_col, SEXP c_arg__time_col);
SEXP savvy_InferSampleHandle_ols_columns__ffi(SEXP self__, SEXP c_arg__columns, SEXP c_arg__y, SEXP c_arg__term_index, SEXP c_arg__label);
SEXP savvy_InferSampleHandle_ols_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__term, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_ols_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__term_index);
SEXP savvy_InferSampleHandle_prepare_fe_ols_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__drop_singletons, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__fe_groups, SEXP c_arg__weights);
SEXP savvy_InferSampleHandle_resampling_plan__ffi(SEXP self__, SEXP c_arg__scheme, SEXP c_arg__n_replicates, SEXP c_arg__seed, SEXP c_arg__block_length, SEXP c_arg__avg_block_len);
SEXP savvy_InferSampleHandle_residual_mean_column__ffi(SEXP self__, SEXP c_arg__predicted, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_select_ids__ffi(SEXP self__, SEXP c_arg__unit_ids);
SEXP savvy_InferSampleHandle_verify_table_ids__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col);
SEXP savvy_InferSampleHandle_weighted_mean_values__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);

// methods and associated functions for IvHandle
SEXP savvy_IvHandle_coef__ffi(SEXP self__);
SEXP savvy_IvHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_IvHandle_col_names__ffi(SEXP self__);
SEXP savvy_IvHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_IvHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_IvHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__estimator, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__fuller_alpha, SEXP c_arg__gmm_steps, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_IvHandle_fit_matrix__ffi(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__estimator, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__fuller_alpha, SEXP c_arg__gmm_steps, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__x_exog, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_IvHandle_fitted__ffi(SEXP self__);
SEXP savvy_IvHandle_predict_df__ffi(SEXP self__, SEXP c_arg__newdata);
SEXP savvy_IvHandle_predict_matrix__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_IvHandle_residuals__ffi(SEXP self__);
SEXP savvy_IvHandle_summary_text__ffi(SEXP self__);
SEXP savvy_IvHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for Kde1dHandle
SEXP savvy_Kde1dHandle_bandwidth__ffi(SEXP self__);
SEXP savvy_Kde1dHandle_evaluate__ffi(SEXP self__, SEXP c_arg__grid);
SEXP savvy_Kde1dHandle_evaluate_grid_fft__ffi(SEXP self__, SEXP c_arg__min, SEXP c_arg__max, SEXP c_arg__n_grid);
SEXP savvy_Kde1dHandle_fit__ffi(SEXP c_arg__data, SEXP c_arg__kernel, SEXP c_arg__bw_rule, SEXP c_arg__fixed_bw);
SEXP savvy_Kde1dHandle_kernel__ffi(SEXP self__);

// methods and associated functions for KdeNdHandle
SEXP savvy_KdeNdHandle_bandwidth_factor__ffi(SEXP self__);
SEXP savvy_KdeNdHandle_dim__ffi(SEXP self__);
SEXP savvy_KdeNdHandle_fit__ffi(SEXP c_arg__data, SEXP c_arg__bw_rule, SEXP c_arg__fixed_bw);
SEXP savvy_KdeNdHandle_log_pdf__ffi(SEXP self__, SEXP c_arg__point);
SEXP savvy_KdeNdHandle_log_pdf_mat__ffi(SEXP self__, SEXP c_arg__points);
SEXP savvy_KdeNdHandle_pdf__ffi(SEXP self__, SEXP c_arg__point);
SEXP savvy_KdeNdHandle_pdf_mat__ffi(SEXP self__, SEXP c_arg__points);

// methods and associated functions for KmHandle
SEXP savvy_KmHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__ci_method, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_KmHandle_life_table__ffi(SEXP self__);
SEXP savvy_KmHandle_median_survival__ffi(SEXP self__);
SEXP savvy_KmHandle_rmst__ffi(SEXP self__, SEXP c_arg__tau);
SEXP savvy_KmHandle_survival_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_KmHandle_table__ffi(SEXP self__);

// methods and associated functions for LdaHandle
SEXP savvy_LdaHandle_details__ffi(SEXP self__);
SEXP savvy_LdaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__class_labels, SEXP c_arg__shrinkage);
SEXP savvy_LdaHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_LdaHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for LinearDmlHandle
SEXP savvy_LinearDmlHandle_coef__ffi(SEXP self__);
SEXP savvy_LinearDmlHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_LinearDmlHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_LinearDmlHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_LinearDmlHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__n_folds, SEXP c_arg__fit_intercept, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_controls);
SEXP savvy_LinearDmlHandle_predict_effect__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__se_fit, SEXP c_arg__level);
SEXP savvy_LinearDmlHandle_summary_text__ffi(SEXP self__);
SEXP savvy_LinearDmlHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for ModelTableHandle
SEXP savvy_ModelTableHandle_new__ffi(void);
SEXP savvy_ModelTableHandle_push_aft__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_push_cox__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_push_feglm__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_push_fenegbin__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_push_feols__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_push_glm__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_push_iv__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_push_ols__ffi(SEXP self__, SEXP c_arg__handle);
SEXP savvy_ModelTableHandle_render__ffi(SEXP self__, SEXP c_arg__fmt, SEXP c_arg__stars, SEXP c_arg__uncertainty, SEXP c_arg__digits, SEXP c_arg__intercept_pos, SEXP c_arg__fe_display, SEXP c_arg__names, SEXP c_arg__title, SEXP c_arg__keep, SEXP c_arg__drop, SEXP c_arg__rename_keys, SEXP c_arg__rename_vals, SEXP c_arg__notes);

// methods and associated functions for NaturalSplineBasisHandle
SEXP savvy_NaturalSplineBasisHandle_details__ffi(SEXP self__);
SEXP savvy_NaturalSplineBasisHandle_eval__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_NaturalSplineBasisHandle_eval_second_deriv__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_NaturalSplineBasisHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__include_intercept);

// methods and associated functions for NelsonAalenHandle
SEXP savvy_NelsonAalenHandle_cumhaz_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_NelsonAalenHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_NelsonAalenHandle_table__ffi(SEXP self__);

// methods and associated functions for NonParamDmlHandle
SEXP savvy_NonParamDmlHandle_details__ffi(SEXP self__);
SEXP savvy_NonParamDmlHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_NonParamDmlHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__model_final, SEXP c_arg__n_folds, SEXP c_arg__min_t_tilde_tol, SEXP c_arg__seed, SEXP c_arg__w_controls);

// methods and associated functions for OlsHandle
SEXP savvy_OlsHandle_coef__ffi(SEXP self__);
SEXP savvy_OlsHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat);
SEXP savvy_OlsHandle_col_names__ffi(SEXP self__);
SEXP savvy_OlsHandle_confint__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat);
SEXP savvy_OlsHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_OlsHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_OlsHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__col_names, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_OlsHandle_fitted__ffi(SEXP self__);
SEXP savvy_OlsHandle_predict_df__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__interval, SEXP c_arg__level);
SEXP savvy_OlsHandle_predict_matrix__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__interval, SEXP c_arg__level);
SEXP savvy_OlsHandle_residuals__ffi(SEXP self__);
SEXP savvy_OlsHandle_summary_text__ffi(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat);
SEXP savvy_OlsHandle_vcov_matrix__ffi(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat);

// methods and associated functions for PanelFeolsMultiHandle
SEXP savvy_PanelFeolsMultiHandle_fit_multi__ffi(SEXP c_arg__ys, SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_PanelFeolsMultiHandle_get__ffi(SEXP self__, SEXP c_arg__idx);
SEXP savvy_PanelFeolsMultiHandle_len__ffi(SEXP self__);

// methods and associated functions for PanelPreparedFeolsHandle
SEXP savvy_PanelPreparedFeolsHandle_fit_outcome__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__vcov, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_PanelPreparedFeolsHandle_fit_outcomes__ffi(SEXP self__, SEXP c_arg__ys, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__vcov, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_PanelPreparedFeolsHandle_info__ffi(SEXP self__);
SEXP savvy_PanelPreparedFeolsHandle_prepare__ffi(SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type);

// methods and associated functions for PcaHandle
SEXP savvy_PcaHandle_details__ffi(SEXP self__);
SEXP savvy_PcaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__center, SEXP c_arg__standardize, SEXP c_arg__zero_pad_rank_deficient, SEXP c_arg__missing, SEXP c_arg__n_components, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_PcaHandle_inverse_transform__ffi(SEXP self__, SEXP c_arg__scores);
SEXP savvy_PcaHandle_transform__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for PenalizedHandle
SEXP savvy_PenalizedHandle_coef__ffi(SEXP self__);
SEXP savvy_PenalizedHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_PenalizedHandle_fit_lasso__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__col_names);
SEXP savvy_PenalizedHandle_fit_ridge__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__col_names);
SEXP savvy_PenalizedHandle_fitted__ffi(SEXP self__);
SEXP savvy_PenalizedHandle_predict_matrix__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_PenalizedHandle_residuals__ffi(SEXP self__);

// methods and associated functions for PenalizedLogitLearnerHandle
SEXP savvy_PenalizedLogitLearnerHandle_coef__ffi(SEXP self__);
SEXP savvy_PenalizedLogitLearnerHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_PenalizedLogitLearnerHandle_info__ffi(SEXP self__);
SEXP savvy_PenalizedLogitLearnerHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for PlsHandle
SEXP savvy_PlsHandle_details__ffi(SEXP self__);
SEXP savvy_PlsHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_components, SEXP c_arg__scale, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_PlsHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_PlsHandle_transform__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_PlsHandle_transform_y__ffi(SEXP self__, SEXP c_arg__y_new);

// methods and associated functions for PolicyTreeHandle
SEXP savvy_PolicyTreeHandle_details__ffi(SEXP self__);
SEXP savvy_PolicyTreeHandle_evaluate__ffi(SEXP self__, SEXP c_arg__x_eval, SEXP c_arg__dr_scores_eval, SEXP c_arg__level);
SEXP savvy_PolicyTreeHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__dr_scores, SEXP c_arg__max_depth, SEXP c_arg__min_leaf_size, SEXP c_arg__max_thresholds);
SEXP savvy_PolicyTreeHandle_predict_action__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for PolyStateHandle
SEXP savvy_PolyStateHandle_details__ffi(SEXP self__);
SEXP savvy_PolyStateHandle_eval__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_PolyStateHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__degree, SEXP c_arg__raw);

// methods and associated functions for PostResultHandle
SEXP savvy_PostResultHandle_conf_high__ffi(SEXP self__);
SEXP savvy_PostResultHandle_conf_low__ffi(SEXP self__);
SEXP savvy_PostResultHandle_confint__ffi(SEXP self__);
SEXP savvy_PostResultHandle_estimates__ffi(SEXP self__);
SEXP savvy_PostResultHandle_metadata__ffi(SEXP self__);
SEXP savvy_PostResultHandle_n_rows__ffi(SEXP self__);
SEXP savvy_PostResultHandle_p_values__ffi(SEXP self__);
SEXP savvy_PostResultHandle_row_names__ffi(SEXP self__);
SEXP savvy_PostResultHandle_statistics__ffi(SEXP self__);
SEXP savvy_PostResultHandle_std_errors__ffi(SEXP self__);
SEXP savvy_PostResultHandle_summary_text__ffi(SEXP self__);
SEXP savvy_PostResultHandle_tidy_list__ffi(SEXP self__);
SEXP savvy_PostResultHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for PostTargetHandle
SEXP savvy_PostTargetHandle_avg_comparisons__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__contrast, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__shift, SEXP c_arg__by, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset);
SEXP savvy_PostTargetHandle_avg_predictions__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__by, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset);
SEXP savvy_PostTargetHandle_avg_slopes__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__kind, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__by, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset);
SEXP savvy_PostTargetHandle_comparisons__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__contrast, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__shift, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset, SEXP c_arg__compute_vcov);
SEXP savvy_PostTargetHandle_datagrid__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__mode, SEXP c_arg__missing, SEXP c_arg__return_weights, SEXP c_arg__overrides, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__categorical_columns);
SEXP savvy_PostTargetHandle_from_aft__ffi(SEXP c_arg__handle);
SEXP savvy_PostTargetHandle_from_cox__ffi(SEXP c_arg__handle);
SEXP savvy_PostTargetHandle_from_feglm__ffi(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_PostTargetHandle_from_fenegbin__ffi(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_PostTargetHandle_from_feols__ffi(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_PostTargetHandle_from_glm__ffi(SEXP c_arg__handle);
SEXP savvy_PostTargetHandle_from_iv__ffi(SEXP c_arg__handle);
SEXP savvy_PostTargetHandle_from_ols__ffi(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__x_mat);
SEXP savvy_PostTargetHandle_from_post__ffi(SEXP c_arg__handle);
SEXP savvy_PostTargetHandle_hypotheses__ffi(SEXP self__, SEXP c_arg__expressions, SEXP c_arg__conf_level, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence);
SEXP savvy_PostTargetHandle_predictions__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset, SEXP c_arg__compute_vcov);
SEXP savvy_PostTargetHandle_slopes__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__kind, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset, SEXP c_arg__compute_vcov);

// methods and associated functions for ProbabilisticPcaHandle
SEXP savvy_ProbabilisticPcaHandle_covariance__ffi(SEXP self__);
SEXP savvy_ProbabilisticPcaHandle_details__ffi(SEXP self__);
SEXP savvy_ProbabilisticPcaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_components);
SEXP savvy_ProbabilisticPcaHandle_transform__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for QdaHandle
SEXP savvy_QdaHandle_details__ffi(SEXP self__);
SEXP savvy_QdaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__class_labels, SEXP c_arg__reg_param);
SEXP savvy_QdaHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_QdaHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for RLearnerHandle
SEXP savvy_RLearnerHandle_details__ffi(SEXP self__);
SEXP savvy_RLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_RLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__model_tau, SEXP c_arg__n_folds, SEXP c_arg__seed);

// methods and associated functions for RandomForestClfHandle
SEXP savvy_RandomForestClfHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_RandomForestClfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__max_depth, SEXP c_arg__min_samples_leaf, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__criterion, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights);
SEXP savvy_RandomForestClfHandle_info__ffi(SEXP self__);
SEXP savvy_RandomForestClfHandle_oob_predictions__ffi(SEXP self__);
SEXP savvy_RandomForestClfHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for RandomForestRegHandle
SEXP savvy_RandomForestRegHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_RandomForestRegHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__max_depth, SEXP c_arg__min_samples_leaf, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights);
SEXP savvy_RandomForestRegHandle_info__ffi(SEXP self__);
SEXP savvy_RandomForestRegHandle_oob_predictions__ffi(SEXP self__);
SEXP savvy_RandomForestRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for RandomizedPcaHandle
SEXP savvy_RandomizedPcaHandle_details__ffi(SEXP self__);
SEXP savvy_RandomizedPcaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_components, SEXP c_arg__n_oversamples, SEXP c_arg__n_power_iter, SEXP c_arg__seed);
SEXP savvy_RandomizedPcaHandle_inverse_transform__ffi(SEXP self__, SEXP c_arg__scores);
SEXP savvy_RandomizedPcaHandle_transform__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for RidgeLearnerHandle
SEXP savvy_RidgeLearnerHandle_coef__ffi(SEXP self__);
SEXP savvy_RidgeLearnerHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__criterion, SEXP c_arg__fit_intercept, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_RidgeLearnerHandle_info__ffi(SEXP self__);
SEXP savvy_RidgeLearnerHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for RoystonParmarHandle
SEXP savvy_RoystonParmarHandle_coef__ffi(SEXP self__);
SEXP savvy_RoystonParmarHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_RoystonParmarHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_RoystonParmarHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_RoystonParmarHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__df, SEXP c_arg__scale, SEXP c_arg__level, SEXP c_arg__x, SEXP c_arg__col_names);
SEXP savvy_RoystonParmarHandle_predict_hazard__ffi(SEXP self__, SEXP c_arg__times, SEXP c_arg__x_new);
SEXP savvy_RoystonParmarHandle_predict_survival__ffi(SEXP self__, SEXP c_arg__times, SEXP c_arg__x_new);
SEXP savvy_RoystonParmarHandle_summary_text__ffi(SEXP self__);
SEXP savvy_RoystonParmarHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for SLearnerHandle
SEXP savvy_SLearnerHandle_ate__ffi(SEXP self__);
SEXP savvy_SLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_SLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_overall, SEXP c_arg__seed);

// methods and associated functions for SparseLinearDmlHandle
SEXP savvy_SparseLinearDmlHandle_coef__ffi(SEXP self__);
SEXP savvy_SparseLinearDmlHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_SparseLinearDmlHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_SparseLinearDmlHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_SparseLinearDmlHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__n_folds, SEXP c_arg__fit_intercept, SEXP c_arg__debiased_folds, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_controls, SEXP c_arg__lambda_init, SEXP c_arg__lambda_nodewise);
SEXP savvy_SparseLinearDmlHandle_lasso_coef__ffi(SEXP self__);
SEXP savvy_SparseLinearDmlHandle_predict_effect__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__se_fit, SEXP c_arg__level);
SEXP savvy_SparseLinearDmlHandle_summary_text__ffi(SEXP self__);
SEXP savvy_SparseLinearDmlHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for SparsePcaHandle
SEXP savvy_SparsePcaHandle_details__ffi(SEXP self__);
SEXP savvy_SparsePcaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_components, SEXP c_arg__alpha, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_SparsePcaHandle_transform__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for SplineGamClfHandle
SEXP savvy_SplineGamClfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_SplineGamClfHandle_info__ffi(SEXP self__);
SEXP savvy_SplineGamClfHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for SplineGamRegHandle
SEXP savvy_SplineGamRegHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_SplineGamRegHandle_info__ffi(SEXP self__);
SEXP savvy_SplineGamRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for StudentTCopulaHandle
SEXP savvy_StudentTCopulaHandle_details__ffi(SEXP self__);
SEXP savvy_StudentTCopulaHandle_fit__ffi(SEXP c_arg__u);
SEXP savvy_StudentTCopulaHandle_log_pdf__ffi(SEXP self__, SEXP c_arg__u);
SEXP savvy_StudentTCopulaHandle_new_copula__ffi(SEXP c_arg__corr, SEXP c_arg__df);
SEXP savvy_StudentTCopulaHandle_sample__ffi(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_StudentTCopulaHandle_total_log_likelihood__ffi(SEXP self__, SEXP c_arg__u);

// methods and associated functions for TLearnerHandle
SEXP savvy_TLearnerHandle_ate__ffi(SEXP self__);
SEXP savvy_TLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_TLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_0, SEXP c_arg__model_1, SEXP c_arg__seed);

// methods and associated functions for VineCopulaHandle
SEXP savvy_VineCopulaHandle_details__ffi(SEXP self__);
SEXP savvy_VineCopulaHandle_fit__ffi(SEXP c_arg__u, SEXP c_arg__structure, SEXP c_arg__criterion, SEXP c_arg__families);
SEXP savvy_VineCopulaHandle_log_pdf__ffi(SEXP self__, SEXP c_arg__u);
SEXP savvy_VineCopulaHandle_sample__ffi(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_VineCopulaHandle_total_log_likelihood__ffi(SEXP self__, SEXP c_arg__u);

// methods and associated functions for XLearnerHandle
SEXP savvy_XLearnerHandle_ate__ffi(SEXP self__);
SEXP savvy_XLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_XLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_0, SEXP c_arg__model_1, SEXP c_arg__cate_0, SEXP c_arg__cate_1, SEXP c_arg__propensity_model, SEXP c_arg__seed);
