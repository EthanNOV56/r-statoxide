SEXP savvy_rs_autodiff_ode_rk45_adjoint__ffi(SEXP c_arg__rhs, SEXP c_arg__t0, SEXP c_arg__y0, SEXP c_arg__theta, SEXP c_arg__t_obs, SEXP c_arg__adj_y_obs, SEXP c_arg__fd_eps, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_steps, SEXP c_arg__min_step, SEXP c_arg__safety, SEXP c_arg__fac_min, SEXP c_arg__fac_max, SEXP c_arg__jac_y, SEXP c_arg__jac_theta, SEXP c_arg__init_step, SEXP c_arg__max_step);
SEXP savvy_rs_autodiff_ode_rk45_forward_sens__ffi(SEXP c_arg__rhs, SEXP c_arg__t0, SEXP c_arg__y0, SEXP c_arg__theta, SEXP c_arg__t_obs, SEXP c_arg__fd_eps, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_steps, SEXP c_arg__min_step, SEXP c_arg__safety, SEXP c_arg__fac_min, SEXP c_arg__fac_max, SEXP c_arg__sens_in_error_control, SEXP c_arg__jac_y, SEXP c_arg__jac_theta, SEXP c_arg__init_step, SEXP c_arg__max_step);
SEXP savvy_rs_autodiff_quad_gk15__ffi(SEXP c_arg__func, SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_autodiff_quad_gk15_adaptive__ffi(SEXP c_arg__func, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_subdivisions, SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_bayes_bfmi_per_chain__ffi(SEXP c_arg__energies);
SEXP savvy_rs_bayes_compare_models__ffi(SEXP c_arg__models, SEXP c_arg__method, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_bayes_ess_adjusted_bh_test_draws__ffi(SEXP c_arg__idata, SEXP c_arg__reference, SEXP c_arg__q, SEXP c_arg__max_r_hat, SEXP c_arg__min_ess, SEXP c_arg__param_names);
SEXP savvy_rs_bayes_ess_adjusted_bh_test_moments__ffi(SEXP c_arg__idata, SEXP c_arg__ref_names, SEXP c_arg__ref_means, SEXP c_arg__ref_sds, SEXP c_arg__ref_mean_mcse, SEXP c_arg__ref_second_moment_mcse, SEXP c_arg__q, SEXP c_arg__max_r_hat, SEXP c_arg__min_ess);
SEXP savvy_rs_bayes_ess_bulk__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_ess_tail__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_eti__ffi(SEXP c_arg__samples, SEXP c_arg__prob);
SEXP savvy_rs_bayes_exact_gp_lml_and_grad__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__jitter);
SEXP savvy_rs_bayes_factor__ffi(SEXP c_arg__log_z_1, SEXP c_arg__log_z_0);
SEXP savvy_rs_bayes_fit_hierarchical_normal__ffi(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__hdi_prob, SEXP c_arg__seed, SEXP c_arg__max_rank);
SEXP savvy_rs_bayes_hdi__ffi(SEXP c_arg__samples, SEXP c_arg__prob);
SEXP savvy_rs_bayes_hierarchical_normal_model__ffi(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale);
SEXP savvy_rs_bayes_hsgp_rq_spectral_density_quad__ffi(SEXP c_arg__omega, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__alpha);
SEXP savvy_rs_bayes_hsgp_spectral_density__ffi(SEXP c_arg__kernel, SEXP c_arg__omega, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__alpha);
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
SEXP savvy_rs_bayes_quasiseparable_gp1d_lml_and_grad__ffi(SEXP c_arg__t, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance);
SEXP savvy_rs_bayes_rhat__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_sample_discrete_gibbs__ffi(SEXP c_arg__domains, SEXP c_arg__logp_conditional, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_sweeps_per_draw, SEXP c_arg__kernel, SEXP c_arg__scan_order, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__init);
SEXP savvy_rs_bayes_savage_dickey_bf__ffi(SEXP c_arg__posterior_draws, SEXP c_arg__prior_density_at_null, SEXP c_arg__null_value);
SEXP savvy_rs_bayes_sbc_check__ffi(SEXP c_arg__prior_draws_list, SEXP c_arg__posterior_draws_list, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__n_post_draws);
SEXP savvy_rs_bayes_sbc_from_draws__ffi(SEXP c_arg__prior_draws, SEXP c_arg__posterior_draws, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__n_post_draws);
SEXP savvy_rs_bayes_sbc_from_ranks__ffi(SEXP c_arg__ranks, SEXP c_arg__max_rank, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__param_names);
SEXP savvy_rs_bayes_sparse_gp_objective_and_grad__ffi(SEXP c_arg__x, SEXP c_arg__z, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__method, SEXP c_arg__jitter);
SEXP savvy_rs_bayes_waic__ffi(SEXP c_arg__log_lik);
SEXP savvy_rs_causal_attribute_anomalies__ffi(SEXP c_arg__scm, SEXP c_arg__target, SEXP c_arg__anomalous_row, SEXP c_arg__columns, SEXP c_arg__scorer, SEXP c_arg__n_background, SEXP c_arg__n_permutations, SEXP c_arg__seed);
SEXP savvy_rs_causal_benchmark_confounder_from_stats__ffi(SEXP c_arg__estimate, SEXP c_arg__se, SEXP c_arg__df, SEXP c_arg__r2_dxj, SEXP c_arg__r2_yxj_d, SEXP c_arg__k_d, SEXP c_arg__k_y, SEXP c_arg__q, SEXP c_arg__level);
SEXP savvy_rs_causal_blp_test__ffi(SEXP c_arg__y_tilde, SEXP c_arg__t_tilde, SEXP c_arg__cate_hat, SEXP c_arg__level);
SEXP savvy_rs_causal_bootstrap_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_ci_test__ffi(SEXP c_arg__x, SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__test, SEXP c_arg__num_f, SEXP c_arg__seed, SEXP c_arg__cond, SEXP c_arg__gamma);
SEXP savvy_rs_causal_cinelli_hazlett_sensitivity__ffi(SEXP c_arg__estimate, SEXP c_arg__se, SEXP c_arg__df, SEXP c_arg__r2_dz, SEXP c_arg__r2_yz_dx, SEXP c_arg__q, SEXP c_arg__level);
SEXP savvy_rs_causal_covariate_balance_smd__ffi(SEXP c_arg__x, SEXP c_arg__treat, SEXP c_arg__weights);
SEXP savvy_rs_causal_crump_overlap_mask__ffi(SEXP c_arg__propensity, SEXP c_arg__trim_tol);
SEXP savvy_rs_causal_data_subset_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__subset_fraction, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_distribution_change_attribution__ffi(SEXP c_arg__scm_old, SEXP c_arg__scm_new, SEXP c_arg__target, SEXP c_arg__metric, SEXP c_arg__n_samples, SEXP c_arg__n_permutations, SEXP c_arg__seed, SEXP c_arg__fdr_alpha);
SEXP savvy_rs_causal_dml_sensitivity_bounds__ffi(SEXP c_arg__theta, SEXP c_arg__psi, SEXP c_arg__psi_a, SEXP c_arg__sigma2, SEXP c_arg__nu2, SEXP c_arg__psi_sigma2, SEXP c_arg__psi_nu2, SEXP c_arg__cf_y, SEXP c_arg__cf_d, SEXP c_arg__rho, SEXP c_arg__level, SEXP c_arg__null_hypothesis, SEXP c_arg__riesz_rep, SEXP c_arg__clusters);
SEXP savvy_rs_causal_dummy_outcome_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_e_value__ffi(SEXP c_arg__estimate, SEXP c_arg__scale, SEXP c_arg__ci_bound);
SEXP savvy_rs_causal_gates_test__ffi(SEXP c_arg__dr_scores, SEXP c_arg__cate_hat, SEXP c_arg__n_groups, SEXP c_arg__level);
SEXP savvy_rs_causal_intrinsic_causal_influence__ffi(SEXP c_arg__scm, SEXP c_arg__target, SEXP c_arg__metric, SEXP c_arg__n_base, SEXP c_arg__n_rand, SEXP c_arg__n_permutations, SEXP c_arg__seed);
SEXP savvy_rs_causal_multiplier_bootstrap__ffi(SEXP c_arg__estimates, SEXP c_arg__psi, SEXP c_arg__psi_a, SEXP c_arg__n_boot, SEXP c_arg__method, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_rs_causal_orientation_f1__ffi(SEXP c_arg__est_ep, SEXP c_arg__truth_ep);
SEXP savvy_rs_causal_placebo_treatment_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_process_propensity__ffi(SEXP c_arg__e_raw, SEXP c_arg__d, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__folds);
SEXP savvy_rs_causal_random_common_cause_refuter__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds);
SEXP savvy_rs_causal_skeleton_f1__ffi(SEXP c_arg__est_ep, SEXP c_arg__truth_ep);
SEXP savvy_rs_causal_structural_hamming_distance__ffi(SEXP c_arg__est_ep, SEXP c_arg__truth_ep);
SEXP savvy_rs_causal_uplift_qini_autoc__ffi(SEXP c_arg__dr_scores, SEXP c_arg__cate_hat, SEXP c_arg__level);
SEXP savvy_rs_causal_varsortability__ffi(SEXP c_arg__x, SEXP c_arg__directed_adj);
SEXP savvy_rs_dist_bijector_forward__ffi(SEXP c_arg__kind, SEXP c_arg__z, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__dim);
SEXP savvy_rs_dist_bijector_inverse__ffi(SEXP c_arg__kind, SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__dim);
SEXP savvy_rs_dist_chisq_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_chisq_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__log_p);
SEXP savvy_rs_dist_chisq_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_eval_censored__ffi(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__x, SEXP c_arg__lo, SEXP c_arg__hi, SEXP c_arg__probs);
SEXP savvy_rs_dist_eval_continuous__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__x, SEXP c_arg__probs);
SEXP savvy_rs_dist_eval_discrete__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__k, SEXP c_arg__probs);
SEXP savvy_rs_dist_eval_mixture__ffi(SEXP c_arg__components, SEXP c_arg__weights, SEXP c_arg__x, SEXP c_arg__probs);
SEXP savvy_rs_dist_eval_multivariate__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__x);
SEXP savvy_rs_dist_eval_truncated__ffi(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__lo, SEXP c_arg__hi, SEXP c_arg__x, SEXP c_arg__probs);
SEXP savvy_rs_dist_f_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_f_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__log_p);
SEXP savvy_rs_dist_f_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_lkj_log_normalizer__ffi(SEXP c_arg__dim, SEXP c_arg__eta);
SEXP savvy_rs_dist_norm_cdf__ffi(SEXP c_arg__q, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_norm_pdf__ffi(SEXP c_arg__x, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__log_p);
SEXP savvy_rs_dist_norm_ppf__ffi(SEXP c_arg__p, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_sample_censored__ffi(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__n, SEXP c_arg__seed, SEXP c_arg__lo, SEXP c_arg__hi);
SEXP savvy_rs_dist_sample_continuous__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_rs_dist_sample_discrete__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_rs_dist_sample_mixture__ffi(SEXP c_arg__components, SEXP c_arg__weights, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_rs_dist_sample_multivariate__ffi(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_rs_dist_sample_truncated__ffi(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__lo, SEXP c_arg__hi, SEXP c_arg__n, SEXP c_arg__seed);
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
SEXP savvy_rs_infer_pool_rubin_d1__ffi(SEXP c_arg__q_mat, SEXP c_arg__u_list, SEXP c_arg__alpha, SEXP c_arg__null_vec, SEXP c_arg__df_com);
SEXP savvy_rs_infer_pool_rubin_d2__ffi(SEXP c_arg__d_stats, SEXP c_arg__k);
SEXP savvy_rs_infer_pool_rubin_d2_estimate_vecs__ffi(SEXP c_arg__vecs, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null_vec, SEXP c_arg__psd_policy, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_rs_infer_pool_rubin_estimate_vecs__ffi(SEXP c_arg__vecs, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__df_com, SEXP c_arg__psd_policy, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_rs_infer_pool_rubin_estimates__ffi(SEXP c_arg__batch, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__df_com, SEXP c_arg__psd_policy, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule);
SEXP savvy_rs_infer_pool_rubin_multivar__ffi(SEXP c_arg__q_mat, SEXP c_arg__u_list, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__names, SEXP c_arg__df_com);
SEXP savvy_rs_infer_pool_rubin_scalar__ffi(SEXP c_arg__q, SEXP c_arg__u, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__df_com);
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
SEXP savvy_rs_multivar_bivariate_normal_cdf__ffi(SEXP c_arg__h, SEXP c_arg__k, SEXP c_arg__rho);
SEXP savvy_rs_multivar_box_m__ffi(SEXP c_arg__groups_list);
SEXP savvy_rs_multivar_coda_aitchison_center__ffi(SEXP c_arg__x, SEXP c_arg__kappa);
SEXP savvy_rs_multivar_coda_aitchison_distance__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_multivar_coda_alr__ffi(SEXP c_arg__x, SEXP c_arg__ref_idx);
SEXP savvy_rs_multivar_coda_closure__ffi(SEXP c_arg__x, SEXP c_arg__kappa);
SEXP savvy_rs_multivar_coda_clr__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_coda_ilr__ffi(SEXP c_arg__x, SEXP c_arg__basis, SEXP c_arg__sbp);
SEXP savvy_rs_multivar_coda_ilr_basis_matrix__ffi(SEXP c_arg__d, SEXP c_arg__basis, SEXP c_arg__sbp);
SEXP savvy_rs_multivar_coda_inv_alr__ffi(SEXP c_arg__y, SEXP c_arg__kappa, SEXP c_arg__ref_idx);
SEXP savvy_rs_multivar_coda_inv_clr__ffi(SEXP c_arg__z, SEXP c_arg__kappa);
SEXP savvy_rs_multivar_coda_inv_ilr__ffi(SEXP c_arg__v, SEXP c_arg__basis, SEXP c_arg__kappa, SEXP c_arg__sbp);
SEXP savvy_rs_multivar_coda_replace_zeros__ffi(SEXP c_arg__x, SEXP c_arg__detection_limits, SEXP c_arg__kappa);
SEXP savvy_rs_multivar_coda_variation_matrix__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_ewma_cov__ffi(SEXP c_arg__x, SEXP c_arg__half_life, SEXP c_arg__diag_shrinkage);
SEXP savvy_rs_multivar_fast_ica__ffi(SEXP c_arg__x, SEXP c_arg__algorithm, SEXP c_arg__fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_components);
SEXP savvy_rs_multivar_graphical_lasso__ffi(SEXP c_arg__sample_cov, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_multivar_henze_zirkler_test__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_hill_estimator__ffi(SEXP c_arg__data, SEXP c_arg__k);
SEXP savvy_rs_multivar_hotelling_t2_1samp__ffi(SEXP c_arg__x, SEXP c_arg__mu0);
SEXP savvy_rs_multivar_hotelling_t2_2samp__ffi(SEXP c_arg__x1, SEXP c_arg__x2);
SEXP savvy_rs_multivar_lca_blrt__ffi(SEXP c_arg__y, SEXP c_arg__c_null, SEXP c_arg__n_boot, SEXP c_arg__dirichlet_prior, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_categories);
SEXP savvy_rs_multivar_ledoit_wolf__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_ledoit_wolf_low_rank__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_multivar_ledoit_wolf_pairwise_nan__ffi(SEXP c_arg__x, SEXP c_arg__min_periods, SEXP c_arg__ddof, SEXP c_arg__low_overlap);
SEXP savvy_rs_multivar_ledoit_wolf_with_ddof__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_multivar_lpa_blrt__ffi(SEXP c_arg__x, SEXP c_arg__c_null, SEXP c_arg__n_boot, SEXP c_arg__profile, SEXP c_arg__reg_covar, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed);
SEXP savvy_rs_multivar_lr_dif__ffi(SEXP c_arg__responses, SEXP c_arg__focal_mask, SEXP c_arg__dif_type, SEXP c_arg__n_factors, SEXP c_arg__rasch_fixed_slope, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__item_types, SEXP c_arg__n_quad, SEXP c_arg__factor_mask, SEXP c_arg__guessing_prior);
SEXP savvy_rs_multivar_manova__ffi(SEXP c_arg__y, SEXP c_arg__groups);
SEXP savvy_rs_multivar_mantel_haenszel_dif__ffi(SEXP c_arg__responses, SEXP c_arg__focal_mask, SEXP c_arg__yates_correction);
SEXP savvy_rs_multivar_mardia_test__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_mds__ffi(SEXP c_arg__dissimilarities, SEXP c_arg__n_components, SEXP c_arg__method, SEXP c_arg__tie_handling, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__weights);
SEXP savvy_rs_multivar_mean_residual_life__ffi(SEXP c_arg__data, SEXP c_arg__thresholds, SEXP c_arg__level);
SEXP savvy_rs_multivar_oas_cov__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_pickands_estimator__ffi(SEXP c_arg__data, SEXP c_arg__k);
SEXP savvy_rs_multivar_polychoric_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__zero_add);
SEXP savvy_rs_multivar_polychoric_matrix__ffi(SEXP c_arg__data, SEXP c_arg__zero_add);
SEXP savvy_rs_multivar_polychoric_matrix_list__ffi(SEXP c_arg__columns, SEXP c_arg__zero_add);
SEXP savvy_rs_multivar_polyserial_corr__ffi(SEXP c_arg__x_cont, SEXP c_arg__y_ord);
SEXP savvy_rs_multivar_pseudo_observations__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_sample_cov_low_rank__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_multivar_sem__ffi(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__estimator, SEXP c_arg__se, SEXP c_arg__std_lv);
SEXP savvy_rs_multivar_sem_fiml__ffi(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__std_lv, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_multivar_sem_wlsmv__ffi(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__std_lv, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_multivar_tetrachoric_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__zero_add);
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
SEXP savvy_rs_panel_el_estimating_eq__ffi(SEXP c_arg__g, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__bartlett);
SEXP savvy_rs_panel_el_mean__ffi(SEXP c_arg__x, SEXP c_arg__mu0, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__bartlett);
SEXP savvy_rs_panel_el_mean_1d__ffi(SEXP c_arg__x, SEXP c_arg__mu0, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__bartlett);
SEXP savvy_rs_panel_el_mean_ci__ffi(SEXP c_arg__x, SEXP c_arg__level, SEXP c_arg__bartlett);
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
SEXP savvy_rs_reg_fixed_x_knockoffs__ffi(SEXP c_arg__x, SEXP c_arg__method, SEXP c_arg__stat, SEXP c_arg__fdr_mode, SEXP c_arg__fdr, SEXP c_arg__fit_intercept, SEXP c_arg__asdp_max_block, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__y);
SEXP savvy_rs_reg_flsa_1d__ffi(SEXP c_arg__y, SEXP c_arg__lambda_1, SEXP c_arg__lambda_2);
SEXP savvy_rs_reg_fraiman_muniz_depth__ffi(SEXP c_arg__curves, SEXP c_arg__grid);
SEXP savvy_rs_reg_goldfeld_quandt_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__split_frac);
SEXP savvy_rs_reg_knockoff_threshold__ffi(SEXP c_arg__w_stats, SEXP c_arg__fdr, SEXP c_arg__mode);
SEXP savvy_rs_reg_likelihood_ratio_test__ffi(SEXP c_arg__ll_full, SEXP c_arg__ll_restricted, SEXP c_arg__df_diff);
SEXP savvy_rs_reg_lowess__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__frac, SEXP c_arg__iters, SEXP c_arg__degree);
SEXP savvy_rs_reg_model_x_knockoffs__ffi(SEXP c_arg__x, SEXP c_arg__method, SEXP c_arg__stat, SEXP c_arg__fdr_mode, SEXP c_arg__fdr, SEXP c_arg__fit_intercept, SEXP c_arg__asdp_max_block, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__y, SEXP c_arg__mu, SEXP c_arg__sigma);
SEXP savvy_rs_reg_modified_band_depth__ffi(SEXP c_arg__curves, SEXP c_arg__grid);
SEXP savvy_rs_reg_ols_influence_diagnostics__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights);
SEXP savvy_rs_reg_quadrature_weights__ffi(SEXP c_arg__grid, SEXP c_arg__rule);
SEXP savvy_rs_reg_ramsey_reset_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_power);
SEXP savvy_rs_reg_register_landmark__ffi(SEXP c_arg__curves, SEXP c_arg__grid, SEXP c_arg__landmarks);
SEXP savvy_rs_reg_register_srvf__ffi(SEXP c_arg__curves, SEXP c_arg__grid, SEXP c_arg__lambda_warp, SEXP c_arg__max_karcher_iter, SEXP c_arg__dp_nbhd, SEXP c_arg__tol);
SEXP savvy_rs_reg_selective_inference_lasso__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lam, SEXP c_arg__sigma, SEXP c_arg__lambda_scale, SEXP c_arg__fit_intercept, SEXP c_arg__alpha, SEXP c_arg__active_tol, SEXP c_arg__kkt_tol, SEXP c_arg__beta_hat);
SEXP savvy_rs_reg_selective_inference_polyhedral__ffi(SEXP c_arg__y, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__eta, SEXP c_arg__sigma, SEXP c_arg__alpha);
SEXP savvy_rs_reg_solve_knockoff_s__ffi(SEXP c_arg__sigma, SEXP c_arg__method, SEXP c_arg__asdp_max_block);
SEXP savvy_rs_reg_solve_ridge_gram__ffi(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lam, SEXP c_arg__non_negative, SEXP c_arg__x_mean, SEXP c_arg__y_mean);
SEXP savvy_rs_reg_solve_ridge_gram_path__ffi(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambdas, SEXP c_arg__non_negative, SEXP c_arg__x_mean, SEXP c_arg__y_mean);
SEXP savvy_rs_reg_theil_sen_1d__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha);
SEXP savvy_rs_reg_white_test__ffi(SEXP c_arg__x, SEXP c_arg__resid);
SEXP savvy_rs_reg_wild_cluster_bootstrap__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__clusters, SEXP c_arg__coef_idx, SEXP c_arg__null_val, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__weight, SEXP c_arg__small_sample_correction);
SEXP savvy_rs_so_info__ffi(void);
SEXP savvy_rs_so_ingest_table_summary__ffi(SEXP c_arg__data, SEXP c_arg__missing);
SEXP savvy_rs_so_version__ffi(void);
SEXP savvy_rs_spatial_bivariate_moran__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed);
SEXP savvy_rs_spatial_csr_envelope__ffi(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__n_sim, SEXP c_arg__rank, SEXP c_arg__summary, SEXP c_arg__correction, SEXP c_arg__process, SEXP c_arg__use_theoretical_mean, SEXP c_arg__seed, SEXP c_arg__window, SEXP c_arg__bandwidth);
SEXP savvy_rs_spatial_geary_c__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed);
SEXP savvy_rs_spatial_getis_ord_g__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed);
SEXP savvy_rs_spatial_getis_ord_gi_star__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__star, SEXP c_arg__self_weight, SEXP c_arg__permutations, SEXP c_arg__seed);
SEXP savvy_rs_spatial_join_counts__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__sampling, SEXP c_arg__permutations, SEXP c_arg__seed, SEXP c_arg__p_black);
SEXP savvy_rs_spatial_lm_tests__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights);
SEXP savvy_rs_spatial_local_moran_lisa__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__conditional, SEXP c_arg__mlvar, SEXP c_arg__permutations, SEXP c_arg__seed, SEXP c_arg__alpha);
SEXP savvy_rs_spatial_log_det__ffi(SEXP c_arg__weights, SEXP c_arg__rho, SEXP c_arg__method, SEXP c_arg__seed, SEXP c_arg__order, SEXP c_arg__n_probes);
SEXP savvy_rs_spatial_moran_i__ffi(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed);
SEXP savvy_rs_spatial_pair_correlation_g__ffi(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__correction, SEXP c_arg__window, SEXP c_arg__bandwidth);
SEXP savvy_rs_spatial_ripley_k__ffi(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__correction, SEXP c_arg__window);
SEXP savvy_rs_spatial_ripley_l__ffi(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__correction, SEXP c_arg__window);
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
SEXP savvy_rs_stats_aci_conformal__ffi(SEXP c_arg__cal_scores, SEXP c_arg__test_preds, SEXP c_arg__test_y, SEXP c_arg__alpha, SEXP c_arg__method, SEXP c_arg__gamma, SEXP c_arg__gammas, SEXP c_arg__window_size);
SEXP savvy_rs_stats_adaptive_prediction_sets__ffi(SEXP c_arg__cal_probs, SEXP c_arg__cal_labels, SEXP c_arg__test_probs, SEXP c_arg__alpha, SEXP c_arg__randomized, SEXP c_arg__seed);
SEXP savvy_rs_stats_adjust_pvalues__ffi(SEXP c_arg__pvalues, SEXP c_arg__alpha, SEXP c_arg__method, SEXP c_arg__lambda);
SEXP savvy_rs_stats_adjust_pvalues_dd__ffi(SEXP c_arg__pvalues, SEXP c_arg__alpha, SEXP c_arg__method, SEXP c_arg__lambda);
SEXP savvy_rs_stats_anderson_darling_normal__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_anderson_darling_test__ffi(SEXP c_arg__x, SEXP c_arg__dist);
SEXP savvy_rs_stats_anderson_ksamp__ffi(SEXP c_arg__groups, SEXP c_arg__midrank);
SEXP savvy_rs_stats_anova_oneway__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_ansari_bradley_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_barnard_exact_2x2__ffi(SEXP c_arg__table, SEXP c_arg__alternative, SEXP c_arg__statistic);
SEXP savvy_rs_stats_bartlett_test__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_begg_mazumdar_test__ffi(SEXP c_arg__effects, SEXP c_arg__variances);
SEXP savvy_rs_stats_binomial_test__ffi(SEXP c_arg__k, SEXP c_arg__n, SEXP c_arg__p0, SEXP c_arg__alternative);
SEXP savvy_rs_stats_bootstrap_ci__ffi(SEXP c_arg__data, SEXP c_arg__statistic, SEXP c_arg__n_boot, SEXP c_arg__confidence_level, SEXP c_arg__method, SEXP c_arg__seed, SEXP c_arg__trim);
SEXP savvy_rs_stats_boschloo_exact_2x2__ffi(SEXP c_arg__table, SEXP c_arg__alternative);
SEXP savvy_rs_stats_box_behnken__ffi(SEXP c_arg__k, SEXP c_arg__n_center);
SEXP savvy_rs_stats_boxcox_llf__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_stats_boxcox_transform__ffi(SEXP c_arg__x, SEXP c_arg__lambda, SEXP c_arg__alpha);
SEXP savvy_rs_stats_brunner_munzel__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_bws_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative, SEXP c_arg__seed, SEXP c_arg__n_resamples);
SEXP savvy_rs_stats_c_chart__ffi(SEXP c_arg__counts);
SEXP savvy_rs_stats_centered_discrepancy__ffi(SEXP c_arg__points);
SEXP savvy_rs_stats_central_composite__ffi(SEXP c_arg__k, SEXP c_arg__kind, SEXP c_arg__alpha_rule, SEXP c_arg__n_center, SEXP c_arg__fraction_p, SEXP c_arg__custom_alpha);
SEXP savvy_rs_stats_chatterjee_xi__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_chi2_contingency__ffi(SEXP c_arg__table, SEXP c_arg__correction);
SEXP savvy_rs_stats_chi2_gof__ffi(SEXP c_arg__observed, SEXP c_arg__ddof, SEXP c_arg__expected);
SEXP savvy_rs_stats_circular_mean__ffi(SEXP c_arg__angles);
SEXP savvy_rs_stats_circular_resultant_length__ffi(SEXP c_arg__angles);
SEXP savvy_rs_stats_cochran_q__ffi(SEXP c_arg__binary_matrix);
SEXP savvy_rs_stats_cohens_kappa__ffi(SEXP c_arg__table, SEXP c_arg__weights);
SEXP savvy_rs_stats_corr_matrix__ffi(SEXP c_arg__data);
SEXP savvy_rs_stats_cov_matrix__ffi(SEXP c_arg__data, SEXP c_arg__ddof);
SEXP savvy_rs_stats_covariance__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ddof);
SEXP savvy_rs_stats_cqr_intervals__ffi(SEXP c_arg__cal_y, SEXP c_arg__cal_q_lo, SEXP c_arg__cal_q_hi, SEXP c_arg__test_q_lo, SEXP c_arg__test_q_hi, SEXP c_arg__alpha);
SEXP savvy_rs_stats_cramer_von_mises_1samp__ffi(SEXP c_arg__x, SEXP c_arg__cdf_values);
SEXP savvy_rs_stats_cramer_von_mises_2samp__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_cronbach_alpha__ffi(SEXP c_arg__items, SEXP c_arg__alpha);
SEXP savvy_rs_stats_cupac_lin_ab_test__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__covariates, SEXP c_arg__alpha);
SEXP savvy_rs_stats_cuped_ab_test__ffi(SEXP c_arg__y_ctrl, SEXP c_arg__x_ctrl, SEXP c_arg__y_trt, SEXP c_arg__x_trt, SEXP c_arg__alpha);
SEXP savvy_rs_stats_cusum_chart__ffi(SEXP c_arg__values, SEXP c_arg__k_slack, SEXP c_arg__h_limit, SEXP c_arg__target, SEXP c_arg__sigma);
SEXP savvy_rs_stats_cv_plus_intervals__ffi(SEXP c_arg__oof_residuals, SEXP c_arg__fold_ids, SEXP c_arg__fold_test_preds, SEXP c_arg__alpha);
SEXP savvy_rs_stats_dagostino_pearson__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_delong_covariance_matrix__ffi(SEXP c_arg__labels, SEXP c_arg__scores_mat, SEXP c_arg__direction);
SEXP savvy_rs_stats_delong_roc_ci__ffi(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction, SEXP c_arg__method, SEXP c_arg__alpha);
SEXP savvy_rs_stats_delong_roc_test__ffi(SEXP c_arg__labels_1, SEXP c_arg__scores_1, SEXP c_arg__scores_2, SEXP c_arg__paired, SEXP c_arg__direction, SEXP c_arg__alternative, SEXP c_arg__alpha, SEXP c_arg__labels_2);
SEXP savvy_rs_stats_delong_test_paired__ffi(SEXP c_arg__labels, SEXP c_arg__scores_1, SEXP c_arg__scores_2, SEXP c_arg__direction, SEXP c_arg__alternative, SEXP c_arg__alpha);
SEXP savvy_rs_stats_delong_test_unpaired__ffi(SEXP c_arg__labels_1, SEXP c_arg__scores_1, SEXP c_arg__labels_2, SEXP c_arg__scores_2, SEXP c_arg__direction, SEXP c_arg__alternative, SEXP c_arg__alpha);
SEXP savvy_rs_stats_describe__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_differential_entropy__ffi(SEXP c_arg__x, SEXP c_arg__method, SEXP c_arg__window_length, SEXP c_arg__base);
SEXP savvy_rs_stats_distance_correlation__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_distance_correlation_u__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_dunnett_test__ffi(SEXP c_arg__treatments, SEXP c_arg__control, SEXP c_arg__alternative);
SEXP savvy_rs_stats_ecdf__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_egger_test__ffi(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__model, SEXP c_arg__method, SEXP c_arg__alpha);
SEXP savvy_rs_stats_enbpi_intervals__ffi(SEXP c_arg__y_train, SEXP c_arg__in_bag_counts, SEXP c_arg__boot_train_preds, SEXP c_arg__boot_test_preds, SEXP c_arg__alpha, SEXP c_arg__aggregation, SEXP c_arg__symmetric, SEXP c_arg__stride, SEXP c_arg__y_test, SEXP c_arg__window_size);
SEXP savvy_rs_stats_energy_distance_1d__ffi(SEXP c_arg__u, SEXP c_arg__v, SEXP c_arg__u_weights, SEXP c_arg__v_weights);
SEXP savvy_rs_stats_energy_distance_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_permutations, SEXP c_arg__seed);
SEXP savvy_rs_stats_epps_singleton_2samp__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__t);
SEXP savvy_rs_stats_evaluate_spc_rules__ffi(SEXP c_arg__values, SEXP c_arg__center, SEXP c_arg__sigma, SEXP c_arg__preset);
SEXP savvy_rs_stats_ewma_chart__ffi(SEXP c_arg__values, SEXP c_arg__lambda, SEXP c_arg__l_factor, SEXP c_arg__target, SEXP c_arg__sigma);
SEXP savvy_rs_stats_expand_design_model__ffi(SEXP c_arg__factors, SEXP c_arg__model);
SEXP savvy_rs_stats_f_test_var__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_fisher_exact_2x2__ffi(SEXP c_arg__table, SEXP c_arg__alternative);
SEXP savvy_rs_stats_fleiss_kappa__ffi(SEXP c_arg__ratings);
SEXP savvy_rs_stats_fligner_killeen_test__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_fractional_factorial__ffi(SEXP c_arg__k, SEXP c_arg__p, SEXP c_arg__generators);
SEXP savvy_rs_stats_friedman_test__ffi(SEXP c_arg__blocks);
SEXP savvy_rs_stats_full_factorial__ffi(SEXP c_arg__levels);
SEXP savvy_rs_stats_full_factorial_2level__ffi(SEXP c_arg__k);
SEXP savvy_rs_stats_gage_rr_anova__ffi(SEXP c_arg__measurements, SEXP c_arg__n_parts, SEXP c_arg__n_operators, SEXP c_arg__n_replicates, SEXP c_arg__alpha_interaction);
SEXP savvy_rs_stats_games_howell__ffi(SEXP c_arg__groups, SEXP c_arg__alpha);
SEXP savvy_rs_stats_group_sequential_bounds__ffi(SEXP c_arg__info_fracs, SEXP c_arg__alpha, SEXP c_arg__spending);
SEXP savvy_rs_stats_hotelling_t2_chart__ffi(SEXP c_arg__data, SEXP c_arg__subgroup_size, SEXP c_arg__phase, SEXP c_arg__alpha, SEXP c_arg__reference_data);
SEXP savvy_rs_stats_hsic__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma_x, SEXP c_arg__sigma_y);
SEXP savvy_rs_stats_huber_location__ffi(SEXP c_arg__x, SEXP c_arg__c, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_stats_i_mr_chart__ffi(SEXP c_arg__values);
SEXP savvy_rs_stats_icc__ffi(SEXP c_arg__ratings, SEXP c_arg__icc_type, SEXP c_arg__alpha);
SEXP savvy_rs_stats_iqr__ffi(SEXP c_arg__x, SEXP c_arg__method);
SEXP savvy_rs_stats_jackknife__ffi(SEXP c_arg__data, SEXP c_arg__statistic, SEXP c_arg__trim);
SEXP savvy_rs_stats_jackknife_plus_after_bootstrap__ffi(SEXP c_arg__y_train, SEXP c_arg__in_bag_counts, SEXP c_arg__boot_train_preds, SEXP c_arg__boot_test_preds, SEXP c_arg__alpha, SEXP c_arg__aggregation);
SEXP savvy_rs_stats_jackknife_plus_intervals__ffi(SEXP c_arg__loo_residuals, SEXP c_arg__loo_test_preds, SEXP c_arg__alpha);
SEXP savvy_rs_stats_jarque_bera__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_jonckheere_terpstra_test__ffi(SEXP c_arg__groups, SEXP c_arg__alternative);
SEXP savvy_rs_stats_kendall_tau__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__variant, SEXP c_arg__alternative);
SEXP savvy_rs_stats_krippendorff_alpha__ffi(SEXP c_arg__data, SEXP c_arg__scale);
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
SEXP savvy_rs_stats_meta_analysis_hksj__ffi(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__truncate_q_at_1);
SEXP savvy_rs_stats_mewma_chart__ffi(SEXP c_arg__data, SEXP c_arg__r, SEXP c_arg__mu_0, SEXP c_arg__sigma_0, SEXP c_arg__alpha, SEXP c_arg__h_limit);
SEXP savvy_rs_stats_mmd_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__degree, SEXP c_arg__gamma, SEXP c_arg__coef0, SEXP c_arg__method, SEXP c_arg__n_permutations, SEXP c_arg__seed, SEXP c_arg__sigma);
SEXP savvy_rs_stats_mmd_u2__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__degree, SEXP c_arg__gamma, SEXP c_arg__coef0, SEXP c_arg__sigma);
SEXP savvy_rs_stats_mondrian_aps__ffi(SEXP c_arg__cal_probs, SEXP c_arg__cal_labels, SEXP c_arg__cal_groups, SEXP c_arg__test_probs, SEXP c_arg__test_groups, SEXP c_arg__alpha, SEXP c_arg__randomized, SEXP c_arg__allow_unseen_groups, SEXP c_arg__seed);
SEXP savvy_rs_stats_mondrian_conformal_regression__ffi(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__cal_groups, SEXP c_arg__test_pred, SEXP c_arg__test_groups, SEXP c_arg__alpha, SEXP c_arg__allow_unseen_groups);
SEXP savvy_rs_stats_mood_median_test__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_mood_scale_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_msprt_normal__ffi(SEXP c_arg__diff_mean, SEXP c_arg__diff_var, SEXP c_arg__n, SEXP c_arg__tau_sq, SEXP c_arg__alpha);
SEXP savvy_rs_stats_msprt_stream__ffi(SEXP c_arg__diffs, SEXP c_arg__sigma_sq, SEXP c_arg__tau_sq, SEXP c_arg__alpha);
SEXP savvy_rs_stats_nma__ffi(SEXP c_arg__study_id, SEXP c_arg__treat_1, SEXP c_arg__treat_2, SEXP c_arg__effect, SEXP c_arg__std_error, SEXP c_arg__random_effects, SEXP c_arg__small_values, SEXP c_arg__alpha, SEXP c_arg__tol_multiarm);
SEXP savvy_rs_stats_np_chart__ffi(SEXP c_arg__defects, SEXP c_arg__sample_size);
SEXP savvy_rs_stats_nri_idi__ffi(SEXP c_arg__labels, SEXP c_arg__prob_old, SEXP c_arg__prob_new, SEXP c_arg__alpha, SEXP c_arg__cutoffs);
SEXP savvy_rs_stats_oaxaca_blinder__ffi(SEXP c_arg__x_a, SEXP c_arg__y_a, SEXP c_arg__x_b, SEXP c_arg__y_b, SEXP c_arg__fold, SEXP c_arg__reference, SEXP c_arg__vcov, SEXP c_arg__alpha);
SEXP savvy_rs_stats_odds_ratio_2x2__ffi(SEXP c_arg__table, SEXP c_arg__alpha);
SEXP savvy_rs_stats_ols_1d__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_optimal_design__ffi(SEXP c_arg__candidates, SEXP c_arg__n_runs, SEXP c_arg__criterion, SEXP c_arg__n_starts, SEXP c_arg__max_iter, SEXP c_arg__seed, SEXP c_arg__moment_matrix);
SEXP savvy_rs_stats_optimal_roc_cutoff__ffi(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction, SEXP c_arg__criterion, SEXP c_arg__fp_cost, SEXP c_arg__fn_cost, SEXP c_arg__prevalence);
SEXP savvy_rs_stats_p_chart__ffi(SEXP c_arg__defects, SEXP c_arg__sample_sizes);
SEXP savvy_rs_stats_page_trend_test__ffi(SEXP c_arg__data);
SEXP savvy_rs_stats_partial_auc__ffi(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__range_lo, SEXP c_arg__range_hi, SEXP c_arg__direction, SEXP c_arg__focus, SEXP c_arg__mcclish_correct);
SEXP savvy_rs_stats_partial_correlation__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__controls, SEXP c_arg__alternative);
SEXP savvy_rs_stats_pearson_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_pearson_corr_nan__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_permutation_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__alternative, SEXP c_arg__n_perm, SEXP c_arg__seed);
SEXP savvy_rs_stats_plackett_burman__ffi(SEXP c_arg__k);
SEXP savvy_rs_stats_power_anova_oneway__ffi(SEXP c_arg__k, SEXP c_arg__n_per_group, SEXP c_arg__f, SEXP c_arg__alpha);
SEXP savvy_rs_stats_power_chi2_gof__ffi(SEXP c_arg__n, SEXP c_arg__df, SEXP c_arg__w, SEXP c_arg__alpha);
SEXP savvy_rs_stats_power_correlation__ffi(SEXP c_arg__n, SEXP c_arg__r, SEXP c_arg__alpha, SEXP c_arg__alternative);
SEXP savvy_rs_stats_power_one_sample_mean__ffi(SEXP c_arg__n, SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__alternative);
SEXP savvy_rs_stats_power_paired_mean__ffi(SEXP c_arg__n, SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__alternative);
SEXP savvy_rs_stats_power_two_proportions__ffi(SEXP c_arg__n_per_group, SEXP c_arg__p1, SEXP c_arg__p2, SEXP c_arg__alpha, SEXP c_arg__alternative);
SEXP savvy_rs_stats_power_two_sample_mean__ffi(SEXP c_arg__n_per_group, SEXP c_arg__delta, SEXP c_arg__sigma, SEXP c_arg__alpha, SEXP c_arg__alternative);
SEXP savvy_rs_stats_prc_auc__ffi(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction, SEXP c_arg__method);
SEXP savvy_rs_stats_prc_curve__ffi(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction);
SEXP savvy_rs_stats_process_capability__ffi(SEXP c_arg__data, SEXP c_arg__lsl, SEXP c_arg__usl, SEXP c_arg__alpha, SEXP c_arg__target, SEXP c_arg__sigma_within, SEXP c_arg__df_within);
SEXP savvy_rs_stats_proportion_confint__ffi(SEXP c_arg__count, SEXP c_arg__nobs, SEXP c_arg__alpha, SEXP c_arg__method);
SEXP savvy_rs_stats_proportions_ztest__ffi(SEXP c_arg__count, SEXP c_arg__nobs, SEXP c_arg__alternative, SEXP c_arg__value);
SEXP savvy_rs_stats_qmc_integrate__ffi(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__n_points_pow2, SEXP c_arg__n_replicates, SEXP c_arg__alpha, SEXP c_arg__seed);
SEXP savvy_rs_stats_qmc_scale__ffi(SEXP c_arg__points, SEXP c_arg__lower, SEXP c_arg__upper);
SEXP savvy_rs_stats_qn_scale__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_quantile__ffi(SEXP c_arg__x, SEXP c_arg__q, SEXP c_arg__method);
SEXP savvy_rs_stats_quantile_sorted__ffi(SEXP c_arg__sorted, SEXP c_arg__q, SEXP c_arg__method);
SEXP savvy_rs_stats_quantiles__ffi(SEXP c_arg__x, SEXP c_arg__qs, SEXP c_arg__method);
SEXP savvy_rs_stats_r2_oos__ffi(SEXP c_arg__y_true, SEXP c_arg__y_pred, SEXP c_arg__zero_benchmark);
SEXP savvy_rs_stats_rank_data__ffi(SEXP c_arg__x, SEXP c_arg__method);
SEXP savvy_rs_stats_rank_gauss__ffi(SEXP c_arg__x, SEXP c_arg__method);
SEXP savvy_rs_stats_raps_prediction_sets__ffi(SEXP c_arg__cal_probs, SEXP c_arg__cal_labels, SEXP c_arg__test_probs, SEXP c_arg__alpha, SEXP c_arg__lambda_reg, SEXP c_arg__k_reg, SEXP c_arg__randomized, SEXP c_arg__disallow_zero_sets, SEXP c_arg__seed);
SEXP savvy_rs_stats_ratio_metric_ab_test__ffi(SEXP c_arg__num_ctrl, SEXP c_arg__den_ctrl, SEXP c_arg__num_trt, SEXP c_arg__den_trt, SEXP c_arg__alpha);
SEXP savvy_rs_stats_rayleigh_test__ffi(SEXP c_arg__angles);
SEXP savvy_rs_stats_rcps_threshold__ffi(SEXP c_arg__losses, SEXP c_arg__lambdas, SEXP c_arg__alpha, SEXP c_arg__delta, SEXP c_arg__bound);
SEXP savvy_rs_stats_relative_risk_2x2__ffi(SEXP c_arg__exposed_cases, SEXP c_arg__exposed_total, SEXP c_arg__control_cases, SEXP c_arg__control_total, SEXP c_arg__alpha);
SEXP savvy_rs_stats_rm_anova__ffi(SEXP c_arg__data);
SEXP savvy_rs_stats_roc_curve__ffi(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction);
SEXP savvy_rs_stats_romano_wolf_stepdown__ffi(SEXP c_arg__t_obs, SEXP c_arg__t_boot);
SEXP savvy_rs_stats_runs_test__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_sample_size_anova_oneway__ffi(SEXP c_arg__k, SEXP c_arg__f, SEXP c_arg__alpha, SEXP c_arg__power);
SEXP savvy_rs_stats_sample_size_chi2_gof__ffi(SEXP c_arg__df, SEXP c_arg__w, SEXP c_arg__alpha, SEXP c_arg__power);
SEXP savvy_rs_stats_sample_size_correlation__ffi(SEXP c_arg__r, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative);
SEXP savvy_rs_stats_sample_size_log_rank__ffi(SEXP c_arg__hazard_ratio, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__allocation_ratio, SEXP c_arg__event_prob);
SEXP savvy_rs_stats_sample_size_one_sample_mean__ffi(SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative);
SEXP savvy_rs_stats_sample_size_paired_mean__ffi(SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative);
SEXP savvy_rs_stats_sample_size_two_proportions__ffi(SEXP c_arg__p1, SEXP c_arg__p2, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative);
SEXP savvy_rs_stats_sample_size_two_sample_mean__ffi(SEXP c_arg__delta, SEXP c_arg__sigma, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative);
SEXP savvy_rs_stats_shannon_entropy__ffi(SEXP c_arg__pk, SEXP c_arg__qk, SEXP c_arg__base);
SEXP savvy_rs_stats_shapiro_wilk__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_sign_test__ffi(SEXP c_arg__x, SEXP c_arg__median0, SEXP c_arg__alternative);
SEXP savvy_rs_stats_sinkhorn_divergence__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__cost_ab, SEXP c_arg__cost_aa, SEXP c_arg__cost_bb, SEXP c_arg__reg, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_stats_sinkhorn_ot__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__cost, SEXP c_arg__reg, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_stats_skewness__ffi(SEXP c_arg__x, SEXP c_arg__bias);
SEXP savvy_rs_stats_sn_scale__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_sobol_sensitivity_indices__ffi(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__n_base_pow2, SEXP c_arg__n_boot, SEXP c_arg__alpha, SEXP c_arg__seed);
SEXP savvy_rs_stats_somers_d__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_spc_constants__ffi(SEXP c_arg__n);
SEXP savvy_rs_stats_spearman_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_spearman_corr_from_ranks__ffi(SEXP c_arg__rx, SEXP c_arg__ry);
SEXP savvy_rs_stats_spearman_corr_matrix__ffi(SEXP c_arg__data);
SEXP savvy_rs_stats_spearman_corr_nan__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_stats_split_conformal_regression__ffi(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__test_pred, SEXP c_arg__alpha);
SEXP savvy_rs_stats_statistical_power__ffi(SEXP c_arg__effect, SEXP c_arg__se, SEXP c_arg__alpha);
SEXP savvy_rs_stats_std_dev__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_stats_studentized_range_sf__ffi(SEXP c_arg__q, SEXP c_arg__k, SEXP c_arg__df);
SEXP savvy_rs_stats_t_test_one_sample__ffi(SEXP c_arg__x, SEXP c_arg__mu, SEXP c_arg__alternative);
SEXP savvy_rs_stats_t_test_paired__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_t_test_two_sample__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__var_equal, SEXP c_arg__alternative);
SEXP savvy_rs_stats_tost_1samp__ffi(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high);
SEXP savvy_rs_stats_tost_correlation__ffi(SEXP c_arg__r, SEXP c_arg__n, SEXP c_arg__low, SEXP c_arg__high);
SEXP savvy_rs_stats_tost_ind__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__equal_var);
SEXP savvy_rs_stats_tost_paired__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__low, SEXP c_arg__high);
SEXP savvy_rs_stats_tost_two_proportions__ffi(SEXP c_arg__count1, SEXP c_arg__n1, SEXP c_arg__count2, SEXP c_arg__n2, SEXP c_arg__low, SEXP c_arg__high);
SEXP savvy_rs_stats_trim_and_fill__ffi(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__method, SEXP c_arg__estimator, SEXP c_arg__side, SEXP c_arg__alpha);
SEXP savvy_rs_stats_trimmed_mean__ffi(SEXP c_arg__x, SEXP c_arg__proportion_to_cut);
SEXP savvy_rs_stats_tukey_hsd__ffi(SEXP c_arg__groups, SEXP c_arg__alpha);
SEXP savvy_rs_stats_u_chart__ffi(SEXP c_arg__counts, SEXP c_arg__units);
SEXP savvy_rs_stats_variance__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_stats_wasserstein_1d__ffi(SEXP c_arg__u, SEXP c_arg__v, SEXP c_arg__p, SEXP c_arg__u_weights, SEXP c_arg__v_weights);
SEXP savvy_rs_stats_watson_williams_test__ffi(SEXP c_arg__groups);
SEXP savvy_rs_stats_weighted_conformal_regression__ffi(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__cal_weights, SEXP c_arg__test_pred, SEXP c_arg__test_weights, SEXP c_arg__alpha);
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
SEXP savvy_rs_stats_xbar_r_chart__ffi(SEXP c_arg__subgroups);
SEXP savvy_rs_stats_xbar_s_chart__ffi(SEXP c_arg__subgroups);
SEXP savvy_rs_stats_yeojohnson_llf__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_stats_yeojohnson_transform__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_stats_z_test_1samp__ffi(SEXP c_arg__x, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__alternative);
SEXP savvy_rs_stats_z_test_2samp__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma_x, SEXP c_arg__sigma_y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_zscore__ffi(SEXP c_arg__x, SEXP c_arg__ddof);
SEXP savvy_rs_survey_calibrate_greg__ffi(SEXP c_arg__design, SEXP c_arg__x_aux, SEXP c_arg__pop_totals, SEXP c_arg__cal_fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lower, SEXP c_arg__upper);
SEXP savvy_rs_survey_calibrate_greg_replicates__ffi(SEXP c_arg__rep_design, SEXP c_arg__x_aux, SEXP c_arg__pop_totals, SEXP c_arg__cal_fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lower, SEXP c_arg__upper);
SEXP savvy_rs_survey_coxph__ffi(SEXP c_arg__design, SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__tie_method, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__strata, SEXP c_arg__offset, SEXP c_arg__col_names);
SEXP savvy_rs_survey_glm__ffi(SEXP c_arg__design, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__col_names);
SEXP savvy_rs_survey_glm_formula__ffi(SEXP c_arg__design, SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__missing, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset);
SEXP savvy_rs_survey_km__ffi(SEXP c_arg__design, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__compute_se, SEXP c_arg__alpha);
SEXP savvy_rs_survey_mean__ffi(SEXP c_arg__design, SEXP c_arg__y, SEXP c_arg__deff_wor, SEXP c_arg__alpha, SEXP c_arg__names);
SEXP savvy_rs_survey_post_stratify__ffi(SEXP c_arg__design, SEXP c_arg__strata_post, SEXP c_arg__pop_totals);
SEXP savvy_rs_survey_post_stratify_replicates__ffi(SEXP c_arg__rep_design, SEXP c_arg__strata_post, SEXP c_arg__pop_totals);
SEXP savvy_rs_survey_quantile__ffi(SEXP c_arg__design, SEXP c_arg__y, SEXP c_arg__probs, SEXP c_arg__rule, SEXP c_arg__ci_method, SEXP c_arg__alpha);
SEXP savvy_rs_survey_rake__ffi(SEXP c_arg__design, SEXP c_arg__margins, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_survey_rake_replicates__ffi(SEXP c_arg__rep_design, SEXP c_arg__margins, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_survey_ratio__ffi(SEXP c_arg__design, SEXP c_arg__numerator, SEXP c_arg__denominator, SEXP c_arg__alpha, SEXP c_arg__names);
SEXP savvy_rs_survey_sae_fay_herriot__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__sampling_var, SEXP c_arg__method, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__col_names);
SEXP savvy_rs_survey_total__ffi(SEXP c_arg__design, SEXP c_arg__y, SEXP c_arg__deff_wor, SEXP c_arg__alpha, SEXP c_arg__names);
SEXP savvy_rs_survival_calibration__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__predicted_survival, SEXP c_arg__horizon, SEXP c_arg__method);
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
SEXP savvy_rs_tsa_ardl__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__max_p, SEXP c_arg__max_q, SEXP c_arg__case, SEXP c_arg__criterion, SEXP c_arg__mc_reps, SEXP c_arg__mc_seed, SEXP c_arg__p, SEXP c_arg__q);
SEXP savvy_rs_tsa_bds_test__ffi(SEXP c_arg__x, SEXP c_arg__max_dim, SEXP c_arg__distance, SEXP c_arg__epsilon);
SEXP savvy_rs_tsa_binseg_detect__ffi(SEXP c_arg__data, SEXP c_arg__cost, SEXP c_arg__penalty, SEXP c_arg__min_size, SEXP c_arg__var_floor, SEXP c_arg__clip_exponent, SEXP c_arg__nystrom_threshold, SEXP c_arg__nystrom_rank, SEXP c_arg__max_bkps, SEXP c_arg__gamma);
SEXP savvy_rs_tsa_bipower_variation__ffi(SEXP c_arg__returns);
SEXP savvy_rs_tsa_bk_filter__ffi(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__k);
SEXP savvy_rs_tsa_bns_jump_test__ffi(SEXP c_arg__returns);
SEXP savvy_rs_tsa_bocpd_detect__ffi(SEXP c_arg__y, SEXP c_arg__model, SEXP c_arg__hazard, SEXP c_arg__prune_tol, SEXP c_arg__cp_threshold, SEXP c_arg__mu0, SEXP c_arg__kappa0, SEXP c_arg__alpha0, SEXP c_arg__beta0);
SEXP savvy_rs_tsa_box_pierce_test__ffi(SEXP c_arg__x, SEXP c_arg__lags, SEXP c_arg__model_df);
SEXP savvy_rs_tsa_burg__ffi(SEXP c_arg__x, SEXP c_arg__order, SEXP c_arg__demean);
SEXP savvy_rs_tsa_ccf__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__nlags);
SEXP savvy_rs_tsa_cf_filter__ffi(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__drift);
SEXP savvy_rs_tsa_circular_block_bootstrap__ffi(SEXP c_arg__n, SEXP c_arg__block_len, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_tsa_clark_west_test__ffi(SEXP c_arg__y, SEXP c_arg__y_hat1, SEXP c_arg__y_hat2, SEXP c_arg__horizon);
SEXP savvy_rs_tsa_classical_decompose__ffi(SEXP c_arg__x, SEXP c_arg__period, SEXP c_arg__kind);
SEXP savvy_rs_tsa_cscv_overfitting_test__ffi(SEXP c_arg__scores, SEXP c_arg__n_blocks, SEXP c_arg__metric, SEXP c_arg__ddof, SEXP c_arg__oos_threshold, SEXP c_arg__seed, SEXP c_arg__max_combinations);
SEXP savvy_rs_tsa_dcc_garch__ffi(SEXP c_arg__returns, SEXP c_arg__mean, SEXP c_arg__vol, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__dist, SEXP c_arg__max_iter, SEXP c_arg__o);
SEXP savvy_rs_tsa_df_gls_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);
SEXP savvy_rs_tsa_dfm__ffi(SEXP c_arg__y, SEXP c_arg__n_factors, SEXP c_arg__factor_order, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_tsa_diebold_mariano_test__ffi(SEXP c_arg__e1, SEXP c_arg__e2, SEXP c_arg__horizon, SEXP c_arg__loss, SEXP c_arg__hln_correction, SEXP c_arg__use_bartlett, SEXP c_arg__alternative, SEXP c_arg__power);
SEXP savvy_rs_tsa_engle_granger_test__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);
SEXP savvy_rs_tsa_es_acerbi_szekely_test__ffi(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__es_forecasts, SEXP c_arg__alpha_tail, SEXP c_arg__sim_losses);
SEXP savvy_rs_tsa_es_mcneil_frey_test__ffi(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__es_forecasts, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__scales);
SEXP savvy_rs_tsa_ets__ffi(SEXP c_arg__y, SEXP c_arg__error, SEXP c_arg__trend, SEXP c_arg__seasonal, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__alpha, SEXP c_arg__period);
SEXP savvy_rs_tsa_fit_ccr__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_fit_dols__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__lags, SEXP c_arg__leads, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_fit_fmols__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_forecast_runner__ffi(SEXP c_arg__series, SEXP c_arg__models, SEXP c_arg__horizon, SEXP c_arg__alpha);
SEXP savvy_rs_tsa_garch__ffi(SEXP c_arg__y, SEXP c_arg__mean, SEXP c_arg__vol, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__dist, SEXP c_arg__ar_lags, SEXP c_arg__d_trunc, SEXP c_arg__ewma_lambda, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__forecast_method, SEXP c_arg__forecast_sims, SEXP c_arg__forecast_seed, SEXP c_arg__o, SEXP c_arg__har_lags, SEXP c_arg__exog);
SEXP savvy_rs_tsa_hamilton_filter__ffi(SEXP c_arg__x, SEXP c_arg__h, SEXP c_arg__p);
SEXP savvy_rs_tsa_hannan_rissanen_arma__ffi(SEXP c_arg__y, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__enforce_stability);
SEXP savvy_rs_tsa_hawkes_loglik_grad__ffi(SEXP c_arg__times, SEXP c_arg__t_end, SEXP c_arg__baseline, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__dims);
SEXP savvy_rs_tsa_hawkes_simulate__ffi(SEXP c_arg__baseline, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__t_end, SEXP c_arg__max_events, SEXP c_arg__seed);
SEXP savvy_rs_tsa_hp_filter__ffi(SEXP c_arg__x, SEXP c_arg__lambda);
SEXP savvy_rs_tsa_is_ar_stationary__ffi(SEXP c_arg__phi);
SEXP savvy_rs_tsa_johansen_test__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__det_order);
SEXP savvy_rs_tsa_kalman_filter__ffi(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__forecast_steps, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov);
SEXP savvy_rs_tsa_kalman_smoother__ffi(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov);
SEXP savvy_rs_tsa_kernel_cpd_detect__ffi(SEXP c_arg__data, SEXP c_arg__penalty, SEXP c_arg__min_size, SEXP c_arg__nystrom_threshold, SEXP c_arg__nystrom_rank, SEXP c_arg__gamma);
SEXP savvy_rs_tsa_kpss_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lags);
SEXP savvy_rs_tsa_ljung_box_test__ffi(SEXP c_arg__x, SEXP c_arg__lags, SEXP c_arg__model_df);
SEXP savvy_rs_tsa_local_projections__ffi(SEXP c_arg__y, SEXP c_arg__shock, SEXP c_arg__max_horizon, SEXP c_arg__lags, SEXP c_arg__alpha, SEXP c_arg__controls);
SEXP savvy_rs_tsa_markov_switching__ffi(SEXP c_arg__y, SEXP c_arg__k_regimes, SEXP c_arg__ar_order, SEXP c_arg__switching_variance, SEXP c_arg__max_em_iter, SEXP c_arg__em_tol, SEXP c_arg__polish_lbfgs, SEXP c_arg__lbfgs_max_iter, SEXP c_arg__x);
SEXP savvy_rs_tsa_model_confidence_set__ffi(SEXP c_arg__losses, SEXP c_arg__alpha, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__stat, SEXP c_arg__seed);
SEXP savvy_rs_tsa_moving_block_bootstrap__ffi(SEXP c_arg__n, SEXP c_arg__block_len, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_tsa_mstl_decompose__ffi(SEXP c_arg__x, SEXP c_arg__periods, SEXP c_arg__iterate, SEXP c_arg__robust, SEXP c_arg__seasonal);
SEXP savvy_rs_tsa_pacf__ffi(SEXP c_arg__x, SEXP c_arg__nlags);
SEXP savvy_rs_tsa_pelt_detect__ffi(SEXP c_arg__data, SEXP c_arg__cost, SEXP c_arg__penalty, SEXP c_arg__min_size, SEXP c_arg__var_floor, SEXP c_arg__clip_exponent, SEXP c_arg__nystrom_threshold, SEXP c_arg__nystrom_rank, SEXP c_arg__gamma);
SEXP savvy_rs_tsa_periodogram__ffi(SEXP c_arg__x);
SEXP savvy_rs_tsa_phillips_ouliaris_test__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__test_type, SEXP c_arg__kernel, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_phillips_perron_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lags);
SEXP savvy_rs_tsa_politis_white_block_length__ffi(SEXP c_arg__y);
SEXP savvy_rs_tsa_realized_kernel__ffi(SEXP c_arg__returns, SEXP c_arg__bandwidth);
SEXP savvy_rs_tsa_realized_variance__ffi(SEXP c_arg__returns);
SEXP savvy_rs_tsa_reconcile_forecasts__ffi(SEXP c_arg__s_mat, SEXP c_arg__base_forecasts, SEXP c_arg__method, SEXP c_arg__erm_lambda, SEXP c_arg__residuals, SEXP c_arg__actuals, SEXP c_arg__base_in_sample);
SEXP savvy_rs_tsa_reconcile_permbu__ffi(SEXP c_arg__s_mat, SEXP c_arg__marginal_samples, SEXP c_arg__residuals, SEXP c_arg__seed);
SEXP savvy_rs_tsa_seasonal_naive_forecast__ffi(SEXP c_arg__y, SEXP c_arg__period, SEXP c_arg__steps, SEXP c_arg__alpha);
SEXP savvy_rs_tsa_select_var_order__ffi(SEXP c_arg__y, SEXP c_arg__max_lags, SEXP c_arg__trend);
SEXP savvy_rs_tsa_simulation_smoother__ffi(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__n_draws, SEXP c_arg__seed, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov);
SEXP savvy_rs_tsa_spa_test__ffi(SEXP c_arg__benchmark_loss, SEXP c_arg__model_losses, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__studentized, SEXP c_arg__seed);
SEXP savvy_rs_tsa_stationary_bootstrap__ffi(SEXP c_arg__n, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_tsa_stl_decompose__ffi(SEXP c_arg__x, SEXP c_arg__period, SEXP c_arg__seasonal, SEXP c_arg__seasonal_deg, SEXP c_arg__trend_deg, SEXP c_arg__low_pass_deg, SEXP c_arg__robust, SEXP c_arg__trend, SEXP c_arg__low_pass, SEXP c_arg__inner_iter, SEXP c_arg__outer_iter);
SEXP savvy_rs_tsa_svar__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__trend, SEXP c_arg__ident, SEXP c_arg__irf_steps, SEXP c_arg__fevd_steps, SEXP c_arg__a_mask, SEXP c_arg__b_mask);
SEXP savvy_rs_tsa_theta__ffi(SEXP c_arg__y, SEXP c_arg__period, SEXP c_arg__forecast_steps, SEXP c_arg__alpha);
SEXP savvy_rs_tsa_ucm__ffi(SEXP c_arg__y, SEXP c_arg__level, SEXP c_arg__cycle, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__seasonal);
SEXP savvy_rs_tsa_var__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__trend, SEXP c_arg__forecast_steps, SEXP c_arg__irf_steps, SEXP c_arg__fevd_steps, SEXP c_arg__irf_boot, SEXP c_arg__irf_alpha, SEXP c_arg__irf_seed, SEXP c_arg__granger_pairs);
SEXP savvy_rs_tsa_var_christoffersen_test__ffi(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__alpha_tail);
SEXP savvy_rs_tsa_var_kupiec_test__ffi(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__alpha_tail);
SEXP savvy_rs_tsa_variance_ratio_test__ffi(SEXP c_arg__x, SEXP c_arg__period);
SEXP savvy_rs_tsa_vecm__ffi(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__coint_rank, SEXP c_arg__det_order, SEXP c_arg__forecast_steps);
SEXP savvy_rs_tsa_welch_psd__ffi(SEXP c_arg__x, SEXP c_arg__nperseg, SEXP c_arg__noverlap);
SEXP savvy_rs_tsa_yule_walker__ffi(SEXP c_arg__x, SEXP c_arg__order, SEXP c_arg__adjusted, SEXP c_arg__demean);
SEXP savvy_rs_tsa_zivot_andrews_test__ffi(SEXP c_arg__x, SEXP c_arg__break_kind, SEXP c_arg__lag_rule, SEXP c_arg__trim, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);

// methods and associated functions for AalenAdditiveHandle
SEXP savvy_AalenAdditiveHandle_cumulative_coef_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_AalenAdditiveHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__fit_intercept, SEXP c_arg__weight_kind, SEXP c_arg__allow_rank_deficient_tail, SEXP c_arg__level, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__col_names);
SEXP savvy_AalenAdditiveHandle_info__ffi(SEXP self__);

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

// methods and associated functions for AutoCesHandle
SEXP savvy_AutoCesHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__period, SEXP c_arg__max_iter, SEXP c_arg__seasonality);
SEXP savvy_AutoCesHandle_forecast__ffi(SEXP self__, SEXP c_arg__steps, SEXP c_arg__alpha);
SEXP savvy_AutoCesHandle_to_list__ffi(SEXP self__);

// methods and associated functions for BSplineBasisHandle
SEXP savvy_BSplineBasisHandle_details__ffi(SEXP self__);
SEXP savvy_BSplineBasisHandle_eval__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_BSplineBasisHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__degree, SEXP c_arg__include_intercept);

// methods and associated functions for BamHandle
SEXP savvy_BamHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__method, SEXP c_arg__include_intercept, SEXP c_arg__discrete, SEXP c_arg__chunk_size, SEXP c_arg__n_discrete_bins, SEXP c_arg__tensor_marginal_bins, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__x_param, SEXP c_arg__x_smooth, SEXP c_arg__smooth_terms, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__lambdas, SEXP c_arg__weights, SEXP c_arg__offset, SEXP c_arg__param_names);
SEXP savvy_BamHandle_predict__ffi(SEXP self__, SEXP c_arg__response_scale, SEXP c_arg__x_param_new, SEXP c_arg__x_smooth_new, SEXP c_arg__offset_new);
SEXP savvy_BamHandle_predict_terms__ffi(SEXP self__, SEXP c_arg__x_smooth_new);
SEXP savvy_BamHandle_to_list__ffi(SEXP self__);

// methods and associated functions for BartHandle
SEXP savvy_BartHandle_details__ffi(SEXP self__);
SEXP savvy_BartHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__n_trees, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__thin, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__k, SEXP c_arg__nu, SEXP c_arg__q, SEXP c_arg__numcut, SEXP c_arg__min_leaf_obs, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BartHandle_idata__ffi(SEXP self__);
SEXP savvy_BartHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__alpha, SEXP c_arg__seed);
SEXP savvy_BartHandle_predict_draws__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_BartHandle_predict_mean__ffi(SEXP self__, SEXP c_arg__x_new);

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
SEXP savvy_BayesModelHandle_add_hsgp__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__kernel, SEXP c_arg__n_basis, SEXP c_arg__boundary_factors, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__alpha);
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
SEXP savvy_BayesModelHandle_hsgp_design_matrix__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__x_star);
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
SEXP savvy_BayesModelHandle_observe_hsgp_normal__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__hsgp_name, SEXP c_arg__sigma, SEXP c_arg__y, SEXP c_arg__intercept);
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

// methods and associated functions for CaHandle
SEXP savvy_CaHandle_details__ffi(SEXP self__);
SEXP savvy_CaHandle_fit__ffi(SEXP c_arg__table, SEXP c_arg__n_components);
SEXP savvy_CaHandle_project_supplementary_cols__ffi(SEXP self__, SEXP c_arg__cols);
SEXP savvy_CaHandle_project_supplementary_rows__ffi(SEXP self__, SEXP c_arg__rows);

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
SEXP savvy_CausalGraphHandle_directed_adjacency__ffi(SEXP self__);
SEXP savvy_CausalGraphHandle_endpoint_matrix__ffi(SEXP self__);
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

// methods and associated functions for CompositionalPredHandle
SEXP savvy_CompositionalPredHandle_details__ffi(SEXP self__);
SEXP savvy_CompositionalPredHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x_comp, SEXP c_arg__basis, SEXP c_arg__sbp);
SEXP savvy_CompositionalPredHandle_predict__ffi(SEXP self__, SEXP c_arg__x_comp_new);

// methods and associated functions for CompositionalRegHandle
SEXP savvy_CompositionalRegHandle_details__ffi(SEXP self__);
SEXP savvy_CompositionalRegHandle_fit__ffi(SEXP c_arg__y_comp, SEXP c_arg__x, SEXP c_arg__basis, SEXP c_arg__kappa, SEXP c_arg__sbp);
SEXP savvy_CompositionalRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for CompoundIdataHandle
SEXP savvy_CompoundIdataHandle_continuous__ffi(SEXP self__);
SEXP savvy_CompoundIdataHandle_details__ffi(SEXP self__);
SEXP savvy_CompoundIdataHandle_discrete_param_chains__ffi(SEXP self__, SEXP c_arg__name);
SEXP savvy_CompoundIdataHandle_sample__ffi(SEXP c_arg__continuous_dim, SEXP c_arg__discrete_domains, SEXP c_arg__logp_and_grad_continuous, SEXP c_arg__logp_discrete_conditional, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__discrete_kernel, SEXP c_arg__discrete_scan_order, SEXP c_arg__n_discrete_sweeps, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__continuous_param_names, SEXP c_arg__discrete_param_names, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init_continuous, SEXP c_arg__init_discrete);

// methods and associated functions for ConformalPredictiveSystemHandle
SEXP savvy_ConformalPredictiveSystemHandle_cdf__ffi(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__y, SEXP c_arg__tau);
SEXP savvy_ConformalPredictiveSystemHandle_cdf_bounds__ffi(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__y);
SEXP savvy_ConformalPredictiveSystemHandle_cdf_randomized__ffi(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__y, SEXP c_arg__seed);
SEXP savvy_ConformalPredictiveSystemHandle_fit__ffi(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__test_pred, SEXP c_arg__cal_scales, SEXP c_arg__test_scales);
SEXP savvy_ConformalPredictiveSystemHandle_interval__ffi(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__alpha);
SEXP savvy_ConformalPredictiveSystemHandle_len__ffi(SEXP self__);
SEXP savvy_ConformalPredictiveSystemHandle_quantile__ffi(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__p);
SEXP savvy_ConformalPredictiveSystemHandle_sorted_residuals__ffi(SEXP self__);
SEXP savvy_ConformalPredictiveSystemHandle_test_preds__ffi(SEXP self__);
SEXP savvy_ConformalPredictiveSystemHandle_test_scales__ffi(SEXP self__);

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

// methods and associated functions for CoxnetHandle
SEXP savvy_CoxnetHandle_coefficients_at__ffi(SEXP self__, SEXP c_arg__idx);
SEXP savvy_CoxnetHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__l1_ratio, SEXP c_arg__n_lambdas, SEXP c_arg__ties, SEXP c_arg__standardize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambda_min_ratio, SEXP c_arg__lambdas, SEXP c_arg__penalty_factor, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_CoxnetHandle_info__ffi(SEXP self__);
SEXP savvy_CoxnetHandle_predict_risk_at__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx);
SEXP savvy_CoxnetHandle_predict_survival_at__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx, SEXP c_arg__times);

// methods and associated functions for CvCoxnetHandle
SEXP savvy_CvCoxnetHandle_coefficients_at__ffi(SEXP self__, SEXP c_arg__idx);
SEXP savvy_CvCoxnetHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__l1_ratio, SEXP c_arg__n_lambdas, SEXP c_arg__ties, SEXP c_arg__standardize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambda_min_ratio, SEXP c_arg__lambdas, SEXP c_arg__penalty_factor, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_CvCoxnetHandle_info__ffi(SEXP self__);
SEXP savvy_CvCoxnetHandle_predict_risk_at__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx);
SEXP savvy_CvCoxnetHandle_predict_survival_at__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx, SEXP c_arg__times);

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

// methods and associated functions for DfmMqHandle
SEXP savvy_DfmMqHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__n_factors, SEXP c_arg__factor_order, SEXP c_arg__n_quarterly, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_monthly);
SEXP savvy_DfmMqHandle_forecast__ffi(SEXP self__, SEXP c_arg__steps);
SEXP savvy_DfmMqHandle_to_list__ffi(SEXP self__);

// methods and associated functions for DiscoveryResultHandle
SEXP savvy_DiscoveryResultHandle_details__ffi(SEXP self__);
SEXP savvy_DiscoveryResultHandle_fit_dagma__ffi(SEXP c_arg__x, SEXP c_arg__lambda1, SEXP c_arg__w_threshold, SEXP c_arg__max_iter_per_stage, SEXP c_arg__standardize_inputs, SEXP c_arg__node_names, SEXP c_arg__s_schedule, SEXP c_arg__mu_schedule);
SEXP savvy_DiscoveryResultHandle_fit_direct_lingam__ffi(SEXP c_arg__x, SEXP c_arg__weight_threshold, SEXP c_arg__n_lambdas, SEXP c_arg__standardize_inputs, SEXP c_arg__node_names);
SEXP savvy_DiscoveryResultHandle_fit_fci__ffi(SEXP c_arg__x, SEXP c_arg__ci_test_name, SEXP c_arg__alpha, SEXP c_arg__standardize_inputs, SEXP c_arg__num_f, SEXP c_arg__seed, SEXP c_arg__node_names, SEXP c_arg__max_cond_set, SEXP c_arg__gamma);
SEXP savvy_DiscoveryResultHandle_fit_ges__ffi(SEXP c_arg__x, SEXP c_arg__score, SEXP c_arg__penalty_discount, SEXP c_arg__ess, SEXP c_arg__standardize_inputs, SEXP c_arg__node_names, SEXP c_arg__max_parents);
SEXP savvy_DiscoveryResultHandle_fit_pc__ffi(SEXP c_arg__x, SEXP c_arg__ci_test_name, SEXP c_arg__alpha, SEXP c_arg__standardize_inputs, SEXP c_arg__num_f, SEXP c_arg__seed, SEXP c_arg__node_names, SEXP c_arg__max_cond_set, SEXP c_arg__gamma);
SEXP savvy_DiscoveryResultHandle_summary_text__ffi(SEXP self__);
SEXP savvy_DiscoveryResultHandle_to_causal_graph__ffi(SEXP self__);

// methods and associated functions for DmlAposHandle
SEXP savvy_DmlAposHandle_causal_contrast__ffi(SEXP self__, SEXP c_arg__ref_level);
SEXP savvy_DmlAposHandle_coef__ffi(SEXP self__);
SEXP savvy_DmlAposHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DmlAposHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DmlAposHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_DmlAposHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__levels, SEXP c_arg__trim_threshold, SEXP c_arg__clusters);
SEXP savvy_DmlAposHandle_levels__ffi(SEXP self__);
SEXP savvy_DmlAposHandle_summary_text__ffi(SEXP self__);
SEXP savvy_DmlAposHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for DmlDidMultiHandle
SEXP savvy_DmlDidMultiHandle_aggregate_calendar__ffi(SEXP self__);
SEXP savvy_DmlDidMultiHandle_aggregate_event_study__ffi(SEXP self__);
SEXP savvy_DmlDidMultiHandle_aggregate_group__ffi(SEXP self__);
SEXP savvy_DmlDidMultiHandle_cells__ffi(SEXP self__);
SEXP savvy_DmlDidMultiHandle_coef__ffi(SEXP self__);
SEXP savvy_DmlDidMultiHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DmlDidMultiHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DmlDidMultiHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_DmlDidMultiHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__time_periods, SEXP c_arg__cohorts, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__control_group, SEXP c_arg__pre_period_mode, SEXP c_arg__score, SEXP c_arg__anticipation, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold);
SEXP savvy_DmlDidMultiHandle_summary_text__ffi(SEXP self__);
SEXP savvy_DmlDidMultiHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for DmlExtHandle
SEXP savvy_DmlExtHandle_coef__ffi(SEXP self__);
SEXP savvy_DmlExtHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DmlExtHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DmlExtHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_DmlExtHandle_fit_dml_cvar__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__quantile, SEXP c_arg__treatment_level, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__clusters);
SEXP savvy_DmlExtHandle_fit_dml_lplr__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_m_prob, SEXP c_arg__ml_a, SEXP c_arg__ml_t, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_folds_inner, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters);
SEXP savvy_DmlExtHandle_fit_dml_lpq__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__z, SEXP c_arg__x, SEXP c_arg__quantile, SEXP c_arg__treatment_level, SEXP c_arg__ml_g, SEXP c_arg__ml_m_z, SEXP c_arg__ml_m_d, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__clusters);
SEXP savvy_DmlExtHandle_fit_dml_plpr__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__unit_ids, SEXP c_arg__time_ids, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__transform, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_DmlExtHandle_fit_dml_pq__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__quantile, SEXP c_arg__treatment_level, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__clusters);
SEXP savvy_DmlExtHandle_fit_dml_qte__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__quantiles, SEXP c_arg__method, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__ml_m_d, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__z, SEXP c_arg__trim_threshold, SEXP c_arg__clusters);
SEXP savvy_DmlExtHandle_summary_text__ffi(SEXP self__);
SEXP savvy_DmlExtHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for DrLearnerHandle
SEXP savvy_DrLearnerHandle_details__ffi(SEXP self__);
SEXP savvy_DrLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_DrLearnerHandle_effect_interval__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__level);
SEXP savvy_DrLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__final_model, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__fit_intercept, SEXP c_arg__vcov, SEXP c_arg__n_trees, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_controls);

// methods and associated functions for DynamicDmlHandle
SEXP savvy_DynamicDmlHandle_coef__ffi(SEXP self__);
SEXP savvy_DynamicDmlHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DynamicDmlHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_DynamicDmlHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_DynamicDmlHandle_fit__ffi(SEXP c_arg__y_final, SEXP c_arg__t_seq, SEXP c_arg__x_seq, SEXP c_arg__ml_y, SEXP c_arg__ml_t, SEXP c_arg__fit_intercept, SEXP c_arg__n_folds, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_DynamicDmlHandle_meta__ffi(SEXP self__);
SEXP savvy_DynamicDmlHandle_period_effect__ffi(SEXP self__, SEXP c_arg__period, SEXP c_arg__x0);
SEXP savvy_DynamicDmlHandle_summary_text__ffi(SEXP self__);
SEXP savvy_DynamicDmlHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for ElasticNetLearnerHandle
SEXP savvy_ElasticNetLearnerHandle_coef__ffi(SEXP self__);
SEXP savvy_ElasticNetLearnerHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__use_1se, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_ElasticNetLearnerHandle_info__ffi(SEXP self__);
SEXP savvy_ElasticNetLearnerHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for ExactGpHandle
SEXP savvy_ExactGpHandle_details__ffi(SEXP self__);
SEXP savvy_ExactGpHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__fit_mean, SEXP c_arg__jitter, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__log_param_bounds);
SEXP savvy_ExactGpHandle_kernel__ffi(SEXP self__);
SEXP savvy_ExactGpHandle_predict__ffi(SEXP self__, SEXP c_arg__x_star);
SEXP savvy_ExactGpHandle_predict_cov__ffi(SEXP self__, SEXP c_arg__x_star);
SEXP savvy_ExactGpHandle_summary__ffi(SEXP self__);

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

// methods and associated functions for FosrHandle
SEXP savvy_FosrHandle_fit__ffi(SEXP c_arg__y_curves, SEXP c_arg__x, SEXP c_arg__grid, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__pen_order, SEXP c_arg__fpca_variance_explained, SEXP c_arg__alpha, SEXP c_arg__n_sim_draws, SEXP c_arg__seed);
SEXP savvy_FosrHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_FosrHandle_to_list__ffi(SEXP self__);

// methods and associated functions for FpcaHandle
SEXP savvy_FpcaHandle_fit__ffi(SEXP c_arg__curves, SEXP c_arg__grid, SEXP c_arg__variance_explained, SEXP c_arg__smoothing_lambda, SEXP c_arg__quadrature, SEXP c_arg__n_components);
SEXP savvy_FpcaHandle_project__ffi(SEXP self__, SEXP c_arg__curves);
SEXP savvy_FpcaHandle_reconstruct__ffi(SEXP self__, SEXP c_arg__scores);
SEXP savvy_FpcaHandle_to_list__ffi(SEXP self__);

// methods and associated functions for FusedLassoHandle
SEXP savvy_FusedLassoHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda_1, SEXP c_arg__lambda_2, SEXP c_arg__fit_intercept, SEXP c_arg__solver, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__rho, SEXP c_arg__penalty_matrix);
SEXP savvy_FusedLassoHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_FusedLassoHandle_to_list__ffi(SEXP self__);

// methods and associated functions for GamlssHandle
SEXP savvy_GamlssHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__param_list, SEXP c_arg__family, SEXP c_arg__algorithm, SEXP c_arg__max_outer_iter, SEXP c_arg__max_inner_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__weights);
SEXP savvy_GamlssHandle_gaic__ffi(SEXP self__, SEXP c_arg__penalty_k);
SEXP savvy_GamlssHandle_predict_params__ffi(SEXP self__, SEXP c_arg__designs_list);
SEXP savvy_GamlssHandle_rq_residuals__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__seed);
SEXP savvy_GamlssHandle_to_list__ffi(SEXP self__);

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

// methods and associated functions for GpKernelHandle
SEXP savvy_GpKernelHandle_add__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_GpKernelHandle_ard__ffi(SEXP c_arg__base, SEXP c_arg__length_scales, SEXP c_arg__alpha);
SEXP savvy_GpKernelHandle_constant__ffi(SEXP c_arg__c);
SEXP savvy_GpKernelHandle_cross_gram__ffi(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2);
SEXP savvy_GpKernelHandle_diag__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_GpKernelHandle_eval__ffi(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2);
SEXP savvy_GpKernelHandle_eval_diag_with_grads__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_GpKernelHandle_eval_spatial_grad__ffi(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2);
SEXP savvy_GpKernelHandle_eval_with_grads__ffi(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2);
SEXP savvy_GpKernelHandle_gram__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_GpKernelHandle_linear__ffi(SEXP c_arg__sigma_0);
SEXP savvy_GpKernelHandle_matern12__ffi(SEXP c_arg__length_scale);
SEXP savvy_GpKernelHandle_matern32__ffi(SEXP c_arg__length_scale);
SEXP savvy_GpKernelHandle_matern52__ffi(SEXP c_arg__length_scale);
SEXP savvy_GpKernelHandle_mul__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_GpKernelHandle_n_params__ffi(SEXP self__);
SEXP savvy_GpKernelHandle_pack_log_params__ffi(SEXP self__);
SEXP savvy_GpKernelHandle_param_names__ffi(SEXP self__);
SEXP savvy_GpKernelHandle_periodic__ffi(SEXP c_arg__length_scale, SEXP c_arg__period);
SEXP savvy_GpKernelHandle_rational_quadratic__ffi(SEXP c_arg__length_scale, SEXP c_arg__alpha);
SEXP savvy_GpKernelHandle_rbf__ffi(SEXP c_arg__length_scale);
SEXP savvy_GpKernelHandle_scale__ffi(SEXP self__, SEXP c_arg__variance);
SEXP savvy_GpKernelHandle_white_noise__ffi(SEXP c_arg__variance);
SEXP savvy_GpKernelHandle_with_log_params__ffi(SEXP self__, SEXP c_arg__log_params);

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

// methods and associated functions for GroupLassoHandle
SEXP savvy_GroupLassoHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__lam, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__orthonormalize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__group_weights);
SEXP savvy_GroupLassoHandle_fit_cv__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__orthonormalize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights);
SEXP savvy_GroupLassoHandle_fit_path__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_lambdas, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__orthonormalize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights);
SEXP savvy_GroupLassoHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__linear, SEXP c_arg__which, SEXP c_arg__path_index);
SEXP savvy_GroupLassoHandle_to_list__ffi(SEXP self__);

// methods and associated functions for HaltonSequenceHandle
SEXP savvy_HaltonSequenceHandle_dim__ffi(SEXP self__);
SEXP savvy_HaltonSequenceHandle_fast_forward__ffi(SEXP self__, SEXP c_arg__n);
SEXP savvy_HaltonSequenceHandle_generate__ffi(SEXP self__, SEXP c_arg__n);
SEXP savvy_HaltonSequenceHandle_index__ffi(SEXP self__);
SEXP savvy_HaltonSequenceHandle_new__ffi(SEXP c_arg__dim, SEXP c_arg__scramble, SEXP c_arg__seed);
SEXP savvy_HaltonSequenceHandle_next_point__ffi(SEXP self__);
SEXP savvy_HaltonSequenceHandle_reset__ffi(SEXP self__);

// methods and associated functions for HawkesHandle
SEXP savvy_HawkesHandle_compensator__ffi(SEXP self__, SEXP c_arg__times, SEXP c_arg__dims);
SEXP savvy_HawkesHandle_fit__ffi(SEXP c_arg__times, SEXP c_arg__decay, SEXP c_arg__n_exp, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_restarts, SEXP c_arg__seed, SEXP c_arg__dims, SEXP c_arg__n_dims, SEXP c_arg__t_end, SEXP c_arg__fixed_beta);
SEXP savvy_HawkesHandle_intensity_at__ffi(SEXP self__, SEXP c_arg__query_times, SEXP c_arg__history_times, SEXP c_arg__history_dims);
SEXP savvy_HawkesHandle_ks_goodness_of_fit__ffi(SEXP self__, SEXP c_arg__times, SEXP c_arg__dims);
SEXP savvy_HawkesHandle_log_likelihood_at__ffi(SEXP self__, SEXP c_arg__times, SEXP c_arg__dims, SEXP c_arg__t_end);
SEXP savvy_HawkesHandle_simulate__ffi(SEXP self__, SEXP c_arg__t_end, SEXP c_arg__max_events, SEXP c_arg__seed);
SEXP savvy_HawkesHandle_to_list__ffi(SEXP self__);

// methods and associated functions for HistGbdtClfHandle
SEXP savvy_HistGbdtClfHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_HistGbdtClfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__loss, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__n_classes, SEXP c_arg__weights);
SEXP savvy_HistGbdtClfHandle_info__ffi(SEXP self__);
SEXP savvy_HistGbdtClfHandle_predict_multiclass__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtClfHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtClfHandle_predict_proba_matrix__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtClfHandle_predict_raw__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtClfHandle_predict_raw_matrix__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for HistGbdtRegHandle
SEXP savvy_HistGbdtRegHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_HistGbdtRegHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__loss, SEXP c_arg__huber_delta, SEXP c_arg__quantile_tau, SEXP c_arg__tweedie_variance_power, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__quantiles, SEXP c_arg__weights);
SEXP savvy_HistGbdtRegHandle_info__ffi(SEXP self__);
SEXP savvy_HistGbdtRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtRegHandle_predict_multi__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtRegHandle_predict_multi_raw__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtRegHandle_predict_raw__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for HistGbdtSurvivalHandle
SEXP savvy_HistGbdtSurvivalHandle_c_index__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__times, SEXP c_arg__events, SEXP c_arg__weights);
SEXP savvy_HistGbdtSurvivalHandle_feature_importances__ffi(SEXP self__);
SEXP savvy_HistGbdtSurvivalHandle_fit_aft__ffi(SEXP c_arg__x, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__dist, SEXP c_arg__scale, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__weights);
SEXP savvy_HistGbdtSurvivalHandle_fit_cox__ffi(SEXP c_arg__x, SEXP c_arg__times, SEXP c_arg__events, SEXP c_arg__tie_method, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__weights);
SEXP savvy_HistGbdtSurvivalHandle_info__ffi(SEXP self__);
SEXP savvy_HistGbdtSurvivalHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtSurvivalHandle_predict_raw__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HistGbdtSurvivalHandle_predict_risk__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for HmmHandle
SEXP savvy_HmmHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_states, SEXP c_arg__emission, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_init, SEXP c_arg__init_method, SEXP c_arg__cov_reg, SEXP c_arg__dirichlet_prior, SEXP c_arg__seed, SEXP c_arg__n_symbols, SEXP c_arg__lengths);
SEXP savvy_HmmHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HmmHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_HmmHandle_sample__ffi(SEXP self__, SEXP c_arg__n_steps, SEXP c_arg__seed);
SEXP savvy_HmmHandle_score__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__lengths);
SEXP savvy_HmmHandle_to_list__ffi(SEXP self__);

// methods and associated functions for HsgpFitHandle
SEXP savvy_HsgpFitHandle_details__ffi(SEXP self__);
SEXP savvy_HsgpFitHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__n_basis, SEXP c_arg__boundary_factors, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__isotropic, SEXP c_arg__alpha, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__fit_mean, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__log_param_bounds);
SEXP savvy_HsgpFitHandle_predict__ffi(SEXP self__, SEXP c_arg__x_star);
SEXP savvy_HsgpFitHandle_predict_cov__ffi(SEXP self__, SEXP c_arg__x_star);
SEXP savvy_HsgpFitHandle_summary__ffi(SEXP self__);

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

// methods and associated functions for InferCompareBuilderHandle
SEXP savvy_InferCompareBuilderHandle_add_vcov__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferCompareBuilderHandle_compare_json__ffi(SEXP self__, SEXP c_arg__estimate);
SEXP savvy_InferCompareBuilderHandle_compare_list__ffi(SEXP self__, SEXP c_arg__estimate);
SEXP savvy_InferCompareBuilderHandle_new__ffi(void);
SEXP savvy_InferCompareBuilderHandle_set_bootstrap__ffi(SEXP self__, SEXP c_arg__bootstrap, SEXP c_arg__ci_method);
SEXP savvy_InferCompareBuilderHandle_set_posterior__ffi(SEXP self__, SEXP c_arg__posterior, SEXP c_arg__interval_kind);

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
SEXP savvy_InferEstimateHandle_evidence_json__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateHandle_evidence_list__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateHandle_explain__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateHandle_infer__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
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

// methods and associated functions for InferEstimateVecBuilderHandle
SEXP savvy_InferEstimateVecBuilderHandle_build__ffi(SEXP self__, SEXP c_arg__names);
SEXP savvy_InferEstimateVecBuilderHandle_new__ffi(void);
SEXP savvy_InferEstimateVecBuilderHandle_push__ffi(SEXP self__, SEXP c_arg__est);

// methods and associated functions for InferEstimateVecHandle
SEXP savvy_InferEstimateVecHandle_get__ffi(SEXP self__, SEXP c_arg__index);
SEXP savvy_InferEstimateVecHandle_infer_pointwise__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateVecHandle_joint_wald__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null_scalar, SEXP c_arg__null_vec, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateVecHandle_len__ffi(SEXP self__);
SEXP savvy_InferEstimateVecHandle_linear_contrast__ffi(SEXP self__, SEXP c_arg__weights, SEXP c_arg__label);
SEXP savvy_InferEstimateVecHandle_linear_contrasts__ffi(SEXP self__, SEXP c_arg__contrast_mat, SEXP c_arg__labels);
SEXP savvy_InferEstimateVecHandle_n_root__ffi(SEXP self__);
SEXP savvy_InferEstimateVecHandle_names__ffi(SEXP self__);
SEXP savvy_InferEstimateVecHandle_simultaneous_ci__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__n_draws, SEXP c_arg__seed, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateVecHandle_summary__ffi(SEXP self__);
SEXP savvy_InferEstimateVecHandle_support_len__ffi(SEXP self__);
SEXP savvy_InferEstimateVecHandle_values__ffi(SEXP self__);
SEXP savvy_InferEstimateVecHandle_vcov__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateVecHandle_vcov_report__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferEstimateVecHandle_with_names__ffi(SEXP self__, SEXP c_arg__names);

// methods and associated functions for InferEstimateVecListBuilderHandle
SEXP savvy_InferEstimateVecListBuilderHandle_new__ffi(void);
SEXP savvy_InferEstimateVecListBuilderHandle_push__ffi(SEXP self__, SEXP c_arg__ev);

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
SEXP savvy_InferLogitStageHandle_infer_coefs__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferLogitStageHandle_infer_contrasts__ffi(SEXP self__, SEXP c_arg__contrasts, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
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
SEXP savvy_InferOlsStageHandle_infer_coefs__ffi(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
SEXP savvy_InferOlsStageHandle_infer_contrasts__ffi(SEXP self__, SEXP c_arg__contrasts, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy);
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

// methods and associated functions for InferRubinMultivarHandle
SEXP savvy_InferRubinMultivarHandle_summary__ffi(SEXP self__);
SEXP savvy_InferRubinMultivarHandle_test_d1__ffi(SEXP self__, SEXP c_arg__null);
SEXP savvy_InferRubinMultivarHandle_test_d1_contrast__ffi(SEXP self__, SEXP c_arg__contrast_mat, SEXP c_arg__c0);
SEXP savvy_InferRubinMultivarHandle_to_r__ffi(SEXP self__);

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
SEXP savvy_InferSampleHandle_has_second_cluster__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_has_time_axis__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_mean_column__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_mean_values__ffi(SEXP self__, SEXP c_arg__y);
SEXP savvy_InferSampleHandle_n_clusters__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_n_root__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_n_second_clusters__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_n_selected__ffi(SEXP self__);
SEXP savvy_InferSampleHandle_new_from_ids__ffi(SEXP c_arg__unit_ids, SEXP c_arg__cluster_ids, SEXP c_arg__time_ids, SEXP c_arg__second_cluster_ids);
SEXP savvy_InferSampleHandle_new_from_table__ffi(SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__cluster_col, SEXP c_arg__time_col, SEXP c_arg__second_cluster_col);
SEXP savvy_InferSampleHandle_ols_columns__ffi(SEXP self__, SEXP c_arg__columns, SEXP c_arg__y, SEXP c_arg__term_index, SEXP c_arg__label);
SEXP savvy_InferSampleHandle_ols_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__term, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_ols_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__term_index);
SEXP savvy_InferSampleHandle_prepare_fe_ols_xy__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__drop_singletons, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__fe_groups, SEXP c_arg__weights);
SEXP savvy_InferSampleHandle_resampling_plan__ffi(SEXP self__, SEXP c_arg__scheme, SEXP c_arg__n_replicates, SEXP c_arg__seed, SEXP c_arg__block_length, SEXP c_arg__avg_block_len);
SEXP savvy_InferSampleHandle_residual_mean_column__ffi(SEXP self__, SEXP c_arg__predicted, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask);
SEXP savvy_InferSampleHandle_select_ids__ffi(SEXP self__, SEXP c_arg__unit_ids);
SEXP savvy_InferSampleHandle_verify_table_ids__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col);
SEXP savvy_InferSampleHandle_weighted_mean_values__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);

// methods and associated functions for IntermittentHandle
SEXP savvy_IntermittentHandle_fit_adida__ffi(SEXP c_arg__y);
SEXP savvy_IntermittentHandle_fit_croston_classic__ffi(SEXP c_arg__y, SEXP c_arg__alpha);
SEXP savvy_IntermittentHandle_fit_croston_sba__ffi(SEXP c_arg__y, SEXP c_arg__alpha);
SEXP savvy_IntermittentHandle_fit_imapa__ffi(SEXP c_arg__y);
SEXP savvy_IntermittentHandle_fit_tsb__ffi(SEXP c_arg__y, SEXP c_arg__alpha_d, SEXP c_arg__alpha_p);
SEXP savvy_IntermittentHandle_forecast__ffi(SEXP self__, SEXP c_arg__steps, SEXP c_arg__alpha);
SEXP savvy_IntermittentHandle_to_list__ffi(SEXP self__);

// methods and associated functions for InterventionalTreeShapHandle
SEXP savvy_InterventionalTreeShapHandle_from_gbdt_clf__ffi(SEXP c_arg__model, SEXP c_arg__background);
SEXP savvy_InterventionalTreeShapHandle_from_gbdt_reg__ffi(SEXP c_arg__model, SEXP c_arg__background);
SEXP savvy_InterventionalTreeShapHandle_from_gbdt_survival__ffi(SEXP c_arg__model, SEXP c_arg__background);
SEXP savvy_InterventionalTreeShapHandle_from_rf_clf__ffi(SEXP c_arg__model, SEXP c_arg__background);
SEXP savvy_InterventionalTreeShapHandle_from_rf_reg__ffi(SEXP c_arg__model, SEXP c_arg__background);
SEXP savvy_InterventionalTreeShapHandle_info__ffi(SEXP self__);
SEXP savvy_InterventionalTreeShapHandle_shap_values__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for IsotonicCalibratorHandle
SEXP savvy_IsotonicCalibratorHandle_calibrate__ffi(SEXP self__, SEXP c_arg__scores);
SEXP savvy_IsotonicCalibratorHandle_calibrate_unclipped__ffi(SEXP self__, SEXP c_arg__scores);
SEXP savvy_IsotonicCalibratorHandle_fit__ffi(SEXP c_arg__scores, SEXP c_arg__y, SEXP c_arg__weights);
SEXP savvy_IsotonicCalibratorHandle_info__ffi(SEXP self__);

// methods and associated functions for IsotonicRegressionHandle
SEXP savvy_IsotonicRegressionHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__direction, SEXP c_arg__out_of_bounds, SEXP c_arg__y_min, SEXP c_arg__y_max, SEXP c_arg__weights);
SEXP savvy_IsotonicRegressionHandle_info__ffi(SEXP self__);
SEXP savvy_IsotonicRegressionHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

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

// methods and associated functions for LatinHypercubeHandle
SEXP savvy_LatinHypercubeHandle_dim__ffi(SEXP self__);
SEXP savvy_LatinHypercubeHandle_generate__ffi(SEXP self__, SEXP c_arg__n);
SEXP savvy_LatinHypercubeHandle_new__ffi(SEXP c_arg__dim, SEXP c_arg__mode, SEXP c_arg__iterations, SEXP c_arg__seed);

// methods and associated functions for LcaHandle
SEXP savvy_LcaHandle_details__ffi(SEXP self__);
SEXP savvy_LcaHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__n_classes, SEXP c_arg__dirichlet_prior, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_categories);
SEXP savvy_LcaHandle_predict__ffi(SEXP self__, SEXP c_arg__y_new);
SEXP savvy_LcaHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__y_new);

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

// methods and associated functions for LpaHandle
SEXP savvy_LpaHandle_details__ffi(SEXP self__);
SEXP savvy_LpaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_profiles, SEXP c_arg__profile, SEXP c_arg__reg_covar, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed);
SEXP savvy_LpaHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_LpaHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x_new);

// methods and associated functions for MarkovKernel1dHandle
SEXP savvy_MarkovKernel1dHandle_add__ffi(SEXP self__, SEXP c_arg__rhs);
SEXP savvy_MarkovKernel1dHandle_from_gp_kernel__ffi(SEXP c_arg__kernel);
SEXP savvy_MarkovKernel1dHandle_matern12__ffi(SEXP c_arg__variance, SEXP c_arg__length_scale);
SEXP savvy_MarkovKernel1dHandle_matern32__ffi(SEXP c_arg__variance, SEXP c_arg__length_scale);
SEXP savvy_MarkovKernel1dHandle_matern52__ffi(SEXP c_arg__variance, SEXP c_arg__length_scale);
SEXP savvy_MarkovKernel1dHandle_n_params__ffi(SEXP self__);
SEXP savvy_MarkovKernel1dHandle_pack_log_params__ffi(SEXP self__);
SEXP savvy_MarkovKernel1dHandle_param_names__ffi(SEXP self__);
SEXP savvy_MarkovKernel1dHandle_state_dim__ffi(SEXP self__);
SEXP savvy_MarkovKernel1dHandle_to_gp_kernel__ffi(SEXP self__);

// methods and associated functions for McaHandle
SEXP savvy_McaHandle_details__ffi(SEXP self__);
SEXP savvy_McaHandle_fit__ffi(SEXP c_arg__categories, SEXP c_arg__method, SEXP c_arg__n_components);

// methods and associated functions for McfHandle
SEXP savvy_McfHandle_fit_ghosh_lin__ffi(SEXP c_arg__followup, SEXP c_arg__terminal_event, SEXP c_arg__recurrent_times, SEXP c_arg__level);
SEXP savvy_McfHandle_fit_nelson_aalen__ffi(SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__event, SEXP c_arg__level);
SEXP savvy_McfHandle_mcf_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_McfHandle_table__ffi(SEXP self__);

// methods and associated functions for MetaRegressionHandle
SEXP savvy_MetaRegressionHandle_fit__ffi(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__moderators, SEXP c_arg__method, SEXP c_arg__fit_intercept, SEXP c_arg__knha, SEXP c_arg__truncate_knha_at_1, SEXP c_arg__alpha);
SEXP savvy_MetaRegressionHandle_predict__ffi(SEXP self__, SEXP c_arg__moderators);
SEXP savvy_MetaRegressionHandle_results__ffi(SEXP self__);

// methods and associated functions for MiceResultHandle
SEXP savvy_MiceResultHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__m, SEXP c_arg__max_iter, SEXP c_arg__seed, SEXP c_arg__method, SEXP c_arg__pmm_donors, SEXP c_arg__pmm_match_type, SEXP c_arg__rf_n_trees, SEXP c_arg__rf_min_leaf, SEXP c_arg__visit_sequence, SEXP c_arg__column_method_cols, SEXP c_arg__column_method_names, SEXP c_arg__predictor_matrix, SEXP c_arg__custom_visit_order);
SEXP savvy_MiceResultHandle_impute_new_data__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__seed);
SEXP savvy_MiceResultHandle_imputed_datasets__ffi(SEXP self__);
SEXP savvy_MiceResultHandle_meta__ffi(SEXP self__);
SEXP savvy_MiceResultHandle_missing_counts__ffi(SEXP self__);
SEXP savvy_MiceResultHandle_trace__ffi(SEXP self__);

// methods and associated functions for MidasHandle
SEXP savvy_MidasHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x_hf, SEXP c_arg__weight, SEXP c_arg__degree, SEXP c_arg__include_intercept, SEXP c_arg__max_iter, SEXP c_arg__z_lf, SEXP c_arg__hac_lags);
SEXP savvy_MidasHandle_predict__ffi(SEXP self__, SEXP c_arg__x_hf, SEXP c_arg__z_lf);
SEXP savvy_MidasHandle_to_list__ffi(SEXP self__);

// methods and associated functions for MirtHandle
SEXP savvy_MirtHandle_details__ffi(SEXP self__);
SEXP savvy_MirtHandle_fit__ffi(SEXP c_arg__responses, SEXP c_arg__n_factors, SEXP c_arg__algorithm, SEXP c_arg__estimate_factor_cov, SEXP c_arg__rasch_fixed_slope, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__mhrm_burnin, SEXP c_arg__mhrm_iter, SEXP c_arg__mhrm_avg, SEXP c_arg__mhrm_step_power, SEXP c_arg__seed, SEXP c_arg__item_types, SEXP c_arg__n_quad, SEXP c_arg__factor_mask, SEXP c_arg__guessing_prior);
SEXP savvy_MirtHandle_item_fit_s_chi2__ffi(SEXP self__, SEXP c_arg__responses);
SEXP savvy_MirtHandle_item_information__ffi(SEXP self__, SEXP c_arg__item_idx, SEXP c_arg__theta);
SEXP savvy_MirtHandle_item_probs__ffi(SEXP self__, SEXP c_arg__item_idx, SEXP c_arg__theta);
SEXP savvy_MirtHandle_m2_fit__ffi(SEXP self__, SEXP c_arg__responses);
SEXP savvy_MirtHandle_score_eap__ffi(SEXP self__, SEXP c_arg__responses);
SEXP savvy_MirtHandle_score_map__ffi(SEXP self__, SEXP c_arg__responses);
SEXP savvy_MirtHandle_score_mle__ffi(SEXP self__, SEXP c_arg__responses);
SEXP savvy_MirtHandle_test_information__ffi(SEXP self__, SEXP c_arg__theta);

// methods and associated functions for MixedLogitHandle
SEXP savvy_MixedLogitHandle_fit__ffi(SEXP c_arg__x_rand, SEXP c_arg__choices, SEXP c_arg__n_alts, SEXP c_arg__correlated, SEXP c_arg__n_draws, SEXP c_arg__drop_init, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__alpha, SEXP c_arg__x_fixed, SEXP c_arg__individual_ids, SEXP c_arg__random_dists, SEXP c_arg__scramble_seed, SEXP c_arg__fixed_names, SEXP c_arg__rand_names);
SEXP savvy_MixedLogitHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x_rand_new, SEXP c_arg__x_fixed_new);
SEXP savvy_MixedLogitHandle_to_list__ffi(SEXP self__);
SEXP savvy_MixedLogitHandle_wtp__ffi(SEXP self__, SEXP c_arg__price_type, SEXP c_arg__price_index);

// methods and associated functions for MixtureCureHandle
SEXP savvy_MixtureCureHandle_fit__ffi(SEXP c_arg__x_latency, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__latency, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__level, SEXP c_arg__z_incidence);
SEXP savvy_MixtureCureHandle_info__ffi(SEXP self__);
SEXP savvy_MixtureCureHandle_predict_incidence__ffi(SEXP self__, SEXP c_arg__z_incidence);
SEXP savvy_MixtureCureHandle_predict_latency_survival__ffi(SEXP self__, SEXP c_arg__x_latency, SEXP c_arg__times);
SEXP savvy_MixtureCureHandle_predict_survival__ffi(SEXP self__, SEXP c_arg__x_latency, SEXP c_arg__z_incidence, SEXP c_arg__times);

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

// methods and associated functions for MultiStateAjHandle
SEXP savvy_MultiStateAjHandle_cov_at__ffi(SEXP self__, SEXP c_arg__t);
SEXP savvy_MultiStateAjHandle_fit__ffi(SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__from_state, SEXP c_arg__to_state, SEXP c_arg__n_states, SEXP c_arg__transitions, SEXP c_arg__start_time, SEXP c_arg__weights, SEXP c_arg__state_names);
SEXP savvy_MultiStateAjHandle_info__ffi(SEXP self__);
SEXP savvy_MultiStateAjHandle_rmst__ffi(SEXP self__, SEXP c_arg__tau, SEXP c_arg__level);
SEXP savvy_MultiStateAjHandle_state_occupation__ffi(SEXP self__, SEXP c_arg__initial_probs, SEXP c_arg__t);
SEXP savvy_MultiStateAjHandle_std_error_at__ffi(SEXP self__, SEXP c_arg__t);
SEXP savvy_MultiStateAjHandle_transition_prob_at__ffi(SEXP self__, SEXP c_arg__t);

// methods and associated functions for MultiStateCoxHandle
SEXP savvy_MultiStateCoxHandle_fit__ffi(SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__from_state, SEXP c_arg__to_state, SEXP c_arg__x, SEXP c_arg__n_states, SEXP c_arg__transitions, SEXP c_arg__mode, SEXP c_arg__ties, SEXP c_arg__level, SEXP c_arg__l1_ratio, SEXP c_arg__penalizer, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__weights, SEXP c_arg__col_names, SEXP c_arg__state_names);
SEXP savvy_MultiStateCoxHandle_info__ffi(SEXP self__);
SEXP savvy_MultiStateCoxHandle_predict_transition_probs__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__s, SEXP c_arg__t);

// methods and associated functions for NaturalSplineBasisHandle
SEXP savvy_NaturalSplineBasisHandle_details__ffi(SEXP self__);
SEXP savvy_NaturalSplineBasisHandle_eval__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_NaturalSplineBasisHandle_eval_second_deriv__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_NaturalSplineBasisHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__include_intercept);

// methods and associated functions for NelsonAalenHandle
SEXP savvy_NelsonAalenHandle_cumhaz_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_NelsonAalenHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type);
SEXP savvy_NelsonAalenHandle_table__ffi(SEXP self__);

// methods and associated functions for NestedLogitHandle
SEXP savvy_NestedLogitHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__choices, SEXP c_arg__nests, SEXP c_arg__single_lambda, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__alpha, SEXP c_arg__col_names);
SEXP savvy_NestedLogitHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_NestedLogitHandle_to_list__ffi(SEXP self__);

// methods and associated functions for NlmeHandle
SEXP savvy_NlmeHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__func, SEXP c_arg__beta_init, SEXP c_arg__q_random, SEXP c_arg__method, SEXP c_arg__reml, SEXP c_arg__cov_structure, SEXP c_arg__max_iter, SEXP c_arg__pnls_max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__jac, SEXP c_arg__cov_rank, SEXP c_arg__time_coords, SEXP c_arg__param_names);
SEXP savvy_NlmeHandle_predict_conditional__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__groups_new, SEXP c_arg__func);
SEXP savvy_NlmeHandle_predict_fixed__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__func);
SEXP savvy_NlmeHandle_to_list__ffi(SEXP self__);

// methods and associated functions for NlsHandle
SEXP savvy_NlsHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__func, SEXP c_arg__theta_init, SEXP c_arg__vcov, SEXP c_arg__max_iter, SEXP c_arg__conv_tol, SEXP c_arg__max_gn_iter, SEXP c_arg__alpha, SEXP c_arg__jac, SEXP c_arg__weights, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__param_names);
SEXP savvy_NlsHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__func, SEXP c_arg__se_fit, SEXP c_arg__alpha, SEXP c_arg__jac, SEXP c_arg__weights_new);
SEXP savvy_NlsHandle_profile_confint__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__func, SEXP c_arg__alpha, SEXP c_arg__jac);
SEXP savvy_NlsHandle_to_list__ffi(SEXP self__);

// methods and associated functions for NonParamDmlHandle
SEXP savvy_NonParamDmlHandle_details__ffi(SEXP self__);
SEXP savvy_NonParamDmlHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_NonParamDmlHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__model_final, SEXP c_arg__n_folds, SEXP c_arg__min_t_tilde_tol, SEXP c_arg__seed, SEXP c_arg__w_controls);

// methods and associated functions for NonconvexHandle
SEXP savvy_NonconvexHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__penalty, SEXP c_arg__lam, SEXP c_arg__loss, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__lla_steps, SEXP c_arg__tol, SEXP c_arg__gamma);
SEXP savvy_NonconvexHandle_fit_cv__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__penalty, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__loss, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__lla_steps, SEXP c_arg__tol, SEXP c_arg__gamma, SEXP c_arg__lambdas);
SEXP savvy_NonconvexHandle_fit_path__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__penalty, SEXP c_arg__n_lambdas, SEXP c_arg__loss, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__lla_steps, SEXP c_arg__tol, SEXP c_arg__gamma, SEXP c_arg__lambdas);
SEXP savvy_NonconvexHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__linear, SEXP c_arg__which, SEXP c_arg__path_index);
SEXP savvy_NonconvexHandle_to_list__ffi(SEXP self__);

// methods and associated functions for NonlinearGmmHandle
SEXP savvy_NonlinearGmmHandle_c_test__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__suspect_moment_indices, SEXP c_arg__moments_fn, SEXP c_arg__jac_fn);
SEXP savvy_NonlinearGmmHandle_fit__ffi(SEXP c_arg__data, SEXP c_arg__moments_fn, SEXP c_arg__theta_init, SEXP c_arg__weighting, SEXP c_arg__moment_cov, SEXP c_arg__centered_moment_cov, SEXP c_arg__efficient_vcov, SEXP c_arg__iterated_max_iter, SEXP c_arg__iterated_tol, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level, SEXP c_arg__n_moments, SEXP c_arg__clusters, SEXP c_arg__newey_west_lags, SEXP c_arg__init_weight, SEXP c_arg__jac_fn, SEXP c_arg__param_names);
SEXP savvy_NonlinearGmmHandle_to_list__ffi(SEXP self__);

// methods and associated functions for OdeSolutionHandle
SEXP savvy_OdeSolutionHandle_details__ffi(SEXP self__);
SEXP savvy_OdeSolutionHandle_eval__ffi(SEXP self__, SEXP c_arg__t);
SEXP savvy_OdeSolutionHandle_solve__ffi(SEXP c_arg__rhs, SEXP c_arg__t0, SEXP c_arg__y0, SEXP c_arg__theta, SEXP c_arg__t_obs, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_steps, SEXP c_arg__min_step, SEXP c_arg__safety, SEXP c_arg__fac_min, SEXP c_arg__fac_max, SEXP c_arg__init_step, SEXP c_arg__max_step);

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

// methods and associated functions for OnlineCovHandle
SEXP savvy_OnlineCovHandle_corr__ffi(SEXP self__);
SEXP savvy_OnlineCovHandle_cov__ffi(SEXP self__, SEXP c_arg__ddof);
SEXP savvy_OnlineCovHandle_dim__ffi(SEXP self__);
SEXP savvy_OnlineCovHandle_fit_one__ffi(SEXP self__, SEXP c_arg__obs);
SEXP savvy_OnlineCovHandle_fit_slice__ffi(SEXP self__, SEXP c_arg__batch);
SEXP savvy_OnlineCovHandle_mean__ffi(SEXP self__);
SEXP savvy_OnlineCovHandle_merge__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_OnlineCovHandle_n_obs__ffi(SEXP self__);
SEXP savvy_OnlineCovHandle_new__ffi(SEXP c_arg__dim);

// methods and associated functions for OnlineMeanVarHandle
SEXP savvy_OnlineMeanVarHandle_excess_kurtosis__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_fit_one__ffi(SEXP self__, SEXP c_arg__obs);
SEXP savvy_OnlineMeanVarHandle_fit_slice__ffi(SEXP self__, SEXP c_arg__batch);
SEXP savvy_OnlineMeanVarHandle_max__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_mean__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_merge__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_OnlineMeanVarHandle_min__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_n_obs__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_new__ffi(void);
SEXP savvy_OnlineMeanVarHandle_skewness__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_std_dev__ffi(SEXP self__, SEXP c_arg__ddof);
SEXP savvy_OnlineMeanVarHandle_sum_sq_dev__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_sum_sq_uncentered__ffi(SEXP self__);
SEXP savvy_OnlineMeanVarHandle_variance__ffi(SEXP self__, SEXP c_arg__ddof);

// methods and associated functions for OnlineOlsHandle
SEXP savvy_OnlineOlsHandle_design_dim__ffi(SEXP self__);
SEXP savvy_OnlineOlsHandle_fit_intercept__ffi(SEXP self__);
SEXP savvy_OnlineOlsHandle_fit_one__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_OnlineOlsHandle_fit_slice__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_OnlineOlsHandle_merge__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_OnlineOlsHandle_n_features__ffi(SEXP self__);
SEXP savvy_OnlineOlsHandle_n_obs__ffi(SEXP self__);
SEXP savvy_OnlineOlsHandle_new__ffi(SEXP c_arg__n_features, SEXP c_arg__fit_intercept);
SEXP savvy_OnlineOlsHandle_solve__ffi(SEXP self__, SEXP c_arg__alpha, SEXP c_arg__names);

// methods and associated functions for OnlineQrHandle
SEXP savvy_OnlineQrHandle_fit_one__ffi(SEXP self__, SEXP c_arg__obs);
SEXP savvy_OnlineQrHandle_fit_slice__ffi(SEXP self__, SEXP c_arg__batch);
SEXP savvy_OnlineQrHandle_flush__ffi(SEXP self__);
SEXP savvy_OnlineQrHandle_merge__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_OnlineQrHandle_n_obs__ffi(SEXP self__);
SEXP savvy_OnlineQrHandle_ncols__ffi(SEXP self__);
SEXP savvy_OnlineQrHandle_new__ffi(SEXP c_arg__ncols);
SEXP savvy_OnlineQrHandle_r_matrix__ffi(SEXP self__);

// methods and associated functions for OrthoIvHandle
SEXP savvy_OrthoIvHandle_coef__ffi(SEXP self__);
SEXP savvy_OrthoIvHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_OrthoIvHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_OrthoIvHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_OrthoIvHandle_effect__ffi(SEXP self__, SEXP c_arg__x_het);
SEXP savvy_OrthoIvHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__t, SEXP c_arg__z, SEXP c_arg__x_het, SEXP c_arg__ml_y, SEXP c_arg__ml_t, SEXP c_arg__ml_z, SEXP c_arg__projection, SEXP c_arg__fit_intercept, SEXP c_arg__n_folds, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_ctrl, SEXP c_arg__clusters);
SEXP savvy_OrthoIvHandle_meta__ffi(SEXP self__);
SEXP savvy_OrthoIvHandle_summary_text__ffi(SEXP self__);
SEXP savvy_OrthoIvHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for P2QuantileHandle
SEXP savvy_P2QuantileHandle_fit_one__ffi(SEXP self__, SEXP c_arg__obs);
SEXP savvy_P2QuantileHandle_fit_slice__ffi(SEXP self__, SEXP c_arg__batch);
SEXP savvy_P2QuantileHandle_merge__ffi(SEXP self__, SEXP c_arg__other);
SEXP savvy_P2QuantileHandle_n_obs__ffi(SEXP self__);
SEXP savvy_P2QuantileHandle_new__ffi(SEXP c_arg__q);
SEXP savvy_P2QuantileHandle_quantile__ffi(SEXP self__);
SEXP savvy_P2QuantileHandle_target_q__ffi(SEXP self__);

// methods and associated functions for PaceHandle
SEXP savvy_PaceHandle_fit__ffi(SEXP c_arg__subjects_list, SEXP c_arg__grid_size, SEXP c_arg__variance_explained, SEXP c_arg__mean_n_basis, SEXP c_arg__cov_n_basis, SEXP c_arg__grid, SEXP c_arg__n_components);
SEXP savvy_PaceHandle_predict_subject__ffi(SEXP self__, SEXP c_arg__times, SEXP c_arg__values);
SEXP savvy_PaceHandle_to_list__ffi(SEXP self__);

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

// methods and associated functions for QuasiseparableGp1dHandle
SEXP savvy_QuasiseparableGp1dHandle_details__ffi(SEXP self__);
SEXP savvy_QuasiseparableGp1dHandle_fit__ffi(SEXP c_arg__t, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__fit_mean, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__log_param_bounds);
SEXP savvy_QuasiseparableGp1dHandle_kernel__ffi(SEXP self__);
SEXP savvy_QuasiseparableGp1dHandle_predict__ffi(SEXP self__, SEXP c_arg__t_star);
SEXP savvy_QuasiseparableGp1dHandle_summary__ffi(SEXP self__);

// methods and associated functions for RLearnerHandle
SEXP savvy_RLearnerHandle_details__ffi(SEXP self__);
SEXP savvy_RLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_RLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__model_tau, SEXP c_arg__n_folds, SEXP c_arg__seed);

// methods and associated functions for RScorerHandle
SEXP savvy_RScorerHandle_details__ffi(SEXP self__);
SEXP savvy_RScorerHandle_paired_diff_se__ffi(SEXP self__, SEXP c_arg__m1, SEXP c_arg__m2);
SEXP savvy_RScorerHandle_score__ffi(SEXP c_arg__y, SEXP c_arg__t, SEXP c_arg__x, SEXP c_arg__candidate_cates, SEXP c_arg__ml_y, SEXP c_arg__ml_t, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__names);
SEXP savvy_RScorerHandle_softmax_weights__ffi(SEXP self__, SEXP c_arg__eta);
SEXP savvy_RScorerHandle_summary_text__ffi(SEXP self__);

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

// methods and associated functions for RecurrentEventHandle
SEXP savvy_RecurrentEventHandle_coef__ffi(SEXP self__);
SEXP savvy_RecurrentEventHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_RecurrentEventHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__event, SEXP c_arg__method, SEXP c_arg__stratum_specific_coefs, SEXP c_arg__ties, SEXP c_arg__level, SEXP c_arg__l1_ratio, SEXP c_arg__penalizer, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__max_order, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__col_names);
SEXP savvy_RecurrentEventHandle_info__ffi(SEXP self__);
SEXP savvy_RecurrentEventHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for ReplicateDesignHandle
SEXP savvy_ReplicateDesignHandle_from_design__ffi(SEXP c_arg__design, SEXP c_arg__method, SEXP c_arg__rho, SEXP c_arg__n_replicates, SEXP c_arg__seed);
SEXP savvy_ReplicateDesignHandle_from_weights__ffi(SEXP c_arg__weights, SEXP c_arg__rep_weights, SEXP c_arg__scale, SEXP c_arg__mse, SEXP c_arg__rscales, SEXP c_arg__df);
SEXP savvy_ReplicateDesignHandle_subset_domain__ffi(SEXP self__, SEXP c_arg__mask);
SEXP savvy_ReplicateDesignHandle_svy_glm__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__col_names);
SEXP savvy_ReplicateDesignHandle_svy_mean__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__names);
SEXP savvy_ReplicateDesignHandle_svy_ratio__ffi(SEXP self__, SEXP c_arg__numerator, SEXP c_arg__denominator, SEXP c_arg__alpha, SEXP c_arg__names);
SEXP savvy_ReplicateDesignHandle_svy_total__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__names);
SEXP savvy_ReplicateDesignHandle_to_r__ffi(SEXP self__);
SEXP savvy_ReplicateDesignHandle_with_df__ffi(SEXP self__, SEXP c_arg__df);
SEXP savvy_ReplicateDesignHandle_with_mse__ffi(SEXP self__, SEXP c_arg__mse);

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

// methods and associated functions for RsfHandle
SEXP savvy_RsfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__n_trees, SEXP c_arg__min_node_size, SEXP c_arg__min_events, SEXP c_arg__min_child_events, SEXP c_arg__split_rule, SEXP c_arg__split_search, SEXP c_arg__n_split, SEXP c_arg__sample_mode, SEXP c_arg__subsample_fraction, SEXP c_arg__seed, SEXP c_arg__compute_vimp, SEXP c_arg__max_depth, SEXP c_arg__mtry);
SEXP savvy_RsfHandle_info__ffi(SEXP self__);
SEXP savvy_RsfHandle_permutation_vimp__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event);
SEXP savvy_RsfHandle_predict_chf__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__times);
SEXP savvy_RsfHandle_predict_risk__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_RsfHandle_predict_survival__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__times);

// methods and associated functions for SLearnerHandle
SEXP savvy_SLearnerHandle_ate__ffi(SEXP self__);
SEXP savvy_SLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_SLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_overall, SEXP c_arg__seed);

// methods and associated functions for SharedFrailtyHandle
SEXP savvy_SharedFrailtyHandle_coef__ffi(SEXP self__);
SEXP savvy_SharedFrailtyHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_SharedFrailtyHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__clusters, SEXP c_arg__dist, SEXP c_arg__ties, SEXP c_arg__n_quad, SEXP c_arg__use_ghq, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level, SEXP c_arg__col_names);
SEXP savvy_SharedFrailtyHandle_info__ffi(SEXP self__);
SEXP savvy_SharedFrailtyHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for SmcAbcHandle
SEXP savvy_SmcAbcHandle_details__ffi(SEXP self__);
SEXP savvy_SmcAbcHandle_idata__ffi(SEXP self__);
SEXP savvy_SmcAbcHandle_sample__ffi(SEXP c_arg__dim, SEXP c_arg__observed_summary, SEXP c_arg__sample_prior, SEXP c_arg__log_prior, SEXP c_arg__simulate, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__n_replicates, SEXP c_arg__ess_reduction_factor, SEXP c_arg__resample_threshold, SEXP c_arg__eps_target, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__min_accept_rate, SEXP c_arg__max_stages, SEXP c_arg__distance, SEXP c_arg__use_mad, SEXP c_arg__kernel, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__distance_scales, SEXP c_arg__distance_cov);

// methods and associated functions for SobolSequenceHandle
SEXP savvy_SobolSequenceHandle_dim__ffi(SEXP self__);
SEXP savvy_SobolSequenceHandle_fast_forward__ffi(SEXP self__, SEXP c_arg__n);
SEXP savvy_SobolSequenceHandle_generate__ffi(SEXP self__, SEXP c_arg__n);
SEXP savvy_SobolSequenceHandle_generate_pow2__ffi(SEXP self__, SEXP c_arg__m);
SEXP savvy_SobolSequenceHandle_index__ffi(SEXP self__);
SEXP savvy_SobolSequenceHandle_new__ffi(SEXP c_arg__dim, SEXP c_arg__scramble, SEXP c_arg__seed);
SEXP savvy_SobolSequenceHandle_next_point__ffi(SEXP self__);
SEXP savvy_SobolSequenceHandle_reset__ffi(SEXP self__);

// methods and associated functions for SofrHandle
SEXP savvy_SofrHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__functional_list, SEXP c_arg__family, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__n_sim_draws, SEXP c_arg__seed, SEXP c_arg__max_iter, SEXP c_arg__scalar_x, SEXP c_arg__link, SEXP c_arg__link_power);
SEXP savvy_SofrHandle_predict__ffi(SEXP self__, SEXP c_arg__functional_mats, SEXP c_arg__response_scale, SEXP c_arg__scalar_x);
SEXP savvy_SofrHandle_to_list__ffi(SEXP self__);

// methods and associated functions for SparseGpHandle
SEXP savvy_SparseGpHandle_details__ffi(SEXP self__);
SEXP savvy_SparseGpHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__method, SEXP c_arg__n_inducing, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__optimize_inducing, SEXP c_arg__fit_mean, SEXP c_arg__jitter, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__seed, SEXP c_arg__inducing_points, SEXP c_arg__log_param_bounds);
SEXP savvy_SparseGpHandle_kernel__ffi(SEXP self__);
SEXP savvy_SparseGpHandle_predict__ffi(SEXP self__, SEXP c_arg__x_star);
SEXP savvy_SparseGpHandle_predict_cov__ffi(SEXP self__, SEXP c_arg__x_star);
SEXP savvy_SparseGpHandle_summary__ffi(SEXP self__);

// methods and associated functions for SparseGroupLassoHandle
SEXP savvy_SparseGroupLassoHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__lam, SEXP c_arg__alpha, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__group_weights);
SEXP savvy_SparseGroupLassoHandle_fit_cv__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__alpha, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights);
SEXP savvy_SparseGroupLassoHandle_fit_path__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_lambdas, SEXP c_arg__alpha, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights);
SEXP savvy_SparseGroupLassoHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__linear, SEXP c_arg__which, SEXP c_arg__path_index);
SEXP savvy_SparseGroupLassoHandle_to_list__ffi(SEXP self__);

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

// methods and associated functions for SpatialEmpiricalVariogramHandle
SEXP savvy_SpatialEmpiricalVariogramHandle_compute__ffi(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__n_bins, SEXP c_arg__estimator, SEXP c_arg__max_dist);
SEXP savvy_SpatialEmpiricalVariogramHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialFemSpdeHandle
SEXP savvy_SpatialFemSpdeHandle_from_range_and_sigma__ffi(SEXP c_arg__mesh, SEXP c_arg__range, SEXP c_arg__marginal_std);
SEXP savvy_SpatialFemSpdeHandle_log_det__ffi(SEXP self__);
SEXP savvy_SpatialFemSpdeHandle_new__ffi(SEXP c_arg__mesh, SEXP c_arg__kappa, SEXP c_arg__tau);
SEXP savvy_SpatialFemSpdeHandle_posterior__ffi(SEXP self__, SEXP c_arg__obs_points, SEXP c_arg__y, SEXP c_arg__noise_var);
SEXP savvy_SpatialFemSpdeHandle_precision_lower_csc__ffi(SEXP self__);
SEXP savvy_SpatialFemSpdeHandle_prior_variances__ffi(SEXP self__);
SEXP savvy_SpatialFemSpdeHandle_to_r__ffi(SEXP self__);
SEXP savvy_SpatialFemSpdeHandle_with_params__ffi(SEXP self__, SEXP c_arg__kappa, SEXP c_arg__tau);

// methods and associated functions for SpatialGmHandle
SEXP savvy_SpatialGmHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__method, SEXP c_arg__robust, SEXP c_arg__w_lags, SEXP c_arg__alpha, SEXP c_arg__col_names);
SEXP savvy_SpatialGmHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__method, SEXP c_arg__robust, SEXP c_arg__w_lags, SEXP c_arg__missing, SEXP c_arg__alpha);
SEXP savvy_SpatialGmHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_SpatialGmHandle_predict_with_weights__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights);
SEXP savvy_SpatialGmHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SpatialGmHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialGwrHandle
SEXP savvy_SpatialGwrHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bandwidth, SEXP c_arg__col_names);
SEXP savvy_SpatialGwrHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__missing, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bandwidth);
SEXP savvy_SpatialGwrHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__coords_new);
SEXP savvy_SpatialGwrHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialMesh2dHandle
SEXP savvy_SpatialMesh2dHandle_barycentric_locate__ffi(SEXP self__, SEXP c_arg__point);
SEXP savvy_SpatialMesh2dHandle_from_regular_grid__ffi(SEXP c_arg__nx, SEXP c_arg__ny, SEXP c_arg__x_bounds, SEXP c_arg__y_bounds);
SEXP savvy_SpatialMesh2dHandle_new__ffi(SEXP c_arg__vertices, SEXP c_arg__triangles);
SEXP savvy_SpatialMesh2dHandle_observation_matrix__ffi(SEXP self__, SEXP c_arg__points);
SEXP savvy_SpatialMesh2dHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialMgwrHandle
SEXP savvy_SpatialMgwrHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__convergence, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bw_tol, SEXP c_arg__alpha, SEXP c_arg__col_names);
SEXP savvy_SpatialMgwrHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__convergence, SEXP c_arg__missing, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bw_tol, SEXP c_arg__alpha);
SEXP savvy_SpatialMgwrHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialOrdinaryKrigingHandle
SEXP savvy_SpatialOrdinaryKrigingHandle_fit__ffi(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__variogram);
SEXP savvy_SpatialOrdinaryKrigingHandle_loo_cv__ffi(SEXP self__);
SEXP savvy_SpatialOrdinaryKrigingHandle_predict__ffi(SEXP self__, SEXP c_arg__query_coords);
SEXP savvy_SpatialOrdinaryKrigingHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialSarHandle
SEXP savvy_SpatialSarHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names);
SEXP savvy_SpatialSarHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes);
SEXP savvy_SpatialSarHandle_impacts__ffi(SEXP self__, SEXP c_arg__weights, SEXP c_arg__n_sim, SEXP c_arg__seed, SEXP c_arg__alpha);
SEXP savvy_SpatialSarHandle_predict__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights);
SEXP savvy_SpatialSarHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SpatialSarHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialSararHandle
SEXP savvy_SpatialSararHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__w_lag, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names);
SEXP savvy_SpatialSararHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__w_lag, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes);
SEXP savvy_SpatialSararHandle_fit_formula_with_w_err__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__w_lag, SEXP c_arg__w_err, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes);
SEXP savvy_SpatialSararHandle_fit_with_w_err__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__w_lag, SEXP c_arg__w_err, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names);
SEXP savvy_SpatialSararHandle_impacts__ffi(SEXP self__, SEXP c_arg__w_lag, SEXP c_arg__n_sim, SEXP c_arg__seed, SEXP c_arg__alpha);
SEXP savvy_SpatialSararHandle_predict__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__w_lag);
SEXP savvy_SpatialSararHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SpatialSararHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialSdmHandle
SEXP savvy_SpatialSdmHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names);
SEXP savvy_SpatialSdmHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes);
SEXP savvy_SpatialSdmHandle_impacts__ffi(SEXP self__, SEXP c_arg__weights, SEXP c_arg__n_sim, SEXP c_arg__seed, SEXP c_arg__alpha);
SEXP savvy_SpatialSdmHandle_predict__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights);
SEXP savvy_SpatialSdmHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SpatialSdmHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialSemHandle
SEXP savvy_SpatialSemHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names);
SEXP savvy_SpatialSemHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes);
SEXP savvy_SpatialSemHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_SpatialSemHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SpatialSemHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialSlxHandle
SEXP savvy_SpatialSlxHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__alpha, SEXP c_arg__col_names);
SEXP savvy_SpatialSlxHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__alpha);
SEXP savvy_SpatialSlxHandle_predict__ffi(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights);
SEXP savvy_SpatialSlxHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SpatialSlxHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialSpdePosteriorHandle
SEXP savvy_SpatialSpdePosteriorHandle_predict__ffi(SEXP self__, SEXP c_arg__query_points);
SEXP savvy_SpatialSpdePosteriorHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialUniversalKrigingHandle
SEXP savvy_SpatialUniversalKrigingHandle_fit__ffi(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__drift, SEXP c_arg__variogram);
SEXP savvy_SpatialUniversalKrigingHandle_fit_polynomial__ffi(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__degree, SEXP c_arg__variogram);
SEXP savvy_SpatialUniversalKrigingHandle_loo_cv__ffi(SEXP self__);
SEXP savvy_SpatialUniversalKrigingHandle_predict__ffi(SEXP self__, SEXP c_arg__query_coords, SEXP c_arg__query_drift);
SEXP savvy_SpatialUniversalKrigingHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialVariogramFitHandle
SEXP savvy_SpatialVariogramFitHandle_correlation__ffi(SEXP self__, SEXP c_arg__h);
SEXP savvy_SpatialVariogramFitHandle_covariance__ffi(SEXP self__, SEXP c_arg__h);
SEXP savvy_SpatialVariogramFitHandle_fit__ffi(SEXP c_arg__empirical, SEXP c_arg__model, SEXP c_arg__nu);
SEXP savvy_SpatialVariogramFitHandle_new__ffi(SEXP c_arg__model, SEXP c_arg__nugget, SEXP c_arg__partial_sill, SEXP c_arg__range, SEXP c_arg__nu);
SEXP savvy_SpatialVariogramFitHandle_semivariance__ffi(SEXP self__, SEXP c_arg__h);
SEXP savvy_SpatialVariogramFitHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SpatialWeightsHandle
SEXP savvy_SpatialWeightsHandle_from_csr__ffi(SEXP c_arg__n, SEXP c_arg__row_ptr, SEXP c_arg__col_idx, SEXP c_arg__values, SEXP c_arg__style, SEXP c_arg__island_policy);
SEXP savvy_SpatialWeightsHandle_from_distance_band__ffi(SEXP c_arg__coords, SEXP c_arg__d_min, SEXP c_arg__d_max, SEXP c_arg__style, SEXP c_arg__island_policy);
SEXP savvy_SpatialWeightsHandle_from_grid__ffi(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__contiguity, SEXP c_arg__style);
SEXP savvy_SpatialWeightsHandle_from_idw__ffi(SEXP c_arg__coords, SEXP c_arg__alpha, SEXP c_arg__style, SEXP c_arg__island_policy, SEXP c_arg__cutoff, SEXP c_arg__min_dist_floor);
SEXP savvy_SpatialWeightsHandle_from_knn__ffi(SEXP c_arg__coords, SEXP c_arg__k, SEXP c_arg__symmetry, SEXP c_arg__style, SEXP c_arg__island_policy);
SEXP savvy_SpatialWeightsHandle_from_polygons__ffi(SEXP c_arg__rings, SEXP c_arg__contiguity, SEXP c_arg__snap_tol, SEXP c_arg__style, SEXP c_arg__island_policy);
SEXP savvy_SpatialWeightsHandle_lag__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_SpatialWeightsHandle_lag_mat__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_SpatialWeightsHandle_lag_transpose__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_SpatialWeightsHandle_standardize__ffi(SEXP self__, SEXP c_arg__style, SEXP c_arg__island_policy);
SEXP savvy_SpatialWeightsHandle_to_dense__ffi(SEXP self__);
SEXP savvy_SpatialWeightsHandle_to_r__ffi(SEXP self__);
SEXP savvy_SpatialWeightsHandle_with_self_weights__ffi(SEXP self__, SEXP c_arg__self_weight, SEXP c_arg__style);

// methods and associated functions for SplineGamClfHandle
SEXP savvy_SplineGamClfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_SplineGamClfHandle_info__ffi(SEXP self__);
SEXP savvy_SplineGamClfHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for SplineGamRegHandle
SEXP savvy_SplineGamRegHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_SplineGamRegHandle_info__ffi(SEXP self__);
SEXP savvy_SplineGamRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for StructuralCausalModelHandle
SEXP savvy_StructuralCausalModelHandle_counterfactual__ffi(SEXP self__, SEXP c_arg__observed_row, SEXP c_arg__columns, SEXP c_arg__int_nodes, SEXP c_arg__int_values);
SEXP savvy_StructuralCausalModelHandle_fit__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__columns);
SEXP savvy_StructuralCausalModelHandle_from_graph__ffi(SEXP c_arg__graph);
SEXP savvy_StructuralCausalModelHandle_intervene__ffi(SEXP self__, SEXP c_arg__int_nodes, SEXP c_arg__int_values, SEXP c_arg__n_samples, SEXP c_arg__seed);
SEXP savvy_StructuralCausalModelHandle_is_fitted__ffi(SEXP self__);
SEXP savvy_StructuralCausalModelHandle_nodes_topological__ffi(SEXP self__);
SEXP savvy_StructuralCausalModelHandle_sample__ffi(SEXP self__, SEXP c_arg__n_samples, SEXP c_arg__seed);
SEXP savvy_StructuralCausalModelHandle_set_mechanism__ffi(SEXP self__, SEXP c_arg__node, SEXP c_arg__mechanism, SEXP c_arg__gbdt_n_estimators, SEXP c_arg__gbdt_max_depth, SEXP c_arg__gbdt_learning_rate, SEXP c_arg__gbdt_min_samples_leaf, SEXP c_arg__gbdt_seed);
SEXP savvy_StructuralCausalModelHandle_summary_text__ffi(SEXP self__);

// methods and associated functions for StudentTCopulaHandle
SEXP savvy_StudentTCopulaHandle_details__ffi(SEXP self__);
SEXP savvy_StudentTCopulaHandle_fit__ffi(SEXP c_arg__u);
SEXP savvy_StudentTCopulaHandle_log_pdf__ffi(SEXP self__, SEXP c_arg__u);
SEXP savvy_StudentTCopulaHandle_new_copula__ffi(SEXP c_arg__corr, SEXP c_arg__df);
SEXP savvy_StudentTCopulaHandle_sample__ffi(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed);
SEXP savvy_StudentTCopulaHandle_total_log_likelihood__ffi(SEXP self__, SEXP c_arg__u);

// methods and associated functions for SurveyCoxPhHandle
SEXP savvy_SurveyCoxPhHandle_predict_linear__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_SurveyCoxPhHandle_predict_risk__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_SurveyCoxPhHandle_to_estimate__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index);
SEXP savvy_SurveyCoxPhHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SurveyCoxPhHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SurveyDesignHandle
SEXP savvy_SurveyDesignHandle_infer_linearized__ffi(SEXP self__, SEXP c_arg__estimates, SEXP c_arg__scores, SEXP c_arg__alpha, SEXP c_arg__names);
SEXP savvy_SurveyDesignHandle_new__ffi(SEXP c_arg__n_obs, SEXP c_arg__nest, SEXP c_arg__lonely_psu, SEXP c_arg__ids, SEXP c_arg__strata, SEXP c_arg__stage_strata, SEXP c_arg__weights, SEXP c_arg__probs, SEXP c_arg__fpc);
SEXP savvy_SurveyDesignHandle_srs__ffi(SEXP c_arg__n_obs, SEXP c_arg__weights);
SEXP savvy_SurveyDesignHandle_subset_domain__ffi(SEXP self__, SEXP c_arg__mask);
SEXP savvy_SurveyDesignHandle_taylor_vcov__ffi(SEXP self__, SEXP c_arg__scores);
SEXP savvy_SurveyDesignHandle_to_r__ffi(SEXP self__);
SEXP savvy_SurveyDesignHandle_to_replicate__ffi(SEXP self__, SEXP c_arg__method, SEXP c_arg__rho, SEXP c_arg__n_replicates, SEXP c_arg__seed);
SEXP savvy_SurveyDesignHandle_with_lonely_psu__ffi(SEXP self__, SEXP c_arg__policy);

// methods and associated functions for SurveyEstimateHandle
SEXP savvy_SurveyEstimateHandle_to_estimate__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index);
SEXP savvy_SurveyEstimateHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SurveyEstimateHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SurveyGlmHandle
SEXP savvy_SurveyGlmHandle_predict_linear__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__offset);
SEXP savvy_SurveyGlmHandle_predict_mean__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__offset);
SEXP savvy_SurveyGlmHandle_rao_scott_test__ffi(SEXP self__, SEXP c_arg__design, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__term_indices, SEXP c_arg__method);
SEXP savvy_SurveyGlmHandle_to_estimate__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index);
SEXP savvy_SurveyGlmHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SurveyGlmHandle_to_r__ffi(SEXP self__);

// methods and associated functions for SurveyLinearizedHandle
SEXP savvy_SurveyLinearizedHandle_linear_contrast__ffi(SEXP self__, SEXP c_arg__design, SEXP c_arg__contrast, SEXP c_arg__alpha, SEXP c_arg__label);
SEXP savvy_SurveyLinearizedHandle_to_estimate__ffi(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index);
SEXP savvy_SurveyLinearizedHandle_to_estimate_vec__ffi(SEXP self__, SEXP c_arg__sample);
SEXP savvy_SurveyLinearizedHandle_to_r__ffi(SEXP self__);

// methods and associated functions for TLearnerHandle
SEXP savvy_TLearnerHandle_ate__ffi(SEXP self__);
SEXP savvy_TLearnerHandle_effect__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_TLearnerHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_0, SEXP c_arg__model_1, SEXP c_arg__seed);

// methods and associated functions for TbatsHandle
SEXP savvy_TbatsHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__use_arma_errors, SEXP c_arg__bias_adjust, SEXP c_arg__max_harmonics, SEXP c_arg__max_iter, SEXP c_arg__seasonal_periods, SEXP c_arg__use_box_cox, SEXP c_arg__use_trend, SEXP c_arg__use_damped_trend);
SEXP savvy_TbatsHandle_forecast__ffi(SEXP self__, SEXP c_arg__steps, SEXP c_arg__alpha);
SEXP savvy_TbatsHandle_to_list__ffi(SEXP self__);

// methods and associated functions for TreeShapExplainerHandle
SEXP savvy_TreeShapExplainerHandle_from_gbdt_clf__ffi(SEXP c_arg__model, SEXP c_arg__algorithm, SEXP c_arg__background);
SEXP savvy_TreeShapExplainerHandle_from_gbdt_reg__ffi(SEXP c_arg__model, SEXP c_arg__algorithm, SEXP c_arg__background);
SEXP savvy_TreeShapExplainerHandle_from_gbdt_survival__ffi(SEXP c_arg__model, SEXP c_arg__algorithm, SEXP c_arg__background);
SEXP savvy_TreeShapExplainerHandle_from_rf_clf__ffi(SEXP c_arg__model, SEXP c_arg__algorithm);
SEXP savvy_TreeShapExplainerHandle_from_rf_reg__ffi(SEXP c_arg__model, SEXP c_arg__algorithm);
SEXP savvy_TreeShapExplainerHandle_info__ffi(SEXP self__);
SEXP savvy_TreeShapExplainerHandle_shap_interaction_values__ffi(SEXP self__, SEXP c_arg__x);
SEXP savvy_TreeShapExplainerHandle_shap_values__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for TurnbullHandle
SEXP savvy_TurnbullHandle_fit__ffi(SEXP c_arg__left, SEXP c_arg__right, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__use_icm, SEXP c_arg__left_open, SEXP c_arg__right_open, SEXP c_arg__weights);
SEXP savvy_TurnbullHandle_survival_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_TurnbullHandle_survival_bounds_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_TurnbullHandle_table__ffi(SEXP self__);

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
