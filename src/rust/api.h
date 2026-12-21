SEXP savvy_rs_bayes_bfmi_per_chain__ffi(SEXP c_arg__energies);
SEXP savvy_rs_bayes_compare_models__ffi(SEXP c_arg__models, SEXP c_arg__method, SEXP c_arg__n_boot, SEXP c_arg__seed);
SEXP savvy_rs_bayes_ess_bulk__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_ess_tail__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_eti__ffi(SEXP c_arg__samples, SEXP c_arg__prob);
SEXP savvy_rs_bayes_factor__ffi(SEXP c_arg__log_z_1, SEXP c_arg__log_z_0);
SEXP savvy_rs_bayes_fit_hierarchical_normal__ffi(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__hdi_prob, SEXP c_arg__seed);
SEXP savvy_rs_bayes_hdi__ffi(SEXP c_arg__samples, SEXP c_arg__prob);
SEXP savvy_rs_bayes_hierarchical_normal_model__ffi(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale);
SEXP savvy_rs_bayes_lm__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__beta_prior_sd, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__seed);
SEXP savvy_rs_bayes_logit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__beta_prior_sd, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__seed);
SEXP savvy_rs_bayes_mcse_mean__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_mcse_sd__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_psis_loo__ffi(SEXP c_arg__log_lik);
SEXP savvy_rs_bayes_psis_smooth_log_weights__ffi(SEXP c_arg__log_weights, SEXP c_arg__r_eff);
SEXP savvy_rs_bayes_rhat__ffi(SEXP c_arg__chains);
SEXP savvy_rs_bayes_savage_dickey_bf__ffi(SEXP c_arg__posterior_draws, SEXP c_arg__prior_density_at_null, SEXP c_arg__null_value);
SEXP savvy_rs_bayes_waic__ffi(SEXP c_arg__log_lik);
SEXP savvy_rs_dist_chisq_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_chisq_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__log_p);
SEXP savvy_rs_dist_chisq_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_f_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_f_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__log_p);
SEXP savvy_rs_dist_f_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_norm_cdf__ffi(SEXP c_arg__q, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_norm_pdf__ffi(SEXP c_arg__x, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__log_p);
SEXP savvy_rs_dist_norm_ppf__ffi(SEXP c_arg__p, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_t_cdf__ffi(SEXP c_arg__q, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_dist_t_pdf__ffi(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__log_p);
SEXP savvy_rs_dist_t_ppf__ffi(SEXP c_arg__p, SEXP c_arg__df, SEXP c_arg__lower_tail);
SEXP savvy_rs_formula_materialize__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__missing);
SEXP savvy_rs_infer_ess_basic_matrix__ffi(SEXP c_arg__draws);
SEXP savvy_rs_infer_hac_mean_test__ffi(SEXP c_arg__x, SEXP c_arg__kernel, SEXP c_arg__small_sample_adjust, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto);
SEXP savvy_rs_linalg_cholesky_solve__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_linalg_col_piv_qr_ls__ffi(SEXP c_arg__x, SEXP c_arg__y);
SEXP savvy_rs_linalg_svd__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_box_m__ffi(SEXP c_arg__groups_list);
SEXP savvy_rs_multivar_fast_ica__ffi(SEXP c_arg__x, SEXP c_arg__algorithm, SEXP c_arg__fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_components);
SEXP savvy_rs_multivar_graphical_lasso__ffi(SEXP c_arg__sample_cov, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_multivar_hotelling_t2_1samp__ffi(SEXP c_arg__x, SEXP c_arg__mu0);
SEXP savvy_rs_multivar_hotelling_t2_2samp__ffi(SEXP c_arg__x1, SEXP c_arg__x2);
SEXP savvy_rs_multivar_ledoit_wolf__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_manova__ffi(SEXP c_arg__y, SEXP c_arg__groups);
SEXP savvy_rs_multivar_mardia_test__ffi(SEXP c_arg__x);
SEXP savvy_rs_multivar_sem__ffi(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__estimator, SEXP c_arg__se, SEXP c_arg__std_lv);
SEXP savvy_rs_na_validate_integer__ffi(SEXP c_arg__x, SEXP c_arg__missing);
SEXP savvy_rs_na_validate_logical__ffi(SEXP c_arg__x, SEXP c_arg__missing);
SEXP savvy_rs_na_validate_real__ffi(SEXP c_arg__x, SEXP c_arg__missing);
SEXP savvy_rs_optim_brent_min__ffi(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_optim_brent_root__ffi(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter);
SEXP savvy_rs_optim_elastic_net_cd__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__weights);
SEXP savvy_rs_optim_lbfgs_b__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__grad, SEXP c_arg__lower, SEXP c_arg__upper);
SEXP savvy_rs_optim_nelder_mead__ffi(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__f_tol, SEXP c_arg__x_tol, SEXP c_arg__adaptive, SEXP c_arg__max_iter);
SEXP savvy_rs_optim_nnls__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_optim_project_simplex__ffi(SEXP c_arg__v, SEXP c_arg__radius);
SEXP savvy_rs_optim_solve_lp__ffi(SEXP c_arg__c_vec, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_rs_optim_solve_qp__ffi(SEXP c_arg__h_mat, SEXP c_arg__c_vec, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__g_mat, SEXP c_arg__h_vec);
SEXP savvy_rs_optim_solve_quantile_lp__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__tau, SEXP c_arg__max_iter, SEXP c_arg__tol);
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
SEXP savvy_rs_panel_sun_abraham__ffi(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__ref_period, SEXP c_arg__cluster_by_unit, SEXP c_arg__level);
SEXP savvy_rs_panel_sur__ffi(SEXP c_arg__equations, SEXP c_arg__iterated, SEXP c_arg__debiased_sigma, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level);
SEXP savvy_rs_panel_synthetic_did__ffi(SEXP c_arg__y_panel, SEXP c_arg__treated_units, SEXP c_arg__treat_time, SEXP c_arg__se_method, SEXP c_arg__n_reps, SEXP c_arg__seed, SEXP c_arg__level, SEXP c_arg__ipm_tol, SEXP c_arg__zeta_unit, SEXP c_arg__zeta_time);
SEXP savvy_rs_panel_three_sls__ffi(SEXP c_arg__equations, SEXP c_arg__instruments, SEXP c_arg__iterated, SEXP c_arg__debiased_sigma, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level);
SEXP savvy_rs_reg_anova_lm_nested__ffi(SEXP c_arg__x_models, SEXP c_arg__y);
SEXP savvy_rs_reg_breusch_godfrey_test__ffi(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__nlags);
SEXP savvy_rs_reg_breusch_pagan_test__ffi(SEXP c_arg__x, SEXP c_arg__resid);
SEXP savvy_rs_reg_chow_test__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__split_idx);
SEXP savvy_rs_reg_compute_cr2_vcov__ffi(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__clusters, SEXP c_arg__weights);
SEXP savvy_rs_reg_compute_sandwich_vcov__ffi(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__weights);
SEXP savvy_rs_reg_compute_sandwich_vcov_from_scores__ffi(SEXP c_arg__bread, SEXP c_arg__scores, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__df_resid, SEXP c_arg__hat_diag, SEXP c_arg__sigma2, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__weights);
SEXP savvy_rs_reg_delta_method__ffi(SEXP c_arg__params, SEXP c_arg__vcov, SEXP c_arg__g_vals, SEXP c_arg__jac_mat, SEXP c_arg__alpha);
SEXP savvy_rs_reg_durbin_watson__ffi(SEXP c_arg__resid);
SEXP savvy_rs_reg_fit_beta_reg__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__link, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__col_names, SEXP c_arg__x_new);
SEXP savvy_rs_reg_fit_debiased_lasso__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__alpha, SEXP c_arg__lambda_init, SEXP c_arg__lambda_nodewise, SEXP c_arg__col_names);
SEXP savvy_rs_reg_fit_elastic_net_cv__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__lambdas);
SEXP savvy_rs_reg_fit_gam__ffi(SEXP c_arg__x_smooths, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__link, SEXP c_arg__lambdas, SEXP c_arg__x_new, SEXP c_arg__link_power);
SEXP savvy_rs_reg_fit_gee__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__family, SEXP c_arg__corr_kind, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__link, SEXP c_arg__col_names, SEXP c_arg__x_new, SEXP c_arg__link_power);
SEXP savvy_rs_reg_fit_glmm__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__family, SEXP c_arg__n_agq, SEXP c_arg__col_names);
SEXP savvy_rs_reg_fit_gls__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__pred_alpha, SEXP c_arg__col_names, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__x_new);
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
SEXP savvy_rs_reg_fit_wls__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__pred_alpha, SEXP c_arg__col_names, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__x_new);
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
SEXP savvy_rs_special_beta__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_special_betainc__ffi(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__x);
SEXP savvy_rs_special_digamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_erf__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_erfc__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_erfinv__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_expit__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_gamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_gammainc__ffi(SEXP c_arg__a, SEXP c_arg__x);
SEXP savvy_rs_special_lbeta__ffi(SEXP c_arg__a, SEXP c_arg__b);
SEXP savvy_rs_special_lgamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_log_ndtr__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_logit__ffi(SEXP c_arg__p);
SEXP savvy_rs_special_ndtr__ffi(SEXP c_arg__x);
SEXP savvy_rs_special_ndtri__ffi(SEXP c_arg__p);
SEXP savvy_rs_special_trigamma__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_describe__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_ks_test_two_sample__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_pearson_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_shapiro_wilk__ffi(SEXP c_arg__x);
SEXP savvy_rs_stats_spearman_corr__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_t_test_one_sample__ffi(SEXP c_arg__x, SEXP c_arg__mu, SEXP c_arg__alternative);
SEXP savvy_rs_stats_t_test_paired__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative);
SEXP savvy_rs_stats_t_test_two_sample__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__var_equal, SEXP c_arg__alternative);
SEXP savvy_rs_survival_concordance_index__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__predicted_scores);
SEXP savvy_rs_survival_integrated_brier_score__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__survival_probs, SEXP c_arg__times);
SEXP savvy_rs_survival_ipcw_brier_score__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__survival_probs, SEXP c_arg__time);
SEXP savvy_rs_survival_logrank_test__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__group, SEXP c_arg__weight, SEXP c_arg__rho, SEXP c_arg__gamma, SEXP c_arg__strata);
SEXP savvy_rs_survival_logrank_trend_test__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__group, SEXP c_arg__weight, SEXP c_arg__rho, SEXP c_arg__gamma, SEXP c_arg__scores, SEXP c_arg__strata);
SEXP savvy_rs_survival_time_dependent_auc__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__risk_scores, SEXP c_arg__time);
SEXP savvy_rs_survival_uno_c_index__ffi(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__risk_scores, SEXP c_arg__tau);
SEXP savvy_rs_tsa_acf__ffi(SEXP c_arg__x, SEXP c_arg__nlags, SEXP c_arg__adjusted);
SEXP savvy_rs_tsa_adf_test__ffi(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags);
SEXP savvy_rs_tsa_pacf__ffi(SEXP c_arg__x, SEXP c_arg__nlags);

// methods and associated functions for AalenJohansenHandle
SEXP savvy_AalenJohansenHandle_cif_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_AalenJohansenHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event_type, SEXP c_arg__target_cause, SEXP c_arg__level);
SEXP savvy_AalenJohansenHandle_table__ffi(SEXP self__);

// methods and associated functions for AftHandle
SEXP savvy_AftHandle_coef__ffi(SEXP self__);
SEXP savvy_AftHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_AftHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_AftHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_AftHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__time_col, SEXP c_arg__event_col, SEXP c_arg__family, SEXP c_arg__ridge, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__knots);
SEXP savvy_AftHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__family, SEXP c_arg__fit_intercept, SEXP c_arg__ridge, SEXP c_arg__level, SEXP c_arg__weights, SEXP c_arg__col_names, SEXP c_arg__knots);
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
SEXP savvy_ArimaHandle_fit__ffi(SEXP c_arg__y, SEXP c_arg__p, SEXP c_arg__d, SEXP c_arg__q, SEXP c_arg__sp, SEXP c_arg__sd, SEXP c_arg__sq, SEXP c_arg__period, SEXP c_arg__enforce_stationarity, SEXP c_arg__include_constant);
SEXP savvy_ArimaHandle_forecast__ffi(SEXP self__, SEXP c_arg__steps, SEXP c_arg__level);
SEXP savvy_ArimaHandle_ma_coefs__ffi(SEXP self__);
SEXP savvy_ArimaHandle_residuals__ffi(SEXP self__);
SEXP savvy_ArimaHandle_summary_text__ffi(SEXP self__);
SEXP savvy_ArimaHandle_vcov_matrix__ffi(SEXP self__);

// methods and associated functions for BayesCompiledModelHandle
SEXP savvy_BayesCompiledModelHandle_constrain_draw__ffi(SEXP self__, SEXP c_arg__z);
SEXP savvy_BayesCompiledModelHandle_eval_logp__ffi(SEXP self__, SEXP c_arg__z);
SEXP savvy_BayesCompiledModelHandle_eval_logp_and_grad__ffi(SEXP self__, SEXP c_arg__z);
SEXP savvy_BayesCompiledModelHandle_fit_advi__ffi(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_fit_laplace__ffi(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_fit_pathfinder__ffi(SEXP self__, SEXP c_arg__n_paths, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_n_obs__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_obs_names__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_param_names__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_sample_hmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_metropolis__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_nuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_posterior_predictive__ffi(SEXP self__, SEXP c_arg__idata, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_prior_predictive__ffi(SEXP self__, SEXP c_arg__n_draws, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_slice__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_sample_smc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesCompiledModelHandle_unconstrained_dim__ffi(SEXP self__);
SEXP savvy_BayesCompiledModelHandle_unconstrained_names__ffi(SEXP self__);

// methods and associated functions for BayesIdataHandle
SEXP savvy_BayesIdataHandle_bfmi__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_BayesIdataHandle_draws_matrix__ffi(SEXP self__, SEXP c_arg__param);
SEXP savvy_BayesIdataHandle_log_likelihood__ffi(SEXP self__);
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
SEXP savvy_BayesModelHandle_exponential__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__rate);
SEXP savvy_BayesModelHandle_exponential_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__rate);
SEXP savvy_BayesModelHandle_fit_advi__ffi(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_fit_laplace__ffi(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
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
SEXP savvy_BayesModelHandle_sample_hmc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_sample_metropolis__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_sample_nuts__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_sample_slice__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_sample_smc__ffi(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed);
SEXP savvy_BayesModelHandle_student_t__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_student_t_vec__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale);
SEXP savvy_BayesModelHandle_sum__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__vars);
SEXP savvy_BayesModelHandle_uniform__ffi(SEXP self__, SEXP c_arg__name, SEXP c_arg__low, SEXP c_arg__high);

// methods and associated functions for CausalFitHandle
SEXP savvy_CausalFitHandle_coef__ffi(SEXP self__);
SEXP savvy_CausalFitHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_CausalFitHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_CausalFitHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_CausalFitHandle_fit_aipw__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__outcome, SEXP c_arg__propensity, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_did_cs__ffi(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__control_group, SEXP c_arg__method, SEXP c_arg__aggregation, SEXP c_arg__n_boot, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__covariates);
SEXP savvy_CausalFitHandle_fit_did_twfe__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__vcov, SEXP c_arg__x_cov, SEXP c_arg__cluster, SEXP c_arg__lags);
SEXP savvy_CausalFitHandle_fit_dml_irm__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_dml_plr__ffi(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_ipw__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__propensity, SEXP c_arg__stabilized, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed);
SEXP savvy_CausalFitHandle_fit_iv_2sls__ffi(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__estimator, SEXP c_arg__vcov, SEXP c_arg__level, SEXP c_arg__fuller_alpha, SEXP c_arg__x_exog, SEXP c_arg__fe_groups, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_CausalFitHandle_fit_psm__ffi(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__metric, SEXP c_arg__n_neighbors, SEXP c_arg__bias_adjustment, SEXP c_arg__level, SEXP c_arg__caliper, SEXP c_arg__propensity_scores);
SEXP savvy_CausalFitHandle_fit_rd_sharp__ffi(SEXP c_arg__y, SEXP c_arg__running_var, SEXP c_arg__cutoff, SEXP c_arg__kernel, SEXP c_arg__poly_order, SEXP c_arg__level, SEXP c_arg__bandwidth);
SEXP savvy_CausalFitHandle_fit_synth_control__ffi(SEXP c_arg__y_panel, SEXP c_arg__treated_unit, SEXP c_arg__treat_time, SEXP c_arg__ridge, SEXP c_arg__run_placebo);
SEXP savvy_CausalFitHandle_summary_text__ffi(SEXP self__);
SEXP savvy_CausalFitHandle_vcov_matrix__ffi(SEXP self__);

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
SEXP savvy_CoxPhHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__time_col, SEXP c_arg__event_col, SEXP c_arg__ties, SEXP c_arg__robust, SEXP c_arg__penalizer, SEXP c_arg__l1_ratio, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__cluster);
SEXP savvy_CoxPhHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__ties, SEXP c_arg__robust, SEXP c_arg__penalizer, SEXP c_arg__l1_ratio, SEXP c_arg__level, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__cluster, SEXP c_arg__col_names);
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

// methods and associated functions for ElasticNetLearnerHandle
SEXP savvy_ElasticNetLearnerHandle_coef__ffi(SEXP self__);
SEXP savvy_ElasticNetLearnerHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__use_1se, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_ElasticNetLearnerHandle_info__ffi(SEXP self__);
SEXP savvy_ElasticNetLearnerHandle_predict__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for FaHandle
SEXP savvy_FaHandle_details__ffi(SEXP self__);
SEXP savvy_FaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__n_factors, SEXP c_arg__method, SEXP c_arg__rotation, SEXP c_arg__max_iter, SEXP c_arg__tol);
SEXP savvy_FaHandle_scores__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__method);

// methods and associated functions for FeolsHandle
SEXP savvy_FeolsHandle_coef__ffi(SEXP self__);
SEXP savvy_FeolsHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeolsHandle_col_names__ffi(SEXP self__);
SEXP savvy_FeolsHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_FeolsHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_FeolsHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights);
SEXP savvy_FeolsHandle_fit_matrix__ffi(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights);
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

// methods and associated functions for FlemingHarringtonHandle
SEXP savvy_FlemingHarringtonHandle_cumhaz_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_FlemingHarringtonHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__weights);
SEXP savvy_FlemingHarringtonHandle_survival_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_FlemingHarringtonHandle_table__ffi(SEXP self__);

// methods and associated functions for GlmHandle
SEXP savvy_GlmHandle_coef__ffi(SEXP self__);
SEXP savvy_GlmHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_GlmHandle_col_names__ffi(SEXP self__);
SEXP savvy_GlmHandle_confint__ffi(SEXP self__, SEXP c_arg__level);
SEXP savvy_GlmHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_GlmHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__link, SEXP c_arg__link_power);
SEXP savvy_GlmHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__col_names, SEXP c_arg__link, SEXP c_arg__link_power);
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
SEXP savvy_InferSampleHandle_cox_ph_formula__ffi(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__duration_col, SEXP c_arg__event_col, SEXP c_arg__term, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__where_col, SEXP c_arg__where_mask, SEXP c_arg__strata, SEXP c_arg__weights);
SEXP savvy_InferSampleHandle_cox_ph_xy__ffi(SEXP self__, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__strata, SEXP c_arg__weights);
SEXP savvy_InferSampleHandle_cox_time_varying__ffi(SEXP self__, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__event, SEXP c_arg__x, SEXP c_arg__subject_ids, SEXP c_arg__target_col, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__strata, SEXP c_arg__weights);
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

// methods and associated functions for KmHandle
SEXP savvy_KmHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__ci_method, SEXP c_arg__weights);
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

// methods and associated functions for NelsonAalenHandle
SEXP savvy_NelsonAalenHandle_cumhaz_at__ffi(SEXP self__, SEXP c_arg__times);
SEXP savvy_NelsonAalenHandle_fit__ffi(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__weights);
SEXP savvy_NelsonAalenHandle_table__ffi(SEXP self__);

// methods and associated functions for OlsHandle
SEXP savvy_OlsHandle_coef__ffi(SEXP self__);
SEXP savvy_OlsHandle_coef_table__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster);
SEXP savvy_OlsHandle_col_names__ffi(SEXP self__);
SEXP savvy_OlsHandle_confint__ffi(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster);
SEXP savvy_OlsHandle_diagnostics__ffi(SEXP self__);
SEXP savvy_OlsHandle_fit_formula__ffi(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__lags, SEXP c_arg__cluster);
SEXP savvy_OlsHandle_fit_matrix__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__vcov, SEXP c_arg__col_names, SEXP c_arg__lags, SEXP c_arg__cluster);
SEXP savvy_OlsHandle_fitted__ffi(SEXP self__);
SEXP savvy_OlsHandle_predict_df__ffi(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__interval, SEXP c_arg__level);
SEXP savvy_OlsHandle_predict_matrix__ffi(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__interval, SEXP c_arg__level);
SEXP savvy_OlsHandle_residuals__ffi(SEXP self__);
SEXP savvy_OlsHandle_summary_text__ffi(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster);
SEXP savvy_OlsHandle_vcov_matrix__ffi(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster);

// methods and associated functions for PanelFeolsMultiHandle
SEXP savvy_PanelFeolsMultiHandle_fit_multi__ffi(SEXP c_arg__ys, SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights);
SEXP savvy_PanelFeolsMultiHandle_get__ffi(SEXP self__, SEXP c_arg__idx);
SEXP savvy_PanelFeolsMultiHandle_len__ffi(SEXP self__);

// methods and associated functions for PanelPreparedFeolsHandle
SEXP savvy_PanelPreparedFeolsHandle_fit_outcome__ffi(SEXP self__, SEXP c_arg__y, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__vcov, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_PanelPreparedFeolsHandle_fit_outcomes__ffi(SEXP self__, SEXP c_arg__ys, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__vcov, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags);
SEXP savvy_PanelPreparedFeolsHandle_info__ffi(SEXP self__);
SEXP savvy_PanelPreparedFeolsHandle_prepare__ffi(SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights);

// methods and associated functions for PcaHandle
SEXP savvy_PcaHandle_details__ffi(SEXP self__);
SEXP savvy_PcaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__standardize, SEXP c_arg__n_components);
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

// methods and associated functions for QdaHandle
SEXP savvy_QdaHandle_details__ffi(SEXP self__);
SEXP savvy_QdaHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__class_labels, SEXP c_arg__reg_param);
SEXP savvy_QdaHandle_predict__ffi(SEXP self__, SEXP c_arg__x_new);
SEXP savvy_QdaHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x_new);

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

// methods and associated functions for SplineGamClfHandle
SEXP savvy_SplineGamClfHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_SplineGamClfHandle_info__ffi(SEXP self__);
SEXP savvy_SplineGamClfHandle_predict_proba__ffi(SEXP self__, SEXP c_arg__x);

// methods and associated functions for SplineGamRegHandle
SEXP savvy_SplineGamRegHandle_fit__ffi(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__weights);
SEXP savvy_SplineGamRegHandle_info__ffi(SEXP self__);
SEXP savvy_SplineGamRegHandle_predict__ffi(SEXP self__, SEXP c_arg__x);
