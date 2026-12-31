
// clang-format sorts includes unless SortIncludes: Never. However, the ordering
// does matter here. So, we need to disable clang-format for safety.

// clang-format off
#include <stdint.h>
#include <Rinternals.h>
#include <R_ext/Parse.h>
// clang-format on

#include "rust/api.h"

static uintptr_t TAGGED_POINTER_MASK = (uintptr_t)1;

SEXP handle_result(SEXP res_) {
    uintptr_t res = (uintptr_t)res_;

    // An error is indicated by tag.
    if ((res & TAGGED_POINTER_MASK) == 1) {
        // Remove tag
        SEXP res_aligned = (SEXP)(res & ~TAGGED_POINTER_MASK);

        // Currently, there are two types of error cases:
        //
        //   1. Error from Rust code
        //   2. Error from R's C API, which is caught by R_UnwindProtect()
        //
        if (TYPEOF(res_aligned) == CHARSXP) {
            // In case 1, the result is an error message that can be passed to
            // Rf_errorcall() directly.
            Rf_errorcall(R_NilValue, "%s", CHAR(res_aligned));
        } else {
            // In case 2, the result is the token to restart the
            // cleanup process on R's side.
            R_ContinueUnwind(res_aligned);
        }
    }

    return (SEXP)res;
}

SEXP savvy_rs_autodiff_ode_rk45_adjoint__impl(SEXP c_arg__rhs, SEXP c_arg__t0, SEXP c_arg__y0, SEXP c_arg__theta, SEXP c_arg__t_obs, SEXP c_arg__adj_y_obs, SEXP c_arg__fd_eps, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_steps, SEXP c_arg__min_step, SEXP c_arg__safety, SEXP c_arg__fac_min, SEXP c_arg__fac_max, SEXP c_arg__jac_y, SEXP c_arg__jac_theta, SEXP c_arg__init_step, SEXP c_arg__max_step) {
    SEXP res = savvy_rs_autodiff_ode_rk45_adjoint__ffi(c_arg__rhs, c_arg__t0, c_arg__y0, c_arg__theta, c_arg__t_obs, c_arg__adj_y_obs, c_arg__fd_eps, c_arg__abs_tol, c_arg__rel_tol, c_arg__max_steps, c_arg__min_step, c_arg__safety, c_arg__fac_min, c_arg__fac_max, c_arg__jac_y, c_arg__jac_theta, c_arg__init_step, c_arg__max_step);
    return handle_result(res);
}

SEXP savvy_rs_autodiff_ode_rk45_forward_sens__impl(SEXP c_arg__rhs, SEXP c_arg__t0, SEXP c_arg__y0, SEXP c_arg__theta, SEXP c_arg__t_obs, SEXP c_arg__fd_eps, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_steps, SEXP c_arg__min_step, SEXP c_arg__safety, SEXP c_arg__fac_min, SEXP c_arg__fac_max, SEXP c_arg__sens_in_error_control, SEXP c_arg__jac_y, SEXP c_arg__jac_theta, SEXP c_arg__init_step, SEXP c_arg__max_step) {
    SEXP res = savvy_rs_autodiff_ode_rk45_forward_sens__ffi(c_arg__rhs, c_arg__t0, c_arg__y0, c_arg__theta, c_arg__t_obs, c_arg__fd_eps, c_arg__abs_tol, c_arg__rel_tol, c_arg__max_steps, c_arg__min_step, c_arg__safety, c_arg__fac_min, c_arg__fac_max, c_arg__sens_in_error_control, c_arg__jac_y, c_arg__jac_theta, c_arg__init_step, c_arg__max_step);
    return handle_result(res);
}

SEXP savvy_rs_autodiff_quad_gk15__impl(SEXP c_arg__func, SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_autodiff_quad_gk15__ffi(c_arg__func, c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_autodiff_quad_gk15_adaptive__impl(SEXP c_arg__func, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_subdivisions, SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_autodiff_quad_gk15_adaptive__ffi(c_arg__func, c_arg__abs_tol, c_arg__rel_tol, c_arg__max_subdivisions, c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_bayes_bfmi_per_chain__impl(SEXP c_arg__energies) {
    SEXP res = savvy_rs_bayes_bfmi_per_chain__ffi(c_arg__energies);
    return handle_result(res);
}

SEXP savvy_rs_bayes_compare_models__impl(SEXP c_arg__models, SEXP c_arg__method, SEXP c_arg__n_boot, SEXP c_arg__seed) {
    SEXP res = savvy_rs_bayes_compare_models__ffi(c_arg__models, c_arg__method, c_arg__n_boot, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_bayes_ess_adjusted_bh_test_draws__impl(SEXP c_arg__idata, SEXP c_arg__reference, SEXP c_arg__q, SEXP c_arg__max_r_hat, SEXP c_arg__min_ess, SEXP c_arg__param_names) {
    SEXP res = savvy_rs_bayes_ess_adjusted_bh_test_draws__ffi(c_arg__idata, c_arg__reference, c_arg__q, c_arg__max_r_hat, c_arg__min_ess, c_arg__param_names);
    return handle_result(res);
}

SEXP savvy_rs_bayes_ess_adjusted_bh_test_moments__impl(SEXP c_arg__idata, SEXP c_arg__ref_names, SEXP c_arg__ref_means, SEXP c_arg__ref_sds, SEXP c_arg__ref_mean_mcse, SEXP c_arg__ref_second_moment_mcse, SEXP c_arg__q, SEXP c_arg__max_r_hat, SEXP c_arg__min_ess) {
    SEXP res = savvy_rs_bayes_ess_adjusted_bh_test_moments__ffi(c_arg__idata, c_arg__ref_names, c_arg__ref_means, c_arg__ref_sds, c_arg__ref_mean_mcse, c_arg__ref_second_moment_mcse, c_arg__q, c_arg__max_r_hat, c_arg__min_ess);
    return handle_result(res);
}

SEXP savvy_rs_bayes_ess_bulk__impl(SEXP c_arg__chains) {
    SEXP res = savvy_rs_bayes_ess_bulk__ffi(c_arg__chains);
    return handle_result(res);
}

SEXP savvy_rs_bayes_ess_tail__impl(SEXP c_arg__chains) {
    SEXP res = savvy_rs_bayes_ess_tail__ffi(c_arg__chains);
    return handle_result(res);
}

SEXP savvy_rs_bayes_eti__impl(SEXP c_arg__samples, SEXP c_arg__prob) {
    SEXP res = savvy_rs_bayes_eti__ffi(c_arg__samples, c_arg__prob);
    return handle_result(res);
}

SEXP savvy_rs_bayes_exact_gp_lml_and_grad__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__jitter) {
    SEXP res = savvy_rs_bayes_exact_gp_lml_and_grad__ffi(c_arg__x, c_arg__y, c_arg__kernel, c_arg__noise_variance, c_arg__jitter);
    return handle_result(res);
}

SEXP savvy_rs_bayes_factor__impl(SEXP c_arg__log_z_1, SEXP c_arg__log_z_0) {
    SEXP res = savvy_rs_bayes_factor__ffi(c_arg__log_z_1, c_arg__log_z_0);
    return handle_result(res);
}

SEXP savvy_rs_bayes_fit_hierarchical_normal__impl(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__hdi_prob, SEXP c_arg__seed, SEXP c_arg__max_rank) {
    SEXP res = savvy_rs_bayes_fit_hierarchical_normal__ffi(c_arg__y, c_arg__sigma, c_arg__centered, c_arg__mu_prior_loc, c_arg__mu_prior_scale, c_arg__tau_prior_scale, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__mass_matrix, c_arg__hdi_prob, c_arg__seed, c_arg__max_rank);
    return handle_result(res);
}

SEXP savvy_rs_bayes_hdi__impl(SEXP c_arg__samples, SEXP c_arg__prob) {
    SEXP res = savvy_rs_bayes_hdi__ffi(c_arg__samples, c_arg__prob);
    return handle_result(res);
}

SEXP savvy_rs_bayes_hierarchical_normal_model__impl(SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__centered, SEXP c_arg__mu_prior_loc, SEXP c_arg__mu_prior_scale, SEXP c_arg__tau_prior_scale) {
    SEXP res = savvy_rs_bayes_hierarchical_normal_model__ffi(c_arg__y, c_arg__sigma, c_arg__centered, c_arg__mu_prior_loc, c_arg__mu_prior_scale, c_arg__tau_prior_scale);
    return handle_result(res);
}

SEXP savvy_rs_bayes_hsgp_rq_spectral_density_quad__impl(SEXP c_arg__omega, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_bayes_hsgp_rq_spectral_density_quad__ffi(c_arg__omega, c_arg__variance, c_arg__length_scales, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_bayes_hsgp_spectral_density__impl(SEXP c_arg__kernel, SEXP c_arg__omega, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_bayes_hsgp_spectral_density__ffi(c_arg__kernel, c_arg__omega, c_arg__variance, c_arg__length_scales, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_bayes_lm__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__beta_prior_sd, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__seed) {
    SEXP res = savvy_rs_bayes_lm__ffi(c_arg__x, c_arg__y, c_arg__fit_intercept, c_arg__beta_prior_sd, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_bayes_logit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__beta_prior_sd, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__seed) {
    SEXP res = savvy_rs_bayes_logit__ffi(c_arg__x, c_arg__y, c_arg__fit_intercept, c_arg__beta_prior_sd, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_bayes_loo_pit__impl(SEXP c_arg__y, SEXP c_arg__y_rep, SEXP c_arg__log_lik, SEXP c_arg__discrete, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed) {
    SEXP res = savvy_rs_bayes_loo_pit__ffi(c_arg__y, c_arg__y_rep, c_arg__log_lik, c_arg__discrete, c_arg__alpha, c_arg__max_eval_bins, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_bayes_loo_pit_continuous__impl(SEXP c_arg__y, SEXP c_arg__y_rep, SEXP c_arg__log_lik, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_bayes_loo_pit_continuous__ffi(c_arg__y, c_arg__y_rep, c_arg__log_lik, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_bayes_loo_pit_discrete__impl(SEXP c_arg__y, SEXP c_arg__y_rep, SEXP c_arg__log_lik, SEXP c_arg__seed, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_bayes_loo_pit_discrete__ffi(c_arg__y, c_arg__y_rep, c_arg__log_lik, c_arg__seed, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_bayes_loo_pit_discrete_cdf__impl(SEXP c_arg__cdf_lower, SEXP c_arg__cdf_upper, SEXP c_arg__log_lik, SEXP c_arg__seed, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_bayes_loo_pit_discrete_cdf__ffi(c_arg__cdf_lower, c_arg__cdf_upper, c_arg__log_lik, c_arg__seed, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_bayes_mcse_mean__impl(SEXP c_arg__chains) {
    SEXP res = savvy_rs_bayes_mcse_mean__ffi(c_arg__chains);
    return handle_result(res);
}

SEXP savvy_rs_bayes_mcse_sd__impl(SEXP c_arg__chains) {
    SEXP res = savvy_rs_bayes_mcse_sd__ffi(c_arg__chains);
    return handle_result(res);
}

SEXP savvy_rs_bayes_psis_loo__impl(SEXP c_arg__log_lik) {
    SEXP res = savvy_rs_bayes_psis_loo__ffi(c_arg__log_lik);
    return handle_result(res);
}

SEXP savvy_rs_bayes_psis_smooth_log_weights__impl(SEXP c_arg__log_weights, SEXP c_arg__r_eff) {
    SEXP res = savvy_rs_bayes_psis_smooth_log_weights__ffi(c_arg__log_weights, c_arg__r_eff);
    return handle_result(res);
}

SEXP savvy_rs_bayes_quasiseparable_gp1d_lml_and_grad__impl(SEXP c_arg__t, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance) {
    SEXP res = savvy_rs_bayes_quasiseparable_gp1d_lml_and_grad__ffi(c_arg__t, c_arg__y, c_arg__kernel, c_arg__noise_variance);
    return handle_result(res);
}

SEXP savvy_rs_bayes_rhat__impl(SEXP c_arg__chains) {
    SEXP res = savvy_rs_bayes_rhat__ffi(c_arg__chains);
    return handle_result(res);
}

SEXP savvy_rs_bayes_sample_discrete_gibbs__impl(SEXP c_arg__domains, SEXP c_arg__logp_conditional, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_sweeps_per_draw, SEXP c_arg__kernel, SEXP c_arg__scan_order, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__init) {
    SEXP res = savvy_rs_bayes_sample_discrete_gibbs__ffi(c_arg__domains, c_arg__logp_conditional, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__n_sweeps_per_draw, c_arg__kernel, c_arg__scan_order, c_arg__seed, c_arg__param_names, c_arg__init);
    return handle_result(res);
}

SEXP savvy_rs_bayes_savage_dickey_bf__impl(SEXP c_arg__posterior_draws, SEXP c_arg__prior_density_at_null, SEXP c_arg__null_value) {
    SEXP res = savvy_rs_bayes_savage_dickey_bf__ffi(c_arg__posterior_draws, c_arg__prior_density_at_null, c_arg__null_value);
    return handle_result(res);
}

SEXP savvy_rs_bayes_sbc_check__impl(SEXP c_arg__prior_draws_list, SEXP c_arg__posterior_draws_list, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__n_post_draws) {
    SEXP res = savvy_rs_bayes_sbc_check__ffi(c_arg__prior_draws_list, c_arg__posterior_draws_list, c_arg__alpha, c_arg__max_eval_bins, c_arg__seed, c_arg__param_names, c_arg__n_post_draws);
    return handle_result(res);
}

SEXP savvy_rs_bayes_sbc_from_draws__impl(SEXP c_arg__prior_draws, SEXP c_arg__posterior_draws, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__n_post_draws) {
    SEXP res = savvy_rs_bayes_sbc_from_draws__ffi(c_arg__prior_draws, c_arg__posterior_draws, c_arg__alpha, c_arg__max_eval_bins, c_arg__seed, c_arg__param_names, c_arg__n_post_draws);
    return handle_result(res);
}

SEXP savvy_rs_bayes_sbc_from_ranks__impl(SEXP c_arg__ranks, SEXP c_arg__max_rank, SEXP c_arg__alpha, SEXP c_arg__max_eval_bins, SEXP c_arg__param_names) {
    SEXP res = savvy_rs_bayes_sbc_from_ranks__ffi(c_arg__ranks, c_arg__max_rank, c_arg__alpha, c_arg__max_eval_bins, c_arg__param_names);
    return handle_result(res);
}

SEXP savvy_rs_bayes_sparse_gp_objective_and_grad__impl(SEXP c_arg__x, SEXP c_arg__z, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__method, SEXP c_arg__jitter) {
    SEXP res = savvy_rs_bayes_sparse_gp_objective_and_grad__ffi(c_arg__x, c_arg__z, c_arg__y, c_arg__kernel, c_arg__noise_variance, c_arg__method, c_arg__jitter);
    return handle_result(res);
}

SEXP savvy_rs_bayes_waic__impl(SEXP c_arg__log_lik) {
    SEXP res = savvy_rs_bayes_waic__ffi(c_arg__log_lik);
    return handle_result(res);
}

SEXP savvy_rs_causal_attribute_anomalies__impl(SEXP c_arg__scm, SEXP c_arg__target, SEXP c_arg__anomalous_row, SEXP c_arg__columns, SEXP c_arg__scorer, SEXP c_arg__n_background, SEXP c_arg__n_permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_causal_attribute_anomalies__ffi(c_arg__scm, c_arg__target, c_arg__anomalous_row, c_arg__columns, c_arg__scorer, c_arg__n_background, c_arg__n_permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_causal_benchmark_confounder_from_stats__impl(SEXP c_arg__estimate, SEXP c_arg__se, SEXP c_arg__df, SEXP c_arg__r2_dxj, SEXP c_arg__r2_yxj_d, SEXP c_arg__k_d, SEXP c_arg__k_y, SEXP c_arg__q, SEXP c_arg__level) {
    SEXP res = savvy_rs_causal_benchmark_confounder_from_stats__ffi(c_arg__estimate, c_arg__se, c_arg__df, c_arg__r2_dxj, c_arg__r2_yxj_d, c_arg__k_d, c_arg__k_y, c_arg__q, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_causal_blp_test__impl(SEXP c_arg__y_tilde, SEXP c_arg__t_tilde, SEXP c_arg__cate_hat, SEXP c_arg__level) {
    SEXP res = savvy_rs_causal_blp_test__ffi(c_arg__y_tilde, c_arg__t_tilde, c_arg__cate_hat, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_causal_bootstrap_refuter__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds) {
    SEXP res = savvy_rs_causal_bootstrap_refuter__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimator, c_arg__n_sims, c_arg__level, c_arg__seed, c_arg__ml_l, c_arg__ml_m, c_arg__n_folds);
    return handle_result(res);
}

SEXP savvy_rs_causal_ci_test__impl(SEXP c_arg__x, SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__test, SEXP c_arg__num_f, SEXP c_arg__seed, SEXP c_arg__cond, SEXP c_arg__gamma) {
    SEXP res = savvy_rs_causal_ci_test__ffi(c_arg__x, c_arg__a, c_arg__b, c_arg__test, c_arg__num_f, c_arg__seed, c_arg__cond, c_arg__gamma);
    return handle_result(res);
}

SEXP savvy_rs_causal_cinelli_hazlett_sensitivity__impl(SEXP c_arg__estimate, SEXP c_arg__se, SEXP c_arg__df, SEXP c_arg__r2_dz, SEXP c_arg__r2_yz_dx, SEXP c_arg__q, SEXP c_arg__level) {
    SEXP res = savvy_rs_causal_cinelli_hazlett_sensitivity__ffi(c_arg__estimate, c_arg__se, c_arg__df, c_arg__r2_dz, c_arg__r2_yz_dx, c_arg__q, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_causal_covariate_balance_smd__impl(SEXP c_arg__x, SEXP c_arg__treat, SEXP c_arg__weights) {
    SEXP res = savvy_rs_causal_covariate_balance_smd__ffi(c_arg__x, c_arg__treat, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_causal_crump_overlap_mask__impl(SEXP c_arg__propensity, SEXP c_arg__trim_tol) {
    SEXP res = savvy_rs_causal_crump_overlap_mask__ffi(c_arg__propensity, c_arg__trim_tol);
    return handle_result(res);
}

SEXP savvy_rs_causal_data_subset_refuter__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__subset_fraction, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds) {
    SEXP res = savvy_rs_causal_data_subset_refuter__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimator, c_arg__subset_fraction, c_arg__n_sims, c_arg__level, c_arg__seed, c_arg__ml_l, c_arg__ml_m, c_arg__n_folds);
    return handle_result(res);
}

SEXP savvy_rs_causal_distribution_change_attribution__impl(SEXP c_arg__scm_old, SEXP c_arg__scm_new, SEXP c_arg__target, SEXP c_arg__metric, SEXP c_arg__n_samples, SEXP c_arg__n_permutations, SEXP c_arg__seed, SEXP c_arg__fdr_alpha) {
    SEXP res = savvy_rs_causal_distribution_change_attribution__ffi(c_arg__scm_old, c_arg__scm_new, c_arg__target, c_arg__metric, c_arg__n_samples, c_arg__n_permutations, c_arg__seed, c_arg__fdr_alpha);
    return handle_result(res);
}

SEXP savvy_rs_causal_dml_sensitivity_bounds__impl(SEXP c_arg__theta, SEXP c_arg__psi, SEXP c_arg__psi_a, SEXP c_arg__sigma2, SEXP c_arg__nu2, SEXP c_arg__psi_sigma2, SEXP c_arg__psi_nu2, SEXP c_arg__cf_y, SEXP c_arg__cf_d, SEXP c_arg__rho, SEXP c_arg__level, SEXP c_arg__null_hypothesis, SEXP c_arg__riesz_rep, SEXP c_arg__clusters) {
    SEXP res = savvy_rs_causal_dml_sensitivity_bounds__ffi(c_arg__theta, c_arg__psi, c_arg__psi_a, c_arg__sigma2, c_arg__nu2, c_arg__psi_sigma2, c_arg__psi_nu2, c_arg__cf_y, c_arg__cf_d, c_arg__rho, c_arg__level, c_arg__null_hypothesis, c_arg__riesz_rep, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_rs_causal_dummy_outcome_refuter__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds) {
    SEXP res = savvy_rs_causal_dummy_outcome_refuter__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimator, c_arg__n_sims, c_arg__level, c_arg__seed, c_arg__ml_l, c_arg__ml_m, c_arg__n_folds);
    return handle_result(res);
}

SEXP savvy_rs_causal_e_value__impl(SEXP c_arg__estimate, SEXP c_arg__scale, SEXP c_arg__ci_bound) {
    SEXP res = savvy_rs_causal_e_value__ffi(c_arg__estimate, c_arg__scale, c_arg__ci_bound);
    return handle_result(res);
}

SEXP savvy_rs_causal_gates_test__impl(SEXP c_arg__dr_scores, SEXP c_arg__cate_hat, SEXP c_arg__n_groups, SEXP c_arg__level) {
    SEXP res = savvy_rs_causal_gates_test__ffi(c_arg__dr_scores, c_arg__cate_hat, c_arg__n_groups, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_causal_intrinsic_causal_influence__impl(SEXP c_arg__scm, SEXP c_arg__target, SEXP c_arg__metric, SEXP c_arg__n_base, SEXP c_arg__n_rand, SEXP c_arg__n_permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_causal_intrinsic_causal_influence__ffi(c_arg__scm, c_arg__target, c_arg__metric, c_arg__n_base, c_arg__n_rand, c_arg__n_permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_causal_multiplier_bootstrap__impl(SEXP c_arg__estimates, SEXP c_arg__psi, SEXP c_arg__psi_a, SEXP c_arg__n_boot, SEXP c_arg__method, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_rs_causal_multiplier_bootstrap__ffi(c_arg__estimates, c_arg__psi, c_arg__psi_a, c_arg__n_boot, c_arg__method, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_causal_orientation_f1__impl(SEXP c_arg__est_ep, SEXP c_arg__truth_ep) {
    SEXP res = savvy_rs_causal_orientation_f1__ffi(c_arg__est_ep, c_arg__truth_ep);
    return handle_result(res);
}

SEXP savvy_rs_causal_placebo_treatment_refuter__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds) {
    SEXP res = savvy_rs_causal_placebo_treatment_refuter__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimator, c_arg__n_sims, c_arg__level, c_arg__seed, c_arg__ml_l, c_arg__ml_m, c_arg__n_folds);
    return handle_result(res);
}

SEXP savvy_rs_causal_process_propensity__impl(SEXP c_arg__e_raw, SEXP c_arg__d, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__folds) {
    SEXP res = savvy_rs_causal_process_propensity__ffi(c_arg__e_raw, c_arg__d, c_arg__calibration, c_arg__calibration_cv, c_arg__trim, c_arg__clip, c_arg__normalize_ipw, c_arg__seed, c_arg__trim_threshold, c_arg__folds);
    return handle_result(res);
}

SEXP savvy_rs_causal_random_common_cause_refuter__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimator, SEXP c_arg__n_sims, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__n_folds) {
    SEXP res = savvy_rs_causal_random_common_cause_refuter__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimator, c_arg__n_sims, c_arg__level, c_arg__seed, c_arg__ml_l, c_arg__ml_m, c_arg__n_folds);
    return handle_result(res);
}

SEXP savvy_rs_causal_skeleton_f1__impl(SEXP c_arg__est_ep, SEXP c_arg__truth_ep) {
    SEXP res = savvy_rs_causal_skeleton_f1__ffi(c_arg__est_ep, c_arg__truth_ep);
    return handle_result(res);
}

SEXP savvy_rs_causal_structural_hamming_distance__impl(SEXP c_arg__est_ep, SEXP c_arg__truth_ep) {
    SEXP res = savvy_rs_causal_structural_hamming_distance__ffi(c_arg__est_ep, c_arg__truth_ep);
    return handle_result(res);
}

SEXP savvy_rs_causal_uplift_qini_autoc__impl(SEXP c_arg__dr_scores, SEXP c_arg__cate_hat, SEXP c_arg__level) {
    SEXP res = savvy_rs_causal_uplift_qini_autoc__ffi(c_arg__dr_scores, c_arg__cate_hat, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_causal_varsortability__impl(SEXP c_arg__x, SEXP c_arg__directed_adj) {
    SEXP res = savvy_rs_causal_varsortability__ffi(c_arg__x, c_arg__directed_adj);
    return handle_result(res);
}

SEXP savvy_rs_dist_bijector_forward__impl(SEXP c_arg__kind, SEXP c_arg__z, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__dim) {
    SEXP res = savvy_rs_dist_bijector_forward__ffi(c_arg__kind, c_arg__z, c_arg__low, c_arg__high, c_arg__dim);
    return handle_result(res);
}

SEXP savvy_rs_dist_bijector_inverse__impl(SEXP c_arg__kind, SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__dim) {
    SEXP res = savvy_rs_dist_bijector_inverse__ffi(c_arg__kind, c_arg__x, c_arg__low, c_arg__high, c_arg__dim);
    return handle_result(res);
}

SEXP savvy_rs_dist_chisq_cdf__impl(SEXP c_arg__q, SEXP c_arg__df, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_chisq_cdf__ffi(c_arg__q, c_arg__df, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_dist_chisq_pdf__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__log_p) {
    SEXP res = savvy_rs_dist_chisq_pdf__ffi(c_arg__x, c_arg__df, c_arg__log_p);
    return handle_result(res);
}

SEXP savvy_rs_dist_chisq_ppf__impl(SEXP c_arg__p, SEXP c_arg__df, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_chisq_ppf__ffi(c_arg__p, c_arg__df, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_dist_eval_censored__impl(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__x, SEXP c_arg__lo, SEXP c_arg__hi, SEXP c_arg__probs) {
    SEXP res = savvy_rs_dist_eval_censored__ffi(c_arg__base_name, c_arg__base_params, c_arg__x, c_arg__lo, c_arg__hi, c_arg__probs);
    return handle_result(res);
}

SEXP savvy_rs_dist_eval_continuous__impl(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__x, SEXP c_arg__probs) {
    SEXP res = savvy_rs_dist_eval_continuous__ffi(c_arg__name, c_arg__params, c_arg__x, c_arg__probs);
    return handle_result(res);
}

SEXP savvy_rs_dist_eval_discrete__impl(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__k, SEXP c_arg__probs) {
    SEXP res = savvy_rs_dist_eval_discrete__ffi(c_arg__name, c_arg__params, c_arg__k, c_arg__probs);
    return handle_result(res);
}

SEXP savvy_rs_dist_eval_mixture__impl(SEXP c_arg__components, SEXP c_arg__weights, SEXP c_arg__x, SEXP c_arg__probs) {
    SEXP res = savvy_rs_dist_eval_mixture__ffi(c_arg__components, c_arg__weights, c_arg__x, c_arg__probs);
    return handle_result(res);
}

SEXP savvy_rs_dist_eval_multivariate__impl(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__x) {
    SEXP res = savvy_rs_dist_eval_multivariate__ffi(c_arg__name, c_arg__params, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_dist_eval_truncated__impl(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__lo, SEXP c_arg__hi, SEXP c_arg__x, SEXP c_arg__probs) {
    SEXP res = savvy_rs_dist_eval_truncated__ffi(c_arg__base_name, c_arg__base_params, c_arg__lo, c_arg__hi, c_arg__x, c_arg__probs);
    return handle_result(res);
}

SEXP savvy_rs_dist_f_cdf__impl(SEXP c_arg__q, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_f_cdf__ffi(c_arg__q, c_arg__df1, c_arg__df2, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_dist_f_pdf__impl(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__log_p) {
    SEXP res = savvy_rs_dist_f_pdf__ffi(c_arg__x, c_arg__df1, c_arg__df2, c_arg__log_p);
    return handle_result(res);
}

SEXP savvy_rs_dist_f_ppf__impl(SEXP c_arg__p, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_f_ppf__ffi(c_arg__p, c_arg__df1, c_arg__df2, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_dist_lkj_log_normalizer__impl(SEXP c_arg__dim, SEXP c_arg__eta) {
    SEXP res = savvy_rs_dist_lkj_log_normalizer__ffi(c_arg__dim, c_arg__eta);
    return handle_result(res);
}

SEXP savvy_rs_dist_norm_cdf__impl(SEXP c_arg__q, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_norm_cdf__ffi(c_arg__q, c_arg__mean, c_arg__sd, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_dist_norm_pdf__impl(SEXP c_arg__x, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__log_p) {
    SEXP res = savvy_rs_dist_norm_pdf__ffi(c_arg__x, c_arg__mean, c_arg__sd, c_arg__log_p);
    return handle_result(res);
}

SEXP savvy_rs_dist_norm_ppf__impl(SEXP c_arg__p, SEXP c_arg__mean, SEXP c_arg__sd, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_norm_ppf__ffi(c_arg__p, c_arg__mean, c_arg__sd, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_dist_sample_censored__impl(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__n, SEXP c_arg__seed, SEXP c_arg__lo, SEXP c_arg__hi) {
    SEXP res = savvy_rs_dist_sample_censored__ffi(c_arg__base_name, c_arg__base_params, c_arg__n, c_arg__seed, c_arg__lo, c_arg__hi);
    return handle_result(res);
}

SEXP savvy_rs_dist_sample_continuous__impl(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_rs_dist_sample_continuous__ffi(c_arg__name, c_arg__params, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_dist_sample_discrete__impl(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_rs_dist_sample_discrete__ffi(c_arg__name, c_arg__params, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_dist_sample_mixture__impl(SEXP c_arg__components, SEXP c_arg__weights, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_rs_dist_sample_mixture__ffi(c_arg__components, c_arg__weights, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_dist_sample_multivariate__impl(SEXP c_arg__name, SEXP c_arg__params, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_rs_dist_sample_multivariate__ffi(c_arg__name, c_arg__params, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_dist_sample_truncated__impl(SEXP c_arg__base_name, SEXP c_arg__base_params, SEXP c_arg__lo, SEXP c_arg__hi, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_rs_dist_sample_truncated__ffi(c_arg__base_name, c_arg__base_params, c_arg__lo, c_arg__hi, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_dist_t_cdf__impl(SEXP c_arg__q, SEXP c_arg__df, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_t_cdf__ffi(c_arg__q, c_arg__df, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_dist_t_pdf__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__log_p) {
    SEXP res = savvy_rs_dist_t_pdf__ffi(c_arg__x, c_arg__df, c_arg__log_p);
    return handle_result(res);
}

SEXP savvy_rs_dist_t_ppf__impl(SEXP c_arg__p, SEXP c_arg__df, SEXP c_arg__lower_tail) {
    SEXP res = savvy_rs_dist_t_ppf__ffi(c_arg__p, c_arg__df, c_arg__lower_tail);
    return handle_result(res);
}

SEXP savvy_rs_formula_bspline_basis__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__degree, SEXP c_arg__include_intercept) {
    SEXP res = savvy_rs_formula_bspline_basis__ffi(c_arg__x, c_arg__df, c_arg__degree, c_arg__include_intercept);
    return handle_result(res);
}

SEXP savvy_rs_formula_contrast_matrix__impl(SEXP c_arg__kind, SEXP c_arg__n_levels, SEXP c_arg__ref_level, SEXP c_arg__full_rank, SEXP c_arg__levels) {
    SEXP res = savvy_rs_formula_contrast_matrix__ffi(c_arg__kind, c_arg__n_levels, c_arg__ref_level, c_arg__full_rank, c_arg__levels);
    return handle_result(res);
}

SEXP savvy_rs_formula_materialize__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__missing) {
    SEXP res = savvy_rs_formula_materialize__ffi(c_arg__formula, c_arg__data, c_arg__missing);
    return handle_result(res);
}

SEXP savvy_rs_formula_natural_spline_basis__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__include_intercept) {
    SEXP res = savvy_rs_formula_natural_spline_basis__ffi(c_arg__x, c_arg__df, c_arg__include_intercept);
    return handle_result(res);
}

SEXP savvy_rs_formula_parse_multi__impl(SEXP c_arg__formula) {
    SEXP res = savvy_rs_formula_parse_multi__ffi(c_arg__formula);
    return handle_result(res);
}

SEXP savvy_rs_formula_poly_basis__impl(SEXP c_arg__x, SEXP c_arg__degree, SEXP c_arg__raw) {
    SEXP res = savvy_rs_formula_poly_basis__ffi(c_arg__x, c_arg__degree, c_arg__raw);
    return handle_result(res);
}

SEXP savvy_rs_formula_referenced_vars__impl(SEXP c_arg__formula, SEXP c_arg__is_multi) {
    SEXP res = savvy_rs_formula_referenced_vars__ffi(c_arg__formula, c_arg__is_multi);
    return handle_result(res);
}

SEXP savvy_rs_infer_ess_basic_matrix__impl(SEXP c_arg__draws) {
    SEXP res = savvy_rs_infer_ess_basic_matrix__ffi(c_arg__draws);
    return handle_result(res);
}

SEXP savvy_rs_infer_hac_mean_test__impl(SEXP c_arg__x, SEXP c_arg__kernel, SEXP c_arg__small_sample_adjust, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto) {
    SEXP res = savvy_rs_infer_hac_mean_test__ffi(c_arg__x, c_arg__kernel, c_arg__small_sample_adjust, c_arg__lags, c_arg__bandwidth, c_arg__auto);
    return handle_result(res);
}

SEXP savvy_rs_infer_pool_rubin_d1__impl(SEXP c_arg__q_mat, SEXP c_arg__u_list, SEXP c_arg__alpha, SEXP c_arg__null_vec, SEXP c_arg__df_com) {
    SEXP res = savvy_rs_infer_pool_rubin_d1__ffi(c_arg__q_mat, c_arg__u_list, c_arg__alpha, c_arg__null_vec, c_arg__df_com);
    return handle_result(res);
}

SEXP savvy_rs_infer_pool_rubin_d2__impl(SEXP c_arg__d_stats, SEXP c_arg__k) {
    SEXP res = savvy_rs_infer_pool_rubin_d2__ffi(c_arg__d_stats, c_arg__k);
    return handle_result(res);
}

SEXP savvy_rs_infer_pool_rubin_d2_estimate_vecs__impl(SEXP c_arg__vecs, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null_vec, SEXP c_arg__psd_policy, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule) {
    SEXP res = savvy_rs_infer_pool_rubin_d2_estimate_vecs__ffi(c_arg__vecs, c_arg__vcov, c_arg__alpha, c_arg__null_vec, c_arg__psd_policy, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule);
    return handle_result(res);
}

SEXP savvy_rs_infer_pool_rubin_estimate_vecs__impl(SEXP c_arg__vecs, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__df_com, SEXP c_arg__psd_policy, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule) {
    SEXP res = savvy_rs_infer_pool_rubin_estimate_vecs__ffi(c_arg__vecs, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__df_com, c_arg__psd_policy, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule);
    return handle_result(res);
}

SEXP savvy_rs_infer_pool_rubin_estimates__impl(SEXP c_arg__batch, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__df_com, SEXP c_arg__psd_policy, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule) {
    SEXP res = savvy_rs_infer_pool_rubin_estimates__ffi(c_arg__batch, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__df_com, c_arg__psd_policy, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule);
    return handle_result(res);
}

SEXP savvy_rs_infer_pool_rubin_multivar__impl(SEXP c_arg__q_mat, SEXP c_arg__u_list, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__names, SEXP c_arg__df_com) {
    SEXP res = savvy_rs_infer_pool_rubin_multivar__ffi(c_arg__q_mat, c_arg__u_list, c_arg__alpha, c_arg__null, c_arg__names, c_arg__df_com);
    return handle_result(res);
}

SEXP savvy_rs_infer_pool_rubin_scalar__impl(SEXP c_arg__q, SEXP c_arg__u, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__df_com) {
    SEXP res = savvy_rs_infer_pool_rubin_scalar__ffi(c_arg__q, c_arg__u, c_arg__alpha, c_arg__null, c_arg__df_com);
    return handle_result(res);
}

SEXP savvy_rs_linalg_banded_spd_trace_ainv_b__impl(SEXP c_arg__a_lower_bands, SEXP c_arg__b_lower_bands) {
    SEXP res = savvy_rs_linalg_banded_spd_trace_ainv_b__ffi(c_arg__a_lower_bands, c_arg__b_lower_bands);
    return handle_result(res);
}

SEXP savvy_rs_linalg_cholesky_inverse__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_cholesky_inverse__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_cholesky_logdet__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_cholesky_logdet__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_cholesky_solve__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_cholesky_solve__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_cholesky_with_jitter__impl(SEXP c_arg__a, SEXP c_arg__scale_floor) {
    SEXP res = savvy_rs_linalg_cholesky_with_jitter__ffi(c_arg__a, c_arg__scale_floor);
    return handle_result(res);
}

SEXP savvy_rs_linalg_col_piv_qr_ls__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_linalg_col_piv_qr_ls__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_linalg_equilibrated_cholesky_solve__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__adaptive_jitter) {
    SEXP res = savvy_rs_linalg_equilibrated_cholesky_solve__ffi(c_arg__a, c_arg__b, c_arg__adaptive_jitter);
    return handle_result(res);
}

SEXP savvy_rs_linalg_equilibrated_lu_solve__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_equilibrated_lu_solve__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_factor_equilibrated_qr_mat__impl(SEXP c_arg__a, SEXP c_arg__rel_tol_rows) {
    SEXP res = savvy_rs_linalg_factor_equilibrated_qr_mat__ffi(c_arg__a, c_arg__rel_tol_rows);
    return handle_result(res);
}

SEXP savvy_rs_linalg_gen_sym_eig__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_gen_sym_eig__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_generalized_eigenvalues__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_generalized_eigenvalues__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_gram_xtwx__impl(SEXP c_arg__x, SEXP c_arg__w) {
    SEXP res = savvy_rs_linalg_gram_xtwx__ffi(c_arg__x, c_arg__w);
    return handle_result(res);
}

SEXP savvy_rs_linalg_gram_xtx__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_linalg_gram_xtx__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_linalg_hdfe_demean__impl(SEXP c_arg__cols, SEXP c_arg__fe_groups, SEXP c_arg__drop_singletons, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__weights, SEXP c_arg__slopes) {
    SEXP res = savvy_rs_linalg_hdfe_demean__ffi(c_arg__cols, c_arg__fe_groups, c_arg__drop_singletons, c_arg__tol, c_arg__max_iter, c_arg__weights, c_arg__slopes);
    return handle_result(res);
}

SEXP savvy_rs_linalg_inv_sqrt_psd__impl(SEXP c_arg__a, SEXP c_arg__rel_tol) {
    SEXP res = savvy_rs_linalg_inv_sqrt_psd__ffi(c_arg__a, c_arg__rel_tol);
    return handle_result(res);
}

SEXP savvy_rs_linalg_khatri_rao__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_khatri_rao__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_kronecker__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_kronecker__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_low_rank_plus_diag_matvec__impl(SEXP c_arg__alpha, SEXP c_arg__b, SEXP c_arg__diag, SEXP c_arg__v) {
    SEXP res = savvy_rs_linalg_low_rank_plus_diag_matvec__ffi(c_arg__alpha, c_arg__b, c_arg__diag, c_arg__v);
    return handle_result(res);
}

SEXP savvy_rs_linalg_low_rank_plus_diag_quad_form__impl(SEXP c_arg__alpha, SEXP c_arg__b, SEXP c_arg__diag, SEXP c_arg__v) {
    SEXP res = savvy_rs_linalg_low_rank_plus_diag_quad_form__ffi(c_arg__alpha, c_arg__b, c_arg__diag, c_arg__v);
    return handle_result(res);
}

SEXP savvy_rs_linalg_lu_det__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_lu_det__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_lu_inverse__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_lu_inverse__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_lu_solve__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_lu_solve__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_nearest_psd__impl(SEXP c_arg__a, SEXP c_arg__min_eig) {
    SEXP res = savvy_rs_linalg_nearest_psd__ffi(c_arg__a, c_arg__min_eig);
    return handle_result(res);
}

SEXP savvy_rs_linalg_psd_pinv__impl(SEXP c_arg__a, SEXP c_arg__rel_tol) {
    SEXP res = savvy_rs_linalg_psd_pinv__ffi(c_arg__a, c_arg__rel_tol);
    return handle_result(res);
}

SEXP savvy_rs_linalg_real_eigenvalues__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_real_eigenvalues__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_shrink_off_diagonal__impl(SEXP c_arg__mat, SEXP c_arg__shrinkage) {
    SEXP res = savvy_rs_linalg_shrink_off_diagonal__ffi(c_arg__mat, c_arg__shrinkage);
    return handle_result(res);
}

SEXP savvy_rs_linalg_solve_banded_spd__impl(SEXP c_arg__lower_bands, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_solve_banded_spd__ffi(c_arg__lower_bands, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_solve_discrete_lyapunov__impl(SEXP c_arg__a, SEXP c_arg__q) {
    SEXP res = savvy_rs_linalg_solve_discrete_lyapunov__ffi(c_arg__a, c_arg__q);
    return handle_result(res);
}

SEXP savvy_rs_linalg_solve_discrete_sylvester__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__c) {
    SEXP res = savvy_rs_linalg_solve_discrete_sylvester__ffi(c_arg__a, c_arg__b, c_arg__c);
    return handle_result(res);
}

SEXP savvy_rs_linalg_solve_symmetric_toeplitz__impl(SEXP c_arg__first_col, SEXP c_arg__rhs) {
    SEXP res = savvy_rs_linalg_solve_symmetric_toeplitz__ffi(c_arg__first_col, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_rs_linalg_sparse_csc_solve_spd_cg__impl(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__col_ptr, SEXP c_arg__row_idx, SEXP c_arg__values, SEXP c_arg__b, SEXP c_arg__tol, SEXP c_arg__max_iter) {
    SEXP res = savvy_rs_linalg_sparse_csc_solve_spd_cg__ffi(c_arg__nrows, c_arg__ncols, c_arg__col_ptr, c_arg__row_idx, c_arg__values, c_arg__b, c_arg__tol, c_arg__max_iter);
    return handle_result(res);
}

SEXP savvy_rs_linalg_sparse_csc_solve_spd_cholesky__impl(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__col_ptr, SEXP c_arg__row_idx, SEXP c_arg__values, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_sparse_csc_solve_spd_cholesky__ffi(c_arg__nrows, c_arg__ncols, c_arg__col_ptr, c_arg__row_idx, c_arg__values, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_sparse_csc_spmv__impl(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__col_ptr, SEXP c_arg__row_idx, SEXP c_arg__values, SEXP c_arg__x) {
    SEXP res = savvy_rs_linalg_sparse_csc_spmv__ffi(c_arg__nrows, c_arg__ncols, c_arg__col_ptr, c_arg__row_idx, c_arg__values, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_linalg_sparse_spd_trace_ainv_b__impl(SEXP c_arg__n, SEXP c_arg__a_col_ptr, SEXP c_arg__a_row_idx, SEXP c_arg__a_values, SEXP c_arg__b_col_ptr, SEXP c_arg__b_row_idx, SEXP c_arg__b_values) {
    SEXP res = savvy_rs_linalg_sparse_spd_trace_ainv_b__ffi(c_arg__n, c_arg__a_col_ptr, c_arg__a_row_idx, c_arg__a_values, c_arg__b_col_ptr, c_arg__b_row_idx, c_arg__b_values);
    return handle_result(res);
}

SEXP savvy_rs_linalg_svd__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_linalg_svd__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_linalg_svd_cond__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_svd_cond__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_svd_pinv__impl(SEXP c_arg__x, SEXP c_arg__tol) {
    SEXP res = savvy_rs_linalg_svd_pinv__ffi(c_arg__x, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_linalg_svd_rank__impl(SEXP c_arg__a, SEXP c_arg__tol) {
    SEXP res = savvy_rs_linalg_svd_rank__ffi(c_arg__a, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_linalg_svd_solve_ls__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__tol) {
    SEXP res = savvy_rs_linalg_svd_solve_ls__ffi(c_arg__a, c_arg__b, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_linalg_sym_eig__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_sym_eig__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_sym_eig_participation_ratio__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_sym_eig_participation_ratio__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_sym_eig_sqrt_psd__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_sym_eig_sqrt_psd__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_symmetric_inverse_or_pinv__impl(SEXP c_arg__a) {
    SEXP res = savvy_rs_linalg_symmetric_inverse_or_pinv__ffi(c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_linalg_woodbury_update__impl(SEXP c_arg__a_inv, SEXP c_arg__u, SEXP c_arg__c_inv, SEXP c_arg__v) {
    SEXP res = savvy_rs_linalg_woodbury_update__ffi(c_arg__a_inv, c_arg__u, c_arg__c_inv, c_arg__v);
    return handle_result(res);
}

SEXP savvy_rs_multivar_bivariate_normal_cdf__impl(SEXP c_arg__h, SEXP c_arg__k, SEXP c_arg__rho) {
    SEXP res = savvy_rs_multivar_bivariate_normal_cdf__ffi(c_arg__h, c_arg__k, c_arg__rho);
    return handle_result(res);
}

SEXP savvy_rs_multivar_box_m__impl(SEXP c_arg__groups_list) {
    SEXP res = savvy_rs_multivar_box_m__ffi(c_arg__groups_list);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_aitchison_center__impl(SEXP c_arg__x, SEXP c_arg__kappa) {
    SEXP res = savvy_rs_multivar_coda_aitchison_center__ffi(c_arg__x, c_arg__kappa);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_aitchison_distance__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_multivar_coda_aitchison_distance__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_alr__impl(SEXP c_arg__x, SEXP c_arg__ref_idx) {
    SEXP res = savvy_rs_multivar_coda_alr__ffi(c_arg__x, c_arg__ref_idx);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_closure__impl(SEXP c_arg__x, SEXP c_arg__kappa) {
    SEXP res = savvy_rs_multivar_coda_closure__ffi(c_arg__x, c_arg__kappa);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_clr__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_multivar_coda_clr__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_ilr__impl(SEXP c_arg__x, SEXP c_arg__basis, SEXP c_arg__sbp) {
    SEXP res = savvy_rs_multivar_coda_ilr__ffi(c_arg__x, c_arg__basis, c_arg__sbp);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_ilr_basis_matrix__impl(SEXP c_arg__d, SEXP c_arg__basis, SEXP c_arg__sbp) {
    SEXP res = savvy_rs_multivar_coda_ilr_basis_matrix__ffi(c_arg__d, c_arg__basis, c_arg__sbp);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_inv_alr__impl(SEXP c_arg__y, SEXP c_arg__kappa, SEXP c_arg__ref_idx) {
    SEXP res = savvy_rs_multivar_coda_inv_alr__ffi(c_arg__y, c_arg__kappa, c_arg__ref_idx);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_inv_clr__impl(SEXP c_arg__z, SEXP c_arg__kappa) {
    SEXP res = savvy_rs_multivar_coda_inv_clr__ffi(c_arg__z, c_arg__kappa);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_inv_ilr__impl(SEXP c_arg__v, SEXP c_arg__basis, SEXP c_arg__kappa, SEXP c_arg__sbp) {
    SEXP res = savvy_rs_multivar_coda_inv_ilr__ffi(c_arg__v, c_arg__basis, c_arg__kappa, c_arg__sbp);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_replace_zeros__impl(SEXP c_arg__x, SEXP c_arg__detection_limits, SEXP c_arg__kappa) {
    SEXP res = savvy_rs_multivar_coda_replace_zeros__ffi(c_arg__x, c_arg__detection_limits, c_arg__kappa);
    return handle_result(res);
}

SEXP savvy_rs_multivar_coda_variation_matrix__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_multivar_coda_variation_matrix__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_multivar_ewma_cov__impl(SEXP c_arg__x, SEXP c_arg__half_life, SEXP c_arg__diag_shrinkage) {
    SEXP res = savvy_rs_multivar_ewma_cov__ffi(c_arg__x, c_arg__half_life, c_arg__diag_shrinkage);
    return handle_result(res);
}

SEXP savvy_rs_multivar_fast_ica__impl(SEXP c_arg__x, SEXP c_arg__algorithm, SEXP c_arg__fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_components) {
    SEXP res = savvy_rs_multivar_fast_ica__ffi(c_arg__x, c_arg__algorithm, c_arg__fun, c_arg__max_iter, c_arg__tol, c_arg__seed, c_arg__n_components);
    return handle_result(res);
}

SEXP savvy_rs_multivar_graphical_lasso__impl(SEXP c_arg__sample_cov, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter) {
    SEXP res = savvy_rs_multivar_graphical_lasso__ffi(c_arg__sample_cov, c_arg__alpha, c_arg__tol, c_arg__max_iter);
    return handle_result(res);
}

SEXP savvy_rs_multivar_henze_zirkler_test__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_multivar_henze_zirkler_test__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_multivar_hill_estimator__impl(SEXP c_arg__data, SEXP c_arg__k) {
    SEXP res = savvy_rs_multivar_hill_estimator__ffi(c_arg__data, c_arg__k);
    return handle_result(res);
}

SEXP savvy_rs_multivar_hotelling_t2_1samp__impl(SEXP c_arg__x, SEXP c_arg__mu0) {
    SEXP res = savvy_rs_multivar_hotelling_t2_1samp__ffi(c_arg__x, c_arg__mu0);
    return handle_result(res);
}

SEXP savvy_rs_multivar_hotelling_t2_2samp__impl(SEXP c_arg__x1, SEXP c_arg__x2) {
    SEXP res = savvy_rs_multivar_hotelling_t2_2samp__ffi(c_arg__x1, c_arg__x2);
    return handle_result(res);
}

SEXP savvy_rs_multivar_lca_blrt__impl(SEXP c_arg__y, SEXP c_arg__c_null, SEXP c_arg__n_boot, SEXP c_arg__dirichlet_prior, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_categories) {
    SEXP res = savvy_rs_multivar_lca_blrt__ffi(c_arg__y, c_arg__c_null, c_arg__n_boot, c_arg__dirichlet_prior, c_arg__n_init, c_arg__max_iter, c_arg__tol, c_arg__seed, c_arg__n_categories);
    return handle_result(res);
}

SEXP savvy_rs_multivar_ledoit_wolf__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_multivar_ledoit_wolf__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_multivar_ledoit_wolf_low_rank__impl(SEXP c_arg__x, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_multivar_ledoit_wolf_low_rank__ffi(c_arg__x, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_multivar_ledoit_wolf_pairwise_nan__impl(SEXP c_arg__x, SEXP c_arg__min_periods, SEXP c_arg__ddof, SEXP c_arg__low_overlap) {
    SEXP res = savvy_rs_multivar_ledoit_wolf_pairwise_nan__ffi(c_arg__x, c_arg__min_periods, c_arg__ddof, c_arg__low_overlap);
    return handle_result(res);
}

SEXP savvy_rs_multivar_ledoit_wolf_with_ddof__impl(SEXP c_arg__x, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_multivar_ledoit_wolf_with_ddof__ffi(c_arg__x, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_multivar_lpa_blrt__impl(SEXP c_arg__x, SEXP c_arg__c_null, SEXP c_arg__n_boot, SEXP c_arg__profile, SEXP c_arg__reg_covar, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed) {
    SEXP res = savvy_rs_multivar_lpa_blrt__ffi(c_arg__x, c_arg__c_null, c_arg__n_boot, c_arg__profile, c_arg__reg_covar, c_arg__n_init, c_arg__max_iter, c_arg__tol, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_multivar_lr_dif__impl(SEXP c_arg__responses, SEXP c_arg__focal_mask, SEXP c_arg__dif_type, SEXP c_arg__n_factors, SEXP c_arg__rasch_fixed_slope, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__item_types, SEXP c_arg__n_quad, SEXP c_arg__factor_mask, SEXP c_arg__guessing_prior) {
    SEXP res = savvy_rs_multivar_lr_dif__ffi(c_arg__responses, c_arg__focal_mask, c_arg__dif_type, c_arg__n_factors, c_arg__rasch_fixed_slope, c_arg__max_iter, c_arg__tol, c_arg__item_types, c_arg__n_quad, c_arg__factor_mask, c_arg__guessing_prior);
    return handle_result(res);
}

SEXP savvy_rs_multivar_manova__impl(SEXP c_arg__y, SEXP c_arg__groups) {
    SEXP res = savvy_rs_multivar_manova__ffi(c_arg__y, c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_multivar_mantel_haenszel_dif__impl(SEXP c_arg__responses, SEXP c_arg__focal_mask, SEXP c_arg__yates_correction) {
    SEXP res = savvy_rs_multivar_mantel_haenszel_dif__ffi(c_arg__responses, c_arg__focal_mask, c_arg__yates_correction);
    return handle_result(res);
}

SEXP savvy_rs_multivar_mardia_test__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_multivar_mardia_test__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_multivar_mds__impl(SEXP c_arg__dissimilarities, SEXP c_arg__n_components, SEXP c_arg__method, SEXP c_arg__tie_handling, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__weights) {
    SEXP res = savvy_rs_multivar_mds__ffi(c_arg__dissimilarities, c_arg__n_components, c_arg__method, c_arg__tie_handling, c_arg__n_init, c_arg__max_iter, c_arg__tol, c_arg__seed, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_multivar_mean_residual_life__impl(SEXP c_arg__data, SEXP c_arg__thresholds, SEXP c_arg__level) {
    SEXP res = savvy_rs_multivar_mean_residual_life__ffi(c_arg__data, c_arg__thresholds, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_multivar_oas_cov__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_multivar_oas_cov__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_multivar_pickands_estimator__impl(SEXP c_arg__data, SEXP c_arg__k) {
    SEXP res = savvy_rs_multivar_pickands_estimator__ffi(c_arg__data, c_arg__k);
    return handle_result(res);
}

SEXP savvy_rs_multivar_polychoric_corr__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__zero_add) {
    SEXP res = savvy_rs_multivar_polychoric_corr__ffi(c_arg__x, c_arg__y, c_arg__zero_add);
    return handle_result(res);
}

SEXP savvy_rs_multivar_polychoric_matrix__impl(SEXP c_arg__data, SEXP c_arg__zero_add) {
    SEXP res = savvy_rs_multivar_polychoric_matrix__ffi(c_arg__data, c_arg__zero_add);
    return handle_result(res);
}

SEXP savvy_rs_multivar_polychoric_matrix_list__impl(SEXP c_arg__columns, SEXP c_arg__zero_add) {
    SEXP res = savvy_rs_multivar_polychoric_matrix_list__ffi(c_arg__columns, c_arg__zero_add);
    return handle_result(res);
}

SEXP savvy_rs_multivar_polyserial_corr__impl(SEXP c_arg__x_cont, SEXP c_arg__y_ord) {
    SEXP res = savvy_rs_multivar_polyserial_corr__ffi(c_arg__x_cont, c_arg__y_ord);
    return handle_result(res);
}

SEXP savvy_rs_multivar_pseudo_observations__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_multivar_pseudo_observations__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_multivar_sample_cov_low_rank__impl(SEXP c_arg__x, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_multivar_sample_cov_low_rank__ffi(c_arg__x, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_multivar_sem__impl(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__estimator, SEXP c_arg__se, SEXP c_arg__std_lv) {
    SEXP res = savvy_rs_multivar_sem__ffi(c_arg__syntax, c_arg__data, c_arg__col_names, c_arg__estimator, c_arg__se, c_arg__std_lv);
    return handle_result(res);
}

SEXP savvy_rs_multivar_sem_fiml__impl(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__std_lv, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_multivar_sem_fiml__ffi(c_arg__syntax, c_arg__data, c_arg__col_names, c_arg__std_lv, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_multivar_sem_wlsmv__impl(SEXP c_arg__syntax, SEXP c_arg__data, SEXP c_arg__col_names, SEXP c_arg__std_lv, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_multivar_sem_wlsmv__ffi(c_arg__syntax, c_arg__data, c_arg__col_names, c_arg__std_lv, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_multivar_tetrachoric_corr__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__zero_add) {
    SEXP res = savvy_rs_multivar_tetrachoric_corr__ffi(c_arg__x, c_arg__y, c_arg__zero_add);
    return handle_result(res);
}

SEXP savvy_rs_na_validate_integer__impl(SEXP c_arg__x, SEXP c_arg__missing) {
    SEXP res = savvy_rs_na_validate_integer__ffi(c_arg__x, c_arg__missing);
    return handle_result(res);
}

SEXP savvy_rs_na_validate_logical__impl(SEXP c_arg__x, SEXP c_arg__missing) {
    SEXP res = savvy_rs_na_validate_logical__ffi(c_arg__x, c_arg__missing);
    return handle_result(res);
}

SEXP savvy_rs_na_validate_real__impl(SEXP c_arg__x, SEXP c_arg__missing) {
    SEXP res = savvy_rs_na_validate_real__ffi(c_arg__x, c_arg__missing);
    return handle_result(res);
}

SEXP savvy_rs_optim_bfgs__impl(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__grad) {
    SEXP res = savvy_rs_optim_bfgs__ffi(c_arg__par, c_arg__func, c_arg__max_iter, c_arg__grad_tol, c_arg__grad);
    return handle_result(res);
}

SEXP savvy_rs_optim_brent_min__impl(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter) {
    SEXP res = savvy_rs_optim_brent_min__ffi(c_arg__func, c_arg__lower, c_arg__upper, c_arg__tol, c_arg__max_iter);
    return handle_result(res);
}

SEXP savvy_rs_optim_brent_root__impl(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter) {
    SEXP res = savvy_rs_optim_brent_root__ffi(c_arg__func, c_arg__lower, c_arg__upper, c_arg__tol, c_arg__max_iter);
    return handle_result(res);
}

SEXP savvy_rs_optim_compute_lambda_max__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__standardize, SEXP c_arg__fit_intercept, SEXP c_arg__weights) {
    SEXP res = savvy_rs_optim_compute_lambda_max__ffi(c_arg__x, c_arg__y, c_arg__alpha, c_arg__standardize, c_arg__fit_intercept, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_optim_elastic_net_cd__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__weights) {
    SEXP res = savvy_rs_optim_elastic_net_cd__ffi(c_arg__x, c_arg__y, c_arg__lambda, c_arg__alpha, c_arg__fit_intercept, c_arg__non_negative, c_arg__max_iter, c_arg__tol, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_optim_elastic_net_gram_cd__impl(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__x_mean, SEXP c_arg__y_mean, SEXP c_arg__warm_start, SEXP c_arg__penalty_factors) {
    SEXP res = savvy_rs_optim_elastic_net_gram_cd__ffi(c_arg__xtx, c_arg__xty, c_arg__n, c_arg__lambda, c_arg__alpha, c_arg__fit_intercept, c_arg__non_negative, c_arg__max_iter, c_arg__tol, c_arg__x_mean, c_arg__y_mean, c_arg__warm_start, c_arg__penalty_factors);
    return handle_result(res);
}

SEXP savvy_rs_optim_elastic_net_gram_path__impl(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambdas, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__x_mean, SEXP c_arg__y_mean, SEXP c_arg__penalty_factors) {
    SEXP res = savvy_rs_optim_elastic_net_gram_path__ffi(c_arg__xtx, c_arg__xty, c_arg__n, c_arg__lambdas, c_arg__alpha, c_arg__fit_intercept, c_arg__non_negative, c_arg__max_iter, c_arg__tol, c_arg__x_mean, c_arg__y_mean, c_arg__penalty_factors);
    return handle_result(res);
}

SEXP savvy_rs_optim_elastic_net_path__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambdas, SEXP c_arg__alpha, SEXP c_arg__standardize, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__weights, SEXP c_arg__penalty_factors) {
    SEXP res = savvy_rs_optim_elastic_net_path__ffi(c_arg__x, c_arg__y, c_arg__lambdas, c_arg__alpha, c_arg__standardize, c_arg__fit_intercept, c_arg__non_negative, c_arg__max_iter, c_arg__tol, c_arg__weights, c_arg__penalty_factors);
    return handle_result(res);
}

SEXP savvy_rs_optim_fista__impl(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__prox, SEXP c_arg__step_size, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__adaptive_restart, SEXP c_arg__grad) {
    SEXP res = savvy_rs_optim_fista__ffi(c_arg__par, c_arg__func, c_arg__prox, c_arg__step_size, c_arg__max_iter, c_arg__grad_tol, c_arg__adaptive_restart, c_arg__grad);
    return handle_result(res);
}

SEXP savvy_rs_optim_golden_section_min__impl(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__tol, SEXP c_arg__max_iter) {
    SEXP res = savvy_rs_optim_golden_section_min__ffi(c_arg__func, c_arg__lower, c_arg__upper, c_arg__tol, c_arg__max_iter);
    return handle_result(res);
}

SEXP savvy_rs_optim_lbfgs__impl(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__memory, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__grad) {
    SEXP res = savvy_rs_optim_lbfgs__ffi(c_arg__par, c_arg__func, c_arg__memory, c_arg__max_iter, c_arg__grad_tol, c_arg__grad);
    return handle_result(res);
}

SEXP savvy_rs_optim_lbfgs_b__impl(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__grad, SEXP c_arg__lower, SEXP c_arg__upper) {
    SEXP res = savvy_rs_optim_lbfgs_b__ffi(c_arg__par, c_arg__func, c_arg__max_iter, c_arg__grad_tol, c_arg__grad, c_arg__lower, c_arg__upper);
    return handle_result(res);
}

SEXP savvy_rs_optim_levenberg_marquardt__impl(SEXP c_arg__par, SEXP c_arg__residuals, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__initial_damping, SEXP c_arg__jacobian) {
    SEXP res = savvy_rs_optim_levenberg_marquardt__ffi(c_arg__par, c_arg__residuals, c_arg__max_iter, c_arg__grad_tol, c_arg__initial_damping, c_arg__jacobian);
    return handle_result(res);
}

SEXP savvy_rs_optim_nelder_mead__impl(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__f_tol, SEXP c_arg__x_tol, SEXP c_arg__adaptive, SEXP c_arg__max_iter) {
    SEXP res = savvy_rs_optim_nelder_mead__ffi(c_arg__par, c_arg__func, c_arg__f_tol, c_arg__x_tol, c_arg__adaptive, c_arg__max_iter);
    return handle_result(res);
}

SEXP savvy_rs_optim_nn_gram_ridge_active_set__impl(SEXP c_arg__g_psd, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambda, SEXP c_arg__tol, SEXP c_arg__init_coef) {
    SEXP res = savvy_rs_optim_nn_gram_ridge_active_set__ffi(c_arg__g_psd, c_arg__xty, c_arg__n, c_arg__lambda, c_arg__tol, c_arg__init_coef);
    return handle_result(res);
}

SEXP savvy_rs_optim_nnls__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_optim_nnls__ffi(c_arg__x, c_arg__y, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_optim_powell__impl(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__f_tol, SEXP c_arg__x_tol, SEXP c_arg__line_tol) {
    SEXP res = savvy_rs_optim_powell__ffi(c_arg__par, c_arg__func, c_arg__max_iter, c_arg__f_tol, c_arg__x_tol, c_arg__line_tol);
    return handle_result(res);
}

SEXP savvy_rs_optim_project_box_simplex__impl(SEXP c_arg__v, SEXP c_arg__lb, SEXP c_arg__ub, SEXP c_arg__target_sum) {
    SEXP res = savvy_rs_optim_project_box_simplex__ffi(c_arg__v, c_arg__lb, c_arg__ub, c_arg__target_sum);
    return handle_result(res);
}

SEXP savvy_rs_optim_project_simplex__impl(SEXP c_arg__v, SEXP c_arg__radius) {
    SEXP res = savvy_rs_optim_project_simplex__ffi(c_arg__v, c_arg__radius);
    return handle_result(res);
}

SEXP savvy_rs_optim_solve_log_barrier_qp__impl(SEXP c_arg__q, SEXP c_arg__b, SEXP c_arg__tol, SEXP c_arg__max_newton_iter, SEXP c_arg__max_ccd_iter) {
    SEXP res = savvy_rs_optim_solve_log_barrier_qp__ffi(c_arg__q, c_arg__b, c_arg__tol, c_arg__max_newton_iter, c_arg__max_ccd_iter);
    return handle_result(res);
}

SEXP savvy_rs_optim_solve_lp__impl(SEXP c_arg__c_vec, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_optim_solve_lp__ffi(c_arg__c_vec, c_arg__a_mat, c_arg__b_vec, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_optim_solve_qp__impl(SEXP c_arg__h_mat, SEXP c_arg__c_vec, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__g_mat, SEXP c_arg__h_vec) {
    SEXP res = savvy_rs_optim_solve_qp__ffi(c_arg__h_mat, c_arg__c_vec, c_arg__max_iter, c_arg__tol, c_arg__a_mat, c_arg__b_vec, c_arg__g_mat, c_arg__h_vec);
    return handle_result(res);
}

SEXP savvy_rs_optim_solve_quantile_lp__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__tau, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_optim_solve_quantile_lp__ffi(c_arg__x, c_arg__y, c_arg__tau, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_optim_solve_woodbury_admm_qp__impl(SEXP c_arg__diag_q, SEXP c_arg__c, SEXP c_arg__gamma, SEXP c_arg__alpha_relax, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__adaptive_rho, SEXP c_arg__low_rank_b, SEXP c_arg__l1_weight, SEXP c_arg__l1_center, SEXP c_arg__lb, SEXP c_arg__ub, SEXP c_arg__a_mat, SEXP c_arg__a_lo, SEXP c_arg__a_hi, SEXP c_arg__rho, SEXP c_arg__warm_start) {
    SEXP res = savvy_rs_optim_solve_woodbury_admm_qp__ffi(c_arg__diag_q, c_arg__c, c_arg__gamma, c_arg__alpha_relax, c_arg__tol, c_arg__max_iter, c_arg__adaptive_rho, c_arg__low_rank_b, c_arg__l1_weight, c_arg__l1_center, c_arg__lb, c_arg__ub, c_arg__a_mat, c_arg__a_lo, c_arg__a_hi, c_arg__rho, c_arg__warm_start);
    return handle_result(res);
}

SEXP savvy_rs_optim_trust_region_ncg__impl(SEXP c_arg__par, SEXP c_arg__func, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__initial_radius, SEXP c_arg__max_radius, SEXP c_arg__eta, SEXP c_arg__grad, SEXP c_arg__hvp, SEXP c_arg__cg_max_iter) {
    SEXP res = savvy_rs_optim_trust_region_ncg__ffi(c_arg__par, c_arg__func, c_arg__max_iter, c_arg__grad_tol, c_arg__initial_radius, c_arg__max_radius, c_arg__eta, c_arg__grad, c_arg__hvp, c_arg__cg_max_iter);
    return handle_result(res);
}

SEXP savvy_rs_panel_augmented_synth__impl(SEXP c_arg__y_panel, SEXP c_arg__treated_unit, SEXP c_arg__treat_time, SEXP c_arg__scm_ridge, SEXP c_arg__ipm_tol, SEXP c_arg__lambda) {
    SEXP res = savvy_rs_panel_augmented_synth__ffi(c_arg__y_panel, c_arg__treated_unit, c_arg__treat_time, c_arg__scm_ridge, c_arg__ipm_tol, c_arg__lambda);
    return handle_result(res);
}

SEXP savvy_rs_panel_between__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__entity_ids, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_rs_panel_between__ffi(c_arg__y, c_arg__x, c_arg__entity_ids, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__level, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_rs_panel_borusyak_imputation__impl(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level) {
    SEXP res = savvy_rs_panel_borusyak_imputation__ffi(c_arg__y, c_arg__unit_id, c_arg__time_id, c_arg__first_treat, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_panel_dynamic_gmm__impl(SEXP c_arg__y, SEXP c_arg__entity_ids, SEXP c_arg__time_ids, SEXP c_arg__method, SEXP c_arg__lags_y, SEXP c_arg__two_step, SEXP c_arg__windmeijer, SEXP c_arg__collapse, SEXP c_arg__level, SEXP c_arg__x_exog, SEXP c_arg__max_iv_lags, SEXP c_arg__exog_names) {
    SEXP res = savvy_rs_panel_dynamic_gmm__ffi(c_arg__y, c_arg__entity_ids, c_arg__time_ids, c_arg__method, c_arg__lags_y, c_arg__two_step, c_arg__windmeijer, c_arg__collapse, c_arg__level, c_arg__x_exog, c_arg__max_iv_lags, c_arg__exog_names);
    return handle_result(res);
}

SEXP savvy_rs_panel_el_estimating_eq__impl(SEXP c_arg__g, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__bartlett) {
    SEXP res = savvy_rs_panel_el_estimating_eq__ffi(c_arg__g, c_arg__max_iter, c_arg__tol, c_arg__bartlett);
    return handle_result(res);
}

SEXP savvy_rs_panel_el_mean__impl(SEXP c_arg__x, SEXP c_arg__mu0, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__bartlett) {
    SEXP res = savvy_rs_panel_el_mean__ffi(c_arg__x, c_arg__mu0, c_arg__max_iter, c_arg__tol, c_arg__bartlett);
    return handle_result(res);
}

SEXP savvy_rs_panel_el_mean_1d__impl(SEXP c_arg__x, SEXP c_arg__mu0, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__bartlett) {
    SEXP res = savvy_rs_panel_el_mean_1d__ffi(c_arg__x, c_arg__mu0, c_arg__max_iter, c_arg__tol, c_arg__bartlett);
    return handle_result(res);
}

SEXP savvy_rs_panel_el_mean_ci__impl(SEXP c_arg__x, SEXP c_arg__level, SEXP c_arg__bartlett) {
    SEXP res = savvy_rs_panel_el_mean_ci__ffi(c_arg__x, c_arg__level, c_arg__bartlett);
    return handle_result(res);
}

SEXP savvy_rs_panel_event_study__impl(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__ref_period, SEXP c_arg__cluster_by_unit, SEXP c_arg__level, SEXP c_arg__min_event, SEXP c_arg__max_event) {
    SEXP res = savvy_rs_panel_event_study__ffi(c_arg__y, c_arg__unit_id, c_arg__time_id, c_arg__first_treat, c_arg__ref_period, c_arg__cluster_by_unit, c_arg__level, c_arg__min_event, c_arg__max_event);
    return handle_result(res);
}

SEXP savvy_rs_panel_fama_macbeth__impl(SEXP c_arg__returns, SEXP c_arg__factors, SEXP c_arg__se_method, SEXP c_arg__include_intercept, SEXP c_arg__level, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__factor_names) {
    SEXP res = savvy_rs_panel_fama_macbeth__ffi(c_arg__returns, c_arg__factors, c_arg__se_method, c_arg__include_intercept, c_arg__level, c_arg__time_ids, c_arg__hac_lags, c_arg__factor_names);
    return handle_result(res);
}

SEXP savvy_rs_panel_first_difference__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__entity_ids, SEXP c_arg__time_ids, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__require_consecutive, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__lags) {
    SEXP res = savvy_rs_panel_first_difference__ffi(c_arg__y, c_arg__x, c_arg__entity_ids, c_arg__time_ids, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__require_consecutive, c_arg__level, c_arg__col_names, c_arg__cluster, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_rs_panel_hausman_test__impl(SEXP c_arg__fe_beta, SEXP c_arg__fe_vcov, SEXP c_arg__re_beta, SEXP c_arg__re_vcov) {
    SEXP res = savvy_rs_panel_hausman_test__ffi(c_arg__fe_beta, c_arg__fe_vcov, c_arg__re_beta, c_arg__re_vcov);
    return handle_result(res);
}

SEXP savvy_rs_panel_honest_did__impl(SEXP c_arg__beta_hat, SEXP c_arg__vcov, SEXP c_arg__n_pre, SEXP c_arg__l_vec, SEXP c_arg__method, SEXP c_arg__m_bar, SEXP c_arg__m, SEXP c_arg__level) {
    SEXP res = savvy_rs_panel_honest_did__ffi(c_arg__beta_hat, c_arg__vcov, c_arg__n_pre, c_arg__l_vec, c_arg__method, c_arg__m_bar, c_arg__m, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_panel_iv_c_statistic__impl(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__suspect_indices, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__level, SEXP c_arg__x_exog, SEXP c_arg__fe_groups, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights) {
    SEXP res = savvy_rs_panel_iv_c_statistic__ffi(c_arg__y, c_arg__x_endog, c_arg__z_excl, c_arg__suspect_indices, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__small_sample, c_arg__level, c_arg__x_exog, c_arg__fe_groups, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_panel_iv_endogeneity_c_statistic__impl(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__level, SEXP c_arg__x_exog, SEXP c_arg__tested_endog_indices, SEXP c_arg__fe_groups, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights) {
    SEXP res = savvy_rs_panel_iv_endogeneity_c_statistic__ffi(c_arg__y, c_arg__x_endog, c_arg__z_excl, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__small_sample, c_arg__level, c_arg__x_exog, c_arg__tested_endog_indices, c_arg__fe_groups, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_panel_pesaran_cd_test__impl(SEXP c_arg__residuals, SEXP c_arg__entity_ids, SEXP c_arg__time_ids) {
    SEXP res = savvy_rs_panel_pesaran_cd_test__ffi(c_arg__residuals, c_arg__entity_ids, c_arg__time_ids);
    return handle_result(res);
}

SEXP savvy_rs_panel_pooled_ols__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_rs_panel_pooled_ols__ffi(c_arg__y, c_arg__x, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__level, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_rs_panel_random_effects__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__entity_ids, SEXP c_arg__method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_rs_panel_random_effects__ffi(c_arg__y, c_arg__x, c_arg__entity_ids, c_arg__method, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__level, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_rs_panel_rdd_density_test__impl(SEXP c_arg__running_var, SEXP c_arg__cutoff) {
    SEXP res = savvy_rs_panel_rdd_density_test__ffi(c_arg__running_var, c_arg__cutoff);
    return handle_result(res);
}

SEXP savvy_rs_panel_ritest_feols__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__null_value, SEXP c_arg__n_reps, SEXP c_arg__seed, SEXP c_arg__scheme, SEXP c_arg__stat_kind, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__store_draws, SEXP c_arg__fe_groups, SEXP c_arg__strata, SEXP c_arg__perm_clusters, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_rs_panel_ritest_feols__ffi(c_arg__y, c_arg__x, c_arg__target_col, c_arg__null_value, c_arg__n_reps, c_arg__seed, c_arg__scheme, c_arg__stat_kind, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__store_draws, c_arg__fe_groups, c_arg__strata, c_arg__perm_clusters, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_rs_panel_ritest_ols__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__null_value, SEXP c_arg__n_reps, SEXP c_arg__seed, SEXP c_arg__scheme, SEXP c_arg__stat_kind, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__store_draws, SEXP c_arg__strata, SEXP c_arg__perm_clusters, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_rs_panel_ritest_ols__ffi(c_arg__y, c_arg__x, c_arg__target_col, c_arg__null_value, c_arg__n_reps, c_arg__seed, c_arg__scheme, c_arg__stat_kind, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__level, c_arg__missing, c_arg__store_draws, c_arg__strata, c_arg__perm_clusters, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_rs_panel_sun_abraham__impl(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__ref_period, SEXP c_arg__cluster_by_unit, SEXP c_arg__level) {
    SEXP res = savvy_rs_panel_sun_abraham__ffi(c_arg__y, c_arg__unit_id, c_arg__time_id, c_arg__first_treat, c_arg__ref_period, c_arg__cluster_by_unit, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_panel_sur__impl(SEXP c_arg__equations, SEXP c_arg__iterated, SEXP c_arg__debiased_sigma, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level) {
    SEXP res = savvy_rs_panel_sur__ffi(c_arg__equations, c_arg__iterated, c_arg__debiased_sigma, c_arg__max_iter, c_arg__tol, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_panel_synthetic_did__impl(SEXP c_arg__y_panel, SEXP c_arg__treated_units, SEXP c_arg__treat_time, SEXP c_arg__se_method, SEXP c_arg__n_reps, SEXP c_arg__seed, SEXP c_arg__level, SEXP c_arg__ipm_tol, SEXP c_arg__zeta_unit, SEXP c_arg__zeta_time) {
    SEXP res = savvy_rs_panel_synthetic_did__ffi(c_arg__y_panel, c_arg__treated_units, c_arg__treat_time, c_arg__se_method, c_arg__n_reps, c_arg__seed, c_arg__level, c_arg__ipm_tol, c_arg__zeta_unit, c_arg__zeta_time);
    return handle_result(res);
}

SEXP savvy_rs_panel_three_sls__impl(SEXP c_arg__equations, SEXP c_arg__instruments, SEXP c_arg__iterated, SEXP c_arg__debiased_sigma, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level) {
    SEXP res = savvy_rs_panel_three_sls__ffi(c_arg__equations, c_arg__instruments, c_arg__iterated, c_arg__debiased_sigma, c_arg__max_iter, c_arg__tol, c_arg__level);
    return handle_result(res);
}

SEXP savvy_rs_post_datagrid__impl(SEXP c_arg__data, SEXP c_arg__mode, SEXP c_arg__missing, SEXP c_arg__return_weights, SEXP c_arg__overrides, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__categorical_columns) {
    SEXP res = savvy_rs_post_datagrid__ffi(c_arg__data, c_arg__mode, c_arg__missing, c_arg__return_weights, c_arg__overrides, c_arg__weights, c_arg__weight_type, c_arg__categorical_columns);
    return handle_result(res);
}

SEXP savvy_rs_reg_anova_lm_nested__impl(SEXP c_arg__x_models, SEXP c_arg__y) {
    SEXP res = savvy_rs_reg_anova_lm_nested__ffi(c_arg__x_models, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_reg_breusch_godfrey_test__impl(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__nlags) {
    SEXP res = savvy_rs_reg_breusch_godfrey_test__ffi(c_arg__x, c_arg__resid, c_arg__nlags);
    return handle_result(res);
}

SEXP savvy_rs_reg_breusch_pagan_test__impl(SEXP c_arg__x, SEXP c_arg__resid) {
    SEXP res = savvy_rs_reg_breusch_pagan_test__ffi(c_arg__x, c_arg__resid);
    return handle_result(res);
}

SEXP savvy_rs_reg_chow_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__split_idx) {
    SEXP res = savvy_rs_reg_chow_test__ffi(c_arg__x, c_arg__y, c_arg__split_idx);
    return handle_result(res);
}

SEXP savvy_rs_reg_compute_cr2_vcov__impl(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__clusters, SEXP c_arg__weights) {
    SEXP res = savvy_rs_reg_compute_cr2_vcov__ffi(c_arg__x, c_arg__resid, c_arg__clusters, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_reg_compute_sandwich_vcov__impl(SEXP c_arg__x, SEXP c_arg__resid, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__weights, SEXP c_arg__small_sample_correction) {
    SEXP res = savvy_rs_reg_compute_sandwich_vcov__ffi(c_arg__x, c_arg__resid, c_arg__vcov_kind, c_arg__hac_kernel, c_arg__clip_psd, c_arg__n_boot, c_arg__seed, c_arg__clusters, c_arg__time_ids, c_arg__hac_lags, c_arg__weights, c_arg__small_sample_correction);
    return handle_result(res);
}

SEXP savvy_rs_reg_compute_sandwich_vcov_from_scores__impl(SEXP c_arg__bread, SEXP c_arg__scores, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__df_resid, SEXP c_arg__hat_diag, SEXP c_arg__sigma2, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__weights, SEXP c_arg__small_sample_correction) {
    SEXP res = savvy_rs_reg_compute_sandwich_vcov_from_scores__ffi(c_arg__bread, c_arg__scores, c_arg__vcov_kind, c_arg__hac_kernel, c_arg__clip_psd, c_arg__n_boot, c_arg__seed, c_arg__df_resid, c_arg__hat_diag, c_arg__sigma2, c_arg__clusters, c_arg__time_ids, c_arg__hac_lags, c_arg__weights, c_arg__small_sample_correction);
    return handle_result(res);
}

SEXP savvy_rs_reg_delta_method__impl(SEXP c_arg__params, SEXP c_arg__vcov, SEXP c_arg__g_vals, SEXP c_arg__jac_mat, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_reg_delta_method__ffi(c_arg__params, c_arg__vcov, c_arg__g_vals, c_arg__jac_mat, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_reg_durbin_watson__impl(SEXP c_arg__resid) {
    SEXP res = savvy_rs_reg_durbin_watson__ffi(c_arg__resid);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_beta_reg__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__link, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__col_names, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_beta_reg__ffi(c_arg__x, c_arg__y, c_arg__link, c_arg__max_iter, c_arg__tol, c_arg__alpha, c_arg__col_names, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_debiased_lasso__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__fit_intercept, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__alpha, SEXP c_arg__lambda_init, SEXP c_arg__lambda_nodewise, SEXP c_arg__col_names) {
    SEXP res = savvy_rs_reg_fit_debiased_lasso__ffi(c_arg__x, c_arg__y, c_arg__fit_intercept, c_arg__n_folds, c_arg__seed, c_arg__alpha, c_arg__lambda_init, c_arg__lambda_nodewise, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_elastic_net_cv__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__lambdas) {
    SEXP res = savvy_rs_reg_fit_elastic_net_cv__ffi(c_arg__x, c_arg__y, c_arg__alpha, c_arg__n_folds, c_arg__seed, c_arg__fit_intercept, c_arg__non_negative, c_arg__tol, c_arg__max_iter, c_arg__lambdas);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_gam__impl(SEXP c_arg__x_smooths, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__link, SEXP c_arg__lambdas, SEXP c_arg__x_new, SEXP c_arg__link_power) {
    SEXP res = savvy_rs_reg_fit_gam__ffi(c_arg__x_smooths, c_arg__y, c_arg__family, c_arg__n_basis, c_arg__degree, c_arg__max_iter, c_arg__tol, c_arg__link, c_arg__lambdas, c_arg__x_new, c_arg__link_power);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_gee__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__family, SEXP c_arg__corr_kind, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__link, SEXP c_arg__col_names, SEXP c_arg__x_new, SEXP c_arg__link_power) {
    SEXP res = savvy_rs_reg_fit_gee__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__family, c_arg__corr_kind, c_arg__max_iter, c_arg__tol, c_arg__link, c_arg__col_names, c_arg__x_new, c_arg__link_power);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_glmm__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__family, SEXP c_arg__n_agq, SEXP c_arg__col_names) {
    SEXP res = savvy_rs_reg_fit_glmm__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__family, c_arg__n_agq, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_gls__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__pred_alpha, SEXP c_arg__col_names, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__x_new, SEXP c_arg__small_sample_correction) {
    SEXP res = savvy_rs_reg_fit_gls__ffi(c_arg__x, c_arg__y, c_arg__sigma, c_arg__vcov_kind, c_arg__hac_kernel, c_arg__clip_psd, c_arg__n_boot, c_arg__seed, c_arg__pred_alpha, c_arg__col_names, c_arg__clusters, c_arg__time_ids, c_arg__hac_lags, c_arg__x_new, c_arg__small_sample_correction);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_glsar__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__rho_order, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_reg_fit_glsar__ffi(c_arg__x, c_arg__y, c_arg__rho_order, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_heckman__impl(SEXP c_arg__x_outcome, SEXP c_arg__z_select, SEXP c_arg__y_outcome, SEXP c_arg__selected, SEXP c_arg__col_names) {
    SEXP res = savvy_rs_reg_fit_heckman__ffi(c_arg__x_outcome, c_arg__z_select, c_arg__y_outcome, c_arg__selected, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_hurdle__impl(SEXP c_arg__x_count, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__ridge, SEXP c_arg__x_zero, SEXP c_arg__x_new, SEXP c_arg__x_zero_new) {
    SEXP res = savvy_rs_reg_fit_hurdle__ffi(c_arg__x_count, c_arg__y, c_arg__kind, c_arg__ridge, c_arg__x_zero, c_arg__x_new, c_arg__x_zero_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_kernel_reg__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__kernel, SEXP c_arg__x_eval, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_reg_fit_kernel_reg__ffi(c_arg__x, c_arg__y, c_arg__kind, c_arg__kernel, c_arg__x_eval, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_lmm__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__groups, SEXP c_arg__reml, SEXP c_arg__col_names) {
    SEXP res = savvy_rs_reg_fit_lmm__ffi(c_arg__x, c_arg__y, c_arg__z, c_arg__groups, c_arg__reml, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_logit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__compute_ame, SEXP c_arg__compute_mem, SEXP c_arg__col_names, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_logit__ffi(c_arg__x, c_arg__y, c_arg__ridge, c_arg__compute_ame, c_arg__compute_mem, c_arg__col_names, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_mm__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__seed, SEXP c_arg__col_names, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_mm__ffi(c_arg__x, c_arg__y, c_arg__seed, c_arg__col_names, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_mnlogit__impl(SEXP c_arg__x, SEXP c_arg__y_classes, SEXP c_arg__ridge, SEXP c_arg__n_classes, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_mnlogit__ffi(c_arg__x, c_arg__y_classes, c_arg__ridge, c_arg__n_classes, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_negbin__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_negbin__ffi(c_arg__x, c_arg__y, c_arg__ridge, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_ordered__impl(SEXP c_arg__x, SEXP c_arg__y_levels, SEXP c_arg__link, SEXP c_arg__ridge, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_ordered__ffi(c_arg__x, c_arg__y_levels, c_arg__link, c_arg__ridge, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_penalized_logit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lam, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_penalized_logit__ffi(c_arg__x, c_arg__y, c_arg__lam, c_arg__alpha, c_arg__fit_intercept, c_arg__max_iter, c_arg__tol, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_probit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__compute_ame, SEXP c_arg__compute_mem, SEXP c_arg__col_names, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_probit__ffi(c_arg__x, c_arg__y, c_arg__ridge, c_arg__compute_ame, c_arg__compute_mem, c_arg__col_names, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_quantreg__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__tau, SEXP c_arg__se_method, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__col_names, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_quantreg__ffi(c_arg__x, c_arg__y, c_arg__tau, c_arg__se_method, c_arg__n_boot, c_arg__seed, c_arg__tol, c_arg__max_iter, c_arg__col_names, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_quantreg_multi__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__taus, SEXP c_arg__se_method, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__col_names, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_quantreg_multi__ffi(c_arg__x, c_arg__y, c_arg__taus, c_arg__se_method, c_arg__n_boot, c_arg__seed, c_arg__tol, c_arg__max_iter, c_arg__col_names, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_recursive_ls__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_reg_fit_recursive_ls__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_restricted_ls__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__r_mat, SEXP c_arg__q_vec) {
    SEXP res = savvy_rs_reg_fit_restricted_ls__ffi(c_arg__x, c_arg__y, c_arg__r_mat, c_arg__q_vec);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_ridge_cv__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__criterion, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__lambdas) {
    SEXP res = savvy_rs_reg_fit_ridge_cv__ffi(c_arg__x, c_arg__y, c_arg__criterion, c_arg__fit_intercept, c_arg__non_negative, c_arg__lambdas);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_rlm__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__norm, SEXP c_arg__cov_type, SEXP c_arg__scale_estimator, SEXP c_arg__update_scale, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__tuning, SEXP c_arg__col_names, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_rlm__ffi(c_arg__x, c_arg__y, c_arg__norm, c_arg__cov_type, c_arg__scale_estimator, c_arg__update_scale, c_arg__max_iter, c_arg__tol, c_arg__tuning, c_arg__col_names, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_rolling_ols__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__window, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__min_n_obs) {
    SEXP res = savvy_rs_reg_fit_rolling_ols__ffi(c_arg__x, c_arg__y, c_arg__window, c_arg__missing, c_arg__weights, c_arg__min_n_obs);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_smoothing_spline__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lam, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_smoothing_spline__ffi(c_arg__x, c_arg__y, c_arg__lam, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_tobit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ridge, SEXP c_arg__lower_bound, SEXP c_arg__upper_bound, SEXP c_arg__x_new) {
    SEXP res = savvy_rs_reg_fit_tobit__ffi(c_arg__x, c_arg__y, c_arg__ridge, c_arg__lower_bound, c_arg__upper_bound, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_wls__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__missing, SEXP c_arg__vcov_kind, SEXP c_arg__hac_kernel, SEXP c_arg__clip_psd, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__pred_alpha, SEXP c_arg__col_names, SEXP c_arg__clusters, SEXP c_arg__time_ids, SEXP c_arg__hac_lags, SEXP c_arg__x_new, SEXP c_arg__small_sample_correction) {
    SEXP res = savvy_rs_reg_fit_wls__ffi(c_arg__x, c_arg__y, c_arg__weights, c_arg__weight_type, c_arg__missing, c_arg__vcov_kind, c_arg__hac_kernel, c_arg__clip_psd, c_arg__n_boot, c_arg__seed, c_arg__pred_alpha, c_arg__col_names, c_arg__clusters, c_arg__time_ids, c_arg__hac_lags, c_arg__x_new, c_arg__small_sample_correction);
    return handle_result(res);
}

SEXP savvy_rs_reg_fit_zero_inflated__impl(SEXP c_arg__x_count, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__ridge, SEXP c_arg__x_inflate, SEXP c_arg__x_new, SEXP c_arg__x_inflate_new) {
    SEXP res = savvy_rs_reg_fit_zero_inflated__ffi(c_arg__x_count, c_arg__y, c_arg__kind, c_arg__ridge, c_arg__x_inflate, c_arg__x_new, c_arg__x_inflate_new);
    return handle_result(res);
}

SEXP savvy_rs_reg_fixed_x_knockoffs__impl(SEXP c_arg__x, SEXP c_arg__method, SEXP c_arg__stat, SEXP c_arg__fdr_mode, SEXP c_arg__fdr, SEXP c_arg__fit_intercept, SEXP c_arg__asdp_max_block, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__y) {
    SEXP res = savvy_rs_reg_fixed_x_knockoffs__ffi(c_arg__x, c_arg__method, c_arg__stat, c_arg__fdr_mode, c_arg__fdr, c_arg__fit_intercept, c_arg__asdp_max_block, c_arg__n_folds, c_arg__seed, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_reg_flsa_1d__impl(SEXP c_arg__y, SEXP c_arg__lambda_1, SEXP c_arg__lambda_2) {
    SEXP res = savvy_rs_reg_flsa_1d__ffi(c_arg__y, c_arg__lambda_1, c_arg__lambda_2);
    return handle_result(res);
}

SEXP savvy_rs_reg_fraiman_muniz_depth__impl(SEXP c_arg__curves, SEXP c_arg__grid) {
    SEXP res = savvy_rs_reg_fraiman_muniz_depth__ffi(c_arg__curves, c_arg__grid);
    return handle_result(res);
}

SEXP savvy_rs_reg_goldfeld_quandt_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__split_frac) {
    SEXP res = savvy_rs_reg_goldfeld_quandt_test__ffi(c_arg__x, c_arg__y, c_arg__split_frac);
    return handle_result(res);
}

SEXP savvy_rs_reg_knockoff_threshold__impl(SEXP c_arg__w_stats, SEXP c_arg__fdr, SEXP c_arg__mode) {
    SEXP res = savvy_rs_reg_knockoff_threshold__ffi(c_arg__w_stats, c_arg__fdr, c_arg__mode);
    return handle_result(res);
}

SEXP savvy_rs_reg_likelihood_ratio_test__impl(SEXP c_arg__ll_full, SEXP c_arg__ll_restricted, SEXP c_arg__df_diff) {
    SEXP res = savvy_rs_reg_likelihood_ratio_test__ffi(c_arg__ll_full, c_arg__ll_restricted, c_arg__df_diff);
    return handle_result(res);
}

SEXP savvy_rs_reg_lowess__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__frac, SEXP c_arg__iters, SEXP c_arg__degree) {
    SEXP res = savvy_rs_reg_lowess__ffi(c_arg__x, c_arg__y, c_arg__frac, c_arg__iters, c_arg__degree);
    return handle_result(res);
}

SEXP savvy_rs_reg_model_x_knockoffs__impl(SEXP c_arg__x, SEXP c_arg__method, SEXP c_arg__stat, SEXP c_arg__fdr_mode, SEXP c_arg__fdr, SEXP c_arg__fit_intercept, SEXP c_arg__asdp_max_block, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__y, SEXP c_arg__mu, SEXP c_arg__sigma) {
    SEXP res = savvy_rs_reg_model_x_knockoffs__ffi(c_arg__x, c_arg__method, c_arg__stat, c_arg__fdr_mode, c_arg__fdr, c_arg__fit_intercept, c_arg__asdp_max_block, c_arg__n_folds, c_arg__seed, c_arg__y, c_arg__mu, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_rs_reg_modified_band_depth__impl(SEXP c_arg__curves, SEXP c_arg__grid) {
    SEXP res = savvy_rs_reg_modified_band_depth__ffi(c_arg__curves, c_arg__grid);
    return handle_result(res);
}

SEXP savvy_rs_reg_ols_influence_diagnostics__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights) {
    SEXP res = savvy_rs_reg_ols_influence_diagnostics__ffi(c_arg__x, c_arg__y, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_reg_quadrature_weights__impl(SEXP c_arg__grid, SEXP c_arg__rule) {
    SEXP res = savvy_rs_reg_quadrature_weights__ffi(c_arg__grid, c_arg__rule);
    return handle_result(res);
}

SEXP savvy_rs_reg_ramsey_reset_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_power) {
    SEXP res = savvy_rs_reg_ramsey_reset_test__ffi(c_arg__x, c_arg__y, c_arg__max_power);
    return handle_result(res);
}

SEXP savvy_rs_reg_register_landmark__impl(SEXP c_arg__curves, SEXP c_arg__grid, SEXP c_arg__landmarks) {
    SEXP res = savvy_rs_reg_register_landmark__ffi(c_arg__curves, c_arg__grid, c_arg__landmarks);
    return handle_result(res);
}

SEXP savvy_rs_reg_register_srvf__impl(SEXP c_arg__curves, SEXP c_arg__grid, SEXP c_arg__lambda_warp, SEXP c_arg__max_karcher_iter, SEXP c_arg__dp_nbhd, SEXP c_arg__tol) {
    SEXP res = savvy_rs_reg_register_srvf__ffi(c_arg__curves, c_arg__grid, c_arg__lambda_warp, c_arg__max_karcher_iter, c_arg__dp_nbhd, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_reg_selective_inference_lasso__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lam, SEXP c_arg__sigma, SEXP c_arg__lambda_scale, SEXP c_arg__fit_intercept, SEXP c_arg__alpha, SEXP c_arg__active_tol, SEXP c_arg__kkt_tol, SEXP c_arg__beta_hat) {
    SEXP res = savvy_rs_reg_selective_inference_lasso__ffi(c_arg__x, c_arg__y, c_arg__lam, c_arg__sigma, c_arg__lambda_scale, c_arg__fit_intercept, c_arg__alpha, c_arg__active_tol, c_arg__kkt_tol, c_arg__beta_hat);
    return handle_result(res);
}

SEXP savvy_rs_reg_selective_inference_polyhedral__impl(SEXP c_arg__y, SEXP c_arg__a_mat, SEXP c_arg__b_vec, SEXP c_arg__eta, SEXP c_arg__sigma, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_reg_selective_inference_polyhedral__ffi(c_arg__y, c_arg__a_mat, c_arg__b_vec, c_arg__eta, c_arg__sigma, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_reg_solve_knockoff_s__impl(SEXP c_arg__sigma, SEXP c_arg__method, SEXP c_arg__asdp_max_block) {
    SEXP res = savvy_rs_reg_solve_knockoff_s__ffi(c_arg__sigma, c_arg__method, c_arg__asdp_max_block);
    return handle_result(res);
}

SEXP savvy_rs_reg_solve_ridge_gram__impl(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lam, SEXP c_arg__non_negative, SEXP c_arg__x_mean, SEXP c_arg__y_mean) {
    SEXP res = savvy_rs_reg_solve_ridge_gram__ffi(c_arg__xtx, c_arg__xty, c_arg__n, c_arg__lam, c_arg__non_negative, c_arg__x_mean, c_arg__y_mean);
    return handle_result(res);
}

SEXP savvy_rs_reg_solve_ridge_gram_path__impl(SEXP c_arg__xtx, SEXP c_arg__xty, SEXP c_arg__n, SEXP c_arg__lambdas, SEXP c_arg__non_negative, SEXP c_arg__x_mean, SEXP c_arg__y_mean) {
    SEXP res = savvy_rs_reg_solve_ridge_gram_path__ffi(c_arg__xtx, c_arg__xty, c_arg__n, c_arg__lambdas, c_arg__non_negative, c_arg__x_mean, c_arg__y_mean);
    return handle_result(res);
}

SEXP savvy_rs_reg_theil_sen_1d__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_reg_theil_sen_1d__ffi(c_arg__x, c_arg__y, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_reg_white_test__impl(SEXP c_arg__x, SEXP c_arg__resid) {
    SEXP res = savvy_rs_reg_white_test__ffi(c_arg__x, c_arg__resid);
    return handle_result(res);
}

SEXP savvy_rs_reg_wild_cluster_bootstrap__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__clusters, SEXP c_arg__coef_idx, SEXP c_arg__null_val, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__weight, SEXP c_arg__small_sample_correction) {
    SEXP res = savvy_rs_reg_wild_cluster_bootstrap__ffi(c_arg__x, c_arg__y, c_arg__clusters, c_arg__coef_idx, c_arg__null_val, c_arg__n_boot, c_arg__seed, c_arg__weight, c_arg__small_sample_correction);
    return handle_result(res);
}

SEXP savvy_rs_so_info__impl(void) {
    SEXP res = savvy_rs_so_info__ffi();
    return handle_result(res);
}

SEXP savvy_rs_so_ingest_table_summary__impl(SEXP c_arg__data, SEXP c_arg__missing) {
    SEXP res = savvy_rs_so_ingest_table_summary__ffi(c_arg__data, c_arg__missing);
    return handle_result(res);
}

SEXP savvy_rs_so_version__impl(void) {
    SEXP res = savvy_rs_so_version__ffi();
    return handle_result(res);
}

SEXP savvy_rs_spatial_bivariate_moran__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_spatial_bivariate_moran__ffi(c_arg__x, c_arg__y, c_arg__weights, c_arg__assumption, c_arg__alternative, c_arg__permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_spatial_csr_envelope__impl(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__n_sim, SEXP c_arg__rank, SEXP c_arg__summary, SEXP c_arg__correction, SEXP c_arg__process, SEXP c_arg__use_theoretical_mean, SEXP c_arg__seed, SEXP c_arg__window, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_spatial_csr_envelope__ffi(c_arg__coords, c_arg__radii, c_arg__n_sim, c_arg__rank, c_arg__summary, c_arg__correction, c_arg__process, c_arg__use_theoretical_mean, c_arg__seed, c_arg__window, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_spatial_geary_c__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_spatial_geary_c__ffi(c_arg__x, c_arg__weights, c_arg__assumption, c_arg__alternative, c_arg__permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_spatial_getis_ord_g__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_spatial_getis_ord_g__ffi(c_arg__x, c_arg__weights, c_arg__alternative, c_arg__permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_spatial_getis_ord_gi_star__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__star, SEXP c_arg__self_weight, SEXP c_arg__permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_spatial_getis_ord_gi_star__ffi(c_arg__x, c_arg__weights, c_arg__star, c_arg__self_weight, c_arg__permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_spatial_join_counts__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__sampling, SEXP c_arg__permutations, SEXP c_arg__seed, SEXP c_arg__p_black) {
    SEXP res = savvy_rs_spatial_join_counts__ffi(c_arg__x, c_arg__weights, c_arg__sampling, c_arg__permutations, c_arg__seed, c_arg__p_black);
    return handle_result(res);
}

SEXP savvy_rs_spatial_lm_tests__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights) {
    SEXP res = savvy_rs_spatial_lm_tests__ffi(c_arg__y, c_arg__x, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_spatial_local_moran_lisa__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__conditional, SEXP c_arg__mlvar, SEXP c_arg__permutations, SEXP c_arg__seed, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_spatial_local_moran_lisa__ffi(c_arg__x, c_arg__weights, c_arg__assumption, c_arg__conditional, c_arg__mlvar, c_arg__permutations, c_arg__seed, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_spatial_log_det__impl(SEXP c_arg__weights, SEXP c_arg__rho, SEXP c_arg__method, SEXP c_arg__seed, SEXP c_arg__order, SEXP c_arg__n_probes) {
    SEXP res = savvy_rs_spatial_log_det__ffi(c_arg__weights, c_arg__rho, c_arg__method, c_arg__seed, c_arg__order, c_arg__n_probes);
    return handle_result(res);
}

SEXP savvy_rs_spatial_moran_i__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__assumption, SEXP c_arg__alternative, SEXP c_arg__permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_spatial_moran_i__ffi(c_arg__x, c_arg__weights, c_arg__assumption, c_arg__alternative, c_arg__permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_spatial_pair_correlation_g__impl(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__correction, SEXP c_arg__window, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_spatial_pair_correlation_g__ffi(c_arg__coords, c_arg__radii, c_arg__correction, c_arg__window, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_spatial_ripley_k__impl(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__correction, SEXP c_arg__window) {
    SEXP res = savvy_rs_spatial_ripley_k__ffi(c_arg__coords, c_arg__radii, c_arg__correction, c_arg__window);
    return handle_result(res);
}

SEXP savvy_rs_spatial_ripley_l__impl(SEXP c_arg__coords, SEXP c_arg__radii, SEXP c_arg__correction, SEXP c_arg__window) {
    SEXP res = savvy_rs_spatial_ripley_l__ffi(c_arg__coords, c_arg__radii, c_arg__correction, c_arg__window);
    return handle_result(res);
}

SEXP savvy_rs_special_autocovariance_fft__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_autocovariance_fft__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_i0__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_i0__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_i0e__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_i0e__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_i1__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_i1__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_i1e__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_i1e__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_iv__impl(SEXP c_arg__nu, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_iv__ffi(c_arg__nu, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_ive__impl(SEXP c_arg__nu, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_ive__ffi(c_arg__nu, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_j0__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_j0__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_j1__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_j1__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_jn__impl(SEXP c_arg__n, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_jn__ffi(c_arg__n, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_k0__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_k0__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_k0e__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_k0e__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_k1__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_k1__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_k1e__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_k1e__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_kv__impl(SEXP c_arg__nu, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_kv__ffi(c_arg__nu, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_kve__impl(SEXP c_arg__nu, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_kve__ffi(c_arg__nu, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_y0__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_y0__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_y1__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_y1__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_bessel_yn__impl(SEXP c_arg__n, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_bessel_yn__ffi(c_arg__n, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_beta__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_special_beta__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_special_betainc__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_betainc__ffi(c_arg__a, c_arg__b, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_betaincc__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_betaincc__ffi(c_arg__a, c_arg__b, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_betainccinv__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__q) {
    SEXP res = savvy_rs_special_betainccinv__ffi(c_arg__a, c_arg__b, c_arg__q);
    return handle_result(res);
}

SEXP savvy_rs_special_betaincinv__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__p) {
    SEXP res = savvy_rs_special_betaincinv__ffi(c_arg__a, c_arg__b, c_arg__p);
    return handle_result(res);
}

SEXP savvy_rs_special_boxcox__impl(SEXP c_arg__x, SEXP c_arg__lmbda) {
    SEXP res = savvy_rs_special_boxcox__ffi(c_arg__x, c_arg__lmbda);
    return handle_result(res);
}

SEXP savvy_rs_special_boxcox1p__impl(SEXP c_arg__x, SEXP c_arg__lmbda) {
    SEXP res = savvy_rs_special_boxcox1p__ffi(c_arg__x, c_arg__lmbda);
    return handle_result(res);
}

SEXP savvy_rs_special_digamma__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_digamma__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_erf__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_erf__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_erfc__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_erfc__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_erfcinv__impl(SEXP c_arg__y) {
    SEXP res = savvy_rs_special_erfcinv__ffi(c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_special_erfcx__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_erfcx__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_erfinv__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_erfinv__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_exp1__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_exp1__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_expi__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_expi__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_expit__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_expit__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_fft__impl(SEXP c_arg__re, SEXP c_arg__im) {
    SEXP res = savvy_rs_special_fft__ffi(c_arg__re, c_arg__im);
    return handle_result(res);
}

SEXP savvy_rs_special_gamma__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_gamma__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_gammainc__impl(SEXP c_arg__a, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_gammainc__ffi(c_arg__a, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_gammaincc__impl(SEXP c_arg__a, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_gammaincc__ffi(c_arg__a, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_gammainccinv__impl(SEXP c_arg__a, SEXP c_arg__q) {
    SEXP res = savvy_rs_special_gammainccinv__ffi(c_arg__a, c_arg__q);
    return handle_result(res);
}

SEXP savvy_rs_special_gammaincinv__impl(SEXP c_arg__a, SEXP c_arg__p) {
    SEXP res = savvy_rs_special_gammaincinv__ffi(c_arg__a, c_arg__p);
    return handle_result(res);
}

SEXP savvy_rs_special_gauss_hermite_nodes_weights__impl(SEXP c_arg__n) {
    SEXP res = savvy_rs_special_gauss_hermite_nodes_weights__ffi(c_arg__n);
    return handle_result(res);
}

SEXP savvy_rs_special_gauss_legendre_nodes_weights__impl(SEXP c_arg__n) {
    SEXP res = savvy_rs_special_gauss_legendre_nodes_weights__ffi(c_arg__n);
    return handle_result(res);
}

SEXP savvy_rs_special_hurwitz_zeta__impl(SEXP c_arg__s, SEXP c_arg__q) {
    SEXP res = savvy_rs_special_hurwitz_zeta__ffi(c_arg__s, c_arg__q);
    return handle_result(res);
}

SEXP savvy_rs_special_hyp1f1__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__z) {
    SEXP res = savvy_rs_special_hyp1f1__ffi(c_arg__a, c_arg__b, c_arg__z);
    return handle_result(res);
}

SEXP savvy_rs_special_hyp2f1__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__c, SEXP c_arg__z) {
    SEXP res = savvy_rs_special_hyp2f1__ffi(c_arg__a, c_arg__b, c_arg__c, c_arg__z);
    return handle_result(res);
}

SEXP savvy_rs_special_ifft__impl(SEXP c_arg__re, SEXP c_arg__im) {
    SEXP res = savvy_rs_special_ifft__ffi(c_arg__re, c_arg__im);
    return handle_result(res);
}

SEXP savvy_rs_special_lambert_w0__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_lambert_w0__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_lambert_wm1__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_lambert_wm1__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_lbeta__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_special_lbeta__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_special_lgamma__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_lgamma__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_lgamma_sign__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_lgamma_sign__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_ln_binomial__impl(SEXP c_arg__n, SEXP c_arg__k) {
    SEXP res = savvy_rs_special_ln_binomial__ffi(c_arg__n, c_arg__k);
    return handle_result(res);
}

SEXP savvy_rs_special_ln_factorial__impl(SEXP c_arg__n) {
    SEXP res = savvy_rs_special_ln_factorial__ffi(c_arg__n);
    return handle_result(res);
}

SEXP savvy_rs_special_log1mexp__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_log1mexp__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_log_ndtr__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_log_ndtr__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_log_norm_sf__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_log_norm_sf__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_logaddexp__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_special_logaddexp__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_special_logit__impl(SEXP c_arg__p) {
    SEXP res = savvy_rs_special_logit__ffi(c_arg__p);
    return handle_result(res);
}

SEXP savvy_rs_special_logsubexp__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_special_logsubexp__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_special_logsumexp__impl(SEXP c_arg__values) {
    SEXP res = savvy_rs_special_logsumexp__ffi(c_arg__values);
    return handle_result(res);
}

SEXP savvy_rs_special_ncf_cdf__impl(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__nc) {
    SEXP res = savvy_rs_special_ncf_cdf__ffi(c_arg__x, c_arg__df1, c_arg__df2, c_arg__nc);
    return handle_result(res);
}

SEXP savvy_rs_special_ncf_log_pdf__impl(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__nc) {
    SEXP res = savvy_rs_special_ncf_log_pdf__ffi(c_arg__x, c_arg__df1, c_arg__df2, c_arg__nc);
    return handle_result(res);
}

SEXP savvy_rs_special_ncf_sf__impl(SEXP c_arg__x, SEXP c_arg__df1, SEXP c_arg__df2, SEXP c_arg__nc) {
    SEXP res = savvy_rs_special_ncf_sf__ffi(c_arg__x, c_arg__df1, c_arg__df2, c_arg__nc);
    return handle_result(res);
}

SEXP savvy_rs_special_nchisq_cdf__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__nc) {
    SEXP res = savvy_rs_special_nchisq_cdf__ffi(c_arg__x, c_arg__df, c_arg__nc);
    return handle_result(res);
}

SEXP savvy_rs_special_nchisq_sf__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__nc) {
    SEXP res = savvy_rs_special_nchisq_sf__ffi(c_arg__x, c_arg__df, c_arg__nc);
    return handle_result(res);
}

SEXP savvy_rs_special_nct_cdf__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__nc) {
    SEXP res = savvy_rs_special_nct_cdf__ffi(c_arg__x, c_arg__df, c_arg__nc);
    return handle_result(res);
}

SEXP savvy_rs_special_ndtr__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_ndtr__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_ndtri__impl(SEXP c_arg__p) {
    SEXP res = savvy_rs_special_ndtri__ffi(c_arg__p);
    return handle_result(res);
}

SEXP savvy_rs_special_ndtri_exp__impl(SEXP c_arg__y) {
    SEXP res = savvy_rs_special_ndtri_exp__ffi(c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_special_norm_isf__impl(SEXP c_arg__q) {
    SEXP res = savvy_rs_special_norm_isf__ffi(c_arg__q);
    return handle_result(res);
}

SEXP savvy_rs_special_norm_pdf__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_norm_pdf__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_norm_sf__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_norm_sf__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_owens_t__impl(SEXP c_arg__h, SEXP c_arg__a) {
    SEXP res = savvy_rs_special_owens_t__ffi(c_arg__h, c_arg__a);
    return handle_result(res);
}

SEXP savvy_rs_special_polygamma__impl(SEXP c_arg__n, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_polygamma__ffi(c_arg__n, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_quad_adaptive__impl(SEXP c_arg__func, SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_subdivisions) {
    SEXP res = savvy_rs_special_quad_adaptive__ffi(c_arg__func, c_arg__a, c_arg__b, c_arg__abs_tol, c_arg__rel_tol, c_arg__max_subdivisions);
    return handle_result(res);
}

SEXP savvy_rs_special_rfft__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_rfft__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_softplus__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_softplus__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_spence__impl(SEXP c_arg__z) {
    SEXP res = savvy_rs_special_spence__ffi(c_arg__z);
    return handle_result(res);
}

SEXP savvy_rs_special_student_t_cdf__impl(SEXP c_arg__t, SEXP c_arg__df) {
    SEXP res = savvy_rs_special_student_t_cdf__ffi(c_arg__t, c_arg__df);
    return handle_result(res);
}

SEXP savvy_rs_special_trigamma__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_trigamma__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_wright_omega__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_wright_omega__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_xlog1py__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_special_xlog1py__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_special_xlogy__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_special_xlogy__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_special_zeta__impl(SEXP c_arg__s) {
    SEXP res = savvy_rs_special_zeta__ffi(c_arg__s);
    return handle_result(res);
}

SEXP savvy_rs_stats_aci_conformal__impl(SEXP c_arg__cal_scores, SEXP c_arg__test_preds, SEXP c_arg__test_y, SEXP c_arg__alpha, SEXP c_arg__method, SEXP c_arg__gamma, SEXP c_arg__gammas, SEXP c_arg__window_size) {
    SEXP res = savvy_rs_stats_aci_conformal__ffi(c_arg__cal_scores, c_arg__test_preds, c_arg__test_y, c_arg__alpha, c_arg__method, c_arg__gamma, c_arg__gammas, c_arg__window_size);
    return handle_result(res);
}

SEXP savvy_rs_stats_adaptive_prediction_sets__impl(SEXP c_arg__cal_probs, SEXP c_arg__cal_labels, SEXP c_arg__test_probs, SEXP c_arg__alpha, SEXP c_arg__randomized, SEXP c_arg__seed) {
    SEXP res = savvy_rs_stats_adaptive_prediction_sets__ffi(c_arg__cal_probs, c_arg__cal_labels, c_arg__test_probs, c_arg__alpha, c_arg__randomized, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_stats_adjust_pvalues__impl(SEXP c_arg__pvalues, SEXP c_arg__alpha, SEXP c_arg__method, SEXP c_arg__lambda) {
    SEXP res = savvy_rs_stats_adjust_pvalues__ffi(c_arg__pvalues, c_arg__alpha, c_arg__method, c_arg__lambda);
    return handle_result(res);
}

SEXP savvy_rs_stats_adjust_pvalues_dd__impl(SEXP c_arg__pvalues, SEXP c_arg__alpha, SEXP c_arg__method, SEXP c_arg__lambda) {
    SEXP res = savvy_rs_stats_adjust_pvalues_dd__ffi(c_arg__pvalues, c_arg__alpha, c_arg__method, c_arg__lambda);
    return handle_result(res);
}

SEXP savvy_rs_stats_anderson_darling_normal__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_anderson_darling_normal__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_anderson_darling_test__impl(SEXP c_arg__x, SEXP c_arg__dist) {
    SEXP res = savvy_rs_stats_anderson_darling_test__ffi(c_arg__x, c_arg__dist);
    return handle_result(res);
}

SEXP savvy_rs_stats_anderson_ksamp__impl(SEXP c_arg__groups, SEXP c_arg__midrank) {
    SEXP res = savvy_rs_stats_anderson_ksamp__ffi(c_arg__groups, c_arg__midrank);
    return handle_result(res);
}

SEXP savvy_rs_stats_anova_oneway__impl(SEXP c_arg__groups) {
    SEXP res = savvy_rs_stats_anova_oneway__ffi(c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_ansari_bradley_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_ansari_bradley_test__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_barnard_exact_2x2__impl(SEXP c_arg__table, SEXP c_arg__alternative, SEXP c_arg__statistic) {
    SEXP res = savvy_rs_stats_barnard_exact_2x2__ffi(c_arg__table, c_arg__alternative, c_arg__statistic);
    return handle_result(res);
}

SEXP savvy_rs_stats_bartlett_test__impl(SEXP c_arg__groups) {
    SEXP res = savvy_rs_stats_bartlett_test__ffi(c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_begg_mazumdar_test__impl(SEXP c_arg__effects, SEXP c_arg__variances) {
    SEXP res = savvy_rs_stats_begg_mazumdar_test__ffi(c_arg__effects, c_arg__variances);
    return handle_result(res);
}

SEXP savvy_rs_stats_binomial_test__impl(SEXP c_arg__k, SEXP c_arg__n, SEXP c_arg__p0, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_binomial_test__ffi(c_arg__k, c_arg__n, c_arg__p0, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_bootstrap_ci__impl(SEXP c_arg__data, SEXP c_arg__statistic, SEXP c_arg__n_boot, SEXP c_arg__confidence_level, SEXP c_arg__method, SEXP c_arg__seed, SEXP c_arg__trim) {
    SEXP res = savvy_rs_stats_bootstrap_ci__ffi(c_arg__data, c_arg__statistic, c_arg__n_boot, c_arg__confidence_level, c_arg__method, c_arg__seed, c_arg__trim);
    return handle_result(res);
}

SEXP savvy_rs_stats_boschloo_exact_2x2__impl(SEXP c_arg__table, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_boschloo_exact_2x2__ffi(c_arg__table, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_box_behnken__impl(SEXP c_arg__k, SEXP c_arg__n_center) {
    SEXP res = savvy_rs_stats_box_behnken__ffi(c_arg__k, c_arg__n_center);
    return handle_result(res);
}

SEXP savvy_rs_stats_boxcox_llf__impl(SEXP c_arg__x, SEXP c_arg__lambda) {
    SEXP res = savvy_rs_stats_boxcox_llf__ffi(c_arg__x, c_arg__lambda);
    return handle_result(res);
}

SEXP savvy_rs_stats_boxcox_transform__impl(SEXP c_arg__x, SEXP c_arg__lambda, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_boxcox_transform__ffi(c_arg__x, c_arg__lambda, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_brunner_munzel__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_brunner_munzel__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_bws_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative, SEXP c_arg__seed, SEXP c_arg__n_resamples) {
    SEXP res = savvy_rs_stats_bws_test__ffi(c_arg__x, c_arg__y, c_arg__alternative, c_arg__seed, c_arg__n_resamples);
    return handle_result(res);
}

SEXP savvy_rs_stats_c_chart__impl(SEXP c_arg__counts) {
    SEXP res = savvy_rs_stats_c_chart__ffi(c_arg__counts);
    return handle_result(res);
}

SEXP savvy_rs_stats_centered_discrepancy__impl(SEXP c_arg__points) {
    SEXP res = savvy_rs_stats_centered_discrepancy__ffi(c_arg__points);
    return handle_result(res);
}

SEXP savvy_rs_stats_central_composite__impl(SEXP c_arg__k, SEXP c_arg__kind, SEXP c_arg__alpha_rule, SEXP c_arg__n_center, SEXP c_arg__fraction_p, SEXP c_arg__custom_alpha) {
    SEXP res = savvy_rs_stats_central_composite__ffi(c_arg__k, c_arg__kind, c_arg__alpha_rule, c_arg__n_center, c_arg__fraction_p, c_arg__custom_alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_chatterjee_xi__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_chatterjee_xi__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_chi2_contingency__impl(SEXP c_arg__table, SEXP c_arg__correction) {
    SEXP res = savvy_rs_stats_chi2_contingency__ffi(c_arg__table, c_arg__correction);
    return handle_result(res);
}

SEXP savvy_rs_stats_chi2_gof__impl(SEXP c_arg__observed, SEXP c_arg__ddof, SEXP c_arg__expected) {
    SEXP res = savvy_rs_stats_chi2_gof__ffi(c_arg__observed, c_arg__ddof, c_arg__expected);
    return handle_result(res);
}

SEXP savvy_rs_stats_circular_mean__impl(SEXP c_arg__angles) {
    SEXP res = savvy_rs_stats_circular_mean__ffi(c_arg__angles);
    return handle_result(res);
}

SEXP savvy_rs_stats_circular_resultant_length__impl(SEXP c_arg__angles) {
    SEXP res = savvy_rs_stats_circular_resultant_length__ffi(c_arg__angles);
    return handle_result(res);
}

SEXP savvy_rs_stats_cochran_q__impl(SEXP c_arg__binary_matrix) {
    SEXP res = savvy_rs_stats_cochran_q__ffi(c_arg__binary_matrix);
    return handle_result(res);
}

SEXP savvy_rs_stats_cohens_kappa__impl(SEXP c_arg__table, SEXP c_arg__weights) {
    SEXP res = savvy_rs_stats_cohens_kappa__ffi(c_arg__table, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_stats_corr_matrix__impl(SEXP c_arg__data) {
    SEXP res = savvy_rs_stats_corr_matrix__ffi(c_arg__data);
    return handle_result(res);
}

SEXP savvy_rs_stats_cov_matrix__impl(SEXP c_arg__data, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_stats_cov_matrix__ffi(c_arg__data, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_stats_covariance__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_stats_covariance__ffi(c_arg__x, c_arg__y, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_stats_cqr_intervals__impl(SEXP c_arg__cal_y, SEXP c_arg__cal_q_lo, SEXP c_arg__cal_q_hi, SEXP c_arg__test_q_lo, SEXP c_arg__test_q_hi, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_cqr_intervals__ffi(c_arg__cal_y, c_arg__cal_q_lo, c_arg__cal_q_hi, c_arg__test_q_lo, c_arg__test_q_hi, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_cramer_von_mises_1samp__impl(SEXP c_arg__x, SEXP c_arg__cdf_values) {
    SEXP res = savvy_rs_stats_cramer_von_mises_1samp__ffi(c_arg__x, c_arg__cdf_values);
    return handle_result(res);
}

SEXP savvy_rs_stats_cramer_von_mises_2samp__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_cramer_von_mises_2samp__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_cronbach_alpha__impl(SEXP c_arg__items, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_cronbach_alpha__ffi(c_arg__items, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_cupac_lin_ab_test__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__covariates, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_cupac_lin_ab_test__ffi(c_arg__y, c_arg__treat, c_arg__covariates, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_cuped_ab_test__impl(SEXP c_arg__y_ctrl, SEXP c_arg__x_ctrl, SEXP c_arg__y_trt, SEXP c_arg__x_trt, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_cuped_ab_test__ffi(c_arg__y_ctrl, c_arg__x_ctrl, c_arg__y_trt, c_arg__x_trt, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_cusum_chart__impl(SEXP c_arg__values, SEXP c_arg__k_slack, SEXP c_arg__h_limit, SEXP c_arg__target, SEXP c_arg__sigma) {
    SEXP res = savvy_rs_stats_cusum_chart__ffi(c_arg__values, c_arg__k_slack, c_arg__h_limit, c_arg__target, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_rs_stats_cv_plus_intervals__impl(SEXP c_arg__oof_residuals, SEXP c_arg__fold_ids, SEXP c_arg__fold_test_preds, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_cv_plus_intervals__ffi(c_arg__oof_residuals, c_arg__fold_ids, c_arg__fold_test_preds, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_dagostino_pearson__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_dagostino_pearson__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_delong_covariance_matrix__impl(SEXP c_arg__labels, SEXP c_arg__scores_mat, SEXP c_arg__direction) {
    SEXP res = savvy_rs_stats_delong_covariance_matrix__ffi(c_arg__labels, c_arg__scores_mat, c_arg__direction);
    return handle_result(res);
}

SEXP savvy_rs_stats_delong_roc_ci__impl(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction, SEXP c_arg__method, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_delong_roc_ci__ffi(c_arg__labels, c_arg__scores, c_arg__direction, c_arg__method, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_delong_roc_test__impl(SEXP c_arg__labels_1, SEXP c_arg__scores_1, SEXP c_arg__scores_2, SEXP c_arg__paired, SEXP c_arg__direction, SEXP c_arg__alternative, SEXP c_arg__alpha, SEXP c_arg__labels_2) {
    SEXP res = savvy_rs_stats_delong_roc_test__ffi(c_arg__labels_1, c_arg__scores_1, c_arg__scores_2, c_arg__paired, c_arg__direction, c_arg__alternative, c_arg__alpha, c_arg__labels_2);
    return handle_result(res);
}

SEXP savvy_rs_stats_delong_test_paired__impl(SEXP c_arg__labels, SEXP c_arg__scores_1, SEXP c_arg__scores_2, SEXP c_arg__direction, SEXP c_arg__alternative, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_delong_test_paired__ffi(c_arg__labels, c_arg__scores_1, c_arg__scores_2, c_arg__direction, c_arg__alternative, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_delong_test_unpaired__impl(SEXP c_arg__labels_1, SEXP c_arg__scores_1, SEXP c_arg__labels_2, SEXP c_arg__scores_2, SEXP c_arg__direction, SEXP c_arg__alternative, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_delong_test_unpaired__ffi(c_arg__labels_1, c_arg__scores_1, c_arg__labels_2, c_arg__scores_2, c_arg__direction, c_arg__alternative, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_describe__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_describe__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_differential_entropy__impl(SEXP c_arg__x, SEXP c_arg__method, SEXP c_arg__window_length, SEXP c_arg__base) {
    SEXP res = savvy_rs_stats_differential_entropy__ffi(c_arg__x, c_arg__method, c_arg__window_length, c_arg__base);
    return handle_result(res);
}

SEXP savvy_rs_stats_distance_correlation__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_distance_correlation__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_distance_correlation_u__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_distance_correlation_u__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_dunnett_test__impl(SEXP c_arg__treatments, SEXP c_arg__control, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_dunnett_test__ffi(c_arg__treatments, c_arg__control, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_ecdf__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_ecdf__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_egger_test__impl(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__model, SEXP c_arg__method, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_egger_test__ffi(c_arg__effects, c_arg__variances, c_arg__model, c_arg__method, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_enbpi_intervals__impl(SEXP c_arg__y_train, SEXP c_arg__in_bag_counts, SEXP c_arg__boot_train_preds, SEXP c_arg__boot_test_preds, SEXP c_arg__alpha, SEXP c_arg__aggregation, SEXP c_arg__symmetric, SEXP c_arg__stride, SEXP c_arg__y_test, SEXP c_arg__window_size) {
    SEXP res = savvy_rs_stats_enbpi_intervals__ffi(c_arg__y_train, c_arg__in_bag_counts, c_arg__boot_train_preds, c_arg__boot_test_preds, c_arg__alpha, c_arg__aggregation, c_arg__symmetric, c_arg__stride, c_arg__y_test, c_arg__window_size);
    return handle_result(res);
}

SEXP savvy_rs_stats_energy_distance_1d__impl(SEXP c_arg__u, SEXP c_arg__v, SEXP c_arg__u_weights, SEXP c_arg__v_weights) {
    SEXP res = savvy_rs_stats_energy_distance_1d__ffi(c_arg__u, c_arg__v, c_arg__u_weights, c_arg__v_weights);
    return handle_result(res);
}

SEXP savvy_rs_stats_energy_distance_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_permutations, SEXP c_arg__seed) {
    SEXP res = savvy_rs_stats_energy_distance_test__ffi(c_arg__x, c_arg__y, c_arg__n_permutations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_stats_epps_singleton_2samp__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__t) {
    SEXP res = savvy_rs_stats_epps_singleton_2samp__ffi(c_arg__x, c_arg__y, c_arg__t);
    return handle_result(res);
}

SEXP savvy_rs_stats_evaluate_spc_rules__impl(SEXP c_arg__values, SEXP c_arg__center, SEXP c_arg__sigma, SEXP c_arg__preset) {
    SEXP res = savvy_rs_stats_evaluate_spc_rules__ffi(c_arg__values, c_arg__center, c_arg__sigma, c_arg__preset);
    return handle_result(res);
}

SEXP savvy_rs_stats_ewma_chart__impl(SEXP c_arg__values, SEXP c_arg__lambda, SEXP c_arg__l_factor, SEXP c_arg__target, SEXP c_arg__sigma) {
    SEXP res = savvy_rs_stats_ewma_chart__ffi(c_arg__values, c_arg__lambda, c_arg__l_factor, c_arg__target, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_rs_stats_expand_design_model__impl(SEXP c_arg__factors, SEXP c_arg__model) {
    SEXP res = savvy_rs_stats_expand_design_model__ffi(c_arg__factors, c_arg__model);
    return handle_result(res);
}

SEXP savvy_rs_stats_f_test_var__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_f_test_var__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_fisher_exact_2x2__impl(SEXP c_arg__table, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_fisher_exact_2x2__ffi(c_arg__table, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_fleiss_kappa__impl(SEXP c_arg__ratings) {
    SEXP res = savvy_rs_stats_fleiss_kappa__ffi(c_arg__ratings);
    return handle_result(res);
}

SEXP savvy_rs_stats_fligner_killeen_test__impl(SEXP c_arg__groups) {
    SEXP res = savvy_rs_stats_fligner_killeen_test__ffi(c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_fractional_factorial__impl(SEXP c_arg__k, SEXP c_arg__p, SEXP c_arg__generators) {
    SEXP res = savvy_rs_stats_fractional_factorial__ffi(c_arg__k, c_arg__p, c_arg__generators);
    return handle_result(res);
}

SEXP savvy_rs_stats_friedman_test__impl(SEXP c_arg__blocks) {
    SEXP res = savvy_rs_stats_friedman_test__ffi(c_arg__blocks);
    return handle_result(res);
}

SEXP savvy_rs_stats_full_factorial__impl(SEXP c_arg__levels) {
    SEXP res = savvy_rs_stats_full_factorial__ffi(c_arg__levels);
    return handle_result(res);
}

SEXP savvy_rs_stats_full_factorial_2level__impl(SEXP c_arg__k) {
    SEXP res = savvy_rs_stats_full_factorial_2level__ffi(c_arg__k);
    return handle_result(res);
}

SEXP savvy_rs_stats_gage_rr_anova__impl(SEXP c_arg__measurements, SEXP c_arg__n_parts, SEXP c_arg__n_operators, SEXP c_arg__n_replicates, SEXP c_arg__alpha_interaction) {
    SEXP res = savvy_rs_stats_gage_rr_anova__ffi(c_arg__measurements, c_arg__n_parts, c_arg__n_operators, c_arg__n_replicates, c_arg__alpha_interaction);
    return handle_result(res);
}

SEXP savvy_rs_stats_games_howell__impl(SEXP c_arg__groups, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_games_howell__ffi(c_arg__groups, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_group_sequential_bounds__impl(SEXP c_arg__info_fracs, SEXP c_arg__alpha, SEXP c_arg__spending) {
    SEXP res = savvy_rs_stats_group_sequential_bounds__ffi(c_arg__info_fracs, c_arg__alpha, c_arg__spending);
    return handle_result(res);
}

SEXP savvy_rs_stats_hotelling_t2_chart__impl(SEXP c_arg__data, SEXP c_arg__subgroup_size, SEXP c_arg__phase, SEXP c_arg__alpha, SEXP c_arg__reference_data) {
    SEXP res = savvy_rs_stats_hotelling_t2_chart__ffi(c_arg__data, c_arg__subgroup_size, c_arg__phase, c_arg__alpha, c_arg__reference_data);
    return handle_result(res);
}

SEXP savvy_rs_stats_hsic__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma_x, SEXP c_arg__sigma_y) {
    SEXP res = savvy_rs_stats_hsic__ffi(c_arg__x, c_arg__y, c_arg__sigma_x, c_arg__sigma_y);
    return handle_result(res);
}

SEXP savvy_rs_stats_huber_location__impl(SEXP c_arg__x, SEXP c_arg__c, SEXP c_arg__tol, SEXP c_arg__max_iter) {
    SEXP res = savvy_rs_stats_huber_location__ffi(c_arg__x, c_arg__c, c_arg__tol, c_arg__max_iter);
    return handle_result(res);
}

SEXP savvy_rs_stats_i_mr_chart__impl(SEXP c_arg__values) {
    SEXP res = savvy_rs_stats_i_mr_chart__ffi(c_arg__values);
    return handle_result(res);
}

SEXP savvy_rs_stats_icc__impl(SEXP c_arg__ratings, SEXP c_arg__icc_type, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_icc__ffi(c_arg__ratings, c_arg__icc_type, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_iqr__impl(SEXP c_arg__x, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_iqr__ffi(c_arg__x, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_jackknife__impl(SEXP c_arg__data, SEXP c_arg__statistic, SEXP c_arg__trim) {
    SEXP res = savvy_rs_stats_jackknife__ffi(c_arg__data, c_arg__statistic, c_arg__trim);
    return handle_result(res);
}

SEXP savvy_rs_stats_jackknife_plus_after_bootstrap__impl(SEXP c_arg__y_train, SEXP c_arg__in_bag_counts, SEXP c_arg__boot_train_preds, SEXP c_arg__boot_test_preds, SEXP c_arg__alpha, SEXP c_arg__aggregation) {
    SEXP res = savvy_rs_stats_jackknife_plus_after_bootstrap__ffi(c_arg__y_train, c_arg__in_bag_counts, c_arg__boot_train_preds, c_arg__boot_test_preds, c_arg__alpha, c_arg__aggregation);
    return handle_result(res);
}

SEXP savvy_rs_stats_jackknife_plus_intervals__impl(SEXP c_arg__loo_residuals, SEXP c_arg__loo_test_preds, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_jackknife_plus_intervals__ffi(c_arg__loo_residuals, c_arg__loo_test_preds, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_jarque_bera__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_jarque_bera__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_jonckheere_terpstra_test__impl(SEXP c_arg__groups, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_jonckheere_terpstra_test__ffi(c_arg__groups, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_kendall_tau__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__variant, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_kendall_tau__ffi(c_arg__x, c_arg__y, c_arg__variant, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_krippendorff_alpha__impl(SEXP c_arg__data, SEXP c_arg__scale) {
    SEXP res = savvy_rs_stats_krippendorff_alpha__ffi(c_arg__data, c_arg__scale);
    return handle_result(res);
}

SEXP savvy_rs_stats_kruskal_wallis__impl(SEXP c_arg__groups) {
    SEXP res = savvy_rs_stats_kruskal_wallis__ffi(c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_ks_1samp__impl(SEXP c_arg__x, SEXP c_arg__cdf_values, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_ks_1samp__ffi(c_arg__x, c_arg__cdf_values, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_ks_test_two_sample__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_ks_test_two_sample__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_kurtosis__impl(SEXP c_arg__x, SEXP c_arg__fisher, SEXP c_arg__bias) {
    SEXP res = savvy_rs_stats_kurtosis__ffi(c_arg__x, c_arg__fisher, c_arg__bias);
    return handle_result(res);
}

SEXP savvy_rs_stats_levene_test__impl(SEXP c_arg__groups, SEXP c_arg__center, SEXP c_arg__trim_prop) {
    SEXP res = savvy_rs_stats_levene_test__ffi(c_arg__groups, c_arg__center, c_arg__trim_prop);
    return handle_result(res);
}

SEXP savvy_rs_stats_lilliefors_test__impl(SEXP c_arg__x, SEXP c_arg__dist) {
    SEXP res = savvy_rs_stats_lilliefors_test__ffi(c_arg__x, c_arg__dist);
    return handle_result(res);
}

SEXP savvy_rs_stats_mad__impl(SEXP c_arg__x, SEXP c_arg__scale_to_normal) {
    SEXP res = savvy_rs_stats_mad__ffi(c_arg__x, c_arg__scale_to_normal);
    return handle_result(res);
}

SEXP savvy_rs_stats_mann_whitney_u__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative, SEXP c_arg__continuity) {
    SEXP res = savvy_rs_stats_mann_whitney_u__ffi(c_arg__x, c_arg__y, c_arg__alternative, c_arg__continuity);
    return handle_result(res);
}

SEXP savvy_rs_stats_mcnemar_test__impl(SEXP c_arg__table, SEXP c_arg__exact, SEXP c_arg__continuity) {
    SEXP res = savvy_rs_stats_mcnemar_test__ffi(c_arg__table, c_arg__exact, c_arg__continuity);
    return handle_result(res);
}

SEXP savvy_rs_stats_mean__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_mean__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_mean_abs_dev__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_mean_abs_dev__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_median__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_median__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_meta_analysis__impl(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__method, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_meta_analysis__ffi(c_arg__effects, c_arg__variances, c_arg__method, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_meta_analysis_hksj__impl(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__truncate_q_at_1) {
    SEXP res = savvy_rs_stats_meta_analysis_hksj__ffi(c_arg__effects, c_arg__variances, c_arg__method, c_arg__alpha, c_arg__truncate_q_at_1);
    return handle_result(res);
}

SEXP savvy_rs_stats_mewma_chart__impl(SEXP c_arg__data, SEXP c_arg__r, SEXP c_arg__mu_0, SEXP c_arg__sigma_0, SEXP c_arg__alpha, SEXP c_arg__h_limit) {
    SEXP res = savvy_rs_stats_mewma_chart__ffi(c_arg__data, c_arg__r, c_arg__mu_0, c_arg__sigma_0, c_arg__alpha, c_arg__h_limit);
    return handle_result(res);
}

SEXP savvy_rs_stats_mmd_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__degree, SEXP c_arg__gamma, SEXP c_arg__coef0, SEXP c_arg__method, SEXP c_arg__n_permutations, SEXP c_arg__seed, SEXP c_arg__sigma) {
    SEXP res = savvy_rs_stats_mmd_test__ffi(c_arg__x, c_arg__y, c_arg__kernel, c_arg__degree, c_arg__gamma, c_arg__coef0, c_arg__method, c_arg__n_permutations, c_arg__seed, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_rs_stats_mmd_u2__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__degree, SEXP c_arg__gamma, SEXP c_arg__coef0, SEXP c_arg__sigma) {
    SEXP res = savvy_rs_stats_mmd_u2__ffi(c_arg__x, c_arg__y, c_arg__kernel, c_arg__degree, c_arg__gamma, c_arg__coef0, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_rs_stats_mondrian_aps__impl(SEXP c_arg__cal_probs, SEXP c_arg__cal_labels, SEXP c_arg__cal_groups, SEXP c_arg__test_probs, SEXP c_arg__test_groups, SEXP c_arg__alpha, SEXP c_arg__randomized, SEXP c_arg__allow_unseen_groups, SEXP c_arg__seed) {
    SEXP res = savvy_rs_stats_mondrian_aps__ffi(c_arg__cal_probs, c_arg__cal_labels, c_arg__cal_groups, c_arg__test_probs, c_arg__test_groups, c_arg__alpha, c_arg__randomized, c_arg__allow_unseen_groups, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_stats_mondrian_conformal_regression__impl(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__cal_groups, SEXP c_arg__test_pred, SEXP c_arg__test_groups, SEXP c_arg__alpha, SEXP c_arg__allow_unseen_groups) {
    SEXP res = savvy_rs_stats_mondrian_conformal_regression__ffi(c_arg__cal_y, c_arg__cal_pred, c_arg__cal_groups, c_arg__test_pred, c_arg__test_groups, c_arg__alpha, c_arg__allow_unseen_groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_mood_median_test__impl(SEXP c_arg__groups) {
    SEXP res = savvy_rs_stats_mood_median_test__ffi(c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_mood_scale_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_mood_scale_test__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_msprt_normal__impl(SEXP c_arg__diff_mean, SEXP c_arg__diff_var, SEXP c_arg__n, SEXP c_arg__tau_sq, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_msprt_normal__ffi(c_arg__diff_mean, c_arg__diff_var, c_arg__n, c_arg__tau_sq, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_msprt_stream__impl(SEXP c_arg__diffs, SEXP c_arg__sigma_sq, SEXP c_arg__tau_sq, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_msprt_stream__ffi(c_arg__diffs, c_arg__sigma_sq, c_arg__tau_sq, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_nma__impl(SEXP c_arg__study_id, SEXP c_arg__treat_1, SEXP c_arg__treat_2, SEXP c_arg__effect, SEXP c_arg__std_error, SEXP c_arg__random_effects, SEXP c_arg__small_values, SEXP c_arg__alpha, SEXP c_arg__tol_multiarm) {
    SEXP res = savvy_rs_stats_nma__ffi(c_arg__study_id, c_arg__treat_1, c_arg__treat_2, c_arg__effect, c_arg__std_error, c_arg__random_effects, c_arg__small_values, c_arg__alpha, c_arg__tol_multiarm);
    return handle_result(res);
}

SEXP savvy_rs_stats_np_chart__impl(SEXP c_arg__defects, SEXP c_arg__sample_size) {
    SEXP res = savvy_rs_stats_np_chart__ffi(c_arg__defects, c_arg__sample_size);
    return handle_result(res);
}

SEXP savvy_rs_stats_nri_idi__impl(SEXP c_arg__labels, SEXP c_arg__prob_old, SEXP c_arg__prob_new, SEXP c_arg__alpha, SEXP c_arg__cutoffs) {
    SEXP res = savvy_rs_stats_nri_idi__ffi(c_arg__labels, c_arg__prob_old, c_arg__prob_new, c_arg__alpha, c_arg__cutoffs);
    return handle_result(res);
}

SEXP savvy_rs_stats_oaxaca_blinder__impl(SEXP c_arg__x_a, SEXP c_arg__y_a, SEXP c_arg__x_b, SEXP c_arg__y_b, SEXP c_arg__fold, SEXP c_arg__reference, SEXP c_arg__vcov, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_oaxaca_blinder__ffi(c_arg__x_a, c_arg__y_a, c_arg__x_b, c_arg__y_b, c_arg__fold, c_arg__reference, c_arg__vcov, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_odds_ratio_2x2__impl(SEXP c_arg__table, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_odds_ratio_2x2__ffi(c_arg__table, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_ols_1d__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_ols_1d__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_optimal_design__impl(SEXP c_arg__candidates, SEXP c_arg__n_runs, SEXP c_arg__criterion, SEXP c_arg__n_starts, SEXP c_arg__max_iter, SEXP c_arg__seed, SEXP c_arg__moment_matrix) {
    SEXP res = savvy_rs_stats_optimal_design__ffi(c_arg__candidates, c_arg__n_runs, c_arg__criterion, c_arg__n_starts, c_arg__max_iter, c_arg__seed, c_arg__moment_matrix);
    return handle_result(res);
}

SEXP savvy_rs_stats_optimal_roc_cutoff__impl(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction, SEXP c_arg__criterion, SEXP c_arg__fp_cost, SEXP c_arg__fn_cost, SEXP c_arg__prevalence) {
    SEXP res = savvy_rs_stats_optimal_roc_cutoff__ffi(c_arg__labels, c_arg__scores, c_arg__direction, c_arg__criterion, c_arg__fp_cost, c_arg__fn_cost, c_arg__prevalence);
    return handle_result(res);
}

SEXP savvy_rs_stats_p_chart__impl(SEXP c_arg__defects, SEXP c_arg__sample_sizes) {
    SEXP res = savvy_rs_stats_p_chart__ffi(c_arg__defects, c_arg__sample_sizes);
    return handle_result(res);
}

SEXP savvy_rs_stats_page_trend_test__impl(SEXP c_arg__data) {
    SEXP res = savvy_rs_stats_page_trend_test__ffi(c_arg__data);
    return handle_result(res);
}

SEXP savvy_rs_stats_partial_auc__impl(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__range_lo, SEXP c_arg__range_hi, SEXP c_arg__direction, SEXP c_arg__focus, SEXP c_arg__mcclish_correct) {
    SEXP res = savvy_rs_stats_partial_auc__ffi(c_arg__labels, c_arg__scores, c_arg__range_lo, c_arg__range_hi, c_arg__direction, c_arg__focus, c_arg__mcclish_correct);
    return handle_result(res);
}

SEXP savvy_rs_stats_partial_correlation__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__controls, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_partial_correlation__ffi(c_arg__x, c_arg__y, c_arg__controls, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_pearson_corr__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_pearson_corr__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_pearson_corr_nan__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_pearson_corr_nan__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_permutation_test__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__alternative, SEXP c_arg__n_perm, SEXP c_arg__seed) {
    SEXP res = savvy_rs_stats_permutation_test__ffi(c_arg__x, c_arg__y, c_arg__kind, c_arg__alternative, c_arg__n_perm, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_stats_plackett_burman__impl(SEXP c_arg__k) {
    SEXP res = savvy_rs_stats_plackett_burman__ffi(c_arg__k);
    return handle_result(res);
}

SEXP savvy_rs_stats_power_anova_oneway__impl(SEXP c_arg__k, SEXP c_arg__n_per_group, SEXP c_arg__f, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_power_anova_oneway__ffi(c_arg__k, c_arg__n_per_group, c_arg__f, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_power_chi2_gof__impl(SEXP c_arg__n, SEXP c_arg__df, SEXP c_arg__w, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_power_chi2_gof__ffi(c_arg__n, c_arg__df, c_arg__w, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_power_correlation__impl(SEXP c_arg__n, SEXP c_arg__r, SEXP c_arg__alpha, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_power_correlation__ffi(c_arg__n, c_arg__r, c_arg__alpha, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_power_one_sample_mean__impl(SEXP c_arg__n, SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_power_one_sample_mean__ffi(c_arg__n, c_arg__d, c_arg__alpha, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_power_paired_mean__impl(SEXP c_arg__n, SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_power_paired_mean__ffi(c_arg__n, c_arg__d, c_arg__alpha, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_power_two_proportions__impl(SEXP c_arg__n_per_group, SEXP c_arg__p1, SEXP c_arg__p2, SEXP c_arg__alpha, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_power_two_proportions__ffi(c_arg__n_per_group, c_arg__p1, c_arg__p2, c_arg__alpha, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_power_two_sample_mean__impl(SEXP c_arg__n_per_group, SEXP c_arg__delta, SEXP c_arg__sigma, SEXP c_arg__alpha, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_power_two_sample_mean__ffi(c_arg__n_per_group, c_arg__delta, c_arg__sigma, c_arg__alpha, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_prc_auc__impl(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_prc_auc__ffi(c_arg__labels, c_arg__scores, c_arg__direction, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_prc_curve__impl(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction) {
    SEXP res = savvy_rs_stats_prc_curve__ffi(c_arg__labels, c_arg__scores, c_arg__direction);
    return handle_result(res);
}

SEXP savvy_rs_stats_process_capability__impl(SEXP c_arg__data, SEXP c_arg__lsl, SEXP c_arg__usl, SEXP c_arg__alpha, SEXP c_arg__target, SEXP c_arg__sigma_within, SEXP c_arg__df_within) {
    SEXP res = savvy_rs_stats_process_capability__ffi(c_arg__data, c_arg__lsl, c_arg__usl, c_arg__alpha, c_arg__target, c_arg__sigma_within, c_arg__df_within);
    return handle_result(res);
}

SEXP savvy_rs_stats_proportion_confint__impl(SEXP c_arg__count, SEXP c_arg__nobs, SEXP c_arg__alpha, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_proportion_confint__ffi(c_arg__count, c_arg__nobs, c_arg__alpha, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_proportions_ztest__impl(SEXP c_arg__count, SEXP c_arg__nobs, SEXP c_arg__alternative, SEXP c_arg__value) {
    SEXP res = savvy_rs_stats_proportions_ztest__ffi(c_arg__count, c_arg__nobs, c_arg__alternative, c_arg__value);
    return handle_result(res);
}

SEXP savvy_rs_stats_qmc_integrate__impl(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__n_points_pow2, SEXP c_arg__n_replicates, SEXP c_arg__alpha, SEXP c_arg__seed) {
    SEXP res = savvy_rs_stats_qmc_integrate__ffi(c_arg__func, c_arg__lower, c_arg__upper, c_arg__n_points_pow2, c_arg__n_replicates, c_arg__alpha, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_stats_qmc_scale__impl(SEXP c_arg__points, SEXP c_arg__lower, SEXP c_arg__upper) {
    SEXP res = savvy_rs_stats_qmc_scale__ffi(c_arg__points, c_arg__lower, c_arg__upper);
    return handle_result(res);
}

SEXP savvy_rs_stats_qn_scale__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_qn_scale__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_quantile__impl(SEXP c_arg__x, SEXP c_arg__q, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_quantile__ffi(c_arg__x, c_arg__q, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_quantile_sorted__impl(SEXP c_arg__sorted, SEXP c_arg__q, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_quantile_sorted__ffi(c_arg__sorted, c_arg__q, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_quantiles__impl(SEXP c_arg__x, SEXP c_arg__qs, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_quantiles__ffi(c_arg__x, c_arg__qs, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_r2_oos__impl(SEXP c_arg__y_true, SEXP c_arg__y_pred, SEXP c_arg__zero_benchmark) {
    SEXP res = savvy_rs_stats_r2_oos__ffi(c_arg__y_true, c_arg__y_pred, c_arg__zero_benchmark);
    return handle_result(res);
}

SEXP savvy_rs_stats_rank_data__impl(SEXP c_arg__x, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_rank_data__ffi(c_arg__x, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_rank_gauss__impl(SEXP c_arg__x, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_rank_gauss__ffi(c_arg__x, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_raps_prediction_sets__impl(SEXP c_arg__cal_probs, SEXP c_arg__cal_labels, SEXP c_arg__test_probs, SEXP c_arg__alpha, SEXP c_arg__lambda_reg, SEXP c_arg__k_reg, SEXP c_arg__randomized, SEXP c_arg__disallow_zero_sets, SEXP c_arg__seed) {
    SEXP res = savvy_rs_stats_raps_prediction_sets__ffi(c_arg__cal_probs, c_arg__cal_labels, c_arg__test_probs, c_arg__alpha, c_arg__lambda_reg, c_arg__k_reg, c_arg__randomized, c_arg__disallow_zero_sets, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_stats_ratio_metric_ab_test__impl(SEXP c_arg__num_ctrl, SEXP c_arg__den_ctrl, SEXP c_arg__num_trt, SEXP c_arg__den_trt, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_ratio_metric_ab_test__ffi(c_arg__num_ctrl, c_arg__den_ctrl, c_arg__num_trt, c_arg__den_trt, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_rayleigh_test__impl(SEXP c_arg__angles) {
    SEXP res = savvy_rs_stats_rayleigh_test__ffi(c_arg__angles);
    return handle_result(res);
}

SEXP savvy_rs_stats_rcps_threshold__impl(SEXP c_arg__losses, SEXP c_arg__lambdas, SEXP c_arg__alpha, SEXP c_arg__delta, SEXP c_arg__bound) {
    SEXP res = savvy_rs_stats_rcps_threshold__ffi(c_arg__losses, c_arg__lambdas, c_arg__alpha, c_arg__delta, c_arg__bound);
    return handle_result(res);
}

SEXP savvy_rs_stats_relative_risk_2x2__impl(SEXP c_arg__exposed_cases, SEXP c_arg__exposed_total, SEXP c_arg__control_cases, SEXP c_arg__control_total, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_relative_risk_2x2__ffi(c_arg__exposed_cases, c_arg__exposed_total, c_arg__control_cases, c_arg__control_total, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_rm_anova__impl(SEXP c_arg__data) {
    SEXP res = savvy_rs_stats_rm_anova__ffi(c_arg__data);
    return handle_result(res);
}

SEXP savvy_rs_stats_roc_curve__impl(SEXP c_arg__labels, SEXP c_arg__scores, SEXP c_arg__direction) {
    SEXP res = savvy_rs_stats_roc_curve__ffi(c_arg__labels, c_arg__scores, c_arg__direction);
    return handle_result(res);
}

SEXP savvy_rs_stats_romano_wolf_stepdown__impl(SEXP c_arg__t_obs, SEXP c_arg__t_boot) {
    SEXP res = savvy_rs_stats_romano_wolf_stepdown__ffi(c_arg__t_obs, c_arg__t_boot);
    return handle_result(res);
}

SEXP savvy_rs_stats_runs_test__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_runs_test__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_anova_oneway__impl(SEXP c_arg__k, SEXP c_arg__f, SEXP c_arg__alpha, SEXP c_arg__power) {
    SEXP res = savvy_rs_stats_sample_size_anova_oneway__ffi(c_arg__k, c_arg__f, c_arg__alpha, c_arg__power);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_chi2_gof__impl(SEXP c_arg__df, SEXP c_arg__w, SEXP c_arg__alpha, SEXP c_arg__power) {
    SEXP res = savvy_rs_stats_sample_size_chi2_gof__ffi(c_arg__df, c_arg__w, c_arg__alpha, c_arg__power);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_correlation__impl(SEXP c_arg__r, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_sample_size_correlation__ffi(c_arg__r, c_arg__alpha, c_arg__power, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_log_rank__impl(SEXP c_arg__hazard_ratio, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__allocation_ratio, SEXP c_arg__event_prob) {
    SEXP res = savvy_rs_stats_sample_size_log_rank__ffi(c_arg__hazard_ratio, c_arg__alpha, c_arg__power, c_arg__allocation_ratio, c_arg__event_prob);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_one_sample_mean__impl(SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_sample_size_one_sample_mean__ffi(c_arg__d, c_arg__alpha, c_arg__power, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_paired_mean__impl(SEXP c_arg__d, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_sample_size_paired_mean__ffi(c_arg__d, c_arg__alpha, c_arg__power, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_two_proportions__impl(SEXP c_arg__p1, SEXP c_arg__p2, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_sample_size_two_proportions__ffi(c_arg__p1, c_arg__p2, c_arg__alpha, c_arg__power, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_sample_size_two_sample_mean__impl(SEXP c_arg__delta, SEXP c_arg__sigma, SEXP c_arg__alpha, SEXP c_arg__power, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_sample_size_two_sample_mean__ffi(c_arg__delta, c_arg__sigma, c_arg__alpha, c_arg__power, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_shannon_entropy__impl(SEXP c_arg__pk, SEXP c_arg__qk, SEXP c_arg__base) {
    SEXP res = savvy_rs_stats_shannon_entropy__ffi(c_arg__pk, c_arg__qk, c_arg__base);
    return handle_result(res);
}

SEXP savvy_rs_stats_shapiro_wilk__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_shapiro_wilk__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_sign_test__impl(SEXP c_arg__x, SEXP c_arg__median0, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_sign_test__ffi(c_arg__x, c_arg__median0, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_sinkhorn_divergence__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__cost_ab, SEXP c_arg__cost_aa, SEXP c_arg__cost_bb, SEXP c_arg__reg, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_stats_sinkhorn_divergence__ffi(c_arg__a, c_arg__b, c_arg__cost_ab, c_arg__cost_aa, c_arg__cost_bb, c_arg__reg, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_stats_sinkhorn_ot__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__cost, SEXP c_arg__reg, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_stats_sinkhorn_ot__ffi(c_arg__a, c_arg__b, c_arg__cost, c_arg__reg, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_stats_skewness__impl(SEXP c_arg__x, SEXP c_arg__bias) {
    SEXP res = savvy_rs_stats_skewness__ffi(c_arg__x, c_arg__bias);
    return handle_result(res);
}

SEXP savvy_rs_stats_sn_scale__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_sn_scale__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_sobol_sensitivity_indices__impl(SEXP c_arg__func, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__n_base_pow2, SEXP c_arg__n_boot, SEXP c_arg__alpha, SEXP c_arg__seed) {
    SEXP res = savvy_rs_stats_sobol_sensitivity_indices__ffi(c_arg__func, c_arg__lower, c_arg__upper, c_arg__n_base_pow2, c_arg__n_boot, c_arg__alpha, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_stats_somers_d__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_somers_d__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_spc_constants__impl(SEXP c_arg__n) {
    SEXP res = savvy_rs_stats_spc_constants__ffi(c_arg__n);
    return handle_result(res);
}

SEXP savvy_rs_stats_spearman_corr__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_spearman_corr__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_spearman_corr_from_ranks__impl(SEXP c_arg__rx, SEXP c_arg__ry) {
    SEXP res = savvy_rs_stats_spearman_corr_from_ranks__ffi(c_arg__rx, c_arg__ry);
    return handle_result(res);
}

SEXP savvy_rs_stats_spearman_corr_matrix__impl(SEXP c_arg__data) {
    SEXP res = savvy_rs_stats_spearman_corr_matrix__ffi(c_arg__data);
    return handle_result(res);
}

SEXP savvy_rs_stats_spearman_corr_nan__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_spearman_corr_nan__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_split_conformal_regression__impl(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__test_pred, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_split_conformal_regression__ffi(c_arg__cal_y, c_arg__cal_pred, c_arg__test_pred, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_statistical_power__impl(SEXP c_arg__effect, SEXP c_arg__se, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_statistical_power__ffi(c_arg__effect, c_arg__se, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_std_dev__impl(SEXP c_arg__x, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_stats_std_dev__ffi(c_arg__x, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_stats_studentized_range_sf__impl(SEXP c_arg__q, SEXP c_arg__k, SEXP c_arg__df) {
    SEXP res = savvy_rs_stats_studentized_range_sf__ffi(c_arg__q, c_arg__k, c_arg__df);
    return handle_result(res);
}

SEXP savvy_rs_stats_t_test_one_sample__impl(SEXP c_arg__x, SEXP c_arg__mu, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_t_test_one_sample__ffi(c_arg__x, c_arg__mu, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_t_test_paired__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_t_test_paired__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_t_test_two_sample__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__var_equal, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_t_test_two_sample__ffi(c_arg__x, c_arg__y, c_arg__var_equal, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_tost_1samp__impl(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high) {
    SEXP res = savvy_rs_stats_tost_1samp__ffi(c_arg__x, c_arg__low, c_arg__high);
    return handle_result(res);
}

SEXP savvy_rs_stats_tost_correlation__impl(SEXP c_arg__r, SEXP c_arg__n, SEXP c_arg__low, SEXP c_arg__high) {
    SEXP res = savvy_rs_stats_tost_correlation__ffi(c_arg__r, c_arg__n, c_arg__low, c_arg__high);
    return handle_result(res);
}

SEXP savvy_rs_stats_tost_ind__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__equal_var) {
    SEXP res = savvy_rs_stats_tost_ind__ffi(c_arg__x, c_arg__y, c_arg__low, c_arg__high, c_arg__equal_var);
    return handle_result(res);
}

SEXP savvy_rs_stats_tost_paired__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__low, SEXP c_arg__high) {
    SEXP res = savvy_rs_stats_tost_paired__ffi(c_arg__x, c_arg__y, c_arg__low, c_arg__high);
    return handle_result(res);
}

SEXP savvy_rs_stats_tost_two_proportions__impl(SEXP c_arg__count1, SEXP c_arg__n1, SEXP c_arg__count2, SEXP c_arg__n2, SEXP c_arg__low, SEXP c_arg__high) {
    SEXP res = savvy_rs_stats_tost_two_proportions__ffi(c_arg__count1, c_arg__n1, c_arg__count2, c_arg__n2, c_arg__low, c_arg__high);
    return handle_result(res);
}

SEXP savvy_rs_stats_trim_and_fill__impl(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__method, SEXP c_arg__estimator, SEXP c_arg__side, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_trim_and_fill__ffi(c_arg__effects, c_arg__variances, c_arg__method, c_arg__estimator, c_arg__side, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_trimmed_mean__impl(SEXP c_arg__x, SEXP c_arg__proportion_to_cut) {
    SEXP res = savvy_rs_stats_trimmed_mean__ffi(c_arg__x, c_arg__proportion_to_cut);
    return handle_result(res);
}

SEXP savvy_rs_stats_tukey_hsd__impl(SEXP c_arg__groups, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_tukey_hsd__ffi(c_arg__groups, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_u_chart__impl(SEXP c_arg__counts, SEXP c_arg__units) {
    SEXP res = savvy_rs_stats_u_chart__ffi(c_arg__counts, c_arg__units);
    return handle_result(res);
}

SEXP savvy_rs_stats_variance__impl(SEXP c_arg__x, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_stats_variance__ffi(c_arg__x, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_stats_wasserstein_1d__impl(SEXP c_arg__u, SEXP c_arg__v, SEXP c_arg__p, SEXP c_arg__u_weights, SEXP c_arg__v_weights) {
    SEXP res = savvy_rs_stats_wasserstein_1d__ffi(c_arg__u, c_arg__v, c_arg__p, c_arg__u_weights, c_arg__v_weights);
    return handle_result(res);
}

SEXP savvy_rs_stats_watson_williams_test__impl(SEXP c_arg__groups) {
    SEXP res = savvy_rs_stats_watson_williams_test__ffi(c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_weighted_conformal_regression__impl(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__cal_weights, SEXP c_arg__test_pred, SEXP c_arg__test_weights, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_stats_weighted_conformal_regression__ffi(c_arg__cal_y, c_arg__cal_pred, c_arg__cal_weights, c_arg__test_pred, c_arg__test_weights, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_stats_weighted_cov_corr__impl(SEXP c_arg__x, SEXP c_arg__ddof, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_rs_stats_weighted_cov_corr__ffi(c_arg__x, c_arg__ddof, c_arg__missing, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_rs_stats_weighted_mean__impl(SEXP c_arg__x, SEXP c_arg__weights) {
    SEXP res = savvy_rs_stats_weighted_mean__ffi(c_arg__x, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_stats_weighted_summary__impl(SEXP c_arg__x, SEXP c_arg__ddof, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_rs_stats_weighted_summary__ffi(c_arg__x, c_arg__ddof, c_arg__missing, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_rs_stats_weighted_variance__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__reliability_weights) {
    SEXP res = savvy_rs_stats_weighted_variance__ffi(c_arg__x, c_arg__weights, c_arg__reliability_weights);
    return handle_result(res);
}

SEXP savvy_rs_stats_weighted_zscore__impl(SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__reliability_weights) {
    SEXP res = savvy_rs_stats_weighted_zscore__ffi(c_arg__x, c_arg__weights, c_arg__reliability_weights);
    return handle_result(res);
}

SEXP savvy_rs_stats_welch_anova__impl(SEXP c_arg__groups) {
    SEXP res = savvy_rs_stats_welch_anova__ffi(c_arg__groups);
    return handle_result(res);
}

SEXP savvy_rs_stats_wilcoxon_signed_rank__impl(SEXP c_arg__x, SEXP c_arg__alternative, SEXP c_arg__zero_method, SEXP c_arg__continuity, SEXP c_arg__y) {
    SEXP res = savvy_rs_stats_wilcoxon_signed_rank__ffi(c_arg__x, c_arg__alternative, c_arg__zero_method, c_arg__continuity, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_stats_winsorize__impl(SEXP c_arg__x, SEXP c_arg__lower_prop, SEXP c_arg__upper_prop) {
    SEXP res = savvy_rs_stats_winsorize__ffi(c_arg__x, c_arg__lower_prop, c_arg__upper_prop);
    return handle_result(res);
}

SEXP savvy_rs_stats_winsorize_bounds__impl(SEXP c_arg__x, SEXP c_arg__lower_q, SEXP c_arg__upper_q, SEXP c_arg__method) {
    SEXP res = savvy_rs_stats_winsorize_bounds__ffi(c_arg__x, c_arg__lower_q, c_arg__upper_q, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_stats_wls_1d__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__weights) {
    SEXP res = savvy_rs_stats_wls_1d__ffi(c_arg__x, c_arg__y, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_rs_stats_xbar_r_chart__impl(SEXP c_arg__subgroups) {
    SEXP res = savvy_rs_stats_xbar_r_chart__ffi(c_arg__subgroups);
    return handle_result(res);
}

SEXP savvy_rs_stats_xbar_s_chart__impl(SEXP c_arg__subgroups) {
    SEXP res = savvy_rs_stats_xbar_s_chart__ffi(c_arg__subgroups);
    return handle_result(res);
}

SEXP savvy_rs_stats_yeojohnson_llf__impl(SEXP c_arg__x, SEXP c_arg__lambda) {
    SEXP res = savvy_rs_stats_yeojohnson_llf__ffi(c_arg__x, c_arg__lambda);
    return handle_result(res);
}

SEXP savvy_rs_stats_yeojohnson_transform__impl(SEXP c_arg__x, SEXP c_arg__lambda) {
    SEXP res = savvy_rs_stats_yeojohnson_transform__ffi(c_arg__x, c_arg__lambda);
    return handle_result(res);
}

SEXP savvy_rs_stats_z_test_1samp__impl(SEXP c_arg__x, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_z_test_1samp__ffi(c_arg__x, c_arg__mu, c_arg__sigma, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_z_test_2samp__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__sigma_x, SEXP c_arg__sigma_y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_z_test_2samp__ffi(c_arg__x, c_arg__y, c_arg__sigma_x, c_arg__sigma_y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_zscore__impl(SEXP c_arg__x, SEXP c_arg__ddof) {
    SEXP res = savvy_rs_stats_zscore__ffi(c_arg__x, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_rs_survey_calibrate_greg__impl(SEXP c_arg__design, SEXP c_arg__x_aux, SEXP c_arg__pop_totals, SEXP c_arg__cal_fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lower, SEXP c_arg__upper) {
    SEXP res = savvy_rs_survey_calibrate_greg__ffi(c_arg__design, c_arg__x_aux, c_arg__pop_totals, c_arg__cal_fun, c_arg__max_iter, c_arg__tol, c_arg__lower, c_arg__upper);
    return handle_result(res);
}

SEXP savvy_rs_survey_calibrate_greg_replicates__impl(SEXP c_arg__rep_design, SEXP c_arg__x_aux, SEXP c_arg__pop_totals, SEXP c_arg__cal_fun, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lower, SEXP c_arg__upper) {
    SEXP res = savvy_rs_survey_calibrate_greg_replicates__ffi(c_arg__rep_design, c_arg__x_aux, c_arg__pop_totals, c_arg__cal_fun, c_arg__max_iter, c_arg__tol, c_arg__lower, c_arg__upper);
    return handle_result(res);
}

SEXP savvy_rs_survey_coxph__impl(SEXP c_arg__design, SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__tie_method, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__strata, SEXP c_arg__offset, SEXP c_arg__col_names) {
    SEXP res = savvy_rs_survey_coxph__ffi(c_arg__design, c_arg__x, c_arg__time, c_arg__event, c_arg__tie_method, c_arg__max_iter, c_arg__tol, c_arg__alpha, c_arg__strata, c_arg__offset, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_rs_survey_glm__impl(SEXP c_arg__design, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__col_names) {
    SEXP res = savvy_rs_survey_glm__ffi(c_arg__design, c_arg__x, c_arg__y, c_arg__family, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__max_iter, c_arg__tol, c_arg__alpha, c_arg__link, c_arg__link_power, c_arg__offset, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_rs_survey_glm_formula__impl(SEXP c_arg__design, SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__missing, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset) {
    SEXP res = savvy_rs_survey_glm_formula__ffi(c_arg__design, c_arg__formula, c_arg__data, c_arg__family, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__max_iter, c_arg__tol, c_arg__alpha, c_arg__missing, c_arg__link, c_arg__link_power, c_arg__offset);
    return handle_result(res);
}

SEXP savvy_rs_survey_km__impl(SEXP c_arg__design, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__compute_se, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_survey_km__ffi(c_arg__design, c_arg__time, c_arg__event, c_arg__compute_se, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_survey_mean__impl(SEXP c_arg__design, SEXP c_arg__y, SEXP c_arg__deff_wor, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_rs_survey_mean__ffi(c_arg__design, c_arg__y, c_arg__deff_wor, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_rs_survey_post_stratify__impl(SEXP c_arg__design, SEXP c_arg__strata_post, SEXP c_arg__pop_totals) {
    SEXP res = savvy_rs_survey_post_stratify__ffi(c_arg__design, c_arg__strata_post, c_arg__pop_totals);
    return handle_result(res);
}

SEXP savvy_rs_survey_post_stratify_replicates__impl(SEXP c_arg__rep_design, SEXP c_arg__strata_post, SEXP c_arg__pop_totals) {
    SEXP res = savvy_rs_survey_post_stratify_replicates__ffi(c_arg__rep_design, c_arg__strata_post, c_arg__pop_totals);
    return handle_result(res);
}

SEXP savvy_rs_survey_quantile__impl(SEXP c_arg__design, SEXP c_arg__y, SEXP c_arg__probs, SEXP c_arg__rule, SEXP c_arg__ci_method, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_survey_quantile__ffi(c_arg__design, c_arg__y, c_arg__probs, c_arg__rule, c_arg__ci_method, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_survey_rake__impl(SEXP c_arg__design, SEXP c_arg__margins, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_survey_rake__ffi(c_arg__design, c_arg__margins, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_survey_rake_replicates__impl(SEXP c_arg__rep_design, SEXP c_arg__margins, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_survey_rake_replicates__ffi(c_arg__rep_design, c_arg__margins, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_survey_ratio__impl(SEXP c_arg__design, SEXP c_arg__numerator, SEXP c_arg__denominator, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_rs_survey_ratio__ffi(c_arg__design, c_arg__numerator, c_arg__denominator, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_rs_survey_sae_fay_herriot__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__sampling_var, SEXP c_arg__method, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__col_names) {
    SEXP res = savvy_rs_survey_sae_fay_herriot__ffi(c_arg__y, c_arg__x, c_arg__sampling_var, c_arg__method, c_arg__max_iter, c_arg__tol, c_arg__alpha, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_rs_survey_total__impl(SEXP c_arg__design, SEXP c_arg__y, SEXP c_arg__deff_wor, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_rs_survey_total__ffi(c_arg__design, c_arg__y, c_arg__deff_wor, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_rs_survival_calibration__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__predicted_survival, SEXP c_arg__horizon, SEXP c_arg__method) {
    SEXP res = savvy_rs_survival_calibration__ffi(c_arg__time, c_arg__event, c_arg__predicted_survival, c_arg__horizon, c_arg__method);
    return handle_result(res);
}

SEXP savvy_rs_survival_concordance_index__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__predicted_scores) {
    SEXP res = savvy_rs_survival_concordance_index__ffi(c_arg__time, c_arg__event, c_arg__predicted_scores);
    return handle_result(res);
}

SEXP savvy_rs_survival_integrated_brier_score__impl(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__survival_probs, SEXP c_arg__times) {
    SEXP res = savvy_rs_survival_integrated_brier_score__ffi(c_arg__train_time, c_arg__train_event, c_arg__test_time, c_arg__test_event, c_arg__survival_probs, c_arg__times);
    return handle_result(res);
}

SEXP savvy_rs_survival_ipcw_brier_score__impl(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__survival_probs, SEXP c_arg__time) {
    SEXP res = savvy_rs_survival_ipcw_brier_score__ffi(c_arg__train_time, c_arg__train_event, c_arg__test_time, c_arg__test_event, c_arg__survival_probs, c_arg__time);
    return handle_result(res);
}

SEXP savvy_rs_survival_logrank_test__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__group, SEXP c_arg__weight, SEXP c_arg__rho, SEXP c_arg__gamma, SEXP c_arg__strata) {
    SEXP res = savvy_rs_survival_logrank_test__ffi(c_arg__time, c_arg__event, c_arg__group, c_arg__weight, c_arg__rho, c_arg__gamma, c_arg__strata);
    return handle_result(res);
}

SEXP savvy_rs_survival_logrank_trend_test__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__group, SEXP c_arg__weight, SEXP c_arg__rho, SEXP c_arg__gamma, SEXP c_arg__scores, SEXP c_arg__strata) {
    SEXP res = savvy_rs_survival_logrank_trend_test__ffi(c_arg__time, c_arg__event, c_arg__group, c_arg__weight, c_arg__rho, c_arg__gamma, c_arg__scores, c_arg__strata);
    return handle_result(res);
}

SEXP savvy_rs_survival_time_dependent_auc__impl(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__risk_scores, SEXP c_arg__time) {
    SEXP res = savvy_rs_survival_time_dependent_auc__ffi(c_arg__train_time, c_arg__train_event, c_arg__test_time, c_arg__test_event, c_arg__risk_scores, c_arg__time);
    return handle_result(res);
}

SEXP savvy_rs_survival_uno_c_index__impl(SEXP c_arg__train_time, SEXP c_arg__train_event, SEXP c_arg__test_time, SEXP c_arg__test_event, SEXP c_arg__risk_scores, SEXP c_arg__tau) {
    SEXP res = savvy_rs_survival_uno_c_index__ffi(c_arg__train_time, c_arg__train_event, c_arg__test_time, c_arg__test_event, c_arg__risk_scores, c_arg__tau);
    return handle_result(res);
}

SEXP savvy_rs_tsa_acf__impl(SEXP c_arg__x, SEXP c_arg__nlags, SEXP c_arg__adjusted) {
    SEXP res = savvy_rs_tsa_acf__ffi(c_arg__x, c_arg__nlags, c_arg__adjusted);
    return handle_result(res);
}

SEXP savvy_rs_tsa_adf_test__impl(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags) {
    SEXP res = savvy_rs_tsa_adf_test__ffi(c_arg__x, c_arg__trend, c_arg__lag_rule, c_arg__max_lags, c_arg__fixed_lags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_andrews_bandwidth__impl(SEXP c_arg__u, SEXP c_arg__kernel) {
    SEXP res = savvy_rs_tsa_andrews_bandwidth__ffi(c_arg__u, c_arg__kernel);
    return handle_result(res);
}

SEXP savvy_rs_tsa_arch_lm_test__impl(SEXP c_arg__resid, SEXP c_arg__lags) {
    SEXP res = savvy_rs_tsa_arch_lm_test__ffi(c_arg__resid, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_ardl__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__max_p, SEXP c_arg__max_q, SEXP c_arg__case, SEXP c_arg__criterion, SEXP c_arg__mc_reps, SEXP c_arg__mc_seed, SEXP c_arg__p, SEXP c_arg__q) {
    SEXP res = savvy_rs_tsa_ardl__ffi(c_arg__y, c_arg__x, c_arg__max_p, c_arg__max_q, c_arg__case, c_arg__criterion, c_arg__mc_reps, c_arg__mc_seed, c_arg__p, c_arg__q);
    return handle_result(res);
}

SEXP savvy_rs_tsa_bds_test__impl(SEXP c_arg__x, SEXP c_arg__max_dim, SEXP c_arg__distance, SEXP c_arg__epsilon) {
    SEXP res = savvy_rs_tsa_bds_test__ffi(c_arg__x, c_arg__max_dim, c_arg__distance, c_arg__epsilon);
    return handle_result(res);
}

SEXP savvy_rs_tsa_binseg_detect__impl(SEXP c_arg__data, SEXP c_arg__cost, SEXP c_arg__penalty, SEXP c_arg__min_size, SEXP c_arg__var_floor, SEXP c_arg__clip_exponent, SEXP c_arg__nystrom_threshold, SEXP c_arg__nystrom_rank, SEXP c_arg__max_bkps, SEXP c_arg__gamma) {
    SEXP res = savvy_rs_tsa_binseg_detect__ffi(c_arg__data, c_arg__cost, c_arg__penalty, c_arg__min_size, c_arg__var_floor, c_arg__clip_exponent, c_arg__nystrom_threshold, c_arg__nystrom_rank, c_arg__max_bkps, c_arg__gamma);
    return handle_result(res);
}

SEXP savvy_rs_tsa_bipower_variation__impl(SEXP c_arg__returns) {
    SEXP res = savvy_rs_tsa_bipower_variation__ffi(c_arg__returns);
    return handle_result(res);
}

SEXP savvy_rs_tsa_bk_filter__impl(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__k) {
    SEXP res = savvy_rs_tsa_bk_filter__ffi(c_arg__x, c_arg__low, c_arg__high, c_arg__k);
    return handle_result(res);
}

SEXP savvy_rs_tsa_bns_jump_test__impl(SEXP c_arg__returns) {
    SEXP res = savvy_rs_tsa_bns_jump_test__ffi(c_arg__returns);
    return handle_result(res);
}

SEXP savvy_rs_tsa_bocpd_detect__impl(SEXP c_arg__y, SEXP c_arg__model, SEXP c_arg__hazard, SEXP c_arg__prune_tol, SEXP c_arg__cp_threshold, SEXP c_arg__mu0, SEXP c_arg__kappa0, SEXP c_arg__alpha0, SEXP c_arg__beta0) {
    SEXP res = savvy_rs_tsa_bocpd_detect__ffi(c_arg__y, c_arg__model, c_arg__hazard, c_arg__prune_tol, c_arg__cp_threshold, c_arg__mu0, c_arg__kappa0, c_arg__alpha0, c_arg__beta0);
    return handle_result(res);
}

SEXP savvy_rs_tsa_box_pierce_test__impl(SEXP c_arg__x, SEXP c_arg__lags, SEXP c_arg__model_df) {
    SEXP res = savvy_rs_tsa_box_pierce_test__ffi(c_arg__x, c_arg__lags, c_arg__model_df);
    return handle_result(res);
}

SEXP savvy_rs_tsa_burg__impl(SEXP c_arg__x, SEXP c_arg__order, SEXP c_arg__demean) {
    SEXP res = savvy_rs_tsa_burg__ffi(c_arg__x, c_arg__order, c_arg__demean);
    return handle_result(res);
}

SEXP savvy_rs_tsa_ccf__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__nlags) {
    SEXP res = savvy_rs_tsa_ccf__ffi(c_arg__x, c_arg__y, c_arg__nlags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_cf_filter__impl(SEXP c_arg__x, SEXP c_arg__low, SEXP c_arg__high, SEXP c_arg__drift) {
    SEXP res = savvy_rs_tsa_cf_filter__ffi(c_arg__x, c_arg__low, c_arg__high, c_arg__drift);
    return handle_result(res);
}

SEXP savvy_rs_tsa_circular_block_bootstrap__impl(SEXP c_arg__n, SEXP c_arg__block_len, SEXP c_arg__n_boot, SEXP c_arg__seed) {
    SEXP res = savvy_rs_tsa_circular_block_bootstrap__ffi(c_arg__n, c_arg__block_len, c_arg__n_boot, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_tsa_clark_west_test__impl(SEXP c_arg__y, SEXP c_arg__y_hat1, SEXP c_arg__y_hat2, SEXP c_arg__horizon) {
    SEXP res = savvy_rs_tsa_clark_west_test__ffi(c_arg__y, c_arg__y_hat1, c_arg__y_hat2, c_arg__horizon);
    return handle_result(res);
}

SEXP savvy_rs_tsa_classical_decompose__impl(SEXP c_arg__x, SEXP c_arg__period, SEXP c_arg__kind) {
    SEXP res = savvy_rs_tsa_classical_decompose__ffi(c_arg__x, c_arg__period, c_arg__kind);
    return handle_result(res);
}

SEXP savvy_rs_tsa_cscv_overfitting_test__impl(SEXP c_arg__scores, SEXP c_arg__n_blocks, SEXP c_arg__metric, SEXP c_arg__ddof, SEXP c_arg__oos_threshold, SEXP c_arg__seed, SEXP c_arg__max_combinations) {
    SEXP res = savvy_rs_tsa_cscv_overfitting_test__ffi(c_arg__scores, c_arg__n_blocks, c_arg__metric, c_arg__ddof, c_arg__oos_threshold, c_arg__seed, c_arg__max_combinations);
    return handle_result(res);
}

SEXP savvy_rs_tsa_dcc_garch__impl(SEXP c_arg__returns, SEXP c_arg__mean, SEXP c_arg__vol, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__dist, SEXP c_arg__max_iter, SEXP c_arg__o) {
    SEXP res = savvy_rs_tsa_dcc_garch__ffi(c_arg__returns, c_arg__mean, c_arg__vol, c_arg__p, c_arg__q, c_arg__dist, c_arg__max_iter, c_arg__o);
    return handle_result(res);
}

SEXP savvy_rs_tsa_df_gls_test__impl(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags) {
    SEXP res = savvy_rs_tsa_df_gls_test__ffi(c_arg__x, c_arg__trend, c_arg__lag_rule, c_arg__max_lags, c_arg__fixed_lags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_dfm__impl(SEXP c_arg__y, SEXP c_arg__n_factors, SEXP c_arg__factor_order, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_rs_tsa_dfm__ffi(c_arg__y, c_arg__n_factors, c_arg__factor_order, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_rs_tsa_diebold_mariano_test__impl(SEXP c_arg__e1, SEXP c_arg__e2, SEXP c_arg__horizon, SEXP c_arg__loss, SEXP c_arg__hln_correction, SEXP c_arg__use_bartlett, SEXP c_arg__alternative, SEXP c_arg__power) {
    SEXP res = savvy_rs_tsa_diebold_mariano_test__ffi(c_arg__e1, c_arg__e2, c_arg__horizon, c_arg__loss, c_arg__hln_correction, c_arg__use_bartlett, c_arg__alternative, c_arg__power);
    return handle_result(res);
}

SEXP savvy_rs_tsa_engle_granger_test__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags) {
    SEXP res = savvy_rs_tsa_engle_granger_test__ffi(c_arg__y, c_arg__x, c_arg__trend, c_arg__lag_rule, c_arg__max_lags, c_arg__fixed_lags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_es_acerbi_szekely_test__impl(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__es_forecasts, SEXP c_arg__alpha_tail, SEXP c_arg__sim_losses) {
    SEXP res = savvy_rs_tsa_es_acerbi_szekely_test__ffi(c_arg__losses, c_arg__var_forecasts, c_arg__es_forecasts, c_arg__alpha_tail, c_arg__sim_losses);
    return handle_result(res);
}

SEXP savvy_rs_tsa_es_mcneil_frey_test__impl(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__es_forecasts, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__scales) {
    SEXP res = savvy_rs_tsa_es_mcneil_frey_test__ffi(c_arg__losses, c_arg__var_forecasts, c_arg__es_forecasts, c_arg__n_boot, c_arg__seed, c_arg__scales);
    return handle_result(res);
}

SEXP savvy_rs_tsa_ets__impl(SEXP c_arg__y, SEXP c_arg__error, SEXP c_arg__trend, SEXP c_arg__seasonal, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__alpha, SEXP c_arg__period) {
    SEXP res = savvy_rs_tsa_ets__ffi(c_arg__y, c_arg__error, c_arg__trend, c_arg__seasonal, c_arg__max_iter, c_arg__forecast_steps, c_arg__alpha, c_arg__period);
    return handle_result(res);
}

SEXP savvy_rs_tsa_fit_ccr__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_tsa_fit_ccr__ffi(c_arg__y, c_arg__x, c_arg__trend, c_arg__kernel, c_arg__df_adjust, c_arg__alpha, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_tsa_fit_dols__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__lags, SEXP c_arg__leads, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_tsa_fit_dols__ffi(c_arg__y, c_arg__x, c_arg__trend, c_arg__kernel, c_arg__df_adjust, c_arg__alpha, c_arg__lags, c_arg__leads, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_tsa_fit_fmols__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__kernel, SEXP c_arg__df_adjust, SEXP c_arg__alpha, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_tsa_fit_fmols__ffi(c_arg__y, c_arg__x, c_arg__trend, c_arg__kernel, c_arg__df_adjust, c_arg__alpha, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_tsa_forecast_runner__impl(SEXP c_arg__series, SEXP c_arg__models, SEXP c_arg__horizon, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_tsa_forecast_runner__ffi(c_arg__series, c_arg__models, c_arg__horizon, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_tsa_garch__impl(SEXP c_arg__y, SEXP c_arg__mean, SEXP c_arg__vol, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__dist, SEXP c_arg__ar_lags, SEXP c_arg__d_trunc, SEXP c_arg__ewma_lambda, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__forecast_method, SEXP c_arg__forecast_sims, SEXP c_arg__forecast_seed, SEXP c_arg__o, SEXP c_arg__har_lags, SEXP c_arg__exog) {
    SEXP res = savvy_rs_tsa_garch__ffi(c_arg__y, c_arg__mean, c_arg__vol, c_arg__p, c_arg__q, c_arg__dist, c_arg__ar_lags, c_arg__d_trunc, c_arg__ewma_lambda, c_arg__max_iter, c_arg__forecast_steps, c_arg__forecast_method, c_arg__forecast_sims, c_arg__forecast_seed, c_arg__o, c_arg__har_lags, c_arg__exog);
    return handle_result(res);
}

SEXP savvy_rs_tsa_hamilton_filter__impl(SEXP c_arg__x, SEXP c_arg__h, SEXP c_arg__p) {
    SEXP res = savvy_rs_tsa_hamilton_filter__ffi(c_arg__x, c_arg__h, c_arg__p);
    return handle_result(res);
}

SEXP savvy_rs_tsa_hannan_rissanen_arma__impl(SEXP c_arg__y, SEXP c_arg__p, SEXP c_arg__q, SEXP c_arg__enforce_stability) {
    SEXP res = savvy_rs_tsa_hannan_rissanen_arma__ffi(c_arg__y, c_arg__p, c_arg__q, c_arg__enforce_stability);
    return handle_result(res);
}

SEXP savvy_rs_tsa_hawkes_loglik_grad__impl(SEXP c_arg__times, SEXP c_arg__t_end, SEXP c_arg__baseline, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__dims) {
    SEXP res = savvy_rs_tsa_hawkes_loglik_grad__ffi(c_arg__times, c_arg__t_end, c_arg__baseline, c_arg__alpha, c_arg__beta, c_arg__dims);
    return handle_result(res);
}

SEXP savvy_rs_tsa_hawkes_simulate__impl(SEXP c_arg__baseline, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__t_end, SEXP c_arg__max_events, SEXP c_arg__seed) {
    SEXP res = savvy_rs_tsa_hawkes_simulate__ffi(c_arg__baseline, c_arg__alpha, c_arg__beta, c_arg__t_end, c_arg__max_events, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_tsa_hp_filter__impl(SEXP c_arg__x, SEXP c_arg__lambda) {
    SEXP res = savvy_rs_tsa_hp_filter__ffi(c_arg__x, c_arg__lambda);
    return handle_result(res);
}

SEXP savvy_rs_tsa_is_ar_stationary__impl(SEXP c_arg__phi) {
    SEXP res = savvy_rs_tsa_is_ar_stationary__ffi(c_arg__phi);
    return handle_result(res);
}

SEXP savvy_rs_tsa_johansen_test__impl(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__det_order) {
    SEXP res = savvy_rs_tsa_johansen_test__ffi(c_arg__y, c_arg__lags, c_arg__det_order);
    return handle_result(res);
}

SEXP savvy_rs_tsa_kalman_filter__impl(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__forecast_steps, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov) {
    SEXP res = savvy_rs_tsa_kalman_filter__ffi(c_arg__y, c_arg__z, c_arg__t_mat, c_arg__r_mat, c_arg__q_mat, c_arg__h_mat, c_arg__init, c_arg__diffuse_kappa, c_arg__forecast_steps, c_arg__d, c_arg__c, c_arg__init_mean, c_arg__init_cov);
    return handle_result(res);
}

SEXP savvy_rs_tsa_kalman_smoother__impl(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov) {
    SEXP res = savvy_rs_tsa_kalman_smoother__ffi(c_arg__y, c_arg__z, c_arg__t_mat, c_arg__r_mat, c_arg__q_mat, c_arg__h_mat, c_arg__init, c_arg__diffuse_kappa, c_arg__d, c_arg__c, c_arg__init_mean, c_arg__init_cov);
    return handle_result(res);
}

SEXP savvy_rs_tsa_kernel_cpd_detect__impl(SEXP c_arg__data, SEXP c_arg__penalty, SEXP c_arg__min_size, SEXP c_arg__nystrom_threshold, SEXP c_arg__nystrom_rank, SEXP c_arg__gamma) {
    SEXP res = savvy_rs_tsa_kernel_cpd_detect__ffi(c_arg__data, c_arg__penalty, c_arg__min_size, c_arg__nystrom_threshold, c_arg__nystrom_rank, c_arg__gamma);
    return handle_result(res);
}

SEXP savvy_rs_tsa_kpss_test__impl(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lags) {
    SEXP res = savvy_rs_tsa_kpss_test__ffi(c_arg__x, c_arg__trend, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_ljung_box_test__impl(SEXP c_arg__x, SEXP c_arg__lags, SEXP c_arg__model_df) {
    SEXP res = savvy_rs_tsa_ljung_box_test__ffi(c_arg__x, c_arg__lags, c_arg__model_df);
    return handle_result(res);
}

SEXP savvy_rs_tsa_local_projections__impl(SEXP c_arg__y, SEXP c_arg__shock, SEXP c_arg__max_horizon, SEXP c_arg__lags, SEXP c_arg__alpha, SEXP c_arg__controls) {
    SEXP res = savvy_rs_tsa_local_projections__ffi(c_arg__y, c_arg__shock, c_arg__max_horizon, c_arg__lags, c_arg__alpha, c_arg__controls);
    return handle_result(res);
}

SEXP savvy_rs_tsa_markov_switching__impl(SEXP c_arg__y, SEXP c_arg__k_regimes, SEXP c_arg__ar_order, SEXP c_arg__switching_variance, SEXP c_arg__max_em_iter, SEXP c_arg__em_tol, SEXP c_arg__polish_lbfgs, SEXP c_arg__lbfgs_max_iter, SEXP c_arg__x) {
    SEXP res = savvy_rs_tsa_markov_switching__ffi(c_arg__y, c_arg__k_regimes, c_arg__ar_order, c_arg__switching_variance, c_arg__max_em_iter, c_arg__em_tol, c_arg__polish_lbfgs, c_arg__lbfgs_max_iter, c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_tsa_model_confidence_set__impl(SEXP c_arg__losses, SEXP c_arg__alpha, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__stat, SEXP c_arg__seed) {
    SEXP res = savvy_rs_tsa_model_confidence_set__ffi(c_arg__losses, c_arg__alpha, c_arg__avg_block_len, c_arg__n_boot, c_arg__stat, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_tsa_moving_block_bootstrap__impl(SEXP c_arg__n, SEXP c_arg__block_len, SEXP c_arg__n_boot, SEXP c_arg__seed) {
    SEXP res = savvy_rs_tsa_moving_block_bootstrap__ffi(c_arg__n, c_arg__block_len, c_arg__n_boot, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_tsa_mstl_decompose__impl(SEXP c_arg__x, SEXP c_arg__periods, SEXP c_arg__iterate, SEXP c_arg__robust, SEXP c_arg__seasonal) {
    SEXP res = savvy_rs_tsa_mstl_decompose__ffi(c_arg__x, c_arg__periods, c_arg__iterate, c_arg__robust, c_arg__seasonal);
    return handle_result(res);
}

SEXP savvy_rs_tsa_pacf__impl(SEXP c_arg__x, SEXP c_arg__nlags) {
    SEXP res = savvy_rs_tsa_pacf__ffi(c_arg__x, c_arg__nlags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_pelt_detect__impl(SEXP c_arg__data, SEXP c_arg__cost, SEXP c_arg__penalty, SEXP c_arg__min_size, SEXP c_arg__var_floor, SEXP c_arg__clip_exponent, SEXP c_arg__nystrom_threshold, SEXP c_arg__nystrom_rank, SEXP c_arg__gamma) {
    SEXP res = savvy_rs_tsa_pelt_detect__ffi(c_arg__data, c_arg__cost, c_arg__penalty, c_arg__min_size, c_arg__var_floor, c_arg__clip_exponent, c_arg__nystrom_threshold, c_arg__nystrom_rank, c_arg__gamma);
    return handle_result(res);
}

SEXP savvy_rs_tsa_periodogram__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_tsa_periodogram__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_tsa_phillips_ouliaris_test__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__test_type, SEXP c_arg__kernel, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_tsa_phillips_ouliaris_test__ffi(c_arg__y, c_arg__x, c_arg__trend, c_arg__test_type, c_arg__kernel, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_tsa_phillips_perron_test__impl(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lags) {
    SEXP res = savvy_rs_tsa_phillips_perron_test__ffi(c_arg__x, c_arg__trend, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_politis_white_block_length__impl(SEXP c_arg__y) {
    SEXP res = savvy_rs_tsa_politis_white_block_length__ffi(c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_tsa_realized_kernel__impl(SEXP c_arg__returns, SEXP c_arg__bandwidth) {
    SEXP res = savvy_rs_tsa_realized_kernel__ffi(c_arg__returns, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_rs_tsa_realized_variance__impl(SEXP c_arg__returns) {
    SEXP res = savvy_rs_tsa_realized_variance__ffi(c_arg__returns);
    return handle_result(res);
}

SEXP savvy_rs_tsa_reconcile_forecasts__impl(SEXP c_arg__s_mat, SEXP c_arg__base_forecasts, SEXP c_arg__method, SEXP c_arg__erm_lambda, SEXP c_arg__residuals, SEXP c_arg__actuals, SEXP c_arg__base_in_sample) {
    SEXP res = savvy_rs_tsa_reconcile_forecasts__ffi(c_arg__s_mat, c_arg__base_forecasts, c_arg__method, c_arg__erm_lambda, c_arg__residuals, c_arg__actuals, c_arg__base_in_sample);
    return handle_result(res);
}

SEXP savvy_rs_tsa_reconcile_permbu__impl(SEXP c_arg__s_mat, SEXP c_arg__marginal_samples, SEXP c_arg__residuals, SEXP c_arg__seed) {
    SEXP res = savvy_rs_tsa_reconcile_permbu__ffi(c_arg__s_mat, c_arg__marginal_samples, c_arg__residuals, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_tsa_seasonal_naive_forecast__impl(SEXP c_arg__y, SEXP c_arg__period, SEXP c_arg__steps, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_tsa_seasonal_naive_forecast__ffi(c_arg__y, c_arg__period, c_arg__steps, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_tsa_select_var_order__impl(SEXP c_arg__y, SEXP c_arg__max_lags, SEXP c_arg__trend) {
    SEXP res = savvy_rs_tsa_select_var_order__ffi(c_arg__y, c_arg__max_lags, c_arg__trend);
    return handle_result(res);
}

SEXP savvy_rs_tsa_simulation_smoother__impl(SEXP c_arg__y, SEXP c_arg__z, SEXP c_arg__t_mat, SEXP c_arg__r_mat, SEXP c_arg__q_mat, SEXP c_arg__h_mat, SEXP c_arg__init, SEXP c_arg__diffuse_kappa, SEXP c_arg__n_draws, SEXP c_arg__seed, SEXP c_arg__d, SEXP c_arg__c, SEXP c_arg__init_mean, SEXP c_arg__init_cov) {
    SEXP res = savvy_rs_tsa_simulation_smoother__ffi(c_arg__y, c_arg__z, c_arg__t_mat, c_arg__r_mat, c_arg__q_mat, c_arg__h_mat, c_arg__init, c_arg__diffuse_kappa, c_arg__n_draws, c_arg__seed, c_arg__d, c_arg__c, c_arg__init_mean, c_arg__init_cov);
    return handle_result(res);
}

SEXP savvy_rs_tsa_spa_test__impl(SEXP c_arg__benchmark_loss, SEXP c_arg__model_losses, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__studentized, SEXP c_arg__seed) {
    SEXP res = savvy_rs_tsa_spa_test__ffi(c_arg__benchmark_loss, c_arg__model_losses, c_arg__avg_block_len, c_arg__n_boot, c_arg__studentized, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_tsa_stationary_bootstrap__impl(SEXP c_arg__n, SEXP c_arg__avg_block_len, SEXP c_arg__n_boot, SEXP c_arg__seed) {
    SEXP res = savvy_rs_tsa_stationary_bootstrap__ffi(c_arg__n, c_arg__avg_block_len, c_arg__n_boot, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_rs_tsa_stl_decompose__impl(SEXP c_arg__x, SEXP c_arg__period, SEXP c_arg__seasonal, SEXP c_arg__seasonal_deg, SEXP c_arg__trend_deg, SEXP c_arg__low_pass_deg, SEXP c_arg__robust, SEXP c_arg__trend, SEXP c_arg__low_pass, SEXP c_arg__inner_iter, SEXP c_arg__outer_iter) {
    SEXP res = savvy_rs_tsa_stl_decompose__ffi(c_arg__x, c_arg__period, c_arg__seasonal, c_arg__seasonal_deg, c_arg__trend_deg, c_arg__low_pass_deg, c_arg__robust, c_arg__trend, c_arg__low_pass, c_arg__inner_iter, c_arg__outer_iter);
    return handle_result(res);
}

SEXP savvy_rs_tsa_svar__impl(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__trend, SEXP c_arg__ident, SEXP c_arg__irf_steps, SEXP c_arg__fevd_steps, SEXP c_arg__a_mask, SEXP c_arg__b_mask) {
    SEXP res = savvy_rs_tsa_svar__ffi(c_arg__y, c_arg__lags, c_arg__trend, c_arg__ident, c_arg__irf_steps, c_arg__fevd_steps, c_arg__a_mask, c_arg__b_mask);
    return handle_result(res);
}

SEXP savvy_rs_tsa_theta__impl(SEXP c_arg__y, SEXP c_arg__period, SEXP c_arg__forecast_steps, SEXP c_arg__alpha) {
    SEXP res = savvy_rs_tsa_theta__ffi(c_arg__y, c_arg__period, c_arg__forecast_steps, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_rs_tsa_ucm__impl(SEXP c_arg__y, SEXP c_arg__level, SEXP c_arg__cycle, SEXP c_arg__max_iter, SEXP c_arg__forecast_steps, SEXP c_arg__seasonal) {
    SEXP res = savvy_rs_tsa_ucm__ffi(c_arg__y, c_arg__level, c_arg__cycle, c_arg__max_iter, c_arg__forecast_steps, c_arg__seasonal);
    return handle_result(res);
}

SEXP savvy_rs_tsa_var__impl(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__trend, SEXP c_arg__forecast_steps, SEXP c_arg__irf_steps, SEXP c_arg__fevd_steps, SEXP c_arg__irf_boot, SEXP c_arg__irf_alpha, SEXP c_arg__irf_seed, SEXP c_arg__granger_pairs) {
    SEXP res = savvy_rs_tsa_var__ffi(c_arg__y, c_arg__lags, c_arg__trend, c_arg__forecast_steps, c_arg__irf_steps, c_arg__fevd_steps, c_arg__irf_boot, c_arg__irf_alpha, c_arg__irf_seed, c_arg__granger_pairs);
    return handle_result(res);
}

SEXP savvy_rs_tsa_var_christoffersen_test__impl(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__alpha_tail) {
    SEXP res = savvy_rs_tsa_var_christoffersen_test__ffi(c_arg__losses, c_arg__var_forecasts, c_arg__alpha_tail);
    return handle_result(res);
}

SEXP savvy_rs_tsa_var_kupiec_test__impl(SEXP c_arg__losses, SEXP c_arg__var_forecasts, SEXP c_arg__alpha_tail) {
    SEXP res = savvy_rs_tsa_var_kupiec_test__ffi(c_arg__losses, c_arg__var_forecasts, c_arg__alpha_tail);
    return handle_result(res);
}

SEXP savvy_rs_tsa_variance_ratio_test__impl(SEXP c_arg__x, SEXP c_arg__period) {
    SEXP res = savvy_rs_tsa_variance_ratio_test__ffi(c_arg__x, c_arg__period);
    return handle_result(res);
}

SEXP savvy_rs_tsa_vecm__impl(SEXP c_arg__y, SEXP c_arg__lags, SEXP c_arg__coint_rank, SEXP c_arg__det_order, SEXP c_arg__forecast_steps) {
    SEXP res = savvy_rs_tsa_vecm__ffi(c_arg__y, c_arg__lags, c_arg__coint_rank, c_arg__det_order, c_arg__forecast_steps);
    return handle_result(res);
}

SEXP savvy_rs_tsa_welch_psd__impl(SEXP c_arg__x, SEXP c_arg__nperseg, SEXP c_arg__noverlap) {
    SEXP res = savvy_rs_tsa_welch_psd__ffi(c_arg__x, c_arg__nperseg, c_arg__noverlap);
    return handle_result(res);
}

SEXP savvy_rs_tsa_yule_walker__impl(SEXP c_arg__x, SEXP c_arg__order, SEXP c_arg__adjusted, SEXP c_arg__demean) {
    SEXP res = savvy_rs_tsa_yule_walker__ffi(c_arg__x, c_arg__order, c_arg__adjusted, c_arg__demean);
    return handle_result(res);
}

SEXP savvy_rs_tsa_zivot_andrews_test__impl(SEXP c_arg__x, SEXP c_arg__break_kind, SEXP c_arg__lag_rule, SEXP c_arg__trim, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags) {
    SEXP res = savvy_rs_tsa_zivot_andrews_test__ffi(c_arg__x, c_arg__break_kind, c_arg__lag_rule, c_arg__trim, c_arg__max_lags, c_arg__fixed_lags);
    return handle_result(res);
}

SEXP savvy_AalenAdditiveHandle_cumulative_coef_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_AalenAdditiveHandle_cumulative_coef_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_AalenAdditiveHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__fit_intercept, SEXP c_arg__weight_kind, SEXP c_arg__allow_rank_deficient_tail, SEXP c_arg__level, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__col_names) {
    SEXP res = savvy_AalenAdditiveHandle_fit__ffi(c_arg__x, c_arg__time, c_arg__event, c_arg__fit_intercept, c_arg__weight_kind, c_arg__allow_rank_deficient_tail, c_arg__level, c_arg__weights, c_arg__weight_type, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_AalenAdditiveHandle_info__impl(SEXP self__) {
    SEXP res = savvy_AalenAdditiveHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_AalenJohansenHandle_cif_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_AalenJohansenHandle_cif_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_AalenJohansenHandle_fit__impl(SEXP c_arg__time, SEXP c_arg__event_type, SEXP c_arg__target_cause, SEXP c_arg__level) {
    SEXP res = savvy_AalenJohansenHandle_fit__ffi(c_arg__time, c_arg__event_type, c_arg__target_cause, c_arg__level);
    return handle_result(res);
}

SEXP savvy_AalenJohansenHandle_table__impl(SEXP self__) {
    SEXP res = savvy_AalenJohansenHandle_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_AftHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_AftHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_AftHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_AftHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_AftHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_AftHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_AftHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_AftHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_AftHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__time_col, SEXP c_arg__event_col, SEXP c_arg__family, SEXP c_arg__robust, SEXP c_arg__ridge, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__knots) {
    SEXP res = savvy_AftHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__time_col, c_arg__event_col, c_arg__family, c_arg__robust, c_arg__ridge, c_arg__level, c_arg__missing, c_arg__weights, c_arg__weight_type, c_arg__cluster, c_arg__knots);
    return handle_result(res);
}

SEXP savvy_AftHandle_fit_matrix__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__family, SEXP c_arg__fit_intercept, SEXP c_arg__robust, SEXP c_arg__ridge, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__col_names, SEXP c_arg__knots) {
    SEXP res = savvy_AftHandle_fit_matrix__ffi(c_arg__x, c_arg__time, c_arg__event, c_arg__family, c_arg__fit_intercept, c_arg__robust, c_arg__ridge, c_arg__level, c_arg__missing, c_arg__weights, c_arg__weight_type, c_arg__cluster, c_arg__col_names, c_arg__knots);
    return handle_result(res);
}

SEXP savvy_AftHandle_predict_df__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__pred_type, SEXP c_arg__times) {
    SEXP res = savvy_AftHandle_predict_df__ffi(self__, c_arg__data, c_arg__pred_type, c_arg__times);
    return handle_result(res);
}

SEXP savvy_AftHandle_predict_matrix__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__pred_type, SEXP c_arg__times) {
    SEXP res = savvy_AftHandle_predict_matrix__ffi(self__, c_arg__x_new, c_arg__pred_type, c_arg__times);
    return handle_result(res);
}

SEXP savvy_AftHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_AftHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_AftHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_AftHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_ar_coefs__impl(SEXP self__) {
    SEXP res = savvy_ArimaHandle_ar_coefs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_ArimaHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_ArimaHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_ArimaHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_ArimaHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__p, SEXP c_arg__d, SEXP c_arg__q, SEXP c_arg__sp, SEXP c_arg__sd, SEXP c_arg__sq, SEXP c_arg__period, SEXP c_arg__enforce_stationarity, SEXP c_arg__include_constant, SEXP c_arg__exog, SEXP c_arg__max_iter, SEXP c_arg__compute_se) {
    SEXP res = savvy_ArimaHandle_fit__ffi(c_arg__y, c_arg__p, c_arg__d, c_arg__q, c_arg__sp, c_arg__sd, c_arg__sq, c_arg__period, c_arg__enforce_stationarity, c_arg__include_constant, c_arg__exog, c_arg__max_iter, c_arg__compute_se);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_fit_auto__impl(SEXP c_arg__y, SEXP c_arg__max_p, SEXP c_arg__max_d, SEXP c_arg__max_q, SEXP c_arg__period, SEXP c_arg__max_sp, SEXP c_arg__max_sd, SEXP c_arg__max_sq, SEXP c_arg__criterion, SEXP c_arg__max_models, SEXP c_arg__d, SEXP c_arg__sd) {
    SEXP res = savvy_ArimaHandle_fit_auto__ffi(c_arg__y, c_arg__max_p, c_arg__max_d, c_arg__max_q, c_arg__period, c_arg__max_sp, c_arg__max_sd, c_arg__max_sq, c_arg__criterion, c_arg__max_models, c_arg__d, c_arg__sd);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_forecast__impl(SEXP self__, SEXP c_arg__steps, SEXP c_arg__level, SEXP c_arg__exog_future) {
    SEXP res = savvy_ArimaHandle_forecast__ffi(self__, c_arg__steps, c_arg__level, c_arg__exog_future);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_ma_coefs__impl(SEXP self__) {
    SEXP res = savvy_ArimaHandle_ma_coefs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_residuals__impl(SEXP self__) {
    SEXP res = savvy_ArimaHandle_residuals__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_ArimaHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_ArimaHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_AutoCesHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__period, SEXP c_arg__max_iter, SEXP c_arg__seasonality) {
    SEXP res = savvy_AutoCesHandle_fit__ffi(c_arg__y, c_arg__period, c_arg__max_iter, c_arg__seasonality);
    return handle_result(res);
}

SEXP savvy_AutoCesHandle_forecast__impl(SEXP self__, SEXP c_arg__steps, SEXP c_arg__alpha) {
    SEXP res = savvy_AutoCesHandle_forecast__ffi(self__, c_arg__steps, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_AutoCesHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_AutoCesHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BSplineBasisHandle_details__impl(SEXP self__) {
    SEXP res = savvy_BSplineBasisHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BSplineBasisHandle_eval__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_BSplineBasisHandle_eval__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_BSplineBasisHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__degree, SEXP c_arg__include_intercept) {
    SEXP res = savvy_BSplineBasisHandle_fit__ffi(c_arg__x, c_arg__df, c_arg__degree, c_arg__include_intercept);
    return handle_result(res);
}

SEXP savvy_BamHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__method, SEXP c_arg__include_intercept, SEXP c_arg__discrete, SEXP c_arg__chunk_size, SEXP c_arg__n_discrete_bins, SEXP c_arg__tensor_marginal_bins, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__x_param, SEXP c_arg__x_smooth, SEXP c_arg__smooth_terms, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__lambdas, SEXP c_arg__weights, SEXP c_arg__offset, SEXP c_arg__param_names) {
    SEXP res = savvy_BamHandle_fit__ffi(c_arg__y, c_arg__family, c_arg__method, c_arg__include_intercept, c_arg__discrete, c_arg__chunk_size, c_arg__n_discrete_bins, c_arg__tensor_marginal_bins, c_arg__max_iter, c_arg__tol, c_arg__alpha, c_arg__x_param, c_arg__x_smooth, c_arg__smooth_terms, c_arg__link, c_arg__link_power, c_arg__lambdas, c_arg__weights, c_arg__offset, c_arg__param_names);
    return handle_result(res);
}

SEXP savvy_BamHandle_predict__impl(SEXP self__, SEXP c_arg__response_scale, SEXP c_arg__x_param_new, SEXP c_arg__x_smooth_new, SEXP c_arg__offset_new) {
    SEXP res = savvy_BamHandle_predict__ffi(self__, c_arg__response_scale, c_arg__x_param_new, c_arg__x_smooth_new, c_arg__offset_new);
    return handle_result(res);
}

SEXP savvy_BamHandle_predict_terms__impl(SEXP self__, SEXP c_arg__x_smooth_new) {
    SEXP res = savvy_BamHandle_predict_terms__ffi(self__, c_arg__x_smooth_new);
    return handle_result(res);
}

SEXP savvy_BamHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_BamHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BartHandle_details__impl(SEXP self__) {
    SEXP res = savvy_BartHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BartHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kind, SEXP c_arg__n_trees, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__thin, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__k, SEXP c_arg__nu, SEXP c_arg__q, SEXP c_arg__numcut, SEXP c_arg__min_leaf_obs, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BartHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__kind, c_arg__n_trees, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__thin, c_arg__alpha, c_arg__beta, c_arg__k, c_arg__nu, c_arg__q, c_arg__numcut, c_arg__min_leaf_obs, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BartHandle_idata__impl(SEXP self__) {
    SEXP res = savvy_BartHandle_idata__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BartHandle_predict__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__alpha, SEXP c_arg__seed) {
    SEXP res = savvy_BartHandle_predict__ffi(self__, c_arg__x_new, c_arg__alpha, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BartHandle_predict_draws__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_BartHandle_predict_draws__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_BartHandle_predict_mean__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_BartHandle_predict_mean__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_constrain_draw__impl(SEXP self__, SEXP c_arg__z) {
    SEXP res = savvy_BayesCompiledModelHandle_constrain_draw__ffi(self__, c_arg__z);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_eval_logp__impl(SEXP self__, SEXP c_arg__z) {
    SEXP res = savvy_BayesCompiledModelHandle_eval_logp__ffi(self__, c_arg__z);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_eval_logp_and_grad__impl(SEXP self__, SEXP c_arg__z) {
    SEXP res = savvy_BayesCompiledModelHandle_eval_logp_and_grad__ffi(self__, c_arg__z);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_eval_marginal_laplace__impl(SEXP self__, SEXP c_arg__theta, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__max_lm_damping, SEXP c_arg__u_init) {
    SEXP res = savvy_BayesCompiledModelHandle_eval_marginal_laplace__ffi(self__, c_arg__theta, c_arg__theta_indices, c_arg__latent_indices, c_arg__inner_max_iter, c_arg__inner_grad_tol, c_arg__max_lm_damping, c_arg__u_init);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_eval_pointwise_log_lik__impl(SEXP self__, SEXP c_arg__idata) {
    SEXP res = savvy_BayesCompiledModelHandle_eval_pointwise_log_lik__ffi(self__, c_arg__idata);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_fit_advi__impl(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_fit_advi__ffi(self__, c_arg__mode, c_arg__max_iter, c_arg__learning_rate, c_arg__mc_samples, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_fit_laplace__impl(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_fit_laplace__ffi(self__, c_arg__max_iter, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_fit_marginal_laplace__impl(SEXP self__, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__outer_max_iter, SEXP c_arg__outer_grad_tol, SEXP c_arg__compute_outer_hessian, SEXP c_arg__fd_step, SEXP c_arg__max_lm_damping, SEXP c_arg__init_theta, SEXP c_arg__init_u) {
    SEXP res = savvy_BayesCompiledModelHandle_fit_marginal_laplace__ffi(self__, c_arg__theta_indices, c_arg__latent_indices, c_arg__inner_max_iter, c_arg__inner_grad_tol, c_arg__outer_max_iter, c_arg__outer_grad_tol, c_arg__compute_outer_hessian, c_arg__fd_step, c_arg__max_lm_damping, c_arg__init_theta, c_arg__init_u);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_fit_pathfinder__impl(SEXP self__, SEXP c_arg__n_paths, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_fit_pathfinder__ffi(self__, c_arg__n_paths, c_arg__max_iter, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_BayesCompiledModelHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_obs_names__impl(SEXP self__) {
    SEXP res = savvy_BayesCompiledModelHandle_obs_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_param_names__impl(SEXP self__) {
    SEXP res = savvy_BayesCompiledModelHandle_param_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_hmc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_hmc__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__n_leapfrog, c_arg__target_accept, c_arg__mass_matrix, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_mclmc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_eevpd, SEXP c_arg__max_eevpd, SEXP c_arg__adapt_mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__init_step_size, SEXP c_arg__init_l, SEXP c_arg__init) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_mclmc__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_eevpd, c_arg__max_eevpd, c_arg__adapt_mass_matrix, c_arg__init_radius, c_arg__compute_log_lik, c_arg__seed, c_arg__init_step_size, c_arg__init_l, c_arg__init);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_metropolis__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_metropolis__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__initial_scale, c_arg__target_accept, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_nuts__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_nuts__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__mass_matrix, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_posterior_predictive__impl(SEXP self__, SEXP c_arg__idata, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_posterior_predictive__ffi(self__, c_arg__idata, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_prior_predictive__impl(SEXP self__, SEXP c_arg__n_draws, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_prior_predictive__ffi(self__, c_arg__n_draws, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_slice__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_slice__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__initial_width, c_arg__max_stepping_out, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_smc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_smc__ffi(self__, c_arg__n_chains, c_arg__n_particles, c_arg__ess_threshold, c_arg__n_rejuvenation_steps, c_arg__kernel, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_sample_walnuts__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__max_halving_level, SEXP c_arg__micro_energy_tol, SEXP c_arg__max_stop_prob, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init) {
    SEXP res = savvy_BayesCompiledModelHandle_sample_walnuts__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__max_delta_h, c_arg__max_halving_level, c_arg__micro_energy_tol, c_arg__max_stop_prob, c_arg__mass_matrix, c_arg__init_radius, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank, c_arg__init_step_size, c_arg__init);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_unconstrained_dim__impl(SEXP self__) {
    SEXP res = savvy_BayesCompiledModelHandle_unconstrained_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesCompiledModelHandle_unconstrained_names__impl(SEXP self__) {
    SEXP res = savvy_BayesCompiledModelHandle_unconstrained_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_binomial_trials__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_binomial_trials__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_centered_predictors__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_centered_predictors__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_compiled__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_compiled__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_eval_marginal_laplace__impl(SEXP self__, SEXP c_arg__theta, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__max_lm_damping, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__u_init) {
    SEXP res = savvy_BayesFormulaModelHandle_eval_marginal_laplace__ffi(self__, c_arg__theta, c_arg__inner_max_iter, c_arg__inner_grad_tol, c_arg__max_lm_damping, c_arg__theta_indices, c_arg__latent_indices, c_arg__u_init);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_eval_pointwise_log_lik__impl(SEXP self__, SEXP c_arg__idata) {
    SEXP res = savvy_BayesFormulaModelHandle_eval_pointwise_log_lik__ffi(self__, c_arg__idata);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_family__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_family__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_fit_advi__impl(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesFormulaModelHandle_fit_advi__ffi(self__, c_arg__mode, c_arg__max_iter, c_arg__learning_rate, c_arg__mc_samples, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_fit_laplace__impl(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesFormulaModelHandle_fit_laplace__ffi(self__, c_arg__max_iter, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_fit_marginal_laplace__impl(SEXP self__, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__outer_max_iter, SEXP c_arg__outer_grad_tol, SEXP c_arg__compute_outer_hessian, SEXP c_arg__fd_step, SEXP c_arg__max_lm_damping, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__init_theta, SEXP c_arg__init_u) {
    SEXP res = savvy_BayesFormulaModelHandle_fit_marginal_laplace__ffi(self__, c_arg__inner_max_iter, c_arg__inner_grad_tol, c_arg__outer_max_iter, c_arg__outer_grad_tol, c_arg__compute_outer_hessian, c_arg__fd_step, c_arg__max_lm_damping, c_arg__theta_indices, c_arg__latent_indices, c_arg__init_theta, c_arg__init_u);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_fit_pathfinder__impl(SEXP self__, SEXP c_arg__n_paths, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesFormulaModelHandle_fit_pathfinder__ffi(self__, c_arg__n_paths, c_arg__max_iter, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_fixed_effect_names__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_fixed_effect_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_has_intercept__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_has_intercept__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_kept_rows__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_kept_rows__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_new__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__missing, SEXP c_arg__random_effects_param, SEXP c_arg__center_predictors, SEXP c_arg__scale_prior, SEXP c_arg__prior_scale_multiplier, SEXP c_arg__lkj_eta, SEXP c_arg__binomial_trials_col, SEXP c_arg__binomial_trials, SEXP c_arg__offset_col) {
    SEXP res = savvy_BayesFormulaModelHandle_new__ffi(c_arg__formula, c_arg__data, c_arg__family, c_arg__missing, c_arg__random_effects_param, c_arg__center_predictors, c_arg__scale_prior, c_arg__prior_scale_multiplier, c_arg__lkj_eta, c_arg__binomial_trials_col, c_arg__binomial_trials, c_arg__offset_col);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_param_names__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_param_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_predictor_means__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_predictor_means__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_predictor_sds__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_predictor_sds__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_random_effect_blocks__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_random_effect_blocks__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_random_effects_param__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_random_effects_param__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_response__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_response__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_hmc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_hmc__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__n_leapfrog, c_arg__target_accept, c_arg__mass_matrix, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_mclmc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_eevpd, SEXP c_arg__max_eevpd, SEXP c_arg__adapt_mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__init_step_size, SEXP c_arg__init_l, SEXP c_arg__init) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_mclmc__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_eevpd, c_arg__max_eevpd, c_arg__adapt_mass_matrix, c_arg__init_radius, c_arg__compute_log_lik, c_arg__seed, c_arg__init_step_size, c_arg__init_l, c_arg__init);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_metropolis__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_metropolis__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__initial_scale, c_arg__target_accept, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_nuts__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_nuts__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__mass_matrix, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_posterior_predictive__impl(SEXP self__, SEXP c_arg__idata, SEXP c_arg__seed) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_posterior_predictive__ffi(self__, c_arg__idata, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_slice__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_slice__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__initial_width, c_arg__max_stepping_out, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_smc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_smc__ffi(self__, c_arg__n_chains, c_arg__n_particles, c_arg__ess_threshold, c_arg__n_rejuvenation_steps, c_arg__kernel, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_sample_walnuts__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__max_halving_level, SEXP c_arg__micro_energy_tol, SEXP c_arg__max_stop_prob, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init) {
    SEXP res = savvy_BayesFormulaModelHandle_sample_walnuts__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__max_delta_h, c_arg__max_halving_level, c_arg__micro_energy_tol, c_arg__max_stop_prob, c_arg__mass_matrix, c_arg__init_radius, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank, c_arg__init_step_size, c_arg__init);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_theta_indices__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_theta_indices__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_u_indices__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_u_indices__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_unconstrained_dim__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_unconstrained_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesFormulaModelHandle_unconstrained_names__impl(SEXP self__) {
    SEXP res = savvy_BayesFormulaModelHandle_unconstrained_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_bfmi__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_bfmi__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_draws_matrix__impl(SEXP self__, SEXP c_arg__param) {
    SEXP res = savvy_BayesIdataHandle_draws_matrix__ffi(self__, c_arg__param);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_draws_table__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_draws_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_log_likelihood__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_log_likelihood__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_mclmc_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_mclmc_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_param_names__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_param_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_psis_loo__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_psis_loo__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_summary__impl(SEXP self__, SEXP c_arg__hdi_prob) {
    SEXP res = savvy_BayesIdataHandle_summary__ffi(self__, c_arg__hdi_prob);
    return handle_result(res);
}

SEXP savvy_BayesIdataHandle_waic__impl(SEXP self__) {
    SEXP res = savvy_BayesIdataHandle_waic__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_add_hsgp__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__kernel, SEXP c_arg__n_basis, SEXP c_arg__boundary_factors, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__alpha) {
    SEXP res = savvy_BayesModelHandle_add_hsgp__ffi(self__, c_arg__name, c_arg__x, c_arg__kernel, c_arg__n_basis, c_arg__boundary_factors, c_arg__variance, c_arg__length_scales, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_add_potential__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__logp_var) {
    SEXP res = savvy_BayesModelHandle_add_potential__ffi(self__, c_arg__name, c_arg__logp_var);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_beta__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha, SEXP c_arg__beta) {
    SEXP res = savvy_BayesModelHandle_beta__ffi(self__, c_arg__name, c_arg__alpha, c_arg__beta);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_beta_vec__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__alpha, SEXP c_arg__beta) {
    SEXP res = savvy_BayesModelHandle_beta_vec__ffi(self__, c_arg__name, c_arg__dim, c_arg__alpha, c_arg__beta);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_cauchy__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__loc, SEXP c_arg__scale) {
    SEXP res = savvy_BayesModelHandle_cauchy__ffi(self__, c_arg__name, c_arg__loc, c_arg__scale);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_compile__impl(SEXP self__) {
    SEXP res = savvy_BayesModelHandle_compile__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_deterministic__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__op, SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_BayesModelHandle_deterministic__ffi(self__, c_arg__name, c_arg__op, c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_dirichlet__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha) {
    SEXP res = savvy_BayesModelHandle_dirichlet__ffi(self__, c_arg__name, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_dirichlet_vars__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha) {
    SEXP res = savvy_BayesModelHandle_dirichlet_vars__ffi(self__, c_arg__name, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_dot__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__lhs, SEXP c_arg__rhs) {
    SEXP res = savvy_BayesModelHandle_dot__ffi(self__, c_arg__name, c_arg__lhs, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_eval_marginal_laplace__impl(SEXP self__, SEXP c_arg__theta, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__max_lm_damping, SEXP c_arg__u_init) {
    SEXP res = savvy_BayesModelHandle_eval_marginal_laplace__ffi(self__, c_arg__theta, c_arg__theta_indices, c_arg__latent_indices, c_arg__inner_max_iter, c_arg__inner_grad_tol, c_arg__max_lm_damping, c_arg__u_init);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_exponential__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__rate) {
    SEXP res = savvy_BayesModelHandle_exponential__ffi(self__, c_arg__name, c_arg__rate);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_exponential_vec__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__rate) {
    SEXP res = savvy_BayesModelHandle_exponential_vec__ffi(self__, c_arg__name, c_arg__dim, c_arg__rate);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_fit_advi__impl(SEXP self__, SEXP c_arg__mode, SEXP c_arg__max_iter, SEXP c_arg__learning_rate, SEXP c_arg__mc_samples, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesModelHandle_fit_advi__ffi(self__, c_arg__mode, c_arg__max_iter, c_arg__learning_rate, c_arg__mc_samples, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_fit_laplace__impl(SEXP self__, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesModelHandle_fit_laplace__ffi(self__, c_arg__max_iter, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_fit_marginal_laplace__impl(SEXP self__, SEXP c_arg__theta_indices, SEXP c_arg__latent_indices, SEXP c_arg__inner_max_iter, SEXP c_arg__inner_grad_tol, SEXP c_arg__outer_max_iter, SEXP c_arg__outer_grad_tol, SEXP c_arg__compute_outer_hessian, SEXP c_arg__fd_step, SEXP c_arg__max_lm_damping, SEXP c_arg__init_theta, SEXP c_arg__init_u) {
    SEXP res = savvy_BayesModelHandle_fit_marginal_laplace__ffi(self__, c_arg__theta_indices, c_arg__latent_indices, c_arg__inner_max_iter, c_arg__inner_grad_tol, c_arg__outer_max_iter, c_arg__outer_grad_tol, c_arg__compute_outer_hessian, c_arg__fd_step, c_arg__max_lm_damping, c_arg__init_theta, c_arg__init_u);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_fit_pathfinder__impl(SEXP self__, SEXP c_arg__n_paths, SEXP c_arg__max_iter, SEXP c_arg__n_draws, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesModelHandle_fit_pathfinder__ffi(self__, c_arg__n_paths, c_arg__max_iter, c_arg__n_draws, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_gamma__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__shape, SEXP c_arg__rate) {
    SEXP res = savvy_BayesModelHandle_gamma__ffi(self__, c_arg__name, c_arg__shape, c_arg__rate);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_gamma_vec__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__shape, SEXP c_arg__rate) {
    SEXP res = savvy_BayesModelHandle_gamma_vec__ffi(self__, c_arg__name, c_arg__dim, c_arg__shape, c_arg__rate);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_half_cauchy__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__scale) {
    SEXP res = savvy_BayesModelHandle_half_cauchy__ffi(self__, c_arg__name, c_arg__scale);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_half_normal__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__sigma) {
    SEXP res = savvy_BayesModelHandle_half_normal__ffi(self__, c_arg__name, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_half_normal_vec__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__sigma) {
    SEXP res = savvy_BayesModelHandle_half_normal_vec__ffi(self__, c_arg__name, c_arg__dim, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_hsgp_design_matrix__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__x_star) {
    SEXP res = savvy_BayesModelHandle_hsgp_design_matrix__ffi(self__, c_arg__name, c_arg__x_star);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_inverse_gamma__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__shape, SEXP c_arg__scale) {
    SEXP res = savvy_BayesModelHandle_inverse_gamma__ffi(self__, c_arg__name, c_arg__shape, c_arg__scale);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_laplace__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__loc, SEXP c_arg__scale) {
    SEXP res = savvy_BayesModelHandle_laplace__ffi(self__, c_arg__name, c_arg__loc, c_arg__scale);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_linear_combination__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__weights, SEXP c_arg__vars) {
    SEXP res = savvy_BayesModelHandle_linear_combination__ffi(self__, c_arg__name, c_arg__weights, c_arg__vars);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_lkj_cholesky__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__eta) {
    SEXP res = savvy_BayesModelHandle_lkj_cholesky__ffi(self__, c_arg__name, c_arg__dim, c_arg__eta);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_log_normal__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma) {
    SEXP res = savvy_BayesModelHandle_log_normal__ffi(self__, c_arg__name, c_arg__mu, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_logsumexp__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__vars) {
    SEXP res = savvy_BayesModelHandle_logsumexp__ffi(self__, c_arg__name, c_arg__vars);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_new__impl(void) {
    SEXP res = savvy_BayesModelHandle_new__ffi();
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_normal__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma) {
    SEXP res = savvy_BayesModelHandle_normal__ffi(self__, c_arg__name, c_arg__mu, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_normal_vec__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__mu, SEXP c_arg__sigma) {
    SEXP res = savvy_BayesModelHandle_normal_vec__ffi(self__, c_arg__name, c_arg__dim, c_arg__mu, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_bernoulli__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__p, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_bernoulli__ffi(self__, c_arg__name, c_arg__p, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_bernoulli_logit__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__logit_p, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_bernoulli_logit__ffi(self__, c_arg__name, c_arg__logit_p, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_beta__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__alpha, SEXP c_arg__beta, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_beta__ffi(self__, c_arg__name, c_arg__alpha, c_arg__beta, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_binomial__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__n_trials, SEXP c_arg__p, SEXP c_arg__k) {
    SEXP res = savvy_BayesModelHandle_observe_binomial__ffi(self__, c_arg__name, c_arg__n_trials, c_arg__p, c_arg__k);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_exponential__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__rate, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_exponential__ffi(self__, c_arg__name, c_arg__rate, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_gamma__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__shape, SEXP c_arg__rate, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_gamma__ffi(self__, c_arg__name, c_arg__shape, c_arg__rate, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_hsgp_normal__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__hsgp_name, SEXP c_arg__sigma, SEXP c_arg__y, SEXP c_arg__intercept) {
    SEXP res = savvy_BayesModelHandle_observe_hsgp_normal__ffi(self__, c_arg__name, c_arg__hsgp_name, c_arg__sigma, c_arg__y, c_arg__intercept);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_linear_bernoulli_logit__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__beta, SEXP c_arg__y, SEXP c_arg__intercept) {
    SEXP res = savvy_BayesModelHandle_observe_linear_bernoulli_logit__ffi(self__, c_arg__name, c_arg__x, c_arg__beta, c_arg__y, c_arg__intercept);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_linear_normal__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__beta, SEXP c_arg__sigma, SEXP c_arg__y, SEXP c_arg__intercept) {
    SEXP res = savvy_BayesModelHandle_observe_linear_normal__ffi(self__, c_arg__name, c_arg__x, c_arg__beta, c_arg__sigma, c_arg__y, c_arg__intercept);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_linear_poisson_log__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__x, SEXP c_arg__beta, SEXP c_arg__y, SEXP c_arg__intercept) {
    SEXP res = savvy_BayesModelHandle_observe_linear_poisson_log__ffi(self__, c_arg__name, c_arg__x, c_arg__beta, c_arg__y, c_arg__intercept);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_multinomial__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__probs, SEXP c_arg__counts) {
    SEXP res = savvy_BayesModelHandle_observe_multinomial__ffi(self__, c_arg__name, c_arg__probs, c_arg__counts);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_normal__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_normal__ffi(self__, c_arg__name, c_arg__mu, c_arg__sigma, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_normal_known_sd__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_normal_known_sd__ffi(self__, c_arg__name, c_arg__mu, c_arg__sigma, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_normal_vec__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_normal_vec__ffi(self__, c_arg__name, c_arg__mu, c_arg__sigma, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_normal_vec_sd__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__mu, SEXP c_arg__sigma, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_normal_vec_sd__ffi(self__, c_arg__name, c_arg__mu, c_arg__sigma, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_poisson__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__rate, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_poisson__ffi(self__, c_arg__name, c_arg__rate, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_poisson_log__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__log_rate, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_poisson_log__ffi(self__, c_arg__name, c_arg__log_rate, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_observe_student_t__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale, SEXP c_arg__y) {
    SEXP res = savvy_BayesModelHandle_observe_student_t__ffi(self__, c_arg__name, c_arg__df, c_arg__loc, c_arg__scale, c_arg__y);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_ordered_normal__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__mu, SEXP c_arg__sigma) {
    SEXP res = savvy_BayesModelHandle_ordered_normal__ffi(self__, c_arg__name, c_arg__dim, c_arg__mu, c_arg__sigma);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_param_names__impl(SEXP self__) {
    SEXP res = savvy_BayesModelHandle_param_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sample_hmc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__n_leapfrog, SEXP c_arg__target_accept, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank) {
    SEXP res = savvy_BayesModelHandle_sample_hmc__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__n_leapfrog, c_arg__target_accept, c_arg__mass_matrix, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sample_mclmc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_eevpd, SEXP c_arg__max_eevpd, SEXP c_arg__adapt_mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__init_step_size, SEXP c_arg__init_l, SEXP c_arg__init) {
    SEXP res = savvy_BayesModelHandle_sample_mclmc__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_eevpd, c_arg__max_eevpd, c_arg__adapt_mass_matrix, c_arg__init_radius, c_arg__compute_log_lik, c_arg__seed, c_arg__init_step_size, c_arg__init_l, c_arg__init);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sample_metropolis__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_scale, SEXP c_arg__target_accept, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesModelHandle_sample_metropolis__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__initial_scale, c_arg__target_accept, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sample_nuts__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__mass_matrix, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank) {
    SEXP res = savvy_BayesModelHandle_sample_nuts__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__mass_matrix, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sample_slice__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__initial_width, SEXP c_arg__max_stepping_out, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesModelHandle_sample_slice__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__initial_width, c_arg__max_stepping_out, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sample_smc__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__ess_threshold, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__kernel, SEXP c_arg__compute_log_lik, SEXP c_arg__seed) {
    SEXP res = savvy_BayesModelHandle_sample_smc__ffi(self__, c_arg__n_chains, c_arg__n_particles, c_arg__ess_threshold, c_arg__n_rejuvenation_steps, c_arg__kernel, c_arg__compute_log_lik, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sample_walnuts__impl(SEXP self__, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__max_halving_level, SEXP c_arg__micro_energy_tol, SEXP c_arg__max_stop_prob, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init) {
    SEXP res = savvy_BayesModelHandle_sample_walnuts__ffi(self__, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__max_delta_h, c_arg__max_halving_level, c_arg__micro_energy_tol, c_arg__max_stop_prob, c_arg__mass_matrix, c_arg__init_radius, c_arg__compute_log_lik, c_arg__seed, c_arg__max_rank, c_arg__init_step_size, c_arg__init);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_student_t__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale) {
    SEXP res = savvy_BayesModelHandle_student_t__ffi(self__, c_arg__name, c_arg__df, c_arg__loc, c_arg__scale);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_student_t_vec__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__dim, SEXP c_arg__df, SEXP c_arg__loc, SEXP c_arg__scale) {
    SEXP res = savvy_BayesModelHandle_student_t_vec__ffi(self__, c_arg__name, c_arg__dim, c_arg__df, c_arg__loc, c_arg__scale);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_sum__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__vars) {
    SEXP res = savvy_BayesModelHandle_sum__ffi(self__, c_arg__name, c_arg__vars);
    return handle_result(res);
}

SEXP savvy_BayesModelHandle_uniform__impl(SEXP self__, SEXP c_arg__name, SEXP c_arg__low, SEXP c_arg__high) {
    SEXP res = savvy_BayesModelHandle_uniform__ffi(self__, c_arg__name, c_arg__low, c_arg__high);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_cdf__impl(SEXP self__, SEXP c_arg__u, SEXP c_arg__v) {
    SEXP res = savvy_BivariateCopulaHandle_cdf__ffi(self__, c_arg__u, c_arg__v);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_BivariateCopulaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_fit__impl(SEXP c_arg__u, SEXP c_arg__v, SEXP c_arg__family, SEXP c_arg__method) {
    SEXP res = savvy_BivariateCopulaHandle_fit__ffi(c_arg__u, c_arg__v, c_arg__family, c_arg__method);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_h_func__impl(SEXP self__, SEXP c_arg__u, SEXP c_arg__v) {
    SEXP res = savvy_BivariateCopulaHandle_h_func__ffi(self__, c_arg__u, c_arg__v);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_h_inv__impl(SEXP self__, SEXP c_arg__p, SEXP c_arg__v) {
    SEXP res = savvy_BivariateCopulaHandle_h_inv__ffi(self__, c_arg__p, c_arg__v);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_log_pdf__impl(SEXP self__, SEXP c_arg__u, SEXP c_arg__v) {
    SEXP res = savvy_BivariateCopulaHandle_log_pdf__ffi(self__, c_arg__u, c_arg__v);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_new_copula__impl(SEXP c_arg__family, SEXP c_arg__theta, SEXP c_arg__rho, SEXP c_arg__df) {
    SEXP res = savvy_BivariateCopulaHandle_new_copula__ffi(c_arg__family, c_arg__theta, c_arg__rho, c_arg__df);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_pdf__impl(SEXP self__, SEXP c_arg__u, SEXP c_arg__v) {
    SEXP res = savvy_BivariateCopulaHandle_pdf__ffi(self__, c_arg__u, c_arg__v);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_sample__impl(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_BivariateCopulaHandle_sample__ffi(self__, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_BivariateCopulaHandle_total_log_likelihood__impl(SEXP self__, SEXP c_arg__u, SEXP c_arg__v) {
    SEXP res = savvy_BivariateCopulaHandle_total_log_likelihood__ffi(self__, c_arg__u, c_arg__v);
    return handle_result(res);
}

SEXP savvy_CaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_CaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CaHandle_fit__impl(SEXP c_arg__table, SEXP c_arg__n_components) {
    SEXP res = savvy_CaHandle_fit__ffi(c_arg__table, c_arg__n_components);
    return handle_result(res);
}

SEXP savvy_CaHandle_project_supplementary_cols__impl(SEXP self__, SEXP c_arg__cols) {
    SEXP res = savvy_CaHandle_project_supplementary_cols__ffi(self__, c_arg__cols);
    return handle_result(res);
}

SEXP savvy_CaHandle_project_supplementary_rows__impl(SEXP self__, SEXP c_arg__rows) {
    SEXP res = savvy_CaHandle_project_supplementary_rows__ffi(self__, c_arg__rows);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_CausalFitHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_CausalFitHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_CausalFitHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_CausalFitHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_dml_multiplier_bootstrap__impl(SEXP self__, SEXP c_arg__n_boot, SEXP c_arg__method, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_CausalFitHandle_dml_multiplier_bootstrap__ffi(self__, c_arg__n_boot, c_arg__method, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_dml_sensitivity__impl(SEXP self__, SEXP c_arg__cf_y, SEXP c_arg__cf_d, SEXP c_arg__rho, SEXP c_arg__level, SEXP c_arg__null_hypothesis, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_dml_sensitivity__ffi(self__, c_arg__cf_y, c_arg__cf_d, c_arg__rho, c_arg__level, c_arg__null_hypothesis, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_aipw__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__outcome, SEXP c_arg__propensity, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_CausalFitHandle_fit_aipw__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimand, c_arg__outcome, c_arg__propensity, c_arg__n_folds, c_arg__propensity_clip, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_did_cs__impl(SEXP c_arg__y, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__first_treat, SEXP c_arg__control_group, SEXP c_arg__method, SEXP c_arg__aggregation, SEXP c_arg__n_boot, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__covariates) {
    SEXP res = savvy_CausalFitHandle_fit_did_cs__ffi(c_arg__y, c_arg__unit_id, c_arg__time_id, c_arg__first_treat, c_arg__control_group, c_arg__method, c_arg__aggregation, c_arg__n_boot, c_arg__level, c_arg__seed, c_arg__covariates);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_did_twfe__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__unit_id, SEXP c_arg__time_id, SEXP c_arg__vcov, SEXP c_arg__x_cov, SEXP c_arg__cluster, SEXP c_arg__lags) {
    SEXP res = savvy_CausalFitHandle_fit_did_twfe__ffi(c_arg__y, c_arg__treat, c_arg__unit_id, c_arg__time_id, c_arg__vcov, c_arg__x_cov, c_arg__cluster, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_apo__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__treatment_levels, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__trimming_threshold, SEXP c_arg__normalize_ipw, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_fit_dml_apo__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__treatment_levels, c_arg__ml_g, c_arg__ml_m, c_arg__n_folds, c_arg__n_rep, c_arg__trimming_threshold, c_arg__normalize_ipw, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_apo_contrast__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__level_1, SEXP c_arg__level_0, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__trimming_threshold, SEXP c_arg__normalize_ipw, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_fit_dml_apo_contrast__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__level_1, c_arg__level_0, c_arg__ml_g, c_arg__ml_m, c_arg__n_folds, c_arg__n_rep, c_arg__trimming_threshold, c_arg__normalize_ipw, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_did__impl(SEXP c_arg__y0, SEXP c_arg__y1, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__in_sample_normalization, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_fit_dml_did__ffi(c_arg__y0, c_arg__y1, c_arg__d, c_arg__x, c_arg__ml_g, c_arg__ml_m, c_arg__in_sample_normalization, c_arg__n_folds, c_arg__n_rep, c_arg__propensity_clip, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_did_cs__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__t_post, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_fit_dml_did_cs__ffi(c_arg__y, c_arg__d, c_arg__t_post, c_arg__x, c_arg__ml_g, c_arg__ml_m, c_arg__n_folds, c_arg__n_rep, c_arg__propensity_clip, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_iivm__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__z, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__ml_r, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_fit_dml_iivm__ffi(c_arg__y, c_arg__d, c_arg__z, c_arg__x, c_arg__ml_g, c_arg__ml_m, c_arg__ml_r, c_arg__n_folds, c_arg__n_rep, c_arg__propensity_clip, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_irm__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_CausalFitHandle_fit_dml_irm__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__ml_g, c_arg__ml_m, c_arg__score, c_arg__n_folds, c_arg__n_rep, c_arg__propensity_clip, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_pliv__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__z, SEXP c_arg__x, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__ml_r, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_fit_dml_pliv__ffi(c_arg__y, c_arg__d, c_arg__z, c_arg__x, c_arg__ml_l, c_arg__ml_m, c_arg__ml_r, c_arg__n_folds, c_arg__n_rep, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_plr__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_CausalFitHandle_fit_dml_plr__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__ml_l, c_arg__ml_m, c_arg__score, c_arg__n_folds, c_arg__n_rep, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_dml_ssm__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__s_selected, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_pi, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__n_rep, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_CausalFitHandle_fit_dml_ssm__ffi(c_arg__y, c_arg__d, c_arg__s_selected, c_arg__x, c_arg__ml_g, c_arg__ml_pi, c_arg__ml_m, c_arg__n_folds, c_arg__n_rep, c_arg__propensity_clip, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_ipw__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__propensity, SEXP c_arg__stabilized, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_CausalFitHandle_fit_ipw__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimand, c_arg__propensity, c_arg__stabilized, c_arg__n_folds, c_arg__propensity_clip, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_iv_2sls__impl(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__estimator, SEXP c_arg__vcov, SEXP c_arg__level, SEXP c_arg__fuller_alpha, SEXP c_arg__x_exog, SEXP c_arg__fe_groups, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_CausalFitHandle_fit_iv_2sls__ffi(c_arg__y, c_arg__x_endog, c_arg__z_excl, c_arg__estimator, c_arg__vcov, c_arg__level, c_arg__fuller_alpha, c_arg__x_exog, c_arg__fe_groups, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_psm__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__metric, SEXP c_arg__n_neighbors, SEXP c_arg__bias_adjustment, SEXP c_arg__level, SEXP c_arg__caliper, SEXP c_arg__propensity_scores) {
    SEXP res = savvy_CausalFitHandle_fit_psm__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimand, c_arg__metric, c_arg__n_neighbors, c_arg__bias_adjustment, c_arg__level, c_arg__caliper, c_arg__propensity_scores);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_rd_sharp__impl(SEXP c_arg__y, SEXP c_arg__running_var, SEXP c_arg__cutoff, SEXP c_arg__kernel, SEXP c_arg__poly_order, SEXP c_arg__level, SEXP c_arg__bandwidth) {
    SEXP res = savvy_CausalFitHandle_fit_rd_sharp__ffi(c_arg__y, c_arg__running_var, c_arg__cutoff, c_arg__kernel, c_arg__poly_order, c_arg__level, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_synth_control__impl(SEXP c_arg__y_panel, SEXP c_arg__treated_unit, SEXP c_arg__treat_time, SEXP c_arg__ridge, SEXP c_arg__run_placebo) {
    SEXP res = savvy_CausalFitHandle_fit_synth_control__ffi(c_arg__y_panel, c_arg__treated_unit, c_arg__treat_time, c_arg__ridge, c_arg__run_placebo);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_fit_tmle__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__estimand, SEXP c_arg__outcome, SEXP c_arg__propensity, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_CausalFitHandle_fit_tmle__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__estimand, c_arg__outcome, c_arg__propensity, c_arg__n_folds, c_arg__propensity_clip, c_arg__max_iter, c_arg__tol, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_CausalFitHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalFitHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_CausalFitHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalForestDmlHandle_details__impl(SEXP self__) {
    SEXP res = savvy_CausalForestDmlHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalForestDmlHandle_effect__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_CausalForestDmlHandle_effect__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_CausalForestDmlHandle_effect_interval__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__level) {
    SEXP res = savvy_CausalForestDmlHandle_effect_interval__ffi(self__, c_arg__x_new, c_arg__level);
    return handle_result(res);
}

SEXP savvy_CausalForestDmlHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__n_folds, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__honesty_fraction, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__alpha_imbalance, SEXP c_arg__num_groups, SEXP c_arg__seed, SEXP c_arg__w_controls, SEXP c_arg__mtry) {
    SEXP res = savvy_CausalForestDmlHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x_het, c_arg__model_y, c_arg__model_t, c_arg__n_folds, c_arg__n_trees, c_arg__sample_fraction, c_arg__honesty, c_arg__honesty_fraction, c_arg__min_node_size, c_arg__max_depth, c_arg__alpha_imbalance, c_arg__num_groups, c_arg__seed, c_arg__w_controls, c_arg__mtry);
    return handle_result(res);
}

SEXP savvy_CausalForestHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__w, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__mtry) {
    SEXP res = savvy_CausalForestHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__w, c_arg__n_trees, c_arg__sample_fraction, c_arg__honesty, c_arg__min_node_size, c_arg__max_depth, c_arg__seed, c_arg__mtry);
    return handle_result(res);
}

SEXP savvy_CausalForestHandle_info__impl(SEXP self__) {
    SEXP res = savvy_CausalForestHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalForestHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_CausalForestHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_CausalForestHandle_predict_with_se__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__level) {
    SEXP res = savvy_CausalForestHandle_predict_with_se__ffi(self__, c_arg__x, c_arg__level);
    return handle_result(res);
}

SEXP savvy_CausalForestHandle_variable_importances__impl(SEXP self__) {
    SEXP res = savvy_CausalForestHandle_variable_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_directed_adjacency__impl(SEXP self__) {
    SEXP res = savvy_CausalGraphHandle_directed_adjacency__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_endpoint_matrix__impl(SEXP self__) {
    SEXP res = savvy_CausalGraphHandle_endpoint_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_find_backdoor_sets__impl(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome) {
    SEXP res = savvy_CausalGraphHandle_find_backdoor_sets__ffi(self__, c_arg__treatment, c_arg__outcome);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_find_frontdoor_sets__impl(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome) {
    SEXP res = savvy_CausalGraphHandle_find_frontdoor_sets__ffi(self__, c_arg__treatment, c_arg__outcome);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_find_ivs__impl(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome, SEXP c_arg__conditioning) {
    SEXP res = savvy_CausalGraphHandle_find_ivs__ffi(self__, c_arg__treatment, c_arg__outcome, c_arg__conditioning);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_from_edges__impl(SEXP c_arg__dir_from, SEXP c_arg__dir_to, SEXP c_arg__bi_u, SEXP c_arg__bi_v, SEXP c_arg__dot) {
    SEXP res = savvy_CausalGraphHandle_from_edges__ffi(c_arg__dir_from, c_arg__dir_to, c_arg__bi_u, c_arg__bi_v, c_arg__dot);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_identify__impl(SEXP self__, SEXP c_arg__treatment, SEXP c_arg__outcome) {
    SEXP res = savvy_CausalGraphHandle_identify__ffi(self__, c_arg__treatment, c_arg__outcome);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_is_d_separated__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__z) {
    SEXP res = savvy_CausalGraphHandle_is_d_separated__ffi(self__, c_arg__x, c_arg__y, c_arg__z);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_nodes__impl(SEXP self__) {
    SEXP res = savvy_CausalGraphHandle_nodes__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CausalGraphHandle_topological_order__impl(SEXP self__) {
    SEXP res = savvy_CausalGraphHandle_topological_order__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CcaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_CcaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CcaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__reg_x, SEXP c_arg__reg_y, SEXP c_arg__n_components) {
    SEXP res = savvy_CcaHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__reg_x, c_arg__reg_y, c_arg__n_components);
    return handle_result(res);
}

SEXP savvy_CompositionalPredHandle_details__impl(SEXP self__) {
    SEXP res = savvy_CompositionalPredHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CompositionalPredHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x_comp, SEXP c_arg__basis, SEXP c_arg__sbp) {
    SEXP res = savvy_CompositionalPredHandle_fit__ffi(c_arg__y, c_arg__x_comp, c_arg__basis, c_arg__sbp);
    return handle_result(res);
}

SEXP savvy_CompositionalPredHandle_predict__impl(SEXP self__, SEXP c_arg__x_comp_new) {
    SEXP res = savvy_CompositionalPredHandle_predict__ffi(self__, c_arg__x_comp_new);
    return handle_result(res);
}

SEXP savvy_CompositionalRegHandle_details__impl(SEXP self__) {
    SEXP res = savvy_CompositionalRegHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CompositionalRegHandle_fit__impl(SEXP c_arg__y_comp, SEXP c_arg__x, SEXP c_arg__basis, SEXP c_arg__kappa, SEXP c_arg__sbp) {
    SEXP res = savvy_CompositionalRegHandle_fit__ffi(c_arg__y_comp, c_arg__x, c_arg__basis, c_arg__kappa, c_arg__sbp);
    return handle_result(res);
}

SEXP savvy_CompositionalRegHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_CompositionalRegHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_CompoundIdataHandle_continuous__impl(SEXP self__) {
    SEXP res = savvy_CompoundIdataHandle_continuous__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CompoundIdataHandle_details__impl(SEXP self__) {
    SEXP res = savvy_CompoundIdataHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CompoundIdataHandle_discrete_param_chains__impl(SEXP self__, SEXP c_arg__name) {
    SEXP res = savvy_CompoundIdataHandle_discrete_param_chains__ffi(self__, c_arg__name);
    return handle_result(res);
}

SEXP savvy_CompoundIdataHandle_sample__impl(SEXP c_arg__continuous_dim, SEXP c_arg__discrete_domains, SEXP c_arg__logp_and_grad_continuous, SEXP c_arg__logp_discrete_conditional, SEXP c_arg__n_chains, SEXP c_arg__n_warmup, SEXP c_arg__n_draws, SEXP c_arg__target_accept, SEXP c_arg__max_treedepth, SEXP c_arg__max_delta_h, SEXP c_arg__mass_matrix, SEXP c_arg__init_radius, SEXP c_arg__discrete_kernel, SEXP c_arg__discrete_scan_order, SEXP c_arg__n_discrete_sweeps, SEXP c_arg__compute_log_lik, SEXP c_arg__seed, SEXP c_arg__continuous_param_names, SEXP c_arg__discrete_param_names, SEXP c_arg__max_rank, SEXP c_arg__init_step_size, SEXP c_arg__init_continuous, SEXP c_arg__init_discrete) {
    SEXP res = savvy_CompoundIdataHandle_sample__ffi(c_arg__continuous_dim, c_arg__discrete_domains, c_arg__logp_and_grad_continuous, c_arg__logp_discrete_conditional, c_arg__n_chains, c_arg__n_warmup, c_arg__n_draws, c_arg__target_accept, c_arg__max_treedepth, c_arg__max_delta_h, c_arg__mass_matrix, c_arg__init_radius, c_arg__discrete_kernel, c_arg__discrete_scan_order, c_arg__n_discrete_sweeps, c_arg__compute_log_lik, c_arg__seed, c_arg__continuous_param_names, c_arg__discrete_param_names, c_arg__max_rank, c_arg__init_step_size, c_arg__init_continuous, c_arg__init_discrete);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_cdf__impl(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__y, SEXP c_arg__tau) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_cdf__ffi(self__, c_arg__test_idx, c_arg__y, c_arg__tau);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_cdf_bounds__impl(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__y) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_cdf_bounds__ffi(self__, c_arg__test_idx, c_arg__y);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_cdf_randomized__impl(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__y, SEXP c_arg__seed) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_cdf_randomized__ffi(self__, c_arg__test_idx, c_arg__y, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_fit__impl(SEXP c_arg__cal_y, SEXP c_arg__cal_pred, SEXP c_arg__test_pred, SEXP c_arg__cal_scales, SEXP c_arg__test_scales) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_fit__ffi(c_arg__cal_y, c_arg__cal_pred, c_arg__test_pred, c_arg__cal_scales, c_arg__test_scales);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_interval__impl(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__alpha) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_interval__ffi(self__, c_arg__test_idx, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_len__impl(SEXP self__) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_len__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_quantile__impl(SEXP self__, SEXP c_arg__test_idx, SEXP c_arg__p) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_quantile__ffi(self__, c_arg__test_idx, c_arg__p);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_sorted_residuals__impl(SEXP self__) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_sorted_residuals__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_test_preds__impl(SEXP self__) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_test_preds__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ConformalPredictiveSystemHandle_test_scales__impl(SEXP self__) {
    SEXP res = savvy_ConformalPredictiveSystemHandle_test_scales__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_CoxPhHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_CoxPhHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_CoxPhHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_cox_zph__impl(SEXP self__, SEXP c_arg__transform) {
    SEXP res = savvy_CoxPhHandle_cox_zph__ffi(self__, c_arg__transform);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_CoxPhHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__time_col, SEXP c_arg__event_col, SEXP c_arg__ties, SEXP c_arg__robust, SEXP c_arg__penalizer, SEXP c_arg__l1_ratio, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster) {
    SEXP res = savvy_CoxPhHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__time_col, c_arg__event_col, c_arg__ties, c_arg__robust, c_arg__penalizer, c_arg__l1_ratio, c_arg__level, c_arg__missing, c_arg__strata, c_arg__weights, c_arg__weight_type, c_arg__cluster);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_fit_matrix__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__ties, SEXP c_arg__robust, SEXP c_arg__penalizer, SEXP c_arg__l1_ratio, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__col_names) {
    SEXP res = savvy_CoxPhHandle_fit_matrix__ffi(c_arg__x, c_arg__time, c_arg__event, c_arg__ties, c_arg__robust, c_arg__penalizer, c_arg__l1_ratio, c_arg__level, c_arg__missing, c_arg__strata, c_arg__weights, c_arg__weight_type, c_arg__cluster, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_predict_df__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__pred_type, SEXP c_arg__times) {
    SEXP res = savvy_CoxPhHandle_predict_df__ffi(self__, c_arg__data, c_arg__pred_type, c_arg__times);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_predict_matrix__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__pred_type, SEXP c_arg__times) {
    SEXP res = savvy_CoxPhHandle_predict_matrix__ffi(self__, c_arg__x_new, c_arg__pred_type, c_arg__times);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_residuals__impl(SEXP self__, SEXP c_arg__res_type) {
    SEXP res = savvy_CoxPhHandle_residuals__ffi(self__, c_arg__res_type);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_CoxPhHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CoxPhHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_CoxPhHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CoxnetHandle_coefficients_at__impl(SEXP self__, SEXP c_arg__idx) {
    SEXP res = savvy_CoxnetHandle_coefficients_at__ffi(self__, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_CoxnetHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__l1_ratio, SEXP c_arg__n_lambdas, SEXP c_arg__ties, SEXP c_arg__standardize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambda_min_ratio, SEXP c_arg__lambdas, SEXP c_arg__penalty_factor, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_CoxnetHandle_fit__ffi(c_arg__x, c_arg__time, c_arg__event, c_arg__l1_ratio, c_arg__n_lambdas, c_arg__ties, c_arg__standardize, c_arg__max_iter, c_arg__tol, c_arg__lambda_min_ratio, c_arg__lambdas, c_arg__penalty_factor, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_CoxnetHandle_info__impl(SEXP self__) {
    SEXP res = savvy_CoxnetHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CoxnetHandle_predict_risk_at__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx) {
    SEXP res = savvy_CoxnetHandle_predict_risk_at__ffi(self__, c_arg__x_new, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_CoxnetHandle_predict_survival_at__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx, SEXP c_arg__times) {
    SEXP res = savvy_CoxnetHandle_predict_survival_at__ffi(self__, c_arg__x_new, c_arg__idx, c_arg__times);
    return handle_result(res);
}

SEXP savvy_CvCoxnetHandle_coefficients_at__impl(SEXP self__, SEXP c_arg__idx) {
    SEXP res = savvy_CvCoxnetHandle_coefficients_at__ffi(self__, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_CvCoxnetHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__l1_ratio, SEXP c_arg__n_lambdas, SEXP c_arg__ties, SEXP c_arg__standardize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambda_min_ratio, SEXP c_arg__lambdas, SEXP c_arg__penalty_factor, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_CvCoxnetHandle_fit__ffi(c_arg__x, c_arg__time, c_arg__event, c_arg__n_folds, c_arg__seed, c_arg__l1_ratio, c_arg__n_lambdas, c_arg__ties, c_arg__standardize, c_arg__max_iter, c_arg__tol, c_arg__lambda_min_ratio, c_arg__lambdas, c_arg__penalty_factor, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_CvCoxnetHandle_info__impl(SEXP self__) {
    SEXP res = savvy_CvCoxnetHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_CvCoxnetHandle_predict_risk_at__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx) {
    SEXP res = savvy_CvCoxnetHandle_predict_risk_at__ffi(self__, c_arg__x_new, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_CvCoxnetHandle_predict_survival_at__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__idx, SEXP c_arg__times) {
    SEXP res = savvy_CvCoxnetHandle_predict_survival_at__ffi(self__, c_arg__x_new, c_arg__idx, c_arg__times);
    return handle_result(res);
}

SEXP savvy_DecisionTreeClfHandle_feature_importances__impl(SEXP self__) {
    SEXP res = savvy_DecisionTreeClfHandle_feature_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DecisionTreeClfHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_depth, SEXP c_arg__min_samples_split, SEXP c_arg__min_samples_leaf, SEXP c_arg__criterion, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights) {
    SEXP res = savvy_DecisionTreeClfHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__max_depth, c_arg__min_samples_split, c_arg__min_samples_leaf, c_arg__criterion, c_arg__seed, c_arg__max_features, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_DecisionTreeClfHandle_info__impl(SEXP self__) {
    SEXP res = savvy_DecisionTreeClfHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DecisionTreeClfHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_DecisionTreeClfHandle_predict_proba__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_DecisionTreeRegHandle_feature_importances__impl(SEXP self__) {
    SEXP res = savvy_DecisionTreeRegHandle_feature_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DecisionTreeRegHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__max_depth, SEXP c_arg__min_samples_split, SEXP c_arg__min_samples_leaf, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights) {
    SEXP res = savvy_DecisionTreeRegHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__max_depth, c_arg__min_samples_split, c_arg__min_samples_leaf, c_arg__seed, c_arg__max_features, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_DecisionTreeRegHandle_info__impl(SEXP self__) {
    SEXP res = savvy_DecisionTreeRegHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DecisionTreeRegHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_DecisionTreeRegHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_DfmMqHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__n_factors, SEXP c_arg__factor_order, SEXP c_arg__n_quarterly, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_monthly) {
    SEXP res = savvy_DfmMqHandle_fit__ffi(c_arg__y, c_arg__n_factors, c_arg__factor_order, c_arg__n_quarterly, c_arg__max_iter, c_arg__tol, c_arg__n_monthly);
    return handle_result(res);
}

SEXP savvy_DfmMqHandle_forecast__impl(SEXP self__, SEXP c_arg__steps) {
    SEXP res = savvy_DfmMqHandle_forecast__ffi(self__, c_arg__steps);
    return handle_result(res);
}

SEXP savvy_DfmMqHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_DfmMqHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_details__impl(SEXP self__) {
    SEXP res = savvy_DiscoveryResultHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_fit_dagma__impl(SEXP c_arg__x, SEXP c_arg__lambda1, SEXP c_arg__w_threshold, SEXP c_arg__max_iter_per_stage, SEXP c_arg__standardize_inputs, SEXP c_arg__node_names, SEXP c_arg__s_schedule, SEXP c_arg__mu_schedule) {
    SEXP res = savvy_DiscoveryResultHandle_fit_dagma__ffi(c_arg__x, c_arg__lambda1, c_arg__w_threshold, c_arg__max_iter_per_stage, c_arg__standardize_inputs, c_arg__node_names, c_arg__s_schedule, c_arg__mu_schedule);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_fit_direct_lingam__impl(SEXP c_arg__x, SEXP c_arg__weight_threshold, SEXP c_arg__n_lambdas, SEXP c_arg__standardize_inputs, SEXP c_arg__node_names) {
    SEXP res = savvy_DiscoveryResultHandle_fit_direct_lingam__ffi(c_arg__x, c_arg__weight_threshold, c_arg__n_lambdas, c_arg__standardize_inputs, c_arg__node_names);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_fit_fci__impl(SEXP c_arg__x, SEXP c_arg__ci_test_name, SEXP c_arg__alpha, SEXP c_arg__standardize_inputs, SEXP c_arg__num_f, SEXP c_arg__seed, SEXP c_arg__node_names, SEXP c_arg__max_cond_set, SEXP c_arg__gamma) {
    SEXP res = savvy_DiscoveryResultHandle_fit_fci__ffi(c_arg__x, c_arg__ci_test_name, c_arg__alpha, c_arg__standardize_inputs, c_arg__num_f, c_arg__seed, c_arg__node_names, c_arg__max_cond_set, c_arg__gamma);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_fit_ges__impl(SEXP c_arg__x, SEXP c_arg__score, SEXP c_arg__penalty_discount, SEXP c_arg__ess, SEXP c_arg__standardize_inputs, SEXP c_arg__node_names, SEXP c_arg__max_parents) {
    SEXP res = savvy_DiscoveryResultHandle_fit_ges__ffi(c_arg__x, c_arg__score, c_arg__penalty_discount, c_arg__ess, c_arg__standardize_inputs, c_arg__node_names, c_arg__max_parents);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_fit_pc__impl(SEXP c_arg__x, SEXP c_arg__ci_test_name, SEXP c_arg__alpha, SEXP c_arg__standardize_inputs, SEXP c_arg__num_f, SEXP c_arg__seed, SEXP c_arg__node_names, SEXP c_arg__max_cond_set, SEXP c_arg__gamma) {
    SEXP res = savvy_DiscoveryResultHandle_fit_pc__ffi(c_arg__x, c_arg__ci_test_name, c_arg__alpha, c_arg__standardize_inputs, c_arg__num_f, c_arg__seed, c_arg__node_names, c_arg__max_cond_set, c_arg__gamma);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_DiscoveryResultHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DiscoveryResultHandle_to_causal_graph__impl(SEXP self__) {
    SEXP res = savvy_DiscoveryResultHandle_to_causal_graph__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_causal_contrast__impl(SEXP self__, SEXP c_arg__ref_level) {
    SEXP res = savvy_DmlAposHandle_causal_contrast__ffi(self__, c_arg__ref_level);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_DmlAposHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DmlAposHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DmlAposHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_DmlAposHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__levels, SEXP c_arg__trim_threshold, SEXP c_arg__clusters) {
    SEXP res = savvy_DmlAposHandle_fit__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__ml_g, c_arg__ml_m, c_arg__n_folds, c_arg__clip, c_arg__normalize_ipw, c_arg__calibration, c_arg__calibration_cv, c_arg__trim, c_arg__level, c_arg__seed, c_arg__levels, c_arg__trim_threshold, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_levels__impl(SEXP self__) {
    SEXP res = savvy_DmlAposHandle_levels__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_DmlAposHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlAposHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_DmlAposHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_aggregate_calendar__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_aggregate_calendar__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_aggregate_event_study__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_aggregate_event_study__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_aggregate_group__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_aggregate_group__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_cells__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_cells__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DmlDidMultiHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DmlDidMultiHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__time_periods, SEXP c_arg__cohorts, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__control_group, SEXP c_arg__pre_period_mode, SEXP c_arg__score, SEXP c_arg__anticipation, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold) {
    SEXP res = savvy_DmlDidMultiHandle_fit__ffi(c_arg__y, c_arg__time_periods, c_arg__cohorts, c_arg__x, c_arg__ml_g, c_arg__ml_m, c_arg__control_group, c_arg__pre_period_mode, c_arg__score, c_arg__anticipation, c_arg__n_folds, c_arg__clip, c_arg__normalize_ipw, c_arg__calibration, c_arg__calibration_cv, c_arg__trim, c_arg__level, c_arg__seed, c_arg__trim_threshold);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlDidMultiHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_DmlDidMultiHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_DmlExtHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DmlExtHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DmlExtHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_DmlExtHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_fit_dml_cvar__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__quantile, SEXP c_arg__treatment_level, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__clusters) {
    SEXP res = savvy_DmlExtHandle_fit_dml_cvar__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__quantile, c_arg__treatment_level, c_arg__ml_g, c_arg__ml_m, c_arg__n_folds, c_arg__clip, c_arg__normalize_ipw, c_arg__calibration, c_arg__calibration_cv, c_arg__trim, c_arg__level, c_arg__seed, c_arg__trim_threshold, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_fit_dml_lplr__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_m_prob, SEXP c_arg__ml_a, SEXP c_arg__ml_t, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__n_folds_inner, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__clusters) {
    SEXP res = savvy_DmlExtHandle_fit_dml_lplr__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__ml_m_prob, c_arg__ml_a, c_arg__ml_t, c_arg__ml_m, c_arg__score, c_arg__n_folds, c_arg__n_folds_inner, c_arg__level, c_arg__seed, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_fit_dml_lpq__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__z, SEXP c_arg__x, SEXP c_arg__quantile, SEXP c_arg__treatment_level, SEXP c_arg__ml_g, SEXP c_arg__ml_m_z, SEXP c_arg__ml_m_d, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__clusters) {
    SEXP res = savvy_DmlExtHandle_fit_dml_lpq__ffi(c_arg__y, c_arg__d, c_arg__z, c_arg__x, c_arg__quantile, c_arg__treatment_level, c_arg__ml_g, c_arg__ml_m_z, c_arg__ml_m_d, c_arg__n_folds, c_arg__clip, c_arg__normalize_ipw, c_arg__calibration, c_arg__calibration_cv, c_arg__trim, c_arg__level, c_arg__seed, c_arg__trim_threshold, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_fit_dml_plpr__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__unit_ids, SEXP c_arg__time_ids, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__transform, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_DmlExtHandle_fit_dml_plpr__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__unit_ids, c_arg__time_ids, c_arg__ml_l, c_arg__ml_m, c_arg__transform, c_arg__score, c_arg__n_folds, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_fit_dml_pq__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__quantile, SEXP c_arg__treatment_level, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__trim_threshold, SEXP c_arg__clusters) {
    SEXP res = savvy_DmlExtHandle_fit_dml_pq__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__quantile, c_arg__treatment_level, c_arg__ml_g, c_arg__ml_m, c_arg__n_folds, c_arg__clip, c_arg__normalize_ipw, c_arg__calibration, c_arg__calibration_cv, c_arg__trim, c_arg__level, c_arg__seed, c_arg__trim_threshold, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_fit_dml_qte__impl(SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__quantiles, SEXP c_arg__method, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__ml_m_d, SEXP c_arg__n_folds, SEXP c_arg__clip, SEXP c_arg__normalize_ipw, SEXP c_arg__calibration, SEXP c_arg__calibration_cv, SEXP c_arg__trim, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__z, SEXP c_arg__trim_threshold, SEXP c_arg__clusters) {
    SEXP res = savvy_DmlExtHandle_fit_dml_qte__ffi(c_arg__y, c_arg__d, c_arg__x, c_arg__quantiles, c_arg__method, c_arg__ml_g, c_arg__ml_m, c_arg__ml_m_d, c_arg__n_folds, c_arg__clip, c_arg__normalize_ipw, c_arg__calibration, c_arg__calibration_cv, c_arg__trim, c_arg__level, c_arg__seed, c_arg__z, c_arg__trim_threshold, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_DmlExtHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DmlExtHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_DmlExtHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DrLearnerHandle_details__impl(SEXP self__) {
    SEXP res = savvy_DrLearnerHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DrLearnerHandle_effect__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_DrLearnerHandle_effect__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_DrLearnerHandle_effect_interval__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__level) {
    SEXP res = savvy_DrLearnerHandle_effect_interval__ffi(self__, c_arg__x_new, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DrLearnerHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__final_model, SEXP c_arg__n_folds, SEXP c_arg__propensity_clip, SEXP c_arg__fit_intercept, SEXP c_arg__vcov, SEXP c_arg__n_trees, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_controls) {
    SEXP res = savvy_DrLearnerHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x_het, c_arg__model_y, c_arg__model_t, c_arg__final_model, c_arg__n_folds, c_arg__propensity_clip, c_arg__fit_intercept, c_arg__vcov, c_arg__n_trees, c_arg__min_node_size, c_arg__max_depth, c_arg__level, c_arg__seed, c_arg__w_controls);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_DynamicDmlHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DynamicDmlHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_DynamicDmlHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_DynamicDmlHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_fit__impl(SEXP c_arg__y_final, SEXP c_arg__t_seq, SEXP c_arg__x_seq, SEXP c_arg__ml_y, SEXP c_arg__ml_t, SEXP c_arg__fit_intercept, SEXP c_arg__n_folds, SEXP c_arg__level, SEXP c_arg__seed) {
    SEXP res = savvy_DynamicDmlHandle_fit__ffi(c_arg__y_final, c_arg__t_seq, c_arg__x_seq, c_arg__ml_y, c_arg__ml_t, c_arg__fit_intercept, c_arg__n_folds, c_arg__level, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_meta__impl(SEXP self__) {
    SEXP res = savvy_DynamicDmlHandle_meta__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_period_effect__impl(SEXP self__, SEXP c_arg__period, SEXP c_arg__x0) {
    SEXP res = savvy_DynamicDmlHandle_period_effect__ffi(self__, c_arg__period, c_arg__x0);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_DynamicDmlHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_DynamicDmlHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_DynamicDmlHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ElasticNetLearnerHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_ElasticNetLearnerHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ElasticNetLearnerHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__use_1se, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights) {
    SEXP res = savvy_ElasticNetLearnerHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__alpha, c_arg__n_folds, c_arg__use_1se, c_arg__fit_intercept, c_arg__max_iter, c_arg__tol, c_arg__seed, c_arg__lambda, c_arg__lambdas, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_ElasticNetLearnerHandle_info__impl(SEXP self__) {
    SEXP res = savvy_ElasticNetLearnerHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ElasticNetLearnerHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_ElasticNetLearnerHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_ExactGpHandle_details__impl(SEXP self__) {
    SEXP res = savvy_ExactGpHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ExactGpHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__fit_mean, SEXP c_arg__jitter, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__log_param_bounds) {
    SEXP res = savvy_ExactGpHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__kernel, c_arg__noise_variance, c_arg__optimize_hyperparams, c_arg__optimize_noise, c_arg__fit_mean, c_arg__jitter, c_arg__max_iter, c_arg__grad_tol, c_arg__log_param_bounds);
    return handle_result(res);
}

SEXP savvy_ExactGpHandle_kernel__impl(SEXP self__) {
    SEXP res = savvy_ExactGpHandle_kernel__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ExactGpHandle_predict__impl(SEXP self__, SEXP c_arg__x_star) {
    SEXP res = savvy_ExactGpHandle_predict__ffi(self__, c_arg__x_star);
    return handle_result(res);
}

SEXP savvy_ExactGpHandle_predict_cov__impl(SEXP self__, SEXP c_arg__x_star) {
    SEXP res = savvy_ExactGpHandle_predict_cov__ffi(self__, c_arg__x_star);
    return handle_result(res);
}

SEXP savvy_ExactGpHandle_summary__impl(SEXP self__) {
    SEXP res = savvy_ExactGpHandle_summary__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_FaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__n_factors, SEXP c_arg__method, SEXP c_arg__rotation, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_FaHandle_fit__ffi(c_arg__x, c_arg__n_factors, c_arg__method, c_arg__rotation, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_FaHandle_scores__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__method) {
    SEXP res = savvy_FaHandle_scores__ffi(self__, c_arg__x_new, c_arg__method);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_aliased__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_aliased__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FeGlmHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_coef_table_with_vcov__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeGlmHandle_coef_table_with_vcov__ffi(self__, c_arg__level, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FeGlmHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_confint_with_vcov__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeGlmHandle_confint_with_vcov__ffi(self__, c_arg__level, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_fe_fitted__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_fe_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeGlmHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__family, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__scale_method, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__link, c_arg__link_power, c_arg__offset, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_fit_matrix__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeGlmHandle_fit_matrix__ffi(c_arg__y, c_arg__x, c_arg__fe_groups, c_arg__family, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__scale_method, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__link, c_arg__link_power, c_arg__offset, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_fit_poisson_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeGlmHandle_fit_poisson_formula__ffi(c_arg__formula, c_arg__data, c_arg__scale_method, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__offset, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_fit_poisson_matrix__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeGlmHandle_fit_poisson_matrix__ffi(c_arg__y, c_arg__x, c_arg__fe_groups, c_arg__scale_method, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__offset, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_fitted__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_linear_predictors__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_linear_predictors__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_recompute_vcov__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeGlmHandle_recompute_vcov__ffi(self__, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_residuals__impl(SEXP self__, SEXP c_arg__rtype) {
    SEXP res = savvy_FeGlmHandle_residuals__ffi(self__, c_arg__rtype);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_FeGlmHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeGlmHandle_wald_test__impl(SEXP self__, SEXP c_arg__r_mat, SEXP c_arg__q_vec) {
    SEXP res = savvy_FeGlmHandle_wald_test__ffi(self__, c_arg__r_mat, c_arg__q_vec);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_aliased__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_aliased__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FeNegBinHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_coef_table_with_vcov__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeNegBinHandle_coef_table_with_vcov__ffi(self__, c_arg__level, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FeNegBinHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_confint_with_vcov__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeNegBinHandle_confint_with_vcov__ffi(self__, c_arg__level, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_fe_fitted__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_fe_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeNegBinHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__offset, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_fit_matrix__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__offset, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeNegBinHandle_fit_matrix__ffi(c_arg__y, c_arg__x, c_arg__fe_groups, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__offset, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_fitted__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_linear_predictors__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_linear_predictors__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_recompute_vcov__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeNegBinHandle_recompute_vcov__ffi(self__, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_residuals__impl(SEXP self__, SEXP c_arg__rtype) {
    SEXP res = savvy_FeNegBinHandle_residuals__ffi(self__, c_arg__rtype);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_FeNegBinHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeNegBinHandle_wald_test__impl(SEXP self__, SEXP c_arg__r_mat, SEXP c_arg__q_vec) {
    SEXP res = savvy_FeNegBinHandle_wald_test__ffi(self__, c_arg__r_mat, c_arg__q_vec);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FeolsHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_coef_table_with_vcov__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeolsHandle_coef_table_with_vcov__ffi(self__, c_arg__level, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FeolsHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_confint_with_vcov__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeolsHandle_confint_with_vcov__ffi(self__, c_arg__level, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeolsHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_fit_matrix__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FeolsHandle_fit_matrix__ffi(c_arg__y, c_arg__x, c_arg__fe_groups, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_recompute_vcov__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_FeolsHandle_recompute_vcov__ffi(self__, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_residuals__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_residuals__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_FineGrayHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FineGrayHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FineGrayHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_FineGrayHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event_type, SEXP c_arg__target_cause, SEXP c_arg__penalizer, SEXP c_arg__level, SEXP c_arg__col_names) {
    SEXP res = savvy_FineGrayHandle_fit__ffi(c_arg__x, c_arg__time, c_arg__event_type, c_arg__target_cause, c_arg__penalizer, c_arg__level, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_predict_cif__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__times) {
    SEXP res = savvy_FineGrayHandle_predict_cif__ffi(self__, c_arg__x_new, c_arg__times);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_FineGrayHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FineGrayHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_FineGrayHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_etable__impl(SEXP self__, SEXP c_arg__fmt) {
    SEXP res = savvy_FixestMultiHandle_etable__ffi(self__, c_arg__fmt);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_fit_feglm__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FixestMultiHandle_fit_feglm__ffi(c_arg__formula, c_arg__data, c_arg__family, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__scale_method, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__split, c_arg__fsplit, c_arg__link, c_arg__link_power, c_arg__offset, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_fit_fenegbin__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FixestMultiHandle_fit_fenegbin__ffi(c_arg__formula, c_arg__data, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__split, c_arg__fsplit, c_arg__offset, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_fit_feols__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FixestMultiHandle_fit_feols__ffi(c_arg__formula, c_arg__data, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__split, c_arg__fsplit, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_fit_fepois__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__scale_method, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__separation_check, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__split, SEXP c_arg__fsplit, SEXP c_arg__offset, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FixestMultiHandle_fit_fepois__ffi(c_arg__formula, c_arg__data, c_arg__scale_method, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__separation_check, c_arg__nested_fe_dof_adjust, c_arg__tol, c_arg__max_iter, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__split, c_arg__fsplit, c_arg__offset, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_get_feglm__impl(SEXP self__, SEXP c_arg__idx) {
    SEXP res = savvy_FixestMultiHandle_get_feglm__ffi(self__, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_get_fenegbin__impl(SEXP self__, SEXP c_arg__idx) {
    SEXP res = savvy_FixestMultiHandle_get_fenegbin__ffi(self__, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_get_feols__impl(SEXP self__, SEXP c_arg__idx) {
    SEXP res = savvy_FixestMultiHandle_get_feols__ffi(self__, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_kind__impl(SEXP self__) {
    SEXP res = savvy_FixestMultiHandle_kind__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_len__impl(SEXP self__) {
    SEXP res = savvy_FixestMultiHandle_len__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FixestMultiHandle_metadata__impl(SEXP self__) {
    SEXP res = savvy_FixestMultiHandle_metadata__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FlemingHarringtonHandle_cumhaz_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_FlemingHarringtonHandle_cumhaz_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_FlemingHarringtonHandle_fit__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_FlemingHarringtonHandle_fit__ffi(c_arg__time, c_arg__event, c_arg__level, c_arg__missing, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_FlemingHarringtonHandle_survival_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_FlemingHarringtonHandle_survival_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_FlemingHarringtonHandle_table__impl(SEXP self__) {
    SEXP res = savvy_FlemingHarringtonHandle_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FosrHandle_fit__impl(SEXP c_arg__y_curves, SEXP c_arg__x, SEXP c_arg__grid, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__pen_order, SEXP c_arg__fpca_variance_explained, SEXP c_arg__alpha, SEXP c_arg__n_sim_draws, SEXP c_arg__seed) {
    SEXP res = savvy_FosrHandle_fit__ffi(c_arg__y_curves, c_arg__x, c_arg__grid, c_arg__n_basis, c_arg__degree, c_arg__pen_order, c_arg__fpca_variance_explained, c_arg__alpha, c_arg__n_sim_draws, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_FosrHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_FosrHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_FosrHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_FosrHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FpcaHandle_fit__impl(SEXP c_arg__curves, SEXP c_arg__grid, SEXP c_arg__variance_explained, SEXP c_arg__smoothing_lambda, SEXP c_arg__quadrature, SEXP c_arg__n_components) {
    SEXP res = savvy_FpcaHandle_fit__ffi(c_arg__curves, c_arg__grid, c_arg__variance_explained, c_arg__smoothing_lambda, c_arg__quadrature, c_arg__n_components);
    return handle_result(res);
}

SEXP savvy_FpcaHandle_project__impl(SEXP self__, SEXP c_arg__curves) {
    SEXP res = savvy_FpcaHandle_project__ffi(self__, c_arg__curves);
    return handle_result(res);
}

SEXP savvy_FpcaHandle_reconstruct__impl(SEXP self__, SEXP c_arg__scores) {
    SEXP res = savvy_FpcaHandle_reconstruct__ffi(self__, c_arg__scores);
    return handle_result(res);
}

SEXP savvy_FpcaHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_FpcaHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FusedLassoHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda_1, SEXP c_arg__lambda_2, SEXP c_arg__fit_intercept, SEXP c_arg__solver, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__rho, SEXP c_arg__penalty_matrix) {
    SEXP res = savvy_FusedLassoHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__lambda_1, c_arg__lambda_2, c_arg__fit_intercept, c_arg__solver, c_arg__max_iter, c_arg__tol, c_arg__rho, c_arg__penalty_matrix);
    return handle_result(res);
}

SEXP savvy_FusedLassoHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_FusedLassoHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_FusedLassoHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_FusedLassoHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GamlssHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__param_list, SEXP c_arg__family, SEXP c_arg__algorithm, SEXP c_arg__max_outer_iter, SEXP c_arg__max_inner_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__weights) {
    SEXP res = savvy_GamlssHandle_fit__ffi(c_arg__y, c_arg__param_list, c_arg__family, c_arg__algorithm, c_arg__max_outer_iter, c_arg__max_inner_iter, c_arg__tol, c_arg__alpha, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_GamlssHandle_gaic__impl(SEXP self__, SEXP c_arg__penalty_k) {
    SEXP res = savvy_GamlssHandle_gaic__ffi(self__, c_arg__penalty_k);
    return handle_result(res);
}

SEXP savvy_GamlssHandle_predict_params__impl(SEXP self__, SEXP c_arg__designs_list) {
    SEXP res = savvy_GamlssHandle_predict_params__ffi(self__, c_arg__designs_list);
    return handle_result(res);
}

SEXP savvy_GamlssHandle_rq_residuals__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__seed) {
    SEXP res = savvy_GamlssHandle_rq_residuals__ffi(self__, c_arg__y, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_GamlssHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_GamlssHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GaussianCopulaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_GaussianCopulaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GaussianCopulaHandle_fit__impl(SEXP c_arg__u) {
    SEXP res = savvy_GaussianCopulaHandle_fit__ffi(c_arg__u);
    return handle_result(res);
}

SEXP savvy_GaussianCopulaHandle_log_pdf__impl(SEXP self__, SEXP c_arg__u) {
    SEXP res = savvy_GaussianCopulaHandle_log_pdf__ffi(self__, c_arg__u);
    return handle_result(res);
}

SEXP savvy_GaussianCopulaHandle_new_copula__impl(SEXP c_arg__corr) {
    SEXP res = savvy_GaussianCopulaHandle_new_copula__ffi(c_arg__corr);
    return handle_result(res);
}

SEXP savvy_GaussianCopulaHandle_sample__impl(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_GaussianCopulaHandle_sample__ffi(self__, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_GaussianCopulaHandle_total_log_likelihood__impl(SEXP self__, SEXP c_arg__u) {
    SEXP res = savvy_GaussianCopulaHandle_total_log_likelihood__ffi(self__, c_arg__u);
    return handle_result(res);
}

SEXP savvy_GevFitHandle_details__impl(SEXP self__) {
    SEXP res = savvy_GevFitHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GevFitHandle_fit__impl(SEXP c_arg__block_maxima, SEXP c_arg__method) {
    SEXP res = savvy_GevFitHandle_fit__ffi(c_arg__block_maxima, c_arg__method);
    return handle_result(res);
}

SEXP savvy_GevFitHandle_profile_return_level_ci__impl(SEXP self__, SEXP c_arg__block_maxima, SEXP c_arg__return_period, SEXP c_arg__level) {
    SEXP res = savvy_GevFitHandle_profile_return_level_ci__ffi(self__, c_arg__block_maxima, c_arg__return_period, c_arg__level);
    return handle_result(res);
}

SEXP savvy_GevFitHandle_return_level__impl(SEXP self__, SEXP c_arg__return_period, SEXP c_arg__level) {
    SEXP res = savvy_GevFitHandle_return_level__ffi(self__, c_arg__return_period, c_arg__level);
    return handle_result(res);
}

SEXP savvy_GlmHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_GlmHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GlmHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_GlmHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_GlmHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_GlmHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GlmHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_GlmHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_GlmHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_GlmHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GlmHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_GlmHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__family, c_arg__vcov, c_arg__missing, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__scale_method, c_arg__link, c_arg__link_power, c_arg__small_sample_correction, c_arg__weights, c_arg__weight_type, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_GlmHandle_fit_matrix__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__scale_method, SEXP c_arg__col_names, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_GlmHandle_fit_matrix__ffi(c_arg__x, c_arg__y, c_arg__family, c_arg__vcov, c_arg__missing, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__scale_method, c_arg__col_names, c_arg__link, c_arg__link_power, c_arg__small_sample_correction, c_arg__weights, c_arg__weight_type, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_GlmHandle_fitted__impl(SEXP self__) {
    SEXP res = savvy_GlmHandle_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GlmHandle_linear_predictors__impl(SEXP self__) {
    SEXP res = savvy_GlmHandle_linear_predictors__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GlmHandle_predict_df__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__pred_type) {
    SEXP res = savvy_GlmHandle_predict_df__ffi(self__, c_arg__newdata, c_arg__pred_type);
    return handle_result(res);
}

SEXP savvy_GlmHandle_predict_matrix__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__pred_type) {
    SEXP res = savvy_GlmHandle_predict_matrix__ffi(self__, c_arg__x_new, c_arg__pred_type);
    return handle_result(res);
}

SEXP savvy_GlmHandle_residuals__impl(SEXP self__, SEXP c_arg__resid_type) {
    SEXP res = savvy_GlmHandle_residuals__ffi(self__, c_arg__resid_type);
    return handle_result(res);
}

SEXP savvy_GlmHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_GlmHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GlmHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_GlmHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GmmHandle_details__impl(SEXP self__) {
    SEXP res = savvy_GmmHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GmmHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__n_components, SEXP c_arg__cov_type, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__reg_covar, SEXP c_arg__n_init, SEXP c_arg__seed) {
    SEXP res = savvy_GmmHandle_fit__ffi(c_arg__x, c_arg__n_components, c_arg__cov_type, c_arg__max_iter, c_arg__tol, c_arg__reg_covar, c_arg__n_init, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_GmmHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_GmmHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_GmmHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_GmmHandle_predict_proba__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_GmmHandle_score_samples__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_GmmHandle_score_samples__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_add__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_GpKernelHandle_add__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_ard__impl(SEXP c_arg__base, SEXP c_arg__length_scales, SEXP c_arg__alpha) {
    SEXP res = savvy_GpKernelHandle_ard__ffi(c_arg__base, c_arg__length_scales, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_constant__impl(SEXP c_arg__c) {
    SEXP res = savvy_GpKernelHandle_constant__ffi(c_arg__c);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_cross_gram__impl(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2) {
    SEXP res = savvy_GpKernelHandle_cross_gram__ffi(self__, c_arg__x1, c_arg__x2);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_diag__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_GpKernelHandle_diag__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_eval__impl(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2) {
    SEXP res = savvy_GpKernelHandle_eval__ffi(self__, c_arg__x1, c_arg__x2);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_eval_diag_with_grads__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_GpKernelHandle_eval_diag_with_grads__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_eval_spatial_grad__impl(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2) {
    SEXP res = savvy_GpKernelHandle_eval_spatial_grad__ffi(self__, c_arg__x1, c_arg__x2);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_eval_with_grads__impl(SEXP self__, SEXP c_arg__x1, SEXP c_arg__x2) {
    SEXP res = savvy_GpKernelHandle_eval_with_grads__ffi(self__, c_arg__x1, c_arg__x2);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_gram__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_GpKernelHandle_gram__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_linear__impl(SEXP c_arg__sigma_0) {
    SEXP res = savvy_GpKernelHandle_linear__ffi(c_arg__sigma_0);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_matern12__impl(SEXP c_arg__length_scale) {
    SEXP res = savvy_GpKernelHandle_matern12__ffi(c_arg__length_scale);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_matern32__impl(SEXP c_arg__length_scale) {
    SEXP res = savvy_GpKernelHandle_matern32__ffi(c_arg__length_scale);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_matern52__impl(SEXP c_arg__length_scale) {
    SEXP res = savvy_GpKernelHandle_matern52__ffi(c_arg__length_scale);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_mul__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_GpKernelHandle_mul__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_n_params__impl(SEXP self__) {
    SEXP res = savvy_GpKernelHandle_n_params__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_pack_log_params__impl(SEXP self__) {
    SEXP res = savvy_GpKernelHandle_pack_log_params__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_param_names__impl(SEXP self__) {
    SEXP res = savvy_GpKernelHandle_param_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_periodic__impl(SEXP c_arg__length_scale, SEXP c_arg__period) {
    SEXP res = savvy_GpKernelHandle_periodic__ffi(c_arg__length_scale, c_arg__period);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_rational_quadratic__impl(SEXP c_arg__length_scale, SEXP c_arg__alpha) {
    SEXP res = savvy_GpKernelHandle_rational_quadratic__ffi(c_arg__length_scale, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_rbf__impl(SEXP c_arg__length_scale) {
    SEXP res = savvy_GpKernelHandle_rbf__ffi(c_arg__length_scale);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_scale__impl(SEXP self__, SEXP c_arg__variance) {
    SEXP res = savvy_GpKernelHandle_scale__ffi(self__, c_arg__variance);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_white_noise__impl(SEXP c_arg__variance) {
    SEXP res = savvy_GpKernelHandle_white_noise__ffi(c_arg__variance);
    return handle_result(res);
}

SEXP savvy_GpKernelHandle_with_log_params__impl(SEXP self__, SEXP c_arg__log_params) {
    SEXP res = savvy_GpKernelHandle_with_log_params__ffi(self__, c_arg__log_params);
    return handle_result(res);
}

SEXP savvy_GpdFitHandle_details__impl(SEXP self__) {
    SEXP res = savvy_GpdFitHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GpdFitHandle_fit__impl(SEXP c_arg__data, SEXP c_arg__threshold, SEXP c_arg__method) {
    SEXP res = savvy_GpdFitHandle_fit__ffi(c_arg__data, c_arg__threshold, c_arg__method);
    return handle_result(res);
}

SEXP savvy_GpdFitHandle_return_level__impl(SEXP self__, SEXP c_arg__m_periods, SEXP c_arg__level) {
    SEXP res = savvy_GpdFitHandle_return_level__ffi(self__, c_arg__m_periods, c_arg__level);
    return handle_result(res);
}

SEXP savvy_GrfIvForestHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__w, SEXP c_arg__z, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__mtry) {
    SEXP res = savvy_GrfIvForestHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__w, c_arg__z, c_arg__n_trees, c_arg__sample_fraction, c_arg__honesty, c_arg__min_node_size, c_arg__max_depth, c_arg__seed, c_arg__mtry);
    return handle_result(res);
}

SEXP savvy_GrfIvForestHandle_info__impl(SEXP self__) {
    SEXP res = savvy_GrfIvForestHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GrfIvForestHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_GrfIvForestHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_GrfIvForestHandle_predict_with_se__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__level) {
    SEXP res = savvy_GrfIvForestHandle_predict_with_se__ffi(self__, c_arg__x, c_arg__level);
    return handle_result(res);
}

SEXP savvy_GrfIvForestHandle_variable_importances__impl(SEXP self__) {
    SEXP res = savvy_GrfIvForestHandle_variable_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GrfQuantileForestHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__split_quantiles, SEXP c_arg__mtry) {
    SEXP res = savvy_GrfQuantileForestHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__n_trees, c_arg__sample_fraction, c_arg__honesty, c_arg__min_node_size, c_arg__max_depth, c_arg__seed, c_arg__split_quantiles, c_arg__mtry);
    return handle_result(res);
}

SEXP savvy_GrfQuantileForestHandle_info__impl(SEXP self__) {
    SEXP res = savvy_GrfQuantileForestHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GrfQuantileForestHandle_predict_quantiles__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__taus) {
    SEXP res = savvy_GrfQuantileForestHandle_predict_quantiles__ffi(self__, c_arg__x, c_arg__taus);
    return handle_result(res);
}

SEXP savvy_GrfQuantileForestHandle_variable_importances__impl(SEXP self__) {
    SEXP res = savvy_GrfQuantileForestHandle_variable_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GrfRegressionForestHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__min_node_size, SEXP c_arg__max_depth, SEXP c_arg__seed, SEXP c_arg__mtry) {
    SEXP res = savvy_GrfRegressionForestHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__n_trees, c_arg__sample_fraction, c_arg__honesty, c_arg__min_node_size, c_arg__max_depth, c_arg__seed, c_arg__mtry);
    return handle_result(res);
}

SEXP savvy_GrfRegressionForestHandle_info__impl(SEXP self__) {
    SEXP res = savvy_GrfRegressionForestHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GrfRegressionForestHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_GrfRegressionForestHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_GrfRegressionForestHandle_predict_with_se__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__level) {
    SEXP res = savvy_GrfRegressionForestHandle_predict_with_se__ffi(self__, c_arg__x, c_arg__level);
    return handle_result(res);
}

SEXP savvy_GrfRegressionForestHandle_variable_importances__impl(SEXP self__) {
    SEXP res = savvy_GrfRegressionForestHandle_variable_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_GroupLassoHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__lam, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__orthonormalize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__group_weights) {
    SEXP res = savvy_GroupLassoHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__lam, c_arg__loss, c_arg__fit_intercept, c_arg__orthonormalize, c_arg__max_iter, c_arg__tol, c_arg__group_weights);
    return handle_result(res);
}

SEXP savvy_GroupLassoHandle_fit_cv__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__orthonormalize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights) {
    SEXP res = savvy_GroupLassoHandle_fit_cv__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__n_folds, c_arg__seed, c_arg__loss, c_arg__fit_intercept, c_arg__orthonormalize, c_arg__max_iter, c_arg__tol, c_arg__lambdas, c_arg__group_weights);
    return handle_result(res);
}

SEXP savvy_GroupLassoHandle_fit_path__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_lambdas, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__orthonormalize, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights) {
    SEXP res = savvy_GroupLassoHandle_fit_path__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__n_lambdas, c_arg__loss, c_arg__fit_intercept, c_arg__orthonormalize, c_arg__max_iter, c_arg__tol, c_arg__lambdas, c_arg__group_weights);
    return handle_result(res);
}

SEXP savvy_GroupLassoHandle_predict__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__linear, SEXP c_arg__which, SEXP c_arg__path_index) {
    SEXP res = savvy_GroupLassoHandle_predict__ffi(self__, c_arg__x_new, c_arg__linear, c_arg__which, c_arg__path_index);
    return handle_result(res);
}

SEXP savvy_GroupLassoHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_GroupLassoHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HaltonSequenceHandle_dim__impl(SEXP self__) {
    SEXP res = savvy_HaltonSequenceHandle_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HaltonSequenceHandle_fast_forward__impl(SEXP self__, SEXP c_arg__n) {
    SEXP res = savvy_HaltonSequenceHandle_fast_forward__ffi(self__, c_arg__n);
    return handle_result(res);
}

SEXP savvy_HaltonSequenceHandle_generate__impl(SEXP self__, SEXP c_arg__n) {
    SEXP res = savvy_HaltonSequenceHandle_generate__ffi(self__, c_arg__n);
    return handle_result(res);
}

SEXP savvy_HaltonSequenceHandle_index__impl(SEXP self__) {
    SEXP res = savvy_HaltonSequenceHandle_index__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HaltonSequenceHandle_new__impl(SEXP c_arg__dim, SEXP c_arg__scramble, SEXP c_arg__seed) {
    SEXP res = savvy_HaltonSequenceHandle_new__ffi(c_arg__dim, c_arg__scramble, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_HaltonSequenceHandle_next_point__impl(SEXP self__) {
    SEXP res = savvy_HaltonSequenceHandle_next_point__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HaltonSequenceHandle_reset__impl(SEXP self__) {
    SEXP res = savvy_HaltonSequenceHandle_reset__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HawkesHandle_compensator__impl(SEXP self__, SEXP c_arg__times, SEXP c_arg__dims) {
    SEXP res = savvy_HawkesHandle_compensator__ffi(self__, c_arg__times, c_arg__dims);
    return handle_result(res);
}

SEXP savvy_HawkesHandle_fit__impl(SEXP c_arg__times, SEXP c_arg__decay, SEXP c_arg__n_exp, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_restarts, SEXP c_arg__seed, SEXP c_arg__dims, SEXP c_arg__n_dims, SEXP c_arg__t_end, SEXP c_arg__fixed_beta) {
    SEXP res = savvy_HawkesHandle_fit__ffi(c_arg__times, c_arg__decay, c_arg__n_exp, c_arg__max_iter, c_arg__tol, c_arg__n_restarts, c_arg__seed, c_arg__dims, c_arg__n_dims, c_arg__t_end, c_arg__fixed_beta);
    return handle_result(res);
}

SEXP savvy_HawkesHandle_intensity_at__impl(SEXP self__, SEXP c_arg__query_times, SEXP c_arg__history_times, SEXP c_arg__history_dims) {
    SEXP res = savvy_HawkesHandle_intensity_at__ffi(self__, c_arg__query_times, c_arg__history_times, c_arg__history_dims);
    return handle_result(res);
}

SEXP savvy_HawkesHandle_ks_goodness_of_fit__impl(SEXP self__, SEXP c_arg__times, SEXP c_arg__dims) {
    SEXP res = savvy_HawkesHandle_ks_goodness_of_fit__ffi(self__, c_arg__times, c_arg__dims);
    return handle_result(res);
}

SEXP savvy_HawkesHandle_log_likelihood_at__impl(SEXP self__, SEXP c_arg__times, SEXP c_arg__dims, SEXP c_arg__t_end) {
    SEXP res = savvy_HawkesHandle_log_likelihood_at__ffi(self__, c_arg__times, c_arg__dims, c_arg__t_end);
    return handle_result(res);
}

SEXP savvy_HawkesHandle_simulate__impl(SEXP self__, SEXP c_arg__t_end, SEXP c_arg__max_events, SEXP c_arg__seed) {
    SEXP res = savvy_HawkesHandle_simulate__ffi(self__, c_arg__t_end, c_arg__max_events, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_HawkesHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_HawkesHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_feature_importances__impl(SEXP self__) {
    SEXP res = savvy_HistGbdtClfHandle_feature_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__loss, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__n_classes, SEXP c_arg__weights) {
    SEXP res = savvy_HistGbdtClfHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__n_estimators, c_arg__learning_rate, c_arg__max_depth, c_arg__max_leaves, c_arg__min_child_samples, c_arg__reg_lambda, c_arg__reg_alpha, c_arg__loss, c_arg__subsample, c_arg__colsample, c_arg__allow_nan_features, c_arg__seed, c_arg__n_classes, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_info__impl(SEXP self__) {
    SEXP res = savvy_HistGbdtClfHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_predict_multiclass__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtClfHandle_predict_multiclass__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtClfHandle_predict_proba__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_predict_proba_matrix__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtClfHandle_predict_proba_matrix__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_predict_raw__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtClfHandle_predict_raw__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtClfHandle_predict_raw_matrix__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtClfHandle_predict_raw_matrix__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtRegHandle_feature_importances__impl(SEXP self__) {
    SEXP res = savvy_HistGbdtRegHandle_feature_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HistGbdtRegHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__loss, SEXP c_arg__huber_delta, SEXP c_arg__quantile_tau, SEXP c_arg__tweedie_variance_power, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__quantiles, SEXP c_arg__weights) {
    SEXP res = savvy_HistGbdtRegHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__n_estimators, c_arg__learning_rate, c_arg__max_depth, c_arg__max_leaves, c_arg__min_child_samples, c_arg__reg_lambda, c_arg__reg_alpha, c_arg__loss, c_arg__huber_delta, c_arg__quantile_tau, c_arg__tweedie_variance_power, c_arg__subsample, c_arg__colsample, c_arg__allow_nan_features, c_arg__seed, c_arg__quantiles, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_HistGbdtRegHandle_info__impl(SEXP self__) {
    SEXP res = savvy_HistGbdtRegHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HistGbdtRegHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtRegHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtRegHandle_predict_multi__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtRegHandle_predict_multi__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtRegHandle_predict_multi_raw__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtRegHandle_predict_multi_raw__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtRegHandle_predict_raw__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtRegHandle_predict_raw__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_c_index__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__times, SEXP c_arg__events, SEXP c_arg__weights) {
    SEXP res = savvy_HistGbdtSurvivalHandle_c_index__ffi(self__, c_arg__x, c_arg__times, c_arg__events, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_feature_importances__impl(SEXP self__) {
    SEXP res = savvy_HistGbdtSurvivalHandle_feature_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_fit_aft__impl(SEXP c_arg__x, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__dist, SEXP c_arg__scale, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__weights) {
    SEXP res = savvy_HistGbdtSurvivalHandle_fit_aft__ffi(c_arg__x, c_arg__lower, c_arg__upper, c_arg__dist, c_arg__scale, c_arg__n_estimators, c_arg__learning_rate, c_arg__max_depth, c_arg__max_leaves, c_arg__min_child_samples, c_arg__reg_lambda, c_arg__reg_alpha, c_arg__subsample, c_arg__colsample, c_arg__allow_nan_features, c_arg__seed, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_fit_cox__impl(SEXP c_arg__x, SEXP c_arg__times, SEXP c_arg__events, SEXP c_arg__tie_method, SEXP c_arg__n_estimators, SEXP c_arg__learning_rate, SEXP c_arg__max_depth, SEXP c_arg__max_leaves, SEXP c_arg__min_child_samples, SEXP c_arg__reg_lambda, SEXP c_arg__reg_alpha, SEXP c_arg__subsample, SEXP c_arg__colsample, SEXP c_arg__allow_nan_features, SEXP c_arg__seed, SEXP c_arg__weights) {
    SEXP res = savvy_HistGbdtSurvivalHandle_fit_cox__ffi(c_arg__x, c_arg__times, c_arg__events, c_arg__tie_method, c_arg__n_estimators, c_arg__learning_rate, c_arg__max_depth, c_arg__max_leaves, c_arg__min_child_samples, c_arg__reg_lambda, c_arg__reg_alpha, c_arg__subsample, c_arg__colsample, c_arg__allow_nan_features, c_arg__seed, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_info__impl(SEXP self__) {
    SEXP res = savvy_HistGbdtSurvivalHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtSurvivalHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_predict_raw__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtSurvivalHandle_predict_raw__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HistGbdtSurvivalHandle_predict_risk__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HistGbdtSurvivalHandle_predict_risk__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HmmHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__n_states, SEXP c_arg__emission, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_init, SEXP c_arg__init_method, SEXP c_arg__cov_reg, SEXP c_arg__dirichlet_prior, SEXP c_arg__seed, SEXP c_arg__n_symbols, SEXP c_arg__lengths) {
    SEXP res = savvy_HmmHandle_fit__ffi(c_arg__x, c_arg__n_states, c_arg__emission, c_arg__max_iter, c_arg__tol, c_arg__n_init, c_arg__init_method, c_arg__cov_reg, c_arg__dirichlet_prior, c_arg__seed, c_arg__n_symbols, c_arg__lengths);
    return handle_result(res);
}

SEXP savvy_HmmHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HmmHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HmmHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_HmmHandle_predict_proba__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_HmmHandle_sample__impl(SEXP self__, SEXP c_arg__n_steps, SEXP c_arg__seed) {
    SEXP res = savvy_HmmHandle_sample__ffi(self__, c_arg__n_steps, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_HmmHandle_score__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__lengths) {
    SEXP res = savvy_HmmHandle_score__ffi(self__, c_arg__x, c_arg__lengths);
    return handle_result(res);
}

SEXP savvy_HmmHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_HmmHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HsgpFitHandle_details__impl(SEXP self__) {
    SEXP res = savvy_HsgpFitHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HsgpFitHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__n_basis, SEXP c_arg__boundary_factors, SEXP c_arg__variance, SEXP c_arg__length_scales, SEXP c_arg__isotropic, SEXP c_arg__alpha, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__fit_mean, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__log_param_bounds) {
    SEXP res = savvy_HsgpFitHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__kernel, c_arg__n_basis, c_arg__boundary_factors, c_arg__variance, c_arg__length_scales, c_arg__isotropic, c_arg__alpha, c_arg__noise_variance, c_arg__optimize_hyperparams, c_arg__optimize_noise, c_arg__fit_mean, c_arg__max_iter, c_arg__grad_tol, c_arg__log_param_bounds);
    return handle_result(res);
}

SEXP savvy_HsgpFitHandle_predict__impl(SEXP self__, SEXP c_arg__x_star) {
    SEXP res = savvy_HsgpFitHandle_predict__ffi(self__, c_arg__x_star);
    return handle_result(res);
}

SEXP savvy_HsgpFitHandle_predict_cov__impl(SEXP self__, SEXP c_arg__x_star) {
    SEXP res = savvy_HsgpFitHandle_predict_cov__ffi(self__, c_arg__x_star);
    return handle_result(res);
}

SEXP savvy_HsgpFitHandle_summary__impl(SEXP self__) {
    SEXP res = savvy_HsgpFitHandle_summary__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_conf_high__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_conf_high__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_conf_low__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_conf_low__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_confint__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_confint__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_estimates__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_estimates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_expressions__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_expressions__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_jacobian__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_jacobian__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_joint__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_joint__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_metadata__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_metadata__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_n_rows__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_n_rows__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_p_values__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_p_values__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_statistics__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_statistics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_std_errors__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_std_errors__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_tidy_list__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_tidy_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_HypothesisResultHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_HypothesisResultHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_add__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferBootstrapEstimateHandle_add__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_add_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferBootstrapEstimateHandle_add_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_bias__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_bias__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_ci__impl(SEXP self__, SEXP c_arg__method, SEXP c_arg__conf_level) {
    SEXP res = savvy_InferBootstrapEstimateHandle_ci__ffi(self__, c_arg__method, c_arg__conf_level);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_div__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferBootstrapEstimateHandle_div__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_div_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferBootstrapEstimateHandle_div_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_estimate__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_estimate__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_evidence_json__impl(SEXP self__, SEXP c_arg__method, SEXP c_arg__conf_level) {
    SEXP res = savvy_InferBootstrapEstimateHandle_evidence_json__ffi(self__, c_arg__method, c_arg__conf_level);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_evidence_list__impl(SEXP self__, SEXP c_arg__method, SEXP c_arg__conf_level) {
    SEXP res = savvy_InferBootstrapEstimateHandle_evidence_list__ffi(self__, c_arg__method, c_arg__conf_level);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_label__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_label__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_mul__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferBootstrapEstimateHandle_mul__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_mul_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferBootstrapEstimateHandle_mul_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_n_replicates__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_n_replicates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_neg__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_neg__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_rdiv_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferBootstrapEstimateHandle_rdiv_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_replicates__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_replicates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_rsub_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferBootstrapEstimateHandle_rsub_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_same_plan__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_InferBootstrapEstimateHandle_same_plan__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_status__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_status__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_std_error__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapEstimateHandle_std_error__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_sub__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferBootstrapEstimateHandle_sub__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferBootstrapEstimateHandle_sub_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferBootstrapEstimateHandle_sub_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_component__impl(SEXP self__, SEXP c_arg__index) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_component__ffi(self__, c_arg__index);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_contrast__impl(SEXP self__, SEXP c_arg__weights, SEXP c_arg__label) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_contrast__ffi(self__, c_arg__weights, c_arg__label);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_estimates__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_estimates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_from_replicates__impl(SEXP c_arg__plan, SEXP c_arg__estimates, SEXP c_arg__replicates, SEXP c_arg__jackknife_loo, SEXP c_arg__col_names) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_from_replicates__ffi(c_arg__plan, c_arg__estimates, c_arg__replicates, c_arg__jackknife_loo, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_jackknife_loo__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_jackknife_loo__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_n_params__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_n_params__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_n_replicates__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_n_replicates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_replicates__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_replicates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_same_plan__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_same_plan__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_std_errors__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_std_errors__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferBootstrapJointEstimateHandle_vcov__impl(SEXP self__) {
    SEXP res = savvy_InferBootstrapJointEstimateHandle_vcov__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferCompareBuilderHandle_add_vcov__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferCompareBuilderHandle_add_vcov__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferCompareBuilderHandle_compare_json__impl(SEXP self__, SEXP c_arg__estimate) {
    SEXP res = savvy_InferCompareBuilderHandle_compare_json__ffi(self__, c_arg__estimate);
    return handle_result(res);
}

SEXP savvy_InferCompareBuilderHandle_compare_list__impl(SEXP self__, SEXP c_arg__estimate) {
    SEXP res = savvy_InferCompareBuilderHandle_compare_list__ffi(self__, c_arg__estimate);
    return handle_result(res);
}

SEXP savvy_InferCompareBuilderHandle_new__impl(void) {
    SEXP res = savvy_InferCompareBuilderHandle_new__ffi();
    return handle_result(res);
}

SEXP savvy_InferCompareBuilderHandle_set_bootstrap__impl(SEXP self__, SEXP c_arg__bootstrap, SEXP c_arg__ci_method) {
    SEXP res = savvy_InferCompareBuilderHandle_set_bootstrap__ffi(self__, c_arg__bootstrap, c_arg__ci_method);
    return handle_result(res);
}

SEXP savvy_InferCompareBuilderHandle_set_posterior__impl(SEXP self__, SEXP c_arg__posterior, SEXP c_arg__interval_kind) {
    SEXP res = savvy_InferCompareBuilderHandle_set_posterior__ffi(self__, c_arg__posterior, c_arg__interval_kind);
    return handle_result(res);
}

SEXP savvy_InferDesignColumnsHandle_new__impl(void) {
    SEXP res = savvy_InferDesignColumnsHandle_new__ffi();
    return handle_result(res);
}

SEXP savvy_InferDesignColumnsHandle_push_fixed__impl(SEXP self__, SEXP c_arg__col, SEXP c_arg__col_index_1based) {
    SEXP res = savvy_InferDesignColumnsHandle_push_fixed__ffi(self__, c_arg__col, c_arg__col_index_1based);
    return handle_result(res);
}

SEXP savvy_InferDesignColumnsHandle_push_generated__impl(SEXP self__, SEXP c_arg__col) {
    SEXP res = savvy_InferDesignColumnsHandle_push_generated__ffi(self__, c_arg__col);
    return handle_result(res);
}

SEXP savvy_InferEstimateBatchHandle_get__impl(SEXP self__, SEXP c_arg__index) {
    SEXP res = savvy_InferEstimateBatchHandle_get__ffi(self__, c_arg__index);
    return handle_result(res);
}

SEXP savvy_InferEstimateBatchHandle_len__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateBatchHandle_len__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_active_clusters__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateHandle_active_clusters__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_add__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferEstimateHandle_add__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_add_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferEstimateHandle_add_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_div__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferEstimateHandle_div__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_div_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferEstimateHandle_div_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_evidence_json__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateHandle_evidence_json__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_evidence_list__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateHandle_evidence_list__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_explain__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateHandle_explain__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_infer__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateHandle_infer__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_label__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateHandle_label__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_leaves__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateHandle_leaves__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_mul__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferEstimateHandle_mul__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_mul_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferEstimateHandle_mul_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_n_root__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateHandle_n_root__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_neg__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateHandle_neg__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_rdiv_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferEstimateHandle_rdiv_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_rsub_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferEstimateHandle_rsub_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_same_identity__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_InferEstimateHandle_same_identity__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_sub__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferEstimateHandle_sub__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_sub_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferEstimateHandle_sub_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_support_len__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateHandle_support_len__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_value__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateHandle_value__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_with_cr0_numerical_uncertainty__impl(SEXP self__, SEXP c_arg__reason) {
    SEXP res = savvy_InferEstimateHandle_with_cr0_numerical_uncertainty__ffi(self__, c_arg__reason);
    return handle_result(res);
}

SEXP savvy_InferEstimateHandle_with_cr0_restriction__impl(SEXP self__, SEXP c_arg__reason, SEXP c_arg__effective_clusters) {
    SEXP res = savvy_InferEstimateHandle_with_cr0_restriction__ffi(self__, c_arg__reason, c_arg__effective_clusters);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecBuilderHandle_build__impl(SEXP self__, SEXP c_arg__names) {
    SEXP res = savvy_InferEstimateVecBuilderHandle_build__ffi(self__, c_arg__names);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecBuilderHandle_new__impl(void) {
    SEXP res = savvy_InferEstimateVecBuilderHandle_new__ffi();
    return handle_result(res);
}

SEXP savvy_InferEstimateVecBuilderHandle_push__impl(SEXP self__, SEXP c_arg__est) {
    SEXP res = savvy_InferEstimateVecBuilderHandle_push__ffi(self__, c_arg__est);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_get__impl(SEXP self__, SEXP c_arg__index) {
    SEXP res = savvy_InferEstimateVecHandle_get__ffi(self__, c_arg__index);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_infer_pointwise__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateVecHandle_infer_pointwise__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_joint_wald__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null_scalar, SEXP c_arg__null_vec, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateVecHandle_joint_wald__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null_scalar, c_arg__null_vec, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_len__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateVecHandle_len__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_linear_contrast__impl(SEXP self__, SEXP c_arg__weights, SEXP c_arg__label) {
    SEXP res = savvy_InferEstimateVecHandle_linear_contrast__ffi(self__, c_arg__weights, c_arg__label);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_linear_contrasts__impl(SEXP self__, SEXP c_arg__contrast_mat, SEXP c_arg__labels) {
    SEXP res = savvy_InferEstimateVecHandle_linear_contrasts__ffi(self__, c_arg__contrast_mat, c_arg__labels);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_n_root__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateVecHandle_n_root__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_names__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateVecHandle_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_simultaneous_ci__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__n_draws, SEXP c_arg__seed, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateVecHandle_simultaneous_ci__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__n_draws, c_arg__seed, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_summary__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateVecHandle_summary__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_support_len__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateVecHandle_support_len__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_values__impl(SEXP self__) {
    SEXP res = savvy_InferEstimateVecHandle_values__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_vcov__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateVecHandle_vcov__ffi(self__, c_arg__vcov, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_vcov_report__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferEstimateVecHandle_vcov_report__ffi(self__, c_arg__vcov, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecHandle_with_names__impl(SEXP self__, SEXP c_arg__names) {
    SEXP res = savvy_InferEstimateVecHandle_with_names__ffi(self__, c_arg__names);
    return handle_result(res);
}

SEXP savvy_InferEstimateVecListBuilderHandle_new__impl(void) {
    SEXP res = savvy_InferEstimateVecListBuilderHandle_new__ffi();
    return handle_result(res);
}

SEXP savvy_InferEstimateVecListBuilderHandle_push__impl(SEXP self__, SEXP c_arg__ev) {
    SEXP res = savvy_InferEstimateVecListBuilderHandle_push__ffi(self__, c_arg__ev);
    return handle_result(res);
}

SEXP savvy_InferExplanationHandle_evidence_json__impl(SEXP self__) {
    SEXP res = savvy_InferExplanationHandle_evidence_json__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferExplanationHandle_evidence_list__impl(SEXP self__) {
    SEXP res = savvy_InferExplanationHandle_evidence_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferExplanationHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_InferExplanationHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_err_bound__impl(SEXP self__) {
    SEXP res = savvy_InferGeneratedColumnHandle_err_bound__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_has_two_part__impl(SEXP self__) {
    SEXP res = savvy_InferGeneratedColumnHandle_has_two_part__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_label__impl(SEXP self__) {
    SEXP res = savvy_InferGeneratedColumnHandle_label__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_mean_generated__impl(SEXP self__) {
    SEXP res = savvy_InferGeneratedColumnHandle_mean_generated__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_n_root__impl(SEXP self__) {
    SEXP res = savvy_InferGeneratedColumnHandle_n_root__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_n_selected__impl(SEXP self__) {
    SEXP res = savvy_InferGeneratedColumnHandle_n_selected__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_residual_mean_values__impl(SEXP self__, SEXP c_arg__y) {
    SEXP res = savvy_InferGeneratedColumnHandle_residual_mean_values__ffi(self__, c_arg__y);
    return handle_result(res);
}

SEXP savvy_InferGeneratedColumnHandle_values__impl(SEXP self__) {
    SEXP res = savvy_InferGeneratedColumnHandle_values__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_coefficients__impl(SEXP self__) {
    SEXP res = savvy_InferLogitStageHandle_coefficients__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_estimate_coef__impl(SEXP self__, SEXP c_arg__col_index) {
    SEXP res = savvy_InferLogitStageHandle_estimate_coef__ffi(self__, c_arg__col_index);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_estimate_contrast__impl(SEXP self__, SEXP c_arg__contrast) {
    SEXP res = savvy_InferLogitStageHandle_estimate_contrast__ffi(self__, c_arg__contrast);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_estimate_term__impl(SEXP self__, SEXP c_arg__term) {
    SEXP res = savvy_InferLogitStageHandle_estimate_term__ffi(self__, c_arg__term);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_infer_coefs__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferLogitStageHandle_infer_coefs__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_infer_contrasts__impl(SEXP self__, SEXP c_arg__contrasts, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferLogitStageHandle_infer_contrasts__ffi(self__, c_arg__contrasts, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_label__impl(SEXP self__) {
    SEXP res = savvy_InferLogitStageHandle_label__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_n_features__impl(SEXP self__) {
    SEXP res = savvy_InferLogitStageHandle_n_features__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_n_root__impl(SEXP self__) {
    SEXP res = savvy_InferLogitStageHandle_n_root__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_n_selected__impl(SEXP self__) {
    SEXP res = savvy_InferLogitStageHandle_n_selected__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_predict__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__x) {
    SEXP res = savvy_InferLogitStageHandle_predict__ffi(self__, c_arg__sample, c_arg__x);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_predict_table__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferLogitStageHandle_predict_table__ffi(self__, c_arg__sample, c_arg__data, c_arg__unit_col, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_predictor_columns__impl(SEXP self__) {
    SEXP res = savvy_InferLogitStageHandle_predictor_columns__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferLogitStageHandle_same_stage__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_InferLogitStageHandle_same_stage__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_coefficients__impl(SEXP self__) {
    SEXP res = savvy_InferOlsStageHandle_coefficients__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_estimate_coef__impl(SEXP self__, SEXP c_arg__col_index) {
    SEXP res = savvy_InferOlsStageHandle_estimate_coef__ffi(self__, c_arg__col_index);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_estimate_contrast__impl(SEXP self__, SEXP c_arg__contrast) {
    SEXP res = savvy_InferOlsStageHandle_estimate_contrast__ffi(self__, c_arg__contrast);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_estimate_term__impl(SEXP self__, SEXP c_arg__term) {
    SEXP res = savvy_InferOlsStageHandle_estimate_term__ffi(self__, c_arg__term);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_infer_coefs__impl(SEXP self__, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferOlsStageHandle_infer_coefs__ffi(self__, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_infer_contrasts__impl(SEXP self__, SEXP c_arg__contrasts, SEXP c_arg__vcov, SEXP c_arg__alpha, SEXP c_arg__null, SEXP c_arg__kernel, SEXP c_arg__lags, SEXP c_arg__bandwidth, SEXP c_arg__auto_rule, SEXP c_arg__psd_policy) {
    SEXP res = savvy_InferOlsStageHandle_infer_contrasts__ffi(self__, c_arg__contrasts, c_arg__vcov, c_arg__alpha, c_arg__null, c_arg__kernel, c_arg__lags, c_arg__bandwidth, c_arg__auto_rule, c_arg__psd_policy);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_label__impl(SEXP self__) {
    SEXP res = savvy_InferOlsStageHandle_label__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_n_features__impl(SEXP self__) {
    SEXP res = savvy_InferOlsStageHandle_n_features__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_n_root__impl(SEXP self__) {
    SEXP res = savvy_InferOlsStageHandle_n_root__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_n_selected__impl(SEXP self__) {
    SEXP res = savvy_InferOlsStageHandle_n_selected__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_predict__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__x) {
    SEXP res = savvy_InferOlsStageHandle_predict__ffi(self__, c_arg__sample, c_arg__x);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_predict_table__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferOlsStageHandle_predict_table__ffi(self__, c_arg__sample, c_arg__data, c_arg__unit_col, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_predictor_columns__impl(SEXP self__) {
    SEXP res = savvy_InferOlsStageHandle_predictor_columns__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferOlsStageHandle_same_stage__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_InferOlsStageHandle_same_stage__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_add__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferPosteriorEstimateHandle_add__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_add_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferPosteriorEstimateHandle_add_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_credible_interval__impl(SEXP self__, SEXP c_arg__kind, SEXP c_arg__prob) {
    SEXP res = savvy_InferPosteriorEstimateHandle_credible_interval__ffi(self__, c_arg__kind, c_arg__prob);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_div__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferPosteriorEstimateHandle_div__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_div_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferPosteriorEstimateHandle_div_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_draws_matrix__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_draws_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_evidence_json__impl(SEXP self__, SEXP c_arg__kind, SEXP c_arg__prob) {
    SEXP res = savvy_InferPosteriorEstimateHandle_evidence_json__ffi(self__, c_arg__kind, c_arg__prob);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_evidence_list__impl(SEXP self__, SEXP c_arg__kind, SEXP c_arg__prob) {
    SEXP res = savvy_InferPosteriorEstimateHandle_evidence_list__ffi(self__, c_arg__kind, c_arg__prob);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_from_idata__impl(SEXP c_arg__idata, SEXP c_arg__param) {
    SEXP res = savvy_InferPosteriorEstimateHandle_from_idata__ffi(c_arg__idata, c_arg__param);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_label__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_label__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_mean__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_mean__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_median__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_median__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_mul__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferPosteriorEstimateHandle_mul__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_mul_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferPosteriorEstimateHandle_mul_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_n_chains__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_n_chains__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_n_draws__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_n_draws__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_neg__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_neg__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_rdiv_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferPosteriorEstimateHandle_rdiv_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_rsub_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferPosteriorEstimateHandle_rsub_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_same_plan__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_InferPosteriorEstimateHandle_same_plan__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_sd__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_sd__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_status__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_status__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_sub__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_InferPosteriorEstimateHandle_sub__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_sub_const__impl(SEXP self__, SEXP c_arg__k) {
    SEXP res = savvy_InferPosteriorEstimateHandle_sub_const__ffi(self__, c_arg__k);
    return handle_result(res);
}

SEXP savvy_InferPosteriorEstimateHandle_summary__impl(SEXP self__) {
    SEXP res = savvy_InferPosteriorEstimateHandle_summary__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_absorbed_dof__impl(SEXP self__) {
    SEXP res = savvy_InferPreparedFeOlsHandle_absorbed_dof__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_estimate_outcome__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__target_col, SEXP c_arg__weights) {
    SEXP res = savvy_InferPreparedFeOlsHandle_estimate_outcome__ffi(self__, c_arg__y, c_arg__target_col, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_estimate_outcome_all__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__weights) {
    SEXP res = savvy_InferPreparedFeOlsHandle_estimate_outcome_all__ffi(self__, c_arg__y, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_n_features__impl(SEXP self__) {
    SEXP res = savvy_InferPreparedFeOlsHandle_n_features__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_InferPreparedFeOlsHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_n_obs_input__impl(SEXP self__) {
    SEXP res = savvy_InferPreparedFeOlsHandle_n_obs_input__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_n_singletons_dropped__impl(SEXP self__) {
    SEXP res = savvy_InferPreparedFeOlsHandle_n_singletons_dropped__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferPreparedFeOlsHandle_rank__impl(SEXP self__) {
    SEXP res = savvy_InferPreparedFeOlsHandle_rank__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_acf_column__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__lag, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferResamplingPlanHandle_acf_column__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__column, c_arg__lag, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_acf_values__impl(SEXP self__, SEXP c_arg__series, SEXP c_arg__lag) {
    SEXP res = savvy_InferResamplingPlanHandle_acf_values__ffi(self__, c_arg__series, c_arg__lag);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_mean_column__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferResamplingPlanHandle_mean_column__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__column, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_mean_values__impl(SEXP self__, SEXP c_arg__y) {
    SEXP res = savvy_InferResamplingPlanHandle_mean_values__ffi(self__, c_arg__y);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_n_clusters__impl(SEXP self__) {
    SEXP res = savvy_InferResamplingPlanHandle_n_clusters__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_n_replicates__impl(SEXP self__) {
    SEXP res = savvy_InferResamplingPlanHandle_n_replicates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_n_time_periods__impl(SEXP self__) {
    SEXP res = savvy_InferResamplingPlanHandle_n_time_periods__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_n_units__impl(SEXP self__) {
    SEXP res = savvy_InferResamplingPlanHandle_n_units__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_ols_formula__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__term, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferResamplingPlanHandle_ols_formula__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__formula, c_arg__term, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_ols_joint_xy__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_InferResamplingPlanHandle_ols_joint_xy__ffi(self__, c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_ols_xy__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__term_index) {
    SEXP res = savvy_InferResamplingPlanHandle_ols_xy__ffi(self__, c_arg__x, c_arg__y, c_arg__term_index);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_same_plan__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_InferResamplingPlanHandle_same_plan__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_scheme__impl(SEXP self__) {
    SEXP res = savvy_InferResamplingPlanHandle_scheme__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_sd_column__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferResamplingPlanHandle_sd_column__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__column, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_sd_values__impl(SEXP self__, SEXP c_arg__y) {
    SEXP res = savvy_InferResamplingPlanHandle_sd_values__ffi(self__, c_arg__y);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_seed__impl(SEXP self__) {
    SEXP res = savvy_InferResamplingPlanHandle_seed__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_sharpe_column__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__risk_free, SEXP c_arg__periods_per_year, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferResamplingPlanHandle_sharpe_column__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__column, c_arg__risk_free, c_arg__periods_per_year, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferResamplingPlanHandle_sharpe_values__impl(SEXP self__, SEXP c_arg__returns, SEXP c_arg__risk_free, SEXP c_arg__periods_per_year) {
    SEXP res = savvy_InferResamplingPlanHandle_sharpe_values__ffi(self__, c_arg__returns, c_arg__risk_free, c_arg__periods_per_year);
    return handle_result(res);
}

SEXP savvy_InferRubinMultivarHandle_summary__impl(SEXP self__) {
    SEXP res = savvy_InferRubinMultivarHandle_summary__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferRubinMultivarHandle_test_d1__impl(SEXP self__, SEXP c_arg__null) {
    SEXP res = savvy_InferRubinMultivarHandle_test_d1__ffi(self__, c_arg__null);
    return handle_result(res);
}

SEXP savvy_InferRubinMultivarHandle_test_d1_contrast__impl(SEXP self__, SEXP c_arg__contrast_mat, SEXP c_arg__c0) {
    SEXP res = savvy_InferRubinMultivarHandle_test_d1_contrast__ffi(self__, c_arg__contrast_mat, c_arg__c0);
    return handle_result(res);
}

SEXP savvy_InferRubinMultivarHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_InferRubinMultivarHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_cox_ph_formula__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__duration_col, SEXP c_arg__event_col, SEXP c_arg__term, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__where_col, SEXP c_arg__where_mask, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_InferSampleHandle_cox_ph_formula__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__formula, c_arg__duration_col, c_arg__event_col, c_arg__term, c_arg__ties, c_arg__max_iter, c_arg__tol, c_arg__where_col, c_arg__where_mask, c_arg__strata, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_cox_ph_xy__impl(SEXP self__, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_InferSampleHandle_cox_ph_xy__ffi(self__, c_arg__time, c_arg__event, c_arg__x, c_arg__target_col, c_arg__ties, c_arg__max_iter, c_arg__tol, c_arg__strata, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_cox_time_varying__impl(SEXP self__, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__event, SEXP c_arg__x, SEXP c_arg__subject_ids, SEXP c_arg__target_col, SEXP c_arg__ties, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__strata, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_InferSampleHandle_cox_time_varying__ffi(self__, c_arg__start, c_arg__stop, c_arg__event, c_arg__x, c_arg__subject_ids, c_arg__target_col, c_arg__ties, c_arg__max_iter, c_arg__tol, c_arg__strata, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_dml_irm__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__ml_g, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__trim, SEXP c_arg__n_folds, SEXP c_arg__seed) {
    SEXP res = savvy_InferSampleHandle_dml_irm__ffi(self__, c_arg__y, c_arg__d, c_arg__x, c_arg__ml_g, c_arg__ml_m, c_arg__score, c_arg__trim, c_arg__n_folds, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_dml_plr__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__d, SEXP c_arg__x, SEXP c_arg__target_col, SEXP c_arg__ml_l, SEXP c_arg__ml_m, SEXP c_arg__score, SEXP c_arg__n_folds, SEXP c_arg__seed) {
    SEXP res = savvy_InferSampleHandle_dml_plr__ffi(self__, c_arg__y, c_arg__d, c_arg__x, c_arg__target_col, c_arg__ml_l, c_arg__ml_m, c_arg__score, c_arg__n_folds, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_fe_ols_formula__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__term, SEXP c_arg__drop_singletons, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__where_col, SEXP c_arg__where_mask, SEXP c_arg__weights) {
    SEXP res = savvy_InferSampleHandle_fe_ols_formula__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__formula, c_arg__term, c_arg__drop_singletons, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__where_col, c_arg__where_mask, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_fe_ols_xy__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__target_col, SEXP c_arg__drop_singletons, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__weights) {
    SEXP res = savvy_InferSampleHandle_fe_ols_xy__ffi(self__, c_arg__y, c_arg__x, c_arg__fe_groups, c_arg__target_col, c_arg__drop_singletons, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_filter_mask__impl(SEXP self__, SEXP c_arg__mask) {
    SEXP res = savvy_InferSampleHandle_filter_mask__ffi(self__, c_arg__mask);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_fit_logit_formula__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferSampleHandle_fit_logit_formula__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__formula, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_fit_logit_xy__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__label) {
    SEXP res = savvy_InferSampleHandle_fit_logit_xy__ffi(self__, c_arg__x, c_arg__y, c_arg__label);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_fit_ols_formula__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferSampleHandle_fit_ols_formula__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__formula, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_fit_ols_xy__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__label) {
    SEXP res = savvy_InferSampleHandle_fit_ols_xy__ffi(self__, c_arg__x, c_arg__y, c_arg__label);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_from_contributions__impl(SEXP self__, SEXP c_arg__value, SEXP c_arg__signed, SEXP c_arg__label) {
    SEXP res = savvy_InferSampleHandle_from_contributions__ffi(self__, c_arg__value, c_arg__signed, c_arg__label);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_has_clusters__impl(SEXP self__) {
    SEXP res = savvy_InferSampleHandle_has_clusters__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_has_second_cluster__impl(SEXP self__) {
    SEXP res = savvy_InferSampleHandle_has_second_cluster__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_has_time_axis__impl(SEXP self__) {
    SEXP res = savvy_InferSampleHandle_has_time_axis__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_mean_column__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferSampleHandle_mean_column__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__column, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_mean_values__impl(SEXP self__, SEXP c_arg__y) {
    SEXP res = savvy_InferSampleHandle_mean_values__ffi(self__, c_arg__y);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_n_clusters__impl(SEXP self__) {
    SEXP res = savvy_InferSampleHandle_n_clusters__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_n_root__impl(SEXP self__) {
    SEXP res = savvy_InferSampleHandle_n_root__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_n_second_clusters__impl(SEXP self__) {
    SEXP res = savvy_InferSampleHandle_n_second_clusters__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_n_selected__impl(SEXP self__) {
    SEXP res = savvy_InferSampleHandle_n_selected__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_new_from_ids__impl(SEXP c_arg__unit_ids, SEXP c_arg__cluster_ids, SEXP c_arg__time_ids, SEXP c_arg__second_cluster_ids) {
    SEXP res = savvy_InferSampleHandle_new_from_ids__ffi(c_arg__unit_ids, c_arg__cluster_ids, c_arg__time_ids, c_arg__second_cluster_ids);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_new_from_table__impl(SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__cluster_col, SEXP c_arg__time_col, SEXP c_arg__second_cluster_col) {
    SEXP res = savvy_InferSampleHandle_new_from_table__ffi(c_arg__data, c_arg__unit_col, c_arg__cluster_col, c_arg__time_col, c_arg__second_cluster_col);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_ols_columns__impl(SEXP self__, SEXP c_arg__columns, SEXP c_arg__y, SEXP c_arg__term_index, SEXP c_arg__label) {
    SEXP res = savvy_InferSampleHandle_ols_columns__ffi(self__, c_arg__columns, c_arg__y, c_arg__term_index, c_arg__label);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_ols_formula__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__formula, SEXP c_arg__term, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferSampleHandle_ols_formula__ffi(self__, c_arg__data, c_arg__unit_col, c_arg__formula, c_arg__term, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_ols_xy__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__term_index) {
    SEXP res = savvy_InferSampleHandle_ols_xy__ffi(self__, c_arg__x, c_arg__y, c_arg__term_index);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_prepare_fe_ols_xy__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__drop_singletons, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__fe_groups, SEXP c_arg__weights) {
    SEXP res = savvy_InferSampleHandle_prepare_fe_ols_xy__ffi(self__, c_arg__x, c_arg__drop_singletons, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__fe_groups, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_resampling_plan__impl(SEXP self__, SEXP c_arg__scheme, SEXP c_arg__n_replicates, SEXP c_arg__seed, SEXP c_arg__block_length, SEXP c_arg__avg_block_len) {
    SEXP res = savvy_InferSampleHandle_resampling_plan__ffi(self__, c_arg__scheme, c_arg__n_replicates, c_arg__seed, c_arg__block_length, c_arg__avg_block_len);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_residual_mean_column__impl(SEXP self__, SEXP c_arg__predicted, SEXP c_arg__data, SEXP c_arg__unit_col, SEXP c_arg__column, SEXP c_arg__where_col, SEXP c_arg__where_mask) {
    SEXP res = savvy_InferSampleHandle_residual_mean_column__ffi(self__, c_arg__predicted, c_arg__data, c_arg__unit_col, c_arg__column, c_arg__where_col, c_arg__where_mask);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_select_ids__impl(SEXP self__, SEXP c_arg__unit_ids) {
    SEXP res = savvy_InferSampleHandle_select_ids__ffi(self__, c_arg__unit_ids);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_verify_table_ids__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__unit_col) {
    SEXP res = savvy_InferSampleHandle_verify_table_ids__ffi(self__, c_arg__data, c_arg__unit_col);
    return handle_result(res);
}

SEXP savvy_InferSampleHandle_weighted_mean_values__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_InferSampleHandle_weighted_mean_values__ffi(self__, c_arg__y, c_arg__missing, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_IntermittentHandle_fit_adida__impl(SEXP c_arg__y) {
    SEXP res = savvy_IntermittentHandle_fit_adida__ffi(c_arg__y);
    return handle_result(res);
}

SEXP savvy_IntermittentHandle_fit_croston_classic__impl(SEXP c_arg__y, SEXP c_arg__alpha) {
    SEXP res = savvy_IntermittentHandle_fit_croston_classic__ffi(c_arg__y, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_IntermittentHandle_fit_croston_sba__impl(SEXP c_arg__y, SEXP c_arg__alpha) {
    SEXP res = savvy_IntermittentHandle_fit_croston_sba__ffi(c_arg__y, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_IntermittentHandle_fit_imapa__impl(SEXP c_arg__y) {
    SEXP res = savvy_IntermittentHandle_fit_imapa__ffi(c_arg__y);
    return handle_result(res);
}

SEXP savvy_IntermittentHandle_fit_tsb__impl(SEXP c_arg__y, SEXP c_arg__alpha_d, SEXP c_arg__alpha_p) {
    SEXP res = savvy_IntermittentHandle_fit_tsb__ffi(c_arg__y, c_arg__alpha_d, c_arg__alpha_p);
    return handle_result(res);
}

SEXP savvy_IntermittentHandle_forecast__impl(SEXP self__, SEXP c_arg__steps, SEXP c_arg__alpha) {
    SEXP res = savvy_IntermittentHandle_forecast__ffi(self__, c_arg__steps, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_IntermittentHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_IntermittentHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InterventionalTreeShapHandle_from_gbdt_clf__impl(SEXP c_arg__model, SEXP c_arg__background) {
    SEXP res = savvy_InterventionalTreeShapHandle_from_gbdt_clf__ffi(c_arg__model, c_arg__background);
    return handle_result(res);
}

SEXP savvy_InterventionalTreeShapHandle_from_gbdt_reg__impl(SEXP c_arg__model, SEXP c_arg__background) {
    SEXP res = savvy_InterventionalTreeShapHandle_from_gbdt_reg__ffi(c_arg__model, c_arg__background);
    return handle_result(res);
}

SEXP savvy_InterventionalTreeShapHandle_from_gbdt_survival__impl(SEXP c_arg__model, SEXP c_arg__background) {
    SEXP res = savvy_InterventionalTreeShapHandle_from_gbdt_survival__ffi(c_arg__model, c_arg__background);
    return handle_result(res);
}

SEXP savvy_InterventionalTreeShapHandle_from_rf_clf__impl(SEXP c_arg__model, SEXP c_arg__background) {
    SEXP res = savvy_InterventionalTreeShapHandle_from_rf_clf__ffi(c_arg__model, c_arg__background);
    return handle_result(res);
}

SEXP savvy_InterventionalTreeShapHandle_from_rf_reg__impl(SEXP c_arg__model, SEXP c_arg__background) {
    SEXP res = savvy_InterventionalTreeShapHandle_from_rf_reg__ffi(c_arg__model, c_arg__background);
    return handle_result(res);
}

SEXP savvy_InterventionalTreeShapHandle_info__impl(SEXP self__) {
    SEXP res = savvy_InterventionalTreeShapHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_InterventionalTreeShapHandle_shap_values__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_InterventionalTreeShapHandle_shap_values__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_IsotonicCalibratorHandle_calibrate__impl(SEXP self__, SEXP c_arg__scores) {
    SEXP res = savvy_IsotonicCalibratorHandle_calibrate__ffi(self__, c_arg__scores);
    return handle_result(res);
}

SEXP savvy_IsotonicCalibratorHandle_calibrate_unclipped__impl(SEXP self__, SEXP c_arg__scores) {
    SEXP res = savvy_IsotonicCalibratorHandle_calibrate_unclipped__ffi(self__, c_arg__scores);
    return handle_result(res);
}

SEXP savvy_IsotonicCalibratorHandle_fit__impl(SEXP c_arg__scores, SEXP c_arg__y, SEXP c_arg__weights) {
    SEXP res = savvy_IsotonicCalibratorHandle_fit__ffi(c_arg__scores, c_arg__y, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_IsotonicCalibratorHandle_info__impl(SEXP self__) {
    SEXP res = savvy_IsotonicCalibratorHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IsotonicRegressionHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__direction, SEXP c_arg__out_of_bounds, SEXP c_arg__y_min, SEXP c_arg__y_max, SEXP c_arg__weights) {
    SEXP res = savvy_IsotonicRegressionHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__direction, c_arg__out_of_bounds, c_arg__y_min, c_arg__y_max, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_IsotonicRegressionHandle_info__impl(SEXP self__) {
    SEXP res = savvy_IsotonicRegressionHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IsotonicRegressionHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_IsotonicRegressionHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_IvHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_IvHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IvHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_IvHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_IvHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_IvHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IvHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_IvHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_IvHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_IvHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IvHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__estimator, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__fuller_alpha, SEXP c_arg__gmm_steps, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_IvHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__estimator, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__small_sample, c_arg__fuller_alpha, c_arg__gmm_steps, c_arg__level, c_arg__missing, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_IvHandle_fit_matrix__impl(SEXP c_arg__y, SEXP c_arg__x_endog, SEXP c_arg__z_excl, SEXP c_arg__estimator, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__small_sample, SEXP c_arg__fuller_alpha, SEXP c_arg__gmm_steps, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__x_exog, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_IvHandle_fit_matrix__ffi(c_arg__y, c_arg__x_endog, c_arg__z_excl, c_arg__estimator, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__small_sample, c_arg__fuller_alpha, c_arg__gmm_steps, c_arg__level, c_arg__missing, c_arg__x_exog, c_arg__fe_groups, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_IvHandle_fitted__impl(SEXP self__) {
    SEXP res = savvy_IvHandle_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IvHandle_predict_df__impl(SEXP self__, SEXP c_arg__newdata) {
    SEXP res = savvy_IvHandle_predict_df__ffi(self__, c_arg__newdata);
    return handle_result(res);
}

SEXP savvy_IvHandle_predict_matrix__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_IvHandle_predict_matrix__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_IvHandle_residuals__impl(SEXP self__) {
    SEXP res = savvy_IvHandle_residuals__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IvHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_IvHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_IvHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_IvHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_Kde1dHandle_bandwidth__impl(SEXP self__) {
    SEXP res = savvy_Kde1dHandle_bandwidth__ffi(self__);
    return handle_result(res);
}

SEXP savvy_Kde1dHandle_evaluate__impl(SEXP self__, SEXP c_arg__grid) {
    SEXP res = savvy_Kde1dHandle_evaluate__ffi(self__, c_arg__grid);
    return handle_result(res);
}

SEXP savvy_Kde1dHandle_evaluate_grid_fft__impl(SEXP self__, SEXP c_arg__min, SEXP c_arg__max, SEXP c_arg__n_grid) {
    SEXP res = savvy_Kde1dHandle_evaluate_grid_fft__ffi(self__, c_arg__min, c_arg__max, c_arg__n_grid);
    return handle_result(res);
}

SEXP savvy_Kde1dHandle_fit__impl(SEXP c_arg__data, SEXP c_arg__kernel, SEXP c_arg__bw_rule, SEXP c_arg__fixed_bw) {
    SEXP res = savvy_Kde1dHandle_fit__ffi(c_arg__data, c_arg__kernel, c_arg__bw_rule, c_arg__fixed_bw);
    return handle_result(res);
}

SEXP savvy_Kde1dHandle_kernel__impl(SEXP self__) {
    SEXP res = savvy_Kde1dHandle_kernel__ffi(self__);
    return handle_result(res);
}

SEXP savvy_KdeNdHandle_bandwidth_factor__impl(SEXP self__) {
    SEXP res = savvy_KdeNdHandle_bandwidth_factor__ffi(self__);
    return handle_result(res);
}

SEXP savvy_KdeNdHandle_dim__impl(SEXP self__) {
    SEXP res = savvy_KdeNdHandle_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_KdeNdHandle_fit__impl(SEXP c_arg__data, SEXP c_arg__bw_rule, SEXP c_arg__fixed_bw) {
    SEXP res = savvy_KdeNdHandle_fit__ffi(c_arg__data, c_arg__bw_rule, c_arg__fixed_bw);
    return handle_result(res);
}

SEXP savvy_KdeNdHandle_log_pdf__impl(SEXP self__, SEXP c_arg__point) {
    SEXP res = savvy_KdeNdHandle_log_pdf__ffi(self__, c_arg__point);
    return handle_result(res);
}

SEXP savvy_KdeNdHandle_log_pdf_mat__impl(SEXP self__, SEXP c_arg__points) {
    SEXP res = savvy_KdeNdHandle_log_pdf_mat__ffi(self__, c_arg__points);
    return handle_result(res);
}

SEXP savvy_KdeNdHandle_pdf__impl(SEXP self__, SEXP c_arg__point) {
    SEXP res = savvy_KdeNdHandle_pdf__ffi(self__, c_arg__point);
    return handle_result(res);
}

SEXP savvy_KdeNdHandle_pdf_mat__impl(SEXP self__, SEXP c_arg__points) {
    SEXP res = savvy_KdeNdHandle_pdf_mat__ffi(self__, c_arg__points);
    return handle_result(res);
}

SEXP savvy_KmHandle_fit__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__ci_method, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_KmHandle_fit__ffi(c_arg__time, c_arg__event, c_arg__level, c_arg__ci_method, c_arg__missing, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_KmHandle_life_table__impl(SEXP self__) {
    SEXP res = savvy_KmHandle_life_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_KmHandle_median_survival__impl(SEXP self__) {
    SEXP res = savvy_KmHandle_median_survival__ffi(self__);
    return handle_result(res);
}

SEXP savvy_KmHandle_rmst__impl(SEXP self__, SEXP c_arg__tau) {
    SEXP res = savvy_KmHandle_rmst__ffi(self__, c_arg__tau);
    return handle_result(res);
}

SEXP savvy_KmHandle_survival_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_KmHandle_survival_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_KmHandle_table__impl(SEXP self__) {
    SEXP res = savvy_KmHandle_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LatinHypercubeHandle_dim__impl(SEXP self__) {
    SEXP res = savvy_LatinHypercubeHandle_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LatinHypercubeHandle_generate__impl(SEXP self__, SEXP c_arg__n) {
    SEXP res = savvy_LatinHypercubeHandle_generate__ffi(self__, c_arg__n);
    return handle_result(res);
}

SEXP savvy_LatinHypercubeHandle_new__impl(SEXP c_arg__dim, SEXP c_arg__mode, SEXP c_arg__iterations, SEXP c_arg__seed) {
    SEXP res = savvy_LatinHypercubeHandle_new__ffi(c_arg__dim, c_arg__mode, c_arg__iterations, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_LcaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_LcaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LcaHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__n_classes, SEXP c_arg__dirichlet_prior, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__n_categories) {
    SEXP res = savvy_LcaHandle_fit__ffi(c_arg__y, c_arg__n_classes, c_arg__dirichlet_prior, c_arg__n_init, c_arg__max_iter, c_arg__tol, c_arg__seed, c_arg__n_categories);
    return handle_result(res);
}

SEXP savvy_LcaHandle_predict__impl(SEXP self__, SEXP c_arg__y_new) {
    SEXP res = savvy_LcaHandle_predict__ffi(self__, c_arg__y_new);
    return handle_result(res);
}

SEXP savvy_LcaHandle_predict_proba__impl(SEXP self__, SEXP c_arg__y_new) {
    SEXP res = savvy_LcaHandle_predict_proba__ffi(self__, c_arg__y_new);
    return handle_result(res);
}

SEXP savvy_LdaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_LdaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LdaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__class_labels, SEXP c_arg__shrinkage) {
    SEXP res = savvy_LdaHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__class_labels, c_arg__shrinkage);
    return handle_result(res);
}

SEXP savvy_LdaHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_LdaHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_LdaHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_LdaHandle_predict_proba__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_LinearDmlHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_LinearDmlHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_LinearDmlHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_LinearDmlHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__n_folds, SEXP c_arg__fit_intercept, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_controls) {
    SEXP res = savvy_LinearDmlHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x_het, c_arg__model_y, c_arg__model_t, c_arg__n_folds, c_arg__fit_intercept, c_arg__level, c_arg__seed, c_arg__w_controls);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_predict_effect__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__se_fit, SEXP c_arg__level) {
    SEXP res = savvy_LinearDmlHandle_predict_effect__ffi(self__, c_arg__x_new, c_arg__se_fit, c_arg__level);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_LinearDmlHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LinearDmlHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_LinearDmlHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LpaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_LpaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_LpaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__n_profiles, SEXP c_arg__profile, SEXP c_arg__reg_covar, SEXP c_arg__n_init, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed) {
    SEXP res = savvy_LpaHandle_fit__ffi(c_arg__x, c_arg__n_profiles, c_arg__profile, c_arg__reg_covar, c_arg__n_init, c_arg__max_iter, c_arg__tol, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_LpaHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_LpaHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_LpaHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_LpaHandle_predict_proba__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_add__impl(SEXP self__, SEXP c_arg__rhs) {
    SEXP res = savvy_MarkovKernel1dHandle_add__ffi(self__, c_arg__rhs);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_from_gp_kernel__impl(SEXP c_arg__kernel) {
    SEXP res = savvy_MarkovKernel1dHandle_from_gp_kernel__ffi(c_arg__kernel);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_matern12__impl(SEXP c_arg__variance, SEXP c_arg__length_scale) {
    SEXP res = savvy_MarkovKernel1dHandle_matern12__ffi(c_arg__variance, c_arg__length_scale);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_matern32__impl(SEXP c_arg__variance, SEXP c_arg__length_scale) {
    SEXP res = savvy_MarkovKernel1dHandle_matern32__ffi(c_arg__variance, c_arg__length_scale);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_matern52__impl(SEXP c_arg__variance, SEXP c_arg__length_scale) {
    SEXP res = savvy_MarkovKernel1dHandle_matern52__ffi(c_arg__variance, c_arg__length_scale);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_n_params__impl(SEXP self__) {
    SEXP res = savvy_MarkovKernel1dHandle_n_params__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_pack_log_params__impl(SEXP self__) {
    SEXP res = savvy_MarkovKernel1dHandle_pack_log_params__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_param_names__impl(SEXP self__) {
    SEXP res = savvy_MarkovKernel1dHandle_param_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_state_dim__impl(SEXP self__) {
    SEXP res = savvy_MarkovKernel1dHandle_state_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MarkovKernel1dHandle_to_gp_kernel__impl(SEXP self__) {
    SEXP res = savvy_MarkovKernel1dHandle_to_gp_kernel__ffi(self__);
    return handle_result(res);
}

SEXP savvy_McaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_McaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_McaHandle_fit__impl(SEXP c_arg__categories, SEXP c_arg__method, SEXP c_arg__n_components) {
    SEXP res = savvy_McaHandle_fit__ffi(c_arg__categories, c_arg__method, c_arg__n_components);
    return handle_result(res);
}

SEXP savvy_McfHandle_fit_ghosh_lin__impl(SEXP c_arg__followup, SEXP c_arg__terminal_event, SEXP c_arg__recurrent_times, SEXP c_arg__level) {
    SEXP res = savvy_McfHandle_fit_ghosh_lin__ffi(c_arg__followup, c_arg__terminal_event, c_arg__recurrent_times, c_arg__level);
    return handle_result(res);
}

SEXP savvy_McfHandle_fit_nelson_aalen__impl(SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__event, SEXP c_arg__level) {
    SEXP res = savvy_McfHandle_fit_nelson_aalen__ffi(c_arg__subject_id, c_arg__start, c_arg__stop, c_arg__event, c_arg__level);
    return handle_result(res);
}

SEXP savvy_McfHandle_mcf_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_McfHandle_mcf_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_McfHandle_table__impl(SEXP self__) {
    SEXP res = savvy_McfHandle_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MetaRegressionHandle_fit__impl(SEXP c_arg__effects, SEXP c_arg__variances, SEXP c_arg__moderators, SEXP c_arg__method, SEXP c_arg__fit_intercept, SEXP c_arg__knha, SEXP c_arg__truncate_knha_at_1, SEXP c_arg__alpha) {
    SEXP res = savvy_MetaRegressionHandle_fit__ffi(c_arg__effects, c_arg__variances, c_arg__moderators, c_arg__method, c_arg__fit_intercept, c_arg__knha, c_arg__truncate_knha_at_1, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_MetaRegressionHandle_predict__impl(SEXP self__, SEXP c_arg__moderators) {
    SEXP res = savvy_MetaRegressionHandle_predict__ffi(self__, c_arg__moderators);
    return handle_result(res);
}

SEXP savvy_MetaRegressionHandle_results__impl(SEXP self__) {
    SEXP res = savvy_MetaRegressionHandle_results__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MiceResultHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__m, SEXP c_arg__max_iter, SEXP c_arg__seed, SEXP c_arg__method, SEXP c_arg__pmm_donors, SEXP c_arg__pmm_match_type, SEXP c_arg__rf_n_trees, SEXP c_arg__rf_min_leaf, SEXP c_arg__visit_sequence, SEXP c_arg__column_method_cols, SEXP c_arg__column_method_names, SEXP c_arg__predictor_matrix, SEXP c_arg__custom_visit_order) {
    SEXP res = savvy_MiceResultHandle_fit__ffi(c_arg__x, c_arg__m, c_arg__max_iter, c_arg__seed, c_arg__method, c_arg__pmm_donors, c_arg__pmm_match_type, c_arg__rf_n_trees, c_arg__rf_min_leaf, c_arg__visit_sequence, c_arg__column_method_cols, c_arg__column_method_names, c_arg__predictor_matrix, c_arg__custom_visit_order);
    return handle_result(res);
}

SEXP savvy_MiceResultHandle_impute_new_data__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__seed) {
    SEXP res = savvy_MiceResultHandle_impute_new_data__ffi(self__, c_arg__x_new, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_MiceResultHandle_imputed_datasets__impl(SEXP self__) {
    SEXP res = savvy_MiceResultHandle_imputed_datasets__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MiceResultHandle_meta__impl(SEXP self__) {
    SEXP res = savvy_MiceResultHandle_meta__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MiceResultHandle_missing_counts__impl(SEXP self__) {
    SEXP res = savvy_MiceResultHandle_missing_counts__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MiceResultHandle_trace__impl(SEXP self__) {
    SEXP res = savvy_MiceResultHandle_trace__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MidasHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x_hf, SEXP c_arg__weight, SEXP c_arg__degree, SEXP c_arg__include_intercept, SEXP c_arg__max_iter, SEXP c_arg__z_lf, SEXP c_arg__hac_lags) {
    SEXP res = savvy_MidasHandle_fit__ffi(c_arg__y, c_arg__x_hf, c_arg__weight, c_arg__degree, c_arg__include_intercept, c_arg__max_iter, c_arg__z_lf, c_arg__hac_lags);
    return handle_result(res);
}

SEXP savvy_MidasHandle_predict__impl(SEXP self__, SEXP c_arg__x_hf, SEXP c_arg__z_lf) {
    SEXP res = savvy_MidasHandle_predict__ffi(self__, c_arg__x_hf, c_arg__z_lf);
    return handle_result(res);
}

SEXP savvy_MidasHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_MidasHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MirtHandle_details__impl(SEXP self__) {
    SEXP res = savvy_MirtHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MirtHandle_fit__impl(SEXP c_arg__responses, SEXP c_arg__n_factors, SEXP c_arg__algorithm, SEXP c_arg__estimate_factor_cov, SEXP c_arg__rasch_fixed_slope, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__mhrm_burnin, SEXP c_arg__mhrm_iter, SEXP c_arg__mhrm_avg, SEXP c_arg__mhrm_step_power, SEXP c_arg__seed, SEXP c_arg__item_types, SEXP c_arg__n_quad, SEXP c_arg__factor_mask, SEXP c_arg__guessing_prior) {
    SEXP res = savvy_MirtHandle_fit__ffi(c_arg__responses, c_arg__n_factors, c_arg__algorithm, c_arg__estimate_factor_cov, c_arg__rasch_fixed_slope, c_arg__max_iter, c_arg__tol, c_arg__mhrm_burnin, c_arg__mhrm_iter, c_arg__mhrm_avg, c_arg__mhrm_step_power, c_arg__seed, c_arg__item_types, c_arg__n_quad, c_arg__factor_mask, c_arg__guessing_prior);
    return handle_result(res);
}

SEXP savvy_MirtHandle_item_fit_s_chi2__impl(SEXP self__, SEXP c_arg__responses) {
    SEXP res = savvy_MirtHandle_item_fit_s_chi2__ffi(self__, c_arg__responses);
    return handle_result(res);
}

SEXP savvy_MirtHandle_item_information__impl(SEXP self__, SEXP c_arg__item_idx, SEXP c_arg__theta) {
    SEXP res = savvy_MirtHandle_item_information__ffi(self__, c_arg__item_idx, c_arg__theta);
    return handle_result(res);
}

SEXP savvy_MirtHandle_item_probs__impl(SEXP self__, SEXP c_arg__item_idx, SEXP c_arg__theta) {
    SEXP res = savvy_MirtHandle_item_probs__ffi(self__, c_arg__item_idx, c_arg__theta);
    return handle_result(res);
}

SEXP savvy_MirtHandle_m2_fit__impl(SEXP self__, SEXP c_arg__responses) {
    SEXP res = savvy_MirtHandle_m2_fit__ffi(self__, c_arg__responses);
    return handle_result(res);
}

SEXP savvy_MirtHandle_score_eap__impl(SEXP self__, SEXP c_arg__responses) {
    SEXP res = savvy_MirtHandle_score_eap__ffi(self__, c_arg__responses);
    return handle_result(res);
}

SEXP savvy_MirtHandle_score_map__impl(SEXP self__, SEXP c_arg__responses) {
    SEXP res = savvy_MirtHandle_score_map__ffi(self__, c_arg__responses);
    return handle_result(res);
}

SEXP savvy_MirtHandle_score_mle__impl(SEXP self__, SEXP c_arg__responses) {
    SEXP res = savvy_MirtHandle_score_mle__ffi(self__, c_arg__responses);
    return handle_result(res);
}

SEXP savvy_MirtHandle_test_information__impl(SEXP self__, SEXP c_arg__theta) {
    SEXP res = savvy_MirtHandle_test_information__ffi(self__, c_arg__theta);
    return handle_result(res);
}

SEXP savvy_MixedLogitHandle_fit__impl(SEXP c_arg__x_rand, SEXP c_arg__choices, SEXP c_arg__n_alts, SEXP c_arg__correlated, SEXP c_arg__n_draws, SEXP c_arg__drop_init, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__alpha, SEXP c_arg__x_fixed, SEXP c_arg__individual_ids, SEXP c_arg__random_dists, SEXP c_arg__scramble_seed, SEXP c_arg__fixed_names, SEXP c_arg__rand_names) {
    SEXP res = savvy_MixedLogitHandle_fit__ffi(c_arg__x_rand, c_arg__choices, c_arg__n_alts, c_arg__correlated, c_arg__n_draws, c_arg__drop_init, c_arg__max_iter, c_arg__grad_tol, c_arg__alpha, c_arg__x_fixed, c_arg__individual_ids, c_arg__random_dists, c_arg__scramble_seed, c_arg__fixed_names, c_arg__rand_names);
    return handle_result(res);
}

SEXP savvy_MixedLogitHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x_rand_new, SEXP c_arg__x_fixed_new) {
    SEXP res = savvy_MixedLogitHandle_predict_proba__ffi(self__, c_arg__x_rand_new, c_arg__x_fixed_new);
    return handle_result(res);
}

SEXP savvy_MixedLogitHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_MixedLogitHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MixedLogitHandle_wtp__impl(SEXP self__, SEXP c_arg__price_type, SEXP c_arg__price_index) {
    SEXP res = savvy_MixedLogitHandle_wtp__ffi(self__, c_arg__price_type, c_arg__price_index);
    return handle_result(res);
}

SEXP savvy_MixtureCureHandle_fit__impl(SEXP c_arg__x_latency, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__latency, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__n_boot, SEXP c_arg__seed, SEXP c_arg__level, SEXP c_arg__z_incidence) {
    SEXP res = savvy_MixtureCureHandle_fit__ffi(c_arg__x_latency, c_arg__time, c_arg__event, c_arg__latency, c_arg__max_iter, c_arg__tol, c_arg__n_boot, c_arg__seed, c_arg__level, c_arg__z_incidence);
    return handle_result(res);
}

SEXP savvy_MixtureCureHandle_info__impl(SEXP self__) {
    SEXP res = savvy_MixtureCureHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MixtureCureHandle_predict_incidence__impl(SEXP self__, SEXP c_arg__z_incidence) {
    SEXP res = savvy_MixtureCureHandle_predict_incidence__ffi(self__, c_arg__z_incidence);
    return handle_result(res);
}

SEXP savvy_MixtureCureHandle_predict_latency_survival__impl(SEXP self__, SEXP c_arg__x_latency, SEXP c_arg__times) {
    SEXP res = savvy_MixtureCureHandle_predict_latency_survival__ffi(self__, c_arg__x_latency, c_arg__times);
    return handle_result(res);
}

SEXP savvy_MixtureCureHandle_predict_survival__impl(SEXP self__, SEXP c_arg__x_latency, SEXP c_arg__z_incidence, SEXP c_arg__times) {
    SEXP res = savvy_MixtureCureHandle_predict_survival__ffi(self__, c_arg__x_latency, c_arg__z_incidence, c_arg__times);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_new__impl(void) {
    SEXP res = savvy_ModelTableHandle_new__ffi();
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_aft__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_aft__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_cox__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_cox__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_feglm__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_feglm__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_fenegbin__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_fenegbin__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_feols__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_feols__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_glm__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_glm__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_iv__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_iv__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_push_ols__impl(SEXP self__, SEXP c_arg__handle) {
    SEXP res = savvy_ModelTableHandle_push_ols__ffi(self__, c_arg__handle);
    return handle_result(res);
}

SEXP savvy_ModelTableHandle_render__impl(SEXP self__, SEXP c_arg__fmt, SEXP c_arg__stars, SEXP c_arg__uncertainty, SEXP c_arg__digits, SEXP c_arg__intercept_pos, SEXP c_arg__fe_display, SEXP c_arg__names, SEXP c_arg__title, SEXP c_arg__keep, SEXP c_arg__drop, SEXP c_arg__rename_keys, SEXP c_arg__rename_vals, SEXP c_arg__notes) {
    SEXP res = savvy_ModelTableHandle_render__ffi(self__, c_arg__fmt, c_arg__stars, c_arg__uncertainty, c_arg__digits, c_arg__intercept_pos, c_arg__fe_display, c_arg__names, c_arg__title, c_arg__keep, c_arg__drop, c_arg__rename_keys, c_arg__rename_vals, c_arg__notes);
    return handle_result(res);
}

SEXP savvy_MultiStateAjHandle_cov_at__impl(SEXP self__, SEXP c_arg__t) {
    SEXP res = savvy_MultiStateAjHandle_cov_at__ffi(self__, c_arg__t);
    return handle_result(res);
}

SEXP savvy_MultiStateAjHandle_fit__impl(SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__from_state, SEXP c_arg__to_state, SEXP c_arg__n_states, SEXP c_arg__transitions, SEXP c_arg__start_time, SEXP c_arg__weights, SEXP c_arg__state_names) {
    SEXP res = savvy_MultiStateAjHandle_fit__ffi(c_arg__subject_id, c_arg__start, c_arg__stop, c_arg__from_state, c_arg__to_state, c_arg__n_states, c_arg__transitions, c_arg__start_time, c_arg__weights, c_arg__state_names);
    return handle_result(res);
}

SEXP savvy_MultiStateAjHandle_info__impl(SEXP self__) {
    SEXP res = savvy_MultiStateAjHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MultiStateAjHandle_rmst__impl(SEXP self__, SEXP c_arg__tau, SEXP c_arg__level) {
    SEXP res = savvy_MultiStateAjHandle_rmst__ffi(self__, c_arg__tau, c_arg__level);
    return handle_result(res);
}

SEXP savvy_MultiStateAjHandle_state_occupation__impl(SEXP self__, SEXP c_arg__initial_probs, SEXP c_arg__t) {
    SEXP res = savvy_MultiStateAjHandle_state_occupation__ffi(self__, c_arg__initial_probs, c_arg__t);
    return handle_result(res);
}

SEXP savvy_MultiStateAjHandle_std_error_at__impl(SEXP self__, SEXP c_arg__t) {
    SEXP res = savvy_MultiStateAjHandle_std_error_at__ffi(self__, c_arg__t);
    return handle_result(res);
}

SEXP savvy_MultiStateAjHandle_transition_prob_at__impl(SEXP self__, SEXP c_arg__t) {
    SEXP res = savvy_MultiStateAjHandle_transition_prob_at__ffi(self__, c_arg__t);
    return handle_result(res);
}

SEXP savvy_MultiStateCoxHandle_fit__impl(SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__from_state, SEXP c_arg__to_state, SEXP c_arg__x, SEXP c_arg__n_states, SEXP c_arg__transitions, SEXP c_arg__mode, SEXP c_arg__ties, SEXP c_arg__level, SEXP c_arg__l1_ratio, SEXP c_arg__penalizer, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__weights, SEXP c_arg__col_names, SEXP c_arg__state_names) {
    SEXP res = savvy_MultiStateCoxHandle_fit__ffi(c_arg__subject_id, c_arg__start, c_arg__stop, c_arg__from_state, c_arg__to_state, c_arg__x, c_arg__n_states, c_arg__transitions, c_arg__mode, c_arg__ties, c_arg__level, c_arg__l1_ratio, c_arg__penalizer, c_arg__max_iter, c_arg__tol, c_arg__weights, c_arg__col_names, c_arg__state_names);
    return handle_result(res);
}

SEXP savvy_MultiStateCoxHandle_info__impl(SEXP self__) {
    SEXP res = savvy_MultiStateCoxHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_MultiStateCoxHandle_predict_transition_probs__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__s, SEXP c_arg__t) {
    SEXP res = savvy_MultiStateCoxHandle_predict_transition_probs__ffi(self__, c_arg__x_new, c_arg__s, c_arg__t);
    return handle_result(res);
}

SEXP savvy_NaturalSplineBasisHandle_details__impl(SEXP self__) {
    SEXP res = savvy_NaturalSplineBasisHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_NaturalSplineBasisHandle_eval__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_NaturalSplineBasisHandle_eval__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_NaturalSplineBasisHandle_eval_second_deriv__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_NaturalSplineBasisHandle_eval_second_deriv__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_NaturalSplineBasisHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__df, SEXP c_arg__include_intercept) {
    SEXP res = savvy_NaturalSplineBasisHandle_fit__ffi(c_arg__x, c_arg__df, c_arg__include_intercept);
    return handle_result(res);
}

SEXP savvy_NelsonAalenHandle_cumhaz_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_NelsonAalenHandle_cumhaz_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_NelsonAalenHandle_fit__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_NelsonAalenHandle_fit__ffi(c_arg__time, c_arg__event, c_arg__level, c_arg__missing, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_NelsonAalenHandle_table__impl(SEXP self__) {
    SEXP res = savvy_NelsonAalenHandle_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_NestedLogitHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__choices, SEXP c_arg__nests, SEXP c_arg__single_lambda, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__alpha, SEXP c_arg__col_names) {
    SEXP res = savvy_NestedLogitHandle_fit__ffi(c_arg__x, c_arg__choices, c_arg__nests, c_arg__single_lambda, c_arg__max_iter, c_arg__grad_tol, c_arg__alpha, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_NestedLogitHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_NestedLogitHandle_predict_proba__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_NestedLogitHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_NestedLogitHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_NlmeHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__func, SEXP c_arg__beta_init, SEXP c_arg__q_random, SEXP c_arg__method, SEXP c_arg__reml, SEXP c_arg__cov_structure, SEXP c_arg__max_iter, SEXP c_arg__pnls_max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__jac, SEXP c_arg__cov_rank, SEXP c_arg__time_coords, SEXP c_arg__param_names) {
    SEXP res = savvy_NlmeHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__func, c_arg__beta_init, c_arg__q_random, c_arg__method, c_arg__reml, c_arg__cov_structure, c_arg__max_iter, c_arg__pnls_max_iter, c_arg__tol, c_arg__alpha, c_arg__jac, c_arg__cov_rank, c_arg__time_coords, c_arg__param_names);
    return handle_result(res);
}

SEXP savvy_NlmeHandle_predict_conditional__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__groups_new, SEXP c_arg__func) {
    SEXP res = savvy_NlmeHandle_predict_conditional__ffi(self__, c_arg__x_new, c_arg__groups_new, c_arg__func);
    return handle_result(res);
}

SEXP savvy_NlmeHandle_predict_fixed__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__func) {
    SEXP res = savvy_NlmeHandle_predict_fixed__ffi(self__, c_arg__x_new, c_arg__func);
    return handle_result(res);
}

SEXP savvy_NlmeHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_NlmeHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_NlsHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__func, SEXP c_arg__theta_init, SEXP c_arg__vcov, SEXP c_arg__max_iter, SEXP c_arg__conv_tol, SEXP c_arg__max_gn_iter, SEXP c_arg__alpha, SEXP c_arg__jac, SEXP c_arg__weights, SEXP c_arg__lower, SEXP c_arg__upper, SEXP c_arg__param_names) {
    SEXP res = savvy_NlsHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__func, c_arg__theta_init, c_arg__vcov, c_arg__max_iter, c_arg__conv_tol, c_arg__max_gn_iter, c_arg__alpha, c_arg__jac, c_arg__weights, c_arg__lower, c_arg__upper, c_arg__param_names);
    return handle_result(res);
}

SEXP savvy_NlsHandle_predict__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__func, SEXP c_arg__se_fit, SEXP c_arg__alpha, SEXP c_arg__jac, SEXP c_arg__weights_new) {
    SEXP res = savvy_NlsHandle_predict__ffi(self__, c_arg__x_new, c_arg__func, c_arg__se_fit, c_arg__alpha, c_arg__jac, c_arg__weights_new);
    return handle_result(res);
}

SEXP savvy_NlsHandle_profile_confint__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__func, SEXP c_arg__alpha, SEXP c_arg__jac) {
    SEXP res = savvy_NlsHandle_profile_confint__ffi(self__, c_arg__x, c_arg__y, c_arg__func, c_arg__alpha, c_arg__jac);
    return handle_result(res);
}

SEXP savvy_NlsHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_NlsHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_NonParamDmlHandle_details__impl(SEXP self__) {
    SEXP res = savvy_NonParamDmlHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_NonParamDmlHandle_effect__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_NonParamDmlHandle_effect__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_NonParamDmlHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__model_final, SEXP c_arg__n_folds, SEXP c_arg__min_t_tilde_tol, SEXP c_arg__seed, SEXP c_arg__w_controls) {
    SEXP res = savvy_NonParamDmlHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x_het, c_arg__model_y, c_arg__model_t, c_arg__model_final, c_arg__n_folds, c_arg__min_t_tilde_tol, c_arg__seed, c_arg__w_controls);
    return handle_result(res);
}

SEXP savvy_NonconvexHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__penalty, SEXP c_arg__lam, SEXP c_arg__loss, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__lla_steps, SEXP c_arg__tol, SEXP c_arg__gamma) {
    SEXP res = savvy_NonconvexHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__penalty, c_arg__lam, c_arg__loss, c_arg__method, c_arg__alpha, c_arg__fit_intercept, c_arg__max_iter, c_arg__lla_steps, c_arg__tol, c_arg__gamma);
    return handle_result(res);
}

SEXP savvy_NonconvexHandle_fit_cv__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__penalty, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__loss, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__lla_steps, SEXP c_arg__tol, SEXP c_arg__gamma, SEXP c_arg__lambdas) {
    SEXP res = savvy_NonconvexHandle_fit_cv__ffi(c_arg__x, c_arg__y, c_arg__penalty, c_arg__n_folds, c_arg__seed, c_arg__loss, c_arg__method, c_arg__alpha, c_arg__fit_intercept, c_arg__max_iter, c_arg__lla_steps, c_arg__tol, c_arg__gamma, c_arg__lambdas);
    return handle_result(res);
}

SEXP savvy_NonconvexHandle_fit_path__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__penalty, SEXP c_arg__n_lambdas, SEXP c_arg__loss, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__lla_steps, SEXP c_arg__tol, SEXP c_arg__gamma, SEXP c_arg__lambdas) {
    SEXP res = savvy_NonconvexHandle_fit_path__ffi(c_arg__x, c_arg__y, c_arg__penalty, c_arg__n_lambdas, c_arg__loss, c_arg__method, c_arg__alpha, c_arg__fit_intercept, c_arg__max_iter, c_arg__lla_steps, c_arg__tol, c_arg__gamma, c_arg__lambdas);
    return handle_result(res);
}

SEXP savvy_NonconvexHandle_predict__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__linear, SEXP c_arg__which, SEXP c_arg__path_index) {
    SEXP res = savvy_NonconvexHandle_predict__ffi(self__, c_arg__x_new, c_arg__linear, c_arg__which, c_arg__path_index);
    return handle_result(res);
}

SEXP savvy_NonconvexHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_NonconvexHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_NonlinearGmmHandle_c_test__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__suspect_moment_indices, SEXP c_arg__moments_fn, SEXP c_arg__jac_fn) {
    SEXP res = savvy_NonlinearGmmHandle_c_test__ffi(self__, c_arg__data, c_arg__suspect_moment_indices, c_arg__moments_fn, c_arg__jac_fn);
    return handle_result(res);
}

SEXP savvy_NonlinearGmmHandle_fit__impl(SEXP c_arg__data, SEXP c_arg__moments_fn, SEXP c_arg__theta_init, SEXP c_arg__weighting, SEXP c_arg__moment_cov, SEXP c_arg__centered_moment_cov, SEXP c_arg__efficient_vcov, SEXP c_arg__iterated_max_iter, SEXP c_arg__iterated_tol, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level, SEXP c_arg__n_moments, SEXP c_arg__clusters, SEXP c_arg__newey_west_lags, SEXP c_arg__init_weight, SEXP c_arg__jac_fn, SEXP c_arg__param_names) {
    SEXP res = savvy_NonlinearGmmHandle_fit__ffi(c_arg__data, c_arg__moments_fn, c_arg__theta_init, c_arg__weighting, c_arg__moment_cov, c_arg__centered_moment_cov, c_arg__efficient_vcov, c_arg__iterated_max_iter, c_arg__iterated_tol, c_arg__max_iter, c_arg__tol, c_arg__level, c_arg__n_moments, c_arg__clusters, c_arg__newey_west_lags, c_arg__init_weight, c_arg__jac_fn, c_arg__param_names);
    return handle_result(res);
}

SEXP savvy_NonlinearGmmHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_NonlinearGmmHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OdeSolutionHandle_details__impl(SEXP self__) {
    SEXP res = savvy_OdeSolutionHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OdeSolutionHandle_eval__impl(SEXP self__, SEXP c_arg__t) {
    SEXP res = savvy_OdeSolutionHandle_eval__ffi(self__, c_arg__t);
    return handle_result(res);
}

SEXP savvy_OdeSolutionHandle_solve__impl(SEXP c_arg__rhs, SEXP c_arg__t0, SEXP c_arg__y0, SEXP c_arg__theta, SEXP c_arg__t_obs, SEXP c_arg__abs_tol, SEXP c_arg__rel_tol, SEXP c_arg__max_steps, SEXP c_arg__min_step, SEXP c_arg__safety, SEXP c_arg__fac_min, SEXP c_arg__fac_max, SEXP c_arg__init_step, SEXP c_arg__max_step) {
    SEXP res = savvy_OdeSolutionHandle_solve__ffi(c_arg__rhs, c_arg__t0, c_arg__y0, c_arg__theta, c_arg__t_obs, c_arg__abs_tol, c_arg__rel_tol, c_arg__max_steps, c_arg__min_step, c_arg__safety, c_arg__fac_min, c_arg__fac_max, c_arg__init_step, c_arg__max_step);
    return handle_result(res);
}

SEXP savvy_OlsHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_coef_table__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat) {
    SEXP res = savvy_OlsHandle_coef_table__ffi(self__, c_arg__level, c_arg__vcov_type, c_arg__lags, c_arg__cluster, c_arg__small_sample_correction, c_arg__x_mat);
    return handle_result(res);
}

SEXP savvy_OlsHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_confint__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat) {
    SEXP res = savvy_OlsHandle_confint__ffi(self__, c_arg__level, c_arg__vcov_type, c_arg__lags, c_arg__cluster, c_arg__small_sample_correction, c_arg__x_mat);
    return handle_result(res);
}

SEXP savvy_OlsHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_OlsHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__vcov, c_arg__missing, c_arg__lags, c_arg__cluster, c_arg__small_sample_correction, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_OlsHandle_fit_matrix__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__col_names, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_OlsHandle_fit_matrix__ffi(c_arg__x, c_arg__y, c_arg__vcov, c_arg__missing, c_arg__col_names, c_arg__lags, c_arg__cluster, c_arg__small_sample_correction, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_OlsHandle_fitted__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_predict_df__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__interval, SEXP c_arg__level) {
    SEXP res = savvy_OlsHandle_predict_df__ffi(self__, c_arg__newdata, c_arg__interval, c_arg__level);
    return handle_result(res);
}

SEXP savvy_OlsHandle_predict_matrix__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__interval, SEXP c_arg__level) {
    SEXP res = savvy_OlsHandle_predict_matrix__ffi(self__, c_arg__x_new, c_arg__interval, c_arg__level);
    return handle_result(res);
}

SEXP savvy_OlsHandle_residuals__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_residuals__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_summary_text__impl(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat) {
    SEXP res = savvy_OlsHandle_summary_text__ffi(self__, c_arg__vcov_type, c_arg__lags, c_arg__cluster, c_arg__small_sample_correction, c_arg__x_mat);
    return handle_result(res);
}

SEXP savvy_OlsHandle_vcov_matrix__impl(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__small_sample_correction, SEXP c_arg__x_mat) {
    SEXP res = savvy_OlsHandle_vcov_matrix__ffi(self__, c_arg__vcov_type, c_arg__lags, c_arg__cluster, c_arg__small_sample_correction, c_arg__x_mat);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_corr__impl(SEXP self__) {
    SEXP res = savvy_OnlineCovHandle_corr__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_cov__impl(SEXP self__, SEXP c_arg__ddof) {
    SEXP res = savvy_OnlineCovHandle_cov__ffi(self__, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_dim__impl(SEXP self__) {
    SEXP res = savvy_OnlineCovHandle_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_fit_one__impl(SEXP self__, SEXP c_arg__obs) {
    SEXP res = savvy_OnlineCovHandle_fit_one__ffi(self__, c_arg__obs);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_fit_slice__impl(SEXP self__, SEXP c_arg__batch) {
    SEXP res = savvy_OnlineCovHandle_fit_slice__ffi(self__, c_arg__batch);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_mean__impl(SEXP self__) {
    SEXP res = savvy_OnlineCovHandle_mean__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_merge__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_OnlineCovHandle_merge__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_OnlineCovHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineCovHandle_new__impl(SEXP c_arg__dim) {
    SEXP res = savvy_OnlineCovHandle_new__ffi(c_arg__dim);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_excess_kurtosis__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_excess_kurtosis__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_fit_one__impl(SEXP self__, SEXP c_arg__obs) {
    SEXP res = savvy_OnlineMeanVarHandle_fit_one__ffi(self__, c_arg__obs);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_fit_slice__impl(SEXP self__, SEXP c_arg__batch) {
    SEXP res = savvy_OnlineMeanVarHandle_fit_slice__ffi(self__, c_arg__batch);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_max__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_max__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_mean__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_mean__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_merge__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_OnlineMeanVarHandle_merge__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_min__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_min__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_new__impl(void) {
    SEXP res = savvy_OnlineMeanVarHandle_new__ffi();
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_skewness__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_skewness__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_std_dev__impl(SEXP self__, SEXP c_arg__ddof) {
    SEXP res = savvy_OnlineMeanVarHandle_std_dev__ffi(self__, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_sum_sq_dev__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_sum_sq_dev__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_sum_sq_uncentered__impl(SEXP self__) {
    SEXP res = savvy_OnlineMeanVarHandle_sum_sq_uncentered__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineMeanVarHandle_variance__impl(SEXP self__, SEXP c_arg__ddof) {
    SEXP res = savvy_OnlineMeanVarHandle_variance__ffi(self__, c_arg__ddof);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_design_dim__impl(SEXP self__) {
    SEXP res = savvy_OnlineOlsHandle_design_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_fit_intercept__impl(SEXP self__) {
    SEXP res = savvy_OnlineOlsHandle_fit_intercept__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_fit_one__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_OnlineOlsHandle_fit_one__ffi(self__, c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_fit_slice__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_OnlineOlsHandle_fit_slice__ffi(self__, c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_merge__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_OnlineOlsHandle_merge__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_n_features__impl(SEXP self__) {
    SEXP res = savvy_OnlineOlsHandle_n_features__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_OnlineOlsHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_new__impl(SEXP c_arg__n_features, SEXP c_arg__fit_intercept) {
    SEXP res = savvy_OnlineOlsHandle_new__ffi(c_arg__n_features, c_arg__fit_intercept);
    return handle_result(res);
}

SEXP savvy_OnlineOlsHandle_solve__impl(SEXP self__, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_OnlineOlsHandle_solve__ffi(self__, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_fit_one__impl(SEXP self__, SEXP c_arg__obs) {
    SEXP res = savvy_OnlineQrHandle_fit_one__ffi(self__, c_arg__obs);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_fit_slice__impl(SEXP self__, SEXP c_arg__batch) {
    SEXP res = savvy_OnlineQrHandle_fit_slice__ffi(self__, c_arg__batch);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_flush__impl(SEXP self__) {
    SEXP res = savvy_OnlineQrHandle_flush__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_merge__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_OnlineQrHandle_merge__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_OnlineQrHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_ncols__impl(SEXP self__) {
    SEXP res = savvy_OnlineQrHandle_ncols__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_new__impl(SEXP c_arg__ncols) {
    SEXP res = savvy_OnlineQrHandle_new__ffi(c_arg__ncols);
    return handle_result(res);
}

SEXP savvy_OnlineQrHandle_r_matrix__impl(SEXP self__) {
    SEXP res = savvy_OnlineQrHandle_r_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_OrthoIvHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_OrthoIvHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_OrthoIvHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_OrthoIvHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_effect__impl(SEXP self__, SEXP c_arg__x_het) {
    SEXP res = savvy_OrthoIvHandle_effect__ffi(self__, c_arg__x_het);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__t, SEXP c_arg__z, SEXP c_arg__x_het, SEXP c_arg__ml_y, SEXP c_arg__ml_t, SEXP c_arg__ml_z, SEXP c_arg__projection, SEXP c_arg__fit_intercept, SEXP c_arg__n_folds, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_ctrl, SEXP c_arg__clusters) {
    SEXP res = savvy_OrthoIvHandle_fit__ffi(c_arg__y, c_arg__t, c_arg__z, c_arg__x_het, c_arg__ml_y, c_arg__ml_t, c_arg__ml_z, c_arg__projection, c_arg__fit_intercept, c_arg__n_folds, c_arg__level, c_arg__seed, c_arg__w_ctrl, c_arg__clusters);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_meta__impl(SEXP self__) {
    SEXP res = savvy_OrthoIvHandle_meta__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_OrthoIvHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OrthoIvHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_OrthoIvHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_P2QuantileHandle_fit_one__impl(SEXP self__, SEXP c_arg__obs) {
    SEXP res = savvy_P2QuantileHandle_fit_one__ffi(self__, c_arg__obs);
    return handle_result(res);
}

SEXP savvy_P2QuantileHandle_fit_slice__impl(SEXP self__, SEXP c_arg__batch) {
    SEXP res = savvy_P2QuantileHandle_fit_slice__ffi(self__, c_arg__batch);
    return handle_result(res);
}

SEXP savvy_P2QuantileHandle_merge__impl(SEXP self__, SEXP c_arg__other) {
    SEXP res = savvy_P2QuantileHandle_merge__ffi(self__, c_arg__other);
    return handle_result(res);
}

SEXP savvy_P2QuantileHandle_n_obs__impl(SEXP self__) {
    SEXP res = savvy_P2QuantileHandle_n_obs__ffi(self__);
    return handle_result(res);
}

SEXP savvy_P2QuantileHandle_new__impl(SEXP c_arg__q) {
    SEXP res = savvy_P2QuantileHandle_new__ffi(c_arg__q);
    return handle_result(res);
}

SEXP savvy_P2QuantileHandle_quantile__impl(SEXP self__) {
    SEXP res = savvy_P2QuantileHandle_quantile__ffi(self__);
    return handle_result(res);
}

SEXP savvy_P2QuantileHandle_target_q__impl(SEXP self__) {
    SEXP res = savvy_P2QuantileHandle_target_q__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PaceHandle_fit__impl(SEXP c_arg__subjects_list, SEXP c_arg__grid_size, SEXP c_arg__variance_explained, SEXP c_arg__mean_n_basis, SEXP c_arg__cov_n_basis, SEXP c_arg__grid, SEXP c_arg__n_components) {
    SEXP res = savvy_PaceHandle_fit__ffi(c_arg__subjects_list, c_arg__grid_size, c_arg__variance_explained, c_arg__mean_n_basis, c_arg__cov_n_basis, c_arg__grid, c_arg__n_components);
    return handle_result(res);
}

SEXP savvy_PaceHandle_predict_subject__impl(SEXP self__, SEXP c_arg__times, SEXP c_arg__values) {
    SEXP res = savvy_PaceHandle_predict_subject__ffi(self__, c_arg__times, c_arg__values);
    return handle_result(res);
}

SEXP savvy_PaceHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_PaceHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PanelFeolsMultiHandle_fit_multi__impl(SEXP c_arg__ys, SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_PanelFeolsMultiHandle_fit_multi__ffi(c_arg__ys, c_arg__x, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__fe_groups, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_PanelFeolsMultiHandle_get__impl(SEXP self__, SEXP c_arg__idx) {
    SEXP res = savvy_PanelFeolsMultiHandle_get__ffi(self__, c_arg__idx);
    return handle_result(res);
}

SEXP savvy_PanelFeolsMultiHandle_len__impl(SEXP self__) {
    SEXP res = savvy_PanelFeolsMultiHandle_len__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PanelPreparedFeolsHandle_fit_outcome__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__vcov, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_PanelPreparedFeolsHandle_fit_outcome__ffi(self__, c_arg__y, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__vcov, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_PanelPreparedFeolsHandle_fit_outcomes__impl(SEXP self__, SEXP c_arg__ys, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__vcov, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_PanelPreparedFeolsHandle_fit_outcomes__ffi(self__, c_arg__ys, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__vcov, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_PanelPreparedFeolsHandle_info__impl(SEXP self__) {
    SEXP res = savvy_PanelPreparedFeolsHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PanelPreparedFeolsHandle_prepare__impl(SEXP c_arg__x, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__drop_singletons, SEXP c_arg__nested_fe_dof_adjust, SEXP c_arg__hdfe_tol, SEXP c_arg__hdfe_max_iter, SEXP c_arg__level, SEXP c_arg__missing, SEXP c_arg__fe_groups, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_PanelPreparedFeolsHandle_prepare__ffi(c_arg__x, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__drop_singletons, c_arg__nested_fe_dof_adjust, c_arg__hdfe_tol, c_arg__hdfe_max_iter, c_arg__level, c_arg__missing, c_arg__fe_groups, c_arg__col_names, c_arg__cluster, c_arg__time_ids, c_arg__lags, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_PcaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_PcaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PcaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__center, SEXP c_arg__standardize, SEXP c_arg__zero_pad_rank_deficient, SEXP c_arg__missing, SEXP c_arg__n_components, SEXP c_arg__weights, SEXP c_arg__weight_type) {
    SEXP res = savvy_PcaHandle_fit__ffi(c_arg__x, c_arg__center, c_arg__standardize, c_arg__zero_pad_rank_deficient, c_arg__missing, c_arg__n_components, c_arg__weights, c_arg__weight_type);
    return handle_result(res);
}

SEXP savvy_PcaHandle_inverse_transform__impl(SEXP self__, SEXP c_arg__scores) {
    SEXP res = savvy_PcaHandle_inverse_transform__ffi(self__, c_arg__scores);
    return handle_result(res);
}

SEXP savvy_PcaHandle_transform__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_PcaHandle_transform__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_PenalizedHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_PenalizedHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_fit_lasso__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__col_names) {
    SEXP res = savvy_PenalizedHandle_fit_lasso__ffi(c_arg__x, c_arg__y, c_arg__lambda, c_arg__alpha, c_arg__fit_intercept, c_arg__non_negative, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_fit_ridge__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__fit_intercept, SEXP c_arg__non_negative, SEXP c_arg__col_names) {
    SEXP res = savvy_PenalizedHandle_fit_ridge__ffi(c_arg__x, c_arg__y, c_arg__lambda, c_arg__fit_intercept, c_arg__non_negative, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_fitted__impl(SEXP self__) {
    SEXP res = savvy_PenalizedHandle_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_predict_matrix__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_PenalizedHandle_predict_matrix__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_residuals__impl(SEXP self__) {
    SEXP res = savvy_PenalizedHandle_residuals__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PenalizedLogitLearnerHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_PenalizedLogitLearnerHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PenalizedLogitLearnerHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__n_folds, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights) {
    SEXP res = savvy_PenalizedLogitLearnerHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__alpha, c_arg__n_folds, c_arg__fit_intercept, c_arg__max_iter, c_arg__tol, c_arg__seed, c_arg__lambda, c_arg__lambdas, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_PenalizedLogitLearnerHandle_info__impl(SEXP self__) {
    SEXP res = savvy_PenalizedLogitLearnerHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PenalizedLogitLearnerHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_PenalizedLogitLearnerHandle_predict_proba__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_PlsHandle_details__impl(SEXP self__) {
    SEXP res = savvy_PlsHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PlsHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_components, SEXP c_arg__scale, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_PlsHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__n_components, c_arg__scale, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_PlsHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_PlsHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_PlsHandle_transform__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_PlsHandle_transform__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_PlsHandle_transform_y__impl(SEXP self__, SEXP c_arg__y_new) {
    SEXP res = savvy_PlsHandle_transform_y__ffi(self__, c_arg__y_new);
    return handle_result(res);
}

SEXP savvy_PolicyTreeHandle_details__impl(SEXP self__) {
    SEXP res = savvy_PolicyTreeHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PolicyTreeHandle_evaluate__impl(SEXP self__, SEXP c_arg__x_eval, SEXP c_arg__dr_scores_eval, SEXP c_arg__level) {
    SEXP res = savvy_PolicyTreeHandle_evaluate__ffi(self__, c_arg__x_eval, c_arg__dr_scores_eval, c_arg__level);
    return handle_result(res);
}

SEXP savvy_PolicyTreeHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__dr_scores, SEXP c_arg__max_depth, SEXP c_arg__min_leaf_size, SEXP c_arg__max_thresholds) {
    SEXP res = savvy_PolicyTreeHandle_fit__ffi(c_arg__x, c_arg__dr_scores, c_arg__max_depth, c_arg__min_leaf_size, c_arg__max_thresholds);
    return handle_result(res);
}

SEXP savvy_PolicyTreeHandle_predict_action__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_PolicyTreeHandle_predict_action__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_PolyStateHandle_details__impl(SEXP self__) {
    SEXP res = savvy_PolyStateHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PolyStateHandle_eval__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_PolyStateHandle_eval__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_PolyStateHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__degree, SEXP c_arg__raw) {
    SEXP res = savvy_PolyStateHandle_fit__ffi(c_arg__x, c_arg__degree, c_arg__raw);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_conf_high__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_conf_high__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_conf_low__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_conf_low__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_confint__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_confint__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_estimates__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_estimates__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_metadata__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_metadata__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_n_rows__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_n_rows__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_p_values__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_p_values__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_row_names__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_row_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_statistics__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_statistics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_std_errors__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_std_errors__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_tidy_list__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_tidy_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostResultHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_PostResultHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_avg_comparisons__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__contrast, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__shift, SEXP c_arg__by, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset) {
    SEXP res = savvy_PostTargetHandle_avg_comparisons__ffi(self__, c_arg__newdata, c_arg__variable, c_arg__contrast, c_arg__scale, c_arg__missing, c_arg__conf_level, c_arg__null_value, c_arg__shift, c_arg__by, c_arg__weights, c_arg__weight_type, c_arg__dist, c_arg__df, c_arg__equivalence, c_arg__offset);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_avg_predictions__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__by, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset) {
    SEXP res = savvy_PostTargetHandle_avg_predictions__ffi(self__, c_arg__newdata, c_arg__scale, c_arg__missing, c_arg__conf_level, c_arg__null_value, c_arg__by, c_arg__weights, c_arg__weight_type, c_arg__dist, c_arg__df, c_arg__equivalence, c_arg__offset);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_avg_slopes__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__kind, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__by, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset) {
    SEXP res = savvy_PostTargetHandle_avg_slopes__ffi(self__, c_arg__newdata, c_arg__variable, c_arg__kind, c_arg__scale, c_arg__missing, c_arg__conf_level, c_arg__null_value, c_arg__by, c_arg__weights, c_arg__weight_type, c_arg__dist, c_arg__df, c_arg__equivalence, c_arg__offset);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_comparisons__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__contrast, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__shift, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset, SEXP c_arg__compute_vcov) {
    SEXP res = savvy_PostTargetHandle_comparisons__ffi(self__, c_arg__newdata, c_arg__variable, c_arg__contrast, c_arg__scale, c_arg__missing, c_arg__conf_level, c_arg__null_value, c_arg__shift, c_arg__weights, c_arg__weight_type, c_arg__dist, c_arg__df, c_arg__equivalence, c_arg__offset, c_arg__compute_vcov);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_datagrid__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__mode, SEXP c_arg__missing, SEXP c_arg__return_weights, SEXP c_arg__overrides, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__categorical_columns) {
    SEXP res = savvy_PostTargetHandle_datagrid__ffi(self__, c_arg__data, c_arg__mode, c_arg__missing, c_arg__return_weights, c_arg__overrides, c_arg__weights, c_arg__weight_type, c_arg__categorical_columns);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_aft__impl(SEXP c_arg__handle) {
    SEXP res = savvy_PostTargetHandle_from_aft__ffi(c_arg__handle);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_cox__impl(SEXP c_arg__handle) {
    SEXP res = savvy_PostTargetHandle_from_cox__ffi(c_arg__handle);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_feglm__impl(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_PostTargetHandle_from_feglm__ffi(c_arg__handle, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_fenegbin__impl(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_PostTargetHandle_from_fenegbin__ffi(c_arg__handle, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_feols__impl(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__lags) {
    SEXP res = savvy_PostTargetHandle_from_feols__ffi(c_arg__handle, c_arg__vcov, c_arg__hac_kernel, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__cluster, c_arg__time_ids, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_glm__impl(SEXP c_arg__handle) {
    SEXP res = savvy_PostTargetHandle_from_glm__ffi(c_arg__handle);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_iv__impl(SEXP c_arg__handle) {
    SEXP res = savvy_PostTargetHandle_from_iv__ffi(c_arg__handle);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_ols__impl(SEXP c_arg__handle, SEXP c_arg__vcov, SEXP c_arg__hac_kernel, SEXP c_arg__lags, SEXP c_arg__cluster, SEXP c_arg__time_ids, SEXP c_arg__small_sample_correction, SEXP c_arg__clip_psd, SEXP c_arg__x_mat) {
    SEXP res = savvy_PostTargetHandle_from_ols__ffi(c_arg__handle, c_arg__vcov, c_arg__hac_kernel, c_arg__lags, c_arg__cluster, c_arg__time_ids, c_arg__small_sample_correction, c_arg__clip_psd, c_arg__x_mat);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_from_post__impl(SEXP c_arg__handle) {
    SEXP res = savvy_PostTargetHandle_from_post__ffi(c_arg__handle);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_hypotheses__impl(SEXP self__, SEXP c_arg__expressions, SEXP c_arg__conf_level, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence) {
    SEXP res = savvy_PostTargetHandle_hypotheses__ffi(self__, c_arg__expressions, c_arg__conf_level, c_arg__dist, c_arg__df, c_arg__equivalence);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_predictions__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset, SEXP c_arg__compute_vcov) {
    SEXP res = savvy_PostTargetHandle_predictions__ffi(self__, c_arg__newdata, c_arg__scale, c_arg__missing, c_arg__conf_level, c_arg__null_value, c_arg__weights, c_arg__weight_type, c_arg__dist, c_arg__df, c_arg__equivalence, c_arg__offset, c_arg__compute_vcov);
    return handle_result(res);
}

SEXP savvy_PostTargetHandle_slopes__impl(SEXP self__, SEXP c_arg__newdata, SEXP c_arg__variable, SEXP c_arg__kind, SEXP c_arg__scale, SEXP c_arg__missing, SEXP c_arg__conf_level, SEXP c_arg__null_value, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__dist, SEXP c_arg__df, SEXP c_arg__equivalence, SEXP c_arg__offset, SEXP c_arg__compute_vcov) {
    SEXP res = savvy_PostTargetHandle_slopes__ffi(self__, c_arg__newdata, c_arg__variable, c_arg__kind, c_arg__scale, c_arg__missing, c_arg__conf_level, c_arg__null_value, c_arg__weights, c_arg__weight_type, c_arg__dist, c_arg__df, c_arg__equivalence, c_arg__offset, c_arg__compute_vcov);
    return handle_result(res);
}

SEXP savvy_ProbabilisticPcaHandle_covariance__impl(SEXP self__) {
    SEXP res = savvy_ProbabilisticPcaHandle_covariance__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ProbabilisticPcaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_ProbabilisticPcaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ProbabilisticPcaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__n_components) {
    SEXP res = savvy_ProbabilisticPcaHandle_fit__ffi(c_arg__x, c_arg__n_components);
    return handle_result(res);
}

SEXP savvy_ProbabilisticPcaHandle_transform__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_ProbabilisticPcaHandle_transform__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_QdaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_QdaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_QdaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__class_labels, SEXP c_arg__reg_param) {
    SEXP res = savvy_QdaHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__class_labels, c_arg__reg_param);
    return handle_result(res);
}

SEXP savvy_QdaHandle_predict__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_QdaHandle_predict__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_QdaHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_QdaHandle_predict_proba__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_QuasiseparableGp1dHandle_details__impl(SEXP self__) {
    SEXP res = savvy_QuasiseparableGp1dHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_QuasiseparableGp1dHandle_fit__impl(SEXP c_arg__t, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__fit_mean, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__log_param_bounds) {
    SEXP res = savvy_QuasiseparableGp1dHandle_fit__ffi(c_arg__t, c_arg__y, c_arg__kernel, c_arg__noise_variance, c_arg__optimize_hyperparams, c_arg__optimize_noise, c_arg__fit_mean, c_arg__max_iter, c_arg__grad_tol, c_arg__log_param_bounds);
    return handle_result(res);
}

SEXP savvy_QuasiseparableGp1dHandle_kernel__impl(SEXP self__) {
    SEXP res = savvy_QuasiseparableGp1dHandle_kernel__ffi(self__);
    return handle_result(res);
}

SEXP savvy_QuasiseparableGp1dHandle_predict__impl(SEXP self__, SEXP c_arg__t_star) {
    SEXP res = savvy_QuasiseparableGp1dHandle_predict__ffi(self__, c_arg__t_star);
    return handle_result(res);
}

SEXP savvy_QuasiseparableGp1dHandle_summary__impl(SEXP self__) {
    SEXP res = savvy_QuasiseparableGp1dHandle_summary__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RLearnerHandle_details__impl(SEXP self__) {
    SEXP res = savvy_RLearnerHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RLearnerHandle_effect__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_RLearnerHandle_effect__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_RLearnerHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__model_tau, SEXP c_arg__n_folds, SEXP c_arg__seed) {
    SEXP res = savvy_RLearnerHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__model_y, c_arg__model_t, c_arg__model_tau, c_arg__n_folds, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_RScorerHandle_details__impl(SEXP self__) {
    SEXP res = savvy_RScorerHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RScorerHandle_paired_diff_se__impl(SEXP self__, SEXP c_arg__m1, SEXP c_arg__m2) {
    SEXP res = savvy_RScorerHandle_paired_diff_se__ffi(self__, c_arg__m1, c_arg__m2);
    return handle_result(res);
}

SEXP savvy_RScorerHandle_score__impl(SEXP c_arg__y, SEXP c_arg__t, SEXP c_arg__x, SEXP c_arg__candidate_cates, SEXP c_arg__ml_y, SEXP c_arg__ml_t, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__names) {
    SEXP res = savvy_RScorerHandle_score__ffi(c_arg__y, c_arg__t, c_arg__x, c_arg__candidate_cates, c_arg__ml_y, c_arg__ml_t, c_arg__n_folds, c_arg__seed, c_arg__names);
    return handle_result(res);
}

SEXP savvy_RScorerHandle_softmax_weights__impl(SEXP self__, SEXP c_arg__eta) {
    SEXP res = savvy_RScorerHandle_softmax_weights__ffi(self__, c_arg__eta);
    return handle_result(res);
}

SEXP savvy_RScorerHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_RScorerHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomForestClfHandle_feature_importances__impl(SEXP self__) {
    SEXP res = savvy_RandomForestClfHandle_feature_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomForestClfHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__max_depth, SEXP c_arg__min_samples_leaf, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__criterion, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights) {
    SEXP res = savvy_RandomForestClfHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__n_trees, c_arg__max_depth, c_arg__min_samples_leaf, c_arg__sample_fraction, c_arg__honesty, c_arg__criterion, c_arg__seed, c_arg__max_features, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_RandomForestClfHandle_info__impl(SEXP self__) {
    SEXP res = savvy_RandomForestClfHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomForestClfHandle_oob_predictions__impl(SEXP self__) {
    SEXP res = savvy_RandomForestClfHandle_oob_predictions__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomForestClfHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_RandomForestClfHandle_predict_proba__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_RandomForestRegHandle_feature_importances__impl(SEXP self__) {
    SEXP res = savvy_RandomForestRegHandle_feature_importances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomForestRegHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__n_trees, SEXP c_arg__max_depth, SEXP c_arg__min_samples_leaf, SEXP c_arg__sample_fraction, SEXP c_arg__honesty, SEXP c_arg__seed, SEXP c_arg__max_features, SEXP c_arg__weights) {
    SEXP res = savvy_RandomForestRegHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__n_trees, c_arg__max_depth, c_arg__min_samples_leaf, c_arg__sample_fraction, c_arg__honesty, c_arg__seed, c_arg__max_features, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_RandomForestRegHandle_info__impl(SEXP self__) {
    SEXP res = savvy_RandomForestRegHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomForestRegHandle_oob_predictions__impl(SEXP self__) {
    SEXP res = savvy_RandomForestRegHandle_oob_predictions__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomForestRegHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_RandomForestRegHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_RandomizedPcaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_RandomizedPcaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RandomizedPcaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__n_components, SEXP c_arg__n_oversamples, SEXP c_arg__n_power_iter, SEXP c_arg__seed) {
    SEXP res = savvy_RandomizedPcaHandle_fit__ffi(c_arg__x, c_arg__n_components, c_arg__n_oversamples, c_arg__n_power_iter, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_RandomizedPcaHandle_inverse_transform__impl(SEXP self__, SEXP c_arg__scores) {
    SEXP res = savvy_RandomizedPcaHandle_inverse_transform__ffi(self__, c_arg__scores);
    return handle_result(res);
}

SEXP savvy_RandomizedPcaHandle_transform__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_RandomizedPcaHandle_transform__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_RecurrentEventHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_RecurrentEventHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RecurrentEventHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_RecurrentEventHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_RecurrentEventHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__subject_id, SEXP c_arg__start, SEXP c_arg__stop, SEXP c_arg__event, SEXP c_arg__method, SEXP c_arg__stratum_specific_coefs, SEXP c_arg__ties, SEXP c_arg__level, SEXP c_arg__l1_ratio, SEXP c_arg__penalizer, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__max_order, SEXP c_arg__weights, SEXP c_arg__weight_type, SEXP c_arg__col_names) {
    SEXP res = savvy_RecurrentEventHandle_fit__ffi(c_arg__x, c_arg__subject_id, c_arg__start, c_arg__stop, c_arg__event, c_arg__method, c_arg__stratum_specific_coefs, c_arg__ties, c_arg__level, c_arg__l1_ratio, c_arg__penalizer, c_arg__max_iter, c_arg__tol, c_arg__max_order, c_arg__weights, c_arg__weight_type, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_RecurrentEventHandle_info__impl(SEXP self__) {
    SEXP res = savvy_RecurrentEventHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RecurrentEventHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_RecurrentEventHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_from_design__impl(SEXP c_arg__design, SEXP c_arg__method, SEXP c_arg__rho, SEXP c_arg__n_replicates, SEXP c_arg__seed) {
    SEXP res = savvy_ReplicateDesignHandle_from_design__ffi(c_arg__design, c_arg__method, c_arg__rho, c_arg__n_replicates, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_from_weights__impl(SEXP c_arg__weights, SEXP c_arg__rep_weights, SEXP c_arg__scale, SEXP c_arg__mse, SEXP c_arg__rscales, SEXP c_arg__df) {
    SEXP res = savvy_ReplicateDesignHandle_from_weights__ffi(c_arg__weights, c_arg__rep_weights, c_arg__scale, c_arg__mse, c_arg__rscales, c_arg__df);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_subset_domain__impl(SEXP self__, SEXP c_arg__mask) {
    SEXP res = savvy_ReplicateDesignHandle_subset_domain__ffi(self__, c_arg__mask);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_svy_glm__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__nb_alpha, SEXP c_arg__tweedie_power, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__alpha, SEXP c_arg__link, SEXP c_arg__link_power, SEXP c_arg__offset, SEXP c_arg__col_names) {
    SEXP res = savvy_ReplicateDesignHandle_svy_glm__ffi(self__, c_arg__x, c_arg__y, c_arg__family, c_arg__nb_alpha, c_arg__tweedie_power, c_arg__max_iter, c_arg__tol, c_arg__alpha, c_arg__link, c_arg__link_power, c_arg__offset, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_svy_mean__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_ReplicateDesignHandle_svy_mean__ffi(self__, c_arg__y, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_svy_ratio__impl(SEXP self__, SEXP c_arg__numerator, SEXP c_arg__denominator, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_ReplicateDesignHandle_svy_ratio__ffi(self__, c_arg__numerator, c_arg__denominator, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_svy_total__impl(SEXP self__, SEXP c_arg__y, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_ReplicateDesignHandle_svy_total__ffi(self__, c_arg__y, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_ReplicateDesignHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_with_df__impl(SEXP self__, SEXP c_arg__df) {
    SEXP res = savvy_ReplicateDesignHandle_with_df__ffi(self__, c_arg__df);
    return handle_result(res);
}

SEXP savvy_ReplicateDesignHandle_with_mse__impl(SEXP self__, SEXP c_arg__mse) {
    SEXP res = savvy_ReplicateDesignHandle_with_mse__ffi(self__, c_arg__mse);
    return handle_result(res);
}

SEXP savvy_RidgeLearnerHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_RidgeLearnerHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RidgeLearnerHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__criterion, SEXP c_arg__fit_intercept, SEXP c_arg__lambda, SEXP c_arg__lambdas, SEXP c_arg__weights) {
    SEXP res = savvy_RidgeLearnerHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__criterion, c_arg__fit_intercept, c_arg__lambda, c_arg__lambdas, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_RidgeLearnerHandle_info__impl(SEXP self__) {
    SEXP res = savvy_RidgeLearnerHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RidgeLearnerHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_RidgeLearnerHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_RoystonParmarHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_RoystonParmarHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_RoystonParmarHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_RoystonParmarHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_fit__impl(SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__df, SEXP c_arg__scale, SEXP c_arg__level, SEXP c_arg__x, SEXP c_arg__col_names) {
    SEXP res = savvy_RoystonParmarHandle_fit__ffi(c_arg__time, c_arg__event, c_arg__df, c_arg__scale, c_arg__level, c_arg__x, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_predict_hazard__impl(SEXP self__, SEXP c_arg__times, SEXP c_arg__x_new) {
    SEXP res = savvy_RoystonParmarHandle_predict_hazard__ffi(self__, c_arg__times, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_predict_survival__impl(SEXP self__, SEXP c_arg__times, SEXP c_arg__x_new) {
    SEXP res = savvy_RoystonParmarHandle_predict_survival__ffi(self__, c_arg__times, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_RoystonParmarHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RoystonParmarHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_RoystonParmarHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RsfHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__n_trees, SEXP c_arg__min_node_size, SEXP c_arg__min_events, SEXP c_arg__min_child_events, SEXP c_arg__split_rule, SEXP c_arg__split_search, SEXP c_arg__n_split, SEXP c_arg__sample_mode, SEXP c_arg__subsample_fraction, SEXP c_arg__seed, SEXP c_arg__compute_vimp, SEXP c_arg__max_depth, SEXP c_arg__mtry) {
    SEXP res = savvy_RsfHandle_fit__ffi(c_arg__x, c_arg__time, c_arg__event, c_arg__n_trees, c_arg__min_node_size, c_arg__min_events, c_arg__min_child_events, c_arg__split_rule, c_arg__split_search, c_arg__n_split, c_arg__sample_mode, c_arg__subsample_fraction, c_arg__seed, c_arg__compute_vimp, c_arg__max_depth, c_arg__mtry);
    return handle_result(res);
}

SEXP savvy_RsfHandle_info__impl(SEXP self__) {
    SEXP res = savvy_RsfHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_RsfHandle_permutation_vimp__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event) {
    SEXP res = savvy_RsfHandle_permutation_vimp__ffi(self__, c_arg__x, c_arg__time, c_arg__event);
    return handle_result(res);
}

SEXP savvy_RsfHandle_predict_chf__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__times) {
    SEXP res = savvy_RsfHandle_predict_chf__ffi(self__, c_arg__x_new, c_arg__times);
    return handle_result(res);
}

SEXP savvy_RsfHandle_predict_risk__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_RsfHandle_predict_risk__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_RsfHandle_predict_survival__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__times) {
    SEXP res = savvy_RsfHandle_predict_survival__ffi(self__, c_arg__x_new, c_arg__times);
    return handle_result(res);
}

SEXP savvy_SLearnerHandle_ate__impl(SEXP self__) {
    SEXP res = savvy_SLearnerHandle_ate__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SLearnerHandle_effect__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_SLearnerHandle_effect__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_SLearnerHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_overall, SEXP c_arg__seed) {
    SEXP res = savvy_SLearnerHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__model_overall, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_SharedFrailtyHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_SharedFrailtyHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SharedFrailtyHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_SharedFrailtyHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_SharedFrailtyHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__time, SEXP c_arg__event, SEXP c_arg__clusters, SEXP c_arg__dist, SEXP c_arg__ties, SEXP c_arg__n_quad, SEXP c_arg__use_ghq, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__level, SEXP c_arg__col_names) {
    SEXP res = savvy_SharedFrailtyHandle_fit__ffi(c_arg__x, c_arg__time, c_arg__event, c_arg__clusters, c_arg__dist, c_arg__ties, c_arg__n_quad, c_arg__use_ghq, c_arg__max_iter, c_arg__tol, c_arg__level, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SharedFrailtyHandle_info__impl(SEXP self__) {
    SEXP res = savvy_SharedFrailtyHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SharedFrailtyHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_SharedFrailtyHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SmcAbcHandle_details__impl(SEXP self__) {
    SEXP res = savvy_SmcAbcHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SmcAbcHandle_idata__impl(SEXP self__) {
    SEXP res = savvy_SmcAbcHandle_idata__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SmcAbcHandle_sample__impl(SEXP c_arg__dim, SEXP c_arg__observed_summary, SEXP c_arg__sample_prior, SEXP c_arg__log_prior, SEXP c_arg__simulate, SEXP c_arg__n_chains, SEXP c_arg__n_particles, SEXP c_arg__n_replicates, SEXP c_arg__ess_reduction_factor, SEXP c_arg__resample_threshold, SEXP c_arg__eps_target, SEXP c_arg__n_rejuvenation_steps, SEXP c_arg__min_accept_rate, SEXP c_arg__max_stages, SEXP c_arg__distance, SEXP c_arg__use_mad, SEXP c_arg__kernel, SEXP c_arg__seed, SEXP c_arg__param_names, SEXP c_arg__distance_scales, SEXP c_arg__distance_cov) {
    SEXP res = savvy_SmcAbcHandle_sample__ffi(c_arg__dim, c_arg__observed_summary, c_arg__sample_prior, c_arg__log_prior, c_arg__simulate, c_arg__n_chains, c_arg__n_particles, c_arg__n_replicates, c_arg__ess_reduction_factor, c_arg__resample_threshold, c_arg__eps_target, c_arg__n_rejuvenation_steps, c_arg__min_accept_rate, c_arg__max_stages, c_arg__distance, c_arg__use_mad, c_arg__kernel, c_arg__seed, c_arg__param_names, c_arg__distance_scales, c_arg__distance_cov);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_dim__impl(SEXP self__) {
    SEXP res = savvy_SobolSequenceHandle_dim__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_fast_forward__impl(SEXP self__, SEXP c_arg__n) {
    SEXP res = savvy_SobolSequenceHandle_fast_forward__ffi(self__, c_arg__n);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_generate__impl(SEXP self__, SEXP c_arg__n) {
    SEXP res = savvy_SobolSequenceHandle_generate__ffi(self__, c_arg__n);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_generate_pow2__impl(SEXP self__, SEXP c_arg__m) {
    SEXP res = savvy_SobolSequenceHandle_generate_pow2__ffi(self__, c_arg__m);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_index__impl(SEXP self__) {
    SEXP res = savvy_SobolSequenceHandle_index__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_new__impl(SEXP c_arg__dim, SEXP c_arg__scramble, SEXP c_arg__seed) {
    SEXP res = savvy_SobolSequenceHandle_new__ffi(c_arg__dim, c_arg__scramble, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_next_point__impl(SEXP self__) {
    SEXP res = savvy_SobolSequenceHandle_next_point__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SobolSequenceHandle_reset__impl(SEXP self__) {
    SEXP res = savvy_SobolSequenceHandle_reset__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SofrHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__functional_list, SEXP c_arg__family, SEXP c_arg__method, SEXP c_arg__alpha, SEXP c_arg__n_sim_draws, SEXP c_arg__seed, SEXP c_arg__max_iter, SEXP c_arg__scalar_x, SEXP c_arg__link, SEXP c_arg__link_power) {
    SEXP res = savvy_SofrHandle_fit__ffi(c_arg__y, c_arg__functional_list, c_arg__family, c_arg__method, c_arg__alpha, c_arg__n_sim_draws, c_arg__seed, c_arg__max_iter, c_arg__scalar_x, c_arg__link, c_arg__link_power);
    return handle_result(res);
}

SEXP savvy_SofrHandle_predict__impl(SEXP self__, SEXP c_arg__functional_mats, SEXP c_arg__response_scale, SEXP c_arg__scalar_x) {
    SEXP res = savvy_SofrHandle_predict__ffi(self__, c_arg__functional_mats, c_arg__response_scale, c_arg__scalar_x);
    return handle_result(res);
}

SEXP savvy_SofrHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_SofrHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseGpHandle_details__impl(SEXP self__) {
    SEXP res = savvy_SparseGpHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseGpHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__kernel, SEXP c_arg__method, SEXP c_arg__n_inducing, SEXP c_arg__noise_variance, SEXP c_arg__optimize_hyperparams, SEXP c_arg__optimize_noise, SEXP c_arg__optimize_inducing, SEXP c_arg__fit_mean, SEXP c_arg__jitter, SEXP c_arg__max_iter, SEXP c_arg__grad_tol, SEXP c_arg__seed, SEXP c_arg__inducing_points, SEXP c_arg__log_param_bounds) {
    SEXP res = savvy_SparseGpHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__kernel, c_arg__method, c_arg__n_inducing, c_arg__noise_variance, c_arg__optimize_hyperparams, c_arg__optimize_noise, c_arg__optimize_inducing, c_arg__fit_mean, c_arg__jitter, c_arg__max_iter, c_arg__grad_tol, c_arg__seed, c_arg__inducing_points, c_arg__log_param_bounds);
    return handle_result(res);
}

SEXP savvy_SparseGpHandle_kernel__impl(SEXP self__) {
    SEXP res = savvy_SparseGpHandle_kernel__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseGpHandle_predict__impl(SEXP self__, SEXP c_arg__x_star) {
    SEXP res = savvy_SparseGpHandle_predict__ffi(self__, c_arg__x_star);
    return handle_result(res);
}

SEXP savvy_SparseGpHandle_predict_cov__impl(SEXP self__, SEXP c_arg__x_star) {
    SEXP res = savvy_SparseGpHandle_predict_cov__ffi(self__, c_arg__x_star);
    return handle_result(res);
}

SEXP savvy_SparseGpHandle_summary__impl(SEXP self__) {
    SEXP res = savvy_SparseGpHandle_summary__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseGroupLassoHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__lam, SEXP c_arg__alpha, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__group_weights) {
    SEXP res = savvy_SparseGroupLassoHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__lam, c_arg__alpha, c_arg__loss, c_arg__fit_intercept, c_arg__max_iter, c_arg__tol, c_arg__group_weights);
    return handle_result(res);
}

SEXP savvy_SparseGroupLassoHandle_fit_cv__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_folds, SEXP c_arg__seed, SEXP c_arg__alpha, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights) {
    SEXP res = savvy_SparseGroupLassoHandle_fit_cv__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__n_folds, c_arg__seed, c_arg__alpha, c_arg__loss, c_arg__fit_intercept, c_arg__max_iter, c_arg__tol, c_arg__lambdas, c_arg__group_weights);
    return handle_result(res);
}

SEXP savvy_SparseGroupLassoHandle_fit_path__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__groups, SEXP c_arg__n_lambdas, SEXP c_arg__alpha, SEXP c_arg__loss, SEXP c_arg__fit_intercept, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__group_weights) {
    SEXP res = savvy_SparseGroupLassoHandle_fit_path__ffi(c_arg__x, c_arg__y, c_arg__groups, c_arg__n_lambdas, c_arg__alpha, c_arg__loss, c_arg__fit_intercept, c_arg__max_iter, c_arg__tol, c_arg__lambdas, c_arg__group_weights);
    return handle_result(res);
}

SEXP savvy_SparseGroupLassoHandle_predict__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__linear, SEXP c_arg__which, SEXP c_arg__path_index) {
    SEXP res = savvy_SparseGroupLassoHandle_predict__ffi(self__, c_arg__x_new, c_arg__linear, c_arg__which, c_arg__path_index);
    return handle_result(res);
}

SEXP savvy_SparseGroupLassoHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_SparseGroupLassoHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_SparseLinearDmlHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_SparseLinearDmlHandle_coef_table__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_confint__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_SparseLinearDmlHandle_confint__ffi(self__, c_arg__level);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_SparseLinearDmlHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x_het, SEXP c_arg__model_y, SEXP c_arg__model_t, SEXP c_arg__n_folds, SEXP c_arg__fit_intercept, SEXP c_arg__debiased_folds, SEXP c_arg__level, SEXP c_arg__seed, SEXP c_arg__w_controls, SEXP c_arg__lambda_init, SEXP c_arg__lambda_nodewise) {
    SEXP res = savvy_SparseLinearDmlHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x_het, c_arg__model_y, c_arg__model_t, c_arg__n_folds, c_arg__fit_intercept, c_arg__debiased_folds, c_arg__level, c_arg__seed, c_arg__w_controls, c_arg__lambda_init, c_arg__lambda_nodewise);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_lasso_coef__impl(SEXP self__) {
    SEXP res = savvy_SparseLinearDmlHandle_lasso_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_predict_effect__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__se_fit, SEXP c_arg__level) {
    SEXP res = savvy_SparseLinearDmlHandle_predict_effect__ffi(self__, c_arg__x_new, c_arg__se_fit, c_arg__level);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_SparseLinearDmlHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparseLinearDmlHandle_vcov_matrix__impl(SEXP self__) {
    SEXP res = savvy_SparseLinearDmlHandle_vcov_matrix__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparsePcaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_SparsePcaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SparsePcaHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__n_components, SEXP c_arg__alpha, SEXP c_arg__max_iter, SEXP c_arg__tol) {
    SEXP res = savvy_SparsePcaHandle_fit__ffi(c_arg__x, c_arg__n_components, c_arg__alpha, c_arg__max_iter, c_arg__tol);
    return handle_result(res);
}

SEXP savvy_SparsePcaHandle_transform__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_SparsePcaHandle_transform__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_SpatialEmpiricalVariogramHandle_compute__impl(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__n_bins, SEXP c_arg__estimator, SEXP c_arg__max_dist) {
    SEXP res = savvy_SpatialEmpiricalVariogramHandle_compute__ffi(c_arg__coords, c_arg__z, c_arg__n_bins, c_arg__estimator, c_arg__max_dist);
    return handle_result(res);
}

SEXP savvy_SpatialEmpiricalVariogramHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialEmpiricalVariogramHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_from_range_and_sigma__impl(SEXP c_arg__mesh, SEXP c_arg__range, SEXP c_arg__marginal_std) {
    SEXP res = savvy_SpatialFemSpdeHandle_from_range_and_sigma__ffi(c_arg__mesh, c_arg__range, c_arg__marginal_std);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_log_det__impl(SEXP self__) {
    SEXP res = savvy_SpatialFemSpdeHandle_log_det__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_new__impl(SEXP c_arg__mesh, SEXP c_arg__kappa, SEXP c_arg__tau) {
    SEXP res = savvy_SpatialFemSpdeHandle_new__ffi(c_arg__mesh, c_arg__kappa, c_arg__tau);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_posterior__impl(SEXP self__, SEXP c_arg__obs_points, SEXP c_arg__y, SEXP c_arg__noise_var) {
    SEXP res = savvy_SpatialFemSpdeHandle_posterior__ffi(self__, c_arg__obs_points, c_arg__y, c_arg__noise_var);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_precision_lower_csc__impl(SEXP self__) {
    SEXP res = savvy_SpatialFemSpdeHandle_precision_lower_csc__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_prior_variances__impl(SEXP self__) {
    SEXP res = savvy_SpatialFemSpdeHandle_prior_variances__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialFemSpdeHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialFemSpdeHandle_with_params__impl(SEXP self__, SEXP c_arg__kappa, SEXP c_arg__tau) {
    SEXP res = savvy_SpatialFemSpdeHandle_with_params__ffi(self__, c_arg__kappa, c_arg__tau);
    return handle_result(res);
}

SEXP savvy_SpatialGmHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__method, SEXP c_arg__robust, SEXP c_arg__w_lags, SEXP c_arg__alpha, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialGmHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__weights, c_arg__method, c_arg__robust, c_arg__w_lags, c_arg__alpha, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialGmHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__method, SEXP c_arg__robust, SEXP c_arg__w_lags, SEXP c_arg__missing, SEXP c_arg__alpha) {
    SEXP res = savvy_SpatialGmHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__weights, c_arg__method, c_arg__robust, c_arg__w_lags, c_arg__missing, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_SpatialGmHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_SpatialGmHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_SpatialGmHandle_predict_with_weights__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights) {
    SEXP res = savvy_SpatialGmHandle_predict_with_weights__ffi(self__, c_arg__x, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_SpatialGmHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SpatialGmHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SpatialGmHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialGmHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialGwrHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bandwidth, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialGwrHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__coords, c_arg__kernel, c_arg__adaptive, c_arg__criterion, c_arg__sigma_mode, c_arg__alpha, c_arg__tol, c_arg__max_iter, c_arg__bandwidth, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialGwrHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__missing, SEXP c_arg__alpha, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bandwidth) {
    SEXP res = savvy_SpatialGwrHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__coords, c_arg__kernel, c_arg__adaptive, c_arg__criterion, c_arg__sigma_mode, c_arg__missing, c_arg__alpha, c_arg__tol, c_arg__max_iter, c_arg__bandwidth);
    return handle_result(res);
}

SEXP savvy_SpatialGwrHandle_predict__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__coords_new) {
    SEXP res = savvy_SpatialGwrHandle_predict__ffi(self__, c_arg__x_new, c_arg__coords_new);
    return handle_result(res);
}

SEXP savvy_SpatialGwrHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialGwrHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialMesh2dHandle_barycentric_locate__impl(SEXP self__, SEXP c_arg__point) {
    SEXP res = savvy_SpatialMesh2dHandle_barycentric_locate__ffi(self__, c_arg__point);
    return handle_result(res);
}

SEXP savvy_SpatialMesh2dHandle_from_regular_grid__impl(SEXP c_arg__nx, SEXP c_arg__ny, SEXP c_arg__x_bounds, SEXP c_arg__y_bounds) {
    SEXP res = savvy_SpatialMesh2dHandle_from_regular_grid__ffi(c_arg__nx, c_arg__ny, c_arg__x_bounds, c_arg__y_bounds);
    return handle_result(res);
}

SEXP savvy_SpatialMesh2dHandle_new__impl(SEXP c_arg__vertices, SEXP c_arg__triangles) {
    SEXP res = savvy_SpatialMesh2dHandle_new__ffi(c_arg__vertices, c_arg__triangles);
    return handle_result(res);
}

SEXP savvy_SpatialMesh2dHandle_observation_matrix__impl(SEXP self__, SEXP c_arg__points) {
    SEXP res = savvy_SpatialMesh2dHandle_observation_matrix__ffi(self__, c_arg__points);
    return handle_result(res);
}

SEXP savvy_SpatialMesh2dHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialMesh2dHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialMgwrHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__convergence, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bw_tol, SEXP c_arg__alpha, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialMgwrHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__coords, c_arg__kernel, c_arg__adaptive, c_arg__criterion, c_arg__sigma_mode, c_arg__convergence, c_arg__tol, c_arg__max_iter, c_arg__bw_tol, c_arg__alpha, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialMgwrHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__coords, SEXP c_arg__kernel, SEXP c_arg__adaptive, SEXP c_arg__criterion, SEXP c_arg__sigma_mode, SEXP c_arg__convergence, SEXP c_arg__missing, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__bw_tol, SEXP c_arg__alpha) {
    SEXP res = savvy_SpatialMgwrHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__coords, c_arg__kernel, c_arg__adaptive, c_arg__criterion, c_arg__sigma_mode, c_arg__convergence, c_arg__missing, c_arg__tol, c_arg__max_iter, c_arg__bw_tol, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_SpatialMgwrHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialMgwrHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialOrdinaryKrigingHandle_fit__impl(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__variogram) {
    SEXP res = savvy_SpatialOrdinaryKrigingHandle_fit__ffi(c_arg__coords, c_arg__z, c_arg__variogram);
    return handle_result(res);
}

SEXP savvy_SpatialOrdinaryKrigingHandle_loo_cv__impl(SEXP self__) {
    SEXP res = savvy_SpatialOrdinaryKrigingHandle_loo_cv__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialOrdinaryKrigingHandle_predict__impl(SEXP self__, SEXP c_arg__query_coords) {
    SEXP res = savvy_SpatialOrdinaryKrigingHandle_predict__ffi(self__, c_arg__query_coords);
    return handle_result(res);
}

SEXP savvy_SpatialOrdinaryKrigingHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialOrdinaryKrigingHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialSarHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialSarHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__weights, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialSarHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes) {
    SEXP res = savvy_SpatialSarHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__weights, c_arg__missing, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes);
    return handle_result(res);
}

SEXP savvy_SpatialSarHandle_impacts__impl(SEXP self__, SEXP c_arg__weights, SEXP c_arg__n_sim, SEXP c_arg__seed, SEXP c_arg__alpha) {
    SEXP res = savvy_SpatialSarHandle_impacts__ffi(self__, c_arg__weights, c_arg__n_sim, c_arg__seed, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_SpatialSarHandle_predict__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights) {
    SEXP res = savvy_SpatialSarHandle_predict__ffi(self__, c_arg__x, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_SpatialSarHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SpatialSarHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SpatialSarHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialSarHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__w_lag, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialSararHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__w_lag, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__w_lag, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes) {
    SEXP res = savvy_SpatialSararHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__w_lag, c_arg__missing, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_fit_formula_with_w_err__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__w_lag, SEXP c_arg__w_err, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes) {
    SEXP res = savvy_SpatialSararHandle_fit_formula_with_w_err__ffi(c_arg__formula, c_arg__data, c_arg__w_lag, c_arg__w_err, c_arg__missing, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_fit_with_w_err__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__w_lag, SEXP c_arg__w_err, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialSararHandle_fit_with_w_err__ffi(c_arg__y, c_arg__x, c_arg__w_lag, c_arg__w_err, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_impacts__impl(SEXP self__, SEXP c_arg__w_lag, SEXP c_arg__n_sim, SEXP c_arg__seed, SEXP c_arg__alpha) {
    SEXP res = savvy_SpatialSararHandle_impacts__ffi(self__, c_arg__w_lag, c_arg__n_sim, c_arg__seed, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_predict__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__w_lag) {
    SEXP res = savvy_SpatialSararHandle_predict__ffi(self__, c_arg__x, c_arg__w_lag);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SpatialSararHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SpatialSararHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialSararHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialSdmHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialSdmHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__weights, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialSdmHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes) {
    SEXP res = savvy_SpatialSdmHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__weights, c_arg__missing, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes);
    return handle_result(res);
}

SEXP savvy_SpatialSdmHandle_impacts__impl(SEXP self__, SEXP c_arg__weights, SEXP c_arg__n_sim, SEXP c_arg__seed, SEXP c_arg__alpha) {
    SEXP res = savvy_SpatialSdmHandle_impacts__ffi(self__, c_arg__weights, c_arg__n_sim, c_arg__seed, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_SpatialSdmHandle_predict__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights) {
    SEXP res = savvy_SpatialSdmHandle_predict__ffi(self__, c_arg__x, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_SpatialSdmHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SpatialSdmHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SpatialSdmHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialSdmHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialSemHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialSemHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__weights, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialSemHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__log_det, SEXP c_arg__tol, SEXP c_arg__max_iter, SEXP c_arg__alpha, SEXP c_arg__hutchinson_probes, SEXP c_arg__seed, SEXP c_arg__log_det_order, SEXP c_arg__log_det_probes) {
    SEXP res = savvy_SpatialSemHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__weights, c_arg__missing, c_arg__log_det, c_arg__tol, c_arg__max_iter, c_arg__alpha, c_arg__hutchinson_probes, c_arg__seed, c_arg__log_det_order, c_arg__log_det_probes);
    return handle_result(res);
}

SEXP savvy_SpatialSemHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_SpatialSemHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_SpatialSemHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SpatialSemHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SpatialSemHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialSemHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialSlxHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__weights, SEXP c_arg__alpha, SEXP c_arg__col_names) {
    SEXP res = savvy_SpatialSlxHandle_fit__ffi(c_arg__y, c_arg__x, c_arg__weights, c_arg__alpha, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_SpatialSlxHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__weights, SEXP c_arg__missing, SEXP c_arg__alpha) {
    SEXP res = savvy_SpatialSlxHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__weights, c_arg__missing, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_SpatialSlxHandle_predict__impl(SEXP self__, SEXP c_arg__x, SEXP c_arg__weights) {
    SEXP res = savvy_SpatialSlxHandle_predict__ffi(self__, c_arg__x, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_SpatialSlxHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SpatialSlxHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SpatialSlxHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialSlxHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialSpdePosteriorHandle_predict__impl(SEXP self__, SEXP c_arg__query_points) {
    SEXP res = savvy_SpatialSpdePosteriorHandle_predict__ffi(self__, c_arg__query_points);
    return handle_result(res);
}

SEXP savvy_SpatialSpdePosteriorHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialSpdePosteriorHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialUniversalKrigingHandle_fit__impl(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__drift, SEXP c_arg__variogram) {
    SEXP res = savvy_SpatialUniversalKrigingHandle_fit__ffi(c_arg__coords, c_arg__z, c_arg__drift, c_arg__variogram);
    return handle_result(res);
}

SEXP savvy_SpatialUniversalKrigingHandle_fit_polynomial__impl(SEXP c_arg__coords, SEXP c_arg__z, SEXP c_arg__degree, SEXP c_arg__variogram) {
    SEXP res = savvy_SpatialUniversalKrigingHandle_fit_polynomial__ffi(c_arg__coords, c_arg__z, c_arg__degree, c_arg__variogram);
    return handle_result(res);
}

SEXP savvy_SpatialUniversalKrigingHandle_loo_cv__impl(SEXP self__) {
    SEXP res = savvy_SpatialUniversalKrigingHandle_loo_cv__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialUniversalKrigingHandle_predict__impl(SEXP self__, SEXP c_arg__query_coords, SEXP c_arg__query_drift) {
    SEXP res = savvy_SpatialUniversalKrigingHandle_predict__ffi(self__, c_arg__query_coords, c_arg__query_drift);
    return handle_result(res);
}

SEXP savvy_SpatialUniversalKrigingHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialUniversalKrigingHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialVariogramFitHandle_correlation__impl(SEXP self__, SEXP c_arg__h) {
    SEXP res = savvy_SpatialVariogramFitHandle_correlation__ffi(self__, c_arg__h);
    return handle_result(res);
}

SEXP savvy_SpatialVariogramFitHandle_covariance__impl(SEXP self__, SEXP c_arg__h) {
    SEXP res = savvy_SpatialVariogramFitHandle_covariance__ffi(self__, c_arg__h);
    return handle_result(res);
}

SEXP savvy_SpatialVariogramFitHandle_fit__impl(SEXP c_arg__empirical, SEXP c_arg__model, SEXP c_arg__nu) {
    SEXP res = savvy_SpatialVariogramFitHandle_fit__ffi(c_arg__empirical, c_arg__model, c_arg__nu);
    return handle_result(res);
}

SEXP savvy_SpatialVariogramFitHandle_new__impl(SEXP c_arg__model, SEXP c_arg__nugget, SEXP c_arg__partial_sill, SEXP c_arg__range, SEXP c_arg__nu) {
    SEXP res = savvy_SpatialVariogramFitHandle_new__ffi(c_arg__model, c_arg__nugget, c_arg__partial_sill, c_arg__range, c_arg__nu);
    return handle_result(res);
}

SEXP savvy_SpatialVariogramFitHandle_semivariance__impl(SEXP self__, SEXP c_arg__h) {
    SEXP res = savvy_SpatialVariogramFitHandle_semivariance__ffi(self__, c_arg__h);
    return handle_result(res);
}

SEXP savvy_SpatialVariogramFitHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialVariogramFitHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_from_csr__impl(SEXP c_arg__n, SEXP c_arg__row_ptr, SEXP c_arg__col_idx, SEXP c_arg__values, SEXP c_arg__style, SEXP c_arg__island_policy) {
    SEXP res = savvy_SpatialWeightsHandle_from_csr__ffi(c_arg__n, c_arg__row_ptr, c_arg__col_idx, c_arg__values, c_arg__style, c_arg__island_policy);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_from_distance_band__impl(SEXP c_arg__coords, SEXP c_arg__d_min, SEXP c_arg__d_max, SEXP c_arg__style, SEXP c_arg__island_policy) {
    SEXP res = savvy_SpatialWeightsHandle_from_distance_band__ffi(c_arg__coords, c_arg__d_min, c_arg__d_max, c_arg__style, c_arg__island_policy);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_from_grid__impl(SEXP c_arg__nrows, SEXP c_arg__ncols, SEXP c_arg__contiguity, SEXP c_arg__style) {
    SEXP res = savvy_SpatialWeightsHandle_from_grid__ffi(c_arg__nrows, c_arg__ncols, c_arg__contiguity, c_arg__style);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_from_idw__impl(SEXP c_arg__coords, SEXP c_arg__alpha, SEXP c_arg__style, SEXP c_arg__island_policy, SEXP c_arg__cutoff, SEXP c_arg__min_dist_floor) {
    SEXP res = savvy_SpatialWeightsHandle_from_idw__ffi(c_arg__coords, c_arg__alpha, c_arg__style, c_arg__island_policy, c_arg__cutoff, c_arg__min_dist_floor);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_from_knn__impl(SEXP c_arg__coords, SEXP c_arg__k, SEXP c_arg__symmetry, SEXP c_arg__style, SEXP c_arg__island_policy) {
    SEXP res = savvy_SpatialWeightsHandle_from_knn__ffi(c_arg__coords, c_arg__k, c_arg__symmetry, c_arg__style, c_arg__island_policy);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_from_polygons__impl(SEXP c_arg__rings, SEXP c_arg__contiguity, SEXP c_arg__snap_tol, SEXP c_arg__style, SEXP c_arg__island_policy) {
    SEXP res = savvy_SpatialWeightsHandle_from_polygons__ffi(c_arg__rings, c_arg__contiguity, c_arg__snap_tol, c_arg__style, c_arg__island_policy);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_lag__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_SpatialWeightsHandle_lag__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_lag_mat__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_SpatialWeightsHandle_lag_mat__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_lag_transpose__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_SpatialWeightsHandle_lag_transpose__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_standardize__impl(SEXP self__, SEXP c_arg__style, SEXP c_arg__island_policy) {
    SEXP res = savvy_SpatialWeightsHandle_standardize__ffi(self__, c_arg__style, c_arg__island_policy);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_to_dense__impl(SEXP self__) {
    SEXP res = savvy_SpatialWeightsHandle_to_dense__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SpatialWeightsHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SpatialWeightsHandle_with_self_weights__impl(SEXP self__, SEXP c_arg__self_weight, SEXP c_arg__style) {
    SEXP res = savvy_SpatialWeightsHandle_with_self_weights__ffi(self__, c_arg__self_weight, c_arg__style);
    return handle_result(res);
}

SEXP savvy_SplineGamClfHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__seed, SEXP c_arg__lambdas, SEXP c_arg__weights) {
    SEXP res = savvy_SplineGamClfHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__basis_kind, c_arg__n_basis, c_arg__degree, c_arg__max_iter, c_arg__tol, c_arg__seed, c_arg__lambdas, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_SplineGamClfHandle_info__impl(SEXP self__) {
    SEXP res = savvy_SplineGamClfHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SplineGamClfHandle_predict_proba__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_SplineGamClfHandle_predict_proba__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_SplineGamRegHandle_fit__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__basis_kind, SEXP c_arg__n_basis, SEXP c_arg__degree, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__lambdas, SEXP c_arg__weights) {
    SEXP res = savvy_SplineGamRegHandle_fit__ffi(c_arg__x, c_arg__y, c_arg__basis_kind, c_arg__n_basis, c_arg__degree, c_arg__max_iter, c_arg__tol, c_arg__lambdas, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_SplineGamRegHandle_info__impl(SEXP self__) {
    SEXP res = savvy_SplineGamRegHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SplineGamRegHandle_predict__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_SplineGamRegHandle_predict__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_counterfactual__impl(SEXP self__, SEXP c_arg__observed_row, SEXP c_arg__columns, SEXP c_arg__int_nodes, SEXP c_arg__int_values) {
    SEXP res = savvy_StructuralCausalModelHandle_counterfactual__ffi(self__, c_arg__observed_row, c_arg__columns, c_arg__int_nodes, c_arg__int_values);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_fit__impl(SEXP self__, SEXP c_arg__data, SEXP c_arg__columns) {
    SEXP res = savvy_StructuralCausalModelHandle_fit__ffi(self__, c_arg__data, c_arg__columns);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_from_graph__impl(SEXP c_arg__graph) {
    SEXP res = savvy_StructuralCausalModelHandle_from_graph__ffi(c_arg__graph);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_intervene__impl(SEXP self__, SEXP c_arg__int_nodes, SEXP c_arg__int_values, SEXP c_arg__n_samples, SEXP c_arg__seed) {
    SEXP res = savvy_StructuralCausalModelHandle_intervene__ffi(self__, c_arg__int_nodes, c_arg__int_values, c_arg__n_samples, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_is_fitted__impl(SEXP self__) {
    SEXP res = savvy_StructuralCausalModelHandle_is_fitted__ffi(self__);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_nodes_topological__impl(SEXP self__) {
    SEXP res = savvy_StructuralCausalModelHandle_nodes_topological__ffi(self__);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_sample__impl(SEXP self__, SEXP c_arg__n_samples, SEXP c_arg__seed) {
    SEXP res = savvy_StructuralCausalModelHandle_sample__ffi(self__, c_arg__n_samples, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_set_mechanism__impl(SEXP self__, SEXP c_arg__node, SEXP c_arg__mechanism, SEXP c_arg__gbdt_n_estimators, SEXP c_arg__gbdt_max_depth, SEXP c_arg__gbdt_learning_rate, SEXP c_arg__gbdt_min_samples_leaf, SEXP c_arg__gbdt_seed) {
    SEXP res = savvy_StructuralCausalModelHandle_set_mechanism__ffi(self__, c_arg__node, c_arg__mechanism, c_arg__gbdt_n_estimators, c_arg__gbdt_max_depth, c_arg__gbdt_learning_rate, c_arg__gbdt_min_samples_leaf, c_arg__gbdt_seed);
    return handle_result(res);
}

SEXP savvy_StructuralCausalModelHandle_summary_text__impl(SEXP self__) {
    SEXP res = savvy_StructuralCausalModelHandle_summary_text__ffi(self__);
    return handle_result(res);
}

SEXP savvy_StudentTCopulaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_StudentTCopulaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_StudentTCopulaHandle_fit__impl(SEXP c_arg__u) {
    SEXP res = savvy_StudentTCopulaHandle_fit__ffi(c_arg__u);
    return handle_result(res);
}

SEXP savvy_StudentTCopulaHandle_log_pdf__impl(SEXP self__, SEXP c_arg__u) {
    SEXP res = savvy_StudentTCopulaHandle_log_pdf__ffi(self__, c_arg__u);
    return handle_result(res);
}

SEXP savvy_StudentTCopulaHandle_new_copula__impl(SEXP c_arg__corr, SEXP c_arg__df) {
    SEXP res = savvy_StudentTCopulaHandle_new_copula__ffi(c_arg__corr, c_arg__df);
    return handle_result(res);
}

SEXP savvy_StudentTCopulaHandle_sample__impl(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_StudentTCopulaHandle_sample__ffi(self__, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_StudentTCopulaHandle_total_log_likelihood__impl(SEXP self__, SEXP c_arg__u) {
    SEXP res = savvy_StudentTCopulaHandle_total_log_likelihood__ffi(self__, c_arg__u);
    return handle_result(res);
}

SEXP savvy_SurveyCoxPhHandle_predict_linear__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_SurveyCoxPhHandle_predict_linear__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_SurveyCoxPhHandle_predict_risk__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_SurveyCoxPhHandle_predict_risk__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_SurveyCoxPhHandle_to_estimate__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index) {
    SEXP res = savvy_SurveyCoxPhHandle_to_estimate__ffi(self__, c_arg__sample, c_arg__index);
    return handle_result(res);
}

SEXP savvy_SurveyCoxPhHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SurveyCoxPhHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SurveyCoxPhHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SurveyCoxPhHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_infer_linearized__impl(SEXP self__, SEXP c_arg__estimates, SEXP c_arg__scores, SEXP c_arg__alpha, SEXP c_arg__names) {
    SEXP res = savvy_SurveyDesignHandle_infer_linearized__ffi(self__, c_arg__estimates, c_arg__scores, c_arg__alpha, c_arg__names);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_new__impl(SEXP c_arg__n_obs, SEXP c_arg__nest, SEXP c_arg__lonely_psu, SEXP c_arg__ids, SEXP c_arg__strata, SEXP c_arg__stage_strata, SEXP c_arg__weights, SEXP c_arg__probs, SEXP c_arg__fpc) {
    SEXP res = savvy_SurveyDesignHandle_new__ffi(c_arg__n_obs, c_arg__nest, c_arg__lonely_psu, c_arg__ids, c_arg__strata, c_arg__stage_strata, c_arg__weights, c_arg__probs, c_arg__fpc);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_srs__impl(SEXP c_arg__n_obs, SEXP c_arg__weights) {
    SEXP res = savvy_SurveyDesignHandle_srs__ffi(c_arg__n_obs, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_subset_domain__impl(SEXP self__, SEXP c_arg__mask) {
    SEXP res = savvy_SurveyDesignHandle_subset_domain__ffi(self__, c_arg__mask);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_taylor_vcov__impl(SEXP self__, SEXP c_arg__scores) {
    SEXP res = savvy_SurveyDesignHandle_taylor_vcov__ffi(self__, c_arg__scores);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SurveyDesignHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_to_replicate__impl(SEXP self__, SEXP c_arg__method, SEXP c_arg__rho, SEXP c_arg__n_replicates, SEXP c_arg__seed) {
    SEXP res = savvy_SurveyDesignHandle_to_replicate__ffi(self__, c_arg__method, c_arg__rho, c_arg__n_replicates, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_SurveyDesignHandle_with_lonely_psu__impl(SEXP self__, SEXP c_arg__policy) {
    SEXP res = savvy_SurveyDesignHandle_with_lonely_psu__ffi(self__, c_arg__policy);
    return handle_result(res);
}

SEXP savvy_SurveyEstimateHandle_to_estimate__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index) {
    SEXP res = savvy_SurveyEstimateHandle_to_estimate__ffi(self__, c_arg__sample, c_arg__index);
    return handle_result(res);
}

SEXP savvy_SurveyEstimateHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SurveyEstimateHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SurveyEstimateHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SurveyEstimateHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SurveyGlmHandle_predict_linear__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__offset) {
    SEXP res = savvy_SurveyGlmHandle_predict_linear__ffi(self__, c_arg__x_new, c_arg__offset);
    return handle_result(res);
}

SEXP savvy_SurveyGlmHandle_predict_mean__impl(SEXP self__, SEXP c_arg__x_new, SEXP c_arg__offset) {
    SEXP res = savvy_SurveyGlmHandle_predict_mean__ffi(self__, c_arg__x_new, c_arg__offset);
    return handle_result(res);
}

SEXP savvy_SurveyGlmHandle_rao_scott_test__impl(SEXP self__, SEXP c_arg__design, SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__term_indices, SEXP c_arg__method) {
    SEXP res = savvy_SurveyGlmHandle_rao_scott_test__ffi(self__, c_arg__design, c_arg__x, c_arg__y, c_arg__term_indices, c_arg__method);
    return handle_result(res);
}

SEXP savvy_SurveyGlmHandle_to_estimate__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index) {
    SEXP res = savvy_SurveyGlmHandle_to_estimate__ffi(self__, c_arg__sample, c_arg__index);
    return handle_result(res);
}

SEXP savvy_SurveyGlmHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SurveyGlmHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SurveyGlmHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SurveyGlmHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_SurveyLinearizedHandle_linear_contrast__impl(SEXP self__, SEXP c_arg__design, SEXP c_arg__contrast, SEXP c_arg__alpha, SEXP c_arg__label) {
    SEXP res = savvy_SurveyLinearizedHandle_linear_contrast__ffi(self__, c_arg__design, c_arg__contrast, c_arg__alpha, c_arg__label);
    return handle_result(res);
}

SEXP savvy_SurveyLinearizedHandle_to_estimate__impl(SEXP self__, SEXP c_arg__sample, SEXP c_arg__index) {
    SEXP res = savvy_SurveyLinearizedHandle_to_estimate__ffi(self__, c_arg__sample, c_arg__index);
    return handle_result(res);
}

SEXP savvy_SurveyLinearizedHandle_to_estimate_vec__impl(SEXP self__, SEXP c_arg__sample) {
    SEXP res = savvy_SurveyLinearizedHandle_to_estimate_vec__ffi(self__, c_arg__sample);
    return handle_result(res);
}

SEXP savvy_SurveyLinearizedHandle_to_r__impl(SEXP self__) {
    SEXP res = savvy_SurveyLinearizedHandle_to_r__ffi(self__);
    return handle_result(res);
}

SEXP savvy_TLearnerHandle_ate__impl(SEXP self__) {
    SEXP res = savvy_TLearnerHandle_ate__ffi(self__);
    return handle_result(res);
}

SEXP savvy_TLearnerHandle_effect__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_TLearnerHandle_effect__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_TLearnerHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_0, SEXP c_arg__model_1, SEXP c_arg__seed) {
    SEXP res = savvy_TLearnerHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__model_0, c_arg__model_1, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_TbatsHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__use_arma_errors, SEXP c_arg__bias_adjust, SEXP c_arg__max_harmonics, SEXP c_arg__max_iter, SEXP c_arg__seasonal_periods, SEXP c_arg__use_box_cox, SEXP c_arg__use_trend, SEXP c_arg__use_damped_trend) {
    SEXP res = savvy_TbatsHandle_fit__ffi(c_arg__y, c_arg__use_arma_errors, c_arg__bias_adjust, c_arg__max_harmonics, c_arg__max_iter, c_arg__seasonal_periods, c_arg__use_box_cox, c_arg__use_trend, c_arg__use_damped_trend);
    return handle_result(res);
}

SEXP savvy_TbatsHandle_forecast__impl(SEXP self__, SEXP c_arg__steps, SEXP c_arg__alpha) {
    SEXP res = savvy_TbatsHandle_forecast__ffi(self__, c_arg__steps, c_arg__alpha);
    return handle_result(res);
}

SEXP savvy_TbatsHandle_to_list__impl(SEXP self__) {
    SEXP res = savvy_TbatsHandle_to_list__ffi(self__);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_from_gbdt_clf__impl(SEXP c_arg__model, SEXP c_arg__algorithm, SEXP c_arg__background) {
    SEXP res = savvy_TreeShapExplainerHandle_from_gbdt_clf__ffi(c_arg__model, c_arg__algorithm, c_arg__background);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_from_gbdt_reg__impl(SEXP c_arg__model, SEXP c_arg__algorithm, SEXP c_arg__background) {
    SEXP res = savvy_TreeShapExplainerHandle_from_gbdt_reg__ffi(c_arg__model, c_arg__algorithm, c_arg__background);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_from_gbdt_survival__impl(SEXP c_arg__model, SEXP c_arg__algorithm, SEXP c_arg__background) {
    SEXP res = savvy_TreeShapExplainerHandle_from_gbdt_survival__ffi(c_arg__model, c_arg__algorithm, c_arg__background);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_from_rf_clf__impl(SEXP c_arg__model, SEXP c_arg__algorithm) {
    SEXP res = savvy_TreeShapExplainerHandle_from_rf_clf__ffi(c_arg__model, c_arg__algorithm);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_from_rf_reg__impl(SEXP c_arg__model, SEXP c_arg__algorithm) {
    SEXP res = savvy_TreeShapExplainerHandle_from_rf_reg__ffi(c_arg__model, c_arg__algorithm);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_info__impl(SEXP self__) {
    SEXP res = savvy_TreeShapExplainerHandle_info__ffi(self__);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_shap_interaction_values__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_TreeShapExplainerHandle_shap_interaction_values__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_TreeShapExplainerHandle_shap_values__impl(SEXP self__, SEXP c_arg__x) {
    SEXP res = savvy_TreeShapExplainerHandle_shap_values__ffi(self__, c_arg__x);
    return handle_result(res);
}

SEXP savvy_TurnbullHandle_fit__impl(SEXP c_arg__left, SEXP c_arg__right, SEXP c_arg__max_iter, SEXP c_arg__tol, SEXP c_arg__use_icm, SEXP c_arg__left_open, SEXP c_arg__right_open, SEXP c_arg__weights) {
    SEXP res = savvy_TurnbullHandle_fit__ffi(c_arg__left, c_arg__right, c_arg__max_iter, c_arg__tol, c_arg__use_icm, c_arg__left_open, c_arg__right_open, c_arg__weights);
    return handle_result(res);
}

SEXP savvy_TurnbullHandle_survival_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_TurnbullHandle_survival_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_TurnbullHandle_survival_bounds_at__impl(SEXP self__, SEXP c_arg__times) {
    SEXP res = savvy_TurnbullHandle_survival_bounds_at__ffi(self__, c_arg__times);
    return handle_result(res);
}

SEXP savvy_TurnbullHandle_table__impl(SEXP self__) {
    SEXP res = savvy_TurnbullHandle_table__ffi(self__);
    return handle_result(res);
}

SEXP savvy_VineCopulaHandle_details__impl(SEXP self__) {
    SEXP res = savvy_VineCopulaHandle_details__ffi(self__);
    return handle_result(res);
}

SEXP savvy_VineCopulaHandle_fit__impl(SEXP c_arg__u, SEXP c_arg__structure, SEXP c_arg__criterion, SEXP c_arg__families) {
    SEXP res = savvy_VineCopulaHandle_fit__ffi(c_arg__u, c_arg__structure, c_arg__criterion, c_arg__families);
    return handle_result(res);
}

SEXP savvy_VineCopulaHandle_log_pdf__impl(SEXP self__, SEXP c_arg__u) {
    SEXP res = savvy_VineCopulaHandle_log_pdf__ffi(self__, c_arg__u);
    return handle_result(res);
}

SEXP savvy_VineCopulaHandle_sample__impl(SEXP self__, SEXP c_arg__n, SEXP c_arg__seed) {
    SEXP res = savvy_VineCopulaHandle_sample__ffi(self__, c_arg__n, c_arg__seed);
    return handle_result(res);
}

SEXP savvy_VineCopulaHandle_total_log_likelihood__impl(SEXP self__, SEXP c_arg__u) {
    SEXP res = savvy_VineCopulaHandle_total_log_likelihood__ffi(self__, c_arg__u);
    return handle_result(res);
}

SEXP savvy_XLearnerHandle_ate__impl(SEXP self__) {
    SEXP res = savvy_XLearnerHandle_ate__ffi(self__);
    return handle_result(res);
}

SEXP savvy_XLearnerHandle_effect__impl(SEXP self__, SEXP c_arg__x_new) {
    SEXP res = savvy_XLearnerHandle_effect__ffi(self__, c_arg__x_new);
    return handle_result(res);
}

SEXP savvy_XLearnerHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__treat, SEXP c_arg__x, SEXP c_arg__model_0, SEXP c_arg__model_1, SEXP c_arg__cate_0, SEXP c_arg__cate_1, SEXP c_arg__propensity_model, SEXP c_arg__seed) {
    SEXP res = savvy_XLearnerHandle_fit__ffi(c_arg__y, c_arg__treat, c_arg__x, c_arg__model_0, c_arg__model_1, c_arg__cate_0, c_arg__cate_1, c_arg__propensity_model, c_arg__seed);
    return handle_result(res);
}


static const R_CallMethodDef CallEntries[] = {
    {"savvy_rs_autodiff_ode_rk45_adjoint__impl", (DL_FUNC) &savvy_rs_autodiff_ode_rk45_adjoint__impl, 18},
    {"savvy_rs_autodiff_ode_rk45_forward_sens__impl", (DL_FUNC) &savvy_rs_autodiff_ode_rk45_forward_sens__impl, 18},
    {"savvy_rs_autodiff_quad_gk15__impl", (DL_FUNC) &savvy_rs_autodiff_quad_gk15__impl, 3},
    {"savvy_rs_autodiff_quad_gk15_adaptive__impl", (DL_FUNC) &savvy_rs_autodiff_quad_gk15_adaptive__impl, 6},
    {"savvy_rs_bayes_bfmi_per_chain__impl", (DL_FUNC) &savvy_rs_bayes_bfmi_per_chain__impl, 1},
    {"savvy_rs_bayes_compare_models__impl", (DL_FUNC) &savvy_rs_bayes_compare_models__impl, 4},
    {"savvy_rs_bayes_ess_adjusted_bh_test_draws__impl", (DL_FUNC) &savvy_rs_bayes_ess_adjusted_bh_test_draws__impl, 6},
    {"savvy_rs_bayes_ess_adjusted_bh_test_moments__impl", (DL_FUNC) &savvy_rs_bayes_ess_adjusted_bh_test_moments__impl, 9},
    {"savvy_rs_bayes_ess_bulk__impl", (DL_FUNC) &savvy_rs_bayes_ess_bulk__impl, 1},
    {"savvy_rs_bayes_ess_tail__impl", (DL_FUNC) &savvy_rs_bayes_ess_tail__impl, 1},
    {"savvy_rs_bayes_eti__impl", (DL_FUNC) &savvy_rs_bayes_eti__impl, 2},
    {"savvy_rs_bayes_exact_gp_lml_and_grad__impl", (DL_FUNC) &savvy_rs_bayes_exact_gp_lml_and_grad__impl, 5},
    {"savvy_rs_bayes_factor__impl", (DL_FUNC) &savvy_rs_bayes_factor__impl, 2},
    {"savvy_rs_bayes_fit_hierarchical_normal__impl", (DL_FUNC) &savvy_rs_bayes_fit_hierarchical_normal__impl, 15},
    {"savvy_rs_bayes_hdi__impl", (DL_FUNC) &savvy_rs_bayes_hdi__impl, 2},
    {"savvy_rs_bayes_hierarchical_normal_model__impl", (DL_FUNC) &savvy_rs_bayes_hierarchical_normal_model__impl, 6},
    {"savvy_rs_bayes_hsgp_rq_spectral_density_quad__impl", (DL_FUNC) &savvy_rs_bayes_hsgp_rq_spectral_density_quad__impl, 4},
    {"savvy_rs_bayes_hsgp_spectral_density__impl", (DL_FUNC) &savvy_rs_bayes_hsgp_spectral_density__impl, 5},
    {"savvy_rs_bayes_lm__impl", (DL_FUNC) &savvy_rs_bayes_lm__impl, 8},
    {"savvy_rs_bayes_logit__impl", (DL_FUNC) &savvy_rs_bayes_logit__impl, 8},
    {"savvy_rs_bayes_loo_pit__impl", (DL_FUNC) &savvy_rs_bayes_loo_pit__impl, 7},
    {"savvy_rs_bayes_loo_pit_continuous__impl", (DL_FUNC) &savvy_rs_bayes_loo_pit_continuous__impl, 4},
    {"savvy_rs_bayes_loo_pit_discrete__impl", (DL_FUNC) &savvy_rs_bayes_loo_pit_discrete__impl, 5},
    {"savvy_rs_bayes_loo_pit_discrete_cdf__impl", (DL_FUNC) &savvy_rs_bayes_loo_pit_discrete_cdf__impl, 5},
    {"savvy_rs_bayes_mcse_mean__impl", (DL_FUNC) &savvy_rs_bayes_mcse_mean__impl, 1},
    {"savvy_rs_bayes_mcse_sd__impl", (DL_FUNC) &savvy_rs_bayes_mcse_sd__impl, 1},
    {"savvy_rs_bayes_psis_loo__impl", (DL_FUNC) &savvy_rs_bayes_psis_loo__impl, 1},
    {"savvy_rs_bayes_psis_smooth_log_weights__impl", (DL_FUNC) &savvy_rs_bayes_psis_smooth_log_weights__impl, 2},
    {"savvy_rs_bayes_quasiseparable_gp1d_lml_and_grad__impl", (DL_FUNC) &savvy_rs_bayes_quasiseparable_gp1d_lml_and_grad__impl, 4},
    {"savvy_rs_bayes_rhat__impl", (DL_FUNC) &savvy_rs_bayes_rhat__impl, 1},
    {"savvy_rs_bayes_sample_discrete_gibbs__impl", (DL_FUNC) &savvy_rs_bayes_sample_discrete_gibbs__impl, 11},
    {"savvy_rs_bayes_savage_dickey_bf__impl", (DL_FUNC) &savvy_rs_bayes_savage_dickey_bf__impl, 3},
    {"savvy_rs_bayes_sbc_check__impl", (DL_FUNC) &savvy_rs_bayes_sbc_check__impl, 7},
    {"savvy_rs_bayes_sbc_from_draws__impl", (DL_FUNC) &savvy_rs_bayes_sbc_from_draws__impl, 7},
    {"savvy_rs_bayes_sbc_from_ranks__impl", (DL_FUNC) &savvy_rs_bayes_sbc_from_ranks__impl, 5},
    {"savvy_rs_bayes_sparse_gp_objective_and_grad__impl", (DL_FUNC) &savvy_rs_bayes_sparse_gp_objective_and_grad__impl, 7},
    {"savvy_rs_bayes_waic__impl", (DL_FUNC) &savvy_rs_bayes_waic__impl, 1},
    {"savvy_rs_causal_attribute_anomalies__impl", (DL_FUNC) &savvy_rs_causal_attribute_anomalies__impl, 8},
    {"savvy_rs_causal_benchmark_confounder_from_stats__impl", (DL_FUNC) &savvy_rs_causal_benchmark_confounder_from_stats__impl, 9},
    {"savvy_rs_causal_blp_test__impl", (DL_FUNC) &savvy_rs_causal_blp_test__impl, 4},
    {"savvy_rs_causal_bootstrap_refuter__impl", (DL_FUNC) &savvy_rs_causal_bootstrap_refuter__impl, 10},
    {"savvy_rs_causal_ci_test__impl", (DL_FUNC) &savvy_rs_causal_ci_test__impl, 8},
    {"savvy_rs_causal_cinelli_hazlett_sensitivity__impl", (DL_FUNC) &savvy_rs_causal_cinelli_hazlett_sensitivity__impl, 7},
    {"savvy_rs_causal_covariate_balance_smd__impl", (DL_FUNC) &savvy_rs_causal_covariate_balance_smd__impl, 3},
    {"savvy_rs_causal_crump_overlap_mask__impl", (DL_FUNC) &savvy_rs_causal_crump_overlap_mask__impl, 2},
    {"savvy_rs_causal_data_subset_refuter__impl", (DL_FUNC) &savvy_rs_causal_data_subset_refuter__impl, 11},
    {"savvy_rs_causal_distribution_change_attribution__impl", (DL_FUNC) &savvy_rs_causal_distribution_change_attribution__impl, 8},
    {"savvy_rs_causal_dml_sensitivity_bounds__impl", (DL_FUNC) &savvy_rs_causal_dml_sensitivity_bounds__impl, 14},
    {"savvy_rs_causal_dummy_outcome_refuter__impl", (DL_FUNC) &savvy_rs_causal_dummy_outcome_refuter__impl, 10},
    {"savvy_rs_causal_e_value__impl", (DL_FUNC) &savvy_rs_causal_e_value__impl, 3},
    {"savvy_rs_causal_gates_test__impl", (DL_FUNC) &savvy_rs_causal_gates_test__impl, 4},
    {"savvy_rs_causal_intrinsic_causal_influence__impl", (DL_FUNC) &savvy_rs_causal_intrinsic_causal_influence__impl, 7},
    {"savvy_rs_causal_multiplier_bootstrap__impl", (DL_FUNC) &savvy_rs_causal_multiplier_bootstrap__impl, 7},
    {"savvy_rs_causal_orientation_f1__impl", (DL_FUNC) &savvy_rs_causal_orientation_f1__impl, 2},
    {"savvy_rs_causal_placebo_treatment_refuter__impl", (DL_FUNC) &savvy_rs_causal_placebo_treatment_refuter__impl, 10},
    {"savvy_rs_causal_process_propensity__impl", (DL_FUNC) &savvy_rs_causal_process_propensity__impl, 10},
    {"savvy_rs_causal_random_common_cause_refuter__impl", (DL_FUNC) &savvy_rs_causal_random_common_cause_refuter__impl, 10},
    {"savvy_rs_causal_skeleton_f1__impl", (DL_FUNC) &savvy_rs_causal_skeleton_f1__impl, 2},
    {"savvy_rs_causal_structural_hamming_distance__impl", (DL_FUNC) &savvy_rs_causal_structural_hamming_distance__impl, 2},
    {"savvy_rs_causal_uplift_qini_autoc__impl", (DL_FUNC) &savvy_rs_causal_uplift_qini_autoc__impl, 3},
    {"savvy_rs_causal_varsortability__impl", (DL_FUNC) &savvy_rs_causal_varsortability__impl, 2},
    {"savvy_rs_dist_bijector_forward__impl", (DL_FUNC) &savvy_rs_dist_bijector_forward__impl, 5},
    {"savvy_rs_dist_bijector_inverse__impl", (DL_FUNC) &savvy_rs_dist_bijector_inverse__impl, 5},
    {"savvy_rs_dist_chisq_cdf__impl", (DL_FUNC) &savvy_rs_dist_chisq_cdf__impl, 3},
    {"savvy_rs_dist_chisq_pdf__impl", (DL_FUNC) &savvy_rs_dist_chisq_pdf__impl, 3},
    {"savvy_rs_dist_chisq_ppf__impl", (DL_FUNC) &savvy_rs_dist_chisq_ppf__impl, 3},
    {"savvy_rs_dist_eval_censored__impl", (DL_FUNC) &savvy_rs_dist_eval_censored__impl, 6},
    {"savvy_rs_dist_eval_continuous__impl", (DL_FUNC) &savvy_rs_dist_eval_continuous__impl, 4},
    {"savvy_rs_dist_eval_discrete__impl", (DL_FUNC) &savvy_rs_dist_eval_discrete__impl, 4},
    {"savvy_rs_dist_eval_mixture__impl", (DL_FUNC) &savvy_rs_dist_eval_mixture__impl, 4},
    {"savvy_rs_dist_eval_multivariate__impl", (DL_FUNC) &savvy_rs_dist_eval_multivariate__impl, 3},
    {"savvy_rs_dist_eval_truncated__impl", (DL_FUNC) &savvy_rs_dist_eval_truncated__impl, 6},
    {"savvy_rs_dist_f_cdf__impl", (DL_FUNC) &savvy_rs_dist_f_cdf__impl, 4},
    {"savvy_rs_dist_f_pdf__impl", (DL_FUNC) &savvy_rs_dist_f_pdf__impl, 4},
    {"savvy_rs_dist_f_ppf__impl", (DL_FUNC) &savvy_rs_dist_f_ppf__impl, 4},
    {"savvy_rs_dist_lkj_log_normalizer__impl", (DL_FUNC) &savvy_rs_dist_lkj_log_normalizer__impl, 2},
    {"savvy_rs_dist_norm_cdf__impl", (DL_FUNC) &savvy_rs_dist_norm_cdf__impl, 4},
    {"savvy_rs_dist_norm_pdf__impl", (DL_FUNC) &savvy_rs_dist_norm_pdf__impl, 4},
    {"savvy_rs_dist_norm_ppf__impl", (DL_FUNC) &savvy_rs_dist_norm_ppf__impl, 4},
    {"savvy_rs_dist_sample_censored__impl", (DL_FUNC) &savvy_rs_dist_sample_censored__impl, 6},
    {"savvy_rs_dist_sample_continuous__impl", (DL_FUNC) &savvy_rs_dist_sample_continuous__impl, 4},
    {"savvy_rs_dist_sample_discrete__impl", (DL_FUNC) &savvy_rs_dist_sample_discrete__impl, 4},
    {"savvy_rs_dist_sample_mixture__impl", (DL_FUNC) &savvy_rs_dist_sample_mixture__impl, 4},
    {"savvy_rs_dist_sample_multivariate__impl", (DL_FUNC) &savvy_rs_dist_sample_multivariate__impl, 4},
    {"savvy_rs_dist_sample_truncated__impl", (DL_FUNC) &savvy_rs_dist_sample_truncated__impl, 6},
    {"savvy_rs_dist_t_cdf__impl", (DL_FUNC) &savvy_rs_dist_t_cdf__impl, 3},
    {"savvy_rs_dist_t_pdf__impl", (DL_FUNC) &savvy_rs_dist_t_pdf__impl, 3},
    {"savvy_rs_dist_t_ppf__impl", (DL_FUNC) &savvy_rs_dist_t_ppf__impl, 3},
    {"savvy_rs_formula_bspline_basis__impl", (DL_FUNC) &savvy_rs_formula_bspline_basis__impl, 4},
    {"savvy_rs_formula_contrast_matrix__impl", (DL_FUNC) &savvy_rs_formula_contrast_matrix__impl, 5},
    {"savvy_rs_formula_materialize__impl", (DL_FUNC) &savvy_rs_formula_materialize__impl, 3},
    {"savvy_rs_formula_natural_spline_basis__impl", (DL_FUNC) &savvy_rs_formula_natural_spline_basis__impl, 3},
    {"savvy_rs_formula_parse_multi__impl", (DL_FUNC) &savvy_rs_formula_parse_multi__impl, 1},
    {"savvy_rs_formula_poly_basis__impl", (DL_FUNC) &savvy_rs_formula_poly_basis__impl, 3},
    {"savvy_rs_formula_referenced_vars__impl", (DL_FUNC) &savvy_rs_formula_referenced_vars__impl, 2},
    {"savvy_rs_infer_ess_basic_matrix__impl", (DL_FUNC) &savvy_rs_infer_ess_basic_matrix__impl, 1},
    {"savvy_rs_infer_hac_mean_test__impl", (DL_FUNC) &savvy_rs_infer_hac_mean_test__impl, 6},
    {"savvy_rs_infer_pool_rubin_d1__impl", (DL_FUNC) &savvy_rs_infer_pool_rubin_d1__impl, 5},
    {"savvy_rs_infer_pool_rubin_d2__impl", (DL_FUNC) &savvy_rs_infer_pool_rubin_d2__impl, 2},
    {"savvy_rs_infer_pool_rubin_d2_estimate_vecs__impl", (DL_FUNC) &savvy_rs_infer_pool_rubin_d2_estimate_vecs__impl, 9},
    {"savvy_rs_infer_pool_rubin_estimate_vecs__impl", (DL_FUNC) &savvy_rs_infer_pool_rubin_estimate_vecs__impl, 10},
    {"savvy_rs_infer_pool_rubin_estimates__impl", (DL_FUNC) &savvy_rs_infer_pool_rubin_estimates__impl, 10},
    {"savvy_rs_infer_pool_rubin_multivar__impl", (DL_FUNC) &savvy_rs_infer_pool_rubin_multivar__impl, 6},
    {"savvy_rs_infer_pool_rubin_scalar__impl", (DL_FUNC) &savvy_rs_infer_pool_rubin_scalar__impl, 5},
    {"savvy_rs_linalg_banded_spd_trace_ainv_b__impl", (DL_FUNC) &savvy_rs_linalg_banded_spd_trace_ainv_b__impl, 2},
    {"savvy_rs_linalg_cholesky_inverse__impl", (DL_FUNC) &savvy_rs_linalg_cholesky_inverse__impl, 1},
    {"savvy_rs_linalg_cholesky_logdet__impl", (DL_FUNC) &savvy_rs_linalg_cholesky_logdet__impl, 1},
    {"savvy_rs_linalg_cholesky_solve__impl", (DL_FUNC) &savvy_rs_linalg_cholesky_solve__impl, 2},
    {"savvy_rs_linalg_cholesky_with_jitter__impl", (DL_FUNC) &savvy_rs_linalg_cholesky_with_jitter__impl, 2},
    {"savvy_rs_linalg_col_piv_qr_ls__impl", (DL_FUNC) &savvy_rs_linalg_col_piv_qr_ls__impl, 2},
    {"savvy_rs_linalg_equilibrated_cholesky_solve__impl", (DL_FUNC) &savvy_rs_linalg_equilibrated_cholesky_solve__impl, 3},
    {"savvy_rs_linalg_equilibrated_lu_solve__impl", (DL_FUNC) &savvy_rs_linalg_equilibrated_lu_solve__impl, 2},
    {"savvy_rs_linalg_factor_equilibrated_qr_mat__impl", (DL_FUNC) &savvy_rs_linalg_factor_equilibrated_qr_mat__impl, 2},
    {"savvy_rs_linalg_gen_sym_eig__impl", (DL_FUNC) &savvy_rs_linalg_gen_sym_eig__impl, 2},
    {"savvy_rs_linalg_generalized_eigenvalues__impl", (DL_FUNC) &savvy_rs_linalg_generalized_eigenvalues__impl, 2},
    {"savvy_rs_linalg_gram_xtwx__impl", (DL_FUNC) &savvy_rs_linalg_gram_xtwx__impl, 2},
    {"savvy_rs_linalg_gram_xtx__impl", (DL_FUNC) &savvy_rs_linalg_gram_xtx__impl, 1},
    {"savvy_rs_linalg_hdfe_demean__impl", (DL_FUNC) &savvy_rs_linalg_hdfe_demean__impl, 7},
    {"savvy_rs_linalg_inv_sqrt_psd__impl", (DL_FUNC) &savvy_rs_linalg_inv_sqrt_psd__impl, 2},
    {"savvy_rs_linalg_khatri_rao__impl", (DL_FUNC) &savvy_rs_linalg_khatri_rao__impl, 2},
    {"savvy_rs_linalg_kronecker__impl", (DL_FUNC) &savvy_rs_linalg_kronecker__impl, 2},
    {"savvy_rs_linalg_low_rank_plus_diag_matvec__impl", (DL_FUNC) &savvy_rs_linalg_low_rank_plus_diag_matvec__impl, 4},
    {"savvy_rs_linalg_low_rank_plus_diag_quad_form__impl", (DL_FUNC) &savvy_rs_linalg_low_rank_plus_diag_quad_form__impl, 4},
    {"savvy_rs_linalg_lu_det__impl", (DL_FUNC) &savvy_rs_linalg_lu_det__impl, 1},
    {"savvy_rs_linalg_lu_inverse__impl", (DL_FUNC) &savvy_rs_linalg_lu_inverse__impl, 1},
    {"savvy_rs_linalg_lu_solve__impl", (DL_FUNC) &savvy_rs_linalg_lu_solve__impl, 2},
    {"savvy_rs_linalg_nearest_psd__impl", (DL_FUNC) &savvy_rs_linalg_nearest_psd__impl, 2},
    {"savvy_rs_linalg_psd_pinv__impl", (DL_FUNC) &savvy_rs_linalg_psd_pinv__impl, 2},
    {"savvy_rs_linalg_real_eigenvalues__impl", (DL_FUNC) &savvy_rs_linalg_real_eigenvalues__impl, 1},
    {"savvy_rs_linalg_shrink_off_diagonal__impl", (DL_FUNC) &savvy_rs_linalg_shrink_off_diagonal__impl, 2},
    {"savvy_rs_linalg_solve_banded_spd__impl", (DL_FUNC) &savvy_rs_linalg_solve_banded_spd__impl, 2},
    {"savvy_rs_linalg_solve_discrete_lyapunov__impl", (DL_FUNC) &savvy_rs_linalg_solve_discrete_lyapunov__impl, 2},
    {"savvy_rs_linalg_solve_discrete_sylvester__impl", (DL_FUNC) &savvy_rs_linalg_solve_discrete_sylvester__impl, 3},
    {"savvy_rs_linalg_solve_symmetric_toeplitz__impl", (DL_FUNC) &savvy_rs_linalg_solve_symmetric_toeplitz__impl, 2},
    {"savvy_rs_linalg_sparse_csc_solve_spd_cg__impl", (DL_FUNC) &savvy_rs_linalg_sparse_csc_solve_spd_cg__impl, 8},
    {"savvy_rs_linalg_sparse_csc_solve_spd_cholesky__impl", (DL_FUNC) &savvy_rs_linalg_sparse_csc_solve_spd_cholesky__impl, 6},
    {"savvy_rs_linalg_sparse_csc_spmv__impl", (DL_FUNC) &savvy_rs_linalg_sparse_csc_spmv__impl, 6},
    {"savvy_rs_linalg_sparse_spd_trace_ainv_b__impl", (DL_FUNC) &savvy_rs_linalg_sparse_spd_trace_ainv_b__impl, 7},
    {"savvy_rs_linalg_svd__impl", (DL_FUNC) &savvy_rs_linalg_svd__impl, 1},
    {"savvy_rs_linalg_svd_cond__impl", (DL_FUNC) &savvy_rs_linalg_svd_cond__impl, 1},
    {"savvy_rs_linalg_svd_pinv__impl", (DL_FUNC) &savvy_rs_linalg_svd_pinv__impl, 2},
    {"savvy_rs_linalg_svd_rank__impl", (DL_FUNC) &savvy_rs_linalg_svd_rank__impl, 2},
    {"savvy_rs_linalg_svd_solve_ls__impl", (DL_FUNC) &savvy_rs_linalg_svd_solve_ls__impl, 3},
    {"savvy_rs_linalg_sym_eig__impl", (DL_FUNC) &savvy_rs_linalg_sym_eig__impl, 1},
    {"savvy_rs_linalg_sym_eig_participation_ratio__impl", (DL_FUNC) &savvy_rs_linalg_sym_eig_participation_ratio__impl, 1},
    {"savvy_rs_linalg_sym_eig_sqrt_psd__impl", (DL_FUNC) &savvy_rs_linalg_sym_eig_sqrt_psd__impl, 1},
    {"savvy_rs_linalg_symmetric_inverse_or_pinv__impl", (DL_FUNC) &savvy_rs_linalg_symmetric_inverse_or_pinv__impl, 1},
    {"savvy_rs_linalg_woodbury_update__impl", (DL_FUNC) &savvy_rs_linalg_woodbury_update__impl, 4},
    {"savvy_rs_multivar_bivariate_normal_cdf__impl", (DL_FUNC) &savvy_rs_multivar_bivariate_normal_cdf__impl, 3},
    {"savvy_rs_multivar_box_m__impl", (DL_FUNC) &savvy_rs_multivar_box_m__impl, 1},
    {"savvy_rs_multivar_coda_aitchison_center__impl", (DL_FUNC) &savvy_rs_multivar_coda_aitchison_center__impl, 2},
    {"savvy_rs_multivar_coda_aitchison_distance__impl", (DL_FUNC) &savvy_rs_multivar_coda_aitchison_distance__impl, 2},
    {"savvy_rs_multivar_coda_alr__impl", (DL_FUNC) &savvy_rs_multivar_coda_alr__impl, 2},
    {"savvy_rs_multivar_coda_closure__impl", (DL_FUNC) &savvy_rs_multivar_coda_closure__impl, 2},
    {"savvy_rs_multivar_coda_clr__impl", (DL_FUNC) &savvy_rs_multivar_coda_clr__impl, 1},
    {"savvy_rs_multivar_coda_ilr__impl", (DL_FUNC) &savvy_rs_multivar_coda_ilr__impl, 3},
    {"savvy_rs_multivar_coda_ilr_basis_matrix__impl", (DL_FUNC) &savvy_rs_multivar_coda_ilr_basis_matrix__impl, 3},
    {"savvy_rs_multivar_coda_inv_alr__impl", (DL_FUNC) &savvy_rs_multivar_coda_inv_alr__impl, 3},
    {"savvy_rs_multivar_coda_inv_clr__impl", (DL_FUNC) &savvy_rs_multivar_coda_inv_clr__impl, 2},
    {"savvy_rs_multivar_coda_inv_ilr__impl", (DL_FUNC) &savvy_rs_multivar_coda_inv_ilr__impl, 4},
    {"savvy_rs_multivar_coda_replace_zeros__impl", (DL_FUNC) &savvy_rs_multivar_coda_replace_zeros__impl, 3},
    {"savvy_rs_multivar_coda_variation_matrix__impl", (DL_FUNC) &savvy_rs_multivar_coda_variation_matrix__impl, 1},
    {"savvy_rs_multivar_ewma_cov__impl", (DL_FUNC) &savvy_rs_multivar_ewma_cov__impl, 3},
    {"savvy_rs_multivar_fast_ica__impl", (DL_FUNC) &savvy_rs_multivar_fast_ica__impl, 7},
    {"savvy_rs_multivar_graphical_lasso__impl", (DL_FUNC) &savvy_rs_multivar_graphical_lasso__impl, 4},
    {"savvy_rs_multivar_henze_zirkler_test__impl", (DL_FUNC) &savvy_rs_multivar_henze_zirkler_test__impl, 1},
    {"savvy_rs_multivar_hill_estimator__impl", (DL_FUNC) &savvy_rs_multivar_hill_estimator__impl, 2},
    {"savvy_rs_multivar_hotelling_t2_1samp__impl", (DL_FUNC) &savvy_rs_multivar_hotelling_t2_1samp__impl, 2},
    {"savvy_rs_multivar_hotelling_t2_2samp__impl", (DL_FUNC) &savvy_rs_multivar_hotelling_t2_2samp__impl, 2},
    {"savvy_rs_multivar_lca_blrt__impl", (DL_FUNC) &savvy_rs_multivar_lca_blrt__impl, 9},
    {"savvy_rs_multivar_ledoit_wolf__impl", (DL_FUNC) &savvy_rs_multivar_ledoit_wolf__impl, 1},
    {"savvy_rs_multivar_ledoit_wolf_low_rank__impl", (DL_FUNC) &savvy_rs_multivar_ledoit_wolf_low_rank__impl, 2},
    {"savvy_rs_multivar_ledoit_wolf_pairwise_nan__impl", (DL_FUNC) &savvy_rs_multivar_ledoit_wolf_pairwise_nan__impl, 4},
    {"savvy_rs_multivar_ledoit_wolf_with_ddof__impl", (DL_FUNC) &savvy_rs_multivar_ledoit_wolf_with_ddof__impl, 2},
    {"savvy_rs_multivar_lpa_blrt__impl", (DL_FUNC) &savvy_rs_multivar_lpa_blrt__impl, 9},
    {"savvy_rs_multivar_lr_dif__impl", (DL_FUNC) &savvy_rs_multivar_lr_dif__impl, 11},
    {"savvy_rs_multivar_manova__impl", (DL_FUNC) &savvy_rs_multivar_manova__impl, 2},
    {"savvy_rs_multivar_mantel_haenszel_dif__impl", (DL_FUNC) &savvy_rs_multivar_mantel_haenszel_dif__impl, 3},
    {"savvy_rs_multivar_mardia_test__impl", (DL_FUNC) &savvy_rs_multivar_mardia_test__impl, 1},
    {"savvy_rs_multivar_mds__impl", (DL_FUNC) &savvy_rs_multivar_mds__impl, 9},
    {"savvy_rs_multivar_mean_residual_life__impl", (DL_FUNC) &savvy_rs_multivar_mean_residual_life__impl, 3},
    {"savvy_rs_multivar_oas_cov__impl", (DL_FUNC) &savvy_rs_multivar_oas_cov__impl, 1},
    {"savvy_rs_multivar_pickands_estimator__impl", (DL_FUNC) &savvy_rs_multivar_pickands_estimator__impl, 2},
    {"savvy_rs_multivar_polychoric_corr__impl", (DL_FUNC) &savvy_rs_multivar_polychoric_corr__impl, 3},
    {"savvy_rs_multivar_polychoric_matrix__impl", (DL_FUNC) &savvy_rs_multivar_polychoric_matrix__impl, 2},
    {"savvy_rs_multivar_polychoric_matrix_list__impl", (DL_FUNC) &savvy_rs_multivar_polychoric_matrix_list__impl, 2},
    {"savvy_rs_multivar_polyserial_corr__impl", (DL_FUNC) &savvy_rs_multivar_polyserial_corr__impl, 2},
    {"savvy_rs_multivar_pseudo_observations__impl", (DL_FUNC) &savvy_rs_multivar_pseudo_observations__impl, 1},
    {"savvy_rs_multivar_sample_cov_low_rank__impl", (DL_FUNC) &savvy_rs_multivar_sample_cov_low_rank__impl, 2},
    {"savvy_rs_multivar_sem__impl", (DL_FUNC) &savvy_rs_multivar_sem__impl, 6},
    {"savvy_rs_multivar_sem_fiml__impl", (DL_FUNC) &savvy_rs_multivar_sem_fiml__impl, 6},
    {"savvy_rs_multivar_sem_wlsmv__impl", (DL_FUNC) &savvy_rs_multivar_sem_wlsmv__impl, 6},
    {"savvy_rs_multivar_tetrachoric_corr__impl", (DL_FUNC) &savvy_rs_multivar_tetrachoric_corr__impl, 3},
    {"savvy_rs_na_validate_integer__impl", (DL_FUNC) &savvy_rs_na_validate_integer__impl, 2},
    {"savvy_rs_na_validate_logical__impl", (DL_FUNC) &savvy_rs_na_validate_logical__impl, 2},
    {"savvy_rs_na_validate_real__impl", (DL_FUNC) &savvy_rs_na_validate_real__impl, 2},
    {"savvy_rs_optim_bfgs__impl", (DL_FUNC) &savvy_rs_optim_bfgs__impl, 5},
    {"savvy_rs_optim_brent_min__impl", (DL_FUNC) &savvy_rs_optim_brent_min__impl, 5},
    {"savvy_rs_optim_brent_root__impl", (DL_FUNC) &savvy_rs_optim_brent_root__impl, 5},
    {"savvy_rs_optim_compute_lambda_max__impl", (DL_FUNC) &savvy_rs_optim_compute_lambda_max__impl, 6},
    {"savvy_rs_optim_elastic_net_cd__impl", (DL_FUNC) &savvy_rs_optim_elastic_net_cd__impl, 9},
    {"savvy_rs_optim_elastic_net_gram_cd__impl", (DL_FUNC) &savvy_rs_optim_elastic_net_gram_cd__impl, 13},
    {"savvy_rs_optim_elastic_net_gram_path__impl", (DL_FUNC) &savvy_rs_optim_elastic_net_gram_path__impl, 12},
    {"savvy_rs_optim_elastic_net_path__impl", (DL_FUNC) &savvy_rs_optim_elastic_net_path__impl, 11},
    {"savvy_rs_optim_fista__impl", (DL_FUNC) &savvy_rs_optim_fista__impl, 8},
    {"savvy_rs_optim_golden_section_min__impl", (DL_FUNC) &savvy_rs_optim_golden_section_min__impl, 5},
    {"savvy_rs_optim_lbfgs__impl", (DL_FUNC) &savvy_rs_optim_lbfgs__impl, 6},
    {"savvy_rs_optim_lbfgs_b__impl", (DL_FUNC) &savvy_rs_optim_lbfgs_b__impl, 7},
    {"savvy_rs_optim_levenberg_marquardt__impl", (DL_FUNC) &savvy_rs_optim_levenberg_marquardt__impl, 6},
    {"savvy_rs_optim_nelder_mead__impl", (DL_FUNC) &savvy_rs_optim_nelder_mead__impl, 6},
    {"savvy_rs_optim_nn_gram_ridge_active_set__impl", (DL_FUNC) &savvy_rs_optim_nn_gram_ridge_active_set__impl, 6},
    {"savvy_rs_optim_nnls__impl", (DL_FUNC) &savvy_rs_optim_nnls__impl, 4},
    {"savvy_rs_optim_powell__impl", (DL_FUNC) &savvy_rs_optim_powell__impl, 6},
    {"savvy_rs_optim_project_box_simplex__impl", (DL_FUNC) &savvy_rs_optim_project_box_simplex__impl, 4},
    {"savvy_rs_optim_project_simplex__impl", (DL_FUNC) &savvy_rs_optim_project_simplex__impl, 2},
    {"savvy_rs_optim_solve_log_barrier_qp__impl", (DL_FUNC) &savvy_rs_optim_solve_log_barrier_qp__impl, 5},
    {"savvy_rs_optim_solve_lp__impl", (DL_FUNC) &savvy_rs_optim_solve_lp__impl, 5},
    {"savvy_rs_optim_solve_qp__impl", (DL_FUNC) &savvy_rs_optim_solve_qp__impl, 8},
    {"savvy_rs_optim_solve_quantile_lp__impl", (DL_FUNC) &savvy_rs_optim_solve_quantile_lp__impl, 5},
    {"savvy_rs_optim_solve_woodbury_admm_qp__impl", (DL_FUNC) &savvy_rs_optim_solve_woodbury_admm_qp__impl, 17},
    {"savvy_rs_optim_trust_region_ncg__impl", (DL_FUNC) &savvy_rs_optim_trust_region_ncg__impl, 10},
    {"savvy_rs_panel_augmented_synth__impl", (DL_FUNC) &savvy_rs_panel_augmented_synth__impl, 6},
    {"savvy_rs_panel_between__impl", (DL_FUNC) &savvy_rs_panel_between__impl, 12},
    {"savvy_rs_panel_borusyak_imputation__impl", (DL_FUNC) &savvy_rs_panel_borusyak_imputation__impl, 7},
    {"savvy_rs_panel_dynamic_gmm__impl", (DL_FUNC) &savvy_rs_panel_dynamic_gmm__impl, 12},
    {"savvy_rs_panel_el_estimating_eq__impl", (DL_FUNC) &savvy_rs_panel_el_estimating_eq__impl, 4},
    {"savvy_rs_panel_el_mean__impl", (DL_FUNC) &savvy_rs_panel_el_mean__impl, 5},
    {"savvy_rs_panel_el_mean_1d__impl", (DL_FUNC) &savvy_rs_panel_el_mean_1d__impl, 5},
    {"savvy_rs_panel_el_mean_ci__impl", (DL_FUNC) &savvy_rs_panel_el_mean_ci__impl, 3},
    {"savvy_rs_panel_event_study__impl", (DL_FUNC) &savvy_rs_panel_event_study__impl, 9},
    {"savvy_rs_panel_fama_macbeth__impl", (DL_FUNC) &savvy_rs_panel_fama_macbeth__impl, 8},
    {"savvy_rs_panel_first_difference__impl", (DL_FUNC) &savvy_rs_panel_first_difference__impl, 13},
    {"savvy_rs_panel_hausman_test__impl", (DL_FUNC) &savvy_rs_panel_hausman_test__impl, 4},
    {"savvy_rs_panel_honest_did__impl", (DL_FUNC) &savvy_rs_panel_honest_did__impl, 8},
    {"savvy_rs_panel_iv_c_statistic__impl", (DL_FUNC) &savvy_rs_panel_iv_c_statistic__impl, 20},
    {"savvy_rs_panel_iv_endogeneity_c_statistic__impl", (DL_FUNC) &savvy_rs_panel_iv_endogeneity_c_statistic__impl, 20},
    {"savvy_rs_panel_pesaran_cd_test__impl", (DL_FUNC) &savvy_rs_panel_pesaran_cd_test__impl, 3},
    {"savvy_rs_panel_pooled_ols__impl", (DL_FUNC) &savvy_rs_panel_pooled_ols__impl, 11},
    {"savvy_rs_panel_random_effects__impl", (DL_FUNC) &savvy_rs_panel_random_effects__impl, 13},
    {"savvy_rs_panel_rdd_density_test__impl", (DL_FUNC) &savvy_rs_panel_rdd_density_test__impl, 2},
    {"savvy_rs_panel_ritest_feols__impl", (DL_FUNC) &savvy_rs_panel_ritest_feols__impl, 27},
    {"savvy_rs_panel_ritest_ols__impl", (DL_FUNC) &savvy_rs_panel_ritest_ols__impl, 22},
    {"savvy_rs_panel_sun_abraham__impl", (DL_FUNC) &savvy_rs_panel_sun_abraham__impl, 7},
    {"savvy_rs_panel_sur__impl", (DL_FUNC) &savvy_rs_panel_sur__impl, 6},
    {"savvy_rs_panel_synthetic_did__impl", (DL_FUNC) &savvy_rs_panel_synthetic_did__impl, 10},
    {"savvy_rs_panel_three_sls__impl", (DL_FUNC) &savvy_rs_panel_three_sls__impl, 7},
    {"savvy_rs_post_datagrid__impl", (DL_FUNC) &savvy_rs_post_datagrid__impl, 8},
    {"savvy_rs_reg_anova_lm_nested__impl", (DL_FUNC) &savvy_rs_reg_anova_lm_nested__impl, 2},
    {"savvy_rs_reg_breusch_godfrey_test__impl", (DL_FUNC) &savvy_rs_reg_breusch_godfrey_test__impl, 3},
    {"savvy_rs_reg_breusch_pagan_test__impl", (DL_FUNC) &savvy_rs_reg_breusch_pagan_test__impl, 2},
    {"savvy_rs_reg_chow_test__impl", (DL_FUNC) &savvy_rs_reg_chow_test__impl, 3},
    {"savvy_rs_reg_compute_cr2_vcov__impl", (DL_FUNC) &savvy_rs_reg_compute_cr2_vcov__impl, 4},
    {"savvy_rs_reg_compute_sandwich_vcov__impl", (DL_FUNC) &savvy_rs_reg_compute_sandwich_vcov__impl, 12},
    {"savvy_rs_reg_compute_sandwich_vcov_from_scores__impl", (DL_FUNC) &savvy_rs_reg_compute_sandwich_vcov_from_scores__impl, 15},
    {"savvy_rs_reg_delta_method__impl", (DL_FUNC) &savvy_rs_reg_delta_method__impl, 5},
    {"savvy_rs_reg_durbin_watson__impl", (DL_FUNC) &savvy_rs_reg_durbin_watson__impl, 1},
    {"savvy_rs_reg_fit_beta_reg__impl", (DL_FUNC) &savvy_rs_reg_fit_beta_reg__impl, 8},
    {"savvy_rs_reg_fit_debiased_lasso__impl", (DL_FUNC) &savvy_rs_reg_fit_debiased_lasso__impl, 9},
    {"savvy_rs_reg_fit_elastic_net_cv__impl", (DL_FUNC) &savvy_rs_reg_fit_elastic_net_cv__impl, 10},
    {"savvy_rs_reg_fit_gam__impl", (DL_FUNC) &savvy_rs_reg_fit_gam__impl, 11},
    {"savvy_rs_reg_fit_gee__impl", (DL_FUNC) &savvy_rs_reg_fit_gee__impl, 11},
    {"savvy_rs_reg_fit_glmm__impl", (DL_FUNC) &savvy_rs_reg_fit_glmm__impl, 6},
    {"savvy_rs_reg_fit_gls__impl", (DL_FUNC) &savvy_rs_reg_fit_gls__impl, 15},
    {"savvy_rs_reg_fit_glsar__impl", (DL_FUNC) &savvy_rs_reg_fit_glsar__impl, 5},
    {"savvy_rs_reg_fit_heckman__impl", (DL_FUNC) &savvy_rs_reg_fit_heckman__impl, 5},
    {"savvy_rs_reg_fit_hurdle__impl", (DL_FUNC) &savvy_rs_reg_fit_hurdle__impl, 7},
    {"savvy_rs_reg_fit_kernel_reg__impl", (DL_FUNC) &savvy_rs_reg_fit_kernel_reg__impl, 6},
    {"savvy_rs_reg_fit_lmm__impl", (DL_FUNC) &savvy_rs_reg_fit_lmm__impl, 6},
    {"savvy_rs_reg_fit_logit__impl", (DL_FUNC) &savvy_rs_reg_fit_logit__impl, 7},
    {"savvy_rs_reg_fit_mm__impl", (DL_FUNC) &savvy_rs_reg_fit_mm__impl, 5},
    {"savvy_rs_reg_fit_mnlogit__impl", (DL_FUNC) &savvy_rs_reg_fit_mnlogit__impl, 5},
    {"savvy_rs_reg_fit_negbin__impl", (DL_FUNC) &savvy_rs_reg_fit_negbin__impl, 4},
    {"savvy_rs_reg_fit_ordered__impl", (DL_FUNC) &savvy_rs_reg_fit_ordered__impl, 5},
    {"savvy_rs_reg_fit_penalized_logit__impl", (DL_FUNC) &savvy_rs_reg_fit_penalized_logit__impl, 8},
    {"savvy_rs_reg_fit_probit__impl", (DL_FUNC) &savvy_rs_reg_fit_probit__impl, 7},
    {"savvy_rs_reg_fit_quantreg__impl", (DL_FUNC) &savvy_rs_reg_fit_quantreg__impl, 10},
    {"savvy_rs_reg_fit_quantreg_multi__impl", (DL_FUNC) &savvy_rs_reg_fit_quantreg_multi__impl, 10},
    {"savvy_rs_reg_fit_recursive_ls__impl", (DL_FUNC) &savvy_rs_reg_fit_recursive_ls__impl, 2},
    {"savvy_rs_reg_fit_restricted_ls__impl", (DL_FUNC) &savvy_rs_reg_fit_restricted_ls__impl, 4},
    {"savvy_rs_reg_fit_ridge_cv__impl", (DL_FUNC) &savvy_rs_reg_fit_ridge_cv__impl, 6},
    {"savvy_rs_reg_fit_rlm__impl", (DL_FUNC) &savvy_rs_reg_fit_rlm__impl, 11},
    {"savvy_rs_reg_fit_rolling_ols__impl", (DL_FUNC) &savvy_rs_reg_fit_rolling_ols__impl, 6},
    {"savvy_rs_reg_fit_smoothing_spline__impl", (DL_FUNC) &savvy_rs_reg_fit_smoothing_spline__impl, 4},
    {"savvy_rs_reg_fit_tobit__impl", (DL_FUNC) &savvy_rs_reg_fit_tobit__impl, 6},
    {"savvy_rs_reg_fit_wls__impl", (DL_FUNC) &savvy_rs_reg_fit_wls__impl, 17},
    {"savvy_rs_reg_fit_zero_inflated__impl", (DL_FUNC) &savvy_rs_reg_fit_zero_inflated__impl, 7},
    {"savvy_rs_reg_fixed_x_knockoffs__impl", (DL_FUNC) &savvy_rs_reg_fixed_x_knockoffs__impl, 10},
    {"savvy_rs_reg_flsa_1d__impl", (DL_FUNC) &savvy_rs_reg_flsa_1d__impl, 3},
    {"savvy_rs_reg_fraiman_muniz_depth__impl", (DL_FUNC) &savvy_rs_reg_fraiman_muniz_depth__impl, 2},
    {"savvy_rs_reg_goldfeld_quandt_test__impl", (DL_FUNC) &savvy_rs_reg_goldfeld_quandt_test__impl, 3},
    {"savvy_rs_reg_knockoff_threshold__impl", (DL_FUNC) &savvy_rs_reg_knockoff_threshold__impl, 3},
    {"savvy_rs_reg_likelihood_ratio_test__impl", (DL_FUNC) &savvy_rs_reg_likelihood_ratio_test__impl, 3},
    {"savvy_rs_reg_lowess__impl", (DL_FUNC) &savvy_rs_reg_lowess__impl, 5},
    {"savvy_rs_reg_model_x_knockoffs__impl", (DL_FUNC) &savvy_rs_reg_model_x_knockoffs__impl, 12},
    {"savvy_rs_reg_modified_band_depth__impl", (DL_FUNC) &savvy_rs_reg_modified_band_depth__impl, 2},
    {"savvy_rs_reg_ols_influence_diagnostics__impl", (DL_FUNC) &savvy_rs_reg_ols_influence_diagnostics__impl, 3},
    {"savvy_rs_reg_quadrature_weights__impl", (DL_FUNC) &savvy_rs_reg_quadrature_weights__impl, 2},
    {"savvy_rs_reg_ramsey_reset_test__impl", (DL_FUNC) &savvy_rs_reg_ramsey_reset_test__impl, 3},
    {"savvy_rs_reg_register_landmark__impl", (DL_FUNC) &savvy_rs_reg_register_landmark__impl, 3},
    {"savvy_rs_reg_register_srvf__impl", (DL_FUNC) &savvy_rs_reg_register_srvf__impl, 6},
    {"savvy_rs_reg_selective_inference_lasso__impl", (DL_FUNC) &savvy_rs_reg_selective_inference_lasso__impl, 10},
    {"savvy_rs_reg_selective_inference_polyhedral__impl", (DL_FUNC) &savvy_rs_reg_selective_inference_polyhedral__impl, 6},
    {"savvy_rs_reg_solve_knockoff_s__impl", (DL_FUNC) &savvy_rs_reg_solve_knockoff_s__impl, 3},
    {"savvy_rs_reg_solve_ridge_gram__impl", (DL_FUNC) &savvy_rs_reg_solve_ridge_gram__impl, 7},
    {"savvy_rs_reg_solve_ridge_gram_path__impl", (DL_FUNC) &savvy_rs_reg_solve_ridge_gram_path__impl, 7},
    {"savvy_rs_reg_theil_sen_1d__impl", (DL_FUNC) &savvy_rs_reg_theil_sen_1d__impl, 3},
    {"savvy_rs_reg_white_test__impl", (DL_FUNC) &savvy_rs_reg_white_test__impl, 2},
    {"savvy_rs_reg_wild_cluster_bootstrap__impl", (DL_FUNC) &savvy_rs_reg_wild_cluster_bootstrap__impl, 9},
    {"savvy_rs_so_info__impl", (DL_FUNC) &savvy_rs_so_info__impl, 0},
    {"savvy_rs_so_ingest_table_summary__impl", (DL_FUNC) &savvy_rs_so_ingest_table_summary__impl, 2},
    {"savvy_rs_so_version__impl", (DL_FUNC) &savvy_rs_so_version__impl, 0},
    {"savvy_rs_spatial_bivariate_moran__impl", (DL_FUNC) &savvy_rs_spatial_bivariate_moran__impl, 7},
    {"savvy_rs_spatial_csr_envelope__impl", (DL_FUNC) &savvy_rs_spatial_csr_envelope__impl, 11},
    {"savvy_rs_spatial_geary_c__impl", (DL_FUNC) &savvy_rs_spatial_geary_c__impl, 6},
    {"savvy_rs_spatial_getis_ord_g__impl", (DL_FUNC) &savvy_rs_spatial_getis_ord_g__impl, 5},
    {"savvy_rs_spatial_getis_ord_gi_star__impl", (DL_FUNC) &savvy_rs_spatial_getis_ord_gi_star__impl, 6},
    {"savvy_rs_spatial_join_counts__impl", (DL_FUNC) &savvy_rs_spatial_join_counts__impl, 6},
    {"savvy_rs_spatial_lm_tests__impl", (DL_FUNC) &savvy_rs_spatial_lm_tests__impl, 3},
    {"savvy_rs_spatial_local_moran_lisa__impl", (DL_FUNC) &savvy_rs_spatial_local_moran_lisa__impl, 8},
    {"savvy_rs_spatial_log_det__impl", (DL_FUNC) &savvy_rs_spatial_log_det__impl, 6},
    {"savvy_rs_spatial_moran_i__impl", (DL_FUNC) &savvy_rs_spatial_moran_i__impl, 6},
    {"savvy_rs_spatial_pair_correlation_g__impl", (DL_FUNC) &savvy_rs_spatial_pair_correlation_g__impl, 5},
    {"savvy_rs_spatial_ripley_k__impl", (DL_FUNC) &savvy_rs_spatial_ripley_k__impl, 4},
    {"savvy_rs_spatial_ripley_l__impl", (DL_FUNC) &savvy_rs_spatial_ripley_l__impl, 4},
    {"savvy_rs_special_autocovariance_fft__impl", (DL_FUNC) &savvy_rs_special_autocovariance_fft__impl, 1},
    {"savvy_rs_special_bessel_i0__impl", (DL_FUNC) &savvy_rs_special_bessel_i0__impl, 1},
    {"savvy_rs_special_bessel_i0e__impl", (DL_FUNC) &savvy_rs_special_bessel_i0e__impl, 1},
    {"savvy_rs_special_bessel_i1__impl", (DL_FUNC) &savvy_rs_special_bessel_i1__impl, 1},
    {"savvy_rs_special_bessel_i1e__impl", (DL_FUNC) &savvy_rs_special_bessel_i1e__impl, 1},
    {"savvy_rs_special_bessel_iv__impl", (DL_FUNC) &savvy_rs_special_bessel_iv__impl, 2},
    {"savvy_rs_special_bessel_ive__impl", (DL_FUNC) &savvy_rs_special_bessel_ive__impl, 2},
    {"savvy_rs_special_bessel_j0__impl", (DL_FUNC) &savvy_rs_special_bessel_j0__impl, 1},
    {"savvy_rs_special_bessel_j1__impl", (DL_FUNC) &savvy_rs_special_bessel_j1__impl, 1},
    {"savvy_rs_special_bessel_jn__impl", (DL_FUNC) &savvy_rs_special_bessel_jn__impl, 2},
    {"savvy_rs_special_bessel_k0__impl", (DL_FUNC) &savvy_rs_special_bessel_k0__impl, 1},
    {"savvy_rs_special_bessel_k0e__impl", (DL_FUNC) &savvy_rs_special_bessel_k0e__impl, 1},
    {"savvy_rs_special_bessel_k1__impl", (DL_FUNC) &savvy_rs_special_bessel_k1__impl, 1},
    {"savvy_rs_special_bessel_k1e__impl", (DL_FUNC) &savvy_rs_special_bessel_k1e__impl, 1},
    {"savvy_rs_special_bessel_kv__impl", (DL_FUNC) &savvy_rs_special_bessel_kv__impl, 2},
    {"savvy_rs_special_bessel_kve__impl", (DL_FUNC) &savvy_rs_special_bessel_kve__impl, 2},
    {"savvy_rs_special_bessel_y0__impl", (DL_FUNC) &savvy_rs_special_bessel_y0__impl, 1},
    {"savvy_rs_special_bessel_y1__impl", (DL_FUNC) &savvy_rs_special_bessel_y1__impl, 1},
    {"savvy_rs_special_bessel_yn__impl", (DL_FUNC) &savvy_rs_special_bessel_yn__impl, 2},
    {"savvy_rs_special_beta__impl", (DL_FUNC) &savvy_rs_special_beta__impl, 2},
    {"savvy_rs_special_betainc__impl", (DL_FUNC) &savvy_rs_special_betainc__impl, 3},
    {"savvy_rs_special_betaincc__impl", (DL_FUNC) &savvy_rs_special_betaincc__impl, 3},
    {"savvy_rs_special_betainccinv__impl", (DL_FUNC) &savvy_rs_special_betainccinv__impl, 3},
    {"savvy_rs_special_betaincinv__impl", (DL_FUNC) &savvy_rs_special_betaincinv__impl, 3},
    {"savvy_rs_special_boxcox__impl", (DL_FUNC) &savvy_rs_special_boxcox__impl, 2},
    {"savvy_rs_special_boxcox1p__impl", (DL_FUNC) &savvy_rs_special_boxcox1p__impl, 2},
    {"savvy_rs_special_digamma__impl", (DL_FUNC) &savvy_rs_special_digamma__impl, 1},
    {"savvy_rs_special_erf__impl", (DL_FUNC) &savvy_rs_special_erf__impl, 1},
    {"savvy_rs_special_erfc__impl", (DL_FUNC) &savvy_rs_special_erfc__impl, 1},
    {"savvy_rs_special_erfcinv__impl", (DL_FUNC) &savvy_rs_special_erfcinv__impl, 1},
    {"savvy_rs_special_erfcx__impl", (DL_FUNC) &savvy_rs_special_erfcx__impl, 1},
    {"savvy_rs_special_erfinv__impl", (DL_FUNC) &savvy_rs_special_erfinv__impl, 1},
    {"savvy_rs_special_exp1__impl", (DL_FUNC) &savvy_rs_special_exp1__impl, 1},
    {"savvy_rs_special_expi__impl", (DL_FUNC) &savvy_rs_special_expi__impl, 1},
    {"savvy_rs_special_expit__impl", (DL_FUNC) &savvy_rs_special_expit__impl, 1},
    {"savvy_rs_special_fft__impl", (DL_FUNC) &savvy_rs_special_fft__impl, 2},
    {"savvy_rs_special_gamma__impl", (DL_FUNC) &savvy_rs_special_gamma__impl, 1},
    {"savvy_rs_special_gammainc__impl", (DL_FUNC) &savvy_rs_special_gammainc__impl, 2},
    {"savvy_rs_special_gammaincc__impl", (DL_FUNC) &savvy_rs_special_gammaincc__impl, 2},
    {"savvy_rs_special_gammainccinv__impl", (DL_FUNC) &savvy_rs_special_gammainccinv__impl, 2},
    {"savvy_rs_special_gammaincinv__impl", (DL_FUNC) &savvy_rs_special_gammaincinv__impl, 2},
    {"savvy_rs_special_gauss_hermite_nodes_weights__impl", (DL_FUNC) &savvy_rs_special_gauss_hermite_nodes_weights__impl, 1},
    {"savvy_rs_special_gauss_legendre_nodes_weights__impl", (DL_FUNC) &savvy_rs_special_gauss_legendre_nodes_weights__impl, 1},
    {"savvy_rs_special_hurwitz_zeta__impl", (DL_FUNC) &savvy_rs_special_hurwitz_zeta__impl, 2},
    {"savvy_rs_special_hyp1f1__impl", (DL_FUNC) &savvy_rs_special_hyp1f1__impl, 3},
    {"savvy_rs_special_hyp2f1__impl", (DL_FUNC) &savvy_rs_special_hyp2f1__impl, 4},
    {"savvy_rs_special_ifft__impl", (DL_FUNC) &savvy_rs_special_ifft__impl, 2},
    {"savvy_rs_special_lambert_w0__impl", (DL_FUNC) &savvy_rs_special_lambert_w0__impl, 1},
    {"savvy_rs_special_lambert_wm1__impl", (DL_FUNC) &savvy_rs_special_lambert_wm1__impl, 1},
    {"savvy_rs_special_lbeta__impl", (DL_FUNC) &savvy_rs_special_lbeta__impl, 2},
    {"savvy_rs_special_lgamma__impl", (DL_FUNC) &savvy_rs_special_lgamma__impl, 1},
    {"savvy_rs_special_lgamma_sign__impl", (DL_FUNC) &savvy_rs_special_lgamma_sign__impl, 1},
    {"savvy_rs_special_ln_binomial__impl", (DL_FUNC) &savvy_rs_special_ln_binomial__impl, 2},
    {"savvy_rs_special_ln_factorial__impl", (DL_FUNC) &savvy_rs_special_ln_factorial__impl, 1},
    {"savvy_rs_special_log1mexp__impl", (DL_FUNC) &savvy_rs_special_log1mexp__impl, 1},
    {"savvy_rs_special_log_ndtr__impl", (DL_FUNC) &savvy_rs_special_log_ndtr__impl, 1},
    {"savvy_rs_special_log_norm_sf__impl", (DL_FUNC) &savvy_rs_special_log_norm_sf__impl, 1},
    {"savvy_rs_special_logaddexp__impl", (DL_FUNC) &savvy_rs_special_logaddexp__impl, 2},
    {"savvy_rs_special_logit__impl", (DL_FUNC) &savvy_rs_special_logit__impl, 1},
    {"savvy_rs_special_logsubexp__impl", (DL_FUNC) &savvy_rs_special_logsubexp__impl, 2},
    {"savvy_rs_special_logsumexp__impl", (DL_FUNC) &savvy_rs_special_logsumexp__impl, 1},
    {"savvy_rs_special_ncf_cdf__impl", (DL_FUNC) &savvy_rs_special_ncf_cdf__impl, 4},
    {"savvy_rs_special_ncf_log_pdf__impl", (DL_FUNC) &savvy_rs_special_ncf_log_pdf__impl, 4},
    {"savvy_rs_special_ncf_sf__impl", (DL_FUNC) &savvy_rs_special_ncf_sf__impl, 4},
    {"savvy_rs_special_nchisq_cdf__impl", (DL_FUNC) &savvy_rs_special_nchisq_cdf__impl, 3},
    {"savvy_rs_special_nchisq_sf__impl", (DL_FUNC) &savvy_rs_special_nchisq_sf__impl, 3},
    {"savvy_rs_special_nct_cdf__impl", (DL_FUNC) &savvy_rs_special_nct_cdf__impl, 3},
    {"savvy_rs_special_ndtr__impl", (DL_FUNC) &savvy_rs_special_ndtr__impl, 1},
    {"savvy_rs_special_ndtri__impl", (DL_FUNC) &savvy_rs_special_ndtri__impl, 1},
    {"savvy_rs_special_ndtri_exp__impl", (DL_FUNC) &savvy_rs_special_ndtri_exp__impl, 1},
    {"savvy_rs_special_norm_isf__impl", (DL_FUNC) &savvy_rs_special_norm_isf__impl, 1},
    {"savvy_rs_special_norm_pdf__impl", (DL_FUNC) &savvy_rs_special_norm_pdf__impl, 1},
    {"savvy_rs_special_norm_sf__impl", (DL_FUNC) &savvy_rs_special_norm_sf__impl, 1},
    {"savvy_rs_special_owens_t__impl", (DL_FUNC) &savvy_rs_special_owens_t__impl, 2},
    {"savvy_rs_special_polygamma__impl", (DL_FUNC) &savvy_rs_special_polygamma__impl, 2},
    {"savvy_rs_special_quad_adaptive__impl", (DL_FUNC) &savvy_rs_special_quad_adaptive__impl, 6},
    {"savvy_rs_special_rfft__impl", (DL_FUNC) &savvy_rs_special_rfft__impl, 1},
    {"savvy_rs_special_softplus__impl", (DL_FUNC) &savvy_rs_special_softplus__impl, 1},
    {"savvy_rs_special_spence__impl", (DL_FUNC) &savvy_rs_special_spence__impl, 1},
    {"savvy_rs_special_student_t_cdf__impl", (DL_FUNC) &savvy_rs_special_student_t_cdf__impl, 2},
    {"savvy_rs_special_trigamma__impl", (DL_FUNC) &savvy_rs_special_trigamma__impl, 1},
    {"savvy_rs_special_wright_omega__impl", (DL_FUNC) &savvy_rs_special_wright_omega__impl, 1},
    {"savvy_rs_special_xlog1py__impl", (DL_FUNC) &savvy_rs_special_xlog1py__impl, 2},
    {"savvy_rs_special_xlogy__impl", (DL_FUNC) &savvy_rs_special_xlogy__impl, 2},
    {"savvy_rs_special_zeta__impl", (DL_FUNC) &savvy_rs_special_zeta__impl, 1},
    {"savvy_rs_stats_aci_conformal__impl", (DL_FUNC) &savvy_rs_stats_aci_conformal__impl, 8},
    {"savvy_rs_stats_adaptive_prediction_sets__impl", (DL_FUNC) &savvy_rs_stats_adaptive_prediction_sets__impl, 6},
    {"savvy_rs_stats_adjust_pvalues__impl", (DL_FUNC) &savvy_rs_stats_adjust_pvalues__impl, 4},
    {"savvy_rs_stats_adjust_pvalues_dd__impl", (DL_FUNC) &savvy_rs_stats_adjust_pvalues_dd__impl, 4},
    {"savvy_rs_stats_anderson_darling_normal__impl", (DL_FUNC) &savvy_rs_stats_anderson_darling_normal__impl, 1},
    {"savvy_rs_stats_anderson_darling_test__impl", (DL_FUNC) &savvy_rs_stats_anderson_darling_test__impl, 2},
    {"savvy_rs_stats_anderson_ksamp__impl", (DL_FUNC) &savvy_rs_stats_anderson_ksamp__impl, 2},
    {"savvy_rs_stats_anova_oneway__impl", (DL_FUNC) &savvy_rs_stats_anova_oneway__impl, 1},
    {"savvy_rs_stats_ansari_bradley_test__impl", (DL_FUNC) &savvy_rs_stats_ansari_bradley_test__impl, 3},
    {"savvy_rs_stats_barnard_exact_2x2__impl", (DL_FUNC) &savvy_rs_stats_barnard_exact_2x2__impl, 3},
    {"savvy_rs_stats_bartlett_test__impl", (DL_FUNC) &savvy_rs_stats_bartlett_test__impl, 1},
    {"savvy_rs_stats_begg_mazumdar_test__impl", (DL_FUNC) &savvy_rs_stats_begg_mazumdar_test__impl, 2},
    {"savvy_rs_stats_binomial_test__impl", (DL_FUNC) &savvy_rs_stats_binomial_test__impl, 4},
    {"savvy_rs_stats_bootstrap_ci__impl", (DL_FUNC) &savvy_rs_stats_bootstrap_ci__impl, 7},
    {"savvy_rs_stats_boschloo_exact_2x2__impl", (DL_FUNC) &savvy_rs_stats_boschloo_exact_2x2__impl, 2},
    {"savvy_rs_stats_box_behnken__impl", (DL_FUNC) &savvy_rs_stats_box_behnken__impl, 2},
    {"savvy_rs_stats_boxcox_llf__impl", (DL_FUNC) &savvy_rs_stats_boxcox_llf__impl, 2},
    {"savvy_rs_stats_boxcox_transform__impl", (DL_FUNC) &savvy_rs_stats_boxcox_transform__impl, 3},
    {"savvy_rs_stats_brunner_munzel__impl", (DL_FUNC) &savvy_rs_stats_brunner_munzel__impl, 3},
    {"savvy_rs_stats_bws_test__impl", (DL_FUNC) &savvy_rs_stats_bws_test__impl, 5},
    {"savvy_rs_stats_c_chart__impl", (DL_FUNC) &savvy_rs_stats_c_chart__impl, 1},
    {"savvy_rs_stats_centered_discrepancy__impl", (DL_FUNC) &savvy_rs_stats_centered_discrepancy__impl, 1},
    {"savvy_rs_stats_central_composite__impl", (DL_FUNC) &savvy_rs_stats_central_composite__impl, 6},
    {"savvy_rs_stats_chatterjee_xi__impl", (DL_FUNC) &savvy_rs_stats_chatterjee_xi__impl, 2},
    {"savvy_rs_stats_chi2_contingency__impl", (DL_FUNC) &savvy_rs_stats_chi2_contingency__impl, 2},
    {"savvy_rs_stats_chi2_gof__impl", (DL_FUNC) &savvy_rs_stats_chi2_gof__impl, 3},
    {"savvy_rs_stats_circular_mean__impl", (DL_FUNC) &savvy_rs_stats_circular_mean__impl, 1},
    {"savvy_rs_stats_circular_resultant_length__impl", (DL_FUNC) &savvy_rs_stats_circular_resultant_length__impl, 1},
    {"savvy_rs_stats_cochran_q__impl", (DL_FUNC) &savvy_rs_stats_cochran_q__impl, 1},
    {"savvy_rs_stats_cohens_kappa__impl", (DL_FUNC) &savvy_rs_stats_cohens_kappa__impl, 2},
    {"savvy_rs_stats_corr_matrix__impl", (DL_FUNC) &savvy_rs_stats_corr_matrix__impl, 1},
    {"savvy_rs_stats_cov_matrix__impl", (DL_FUNC) &savvy_rs_stats_cov_matrix__impl, 2},
    {"savvy_rs_stats_covariance__impl", (DL_FUNC) &savvy_rs_stats_covariance__impl, 3},
    {"savvy_rs_stats_cqr_intervals__impl", (DL_FUNC) &savvy_rs_stats_cqr_intervals__impl, 6},
    {"savvy_rs_stats_cramer_von_mises_1samp__impl", (DL_FUNC) &savvy_rs_stats_cramer_von_mises_1samp__impl, 2},
    {"savvy_rs_stats_cramer_von_mises_2samp__impl", (DL_FUNC) &savvy_rs_stats_cramer_von_mises_2samp__impl, 2},
    {"savvy_rs_stats_cronbach_alpha__impl", (DL_FUNC) &savvy_rs_stats_cronbach_alpha__impl, 2},
    {"savvy_rs_stats_cupac_lin_ab_test__impl", (DL_FUNC) &savvy_rs_stats_cupac_lin_ab_test__impl, 4},
    {"savvy_rs_stats_cuped_ab_test__impl", (DL_FUNC) &savvy_rs_stats_cuped_ab_test__impl, 5},
    {"savvy_rs_stats_cusum_chart__impl", (DL_FUNC) &savvy_rs_stats_cusum_chart__impl, 5},
    {"savvy_rs_stats_cv_plus_intervals__impl", (DL_FUNC) &savvy_rs_stats_cv_plus_intervals__impl, 4},
    {"savvy_rs_stats_dagostino_pearson__impl", (DL_FUNC) &savvy_rs_stats_dagostino_pearson__impl, 1},
    {"savvy_rs_stats_delong_covariance_matrix__impl", (DL_FUNC) &savvy_rs_stats_delong_covariance_matrix__impl, 3},
    {"savvy_rs_stats_delong_roc_ci__impl", (DL_FUNC) &savvy_rs_stats_delong_roc_ci__impl, 5},
    {"savvy_rs_stats_delong_roc_test__impl", (DL_FUNC) &savvy_rs_stats_delong_roc_test__impl, 8},
    {"savvy_rs_stats_delong_test_paired__impl", (DL_FUNC) &savvy_rs_stats_delong_test_paired__impl, 6},
    {"savvy_rs_stats_delong_test_unpaired__impl", (DL_FUNC) &savvy_rs_stats_delong_test_unpaired__impl, 7},
    {"savvy_rs_stats_describe__impl", (DL_FUNC) &savvy_rs_stats_describe__impl, 1},
    {"savvy_rs_stats_differential_entropy__impl", (DL_FUNC) &savvy_rs_stats_differential_entropy__impl, 4},
    {"savvy_rs_stats_distance_correlation__impl", (DL_FUNC) &savvy_rs_stats_distance_correlation__impl, 2},
    {"savvy_rs_stats_distance_correlation_u__impl", (DL_FUNC) &savvy_rs_stats_distance_correlation_u__impl, 2},
    {"savvy_rs_stats_dunnett_test__impl", (DL_FUNC) &savvy_rs_stats_dunnett_test__impl, 3},
    {"savvy_rs_stats_ecdf__impl", (DL_FUNC) &savvy_rs_stats_ecdf__impl, 1},
    {"savvy_rs_stats_egger_test__impl", (DL_FUNC) &savvy_rs_stats_egger_test__impl, 5},
    {"savvy_rs_stats_enbpi_intervals__impl", (DL_FUNC) &savvy_rs_stats_enbpi_intervals__impl, 10},
    {"savvy_rs_stats_energy_distance_1d__impl", (DL_FUNC) &savvy_rs_stats_energy_distance_1d__impl, 4},
    {"savvy_rs_stats_energy_distance_test__impl", (DL_FUNC) &savvy_rs_stats_energy_distance_test__impl, 4},
    {"savvy_rs_stats_epps_singleton_2samp__impl", (DL_FUNC) &savvy_rs_stats_epps_singleton_2samp__impl, 3},
    {"savvy_rs_stats_evaluate_spc_rules__impl", (DL_FUNC) &savvy_rs_stats_evaluate_spc_rules__impl, 4},
    {"savvy_rs_stats_ewma_chart__impl", (DL_FUNC) &savvy_rs_stats_ewma_chart__impl, 5},
    {"savvy_rs_stats_expand_design_model__impl", (DL_FUNC) &savvy_rs_stats_expand_design_model__impl, 2},
    {"savvy_rs_stats_f_test_var__impl", (DL_FUNC) &savvy_rs_stats_f_test_var__impl, 3},
    {"savvy_rs_stats_fisher_exact_2x2__impl", (DL_FUNC) &savvy_rs_stats_fisher_exact_2x2__impl, 2},
    {"savvy_rs_stats_fleiss_kappa__impl", (DL_FUNC) &savvy_rs_stats_fleiss_kappa__impl, 1},
    {"savvy_rs_stats_fligner_killeen_test__impl", (DL_FUNC) &savvy_rs_stats_fligner_killeen_test__impl, 1},
    {"savvy_rs_stats_fractional_factorial__impl", (DL_FUNC) &savvy_rs_stats_fractional_factorial__impl, 3},
    {"savvy_rs_stats_friedman_test__impl", (DL_FUNC) &savvy_rs_stats_friedman_test__impl, 1},
    {"savvy_rs_stats_full_factorial__impl", (DL_FUNC) &savvy_rs_stats_full_factorial__impl, 1},
    {"savvy_rs_stats_full_factorial_2level__impl", (DL_FUNC) &savvy_rs_stats_full_factorial_2level__impl, 1},
    {"savvy_rs_stats_gage_rr_anova__impl", (DL_FUNC) &savvy_rs_stats_gage_rr_anova__impl, 5},
    {"savvy_rs_stats_games_howell__impl", (DL_FUNC) &savvy_rs_stats_games_howell__impl, 2},
    {"savvy_rs_stats_group_sequential_bounds__impl", (DL_FUNC) &savvy_rs_stats_group_sequential_bounds__impl, 3},
    {"savvy_rs_stats_hotelling_t2_chart__impl", (DL_FUNC) &savvy_rs_stats_hotelling_t2_chart__impl, 5},
    {"savvy_rs_stats_hsic__impl", (DL_FUNC) &savvy_rs_stats_hsic__impl, 4},
    {"savvy_rs_stats_huber_location__impl", (DL_FUNC) &savvy_rs_stats_huber_location__impl, 4},
    {"savvy_rs_stats_i_mr_chart__impl", (DL_FUNC) &savvy_rs_stats_i_mr_chart__impl, 1},
    {"savvy_rs_stats_icc__impl", (DL_FUNC) &savvy_rs_stats_icc__impl, 3},
    {"savvy_rs_stats_iqr__impl", (DL_FUNC) &savvy_rs_stats_iqr__impl, 2},
    {"savvy_rs_stats_jackknife__impl", (DL_FUNC) &savvy_rs_stats_jackknife__impl, 3},
    {"savvy_rs_stats_jackknife_plus_after_bootstrap__impl", (DL_FUNC) &savvy_rs_stats_jackknife_plus_after_bootstrap__impl, 6},
    {"savvy_rs_stats_jackknife_plus_intervals__impl", (DL_FUNC) &savvy_rs_stats_jackknife_plus_intervals__impl, 3},
    {"savvy_rs_stats_jarque_bera__impl", (DL_FUNC) &savvy_rs_stats_jarque_bera__impl, 1},
    {"savvy_rs_stats_jonckheere_terpstra_test__impl", (DL_FUNC) &savvy_rs_stats_jonckheere_terpstra_test__impl, 2},
    {"savvy_rs_stats_kendall_tau__impl", (DL_FUNC) &savvy_rs_stats_kendall_tau__impl, 4},
    {"savvy_rs_stats_krippendorff_alpha__impl", (DL_FUNC) &savvy_rs_stats_krippendorff_alpha__impl, 2},
    {"savvy_rs_stats_kruskal_wallis__impl", (DL_FUNC) &savvy_rs_stats_kruskal_wallis__impl, 1},
    {"savvy_rs_stats_ks_1samp__impl", (DL_FUNC) &savvy_rs_stats_ks_1samp__impl, 3},
    {"savvy_rs_stats_ks_test_two_sample__impl", (DL_FUNC) &savvy_rs_stats_ks_test_two_sample__impl, 3},
    {"savvy_rs_stats_kurtosis__impl", (DL_FUNC) &savvy_rs_stats_kurtosis__impl, 3},
    {"savvy_rs_stats_levene_test__impl", (DL_FUNC) &savvy_rs_stats_levene_test__impl, 3},
    {"savvy_rs_stats_lilliefors_test__impl", (DL_FUNC) &savvy_rs_stats_lilliefors_test__impl, 2},
    {"savvy_rs_stats_mad__impl", (DL_FUNC) &savvy_rs_stats_mad__impl, 2},
    {"savvy_rs_stats_mann_whitney_u__impl", (DL_FUNC) &savvy_rs_stats_mann_whitney_u__impl, 4},
    {"savvy_rs_stats_mcnemar_test__impl", (DL_FUNC) &savvy_rs_stats_mcnemar_test__impl, 3},
    {"savvy_rs_stats_mean__impl", (DL_FUNC) &savvy_rs_stats_mean__impl, 1},
    {"savvy_rs_stats_mean_abs_dev__impl", (DL_FUNC) &savvy_rs_stats_mean_abs_dev__impl, 1},
    {"savvy_rs_stats_median__impl", (DL_FUNC) &savvy_rs_stats_median__impl, 1},
    {"savvy_rs_stats_meta_analysis__impl", (DL_FUNC) &savvy_rs_stats_meta_analysis__impl, 4},
    {"savvy_rs_stats_meta_analysis_hksj__impl", (DL_FUNC) &savvy_rs_stats_meta_analysis_hksj__impl, 5},
    {"savvy_rs_stats_mewma_chart__impl", (DL_FUNC) &savvy_rs_stats_mewma_chart__impl, 6},
    {"savvy_rs_stats_mmd_test__impl", (DL_FUNC) &savvy_rs_stats_mmd_test__impl, 10},
    {"savvy_rs_stats_mmd_u2__impl", (DL_FUNC) &savvy_rs_stats_mmd_u2__impl, 7},
    {"savvy_rs_stats_mondrian_aps__impl", (DL_FUNC) &savvy_rs_stats_mondrian_aps__impl, 9},
    {"savvy_rs_stats_mondrian_conformal_regression__impl", (DL_FUNC) &savvy_rs_stats_mondrian_conformal_regression__impl, 7},
    {"savvy_rs_stats_mood_median_test__impl", (DL_FUNC) &savvy_rs_stats_mood_median_test__impl, 1},
    {"savvy_rs_stats_mood_scale_test__impl", (DL_FUNC) &savvy_rs_stats_mood_scale_test__impl, 3},
    {"savvy_rs_stats_msprt_normal__impl", (DL_FUNC) &savvy_rs_stats_msprt_normal__impl, 5},
    {"savvy_rs_stats_msprt_stream__impl", (DL_FUNC) &savvy_rs_stats_msprt_stream__impl, 4},
    {"savvy_rs_stats_nma__impl", (DL_FUNC) &savvy_rs_stats_nma__impl, 9},
    {"savvy_rs_stats_np_chart__impl", (DL_FUNC) &savvy_rs_stats_np_chart__impl, 2},
    {"savvy_rs_stats_nri_idi__impl", (DL_FUNC) &savvy_rs_stats_nri_idi__impl, 5},
    {"savvy_rs_stats_oaxaca_blinder__impl", (DL_FUNC) &savvy_rs_stats_oaxaca_blinder__impl, 8},
    {"savvy_rs_stats_odds_ratio_2x2__impl", (DL_FUNC) &savvy_rs_stats_odds_ratio_2x2__impl, 2},
    {"savvy_rs_stats_ols_1d__impl", (DL_FUNC) &savvy_rs_stats_ols_1d__impl, 2},
    {"savvy_rs_stats_optimal_design__impl", (DL_FUNC) &savvy_rs_stats_optimal_design__impl, 7},
    {"savvy_rs_stats_optimal_roc_cutoff__impl", (DL_FUNC) &savvy_rs_stats_optimal_roc_cutoff__impl, 7},
    {"savvy_rs_stats_p_chart__impl", (DL_FUNC) &savvy_rs_stats_p_chart__impl, 2},
    {"savvy_rs_stats_page_trend_test__impl", (DL_FUNC) &savvy_rs_stats_page_trend_test__impl, 1},
    {"savvy_rs_stats_partial_auc__impl", (DL_FUNC) &savvy_rs_stats_partial_auc__impl, 7},
    {"savvy_rs_stats_partial_correlation__impl", (DL_FUNC) &savvy_rs_stats_partial_correlation__impl, 4},
    {"savvy_rs_stats_pearson_corr__impl", (DL_FUNC) &savvy_rs_stats_pearson_corr__impl, 3},
    {"savvy_rs_stats_pearson_corr_nan__impl", (DL_FUNC) &savvy_rs_stats_pearson_corr_nan__impl, 2},
    {"savvy_rs_stats_permutation_test__impl", (DL_FUNC) &savvy_rs_stats_permutation_test__impl, 6},
    {"savvy_rs_stats_plackett_burman__impl", (DL_FUNC) &savvy_rs_stats_plackett_burman__impl, 1},
    {"savvy_rs_stats_power_anova_oneway__impl", (DL_FUNC) &savvy_rs_stats_power_anova_oneway__impl, 4},
    {"savvy_rs_stats_power_chi2_gof__impl", (DL_FUNC) &savvy_rs_stats_power_chi2_gof__impl, 4},
    {"savvy_rs_stats_power_correlation__impl", (DL_FUNC) &savvy_rs_stats_power_correlation__impl, 4},
    {"savvy_rs_stats_power_one_sample_mean__impl", (DL_FUNC) &savvy_rs_stats_power_one_sample_mean__impl, 4},
    {"savvy_rs_stats_power_paired_mean__impl", (DL_FUNC) &savvy_rs_stats_power_paired_mean__impl, 4},
    {"savvy_rs_stats_power_two_proportions__impl", (DL_FUNC) &savvy_rs_stats_power_two_proportions__impl, 5},
    {"savvy_rs_stats_power_two_sample_mean__impl", (DL_FUNC) &savvy_rs_stats_power_two_sample_mean__impl, 5},
    {"savvy_rs_stats_prc_auc__impl", (DL_FUNC) &savvy_rs_stats_prc_auc__impl, 4},
    {"savvy_rs_stats_prc_curve__impl", (DL_FUNC) &savvy_rs_stats_prc_curve__impl, 3},
    {"savvy_rs_stats_process_capability__impl", (DL_FUNC) &savvy_rs_stats_process_capability__impl, 7},
    {"savvy_rs_stats_proportion_confint__impl", (DL_FUNC) &savvy_rs_stats_proportion_confint__impl, 4},
    {"savvy_rs_stats_proportions_ztest__impl", (DL_FUNC) &savvy_rs_stats_proportions_ztest__impl, 4},
    {"savvy_rs_stats_qmc_integrate__impl", (DL_FUNC) &savvy_rs_stats_qmc_integrate__impl, 7},
    {"savvy_rs_stats_qmc_scale__impl", (DL_FUNC) &savvy_rs_stats_qmc_scale__impl, 3},
    {"savvy_rs_stats_qn_scale__impl", (DL_FUNC) &savvy_rs_stats_qn_scale__impl, 1},
    {"savvy_rs_stats_quantile__impl", (DL_FUNC) &savvy_rs_stats_quantile__impl, 3},
    {"savvy_rs_stats_quantile_sorted__impl", (DL_FUNC) &savvy_rs_stats_quantile_sorted__impl, 3},
    {"savvy_rs_stats_quantiles__impl", (DL_FUNC) &savvy_rs_stats_quantiles__impl, 3},
    {"savvy_rs_stats_r2_oos__impl", (DL_FUNC) &savvy_rs_stats_r2_oos__impl, 3},
    {"savvy_rs_stats_rank_data__impl", (DL_FUNC) &savvy_rs_stats_rank_data__impl, 2},
    {"savvy_rs_stats_rank_gauss__impl", (DL_FUNC) &savvy_rs_stats_rank_gauss__impl, 2},
    {"savvy_rs_stats_raps_prediction_sets__impl", (DL_FUNC) &savvy_rs_stats_raps_prediction_sets__impl, 9},
    {"savvy_rs_stats_ratio_metric_ab_test__impl", (DL_FUNC) &savvy_rs_stats_ratio_metric_ab_test__impl, 5},
    {"savvy_rs_stats_rayleigh_test__impl", (DL_FUNC) &savvy_rs_stats_rayleigh_test__impl, 1},
    {"savvy_rs_stats_rcps_threshold__impl", (DL_FUNC) &savvy_rs_stats_rcps_threshold__impl, 5},
    {"savvy_rs_stats_relative_risk_2x2__impl", (DL_FUNC) &savvy_rs_stats_relative_risk_2x2__impl, 5},
    {"savvy_rs_stats_rm_anova__impl", (DL_FUNC) &savvy_rs_stats_rm_anova__impl, 1},
    {"savvy_rs_stats_roc_curve__impl", (DL_FUNC) &savvy_rs_stats_roc_curve__impl, 3},
    {"savvy_rs_stats_romano_wolf_stepdown__impl", (DL_FUNC) &savvy_rs_stats_romano_wolf_stepdown__impl, 2},
    {"savvy_rs_stats_runs_test__impl", (DL_FUNC) &savvy_rs_stats_runs_test__impl, 1},
    {"savvy_rs_stats_sample_size_anova_oneway__impl", (DL_FUNC) &savvy_rs_stats_sample_size_anova_oneway__impl, 4},
    {"savvy_rs_stats_sample_size_chi2_gof__impl", (DL_FUNC) &savvy_rs_stats_sample_size_chi2_gof__impl, 4},
    {"savvy_rs_stats_sample_size_correlation__impl", (DL_FUNC) &savvy_rs_stats_sample_size_correlation__impl, 4},
    {"savvy_rs_stats_sample_size_log_rank__impl", (DL_FUNC) &savvy_rs_stats_sample_size_log_rank__impl, 5},
    {"savvy_rs_stats_sample_size_one_sample_mean__impl", (DL_FUNC) &savvy_rs_stats_sample_size_one_sample_mean__impl, 4},
    {"savvy_rs_stats_sample_size_paired_mean__impl", (DL_FUNC) &savvy_rs_stats_sample_size_paired_mean__impl, 4},
    {"savvy_rs_stats_sample_size_two_proportions__impl", (DL_FUNC) &savvy_rs_stats_sample_size_two_proportions__impl, 5},
    {"savvy_rs_stats_sample_size_two_sample_mean__impl", (DL_FUNC) &savvy_rs_stats_sample_size_two_sample_mean__impl, 5},
    {"savvy_rs_stats_shannon_entropy__impl", (DL_FUNC) &savvy_rs_stats_shannon_entropy__impl, 3},
    {"savvy_rs_stats_shapiro_wilk__impl", (DL_FUNC) &savvy_rs_stats_shapiro_wilk__impl, 1},
    {"savvy_rs_stats_sign_test__impl", (DL_FUNC) &savvy_rs_stats_sign_test__impl, 3},
    {"savvy_rs_stats_sinkhorn_divergence__impl", (DL_FUNC) &savvy_rs_stats_sinkhorn_divergence__impl, 8},
    {"savvy_rs_stats_sinkhorn_ot__impl", (DL_FUNC) &savvy_rs_stats_sinkhorn_ot__impl, 6},
    {"savvy_rs_stats_skewness__impl", (DL_FUNC) &savvy_rs_stats_skewness__impl, 2},
    {"savvy_rs_stats_sn_scale__impl", (DL_FUNC) &savvy_rs_stats_sn_scale__impl, 1},
    {"savvy_rs_stats_sobol_sensitivity_indices__impl", (DL_FUNC) &savvy_rs_stats_sobol_sensitivity_indices__impl, 7},
    {"savvy_rs_stats_somers_d__impl", (DL_FUNC) &savvy_rs_stats_somers_d__impl, 3},
    {"savvy_rs_stats_spc_constants__impl", (DL_FUNC) &savvy_rs_stats_spc_constants__impl, 1},
    {"savvy_rs_stats_spearman_corr__impl", (DL_FUNC) &savvy_rs_stats_spearman_corr__impl, 3},
    {"savvy_rs_stats_spearman_corr_from_ranks__impl", (DL_FUNC) &savvy_rs_stats_spearman_corr_from_ranks__impl, 2},
    {"savvy_rs_stats_spearman_corr_matrix__impl", (DL_FUNC) &savvy_rs_stats_spearman_corr_matrix__impl, 1},
    {"savvy_rs_stats_spearman_corr_nan__impl", (DL_FUNC) &savvy_rs_stats_spearman_corr_nan__impl, 2},
    {"savvy_rs_stats_split_conformal_regression__impl", (DL_FUNC) &savvy_rs_stats_split_conformal_regression__impl, 4},
    {"savvy_rs_stats_statistical_power__impl", (DL_FUNC) &savvy_rs_stats_statistical_power__impl, 3},
    {"savvy_rs_stats_std_dev__impl", (DL_FUNC) &savvy_rs_stats_std_dev__impl, 2},
    {"savvy_rs_stats_studentized_range_sf__impl", (DL_FUNC) &savvy_rs_stats_studentized_range_sf__impl, 3},
    {"savvy_rs_stats_t_test_one_sample__impl", (DL_FUNC) &savvy_rs_stats_t_test_one_sample__impl, 3},
    {"savvy_rs_stats_t_test_paired__impl", (DL_FUNC) &savvy_rs_stats_t_test_paired__impl, 3},
    {"savvy_rs_stats_t_test_two_sample__impl", (DL_FUNC) &savvy_rs_stats_t_test_two_sample__impl, 4},
    {"savvy_rs_stats_tost_1samp__impl", (DL_FUNC) &savvy_rs_stats_tost_1samp__impl, 3},
    {"savvy_rs_stats_tost_correlation__impl", (DL_FUNC) &savvy_rs_stats_tost_correlation__impl, 4},
    {"savvy_rs_stats_tost_ind__impl", (DL_FUNC) &savvy_rs_stats_tost_ind__impl, 5},
    {"savvy_rs_stats_tost_paired__impl", (DL_FUNC) &savvy_rs_stats_tost_paired__impl, 4},
    {"savvy_rs_stats_tost_two_proportions__impl", (DL_FUNC) &savvy_rs_stats_tost_two_proportions__impl, 6},
    {"savvy_rs_stats_trim_and_fill__impl", (DL_FUNC) &savvy_rs_stats_trim_and_fill__impl, 6},
    {"savvy_rs_stats_trimmed_mean__impl", (DL_FUNC) &savvy_rs_stats_trimmed_mean__impl, 2},
    {"savvy_rs_stats_tukey_hsd__impl", (DL_FUNC) &savvy_rs_stats_tukey_hsd__impl, 2},
    {"savvy_rs_stats_u_chart__impl", (DL_FUNC) &savvy_rs_stats_u_chart__impl, 2},
    {"savvy_rs_stats_variance__impl", (DL_FUNC) &savvy_rs_stats_variance__impl, 2},
    {"savvy_rs_stats_wasserstein_1d__impl", (DL_FUNC) &savvy_rs_stats_wasserstein_1d__impl, 5},
    {"savvy_rs_stats_watson_williams_test__impl", (DL_FUNC) &savvy_rs_stats_watson_williams_test__impl, 1},
    {"savvy_rs_stats_weighted_conformal_regression__impl", (DL_FUNC) &savvy_rs_stats_weighted_conformal_regression__impl, 6},
    {"savvy_rs_stats_weighted_cov_corr__impl", (DL_FUNC) &savvy_rs_stats_weighted_cov_corr__impl, 5},
    {"savvy_rs_stats_weighted_mean__impl", (DL_FUNC) &savvy_rs_stats_weighted_mean__impl, 2},
    {"savvy_rs_stats_weighted_summary__impl", (DL_FUNC) &savvy_rs_stats_weighted_summary__impl, 5},
    {"savvy_rs_stats_weighted_variance__impl", (DL_FUNC) &savvy_rs_stats_weighted_variance__impl, 3},
    {"savvy_rs_stats_weighted_zscore__impl", (DL_FUNC) &savvy_rs_stats_weighted_zscore__impl, 3},
    {"savvy_rs_stats_welch_anova__impl", (DL_FUNC) &savvy_rs_stats_welch_anova__impl, 1},
    {"savvy_rs_stats_wilcoxon_signed_rank__impl", (DL_FUNC) &savvy_rs_stats_wilcoxon_signed_rank__impl, 5},
    {"savvy_rs_stats_winsorize__impl", (DL_FUNC) &savvy_rs_stats_winsorize__impl, 3},
    {"savvy_rs_stats_winsorize_bounds__impl", (DL_FUNC) &savvy_rs_stats_winsorize_bounds__impl, 4},
    {"savvy_rs_stats_wls_1d__impl", (DL_FUNC) &savvy_rs_stats_wls_1d__impl, 3},
    {"savvy_rs_stats_xbar_r_chart__impl", (DL_FUNC) &savvy_rs_stats_xbar_r_chart__impl, 1},
    {"savvy_rs_stats_xbar_s_chart__impl", (DL_FUNC) &savvy_rs_stats_xbar_s_chart__impl, 1},
    {"savvy_rs_stats_yeojohnson_llf__impl", (DL_FUNC) &savvy_rs_stats_yeojohnson_llf__impl, 2},
    {"savvy_rs_stats_yeojohnson_transform__impl", (DL_FUNC) &savvy_rs_stats_yeojohnson_transform__impl, 2},
    {"savvy_rs_stats_z_test_1samp__impl", (DL_FUNC) &savvy_rs_stats_z_test_1samp__impl, 4},
    {"savvy_rs_stats_z_test_2samp__impl", (DL_FUNC) &savvy_rs_stats_z_test_2samp__impl, 5},
    {"savvy_rs_stats_zscore__impl", (DL_FUNC) &savvy_rs_stats_zscore__impl, 2},
    {"savvy_rs_survey_calibrate_greg__impl", (DL_FUNC) &savvy_rs_survey_calibrate_greg__impl, 8},
    {"savvy_rs_survey_calibrate_greg_replicates__impl", (DL_FUNC) &savvy_rs_survey_calibrate_greg_replicates__impl, 8},
    {"savvy_rs_survey_coxph__impl", (DL_FUNC) &savvy_rs_survey_coxph__impl, 11},
    {"savvy_rs_survey_glm__impl", (DL_FUNC) &savvy_rs_survey_glm__impl, 13},
    {"savvy_rs_survey_glm_formula__impl", (DL_FUNC) &savvy_rs_survey_glm_formula__impl, 13},
    {"savvy_rs_survey_km__impl", (DL_FUNC) &savvy_rs_survey_km__impl, 5},
    {"savvy_rs_survey_mean__impl", (DL_FUNC) &savvy_rs_survey_mean__impl, 5},
    {"savvy_rs_survey_post_stratify__impl", (DL_FUNC) &savvy_rs_survey_post_stratify__impl, 3},
    {"savvy_rs_survey_post_stratify_replicates__impl", (DL_FUNC) &savvy_rs_survey_post_stratify_replicates__impl, 3},
    {"savvy_rs_survey_quantile__impl", (DL_FUNC) &savvy_rs_survey_quantile__impl, 6},
    {"savvy_rs_survey_rake__impl", (DL_FUNC) &savvy_rs_survey_rake__impl, 4},
    {"savvy_rs_survey_rake_replicates__impl", (DL_FUNC) &savvy_rs_survey_rake_replicates__impl, 4},
    {"savvy_rs_survey_ratio__impl", (DL_FUNC) &savvy_rs_survey_ratio__impl, 5},
    {"savvy_rs_survey_sae_fay_herriot__impl", (DL_FUNC) &savvy_rs_survey_sae_fay_herriot__impl, 8},
    {"savvy_rs_survey_total__impl", (DL_FUNC) &savvy_rs_survey_total__impl, 5},
    {"savvy_rs_survival_calibration__impl", (DL_FUNC) &savvy_rs_survival_calibration__impl, 5},
    {"savvy_rs_survival_concordance_index__impl", (DL_FUNC) &savvy_rs_survival_concordance_index__impl, 3},
    {"savvy_rs_survival_integrated_brier_score__impl", (DL_FUNC) &savvy_rs_survival_integrated_brier_score__impl, 6},
    {"savvy_rs_survival_ipcw_brier_score__impl", (DL_FUNC) &savvy_rs_survival_ipcw_brier_score__impl, 6},
    {"savvy_rs_survival_logrank_test__impl", (DL_FUNC) &savvy_rs_survival_logrank_test__impl, 7},
    {"savvy_rs_survival_logrank_trend_test__impl", (DL_FUNC) &savvy_rs_survival_logrank_trend_test__impl, 8},
    {"savvy_rs_survival_time_dependent_auc__impl", (DL_FUNC) &savvy_rs_survival_time_dependent_auc__impl, 6},
    {"savvy_rs_survival_uno_c_index__impl", (DL_FUNC) &savvy_rs_survival_uno_c_index__impl, 6},
    {"savvy_rs_tsa_acf__impl", (DL_FUNC) &savvy_rs_tsa_acf__impl, 3},
    {"savvy_rs_tsa_adf_test__impl", (DL_FUNC) &savvy_rs_tsa_adf_test__impl, 5},
    {"savvy_rs_tsa_andrews_bandwidth__impl", (DL_FUNC) &savvy_rs_tsa_andrews_bandwidth__impl, 2},
    {"savvy_rs_tsa_arch_lm_test__impl", (DL_FUNC) &savvy_rs_tsa_arch_lm_test__impl, 2},
    {"savvy_rs_tsa_ardl__impl", (DL_FUNC) &savvy_rs_tsa_ardl__impl, 10},
    {"savvy_rs_tsa_bds_test__impl", (DL_FUNC) &savvy_rs_tsa_bds_test__impl, 4},
    {"savvy_rs_tsa_binseg_detect__impl", (DL_FUNC) &savvy_rs_tsa_binseg_detect__impl, 10},
    {"savvy_rs_tsa_bipower_variation__impl", (DL_FUNC) &savvy_rs_tsa_bipower_variation__impl, 1},
    {"savvy_rs_tsa_bk_filter__impl", (DL_FUNC) &savvy_rs_tsa_bk_filter__impl, 4},
    {"savvy_rs_tsa_bns_jump_test__impl", (DL_FUNC) &savvy_rs_tsa_bns_jump_test__impl, 1},
    {"savvy_rs_tsa_bocpd_detect__impl", (DL_FUNC) &savvy_rs_tsa_bocpd_detect__impl, 9},
    {"savvy_rs_tsa_box_pierce_test__impl", (DL_FUNC) &savvy_rs_tsa_box_pierce_test__impl, 3},
    {"savvy_rs_tsa_burg__impl", (DL_FUNC) &savvy_rs_tsa_burg__impl, 3},
    {"savvy_rs_tsa_ccf__impl", (DL_FUNC) &savvy_rs_tsa_ccf__impl, 3},
    {"savvy_rs_tsa_cf_filter__impl", (DL_FUNC) &savvy_rs_tsa_cf_filter__impl, 4},
    {"savvy_rs_tsa_circular_block_bootstrap__impl", (DL_FUNC) &savvy_rs_tsa_circular_block_bootstrap__impl, 4},
    {"savvy_rs_tsa_clark_west_test__impl", (DL_FUNC) &savvy_rs_tsa_clark_west_test__impl, 4},
    {"savvy_rs_tsa_classical_decompose__impl", (DL_FUNC) &savvy_rs_tsa_classical_decompose__impl, 3},
    {"savvy_rs_tsa_cscv_overfitting_test__impl", (DL_FUNC) &savvy_rs_tsa_cscv_overfitting_test__impl, 7},
    {"savvy_rs_tsa_dcc_garch__impl", (DL_FUNC) &savvy_rs_tsa_dcc_garch__impl, 8},
    {"savvy_rs_tsa_df_gls_test__impl", (DL_FUNC) &savvy_rs_tsa_df_gls_test__impl, 5},
    {"savvy_rs_tsa_dfm__impl", (DL_FUNC) &savvy_rs_tsa_dfm__impl, 5},
    {"savvy_rs_tsa_diebold_mariano_test__impl", (DL_FUNC) &savvy_rs_tsa_diebold_mariano_test__impl, 8},
    {"savvy_rs_tsa_engle_granger_test__impl", (DL_FUNC) &savvy_rs_tsa_engle_granger_test__impl, 6},
    {"savvy_rs_tsa_es_acerbi_szekely_test__impl", (DL_FUNC) &savvy_rs_tsa_es_acerbi_szekely_test__impl, 5},
    {"savvy_rs_tsa_es_mcneil_frey_test__impl", (DL_FUNC) &savvy_rs_tsa_es_mcneil_frey_test__impl, 6},
    {"savvy_rs_tsa_ets__impl", (DL_FUNC) &savvy_rs_tsa_ets__impl, 8},
    {"savvy_rs_tsa_fit_ccr__impl", (DL_FUNC) &savvy_rs_tsa_fit_ccr__impl, 7},
    {"savvy_rs_tsa_fit_dols__impl", (DL_FUNC) &savvy_rs_tsa_fit_dols__impl, 9},
    {"savvy_rs_tsa_fit_fmols__impl", (DL_FUNC) &savvy_rs_tsa_fit_fmols__impl, 7},
    {"savvy_rs_tsa_forecast_runner__impl", (DL_FUNC) &savvy_rs_tsa_forecast_runner__impl, 4},
    {"savvy_rs_tsa_garch__impl", (DL_FUNC) &savvy_rs_tsa_garch__impl, 17},
    {"savvy_rs_tsa_hamilton_filter__impl", (DL_FUNC) &savvy_rs_tsa_hamilton_filter__impl, 3},
    {"savvy_rs_tsa_hannan_rissanen_arma__impl", (DL_FUNC) &savvy_rs_tsa_hannan_rissanen_arma__impl, 4},
    {"savvy_rs_tsa_hawkes_loglik_grad__impl", (DL_FUNC) &savvy_rs_tsa_hawkes_loglik_grad__impl, 6},
    {"savvy_rs_tsa_hawkes_simulate__impl", (DL_FUNC) &savvy_rs_tsa_hawkes_simulate__impl, 6},
    {"savvy_rs_tsa_hp_filter__impl", (DL_FUNC) &savvy_rs_tsa_hp_filter__impl, 2},
    {"savvy_rs_tsa_is_ar_stationary__impl", (DL_FUNC) &savvy_rs_tsa_is_ar_stationary__impl, 1},
    {"savvy_rs_tsa_johansen_test__impl", (DL_FUNC) &savvy_rs_tsa_johansen_test__impl, 3},
    {"savvy_rs_tsa_kalman_filter__impl", (DL_FUNC) &savvy_rs_tsa_kalman_filter__impl, 13},
    {"savvy_rs_tsa_kalman_smoother__impl", (DL_FUNC) &savvy_rs_tsa_kalman_smoother__impl, 12},
    {"savvy_rs_tsa_kernel_cpd_detect__impl", (DL_FUNC) &savvy_rs_tsa_kernel_cpd_detect__impl, 6},
    {"savvy_rs_tsa_kpss_test__impl", (DL_FUNC) &savvy_rs_tsa_kpss_test__impl, 3},
    {"savvy_rs_tsa_ljung_box_test__impl", (DL_FUNC) &savvy_rs_tsa_ljung_box_test__impl, 3},
    {"savvy_rs_tsa_local_projections__impl", (DL_FUNC) &savvy_rs_tsa_local_projections__impl, 6},
    {"savvy_rs_tsa_markov_switching__impl", (DL_FUNC) &savvy_rs_tsa_markov_switching__impl, 9},
    {"savvy_rs_tsa_model_confidence_set__impl", (DL_FUNC) &savvy_rs_tsa_model_confidence_set__impl, 6},
    {"savvy_rs_tsa_moving_block_bootstrap__impl", (DL_FUNC) &savvy_rs_tsa_moving_block_bootstrap__impl, 4},
    {"savvy_rs_tsa_mstl_decompose__impl", (DL_FUNC) &savvy_rs_tsa_mstl_decompose__impl, 5},
    {"savvy_rs_tsa_pacf__impl", (DL_FUNC) &savvy_rs_tsa_pacf__impl, 2},
    {"savvy_rs_tsa_pelt_detect__impl", (DL_FUNC) &savvy_rs_tsa_pelt_detect__impl, 9},
    {"savvy_rs_tsa_periodogram__impl", (DL_FUNC) &savvy_rs_tsa_periodogram__impl, 1},
    {"savvy_rs_tsa_phillips_ouliaris_test__impl", (DL_FUNC) &savvy_rs_tsa_phillips_ouliaris_test__impl, 6},
    {"savvy_rs_tsa_phillips_perron_test__impl", (DL_FUNC) &savvy_rs_tsa_phillips_perron_test__impl, 3},
    {"savvy_rs_tsa_politis_white_block_length__impl", (DL_FUNC) &savvy_rs_tsa_politis_white_block_length__impl, 1},
    {"savvy_rs_tsa_realized_kernel__impl", (DL_FUNC) &savvy_rs_tsa_realized_kernel__impl, 2},
    {"savvy_rs_tsa_realized_variance__impl", (DL_FUNC) &savvy_rs_tsa_realized_variance__impl, 1},
    {"savvy_rs_tsa_reconcile_forecasts__impl", (DL_FUNC) &savvy_rs_tsa_reconcile_forecasts__impl, 7},
    {"savvy_rs_tsa_reconcile_permbu__impl", (DL_FUNC) &savvy_rs_tsa_reconcile_permbu__impl, 4},
    {"savvy_rs_tsa_seasonal_naive_forecast__impl", (DL_FUNC) &savvy_rs_tsa_seasonal_naive_forecast__impl, 4},
    {"savvy_rs_tsa_select_var_order__impl", (DL_FUNC) &savvy_rs_tsa_select_var_order__impl, 3},
    {"savvy_rs_tsa_simulation_smoother__impl", (DL_FUNC) &savvy_rs_tsa_simulation_smoother__impl, 14},
    {"savvy_rs_tsa_spa_test__impl", (DL_FUNC) &savvy_rs_tsa_spa_test__impl, 6},
    {"savvy_rs_tsa_stationary_bootstrap__impl", (DL_FUNC) &savvy_rs_tsa_stationary_bootstrap__impl, 4},
    {"savvy_rs_tsa_stl_decompose__impl", (DL_FUNC) &savvy_rs_tsa_stl_decompose__impl, 11},
    {"savvy_rs_tsa_svar__impl", (DL_FUNC) &savvy_rs_tsa_svar__impl, 8},
    {"savvy_rs_tsa_theta__impl", (DL_FUNC) &savvy_rs_tsa_theta__impl, 4},
    {"savvy_rs_tsa_ucm__impl", (DL_FUNC) &savvy_rs_tsa_ucm__impl, 6},
    {"savvy_rs_tsa_var__impl", (DL_FUNC) &savvy_rs_tsa_var__impl, 10},
    {"savvy_rs_tsa_var_christoffersen_test__impl", (DL_FUNC) &savvy_rs_tsa_var_christoffersen_test__impl, 3},
    {"savvy_rs_tsa_var_kupiec_test__impl", (DL_FUNC) &savvy_rs_tsa_var_kupiec_test__impl, 3},
    {"savvy_rs_tsa_variance_ratio_test__impl", (DL_FUNC) &savvy_rs_tsa_variance_ratio_test__impl, 2},
    {"savvy_rs_tsa_vecm__impl", (DL_FUNC) &savvy_rs_tsa_vecm__impl, 5},
    {"savvy_rs_tsa_welch_psd__impl", (DL_FUNC) &savvy_rs_tsa_welch_psd__impl, 3},
    {"savvy_rs_tsa_yule_walker__impl", (DL_FUNC) &savvy_rs_tsa_yule_walker__impl, 4},
    {"savvy_rs_tsa_zivot_andrews_test__impl", (DL_FUNC) &savvy_rs_tsa_zivot_andrews_test__impl, 6},
    {"savvy_AalenAdditiveHandle_cumulative_coef_at__impl", (DL_FUNC) &savvy_AalenAdditiveHandle_cumulative_coef_at__impl, 2},
    {"savvy_AalenAdditiveHandle_fit__impl", (DL_FUNC) &savvy_AalenAdditiveHandle_fit__impl, 10},
    {"savvy_AalenAdditiveHandle_info__impl", (DL_FUNC) &savvy_AalenAdditiveHandle_info__impl, 1},
    {"savvy_AalenJohansenHandle_cif_at__impl", (DL_FUNC) &savvy_AalenJohansenHandle_cif_at__impl, 2},
    {"savvy_AalenJohansenHandle_fit__impl", (DL_FUNC) &savvy_AalenJohansenHandle_fit__impl, 4},
    {"savvy_AalenJohansenHandle_table__impl", (DL_FUNC) &savvy_AalenJohansenHandle_table__impl, 1},
    {"savvy_AftHandle_coef__impl", (DL_FUNC) &savvy_AftHandle_coef__impl, 1},
    {"savvy_AftHandle_coef_table__impl", (DL_FUNC) &savvy_AftHandle_coef_table__impl, 2},
    {"savvy_AftHandle_confint__impl", (DL_FUNC) &savvy_AftHandle_confint__impl, 2},
    {"savvy_AftHandle_diagnostics__impl", (DL_FUNC) &savvy_AftHandle_diagnostics__impl, 1},
    {"savvy_AftHandle_fit_formula__impl", (DL_FUNC) &savvy_AftHandle_fit_formula__impl, 13},
    {"savvy_AftHandle_fit_matrix__impl", (DL_FUNC) &savvy_AftHandle_fit_matrix__impl, 14},
    {"savvy_AftHandle_predict_df__impl", (DL_FUNC) &savvy_AftHandle_predict_df__impl, 4},
    {"savvy_AftHandle_predict_matrix__impl", (DL_FUNC) &savvy_AftHandle_predict_matrix__impl, 4},
    {"savvy_AftHandle_summary_text__impl", (DL_FUNC) &savvy_AftHandle_summary_text__impl, 1},
    {"savvy_AftHandle_vcov_matrix__impl", (DL_FUNC) &savvy_AftHandle_vcov_matrix__impl, 1},
    {"savvy_ArimaHandle_ar_coefs__impl", (DL_FUNC) &savvy_ArimaHandle_ar_coefs__impl, 1},
    {"savvy_ArimaHandle_coef__impl", (DL_FUNC) &savvy_ArimaHandle_coef__impl, 1},
    {"savvy_ArimaHandle_coef_table__impl", (DL_FUNC) &savvy_ArimaHandle_coef_table__impl, 2},
    {"savvy_ArimaHandle_confint__impl", (DL_FUNC) &savvy_ArimaHandle_confint__impl, 2},
    {"savvy_ArimaHandle_diagnostics__impl", (DL_FUNC) &savvy_ArimaHandle_diagnostics__impl, 1},
    {"savvy_ArimaHandle_fit__impl", (DL_FUNC) &savvy_ArimaHandle_fit__impl, 13},
    {"savvy_ArimaHandle_fit_auto__impl", (DL_FUNC) &savvy_ArimaHandle_fit_auto__impl, 12},
    {"savvy_ArimaHandle_forecast__impl", (DL_FUNC) &savvy_ArimaHandle_forecast__impl, 4},
    {"savvy_ArimaHandle_ma_coefs__impl", (DL_FUNC) &savvy_ArimaHandle_ma_coefs__impl, 1},
    {"savvy_ArimaHandle_residuals__impl", (DL_FUNC) &savvy_ArimaHandle_residuals__impl, 1},
    {"savvy_ArimaHandle_summary_text__impl", (DL_FUNC) &savvy_ArimaHandle_summary_text__impl, 1},
    {"savvy_ArimaHandle_vcov_matrix__impl", (DL_FUNC) &savvy_ArimaHandle_vcov_matrix__impl, 1},
    {"savvy_AutoCesHandle_fit__impl", (DL_FUNC) &savvy_AutoCesHandle_fit__impl, 4},
    {"savvy_AutoCesHandle_forecast__impl", (DL_FUNC) &savvy_AutoCesHandle_forecast__impl, 3},
    {"savvy_AutoCesHandle_to_list__impl", (DL_FUNC) &savvy_AutoCesHandle_to_list__impl, 1},
    {"savvy_BSplineBasisHandle_details__impl", (DL_FUNC) &savvy_BSplineBasisHandle_details__impl, 1},
    {"savvy_BSplineBasisHandle_eval__impl", (DL_FUNC) &savvy_BSplineBasisHandle_eval__impl, 2},
    {"savvy_BSplineBasisHandle_fit__impl", (DL_FUNC) &savvy_BSplineBasisHandle_fit__impl, 4},
    {"savvy_BamHandle_fit__impl", (DL_FUNC) &savvy_BamHandle_fit__impl, 20},
    {"savvy_BamHandle_predict__impl", (DL_FUNC) &savvy_BamHandle_predict__impl, 5},
    {"savvy_BamHandle_predict_terms__impl", (DL_FUNC) &savvy_BamHandle_predict_terms__impl, 2},
    {"savvy_BamHandle_to_list__impl", (DL_FUNC) &savvy_BamHandle_to_list__impl, 1},
    {"savvy_BartHandle_details__impl", (DL_FUNC) &savvy_BartHandle_details__impl, 1},
    {"savvy_BartHandle_fit__impl", (DL_FUNC) &savvy_BartHandle_fit__impl, 17},
    {"savvy_BartHandle_idata__impl", (DL_FUNC) &savvy_BartHandle_idata__impl, 1},
    {"savvy_BartHandle_predict__impl", (DL_FUNC) &savvy_BartHandle_predict__impl, 4},
    {"savvy_BartHandle_predict_draws__impl", (DL_FUNC) &savvy_BartHandle_predict_draws__impl, 2},
    {"savvy_BartHandle_predict_mean__impl", (DL_FUNC) &savvy_BartHandle_predict_mean__impl, 2},
    {"savvy_BayesCompiledModelHandle_constrain_draw__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_constrain_draw__impl, 2},
    {"savvy_BayesCompiledModelHandle_eval_logp__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_eval_logp__impl, 2},
    {"savvy_BayesCompiledModelHandle_eval_logp_and_grad__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_eval_logp_and_grad__impl, 2},
    {"savvy_BayesCompiledModelHandle_eval_marginal_laplace__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_eval_marginal_laplace__impl, 8},
    {"savvy_BayesCompiledModelHandle_eval_pointwise_log_lik__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_eval_pointwise_log_lik__impl, 2},
    {"savvy_BayesCompiledModelHandle_fit_advi__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_fit_advi__impl, 8},
    {"savvy_BayesCompiledModelHandle_fit_laplace__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_fit_laplace__impl, 5},
    {"savvy_BayesCompiledModelHandle_fit_marginal_laplace__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_fit_marginal_laplace__impl, 12},
    {"savvy_BayesCompiledModelHandle_fit_pathfinder__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_fit_pathfinder__impl, 6},
    {"savvy_BayesCompiledModelHandle_n_obs__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_n_obs__impl, 1},
    {"savvy_BayesCompiledModelHandle_obs_names__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_obs_names__impl, 1},
    {"savvy_BayesCompiledModelHandle_param_names__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_param_names__impl, 1},
    {"savvy_BayesCompiledModelHandle_sample_hmc__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_hmc__impl, 10},
    {"savvy_BayesCompiledModelHandle_sample_mclmc__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_mclmc__impl, 13},
    {"savvy_BayesCompiledModelHandle_sample_metropolis__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_metropolis__impl, 8},
    {"savvy_BayesCompiledModelHandle_sample_nuts__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_nuts__impl, 10},
    {"savvy_BayesCompiledModelHandle_sample_posterior_predictive__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_posterior_predictive__impl, 3},
    {"savvy_BayesCompiledModelHandle_sample_prior_predictive__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_prior_predictive__impl, 3},
    {"savvy_BayesCompiledModelHandle_sample_slice__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_slice__impl, 8},
    {"savvy_BayesCompiledModelHandle_sample_smc__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_smc__impl, 8},
    {"savvy_BayesCompiledModelHandle_sample_walnuts__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_sample_walnuts__impl, 17},
    {"savvy_BayesCompiledModelHandle_unconstrained_dim__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_unconstrained_dim__impl, 1},
    {"savvy_BayesCompiledModelHandle_unconstrained_names__impl", (DL_FUNC) &savvy_BayesCompiledModelHandle_unconstrained_names__impl, 1},
    {"savvy_BayesFormulaModelHandle_binomial_trials__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_binomial_trials__impl, 1},
    {"savvy_BayesFormulaModelHandle_centered_predictors__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_centered_predictors__impl, 1},
    {"savvy_BayesFormulaModelHandle_compiled__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_compiled__impl, 1},
    {"savvy_BayesFormulaModelHandle_eval_marginal_laplace__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_eval_marginal_laplace__impl, 8},
    {"savvy_BayesFormulaModelHandle_eval_pointwise_log_lik__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_eval_pointwise_log_lik__impl, 2},
    {"savvy_BayesFormulaModelHandle_family__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_family__impl, 1},
    {"savvy_BayesFormulaModelHandle_fit_advi__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_fit_advi__impl, 8},
    {"savvy_BayesFormulaModelHandle_fit_laplace__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_fit_laplace__impl, 5},
    {"savvy_BayesFormulaModelHandle_fit_marginal_laplace__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_fit_marginal_laplace__impl, 12},
    {"savvy_BayesFormulaModelHandle_fit_pathfinder__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_fit_pathfinder__impl, 6},
    {"savvy_BayesFormulaModelHandle_fixed_effect_names__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_fixed_effect_names__impl, 1},
    {"savvy_BayesFormulaModelHandle_has_intercept__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_has_intercept__impl, 1},
    {"savvy_BayesFormulaModelHandle_kept_rows__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_kept_rows__impl, 1},
    {"savvy_BayesFormulaModelHandle_n_obs__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_n_obs__impl, 1},
    {"savvy_BayesFormulaModelHandle_new__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_new__impl, 12},
    {"savvy_BayesFormulaModelHandle_param_names__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_param_names__impl, 1},
    {"savvy_BayesFormulaModelHandle_predictor_means__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_predictor_means__impl, 1},
    {"savvy_BayesFormulaModelHandle_predictor_sds__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_predictor_sds__impl, 1},
    {"savvy_BayesFormulaModelHandle_random_effect_blocks__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_random_effect_blocks__impl, 1},
    {"savvy_BayesFormulaModelHandle_random_effects_param__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_random_effects_param__impl, 1},
    {"savvy_BayesFormulaModelHandle_response__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_response__impl, 1},
    {"savvy_BayesFormulaModelHandle_sample_hmc__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_hmc__impl, 10},
    {"savvy_BayesFormulaModelHandle_sample_mclmc__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_mclmc__impl, 13},
    {"savvy_BayesFormulaModelHandle_sample_metropolis__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_metropolis__impl, 8},
    {"savvy_BayesFormulaModelHandle_sample_nuts__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_nuts__impl, 10},
    {"savvy_BayesFormulaModelHandle_sample_posterior_predictive__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_posterior_predictive__impl, 3},
    {"savvy_BayesFormulaModelHandle_sample_slice__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_slice__impl, 8},
    {"savvy_BayesFormulaModelHandle_sample_smc__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_smc__impl, 8},
    {"savvy_BayesFormulaModelHandle_sample_walnuts__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_sample_walnuts__impl, 17},
    {"savvy_BayesFormulaModelHandle_theta_indices__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_theta_indices__impl, 1},
    {"savvy_BayesFormulaModelHandle_u_indices__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_u_indices__impl, 1},
    {"savvy_BayesFormulaModelHandle_unconstrained_dim__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_unconstrained_dim__impl, 1},
    {"savvy_BayesFormulaModelHandle_unconstrained_names__impl", (DL_FUNC) &savvy_BayesFormulaModelHandle_unconstrained_names__impl, 1},
    {"savvy_BayesIdataHandle_bfmi__impl", (DL_FUNC) &savvy_BayesIdataHandle_bfmi__impl, 1},
    {"savvy_BayesIdataHandle_diagnostics__impl", (DL_FUNC) &savvy_BayesIdataHandle_diagnostics__impl, 1},
    {"savvy_BayesIdataHandle_draws_matrix__impl", (DL_FUNC) &savvy_BayesIdataHandle_draws_matrix__impl, 2},
    {"savvy_BayesIdataHandle_draws_table__impl", (DL_FUNC) &savvy_BayesIdataHandle_draws_table__impl, 1},
    {"savvy_BayesIdataHandle_log_likelihood__impl", (DL_FUNC) &savvy_BayesIdataHandle_log_likelihood__impl, 1},
    {"savvy_BayesIdataHandle_mclmc_diagnostics__impl", (DL_FUNC) &savvy_BayesIdataHandle_mclmc_diagnostics__impl, 1},
    {"savvy_BayesIdataHandle_param_names__impl", (DL_FUNC) &savvy_BayesIdataHandle_param_names__impl, 1},
    {"savvy_BayesIdataHandle_psis_loo__impl", (DL_FUNC) &savvy_BayesIdataHandle_psis_loo__impl, 1},
    {"savvy_BayesIdataHandle_summary__impl", (DL_FUNC) &savvy_BayesIdataHandle_summary__impl, 2},
    {"savvy_BayesIdataHandle_waic__impl", (DL_FUNC) &savvy_BayesIdataHandle_waic__impl, 1},
    {"savvy_BayesModelHandle_add_hsgp__impl", (DL_FUNC) &savvy_BayesModelHandle_add_hsgp__impl, 9},
    {"savvy_BayesModelHandle_add_potential__impl", (DL_FUNC) &savvy_BayesModelHandle_add_potential__impl, 3},
    {"savvy_BayesModelHandle_beta__impl", (DL_FUNC) &savvy_BayesModelHandle_beta__impl, 4},
    {"savvy_BayesModelHandle_beta_vec__impl", (DL_FUNC) &savvy_BayesModelHandle_beta_vec__impl, 5},
    {"savvy_BayesModelHandle_cauchy__impl", (DL_FUNC) &savvy_BayesModelHandle_cauchy__impl, 4},
    {"savvy_BayesModelHandle_compile__impl", (DL_FUNC) &savvy_BayesModelHandle_compile__impl, 1},
    {"savvy_BayesModelHandle_deterministic__impl", (DL_FUNC) &savvy_BayesModelHandle_deterministic__impl, 5},
    {"savvy_BayesModelHandle_dirichlet__impl", (DL_FUNC) &savvy_BayesModelHandle_dirichlet__impl, 3},
    {"savvy_BayesModelHandle_dirichlet_vars__impl", (DL_FUNC) &savvy_BayesModelHandle_dirichlet_vars__impl, 3},
    {"savvy_BayesModelHandle_dot__impl", (DL_FUNC) &savvy_BayesModelHandle_dot__impl, 4},
    {"savvy_BayesModelHandle_eval_marginal_laplace__impl", (DL_FUNC) &savvy_BayesModelHandle_eval_marginal_laplace__impl, 8},
    {"savvy_BayesModelHandle_exponential__impl", (DL_FUNC) &savvy_BayesModelHandle_exponential__impl, 3},
    {"savvy_BayesModelHandle_exponential_vec__impl", (DL_FUNC) &savvy_BayesModelHandle_exponential_vec__impl, 4},
    {"savvy_BayesModelHandle_fit_advi__impl", (DL_FUNC) &savvy_BayesModelHandle_fit_advi__impl, 8},
    {"savvy_BayesModelHandle_fit_laplace__impl", (DL_FUNC) &savvy_BayesModelHandle_fit_laplace__impl, 5},
    {"savvy_BayesModelHandle_fit_marginal_laplace__impl", (DL_FUNC) &savvy_BayesModelHandle_fit_marginal_laplace__impl, 12},
    {"savvy_BayesModelHandle_fit_pathfinder__impl", (DL_FUNC) &savvy_BayesModelHandle_fit_pathfinder__impl, 6},
    {"savvy_BayesModelHandle_gamma__impl", (DL_FUNC) &savvy_BayesModelHandle_gamma__impl, 4},
    {"savvy_BayesModelHandle_gamma_vec__impl", (DL_FUNC) &savvy_BayesModelHandle_gamma_vec__impl, 5},
    {"savvy_BayesModelHandle_half_cauchy__impl", (DL_FUNC) &savvy_BayesModelHandle_half_cauchy__impl, 3},
    {"savvy_BayesModelHandle_half_normal__impl", (DL_FUNC) &savvy_BayesModelHandle_half_normal__impl, 3},
    {"savvy_BayesModelHandle_half_normal_vec__impl", (DL_FUNC) &savvy_BayesModelHandle_half_normal_vec__impl, 4},
    {"savvy_BayesModelHandle_hsgp_design_matrix__impl", (DL_FUNC) &savvy_BayesModelHandle_hsgp_design_matrix__impl, 3},
    {"savvy_BayesModelHandle_inverse_gamma__impl", (DL_FUNC) &savvy_BayesModelHandle_inverse_gamma__impl, 4},
    {"savvy_BayesModelHandle_laplace__impl", (DL_FUNC) &savvy_BayesModelHandle_laplace__impl, 4},
    {"savvy_BayesModelHandle_linear_combination__impl", (DL_FUNC) &savvy_BayesModelHandle_linear_combination__impl, 4},
    {"savvy_BayesModelHandle_lkj_cholesky__impl", (DL_FUNC) &savvy_BayesModelHandle_lkj_cholesky__impl, 4},
    {"savvy_BayesModelHandle_log_normal__impl", (DL_FUNC) &savvy_BayesModelHandle_log_normal__impl, 4},
    {"savvy_BayesModelHandle_logsumexp__impl", (DL_FUNC) &savvy_BayesModelHandle_logsumexp__impl, 3},
    {"savvy_BayesModelHandle_new__impl", (DL_FUNC) &savvy_BayesModelHandle_new__impl, 0},
    {"savvy_BayesModelHandle_normal__impl", (DL_FUNC) &savvy_BayesModelHandle_normal__impl, 4},
    {"savvy_BayesModelHandle_normal_vec__impl", (DL_FUNC) &savvy_BayesModelHandle_normal_vec__impl, 5},
    {"savvy_BayesModelHandle_observe_bernoulli__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_bernoulli__impl, 4},
    {"savvy_BayesModelHandle_observe_bernoulli_logit__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_bernoulli_logit__impl, 4},
    {"savvy_BayesModelHandle_observe_beta__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_beta__impl, 5},
    {"savvy_BayesModelHandle_observe_binomial__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_binomial__impl, 5},
    {"savvy_BayesModelHandle_observe_exponential__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_exponential__impl, 4},
    {"savvy_BayesModelHandle_observe_gamma__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_gamma__impl, 5},
    {"savvy_BayesModelHandle_observe_hsgp_normal__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_hsgp_normal__impl, 6},
    {"savvy_BayesModelHandle_observe_linear_bernoulli_logit__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_linear_bernoulli_logit__impl, 6},
    {"savvy_BayesModelHandle_observe_linear_normal__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_linear_normal__impl, 7},
    {"savvy_BayesModelHandle_observe_linear_poisson_log__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_linear_poisson_log__impl, 6},
    {"savvy_BayesModelHandle_observe_multinomial__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_multinomial__impl, 4},
    {"savvy_BayesModelHandle_observe_normal__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_normal__impl, 5},
    {"savvy_BayesModelHandle_observe_normal_known_sd__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_normal_known_sd__impl, 5},
    {"savvy_BayesModelHandle_observe_normal_vec__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_normal_vec__impl, 5},
    {"savvy_BayesModelHandle_observe_normal_vec_sd__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_normal_vec_sd__impl, 5},
    {"savvy_BayesModelHandle_observe_poisson__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_poisson__impl, 4},
    {"savvy_BayesModelHandle_observe_poisson_log__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_poisson_log__impl, 4},
    {"savvy_BayesModelHandle_observe_student_t__impl", (DL_FUNC) &savvy_BayesModelHandle_observe_student_t__impl, 6},
    {"savvy_BayesModelHandle_ordered_normal__impl", (DL_FUNC) &savvy_BayesModelHandle_ordered_normal__impl, 5},
    {"savvy_BayesModelHandle_param_names__impl", (DL_FUNC) &savvy_BayesModelHandle_param_names__impl, 1},
    {"savvy_BayesModelHandle_sample_hmc__impl", (DL_FUNC) &savvy_BayesModelHandle_sample_hmc__impl, 10},
    {"savvy_BayesModelHandle_sample_mclmc__impl", (DL_FUNC) &savvy_BayesModelHandle_sample_mclmc__impl, 13},
    {"savvy_BayesModelHandle_sample_metropolis__impl", (DL_FUNC) &savvy_BayesModelHandle_sample_metropolis__impl, 8},
    {"savvy_BayesModelHandle_sample_nuts__impl", (DL_FUNC) &savvy_BayesModelHandle_sample_nuts__impl, 10},
    {"savvy_BayesModelHandle_sample_slice__impl", (DL_FUNC) &savvy_BayesModelHandle_sample_slice__impl, 8},
    {"savvy_BayesModelHandle_sample_smc__impl", (DL_FUNC) &savvy_BayesModelHandle_sample_smc__impl, 8},
    {"savvy_BayesModelHandle_sample_walnuts__impl", (DL_FUNC) &savvy_BayesModelHandle_sample_walnuts__impl, 17},
    {"savvy_BayesModelHandle_student_t__impl", (DL_FUNC) &savvy_BayesModelHandle_student_t__impl, 5},
    {"savvy_BayesModelHandle_student_t_vec__impl", (DL_FUNC) &savvy_BayesModelHandle_student_t_vec__impl, 6},
    {"savvy_BayesModelHandle_sum__impl", (DL_FUNC) &savvy_BayesModelHandle_sum__impl, 3},
    {"savvy_BayesModelHandle_uniform__impl", (DL_FUNC) &savvy_BayesModelHandle_uniform__impl, 4},
    {"savvy_BivariateCopulaHandle_cdf__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_cdf__impl, 3},
    {"savvy_BivariateCopulaHandle_details__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_details__impl, 1},
    {"savvy_BivariateCopulaHandle_fit__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_fit__impl, 4},
    {"savvy_BivariateCopulaHandle_h_func__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_h_func__impl, 3},
    {"savvy_BivariateCopulaHandle_h_inv__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_h_inv__impl, 3},
    {"savvy_BivariateCopulaHandle_log_pdf__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_log_pdf__impl, 3},
    {"savvy_BivariateCopulaHandle_new_copula__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_new_copula__impl, 4},
    {"savvy_BivariateCopulaHandle_pdf__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_pdf__impl, 3},
    {"savvy_BivariateCopulaHandle_sample__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_sample__impl, 3},
    {"savvy_BivariateCopulaHandle_total_log_likelihood__impl", (DL_FUNC) &savvy_BivariateCopulaHandle_total_log_likelihood__impl, 3},
    {"savvy_CaHandle_details__impl", (DL_FUNC) &savvy_CaHandle_details__impl, 1},
    {"savvy_CaHandle_fit__impl", (DL_FUNC) &savvy_CaHandle_fit__impl, 2},
    {"savvy_CaHandle_project_supplementary_cols__impl", (DL_FUNC) &savvy_CaHandle_project_supplementary_cols__impl, 2},
    {"savvy_CaHandle_project_supplementary_rows__impl", (DL_FUNC) &savvy_CaHandle_project_supplementary_rows__impl, 2},
    {"savvy_CausalFitHandle_coef__impl", (DL_FUNC) &savvy_CausalFitHandle_coef__impl, 1},
    {"savvy_CausalFitHandle_coef_table__impl", (DL_FUNC) &savvy_CausalFitHandle_coef_table__impl, 2},
    {"savvy_CausalFitHandle_confint__impl", (DL_FUNC) &savvy_CausalFitHandle_confint__impl, 2},
    {"savvy_CausalFitHandle_diagnostics__impl", (DL_FUNC) &savvy_CausalFitHandle_diagnostics__impl, 1},
    {"savvy_CausalFitHandle_dml_multiplier_bootstrap__impl", (DL_FUNC) &savvy_CausalFitHandle_dml_multiplier_bootstrap__impl, 5},
    {"savvy_CausalFitHandle_dml_sensitivity__impl", (DL_FUNC) &savvy_CausalFitHandle_dml_sensitivity__impl, 7},
    {"savvy_CausalFitHandle_fit_aipw__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_aipw__impl, 10},
    {"savvy_CausalFitHandle_fit_did_cs__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_did_cs__impl, 11},
    {"savvy_CausalFitHandle_fit_did_twfe__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_did_twfe__impl, 8},
    {"savvy_CausalFitHandle_fit_dml_apo__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_apo__impl, 13},
    {"savvy_CausalFitHandle_fit_dml_apo_contrast__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_apo_contrast__impl, 14},
    {"savvy_CausalFitHandle_fit_dml_did__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_did__impl, 13},
    {"savvy_CausalFitHandle_fit_dml_did_cs__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_did_cs__impl, 12},
    {"savvy_CausalFitHandle_fit_dml_iivm__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_iivm__impl, 13},
    {"savvy_CausalFitHandle_fit_dml_irm__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_irm__impl, 11},
    {"savvy_CausalFitHandle_fit_dml_pliv__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_pliv__impl, 12},
    {"savvy_CausalFitHandle_fit_dml_plr__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_plr__impl, 10},
    {"savvy_CausalFitHandle_fit_dml_ssm__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_dml_ssm__impl, 13},
    {"savvy_CausalFitHandle_fit_ipw__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_ipw__impl, 10},
    {"savvy_CausalFitHandle_fit_iv_2sls__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_iv_2sls__impl, 12},
    {"savvy_CausalFitHandle_fit_psm__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_psm__impl, 10},
    {"savvy_CausalFitHandle_fit_rd_sharp__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_rd_sharp__impl, 7},
    {"savvy_CausalFitHandle_fit_synth_control__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_synth_control__impl, 5},
    {"savvy_CausalFitHandle_fit_tmle__impl", (DL_FUNC) &savvy_CausalFitHandle_fit_tmle__impl, 12},
    {"savvy_CausalFitHandle_summary_text__impl", (DL_FUNC) &savvy_CausalFitHandle_summary_text__impl, 1},
    {"savvy_CausalFitHandle_vcov_matrix__impl", (DL_FUNC) &savvy_CausalFitHandle_vcov_matrix__impl, 1},
    {"savvy_CausalForestDmlHandle_details__impl", (DL_FUNC) &savvy_CausalForestDmlHandle_details__impl, 1},
    {"savvy_CausalForestDmlHandle_effect__impl", (DL_FUNC) &savvy_CausalForestDmlHandle_effect__impl, 2},
    {"savvy_CausalForestDmlHandle_effect_interval__impl", (DL_FUNC) &savvy_CausalForestDmlHandle_effect_interval__impl, 3},
    {"savvy_CausalForestDmlHandle_fit__impl", (DL_FUNC) &savvy_CausalForestDmlHandle_fit__impl, 17},
    {"savvy_CausalForestHandle_fit__impl", (DL_FUNC) &savvy_CausalForestHandle_fit__impl, 10},
    {"savvy_CausalForestHandle_info__impl", (DL_FUNC) &savvy_CausalForestHandle_info__impl, 1},
    {"savvy_CausalForestHandle_predict__impl", (DL_FUNC) &savvy_CausalForestHandle_predict__impl, 2},
    {"savvy_CausalForestHandle_predict_with_se__impl", (DL_FUNC) &savvy_CausalForestHandle_predict_with_se__impl, 3},
    {"savvy_CausalForestHandle_variable_importances__impl", (DL_FUNC) &savvy_CausalForestHandle_variable_importances__impl, 1},
    {"savvy_CausalGraphHandle_directed_adjacency__impl", (DL_FUNC) &savvy_CausalGraphHandle_directed_adjacency__impl, 1},
    {"savvy_CausalGraphHandle_endpoint_matrix__impl", (DL_FUNC) &savvy_CausalGraphHandle_endpoint_matrix__impl, 1},
    {"savvy_CausalGraphHandle_find_backdoor_sets__impl", (DL_FUNC) &savvy_CausalGraphHandle_find_backdoor_sets__impl, 3},
    {"savvy_CausalGraphHandle_find_frontdoor_sets__impl", (DL_FUNC) &savvy_CausalGraphHandle_find_frontdoor_sets__impl, 3},
    {"savvy_CausalGraphHandle_find_ivs__impl", (DL_FUNC) &savvy_CausalGraphHandle_find_ivs__impl, 4},
    {"savvy_CausalGraphHandle_from_edges__impl", (DL_FUNC) &savvy_CausalGraphHandle_from_edges__impl, 5},
    {"savvy_CausalGraphHandle_identify__impl", (DL_FUNC) &savvy_CausalGraphHandle_identify__impl, 3},
    {"savvy_CausalGraphHandle_is_d_separated__impl", (DL_FUNC) &savvy_CausalGraphHandle_is_d_separated__impl, 4},
    {"savvy_CausalGraphHandle_nodes__impl", (DL_FUNC) &savvy_CausalGraphHandle_nodes__impl, 1},
    {"savvy_CausalGraphHandle_topological_order__impl", (DL_FUNC) &savvy_CausalGraphHandle_topological_order__impl, 1},
    {"savvy_CcaHandle_details__impl", (DL_FUNC) &savvy_CcaHandle_details__impl, 1},
    {"savvy_CcaHandle_fit__impl", (DL_FUNC) &savvy_CcaHandle_fit__impl, 5},
    {"savvy_CompositionalPredHandle_details__impl", (DL_FUNC) &savvy_CompositionalPredHandle_details__impl, 1},
    {"savvy_CompositionalPredHandle_fit__impl", (DL_FUNC) &savvy_CompositionalPredHandle_fit__impl, 4},
    {"savvy_CompositionalPredHandle_predict__impl", (DL_FUNC) &savvy_CompositionalPredHandle_predict__impl, 2},
    {"savvy_CompositionalRegHandle_details__impl", (DL_FUNC) &savvy_CompositionalRegHandle_details__impl, 1},
    {"savvy_CompositionalRegHandle_fit__impl", (DL_FUNC) &savvy_CompositionalRegHandle_fit__impl, 5},
    {"savvy_CompositionalRegHandle_predict__impl", (DL_FUNC) &savvy_CompositionalRegHandle_predict__impl, 2},
    {"savvy_CompoundIdataHandle_continuous__impl", (DL_FUNC) &savvy_CompoundIdataHandle_continuous__impl, 1},
    {"savvy_CompoundIdataHandle_details__impl", (DL_FUNC) &savvy_CompoundIdataHandle_details__impl, 1},
    {"savvy_CompoundIdataHandle_discrete_param_chains__impl", (DL_FUNC) &savvy_CompoundIdataHandle_discrete_param_chains__impl, 2},
    {"savvy_CompoundIdataHandle_sample__impl", (DL_FUNC) &savvy_CompoundIdataHandle_sample__impl, 23},
    {"savvy_ConformalPredictiveSystemHandle_cdf__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_cdf__impl, 4},
    {"savvy_ConformalPredictiveSystemHandle_cdf_bounds__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_cdf_bounds__impl, 3},
    {"savvy_ConformalPredictiveSystemHandle_cdf_randomized__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_cdf_randomized__impl, 4},
    {"savvy_ConformalPredictiveSystemHandle_fit__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_fit__impl, 5},
    {"savvy_ConformalPredictiveSystemHandle_interval__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_interval__impl, 3},
    {"savvy_ConformalPredictiveSystemHandle_len__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_len__impl, 1},
    {"savvy_ConformalPredictiveSystemHandle_quantile__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_quantile__impl, 3},
    {"savvy_ConformalPredictiveSystemHandle_sorted_residuals__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_sorted_residuals__impl, 1},
    {"savvy_ConformalPredictiveSystemHandle_test_preds__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_test_preds__impl, 1},
    {"savvy_ConformalPredictiveSystemHandle_test_scales__impl", (DL_FUNC) &savvy_ConformalPredictiveSystemHandle_test_scales__impl, 1},
    {"savvy_CoxPhHandle_coef__impl", (DL_FUNC) &savvy_CoxPhHandle_coef__impl, 1},
    {"savvy_CoxPhHandle_coef_table__impl", (DL_FUNC) &savvy_CoxPhHandle_coef_table__impl, 2},
    {"savvy_CoxPhHandle_confint__impl", (DL_FUNC) &savvy_CoxPhHandle_confint__impl, 2},
    {"savvy_CoxPhHandle_cox_zph__impl", (DL_FUNC) &savvy_CoxPhHandle_cox_zph__impl, 2},
    {"savvy_CoxPhHandle_diagnostics__impl", (DL_FUNC) &savvy_CoxPhHandle_diagnostics__impl, 1},
    {"savvy_CoxPhHandle_fit_formula__impl", (DL_FUNC) &savvy_CoxPhHandle_fit_formula__impl, 14},
    {"savvy_CoxPhHandle_fit_matrix__impl", (DL_FUNC) &savvy_CoxPhHandle_fit_matrix__impl, 14},
    {"savvy_CoxPhHandle_predict_df__impl", (DL_FUNC) &savvy_CoxPhHandle_predict_df__impl, 4},
    {"savvy_CoxPhHandle_predict_matrix__impl", (DL_FUNC) &savvy_CoxPhHandle_predict_matrix__impl, 4},
    {"savvy_CoxPhHandle_residuals__impl", (DL_FUNC) &savvy_CoxPhHandle_residuals__impl, 2},
    {"savvy_CoxPhHandle_summary_text__impl", (DL_FUNC) &savvy_CoxPhHandle_summary_text__impl, 1},
    {"savvy_CoxPhHandle_vcov_matrix__impl", (DL_FUNC) &savvy_CoxPhHandle_vcov_matrix__impl, 1},
    {"savvy_CoxnetHandle_coefficients_at__impl", (DL_FUNC) &savvy_CoxnetHandle_coefficients_at__impl, 2},
    {"savvy_CoxnetHandle_fit__impl", (DL_FUNC) &savvy_CoxnetHandle_fit__impl, 14},
    {"savvy_CoxnetHandle_info__impl", (DL_FUNC) &savvy_CoxnetHandle_info__impl, 1},
    {"savvy_CoxnetHandle_predict_risk_at__impl", (DL_FUNC) &savvy_CoxnetHandle_predict_risk_at__impl, 3},
    {"savvy_CoxnetHandle_predict_survival_at__impl", (DL_FUNC) &savvy_CoxnetHandle_predict_survival_at__impl, 4},
    {"savvy_CvCoxnetHandle_coefficients_at__impl", (DL_FUNC) &savvy_CvCoxnetHandle_coefficients_at__impl, 2},
    {"savvy_CvCoxnetHandle_fit__impl", (DL_FUNC) &savvy_CvCoxnetHandle_fit__impl, 16},
    {"savvy_CvCoxnetHandle_info__impl", (DL_FUNC) &savvy_CvCoxnetHandle_info__impl, 1},
    {"savvy_CvCoxnetHandle_predict_risk_at__impl", (DL_FUNC) &savvy_CvCoxnetHandle_predict_risk_at__impl, 3},
    {"savvy_CvCoxnetHandle_predict_survival_at__impl", (DL_FUNC) &savvy_CvCoxnetHandle_predict_survival_at__impl, 4},
    {"savvy_DecisionTreeClfHandle_feature_importances__impl", (DL_FUNC) &savvy_DecisionTreeClfHandle_feature_importances__impl, 1},
    {"savvy_DecisionTreeClfHandle_fit__impl", (DL_FUNC) &savvy_DecisionTreeClfHandle_fit__impl, 9},
    {"savvy_DecisionTreeClfHandle_info__impl", (DL_FUNC) &savvy_DecisionTreeClfHandle_info__impl, 1},
    {"savvy_DecisionTreeClfHandle_predict_proba__impl", (DL_FUNC) &savvy_DecisionTreeClfHandle_predict_proba__impl, 2},
    {"savvy_DecisionTreeRegHandle_feature_importances__impl", (DL_FUNC) &savvy_DecisionTreeRegHandle_feature_importances__impl, 1},
    {"savvy_DecisionTreeRegHandle_fit__impl", (DL_FUNC) &savvy_DecisionTreeRegHandle_fit__impl, 8},
    {"savvy_DecisionTreeRegHandle_info__impl", (DL_FUNC) &savvy_DecisionTreeRegHandle_info__impl, 1},
    {"savvy_DecisionTreeRegHandle_predict__impl", (DL_FUNC) &savvy_DecisionTreeRegHandle_predict__impl, 2},
    {"savvy_DfmMqHandle_fit__impl", (DL_FUNC) &savvy_DfmMqHandle_fit__impl, 7},
    {"savvy_DfmMqHandle_forecast__impl", (DL_FUNC) &savvy_DfmMqHandle_forecast__impl, 2},
    {"savvy_DfmMqHandle_to_list__impl", (DL_FUNC) &savvy_DfmMqHandle_to_list__impl, 1},
    {"savvy_DiscoveryResultHandle_details__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_details__impl, 1},
    {"savvy_DiscoveryResultHandle_fit_dagma__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_fit_dagma__impl, 8},
    {"savvy_DiscoveryResultHandle_fit_direct_lingam__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_fit_direct_lingam__impl, 5},
    {"savvy_DiscoveryResultHandle_fit_fci__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_fit_fci__impl, 9},
    {"savvy_DiscoveryResultHandle_fit_ges__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_fit_ges__impl, 7},
    {"savvy_DiscoveryResultHandle_fit_pc__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_fit_pc__impl, 9},
    {"savvy_DiscoveryResultHandle_summary_text__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_summary_text__impl, 1},
    {"savvy_DiscoveryResultHandle_to_causal_graph__impl", (DL_FUNC) &savvy_DiscoveryResultHandle_to_causal_graph__impl, 1},
    {"savvy_DmlAposHandle_causal_contrast__impl", (DL_FUNC) &savvy_DmlAposHandle_causal_contrast__impl, 2},
    {"savvy_DmlAposHandle_coef__impl", (DL_FUNC) &savvy_DmlAposHandle_coef__impl, 1},
    {"savvy_DmlAposHandle_coef_table__impl", (DL_FUNC) &savvy_DmlAposHandle_coef_table__impl, 2},
    {"savvy_DmlAposHandle_confint__impl", (DL_FUNC) &savvy_DmlAposHandle_confint__impl, 2},
    {"savvy_DmlAposHandle_diagnostics__impl", (DL_FUNC) &savvy_DmlAposHandle_diagnostics__impl, 1},
    {"savvy_DmlAposHandle_fit__impl", (DL_FUNC) &savvy_DmlAposHandle_fit__impl, 16},
    {"savvy_DmlAposHandle_levels__impl", (DL_FUNC) &savvy_DmlAposHandle_levels__impl, 1},
    {"savvy_DmlAposHandle_summary_text__impl", (DL_FUNC) &savvy_DmlAposHandle_summary_text__impl, 1},
    {"savvy_DmlAposHandle_vcov_matrix__impl", (DL_FUNC) &savvy_DmlAposHandle_vcov_matrix__impl, 1},
    {"savvy_DmlDidMultiHandle_aggregate_calendar__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_aggregate_calendar__impl, 1},
    {"savvy_DmlDidMultiHandle_aggregate_event_study__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_aggregate_event_study__impl, 1},
    {"savvy_DmlDidMultiHandle_aggregate_group__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_aggregate_group__impl, 1},
    {"savvy_DmlDidMultiHandle_cells__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_cells__impl, 1},
    {"savvy_DmlDidMultiHandle_coef__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_coef__impl, 1},
    {"savvy_DmlDidMultiHandle_coef_table__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_coef_table__impl, 2},
    {"savvy_DmlDidMultiHandle_confint__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_confint__impl, 2},
    {"savvy_DmlDidMultiHandle_diagnostics__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_diagnostics__impl, 1},
    {"savvy_DmlDidMultiHandle_fit__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_fit__impl, 19},
    {"savvy_DmlDidMultiHandle_summary_text__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_summary_text__impl, 1},
    {"savvy_DmlDidMultiHandle_vcov_matrix__impl", (DL_FUNC) &savvy_DmlDidMultiHandle_vcov_matrix__impl, 1},
    {"savvy_DmlExtHandle_coef__impl", (DL_FUNC) &savvy_DmlExtHandle_coef__impl, 1},
    {"savvy_DmlExtHandle_coef_table__impl", (DL_FUNC) &savvy_DmlExtHandle_coef_table__impl, 2},
    {"savvy_DmlExtHandle_confint__impl", (DL_FUNC) &savvy_DmlExtHandle_confint__impl, 2},
    {"savvy_DmlExtHandle_diagnostics__impl", (DL_FUNC) &savvy_DmlExtHandle_diagnostics__impl, 1},
    {"savvy_DmlExtHandle_fit_dml_cvar__impl", (DL_FUNC) &savvy_DmlExtHandle_fit_dml_cvar__impl, 17},
    {"savvy_DmlExtHandle_fit_dml_lplr__impl", (DL_FUNC) &savvy_DmlExtHandle_fit_dml_lplr__impl, 13},
    {"savvy_DmlExtHandle_fit_dml_lpq__impl", (DL_FUNC) &savvy_DmlExtHandle_fit_dml_lpq__impl, 19},
    {"savvy_DmlExtHandle_fit_dml_plpr__impl", (DL_FUNC) &savvy_DmlExtHandle_fit_dml_plpr__impl, 12},
    {"savvy_DmlExtHandle_fit_dml_pq__impl", (DL_FUNC) &savvy_DmlExtHandle_fit_dml_pq__impl, 17},
    {"savvy_DmlExtHandle_fit_dml_qte__impl", (DL_FUNC) &savvy_DmlExtHandle_fit_dml_qte__impl, 19},
    {"savvy_DmlExtHandle_summary_text__impl", (DL_FUNC) &savvy_DmlExtHandle_summary_text__impl, 1},
    {"savvy_DmlExtHandle_vcov_matrix__impl", (DL_FUNC) &savvy_DmlExtHandle_vcov_matrix__impl, 1},
    {"savvy_DrLearnerHandle_details__impl", (DL_FUNC) &savvy_DrLearnerHandle_details__impl, 1},
    {"savvy_DrLearnerHandle_effect__impl", (DL_FUNC) &savvy_DrLearnerHandle_effect__impl, 2},
    {"savvy_DrLearnerHandle_effect_interval__impl", (DL_FUNC) &savvy_DrLearnerHandle_effect_interval__impl, 3},
    {"savvy_DrLearnerHandle_fit__impl", (DL_FUNC) &savvy_DrLearnerHandle_fit__impl, 16},
    {"savvy_DynamicDmlHandle_coef__impl", (DL_FUNC) &savvy_DynamicDmlHandle_coef__impl, 1},
    {"savvy_DynamicDmlHandle_coef_table__impl", (DL_FUNC) &savvy_DynamicDmlHandle_coef_table__impl, 2},
    {"savvy_DynamicDmlHandle_confint__impl", (DL_FUNC) &savvy_DynamicDmlHandle_confint__impl, 2},
    {"savvy_DynamicDmlHandle_diagnostics__impl", (DL_FUNC) &savvy_DynamicDmlHandle_diagnostics__impl, 1},
    {"savvy_DynamicDmlHandle_fit__impl", (DL_FUNC) &savvy_DynamicDmlHandle_fit__impl, 9},
    {"savvy_DynamicDmlHandle_meta__impl", (DL_FUNC) &savvy_DynamicDmlHandle_meta__impl, 1},
    {"savvy_DynamicDmlHandle_period_effect__impl", (DL_FUNC) &savvy_DynamicDmlHandle_period_effect__impl, 3},
    {"savvy_DynamicDmlHandle_summary_text__impl", (DL_FUNC) &savvy_DynamicDmlHandle_summary_text__impl, 1},
    {"savvy_DynamicDmlHandle_vcov_matrix__impl", (DL_FUNC) &savvy_DynamicDmlHandle_vcov_matrix__impl, 1},
    {"savvy_ElasticNetLearnerHandle_coef__impl", (DL_FUNC) &savvy_ElasticNetLearnerHandle_coef__impl, 1},
    {"savvy_ElasticNetLearnerHandle_fit__impl", (DL_FUNC) &savvy_ElasticNetLearnerHandle_fit__impl, 12},
    {"savvy_ElasticNetLearnerHandle_info__impl", (DL_FUNC) &savvy_ElasticNetLearnerHandle_info__impl, 1},
    {"savvy_ElasticNetLearnerHandle_predict__impl", (DL_FUNC) &savvy_ElasticNetLearnerHandle_predict__impl, 2},
    {"savvy_ExactGpHandle_details__impl", (DL_FUNC) &savvy_ExactGpHandle_details__impl, 1},
    {"savvy_ExactGpHandle_fit__impl", (DL_FUNC) &savvy_ExactGpHandle_fit__impl, 11},
    {"savvy_ExactGpHandle_kernel__impl", (DL_FUNC) &savvy_ExactGpHandle_kernel__impl, 1},
    {"savvy_ExactGpHandle_predict__impl", (DL_FUNC) &savvy_ExactGpHandle_predict__impl, 2},
    {"savvy_ExactGpHandle_predict_cov__impl", (DL_FUNC) &savvy_ExactGpHandle_predict_cov__impl, 2},
    {"savvy_ExactGpHandle_summary__impl", (DL_FUNC) &savvy_ExactGpHandle_summary__impl, 1},
    {"savvy_FaHandle_details__impl", (DL_FUNC) &savvy_FaHandle_details__impl, 1},
    {"savvy_FaHandle_fit__impl", (DL_FUNC) &savvy_FaHandle_fit__impl, 6},
    {"savvy_FaHandle_scores__impl", (DL_FUNC) &savvy_FaHandle_scores__impl, 3},
    {"savvy_FeGlmHandle_aliased__impl", (DL_FUNC) &savvy_FeGlmHandle_aliased__impl, 1},
    {"savvy_FeGlmHandle_coef__impl", (DL_FUNC) &savvy_FeGlmHandle_coef__impl, 1},
    {"savvy_FeGlmHandle_coef_table__impl", (DL_FUNC) &savvy_FeGlmHandle_coef_table__impl, 2},
    {"savvy_FeGlmHandle_coef_table_with_vcov__impl", (DL_FUNC) &savvy_FeGlmHandle_coef_table_with_vcov__impl, 9},
    {"savvy_FeGlmHandle_col_names__impl", (DL_FUNC) &savvy_FeGlmHandle_col_names__impl, 1},
    {"savvy_FeGlmHandle_confint__impl", (DL_FUNC) &savvy_FeGlmHandle_confint__impl, 2},
    {"savvy_FeGlmHandle_confint_with_vcov__impl", (DL_FUNC) &savvy_FeGlmHandle_confint_with_vcov__impl, 9},
    {"savvy_FeGlmHandle_diagnostics__impl", (DL_FUNC) &savvy_FeGlmHandle_diagnostics__impl, 1},
    {"savvy_FeGlmHandle_fe_fitted__impl", (DL_FUNC) &savvy_FeGlmHandle_fe_fitted__impl, 1},
    {"savvy_FeGlmHandle_fit_formula__impl", (DL_FUNC) &savvy_FeGlmHandle_fit_formula__impl, 27},
    {"savvy_FeGlmHandle_fit_matrix__impl", (DL_FUNC) &savvy_FeGlmHandle_fit_matrix__impl, 29},
    {"savvy_FeGlmHandle_fit_poisson_formula__impl", (DL_FUNC) &savvy_FeGlmHandle_fit_poisson_formula__impl, 22},
    {"savvy_FeGlmHandle_fit_poisson_matrix__impl", (DL_FUNC) &savvy_FeGlmHandle_fit_poisson_matrix__impl, 24},
    {"savvy_FeGlmHandle_fitted__impl", (DL_FUNC) &savvy_FeGlmHandle_fitted__impl, 1},
    {"savvy_FeGlmHandle_linear_predictors__impl", (DL_FUNC) &savvy_FeGlmHandle_linear_predictors__impl, 1},
    {"savvy_FeGlmHandle_recompute_vcov__impl", (DL_FUNC) &savvy_FeGlmHandle_recompute_vcov__impl, 8},
    {"savvy_FeGlmHandle_residuals__impl", (DL_FUNC) &savvy_FeGlmHandle_residuals__impl, 2},
    {"savvy_FeGlmHandle_summary_text__impl", (DL_FUNC) &savvy_FeGlmHandle_summary_text__impl, 1},
    {"savvy_FeGlmHandle_vcov_matrix__impl", (DL_FUNC) &savvy_FeGlmHandle_vcov_matrix__impl, 1},
    {"savvy_FeGlmHandle_wald_test__impl", (DL_FUNC) &savvy_FeGlmHandle_wald_test__impl, 3},
    {"savvy_FeNegBinHandle_aliased__impl", (DL_FUNC) &savvy_FeNegBinHandle_aliased__impl, 1},
    {"savvy_FeNegBinHandle_coef__impl", (DL_FUNC) &savvy_FeNegBinHandle_coef__impl, 1},
    {"savvy_FeNegBinHandle_coef_table__impl", (DL_FUNC) &savvy_FeNegBinHandle_coef_table__impl, 2},
    {"savvy_FeNegBinHandle_coef_table_with_vcov__impl", (DL_FUNC) &savvy_FeNegBinHandle_coef_table_with_vcov__impl, 9},
    {"savvy_FeNegBinHandle_col_names__impl", (DL_FUNC) &savvy_FeNegBinHandle_col_names__impl, 1},
    {"savvy_FeNegBinHandle_confint__impl", (DL_FUNC) &savvy_FeNegBinHandle_confint__impl, 2},
    {"savvy_FeNegBinHandle_confint_with_vcov__impl", (DL_FUNC) &savvy_FeNegBinHandle_confint_with_vcov__impl, 9},
    {"savvy_FeNegBinHandle_diagnostics__impl", (DL_FUNC) &savvy_FeNegBinHandle_diagnostics__impl, 1},
    {"savvy_FeNegBinHandle_fe_fitted__impl", (DL_FUNC) &savvy_FeNegBinHandle_fe_fitted__impl, 1},
    {"savvy_FeNegBinHandle_fit_formula__impl", (DL_FUNC) &savvy_FeNegBinHandle_fit_formula__impl, 21},
    {"savvy_FeNegBinHandle_fit_matrix__impl", (DL_FUNC) &savvy_FeNegBinHandle_fit_matrix__impl, 23},
    {"savvy_FeNegBinHandle_fitted__impl", (DL_FUNC) &savvy_FeNegBinHandle_fitted__impl, 1},
    {"savvy_FeNegBinHandle_linear_predictors__impl", (DL_FUNC) &savvy_FeNegBinHandle_linear_predictors__impl, 1},
    {"savvy_FeNegBinHandle_recompute_vcov__impl", (DL_FUNC) &savvy_FeNegBinHandle_recompute_vcov__impl, 8},
    {"savvy_FeNegBinHandle_residuals__impl", (DL_FUNC) &savvy_FeNegBinHandle_residuals__impl, 2},
    {"savvy_FeNegBinHandle_summary_text__impl", (DL_FUNC) &savvy_FeNegBinHandle_summary_text__impl, 1},
    {"savvy_FeNegBinHandle_vcov_matrix__impl", (DL_FUNC) &savvy_FeNegBinHandle_vcov_matrix__impl, 1},
    {"savvy_FeNegBinHandle_wald_test__impl", (DL_FUNC) &savvy_FeNegBinHandle_wald_test__impl, 3},
    {"savvy_FeolsHandle_coef__impl", (DL_FUNC) &savvy_FeolsHandle_coef__impl, 1},
    {"savvy_FeolsHandle_coef_table__impl", (DL_FUNC) &savvy_FeolsHandle_coef_table__impl, 2},
    {"savvy_FeolsHandle_coef_table_with_vcov__impl", (DL_FUNC) &savvy_FeolsHandle_coef_table_with_vcov__impl, 9},
    {"savvy_FeolsHandle_col_names__impl", (DL_FUNC) &savvy_FeolsHandle_col_names__impl, 1},
    {"savvy_FeolsHandle_confint__impl", (DL_FUNC) &savvy_FeolsHandle_confint__impl, 2},
    {"savvy_FeolsHandle_confint_with_vcov__impl", (DL_FUNC) &savvy_FeolsHandle_confint_with_vcov__impl, 9},
    {"savvy_FeolsHandle_diagnostics__impl", (DL_FUNC) &savvy_FeolsHandle_diagnostics__impl, 1},
    {"savvy_FeolsHandle_fit_formula__impl", (DL_FUNC) &savvy_FeolsHandle_fit_formula__impl, 17},
    {"savvy_FeolsHandle_fit_matrix__impl", (DL_FUNC) &savvy_FeolsHandle_fit_matrix__impl, 19},
    {"savvy_FeolsHandle_recompute_vcov__impl", (DL_FUNC) &savvy_FeolsHandle_recompute_vcov__impl, 8},
    {"savvy_FeolsHandle_residuals__impl", (DL_FUNC) &savvy_FeolsHandle_residuals__impl, 1},
    {"savvy_FeolsHandle_summary_text__impl", (DL_FUNC) &savvy_FeolsHandle_summary_text__impl, 1},
    {"savvy_FeolsHandle_vcov_matrix__impl", (DL_FUNC) &savvy_FeolsHandle_vcov_matrix__impl, 1},
    {"savvy_FineGrayHandle_coef__impl", (DL_FUNC) &savvy_FineGrayHandle_coef__impl, 1},
    {"savvy_FineGrayHandle_coef_table__impl", (DL_FUNC) &savvy_FineGrayHandle_coef_table__impl, 2},
    {"savvy_FineGrayHandle_confint__impl", (DL_FUNC) &savvy_FineGrayHandle_confint__impl, 2},
    {"savvy_FineGrayHandle_diagnostics__impl", (DL_FUNC) &savvy_FineGrayHandle_diagnostics__impl, 1},
    {"savvy_FineGrayHandle_fit__impl", (DL_FUNC) &savvy_FineGrayHandle_fit__impl, 7},
    {"savvy_FineGrayHandle_predict_cif__impl", (DL_FUNC) &savvy_FineGrayHandle_predict_cif__impl, 3},
    {"savvy_FineGrayHandle_summary_text__impl", (DL_FUNC) &savvy_FineGrayHandle_summary_text__impl, 1},
    {"savvy_FineGrayHandle_vcov_matrix__impl", (DL_FUNC) &savvy_FineGrayHandle_vcov_matrix__impl, 1},
    {"savvy_FixestMultiHandle_etable__impl", (DL_FUNC) &savvy_FixestMultiHandle_etable__impl, 2},
    {"savvy_FixestMultiHandle_fit_feglm__impl", (DL_FUNC) &savvy_FixestMultiHandle_fit_feglm__impl, 29},
    {"savvy_FixestMultiHandle_fit_fenegbin__impl", (DL_FUNC) &savvy_FixestMultiHandle_fit_fenegbin__impl, 23},
    {"savvy_FixestMultiHandle_fit_feols__impl", (DL_FUNC) &savvy_FixestMultiHandle_fit_feols__impl, 19},
    {"savvy_FixestMultiHandle_fit_fepois__impl", (DL_FUNC) &savvy_FixestMultiHandle_fit_fepois__impl, 24},
    {"savvy_FixestMultiHandle_get_feglm__impl", (DL_FUNC) &savvy_FixestMultiHandle_get_feglm__impl, 2},
    {"savvy_FixestMultiHandle_get_fenegbin__impl", (DL_FUNC) &savvy_FixestMultiHandle_get_fenegbin__impl, 2},
    {"savvy_FixestMultiHandle_get_feols__impl", (DL_FUNC) &savvy_FixestMultiHandle_get_feols__impl, 2},
    {"savvy_FixestMultiHandle_kind__impl", (DL_FUNC) &savvy_FixestMultiHandle_kind__impl, 1},
    {"savvy_FixestMultiHandle_len__impl", (DL_FUNC) &savvy_FixestMultiHandle_len__impl, 1},
    {"savvy_FixestMultiHandle_metadata__impl", (DL_FUNC) &savvy_FixestMultiHandle_metadata__impl, 1},
    {"savvy_FlemingHarringtonHandle_cumhaz_at__impl", (DL_FUNC) &savvy_FlemingHarringtonHandle_cumhaz_at__impl, 2},
    {"savvy_FlemingHarringtonHandle_fit__impl", (DL_FUNC) &savvy_FlemingHarringtonHandle_fit__impl, 6},
    {"savvy_FlemingHarringtonHandle_survival_at__impl", (DL_FUNC) &savvy_FlemingHarringtonHandle_survival_at__impl, 2},
    {"savvy_FlemingHarringtonHandle_table__impl", (DL_FUNC) &savvy_FlemingHarringtonHandle_table__impl, 1},
    {"savvy_FosrHandle_fit__impl", (DL_FUNC) &savvy_FosrHandle_fit__impl, 10},
    {"savvy_FosrHandle_predict__impl", (DL_FUNC) &savvy_FosrHandle_predict__impl, 2},
    {"savvy_FosrHandle_to_list__impl", (DL_FUNC) &savvy_FosrHandle_to_list__impl, 1},
    {"savvy_FpcaHandle_fit__impl", (DL_FUNC) &savvy_FpcaHandle_fit__impl, 6},
    {"savvy_FpcaHandle_project__impl", (DL_FUNC) &savvy_FpcaHandle_project__impl, 2},
    {"savvy_FpcaHandle_reconstruct__impl", (DL_FUNC) &savvy_FpcaHandle_reconstruct__impl, 2},
    {"savvy_FpcaHandle_to_list__impl", (DL_FUNC) &savvy_FpcaHandle_to_list__impl, 1},
    {"savvy_FusedLassoHandle_fit__impl", (DL_FUNC) &savvy_FusedLassoHandle_fit__impl, 10},
    {"savvy_FusedLassoHandle_predict__impl", (DL_FUNC) &savvy_FusedLassoHandle_predict__impl, 2},
    {"savvy_FusedLassoHandle_to_list__impl", (DL_FUNC) &savvy_FusedLassoHandle_to_list__impl, 1},
    {"savvy_GamlssHandle_fit__impl", (DL_FUNC) &savvy_GamlssHandle_fit__impl, 9},
    {"savvy_GamlssHandle_gaic__impl", (DL_FUNC) &savvy_GamlssHandle_gaic__impl, 2},
    {"savvy_GamlssHandle_predict_params__impl", (DL_FUNC) &savvy_GamlssHandle_predict_params__impl, 2},
    {"savvy_GamlssHandle_rq_residuals__impl", (DL_FUNC) &savvy_GamlssHandle_rq_residuals__impl, 3},
    {"savvy_GamlssHandle_to_list__impl", (DL_FUNC) &savvy_GamlssHandle_to_list__impl, 1},
    {"savvy_GaussianCopulaHandle_details__impl", (DL_FUNC) &savvy_GaussianCopulaHandle_details__impl, 1},
    {"savvy_GaussianCopulaHandle_fit__impl", (DL_FUNC) &savvy_GaussianCopulaHandle_fit__impl, 1},
    {"savvy_GaussianCopulaHandle_log_pdf__impl", (DL_FUNC) &savvy_GaussianCopulaHandle_log_pdf__impl, 2},
    {"savvy_GaussianCopulaHandle_new_copula__impl", (DL_FUNC) &savvy_GaussianCopulaHandle_new_copula__impl, 1},
    {"savvy_GaussianCopulaHandle_sample__impl", (DL_FUNC) &savvy_GaussianCopulaHandle_sample__impl, 3},
    {"savvy_GaussianCopulaHandle_total_log_likelihood__impl", (DL_FUNC) &savvy_GaussianCopulaHandle_total_log_likelihood__impl, 2},
    {"savvy_GevFitHandle_details__impl", (DL_FUNC) &savvy_GevFitHandle_details__impl, 1},
    {"savvy_GevFitHandle_fit__impl", (DL_FUNC) &savvy_GevFitHandle_fit__impl, 2},
    {"savvy_GevFitHandle_profile_return_level_ci__impl", (DL_FUNC) &savvy_GevFitHandle_profile_return_level_ci__impl, 4},
    {"savvy_GevFitHandle_return_level__impl", (DL_FUNC) &savvy_GevFitHandle_return_level__impl, 3},
    {"savvy_GlmHandle_coef__impl", (DL_FUNC) &savvy_GlmHandle_coef__impl, 1},
    {"savvy_GlmHandle_coef_table__impl", (DL_FUNC) &savvy_GlmHandle_coef_table__impl, 2},
    {"savvy_GlmHandle_col_names__impl", (DL_FUNC) &savvy_GlmHandle_col_names__impl, 1},
    {"savvy_GlmHandle_confint__impl", (DL_FUNC) &savvy_GlmHandle_confint__impl, 2},
    {"savvy_GlmHandle_diagnostics__impl", (DL_FUNC) &savvy_GlmHandle_diagnostics__impl, 1},
    {"savvy_GlmHandle_fit_formula__impl", (DL_FUNC) &savvy_GlmHandle_fit_formula__impl, 16},
    {"savvy_GlmHandle_fit_matrix__impl", (DL_FUNC) &savvy_GlmHandle_fit_matrix__impl, 17},
    {"savvy_GlmHandle_fitted__impl", (DL_FUNC) &savvy_GlmHandle_fitted__impl, 1},
    {"savvy_GlmHandle_linear_predictors__impl", (DL_FUNC) &savvy_GlmHandle_linear_predictors__impl, 1},
    {"savvy_GlmHandle_predict_df__impl", (DL_FUNC) &savvy_GlmHandle_predict_df__impl, 3},
    {"savvy_GlmHandle_predict_matrix__impl", (DL_FUNC) &savvy_GlmHandle_predict_matrix__impl, 3},
    {"savvy_GlmHandle_residuals__impl", (DL_FUNC) &savvy_GlmHandle_residuals__impl, 2},
    {"savvy_GlmHandle_summary_text__impl", (DL_FUNC) &savvy_GlmHandle_summary_text__impl, 1},
    {"savvy_GlmHandle_vcov_matrix__impl", (DL_FUNC) &savvy_GlmHandle_vcov_matrix__impl, 1},
    {"savvy_GmmHandle_details__impl", (DL_FUNC) &savvy_GmmHandle_details__impl, 1},
    {"savvy_GmmHandle_fit__impl", (DL_FUNC) &savvy_GmmHandle_fit__impl, 8},
    {"savvy_GmmHandle_predict__impl", (DL_FUNC) &savvy_GmmHandle_predict__impl, 2},
    {"savvy_GmmHandle_predict_proba__impl", (DL_FUNC) &savvy_GmmHandle_predict_proba__impl, 2},
    {"savvy_GmmHandle_score_samples__impl", (DL_FUNC) &savvy_GmmHandle_score_samples__impl, 2},
    {"savvy_GpKernelHandle_add__impl", (DL_FUNC) &savvy_GpKernelHandle_add__impl, 2},
    {"savvy_GpKernelHandle_ard__impl", (DL_FUNC) &savvy_GpKernelHandle_ard__impl, 3},
    {"savvy_GpKernelHandle_constant__impl", (DL_FUNC) &savvy_GpKernelHandle_constant__impl, 1},
    {"savvy_GpKernelHandle_cross_gram__impl", (DL_FUNC) &savvy_GpKernelHandle_cross_gram__impl, 3},
    {"savvy_GpKernelHandle_diag__impl", (DL_FUNC) &savvy_GpKernelHandle_diag__impl, 2},
    {"savvy_GpKernelHandle_eval__impl", (DL_FUNC) &savvy_GpKernelHandle_eval__impl, 3},
    {"savvy_GpKernelHandle_eval_diag_with_grads__impl", (DL_FUNC) &savvy_GpKernelHandle_eval_diag_with_grads__impl, 2},
    {"savvy_GpKernelHandle_eval_spatial_grad__impl", (DL_FUNC) &savvy_GpKernelHandle_eval_spatial_grad__impl, 3},
    {"savvy_GpKernelHandle_eval_with_grads__impl", (DL_FUNC) &savvy_GpKernelHandle_eval_with_grads__impl, 3},
    {"savvy_GpKernelHandle_gram__impl", (DL_FUNC) &savvy_GpKernelHandle_gram__impl, 2},
    {"savvy_GpKernelHandle_linear__impl", (DL_FUNC) &savvy_GpKernelHandle_linear__impl, 1},
    {"savvy_GpKernelHandle_matern12__impl", (DL_FUNC) &savvy_GpKernelHandle_matern12__impl, 1},
    {"savvy_GpKernelHandle_matern32__impl", (DL_FUNC) &savvy_GpKernelHandle_matern32__impl, 1},
    {"savvy_GpKernelHandle_matern52__impl", (DL_FUNC) &savvy_GpKernelHandle_matern52__impl, 1},
    {"savvy_GpKernelHandle_mul__impl", (DL_FUNC) &savvy_GpKernelHandle_mul__impl, 2},
    {"savvy_GpKernelHandle_n_params__impl", (DL_FUNC) &savvy_GpKernelHandle_n_params__impl, 1},
    {"savvy_GpKernelHandle_pack_log_params__impl", (DL_FUNC) &savvy_GpKernelHandle_pack_log_params__impl, 1},
    {"savvy_GpKernelHandle_param_names__impl", (DL_FUNC) &savvy_GpKernelHandle_param_names__impl, 1},
    {"savvy_GpKernelHandle_periodic__impl", (DL_FUNC) &savvy_GpKernelHandle_periodic__impl, 2},
    {"savvy_GpKernelHandle_rational_quadratic__impl", (DL_FUNC) &savvy_GpKernelHandle_rational_quadratic__impl, 2},
    {"savvy_GpKernelHandle_rbf__impl", (DL_FUNC) &savvy_GpKernelHandle_rbf__impl, 1},
    {"savvy_GpKernelHandle_scale__impl", (DL_FUNC) &savvy_GpKernelHandle_scale__impl, 2},
    {"savvy_GpKernelHandle_white_noise__impl", (DL_FUNC) &savvy_GpKernelHandle_white_noise__impl, 1},
    {"savvy_GpKernelHandle_with_log_params__impl", (DL_FUNC) &savvy_GpKernelHandle_with_log_params__impl, 2},
    {"savvy_GpdFitHandle_details__impl", (DL_FUNC) &savvy_GpdFitHandle_details__impl, 1},
    {"savvy_GpdFitHandle_fit__impl", (DL_FUNC) &savvy_GpdFitHandle_fit__impl, 3},
    {"savvy_GpdFitHandle_return_level__impl", (DL_FUNC) &savvy_GpdFitHandle_return_level__impl, 3},
    {"savvy_GrfIvForestHandle_fit__impl", (DL_FUNC) &savvy_GrfIvForestHandle_fit__impl, 11},
    {"savvy_GrfIvForestHandle_info__impl", (DL_FUNC) &savvy_GrfIvForestHandle_info__impl, 1},
    {"savvy_GrfIvForestHandle_predict__impl", (DL_FUNC) &savvy_GrfIvForestHandle_predict__impl, 2},
    {"savvy_GrfIvForestHandle_predict_with_se__impl", (DL_FUNC) &savvy_GrfIvForestHandle_predict_with_se__impl, 3},
    {"savvy_GrfIvForestHandle_variable_importances__impl", (DL_FUNC) &savvy_GrfIvForestHandle_variable_importances__impl, 1},
    {"savvy_GrfQuantileForestHandle_fit__impl", (DL_FUNC) &savvy_GrfQuantileForestHandle_fit__impl, 10},
    {"savvy_GrfQuantileForestHandle_info__impl", (DL_FUNC) &savvy_GrfQuantileForestHandle_info__impl, 1},
    {"savvy_GrfQuantileForestHandle_predict_quantiles__impl", (DL_FUNC) &savvy_GrfQuantileForestHandle_predict_quantiles__impl, 3},
    {"savvy_GrfQuantileForestHandle_variable_importances__impl", (DL_FUNC) &savvy_GrfQuantileForestHandle_variable_importances__impl, 1},
    {"savvy_GrfRegressionForestHandle_fit__impl", (DL_FUNC) &savvy_GrfRegressionForestHandle_fit__impl, 9},
    {"savvy_GrfRegressionForestHandle_info__impl", (DL_FUNC) &savvy_GrfRegressionForestHandle_info__impl, 1},
    {"savvy_GrfRegressionForestHandle_predict__impl", (DL_FUNC) &savvy_GrfRegressionForestHandle_predict__impl, 2},
    {"savvy_GrfRegressionForestHandle_predict_with_se__impl", (DL_FUNC) &savvy_GrfRegressionForestHandle_predict_with_se__impl, 3},
    {"savvy_GrfRegressionForestHandle_variable_importances__impl", (DL_FUNC) &savvy_GrfRegressionForestHandle_variable_importances__impl, 1},
    {"savvy_GroupLassoHandle_fit__impl", (DL_FUNC) &savvy_GroupLassoHandle_fit__impl, 10},
    {"savvy_GroupLassoHandle_fit_cv__impl", (DL_FUNC) &savvy_GroupLassoHandle_fit_cv__impl, 12},
    {"savvy_GroupLassoHandle_fit_path__impl", (DL_FUNC) &savvy_GroupLassoHandle_fit_path__impl, 11},
    {"savvy_GroupLassoHandle_predict__impl", (DL_FUNC) &savvy_GroupLassoHandle_predict__impl, 5},
    {"savvy_GroupLassoHandle_to_list__impl", (DL_FUNC) &savvy_GroupLassoHandle_to_list__impl, 1},
    {"savvy_HaltonSequenceHandle_dim__impl", (DL_FUNC) &savvy_HaltonSequenceHandle_dim__impl, 1},
    {"savvy_HaltonSequenceHandle_fast_forward__impl", (DL_FUNC) &savvy_HaltonSequenceHandle_fast_forward__impl, 2},
    {"savvy_HaltonSequenceHandle_generate__impl", (DL_FUNC) &savvy_HaltonSequenceHandle_generate__impl, 2},
    {"savvy_HaltonSequenceHandle_index__impl", (DL_FUNC) &savvy_HaltonSequenceHandle_index__impl, 1},
    {"savvy_HaltonSequenceHandle_new__impl", (DL_FUNC) &savvy_HaltonSequenceHandle_new__impl, 3},
    {"savvy_HaltonSequenceHandle_next_point__impl", (DL_FUNC) &savvy_HaltonSequenceHandle_next_point__impl, 1},
    {"savvy_HaltonSequenceHandle_reset__impl", (DL_FUNC) &savvy_HaltonSequenceHandle_reset__impl, 1},
    {"savvy_HawkesHandle_compensator__impl", (DL_FUNC) &savvy_HawkesHandle_compensator__impl, 3},
    {"savvy_HawkesHandle_fit__impl", (DL_FUNC) &savvy_HawkesHandle_fit__impl, 11},
    {"savvy_HawkesHandle_intensity_at__impl", (DL_FUNC) &savvy_HawkesHandle_intensity_at__impl, 4},
    {"savvy_HawkesHandle_ks_goodness_of_fit__impl", (DL_FUNC) &savvy_HawkesHandle_ks_goodness_of_fit__impl, 3},
    {"savvy_HawkesHandle_log_likelihood_at__impl", (DL_FUNC) &savvy_HawkesHandle_log_likelihood_at__impl, 4},
    {"savvy_HawkesHandle_simulate__impl", (DL_FUNC) &savvy_HawkesHandle_simulate__impl, 4},
    {"savvy_HawkesHandle_to_list__impl", (DL_FUNC) &savvy_HawkesHandle_to_list__impl, 1},
    {"savvy_HistGbdtClfHandle_feature_importances__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_feature_importances__impl, 1},
    {"savvy_HistGbdtClfHandle_fit__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_fit__impl, 16},
    {"savvy_HistGbdtClfHandle_info__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_info__impl, 1},
    {"savvy_HistGbdtClfHandle_predict_multiclass__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_predict_multiclass__impl, 2},
    {"savvy_HistGbdtClfHandle_predict_proba__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_predict_proba__impl, 2},
    {"savvy_HistGbdtClfHandle_predict_proba_matrix__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_predict_proba_matrix__impl, 2},
    {"savvy_HistGbdtClfHandle_predict_raw__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_predict_raw__impl, 2},
    {"savvy_HistGbdtClfHandle_predict_raw_matrix__impl", (DL_FUNC) &savvy_HistGbdtClfHandle_predict_raw_matrix__impl, 2},
    {"savvy_HistGbdtRegHandle_feature_importances__impl", (DL_FUNC) &savvy_HistGbdtRegHandle_feature_importances__impl, 1},
    {"savvy_HistGbdtRegHandle_fit__impl", (DL_FUNC) &savvy_HistGbdtRegHandle_fit__impl, 19},
    {"savvy_HistGbdtRegHandle_info__impl", (DL_FUNC) &savvy_HistGbdtRegHandle_info__impl, 1},
    {"savvy_HistGbdtRegHandle_predict__impl", (DL_FUNC) &savvy_HistGbdtRegHandle_predict__impl, 2},
    {"savvy_HistGbdtRegHandle_predict_multi__impl", (DL_FUNC) &savvy_HistGbdtRegHandle_predict_multi__impl, 2},
    {"savvy_HistGbdtRegHandle_predict_multi_raw__impl", (DL_FUNC) &savvy_HistGbdtRegHandle_predict_multi_raw__impl, 2},
    {"savvy_HistGbdtRegHandle_predict_raw__impl", (DL_FUNC) &savvy_HistGbdtRegHandle_predict_raw__impl, 2},
    {"savvy_HistGbdtSurvivalHandle_c_index__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_c_index__impl, 5},
    {"savvy_HistGbdtSurvivalHandle_feature_importances__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_feature_importances__impl, 1},
    {"savvy_HistGbdtSurvivalHandle_fit_aft__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_fit_aft__impl, 17},
    {"savvy_HistGbdtSurvivalHandle_fit_cox__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_fit_cox__impl, 16},
    {"savvy_HistGbdtSurvivalHandle_info__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_info__impl, 1},
    {"savvy_HistGbdtSurvivalHandle_predict__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_predict__impl, 2},
    {"savvy_HistGbdtSurvivalHandle_predict_raw__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_predict_raw__impl, 2},
    {"savvy_HistGbdtSurvivalHandle_predict_risk__impl", (DL_FUNC) &savvy_HistGbdtSurvivalHandle_predict_risk__impl, 2},
    {"savvy_HmmHandle_fit__impl", (DL_FUNC) &savvy_HmmHandle_fit__impl, 12},
    {"savvy_HmmHandle_predict__impl", (DL_FUNC) &savvy_HmmHandle_predict__impl, 2},
    {"savvy_HmmHandle_predict_proba__impl", (DL_FUNC) &savvy_HmmHandle_predict_proba__impl, 2},
    {"savvy_HmmHandle_sample__impl", (DL_FUNC) &savvy_HmmHandle_sample__impl, 3},
    {"savvy_HmmHandle_score__impl", (DL_FUNC) &savvy_HmmHandle_score__impl, 3},
    {"savvy_HmmHandle_to_list__impl", (DL_FUNC) &savvy_HmmHandle_to_list__impl, 1},
    {"savvy_HsgpFitHandle_details__impl", (DL_FUNC) &savvy_HsgpFitHandle_details__impl, 1},
    {"savvy_HsgpFitHandle_fit__impl", (DL_FUNC) &savvy_HsgpFitHandle_fit__impl, 16},
    {"savvy_HsgpFitHandle_predict__impl", (DL_FUNC) &savvy_HsgpFitHandle_predict__impl, 2},
    {"savvy_HsgpFitHandle_predict_cov__impl", (DL_FUNC) &savvy_HsgpFitHandle_predict_cov__impl, 2},
    {"savvy_HsgpFitHandle_summary__impl", (DL_FUNC) &savvy_HsgpFitHandle_summary__impl, 1},
    {"savvy_HypothesisResultHandle_conf_high__impl", (DL_FUNC) &savvy_HypothesisResultHandle_conf_high__impl, 1},
    {"savvy_HypothesisResultHandle_conf_low__impl", (DL_FUNC) &savvy_HypothesisResultHandle_conf_low__impl, 1},
    {"savvy_HypothesisResultHandle_confint__impl", (DL_FUNC) &savvy_HypothesisResultHandle_confint__impl, 1},
    {"savvy_HypothesisResultHandle_estimates__impl", (DL_FUNC) &savvy_HypothesisResultHandle_estimates__impl, 1},
    {"savvy_HypothesisResultHandle_expressions__impl", (DL_FUNC) &savvy_HypothesisResultHandle_expressions__impl, 1},
    {"savvy_HypothesisResultHandle_jacobian__impl", (DL_FUNC) &savvy_HypothesisResultHandle_jacobian__impl, 1},
    {"savvy_HypothesisResultHandle_joint__impl", (DL_FUNC) &savvy_HypothesisResultHandle_joint__impl, 1},
    {"savvy_HypothesisResultHandle_metadata__impl", (DL_FUNC) &savvy_HypothesisResultHandle_metadata__impl, 1},
    {"savvy_HypothesisResultHandle_n_rows__impl", (DL_FUNC) &savvy_HypothesisResultHandle_n_rows__impl, 1},
    {"savvy_HypothesisResultHandle_p_values__impl", (DL_FUNC) &savvy_HypothesisResultHandle_p_values__impl, 1},
    {"savvy_HypothesisResultHandle_statistics__impl", (DL_FUNC) &savvy_HypothesisResultHandle_statistics__impl, 1},
    {"savvy_HypothesisResultHandle_std_errors__impl", (DL_FUNC) &savvy_HypothesisResultHandle_std_errors__impl, 1},
    {"savvy_HypothesisResultHandle_summary_text__impl", (DL_FUNC) &savvy_HypothesisResultHandle_summary_text__impl, 1},
    {"savvy_HypothesisResultHandle_tidy_list__impl", (DL_FUNC) &savvy_HypothesisResultHandle_tidy_list__impl, 1},
    {"savvy_HypothesisResultHandle_vcov_matrix__impl", (DL_FUNC) &savvy_HypothesisResultHandle_vcov_matrix__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_add__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_add__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_add_const__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_add_const__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_bias__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_bias__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_ci__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_ci__impl, 3},
    {"savvy_InferBootstrapEstimateHandle_div__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_div__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_div_const__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_div_const__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_estimate__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_estimate__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_evidence_json__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_evidence_json__impl, 3},
    {"savvy_InferBootstrapEstimateHandle_evidence_list__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_evidence_list__impl, 3},
    {"savvy_InferBootstrapEstimateHandle_label__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_label__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_mul__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_mul__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_mul_const__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_mul_const__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_n_replicates__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_n_replicates__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_neg__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_neg__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_rdiv_const__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_rdiv_const__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_replicates__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_replicates__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_rsub_const__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_rsub_const__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_same_plan__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_same_plan__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_status__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_status__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_std_error__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_std_error__impl, 1},
    {"savvy_InferBootstrapEstimateHandle_sub__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_sub__impl, 2},
    {"savvy_InferBootstrapEstimateHandle_sub_const__impl", (DL_FUNC) &savvy_InferBootstrapEstimateHandle_sub_const__impl, 2},
    {"savvy_InferBootstrapJointEstimateHandle_col_names__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_col_names__impl, 1},
    {"savvy_InferBootstrapJointEstimateHandle_component__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_component__impl, 2},
    {"savvy_InferBootstrapJointEstimateHandle_contrast__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_contrast__impl, 3},
    {"savvy_InferBootstrapJointEstimateHandle_estimates__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_estimates__impl, 1},
    {"savvy_InferBootstrapJointEstimateHandle_from_replicates__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_from_replicates__impl, 5},
    {"savvy_InferBootstrapJointEstimateHandle_jackknife_loo__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_jackknife_loo__impl, 1},
    {"savvy_InferBootstrapJointEstimateHandle_n_params__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_n_params__impl, 1},
    {"savvy_InferBootstrapJointEstimateHandle_n_replicates__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_n_replicates__impl, 1},
    {"savvy_InferBootstrapJointEstimateHandle_replicates__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_replicates__impl, 1},
    {"savvy_InferBootstrapJointEstimateHandle_same_plan__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_same_plan__impl, 2},
    {"savvy_InferBootstrapJointEstimateHandle_std_errors__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_std_errors__impl, 1},
    {"savvy_InferBootstrapJointEstimateHandle_vcov__impl", (DL_FUNC) &savvy_InferBootstrapJointEstimateHandle_vcov__impl, 1},
    {"savvy_InferCompareBuilderHandle_add_vcov__impl", (DL_FUNC) &savvy_InferCompareBuilderHandle_add_vcov__impl, 9},
    {"savvy_InferCompareBuilderHandle_compare_json__impl", (DL_FUNC) &savvy_InferCompareBuilderHandle_compare_json__impl, 2},
    {"savvy_InferCompareBuilderHandle_compare_list__impl", (DL_FUNC) &savvy_InferCompareBuilderHandle_compare_list__impl, 2},
    {"savvy_InferCompareBuilderHandle_new__impl", (DL_FUNC) &savvy_InferCompareBuilderHandle_new__impl, 0},
    {"savvy_InferCompareBuilderHandle_set_bootstrap__impl", (DL_FUNC) &savvy_InferCompareBuilderHandle_set_bootstrap__impl, 3},
    {"savvy_InferCompareBuilderHandle_set_posterior__impl", (DL_FUNC) &savvy_InferCompareBuilderHandle_set_posterior__impl, 3},
    {"savvy_InferDesignColumnsHandle_new__impl", (DL_FUNC) &savvy_InferDesignColumnsHandle_new__impl, 0},
    {"savvy_InferDesignColumnsHandle_push_fixed__impl", (DL_FUNC) &savvy_InferDesignColumnsHandle_push_fixed__impl, 3},
    {"savvy_InferDesignColumnsHandle_push_generated__impl", (DL_FUNC) &savvy_InferDesignColumnsHandle_push_generated__impl, 2},
    {"savvy_InferEstimateBatchHandle_get__impl", (DL_FUNC) &savvy_InferEstimateBatchHandle_get__impl, 2},
    {"savvy_InferEstimateBatchHandle_len__impl", (DL_FUNC) &savvy_InferEstimateBatchHandle_len__impl, 1},
    {"savvy_InferEstimateHandle_active_clusters__impl", (DL_FUNC) &savvy_InferEstimateHandle_active_clusters__impl, 1},
    {"savvy_InferEstimateHandle_add__impl", (DL_FUNC) &savvy_InferEstimateHandle_add__impl, 2},
    {"savvy_InferEstimateHandle_add_const__impl", (DL_FUNC) &savvy_InferEstimateHandle_add_const__impl, 2},
    {"savvy_InferEstimateHandle_div__impl", (DL_FUNC) &savvy_InferEstimateHandle_div__impl, 2},
    {"savvy_InferEstimateHandle_div_const__impl", (DL_FUNC) &savvy_InferEstimateHandle_div_const__impl, 2},
    {"savvy_InferEstimateHandle_evidence_json__impl", (DL_FUNC) &savvy_InferEstimateHandle_evidence_json__impl, 9},
    {"savvy_InferEstimateHandle_evidence_list__impl", (DL_FUNC) &savvy_InferEstimateHandle_evidence_list__impl, 9},
    {"savvy_InferEstimateHandle_explain__impl", (DL_FUNC) &savvy_InferEstimateHandle_explain__impl, 9},
    {"savvy_InferEstimateHandle_infer__impl", (DL_FUNC) &savvy_InferEstimateHandle_infer__impl, 9},
    {"savvy_InferEstimateHandle_label__impl", (DL_FUNC) &savvy_InferEstimateHandle_label__impl, 1},
    {"savvy_InferEstimateHandle_leaves__impl", (DL_FUNC) &savvy_InferEstimateHandle_leaves__impl, 1},
    {"savvy_InferEstimateHandle_mul__impl", (DL_FUNC) &savvy_InferEstimateHandle_mul__impl, 2},
    {"savvy_InferEstimateHandle_mul_const__impl", (DL_FUNC) &savvy_InferEstimateHandle_mul_const__impl, 2},
    {"savvy_InferEstimateHandle_n_root__impl", (DL_FUNC) &savvy_InferEstimateHandle_n_root__impl, 1},
    {"savvy_InferEstimateHandle_neg__impl", (DL_FUNC) &savvy_InferEstimateHandle_neg__impl, 1},
    {"savvy_InferEstimateHandle_rdiv_const__impl", (DL_FUNC) &savvy_InferEstimateHandle_rdiv_const__impl, 2},
    {"savvy_InferEstimateHandle_rsub_const__impl", (DL_FUNC) &savvy_InferEstimateHandle_rsub_const__impl, 2},
    {"savvy_InferEstimateHandle_same_identity__impl", (DL_FUNC) &savvy_InferEstimateHandle_same_identity__impl, 2},
    {"savvy_InferEstimateHandle_sub__impl", (DL_FUNC) &savvy_InferEstimateHandle_sub__impl, 2},
    {"savvy_InferEstimateHandle_sub_const__impl", (DL_FUNC) &savvy_InferEstimateHandle_sub_const__impl, 2},
    {"savvy_InferEstimateHandle_support_len__impl", (DL_FUNC) &savvy_InferEstimateHandle_support_len__impl, 1},
    {"savvy_InferEstimateHandle_value__impl", (DL_FUNC) &savvy_InferEstimateHandle_value__impl, 1},
    {"savvy_InferEstimateHandle_with_cr0_numerical_uncertainty__impl", (DL_FUNC) &savvy_InferEstimateHandle_with_cr0_numerical_uncertainty__impl, 2},
    {"savvy_InferEstimateHandle_with_cr0_restriction__impl", (DL_FUNC) &savvy_InferEstimateHandle_with_cr0_restriction__impl, 3},
    {"savvy_InferEstimateVecBuilderHandle_build__impl", (DL_FUNC) &savvy_InferEstimateVecBuilderHandle_build__impl, 2},
    {"savvy_InferEstimateVecBuilderHandle_new__impl", (DL_FUNC) &savvy_InferEstimateVecBuilderHandle_new__impl, 0},
    {"savvy_InferEstimateVecBuilderHandle_push__impl", (DL_FUNC) &savvy_InferEstimateVecBuilderHandle_push__impl, 2},
    {"savvy_InferEstimateVecHandle_get__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_get__impl, 2},
    {"savvy_InferEstimateVecHandle_infer_pointwise__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_infer_pointwise__impl, 9},
    {"savvy_InferEstimateVecHandle_joint_wald__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_joint_wald__impl, 10},
    {"savvy_InferEstimateVecHandle_len__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_len__impl, 1},
    {"savvy_InferEstimateVecHandle_linear_contrast__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_linear_contrast__impl, 3},
    {"savvy_InferEstimateVecHandle_linear_contrasts__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_linear_contrasts__impl, 3},
    {"savvy_InferEstimateVecHandle_n_root__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_n_root__impl, 1},
    {"savvy_InferEstimateVecHandle_names__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_names__impl, 1},
    {"savvy_InferEstimateVecHandle_simultaneous_ci__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_simultaneous_ci__impl, 11},
    {"savvy_InferEstimateVecHandle_summary__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_summary__impl, 1},
    {"savvy_InferEstimateVecHandle_support_len__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_support_len__impl, 1},
    {"savvy_InferEstimateVecHandle_values__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_values__impl, 1},
    {"savvy_InferEstimateVecHandle_vcov__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_vcov__impl, 7},
    {"savvy_InferEstimateVecHandle_vcov_report__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_vcov_report__impl, 7},
    {"savvy_InferEstimateVecHandle_with_names__impl", (DL_FUNC) &savvy_InferEstimateVecHandle_with_names__impl, 2},
    {"savvy_InferEstimateVecListBuilderHandle_new__impl", (DL_FUNC) &savvy_InferEstimateVecListBuilderHandle_new__impl, 0},
    {"savvy_InferEstimateVecListBuilderHandle_push__impl", (DL_FUNC) &savvy_InferEstimateVecListBuilderHandle_push__impl, 2},
    {"savvy_InferExplanationHandle_evidence_json__impl", (DL_FUNC) &savvy_InferExplanationHandle_evidence_json__impl, 1},
    {"savvy_InferExplanationHandle_evidence_list__impl", (DL_FUNC) &savvy_InferExplanationHandle_evidence_list__impl, 1},
    {"savvy_InferExplanationHandle_to_r__impl", (DL_FUNC) &savvy_InferExplanationHandle_to_r__impl, 1},
    {"savvy_InferGeneratedColumnHandle_err_bound__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_err_bound__impl, 1},
    {"savvy_InferGeneratedColumnHandle_has_two_part__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_has_two_part__impl, 1},
    {"savvy_InferGeneratedColumnHandle_label__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_label__impl, 1},
    {"savvy_InferGeneratedColumnHandle_mean_generated__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_mean_generated__impl, 1},
    {"savvy_InferGeneratedColumnHandle_n_root__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_n_root__impl, 1},
    {"savvy_InferGeneratedColumnHandle_n_selected__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_n_selected__impl, 1},
    {"savvy_InferGeneratedColumnHandle_residual_mean_values__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_residual_mean_values__impl, 2},
    {"savvy_InferGeneratedColumnHandle_values__impl", (DL_FUNC) &savvy_InferGeneratedColumnHandle_values__impl, 1},
    {"savvy_InferLogitStageHandle_coefficients__impl", (DL_FUNC) &savvy_InferLogitStageHandle_coefficients__impl, 1},
    {"savvy_InferLogitStageHandle_estimate_coef__impl", (DL_FUNC) &savvy_InferLogitStageHandle_estimate_coef__impl, 2},
    {"savvy_InferLogitStageHandle_estimate_contrast__impl", (DL_FUNC) &savvy_InferLogitStageHandle_estimate_contrast__impl, 2},
    {"savvy_InferLogitStageHandle_estimate_term__impl", (DL_FUNC) &savvy_InferLogitStageHandle_estimate_term__impl, 2},
    {"savvy_InferLogitStageHandle_infer_coefs__impl", (DL_FUNC) &savvy_InferLogitStageHandle_infer_coefs__impl, 9},
    {"savvy_InferLogitStageHandle_infer_contrasts__impl", (DL_FUNC) &savvy_InferLogitStageHandle_infer_contrasts__impl, 10},
    {"savvy_InferLogitStageHandle_label__impl", (DL_FUNC) &savvy_InferLogitStageHandle_label__impl, 1},
    {"savvy_InferLogitStageHandle_n_features__impl", (DL_FUNC) &savvy_InferLogitStageHandle_n_features__impl, 1},
    {"savvy_InferLogitStageHandle_n_root__impl", (DL_FUNC) &savvy_InferLogitStageHandle_n_root__impl, 1},
    {"savvy_InferLogitStageHandle_n_selected__impl", (DL_FUNC) &savvy_InferLogitStageHandle_n_selected__impl, 1},
    {"savvy_InferLogitStageHandle_predict__impl", (DL_FUNC) &savvy_InferLogitStageHandle_predict__impl, 3},
    {"savvy_InferLogitStageHandle_predict_table__impl", (DL_FUNC) &savvy_InferLogitStageHandle_predict_table__impl, 6},
    {"savvy_InferLogitStageHandle_predictor_columns__impl", (DL_FUNC) &savvy_InferLogitStageHandle_predictor_columns__impl, 1},
    {"savvy_InferLogitStageHandle_same_stage__impl", (DL_FUNC) &savvy_InferLogitStageHandle_same_stage__impl, 2},
    {"savvy_InferOlsStageHandle_coefficients__impl", (DL_FUNC) &savvy_InferOlsStageHandle_coefficients__impl, 1},
    {"savvy_InferOlsStageHandle_estimate_coef__impl", (DL_FUNC) &savvy_InferOlsStageHandle_estimate_coef__impl, 2},
    {"savvy_InferOlsStageHandle_estimate_contrast__impl", (DL_FUNC) &savvy_InferOlsStageHandle_estimate_contrast__impl, 2},
    {"savvy_InferOlsStageHandle_estimate_term__impl", (DL_FUNC) &savvy_InferOlsStageHandle_estimate_term__impl, 2},
    {"savvy_InferOlsStageHandle_infer_coefs__impl", (DL_FUNC) &savvy_InferOlsStageHandle_infer_coefs__impl, 9},
    {"savvy_InferOlsStageHandle_infer_contrasts__impl", (DL_FUNC) &savvy_InferOlsStageHandle_infer_contrasts__impl, 10},
    {"savvy_InferOlsStageHandle_label__impl", (DL_FUNC) &savvy_InferOlsStageHandle_label__impl, 1},
    {"savvy_InferOlsStageHandle_n_features__impl", (DL_FUNC) &savvy_InferOlsStageHandle_n_features__impl, 1},
    {"savvy_InferOlsStageHandle_n_root__impl", (DL_FUNC) &savvy_InferOlsStageHandle_n_root__impl, 1},
    {"savvy_InferOlsStageHandle_n_selected__impl", (DL_FUNC) &savvy_InferOlsStageHandle_n_selected__impl, 1},
    {"savvy_InferOlsStageHandle_predict__impl", (DL_FUNC) &savvy_InferOlsStageHandle_predict__impl, 3},
    {"savvy_InferOlsStageHandle_predict_table__impl", (DL_FUNC) &savvy_InferOlsStageHandle_predict_table__impl, 6},
    {"savvy_InferOlsStageHandle_predictor_columns__impl", (DL_FUNC) &savvy_InferOlsStageHandle_predictor_columns__impl, 1},
    {"savvy_InferOlsStageHandle_same_stage__impl", (DL_FUNC) &savvy_InferOlsStageHandle_same_stage__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_add__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_add__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_add_const__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_add_const__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_credible_interval__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_credible_interval__impl, 3},
    {"savvy_InferPosteriorEstimateHandle_div__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_div__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_div_const__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_div_const__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_draws_matrix__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_draws_matrix__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_evidence_json__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_evidence_json__impl, 3},
    {"savvy_InferPosteriorEstimateHandle_evidence_list__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_evidence_list__impl, 3},
    {"savvy_InferPosteriorEstimateHandle_from_idata__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_from_idata__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_label__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_label__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_mean__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_mean__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_median__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_median__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_mul__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_mul__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_mul_const__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_mul_const__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_n_chains__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_n_chains__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_n_draws__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_n_draws__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_neg__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_neg__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_rdiv_const__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_rdiv_const__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_rsub_const__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_rsub_const__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_same_plan__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_same_plan__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_sd__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_sd__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_status__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_status__impl, 1},
    {"savvy_InferPosteriorEstimateHandle_sub__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_sub__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_sub_const__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_sub_const__impl, 2},
    {"savvy_InferPosteriorEstimateHandle_summary__impl", (DL_FUNC) &savvy_InferPosteriorEstimateHandle_summary__impl, 1},
    {"savvy_InferPreparedFeOlsHandle_absorbed_dof__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_absorbed_dof__impl, 1},
    {"savvy_InferPreparedFeOlsHandle_estimate_outcome__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_estimate_outcome__impl, 4},
    {"savvy_InferPreparedFeOlsHandle_estimate_outcome_all__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_estimate_outcome_all__impl, 3},
    {"savvy_InferPreparedFeOlsHandle_n_features__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_n_features__impl, 1},
    {"savvy_InferPreparedFeOlsHandle_n_obs__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_n_obs__impl, 1},
    {"savvy_InferPreparedFeOlsHandle_n_obs_input__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_n_obs_input__impl, 1},
    {"savvy_InferPreparedFeOlsHandle_n_singletons_dropped__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_n_singletons_dropped__impl, 1},
    {"savvy_InferPreparedFeOlsHandle_rank__impl", (DL_FUNC) &savvy_InferPreparedFeOlsHandle_rank__impl, 1},
    {"savvy_InferResamplingPlanHandle_acf_column__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_acf_column__impl, 7},
    {"savvy_InferResamplingPlanHandle_acf_values__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_acf_values__impl, 3},
    {"savvy_InferResamplingPlanHandle_mean_column__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_mean_column__impl, 6},
    {"savvy_InferResamplingPlanHandle_mean_values__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_mean_values__impl, 2},
    {"savvy_InferResamplingPlanHandle_n_clusters__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_n_clusters__impl, 1},
    {"savvy_InferResamplingPlanHandle_n_replicates__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_n_replicates__impl, 1},
    {"savvy_InferResamplingPlanHandle_n_time_periods__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_n_time_periods__impl, 1},
    {"savvy_InferResamplingPlanHandle_n_units__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_n_units__impl, 1},
    {"savvy_InferResamplingPlanHandle_ols_formula__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_ols_formula__impl, 7},
    {"savvy_InferResamplingPlanHandle_ols_joint_xy__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_ols_joint_xy__impl, 3},
    {"savvy_InferResamplingPlanHandle_ols_xy__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_ols_xy__impl, 4},
    {"savvy_InferResamplingPlanHandle_same_plan__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_same_plan__impl, 2},
    {"savvy_InferResamplingPlanHandle_scheme__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_scheme__impl, 1},
    {"savvy_InferResamplingPlanHandle_sd_column__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_sd_column__impl, 6},
    {"savvy_InferResamplingPlanHandle_sd_values__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_sd_values__impl, 2},
    {"savvy_InferResamplingPlanHandle_seed__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_seed__impl, 1},
    {"savvy_InferResamplingPlanHandle_sharpe_column__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_sharpe_column__impl, 8},
    {"savvy_InferResamplingPlanHandle_sharpe_values__impl", (DL_FUNC) &savvy_InferResamplingPlanHandle_sharpe_values__impl, 4},
    {"savvy_InferRubinMultivarHandle_summary__impl", (DL_FUNC) &savvy_InferRubinMultivarHandle_summary__impl, 1},
    {"savvy_InferRubinMultivarHandle_test_d1__impl", (DL_FUNC) &savvy_InferRubinMultivarHandle_test_d1__impl, 2},
    {"savvy_InferRubinMultivarHandle_test_d1_contrast__impl", (DL_FUNC) &savvy_InferRubinMultivarHandle_test_d1_contrast__impl, 3},
    {"savvy_InferRubinMultivarHandle_to_r__impl", (DL_FUNC) &savvy_InferRubinMultivarHandle_to_r__impl, 1},
    {"savvy_InferSampleHandle_cox_ph_formula__impl", (DL_FUNC) &savvy_InferSampleHandle_cox_ph_formula__impl, 15},
    {"savvy_InferSampleHandle_cox_ph_xy__impl", (DL_FUNC) &savvy_InferSampleHandle_cox_ph_xy__impl, 11},
    {"savvy_InferSampleHandle_cox_time_varying__impl", (DL_FUNC) &savvy_InferSampleHandle_cox_time_varying__impl, 13},
    {"savvy_InferSampleHandle_dml_irm__impl", (DL_FUNC) &savvy_InferSampleHandle_dml_irm__impl, 10},
    {"savvy_InferSampleHandle_dml_plr__impl", (DL_FUNC) &savvy_InferSampleHandle_dml_plr__impl, 10},
    {"savvy_InferSampleHandle_fe_ols_formula__impl", (DL_FUNC) &savvy_InferSampleHandle_fe_ols_formula__impl, 11},
    {"savvy_InferSampleHandle_fe_ols_xy__impl", (DL_FUNC) &savvy_InferSampleHandle_fe_ols_xy__impl, 9},
    {"savvy_InferSampleHandle_filter_mask__impl", (DL_FUNC) &savvy_InferSampleHandle_filter_mask__impl, 2},
    {"savvy_InferSampleHandle_fit_logit_formula__impl", (DL_FUNC) &savvy_InferSampleHandle_fit_logit_formula__impl, 6},
    {"savvy_InferSampleHandle_fit_logit_xy__impl", (DL_FUNC) &savvy_InferSampleHandle_fit_logit_xy__impl, 4},
    {"savvy_InferSampleHandle_fit_ols_formula__impl", (DL_FUNC) &savvy_InferSampleHandle_fit_ols_formula__impl, 6},
    {"savvy_InferSampleHandle_fit_ols_xy__impl", (DL_FUNC) &savvy_InferSampleHandle_fit_ols_xy__impl, 4},
    {"savvy_InferSampleHandle_from_contributions__impl", (DL_FUNC) &savvy_InferSampleHandle_from_contributions__impl, 4},
    {"savvy_InferSampleHandle_has_clusters__impl", (DL_FUNC) &savvy_InferSampleHandle_has_clusters__impl, 1},
    {"savvy_InferSampleHandle_has_second_cluster__impl", (DL_FUNC) &savvy_InferSampleHandle_has_second_cluster__impl, 1},
    {"savvy_InferSampleHandle_has_time_axis__impl", (DL_FUNC) &savvy_InferSampleHandle_has_time_axis__impl, 1},
    {"savvy_InferSampleHandle_mean_column__impl", (DL_FUNC) &savvy_InferSampleHandle_mean_column__impl, 6},
    {"savvy_InferSampleHandle_mean_values__impl", (DL_FUNC) &savvy_InferSampleHandle_mean_values__impl, 2},
    {"savvy_InferSampleHandle_n_clusters__impl", (DL_FUNC) &savvy_InferSampleHandle_n_clusters__impl, 1},
    {"savvy_InferSampleHandle_n_root__impl", (DL_FUNC) &savvy_InferSampleHandle_n_root__impl, 1},
    {"savvy_InferSampleHandle_n_second_clusters__impl", (DL_FUNC) &savvy_InferSampleHandle_n_second_clusters__impl, 1},
    {"savvy_InferSampleHandle_n_selected__impl", (DL_FUNC) &savvy_InferSampleHandle_n_selected__impl, 1},
    {"savvy_InferSampleHandle_new_from_ids__impl", (DL_FUNC) &savvy_InferSampleHandle_new_from_ids__impl, 4},
    {"savvy_InferSampleHandle_new_from_table__impl", (DL_FUNC) &savvy_InferSampleHandle_new_from_table__impl, 5},
    {"savvy_InferSampleHandle_ols_columns__impl", (DL_FUNC) &savvy_InferSampleHandle_ols_columns__impl, 5},
    {"savvy_InferSampleHandle_ols_formula__impl", (DL_FUNC) &savvy_InferSampleHandle_ols_formula__impl, 7},
    {"savvy_InferSampleHandle_ols_xy__impl", (DL_FUNC) &savvy_InferSampleHandle_ols_xy__impl, 4},
    {"savvy_InferSampleHandle_prepare_fe_ols_xy__impl", (DL_FUNC) &savvy_InferSampleHandle_prepare_fe_ols_xy__impl, 7},
    {"savvy_InferSampleHandle_resampling_plan__impl", (DL_FUNC) &savvy_InferSampleHandle_resampling_plan__impl, 6},
    {"savvy_InferSampleHandle_residual_mean_column__impl", (DL_FUNC) &savvy_InferSampleHandle_residual_mean_column__impl, 7},
    {"savvy_InferSampleHandle_select_ids__impl", (DL_FUNC) &savvy_InferSampleHandle_select_ids__impl, 2},
    {"savvy_InferSampleHandle_verify_table_ids__impl", (DL_FUNC) &savvy_InferSampleHandle_verify_table_ids__impl, 3},
    {"savvy_InferSampleHandle_weighted_mean_values__impl", (DL_FUNC) &savvy_InferSampleHandle_weighted_mean_values__impl, 5},
    {"savvy_IntermittentHandle_fit_adida__impl", (DL_FUNC) &savvy_IntermittentHandle_fit_adida__impl, 1},
    {"savvy_IntermittentHandle_fit_croston_classic__impl", (DL_FUNC) &savvy_IntermittentHandle_fit_croston_classic__impl, 2},
    {"savvy_IntermittentHandle_fit_croston_sba__impl", (DL_FUNC) &savvy_IntermittentHandle_fit_croston_sba__impl, 2},
    {"savvy_IntermittentHandle_fit_imapa__impl", (DL_FUNC) &savvy_IntermittentHandle_fit_imapa__impl, 1},
    {"savvy_IntermittentHandle_fit_tsb__impl", (DL_FUNC) &savvy_IntermittentHandle_fit_tsb__impl, 3},
    {"savvy_IntermittentHandle_forecast__impl", (DL_FUNC) &savvy_IntermittentHandle_forecast__impl, 3},
    {"savvy_IntermittentHandle_to_list__impl", (DL_FUNC) &savvy_IntermittentHandle_to_list__impl, 1},
    {"savvy_InterventionalTreeShapHandle_from_gbdt_clf__impl", (DL_FUNC) &savvy_InterventionalTreeShapHandle_from_gbdt_clf__impl, 2},
    {"savvy_InterventionalTreeShapHandle_from_gbdt_reg__impl", (DL_FUNC) &savvy_InterventionalTreeShapHandle_from_gbdt_reg__impl, 2},
    {"savvy_InterventionalTreeShapHandle_from_gbdt_survival__impl", (DL_FUNC) &savvy_InterventionalTreeShapHandle_from_gbdt_survival__impl, 2},
    {"savvy_InterventionalTreeShapHandle_from_rf_clf__impl", (DL_FUNC) &savvy_InterventionalTreeShapHandle_from_rf_clf__impl, 2},
    {"savvy_InterventionalTreeShapHandle_from_rf_reg__impl", (DL_FUNC) &savvy_InterventionalTreeShapHandle_from_rf_reg__impl, 2},
    {"savvy_InterventionalTreeShapHandle_info__impl", (DL_FUNC) &savvy_InterventionalTreeShapHandle_info__impl, 1},
    {"savvy_InterventionalTreeShapHandle_shap_values__impl", (DL_FUNC) &savvy_InterventionalTreeShapHandle_shap_values__impl, 2},
    {"savvy_IsotonicCalibratorHandle_calibrate__impl", (DL_FUNC) &savvy_IsotonicCalibratorHandle_calibrate__impl, 2},
    {"savvy_IsotonicCalibratorHandle_calibrate_unclipped__impl", (DL_FUNC) &savvy_IsotonicCalibratorHandle_calibrate_unclipped__impl, 2},
    {"savvy_IsotonicCalibratorHandle_fit__impl", (DL_FUNC) &savvy_IsotonicCalibratorHandle_fit__impl, 3},
    {"savvy_IsotonicCalibratorHandle_info__impl", (DL_FUNC) &savvy_IsotonicCalibratorHandle_info__impl, 1},
    {"savvy_IsotonicRegressionHandle_fit__impl", (DL_FUNC) &savvy_IsotonicRegressionHandle_fit__impl, 7},
    {"savvy_IsotonicRegressionHandle_info__impl", (DL_FUNC) &savvy_IsotonicRegressionHandle_info__impl, 1},
    {"savvy_IsotonicRegressionHandle_predict__impl", (DL_FUNC) &savvy_IsotonicRegressionHandle_predict__impl, 2},
    {"savvy_IvHandle_coef__impl", (DL_FUNC) &savvy_IvHandle_coef__impl, 1},
    {"savvy_IvHandle_coef_table__impl", (DL_FUNC) &savvy_IvHandle_coef_table__impl, 2},
    {"savvy_IvHandle_col_names__impl", (DL_FUNC) &savvy_IvHandle_col_names__impl, 1},
    {"savvy_IvHandle_confint__impl", (DL_FUNC) &savvy_IvHandle_confint__impl, 2},
    {"savvy_IvHandle_diagnostics__impl", (DL_FUNC) &savvy_IvHandle_diagnostics__impl, 1},
    {"savvy_IvHandle_fit_formula__impl", (DL_FUNC) &savvy_IvHandle_fit_formula__impl, 21},
    {"savvy_IvHandle_fit_matrix__impl", (DL_FUNC) &savvy_IvHandle_fit_matrix__impl, 25},
    {"savvy_IvHandle_fitted__impl", (DL_FUNC) &savvy_IvHandle_fitted__impl, 1},
    {"savvy_IvHandle_predict_df__impl", (DL_FUNC) &savvy_IvHandle_predict_df__impl, 2},
    {"savvy_IvHandle_predict_matrix__impl", (DL_FUNC) &savvy_IvHandle_predict_matrix__impl, 2},
    {"savvy_IvHandle_residuals__impl", (DL_FUNC) &savvy_IvHandle_residuals__impl, 1},
    {"savvy_IvHandle_summary_text__impl", (DL_FUNC) &savvy_IvHandle_summary_text__impl, 1},
    {"savvy_IvHandle_vcov_matrix__impl", (DL_FUNC) &savvy_IvHandle_vcov_matrix__impl, 1},
    {"savvy_Kde1dHandle_bandwidth__impl", (DL_FUNC) &savvy_Kde1dHandle_bandwidth__impl, 1},
    {"savvy_Kde1dHandle_evaluate__impl", (DL_FUNC) &savvy_Kde1dHandle_evaluate__impl, 2},
    {"savvy_Kde1dHandle_evaluate_grid_fft__impl", (DL_FUNC) &savvy_Kde1dHandle_evaluate_grid_fft__impl, 4},
    {"savvy_Kde1dHandle_fit__impl", (DL_FUNC) &savvy_Kde1dHandle_fit__impl, 4},
    {"savvy_Kde1dHandle_kernel__impl", (DL_FUNC) &savvy_Kde1dHandle_kernel__impl, 1},
    {"savvy_KdeNdHandle_bandwidth_factor__impl", (DL_FUNC) &savvy_KdeNdHandle_bandwidth_factor__impl, 1},
    {"savvy_KdeNdHandle_dim__impl", (DL_FUNC) &savvy_KdeNdHandle_dim__impl, 1},
    {"savvy_KdeNdHandle_fit__impl", (DL_FUNC) &savvy_KdeNdHandle_fit__impl, 3},
    {"savvy_KdeNdHandle_log_pdf__impl", (DL_FUNC) &savvy_KdeNdHandle_log_pdf__impl, 2},
    {"savvy_KdeNdHandle_log_pdf_mat__impl", (DL_FUNC) &savvy_KdeNdHandle_log_pdf_mat__impl, 2},
    {"savvy_KdeNdHandle_pdf__impl", (DL_FUNC) &savvy_KdeNdHandle_pdf__impl, 2},
    {"savvy_KdeNdHandle_pdf_mat__impl", (DL_FUNC) &savvy_KdeNdHandle_pdf_mat__impl, 2},
    {"savvy_KmHandle_fit__impl", (DL_FUNC) &savvy_KmHandle_fit__impl, 7},
    {"savvy_KmHandle_life_table__impl", (DL_FUNC) &savvy_KmHandle_life_table__impl, 1},
    {"savvy_KmHandle_median_survival__impl", (DL_FUNC) &savvy_KmHandle_median_survival__impl, 1},
    {"savvy_KmHandle_rmst__impl", (DL_FUNC) &savvy_KmHandle_rmst__impl, 2},
    {"savvy_KmHandle_survival_at__impl", (DL_FUNC) &savvy_KmHandle_survival_at__impl, 2},
    {"savvy_KmHandle_table__impl", (DL_FUNC) &savvy_KmHandle_table__impl, 1},
    {"savvy_LatinHypercubeHandle_dim__impl", (DL_FUNC) &savvy_LatinHypercubeHandle_dim__impl, 1},
    {"savvy_LatinHypercubeHandle_generate__impl", (DL_FUNC) &savvy_LatinHypercubeHandle_generate__impl, 2},
    {"savvy_LatinHypercubeHandle_new__impl", (DL_FUNC) &savvy_LatinHypercubeHandle_new__impl, 4},
    {"savvy_LcaHandle_details__impl", (DL_FUNC) &savvy_LcaHandle_details__impl, 1},
    {"savvy_LcaHandle_fit__impl", (DL_FUNC) &savvy_LcaHandle_fit__impl, 8},
    {"savvy_LcaHandle_predict__impl", (DL_FUNC) &savvy_LcaHandle_predict__impl, 2},
    {"savvy_LcaHandle_predict_proba__impl", (DL_FUNC) &savvy_LcaHandle_predict_proba__impl, 2},
    {"savvy_LdaHandle_details__impl", (DL_FUNC) &savvy_LdaHandle_details__impl, 1},
    {"savvy_LdaHandle_fit__impl", (DL_FUNC) &savvy_LdaHandle_fit__impl, 4},
    {"savvy_LdaHandle_predict__impl", (DL_FUNC) &savvy_LdaHandle_predict__impl, 2},
    {"savvy_LdaHandle_predict_proba__impl", (DL_FUNC) &savvy_LdaHandle_predict_proba__impl, 2},
    {"savvy_LinearDmlHandle_coef__impl", (DL_FUNC) &savvy_LinearDmlHandle_coef__impl, 1},
    {"savvy_LinearDmlHandle_coef_table__impl", (DL_FUNC) &savvy_LinearDmlHandle_coef_table__impl, 2},
    {"savvy_LinearDmlHandle_confint__impl", (DL_FUNC) &savvy_LinearDmlHandle_confint__impl, 2},
    {"savvy_LinearDmlHandle_diagnostics__impl", (DL_FUNC) &savvy_LinearDmlHandle_diagnostics__impl, 1},
    {"savvy_LinearDmlHandle_fit__impl", (DL_FUNC) &savvy_LinearDmlHandle_fit__impl, 10},
    {"savvy_LinearDmlHandle_predict_effect__impl", (DL_FUNC) &savvy_LinearDmlHandle_predict_effect__impl, 4},
    {"savvy_LinearDmlHandle_summary_text__impl", (DL_FUNC) &savvy_LinearDmlHandle_summary_text__impl, 1},
    {"savvy_LinearDmlHandle_vcov_matrix__impl", (DL_FUNC) &savvy_LinearDmlHandle_vcov_matrix__impl, 1},
    {"savvy_LpaHandle_details__impl", (DL_FUNC) &savvy_LpaHandle_details__impl, 1},
    {"savvy_LpaHandle_fit__impl", (DL_FUNC) &savvy_LpaHandle_fit__impl, 8},
    {"savvy_LpaHandle_predict__impl", (DL_FUNC) &savvy_LpaHandle_predict__impl, 2},
    {"savvy_LpaHandle_predict_proba__impl", (DL_FUNC) &savvy_LpaHandle_predict_proba__impl, 2},
    {"savvy_MarkovKernel1dHandle_add__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_add__impl, 2},
    {"savvy_MarkovKernel1dHandle_from_gp_kernel__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_from_gp_kernel__impl, 1},
    {"savvy_MarkovKernel1dHandle_matern12__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_matern12__impl, 2},
    {"savvy_MarkovKernel1dHandle_matern32__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_matern32__impl, 2},
    {"savvy_MarkovKernel1dHandle_matern52__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_matern52__impl, 2},
    {"savvy_MarkovKernel1dHandle_n_params__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_n_params__impl, 1},
    {"savvy_MarkovKernel1dHandle_pack_log_params__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_pack_log_params__impl, 1},
    {"savvy_MarkovKernel1dHandle_param_names__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_param_names__impl, 1},
    {"savvy_MarkovKernel1dHandle_state_dim__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_state_dim__impl, 1},
    {"savvy_MarkovKernel1dHandle_to_gp_kernel__impl", (DL_FUNC) &savvy_MarkovKernel1dHandle_to_gp_kernel__impl, 1},
    {"savvy_McaHandle_details__impl", (DL_FUNC) &savvy_McaHandle_details__impl, 1},
    {"savvy_McaHandle_fit__impl", (DL_FUNC) &savvy_McaHandle_fit__impl, 3},
    {"savvy_McfHandle_fit_ghosh_lin__impl", (DL_FUNC) &savvy_McfHandle_fit_ghosh_lin__impl, 4},
    {"savvy_McfHandle_fit_nelson_aalen__impl", (DL_FUNC) &savvy_McfHandle_fit_nelson_aalen__impl, 5},
    {"savvy_McfHandle_mcf_at__impl", (DL_FUNC) &savvy_McfHandle_mcf_at__impl, 2},
    {"savvy_McfHandle_table__impl", (DL_FUNC) &savvy_McfHandle_table__impl, 1},
    {"savvy_MetaRegressionHandle_fit__impl", (DL_FUNC) &savvy_MetaRegressionHandle_fit__impl, 8},
    {"savvy_MetaRegressionHandle_predict__impl", (DL_FUNC) &savvy_MetaRegressionHandle_predict__impl, 2},
    {"savvy_MetaRegressionHandle_results__impl", (DL_FUNC) &savvy_MetaRegressionHandle_results__impl, 1},
    {"savvy_MiceResultHandle_fit__impl", (DL_FUNC) &savvy_MiceResultHandle_fit__impl, 14},
    {"savvy_MiceResultHandle_impute_new_data__impl", (DL_FUNC) &savvy_MiceResultHandle_impute_new_data__impl, 3},
    {"savvy_MiceResultHandle_imputed_datasets__impl", (DL_FUNC) &savvy_MiceResultHandle_imputed_datasets__impl, 1},
    {"savvy_MiceResultHandle_meta__impl", (DL_FUNC) &savvy_MiceResultHandle_meta__impl, 1},
    {"savvy_MiceResultHandle_missing_counts__impl", (DL_FUNC) &savvy_MiceResultHandle_missing_counts__impl, 1},
    {"savvy_MiceResultHandle_trace__impl", (DL_FUNC) &savvy_MiceResultHandle_trace__impl, 1},
    {"savvy_MidasHandle_fit__impl", (DL_FUNC) &savvy_MidasHandle_fit__impl, 8},
    {"savvy_MidasHandle_predict__impl", (DL_FUNC) &savvy_MidasHandle_predict__impl, 3},
    {"savvy_MidasHandle_to_list__impl", (DL_FUNC) &savvy_MidasHandle_to_list__impl, 1},
    {"savvy_MirtHandle_details__impl", (DL_FUNC) &savvy_MirtHandle_details__impl, 1},
    {"savvy_MirtHandle_fit__impl", (DL_FUNC) &savvy_MirtHandle_fit__impl, 16},
    {"savvy_MirtHandle_item_fit_s_chi2__impl", (DL_FUNC) &savvy_MirtHandle_item_fit_s_chi2__impl, 2},
    {"savvy_MirtHandle_item_information__impl", (DL_FUNC) &savvy_MirtHandle_item_information__impl, 3},
    {"savvy_MirtHandle_item_probs__impl", (DL_FUNC) &savvy_MirtHandle_item_probs__impl, 3},
    {"savvy_MirtHandle_m2_fit__impl", (DL_FUNC) &savvy_MirtHandle_m2_fit__impl, 2},
    {"savvy_MirtHandle_score_eap__impl", (DL_FUNC) &savvy_MirtHandle_score_eap__impl, 2},
    {"savvy_MirtHandle_score_map__impl", (DL_FUNC) &savvy_MirtHandle_score_map__impl, 2},
    {"savvy_MirtHandle_score_mle__impl", (DL_FUNC) &savvy_MirtHandle_score_mle__impl, 2},
    {"savvy_MirtHandle_test_information__impl", (DL_FUNC) &savvy_MirtHandle_test_information__impl, 2},
    {"savvy_MixedLogitHandle_fit__impl", (DL_FUNC) &savvy_MixedLogitHandle_fit__impl, 15},
    {"savvy_MixedLogitHandle_predict_proba__impl", (DL_FUNC) &savvy_MixedLogitHandle_predict_proba__impl, 3},
    {"savvy_MixedLogitHandle_to_list__impl", (DL_FUNC) &savvy_MixedLogitHandle_to_list__impl, 1},
    {"savvy_MixedLogitHandle_wtp__impl", (DL_FUNC) &savvy_MixedLogitHandle_wtp__impl, 3},
    {"savvy_MixtureCureHandle_fit__impl", (DL_FUNC) &savvy_MixtureCureHandle_fit__impl, 10},
    {"savvy_MixtureCureHandle_info__impl", (DL_FUNC) &savvy_MixtureCureHandle_info__impl, 1},
    {"savvy_MixtureCureHandle_predict_incidence__impl", (DL_FUNC) &savvy_MixtureCureHandle_predict_incidence__impl, 2},
    {"savvy_MixtureCureHandle_predict_latency_survival__impl", (DL_FUNC) &savvy_MixtureCureHandle_predict_latency_survival__impl, 3},
    {"savvy_MixtureCureHandle_predict_survival__impl", (DL_FUNC) &savvy_MixtureCureHandle_predict_survival__impl, 4},
    {"savvy_ModelTableHandle_new__impl", (DL_FUNC) &savvy_ModelTableHandle_new__impl, 0},
    {"savvy_ModelTableHandle_push_aft__impl", (DL_FUNC) &savvy_ModelTableHandle_push_aft__impl, 2},
    {"savvy_ModelTableHandle_push_cox__impl", (DL_FUNC) &savvy_ModelTableHandle_push_cox__impl, 2},
    {"savvy_ModelTableHandle_push_feglm__impl", (DL_FUNC) &savvy_ModelTableHandle_push_feglm__impl, 2},
    {"savvy_ModelTableHandle_push_fenegbin__impl", (DL_FUNC) &savvy_ModelTableHandle_push_fenegbin__impl, 2},
    {"savvy_ModelTableHandle_push_feols__impl", (DL_FUNC) &savvy_ModelTableHandle_push_feols__impl, 2},
    {"savvy_ModelTableHandle_push_glm__impl", (DL_FUNC) &savvy_ModelTableHandle_push_glm__impl, 2},
    {"savvy_ModelTableHandle_push_iv__impl", (DL_FUNC) &savvy_ModelTableHandle_push_iv__impl, 2},
    {"savvy_ModelTableHandle_push_ols__impl", (DL_FUNC) &savvy_ModelTableHandle_push_ols__impl, 2},
    {"savvy_ModelTableHandle_render__impl", (DL_FUNC) &savvy_ModelTableHandle_render__impl, 14},
    {"savvy_MultiStateAjHandle_cov_at__impl", (DL_FUNC) &savvy_MultiStateAjHandle_cov_at__impl, 2},
    {"savvy_MultiStateAjHandle_fit__impl", (DL_FUNC) &savvy_MultiStateAjHandle_fit__impl, 10},
    {"savvy_MultiStateAjHandle_info__impl", (DL_FUNC) &savvy_MultiStateAjHandle_info__impl, 1},
    {"savvy_MultiStateAjHandle_rmst__impl", (DL_FUNC) &savvy_MultiStateAjHandle_rmst__impl, 3},
    {"savvy_MultiStateAjHandle_state_occupation__impl", (DL_FUNC) &savvy_MultiStateAjHandle_state_occupation__impl, 3},
    {"savvy_MultiStateAjHandle_std_error_at__impl", (DL_FUNC) &savvy_MultiStateAjHandle_std_error_at__impl, 2},
    {"savvy_MultiStateAjHandle_transition_prob_at__impl", (DL_FUNC) &savvy_MultiStateAjHandle_transition_prob_at__impl, 2},
    {"savvy_MultiStateCoxHandle_fit__impl", (DL_FUNC) &savvy_MultiStateCoxHandle_fit__impl, 18},
    {"savvy_MultiStateCoxHandle_info__impl", (DL_FUNC) &savvy_MultiStateCoxHandle_info__impl, 1},
    {"savvy_MultiStateCoxHandle_predict_transition_probs__impl", (DL_FUNC) &savvy_MultiStateCoxHandle_predict_transition_probs__impl, 4},
    {"savvy_NaturalSplineBasisHandle_details__impl", (DL_FUNC) &savvy_NaturalSplineBasisHandle_details__impl, 1},
    {"savvy_NaturalSplineBasisHandle_eval__impl", (DL_FUNC) &savvy_NaturalSplineBasisHandle_eval__impl, 2},
    {"savvy_NaturalSplineBasisHandle_eval_second_deriv__impl", (DL_FUNC) &savvy_NaturalSplineBasisHandle_eval_second_deriv__impl, 2},
    {"savvy_NaturalSplineBasisHandle_fit__impl", (DL_FUNC) &savvy_NaturalSplineBasisHandle_fit__impl, 3},
    {"savvy_NelsonAalenHandle_cumhaz_at__impl", (DL_FUNC) &savvy_NelsonAalenHandle_cumhaz_at__impl, 2},
    {"savvy_NelsonAalenHandle_fit__impl", (DL_FUNC) &savvy_NelsonAalenHandle_fit__impl, 6},
    {"savvy_NelsonAalenHandle_table__impl", (DL_FUNC) &savvy_NelsonAalenHandle_table__impl, 1},
    {"savvy_NestedLogitHandle_fit__impl", (DL_FUNC) &savvy_NestedLogitHandle_fit__impl, 8},
    {"savvy_NestedLogitHandle_predict_proba__impl", (DL_FUNC) &savvy_NestedLogitHandle_predict_proba__impl, 2},
    {"savvy_NestedLogitHandle_to_list__impl", (DL_FUNC) &savvy_NestedLogitHandle_to_list__impl, 1},
    {"savvy_NlmeHandle_fit__impl", (DL_FUNC) &savvy_NlmeHandle_fit__impl, 17},
    {"savvy_NlmeHandle_predict_conditional__impl", (DL_FUNC) &savvy_NlmeHandle_predict_conditional__impl, 4},
    {"savvy_NlmeHandle_predict_fixed__impl", (DL_FUNC) &savvy_NlmeHandle_predict_fixed__impl, 3},
    {"savvy_NlmeHandle_to_list__impl", (DL_FUNC) &savvy_NlmeHandle_to_list__impl, 1},
    {"savvy_NlsHandle_fit__impl", (DL_FUNC) &savvy_NlsHandle_fit__impl, 14},
    {"savvy_NlsHandle_predict__impl", (DL_FUNC) &savvy_NlsHandle_predict__impl, 7},
    {"savvy_NlsHandle_profile_confint__impl", (DL_FUNC) &savvy_NlsHandle_profile_confint__impl, 6},
    {"savvy_NlsHandle_to_list__impl", (DL_FUNC) &savvy_NlsHandle_to_list__impl, 1},
    {"savvy_NonParamDmlHandle_details__impl", (DL_FUNC) &savvy_NonParamDmlHandle_details__impl, 1},
    {"savvy_NonParamDmlHandle_effect__impl", (DL_FUNC) &savvy_NonParamDmlHandle_effect__impl, 2},
    {"savvy_NonParamDmlHandle_fit__impl", (DL_FUNC) &savvy_NonParamDmlHandle_fit__impl, 10},
    {"savvy_NonconvexHandle_fit__impl", (DL_FUNC) &savvy_NonconvexHandle_fit__impl, 12},
    {"savvy_NonconvexHandle_fit_cv__impl", (DL_FUNC) &savvy_NonconvexHandle_fit_cv__impl, 14},
    {"savvy_NonconvexHandle_fit_path__impl", (DL_FUNC) &savvy_NonconvexHandle_fit_path__impl, 13},
    {"savvy_NonconvexHandle_predict__impl", (DL_FUNC) &savvy_NonconvexHandle_predict__impl, 5},
    {"savvy_NonconvexHandle_to_list__impl", (DL_FUNC) &savvy_NonconvexHandle_to_list__impl, 1},
    {"savvy_NonlinearGmmHandle_c_test__impl", (DL_FUNC) &savvy_NonlinearGmmHandle_c_test__impl, 5},
    {"savvy_NonlinearGmmHandle_fit__impl", (DL_FUNC) &savvy_NonlinearGmmHandle_fit__impl, 18},
    {"savvy_NonlinearGmmHandle_to_list__impl", (DL_FUNC) &savvy_NonlinearGmmHandle_to_list__impl, 1},
    {"savvy_OdeSolutionHandle_details__impl", (DL_FUNC) &savvy_OdeSolutionHandle_details__impl, 1},
    {"savvy_OdeSolutionHandle_eval__impl", (DL_FUNC) &savvy_OdeSolutionHandle_eval__impl, 2},
    {"savvy_OdeSolutionHandle_solve__impl", (DL_FUNC) &savvy_OdeSolutionHandle_solve__impl, 14},
    {"savvy_OlsHandle_coef__impl", (DL_FUNC) &savvy_OlsHandle_coef__impl, 1},
    {"savvy_OlsHandle_coef_table__impl", (DL_FUNC) &savvy_OlsHandle_coef_table__impl, 7},
    {"savvy_OlsHandle_col_names__impl", (DL_FUNC) &savvy_OlsHandle_col_names__impl, 1},
    {"savvy_OlsHandle_confint__impl", (DL_FUNC) &savvy_OlsHandle_confint__impl, 7},
    {"savvy_OlsHandle_diagnostics__impl", (DL_FUNC) &savvy_OlsHandle_diagnostics__impl, 1},
    {"savvy_OlsHandle_fit_formula__impl", (DL_FUNC) &savvy_OlsHandle_fit_formula__impl, 9},
    {"savvy_OlsHandle_fit_matrix__impl", (DL_FUNC) &savvy_OlsHandle_fit_matrix__impl, 10},
    {"savvy_OlsHandle_fitted__impl", (DL_FUNC) &savvy_OlsHandle_fitted__impl, 1},
    {"savvy_OlsHandle_predict_df__impl", (DL_FUNC) &savvy_OlsHandle_predict_df__impl, 4},
    {"savvy_OlsHandle_predict_matrix__impl", (DL_FUNC) &savvy_OlsHandle_predict_matrix__impl, 4},
    {"savvy_OlsHandle_residuals__impl", (DL_FUNC) &savvy_OlsHandle_residuals__impl, 1},
    {"savvy_OlsHandle_summary_text__impl", (DL_FUNC) &savvy_OlsHandle_summary_text__impl, 6},
    {"savvy_OlsHandle_vcov_matrix__impl", (DL_FUNC) &savvy_OlsHandle_vcov_matrix__impl, 6},
    {"savvy_OnlineCovHandle_corr__impl", (DL_FUNC) &savvy_OnlineCovHandle_corr__impl, 1},
    {"savvy_OnlineCovHandle_cov__impl", (DL_FUNC) &savvy_OnlineCovHandle_cov__impl, 2},
    {"savvy_OnlineCovHandle_dim__impl", (DL_FUNC) &savvy_OnlineCovHandle_dim__impl, 1},
    {"savvy_OnlineCovHandle_fit_one__impl", (DL_FUNC) &savvy_OnlineCovHandle_fit_one__impl, 2},
    {"savvy_OnlineCovHandle_fit_slice__impl", (DL_FUNC) &savvy_OnlineCovHandle_fit_slice__impl, 2},
    {"savvy_OnlineCovHandle_mean__impl", (DL_FUNC) &savvy_OnlineCovHandle_mean__impl, 1},
    {"savvy_OnlineCovHandle_merge__impl", (DL_FUNC) &savvy_OnlineCovHandle_merge__impl, 2},
    {"savvy_OnlineCovHandle_n_obs__impl", (DL_FUNC) &savvy_OnlineCovHandle_n_obs__impl, 1},
    {"savvy_OnlineCovHandle_new__impl", (DL_FUNC) &savvy_OnlineCovHandle_new__impl, 1},
    {"savvy_OnlineMeanVarHandle_excess_kurtosis__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_excess_kurtosis__impl, 1},
    {"savvy_OnlineMeanVarHandle_fit_one__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_fit_one__impl, 2},
    {"savvy_OnlineMeanVarHandle_fit_slice__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_fit_slice__impl, 2},
    {"savvy_OnlineMeanVarHandle_max__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_max__impl, 1},
    {"savvy_OnlineMeanVarHandle_mean__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_mean__impl, 1},
    {"savvy_OnlineMeanVarHandle_merge__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_merge__impl, 2},
    {"savvy_OnlineMeanVarHandle_min__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_min__impl, 1},
    {"savvy_OnlineMeanVarHandle_n_obs__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_n_obs__impl, 1},
    {"savvy_OnlineMeanVarHandle_new__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_new__impl, 0},
    {"savvy_OnlineMeanVarHandle_skewness__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_skewness__impl, 1},
    {"savvy_OnlineMeanVarHandle_std_dev__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_std_dev__impl, 2},
    {"savvy_OnlineMeanVarHandle_sum_sq_dev__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_sum_sq_dev__impl, 1},
    {"savvy_OnlineMeanVarHandle_sum_sq_uncentered__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_sum_sq_uncentered__impl, 1},
    {"savvy_OnlineMeanVarHandle_variance__impl", (DL_FUNC) &savvy_OnlineMeanVarHandle_variance__impl, 2},
    {"savvy_OnlineOlsHandle_design_dim__impl", (DL_FUNC) &savvy_OnlineOlsHandle_design_dim__impl, 1},
    {"savvy_OnlineOlsHandle_fit_intercept__impl", (DL_FUNC) &savvy_OnlineOlsHandle_fit_intercept__impl, 1},
    {"savvy_OnlineOlsHandle_fit_one__impl", (DL_FUNC) &savvy_OnlineOlsHandle_fit_one__impl, 3},
    {"savvy_OnlineOlsHandle_fit_slice__impl", (DL_FUNC) &savvy_OnlineOlsHandle_fit_slice__impl, 3},
    {"savvy_OnlineOlsHandle_merge__impl", (DL_FUNC) &savvy_OnlineOlsHandle_merge__impl, 2},
    {"savvy_OnlineOlsHandle_n_features__impl", (DL_FUNC) &savvy_OnlineOlsHandle_n_features__impl, 1},
    {"savvy_OnlineOlsHandle_n_obs__impl", (DL_FUNC) &savvy_OnlineOlsHandle_n_obs__impl, 1},
    {"savvy_OnlineOlsHandle_new__impl", (DL_FUNC) &savvy_OnlineOlsHandle_new__impl, 2},
    {"savvy_OnlineOlsHandle_solve__impl", (DL_FUNC) &savvy_OnlineOlsHandle_solve__impl, 3},
    {"savvy_OnlineQrHandle_fit_one__impl", (DL_FUNC) &savvy_OnlineQrHandle_fit_one__impl, 2},
    {"savvy_OnlineQrHandle_fit_slice__impl", (DL_FUNC) &savvy_OnlineQrHandle_fit_slice__impl, 2},
    {"savvy_OnlineQrHandle_flush__impl", (DL_FUNC) &savvy_OnlineQrHandle_flush__impl, 1},
    {"savvy_OnlineQrHandle_merge__impl", (DL_FUNC) &savvy_OnlineQrHandle_merge__impl, 2},
    {"savvy_OnlineQrHandle_n_obs__impl", (DL_FUNC) &savvy_OnlineQrHandle_n_obs__impl, 1},
    {"savvy_OnlineQrHandle_ncols__impl", (DL_FUNC) &savvy_OnlineQrHandle_ncols__impl, 1},
    {"savvy_OnlineQrHandle_new__impl", (DL_FUNC) &savvy_OnlineQrHandle_new__impl, 1},
    {"savvy_OnlineQrHandle_r_matrix__impl", (DL_FUNC) &savvy_OnlineQrHandle_r_matrix__impl, 1},
    {"savvy_OrthoIvHandle_coef__impl", (DL_FUNC) &savvy_OrthoIvHandle_coef__impl, 1},
    {"savvy_OrthoIvHandle_coef_table__impl", (DL_FUNC) &savvy_OrthoIvHandle_coef_table__impl, 2},
    {"savvy_OrthoIvHandle_confint__impl", (DL_FUNC) &savvy_OrthoIvHandle_confint__impl, 2},
    {"savvy_OrthoIvHandle_diagnostics__impl", (DL_FUNC) &savvy_OrthoIvHandle_diagnostics__impl, 1},
    {"savvy_OrthoIvHandle_effect__impl", (DL_FUNC) &savvy_OrthoIvHandle_effect__impl, 2},
    {"savvy_OrthoIvHandle_fit__impl", (DL_FUNC) &savvy_OrthoIvHandle_fit__impl, 14},
    {"savvy_OrthoIvHandle_meta__impl", (DL_FUNC) &savvy_OrthoIvHandle_meta__impl, 1},
    {"savvy_OrthoIvHandle_summary_text__impl", (DL_FUNC) &savvy_OrthoIvHandle_summary_text__impl, 1},
    {"savvy_OrthoIvHandle_vcov_matrix__impl", (DL_FUNC) &savvy_OrthoIvHandle_vcov_matrix__impl, 1},
    {"savvy_P2QuantileHandle_fit_one__impl", (DL_FUNC) &savvy_P2QuantileHandle_fit_one__impl, 2},
    {"savvy_P2QuantileHandle_fit_slice__impl", (DL_FUNC) &savvy_P2QuantileHandle_fit_slice__impl, 2},
    {"savvy_P2QuantileHandle_merge__impl", (DL_FUNC) &savvy_P2QuantileHandle_merge__impl, 2},
    {"savvy_P2QuantileHandle_n_obs__impl", (DL_FUNC) &savvy_P2QuantileHandle_n_obs__impl, 1},
    {"savvy_P2QuantileHandle_new__impl", (DL_FUNC) &savvy_P2QuantileHandle_new__impl, 1},
    {"savvy_P2QuantileHandle_quantile__impl", (DL_FUNC) &savvy_P2QuantileHandle_quantile__impl, 1},
    {"savvy_P2QuantileHandle_target_q__impl", (DL_FUNC) &savvy_P2QuantileHandle_target_q__impl, 1},
    {"savvy_PaceHandle_fit__impl", (DL_FUNC) &savvy_PaceHandle_fit__impl, 7},
    {"savvy_PaceHandle_predict_subject__impl", (DL_FUNC) &savvy_PaceHandle_predict_subject__impl, 3},
    {"savvy_PaceHandle_to_list__impl", (DL_FUNC) &savvy_PaceHandle_to_list__impl, 1},
    {"savvy_PanelFeolsMultiHandle_fit_multi__impl", (DL_FUNC) &savvy_PanelFeolsMultiHandle_fit_multi__impl, 19},
    {"savvy_PanelFeolsMultiHandle_get__impl", (DL_FUNC) &savvy_PanelFeolsMultiHandle_get__impl, 2},
    {"savvy_PanelFeolsMultiHandle_len__impl", (DL_FUNC) &savvy_PanelFeolsMultiHandle_len__impl, 1},
    {"savvy_PanelPreparedFeolsHandle_fit_outcome__impl", (DL_FUNC) &savvy_PanelPreparedFeolsHandle_fit_outcome__impl, 9},
    {"savvy_PanelPreparedFeolsHandle_fit_outcomes__impl", (DL_FUNC) &savvy_PanelPreparedFeolsHandle_fit_outcomes__impl, 9},
    {"savvy_PanelPreparedFeolsHandle_info__impl", (DL_FUNC) &savvy_PanelPreparedFeolsHandle_info__impl, 1},
    {"savvy_PanelPreparedFeolsHandle_prepare__impl", (DL_FUNC) &savvy_PanelPreparedFeolsHandle_prepare__impl, 18},
    {"savvy_PcaHandle_details__impl", (DL_FUNC) &savvy_PcaHandle_details__impl, 1},
    {"savvy_PcaHandle_fit__impl", (DL_FUNC) &savvy_PcaHandle_fit__impl, 8},
    {"savvy_PcaHandle_inverse_transform__impl", (DL_FUNC) &savvy_PcaHandle_inverse_transform__impl, 2},
    {"savvy_PcaHandle_transform__impl", (DL_FUNC) &savvy_PcaHandle_transform__impl, 2},
    {"savvy_PenalizedHandle_coef__impl", (DL_FUNC) &savvy_PenalizedHandle_coef__impl, 1},
    {"savvy_PenalizedHandle_diagnostics__impl", (DL_FUNC) &savvy_PenalizedHandle_diagnostics__impl, 1},
    {"savvy_PenalizedHandle_fit_lasso__impl", (DL_FUNC) &savvy_PenalizedHandle_fit_lasso__impl, 7},
    {"savvy_PenalizedHandle_fit_ridge__impl", (DL_FUNC) &savvy_PenalizedHandle_fit_ridge__impl, 6},
    {"savvy_PenalizedHandle_fitted__impl", (DL_FUNC) &savvy_PenalizedHandle_fitted__impl, 1},
    {"savvy_PenalizedHandle_predict_matrix__impl", (DL_FUNC) &savvy_PenalizedHandle_predict_matrix__impl, 2},
    {"savvy_PenalizedHandle_residuals__impl", (DL_FUNC) &savvy_PenalizedHandle_residuals__impl, 1},
    {"savvy_PenalizedLogitLearnerHandle_coef__impl", (DL_FUNC) &savvy_PenalizedLogitLearnerHandle_coef__impl, 1},
    {"savvy_PenalizedLogitLearnerHandle_fit__impl", (DL_FUNC) &savvy_PenalizedLogitLearnerHandle_fit__impl, 11},
    {"savvy_PenalizedLogitLearnerHandle_info__impl", (DL_FUNC) &savvy_PenalizedLogitLearnerHandle_info__impl, 1},
    {"savvy_PenalizedLogitLearnerHandle_predict_proba__impl", (DL_FUNC) &savvy_PenalizedLogitLearnerHandle_predict_proba__impl, 2},
    {"savvy_PlsHandle_details__impl", (DL_FUNC) &savvy_PlsHandle_details__impl, 1},
    {"savvy_PlsHandle_fit__impl", (DL_FUNC) &savvy_PlsHandle_fit__impl, 6},
    {"savvy_PlsHandle_predict__impl", (DL_FUNC) &savvy_PlsHandle_predict__impl, 2},
    {"savvy_PlsHandle_transform__impl", (DL_FUNC) &savvy_PlsHandle_transform__impl, 2},
    {"savvy_PlsHandle_transform_y__impl", (DL_FUNC) &savvy_PlsHandle_transform_y__impl, 2},
    {"savvy_PolicyTreeHandle_details__impl", (DL_FUNC) &savvy_PolicyTreeHandle_details__impl, 1},
    {"savvy_PolicyTreeHandle_evaluate__impl", (DL_FUNC) &savvy_PolicyTreeHandle_evaluate__impl, 4},
    {"savvy_PolicyTreeHandle_fit__impl", (DL_FUNC) &savvy_PolicyTreeHandle_fit__impl, 5},
    {"savvy_PolicyTreeHandle_predict_action__impl", (DL_FUNC) &savvy_PolicyTreeHandle_predict_action__impl, 2},
    {"savvy_PolyStateHandle_details__impl", (DL_FUNC) &savvy_PolyStateHandle_details__impl, 1},
    {"savvy_PolyStateHandle_eval__impl", (DL_FUNC) &savvy_PolyStateHandle_eval__impl, 2},
    {"savvy_PolyStateHandle_fit__impl", (DL_FUNC) &savvy_PolyStateHandle_fit__impl, 3},
    {"savvy_PostResultHandle_conf_high__impl", (DL_FUNC) &savvy_PostResultHandle_conf_high__impl, 1},
    {"savvy_PostResultHandle_conf_low__impl", (DL_FUNC) &savvy_PostResultHandle_conf_low__impl, 1},
    {"savvy_PostResultHandle_confint__impl", (DL_FUNC) &savvy_PostResultHandle_confint__impl, 1},
    {"savvy_PostResultHandle_estimates__impl", (DL_FUNC) &savvy_PostResultHandle_estimates__impl, 1},
    {"savvy_PostResultHandle_metadata__impl", (DL_FUNC) &savvy_PostResultHandle_metadata__impl, 1},
    {"savvy_PostResultHandle_n_rows__impl", (DL_FUNC) &savvy_PostResultHandle_n_rows__impl, 1},
    {"savvy_PostResultHandle_p_values__impl", (DL_FUNC) &savvy_PostResultHandle_p_values__impl, 1},
    {"savvy_PostResultHandle_row_names__impl", (DL_FUNC) &savvy_PostResultHandle_row_names__impl, 1},
    {"savvy_PostResultHandle_statistics__impl", (DL_FUNC) &savvy_PostResultHandle_statistics__impl, 1},
    {"savvy_PostResultHandle_std_errors__impl", (DL_FUNC) &savvy_PostResultHandle_std_errors__impl, 1},
    {"savvy_PostResultHandle_summary_text__impl", (DL_FUNC) &savvy_PostResultHandle_summary_text__impl, 1},
    {"savvy_PostResultHandle_tidy_list__impl", (DL_FUNC) &savvy_PostResultHandle_tidy_list__impl, 1},
    {"savvy_PostResultHandle_vcov_matrix__impl", (DL_FUNC) &savvy_PostResultHandle_vcov_matrix__impl, 1},
    {"savvy_PostTargetHandle_avg_comparisons__impl", (DL_FUNC) &savvy_PostTargetHandle_avg_comparisons__impl, 16},
    {"savvy_PostTargetHandle_avg_predictions__impl", (DL_FUNC) &savvy_PostTargetHandle_avg_predictions__impl, 13},
    {"savvy_PostTargetHandle_avg_slopes__impl", (DL_FUNC) &savvy_PostTargetHandle_avg_slopes__impl, 15},
    {"savvy_PostTargetHandle_comparisons__impl", (DL_FUNC) &savvy_PostTargetHandle_comparisons__impl, 16},
    {"savvy_PostTargetHandle_datagrid__impl", (DL_FUNC) &savvy_PostTargetHandle_datagrid__impl, 9},
    {"savvy_PostTargetHandle_from_aft__impl", (DL_FUNC) &savvy_PostTargetHandle_from_aft__impl, 1},
    {"savvy_PostTargetHandle_from_cox__impl", (DL_FUNC) &savvy_PostTargetHandle_from_cox__impl, 1},
    {"savvy_PostTargetHandle_from_feglm__impl", (DL_FUNC) &savvy_PostTargetHandle_from_feglm__impl, 8},
    {"savvy_PostTargetHandle_from_fenegbin__impl", (DL_FUNC) &savvy_PostTargetHandle_from_fenegbin__impl, 8},
    {"savvy_PostTargetHandle_from_feols__impl", (DL_FUNC) &savvy_PostTargetHandle_from_feols__impl, 8},
    {"savvy_PostTargetHandle_from_glm__impl", (DL_FUNC) &savvy_PostTargetHandle_from_glm__impl, 1},
    {"savvy_PostTargetHandle_from_iv__impl", (DL_FUNC) &savvy_PostTargetHandle_from_iv__impl, 1},
    {"savvy_PostTargetHandle_from_ols__impl", (DL_FUNC) &savvy_PostTargetHandle_from_ols__impl, 9},
    {"savvy_PostTargetHandle_from_post__impl", (DL_FUNC) &savvy_PostTargetHandle_from_post__impl, 1},
    {"savvy_PostTargetHandle_hypotheses__impl", (DL_FUNC) &savvy_PostTargetHandle_hypotheses__impl, 6},
    {"savvy_PostTargetHandle_predictions__impl", (DL_FUNC) &savvy_PostTargetHandle_predictions__impl, 13},
    {"savvy_PostTargetHandle_slopes__impl", (DL_FUNC) &savvy_PostTargetHandle_slopes__impl, 15},
    {"savvy_ProbabilisticPcaHandle_covariance__impl", (DL_FUNC) &savvy_ProbabilisticPcaHandle_covariance__impl, 1},
    {"savvy_ProbabilisticPcaHandle_details__impl", (DL_FUNC) &savvy_ProbabilisticPcaHandle_details__impl, 1},
    {"savvy_ProbabilisticPcaHandle_fit__impl", (DL_FUNC) &savvy_ProbabilisticPcaHandle_fit__impl, 2},
    {"savvy_ProbabilisticPcaHandle_transform__impl", (DL_FUNC) &savvy_ProbabilisticPcaHandle_transform__impl, 2},
    {"savvy_QdaHandle_details__impl", (DL_FUNC) &savvy_QdaHandle_details__impl, 1},
    {"savvy_QdaHandle_fit__impl", (DL_FUNC) &savvy_QdaHandle_fit__impl, 4},
    {"savvy_QdaHandle_predict__impl", (DL_FUNC) &savvy_QdaHandle_predict__impl, 2},
    {"savvy_QdaHandle_predict_proba__impl", (DL_FUNC) &savvy_QdaHandle_predict_proba__impl, 2},
    {"savvy_QuasiseparableGp1dHandle_details__impl", (DL_FUNC) &savvy_QuasiseparableGp1dHandle_details__impl, 1},
    {"savvy_QuasiseparableGp1dHandle_fit__impl", (DL_FUNC) &savvy_QuasiseparableGp1dHandle_fit__impl, 10},
    {"savvy_QuasiseparableGp1dHandle_kernel__impl", (DL_FUNC) &savvy_QuasiseparableGp1dHandle_kernel__impl, 1},
    {"savvy_QuasiseparableGp1dHandle_predict__impl", (DL_FUNC) &savvy_QuasiseparableGp1dHandle_predict__impl, 2},
    {"savvy_QuasiseparableGp1dHandle_summary__impl", (DL_FUNC) &savvy_QuasiseparableGp1dHandle_summary__impl, 1},
    {"savvy_RLearnerHandle_details__impl", (DL_FUNC) &savvy_RLearnerHandle_details__impl, 1},
    {"savvy_RLearnerHandle_effect__impl", (DL_FUNC) &savvy_RLearnerHandle_effect__impl, 2},
    {"savvy_RLearnerHandle_fit__impl", (DL_FUNC) &savvy_RLearnerHandle_fit__impl, 8},
    {"savvy_RScorerHandle_details__impl", (DL_FUNC) &savvy_RScorerHandle_details__impl, 1},
    {"savvy_RScorerHandle_paired_diff_se__impl", (DL_FUNC) &savvy_RScorerHandle_paired_diff_se__impl, 3},
    {"savvy_RScorerHandle_score__impl", (DL_FUNC) &savvy_RScorerHandle_score__impl, 9},
    {"savvy_RScorerHandle_softmax_weights__impl", (DL_FUNC) &savvy_RScorerHandle_softmax_weights__impl, 2},
    {"savvy_RScorerHandle_summary_text__impl", (DL_FUNC) &savvy_RScorerHandle_summary_text__impl, 1},
    {"savvy_RandomForestClfHandle_feature_importances__impl", (DL_FUNC) &savvy_RandomForestClfHandle_feature_importances__impl, 1},
    {"savvy_RandomForestClfHandle_fit__impl", (DL_FUNC) &savvy_RandomForestClfHandle_fit__impl, 11},
    {"savvy_RandomForestClfHandle_info__impl", (DL_FUNC) &savvy_RandomForestClfHandle_info__impl, 1},
    {"savvy_RandomForestClfHandle_oob_predictions__impl", (DL_FUNC) &savvy_RandomForestClfHandle_oob_predictions__impl, 1},
    {"savvy_RandomForestClfHandle_predict_proba__impl", (DL_FUNC) &savvy_RandomForestClfHandle_predict_proba__impl, 2},
    {"savvy_RandomForestRegHandle_feature_importances__impl", (DL_FUNC) &savvy_RandomForestRegHandle_feature_importances__impl, 1},
    {"savvy_RandomForestRegHandle_fit__impl", (DL_FUNC) &savvy_RandomForestRegHandle_fit__impl, 10},
    {"savvy_RandomForestRegHandle_info__impl", (DL_FUNC) &savvy_RandomForestRegHandle_info__impl, 1},
    {"savvy_RandomForestRegHandle_oob_predictions__impl", (DL_FUNC) &savvy_RandomForestRegHandle_oob_predictions__impl, 1},
    {"savvy_RandomForestRegHandle_predict__impl", (DL_FUNC) &savvy_RandomForestRegHandle_predict__impl, 2},
    {"savvy_RandomizedPcaHandle_details__impl", (DL_FUNC) &savvy_RandomizedPcaHandle_details__impl, 1},
    {"savvy_RandomizedPcaHandle_fit__impl", (DL_FUNC) &savvy_RandomizedPcaHandle_fit__impl, 5},
    {"savvy_RandomizedPcaHandle_inverse_transform__impl", (DL_FUNC) &savvy_RandomizedPcaHandle_inverse_transform__impl, 2},
    {"savvy_RandomizedPcaHandle_transform__impl", (DL_FUNC) &savvy_RandomizedPcaHandle_transform__impl, 2},
    {"savvy_RecurrentEventHandle_coef__impl", (DL_FUNC) &savvy_RecurrentEventHandle_coef__impl, 1},
    {"savvy_RecurrentEventHandle_confint__impl", (DL_FUNC) &savvy_RecurrentEventHandle_confint__impl, 2},
    {"savvy_RecurrentEventHandle_fit__impl", (DL_FUNC) &savvy_RecurrentEventHandle_fit__impl, 17},
    {"savvy_RecurrentEventHandle_info__impl", (DL_FUNC) &savvy_RecurrentEventHandle_info__impl, 1},
    {"savvy_RecurrentEventHandle_vcov_matrix__impl", (DL_FUNC) &savvy_RecurrentEventHandle_vcov_matrix__impl, 1},
    {"savvy_ReplicateDesignHandle_from_design__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_from_design__impl, 5},
    {"savvy_ReplicateDesignHandle_from_weights__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_from_weights__impl, 6},
    {"savvy_ReplicateDesignHandle_subset_domain__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_subset_domain__impl, 2},
    {"savvy_ReplicateDesignHandle_svy_glm__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_svy_glm__impl, 13},
    {"savvy_ReplicateDesignHandle_svy_mean__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_svy_mean__impl, 4},
    {"savvy_ReplicateDesignHandle_svy_ratio__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_svy_ratio__impl, 5},
    {"savvy_ReplicateDesignHandle_svy_total__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_svy_total__impl, 4},
    {"savvy_ReplicateDesignHandle_to_r__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_to_r__impl, 1},
    {"savvy_ReplicateDesignHandle_with_df__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_with_df__impl, 2},
    {"savvy_ReplicateDesignHandle_with_mse__impl", (DL_FUNC) &savvy_ReplicateDesignHandle_with_mse__impl, 2},
    {"savvy_RidgeLearnerHandle_coef__impl", (DL_FUNC) &savvy_RidgeLearnerHandle_coef__impl, 1},
    {"savvy_RidgeLearnerHandle_fit__impl", (DL_FUNC) &savvy_RidgeLearnerHandle_fit__impl, 7},
    {"savvy_RidgeLearnerHandle_info__impl", (DL_FUNC) &savvy_RidgeLearnerHandle_info__impl, 1},
    {"savvy_RidgeLearnerHandle_predict__impl", (DL_FUNC) &savvy_RidgeLearnerHandle_predict__impl, 2},
    {"savvy_RoystonParmarHandle_coef__impl", (DL_FUNC) &savvy_RoystonParmarHandle_coef__impl, 1},
    {"savvy_RoystonParmarHandle_coef_table__impl", (DL_FUNC) &savvy_RoystonParmarHandle_coef_table__impl, 2},
    {"savvy_RoystonParmarHandle_confint__impl", (DL_FUNC) &savvy_RoystonParmarHandle_confint__impl, 2},
    {"savvy_RoystonParmarHandle_diagnostics__impl", (DL_FUNC) &savvy_RoystonParmarHandle_diagnostics__impl, 1},
    {"savvy_RoystonParmarHandle_fit__impl", (DL_FUNC) &savvy_RoystonParmarHandle_fit__impl, 7},
    {"savvy_RoystonParmarHandle_predict_hazard__impl", (DL_FUNC) &savvy_RoystonParmarHandle_predict_hazard__impl, 3},
    {"savvy_RoystonParmarHandle_predict_survival__impl", (DL_FUNC) &savvy_RoystonParmarHandle_predict_survival__impl, 3},
    {"savvy_RoystonParmarHandle_summary_text__impl", (DL_FUNC) &savvy_RoystonParmarHandle_summary_text__impl, 1},
    {"savvy_RoystonParmarHandle_vcov_matrix__impl", (DL_FUNC) &savvy_RoystonParmarHandle_vcov_matrix__impl, 1},
    {"savvy_RsfHandle_fit__impl", (DL_FUNC) &savvy_RsfHandle_fit__impl, 16},
    {"savvy_RsfHandle_info__impl", (DL_FUNC) &savvy_RsfHandle_info__impl, 1},
    {"savvy_RsfHandle_permutation_vimp__impl", (DL_FUNC) &savvy_RsfHandle_permutation_vimp__impl, 4},
    {"savvy_RsfHandle_predict_chf__impl", (DL_FUNC) &savvy_RsfHandle_predict_chf__impl, 3},
    {"savvy_RsfHandle_predict_risk__impl", (DL_FUNC) &savvy_RsfHandle_predict_risk__impl, 2},
    {"savvy_RsfHandle_predict_survival__impl", (DL_FUNC) &savvy_RsfHandle_predict_survival__impl, 3},
    {"savvy_SLearnerHandle_ate__impl", (DL_FUNC) &savvy_SLearnerHandle_ate__impl, 1},
    {"savvy_SLearnerHandle_effect__impl", (DL_FUNC) &savvy_SLearnerHandle_effect__impl, 2},
    {"savvy_SLearnerHandle_fit__impl", (DL_FUNC) &savvy_SLearnerHandle_fit__impl, 5},
    {"savvy_SharedFrailtyHandle_coef__impl", (DL_FUNC) &savvy_SharedFrailtyHandle_coef__impl, 1},
    {"savvy_SharedFrailtyHandle_confint__impl", (DL_FUNC) &savvy_SharedFrailtyHandle_confint__impl, 2},
    {"savvy_SharedFrailtyHandle_fit__impl", (DL_FUNC) &savvy_SharedFrailtyHandle_fit__impl, 12},
    {"savvy_SharedFrailtyHandle_info__impl", (DL_FUNC) &savvy_SharedFrailtyHandle_info__impl, 1},
    {"savvy_SharedFrailtyHandle_vcov_matrix__impl", (DL_FUNC) &savvy_SharedFrailtyHandle_vcov_matrix__impl, 1},
    {"savvy_SmcAbcHandle_details__impl", (DL_FUNC) &savvy_SmcAbcHandle_details__impl, 1},
    {"savvy_SmcAbcHandle_idata__impl", (DL_FUNC) &savvy_SmcAbcHandle_idata__impl, 1},
    {"savvy_SmcAbcHandle_sample__impl", (DL_FUNC) &savvy_SmcAbcHandle_sample__impl, 21},
    {"savvy_SobolSequenceHandle_dim__impl", (DL_FUNC) &savvy_SobolSequenceHandle_dim__impl, 1},
    {"savvy_SobolSequenceHandle_fast_forward__impl", (DL_FUNC) &savvy_SobolSequenceHandle_fast_forward__impl, 2},
    {"savvy_SobolSequenceHandle_generate__impl", (DL_FUNC) &savvy_SobolSequenceHandle_generate__impl, 2},
    {"savvy_SobolSequenceHandle_generate_pow2__impl", (DL_FUNC) &savvy_SobolSequenceHandle_generate_pow2__impl, 2},
    {"savvy_SobolSequenceHandle_index__impl", (DL_FUNC) &savvy_SobolSequenceHandle_index__impl, 1},
    {"savvy_SobolSequenceHandle_new__impl", (DL_FUNC) &savvy_SobolSequenceHandle_new__impl, 3},
    {"savvy_SobolSequenceHandle_next_point__impl", (DL_FUNC) &savvy_SobolSequenceHandle_next_point__impl, 1},
    {"savvy_SobolSequenceHandle_reset__impl", (DL_FUNC) &savvy_SobolSequenceHandle_reset__impl, 1},
    {"savvy_SofrHandle_fit__impl", (DL_FUNC) &savvy_SofrHandle_fit__impl, 11},
    {"savvy_SofrHandle_predict__impl", (DL_FUNC) &savvy_SofrHandle_predict__impl, 4},
    {"savvy_SofrHandle_to_list__impl", (DL_FUNC) &savvy_SofrHandle_to_list__impl, 1},
    {"savvy_SparseGpHandle_details__impl", (DL_FUNC) &savvy_SparseGpHandle_details__impl, 1},
    {"savvy_SparseGpHandle_fit__impl", (DL_FUNC) &savvy_SparseGpHandle_fit__impl, 16},
    {"savvy_SparseGpHandle_kernel__impl", (DL_FUNC) &savvy_SparseGpHandle_kernel__impl, 1},
    {"savvy_SparseGpHandle_predict__impl", (DL_FUNC) &savvy_SparseGpHandle_predict__impl, 2},
    {"savvy_SparseGpHandle_predict_cov__impl", (DL_FUNC) &savvy_SparseGpHandle_predict_cov__impl, 2},
    {"savvy_SparseGpHandle_summary__impl", (DL_FUNC) &savvy_SparseGpHandle_summary__impl, 1},
    {"savvy_SparseGroupLassoHandle_fit__impl", (DL_FUNC) &savvy_SparseGroupLassoHandle_fit__impl, 10},
    {"savvy_SparseGroupLassoHandle_fit_cv__impl", (DL_FUNC) &savvy_SparseGroupLassoHandle_fit_cv__impl, 12},
    {"savvy_SparseGroupLassoHandle_fit_path__impl", (DL_FUNC) &savvy_SparseGroupLassoHandle_fit_path__impl, 11},
    {"savvy_SparseGroupLassoHandle_predict__impl", (DL_FUNC) &savvy_SparseGroupLassoHandle_predict__impl, 5},
    {"savvy_SparseGroupLassoHandle_to_list__impl", (DL_FUNC) &savvy_SparseGroupLassoHandle_to_list__impl, 1},
    {"savvy_SparseLinearDmlHandle_coef__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_coef__impl, 1},
    {"savvy_SparseLinearDmlHandle_coef_table__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_coef_table__impl, 2},
    {"savvy_SparseLinearDmlHandle_confint__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_confint__impl, 2},
    {"savvy_SparseLinearDmlHandle_diagnostics__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_diagnostics__impl, 1},
    {"savvy_SparseLinearDmlHandle_fit__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_fit__impl, 13},
    {"savvy_SparseLinearDmlHandle_lasso_coef__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_lasso_coef__impl, 1},
    {"savvy_SparseLinearDmlHandle_predict_effect__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_predict_effect__impl, 4},
    {"savvy_SparseLinearDmlHandle_summary_text__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_summary_text__impl, 1},
    {"savvy_SparseLinearDmlHandle_vcov_matrix__impl", (DL_FUNC) &savvy_SparseLinearDmlHandle_vcov_matrix__impl, 1},
    {"savvy_SparsePcaHandle_details__impl", (DL_FUNC) &savvy_SparsePcaHandle_details__impl, 1},
    {"savvy_SparsePcaHandle_fit__impl", (DL_FUNC) &savvy_SparsePcaHandle_fit__impl, 5},
    {"savvy_SparsePcaHandle_transform__impl", (DL_FUNC) &savvy_SparsePcaHandle_transform__impl, 2},
    {"savvy_SpatialEmpiricalVariogramHandle_compute__impl", (DL_FUNC) &savvy_SpatialEmpiricalVariogramHandle_compute__impl, 5},
    {"savvy_SpatialEmpiricalVariogramHandle_to_r__impl", (DL_FUNC) &savvy_SpatialEmpiricalVariogramHandle_to_r__impl, 1},
    {"savvy_SpatialFemSpdeHandle_from_range_and_sigma__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_from_range_and_sigma__impl, 3},
    {"savvy_SpatialFemSpdeHandle_log_det__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_log_det__impl, 1},
    {"savvy_SpatialFemSpdeHandle_new__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_new__impl, 3},
    {"savvy_SpatialFemSpdeHandle_posterior__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_posterior__impl, 4},
    {"savvy_SpatialFemSpdeHandle_precision_lower_csc__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_precision_lower_csc__impl, 1},
    {"savvy_SpatialFemSpdeHandle_prior_variances__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_prior_variances__impl, 1},
    {"savvy_SpatialFemSpdeHandle_to_r__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_to_r__impl, 1},
    {"savvy_SpatialFemSpdeHandle_with_params__impl", (DL_FUNC) &savvy_SpatialFemSpdeHandle_with_params__impl, 3},
    {"savvy_SpatialGmHandle_fit__impl", (DL_FUNC) &savvy_SpatialGmHandle_fit__impl, 8},
    {"savvy_SpatialGmHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialGmHandle_fit_formula__impl, 8},
    {"savvy_SpatialGmHandle_predict__impl", (DL_FUNC) &savvy_SpatialGmHandle_predict__impl, 2},
    {"savvy_SpatialGmHandle_predict_with_weights__impl", (DL_FUNC) &savvy_SpatialGmHandle_predict_with_weights__impl, 3},
    {"savvy_SpatialGmHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SpatialGmHandle_to_estimate_vec__impl, 2},
    {"savvy_SpatialGmHandle_to_r__impl", (DL_FUNC) &savvy_SpatialGmHandle_to_r__impl, 1},
    {"savvy_SpatialGwrHandle_fit__impl", (DL_FUNC) &savvy_SpatialGwrHandle_fit__impl, 12},
    {"savvy_SpatialGwrHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialGwrHandle_fit_formula__impl, 12},
    {"savvy_SpatialGwrHandle_predict__impl", (DL_FUNC) &savvy_SpatialGwrHandle_predict__impl, 3},
    {"savvy_SpatialGwrHandle_to_r__impl", (DL_FUNC) &savvy_SpatialGwrHandle_to_r__impl, 1},
    {"savvy_SpatialMesh2dHandle_barycentric_locate__impl", (DL_FUNC) &savvy_SpatialMesh2dHandle_barycentric_locate__impl, 2},
    {"savvy_SpatialMesh2dHandle_from_regular_grid__impl", (DL_FUNC) &savvy_SpatialMesh2dHandle_from_regular_grid__impl, 4},
    {"savvy_SpatialMesh2dHandle_new__impl", (DL_FUNC) &savvy_SpatialMesh2dHandle_new__impl, 2},
    {"savvy_SpatialMesh2dHandle_observation_matrix__impl", (DL_FUNC) &savvy_SpatialMesh2dHandle_observation_matrix__impl, 2},
    {"savvy_SpatialMesh2dHandle_to_r__impl", (DL_FUNC) &savvy_SpatialMesh2dHandle_to_r__impl, 1},
    {"savvy_SpatialMgwrHandle_fit__impl", (DL_FUNC) &savvy_SpatialMgwrHandle_fit__impl, 13},
    {"savvy_SpatialMgwrHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialMgwrHandle_fit_formula__impl, 13},
    {"savvy_SpatialMgwrHandle_to_r__impl", (DL_FUNC) &savvy_SpatialMgwrHandle_to_r__impl, 1},
    {"savvy_SpatialOrdinaryKrigingHandle_fit__impl", (DL_FUNC) &savvy_SpatialOrdinaryKrigingHandle_fit__impl, 3},
    {"savvy_SpatialOrdinaryKrigingHandle_loo_cv__impl", (DL_FUNC) &savvy_SpatialOrdinaryKrigingHandle_loo_cv__impl, 1},
    {"savvy_SpatialOrdinaryKrigingHandle_predict__impl", (DL_FUNC) &savvy_SpatialOrdinaryKrigingHandle_predict__impl, 2},
    {"savvy_SpatialOrdinaryKrigingHandle_to_r__impl", (DL_FUNC) &savvy_SpatialOrdinaryKrigingHandle_to_r__impl, 1},
    {"savvy_SpatialSarHandle_fit__impl", (DL_FUNC) &savvy_SpatialSarHandle_fit__impl, 12},
    {"savvy_SpatialSarHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialSarHandle_fit_formula__impl, 12},
    {"savvy_SpatialSarHandle_impacts__impl", (DL_FUNC) &savvy_SpatialSarHandle_impacts__impl, 5},
    {"savvy_SpatialSarHandle_predict__impl", (DL_FUNC) &savvy_SpatialSarHandle_predict__impl, 3},
    {"savvy_SpatialSarHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SpatialSarHandle_to_estimate_vec__impl, 2},
    {"savvy_SpatialSarHandle_to_r__impl", (DL_FUNC) &savvy_SpatialSarHandle_to_r__impl, 1},
    {"savvy_SpatialSararHandle_fit__impl", (DL_FUNC) &savvy_SpatialSararHandle_fit__impl, 12},
    {"savvy_SpatialSararHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialSararHandle_fit_formula__impl, 12},
    {"savvy_SpatialSararHandle_fit_formula_with_w_err__impl", (DL_FUNC) &savvy_SpatialSararHandle_fit_formula_with_w_err__impl, 13},
    {"savvy_SpatialSararHandle_fit_with_w_err__impl", (DL_FUNC) &savvy_SpatialSararHandle_fit_with_w_err__impl, 13},
    {"savvy_SpatialSararHandle_impacts__impl", (DL_FUNC) &savvy_SpatialSararHandle_impacts__impl, 5},
    {"savvy_SpatialSararHandle_predict__impl", (DL_FUNC) &savvy_SpatialSararHandle_predict__impl, 3},
    {"savvy_SpatialSararHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SpatialSararHandle_to_estimate_vec__impl, 2},
    {"savvy_SpatialSararHandle_to_r__impl", (DL_FUNC) &savvy_SpatialSararHandle_to_r__impl, 1},
    {"savvy_SpatialSdmHandle_fit__impl", (DL_FUNC) &savvy_SpatialSdmHandle_fit__impl, 12},
    {"savvy_SpatialSdmHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialSdmHandle_fit_formula__impl, 12},
    {"savvy_SpatialSdmHandle_impacts__impl", (DL_FUNC) &savvy_SpatialSdmHandle_impacts__impl, 5},
    {"savvy_SpatialSdmHandle_predict__impl", (DL_FUNC) &savvy_SpatialSdmHandle_predict__impl, 3},
    {"savvy_SpatialSdmHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SpatialSdmHandle_to_estimate_vec__impl, 2},
    {"savvy_SpatialSdmHandle_to_r__impl", (DL_FUNC) &savvy_SpatialSdmHandle_to_r__impl, 1},
    {"savvy_SpatialSemHandle_fit__impl", (DL_FUNC) &savvy_SpatialSemHandle_fit__impl, 12},
    {"savvy_SpatialSemHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialSemHandle_fit_formula__impl, 12},
    {"savvy_SpatialSemHandle_predict__impl", (DL_FUNC) &savvy_SpatialSemHandle_predict__impl, 2},
    {"savvy_SpatialSemHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SpatialSemHandle_to_estimate_vec__impl, 2},
    {"savvy_SpatialSemHandle_to_r__impl", (DL_FUNC) &savvy_SpatialSemHandle_to_r__impl, 1},
    {"savvy_SpatialSlxHandle_fit__impl", (DL_FUNC) &savvy_SpatialSlxHandle_fit__impl, 5},
    {"savvy_SpatialSlxHandle_fit_formula__impl", (DL_FUNC) &savvy_SpatialSlxHandle_fit_formula__impl, 5},
    {"savvy_SpatialSlxHandle_predict__impl", (DL_FUNC) &savvy_SpatialSlxHandle_predict__impl, 3},
    {"savvy_SpatialSlxHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SpatialSlxHandle_to_estimate_vec__impl, 2},
    {"savvy_SpatialSlxHandle_to_r__impl", (DL_FUNC) &savvy_SpatialSlxHandle_to_r__impl, 1},
    {"savvy_SpatialSpdePosteriorHandle_predict__impl", (DL_FUNC) &savvy_SpatialSpdePosteriorHandle_predict__impl, 2},
    {"savvy_SpatialSpdePosteriorHandle_to_r__impl", (DL_FUNC) &savvy_SpatialSpdePosteriorHandle_to_r__impl, 1},
    {"savvy_SpatialUniversalKrigingHandle_fit__impl", (DL_FUNC) &savvy_SpatialUniversalKrigingHandle_fit__impl, 4},
    {"savvy_SpatialUniversalKrigingHandle_fit_polynomial__impl", (DL_FUNC) &savvy_SpatialUniversalKrigingHandle_fit_polynomial__impl, 4},
    {"savvy_SpatialUniversalKrigingHandle_loo_cv__impl", (DL_FUNC) &savvy_SpatialUniversalKrigingHandle_loo_cv__impl, 1},
    {"savvy_SpatialUniversalKrigingHandle_predict__impl", (DL_FUNC) &savvy_SpatialUniversalKrigingHandle_predict__impl, 3},
    {"savvy_SpatialUniversalKrigingHandle_to_r__impl", (DL_FUNC) &savvy_SpatialUniversalKrigingHandle_to_r__impl, 1},
    {"savvy_SpatialVariogramFitHandle_correlation__impl", (DL_FUNC) &savvy_SpatialVariogramFitHandle_correlation__impl, 2},
    {"savvy_SpatialVariogramFitHandle_covariance__impl", (DL_FUNC) &savvy_SpatialVariogramFitHandle_covariance__impl, 2},
    {"savvy_SpatialVariogramFitHandle_fit__impl", (DL_FUNC) &savvy_SpatialVariogramFitHandle_fit__impl, 3},
    {"savvy_SpatialVariogramFitHandle_new__impl", (DL_FUNC) &savvy_SpatialVariogramFitHandle_new__impl, 5},
    {"savvy_SpatialVariogramFitHandle_semivariance__impl", (DL_FUNC) &savvy_SpatialVariogramFitHandle_semivariance__impl, 2},
    {"savvy_SpatialVariogramFitHandle_to_r__impl", (DL_FUNC) &savvy_SpatialVariogramFitHandle_to_r__impl, 1},
    {"savvy_SpatialWeightsHandle_from_csr__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_from_csr__impl, 6},
    {"savvy_SpatialWeightsHandle_from_distance_band__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_from_distance_band__impl, 5},
    {"savvy_SpatialWeightsHandle_from_grid__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_from_grid__impl, 4},
    {"savvy_SpatialWeightsHandle_from_idw__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_from_idw__impl, 6},
    {"savvy_SpatialWeightsHandle_from_knn__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_from_knn__impl, 5},
    {"savvy_SpatialWeightsHandle_from_polygons__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_from_polygons__impl, 5},
    {"savvy_SpatialWeightsHandle_lag__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_lag__impl, 2},
    {"savvy_SpatialWeightsHandle_lag_mat__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_lag_mat__impl, 2},
    {"savvy_SpatialWeightsHandle_lag_transpose__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_lag_transpose__impl, 2},
    {"savvy_SpatialWeightsHandle_standardize__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_standardize__impl, 3},
    {"savvy_SpatialWeightsHandle_to_dense__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_to_dense__impl, 1},
    {"savvy_SpatialWeightsHandle_to_r__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_to_r__impl, 1},
    {"savvy_SpatialWeightsHandle_with_self_weights__impl", (DL_FUNC) &savvy_SpatialWeightsHandle_with_self_weights__impl, 3},
    {"savvy_SplineGamClfHandle_fit__impl", (DL_FUNC) &savvy_SplineGamClfHandle_fit__impl, 10},
    {"savvy_SplineGamClfHandle_info__impl", (DL_FUNC) &savvy_SplineGamClfHandle_info__impl, 1},
    {"savvy_SplineGamClfHandle_predict_proba__impl", (DL_FUNC) &savvy_SplineGamClfHandle_predict_proba__impl, 2},
    {"savvy_SplineGamRegHandle_fit__impl", (DL_FUNC) &savvy_SplineGamRegHandle_fit__impl, 9},
    {"savvy_SplineGamRegHandle_info__impl", (DL_FUNC) &savvy_SplineGamRegHandle_info__impl, 1},
    {"savvy_SplineGamRegHandle_predict__impl", (DL_FUNC) &savvy_SplineGamRegHandle_predict__impl, 2},
    {"savvy_StructuralCausalModelHandle_counterfactual__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_counterfactual__impl, 5},
    {"savvy_StructuralCausalModelHandle_fit__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_fit__impl, 3},
    {"savvy_StructuralCausalModelHandle_from_graph__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_from_graph__impl, 1},
    {"savvy_StructuralCausalModelHandle_intervene__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_intervene__impl, 5},
    {"savvy_StructuralCausalModelHandle_is_fitted__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_is_fitted__impl, 1},
    {"savvy_StructuralCausalModelHandle_nodes_topological__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_nodes_topological__impl, 1},
    {"savvy_StructuralCausalModelHandle_sample__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_sample__impl, 3},
    {"savvy_StructuralCausalModelHandle_set_mechanism__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_set_mechanism__impl, 8},
    {"savvy_StructuralCausalModelHandle_summary_text__impl", (DL_FUNC) &savvy_StructuralCausalModelHandle_summary_text__impl, 1},
    {"savvy_StudentTCopulaHandle_details__impl", (DL_FUNC) &savvy_StudentTCopulaHandle_details__impl, 1},
    {"savvy_StudentTCopulaHandle_fit__impl", (DL_FUNC) &savvy_StudentTCopulaHandle_fit__impl, 1},
    {"savvy_StudentTCopulaHandle_log_pdf__impl", (DL_FUNC) &savvy_StudentTCopulaHandle_log_pdf__impl, 2},
    {"savvy_StudentTCopulaHandle_new_copula__impl", (DL_FUNC) &savvy_StudentTCopulaHandle_new_copula__impl, 2},
    {"savvy_StudentTCopulaHandle_sample__impl", (DL_FUNC) &savvy_StudentTCopulaHandle_sample__impl, 3},
    {"savvy_StudentTCopulaHandle_total_log_likelihood__impl", (DL_FUNC) &savvy_StudentTCopulaHandle_total_log_likelihood__impl, 2},
    {"savvy_SurveyCoxPhHandle_predict_linear__impl", (DL_FUNC) &savvy_SurveyCoxPhHandle_predict_linear__impl, 2},
    {"savvy_SurveyCoxPhHandle_predict_risk__impl", (DL_FUNC) &savvy_SurveyCoxPhHandle_predict_risk__impl, 2},
    {"savvy_SurveyCoxPhHandle_to_estimate__impl", (DL_FUNC) &savvy_SurveyCoxPhHandle_to_estimate__impl, 3},
    {"savvy_SurveyCoxPhHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SurveyCoxPhHandle_to_estimate_vec__impl, 2},
    {"savvy_SurveyCoxPhHandle_to_r__impl", (DL_FUNC) &savvy_SurveyCoxPhHandle_to_r__impl, 1},
    {"savvy_SurveyDesignHandle_infer_linearized__impl", (DL_FUNC) &savvy_SurveyDesignHandle_infer_linearized__impl, 5},
    {"savvy_SurveyDesignHandle_new__impl", (DL_FUNC) &savvy_SurveyDesignHandle_new__impl, 9},
    {"savvy_SurveyDesignHandle_srs__impl", (DL_FUNC) &savvy_SurveyDesignHandle_srs__impl, 2},
    {"savvy_SurveyDesignHandle_subset_domain__impl", (DL_FUNC) &savvy_SurveyDesignHandle_subset_domain__impl, 2},
    {"savvy_SurveyDesignHandle_taylor_vcov__impl", (DL_FUNC) &savvy_SurveyDesignHandle_taylor_vcov__impl, 2},
    {"savvy_SurveyDesignHandle_to_r__impl", (DL_FUNC) &savvy_SurveyDesignHandle_to_r__impl, 1},
    {"savvy_SurveyDesignHandle_to_replicate__impl", (DL_FUNC) &savvy_SurveyDesignHandle_to_replicate__impl, 5},
    {"savvy_SurveyDesignHandle_with_lonely_psu__impl", (DL_FUNC) &savvy_SurveyDesignHandle_with_lonely_psu__impl, 2},
    {"savvy_SurveyEstimateHandle_to_estimate__impl", (DL_FUNC) &savvy_SurveyEstimateHandle_to_estimate__impl, 3},
    {"savvy_SurveyEstimateHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SurveyEstimateHandle_to_estimate_vec__impl, 2},
    {"savvy_SurveyEstimateHandle_to_r__impl", (DL_FUNC) &savvy_SurveyEstimateHandle_to_r__impl, 1},
    {"savvy_SurveyGlmHandle_predict_linear__impl", (DL_FUNC) &savvy_SurveyGlmHandle_predict_linear__impl, 3},
    {"savvy_SurveyGlmHandle_predict_mean__impl", (DL_FUNC) &savvy_SurveyGlmHandle_predict_mean__impl, 3},
    {"savvy_SurveyGlmHandle_rao_scott_test__impl", (DL_FUNC) &savvy_SurveyGlmHandle_rao_scott_test__impl, 6},
    {"savvy_SurveyGlmHandle_to_estimate__impl", (DL_FUNC) &savvy_SurveyGlmHandle_to_estimate__impl, 3},
    {"savvy_SurveyGlmHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SurveyGlmHandle_to_estimate_vec__impl, 2},
    {"savvy_SurveyGlmHandle_to_r__impl", (DL_FUNC) &savvy_SurveyGlmHandle_to_r__impl, 1},
    {"savvy_SurveyLinearizedHandle_linear_contrast__impl", (DL_FUNC) &savvy_SurveyLinearizedHandle_linear_contrast__impl, 5},
    {"savvy_SurveyLinearizedHandle_to_estimate__impl", (DL_FUNC) &savvy_SurveyLinearizedHandle_to_estimate__impl, 3},
    {"savvy_SurveyLinearizedHandle_to_estimate_vec__impl", (DL_FUNC) &savvy_SurveyLinearizedHandle_to_estimate_vec__impl, 2},
    {"savvy_SurveyLinearizedHandle_to_r__impl", (DL_FUNC) &savvy_SurveyLinearizedHandle_to_r__impl, 1},
    {"savvy_TLearnerHandle_ate__impl", (DL_FUNC) &savvy_TLearnerHandle_ate__impl, 1},
    {"savvy_TLearnerHandle_effect__impl", (DL_FUNC) &savvy_TLearnerHandle_effect__impl, 2},
    {"savvy_TLearnerHandle_fit__impl", (DL_FUNC) &savvy_TLearnerHandle_fit__impl, 6},
    {"savvy_TbatsHandle_fit__impl", (DL_FUNC) &savvy_TbatsHandle_fit__impl, 9},
    {"savvy_TbatsHandle_forecast__impl", (DL_FUNC) &savvy_TbatsHandle_forecast__impl, 3},
    {"savvy_TbatsHandle_to_list__impl", (DL_FUNC) &savvy_TbatsHandle_to_list__impl, 1},
    {"savvy_TreeShapExplainerHandle_from_gbdt_clf__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_from_gbdt_clf__impl, 3},
    {"savvy_TreeShapExplainerHandle_from_gbdt_reg__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_from_gbdt_reg__impl, 3},
    {"savvy_TreeShapExplainerHandle_from_gbdt_survival__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_from_gbdt_survival__impl, 3},
    {"savvy_TreeShapExplainerHandle_from_rf_clf__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_from_rf_clf__impl, 2},
    {"savvy_TreeShapExplainerHandle_from_rf_reg__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_from_rf_reg__impl, 2},
    {"savvy_TreeShapExplainerHandle_info__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_info__impl, 1},
    {"savvy_TreeShapExplainerHandle_shap_interaction_values__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_shap_interaction_values__impl, 2},
    {"savvy_TreeShapExplainerHandle_shap_values__impl", (DL_FUNC) &savvy_TreeShapExplainerHandle_shap_values__impl, 2},
    {"savvy_TurnbullHandle_fit__impl", (DL_FUNC) &savvy_TurnbullHandle_fit__impl, 8},
    {"savvy_TurnbullHandle_survival_at__impl", (DL_FUNC) &savvy_TurnbullHandle_survival_at__impl, 2},
    {"savvy_TurnbullHandle_survival_bounds_at__impl", (DL_FUNC) &savvy_TurnbullHandle_survival_bounds_at__impl, 2},
    {"savvy_TurnbullHandle_table__impl", (DL_FUNC) &savvy_TurnbullHandle_table__impl, 1},
    {"savvy_VineCopulaHandle_details__impl", (DL_FUNC) &savvy_VineCopulaHandle_details__impl, 1},
    {"savvy_VineCopulaHandle_fit__impl", (DL_FUNC) &savvy_VineCopulaHandle_fit__impl, 4},
    {"savvy_VineCopulaHandle_log_pdf__impl", (DL_FUNC) &savvy_VineCopulaHandle_log_pdf__impl, 2},
    {"savvy_VineCopulaHandle_sample__impl", (DL_FUNC) &savvy_VineCopulaHandle_sample__impl, 3},
    {"savvy_VineCopulaHandle_total_log_likelihood__impl", (DL_FUNC) &savvy_VineCopulaHandle_total_log_likelihood__impl, 2},
    {"savvy_XLearnerHandle_ate__impl", (DL_FUNC) &savvy_XLearnerHandle_ate__impl, 1},
    {"savvy_XLearnerHandle_effect__impl", (DL_FUNC) &savvy_XLearnerHandle_effect__impl, 2},
    {"savvy_XLearnerHandle_fit__impl", (DL_FUNC) &savvy_XLearnerHandle_fit__impl, 9},
    {NULL, NULL, 0}
};

void R_init_statoxide(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);

    // Functions for initialization, if any.

}
