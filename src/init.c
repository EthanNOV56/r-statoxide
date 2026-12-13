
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

SEXP savvy_rs_formula_materialize__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__missing) {
    SEXP res = savvy_rs_formula_materialize__ffi(c_arg__formula, c_arg__data, c_arg__missing);
    return handle_result(res);
}

SEXP savvy_rs_linalg_cholesky_solve__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_linalg_cholesky_solve__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_linalg_col_piv_qr_ls__impl(SEXP c_arg__x, SEXP c_arg__y) {
    SEXP res = savvy_rs_linalg_col_piv_qr_ls__ffi(c_arg__x, c_arg__y);
    return handle_result(res);
}

SEXP savvy_rs_linalg_svd__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_linalg_svd__ffi(c_arg__x);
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

SEXP savvy_rs_special_beta__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_special_beta__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_special_betainc__impl(SEXP c_arg__a, SEXP c_arg__b, SEXP c_arg__x) {
    SEXP res = savvy_rs_special_betainc__ffi(c_arg__a, c_arg__b, c_arg__x);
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

SEXP savvy_rs_special_erfinv__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_erfinv__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_expit__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_expit__ffi(c_arg__x);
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

SEXP savvy_rs_special_lbeta__impl(SEXP c_arg__a, SEXP c_arg__b) {
    SEXP res = savvy_rs_special_lbeta__ffi(c_arg__a, c_arg__b);
    return handle_result(res);
}

SEXP savvy_rs_special_lgamma__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_lgamma__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_log_ndtr__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_log_ndtr__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_special_logit__impl(SEXP c_arg__p) {
    SEXP res = savvy_rs_special_logit__ffi(c_arg__p);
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

SEXP savvy_rs_special_trigamma__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_special_trigamma__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_describe__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_describe__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_ks_test_two_sample__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_ks_test_two_sample__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_pearson_corr__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_pearson_corr__ffi(c_arg__x, c_arg__y, c_arg__alternative);
    return handle_result(res);
}

SEXP savvy_rs_stats_shapiro_wilk__impl(SEXP c_arg__x) {
    SEXP res = savvy_rs_stats_shapiro_wilk__ffi(c_arg__x);
    return handle_result(res);
}

SEXP savvy_rs_stats_spearman_corr__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__alternative) {
    SEXP res = savvy_rs_stats_spearman_corr__ffi(c_arg__x, c_arg__y, c_arg__alternative);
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

SEXP savvy_rs_tsa_acf__impl(SEXP c_arg__x, SEXP c_arg__nlags, SEXP c_arg__adjusted) {
    SEXP res = savvy_rs_tsa_acf__ffi(c_arg__x, c_arg__nlags, c_arg__adjusted);
    return handle_result(res);
}

SEXP savvy_rs_tsa_adf_test__impl(SEXP c_arg__x, SEXP c_arg__trend, SEXP c_arg__lag_rule, SEXP c_arg__max_lags, SEXP c_arg__fixed_lags) {
    SEXP res = savvy_rs_tsa_adf_test__ffi(c_arg__x, c_arg__trend, c_arg__lag_rule, c_arg__max_lags, c_arg__fixed_lags);
    return handle_result(res);
}

SEXP savvy_rs_tsa_pacf__impl(SEXP c_arg__x, SEXP c_arg__nlags) {
    SEXP res = savvy_rs_tsa_pacf__ffi(c_arg__x, c_arg__nlags);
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

SEXP savvy_ArimaHandle_fit__impl(SEXP c_arg__y, SEXP c_arg__p, SEXP c_arg__d, SEXP c_arg__q, SEXP c_arg__sp, SEXP c_arg__sd, SEXP c_arg__sq, SEXP c_arg__period, SEXP c_arg__enforce_stationarity, SEXP c_arg__include_constant) {
    SEXP res = savvy_ArimaHandle_fit__ffi(c_arg__y, c_arg__p, c_arg__d, c_arg__q, c_arg__sp, c_arg__sd, c_arg__sq, c_arg__period, c_arg__enforce_stationarity, c_arg__include_constant);
    return handle_result(res);
}

SEXP savvy_ArimaHandle_forecast__impl(SEXP self__, SEXP c_arg__steps, SEXP c_arg__level) {
    SEXP res = savvy_ArimaHandle_forecast__ffi(self__, c_arg__steps, c_arg__level);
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

SEXP savvy_FeolsHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_coef_table__impl(SEXP self__, SEXP c_arg__level) {
    SEXP res = savvy_FeolsHandle_coef_table__ffi(self__, c_arg__level);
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

SEXP savvy_FeolsHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_FeolsHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__drop_singletons, SEXP c_arg__missing, SEXP c_arg__cluster, SEXP c_arg__lags) {
    SEXP res = savvy_FeolsHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__vcov, c_arg__drop_singletons, c_arg__missing, c_arg__cluster, c_arg__lags);
    return handle_result(res);
}

SEXP savvy_FeolsHandle_fit_matrix__impl(SEXP c_arg__y, SEXP c_arg__x, SEXP c_arg__fe_groups, SEXP c_arg__vcov, SEXP c_arg__drop_singletons, SEXP c_arg__col_names, SEXP c_arg__cluster, SEXP c_arg__lags) {
    SEXP res = savvy_FeolsHandle_fit_matrix__ffi(c_arg__y, c_arg__x, c_arg__fe_groups, c_arg__vcov, c_arg__drop_singletons, c_arg__col_names, c_arg__cluster, c_arg__lags);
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

SEXP savvy_GlmHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__link) {
    SEXP res = savvy_GlmHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__family, c_arg__vcov, c_arg__missing, c_arg__link);
    return handle_result(res);
}

SEXP savvy_GlmHandle_fit_matrix__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__family, SEXP c_arg__vcov, SEXP c_arg__col_names, SEXP c_arg__link) {
    SEXP res = savvy_GlmHandle_fit_matrix__ffi(c_arg__x, c_arg__y, c_arg__family, c_arg__vcov, c_arg__col_names, c_arg__link);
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

SEXP savvy_OlsHandle_coef__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_coef__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_coef_table__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster) {
    SEXP res = savvy_OlsHandle_coef_table__ffi(self__, c_arg__level, c_arg__vcov_type, c_arg__lags, c_arg__cluster);
    return handle_result(res);
}

SEXP savvy_OlsHandle_col_names__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_col_names__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_confint__impl(SEXP self__, SEXP c_arg__level, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster) {
    SEXP res = savvy_OlsHandle_confint__ffi(self__, c_arg__level, c_arg__vcov_type, c_arg__lags, c_arg__cluster);
    return handle_result(res);
}

SEXP savvy_OlsHandle_diagnostics__impl(SEXP self__) {
    SEXP res = savvy_OlsHandle_diagnostics__ffi(self__);
    return handle_result(res);
}

SEXP savvy_OlsHandle_fit_formula__impl(SEXP c_arg__formula, SEXP c_arg__data, SEXP c_arg__vcov, SEXP c_arg__missing, SEXP c_arg__lags, SEXP c_arg__cluster) {
    SEXP res = savvy_OlsHandle_fit_formula__ffi(c_arg__formula, c_arg__data, c_arg__vcov, c_arg__missing, c_arg__lags, c_arg__cluster);
    return handle_result(res);
}

SEXP savvy_OlsHandle_fit_matrix__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__vcov, SEXP c_arg__col_names, SEXP c_arg__lags, SEXP c_arg__cluster) {
    SEXP res = savvy_OlsHandle_fit_matrix__ffi(c_arg__x, c_arg__y, c_arg__vcov, c_arg__col_names, c_arg__lags, c_arg__cluster);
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

SEXP savvy_OlsHandle_summary_text__impl(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster) {
    SEXP res = savvy_OlsHandle_summary_text__ffi(self__, c_arg__vcov_type, c_arg__lags, c_arg__cluster);
    return handle_result(res);
}

SEXP savvy_OlsHandle_vcov_matrix__impl(SEXP self__, SEXP c_arg__vcov_type, SEXP c_arg__lags, SEXP c_arg__cluster) {
    SEXP res = savvy_OlsHandle_vcov_matrix__ffi(self__, c_arg__vcov_type, c_arg__lags, c_arg__cluster);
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

SEXP savvy_PenalizedHandle_fit_lasso__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__alpha, SEXP c_arg__fit_intercept, SEXP c_arg__col_names) {
    SEXP res = savvy_PenalizedHandle_fit_lasso__ffi(c_arg__x, c_arg__y, c_arg__lambda, c_arg__alpha, c_arg__fit_intercept, c_arg__col_names);
    return handle_result(res);
}

SEXP savvy_PenalizedHandle_fit_ridge__impl(SEXP c_arg__x, SEXP c_arg__y, SEXP c_arg__lambda, SEXP c_arg__fit_intercept, SEXP c_arg__col_names) {
    SEXP res = savvy_PenalizedHandle_fit_ridge__ffi(c_arg__x, c_arg__y, c_arg__lambda, c_arg__fit_intercept, c_arg__col_names);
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


static const R_CallMethodDef CallEntries[] = {
    {"savvy_rs_dist_chisq_cdf__impl", (DL_FUNC) &savvy_rs_dist_chisq_cdf__impl, 3},
    {"savvy_rs_dist_chisq_pdf__impl", (DL_FUNC) &savvy_rs_dist_chisq_pdf__impl, 3},
    {"savvy_rs_dist_chisq_ppf__impl", (DL_FUNC) &savvy_rs_dist_chisq_ppf__impl, 3},
    {"savvy_rs_dist_f_cdf__impl", (DL_FUNC) &savvy_rs_dist_f_cdf__impl, 4},
    {"savvy_rs_dist_f_pdf__impl", (DL_FUNC) &savvy_rs_dist_f_pdf__impl, 4},
    {"savvy_rs_dist_f_ppf__impl", (DL_FUNC) &savvy_rs_dist_f_ppf__impl, 4},
    {"savvy_rs_dist_norm_cdf__impl", (DL_FUNC) &savvy_rs_dist_norm_cdf__impl, 4},
    {"savvy_rs_dist_norm_pdf__impl", (DL_FUNC) &savvy_rs_dist_norm_pdf__impl, 4},
    {"savvy_rs_dist_norm_ppf__impl", (DL_FUNC) &savvy_rs_dist_norm_ppf__impl, 4},
    {"savvy_rs_dist_t_cdf__impl", (DL_FUNC) &savvy_rs_dist_t_cdf__impl, 3},
    {"savvy_rs_dist_t_pdf__impl", (DL_FUNC) &savvy_rs_dist_t_pdf__impl, 3},
    {"savvy_rs_dist_t_ppf__impl", (DL_FUNC) &savvy_rs_dist_t_ppf__impl, 3},
    {"savvy_rs_formula_materialize__impl", (DL_FUNC) &savvy_rs_formula_materialize__impl, 3},
    {"savvy_rs_linalg_cholesky_solve__impl", (DL_FUNC) &savvy_rs_linalg_cholesky_solve__impl, 2},
    {"savvy_rs_linalg_col_piv_qr_ls__impl", (DL_FUNC) &savvy_rs_linalg_col_piv_qr_ls__impl, 2},
    {"savvy_rs_linalg_svd__impl", (DL_FUNC) &savvy_rs_linalg_svd__impl, 1},
    {"savvy_rs_na_validate_integer__impl", (DL_FUNC) &savvy_rs_na_validate_integer__impl, 2},
    {"savvy_rs_na_validate_logical__impl", (DL_FUNC) &savvy_rs_na_validate_logical__impl, 2},
    {"savvy_rs_na_validate_real__impl", (DL_FUNC) &savvy_rs_na_validate_real__impl, 2},
    {"savvy_rs_so_info__impl", (DL_FUNC) &savvy_rs_so_info__impl, 0},
    {"savvy_rs_so_ingest_table_summary__impl", (DL_FUNC) &savvy_rs_so_ingest_table_summary__impl, 2},
    {"savvy_rs_so_version__impl", (DL_FUNC) &savvy_rs_so_version__impl, 0},
    {"savvy_rs_special_beta__impl", (DL_FUNC) &savvy_rs_special_beta__impl, 2},
    {"savvy_rs_special_betainc__impl", (DL_FUNC) &savvy_rs_special_betainc__impl, 3},
    {"savvy_rs_special_digamma__impl", (DL_FUNC) &savvy_rs_special_digamma__impl, 1},
    {"savvy_rs_special_erf__impl", (DL_FUNC) &savvy_rs_special_erf__impl, 1},
    {"savvy_rs_special_erfc__impl", (DL_FUNC) &savvy_rs_special_erfc__impl, 1},
    {"savvy_rs_special_erfinv__impl", (DL_FUNC) &savvy_rs_special_erfinv__impl, 1},
    {"savvy_rs_special_expit__impl", (DL_FUNC) &savvy_rs_special_expit__impl, 1},
    {"savvy_rs_special_gamma__impl", (DL_FUNC) &savvy_rs_special_gamma__impl, 1},
    {"savvy_rs_special_gammainc__impl", (DL_FUNC) &savvy_rs_special_gammainc__impl, 2},
    {"savvy_rs_special_lbeta__impl", (DL_FUNC) &savvy_rs_special_lbeta__impl, 2},
    {"savvy_rs_special_lgamma__impl", (DL_FUNC) &savvy_rs_special_lgamma__impl, 1},
    {"savvy_rs_special_log_ndtr__impl", (DL_FUNC) &savvy_rs_special_log_ndtr__impl, 1},
    {"savvy_rs_special_logit__impl", (DL_FUNC) &savvy_rs_special_logit__impl, 1},
    {"savvy_rs_special_ndtr__impl", (DL_FUNC) &savvy_rs_special_ndtr__impl, 1},
    {"savvy_rs_special_ndtri__impl", (DL_FUNC) &savvy_rs_special_ndtri__impl, 1},
    {"savvy_rs_special_trigamma__impl", (DL_FUNC) &savvy_rs_special_trigamma__impl, 1},
    {"savvy_rs_stats_describe__impl", (DL_FUNC) &savvy_rs_stats_describe__impl, 1},
    {"savvy_rs_stats_ks_test_two_sample__impl", (DL_FUNC) &savvy_rs_stats_ks_test_two_sample__impl, 3},
    {"savvy_rs_stats_pearson_corr__impl", (DL_FUNC) &savvy_rs_stats_pearson_corr__impl, 3},
    {"savvy_rs_stats_shapiro_wilk__impl", (DL_FUNC) &savvy_rs_stats_shapiro_wilk__impl, 1},
    {"savvy_rs_stats_spearman_corr__impl", (DL_FUNC) &savvy_rs_stats_spearman_corr__impl, 3},
    {"savvy_rs_stats_t_test_one_sample__impl", (DL_FUNC) &savvy_rs_stats_t_test_one_sample__impl, 3},
    {"savvy_rs_stats_t_test_paired__impl", (DL_FUNC) &savvy_rs_stats_t_test_paired__impl, 3},
    {"savvy_rs_stats_t_test_two_sample__impl", (DL_FUNC) &savvy_rs_stats_t_test_two_sample__impl, 4},
    {"savvy_rs_tsa_acf__impl", (DL_FUNC) &savvy_rs_tsa_acf__impl, 3},
    {"savvy_rs_tsa_adf_test__impl", (DL_FUNC) &savvy_rs_tsa_adf_test__impl, 5},
    {"savvy_rs_tsa_pacf__impl", (DL_FUNC) &savvy_rs_tsa_pacf__impl, 2},
    {"savvy_ArimaHandle_ar_coefs__impl", (DL_FUNC) &savvy_ArimaHandle_ar_coefs__impl, 1},
    {"savvy_ArimaHandle_coef__impl", (DL_FUNC) &savvy_ArimaHandle_coef__impl, 1},
    {"savvy_ArimaHandle_coef_table__impl", (DL_FUNC) &savvy_ArimaHandle_coef_table__impl, 2},
    {"savvy_ArimaHandle_confint__impl", (DL_FUNC) &savvy_ArimaHandle_confint__impl, 2},
    {"savvy_ArimaHandle_diagnostics__impl", (DL_FUNC) &savvy_ArimaHandle_diagnostics__impl, 1},
    {"savvy_ArimaHandle_fit__impl", (DL_FUNC) &savvy_ArimaHandle_fit__impl, 10},
    {"savvy_ArimaHandle_forecast__impl", (DL_FUNC) &savvy_ArimaHandle_forecast__impl, 3},
    {"savvy_ArimaHandle_ma_coefs__impl", (DL_FUNC) &savvy_ArimaHandle_ma_coefs__impl, 1},
    {"savvy_ArimaHandle_residuals__impl", (DL_FUNC) &savvy_ArimaHandle_residuals__impl, 1},
    {"savvy_ArimaHandle_summary_text__impl", (DL_FUNC) &savvy_ArimaHandle_summary_text__impl, 1},
    {"savvy_ArimaHandle_vcov_matrix__impl", (DL_FUNC) &savvy_ArimaHandle_vcov_matrix__impl, 1},
    {"savvy_FeolsHandle_coef__impl", (DL_FUNC) &savvy_FeolsHandle_coef__impl, 1},
    {"savvy_FeolsHandle_coef_table__impl", (DL_FUNC) &savvy_FeolsHandle_coef_table__impl, 2},
    {"savvy_FeolsHandle_col_names__impl", (DL_FUNC) &savvy_FeolsHandle_col_names__impl, 1},
    {"savvy_FeolsHandle_confint__impl", (DL_FUNC) &savvy_FeolsHandle_confint__impl, 2},
    {"savvy_FeolsHandle_diagnostics__impl", (DL_FUNC) &savvy_FeolsHandle_diagnostics__impl, 1},
    {"savvy_FeolsHandle_fit_formula__impl", (DL_FUNC) &savvy_FeolsHandle_fit_formula__impl, 7},
    {"savvy_FeolsHandle_fit_matrix__impl", (DL_FUNC) &savvy_FeolsHandle_fit_matrix__impl, 8},
    {"savvy_FeolsHandle_residuals__impl", (DL_FUNC) &savvy_FeolsHandle_residuals__impl, 1},
    {"savvy_FeolsHandle_summary_text__impl", (DL_FUNC) &savvy_FeolsHandle_summary_text__impl, 1},
    {"savvy_FeolsHandle_vcov_matrix__impl", (DL_FUNC) &savvy_FeolsHandle_vcov_matrix__impl, 1},
    {"savvy_GlmHandle_coef__impl", (DL_FUNC) &savvy_GlmHandle_coef__impl, 1},
    {"savvy_GlmHandle_coef_table__impl", (DL_FUNC) &savvy_GlmHandle_coef_table__impl, 2},
    {"savvy_GlmHandle_col_names__impl", (DL_FUNC) &savvy_GlmHandle_col_names__impl, 1},
    {"savvy_GlmHandle_confint__impl", (DL_FUNC) &savvy_GlmHandle_confint__impl, 2},
    {"savvy_GlmHandle_diagnostics__impl", (DL_FUNC) &savvy_GlmHandle_diagnostics__impl, 1},
    {"savvy_GlmHandle_fit_formula__impl", (DL_FUNC) &savvy_GlmHandle_fit_formula__impl, 6},
    {"savvy_GlmHandle_fit_matrix__impl", (DL_FUNC) &savvy_GlmHandle_fit_matrix__impl, 6},
    {"savvy_GlmHandle_fitted__impl", (DL_FUNC) &savvy_GlmHandle_fitted__impl, 1},
    {"savvy_GlmHandle_linear_predictors__impl", (DL_FUNC) &savvy_GlmHandle_linear_predictors__impl, 1},
    {"savvy_GlmHandle_predict_df__impl", (DL_FUNC) &savvy_GlmHandle_predict_df__impl, 3},
    {"savvy_GlmHandle_predict_matrix__impl", (DL_FUNC) &savvy_GlmHandle_predict_matrix__impl, 3},
    {"savvy_GlmHandle_residuals__impl", (DL_FUNC) &savvy_GlmHandle_residuals__impl, 2},
    {"savvy_GlmHandle_summary_text__impl", (DL_FUNC) &savvy_GlmHandle_summary_text__impl, 1},
    {"savvy_GlmHandle_vcov_matrix__impl", (DL_FUNC) &savvy_GlmHandle_vcov_matrix__impl, 1},
    {"savvy_OlsHandle_coef__impl", (DL_FUNC) &savvy_OlsHandle_coef__impl, 1},
    {"savvy_OlsHandle_coef_table__impl", (DL_FUNC) &savvy_OlsHandle_coef_table__impl, 5},
    {"savvy_OlsHandle_col_names__impl", (DL_FUNC) &savvy_OlsHandle_col_names__impl, 1},
    {"savvy_OlsHandle_confint__impl", (DL_FUNC) &savvy_OlsHandle_confint__impl, 5},
    {"savvy_OlsHandle_diagnostics__impl", (DL_FUNC) &savvy_OlsHandle_diagnostics__impl, 1},
    {"savvy_OlsHandle_fit_formula__impl", (DL_FUNC) &savvy_OlsHandle_fit_formula__impl, 6},
    {"savvy_OlsHandle_fit_matrix__impl", (DL_FUNC) &savvy_OlsHandle_fit_matrix__impl, 6},
    {"savvy_OlsHandle_fitted__impl", (DL_FUNC) &savvy_OlsHandle_fitted__impl, 1},
    {"savvy_OlsHandle_predict_df__impl", (DL_FUNC) &savvy_OlsHandle_predict_df__impl, 4},
    {"savvy_OlsHandle_predict_matrix__impl", (DL_FUNC) &savvy_OlsHandle_predict_matrix__impl, 4},
    {"savvy_OlsHandle_residuals__impl", (DL_FUNC) &savvy_OlsHandle_residuals__impl, 1},
    {"savvy_OlsHandle_summary_text__impl", (DL_FUNC) &savvy_OlsHandle_summary_text__impl, 4},
    {"savvy_OlsHandle_vcov_matrix__impl", (DL_FUNC) &savvy_OlsHandle_vcov_matrix__impl, 4},
    {"savvy_PenalizedHandle_coef__impl", (DL_FUNC) &savvy_PenalizedHandle_coef__impl, 1},
    {"savvy_PenalizedHandle_diagnostics__impl", (DL_FUNC) &savvy_PenalizedHandle_diagnostics__impl, 1},
    {"savvy_PenalizedHandle_fit_lasso__impl", (DL_FUNC) &savvy_PenalizedHandle_fit_lasso__impl, 6},
    {"savvy_PenalizedHandle_fit_ridge__impl", (DL_FUNC) &savvy_PenalizedHandle_fit_ridge__impl, 5},
    {"savvy_PenalizedHandle_fitted__impl", (DL_FUNC) &savvy_PenalizedHandle_fitted__impl, 1},
    {"savvy_PenalizedHandle_predict_matrix__impl", (DL_FUNC) &savvy_PenalizedHandle_predict_matrix__impl, 2},
    {"savvy_PenalizedHandle_residuals__impl", (DL_FUNC) &savvy_PenalizedHandle_residuals__impl, 1},
    {NULL, NULL, 0}
};

void R_init_statoxide(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);

    // Functions for initialization, if any.

}
