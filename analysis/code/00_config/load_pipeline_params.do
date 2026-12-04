capture program drop load_pm25_pipeline_params
program define load_pm25_pipeline_params
    version 15.0

    local cfg "code/00_config/pipeline_parameters.csv"
    capture confirm file "`cfg'"
    if _rc {
        di as error "Pipeline parameter file not found: `cfg'"
        exit 601
    }

    preserve
        import delimited using "`cfg'", varnames(1) stringcols(_all) clear
        replace param = strtrim(param)
        replace value = strtrim(value)

        foreach p in year_base outcome_var beta_hat_PI0 beta_se_PI0 beta_hat_PI1 beta_se_PI1 beta_hat_PI2 beta_se_PI2 rr_acm phi sign_convention {
            quietly levelsof value if param == "`p'", local(v_`p') clean
            if "`v_`p''" == "" {
                di as error "Missing required pipeline parameter: `p'"
                exit 601
            }
        }
    restore

    global PM25_YEAR_BASE "`v_year_base'"
    global PM25_OUTCOME_VAR "`v_outcome_var'"
    global PM25_BETA_PI0 "`v_beta_hat_PI0'"
    global PM25_BETA_SE_PI0 "`v_beta_se_PI0'"
    global PM25_BETA_PI1 "`v_beta_hat_PI1'"
    global PM25_BETA_SE_PI1 "`v_beta_se_PI1'"
    global PM25_BETA_PI2 "`v_beta_hat_PI2'"
    global PM25_BETA_SE_PI2 "`v_beta_se_PI2'"
    global PM25_RR_ACM "`v_rr_acm'"
    global PM25_PHI "`v_phi'"
    global PM25_PAIRWISE_SIGN "`v_sign_convention'"
end
