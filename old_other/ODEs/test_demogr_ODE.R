if (ODE_test_flag==1) {
  # derivatives
  round(t(matrix(unlist( 
    demogr_agestruct_ROB_ODE(time=0,
                             state_vars=init_pop_demogr, 
                             param_vals=c(params_demogr_agestruct_ROB_ODE,n_out=1), 
                             forcing_immigr_num=fcn_interp_immigr_num_visa,
                             forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                             forcing_births=fcn_interp_births,
                             forcing_reimm=fcn_reimmigr_per_yr,
                             forcing_imm_settle=fcn_immed_settle) ),nrow=n_age))) %>%
    print()
} else {
  # processes separately
  round( cbind(init=init_pop_demogr,
               demogr_agestruct_ROB_ODE(time=0,
                                        state_vars=init_pop_demogr,
                                        param_vals=c(params_demogr_agestruct_ROB_ODE,n_out=2), 
                                        forcing_immigr_num=fcn_interp_immigr_num_visa,
                                        forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                                        forcing_births=fcn_interp_births,
                                        forcing_reimm=fcn_reimmigr_per_yr,
                                        forcing_imm_settle=fcn_immed_settle) %>% data.frame())  %>%
           mutate(change=birth+immigr+reimmigr+immed_settle+death+emigr+age_out+age_in), 1) %>% 
    print()
}
