# F_i: new infection terms
F_i = c(list(
  quote(prop_L_f*beta*( (S+theta*R_t)*(alpha*preP+P_u) ) ), # L_f new infections
  quote((1-prop_L_f)*beta*( (S+theta*R_t)*(alpha*preP+P_u) ) ) ), # L_s new infections
        as.list(rep(0,length(inf_vars)-2)) )
# this is row-by-row (F_matr[[1]] is first row of the matrix)
F_matr_rows_sym <- lapply(F_i, function(f_i) unlist(lapply(inf_vars, function(x_i) D(f_i,x_i))) )

# V_i: outflows - inflows of infected compartms
V_i = list(
    # L_f (Latent fast progressors) 
    # natural recovery processes: prop_L_f*(phi_pre*preP + phi_pre*preEP +  phi_P*P_u + phi_EP*EP_u) go to L_s
    quote(-(prop_L_f*immigr_L - sigma_F*L_f -(r_test_L*tau_L + mu)*L_f)), # - d_Lf_Ls*L_f
    # L_s (Latent slow progressors)
    quote(-( (1-prop_L_f)*immigr_L - sigma_S*L_s + #  + d_Lf_Ls*L_f
              (phi_pre*preP + phi_pre*preEP + phi_P*P_u + phi_EP*EP_u) - (r_test_L*tau_L + mu)*L_s)),
    # preP
    quote(- (prop_pulm*(sigma_F*L_f + sigma_S*L_s) - zeta_P*preP - r_test_L*tau_A*preP - phi_pre*preP - mu*preP) ),
    # preEP
    quote(-((1-prop_pulm)*(sigma_F*L_f+sigma_S*L_s) - zeta_EP*preEP - r_test_L*tau_A*preEP - phi_pre*preEP - mu*preEP)),
    # P_u (clinical untreated)
    quote(-(zeta_P*preP + delta_do_P*P_tr - delta_tr_P*P_u - phi_P*P_u - mu_TB_P_u*P_u)),
    # EP_u (clinical untreated)
    quote(-(zeta_EP*preEP - delta_tr_EP*EP_u - phi_EP*EP_u - mu_TB_EP_u*EP_u)),
    # P_tr (clinical treated)
    quote(-(delta_tr_P*P_u - delta_do_P*P_tr + prop_pulm*rho*R_l - tau_A*P_tr - (mu_TB_P_tr)*P_tr)),
    # EP_tr (clinical treated)
    quote(-(delta_tr_EP*EP_u - delta_do_EP*EP_tr + (1-prop_pulm)*rho*R_l - tau_A*EP_tr - (mu_TB_EP_tr)*EP_tr)),
    # recovered
    # R_l
    quote(-((tau_A*P_tr + tau_A*EP_tr)*p_relapse - rho*R_l - mu*R_l))
)
# derivatives of V_i
V_matr_rows_sym <- lapply(V_i, function(v_i) unlist(lapply(inf_vars, function(x_i) D(v_i,x_i))) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# substitute into symbolic matrices

fcn_F_V_matrices <- function(F_sym,V_sym,param_sub,inf_var_strings) {
V_matr_subs <- t(lapply(1:length(V_sym), function(row_i)
  unlist(lapply(1:length(V_sym), function(col_j)
    with(data = as.list(param_sub),
         eval(V_sym[[row_i]][[col_j]])) )) ) %>%
    data.frame()); rownames(V_matr_subs) <- inf_var_strings
# subst in values for F (dis-free equil)
F_matr_subs <- t(lapply(1:length(F_sym), function(row_i)
  unlist(lapply(1:length(F_sym), function(col_j)
    with(data=as.list(c(param_sub,"S"=1,"R_t"=0)), 
         eval(F_sym[[row_i]][[col_j]])) )) ) %>%
    data.frame()); rownames(F_matr_subs) <- inf_var_strings
list("F_matr"=F_matr_subs,"V"=V_matr_subs)
}
