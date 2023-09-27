# F_i: new infection terms
F_i = c(list(
  quote(beta*( (S+theta*R_t)*(alpha*preP+P_u) ) ), # L_f new infections
    0 ), # L_s new infections
        as.list(rep(0,length(inf_vars)-2)) )
# this is row-by-row (F_matr[[1]] is first row of the matrix)
F_matr_rows_sym <- lapply(F_i, function(f_i) unlist(lapply(inf_vars, function(x_i) D(f_i,x_i))) )

# V_i: outflows - inflows of infected compartms
V_i = list(
    # L_f (Latent fast progressors)
    quote(-(prop_L_f*immigr_L - sigma_F*L_f - d_Lf_Ls*L_f + 
              prop_L_f*(phi_pre*preP + phi_pre*preEP + phi_P*P_tr + phi_EP*EP_tr + phi_P*P_u + phi_EP*EP_u) - (r_test_L + mu)*L_f)),
    # L_s (Latent slow progressors)
    quote(-((1-prop_L_f)*immigr_L - sigma_S*L_s + d_Lf_Ls*L_f + 
              (1-prop_L_f)*(phi_pre*preP+phi_pre*preEP + phi_P*P_tr + phi_EP*EP_tr + phi_P*P_u + phi_EP*EP_u) - (r_test_L + mu)*L_s)),
    # L_tr
    quote(-(r_test_L*(L_s + L_f) - (tau_L + mu)*L_tr)),
    # preP
    quote(- (prop_pulm*(sigma_F*L_f + sigma_S*L_s) - zeta_P*preP - r_test_L*preP - phi_pre*preP - mu*preP) ),
    # preEP
    quote(-((1-prop_pulm)*(sigma_F*L_f + sigma_S*L_s) - zeta_EP*preEP - phi_pre*preEP - mu*preEP)),
    # preP_tr
    quote(-(r_test_L*preP - tau_A*preP_tr - mu*preP_tr)),
    # P_u (clinical stages: untreated)
    quote(-(zeta_P*preP + prop_pulm*rho*R_l - delta_P*P_u - phi_P*P_u - mu_TB_P_u*P_u)),
    # EP_u
    quote(-(zeta_EP*preEP + (1-prop_pulm)*rho*R_l - delta_EP*EP_u - phi_EP*EP_u - mu_TB_EP_u*EP_u)),
    # clinical stages: treated
    # P_tr
    quote(-(delta_P*P_u - tau_A*P_tr - phi_P*P_tr - (mu_TB_P_tr)*P_tr)),
    # EP_tr
    quote(-(delta_EP*EP_u - tau_A*EP_tr - phi_EP*EP_tr - (mu_TB_EP_tr)*EP_tr)),
    # recovered
    # R_l
    quote(-((tau_A*P_tr + tau_A*EP_tr + tau_L*L_tr + tau_A*preP_tr)*p_relapse - rho*R_l - mu*R_l))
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
list("F"=F_matr_subs,"V"=V_matr_subs)
}
