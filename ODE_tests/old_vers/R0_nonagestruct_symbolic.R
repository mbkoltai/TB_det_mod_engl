# F_i: new infection terms
F_i = c(list(quote(prop_L_f*beta*((S+theta*R_t)*(alpha*preP+P_u))), # L_f new infections
             quote((1-prop_L_f)*beta*((S+theta*R_t)*(alpha*preP+P_u)))), # L_s new infections
        as.list(rep(0,length(inf_vars)-2)) )
# this is row-by-row (F_matr[[1]] is first row of the matrix)
F_matr_rows_sym <- lapply(F_i, function(f_i) unlist(lapply(inf_vars, function(x_i) D(f_i,x_i))) )

# V_i: outflows - inflows of infected compartms
V_i = list(
  quote(L_f*(mu + sigma_F*(r_test_L + 1)) - immigr_L*prop_L_f - 
          prop_L_f*(EP_t*phi_EP + EP_u*phi_EP + P_t*phi_P + P_u*phi_P + phi_pre*preEP + phi_pre*preP)), 
  quote(L_s*(mu + sigma_S*(r_test_L + 1)) - immigr_L*(1 - prop_L_f) - 
          (1 - prop_L_f)*(EP_t*phi_EP + EP_u*phi_EP + P_t*phi_P + P_u*phi_P + phi_pre*preEP + phi_pre*preP)), 
  quote(L_t*(mu + tau_L) - r_test_L*(L_f*sigma_F + L_s*sigma_S)), 
  quote(mu*preP + phi_pre*preP + preP*r_test_L*zeta_P + preP*zeta_P - prop_pulm*(L_f*sigma_F + L_s*sigma_S)), 
  quote(mu*preEP + phi_pre*preEP + preEP*zeta_EP - (1 - prop_pulm)*(L_f*sigma_F + L_s*sigma_S)), 
  quote(mu*preP_t - preP*r_test_L*zeta_P + preP_t*tau_A), 
  quote(P_u*delta_P + P_u*mu_TB_P_u + P_u*phi_P - preP*zeta_P), 
  quote(EP_u*delta_EP + EP_u*mu_TB_EP_u + EP_u*phi_EP - preEP*zeta_EP), 
  quote(P_t*mu_TB_P_t + P_t*phi_P + P_t*tau_A - P_u*delta_P - R_l*prop_pulm*rho), 
  quote(EP_t*mu_TB_EP_t + EP_t*phi_EP + EP_t*tau_A - EP_u*delta_EP - R_l*rho*(1 - prop_pulm)), 
  quote(R_l*mu + R_l*rho - p_relapse*(EP_t*tau_A + L_t*tau_L + P_t*tau_A + preP_t*tau_A))
)
# derivatives of V_i
V_matr_rows_sym <- lapply(V_i, function(v_i) unlist(lapply(inf_vars, function(x_i) D(v_i,x_i))) )
