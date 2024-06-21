# ODE system

TB_agestruct_ROB_ODE <- function(time, state_vars, param_vals,
                                 forcing_immigr_num,forcing_immigr_prob_LT,
                                 forcing_births) {
  with(as.list(c(state_vars,param_vals)),{
    
    # indexing # variable indices
    n_agegr <- nrow(cont_matr)
    
    # state variables are ordered by type, then within types by age 
    # so S is a vector of dimension [n_agegr x 1], followed by the vector of the L_f variables, then L_s etc
    # the entire vector 'state_vars' contains all state variables
    S <- state_vars[S_index]
    L_f <- state_vars[L_f_index]
    L_s <- state_vars[L_s_index]
    preP <- state_vars[preP_index]
    preEP <- state_vars[preEP_index]
    P_u <- state_vars[P_u_index]
    EP_u <- state_vars[EP_u_index]
    P_tr <- state_vars[P_tr_index]
    EP_tr <- state_vars[EP_tr_index]
    R_t <- state_vars[R_t_index]
    R_l <- state_vars[R_l_index]
    
    # rates of ageing (per year)
    aging_rates <- list(S=S*aging_coeffs[S_index],
                        L_f=L_f*aging_coeffs[L_f_index],
                        L_s=L_s*aging_coeffs[L_s_index],
                        preP=preP*aging_coeffs[preP_index],
                        preEP=preEP*aging_coeffs[preEP_index],
                        P_u=P_u*aging_coeffs[P_u_index],
                        EP_u=EP_u*aging_coeffs[EP_u_index],
                        P_tr=P_tr*aging_coeffs[P_tr_index],
                        EP_tr=EP_tr*aging_coeffs[EP_tr_index],
                        R_t=R_t*aging_coeffs[R_t_index],
                        R_l=R_l*aging_coeffs[R_l_index])
    # rates of baseline (not TB) deaths
    death_rates <- list(S=S*mu[S_index],
                        L_f=L_f*mu[L_f_index],
                        L_s=L_s*mu[L_s_index],
                        preP=preP*mu[preP_index],
                        preEP=preEP*mu[preEP_index],
                        P_u=P_u*mu[P_u_index],
                        EP_u=EP_u*mu[EP_u_index],
                        P_tr=P_tr*mu[P_tr_index],
                        EP_tr=EP_tr*mu[EP_tr_index],
                        R_t=R_t*mu[R_t_index],
                        R_l=R_l*mu[R_l_index])
    # forcing functions: forcing_immigr_num,forcing_immigr_prob_LT
    # IMMIGRATION into susceptible/latent compartments
    # LT immigr
    visa_type_LT <- c( 
      forcing_immigr_num$FamilyAgg(time+init_year)*forcing_immigr_prob_LT$FamilyAgg(time+init_year),
      forcing_immigr_num$Study(time+init_year)*forcing_immigr_prob_LT$Study(time+init_year),
      forcing_immigr_num$Work(time+init_year)*forcing_immigr_prob_LT$Work(time+init_year) ) 
    # multiply by age distrib
    inflow_LT <- matr_age_distrib_visatype %*% visa_type_LT
    # matr_age_distrib_visatype %*% matrix(unlist(lapply(names(forcing_immigr_num), function(x)
    #   forcing_immigr_num[[x]](2010)*forcing_immigr_prob_LT[[x]](2010) ) ))
    
    # ST immigr numbers
    visa_type_ST <- c( 
      forcing_immigr_num$FamilyAgg(time+init_year)*(1-forcing_immigr_prob_LT$FamilyAgg(time+init_year)),
      forcing_immigr_num$Study(time+init_year)*(1-forcing_immigr_prob_LT$Study(time+init_year)),
      forcing_immigr_num$Work(time+init_year)*(1-forcing_immigr_prob_LT$Work(time+init_year)) ) 
    # multiply by age distrib
    inflow_ST <- matr_age_distrib_visatype %*% visa_type_ST
    
    # multiply by prevalence estimates
    immigr_S <- (1-preval_immigr)*rbind(matrix(0,n_agegr),inflow_LT,inflow_ST)
    immigr_L <- preval_immigr*rbind(matrix(0,n_agegr),inflow_LT,inflow_ST)
    
    # force of infection
    # order of groups wihtin a given age group: UK-born, LONGTERM immigr, SHORTTERM immigr
    # ukb_inds <- 1:n_agegr; nonukb_LT_inds <- (n_agegr+1):(2*n_agegr); nonukb_ST_inds
    ukborn_infs <- (alpha*preP[ukb_inds] + P_u[ukb_inds])/pop_size_ROB_age[ukb_inds]
    nonukborn_LT_infs <- (alpha*preP[nonukb_LT_inds] + P_u[nonukb_LT_inds])/pop_size_ROB_age[nonukb_LT_inds]
    nonukborn_ST_infs <- (alpha*preP[nonukb_ST_inds] + P_u[nonukb_ST_inds])/pop_size_ROB_age[nonukb_ST_inds]
    # pop_size_only_ROB/sum(pop_size_only_ROB)
    FoI <- rbind(pop_prop_only_ROB[1] * cont_matr %*% ukborn_infs, 
                 pop_prop_only_ROB[2] * cont_matr %*% nonukborn_LT_infs, 
                 pop_prop_only_ROB[3] * cont_matr %*% nonukborn_ST_infs)
    
    # flow of new infections
    new_inf <- beta*S*FoI
    # note: on 12/Oct/2023 we agreed to use the model structure with a bifurcation at infection
    # this is structure F in http://dx.doi.org/10.1016/S1473-3099(18)30134-8
    # latent test & treatment
    latent_test_trtm <- r_test_L*tau_L*(L_s + L_f)
    # disease progression: L -> preclinical
    L_to_preP <- prop_pulm*(sigma_F*L_f + sigma_S*L_s)
    L_to_preEP <- (1-prop_pulm)*(sigma_F*L_f + sigma_S*L_s)
    # progression from L_s vs L_f
    Ls_to_preclin <- sigma_S*L_s
    Lf_to_preclin <- sigma_F*L_f
    # preP testing & treatment
    preP_test_trtm <- r_test_L*tau_A*preP
    preEP_test_trtm <- r_test_L*tau_A*preEP
    # natural recovery: preP, preEP, P, EP -> L_s (latent slow)
    nat_recov_preP <- phi_pre*preP
    nat_recov_preEP <- phi_pre*preEP
    nat_recov_P_u <- phi_P*P_u
    nat_recov_EP_u <- phi_EP*EP_u
    # clinical: untreated
    preP_to_Pu <- zeta_P*preP
    preEP_to_EPu <- zeta_EP*preEP
    # clinical: symptoms to treatment
    P_symp_to_trtm <- delta_tr_P*P_u
    EP_symp_to_trtm <- delta_tr_EP*EP_u
    # clinical: dropout from treatment
    P_dropout_trtm <- delta_do_P*P_tr
    EP_dropout_trtm <- delta_do_EP*EP_tr
    # clinical: treatment (EP_tr/P_tr -> R_l/R_t)
    treatm_P <- tau_A*P_tr
    treatm_EP <- tau_A*EP_tr
    # REINF and RELAPSE
    new_reinf <- theta*R_t*FoI
    new_relapse <- rho*R_l
    
    # aging INFLOW indices, this is from age group 1->2 ... (n-1) -> n
    ukb_inds_aging <- ukb_inds[1:(n_agegr-1)]
    nonukb_LT_inds_aging <- nonukb_LT_inds[1:(n_agegr-1)]
    nonukb_ST_inds_aging <- nonukb_ST_inds[1:(n_agegr-1)]
    
    # vector of births: only to the FIRST age-group of the UK-born group
    if (uniform_birth) {
    birth_vect[1] <- births_per_yr } else {
      birth_vect[1] <- forcing_births(v = time+init_year) # fcn_interp_births
    }
      
    # time derivatives: using the flows above, except for deaths & ageing
    # NAIVE/SUSCEPTIBLE
    dS <- birth_vect + immigr_S - new_inf - 
      death_rates$S - emigr_coeffs*S - aging_rates$S + c(0,aging_rates$S[ukb_inds_aging],
                        0,aging_rates$S[nonukb_LT_inds_aging],
                        0,aging_rates$S[nonukb_ST_inds_aging])
    # LATENT
    # Latent fast progressors
    dL_f <- prop_L_f*immigr_L + prop_L_f*(new_inf + new_reinf) - Lf_to_preclin - (r_test_L*tau_L)*L_f -
      death_rates$L_f - emigr_coeffs*L_f - aging_rates$L_f + c(0,aging_rates$L_f[ukb_inds_aging],
                          0,aging_rates$L_f[nonukb_LT_inds_aging],
                          0,aging_rates$L_f[nonukb_ST_inds_aging])
    # TESTING
    # message(time)
    # print(matrix(new_inf,ncol = 8,byrow = T))
    
    # Latent slow progressors
    dL_s <- (1-prop_L_f)*immigr_L + (1-prop_L_f)*(new_inf + new_reinf) - Ls_to_preclin + # progr_Lf_Ls +
      (nat_recov_preP + nat_recov_preEP + nat_recov_P_u + nat_recov_EP_u) - (r_test_L*tau_L)*L_s -
      death_rates$L_s - emigr_coeffs*L_s - aging_rates$L_s + c(0,aging_rates$L_s[ukb_inds_aging],
                          0,aging_rates$L_s[nonukb_LT_inds_aging],
                          0,aging_rates$L_s[nonukb_ST_inds_aging])
    # PRECLINICAL
    # preclin pulm
    dpreP <- L_to_preP - preP_to_Pu - preP_test_trtm - nat_recov_preP - 
      death_rates$preP - emigr_coeffs*preP - aging_rates$preP + c(0,aging_rates$preP[ukb_inds_aging],
                           0,aging_rates$preP[nonukb_LT_inds_aging],
                           0,aging_rates$preP[nonukb_ST_inds_aging])

    # preclin extrapulm
    dpreEP <- L_to_preEP - preEP_to_EPu - preEP_test_trtm - nat_recov_preEP - 
      death_rates$preEP - emigr_coeffs*preEP - aging_rates$preEP + c(0,aging_rates$preEP[ukb_inds_aging],
                            0,aging_rates$preEP[nonukb_LT_inds_aging],
                            0,aging_rates$preEP[nonukb_ST_inds_aging])
    # clinical stages: untreated
    # clin untreated pulm
    dP_u <- preP_to_Pu + P_dropout_trtm - P_symp_to_trtm - nat_recov_P_u - 
      mu_TB_P_u*P_u - death_rates$P_u - emigr_coeffs*P_u - 
      aging_rates$P_u + c(0,aging_rates$P_u[ukb_inds_aging],0,aging_rates$P_u[nonukb_LT_inds_aging],
                          0,aging_rates$P_u[nonukb_ST_inds_aging])
    # clin untreated extrapulm
    dEP_u <- preEP_to_EPu + EP_dropout_trtm - EP_symp_to_trtm - nat_recov_EP_u - 
      mu_TB_EP_u*EP_u - death_rates$EP_u - emigr_coeffs*EP_u - 
      aging_rates$EP_u + c(0,aging_rates$EP_u[ukb_inds_aging],
                           0,aging_rates$EP_u[nonukb_LT_inds_aging],
                           0,aging_rates$EP_u[nonukb_ST_inds_aging])
    # clinical stages: treated
    dP_tr <- P_symp_to_trtm + prop_pulm*new_relapse - treatm_P - P_dropout_trtm - 
      mu_TB_P_tr*P_tr - death_rates$P_tr - emigr_coeffs*P_tr - 
      aging_rates$P_tr + c(0,aging_rates$P_tr[ukb_inds_aging],
                           0,aging_rates$P_tr[nonukb_LT_inds_aging],
                           0,aging_rates$P_tr[nonukb_ST_inds_aging])
    dEP_tr <- EP_symp_to_trtm + (1-prop_pulm)*new_relapse - treatm_EP - EP_dropout_trtm - 
      mu_TB_EP_tr*EP_tr - death_rates$EP_tr - emigr_coeffs*EP_tr - 
      aging_rates$EP_tr + c(0,aging_rates$EP_tr[ukb_inds_aging],
                            0,aging_rates$EP_tr[nonukb_LT_inds_aging],
                            0,aging_rates$EP_tr[nonukb_ST_inds_aging])
    # recovered. R_l: relapse-prone, R_t: completely (terminal) recovered
    dR_t <- (treatm_P + treatm_EP)*(1-p_relapse) + latent_test_trtm + preP_test_trtm + preEP_test_trtm - new_reinf - 
      death_rates$R_t - emigr_coeffs*R_t - aging_rates$R_t + c(0,aging_rates$R_t[ukb_inds_aging],
                                               0,aging_rates$R_t[nonukb_LT_inds_aging],
                                               0,aging_rates$R_t[nonukb_ST_inds_aging])
    dR_l <- (treatm_P + treatm_EP)*p_relapse - new_relapse - 
      death_rates$R_l - emigr_coeffs*R_l - aging_rates$R_l + c(0,aging_rates$R_l[ukb_inds_aging],
                          0,aging_rates$R_l[nonukb_LT_inds_aging],
                          0,aging_rates$R_l[nonukb_ST_inds_aging])

    # output derivatives
    return(list(c(dS, dL_f, dL_s, dpreP, dpreEP, dP_u, dEP_u, dP_tr, dEP_tr, dR_t,dR_l)))
    
  })
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# algebr eqtns
# TB_nonlin_noagestruct_algebr <- function(state, parameters) {
#   with(as.list(c(state,parameters)),{
#     vect_all <- unlist(TB_nonlin_noagestruct_ODE(time=c(), state_vars=state,param_vals=parameters))[1:length(state)]
#     # return(vect_all)
#     return(vect_all)
#   })
# }
# 
