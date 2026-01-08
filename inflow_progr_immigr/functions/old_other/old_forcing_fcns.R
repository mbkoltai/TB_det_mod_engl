### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# below these are forcing functions for direct inflows of Ls and LF
# but we don't need these in a joint CoB-UK model

#   # forcing function for L_s and L_f prevalence by age (values are proportions of total inflows)
#   joint_CoB_UK_params$fcn_latent_inflow_forcing <- lapply(c("L_s","L_f"), function(L_class)
#     lapply( unlist(lapply(unique(sol_latent_fast_slow_decl_foi$age_num), rep, 2)), 
#             function(x) approxfun(
#               x=unique((sol_latent_fast_slow_decl_foi %>% 
#                           filter(year>=joint_CoB_UK_params$data_start_year))$time)-1,
#               y=unlist(array((sol_latent_fast_slow_decl_foi %>% 
#                                 filter(year>=joint_CoB_UK_params$data_start_year) %>%
#                                 select(!c(value,pop)) %>% # ,name
#                                 pivot_wider(names_from=L_type,values_from=rate_per_cap) %>%
#                                 filter(age_num %in% x))[L_class]))/(5/age_resol), rule=2) ))
#   names(joint_CoB_UK_params$fcn_latent_inflow_forcing) <- c("L_s","L_f")
#   
#     
# joint_CoB_UK_params$m_inflow_Ls_volumes <- lapply(1:joint_CoB_UK_params$n_age, function(x)
# joint_CoB_UK_params$fcn_inflow_total_volumes[[x]](
#   0:joint_CoB_UK_params$max_t)*joint_CoB_UK_params$fcn_latent_inflow_forcing$L_s[[x]](
#     0:joint_CoB_UK_params$max_t) ) %>%
#   bind_cols() %>% as.matrix(); colnames(joint_CoB_UK_params$m_inflow_Ls_volumes) <- c()
# 
# # volume inflows: L_s
# joint_CoB_UK_params$m_inflow_Lf_volumes <- lapply(1:joint_CoB_UK_params$n_age, function(x)
#   joint_CoB_UK_params$fcn_inflow_total_volumes[[x]](
#     0:joint_CoB_UK_params$max_t)*joint_CoB_UK_params$fcn_latent_inflow_forcing$L_f[[x]](
#       0:joint_CoB_UK_params$max_t) ) %>%
#   bind_cols() %>% as.matrix(); colnames(joint_CoB_UK_params$m_inflow_Lf_volumes) <- c()
# 
# # fcn_inflow_Lf_volumes <- lapply(1:joint_CoB_UK_params$n_age, function(x)
#   # approxfun(
#   #   x=0:joint_CoB_UK_params$max_t,
#   #   y=joint_CoB_UK_params$fcn_inflow_total_volumes[[x]](
#   #     0:joint_CoB_UK_params$max_t)*joint_CoB_UK_params$fcn_latent_inflow_forcing$L_f[[x]](
# #           0:joint_CoB_UK_params$max_t),
#   #   rule=2 ) )
# # 
# # inflow_vect <- c(
# #   unlist( lapply(1:n_age, function(x) fcn_inflow_Ls_volumes[[x]](time)) ), rep(0,n_dim-n_age),
# #   unlist( lapply(1:n_age, function(x) fcn_inflow_Lf_volumes[[x]](time)) ), rep(0,n_dim-n_age) )
# 
# # remove unused fcns from params
# if (F) {
# joint_CoB_UK_params$forcing_age_distr <- NULL
# joint_CoB_UK_params$fcn_latent_inflow_forcing <- NULL
# joint_CoB_UK_params$forcing_immigr_tot_prop_lastval <- NULL
# joint_CoB_UK_params$forcing_LT_prop <- NULL
# joint_CoB_UK_params$fcn_inflow_total_volumes <- NULL
# joint_CoB_UK_params$fcn_inflow_Ls_volumes  <- NULL
# joint_CoB_UK_params$fcn_inflow_Lf_volumes <- NULL
# }
# 
