library(lhs)

# load country-specific params into the list `l_cntr_spec_params`
# generic params into `joint_CoB_UK_params`
# this loads ETS data as well
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# assign the fitting params
l_fit_params = list(p_F=0.7, sigma_F=0.04,
                    slowprogr_baseval=5/1e4, slow_progr_expdep=0.08,
                    k_recov=1/8,
                    foi_init=list( "India"=0.048,"Pakistan"=0.066,
                                   "Bangladesh"=0.05, "Sub_Saharan_Africa"=0.055) )
# create dataframe for LH sampling
lhs_partable <- data.frame(randomLHS(n=3e3,
                    k=length(unlist(l_fit_params[joint_CoB_UK_params$fit_param_names]))))
colnames(lhs_partable) <- names(unlist(l_fit_params[joint_CoB_UK_params$fit_param_names]))
lhs_partable <- bind_cols(lhs_partable,matrix(NA,ncol=5,nrow=nrow(lhs_partable)))
colnames(lhs_partable)[(ncol(lhs_partable)-4):ncol(lhs_partable)] <- c(paste0("LLH_",
      names(l_fit_params$foi_init)), "LLH_sum")

# convert to relevant ranges, columns: 
# 1) p_F 2) sigma_F 3) slowprogr_baseval 4) slow_progr_expdep 
# 5) foi_init.India 6) foi_init.Pakistan 7) foi_init.Bangladesh 8) foi_init.Sub_Saharan_Africa
lhs_partable[,1] <- qunif(lhs_partable[,1],min=1/4,max=0.999) # 1) p_F
lhs_partable[,2] <- qunif(lhs_partable[,2],min=1/20,max=1) # 2) sigma_F
lhs_partable[,3] <- 10^qunif(lhs_partable[,3],min=-6,max=-3) # 3) slowprogr_baseval
lhs_partable[,4] <- qunif(lhs_partable[,4],min=1/20,max=1/3) # 4) slow_progr_expdep
lhs_partable[,5] <- qunif(lhs_partable[,5],min=1/20,max=1/2) # 5) k_recov
# 
lhs_partable[,6] <- qunif(lhs_partable[,5],min=0.01,max=3/4) # 6) foi_init.India
lhs_partable[,7] <- qunif(lhs_partable[,6],min=0.01,max=3/4) # 7) foi_init.Pakistan
lhs_partable[,8] <- qunif(lhs_partable[,7],min=0.01,max=3/4) # 8) foi_init.Bangladesh
lhs_partable[,9] <- qunif(lhs_partable[,8],min=0.01,max=3/4) # 9) foi_init.Sub_Saharan_Africa
if (any(lhs_partable<0,na.rm = T)) { lhs_partable=abs(lhs_partable); message("negative values") }

tic()
for (k_lhs in 1:nrow(lhs_partable)) {
  if (k_lhs==1) {k_na=0}
  ll_lhs <- c( as.list(lhs_partable[k_lhs,
                  with(joint_CoB_UK_params,fit_param_names[!grepl("foi",fit_param_names)])]))
  ll_lhs$foi_init <- as.list(lhs_partable[k_lhs,grepl("foi",colnames(lhs_partable))])
  names(ll_lhs$foi_init) <- gsub("foi_init.","",names(ll_lhs$foi_init))
  
   if (max( with(ll_lhs,slowprogr_baseval*exp(slow_progr_expdep*(0:35))) ) < 1) {
     
     print( paste0("max(sigmaS)=",signif(max(with(ll_lhs,slowprogr_baseval*exp(slow_progr_expdep*(0:35)))),3))) 
     
# CALC
  # joint_CoB_UK_params$k_recov <- lhs_partable$k_recov[k_lhs]
l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params, 
  fit_params=ll_lhs,
  model_type=joint_CoB_UK_params$CoB_model_type,
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
  flag_reshape=F)
# ASSIGN
lhs_partable[k_lhs,
             colnames(lhs_partable)[grepl("LLH",colnames(lhs_partable))] ] <- c(
  unlist(lapply(l_incid_age_tfrom_imm, function(x) x$LLH)), 
    sum(unlist(lapply(l_incid_age_tfrom_imm, function(x) x$LLH))))
   } else {
     message("sigmaS too high")
   }
  
if ( any(is.nan(unlist(lapply(l_incid_age_tfrom_imm, function(x) x$LLH)))) ) {
  k_na <- k_na+1
  message(paste0(k_na,"th NaN/NA found: ",k_lhs))
} else { message(k_lhs) }

# last iter of loop, clean vars
if (k_lhs==nrow(lhs_partable)) { rm(list=c("k_lhs","ll_lhs")) }
}
toc()

# SAVE
if (F) {
write_csv(lhs_partable,
    paste0("output/inflow_progr_immigr/LHS/lhs_partable_",nrow(lhs_partable),".csv"))
}

lhs_partable %>% filter(if_all(everything(), ~ . !=0) & LLH_sum>(-30e3)) %>%
  rowid_to_column(var="n_iter") %>% 
  mutate(log_slowprogr_baseval=log10(slowprogr_baseval)) %>% 
  select(!slowprogr_baseval) %>%
  pivot_longer(!c(n_iter,contains("LLH")),names_to = "param_name") %>%
ggplot(aes(x=value)) + # ,colour = LLH_sum
  facet_wrap(~param_name,nrow=2,scales="free_x") + 
  # geom_jitter(size=2,alpha=1/2) + # scale_y_log10() +
  geom_histogram() +
  theme_bw()
