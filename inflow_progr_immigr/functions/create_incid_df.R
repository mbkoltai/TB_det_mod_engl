# better not to use this as there are global variables!!

# dataframe of latent progression
incid_age_tfrom_imm <- joint_dde_sol[,-(1:(4*joint_CoB_UK_params$n_age))] %>% # 
  data.frame() %>% 
  mutate(time=row_number()*joint_CoB_UK_params$time_step,
         year=time+cntr_orig_params$sim_start_yr) %>%
  filter(year>=joint_CoB_UK_params$data_start_year & time %% 1 == 0) %>%
  pivot_longer(!c(time,year)) %>% 
  mutate(var_num=as.numeric(gsub("X","",name)) - ifelse(as.numeric(gsub("X","",name)) <=
             joint_CoB_UK_params$n_dim,0,1)*joint_CoB_UK_params$n_dim,
         n_t_imm=ceiling(var_num/(joint_CoB_UK_params$n_age))*age_resol,
         agegroup=var_num %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5),
         L_type=ifelse(as.numeric(
           gsub("X","",name))<=joint_CoB_UK_params$n_dim,"L_s","L_f"),
         # convert prevalence to incidence - consider time steps too!!
         value=ifelse(as.numeric(gsub("X","",name))<=joint_CoB_UK_params$n_dim,
                      value*cntr_orig_params$sigma_S[agegroup],
                      value*cntr_orig_params$sigma_F)) %>%
  relocate(value,.after=last_col() ) %>%
  group_by(time,year,n_t_5yr,age_5yr,L_type) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=ifelse(age_5yr>=max_agelim/5,"85+",age),
         age=factor(age,levels=unique(age))) %>%
  relocate(age,.after=age_5yr) %>% relocate(year,.after=time)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  

