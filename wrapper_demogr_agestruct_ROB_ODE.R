(ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>%
  group_by(agegroup) %>% summarise(value=sum(value)))$value

ll_prop <- prop_uk_nonukborn_LT_ST_ons2011
ll_prop$nonukborn_LT <- ll_prop$nonukborn_ST+ll_prop$nonukborn_LT
ll_prop$nonukborn_ST <- ll_prop$nonukborn_ST-ll_prop$nonukborn_ST

init_pop_demogr <- array(unlist(lapply(ll_prop, function(x) ethn_demogr*x)))

source("ODEs/demogr_agestruct_ROB_ODE.R")

# set param manually
source("fcns/load_emigr_rates.R")
source("ODEs/params_TB_agestruct_ROB_ODE.R")
# params_TB_agestruct_ROB_ODE$emigr_coeffs[(n_age*2+1):(n_age*3)] <- 0

# test ODE
# derivatives
round(t(matrix(unlist(demogr_agestruct_ROB_ODE(time=0,
                         state_vars=init_pop_demogr, param_vals=c(params_TB_agestruct_ROB_ODE,n_out=1), 
                         forcing_immigr_num=fcn_interp_immigr_num_visa,
                         forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                         forcing_births=fcn_interp_births) ),nrow=n_age)))
# processes separately
round( cbind(init=init_pop_demogr,
             demogr_agestruct_ROB_ODE(time=0,
                         state_vars=init_pop_demogr, param_vals=c(params_TB_agestruct_ROB_ODE,n_out=2), 
                         forcing_immigr_num=fcn_interp_immigr_num_visa,
                         forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                         forcing_births=fcn_interp_births)) %>% data.frame() %>%
         mutate(change=birth+immigr-death-emigr-age_out+age_in), 1)  %>% View()
# init state
round(t(matrix(init_pop_demogr,nrow=8)))

# RUN ODE system
tic()
matr_sol_dem <- ode(y=init_pop_demogr,times=seq(0,20,by=1/12), 
           func=demogr_agestruct_ROB_ODE, parms=c(params_TB_agestruct_ROB_ODE,n_out=1),
           forcing_immigr_num=fcn_interp_immigr_num_visa,
           forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
           forcing_births=fcn_interp_births)
toc()

# to dataframe
sol_demogr <- matr_sol_dem %>% as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(agegrp=((as.numeric(name)-1) %% n_age)+1,
         agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp],
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[
           floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1],
         ROB=ifelse(grepl("non",demogr),"foreign-born","UK-born") ) %>%
  select(!c(agegrp,name)) %>% pivot_wider(names_from = demogr) %>% 
  mutate(nonukborn=nonUK_LT+nonUK_ST) %>% 
  pivot_longer(!c(time,agegroup,ROB),names_to="demogr") %>%
  filter(!is.na(value)) %>%
  group_by(agegroup,ROB,demogr) %>%
  mutate(value_norm=value/value[time==0],value_norm_log2=log2(value_norm))

# plot
sel_var <- c("value","value_norm","value_norm_log2")[1]
sol_demogr %>% filter(time<=11) %>%
ggplot(aes(x=time,y=get(sel_var)/ifelse(sel_var %in% "value",1e3,1),color=demogr)) + # /1e3
  facet_grid(ROB~agegroup,scales = "free_y") + 
  geom_line() + 
  geom_point(data=ons_data_2011_2021 %>% group_by(agegroup,ROB) %>% 
               mutate(value_norm=value/value[time==0],value_norm_log2=log2(value_norm)),
             color="black",size=2,alpha=1/2) +
  xlab("") + ylab(sel_var) + 
  # scale_y_log10() + # scale_y_continuous(limits = c(0,NA),expand = expansion(0.01,0)) +
  scale_color_manual(values=c("darkgreen","red","black","black")) +
  theme_bw() + standard_theme + theme(legend.position="top")

