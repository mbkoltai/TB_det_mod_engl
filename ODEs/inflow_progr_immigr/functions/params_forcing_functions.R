# add forcing functions to params

# total immigration (from India) in 2019
tot_immigr_india_2019 <- sum(
  unique((read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
            filter(grepl("India",Country) & EntryYear==2019))$I0))

# age distrib of immigrants
# stat_age_distr=F
# if (stat_age_distr) {
# age_distr <- unlist(lapply(1:nrow(immigr_agedistrib_aggr), function(x)
#    rep( immigr_agedistrib_aggr$total[x]/(sum(immigr_agedistrib_aggr$total)),
#        c(3,rep(2,6),3)[x])/c(3,rep(2,6),3)[x] ) )
# }

if (F) {
  # plot time trend of immigr by agegroup
  immigr_flows_agedistrib %>% 
    group_by(EntryYear,agegroup) %>% 
    summarise(longterm_imm=sum(longterm_imm),shortterm_imm=sum(shortterm_imm)) %>%
    mutate(tot=longterm_imm+shortterm_imm) %>%
    group_by(EntryYear) %>% mutate(age_share=tot/sum(tot)) %>%
    pivot_longer(!c(agegroup,EntryYear)) %>%
    filter(grepl("age",name)) %>%
    mutate(value=ifelse(grepl("age",name),100,1)*value) %>%
ggplot(aes(x=EntryYear,y=value,color=name)) +
    geom_line() + geom_point() + facet_wrap(~agegroup,scales="free_y") + 
    geom_hline(data=immigr_agedistrib_aggr %>% mutate(prop=100*total/sum(total)),
               aes(yintercept=prop)) + scale_y_continuous(limits=c(0,NA)) +
    xlab("") + ylab("% of total") + theme_bw() + standard_theme
  # save
  ggsave(paste0(folder_path,"age_distrib_dynamics.png"),
         width=44,height=22,units="cm")
}

# forcing fcn for age distrib of immigr flows
flag_dyn_agestruct <- T
if (!exists("dyn_age_distrib") & flag_dyn_agestruct) {
  
  dyn_age_distrib <- lapply(unique(immigr_flows_agedistrib$EntryYear), 
          function(yy) data.frame(year=yy,age_group=1:(max_agelim/age_resol),
                age_share=unlist(lapply(1:length(unique(immigr_agedistrib_aggr$agegroup)), 
                    function(n_age) 
                      rep( (immigr_flows_agedistrib %>% 
                          mutate(value=I0*age_share) %>%
                          group_by(EntryYear,agegroup) %>% 
                          summarise(value=sum(value)) %>%
                          group_by(EntryYear) %>% mutate(age_share=value/sum(value)) %>%
                            filter(EntryYear %in% yy) )$age_share[n_age],
                          age_rep_struct[n_age])/age_rep_struct[n_age] )) ) ) %>% 
    bind_rows()
  # plot
  if (F) {
    dyn_age_distrib %>% rowwise() %>%
      mutate(age_dec=paste0((floor((age_group-1)/4)+c(0,1))*10,collapse="-"),
             agegr_ind=((age_group-1) %% 4)+1,
             age=age_group*2.5) %>%
      ggplot(aes(x=year,y=age_share*100,color=factor(agegr_ind),group=agegr_ind)) + 
      geom_line() + facet_wrap(~age_dec,scales="free_y") + 
      scale_y_continuous(limits=c(0,NA)) + xlab("") + ylab("% pop") +
      theme_bw() + standard_theme 
  } # scale_y_log10()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# forcing function for LT prop in time 
# (aggregating visa categories, but not years)

if (F) {
  # shortterm/longterm proportion in time
  immigr_flows_agedistrib %>%
    group_by(EntryYear,agegroup) %>%
    mutate(prop_LT=sum(longterm_imm)/sum(longterm_imm+shortterm_imm),
           prop_LT=ifelse(grepl("Study",Visa),prop_LT,NA)) %>%
    filter(EntryYear<2018) %>%
    ggplot(aes(x=EntryYear,y=p,color=Visa)) +
    geom_line() + geom_point() + facet_wrap(~agegroup,scales="free_y") + 
    geom_line(aes(x=EntryYear,y=prop_LT,group=Visa),color="grey") +
    geom_point(aes(x=EntryYear,y=prop_LT,group=Visa),color="black") +
    scale_y_continuous(limits=c(0,NA)) + # scale_x_continuous(limits = c(2004,2018)) + 
    xlab("") + ylab("proportion long-term") + theme_bw() + standard_theme + 
    theme(axis.text.x=element_text(angle=0))
  # save
  ggsave("output/ODEs/time_since_immigr/model_inputs/prop_LT_dynamics_byvisatype.png", 
         width=44,height=22,units="cm")
}

# proprtional longterm immigrants
LT_prop <- immigr_flows_agedistrib %>%
  group_by(EntryYear,agegroup) %>%
  summarise(prop_LT=sum(longterm_imm)/sum(longterm_imm+shortterm_imm)) %>%
  mutate(n_agegroup=as.numeric(factor(unique(agegroup)))) %>%
  filter(EntryYear<=2016)

# 
# forcing function for age distribution (values are proportions of total inflows)
fcn_dyn_agedistrib <- lapply(unique(dyn_age_distrib$age_group), 
                             function(x) approxfun(
            x=dyn_age_distrib$year[dyn_age_distrib$age_group %in% x]-(
                                 joint_CoB_UK_params$last_yr-joint_CoB_UK_params$max_t),
            y=dyn_age_distrib$age_share[dyn_age_distrib$age_group %in% x], rule=2) )
joint_CoB_UK_params$dyn_age_dist <- T # ; joint_CoB_UK_params$forcing_age_distr <- fcn_dyn_agedistrib

# trend of proportion long-term
# forcing function for proportion of longterm immigrants
prop_LT_tspan <- LT_prop$EntryYear[LT_prop$n_agegroup %in% 1]-joint_CoB_UK_params$data_start_year
forcing_prop_LT <- lapply(unlist(lapply(unique(LT_prop$n_agegroup), 
            function(x) rep(x, age_rep_struct[x] ))), function(n_age)
                approxfun( x=prop_LT_tspan,
            y=LT_prop$prop_LT[LT_prop$n_agegroup %in% n_age], rule=2) )
# smoothing
forcing_prop_LT_smooth <- lapply(1:length(forcing_prop_LT), function(n_age)
  approxfun( x=prop_LT_tspan,
             y=smooth(forcing_prop_LT[[n_age]](prop_LT_tspan)),
             rule=2) )
joint_CoB_UK_params$forcing_LT_prop <- forcing_prop_LT_smooth
joint_CoB_UK_params$dyn_prop_LT <- T
# matrix of values
# plot(1975:2020,joint_CoB_UK_params$forcing_LT_prop[[1]](0:45),
#      type="b",ylim=c(0,1))
# lapply(2:36, function(x) points(1975:2020,joint_CoB_UK_params$forcing_LT_prop[[x]](0:45),
#      type="b",ylim=c(0,1),col="blue"))
joint_CoB_UK_params$m_forcing_LT_prop <- lapply(
  1:length(joint_CoB_UK_params$forcing_LT_prop), function(x)
    joint_CoB_UK_params$forcing_LT_prop[[x]](0:joint_CoB_UK_params$max_t) ) %>%
  bind_cols() %>% as.matrix(); colnames(joint_CoB_UK_params$m_forcing_LT_prop) <- c()

joint_CoB_UK_params$m_fast_emigr_exps <- matrix(0,nrow = joint_CoB_UK_params$max_t+1,
                                                ncol = joint_CoB_UK_params$n_age*2)
for (k_t in (joint_CoB_UK_params$t_emigr_data_start):(joint_CoB_UK_params$max_t+1)) {
  joint_CoB_UK_params$m_fast_emigr_exps[k_t,] <- (
    -rep(1-joint_CoB_UK_params$m_forcing_LT_prop[k_t,]^(1/joint_CoB_UK_params$fast_emigr_dur),2))
}

# exponents for fast emigr
# fcn_exp_fast_emigr <- function(time) {
#   if (time<min(prop_LT_tspan)) {time=min(prop_LT_tspan)} 
#   if (time>max(prop_LT_tspan)) {time=max(prop_LT_tspan)} 
# output <- rep(log(unlist(lapply(1:joint_CoB_UK_params$n_age, function(x) 
#             joint_CoB_UK_params$forcing_LT_prop[[x]](time))) )/joint_CoB_UK_params$fast_emigr_dur,
#     joint_CoB_UK_params$fast_emigr_dur/joint_CoB_UK_params$age_resol) 
# return(output)
# }


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot
if (F) {
  bind_rows(lapply(1:length(forcing_prop_LT), function(n_age) 
    data.frame(year=2000:2019,n_age=n_age,
               approx_dir=forcing_prop_LT[[n_age]]((2000:2019)-
                                                     joint_CoB_UK_params$data_start_year),
               smooth=forcing_prop_LT_smooth[[n_age]]((2000:2019)-
                                                        joint_CoB_UK_params$data_start_year)) )) %>%
    pivot_longer(!c(year,n_age)) %>%
    ggplot() + geom_line(aes(x=year,y=value,color=name)) + 
    facet_wrap(~n_age) + theme_bw() + standard_theme
  # save
  ggsave(paste0(folder_path,"prop_LT_dynamics_smoothed.png"), 
         width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# trend of total immigration (forcing)
joint_CoB_UK_params$forcing_immigr_tot_prop_lastval <- approxfun(
  x=0:(2019-joint_CoB_UK_params$data_start_year), 
  y=india_total_immigr, rule=2)

# rep( ifelse(T,india_total_immigr[1],0),  # before 1975: 0 or last value?
# length.out=length(
# (joint_CoB_UK_params$last_yr-joint_CoB_UK_params$max_t):(joint_CoB_UK_params$data_start_year-1)) )

# there is immigration from countries other than the main one, scaling factors for that
immigr_scaling <- read_csv(
  file="data/demogr_migration_data/immigr_other_cntrs_scaling.csv") %>%
  filter(grepl("India", Ethnicity)) %>%
  mutate(age_num=as.numeric(factor(agegroup)),
         age_low_lim=c(0,seq.default(15,75,by=10))[age_num],
         age_up_lim=c(seq.default(15,75,by=10),90)[age_num])

# how many times to repeat?
rep_immigr_scale <- unlist(lapply(immigr_scaling$age_num, function(x) 
  length(seq.default(immigr_scaling$age_low_lim[x],
                     immigr_scaling$age_up_lim[x],by=2.5))-1 ))
# with repetitions
immigr_scaling_reps <- unlist(lapply( immigr_scaling$age_num, 
                                      function(x) rep(immigr_scaling$scaling_fact[x],rep_immigr_scale[x])))
# scaling?
exp_series <- rep(0,length(0:joint_CoB_UK_params$max_t))
flag_imm_scaling=T
if (flag_imm_scaling) {
  scale_start_yr <- 1990
  exp_series <- c(rep(0,length(0:(scale_start_yr-joint_CoB_UK_params$data_start_year))),
    rep(1,length((
      scale_start_yr-joint_CoB_UK_params$data_start_year+1):joint_CoB_UK_params$max_t)) )
  message(paste0("scaling up immigration flows from ",scale_start_yr))
}

# aggreate forcing functions into as few as poss

# volume inflows: total immigrants
joint_CoB_UK_params$fcn_inflow_total_volumes <- lapply(1:joint_CoB_UK_params$n_age, function(x)
  approxfun(x=0:joint_CoB_UK_params$max_t,
            y=joint_CoB_UK_params$tot_imm*joint_CoB_UK_params$forcing_immigr_tot_prop_lastval(
              0:joint_CoB_UK_params$max_t)*fcn_dyn_agedistrib[[x]](0:joint_CoB_UK_params$max_t)*(
                immigr_scaling_reps[[x]]^exp_series),
            rule = 2    ) )

# generate matrix
mm <- lapply(1:length(joint_CoB_UK_params$fcn_inflow_total_volumes), function(x)
  joint_CoB_UK_params$fcn_inflow_total_volumes[[x]](
    0:joint_CoB_UK_params$max_t)) %>% bind_cols() %>% as.matrix()
colnames(mm) <- c()
joint_CoB_UK_params$m_inflow_total_volumes <- mm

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
