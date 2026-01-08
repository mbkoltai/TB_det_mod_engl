# joint_CoB_UK_params$m_CoB_agestruct m_inflow_total_volumes

# add forcing functions to params
# forcing fcn for age distrib of immigr flows

# if (!exists("dyn_age_distrib") & joint_CoB_UK_params$flag_dyn_agestruct) {
  
joint_CoB_UK_params$dyn_age_distrib <- lapply(
    unique(read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv")$EntryYear), 
          function(yy) data.frame(year=yy,
                age_group=1:with(joint_CoB_UK_params,max_agelim/age_resol),
        age_share=unlist(lapply(1:length(unique(joint_CoB_UK_params$immigr_agedistrib_aggr$agegroup)), 
                    function(n_age) rep(
                       ( read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
                              filter(Country %in% joint_CoB_UK_params$sel_eth_group) %>%
                          mutate(value=I0*age_share) %>%
                            group_by(EntryYear,agegroup) %>% 
                            summarise(value=sum(value)) %>%
                            group_by(EntryYear) %>% 
                            mutate(age_share=value/sum(value)) %>%
                            filter(EntryYear %in% yy) )$age_share[n_age],
            joint_CoB_UK_params$age_rep_struct[n_age])/joint_CoB_UK_params$age_rep_struct[n_age] )) ) ) %>%
    bind_rows()
# }

# proprtional longterm immigrants
joint_CoB_UK_params$LT_prop <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(Country %in% joint_CoB_UK_params$sel_eth_group) %>%
  group_by(EntryYear,agegroup) %>%
  summarise(prop_LT=sum(longterm_imm)/sum(longterm_imm+shortterm_imm)) %>%
  mutate(n_agegroup=as.numeric(factor(unique(agegroup)))) %>%
  filter(EntryYear<=2016)

# forcing function for age distribution (values are proportions of total inflows)
joint_CoB_UK_params$fcn_dyn_agedistrib <- lapply(unique(joint_CoB_UK_params$dyn_age_distrib$age_group), 
            function(x) approxfun(
              x=joint_CoB_UK_params$dyn_age_distrib$year[
                joint_CoB_UK_params$dyn_age_distrib$age_group %in% x]-(
                  joint_CoB_UK_params$last_yr-joint_CoB_UK_params$max_t),
              y=joint_CoB_UK_params$dyn_age_distrib$age_share[
                joint_CoB_UK_params$dyn_age_distrib$age_group %in% x], rule=2) )
# joint_CoB_UK_params$dyn_age_dist <- T

# trend of proportion long-term
# forcing function for proportion of longterm immigrants
joint_CoB_UK_params$prop_LT_tspan <- joint_CoB_UK_params$LT_prop$EntryYear[
  joint_CoB_UK_params$LT_prop$n_agegroup %in% 1] - joint_CoB_UK_params$imm_data_start_year
# LT proportion
joint_CoB_UK_params$forcing_LT_prop <- lapply(unlist(lapply(unique(joint_CoB_UK_params$LT_prop$n_agegroup), 
                    function(x) rep(x, joint_CoB_UK_params$age_rep_struct[x] ))), function(n_age)
                        approxfun( x=joint_CoB_UK_params$prop_LT_tspan,
                        y=joint_CoB_UK_params$LT_prop$prop_LT[
                          joint_CoB_UK_params$LT_prop$n_agegroup %in% n_age], rule=2) )
# smoothing
joint_CoB_UK_params$forcing_prop_LT_smooth <- lapply(
  1:length(joint_CoB_UK_params$forcing_LT_prop), 
  function(n_age) approxfun(
    x=joint_CoB_UK_params$prop_LT_tspan,
    y=smooth(joint_CoB_UK_params$forcing_LT_prop[[n_age]](joint_CoB_UK_params$prop_LT_tspan)),
    rule=2) )

# joint_CoB_UK_params$forcing_LT_prop <- forcing_prop_LT_smooth
# joint_CoB_UK_params$dyn_prop_LT <- T
# matrix of values
# plot(1975:2020,joint_CoB_UK_params$forcing_LT_prop[[1]](0:45),
#      type="b",ylim=c(0,1))
# lapply(2:36, function(x) points(1975:2020,joint_CoB_UK_params$forcing_LT_prop[[x]](0:45),
#      type="b",ylim=c(0,1),col="blue"))
joint_CoB_UK_params$m_forcing_LT_prop <- lapply(
  1:length(joint_CoB_UK_params$forcing_prop_LT_smooth), function(x)
    joint_CoB_UK_params$forcing_prop_LT_smooth[[x]](0:joint_CoB_UK_params$max_t) ) %>%
  bind_cols() %>% as.matrix(); colnames(joint_CoB_UK_params$m_forcing_LT_prop) <- c()

joint_CoB_UK_params$m_fast_emigr_exps <- matrix(0,nrow = joint_CoB_UK_params$max_t+1,
                                                ncol = joint_CoB_UK_params$n_age*2)
for (k_t in (joint_CoB_UK_params$t_emigr_data_start):(joint_CoB_UK_params$max_t+1)) {
  joint_CoB_UK_params$m_fast_emigr_exps[k_t,] <- (
    -rep(1-joint_CoB_UK_params$m_forcing_LT_prop[k_t,]^(1/joint_CoB_UK_params$fast_emigr_dur),2))
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# trend of total immigration (forcing)

# if we want years before 1975, we don't have data on this.
# these yrs need to be pre-pended to joint_CoB_UK_params$norm_total_immigr_array
# either assuming it was the same before 1975, or rising 
if (with(joint_CoB_UK_params,imm_data_start_year>imm_flow_sim_start_yr)) {

  if (joint_CoB_UK_params$assumed_imm_flow[joint_CoB_UK_params$sel_eth_group] %in% "same") {
  prepend_imm <- with(joint_CoB_UK_params,
        rep(as.numeric(norm_total_immigr_array[1]),length(imm_flow_sim_start_yr:
                        (as.numeric(names(norm_total_immigr_array))[1]-1)))) 
  } else {
    # gradual increase
    prepend_imm <- head(with(joint_CoB_UK_params,
                    seq.default(0,as.numeric(norm_total_immigr_array[1]),
                      length.out=length(imm_flow_sim_start_yr:
                        as.numeric(names(norm_total_immigr_array))[1]) )),-1)
    
  if (joint_CoB_UK_params$assumed_imm_flow[joint_CoB_UK_params$sel_eth_group] %in% "zero") {
    prepend_imm <- rep(0,length(prepend_imm))
  }
    
  }
  
  names(prepend_imm) <- with(joint_CoB_UK_params,imm_flow_sim_start_yr:
                            (as.numeric(names(norm_total_immigr_array)[1])-1))
  
  joint_CoB_UK_params$norm_total_immigr_array <- c(prepend_imm,
                                    joint_CoB_UK_params$norm_total_immigr_array)
  rm(prepend_imm)
  
}

joint_CoB_UK_params$forcing_immigr_tot_prop_lastval <- approxfun(
  x=0:(length(joint_CoB_UK_params$norm_total_immigr_array)-1), 
  y=joint_CoB_UK_params$norm_total_immigr_array, rule=2)

# rep( ifelse(T,india_total_immigr[1],0),  # before 1975: 0 or last value?
# length.out=length(
# (joint_CoB_UK_params$last_yr-joint_CoB_UK_params$max_t):(joint_CoB_UK_params$imm_data_start_year-1)) )

# there is immigration from countries other than the main one, scaling factors for that
joint_CoB_UK_params$immigr_scaling <- read_csv(
  file="data/demogr_migration_data/immigr_other_cntrs_scaling.csv") %>%
  filter(grepl(gsub("_","-",joint_CoB_UK_params$sel_eth_group), Ethnicity)) %>%
  mutate(Ethnicity=gsub("-","_",Ethnicity),
         age_num=as.numeric(factor(agegroup)),
         age_low_lim=c(0,seq.default(15,75,by=10))[age_num],
         age_up_lim=c(seq.default(15,75,by=10),90)[age_num])

# how many times to repeat?
# rep_immigr_scale <- unlist(lapply(joint_CoB_UK_params$immigr_scaling$age_num, function(x) 
#   length(seq.default(joint_CoB_UK_params$immigr_scaling$age_low_lim[x],
#                      joint_CoB_UK_params$immigr_scaling$age_up_lim[x],by=2.5))-1 ))
# with repetitions
joint_CoB_UK_params$immigr_scaling_reps <- unlist(lapply( joint_CoB_UK_params$immigr_scaling$age_num, 
                    function(x) rep(joint_CoB_UK_params$immigr_scaling$scaling_fact[x],
                                    joint_CoB_UK_params$age_rep_struct[x])))
# scaling?
joint_CoB_UK_params$exp_series <- rep(0,length(0:joint_CoB_UK_params$max_t))
# joint_CoB_UK_params$flag_imm_scaling=T
if (joint_CoB_UK_params$flag_imm_scaling) {
  # joint_CoB_UK_params$scale_start_yr <- 1990
  joint_CoB_UK_params$exp_series <- c(rep(0,
      length(0:(joint_CoB_UK_params$scale_start_yr-joint_CoB_UK_params$imm_data_start_year))),
                  rep(1,length( 
    (joint_CoB_UK_params$scale_start_yr-joint_CoB_UK_params$imm_data_start_year+1):joint_CoB_UK_params$max_t)) )
  message(paste0("scaling up immigration flows from ",joint_CoB_UK_params$scale_start_yr))
}

# aggregate forcing functions into as few as poss

# volume inflows: total immigrants
joint_CoB_UK_params$fcn_inflow_total_volumes <- lapply(
  1:joint_CoB_UK_params$n_age, function(x)
  approxfun(x=0:joint_CoB_UK_params$max_t,
            y=joint_CoB_UK_params$tot_imm*joint_CoB_UK_params$forcing_immigr_tot_prop_lastval(
              0:joint_CoB_UK_params$max_t)*joint_CoB_UK_params$fcn_dyn_agedistrib[[x]](
                0:joint_CoB_UK_params$max_t)*(
                  joint_CoB_UK_params$immigr_scaling_reps[[x]]^joint_CoB_UK_params$exp_series), 
            rule=2 ) )

# generate matrix
joint_CoB_UK_params$m_inflow_total_volumes <- lapply(
  1:length(joint_CoB_UK_params$fcn_inflow_total_volumes), function(x)
    joint_CoB_UK_params$fcn_inflow_total_volumes[[x]](
      0:joint_CoB_UK_params$max_t)) %>% bind_cols() %>% as.matrix()
colnames(joint_CoB_UK_params$m_inflow_total_volumes) <- c()

# clean out unused functions
joint_CoB_UK_params$fcn_dyn_agedistrib <- NULL
joint_CoB_UK_params$forcing_LT_prop <- NULL
joint_CoB_UK_params$forcing_prop_LT_smooth <- NULL
joint_CoB_UK_params$forcing_immigr_tot_prop_lastval <- NULL
joint_CoB_UK_params$fcn_inflow_total_volumes <- NULL

#
# rm(customfiltered20240117_T15_55_27Z)
# joint_CoB_UK_params$matr_CoB_agestruct <- matr_CoB_agestruct; rm(matr_CoB_agestruct)
# joint_CoB_UK_params$matr_CoB_deaths_by_age <- matr_CoB_deaths_by_age; rm(matr_CoB_deaths_by_age)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOTS

# plot
if (F) {
  joint_CoB_UK_params$dyn_age_distrib %>% rowwise() %>%
    mutate(age_dec=paste0(10*(floor((age_group-1)/4)+c(0,1)),collapse="-"),
           agegr_ind=((age_group-1) %% 4)+1,
           age=age_group*2.5) %>%
ggplot(aes(x=year,y=age_share*100,color=factor(agegr_ind),group=agegr_ind)) + 
    geom_line(linetype="dashed") + facet_wrap(~age_dec,scales="free_y") + 
    labs(color="age brackets within 10yr band") +
    scale_y_continuous(limits=c(0,NA)) + xlab("") + ylab("% pop") +
    theme_bw() + standard_theme 
} # scale_y_log10()


if (F) {
# plot time trend of immigr by agegroup
read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
    filter(!grepl("Chin",Country)) %>%
    group_by(EntryYear,agegroup,Country) %>% 
    summarise(longterm_imm=sum(longterm_imm),
              shortterm_imm=sum(shortterm_imm)) %>%
    mutate(tot=longterm_imm+shortterm_imm) %>%
    group_by(EntryYear,Country) %>% mutate(age_share=tot/sum(tot)) %>%
    pivot_longer(!c(agegroup,EntryYear,Country)) %>%
    filter(grepl("age",name) & EntryYear<2017) %>%
    mutate(value=ifelse(grepl("age",name),100,1)*value) %>%
ggplot(aes(x=EntryYear,y=value,color=Country,group=Country)) +
    geom_line() + geom_point() + facet_wrap(~agegroup,scales="free_y") + 
    # geom_hline(data=joint_CoB_UK_params$immigr_agedistrib_aggr %>% mutate(prop=100*total/sum(total)),
    #            aes(yintercept=prop)) +
    scale_y_continuous(limits=c(0,NA)) +
    xlab("") + ylab("% of total") + theme_bw() + standard_theme
  # save
  ggsave(paste0(folder_path,"age_distrib_dynamics.png"),
         width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# forcing function for LT prop in time 
# (aggregating visa categories, but not years)

if (F) {
  # shortterm/longterm proportion in time
read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
    filter(Country %in% "India") %>%
    group_by(EntryYear,agegroup) %>%
    mutate(prop_LT=sum(longterm_imm)/sum(longterm_imm+shortterm_imm),
           prop_LT=ifelse(grepl("Study",Visa),prop_LT,NA)) %>%
    filter(EntryYear<2018) %>%
    mutate(Visa=gsub("Agg","",Visa)) %>%
ggplot(aes(x=EntryYear,y=p,color=Visa)) +
    geom_line() + geom_point() + facet_wrap(~agegroup,scales="free_y") + 
    geom_line(aes(x=EntryYear,y=prop_LT,group=Visa),color="grey") +
    geom_point(aes(x=EntryYear,y=prop_LT,group=Visa),color="black") +
    scale_y_continuous(limits=c(0,NA)) + # scale_x_continuous(limits = c(2004,2018)) + 
    ggtitle(joint_CoB_UK_params$sel_eth_group) + labs(color="") +
    xlab("") + ylab("proportion long-term (1=100%)") + 
    theme_bw() + joint_CoB_UK_params$standard_theme 
  # +     theme(axis.text.x=element_text(angle=0))
  # save
  ggsave(paste0("output/ODEs/time_since_immigr/model_inputs/",
                joint_CoB_UK_params$sel_eth_group,"_prop_LT_dynamics_byvisatype.png"), 
         width=44,height=22,units="cm")
}

if (F) {
bind_rows(
  lapply(1:length(joint_CoB_UK_params$forcing_prop_LT_smooth), 
                   function(n_age) data.frame(year=2000:2019,n_age=n_age,
          smooth=joint_CoB_UK_params$forcing_prop_LT_smooth[[n_age]]((2000:2019)-
    joint_CoB_UK_params$imm_data_start_year)) )) %>%
    pivot_longer(!c(year,n_age)) %>%
    mutate(age_5yr=(1+floor((n_age-1)/2))*5) %>%
ggplot(aes(x=year,y=value,color=factor(n_age %% 2),linetype=factor(n_age %% 2))) + 
    geom_line(linewidth=1.5) + facet_wrap(~age_5yr) + 
    labs(color="2.5 yr bracket within 5yr",linetype="2.5 yr bracket within 5yr") +
    ylab("proportion long-term") + theme_bw() + standard_theme
  # save
  ggsave(paste0("output/inflow_progr_immigr/model_inputs/",
                joint_CoB_UK_params$sel_eth_group,"_prop_LT_dynamics_smooth.png"),
         width=44,height=22,units="cm")
  
  # approx_dir=forcing_prop_LT[[n_age]]((2000:2019)-
  #      joint_CoB_UK_params$imm_data_start_year),
  
}

# total immigration (from India) in 2019
# tot_immigr_india_2019 <- sum(
#   unique((read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
#             filter(grepl("India",Country) & EntryYear==2019))$I0))

# age distrib of immigrants
# stat_age_distr=F
# if (stat_age_distr) {
# age_distr <- unlist(lapply(1:nrow(joint_CoB_UK_params$immigr_agedistrib_aggr), function(x)
#    rep( joint_CoB_UK_params$immigr_agedistrib_aggr$total[x]/(
#           sum(joint_CoB_UK_params$immigr_agedistrib_aggr$total)),
#        c(3,rep(2,6),3)[x])/c(3,rep(2,6),3)[x] ) )
# }

# exponents for fast emigr
# fcn_exp_fast_emigr <- function(time) {
#   if (time<min(prop_LT_tspan)) {time=min(prop_LT_tspan)} 
#   if (time>max(prop_LT_tspan)) {time=max(prop_LT_tspan)} 
# output <- rep(log(unlist(lapply(1:joint_CoB_UK_params$n_age, function(x) 
#    joint_CoB_UK_params$forcing_LT_prop[[x]](time))) )/joint_CoB_UK_params$fast_emigr_dur,
#     joint_CoB_UK_params$fast_emigr_dur/joint_CoB_UK_params$age_resol) 
# return(output)
# }
