# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# 
# ETS_time_since_entry_imm
# l_data$l_ets_plot_multi_cntr$India$df_ets_plot
# 
# unique(ETS_time_since_entry_imm$eth)
# 
# xx <- ETS_time_since_entry_imm %>%
#   uncount(2,.id = "id") %>% 
#   mutate(n=n/2,
#          age_split=age+(1-id)*0.5+1,
#          age_br=ceiling(age_split/2.5)) %>%
#    group_by(year,eth,timesinceent,age_br) %>%
#    summarise(n=sum(n),
#             age=mean(unique(age))) %>%
#   mutate(n=ifelse(age %% 2==0,ceiling(n),floor(n))) %>%
#   arrange(eth,year,age_br,age,timesinceent,n) %>%
#   mutate(age=)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# data by ethnicity and CoB (UK/nonUK)

England_totals_by_ethn_uk_foreign_born_2002_2023 <- read_csv(
  "data/Tuberculosis_in_England_data/England_totals_by_ethn_uk_foreign_born_2002_2023.csv")

England_totals_by_ethn_uk_foreign_born_2002_2023 %>%
  filter(grepl("Pakist|Indian|Bangl|Black-Afric",`Ethnic group`) ) %>% # # & UK_born==F
  ggplot(aes(x=Year,y=number,group=UK_born,color=UK_born)) +
  facet_wrap(~`Ethnic group`,scale="free_y") +
  geom_line() + geom_point() +
  annotate("rect",xmin=2010,xmax=2013,ymin=-Inf,ymax=Inf,fill="red",alpha=0.2) +
  scale_x_continuous(breaks=seq.default(2002,2023,2)) +
  scale_y_continuous(limits=c(0,NA)) + 
  xlab("") + ylab("number of TB notifications") +
  theme_bw() + l_params$joint$standard_theme
if (F) {
  paste0("data/Tuberculosis_in_England_data/four_ethns_uk_for_born_2002_2023.pdf") %>% 
    ggsave(width=48,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# by UKHSA region
total_numbers_by_UKHSA_regions_2000_2023 <- read_csv(
  "data/Tuberculosis_in_England_data/total_numbers_by_UKHSA_regions_2000_2023.csv" )

# "number of notifications", "rate per 100,000", "lower CI", "upper CI"
with(list(v_typ=c("number of notifications","rate per 100,000","lower CI","upper CI")), 
total_numbers_by_UKHSA_regions_2000_2023 %>%
  pivot_longer(!Year) %>%
  mutate(var_type=map_chr(name, function(nm) {
    matched <- v_typ[str_detect(nm,v_typ)]
    if (length(matched)) matched[1] else NA_character_ }) ) ) %>%
  rowwise() %>%
 mutate(region=gsub(paste0(" ",var_type),"",name)) %>%
  select(!name) %>%
  pivot_wider(names_from=var_type) %>%
ggplot(aes(x=Year,y=`number of notifications`)) + 
  facet_wrap(~region,scales="free_y") + #  expand_limits(y=1e3) +
  geom_line() + 
  annotate("rect",xmin=2010,xmax=2012,ymin=-Inf,ymax=Inf,
           fill="red",alpha=0.2) +
  scale_x_continuous(breaks=seq.default(2000,2023,2)) +
  scale_y_continuous(limits=c(0,NA)) + 
  xlab("") + ylab("TB notifications (all cases)") +
  theme_bw() + l_params$joint$standard_theme
if (F) {
  paste0("data/Tuberculosis_in_England_data/totals_ukhsa_regions_2002_2023.pdf") %>% 
    ggsave(width=33,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ukhsa regions, foreign vs uk born

with(list(v_typ=c("number of notifications","rate per 100,000","lower CI","upper CI")), 
     read_csv("data/Tuberculosis_in_England_data/totals_ukhsa_region_uk_for_born.csv") %>%
       pivot_longer(!Year) %>%
       mutate(
         var_type=map_chr(name, function(nm) {
            matched <- v_typ[str_detect(nm,v_typ)]
            if (length(matched)) matched[1] else NA_character_ }),
         uk_born=ifelse(grepl("Non-UK",name),"Non-UK born","UK born") ) ) %>%
  rowwise() %>%
  mutate(region=gsub(paste0(uk_born," "),"",gsub(paste0(" ",var_type),"",name)) ) %>%
  select(!name) %>%
  pivot_wider(names_from=var_type) %>%
ggplot(aes(x=Year,y=`number of notifications`,group=uk_born,color=uk_born)) + 
  facet_wrap(~region,scales="free_y") + #  expand_limits(y=1e3) +
  geom_line() + 
  annotate("rect",xmin=2010,xmax=2012,ymin=-Inf,ymax=Inf,fill="red",alpha=0.2) +
  geom_vline(xintercept = 2020,linewidth=1/2,alpha=1/2) +
  scale_x_continuous(breaks=seq.default(2000,2023,2)) +
  scale_y_continuous(limits=c(0,NA)) + labs(color="") +
  xlab("") + ylab("TB notifications (all cases)") +
  theme_bw() + l_params$joint$standard_theme +
  theme(legend.position = "top")
if (F) {
  paste0("data/Tuberculosis_in_England_data/totals_ukhsa_regions_uk_nonuk_born_2002_2023.pdf") %>% 
    ggsave(width=33,height=20,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# foreign-born totals by country

with(list(df_plot=read_csv(
  "data/Tuberculosis_in_England_data/foreign_born_totals_by_cntr_2000_2023.csv") %>%
  select(!contains("percent")) %>%
  pivot_longer(!Year,names_to="CoB") %>%
  filter(!CoB %in% "Total") %>%
  mutate(CoB=gsub(" \\(number\\)","",CoB),
        cont=countrycode(CoB,origin="country.name",destination="continent"),
        CoB_cont=paste0(CoB," (",substr(cont,1,3),")") ) %>%
  arrange(cont, CoB) %>%  # order first by continent, then country
  mutate(CoB_cont=factor(CoB_cont, levels=unique(CoB_cont)),
         CoB=factor(CoB,levels=unique(CoB) ) ) ),
  df_plot %>%
ggplot(aes(x=Year,y=value,color=cont)) + # ,group=CoB,color=CoB
  facet_wrap(~CoB,scale="free_y",ncol=7) + expand_limits(y=300) +
  geom_line() + 
  geom_point(data=df_plot %>% filter(Year %in% c(2006,2010,2020)) ) +
  geom_hline(yintercept = 300,linewidth=1/2,alpha=1/2,linetype="dashed") +
  # annotate("rect",xmin=2010,xmax=2012,ymin=-Inf,ymax=Inf,fill="red",alpha=0.2) +
  # geom_vline(xintercept=c(2006,2010,2020),linewidth=1/2,alpha=1/2,linetype="dashed") +
  scale_x_continuous(breaks=seq.default(2000,2023,4)) +
  scale_y_continuous(limits=c(0,NA)) + labs(color="") +
  xlab("") + ylab("TB notifications (foreign born)") +
  theme_bw() + l_params$joint$standard_theme +
  theme(legend.position="top") )
if (F) {
  paste0("data/Tuberculosis_in_England_data/nonuk_born_by_cntr_2002_2023.pdf") %>% 
    ggsave(width=44,height=20,units="cm")
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Migrant Journey by country
# "background/GOVUK_UKHSA_reports/migrant-journey-detailed-datasets.xlsx"

# End of year leave category and immigration status by year of initial grant and leave type - dataset

read_csv(
  "data/demogr_migration_data/MigrantJourney/migrant-journey-detailed-datasets-2024_MJ_D01.csv",skip=1) %>%
  filter(Nationality %in% c("India","Bangladesh","Pakistan") |
           grepl("Sub-Saharan",Region) ) %>%
  filter( `Years into journey` %in% "00 to 01 years" & 
           `Year of initial leave`==Year)  %>%
  group_by(Nationality,`Year of initial leave`,Region) %>%
  summarise(year_imm=as.numeric(unique(`Year of initial leave`)),
            value=sum(Journeys,na.rm = T)) %>%
  ungroup() %>%
  mutate(cont=countrycode(Nationality,origin="country.name",destination="continent"),
         Nationality=ifelse(grepl("Congo \\(Democratic Republic\\)",Nationality),"DRC",Nationality),
         eth=ifelse(grepl("Sahar",Region),"SSA",fcn_shorten_geogr_names(Nationality))) %>%
  group_by(eth,year_imm) %>%
  summarise(value=sum(value),cont=unique(cont)) %>%
  # filter(max(value)>1e3) %>%
ggplot(aes(x=year_imm,y=value/1e3,color=cont)) + 
  facet_wrap(~eth,scale="free_y") + 
  expand_limits(y=100) + geom_hline(yintercept=100,alpha=1/2,linetype="dashed") +
  geom_line() + geom_point() +
  scale_x_continuous(breaks=seq.default(2004,2024,2)) +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("") + ylab("thousand immigrants") + labs(color="") +
  theme_bw() + l_params$joint$standard_theme
if (F) {
  paste0("data/demogr_migration_data/MigrantJourney/immigr_by_4eth.pdf") %>% 
    ggsave(width=48,height=22,units="cm")
  }

# by 4 eths and continents
read_csv(
  "data/demogr_migration_data/MigrantJourney/migrant-journey-detailed-datasets-2024_MJ_D01.csv",skip=1) %>%
  # filter(Nationality %in% c("India","Bangladesh","Pakistan") |
  #          grepl("Sub-Saharan",Region) ) %>%
  filter( `Years into journey` %in% "00 to 01 years" & 
            `Year of initial leave`==Year)  %>%
  group_by(Nationality,`Year of initial leave`,Region) %>%
  summarise(year_imm=as.numeric(unique(`Year of initial leave`)),
            value=sum(Journeys,na.rm = T)) %>%
  ungroup() %>%
  mutate(cont=countrycode(Nationality,origin="country.name",destination="continent"),
         Nationality=ifelse(grepl("Congo \\(Democratic Republic\\)",Nationality),"DRC",Nationality),
         eth=case_when(grepl("Sahar",Region) ~ Region,
                       grepl("India|Pakistan|Banglad",Nationality) ~ Nationality,
                       .default = cont)) %>%
  group_by(eth,year_imm) %>%
  summarise(value=sum(value),cont=unique(cont)) %>%
  filter(!is.na(eth)) %>%
ggplot(aes(x=year_imm,y=value/1e3,color=cont)) + 
  facet_wrap(~eth,scale="free_y") + 
  expand_limits(y=100) + geom_hline(yintercept=100,alpha=1/2,linetype="dashed") +
  geom_line() + geom_point() +
  scale_x_continuous(breaks=seq.default(2004,2024,2)) +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("") + ylab("thousand immigrants") + labs(color="") +
  theme_bw() + l_params$joint$standard_theme
if (F) {
  paste0("data/demogr_migration_data/MigrantJourney/immigr_conts_4eths.pdf") %>% 
    ggsave(width=48,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# compare case #s and immigr flows

l_data$case_by_cntr_2000_2023 <- read_csv(
  "data/Tuberculosis_in_England_data/foreign_born_totals_by_cntr_2000_2023.csv") %>%
  select(!contains("percent")) %>%
  pivot_longer(!Year,names_to="CoB") %>%
  filter(!CoB %in% "Total") %>%
  mutate(CoB=gsub(" \\(number\\)","",CoB),
        CoB=gsub("Srilanka","Sri Lanka",CoB),
        cont=countrycode(CoB,origin="country.name",destination="continent"),
        CoB_cont=paste0(CoB," (",substr(cont,1,5),")") ) %>%
  arrange(cont, CoB) %>%  # order first by continent, then country
  mutate(CoB_cont=factor(CoB_cont, levels=unique(CoB_cont)),
         CoB=factor(CoB,levels=unique(CoB) ) )

l_data$migr_journ <- read_csv(
  "data/demogr_migration_data/MigrantJourney/migrant-journey-detailed-datasets-2024_MJ_D01.csv",skip=1) %>%
  filter( `Years into journey` %in% "00 to 01 years" & 
           `Year of initial leave`==Year)  %>%
  group_by(Nationality,`Year of initial leave`,Region) %>%
  summarise(year_imm=as.numeric(unique(`Year of initial leave`)),
            value=sum(Journeys,na.rm=T)) %>%
  ungroup() %>%
  mutate(cont=countrycode(Nationality,origin="country.name",destination="continent")) %>%
  group_by(Nationality,year_imm) %>%
  summarise(value=sum(value),cont=unique(cont)) %>%
  filter(!is.na(cont))

# plot
left_join(
  l_data$case_by_cntr_2000_2023 %>% filter(!is.na(cont)), # CoB
  l_data$migr_journ %>% rename(CoB=Nationality,Year=year_imm,value_imm=value)
  ) %>%
  pivot_longer(c(value,value_imm),names_to="type") %>%
  mutate(type=ifelse(grepl("imm",type),"immigr","TB case") # (hundred)
         # value=ifelse(grepl("imm",type),value/100,value)
         ) %>%
  filter(!grepl("Europ",cont)) %>%
  group_by(CoB,type) %>%
  mutate(norm_val=value/max(value,na.rm=T)) %>%
ggplot(aes(x=Year,y=norm_val,group=type,color=type)) + 
  facet_wrap(~CoB_cont,scale="free_y") +
  geom_line() + labs(color="") +
  xlab("") + ylab("value normalised by max.") +
  scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + l_params$joint$standard_theme + 
  theme(legend.position="top")
if (F) {
  paste0("data/Tuberculosis_in_England_data/immigr_vs_TB_cases_norm_by_cntr.pdf") %>% 
    ggsave(width=48,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot ETS data (grouped into 5-yr brackets)

local({
  sel_var=c("age","n_t_5yr")[2]; save_flag=T
p_ets <- with(l_data,
  lapply(names(l_ets_plot_multi_cntr), function(x)
    l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
      mutate(eth=x)) %>% bind_rows() %>%
      group_by(eth,year,!!sym(sel_var)) %>%
      summarise(value=sum(value,na.rm=T)) %>%
    mutate(eth=gsub("_","-",eth),
           eth=gsub("-Africa","\nAfrica",eth)) %>%
  # bind_rows() %>%
ggplot(aes(x=get(sel_var),y=value,group=1)) + 
  facet_grid(eth~year,scales = "free_y") +
  geom_point(alpha=1/5) + geom_line() +
  xlab(ifelse(grepl("age",sel_var),"","time-since-entry")) + 
  ylab("number of cases") + 
  theme_bw() + joint_CoB_UK_params$standard_theme) + 
  theme(strip.text = element_text(size=20))
if (grepl("age",sel_var)) {
  p_ets <- p_ets + scale_x_discrete(breaks=show_every_nth(n=4))
}
if (save_flag) {
  paste0("output/ETS_plots/n_case_by_",sel_var,".pdf") %>% 
    ggsave(width=48,height=22,units="cm") }
p_ets
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT w/o aggregation

local({
max_val=50; # sel_eth="India"; 
save_flag=T
  
  sel_yrs=c(2006,2008,2010,2012,2014,2016,2018)
  df_plot <- lapply(names(l_data$l_ets_plot_multi_cntr), 
  function(x) l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
    mutate(eth=x) ) %>% bind_rows() %>%
    # l_data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
    mutate(n_t_5yr=ifelse(n_t_5yr>=max_val,paste0(max_val,"+"),as.character(n_t_5yr)),
           n_t_5yr=factor(n_t_5yr,
      levels=paste0((1:(max_val/5))*5,c(rep("",(max_val-1)/5),"+")))) %>%
    group_by(eth,year,age,n_t_5yr) %>%
    summarise(value=sum(value,na.rm = T)) %>%
    mutate(value=ifelse(value==0,NA,value))
  #
  p <- df_plot %>%
    filter(year %in% sel_yrs) %>%
    mutate(eth=fcn_shorten_geogr_names(eth)) %>%
  ggplot(aes(x=age,y=value,group=eth,color=eth)) +
    facet_grid(n_t_5yr~year,scale="free_y") +
    geom_line() + # 
    geom_point(alpha=2/3,size=1,shape=21) + 
    geom_point(data=df_plot %>% filter(year %in% sel_yrs) %>%
        mutate(value=40), color=NA) +
    scale_x_discrete(breaks=show_every_nth(n=3)) +
    scale_y_continuous(limits=c(0,NA)) + # , expand = expansion(mult = c(0, 0.1))
    xlab("") + ylab("number of cases") + labs(color="") +
    theme_bw() + joint_CoB_UK_params$standard_theme 
    # + theme(axis.text.y=element_text(size=12))
  # 
  if (save_flag) {
    paste0("output/ETS_plots/n_case_year_TSE_","aggregfrom",max_val,".pdf") %>% # sel_eth,
      ggsave(width=44,height=34,units="cm") }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# evaluate LHS run


load(with(list(x_pars=paste0(
  "pF0.5_sigmaF0.75_slowprogr0.13_cobtrendcoeff0.5_uktrendcoeff0.5_cobtrendyr2007_uktrendyr2008_",
  "foicobIND0.00055_foicobPAK0.00055_foicobBGD0.00055_foicobSSA0.00055_",
  "foiukIND0.00055_foiukPAK0.00055_foiukBGD0.00055_foiukSSA0.00055")),
    paste0("output/inflow_progr_immigr/LHS/",x_pars,".Rdata") ) )

l_lhs$param_samples_long <- l_lhs$param_samples %>%
  mutate(top_1pt_LLH=post_LLH>=quantile(post_LLH,probs=0.99)) %>%
  # select(!post_LLH) %>%
  pivot_longer(cols=!c(top_1pt_LLH,post_LLH),
    names_to="parameter",values_to="value")

# distrib of probabs
hist(unlist(lapply(l_lhs$param_samples$post_LLH, \(x) x[x>-80e3])))

# histograms
# left_join(
# l_lhs$param_info %>% rename(parameter=name)) %>%
# mutate(trans_val=ifelse(grepl("log",type),log(value),value))
l_lhs$df_p_vals <- l_lhs$param_samples_long %>% 
    group_by(parameter) %>% 
    summarise(p_value=wilcox.test(value ~ top_1pt_LLH)$p.value,
              y_pos_pval=quantile(value,probs=0.95),
              y_pos_mean_sel=fcn_signif_small_vals(mean(value[top_1pt_LLH]),n_sig=2),
              y_pos_mean_all=fcn_signif_small_vals(mean(value),n_sig=2)) %>%
    mutate(label=paste0("p=", signif(p_value,3)))

# PLOT
l_lhs$param_samples_long %>%
ggplot(aes(x=top_1pt_LLH,y=value,group=top_1pt_LLH,color=top_1pt_LLH)) +
  # geom_violin(trim = F,alpha=0.4) +
  geom_boxplot(width=1/3,alpha=2/3) +
  geom_text(data=l_lhs$df_p_vals %>% filter(p_value<0.01),
    aes(x=1.5,y=y_pos_pval, label=label), inherit.aes=F) + # ,color="red"
  geom_text(data=l_lhs$df_p_vals %>% filter(p_value<0.01),
    aes(x=1,y=y_pos_mean_all, label=y_pos_mean_all),size=3,inherit.aes=F) +
  geom_text(data=l_lhs$df_p_vals %>% filter(p_value<0.01),
    aes(x=2,y=y_pos_mean_sel, label=y_pos_mean_sel),size=3,inherit.aes=F) +
  facet_wrap(~parameter, scales="free") + 
  xlab("") + theme_bw() # + l_params$joint$standard_theme 
# SAVE
if (F) {
  paste0("output/inflow_progr_immigr/LHS/boxplots.pdf") %>% 
      ggsave(width=40,height=20,units="cm")
}


# pairwise plots
pairs.panels(
  l_lhs$param_samples %>%
  filter(post_LLH>=quantile(post_LLH,probs=0.99)) %>%
  setNames(fcn_shorten_geogr_names(your_string=colnames(l_lhs$param_samples))) %>%
  select(!post_LLH),
  method="pearson", # correlation method
  hist.col="lightgrey",cex.labels=1.3,
  density=T, # show density plots
  ellipses=T,cex.cor=2/3,cex=2/3,alpha=1/3)

# PRCC
library(sensitivity)
l_lhs$prcc_out <- pcc(X=l_lhs$param_samples %>% select(!post_LLH), y=l_lhs$param_samples$post_LLH, rank=T)
# plot
l_lhs$prcc_out$PRCC %>% rownames_to_column(var = "param") %>%
  rename(PRCC=original) %>%
ggplot(aes(x=reorder(param, PRCC), y=PRCC)) +
  geom_col(fill="steelblue") +
  geom_hline(yintercept = c(-0.1,0.1),color="red") +
  coord_flip() +  labs(x="Parameter", y="PRCC",title="Part Rank Corr coeffs") +
  theme_bw() + l_params$joint$standard_theme

# random forest (this takes forever)
# l_lhs$random_for_out <- randomForest(post_LLH ~ ., data = l_lhs$param_samples)



### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# contact matrix rescaling for immigrants

# load Prem matrices
load("data/contact_matr/contact_all.rdata")

# add two more columns ( -> splitting the last col into 3)
# nrow(cont_matr)<joint_CoB_UK_params$n_age | ncol(cont_matr)<joint_CoB_UK_params$n_age
l_data$l_cont_matr$UK <- fcn_add_extra_cols_cont_matr(
    cont_matr=fcn_double_resol_cont_matrix(contact_all$GBR),
    n_res=2)

# PLOT
with(joint_CoB_UK_params,
fcn_matrix_to_df(mat = l_data$l_cont_matr$UK) %>%
  mutate(norm_val=value/max(value)) %>%
ggplot(aes(factor(row*d_age),factor(col*d_age),fill=norm_val)) +
  # facet_wrap(~name,nrow = 2) +
  geom_tile(color="grey") +
  geom_text(aes(label=round(norm_val,2)),color="white",size=3.5) +
  scale_y_discrete(limits = rev(as.character((1:ncol(l_data$l_cont_matr$UK))*d_age)) ) +
  ggtitle(paste0("UK all contacts, max:",round(max(l_data$l_cont_matr$UK),1))) + 
  xlab("age (contactee)") + ylab("age (contactor)") + 
  theme_bw() )
# SAVE
if (F) {
paste0("output/cont_matr/contact_matr_uk.pdf") %>% 
      ggsave(width=40,height=20,units="cm")
}

# per capita (CONTACTEE) rate
# l_data$l_cont_matr$UK
# l_data$l_ONS_data$EW_2021_2.5yr_age_res$value
l_data$l_cont_matr$UK_per_cap <- with(l_data, t(t(l_cont_matr$UK)/
              l_ONS_data$EW_2021_2.5yr_age_res$value ))
# multiply by ethnic populs (scaled by ratio of totals)
l_data$l_cont_matr$immigrs <- with(l_data, 
  lapply(unique(l_ONS_data$ons_2021_ethn_age_ROB_2.5yr_res$ethn), function(x)
  t(t(l_cont_matr$UK_per_cap)*(l_ONS_data$ons_2021_ethn_age_ROB_2.5yr_res %>% 
    filter(grepl(x,ethn)))$value)*sum(l_ONS_data$EW_2021_2.5yr_age_res$value)/
            sum( (l_ONS_data$ons_2021_ethn_age_ROB_2.5yr_res %>% filter(grepl(x,ethn)))$value)  )
  )
names(l_data$l_cont_matr$immigrs) <- names(l_cntr_spec_params)

# assign
for (k_ct in names(l_data$l_cont_matr$immigrs)) {
  l_cntr_spec_params[[k_ct]]$cont_matr_uk <- l_data$l_cont_matr$immigrs[[k_ct]]
}

# plot ethn cont matrices
local({
  sel_var=c("value","norm_val")[2]
  save_flag=T
  if (grepl("norm",sel_var)) {
    m_norm <- 1} else { 
      m_norm <- l_data$l_cont_matr$UK }
  
p <- with(l_data$l_cont_matr, 
lapply(names(immigrs), function(x)
  fcn_matrix_to_df(mat = t(immigrs[[x]]/m_norm)) %>%
  mutate(ethn=x,norm_val=value/max(value),
         ethn_max_val=paste0(ethn," (",round(max(value),1),")") ) ) ) %>%
  bind_rows() %>%
ggplot(aes(x=factor(row*2.5),y=factor(col*2.5),fill=get(sel_var))) +
  facet_wrap(~ethn_max_val) + # ,nrow = 2
  geom_tile(color="grey") +
  geom_text(aes(label=round(get(sel_var),2)),color="white",size=2) +
  scale_x_discrete(breaks=show_every_nth(n=3)) + 
  scale_y_discrete(breaks=show_every_nth(n=3),
            limits=rev(as.character((1:ncol(l_data$l_cont_matr$UK))*2.5))) +
  xlab("age (contactee)") + ylab("age (contactor)") + 
  ggtitle(ifelse(grepl("norm",sel_var),"norm by max","norm by uk_all")) +
  theme_bw()
# SAVE
if (save_flag) {
paste0("output/cont_matr/contact_matr_uk_norm_by",
  ifelse(grepl("norm",sel_var),"max","uk_all"),".pdf") %>% 
      ggsave(width=40,height=20,units="cm")
}
p
})

# fcn_matrix_to_df(mat = t(l_data$l_cont_matr$UK)) %>%
# ggplot(aes(x=factor(row*2.5),y=factor(col*2.5),fill=value)) +
# #   facet_wrap(~ethn_max_val) + # ,nrow = 2
#   geom_tile(color="grey") +
#   geom_text(aes(label=round(value,1)),color="white",size=2) +
#   scale_x_discrete(breaks=show_every_nth(n=3)) + 
#   scale_y_discrete(breaks=show_every_nth(n=3),
#             limits=rev(as.character((1:ncol(l_data$l_cont_matr$UK))*2.5)))

# l_data$l_ONS_data$ons_2021_ethn_age_ROB_2.5yr_res <- with(l_data$l_ONS_data,
#   ons_2021_ethn_age_ROB_yrly_res %>%
#   mutate(age=ifelse(age>90,90,age) ) %>%
#   group_by(ethn,ROB,age) %>%
#   summarise(value=sum(value)) %>%
#   uncount(2,.id = "id") %>% 
#   mutate(value=value/2,
#          age_split=age+(1-id)*0.5,
#         age_br=ceiling(age_split/2.5)) %>%
#   group_by(ethn,ROB,age_br) %>%
#   summarise(value=sum(value)) )


  # l_data$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res <- read_csv(
  # "data/demogr_migration_data/ONS_demographics/custom-filtered-2025-02-14T14_28_01Z.csv") %>%

# l_data$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res <- l_data$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res %>%
#   select(!contains("Code")) %>% 
#   filter(grepl("outside",`Country of birth (UK) (3 categories)`) & 
#          grepl("India|Bang|Pakis|African: African",`Ethnic group (20 categories)`)) %>%
#   rename(ethn=`Ethnic group (20 categories)`,
#         age=`Age (91 categories)`,
#         ROB=`Country of birth (UK) (3 categories)`,
#         value=Observation) %>%
#   mutate(ROB="foreign-born",
#         age=as.numeric(factor(age,levels=unique(age))),
#     ethn=case_when(grepl("India",ethn) ~ "India",
#                    grepl("Bangl",ethn) ~ "Bangladesh",
#                    grepl("Africa",ethn) ~ "Sub_Saharan_Africa",
#                    grepl("Pak",ethn) ~ "Pakistan" ))

# ons data age structure
# l_data$l_ONS_data$ons_ethn_age_res <- with(l_data$l_ONS_data,
#       bind_rows(ons_2011_ethn_age_ROB %>% mutate(year=2011),
#                 ons_2021_ethn_age_ROB %>% mutate(year=2021))) %>%
#   filter(grepl("Ban|India|Pakis|Africa",Ethnicity) & 
#            grepl("foreign",ROB)) %>%
#   # mutate(subgroup1 = ifelse(grepl("85",as.character(agegroup)),1,1),
#   #        subgroup2 = ifelse(grepl("85",as.character(agegroup)),2,1),
#   #        subgroup_val=ifelse(grepl("85",as.character(agegroup)),value/2,value)
#   # ) %>% select(!value) %>%
#   # pivot_longer(c(subgroup1,subgroup2)) %>%
#   # mutate(new_age=case_when(
#   #   grepl("85",as.character(agegroup)) & name %in% "subgroup1" ~ "85-90",
#   #   grepl("85",as.character(agegroup)) & name %in% "subgroup2" ~ "90+",
#   #   .default=agegroup)) %>%
#   # group_by(Ethnicity,ROB,new_age) %>%
#   # summarise(value=unique(subgroup_val)) %>%
#   # rename(agegroup=new_age) %>%
#   uncount(2) %>%  # Duplicate each row, creating two rows for each agegroup
#   group_by(Ethnicity,year,agegroup) %>%
#   mutate(value=value/2,  # Split the value column in half
#          agegroup_plus=paste0(agegroup, "_",row_number())) %>%
#   group_by(Ethnicity,year) %>%
#   mutate(age_num=row_number(),
#          prop_pop=value/sum(value))
# # PLOT
# l_data$l_ONS_data$ons_ethn_age_res %>%
# ggplot(aes(x=age_num*2.5,y=prop_pop*100,color=factor(year),group=year)) + 
#   facet_wrap(~Ethnicity,scales="free_y") +
#   xlab("age") + ylab(c("thousand ppl","% pop")[2]) +
#   geom_line() + theme_bw()

# census_population_data_by_age_groups_national %>%
#   filter(Ethnicity %in% "All" & !(Age_Group %in% "All"))

# EW_age_by_single_year
# 
# l_data$l_ONS_data$EW_2021_2.5yr_age_res <- read_csv(paste0("data/demogr_migration_data/ONS_demographics/",
  # "TS007-2021-3-filtered-2025-01-23T17_56_40Z_age_by_single_year.csv")) %>%
  # group_by(`Age (101 categories) Code`) %>%
  # summarise(age=`Age (101 categories) Code`,value=Observation) %>%
  # select(!`Age (101 categories) Code`) %>%
  # mutate(age_cat=ifelse(age>=89,89,age)) %>%
  # group_by(age_cat) %>%
  # summarise(value=sum(value)) %>%
#   uncount(2,.id="a") %>%
#   mutate(value=value/2,
#          age=age_cat+a*0.5,
#          age_num=ceiling(age/2.5)) %>%
#   group_by(age_num) %>%
#   summarise(value=sum(value))
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# comparison of linear vs nonlinear

# source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# tic()
# xx$nonlin <- fcn_single_run_joint_alg_dde_model(
#   sel_eth = "India",
#   fit_params = l_singlerun_params[joint_CoB_UK_params$all_adj_params],
#   joint_pars = joint_CoB_UK_params,
#   list_cntr_spec_pars = l_cntr_spec_params,
#   nonlin_flag=T)
# toc()

xx <- list()
tic()
xx <- lapply(c(T,F), function(x_t_f)
  fcn_calc_joint_params_all_groups(
    joint_params=joint_CoB_UK_params,
    fit_params=l_singlerun_params,
    list_cntr_spec_params=l_cntr_spec_params,
    list_data=l_data, # l_ets_truncated, 
    flag_reshape=T,
    nonlin_flag = x_t_f)  )
toc()
names(xx) <- c("nonlin","lin")

# fcn_single_run_joint_alg_dde_model(
#  sel_eth = "India",
#  fit_params = l_singlerun_params[joint_CoB_UK_params$all_adj_params],
#  joint_pars = joint_CoB_UK_params,
#  list_cntr_spec_pars = l_cntr_spec_params,
#  nonlin_flag = x_t_f)

local({
  save_flag=T
  sel_var=c("n_t_5yr","age")[2]
  y_log=F
  
  p <- lapply(names(xx), function(mod_typ)
    left_join(
    lapply(names(l_data$l_ets_plot_multi_cntr), 
           function(x) xx[[mod_typ]][[x]]$result %>% 
             filter(year %in% 2006:2018) %>% 
             mutate(age_aggreg=ifelse(age_5yr<=3,"<15",as.character(age)),
                    age_aggreg=ifelse(age_5yr>=16,"75+",age_aggreg),
                    age_aggreg=factor(age_aggreg,levels=unique(age_aggreg)),
                    n_t_5yr=ifelse(n_t_5yr>60,60,n_t_5yr)) %>%
             select(!age) %>% rename(age=age_aggreg) %>%
             group_by(year,!!sym(sel_var)) %>% 
             summarise(eth=x,value=sum(value,na.rm=T)) ) %>%
      bind_rows() %>% rename(simulated=value), 
    lapply(names(l_data$l_ets_plot_multi_cntr), 
           function(x) l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
             mutate(age_aggreg=ifelse(as.numeric(age)<=3,"<15",as.character(age)),
                    age_aggreg=ifelse(as.numeric(age)>=16,"75+",age_aggreg),
                    age_aggreg=factor(age_aggreg,levels=unique(age_aggreg)),
                    n_t_5yr=ifelse(n_t_5yr>60,60,n_t_5yr)) %>%
             select(!age) %>% rename(age=age_aggreg) %>%
             group_by(year,!!sym(sel_var)) %>% 
             summarise(eth=x,value=sum(value,na.rm=T))) %>% 
      bind_rows() %>% rename(data=value)  ) %>%
    mutate(eth=fcn_shorten_geogr_names(eth),
           model_type=mod_typ) ) %>%
    bind_rows() %>%
ggplot(aes(x=year)) + 
    facet_grid(eth~get(sel_var),scale="free_y") + 
    geom_line(aes(y=simulated,color=model_type,group=model_type)) + 
    geom_point(aes(y=data),color="red",alpha=1/3,size=3) + 
    geom_line(aes(y=data),color="red",linewidth=1/2,alpha=1/2,linetype="dashed") + 
    xlab("") + ylab("case number") + 
    scale_color_manual(values = c("lin"="blue","nonlin"="black")) +
    labs(color="",caption=with(joint_CoB_UK_params,paste0(fcn_print_hier_list(
      l_singlerun_params[fit_param_names]),",\nfast emigr dur=",fast_emigr_dur)) ) +
    ggtitle(paste0(ifelse(grepl("age",sel_var),sel_var,"TSE")," ->")) + # model_type
    scale_x_continuous(breaks=seq.default(2006,2018,4)) +
    theme_bw() + joint_CoB_UK_params$standard_theme +
    theme(legend.position="top")
  if (y_log) {p <- p + scale_y_log10()} else {p <- p + scale_y_continuous(limits=c(0,NA))}
  
  if (save_flag) {
    paste0("output/inflow_progr_immigr/manual_fits/foi_const/lin_nonlin_comp/",
           "n_case_year_",
           ifelse(grepl("n_t",sel_var),"TSE",sel_var),
           "_sim_ETS",ifelse(y_log,"_log",""),# "_",
           ".pdf") %>% # model_type
      ggsave(width=48,height=20,units="cm")
  }
  
  p 
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ERROR: indiv simul vs ETS
# dynamics by year, disaggreg either by AGE or TSE (and aggreg across the other)

local({
  save_flag=T
  sel_var=c("n_t_5yr","age")[2]
  
p <- left_join(
lapply(names(l_data$l_ets_plot_multi_cntr), 
  function(x) l_singlerun_params$l_incid_age_tfrom_imm[[x]]$result %>% 
    filter(year %in% 2006:2018) %>% 
    group_by(year,!!sym(sel_var)) %>% 
    summarise(eth=x,value=sum(value,na.rm=T)) ) %>% 
    bind_rows() %>% rename(simulated=value), 
lapply(names(l_data$l_ets_plot_multi_cntr), 
  function(x) l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
  group_by(year,!!sym(sel_var)) %>% 
  summarise(eth=x,value=sum(value,na.rm=T))) %>% 
  bind_rows() %>% rename(data=value)  ) %>%
  mutate(eth=fcn_shorten_geogr_names(eth),
        `error (abs.num.)`=abs(simulated-data)) %>%
  group_by(eth,!!sym(sel_var)) %>% 
  mutate(`cumulative error`=cumsum(`error (abs.num.)`)) %>%
  pivot_longer(c(simulated,data,`error (abs.num.)`,`cumulative error`)) %>%
  filter(grepl("error",name)) %>%
ggplot(aes(x=year,y=value,color=name)) + 
  facet_grid(eth~get(sel_var),scale="free_y") + 
  geom_line() + 
  xlab("") + ylab("error in case number") +
  scale_x_continuous(breaks=seq.default(2006,2018,4)) +
  scale_y_continuous(limits=c(0,NA)) + # scale_y_log10() + # 
  labs(color="") +
  theme_bw() + joint_CoB_UK_params$standard_theme +
  theme(legend.position="top")

if (save_flag) {
  paste0(l_singlerun_params$full_path,"abs_error_year_",
          ifelse(grepl("n_t",sel_var),"TSE",sel_var),"_sim_ETS.pdf") %>% 
      ggsave(width=48,height=20,units="cm")
}
 p 
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ERROR: indiv simul vs ETS
# dynamics by year, disaggreg by both AGE and TSE

local({
  save_flag=T
  # sel_var=c("n_t_5yr","age")[2]
  for (sel_eth in c("IND","BAN","PAK","SSAfr")) { # [1]
# p <- 
left_join(
lapply(names(l_data$l_ets_plot_multi_cntr), 
  function(x) l_singlerun_params$l_incid_age_tfrom_imm[[x]]$result %>% 
    filter(year %in% 2006:2018) %>% 
    group_by(year,n_t_5yr,age) %>% 
    summarise(eth=x,value=sum(value,na.rm=T)) ) %>% 
    bind_rows() %>% rename(simulated=value), 
lapply(names(l_data$l_ets_plot_multi_cntr), 
  function(x) l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
  group_by(year,n_t_5yr,age) %>% 
  summarise(eth=x,value=sum(value,na.rm=T))) %>% 
  bind_rows() %>% rename(data=value)  ) %>%
  mutate(eth=fcn_shorten_geogr_names(eth),
        abs_error=abs(simulated-data)) %>%
  filter( grepl(sel_eth,eth)) %>% # grepl("simulated|data",name) & 
  mutate(age=case_when(as.numeric(age)<=3 ~ "<15",
                      as.numeric(age)>=16 ~ "75+",
                    .default = as.character(age)),
         age=factor(age,levels=unique(age)),
    n_t_5yr=ifelse(n_t_5yr>60,60,n_t_5yr)) %>%
    group_by(eth,year,n_t_5yr,age) %>% 
    summarise(data=sum(data),
              simulated=sum(simulated),
            abs_error=sum(abs_error)) %>%
    group_by(eth,n_t_5yr,age) %>%
    mutate(sum_abs_err=sum(abs_error),
           sum_data=sum(data),
           mape_ratio=sum_abs_err/sum_data) %>%
    group_by(eth,n_t_5yr) %>%
    mutate(max_y=0.9*max(c(max(data),max(simulated)))) %>%
   ungroup() %>%
  mutate(mape_ratio_text=ifelse(
      sum_abs_err>c("IND"=100,"BAN"=50,"PAK"=100,"SSAfr"=60)[[sel_eth]] & 
      sum_abs_err/sum_data>0.2 & year %in% 2011,
      paste0(signif(mape_ratio,1)," (n=",sum_data,")"),"")) %>%
ggplot(aes(x=year)) +
  facet_grid(n_t_5yr~age,scale="free_y") + 
  geom_line(aes(y=simulated)) + 
  geom_point(aes(y=data),color="red",alpha=1/2,size=2) + 
  geom_text(aes(label=mape_ratio_text,y=max_y),color="blue",size=3) +
  xlab("") + ylab("case number") +
  # scale_x_continuous(breaks=seq.default(2006,2018,4)) +
  scale_y_continuous(limits=c(0,NA)) + # scale_y_log10() + # 
  labs(color="",caption = "abs. error/n (n=cases in data)") + ggtitle(sel_eth) +
  theme_bw() + joint_CoB_UK_params$standard_theme +
  theme(legend.position="top")

if (save_flag) {
  paste0(l_singlerun_params$full_path,"ncase_year_",
          sel_eth,"_age_TSE_sim_ETS.pdf") %>% 
      ggsave(width=44,height=28,units="cm")
}
}
#  p 
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

# add longterm emigr to ETS dataframe
ETS_time_since_entry_imm <- ETS_time_since_entry_imm %>%
  # mutate(suff_data_prev=n_datapts_prev>1) %>%
  # weighted average of long-term emigr rate
  rowwise() %>%
  mutate(LT_rate_int=mean(
    l_cntr_spec_params[[eth]]$LT_em_rate[(age_entry+1):(age+1)],na.rm=T)) %>%
  ungroup()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS data summary
ETS_time_since_entry_imm %>% 
  group_by(timesinceent,eth) %>% summarise(n=n()) %>%
ggplot(aes(x=timesinceent,y=n)) + facet_wrap(~eth,scales = "free") +
  geom_line() + geom_point(alpha=1/3) +
  theme_bw() + joint_CoB_UK_params$standard_themes

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Migrant Journey visa expiry plot

local({
  
df_visa_exp_2023 <- read_csv(
  "data/demogr_migration_data/MigrantJourney/2023_report/migrant-journey-detailed-datasets-2023.csv",
  skip=1) %>%
  filter(!is.na(Year)) %>% 
  filter(grepl("Sub-Saharan",Region) | 
           Nationality %in% c("Bangladesh","India","Pakistan","China")) %>%
  mutate(nationality=ifelse(grepl("Sub-Saharan",Region),"Sub_Saharan_Africa",Nationality)) %>% 
  mutate(visa_cat_broad=case_when(grepl("Dependant",`Initial leave type group`) ~ "Family",
                                  grepl("Safe and",`Initial leave type group`) ~ "Asylum",
                                  .default = `Initial leave type group`),
         year_issued=as.numeric(`Year of initial leave`),
         status_year_end=ifelse(`Immigration Status at end of year` %in% "Expired",
           "Expired","Valid visa"),
         year=Year) %>%
  group_by(year,year_issued,nationality,
          visa_cat_broad,status_year_end) %>%
  summarise(value=sum(Journeys)) %>% # mutate(yr_from_issuance=year-year_issued) %>%
  filter(grepl("Valid",status_year_end) ) %>%
  group_by(year_issued,nationality,visa_cat_broad) %>%
  mutate(value_perc_init=value/value[year_issued==year],
         # asympt_val=value_perc_init[year==max(year)],
         # value_perc_scaled=(value_perc_init-asympt_val)/(1-asympt_val),
         # diff_perc_scaled=lag(value_perc_scaled,order_by = year,n=1)-value_perc_scaled
    )


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT valid visa time courses from their year of issuance
# yr_colors <- colorRampPalette(c("blue","red"))(length(unique(df_visa_exp_2023$year)))

p <- with(list(sel_x_var=c("year","yr_from_issuance")[1],
              sel_y_var="value", # _perc_init
              last_issue_yr=2016), 
  # c("value","value_perc_init","value_perc_scaled","diff_perc_scaled")[2]
  df_visa_exp_2023 %>% 
  filter(year_issued<=last_issue_yr & 
      !grepl("Reset|Asyl",visa_cat_broad) & 
      !grepl("Chin",nationality)) %>% 
  mutate(nationality=fcn_shorten_geogr_names(nationality)) %>%
ggplot(aes(x=get(sel_x_var),y=get(sel_y_var),group=year_issued)) + # color=factor(year_issued),
  facet_grid(nationality~visa_cat_broad,scales="free_y") + 
  geom_line(alpha=2/3) + 
  geom_point(shape=21,alpha=1/3,size=1) +
  xlab(ifelse(grepl("year",sel_x_var),"",sel_x_var)) + 
  ylab(paste0("number of valid visas")) + #  (",gsub("value_perc_|value","",sel_y_var),")
  scale_x_continuous(expand=expansion(0.02,0.01)) + 
  scale_y_log10() +
  theme_bw() + joint_CoB_UK_params$standard_theme + 
    theme(legend.position="top") )
# scale_y_continuous(trans=ifelse(!grepl("value_perc",sel_y_var),'log10','identity')) +
  # labs(color="issued in") + # breaks=seq(2004,2020,2),
  # geom_hline(yintercept=ifelse(grepl("diff",sel_y_var),3/100,NA),linewidth=1/2) +
  # scale_color_manual(values=yr_colors,breaks=show_every_nth(n=4)) + 
  # guides(color=guide_legend(ncol=4)) +
# SAVE
if (F) {
ggsave(paste0("output/demogr_migration_data_plots/migrant_journey/",
              "valid_visas_by_categ_yrissue",".pdf"), # "_perc_init",
  width=33,height=22,units="cm")
  }
p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# p_LT year by year of issue, years to asymptote (Eg. 0.9*p_LT)

df_visa_exp_2023 %>% 
  filter(year_issued<=2015 &       #  &
      !grepl("Chin",nationality)) %>% 
  # select(!c(value_perc_scaled,yr_from_issuance,
  #           diff_perc_scaled,value_perc_init,asympt_val)) %>%
  mutate(nationality=fcn_shorten_geogr_names(nationality)) %>%
  group_by(nationality,year,year_issued) %>%
  mutate(value_sum=sum(value)) %>%
  pivot_longer(cols=c(value,value_sum),
    names_to="visa_cat",values_to="value_all") %>%
  mutate(visa_cat=ifelse(grepl("sum",visa_cat),"all",visa_cat_broad)) %>%
  select(!visa_cat_broad) %>% distinct() %>% rename(value=value_all) %>%
  distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_perc_init=value/value[year==year_issued]) %>%
  group_by(nationality,visa_cat,year_issued) %>%
  summarise(p_LT=value_perc_init[year==max(year)]) %>%
  filter(!grepl("Asylum",visa_cat)) %>%
ggplot(aes(x=year_issued,y=p_LT)) + 
  facet_grid(visa_cat~nationality) +
  geom_line() + geom_point(shape=21) +
  scale_y_continuous(limits=c(0,1)) +
  theme_bw() + joint_CoB_UK_params$standard_theme
if (F) {
ggsave(paste0("output/demogr_migration_data_plots/migrant_journey/",
              "pLT_by_visatype.pdf"), width=33,height=22,units="cm") 
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# relaxation time:
# years to get to y_init - (y_init_y_final)*0.9

df_visa_exp_2023 %>% 
  filter(year_issued<=2015 & !grepl("Chin",nationality)) %>% 
  mutate(nationality=fcn_shorten_geogr_names(nationality)) %>%
  group_by(nationality,year,year_issued) %>%
  mutate(value_sum=sum(value)) %>%
  pivot_longer(cols=c(value,value_sum),
    names_to="visa_cat",values_to="value_all") %>%
  mutate(visa_cat=ifelse(grepl("sum",visa_cat),"all",visa_cat_broad)) %>%
  select(!visa_cat_broad) %>% 
  rename(value=value_all) %>% # distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_perc_init=value/value[year==year_issued]) %>%
  distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_init=value[year==year_issued],
        diff_val=value[year==year_issued]-value[year==max(year)],
        thresh_90=value_init-0.9*diff_val,
        thresh_95=value_init-0.95*diff_val) %>%
  group_by(nationality,visa_cat,year_issued) %>%
  summarise(adapt_dur90=min(year[value<thresh_90])-unique(year_issued),
            adapt_dur95=min(year[value<thresh_95])-unique(year_issued)) %>%
  filter(!grepl("Asylum",visa_cat)) %>%
  pivot_longer(c(adapt_dur90,adapt_dur95)) %>%
ggplot(aes(x=year_issued,y=value,color=name,group=name)) + 
  facet_grid(visa_cat~nationality) +
  geom_line() + geom_point(shape=21) +
  scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + joint_CoB_UK_params$standard_theme
if (F) {
ggsave(paste0("output/demogr_migration_data_plots/migrant_journey/",
    "relax_time_by_visatype.pdf"), width=33,height=22,units="cm")
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# derivation

# local({
#   ll <- list(p_LT=0.302,t_dur=15,c_dur=1.01)
# 
# plot(with(ll,
#   with(list(alpha=-log((c_dur-1)*p_LT/(1-p_LT))/t_dur),
#     with(list(beta=-log(p_LT+(1-p_LT)*exp(-alpha*t_dur))/t_dur),
#           exp(-beta*0:15)) )),ylim=c(0,1),ylab="% staying",type="b")
# 
# lines(with(ll, p_LT +
#   (1-p_LT)*exp(-(-log((c_dur-1)*p_LT/(1-p_LT))/t_dur)*(0:15) )),col="blue" )
# 
# with(ll, p_LT +
#   (1-p_LT)*exp(-(-log((c_dur-1)*p_LT/(1-p_LT))/t_dur)*(0:15) ))
# })
# 
# local({
# ll <- list(p_LT=0.5,alpha=(-log(0.5))/6,beta=1/6,gamma=0.2, t=0:50)
# plot(with(ll, exp(-(alpha/beta)*(1-exp(-beta*t)))),ylim=c(0,1))
# lines(with(ll, p_LT + (1-p_LT)*exp(-gamma*t) ),col="blue")
# })


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# if we approximate adaptation dynamics by:
# x(t) = x0*exp( -(alpha/beta)*(1-exp(-beta*t)) )
# then alpha/beta = -log(p_LT)
# and
# -(1/t_r)*log(1-log(0.1+0.9*p_LT)/log(p_LT))
# where t_r=#yrs when x(t) reaches x0-(x0-p_LT)*0.9

joint_CoB_UK_params$re_emigr_coeffs <- df_visa_exp_2023 %>% 
  filter(year_issued<=2015 & !grepl("Chin",nationality)) %>% 
  mutate(nationality=fcn_shorten_geogr_names(nationality)) %>%
  group_by(nationality,year,year_issued) %>%
  mutate(value_sum=sum(value)) %>%
  pivot_longer(cols=c(value,value_sum),
    names_to="visa_cat",values_to="value_all") %>%
  mutate(visa_cat=ifelse(grepl("sum",visa_cat),"all",visa_cat_broad)) %>%
  select(!visa_cat_broad) %>% 
  rename(value=value_all) %>% # distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_perc_init=value/value[year==year_issued]) %>%
  distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_init=value[year==year_issued],
        diff_val=value[year==year_issued]-value[year==max(year)],
        thresh_90=value_init-0.9*diff_val,
        thresh_95=value_init-0.95*diff_val) %>%
  group_by(nationality,visa_cat,year_issued) %>%
  summarise(t90=min(year[value<thresh_90])-unique(year_issued),
            t95=min(year[value<thresh_95])-unique(year_issued),
            p_LT=value_perc_init[year==max(year)]) %>%
  mutate(beta=(-(1/t90)*log(1-log(0.1+0.9*p_LT)/log(p_LT))),
        alpha=-log(p_LT)*beta)
# %>% write_csv(file = "output/demogr_migration_data_plots/migrant_journey/re_emigr_coeffs.csv")

# calculate modelled values
left_join(df_visa_exp_2023 %>% 
  filter(year_issued<=2015 & !grepl("Chin",nationality)) %>% 
  mutate(nationality=fcn_shorten_geogr_names(nationality)) %>%
  group_by(nationality,year,year_issued) %>%
  mutate(value_sum=sum(value)) %>%
  pivot_longer(cols=c(value,value_sum),
    names_to="visa_cat",values_to="value_all") %>%
  mutate(visa_cat=ifelse(grepl("sum",visa_cat),"all",visa_cat_broad)) %>%
  select(!visa_cat_broad) %>% 
  rename(value=value_all) %>% # distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_perc_init=value/value[year==year_issued]) %>%
  distinct(), 
  # join with
  joint_CoB_UK_params$re_emigr_coeffs) %>%
  mutate(x_t=exp(-(alpha/beta)*(1-exp(-beta*(year-year_issued))))) %>%
  # pivot_longer(c(value_perc_init,x_t),values_to = "y_val") %>%
  filter(!grepl("all|Asyl",visa_cat)) %>%
ggplot(aes(x=year,group=year_issued)) + # ,y=y_val,color=name
  facet_grid(visa_cat~nationality,scale="free_y") +
  geom_line(aes(y=x_t)) + 
  geom_point(aes(y=value_perc_init),color="red",shape=21,alpha=1/3) +
  geom_line(aes(y=value_perc_init),color="red",alpha=1/3) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
ggsave(paste0("output/demogr_migration_data_plots/migrant_journey/",
    "exp_fits_dynamic_coeffs.pdf"), width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS time resol 

local({
  sel_var=c("timesinceent","tse_2yr_br","tse_5yr_br")[3]
ETS_time_since_entry_imm %>%
  mutate(tse_2yr_br=ceiling((timesinceent+1)/2),
         tse_5yr_br=ceiling((timesinceent+1)/5)) %>%
  group_by(eth,year,!!sym(sel_var)) %>% # 
  summarise(n=sum(n)) %>%
  mutate(eth=fcn_shorten_geogr_names(eth)) %>%
ggplot(aes(x=get(sel_var),y=n)) + # tse_2yr_br
  facet_grid(eth~year,scale="free") +
  geom_line() + geom_point(shape=21,alpha=1/3) +
  xlab(sel_var) + 
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
ggsave(paste0("output/ETS_plots/n_case_by_tse_",
  ifelse(grepl("tse",sel_var),gsub("_br|tse_","",sel_var),"1yr"),"_res.pdf"),
  width=44,height=22,units="cm")
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# proportion long-term migrants by visatype, age etc

local({
sel_eth="India"
p <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
    filter(Country %in% sel_eth) %>%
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
    labs(color="") +
    xlab("") + ylab("proportion long-term (1=100%)") + 
    theme_bw() + joint_CoB_UK_params$standard_theme 
  # save
  ggsave(paste0("output/demogr_migration_data_plots/prop_LT_dynamics_byvisatype_",
                sel_eth,".pdf"), width=36,height=20,units="cm")
  p
})

# not showing by year, just by age, for all ethnicities

local({
# sel_eth="India"
p <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
    filter(Country %in% names(l_cntr_spec_params) & EntryYear<2018) %>%
    group_by(Country, Visa) %>% # EntryYear,agegroup,
    summarise(prop_LT=sum(longterm_imm,na.rm=T)/sum(
                    longterm_imm+shortterm_imm,na.rm=T)) %>%
    mutate(Visa=gsub("Agg","",Visa)) %>%
ggplot(aes(x=Visa,y=prop_LT,fill=Visa)) +
    facet_wrap(~Country) +
    geom_bar(stat="identity",color="black",linewidth=1/3) +
    # geom_line() + geom_point() + 
    scale_y_continuous(limits=c(0,1)) + # scale_x_continuous(limits = c(2004,2018)) + 
    labs(color="",fill="") +
    xlab("") + ylab("proportion long-term (1=100%)") + 
    theme_bw() + joint_CoB_UK_params$standard_theme 
  # save
if (T) {
  ggsave(paste0("output/demogr_migration_data_plots/prop_LT_by_ethn_visatype.pdf"),
         width=36,height=20,units="cm") }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# immigration data sources


if (F) {
# time trend of total immigration volume
l_migr$south_asian_immigr_1975_2015 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/south_asian_immigr_1975_2015.csv") %>%
  filter(agegroup %in% "All" & type %in% "inflow") %>%
  mutate(year=min(year,na.rm=T):max(year,na.rm=T),
         mean=as.numeric(mean)*1e3)
# plot(south_asian_immigr_1975_2015$year,
#   south_asian_immigr_1975_2015$mean,type="b")

# Migrant Journey data
l_migr$migrant_journey_totals <- read_csv(
  "data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl("India|Pakis|Bangl|Africa",Country) & EntryYear<2020) %>%
  group_by(EntryYear,Visa,Country) %>%
  summarise(value=unique(I0)) %>%
  group_by(EntryYear,Country) %>%
  summarise(value=sum(value))

# totals from Intern Pass survey
l_migr$bangl_india_pak_1975_2000_total_migr <- read_csv(
  paste0("data/demogr_migration_data/ONS_migration_tables/",
  "bangl_india_pak_1975_2000_total_migr.csv"))

# totals from IPS LTIM
l_migr$IPS_LTIM_2000_2019 <- read_csv(paste0(
  "data/demogr_migration_data/ONS_migration_tables/",
  "International Passenger Survey 4.07, sex by age by citizenship/",
  "Bangl_Pakist_India_SubSahAfr_2000_2019_IPS_LTIM.csv")) %>% 
  mutate(name="IPS_LTIM",mean=mean*1e3,CI=CI*1e3)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

l_migr$IPS_1975_2015 <- read_csv(
  paste0("data/demogr_migration_data/ONS_migration_tables/",
         "3.24ipscitizenshipoldandnewcountrygroupings1975to2015_inflow.csv")) %>%
  fill(`Year of Interview`) %>% 
  mutate(mean_thousand=as.numeric(mean_thousand)*1e3) 


l_migr$all_immigr_sources <- with(l_migr,
bind_rows(
    south_asian_immigr_1975_2015 %>% 
      select(year,mean) %>% 
      rename(value=mean) %>% 
      mutate(name="IPS_LTIM",region="South Asia"),
      # %>% filter(grepl("South Asia|Sub_Saharan_Africa",region)),
    # country only
    migrant_journey_totals %>%
    # filter(Country %in% joint_CoB_UK_params$sel_eth_group) %>% 
    # select(!Country) %>%
    rename(region=Country,year=EntryYear) %>% 
    mutate(name="MigrantJ"), # region=joint_CoB_UK_params$sel_eth_group,
    # EU/Non-EU categs
    read_csv("data/demogr_migration_data/ONS_migration_tables/immigration_1964_to_2019.csv") %>% 
      select(year,Non_EU) %>% 
      mutate(value=Non_EU*1e3) %>% 
      select(!Non_EU) %>% 
      mutate(region="Non-EU",name="IPS_combined"),
    # specific data for South Asian cntrs
    bangl_india_pak_1975_2000_total_migr %>%
      mutate(value=value*1e3,name="IPS") %>%
      select(!CI),
      # filter(grepl(joint_CoB_UK_params$sel_eth_group,region)) %>% 
      # region=joint_CoB_UK_params$sel_eth_group
    IPS_LTIM_2000_2019 %>% rename(value=mean) %>%
      # filter(grepl(joint_CoB_UK_params$sel_eth_group,region)) %>%
      select(!CI),
    IPS_1975_2015 %>% 
      rename(year=`Year of Interview`,
      region=Citizenship,
      value=mean_thousand) %>%
      mutate(name="IPS_1975_2015") %>% 
      filter(!is.na(value)) %>%
      group_by(name) 
      # %>% mutate(norm_val=value/value[year==max(year)])
      # filter(grepl(ifelse(grepl("Africa",
      # joint_CoB_UK_params$sel_eth_group),"sub-saharan",
      # joint_CoB_UK_params$sel_eth_group),
      # tolower(region))) %>%
) )
}

# sel_var <- c("value","norm_val")[1]
l_data$l_migr %>%
  mutate(region=gsub("_","-",ifelse(grepl("SUB-SAHARAN",region),
          "Sub_Saharan_Africa",region)),
        source_type=ifelse(grepl("IPS",name),"IPS",name)) %>%
  filter(region %in% gsub("_","-",names(l_cntr_spec_params))) %>%
  mutate(source_type=gsub("MigrantJ","Migrant Journey",source_type)) %>%
ggplot(aes(x=year,y=value/1e3,color=source_type,group=name)) + # 
    facet_wrap(~region,scales="free") + geom_line() + geom_point() + 
    xlab("") + ylab("number of immigrants (1000s)") +
    labs(color="data source") +
    scale_x_continuous(breaks=1975+(0:9)*5,expand=expansion(0.01,0.01)) +
    scale_y_continuous(limits=c(0,NA)) + # ,expand=expansion(add=c(0.3,0.3))
    theme_bw() + joint_CoB_UK_params$standard_theme +
    theme(legend.position="top",legend.title=element_blank(),
      legend.text=element_text(size=24))
# save
ggsave(paste0("output/demogr_migration_data_plots/immigr_data_sources_thousand_ppl.pdf"),
         width=48,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS data for 4 main foreign-born groups
if (F) {
  # PLOT
  ETS_total_TB_cases_aggr <- read_csv("data/ETS files/ETS_total_TB_cases.csv") %>%
  filter( grepl("born",ukborn) & 
          grepl("Indian|Bangl|Black_Afr|Pakist|White|Chin",ethgrp) & 
          !is.na(age_grp5)) %>%
  mutate(age_grp5_num=as.numeric(gsub("\\D*(\\d+).*", "\\1", age_grp5))/5,
         age_grp5_num=ifelse(age_grp5_num>17,17,age_grp5_num),
         age_grp5=ifelse(age_grp5_num>=17,"85+",age_grp5),
         age_grp5=reorder(age_grp5,age_grp5_num)) %>%
  group_by(year,ethgrp,ukborn,age_grp5,age_grp5_num) %>%
  summarise(n=sum(n)) %>% 
  group_by(year,ukborn,ethgrp) %>%
  mutate(prop_per_yr=n/sum(n),year_tot=sum(n)) %>%
    # ETS_total_TB_cases_aggr %>% 
    mutate(ethgrp=factor(ethgrp,levels=rev(c("Bangladeshi",
          "Indian","Pakistani","Black_African","Chinese","White")))) %>%
    group_by(ethgrp,ukborn,year) %>% summarise(n=sum(n)) %>%
    group_by(year) %>% mutate(`share of annual total`=100*n/sum(n)) %>%
    # filter(grepl("India|Bangl|Pakis|Afr",ethgrp)) %>%
    rename(`case numbers`=n) %>%
    mutate(ukborn=ifelse(grepl("non",ukborn),"foreign-born","UK-born")) %>%
    pivot_longer(!c(ethgrp,ukborn,year)) # %>%

# PLOT    
ETS_total_TB_cases_aggr %>%
    filter(!grepl("Chin",ethgrp)) %>%
    mutate(ethgrp=factor(gsub("_"," ",ethgrp),
      levels=rev(c("Bangladeshi","Indian","Pakistani","Black African","White")) )) %>%
ggplot(aes(x=year,y=value,fill=ethgrp)) + 
    facet_grid(name~ukborn,scales = "free_y") +
    geom_area(position="stack",color="black",linewidth=1/10,alpha=2/3) + 
    # geom_line(data = all_others,aes(x=year,y=value),color="black",linewidth=1) +
    xlab("") + ylab("") +
    scale_x_continuous(expand=expansion(1/3e2,1/3e2),breaks=2006:2021) +
    scale_y_continuous(expand=expansion(mult=c(1/1e3,1/20))) +
    # scale_fill_manual(values=c("grey","red",
    #           unlist(array(unique(ggplot_build(p)$data[[1]]["fill"])))[1:4]) ) +
    scale_fill_manual(values = c("White"="grey","Bangladeshi"="#DA291C",
      "Black African"="black","Indian"="#FF9933", "Pakistani"="#006600")) +
    labs(fill="") + theme_bw() + joint_CoB_UK_params$standard_theme # + 
    # theme(legend.position="top",legend.text=element_text(size=20))
  # save
if (F) {
  ggsave("output/ETS_plots/ETS_allethn_totals_shares_area.pdf",
         width=48,height=22,units="cm")
  }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# sensit analysis of ODE model for CoB

# how does age distrib depend on FOI and other params?

l_seir_params <- list()
l_seir_params$sel_cntr <- names(l_cntr_spec_params)[2]
l_seir_params$sel_cntr_code <- countrycode(l_seir_params$sel_cntr, "country.name", "iso3c")

### ### ### ### ### 
# population data
# 1881:2020 (simulated)
if (F) {
plot(1881:2020, with(l_cntr_spec_params[[l_seir_params$sel_cntr]],
  rowSums(CoB_pop_dyn))/1e6,ylab="pop size (millions)",type = "b")
# values in 1975
round(l_cntr_spec_params[[l_seir_params$sel_cntr]]$CoB_pop_dyn[
  with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1,])
}

# create param list
l_seir_params$start_yr_ind <- with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1
l_seir_params$model_params <- with(joint_CoB_UK_params, 
               list(p_F=0.32,
                    sigma_F=1/3,
                    slowprogr_expdep=0.016,
                    slowprogr_baseval=0.0049,
                    k_recov=1,
                    foi_init=0.04, 
                    death_rate=l_cntr_spec_params[[l_seir_params$sel_cntr]]$m_CoB_deaths_by_age[
                          with(joint_CoB_UK_params,data_start_year-agestr_data_start_yr),],
                    birth_rate=l_cntr_spec_params[[l_seir_params$sel_cntr]]$ann_births_from_1950[
                          with(joint_CoB_UK_params,data_start_year-agestr_data_start_yr)],
                    cont_matr=l_cntr_spec_params[[l_seir_params$sel_cntr]]$cont_matr,
                    n_age=n_age,d_age=d_age) )
l_seir_params$model_params$K_age <- with(l_seir_params$model_params,-diag(rep(1/d_age,n_age)))
l_seir_params$model_params$K_age[with(l_seir_params$model_params, row(K_age)==col(K_age)+1)] <- with(
          l_seir_params$model_params,rep(1/d_age,n_age-1))
# infectiousNESS by age
l_seir_params$model_params$vect_infness <- with(list(xval=0:35,ymin=1/20,x_half=8,k=4), 
  ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))

# INITIAL CONDITION
# historical
l_seir_params$init_cond <- with(l_seir_params,
        l_cntr_spec_params[[sel_cntr]]$CoB_pop_dyn[start_yr_ind,])
# OR stationary popul (disregarding TB, just demogr)
l_seir_params$stat_pop <- with(l_seir_params$model_params,solve( diag(death_rate)-K_age) %*% 
  c(birth_rate,rep(0,n_age-1)) )

# CONTACT MATRIX: HOME OR ALL?
lapply(list.files("data/contact_matr",full.names=T), load,.GlobalEnv)
l_cm <- setNames(
  lapply(ls(pattern="contact_"), function(x) get(x)[[l_seir_params$sel_cntr_code]]),
  gsub("contact_","",ls(pattern="contact_")) )
rm(list=ls(pattern="contact_"))
# assign
l_seir_params$cont_matr_type <- "all"
l_seir_params$model_params$cont_matr <- fcn_add_extra_cols_cont_matr(n_res=2,
  cont_matr=fcn_double_resol_cont_matrix(
    input_matr=l_cm[[l_seir_params$cont_matr_type]]))
rm(l_cm)

### ### ### ### ### ### ### ### ### ### 
# SINGLE SIMUL
if (F) {
  
  l_seir_params$model_params[setdiff(joint_CoB_UK_params$fit_param_names,"foi_init")] <- 
      l_trans_mod_fitpars[setdiff(joint_CoB_UK_params$fit_param_names,"foi_init")]
  l_seir_params$model_params$sigma_S <- with(l_seir_params$model_params,
                            slowprogr_baseval*exp(slowprogr_expdep*(0:35)*2.5))
  l_seir_params$model_params$foi_init <- l_trans_mod_fitpars$foi_init[[l_seir_params$sel_cntr]]
# SOLVE
tic(); l_seir_params$ode_sol <- ode(y=with(l_seir_params,c(c(stat_pop)-seed_size, 
                            unlist(lapply(rep(seed_size,4),rep,model_params$n_age)) )),
                             times=1:500, func=deriv_seir_CoB_static_pop,
                             parms=l_seir_params$model_params); toc()
# convert to dataframe
l_seir_params$df_ode_sol <- fcn_odesol_to_df(ode_sol = l_seir_params$ode_sol,
                                  n_age = joint_CoB_UK_params$n_age,
                                  varname = c("S","Ls","Lf","I","R"))

# % of agegroup pop size (at last timepoint)
l_seir_params$df_ode_sol %>% 
  filter(vartype %in% c("Ls","Lf","S") & time %in% c(10,50,200,500) ) %>%
ggplot(aes(x=age*2.5,y=(prop_pop)*100,group=time,color=factor(time))) +
  facet_wrap(~vartype,scales = "free_y") + 
  geom_line() + 
  ylab("% prevalence") + theme_bw()
}
### ### ### ### ### ### ### ### ### ### 

# LHS for parameters
l_seir_params$lhs_size <- 1e4
# set up param mins and max
l_seir_params$LHS_params <- list(
  p_F=list(min=0.01,max=0.95),
  foi_init=list(min=log10(1e-3),max=log10(2)),
  sigma_F=list(min=0.05,max=2),
  slowprogr_expdep=list(min=log10(1/1e3),max=log10(0.05)),
  slowprogr_baseval=list(min=log10(1/1e4),max=log10(1/100)))
# ,  k_recov=list(min=0.1,max=1)
l_seir_params$lhs_matrix <- randomLHS(l_seir_params$lhs_size, length(l_seir_params$LHS_params))

l_seir_params$df_LHS <- with(l_seir_params,data.frame(
  p_F = with(LHS_params$p_F, lhs_matrix[,1]*(max-min) + min),
  foi_init = 10^(with(LHS_params$foi_init, lhs_matrix[,2]*(max-min) + min)),
  sigma_F = with(LHS_params$sigma_F, lhs_matrix[,3]*(max-min) + min),
  slowprogr_expdep=10^(with(LHS_params$slowprogr_expdep, lhs_matrix[,4]*(max-min)+min)),
  slowprogr_baseval=10^(with(LHS_params$slowprogr_baseval, lhs_matrix[,5]*(max-min)+min)) ))
  # ,k_recov = with(LHS_params$k_recov, lhs_matrix[,6]*(max-min) + min) ) 
  # Linearfrom0.1to1
# how many ppl in infected compartms?
l_seir_params$seed_size <- 1e5

### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### 
# START LHS LOOP
tic()
for (k_foi in 1:nrow(l_seir_params$df_LHS)) {

l_seir_params$model_params[colnames(l_seir_params$df_LHS)] <- as.list(l_seir_params$df_LHS[k_foi,])
l_seir_params$model_params$sigma_S <- with(l_seir_params$model_params,
                            slowprogr_baseval*exp(slowprogr_expdep*(0:35)*2.5))
# 0.1-0.2s for 500y simul -> 1/3000 sec per yr of simul
# scale rows of contact matrix to emulate lower susceptibility at younger age

# SOLVE
l_seir_params$ode_sol <- ode(y=with(l_seir_params,c(c(stat_pop)-seed_size, 
                            unlist(lapply(rep(seed_size,4),rep,model_params$n_age)) )),
                             times=1:500, func=deriv_seir_CoB_static_pop,
                             parms=l_seir_params$model_params )
# age group sizes at last timepoint
l_seir_params$n_by_age_t_end[[k_foi]] <- colSums(matrix(c(tail(l_seir_params$ode_sol[,-1],1)),
                      nrow=5,byrow=T))

l_seir_params$sum_rel_ch_transient <- sum(colSums(sweep(
              abs(matrix(c(  tail(l_seir_params$ode_sol[,-1],1) - 
              l_seir_params$ode_sol[nrow(l_seir_params$ode_sol)-10,-1]),
              nrow=5,byrow=T)),2,l_seir_params$n_by_age_t_end[[k_foi]],"/")))

# reshape to datafr
l_seir_params$out_LHS[[k_foi]] <- data.frame(
           age=(1:36)*2.5, age_index=1:36,
           foi=l_seir_params$model_params$foi_init,
           k_par=k_foi,
           sum_rel_change_last10yrs=l_seir_params$sum_rel_ch_transient,
           pop_size=l_seir_params$n_by_age_t_end[[k_foi]],
  data.frame(setNames(
    lapply(36*(0:4), function(offset) {
      c(tail(l_seir_params$ode_sol[,-1],1))[(1:36)+offset]/
        l_seir_params$n_by_age_t_end[[k_foi]] }),
    paste0(c("S", "Ls", "Lf", "I", "R"), "_preval") ) ) 
  )
# print progress
if (k_foi %% (l_seir_params$lhs_size/1e3) ==0) {
  print(paste0(100*signif(k_foi/l_seir_params$lhs_size,3),"% done")) }

} # LOOP END
toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# select subset from SCAN by some crit
l_seir_params$sel_crit <- list(S=list(min_lt=0.4,max_lt=NA), 
                               # R=list(min=NA,max_lt=0.02),
                               Ltot_preval=list(max_st=0.6,max_lt=0.1),
                               Lf_preval=list(max_lt=0.5/100),
                               sum_rel_ch=list(st=0.05))
l_seir_params$out_sel_LHS <- l_seir_params$out_LHS %>% bind_rows() %>%
  mutate(Ltot_preval=Ls_preval+Lf_preval) %>%
  group_by(k_par) %>% 
  filter(min(S_preval) > l_seir_params$sel_crit$S$min_lt & 
         # max(R_preval) > l_seir_params$sel_crit$R$max_lt & 
         max(Ltot_preval) > l_seir_params$sel_crit$Ltot_preval$max_lt &
         max(Ltot_preval) < l_seir_params$sel_crit$Ltot_preval$max_st &
         max(Lf_preval) > l_seir_params$sel_crit$Lf_preval$max_lt &
         sum_rel_change_last10yrs<l_seir_params$sel_crit$sum_rel_ch$st ) %>%
  pivot_longer(!c(age,age_index,pop_size,k_par,foi,sum_rel_change_last10yrs)) 
# names for saving
l_seir_params$folder <- paste0("output/inflow_progr_immigr/seir_model_testing/contact_", 
  l_seir_params$cont_matr_type,"/")
l_seir_params$subfolder <- paste0(with(l_seir_params$model_params,ifelse(!is.null(vect_infness),
    ifelse(length(unique(vect_infness))==1,"infness_unif",
      paste0(c("infness_agedep",signif(range(vect_infness),2)),
      collapse="_")) ,"")),"/",
  fcn_print_name_vals(c(na.omit(unlist(l_seir_params$sel_crit))),
        btwn_name_val="",btwn_vars="_"),"/")
# summary stats for params
l_seir_params$out_sel_LHS_pars <- l_seir_params$df_LHS[unique(l_seir_params$out_sel_LHS$k_par),] %>% 
  rownames_to_column(var="k_par") %>% pivot_longer(!k_par) %>%
  group_by(name) %>%
  summarise(mean=mean(value),
            median=median(value),
            stdev=sd(value),
            perc25th=quantile(value,probs=25/100),
            perc75th=quantile(value,probs=75/100))
l_seir_params$out_sel_LHS_pars_string <- with(list(df=l_seir_params$out_sel_LHS_pars), 
  lapply(seq_len(nrow(df)), function(i) {
  name <- df$name[i]
  mean <- df$mean[i] # median <- df$median[i] # stdev <- df$stdev[i]
  perc25th <- df$perc25th[i]
  perc75th <- df$perc75th[i]
  mean_str <- sprintf("μ=%.3f", mean)
  # median_str <- sprintf("ν=%.3f", median) # stdev_str <- sprintf("σ=%.3f", stdev)
  perc_str <- sprintf("(%.3f-%.3f)", perc25th, perc75th) # ξ_25_75: 
  sprintf("%s: %s %s", name, mean_str, perc_str) #  %s, stdev_str, median_str, ; %s
}))


# PLOT
l_seir_params$out_sel_LHS %>%
ggplot(aes(x=age,y=100*value,group=foi,color=foi)) + 
  facet_wrap(~name,scales="free_y",nrow=2) +
  geom_line(alpha=1/3) + # geom_point() +
  ggtitle(label=paste0(l_seir_params$cont_matr_type," contacts"),
          subtitle=gsub("; slowprogr_base","\nslowprogr_base",
            paste0(l_seir_params$out_sel_LHS_pars_string,collapse="; ")) ) +
  labs(caption = fcn_print_name_vals(with(l_seir_params,
              unlist(sel_crit)[!is.na(unlist(sel_crit))]))) +
  ylab("% prevalence") + 
  scale_y_continuous(limits=c(0,NA)) + # scale_y_log10() +  
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
if (F) {
with(l_seir_params,paste0(folder,subfolder,"lhs_prevals.png")) %>%
ggsave(width=33,height=16,units="cm")
}


# path plots of paired prevalences
fcn_create_all_variable_pairs(df=l_seir_params$out_sel_LHS %>%
  filter(!name %in% c("Ltot_preval")) %>% #  & age==25 ,"R_preval"
  pivot_wider() %>% ungroup() %>%
  select(k_par,age,S_preval,Ls_preval,Lf_preval,I_preval,R_preval), # 
  index_cols=c("k_par","age")) %>%
  mutate(var_pair=gsub("_preval","",var_pair)) %>%
ggplot() + facet_wrap(~var_pair,scales = "free") + 
  geom_path(aes(x=var1,y=var2,group=k_par,color=age),alpha=2/3) + 
  ggtitle(label="",subtitle=fcn_print_name_vals(
    c(na.omit(unlist(l_seir_params$sel_crit))))) +
  theme_bw()
# SAVE
if (F) {
with(l_seir_params,paste0(folder,subfolder,"preval_pairs.png")) %>%
ggsave(width=33,height=16,units="cm")
}


# distrib of params
left_join(l_seir_params$out_sel_LHS %>% 
            select(k_par,sum_rel_change_last10yrs) %>% distinct(), 
          l_seir_params$df_LHS %>% mutate(k_par=row_number())) %>%
  pivot_longer(!c(k_par,sum_rel_change_last10yrs)) %>%
ggplot(aes(x=value)) + facet_wrap(~name,scales = "free") + 
  geom_histogram() + 
  ggtitle(label=paste0(l_seir_params$cont_matr_type," contacts"),
          subtitle=gsub("; slowprogr_base","\nslowprogr_base",
            paste0(l_seir_params$out_sel_LHS_pars_string,collapse="; ")) ) +
  labs(caption=fcn_print_name_vals(with(l_seir_params,
        unlist(sel_crit)[!is.na(unlist(sel_crit))]))) +
  theme_bw() + joint_CoB_UK_params$standard_theme 
# SAVE
if (F) {
  with(l_seir_params,paste0(folder,subfolder,"lhs_param_distrib.png")) %>%
    ggsave(width=33,height=16,units="cm")
}

# peak age for Lf
l_seir_params$out_sel_LHS %>%
  filter(name %in% "Lf_preval") %>%
  group_by(k_par) %>%
  summarise(peak_age_Lf=age[value==max(value)]) %>%
  group_by(peak_age_Lf) %>%
  summarise(n=n()) %>%
  complete(peak_age_Lf=seq.default(min(peak_age_Lf),
                  max(peak_age_Lf),by=2.5)) %>%
#   filter(peak_age_Lf>=20) %>%
ggplot(aes(x=peak_age_Lf,y=n)) + 
  geom_bar(stat="identity") +
  scale_x_continuous(breaks=seq.default(0,60,by=2.5)) +
  ggtitle(label=paste0(l_seir_params$cont_matr_type," contacts"),
          subtitle=gsub("; slowprogr_base","\nslowprogr_base",
            paste0(l_seir_params$out_sel_LHS_pars_string,collapse="; ")) ) +
  labs(caption=fcn_print_name_vals(with(l_seir_params,
              unlist(sel_crit)[!is.na(unlist(sel_crit))]))) +
  xlab("peak age of Lf") + ylab("n_occurrence") + 
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
if (F) {
  with(l_seir_params,paste0(folder,subfolder,"Lf_peak_age.png")) %>%
    ggsave(width=33,height=16,units="cm")
}

# median/mean of other params by peak age (Lf)
left_join(
l_seir_params$out_sel_LHS %>%
  filter(name %in% "Lf_preval") %>%
  group_by(k_par) %>%
  summarise(peak_age_Lf=age[value==max(value)]),
l_seir_params$df_LHS %>% mutate(k_par=row_number()) ) %>%
  pivot_longer(!c(k_par,peak_age_Lf)) %>%
  group_by(peak_age_Lf,name) %>%
  summarise(mean=mean(value),
            median=median(value),
            ci50_low=quantile(value,probs=0.75),
            ci50_up=quantile(value,probs=0.25)) %>%
  pivot_longer(c(mean,median),names_to = "midval_type") %>%
ggplot(aes(x=peak_age_Lf)) + facet_wrap(~name,scales="free_y") +
  geom_line(aes(y=value,group=midval_type,color=midval_type)) +
  geom_point(aes(y=value,group=midval_type,color=midval_type),alpha=1/2) +
  geom_ribbon(aes(ymin=ci50_low,ymax=ci50_up),color=NA,alpha=1/4) +
  theme_bw()
# SAVE
if (F) {
  with(l_seir_params,paste0(folder,subfolder,"param_stats_by_Lfpeak_age.png")) %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# positivity data from TB-predict
l_PREDICT_data <- list()
l_PREDICT_data$raw <- read_csv("data/TB_PREDICT_data/PREDICT_data_for_NG_2020-11-30_JET.csv")

# columns:
# ethnicity, countryofbirth, dateofentry, yearssinceentry,
# tspot_result
# Negative            Positive            <NA> 
# 6293                1580                1551 
#
# qfngit_result
# indeterminate negative  positive          <NA> 
#   124          6678          2153         915 
#
# pos_either
# Negative Positive     <NA> 
#   6643     2540      687 

# PLOT
l_PREDICT_data$raw %>%
  filter(ukborn %in% "No" & grepl("India|Bangl|Pakis|Afric",ethnicity) & 
           yearsinuk<=5 & yearsinuk>=0 ) %>%
  mutate(yearsinuk=round(yearsinuk)) %>%
  group_by(ethnicity,age,yearsinuk) %>%
  summarise(n=n()) %>%
ggplot(aes(x=age,y=n)) + # ,group=yearsinuk,color=yearsinuk
  facet_grid(ethnicity~yearsinuk,scales="free") + 
  geom_line() + geom_point(alpha=1/3) + 
  ggtitle(label = "n tests by yrs-since-entry") +
  theme_bw()
if (F) {
  paste0("output/TB_predict/n_tests_tsinceentr.png") %>% 
    ggsave(width=32,height=20,units="cm")
}
 
# extract positivity data 
l_PREDICT_data$positivity <- l_PREDICT_data$raw %>%
  # mutate(yearsinuk=round(yearsinuk)) %>%
  filter(ukborn %in% "No" & yearsinuk>=0 & reasonforscreening %in% "Migrant") %>%
  mutate(dateofentry=dmy(dateofentry),
          dateofentry=if_else( as.numeric(format(dateofentry, "%Y")) > 2015, 
      as.Date(format(dateofentry, "19%y-%m-%d")), 
      dateofentry ),
    yearoftest=year(dateofentry + days(round(yearsinuk*365))),
    yearsinuk=round(yearsinuk)) %>%
  group_by(ethnicity,age,yearsinuk,yearoftest) %>%
  summarise(tspot_pos_prop=sum(tspot_result %in% "Positive")/
              sum(tspot_result %in% c("Positive","Negative")),
            n_tspot_def=sum(tspot_result %in% c("Positive","Negative")),
            qfn_pos_prop=sum(qfngit_result %in% "positive")/
              sum(qfngit_result %in% c("positive","negative")),
            n_qfn_def=sum(qfngit_result %in% c("positive","negative")) ) %>%
  pivot_longer(!c(ethnicity,age,yearsinuk,yearoftest)) %>%
  mutate(test_type=ifelse(grepl("qfn",name),"qfn","tspot"),
         data_type=ifelse(grepl("pos_prop",name),"prop_pos","n_test")) %>%
  select(!name) %>% 
  pivot_wider(names_from=data_type) %>%
  mutate(n_pos=prop_pos*n_test)

l_PREDICT_data$yrs_in_uk_cutoff <- 5
l_PREDICT_data$ntest_cutoff <- 2
l_PREDICT_data$average_lag <- mean(l_PREDICT_data$positivity$yearsinuk[
                grepl("India|Bangl|Pakis|Afric",l_PREDICT_data$positivity$ethnicity) & 
                l_PREDICT_data$positivity$yearsinuk<=5])
l_PREDICT_data$average_testyear <- round(mean(l_PREDICT_data$positivity$yearoftest[
                              grepl("India|Bangl|Pakis|Afric",l_PREDICT_data$positivity$ethnicity)]))

# aggregated
l_PREDICT_data$df_aggreg <- l_PREDICT_data$positivity %>%
  filter(grepl("India|Bangl|Pakis|Afric",ethnicity) & 
          yearsinuk<=l_PREDICT_data$yrs_in_uk_cutoff) %>%
  mutate(n_pos=ifelse(is.nan(n_pos),NA,n_pos)) %>%
  group_by(ethnicity,test_type,age) %>%
  summarise(n_pos=sum(n_pos,na.rm=T),
            n_test=sum(n_test),
            prop_pos=n_pos/n_test) %>%
  mutate( # trail_NA=rev(cumsum( rev(n_test) >= l_PREDICT_data$ntest_cutoff )) !=0,
         roll_mean=rollmean(prop_pos,fill=NA,k=3))
# PLOT
l_PREDICT_data$df_aggreg %>%
  # Keep rows where after_non_na is TRUE (removes rows after the last non-NA)
  # filter(trail_NA) %>% 
ggplot(aes(x=age,y=prop_pos)) +
  facet_grid(ethnicity~test_type) + 
  geom_point(alpha=1/3,aes(size=n_test)) + 
  geom_line(aes(y=roll_mean),linewidth=1) + # geom_smooth(method="loess", se=FALSE) +
  ggtitle(paste0("prop_pos (≥",
                 l_PREDICT_data$ntest_cutoff," tests) for t-since-entry ≤",
                 l_PREDICT_data$yrs_in_uk_cutoff,"yrs immigr.s") ) +
  ylab("positivity (1=100%)") + theme_bw() + joint_CoB_UK_params$standard_theme

# aggregate over test types too
l_PREDICT_data$df_aggreg_eth_age <- l_PREDICT_data$df_aggreg %>%
  group_by(ethnicity,age) %>%
  summarise(n_pos=sum(n_pos),
            n_test=sum(n_test),
            prop_pos=n_pos/n_test)

l_PREDICT_data$df_aggreg_eth_age %>%
  mutate(roll_mean=rollmean(prop_pos,fill=NA,k=3)) %>%
ggplot(aes(x=age,y=prop_pos)) +
  facet_wrap(~ethnicity) + 
  geom_point(alpha=1/3,aes(size=n_test)) + 
  geom_segment(aes(x=age-1/2,xend=age+1/2,y=roll_mean,yend=roll_mean),linewidth=1,color="blue") +
  ggtitle(paste0("prop_pos (≥",
                 l_PREDICT_data$ntest_cutoff," tests) for t-since-entry ≤",
                 l_PREDICT_data$yrs_in_uk_cutoff,"yrs immigr.s") ) +
  ylab("positivity (1=100%)") + theme_bw() + joint_CoB_UK_params$standard_theme
if (F) {
  paste0("output/TB_predict/aggreg_posit.png") %>% 
    ggsave(width=32,height=20,units="cm")
}

# aggregate into 2.5 yr brackets
l_PREDICT_data$df_eth_age_2.5yr <- l_PREDICT_data$df_aggreg_eth_age %>%
  mutate(
    lower_bracket = floor(age / 2.5), # Lower bracket (e.g., for age 16 → 6 for 15–17.5)
    upper_bracket = ifelse(age+1<=(lower_bracket+1)*2.5,lower_bracket,lower_bracket+1),
    lower_weight = ifelse(lower_bracket == upper_bracket, 1, 0.5), # Assign full weight or half
    upper_weight = 1-lower_weight) %>% # Complementary weight
  # Expand rows for splitting into two brackets
  pivot_longer(cols=c("lower_bracket", "upper_bracket"),
                      names_to="type",values_to="bracket") %>%
  # Assign weights based on the type of bracket
  mutate(weight = ifelse(type == "lower_bracket", lower_weight, upper_weight)) %>%
  # Scale `n_pos` by weight
  mutate(weighted_n_test = n_test*weight,
         weighted_n_pos = n_pos*weight) %>%
  # Aggregate counts by 2.5-year bracket
  group_by(ethnicity,bracket) %>%
  summarise(n_pos=sum(weighted_n_pos,na.rm=TRUE),
            n_test=sum(weighted_n_test,na.rm=TRUE) ) %>%
  ungroup() %>% rename(age_bracket=bracket) %>%
  group_by(ethnicity) %>%
  complete(age_bracket = full_seq(age_bracket, 1),
           fill = list(n_pos=NA,n_test=NA)) %>%
  mutate(age=age_bracket*2.5,
         prop_pos=n_pos/n_test)

# PLOT
l_PREDICT_data$ntest_cutoff=5
# l_PREDICT_data$df_eth_age_2.5yr %>%
l_data$TB_predict$df_eth_age_2.5yr %>%
  mutate(prop_pos_filt=ifelse(n_test<l_data$TB_predict$ntest_cutoff,NA,prop_pos),
         roll_mean=rollmean(prop_pos_filt,fill=NA,k=3)) %>%
ggplot(aes(x=age,y=prop_pos_filt)) +
  facet_wrap(~ethnicity) + 
  geom_point(alpha=1/3,aes(size=n_test)) + 
  geom_line(linewidth=1/3,linetype="dashed") +
  geom_line(aes(y=roll_mean),linewidth=1,color="blue") +
  ggtitle(paste0("prop_pos (≥",
                 l_data$TB_predict$ntest_cutoff," tests) for t-since-entry ≤",
                 l_data$TB_predict$yrs_in_uk_cutoff,"yrs immigr.s") ) +
  ylab("positivity (1=100%)") + theme_bw() + 
    joint_CoB_UK_params$standard_theme
if (F) {
  paste0("output/TB_predict/TB_predict_aggreg_2.5yr_brackets_posit.png") %>% 
    ggsave(width=32,height=20,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# contact matrix rescaling for foreign born populs
# age structure is not like in the whole UK or country of origin
# take UK cont matr -> divide it by popul sizes to get *per capita* (contactee)
# multiply it back by popul sizes of given ethnicity

with(l_data$l_ONS_data, 
  bind_rows(ons_2011_ethn_age_ROB %>% mutate(year=2011), 
            ons_2021_ethn_age_ROB %>% mutate(year=2021))) %>%
  filter((grepl("Bangl|India|Sahara|Pakist",Ethnicity) & 
         grepl("foreign",ROB)) | (grepl("White",Ethnicity) & 
         grepl("UK",ROB)) ) %>%
  group_by(Ethnicity,year) %>%
  mutate(prop=value/sum(value)) %>%
ggplot(aes(x=agegroup,y=prop*100,group=year,color=factor(year))) + 
  facet_wrap(~Ethnicity) + geom_line() + 
  xlab("") + ylab("% pop") +
  theme_bw() + joint_CoB_UK_params$standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # for n_data=2, take inverse
  # with(list(l=as.matrix(xx %>% filter(grepl("India",eth) & preval_id==2820) %>%
  #                         ungroup() %>% select(incid_const_Lf,incid_const_Ls,n_case))), 
  #      inv(l[,c("incid_const_Lf","incid_const_Ls")]) %*% l[,"n_case"])
  # 
  # # for n_data>2, pseudoinverse
 
  # # FORMULA
  # l_sol$prev_sol_inv <- with(l_sol,  (inv(t(C_m) %*% C_m) %*% t(C_m)) %*% n_vals)
  # 
  # # product (with a guess)
  # bind_cols(n_pred=l_sol$C_m %*% c(0.05,1/4), n_case=l_sol$n_vals)
  # # error with sol
  # sum( ( l_sol$n_vals - l_sol$C_m %*% l_sol$prev_sol )^2 )
  # # error with guess
  # sum( (l_sol$n_vals - l_sol$C_m %*% c(0.05,1/4))^2)
  
# error with sol
# sum( ( l_sol$n_vals - l_sol$C_m %*% l_sol$prev_sol_lsei$X )^2 )
# error with guess
# sum( (l_sol$n_vals - l_sol$C_m %*% c(0.05,1/4) )^2)

# no. of datapts per unknown (we need at least 2 datapoints)
 #  ets_with_param_est %>%
 #    group_by(eth,n_datapts_prev) %>%
 #    summarise(n_occurence=n()) %>%
 #    group_by(eth) %>%
 #    mutate(freq=n_occurence/sum(n_occurence)) %>%
 # ggplot(aes(x=n_datapts_prev,y=freq)) + facet_wrap(~eth) +
 #    geom_line() + geom_point() +
 #    geom_text(data=ets_with_param_est %>% group_by(eth) %>% summarise(n_tot=n()),
 #              aes(x=1,y=0.1,label=n_tot)) +
 #    scale_x_continuous(breaks=1:14) + theme_bw()

# library("future.apply")  # For parallelization
# plan(multisession)  # This uses multiple cores
# tic()
# l_regr_out <- future_lapply(seq_along(l_regr_out$ets_split), function(k_ct) {
#   k_prev_id <- names(l_regr_out$ets_split)[k_ct]
#   xx_sel <- l_regr_out$ets_split[[k_ct]]
#   solve_lsei(xx_sel,k_prev_id,
#              col_names=c("incid_const_Lf","incid_const_Ls"),up_lims=c(1/4,1/4))
# }, future.packages = c("limSolve", "dplyr"))
# toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

l_seir_params$foi_init=0.03
l_seir_params$sigma_S=(1/1e4)*exp(0.03*((1:joint_CoB_UK_params$n_age)-1))
l_seir_params$p_F=0.7
l_seir_params$k_recov=1/5
# 0.1-0.2s for 500y simul -> 1/3000 sec per yr of simul
# tic()
l_seir_params$ode_sol <- ode(y=c(l_seir_params$init_cond-1e3,
                                 unlist(lapply(c(0,0,1e3,0),rep,l_seir_params$n_age)) ),
                             times=1:200, func=deriv_seir_CoB_static_pop,
                             parms=l_seir_params )

# dataframe with var names
l_seir_params$df_ode_sol <- fcn_odesol_to_df(ode_sol = l_seir_params$ode_sol,
                                  n_age = joint_CoB_UK_params$n_age,
                                  varname = c("S","Ls","Lf","I","R"))

# % of agegroup pop size
l_seir_params$df_ode_sol %>% 
  filter(vartype %in% c("Ls","Lf") & time>170 ) %>%
ggplot(aes(x=age*2.5,y=(prop_pop)*100,group=time,color=time)) +
  facet_wrap(~vartype,scales = "free_y") + 
  geom_line() + 
  ylab("% prevalence") + theme_bw()
# SAVE
if (F) {
paste0("output/inflow_progr_immigr/mcmc/exp_model/","seir_preval_onesim.png") %>% 
  ggsave(width=33,height=16,units="cm")
}

# PLOT absolute numbers
if (F) {
  l_seir_params$df_ode_sol %>%
    ggplot(aes(x=time,y=value/1e6,group=age,color=age)) + 
    facet_wrap(~vartype,scales = "free_y") + 
    geom_line() + 
    ylab("million ppl") + theme_bw()   }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ALGEBRAIC SOLVER

l_seir_params$foi_init=0.3
l_seir_params$K_age = -diag(rep(1/l_seir_params$d_age,l_seir_params$n_age))
l_seir_params$K_age[row(l_seir_params$K_age) == col(l_seir_params$K_age) + 1] <- 1/l_seir_params$d_age
l_seir_params$stat_pop_size = with(l_seir_params,
                                   c(-solve(K_age + diag(-death_rate)) %*% c(birth_rate, rep(0,n_age-1))))
# initial guess (S,Ls,Lf,I,R)
l_seir_params$init_guess_exp <- with(joint_CoB_UK_params, list(
  exp(-((1:n_age)-1)*l_seir_params$foi_init/2),
  (1-exp(-((1:n_age)-1)*l_seir_params$foi_init/4)),
  rep(l_seir_params$foi_init/10,n_age),
  rep(l_seir_params$foi_init/8,n_age),
  (1-exp(-((1:n_age)-1)*7/1e3))) )
# 
# l_seir_params$init_guess_coeffs <- c(1,1,0,0,1)
# l_seir_params$n_age <- joint_CoB_UK_params$n_age
l_seir_params$init_guess <- unlist( with(l_seir_params,lapply(1:length(init_guess_exp), function(x)
  stat_pop_size*init_guess_exp[[x]]) ))

# solve algebraically: ~0.02 sec
tic()
l_seir_params$x_sol_alg <- nleqslv(x=l_seir_params$init_guess, 
                                   fn=solve_algebr_CoB_static_pop,
                                   jac=NULL, l_seir_params)
toc()

# prevalence
plot( (l_seir_params$x_sol_alg$x / 
        rep(colSums(matrix(l_seir_params$x_sol_alg$x,nrow = 5,byrow = T)),5))[1:36] )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# MCMC library

library(mcmc)
data(logit)
out_glm <- glm(y ~ x1 + x2 + x3 + x4, data = logit, family = binomial, x = TRUE)

# LLH calculation
# lupost_factory <- function(x, y) function(beta) {
#   eta <- as.numeric(x %*% beta)
#   logp <- ifelse(eta < 0, eta - log1p(exp(eta)), - log1p(exp(- eta)))
#   logq <- ifelse(eta < 0, - log1p(exp(eta)), - eta - log1p(exp(- eta)))
#   logl <- sum(logp[y == 1]) + sum(logq[y == 0])
#   return(logl - sum(beta^2) / 8)
# }

# lupost with all arguments
lupost_multivar <- function(x, y, beta) {
  eta <- as.numeric(x %*% beta)
  logp <- ifelse(eta < 0, eta - log1p(exp(eta)), - log1p(exp(- eta)))
  logq <- ifelse(eta < 0, - log1p(exp(eta)), - eta - log1p(exp(- eta)))
  logl <- sum(logp[y == 1]) + sum(logq[y == 0])
  return(logl - sum(beta^2) / 8)
}

# to get reproducible results
set.seed(42) 
# with multivar fcn
out_multivar <- metrop(obj = lupost_multivar,
              initial = as.numeric(coefficients(out_glm)), 
              nbatch = 1e3, x=out_glm$x, y=out_glm$y)
out_multivar$accept

### ### ### ### ### ### 

out_multivar <- metrop(obj=out_multivar, scale = 0.4, nbatch = 1e3, 
                       initial = as.numeric(coefficients(out_glm)), 
                       x=out_glm$x, y=out_glm$y)
out_multivar$accept

out_multivar <- metrop(out_multivar, nbatch = 1e4, 
                       initial = out_multivar$initial,
                       x=out_glm$x, y=out_glm$y)
t.test(out_multivar$accept.batch)$conf.int

# time series of chain
plot(ts(out_multivar$batch))
# autocorr plot
acf(out_multivar$batch)

tic(); out_multivar <- metrop(out_multivar, nbatch = 500, blen = 400,
                              initial = as.numeric(coefficients(out_glm)), 
                              x=out_glm$x, y=out_glm$y); toc()
# means of posteriors 
plot(apply(out_multivar$batch, 2, mean),out_glm$coefficients,
     xlim=c(0.3,1.25),ylim=c(0.3,1.25),col="red"); abline(a=0,b=1)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# adapt to our functions

# define fitting params
# l_fit_params <- list(p_F=0.95, sigma_F=1/2,slowprogr_baseval=1.7/1e3,
#                      slow_progr_expdep=0.04,k_recov=1/3,
#                      foi_init=list("India"=0.12,"Pakistan"=0.18,
#                                    "Bangladesh"=0.14,"Sub_Saharan_Africa"=0.15) ) 

# weave into metrop
# out_multivar <- metrop(obj = lupost_multivar,
#                        initial = as.numeric(coefficients(out_glm)), 
#                        nbatch = 1e3, x=out_glm$x, y=out_glm$y)
#
# LLH calc
# lupost_multivar(x=out_glm$x, y=out_glm$y, beta = as.numeric(coefficients(out_glm)) )

l_array <- c(p_F=0.5, sigma_F=1/2,slowprogr_baseval=1/1e3,
             slow_progr_expdep=0.04,k_recov=1/3, 
             India=0.12,Pakistan=0.18,
             Bangladesh=0.14,Sub_Saharan_Africa=0.15)

# fcn_calc_joint_all_groups_LLH(joint_params=joint_CoB_UK_params,
#                               list_cntr_spec_params=l_cntr_spec_params,
#                               list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
#                               fit_params_array = l_array,
#                               names_fit_params_array = names(l_array) )

out_metrop <- metrop(obj = fcn_calc_joint_all_groups_LLH,
                     initial = as.numeric(l_array),
                     nbatch = 1e3, scale = 1/1e4, # blen = 50, 
                     joint_params=joint_CoB_UK_params,
                     list_cntr_spec_params=l_cntr_spec_params,
                     list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
                     names_fit_params_array = names(l_array),
                     debug=T)
# scale as matrix
tic()
out_metrop_scalematr <- metrop(obj = fcn_calc_joint_all_groups_LLH,
                     initial = as.numeric(tail(out_metrop_scalematr$batch,1)), # as.numeric(l_array),
                     nbatch = 1e5, 
                     scale = diag( c(p_F=1/1e2, sigma_F=1/1e2,
                                     slowprogr_baseval=1/1e4,
                                     slow_progr_expdep=1/1e2,k_recov=1/1e3,
                                     India=1/1e3,Pakistan=1/1e3,
                                     Bangladesh=1/1e2,Sub_Saharan_Africa=1/1e2)/7 ), # blen=50
                     joint_params=joint_CoB_UK_params,
                     list_cntr_spec_params=l_cntr_spec_params,
                     list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
                     names_fit_params_array = names(l_array),
                     debug=T)
toc()
# 35244.743/1e5=0.35 sec/calculation
# plot time series
plot(ts(out_metrop_scalematr$batch)) # [1e3:2e3,]

data.frame(out_metrop_scalematr$batch) %>%
  setNames(names(l_array)) %>%
  rownames_to_column(var = "n_it") %>%
  pivot_longer(!n_it) %>%
  mutate(n_it=as.numeric(n_it),
         name=case_when(grepl("India",name) ~ "FOI.IND",
                        grepl("Pakistan",name) ~ "FOI.PAK",
                        grepl("Bangladesh",name) ~ "FOI.BGD",
                        grepl("Sub_Saharan_Africa",name) ~ "FOI.SSAfr",
                        .default = name)) %>%
ggplot(aes(x=n_it,y=value,group=1)) + geom_line() + facet_wrap(~name,scales = "free_y") +
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
paste0("output/inflow_progr_immigr/mcmc/joint_fits/foi_const/out_metrop_scalematr_1e5/","ts.png") %>%
  ggsave(width=33,height=16,units="cm")

# speed of convergence (as fraction of value)
plot( ts(( out_metrop_scalematr$batch[-1,]-
    out_metrop_scalematr$batch[-nrow(out_metrop_scalematr$batch),])/
  out_metrop_scalematr$batch[-nrow(out_metrop_scalematr$batch),]) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# drjacoby
# https://mrc-ide.github.io/drjacoby/articles/example.html
library(drjacoby); check_drjacoby_loaded()

# set random seed
set.seed(1)
# define true parameter values
# mu_true <- 3; sigma_true <- 2
# draw example data
# data_list <- list(x = rnorm(10, mean = 3, sd = 2))

# df_params <- define_params(name = "mu", min = -10, max = 10,
#                            name = "sigma", min = 0, max = Inf)

# define log-likelihood function
r_loglike <- function(params, data, misc) {
  # extract parameter values
  mu <- params["mu"]
  sigma <- params["sigma"]
  # calculate log-probability of data
  ret <- sum(dnorm(data$x, mean = mu, sd = sigma, log = TRUE))
  # return
  return(ret)
}

# define log-prior function
r_logprior <- function(params, misc) {
  # extract parameter values
  mu <- params["mu"]; sigma <- params["sigma"]
  # calculate log-prior
  ret <- dunif(mu, min = -10, max = 10, log = TRUE) +
    dlnorm(sigma, meanlog = 0, sdlog = 1.0, log = TRUE)
  # return
  return(ret)
}

# run MCMC
drjacob_output_mcmc <- run_mcmc(
                 data = list(x = rnorm(10, mean = 3, sd = 2) ),
                 df_params = define_params(name = "mu", min = -10, max = 10,
                      name = "sigma", min = 0, max = Inf),
                 loglike = r_loglike,
                 logprior = r_logprior,
                 burnin = 1e3,
                 samples = 1e3,
                 pb_markdown = TRUE)

plot_trace(drjacob_output_mcmc, show = "sigma", phase = "burnin")

# output as matrix
xx = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_fit_params,
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
  flag_reshape=F)

# function to calc likelihood
fcn_llh_joint_drjac <- function(params,data,misc) {
  # sum_data <- sum(data)
  names_fit_params_array <- names(params)
  l_params = c( params[setdiff(names_fit_params_array,
                               paste0("foi_init.",names(misc$list_cntr_spec_params)) )],
          foi_init=list(params[grep("foi",names(params),value = T)]) )
  names(l_params$foi_init) <- names(misc$list_cntr_spec_params)
  l_params$foi_init = as.list(l_params$foi_init)
  # print(l_params$foi_init)
  # if (F) {
  # CALC
  x_out = fcn_calc_joint_params_all_groups(
    joint_params=misc$joint_params,
    fit_params=l_params,
    list_cntr_spec_params=misc$list_cntr_spec_params,
    list_ets_all_cntrs=misc$list_ets_all_cntrs,
    flag_reshape=F)
  
  sum(unlist(lapply(names(x_out), function(x_n) x_out[[x_n]]$LLH)))
  # }
}

# test
fcn_llh_joint_drjac(params = unlist(l_mcmc_loop$priors$means),
                    data = NA,
          misc = list("list_cntr_spec_params"=l_cntr_spec_params,
                      "list_ets_all_cntrs"=l_data$l_ets_plot_multi_cntr,
                      "joint_params"=joint_CoB_UK_params))

# priors
# probability calc from prior
fcn_prior_llh_drjac <- function(params, misc) {
  sum(log(misc$llh_function(prop_par=params,
                            prior_means=unlist(misc$priors$means),
                            prior_SD=misc$priors$SD,
                            param_up_lims=misc$priors$param_upper_lims)))
}

# test
fcn_prior_llh_drjac(params = unlist(l_mcmc_loop$priors$means),
                    misc = list(llh_function=calc_prior_prob,
                                priors=l_mcmc_loop$priors) )

# calc_prior_prob(prop_par=l_int_mcmc$proposedx, 
#                 prior_means=unlist(list_mcmc_params$priors$means), 
#                 prior_SD=list_mcmc_params$priors$SD,
#                 param_up_lims=list_mcmc_params$priors$param_upper_lims)

# 
# list(x=unlist(lapply(names(l_cntr_spec_params), 
#                      function(x) c(as.matrix(l_data$l_ets_plot_multi_cntr[[x]]$matr_ets[,-(1:2)])) )))

df_params_min_max <- data.frame(name=names(unlist(l_mcmc_loop$priors$means)),
                                min=c(p_F=0, sigma_F=0,slowprogr_baseval=0,
                                      slow_progr_expdep=0,k_recov=0, 
                                      foi_init.India=0,foi_init.Pakistan=0,
                                      foi_init.Bangladesh=0,foi_init.Sub_Saharan_Africa=0),
                                max=c(p_F=Inf, sigma_F=Inf,slowprogr_baseval=Inf,
                                      slow_progr_expdep=Inf,k_recov=Inf,
                                      foi_init.India=Inf,foi_init.Pakistan=Inf,
                                      foi_init.Bangladesh=Inf,foi_init.Sub_Saharan_Africa=Inf))
rownames(df_params_min_max) <- c()

out_drjacob <- run_mcmc(
  data = list(x=1),
  df_params = df_params_min_max,
  loglike = fcn_llh_joint_drjac,
  logprior = fcn_prior_llh_drjac,
  burnin = 10,
  samples = 100,
  pb_markdown = TRUE,
  misc = list("llh_function"=calc_prior_prob,
              "priors"=l_mcmc_loop$priors,
              "list_cntr_spec_params"=l_cntr_spec_params,
              "list_ets_all_cntrs"=l_data$l_ets_plot_multi_cntr,
              "joint_params"=joint_CoB_UK_params) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# 2016-18 prevalences

lapply(c(2011,2021), function(flag_ons)
lapply(names(l_cntr_spec_params), function(x)
left_join(l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
  filter(year %in% as.numeric(ifelse.zoo(flag_ons==2011,2009:2011,2016:2018))) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) %>%
  mutate(age_num=as.numeric(age)) %>%
    rename(case=value),
l_data$l_ONS_data[[ifelse(flag_ons==2011,"ons_2021_ethn_age_ROB","ons_2021_ethn_age_ROB")]] %>%
  filter(Ethnicity %in% gsub("_","-",x) & grepl("foreign",ROB)) %>%
  mutate(age_num=as.numeric(agegroup)) %>%
  rename(pop=value) ) %>%
  mutate(rate=100*case/pop) ) ) %>%
  bind_rows() %>%
ggplot(aes(x=age,y=rate,group=year,color=year)) + facet_wrap(~Ethnicity) +
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("% of popul") + 
  ggtitle( paste0("2009-2011/2016-2018",
                 " case numbers per 2011/2021 census popul") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","prevalence_forborn_2011_2021_census.png") %>%
  ggsave(width=33,height=22,units="cm")

# normalise by inflows
lapply(c(1,3,5,10,15), function(n_yr_lag) 
  lapply(names(l_cntr_spec_params), function(x)
left_join(
  l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
    group_by(year,age) %>%
    summarise(value=sum(value)) %>%
    complete(age) %>% rename(year_ets=year) %>%
    mutate(age_num=as.numeric(age)),
  data.frame(sapply(seq(1,ncol(l_cntr_spec_params[[x]]$m_inflow_total_volumes),by=2), 
           function(i) rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes[,i:(i+1)]))) %>% 
            mutate(year=1975:2025) %>% # filter(year %in% 1996:2018) %>%
      pivot_longer(!year,names_to = "age_num") %>% 
      mutate(age_num=as.numeric(gsub("X","",age_num)),
             year_ets=year+n_yr_lag) %>%
      rename(year_imm_data=year,n_imm=value) ) %>%
  mutate(Ethnicity=x,rate=value/n_imm,lag_yrs=n_yr_lag) ) ) %>% 
  bind_rows() %>% # filter(age_num<=9) %>%
ggplot(aes(x=age,y=rate,group=year_ets,color=year_ets)) + 
  facet_grid(lag_yrs~Ethnicity) + # scales = "free_y"
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("cases / imm inflow") + 
  geom_hline(yintercept = c(1/100,1/10,1),color="red",linewidth=1/2,alpha=1/2) +
  scale_x_discrete(breaks=show_every_nth(n=2)) + scale_y_log10() +
  ggtitle( paste0("2006-2018 case numbers per immigrant inflow N yrs ago") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme

# ETS cases
lapply(names(l_cntr_spec_params), function(x) 
  l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
    group_by(year,age) %>%
    summarise(value=sum(value)) %>%
    complete(age) %>% 
    mutate(Ethnicity=x) ) %>%
  bind_rows() %>%
  group_by(Ethnicity,year) %>%
  mutate(prop=value/sum(value,na.rm=T)) %>%
ggplot(aes(x=age,y=value,group=year,color=year)) + 
  facet_wrap(~Ethnicity,scales="free_y") + # 
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("# cases") + 
  scale_y_log10() + #scale_x_discrete(breaks=show_every_nth(n=2)) + # 
  ggtitle( paste0("2006-2018 case numbers (foreign_born)") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","foreign_born_case_numbers.png") %>%
  ggsave(width=33,height=25,units="cm")

# PLOT
lapply(names(l_cntr_spec_params), function(x) 
data.frame(sapply(
  seq(1,ncol(l_cntr_spec_params[[x]]$m_inflow_total_volumes),by=2), 
        function(i) rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes[,i:(i+1)]))) %>% 
  mutate(year=1975:2025) %>% # filter(year %in% 1996:2018) %>%
  pivot_longer(!year,names_to="age_num") %>%
  mutate(age_num=as.numeric(gsub("X","",age_num)),
         age=unique(l_data$l_ets_plot_multi_cntr$India$df_ets_plot$age)[age_num],
         Ethnicity=x) ) %>%
  bind_rows() %>%
  filter(year %in% 1991:2018 & year %% 3 == 2) %>%
ggplot(aes(x=age,y=value,group=year,color=year)) + 
  facet_wrap(~Ethnicity,scales="free_y") + # 
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("# immigrants") + 
  scale_y_log10() + # scale_x_discrete(breaks=show_every_nth(n=2)) + # 
  ggtitle( paste0("2006-2018 immigration") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","immigr_inflows_byage_2006_2018.png") %>%
  ggsave(width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# mcmc diagnost with coda
# install.packages("coda"); library(coda)

mcmcTrace <- mcmc(df_mcmc_params %>% select(l_mcmc_loop$fit_col_names))
summary(mcmcTrace)
1 - rejectionRate(mcmcTrace)

effectiveSize(mcmcTrace)
# plot(mcmcTrace)

# all iters (incl rejected)
if (F) {
df_mcmc_params %>% 
    select(contains(l_mcmc_loop$fit_col_names)) %>%
    rownames_to_column(var="it") %>% 
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    # filter(it>1500) %>%
ggplot(aes(x=it,y=value,group=1)) + facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_trace.png") %>%
    ggsave(width=33,height=16,units="cm")
}

# geom_hline(data=data.frame(name=rep(l_mcmc_loop$fit_col_names,1),
#         value=with(l_mcmc_loop$priors,c(param_lower_lims))) %>% # ,param_upper_lims
#         filter(!is.infinite(value)),aes(yintercept=value),color="red") +

if (F) {
  # steps when mcmc moves
  df_mcmc_params %>% # filter(ACCEPT) %>%
    select(l_mcmc_loop$fit_col_names) %>%
    rownames_to_column(var = "it") %>%
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    group_by(name) %>%
    mutate(diff_val=value-lag(value),
           diff_val_prop=diff_val/lag(value)) %>%
  ggplot(aes(x=it,y=diff_val_prop,group=1)) + 
    facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + 
    ylab("") + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_parvalfractchange.png") %>%
    ggsave(width=33,height=16,units="cm")
}
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot(mcmcTrace)
mcmcTraceBurned <- burnAndThin(mcmcTrace, burn =250)
autocorr.plot(mcmcTraceBurned)

plotEssBurn(mcmcTrace)


# adaptive MCMC
l_adapt <- list()
l_adapt$scaling = 1
l_adapt$scaling_max=10
l_adapt$n_accept=0; l_adapt$accept_rate=0
l_adapt$threshold=0.2
l_adapt$it_ct=0
l_adapt$length=1e5
l_adapt$thinning_const=l_adapt$length/100
l_adapt$thin=l_adapt$length/l_adapt$thinning_const
l_adapt$offset_const=l_adapt$threshold*2.5
l_adapt$exp_base=1-1/l_adapt$thinning_const

for (i in 1:l_adapt$length) {
  if (runif(1,min = 0,max = 1)>(1-l_adapt$threshold)) {
    l_adapt$n_accept=l_adapt$n_accept+1 }
  # thinning
  if( (i %% l_adapt$thin)==0){
    l_adapt$it=i/l_adapt$thin
    l_adapt$it_ct=l_adapt$it_ct+1
    # psav[it,]=p_curr
    # adaptive MCMC
    if(i>l_adapt$thin*2){
      # covariance_matrix=cov(psav[1:it,])
      l_adapt$accept_rate <- l_adapt$n_accept/i
      l_adapt$offset[l_adapt$it_ct] = l_adapt$accept_rate-l_adapt$offset_const
      # l_adapt$scaling = exp( log(l_adapt$scaling) + (0.9999)^(i)*(acceptance/(i)-0.234))
      l_adapt$scaling = l_adapt$scaling*exp( (l_adapt$exp_base^i)*l_adapt$offset[l_adapt$it_ct] )
      l_adapt$scaling = min(l_adapt$scaling, l_adapt$scaling_max)
      l_adapt$scaling_vect[l_adapt$it_ct] = l_adapt$scaling
    }
  }
}

plot(l_adapt$scaling_vect[1:(l_adapt$thinning_const/10)],ylim=c(0,1),cex=1/3,type="b")
abline(h=c(0,1),col="red")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# truncated distrib in mcmc

m_prop_distr <- matrix(NA,ncol = length(unlist(l_mcmc_loop$priors$means)),nrow = 1e3)

for (k_t in 1:nrow(m_prop_distr)) {
  tic(); m_prop_distr[k_t,] <- fcn_prop_distrib_covar(list_mcmc_loop = l_mcmc_loop,
    list_int_mcmc=l_int_mcmc); toc()
  print(k_t)
}

colnames(m_prop_distr) <- names(unlist(l_mcmc_loop$priors$means))
# k_recov
hist(m_prop_distr[,"k_recov"],breaks = 20)
hist(df_mcmc_params$k_recov,breaks = 20)
#
hist(m_prop_distr[,"slowprogr_baseval"],breaks=20)
hist(df_mcmc_params$slowprogr_baseval,breaks = 20)
