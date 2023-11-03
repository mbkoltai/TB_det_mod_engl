### ### ### ### ### ### ### ### ### ### ### ### ### ### 
source("fcns/fcns.R")
# demographic inputs
# ONS 2021 census: 6 ethnicity of interest, foreign-born/UK-born
#  (White, Indian, Bangl, Pakistani, Black-Afr, Chinese)
sel_ethn_code <- c("African: African","Bangladeshi","Chinese","Indian","Pakistani",
                   "White") # "White: Other White","White: English"
# 10-15 yr age groups
ons_custom_filtered_2021 <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-11-01T12 27 58Z.csv") 
ons_2021_ethn_age_ROB <- fcn_ons_census_agegr_ethn(ons_custom_filtered_2021,
              sel_ethn_grps_ins_code = c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White"))

# PLOT
sel_var <- c("Observation","perc_pop")[2]
xx <- ons_2021_ethn_age_ROB %>% 
  group_by(ethnicity,ROB) %>% summarise(max_obs=max(Observation),tot_pop=sum(Observation)) %>% rowwise() %>%
  mutate(x_val=ifelse(grepl("foreign",ROB),-1,1)*ifelse(
                      grepl("perc",sel_var),10,3/4*max_obs)/ifelse(grepl("perc",sel_var),1,1e3),
         y_val=ifelse(grepl("foreign",ROB),1,length(ons2021_age_groups)),
         lab_val=paste0(round(tot_pop/1e3),"K"))
# PLOT
ons_2021_ethn_age_ROB %>% ggplot() +
  geom_bar(aes(x=ifelse(grepl("foreign",ROB),-get(sel_var),get(sel_var))/ifelse(grepl("perc",sel_var),1/100,1e3),
               y=agegroup,fill=ROB),color="black",stat="identity",linewidth=1/4) + 
  facet_wrap(~ethnicity,scales="free_x") +
  geom_text(data=xx,aes(x=x_val,y=y_val,label=lab_val)) +
  xlab(ifelse(sel_var %in% "perc_pop","% popul","thousand ppl")) + ylab("") + theme_bw() + standard_theme
# save
ggsave(paste0("output/demogr_migration_data_plots/ONS_2021_census/ethnicity_",
              ifelse(sel_var %in% "perc_pop","perc_pop","abs_num"),".png"), width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# IBM input files

url_list <- paste0("https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/",
                   c("starting_pop_2011_L_6c.txt",
                     "births_2011-2060_L_6c.txt",
                     "mort_2011-2060_L_6c_Ext.txt",
                     "EmmSurvModelParams_3v6c_ForIBM.txt",
                     "JointAgeSexDistr_3v6c_ForIBM.txt",
                     "ImmediateSettlement_6c_forIBM.txt",
                     "immigs_2011-2060_L_6c.txt",
                     "EmmRates_2011-2060_L_6c.txt"))

data_col_dict <- read_csv("data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# starting pop: starting_pop_2011_L_6c.csv

if (!file.exists("data/demogr_migration_data/IBM/reformat_txt_to_csv/starting_pop_2011_L_6c.csv")) {
response <- GET(url=url_list[1], add_headers(Authorization=paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt"); data_row <- grep("Data:", all_lines)
starting_pop_2011_L_6c <- read_tsv("datafile.txt", skip = data_row)
starting_pop_2011_L_6c <- starting_pop_2011_L_6c[-nrow(starting_pop_2011_L_6c),]
file.remove("datafile.txt")
# write
write_csv(starting_pop_2011_L_6c,
          "data/demogr_migration_data/IBM/reformat_txt_to_csv/starting_pop_2011_L_6c.csv")
} else {
            starting_pop_2011_L_6c <- read_csv(
                 "data/demogr_migration_data/IBM/reformat_txt_to_csv/starting_pop_2011_L_6c.csv")
}

# plot (ROB=0 -> NON-UK-BORN)
sel_var <- c("Value","perc_pop")[1]
if(grepl("Value",sel_var)) {
  max_log <- floor(log2(max(starting_pop_2011_L_6c$Value)/1e3))
  y_scale_vals <- c(-2^(max_log:1),0,2^(1:max_log))
    # seq.default(-round(max(starting_pop_2011_L_6c$Value)/1e4)*10,
    #                               round(max(starting_pop_2011_L_6c$Value)/1e4)*10, by=10)
  } else {     y_scale_vals <- -5:8 }

starting_pop_2011_L_6c %>% rowwise() %>%
  mutate(ROB_name=data_col_dict$meaning[data_col_dict$name %in% "ROB"][match(ROB,
          data_col_dict$num_value[data_col_dict$name %in% "ROB"])],
         Sex=factor(data_col_dict$meaning[data_col_dict$name %in% "Sex"][match(Sex,
              data_col_dict$num_value[data_col_dict$name %in% "Sex"])])) %>%
  group_by(Ethnicity,ROB,Sex) %>% mutate(perc_pop=100*Value/sum(Value)) %>%
ggplot(aes(x=Age,y=ifelse(ROB==1,get(sel_var),-get(sel_var))*ifelse(sel_var %in% "Value",1/1e3,1),
           color=Sex,linetype=factor(ROB_name),group=interaction(ROB_name,Sex))) + 
  geom_line(linewidth=1.1) + facet_wrap(~Ethnicity,scales="free_y") + 
  geom_hline(yintercept=0,linewidth=1/3) + labs(color="",linetype="RoB") +
  scale_y_continuous(breaks=y_scale_vals,labels=abs(y_scale_vals)) +
  scale_linetype_manual(values=c("solid","dotted")) +# scale_linewidth_manual(values=c(1,1.3)) +
  ylab(paste0(ifelse(sel_var %in% "Value","thousand individuals","% population"))) + # ," (>0 means UK-born)"
  theme_bw() + standard_theme
# save
ggsave(paste0("output/demogr_migration_data_plots/IBM/starting_pop_2011_L_6c_",
              ifelse(sel_var %in% "perc_pop","perc_pop","abs_num"),".png"),
       width=33,height=22,units="cm")

# AGGREGATE 
# starting_pop_2011_aggr <- starting_pop_2011_L_6c %>% 
#   mutate(age_grp=cut(Age,breaks=c(age_cutpoints,121),right=F))
# group_by(Year,Ethnicity,Sex,age_grp) %>% summarise(value=mean(Value)) %>%
#   rowwise() %>%  mutate(Sex=ifelse(Sex==0,
#                     data_col_dict$meaning[data_col_dict$name %in% "sex"][
#                       data_col_dict$num_value[data_col_dict$name %in% "sex"]==0 ],
#                     data_col_dict$meaning[data_col_dict$name %in% "sex"][
#                       data_col_dict$num_value[data_col_dict$name %in% "sex"]==1 ]))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# EmmSurvModelParams_3v6c_ForIBM

# EmmSurvModelParams_3v6c_ForIBM.txt
# Re-emigration parameters by entry year, visa category and ethnicity. 
# Generated by python script MY_analysis.py, section: Generate emigration survival parameter file. 
# For immigration and emigration of non-UK-born populations for 
# [Indian, Chinese, Pakistani, Bangladeshi, Black-African]

# LOAD DATA
if (!file.exists("data/demogr_migration_data/IBM/reformat_txt_to_csv/EmmSurvModelParams_3v6c_ForIBM.csv")){
response <- GET(url=url_list[grepl("EmmSurv",url_list)], 
                add_headers(Authorization=paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt")
EmmSurvModelParams_3v6c_ForIBM <- read_tsv("datafile.txt", skip=grep("Data:", all_lines))
file.remove("datafile.txt")
EmmSurvModelParams_3v6c_ForIBM <- EmmSurvModelParams_3v6c_ForIBM[-nrow(EmmSurvModelParams_3v6c_ForIBM),]
write_csv(EmmSurvModelParams_3v6c_ForIBM,
          "data/demogr_migration_data/IBM/reformat_txt_to_csv/EmmSurvModelParams_3v6c_ForIBM.csv")
} else {
  EmmSurvModelParams_3v6c_ForIBM <- read_csv(
    "data/demogr_migration_data/IBM/reformat_txt_to_csv/EmmSurvModelParams_3v6c_ForIBM.csv")  
}


# EXPLANATION
# see here: 
# https://hub.ovh2.mybinder.org/user/
# jamestruscott-jupyterbinder-bee75in9/doc/tree/EmigrationModel/EmigFitting.ipynb
# These are not data but parameter value estimates
# the emigration numbers are calculated by the yrly change in valid visas
# fitted by a logistic survival curve
# sigma(t) = 0.5*(1 - tanh(k*(t-delta)/2))
# then cumulative 'survival' (still in country), S(t):
# S(t) = p + (1-p)*sigma(t)/sigma0
# meaning of ParamIndex:
# ParamIndex = {0,1,2,3} -> {p, k, δ, I0}

# plot the function w/ example values
# x_vals <- seq.default(0,5,length.out=100); plot(x_vals,0.2+(1-0.2)*(1-tanh(x_vals)))

# what is in it? Summary of all columns
l_summ <- bind_rows(
  lapply(lapply(1:(ncol(EmmSurvModelParams_3v6c_ForIBM)-1), 
                function(x) data.frame(table(EmmSurvModelParams_3v6c_ForIBM[,x])) ), function(x)
                  data.frame(varname=colnames(x)[1],x %>% rename(categ=!!sym(colnames(x)[1])) ) ))

# plot (varname, categ, Freq)
l_summ %>%
ggplot() + facet_wrap(~varname,scales = "free") + 
  geom_bar(aes(x=categ,y=Freq),stat="identity") + 
  theme_bw() + standard_theme

# delta smaller than (-1)?
# EmmSurvModelParams_3v6c_ForIBM %>% 
#   mutate(Param=c("p", "k", "δ", "I0")[ParamIndex+1],
#         delta_neg=ifelse(ParamIndex==2,ifelse(Value<(-1),T,F),NA)) %>%
#   group_by(Visa,Country,EntryYear) %>% 
#   mutate(delta_neg=ifelse(any(delta_neg),T,F)) %>%
#   filter(delta_neg) %>%
# ggplot(aes(x=EntryYear,fill=Visa,y=Value)) + facet_grid(Param~Country,scales = "free") + 
#   geom_bar(stat="identity",position=c("dodge","stack")[1],color="black",linewidth=1/16) +
#   ylab("parameter value") + labs(fill="") + # scale_x_continuous(expand=expansion(0.03,0)) + 
#   theme_bw() + standard_theme + theme(legend.position="top")

emigr_parnames <- c("p", "k", "δ")

# parameters
EmmSurvModelParams_3v6c_ForIBM %>%
  mutate(Param=c(emigr_parnames,"I0")[ParamIndex+1],Value=ifelse(Value==-1,NA,Value)) %>%
  filter(!Param %in% "I0" & !(Param %in% "δ" & Value>10)) %>%
  group_by(EntryYear,Country) %>% mutate(no_par_est=all(is.na(Value))) %>%
  filter(!(no_par_est)) %>% # filter(!is.na(Value)) %>%
ggplot(aes(x=EntryYear,color=Visa,y=Value)) + facet_grid(Param~Country,scales = "free_y") + 
  # geom_bar(aes(fill=Visa),stat="identity",position = c("dodge","stack")[1],color="black",linewidth=1/16) +
  geom_line() + geom_point(shape=21) + # geom_vline(xintercept =(2004:2019)+1/2,linewidth=1/6) + 
  scale_x_continuous(expand=expansion(0.03,0)) + ylab("parameter value") + labs(fill="") +
  theme_bw() + standard_theme + theme(legend.position="top",strip.text = element_text(size=14))
## save
ggsave(paste0("output/demogr_migration_data_plots/IBM/EmmSurvModelParams_3v6c_ForIBM_lineplot",".png"),
       width=33,height=22,units="cm")

# summary table
emigr_param_summ <- EmmSurvModelParams_3v6c_ForIBM %>% 
  mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1],Value=ifelse(Value==-1,NA,Value)) %>%
  filter(!Param %in% "I0" & !is.na(Value)) %>% group_by(Param,Visa,Country) %>%
  summarise(ci95_low=quantile(Value, probs=0.025,na.rm=T),
            median=median(Value,na.rm=T), mean=mean(Value,na.rm=T),
            ci95_up=quantile(Value, probs=0.975,na.rm=T)) %>%
  pivot_longer(c(ci95_low,mean,median,ci95_up)) %>% 
  pivot_wider(names_from=Param)

# arrivals (I0) per year
EmmSurvModelParams_3v6c_ForIBM %>% # ungroup() %>%
  mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1]) %>%
  filter(Param %in% "I0") %>%
ggplot(aes(x=EntryYear,fill=Visa,y=Value)) + facet_wrap(~Country,scales = "free_y") + 
  geom_bar(stat="identity",position = c("dodge","stack")[2],color="black",linewidth=1/16) +
  # geom_vline(xintercept =(2004:2019)+1/2,linewidth=1/6) + 
  scale_y_continuous(expand=expansion(0.01,0)) + ylab("# immigrants") + labs(fill="") +
  theme_bw() + standard_theme + theme(legend.position="top")
## save
ggsave(paste0("output/demogr_migration_data_plots/IBM/EmmSurvModelParams_3v6c_ForIBM_I0",".png"),
       width=33,height=22,units="cm")

# generate flows
# S(t) = p + (1-p)*0.5*(1 - tanh(k*(t-delta)/2))
# norm factor: sigma0 = 0.5*(1 - tanh(k*(0-delta)/2))
t_vals <- seq.default(0,10,length.out=21)
plot(t_vals,with(data=list(delta=4,k=1,p_val=1/2,t=t_vals),
     expr=p_val + (1-p_val)*(0.5/(0.5*(1-tanh(k*(0-delta)/2))))*(1-tanh(k*(t-delta)/2))),
     type="b",ylab="S(t)")
# sigmoidal ((delta^k)/(delta^k+t^k) can also work)
# plot(t_vals, with(data=list(delta=4,k=4,p_val=1/2,t=t_vals),
#        expr=p_val+(1-p_val)*(delta^k)/(delta^k+t^k) ),
#      type="b",ylab="S(t)")

em_surv_parsets <- unique((EmmSurvModelParams_3v6c_ForIBM %>% 
  mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1]) %>%
  group_by(Country,Visa,EntryYear) %>% mutate(n_parset=cur_group_id()))$n_parset)

# loop to generate flows
outl_pars <- c(); l_outflows <- list()
for (k_par in em_surv_parsets) {
  xx <- EmmSurvModelParams_3v6c_ForIBM %>% 
    mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1]) %>%
    group_by(Country,Visa,EntryYear) %>% 
    mutate(n_parset=cur_group_id(),wrong_fit=any(Value==(-1))) %>%
    filter(n_parset==k_par)
  if (any(xx$wrong_fit)) {
      par_list[emigr_parnames] <- l_outflows[[k_par-1]][1,emigr_parnames]
      message(paste0("NA param:", k_par))
      # if () break
  } else {
  # extract params
  par_list <- as.list(xx$Value); names(par_list) <- xx$Param
  # check if not outlier (defined here as outside CI95)
  par_med <- emigr_param_summ[grepl("ci95|median",emigr_param_summ$name),] %>%
    filter(Country %in% xx$Country & Visa %in% xx$Visa)
  sel_pars <- EmmSurvModelParams_3v6c_ForIBM %>% 
    filter(Country %in% xx$Country & Visa %in% xx$Visa & Value!=(-1) & ParamIndex<3) %>%
    mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1])
  outl_vals <- lapply(emigr_parnames, function(x) boxplot.stats((sel_pars %>% filter(Param %in% x))$Value)$out )
  names(outl_vals) <- emigr_parnames
  rr <- unlist(lapply(emigr_parnames, function(x) outl_vals[x] %in% par_list[x] ) )
    # unlist(lapply(emigr_parnames, function(x) 
    #                   { par_list[x] > par_med[grepl("up",par_med$name),x] | 
    #                     par_list[x] < par_med[grepl("low",par_med$name),x]  } ) )
  if (any(rr)) { 
    outl_pars[length(outl_pars)+1] <- k_par
    message(paste0("outlier param:", k_par))
    par_list[emigr_parnames] <- par_med[grepl("median",par_med$name),emigr_parnames]  }
  }
  
  par_list <- as.list(c(par_list,"sigma0"=with(data=par_list,expr=0.5*(1-tanh(k*(0-δ)/2)))))
  # generate time series
  # S(t) = p + (1-p)*(0.5/sigma0)*(1 - tanh(k*(t-delta)/2))
  t_vals <- unique(xx$EntryYear):2019
  time_series <- with(data=par_list,
                      expr=I0*(p + (1-p)*(0.5/sigma0)*(1 - tanh(k*((0:(length(t_vals)-1))-δ)/2))) )
  l_outflows[[k_par]] <- data.frame(xx[1,c("Country","Visa","EntryYear","n_parset")],
                                    p=par_list$p,k=par_list$k,δ=par_list$δ,
                                    year=t_vals,I_t=time_series)
}

I_t_flows_EmmSurvModelParams_3v6c <- bind_rows(l_outflows)
# save output
write_csv(I_t_flows_EmmSurvModelParams_3v6c,
          file="output/demogr_migration_data_plots/IBM/I_t_flows_EmmSurvModelParams_3v6c.csv")

# add up outputs (separate by visa categ & RoB)
I_t_flows_EmmSurvModelParams_3v6c %>% filter(year<2020) %>%
ggplot(aes(x=year,y=I_t/1e3,group=EntryYear)) + geom_line(alpha=2/3) + 
  facet_grid(Country~Visa,scales="free_y") + ylab("thousand ppl (still in country)") + 
  theme_bw() + standard_theme

# add up outputs (separate by RoB)
I_t_flows_EmmSurvModelParams_3v6c %>% filter(year<2020) %>%
  group_by(year,Country,EntryYear) %>% summarise(I_t=sum(I_t)) %>%
ggplot(aes(x=year,y=I_t/1e3,fill=EntryYear)) + 
  geom_bar(color="black",stat="identity",linewidth=1/4) + # geom_line(alpha=2/3) + 
  facet_wrap(~Country,scales="free_y") + ylab("thousand ppl (still in country)") + 
  theme_bw() + standard_theme

# inflows/outflows
inflow_outflow_EmmSurvModelParams_3v6c <- I_t_flows_EmmSurvModelParams_3v6c %>% filter(year<2020) %>% 
  select(Country,year,Visa,EntryYear,I_t) %>%
  mutate(inflow=ifelse(year==EntryYear,I_t,NA)) %>%
  group_by(Country,Visa,EntryYear) %>% mutate(outflow=lag(I_t,n=1,order_by=year)-I_t) %>%
  select(!I_t) %>% pivot_longer(cols=c(inflow,outflow)) %>% filter(!is.na(value)) 
# plot
inflow_outflow_EmmSurvModelParams_3v6c %>%
  group_by(Country,Visa,year,name) %>% summarise(value=sum(value)) %>% 
ggplot(aes(x=year,y=ifelse(grepl("in",name),value,-value)/1e3,fill=Visa)) + 
  geom_bar(stat="identity",color="black",linewidth=1/4) +
  facet_wrap(~Country,scales="free_y") + xlab("") + ylab("thousand ppl (inflow/outflow)") + 
  theme_bw() + standard_theme
## save
ggsave(paste0("output/demogr_migration_data_plots/IBM/EmmSurvModelParams_3v6c_ForIBM_inflow_ouflow.png"),
       width=33,height=22,units="cm")

# output from IBM
IBM_outflows <- read_csv("data/demogr_migration_data/IBM/tmp.csv",
                         col_names = c("label", "year", "eth", "age", "outflow")) %>%
  mutate(Country=data_col_dict$meaning[grepl("Ethnic",data_col_dict$name)][eth+1])

IBM_outflows %>% filter(year<2020) %>%   
  group_by(eth,year,Country) %>%
  summarise(value=sum(outflow)) %>%
ggplot(aes(x=year,y=value/1e3)) + 
  geom_bar(stat="identity",color="black",linewidth=1/4) + # 
  geom_line(data=inflow_outflow_EmmSurvModelParams_3v6c %>% filter(grepl("out",name)) %>%
              group_by(year,Country) %>% summarise(value=sum(value)) %>% 
              mutate(Country=gsub("_","-",ifelse(grepl("Bang",Country),"Bangladeshi",Country))),color="red") + 
  facet_wrap(~Country,scales="free_y") + xlab("") + ylab("outflows (thousand ppl)") + 
  theme_bw() + standard_theme
## save
ggsave(paste0("output/demogr_migration_data_plots/IBM/IBM_outflows.png"),
       width=33,height=22,units="cm")

# are these 2 a constant ratio?
left_join(inflow_outflow_EmmSurvModelParams_3v6c %>% 
              filter(grepl("out",name)) %>%
              group_by(year,Country) %>% summarise(value=sum(value)) %>% 
              mutate(Country=gsub("_","-",ifelse(grepl("Bang",Country),"Bangladeshi",Country))), 
          IBM_outflows %>% filter(year<2020) %>% group_by(year,Country) %>%
            summarise(value_ibm=sum(outflow))) %>%
  filter(!is.na(value_ibm)) %>% mutate(r=value/value_ibm) %>%
ggplot(aes(x=year,y=r,color=Country)) + geom_line(linewidth=1.3) + geom_point(size=2) +
  theme_bw() + standard_theme

# no, it's changing

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# emigration rates for UK-born popul + non-UK-born Whites

if (!file.exists("data/demogr_migration_data/IBM/reformat_txt_to_csv/EmmRates_2011-2060_L_6c.txt")) {
  response <- GET(url=url_list[grepl("EmmRate",url_list)], 
                  add_headers(Authorization=paste("Bearer", Sys.getenv("GITHUB_PAT"))))
  writeBin(content(response, "raw"), "datafile.txt")
  # Read the entire TSV file as lines + Find the row number containing "Data:"
  all_lines <- read_lines("datafile.txt"); data_row <- grep("Data:", all_lines)
  EmmRates_2011_2060_L_6c <- read_tsv("datafile.txt", skip = data_row)
  EmmRates_2011_2060_L_6c <- EmmRates_2011_2060_L_6c[-nrow(EmmRates_2011_2060_L_6c),]
  file.remove("datafile.txt")
  # write
  write_csv(EmmRates_2011_2060_L_6c,
            "data/demogr_migration_data/IBM/reformat_txt_to_csv/EmmRates_2011-2060_L_6c.txt")
} else {
  EmmRates_2011_2060_L_6c <- read_csv(
    "data/demogr_migration_data/IBM/reformat_txt_to_csv/EmmRates_2011-2060_L_6c.txt")            
}

# starting population
ons_2011_total_pops <- left_join(
  starting_pop_2011_L_6c %>% group_by(Ethnicity,ROB) %>%
    summarise(value=sum(Value)) %>% mutate(Ethnicity=gsub("_","-",Ethnicity)),
  data_col_dict %>% filter(name %in% "ROB") %>% 
    select(num_value,meaning) %>% rename(ROB=num_value)) 

# compare to 2021
ons_2021_total_pops <- ons_2021_ethn_age_ROB %>% 
  group_by(Ethnicity,ROB) %>% summarise(value=sum(Observation)) %>%
  mutate(ROB=ifelse(grepl("foreign",ROB),"Non-UK","UK"))

# plot
bind_rows(
  ons_2011_total_pops %>% select(!ROB) %>% rename(ROB=meaning) %>% mutate(year=2011),
  ons_2021_total_pops %>% mutate(year=2021)  ) %>%
ggplot(aes(x=value/1e6,y=ROB,fill=factor(year),color=factor(year))) + # ifelse(ROB==0,-1,1)*
  geom_bar(aes(x=value/1e6,y=ROB,fill=factor(year),color=factor(year)),
           stat="identity",position="dodge",color="black",linewidth=1/8,width=0.9) + 
  # geom_point(size=7,position=position_dodge2(width=3/4)) + # 
  facet_wrap(~Ethnicity,scales = "free_x") + 
  geom_text(aes(x=1.12*value/1e6,label=round(value/1e6,2)),
            position=position_dodge2(width=3/4),color="black",size=6) + # geom_hline(yintercept=(3/2)) +
  ylab("") + xlab("million ppl") + labs(fill="") + # scale_x_log10(expand=expansion(0.01,0.06)) +
  scale_x_continuous(expand = expansion(mult=c(0,0.12))) + theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=18), # coord_cartesian(clip = "off") +
        axis.title.x=element_text(size=19),legend.text=element_text(size=17),
        strip.text=element_text(size=18))
# save
ggsave(paste0("output/demogr_migration_data_plots/IBM/ons_2011_2021_aggreg_BAR.png"), 
       width=40,height=22,units="cm")


# emigr_2011_2060_aggr <- EmmRates_2011_2060_L_6c %>%
#   mutate(age_grp = cut(Age,breaks=age_gr_lims,right=F)) %>%
#   group_by(Year,Ethnicity,Sex,ROB,age_grp) %>% summarise(value=mean(Value)) %>%
#   mutate(# ethn=data_col_dict$meaning[data_col_dict$name %in% "ethnicity"][
#     # data_col_dict$num_value[data_col_dict$name %in% "ethnicity"] %in% Ethnicity],
#     Sex=data_col_dict$meaning[data_col_dict$name %in% "sex"][
#       data_col_dict$num_value[data_col_dict$name %in% "sex"] %in% Sex],
#     ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB"][
#       data_col_dict$num_value[data_col_dict$name %in% "ROB"] %in% ROB]) %>%
#   group_by(Year,Ethnicity,Sex,ROB) %>%
#   mutate(perc_pop=value/sum(value))
# 
# # we are only using this for 1) UK-born groups 2) non-UK-born Whites
# emigr_2011_2060_aggr %>%
#   filter(ROB %in% "UK" | (ROB %in% "Non-UK" & Ethnicity %in% "White")) %>%
#   group_by(Year,Ethnicity,ROB,age_grp) %>% summarise(value=sum(value)) %>%
#   ggplot(aes(x=Year,y=value*1e3)) + facet_wrap(fct_rev(ROB)~Ethnicity,scales="free_y") + 
#   geom_bar(aes(fill=fct_rev(age_grp)),stat="identity",color="black",linewidth=1/10) + 
#   geom_point(data=data.frame(Year=2011,ROB="UK",value=150/1e3,age_grp="[0-5)"),color=NA) +
#   xlab("") + ylab("emigrations per thousand popul") +
#   standard_theme + theme_bw()
# # SAVE
# ggsave(paste0("output/demogr_migration_data_plots/emigr_2011_2060_facet_by_ROB_ethn_fill_by_age.png"), 
#        width=33,height=22,units="cm")
# 
# # men women separately
# emigr_2011_2060_aggr %>%
#   filter(ROB %in% "UK" | (ROB %in% "Non-UK" & Ethnicity   %in% "White")) %>%
#   mutate(value=ifelse(Sex %in% "male",-value,value)) %>%
#   ggplot(aes(x=Year,y=value*1e3)) + facet_wrap(fct_rev(ROB)~Ethnicity,scales="free_y") + 
#   geom_bar(aes(fill=fct_rev(age_grp)),stat="identity",color="black",linewidth=1/10) + 
#   geom_point(data=data.frame(Year=2011,ROB="UK",value=c(50/1e3,-50/1e3),age_grp="[0-5)"),color=NA) +
#   geom_hline(yintercept = 0,linewidth=1/2) +
#   xlab("") + ylab("emigration per 1000 popul (<0=men, >0 women)") + labs(fill="age group") +
#   scale_x_continuous(expand=expansion(0.03,0)) + standard_theme + theme_bw()
# # SAVE
# ggsave(paste0("output/demogr_migration_data_plots/emigr_2011_2060_facet_by_ROB_ethn_fill_by_age_menwomensepar.png"), 
#        width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality data
# response <- GET(url=url_list[3], add_headers(Authorization=paste("Bearer", Sys.getenv("GITHUB_PAT"))))
# writeBin(content(response, "raw"), "datafile.txt")
# # Read the entire TSV file as lines + Find the row number containing "Data:"
# all_lines <- read_lines("datafile.txt"); data_row <- grep("Data:", all_lines)
# mort_2011_2060_L_6c_Ext <- read_tsv("datafile.txt", skip = data_row); file.remove("datafile.txt")
# read in mortality data
mort_2011_2060_L_6c_Ext <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("mort_",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="mort_2011_2060_L_6c_Ext.csv")

# aggregate mortality
mort_percap_rate_2011 <- left_join(mort_2011_2060_L_6c_Ext %>% filter(Year==2011 & Age<101), 
                          starting_pop_2011_L_6c %>% rename(pop_size=Value)) %>% 
  mutate(age_grp=cut(Age,breaks=c(0,age_cutpoints,121),right=F)) %>%
  group_by(age_grp,Ethnicity,ROB) %>% mutate(prop_tot_pop=pop_size/sum(pop_size)) %>%
  group_by(age_grp,Ethnicity,ROB) %>% summarise(value=sum(Value*prop_tot_pop)) %>%
  rowwise() %>% mutate(ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB" & 
                                   data_col_dict$num_value==ROB])
  
  
