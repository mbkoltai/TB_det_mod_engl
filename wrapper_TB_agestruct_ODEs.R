# age-structured TB model
# rm(list=ls())
# load libraries
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib","lhs","socialmixr","httr"), 
       library, character.only=T)
# load bespoke functions
source("fcns/fcns.R")

# state variables
varnames_all <- c("S","L_f","L_s",
                  "preP","preEP",
                  "P_u","EP_u","P_tr","EP_tr",
                  "R_t","R_l")

# Contact matrix
age_cutpoints <- c(0,5,15,25,35,45,65)
contact_data <- contact_matrix( polymod, countries = "United Kingdom",
  age.limits = age_cutpoints, symmetric = TRUE )
contact_matrix <- t(contact_data$matrix)
demography_vector <- contact_data$demography$population
cm <- (contact_matrix / max(Re(eigen(contact_matrix)$values))) # 
cm_per_infectedpop <- cm/demography_vector

# mortality data
data_col_dict <- read_csv("data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv")
# response <- GET(url=url_list[3], add_headers(Authorization=paste("Bearer", Sys.getenv("GITHUB_PAT"))))
# writeBin(content(response, "raw"), "datafile.txt")
# # Read the entire TSV file as lines + Find the row number containing "Data:"
# all_lines <- read_lines("datafile.txt"); data_row <- grep("Data:", all_lines)
# mort_2011_2060_L_6c_Ext <- read_tsv("datafile.txt", skip = data_row); file.remove("datafile.txt")
# read in mortality data
mort_2011_2060_L_6c_Ext <- read_csv(mort_2011_2060_L_6c_Ext,
   "data/demogr_migration_data/IBM/reformat_txt_to_csv/mort_2011_2060_L_6c_Ext.csv")
# read in population sizes in 2011
url_list <- paste0("https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/",
                   c("starting_pop_2011_L_6c.txt",
                     "births_2011-2060_L_6c.txt",
                     "mort_2011-2060_L_6c_Ext.txt",
                     "EmmSurvModelParams_3v6c_ForIBM.txt",
                     "JointAgeSexDistr_3v6c_ForIBM.txt",
                     "ImmediateSettlement_6c_forIBM.txt",
                     "immigs_2011-2060_L_6c.txt",
                     "EmmRates_2011-2060_L_6c.txt"))
# starting pop
response <- GET(url=url_list[1], add_headers(Authorization=paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt"); data_row <- grep("Data:", all_lines)
starting_pop_2011_L_6c <- read_tsv("datafile.txt", skip = data_row); file.remove("datafile.txt")
# write
write_csv(starting_pop_2011_L_6c,
          "data/demogr_migration_data/IBM/reformat_txt_to_csv/starting_pop_2011_L_6c.csv")
# calculate relative proportion within age groups

# aggregate mortality
mort_2011_2060_aggr <- mort_2011_2060_L_6c_Ext %>% 
  mutate(age_grp=cut(Age,breaks=c(age_cutpoints,121),right=F))
  group_by(Year,Ethnicity,Sex,age_grp) %>% summarise(value=mean(Value)) %>%
  rowwise() %>% 
  mutate(Sex=ifelse(Sex==0,
                    data_col_dict$meaning[data_col_dict$name %in% "sex"][
                      data_col_dict$num_value[data_col_dict$name %in% "sex"]==0 ],
                    data_col_dict$meaning[data_col_dict$name %in% "sex"][
                      data_col_dict$num_value[data_col_dict$name %in% "sex"]==1 ]))


# birth rates
birth_rates = t(t(rep(0,nrow(cm)))); birth_rates[1] = 1e3

# variable numerical indices
state_var_inds <- lapply(1:length(varnames_all), function(x) (1:nrow(cm))+(x-1)*nrow(cm))
names(state_var_inds) <- paste0(varnames_all,"_index")

# load parameters
source("ODEs/params_TB_agestruct_ODE.R")
# load ODE function
source("ODEs/TB_agestruct_ODE.R")

# solve as ODE
# init conds
initial_state <- c(round(tot_pop_size*demography_vector/sum(demography_vector))-100,
  rep(100,nrow(cm)),rep(0,nrow(cm)*length(varnames_all)-2*nrow(cm)))
# run
start <- Sys.time(); 
sol <- ode(y=initial_state,times=seq(0,2e2,by=1/12), func=TB_agestruct_ODE, 
                           parms=params_TB_agestruct)
time_sim <- Sys.time()-start; print(time_sim)
# as dataframe
solution_TB_agestruct_ODE <- sol %>% as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(comp=factor(varnames_all[floor((as.numeric(name)-1)/7)+1],levels=varnames_all),
         agegrp=((as.numeric(name)-1) %% 7)+1)
# output
# PLOT compartm dynamics
agegr_names <- gsub("-NA)","+",unlist(lapply(1:length(age_cutpoints), 
                  function(x) paste0("[",age_cutpoints[x],"-",age_cutpoints[x+1],")") )))
solution_TB_agestruct_ODE %>% filter(time %% 1==0) %>%
  mutate(agegrp=agegr_names[agegrp]) %>%
ggplot(aes(x=time,y=value,group=agegrp,color=factor(agegrp))) + geom_line() + 
  facet_wrap(~comp,scales="free_y") + labs(color="") +
  ylab("# individuals") + theme_bw() # + scale_y_log10() # scales="free_y" # + scale_y_log10()
## save
ggsave(paste0("output/ODEs/simul_test.png"), width=33,height=22,units="cm")

# final state
solution_TB_agestruct_ODE %>% filter(time %in% max(time))

