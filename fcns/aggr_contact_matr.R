# libraries
library(socialmixr); library(wpp2019)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# functions
# get age structure of country ----------------------------------------------------------
fun_cntr_agestr <- function(i_cntr,i_year,age_low_vals,age_high_vals){
  age_groups=data.frame(age_low=seq(0,75,5), age_high=c(seq(4,74,5),100))
  if (!any((.packages()) %in% "wpp2019")) {library(wpp2019)}; if (!exists("popF")) {data("pop")}
  cntr_agestr=data.frame(agegroups=popF[popF$name %in% i_cntr,"age"],
                         values=popF[popF$name %in% i_cntr,i_year] + popM[popM$name %in% i_cntr,i_year])
  agegr_truthvals=sapply(strsplit(as.character(cntr_agestr$agegroups),"-"),"[[",1) %in% age_groups$age_low
  N_tot=cntr_agestr$values[agegr_truthvals]
  N_tot[length(N_tot)]=N_tot[length(N_tot)]+sum(cntr_agestr$values[!agegr_truthvals])
  N_tot=N_tot*1e3; # N_tot
  data.frame(age_low=age_low_vals, age_high=age_high_vals,values=N_tot, 
             duration=(age_high_vals-age_low_vals)+1) %>% mutate(proportion=values/sum(values))
}
# create reduced contact matrix ----------------------------------------------------------
fun_create_red_C_m <- function(C_m_full,model_agegroups,orig_age_groups_duration,orig_age_groups_sizes){
  n_age <- nrow(model_age_groups)
  C_m=matrix(0,nrow=n_age, ncol=n_age)
  rownames(C_m)=model_agegroups$agegroup_name; colnames(C_m)=model_agegroups$agegroup_name
  for (i_row in 1:n_age){
    for (j_col in 1:n_age){
      # we are merging or splitting age groups, there are 3 possibilities for an age group in the NEW matrix:
      # 1) same 2) smaller than the group in original CM 3) larger than group in the original CM
      # (it is an *average* of contacts per person, and we have no resolution within age bands)
      #
      # if the 'i' group (C[i,j]) is the *same* as original or *smaller* contact rate UNCHANGED
      if (model_agegroups$wpp_agegroup_low[i_row]==model_agegroups$wpp_agegroup_high[i_row]) {
        # if contact (j) group same or smaller as original
        if (model_agegroups$wpp_agegroup_low[j_col]==model_agegroups$wpp_agegroup_high[j_col]) {
          # proportionality by 'time window' size (age x to x+n)
          f_dur=model_agegroups$duration[j_col]/orig_age_groups_duration[model_agegroups$wpp_agegroup_high[j_col]]
          C_m[i_row,j_col]=(C_m_full[model_agegroups$wpp_agegroup_low[i_row],
                                     model_agegroups$wpp_agegroup_low[j_col]])*f_dur
          # print("'i' group (C[i,j]) is the same/smaller as original & 'j' group same/smaller as original"); 
        } else { 
          # contact numbers BY contact groups (j) we need to SUM
          group_span=model_agegroups$wpp_agegroup_low[j_col]:model_agegroups$wpp_agegroup_high[j_col]
          agegroup_weights=orig_age_groups_sizes[group_span]/sum(orig_age_groups_sizes[group_span])
          C_m[i_row,j_col]=sum(C_m_full[i_row,group_span]) # agegroup_weights*
          # print("'i' group (C[i,j]) is the *same* as original or *smaller* & 
          #       'j' is larger than original group"); print(c(i_row,j_col))
        } # end of 'i' smaller or same as original
      } else { 
        # if 'i' in C[i,j] is a bigger age band -> weighted average of the contact rates of participant groups
        group_span=model_agegroups$wpp_agegroup_low[i_row]:model_agegroups$wpp_agegroup_high[i_row]
        agegroup_weights=orig_age_groups_sizes[group_span]/sum(orig_age_groups_sizes[group_span])
        # if 'j' is same/smaller -> contact rate with original group proportionally divided
        if (model_agegroups$wpp_agegroup_low[j_col]==model_agegroups$wpp_agegroup_high[j_col]) {
          f_dur=model_agegroups$duration[j_col]/orig_age_groups_duration[model_agegroups$wpp_agegroup_high[j_col]]
          C_m[i_row,j_col]=
    sum((orig_age_groups_sizes[group_span]/sum(orig_age_groups_sizes[group_span]))*C_m_full[group_span,j_col])*f_dur
          # print("'i' group (C[i,j]) is bigger age band than original & 
          #       'j' is same as original group"); print(c(i_row,j_col))
          
        } else {
          # if 'j' larger -> SUM of contacts by contact groups
          j_group_span=model_agegroups$wpp_agegroup_low[j_col]:model_agegroups$wpp_agegroup_high[j_col]
          # contact numbers BY participant groups we need to AVERAGE (proport to pop size) over
          # contact numbers BY contact groups we need to SUM
    C_m[i_row,j_col]=sum(agegroup_weights*unlist(lapply(group_span, function(x) sum(C_m_full[x,j_group_span]))))
          # print("'i' group (C[i,j]) is bigger age band than original & 
          #       'j' is bigger than original group"); print(c(i_row,j_col))
          
        }
      }
      
    } 
  }
  C_m 
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# RUN FUNCTIONS
age_limits <- c(0,5,20,65)
age_group_names <- paste0(age_limits,"-", c(age_limits[2:length(age_limits)],99))
sel_cntr <- "United Kingdom"
model_age_groups <- data.frame(agegroup_name=age_group_names, duration=diff(c(age_limits,120)),
                               wpp_agegroup_low=c(1,2,5,14), wpp_agegroup_high=c(1,4,13,16),
                               popul=pop_age(wpp_age(sel_cntr, 2015), age.limit=age_limits)$population)
# age group population sizes corresponding to [Prem 2021] matrices
standard_age_groups <- fun_cntr_agestr(i_cntr = sel_cntr,i_year="2015",
                                       age_low_vals = seq(0,75,5),age_high_vals = c(seq(4,74,5),120))

# load CONTACT MATRICES from [Prem 2021]
# download rdata file from:
# https://github.com/kieshaprem/synthetic-contact-matrices/tree/master/output/syntheticmatrices
load("data/contact_all.rdata") 
# full contact matrix
C_m_full <- contact_all[["GBR"]]

# modify contact matrix to correspond to our age groups
C_m_merged_nonrecipr <- fun_create_red_C_m(C_m_full=C_m_full,
                                           model_agegroups=model_age_groups,
                                           orig_age_groups_duration=standard_age_groups$duration,
                                           orig_age_groups_sizes=standard_age_groups$values)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# matrices are `contact_all$GHA` ...
# df_cntr_table = data.frame(country=unique("United Kigdom"),
#                            COUNTRY_CODE="UK") %>%
#   mutate(country_sub=case_when(
#     COUNTRY_CODE %in% "UK" ~ "GBR", TRUE ~ COUNTRY_CODE))
# # extract matrices from `contact_all`
# cm_list <- lapply(df_cntr_table$country_sub, function(x) contact_all[[x]])
# names(cm_list) <- df_cntr_table$country

# download 
# orig_agegroups <- colnames(readRDS("data/UK_contact_matrix_sum.RDS"))
# xx <- as.numeric(gsub("\\+","",unlist(lapply(orig_agegroups, function(x) strsplit(x, split ="-")[[1]][1]))))
# cm_polymod_uk <- contact_matrix(polymod, countries="United Kingdom", age.limits=xx)$matrix
# cm_polymod_uk_merged <- contact_matrix(polymod, countries="United Kingdom", age.limits = c(0, 5, 20,65))$matrix
