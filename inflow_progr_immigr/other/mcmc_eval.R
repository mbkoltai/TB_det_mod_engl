### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_params$cntr_spec`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# LOAD data inputs
# or LOAD all params from saved files
# source("inflow_progr_immigr/functions/create_param_lists.R")
load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# check inflow type
l_params$joint$assumed_imm_flow
# c("grad","zero","same")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# check if parameters consistent wth imm start year setting
# l_params$joint$imm_flow_sim_start_yr
l_params <- fcn_check_params_dep_imm_start_yr(list_param = l_params)
