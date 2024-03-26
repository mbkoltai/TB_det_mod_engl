# mcmc

# RUN SIMULATION
source("ODEs/inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")

# run simul
# create dataframe of incident cases
tic(); source("ODEs/inflow_progr_immigr/functions/create_incid_df.R"); toc()

