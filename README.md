## Deterministic age-structured model of TB in England

This is a deterministic-compartmental model of TB importation and transmission for England.  
The ethnic groups (as defined by ONS) that represent most of the national TB burden are treated as separate, so transmission occurs within the groups. 
Parameters are fitted jointly to the data. 
Some parameters are specific to ethnic groups, such as the coefficients for the baseline levels of the force of infection (FoI) and the exponential decline of the FoIs. 
The biological parameters, like progression rates from latent infection to active disease, are fitted jointly and are the same across all groups.
The model is age-structured, includes a detailed representation of immigration and emigration processes, including tracking of the time-since-entry in years.

### Guide to scripts

At the top of the folder _inflow_progr_immigr/_ there are scripts to run and evaluate the model. 
- trans_mod_joint_fit_single.R: script for individual simulations, setting parameters manually or by using the mean values of MCMC runs. This script has a number of plotting functions to visualise results for individual simulations.
- trans_mod_joint_mcmc.R: script to run an individual MCMC chain from within R studio and evaluate/plot the results
- mcmc_eval.R: evaluating multiple MCMC chains for the same _model structures_, that is, for a given set of fixed parameters and linear/nonlinear transmission mechanism
- multiple_setup_eval.R: evaluating MCMC results across _multiple_ model structures, creating plots for manuscript

There are two _Rdata_ files included in this folder as well, _l_params.Rdata_ and _l_params_nonlin.Rdata_ these are sample parameterisations that should be loaded to run the individual simulations or MCMC chains from the scripts above.

The subfolder _functions/_ contains files with the R functions that encode the model itself, and some auxiliary/helper function files.
The file _inflow_progr_immigr_functions.R_ is the main file that contains most functions used.  
The core function implementing the transmsission model is _run_joint_alg_dde_model()_, for one ethnic group. 
For a particularly large matrix multiplication this function calls the helper C files _helpers.c_ and _helpers.so_.  
The adaptive MCMC algorithm is encoded by the function _fcn_run_mcmc()_.