## Modelling the Tuberculosis Disease Burden in Migrants from High-Incidence Countries in England 2006-2018

This is a deterministic-compartmental model of the TB burden in England from 2006 to 2018 in the four migrant groups that represented most of the TB disease burden (Bangladeshis, Indians, Pakistanis, Sub-Saharn Africans). The model complements [this manuscript](https://docs.google.com/document/d/1sT_zyQeMCoDa5AxJXlDEMD9-IbvdBscidqNcsB8hnjU/).

We used the [Enhanced Tuberculosis Surveillance](https://www.gov.uk/government/statistics/reports-of-cases-of-tb-to-uk-enhanced-tuberculosis-surveillance-systems-2000-to-2024/reports-of-cases-of-tb-to-uk-enhanced-tuberculosis-surveillance-systems-england-2000-to-2024-report) (ETS) dataset on case incidence to infer parameters of the model by Bayesian inference, using an adaptive MCMC algorithm. The model was fitted to the the following dimensions of the ETS dataset: calendar year, ethicity, age and time-since-entry.\
The four ethnic groups are treated as separate, so transmission occurs within the groups. Parameters are fitted jointly to the data. Some parameters are specific to ethnic groups, such as the coefficients for the baseline levels of the force of infection (FoI) and the exponential decline of the FoIs. The biological parameters, like progression rates from latent infection to active disease, are fitted jointly and are the same across all groups.

### Guide to scripts

At the top of the folder [inflow_progr_immigr/](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/) there are scripts to run and evaluate the model. 

- [trans_mod_joint_fit_single.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/trans_mod_joint_fit_single.R): script for individual simulations, setting parameters manually or by using the mean values of MCMC runs. This script has a number of plotting functions to visualise results for individual simulations. 
- [mcmc_eval.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/mcmc_eval.R): evaluating multiple MCMC chains for a given *model structure*, ie. for one model set-up, with a given set of fixed parameters and linear/nonlinear transmission mechanism 
- [trans_mod_joint_mcmc.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/trans_mod_joint_mcmc.R): script to run an individual MCMC chain from within R studio and evaluate/plot the results 

<!---
- [multiple_setup_eval.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/multiple_setup_eval.R): evaluating MCMC results across *multiple* model structures, creating plots for manuscript
--->

There are two *Rdata* files included in this folder: *l_params.Rdata* and *l_params_nonlin.Rdata*, for the linear and nonlinear model setups, respectively. These are parameterisations and other global settings that need to be loaded to run the individual simulations or MCMC chains from the scripts above.

The subfolder [functions/](https://github.com/mbkoltai/TB_det_mod_engl/tree/main/inflow_progr_immigr/functions) contains files with the R functions that encode the model itself, and some auxiliary/helper function files. The file [inflow_progr_immigr_functions.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/functions/inflow_progr_immigr_functions.R) is the main file that contains most functions used.\
The core function implementing the transmsission model is *run_joint_alg_dde_model()*, for one ethnic group. For some large matrix multiplications this function calls the helper C files [helpers.c](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/functions/helpers.c) and [helpers.so](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/functions/helpers.so).\
The adaptive MCMC algorithm is encoded by the function *fcn_run_mcmc()*.\
If the plotting theme settings do not load properly, run the file [load_plot_theme.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/functions/load_plot_theme.R)

In the folder [auxiliary_files](https://github.com/mbkoltai/TB_det_mod_engl/tree/main/auxiliary_files) we have scripts that were used to run MCMC chains from the command line: 
- [run_mcmc_cluster_multipar.sh](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/auxiliary_files/run_mcmc_cluster_multipar.sh): PBS job shell script used to submit MCMC jobs to the cluster via qsub, eg. with `qsub -J 1-8 -v PARAM_FILE=auxiliary_files/param_list/cobtrendfit_uktrendfit_2010_foicobconst_foiukconst_NONLIN.csv auxiliary_files/run_mcmc_cluster_multipar.sh` 
- [run_mcmc_LOCAL_multipar.sh](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/auxiliary_files/run_mcmc_LOCAL_multipar.sh): local execution shell script for MCMC simulations (not on cluster), a sample command is `bash auxiliary_files/run_mcmc_LOCAL_multipar.sh auxiliary_files/param_list/param_list_foicob_foiuk_fixed_expdecay.csv 1 &` 
- [trans_mod_mcmc_terminal.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/auxiliary_files/trans_mod_mcmc_terminal.R): R script that launches MCMC simulations 
- [auxiliary_files/param_list/](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/auxiliary_files/param_list/): folder containing csv files that define the initial conditions for MCMC runs

We uploaded the outputs of the MCMC simulations for one model setup in [repo_output/cobtrendfit_uktrendfit_2000_foicobconst_foiukconst_NONLIN](https://github.com/mbkoltai/TB_det_mod_engl/tree/main/repo_output/cobtrendfit_uktrendfit_2000_foicobconst_foiukconst_NONLIN), which can be evaluated by the [mcmc_eval.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/mcmc_eval.R) script.

Loading one of the Rdata files in this folder also loads the list *l_mcmc*, and this can be used for parameterising and plotting individual simulations, from the file [trans_mod_joint_fit_single.R](https://github.com/mbkoltai/TB_det_mod_engl/blob/main/inflow_progr_immigr/trans_mod_joint_fit_single.R).  
Make sure to set the path to `repo_output/cobtrendfit_uktrendfit_2000_foicobconst_foiukconst_NONLIN/`, because by default it is set to some local path that you will not have in the repo.  
If plotting does not work at first, reload the plotting settings by `source("inflow_progr_immigr/functions/load_plot_theme.R")`