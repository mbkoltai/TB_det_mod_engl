# PARAMETERs
params_TB_nonlin_noagestruct <- c(
  "birth"=birth_rate,
  "tot_immigr"=tot_imm_rate,
  # target pop size
  "tot_pop"=N_t,
  # FoI terms
  "beta"=5, "alpha"=1/2,
  # proportion fast progressors (set to 100% bc model struct is that first always L_F)
  "prop_L_f"=0.086,
  # prevalence of latent TB in immigrants
  "preval_immigr"=1/5,
  # mortality rates
  "mu"=mort_rate,
  "mu_TB_P_u"=2/10, "mu_TB_EP_u"=2/10,
  "mu_TB_P_tr"=2/10, "mu_TB_EP_tr"=2/10,
  # Latent -> preclin progr rate
  "sigma_S"=6/1e4,"sigma_F"=0.086,
  # L_f -> L_s transition
  # "d_Lf_Ls"=0.87,
  # proportion pulmonary disease
  "prop_pulm"=0.65,
  # testing rate of preclinical and latent
  "r_test_L"=0,
  # preclin -> clin disease rate
  "zeta_P"=1/10, "zeta_EP"=1/10,
  # natural recovery rates from preclin and clin disease
  "phi_pre"=1/10, "phi_P"=1/10, "phi_EP"=1/10,
  # symptoms to treatment rate (3 months = 1/4 yr)
  "delta_tr_P"=4, "delta_tr_EP"=4,
  # dropout from treatment rate (3 months = 1/4 yr)
  "delta_do_P"=0.05, "delta_do_EP"=0.05,
  # treatment
  "tau_A"=2, "tau_L"=3,
  # suscept to reinfection
  "theta"=1/3,
  # relapse timescale (~2 years)
  "rho"=1/2,
  # % relapse-prone of recoveries
  "p_relapse"=5/100)

# description of parameters
param_dict <- c(
  "birth"="number of births per year",
  "tot_immigr"="number of immigrants per year",
  "tot_pop"="equil. population",
  "beta"="transmissibility", 
  "alpha"="relative inf.ness preclin. pulm.",
  "preval_immigr"="prevalence LTBI immigrants",
  "mu"="baseline mortality rate per year", 
  "mu_TB_P_u"="mortality of untreated clin. pulm.", 
  "mu_TB_EP_u"="mortality of untreated clin. extrapulm.",
  "mu_TB_P_t"="mortality of treated clin. pulm.", 
  "mu_TB_EP_t"="mortality of treated clin. extrapulm.",
  "prop_L_f"="% fast progr.",
  "sigma_S"="slow progr. latent to preclin.",
  "sigma_F"="fast progr. latent to preclin.",
  # "d_Lf_Ls"="L_f -> L_s",
  "prop_pulm"="% pulmon. cases",
  "r_test_L"="latent+preclin. testing/treatm.",
  "zeta_P"="pulm. preclin. to clin.",
  "zeta_EP"="extrapulm. preclin. to clin.",
  "phi_pre"="natural recovery from preclin.",
  "phi_P"="clin. pulm. natural recovery", 
  "phi_EP"="clin. extrapulm. natural recovery",
  "delta_tr_P"="symptoms to treatm pulm.",
  "delta_tr_EP"="symptoms to treatm extrapulm.",
  "delta_do_P"="treatment dropout pulm.",
  "delta_do_EP"="treatment dropout extrapulm.",
  "tau_A"="treatment rate clinical",
  "tau_L"="treatment rate latent",
  "theta"="relative suscept. reinf.",
  "rho"="rate of relapse",
  "p_relapse"="proportion relapse-prone" )

print_par_table=F
# table of parameters
param_table <- data.frame(name=names(param_dict),meaning=array(param_dict),
                          value=signif(array(params_TB_nonlin_noagestruct),3))
# save_kable(kable(param_table,format="html"),file = "output/ODE_tests/param_table.png")
n_insert <- 4 # n_char_lim <- 20; # 
meaning_w_spaces <- unlist(lapply(array(param_dict), function(x) {
  word_ls <- strsplit(x, " ")[[1]]; n_ins <- min(n_insert,length(word_ls));
  if (nchar(x)>n_char_lim) { word_ls[n_ins] <- paste0("\n",word_ls[n_ins])};
  return(paste(word_ls, collapse = " ")) })); names(meaning_w_spaces) <- names(param_dict)

# SAVE as image
if (print_par_table){
  lapply(c("knitr","kableExtra","webshot"), library, character.only=T)
  # install.packages("magick")
  # Sys.setenv(OPENSSL_CONF="/dev/null")
  kable(param_table %>% mutate(meaning=meaning_w_spaces), "html") %>%
    kable_styling(font_size = 25, latex_options = "striped",full_width = F) %>%
    row_spec(row =0:nrow(param_table), color="black") %>%
    column_spec(1:3, border_right = TRUE,color="black") %>%
    # save
    save_kable("output/ODE_tests/param_table.png")
}
