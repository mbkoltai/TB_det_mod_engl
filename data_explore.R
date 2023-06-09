# explore data

# load some settings (libraries, plotting settings)
source("fcns/fcns.R")

# "background/lshtm-tbmg-tbvax-pub-c021804/"
IND_path <- "other_models/lshtm-tbmg-tbvax-pub-c021804/single-country-IND/"
IND_post_params <- read_csv(paste0(IND_path,"processing_files/param_sets/IND_params.csv"))

# get median/mean/CI95
IND_post_params_summ_stat <- IND_post_params %>% select(!nhits) %>% pivot_longer(!c(uid)) %>%
  group_by(name) %>% 
  summarise(mean=mean(value),median=median(value),
            ci95_l=quantile(value,probs=2.5/100),ci95_u=quantile(value,probs=97.5/100)) %>%
  mutate_if(is.numeric, ~ signif(., 3))

# join with priors
india_progr_rate_priors <- read_csv("background/india_progr_rate_priors.csv")
# all priors:
india_all_priors <- read_csv(paste0(IND_path, "countries/IND/parameters/input.csv"))

india_prior_post_estims <- left_join(india_progr_rate_priors, 
          IND_post_params_summ_stat %>% 
            rename_with(~ paste0(.,"_poster"),contains(c("mean","median","ci95_l","ci95_u"))))
# write
write_csv(india_prior_post_estims,"output/india_prior_post_estims.csv")

