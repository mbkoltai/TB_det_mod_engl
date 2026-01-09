#nohup Rscript trans_mod_LHS_terminal.R --n_iter=1e4 --param_file=lhs_params.json > \
#output/inflow_progr_immigr/LHS/logs/log_file.log 2>&1 &

#
# nohup Rscript trans_mod_LHS_terminal.R --n_iter=1000 \
#   --params='[["p_F", 0, 1, "linear"], \
#   ["sigma_F", 0, 1.5, "linear"], \
#   ["slow_progr_expdep", 1e-4, 1e-2, "log"], \
#   ["cob_trend_coeff", 0, 1, "linear"], \
#   ["uk_trend_coeff", 0, 1, "linear"], \
#   ["cob_trend_yr", 1990, 2015, "int"], \
#   ["uk_trend_yr", 1990, 2015, "int"], \
#   ["foi_cob.India", 1e-5, 1e-3, "log"], \
#   ["foi_cob.Pakistan", 1e-5, 1e-3, "log"], \
#   ["foi_cob.Bangladesh", 1e-5, 1e-3, "log"], \
#   ["foi_cob.Sub_Saharan_Africa", 1e-5, 1e-3, "log"], \
#   ["foi_uk.India", 1e-5, 1e-3, "log"], \
#   ["foi_uk.Pakistan", 1e-5, 1e-3, "log"], \
#   ["foi_uk.Bangladesh", 1e-5, 1e-3, "log"], \
#   ["foi_uk.Sub_Saharan_Africa", 1e-5, 1e-3, "log"]]' > log_file.log 2>&1 &

# load main functions
load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
options(dplyr.summarise.inform=FALSE)

# create list
l_lhs <- list()

args <- commandArgs(trailingOnly = TRUE)
# l_lhs$params_json <- args[grep("^--params=", args)]
# l_lhs$param_str <- sub("^--params=", "", l_lhs$params_json)
l_lhs$param_info <- jsonlite::fromJSON(
  sub("^--param_file=", "", args[grep("^--param_file=", args)]))
l_lhs$param_info <- as.data.frame(l_lhs$param_info)
colnames(l_lhs$param_info) <- c("name", "min", "max", "type")
l_lhs$param_info <- l_lhs$param_info %>% 
              mutate(min=as.numeric(min),
                     max=as.numeric(max))

print("l_lhs$param_info: "); print(l_lhs$param_info)

l_lhs$n_samples <- as.integer(sub("^--n_iter=", "", args[grep("^--n_iter=", args)]))

# Generate LHS matrix
l_lhs$lhs_matrix <- randomLHS(l_lhs$n_samples, nrow(l_lhs$param_info))

# Scale each LHS column to parameter range
l_lhs$scale_param <- function(x, min, max, type) {
  if (type == "linear") return(min + x*(max-min))
  if (type == "log") return(10^(log10(min) + x * (log10(max) - log10(min))))
  if (type == "int") return(round(min + x * (max - min)))
}

# Apply scaling
l_lhs$param_samples <- with(l_lhs, as.data.frame(
  Map(function(i) {
    scale_param(lhs_matrix[, i], param_info$min[i], param_info$max[i], param_info$type[i])
  }, seq_len(nrow(param_info)))
))

# Assign column names
colnames(l_lhs$param_samples) <- l_lhs$param_info$name

if (F) {
# check distribs
l_lhs$param_samples %>%
  pivot_longer(cols=everything(),names_to="parameter",values_to="value") %>%
  ggplot(aes(x=value)) +
  geom_density(fill="steelblue",alpha=0.5) +
  facet_wrap(~parameter, scales="free") +
  theme_minimal()
}

# keep fixed params
l_params$joint$fixed_param_vals <- l_params$joint$fixed_param_vals[setdiff(l_params$joint$all_adj_params,
  unique(gsub(paste0(paste0(".",l_params$joint$cntr_names),collapse="|"),"",colnames(l_lhs$param_samples))))]

# RUN LHS
l_lhs$param_samples <- l_lhs$param_samples %>% mutate(post_LLH=NA)
  
tic()
for (k_row in 1:nrow(l_lhs$param_samples)) {

# create param list
ll <- fcn_add_caption_l_fit_param(
  list_pars = l_params,
  list_fit_param = create_named_param_list(
    joint_params = l_params$joint,
    single_val_pars = c( unlist(l_lhs$param_samples[k_row,] %>% 
                         select(!matches("foi_|LLH")) ), 
                         unlist(l_params$joint$fixed_param_vals) ),
    foi_cob = setNames(nm=l_params$joint$cntr_names,unlist((l_lhs$param_samples[k_row,] %>% 
                      select(contains("foi_cob"))))), 
    foi_uk = setNames(nm=l_params$joint$cntr_names,unlist((l_lhs$param_samples[k_row,] %>% 
                      select(contains("foi_uk")))) )   )
  )

# calc
ll$run <- fcn_calc_joint_params_all_groups(
  joint_params=l_params$joint,
  fit_params=ll,
  list_cntr_spec_params=l_params$cntr_spec,
  list_data=l_params$data, # l_ets_truncated,
  flag_reshape=F,
  LLH_age_struct=list(calc=F,LLH=F) )

# all likelihoods
l_lhs$param_samples$post_LLH[k_row] <- unlist(lapply(ll$run, `[[`, "LLH")) %>% sum()
if (k_row %% 50 == 0) {print(k_row); print("LLH:"); print(round(l_lhs$param_samples$post_LLH[k_row])) }

}
toc()

# SAVE 
l_lhs$filename <- gsub("slowprogrexpdep","slowprogr",gsub("foi_","",with(
  list(x=fcn_signif_small_vals(colMeans(l_lhs$param_samples %>% select(!contains("LLH")) ),n_sig=2)), 
  paste0( gsub("\\.","",
    fcn_shorten_geogr_names( gsub("SubSaharanAfrica","Sub_Saharan_Africa",
    gsub("_","",names(x))) ) ),x,collapse ="_") )))

  print(paste0("save: ",l_lhs$filename))
  save(list=c("l_params","l_lhs"),
       file=paste0("output/inflow_progr_immigr/LHS/",l_lhs$filename,".Rdata") )


# Define parameters: name, min, max, type
# l_lhs$param_info <- tribble(
#   ~name,                    ~min,      ~max,      ~type,
#   "p_F",                   0,         1,         "linear",
#   "sigma_F",               0,         1.5,       "linear",
#   "slow_progr_expdep",     1e-4,      1e-2,      "log",
#   "cob_trend_coeff",       1e-2,      1,         "linear",
#   "uk_trend_coeff",        1e-2,      1,         "linear",
#   "cob_trend_yr",          1990,      2015,      "int",
#   "uk_trend_yr",           1990,      2015,      "int",
#   "foi_cob.India",         1e-5,      1e-2,      "log",
#   "foi_cob.Pakistan",      1e-5,      1e-2,      "log",
#   "foi_cob.Bangladesh",    1e-5,      1e-2,      "log",
#   "foi_cob.Sub_Saharan_Africa", 1e-5, 1e-2,     "log",
#   "foi_uk.India",          1e-5,      1e-2,      "log",
#   "foi_uk.Pakistan",       1e-5,      1e-2,      "log",
#   "foi_uk.Bangladesh",     1e-5,      1e-2,      "log",
#   "foi_uk.Sub_Saharan_Africa", 1e-5,  1e-2,      "log"
# )