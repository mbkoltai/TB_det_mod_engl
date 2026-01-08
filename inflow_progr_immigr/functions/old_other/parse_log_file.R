local({
log_data <- readLines(paste0("output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/",
                "output_agedepinf_withCovarFOI_pre1975infgrad_pre2004emigr0.2_ONLY_OUT.log"))

# Use regular expression to extract accept rows, params, and LLH
accept_rows <- grep("^accept", log_data, value = TRUE)

# Function to split params into separate columns
split_params <- function(params_string) {
  # Split the params string by comma
  params_split <- strsplit(params_string, ",")[[1]]
  
  # Convert to numeric and return as a named vector
  as.numeric(params_split)
}

# Extract the components
parsed_data <- do.call(rbind, lapply(accept_rows, function(x) {
  # Extract param numbers
  params_string <- sub(".*params: (.*?)\\).*", "\\1", x)
  params_values <- split_params(params_string)
  
  # Create a data frame row
  data.frame(
    # accept_numbers = as.numeric(sub(".*accept \\((.*?)/.*", "\\1", x)),
    n_it = as.numeric(sub(".*accept \\(.*?/(.*?)\\).*", "\\1", x)),
    LLH_sum = as.numeric(sub(".*LLH: (.*?) \\(params:.*", "\\1", x)),
    t(params_values)   ) 
}))



write_csv(parsed_data,
  file = paste0("output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/",
    "output_agedepinf_withCovarFOI_pre1975infgrad_pre2004emigr0.1.csv"))

})

df_mcmc_params <- read_csv(paste0("output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/",
    "output_agedepinf_withCovarFOI_pre1975infgrad_pre2004emigr0.1.csv"))

df_mcmc_params <- df_mcmc_params %>% relocate(c(LLH_sum,n_it),.after = last_col())

colnames(df_mcmc_params)[1:8] <- par_col_names