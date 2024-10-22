library(glmnet)
# Getting the independent variable
l_ridge <- list()
l_ridge$x_var <- data.matrix(mtcars[, c("hp", "wt", "drat")])
# Getting the dependent variable
l_ridge$y_var <- mtcars[, "mpg"]
# Setting the range of lambda values
l_ridge$lambda_seq <- 10^seq(2, -2, by = -.1)
# Using glmnet function to build the ridge regression in r
l_ridge$fit <- glmnet(x=l_ridge$x_var,y=l_ridge$y_var, alpha = 0, lambda  = l_ridge$lambda_seq)
# Checking the model
summary(l_ridge$fit)

# solve w/ lsei
tic()
l_regr_out$fit_out <- lapply(seq_along(l_regr_out$ets_split), function(k_ct) {
  solve_lsei(x_sel = l_regr_out$ets_split[[k_ct]], 
             k_prev_id = names(l_regr_out$ets_split)[k_ct],
             up_lims=l_fitting$Ls_Lf_max ) })
toc()

# for 1 unknown:
unlist(solve_lsei(x_sel = l_regr_out$ets_split[[1630]], 
           k_prev_id = names(l_regr_out$ets_split)[1630],
           up_lims=l_fitting$Ls_Lf_max )[c("prev_Lf_entry","prev_Ls_entry")])

### ### ### ### ### ### ### ### ### ### ### 
coef(glmnet(x=l_regr_out$ets_split[[1630]] %>% select(incid_const_Lf,incid_const_Ls),
       y=l_regr_out$ets_split[[1630]]$n, intercept = F) ) %>% rowMeans()
