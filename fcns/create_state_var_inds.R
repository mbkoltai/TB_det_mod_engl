# indices to extract/refer to state variables 
state_var_inds <- lapply(1:length(varnames_all), 
                         function(x) (1:(n_subgrp*n_age))+(x-1)*(n_subgrp*n_age))
names(state_var_inds) <- paste0(varnames_all,"_index")

# indices by subgroups
list_uk_nonuk_inds <- split(1:(n_age*n_subgrp),rep(1:n_subgrp, each = n_age)); 
names(list_uk_nonuk_inds) <- c("ukb_inds","nonukb_LT_inds","nonukb_ST_inds")