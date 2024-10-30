load("data/contact_matr/contact_all.rdata")
# duplicate each cell both horiz and vertically

k_iso <-  c("India"="IND","Pakistan"="PAK",
          "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")[names(c("India"="IND","Pakistan"="PAK",
          "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")) %in% joint_CoB_UK_params$sel_eth_group]

cont_matr <- fcn_double_resol_cont_matrix(contact_all[[k_iso]])

# add two more columns ( -> splitting the last col into 3)
if (nrow(cont_matr)<joint_CoB_UK_params$n_age | ncol(cont_matr)<joint_CoB_UK_params$n_age) {
  cont_matr <- fcn_add_extra_cols_cont_matr(
                    cont_matr=fcn_double_resol_cont_matrix(l_cm_india$all),
                    n_res=2)
}

joint_CoB_UK_params$cont_matr <- cont_matr
rm(cont_matr); rm(contact_all)
