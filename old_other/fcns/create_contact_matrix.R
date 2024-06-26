# create reciprocal contact matrix

contact_data <- contact_matrix( polymod, countries="United Kingdom",
                                age.limits = c(0,age_cutpoints), symmetric=TRUE )
# normalise by eigenval
cm_eig_norm <- (t(contact_data$matrix) / max(Re(eigen(t(contact_data$matrix))$values)))
# WHICH ETHNIC GROUP?
cm_per_contactee <- sweep(cm_eig_norm, 2, contact_data$demography$population, "/")
ethn_demogr <- unlist(array((ons_2011_ethn_age_ROB %>% 
                               filter(grepl(sel_ethn_group,Ethnicity)) %>% 
                               group_by(agegroup) %>% 
                               summarise(value=sum(value)))[,"value"]))
# contact matrix specific to ethnic group
cont_matr_eth <- sweep(cm_per_contactee, 2, ethn_demogr, "*")*(
  sum(contact_data$demography$population)/sum(ethn_demogr))

# make the matrix reciprocal
if ( !all( round( (cont_matr_eth[1:n_age,4]*ethn_demogr[1:n_age])/(
  cont_matr_eth[4,1:n_age]*ethn_demogr[4]),3 )==1  ) ) {
  message("making contact matrix reciprocal")
  cont_matr_eth <- fun_recipr_contmatr(C_m_full = cont_matr_eth,age_group_sizes = ethn_demogr)
}
