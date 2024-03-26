load("data/contact_all.rdata")
# duplicate each cell both horiz and vertically
cont_matr <- matrix(0,nrow = 2*nrow(contact_all$IND),ncol = 2*nrow(contact_all$IND))
for (k_row in 1:nrow(contact_all$IND)) {
  for (k_col in 1:ncol(contact_all$IND)) {
    cont_matr[(1:2)+(k_row-1)*2,(1:2)+(k_col-1)*2] <- rep(contact_all$IND[k_row,k_col],4)
  }
}
if (nrow(cont_matr)<cntr_orig_params$n_age | ncol(cont_matr)<cntr_orig_params$n_age) {
  dupl_col <- cbind(cont_matr, do.call(cbind,
            replicate(2,cont_matr[,(ncol(cont_matr)-1):ncol(cont_matr)],simplify=FALSE)) )
  cont_matr <- rbind(dupl_col,do.call(rbind,
            replicate(2,dupl_col[(nrow(cont_matr)-1):nrow(cont_matr),],simplify=F)) )
}
