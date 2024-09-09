# S,Ls,Lf,I,R
# plot(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,(1:36)+0*36],type="b")

# S
plot(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,(1:36)+0*36]/
    colSums(matrix(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,],ncol=36,byrow=T)),
     type="b",ylim=c(0,1),ylab="S")

# Ls
plot(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,(1:36)+1*36]/
     colSums(matrix(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,],ncol=36,byrow=T)),
     type="b",ylim=c(0,1))

# Lf
plot(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,(1:36)+2*36]/
       colSums(matrix(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,],ncol=36,byrow=T)),
     type="b",ylim=c(0,1/20))

# I
plot(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,(1:36)+3*36]/
       colSums(matrix(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,],ncol=36,byrow=T)),
     type="b",ylim=c(0,1/20))

# R
plot(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,(1:36)+4*36]/
       colSums(matrix(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[1,],ncol=36,byrow=T)),
     type="b",ylim=c(0,1/4),ylab="R")
