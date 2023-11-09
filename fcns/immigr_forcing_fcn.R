# total inflow
fcn_interp_immigr_num_visa <- lapply(unique(imm_LT_Visa_EntryYear$Visa), 
            function(x) approxfun(x=imm_LT_Visa_EntryYear$EntryYear[imm_LT_Visa_EntryYear$Visa %in% x],
                                 y=imm_LT_Visa_EntryYear$total[imm_LT_Visa_EntryYear$Visa %in% x], rule=2) )
names(fcn_interp_immigr_num_visa) <- unique(imm_LT_Visa_EntryYear$Visa)
# prob of longterm stay
fcn_interp_immigr_p_LT_visa <- lapply(unique(imm_LT_Visa_EntryYear$Visa), 
                  function(x) approxfun(x=imm_LT_Visa_EntryYear$EntryYear[imm_LT_Visa_EntryYear$Visa %in% x],
                        y=imm_LT_Visa_EntryYear$p_synth[imm_LT_Visa_EntryYear$Visa %in% x], rule=2 ))
names(fcn_interp_immigr_p_LT_visa) <- unique(imm_LT_Visa_EntryYear$Visa)
