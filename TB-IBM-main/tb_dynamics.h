#ifndef TB_DYNAMICS_INCLUDED
#define TB_DYNAMICS_INCLUDED

#include "parameters.h"

// rate at which latent individuals (E) convert to qPATB (I).
extern double latent2InfRate;

// contact rate.
extern double basicInfectionRate;

int tb_read_parameters(ParameterTable* pt);

// Debug functions.
void tb_active_DEBUG(int n);
void tb_recovery_DEBUG(int n);

#endif
