#ifndef TEST_TREATMENT_INCLUDED
#define TEST_TREATMENT_INCLUDED

#include "parameters.h"

// Survival against screening, given that you're going to be screened.
extern double screeningSurvival[6];	

int treat_read_parameters(ParameterTable* pt);

bool treat_immigrant_tb_screening(int n);

#endif
