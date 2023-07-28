#ifndef REPORTS_INCLUDED
#define REPORTS_INCLUDED

#include "parameters.h"
#include "events_scheduler.h"

#include <stdio.h>


int rep_read_parameters(ParameterTable* pt);
// init / fin of event dirven reports
void rep_initialise();
void rep_finalise();


//int screen_log_write_header(int argc, char** argv);

/* ***  Single output reports **** */
int rep_instantiated(); // DemogInstantiated2();

/* *** Event driven reports *** */
int rep_demography_handle();

#endif

