#ifndef POPULATION_INCLUDED
#define POPULATION_INCLUDED

#include "base.h"
#include "parameters.h"

// for some defines eg nE nG etc
#include "model.h"

#include "events_scheduler.h"

/*Birth and migration */
extern double immigData[RT][nG][nE][2][AC];  // Immigration data from Laura's file. [year][rob][eth][sex].
/* Mortality */
extern double A1[AC+1]; // ages 0-AC corresponding to cumulative prob of death
extern double MortRates[RT][nE][2][AC];  // Mortality rates from which to construct survival curves.
extern double Survival2[nE][2][AC+T1-T0][AC+1];  // JET: new format for survival.
/*EMMIGRATION*/
extern double EMrate3[RT][nG][nE][2][AC]; // For the new flat data format.
extern double EM_Survival2[nG][nE][2][AC+T1-T0][AC+1];  // calculated

#define nContacts 5
// Structures, etc, for recording contacts.
struct Contact
{
	// is this contact from:
	// 0 - instantiated population, 1 - aggregated population, 2 - short-term population.
	short pop_type;

	// index of type of individual (pop_type = 1 or 2) or index of
	// instantiated individual (pop_type=0).
	int index;
};

extern int Non_Simaggregated[AC][2][nG][nE]; //Numbers in each model yr,age/sex/rob category in the population.
extern int Simaggregated[AC][2][nG][nE]; //Numbers in each model yr,age/sex/rob/ethnicity category in the population.

// Separate short-term aggregated immigrant population, as informed by migrant journey data, etc.
// # immigrants and then how many remain.
extern float ImmSurvModelParams[nE][nVISA][SHORT_IMM_ENTRY_RANGE_MODEL][nSURVIVAL_PARAMS];

// Not storing ST populations prior to baseline, so I don't see why I need to make the indices
// stretch back to the start of the MJ data. It can be the same as the normal aggregates.

extern int shortTermImmigrants[SH_IMM_RT][AC][2][nE][REL_ENTRY_YR][nVISA];  // short-term immigrant population.

extern int Sim_ST_Immigrants[AC][2][nE][REL_ENTRY_YR][nVISA];


int pop_read_parameters(ParameterTable* pt);
int pop_read_data();
int pop_initialise();

// Clock event
void pop_evolution_next();
void pop_evolution_do();

// Demographic process events
int pop_event_death(const ScheduledEvent* e);
int pop_event_emigrate(const ScheduledEvent* e);

int selectTarget2(int n, struct Contact* pContacts);
// New version to deal with searching for different types of instantiated individuals.
int selectTarget3(int n, struct Contact* pContacts);
int Transmission3(int n);
// aux
double pop_getImmigReemig(double startPoint, float* pParams);

#endif
