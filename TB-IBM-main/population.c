#include "population.h"

// circularity
#include "model.h"

#include "data.h"
#include "dist.h"

#include "events.h"
#include "events_scheduler.h"
#include "simulated_individuals.h"

// needed for some rates
#include "tb_dynamics.h"

#include "log.h"

#include <math.h>
#include <string.h>

// remove: only needed once
static int startingPop[AC][2][nG][nE]; //Numbers in each age/sex/rob/ethnicity category at
//population initialization, 1981.

/*Birth and migration */
static double births_EthYear[RT][nE][2] = {0};  // Births by year, ethnicity and sex.
double immigData[RT][nG][nE][2][AC] = {0};

/* Mortality */
double A1[AC+1] = {0};
double MortRates[RT][nE][2][AC] = {0};
double Survival2[nE][2][AC+T1-T0][AC+1] = {0};

/*EMMIGRATION*/
double EMrate3[RT][nG][nE][2][AC] = {0};
double EM_Survival2[nG][nE][2][AC+T1-T0][AC+1] = {0};

// array for the probability of infection for immigrants.
// Also array for the probability of accepting screening for immigrants.
#define nAgeGroupsInfProbImmig 20
#define AgeWidthInfProbImmig 5
static float probInfImmig[RT][nE][nAgeGroupsInfProbImmig] = {0};
static float probScreenImmig2[RT][nE][nAgeGroupsInfProbImmig] = {0};

// Transmission process-related elements.
#define WAIF_dA 5
#define WAIF_nCat 24
static float WAIF_age[WAIF_nCat][WAIF_nCat] = {0};
static float WAIF_ethnic[nE][nE] = {0};

int Non_Simaggregated[AC][2][nG][nE] = {0}; //Numbers in each model yr,age/sex/rob category in the population.
int Simaggregated[AC][2][nG][nE] = {0}; //Numbers in each model yr,age/sex/rob/ethnicity category in the population.

// Separate short-term aggregated immigrant population, as informed by migrant journey data, etc.
// # immigrants and then how many remain.
float ImmSurvModelParams[nE][nVISA][SHORT_IMM_ENTRY_RANGE_MODEL][nSURVIVAL_PARAMS] = {0};
static float AgeSexJoint_Imm[nE][nVISA][2*IMM_DISTR_N_GROUPS] = {0};  // the joint age sex distr for immigrants.

int shortTermImmigrants[SH_IMM_RT][AC][2][nE][REL_ENTRY_YR][nVISA] = {0};  // short-term immigrant population.

int Sim_ST_Immigrants[AC][2][nE][REL_ENTRY_YR][nVISA] = {0};

static float ImmediateSettlerInflow[ImmediateSett_YRS][nE] = {0};  // Inflow of immediate settlers.

static int totalImmByYear[RT] = {0};   // Total immigrants by year (made into an integer).

static void settlementParamAdj2(int ethIndex, int visaIndex, int yearIndex, float* inOutArray);
static float immigrantSurvival(int i, float* pParams);


/* **** data filenames **** */
static char births_fname[MAX_FILENAME_SIZE];
static char immig_fname[MAX_FILENAME_SIZE];
static char start_pop_fname[MAX_FILENAME_SIZE]; 
static char mort_rates_fname[MAX_FILENAME_SIZE];
static char emmig_rates_fname[MAX_FILENAME_SIZE];
static char ie_surv_model_fname[MAX_FILENAME_SIZE];
static char age_sex_imm_fname[MAX_FILENAME_SIZE];
static char immediate_settlement_fname[MAX_FILENAME_SIZE];
static char prob_imm_infected_fname[MAX_FILENAME_SIZE];
static char prob_imm_screen_fname[MAX_FILENAME_SIZE];
static char WAIF_age_fname[MAX_FILENAME_SIZE];
static char WAIF_ethnic_fname[MAX_FILENAME_SIZE];

static bool include_settlers;

// DEBUG variables: Peter wants to see the inflow/outflow in the aggregated population.
static int DEBUGInflow[nE][AC];
static int DEBUGOutflow[nE][AC];


int pop_read_parameters(ParameterTable* pt) {
  int status = 0;
  include_settlers = true;

  status += param_read_s(pt, "births-filename", births_fname);
  status += param_read_s(pt, "immigration-filename", immig_fname);  
  status += param_read_s(pt, "starting-population-filename", start_pop_fname);
  status += param_read_s(pt, "mortality-rates-filename", mort_rates_fname);
  status += param_read_s(pt, "emmigration-rates-filename", emmig_rates_fname);
  status += param_read_s(pt, "ie-survival-model-filename", ie_surv_model_fname);
  status += param_read_s(pt, "age-sex-imm-dist-filename", age_sex_imm_fname);
  status += param_read_s(pt, "immediate-settlement-filename", immediate_settlement_fname);
  status += param_read_s(pt, "prob-imm-infected-filename", prob_imm_infected_fname);
  status += param_read_s(pt, "prob-imm-screen-filename", prob_imm_screen_fname);
  status += param_read_s(pt, "WAIF-age-filename", WAIF_age_fname);
  status += param_read_s(pt, "WAIF-ethnicity-filename", WAIF_ethnic_fname);
  
  return status;
}

int pop_read_data() {

  // Create array of ages which correspond
  // to cumulative probabilities of death
  for (int i = 0; i < AC+1; i++) {
    A1[i] = i; 
  }
  
  // Births data - pop->a_births_ethyear
  int births_dim[] = { RT, nE, 2};
  data_d_read_to_array(births_fname, (double*)births_EthYear, births_dim, 3);

    // Immigation data - pop->a_immig
  int immig_dim[] =  { RT, nG, nE, 2, AC };
  // use births_fname instead to check boundaries  
  data_d_read_to_array(immig_fname, (double*)immigData, immig_dim, 5);

  // Starting population[AC][2][nG][nE]; -- pop->a_start_pop
  int sp_dim[] = { AC, 2, nG, nE };
  data_i_read_to_array(start_pop_fname, (int*)startingPop, sp_dim, 4);

  int mort_dim[] = { RT, nE , 2, AC }; 
  // Taking the data as mortality and construct survival curves.
  // JET: reading survival data rather than mortality.
  // pop->a_mort_rates
  data_d_read_to_array(mort_rates_fname, (double*)MortRates, mort_dim, 4);

  // pop->a_emmig_rates
  int emmig_dim[] = { RT, nG, nE, 2, AC  };
  data_d_read_to_array(emmig_rates_fname, (double*)EMrate3, emmig_dim, 5);

  // pop->a_ie_surv_model
  int surv_dim[] = { nE, nVISA, SHORT_IMM_ENTRY_RANGE_MODEL, nSURVIVAL_PARAMS  };
  data_f_read_to_array(ie_surv_model_fname, (float*)ImmSurvModelParams, surv_dim, 4);

  // Joint age-sex distribution.
  // The age groups for the short-term immigrants are width IMM_DISTR_AGEWIDTH.
  // The data should be normalised such that the sum over age and sex groups is 1.
  // Rather than create a distribution with AC entries (or thereabouts), we can
  // divide each entry by IMM_DISTR_AGEWIDTH wherever they're used
  // and then use integer division to get the correct element.
  // pop->a_age_sex_imm_dist
  int jas_dim[] = {nE, nVISA, 2*IMM_DISTR_N_GROUPS};
  data_f_read_to_array(age_sex_imm_fname, (float*)AgeSexJoint_Imm, jas_dim, 3);

  // immediate settlement 
  // ImmediateSettlerInflow[ImmediateSett_YRS][nE];
  // pop->a_imm_settle    YEARS_IMMEDIATE_SETTLERS
  int settlers_dim[] = { ImmediateSett_YRS,  nE};
  data_f_read_to_array(immediate_settlement_fname, (float*)ImmediateSettlerInflow, settlers_dim, 2);

  // Probability of having a latent infection as a function of
  // rob, age band, ethnicity.
  //int prob_inf_dim[] = { nG, nE , N_GROUPS_IMM_INFECTION};
  int prob_inf_dim[] = { RT, nE, nAgeGroupsInfProbImmig };
  data_f_read_to_array(prob_imm_infected_fname, (float*)probInfImmig, prob_inf_dim, 3);

  // int prob_screen_dim[] = { nG, nE , N_GROUPS_IMM_INFECTION};
  // pop->a_prob_imm_screen
  int prob_screen_dim[] = {RT, nE, nAgeGroupsInfProbImmig};
  data_f_read_to_array(prob_imm_screen_fname, (float*)probScreenImmig2, prob_screen_dim, 3);

  // Contact age dependence.
  int WAIF_age_dim[] = {WAIF_nCat, WAIF_nCat};
  data_f_read_to_array(WAIF_age_fname, (float*)WAIF_age, WAIF_age_dim, 2);

  // Contact ethnicity dependence.
  int WAIF_ethnic_dim[] = {nE, nE};
  data_f_read_to_array(WAIF_ethnic_fname, (float*)WAIF_ethnic, WAIF_ethnic_dim, 2);

  // initialise variables
  // Get the total immigrants each year.
  double totalImms;
  int i,r,eth,s,a; 
  for (i = 0; i < RT; i++) {
	  totalImms = 0.;
	  for(r=0; r < nG; r++)
		  for(eth=0; eth < nE; eth++)
			  for(s=0 ; s < 2; s++)
				  for(a=0; a < AC; a++)
					  totalImms += immigData[i][r][eth][s][a];
	  // log_info("Year %d = %f",i,totalImms);
	  totalImmByYear[i] = round(totalImms);
  }

  /*
   * It makes sense to construct 'survival curves' for not emigrating.
   * deviates chosen from this distribution can be replaced by 'distant future' if they fall
   * outside the model run time of age. The far end of the survival curve represents individuals
   * that never emigrate because exp(int mu(a) da) < 1.
   * NEW DATA: We definitely want cohorts, but given the data, we should have 1.0 for all cohort states that
   * resolve to before the start time of the model. That is, EMrate is zero before the timeframe of the model.
   * N.B. Changed my mind on the behaviour before model time.
   * We want to estimate the immigrant numbers prior to the start of model time, so we will assume that the
   * emigration or mortality rate prior to model time = mortality rate at model time zero.
   * Survival curves should be treated as 'non-normalsed'. That is survival from t0 -> t1 is S(t1)/S(t0).
   * GetSurvivalDeviate(...) already does this and that's the only place this is used.
   * */
  double cohortCumulEmig, cohortCumulMort;
  int modelTime;
  for(r=0;r<nG;r++) {
	  for(eth=0;eth<nE;eth++) {
		  for(s=0;s<2;s++) {
			  for(i=0;i<AC+T1-T0;i++) {
				  // loop through cohorts...
				  EM_Survival2[r][eth][s][i][0] = 1.0;  // EM_Survival2[i][j] is p(surv emigration) to age j of indiv born at start of year i.
				  Survival2[eth][s][i][0] = 1.0; 		// Survival2[i][j] is p(surv) to age j of indiv born at start of year i.
				  cohortCumulEmig = 0.0;
				  cohortCumulMort = 0.0;
				  for(a=1;(a<AC) && (i+a < RT + AC) ;a++) {
					  modelTime = i + a - AC;

					  // we are beyond the end of the model.
					  if (modelTime>=RT)
						  break;

					  if (modelTime<0)
						  modelTime = 0; // behaviour before model starts is same as at model time zero.

					  // if the model time is < 0, then we assume no risk of emigration. Nothing added to cohort cumul.
					  cohortCumulEmig += EMrate3[modelTime][r][eth][s][a-1];
					  cohortCumulMort += MortRates[modelTime][eth][s][a-1];
					  EM_Survival2[r][eth][s][i][a] = exp(-cohortCumulEmig);
					  Survival2[eth][s][i][a] = exp(-cohortCumulMort);
				  }
			  }
		  }
	  }
  }
  
  return 0;
}

/* Initialise population structures and population process */
/*
 * New:
 * Re-do the short-term and remainer entry algorithm.
 * Adding in an algorithm for the generation of instantiated latent individuals.
 * 
 */
int pop_initialise()
{
  int a, s, i, rob, yr, eth, paramsIndex, relEntryYear;
  int visaIndex, ageGroupIndex, currentEYIndex, relEntry_MAX;
  int nTotalSTSurvivors, nTotalRemainers, latentSTsurvivors, latentRemainers, ageAtEntry;
  float tempDistrValue, influxValues[2];
  float I0, pSurvive, pAgeDist, pReEmig, *pParams, totalSurvive, probLatent;
  float t2Diag;
  float totalRemainers, tempRemainMean;
  int ageDistrWidth = IMM_DISTR_N_GROUPS*IMM_DISTR_AGEWIDTH; // width of the age distribution.
  int badDevCounter=0;
  bool remainerFlag;
  enum originStatus tempImigStat;

  Individual* indiv; 
  double t = events_get_current_time();
  yr = (int)(t - T0);
  if(yr!=0){
	  log_error("pop_initialise(): model year should be zero.\n");
	  exit(EXIT_FAILURE);
	  // Actually, year should be set to zero in addressing all these arrays...
  }

  
  int populationOffset[AC][2][nE] = {0};
  
  // New short-term and remainer initialisation algorithm...
  for(a=0; a<ageDistrWidth; a++)
  {
	  for(eth=0; eth<nE; eth++)
	  {
		  for(visaIndex=0;visaIndex<nVISA;visaIndex++)
		  {
			  // How far back do we loop from the baseline?
			  // TODO: This is needlessly complicated, isn't it?
			  relEntry_MAX = a < REL_ENTRY_YR ? a : REL_ENTRY_YR - 1;
			  relEntry_MAX = relEntry_MAX < OFFSET ? relEntry_MAX : OFFSET;

			  // relEntryYear is how far back the individuals entered.
			  for(relEntryYear=0; relEntryYear<relEntry_MAX;relEntryYear++)
			  {
				  // Age at entry for any migrants entering in this relative entry year.
				  ageAtEntry = a - relEntryYear;

				  // get the influx for this entry year.
				  currentEYIndex = OFFSET - relEntryYear;
				  if(currentEYIndex<0)
				  {
					  log_error("pop_initialise(): parameter year < 0.\n");
					  exit(EXIT_FAILURE);
				  }

				  I0 = ImmSurvModelParams[eth][visaIndex][currentEYIndex][3];

				  // find a parameter set for survival curve. It may not be at the current entry year.
				  // That's the first one looking back that's valid.
				  paramsIndex = currentEYIndex;
				  while(ImmSurvModelParams[eth][visaIndex][paramsIndex][0] < 0 && paramsIndex > 0)
					  paramsIndex--;

				  // Error trap: if you've got the start of MJ data with no valid p set, exit.
				  if(ImmSurvModelParams[eth][visaIndex][paramsIndex][0] < 0)
				  {
					  log_error( "InitPop6(): Couldn't find any valid parameter set. \n");
					  log_error( "Eth = %d; Visa = %d\n",eth,visaIndex);
					  exit(EXIT_FAILURE);
				  }

				  pParams = ImmSurvModelParams[eth][visaIndex][paramsIndex];

				  // Adjust for the settlement immigration inflow.
				  influxValues[0] = pParams[0];
				  influxValues[1] = I0;
				  settlementParamAdj2(eth, visaIndex, yr, influxValues);
				  I0 = influxValues[1];
				  pReEmig = 1.0 - influxValues[0];

				  if(I0 < 0.5)
					  continue;  // no-one entering. skip it.

				  // survival prob from entry year to now.
				  pSurvive = immigrantSurvival(relEntryYear, pParams);

				  totalSurvive = I0*pReEmig*pSurvive;  // Short-term immigrants that have made it to the current time.
				  totalRemainers = I0*influxValues[0]; // expected of influx that are semi-permanent, joining the general popn.

				  for(s=0; s<2; s++)
				  {
					  ageGroupIndex = ageAtEntry/IMM_DISTR_AGEWIDTH; // Age index at entry (integer division to get index in distribution).
					  if(ageGroupIndex >= IMM_DISTR_N_GROUPS)
						  continue; // It's outside the range of the distribution and so assumed to be zero.

					  // times probability of being in the age/sex class we're dealing with.
					  pAgeDist = AgeSexJoint_Imm[eth][visaIndex][ageGroupIndex+s*IMM_DISTR_N_GROUPS]/IMM_DISTR_AGEWIDTH;
					  // number in the current state is Poisson with mean influx * pSurvive(age,sex,etc,etc...)
					  tempDistrValue = totalSurvive*pAgeDist;
					  tempRemainMean = totalRemainers*pAgeDist;

					  // Get total for ST and remainers...
					  nTotalSTSurvivors = dist_poisson_approx(tempDistrValue, &badDevCounter);
					  nTotalRemainers = dist_poisson_approx(tempRemainMean, &badDevCounter);

					  probLatent = probInfImmig[yr][eth][ageGroupIndex];
					  latentSTsurvivors = dist_binom_approx(nTotalSTSurvivors, probLatent, &badDevCounter);
					  latentRemainers = dist_binom_approx(nTotalRemainers, probLatent, &badDevCounter);

					  // Non-latents can go straight to the aggregated arrays.
					  // We're building the population at baseline which is OFFSET in short-term immigrants.
					  // This should be fixed soon...
					  shortTermImmigrants[OFFSET][a][s][eth][relEntryYear][visaIndex] += nTotalSTSurvivors - latentSTsurvivors;
					  // Aggregated according to age, sex, ethnicity for the adjustment below.
					  populationOffset[a][s][eth] += nTotalSTSurvivors + latentRemainers;


					  // loop through the possibly instantiated individuals.
					  for(i=0;i<latentRemainers+latentSTsurvivors;i++) {
						  // is this a remainer?
						  remainerFlag = i >= latentSTsurvivors;
						  tempImigStat = remainerFlag ? Rem : ST;
						  // What the hell went wrong with this function? It's not returning the value it calculates!
						  // This next line is now within the indiv_init_basic(...) function.
						  //t2Reemig = pop_getImmigReemig(relEntryYear, pParams); // re-emig time, given survival up to initial pop time.
						  t2Diag = dist_expon(latent2InfRate);
						  if(t2Diag > relEntryYear)
						  {
							  // diagnosis is after initial year.
							  // INSTANTIATE: with diagnosis time, re-emig time, death time?

							  indiv = model_next_individual(Foreign_born, eth, s);
							  indiv_init_basic(indiv, Foreign_born, a, s, eth, relEntryYear, visaIndex, tempImigStat, pParams);
							  indiv->TBstate = qLTB;  // set latent state.
							  indiv->tRec_Infected = t;
							  events_schedule(indiv->uniqID, EVENT_ACTIVE_TB, t + t2Diag); // Fake diagnosis event...

							  // Register this individual appropriately.
							  if(remainerFlag)
							  {
								  // Now in general aggregate population so
								  Simaggregated[a][s][Foreign_born][eth]++;
							  }else
							  {
								  // a latent ST.
								  Sim_ST_Immigrants[a][s][eth][relEntryYear][visaIndex]++;
							  } // end of Remainer/ST block
						  } // end of yet-to-be diagnosed latent block.
					  } // End of instantiation block.
				  } // end of sex loop.
			  } // end of  relative year loop.
		  } // end of visa loop.
	  } // end of ethnicity loop.
  } // end of age loop.
  
  
  // construct the accumulated population for use in creating individuals.
  for(a=0; a<AC; a++)
  {
	  for(rob=0; rob<nG; rob++)
	  {
		  for(eth=0; eth<nE; eth++)
		  {
			  for(s=0; s<2; s++)
			  {
				  // Don't overwrite what may have come MJ as remainers.

				  Non_Simaggregated[a][s][rob][eth] += startingPop[a][s][rob][eth];

				  // remove short-term foreign-born individuals from foreign-born non-sim agg array in order
				  // get the initial population as close as possible to the ONS census.
				  // The idea is that the foreign-born short-term immigrants should be 'subsumed' into the census, as far
				  // as possible.
				  // Census values = Non_Simagg + shorttermAgg + Sim_shortterm + sim aggregated.

				  if(rob==Foreign_born && eth!=0)
				  {
					  // new calc...
					  Non_Simaggregated[a][s][rob][eth] -= populationOffset[a][s][eth];
					  if(Non_Simaggregated[a][s][rob][eth] < 0)
						  Non_Simaggregated[a][s][rob][eth] = 0;
				  }
			  }
		  }
	  }
  }
  
  return 0;
}

void pop_evolution_next() {
  Time t  = events_get_current_time();
  double nextTime = floor(t)+1+E; // used to be 3*E, but there's only one now...
  
  //A[AGE_MATRIX].pending = pPopEvolution; //Schedule Age_Matrix dispatch.
  //sch_schedule_event(AGE_MATRIX, nextTime);
  events_schedule(INDIV_CLOCK, CLOCK_POP_EVOL,nextTime);
  
  return;
}


void pop_evolution_do() {

  int a, s, eth, survivalCohortIndex, rob;
  double probDeath, probEmigrate, pSurvive;
  int nDied, temp, badDeviateCount = 0;
  float meanImm, lossRate, meanBirth;
  
  Time t = events_get_current_time();
  int yr=floor(t)-T0;
  //////////////////////////////////////////////

  /*
   * The point in time that we're at is E into the year with index yr.
   * Draw the survivors into the start of this year by aging the previous year's population
   * and including death and emigration.
   * Also include birth and immigration effects.
   * Short-term immigrants and general aggregated population evolves here.
   * */

  // Let's do the short-term immigrants here!!
  // nested loops of ageing-invariant quantities.
  int visaIndex, entryIndex, ageGroupIndex, survCurveIndex, paramsIndex, infProbAgeGroupIndex;
  int currentChange;
  float pLost, currentTotal, *pParams, probNotInst;
  float emmSurvival, influxValues[2];


  // zero the debug inflow and outflow arrays.
  memset((int*) DEBUGInflow, 0, AC*nE*sizeof(int));
  memset((int*) DEBUGOutflow, 0, AC*nE*sizeof(int));

  for(s=0; s<2; s++) {
	  for(eth=1; eth<nE; eth++) { // eth=0 is white and there are no white immigrants in the MJ dataset.
		  for(visaIndex=0;visaIndex<nVISA;visaIndex++) {
			  //for(entryIndex=1;entryIndex<REL_ENTRY_YR;entryIndex++) // entry years must be <= current year.
			  for(entryIndex=REL_ENTRY_YR-1; entryIndex>0; entryIndex--) { // Run down to prevent overwriting.
				  // how long since entry has the individual been present?
				  // 0 <= survCurveIndex < SHORT_IMM_ENTRY_RANGE_MODEL = 17.
				  // If we're after the MJ data, start it at the latest value.
				  survCurveIndex = yr - entryIndex + OFFSET;
				  survCurveIndex = survCurveIndex < SHORT_IMM_ENTRY_RANGE_MODEL ? survCurveIndex : SHORT_IMM_ENTRY_RANGE_MODEL-1;
				  if(survCurveIndex<0)
					  continue; // If we're before the time at which immigration data is available, ignore.


				  // find a set of survival params for this setup.
				  // Search back til you find valid ones.
				  paramsIndex = survCurveIndex;
				  while(paramsIndex>= 0 && ImmSurvModelParams[eth][visaIndex][paramsIndex][0] < 0) // p<0 => no good.
					  paramsIndex--;

				  // Error trap: if you've got the start of MJ data with no valid p set, exit.
				  // This isn't a very good way to find an appropriate parameter set,
				  // so feel free to do a better one.
				  if(ImmSurvModelParams[eth][visaIndex][paramsIndex][0] < 0) {
					  log_error( "IntegratedPopEvolution(): Couldn't find any valid parameter set for survival model. \n");
					  log_error( "Eth = %d; Visa = %d\n", eth, visaIndex);
					  exit(EXIT_FAILURE);
				  }

				  // survival against emigration to the next year. Note that survival is independent of age and sex in the current model.
				  pParams = ImmSurvModelParams[eth][visaIndex][paramsIndex];
				  emmSurvival = immigrantSurvival(entryIndex, pParams)/(immigrantSurvival(entryIndex-1, pParams)+0.0001);

				  //for(a=1; a < AC; a++)  // Range of possible ages.
				  for(a = AC-1 ; a > 0; a--) { // run from old to young to prevent overwriting.
					  currentTotal = shortTermImmigrants[yr+OFFSET-1][a-1][s][eth][entryIndex-1][visaIndex];
					  if(currentTotal > 0.5) { // Don't age or emigrate zero populations...

						  /*
						   * Just need to age these people into the next year/age categories with loss to emigration.
						   * We assume that mortality is included in emigration. That is,
						   * invalid visa = emigration or death.
						   * */
						  pLost = 1 - emmSurvival;
						  // Is the number to remove close to zero or close to everyone?
						  // If not, use the binomial.
						  nDied = dist_binom_approx(currentTotal, pLost, &badDeviateCount);

						  shortTermImmigrants[yr+OFFSET][a][s][eth][entryIndex][visaIndex] = currentTotal - nDied;
						  // Add nDied to DEBUGOutflow.
						  DEBUGOutflow[eth][a] += nDied;
					  } // end of positive change block.

					  // advance the Sim_ST_Immigrants population straight on a year in time and age and relative entry.
					  // Everyone moves diagonally in relEntryYear/Age space, so need to set zero around the zero edges...
					  Sim_ST_Immigrants[a][s][eth][entryIndex][visaIndex] = Sim_ST_Immigrants[a-1][s][eth][entryIndex-1][visaIndex];
				  } // end of age loop.
				  // zero the element at age zero.
				  Sim_ST_Immigrants[0][s][eth][entryIndex][visaIndex] = 0;
			  } // end of  entry index.
			  // zero all ages with rel entry zero.
			  for(a=0;a<AC;a++)
				  Sim_ST_Immigrants[a][s][eth][0][visaIndex] = 0;
		  } // end of visa.
	  } // end of ethnicity.
  } // end of sex.

  int pop_aggr_copy[AC][2][nG][nE];
  memcpy((int*)pop_aggr_copy, (int*)Non_Simaggregated, AC*2*nG*nE*sizeof(int));
  memset((int*)Non_Simaggregated, 0, AC*2*nG*nE*sizeof(int));
  
  /* The general aggregated population.
   * I've moved this in front of the loop instantiating new immigrants, otherwise the ones introduced
   * into Simaggregated (remainers) immediately age 1 year.
   */
  for(s=0; s<2; s++)
  {
	  for(rob=0;rob<nG;rob++)
	  {
		  for(eth=0; eth<nE; eth++)
		  {
			  // need to time = yr values from yr-1 values for each cohort.
			  // count down because of the straight age and time shift for the simagg population.
			  for (a = AC-1 ; a > 0; a--)
			  {
				  // index in mortality matrix for person of age a in year yr of the model run is:
				  // yr + T0 - a - 1870.
				  survivalCohortIndex = yr + T0 - a - T_EARLIEST;
				  if(survivalCohortIndex<0) // if someone's born before T_EARLIEST, we'll just assume their survival curve is an T_EARLIEST one.
					  survivalCohortIndex = 0;

				  probEmigrate = EMrate3[yr-1][rob][eth][s][a-1];
				  probDeath = MortRates[yr-1][eth][s][a-1];
				  lossRate = probDeath + probEmigrate;
				  pSurvive = exp(-lossRate);


				  // Stochastic death and emigration with a binomial distribution.
				  temp = pop_aggr_copy[a-1][s][rob][eth];
				  nDied = dist_binom_approx(temp, 1-pSurvive, &badDeviateCount);

				  Non_Simaggregated[a][s][rob][eth] = temp - nDied;
				  // Add nDied to outflow.
				  DEBUGOutflow[eth][a] += nDied;

				  // Do standard immigrants here.
				  // Assume no infection or screening and hence none are instantiated.
				  // Only for the UK-born. Foreign born are from the MJ data and dealt with below.
				  if(rob==UK_born)
				  {
					  meanImm = immigData[yr-1][rob][eth][s][a-1]*(1 - exp(-lossRate))/(lossRate+0.00000001);
					  currentChange = dist_poisson_approx(meanImm, &badDeviateCount);

					  Non_Simaggregated[a][s][rob][eth] += currentChange;

					  // do the births here as they must be UK-born.
					  meanBirth = births_EthYear[yr][eth][s];
					  Non_Simaggregated[0][s][rob][eth] = dist_poisson_approx(meanBirth, &badDeviateCount);
				  }

				  // advance the Simaggregated population straight on a year in time and age.
				  Simaggregated[a][s][rob][eth] = Simaggregated[a-1][s][rob][eth];
			  } // age loop (count down).

			  // Set the zero age group to zero as well.
			  Simaggregated[0][s][rob][eth] = 0;
		  } // end of ethnicity loop.
	  } // rob loop.
  }
  
  
  
  /*
   * Short term immigrants.
   * If the current year is their year of entry, they need to be added as they are immigrating.
   * */
  rob = Foreign_born;  // in case it comes up...
  float totalInflux, pAgeSex, pRemain, pScreened, pLatent, totalMeanAgeInflux;
  int nST_NonInst, nRemainersNonInst, currentCat;
  
  
  for(eth=1;eth<nE;eth++) // eth=0 is white and there are no white immigrants in the MJ dataset.
  {
	  for(visaIndex=0;visaIndex<nVISA; visaIndex++)
	  {
		  // use the latest influx if you're beyond the data.
		  survCurveIndex = yr + OFFSET;
		  survCurveIndex = survCurveIndex < SHORT_IMM_ENTRY_RANGE_MODEL ? survCurveIndex : SHORT_IMM_ENTRY_RANGE_MODEL-1;
		  paramsIndex = survCurveIndex; // find the index of most recent good param p value.
		  while(paramsIndex>= 0 && ImmSurvModelParams[eth][visaIndex][paramsIndex][0] < 0) // p<0 => no good.
			  paramsIndex--;

		  // We now adjust these values in light of the immediate settlement influx...
		  pParams = ImmSurvModelParams[eth][visaIndex][paramsIndex];
		  influxValues[1] = ImmSurvModelParams[eth][visaIndex][survCurveIndex][3];
		  influxValues[0] = ImmSurvModelParams[eth][visaIndex][paramsIndex][0];
		  // DEBUG: Removed for debugging purposes...
		  settlementParamAdj2(eth, visaIndex, yr, influxValues);
		  totalInflux = influxValues[1];
		  pRemain = influxValues[0];
		  if(totalInflux < 0.5) // ShortTermImmSurvival is really integers...
			  continue;    //  Skip the rest of the loop if no influx.

		  // now distribute according to age and sex.
		  for(a=0;a<AC;a++)
		  {
			  // Do I need 2 different age group widths here? IMM_DISTR_AGEWIDTH and AgeWidthInfProbImmig.
			  // Why not just one??
			  ageGroupIndex = a/IMM_DISTR_AGEWIDTH;
			  if(ageGroupIndex >= IMM_DISTR_N_GROUPS)
				  continue; // It's outside the range of the distribution and so assumed to be zero.

			  // get current age class index for prob of latency in immigrants.
			  infProbAgeGroupIndex = a/AgeWidthInfProbImmig;
			  infProbAgeGroupIndex = infProbAgeGroupIndex < nAgeGroupsInfProbImmig ? infProbAgeGroupIndex : nAgeGroupsInfProbImmig-1;
			  // assign value to probability of instantiation.
			  pScreened = probScreenImmig2[yr][eth][infProbAgeGroupIndex];
			  pLatent = probInfImmig[yr][eth][infProbAgeGroupIndex];
			  probNotInst = (1.0-pLatent)*(1.0-pScreened);


			  for(s=0;s<2;s++)
			  {
				  // prob of given age/sex combo (div by age group width for normalisation).
				  pAgeSex = AgeSexJoint_Imm[eth][visaIndex][ageGroupIndex+s*IMM_DISTR_N_GROUPS]/IMM_DISTR_AGEWIDTH;

				  // mean of the total influx for this age.
				  totalMeanAgeInflux = pAgeSex*totalInflux;

				  // Short term non-instantiated.
				  nST_NonInst = dist_poisson_approx(totalMeanAgeInflux*(1.0-pRemain)*probNotInst, &badDeviateCount);
				  // these guys are the new rel entry year zero guys, replacing the old population. Hence = not +=.
				  shortTermImmigrants[yr+OFFSET][a][s][eth][0][visaIndex] = nST_NonInst;

				  // Remainers non-instantiated.
				  nRemainersNonInst = dist_poisson_approx(totalMeanAgeInflux*pRemain*probNotInst, &badDeviateCount);

				  Non_Simaggregated[a][s][Foreign_born][eth] += nRemainersNonInst; // these guys are adding to the existing population.


				  // Now the various types of instantiated. /////
				  // ST:L-:S+
				  currentCat = dist_poisson_approx(totalMeanAgeInflux*(1.0-pRemain)*(1.0-pLatent)*pScreened, &badDeviateCount);
				  temp = bulkInstantiation(t, currentCat, Foreign_born, a, s, eth, visaIndex, false, true, ST, pParams);
				  Sim_ST_Immigrants[a][s][eth][0][visaIndex]+=temp;

				  // ST:L+:S-
				  currentCat = dist_poisson_approx(totalMeanAgeInflux*(1.0-pRemain)*pLatent*(1.0-pScreened), &badDeviateCount);
				  temp = bulkInstantiation(t, currentCat, Foreign_born, a, s, eth, visaIndex, true, false, ST, pParams);
				  Sim_ST_Immigrants[a][s][eth][0][visaIndex]+=temp;

				  // ST:L+:S+
				  currentCat = dist_poisson_approx(totalMeanAgeInflux*(1.0-pRemain)*pLatent*pScreened, &badDeviateCount);
				  temp = bulkInstantiation(t, currentCat, Foreign_born, a, s, eth, visaIndex, true, true, ST, pParams);
				  Sim_ST_Immigrants[a][s][eth][0][visaIndex]+=temp;

				  // Rem:L-:S+
				  currentCat = dist_poisson_approx(totalMeanAgeInflux*pRemain*(1.0-pLatent)*pScreened, &badDeviateCount);
				  temp = bulkInstantiation(t, currentCat, Foreign_born, a, s, eth, visaIndex, false, true, Rem, pParams);
				  Simaggregated[a][s][Foreign_born][eth]+=temp;

				  // Rem:L+:S-
				  currentCat = dist_poisson_approx(totalMeanAgeInflux*pRemain*pLatent*(1.0-pScreened), &badDeviateCount);
				  temp = bulkInstantiation(t, currentCat, Foreign_born, a, s, eth, visaIndex, true, false, Rem, pParams);
				  Simaggregated[a][s][Foreign_born][eth]+=temp;

				  // Rem:L+:S+
				  currentCat = dist_poisson_approx(totalMeanAgeInflux*pRemain*pLatent*pScreened, &badDeviateCount);
				  temp = bulkInstantiation(t, currentCat, Foreign_born, a, s, eth, visaIndex, true, true, Rem, pParams);
				  Simaggregated[a][s][Foreign_born][eth]+=temp;
			  } // end of sex loop.
		  } // end of age loop.
	  } // end of visa loop.
  } // end of ethnicity.
  
  
  // set up the next event for a year and a bit.
  pop_evolution_next();
  
  // How many bad deviates?
  if(badDeviateCount>0)
    {
      log_info( "\nBad Gaussian approx count: %d, Year index: %d\n", badDeviateCount, yr);
    }
  
  return;
}


/*
 * Select a target for infection.
 * This version includes the short-term immigrants.
 * Also, the huge multinomial is broken up into three, one for each type of individual.
 * This is probably simpler to maintain in the long run.
 *
 * This function needs to return either the category of the person to be infected or the
 * ID of the instantiated individual, depending on the type of individual targeted.
 * To cope with all possibilities, we return an int array of data as follows:
 * pop-type: 0 - sim; 1 - aggregated; 2 - short-term immigrant.
 * ID if sim or -1 if not.
 * targetROB, targetAge, targetSex, targetEth, yr-targetEntryYear, targetVisa.
 * That's 8 integers.
 * Encoding for the multinomial: age + AC*sex + 2AC*ethnicity + 2AC.nE*rob
 *
 * Instantiation should be happening in the calling function if the infection goes through.
 * Create a function that infects and instantiates an aggregated individual.
 * */
int selectTarget2(int n, struct Contact* pContact)
{
	int targetIndex, rob, sex, age, ageCat, eth;
	int temp, targetSex, targetAge, targetGroupSex, targetEth;
	double cumulTotal, cumulSimTotal;
//	int targetPopType;
	double cumulDist[nE*nG*2*AC], cumulDistSim[nE*nG*2*AC]; //weightsDist[nC*2*AC],
	double currentWeight;
	int chosenOne, nInState, tempAge, targetCount, targetROB; //scan,

	Time t = events_get_current_time();
	int integerTime = (int) floor(t);
	Individual* transmitter = sim_get_individual(n);

	if(transmitter==NULL)
	{
		log_error("Instantiated individual with ID %d not in the array\n", n);
		exit(EXIT_FAILURE);
	}

	targetIndex = -1; // -1 for failure to find a target.

	int yr=floor(t)-T0;

	// get age and ethnicity of the transmitter.
	int transmitterEth = transmitter->ethnicity;
	int transmitterROB = transmitter->rob;
	int transmitterSex = transmitter->sex;
	int transmitterAge = integerTime - transmitter->tRec_Birth;
	int transmitterRelEntry = integerTime - transmitter->entryYear;
	int transmitterVisa = transmitter->visa;
	int transAgeCat = transmitterAge/WAIF_dA;
	transAgeCat = transAgeCat < WAIF_nCat ? transAgeCat : WAIF_nCat-1; // JET: mismatch in sizes of WAIF and ages. Need better fix.
	int transIndex = transmitter->groupID*AC + transmitterAge;
	if(transmitter->originType!=ST)
		transIndex = transmitter->groupID*AC + transmitterAge;
	else
		transIndex = transmitterAge*2*nE*REL_ENTRY_YR*nVISA + transmitterSex*nE*REL_ENTRY_YR*nVISA +
		transmitterEth*REL_ENTRY_YR*nVISA + transmitterRelEntry*nVISA + transmitterVisa;

	// check there's someone in the transmitter category, either in short-term or general population.
	if(transmitter->originType!=ST)
	{
		if(Simaggregated[transmitterAge][transmitterSex][transmitterROB][transmitterEth]<1)
		{
			log_info( "\nSelectTarget2(): Problem with finding transmitter in Simaggregated. Index = %d\n\n",n);
			exit(EXIT_FAILURE);
		}
	}else {
		if(Sim_ST_Immigrants[transmitterAge][transmitterSex][transmitterEth][transmitterRelEntry][transmitterVisa]<1)
		{
			log_info( "\nSelectTarget2(): Problem with finding transmitter in Sim_ST_Immigrants. Index = %d\n\n",n);
			exit(EXIT_FAILURE);
		}
	}

	// Construct the short-term immigrant accumulation here.
	int v, eY;
	double cumul_ST_Total = 0.0;
	double cumul_ST_Sim_Total = 0.0;
	double cumulShortTerm[AC*2*nE*REL_ENTRY_YR*nVISA];
	double cumulShortTermSim[AC*2*nE*REL_ENTRY_YR*nVISA];

	for(age=0;age<AC;age++)
	{
		ageCat = age/WAIF_dA; // age cat for the weightings.
		ageCat = ageCat < WAIF_nCat ? ageCat : WAIF_nCat-1; // // JET: mismatch in sizes of WAIF and ages. Need better fix.
		for(sex=0;sex<2;sex++)
		{
			for(eth=0;eth<nE;eth++)
			{
				currentWeight = WAIF_age[transAgeCat][ageCat]*WAIF_ethnic[transmitterEth][eth];
				for(eY=0;eY<REL_ENTRY_YR;eY++)
				{
					for(v=0;v<nVISA;v++)
					{
						// calculate the index within the cumulative array.
						temp = age*2*nE*REL_ENTRY_YR*nVISA + sex*nE*REL_ENTRY_YR*nVISA + eth*REL_ENTRY_YR*nVISA +
								eY*nVISA + v;
						cumulShortTerm[temp] = cumul_ST_Total + currentWeight*shortTermImmigrants[yr+OFFSET][age][sex][eth][eY][v];
						cumul_ST_Total = cumulShortTerm[temp];
						cumulShortTermSim[temp] = cumul_ST_Sim_Total + currentWeight*Sim_ST_Immigrants[age][sex][eth][eY][v];
						if(transmitter->originType==ST && temp==transIndex)
							cumulShortTermSim[temp] -= currentWeight; // One of these was the transmitter...
						cumul_ST_Sim_Total = cumulShortTermSim[temp];
					}
				}
			}
		}
	}




	// construct the weighted cumulative rate arrays for states in the aggregated population.
	cumulTotal = cumulSimTotal = 0.0;
	for(rob=0;rob<nG;rob++)
		for(eth=0; eth<nE;eth++)
			for(sex=0;sex<2;sex++)
				for(age=0;age<AC;age++)
				{
					temp = rob*nE*2*AC + eth*2*AC + sex*AC + age;
					ageCat = age/WAIF_dA;
					ageCat = ageCat < WAIF_nCat ? ageCat : WAIF_nCat-1; // // JET: mismatch in sizes of WAIF and ages. Need better fix.
					currentWeight = WAIF_age[transAgeCat][ageCat]*WAIF_ethnic[transmitterEth][eth];

					cumulDist[temp] = cumulTotal + currentWeight*Non_Simaggregated[age][sex][rob][eth];
					cumulTotal = cumulDist[temp];
					cumulDistSim[temp] = cumulSimTotal + currentWeight*Simaggregated[age][sex][rob][eth];
					if(transmitter->originType!=ST && temp==transIndex)
						cumulDistSim[temp] -= currentWeight; // remove transmitter from the cumulative distr.
					cumulSimTotal = cumulDistSim[temp];
				}



	/*
	 * There should be 4 types of individual: all combinations of short- and long-term and aggregated and instantiated.
	 *
	 * */
	double popTypeMulti[4];
	popTypeMulti[0] = cumulSimTotal;  // sim general pop
	popTypeMulti[1] = cumulSimTotal+cumulTotal; // agg general pop
	popTypeMulti[2] = cumulSimTotal+cumulTotal+cumul_ST_Sim_Total; // sim ST
	popTypeMulti[2] = cumulSimTotal+cumulTotal+cumul_ST_Sim_Total+cumul_ST_Total; // ST agg pop.

	pContact->pop_type = dist_multinom(popTypeMulti, 4);

	switch(pContact->pop_type)
	{
	case 0:
		pContact->index = dist_multinom(cumulDistSim, nE*nG*2*AC);
		break;
	case 1:
		pContact->index = dist_multinom(cumulDist, nE*nG*2*AC);
		break;
	case 2:
		pContact->index = dist_multinom(cumulShortTermSim, AC*2*nE*REL_ENTRY_YR*nVISA);
		break;
	case 3:
		pContact->index = dist_multinom(cumulShortTerm, AC*2*nE*REL_ENTRY_YR*nVISA);
	}


	// Take the zeroth contact as the real one...
	SimGroupIterator targetSGI;
	Individual* scanIndiv;

	/*
	 * All instantiated individuals are stored in the same groups, whether they're ST or general.
	 * So we need to check the type when searching in order to pick ST for ST and general for general.
	 *
	 * Searching at random: why not pick a random point in range and search modulo length?
	 * */

	// The following finds an instantiated individual if the chosen target is from the instantiated groups.
	bool target_ST;
	if(pContact->pop_type==0 || pContact->pop_type==2)
	{
		target_ST = pContact->pop_type==2;  // true if we're after a ST target.
		// It's an instantiated general pop.
		targetGroupSex = pContact->index/AC;
		targetAge = pContact->index % AC;

		targetSex = targetGroupSex%2;
		temp = targetGroupSex/2;
		targetEth = temp%nE;
		targetROB = temp/nE;

		/*
		 * with two types of individual, we don't know how many there are matching.
		 * Better algorithm: get number of indivs in the category (sim_num_active()). Choose a random indiv to start.
		 * Cycle through the set back to the original one and pick the first that matches all categories.
		 * */
		// How many in individuals match the target stats?
		nInState = Simaggregated[targetAge][targetSex][targetROB][targetEth];
		if(pContact->index==transIndex)
			nInState -= 1;  // if the transmitter is in the same category as the target.

		chosenOne = ((int) rng_rand()*nInState) + 1;
		targetCount = 0;

		// JET: should be able to scan through individuals in the link list associated with the groupSex category.
		sim_giterator_active_init(&targetSGI, targetROB, targetEth, targetSex);
		if(targetSGI.current==0)
		{
			log_info( "\nThere's nobody in this groupsex category: %d\n", targetGroupSex);
			exit(EXIT_FAILURE);
		}
		for(;!sim_giterator_end(&targetSGI);sim_giterator_next(&targetSGI))
		{
			scanIndiv = sim_giterator_current(&targetSGI);
			// Is the current individual the correct type?
			if((scanIndiv->originType!=ST && target_ST) || (scanIndiv->originType==ST && !target_ST))
				continue;

			tempAge = integerTime - (int) floor(scanIndiv->tRec_Birth);
			if(tempAge == targetAge && scanIndiv->uniqID != n) // right age + not transmitter.
			{
				targetCount++;
				if(targetCount==chosenOne)
				{
					targetIndex = scanIndiv->uniqID;
					//break;  // JET: This loop can break when the target is found. This is just to check the bookkeeping.
				}
			}
		}

		// DEBUGDEBUGDEBUGDEBUG
		// Did we find everyone that we thought was here, given we checked through everyone?
		// Just checking the bookkeeping, as described above.
		if(targetCount < nInState)
		{
			log_info( "\nNot enough targets in group.\nSource ID = %d: InState = %d: targetCount = %d\n", n, nInState, targetCount);
			if(targetIndex<0)
				log_info( "Target not found.\n\n");
			//exit(EXIT_FAILURE);
		}

		// Assign the UID of the target individual to the zeroth in the contact container.
		pContact->index = targetIndex;
	}

	if(pContact->pop_type==2)
	{
		// it's an instantiated ST.
	}

	return 0; // output returned in outArray. What do you want to indicate with this??
}

/*
 * A new version of the above that deals with differentiating between short-term and regular
 * instantiated individuals.
 * */
int selectTarget3(int n, struct Contact* pContact)
{
	int targetIndex, rob, sex, age, ageCat, eth;
	int temp, i, targetSex, targetAge, targetGroupSex, targetEth;
	double cumulTotal, cumulSimTotal;
//	int targetPopType;
	double cumulDist[nE*nG*2*AC], cumulDistSim[nE*nG*2*AC]; //weightsDist[nC*2*AC],
	double currentWeight;
	int nInState, tempAge, targetROB; //scan,

	Time t = events_get_current_time();
	int integerTime = (int) floor(t);
	Individual* transmitter = sim_get_individual(n);

	if(transmitter==NULL)
	{
		log_error("Instantiated individual with ID %d not in the array\n", n);
		exit(EXIT_FAILURE);
	}

	targetIndex = -1; // -1 for failure to find a target.

	int yr=floor(t)-T0;

	// get age and ethnicity of the transmitter.
	int transmitterEth = transmitter->ethnicity;
	int transmitterROB = transmitter->rob;
	int transmitterSex = transmitter->sex;
	int transmitterAge = integerTime - transmitter->tRec_Birth;
	int transmitterRelEntry = integerTime - transmitter->entryYear;
	int transmitterVisa = transmitter->visa;
	int transAgeCat = transmitterAge/WAIF_dA;
	transAgeCat = transAgeCat < WAIF_nCat ? transAgeCat : WAIF_nCat-1; // JET: mismatch in sizes of WAIF and ages. Need better fix.
	int transIndex = transmitter->groupID*AC + transmitterAge;
	if(transmitter->originType!=ST)
		transIndex = transmitter->groupID*AC + transmitterAge;
	else
		transIndex = transmitterAge*2*nE*REL_ENTRY_YR*nVISA + transmitterSex*nE*REL_ENTRY_YR*nVISA +
		transmitterEth*REL_ENTRY_YR*nVISA + transmitterRelEntry*nVISA + transmitterVisa;

	// check there's someone in the transmitter category, either in short-term or general population.
	if(transmitter->originType!=ST)
	{
		if(Simaggregated[transmitterAge][transmitterSex][transmitterROB][transmitterEth]<1)
		{
			log_info( "\nSelectTarget3(): Problem with finding transmitter in Simaggregated. Index = %d\n\n",n);
			exit(EXIT_FAILURE);
		}
	}else {
		if(Sim_ST_Immigrants[transmitterAge][transmitterSex][transmitterEth][transmitterRelEntry][transmitterVisa]<1)
		{
			log_info( "\nSelectTarget3(): Problem with finding transmitter in Sim_ST_Immigrants. Index = %d\n\n",n);
			exit(EXIT_FAILURE);
		}
	}

	// Construct the short-term immigrant accumulation here.
	int v, eY;
	double cumul_ST_Total = 0.0;
	double cumul_ST_Sim_Total = 0.0;
	double cumulShortTerm[AC*2*nE*REL_ENTRY_YR*nVISA];
	double cumulShortTermSim[AC*2*nE*REL_ENTRY_YR*nVISA];

	for(age=0;age<AC;age++)
	{
		ageCat = age/WAIF_dA; // age cat for the weightings.
		ageCat = ageCat < WAIF_nCat ? ageCat : WAIF_nCat-1; // // JET: mismatch in sizes of WAIF and ages. Need better fix.
		for(sex=0;sex<2;sex++)
		{
			for(eth=0;eth<nE;eth++)
			{
				currentWeight = WAIF_age[transAgeCat][ageCat]*WAIF_ethnic[transmitterEth][eth];
				for(eY=0;eY<REL_ENTRY_YR;eY++)
				{
					for(v=0;v<nVISA;v++)
					{
						// calculate the index within the cumulative array.
						temp = age*2*nE*REL_ENTRY_YR*nVISA + sex*nE*REL_ENTRY_YR*nVISA + eth*REL_ENTRY_YR*nVISA +
								eY*nVISA + v;
						cumulShortTerm[temp] = cumul_ST_Total + currentWeight*shortTermImmigrants[yr+OFFSET][age][sex][eth][eY][v];
						cumul_ST_Total = cumulShortTerm[temp];
						cumulShortTermSim[temp] = cumul_ST_Sim_Total + currentWeight*Sim_ST_Immigrants[age][sex][eth][eY][v];
						if(transmitter->originType==ST && temp==transIndex)
							cumulShortTermSim[temp] -= currentWeight; // One of these was the transmitter...
						cumul_ST_Sim_Total = cumulShortTermSim[temp];
					}
				}
			}
		}
	}




	// construct the weighted cumulative rate arrays for states in the aggregated population.
	cumulTotal = cumulSimTotal = 0.0;
	for(rob=0;rob<nG;rob++)
		for(eth=0; eth<nE;eth++)
			for(sex=0;sex<2;sex++)
				for(age=0;age<AC;age++)
				{
					temp = rob*nE*2*AC + eth*2*AC + sex*AC + age;
					ageCat = age/WAIF_dA;
					ageCat = ageCat < WAIF_nCat ? ageCat : WAIF_nCat-1; // // JET: mismatch in sizes of WAIF and ages. Need better fix.
					currentWeight = WAIF_age[transAgeCat][ageCat]*WAIF_ethnic[transmitterEth][eth];

					cumulDist[temp] = cumulTotal + currentWeight*Non_Simaggregated[age][sex][rob][eth];
					cumulTotal = cumulDist[temp];
					cumulDistSim[temp] = cumulSimTotal + currentWeight*Simaggregated[age][sex][rob][eth];
					if(transmitter->originType!=ST && temp==transIndex)
						cumulDistSim[temp] -= currentWeight; // remove transmitter from the cumulative distr.
					cumulSimTotal = cumulDistSim[temp];
				}



	/*
	 * There should be 4 types of individual: all combinations of short- and long-term and aggregated and instantiated.
	 *
	 * */
	double popTypeMulti[4];
	popTypeMulti[0] = cumulSimTotal;  // sim general pop
	popTypeMulti[1] = cumulSimTotal+cumulTotal; // agg general pop
	popTypeMulti[2] = cumulSimTotal+cumulTotal+cumul_ST_Sim_Total; // sim ST
	popTypeMulti[3] = cumulSimTotal+cumulTotal+cumul_ST_Sim_Total+cumul_ST_Total; // ST agg pop.

	pContact->pop_type = dist_multinom(popTypeMulti, 4);

	switch(pContact->pop_type)
	{
	case 0:
		pContact->index = dist_multinom(cumulDistSim, nE*nG*2*AC);
		break;
	case 1:
		pContact->index = dist_multinom(cumulDist, nE*nG*2*AC);
		break;
	case 2:
		pContact->index = dist_multinom(cumulShortTermSim, AC*2*nE*REL_ENTRY_YR*nVISA);
		break;
	case 3:
		pContact->index = dist_multinom(cumulShortTerm, AC*2*nE*REL_ENTRY_YR*nVISA);
	}


	// Take the zeroth contact as the real one...
	SimGroupIterator targetSGI;
	Individual* scanIndiv;

	/*
	 * All instantiated individuals are stored in the same groups, whether they're ST or general.
	 * So we need to check the type when searching in order to pick ST for ST and general for general.
	 *
	 * Searching at random: why not pick a random point in range and search modulo length?
	 * */

	// The following finds an instantiated individual if the chosen target is from the instantiated groups.
	int startElement;
	if(pContact->pop_type==0)
	{
		// It's an instantiated general pop.
		targetGroupSex = pContact->index/AC;
		targetAge = pContact->index % AC;

		targetSex = targetGroupSex%2;
		temp = targetGroupSex/2;
		targetEth = temp%nE;
		targetROB = temp/nE;

		/*
		 * with two types of individual, we don't know how many there are matching.
		 * Better algorithm: get number of indivs in the category (sim_num_active()). Choose a random indiv to start.
		 * Cycle through the set back to the original one and pick the first that matches all categories.
		 * Might as well look for the first indiv while cycling through, so you don't have to look for it later if there's
		 * nothing beyond startElement.
		 */

		// Initialise a group iterator.
		sim_giterator_active_init(&targetSGI, targetROB, targetEth, targetSex);
		nInState = sim_num_active(targetROB, targetEth, targetSex);
		startElement = (int) (rng_rand()*nInState);

		// A better algorithm..?
		i = 0;
		bool found1 = false; // found first before startElement.
		bool found2 = false; // found one after start element.
		bool rightType;
		for(;!sim_giterator_end(&targetSGI) && !found2;sim_giterator_next(&targetSGI))
		{
			// get the current individual.
			scanIndiv = sim_giterator_current(&targetSGI);
			// Skip if current individual is short term.
			if(scanIndiv->originType==ST)
				continue;

			tempAge = integerTime - (int) floor(scanIndiv->tRec_Birth);
			rightType = tempAge==targetAge && scanIndiv->uniqID != n;
			if(!found1 && i<startElement && rightType)
			{
				// found first match while getting to start point.
				targetIndex = scanIndiv->uniqID;
				found1 = true;
			}

			if(!found2 && i >= startElement && rightType)
			{
				// found first match after the start point.
				targetIndex = scanIndiv->uniqID; // overrides the target found getting to start point, if there was one.
				found2 = true;
			}

			i++;
		}

		// Check: if no target found, possible mismatch in individual book-keeping.
		if(!(found1 || found2))
		{
			log_info( "\nNon-short term target not found.\nSource ID = %d\n", n);
			exit(EXIT_FAILURE);
		}

		// Assign the UID of the target individual to the zeroth in the contact container.
		pContact->index = targetIndex;
	} // end of instantiated general population code block.

	int targetVisa, targetEntryYear, tempEntryYear;
	// a separate section for the short-term immigrants, due to visa, entry issues.
	if(pContact->pop_type==2)
	{
		targetVisa = pContact->index % nVISA;
		temp = pContact->index/nVISA;
		targetEntryYear = temp%REL_ENTRY_YR;
		temp = temp/REL_ENTRY_YR;
		targetEth = temp%nE;
		temp = temp/nE;
		targetSex = temp%2;
		targetAge = temp/2;

		// Initialise a group iterator.
		sim_giterator_active_init(&targetSGI, Foreign_born, targetEth, targetSex);
		nInState = sim_num_active(Foreign_born, targetEth, targetSex);
		startElement = (int) (rng_rand()*nInState);


		i = 0;
		bool found1 = false; // found first before startElement.
		bool found2 = false; // found one after start element.
		bool rightType;
		for(;!sim_giterator_end(&targetSGI) && !found2;sim_giterator_next(&targetSGI))
		{
			// get the current individual.
			scanIndiv = sim_giterator_current(&targetSGI);
			// Skip if current individual is short term.
			if(scanIndiv->originType!=ST)
				continue;

			tempAge = integerTime - (int) floor(scanIndiv->tRec_Birth);
			tempEntryYear = integerTime - targetEntryYear;
			rightType = tempAge==targetAge && scanIndiv->uniqID != n && scanIndiv->visa==targetVisa && scanIndiv->entryYear==tempEntryYear;
			if(!found1 && i<startElement && rightType)
			{
				// found first match while getting to start point.
				targetIndex = scanIndiv->uniqID;
				found1 = true;
			}

			if(!found2 && i >= startElement && rightType)
			{
				// found first match after the start point.
				targetIndex = scanIndiv->uniqID; // overrides the target found getting to start point, if there was one.
				found2 = true;
			}

			i++;
		}

		// Check: if no target found, possible mismatch in individual book-keeping.
		if(!(found1 || found2))
		{
			log_info( "\nShort term target not found.\nSource ID = %d\n", n);
			exit(EXIT_FAILURE);
		}

		// Assign the UID of the target individual to the zeroth in the contact container.
		pContact->index = targetIndex;

	} // end of instantiated short-term immigrant code block.

	return 0; // output returned in outArray. What do you want to indicate with this??
}

// New version of Transmission that doesn't call the Infect function.
int Transmission3(int n)
{
	int tempIndex;
	struct Contact targetContact;
	Time t  = events_get_current_time();
	int yr=floor(t)-T0;

	int targetSex, targetAge, targetGroupSex;
	int targetROB, targetEth, targetVisa, targetRelEntryYear;

	// Select the target, but don't instantiate it yet.
	selectTarget3(n, &targetContact);
	Individual* targetInd;
	float* pParams;  // for the re-remigration parameter set.
	Time t2Inf;

	// transfer contact array to infecting individual.
	// Not sure this process is currently handled correctly. NEED TO CHECK!!
	//memcpy(transmitter->myContacts, contactContainer, sizeof(struct Contact)*nContacts);

	/*
	 * Decide if transmission occurs and what the parameters for the infected individual are,
	 * given their status as either aggregated or instantiated.
	 * */
	if(targetContact.pop_type==0 || targetContact.pop_type==2)
	{
		///////  Individual already instantiated.
		targetInd = sim_get_individual(targetContact.index);

		// Should we infect?
		// Placeholder code: if they're not infected, infect them.
		// This should probably depend on other state elements, such as active treatment, BCG, etc.
		// This is a site for future logic spaghetti...
		if(targetInd->TBstate==qUTB || targetInd->TBstate==qR)
		{
			targetInd->TBstate = qLTB;
			targetInd->tRec_Infected = t;
			t2Inf = dist_expon(latent2InfRate);
			events_schedule(targetInd->uniqID, EVENT_ACTIVE_TB, t + t2Inf);

			log_info("\nTransmission3(): transmission occurred.\nTransmitter: %d", n);
			log_info("Instantiated target: %d\n", targetInd->uniqID);
		}
	} else
	{
		/////// Target is not instantiated.
		// Instantiate according to type now that we know transmission is happening.
		if(targetContact.pop_type==1) // Target from the aggregated population.
		{
			// it's an individual from the aggregated population...
			targetGroupSex = targetContact.index/AC;
			targetAge = targetContact.index % AC;

			targetSex  = targetGroupSex%2;
			tempIndex = targetGroupSex/2;
			targetEth = tempIndex%nE;
			targetROB = tempIndex/nE;
			targetInd = model_next_individual(targetROB, targetEth, targetSex);

			indiv_init_basic(targetInd, targetROB, targetAge, targetSex, targetEth, -1, nVISA, Unknown, NULL);
			targetInd->infSource = n;
			Non_Simaggregated[targetAge][targetSex][targetROB][targetEth]--; // remove from non-simulated individuals.
			Simaggregated[targetAge][targetSex][targetROB][targetEth]++;  // add the individual to the aggregated record of active individuals.

			if(Non_Simaggregated[targetAge][targetSex][targetROB][targetEth] < 0)
			{
			  log_info("\nIn Transmission3(), aggregate population < 0 in category: age=%d, sex=%d, rob=%d, eth=%d\n\n", targetAge, targetSex, targetROB, targetEth);
			  exit(EXIT_FAILURE);
			}

		} // end of general population instantiation block.

		if(targetContact.pop_type==3) // Target from the short-term population.
		{
			// it's an individual from the short-term immigrant population...
			targetAge = targetContact.index/(2*nE*REL_ENTRY_YR*nVISA);
			tempIndex = targetContact.index % (2*nE*REL_ENTRY_YR*nVISA);
			targetSex = tempIndex / (nE*REL_ENTRY_YR*nVISA);
			tempIndex %= nE*REL_ENTRY_YR*nVISA;
			targetEth = tempIndex/(REL_ENTRY_YR*nVISA);
			tempIndex %= REL_ENTRY_YR*nVISA;
			targetRelEntryYear = tempIndex/nVISA;
			targetVisa = tempIndex % nVISA;
			targetROB = Foreign_born;

			targetInd = model_next_individual(targetROB, targetEth, targetSex);

			// get re-emig param set.
			pParams = get_valid_params(targetEth, targetVisa, yr);
			if(pParams==NULL)
			{
				log_info("\nIn Transmission3(), couldn't find appropriate re-emig parameter set for ethnicity %d, visa %d in year %d\n\n",
						targetEth, targetVisa, yr);
				exit(EXIT_FAILURE);
			}
			indiv_init_basic(targetInd, targetROB, targetAge, targetSex, targetEth, targetRelEntryYear, targetVisa, ST, pParams);
			targetInd->infSource = n;
			shortTermImmigrants[yr+OFFSET][targetAge][targetSex][targetEth][targetRelEntryYear][targetVisa]--; // remove from non-simulated individuals.
			// add the individual to the aggregated record of active ST individuals.
			Sim_ST_Immigrants[targetAge][targetSex][targetEth][targetRelEntryYear][targetVisa]++;

			if(shortTermImmigrants[yr+OFFSET][targetAge][targetSex][targetEth][targetRelEntryYear][targetVisa] < 0)
			{
			  log_info("\nIn Transmission3(), short-term immigrant population < 0 in category: age=%d, sex=%d, ethnicity=%d, entry year=%d, visa=%d\n\n",
						targetAge, targetSex, targetEth, targetRelEntryYear, targetVisa);
			  exit(EXIT_FAILURE);
			}
		} // end of short-tem population instantiation block.

		// Transmission occurred...
		// Set up the disease state of the individual, etc, here...
		targetInd->TBstate = qLTB;
		targetInd->tRec_Infected = t;
		t2Inf = dist_expon(latent2InfRate);
		events_schedule(targetInd->uniqID, EVENT_ACTIVE_TB, t + t2Inf);

		log_info("\nTransmission3(): transmission occurred.\nTransmitter: %d", n);
		log_info("Target: %d\n", targetInd->uniqID);
	}

	// Assign a time for another infection event from this transmitter.
	Time t2Transmit = dist_expon(basicInfectionRate);
	events_schedule(n, EVENT_TRANSMISSION, t + t2Transmit);

	return 0;
}


int pop_event_death(const ScheduledEvent* e) {
  int a, sex, rob, eth;
    
  int n = e->indiv_id;
  double t = e->event_time;
  int yr = floor(t);
  int relEntryYear;
  Individual* indiv = sim_get_individual(n);
  
  indiv->tRec_died = t; //record time of death
  sim_death_emigrate(indiv, MS_DEAD);
  //indiv->modelStatus = MS_DEAD;  
  //registerDeadEmigrated(n, MS_DEAD);
  
  //Note the cause of death i.e postmortem
  // igor: will replace
  // indiv->t[pTBDeath] with events_get_time(n,pTBDeath]
 
  // DEBUG...
  log_info("Death()\tind=%d\ttime:%f", n, t);

  
  // remove from the sim-aggregated population accounts.
  a = floor(t - indiv->tRec_Birth);
  sex = indiv->sex;
  rob = indiv->rob;
  eth = indiv->ethnicity;
  
  // NEED TO KNOW WHAT KIND OF INDIVIDUAL THIS IS IN ORDER TO REMOVE THEM FROM THE CORRECT AGGREGATE.
  int new_value = 0;
  if(indiv->originType==ST)
  {
	  // it's a short-term migrant.
	  relEntryYear = yr - indiv->entryYear; // years prior to current year that you entered.
	  if(relEntryYear < 0)
	  {
		  log_error("Error in Death(...) for uiqUid = %d\n", n);
		  log_error("Year index: %d\tEntry year index: %d\n", yr, indiv->entryYear);
		  exit(EXIT_FAILURE);
	  }
	  if(relEntryYear <= REL_ENTRY_YR) // otherwise, this individual dropped out of the aggregate count automatically.
	  {
		  if(indiv->visa==nVISA) // JET: debugging potential segmentation error.
			  log_error("DEBUG: pop_event_death(): Instantiated individual %d is short-term with visa index nVISA.\n", indiv->uniqID);

		  new_value = --Sim_ST_Immigrants[a][sex][indiv->ethnicity][relEntryYear][indiv->visa];
	  }
  } else {
	  // It's not a short term immigrant, so visa type isn't relevant and it's in the general aggregate.
	  new_value = --Simaggregated[a][sex][rob][eth];
  }

  
  if(new_value < 0)
  {
	  log_error("Time = %f\n", t);
	  log_error("Error in Death(...) accounting for uiqUid = %d\n", n);
	  exit(EXIT_FAILURE);
  }
  
  events_cancel_all(n); // Cancel any events that are scheduled.
  
  return 1;

}



int pop_event_emigrate(const ScheduledEvent* e) {
	int sex, a, rob, eth;
	double t = e->event_time;
	int n = e->indiv_id;
	int yr = floor(t);
	int relEntryYear;
	bool error_flag = false;
	Individual* indiv = sim_get_individual(n);


	//indiv->modelStatus = MS_EMIGRATED;
	indiv->tRec_emigrated = t;
	//registerDeadEmigrated(n, MS_EMIGRATED);
	sim_death_emigrate(indiv, MS_EMIGRATED);

	log_info("Emigrate()\tind=%d\ttime:%f", n+5, t);

	// remove from the sim-aggregated population accounts.
	a = floor(t - indiv->tRec_Birth); //Compute the age at emigration for accounting purposes.
	sex = indiv->sex;
	rob = indiv->rob;
	eth = indiv->ethnicity;

	// NEED TO KNOW WHAT KIND OF INDIVIDUAL THIS IS IN ORDER TO REMOVE THEM FROM THE CORRECT AGGREGATE.
	if(indiv->originType==ST)
	{
		// it's a short-term migrant.
		relEntryYear = yr - indiv->entryYear; // years prior to current year that you entered.
		if(relEntryYear < 0)
		{
			log_error("Error in Emigrate(...) for ID = %d\n", n);
			log_error("Year index: %d\tEntry year index: %d\n", yr, indiv->entryYear);
			exit(EXIT_FAILURE);
		}
		if(relEntryYear < REL_ENTRY_YR) // otherwise, this individual dropped out of the aggregate count automatically.
		{
			if(indiv->visa==nVISA) // JET: debugging potential segmentation error.
				log_error("DEBUG: pop_event_emigrate(): Instantiated individual %d is short-term with visa index nVISA.\n", indiv->uniqID);

			Sim_ST_Immigrants[a][sex][indiv->ethnicity][relEntryYear][indiv->visa]--;
			error_flag |= Sim_ST_Immigrants[a][sex][indiv->ethnicity][relEntryYear][indiv->visa] < 0;
		}
	} else {
		// it's from the general aggregate.
		Simaggregated[a][sex][rob][eth]--;
		error_flag |= Simaggregated[a][sex][rob][eth] < 0;  // true if below zero.
	}


	// If this is a remainer, their visa entry is 3 and beyond the end of the array!!
	if(error_flag)
	{
		log_error("Time = %f\n", t);
		log_error("Error in Emigrate(...) accounting for uiqUid = %d\n", n);
		exit(EXIT_FAILURE);
	}

	events_cancel_all(n); // Cancel any events that are scheduled.

	return 1;

}


/*
 * Get a survival time, given that the individual has survived to startPoint already.
 * The array surv only needs to be proportional to survival probability.
 * */
double pop_getImmigReemig(double startPoint, float* pParams)
{
	float k, delta;
	int i, N;
	double reemigTime, surv[30], times[30];  // MAGIC NUMBER! 25 years should be enough.
	k = pParams[1];
	delta = pParams[2];

	// generate survival curve from startPoint.
	N = sizeof(surv)/sizeof(double);
	for(i=0; i<N;i++)
	{
		times[i] = i;
		surv[i] = 1.0-tanh(0.5*k*(i-delta));
	}
	reemigTime = dist_survival(times, surv, N, startPoint);

	return reemigTime;
}



/*
 * Adjusts the given influx and stay probability values (in inOutArray) according to
 * the immediate settler data, conditional on visa type and settler flag.
 * inOutArray = [p, I0].
 * The theory behind it is described in the Overleaf document.
 * yearIndex is the model year (2011 = 0)
 * */
static void settlementParamAdj2(int ethIndex, int visaIndex, int yearIndex, float* inOutArray)
{
	float S, I0, p;
	int settlerYear = yearIndex;
	// If it's the familyAgg visa class and settlers are included, make the adjustment.
	if(visaIndex==0 && include_settlers)
	{
		// get an index for the settler year, accounting for the range of data available.
		settlerYear = settlerYear < ImmediateSett_YRS ? settlerYear : ImmediateSett_YRS-1;
		S = ImmediateSettlerInflow[settlerYear][ethIndex];
		p = inOutArray[0];
		I0 = inOutArray[1];
		inOutArray[0] = (I0 + S*p)/(I0 + S);
		inOutArray[1] = I0 + S;
	}

	return;
}

/*
 * Calculate the survival probability for an immigrant to the beginning of year i, given a
 * set of parameter values from the dataset.
 * i is an integer and i=0 is when the immigrant has just arrived.
 * Just the survival of the immigrants who will be re-emigrating now....
 */
float immigrantSurvival(int i, float* pParams)
{
	float survProb, k, delta, norm;
	//p = pParams[0];
	k = pParams[1];
	delta = pParams[2];

	norm = 0.5*( 1.0-tanh(-0.5*k*delta) );
	survProb = 0.5*( 1.0-tanh(0.5*k*(i-delta)) )/norm;

	return survProb;
}



