/*
 * reports.c
 *
 * Code for report generation and instantiated loggers.
 *
 */

#include "reports.h"

#include "model.h"
#include "events.h"
#include "events_scheduler.h"
#include "simulated_individuals.h"

#include "population.h"

#include "log.h"

#include <stdio.h>
#include <stdbool.h>
#include <math.h>
#include <string.h>

// **** Parameters
static char instantiated_fname[MAX_FILENAME_SIZE];
static char demography_fname[MAX_FILENAME_SIZE];
//static bool demography_accum;

// Demography report
#define MAXOUTTIMES 100
static double outTimes[MAXOUTTIMES];
static int otimes_length;
static int outIndex;  // set to 0 by compiler
static bool firstCall = true;


static int Stocktaking();
static int rep_demography_do();

int rep_read_parameters(ParameterTable* pt) {
	int status=0;

	status += param_read_s(pt, "report-demography-filename", demography_fname);
	status += param_read_d_array(pt, "report-demography-times", outTimes, MAXOUTTIMES, &otimes_length);

	//status += param_read_i(pt, "report-demography-accum", (int*)&demography_accum);
	status += param_read_s(pt, "report-instantiated-filename", instantiated_fname);
	return status;
}

void rep_initialise() {
	// Demography report
	outIndex = 0;
	double rep_time = outTimes[outIndex];
	outIndex++;

	events_schedule(INDIV_CLOCK, CLOCK_REPORT,rep_time);
}

void rep_finalise() {

}

/*
int screen_log_write_header(int argc, char** argv)
{
  int memTotal=0, temp=0;

  int i;
  for(i=0;i<argc;i++)
    log_info( "Cmd line arg %d: %s", i, argv[i]);


  log_info("");

  log_info( "Sizeof(bool): %zu", sizeof(bool));
  log_info( "Sizeof(int): %zu", sizeof(int));
  log_info( "Sizeof(float): %zu", sizeof(float));
  log_info( "Sizeof(double): %zu", sizeof(double));
  log_info( "Sizeof(unsigned int): %zu\n", sizeof(unsigned int));
  log_info( "Sizeof(short): %zu", sizeof(short));
  // log_info( "Sizeof(Indiv): %zu", sizeof(A[1]));
  
  log_info( "\n\nMemory allocations:");
  temp = (int) sizeof(Non_Simaggregated);
  log_info( "Non_Simaggregated[][][][] = %d", temp);
  memTotal += temp;
  temp = (int) sizeof(Simaggregated);
  log_info( "Simaggregated[][][] = %d", temp);
  memTotal += temp;
  temp = (int) sizeof(MortRates);
  log_info( "MortRates[][][][] = %d", temp);
  memTotal += temp;
  temp = (int) sizeof(Survival2);
  log_info( "Survival2[][][][] = %d", temp);
  memTotal += temp;
  temp = (int) sizeof(EMrate3);
  log_info( "EMrate3[][][][][] = %d", temp);
  memTotal += temp;
  temp = (int) sizeof(EM_Survival2);
  log_info( "EM_Survival2[][][][][] = %d", temp);
  memTotal += temp;
  temp = (int) sizeof(immigData);
  log_info( "immigData[][][][][] = %d", temp);
  memTotal += temp;
  
  
  log_info("Total of above: %f MB\n", memTotal/MByteSize);
  
  return 1;  // MortRates
}
*/


/*
 * Instantiated individuals - end of run - not used
 * */

static int DemogInstantiated()
{
  
  bool remainerFlag;
  Individual* indiv;
  FILE* demogFileptr = NULL;
  demogFileptr = fopen(instantiated_fname, "w");
  fprintf(demogFileptr, "# Output from DemogInstantiated()\n\n");

  SimIterator it;
  for(sim_iterator_init(&it); !sim_iterator_end(&it); sim_iterator_next(&it)) {
    indiv = sim_iterator_current(&it);
    //for(i=FIRST_AVAILABLE; i<uniqIndex;i++) {
    remainerFlag = false;
    fprintf(demogFileptr, "Individual %d: ", indiv->uniqID);
    fprintf(demogFileptr, "Ethnicity %d: ", indiv->ethnicity);
    switch(indiv->visa) {
    case 0:
      fprintf(demogFileptr, "Visa - Family Aggregate\n");
      break;
    case 1:
      fprintf(demogFileptr, "Visa - Study\n");
      break;
    case 2:
      fprintf(demogFileptr, "Visa - Work\n");
      break;
    default:
      remainerFlag = true;
      fprintf(demogFileptr, "Remainer\n");
    }
    
    fprintf(demogFileptr, "Birth: %f\n", indiv->tRec_Birth);
    if(!remainerFlag)
      fprintf(demogFileptr, "Entry year: %d\n", T0 + indiv->entryYear);
    else{
      fprintf(demogFileptr, "Entry year: NA\n");
    }
    
    fprintf(demogFileptr, "Emigrated: %f\n", indiv->tRec_emigrated);
    fprintf(demogFileptr, "Death: %f\n", indiv->tRec_died);
    fprintf(demogFileptr, "\n");
  }
  
  fclose(demogFileptr);
  
  return 1;
}


int rep_instantiated()
{
  Individual* a;
  FILE* demogFileptr = NULL;
  demogFileptr = fopen(instantiated_fname, "w");
  fprintf(demogFileptr, "# Output from DemogInstantiated2()\n#\n");
  fprintf(demogFileptr, "UID\tStatus\tVisa\tEthnicity\tSex\tBirthDate\tImmigrated\tEmigrated\tDied\tScreened\tLatent\tInfected\tRecovered\tSource\n");

  SimIterator it;
  for(sim_iterator_init(&it); !sim_iterator_end(&it); sim_iterator_next(&it)) {
    //for(i=FIRST_AVAILABLE; i<uniqIndex;i++) {
    a = sim_iterator_current(&it);
    fprintf(demogFileptr, "%d\t", a->uniqID);
    switch(a->originType) {
    case ST:
      fprintf(demogFileptr, "ST\t");
      break;
    case Rem:
      fprintf(demogFileptr, "Rem\t");
      break;
    case Unknown:
      fprintf(demogFileptr, "XX\t");
      break;
    default:
      break;
    }
    
    fprintf(demogFileptr, "%d\t", a->visa);
    
    fprintf(demogFileptr, "%d\t%d\t%.0f\t", a->ethnicity, a->sex, floor(a->tRec_Birth+0.5));
    
    // entry year.
    if(a->entryYear==ENTRY_NA)
      fprintf(demogFileptr, "NA\t");
    else
      fprintf(demogFileptr, "%d\t", a->entryYear+T0);
    
    if(a->tRec_emigrated>T0) {
      fprintf(demogFileptr, "%.4f\t", a->tRec_emigrated);
    } else {
      fprintf(demogFileptr, "NA\t");
    }
    
    if(a->tRec_died>T0) {
      fprintf(demogFileptr, "%.4f\t", a->tRec_died);
    } else {
      fprintf(demogFileptr, "NA\t");
    }
    
    // Screening.
    if(a->tRec_Screening < T0)
      fprintf(demogFileptr, "NA\t"); // no screening.
    else
      fprintf(demogFileptr, "%.4f\t", a->tRec_Screening);

    // Latent.
    if(a->tRec_Infected < T0)
      fprintf(demogFileptr, "NA\t"); // no infection.
    else
      fprintf(demogFileptr, "%.4f\t", a->tRec_Infected);

    // Infectious.
    if(a->tRec_Active_TBdisease < T0)
      fprintf(demogFileptr, "NA\t"); // no active disease.
    else
      fprintf(demogFileptr, "%.4f\t", a->tRec_Active_TBdisease);

    // Recovered.
    if(a->tRec_Recovery < T0)
      fprintf(demogFileptr, "NA\t"); // no recovery.
    else
      fprintf(demogFileptr, "%.4f\t", a->tRec_Recovery);

    // Infection source.
    if(a->infSource < 0)
      fprintf(demogFileptr, "NA"); // no transmission within model.
    else
      fprintf(demogFileptr, "%d", a->infSource);

    fprintf(demogFileptr, "\n");
  }
  
  fclose(demogFileptr);
  
  return 1;
}


/* 
 * Demography information per year.
 * Event driven report
 */

/*
 * Writes report using current demography informations
 * schedules next (demography) reporting event     
 * */
int rep_demography_handle()
{
  Time t = events_get_current_time();
  log_info("Output_JET2: time = %f", t);
  
  Stocktaking();
  rep_demography_do();
  
  double currentOutTime;

  if(outIndex >= otimes_length)
    currentOutTime = t + T1;  // set event beyond end of  model run.
  else {
    // if value in array is neg, then out of events...
    //currentOutTime = outTimes[outIndex] > 0 ? outTimes[outIndex] : T1 + 1;
    currentOutTime = outTimes[outIndex];
  }
  outIndex++;
  
  events_schedule(INDIV_CLOCK, CLOCK_REPORT, currentOutTime);

  return 1;
}



int rep_demography_do() {
  Time t = events_get_current_time();
  int yr, ethnicity, s, rob, a, entryYear, visa;
  int valueSim, valueNonSim;
  yr =floor(t)-T0;
  FILE* fp = NULL;
  
  if(firstCall) {
	  fp = fopen(demography_fname, "w");
	  fprintf(fp, "Year\tEthnicity\tSex\tROB\tAge\tSimNonSim\tClass\tValue");
	  firstCall = false;
  } else {
	  fp = fopen(demography_fname, "a");
  }

  for(ethnicity=0;ethnicity<nE;ethnicity++)
  {
	  for(s=0;s<2;s++)
	  {
		  for(rob=0;rob<nG;rob++)
		  {
			  for(a=0;a<AC;a++)
			  {
				  // Aggregated non-simulated general population.
				  fprintf(fp, "\n%d\t%d\t%d\t%d\t%d\tNonSim\tGen\t", (int) floor(t), ethnicity, s, rob, a);
				  fprintf(fp, "%d", Non_Simaggregated[a][s][rob][ethnicity]);
				  // Simulated general population as recorded in aggregated form.
				  fprintf(fp, "\n%d\t%d\t%d\t%d\t%d\tSim\tGen\t", (int) floor(t), ethnicity, s, rob, a);
				  fprintf(fp, "%d", Simaggregated[a][s][rob][ethnicity]);

				  // short-term migrant population, simulated and aggregated.
				  if(rob==Foreign_born)
				  {
					  // no short-term UK born.
					  valueNonSim = valueSim = 0;
					  for(entryYear=0;entryYear<REL_ENTRY_YR;entryYear++)
					  {
						  for(visa=0;visa<nVISA;visa++)
						  {
							  valueNonSim += shortTermImmigrants[yr+OFFSET][a][s][ethnicity][entryYear][visa];
							  valueSim += Sim_ST_Immigrants[a][s][ethnicity][entryYear][visa];
						  } // end of visa loop.
					  } // end of entry year loop.

					  // Aggregated non-simulated general population.
					  fprintf(fp, "\n%d\t%d\t%d\t%d\t%d\tNonSim\tST\t", (int) floor(t), ethnicity, s, rob, a);
					  fprintf(fp, "%d", valueNonSim);
					  // Simulated general population as recorded in aggregated form.
					  fprintf(fp, "\n%d\t%d\t%d\t%d\t%d\tSim\tST\t", (int) floor(t), ethnicity, s, rob, a);
					  fprintf(fp, "%d", valueSim);
				  }
			  }
		  }
	  }
  }

  fflush(fp);

  return 1;
}





/*
 * A stock-taking function that checks the match between the instantiated individuals and their aggregate representation
 * at any given time.
 * */
int Stocktaking()
{
  int nSimAgg, nSTAgg, age, relEntryYear;
  int rob, eth, sex, visa;
  Individual* a;
  bool ST_flag;
  Time t = events_get_current_time();
  
  // get current year.
  int yr = floor(t);
  
  // create temporary copies of Simagg and Sim_ST... for the current year.
  // [nC] = [nG][nE]
  int tempSimAgg[AC][2][nG][nE];
  nSimAgg = AC*2*nG*nE;
  memcpy(tempSimAgg, Simaggregated, nSimAgg*sizeof(int));
  
  int tempSTAgg[AC][2][nE][REL_ENTRY_YR][nVISA];
  nSTAgg = AC*2*nE*REL_ENTRY_YR*nVISA;
  memcpy(tempSTAgg, Sim_ST_Immigrants, nSTAgg*sizeof(int));
  
  log_info("\n#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~");
  log_info("Stocktaking(): Time = %f", t);
  // loop through the instantiated and remove them from the copied records.
  SimIterator it;
  for(sim_iterator_init(&it); !sim_iterator_end(&it); sim_iterator_next(&it)) {
    
    a = sim_iterator_current(&it);
    if(a->modelStatus != MS_ACTIVE)  // the dead and the departed are already accounted for.
      continue;
    
    age = floor(t - a->tRec_Birth); //Compute the age at emigration for accounting purposes.
    sex = a->sex;
    rob = a->rob;
    eth = a->ethnicity;
    
    // is it in the normal aggregate?
    ST_flag = a->originType==ST;
    if(ST_flag) {
      // short term...
      relEntryYear = yr - a->entryYear;
      tempSTAgg[age][sex][eth][relEntryYear][a->visa]--;
    } else {
      // general aggregate...
      tempSimAgg[age][sex][rob][eth]--;
    }
    
    // out of range:
    if((ST_flag && (relEntryYear < 0 || relEntryYear >= REL_ENTRY_YR)) || age >= AC) {
      log_error("Stocktaking: Some kind of index range problem");
    }
    
  }
  
  // Check for non-zeros...
  bool problem_flag=false;
  for(age=0; age<AC; age++) {
    for(sex=0; sex < 2; sex++) {
      for(rob=0; rob < nG; rob++) {
	for(eth=0; eth < nE; eth++) {
	  if(tempSimAgg[age][sex][rob][eth]!=0) {
	    log_info("Problem in aggregate: age=%d, sex=%d, rob=%d eth=%d: Value=%d", age, sex, rob, eth, tempSimAgg[age][sex][rob][eth]);
	    problem_flag = true;
	  }
	  if(rob == Foreign_born) { // only foreign born in ST.
	    for(visa=0; visa<nVISA; visa++) {
	      for(relEntryYear=0; relEntryYear<REL_ENTRY_YR; relEntryYear++) {
		if(tempSTAgg[age][sex][eth][relEntryYear][visa]!=0) {
		  log_info("Problem in ST: age=%d, sex=%d, eth=%d, relEntry=%d, visa=%d: Value=%d", age, sex, eth, relEntryYear, visa, Sim_ST_Immigrants[age][sex][eth][relEntryYear][visa]);
		  problem_flag = true;
		}
	      } // rel entry loop.
	    } // visa loop.
	  } // ethnicity loop
      } // rob loop.
      }
    } // sex loop.
  }// age loop.
  
  
  if(!problem_flag)
    log_info("Everything is apparently OK.");
  
  log_info("#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n");
  
  return 1;
}

