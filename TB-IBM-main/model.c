#include "model.h"

#include "events.h"
#include "events_scheduler.h"
#include "simulated_individuals.h"

#include "population.h"
#include "tb_dynamics.h"
#include "test_treatment.h"
#include "reports.h"

#include "log.h"

#include "dist.h"


#include <math.h>
#include <string.h>

static char events_logger_fn[MAX_FILENAME_SIZE];
static bool log_events = false;

static int dispatch(const ScheduledEvent* e);

/* Model interface */
SimulationParameters the_sim_params;

SimulationParameters* model_get_sim_parameters(){
  return &the_sim_params;
}

int model_read_parameters(ParameterTable* pt) {
  int status = 0;
  SimulationParameters* sparams = model_get_sim_parameters();
  
  status += param_read_i_default(pt, "seed", &sparams->seed, -1);
  status += param_read_i(pt, "initial-sim-individuals",
			 &sparams->initial_sim_indiv);
  status += param_read_i(pt, "increment-individuals", &sparams->increment_indiv);
  status += param_read_d(pt, "t-end", &sparams->t_end);
  status += param_read_s(pt, "input-dir", sparams->input_dir);

  if (param_get(pt,"events-logger-filename") != NULL) {
    status += param_read_s(pt, "events-logger-filename", events_logger_fn);
    log_events = true;
  }  

  status += tb_read_parameters(pt);
  status += treat_read_parameters(pt);
  status += rep_read_parameters(pt);

  status += pop_read_parameters(pt);

  return status;
}

int model_read_data() {
  pop_read_data();
  return 0;
}

int model_initialise() {
  SimulationParameters* sparam;

  sparam = model_get_sim_parameters();
  int num_indiv = sparam->initial_sim_indiv + NPSEUDO + 1;
  
  events_allocate(num_indiv, ETYPE_TOTAL, num_indiv, 20, T0);
  sim_init(num_indiv, NPSEUDO + 1);

  // loggers
  if (log_events)
    events_logger_open(events_logger_fn, LOG_INFO);
  
  // initialise population
  pop_initialise();
  // Start external event generator for aggregated population evolution.
  pop_evolution_next();

  rep_initialise(); // reports

  return 0;
}

void model_run() {
  int n;
  ScheduledEvent e;
  Time t_current;
  SimulationParameters* sparams = model_get_sim_parameters();
  
  n = events_next(&e);
  t_current = e.event_time;  // same as events_get_current_time();
  
  while(n > 0 && t_current < sparams->t_end) {
    if (n <= NPSEUDO)
      log_info("dispatch -> Indiv CLOCK event %s time %f", events_name(n, e.event_type), t_current);
    else {
      log_info("dispatch -> Indiv %d event %s time %f",n, events_name(n, e.event_type), t_current);
    }
    dispatch(&e);
    n = events_next(&e);
    t_current = e.event_time;
  }
  if (n==0)
    log_info("No more events to process");
  else
    log_info("Reached end-of-simulation time at %f" , t_current);
}

// called at the end of simulation
void model_finalise() {
  
  rep_instantiated();

  sim_free();
  events_free();

  if (log_events)
    events_logger_free();
}

int model_memory_allocation() {
  return events_memory_allocation();
}

Individual* model_next_individual(int rob, int eth, int sex) {
  Individual* indiv  = sim_next_individual(rob, eth, sex);
  if (indiv == NULL) {
    SimulationParameters* sparam = model_get_sim_parameters();
    sim_reallocate(sparam->increment_indiv);
    // need to expand the events array as well...
    events_reallocate(sparam->increment_indiv);   // JET: added on the advice of Igor.
    indiv  = sim_next_individual(rob, eth, sex);
    if (indiv == NULL) {
      log_error("Couldn't generate new simulated individual");
      exit(EXIT_FAILURE);
    }
  }
  return indiv;
}


/* end model interface */


/*
 * When this function is called, age is really a membership of a particular age class.
 * Ages are often drawn as continuous random variables, but they're not used in that way.
 * So we convert [0,1) => 0, [n,n+1) => n = age class.
 * Takes:
 * relEntryYear - how many years back was entry relative to current year. >=0. -1 == NA.
 * pParams: an array of re-emigration parameters for short-term immigrants or NULL if not short-term.
 * Returns:
 * dummy int.
 * */
int indiv_init_basic(Individual* indiv, int rob, int ageClass, int s,
		 int ethnicity, int relEntryYear, int visa, enum originStatus ImigStat, float* pParams)
{
  double age;
  age = (double) ageClass;
    
  double t = events_get_current_time();
  int yr = floor(t);
  
  indiv->tRec_died = 0;
  indiv->tRec_emigrated = 0;
  

  //Clear_Time_Records(n); //Initialise time records
  memset(indiv->tRec, 0, MaxT_Rec * sizeof(double));
  
  indiv->tRec_Birth = floor(t - age); //ensure dob is 1 January
  indiv->tRec_Screening = -1.0; 	// negative for unscreened.
  
  indiv->rob = rob;     //Set to rob
  indiv->ethnicity = ethnicity;
  indiv->sex = s;       //Assign sex.
  indiv->groupID = sim_group_index(rob, ethnicity, s);
  indiv->modelStatus = MS_ACTIVE;
  indiv->originType = ImigStat;
  indiv->infSource = -1;  // default value;
  
  if(relEntryYear < 0)
    {
      indiv->entryYear = ENTRY_NA;
    } else{
    indiv->entryYear = yr - relEntryYear;
  }
  indiv->visa = visa;
  
  indiv->TBstate = qUTB;
  
  // JET: cohort index for both mortality and emigration.
  int cohortIndex = indiv->tRec_Birth - T0 + AC - 1;
  if(cohortIndex<0)
    cohortIndex = 0;
  
  // NEW SURVIVAL COHORT CONSTRUCTION! TEST THIS!!
  
  
  // Schedule death and emigration
  static short event_types[2];
  static double tes[2] = { 0.0, 0.0 };
  double t_death = floor(t - age + dist_survival(A1, Survival2[ethnicity][s][cohortIndex], AC+1, age)) + 1 - E*1;
  // emigration time depends on imigStatus (short-term or not).
  double emigAge, emigTime;
  if(ImigStat==ST)
  {
	  // short-term immigrant.
	  emigTime = pop_getImmigReemig(relEntryYear, pParams);
  } else {
	  // Not a short-term immigrant.
	  emigAge = dist_survival(A1, EM_Survival2[rob][ethnicity][s][cohortIndex], AC+1, age);
	  emigTime = emigAge - age;
  }
  double t_emigrate = floor(t + emigTime)+1-E*2; // TODO: Should we be adding 1 here??
  event_types[0] = EVENT_DEATH;    tes[0] = t_death;
  event_types[1] = EVENT_EMIGRATE; tes[1] = t_emigrate;
  
  // events_cancel_list(n, 2, event_ids); -- no need, no events scheduled before
  events_schedule_list(indiv->uniqID, 2, event_types, tes);

  return 1;
}


/*
 * A function to instantiate individuals of a given type in bulk.
 * Takes:
 * N - number to generate.
 * Individual details: rob, a, s, eth, visa.
 * Categorical flags.
 * Returns: number generated.
 * */
int bulkInstantiation(Time t, int N, int rob, int a, int s, int eth, int visa, bool l_flag,
		bool s_flag, enum originStatus imigInfo, float* pParams) {
  int nGenerated = 0, i;
  float t2Screening, t2Diag;
  double survivalTimes[] = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0};
  Individual* indiv;
  int id;
  
  // generation loop.
  for(i=0;i<N;i++)
  {
    indiv = model_next_individual(rob, eth, s);
    id = indiv->uniqID;
    indiv_init_basic(indiv, rob, a, s, eth, 0, visa, imigInfo, pParams);
    nGenerated++;
       
    if(s_flag) {
	// schedule screening.
	t2Screening = dist_survival(survivalTimes, screeningSurvival, 6, 0);
	events_schedule(id, EVENT_IMM_TB_SCREEN, t+t2Screening);
    }
    
    if(l_flag) {
      // schedule a diagnosis.
      indiv->TBstate = qLTB;  // set latent state.
      indiv->tRec_Infected = t;
      // Diagnosis.
      t2Diag = dist_expon(latent2InfRate);
      events_schedule(id, EVENT_ACTIVE_TB, t + t2Diag);
    }

  }

  return nGenerated;
}

/*
 * Find a set of emigration survival parameters for a given eth, visa and year.
 * Takes: ethnicity, visa index and model year.
 * Returns: aa pointer to a parameter set or NULL if not found.
 * */
float* get_valid_params(int eth, int visa, int model_year)
{
	int yr_index = model_year + OFFSET;
	yr_index = yr_index < SHORT_IMM_ENTRY_RANGE_MODEL ? yr_index : SHORT_IMM_ENTRY_RANGE_MODEL-1;
	while(yr_index >=0 && ImmSurvModelParams[eth][visa][yr_index][0] < 0)
		yr_index--;

	if(yr_index < 0)
		return NULL;
	else
		return ImmSurvModelParams[eth][visa][yr_index];
}

/* *** static functions **** */

int dispatch(const ScheduledEvent* e) {
  int n;
    
  n = e->indiv_id;
    
  if (n== INDIV_CLOCK) {
    switch(e->event_type)  { //Process the event.
    case CLOCK_POP_EVOL:
      pop_evolution_do();
      //IntegratedPopEvolution4(); 
      break;
    case CLOCK_REPORT:
      rep_demography_handle(e);  // Takes times off the outTimes array.
      break; // JET: output report.
    default:
      log_error("Dispatch(): unknown clock event: %d", e->event_type);
      exit(EXIT_FAILURE);
    }
  } else {
    switch(e->event_type)
    { //Process the event.
    case EVENT_DEATH: // executed
      pop_event_death(e);
      break; //[death]
    case EVENT_ACTIVE_TB:
      tb_active_DEBUG(n);
      break; //[fake debug event]
    case EVENT_EMIGRATE:
      pop_event_emigrate(e);
      break; //[emigration from UK]
    case EVENT_IMM_TB_SCREEN:
      treat_immigrant_tb_screening(n);
      break; //[Immigrant_TB_screening]
    case EVENT_TRANSMISSION:
    	Transmission3(n);
    	break; // [Transmission event]
    case EVENT_RECOVER:
    	tb_recovery_DEBUG(n);
    	break; // [Recovery event]
    default:
      log_error("Dispatch(): unknown individual: %d", e->event_type);
      exit(EXIT_FAILURE);
    }
  }
  
  return 1;
}






