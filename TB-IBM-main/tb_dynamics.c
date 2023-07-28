#include "tb_dynamics.h"

#include "events.h"
#include "events_scheduler.h"
#include "simulated_individuals.h"
#include "dist.h"

#include "log.h"

#include <math.h>

/* Infection transmission */
//Basic transmission hazard
double basicInfectionRate = 0.;

// rate at which latent individuals (E) convert to qPATB (I).
double latent2InfRate = 0.;

// rate of infectious to recovered.
static double inf2RecRate = 0.;

int tb_read_parameters(ParameterTable* pt) {
  int status = 0;

  // DEBUG: this is for the SEIR test set-up of the model.
  status += param_read_d(pt, "latent2Inf", &latent2InfRate);
  status += param_read_d(pt, "inf2Rec", &inf2RecRate);
  
  // static
  status += param_read_d(pt, "basicInfectionRate", &basicInfectionRate);
  //status += param_read_d(pt, "iprev1", &immigrationPrev);
  return status;
}

void tb_active_DEBUG(int n) {
  Time t = events_get_current_time();
  Individual* indiv = sim_get_individual(n);
  
  log_info("activeTB_DEBUG()\tind=%d\ttime:%f", n, t);
  
  // Update status of individual.
  indiv->TBstate = qPATB;
  indiv->tRec_Active_TBdisease = t;

  // generate a time to recovery.
  Time t2Rec;
  t2Rec = dist_expon(inf2RecRate);
  events_schedule(indiv->uniqID, EVENT_RECOVER, t + t2Rec);

  // generate a time to transmission event.
  Time t2Transmit = dist_expon(basicInfectionRate);
  events_schedule(indiv->uniqID, EVENT_TRANSMISSION, t + t2Transmit);

  return;
}

/*
 * DEBUG function: Recovery of an infected in the SEIR set-up.
 * */
void tb_recovery_DEBUG(int n)
{
	Time t = events_get_current_time();
	Individual* indiv = sim_get_individual(n);

	indiv->tRec_Recovery = t;
	indiv->TBstate = qR;

	// DEBUGDEBUGDEBUGDEBUGDEBUG
	//logger_log_info(loggerDebug,"%d\t%f", indiv->uniqID, t-indiv->tRec_Active_TBdisease);

	// Cancel any transmission events.
	events_cancel(indiv->uniqID, EVENT_TRANSMISSION);

	return;
}
