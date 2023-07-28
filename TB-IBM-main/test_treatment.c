#include "test_treatment.h"

#include "events.h"
#include "events_scheduler.h"
#include "simulated_individuals.h"

#include "log.h"

// Survival against screening, given that you're going to be screened.
double screeningSurvival[6] = {0.};	

int treat_read_parameters(ParameterTable* pt) {
  int status = 0;
  int n;

  status += param_read_d_array(pt, "screeningSurvival", screeningSurvival, 6, &n);
  if (n != 6) {
    log_warning("screening survival array incomplete (must be 6): %d", n);
    status += 1;
  }

  return status;
}

/*
 * Process a screening for this individual.
 * Returns: pos or neg for screening result.
 * */
bool treat_immigrant_tb_screening(int n)
{
	Individual* indiv = sim_get_individual(n);
	// Just a stub at the moment...
	log_info("Screening event:");
	Time t = events_get_current_time();
	log_info("Individual #: %d\nTime:%f\nAge:%f", n, t, t - indiv->tRec_Birth);

	// Log the time.
	indiv->tRec_Screening = t;

	return false;  // default negative test result.
}
