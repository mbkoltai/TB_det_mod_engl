
#include "model.h"

#include "parameters.h"

#include "rng.h"

#include "log.h"

#include <time.h>


// local declarations
static void set_seed(SimulationParameters* sparam);

/*
  running with:
  > ./run_ibm input/parameters02.txt
 */

int main(int argc, char *argv[])
{
  
  int status;
//  Time t_current;
  char log_fn[MAX_FILENAME_SIZE];
  SimulationParameters* sparam;

  if (argc != 2) {
    printf("Error - command-line arguments format must be:\n");
    printf("    <exe> <parameter-filename>\n");
    exit(EXIT_FAILURE);
  }

  ParameterTable* pt = param_read_file(argv[1], false);
  if (pt == NULL) {
    printf("Couldn't open parameter file ... quitting\n");
    exit(EXIT_FAILURE);
  }
  
  //  set up the screen logger asap
  status = param_read_s(pt, "screen-logger-filename", log_fn);
  if (status) {
    printf("Screen-log filename not provided ... quitting\n");
    exit(EXIT_FAILURE);
  }
  
  if(log_open(log_fn, LOG_INFO)) {
    log_warning("Couldn't open log file: %s ... quitting",log_fn);
    // log_warning("Logging will go to stderr");
    exit(EXIT_FAILURE);
  } else {
    log_info("Logging to %s",log_fn);
  }

  // DEBUGDEBUGDEBUGDEBUGDEBUGDEBUG
  Logger *loggerDebug = logger_new("Test1","output/Debug_data.txt",LOG_INFO);
  logger_log_info(loggerDebug,"Hello from the debug logger...");
  //screen_log_write_header(argc, argv);

  status = model_read_parameters(pt);
  if (status != 0) {
    log_info("Error while reading parameters from %s", argv[1]);
    exit(EXIT_FAILURE);
  }

  // done with the parameter table
  param_free(pt);
  pt = NULL;

  sparam = model_get_sim_parameters();
  set_seed(sparam);

  
  log_info("\nQueue memory allocation = %f MB\n", model_memory_allocation()/MByteSize);  // DEBUG.	
  
  
  model_read_data(sparam->input_dir);
  
  model_initialise();

  model_run();

  model_finalise();
  
  log_info("Exiting code.");
  log_close();
  
  printf("Finished.\n");


  return 0;
}

static void set_seed(SimulationParameters* sparam) {
  int seed;

  seed = sparam->seed;
  
  rng_init();
  if (seed < 0) {  // random seed
    unsigned long startsec; //Starting clock time, seconds of Unix.
    unsigned long rand0; //Starting random number seed.
    startsec = time(NULL); //Retrieve the wall-clock time.
    rand0 = rng_random_seed(startsec);
    rng_set_seed(rand0);
  } else {  // user defined seed
    rng_set_seed(seed);
  }
}

