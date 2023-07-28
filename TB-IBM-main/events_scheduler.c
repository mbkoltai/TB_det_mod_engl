#include "events_scheduler.h"

#include "log.h"
#include "schedule.h"

#include <stdlib.h>
#include <string.h>

/* **********************************************************
 * Author: Igor Siveroni
 *  
 * Main idea taken from <https://cbs.umn.edu/modelling/source-code-modules> where a
 * time array indexed by event types is used, with 'pending' used to point to the 
 * earliest i.e. scheduled, event type.
 * See struct Indiv
 * in <https://cbs.umn.edu/sites/cbs.umn.edu/files/public/downloads/common.ch_.txt>
 * Improvement and extensions:
 * Encapsulation of variables and functions dealing with event scheduling.
 * Introduction of lazy scheduling or pending individuals.

EventTimes structure:
 Time*  t;  // Separate event times for individual
 short pending;      // index of pending event

Array t:
Array indexed by event type. An event eventID has been scheduled if its entry in t, t[eventID], is less than t_start.

Values of variable pending:
* 0..num_event_types-1 : Event with earliest time, Event is in queue. 
* -1 : No scheduled events. No event in queue. All times in t[] < start_time
* -2 : The earliest event has not been calculated yet.
* -3 : Uninitialised data structure
**************************************************************** */

typedef struct {
  Time *t;
  short pending;
} EventTimes;


static EventTimes* event_times = NULL;
static Time* t_all;
static Logger* es_logger = NULL;

#define CHECK_INDIV_INIT(n) if (event_times[n].pending == -3) init_individual(n)

static Time t_start; // parameter
static Time t_current;  // state
static int num_indiv = 0;
static short num_etypes = 0;

static int indiv_pending = 0;
static int find_earliest(Time tab[], int max_index, Time in_T0);
static int schedule_soonest(int indivID);
static void init_individual(int indiv_id);

// num_idiv = size of A
void events_allocate(int n_indiv, short n_etypes, int num_bins, int window_size, Time in_t_start) {
  num_indiv = n_indiv;
  num_etypes = n_etypes;
  event_times = (EventTimes*)calloc(num_indiv, sizeof(EventTimes));
  t_all = (Time*)calloc(num_indiv*num_etypes, sizeof(Time));
  for(int i=0; i < num_indiv; i++)
    event_times[i].pending = -3;
  sch_allocate(num_indiv, num_bins, window_size);
  sch_set_start_time(in_t_start);
  t_current = t_start = in_t_start;
  indiv_pending = 0;
}

void events_free() {
  // logger
  if (es_logger != NULL) {
    logger_free(es_logger);
    es_logger = NULL;
  }
  
  sch_free();
  t_start = t_current = 0.0;
  indiv_pending = 0;
  free(t_all);
  t_all = NULL;
  free(event_times);
  event_times = NULL;
  num_indiv = 0;
  num_etypes = 0;
}

// to-do!!
int events_reallocate(int increment) {
  if (increment <= 0) return 0;
  int new_num_indiv = num_indiv + increment;
  sch_reallocate(new_num_indiv);
  // event times
  EventTimes* old_event_times = event_times;
  event_times = (EventTimes*)calloc(new_num_indiv, sizeof(EventTimes));
  memcpy(event_times, old_event_times, num_indiv * sizeof(EventTimes));
  // times array
  Time* old_t_all = t_all;
  t_all = (Time*)calloc(new_num_indiv * num_etypes, sizeof(Time));
  memcpy(t_all, old_t_all, num_indiv * num_etypes * sizeof(Time));
  for(int i=num_indiv; i < new_num_indiv; i++)
    event_times[i].pending = -3;
  num_indiv = new_num_indiv;
  return new_num_indiv;
}

bool events_logger_open(char* filename, LOG_LEVEL level) {
  es_logger = logger_new("Events Scheduler Logger", filename, level);
  return (es_logger == NULL);
}

void events_logger_free() {
  if (es_logger != NULL)
    logger_close(es_logger);
}

//void events_init_individual(int indiv_id) {
//  for(int i = 0; i <= MaxT; i++)
//    event_times[indiv_id].t[i] = t_start-1;
//  event_times[indiv_id].pending = -1;
//}

Time events_get_current_time() {
  return sch_get_current_time(); // must match t_current
}

bool events_is_scheduled(int indiv_id, short event_type) {
  CHECK_INDIV_INIT(indiv_id);
  return (event_times[indiv_id].t[event_type] >= t_start);
}

Time events_get_time(int indiv_id, short event_type) {
  if (!events_is_scheduled(indiv_id,event_type)) {
    log_error("Event (%d,%d) not scheduled",indiv_id, event_type);
    exit(EXIT_FAILURE);
  }
  return event_times[indiv_id].t[event_type];
}

int  events_schedule(int indiv_id, short event_type, Time te) {
  if (es_logger != NULL)
    logger_log_info(es_logger, "Scheduling %d , %d , %f",indiv_id, event_type, te);
  if (indiv_id <= 0 || indiv_id >= num_indiv) {
    log_error("\nInvalid individual id: %d",indiv_id);
    exit(EXIT_FAILURE);
  }
  CHECK_INDIV_INIT(indiv_id);
  if (event_type < 0 || event_type >= num_etypes) {
    log_error("\nInvalid event type: %d",event_type);
    exit(EXIT_FAILURE);
  }
  if (te < t_current) {
    log_error("\nCan't schedule event in the past: (%f<%f)",te,t_current);
    exit(EXIT_FAILURE);
  }
  if (event_times[indiv_id].t[event_type] >= t_start) {
    log_error("\nEvent already scheduled: %d",event_type);
    exit(EXIT_FAILURE);
  }
  event_times[indiv_id].t[event_type] = te;

  if (event_times[indiv_id].pending == -2) {
    // indiv_pending should be = indiv_id
    schedule_soonest(indiv_id);
    //log_info("*** solved pending ***");
    indiv_pending = 0; 
  } else if (event_times[indiv_id].pending == -1) {
    event_times[indiv_id].pending = event_type;
    sch_schedule_event(indiv_id,te);
  } else {  // valid pending event
    if (te < event_times[indiv_id].t[event_times[indiv_id].pending]) {
      sch_cancel_event(indiv_id);
      event_times[indiv_id].pending = event_type;
      sch_schedule_event(indiv_id,te);
    }    
  }
  return 1;
}

int
events_schedule_list(int indiv_id, int num_events, short event_types[], Time tes[]) {
  CHECK_INDIV_INIT(indiv_id);
  double t_min = tes[0];
  int e_min = event_types[0];
  short event_type;
  for(int i=0; i < num_events; i++) {
    event_type = event_types[i];
    //log_info("Scheduling %d , %d , %f",indiv_id, event_type, tes[i]);
    if (event_type < 0 || event_type >= num_etypes) {
      log_error("Invalid event id: %d",event_type);
      exit(EXIT_FAILURE);
    }
  
    if (event_times[indiv_id].t[event_type] >= t_start) {
      log_error("Event already scheduled: %d",event_type);
      exit(EXIT_FAILURE);
    }
    event_times[indiv_id].t[event_type] = tes[i];
    //if (tes[i] < t_min) { e_min = i; t_min = tes[i]; }
    if (tes[i] < t_min) { e_min = event_type; t_min = tes[i]; }
  }
  if (event_times[indiv_id].pending == -2) {
    schedule_soonest(indiv_id); //  or indiv_pending
    indiv_pending = 0;
  } else if (event_times[indiv_id].pending == -1) {
    event_times[indiv_id].pending = e_min;
    sch_schedule_event(indiv_id,t_min);
  } else {  // valid pending event
    if (t_min < event_times[indiv_id].t[event_times[indiv_id].pending]) {
      sch_cancel_event(indiv_id);
      event_times[indiv_id].pending = e_min;
      sch_schedule_event(indiv_id,t_min);
    }
  }
  return num_events;
}

int events_next(ScheduledEvent* e) {
  if (indiv_pending > 0) { // global state of scheduler
    schedule_soonest(indiv_pending);
    indiv_pending = 0;
  }
  int n = sch_next_event();
  t_current = e->event_time = sch_get_current_time();
  e->indiv_id  = n;
  e->event_type = -1;
  if (n > 0) {
    e->event_type = event_times[n].pending;
    event_times[n].t[event_times[n].pending] = t_start-1.0;
    event_times[n].pending = -2;
    indiv_pending = n;
  }
  return n;
}


// returns number of events cancelled
int events_cancel_all(int indiv_id) {
  CHECK_INDIV_INIT(indiv_id);
  int num_events = 0;
  // check if there's a pending event
  if (event_times[indiv_id].pending == -1) return 0;
  // pindiv->pending == -2 - 
  if (event_times[indiv_id].pending >= 0) {
    sch_cancel_event(indiv_id);
  }
  // clear all event times
  for (int i = 0; i < num_etypes; i++) {
    if (event_times[indiv_id].t[i] >= t_start) {
      event_times[indiv_id].t[i] = t_start - 1;
      num_events++;
    }
  }
  event_times[indiv_id].pending = -1;
  return num_events;
}



// returns number of events cancelled (0 or 1)
int events_cancel(int indiv_id, int event_type) {
  CHECK_INDIV_INIT(indiv_id);
  if (event_times[indiv_id].t[event_type] < t_start) {
    //log_error("(events_cancel) Can't cancel unscheduled event (%d,%d)",indiv_id, event_type);
    //exit(EXIT_FAILURE);
    return 0;
  }
  event_times[indiv_id].t[event_type] = t_start - 1;
  if (event_times[indiv_id].pending == event_type) {
    sch_cancel_event(indiv_id);
    schedule_soonest(indiv_id);
  }
  return 1;

}

int events_cancel_list(int indiv_id, int num_events, short event_types[]) {
  bool cancel_pending = false;
  short e;
  int num_cancelled = 0;
  CHECK_INDIV_INIT(indiv_id);
  for(int i=0; i < num_events; i++) {
    e = event_types[i];
    if (event_times[indiv_id].pending == e) cancel_pending = true;
    if (event_times[indiv_id].t[e] >= t_start) num_cancelled++;
    event_times[indiv_id].t[e] = t_start - 1;
  }
  if (cancel_pending) {
    sch_cancel_event(indiv_id);
    schedule_soonest(indiv_id);
  }
  return num_cancelled;
}


int events_memory_allocation() {
  int mem_scheduler = sch_memory_allocation();
  // add event_times memory
  return mem_scheduler;
}

void events_print_individual(int indiv_id) {
  printf("** *Indiv id: %d pending %d\n",indiv_id,event_times[indiv_id].pending);
  for(int i=0; i < num_etypes; i++) printf(" %f",event_times[indiv_id].t[i]);
  printf("\n***\n");
}

/* **** static functions ***** */


static void init_individual(int indiv_id) {
  event_times[indiv_id].t = t_all + indiv_id*num_etypes;
  for(int i = 0; i < num_etypes; i++)
    event_times[indiv_id].t[i] = t_start-1;
  event_times[indiv_id].pending = -1;
}

/*
 * pre-condition: indiv_id 
 * 
 */
static int schedule_soonest(int indiv_id) {
  int event_type = find_earliest(event_times[indiv_id].t, num_etypes-1, t_start);
  event_times[indiv_id].pending = event_type;
  if (event_type >= 0)
    sch_schedule_event(indiv_id, event_times[indiv_id].t[event_type]);
  return event_type;
}


/*
  NOTE: changed float to Time because of some errors due to type 
  conversions.
 */
static int find_earliest(Time tab[], int max_index, Time in_T0) {
  int i, m=-1;
  Time v, min_v = 100000000;
  for(i=0; i <= max_index; i++) {
      v = tab[i];
      if(v < min_v && v >= in_T0) {
	  min_v = v;
	  m = i;
	}
  }
  // returns -1 if no value in array is greater than in_T0
  return m;
}


