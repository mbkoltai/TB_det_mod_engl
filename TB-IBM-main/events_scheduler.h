#ifndef ES_INCLUDED
#define ES_INCLUDED

/*
 * Author: Igor Siveroni
 * 
 * Common interface for event scheduling.
 * Each event is defined by (indiv_id, event_type) where
 * indiv_id = 1,...,num_indiv-1 and event_type = 0,...,num_etypes-1
 * 
 */


#include "base.h"
#include "log.h"

#include <stdbool.h>

/* scheduled event information */
typedef struct {
  Time event_time;
  int indiv_id;
  short event_type;
} ScheduledEvent;


void events_allocate(int num_indiv, short num_etypes, int num_bins, int window_size, Time t_start);
void events_free();
int events_reallocate(int increment);

bool events_logger_open(char* filename, LOG_LEVEL level);
void events_logger_free();

//void events_init_individual(int indiv_id);

Time events_get_current_time();

int events_schedule(int indiv_id, short event_type, Time te);
bool events_is_scheduled(int indiv_id, short event_type);
Time events_get_time(int indiv_id, short event_type);


// to-test
int events_schedule_list(int indiv_id, int num_events, short event_types[], Time tes[]);
int events_next(ScheduledEvent* e);

// returns number of cancelled events

int events_cancel(int indiv_id, int event_type);
// to-test
int events_cancel_list(int indiv_id, int num_events, short event_types[]);
int events_cancel_all(int indiv_id);

// currently used for debugging
int events_memory_allocation();
void events_print_individual(int indiv_id);

		 
#endif
