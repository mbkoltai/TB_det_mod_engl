#ifndef SCHEDULE_INCLUDED
#define SCHEDULE_INCLUDED

#include "base.h"



int sch_allocate(int num_events, int num_bins, int window_size);
int sch_reallocate(int new_num_events);
int sch_free();
int sch_init();
int sch_set_start_time(Time t0);
int sch_schedule_event(int n, Time te);
Time sch_get_event_time(int n);
Time sch_get_current_time();
int sch_cancel_event(int n);
int sch_next_event();
int sch_profile(char *label);

int sch_memory_allocation();

#endif
