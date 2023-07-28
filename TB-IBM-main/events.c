#include "events.h"

// check const char*
char* etype_names[ETYPE_INDIV_TOTAL] = {
  "TRANSMISSION", "RECOVER", "DEATH", "EMIGRATE", "ACTIVE-TB", "IMM_TB_SCREENING"
};

char* etype_clock_names[ETYPE_CLOCK_TOTAL] = {
  "POP-EVOLUTION", "REPORT" 
};

char* events_name(int n, int event_id) {
  char* s = "XXX";
  if (n == INDIV_CLOCK) {
    if (event_id < ETYPE_CLOCK_TOTAL) s = etype_clock_names[event_id];
  } else {
    if (event_id < ETYPE_INDIV_TOTAL) s = etype_names[event_id];
  }
  return s;
}
