#ifndef BASE_INCLUDED
#define BASE_INCLUDED


/*
Legacy:
Time is encoded in 8-byte double-precision floating point values ('dec'), which
is simple but a little extravagant. At the cost of a clarity time could be
encoded in 4-byte unsigned integers instead, with a single floating point number
defining the base year and time.
*/
typedef double Time;

/* Global stuff */
//Initialize time
#define T0 2011          //Start time of model, years.
#define T1 2060          //End time of model, years.
// Running time of model, calendar years, used for data input
#define T_EARLIEST 1911  // Earliest birth cohort time. JET.
#define RT (T1 - T0 + 1) 

#define MAX_FILENAME_SIZE 80

#define MByteSize 1048576.0

#endif
