#include "data.h"

#include "array.h"
#include "log.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Taken from <fileio> by JET
 */

#define MAXDIM 8 	// Max number of dimensions in a data array.
#define DATALINEBUFFER 256	// length of buffer for line in data file.

static int strtoi(const char *str, char **endptr);

// Type dependant functions

#ifdef T
#undef T
#endif

#ifdef TSHORT
#undef TSHORT
#endif

#define T int
#define TSHORT i
#include "data_T.c"
#undef TSHORT
#undef T

#define T double
#define TSHORT d
#include "data_T.c"
#undef TSHORT
#undef T

#define T float
#define TSHORT f
#include "data_T.c"
#undef TSHORT
#undef T

static int strtoi(const char *str, char **endptr) {
  return strtol(str, endptr, 10);
}
