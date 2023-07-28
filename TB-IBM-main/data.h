#ifndef DATA_INCLUDED
#define DATA_INCLUDED

#include "array.h"

#ifdef T
#undef T
#endif

#ifdef TSHORT
#undef TSHORT
#endif

#define T int
#define TSHORT i
#include "data_T.h"
#undef TSHORT
#undef T

#define T double
#define TSHORT d
#include "data_T.h"
#undef TSHORT
#undef T

#define T float
#define TSHORT f
#include "data_T.h"
#undef TSHORT
#undef T




//Array_d* data_d_read(char* fname, int dim[ARRAY_MAXDIM], int n);

//Array_f* data_d_read(char* fname, int dim[ARRAY_MAXDIM], int n);


#endif
