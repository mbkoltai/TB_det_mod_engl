/*
Author: Igor Siveroni / James Truscott
Needs macro definition for T and TSHORT e.g. double and d
 */

/*
Important: 
Do not add header guards because this file must be able to be included several times.
Do not include files that redefine or unset the values of T or TSHORT
If this happens, use different macro names
 */

#include "templates.h"




//Array_d* data_d_read(char* fname, int dim[ARRAY_MAXDIM], int n);
// allocates dynamical array -  avoid
DATATYPE(Array,TSHORT) * FUNCTION(data,TSHORT,read)(char* fname, int *dim, int n);

int FUNCTION(data,TSHORT,read_to_array)(char* fname, T *data, int *dim, int n);

