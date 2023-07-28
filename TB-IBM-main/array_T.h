/*
Author: Igor Siveroni
Needs macro definition for T and TSHORT e.g. double and d
 */

/*
Important: 
Do not add header guards because this file must be able to be included several times.
 */

#include "templates.h"


#define ARRAY_MAXDIM 5

typedef struct {
  T* data;
  int dim[ARRAY_MAXDIM];
  int dimension;
  void* d[ARRAY_MAXDIM];
  void* array;
} DATATYPE(Array,TSHORT) ;

// Array_d *array_d_new(int *dim, int n)
DATATYPE(Array,TSHORT) * FUNCTION(array,TSHORT,new)(int *dim, int n);

// array_d_free(Array_d *a)
void FUNCTION(array,TSHORT,free)(DATATYPE(Array,TSHORT) *a);


