/*
Author: Igor Siveroni
Needs macro definition for T and TSHORT e.g. double and d
 */

/*
Important: 
Do not add header guards because this file must be able to be included several times.
 */

#include "templates.h"

/*
 * pt: Parameter table
 * pname: parameter name
 * array: pointer to array
 * dim: array size
 */

int FUNCTION2(param_read, TSHORT)(ParameterTable* pt, char* pname, T* var);
int FUNCTION(param_read, TSHORT, default)(ParameterTable* pt, char* pname, T* var, T d);

/*
 * Sets nread to the number of array elements read.
 */
int FUNCTION(param_read, TSHORT, array)(ParameterTable* pt, char* pname, T* array, int dim, int* nread);
