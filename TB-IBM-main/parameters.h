#ifndef PARAM_INCLUDED
#define PARAM_INCLUDED

#include <stdbool.h>

/* 
 * A basic mapping between parameter names and (string) values 
*/
typedef struct {
  char* name;
  char* value_str;
  int dim;
} Parameter;

typedef struct {
  unsigned short table_size;
  unsigned short num_parameters;
  Parameter** parameters;
} ParameterTable;



ParameterTable* param_read_file(char* fname, bool verbose);
Parameter* param_get(ParameterTable* pt, char* pname);
void param_print(ParameterTable* pt);
void param_free(ParameterTable* pt);

/*
int param_read_d(ParameterTable* pt, char* pname, double* var); 
int param_read_d_default(ParameterTable* pt, char* pname, double* var, double d);

int param_read_i(ParameterTable* pt, char* pname, int* var); 
int param_read_i_default(ParameterTable* pt, char* pname, int* var, int d);
*/

// int param_read_s(ParameterTable* pt, char* pname, char** var);
int param_size_s(ParameterTable* pt, char* pname);
int param_read_s(ParameterTable* pt, char* pname, char* var); 

int param_size_array(ParameterTable* pt, char* pname);

/* Templated functions 
   For T \in { int, float, double }
   define,
   int param_read_d_array(ParameterTable* pt, char* pname, T* array, int dim);
*/

#ifdef T
#undef T
#endif

#ifdef TSHORT
#undef TSHORT
#endif

#define T int
#define TSHORT i
#include "parameters_T.h"
#undef TSHORT
#undef T

#define T double
#define TSHORT d
#include "parameters_T.h"
#undef TSHORT
#undef T

#define T float
#define TSHORT f
#include "parameters_T.h"
#undef TSHORT
#undef T



#endif
