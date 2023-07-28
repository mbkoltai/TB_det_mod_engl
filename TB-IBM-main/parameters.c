
#include "parameters.h"
#include "log.h"

#include <stdlib.h>
#include <stdbool.h>
#include <string.h>

// local datatype
typedef enum { PARAM_OK=0, PARAM_NOT_FOUND=1, PARAM_PARSE_ERROR=2 } PARAM_STATUS;


#define PARAM_BUFFER_SIZE 512
#define PARAM_SIZE 50
#define PARAM_INCREASE 20

static char delim[] = "\t\n ";

static int extend_param_table(ParameterTable* pt);
static int get_param_index(ParameterTable* pt, char* pname);
static void free_parameter(Parameter* p);

static int strtoi(const char *str, char **endptr);

ParameterTable* param_read_file(char* fname, bool verbose) {
  char fbuffer[PARAM_BUFFER_SIZE], temp[PARAM_BUFFER_SIZE];
  ParameterTable* ptable = NULL;
  FILE* fp = fopen(fname, "r");
  char c, *token, *name, *v;
  int k, i, dim;
  
  if (!fp) {
    log_error("Couldn't open parameter file: %s",fname);
    return NULL;
  }
  ptable = (ParameterTable*)malloc(sizeof(ParameterTable));
  ptable->parameters = (Parameter**)calloc(PARAM_SIZE, sizeof(Parameter*));
  for(int i=0; i < PARAM_SIZE; i++)
    ptable->parameters[i] = NULL;

  ptable->num_parameters = i = 0;
  ptable->table_size = PARAM_SIZE;
  
  while(fgets(fbuffer, PARAM_BUFFER_SIZE, fp) != NULL) {
    c = fbuffer[0];
    if (c == '#' || c == '%') continue;
    token = strtok(fbuffer, delim);    
    if (token == NULL) continue;  // empty line
    if (!((c>='a' && c<='z') || (c>='A' && c<='Z'))) {
      log_error("Invalid parameter file line: %s",fbuffer);
      param_free(ptable);
      return NULL;
    }
    if (get_param_index(ptable, token) >= 0) {
      log_error("Repeated parameter name: %s", token);
      param_free(ptable);
      return NULL;
    }
    // name = strdup(token);
    name = (char*)malloc(strlen(token)+1);
    strcpy(name,token);

    token = strtok(NULL, delim);
    dim = k = 0;
    while (token != NULL) {
      dim++;
      for(size_t j=0; j < strlen(token); j++, k++)
	temp[k] = token[j];
      temp[k] = ' '; k++;
      // temp[k++] = ' ';
      token = strtok(NULL, delim);
    }
    temp[k-1] = '\0';
    v = (char*)malloc(strlen(temp)+1);
    strcpy(v,temp);
    // v = strdup(temp);
    
    if (i == ptable->table_size) {
      if (extend_param_table(ptable)){
    	log_error("Couldn't extend parameter table");
    	param_free(ptable);
    	return NULL;
      }
    }
    Parameter* p = (Parameter*)malloc(sizeof(Parameter));
    p->name = name;
    p->value_str = v;   
    p->dim = dim;
    ptable->parameters[i] = p;
    ptable->num_parameters = ++i;
  }
  fclose(fp);

  if (verbose) {
    param_print(ptable);
  }

  
  return ptable;
}

Parameter* param_get(ParameterTable* pt, char* pname) {
  int i = get_param_index(pt,pname);
  if (i < 0) return NULL;
  Parameter* p = pt->parameters[i];
  //pt->parameters[i] = pt->parameters[pt->num_parameters - 1];
  //pt->num_parameters--;
  // free it!
  return p;
}

void param_print(ParameterTable* pt) {
  log_info("Parameters:");
  for(int i = 0; i < pt->num_parameters; i++) {
    Parameter* p = pt->parameters[i];
    log_info("  %s = [%d] %s", p->name, p->dim, p->value_str); 
  }
  log_info("---- end parameters -----");
}


void param_free(ParameterTable* pt) {
  for(int i=0; i < pt->num_parameters; i++) {
    free_parameter(pt->parameters[i]);
  }
  free(pt->parameters);
  free(pt);
  return;
}


int param_size_s(ParameterTable* pt, char* pname) {
  Parameter* p = param_get(pt, pname);
  if (p == NULL) {
    log_error("Parameter not found: %s",pname);
    return 0;
  }
  return strlen(p->value_str)+1;
}


int param_read_s(ParameterTable* pt, char* pname, char* var) {
  Parameter* p = param_get(pt, pname);
  if (p == NULL) {
    log_error("Parameter not found: %s",pname);
    return PARAM_NOT_FOUND;
  }
  // v = strdup(p->value_str);
  // v = (char*)malloc(strlen(p->value_str)+1);
  strcpy(var, p->value_str);
  return PARAM_OK;
}

/*
 * Returs the number of tokens following the parameter name i.e. the array size
 * e.g. the parameter line
 * x 34 56 21 4
 * parsed from the parameter file has size 4.
 */
int param_size_array(ParameterTable* pt, char* pname) {
  Parameter* p = param_get(pt, pname);
  if (p == NULL) {
    log_error("Parameter not found: %s", pname);
    return PARAM_NOT_FOUND;
  }
  return p->dim;
}


// Template functions

#ifdef T
#undef T
#endif

#ifdef TSHORT
#undef TSHORT
#endif

#define T int
#define TSHORT i
#include "parameters_T.c"
#undef TSHORT
#undef T

#define T double
#define TSHORT d
#include "parameters_T.c"
#undef TSHORT
#undef T

#define T float
#define TSHORT f
#include "parameters_T.c"
#undef TSHORT
#undef T


/* ********** Static functions ********** */

static int extend_param_table(ParameterTable* pt) {
  log_info("Extending parameter table");
  int n = pt->table_size + PARAM_INCREASE;
  Parameter** old_params = pt->parameters;
  pt->parameters = (Parameter**)calloc(n,sizeof(Parameter**));
  memcpy(pt->parameters, old_params, sizeof(Parameter*) * pt->table_size);
  pt->table_size = n;
  return 0;
}

static int get_param_index(ParameterTable* pt, char* pname) {
  for(int i = 0; i < pt->num_parameters; i++)
    if (strcmp(pt->parameters[i]->name,pname) == 0) return i;
  return -1;
}

static void free_parameter(Parameter* p) {
  free(p->name);
  free(p->value_str);
  free(p);
}

static int strtoi(const char *str, char **endptr) {
  return strtol(str, endptr, 10);
}
