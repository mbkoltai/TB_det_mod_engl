
// int param_read_d(ParameterTable* pt, char* pname, double* var) {
int FUNCTION2(param_read, TSHORT)(ParameterTable* pt, char* pname, T* var) {
  char* eptr;
  T v;
  Parameter* p = param_get(pt, pname);
  if (p == NULL) {
    log_error("Parameter not found: %s",pname);
    return PARAM_NOT_FOUND;
  }
  v = (T) JOIN2(strto,TSHORT)(p->value_str, &eptr);
  if (*eptr != '\0') {
    log_error("Could not parse parameter [%s] %s",pname,p->value_str);
    return PARAM_PARSE_ERROR;
  }
  *var = v; 
  return PARAM_OK;
}

// int param_read_d_default(ParameterTable* pt, char* pname, double* var, double d)
int FUNCTION(param_read, TSHORT, default)(ParameterTable* pt, char* pname, T* var, T d) {
  PARAM_STATUS status = FUNCTION2(param_read, TSHORT)(pt, pname, var);
  if (status == PARAM_OK) return PARAM_OK;
  else if (status == PARAM_NOT_FOUND) {
    log_error("... setting parameter value to default");
    *var = d;
    return PARAM_OK;
  }
  return status;
}



/*
 * pt: Parameter table
 * pname: parameter name
 * array: pointer to array
 * dim: array size
 * Returns the number of array elements read.
 */
int FUNCTION(param_read, TSHORT, array)(ParameterTable* pt, char* pname, T* array, int dim, int* nread) {
  char *eptr, *token;
  int i;
  char temp[PARAM_BUFFER_SIZE];
  *nread = 0;
  Parameter* p = param_get(pt, pname);
  if (p == NULL) {
    log_error("Parameter not found: %s", pname);
    return PARAM_NOT_FOUND;
  }
  // n = p->dim;  // parameter real array size
  strcpy(temp, p->value_str);  
  i = 0;
  token = strtok(temp, delim);
  while (token  != NULL && i < dim) {
    array[i] = JOIN2(strto,TSHORT)(token, &eptr);
    if (*eptr != '\0') {
      log_error("Could not parse array parameter [%s] %s",pname,token);
      return PARAM_PARSE_ERROR; 
    }
    token = strtok(NULL, delim);
    i++;
  }
  if (token != NULL && i == dim)
    log_warning("parameter array %s: input bigger than array size", pname);
  *nread = i; // number of elements read
  return PARAM_OK; 
}

