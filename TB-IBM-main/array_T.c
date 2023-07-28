// #include "array.h"

#include "log.h"

#include <stdlib.h>
#include <stdbool.h>



//static size_t type_sizes[] = {
//  sizeof(T*****), sizeof(T****), sizeof(T***),
//  sizeof(T**), sizeof(T*)
//};  // dimension must match ARRAY_MAX_DIMENSION 5


DATATYPE(Array,TSHORT) * FUNCTION(array,TSHORT,new)(int* dim, int n) {
  DATATYPE(Array,TSHORT) *a = NULL;
  int dim_all[ARRAY_MAXDIM];
  int dim_products[ARRAY_MAXDIM];
  int matrix_dimension[ARRAY_MAXDIM];
  size_t matrix_sizes[ARRAY_MAXDIM];
  size_t m_size;
  int i, j;
  void* array;
  T *d1, **d2, ***d3, ****d4, *****d5;
  T *p1, **p2, ***p3, ****p4;
  // size_t total_size;
  // check for non-zero dimensions?
  for (int i= 0; i < n; i++) {
    if (dim[i] <= 0) {
      log_error("Dimension array has non-positve value: %d", dim[i]);
      return NULL;
    }
    //log_info("dimension %d = %d", i, dim[i]);
  }
  if (n > ARRAY_MAXDIM) {
    log_error("Invalid array dimension: %d, max dimesion is %d", n, ARRAY_MAXDIM);
    return NULL;
  }
  for(i= 0; i < ARRAY_MAXDIM; i++) {
    dim_all[i] = 0; dim_products[i] = 1;  matrix_dimension[i] = 0; matrix_sizes[i] = 0;
  }  
  for(i = ARRAY_MAXDIM - n, j=0; i < ARRAY_MAXDIM; i++,j++) {
    dim_all[i] = dim[j];
  }
  i = ARRAY_MAXDIM - n;
  dim_products[i] =  dim_all[i];
  matrix_dimension[i] = dim_products[i];
  // total_size = matrix_sizes[i];
  for(i = i+1; i < ARRAY_MAXDIM; i++) {
    dim_products[i] =  dim_products[i-1]*dim_all[i];
    matrix_dimension[i] = dim_products[i];
  }
  
  // data
  i = 4;  // ARRAY_MAX_DIMENSION-1;
  m_size = sizeof(T)*matrix_dimension[i];
  // total_size += m_size;
  d1 = (m_size>0) ? (T*)malloc(m_size) : NULL;

  i = 3;
  m_size = sizeof(T*)*matrix_dimension[i];
  // total_size += m_size;
  d2  = (m_size>0) ? (T**)malloc(m_size) : NULL;
  p1 = d1;
  for(j = 0; j < matrix_dimension[i]; j++) {
    d2[j] = p1;
    p1 += dim_all[i+1];
  }


  i = 2;
  m_size = sizeof(T**)*matrix_dimension[i];
  // total_size += m_size;
  d3  = (m_size>0) ? (T***)malloc(m_size) : NULL;
  p2 = d2;
  for(j = 0; j < matrix_dimension[i]; j++) {
    d3[j] = p2;
    p2 += dim_all[i+1];
  }


  i = 1;
  m_size = sizeof(T***)*matrix_dimension[i];
  // total_size += m_size;
  d4  = (m_size>0) ? (T****)malloc(m_size) : NULL;
  p3 = d3;
  for(j = 0; j < matrix_dimension[i]; j++) {
    d4[j] = p3;
    p3 += dim_all[i+1];
  }

  i = 0;
  m_size = sizeof(T****)*matrix_dimension[i];
  // total_size += m_size;
  d5  = (m_size>0) ? (T*****)malloc(m_size) : NULL;
  p4 = d4;
  for(j = 0; j < matrix_dimension[i]; j++) {
    d5[j] = p4;
    p4 += dim_all[i+1];
  }

  switch(n) {
  case 1:
    array = (void*)d1; break;
  case 2:
    array = (void*)d2; break;
  case 3:
    array = (void*)d3; break;
  case 4:
    array = (void*)d4; break;
  case 5:
    array = (void*)d5; break;
  default:
    log_error("Dynamic array dimension [%d] not implemented",n);
    exit(EXIT_FAILURE);
  }

  a = (DATATYPE(Array,TSHORT)*)malloc(sizeof(DATATYPE(Array,TSHORT)));
  a->data = d1;
  a->dimension = n;
  for(i = 0; i < n; i++) a->dim[i] = dim[i];
  for(i = n; i < ARRAY_MAXDIM; i++) a->dim[i] = 0;
  a->array = array;
  // only to make 'free' easier
  a->d[0] = (void*)d5; a->d[1] = (void*)d4; a->d[2] = (void*)d3;
  a->d[3] = (void*)d2; a->d[4] = (void*)d1;
  return a;

}




void FUNCTION(array,TSHORT,free)(DATATYPE(Array,TSHORT) *a) {
  log_info("**** Freeing Array");
  for(int i = 0; i < ARRAY_MAXDIM; i++)
    free(a->d[i]);
  /*
  T **p2=NULL, ***p3=NULL, ****p4=NULL,*****p5=NULL;
  switch(a->dimension) {
  case 3:
    p3 = (T***)a->array;
    p2 = p3[0];
    break;
  case 4:
    p4 = (T****)a->array;
    p3 = p4[0];
    p2 = p3[0];
    break;
  case 5:
    p5 = (T*****)a->array;
    p4 = p5[0];
    p3 = p4[0];
    p2 = p3[0];
    break;
  }
  */
  //free(a->data);
  //free(p2); free(p3); free(p4); free(p5);
  free(a);
  return;
}
