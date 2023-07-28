#include "array.h"

#define T int
#define TSHORT i
#include "array_T.c"
#undef TSHORT
#undef T

#define T double
#define TSHORT d
#include "array_T.c"
#undef TSHORT
#undef T

#define T float
#define TSHORT f
#include "array_T.c"
#undef TSHORT
#undef T

