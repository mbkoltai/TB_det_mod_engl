#ifndef ARRAY_INCLUDED
#define ARRAY_INCLUDED


#ifdef T
#undef T
#endif

#ifdef TSHORT
#undef TSHORT
#endif

#define T int
#define TSHORT i
#include "array_T.h"
#undef TSHORT
#undef T

#define T double
#define TSHORT d
#include "array_T.h"
#undef TSHORT
#undef T

#define T float
#define TSHORT f
#include "array_T.h"
#undef TSHORT
#undef T


#endif
