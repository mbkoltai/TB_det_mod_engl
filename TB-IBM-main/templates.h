/*
Author: Igor Siveroni
Header file used for the implementation of templated data structures.

Idea taken from stackoverflow "Simulation of templates in C" and Arnold Uthar's blog
with entry "Templates in C.

Adapted to create templates of data structures (METHOD macro).
*/

#ifndef TEMPLATES_INCLUDED
#define TEMPLATES_INCLUDED

#define CAT(X,Y) X##_##Y
#define DATATYPE(X,Y) CAT(X,Y)

#define CAT3(X,Y,Z) X##_##Y##_##Z
#define FUNCTION(X,Y,Z) CAT3(X,Y,Z)

#define CAT2(X,Y) X##_##Y
#define FUNCTION2(X,Y) CAT2(X,Y)

#define CONCAT2(X,Y) X##Y
#define JOIN2(X,Y) CONCAT2(X,Y)


#endif
