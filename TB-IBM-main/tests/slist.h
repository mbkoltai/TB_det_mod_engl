#ifndef SLIST_INCLUDED
#define SLIST_INCLUDED

/*
  Linked list with of (e,t) pairs stored in ascending order of t.
 */

//there's a define trick to hide these structures
typedef struct cell {
  int event;  // key
  double time; // stored in order (ascending) by time
  struct cell* next;
} cell;

// This implementation uses an extra structure as 'front'
typedef struct slist {
  cell* head;
  int count;
} * slist;


slist slist_new();
int slist_count(slist l);
int slist_member(slist l, int e);
int slist_add(slist l, int e, double t);
int slist_remove(slist l, int e, double* t);
void slist_print(slist l);
void slist_clear(slist);
void slist_free(slist*);




#endif
