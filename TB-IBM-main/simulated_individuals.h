#ifndef SIM_INDIV_INCLUDED
#define SIM_INDIV_INCLUDED

/*
This module manages the pool of (instantiated) individuals.
It also keeps track of separate lists for:
- instantiated active individuals grouped by region of birth (rob), 
  ethnicity and sex, and inactive
- instantiated inactive individuals grouped by their final state: dead 
  or emigrated.
*/

#include "model.h"
#include <stdbool.h>

// typedef int GroupID;

int sim_init(int num_individuals, int offset);
int sim_reallocate(int increment);
void sim_free();

Individual* sim_next_individual(int rob, int eth, int sex);
void sim_death_emigrate(Individual* indiv, ModelStatus status);
void sim_id_death_emigrate(int id, ModelStatus status);

int sim_group_index(int rob, int eth, int sex);

Individual* sim_get_individual(int id);
int sim_num_allocated();
int sim_num_instantiated();
int sim_num_active_all();
int sim_num_active(int rob, int eth, int sex);
int sim_num_dead();
int sim_num_emigrated();


/* ***** Iterators **** */

/* Copy list members - used for iterations */
int sim_get_list_active(int rob, int eth, int sex, int* list, int size);
int sim_get_list_non_active(ModelStatus status, int* list, int size);


// All instantiated individuals (active and not active)
typedef struct {
  int current;
} SimIterator;

void sim_iterator_init(SimIterator* it);
bool sim_iterator_end(SimIterator* it);
void sim_iterator_next(SimIterator* it);
Individual* sim_iterator_current(SimIterator* it);

// Group iterators
typedef struct {
  int current;
  int group_id, count;
} SimGroupIterator;

void sim_giterator_active_init(SimGroupIterator* it, int rob, int eth, int sex);
void sim_giterator_inactive_init(SimGroupIterator* it, ModelStatus status);
bool sim_giterator_end(SimGroupIterator* it);
void sim_giterator_next(SimGroupIterator* it);
Individual* sim_giterator_current(SimGroupIterator* it);

/* testing functions */
int sim_check_lists();
int sim_check_active(int rob, int eth, int sex);
int sim_check_non_active(ModelStatus status);

#endif
