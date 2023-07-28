#include "simulated_individuals.h"

#include <stdlib.h>
#include <string.h>
#include "log.h"

#define GROUPS_SIZE (nG*nE*2 + 2)
#define GROUP_INDEX(rob,eth,sex) (sex + 2*eth + 2*nE*rob)
#define DE_INDEX(status) (nG*nE*2 + ((status == MS_DEAD) ? 0 : 1))


#define LAST_MEMBER -1 

static int first_indiv; 
static int next_indiv; 

static Individual* A = NULL;
static int allocated_size;  // size of A
//static int allocated_increment;
static int num_active = 0;

typedef struct dl_list { // double linked list
  int next;
  int previous;
} dl_node;
 
/* lists of population groups in A array */
static dl_node* member_list;        // next

static int member_first[GROUPS_SIZE] = {0};
static int member_last[GROUPS_SIZE] = {0};
static int member_counter[GROUPS_SIZE] = {0};

/*
  We could use single arrays of sizes nG*nE*2 + 2 for first and last elements
  and use the groupID enconding /  transformation 
  groupID (rob,eth,sex)  =  sex + 2*eth + 2*nE*rob;
 */

/* static/internal functions declarations */
static Individual* get_next_individual();
static void list_add_member(int id, int group_id);
static void list_remove_member(int id, int group_id);
static int list_get_members(int group_id, int* list, int size);
static void sim_giterator_init(SimGroupIterator* it, int group);
// Checks
static int check_list(int group_id);

/* end static functions */

/* 
  note: num_individuals include the number of pseudo individuals and 
  the special 0 element 
*/
int sim_init(int num_individuals, int offset) {
  allocated_size = num_individuals;
  //allocated_increment = increment;
  first_indiv = next_indiv = offset;
  A = (Individual *) malloc(num_individuals * sizeof(Individual));
  // lists
  member_list = (dl_node*) calloc(num_individuals, sizeof(dl_node));
  //member_back_list = (int*) calloc(num_individuals, sizeof(int));
  num_active = 0;
  return allocated_size;
}

int sim_reallocate(int increment) {
  if (increment <= 0) return 0; 
  Individual* old_A = A;
  dl_node* old_member_list = member_list;
  //int* old_member_back_list = member_back_list;
  int new_size = allocated_size + increment;

  A = (Individual*)realloc(old_A, new_size * sizeof(Individual));
  member_list = (dl_node*)realloc(old_member_list, new_size * sizeof(dl_node));
  //member_back_list = (int*)realloc(old_member_back_list, new_size * sizeof(int));

  // JET: the new dl_nodes need to contain zeros on creation.
  int i;
  for(i=allocated_size;i < new_size; i++)
	  member_list[i].next = member_list[i].previous = 0;

  if (A==NULL || member_list==NULL) {
    log_error("Couldn't reallocate memory for individuals");
    exit(EXIT_FAILURE);
  }

  allocated_size = new_size;
  
  return allocated_size;
}

void sim_free() {
  memset(member_first, 0, GROUPS_SIZE*sizeof(int));
  memset(member_last, 0, GROUPS_SIZE*sizeof(int));
  memset(member_counter, 0, GROUPS_SIZE*sizeof(int));
  free(member_list);
  member_list = NULL;
  free(A);
  A = NULL;
  num_active = 0;
  return;
}

/*
  Instantiates next individual belonging to a given (rob,eth,sex) group
 */
Individual* sim_next_individual(int rob, int eth, int sex) {
  int group_id = GROUP_INDEX(rob,eth,sex);
  Individual* indiv = get_next_individual();
  if (indiv == NULL) return indiv;
  // some kind of extra initialisation?
  indiv->rob = rob;
  indiv->sex =  sex;
  indiv->ethnicity = eth;
  indiv->modelStatus = MS_ACTIVE;
  list_add_member(indiv->uniqID, group_id);
  num_active++;
  return indiv;
}


void sim_death_emigrate(Individual* indiv, ModelStatus status) {
  if (status != MS_DEAD && status != MS_EMIGRATED) {
    log_error("Invalid model status %d",status);
    exit(EXIT_FAILURE);
  }
  int group_id = GROUP_INDEX(indiv->rob,indiv->ethnicity,indiv->sex);
  int de_id = DE_INDEX(status);
  list_remove_member(indiv->uniqID, group_id);
  num_active--;
  indiv->modelStatus = status;
  list_add_member(indiv->uniqID, de_id);
}

void sim_id_death_emigrate(int id, ModelStatus status) {
  sim_death_emigrate(sim_get_individual(id), status);
}


int sim_group_index(int rob, int eth, int sex) {
  return GROUP_INDEX(rob,eth,sex);
}


int sim_num_allocated() {
  return allocated_size;
}

int sim_num_instantiated() {
  return next_indiv;
}

int sim_num_active_all() {
  return num_active;
}

int sim_num_active(int rob, int eth, int sex) {
  int idx = GROUP_INDEX(rob,eth,sex);
  return member_counter[idx];
}

int sim_num_dead() {
  int idx = DE_INDEX(MS_DEAD);
  return member_counter[idx];
}

int sim_num_emigrated() {
  int idx = DE_INDEX(MS_EMIGRATED);
  return member_counter[idx];
}




Individual* sim_get_individual(int id) {
  if (id > 0 && id < next_indiv)
    return &A[id];
  else
    return NULL;
}


static Individual* get_next_individual() {
  if (next_indiv >= allocated_size) {
    return NULL;
  }
  Individual* indiv = &A[next_indiv];
  indiv->uniqID =  next_indiv;
  next_indiv++;
  return indiv;
}

/* 
   condition: Individual must be allocated already 
*/
static void list_add_member(int id, int group_id) {
  // next,previous must be zero
  if (member_list[id].next != 0) {
    log_error("Trying to add individual already in member list %d",id);
    exit(EXIT_FAILURE);
  }
//  Individual* indiv = sim_get_individual(id);
  if (member_first[group_id] == 0) {  // empty list
    member_first[group_id] = id;
    member_last[group_id] = id;
    member_list[id].next = member_list[id].previous = -1;
  } else {
    int last = member_last[group_id];
    // member_list[idx] should be 0
    member_list[last].next = id;
    member_last[group_id] = id;
    member_list[id].previous = last;
    member_list[id].next = -1;
  }
  member_counter[group_id]++;
  return;
}

void list_remove_member(int id, int group_id) {
  if (member_list[id].next == 0) {
    log_error("Trying to remove individual NOT in any member list %d",id);
    exit(EXIT_FAILURE);
  }
//  Individual* indiv = sim_get_individual(id);
  int next, previous;
  if (member_first[group_id] == 0) {
    log_error("Can't remove individual -  group list empty");
    exit(EXIT_FAILURE);
  }
  // one member list
  if (member_first[group_id] == member_last[group_id]) {
    if (member_first[group_id] != id) {
      log_error("Can't remove individual - not in group list");
      exit(EXIT_FAILURE);
    }
    member_first[group_id] = member_last[group_id] = 0;
  } else {
    next = member_list[id].next;
    previous = member_list[id].previous;
    if (previous == -1) { // first element
      member_first[group_id] = next;
      member_list[next].previous = previous; // -1
    } else if (next == -1) { // last element
      member_last[group_id] = previous;
      member_list[previous].next = next; // -1
    } else { // general case
      member_list[previous].next = next;
      member_list[next].previous = previous;
    }
  }
  member_list[id].next = member_list[id].previous = 0;
  member_counter[group_id]--;
}


/*
************* Iterators *************
*/

int sim_get_list_active(int rob, int eth, int sex, int* list, int size) {
  int idx = GROUP_INDEX(rob,eth,sex);
  return list_get_members(idx, list, size);
}

int sim_get_list_non_active(ModelStatus status, int* list, int size) {
  if (status != MS_DEAD && status != MS_EMIGRATED) {
    log_warning("sim_get_list_de: status (%d) not DEAD/EMIGRATED",status);
  }
  int idx = DE_INDEX(status);
  return list_get_members(idx, list, size);
}




void sim_iterator_init(SimIterator* it) {
  it->current = first_indiv;
}

bool sim_iterator_end(SimIterator* it) {
  return (it->current >= next_indiv);
}

void sim_iterator_next(SimIterator* it) {
  it->current++;
}

Individual* sim_iterator_current(SimIterator* it) {
  return &A[it->current];
}

//  Group iterators - not tested
void sim_giterator_active_init(SimGroupIterator* it, int rob, int eth, int sex){
  int group_id = GROUP_INDEX(rob, eth, sex);
  sim_giterator_init(it, group_id);
}

void sim_giterator_inactive_init(SimGroupIterator* it, ModelStatus status) {
   if (status != MS_DEAD && status != MS_EMIGRATED) {
    log_warning("sim_get_list_de: status (%d) not DEAD/EMIGRATED",status);
  }
  int idx = DE_INDEX(status);
  sim_giterator_init(it, idx);
}

bool sim_giterator_end(SimGroupIterator* it) {
  return (it->count >= member_counter[it->group_id]);
}
void sim_giterator_next(SimGroupIterator* it) {
  it->current = member_list[it->current].next;
  it->count++;
}

Individual* sim_giterator_current(SimGroupIterator* it) {
  return &A[it->current];
}


/*  
  size must be less or equal than size of buffer.
  Copy members in group to list up to end-of-list or size is reached.
*/
static int list_get_members(int group_id, int* list, int size) {
  int first = member_first[group_id];
  int length = member_counter[group_id];
  int count = 0, current = first;
  for(int i=0; i < length && i < size; i++) {
    list[i] = current;
    current = member_list[current].next;
    count++;
  }
  return count;
}

static void sim_giterator_init(SimGroupIterator* it, int group_id) {
  it->group_id = group_id;
  it->current = member_first[group_id];
  it->count = 0;
}


/*
  Functions that check that lists are well-formed
 */

/* 
   Verifies that all individuals belong to right group list and that
   all group lists have the correct number of elements
 */
int sim_check_lists() {
  int num_errors = 0;
  // check all groups [nG][nE][2]
  for(int group_id=0; group_id < GROUPS_SIZE; group_id++) {
    num_errors += check_list(group_id);
  }

  // check emigrated
  return num_errors;
}

int sim_check_active(int rob, int eth, int sex) {
  int group_id = GROUP_INDEX(rob,eth,sex);
  return check_list(group_id);
}

int sim_check_non_active(ModelStatus status) {
  if (status != MS_DEAD && status != MS_EMIGRATED)
    log_info("Wrong DE status %d", status);
  int group_id = DE_INDEX(status);
  return check_list(group_id);
}

/*
  Implementation static funnctions
 */





static int check_list(int group_id) {
  int counter, current, next;
  int num_errors = 0;
  Individual* indiv = NULL;

  int first = member_first[group_id];
  int last = member_last[group_id];
  int length = member_counter[group_id];

  if (first == 0) {  // empty
    counter = 0;
    if (last != 0 || length != 0) {
      log_info("Group %d %d %d: first, last and length must be 0", indiv->rob, indiv->ethnicity, indiv->sex);
      num_errors++;
    }
  } else {
    if (length <= 0) {
      log_info("Group %d: length must be > 0", group_id);
      num_errors++;
    }
    current = first;
    counter = 1;
    next = member_list[current].next;
    if (member_list[current].previous != -1) {
      log_info("Group %d:  previous of next should point to current", group_id);
      num_errors++;
    }
    while (counter < length && next != -1) {
      if (current != member_list[current].previous) {

      }
      current = next;
      next = member_list[current].next;
      counter++;
    }
    if (next != -1) {
      log_info("Group %d: last member next should be -1", group_id);
      num_errors++;
    }
    if (counter != length) {
      log_info("Group %d: Wrong list length", group_id);
    }
    if (current != last) {
      log_info("Group %d: current / last mismatch", group_id);
      num_errors++;
    }    
  }
  return num_errors;
}
