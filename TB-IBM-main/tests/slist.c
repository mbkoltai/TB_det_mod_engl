#include "slist.h"
#include <stdio.h>
#include <assert.h>
#include <stdlib.h>

slist slist_new() {
  slist l = (slist)malloc(sizeof(struct slist));
  l->head = NULL;
  l->count = 0;
  return l;
}

int slist_count(slist l) {
  return l->count;
}

int slist_member(slist l, int e) {
  assert(l != NULL);
  cell* p = l->head;
  while (p != NULL) {
    if (p->event == e)
      return 1;
    else
      p = p->next;
  }
  return 0;
}

int slist_add(slist l, int e, double t) {
  assert(l != NULL);
  cell* new_cell = (cell*)malloc(sizeof(cell));
  new_cell->event = e;
  new_cell->time = t;
  new_cell->next = NULL;
  cell* p = l->head;
  if (p==NULL) {
    l->head = new_cell;
  } else if (t <= p->time) {
    new_cell->next = p;
    l->head  = new_cell;
  } else {
    cell* q = p->next;
    while (t > p->time && q != NULL) {
      p = q;
      q = q->next;
    }
    p->next = new_cell;
    new_cell->next = q;
  }
  l->count++;
  return 0;
}

int slist_remove(slist l, int e, double* t) {
  assert(l != NULL);
  cell *p,*q = l->head;
  int found = 0;
  p = NULL;
  q = l->head;
  while (q != NULL && !found) {
    if (q->event == e) {
      *t = q->time;
      if (p==NULL) {
	l->head = q->next;
      } else {
	p->next = q->next;
      }
      free(q);
      found = 1;
    } else {
      p = q;
      q = q->next;
    }
  }
  return found;
}


void slist_print(slist l) {
  assert(l!=NULL);
  printf("[");
  cell* p = l->head;
  while (p!=NULL) {
    printf("(%d,%f)",p->event,p->time);
    p = p->next;
  }
  printf("]\n");
}

void slist_clear(slist l) {
  cell *q,*p =l->head;
  while(p != NULL) {
    q = p->next;
    free(p);
    p = q;
  }
  l->head = NULL;
  l->count = 0;
}

void slist_free(slist* l) {
  slist_clear(*l);
  free(*l);
  *l = NULL;
}
