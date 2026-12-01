#ifndef ATTACK_H
#define ATTACK_H
#include "field.h"
#include "isogeny_list.h"
typedef struct {
    int   solved;
    ulong deg;
    slong entries;          /* |L| at the point of the claw */
    slong nedges;
    ulong *jsa, *jsb;       /* length nedges+1: j0 .. j0^p */
    ulong *ls;              /* length nedges: prime of each step */
} solution_t;
/* Single-instance claw search from root j0=(ja0,jb0). solved=0 => no claw
   (caller should rerandomize to a fresh instance). */
void run_attack(solution_t *S, ulong ja0, ulong jb0, ulong B, ulong X,
                int edge_mode, int compat, slong crossover, const field_t *F);
void solution_clear(solution_t *S);
#endif
