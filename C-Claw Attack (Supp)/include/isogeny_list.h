#ifndef ISOGENY_LIST_H
#define ISOGENY_LIST_H
#include "field.h"
/* Parent-pointer list entry. j = (ja + jb*T); pi = parent index; d = degree. */
typedef struct { ulong ja, jb; slong pi; ulong d; } entry_t;
typedef struct { entry_t *e; slong n, cap; const field_t *F; } list_t;
#define EDGE_DISTINCT 0
#define EDGE_MULT     1
#define COMPAT_LEGACY 0
#define COMPAT_STRICT 1
/* Build L(E,X,B) from root j0=(ja0,jb0). crossover: frontier size <= which we
   evaluate point-by-point (else subproduct tree). max_entries: 0 = unlimited. */
void list_build(list_t *L, ulong ja0, ulong jb0, ulong B, ulong X,
                int edge_mode, int compat, slong crossover, slong max_entries,
                const field_t *F);
void list_clear(list_t *L);
/* Order in which the primes l <= B are processed: desc (B,...,3,2; the default) or CLAW_LORDER=inc (2,3,5,...,
   the order of the Python reference).
   Every cyclic isogeny of B-smooth degree d factors uniquely in either order, so both orders build
   the same set of (d, j) entries; they differ in how many times each Phi_l is root-found. */
int   lorder_desc(void);

#endif
