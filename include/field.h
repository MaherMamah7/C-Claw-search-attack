#ifndef FIELD_H
#define FIELD_H
#include <flint/fq_nmod.h>
/* F_{p^2} = F_p[T]/(T^2 - s), matching Sage GF((p,2), modulus=[-s,0,1]).
   Word-sized p (fits in a ulong). */
typedef struct { ulong p, s; fq_nmod_ctx_t ctx; } field_t;
void field_init(field_t *F, ulong p, ulong s);
void field_clear(field_t *F);
void field_set_ab(fq_nmod_t e, ulong a, ulong b, const field_t *F); /* a + b*T */
void field_get_ab(ulong *a, ulong *b, const fq_nmod_t e, const field_t *F);
void field_frob(fq_nmod_t r, const fq_nmod_t e, const field_t *F);  /* e^p */
#endif
