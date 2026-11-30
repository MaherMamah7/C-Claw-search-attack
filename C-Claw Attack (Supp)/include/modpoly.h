#ifndef MODPOLY_H
#define MODPOLY_H
#include "field.h"
#include <flint/fq_nmod_poly.h>
/* Phi_l(U,V) = sum_{k=0}^{dV} f_{l,k}(U) V^k, reduced mod p, in F[U]. */
typedef struct { int l; int dV; fq_nmod_poly_struct *fk; } modpoly_l_t;
int  modpoly_load(modpoly_l_t *M, int l, const field_t *F); /* 1 ok, 0 missing */
void modpoly_clear(modpoly_l_t *M, const field_t *F);
/* distinct F_{p^2}-roots of Phi_l(j,V): writes into out[0..cap), returns count */
slong modpoly_neighbors(fq_nmod_struct *out, slong cap,
                        const modpoly_l_t *M, const fq_nmod_t j, const field_t *F);
/* Batched layer eval: cols must hold (M->dV+1)*nf init'd fq_nmod_struct;
   sets cols[k*nf + t] = f_{l,k}(xs[t]).  Tree multipoint eval when nf>crossover. */
void modpoly_eval_cols(fq_nmod_struct *cols, const modpoly_l_t *M,
                       const fq_nmod_struct *xs, slong nf, slong crossover,
                       const field_t *F);
/* distinct roots of P(V)=sum_{k<=dV} coeffs[k] V^k into out[0..cap); returns count */
slong modpoly_roots_coeffs(fq_nmod_struct *out, slong cap,
                           const fq_nmod_struct *coeffs, int dV, const field_t *F);
#include "roots_mont.h"
void modpoly_flat_prepare(rm_spec_t *S, const modpoly_l_t *M, const field_t *F);
#endif
