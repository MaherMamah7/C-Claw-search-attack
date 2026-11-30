#include "modpoly.h"
#include "modpoly_data.h"
#include <flint/fmpz.h>
#include <flint/fq_nmod_poly_factor.h>
#include <stdlib.h>

int modpoly_load(modpoly_l_t *M, int l, const field_t *F){
    const modpoly_t *mp = NULL;
    for (int i = 0; i < MODPOLY_COUNT; i++) if (MODPOLY[i].l == l) { mp = &MODPOLY[i]; break; }
    if (!mp) return 0;
    M->l = l; M->dV = l + 1;
    M->fk = flint_malloc(sizeof(fq_nmod_poly_struct) * (M->dV + 1));
    for (int k = 0; k <= M->dV; k++) fq_nmod_poly_init(M->fk + k, F->ctx);
    fmpz_t z; fmpz_init(z);
    fq_nmod_t c; fq_nmod_init(c, F->ctx);
    for (int t = 0; t < mp->nterms; t++){
        int a = mp->terms[t].a, b = mp->terms[t].b;
        fmpz_set_str(z, mp->terms[t].c, 10);
        ulong cm = fmpz_fdiv_ui(z, F->p);      /* coeff mod p */
        fq_nmod_set_ui(c, cm, F->ctx);
        fq_nmod_poly_set_coeff(M->fk + b, a, c, F->ctx);  /* f_{l,b} += (c) U^a */
    }
    fq_nmod_clear(c, F->ctx); fmpz_clear(z);
    return 1;
}
void modpoly_clear(modpoly_l_t *M, const field_t *F){
    for (int k = 0; k <= M->dV; k++) fq_nmod_poly_clear(M->fk + k, F->ctx);
    flint_free(M->fk);
}
slong modpoly_neighbors(fq_nmod_struct *out, slong cap,
                        const modpoly_l_t *M, const fq_nmod_t j, const field_t *F){
    fq_nmod_poly_t P; fq_nmod_poly_init(P, F->ctx);
    fq_nmod_t c; fq_nmod_init(c, F->ctx);
    for (int k = 0; k <= M->dV; k++){
        fq_nmod_poly_evaluate_fq_nmod(c, M->fk + k, j, F->ctx);
        fq_nmod_poly_set_coeff(P, k, c, F->ctx);
    }
    fq_nmod_poly_factor_t r; fq_nmod_poly_factor_init(r, F->ctx);
    fq_nmod_poly_roots(r, P, 0 /* distinct */, F->ctx);
    slong n = 0;
    fq_nmod_t c0, c1, root;
    fq_nmod_init(c0, F->ctx); fq_nmod_init(c1, F->ctx); fq_nmod_init(root, F->ctx);
    for (slong i = 0; i < r->num && n < cap; i++){
        /* linear factor (V - root): root = -coeff0 / coeff1 */
        fq_nmod_poly_get_coeff(c0, r->poly + i, 0, F->ctx);
        fq_nmod_poly_get_coeff(c1, r->poly + i, 1, F->ctx);
        fq_nmod_inv(c1, c1, F->ctx);
        fq_nmod_mul(root, c0, c1, F->ctx);
        fq_nmod_neg(root, root, F->ctx);
        fq_nmod_set(out + n, root, F->ctx);
        n++;
    }
    fq_nmod_clear(c0, F->ctx); fq_nmod_clear(c1, F->ctx); fq_nmod_clear(root, F->ctx);
    fq_nmod_poly_factor_clear(r, F->ctx);
    fq_nmod_clear(c, F->ctx); fq_nmod_poly_clear(P, F->ctx);
    return n;
}

void modpoly_eval_cols(fq_nmod_struct *cols, const modpoly_l_t *M,
                       const fq_nmod_struct *xs, slong nf, slong crossover,
                       const field_t *F){
    for (int k=0;k<=M->dV;k++){
        fq_nmod_struct *dst = cols + (slong)k*nf;
        if (nf > crossover)
            fq_nmod_poly_evaluate_fq_nmod_vec_fast(dst, M->fk + k, xs, nf, F->ctx);
        else
            for (slong t=0;t<nf;t++)
                fq_nmod_poly_evaluate_fq_nmod(dst+t, M->fk + k, xs+t, F->ctx);
    }
}
slong modpoly_roots_coeffs(fq_nmod_struct *out, slong cap,
                           const fq_nmod_struct *coeffs, int dV, const field_t *F){
    fq_nmod_poly_t P; fq_nmod_poly_init(P, F->ctx);
    for (int k=0;k<=dV;k++) fq_nmod_poly_set_coeff(P, k, coeffs+k, F->ctx);
    fq_nmod_poly_factor_t r; fq_nmod_poly_factor_init(r, F->ctx);
    fq_nmod_poly_roots(r, P, 0, F->ctx);
    slong n=0; fq_nmod_t c0,c1,root;
    fq_nmod_init(c0,F->ctx); fq_nmod_init(c1,F->ctx); fq_nmod_init(root,F->ctx);
    for (slong i=0;i<r->num && n<cap;i++){
        fq_nmod_poly_get_coeff(c0, r->poly+i, 0, F->ctx);
        fq_nmod_poly_get_coeff(c1, r->poly+i, 1, F->ctx);
        fq_nmod_inv(c1,c1,F->ctx); fq_nmod_mul(root,c0,c1,F->ctx); fq_nmod_neg(root,root,F->ctx);
        fq_nmod_set(out+n, root, F->ctx); n++;
    }
    fq_nmod_clear(c0,F->ctx); fq_nmod_clear(c1,F->ctx); fq_nmod_clear(root,F->ctx);
    fq_nmod_poly_factor_clear(r,F->ctx); fq_nmod_poly_clear(P,F->ctx);
    return n;
}
void modpoly_flat_prepare(rm_spec_t *S, const modpoly_l_t *M, const field_t *F){
    int d=M->dV; uint64_t C[34*34]; fq_nmod_t c; fq_nmod_init(c,F->ctx);
    for(int k=0;k<=d;k++) for(int a=0;a<=d;a++){ fq_nmod_poly_get_coeff(c,M->fk+k,a,F->ctx);
        ulong x,y; field_get_ab(&x,&y,c,F); C[k*(d+1)+a]=x; /* y==0: integer coefficients */ }
    fq_nmod_clear(c,F->ctx); rm_spec_prepare(S,d,C);
}
