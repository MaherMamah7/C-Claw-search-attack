#include "field.h"
#include <flint/nmod_poly.h>
void field_init(field_t *F, ulong p, ulong s){
    F->p = p; F->s = s % p;
    nmod_poly_t mod; nmod_poly_init(mod, p);
    nmod_poly_set_coeff_ui(mod, 0, (p - F->s) % p); /* -s mod p */
    nmod_poly_set_coeff_ui(mod, 1, 0);
    nmod_poly_set_coeff_ui(mod, 2, 1);              /* T^2 */
    fq_nmod_ctx_init_modulus(F->ctx, mod, "T");
    nmod_poly_clear(mod);
}
void field_clear(field_t *F){ fq_nmod_ctx_clear(F->ctx); }
void field_set_ab(fq_nmod_t e, ulong a, ulong b, const field_t *F){
    fq_nmod_zero(e, F->ctx);
    nmod_poly_set_coeff_ui(e, 0, a % F->p);
    nmod_poly_set_coeff_ui(e, 1, b % F->p);
}
void field_get_ab(ulong *a, ulong *b, const fq_nmod_t e, const field_t *F){
    *a = nmod_poly_get_coeff_ui(e, 0);
    *b = nmod_poly_get_coeff_ui(e, 1);
}
void field_frob(fq_nmod_t r, const fq_nmod_t e, const field_t *F){
    fq_nmod_frobenius(r, e, 1, F->ctx);
}
