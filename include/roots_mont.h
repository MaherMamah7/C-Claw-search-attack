#ifndef ROOTS_MONT_H
#define ROOTS_MONT_H
#include <stdint.h>
/* Flat word-sized Montgomery root-finder for completely-split polynomials over
   F_{p^2}=F_p[T]/(T^2-s), p<2^63.  Call roots_mont_init(p,s) once per field. */
void  roots_mont_init(uint64_t p, uint64_t s);
/* distinct F_{p^2}-roots of f(U)=sum_{k<=deg} (fa[k]+fb[k]T) U^k.
   writes roots (standard, non-Montgomery) to outa/outb; returns count. */
int   roots_mont(const uint64_t *fa, const uint64_t *fb, int deg,
                 uint64_t *outa, uint64_t *outb);
int   roots_mont_mw(const uint64_t *fa, const uint64_t *fb, int deg, int m,
                    uint64_t *outa, uint64_t *outb);
int   roots_mont_mwq(const uint64_t *fa, const uint64_t *fb, int deg, int m,
                     uint64_t *outa, uint64_t *outb);
int   roots_mont_auto(const uint64_t *fa, const uint64_t *fb, int deg,
                     uint64_t *outa, uint64_t *outb);
int   roots_mont_trace(const uint64_t *fa, const uint64_t *fb, int deg,
                      uint64_t *outa, uint64_t *outb);
int   roots_mont_trace2(const uint64_t *fa, const uint64_t *fb, int deg,
                       uint64_t *outa, uint64_t *outb);
int   roots_mont_torus(const uint64_t *fa, const uint64_t *fb, int deg,
                      uint64_t *outa, uint64_t *outb);
/* Flat specialization of Phi_l(j,U) = sum_k (sum_a C[k][a] j^a) U^k (dV <= 32). */
typedef struct { int dV; uint64_t c[34][34]; } rm_spec_t;      /* c[k][a], Montgomery */
void rm_spec_prepare(rm_spec_t *S, int dV, const uint64_t *C);   /* C[k*(dV+1)+a], standard residues */
void rm_specialize(const rm_spec_t *S, uint64_t ja, uint64_t jb, uint64_t *fa, uint64_t *fb);
/* Closed-form roots of Phi_l for l in {2,3} (p = 3 mod 4). Returns the full
   distinct root set including the parent, or -1 to fall back to the general path. */
int   roots_closed(const uint64_t *fa, const uint64_t *fb, int deg, int l,
                   int have_parent, uint64_t pja, uint64_t pjb,
                   uint64_t *outa, uint64_t *outb);
extern long CF_C2, CF_C3, CF_DEFL, CF_FB;   /* closed-form counters */
extern long CF_R_CBRT, CF_R_VERIFY, CF_R_DUP, CF_R_OTHER;
extern long SQ_CNT, CB_CNT;                         /* sqrt / cbrt calls */
extern long CF_HP2, CF_HP3, CF_DEFL2, CF_DEFL3, CF_FB2, CF_FB3;
extern long LZ_CHUNKED;   /* chunked lazy multiply/square calls */
int   roots_mont_lzk(void);
int   roots_mont_lazy_ok(void);
/* micro-timings (us) of the primitive ops at degree dV; honours CLAW_LAZY */
void  rm_micro_times(int dV,double*t_sq,double*t_mul,double*t_gcd,double*t_inv);
void  rm_lazy_test_init(uint64_t p, uint64_t s);
int   rm_lazy_selftest(int dmax, int reps, int worst);
extern long RM_EXP;
extern long TOR_CALLS; extern long CH_CALLS; extern long S_CNT,M_CNT,G_CNT,I_CNT;
extern long TOR_FB_DEEP;  /* torus fallbacks to binary split at level > TOR_D */
extern long TOR_FB_ATT;   /* torus fallbacks after exhausting c-retries */
extern long TOR_NODES;    /* torus trie nodes that performed a gcd */
extern int TOR_A, TOR_D; extern uint64_t TOR_F;
extern int RM_MW;  /* count of polynomial modular exponentiations */
#endif
