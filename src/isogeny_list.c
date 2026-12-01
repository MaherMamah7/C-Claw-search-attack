#include "isogeny_list.h"
#include "modpoly.h"
#include "roots_mont.h"
#include "claw_prof.h"
#include <string.h>
#include <flint/ulong_extras.h>
#include <stdlib.h>
long RF_CNT=0; long RF_L[40]={0}; double RF_T[40]={0}; double PROF[4]={0};

static void push(list_t *L, ulong ja, ulong jb, slong pi, ulong d){
    if (L->n == L->cap){ L->cap = L->cap ? L->cap*2 : 1024;
        L->e = realloc(L->e, sizeof(entry_t)*L->cap); }
    L->e[L->n].ja=ja; L->e[L->n].jb=jb; L->e[L->n].pi=pi; L->e[L->n].d=d; L->n++;
}
static int val_l(ulong d, ulong l){ int v=0; while(d%l==0){ v++; d/=l; } return v; }
int lorder_desc(void){ static int v=-1; if(v<0){ const char*e=getenv("CLAW_LORDER"); v=(e&&e[0]=='i')?0:1; } return v; }  /* default: desc */
void list_clear(list_t *L){ free(L->e); L->e=NULL; L->n=L->cap=0; }

void list_build(list_t *L, ulong ja0, ulong jb0, ulong B, ulong X,
                int edge_mode, int compat, slong crossover, slong max_entries,
                const field_t *F){
    (void)edge_mode;
    static int FLAT=-1; if(FLAT<0){ const char*e=getenv("CLAW_FLAT"); FLAT=(e&&e[0]=='1')?1:0; }
    if(FLAT) roots_mont_init(F->p, F->s);
    L->e=NULL; L->n=0; L->cap=0; L->F=F;
    push(L, ja0 % F->p, jb0 % F->p, 0, 1);
    slong cap_nb = 64;
    fq_nmod_struct *nb = flint_malloc(sizeof(fq_nmod_struct)*cap_nb);
    for (slong i=0;i<cap_nb;i++) fq_nmod_init(nb+i, F->ctx);

    ulong *LS = malloc(sizeof(ulong)*(B/2+2)); int nls=0;
    for (ulong l=2; l<=B && l<=X; l++) if (n_is_prime(l)) LS[nls++]=l;
    int desc = lorder_desc();
    for (int li=0; li<nls; li++){
        ulong l = desc ? LS[nls-1-li] : LS[li];
        modpoly_l_t M; if (!modpoly_load(&M,(int)l,F)) continue;
        int dvp1 = M.dV + 1;
        static rm_spec_t SP; if (FLAT) modpoly_flat_prepare(&SP,&M,F);
        int imax=0; { ulong pw=1; while (pw <= X/l){ pw*=l; imax++; } }
        for (int i=1;i<=imax;i++){
            slong *fr = malloc(sizeof(slong)*L->n); slong nf=0;
            for (slong t=0;t<L->n;t++){ ulong d=L->e[t].d;
                if (val_l(d,l)==i-1 && d <= X/l) fr[nf++]=t; }
            if (nf==0){ free(fr); continue; }
            /* batched layer evaluation of Phi_l at all frontier points (FLINT path only) */
            slong nfe = FLAT ? 0 : nf;
            fq_nmod_struct *xs = flint_malloc(sizeof(fq_nmod_struct)*(nfe?nfe:1));
            for (slong q=0;q<nfe;q++){ fq_nmod_init(xs+q,F->ctx);
                field_set_ab(xs+q, L->e[fr[q]].ja, L->e[fr[q]].jb, F); }
            fq_nmod_struct *cols = flint_malloc(sizeof(fq_nmod_struct)*((slong)dvp1*nfe?(slong)dvp1*nfe:1));
            for (slong q=0;q<(slong)dvp1*nfe;q++) fq_nmod_init(cols+q,F->ctx);
            if (!FLAT) CP_T(1, modpoly_eval_cols(cols, &M, xs, nf, crossover, F));
            fq_nmod_struct *coef = flint_malloc(sizeof(fq_nmod_struct)*dvp1);
            for (int k=0;k<dvp1;k++) fq_nmod_init(coef+k,F->ctx);

            for (slong fi=0; fi<nf; fi++){
                if (max_entries>0 && L->n>=max_entries) goto layer_done;
                slong t=fr[fi];
                ulong RA[64], RB[64]; slong nn;
                int is_root=(t==0); ulong pja=0,pjb=0,fep=0;
                if(!is_root){ slong pi=L->e[t].pi;
                    pja=L->e[pi].ja; pjb=L->e[pi].jb; fep=L->e[t].d/L->e[pi].d; }
                RF_CNT++; RF_L[l<40?l:39]++;
                if (FLAT){
                    ulong fa[40], fb[40];
                    CP_T(1, rm_specialize(&SP, L->e[t].ja, L->e[t].jb, fa, fb));
                    int hp = (!is_root && fep==l);
                    CP_TL(0, l, {
                      int nc = (l<=3) ? roots_closed(fa, fb, M.dV, (int)l, hp, pja, pjb, RA, RB) : -1;
                      if(nc>=0) nn = nc;
                      else { if(l<=3) CF_FB++; nn = roots_mont_auto(fa, fb, M.dV, RA, RB); } });
                } else {
                    CP_T(1, for (int k=0;k<dvp1;k++) fq_nmod_set(coef+k, cols+(slong)k*nf+fi, F->ctx));
                    CP_TL(0, l, nn = modpoly_roots_coeffs(nb, cap_nb, coef, M.dV, F));
                    for (slong r=0;r<nn;r++) field_get_ab(&RA[r],&RB[r],nb+r,F);
                }
                ulong nd=l*L->e[t].d; int removed=0;
                for(slong r=0;r<nn;r++){
                    ulong ra=RA[r], rb=RB[r];
                    if(!is_root){
                        if(compat==COMPAT_LEGACY){ if(ra==pja&&rb==pjb) continue; }
                        else { if(l==fep&&!removed&&ra==pja&&rb==pjb){removed=1;continue;} }
                    }
                    push(L,ra,rb,t,nd);
                    if (max_entries>0 && L->n>=max_entries) goto layer_done;
                }
            }
        layer_done:
            for (int k=0;k<dvp1;k++) fq_nmod_clear(coef+k,F->ctx); flint_free(coef);
            for (slong q=0;q<(slong)dvp1*nfe;q++) fq_nmod_clear(cols+q,F->ctx); flint_free(cols);
            for (slong q=0;q<nfe;q++) fq_nmod_clear(xs+q,F->ctx); flint_free(xs);
            free(fr);
            if (max_entries>0 && L->n>=max_entries){ modpoly_clear(&M,F); goto done; }
        }
        modpoly_clear(&M,F);
    }
done:
    free(LS);
    for (slong i=0;i<cap_nb;i++) fq_nmod_clear(nb+i,F->ctx);
    flint_free(nb);
}
