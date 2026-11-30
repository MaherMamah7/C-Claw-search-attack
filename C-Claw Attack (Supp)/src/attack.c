#include "attack.h"
#include "modpoly.h"
#include "roots_mont.h"
#include "claw_prof.h"
#include <string.h>
#include <flint/ulong_extras.h>
#include <stdlib.h>

/* ---- open-addressing hash set: (ja,jb) -> first index ---- */
typedef struct { ulong ja,jb; slong idx; char used; } hslot;
typedef struct { hslot *s; slong cap, n; } htab;
static ulong hmix(ulong a, ulong b){ return a*1000003UL ^ (b + 0x9e3779b97f4a7c15UL + (a<<6) + (a>>2)); }
static void ht_insert(htab*H, ulong ja, ulong jb, slong idx);
static void ht_init(htab*H, slong cap){ H->cap=cap; H->n=0; H->s=calloc(cap,sizeof(hslot)); }
static void ht_free(htab*H){ free(H->s); }
static void ht_grow(htab*H){
    slong oc=H->cap; hslot*os=H->s; H->cap*=2; H->s=calloc(H->cap,sizeof(hslot)); H->n=0;
    for(slong i=0;i<oc;i++) if(os[i].used) ht_insert(H,os[i].ja,os[i].jb,os[i].idx);
    free(os);
}
static void ht_insert(htab*H, ulong ja, ulong jb, slong idx){
    if((H->n+1)*10 >= H->cap*7) ht_grow(H);
    slong m=H->cap-1, i=hmix(ja,jb)&m;
    while(H->s[i].used){ if(H->s[i].ja==ja&&H->s[i].jb==jb) return; i=(i+1)&m; }
    H->s[i].used=1; H->s[i].ja=ja; H->s[i].jb=jb; H->s[i].idx=idx; H->n++;
}
static slong ht_get(htab*H, ulong ja, ulong jb){
    slong m=H->cap-1, i=hmix(ja,jb)&m;
    while(H->s[i].used){ if(H->s[i].ja==ja&&H->s[i].jb==jb) return H->s[i].idx; i=(i+1)&m; }
    return -1;
}
static int val_l(ulong d, ulong l){ int v=0; while(d%l==0){ v++; d/=l; } return v; }

static slong chain_of(list_t*L, slong t, ulong**jsa, ulong**jsb, ulong**ls){
    slong m=0, cur=t; while(cur!=0){ m++; cur=L->e[cur].pi; }
    slong *seq=malloc(sizeof(slong)*(m+1)); cur=t;
    for(slong k=m;k>=0;k--){ seq[k]=cur; cur=L->e[cur].pi; }
    *jsa=malloc(sizeof(ulong)*(m+1)); *jsb=malloc(sizeof(ulong)*(m+1));
    *ls =malloc(sizeof(ulong)*(m>0?m:1));
    for(slong k=0;k<=m;k++){ (*jsa)[k]=L->e[seq[k]].ja; (*jsb)[k]=L->e[seq[k]].jb; }
    for(slong k=0;k<m;k++){ (*ls)[k]=L->e[seq[k+1]].d / L->e[seq[k]].d; }
    free(seq); return m;
}
void solution_clear(solution_t *S){ free(S->jsa); free(S->jsb); free(S->ls);
    S->jsa=S->jsb=NULL; S->ls=NULL; }

void run_attack(solution_t *S, ulong ja0, ulong jb0, ulong B, ulong X,
                int edge_mode, int compat, slong crossover, const field_t *F){
    (void)edge_mode;
    static int FLAT=-1; if(FLAT<0){ const char*e=getenv("CLAW_FLAT"); FLAT=(e&&e[0]=='1')?1:0; }
    if(FLAT) roots_mont_init(F->p, F->s);
    S->solved=0; S->jsa=S->jsb=NULL; S->ls=NULL; S->nedges=0; S->deg=1; S->entries=0;
    ulong p=F->p;
    list_t L; L.e=NULL; L.n=0; L.cap=0; L.F=F;
    #define PUSH(A,Bb,PI,D) do{ if(L.n==L.cap){L.cap=L.cap?L.cap*2:1024; \
        L.e=realloc(L.e,sizeof(entry_t)*L.cap);} L.e[L.n].ja=(A);L.e[L.n].jb=(Bb); \
        L.e[L.n].pi=(PI);L.e[L.n].d=(D); L.n++; }while(0)
    htab H; ht_init(&H, 1<<14);
    PUSH(ja0%p, jb0%p, 0, 1);
    ht_insert(&H, L.e[0].ja, L.e[0].jb, 0);

    slong cap_nb=64; fq_nmod_struct*nb=flint_malloc(sizeof(fq_nmod_struct)*cap_nb);
    for(slong i=0;i<cap_nb;i++) fq_nmod_init(nb+i,F->ctx);
    slong hit=-1, cur=-1;

    ulong *LS=malloc(sizeof(ulong)*(B/2+2)); int nls=0;
    for(ulong l=2; l<=B && l<=X; l++) if(n_is_prime(l)) LS[nls++]=l;
    int desc=lorder_desc();
    for (int li=0; li<nls && hit<0; li++){
        ulong l = desc ? LS[nls-1-li] : LS[li];
        modpoly_l_t M; if(!modpoly_load(&M,(int)l,F)) continue;
        int dvp1=M.dV+1;
        static rm_spec_t SP; if(FLAT) modpoly_flat_prepare(&SP,&M,F);
        int imax=0; { ulong pw=1; while(pw<=X/l){ pw*=l; imax++; } }
        for(int i=1;i<=imax && hit<0;i++){
            slong *fr=malloc(sizeof(slong)*L.n); slong nf=0;
            for(slong t=0;t<L.n;t++){ ulong d=L.e[t].d;
                if(val_l(d,l)==i-1 && d<=X/l) fr[nf++]=t; }
            if(nf==0){ free(fr); continue; }
            slong nfe = FLAT ? 0 : nf;   /* FLINT multipoint eval only on the FLINT path */
            fq_nmod_struct *xs=flint_malloc(sizeof(fq_nmod_struct)*(nfe?nfe:1));
            for(slong q=0;q<nfe;q++){ fq_nmod_init(xs+q,F->ctx);
                field_set_ab(xs+q,L.e[fr[q]].ja,L.e[fr[q]].jb,F); }
            fq_nmod_struct *cols=flint_malloc(sizeof(fq_nmod_struct)*((slong)dvp1*nfe?(slong)dvp1*nfe:1));
            for(slong q=0;q<(slong)dvp1*nfe;q++) fq_nmod_init(cols+q,F->ctx);
            if(!FLAT) CP_T(1, modpoly_eval_cols(cols,&M,xs,nf,crossover,F));
            fq_nmod_struct *coef=flint_malloc(sizeof(fq_nmod_struct)*dvp1);
            for(int k=0;k<dvp1;k++) fq_nmod_init(coef+k,F->ctx);

            for(slong fi=0; fi<nf && hit<0; fi++){
                slong t=fr[fi];
                ulong RA[64],RB[64]; slong nn;
                int is_root=(t==0); ulong pja=0,pjb=0,fep=0;
                if(!is_root){ slong pi=L.e[t].pi; pja=L.e[pi].ja; pjb=L.e[pi].jb;
                    fep=L.e[t].d/L.e[pi].d; }
                RF_CNT++; RF_L[l<40?l:39]++;
                if(FLAT){ ulong fa[40],fb[40];
                    CP_T(1, rm_specialize(&SP,L.e[t].ja,L.e[t].jb,fa,fb));
                    int hp = (!is_root && fep==l);
                    CP_TL(0, l, {
                      int nc = (l<=3) ? roots_closed(fa,fb,M.dV,(int)l,hp,pja,pjb,RA,RB) : -1;
                      if(nc>=0) nn = nc;
                      else { if(l<=3) CF_FB++; nn=roots_mont_auto(fa,fb,M.dV,RA,RB); } });
                } else { CP_T(1, for(int k=0;k<dvp1;k++) fq_nmod_set(coef+k,cols+(slong)k*nf+fi,F->ctx));
                    CP_TL(0, l, nn=modpoly_roots_coeffs(nb,cap_nb,coef,M.dV,F));
                    for(slong r=0;r<nn;r++) field_get_ab(&RA[r],&RB[r],nb+r,F); }
                ulong nd=l*L.e[t].d; int removed=0;
                for(slong r=0;r<nn && hit<0;r++){
                    ulong ra=RA[r], rb=RB[r];
                    if(!is_root){
                        if(compat==COMPAT_LEGACY){ if(ra==pja&&rb==pjb) continue; }
                        else { if(l==fep&&!removed&&ra==pja&&rb==pjb){removed=1;continue;} }
                    }
                    slong idx=L.n; PUSH(ra,rb,t,nd);
                    CP_T(3, { ulong cja=ra, cjb=(rb==0)?0:(p-rb);
                      slong h=ht_get(&H,cja,cjb);
                      if(h>=0){ hit=h; cur=idx; }
                      else ht_insert(&H,ra,rb,idx); });
                }
            }
            for(int k=0;k<dvp1;k++) fq_nmod_clear(coef+k,F->ctx); flint_free(coef);
            for(slong q=0;q<(slong)dvp1*nfe;q++) fq_nmod_clear(cols+q,F->ctx); flint_free(cols);
            for(slong q=0;q<nfe;q++) fq_nmod_clear(xs+q,F->ctx); flint_free(xs);
            free(fr);
        }
        modpoly_clear(&M,F);
    }

    free(LS);
    if(hit>=0){
        ulong *a1,*b1,*l1,*a2,*b2,*l2;
        slong n1=chain_of(&L,cur,&a1,&b1,&l1);
        slong n2=chain_of(&L,hit,&a2,&b2,&l2);
        slong ne=n1+n2;
        S->solved=1; S->entries=L.n; S->nedges=ne;
        S->jsa=malloc(sizeof(ulong)*(ne+1)); S->jsb=malloc(sizeof(ulong)*(ne+1));
        S->ls=malloc(sizeof(ulong)*(ne>0?ne:1));
        for(slong k=0;k<=n1;k++){ S->jsa[k]=a1[k]; S->jsb[k]=b1[k]; }
        for(slong k=0;k<n1;k++) S->ls[k]=l1[k];
        for(slong g=n2-1; g>=0; g--){ slong pos=n1+(n2-1-g);
            S->ls[pos]=l2[g]; S->jsa[pos+1]=a2[g]; S->jsb[pos+1]=(b2[g]==0)?0:(p-b2[g]); }
        ulong d=1; for(slong k=0;k<ne;k++) d*=S->ls[k]; S->deg=d;
        free(a1);free(b1);free(l1);free(a2);free(b2);free(l2);
    }
    for(slong i=0;i<cap_nb;i++) fq_nmod_clear(nb+i,F->ctx);
    flint_free(nb); ht_free(&H); free(L.e);
    #undef PUSH
}
