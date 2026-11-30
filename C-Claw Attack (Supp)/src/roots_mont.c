#include "roots_mont.h"
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>
#include <stdlib.h>
#include <stdio.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
/* ---------- Montgomery F_p ---------- */
static u64 P,NP,Rmod,R2,Smont;
/* Branch-free conditional subtraction (requires P < 2^63): data-dependent
   branches here mispredict ~50% of the time on random field elements. */
static inline u64 csubP(u64 x){ u64 y=x-P; return y+(P&(0-(y>>63))); }   /* x<2P -> x mod P */
static inline u64 mm(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*NP;
    u64 u=(u64)((t+(u128)m*P)>>64); return csubP(u); }
static inline u64 am(u64 a,u64 b){ return csubP(a+b); }
static inline u64 sm(u64 a,u64 b){ u64 r=a-b; return r+(P&(0-(r>>63))); }
static u64 tomont(u64 x){ return mm(x%P,R2); }
static u64 frommont(u64 x){ return mm(x,1); }
static u64 fp_pow(u64 b,u64 e){ u64 r=Rmod; while(e){ if(e&1)r=mm(r,b); b=mm(b,b); e>>=1;} return r; }
static u64 fp_inv(u64 x){ return fp_pow(x,P-2); }
/* ---------- F_{p^2} (Montgomery coords) ---------- */
typedef struct{u64 a,b;}fp2;
static const fp2 FZ={0,0};
static fp2 FONE;
static inline int f2z(fp2 x){return x.a==0&&x.b==0;}
static inline fp2 f2a(fp2 x,fp2 y){return (fp2){am(x.a,y.a),am(x.b,y.b)};}
static inline fp2 f2s(fp2 x,fp2 y){return (fp2){sm(x.a,y.a),sm(x.b,y.b)};}
static inline fp2 f2m(fp2 x,fp2 y){ u64 ac=mm(x.a,y.a),bd=mm(x.b,y.b);
    u64 re=am(ac,mm(Smont,bd)); u64 t=mm(am(x.a,x.b),am(y.a,y.b));
    return (fp2){re,sm(sm(t,ac),bd)}; }
static fp2 f2inv(fp2 x){ I_CNT++; u64 nb=mm(x.b,x.b); u64 nrm=sm(mm(x.a,x.a),mm(Smont,nb));
    u64 ni=fp_inv(nrm); fp2 r; r.a=mm(x.a,ni); u64 negb=(x.b?P-x.b:0); r.b=mm(negb,ni); return r; }
/* ---------- fixed-cap polynomials over F_{p^2} ---------- */
#define CAP 72
typedef struct{int len; fp2 c[CAP];}poly;
static void pnorm(poly*a){ while(a->len>0 && f2z(a->c[a->len-1])) a->len--; }
static void pset(poly*a,const poly*b){ a->len=b->len; for(int i=0;i<b->len;i++)a->c[i]=b->c[i]; }
static void pmul(poly*r,const poly*a,const poly*b){ poly t; t.len=0;
    if(a->len==0||b->len==0){ r->len=0; return; }
    t.len=a->len+b->len-1; for(int i=0;i<t.len;i++)t.c[i]=FZ;
    for(int i=0;i<a->len;i++)for(int j=0;j<b->len;j++) t.c[i+j]=f2a(t.c[i+j],f2m(a->c[i],b->c[j]));
    pnorm(&t); pset(r,&t); }
/* a = q*b + r ; b assumed nonzero */
static void pdivrem(poly*q,poly*r,const poly*a,const poly*b){
    poly rem; pset(&rem,a); pnorm(&rem);
    int db=b->len-1; fp2 binv=f2inv(b->c[db]);
    if(q){ q->len=(rem.len-db>0)?rem.len-db:0; for(int i=0;i<q->len;i++)q->c[i]=FZ; }
    while(rem.len-1>=db && rem.len>0){
        int d=rem.len-1; fp2 co=f2m(rem.c[d],binv); int sh=d-db;
        if(q) q->c[sh]=co;
        for(int j=0;j<=db;j++) rem.c[sh+j]=f2s(rem.c[sh+j], f2m(co,b->c[j]));
        pnorm(&rem);
    }
    if(q) pnorm(q);
    pset(r,&rem);
}
/* remainder of a modulo MONIC m (leading coeff == 1): no inversion needed */
static void pmod_monic(poly*r,const poly*a,const poly*m){
    poly rem; pset(&rem,a); pnorm(&rem);
    int db=m->len-1;
    while(rem.len-1>=db && rem.len>0){
        int d=rem.len-1; fp2 co=rem.c[d]; int sh=d-db;
        for(int j=0;j<db;j++) rem.c[sh+j]=f2s(rem.c[sh+j], f2m(co,m->c[j]));
        rem.c[d]=FZ; pnorm(&rem);
    }
    pset(r,&rem);
}
static void psqr(poly*r,const poly*a){
    if(a->len==0){ r->len=0; return; }
    poly t; t.len=2*a->len-1; for(int i=0;i<t.len;i++)t.c[i]=FZ;
    for(int i=0;i<a->len;i++){ fp2 d=f2m(a->c[i],a->c[i]); t.c[2*i]=f2a(t.c[2*i],d);
        for(int j=i+1;j<a->len;j++){ fp2 pr=f2m(a->c[i],a->c[j]); fp2 p2=f2a(pr,pr); t.c[i+j]=f2a(t.c[i+j],p2); } }
    pnorm(&t); pset(r,&t);
}
/* ---------- lazy-reduction fused (mul|sqr) + reduce mod monic m ----------
   All coefficient products of Montgomery residues are summed unreduced in u128
   ("R^2 level"); one REDC per output coefficient at the very end, plus one per
   eliminated leading coefficient.  F_{p^2}=F_p[T]/(T^2-s) with small integer s:
     re = sum ac + s*sum bd,  im = sum (a0+a1)(b0+b1) - sum ac - sum bd  (Karatsuba, all >= 0).
   No conditional subtractions in the inner loops.  Valid while
   (1+s)*2*CAP*P < 2^64 (checked at init -> LAZY_OK). */
static u64 S_INT; static int LAZY_OK=0; static int LZ_K=0; long LZ_CHUNKED=0;
static inline u64 redc(u128 t){ u64 m=(u64)t*NP; return csubP((u64)((t+(u128)m*P)>>64)); }
/* ---- safe chunk size -------------------------------------------------------
   Per output coefficient, one term contributes:
     AC,BD < p^2 each;  T < 4p^2 (a0+a1 < 2p, b0+b1 < 2p).
   Combined:  R = AC + s*BD  <= n(1+s)p^2        I = T-AC-BD <= n*2p^2
   redc(x) is correct only for x < p*2^64, so  n(1+s)p < 2^64 (I is weaker
   since 1+s >= 3).  Separately T must not wrap u128:  4n p^2 < 2^128.
   LZ_K is the largest n satisfying both; computed once per field.           */
static void lz_setup_K(void){
    u128 den1=(u128)(1+S_INT)*P;
    u128 k1 = den1 ? ((((u128)1<<64)-1)/den1) : 0;        /* n(1+s)p < 2^64 */
    u128 den2=4*(u128)P*P;
    u128 k2 = den2 ? (~(u128)0)/den2 : 0;
    u128 k = k1<k2?k1:k2;
    if(k>(u128)1000000) k=1000000;
    /* k == 0 means even ONE term breaks redc's input bound (large p with
       larger s): lazy accumulation is then impossible, not merely slower,
       so leave LZ_K = 0 and let LAZY_OK force the eager path. */
    LZ_K=(int)k;
}
/* number of terms a single output coefficient can receive, from the actual
   lengths rather than CAP: min(la,lb) during accumulation, plus up to L-deg(m)
   more while folding modulo m. */
static inline int lz_terms(int la,int lb,int dm){
    int L=la+lb-1, na=(la<lb)?la:lb, nr=(L>dm)?(L-dm):0;
    /* +1 covers the squaring fast path, where the cross sums are doubled
       (<<1) before the diagonal is added: la cross-equivalents + 1 diagonal. */
    return na+nr+1;
}
/* ---------- fast path: single chunk (bit-identical to the original) -------- */
static void lz_finish(poly*r,u128*AC,u128*BD,u128*T,int L,const poly*m){
    u128 R[2*CAP], I[2*CAP];
    for(int k=0;k<L;k++){ R[k]=AC[k]+(u128)S_INT*BD[k]; I[k]=T[k]-AC[k]-BD[k]; }
    int dm=m->len-1;
    if(L>dm){
        u64 na[CAP],nb[CAP],ns[CAP];
        for(int j=0;j<dm;j++){ na[j]=m->c[j].a?P-m->c[j].a:0; nb[j]=m->c[j].b?P-m->c[j].b:0; ns[j]=na[j]+nb[j]; }
        for(int k=L-1;k>=dm;k--){
            u64 ca=redc(R[k]), cb=redc(I[k]), cs=ca+cb; int sh=k-dm;
            for(int j=0;j<dm;j++){
                u128 ac=(u128)ca*na[j], bd=(u128)cb*nb[j], t=(u128)cs*ns[j];
                R[sh+j]+=ac+(u128)S_INT*bd; I[sh+j]+=t-ac-bd; }
        }
        L=dm;
    }
    r->len=L; for(int k=0;k<L;k++){ r->c[k].a=redc(R[k]); r->c[k].b=redc(I[k]); }
    pnorm(r);
}
/* ---------- chunked path: keeps a reduced F_p partial sum per coefficient --- */
static u128 CH_AC[2*CAP],CH_BD[2*CAP],CH_T[2*CAP];   /* current chunk        */
static u64  CH_RA[2*CAP],CH_RB[2*CAP];               /* reduced partial sums */
static u128 CH_RR[2*CAP],CH_II[2*CAP];               /* fold-phase chunk     */
static int  CH_CNT[2*CAP];
/* fold Ra+Rb (already reduced) modulo monic m, chunking the fold additions */
static void lz_fold_reduced(poly*r,int L,const poly*m,int K){
    int dm=m->len-1;
    for(int k=0;k<L;k++){ CH_RR[k]=0; CH_II[k]=0; CH_CNT[k]=0; }
    if(L>dm){
        u64 na[CAP],nb[CAP],ns[CAP];
        for(int j=0;j<dm;j++){ na[j]=m->c[j].a?P-m->c[j].a:0; nb[j]=m->c[j].b?P-m->c[j].b:0; ns[j]=na[j]+nb[j]; }
        for(int k=L-1;k>=dm;k--){
            /* position k is final: reduced partial sum + redc of its chunk */
            u64 ca=am(CH_RA[k],redc(CH_RR[k])), cb=am(CH_RB[k],redc(CH_II[k]));
            CH_RA[k]=ca; CH_RB[k]=cb; CH_RR[k]=0; CH_II[k]=0; CH_CNT[k]=0;
            u64 cs=ca+cb; int sh=k-dm;
            for(int j=0;j<dm;j++){
                int q=sh+j;
                if(CH_CNT[q]>=K){                     /* flush before overflow */
                    CH_RA[q]=am(CH_RA[q],redc(CH_RR[q])); CH_RB[q]=am(CH_RB[q],redc(CH_II[q]));
                    CH_RR[q]=0; CH_II[q]=0; CH_CNT[q]=0; }
                u128 ac=(u128)ca*na[j], bd=(u128)cb*nb[j], t=(u128)cs*ns[j];
                CH_RR[q]+=ac+(u128)S_INT*bd; CH_II[q]+=t-ac-bd; CH_CNT[q]++;
            }
        }
        L=dm;
    }
    r->len=L;
    for(int k=0;k<L;k++){ r->c[k].a=am(CH_RA[k],redc(CH_RR[k]));
                          r->c[k].b=am(CH_RB[k],redc(CH_II[k])); }
    pnorm(r);
}
static void lz_mulmod_chunked(poly*r,const poly*a,const poly*b,const poly*m,int K){
    LZ_CHUNKED++;
    int la=a->len, lb=b->len, L=la+lb-1;
    u64 sa[CAP],sb[CAP];
    for(int k=0;k<L;k++){ CH_RA[k]=0; CH_RB[k]=0; }
    for(int i=0;i<la;i++) sa[i]=a->c[i].a+a->c[i].b;
    for(int j=0;j<lb;j++) sb[j]=b->c[j].a+b->c[j].b;
    for(int i0=0;i0<la;i0+=K){
        int i1=(i0+K<la)?i0+K:la;
        int lo=i0, hi=i1-1+lb-1;
        for(int k=lo;k<=hi;k++){ CH_AC[k]=0; CH_BD[k]=0; CH_T[k]=0; }
        for(int i=i0;i<i1;i++){ u64 x=a->c[i].a, y=a->c[i].b, z=sa[i];
            for(int j=0;j<lb;j++){ CH_AC[i+j]+=(u128)x*b->c[j].a;
                                   CH_BD[i+j]+=(u128)y*b->c[j].b;
                                   CH_T [i+j]+=(u128)z*sb[j]; } }
        for(int k=lo;k<=hi;k++){
            CH_RA[k]=am(CH_RA[k], redc(CH_AC[k]+(u128)S_INT*CH_BD[k]));
            CH_RB[k]=am(CH_RB[k], redc(CH_T[k]-CH_AC[k]-CH_BD[k]));
        }
    }
    lz_fold_reduced(r,L,m,K);
}
static void lz_sqrmod_chunked(poly*r,const poly*a,const poly*m,int K){
    LZ_CHUNKED++;
    int la=a->len, L=2*la-1;
    u64 sa[CAP];
    for(int k=0;k<L;k++){ CH_RA[k]=0; CH_RB[k]=0; }
    for(int i=0;i<la;i++) sa[i]=a->c[i].a+a->c[i].b;
    /* cross terms i<j, accumulated once then doubled after reduction */
    for(int i0=0;i0<la;i0+=K){
        int i1=(i0+K<la)?i0+K:la;
        int lo=2*i0+1, hi=i1+la-2; if(hi>L-1) hi=L-1;
        if(lo<=hi) for(int k=lo;k<=hi;k++){ CH_AC[k]=0; CH_BD[k]=0; CH_T[k]=0; }
        for(int i=i0;i<i1;i++){ u64 x=a->c[i].a, y=a->c[i].b, z=sa[i];
            for(int j=i+1;j<la;j++){ CH_AC[i+j]+=(u128)x*a->c[j].a;
                                     CH_BD[i+j]+=(u128)y*a->c[j].b;
                                     CH_T [i+j]+=(u128)z*sa[j]; } }
        if(lo<=hi) for(int k=lo;k<=hi;k++){
            u64 cr=redc(CH_AC[k]+(u128)S_INT*CH_BD[k]);
            u64 ci=redc(CH_T[k]-CH_AC[k]-CH_BD[k]);
            CH_RA[k]=am(CH_RA[k], am(cr,cr));        /* 2 * cross */
            CH_RB[k]=am(CH_RB[k], am(ci,ci));
        }
    }
    /* diagonals: one term each, reduce immediately */
    for(int i=0;i<la;i++){ u64 x=a->c[i].a, y=a->c[i].b, z=sa[i];
        u128 xx=(u128)x*x, yy=(u128)y*y, zz=(u128)z*z;
        CH_RA[2*i]=am(CH_RA[2*i], redc(xx+(u128)S_INT*yy));
        CH_RB[2*i]=am(CH_RB[2*i], redc(zz-xx-yy));
    }
    lz_fold_reduced(r,L,m,K);
}
static void lz_mulmod(poly*r,const poly*a,const poly*b,const poly*m){
    if(a->len==0||b->len==0){ r->len=0; return; }
    int la=a->len, lb=b->len, L=la+lb-1;
    if(lz_terms(la,lb,m->len-1) > LZ_K){ lz_mulmod_chunked(r,a,b,m,LZ_K); return; }
    u128 AC[2*CAP],BD[2*CAP],T[2*CAP]; u64 sa[CAP],sb[CAP];
    for(int k=0;k<L;k++){ AC[k]=BD[k]=T[k]=0; }
    for(int i=0;i<la;i++) sa[i]=a->c[i].a+a->c[i].b;
    for(int j=0;j<lb;j++) sb[j]=b->c[j].a+b->c[j].b;
    for(int i=0;i<la;i++){ u64 x=a->c[i].a, y=a->c[i].b, z=sa[i];
        for(int j=0;j<lb;j++){ AC[i+j]+=(u128)x*b->c[j].a; BD[i+j]+=(u128)y*b->c[j].b; T[i+j]+=(u128)z*sb[j]; } }
    lz_finish(r,AC,BD,T,L,m);
}
static void lz_sqrmod(poly*r,const poly*a,const poly*m){
    if(a->len==0){ r->len=0; return; }
    int la=a->len, L=2*la-1;
    if(lz_terms(la,la,m->len-1) > LZ_K){ lz_sqrmod_chunked(r,a,m,LZ_K); return; }
    u128 AC[2*CAP],BD[2*CAP],T[2*CAP]; u64 sa[CAP];
    for(int k=0;k<L;k++){ AC[k]=BD[k]=T[k]=0; }
    for(int i=0;i<la;i++) sa[i]=a->c[i].a+a->c[i].b;
    for(int i=0;i<la;i++){ u64 x=a->c[i].a, y=a->c[i].b, z=sa[i];
        for(int j=i+1;j<la;j++){ AC[i+j]+=(u128)x*a->c[j].a; BD[i+j]+=(u128)y*a->c[j].b; T[i+j]+=(u128)z*sa[j]; } }
    for(int k=0;k<L;k++){ AC[k]<<=1; BD[k]<<=1; T[k]<<=1; }
    for(int i=0;i<la;i++){ u64 x=a->c[i].a, y=a->c[i].b, z=sa[i];
        AC[2*i]+=(u128)x*x; BD[2*i]+=(u128)y*y; T[2*i]+=(u128)z*z; }
    lz_finish(r,AC,BD,T,L,m);
}
static void psqr_mod(poly*r,const poly*a,const poly*m){ S_CNT++;
    if(LAZY_OK){ lz_sqrmod(r,a,m); return; } poly t; psqr(&t,a); pmod_monic(r,&t,m); }
static void pmul_mod(poly*r,const poly*a,const poly*b,const poly*m){ M_CNT++;
    if(LAZY_OK){ lz_mulmod(r,a,b,m); return; } poly t; pmul(&t,a,b); pmod_monic(r,&t,m); }
static void pgcd(poly*g,const poly*A,const poly*B){ G_CNT++; poly a,b,t; pset(&a,A);pset(&b,B);pnorm(&a);pnorm(&b);
    while(b.len>0){ poly r; pdivrem(0,&r,&a,&b); pset(&a,&b); pset(&b,&r); }
    /* make monic */
    if(a.len>0){ fp2 inv=f2inv(a.c[a.len-1]); for(int i=0;i<a.len;i++)a.c[i]=f2m(a.c[i],inv);} pset(g,&a); }
static void pderiv(poly*r,const poly*a){ if(a->len<=1){r->len=0;return;} r->len=a->len-1;
    for(int i=1;i<a->len;i++){ fp2 m=FZ; for(int k=0;k<i;k++) m=f2a(m,a->c[i]); r->c[i-1]=m; } pnorm(r); }
/* base^e mod m, e up to ~2^88 (u128) */
long RM_EXP=0; long TOR_CALLS=0; long CH_CALLS=0;
long TOR_FB_DEEP=0; long TOR_FB_ATT=0; long TOR_NODES=0; long S_CNT=0,M_CNT=0,G_CNT=0,I_CNT=0;
static void ppowmod(poly*r,const poly*base,u128 e,const poly*m){ RM_EXP++;
    poly result; result.len=1; result.c[0]=FONE; poly b; pset(&b,base);
    while(e){
        if(e&1) pmul_mod(&result,&result,&b,m);
        psqr_mod(&b,&b,m);
        e>>=1;
    }
    pset(r,&result);
}
/* xorshift rng */
static u64 RNG=0x243f6a8885a308d3ULL;
static u64 rnd(){ RNG^=RNG<<13; RNG^=RNG>>7; RNG^=RNG<<17; return RNG; }
static fp2 rndfp2(){ return (fp2){ tomont(rnd()%P), tomont(rnd()%P) }; }
/* recursive split of squarefree g (all roots in F_{p^2}) -> append roots */
static u128 HALFQ; /* (p^2-1)/2 */
static void split(const poly*g, fp2*out, int*n){
    if(g->len<=1) return;
    if(g->len==2){ /* linear c1 U + c0 -> root = -c0/c1 */
        fp2 r=f2m(g->c[0], f2inv(g->c[1])); r.a=(r.a?P-r.a:0); r.b=(r.b?P-r.b:0);
        out[(*n)++]=r; return; }
    poly a,h,one,gg,q,rem;
    one.len=1; one.c[0]=FONE;
    for(;;){
        int dg=g->len-1; a.len=dg; for(int i=0;i<dg;i++)a.c[i]=rndfp2(); pnorm(&a);
        if(a.len==0) continue;
        ppowmod(&h,&a,HALFQ,g);
        poly hm; pset(&hm,&h);  /* already reduced mod g */
        poly hh; pset(&hh,&hm); /* h-1 */
        if(hh.len==0){ hh.len=1; hh.c[0]=f2s(FZ,FONE); }
        else hh.c[0]=f2s(hh.c[0],FONE);
        pnorm(&hh);
        pgcd(&gg,g,&hh);
        if(gg.len-1>=1 && gg.len-1<=g->len-2){
            pdivrem(&q,&rem,g,&gg);           /* g/gg */
            split(&gg,out,n); split(&q,out,n); return;
        }
    }
}

/* ---------- F_{p^2} element exponentiation + m-th roots of unity ---------- */
static fp2 f2pow(fp2 b,u128 e){ fp2 r=FONE; while(e){ if(e&1)r=f2m(r,b); b=f2m(b,b); e>>=1;} return r; }
static int MW_M=0; static u128 EMW; static fp2 ZK[1024]; static int USE_QUAD=0; static u64 INV2;
int TOR_A=0, TOR_D=0; u64 TOR_F=1; static fp2 TOR_ZETA;
static fp2 ZT[1<<12];   /* ZT[k] = TOR_ZETA^k, k < 2^TOR_D */
static void mw_setup(int m){
    MW_M=m; EMW=(((u128)P*P)-1)/m;
    for(;;){ fp2 g={tomont(rnd()%P),tomont(rnd()%P)}; fp2 z=f2pow(g,EMW);
        int ok=1;
        if(m%2==0){ fp2 t=f2pow(z,m/2); if(t.a==FONE.a&&t.b==FONE.b) ok=0; }
        if(ok&&m%3==0){ fp2 t=f2pow(z,m/3); if(t.a==FONE.a&&t.b==FONE.b) ok=0; }
        if(!ok) continue;
        ZK[0]=FONE; for(int k=1;k<m;k++) ZK[k]=f2m(ZK[k-1],z); return; }
}
/* ---- F_p / F_{p^2} square roots (p = 3 mod 4) ---- */
static int fp_issq(u64 x){ return fp_pow(x,(P-1)/2)==Rmod; }
static u64 fp_sqrt(u64 x){ return fp_pow(x,(P+1)/4); }
static fp2 fp2_sqrt(fp2 x){ SQ_CNT++;
    u64 A=x.a,B=x.b;
    if(B==0){ if(fp_issq(A)) return (fp2){fp_sqrt(A),0};
              u64 As=mm(A,fp_inv(Smont)); return (fp2){0,fp_sqrt(As)}; }
    u64 D=sm(mm(A,A),mm(Smont,mm(B,B)));
    u64 r=fp_sqrt(D);
    u64 u2=mm(am(A,r),INV2); if(!fp_issq(u2)) u2=mm(sm(A,r),INV2);
    u64 u=fp_sqrt(u2); u64 twou=am(u,u); u64 v=mm(B,fp_inv(twou));
    return (fp2){u,v};
}
/* =======================================================================
   Closed-form roots of Phi_2 (cubic) and Phi_3 (quartic) over F_{p^2}.
   For supersingular j all l+1 neighbours lie in F_{p^2}, so every square
   root and cube root taken below exists.  Requires p = 3 mod 4 (fp2_sqrt).
   Gated by CLOSED_OK; CLAW_CLOSED=0 disables.  Falls back by returning -1.
   ======================================================================= */
#define CR_MAX 6561                /* cap on 3^e table (e <= 8) */
static int  CLOSED_OK=0;
static fp2  OMEGA;                 /* primitive cube root of unity */
static u128 CR_K;                  /* 3^{-1} mod t, where q-1 = 3^e * t */
static int  CR_E=0, CR_N=1;        /* e and 3^e */
static fp2  CR_G[CR_MAX];          /* g^i, g a generator of the 3-Sylow */
static u64  INV3,INV4,INV8,INV16,INV27,INV256;
long CF_C2=0, CF_C3=0, CF_DEFL=0, CF_FB=0;
long CF_R_CBRT=0, CF_R_VERIFY=0, CF_R_DUP=0, CF_R_OTHER=0;
long SQ_CNT=0, CB_CNT=0;                 /* fp2_sqrt / fp2_cbrt calls */
long CF_HP2=0, CF_HP3=0, CF_DEFL2=0, CF_DEFL3=0, CF_FB2=0, CF_FB3=0;

static inline fp2 f2neg(fp2 x){ return (fp2){x.a?P-x.a:0, x.b?P-x.b:0}; }
static inline fp2 f2sc(fp2 x,u64 c){ return (fp2){mm(x.a,c), mm(x.b,c)}; }
static inline fp2 f2tri(fp2 x){ return f2a(f2a(x,x),x); }          /* 3x */
static inline fp2 f2dbl(fp2 x){ return f2a(x,x); }                 /* 2x */
static inline int f2eq(fp2 x,fp2 y){ return x.a==y.a && x.b==y.b; }

/* cube root of a cube x; returns 0 on failure */
static int fp2_cbrt(fp2 *out, fp2 x){ CB_CNT++;
    if(f2z(x)){ *out=FZ; return 1; }
    fp2 r=f2pow(x,CR_K);
    if(CR_E==1){ *out=r; return 1; }
    fp2 r3=f2m(f2m(r,r),r);
    fp2 err=f2m(r3,f2inv(x));                  /* lies in the 3-Sylow subgroup */
    fp2 ei=f2inv(err);
    int m=-1;
    for(int i=0;i<CR_N;i++) if(f2eq(CR_G[i],ei)){ m=i; break; }
    if(m<0 || (m%3)) return 0;
    *out=f2m(r,CR_G[m/3]);
    return 1;
}
/* roots of U^3 + a2 U^2 + a1 U + a0 (Cardano). returns count, or -1 */
static int cf_cubic(fp2 a2,fp2 a1,fp2 a0,fp2*out){
    fp2 h=f2sc(a2,INV3);
    fp2 a2s=f2m(a2,a2), a2c=f2m(a2s,a2);
    fp2 Pp=f2s(a1, f2sc(a2s,INV3));                               /* P = a1 - a2^2/3 */
    fp2 Qq=f2s(a0, f2sc(f2m(a1,a2),INV3));
    Qq=f2a(Qq, f2sc(f2dbl(a2c),INV27));                           /* Q = a0 - a1a2/3 + 2a2^3/27 */
    if(f2z(Pp) && f2z(Qq)){ out[0]=f2neg(h); return 1; }          /* triple root */
    fp2 Qh=f2sc(Qq,INV2), Ph=f2sc(Pp,INV3);
    fp2 Delta=f2a(f2m(Qh,Qh), f2m(f2m(Ph,Ph),Ph));                /* (Q/2)^2 + (P/3)^3 */
    fp2 sig=fp2_sqrt(Delta);
    fp2 w=f2a(f2neg(Qh),sig);
    if(f2z(w)) w=f2s(f2neg(Qh),sig);
    fp2 u; if(!fp2_cbrt(&u,w)) return -1;
    if(f2z(u) && !f2z(Pp)) return -1;
    /* v_k = -P/(3 u_k) with u_k = u*omega^k, so v_k = v_0 * omega^{-k}:
       one inversion instead of three (omega^{-1} = omega^2). */
    int haveP = !f2z(Pp);
    fp2 v0=FZ;
    if(haveP){ if(f2z(u)) return -1; v0=f2neg(f2m(Pp, f2inv(f2tri(u)))); }
    fp2 wk=FONE, vk=v0, wi=f2m(OMEGA,OMEGA);
    for(int k=0;k<3;k++){
        fp2 uk=f2m(u,wk);
        out[k]=f2s(f2a(uk, haveP?vk:FZ), h);
        wk=f2m(wk,OMEGA); if(haveP) vk=f2m(vk,wi);
    }
    return 3;
}
/* roots of U^4 + c3 U^3 + c2 U^2 + c1 U + c0 (Ferrari). returns count, or -1 */
static int cf_quartic(fp2 c3,fp2 c2,fp2 c1,fp2 c0,fp2*out){
    fp2 h=f2sc(c3,INV4);
    fp2 c3s=f2m(c3,c3), c3c=f2m(c3s,c3), c3q=f2m(c3c,c3);
    fp2 A=f2s(c2, f2sc(f2tri(c3s),INV8));                         /* a = c2 - 3c3^2/8 */
    fp2 Bb=f2s(c1, f2sc(f2m(c2,c3),INV2));
    Bb=f2a(Bb, f2sc(c3c,INV8));                                   /* b = c1 - c2c3/2 + c3^3/8 */
    fp2 Cc=f2s(c0, f2sc(f2m(c1,c3),INV4));
    Cc=f2a(Cc, f2sc(f2m(c2,c3s),INV16));
    Cc=f2s(Cc, f2sc(f2tri(c3q),INV256));                          /* c = ... - 3c3^4/256 */
    if(f2z(Bb)){                                                  /* biquadratic */
        fp2 d=f2s(f2m(A,A), f2dbl(f2dbl(Cc)));                    /* a^2 - 4c */
        fp2 sq=fp2_sqrt(d);
        fp2 z1=f2sc(f2a(f2neg(A),sq),INV2), z2=f2sc(f2s(f2neg(A),sq),INV2);
        fp2 y1=fp2_sqrt(z1), y2=fp2_sqrt(z2);
        out[0]=f2s(y1,h); out[1]=f2s(f2neg(y1),h);
        out[2]=f2s(y2,h); out[3]=f2s(f2neg(y2),h);
        return 4;
    }
    fp2 r1=f2s(f2sc(f2m(A,A),INV4), Cc);                          /* a^2/4 - c */
    fp2 r0=f2neg(f2sc(f2m(Bb,Bb),INV8));                          /* -b^2/8 */
    fp2 mr[3]; int nm=cf_cubic(A,r1,r0,mr);
    if(nm<0) return -1;
    fp2 mv=FZ; int got=0;
    for(int i=0;i<nm;i++) if(!f2z(mr[i])){ mv=mr[i]; got=1; break; }
    if(!got) return -1;
    fp2 S=fp2_sqrt(f2dbl(mv));
    if(f2z(S)) return -1;
    fp2 bb=f2m(Bb, f2inv(f2dbl(S)));        /* b/(2S): one inversion for both signs */
    int n=0;
    for(int sg=0; sg<2; sg++){
        fp2 Sp = sg ? f2neg(S) : S;
        fp2 Ck=f2a(f2sc(A,INV2), mv);
        /* b/(2S') = -b/(2S) when S' = -S */
        Ck = sg ? f2a(Ck,bb) : f2s(Ck,bb);                        /* a/2 + m - b/(2S') */
        fp2 d=f2s(f2m(Sp,Sp), f2dbl(f2dbl(Ck)));
        fp2 sq=fp2_sqrt(d);
        out[n++]=f2s(f2sc(f2a(f2neg(Sp),sq),INV2),h);
        out[n++]=f2s(f2sc(f2s(f2neg(Sp),sq),INV2),h);
    }
    return n;
}
/* synthetic division of monic F (deg d, F[d]=1) by (U - r); Q monic deg d-1.
   returns 1 iff the remainder vanishes (i.e. r really is a root) */
static int cf_deflate(const fp2*F,int d,fp2 r,fp2*Q){
    Q[d-1]=FONE;
    for(int i=d-1;i>=1;i--) Q[i-1]=f2a(F[i], f2m(r,Q[i]));
    return f2z(f2a(F[0], f2m(r,Q[0])));
}
/* Full distinct root set of Phi_l(j,U) for l in {2,3}, including the parent.
   Returns the count, or -1 to tell the caller to use the general path. */
int roots_closed(const u64*fa,const u64*fb,int deg,int l,
                 int have_parent,u64 pja,u64 pjb,u64*outa,u64*outb){
    if(!CLOSED_OK) return -1;
    if(!(l==2||l==3) || deg!=l+1) return -1;
    fp2 F[5];
    for(int k=0;k<=deg;k++) F[k]=(fp2){tomont(fa[k]),tomont(fb[k])};
    if(f2z(F[deg])) return -1;
    if(!f2eq(F[deg],FONE)){                      /* force monic (do not assume) */
        fp2 ic=f2inv(F[deg]);
        for(int k=0;k<=deg;k++) F[k]=f2m(F[k],ic);
    }
    fp2 rts[5]; int n=0, deflated=0;
    if(have_parent){
        if(l==2) CF_HP2++; else CF_HP3++;
        fp2 par=(fp2){tomont(pja),tomont(pjb)};
        fp2 Q[5];
        if(cf_deflate(F,deg,par,Q)){
            int m = (deg==3) ? -2 : cf_cubic(Q[2],Q[1],Q[0],rts);
            if(m==-2){                            /* deg 3 -> quadratic in Q */
                fp2 d=f2s(f2m(Q[1],Q[1]), f2dbl(f2dbl(Q[0])));
                fp2 sq=fp2_sqrt(d);
                rts[0]=f2sc(f2a(f2neg(Q[1]),sq),INV2);
                rts[1]=f2sc(f2s(f2neg(Q[1]),sq),INV2);
                m=2;
            }
            if(m<0){ CF_R_CBRT++; if(l==2)CF_FB2++;else CF_FB3++; return -1; }
            n=m; rts[n++]=par; deflated=1; CF_DEFL++;
            if(l==2) CF_DEFL2++; else CF_DEFL3++;
        }
    }
    if(!deflated){
        int m = (deg==3) ? cf_cubic(F[2],F[1],F[0],rts)
                         : cf_quartic(F[3],F[2],F[1],F[0],rts);
        if(m<0){ CF_R_CBRT++; if(l==2)CF_FB2++;else CF_FB3++; return -1; }
        n=m;
    }
    /* verify every root by Horner on the monic F */
    for(int i=0;i<n;i++){
        fp2 v=F[deg];
        for(int k=deg-1;k>=0;k--) v=f2a(f2m(v,rts[i]),F[k]);
        if(!f2z(v)){ CF_R_VERIFY++; if(l==2)CF_FB2++;else CF_FB3++; return -1; }
    }
    /* dedupe */
    fp2 d[5]; int nd=0;
    for(int i=0;i<n;i++){ int dup=0;
        for(int k=0;k<nd;k++) if(f2eq(d[k],rts[i])){ dup=1; break; }
        if(!dup) d[nd++]=rts[i]; }
    /* a completely split squarefree Phi_l has exactly deg distinct roots;
       anything else (repeated roots) goes to the general path */
    if(nd!=deg){ CF_R_DUP++; if(l==2)CF_FB2++;else CF_FB3++; return -1; }
    for(int i=0;i<nd;i++){ outa[i]=frommont(d[i].a); outb[i]=frommont(d[i].b); }
    if(l==2) CF_C2++; else CF_C3++;
    return nd;
}
static void closed_init(void){
    CLOSED_OK=0;
    const char*e0=getenv("CLAW_CLOSED"); if(e0&&e0[0]=='0') return;
    if((P%4)!=3 || P<=3) return;
    INV3=fp_inv(tomont(3));   INV4=fp_inv(tomont(4));
    INV8=fp_inv(tomont(8));   INV16=fp_inv(tomont(16));
    INV27=fp_inv(tomont(27)); INV256=fp_inv(tomont(256));
    /* omega = (-1 + sqrt(-3))/2 */
    fp2 n3=f2neg((fp2){tomont(3),0});
    fp2 sq=fp2_sqrt(n3);
    OMEGA=f2sc(f2a(f2neg(FONE),sq),INV2);
    fp2 o3=f2m(f2m(OMEGA,OMEGA),OMEGA);
    if(!f2eq(o3,FONE) || f2eq(OMEGA,FONE)) return;
    /* q-1 = 3^e * t,  k = 3^{-1} mod t */
    u128 q1=((u128)P*P)-1, t=q1; int e=0;
    while(t%3==0){ t/=3; e++; }
    if(e<1) return;
    CR_E=e; CR_N=1; for(int i=0;i<e;i++) CR_N*=3;
    if(CR_N>CR_MAX) return;
    CR_K = (t%3==1) ? (2*t+1)/3 : (t+1)/3;
    if(e>=2){                                  /* need the 3-Sylow generator table */
        u128 ec=q1/3; fp2 g; int ok=0;
        for(int tr=0; tr<200 && !ok; tr++){
            fp2 z={tomont(rnd()%P),tomont(rnd()%P)};
            if(f2z(z)) continue;
            if(f2eq(f2pow(z,ec),FONE)) continue;   /* need a non-cube */
            g=f2pow(z,t); ok=1;
        }
        if(!ok) return;
        CR_G[0]=FONE; for(int i=1;i<CR_N;i++) CR_G[i]=f2m(CR_G[i-1],g);
        if(!f2eq(f2m(CR_G[CR_N-1],g),FONE)) return;   /* g must have order 3^e */
    }
    CLOSED_OK=1;
}
/* multiway split of squarefree g (all roots in F_{p^2}); append roots */
static void split(const poly*, fp2*, int*);   /* fwd: binary fallback */
static int is_pow2_(int m){ return m && !(m&(m-1)); }
static int ilog2_(int m){ int t=0; while(m>1){m>>=1;t++;} return t; }
/* small nonnegative power x^c mod m */
static void psmallpow(poly*r,const poly*x,int c,const poly*m){
    poly res; res.len=1; res.c[0]=FONE; poly b; pset(&b,x); poly tmp;
    (void)tmp; int first=1;
    while(c){ if(c&1){ if(first){ pset(&res,&b); first=0; } else pmul_mod(&res,&res,&b,m); }
              c>>=1; if(c) psqr_mod(&b,&b,m); }
    pset(r,&res);
}
/* h = g^{(p^2-1)/2^t} mod m, exploiting p=f*2^a-1 via a positive addition chain.
   Y_a=g^{2^a-1} (binary Itoh-Tsujii), Z=Y_a^f*g^{f-2}=g^{p-1}, h=(Z^f)^{2^{a-t}}. */
static void charexp_addchain(poly*h,const poly*g,const poly*m,int t){
    CH_CALLS++;
    int a=TOR_A; poly Y; pset(&Y,g); int acc=1; poly w;
    int hb=0; for(int i=31;i>=0;i--) if((a>>i)&1){hb=i;break;}
    for(int i=hb-1;i>=0;i--){
        pset(&w,&Y); for(int sq=0;sq<acc;sq++) psqr_mod(&w,&w,m);
        pmul_mod(&Y,&w,&Y,m); acc*=2;
        if((a>>i)&1){ psqr_mod(&w,&Y,m); pmul_mod(&Y,&w,g,m); acc+=1; }
    }
    poly Z;
    if(TOR_F==3){ poly y2; psqr_mod(&y2,&Y,m); poly y3; pmul_mod(&y3,&y2,&Y,m); pmul_mod(&Z,&y3,g,m); }
    else { poly Yf,gf2; psmallpow(&Yf,&Y,(int)TOR_F,m); psmallpow(&gf2,g,(int)TOR_F-2,m); pmul_mod(&Z,&Yf,&gf2,m); }
    poly hh;
    if(TOR_F==3){ poly z2; psqr_mod(&z2,&Z,m); pmul_mod(&hh,&z2,&Z,m); }
    else psmallpow(&hh,&Z,(int)TOR_F,m);
    for(int sq=0;sq<a-t;sq++) psqr_mod(&hh,&hh,m);
    pset(h,&hh);
}
static void split_mw(const poly*g, fp2*out, int*n){
    if(g->len<=1) return;
    if(g->len==2){ fp2 r=f2m(g->c[0],f2inv(g->c[1])); r.a=(r.a?P-r.a:0); r.b=(r.b?P-r.b:0); out[(*n)++]=r; return; }
    if(USE_QUAD && g->len==3){ fp2 ic=f2inv(g->c[2]); fp2 b=f2m(g->c[1],ic), c=f2m(g->c[0],ic);
        fp2 Delta=f2s(f2m(b,b), f2a(f2a(c,c),f2a(c,c))); fp2 sq=fp2_sqrt(Delta);
        fp2 nb={b.a?P-b.a:0,b.b?P-b.b:0}; fp2 i2={INV2,0};
        out[(*n)++]=f2m(f2a(nb,sq),i2); out[(*n)++]=f2m(f2s(nb,sq),i2); return; }
    int tries=0;
    for(;;){
        if(++tries>24){ split(g,out,n); return; }         /* fallback to binary */
        int dg=g->len-1; poly a; a.len=dg; for(int i=0;i<dg;i++)a.c[i]=rndfp2(); pnorm(&a);
        if(a.len==0) continue;
        poly h; poly rem;
        static int USE_CHAIN=-1; if(USE_CHAIN<0){ const char*e=getenv("CLAW_CHAIN"); USE_CHAIN=(e&&e[0]=='0')?0:1; }
        if(USE_CHAIN && is_pow2_(MW_M) && TOR_A>=ilog2_(MW_M) && TOR_F>=3 && TOR_F<4096) charexp_addchain(&h,&a,g,ilog2_(MW_M));
        else ppowmod(&h,&a,EMW,g);
        poly hh; pset(&hh,&h);
        poly acc; acc.len=1; acc.c[0]=FONE; int captured=0, progressed=0;
        for(int k=0;k<MW_M;k++){
            poly hk; pset(&hk,&hh);
            if(hk.len==0){ hk.len=1; hk.c[0]=f2s(FZ,ZK[k]); } else hk.c[0]=f2s(hk.c[0],ZK[k]);
            pnorm(&hk);
            poly gk; pgcd(&gk,g,&hk);
            int dk=gk.len-1;
            if(dk>=1){ if(dk==g->len-1){ progressed=0; break; }  /* all in one class: retry */
                split_mw(&gk,out,n); captured+=dk; progressed=1;
                poly t; pmul(&t,&acc,&gk); pset(&acc,&t); }
        }
        if(!progressed) continue;
        if(captured < g->len-1){ poly q,r2; pdivrem(&q,&r2,g,&acc); if(q.len-1>=1) split_mw(&q,out,n); }
        return;
    }
}

int RM_MW=0; static int TORUS_FAMILY;
void roots_mont_init(u64 p,u64 s){ P=p; u64 inv=p; for(int i=0;i<6;i++)inv*=2-p*inv; NP=(u64)(-inv);
    Rmod=(u64)(((u128)1<<64)%p); R2=(u64)(((u128)Rmod*Rmod)%p); FONE=(fp2){Rmod,0}; Smont=tomont(s);
    S_INT=s%p; lz_setup_K();
    LAZY_OK = (LZ_K>=2) && !(getenv("CLAW_LAZY")&&getenv("CLAW_LAZY")[0]=='0');
    if(getenv("CLAW_LZSTATS")) fprintf(stderr,
        "[lz] p=%llu s=%llu LZ_K=%d LAZY_OK=%d (terms needed for dV=32: %d)\n",
        (unsigned long long)P,(unsigned long long)S_INT,LZ_K,LAZY_OK,lz_terms(33,33,32));
    HALFQ=(((u128)p*p)-1)/2; INV2=fp_inv(tomont(2));
    { u128 pp1=(u128)P+1; int aa=0; u128 tt=pp1; while(!(tt&1)){aa++;tt>>=1;} TOR_A=aa; TOR_F=(u64)tt;
      TOR_D=(aa<12)?aa:12; TORUS_FAMILY=(aa>=16 && TOR_F<256 && (P%4)==3);
      if(TOR_D>=1){ u128 expz=(((u128)P*P)-1)>>TOR_D;
        for(;;){ fp2 gg={tomont(rnd()%P),tomont(rnd()%P)}; fp2 z=f2pow(gg,expz);
          fp2 chk=f2pow(z,(u128)1<<(TOR_D-1)); if(!(chk.a==FONE.a&&chk.b==FONE.b)){ TOR_ZETA=z; break; } }
        ZT[0]=FONE; for(int k=1;k<(1<<TOR_D);k++) ZT[k]=f2m(ZT[k-1],TOR_ZETA); } }
    { u128 e=((u128)p*p)-1; int v=0; while(!(e&1)){v++;e>>=1;} int kk=(v<2)?v:2; int m=1<<kk; RM_MW=(m>=4)?m:0;   /* default split width m=4 */
      /* CLAW_MW=<power of 2> overrides the split width (must divide p^2-1) */
      { const char*e=getenv("CLAW_MW"); if(e){ int mm=atoi(e);
          if(mm>=4 && (mm&(mm-1))==0 && mm<=1024 && (1<<v)>=mm) RM_MW=mm; } }
      /* CLAW_BINARY=1 forces plain binary (Cantor-Zassenhaus) splitting:
         RM_MW<4 makes roots_mont_auto fall through to roots_mont, which has
         neither the m-way character split nor the quadratic finish. */
      { const char*e=getenv("CLAW_BINARY"); if(e&&e[0]=='1') RM_MW=0; }
      if(RM_MW) mw_setup(RM_MW); }
    closed_init(); }
/* ---- lazy-path self test -------------------------------------------------
   Montgomery-only init (skips the torus / m-th-root-of-unity setup, which
   requires s to be a non-square and would otherwise spin).  Compares the
   lazy path against the eager path bit-for-bit. */
void rm_lazy_test_init(u64 p,u64 s){
    P=p; u64 inv=p; for(int i=0;i<6;i++)inv*=2-p*inv; NP=(u64)(-inv);
    Rmod=(u64)(((u128)1<<64)%p); R2=(u64)(((u128)Rmod*Rmod)%p);
    FONE=(fp2){Rmod,0}; Smont=tomont(s%p); S_INT=s%p;
    lz_setup_K(); LAZY_OK=(LZ_K>=2);
}
static int poly_eq(const poly*x,const poly*y){
    if(x->len!=y->len) return 0;
    for(int i=0;i<x->len;i++) if(x->c[i].a!=y->c[i].a||x->c[i].b!=y->c[i].b) return 0;
    return 1;
}
int rm_lazy_selftest(int dmax,int reps,int worst){
    if(LZ_K<2) return -1;              /* lazy not applicable: eager-only p */
    int bad=0; int save=LAZY_OK;
    for(int rep=0;rep<reps;rep++) for(int d=3; d<=dmax; d++){
        poly a,b,m; a.len=d; b.len=d; m.len=d+1;
        for(int i=0;i<d;i++){
            a.c[i] = worst ? (fp2){P-1,P-1} : rndfp2();
            b.c[i] = worst ? (fp2){P-1,P-1} : rndfp2();
            m.c[i] = worst ? (fp2){P-1,P-1} : rndfp2();
        }
        m.c[d]=FONE;                               /* monic modulus */
        pnorm(&a); pnorm(&b);
        if(a.len==0||b.len==0) continue;
        poly r1,r2;
        LAZY_OK=1; pmul_mod(&r1,&a,&b,&m);
        LAZY_OK=0; pmul_mod(&r2,&a,&b,&m);
        if(!poly_eq(&r1,&r2)) bad++;
        LAZY_OK=1; psqr_mod(&r1,&a,&m);
        LAZY_OK=0; psqr_mod(&r2,&a,&m);
        if(!poly_eq(&r1,&r2)) bad++;
    }
    LAZY_OK=save; return bad;
}
int roots_mont_lzk(void){ return LZ_K; }
int roots_mont_lazy_ok(void){ return LAZY_OK; }
/* ---- micro-timings of the primitive operations (for gs.c) ----------------
   psqr_mod / pmul_mod honour LAZY_OK, so CLAW_LAZY=0 is reflected here. */
#include <time.h>
static double rm_now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec + 1e-9*t.tv_nsec; }
void rm_micro_times(int dV,double*t_sq,double*t_mul,double*t_gcd,double*t_inv){
    poly a,b,m,r,g;
    a.len=dV; b.len=dV; m.len=dV+1;
    for(int i=0;i<dV;i++){ a.c[i]=rndfp2(); b.c[i]=rndfp2(); m.c[i]=rndfp2(); }
    m.c[dV]=FONE;                                  /* monic modulus */
    pnorm(&a); pnorm(&b);
    fp2 x=rndfp2();
    double best;
#define TIME_OP(DST,OP)                                                      \
    { double c0=rm_now(); OP; double per=rm_now()-c0;                        \
      int R=(int)(0.05/(per>0?per:1e-9)); if(R<10)R=10; if(R>2000000)R=2000000; \
      best=1e18;                                                             \
      for(int pass=0;pass<3;pass++){ double t0=rm_now();                     \
          for(int i=0;i<R;i++){ OP; }                                        \
          double dt=(rm_now()-t0)/R; if(dt<best) best=dt; }                   \
      DST=best*1e6; }
    TIME_OP(*t_sq , psqr_mod(&r,&a,&m))
    TIME_OP(*t_mul, pmul_mod(&r,&a,&b,&m))
    TIME_OP(*t_gcd, pgcd(&g,&a,&b))
    TIME_OP(*t_inv, x=f2inv(x))
#undef TIME_OP
    if(x.a==0xdeadbeef) printf(" ");            /* keep x live */
}

int roots_mont(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb){
    poly f; f.len=deg+1; for(int k=0;k<=deg;k++) f.c[k]=(fp2){tomont(fa[k]),tomont(fb[k])};
    pnorm(&f);
    if(f.len<=1) return 0;
    /* make monic */
    fp2 lc=f2inv(f.c[f.len-1]); for(int i=0;i<f.len;i++)f.c[i]=f2m(f.c[i],lc);
    /* radical = f / gcd(f, f') */
    poly fp,g,rad,q,rem; pderiv(&fp,&f);
    if(fp.len==0){ pset(&rad,&f); }
    else { pgcd(&g,&f,&fp); if(g.len<=1) pset(&rad,&f); else { pdivrem(&q,&rem,&f,&g); pset(&rad,&q);
        fp2 inv=f2inv(rad.c[rad.len-1]); for(int i=0;i<rad.len;i++)rad.c[i]=f2m(rad.c[i],inv);} }
    fp2 rts[64]; int n=0; split(&rad,rts,&n);
    for(int i=0;i<n;i++){ outa[i]=frommont(rts[i].a); outb[i]=frommont(rts[i].b); }
    return n;
}

static int roots_mont_mw_body(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb);
int roots_mont_mw(const u64*fa,const u64*fb,int deg,int m,u64*outa,u64*outb){
    USE_QUAD=0; if(MW_M!=m) mw_setup(m); return roots_mont_mw_body(fa,fb,deg,outa,outb);
}
static int roots_mont_mw_body(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb){
    poly f; f.len=deg+1; for(int k=0;k<=deg;k++) f.c[k]=(fp2){tomont(fa[k]),tomont(fb[k])}; pnorm(&f);
    if(f.len<=1) return 0;
    fp2 lc=f2inv(f.c[f.len-1]); for(int i=0;i<f.len;i++)f.c[i]=f2m(f.c[i],lc);
    poly fp,g,rad,q,rem; pderiv(&fp,&f);
    if(fp.len==0){ pset(&rad,&f); }
    else { pgcd(&g,&f,&fp); if(g.len<=1) pset(&rad,&f); else { pdivrem(&q,&rem,&f,&g); pset(&rad,&q);
        fp2 inv=f2inv(rad.c[rad.len-1]); for(int i=0;i<rad.len;i++)rad.c[i]=f2m(rad.c[i],inv);} }
    fp2 rts[64]; int n=0; split_mw(&rad,rts,&n);
    for(int i=0;i<n;i++){ outa[i]=frommont(rts[i].a); outb[i]=frommont(rts[i].b); }
    return n;
}

/* TORUS_FAMILY: set at init: TOR_A>=16, TOR_F<256, p=3 mod 4 */
static int rm_default(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb){
    if(RM_MW>=4){ if(P%4==3) return roots_mont_mwq(fa,fb,deg,RM_MW,outa,outb);
                  return roots_mont_mw(fa,fb,deg,RM_MW,outa,outb); }
    return roots_mont(fa,fb,deg,outa,outb);
}
int roots_mont_auto(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb){
    static int WANT_TORUS=-1;
    if(WANT_TORUS<0){ const char*e=getenv("CLAW_TORUS"); WANT_TORUS=(e&&e[0]=='1')?1:0; }
    /* opt-in torus (fastest for p=f*2^a-1) */
    if(WANT_TORUS && TORUS_FAMILY)
        return roots_mont_torus(fa,fb,deg,outa,outb);
    /* DEFAULT: mwq + addition-chain character exponentiation
       (chain auto-applies in split_mw when p=f*2^a-1 with small f; binary otherwise) */
    if(RM_MW>=4){ if(P%4==3) return roots_mont_mwq(fa,fb,deg,RM_MW,outa,outb);
                  return roots_mont_mw(fa,fb,deg,RM_MW,outa,outb); }
    return roots_mont(fa,fb,deg,outa,outb);
}
int roots_mont_mwq(const u64*fa,const u64*fb,int deg,int m,u64*outa,u64*outb){
    USE_QUAD=1; if(MW_M!=m) mw_setup(m);
    int r=roots_mont_mw_body(fa,fb,deg,outa,outb); USE_QUAD=0; return r;
}

/* ---------- Trace-descent root-finder (F_{p^2} -> F_p) ----------
   s = g + g^p (relative trace) has s(r_i)=Tr(g(r_i)) in F_p. The min poly of
   multiplication-by-s on A=F_{p^2}[U]/F is H(T)=prod(T-s(r_i)) in F_p[T].
   Factor H over F_p, then recover each root via gcd(F, s - t_i). */
static void poly_from_vec(poly*P,const fp2*v,int d){ P->len=d; for(int i=0;i<d;i++)P->c[i]=v[i]; pnorm(P); }
int roots_mont_trace(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb){
    /* build monic F, then radical (squarefree, distinct roots) */
    poly F; F.len=deg+1; for(int k=0;k<=deg;k++) F.c[k]=(fp2){tomont(fa[k]),tomont(fb[k])}; pnorm(&F);
    if(F.len<=1) return 0;
    { fp2 lc=f2inv(F.c[F.len-1]); for(int i=0;i<F.len;i++)F.c[i]=f2m(F.c[i],lc); }
    poly fp,g0,rad,q,rem; pderiv(&fp,&F);
    if(fp.len==0) pset(&rad,&F);
    else { pgcd(&g0,&F,&fp); if(g0.len<=1) pset(&rad,&F); else { pdivrem(&q,&rem,&F,&g0); pset(&rad,&q);
        fp2 inv=f2inv(rad.c[rad.len-1]); for(int i=0;i<rad.len;i++)rad.c[i]=f2m(rad.c[i],inv);} }
    int d=rad.len-1; if(d<=0) return 0;
    if(d==1){ fp2 r=f2m(rad.c[0],f2inv(rad.c[1])); outa[0]=frommont((r.a?P-r.a:0)); outb[0]=frommont((r.b?P-r.b:0)); return 1; }

    u128 pe=(u128)P;                      /* exponent p (~log2 p bits) */
    for(int attempt=0; attempt<30; attempt++){
        /* random g, s = g + g^p mod rad */
        poly g; g.len=d; for(int i=0;i<d;i++)g.c[i]=rndfp2(); pnorm(&g); if(g.len==0) continue;
        poly gp; ppowmod(&gp,&g,pe,&rad);
        poly s; { poly t; pset(&t,&g);
            /* t = g + gp (both deg<d) */
            int L=(g.len>gp.len)?g.len:gp.len; t.len=L; for(int i=0;i<L;i++){ fp2 x=(i<g.len)?g.c[i]:FZ, y=(i<gp.len)?gp.c[i]:FZ; t.c[i]=f2a(x,y);} pnorm(&t); pset(&s,&t); }
        /* powers s^0..s^d in A; vectors of length d */
        fp2 col[40][40];   /* col[k][row], k=0..d */
        poly pw; pw.len=1; pw.c[0]=FONE;
        for(int k=0;k<=d;k++){ for(int i=0;i<d;i++) col[k][i]=(i<pw.len)?pw.c[i]:FZ;
            if(k<d){ poly pr; pmul(&pr,&pw,&s); pmod_monic(&rem,&pr,&rad); pset(&pw,&rem); } }
        /* solve [col0..col_{d-1}] * c = col_d  over F_{p^2} (Gaussian elim) */
        fp2 Mx[40][41]; for(int i=0;i<d;i++){ for(int k=0;k<d;k++)Mx[i][k]=col[k][i]; Mx[i][d]=col[d][i]; }
        int singular=0;
        for(int pivc=0;pivc<d;pivc++){ int pr=-1; for(int r=pivc;r<d;r++) if(!(Mx[r][pivc].a==0&&Mx[r][pivc].b==0)){pr=r;break;}
            if(pr<0){ singular=1; break; }
            if(pr!=pivc) for(int k=pivc;k<=d;k++){ fp2 tmp=Mx[pivc][k];Mx[pivc][k]=Mx[pr][k];Mx[pr][k]=tmp; }
            fp2 iv=f2inv(Mx[pivc][pivc]); for(int k=pivc;k<=d;k++)Mx[pivc][k]=f2m(Mx[pivc][k],iv);
            for(int r=0;r<d;r++) if(r!=pivc && !(Mx[r][pivc].a==0&&Mx[r][pivc].b==0)){ fp2 f=Mx[r][pivc];
                for(int k=pivc;k<=d;k++) Mx[r][k]=f2s(Mx[r][k], f2m(f,Mx[pivc][k])); } }
        if(singular) continue;
        /* H(T)=T^d - sum c_k T^k ; c_k = Mx[k][d], must be in F_p (b==0) */
        nmod_poly_t Hp; nmod_poly_init(Hp,P); nmod_poly_set_coeff_ui(Hp,d,1);
        int okFp=1; for(int k=0;k<d;k++){ fp2 ck=Mx[k][d]; if(ck.b!=0){okFp=0;break;}
            u64 v=frommont(ck.a); nmod_poly_set_coeff_ui(Hp,k,(v?P-v:0)); }   /* -c_k */
        if(!okFp){ nmod_poly_clear(Hp); continue; }
        /* roots of H over F_p */
        nmod_poly_factor_t rf; nmod_poly_factor_init(rf); nmod_poly_roots(rf,Hp,0);
        int n=0; int bad=0;
        for(slong i=0;i<rf->num;i++){ /* t_i = -(const)/lead of linear factor */
            nmod_poly_struct *lf=rf->p+i; if(nmod_poly_degree(lf)!=1){ bad=1; break; }
            u64 c0=nmod_poly_get_coeff_ui(lf,0), c1=nmod_poly_get_coeff_ui(lf,1);
            u64 ti = (u64)(( (unsigned __int128)(P - c0%P)* n_invmod(c1,P) )%P);   /* -c0/c1 mod p */
            /* gcd(F, s - t_i) over F_{p^2} */
            fp2 tfp={tomont(ti),0}; poly st; pset(&st,&s);
            if(st.len==0){ st.len=1; st.c[0]=f2s(FZ,tfp);} else st.c[0]=f2s(st.c[0],tfp); pnorm(&st);
            poly gi; pgcd(&gi,&rad,&st);
            if(gi.len==2){ fp2 r=f2m(gi.c[0],f2inv(gi.c[1])); r.a=(r.a?P-r.a:0); r.b=(r.b?P-r.b:0);
                outa[n]=frommont(r.a); outb[n]=frommont(r.b); n++; }
            else { bad=1; break; }   /* collision (deg>1): resample */
        }
        nmod_poly_factor_clear(rf); nmod_poly_clear(Hp);
        if(bad||n!=d) continue;
        return n;
    }
    /* fallback: binary CZ */
    { fp2 rts[64]; int n=0; split(&rad,rts,&n); for(int i=0;i<n;i++){ outa[i]=frommont(rts[i].a); outb[i]=frommont(rts[i].b);} return n; }
}

/* ---------- Trace descent via Newton identities (C2) ----------
   Same s=g+g^p; build H(T)=prod(T-s(r_i)) without a matrix:
     S_j = sum r_i^j  (power sums of roots of F, from F's coeffs via Newton),
     s^k mod F = sum_j a_{k,j} U^j,  P_k = sum_i s(r_i)^k = sum_j a_{k,j} S_j,
     then Newton recovers H's elementary symmetric functions. */
int roots_mont_trace2(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb){
    poly F; F.len=deg+1; for(int k=0;k<=deg;k++) F.c[k]=(fp2){tomont(fa[k]),tomont(fb[k])}; pnorm(&F);
    if(F.len<=1) return 0;
    { fp2 lc=f2inv(F.c[F.len-1]); for(int i=0;i<F.len;i++)F.c[i]=f2m(F.c[i],lc); }
    poly fp,g0,rad,q,rem; pderiv(&fp,&F);
    if(fp.len==0) pset(&rad,&F);
    else { pgcd(&g0,&F,&fp); if(g0.len<=1) pset(&rad,&F); else { pdivrem(&q,&rem,&F,&g0); pset(&rad,&q);
        fp2 inv=f2inv(rad.c[rad.len-1]); for(int i=0;i<rad.len;i++)rad.c[i]=f2m(rad.c[i],inv);} }
    int d=rad.len-1; if(d<=0) return 0;
    if(d==1){ fp2 r=f2m(rad.c[0],f2inv(rad.c[1])); outa[0]=frommont((r.a?P-r.a:0)); outb[0]=frommont((r.b?P-r.b:0)); return 1; }
    /* elementary symmetric e[k] = (-1)^k * rad.c[d-k];  power sums S[0..d-1] */
    fp2 e[40], S[40];
    for(int k=0;k<=d;k++){ fp2 cc=rad.c[d-k]; e[k]=(k&1)?(fp2){cc.a?P-cc.a:0,cc.b?P-cc.b:0}:cc; }
    S[0]=(fp2){tomont((u64)d),0};
    for(int k=1;k<d;k++){ fp2 acc=FZ;
        for(int i=1;i<k;i++){ fp2 term=f2m(e[i],S[k-i]); acc=(i&1)?f2a(acc,term):f2s(acc,term); }
        fp2 ke=f2m((fp2){tomont((u64)k),0},e[k]); acc=(k&1)?f2a(acc,ke):f2s(acc,ke); S[k]=acc; }
    u128 pe=(u128)P;
    for(int attempt=0;attempt<30;attempt++){
        poly g; g.len=d; for(int i=0;i<d;i++)g.c[i]=rndfp2(); pnorm(&g); if(g.len==0) continue;
        poly gp; ppowmod(&gp,&g,pe,&rad);
        poly s; { int L=(g.len>gp.len)?g.len:gp.len; s.len=L; for(int i=0;i<L;i++){ fp2 x=(i<g.len)?g.c[i]:FZ,y=(i<gp.len)?gp.c[i]:FZ; s.c[i]=f2a(x,y);} pnorm(&s);} 
        /* P[k] = sum_j a_{k,j} S_j, k=1..d */
        fp2 Pk[40]; poly pw; pset(&pw,&s); int okFp=1;
        for(int k=1;k<=d;k++){ fp2 acc=FZ; for(int j=0;j<d;j++){ fp2 ak=(j<pw.len)?pw.c[j]:FZ; acc=f2a(acc,f2m(ak,S[j])); }
            Pk[k]=acc; if(acc.b!=0) okFp=0;
            if(k<d){ poly pr; pmul(&pr,&pw,&s); pmod_monic(&rem,&pr,&rad); pset(&pw,&rem); } }
        if(!okFp) continue;
        /* Newton: elementary symmetric ep[k] of t_i;  k*ep[k]=sum_{i=1}^k (-1)^{i-1} ep[k-i] P_i */
        fp2 ep[40]; ep[0]=FONE;
        for(int k=1;k<=d;k++){ fp2 acc=FZ; for(int i=1;i<=k;i++){ fp2 term=f2m(ep[k-i],Pk[i]); acc=(i&1)?f2a(acc,term):f2s(acc,term);} 
            fp2 invk=(fp2){fp_inv(tomont((u64)k)),0}; ep[k]=f2m(acc,invk); }
        /* H(T)=T^d + sum_{k=1}^d (-1)^k ep[k] T^{d-k} */
        nmod_poly_t Hp; nmod_poly_init(Hp,P); nmod_poly_set_coeff_ui(Hp,d,1); int bad=0;
        for(int k=1;k<=d;k++){ fp2 hk=(k&1)?(fp2){ep[k].a?P-ep[k].a:0,ep[k].b?P-ep[k].b:0}:ep[k];
            if(hk.b!=0){bad=1;break;} nmod_poly_set_coeff_ui(Hp,d-k,frommont(hk.a)); }
        if(bad){ nmod_poly_clear(Hp); continue; }
        nmod_poly_factor_t rf; nmod_poly_factor_init(rf); nmod_poly_roots(rf,Hp,0);
        int n=0; bad=0;
        for(slong i=0;i<rf->num;i++){ nmod_poly_struct*lf=rf->p+i; if(nmod_poly_degree(lf)!=1){bad=1;break;}
            u64 c0=nmod_poly_get_coeff_ui(lf,0),c1=nmod_poly_get_coeff_ui(lf,1);
            u64 ti=(u64)(((unsigned __int128)(P-c0%P)*n_invmod(c1,P))%P);
            fp2 tfp={tomont(ti),0}; poly st; pset(&st,&s);
            if(st.len==0){st.len=1;st.c[0]=f2s(FZ,tfp);} else st.c[0]=f2s(st.c[0],tfp); pnorm(&st);
            poly gi; pgcd(&gi,&rad,&st);
            if(gi.len==2){ fp2 r=f2m(gi.c[0],f2inv(gi.c[1])); r.a=(r.a?P-r.a:0); r.b=(r.b?P-r.b:0); outa[n]=frommont(r.a); outb[n]=frommont(r.b); n++; }
            else { bad=1; break; } }
        nmod_poly_factor_clear(rf); nmod_poly_clear(Hp);
        if(bad||n!=d) continue;
        return n;
    }
    { fp2 rts[64]; int n=0; split(&rad,rts,&n); for(int i=0;i<n;i++){outa[i]=frommont(rts[i].a);outb[i]=frommont(rts[i].b);} return n; }
}

/* U^e mod m: left-to-right; "multiply by U" is a shift + one reduction (O(d)) */
static void upow_mod(poly*r,u128 e,const poly*m){
    poly res; res.len=1; res.c[0]=FONE;
    int hb=127; while(hb>=0 && !((e>>hb)&1)) hb--;
    for(int k=hb;k>=0;k--){
        psqr_mod(&res,&res,m);
        if((e>>k)&1){ poly t; t.len=res.len+1; t.c[0]=FZ;
            for(int i=0;i<res.len;i++) t.c[i+1]=res.c[i]; pnorm(&t); pmod_monic(&res,&t,m); }
    }
    pset(r,&res);
}
#ifdef RM_PROFILE
#include <time.h>
double RMP[8]; static double rmp_now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
#define RMP_T(i,stmt) do{ double _t=rmp_now(); stmt; RMP[i]+=rmp_now()-_t; }while(0)
#else
#define RMP_T(i,stmt) do{ stmt; }while(0)
#endif
/* ---------- Torus-based splitter for p = f*2^a - 1 ----------
   pi = U^p mod F (once). For linear x=U+c: x^p = pi + c^p, x^{p-1}=x^p * x^{-1}.
   y=x^{p-1} in mu_{p+1}; z=y^f in mu_{2^a}; tower h_j in mu_{2^j}; binary-trie split. */
/* pi = U^p mod m for p=f*2^a-1, m monic with m(0)!=0 (else generic upow_mod). */
static void upow_p_family(poly*pi,const poly*m){
    int d=m->len-1; if(f2z(m->c[0])){ upow_mod(pi,(u128)P,m); return; }
    /* largest k<=a with f*2^k < d: start from the monomial U^{f 2^k} (no reduction needed) */
    int k=0; u128 e=TOR_F; while(k<TOR_A && (e<<1)<(u128)d){ e<<=1; k++; }
    poly x;
    if(e<(u128)d){ x.len=(int)e+1; for(int i=0;i<x.len;i++) x.c[i]=FZ; x.c[e]=FONE; }
    else { upow_mod(&x,e,m); }
    for(int i=k;i<TOR_A;i++) psqr_mod(&x,&x,m);          /* U^{f 2^a} */
    /* multiply by U^{-1}: m = U*Q + m0 => U^{-1} = -Q/m0, Q_i = m_{i+1} (i<d) ; x = x0 + U*x' => x*U^{-1} = x' + x0*U^{-1} */
    fp2 x0 = x.len?x.c[0]:FZ; fp2 sc=f2m(x0, f2s(FZ,f2inv(m->c[0])));   /* -x0/m0 */
    poly r; r.len=d; for(int i=0;i<d;i++){ fp2 xi=(i+1<x.len)?x.c[i+1]:FZ; r.c[i]=f2a(xi, f2m(sc, m->c[i+1])); }
    pnorm(&r); pset(pi,&r);
}
static fp2 eval_poly(const poly*Pp, fp2 x){ fp2 r=FZ; for(int i=Pp->len-1;i>=0;i--) r=f2a(f2m(r,x),Pp->c[i]); return r; }
static void tor_emit1(const poly*g, fp2*out,int*n){ /* deg1: root of monic-ish c1 U + c0 */
    fp2 r=f2m(g->c[0],f2inv(g->c[1])); r.a=(r.a?P-r.a:0); r.b=(r.b?P-r.b:0); out[(*n)++]=r; }
static void tor_quad(const poly*g, fp2*out,int*n){ fp2 ic=f2inv(g->c[2]); fp2 b=f2m(g->c[1],ic),c=f2m(g->c[0],ic);
    fp2 Delta=f2s(f2m(b,b), f2a(f2a(c,c),f2a(c,c))); fp2 sq=fp2_sqrt(Delta);
    fp2 nb={b.a?P-b.a:0,b.b?P-b.b:0}; fp2 i2={INV2,0};
    out[(*n)++]=f2m(f2a(nb,sq),i2); out[(*n)++]=f2m(f2s(nb,sq),i2); }
/* q = a / m for MONIC m (exact division assumed; remainder discarded) */
static void pdiv_monic(poly*q,const poly*a,const poly*m){
    poly rem; pset(&rem,a); int db=m->len-1, dq=rem.len-1-db;
    if(dq<0){ q->len=0; return; } q->len=dq+1;
    for(int k=rem.len-1;k>=db;k--){ fp2 co=rem.c[k]; q->c[k-db]=co;
        for(int j=0;j<db;j++) rem.c[k-db+j]=f2s(rem.c[k-db+j],f2m(co,m->c[j])); }
    pnorm(q);
}
static void tor_classify(const poly*g,int j,u128 e,const poly*h,const poly*rad,fp2*out,int*n){
    if(g->len<=1) return;
    if(g->len==2){ tor_emit1(g,out,n); return; }
    if(g->len==3){ tor_quad(g,out,n); return; }
    if(j>TOR_D){ TOR_FB_DEEP++; split(g,out,n); return; }  /* deep collision: binary fallback */
    fp2 w=ZT[(e<<(TOR_D-j)) & ((1u<<TOR_D)-1)];            /* zeta_{2^j}^e */
    poly hjg; pmod_monic(&hjg,&h[j],g);
    poly t; pset(&t,&hjg); if(t.len==0){ t.len=1; t.c[0]=f2s(FZ,w); } else t.c[0]=f2s(t.c[0],w); pnorm(&t);
    TOR_NODES++;
    poly g1; pgcd(&g1,g,&t);
    int d1=g1.len-1;
    if(d1<=0){ tor_classify(g,j+1,e+((u128)1<<(j-1)),h,rad,out,n); return; }  /* all in -w class */
    if(d1==g->len-1){ tor_classify(g,j+1,e,h,rad,out,n); return; }           /* all in w class */
    poly q; pdiv_monic(&q,g,&g1);                           /* g2 = g/g1, g1 monic */
    tor_classify(&g1,j+1,e,h,rad,out,n);
    tor_classify(&q ,j+1,e+((u128)1<<(j-1)),h,rad,out,n);
}
int roots_mont_torus(const u64*fa,const u64*fb,int deg,u64*outa,u64*outb){
    /* torus needs p = f*2^a - 1 with small f and large a (and p = 3 mod 4 for the quadratic finish);
       otherwise use the universal default */
    if(!TORUS_FAMILY) return rm_default(fa,fb,deg,outa,outb);
    TOR_CALLS++;
    poly F; F.len=deg+1; for(int k=0;k<=deg;k++) F.c[k]=(fp2){tomont(fa[k]),tomont(fb[k])}; pnorm(&F);
    if(F.len<=1) return 0;
    { fp2 lc=f2inv(F.c[F.len-1]); for(int i=0;i<F.len;i++)F.c[i]=f2m(F.c[i],lc); }
    /* No radical: every trie leaf is an exact factor of F (g = g1 * g/g1), so all roots of a
       non-squarefree F are still found; duplicates are removed below. */
    poly rad; pset(&rad,&F);
    int d=rad.len-1; if(d<=0) return 0;
    if(d==1){ fp2 r=f2m(rad.c[0],f2inv(rad.c[1])); outa[0]=frommont((r.a?P-r.a:0)); outb[0]=frommont((r.b?P-r.b:0)); return 1; }
    /* pi = U^p mod rad  (= U^{f*2^a} * U^{-1}: monomial start, squarings, one O(d) U^{-1} step) */
    poly pi; RMP_T(1, upow_p_family(&pi,&rad));
    int D=TOR_D, a=TOR_A; fp2 out2[70];
    for(int attempt=0;attempt<40;attempt++){
        fp2 c=rndfp2();
        /* synthetic division rad / (U - r), r = -c */
        fp2 r=(fp2){c.a?P-c.a:0, c.b?P-c.b:0};
        poly Q; Q.len=d; Q.c[d-1]=rad.c[d];
        for(int i=d-1;i>=1;i--) Q.c[i-1]=f2a(rad.c[i], f2m(r,Q.c[i]));
        fp2 val=f2a(rad.c[0], f2m(r,Q.c[0]));        /* rad(-c) */
        if(val.a==0&&val.b==0) continue;             /* -c is a root; just reseed c */
        fp2 sc=f2s(FZ,f2inv(val));                   /* -1/val */
        poly inv; inv.len=d; for(int i=0;i<d;i++) inv.c[i]=f2m(Q.c[i],sc);
        pnorm(&inv);
        fp2 cp=(fp2){c.a, c.b?P-c.b:0};              /* c^p = conjugate */
        poly xp; pset(&xp,&pi); if(xp.len==0){xp.len=1;xp.c[0]=cp;} else xp.c[0]=f2a(xp.c[0],cp); pnorm(&xp);
        poly y; double _t2=0;
#ifdef RM_PROFILE
        _t2=rmp_now();
#endif
        pmul_mod(&y,&xp,&inv,&rad);
        poly z; if(TOR_F==3){ poly y2; psqr_mod(&y2,&y,&rad); pmul_mod(&z,&y2,&y,&rad); }
                else if(TOR_F<4096) psmallpow(&z,&y,(int)TOR_F,&rad);   /* y^f in mu_{2^a} */
                else ppowmod(&z,&y,(u128)TOR_F,&rad);
        poly h[16]; pset(&h[D],&z); for(int k=0;k<a-D;k++) psqr_mod(&h[D],&h[D],&rad);
        for(int j=D;j>=2;j--) psqr_mod(&h[j-1],&h[j],&rad);
#ifdef RM_PROFILE
        RMP[2]+=rmp_now()-_t2;
#endif
        (void)_t2; int n=0; RMP_T(3, tor_classify(&rad,1,0,h,&rad,out2,&n));
        if(n==d){ int m=0;
            for(int i=0;i<d;i++){ int dup=0; for(int k=0;k<i;k++) if(out2[k].a==out2[i].a&&out2[k].b==out2[i].b){dup=1;break;}
                if(!dup){ outa[m]=frommont(out2[i].a); outb[m]=frommont(out2[i].b); m++; } }
            return m; }
    }
    TOR_FB_ATT++;
    return rm_default(fa,fb,deg,outa,outb);   /* computes the radical first */
}

/* ---------- flat Phi_l specialization (lazy Horner-free power sums) ---------- */
void rm_spec_prepare(rm_spec_t*S,int dV,const uint64_t*C){
    S->dV=dV; for(int k=0;k<=dV;k++) for(int a=0;a<=dV;a++) S->c[k][a]=tomont(C[k*(dV+1)+a]);
}
void rm_specialize(const rm_spec_t*S,uint64_t ja,uint64_t jb,uint64_t*fa,uint64_t*fb){
    int dV=S->dV; fp2 pw[34]; fp2 j={tomont(ja),tomont(jb)};
    pw[0]=FONE; for(int a=1;a<=dV;a++) pw[a]=f2m(pw[a-1],j);
    /* each term < p^2 and redc needs its input < p*2^64, so at most K = floor((2^64-1)/p) - 1
       terms are summed before reducing (K = 32 covers dV <= 31 only while p < ~2^59) */
    int K=(int)(((u128)1<<64)/P) - 1; if(K<1) K=1; if(K>dV+1) K=dV+1;
    for(int k=0;k<=dV;k++){ const u64*ck=S->c[k]; u64 ra=0, rb=0;
        for(int a0=0;a0<=dV;a0+=K){ u128 sa=0,sb=0; int a1=(a0+K<=dV+1)?a0+K:dV+1;
            for(int a=a0;a<a1;a++){ sa+=(u128)ck[a]*pw[a].a; sb+=(u128)ck[a]*pw[a].b; }
            ra=am(ra,redc(sa)); rb=am(rb,redc(sb)); }
        fa[k]=frommont(ra); fb[k]=frommont(rb); }
}
