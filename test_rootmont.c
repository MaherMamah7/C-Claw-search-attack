#include "field.h"
#include "roots_mont.h"
#include <flint/fq_nmod_poly.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
/* Build f(U)=prod(U-r_i) with known random roots over F_{p^2}; check backends. */
typedef struct{ unsigned long a,b; } pt;
static int cmp_pt(const void*x,const void*y){
    const pt*p=x,*q=y; if(p->a!=q->a) return p->a<q->a?-1:1;
    if(p->b!=q->b) return p->b<q->b?-1:1; return 0; }
static int check(const char*name,int (*fn)(const uint64_t*,const uint64_t*,int,uint64_t*,uint64_t*),
                 const uint64_t*fa,const uint64_t*fb,int deg,pt*want,int n){
    uint64_t oa[128],ob[128];
    int m=fn(fa,fb,deg,oa,ob);
    pt got[128]; for(int i=0;i<m;i++){got[i].a=oa[i];got[i].b=ob[i];}
    qsort(got,m,sizeof(pt),cmp_pt);
    int ok=(m==n); for(int i=0;i<m&&i<n;i++) if(got[i].a!=want[i].a||got[i].b!=want[i].b) ok=0;
    printf("  %-20s found=%d expected=%d  %s\n",name,m,n,ok?"OK":"MISMATCH");
    return ok;
}
int main(int argc,char**argv){
    unsigned long p=26388279066623UL, s=5;   /* 5 = least non-residue mod 3*2^43-1 (2 is a square) */
    if(argc>2){p=strtoull(argv[1],0,10);s=strtoull(argv[2],0,10);}
    field_t F; field_init(&F,p,s); roots_mont_init(p,s);
    srand(12345);
    int n=20; pt want[64];
    fq_nmod_poly_t f,lin; fq_nmod_poly_init(f,F.ctx); fq_nmod_poly_init(lin,F.ctx);
    fq_nmod_poly_one(f,F.ctx);
    fq_nmod_t r,one; fq_nmod_init(r,F.ctx); fq_nmod_init(one,F.ctx); fq_nmod_one(one,F.ctx);
    for(int i=0;i<n;i++){
        unsigned long a=((unsigned long)rand()*2654435761UL+rand())%p;
        unsigned long b=((unsigned long)rand()*40503UL+rand())%p;
        want[i].a=a; want[i].b=b;
        field_set_ab(r,a,b,&F);
        fq_nmod_poly_gen(lin,F.ctx);           /* U */
        fq_nmod_poly_scalar_submul_fq_nmod(lin,lin,one,F.ctx); /* no-op guard */
        /* lin = U - r */
        fq_nmod_poly_set_coeff(lin,0,r,F.ctx); fq_nmod_neg(r,r,F.ctx);
        fq_nmod_poly_set_coeff(lin,0,r,F.ctx); fq_nmod_poly_set_coeff(lin,1,one,F.ctx);
        fq_nmod_poly_mul(f,f,lin,F.ctx);
    }
    qsort(want,n,sizeof(pt),cmp_pt);
    int deg=fq_nmod_poly_degree(f,F.ctx);
    uint64_t fa[128],fb[128];
    for(int k=0;k<=deg;k++){ fq_nmod_t c; fq_nmod_init(c,F.ctx);
        fq_nmod_poly_get_coeff(c,f,k,F.ctx); unsigned long ca,cb;
        field_get_ab(&ca,&cb,c,&F); fa[k]=ca; fb[k]=cb; fq_nmod_clear(c,F.ctx); }
    printf("p=%lu deg=%d roots=%d  (CLAW_TORUS=%s CLAW_CHAIN=%s) TOR_A=%d TOR_F=%lu TOR_D=%d\n",
        p,deg,n, getenv("CLAW_TORUS")?getenv("CLAW_TORUS"):"-",
        getenv("CLAW_CHAIN")?getenv("CLAW_CHAIN"):"-",TOR_A,(unsigned long)TOR_F,TOR_D);
    int all=1;
    all&=check("roots_mont(base)",roots_mont,fa,fb,deg,want,n);
    /* call mwq directly with m=16 */
    /* mwq uses the closed-form quadratic finish (fp2_sqrt), which needs p = 3 mod 4;
       and the split width is RM_MW, not always 16. roots_mont_auto already guards this. */
    if(p%4==3){ uint64_t oa[128],ob[128]; int m=roots_mont_mwq(fa,fb,deg,RM_MW,oa,ob);
      pt got[128]; for(int i=0;i<m;i++){got[i].a=oa[i];got[i].b=ob[i];}
      qsort(got,m,sizeof(pt),cmp_pt); int ok=(m==n);
      for(int i=0;i<m&&i<n;i++) if(got[i].a!=want[i].a||got[i].b!=want[i].b) ok=0;
      printf("  roots_mont_mwq(%-2d)     found=%d expected=%d  %s\n",RM_MW,m,n,ok?"OK":"MISMATCH"); all&=ok; }
    else printf("  roots_mont_mwq        skipped (p = 1 mod 4: no quadratic finish)\n");
    all&=check("roots_mont_torus", roots_mont_torus,fa,fb,deg,want,n);
    all&=check("roots_mont_auto",  roots_mont_auto, fa,fb,deg,want,n);
    printf("RESULT: %s   CH_CALLS=%ld TOR_CALLS=%ld\n", all?"ALL OK":"FAILURE", CH_CALLS, TOR_CALLS);
    fq_nmod_clear(r,F.ctx); fq_nmod_clear(one,F.ctx);
    fq_nmod_poly_clear(f,F.ctx); fq_nmod_poly_clear(lin,F.ctx); field_clear(&F);
    return all?0:1;
}
