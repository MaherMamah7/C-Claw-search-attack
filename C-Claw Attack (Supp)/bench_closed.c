/* Closed forms for l=2,3: four cases timed on the same polynomials, with the
   real parent j as the known root.  Pools are built by walking l-isogenies so
   every entry has a genuine l-isogenous parent.
   Build: make bench_closed      Run: ./bench_closed p s ja jb              */
#include "field.h"
#include "modpoly.h"
#include "roots_mont.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define POOL 128
#define MAXD 34
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec + 1e-9*t.tv_nsec; }
static int cmp2(const void*x,const void*y){ const uint64_t*a=x,*b=y;
    if(a[0]!=b[0]) return a[0]<b[0]?-1:1;
    if(a[1]!=b[1]) return a[1]<b[1]?-1:1; return 0; }
/* pool of (j, parent j) with parent l-isogenous to j */
static int build_pool(int l,const field_t*F,uint64_t*ja,uint64_t*jb,
                      uint64_t*qa,uint64_t*qb,uint64_t sa,uint64_t sb){
    modpoly_l_t M; if(!modpoly_load(&M,l,F)) return 0;
    static rm_spec_t S; modpoly_flat_prepare(&S,&M,F);
    static uint64_t ha[POOL+8],hb[POOL+8]; int nh=0,np=0;
    ha[nh]=sa; hb[nh]=sb; nh++;
    for(int head=0; head<nh && np<POOL; head++){
        uint64_t fa[MAXD],fb[MAXD],ra[64],rb[64],tmp[64][2];
        rm_specialize(&S,ha[head],hb[head],fa,fb);
        int n=roots_mont_auto(fa,fb,M.dV,ra,rb);
        for(int i=0;i<n;i++){tmp[i][0]=ra[i];tmp[i][1]=rb[i];}
        qsort(tmp,n,sizeof(tmp[0]),cmp2);
        for(int i=0;i<n && np<POOL;i++){
            ja[np]=tmp[i][0]; jb[np]=tmp[i][1];      /* child */
            qa[np]=ha[head];  qb[np]=hb[head];        /* its real parent */
            np++;
            if(nh<POOL+8){ int dup=0;
                for(int k=0;k<nh;k++) if(ha[k]==tmp[i][0]&&hb[k]==tmp[i][1]){dup=1;break;}
                if(!dup){ ha[nh]=tmp[i][0]; hb[nh]=tmp[i][1]; nh++; } } } }
    modpoly_clear(&M,F); return np;
}
static uint64_t JA[POOL],JB[POOL],QA[POOL],QB[POOL];
static uint64_t CA[POOL][MAXD],CB[POOL][MAXD];
static uint64_t RA0[POOL][64],RB0[POOL][64]; static int RN0[POOL];
static int NP;

/* which: 0=closed hp, 1=closed no-hp, 2=torus, 3=m4 */
static int call(int which,int dV,int l,int t,uint64_t*ra,uint64_t*rb){
    if(which==0) return roots_closed(CA[t],CB[t],dV,l,1,QA[t],QB[t],ra,rb);
    if(which==1) return roots_closed(CA[t],CB[t],dV,l,0,0,0,ra,rb);
    if(which==2) return roots_mont_torus(CA[t],CB[t],dV,ra,rb);
    return roots_mont_mwq(CA[t],CB[t],dV,4,ra,rb);
}
int main(int argc,char**argv){
    if(argc<5){ fprintf(stderr,"usage: %s p s ja jb\n",argv[0]); return 1; }
    uint64_t p=strtoull(argv[1],0,10), s=strtoull(argv[2],0,10);
    uint64_t sa=strtoull(argv[3],0,10), sb=strtoull(argv[4],0,10);
    field_t F; field_init(&F,p,s); roots_mont_init(p,s);
    int torus_ok = (TOR_A>=16 && TOR_F<256 && (p%4)==3);
    printf("p=%llu s=%llu  LAZY_OK=%d  v3(p^2-1): CR_E via cbrt path  torus_applicable=%d\n",
        (unsigned long long)p,(unsigned long long)s,roots_mont_lazy_ok(),torus_ok);
    const char*CN[4]={"closed(parent)","closed(general)","torus","m=4"};
    for(int li=0;li<2;li++){
        int l = li?3:2, dV = l+1;
        NP=build_pool(l,&F,JA,JB,QA,QB,sa,sb);
        { uint64_t h=1469598103934665603ULL;
          for(int t=0;t<NP;t++){ h^=JA[t]; h*=1099511628211ULL; h^=JB[t]; h*=1099511628211ULL; }
          printf("\n=== l=%d (deg %d)  pool=%d (j,parent) pairs  fingerprint=%016llx ===\n",
                 l,dV,NP,(unsigned long long)h); }
        modpoly_l_t M; modpoly_load(&M,l,&F);
        static rm_spec_t S; modpoly_flat_prepare(&S,&M,&F);
        for(int t=0;t<NP;t++) rm_specialize(&S,JA[t],JB[t],CA[t],CB[t]);
        for(int t=0;t<NP;t++){
            RN0[t]=roots_mont_auto(CA[t],CB[t],dV,RA0[t],RB0[t]);
            uint64_t tmp[64][2];
            for(int i=0;i<RN0[t];i++){tmp[i][0]=RA0[t][i];tmp[i][1]=RB0[t][i];}
            qsort(tmp,RN0[t],sizeof(tmp[0]),cmp2);
            for(int i=0;i<RN0[t];i++){RA0[t][i]=tmp[i][0];RB0[t][i]=tmp[i][1];} }
        printf("%-16s %10s %9s %9s %9s %9s\n","case","us/call","sqrt/cal","cbrt/cal","Finv/cal","bad");
        for(int w=0; w<4; w++){
            if(w==2 && !torus_ok){ printf("%-16s %10s\n",CN[w],"n/a"); continue; }
            uint64_t ra[64],rb[64]; int bad=0;
            for(int t=0;t<NP;t++){
                int n=call(w,dV,l,t,ra,rb);
                if(n!=RN0[t]){ bad++; continue; }
                uint64_t tmp[64][2];
                for(int i=0;i<n;i++){tmp[i][0]=ra[i];tmp[i][1]=rb[i];}
                qsort(tmp,n,sizeof(tmp[0]),cmp2);
                for(int i=0;i<n;i++) if(tmp[i][0]!=RA0[t][i]||tmp[i][1]!=RB0[t][i]) bad++;
            }
            long q0=SQ_CNT,b0=CB_CNT,i0=I_CNT;
            for(int t=0;t<NP;t++) call(w,dV,l,t,ra,rb);
            double sq=(double)(SQ_CNT-q0)/NP, cb=(double)(CB_CNT-b0)/NP, iv=(double)(I_CNT-i0)/NP;
            double c=now(); for(int t=0;t<NP;t++) call(w,dV,l,t,ra,rb);
            double per=(now()-c)/NP;
            int R=(int)(0.15/(per*NP)); if(R<2)R=2; if(R>4000)R=4000;
            double bt=1e9;
            for(int pass=0;pass<3;pass++){ double t0=now();
                for(int r=0;r<R;r++) for(int t=0;t<NP;t++) call(w,dV,l,t,ra,rb);
                double dt=(now()-t0)/((double)R*NP); if(dt<bt) bt=dt; }
            printf("%-16s %10.3f %9.2f %9.2f %9.2f %9s\n",CN[w],bt*1e6,sq,cb,iv,bad?"BAD!":"ok");
            fflush(stdout);
        }
        modpoly_clear(&M,&F);
    }
    field_clear(&F); return 0;
}
