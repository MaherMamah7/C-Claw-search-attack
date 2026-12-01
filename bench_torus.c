/* Torus subsection: time per root-finding for FLINT, base CZ, m=4 and the
   torus, on the same 128-j pool; plus torus gcds/call and fallback counts.
   Specialization (flat and fq_nmod) is hoisted out of every timed region.
   Build: make bench_torus        Run: ./bench_torus p s ja jb            */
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
static int np=0;
static uint64_t pa[POOL], pb[POOL];
static uint64_t CA[POOL][MAXD], CB[POOL][MAXD];
static uint64_t RA0[POOL][64], RB0[POOL][64]; static int RN0[POOL];

int main(int argc,char**argv){
    if(argc<5){ fprintf(stderr,"usage: %s p s ja jb\n",argv[0]); return 1; }
    uint64_t p=strtoull(argv[1],0,10), s=strtoull(argv[2],0,10);
    uint64_t ja=strtoull(argv[3],0,10), jb=strtoull(argv[4],0,10);
    field_t F; field_init(&F,p,s); roots_mont_init(p,s);

    pa[np]=ja; pb[np]=jb; np++;
    { modpoly_l_t M2; if(!modpoly_load(&M2,2,&F)){fprintf(stderr,"no Phi_2\n");return 1;}
      static rm_spec_t S2; modpoly_flat_prepare(&S2,&M2,&F);
      for(int head=0; head<np && np<POOL; head++){
        uint64_t fa[MAXD],fb[MAXD],ra[64],rb[64],tmp[64][2];
        rm_specialize(&S2,pa[head],pb[head],fa,fb);
        int n=roots_mont_auto(fa,fb,M2.dV,ra,rb);
        for(int i=0;i<n;i++){tmp[i][0]=ra[i];tmp[i][1]=rb[i];}
        qsort(tmp,n,sizeof(tmp[0]),cmp2);
        for(int i=0;i<n && np<POOL;i++){
            int dup=0; for(int k=0;k<np;k++) if(pa[k]==tmp[i][0]&&pb[k]==tmp[i][1]){dup=1;break;}
            if(!dup){ pa[np]=tmp[i][0]; pb[np]=tmp[i][1]; np++; } } }
      modpoly_clear(&M2,&F); }
    { uint64_t h=1469598103934665603ULL;
      for(int t=0;t<np;t++){ h^=pa[t]; h*=1099511628211ULL; h^=pb[t]; h*=1099511628211ULL; }
      printf("pool n=%d fingerprint=%016llx\n",np,(unsigned long long)h); }
    printf("p=%llu s=%llu  LAZY_OK=%d (LZ_K=%d)  RM_MW=%d  TOR_A=%d TOR_F=%llu TOR_D=%d\n\n",
        (unsigned long long)p,(unsigned long long)s,roots_mont_lazy_ok(),roots_mont_lzk(),
        RM_MW,TOR_A,(unsigned long long)TOR_F,TOR_D);

    printf("%-4s %-4s %10s %10s %10s %10s | %9s %9s %9s %9s\n",
        "l","deg","FLINT","baseCZ","m=4","torus","gcd/call","nodes/cal","fb_deep","fb_att");
    const int LS[]={5,7,11,13,19,31}, NL=6;
    int anybad=0;
    for(int li=0;li<NL;li++){
        int l=LS[li];
        modpoly_l_t M; if(!modpoly_load(&M,l,&F)) continue;
        int dV=M.dV, dvp1=dV+1;
        static rm_spec_t S; modpoly_flat_prepare(&S,&M,&F);
        for(int t=0;t<np;t++) rm_specialize(&S,pa[t],pb[t],CA[t],CB[t]);
        /* fq_nmod coefficients for the FLINT path (built once, outside timing) */
        fq_nmod_struct *CF=flint_malloc(sizeof(fq_nmod_struct)*(size_t)np*dvp1);
        for(slong q=0;q<(slong)np*dvp1;q++) fq_nmod_init(CF+q,F.ctx);
        for(int t=0;t<np;t++) for(int k=0;k<dvp1;k++)
            field_set_ab(CF+(size_t)t*dvp1+k, CA[t][k], CB[t][k], &F);
        fq_nmod_struct *nb=flint_malloc(sizeof(fq_nmod_struct)*64);
        for(int i=0;i<64;i++) fq_nmod_init(nb+i,F.ctx);
        /* reference roots, sorted */
        for(int t=0;t<np;t++){
            RN0[t]=roots_mont_auto(CA[t],CB[t],dV,RA0[t],RB0[t]);
            uint64_t tmp[64][2];
            for(int i=0;i<RN0[t];i++){tmp[i][0]=RA0[t][i];tmp[i][1]=RB0[t][i];}
            qsort(tmp,RN0[t],sizeof(tmp[0]),cmp2);
            for(int i=0;i<RN0[t];i++){RA0[t][i]=tmp[i][0];RB0[t][i]=tmp[i][1];} }
        /* verify each flat method + FLINT */
        uint64_t ra[64],rb[64];
        for(int meth=0;meth<4;meth++){
            for(int t=0;t<np;t++){
                int n;
                if(meth==0){ n=(int)modpoly_roots_coeffs(nb,64,CF+(size_t)t*dvp1,dV,&F);
                             for(int i=0;i<n;i++) field_get_ab(&ra[i],&rb[i],nb+i,&F); }
                else if(meth==1) n=roots_mont(CA[t],CB[t],dV,ra,rb);
                else if(meth==2) n=roots_mont_mwq(CA[t],CB[t],dV,4,ra,rb);
                else             n=roots_mont_torus(CA[t],CB[t],dV,ra,rb);
                int bad=(n!=RN0[t]);
                if(!bad){ uint64_t tmp[64][2];
                    for(int i=0;i<n;i++){tmp[i][0]=ra[i];tmp[i][1]=rb[i];}
                    qsort(tmp,n,sizeof(tmp[0]),cmp2);
                    for(int i=0;i<n;i++) if(tmp[i][0]!=RA0[t][i]||tmp[i][1]!=RB0[t][i]) bad=1; }
                if(bad) anybad=1;
            }
        }
        /* torus stats on a clean pass */
        long g0=G_CNT,c0=TOR_CALLS,n0=TOR_NODES,d0=TOR_FB_DEEP,a0=TOR_FB_ATT;
        for(int t=0;t<np;t++) roots_mont_torus(CA[t],CB[t],dV,ra,rb);
        double gpc=(double)(G_CNT-g0)/np, npc=(double)(TOR_NODES-n0)/np;
        long fbd=TOR_FB_DEEP-d0, fba=TOR_FB_ATT-a0; long ncalls=TOR_CALLS-c0;
        /* timings: best of 3 passes, adaptive R */
        double T[4];
        for(int meth=0;meth<4;meth++){
            double c=now();
            for(int t=0;t<np;t++){
                if(meth==0){ int n=(int)modpoly_roots_coeffs(nb,64,CF+(size_t)t*dvp1,dV,&F); (void)n; }
                else if(meth==1) roots_mont(CA[t],CB[t],dV,ra,rb);
                else if(meth==2) roots_mont_mwq(CA[t],CB[t],dV,4,ra,rb);
                else             roots_mont_torus(CA[t],CB[t],dV,ra,rb);
            }
            double per=(now()-c)/np;
            int R=(int)(0.15/(per*np)); if(R<2)R=2; if(R>300)R=300;
            double bt=1e9;
            for(int pass=0;pass<3;pass++){
                double t0=now();
                for(int r=0;r<R;r++) for(int t=0;t<np;t++){
                    if(meth==0){ int n=(int)modpoly_roots_coeffs(nb,64,CF+(size_t)t*dvp1,dV,&F); (void)n; }
                    else if(meth==1) roots_mont(CA[t],CB[t],dV,ra,rb);
                    else if(meth==2) roots_mont_mwq(CA[t],CB[t],dV,4,ra,rb);
                    else             roots_mont_torus(CA[t],CB[t],dV,ra,rb);
                }
                double dt=(now()-t0)/((double)R*np); if(dt<bt) bt=dt;
            }
            T[meth]=bt*1e6;
        }
        printf("%-4d %-4d %10.2f %10.2f %10.2f %10.2f | %9.2f %9.2f %6ld/%-3ld %6ld\n",
               l,dV,T[0],T[1],T[2],T[3],gpc,npc,fbd,ncalls,fba);
        fflush(stdout);
        for(int i=0;i<64;i++) fq_nmod_clear(nb+i,F.ctx); flint_free(nb);
        for(slong q=0;q<(slong)np*dvp1;q++) fq_nmod_clear(CF+q,F.ctx); flint_free(CF);
        modpoly_clear(&M,&F);
    }
    printf("\nroot-set mismatches: %s\n", anybad?"YES":"NONE");
    field_clear(&F); return 0;
}
