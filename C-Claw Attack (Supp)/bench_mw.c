/* Time m-way character splitting (roots_mont_mwq) against the binary base
   splitter (roots_mont), on realistic inputs: Phi_l(j,U) specialized at
   genuine supersingular j.  Specialization is hoisted out of the timed loop,
   so this measures root-finding only.  Calls are grouped by m so mw_setup()
   runs once per m.
     usage: bench_mw p s ja jb
     env:   BENCH_MS="2,4,8,16"   which m to time (default 2,4,8,16,32)
            BENCH_BASE=0          skip the base-CZ column
            BENCH_CSV=1           machine-readable output
   Build:  make bench_mw                                                  */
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

/* best-of-3 passes, adaptive repetition count, returns us/call */
static double timeit(int which,int dV,int m){
    uint64_t ra[64],rb[64];
    double c0=now();
    for(int t=0;t<np;t++) which? roots_mont_mwq(CA[t],CB[t],dV,m,ra,rb)
                               : roots_mont(CA[t],CB[t],dV,ra,rb);
    double per=(now()-c0)/np;
    int R=(int)(0.15/(per*np)); if(R<2)R=2; if(R>300)R=300;
    double bt=1e9;
    for(int pass=0;pass<3;pass++){
        double t0=now();
        for(int r=0;r<R;r++) for(int t=0;t<np;t++)
            which? roots_mont_mwq(CA[t],CB[t],dV,m,ra,rb)
                 : roots_mont(CA[t],CB[t],dV,ra,rb);
        double dt=(now()-t0)/((double)R*np); if(dt<bt) bt=dt;
    }
    return bt*1e6;
}

int main(int argc,char**argv){
    if(argc<5){ fprintf(stderr,"usage: %s p s ja jb\n",argv[0]); return 1; }
    uint64_t p=strtoull(argv[1],0,10), s=strtoull(argv[2],0,10);
    uint64_t ja=strtoull(argv[3],0,10), jb=strtoull(argv[4],0,10);
    int csv = getenv("BENCH_CSV")!=NULL;
    int wantbase = !(getenv("BENCH_BASE")&&getenv("BENCH_BASE")[0]=='0');
    int MS[8], NM=0;
    { const char*e=getenv("BENCH_MS"); char buf[64];
      strncpy(buf, e?e:"2,4,8,16,32", sizeof buf-1); buf[sizeof buf-1]=0;
      for(char*t=strtok(buf,","); t&&NM<8; t=strtok(0,",")) MS[NM++]=atoi(t); }

    field_t F; field_init(&F,p,s); roots_mont_init(p,s);
    int V2Q; { unsigned __int128 e=(unsigned __int128)p*p-1; V2Q=0;
               while(!(e&1)){ V2Q++; e>>=1; } }
    int chain = !(getenv("CLAW_CHAIN")&&getenv("CLAW_CHAIN")[0]=='0');

    /* deterministic pool: walk 2-isogenies, sorted neighbours, dedup */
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

    { uint64_t h=1469598103934665603ULL;      /* FNV-1a over the pool */
      for(int t=0;t<np;t++){ h^=pa[t]; h*=1099511628211ULL; h^=pb[t]; h*=1099511628211ULL; }
      fprintf(stderr,"[pool] n=%d fingerprint=%016llx\n",np,(unsigned long long)h); }
    if(!csv){
        printf("p=%llu (2^%.2f) s=%llu  pool=%d supersingular j\n",
            (unsigned long long)p, 64.0-__builtin_clzll(p)-1 + 0.0, (unsigned long long)s, np);
        printf("LAZY_OK=%d (LZ_K=%d)   addition chain=%s   default RM_MW=%d   v2(p^2-1)=%d\n",
            roots_mont_lazy_ok(), roots_mont_lzk(), chain?"on":"off (binary exp)", RM_MW, V2Q);
        printf("\n%-4s %-4s","l","deg");
        if(wantbase) printf(" %9s |","base CZ");
        for(int i=0;i<NM;i++){ char h[8]; snprintf(h,sizeof h,"m=%d",MS[i]); printf(" %8s",h); }
        printf("   fastest\n");
    }
    const int LS[]={5,7,11,13,19,31}, NL=6;
    for(int li=0;li<NL;li++){
        int l=LS[li];
        modpoly_l_t M; if(!modpoly_load(&M,l,&F)) continue;
        int dV=M.dV;
        static rm_spec_t S; modpoly_flat_prepare(&S,&M,&F);
        for(int t=0;t<np;t++) rm_specialize(&S,pa[t],pb[t],CA[t],CB[t]);
        /* reference root sets (sorted) from the default backend */
        for(int t=0;t<np;t++){
            RN0[t]=roots_mont_auto(CA[t],CB[t],dV,RA0[t],RB0[t]);
            uint64_t tmp[64][2];
            for(int i=0;i<RN0[t];i++){tmp[i][0]=RA0[t][i];tmp[i][1]=RB0[t][i];}
            qsort(tmp,RN0[t],sizeof(tmp[0]),cmp2);
            for(int i=0;i<RN0[t];i++){RA0[t][i]=tmp[i][0];RB0[t][i]=tmp[i][1];} }
        double tb=-1; if(wantbase) tb=timeit(0,dV,0);
        double best[8]; int bad[8];
        for(int mi=0;mi<NM;mi++){
            int m=MS[mi]; bad[mi]=0;
            if((1<<V2Q) < m){ best[mi]=-1; continue; }
            uint64_t ra[64],rb[64];
            for(int t=0;t<np;t++){                      /* verify + mw_setup once */
                int n=roots_mont_mwq(CA[t],CB[t],dV,m,ra,rb);
                if(n!=RN0[t]){ bad[mi]=1; continue; }
                uint64_t tmp[64][2];
                for(int i=0;i<n;i++){tmp[i][0]=ra[i];tmp[i][1]=rb[i];}
                qsort(tmp,n,sizeof(tmp[0]),cmp2);
                for(int i=0;i<n;i++) if(tmp[i][0]!=RA0[t][i]||tmp[i][1]!=RB0[t][i]) bad[mi]=1; }
            best[mi]=timeit(1,dV,m);
        }
        if(csv){
            printf("%d,%d,%.3f",l,dV,tb);
            for(int mi=0;mi<NM;mi++) printf(",%.3f,%d",best[mi],bad[mi]);
            printf("\n");
        } else {
            int bi=-1; for(int mi=0;mi<NM;mi++) if(best[mi]>0&&(bi<0||best[mi]<best[bi])) bi=mi;
            printf("%-4d %-4d",l,dV);
            if(wantbase) printf(" %9.2f |",tb);
            for(int mi=0;mi<NM;mi++){
                if(best[mi]<0) printf("      n/a");
                else printf(" %8.2f%s",best[mi],bad[mi]?"!":"");
            }
            printf("   m=%d\n", bi>=0?MS[bi]:0);
        }
        modpoly_clear(&M,&F);
        fflush(stdout);
    }
    field_clear(&F); return 0;
}
