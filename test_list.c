#include "field.h"
#include "isogeny_list.h"
#include "roots_mont.h"
#include "claw_prof.h"
#include <stdio.h>
#include <stdlib.h>
/* usage: test_list p s a b B X  -- prints "|L|=n" then sorted "d a b" lines */
int main(int argc,char**argv){
    if(argc<7){fprintf(stderr,"usage: %s p s a b B X\n",argv[0]);return 1;}
    ulong p=strtoull(argv[1],0,10), s=strtoull(argv[2],0,10);
    ulong a=strtoull(argv[3],0,10), b=strtoull(argv[4],0,10);
    ulong B=strtoull(argv[5],0,10), X=strtoull(argv[6],0,10);
    field_t F; field_init(&F,p,s);
    list_t L; list_build(&L,a,b,B,X,EDGE_DISTINCT,COMPAT_LEGACY,32,0,&F);
    printf("|L|=%ld\n", (long)L.n);
    for(slong t=0;t<L.n;t++) printf("%lu %lu %lu\n", L.e[t].d, L.e[t].ja, L.e[t].jb);
    if(getenv("CLAW_CFSTATS")) fprintf(stderr,
        "[cf] l=2: calls=%ld parent_known=%ld deflated=%ld fallback=%ld | l=3: calls=%ld parent_known=%ld deflated=%ld fallback=%ld | reasons cbrt=%ld verify=%ld dup=%ld\n",
        CF_C2+CF_FB2, CF_HP2, CF_DEFL2, CF_FB2,
        CF_C3+CF_FB3, CF_HP3, CF_DEFL3, CF_FB3,
        CF_R_CBRT, CF_R_VERIFY, CF_R_DUP);
    if(getenv("CLAW_RFSTATS")){ fprintf(stderr,"[rf] total=%ld",RF_CNT);
        for(int l=2;l<40;l++) if(RF_L[l]) fprintf(stderr," l%d=%ld",l,RF_L[l]);
        fprintf(stderr,"\n[prof] rootfind=%.4f specialize=%.4f rest=%.4f claw=%.4f\n",PROF[0],PROF[1],PROF[2],PROF[3]);
        fprintf(stderr,"[rfT]"); for(int l=2;l<40;l++) if(RF_L[l]) fprintf(stderr," l%d=%.4f",l,RF_T[l]);
        fprintf(stderr,"\n"); }
    if(getenv("CLAW_COUNT")) fprintf(stderr,
        "[tor] TOR_CALLS=%ld fb_deep(level>D)=%ld fb_cretry=%ld trie_nodes=%ld "
        "gcds=%ld poly_exps=%ld chain_calls=%ld\n",
        TOR_CALLS, TOR_FB_DEEP, TOR_FB_ATT, TOR_NODES, G_CNT, RM_EXP, CH_CALLS);
    list_clear(&L); field_clear(&F);
    return 0;
}
