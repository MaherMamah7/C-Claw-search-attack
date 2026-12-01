#include "field.h"
#include "attack.h"
#include "claw_prof.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
/* usage: claw p s a b B X [compat=legacy|strict]
   Prints SOLVED/NOSOLVE and, if solved, the chain for external verification. */
int main(int argc,char**argv){
    if(argc<7){ fprintf(stderr,"usage: %s p s a b B X [legacy|strict]\n",argv[0]); return 1; }
    ulong p=strtoull(argv[1],0,10), s=strtoull(argv[2],0,10);
    ulong a=strtoull(argv[3],0,10), b=strtoull(argv[4],0,10);
    ulong B=strtoull(argv[5],0,10), X=strtoull(argv[6],0,10);
    int compat=COMPAT_LEGACY;
    if(argc>7 && !strcmp(argv[7],"strict")) compat=COMPAT_STRICT;
    field_t F; field_init(&F,p,s);
    solution_t S;
    run_attack(&S,a,b,B,X,EDGE_DISTINCT,compat,32,&F);
    if(!S.solved){ printf("NOSOLVE\n"); }
    else{
        printf("SOLVED %lu %ld %ld\n", S.deg, (long)S.entries, (long)S.nedges);
        printf("%lu %lu\n", S.jsa[0], S.jsb[0]);
        for(slong k=0;k<S.nedges;k++)
            printf("%lu %lu %lu\n", S.ls[k], S.jsa[k+1], S.jsb[k+1]);
    }
    if(getenv("CLAW_RFSTATS")){ fprintf(stderr,"[rf] total=%ld",RF_CNT);
        for(int l=2;l<40;l++) if(RF_L[l]) fprintf(stderr," l%d=%ld",l,RF_L[l]);
        fprintf(stderr,"\n[prof] rootfind=%.4f specialize=%.4f rest=%.4f claw=%.4f\n",
            PROF[0],PROF[1],PROF[2],PROF[3]); }
    solution_clear(&S); field_clear(&F);
    return 0;
}
