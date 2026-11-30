#include "field.h"
#include "attack.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
/* Faithful NAIVE original attack (mirrors attack_orig.py):
   per-node modular-polynomial specialization (no batched multipoint tree) +
   generic FLINT root-finding per node (equivalent to Sage's .roots()).
   Forces FLINT backend (CLAW_FLAT off) and crossover=inf (per-node eval). */
int main(int argc,char**argv){
    if(argc<7){ fprintf(stderr,"usage: %s p s a b B X\n",argv[0]); return 1; }
    unsetenv("CLAW_FLAT");                 /* force FLINT roots, not flat-Montgomery */
    ulong p=strtoull(argv[1],0,10), s=strtoull(argv[2],0,10);
    ulong a=strtoull(argv[3],0,10), b=strtoull(argv[4],0,10);
    ulong B=strtoull(argv[5],0,10), X=strtoull(argv[6],0,10);
    field_t F; field_init(&F,p,s);
    solution_t S;
    /* crossover = huge => modpoly_eval_cols always does per-point Horner (no tree) */
    run_attack(&S,a,b,B,X,EDGE_DISTINCT,COMPAT_LEGACY,(slong)1<<30,&F);
    if(!S.solved){ printf("NOSOLVE\n"); }
    else{
        printf("SOLVED %lu %ld %ld\n", S.deg, (long)S.entries, (long)S.nedges);
        printf("%lu %lu\n", S.jsa[0], S.jsb[0]);
        for(slong k=0;k<S.nedges;k++) printf("%lu %lu %lu\n", S.ls[k], S.jsa[k+1], S.jsb[k+1]);
    }
    solution_clear(&S); field_clear(&F);
    return 0;
}
