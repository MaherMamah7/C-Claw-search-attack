/* Primitive-operation timings underlying the m-way splitting cost model:
   one modular squaring, one modular multiplication, one polynomial gcd and
   one F_{p^2} inversion, per degree, plus the gcd/squaring ratio.
   The gcd/squaring ratio is what decides the optimal split width m: each extra
   character class costs one gcd, each halving of the exponent saves squarings.

   Build:
       clang -O2 -Wall -Iinclude $(pkg-config --cflags flint) \
             src/field.c src/modpoly.c src/roots_mont.c gs.c -o gs \
             $(pkg-config --libs flint) -lmpfr -lgmp
   or:  make gs

   Run: PP=<prime> SS=<non-square> [CLAW_LAZY=0] ./gs                        */
#include "field.h"
#include "roots_mont.h"
#include <stdio.h>
#include <stdlib.h>
int main(void){
    const char*ps=getenv("PP"); const char*ss=getenv("SS");
    uint64_t p = ps? strtoull(ps,0,10) : 5805421394657279ULL;
    uint64_t s = ss? strtoull(ss,0,10) : 13ULL;
    field_t F; field_init(&F,p,s); roots_mont_init(p,s);
    int lazy=roots_mont_lazy_ok();
    printf("p=%llu s=%llu   LAZY_OK=%d (LZ_K=%d)   CLAW_LAZY=%s\n",
        (unsigned long long)p,(unsigned long long)s,lazy,roots_mont_lzk(),
        getenv("CLAW_LAZY")?getenv("CLAW_LAZY"):"(unset)");
    printf("\n%-4s %-5s %10s %10s %10s %10s %12s\n",
        "l","deg","sqr (us)","mul (us)","gcd (us)","inv (us)","gcd/sqr");
    const int LS[]={5,7,11,13,19,31}, DS[]={6,8,12,14,20,32};
    for(int i=0;i<6;i++){
        double sq,mul,gc,inv;
        rm_micro_times(DS[i],&sq,&mul,&gc,&inv);
        printf("%-4d %-5d %10.4f %10.4f %10.4f %10.4f %12.2f\n",
               LS[i],DS[i],sq,mul,gc,inv,gc/sq);
    }
    field_clear(&F); return 0;
}
