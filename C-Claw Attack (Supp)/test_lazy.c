#include "roots_mont.h"
#include <stdio.h>
#include <stdlib.h>
/* lazy vs eager, bit-identical, across prime sizes and s values */
int main(void){
    struct { const char*name; unsigned long long p; } PR[] = {
        {"~2^45   3*2^43-1",    26388279066623ULL},
        {"~2^50.3 5*2^48-1",    1407374883553279ULL},
        {"~2^54            ",   18014398509481951ULL},
        {"~2^55.4 41*2^50-1",   46161896180547583ULL},
        {"~2^59            ",   576460752303423433ULL},
        {"~2^62            ",   4611686018427387847ULL},
        {"~2^63   2^63-25   ",  9223372036854775783ULL},
    };
    int fail=0;
    for(unsigned i=0;i<sizeof(PR)/sizeof(PR[0]);i++){
        printf("%s  p=%llu\n", PR[i].name, PR[i].p);
        for(unsigned long long s=2; s<=13; s++){
            rm_lazy_test_init(PR[i].p, s);
            int K=roots_mont_lzk();
            int b1=rm_lazy_selftest(32, 3, 0);     /* random coefficients */
            int b2=rm_lazy_selftest(32, 1, 1);     /* worst case: all p-1  */
            if(b1>0||b2>0) fail=1;
            if(b1<0) printf("   s=%-3llu K=%-9d lazy OFF (eager only)\n", s, K);
            else printf("   s=%-3llu K=%-9d random:%s worst:%s\n", s, K,
                   b1?"FAIL":"ok", b2?"FAIL":"ok");
        }
    }
    printf("\n%s\n", fail?"LAZY SELFTEST FAILED":"LAZY SELFTEST: ALL BIT-IDENTICAL");
    return fail;
}
