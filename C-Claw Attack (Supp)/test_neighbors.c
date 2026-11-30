#include "field.h"
#include "modpoly.h"
#include <stdio.h>
#include <stdlib.h>
/* usage: test_neighbors p s a b   -- prints "l ja jb" for each neighbor */
int main(int argc, char **argv){
    if (argc < 5){ fprintf(stderr,"usage: %s p s a b\n",argv[0]); return 1; }
    ulong p=strtoull(argv[1],0,10), s=strtoull(argv[2],0,10);
    ulong a=strtoull(argv[3],0,10), b=strtoull(argv[4],0,10);
    field_t F; field_init(&F,p,s);
    fq_nmod_t j; fq_nmod_init(j,F.ctx); field_set_ab(j,a,b,&F);
    int ls[] = {2,3,5,7};
    for (int li=0; li<4; li++){
        modpoly_l_t M; if(!modpoly_load(&M, ls[li], &F)) continue;
        slong cap = 64; fq_nmod_struct *out = flint_malloc(sizeof(fq_nmod_struct)*cap);
        for (slong i=0;i<cap;i++) fq_nmod_init(out+i, F.ctx);
        slong n = modpoly_neighbors(out, cap, &M, j, &F);
        for (slong i=0;i<n;i++){ ulong ra,rb; field_get_ab(&ra,&rb,out+i,&F);
            printf("%d %lu %lu\n", ls[li], ra, rb); }
        for (slong i=0;i<cap;i++) fq_nmod_clear(out+i, F.ctx);
        flint_free(out); modpoly_clear(&M,&F);
    }
    fq_nmod_clear(j,F.ctx); field_clear(&F);
    return 0;
}
