#ifndef CLAW_PROF_H
#define CLAW_PROF_H
/* Root-finding counters are always on (one increment per call).
   Per-l timings and the profile buckets require -DCLAW_PROF. */
extern long   RF_CNT;        /* total root-findings */
extern long   RF_L[40];      /* root-findings per l */
extern double RF_T[40];      /* seconds in root-finding per l   (CLAW_PROF) */
extern double PROF[4];       /* 0 root-find, 1 specialize, 2 rest, 3 claw/hash */
#ifdef CLAW_PROF
#include <time.h>
static inline double cp_now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec + 1e-9*t.tv_nsec; }
#define CP_T(bucket,...) do{ double _t=cp_now(); __VA_ARGS__; PROF[bucket]+=cp_now()-_t; }while(0)
#define CP_TL(bucket,l,...) do{ double _t=cp_now(); __VA_ARGS__; double _d=cp_now()-_t; \
    PROF[bucket]+=_d; RF_T[(l)<40?(l):39]+=_d; }while(0)
#else
#define CP_T(bucket,...) do{ __VA_ARGS__; }while(0)
#define CP_TL(bucket,l,...) do{ __VA_ARGS__; }while(0)
#endif
#endif
