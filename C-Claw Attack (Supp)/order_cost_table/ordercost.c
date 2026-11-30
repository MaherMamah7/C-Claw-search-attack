/* Weighted cost of the list construction in increasing vs decreasing prime order,
   for R(l) = (l+1)^2, by depth-first enumeration of all B-smooth d <= X.
   Per entry of degree d (nu(d) entries): increasing order root-finds every prime l with
   P+(d) <= l <= min(B, X/d); decreasing order every prime l <= min(P-(d), X/d).
   Prints T_up/T_down for schoolbook arithmetic, R(l) = (l+1)^2, and for Karatsuba arithmetic,
   R(l) = (l+1)^(log2 3); the counts do not depend on R.
   usage: ordercost B X */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int P[1000], r; static double X; static double Rpre[1001], Kpre[1001]; /* prefix sums of R(P[i]) for the two cost models */
static long double Tup=0, Tdn=0, Kup=0, Kdn=0, Lsize=0, Nup=0, Ndn=0; static long long nodes=0;
static int idx_le(double y){ /* number of primes <= y */ int lo=0,hi=r; while(lo<hi){int m=(lo+hi)/2; if(P[m]<=y) lo=m+1; else hi=m;} return lo; }
/* d: current degree, w: nu(d), lo: index of smallest prime in d (r if d=1), last: index of largest prime used so far.
   Recursion adds primes with index >= last (nondecreasing), so P-(d) is the first prime added. */
static void dfs(double d, long double w, int minidx, int maxidx, int start){
    nodes++; Lsize+=w;
    int k=idx_le(X/d);                       /* primes l with l*d <= X: indices < k */
    /* increasing: indices from max(maxidx,0) .. k-1 (maxidx = index of P+(d); for d=1 all) */
    int a = (maxidx<0)?0:maxidx; if(k>a){ Tup+=w*(Rpre[k]-Rpre[a]); Kup+=w*(Kpre[k]-Kpre[a]); Nup+=w*(k-a); }
    /* decreasing: indices 0 .. min(minidx, k-1) */
    int b = (minidx<0)? k : ((minidx+1<k)?minidx+1:k); if(b>0){ Tdn+=w*Rpre[b]; Kdn+=w*Kpre[b]; Ndn+=w*b; }
    for(int i=start;i<r;i++){
        double q=P[i]; if(d*q>X) break;
        double dd=d*q; long double ww=w*(q+1);   /* nu(q*d) for q not dividing d */
        int mi=(minidx<0)?i:minidx;
        while(dd<=X){
            dfs(dd, ww, mi, i, i+1);
            dd*=q; ww*=q;
        }
    }
}
int main(int argc,char**argv){
    int B=atoi(argv[1]); X=atof(argv[2]);
    for(int n=2;n<=B;n++){ int ok=1; for(int k=2;k*k<=n;k++) if(n%k==0){ok=0;break;} if(ok) P[r++]=n; }
    Rpre[0]=Kpre[0]=0; for(int i=0;i<r;i++){ Rpre[i+1]=Rpre[i]+(double)(P[i]+1)*(P[i]+1);
        Kpre[i+1]=Kpre[i]+pow(P[i]+1, log2(3.0)); }
    dfs(1.0,1.0L,-1,-1,0);
    printf("B=%d (r=%d) X=%.4g  |L|=%.4Lg  calls up=%.4Lg down=%.4Lg  T_up/T_down=%.3Lf (Karatsuba %.3Lf)  smooth d enumerated=%lld\n",
        B,r,X,Lsize,Nup,Ndn,Tup/Tdn,Kup/Kdn,nodes);
    return 0; }