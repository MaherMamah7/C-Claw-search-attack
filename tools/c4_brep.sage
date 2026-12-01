# Repeated runs of configuration b only (our final configuration), on the same
# 40 instances as the attack parts, R times.  No FLINT baseline.  Instances are
# generated once and reused across repetitions; chains are verified in Sage on
# the first repetition only.
#   usage: sage c4_brep.sage p s B X N R torus(0|1)
from sage.all import *
proof.all(False)
import subprocess, sys, os, time
from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial
HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.abspath(os.path.join(HERE,".."))
BIN=os.path.join(ROOT,"claw")
p=Integer(sys.argv[1]); s=Integer(sys.argv[2])
B=int(sys.argv[3]); X=int(sys.argv[4]); N=int(sys.argv[5]); R=int(sys.argv[6])
TOR=(len(sys.argv)>7 and sys.argv[7]=="1")
F=GF((p,2),modulus=[-s,0,1],name='T'); T=F.gen()
BASE={k:v for k,v in os.environ.items() if not k.startswith("CLAW_")}
EB=dict(BASE, CLAW_FLAT="1", CLAW_TORUS="1") if TOR else dict(BASE, CLAW_FLAT="1")
def envstr(e): return " ".join("%s=%s"%(k,e[k]) for k in sorted(e) if k.startswith("CLAW_"))
print("BREP  p=%d s=%d  B=%d X=%d  N=%d instances  R=%d repetitions"%(p,s,B,X,N,R))
print("  config b : %s   (%s, decreasing order, closed forms on)"
      %(envstr(EB),"torus" if TOR else "m=4"))
sys.stdout.flush()
try:
    print(subprocess.check_output(["sh",os.path.join(HERE,"lzinfo.sh"),str(p),str(int(s))],
                                  cwd=ROOT).decode().rstrip())
except Exception as ex:
    print("  [lz] unavailable: %s"%ex)
sys.stdout.flush()
def coords(e): return [int(x) for x in (list(e.polynomial())+[0,0])[:2]]
def gen(seed):
    set_random_seed(seed); E=special_supersingular_curve(F)
    for _ in range(3*p.nbits()): E=choice(E.isogenies_prime_degree(2)).codomain()
    return E.j_invariant()
def verify(L,j0):
    if L[0].split()[0]!="SOLVED": return True
    ne=int(L[0].split()[3]); cur=F(int(L[1].split()[0]))+F(int(L[1].split()[1]))*T
    if cur!=j0: return False
    for k in range(ne):
        l,ja,jb=map(int,L[2+k].split()); nj=F(ja)+F(jb)*T
        if classical_modular_polynomial(l)(cur,nj)!=0: return False
        cur=nj
    return cur==j0**p
# instances once, reused for every repetition
print("  generating %d instances (seeds 10007*i+5) ..."%N, flush=True)
INST=[]
for i in range(N):
    j0=gen(10007*i+5); a,b=coords(j0); INST.append((j0,a,b))
totals=[]; solved=None; okall=True
for rep in range(1,R+1):
    t0=time.time(); sol=0; outs=[]
    for (j0,a,b) in INST:
        L=subprocess.check_output([BIN,str(p),str(int(s)),str(a),str(b),str(B),str(X)],
                                  env=EB).decode().splitlines()
        if L[0].split()[0]=="SOLVED": sol+=1
        if rep==1: outs.append((L,j0))
    tt=time.time()-t0; totals.append(tt)
    if rep==1:
        for L,j0 in outs:
            if not verify(L,j0): okall=False
        solved=sol
        print("  rep %d: total %8.3fs   solved %d/%d   chains verified: %s"%(rep,tt,sol,N,okall),flush=True)
    else:
        if sol!=solved: print("  rep %d: WARNING solved count changed: %d vs %d"%(rep,sol,solved),flush=True)
        print("  rep %d: total %8.3fs"%(rep,tt),flush=True)
mn=min(totals)
print()
print("  all %d totals (s): %s"%(R," ".join("%.3f"%t for t in totals)))
print("  minimum total   : %.3fs"%mn)
print("  mean per instance at the minimum: %.4fs"%(mn/N))
print("  solved %d/%d   chains verified (rep 1 only): %s"%(solved,N,okall))
