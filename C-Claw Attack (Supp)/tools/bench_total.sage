# Total attack speedup: original batched C-FLINT (increasing order) -> current best
# (flat + torus + closed forms, decreasing order), decomposed. Same curves, same (B,X).
# usage: p s B X N
from sage.all import *
proof.all(False)
import subprocess, sys, os, time, statistics as st
from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial
BIN=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","claw"))
p=Integer(sys.argv[1]); s=Integer(sys.argv[2])
B=int(sys.argv[3]); X=int(sys.argv[4]); N=int(sys.argv[5])
F=GF((p,2),modulus=[-s,0,1],name='T'); T=F.gen()
CFG=[
 ("1 FLINT inc (original)", {"CLAW_FLAT":"0","CLAW_LORDER":"inc"}),
 ("2 FLINT desc",           {"CLAW_FLAT":"0"}),
 ("3 flat+torus desc",      {"CLAW_FLAT":"1","CLAW_TORUS":"1","CLAW_CLOSED":"0"}),
 ("4 +closed forms (best)", {"CLAW_FLAT":"1","CLAW_TORUS":"1","CLAW_CLOSED":"1"}),
]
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
def run(a,b,env):
    e=dict(os.environ); e.update(env); t0=time.time()
    out=subprocess.check_output([BIN,str(p),str(int(s)),str(a),str(b),str(B),str(X)],env=e).decode().splitlines()
    return out, time.time()-t0
print(f"ATTACK p={p} (2^{float(log(p,2)):.1f}) B={B} X={X} N={N} curves")
Ts={k:[] for k,_ in CFG}; ok=True; nsolv=0
for i in range(N):
    j0=gen(10007*i+5); a,b=coords(j0); line=f"  curve{i:2d}:"; stat=[]
    for k,env in CFG:
        L,t=run(a,b,env); Ts[k].append(t)
        if not verify(L,j0): ok=False
        stat.append(L[0].split()[0]); line+=f" {k.split()[0]}={t:7.3f}s"
    if len(set(stat))>1: ok=False; line+=f"  STATUS-DISAGREE{stat}"
    if stat[0]=="SOLVED": nsolv+=1
    print(line+f" [{stat[0]}]"); sys.stdout.flush()
print(f"\nsolved {nsolv}/{N}; all chains verified={ok}")
med={k:float(st.median(v)) for k,v in Ts.items()}
for k,_ in CFG: print(f"  {k:24s} median={med[k]:8.3f}s  total={sum(Ts[k]):8.3f}s")
base=CFG[0][0]; best=CFG[-1][0]
print(f"\n  TOTAL: {base} -> {best}")
print(f"    median {med[base]/med[best]:6.1f}x     total {sum(Ts[base])/sum(Ts[best]):6.1f}x")
print("  decomposition (median):")
for i in range(1,len(CFG)):
    a_,b_=CFG[i-1][0],CFG[i][0]
    print(f"    {a_} -> {b_}: {med[a_]/med[b_]:5.2f}x")
