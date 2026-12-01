# C4: full attack, same fixed-seed instances, original C/FLINT vs final config.
# usage: sage c4_attack.sage p s B X N
from sage.all import *
proof.all(False)
import subprocess, sys, os, time
from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial
BIN=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","claw"))
p=Integer(sys.argv[1]); s=Integer(sys.argv[2])
B=int(sys.argv[3]); X=int(sys.argv[4]); N=int(sys.argv[5])
F=GF((p,2),modulus=[-s,0,1],name='T'); T=F.gen()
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
import os as _os
TOR = _os.environ.get("CFG_TORUS","1")=="1"
CFG=[("a FLINT inc (original)", {"CLAW_LORDER":"inc"}),
     ("b "+("torus" if TOR else "m=4")+"+closed desc",
      ({"CLAW_FLAT":"1","CLAW_TORUS":"1"} if TOR else {"CLAW_FLAT":"1"}))]
print(f"C4  p={p} B={B} X={X}  N={N} instances (seeds 10007*i+5)")
tot={k:0.0 for k,_ in CFG}; solved={k:0 for k,_ in CFG}; okall=True; disagree=0
for i in range(N):
    j0=gen(10007*i+5); a,b=coords(j0); st={}
    for k,env in CFG:
        e=dict(os.environ); e.update(env)
        t0=time.time()
        L=subprocess.check_output([BIN,str(p),str(int(s)),str(a),str(b),str(B),str(X)],env=e).decode().splitlines()
        dt=time.time()-t0; tot[k]+=dt
        st[k]=L[0].split()[0]
        if st[k]=="SOLVED": solved[k]+=1
        if not verify(L,j0): okall=False; print(f"  !! chain FAILED verification: instance {i} cfg {k}")
    if len(set(st.values()))>1: disagree+=1
    if i%10==9: print(f"  ...{i+1}/{N} done",flush=True)
print()
for k,_ in CFG:
    print(f"  {k:<24} solved {solved[k]:>3}/{N}   total {tot[k]:9.3f}s   mean {tot[k]/N:8.4f}s/instance")
ka,kb=CFG[0][0],CFG[1][0]
print(f"\n  speedup (total) {tot[ka]/tot[kb]:.1f}x    speedup (mean) {tot[ka]/N/(tot[kb]/N):.1f}x")
print(f"  solved-status disagreements: {disagree}")
print(f"  all chains verify in Sage: {okall}")
if not okall or disagree:
    sys.exit("verification failed or the two configurations disagree")
