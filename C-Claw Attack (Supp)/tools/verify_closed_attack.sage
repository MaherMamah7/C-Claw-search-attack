# Attack-level: closed ON vs OFF on the same instances; every chain verified in Sage.
# usage: sage verify_closed_attack.sage p s B X N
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
def run(a,b,closed):
    e=dict(os.environ,CLAW_FLAT="1",CLAW_CLOSED=closed)
    t0=time.time()
    out=subprocess.check_output([BIN,str(p),str(int(s)),str(a),str(b),str(B),str(X)],env=e).decode().splitlines()
    return out, time.time()-t0
print(f"p={p} s={s} B={B} X={X} N={N}")
ok=True; ton=toff=0.0
for i in range(N):
    j0=gen(10007*i+5); a,b=coords(j0)
    Lon,t1=run(a,b,"1"); Loff,t0_=run(a,b,"0"); ton+=t1; toff+=t0_
    von=verify(Lon,j0); voff=verify(Loff,j0)
    same_status = Lon[0].split()[0]==Loff[0].split()[0]
    if not(von and voff and same_status): ok=False
    print(f"  curve{i}: ON={Lon[0].split()[0]}({t1:.2f}s) OFF={Loff[0].split()[0]}({t0_:.2f}s) "
          f"chainON={'ok' if von else 'BAD'} chainOFF={'ok' if voff else 'BAD'} status_match={same_status}")
print(f"total: ON={ton:.2f}s OFF={toff:.2f}s  speedup={toff/ton:.2f}x")
print("RESULT:", "ALL OK" if ok else "FAILURE")
