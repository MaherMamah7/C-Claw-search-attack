# 3-way list identity: closed forms ON vs OFF vs FLINT, in both prime orders.
# usage: sage verify_closed.sage p s B X
from sage.all import *
proof.all(False)
import subprocess, sys, os
BIN=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","test_list"))
p=Integer(sys.argv[1]); s=Integer(sys.argv[2])
B=int(sys.argv[3]); X=int(sys.argv[4])
assert not GF(p)(s).is_square(), "s must be a non-square"
F=GF((p,2),modulus=[-s,0,1],name='T')
set_random_seed(777)
E=special_supersingular_curve(F)
for _ in range(3*p.nbits()): E=choice(E.isogenies_prime_degree(2)).codomain()
j=E.j_invariant(); a,b=[int(x) for x in (list(j.polynomial())+[0,0])[:2]]
def run(env):
    e=dict(os.environ); e.update(env)
    out=subprocess.check_output([BIN,str(p),str(int(s)),str(a),str(b),str(B),str(X)],env=e).decode()
    L=out.splitlines()
    return L[0], sorted(L[1:])
print(f"p={p} s={s} B={B} X={X}  j=({a},{b})")
allok=True
for order,lo in (("desc",{}),("inc",{"CLAW_LORDER":"inc"})):
    cfg={
      "closedON":dict(lo,CLAW_FLAT="1",CLAW_CLOSED="1"),
      "closedOFF":dict(lo,CLAW_FLAT="1",CLAW_CLOSED="0"),
      "FLINT":dict(lo,CLAW_FLAT="0"),
    }
    res={k:run(v) for k,v in cfg.items()}
    base=res["FLINT"]
    print(f"  [{order}] " + "  ".join(f"{k}:{v[0]}" for k,v in res.items()))
    ok=all(v[0]==base[0] and v[1]==base[1] for v in res.values())
    if not ok:
        allok=False
        for k,v in res.items():
            if v[0]!=base[0] or v[1]!=base[1]: print(f"    MISMATCH {k} vs FLINT")
    print(f"    3-way byte-identical: {'YES' if ok else 'NO'}")
print("RESULT:", "ALL OK" if allok else "FAILURE")
