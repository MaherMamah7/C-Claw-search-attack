# Configuration 3b (binary Cantor-Zassenhaus splitting with our flat Montgomery
# arithmetic, increasing prime order, closed forms off) measured side by side
# with configuration b (our final configuration) on the SAME instances in the
# SAME session, so the algorithmic ratio 3b -> b is internally consistent.
# Configuration a (FLINT, increasing order) comes from results/attack_*.txt.
#
# Instance generation is byte-identical to tools/c4_attack.sage: same seeds
# 10007*i+5 and the same 2-isogeny walk.
#
# usage: sage c4_attack_binary.sage p s B X N torus(0|1)
from sage.all import *
proof.all(False)
import subprocess, sys, os, time
from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial
HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.abspath(os.path.join(HERE,".."))
BIN=os.path.join(ROOT,"claw")
p=Integer(sys.argv[1]); s=Integer(sys.argv[2])
B=int(sys.argv[3]); X=int(sys.argv[4]); N=int(sys.argv[5])
TOR=(len(sys.argv)>6 and sys.argv[6]=="1")
F=GF((p,2),modulus=[-s,0,1],name='T'); T=F.gen()

# Scrub every CLAW_* from the inherited environment, so each configuration is
# exactly what is printed below and nothing leaks in from the shell.
BASE={k:v for k,v in os.environ.items() if not k.startswith("CLAW_")}
E3B=dict(BASE, CLAW_FLAT="1", CLAW_BINARY="1", CLAW_LORDER="inc", CLAW_CLOSED="0")
EB =dict(BASE, CLAW_FLAT="1", CLAW_TORUS="1") if TOR else dict(BASE, CLAW_FLAT="1")
assert "CLAW_TORUS" not in E3B, "3b must not enable the torus"
def envstr(e): return " ".join("%s=%s"%(k,e[k]) for k in sorted(e) if k.startswith("CLAW_")) or "(no CLAW_* set)"

print("C4-3b  p=%d s=%d  B=%d X=%d  N=%d instances (seeds 10007*i+5)"%(p,s,B,X,N))
print("  config 3b : %s"%envstr(E3B))
print("              CLAW_TORUS unset: %s   (binary splitting, our arithmetic, increasing order)"
      %("yes" if "CLAW_TORUS" not in E3B else "NO"))
print("  config b  : %s"%envstr(EB))
print("              %s, decreasing order, closed forms on"%("torus" if TOR else "m=4"))
sys.stdout.flush()
try:
    lz=subprocess.check_output(["sh",os.path.join(HERE,"lzinfo.sh"),str(p),str(int(s))],
                               cwd=ROOT).decode().rstrip()
    print(lz)
except Exception as ex:
    print("  [lz] unavailable: %s"%ex)
print(); sys.stdout.flush()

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
def run(env,a,b):
    t0=time.time()
    L=subprocess.check_output([BIN,str(p),str(int(s)),str(a),str(b),str(B),str(X)],
                              env=env).decode().splitlines()
    return L, time.time()-t0

tot={"3b":0.0,"b":0.0}; solved={"3b":0,"b":0}; okall=True; disagree=0
for i in range(N):
    j0=gen(10007*i+5); a,b=coords(j0)
    L3,t3=run(E3B,a,b); tot["3b"]+=t3
    Lb,tb=run(EB ,a,b); tot["b" ]+=tb
    s3=L3[0].split()[0]; sb=Lb[0].split()[0]
    if s3=="SOLVED": solved["3b"]+=1
    if sb=="SOLVED": solved["b"]+=1
    if s3!=sb: disagree+=1
    if not verify(L3,j0): okall=False; print("  !! 3b chain FAILED verification: instance %d"%i,flush=True)
    if not verify(Lb,j0): okall=False; print("  !! b  chain FAILED verification: instance %d"%i,flush=True)
    if i%10==9: print("  ...%d/%d done"%(i+1,N),flush=True)
print()
print("  3b binary inc (our arithmetic)   solved %3d/%d   total %9.3fs   mean %8.4fs/instance"
      %(solved["3b"],N,tot["3b"],tot["3b"]/N))
print("  b  %-27s solved %3d/%d   total %9.3fs   mean %8.4fs/instance"
      %(("torus+closed desc" if TOR else "m=4+closed desc"),solved["b"],N,tot["b"],tot["b"]/N))
print()
print("  algorithmic ratio 3b -> b : %.1fx  (same session, same instances)"%(tot["3b"]/tot["b"]))
print("  solved-status disagreements 3b vs b: %d"%disagree)
print("  all chains verify in Sage: %s"%okall)
if not okall or disagree:
    sys.exit("verification failed or the two configurations disagree")
