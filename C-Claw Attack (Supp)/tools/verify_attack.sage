# Drive the C attack (claw) with Sage-generated instances, rerandomize until a
# claw is found, then VERIFY the C-returned chain in Sage.
from sage.all import *
proof.all(False)
from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial
import subprocess, sys
bits = int(sys.argv[1]) if len(sys.argv)>1 else 34
p = previous_prime(2**bits)
s = GF(p).one()
while s.is_square(): s += 1
F = GF((p,2), modulus=[-s,0,1], name='T')
T = F.gen()
B = int(ceil(exp(1/3*sqrt(log(p/2)))))
X = int(ceil(sqrt(RR(B))*(p/2)**(1/6)))
def elt(a,b): return F(a) + F(b)*T
def ab(e): return [int(x) for x in (list(e.polynomial())+[0,0])[:2]]
set_random_seed(2024)
tries=0
while True:
    tries += 1
    E = special_supersingular_curve(F)
    for _ in range(3*p.bit_length()): E = choice(E.isogenies_prime_degree(2)).codomain()
    a,b = ab(E.j_invariant())
    out = subprocess.check_output(["./claw",str(p),str(int(s)),str(a),str(b),str(B),str(X)]).decode().splitlines()
    if out[0]=="NOSOLVE": continue
    hdr = out[0].split()
    deg=int(hdr[1]); entries=int(hdr[2]); ne=int(hdr[3])
    j0 = elt(*map(int, out[1].split()))
    chain=[j0]; ls=[]
    for k in range(ne):
        l,ja,jb = map(int, out[1+1+k].split())
        ls.append(l); chain.append(elt(ja,jb))
    # VERIFY
    assert chain[0]==E.j_invariant(), "start != j(E)"
    assert chain[-1]==E.j_invariant()**p, "end != j(E)^p"
    for k in range(ne):
        assert classical_modular_polynomial(ls[k])(chain[k],chain[k+1])==0, f"bad edge {k}"
    assert prod(ls)==deg
    print(f"p=2^{bits} B={B} X={X}: SOLVED after {tries} instance(s)")
    print(f"  VERIFIED valid E->E^(p): degree={deg}=prod{ls} ~ p^{float(RR(log(deg,p))):.3f}, |L|={entries}")
    break
