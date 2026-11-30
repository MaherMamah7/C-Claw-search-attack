# Generate a random supersingular instance and reference neighbor sets,
# then run the C binary on the same instance and diff.
from sage.all import *
proof.all(False)
from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial
import subprocess, sys
bits = int(sys.argv[1]) if len(sys.argv)>1 else 30
p = previous_prime(2**bits)
s = GF(p).one()
while s.is_square(): s += 1
F = GF((p,2), modulus=[-s,0,1], name='T')
set_random_seed(12345)
E = special_supersingular_curve(F)
for _ in range(3*p.bit_length()): E = choice(E.isogenies_prime_degree(2)).codomain()
j = E.j_invariant()
a,b = (list(j.polynomial()) + [0,0])[:2]
a,b = int(a), int(b)
print(f"instance: p={p} s={int(s)} j=({a},{b})")
RV = F['V']; V = RV.gen()
ref = []
for l in [2,3,5,7]:
    P = classical_modular_polynomial(l)(j, V)
    for r in P.roots(multiplicities=False):
        ra,rb = (list(r.polynomial())+[0,0])[:2]
        ref.append((l,int(ra),int(rb)))
ref = sorted(ref)
out = subprocess.check_output(["./test_neighbors",str(p),str(int(s)),str(a),str(b)]).decode()
cres = sorted(tuple(map(int,line.split())) for line in out.strip().splitlines())
print(f"reference neighbors: {len(ref)}   C neighbors: {len(cres)}")
if ref==cres: print("MATCH: C neighbors == Sage neighbors")
else:
    print("MISMATCH"); 
    print(" in Sage not C:", sorted(set(ref)-set(cres))[:8])
    print(" in C not Sage:", sorted(set(cres)-set(ref))[:8])
