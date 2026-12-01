# Start curves for P7 and P8, Sage seed 31337, exactly as for P1-P6.
from sage.all import *
proof.all(False)
for (p,s,nm) in [(246290604621823,3,'P7'),(281474976710563,2,'P8')]:
    p=Integer(p)
    assert p.is_prime() and not GF(p)(s).is_square()
    F=GF((p,2),modulus=[-s,0,1],name='T')
    set_random_seed(31337)
    E=special_supersingular_curve(F)
    for _ in range(3*p.nbits()): E=choice(E.isogenies_prime_degree(2)).codomain()
    j=E.j_invariant(); a,b=[int(x) for x in (list(j.polynomial())+[0,0])[:2]]
    print("%s %d %d %d %d"%(nm,p,s,a,b))
