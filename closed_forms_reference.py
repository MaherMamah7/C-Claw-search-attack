# Usage: <supersingular j pairs "ja jb" on stdin> | python3 closed_forms_reference.py p s path/to/include/modpoly_data.h
# Exact-arithmetic reference for Cardano (Phi_2) and Ferrari (Phi_3) over F_{p^2}=F_p[T]/(T^2-s).
# Closed-form roots of Phi_2(j,U) (Cardano) and Phi_3(j,U) (Ferrari) over F_{p^2}=F_p[T]/(T^2-s),
# checked against the true root sets on supersingular j.  Pure Python, small primes only (cost check is elsewhere).
import sys, random, re
p=int(sys.argv[1]); s=int(sys.argv[2]); SRC=sys.argv[3]
class E:
    __slots__=("a","b")
    def __init__(s_,a,b=0): s_.a=a%p; s_.b=b%p
    def __add__(x,y): y=y if isinstance(y,E) else E(y); return E(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x): return E(-x.a,-x.b)
    def __sub__(x,y): y=y if isinstance(y,E) else E(y); return E(x.a-y.a,x.b-y.b)
    def __rsub__(x,y): return E(y)-x
    def __mul__(x,y):
        y=y if isinstance(y,E) else E(y); return E(x.a*y.a+s*x.b*y.b, x.a*y.b+x.b*y.a)
    __rmul__=__mul__
    def __eq__(x,y): y=y if isinstance(y,E) else E(y); return x.a==y.a and x.b==y.b
    def __hash__(x): return hash((x.a,x.b))
    def __pow__(x,e):
        r=E(1); b=x
        while e:
            if e&1: r=r*b
            b=b*b; e>>=1
        return r
    def inv(x): return x**(p*p-2)
    def __truediv__(x,y): y=y if isinstance(y,E) else E(y); return x*y.inv()
    def iszero(x): return x.a==0 and x.b==0
q=p*p
def sqrt2(x):                       # square root in F_{p^2} (Tonelli-Shanks in the cyclic group of order q-1)
    if x.iszero(): return E(0)
    assert x**((q-1)//2)==E(1), "not a square"
    t,e=q-1,0
    while t%2==0: t//=2; e+=1
    z=E(random.randrange(p),random.randrange(p))
    while z**((q-1)//2)==E(1): z=E(random.randrange(p),random.randrange(p))
    c=z**t; r=x**((t+1)//2); tt=x**t; m=e
    while not tt==E(1):
        i,t2=0,tt
        while not t2==E(1): t2=t2*t2; i+=1
        b=c**(2**(m-i-1)); r=r*b; c=b*b; tt=tt*c; m=i
    return r
def cbrt2(x):                       # cube root in F_{p^2} (Adleman-Manders-Miller style, general 3-adic valuation)
    if x.iszero(): return E(0)
    assert x**((q-1)//3)==E(1), "not a cube"
    t,e=q-1,0
    while t%3==0: t//=3; e+=1
    # find a non-cube
    z=E(random.randrange(p),random.randrange(p))
    while z**((q-1)//3)==E(1): z=E(random.randrange(p),random.randrange(p))
    g=z**t                           # generator of the 3-Sylow subgroup (order 3^e)
    k=pow(3,-1,t) if t>1 else 0      # 3k = 1 mod t
    r=x**k                           # r^3 = x * (element of 3-Sylow)
    err=(r**3)/x                     # in 3-Sylow
    # solve g^m = err^{-1} by brute force over 3^e (e is tiny)
    target=err.inv(); h=E(1); m=None
    for m_ in range(3**e):
        if h==target: m=m_; break
        h=h*g
    assert m is not None and m%3==0, "cube-root lift failed"
    r=r*(g**(m//3))
    assert r**3==x; return r
OMEGA=None
def omega():
    global OMEGA
    if OMEGA is None: OMEGA=(E(-1)+sqrt2(E(-3)))/2; assert OMEGA**3==E(1) and not OMEGA==E(1)
    return OMEGA
def cardano(a2,a1,a0):              # roots of U^3+a2 U^2+a1 U+a0 (assumed completely split, distinct)
    sh=a2/3; P=a1-a2*a2/3; Q=a0-a1*a2/3+E(2)*a2*a2*a2/27
    if P.iszero() and Q.iszero(): return [E(0)-sh]*3
    D=(Q/2)*(Q/2)+(P/3)*(P/3)*(P/3)
    sd=sqrt2(D); u3=E(0)-Q/2+sd
    if u3.iszero(): u3=E(0)-Q/2-sd
    u=cbrt2(u3); w=omega(); out=[]
    for k in range(3):
        uk=u*(w**k); vk=E(0)-P/(E(3)*uk); out.append(uk+vk-sh)
    return out
def ferrari(c3,c2,c1,c0):           # roots of U^4+c3 U^3+c2 U^2+c1 U+c0
    sh=c3/4; a=c2-E(3)*c3*c3/8; b=c1-c2*c3/2+c3*c3*c3/8; c=c0-c1*c3/4+c2*c3*c3/16-E(3)*c3*c3*c3*c3/256
    if b.iszero():                  # biquadratic
        out=[]
        for zz in (lambda d:[(E(0)-a+d)/2,(E(0)-a-d)/2])(sqrt2(a*a-E(4)*c)):
            r=sqrt2(zz); out+= [r-sh, E(0)-r-sh]
        return out
    # resolvent cubic: m^3 + a m^2 + (a^2/4 - c) m - b^2/8 = 0 ; need m != 0
    for m in cardano(a, a*a/4-c, E(0)-b*b/8):
        if not m.iszero(): break
    sq=sqrt2(E(2)*m); out=[]
    for sgn in (1,-1):
        S=sq if sgn==1 else E(0)-sq
        # y^2 + S y + (a/2 + m - sgn*b/(2S))... derived: y^2 -+ S y + (a/2 + m +- b/(2S)) = 0
        C=a/2+m-(b/(E(2)*S))
        disc=S*S-E(4)*C; d=sqrt2(disc)
        out+=[(E(0)-S+d)/2-sh,(E(0)-S-d)/2-sh]
    return out
# Phi_l coefficients from the project's table
def load_phi(l):
    txt=open(SRC).read(); m=re.search(r"PHI_%d_terms\[\] = \{(.*?)\};"%l,txt,re.S)
    return [(int(a),int(b),int(c)) for a,b,c in re.findall(r"\{(\d+),(\d+),\"(-?\d+)\"\}",m.group(1))]
def specialize(terms,j,dV):
    co=[E(0) for _ in range(dV+1)]
    for a,b,c in terms: co[b]=co[b]+E(c)*(j**a)
    return co                        # coefficients in U (variable 2), index = power
def evalp(co,x):
    r=E(0)
    for c in reversed(co): r=r*x+c
    return r
def run(js):
    ph2,ph3=load_phi(2),load_phi(3); ok2=ok3=0; n=0
    for (ja,jb) in js:
        j=E(ja,jb); n+=1
        c=specialize(ph2,j,3); lc=c[3]; c=[x/lc for x in c]
        r=cardano(c[2],c[1],c[0]); ok2+= all(evalp(c,x).iszero() for x in r) and len(set(r))==3
        c=specialize(ph3,j,4); lc=c[4]; c=[x/lc for x in c]
        r=ferrari(c[3],c[2],c[1],c[0]); ok3+= all(evalp(c,x).iszero() for x in r) and len(set(r))==4
    return n,ok2,ok3
js=[tuple(map(int,l.split())) for l in sys.stdin if l.strip()]
t,e=q-1,0
while t%3==0: t//=3; e+=1
print("p=%d (2^%.1f), v3(p^2-1)=%d:"%(p,__import__('math').log2(p),e), end=" ")
n,ok2,ok3=run(js); print("%d supersingular j: Phi_2 by Cardano correct %d/%d, Phi_3 by Ferrari correct %d/%d"%(n,ok2,n,ok3,n))
