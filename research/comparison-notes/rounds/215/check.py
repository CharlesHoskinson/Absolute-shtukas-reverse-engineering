"""Finite controls on the four residue formulas and the sieve weights."""
from math import comb, factorial, gcd, prod
from fractions import Fraction as F
from itertools import product
from functools import cache

@cache
def factors(n):
    out={}
    p=2
    while p*p<=n:
        while n%p==0:
            out[p]=out.get(p,0)+1
            n//=p
        p+=1
    if n>1: out[n]=1
    return out

def d(n):
    return prod(p if p!=2 else (4 if e==4 else 8) for p,e in factors(n).items())

def residue(i,j,k,u):
    # Quotient by k, computed via the raw Weierstrass coefficients.
    a=2*k-i-j
    a2,a4=-2*a,a*a-4*(k-i)*(k-j)
    m=2*(k-u)-a
    c4=16*(a2*a2-3*a4)
    c6=-64*a2**3+288*a2*a4
    return c6-(12*m-4*a2)*c4

def test(l,h):
    r=h-l
    a,b,c=map(d,(l,r,h))
    M=a*b*c
    u0=a*c*(h//c*pow(a,-1,b)%b)
    shift=l if r%2==0 else 0
    parity=8 if l*r*h%32 else 16
    if (u0-shift)%parity:u0+=M
    assert (u0-shift)%parity==0 and (u0+M-shift)%parity
    blocked={}
    for x,y,k in [(0,l,h),(l,h,0),(0,h,l)]:
        for p,e in factors(y-x).items():
            if p<5:continue
            assert p not in blocked
            bad=set()
            for i in range(p):
                u=u0+2*M*i
                assert u%(a*c)==(h-u)%(b*c)==0
                z=96*(2*(l*l-l*h+h*h)*u-(l+h)*l*h)
                raw=[z,residue(x,y,k,u),residue(y,k,x,u),residue(x,k,y,u)]
                assert all(v%p==0 for v in raw)
                A,B=(u-x)//p,(y-x)//p
                flags=[(2*A-B)%p==0]*2+[(A-8*B)%p==0,(A+7*B)%p==0]
                assert flags==[v%(p*p)==0 for v in raw]
                if any(flags):bad.add(i)
            assert len(bad)==(1 if e>=2 or p==5 else 3)
            blocked[p]=bad
    if blocked and prod(blocked)<5000:
        actual=sum(all(i%p not in S for p,S in blocked.items()) for i in range(prod(blocked)))
        assert actual==prod(p-len(S) for p,S in blocked.items())

for h in range(16,170):
    for l in range(1,h):
        if gcd(l,h)==1 and l*(h-l)*h%16==0:test(l,h)
for l,h in [(49,65),(25,41),(16,23),(16,137),(16,359)]:test(l,h)
print('All four residues agree with the classes, including repeated gaps and the collision at five.')

def alt(n,k):
    return sum((-1)**j*comb(n,j) for j in range(k+1))

def lower(hits,cuts):
    U=[alt(n,k) for n,k in zip(hits,cuts)]
    V=[comb(n,k+1) for n,k in zip(hits,cuts)]
    return prod(U)-sum(v*prod(U[:i]+U[i+1:]) for i,v in enumerate(V))

for hits in product(range(9),repeat=3):
    assert lower(hits,[2,4,6])<=int(not any(hits))
assert alt(4,2)>0 and lower([4,0,0],[2,4,6])<=0
assert alt(2,1)**2>0   # multiplying lower bounds alone fails
assert F(12**129,factorial(129))*3**24 < F(1,1000)
assert F(12**2,130*131)<F(1,2)
for m in range(2,128):
    assert sum(F(2,j) for j in range(max(2,m//2),m+1))<=4
print('Product lower weight, failed naive product and tail constants checked.')
