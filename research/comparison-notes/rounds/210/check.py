"""Exact checks of the Möbius cuts and numerical checks of the divisor sums."""
from fractions import Fraction
from functools import cache
from math import log,prod,gcd
from sympy import divisors, factorint, cyclotomic_poly, totient, mobius, n_order

@cache
def data(d):
    primes=sorted(factorint(d))
    r=prod(primes)
    u=d//r
    cuts=[(0,1,u)]
    P=1
    for q in primes:
        cuts.append((P,u*P,u*q))
        P*=q
    best=max(log(T/U) for _,U,T in cuts)
    return r,u,cuts,best

for d in range(3,221):
    r,u,cuts,b=data(d)
    N=int(cyclotomic_poly(d,3))
    deg=int(totient(d))
    assert N>1
    for P,U,T in cuts:
        F=Fraction(1)
        for e in divisors(r):
            if P and P%e==0:
                F*=Fraction(3**(u*e)-1,3**(u*e))**int(mobius(r//e))
            else:
                assert u*e>=T
        high=Fraction(N,3**deg)/F
        assert high!=1 and abs(high-1)<=Fraction(4,3**T)
        assert max(F.numerator,F.denominator)<=3**(U*2**len(factorint(d)))
    assert b*2**len(factorint(d))+1e-10>=log(d)
    if d<80:
        excess=prod(p**v for p,v in factorint(N).items() if n_order(3,p)!=d)
        assert d%excess==0

def test(n,plus):
    t0=(n&-n) if plus else 1
    m=n//t0
    t=log(t0)
    shift=2*t0 if plus else 1
    score=0.
    for e in divisors(m):
        d=e*shift
        r,u,cuts,b=data(d)
        if len(factorint(e))<=2:
            # The plus estimate subtracts at most log 2 in the actual gap.
            adj=max(log(u),max((log(q)-log(prod(p for p in factorint(e) if p<q))
                                 for q in factorint(e)),default=0))
            assert b+log(2)+1e-9>=adj
            score+=(log(e)+t)*adj
    assert score+1e-8>=.75*log(n)**2,(n,plus,score)
    if not plus and len(factorint(n))==1 and list(factorint(n).values())==[2]:
        assert abs(score-.75*log(n)**2)<1e-8
for n in range(2,3001):
    for sign in (True,False):
        test(n,sign)
for n in range(4,101,4):
    x=3**(n//4)
    vals=[x-1,x+1,x**2+1,x**4+1,3**(2*n-1)+1]
    assert prod(vals[:-1])==3**(2*n)-1
    assert all(gcd(a,b)&(gcd(a,b)-1)==0 for i,a in enumerate(vals) for b in vals[:i])
assert data(9)[-1] < log(9)-.01
assert Fraction(3**2-1,3**2)!=Fraction(1)
print('Exact rational cuts, omitted factors, primitive orders and five cubic factors verified.')
print('Both signs tested through exponent 3000. Prime squares attain the 3/4 score.')
