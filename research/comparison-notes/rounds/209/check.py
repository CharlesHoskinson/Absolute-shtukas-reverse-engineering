"""Exact cyclotomic and order checks, high-precision tests of the cost inequality."""
from decimal import Decimal as F, getcontext
from math import prod,gcd
from sympy import cyclotomic_poly, divisors, factorint, n_order, totient
from sympy.abc import x
from itertools import combinations
getcontext().prec=55

def value(d,A,B):
    f=cyclotomic_poly(d,x,polys=True)
    return sum(int(a)*A**(f.degree()-i)*B**i for i,a in enumerate(f.all_coeffs()))

def cost(d,S):
    L=F(100)
    D=L.ln()+F(d).ln()
    logs=[F(p).ln() for p in S]
    total=sum(logs,F(0))
    k=len(S)
    assert prod(S)>=d**k*prod(range(1,k+1))
    assert F(k)*D<=total+L
    charge=sum(((30*l).ln() for l in logs),F(0))
    assert D*charge<=(total+L)*(30*D).ln()

for A,B in [(83,1),(251,3),(643,1),(1931,9)]:
    assert gcd(A,B)==1
    for g in (1,3,5,7,9,15):
        for sign in (1,-1):
            ds=[int(d)*(2 if sign==-1 else 1) for d in divisors(g)]
            assert prod(value(d,A,B) for d in ds)==A**g-sign*B**g
            for d in ds:
                N=value(d,A,B)
                k=int(totient(d))
                if 2*k*B<=A:
                    assert 0<abs(N-A**k)<=2*k*B*A**(k-1)
                factors=factorint(N)
                good=[int(p) for p in factors if int(n_order(A*pow(B,-1,int(p))%p,p))==d]
                exceptional=N//prod(p**factors[p] for p in good)
                if d>2:
                    assert d%exceptional==0
                for size in range(len(good)+1):
                    for selected in combinations(good,size):
                        cost(d,selected)
                        assert N%prod(p**factors[p] for p in selected)==0
# Negative controls for treating every prime as primitive or counting repeated copies twice.
assert value(6,2,1)==3 and int(n_order(2,3))==2
assert 7*7<6**2*2
print('Both signs and all subsets of primitive primes passed the product, remainder and cost checks.')
print('Controls detected an imprimitive divisor and failure of factorial spacing with repeated copies.')
