"""Finite checks for the divisor and application steps of Moving.md."""
from math import gcd,prod
from sympy import divisors,totient,factorint,n_order,cyclotomic_poly
from sympy.abc import x
from fractions import Fraction as F

def valuation(z,p):
    assert z>0
    e=0
    while z%p==0:
        z//=p
        e+=1
    return e

for n in range(2,101):
    ds=divisors(n)
    assert sum(totient(d) for d in ds)==n
    for p,e in factorint(n).items():
        for i in range(1,e+1):
            assert sum(totient(d) for d in ds if n//d%p**i==0)==n//p**i
    for bound in (1,3,9,20):
        assert sum(F(1,d) for d in ds if n//d<=bound)<=F(bound**2,n)
    if n>36:continue
    for a,b in [(3,1),(5,3),(8,5),(7,2)]:
        initial={}
        for p,e in factorint(a**n-b**n).items():
            if p==2:continue
            d=int(n_order(a*pow(int(b),-1,int(p))%p,p))
            assert n%d==0 and (p-1)%d==0
            f=valuation(a**d-b**d,p)
            assert e==f+valuation(n//d,p)
            initial[d]=initial.get(d,1)*p**f
        for d,power in initial.items():
            phi=cyclotomic_poly(d,x,polys=True)
            v=int(sum(c*a**i*b**(phi.degree()-i) for (i,),c in phi.terms()))
            assert v%power==0 and v<=(a+b)**phi.degree()
# The prime 3 has an extra lift at N=6 for base 2.
assert valuation(2**6-1,3)>valuation(2**2-1,3)
for t in range(4,61,4):
    c=2*t-1
    n,m=t*(2*c+1),t*c
    D,j=3**n,5**m
    g,h=gcd(n,m),gcd(2*n-1,2*m)
    assert g==t and h%c==0 and gcd(g,h)==1
    assert D%16==j%16==1 and j**4<D**3
    A,B=(D-j)//2,(D+j)//2
    C=(A**3+B**3)//D
    assert 4*A*B==(3**(n//g))**(2*g)-(5**(m//g))**(2*g)
    a,b=3**((2*n-1)//h),5**(2*m//h)
    assert a>b and C%3==0 and 4*C//3==a**h+b**h
    assert (a**(2*h)-b**(2*h))%(4*C//3)==0
    assert (a**h-b**h)%(4*C//3)!=0
print('Divisor weights, initial powers, lifting and moving numerator checked.')
