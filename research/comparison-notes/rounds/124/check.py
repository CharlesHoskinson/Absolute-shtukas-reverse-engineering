"""Use exact rational residues and independently factor homogeneous cyclotomic values."""
from fractions import Fraction
from itertools import combinations
from math import gcd, prod
from sympy import divisors, factorint, n_order

def order(a,b,p):
    return int(n_order(a*pow(b,-1,p)%p,p))

def val(x,p):
    assert x
    v=0
    while x%p==0:
        x//=p
        v+=1
    return v

def lift(a,b,n,p,e):
    # Lift an order-n ratio to a prescribed valuation.
    assert order(a,b,p)==n
    for j in range(1,e):
        a,=[a+i*p**j for i in range(p) if (pow(a+i*p**j,n,p**(j+1))-pow(b,n,p**(j+1)))%p**(j+1)==0]
    while gcd(a,b)!=1 or a<=b or val(a**n-b**n,p)!=e:
        a+=p**e
    return a

def collision(a,b,n,p,d):
    e=val(a**n-b**n,p)
    s=(2*n+e*d-1)//(e*d)
    N=n//s
    assert d<=N<=p
    R=p*(d-1)//N+1
    assert R<=p and R*N<=p*d
    bins={}
    for i in range(N):
        for r in range(1,R+1):
            w=Fraction(a,b)**(i*s)
            y=r*w.numerator*pow(w.denominator,-1,p)%p
            bins.setdefault(y,[]).append((i,r,r*w))
    found=max(bins.values(),key=len)
    assert len(found)>=d
    for (i,r,x),(j,t,y) in combinations(found[:d],2):
        gap=abs(i-j)*s
        assert min(gap,n-gap)*e*d>=2*n
        assert (x-y).numerator%p==0
        assert x/Fraction(a,b)**(i*s)==r and y/Fraction(a,b)**(j*s)==t
    return s,N,R

for n,p,b,e,d in [(12,13,1,6,3),(16,17,3,5,4),(30,31,2,9,5),(36,37,5,8,6)]:
    a=next(x for x in range(1,p) if order(x,b,p)==n)
    a=lift(a,b,n,p,e)
    print('n, p, stride, labels, corrections',n,p,*collision(a,b,n,p,d))

# Rounding the stride down can break separation, even before residue grouping.
assert 2*16//(5*4)*5*4 < 2*16
# The label-count test must be strict for a general residue map.
assert max([sum((i+j)%3==y for i in range(3) for j in range(2)) for y in range(3)])==2

for a,b in [(2,1),(3,1),(5,3),(7,6)]:
    phi={}
    for n in range(1,25):
        value=a**n-b**n
        phi[n]=value//prod(phi[int(m)] for m in divisors(n) if m<n)
        assert prod(phi[int(m)] for m in divisors(n))==value
        for p,v in factorint(phi[n]).items():
            p=int(p)
            t=order(a,b,p)
            if n>2 and t!=n: assert v==1 and n%p==0
            if p>2: assert val(value,p)==val(a**t-b**t,p)+val(n//t,p)
            else: assert val(value,2)<=val(a*a-b*b,2)+val(n,2)
assert val(3**5-1,11)==2 and order(3,1,11)==5
print('Order lifting and nonprimitive factors checked, including a repeated primitive factor.')
