from math import gcd,prod,isqrt
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
@cache
def fac(n):
    assert n>0
    d={}
    p=2
    while p*p<=n:
        while n%p==0:
            d[p]=d.get(p,0)+1
            n//=p
        p+=1
    if n>1:d[n]=1
    return d
def rad(n):return prod(fac(abs(n)))
def sf(n):return prod(p for p,e in fac(abs(n)).items() if e%2)
for s in range(1,1000,2):
    g=(36*s**3+9*s+1)//2
    n=g**3
    assert n**2<n*(n+1)<(n+1)**2
    B=3*(g+1)*(1+3*s*s)
    assert 4*(n+1)==B*(12*s*s+1)**2
    assert 4*(n+1)!=B*(12*s*s-1)**2
    A=sf(g)
    C=prod(p for p in set(fac(g+1))|set(fac(1+3*s*s))|{3}
           if (fac(g+1).get(p,0)+fac(1+3*s*s).get(p,0)+(p==3))%2)
    assert isqrt((n+1)//C)**2*C==n+1
    D=A*C
    assert gcd(A,C)==1 and D>1
    disc=D if D%4==1 else 4*D
    q=gcd(rad(2*g),disc)
    assert 2*q>=A and q<=2*A
    assert rad(g)**2<=g*A and C<=B<=288*s**5 and g<=23*s**3
    assert rad(g)**2*max(A,C)<=6624*s**8*A
    # Shortest square length in the product of the ramified primes.
    # In even discriminant and odd D, a ramified 2 requires equal parity.
    candidates=[2*q*q,2*D*4]
    if disc==D:candidates.extend([2*D,(q*q+D)//2])
    elif D%2==0:candidates.append(2*D)
    else:candidates.append(2*((q//2)**2+D))
    assert 8*min(candidates)>=min(A*A,D)
    assert 256*min(candidates)*6624*s**8 >= disc*rad(2*g)**2
print("500 odd parameters, factorization, negative control, ramified divisors and squared length bounds")
