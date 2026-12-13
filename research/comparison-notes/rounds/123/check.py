"""Arithmetic checks for fixed finite odd supports. No analytic estimates."""
from math import gcd, prod
from itertools import product

def valuation(n,p):
    assert n>0
    v=0
    while n%p==0:
        n//=p
        v+=1
    return v

def gaps(D,k):
    A,B=(D-1)//2,(D+1)//2
    L,R=B**k,A**k
    H=L+R
    C,t=divmod(H,D)
    assert t==0 and gcd(C,A*B)==1 and gcd(A,B)==1
    return A,B,C,L,R,H

for primes in [(3,),(5,),(3,5),(3,7),(5,7)]:
    k=prod(primes)
    for exps in product(range(4),repeat=len(primes)):
        x=prod(p**i for p,i in zip(primes,exps))
        if x==1:continue
        for D in (x**4,x**8):
            A,B,C,L,R,H=gaps(D,k)
            m=L-B*C
            assert m%(A*B)==0 and m%8==0 and H-B*C==A*C
            assert (A*B)%(x-1)==0 and (A*B)%(x+1)==0
            assert (L-R-1)%8==0 and L*R%32==0
            assert gcd(L*L+L*R+R*R,(L*R*H)**2//256)==1
            for p in primes:
                if D%p==0:assert valuation(C,p)==valuation(k,p)
    print('node conditions and cofactor valuations',primes)

A,B,C,L,R,H=gaps(5**4,3)
assert H%5==0 and B*C%5!=0
for j in range(5,15):
    D=2**j
    A,B=D//2-1,D//2+1
    for k in (3,5,7):
        L,R=A**k,B**k
        H=L+R
        assert H%D==0 and H//D%2 and (L+H+1)%4==0
        assert (A*(H//D))%2
print('Missing exponent prime and even denominator both violate a node condition.')

def radical(n):
    p,r=2,1
    while p*p<=n:
        if n%p==0:
            r*=p
            while n%p==0:n//=p
        p+=1
    return r*n

distances=set()
for j in range(5,16):
    D=2**j
    A,B=D//2-1,D//2+1
    L,R=A**3,B**3
    H=L+R
    C=H//D
    assert C==4**(j-1)+3
    M=radical(A)*radical(B)*radical(C)
    dL,dR,dH=radical(A),radical(B),8*radical(C)
    u0=A*C
    choices=[]
    for q in range(-8,9):
        u=u0+q*M
        admissible=u%(dL*dH)==0 and (H-u)%(dR*dH)==0
        assert admissible==((q+u0*pow(M,-1,8))%8==0)
        if admissible:choices.append(abs(q))
    distances.add(min(choices))
assert distances=={1,3},distances
print('Both nearest translated distances occur.')
