"""Concrete collisions and rational upper bounds without evaluating periods."""
from itertools import product
from math import prod,gcd
from fractions import Fraction as F

for r,extra in [(2,0),(3,0),(4,0),(4,6)]:
    primes=[3,5,7,11][:r]
    P=prod(primes)
    N=4*primes[-1]
    Q=1<<((N**r).bit_length()-1+extra)
    seen={}
    for e in product(range(N+1),repeat=r):
        x=prod(p**i for p,i in zip(primes,e))
        a=x%Q
        if a in seen:
            y=seen[a]
            assert y!=x
            g=gcd(x,y)
            L,H=sorted([x//g,y//g])
            R=H-L
            assert gcd(L,H)==1 and R%Q==0 and R%16==0
            assert 8*P*R*4**r<=16*H*Q
            # log H < bit_length(H). Preserve the actual R/H ratio.
            q2=R&-R
            rad=prod(p for p in primes if L*H%p==0)
            upper=F(4*(6+4*H.bit_length())*rad*R,H*q2)
            print('r',r,'Q',Q,'L',L,'H',H,'S_min <=',-((-upper*10**6)//1),'millionths')
            break
        seen[a]=x
    else: raise AssertionError
