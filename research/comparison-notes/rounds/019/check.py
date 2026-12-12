"""Finite checks for Signed.md and Rank.md. No simulation of syntomic cohomology."""
from math import comb,factorial
from fractions import Fraction as Q

def diff(v,h,m):
    return [(v[(i-h)%m]-v[i])%m for i in range(m)]

def centered(v,m):
    return [(x-v[0])%m for x in v]

for n in (1,2,3):
    M=5**n
    bound=M*(Q(n)+Q(1,4))
    odds=list(range(1,int(bound)+1,2))
    N=5**(n+1)
    u=124574298%N
    t=5*u
    subgroup={pow(u,4*k,N) for k in range(M)}
    assert subgroup==set(range(1,N,5))
    d=1
    count=0
    for l in odds:
        a=pow(t,l,N)
        assert (1-a)%N in subgroup and (1+a)%N in subgroup
        d=d*pow((1-a)*pow(1+a,-1,N),l**4,N)%N
        for j in range(1,5):
            assert (2*comb(4,j)*2**(4-j)*4**j)%5
            v=[l**(4-j)*i**j%M for i in range(M)]
            for _ in range(j-1):
                v=diff(v,l,M)
            assert centered(v,M)==[(-1)**(j-1)*factorial(j)*l**3*i%M for i in range(M)]
            assert not any(centered(diff(v,l,M),M))
            count+=M
        for i in range(M):
            assert ((i-l)%M-i+l)%M==0
    assert d%25==(1-2*t)%25 and d%25!=1
    print('M',M,'odd indices',len(odds),'last',odds[-1],'shift entries',count,'denominator mod 25',d%25)
for n in (1,2):
    M=5**n
    for v in (1,2,5):
        D,N=M*v,M*n
        for q in range(1,34):
            L=2*N-v
            local=min(q*D,D+L)
            glob=min(q*D,D+2*N)
            assert glob-local==min(v,max(0,(q-1)*D-L))
print('198 global scalar gaps checked')
