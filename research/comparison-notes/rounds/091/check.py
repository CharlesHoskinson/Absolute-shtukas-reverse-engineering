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
counts=[0]*4
for b in range(1,151):
 for a in range(-150,151):
    c=a+4*b
    if not a*c or gcd(a,b)>1:continue
    D=sf(a)*sf(c)//gcd(sf(a),sf(c))**2
    if a*c<0:D=-D
    if D==1:continue
    disc=D if D%4==1 else 4*D
    nG=1
    r=Q(1)
    for p in set(fac(abs(a)))|set(fac(b)):
        e=2 if disc%p==0 else 1
        nG*=p**(2//e)
        power=fac(abs(a)).get(p,0)
        assert power*e%2==0
        j=power*e//2-1
        if j%e:assert p==2
        r*=Q(p)**(-((-j)//e))
    index=r*r*nG/abs(a)
    assert index in (1,2)
    # dyadic factor in the squared field budget
    ratio=Q(nG*abs(disc),rad(a*b)**2*sf(c))
    assert ratio in [Q(2)**l for l in range(-2,4)]
    counts[(2 if D<0 else 0)+(index==2)]+=1
assert min(counts)>0
print('real index 1,2 and imaginary index 1,2',counts)
pairs=0
for n in range(3,3000,2):
 if sf(n)!=n or sf(n+2)!=n+2:continue
 D=n*(n+2)
 assert -D%4==1
 assert min((s*s+D*t*t)//2 for t in range(-4,5) for s in range(-4*n,4*n+1,n) if (s or t) and (s-t)%2==0)==n*(n+1)
 pairs+=1
print('imaginary minimum examples',pairs)
def det(rows):
 n=len(rows)
 return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*prod(rows[i][p[i]] for i in range(n)) for p in permutations(range(n)))
checked=0
for p in [5,7,11]:
 for e in [3,4]:
    for z0 in [0,1,2]:
        C=z0*z0-1
        if C==0:continue
        for m in (2,3):
            N=m*(2*m-1)
            # lift integral solutions modulo p^N in both parameter directions
            rows=[]
            for j in range(2*m):
                t,z=(1+p*j,z0) if z0 else (1,p*j)
                r=p
                for _ in range(1,N):
                    y=(z*z-t**e-C)//r
                    if z0:z+=r*((-y*pow(2*z,-1,p))%p)
                    else:t+=r*((y*pow(e*t**(e-1),-1,p))%p)
                    r*=p
                assert (z*z-t**e-C)%r==0
                rows.append([t**i for i in range(m)]+[z*t**i for i in range(m)])
            assert det(rows)%r==0
            checked+=1
print('smooth determinant tests',checked)
assert det([[1,t,t*t,t**3] for t in range(4)])%5!=0
assert all(z*z==t**4 for t in range(1,30) for z in [t*t]) # C=0 failure
mx=0
for j in range(1,11):
 for a in [1,4]:
    for d in [1,2,3,5,6,7,-1]:
        for w in range(1,16,2):
            mx=max(mx,sum((d*z*z-a*w)%2**j==0 for z in range(2**j)))
assert mx==8
print('maximum dyadic root count',mx)
gains={}
for C in range(3,501):
 for A in range(1,C):
    B=C-A
    if gcd(A,B)>1:continue
    g=gcd(16,C*C)
    a,b=-16*A*B//g,C*C//g
    c=a+4*b
    assert gcd(a,b)==1 and c==isqrt(c)**2 and c*g==4*(A-B)**2
    assert (A-B)**2+4*A*B==C*C
    d=sf(A)*sf(B)
    D=-d if -d%4==1 else -4*d
    assert sf(abs(a))==d
    Rnorm=prod(p if D%p==0 else p*p for p in set(fac(abs(a)))|set(fac(b)))
    ratio=Q(Rnorm*abs(D),(rad(A)*rad(B)*rad(C))**2)
    assert ratio in (Q(1,4),1,2,4)
    gains[g,ratio]=gains.get((g,ratio),0)+1
print(sum(gains.values()),'triple tests',gains)
assert 4*9-4*2!=isqrt(4*9-4*2)**2 # incorrect factor 4 with A=1,B=2
