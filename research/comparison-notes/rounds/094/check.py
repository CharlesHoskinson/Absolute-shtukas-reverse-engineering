from math import gcd,prod
from itertools import product
def primes(n):
    return [p for p in range(2,n+1) if n%p==0 and all(p%i for i in range(2,p))]
def ram(m,i):
    # Ramanujan sum by prime power factors
    z=1
    for p in primes(m):
        q=p
        while m%(q*p)==0:q*=p
        z*= q-q//p if i%q==0 else -q//p if i%(q//p)==0 else 0
    return z
cases=neg=0
for m in range(1,121):
    c=[ram(m,i) for i in range(m)]
    phi=sum(gcd(i,m)==1 for i in range(m))
    assert c[0]==phi
    if m>1:
        assert c[0]%m
        neg+=1
    # arbitrary integral shifts of product of (1-q^(m/p))
    for a in range(min(m,7)):
        u=[int(i==a) for i in range(m)]
        for p in primes(m):
            u=[u[i]-u[i-m//p] for i in range(m)]
        assert any(u)
        for i in range(m):
            assert sum(u[j]*c[(i-j)%m] for j in range(m))==m*u[i]
            cases+=1
print('Inverse trace coordinates',cases,'unrestricted-layer controls',neg)
tot=0
for e,d,px,py in product(range(1,9),range(14),range(20),range(20)):
    if d<e-1 or px>e*py:continue
    assert e*(py-int(py>0))+d>=px-int(px>0)
    tot+=1
print('power contacts',tot)
# F_p and F_p[i]/(i²-d), including F4 with i²=i+1
tot=lost=0
for p in (2,3,5,7,11,13,17,19):
    d=1 if p==2 else next(i for i in range(2,p) if pow(i,(p-1)//2,p)==p-1)
    for a,b in product(range(p),repeat=2):
        if b==0 and a in (0,1): continue
        u=(4*(a-a*a-d*b*b)%p,4*(b-2*a*b-(p==2)*b*b)%p)
        if u not in ((0,0),(1,0)):continue
        t=((2*a-1)%p,2*b%p)
        assert all((2*i)%p==0 for i in t)
        lost+=int(t!=(0,0))
        tot+=1
assert lost==2
print('logistic marked images from unmarked points',tot,'missing-content failures',lost)
