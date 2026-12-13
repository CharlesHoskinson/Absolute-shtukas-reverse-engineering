from math import gcd, lcm, prod
from itertools import combinations
from collections import defaultdict

def mod(n):
    a=0
    while n%2==0:
        n//=2
        a+=1
    if 0<a<4: return 0
    p=3
    d=1 if not a else 4 if a==4 else 8
    while p*p<=n:
        if n%p==0:
            d*=p
            while n%p==0: n//=p
        p+=2
    return d*n

def val(x,p):
    v=0
    while x%p==0: x//=p; v+=1
    return v

def cross(a,b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i,j in ((1,2),(2,0),(0,1)))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def record(x,p):
    L,H,u=x
    return tuple(max((val(t,p),i) for i,t in enumerate(ts))
                 for ts in ((L,H,H-L),(u,abs(u-L),H-u)))

N=8192
ds=[0]+[mod(i) for i in range(1,N+1)]
rows=[]
for H in range(16,N+1):
    if not ds[H]: continue
    for L in range(1,H):
        R=H-L
        if not ds[R]*ds[L] or gcd(L,H)!=1: continue
        a=ds[H]*ds[L]
        b=ds[R]
        for u in range(a*(H*pow(a,-1,b)%b or b), H,a*b):
            rows.append((L,H,u))
assert {u<L for L,H,u in rows}=={True,False}
assert len({x[:2] for x in rows})<len(rows)
groups=defaultdict(list)
for x in rows:
    L,H,u=x
    W=L*H*(H-L)*lcm(u,abs(u-L),H-u)
    for ps in ((2,),(2,3,5)):
        rec=tuple(record(x,p) for p in ps)
        q=prod(p**sum(e for e,i in r) for p,r in zip(ps,rec))
        assert q==prod(p**val(W,p) for p in ps)
        groups[ps,rec,q].append(x)
hits=set()
for (_,_,q),xs in groups.items():
    for x,y in combinations(xs[:18],2):
        n=cross(x,y)
        A,B,C=n
        assert sum(v==0 for v in (B,A,A+B+C))<=1
        for L,H,u in (x,y):
            for v,g in zip((B,A,A+B+C),(L,H,H-L)):
                assert v%gcd(g,2)==0
                while g%2==0:g//=2
                assert v%mod(g)==0
        for z in xs[:18]:
            d=dot(n,z)
            assert d%q==0
            hits.add(d!=0)
assert hits=={True,False}
print("Both orders, vertical fibres, collision values and divisible nonzero determinants verified.")
