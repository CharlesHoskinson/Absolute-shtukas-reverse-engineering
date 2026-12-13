"""Independent exact finite norm search, then direct tests of the three-prime construction."""
from fractions import Fraction as F
from math import gcd,lcm,prod,isqrt
from functools import cache
from itertools import product

@cache
def factors(n):
    fs={}
    for p in range(2,n+1):
        if n==1:break
        while n%p==0:
            fs[p]=fs.get(p,0)+1
            n//=p
    return fs

def data(n):
    fs=factors(n)
    r=prod(fs)
    g=gcd(*(n//p*e for p,e in fs.items()))
    return r,g,(g*r//n or 1),sum((F(e,p) for p,e in fs.items()),F())

@cache
def values(n,t):
    V={0}
    for p,e in factors(n).items():
        V={x+n//p*e*w for w in range(-t,t+1) for x in V}
    return V

def achieves(a,b,t):
    Z=values(a+b,t)
    return any(a*y!=b*x and x+y in Z for x in values(a,t) for y in values(b,t))

def exact(a,b):
    c=a+b
    (A,B,C),(x,y,z),gs,(u,v,w)=zip(*(data(n) for n in (a,b,c)))
    R=A*B*C
    G=lcm(*gs)
    delta=gcd(c*x*y,b*x*z,a*y*z)//gcd(x,y,z)
    sigma=min(u+v,F(c,b)*(u+w),F(c,a)*(v+w))
    L=delta/(a*b*sigma)
    assert c/(R*sigma)<=L<=G*c/(R*sigma)
    P=max(max(factors(n),default=1) for n in (a,b,c))
    limit=int(L+P*(F(G+1,2)+2*c.bit_length()))
    hi=1
    while hi<limit and not achieves(a,b,hi):hi=min(2*hi,limit)
    assert achieves(a,b,hi)
    lo=0
    while hi-lo>1:
        mid=(lo+hi)//2
        if achieves(a,b,mid):hi=mid
        else:lo=mid
    assert not achieves(a,b,hi-1) and L<=hi
    return L,hi

def collision(a,b):
    c=a+b
    fs=list(map(factors,(a,b,c)))
    P=max(p for f in fs for p in f)
    Q=isqrt(9*c*c.bit_length())+1
    assert P>Q
    i=next(i for i,f in enumerate(fs) if P in f)
    pairs=[(i,P)]
    if a==1:
        pairs.extend([(i,next(q for q in fs[i] if q!=P)),(3-i,min(fs[3-i]))])
    else:
        pairs.extend((j,min(f)) for j,f in enumerate(fs) if j!=i)
    coeff=[(a,b,-c)[j]//p*fs[j][p] for j,p in pairs]
    seen={}
    for vec in product(range(Q+1),repeat=3):
        k=sum(x*y for x,y in zip(coeff,vec))
        if k in seen:
            vals=[0,0,0]
            for (j,p),h,x,y in zip(pairs,coeff,vec,seen[k]):
                vals[j]+=h*(x-y)
            assert sum(vals)==0 and a*vals[1]!=b*vals[0]
            return
        seen[k]=vec
    raise AssertionError

for c in range(3,81):
    for a in range(1,c//2+1):
        if gcd(a,c)==1:exact(a,c-a)
for a,b in [(1,80),(1,2400),(9,16),(5,27),(8,9)]:
    print(a,b,*exact(a,b))
collision(1,4005)
collision(2,2001)
collision(2003,3)
