from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd,prod,isqrt

@lru_cache(None)
def factor(n):
    ans={}
    i=2
    while i*i<=n:
        while n%i==0:
            ans[i]=ans.get(i,0)+1
            n//=i
        i+=1
    if n>1:ans[n]=1
    return ans

def tau(n):
    return prod(e+1 for e in factor(n).values())

@lru_cache(None)
def parts(n):
    f=factor(n)
    r=prod(f)
    t=prod(p for p,e in f.items() if e>1)
    D=prod(p**e for p,e in f.items() if e>1)
    blocks={}
    excess=n//r
    den=1
    for k in (2,3,5):
        g={p:e for p,e in f.items() if e>1 and min(factor(e))==k}
        x=prod(p**(e//k) for p,e in g.items())
        y=n//x**k
        assert gcd(x,y)==1 and prod(factor(y))*prod(g)==r
        den*=prod(g)**(7-k)
        blocks[k]=(x,y)
    assert excess*den%t**6==0
    return r,t,D,blocks

for n in range(1,25001):parts(n)
for e in range(1,201):
    parts(2**e)
print('25000 integer profiles and 200 prime-power profiles')
# Place the powered coordinate on either side of the additive relation.
rows=defaultdict(list)
packets=defaultdict(list)
X=280
for c in range(2,X+1):
 for a in range(1,c):
    if gcd(a,c)!=1:continue
    b=c-a
    packets[tuple(parts(i)[2] for i in (a,b,c))].append(Q(a,c))
    for i,(n,j,l) in enumerate(((a,b,c),(b,a,c),(c,-a,b))):
        for k,(u,y) in parts(n)[3].items():
            assert y*u**k+j==l
            rows[i,k,y,j].append((l,u))
for div,pts in packets.items():
    pts.sort()
    for a,b in zip(pts,pts[1:]):
        assert (b-a)*X**2>=prod(div)
pairs=Counter()
for (i,k,y,j),row in rows.items():
    assert len(set(l for l,u in row))==len(row)
    for l,u in row:
        for m,v in row:
            if l==m:continue
            D=l-m
            assert D%y==0 and D//y%(u-v)==0
            pairs[i,k,l,m]+=1
for (i,k,l,m),cnt in pairs.items():
    assert cnt<=2*(k-1)*tau(abs(l-m))**2
assert pairs and all(any(key[1]==k for key in pairs) for k in (2,3,5))
print(len(rows),'rows,',sum(pairs.values()),'ordered off-diagonal collisions,',len(packets),'packets')
# Difference method needs exponent at least two.
assert len({(u+1)-u for u in range(1000)})==1
# Different generators of one ideal need a unit bound even over Q.
assert 3**2-2**2==(-3)**2-(-2)**2
for L in range(2,101):
    W=3*sum(L+1-k for k in range(2,L+1) if len(factor(k))==1 and k in factor(k))
    for a in range(1,101):
        alpha=Q(a,100)
        q=(3+2*W*alpha)/(L+3*W+Q(3,2))
        assert (q<2*alpha/3)==((Q(2*L,3)+1)*alpha>3)
    if L==6:
        assert W==33 and q==Q(46,71)
        assert Q(3+2*W-1,L+3*W)==Q(68,105)
# Do not scale the entire alpha=1 conclusion by alpha.
assert Q(3,105)+Q(65,210)>Q(68,210)
print('9900 tolerance checks and three scope controls')
