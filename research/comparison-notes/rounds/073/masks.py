from itertools import product
from collections import Counter
from fractions import Fraction as F
def shift(p,i):
    return Counter({tuple(x+(j==i) for j,x in enumerate(a)):w for a,w in p.items()})
def tv(p,q):
    return F(sum((p-q).values()),p.total())
def verify(p):
    d=len(next(iter(p)))
    loss=F(1)
    for i in range(d):
        q=shift(p,i)
        r=tv(p,q)
        fibers={}
        for a,w in p.items():
            b=a[:i]+a[i+1:]
            fibers[b]=max(fibers.get(b,0),w)
        assert r>=F(sum(fibers.values()),p.total())
        loss*=r
    assert loss*len(p)>=1
    return loss*len(p)
pts=list(product(range(3),repeat=2))
for weights in product(range(3),repeat=9):
    p=Counter({a:w for a,w in zip(pts,weights) if w})
    if p:verify(p)
for sides in product(range(1,6),repeat=3):
    p=Counter(product(*(range(i) for i in sides)))
    assert verify(p)==1
p=Counter((i,0) for i in range(5))
assert len(p)*tv(p,shift(p,0))**2<1
print('19682 nonempty laws, 125 sharp boxes and repeated-direction negative control')
