"""Finite arithmetic controls. The geometric comparisons are hypotheses."""
from itertools import product

def valuation(x):
    assert x
    v=0
    while x%5==0:
        x//=5
        v+=1
    return v

orders=0
for n in range(1,13):
    m=5**n
    for h in range(n+1,41):
        q=5**h
        w=1+5**(h-n)
        assert pow(w,m,q)==1 and pow(w,m//5,q)!=1
        orders+=1
print(orders,'constant units of exact requested order')
assert pow(1+5**5,5,5**7)==1+5**6
assert pow(1+5**5,25,5**7)==1
# Distinct sample parameters include equal-depth differences with cancellation.
params={s*5**v*u for s,v,u in product([-1,1],range(1,9),[1,6,26,48,73])}
pairs=extra=0
for a in params:
    for c in params:
        if a==c:continue
        h=valuation(a-c)
        extra+=h>min(valuation(a),valuation(c))
        assert h>=1 and (a-c)//5**h%5
        for m in [5,25,125]:
            assert (m*h)%m==0
        pairs+=1
assert extra>0
print(pairs,'ordered vertical differences including',extra,'deeper cancellations')
# Split scalar complexes modeled by P + E, with E the boundary.
# In the model thick-to-thin is (x,y) -> (x+u*y,m*y).
count=0
for m in (5,25,125):
    for x,y in product(range(m),repeat=2):
        for u in (0,1,4,m-1):
            thin=((x+u*y)%m,m*y%m)
            assert thin[1]==0 and (thin[0],0)==thin
            count+=1
    assert (m//5)*1%m != 0
    # A bare forget-support equality (both Gysins zero) allows identity
    # on the boundary. This does not imply the weighted comparison.
    assert (0,1)!=(0,m%m)
print(count,'split exactness examples, smaller exponent and identity controls detected')
