"""Check paths independently, using one-based pivot positions."""
from math import gcd
from pathlib import Path

def verify(n,m,f,bits):
    w=[(i+m)%n+1 for i in range(n)]
    i=1
    stream=iter(bits)
    while w:
        k=w[i-1]
        if k==1:
            assert i<=f and w[:i]==list(range(2,i+1))+[1]
            w=[x-i for x in w[i:]]
            i=1
        elif k==i+1:
            i+=1
        else:
            assert k>i+1
            j=k-1
            l,r=w.index(j),w.index(k)
            assert l>r
            double=w[j-1]>w[j]
            w[l],w[r]=w[r],w[l]
            assert (w[j-1]>w[j])==double
            if not double or next(stream)=='0':
                w[j-1],w[j]=w[j],w[j-1]
            assert w[i-1]==j
    assert next(stream,None) is None

seen=set()
for row in Path(__file__).with_name('paths.txt').read_text().splitlines():
    n,m,f,bits=row.split()
    n,m,f=map(int,(n,m,f))
    assert f==max(5,1+n*n//(m*(n-m)))
    assert bits=='-' or set(bits)<={'0','1'}
    assert (n,m) not in seen
    verify(n,m,f,'' if bits=='-' else bits)
    seen.add((n,m))
assert seen=={(n,m) for n in range(2,65) for m in range(1,n//2+1) if gcd(n,m)==1}
for args in [(7,2,4,'100'),(7,2,5,'000'),(5,2,5,'01')]:
    try: verify(*args)
    except (AssertionError,StopIteration): pass
    else: raise AssertionError(args)
print('Rotation paths cover reduced dimensions through 64. Wrong degree, branch and suffix rejected.')

# Direct incidence and relative positions in the projective plane over F4 and F8.
from itertools import product,permutations
from collections import Counter
from functools import reduce
from operator import xor
for q,poly in [(4,7),(8,11)]:
    def mul(x,y):
        z=0
        while y:
            if y&1:z^=x
            x<<=1
            if x&q:x^=poly
            y>>=1
        return z
    def inc(x,y):return reduce(xor,(mul(a,b) for a,b in zip(x,y)))==0
    def F(v):return tuple(mul(x,x) for x in v)
    P=[v for v in product(range(q),repeat=3) if next((x for x in v if x),0)==1]
    ct=Counter()
    for x,y in product(P,repeat=2):
        if not inc(x,y):continue
        a,b=F(x),F(y)
        i=1 if x==a else 2 if inc(a,y) else 3
        piv={1,2} if y==b else {1,3} if inc(x,b) else {2,3}
        ct[(i,(piv-{i}).pop(),({1,2,3}-piv).pop())]+=1
    assert sum(ct.values())==len(P)*(q+1)
    for w in permutations((1,2,3)):
        for j in (1,2):
            if w.index(j)<w.index(j+1):continue
            v=tuple(2*j+1-x if x in (j,j+1) else x for x in w)
            t=v[:j-1]+(v[j],v[j-1])+v[j+1:]
            if t==w:continue
            assert ct[w]==(q*ct[t]+(q-1)*ct[v] if w[j-1]>w[j] else ct[t])
    assert bool(ct[2,3,1])==(q==8)
print('All flag incidences in dimension three over F4 and F8 agree with the reduction counts.')

# The suggested five-cycle twist. The permutation i -> i+1 becomes
# rotation by two in the basis order (0,3,1,4,2).
order=[0,3,1,4,2]
assert [order.index((v+1)%5)+1 for v in order]==[3,4,5,1,2]
print('Five-cycle twist has rotation position two in the reordered basis.')
